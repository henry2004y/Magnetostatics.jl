"""
    FluxField2D{T, Rx, Ry, D} <: AbstractMagneticField

2D magnetic equilibrium produced by [`solve`](@ref)`(::ODILSolver, ::ODILProblem)` for a
[`FluxGrid2D`](@ref) state. Evaluated via a C² tensor-product not-a-knot cubic B-spline
so that `∇·B = 0` holds to machine precision everywhere.

Supports two geometries:
- `:planar`: translational invariance along local `z`, with
  `B_local = (A_y, -A_x, B_z(A))` and `∇²A = -μ₀ P_t'(A)`.
- `:axisymmetric`: azimuthal symmetry about `z`, with
  `B_cyl = (-ψ_Z / R, F(ψ) / R, ψ_R / R)` and `Δ*ψ = -μ₀ R² p'(ψ) - F(ψ) F'(ψ)`.

Evaluation accepts Cartesian positions in metres and returns Cartesian field
components in tesla in the measurement frame.
"""
struct FluxField2D{
        T <: AbstractFloat,
        Rx <: AbstractRange{T},
        Ry <: AbstractRange{T},
        D,
    } <: AbstractMagneticField
    geometry::Symbol
    frame::SMatrix{3, 3, T, 9}
    origin::SVector{3, T}
    xs::Rx
    ys::Ry
    psi::Matrix{T}
    spline_coeffs::Matrix{T}
    flux_offset::T
    flux_scale::T
    pressure_coefficients::Vector{T}
    axial_coefficients::Vector{T}
    axial_spline::Union{Nothing, Matrix{T}}
    has_pressure::Bool
    toroidal_mode::Symbol
    diagnostics::D
end

function _flux2d_terms_3d(field::FluxField2D{T}, pos) where {T}
    length(pos) >= 3 && all(isfinite, pos) ||
        throw(ArgumentError("position must contain three finite coordinates"))
    FT = _promote_float(T, pos)
    xmin, xmax = FT(first(field.xs)), FT(last(field.xs))
    ymin, ymax = FT(first(field.ys)), FT(last(field.ys))
    tol = FT(16) * eps(T) * max(xmax - xmin, ymax - ymin)
    if field.geometry === :planar
        p = SVector{3, FT}(FT(pos[1]), FT(pos[2]), FT(pos[3]))
        loc = field.frame' * (p - field.origin)
        u, v = loc[1], loc[2]
        (xmin - tol <= u <= xmax + tol && ymin - tol <= v <= ymax + tol) ||
            throw(DomainError(pos, "position is outside the ODIL reconstruction domain"))
        u = clamp(u, xmin, xmax)
        v = clamp(v, ymin, ymax)
        vals = _eval_bspline_2d(field.spline_coeffs, field.xs, field.ys, u, v)
        return u, v, one(FT), zero(FT), vals
    else
        x, y, z = FT(pos[1]), FT(pos[2]), FT(pos[3])
        R = hypot(x, y)
        (xmin - tol <= R <= xmax + tol && ymin - tol <= z <= ymax + tol) ||
            throw(DomainError(pos, "position is outside the ODIL reconstruction domain"))
        R_c = clamp(R, xmin, xmax)
        Z_c = clamp(z, ymin, ymax)
        cphi = x / R
        sphi = y / R
        vals = _eval_bspline_2d(field.spline_coeffs, field.xs, field.ys, R_c, Z_c)
        return R_c, Z_c, cphi, sphi, vals
    end
end

function _flux2d_value(field::FluxField2D{T}, pos) where {T}
    len = length(pos)
    len == 2 || len == 3 ||
        throw(ArgumentError("position must have two or three finite coordinates"))
    all(isfinite, pos) || throw(ArgumentError("position must be finite"))
    FT = _promote_float(T, pos)
    xmin, xmax = FT(first(field.xs)), FT(last(field.xs))
    ymin, ymax = FT(first(field.ys)), FT(last(field.ys))
    tol = FT(16) * eps(T) * max(xmax - xmin, ymax - ymin)
    if len == 2
        u, v = FT(pos[1]), FT(pos[2])
        (xmin - tol <= u <= xmax + tol && ymin - tol <= v <= ymax + tol) ||
            throw(DomainError(pos, "position is outside the ODIL reconstruction domain"))
        return first(
            _eval_bspline_2d(
                field.spline_coeffs,
                field.xs,
                field.ys,
                clamp(u, xmin, xmax),
                clamp(v, ymin, ymax),
            )
        )
    end
    _, _, _, _, vals = _flux2d_terms_3d(field, pos)
    return vals[1]
end

function (field::FluxField2D{T})(pos) where {T}
    R, Z_c, cphi, sphi, vals = _flux2d_terms_3d(field, pos)
    psi, d1, d2, _, _ = vals
    u = (psi - field.flux_offset) / field.flux_scale
    if field.geometry === :planar
        Bz = if field.toroidal_mode === :grid && field.axial_spline !== nothing
            first(_eval_bspline_2d(field.axial_spline, field.xs, field.ys, R, Z_c))
        elseif isempty(field.axial_coefficients)
            zero(psi)
        else
            first(_chebyshev_sum(field.axial_coefficients, u))
        end
        return field.frame * SVector(d2, -d1, Bz)
    end
    inv_R = inv(R)
    B_R = -d2 * inv_R
    B_Z = d1 * inv_R
    B_phi = if field.toroidal_mode === :grid && field.axial_spline !== nothing
        first(_eval_bspline_2d(field.axial_spline, field.xs, field.ys, R, Z_c)) * inv_R
    elseif field.toroidal_mode === :F && !isempty(field.axial_coefficients)
        first(_chebyshev_sum(field.axial_coefficients, u)) * inv_R
    else
        zero(psi)
    end
    return SVector(B_R * cphi - B_phi * sphi, B_R * sphi + B_phi * cphi, B_Z)
end

function current_density(field::FluxField2D{T}, pos) where {T}
    R, Z_c, cphi, sphi, vals = _flux2d_terms_3d(field, pos)
    psi, d1, d2, d11, d22 = vals
    u = (psi - field.flux_offset) / field.flux_scale
    inv_mu0 = inv(T(μ₀))
    if field.geometry === :planar
        if field.toroidal_mode === :grid && field.axial_spline !== nothing
            _, df1, df2, _, _ = _eval_bspline_2d(
                field.axial_spline, field.xs, field.ys, R, Z_c
            )
            return field.frame * SVector(df2, -df1, -(d11 + d22)) * inv_mu0
        end
        dBz = if isempty(field.axial_coefficients)
            zero(psi)
        else
            _, d_du, _ = _chebyshev_sum(field.axial_coefficients, u)
            d_du / field.flux_scale
        end
        return field.frame * SVector(dBz * d2, -dBz * d1, -(d11 + d22)) * inv_mu0
    end
    inv_R = inv(R)
    delta_star = d11 - d1 * inv_R + d22
    J_phi = -delta_star * inv_mu0 * inv_R
    J_R = zero(psi)
    J_Z = zero(psi)
    if field.toroidal_mode === :grid && field.axial_spline !== nothing
        _, df1, df2, _, _ = _eval_bspline_2d(
            field.axial_spline, field.xs, field.ys, R, Z_c
        )
        J_R = -df2 * inv_mu0 * inv_R
        J_Z = df1 * inv_mu0 * inv_R
    elseif field.toroidal_mode === :F && !isempty(field.axial_coefficients)
        _, dF_du, _ = _chebyshev_sum(field.axial_coefficients, u)
        dF = dF_du / field.flux_scale
        J_R = -(dF * d2) * inv_mu0 * inv_R
        J_Z = (dF * d1) * inv_mu0 * inv_R
    end
    return SVector(J_R * cphi - J_phi * sphi, J_R * sphi + J_phi * cphi, J_Z)
end

function flux_function(field::FluxField2D, pos)
    return _flux2d_value(field, pos)
end

function poloidal_flux(field::FluxField2D, pos)
    field.geometry === :axisymmetric ||
        throw(ArgumentError("poloidal_flux is only defined for axisymmetric fields"))
    return _flux2d_value(field, pos)
end

function thermal_pressure(field::FluxField2D{T}, pos) where {T}
    psi = _flux2d_value(field, pos)
    isempty(field.pressure_coefficients) && return zero(psi)
    u = (psi - field.flux_offset) / field.flux_scale
    if field.geometry === :planar
        Pt = first(_chebyshev_sum(field.pressure_coefficients, u))
        Bz = isempty(field.axial_coefficients) ? zero(psi) :
            first(_chebyshev_sum(field.axial_coefficients, u))
        return Pt - Bz^2 / (2 * T(μ₀))
    end
    return first(_chebyshev_sum(field.pressure_coefficients, u))
end

function _chebyshev_basis_vdd!(
        vals::Vector{T}, d1::Vector{T}, d2::Vector{T}, deg::Int, u::T
    ) where {T}
    deg < 0 && return nothing
    @inbounds begin
        vals[1] = one(T)
        d1[1] = zero(T)
        d2[1] = zero(T)
        if deg >= 1
            vals[2] = u
            d1[2] = one(T)
            d2[2] = zero(T)
        end
        for k in 3:(deg + 1)
            vals[k] = 2u * vals[k - 1] - vals[k - 2]
            d1[k] = 2 * vals[k - 1] + 2u * d1[k - 1] - d1[k - 2]
            d2[k] = 4 * d1[k - 1] + 2u * d2[k - 1] - d2[k - 2]
        end
    end
    return nothing
end

function _chebyshev_integrate(coeffs::Vector{T}) where {T}
    n = length(coeffs)
    n == 0 && return T[]
    out = zeros(T, n + 1)
    out[2] += coeffs[1]
    if n >= 2
        out[3] += coeffs[2] / T(4)
    end
    for k in 2:(n - 1)
        c = coeffs[k + 1]
        out[k + 2] += c / T(2 * (k + 1))
        out[k] -= c / T(2 * (k - 1))
    end
    val0, _, _ = _chebyshev_sum(out, zero(T))
    out[1] -= val0
    return out
end

@inline _odil_grid_idx(i::Int, j::Int, n1::Int) = (j - 1) * n1 + i

function _bilinear_weights(xs::AbstractRange{T}, ys::AbstractRange{T}, u::T, v::T) where {T}
    i = _find_cell_index(xs, u)
    j = _find_cell_index(ys, v)
    tx = clamp((u - xs[i]) / step(xs), zero(T), one(T))
    ty = clamp((v - ys[j]) / step(ys), zero(T), one(T))
    w00 = (one(T) - tx) * (one(T) - ty)
    w10 = tx * (one(T) - ty)
    w01 = (one(T) - tx) * ty
    w11 = tx * ty
    return i, j, w00, w10, w01, w11
end

function _nodal_deriv_stencil_1d(i::Int, n::Int, inv_h::T) where {T}
    if i == 1
        return ((1, -T(1.5) * inv_h), (2, T(2) * inv_h), (3, -T(0.5) * inv_h))
    elseif i == n
        return ((n - 2, T(0.5) * inv_h), (n - 1, -T(2) * inv_h), (n, T(1.5) * inv_h))
    else
        return ((i - 1, -T(0.5) * inv_h), (i + 1, T(0.5) * inv_h))
    end
end

function _nodal_d2_stencil_1d(i::Int, n::Int, inv_h2::T) where {T}
    if i == 1
        return (
            (1, T(2) * inv_h2), (2, -T(5) * inv_h2), (3, T(4) * inv_h2), (4, -inv_h2),
        )
    elseif i == n
        return (
            (n - 3, -inv_h2),
            (n - 2, T(4) * inv_h2),
            (n - 1, -T(5) * inv_h2),
            (n, T(2) * inv_h2),
        )
    else
        return ((i - 1, inv_h2), (i, -T(2) * inv_h2), (i + 1, inv_h2))
    end
end

function _accumulate_stencil!(dict::Dict{Int, T}, col::Int, val::T) where {T}
    iszero(val) && return nothing
    dict[col] = get(dict, col, zero(T)) + val
    return nothing
end

function _dict_to_pairs(dict::Dict{Int, T}) where {T}
    pairs = Vector{Tuple{Int, T}}(undef, length(dict))
    for (idx, (k, v)) in enumerate(dict)
        pairs[idx] = (k, v)
    end
    sort!(pairs; by = first)
    return pairs
end

function _grad_stencil_2d(xs::AbstractRange{T}, ys::AbstractRange{T}, u::T, v::T) where {T}
    n1, n2 = length(xs), length(ys)
    inv_hx = inv(step(xs))
    inv_hy = inv(step(ys))
    i, j, w00, w10, w01, w11 = _bilinear_weights(xs, ys, u, v)
    corners = ((i, j, w00), (i + 1, j, w10), (i, j + 1, w01), (i + 1, j + 1, w11))
    dx_map = Dict{Int, T}()
    dy_map = Dict{Int, T}()
    for (ci, cj, w) in corners
        iszero(w) && continue
        for (ii, s) in _nodal_deriv_stencil_1d(ci, n1, inv_hx)
            _accumulate_stencil!(dx_map, _odil_grid_idx(ii, cj, n1), w * s)
        end
        for (jj, s) in _nodal_deriv_stencil_1d(cj, n2, inv_hy)
            _accumulate_stencil!(dy_map, _odil_grid_idx(ci, jj, n1), w * s)
        end
    end
    return _dict_to_pairs(dx_map), _dict_to_pairs(dy_map)
end

function _combine_stencils(
        dx_p::Vector{Tuple{Int, T}},
        dy_p::Vector{Tuple{Int, T}},
        cx::T,
        cy::T,
    ) where {T}
    merged = Dict{Int, T}()
    for (k, v) in dx_p
        _accumulate_stencil!(merged, k, cx * v)
    end
    for (k, v) in dy_p
        _accumulate_stencil!(merged, k, cy * v)
    end
    return _dict_to_pairs(merged)
end

function _pde_stencil_at_point(
        xs::AbstractRange{T}, ys::AbstractRange{T}, u::T, v::T, geometry::Symbol
    ) where {T}
    n1, n2 = length(xs), length(ys)
    inv_hx = inv(step(xs))
    inv_hy = inv(step(ys))
    inv_hx2 = inv_hx^2
    inv_hy2 = inv_hy^2
    i, j, w00, w10, w01, w11 = _bilinear_weights(xs, ys, u, v)
    corners = ((i, j, w00), (i + 1, j, w10), (i, j + 1, w01), (i + 1, j + 1, w11))
    op_map = Dict{Int, T}()
    for (ci, cj, w) in corners
        iszero(w) && continue
        for (ii, s) in _nodal_d2_stencil_1d(ci, n1, inv_hx2)
            _accumulate_stencil!(op_map, _odil_grid_idx(ii, cj, n1), w * s)
        end
        for (jj, s) in _nodal_d2_stencil_1d(cj, n2, inv_hy2)
            _accumulate_stencil!(op_map, _odil_grid_idx(ci, jj, n1), w * s)
        end
        if geometry === :axisymmetric
            inv_R = inv(xs[ci])
            for (ii, s) in _nodal_deriv_stencil_1d(ci, n1, inv_hx)
                _accumulate_stencil!(op_map, _odil_grid_idx(ii, cj, n1), -w * inv_R * s)
            end
        end
    end
    return _dict_to_pairs(op_map)
end

struct _ODILStencil{T}
    indices::Vector{Int}
    weights::Vector{T}
end

function _make_stencil(pairs::Vector{Tuple{Int, T}}) where {T}
    return _ODILStencil{T}([p[1] for p in pairs], [p[2] for p in pairs])
end

function _interp_stencil_2d(
        xs::AbstractRange{T}, ys::AbstractRange{T}, u::T, v::T
    ) where {T}
    n1 = length(xs)
    i, j, w00, w10, w01, w11 = _bilinear_weights(xs, ys, u, v)
    idx = Int[
        _odil_grid_idx(i, j, n1),
        _odil_grid_idx(i + 1, j, n1),
        _odil_grid_idx(i, j + 1, n1),
        _odil_grid_idx(i + 1, j + 1, n1),
    ]
    return _ODILStencil{T}(idx, T[w00, w10, w01, w11])
end

@inline function _eval_stencil(stencil::_ODILStencil{T}, z::Vector{T}) where {T}
    s = zero(T)
    @inbounds for k in eachindex(stencil.indices, stencil.weights)
        s += stencil.weights[k] * z[stencil.indices[k]]
    end
    return s
end

function _push_pairs!(
        I::Vector{Int},
        J::Vector{Int},
        V::Vector{T},
        row::Int,
        stencil::_ODILStencil{T},
        factor::T,
    ) where {T}
    @inbounds for k in eachindex(stencil.indices, stencil.weights)
        v = factor * stencil.weights[k]
        iszero(v) && continue
        push!(I, row)
        push!(J, stencil.indices[k])
        push!(V, v)
    end
    return nothing
end

function _validate_flux2d_positions(positions, domain, name, geometry)
    size(positions, 2) == 2 ||
        throw(ArgumentError("$name must have two columns for FluxGrid2D"))
    all(isfinite, positions) || throw(ArgumentError("$name must be finite"))
    xmin, xmax, ymin, ymax = domain
    tol = 16eps(eltype(domain)) * max(xmax - xmin, ymax - ymin)
    all(xmin - tol .<= positions[:, 1] .<= xmax + tol) ||
        throw(ArgumentError("$name first coordinate must lie inside domain"))
    all(ymin - tol .<= positions[:, 2] .<= ymax + tol) ||
        throw(ArgumentError("$name second coordinate must lie inside domain"))
    if geometry === :axisymmetric
        all(>(0), view(positions, :, 1)) ||
            throw(ArgumentError("$name radii must be positive"))
    end
    return nothing
end

function _collect_flux2d_obs(
        state::FluxGrid2D{T}, observations::Tuple{Vararg{AbstractObservation}}
    ) where {T}
    dom = state.domain
    geom = state.geometry
    frame = state.frame
    f_pos_list = Matrix{T}[]
    f_val_list = Matrix{T}[]
    f_unc_list = Union{Nothing, Matrix{T}}[]
    d_pos_list = Matrix{T}[]
    d_dir_list = Matrix{T}[]
    d_val_list = Vector{T}[]
    d_unc_list = Union{Nothing, Vector{T}}[]
    fl_pos_list = Matrix{T}[]
    fl_val_list = Vector{T}[]
    fl_unc_list = Union{Nothing, Vector{T}}[]
    p_pos_list = Matrix{T}[]
    p_val_list = Vector{T}[]
    p_unc_list = Union{Nothing, Vector{T}}[]
    j_pos_list = Matrix{T}[]
    j_val_list = Vector{T}[]
    j_unc_list = Union{Nothing, Vector{T}}[]

    for obs in observations
        if obs isa FieldObservations
            _validate_flux2d_positions(obs.positions, dom, "FieldObservations", geom)
            pos_T = Matrix{T}(obs.positions)
            val_T = Matrix{T}(obs.values)
            unc_T = obs.uncertainties === nothing ? nothing : Matrix{T}(obs.uncertainties)
            push!(f_pos_list, pos_T)
            push!(f_val_list, val_T)
            push!(f_unc_list, unc_T)
        elseif obs isa DirectionalObservations
            _validate_flux2d_positions(obs.positions, dom, "DirectionalObservations", geom)
            pos_T = Matrix{T}(obs.positions)
            dir_T = Matrix{T}(obs.directions)
            local_dir = geom === :planar ? dir_T * frame : dir_T
            val_T = Vector{T}(obs.values)
            unc_T = obs.uncertainties === nothing ? nothing : Vector{T}(obs.uncertainties)
            push!(d_pos_list, pos_T)
            push!(d_dir_list, local_dir)
            push!(d_val_list, val_T)
            push!(d_unc_list, unc_T)
        elseif obs isa FluxObservations
            _validate_flux2d_positions(obs.positions, dom, "FluxObservations", geom)
            push!(fl_pos_list, Matrix{T}(obs.positions))
            push!(fl_val_list, Vector{T}(obs.values))
            push!(
                fl_unc_list,
                obs.uncertainties === nothing ? nothing : Vector{T}(obs.uncertainties),
            )
        elseif obs isa PressureObservations
            _validate_flux2d_positions(obs.positions, dom, "PressureObservations", geom)
            push!(p_pos_list, Matrix{T}(obs.positions))
            push!(p_val_list, Vector{T}(obs.values))
            push!(
                p_unc_list,
                obs.uncertainties === nothing ? nothing : Vector{T}(obs.uncertainties),
            )
        elseif obs isa CurrentObservations
            obs.values isa AbstractVector ||
                throw(ArgumentError("FluxGrid2D requires scalar CurrentObservations"))
            _validate_flux2d_positions(obs.positions, dom, "CurrentObservations", geom)
            push!(j_pos_list, Matrix{T}(obs.positions))
            push!(j_val_list, Vector{T}(obs.values))
            push!(
                j_unc_list,
                obs.uncertainties === nothing ? nothing : Vector{T}(obs.uncertainties),
            )
        else
            throw(
                ArgumentError(
                    "unsupported observation type $(typeof(obs)) for FluxGrid2D"
                )
            )
        end
    end

    # Concatenate per-type blocks into flat arrays for fast level assembly.
    f_pos = isempty(f_pos_list) ? zeros(T, 0, 2) : reduce(vcat, f_pos_list)
    f_val = isempty(f_val_list) ? zeros(T, 0, 3) : reduce(vcat, f_val_list)
    d_pos = isempty(d_pos_list) ? zeros(T, 0, 2) : reduce(vcat, d_pos_list)
    d_dir = isempty(d_dir_list) ? zeros(T, 0, 3) : reduce(vcat, d_dir_list)
    d_val = isempty(d_val_list) ? T[] : reduce(vcat, d_val_list)
    fl_pos = isempty(fl_pos_list) ? zeros(T, 0, 2) : reduce(vcat, fl_pos_list)
    fl_val = isempty(fl_val_list) ? T[] : reduce(vcat, fl_val_list)
    p_pos = isempty(p_pos_list) ? zeros(T, 0, 2) : reduce(vcat, p_pos_list)
    p_val = isempty(p_val_list) ? T[] : reduce(vcat, p_val_list)
    j_pos = isempty(j_pos_list) ? zeros(T, 0, 2) : reduce(vcat, j_pos_list)
    j_val = isempty(j_val_list) ? T[] : reduce(vcat, j_val_list)

    return (;
        f_pos, f_val, f_unc_list,
        d_pos, d_dir, d_val, d_unc_list,
        fl_pos, fl_val, fl_unc_list,
        p_pos, p_val, p_unc_list,
        j_pos, j_val, j_unc_list,
    )
end

function _flatten_unc_matrix(
        vals_list::Vector{Matrix{T}}, unc_list::Vector{Union{Nothing, Matrix{T}}}, default::T
    ) where {T}
    isempty(vals_list) && return zeros(T, 0, 3)
    blocks = Matrix{T}[
        unc_list[i] === nothing ? fill(default, size(vals_list[i])) : unc_list[i]
            for i in eachindex(vals_list)
    ]
    return reduce(vcat, blocks)
end

function _flatten_unc_vector(
        vals_list::Vector{Vector{T}}, unc_list::Vector{Union{Nothing, Vector{T}}}, default::T
    ) where {T}
    isempty(vals_list) && return T[]
    blocks = Vector{T}[
        unc_list[i] === nothing ? fill(default, length(vals_list[i])) : unc_list[i]
            for i in eachindex(vals_list)
    ]
    return reduce(vcat, blocks)
end

function _median_positive(vals::AbstractVector{T}, fallback::T) where {T}
    good = sort!(filter(v -> isfinite(v) && v > 0, vals))
    isempty(good) && return fallback
    return good[cld(length(good), 2)]
end

struct _Flux2DScales{T}
    L0::T
    B0::T
    R_mid::T
    p0::T
    F0::T
    psi_offset::T
    psi_scale::T
    scale_ratio::T
    gauge_val::T
    toroidal_mode::Symbol
    has_pressure::Bool
    vacuum::Bool
    kinematic::Bool
    p_deg::Int
    f_deg::Int
    f_unc::Matrix{T}
    d_unc::Vector{T}
    fl_unc::Vector{T}
    p_unc::Vector{T}
    j_unc::Vector{T}
end

function _Flux2DScales{T}(
        L0::T, B0::T, R_mid::T, p0::T, F0::T, psi_offset::T, psi_scale::T,
        scale_ratio::T, gauge_val::T, toroidal_mode::Symbol, has_pressure::Bool,
        vacuum::Bool, p_deg::Int, f_deg::Int, f_unc::Matrix{T}, d_unc::Vector{T},
        fl_unc::Vector{T}, p_unc::Vector{T}, j_unc::Vector{T},
    ) where {T}
    return _Flux2DScales{T}(
        L0, B0, R_mid, p0, F0, psi_offset, psi_scale, scale_ratio, gauge_val,
        toroidal_mode, has_pressure, vacuum, false, p_deg, f_deg,
        f_unc, d_unc, fl_unc, p_unc, j_unc,
    )
end

struct _Flux2DCtx{T, Rx, Ry}
    state::FluxGrid2D{T}
    physics_name::Symbol
    vacuum::Bool
    kinematic::Bool
    has_pressure::Bool
    toroidal_mode::Symbol
    xs::Rx
    ys::Ry
    n1::Int
    n2::Int
    n_psi::Int
    p_deg::Int
    f_deg::Int
    n_p_active::Int
    n_f_active::Int
    p_has_const::Bool
    offset_p::Int
    offset_f::Int
    n_unknowns::Int
    scales::_Flux2DScales{T}
    w_pde::T
    w_smooth::T
    w_prof::T
    w_gauge::T
    n_int::Int
    n_smooth::Int
    use_gauge::Bool
    b_pol_inv_sig::Vector{T}
    dir_lin_inv_sig::Vector{T}
    psi_inv_sig::Vector{T}
    j_inv_sig::Vector{T}
    b_tor_grad::Vector{_ODILStencil{T}}
    b_tor_stencils::Vector{_ODILStencil{T}}
    b_tor_targets::Vector{T}
    b_tor_inv_sig::Vector{T}
    b_tor_fac::Vector{T}
    dir_nl_grad::Vector{_ODILStencil{T}}
    dir_nl_val::Vector{_ODILStencil{T}}
    dir_nl_tor_fac::Vector{T}
    dir_nl_targets::Vector{T}
    dir_nl_inv_sig::Vector{T}
    p_stencils::Vector{_ODILStencil{T}}
    p_targets::Vector{T}
    p_inv_sig::Vector{T}
    static_rows::Int
    n_res::Int
    lin_I::Vector{Int}
    lin_J::Vector{Int}
    lin_V::Vector{T}
    lin_rhs::Vector{T}
    row_pde_start::Int
    row_tor_start::Int
    row_dir_nl_start::Int
    row_p_start::Int
    cb_vals_p::Vector{T}
    cb_d1_p::Vector{T}
    cb_d2_p::Vector{T}
    cb_vals_f::Vector{T}
    cb_d1_f::Vector{T}
    cb_d2_f::Vector{T}
end

const _Flux2DPhysics = Union{Nothing, VacuumModel, GradShafranovModel}

_odil_is_linear(ctx::_Flux2DCtx) = ctx.kinematic || ctx.vacuum

function _append_smoothness_2d!(
        lin_I::Vector{Int},
        lin_J::Vector{Int},
        lin_V::Vector{T},
        lin_rhs::Vector{T},
        row::Int,
        xs::AbstractRange{T},
        ys::AbstractRange{T},
        offset::Int,
        w_smooth::T,
        curv_scale::T,
        L_char::T,
    ) where {T}
    n1, n2 = length(xs), length(ys)
    inv_hx = inv(step(xs))
    inv_hy = inv(step(ys))
    s_xxx = w_smooth * curv_scale * L_char * inv_hx^3
    s_yyy = w_smooth * curv_scale * L_char * inv_hy^3
    s_bdy_x = T(0.1) * w_smooth * curv_scale * inv_hx^2
    s_bdy_y = T(0.1) * w_smooth * curv_scale * inv_hy^2
    for j in 1:n2, i in 2:(n1 - 2)
        row += 1
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i - 1, j, n1))
        push!(lin_V, -s_xxx)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i, j, n1))
        push!(lin_V, T(3) * s_xxx)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i + 1, j, n1))
        push!(lin_V, -T(3) * s_xxx)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i + 2, j, n1))
        push!(lin_V, s_xxx)
        push!(lin_rhs, zero(T))
    end
    for j in 2:(n2 - 2), i in 1:n1
        row += 1
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i, j - 1, n1))
        push!(lin_V, -s_yyy)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i, j, n1))
        push!(lin_V, T(3) * s_yyy)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i, j + 1, n1))
        push!(lin_V, -T(3) * s_yyy)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i, j + 2, n1))
        push!(lin_V, s_yyy)
        push!(lin_rhs, zero(T))
    end
    for i in (1, n1), j in 2:(n2 - 1)
        row += 1
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i, j - 1, n1))
        push!(lin_V, s_bdy_y)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i, j, n1))
        push!(lin_V, -T(2) * s_bdy_y)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i, j + 1, n1))
        push!(lin_V, s_bdy_y)
        push!(lin_rhs, zero(T))
    end
    for j in (1, n2), i in 2:(n1 - 1)
        row += 1
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i - 1, j, n1))
        push!(lin_V, s_bdy_x)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i, j, n1))
        push!(lin_V, -T(2) * s_bdy_x)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(i + 1, j, n1))
        push!(lin_V, s_bdy_x)
        push!(lin_rhs, zero(T))
    end
    s_cor = T(0.1) * w_smooth * curv_scale * (inv_hx * inv_hy)
    for (ci, di, cj, dj) in (
            (1, 1, 1, 1), (n1, -1, 1, 1), (1, 1, n2, -1), (n1, -1, n2, -1),
        )
        row += 1
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(ci, cj, n1))
        push!(lin_V, s_cor)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(ci + di, cj, n1))
        push!(lin_V, -s_cor)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(ci, cj + dj, n1))
        push!(lin_V, -s_cor)
        push!(lin_I, row); push!(lin_J, offset + _odil_grid_idx(ci + di, cj + dj, n1))
        push!(lin_V, s_cor)
        push!(lin_rhs, zero(T))
    end
    return row
end

function _odil_level_states(state::FluxGrid2D{T}, levels::Int) where {T}
    nx, ny = state.grid_size
    out = FluxGrid2D{T}[]
    for lvl in 1:levels
        denom = 1 << (levels - lvl)
        n1 = min(nx, max(9, round(Int, (nx - 1) / denom) + 1))
        n2 = min(ny, max(9, round(Int, (ny - 1) / denom) + 1))
        lvl == levels && ((n1, n2) = (nx, ny))
        if isempty(out) || out[end].grid_size != (n1, n2)
            push!(
                out,
                FluxGrid2D{T}(
                    state.domain, (n1, n2), state.geometry, state.frame, state.origin
                ),
            )
        end
    end
    return out
end

function _build_flux2d_ctx(
        state::FluxGrid2D{T},
        physics_name::Symbol,
        scales::_Flux2DScales{T},
        solver::ODILSolver,
        data,
    ) where {T}
    xmin, xmax, ymin, ymax = state.domain
    n1, n2 = state.grid_size
    xs = range(xmin, xmax; length = n1)
    ys = range(ymin, ymax; length = n2)
    geom = state.geometry
    n_psi = n1 * n2
    vacuum = scales.vacuum
    kinematic = scales.kinematic
    has_pressure = scales.has_pressure
    toroidal_mode = scales.toroidal_mode
    p_deg = scales.p_deg
    f_deg = scales.f_deg
    p_has_const = has_pressure
    n_p_active = if vacuum || kinematic
        0
    else
        has_pressure ? (p_deg + 1) : p_deg
    end
    n_f_active = if toroidal_mode === :grid
        n_psi
    elseif toroidal_mode === :F || toroidal_mode === :Bz
        f_deg + 1
    else
        0
    end
    offset_p = n_psi
    offset_f = offset_p + n_p_active
    n_unknowns = offset_f + n_f_active

    b_pol_stencils = _ODILStencil{T}[]
    b_pol_targets = T[]
    b_pol_inv_sig = T[]
    b_tor_grad = _ODILStencil{T}[]
    b_tor_stencils = _ODILStencil{T}[]
    b_tor_targets = T[]
    b_tor_inv_sig = T[]
    b_tor_fac = T[]
    empty_stencil = _ODILStencil{T}(Int[], T[])

    c_pol1 = 1
    c_pol2 = geom === :planar ? 2 : 3
    c_tor = geom === :planar ? 3 : 2
    psi_scale = scales.psi_scale
    frame = state.frame

    for m in axes(data.f_pos, 1)
        u, v = data.f_pos[m, 1], data.f_pos[m, 2]
        if geom === :planar
            any(k -> isfinite(data.f_val[m, k]), 1:3) || continue
            dx_p, dy_p = _grad_stencil_2d(xs, ys, u, v)
            for k in 1:3
                vk = data.f_val[m, k]
                isfinite(vk) || continue
                q1, q2, q3 = frame[k, 1], frame[k, 2], frame[k, 3]
                inv_s = inv(scales.f_unc[m, k])
                grad_st = _make_stencil(
                    _combine_stencils(dx_p, dy_p, -q2 * psi_scale, q1 * psi_scale)
                )
                if abs(q3) > eps(T) && toroidal_mode === :grid
                    ist = _interp_stencil_2d(xs, ys, u, v)
                    tor_fac = q3 * scales.B0
                    idx_all = vcat(grad_st.indices, ist.indices .+ offset_f)
                    w_all = vcat(grad_st.weights, tor_fac .* ist.weights)
                    push!(b_pol_stencils, _ODILStencil{T}(idx_all, w_all))
                    push!(b_pol_targets, vk)
                    push!(b_pol_inv_sig, inv_s)
                elseif abs(q3) > eps(T) && toroidal_mode === :Bz
                    push!(b_tor_grad, grad_st)
                    push!(b_tor_stencils, _interp_stencil_2d(xs, ys, u, v))
                    push!(b_tor_fac, q3 * scales.B0)
                    push!(b_tor_targets, vk)
                    push!(b_tor_inv_sig, inv_s)
                else
                    push!(b_pol_stencils, grad_st)
                    push!(b_pol_targets, vk)
                    push!(b_pol_inv_sig, inv_s)
                end
            end
        else
            v1 = data.f_val[m, c_pol1]
            v2 = data.f_val[m, c_pol2]
            if isfinite(v1) || isfinite(v2)
                dx_p, dy_p = _grad_stencil_2d(xs, ys, u, v)
                if isfinite(v1)
                    sc1 = -psi_scale / u
                    push!(
                        b_pol_stencils,
                        _make_stencil([(idx, sc1 * w) for (idx, w) in dy_p]),
                    )
                    push!(b_pol_targets, v1)
                    push!(b_pol_inv_sig, inv(scales.f_unc[m, c_pol1]))
                end
                if isfinite(v2)
                    sc2 = psi_scale / u
                    push!(
                        b_pol_stencils,
                        _make_stencil([(idx, sc2 * w) for (idx, w) in dx_p]),
                    )
                    push!(b_pol_targets, v2)
                    push!(b_pol_inv_sig, inv(scales.f_unc[m, c_pol2]))
                end
            end
            vt = data.f_val[m, c_tor]
            if isfinite(vt) && toroidal_mode === :grid
                ist = _interp_stencil_2d(xs, ys, u, v)
                push!(
                    b_pol_stencils,
                    _ODILStencil{T}(ist.indices .+ offset_f, (scales.F0 / u) .* ist.weights),
                )
                push!(b_pol_targets, vt)
                push!(b_pol_inv_sig, inv(scales.f_unc[m, c_tor]))
            elseif isfinite(vt) && toroidal_mode === :F
                push!(b_tor_grad, empty_stencil)
                push!(b_tor_stencils, _interp_stencil_2d(xs, ys, u, v))
                push!(b_tor_fac, scales.F0 / u)
                push!(b_tor_targets, vt)
                push!(b_tor_inv_sig, inv(scales.f_unc[m, c_tor]))
            end
        end
    end

    dir_lin_stencils = _ODILStencil{T}[]
    dir_lin_targets = T[]
    dir_lin_inv_sig = T[]
    dir_nl_grad = _ODILStencil{T}[]
    dir_nl_val = _ODILStencil{T}[]
    dir_nl_tor_fac = T[]
    dir_nl_targets = T[]
    dir_nl_inv_sig = T[]

    for m in eachindex(data.d_val)
        val = data.d_val[m]
        isfinite(val) || continue
        u, v = data.d_pos[m, 1], data.d_pos[m, 2]
        d1 = data.d_dir[m, c_pol1]
        d2 = data.d_dir[m, c_pol2]
        dt = data.d_dir[m, c_tor]
        dx_p, dy_p = _grad_stencil_2d(xs, ys, u, v)
        cx = d2 * (geom === :planar ? -psi_scale : psi_scale / u)
        cy = d1 * (geom === :planar ? psi_scale : -psi_scale / u)
        grad_st = _make_stencil(_combine_stencils(dx_p, dy_p, cx, cy))
        inv_s = inv(scales.d_unc[m])
        if abs(dt) > eps(T) && toroidal_mode === :grid
            ist = _interp_stencil_2d(xs, ys, u, v)
            tor_fac = geom === :planar ? dt * scales.B0 : dt * scales.F0 / u
            idx_all = vcat(grad_st.indices, ist.indices .+ offset_f)
            w_all = vcat(grad_st.weights, tor_fac .* ist.weights)
            push!(dir_lin_stencils, _ODILStencil{T}(idx_all, w_all))
            push!(dir_lin_targets, val)
            push!(dir_lin_inv_sig, inv_s)
        elseif abs(dt) > eps(T) && (toroidal_mode === :Bz || toroidal_mode === :F)
            tor_fac = geom === :planar ? dt * scales.B0 : dt * scales.F0 / u
            push!(dir_nl_grad, grad_st)
            push!(dir_nl_val, _interp_stencil_2d(xs, ys, u, v))
            push!(dir_nl_tor_fac, tor_fac)
            push!(dir_nl_targets, val)
            push!(dir_nl_inv_sig, inv_s)
        else
            push!(dir_lin_stencils, grad_st)
            push!(dir_lin_targets, val)
            push!(dir_lin_inv_sig, inv_s)
        end
    end

    psi_stencils = _ODILStencil{T}[]
    psi_targets = T[]
    psi_inv_sig = T[]
    for m in eachindex(data.fl_val)
        isfinite(data.fl_val[m]) || continue
        push!(psi_stencils, _interp_stencil_2d(xs, ys, data.fl_pos[m, 1], data.fl_pos[m, 2]))
        push!(psi_targets, data.fl_val[m])
        push!(psi_inv_sig, inv(scales.fl_unc[m]))
    end

    j_stencils = _ODILStencil{T}[]
    j_targets = T[]
    j_inv_sig = T[]
    j_scale = T[]
    inv_mu0 = inv(T(μ₀))
    for m in eachindex(data.j_val)
        isfinite(data.j_val[m]) || continue
        u, v = data.j_pos[m, 1], data.j_pos[m, 2]
        push!(j_stencils, _make_stencil(_pde_stencil_at_point(xs, ys, u, v, geom)))
        push!(j_targets, data.j_val[m])
        push!(j_inv_sig, inv(scales.j_unc[m]))
        push!(j_scale, geom === :planar ? -psi_scale * inv_mu0 : -psi_scale * inv_mu0 / u)
    end

    p_stencils = _ODILStencil{T}[]
    p_targets = T[]
    p_inv_sig = T[]
    if has_pressure
        for m in eachindex(data.p_val)
            isfinite(data.p_val[m]) || continue
            push!(p_stencils, _interp_stencil_2d(xs, ys, data.p_pos[m, 1], data.p_pos[m, 2]))
            push!(p_targets, data.p_val[m])
            push!(p_inv_sig, inv(scales.p_unc[m]))
        end
    end

    n_obs = length(b_pol_targets) + length(b_tor_targets) + length(dir_lin_targets) +
        length(dir_nl_targets) + length(p_targets) + length(psi_targets) +
        length(j_targets)
    n_int = (n1 - 2) * (n2 - 2)
    n_pde_rows = kinematic ? 0 : n_int
    n_smooth_base = (n1 - 3) * n2 + n1 * (n2 - 3) + 2 * (n1 - 2) + 2 * (n2 - 2) + 4
    n_smooth = toroidal_mode === :grid ? 2 * n_smooth_base : n_smooth_base
    n_obs_f = T(max(1, n_obs))
    w_pde = T(solver.pde_weight) * scales.scale_ratio * sqrt(n_obs_f / T(n_int))
    w_smooth = sqrt(T(solver.smoothness)) * scales.scale_ratio * sqrt(n_obs_f / T(n_smooth))
    w_prof = sqrt(T(solver.profile_regularization)) * scales.scale_ratio * sqrt(n_obs_f)
    use_gauge = isempty(psi_targets)
    w_gauge = scales.scale_ratio * sqrt(n_obs_f)

    lin_I = Int[]
    lin_J = Int[]
    lin_V = T[]
    lin_rhs = T[]
    row = 0

    for m in eachindex(b_pol_targets)
        row += 1
        inv_s = b_pol_inv_sig[m]
        _push_pairs!(lin_I, lin_J, lin_V, row, b_pol_stencils[m], inv_s)
        push!(lin_rhs, inv_s * b_pol_targets[m])
    end
    for m in eachindex(dir_lin_targets)
        row += 1
        inv_s = dir_lin_inv_sig[m]
        _push_pairs!(lin_I, lin_J, lin_V, row, dir_lin_stencils[m], inv_s)
        push!(lin_rhs, inv_s * dir_lin_targets[m])
    end
    for m in eachindex(psi_targets)
        row += 1
        inv_s = psi_inv_sig[m]
        _push_pairs!(lin_I, lin_J, lin_V, row, psi_stencils[m], inv_s * psi_scale)
        push!(lin_rhs, inv_s * (psi_targets[m] - scales.psi_offset))
    end
    for m in eachindex(j_targets)
        row += 1
        inv_s = j_inv_sig[m]
        _push_pairs!(lin_I, lin_J, lin_V, row, j_stencils[m], inv_s * j_scale[m])
        push!(lin_rhs, inv_s * j_targets[m])
    end

    # 3rd-order physically scaled interior smoothness + light boundary/corner stabilization
    L_char = sqrt((xmax - xmin) * (ymax - ymin))
    curv_scale = (L_char / (scales.R_mid * scales.B0)) * psi_scale
    row = _append_smoothness_2d!(
        lin_I, lin_J, lin_V, lin_rhs, row, xs, ys, 0, w_smooth, curv_scale, L_char
    )
    if toroidal_mode === :grid
        row = _append_smoothness_2d!(
            lin_I, lin_J, lin_V, lin_rhs, row, xs, ys, offset_f, w_smooth, L_char, L_char
        )
    end

    for k in 1:n_p_active
        p_has_const && k == 1 && continue
        row += 1
        push!(lin_I, row); push!(lin_J, offset_p + k); push!(lin_V, w_prof)
        push!(lin_rhs, zero(T))
    end
    if toroidal_mode !== :grid
        for k in 1:n_f_active
            (toroidal_mode === :Bz || toroidal_mode === :F) && k == 1 && continue
            row += 1
            push!(lin_I, row); push!(lin_J, offset_f + k); push!(lin_V, w_prof)
            push!(lin_rhs, zero(T))
        end
    end
    if use_gauge
        row += 1
        push!(lin_I, row)
        push!(lin_J, _odil_grid_idx(cld(n1, 2), cld(n2, 2), n1))
        push!(lin_V, w_gauge)
        push!(lin_rhs, w_gauge * scales.gauge_val)
    end

    static_rows = row
    row_pde_start = static_rows + 1
    row_tor_start = row_pde_start + n_pde_rows
    row_dir_nl_start = row_tor_start + length(b_tor_targets)
    row_p_start = row_dir_nl_start + length(dir_nl_targets)
    n_res = row_p_start + length(p_targets) - 1

    max_p_buf = max(1, p_deg + 1)
    max_f_buf = max(1, f_deg + 1)
    return _Flux2DCtx{T, typeof(xs), typeof(ys)}(
        state, physics_name, vacuum, kinematic, has_pressure, toroidal_mode,
        xs, ys, n1, n2, n_psi, p_deg, f_deg,
        n_p_active, n_f_active, p_has_const, offset_p, offset_f, n_unknowns,
        scales, w_pde, w_smooth, w_prof, w_gauge, n_int, n_smooth, use_gauge,
        b_pol_inv_sig, dir_lin_inv_sig, psi_inv_sig, j_inv_sig,
        b_tor_grad, b_tor_stencils, b_tor_targets, b_tor_inv_sig, b_tor_fac,
        dir_nl_grad, dir_nl_val, dir_nl_tor_fac, dir_nl_targets, dir_nl_inv_sig,
        p_stencils, p_targets, p_inv_sig,
        static_rows, n_res, lin_I, lin_J, lin_V, lin_rhs,
        row_pde_start, row_tor_start, row_dir_nl_start, row_p_start,
        zeros(T, max_p_buf), zeros(T, max_p_buf), zeros(T, max_p_buf),
        zeros(T, max_f_buf), zeros(T, max_f_buf), zeros(T, max_f_buf),
    )
end

@inline function _eval_p_source(ctx::_Flux2DCtx{T}, z::Vector{T}, u::T) where {T}
    if ctx.vacuum || ctx.n_p_active == 0
        return zero(T), zero(T), zero(T)
    end
    vals, d1, d2 = ctx.cb_vals_p, ctx.cb_d1_p, ctx.cb_d2_p
    if ctx.state.geometry === :planar || ctx.has_pressure
        _chebyshev_basis_vdd!(vals, d1, d2, ctx.p_deg, u)
        s0 = zero(T); s1 = zero(T); s2 = zero(T)
        if ctx.p_has_const
            @inbounds for k in 1:(ctx.p_deg + 1)
                ck = z[ctx.offset_p + k]
                s0 += ck * vals[k]
                s1 += ck * d1[k]
                s2 += ck * d2[k]
            end
        else
            @inbounds for k in 2:(ctx.p_deg + 1)
                ck = z[ctx.offset_p + k - 1]
                s0 += ck * vals[k]
                s1 += ck * d1[k]
                s2 += ck * d2[k]
            end
        end
        return s0, s1, s2
    end
    _chebyshev_basis_vdd!(vals, d1, d2, ctx.p_deg - 1, u)
    s1 = zero(T); s2 = zero(T)
    @inbounds for k in 1:ctx.n_p_active
        ck = z[ctx.offset_p + k]
        s1 += ck * vals[k]
        s2 += ck * d1[k]
    end
    return zero(T), s1, s2
end

@inline function _eval_f_source(ctx::_Flux2DCtx{T}, z::Vector{T}, u::T) where {T}
    ctx.n_f_active == 0 && return zero(T), zero(T), zero(T)
    vals, d1, d2 = ctx.cb_vals_f, ctx.cb_d1_f, ctx.cb_d2_f
    _chebyshev_basis_vdd!(vals, d1, d2, ctx.f_deg, u)
    s0 = zero(T); s1 = zero(T); s2 = zero(T)
    @inbounds for k in 1:ctx.n_f_active
        ck = z[ctx.offset_f + k]
        s0 += ck * vals[k]
        s1 += ck * d1[k]
        s2 += ck * d2[k]
    end
    return s0, s1, s2
end

function _odil_eval_residual!(r::Vector{T}, z::Vector{T}, ctx::_Flux2DCtx{T}) where {T}
    fill!(r, zero(T))
    @inbounds for k in eachindex(ctx.lin_I, ctx.lin_J, ctx.lin_V)
        r[ctx.lin_I[k]] += ctx.lin_V[k] * z[ctx.lin_J[k]]
    end
    @inbounds for i in 1:ctx.static_rows
        r[i] -= ctx.lin_rhs[i]
    end

    sc_ = ctx.scales
    n1, n2 = ctx.n1, ctx.n2
    inv_hx = inv(step(ctx.xs))
    inv_hy = inv(step(ctx.ys))
    inv_hx2 = inv_hx^2
    inv_hy2 = inv_hy^2
    p_fac_planar = sc_.B0^2 / sc_.psi_scale
    F_fac_axi = sc_.F0^2 / sc_.psi_scale
    geom = ctx.state.geometry
    row = ctx.row_pde_start - 1

    if !ctx.kinematic
        @inbounds for j in 2:(n2 - 1), i in 2:(n1 - 1)
            row += 1
            c = _odil_grid_idx(i, j, n1)
            u = z[c]
            lap = -T(2) * (inv_hx2 + inv_hy2) * u +
                inv_hy2 * (z[_odil_grid_idx(i, j - 1, n1)] + z[_odil_grid_idx(i, j + 1, n1)])
            if geom === :planar
                lap += inv_hx2 * (
                    z[_odil_grid_idx(i - 1, j, n1)] + z[_odil_grid_idx(i + 1, j, n1)]
                )
                _, p1, _ = _eval_p_source(ctx, z, u)
                r[row] = ctx.w_pde * (sc_.L0 / sc_.B0) *
                    (sc_.psi_scale * lap + p_fac_planar * p1)
            else
                R = ctx.xs[i]
                dR_fac = inv(R) * T(0.5) * inv_hx
                lap += (inv_hx2 + dR_fac) * z[_odil_grid_idx(i - 1, j, n1)] +
                    (inv_hx2 - dR_fac) * z[_odil_grid_idx(i + 1, j, n1)]
                _, p1, _ = _eval_p_source(ctx, z, u)
                ff = zero(T)
                if !ctx.vacuum && ctx.toroidal_mode === :F
                    f0, f1, _ = _eval_f_source(ctx, z, u)
                    ff = F_fac_axi * f0 * f1
                end
                r[row] = ctx.w_pde * (sc_.L0 / (R * sc_.B0)) *
                    (sc_.psi_scale * lap + (R^2 * p_fac_planar) * p1 + ff)
            end
        end
    end

    row = ctx.row_tor_start - 1
    for m in eachindex(ctx.b_tor_targets)
        row += 1
        u = _eval_stencil(ctx.b_tor_stencils[m], z)
        f0, _, _ = _eval_f_source(ctx, z, u)
        pred = _eval_stencil(ctx.b_tor_grad[m], z) + ctx.b_tor_fac[m] * f0
        r[row] = ctx.b_tor_inv_sig[m] * (pred - ctx.b_tor_targets[m])
    end

    row = ctx.row_dir_nl_start - 1
    for m in eachindex(ctx.dir_nl_targets)
        row += 1
        u = _eval_stencil(ctx.dir_nl_val[m], z)
        f0, _, _ = _eval_f_source(ctx, z, u)
        pred = _eval_stencil(ctx.dir_nl_grad[m], z) + ctx.dir_nl_tor_fac[m] * f0
        r[row] = ctx.dir_nl_inv_sig[m] * (pred - ctx.dir_nl_targets[m])
    end

    row = ctx.row_p_start - 1
    for m in eachindex(ctx.p_targets)
        row += 1
        u = _eval_stencil(ctx.p_stencils[m], z)
        p_t, _, _ = _eval_p_source(ctx, z, u)
        if geom === :planar
            f0, _, _ = _eval_f_source(ctx, z, u)
            pred = sc_.p0 * (p_t - T(0.5) * f0 * f0)
        else
            pred = sc_.p0 * p_t
        end
        r[row] = ctx.p_inv_sig[m] * (pred - ctx.p_targets[m])
    end
    return r
end

function _odil_eval_residual_and_jacobian!(
        r::Vector{T}, z::Vector{T}, ctx::_Flux2DCtx{T}
    ) where {T}
    fill!(r, zero(T))
    I = copy(ctx.lin_I)
    J = copy(ctx.lin_J)
    V = copy(ctx.lin_V)
    @inbounds for k in eachindex(ctx.lin_I, ctx.lin_J, ctx.lin_V)
        r[ctx.lin_I[k]] += ctx.lin_V[k] * z[ctx.lin_J[k]]
    end
    @inbounds for i in 1:ctx.static_rows
        r[i] -= ctx.lin_rhs[i]
    end

    sc_ = ctx.scales
    n1, n2 = ctx.n1, ctx.n2
    inv_hx = inv(step(ctx.xs))
    inv_hy = inv(step(ctx.ys))
    inv_hx2 = inv_hx^2
    inv_hy2 = inv_hy^2
    p_fac_planar = sc_.B0^2 / sc_.psi_scale
    F_fac_axi = sc_.F0^2 / sc_.psi_scale
    geom = ctx.state.geometry
    row = ctx.row_pde_start - 1

    if !ctx.kinematic
        @inbounds for j in 2:(n2 - 1), i in 2:(n1 - 1)
            row += 1
            c = _odil_grid_idx(i, j, n1)
            u = z[c]
            cm = _odil_grid_idx(i - 1, j, n1)
            cp = _odil_grid_idx(i + 1, j, n1)
            cd = _odil_grid_idx(i, j - 1, n1)
            cu = _odil_grid_idx(i, j + 1, n1)
            _, p1, p2 = _eval_p_source(ctx, z, u)
            if geom === :planar
                sc = ctx.w_pde * (sc_.L0 / sc_.B0)
                lap = -T(2) * (inv_hx2 + inv_hy2) * u +
                    inv_hx2 * (z[cm] + z[cp]) + inv_hy2 * (z[cd] + z[cu])
                r[row] = sc * (sc_.psi_scale * lap + p_fac_planar * p1)
                j_diag = sc * (
                    -T(2) * sc_.psi_scale * (inv_hx2 + inv_hy2) + p_fac_planar * p2
                )
                push!(I, row); push!(J, c); push!(V, j_diag)
                push!(I, row); push!(J, cm); push!(V, sc * sc_.psi_scale * inv_hx2)
                push!(I, row); push!(J, cp); push!(V, sc * sc_.psi_scale * inv_hx2)
                push!(I, row); push!(J, cd); push!(V, sc * sc_.psi_scale * inv_hy2)
                push!(I, row); push!(J, cu); push!(V, sc * sc_.psi_scale * inv_hy2)
                if !ctx.vacuum && ctx.n_p_active > 0
                    d_fac = sc * p_fac_planar
                    col_shift = ctx.p_has_const ? 0 : -1
                    for k in 2:(ctx.p_deg + 1)
                        val = d_fac * ctx.cb_d1_p[k]
                        iszero(val) || (
                            push!(I, row);
                            push!(J, ctx.offset_p + k + col_shift);
                            push!(V, val)
                        )
                    end
                end
            else
                R = ctx.xs[i]
                sc = ctx.w_pde * (sc_.L0 / (R * sc_.B0))
                dR_fac = inv(R) * T(0.5) * inv_hx
                w_m = inv_hx2 + dR_fac
                w_p = inv_hx2 - dR_fac
                lap = -T(2) * (inv_hx2 + inv_hy2) * u +
                    w_m * z[cm] + w_p * z[cp] + inv_hy2 * (z[cd] + z[cu])
                r_p_fac = R^2 * p_fac_planar
                ff = zero(T)
                dff_du = zero(T)
                if !ctx.vacuum && ctx.toroidal_mode === :F
                    f0, f1, f2 = _eval_f_source(ctx, z, u)
                    ff = F_fac_axi * f0 * f1
                    dff_du = F_fac_axi * (f1 * f1 + f0 * f2)
                    df_sc = sc * F_fac_axi
                    for k in 1:ctx.n_f_active
                        val = df_sc * (ctx.cb_vals_f[k] * f1 + f0 * ctx.cb_d1_f[k])
                        iszero(val) || (
                            push!(I, row); push!(J, ctx.offset_f + k); push!(V, val)
                        )
                    end
                end
                r[row] = sc * (sc_.psi_scale * lap + r_p_fac * p1 + ff)
                j_diag = sc * (
                    -T(2) * sc_.psi_scale * (inv_hx2 + inv_hy2) + r_p_fac * p2 + dff_du
                )
                push!(I, row); push!(J, c); push!(V, j_diag)
                push!(I, row); push!(J, cm); push!(V, sc * sc_.psi_scale * w_m)
                push!(I, row); push!(J, cp); push!(V, sc * sc_.psi_scale * w_p)
                push!(I, row); push!(J, cd); push!(V, sc * sc_.psi_scale * inv_hy2)
                push!(I, row); push!(J, cu); push!(V, sc * sc_.psi_scale * inv_hy2)
                if !ctx.vacuum && ctx.n_p_active > 0
                    d_fac = sc * r_p_fac
                    if ctx.has_pressure
                        for k in 2:(ctx.p_deg + 1)
                            val = d_fac * ctx.cb_d1_p[k]
                            iszero(val) || (
                                push!(I, row); push!(J, ctx.offset_p + k); push!(V, val)
                            )
                        end
                    else
                        for k in 1:ctx.n_p_active
                            val = d_fac * ctx.cb_vals_p[k]
                            iszero(val) || (
                                push!(I, row); push!(J, ctx.offset_p + k); push!(V, val)
                            )
                        end
                    end
                end
            end
        end
    end

    row = ctx.row_tor_start - 1
    for m in eachindex(ctx.b_tor_targets)
        row += 1
        gst = ctx.b_tor_grad[m]
        st = ctx.b_tor_stencils[m]
        fac = ctx.b_tor_fac[m]
        inv_s = ctx.b_tor_inv_sig[m]
        u = _eval_stencil(st, z)
        f0, f1, _ = _eval_f_source(ctx, z, u)
        pred = _eval_stencil(gst, z) + fac * f0
        r[row] = inv_s * (pred - ctx.b_tor_targets[m])
        _push_pairs!(I, J, V, row, gst, inv_s)
        _push_pairs!(I, J, V, row, st, inv_s * fac * f1)
        df_fac = inv_s * fac
        @inbounds for k in 1:ctx.n_f_active
            val = df_fac * ctx.cb_vals_f[k]
            iszero(val) || (push!(I, row); push!(J, ctx.offset_f + k); push!(V, val))
        end
    end

    row = ctx.row_dir_nl_start - 1
    for m in eachindex(ctx.dir_nl_targets)
        row += 1
        gst = ctx.dir_nl_grad[m]
        vst = ctx.dir_nl_val[m]
        tfac = ctx.dir_nl_tor_fac[m]
        inv_s = ctx.dir_nl_inv_sig[m]
        u = _eval_stencil(vst, z)
        f0, f1, _ = _eval_f_source(ctx, z, u)
        pred = _eval_stencil(gst, z) + tfac * f0
        r[row] = inv_s * (pred - ctx.dir_nl_targets[m])
        _push_pairs!(I, J, V, row, gst, inv_s)
        _push_pairs!(I, J, V, row, vst, inv_s * tfac * f1)
        df_fac = inv_s * tfac
        @inbounds for k in 1:ctx.n_f_active
            val = df_fac * ctx.cb_vals_f[k]
            iszero(val) || (push!(I, row); push!(J, ctx.offset_f + k); push!(V, val))
        end
    end

    row = ctx.row_p_start - 1
    for m in eachindex(ctx.p_targets)
        row += 1
        st = ctx.p_stencils[m]
        u = _eval_stencil(st, z)
        p_t, p1, _ = _eval_p_source(ctx, z, u)
        inv_s = ctx.p_inv_sig[m]
        if geom === :planar
            f0, f1, _ = _eval_f_source(ctx, z, u)
            pred = sc_.p0 * (p_t - T(0.5) * f0 * f0)
            r[row] = inv_s * (pred - ctx.p_targets[m])
            _push_pairs!(I, J, V, row, st, inv_s * sc_.p0 * (p1 - f0 * f1))
            if ctx.p_has_const
                dp_fac = inv_s * sc_.p0
                @inbounds for k in 1:(ctx.p_deg + 1)
                    val = dp_fac * ctx.cb_vals_p[k]
                    iszero(val) || (
                        push!(I, row); push!(J, ctx.offset_p + k); push!(V, val)
                    )
                end
            end
            df_fac = -inv_s * sc_.p0 * f0
            @inbounds for k in 1:ctx.n_f_active
                val = df_fac * ctx.cb_vals_f[k]
                iszero(val) || (push!(I, row); push!(J, ctx.offset_f + k); push!(V, val))
            end
        else
            pred = sc_.p0 * p_t
            r[row] = inv_s * (pred - ctx.p_targets[m])
            _push_pairs!(I, J, V, row, st, inv_s * sc_.p0 * p1)
            if ctx.has_pressure
                dp_fac = inv_s * sc_.p0
                @inbounds for k in 1:(ctx.p_deg + 1)
                    val = dp_fac * ctx.cb_vals_p[k]
                    iszero(val) || (
                        push!(I, row); push!(J, ctx.offset_p + k); push!(V, val)
                    )
                end
            end
        end
    end

    return r, sparse(I, J, V, ctx.n_res, ctx.n_unknowns)
end

function _flux2d_warm_start(
        state::FluxGrid2D{T},
        vacuum::Bool,
        toroidal_mode::Symbol,
        L0::T,
        B0::T,
        R_mid::T,
        p0::T,
        F0::T,
        scale_ratio::T,
        solver::ODILSolver,
        data,
        f_unc::Matrix{T},
        d_unc::Vector{T},
        fl_unc::Vector{T},
        j_unc::Vector{T},
    ) where {T}
    psi_scale_tmp = max(R_mid * B0 * L0, eps(T))
    ws_f_deg = toroidal_mode === :none ? -1 : 0
    sc_lin = _Flux2DScales{T}(
        L0, B0, R_mid, p0, F0,
        zero(T), psi_scale_tmp, scale_ratio, zero(T),
        toroidal_mode, false, vacuum, vacuum ? 0 : 1, ws_f_deg,
        f_unc, d_unc, fl_unc, T[], j_unc,
    )
    ctx_lin = _build_flux2d_ctx(state, :warm_start, sc_lin, solver, data)
    z0 = zeros(T, ctx_lin.n_unknowns)
    r, J = _odil_eval_residual_and_jacobian!(
        Vector{T}(undef, ctx_lin.n_res), z0, ctx_lin
    )
    H = J' * J
    g = J' * r
    d = [max(H[k, k], one(T)) for k in 1:ctx_lin.n_unknowns]
    dz, ok = _solve_normal_eq(H, g, d, T(1.0e-10), solver.linsolve)
    sol = ok ? dz : z0
    n1, n2 = state.grid_size
    psi_init = reshape(sol[1:ctx_lin.n_psi], n1, n2) .* psi_scale_tmp
    c1_phys = (!vacuum && ctx_lin.n_p_active > 0) ?
        sol[ctx_lin.offset_p + 1] * (p0 / psi_scale_tmp) : nothing
    f0_init = ctx_lin.n_f_active > 0 ?
        sol[ctx_lin.offset_f + 1] * (toroidal_mode === :Bz ? B0 : F0) : nothing
    return psi_init, c1_phys, f0_init
end

function _odil_prepare(
        state0::FluxGrid2D{T},
        physics::_Flux2DPhysics,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        initial_state,
    ) where {T}
    if physics isa VacuumModel && any(o -> o isa PressureObservations, observations)
        throw(
            ArgumentError(
                "PressureObservations is not supported with VacuumModel; " *
                    "use GradShafranovModel instead"
            )
        )
    end
    if physics === nothing && any(o -> o isa PressureObservations, observations)
        throw(ArgumentError("PressureObservations requires GradShafranovModel"))
    end
    data = _collect_flux2d_obs(state0, observations)
    geom = state0.geometry
    xmin, xmax, ymin, ymax = state0.domain
    L0 = max(xmax - xmin, ymax - ymin)
    R_mid = geom === :axisymmetric ? (xmin + xmax) / T(2) : one(T)

    b_fin = vcat(filter(isfinite, vec(data.f_val)), filter(isfinite, data.d_val))
    B0 = isempty(b_fin) ? one(T) : max(norm(b_fin) / sqrt(T(length(b_fin))), T(1.0e-15))
    p0 = B0^2 / T(μ₀)
    F0 = R_mid * B0
    psi_char = max(R_mid * B0 * L0, eps(T))

    f_unc = _flatten_unc_matrix(
        Matrix{T}[Matrix{T}(o.values) for o in observations if o isa FieldObservations],
        data.f_unc_list,
        B0,
    )
    d_unc = _flatten_unc_vector(
        Vector{T}[Vector{T}(o.values) for o in observations if o isa DirectionalObservations],
        data.d_unc_list,
        B0,
    )
    sigma_samples = T[]
    for k in eachindex(data.f_val)
        isfinite(data.f_val[k]) && push!(sigma_samples, f_unc[k])
    end
    for k in eachindex(data.d_val)
        isfinite(data.d_val[k]) && push!(sigma_samples, d_unc[k])
    end
    ref_sigma_B = _median_positive(sigma_samples, B0)
    scale_ratio = B0 / ref_sigma_B

    fl_unc = _flatten_unc_vector(
        Vector{T}[Vector{T}(o.values) for o in observations if o isa FluxObservations],
        data.fl_unc_list,
        psi_char * T(1.0e-3) * (ref_sigma_B / B0),
    )
    j_char = max(B0 / (T(μ₀) * L0), eps(T))
    j_unc = _flatten_unc_vector(
        Vector{T}[Vector{T}(o.values) for o in observations if o isa CurrentObservations],
        data.j_unc_list,
        j_char * (ref_sigma_B / B0),
    )
    p_ref = let g = filter(isfinite, data.p_val)
        if isempty(g)
            p0
        else
            p_span = (maximum(g) - minimum(g)) / T(2)
            p_span > p0 * T(1.0e-6) ? min(p0, p_span) : p0
        end
    end
    p_unc = _flatten_unc_vector(
        Vector{T}[Vector{T}(o.values) for o in observations if o isa PressureObservations],
        data.p_unc_list,
        p_ref * (ref_sigma_B / B0),
    )

    kinematic = physics === nothing
    vacuum = physics isa VacuumModel
    physics_name = kinematic ? :none : (vacuum ? :vacuum : :grad_shafranov)
    has_pressure = !isempty(data.p_val)
    c_tor = geom === :planar ? 3 : 2
    has_tor_field = if geom === :planar
        any(axes(data.f_val, 1)) do m
            any(k -> isfinite(data.f_val[m, k]) && abs(state0.frame[k, 3]) > eps(T), 1:3)
        end
    else
        any(isfinite, view(data.f_val, :, 2))
    end
    has_tor_data = has_tor_field || any(
        m -> isfinite(data.d_val[m]) && abs(data.d_dir[m, c_tor]) > eps(T),
        eachindex(data.d_val),
    )
    p_deg = (vacuum || kinematic) ? 0 : physics.pressure_degree
    axial_deg_req = kinematic ? -1 : (vacuum ? (has_tor_data ? 0 : -1) : physics.axial_degree)
    toroidal_mode = if kinematic
        has_tor_data ? :grid : :none
    elseif has_tor_data && axial_deg_req >= 0
        geom === :planar ? :Bz : :F
    else
        :none
    end
    f_deg = (toroidal_mode === :none || toroidal_mode === :grid) ? -1 :
        max(0, axial_deg_req)

    init_flux = initial_state isa NamedTuple ? get(initial_state, :flux, nothing) :
        initial_state
    init_p = initial_state isa NamedTuple ?
        get(initial_state, :pressure_coefficients, nothing) : nothing
    init_f = initial_state isa NamedTuple ?
        get(initial_state, :axial_coefficients, nothing) : nothing
    init_off = initial_state isa NamedTuple ?
        get(initial_state, :flux_offset, nothing) : nothing
    init_sc = initial_state isa NamedTuple ?
        get(initial_state, :flux_scale, nothing) : nothing

    n1_0, n2_0 = state0.grid_size
    xs_0 = range(xmin, xmax; length = n1_0)
    ys_0 = range(ymin, ymax; length = n2_0)
    c1_phys = nothing
    f0_init = nothing
    psi_init = if init_flux isa AbstractMatrix
        xs_in = range(xmin, xmax; length = size(init_flux, 1))
        ys_in = range(ymin, ymax; length = size(init_flux, 2))
        _prolongate_grid_2d(T.(init_flux), xs_in, ys_in, xs_0, ys_0)
    elseif init_flux !== nothing
        [T(init_flux(u, v)) for u in xs_0, v in ys_0]
    elseif kinematic
        zeros(T, n1_0, n2_0)
    else
        psi_ws, c1_phys, f0_init = _flux2d_warm_start(
            state0, vacuum, toroidal_mode, L0, B0, R_mid, p0, F0,
            scale_ratio, solver, data, f_unc, d_unc, fl_unc, j_unc,
        )
        psi_ws
    end
    all(isfinite, psi_init) ||
        throw(ArgumentError("initial_state flux must be finite"))

    if init_off !== nothing
        isfinite(init_off) ||
            throw(ArgumentError("initial_state flux_offset must be finite"))
    end
    if init_sc !== nothing
        isfinite(init_sc) && init_sc > 0 ||
            throw(ArgumentError("initial_state flux_scale must be finite and positive"))
    end
    psi_offset, psi_scale = if init_off !== nothing && init_sc !== nothing
        T(init_off), T(init_sc)
    elseif kinematic && init_flux === nothing
        init_off === nothing ? zero(T) : T(init_off),
            init_sc === nothing ? psi_char : T(init_sc)
    else
        pmin, pmax = extrema(psi_init)
        off = init_off === nothing ? (pmin + pmax) / T(2) : T(init_off)
        sc = if init_sc === nothing
            max((pmax - pmin) / T(2), psi_char * T(1.0e-8)) * T(1.1)
        else
            T(init_sc)
        end
        off, sc
    end
    ic0, jc0 = cld(n1_0, 2), cld(n2_0, 2)
    gauge_val = (psi_init[ic0, jc0] - psi_offset) / psi_scale

    scales = _Flux2DScales{T}(
        L0, B0, R_mid, p0, F0, psi_offset, psi_scale, scale_ratio, gauge_val,
        toroidal_mode, has_pressure, vacuum, kinematic, p_deg, f_deg,
        f_unc, d_unc, fl_unc, p_unc, j_unc,
    )
    ctx0 = _build_flux2d_ctx(state0, physics_name, scales, solver, data)
    z0 = zeros(T, ctx0.n_unknowns)
    @inbounds z0[1:ctx0.n_psi] .= (vec(psi_init) .- psi_offset) ./ psi_scale

    if init_p !== nothing && ctx0.n_p_active > 0
        ip = T.(init_p)
        if geom === :planar && !ctx0.p_has_const
            len = min(ctx0.n_p_active, length(ip) - 1)
            len > 0 && (z0[(ctx0.offset_p + 1):(ctx0.offset_p + len)] .= ip[2:(len + 1)] ./ p0)
        else
            len = min(ctx0.n_p_active, length(ip))
            z0[(ctx0.offset_p + 1):(ctx0.offset_p + len)] .= ip[1:len] ./ p0
        end
    elseif c1_phys !== nothing && ctx0.n_p_active > 0
        c1_sc = c1_phys * psi_scale / p0
        if ctx0.has_pressure
            p_fin = filter(isfinite, data.p_val)
            !isempty(p_fin) && (z0[ctx0.offset_p + 1] = sum(p_fin) / (T(length(p_fin)) * p0))
            ctx0.p_deg >= 1 && (z0[ctx0.offset_p + 2] = c1_sc)
        else
            z0[ctx0.offset_p + 1] = c1_sc
        end
    end

    if toroidal_mode !== :grid
        if init_f !== nothing && ctx0.n_f_active > 0
            if_ = T.(init_f)
            f_sc = toroidal_mode === :Bz ? B0 : F0
            len = min(ctx0.n_f_active, length(if_))
            z0[(ctx0.offset_f + 1):(ctx0.offset_f + len)] .= if_[1:len] ./ f_sc
        elseif f0_init !== nothing && ctx0.n_f_active > 0
            f_sc = toroidal_mode === :Bz ? B0 : F0
            z0[ctx0.offset_f + 1] = f0_init / f_sc
        elseif (toroidal_mode === :Bz || toroidal_mode === :F) && ctx0.n_f_active > 0
            tor_fin = if geom === :planar
                T[
                    sum(
                        state0.frame[k, 3] * data.f_val[m, k]
                            for k in 1:3 if abs(state0.frame[k, 3]) > eps(T)
                    )
                        for m in axes(data.f_val, 1)
                        if all(
                            k -> abs(state0.frame[k, 3]) <= eps(T) ||
                            isfinite(data.f_val[m, k]),
                            1:3,
                        )
                ]
            else
                T[
                    data.f_val[m, 2] * data.f_pos[m, 1]
                        for m in axes(data.f_pos, 1) if isfinite(data.f_val[m, 2])
                ]
            end
            if !isempty(tor_fin)
                f_sc = toroidal_mode === :Bz ? B0 : F0
                z0[ctx0.offset_f + 1] = sum(tor_fin) / (T(length(tor_fin)) * f_sc)
            end
        end
    end

    meta = (; data, physics_name)
    return scales, z0, meta
end

function _odil_build_level_ctx(
        state::FluxGrid2D{T},
        physics::_Flux2DPhysics,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        scales::_Flux2DScales{T},
        meta,
    ) where {T}
    return _build_flux2d_ctx(state, meta.physics_name, scales, solver, meta.data)
end

function _odil_prolongate_z(
        z_prev::Vector{T}, ctx_prev::_Flux2DCtx{T}, ctx_next::_Flux2DCtx{T}
    ) where {T}
    psi_prev = reshape(z_prev[1:ctx_prev.n_psi], ctx_prev.n1, ctx_prev.n2)
    psi_next = _prolongate_grid_2d(
        psi_prev, ctx_prev.xs, ctx_prev.ys, ctx_next.xs, ctx_next.ys
    )
    z0 = zeros(T, ctx_next.n_unknowns)
    @inbounds z0[1:ctx_next.n_psi] .= vec(psi_next)
    if ctx_next.toroidal_mode === :grid
        f_prev = reshape(
            z_prev[(ctx_prev.offset_f + 1):ctx_prev.n_unknowns],
            ctx_prev.n1, ctx_prev.n2,
        )
        f_next = _prolongate_grid_2d(
            f_prev, ctx_prev.xs, ctx_prev.ys, ctx_next.xs, ctx_next.ys
        )
        @inbounds z0[(ctx_next.offset_f + 1):ctx_next.n_unknowns] .= vec(f_next)
    else
        @inbounds z0[(ctx_next.offset_p + 1):ctx_next.n_unknowns] .=
            z_prev[(ctx_prev.offset_p + 1):ctx_prev.n_unknowns]
    end
    return z0
end

function _extract_flux2d_profiles(z::Vector{T}, ctx::_Flux2DCtx{T}) where {T}
    sc_ = ctx.scales
    p_coeffs = if ctx.vacuum || ctx.n_p_active == 0
        T[]
    elseif ctx.state.geometry === :planar
        if ctx.p_has_const
            sc_.p0 .* z[(ctx.offset_p + 1):(ctx.offset_p + ctx.p_deg + 1)]
        else
            vcat(zero(T), sc_.p0 .* z[(ctx.offset_p + 1):(ctx.offset_p + ctx.n_p_active)])
        end
    elseif ctx.has_pressure
        sc_.p0 .* z[(ctx.offset_p + 1):(ctx.offset_p + ctx.p_deg + 1)]
    else
        dp_coeffs = (sc_.p0 / sc_.psi_scale) .*
            z[(ctx.offset_p + 1):(ctx.offset_p + ctx.n_p_active)]
        sc_.psi_scale .* _chebyshev_integrate(dp_coeffs)
    end
    f_coeffs = if ctx.n_f_active == 0 || ctx.toroidal_mode === :grid
        T[]
    elseif ctx.toroidal_mode === :Bz
        sc_.B0 .* z[(ctx.offset_f + 1):(ctx.offset_f + ctx.n_f_active)]
    else
        sc_.F0 .* z[(ctx.offset_f + 1):(ctx.offset_f + ctx.n_f_active)]
    end
    return p_coeffs, f_coeffs
end

function _odil_finalize(
        z_final::Vector{T},
        r_final::Vector{T},
        ctx::_Flux2DCtx{T},
        meta,
        converged::Bool,
        level_iters::Vector{Int},
    ) where {T}
    sc_ = ctx.scales
    psi = sc_.psi_offset .+ sc_.psi_scale .* reshape(z_final[1:ctx.n_psi], ctx.n1, ctx.n2)
    p_coeffs, f_coeffs = _extract_flux2d_profiles(z_final, ctx)
    spline_coeffs = _fit_bspline_2d(psi)
    axial_spline = if ctx.toroidal_mode === :grid
        f_scale = ctx.state.geometry === :planar ? sc_.B0 : sc_.F0
        f_phys = f_scale .* reshape(
            z_final[(ctx.offset_f + 1):ctx.n_unknowns], ctx.n1, ctx.n2
        )
        _fit_bspline_2d(f_phys)
    else
        nothing
    end

    pde_rms = if ctx.kinematic
        nothing
    else
        pde_end = ctx.row_pde_start + ctx.n_int - 1
        pde_res = @view r_final[ctx.row_pde_start:pde_end]
        norm(pde_res) / (ctx.w_pde * sqrt(T(ctx.n_int))) * (sc_.B0 / sc_.L0)
    end

    n_bpol = length(ctx.b_pol_inv_sig)
    n_dlin = length(ctx.dir_lin_inv_sig)
    n_psi_obs = length(ctx.psi_inv_sig)
    n_j_obs = length(ctx.j_inv_sig)
    n_btor = length(ctx.b_tor_targets)
    n_dnl = length(ctx.dir_nl_targets)
    n_p_obs = length(ctx.p_targets)

    b_pol_rms = n_bpol == 0 ? nothing :
        norm(T[r_final[k] / ctx.b_pol_inv_sig[k] for k in 1:n_bpol]) / sqrt(T(n_bpol))
    b_tor_rms = n_btor == 0 ? nothing :
        norm(
            T[
                r_final[ctx.row_tor_start + k - 1] / ctx.b_tor_inv_sig[k]
                for k in 1:n_btor
            ]
        ) / sqrt(T(n_btor))
    field_sq = zero(T)
    field_cnt = 0
    if b_pol_rms !== nothing
        field_sq += n_bpol * b_pol_rms^2
        field_cnt += n_bpol
    end
    if b_tor_rms !== nothing
        field_sq += n_btor * b_tor_rms^2
        field_cnt += n_btor
    end
    field_rms = field_cnt == 0 ? nothing : sqrt(field_sq / T(field_cnt))

    dir_lin_start = n_bpol + 1
    psi_start = dir_lin_start + n_dlin
    j_start = psi_start + n_psi_obs

    dir_vals = T[]
    for k in 1:n_dlin
        push!(dir_vals, r_final[dir_lin_start + k - 1] / ctx.dir_lin_inv_sig[k])
    end
    for k in 1:n_dnl
        push!(dir_vals, r_final[ctx.row_dir_nl_start + k - 1] / ctx.dir_nl_inv_sig[k])
    end
    directional_rms = isempty(dir_vals) ? nothing :
        norm(dir_vals) / sqrt(T(length(dir_vals)))

    flux_rms = n_psi_obs == 0 ? nothing :
        norm(T[r_final[psi_start + k - 1] / ctx.psi_inv_sig[k] for k in 1:n_psi_obs]) /
        sqrt(T(n_psi_obs))
    current_rms = n_j_obs == 0 ? nothing :
        norm(T[r_final[j_start + k - 1] / ctx.j_inv_sig[k] for k in 1:n_j_obs]) /
        sqrt(T(n_j_obs))
    pressure_rms = n_p_obs == 0 ? nothing :
        norm(
            T[
                r_final[ctx.row_p_start + k - 1] / ctx.p_inv_sig[k]
                for k in 1:n_p_obs
            ]
        ) / sqrt(T(n_p_obs))

    w_obs_sq = zero(T)
    w_obs_cnt = 0
    for (start, count) in (
            (1, n_bpol),
            (dir_lin_start, n_dlin),
            (psi_start, n_psi_obs),
            (j_start, n_j_obs),
            (ctx.row_tor_start, n_btor),
            (ctx.row_dir_nl_start, n_dnl),
            (ctx.row_p_start, n_p_obs),
        )
        for k in 0:(count - 1)
            w_obs_sq += r_final[start + k]^2
            w_obs_cnt += 1
        end
    end
    weighted_rms = w_obs_cnt == 0 ? nothing : sqrt(w_obs_sq / T(w_obs_cnt))

    diagnostics = (;
        converged,
        iterations = sum(level_iters),
        level_iterations = level_iters,
        pde_residual_rms = pde_rms,
        field_rms,
        poloidal_rms = b_pol_rms,
        toroidal_rms = b_tor_rms,
        directional_rms,
        pressure_rms,
        flux_rms,
        current_rms,
        weighted_rms,
        flux_range = extrema(psi),
        grid_size = ctx.state.grid_size,
        geometry = ctx.state.geometry,
        physics = ctx.physics_name,
    )
    return FluxField2D(
        ctx.state.geometry,
        ctx.state.frame,
        ctx.state.origin,
        ctx.xs,
        ctx.ys,
        psi,
        spline_coeffs,
        sc_.psi_offset,
        sc_.psi_scale,
        p_coeffs,
        f_coeffs,
        axial_spline,
        ctx.has_pressure,
        ctx.toroidal_mode,
        diagnostics,
    )
end

"""
    ODILProblem(times, B_observed, pressure;
                crossing_velocity, invariant_axis, y,
                origin = SVector(0.0, 0.0, 0.0), nx = 65, ny = 33,
                pressure_degree = 3, axial_degree = 3,
                uncertainties = nothing, pressure_uncertainties = nothing)

Planar spacecraft-crossing convenience constructor mirroring
[`reconstruct_grad_shafranov`](@ref). Integrates `A(x, 0) = -∫B_y dx` for warm-start
and gauge fixing, then packages the crossing into a standard [`ODILProblem`](@ref) for
[`solve`](@ref)`(ODILSolver(), prob)`.
"""
function ODILProblem(
        times::AbstractVector{<:Real},
        B_observed::AbstractMatrix{<:Real},
        pressure::AbstractVector{<:Real};
        crossing_velocity,
        invariant_axis,
        y,
        origin = SVector(0.0, 0.0, 0.0),
        nx::Integer = 65,
        ny::Integer = 33,
        pressure_degree::Integer = 3,
        axial_degree::Integer = 3,
        uncertainties = nothing,
        pressure_uncertainties = nothing,
    )
    n = length(times)
    n >= 5 && all(isfinite, times) && all(>(0), diff(times)) ||
        throw(ArgumentError("times must contain at least five finite increasing samples"))
    size(B_observed) == (n, 3) && all(isfinite, B_observed) ||
        throw(ArgumentError("B_observed must be a finite n × 3 matrix"))
    length(pressure) == n && all(isfinite, pressure) && all(>=(0), pressure) ||
        throw(ArgumentError("pressure must contain n finite nonnegative values"))
    for (name, vector) in (
            ("crossing_velocity", crossing_velocity),
            ("invariant_axis", invariant_axis),
            ("origin", origin),
        )
        length(vector) == 3 && all(isfinite, vector) ||
            throw(ArgumentError("$name must contain three finite coordinates"))
    end
    y isa AbstractVector{<:Real} && length(y) >= 3 &&
        all(isfinite, y) && all(>(0), diff(y)) && first(y) < 0 < last(y) ||
        throw(ArgumentError("y must increase and extend to both sides of zero"))
    nx >= 5 && ny >= 5 || throw(ArgumentError("nx and ny must be >= 5"))
    pressure_degree >= 1 || throw(ArgumentError("pressure_degree must be >= 1"))
    axial_degree >= 0 || throw(ArgumentError("axial_degree must be >= 0"))

    T = promote_type(Float64, eltype(times), eltype(B_observed), eltype(pressure))
    axis = SVector{3, T}(invariant_axis)
    isfinite(norm(axis)) && norm(axis) > 0 ||
        throw(ArgumentError("invariant_axis must have a finite positive norm"))
    ez = normalize(axis)
    velocity = SVector{3, T}(crossing_velocity)
    transverse = velocity - dot(velocity, ez) * ez
    speed = norm(transverse)
    isfinite(speed) && speed > eps(T) * norm(velocity) ||
        throw(ArgumentError("crossing_velocity must have a nonzero in-plane component"))
    ex = transverse / speed
    frame = hcat(ex, cross(ez, ex), ez)
    elapsed = T.(times) .- first(times)
    x = speed .* (elapsed .- last(elapsed) / 2)
    local_B = Matrix{T}(B_observed) * frame

    A_track = zeros(T, n)
    for i in 2:n
        A_track[i] = A_track[i - 1] -
            (x[i] - x[i - 1]) * (local_B[i, 2] + local_B[i - 1, 2]) / 2
    end
    Amin, Amax = extrema(A_track)
    offset = (Amin + Amax) / 2
    scale = (Amax - Amin) / 2
    scale > 0 && isfinite(scale) ||
        throw(ArgumentError("crossing must sample a nonconstant finite flux function"))
    source_coords = (A_track .- offset) ./ scale
    Pt = T.(pressure) + local_B[:, 3] .^ 2 / (2 * T(μ₀))
    p_deg_eff = min(Int(pressure_degree), n - 1)
    a_deg_eff = min(Int(axial_degree), n - 1)
    P_mat, _ = _chebyshev_matrices(source_coords, p_deg_eff)
    Z_mat, _ = _chebyshev_matrices(source_coords, a_deg_eff)
    init_p = P_mat \ Pt
    init_f = Z_mat \ local_B[:, 3]

    domain = (first(x), last(x), T(first(y)), T(last(y)))
    pos = hcat(x, zeros(T, n))
    function init_flux(u, v)
        idx = clamp(searchsortedlast(x, u), 1, n - 1)
        t = clamp((u - x[idx]) / (x[idx + 1] - x[idx]), zero(T), one(T))
        a_u = (one(T) - t) * A_track[idx] + t * A_track[idx + 1]
        bx_u = (one(T) - t) * local_B[idx, 1] + t * local_B[idx + 1, 1]
        return a_u + bx_u * v
    end
    B0 = max(norm(local_B) / sqrt(T(3n)), T(1.0e-15))
    dx_mean = step(range(first(x), last(x); length = nx))
    gauge_unc = T[max(scale * T(1.0e-6), B0 * dx_mean * T(1.0e-6))]

    state = FluxGrid2D(
        domain; grid_size = (Int(nx), Int(ny)), geometry = :planar, frame, origin
    )
    physics = GradShafranovModel(; pressure_degree = p_deg_eff, axial_degree = a_deg_eff)
    obs = (
        FieldObservations(pos, Matrix{T}(B_observed); uncertainties),
        PressureObservations(pos, T.(pressure); uncertainties = pressure_uncertainties),
        FluxObservations(
            reshape(T[x[1], zero(T)], 1, 2), T[zero(T)]; uncertainties = gauge_unc
        ),
    )
    initial_state = (;
        flux = init_flux,
        pressure_coefficients = init_p,
        axial_coefficients = init_f,
        flux_offset = offset,
        flux_scale = scale,
    )
    return ODILProblem(state, physics, obs; initial_state)
end
