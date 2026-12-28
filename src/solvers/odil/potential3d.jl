"""
    ScalarPotentialField3D{T, Rx, Ry, Rz, D} <: AbstractMagneticField

3D curl-free magnetic field produced by [`solve`](@ref)`(::ODILSolver, ::ODILProblem)` for
a [`ScalarPotentialGrid3D`](@ref) state. Evaluated via a C² tensor-product not-a-knot cubic
B-spline so that `B = -∇Φ` satisfies `∇ × B = 0` to machine precision everywhere.
"""
struct ScalarPotentialField3D{
        T <: AbstractFloat,
        Rx <: AbstractRange{T},
        Ry <: AbstractRange{T},
        Rz <: AbstractRange{T},
        D,
    } <: AbstractMagneticField
    xs::Rx
    ys::Ry
    zs::Rz
    phi::Array{T, 3}
    spline_coeffs::Array{T, 3}
    diagnostics::D
end

"""
    VectorPotentialField3D{T, Rx, Ry, Rz, D} <: AbstractMagneticField

3D divergence-free magnetic field produced by [`solve`](@ref)`(::ODILSolver, ::ODILProblem)`
for a [`VectorPotentialGrid3D`](@ref) state. Evaluated via C² tensor-product not-a-knot
cubic B-splines on each component of `A` so that `B = ∇ × A` satisfies `∇ · B = 0` to
machine precision everywhere.
"""
struct VectorPotentialField3D{
        T <: AbstractFloat,
        Rx <: AbstractRange{T},
        Ry <: AbstractRange{T},
        Rz <: AbstractRange{T},
        D,
    } <: AbstractMagneticField
    xs::Rx
    ys::Ry
    zs::Rz
    A::Array{T, 4}
    spline_coeffs::NTuple{3, Array{T, 3}}
    diagnostics::D
end

function _clamp_domain_3d(xs, ys, zs, pos, ::Type{T}) where {T}
    length(pos) >= 3 && all(isfinite, pos) ||
        throw(ArgumentError("position must contain three finite coordinates"))
    FT = _promote_float(T, pos)
    xmin, xmax = FT(first(xs)), FT(last(xs))
    ymin, ymax = FT(first(ys)), FT(last(ys))
    zmin, zmax = FT(first(zs)), FT(last(zs))
    tol = FT(16) * eps(T) * max(xmax - xmin, ymax - ymin, zmax - zmin)
    x, y, z = FT(pos[1]), FT(pos[2]), FT(pos[3])
    in_x = xmin - tol <= x <= xmax + tol
    in_y = ymin - tol <= y <= ymax + tol
    in_z = zmin - tol <= z <= zmax + tol
    (in_x && in_y && in_z) ||
        throw(DomainError(pos, "position is outside the ODIL reconstruction domain"))
    return clamp(x, xmin, xmax), clamp(y, ymin, ymax), clamp(z, zmin, zmax)
end

function (field::ScalarPotentialField3D{T})(pos) where {T}
    x, y, z = _clamp_domain_3d(field.xs, field.ys, field.zs, pos, T)
    _, dx, dy, dz = _eval_bspline_3d_grad(
        field.spline_coeffs, field.xs, field.ys, field.zs, x, y, z
    )
    return SVector(-dx, -dy, -dz)
end

"""
    scalar_potential(field::ScalarPotentialField3D, pos)

Evaluate the magnetic scalar potential `Φ` [T·m] at Cartesian position `pos` [m].
"""
function scalar_potential(field::ScalarPotentialField3D{T}, pos) where {T}
    x, y, z = _clamp_domain_3d(field.xs, field.ys, field.zs, pos, T)
    val, _, _, _ = _eval_bspline_3d_grad(
        field.spline_coeffs, field.xs, field.ys, field.zs, x, y, z
    )
    return val
end

function current_density(field::ScalarPotentialField3D{T}, pos) where {T}
    x, _, _ = _clamp_domain_3d(field.xs, field.ys, field.zs, pos, T)
    return zero(SVector{3, typeof(x)})
end

function (field::VectorPotentialField3D{T})(pos) where {T}
    x, y, z = _clamp_domain_3d(field.xs, field.ys, field.zs, pos, T)
    cx, cy, cz = field.spline_coeffs
    _, _, ax_y, ax_z = _eval_bspline_3d_grad(cx, field.xs, field.ys, field.zs, x, y, z)
    _, ay_x, _, ay_z = _eval_bspline_3d_grad(cy, field.xs, field.ys, field.zs, x, y, z)
    _, az_x, az_y, _ = _eval_bspline_3d_grad(cz, field.xs, field.ys, field.zs, x, y, z)
    return SVector(az_y - ay_z, ax_z - az_x, ay_x - ax_y)
end

function vector_potential(field::VectorPotentialField3D{T}, pos) where {T}
    x, y, z = _clamp_domain_3d(field.xs, field.ys, field.zs, pos, T)
    cx, cy, cz = field.spline_coeffs
    ax, _, _, _ = _eval_bspline_3d_grad(cx, field.xs, field.ys, field.zs, x, y, z)
    ay, _, _, _ = _eval_bspline_3d_grad(cy, field.xs, field.ys, field.zs, x, y, z)
    az, _, _, _ = _eval_bspline_3d_grad(cz, field.xs, field.ys, field.zs, x, y, z)
    return SVector(ax, ay, az)
end

function field_and_potential(field::VectorPotentialField3D{T}, pos) where {T}
    x, y, z = _clamp_domain_3d(field.xs, field.ys, field.zs, pos, T)
    cx, cy, cz = field.spline_coeffs
    ax, _, ax_y, ax_z = _eval_bspline_3d_grad(cx, field.xs, field.ys, field.zs, x, y, z)
    ay, ay_x, _, ay_z = _eval_bspline_3d_grad(cy, field.xs, field.ys, field.zs, x, y, z)
    az, az_x, az_y, _ = _eval_bspline_3d_grad(cz, field.xs, field.ys, field.zs, x, y, z)
    B = SVector(az_y - ay_z, ax_z - az_x, ay_x - ax_y)
    return (B, SVector(ax, ay, az))
end

function current_density(field::VectorPotentialField3D{T}, pos) where {T}
    x, y, z = _clamp_domain_3d(field.xs, field.ys, field.zs, pos, T)
    cx, cy, cz = field.spline_coeffs
    _, _, _, _, _, ax_yy, ax_zz, ax_xy, ax_xz, _ = _eval_bspline_3d_hess(
        cx, field.xs, field.ys, field.zs, x, y, z
    )
    _, _, _, _, ay_xx, _, ay_zz, ay_xy, _, ay_yz = _eval_bspline_3d_hess(
        cy, field.xs, field.ys, field.zs, x, y, z
    )
    _, _, _, _, az_xx, az_yy, _, _, az_xz, az_yz = _eval_bspline_3d_hess(
        cz, field.xs, field.ys, field.zs, x, y, z
    )
    inv_mu0 = inv(T(μ₀))
    return SVector(
        ay_xy + az_xz - ax_yy - ax_zz,
        ax_xy + az_yz - ay_xx - ay_zz,
        ax_xz + ay_yz - az_xx - az_yy,
    ) * inv_mu0
end

@inline function _odil_grid_idx_3d(i::Int, j::Int, k::Int, n1::Int, n2::Int)
    return ((k - 1) * n2 + (j - 1)) * n1 + i
end

function _trilinear_weights(
        xs::AbstractRange{T}, ys::AbstractRange{T}, zs::AbstractRange{T},
        x::T, y::T, z::T,
    ) where {T}
    i = _find_cell_index(xs, x)
    j = _find_cell_index(ys, y)
    k = _find_cell_index(zs, z)
    tx = clamp((x - xs[i]) / step(xs), zero(T), one(T))
    ty = clamp((y - ys[j]) / step(ys), zero(T), one(T))
    tz = clamp((z - zs[k]) / step(zs), zero(T), one(T))
    wx0, wx1 = one(T) - tx, tx
    wy0, wy1 = one(T) - ty, ty
    wz0, wz1 = one(T) - tz, tz
    corners = (
        (i, j, k, wx0 * wy0 * wz0),
        (i + 1, j, k, wx1 * wy0 * wz0),
        (i, j + 1, k, wx0 * wy1 * wz0),
        (i + 1, j + 1, k, wx1 * wy1 * wz0),
        (i, j, k + 1, wx0 * wy0 * wz1),
        (i + 1, j, k + 1, wx1 * wy0 * wz1),
        (i, j + 1, k + 1, wx0 * wy1 * wz1),
        (i + 1, j + 1, k + 1, wx1 * wy1 * wz1),
    )
    return corners
end

function _grad_stencil_3d(
        xs::AbstractRange{T}, ys::AbstractRange{T}, zs::AbstractRange{T},
        x::T, y::T, z::T,
    ) where {T}
    n1, n2, n3 = length(xs), length(ys), length(zs)
    inv_hx = inv(step(xs))
    inv_hy = inv(step(ys))
    inv_hz = inv(step(zs))
    dx_map = Dict{Int, T}()
    dy_map = Dict{Int, T}()
    dz_map = Dict{Int, T}()
    for (ci, cj, ck, w) in _trilinear_weights(xs, ys, zs, x, y, z)
        iszero(w) && continue
        for (ii, s) in _nodal_deriv_stencil_1d(ci, n1, inv_hx)
            _accumulate_stencil!(dx_map, _odil_grid_idx_3d(ii, cj, ck, n1, n2), w * s)
        end
        for (jj, s) in _nodal_deriv_stencil_1d(cj, n2, inv_hy)
            _accumulate_stencil!(dy_map, _odil_grid_idx_3d(ci, jj, ck, n1, n2), w * s)
        end
        for (kk, s) in _nodal_deriv_stencil_1d(ck, n3, inv_hz)
            _accumulate_stencil!(dz_map, _odil_grid_idx_3d(ci, cj, kk, n1, n2), w * s)
        end
    end
    return _dict_to_pairs(dx_map), _dict_to_pairs(dy_map), _dict_to_pairs(dz_map)
end

function _combine_stencils_3d(
        parts::Tuple{
            Tuple{Vector{Tuple{Int, T}}, T},
            Vararg{Tuple{Vector{Tuple{Int, T}}, T}},
        }
    ) where {T}
    merged = Dict{Int, T}()
    for (pairs, factor) in parts
        iszero(factor) && continue
        for (idx, w) in pairs
            _accumulate_stencil!(merged, idx, factor * w)
        end
    end
    return _dict_to_pairs(merged)
end

function _curl_curl_stencils_3d(
        xs::AbstractRange{T}, ys::AbstractRange{T}, zs::AbstractRange{T},
        x::T, y::T, z::T,
    ) where {T}
    n1, n2, n3 = length(xs), length(ys), length(zs)
    n_nodes = n1 * n2 * n3
    off_y = n_nodes
    off_z = 2 * n_nodes
    inv_hx = inv(step(xs))
    inv_hy = inv(step(ys))
    inv_hz = inv(step(zs))
    inv_hx2 = inv_hx^2
    inv_hy2 = inv_hy^2
    inv_hz2 = inv_hz^2
    mx = Dict{Int, T}()
    my = Dict{Int, T}()
    mz = Dict{Int, T}()
    for (ci, cj, ck, w) in _trilinear_weights(xs, ys, zs, x, y, z)
        iszero(w) && continue
        sx = _nodal_deriv_stencil_1d(ci, n1, inv_hx)
        sy = _nodal_deriv_stencil_1d(cj, n2, inv_hy)
        sz = _nodal_deriv_stencil_1d(ck, n3, inv_hz)
        sxx = _nodal_d2_stencil_1d(ci, n1, inv_hx2)
        syy = _nodal_d2_stencil_1d(cj, n2, inv_hy2)
        szz = _nodal_d2_stencil_1d(ck, n3, inv_hz2)
        for (ii, s) in sxx
            idx = _odil_grid_idx_3d(ii, cj, ck, n1, n2)
            _accumulate_stencil!(my, off_y + idx, -w * s)
            _accumulate_stencil!(mz, off_z + idx, -w * s)
        end
        for (jj, s) in syy
            idx = _odil_grid_idx_3d(ci, jj, ck, n1, n2)
            _accumulate_stencil!(mx, idx, -w * s)
            _accumulate_stencil!(mz, off_z + idx, -w * s)
        end
        for (kk, s) in szz
            idx = _odil_grid_idx_3d(ci, cj, kk, n1, n2)
            _accumulate_stencil!(mx, idx, -w * s)
            _accumulate_stencil!(my, off_y + idx, -w * s)
        end
        for (ii, s1) in sx, (jj, s2) in sy
            idx = _odil_grid_idx_3d(ii, jj, ck, n1, n2)
            val = w * s1 * s2
            _accumulate_stencil!(mx, off_y + idx, val)
            _accumulate_stencil!(my, idx, val)
        end
        for (ii, s1) in sx, (kk, s2) in sz
            idx = _odil_grid_idx_3d(ii, cj, kk, n1, n2)
            val = w * s1 * s2
            _accumulate_stencil!(mx, off_z + idx, val)
            _accumulate_stencil!(mz, idx, val)
        end
        for (jj, s1) in sy, (kk, s2) in sz
            idx = _odil_grid_idx_3d(ci, jj, kk, n1, n2)
            val = w * s1 * s2
            _accumulate_stencil!(my, off_z + idx, val)
            _accumulate_stencil!(mz, off_y + idx, val)
        end
    end
    return (
        _make_stencil(_dict_to_pairs(mx)),
        _make_stencil(_dict_to_pairs(my)),
        _make_stencil(_dict_to_pairs(mz)),
    )
end

function _validate_3d_positions(positions, domain, name)
    size(positions, 2) == 3 ||
        throw(ArgumentError("$name must have three columns for 3D ODIL grids"))
    all(isfinite, positions) || throw(ArgumentError("$name must be finite"))
    lx = domain[2] - domain[1]
    ly = domain[4] - domain[3]
    lz = domain[6] - domain[5]
    tol = 16 * eps(eltype(domain)) * max(lx, ly, lz)
    for axis in 1:3
        lo, hi = domain[2axis - 1], domain[2axis]
        all(lo - tol .<= view(positions, :, axis) .<= hi + tol) ||
            throw(ArgumentError("$name coordinate $axis must lie inside domain"))
    end
    return nothing
end

function _collect_3d_obs(
        observations::Tuple{Vararg{AbstractObservation}},
        domain::NTuple{6, T};
        allow_current::Bool,
    ) where {T}
    f_pos_list = Matrix{T}[]
    f_val_list = Matrix{T}[]
    f_unc_list = Union{Nothing, Matrix{T}}[]
    d_pos_list = Matrix{T}[]
    d_dir_list = Matrix{T}[]
    d_val_list = Vector{T}[]
    d_unc_list = Union{Nothing, Vector{T}}[]
    j_pos_list = Matrix{T}[]
    j_val_list = Matrix{T}[]
    j_unc_list = Union{Nothing, Matrix{T}}[]

    for obs in observations
        if obs isa FieldObservations
            _validate_3d_positions(obs.positions, domain, "FieldObservations")
            push!(f_pos_list, Matrix{T}(obs.positions))
            push!(f_val_list, Matrix{T}(obs.values))
            push!(
                f_unc_list,
                obs.uncertainties === nothing ? nothing : Matrix{T}(obs.uncertainties),
            )
        elseif obs isa DirectionalObservations
            _validate_3d_positions(obs.positions, domain, "DirectionalObservations")
            push!(d_pos_list, Matrix{T}(obs.positions))
            push!(d_dir_list, Matrix{T}(obs.directions))
            push!(d_val_list, Vector{T}(obs.values))
            push!(
                d_unc_list,
                obs.uncertainties === nothing ? nothing : Vector{T}(obs.uncertainties),
            )
        elseif obs isa CurrentObservations
            allow_current || throw(
                ArgumentError(
                    "CurrentObservations is not supported for ScalarPotentialGrid3D"
                ),
            )
            obs.values isa AbstractMatrix || throw(
                ArgumentError(
                    "VectorPotentialGrid3D requires 3-column vector CurrentObservations"
                ),
            )
            _validate_3d_positions(obs.positions, domain, "CurrentObservations")
            push!(j_pos_list, Matrix{T}(obs.positions))
            push!(j_val_list, Matrix{T}(obs.values))
            push!(
                j_unc_list,
                obs.uncertainties === nothing ? nothing : Matrix{T}(obs.uncertainties),
            )
        else
            throw(
                ArgumentError(
                    "unsupported observation type $(typeof(obs)) for 3D ODIL grid"
                ),
            )
        end
    end

    f_pos = isempty(f_pos_list) ? zeros(T, 0, 3) : reduce(vcat, f_pos_list)
    f_val = isempty(f_val_list) ? zeros(T, 0, 3) : reduce(vcat, f_val_list)
    d_pos = isempty(d_pos_list) ? zeros(T, 0, 3) : reduce(vcat, d_pos_list)
    d_dir = isempty(d_dir_list) ? zeros(T, 0, 3) : reduce(vcat, d_dir_list)
    d_val = isempty(d_val_list) ? T[] : reduce(vcat, d_val_list)
    j_pos = isempty(j_pos_list) ? zeros(T, 0, 3) : reduce(vcat, j_pos_list)
    j_val = isempty(j_val_list) ? zeros(T, 0, 3) : reduce(vcat, j_val_list)
    return (;
        f_pos, f_val, f_val_list, f_unc_list,
        d_pos, d_dir, d_val, d_val_list, d_unc_list,
        j_pos, j_val, j_val_list, j_unc_list,
    )
end

function _compute_3d_scales(data, domain::NTuple{6, T}) where {T}
    lx = domain[2] - domain[1]
    ly = domain[4] - domain[3]
    lz = domain[6] - domain[5]
    L0 = max(lx, ly, lz)
    b_fin = vcat(filter(isfinite, vec(data.f_val)), filter(isfinite, data.d_val))
    B0 = isempty(b_fin) ? one(T) : max(norm(b_fin) / sqrt(T(length(b_fin))), T(1.0e-15))
    f_unc = _flatten_unc_matrix(data.f_val_list, data.f_unc_list, B0)
    d_unc = _flatten_unc_vector(data.d_val_list, data.d_unc_list, B0)
    sigma_samples = T[]
    for k in eachindex(data.f_val)
        isfinite(data.f_val[k]) && push!(sigma_samples, f_unc[k])
    end
    for k in eachindex(data.d_val)
        isfinite(data.d_val[k]) && push!(sigma_samples, d_unc[k])
    end
    ref_sigma_B = _median_positive(sigma_samples, B0)
    scale_ratio = B0 / ref_sigma_B
    j_char = max(B0 / (T(μ₀) * L0), eps(T))
    j_unc = _flatten_unc_matrix(
        data.j_val_list, data.j_unc_list, j_char * (ref_sigma_B / B0)
    )
    return L0, B0, scale_ratio, f_unc, d_unc, j_unc
end

function _odil_level_sizes_3d(gs::Tuple{Int, Int, Int}, levels::Int)
    nx, ny, nz = gs
    out = Tuple{Int, Int, Int}[]
    for lvl in 1:levels
        denom = 1 << (levels - lvl)
        n1 = min(nx, max(5, round(Int, (nx - 1) / denom) + 1))
        n2 = min(ny, max(5, round(Int, (ny - 1) / denom) + 1))
        n3 = min(nz, max(5, round(Int, (nz - 1) / denom) + 1))
        lvl == levels && ((n1, n2, n3) = (nx, ny, nz))
        if isempty(out) || out[end] != (n1, n2, n3)
            push!(out, (n1, n2, n3))
        end
    end
    return out
end

function _odil_level_states(state::ScalarPotentialGrid3D{T}, levels::Int) where {T}
    return [
        ScalarPotentialGrid3D{T}(state.domain, gs)
            for gs in _odil_level_sizes_3d(state.grid_size, levels)
    ]
end

function _odil_level_states(state::VectorPotentialGrid3D{T}, levels::Int) where {T}
    return [
        VectorPotentialGrid3D{T}(state.domain, gs)
            for gs in _odil_level_sizes_3d(state.grid_size, levels)
    ]
end

function _count_smoothness_3d_rows(n1::Int, n2::Int, n3::Int)
    cnt = (n1 - 3) * n2 * n3 + n1 * (n2 - 3) * n3 + n1 * n2 * (n3 - 3)
    cnt += (n1 - 2) * (2 * n2 + 2 * n3 - 4)
    cnt += (n2 - 2) * (2 * n1 + 2 * n3 - 4)
    cnt += (n3 - 2) * (2 * n1 + 2 * n2 - 4)
    return cnt
end

function _append_smoothness_3d!(
        I::Vector{Int},
        J::Vector{Int},
        V::Vector{T},
        rhs::Vector{T},
        row::Int,
        xs::AbstractRange{T},
        ys::AbstractRange{T},
        zs::AbstractRange{T},
        comp_offset::Int,
        w_smooth::T,
        L_char::T,
    ) where {T}
    n1, n2, n3 = length(xs), length(ys), length(zs)
    inv_hx = inv(step(xs))
    inv_hy = inv(step(ys))
    inv_hz = inv(step(zs))
    s_xxx = w_smooth * L_char^3 * inv_hx^3
    s_yyy = w_smooth * L_char^3 * inv_hy^3
    s_zzz = w_smooth * L_char^3 * inv_hz^3
    s_bx = T(0.1) * w_smooth * L_char^2 * inv_hx^2
    s_by = T(0.1) * w_smooth * L_char^2 * inv_hy^2
    s_bz = T(0.1) * w_smooth * L_char^2 * inv_hz^2

    @inbounds for k in 1:n3, j in 1:n2, i in 2:(n1 - 2)
        row += 1
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i - 1, j, k, n1, n2))
        push!(V, -s_xxx)
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k, n1, n2))
        push!(V, T(3) * s_xxx)
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i + 1, j, k, n1, n2))
        push!(V, -T(3) * s_xxx)
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i + 2, j, k, n1, n2))
        push!(V, s_xxx)
        push!(rhs, zero(T))
    end
    @inbounds for k in 1:n3, j in 2:(n2 - 2), i in 1:n1
        row += 1
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j - 1, k, n1, n2))
        push!(V, -s_yyy)
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k, n1, n2))
        push!(V, T(3) * s_yyy)
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j + 1, k, n1, n2))
        push!(V, -T(3) * s_yyy)
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j + 2, k, n1, n2))
        push!(V, s_yyy)
        push!(rhs, zero(T))
    end
    @inbounds for k in 2:(n3 - 2), j in 1:n2, i in 1:n1
        row += 1
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k - 1, n1, n2))
        push!(V, -s_zzz)
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k, n1, n2))
        push!(V, T(3) * s_zzz)
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k + 1, n1, n2))
        push!(V, -T(3) * s_zzz)
        push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k + 2, n1, n2))
        push!(V, s_zzz)
        push!(rhs, zero(T))
    end
    @inbounds for k in 1:n3, j in 1:n2
        (j == 1 || j == n2 || k == 1 || k == n3) || continue
        for i in 2:(n1 - 1)
            row += 1
            push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i - 1, j, k, n1, n2))
            push!(V, s_bx)
            push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k, n1, n2))
            push!(V, -T(2) * s_bx)
            push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i + 1, j, k, n1, n2))
            push!(V, s_bx)
            push!(rhs, zero(T))
        end
    end
    @inbounds for k in 1:n3, i in 1:n1
        (i == 1 || i == n1 || k == 1 || k == n3) || continue
        for j in 2:(n2 - 1)
            row += 1
            push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j - 1, k, n1, n2))
            push!(V, s_by)
            push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k, n1, n2))
            push!(V, -T(2) * s_by)
            push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j + 1, k, n1, n2))
            push!(V, s_by)
            push!(rhs, zero(T))
        end
    end
    @inbounds for j in 1:n2, i in 1:n1
        (i == 1 || i == n1 || j == 1 || j == n2) || continue
        for k in 2:(n3 - 1)
            row += 1
            push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k - 1, n1, n2))
            push!(V, s_bz)
            push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k, n1, n2))
            push!(V, -T(2) * s_bz)
            push!(I, row); push!(J, comp_offset + _odil_grid_idx_3d(i, j, k + 1, n1, n2))
            push!(V, s_bz)
            push!(rhs, zero(T))
        end
    end
    return row
end

# ---------------------------------------------------------------------------
# ScalarPotentialGrid3D + VacuumModel
# ---------------------------------------------------------------------------

struct _ScalarPot3DScales{T}
    L0::T
    B0::T
    phi_offset::T
    phi_scale::T
    scale_ratio::T
    gauge_val::T
    f_unc::Matrix{T}
    d_unc::Vector{T}
end

struct _ScalarPot3DCtx{T, Rx, Ry, Rz}
    state::ScalarPotentialGrid3D{T}
    xs::Rx
    ys::Ry
    zs::Rz
    n1::Int
    n2::Int
    n3::Int
    n_unknowns::Int
    n_int::Int
    scales::_ScalarPot3DScales{T}
    w_pde::T
    A_lin::SparseMatrixCSC{T, Int}
    lin_rhs::Vector{T}
    n_res::Int
    n_field_obs::Int
    n_dir_obs::Int
    field_inv_sig::Vector{T}
    dir_inv_sig::Vector{T}
    row_pde_start::Int
end

_odil_use_matrix_free(ctx::_ScalarPot3DCtx) = ctx.n_unknowns > 3000
_odil_is_linear(::_ScalarPot3DCtx) = true

function _odil_prepare(
        ::ScalarPotentialGrid3D,
        ::Nothing,
        observations::Tuple{Vararg{AbstractObservation}},
        ::ODILSolver,
        initial_state,
    )
    throw(
        ArgumentError(
            "ScalarPotentialGrid3D requires VacuumModel() to enforce ∇·B = -∇²Φ = 0"
        )
    )
end

function _odil_prepare(
        state0::ScalarPotentialGrid3D{T},
        ::VacuumModel,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        initial_state,
    ) where {T}
    dom = state0.domain
    data = _collect_3d_obs(observations, dom; allow_current = false)
    L0, B0, scale_ratio, f_unc, d_unc, _ = _compute_3d_scales(data, dom)
    phi_char = max(B0 * L0, eps(T))

    init_phi = initial_state isa NamedTuple ?
        get(initial_state, :potential, nothing) : initial_state
    init_off = initial_state isa NamedTuple ?
        get(initial_state, :potential_offset, nothing) : nothing
    init_sc = initial_state isa NamedTuple ?
        get(initial_state, :potential_scale, nothing) : nothing

    n1, n2, n3 = state0.grid_size
    xs = range(dom[1], dom[2]; length = n1)
    ys = range(dom[3], dom[4]; length = n2)
    zs = range(dom[5], dom[6]; length = n3)
    phi_init = if init_phi isa AbstractArray{<:Real, 3}
        xs_in = range(dom[1], dom[2]; length = size(init_phi, 1))
        ys_in = range(dom[3], dom[4]; length = size(init_phi, 2))
        zs_in = range(dom[5], dom[6]; length = size(init_phi, 3))
        _prolongate_grid_3d(Array{T, 3}(init_phi), xs_in, ys_in, zs_in, xs, ys, zs)
    elseif init_phi !== nothing
        [T(init_phi(x, y, z)) for x in xs, y in ys, z in zs]
    else
        zeros(T, n1, n2, n3)
    end
    all(isfinite, phi_init) ||
        throw(ArgumentError("initial_state potential must be finite"))
    if init_off !== nothing
        isfinite(init_off) ||
            throw(ArgumentError("initial_state potential_offset must be finite"))
    end
    if init_sc !== nothing
        isfinite(init_sc) && init_sc > 0 ||
            throw(ArgumentError("initial_state potential_scale must be finite and positive"))
    end
    phi_offset = init_off === nothing ? zero(T) : T(init_off)
    phi_scale = init_sc === nothing ? phi_char : T(init_sc)
    ic, jc, kc = cld(n1, 2), cld(n2, 2), cld(n3, 2)
    gauge_val = (phi_init[ic, jc, kc] - phi_offset) / phi_scale
    scales = _ScalarPot3DScales{T}(
        L0, B0, phi_offset, phi_scale, scale_ratio, gauge_val, f_unc, d_unc
    )
    z0 = vec((phi_init .- phi_offset) ./ phi_scale)
    return scales, z0, (; data)
end

function _odil_build_level_ctx(
        state::ScalarPotentialGrid3D{T},
        ::VacuumModel,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        scales::_ScalarPot3DScales{T},
        meta,
    ) where {T}
    dom = state.domain
    data = meta.data
    n1, n2, n3 = state.grid_size
    xs = range(dom[1], dom[2]; length = n1)
    ys = range(dom[3], dom[4]; length = n2)
    zs = range(dom[5], dom[6]; length = n3)
    n_unknowns = n1 * n2 * n3
    n_int = (n1 - 2) * (n2 - 2) * (n3 - 2)
    n_smooth = _count_smoothness_3d_rows(n1, n2, n3)

    I = Int[]
    J = Int[]
    V = T[]
    rhs = T[]
    field_inv_sig = T[]
    dir_inv_sig = T[]
    row = 0
    phi_scale = scales.phi_scale

    for m in axes(data.f_pos, 1)
        any(k -> isfinite(data.f_val[m, k]), 1:3) || continue
        g_st = _grad_stencil_3d(xs, ys, zs, data.f_pos[m, 1], data.f_pos[m, 2], data.f_pos[m, 3])
        for k in 1:3
            vk = data.f_val[m, k]
            isfinite(vk) || continue
            row += 1
            inv_s = inv(scales.f_unc[m, k])
            push!(field_inv_sig, inv_s)
            for (idx, w) in g_st[k]
                val = -inv_s * phi_scale * w
                iszero(val) && continue
                push!(I, row); push!(J, idx); push!(V, val)
            end
            push!(rhs, inv_s * vk)
        end
    end
    n_field_obs = length(field_inv_sig)

    for m in eachindex(data.d_val)
        vd = data.d_val[m]
        isfinite(vd) || continue
        g_st = _grad_stencil_3d(xs, ys, zs, data.d_pos[m, 1], data.d_pos[m, 2], data.d_pos[m, 3])
        merged = _combine_stencils_3d(
            (
                (g_st[1], -data.d_dir[m, 1] * phi_scale),
                (g_st[2], -data.d_dir[m, 2] * phi_scale),
                (g_st[3], -data.d_dir[m, 3] * phi_scale),
            )
        )
        row += 1
        inv_s = inv(scales.d_unc[m])
        push!(dir_inv_sig, inv_s)
        for (idx, w) in merged
            val = inv_s * w
            iszero(val) && continue
            push!(I, row); push!(J, idx); push!(V, val)
        end
        push!(rhs, inv_s * vd)
    end
    n_dir_obs = length(dir_inv_sig)

    n_obs = n_field_obs + n_dir_obs
    n_obs_f = T(max(1, n_obs))
    w_pde = T(solver.pde_weight) * scales.scale_ratio * sqrt(n_obs_f / T(n_int))
    w_smooth = sqrt(T(solver.smoothness)) * scales.scale_ratio *
        sqrt(n_obs_f / T(max(1, n_smooth)))
    w_gauge = scales.scale_ratio * sqrt(n_obs_f)

    L_char = cbrt((dom[2] - dom[1]) * (dom[4] - dom[3]) * (dom[6] - dom[5]))
    phi_norm = phi_scale / (scales.B0 * scales.L0)
    row = _append_smoothness_3d!(
        I, J, V, rhs, row, xs, ys, zs, 0, w_smooth * phi_norm, L_char
    )

    row += 1
    push!(I, row)
    push!(J, _odil_grid_idx_3d(cld(n1, 2), cld(n2, 2), cld(n3, 2), n1, n2))
    push!(V, w_gauge)
    push!(rhs, w_gauge * scales.gauge_val)

    row_pde_start = row + 1
    inv_hx2 = inv(step(xs))^2
    inv_hy2 = inv(step(ys))^2
    inv_hz2 = inv(step(zs))^2
    pde_sc = w_pde * (scales.L0 / scales.B0) * phi_scale
    c_diag = -T(2) * (inv_hx2 + inv_hy2 + inv_hz2) * pde_sc
    cx = inv_hx2 * pde_sc
    cy = inv_hy2 * pde_sc
    cz = inv_hz2 * pde_sc
    @inbounds for k in 2:(n3 - 1), j in 2:(n2 - 1), i in 2:(n1 - 1)
        row += 1
        push!(I, row); push!(J, _odil_grid_idx_3d(i, j, k, n1, n2)); push!(V, c_diag)
        push!(I, row); push!(J, _odil_grid_idx_3d(i - 1, j, k, n1, n2)); push!(V, cx)
        push!(I, row); push!(J, _odil_grid_idx_3d(i + 1, j, k, n1, n2)); push!(V, cx)
        push!(I, row); push!(J, _odil_grid_idx_3d(i, j - 1, k, n1, n2)); push!(V, cy)
        push!(I, row); push!(J, _odil_grid_idx_3d(i, j + 1, k, n1, n2)); push!(V, cy)
        push!(I, row); push!(J, _odil_grid_idx_3d(i, j, k - 1, n1, n2)); push!(V, cz)
        push!(I, row); push!(J, _odil_grid_idx_3d(i, j, k + 1, n1, n2)); push!(V, cz)
        push!(rhs, zero(T))
    end

    A_lin = sparse(I, J, V, row, n_unknowns)
    return _ScalarPot3DCtx{T, typeof(xs), typeof(ys), typeof(zs)}(
        state, xs, ys, zs, n1, n2, n3, n_unknowns, n_int, scales, w_pde,
        A_lin, rhs, row, n_field_obs, n_dir_obs, field_inv_sig, dir_inv_sig, row_pde_start,
    )
end

function _odil_prolongate_z(
        z_prev::Vector{T}, ctx_prev::_ScalarPot3DCtx{T}, ctx_next::_ScalarPot3DCtx{T}
    ) where {T}
    phi_c = reshape(z_prev, ctx_prev.n1, ctx_prev.n2, ctx_prev.n3)
    phi_f = _prolongate_grid_3d(
        Array{T, 3}(phi_c),
        ctx_prev.xs, ctx_prev.ys, ctx_prev.zs,
        ctx_next.xs, ctx_next.ys, ctx_next.zs,
    )
    return vec(phi_f)
end

function _odil_eval_residual!(
        r::Vector{T}, z::Vector{T}, ctx::_ScalarPot3DCtx{T}
    ) where {T}
    mul!(r, ctx.A_lin, z)
    @inbounds for i in eachindex(r, ctx.lin_rhs)
        r[i] -= ctx.lin_rhs[i]
    end
    return r
end

function _odil_eval_residual_and_jacobian!(
        r::Vector{T}, z::Vector{T}, ctx::_ScalarPot3DCtx{T}
    ) where {T}
    _odil_eval_residual!(r, z, ctx)
    return r, ctx.A_lin
end

function _odil_finalize(
        z_final::Vector{T},
        r_final::Vector{T},
        J_final::SparseMatrixCSC{T, Int},
        ctx::_ScalarPot3DCtx{T},
        meta,
        converged::Bool,
        level_iters::Vector{Int},
        store_covariance::Bool,
    ) where {T}
    sc = ctx.scales
    phi = sc.phi_offset .+ sc.phi_scale .* reshape(z_final, ctx.n1, ctx.n2, ctx.n3)
    coeffs = _fit_bspline_3d(phi)

    pde_end = ctx.row_pde_start + ctx.n_int - 1
    pde_res = @view r_final[ctx.row_pde_start:pde_end]
    pde_rms = norm(pde_res) / (ctx.w_pde * sqrt(T(ctx.n_int))) * (sc.B0 / sc.L0)

    nf = ctx.n_field_obs
    nd = ctx.n_dir_obs
    field_rms = nf == 0 ? nothing :
        norm(T[r_final[k] / ctx.field_inv_sig[k] for k in 1:nf]) / sqrt(T(nf))
    directional_rms = nd == 0 ? nothing :
        norm(T[r_final[nf + k] / ctx.dir_inv_sig[k] for k in 1:nd]) / sqrt(T(nd))
    n_obs = nf + nd
    weighted_rms = n_obs == 0 ? nothing : norm(@view r_final[1:n_obs]) / sqrt(T(n_obs))

    covariance = store_covariance ?
        _build_odil_cov_3d(J_final, ctx, sc.phi_scale) : nothing
    diagnostics = (;
        converged,
        iterations = sum(level_iters),
        level_iterations = level_iters,
        pde_residual_rms = pde_rms,
        field_rms,
        directional_rms,
        weighted_rms,
        potential_range = extrema(phi),
        grid_size = ctx.state.grid_size,
        physics = :vacuum,
        covariance,
    )
    return ScalarPotentialField3D(ctx.xs, ctx.ys, ctx.zs, phi, coeffs, diagnostics)
end

# ---------------------------------------------------------------------------
# VectorPotentialGrid3D + nothing / VacuumModel / ForceFreeModel
# ---------------------------------------------------------------------------

const _VectorPot3DPhysics = Union{Nothing, VacuumModel, ForceFreeModel}

struct _VectorPot3DScales{T}
    L0::T
    B0::T
    A_scale::T
    scale_ratio::T
    gauge_val::NTuple{3, T}
    f_unc::Matrix{T}
    d_unc::Vector{T}
    j_unc::Matrix{T}
end

struct _VectorPot3DCtx{T, Rx, Ry, Rz}
    state::VectorPotentialGrid3D{T}
    physics_mode::Symbol
    alpha_fixed::T
    xs::Rx
    ys::Ry
    zs::Rz
    n1::Int
    n2::Int
    n3::Int
    n_nodes::Int
    n_A::Int
    n_unknowns::Int
    n_int::Int
    scales::_VectorPot3DScales{T}
    w_pde::T
    w_gauge::T
    eps_b::T
    A_lin::SparseMatrixCSC{T, Int}
    lin_rhs::Vector{T}
    B_op::SparseMatrixCSC{T, Int}
    C_op::SparseMatrixCSC{T, Int}
    static_rows::Int
    n_res::Int
    n_field_obs::Int
    n_dir_obs::Int
    n_current_obs::Int
    field_inv_sig::Vector{T}
    dir_inv_sig::Vector{T}
    current_inv_sig::Vector{T}
    row_gauge_start::Int
    row_pde_start::Int
end

_odil_use_matrix_free(ctx::_VectorPot3DCtx) = ctx.n_unknowns > 6000
function _odil_is_linear(ctx::_VectorPot3DCtx)
    return ctx.physics_mode !== :nlfff && ctx.physics_mode !== :lfff_free
end

function _vec3d_physics_mode(physics::_VectorPot3DPhysics, ::Type{T}) where {T}
    if physics === nothing
        return :none, zero(T)
    elseif physics isa VacuumModel
        return :vacuum, zero(T)
    elseif physics.alpha === nothing
        return :nlfff, zero(T)
    elseif physics.alpha === :free
        return :lfff_free, zero(T)
    else
        return :lfff_fixed, T(physics.alpha)
    end
end

function _build_interior_curl_and_curlcurl(
        xs::AbstractRange{T},
        ys::AbstractRange{T},
        zs::AbstractRange{T},
        B_fac::T,
        C_fac::T,
    ) where {T}
    n1, n2, n3 = length(xs), length(ys), length(zs)
    n_nodes = n1 * n2 * n3
    n_int = (n1 - 2) * (n2 - 2) * (n3 - 2)
    off_y = n_nodes
    off_z = 2 * n_nodes
    inv_2hx = T(0.5) * inv(step(xs))
    inv_2hy = T(0.5) * inv(step(ys))
    inv_2hz = T(0.5) * inv(step(zs))
    inv_hx2 = inv(step(xs))^2
    inv_hy2 = inv(step(ys))^2
    inv_hz2 = inv(step(zs))^2
    m_scale = inv_2hx * inv_2hy
    m_xz = inv_2hx * inv_2hz
    m_yz = inv_2hy * inv_2hz

    BI = Int[]; BJ = Int[]; BV = T[]
    CI = Int[]; CJ = Int[]; CV = T[]
    sizehint!(BI, 12 * n_int); sizehint!(BJ, 12 * n_int); sizehint!(BV, 12 * n_int)
    sizehint!(CI, 39 * n_int); sizehint!(CJ, 39 * n_int); sizehint!(CV, 39 * n_int)

    m = 0
    @inbounds for k in 2:(n3 - 1), j in 2:(n2 - 1), i in 2:(n1 - 1)
        m += 1
        rx = 3 * (m - 1) + 1
        ry = rx + 1
        rz = rx + 2

        idx_c = _odil_grid_idx_3d(i, j, k, n1, n2)
        idx_xm = _odil_grid_idx_3d(i - 1, j, k, n1, n2)
        idx_xp = _odil_grid_idx_3d(i + 1, j, k, n1, n2)
        idx_ym = _odil_grid_idx_3d(i, j - 1, k, n1, n2)
        idx_yp = _odil_grid_idx_3d(i, j + 1, k, n1, n2)
        idx_zm = _odil_grid_idx_3d(i, j, k - 1, n1, n2)
        idx_zp = _odil_grid_idx_3d(i, j, k + 1, n1, n2)

        bx_f = B_fac * inv_2hx
        by_f = B_fac * inv_2hy
        bz_f = B_fac * inv_2hz

        # Bx = ∂y Az - ∂z Ay
        push!(BI, rx); push!(BJ, off_z + idx_yp); push!(BV, by_f)
        push!(BI, rx); push!(BJ, off_z + idx_ym); push!(BV, -by_f)
        push!(BI, rx); push!(BJ, off_y + idx_zp); push!(BV, -bz_f)
        push!(BI, rx); push!(BJ, off_y + idx_zm); push!(BV, bz_f)
        # By = ∂z Ax - ∂x Az
        push!(BI, ry); push!(BJ, idx_zp); push!(BV, bz_f)
        push!(BI, ry); push!(BJ, idx_zm); push!(BV, -bz_f)
        push!(BI, ry); push!(BJ, off_z + idx_xp); push!(BV, -bx_f)
        push!(BI, ry); push!(BJ, off_z + idx_xm); push!(BV, bx_f)
        # Bz = ∂x Ay - ∂y Ax
        push!(BI, rz); push!(BJ, off_y + idx_xp); push!(BV, bx_f)
        push!(BI, rz); push!(BJ, off_y + idx_xm); push!(BV, -bx_f)
        push!(BI, rz); push!(BJ, idx_yp); push!(BV, -by_f)
        push!(BI, rz); push!(BJ, idx_ym); push!(BV, by_f)

        idx_xpyp = _odil_grid_idx_3d(i + 1, j + 1, k, n1, n2)
        idx_xpym = _odil_grid_idx_3d(i + 1, j - 1, k, n1, n2)
        idx_xmyp = _odil_grid_idx_3d(i - 1, j + 1, k, n1, n2)
        idx_xmym = _odil_grid_idx_3d(i - 1, j - 1, k, n1, n2)
        idx_xpzp = _odil_grid_idx_3d(i + 1, j, k + 1, n1, n2)
        idx_xpzm = _odil_grid_idx_3d(i + 1, j, k - 1, n1, n2)
        idx_xmzp = _odil_grid_idx_3d(i - 1, j, k + 1, n1, n2)
        idx_xmzm = _odil_grid_idx_3d(i - 1, j, k - 1, n1, n2)
        idx_ypzp = _odil_grid_idx_3d(i, j + 1, k + 1, n1, n2)
        idx_ypzm = _odil_grid_idx_3d(i, j + 1, k - 1, n1, n2)
        idx_ymzp = _odil_grid_idx_3d(i, j - 1, k + 1, n1, n2)
        idx_ymzm = _odil_grid_idx_3d(i, j - 1, k - 1, n1, n2)

        cxx = C_fac * inv_hx2
        cyy = C_fac * inv_hy2
        czz = C_fac * inv_hz2
        cxy = C_fac * m_scale
        cxz = C_fac * m_xz
        cyz = C_fac * m_yz

        # Cx = -(∂yy Ax + ∂zz Ax) + ∂xy Ay + ∂xz Az
        push!(CI, rx); push!(CJ, idx_c); push!(CV, T(2) * (cyy + czz))
        push!(CI, rx); push!(CJ, idx_yp); push!(CV, -cyy)
        push!(CI, rx); push!(CJ, idx_ym); push!(CV, -cyy)
        push!(CI, rx); push!(CJ, idx_zp); push!(CV, -czz)
        push!(CI, rx); push!(CJ, idx_zm); push!(CV, -czz)
        push!(CI, rx); push!(CJ, off_y + idx_xpyp); push!(CV, cxy)
        push!(CI, rx); push!(CJ, off_y + idx_xpym); push!(CV, -cxy)
        push!(CI, rx); push!(CJ, off_y + idx_xmyp); push!(CV, -cxy)
        push!(CI, rx); push!(CJ, off_y + idx_xmym); push!(CV, cxy)
        push!(CI, rx); push!(CJ, off_z + idx_xpzp); push!(CV, cxz)
        push!(CI, rx); push!(CJ, off_z + idx_xpzm); push!(CV, -cxz)
        push!(CI, rx); push!(CJ, off_z + idx_xmzp); push!(CV, -cxz)
        push!(CI, rx); push!(CJ, off_z + idx_xmzm); push!(CV, cxz)

        # Cy = ∂xy Ax - (∂xx Ay + ∂zz Ay) + ∂yz Az
        push!(CI, ry); push!(CJ, off_y + idx_c); push!(CV, T(2) * (cxx + czz))
        push!(CI, ry); push!(CJ, off_y + idx_xp); push!(CV, -cxx)
        push!(CI, ry); push!(CJ, off_y + idx_xm); push!(CV, -cxx)
        push!(CI, ry); push!(CJ, off_y + idx_zp); push!(CV, -czz)
        push!(CI, ry); push!(CJ, off_y + idx_zm); push!(CV, -czz)
        push!(CI, ry); push!(CJ, idx_xpyp); push!(CV, cxy)
        push!(CI, ry); push!(CJ, idx_xpym); push!(CV, -cxy)
        push!(CI, ry); push!(CJ, idx_xmyp); push!(CV, -cxy)
        push!(CI, ry); push!(CJ, idx_xmym); push!(CV, cxy)
        push!(CI, ry); push!(CJ, off_z + idx_ypzp); push!(CV, cyz)
        push!(CI, ry); push!(CJ, off_z + idx_ypzm); push!(CV, -cyz)
        push!(CI, ry); push!(CJ, off_z + idx_ymzp); push!(CV, -cyz)
        push!(CI, ry); push!(CJ, off_z + idx_ymzm); push!(CV, cyz)

        # Cz = ∂xz Ax + ∂yz Ay - (∂xx Az + ∂yy Az)
        push!(CI, rz); push!(CJ, off_z + idx_c); push!(CV, T(2) * (cxx + cyy))
        push!(CI, rz); push!(CJ, off_z + idx_xp); push!(CV, -cxx)
        push!(CI, rz); push!(CJ, off_z + idx_xm); push!(CV, -cxx)
        push!(CI, rz); push!(CJ, off_z + idx_yp); push!(CV, -cyy)
        push!(CI, rz); push!(CJ, off_z + idx_ym); push!(CV, -cyy)
        push!(CI, rz); push!(CJ, idx_xpzp); push!(CV, cxz)
        push!(CI, rz); push!(CJ, idx_xpzm); push!(CV, -cxz)
        push!(CI, rz); push!(CJ, idx_xmzp); push!(CV, -cxz)
        push!(CI, rz); push!(CJ, idx_xmzm); push!(CV, cxz)
        push!(CI, rz); push!(CJ, off_y + idx_ypzp); push!(CV, cyz)
        push!(CI, rz); push!(CJ, off_y + idx_ypzm); push!(CV, -cyz)
        push!(CI, rz); push!(CJ, off_y + idx_ymzp); push!(CV, -cyz)
        push!(CI, rz); push!(CJ, off_y + idx_ymzm); push!(CV, cyz)
    end
    B_op = sparse(BI, BJ, BV, 3 * n_int, 3 * n_nodes)
    C_op = sparse(CI, CJ, CV, 3 * n_int, 3 * n_nodes)
    return B_op, C_op
end

function _vec3d_warm_start(
        state0::VectorPotentialGrid3D{T},
        ws_mode::Symbol,
        solver::ODILSolver,
        scales::_VectorPot3DScales{T},
        data,
    ) where {T}
    ctx_ws = _build_vec3d_ctx(state0, ws_mode, zero(T), solver, scales, data)
    z0 = zeros(T, ctx_ws.n_unknowns)
    z_sol, _, _, _, _ = _solve_odil_lm(
        z0,
        ctx_ws;
        maxiters = min(solver.maxiters, 20),
        abstol = T(solver.abstol),
        reltol = T(solver.reltol),
        linsolve = solver.linsolve,
    )
    return z_sol, ctx_ws
end

function _odil_prepare(
        state0::VectorPotentialGrid3D{T},
        physics::_VectorPot3DPhysics,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        initial_state,
    ) where {T}
    dom = state0.domain
    mode, alpha_fixed = _vec3d_physics_mode(physics, T)
    data = _collect_3d_obs(observations, dom; allow_current = true)
    L0, B0, scale_ratio, f_unc, d_unc, j_unc = _compute_3d_scales(data, dom)
    A_char = max(B0 * L0, eps(T))

    init_A = initial_state isa NamedTuple ?
        get(initial_state, :vector_potential, nothing) : initial_state
    init_sc = initial_state isa NamedTuple ?
        get(initial_state, :scale, nothing) : nothing
    init_alpha = initial_state isa NamedTuple ?
        get(initial_state, :alpha, nothing) : nothing

    if init_sc !== nothing
        isfinite(init_sc) && init_sc > 0 ||
            throw(ArgumentError("initial_state scale must be finite and positive"))
    end
    A_scale = init_sc === nothing ? A_char : T(init_sc)

    n1, n2, n3 = state0.grid_size
    xs = range(dom[1], dom[2]; length = n1)
    ys = range(dom[3], dom[4]; length = n2)
    zs = range(dom[5], dom[6]; length = n3)
    n_nodes = n1 * n2 * n3
    n_A = 3 * n_nodes

    gauge_tmp = (zero(T), zero(T), zero(T))
    scales = _VectorPot3DScales{T}(
        L0, B0, A_scale, scale_ratio, gauge_tmp, f_unc, d_unc, j_unc
    )

    z_A0 = zeros(T, n_A)
    alpha_init = zero(T)
    if init_A isa AbstractArray{<:Real, 4}
        size(init_A, 1) == 3 ||
            throw(ArgumentError("initial_state vector_potential must have size (3, nx, ny, nz)"))
        xs_in = range(dom[1], dom[2]; length = size(init_A, 2))
        ys_in = range(dom[3], dom[4]; length = size(init_A, 3))
        zs_in = range(dom[5], dom[6]; length = size(init_A, 4))
        for c in 1:3
            ac = Array{T, 3}(view(init_A, c, :, :, :))
            af = _prolongate_grid_3d(ac, xs_in, ys_in, zs_in, xs, ys, zs)
            z_A0[((c - 1) * n_nodes + 1):(c * n_nodes)] .= vec(af) ./ A_scale
        end
    elseif init_A !== nothing
        @inbounds for k in 1:n3, j in 1:n2, i in 1:n1
            av = init_A(xs[i], ys[j], zs[k])
            idx = _odil_grid_idx_3d(i, j, k, n1, n2)
            z_A0[idx] = T(av[1]) / A_scale
            z_A0[n_nodes + idx] = T(av[2]) / A_scale
            z_A0[2 * n_nodes + idx] = T(av[3]) / A_scale
        end
    elseif mode === :nlfff || mode === :lfff_free
        ws_mode = mode === :lfff_free ? :none : :vacuum
        z_ws, ctx_ws = _vec3d_warm_start(state0, ws_mode, solver, scales, data)
        z_A0 .= z_ws
        if mode === :lfff_free && init_alpha === nothing
            b0 = ctx_ws.B_op * z_ws
            c0 = ctx_ws.C_op * z_ws
            bb = dot(b0, b0)
            if bb > zero(T)
                a_est = dot(c0, b0) / bb
                alpha_init = isfinite(a_est) ? clamp(a_est, -T(100), T(100)) : zero(T)
            end
        end
    end
    all(isfinite, z_A0) ||
        throw(ArgumentError("initial_state vector_potential must be finite"))
    if init_alpha !== nothing
        isfinite(init_alpha) ||
            throw(ArgumentError("initial_state alpha must be finite"))
        alpha_init = T(init_alpha) * L0
    end

    ic, jc, kc = cld(n1, 2), cld(n2, 2), cld(n3, 2)
    cidx = _odil_grid_idx_3d(ic, jc, kc, n1, n2)
    gauge_val = (z_A0[cidx], z_A0[n_nodes + cidx], z_A0[2 * n_nodes + cidx])
    scales = _VectorPot3DScales{T}(
        L0, B0, A_scale, scale_ratio, gauge_val, f_unc, d_unc, j_unc
    )
    z0 = mode === :lfff_free ? vcat(z_A0, T[alpha_init]) : z_A0
    return scales, z0, (; data, mode, alpha_fixed)
end

function _build_vec3d_ctx(
        state::VectorPotentialGrid3D{T},
        mode::Symbol,
        alpha_fixed::T,
        solver::ODILSolver,
        scales::_VectorPot3DScales{T},
        data,
    ) where {T}
    dom = state.domain
    n1, n2, n3 = state.grid_size
    xs = range(dom[1], dom[2]; length = n1)
    ys = range(dom[3], dom[4]; length = n2)
    zs = range(dom[5], dom[6]; length = n3)
    n_nodes = n1 * n2 * n3
    n_A = 3 * n_nodes
    off_y = n_nodes
    off_z = 2 * n_nodes
    n_int = (n1 - 2) * (n2 - 2) * (n3 - 2)
    n_smooth = _count_smoothness_3d_rows(n1, n2, n3)
    has_pde = mode !== :none
    is_nl = mode === :nlfff || mode === :lfff_free
    n_unknowns = mode === :lfff_free ? (n_A + 1) : n_A

    I = Int[]; J = Int[]; V = T[]; rhs = T[]
    field_inv_sig = T[]
    dir_inv_sig = T[]
    current_inv_sig = T[]
    row = 0
    A_scale = scales.A_scale

    # Observations: B = ∇ × A
    for m in axes(data.f_pos, 1)
        any(k -> isfinite(data.f_val[m, k]), 1:3) || continue
        dx, dy, dz = _grad_stencil_3d(
            xs, ys, zs, data.f_pos[m, 1], data.f_pos[m, 2], data.f_pos[m, 3]
        )
        for k in 1:3
            vk = data.f_val[m, k]
            isfinite(vk) || continue
            row += 1
            inv_s = inv(scales.f_unc[m, k])
            push!(field_inv_sig, inv_s)
            fac = inv_s * A_scale
            if k == 1 # Bx = ∂y Az - ∂z Ay
                for (idx, w) in dy
                    val = fac * w
                    iszero(val) || (push!(I, row); push!(J, off_z + idx); push!(V, val))
                end
                for (idx, w) in dz
                    val = -fac * w
                    iszero(val) || (push!(I, row); push!(J, off_y + idx); push!(V, val))
                end
            elseif k == 2 # By = ∂z Ax - ∂x Az
                for (idx, w) in dz
                    val = fac * w
                    iszero(val) || (push!(I, row); push!(J, idx); push!(V, val))
                end
                for (idx, w) in dx
                    val = -fac * w
                    iszero(val) || (push!(I, row); push!(J, off_z + idx); push!(V, val))
                end
            else # Bz = ∂x Ay - ∂y Ax
                for (idx, w) in dx
                    val = fac * w
                    iszero(val) || (push!(I, row); push!(J, off_y + idx); push!(V, val))
                end
                for (idx, w) in dy
                    val = -fac * w
                    iszero(val) || (push!(I, row); push!(J, idx); push!(V, val))
                end
            end
            push!(rhs, inv_s * vk)
        end
    end
    n_field_obs = length(field_inv_sig)

    for m in eachindex(data.d_val)
        vd = data.d_val[m]
        isfinite(vd) || continue
        dx, dy, dz = _grad_stencil_3d(
            xs, ys, zs, data.d_pos[m, 1], data.d_pos[m, 2], data.d_pos[m, 3]
        )
        d1, d2, d3 = data.d_dir[m, 1], data.d_dir[m, 2], data.d_dir[m, 3]
        row += 1
        inv_s = inv(scales.d_unc[m])
        push!(dir_inv_sig, inv_s)
        fac = inv_s * A_scale
        # d̂ · (∇ × A) = (d3 ∂x - d2 ∂z)... wait:
        # d1(∂y Az - ∂z Ay) + d2(∂z Ax - ∂x Az) + d3(∂x Ay - ∂y Ax)
        ax_m = _combine_stencils_3d(((dz, d2), (dy, -d3)))
        ay_m = _combine_stencils_3d(((dx, d3), (dz, -d1)))
        az_m = _combine_stencils_3d(((dy, d1), (dx, -d2)))
        for (idx, w) in ax_m
            val = fac * w
            iszero(val) || (push!(I, row); push!(J, idx); push!(V, val))
        end
        for (idx, w) in ay_m
            val = fac * w
            iszero(val) || (push!(I, row); push!(J, off_y + idx); push!(V, val))
        end
        for (idx, w) in az_m
            val = fac * w
            iszero(val) || (push!(I, row); push!(J, off_z + idx); push!(V, val))
        end
        push!(rhs, inv_s * vd)
    end
    n_dir_obs = length(dir_inv_sig)

    inv_mu0 = inv(T(μ₀))
    j_scale = A_scale * inv_mu0
    for m in axes(data.j_pos, 1)
        any(k -> isfinite(data.j_val[m, k]), 1:3) || continue
        cc = _curl_curl_stencils_3d(
            xs, ys, zs, data.j_pos[m, 1], data.j_pos[m, 2], data.j_pos[m, 3]
        )
        for k in 1:3
            vj = data.j_val[m, k]
            isfinite(vj) || continue
            row += 1
            inv_s = inv(scales.j_unc[m, k])
            push!(current_inv_sig, inv_s)
            _push_pairs!(I, J, V, row, cc[k], inv_s * j_scale)
            push!(rhs, inv_s * vj)
        end
    end
    n_current_obs = length(current_inv_sig)

    n_obs = n_field_obs + n_dir_obs + n_current_obs
    n_obs_f = T(max(1, n_obs))
    w_pde = T(solver.pde_weight) * scales.scale_ratio * sqrt(n_obs_f / T(3 * n_int))
    w_gauge_pde = T(solver.pde_weight) * scales.scale_ratio * sqrt(n_obs_f / T(n_int))
    w_smooth = sqrt(T(solver.smoothness)) * scales.scale_ratio *
        sqrt(n_obs_f / T(max(1, 3 * n_smooth)))
    w_pin = scales.scale_ratio * sqrt(n_obs_f)

    L_char = cbrt((dom[2] - dom[1]) * (dom[4] - dom[3]) * (dom[6] - dom[5]))
    B_fac = A_scale / scales.B0
    a_norm = B_fac / scales.L0
    for c in 0:2
        row = _append_smoothness_3d!(
            I, J, V, rhs, row, xs, ys, zs, c * n_nodes, w_smooth * a_norm, L_char
        )
    end

    ic, jc, kc = cld(n1, 2), cld(n2, 2), cld(n3, 2)
    cidx = _odil_grid_idx_3d(ic, jc, kc, n1, n2)
    for c in 1:3
        row += 1
        push!(I, row); push!(J, (c - 1) * n_nodes + cidx); push!(V, w_pin)
        push!(rhs, w_pin * scales.gauge_val[c])
    end

    # Interior Coulomb gauge: (A_scale / B0) * (∇ · A_norm) = 0
    row_gauge_start = row + 1
    inv_2hx = T(0.5) * inv(step(xs)) * B_fac
    inv_2hy = T(0.5) * inv(step(ys)) * B_fac
    inv_2hz = T(0.5) * inv(step(zs)) * B_fac
    gx = w_gauge_pde * inv_2hx
    gy = w_gauge_pde * inv_2hy
    gz = w_gauge_pde * inv_2hz
    @inbounds for k in 2:(n3 - 1), j in 2:(n2 - 1), i in 2:(n1 - 1)
        row += 1
        push!(I, row); push!(J, _odil_grid_idx_3d(i + 1, j, k, n1, n2)); push!(V, gx)
        push!(I, row); push!(J, _odil_grid_idx_3d(i - 1, j, k, n1, n2)); push!(V, -gx)
        push!(I, row); push!(J, off_y + _odil_grid_idx_3d(i, j + 1, k, n1, n2))
        push!(V, gy)
        push!(I, row); push!(J, off_y + _odil_grid_idx_3d(i, j - 1, k, n1, n2))
        push!(V, -gy)
        push!(I, row); push!(J, off_z + _odil_grid_idx_3d(i, j, k + 1, n1, n2))
        push!(V, gz)
        push!(I, row); push!(J, off_z + _odil_grid_idx_3d(i, j, k - 1, n1, n2))
        push!(V, -gz)
        push!(rhs, zero(T))
    end

    row_pde_start = row + 1
    B_fac = scales.A_scale / scales.B0
    C_fac = scales.L0 * B_fac
    B_op, C_op = _build_interior_curl_and_curlcurl(xs, ys, zs, B_fac, C_fac)
    if has_pde && !is_nl
        P_op = mode === :vacuum ? (w_pde .* C_op) :
            (w_pde .* (C_op - (alpha_fixed * scales.L0) .* B_op))
        A_static = sparse(I, J, V, row, n_unknowns)
        A_lin = vcat(A_static, P_op)
        append!(rhs, zeros(T, 3 * n_int))
        static_rows = length(rhs)
        n_res = static_rows
    else
        A_lin = sparse(I, J, V, row, n_unknowns)
        static_rows = row
        n_res = is_nl ? (static_rows + 3 * n_int) : static_rows
    end

    return _VectorPot3DCtx{T, typeof(xs), typeof(ys), typeof(zs)}(
        state, mode, alpha_fixed, xs, ys, zs, n1, n2, n3, n_nodes, n_A, n_unknowns, n_int,
        scales, w_pde, w_gauge_pde, T(0.1), A_lin, rhs, B_op, C_op,
        static_rows, n_res, n_field_obs, n_dir_obs, n_current_obs,
        field_inv_sig, dir_inv_sig, current_inv_sig, row_gauge_start, row_pde_start,
    )
end

function _odil_build_level_ctx(
        state::VectorPotentialGrid3D{T},
        ::_VectorPot3DPhysics,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        scales::_VectorPot3DScales{T},
        meta,
    ) where {T}
    return _build_vec3d_ctx(state, meta.mode, meta.alpha_fixed, solver, scales, meta.data)
end

function _odil_prolongate_z(
        z_prev::Vector{T}, ctx_prev::_VectorPot3DCtx{T}, ctx_next::_VectorPot3DCtx{T}
    ) where {T}
    z0 = zeros(T, ctx_next.n_unknowns)
    for c in 0:2
        src = @view z_prev[(c * ctx_prev.n_nodes + 1):((c + 1) * ctx_prev.n_nodes)]
        ac = Array{T, 3}(reshape(src, ctx_prev.n1, ctx_prev.n2, ctx_prev.n3))
        af = _prolongate_grid_3d(
            ac, ctx_prev.xs, ctx_prev.ys, ctx_prev.zs,
            ctx_next.xs, ctx_next.ys, ctx_next.zs,
        )
        z0[(c * ctx_next.n_nodes + 1):((c + 1) * ctx_next.n_nodes)] .= vec(af)
    end
    if ctx_next.physics_mode === :lfff_free
        z0[end] = z_prev[end]
    end
    return z0
end

function _odil_eval_residual!(
        r::Vector{T}, z::Vector{T}, ctx::_VectorPot3DCtx{T}
    ) where {T}
    r_stat = @view r[1:ctx.static_rows]
    mul!(r_stat, ctx.A_lin, z)
    @inbounds for i in 1:ctx.static_rows
        r[i] -= ctx.lin_rhs[i]
    end
    mode = ctx.physics_mode
    if mode === :lfff_free
        z_A = @view z[1:ctx.n_A]
        u_alpha = z[end]
        b = ctx.B_op * z_A
        c = ctx.C_op * z_A
        off = ctx.static_rows
        wp = ctx.w_pde
        @inbounds for i in eachindex(b)
            r[off + i] = wp * (c[i] - u_alpha * b[i])
        end
    elseif mode === :nlfff
        z_A = @view z[1:ctx.n_A]
        b = ctx.B_op * z_A
        c = ctx.C_op * z_A
        off = ctx.static_rows
        wp = ctx.w_pde
        eps2 = ctx.eps_b^2
        @inbounds for m in 1:ctx.n_int
            k = 3 * (m - 1) + 1
            bx, by, bz = b[k], b[k + 1], b[k + 2]
            cx, cy, cz = c[k], c[k + 1], c[k + 2]
            s = sqrt(bx * bx + by * by + bz * bz + eps2)
            inv_s = wp / s
            r[off + k] = inv_s * (cy * bz - cz * by)
            r[off + k + 1] = inv_s * (cz * bx - cx * bz)
            r[off + k + 2] = inv_s * (cx * by - cy * bx)
        end
    end
    return r
end

function _odil_eval_residual_and_jacobian!(
        r::Vector{T}, z::Vector{T}, ctx::_VectorPot3DCtx{T}
    ) where {T}
    mode = ctx.physics_mode
    if mode !== :lfff_free && mode !== :nlfff
        _odil_eval_residual!(r, z, ctx)
        return r, ctx.A_lin
    end
    r_stat = @view r[1:ctx.static_rows]
    mul!(r_stat, ctx.A_lin, z)
    @inbounds for i in 1:ctx.static_rows
        r[i] -= ctx.lin_rhs[i]
    end
    z_A = @view z[1:ctx.n_A]
    b = ctx.B_op * z_A
    c = ctx.C_op * z_A
    off = ctx.static_rows
    wp = ctx.w_pde

    if mode === :lfff_free
        u_alpha = z[end]
        @inbounds for i in eachindex(b)
            r[off + i] = wp * (c[i] - u_alpha * b[i])
        end
        J_A = wp .* (ctx.C_op - u_alpha .* ctx.B_op)
        J_alpha = sparse(1:(3 * ctx.n_int), ones(Int, 3 * ctx.n_int), -wp .* b, 3 * ctx.n_int, 1)
        return r, vcat(ctx.A_lin, hcat(J_A, J_alpha))
    end

    # NLFFF: f = (c × b) / s, s = sqrt(|b|^2 + eps_b^2)
    n3 = 3 * ctx.n_int
    eps2 = ctx.eps_b^2
    MI_c = Int[]; MJ_c = Int[]; MV_c = T[]
    MI_b = Int[]; MJ_b = Int[]; MV_b = T[]
    sizehint!(MI_c, 6 * ctx.n_int); sizehint!(MJ_c, 6 * ctx.n_int)
    sizehint!(MV_c, 6 * ctx.n_int)
    sizehint!(MI_b, 9 * ctx.n_int); sizehint!(MJ_b, 9 * ctx.n_int)
    sizehint!(MV_b, 9 * ctx.n_int)
    @inbounds for m in 1:ctx.n_int
        k = 3 * (m - 1) + 1
        bx, by, bz = b[k], b[k + 1], b[k + 2]
        cx, cy, cz = c[k], c[k + 1], c[k + 2]
        s2 = bx * bx + by * by + bz * bz + eps2
        s = sqrt(s2)
        inv_s = inv(s)
        w_s = wp * inv_s
        fx = (cy * bz - cz * by) * inv_s
        fy = (cz * bx - cx * bz) * inv_s
        fz = (cx * by - cy * bx) * inv_s
        r[off + k] = wp * fx
        r[off + k + 1] = wp * fy
        r[off + k + 2] = wp * fz

        # M_c = w_s * (-[b]_×)
        push!(MI_c, k); push!(MJ_c, k + 1); push!(MV_c, w_s * bz)
        push!(MI_c, k); push!(MJ_c, k + 2); push!(MV_c, -w_s * by)
        push!(MI_c, k + 1); push!(MJ_c, k); push!(MV_c, -w_s * bz)
        push!(MI_c, k + 1); push!(MJ_c, k + 2); push!(MV_c, w_s * bx)
        push!(MI_c, k + 2); push!(MJ_c, k); push!(MV_c, w_s * by)
        push!(MI_c, k + 2); push!(MJ_c, k + 1); push!(MV_c, -w_s * bx)

        # M_b = w_s * [c]_× - (wp / s2) * f * b'
        d_s = wp / s2
        for (ri, fi, ci) in (
                (k, fx, (zero(T), -cz, cy)),
                (k + 1, fy, (cz, zero(T), -cx)),
                (k + 2, fz, (-cy, cx, zero(T))),
            )
            push!(MI_b, ri); push!(MJ_b, k); push!(MV_b, w_s * ci[1] - d_s * fi * bx)
            push!(MI_b, ri); push!(MJ_b, k + 1); push!(MV_b, w_s * ci[2] - d_s * fi * by)
            push!(MI_b, ri); push!(MJ_b, k + 2); push!(MV_b, w_s * ci[3] - d_s * fi * bz)
        end
    end
    M_c = sparse(MI_c, MJ_c, MV_c, n3, n3)
    M_b = sparse(MI_b, MJ_b, MV_b, n3, n3)
    J_pde = M_c * ctx.C_op + M_b * ctx.B_op
    return r, vcat(ctx.A_lin, J_pde)
end

function _odil_finalize(
        z_final::Vector{T},
        r_final::Vector{T},
        J_final::SparseMatrixCSC{T, Int},
        ctx::_VectorPot3DCtx{T},
        meta,
        converged::Bool,
        level_iters::Vector{Int},
        store_covariance::Bool,
    ) where {T}
    sc = ctx.scales
    A = Array{T, 4}(undef, 3, ctx.n1, ctx.n2, ctx.n3)
    coeffs = ntuple(3) do c
        src = @view z_final[((c - 1) * ctx.n_nodes + 1):(c * ctx.n_nodes)]
        ac = sc.A_scale .* Array{T, 3}(reshape(src, ctx.n1, ctx.n2, ctx.n3))
        @inbounds A[c, :, :, :] .= ac
        _fit_bspline_3d(ac)
    end

    g_end = ctx.row_gauge_start + ctx.n_int - 1
    gauge_rms = norm(@view r_final[ctx.row_gauge_start:g_end]) /
        (ctx.w_gauge * sqrt(T(ctx.n_int)))
    mode = ctx.physics_mode
    pde_rms = if mode === :none
        nothing
    else
        pde_end = ctx.row_pde_start + 3 * ctx.n_int - 1
        norm(@view r_final[ctx.row_pde_start:pde_end]) /
            (ctx.w_pde * sqrt(T(3 * ctx.n_int)))
    end
    alpha_out = if mode === :lfff_free
        z_final[end] / sc.L0
    elseif mode === :lfff_fixed
        ctx.alpha_fixed
    else
        nothing
    end

    nf = ctx.n_field_obs
    nd = ctx.n_dir_obs
    nj = ctx.n_current_obs
    field_rms = nf == 0 ? nothing :
        norm(T[r_final[k] / ctx.field_inv_sig[k] for k in 1:nf]) / sqrt(T(nf))
    directional_rms = nd == 0 ? nothing :
        norm(T[r_final[nf + k] / ctx.dir_inv_sig[k] for k in 1:nd]) / sqrt(T(nd))
    current_rms = nj == 0 ? nothing :
        norm(T[r_final[nf + nd + k] / ctx.current_inv_sig[k] for k in 1:nj]) / sqrt(T(nj))
    n_obs = nf + nd + nj
    weighted_rms = n_obs == 0 ? nothing : norm(@view r_final[1:n_obs]) / sqrt(T(n_obs))

    covariance = store_covariance ?
        _build_odil_cov_3d(J_final, ctx, sc.A_scale) : nothing
    diagnostics = (;
        converged,
        iterations = sum(level_iters),
        level_iterations = level_iters,
        pde_residual_rms = pde_rms,
        gauge_residual_rms = gauge_rms,
        field_rms,
        directional_rms,
        current_rms,
        weighted_rms,
        alpha = alpha_out,
        grid_size = ctx.state.grid_size,
        physics = mode,
        covariance,
    )
    return VectorPotentialField3D(ctx.xs, ctx.ys, ctx.zs, A, coeffs, diagnostics)
end
