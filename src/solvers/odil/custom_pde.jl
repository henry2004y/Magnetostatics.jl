function _odil_local_val_and_jac!(vals, J_q, J_p, f, q, p)
    throw(
        ArgumentError(
            "CustomPDEModel requires ForwardDiff.jl for automatic differentiation; " *
                "run `using ForwardDiff` before calling `solve`"
        )
    )
end

function _extract_probe_values(out, ::Type{T}) where {T}
    if out isa Real
        return 1, T[T(out)]
    elseif out isa Tuple || out isa AbstractVector
        n = length(out)
        n >= 1 || throw(ArgumentError("CustomPDEModel residual must be non-empty"))
        all(v -> v isa Real, out) ||
            throw(ArgumentError("CustomPDEModel residual entries must be real numbers"))
        return n, T[T(out[e]) for e in 1:n]
    end
    throw(
        ArgumentError(
            "CustomPDEModel residual must return a real scalar, tuple, or vector"
        )
    )
end

function _probe_custom_pde(
        model::CustomPDEModel, q0::SVector{K, T}, make_jet
    ) where {K, T}
    jet0 = make_jet(q0)
    out = model.params === nothing ?
        model.residual(jet0) : model.residual(jet0, Vector{T}(model.params))
    return _extract_probe_values(out, T)
end

function _is_shift_invariant(
        model::CustomPDEModel,
        q0::SVector{K, T},
        dq::SVector{K, T},
        make_jet,
        val0::Vector{T},
    ) where {K, T}
    out = try
        jet = make_jet(q0 + dq)
        model.params === nothing ?
            model.residual(jet) : model.residual(jet, Vector{T}(model.params))
    catch err
        err isa DomainError && return false
        rethrow()
    end
    n_s, val_s = _extract_probe_values(out, T)
    n_s == length(val0) || return false
    @inbounds for e in eachindex(val0, val_s)
        tol = T(1.0e-12) * max(one(T), abs(val0[e]))
        isapprox(val_s[e], val0[e]; atol = tol, rtol = T(1.0e-12)) || return false
    end
    return true
end

_custom_param_scales(::Nothing, ::Type{T}) where {T} = T[]

function _custom_param_scales(params::Vector{T}, ::Type{T}) where {T}
    return T[max(abs(pk), one(T)) for pk in params]
end

function _custom_physical_params(
        z::Vector{T}, offset_p::Int, p_scales::Vector{T}
    ) where {T}
    isempty(p_scales) && return nothing
    n = length(p_scales)
    p = Vector{T}(undef, n)
    @inbounds for k in 1:n
        p[k] = p_scales[k] * z[offset_p + k]
    end
    return p
end

function _custom_pde_rms(
        r_final::Vector{T}, row_start::Int, n_rows::Int, w_pde::T
    ) where {T}
    n_rows == 0 && return zero(T)
    pde_res = @view r_final[row_start:(row_start + n_rows - 1)]
    return norm(pde_res) / (w_pde * sqrt(T(n_rows)))
end

function _eval_custom_val!(vals::Vector{T}, f, jet, p::Nothing) where {T}
    out = f(jet)
    if out isa Real
        vals[1] = T(out)
    else
        @inbounds for e in eachindex(vals)
            vals[e] = T(out[e])
        end
    end
    return nothing
end

function _eval_custom_val!(vals::Vector{T}, f, jet, p::Vector{T}) where {T}
    out = f(jet, p)
    if out isa Real
        vals[1] = T(out)
    else
        @inbounds for e in eachindex(vals)
            vals[e] = T(out[e])
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------
# FluxGrid2D + CustomPDEModel
# ---------------------------------------------------------------------------

struct _CustomFlux2DCtx{T, Rx, Ry, F}
    state::FluxGrid2D{T}
    xs::Rx
    ys::Ry
    n1::Int
    n2::Int
    n_psi::Int
    offset_f::Int
    n_f_active::Int
    offset_p::Int
    n_params::Int
    n_unknowns::Int
    n_int::Int
    n_eq::Int
    toroidal_mode::Symbol
    scales::_Flux2DScales{T}
    residual::F
    res_scale::T
    p_scales::Vector{T}
    w_pde::T
    A_lin::SparseMatrixCSC{T, Int}
    lin_rhs::Vector{T}
    static_rows::Int
    n_res::Int
    row_pde_start::Int
    b_pol_inv_sig::Vector{T}
    dir_inv_sig::Vector{T}
    psi_inv_sig::Vector{T}
    j_inv_sig::Vector{T}
end

_odil_is_linear(::_CustomFlux2DCtx) = false

function _odil_prepare(
        state0::FluxGrid2D{T},
        model::CustomPDEModel,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        initial_state,
    ) where {T}
    geom = state0.geometry
    xmin, xmax, ymin, ymax = state0.domain
    L0 = max(xmax - xmin, ymax - ymin)
    R_mid = (xmin + xmax) / T(2)
    data = _collect_flux2d_obs(state0, observations)
    isempty(data.p_val) || throw(
        ArgumentError("CustomPDEModel does not support PressureObservations on FluxGrid2D")
    )

    b_fin = vcat(filter(isfinite, vec(data.f_val)), filter(isfinite, data.d_val))
    B0 = isempty(b_fin) ? one(T) : max(norm(b_fin) / sqrt(T(length(b_fin))), T(1.0e-15))
    psi_char = geom === :planar ? max(B0 * L0, eps(T)) : max(B0 * R_mid * L0, eps(T))
    F0 = geom === :planar ? B0 : max(B0 * R_mid, eps(T))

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
    p_unc = T[]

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
    toroidal_mode = has_tor_data ? :grid : :none

    init_flux = initial_state isa NamedTuple ? get(initial_state, :flux, nothing) :
        initial_state
    init_off = initial_state isa NamedTuple ?
        get(initial_state, :flux_offset, nothing) : nothing
    init_sc = initial_state isa NamedTuple ?
        get(initial_state, :flux_scale, nothing) : nothing

    n1_0, n2_0 = state0.grid_size
    xs_0 = range(xmin, xmax; length = n1_0)
    ys_0 = range(ymin, ymax; length = n2_0)
    psi_init = if init_flux isa AbstractMatrix
        xs_in = range(xmin, xmax; length = size(init_flux, 1))
        ys_in = range(ymin, ymax; length = size(init_flux, 2))
        _prolongate_grid_2d(T.(init_flux), xs_in, ys_in, xs_0, ys_0)
    elseif init_flux !== nothing
        [T(init_flux(u, v)) for u in xs_0, v in ys_0]
    else
        zeros(T, n1_0, n2_0)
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

    pmin, pmax = extrema(psi_init)
    span = (pmax - pmin) / T(2)
    psi_offset = init_off !== nothing ? T(init_off) : (pmin + pmax) / T(2)
    psi_scale = if init_sc !== nothing
        T(init_sc)
    elseif span <= psi_char * T(1.0e-8)
        psi_char
    else
        max(span, psi_char * T(1.0e-8)) * T(1.1)
    end
    ic0, jc0 = cld(n1_0, 2), cld(n2_0, 2)
    gauge_val = (psi_init[ic0, jc0] - psi_offset) / psi_scale

    scales = _Flux2DScales{T}(
        L0, B0, R_mid, one(T), F0, psi_offset, psi_scale, scale_ratio, gauge_val,
        toroidal_mode, false, false, true, 0, -1,
        f_unc, d_unc, fl_unc, p_unc, j_unc,
    )
    p_scales = _custom_param_scales(
        model.params === nothing ? nothing : Vector{T}(model.params), T
    )
    n_psi = n1_0 * n2_0
    n_f = toroidal_mode === :grid ? n_psi : 0
    n_p = length(p_scales)
    z0 = zeros(T, n_psi + n_f + n_p)
    z0[1:n_psi] .= vec((psi_init .- psi_offset) ./ psi_scale)
    inv_hx = inv(step(xs_0))
    inv_hy = inv(step(ys_0))
    inv_2hx = T(0.5) * inv_hx
    inv_2hy = T(0.5) * inv_hy
    inv_hx2 = inv_hx^2
    inv_hy2 = inv_hy^2
    q0 = SVector{5, T}(
        z0[_odil_grid_idx(ic0, jc0, n1_0)],
        z0[_odil_grid_idx(ic0 - 1, jc0, n1_0)],
        z0[_odil_grid_idx(ic0 + 1, jc0, n1_0)],
        z0[_odil_grid_idx(ic0, jc0 - 1, n1_0)],
        z0[_odil_grid_idx(ic0, jc0 + 1, n1_0)],
    )
    x_mid, y_mid = xs_0[ic0], ys_0[jc0]
    make_jet = q -> _flux2d_jet(
        q, psi_offset, psi_scale, inv_2hx, inv_2hy, inv_hx2, inv_hy2, x_mid, y_mid, geom
    )
    n_eq, val0 = _probe_custom_pde(model, q0, make_jet)
    pin_psi = _is_shift_invariant(
        model, q0, SVector{5, T}(fill(T(1.0e-2), 5)), make_jet, val0
    )
    if n_p > 0
        offset_p = n_psi + n_f
        @inbounds for k in 1:n_p
            z0[offset_p + k] = T(model.params[k]) / p_scales[k]
        end
    end
    meta = (; data, n_eq, p_scales, pin_psi)
    return scales, z0, meta
end

@inline function _flux2d_jet(
        q, psi_offset, psi_scale, inv_2hx, inv_2hy, inv_hx2, inv_hy2, x, y, geom::Symbol
    )
    u, um, up, ud, uu = q[1], q[2], q[3], q[4], q[5]
    psi = psi_offset + psi_scale * u
    dx = psi_scale * (up - um) * inv_2hx
    dy = psi_scale * (uu - ud) * inv_2hy
    dxx = psi_scale * (um - 2u + up) * inv_hx2
    dyy = psi_scale * (ud - 2u + uu) * inv_hy2
    laplacian = geom === :axisymmetric ? (dxx - dx / x + dyy) : (dxx + dyy)
    return (; psi, dx, dy, dxx, dyy, laplacian, x, y)
end

function _odil_build_level_ctx(
        state::FluxGrid2D{T},
        model::CustomPDEModel,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        scales::_Flux2DScales{T},
        meta,
    ) where {T}
    xmin, xmax, ymin, ymax = state.domain
    n1, n2 = state.grid_size
    xs = range(xmin, xmax; length = n1)
    ys = range(ymin, ymax; length = n2)
    geom = state.geometry
    frame = state.frame
    data = meta.data
    n_eq = meta.n_eq
    p_scales = meta.p_scales
    n_psi = n1 * n2
    toroidal_mode = scales.toroidal_mode
    n_f_active = toroidal_mode === :grid ? n_psi : 0
    offset_f = n_psi
    offset_p = offset_f + n_f_active
    n_params = length(p_scales)
    n_unknowns = offset_p + n_params
    psi_scale = scales.psi_scale

    I = Int[]
    J = Int[]
    V = T[]
    rhs = T[]
    row = 0

    b_pol_inv_sig = T[]
    for m in axes(data.f_pos, 1)
        u, v = data.f_pos[m, 1], data.f_pos[m, 2]
        if geom === :planar
            any(k -> isfinite(data.f_val[m, k]), 1:3) || continue
            dx_p, dy_p = _grad_stencil_2d(xs, ys, u, v)
            ist = toroidal_mode === :grid ? _interp_stencil_2d(xs, ys, u, v) : nothing
            for k in 1:3
                vk = data.f_val[m, k]
                isfinite(vk) || continue
                q1, q2, q3 = frame[k, 1], frame[k, 2], frame[k, 3]
                inv_s = inv(scales.f_unc[m, k])
                grad_st = _make_stencil(
                    _combine_stencils(dx_p, dy_p, -q2 * psi_scale, q1 * psi_scale)
                )
                row += 1
                _push_pairs!(I, J, V, row, grad_st, inv_s)
                if abs(q3) > eps(T) && ist !== nothing
                    tor_fac = inv_s * q3 * scales.B0
                    @inbounds for p in eachindex(ist.indices, ist.weights)
                        w = tor_fac * ist.weights[p]
                        iszero(w) && continue
                        push!(I, row); push!(J, offset_f + ist.indices[p]); push!(V, w)
                    end
                end
                push!(rhs, inv_s * vk)
                push!(b_pol_inv_sig, inv_s)
            end
        else
            any(k -> isfinite(data.f_val[m, k]), 1:3) || continue
            dx_p, dy_p = _grad_stencil_2d(xs, ys, u, v)
            inv_R = inv(u)
            if isfinite(data.f_val[m, 1])
                row += 1
                inv_s = inv(scales.f_unc[m, 1])
                _push_pairs!(I, J, V, row, _make_stencil(dy_p), -inv_s * psi_scale * inv_R)
                push!(rhs, inv_s * data.f_val[m, 1])
                push!(b_pol_inv_sig, inv_s)
            end
            if isfinite(data.f_val[m, 2])
                row += 1
                inv_s = inv(scales.f_unc[m, 2])
                ist = _interp_stencil_2d(xs, ys, u, v)
                tor_fac = inv_s * scales.F0 * inv_R
                @inbounds for p in eachindex(ist.indices, ist.weights)
                    w = tor_fac * ist.weights[p]
                    iszero(w) && continue
                    push!(I, row); push!(J, offset_f + ist.indices[p]); push!(V, w)
                end
                push!(rhs, inv_s * data.f_val[m, 2])
                push!(b_pol_inv_sig, inv_s)
            end
            if isfinite(data.f_val[m, 3])
                row += 1
                inv_s = inv(scales.f_unc[m, 3])
                _push_pairs!(I, J, V, row, _make_stencil(dx_p), inv_s * psi_scale * inv_R)
                push!(rhs, inv_s * data.f_val[m, 3])
                push!(b_pol_inv_sig, inv_s)
            end
        end
    end

    c_pol1 = 1
    c_pol2 = geom === :planar ? 2 : 3
    c_tor = geom === :planar ? 3 : 2
    dir_inv_sig = T[]
    for m in eachindex(data.d_val)
        val = data.d_val[m]
        isfinite(val) || continue
        u, v = data.d_pos[m, 1], data.d_pos[m, 2]
        d1, d2, dt = data.d_dir[m, c_pol1], data.d_dir[m, c_pol2], data.d_dir[m, c_tor]
        dx_p, dy_p = _grad_stencil_2d(xs, ys, u, v)
        cx = d2 * (geom === :planar ? -psi_scale : psi_scale / u)
        cy = d1 * (geom === :planar ? psi_scale : -psi_scale / u)
        grad_st = _make_stencil(_combine_stencils(dx_p, dy_p, cx, cy))
        inv_s = inv(scales.d_unc[m])
        row += 1
        _push_pairs!(I, J, V, row, grad_st, inv_s)
        if abs(dt) > eps(T) && toroidal_mode === :grid
            ist = _interp_stencil_2d(xs, ys, u, v)
            tor_fac = inv_s * (geom === :planar ? dt * scales.B0 : dt * scales.F0 / u)
            @inbounds for p in eachindex(ist.indices, ist.weights)
                w = tor_fac * ist.weights[p]
                iszero(w) && continue
                push!(I, row); push!(J, offset_f + ist.indices[p]); push!(V, w)
            end
        end
        push!(rhs, inv_s * val)
        push!(dir_inv_sig, inv_s)
    end

    psi_inv_sig = T[]
    for m in eachindex(data.fl_val)
        val = data.fl_val[m]
        isfinite(val) || continue
        row += 1
        inv_s = inv(scales.fl_unc[m])
        ist = _interp_stencil_2d(xs, ys, data.fl_pos[m, 1], data.fl_pos[m, 2])
        _push_pairs!(I, J, V, row, ist, inv_s * psi_scale)
        push!(rhs, inv_s * (val - scales.psi_offset))
        push!(psi_inv_sig, inv_s)
    end

    j_inv_sig = T[]
    inv_mu0 = inv(T(μ₀))
    for m in eachindex(data.j_val)
        val = data.j_val[m]
        isfinite(val) || continue
        u, v = data.j_pos[m, 1], data.j_pos[m, 2]
        row += 1
        inv_s = inv(scales.j_unc[m])
        jsc = geom === :planar ? (-psi_scale * inv_mu0) : (-psi_scale * inv_mu0 / u)
        _push_pairs!(I, J, V, row, _make_stencil(_pde_stencil_at_point(xs, ys, u, v, geom)), inv_s * jsc)
        push!(rhs, inv_s * val)
        push!(j_inv_sig, inv_s)
    end

    n_obs = length(b_pol_inv_sig) + length(dir_inv_sig) +
        length(psi_inv_sig) + length(j_inv_sig)
    n_obs_f = T(max(1, n_obs))
    n_int = (n1 - 2) * (n2 - 2)
    n_smooth_base = (n1 - 3) * n2 + n1 * (n2 - 3) + 2 * (n1 - 2) + 2 * (n2 - 2) + 4
    n_smooth = toroidal_mode === :grid ? 2 * n_smooth_base : n_smooth_base
    w_smooth = sqrt(T(solver.smoothness)) * scales.scale_ratio * sqrt(n_obs_f / T(n_smooth))
    w_pde = T(solver.pde_weight) * scales.scale_ratio * sqrt(n_obs_f / T(n_eq * n_int))
    L_char = sqrt((xmax - xmin) * (ymax - ymin))
    curv_scale = geom === :planar ?
        (psi_scale / scales.B0) : (psi_scale / (scales.R_mid * scales.B0))
    row = _append_smoothness_2d!(I, J, V, rhs, row, xs, ys, 0, w_smooth, curv_scale, L_char)
    if toroidal_mode === :grid
        row = _append_smoothness_2d!(
            I, J, V, rhs, row, xs, ys, offset_f, w_smooth, one(T), L_char^2
        )
    end
    if isempty(psi_inv_sig) && meta.pin_psi
        w_gauge = T(1.0e-6) * scales.scale_ratio * sqrt(n_obs_f)
        row += 1
        push!(I, row)
        push!(J, _odil_grid_idx(cld(n1, 2), cld(n2, 2), n1))
        push!(V, w_gauge)
        push!(rhs, w_gauge * scales.gauge_val)
    end

    A_lin = sparse(I, J, V, row, n_unknowns)
    static_rows = row
    row_pde_start = static_rows + 1
    n_res = static_rows + n_eq * n_int
    res_scale = T(model.scale)
    return _CustomFlux2DCtx{T, typeof(xs), typeof(ys), typeof(model.residual)}(
        state, xs, ys, n1, n2, n_psi, offset_f, n_f_active, offset_p, n_params, n_unknowns,
        n_int, n_eq, toroidal_mode, scales, model.residual, res_scale, p_scales, w_pde,
        A_lin, rhs, static_rows, n_res, row_pde_start,
        b_pol_inv_sig, dir_inv_sig, psi_inv_sig, j_inv_sig,
    )
end

function _odil_prolongate_z(
        z_prev::Vector{T}, ctx_prev::_CustomFlux2DCtx{T}, ctx_next::_CustomFlux2DCtx{T}
    ) where {T}
    z0 = zeros(T, ctx_next.n_unknowns)
    psi_c = Array{T, 2}(reshape(view(z_prev, 1:ctx_prev.n_psi), ctx_prev.n1, ctx_prev.n2))
    psi_f = _prolongate_grid_2d(
        psi_c, ctx_prev.xs, ctx_prev.ys, ctx_next.xs, ctx_next.ys
    )
    z0[1:ctx_next.n_psi] .= vec(psi_f)
    if ctx_next.toroidal_mode === :grid
        f_c = Array{T, 2}(
            reshape(
                view(z_prev, (ctx_prev.offset_f + 1):(ctx_prev.offset_f + ctx_prev.n_f_active)),
                ctx_prev.n1, ctx_prev.n2,
            )
        )
        f_f = _prolongate_grid_2d(
            f_c, ctx_prev.xs, ctx_prev.ys, ctx_next.xs, ctx_next.ys
        )
        z0[(ctx_next.offset_f + 1):(ctx_next.offset_f + ctx_next.n_f_active)] .= vec(f_f)
    end
    if ctx_next.n_params > 0
        z0[(ctx_next.offset_p + 1):end] .= @view z_prev[(ctx_prev.offset_p + 1):end]
    end
    return z0
end

function _odil_eval_residual!(
        r::Vector{T}, z::Vector{T}, ctx::_CustomFlux2DCtx{T}
    ) where {T}
    r_stat = @view r[1:ctx.static_rows]
    mul!(r_stat, ctx.A_lin, z)
    @inbounds for i in 1:ctx.static_rows
        r[i] -= ctx.lin_rhs[i]
    end
    n1, n2 = ctx.n1, ctx.n2
    inv_hx = inv(step(ctx.xs))
    inv_hy = inv(step(ctx.ys))
    inv_2hx = T(0.5) * inv_hx
    inv_2hy = T(0.5) * inv_hy
    inv_hx2 = inv_hx^2
    inv_hy2 = inv_hy^2
    sc_ = ctx.scales
    geom = ctx.state.geometry
    w_eff = ctx.w_pde / ctx.res_scale
    p_phys = _custom_physical_params(z, ctx.offset_p, ctx.p_scales)
    vals = Vector{T}(undef, ctx.n_eq)
    row = ctx.row_pde_start - 1
    @inbounds for j in 2:(n2 - 1), i in 2:(n1 - 1)
        c = _odil_grid_idx(i, j, n1)
        cm = _odil_grid_idx(i - 1, j, n1)
        cp = _odil_grid_idx(i + 1, j, n1)
        cd = _odil_grid_idx(i, j - 1, n1)
        cu = _odil_grid_idx(i, j + 1, n1)
        q = SVector{5, T}(z[c], z[cm], z[cp], z[cd], z[cu])
        jet = _flux2d_jet(
            q, sc_.psi_offset, sc_.psi_scale, inv_2hx, inv_2hy, inv_hx2, inv_hy2,
            ctx.xs[i], ctx.ys[j], geom,
        )
        _eval_custom_val!(vals, ctx.residual, jet, p_phys)
        for e in 1:ctx.n_eq
            row += 1
            r[row] = w_eff * vals[e]
        end
    end
    return r
end

function _odil_eval_residual_and_jacobian!(
        r::Vector{T}, z::Vector{T}, ctx::_CustomFlux2DCtx{T}
    ) where {T}
    r_stat = @view r[1:ctx.static_rows]
    mul!(r_stat, ctx.A_lin, z)
    @inbounds for i in 1:ctx.static_rows
        r[i] -= ctx.lin_rhs[i]
    end
    n1, n2 = ctx.n1, ctx.n2
    inv_hx = inv(step(ctx.xs))
    inv_hy = inv(step(ctx.ys))
    inv_2hx = T(0.5) * inv_hx
    inv_2hy = T(0.5) * inv_hy
    inv_hx2 = inv_hx^2
    inv_hy2 = inv_hy^2
    sc_ = ctx.scales
    geom = ctx.state.geometry
    w_eff = ctx.w_pde / ctx.res_scale
    p_phys = _custom_physical_params(z, ctx.offset_p, ctx.p_scales)
    vals = Vector{T}(undef, ctx.n_eq)
    J_q = Matrix{T}(undef, ctx.n_eq, 5)
    J_p = Matrix{T}(undef, ctx.n_eq, ctx.n_params)
    n_pde_rows = ctx.n_eq * ctx.n_int
    PI = Int[]
    PJ = Int[]
    PV = T[]
    sizehint!(PI, n_pde_rows * (5 + ctx.n_params))
    sizehint!(PJ, n_pde_rows * (5 + ctx.n_params))
    sizehint!(PV, n_pde_rows * (5 + ctx.n_params))

    f_local = if p_phys === nothing
        (qv, x, y) -> ctx.residual(
            _flux2d_jet(
                qv, sc_.psi_offset, sc_.psi_scale, inv_2hx, inv_2hy, inv_hx2, inv_hy2,
                x, y, geom,
            )
        )
    else
        (qv, pv, x, y) -> ctx.residual(
            _flux2d_jet(
                qv, sc_.psi_offset, sc_.psi_scale, inv_2hx, inv_2hy, inv_hx2, inv_hy2,
                x, y, geom,
            ),
            pv,
        )
    end

    lrow = 0
    @inbounds for j in 2:(n2 - 1), i in 2:(n1 - 1)
        c = _odil_grid_idx(i, j, n1)
        cm = _odil_grid_idx(i - 1, j, n1)
        cp = _odil_grid_idx(i + 1, j, n1)
        cd = _odil_grid_idx(i, j - 1, n1)
        cu = _odil_grid_idx(i, j + 1, n1)
        cols = (c, cm, cp, cd, cu)
        q = SVector{5, T}(z[c], z[cm], z[cp], z[cd], z[cu])
        x, y = ctx.xs[i], ctx.ys[j]
        fn = p_phys === nothing ? (qv -> f_local(qv, x, y)) :
            ((qv, pv) -> f_local(qv, pv, x, y))
        _odil_local_val_and_jac!(vals, J_q, J_p, fn, q, p_phys)
        for e in 1:ctx.n_eq
            lrow += 1
            r[ctx.static_rows + lrow] = w_eff * vals[e]
            for s in 1:5
                v = w_eff * J_q[e, s]
                iszero(v) && continue
                push!(PI, lrow); push!(PJ, cols[s]); push!(PV, v)
            end
            for k in 1:ctx.n_params
                v = w_eff * ctx.p_scales[k] * J_p[e, k]
                iszero(v) && continue
                push!(PI, lrow); push!(PJ, ctx.offset_p + k); push!(PV, v)
            end
        end
    end
    J_pde = sparse(PI, PJ, PV, n_pde_rows, ctx.n_unknowns)
    return r, vcat(ctx.A_lin, J_pde)
end

function _odil_finalize(
        z_final::Vector{T},
        r_final::Vector{T},
        J_final::SparseMatrixCSC{T, Int},
        ctx::_CustomFlux2DCtx{T},
        meta,
        converged::Bool,
        level_iters::Vector{Int},
        store_covariance::Bool,
    ) where {T}
    sc_ = ctx.scales
    psi = sc_.psi_offset .+ sc_.psi_scale .* reshape(z_final[1:ctx.n_psi], ctx.n1, ctx.n2)
    spline_coeffs = _fit_bspline_2d(psi)
    axial_spline = if ctx.toroidal_mode === :grid
        f_scale = ctx.state.geometry === :planar ? sc_.B0 : sc_.F0
        f_phys = f_scale .* reshape(
            z_final[(ctx.offset_f + 1):(ctx.offset_f + ctx.n_f_active)], ctx.n1, ctx.n2
        )
        _fit_bspline_2d(f_phys)
    else
        nothing
    end
    pde_rms = _custom_pde_rms(
        r_final, ctx.row_pde_start, ctx.n_eq * ctx.n_int, ctx.w_pde / ctx.res_scale
    )
    nb = length(ctx.b_pol_inv_sig)
    nd = length(ctx.dir_inv_sig)
    nfl = length(ctx.psi_inv_sig)
    nj = length(ctx.j_inv_sig)
    field_rms = nb == 0 ? nothing :
        norm(T[r_final[k] / ctx.b_pol_inv_sig[k] for k in 1:nb]) / sqrt(T(nb))
    directional_rms = nd == 0 ? nothing :
        norm(T[r_final[nb + k] / ctx.dir_inv_sig[k] for k in 1:nd]) / sqrt(T(nd))
    flux_rms = nfl == 0 ? nothing :
        norm(T[r_final[nb + nd + k] / ctx.psi_inv_sig[k] for k in 1:nfl]) / sqrt(T(nfl))
    current_rms = nj == 0 ? nothing :
        norm(T[r_final[nb + nd + nfl + k] / ctx.j_inv_sig[k] for k in 1:nj]) /
        sqrt(T(nj))
    n_obs = nb + nd + nfl + nj
    weighted_rms = n_obs == 0 ? nothing : norm(@view r_final[1:n_obs]) / sqrt(T(n_obs))
    params_out = _custom_physical_params(z_final, ctx.offset_p, ctx.p_scales)
    covariance = store_covariance ? _build_odil_cov_2d(J_final, ctx) : nothing
    diagnostics = (;
        converged,
        iterations = sum(level_iters),
        level_iterations = level_iters,
        pde_residual_rms = pde_rms,
        field_rms,
        directional_rms,
        flux_rms,
        current_rms,
        weighted_rms,
        flux_range = extrema(psi),
        grid_size = ctx.state.grid_size,
        geometry = ctx.state.geometry,
        physics = :custom,
        params = params_out,
        covariance,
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
        T[],
        T[],
        axial_spline,
        false,
        ctx.toroidal_mode,
        diagnostics,
    )
end

# ---------------------------------------------------------------------------
# ScalarPotentialGrid3D + CustomPDEModel
# ---------------------------------------------------------------------------

struct _CustomScalarPot3DCtx{T, Rx, Ry, Rz, F}
    state::ScalarPotentialGrid3D{T}
    xs::Rx
    ys::Ry
    zs::Rz
    n1::Int
    n2::Int
    n3::Int
    n_nodes::Int
    offset_p::Int
    n_params::Int
    n_unknowns::Int
    n_int::Int
    n_eq::Int
    scales::_ScalarPot3DScales{T}
    residual::F
    res_scale::T
    p_scales::Vector{T}
    w_pde::T
    A_lin::SparseMatrixCSC{T, Int}
    lin_rhs::Vector{T}
    static_rows::Int
    n_res::Int
    row_pde_start::Int
    n_field_obs::Int
    n_dir_obs::Int
    field_inv_sig::Vector{T}
    dir_inv_sig::Vector{T}
end

_odil_use_matrix_free(ctx::_CustomScalarPot3DCtx) = ctx.n_unknowns > 3000
_odil_is_linear(::_CustomScalarPot3DCtx) = false

@inline function _scalar3d_jet(
        q, phi_offset, phi_scale,
        inv_2hx, inv_2hy, inv_2hz, inv_hx2, inv_hy2, inv_hz2,
        x, y, z,
    )
    u, xm, xp, ym, yp, zm, zp = q[1], q[2], q[3], q[4], q[5], q[6], q[7]
    phi = phi_offset + phi_scale * u
    dx = phi_scale * (xp - xm) * inv_2hx
    dy = phi_scale * (yp - ym) * inv_2hy
    dz = phi_scale * (zp - zm) * inv_2hz
    dxx = phi_scale * (xm - 2u + xp) * inv_hx2
    dyy = phi_scale * (ym - 2u + yp) * inv_hy2
    dzz = phi_scale * (zm - 2u + zp) * inv_hz2
    laplacian = dxx + dyy + dzz
    B = SVector(-dx, -dy, -dz)
    return (; phi, dx, dy, dz, dxx, dyy, dzz, laplacian, B, x, y, z)
end

function _odil_prepare(
        state0::ScalarPotentialGrid3D{T},
        model::CustomPDEModel,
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
    pmin, pmax = extrema(phi_init)
    span = (pmax - pmin) / T(2)
    phi_offset = init_off !== nothing ? T(init_off) : (pmin + pmax) / T(2)
    phi_scale = if init_sc !== nothing
        T(init_sc)
    elseif span <= phi_char * T(1.0e-8)
        phi_char
    else
        max(span, phi_char * T(1.0e-8)) * T(1.1)
    end
    ic, jc, kc = cld(n1, 2), cld(n2, 2), cld(n3, 2)
    gauge_val = (phi_init[ic, jc, kc] - phi_offset) / phi_scale

    scales = _ScalarPot3DScales{T}(
        L0, B0, phi_offset, phi_scale, scale_ratio, gauge_val, f_unc, d_unc
    )
    p_scales = _custom_param_scales(
        model.params === nothing ? nothing : Vector{T}(model.params), T
    )
    n_nodes = n1 * n2 * n3
    n_p = length(p_scales)
    z0 = zeros(T, n_nodes + n_p)
    z0[1:n_nodes] .= vec((phi_init .- phi_offset) ./ phi_scale)
    inv_hx = inv(step(xs))
    inv_hy = inv(step(ys))
    inv_hz = inv(step(zs))
    inv_2hx = T(0.5) * inv_hx
    inv_2hy = T(0.5) * inv_hy
    inv_2hz = T(0.5) * inv_hz
    inv_hx2 = inv_hx^2
    inv_hy2 = inv_hy^2
    inv_hz2 = inv_hz^2
    q0 = SVector{7, T}(
        z0[_odil_grid_idx_3d(ic, jc, kc, n1, n2)],
        z0[_odil_grid_idx_3d(ic - 1, jc, kc, n1, n2)],
        z0[_odil_grid_idx_3d(ic + 1, jc, kc, n1, n2)],
        z0[_odil_grid_idx_3d(ic, jc - 1, kc, n1, n2)],
        z0[_odil_grid_idx_3d(ic, jc + 1, kc, n1, n2)],
        z0[_odil_grid_idx_3d(ic, jc, kc - 1, n1, n2)],
        z0[_odil_grid_idx_3d(ic, jc, kc + 1, n1, n2)],
    )
    x0, y0, z_mid = xs[ic], ys[jc], zs[kc]
    make_jet = q -> _scalar3d_jet(
        q, phi_offset, phi_scale,
        inv_2hx, inv_2hy, inv_2hz, inv_hx2, inv_hy2, inv_hz2,
        x0, y0, z_mid,
    )
    n_eq, val0 = _probe_custom_pde(model, q0, make_jet)
    pin_phi = _is_shift_invariant(
        model, q0, SVector{7, T}(fill(T(1.0e-2), 7)), make_jet, val0
    )
    if n_p > 0
        @inbounds for k in 1:n_p
            z0[n_nodes + k] = T(model.params[k]) / p_scales[k]
        end
    end
    meta = (; data, n_eq, p_scales, pin_phi)
    return scales, z0, meta
end

function _odil_build_level_ctx(
        state::ScalarPotentialGrid3D{T},
        model::CustomPDEModel,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        scales::_ScalarPot3DScales{T},
        meta,
    ) where {T}
    dom = state.domain
    n1, n2, n3 = state.grid_size
    xs = range(dom[1], dom[2]; length = n1)
    ys = range(dom[3], dom[4]; length = n2)
    zs = range(dom[5], dom[6]; length = n3)
    n_nodes = n1 * n2 * n3
    offset_p = n_nodes
    p_scales = meta.p_scales
    n_params = length(p_scales)
    n_unknowns = offset_p + n_params
    n_int = (n1 - 2) * (n2 - 2) * (n3 - 2)
    n_eq = meta.n_eq
    n_smooth = _count_smoothness_3d_rows(n1, n2, n3)
    phi_scale = scales.phi_scale
    data = meta.data

    I = Int[]
    J = Int[]
    V = T[]
    rhs = T[]
    row = 0
    field_inv_sig = T[]
    for m in axes(data.f_pos, 1)
        any(k -> isfinite(data.f_val[m, k]), 1:3) || continue
        g_st = _grad_stencil_3d(
            xs, ys, zs, data.f_pos[m, 1], data.f_pos[m, 2], data.f_pos[m, 3]
        )
        for k in 1:3
            vk = data.f_val[m, k]
            isfinite(vk) || continue
            row += 1
            inv_s = inv(scales.f_unc[m, k])
            push!(field_inv_sig, inv_s)
            fac = -inv_s * phi_scale
            for (idx, w) in g_st[k]
                val = fac * w
                iszero(val) && continue
                push!(I, row); push!(J, idx); push!(V, val)
            end
            push!(rhs, inv_s * vk)
        end
    end
    n_field_obs = length(field_inv_sig)

    dir_inv_sig = T[]
    for m in eachindex(data.d_val)
        vd = data.d_val[m]
        isfinite(vd) || continue
        g_st = _grad_stencil_3d(
            xs, ys, zs, data.d_pos[m, 1], data.d_pos[m, 2], data.d_pos[m, 3]
        )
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
    w_pde = T(solver.pde_weight) * scales.scale_ratio * sqrt(n_obs_f / T(n_eq * n_int))
    w_smooth = sqrt(T(solver.smoothness)) * scales.scale_ratio *
        sqrt(n_obs_f / T(max(1, n_smooth)))
    w_gauge = T(1.0e-6) * scales.scale_ratio * sqrt(n_obs_f)

    L_char = cbrt((dom[2] - dom[1]) * (dom[4] - dom[3]) * (dom[6] - dom[5]))
    phi_norm = phi_scale / (scales.B0 * scales.L0)
    row = _append_smoothness_3d!(
        I, J, V, rhs, row, xs, ys, zs, 0, w_smooth * phi_norm, L_char
    )
    if meta.pin_phi
        row += 1
        push!(I, row)
        push!(J, _odil_grid_idx_3d(cld(n1, 2), cld(n2, 2), cld(n3, 2), n1, n2))
        push!(V, w_gauge)
        push!(rhs, w_gauge * scales.gauge_val)
    end

    A_lin = sparse(I, J, V, row, n_unknowns)
    static_rows = row
    row_pde_start = static_rows + 1
    n_res = static_rows + n_eq * n_int
    return _CustomScalarPot3DCtx{T, typeof(xs), typeof(ys), typeof(zs), typeof(model.residual)}(
        state, xs, ys, zs, n1, n2, n3, n_nodes, offset_p, n_params, n_unknowns, n_int, n_eq,
        scales, model.residual, T(model.scale), p_scales, w_pde, A_lin, rhs, static_rows,
        n_res, row_pde_start, n_field_obs, n_dir_obs, field_inv_sig, dir_inv_sig,
    )
end

function _odil_prolongate_z(
        z_prev::Vector{T},
        ctx_prev::_CustomScalarPot3DCtx{T},
        ctx_next::_CustomScalarPot3DCtx{T},
    ) where {T}
    z0 = zeros(T, ctx_next.n_unknowns)
    phi_c = Array{T, 3}(
        reshape(view(z_prev, 1:ctx_prev.n_nodes), ctx_prev.n1, ctx_prev.n2, ctx_prev.n3)
    )
    phi_f = _prolongate_grid_3d(
        phi_c,
        ctx_prev.xs, ctx_prev.ys, ctx_prev.zs,
        ctx_next.xs, ctx_next.ys, ctx_next.zs,
    )
    z0[1:ctx_next.n_nodes] .= vec(phi_f)
    if ctx_next.n_params > 0
        z0[(ctx_next.offset_p + 1):end] .= @view z_prev[(ctx_prev.offset_p + 1):end]
    end
    return z0
end

function _odil_eval_residual!(
        r::Vector{T}, z::Vector{T}, ctx::_CustomScalarPot3DCtx{T}
    ) where {T}
    r_stat = @view r[1:ctx.static_rows]
    mul!(r_stat, ctx.A_lin, z)
    @inbounds for i in 1:ctx.static_rows
        r[i] -= ctx.lin_rhs[i]
    end
    n1, n2, n3 = ctx.n1, ctx.n2, ctx.n3
    inv_hx = inv(step(ctx.xs))
    inv_hy = inv(step(ctx.ys))
    inv_hz = inv(step(ctx.zs))
    inv_2hx = T(0.5) * inv_hx
    inv_2hy = T(0.5) * inv_hy
    inv_2hz = T(0.5) * inv_hz
    inv_hx2 = inv_hx^2
    inv_hy2 = inv_hy^2
    inv_hz2 = inv_hz^2
    sc = ctx.scales
    w_eff = ctx.w_pde / ctx.res_scale
    p_phys = _custom_physical_params(z, ctx.offset_p, ctx.p_scales)
    vals = Vector{T}(undef, ctx.n_eq)
    row = ctx.row_pde_start - 1
    @inbounds for k in 2:(n3 - 1), j in 2:(n2 - 1), i in 2:(n1 - 1)
        q = SVector{7, T}(
            z[_odil_grid_idx_3d(i, j, k, n1, n2)],
            z[_odil_grid_idx_3d(i - 1, j, k, n1, n2)],
            z[_odil_grid_idx_3d(i + 1, j, k, n1, n2)],
            z[_odil_grid_idx_3d(i, j - 1, k, n1, n2)],
            z[_odil_grid_idx_3d(i, j + 1, k, n1, n2)],
            z[_odil_grid_idx_3d(i, j, k - 1, n1, n2)],
            z[_odil_grid_idx_3d(i, j, k + 1, n1, n2)],
        )
        jet = _scalar3d_jet(
            q, sc.phi_offset, sc.phi_scale,
            inv_2hx, inv_2hy, inv_2hz, inv_hx2, inv_hy2, inv_hz2,
            ctx.xs[i], ctx.ys[j], ctx.zs[k],
        )
        _eval_custom_val!(vals, ctx.residual, jet, p_phys)
        for e in 1:ctx.n_eq
            row += 1
            r[row] = w_eff * vals[e]
        end
    end
    return r
end

function _odil_eval_residual_and_jacobian!(
        r::Vector{T}, z::Vector{T}, ctx::_CustomScalarPot3DCtx{T}
    ) where {T}
    r_stat = @view r[1:ctx.static_rows]
    mul!(r_stat, ctx.A_lin, z)
    @inbounds for i in 1:ctx.static_rows
        r[i] -= ctx.lin_rhs[i]
    end
    n1, n2, n3 = ctx.n1, ctx.n2, ctx.n3
    inv_hx = inv(step(ctx.xs))
    inv_hy = inv(step(ctx.ys))
    inv_hz = inv(step(ctx.zs))
    inv_2hx = T(0.5) * inv_hx
    inv_2hy = T(0.5) * inv_hy
    inv_2hz = T(0.5) * inv_hz
    inv_hx2 = inv_hx^2
    inv_hy2 = inv_hy^2
    inv_hz2 = inv_hz^2
    sc = ctx.scales
    w_eff = ctx.w_pde / ctx.res_scale
    p_phys = _custom_physical_params(z, ctx.offset_p, ctx.p_scales)
    vals = Vector{T}(undef, ctx.n_eq)
    J_q = Matrix{T}(undef, ctx.n_eq, 7)
    J_p = Matrix{T}(undef, ctx.n_eq, ctx.n_params)
    n_pde_rows = ctx.n_eq * ctx.n_int
    PI = Int[]
    PJ = Int[]
    PV = T[]
    sizehint!(PI, n_pde_rows * (7 + ctx.n_params))
    sizehint!(PJ, n_pde_rows * (7 + ctx.n_params))
    sizehint!(PV, n_pde_rows * (7 + ctx.n_params))

    f_local = if p_phys === nothing
        (qv, x, y, zv) -> ctx.residual(
            _scalar3d_jet(
                qv, sc.phi_offset, sc.phi_scale,
                inv_2hx, inv_2hy, inv_2hz, inv_hx2, inv_hy2, inv_hz2,
                x, y, zv,
            )
        )
    else
        (qv, pv, x, y, zv) -> ctx.residual(
            _scalar3d_jet(
                qv, sc.phi_offset, sc.phi_scale,
                inv_2hx, inv_2hy, inv_2hz, inv_hx2, inv_hy2, inv_hz2,
                x, y, zv,
            ),
            pv,
        )
    end

    lrow = 0
    @inbounds for k in 2:(n3 - 1), j in 2:(n2 - 1), i in 2:(n1 - 1)
        cols = (
            _odil_grid_idx_3d(i, j, k, n1, n2),
            _odil_grid_idx_3d(i - 1, j, k, n1, n2),
            _odil_grid_idx_3d(i + 1, j, k, n1, n2),
            _odil_grid_idx_3d(i, j - 1, k, n1, n2),
            _odil_grid_idx_3d(i, j + 1, k, n1, n2),
            _odil_grid_idx_3d(i, j, k - 1, n1, n2),
            _odil_grid_idx_3d(i, j, k + 1, n1, n2),
        )
        q = SVector{7, T}(
            z[cols[1]], z[cols[2]], z[cols[3]], z[cols[4]],
            z[cols[5]], z[cols[6]], z[cols[7]],
        )
        x, y, zv = ctx.xs[i], ctx.ys[j], ctx.zs[k]
        fn = p_phys === nothing ? (qv -> f_local(qv, x, y, zv)) :
            ((qv, pv) -> f_local(qv, pv, x, y, zv))
        _odil_local_val_and_jac!(vals, J_q, J_p, fn, q, p_phys)
        for e in 1:ctx.n_eq
            lrow += 1
            r[ctx.static_rows + lrow] = w_eff * vals[e]
            for s in 1:7
                v = w_eff * J_q[e, s]
                iszero(v) && continue
                push!(PI, lrow); push!(PJ, cols[s]); push!(PV, v)
            end
            for kp in 1:ctx.n_params
                v = w_eff * ctx.p_scales[kp] * J_p[e, kp]
                iszero(v) && continue
                push!(PI, lrow); push!(PJ, ctx.offset_p + kp); push!(PV, v)
            end
        end
    end
    J_pde = sparse(PI, PJ, PV, n_pde_rows, ctx.n_unknowns)
    return r, vcat(ctx.A_lin, J_pde)
end

function _odil_finalize(
        z_final::Vector{T},
        r_final::Vector{T},
        J_final::SparseMatrixCSC{T, Int},
        ctx::_CustomScalarPot3DCtx{T},
        meta,
        converged::Bool,
        level_iters::Vector{Int},
        store_covariance::Bool,
    ) where {T}
    sc = ctx.scales
    phi = sc.phi_offset .+ sc.phi_scale .* reshape(
        view(z_final, 1:ctx.n_nodes), ctx.n1, ctx.n2, ctx.n3
    )
    phi_arr = Array{T, 3}(phi)
    coeffs = _fit_bspline_3d(phi_arr)
    pde_rms = _custom_pde_rms(
        r_final, ctx.row_pde_start, ctx.n_eq * ctx.n_int, ctx.w_pde / ctx.res_scale
    )
    nf = ctx.n_field_obs
    nd = ctx.n_dir_obs
    field_rms = nf == 0 ? nothing :
        norm(T[r_final[k] / ctx.field_inv_sig[k] for k in 1:nf]) / sqrt(T(nf))
    directional_rms = nd == 0 ? nothing :
        norm(T[r_final[nf + k] / ctx.dir_inv_sig[k] for k in 1:nd]) / sqrt(T(nd))
    n_obs = nf + nd
    weighted_rms = n_obs == 0 ? nothing : norm(@view r_final[1:n_obs]) / sqrt(T(n_obs))
    params_out = _custom_physical_params(z_final, ctx.offset_p, ctx.p_scales)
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
        potential_range = extrema(phi_arr),
        grid_size = ctx.state.grid_size,
        physics = :custom,
        params = params_out,
        covariance,
    )
    return ScalarPotentialField3D(ctx.xs, ctx.ys, ctx.zs, phi_arr, coeffs, diagnostics)
end

# ---------------------------------------------------------------------------
# VectorPotentialGrid3D + CustomPDEModel
# ---------------------------------------------------------------------------

struct _CustomVectorPot3DCtx{T, Rx, Ry, Rz, F}
    state::VectorPotentialGrid3D{T}
    xs::Rx
    ys::Ry
    zs::Rz
    n1::Int
    n2::Int
    n3::Int
    n_nodes::Int
    n_A::Int
    offset_p::Int
    n_params::Int
    n_unknowns::Int
    n_int::Int
    n_eq::Int
    scales::_VectorPot3DScales{T}
    residual::F
    res_scale::T
    p_scales::Vector{T}
    w_pde::T
    w_gauge::T
    A_lin::SparseMatrixCSC{T, Int}
    lin_rhs::Vector{T}
    A_int_op::SparseMatrixCSC{T, Int}
    B_op::SparseMatrixCSC{T, Int}
    C_op::SparseMatrixCSC{T, Int}
    static_rows::Int
    n_res::Int
    row_gauge_start::Int
    row_pde_start::Int
    n_field_obs::Int
    n_dir_obs::Int
    n_current_obs::Int
    field_inv_sig::Vector{T}
    dir_inv_sig::Vector{T}
    current_inv_sig::Vector{T}
end

_odil_use_matrix_free(ctx::_CustomVectorPot3DCtx) = ctx.n_unknowns > 6000
_odil_is_linear(::_CustomVectorPot3DCtx) = false

@inline function _vector3d_jet(q, x, y, z, inv_mu0)
    A = SVector(q[1], q[2], q[3])
    B = SVector(q[4], q[5], q[6])
    curlB = SVector(q[7], q[8], q[9])
    J = curlB * inv_mu0
    return (; A, B, curlB, J, x, y, z)
end

function _build_interior_A_op(n1::Int, n2::Int, n3::Int, ::Type{T}) where {T}
    n_nodes = n1 * n2 * n3
    n_int = (n1 - 2) * (n2 - 2) * (n3 - 2)
    AI = Vector{Int}(undef, 3 * n_int)
    AJ = Vector{Int}(undef, 3 * n_int)
    AV = fill(one(T), 3 * n_int)
    m = 0
    @inbounds for k in 2:(n3 - 1), j in 2:(n2 - 1), i in 2:(n1 - 1)
        m += 1
        idx = _odil_grid_idx_3d(i, j, k, n1, n2)
        base = 3 * (m - 1)
        AI[base + 1] = base + 1; AJ[base + 1] = idx
        AI[base + 2] = base + 2; AJ[base + 2] = n_nodes + idx
        AI[base + 3] = base + 3; AJ[base + 3] = 2 * n_nodes + idx
    end
    return sparse(AI, AJ, AV, 3 * n_int, 3 * n_nodes)
end

function _odil_prepare(
        state0::VectorPotentialGrid3D{T},
        model::CustomPDEModel,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        initial_state,
    ) where {T}
    dom = state0.domain
    data = _collect_3d_obs(observations, dom; allow_current = true)
    L0, B0, scale_ratio, f_unc, d_unc, j_unc = _compute_3d_scales(data, dom)
    A_char = max(B0 * L0, eps(T))

    init_A = initial_state isa NamedTuple ?
        get(initial_state, :vector_potential, nothing) : initial_state
    init_sc = initial_state isa NamedTuple ?
        get(initial_state, :scale, nothing) : nothing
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
    z_A0 = zeros(T, n_A)
    if init_A isa AbstractArray{<:Real, 4}
        size(init_A, 1) == 3 || throw(
            ArgumentError("initial_state vector_potential must have size (3, nx, ny, nz)")
        )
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
    else
        tmp_scales = _VectorPot3DScales{T}(
            L0, B0, A_scale, scale_ratio, (zero(T), zero(T), zero(T)), f_unc, d_unc, j_unc
        )
        z_ws, _ = _vec3d_warm_start(state0, :none, solver, tmp_scales, data)
        z_A0 .= z_ws
    end
    all(isfinite, z_A0) ||
        throw(ArgumentError("initial_state vector_potential must be finite"))

    ic, jc, kc = cld(n1, 2), cld(n2, 2), cld(n3, 2)
    cidx = _odil_grid_idx_3d(ic, jc, kc, n1, n2)
    gauge_val = (z_A0[cidx], z_A0[n_nodes + cidx], z_A0[2 * n_nodes + cidx])
    scales = _VectorPot3DScales{T}(
        L0, B0, A_scale, scale_ratio, gauge_val, f_unc, d_unc, j_unc
    )
    p_scales = _custom_param_scales(
        model.params === nothing ? nothing : Vector{T}(model.params), T
    )
    inv_mu0 = inv(T(μ₀))
    B_fac = A_scale / B0
    C_fac = L0 * B_fac
    B_op, C_op = _build_interior_curl_and_curlcurl(xs, ys, zs, B_fac, C_fac)
    A_int_op = _build_interior_A_op(n1, n2, n3, T)
    a_phys = A_scale .* (A_int_op * z_A0)
    b_phys = B0 .* (B_op * z_A0)
    c_phys = (B0 / L0) .* (C_op * z_A0)
    m_mid = ((kc - 2) * (n2 - 2) + (jc - 2)) * (n1 - 2) + (ic - 1)
    b0 = 3 * (m_mid - 1)
    q0 = SVector{9, T}(
        a_phys[b0 + 1], a_phys[b0 + 2], a_phys[b0 + 3],
        b_phys[b0 + 1], b_phys[b0 + 2], b_phys[b0 + 3],
        c_phys[b0 + 1], c_phys[b0 + 2], c_phys[b0 + 3],
    )
    x0, y0, z_mid = xs[ic], ys[jc], zs[kc]
    make_jet = q -> _vector3d_jet(q, x0, y0, z_mid, inv_mu0)
    n_eq, val0 = _probe_custom_pde(model, q0, make_jet)
    dq_A = T(1.0e-2) * max(A_scale, one(T))
    pin_mask = ntuple(3) do c
        dq = SVector{9, T}(ntuple(i -> i == c ? dq_A : zero(T), 9))
        _is_shift_invariant(model, q0, dq, make_jet, val0)
    end
    if init_sc === nothing && !all(pin_mask) && B0 <= T(1.0e-12)
        new_A_scale = max(A_scale, norm(val0), T(model.scale))
        if new_A_scale > A_scale
            old_B0 = B0
            z_A0 .*= A_scale / new_A_scale
            A_scale = new_A_scale
            B0 = max(B0, new_A_scale / L0)
            ref_sigma_B = old_B0 / scale_ratio
            if all(isnothing, data.f_unc_list) && all(isnothing, data.d_unc_list)
                f_unc = fill(B0, size(f_unc))
                d_unc = fill(B0, size(d_unc))
                scale_ratio = one(T)
            else
                scale_ratio = B0 / ref_sigma_B
            end
            gauge_val = (z_A0[cidx], z_A0[n_nodes + cidx], z_A0[2 * n_nodes + cidx])
            scales = _VectorPot3DScales{T}(
                L0, B0, A_scale, scale_ratio, gauge_val, f_unc, d_unc, j_unc
            )
        end
    end

    n_p = length(p_scales)
    z0 = zeros(T, n_A + n_p)
    z0[1:n_A] .= z_A0
    if n_p > 0
        @inbounds for k in 1:n_p
            z0[n_A + k] = T(model.params[k]) / p_scales[k]
        end
    end
    meta = (; data, n_eq, p_scales, pin_mask)
    return scales, z0, meta
end

function _odil_build_level_ctx(
        state::VectorPotentialGrid3D{T},
        model::CustomPDEModel,
        observations::Tuple{Vararg{AbstractObservation}},
        solver::ODILSolver,
        scales::_VectorPot3DScales{T},
        meta,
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
    offset_p = n_A
    p_scales = meta.p_scales
    n_params = length(p_scales)
    n_unknowns = offset_p + n_params
    n_int = (n1 - 2) * (n2 - 2) * (n3 - 2)
    n_eq = meta.n_eq
    n_smooth = _count_smoothness_3d_rows(n1, n2, n3)
    A_scale = scales.A_scale
    data = meta.data

    I = Int[]
    J = Int[]
    V = T[]
    rhs = T[]
    row = 0
    field_inv_sig = T[]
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
            if k == 1
                for (idx, w) in dy
                    val = fac * w
                    iszero(val) || (push!(I, row); push!(J, off_z + idx); push!(V, val))
                end
                for (idx, w) in dz
                    val = -fac * w
                    iszero(val) || (push!(I, row); push!(J, off_y + idx); push!(V, val))
                end
            elseif k == 2
                for (idx, w) in dz
                    val = fac * w
                    iszero(val) || (push!(I, row); push!(J, idx); push!(V, val))
                end
                for (idx, w) in dx
                    val = -fac * w
                    iszero(val) || (push!(I, row); push!(J, off_z + idx); push!(V, val))
                end
            else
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

    dir_inv_sig = T[]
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

    current_inv_sig = T[]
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
    w_pde = T(solver.pde_weight) * scales.scale_ratio * sqrt(n_obs_f / T(n_eq * n_int))
    w_gauge = T(solver.pde_weight) * scales.scale_ratio * sqrt(n_obs_f / T(n_int))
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
    cidx = _odil_grid_idx_3d(cld(n1, 2), cld(n2, 2), cld(n3, 2), n1, n2)
    for c in 1:3
        meta.pin_mask[c] || continue
        row += 1
        push!(I, row); push!(J, (c - 1) * n_nodes + cidx); push!(V, w_pin)
        push!(rhs, w_pin * scales.gauge_val[c])
    end
    row_gauge_start = row + 1
    gx = w_gauge * T(0.5) * inv(step(xs)) * B_fac
    gy = w_gauge * T(0.5) * inv(step(ys)) * B_fac
    gz = w_gauge * T(0.5) * inv(step(zs)) * B_fac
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

    C_fac = scales.L0 * B_fac
    B_op, C_op = _build_interior_curl_and_curlcurl(xs, ys, zs, B_fac, C_fac)
    A_int_op = _build_interior_A_op(n1, n2, n3, T)
    A_lin = sparse(I, J, V, row, n_unknowns)
    static_rows = row
    row_pde_start = static_rows + 1
    n_res = static_rows + n_eq * n_int
    return _CustomVectorPot3DCtx{T, typeof(xs), typeof(ys), typeof(zs), typeof(model.residual)}(
        state, xs, ys, zs, n1, n2, n3, n_nodes, n_A, offset_p, n_params, n_unknowns,
        n_int, n_eq, scales, model.residual, T(model.scale), p_scales, w_pde, w_gauge,
        A_lin, rhs, A_int_op, B_op, C_op, static_rows, n_res, row_gauge_start,
        row_pde_start, n_field_obs, n_dir_obs, n_current_obs,
        field_inv_sig, dir_inv_sig, current_inv_sig,
    )
end

function _odil_prolongate_z(
        z_prev::Vector{T},
        ctx_prev::_CustomVectorPot3DCtx{T},
        ctx_next::_CustomVectorPot3DCtx{T},
    ) where {T}
    z0 = zeros(T, ctx_next.n_unknowns)
    for c in 0:2
        src = @view z_prev[(c * ctx_prev.n_nodes + 1):((c + 1) * ctx_prev.n_nodes)]
        ac = Array{T, 3}(reshape(src, ctx_prev.n1, ctx_prev.n2, ctx_prev.n3))
        af = _prolongate_grid_3d(
            ac,
            ctx_prev.xs, ctx_prev.ys, ctx_prev.zs,
            ctx_next.xs, ctx_next.ys, ctx_next.zs,
        )
        z0[(c * ctx_next.n_nodes + 1):((c + 1) * ctx_next.n_nodes)] .= vec(af)
    end
    if ctx_next.n_params > 0
        z0[(ctx_next.offset_p + 1):end] .= @view z_prev[(ctx_prev.offset_p + 1):end]
    end
    return z0
end

function _odil_eval_residual!(
        r::Vector{T}, z::Vector{T}, ctx::_CustomVectorPot3DCtx{T}
    ) where {T}
    r_stat = @view r[1:ctx.static_rows]
    mul!(r_stat, ctx.A_lin, z)
    @inbounds for i in 1:ctx.static_rows
        r[i] -= ctx.lin_rhs[i]
    end
    z_A = @view z[1:ctx.n_A]
    sc = ctx.scales
    a_phys = sc.A_scale .* (ctx.A_int_op * z_A)
    b_phys = sc.B0 .* (ctx.B_op * z_A)
    c_phys = (sc.B0 / sc.L0) .* (ctx.C_op * z_A)
    inv_mu0 = inv(T(μ₀))
    w_eff = ctx.w_pde / ctx.res_scale
    p_phys = _custom_physical_params(z, ctx.offset_p, ctx.p_scales)
    vals = Vector{T}(undef, ctx.n_eq)
    n1, n2, n3 = ctx.n1, ctx.n2, ctx.n3
    m = 0
    row = ctx.row_pde_start - 1
    @inbounds for k in 2:(n3 - 1), j in 2:(n2 - 1), i in 2:(n1 - 1)
        m += 1
        b0 = 3 * (m - 1)
        q = SVector{9, T}(
            a_phys[b0 + 1], a_phys[b0 + 2], a_phys[b0 + 3],
            b_phys[b0 + 1], b_phys[b0 + 2], b_phys[b0 + 3],
            c_phys[b0 + 1], c_phys[b0 + 2], c_phys[b0 + 3],
        )
        jet = _vector3d_jet(q, ctx.xs[i], ctx.ys[j], ctx.zs[k], inv_mu0)
        _eval_custom_val!(vals, ctx.residual, jet, p_phys)
        for e in 1:ctx.n_eq
            row += 1
            r[row] = w_eff * vals[e]
        end
    end
    return r
end

function _odil_eval_residual_and_jacobian!(
        r::Vector{T}, z::Vector{T}, ctx::_CustomVectorPot3DCtx{T}
    ) where {T}
    r_stat = @view r[1:ctx.static_rows]
    mul!(r_stat, ctx.A_lin, z)
    @inbounds for i in 1:ctx.static_rows
        r[i] -= ctx.lin_rhs[i]
    end
    z_A = @view z[1:ctx.n_A]
    sc = ctx.scales
    a_phys = sc.A_scale .* (ctx.A_int_op * z_A)
    b_phys = sc.B0 .* (ctx.B_op * z_A)
    c_phys = (sc.B0 / sc.L0) .* (ctx.C_op * z_A)
    inv_mu0 = inv(T(μ₀))
    w_eff = ctx.w_pde / ctx.res_scale
    p_phys = _custom_physical_params(z, ctx.offset_p, ctx.p_scales)
    vals = Vector{T}(undef, ctx.n_eq)
    J_q = Matrix{T}(undef, ctx.n_eq, 9)
    J_p = Matrix{T}(undef, ctx.n_eq, ctx.n_params)

    n_pde_rows = ctx.n_eq * ctx.n_int
    n3 = 3 * ctx.n_int
    IA = Int[]; JA = Int[]; VA = T[]
    IB = Int[]; JB = Int[]; VB = T[]
    IC = Int[]; JC = Int[]; VC = T[]
    IP = Int[]; JP = Int[]; VP = T[]

    f_local = if p_phys === nothing
        (qv, x, y, zv) -> ctx.residual(_vector3d_jet(qv, x, y, zv, inv_mu0))
    else
        (qv, pv, x, y, zv) -> ctx.residual(_vector3d_jet(qv, x, y, zv, inv_mu0), pv)
    end

    m = 0
    lrow = 0
    n1, n2, n3g = ctx.n1, ctx.n2, ctx.n3
    @inbounds for k in 2:(n3g - 1), j in 2:(n2 - 1), i in 2:(n1 - 1)
        m += 1
        b0 = 3 * (m - 1)
        q = SVector{9, T}(
            a_phys[b0 + 1], a_phys[b0 + 2], a_phys[b0 + 3],
            b_phys[b0 + 1], b_phys[b0 + 2], b_phys[b0 + 3],
            c_phys[b0 + 1], c_phys[b0 + 2], c_phys[b0 + 3],
        )
        x, y, zv = ctx.xs[i], ctx.ys[j], ctx.zs[k]
        fn = p_phys === nothing ? (qv -> f_local(qv, x, y, zv)) :
            ((qv, pv) -> f_local(qv, pv, x, y, zv))
        _odil_local_val_and_jac!(vals, J_q, J_p, fn, q, p_phys)
        for e in 1:ctx.n_eq
            lrow += 1
            r[ctx.static_rows + lrow] = w_eff * vals[e]
            for c in 1:3
                va = J_q[e, c]
                iszero(va) || (push!(IA, lrow); push!(JA, b0 + c); push!(VA, va))
                vb = J_q[e, 3 + c]
                iszero(vb) || (push!(IB, lrow); push!(JB, b0 + c); push!(VB, vb))
                vc = J_q[e, 6 + c]
                iszero(vc) || (push!(IC, lrow); push!(JC, b0 + c); push!(VC, vc))
            end
            for kp in 1:ctx.n_params
                vp = w_eff * ctx.p_scales[kp] * J_p[e, kp]
                iszero(vp) && continue
                push!(IP, lrow); push!(JP, kp); push!(VP, vp)
            end
        end
    end

    J_A = (w_eff * sc.B0) .* (sparse(IB, JB, VB, n_pde_rows, n3) * ctx.B_op) +
        (w_eff * (sc.B0 / sc.L0)) .* (sparse(IC, JC, VC, n_pde_rows, n3) * ctx.C_op)
    if !isempty(IA)
        J_A = J_A + (w_eff * sc.A_scale) .* (sparse(IA, JA, VA, n_pde_rows, n3) * ctx.A_int_op)
    end
    J_pde = ctx.n_params == 0 ? J_A :
        hcat(J_A, sparse(IP, JP, VP, n_pde_rows, ctx.n_params))
    return r, vcat(ctx.A_lin, J_pde)
end

function _odil_finalize(
        z_final::Vector{T},
        r_final::Vector{T},
        J_final::SparseMatrixCSC{T, Int},
        ctx::_CustomVectorPot3DCtx{T},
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
    pde_rms = _custom_pde_rms(
        r_final, ctx.row_pde_start, ctx.n_eq * ctx.n_int, ctx.w_pde / ctx.res_scale
    )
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
    params_out = _custom_physical_params(z_final, ctx.offset_p, ctx.p_scales)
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
        grid_size = ctx.state.grid_size,
        physics = :custom,
        params = params_out,
        covariance,
    )
    return VectorPotentialField3D(ctx.xs, ctx.ys, ctx.zs, A, coeffs, diagnostics)
end
