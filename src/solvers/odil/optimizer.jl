# Internal backend hooks implemented per (AbstractODILState, AbstractPhysicsModel) pair.
function _odil_level_states end
function _odil_prepare end
function _odil_build_level_ctx end
function _odil_prolongate_z end
function _odil_eval_residual! end
function _odil_eval_residual_and_jacobian! end
function _odil_finalize end
_odil_use_matrix_free(ctx) = false
_odil_is_linear(ctx) = false

struct _PCGBuffers{T}
    x::Vector{T}
    r::Vector{T}
    z::Vector{T}
    p::Vector{T}
    Ap::Vector{T}
    Jp::Vector{T}
end

function _PCGBuffers{T}(n_res::Int, n_unknowns::Int) where {T}
    return _PCGBuffers{T}(
        zeros(T, n_unknowns),
        zeros(T, n_unknowns),
        zeros(T, n_unknowns),
        zeros(T, n_unknowns),
        zeros(T, n_unknowns),
        zeros(T, n_res),
    )
end

@inline function _col_sq_norm_at!(
        h_diag::Vector{T}, d::Vector{T}, nzval::Vector{T}, J::SparseMatrixCSC{T, Int},
        col::Int
    ) where {T}
    s = zero(T)
    @inbounds for ptr in nzrange(J, col)
        v = nzval[ptr]
        s += v * v
    end
    @inbounds begin
        h_diag[col] = s
        d[col] = max(s, one(T))
    end
    return nothing
end

@noinline function _col_sq_norms_threaded!(
        h_diag::Vector{T}, d::Vector{T}, nzval::Vector{T}, J::SparseMatrixCSC{T, Int},
        n::Int
    ) where {T}
    Threads.@threads for col in 1:n
        _col_sq_norm_at!(h_diag, d, nzval, J, col)
    end
    return nothing
end

function _col_sq_norms!(
        h_diag::Vector{T}, d::Vector{T}, J::SparseMatrixCSC{T, Int}
    ) where {T}
    n = size(J, 2)
    nzval = nonzeros(J)
    if _use_threads(nnz(J), 16_384)
        _col_sq_norms_threaded!(h_diag, d, nzval, J, n)
    else
        for col in 1:n
            _col_sq_norm_at!(h_diag, d, nzval, J, col)
        end
    end
    return nothing
end

function _solve_normal_eq_pcg!(
        bufs::_PCGBuffers{T},
        J::SparseMatrixCSC{T, Int},
        g::Vector{T},
        h_diag::Vector{T},
        d::Vector{T},
        lambda::T;
        rtol::T = T(1.0e-4),
        maxiters::Int = 500,
        J_t::Union{Nothing, SparseMatrixCSC{T, Int}} = nothing,
    ) where {T}
    n = length(g)
    g_norm = norm(g)
    if iszero(g_norm)
        return zeros(T, n), true, true
    end
    x, r, z, p, Ap, Jp = bufs.x, bufs.r, bufs.z, bufs.p, bufs.Ap, bufs.Jp
    fill!(x, zero(T))
    @inbounds for k in 1:n
        rk = -g[k]
        r[k] = rk
        m_inv = inv(h_diag[k] + lambda * d[k])
        isfinite(m_inv) || return zeros(T, n), false, false
        zk = m_inv * rk
        z[k] = zk
        p[k] = zk
    end
    rz = dot(r, z)
    isfinite(rz) && rz > zero(T) || return zeros(T, n), false, false
    tol = rtol * g_norm
    for _ in 1:maxiters
        if J_t !== nothing
            _threaded_mul_adj!(Jp, J_t, p; min_nnz = 16_384)
            _threaded_mul_adj!(Ap, J, Jp; min_nnz = 16_384)
        else
            mul!(Jp, J, p)
            mul!(Ap, J', Jp)
        end
        @inbounds for k in 1:n
            Ap[k] += lambda * d[k] * p[k]
        end
        pAp = dot(p, Ap)
        if !isfinite(pAp) || pAp <= zero(T)
            return zeros(T, n), false, false
        end
        alpha = rz / pAp
        @inbounds for k in 1:n
            x[k] += alpha * p[k]
            r[k] -= alpha * Ap[k]
        end
        if norm(r) <= tol
            all(isfinite, x) && return copy(x), true, true
            return zeros(T, n), false, false
        end
        @inbounds for k in 1:n
            z[k] = inv(h_diag[k] + lambda * d[k]) * r[k]
        end
        rz_new = dot(r, z)
        if !isfinite(rz_new) || rz_new <= zero(T)
            return zeros(T, n), false, false
        end
        beta = rz_new / rz
        @inbounds for k in 1:n
            p[k] = z[k] + beta * p[k]
        end
        rz = rz_new
    end
    if all(isfinite, x) && norm(r) < g_norm
        return copy(x), true, false
    end
    return zeros(T, n), false, false
end

function _solve_normal_eq(
        H::SparseMatrixCSC{T, Int},
        g::Vector{T},
        d::Vector{T},
        lambda::T,
        linsolve = nothing,
    ) where {T}
    n = length(g)
    H_reg = H + sparse(1:n, 1:n, lambda .* d, n, n)
    if linsolve === nothing
        try
            F = cholesky(Symmetric(H_reg))
            step = -(F \ g)
            all(isfinite, step) && return step, true
        catch err
            err isa PosDefException || rethrow()
        end
        return zeros(T, n), false
    end
    prob = LinearProblem(H_reg, -g)
    sol = LinearSolve.solve(
        prob,
        linsolve;
        verbose = LinearVerbosity(LinearSolve.SciMLLogging.Minimal()),
    )
    if LinearSolve.SciMLBase.successful_retcode(sol) && all(isfinite, sol.u)
        return Vector{T}(sol.u), true
    end
    return zeros(T, n), false
end

function _solve_odil_lm(
        z0::Vector{T},
        ctx;
        maxiters::Int,
        abstol::T,
        reltol::T,
        linsolve = nothing,
    ) where {T}
    z = copy(z0)
    r = Vector{T}(undef, ctx.n_res)
    r_trial = Vector{T}(undef, ctx.n_res)
    r, J = _odil_eval_residual_and_jacobian!(r, z, ctx)
    cost = T(0.5) * dot(r, r)
    g = J' * r
    use_mf = linsolve === nothing && _odil_use_matrix_free(ctx)
    J_t = use_mf && _use_threads(nnz(J), 16_384) ? SparseMatrixCSC(J') : nothing
    H = use_mf ? nothing : J' * J
    d = Vector{T}(undef, ctx.n_unknowns)
    h_diag = use_mf ? Vector{T}(undef, ctx.n_unknowns) : T[]
    bufs = use_mf ? _PCGBuffers{T}(ctx.n_res, ctx.n_unknowns) : nothing
    cg_maxiters = min(2000, max(500, ctx.n_unknowns ÷ 2))
    if use_mf
        _col_sq_norms!(h_diag, d, J)
    else
        @inbounds for k in 1:ctx.n_unknowns
            d[k] = max(H[k, k], one(T))
        end
    end
    is_lin = _odil_is_linear(ctx)
    g_scale = max(one(T), norm(g, Inf))
    lin_iters = 0
    if is_lin
        if use_mf
            lin_maxiters = min(6000, max(2000, ctx.n_unknowns))
            lin_rtol = max(T(1.0e-6), min(abstol, reltol) * T(100))
            dz, ok, tol_met = _solve_normal_eq_pcg!(
                bufs, J, g, h_diag, d, T(1.0e-10);
                rtol = lin_rtol, maxiters = lin_maxiters, J_t = J_t
            )
            if ok
                z_trial = z .+ dz
                _odil_eval_residual!(r_trial, z_trial, ctx)
                cost_trial = T(0.5) * dot(r_trial, r_trial)
                if isfinite(cost_trial) && cost_trial <= cost
                    z = z_trial
                    r .= r_trial
                    cost = cost_trial
                    g = J' * r
                    lin_iters = 1
                    if tol_met && norm(g, Inf) <= max(abstol, reltol) * g_scale
                        return z, r, J, true, 1
                    end
                end
            end
        else
            for lam in (T(1.0e-12), T(1.0e-10), T(1.0e-8), T(1.0e-6))
                dz, ok = _solve_normal_eq(H, g, d, lam, linsolve)
                if ok
                    z_trial = z .+ dz
                    _odil_eval_residual!(r_trial, z_trial, ctx)
                    cost_trial = T(0.5) * dot(r_trial, r_trial)
                    if isfinite(cost_trial) && cost_trial <= cost
                        z = z_trial
                        r .= r_trial
                        cost = cost_trial
                        g = J' * r
                        lin_iters = 1
                        if norm(g, Inf) <= max(abstol, reltol) * g_scale
                            return z, r, J, true, 1
                        end
                    end
                    break
                end
            end
        end
    end
    lambda = T(1.0e-6)
    nu = T(2)
    iters = lin_iters
    converged = false

    for iter in 1:maxiters
        iters = lin_iters + iter
        g_inf = norm(g, Inf)
        if g_inf <= abstol * g_scale
            converged = true
            break
        end
        dz, ok, step_tol_met = if use_mf
            cg_rtol = clamp(T(0.05) * (g_inf / g_scale), T(1.0e-5), T(1.0e-2))
            _solve_normal_eq_pcg!(
                bufs, J, g, h_diag, d, lambda;
                rtol = cg_rtol, maxiters = cg_maxiters, J_t = J_t
            )
        else
            step, step_ok = _solve_normal_eq(H, g, d, lambda, linsolve)
            step, step_ok, true
        end
        if !ok
            lambda *= T(10)
            lambda > T(1.0e16) && break
            continue
        end
        if step_tol_met && norm(dz) <= reltol * (one(T) + norm(z))
            converged = true
            break
        end
        z_trial = z .+ dz
        _odil_eval_residual!(r_trial, z_trial, ctx)
        cost_trial = T(0.5) * dot(r_trial, r_trial)
        pred = if use_mf
            mul!(bufs.Jp, J, dz)
            -dot(g, dz) - T(0.5) * dot(bufs.Jp, bufs.Jp)
        else
            T(0.5) * dot(dz, lambda .* (d .* dz) .- g)
        end
        rho = pred > zero(T) ? (cost - cost_trial) / pred : -one(T)
        if isfinite(cost_trial) && rho > zero(T)
            z = z_trial
            cost_prev = cost
            cost = cost_trial
            if is_lin
                r .= r_trial
                g = J' * r
            else
                r, J = _odil_eval_residual_and_jacobian!(r, z, ctx)
                g = J' * r
                if use_mf
                    J_t = _use_threads(nnz(J), 16_384) ? SparseMatrixCSC(J') : nothing
                    _col_sq_norms!(h_diag, d, J)
                else
                    H = J' * J
                    @inbounds for k in 1:ctx.n_unknowns
                        d[k] = max(H[k, k], one(T))
                    end
                end
            end
            t = T(2) * rho - one(T)
            lambda = max(lambda * max(T(1) / T(3), one(T) - t * t * t), T(1.0e-12))
            nu = T(2)
            if abs(cost_prev - cost) <= reltol * max(one(T), cost_prev) &&
                    norm(g, Inf) <= max(abstol, reltol) * g_scale
                converged = true
                break
            end
        else
            lambda *= nu
            nu *= T(2)
            lambda > T(1.0e16) && break
        end
    end
    return z, r, J, converged, iters
end

"""
    solve(solver::ODILSolver, prob::ODILProblem) -> AbstractMagneticField

Solve an [`ODILProblem`](@ref) via coarse-to-fine multiresolution sparse
Levenberg-Marquardt optimization and return the fitted magnetic field.
"""
function solve(solver::ODILSolver, prob::ODILProblem)
    level_states = _odil_level_states(prob.state, solver.levels)
    scales, z_curr, meta = _odil_prepare(
        level_states[1], prob.physics, prob.observations, solver, prob.initial_state
    )
    T = eltype(z_curr)
    abstol = T(solver.abstol)
    reltol = T(solver.reltol)
    ctx_prev = nothing
    r_final = T[]
    J_final = nothing
    level_iters = Int[]
    converged = false

    for (lvl, st_lvl) in enumerate(level_states)
        ctx = _odil_build_level_ctx(
            st_lvl, prob.physics, prob.observations, solver, scales, meta
        )
        z0 = lvl == 1 ? z_curr : _odil_prolongate_z(z_curr, ctx_prev, ctx)
        z_sol, r_sol, J_sol, conv, iters = _solve_odil_lm(
            z0,
            ctx;
            maxiters = solver.maxiters,
            abstol,
            reltol,
            linsolve = solver.linsolve,
        )
        z_curr = z_sol
        r_final = r_sol
        J_final = J_sol
        ctx_prev = ctx
        converged = conv
        push!(level_iters, iters)
    end
    return _odil_finalize(
        z_curr,
        r_final,
        J_final,
        ctx_prev,
        meta,
        converged,
        level_iters,
        solver.store_covariance,
    )
end
