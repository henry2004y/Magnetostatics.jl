# Internal backend hooks implemented per (AbstractODILState, AbstractPhysicsModel) pair.
function _odil_level_states end
function _odil_prepare end
function _odil_build_level_ctx end
function _odil_prolongate_z end
function _odil_eval_residual! end
function _odil_eval_residual_and_jacobian! end
function _odil_finalize end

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
    H = J' * J
    d = Vector{T}(undef, ctx.n_unknowns)
    @inbounds for k in 1:ctx.n_unknowns
        d[k] = max(H[k, k], one(T))
    end
    lambda = T(1.0e-6)
    nu = T(2)
    iters = 0
    converged = false
    g_scale = max(one(T), norm(g, Inf))

    for iter in 1:maxiters
        iters = iter
        if norm(g, Inf) <= abstol * g_scale
            converged = true
            break
        end
        dz, ok = _solve_normal_eq(H, g, d, lambda, linsolve)
        if !ok
            lambda *= T(10)
            lambda > T(1.0e16) && break
            continue
        end
        if norm(dz) <= reltol * (one(T) + norm(z))
            converged = true
            break
        end
        z_trial = z .+ dz
        _odil_eval_residual!(r_trial, z_trial, ctx)
        cost_trial = T(0.5) * dot(r_trial, r_trial)
        pred = T(0.5) * dot(dz, lambda .* (d .* dz) .- g)
        rho = pred > zero(T) ? (cost - cost_trial) / pred : -one(T)
        if isfinite(cost_trial) && rho > zero(T)
            z = z_trial
            cost_prev = cost
            cost = cost_trial
            r, J = _odil_eval_residual_and_jacobian!(r, z, ctx)
            g = J' * r
            H = J' * J
            @inbounds for k in 1:ctx.n_unknowns
                d[k] = max(H[k, k], one(T))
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
    return z, r, converged, iters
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
    level_iters = Int[]
    converged = false

    for (lvl, st_lvl) in enumerate(level_states)
        ctx = _odil_build_level_ctx(
            st_lvl, prob.physics, prob.observations, solver, scales, meta
        )
        z0 = lvl == 1 ? z_curr : _odil_prolongate_z(z_curr, ctx_prev, ctx)
        z_sol, r_sol, conv, iters = _solve_odil_lm(
            z0,
            ctx;
            maxiters = solver.maxiters,
            abstol,
            reltol,
            linsolve = solver.linsolve,
        )
        z_curr = z_sol
        r_final = r_sol
        ctx_prev = ctx
        converged = conv
        push!(level_iters, iters)
    end
    return _odil_finalize(z_curr, r_final, ctx_prev, meta, converged, level_iters)
end
