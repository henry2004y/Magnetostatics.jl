module test_odil_covariance

using Test
using Magnetostatics
using StaticArrays
using LinearAlgebra
using SparseArrays
using ForwardDiff

const MS = Magnetostatics

function _eval_bspline_2d_generic(coeffs, xs, ys, u, v)
    i = MS._find_cell_index(xs, u)
    j = MS._find_cell_index(ys, v)
    inv_hx = inv(step(xs))
    inv_hy = inv(step(ys))
    bu, dbu, _ = MS._bspline_basis_1d((u - xs[i]) * inv_hx)
    bv, dbv, _ = MS._bspline_basis_1d((v - ys[j]) * inv_hy)
    FT = eltype(coeffs)
    val = zero(FT)
    d1 = zero(FT)
    d2 = zero(FT)
    for a in 1:4
        s0 = zero(FT)
        s1 = zero(FT)
        for b in 1:4
            c = coeffs[i + a - 1, j + b - 1]
            s0 += c * bv[b]
            s1 += c * dbv[b]
        end
        val += bu[a] * s0
        d1 += dbu[a] * s0
        d2 += bu[a] * s1
    end
    return val, d1 * inv_hx, d2 * inv_hy
end

function _fd_field_jacobian_2d(field::FluxField2D{T}, pos, ctx_scales, z_sol, offset_f, n_f, mode) where {T}
    n1, n2 = size(field.psi)
    n_psi = n1 * n2
    M1_inv = inv(Matrix(MS._bspline_nak_matrix(n1, T)))
    M2_inv = inv(Matrix(MS._bspline_nak_matrix(n2, T)))
    return ForwardDiff.jacobian(z_sol) do zv
        FT = eltype(zv)
        psi_m = ctx_scales.psi_offset .+ ctx_scales.psi_scale .* reshape(zv[1:n_psi], n1, n2)
        tmp = Matrix{FT}(undef, n1 + 2, n2)
        rhs1 = zeros(FT, n1 + 2)
        for j in 1:n2
            rhs1[2:(n1 + 1)] .= view(psi_m, :, j)
            mul!(view(tmp, :, j), M1_inv, rhs1)
        end
        coeffs = Matrix{FT}(undef, n1 + 2, n2 + 2)
        rhs2 = zeros(FT, n2 + 2)
        for i in 1:(n1 + 2)
            rhs2[2:(n2 + 1)] .= view(tmp, i, :)
            coeffs[i, :] .= M2_inv * rhs2
        end
        if field.geometry === :planar
            loc = field.frame' * (pos - field.origin)
            psi, d1, d2 = _eval_bspline_2d_generic(coeffs, field.xs, field.ys, loc[1], loc[2])
            su = (psi - field.flux_offset) / field.flux_scale
            Bz = if mode === :Bz
                f_coeffs = ctx_scales.B0 .* zv[(offset_f + 1):(offset_f + n_f)]
                first(MS._chebyshev_sum(f_coeffs, su))
            else
                zero(FT)
            end
            return field.frame * SVector(d2, -d1, Bz)
        end
        R = hypot(pos[1], pos[2])
        cphi, sphi = pos[1] / R, pos[2] / R
        psi, d1, d2 = _eval_bspline_2d_generic(coeffs, field.xs, field.ys, R, pos[3])
        su = (psi - field.flux_offset) / field.flux_scale
        inv_R = inv(R)
        B_R = -d2 * inv_R
        B_Z = d1 * inv_R
        B_phi = if mode === :F
            f_coeffs = ctx_scales.F0 .* zv[(offset_f + 1):(offset_f + n_f)]
            first(MS._chebyshev_sum(f_coeffs, su)) * inv_R
        else
            zero(FT)
        end
        return SVector(B_R * cphi - B_phi * sphi, B_R * sphi + B_phi * cphi, B_Z)
    end
end

@testset "ODIL Laplace covariance" begin
    @testset "error handling and validation" begin
        state = FluxGrid2D((-1.0, 1.0, -1.0, 1.0); grid_size = (9, 9), geometry = :planar)
        pos = [-0.5 0.0; 0.0 0.0; 0.5 0.0]
        vals = [0.0 0.2 0.0; 0.0 0.0 0.0; 0.0 -0.2 0.0]
        prob = ODILProblem(state, VacuumModel(), FieldObservations(pos, vals))
        fit_nocov = solve(ODILSolver(; levels = 1, maxiters = 10), prob)
        @test fit_nocov.diagnostics.covariance === nothing
        @test_throws ArgumentError field_covariance(fit_nocov, SA[0.0, 0.0, 0.0])

        fit_cov = solve(
            ODILSolver(; levels = 1, maxiters = 10, store_covariance = true), prob
        )
        @test fit_cov.diagnostics.covariance !== nothing
        @test occursin("_ODILCovariance2D", sprint(show, fit_cov.diagnostics.covariance))
        @test_throws DomainError field_covariance(fit_cov, SA[2.0, 0.0, 0.0])
        @test_throws ArgumentError field_covariance(fit_cov, SA[0.0, 0.0])

        state_ax = FluxGrid2D((0.5, 1.5, -0.5, 0.5); grid_size = (9, 9))
        pos_ax = [0.8 0.0; 1.0 0.1; 1.2 -0.1]
        vals_ax = [0.0 0.1 0.2; 0.0 0.1 0.2; 0.0 0.1 0.2]
        fit_ax = solve(
            ODILSolver(; levels = 1, maxiters = 10, store_covariance = true),
            ODILProblem(state_ax, VacuumModel(), FieldObservations(pos_ax, vals_ax)),
        )
        @test_throws DomainError field_covariance(fit_ax, SA[0.2, 0.0])
        @test_throws ArgumentError field_covariance(fit_ax, SA[NaN, 0.0])
        c2 = field_covariance(fit_ax, SA[1.0, 0.05])
        c3 = field_covariance(fit_ax, SA[1.0, 0.0, 0.05])
        @test c2 ≈ c3 rtol = 1.0e-12 atol = 1.0e-14
        # Azimuthal rotation by pi/2 swaps xx and yy variances.
        c3r = field_covariance(fit_ax, SA[0.0, 1.0, 0.05])
        @test c3r[1, 1] ≈ c3[2, 2] rtol = 1.0e-12 atol = 1.0e-14
        @test c3r[2, 2] ≈ c3[1, 1] rtol = 1.0e-12 atol = 1.0e-14
    end

    @testset "2D planar vacuum, kinematic, and GS exact check" begin
        xs = range(-1.0, 1.0; length = 5)
        ys = range(-0.8, 0.8; length = 3)
        pos = reduce(vcat, [[x y] for y in ys, x in xs])
        B_true = hcat(0.1 .* pos[:, 2], -0.1 .* pos[:, 1], 0.2 .+ 0.05 .* pos[:, 1])
        unc = fill(0.01, size(B_true))
        rot = @SMatrix [0.8 -0.6 0.0; 0.6 0.8 0.0; 0.0 0.0 1.0]
        state = FluxGrid2D(
            (-1.0, 1.0, -0.8, 0.8);
            grid_size = (9, 9),
            geometry = :planar,
            frame = rot,
            origin = SA[0.1, -0.2, 0.3],
        )
        B_cart = B_true * transpose(rot)
        obs = FieldObservations(pos, B_cart; uncertainties = unc)
        obs2 = FieldObservations(pos, B_cart; uncertainties = 2 .* unc)

        # Kinematic (:grid)
        prob_k = ODILProblem(state, obs)
        solver1 = ODILSolver(; levels = 1, maxiters = 20, store_covariance = true)
        fit_k = solve(solver1, prob_k)
        fit_k2 = solve(solver1, ODILProblem(state, obs2))
        pt = state.origin + rot * SA[0.23, -0.17, 0.0]
        Σ1 = field_covariance(fit_k, pt)
        Σ2 = field_covariance(fit_k2, pt)
        @test Σ1 isa SMatrix{3, 3, Float64, 9}
        @test Σ1 ≈ transpose(Σ1) atol = 1.0e-15
        @test minimum(eigvals(Symmetric(Matrix(Σ1)))) >= -1.0e-12
        @test Σ2 ≈ 4 .* Σ1 rtol = 1.0e-6

        # GS (:Bz)
        p_obs = PressureObservations(pos, 1.0e3 .* (1.0 .+ 0.1 .* pos[:, 1]))
        prob_gs = ODILProblem(
            state, GradShafranovModel(; pressure_degree = 2, axial_degree = 1), (obs, p_obs)
        )
        fit_gs = solve(solver1, prob_gs)
        Σ_gs = field_covariance(fit_gs, pt)
        @test Σ_gs ≈ transpose(Σ_gs) atol = 1.0e-15
        @test minimum(eigvals(Symmetric(Matrix(Σ_gs)))) >= -1.0e-12
        @test fit_gs.diagnostics.covariance.chol !== nothing

        # Compare against dense J_B * (J'J)^(-1) * J_B' for axisymmetric vacuum.
        state_ax = FluxGrid2D((0.6, 1.4, -0.4, 0.4); grid_size = (7, 7))
        pos_ax = [0.8 -0.2; 1.0 0.0; 1.2 0.2; 0.9 0.2; 1.1 -0.2]
        B_ax = [0.0 0.3 0.2; 0.0 0.24 0.2; 0.0 0.2 0.2; 0.0 0.27 0.2; 0.0 0.22 0.2]
        unc_ax = fill(0.01, size(B_ax))
        obs_ax = FieldObservations(pos_ax, B_ax; uncertainties = unc_ax)
        prob_ax = ODILProblem(state_ax, VacuumModel(), obs_ax)
        fit_ax = solve(solver1, prob_ax)
        scales, z0, meta = MS._odil_prepare(
            state_ax, VacuumModel(), (obs_ax,), solver1, nothing
        )
        ctx = MS._odil_build_level_ctx(
            state_ax, VacuumModel(), (obs_ax,), solver1, scales, meta
        )
        z_sol, _, J_sol, _, _ = MS._solve_odil_lm(
            z0, ctx; maxiters = 20, abstol = 1.0e-9, reltol = 1.0e-9
        )
        q_pt = SA[0.95, 0.0, 0.08]
        G_fd = _fd_field_jacobian_2d(
            fit_ax, q_pt, ctx.scales, z_sol, ctx.offset_f, ctx.n_f_active, ctx.toroidal_mode
        )
        Σ_ref = G_fd * ((Matrix(J_sol' * J_sol)) \ transpose(G_fd))
        Σ_got = field_covariance(fit_ax, q_pt)
        @test Σ_got ≈ Σ_ref rtol = 1.0e-8 atol = 1.0e-12

        # Axisymmetric GS (:F)
        fit_ax_gs = solve(
            solver1,
            ODILProblem(state_ax, GradShafranovModel(; pressure_degree = 1, axial_degree = 1), obs_ax),
        )
        Σ_ax_gs = field_covariance(fit_ax_gs, q_pt)
        @test Σ_ax_gs ≈ transpose(Σ_ax_gs) atol = 1.0e-15
        @test minimum(eigvals(Symmetric(Matrix(Σ_ax_gs)))) >= -1.0e-12
    end

    @testset "2D planar axial mode Bz matches ForwardDiff Jacobian" begin
        state = FluxGrid2D((-1.0, 1.0, -0.8, 0.8); grid_size = (7, 7), geometry = :planar)
        pos = [-0.5 -0.2; 0.0 0.0; 0.5 0.2; -0.4 0.3; 0.4 -0.3]
        B = [0.05 0.2 0.3; 0.0 0.0 0.35; -0.05 -0.2 0.3; -0.04 0.15 0.32; 0.04 -0.15 0.32]
        obs = FieldObservations(pos, B; uncertainties = fill(0.01, size(B)))
        phys = GradShafranovModel(; pressure_degree = 1, axial_degree = 1)
        solver = ODILSolver(; levels = 1, maxiters = 25, store_covariance = true)
        fit = solve(solver, ODILProblem(state, phys, obs))
        scales, z0, meta = MS._odil_prepare(state, phys, (obs,), solver, nothing)
        ctx = MS._odil_build_level_ctx(state, phys, (obs,), solver, scales, meta)
        z_sol, _, J_sol, _, _ = MS._solve_odil_lm(
            z0, ctx; maxiters = 25, abstol = 1.0e-9, reltol = 1.0e-9
        )
        q_pt = SA[0.18, -0.12, 0.0]
        G_fd = _fd_field_jacobian_2d(
            fit, q_pt, ctx.scales, z_sol, ctx.offset_f, ctx.n_f_active, ctx.toroidal_mode
        )
        Σ_ref = G_fd * ((Matrix(J_sol' * J_sol)) \ transpose(G_fd))
        Σ_got = field_covariance(fit, q_pt)
        @test Σ_got ≈ Σ_ref rtol = 1.0e-7 atol = 1.0e-12
    end

    @testset "3D scalar and vector potential covariance" begin
        dom = (-1.0, 1.0, -1.0, 1.0, -1.0, 1.0)
        pos = [
            -0.5 -0.5 -0.5;
            0.5 -0.5 -0.5;
            -0.5 0.5 -0.5;
            0.5 0.5 -0.5;
            -0.5 -0.5 0.5;
            0.5 -0.5 0.5;
            -0.5 0.5 0.5;
            0.5 0.5 0.5;
        ]
        B_obs = repeat([0.1 0.0 0.3], size(pos, 1))
        unc = fill(0.02, size(B_obs))
        obs = FieldObservations(pos, B_obs; uncertainties = unc)
        obs2 = FieldObservations(pos, B_obs; uncertainties = 2 .* unc)
        solver = ODILSolver(; levels = 1, maxiters = 20, store_covariance = true)

        sp = ScalarPotentialGrid3D(dom; grid_size = (6, 6, 6))
        fit_sp = solve(solver, ODILProblem(sp, VacuumModel(), obs))
        fit_sp_nc = solve(ODILSolver(; levels = 1, maxiters = 20), ODILProblem(sp, VacuumModel(), obs))
        @test_throws ArgumentError field_covariance(fit_sp_nc, SA[0.0, 0.0, 0.0])
        @test occursin("_ODILCovariance3D", sprint(show, fit_sp.diagnostics.covariance))
        pt = SA[0.1, -0.2, 0.15]
        Σ_sp = field_covariance(fit_sp, pt)
        Σ_sp2 = field_covariance(solve(solver, ODILProblem(sp, VacuumModel(), obs2)), pt)
        @test Σ_sp ≈ transpose(Σ_sp) atol = 1.0e-15
        @test minimum(eigvals(Symmetric(Matrix(Σ_sp)))) >= -1.0e-12
        @test Σ_sp2 ≈ 4 .* Σ_sp rtol = 1.0e-8

        # Probe-adjacent point has smaller trace than far corner.
        @test tr(field_covariance(fit_sp, SA[-0.5, -0.5, -0.5])) <
            tr(field_covariance(fit_sp, SA[0.95, 0.95, 0.95]))

        vp = VectorPotentialGrid3D(dom; grid_size = (5, 5, 5))
        fit_vp = solve(solver, ODILProblem(vp, obs))
        Σ_vp = field_covariance(fit_vp, pt)
        Σ_vp2 = field_covariance(solve(solver, ODILProblem(vp, obs2)), pt)
        @test Σ_vp ≈ transpose(Σ_vp) atol = 1.0e-15
        @test minimum(eigvals(Symmetric(Matrix(Σ_vp)))) >= -1.0e-12
        @test Σ_vp2 ≈ 4 .* Σ_vp rtol = 1.0e-8

        # Force-free with free alpha still yields valid marginal covariance.
        fit_ff = solve(solver, ODILProblem(vp, ForceFreeModel(; alpha = :free), obs))
        Σ_ff = field_covariance(fit_ff, pt)
        @test Σ_ff ≈ transpose(Σ_ff) atol = 1.0e-15
        @test minimum(eigvals(Symmetric(Matrix(Σ_ff)))) >= -1.0e-12
    end

    @testset "precision matrix ridge fallback for rank-deficient J" begin
        J_def = sparse([1, 2], [1, 2], [2.0, 3.0], 2, 4)
        F = MS._factor_laplace_precision(J_def)
        x = F \ [4.0, 9.0, 0.0, 0.0]
        @test all(isfinite, x)
        @test isapprox(x[1], 1.0; rtol = 1.0e-8)
        @test isapprox(x[2], 1.0; rtol = 1.0e-8)
    end
end

end # module test_odil_covariance
