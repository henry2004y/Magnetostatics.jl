module test_odil_custom_pde

using Test
using Magnetostatics
using StaticArrays
using LinearAlgebra
using ForwardDiff

const MS = Magnetostatics

@testset "ODIL CustomPDEModel (ForwardDiff extension)" begin
    @testset "constructor validation" begin
        f(s) = s.laplacian
        m = CustomPDEModel(f)
        @test m.params === nothing
        @test m.scale == 1.0
        mp = CustomPDEModel((s, p) -> s.laplacian + p[1]; params = [0.5], scale = 2.0)
        @test mp.params == [0.5]
        @test mp.scale == 2.0
        @test_throws ArgumentError CustomPDEModel(f; scale = 0.0)
        @test_throws ArgumentError CustomPDEModel(f; scale = NaN)
        @test_throws ArgumentError CustomPDEModel(f; params = Float64[])
        @test_throws ArgumentError CustomPDEModel(f; params = [NaN])
        @test_throws ArgumentError CustomPDEModel(f; params = :bad)
    end

    @testset "invalid residual return validation" begin
        state = FluxGrid2D((-1.0, 1.0, -1.0, 1.0); grid_size = (7, 7), geometry = :planar)
        obs = FieldObservations([0.0 0.0], [0.0 0.1 0.0])
        @test_throws ArgumentError solve(
            ODILSolver(; levels = 1, maxiters = 5),
            ODILProblem(state, CustomPDEModel(_ -> "bad"), obs),
        )
        @test_throws ArgumentError solve(
            ODILSolver(; levels = 1, maxiters = 5),
            ODILProblem(state, CustomPDEModel(_ -> Float64[]), obs),
        )
    end

    @testset "2D planar nonlinear Harris-sheet PDE" begin
        B0 = 1.0
        L = 0.5
        A_true(x, y) = -B0 * L * log(cosh(y / L))
        Bx_true(x, y) = -B0 * tanh(y / L)
        xs_obs = range(-0.8, 0.8; length = 5)
        ys_obs = range(-0.8, 0.8; length = 5)
        pos = reduce(vcat, [[x y] for y in ys_obs, x in xs_obs])
        B_obs = hcat(
            [Bx_true(pos[k, 1], pos[k, 2]) for k in axes(pos, 1)],
            zeros(size(pos, 1)),
            zeros(size(pos, 1)),
        )
        obs = FieldObservations(pos, B_obs; uncertainties = fill(0.01, size(B_obs)))
        fl_obs = FluxObservations([0.0 0.0], [A_true(0.0, 0.0)]; uncertainties = [1.0e-3])
        state = FluxGrid2D((-1.0, 1.0, -1.0, 1.0); grid_size = (17, 17), geometry = :planar)
        pde(s) = s.laplacian + (B0 / L) * exp(2 * s.psi / (B0 * L))
        model = CustomPDEModel(pde; scale = B0 / L)
        fit = solve(
            ODILSolver(; levels = 2, pde_weight = 20.0, maxiters = 40, store_covariance = true),
            ODILProblem(state, model, (obs, fl_obs)),
        )
        @test fit.diagnostics.physics === :custom
        @test fit.diagnostics.params === nothing
        @test fit.diagnostics.pde_residual_rms < 5.0e-2
        test_pts = [SA[0.25, -0.35, 0.0], SA[-0.4, 0.6, 0.0], SA[0.0, 0.2, 0.0]]
        for pt in test_pts
            @test isapprox(fit(pt)[1], Bx_true(pt[1], pt[2]); atol = 5.0e-2)
            @test abs(fit(pt)[2]) < 5.0e-2
        end
        Σ = field_covariance(fit, SA[0.0, 0.0, 0.0])
        @test Σ ≈ transpose(Σ) atol = 1.0e-15
        @test minimum(eigvals(Symmetric(Matrix(Σ)))) >= -1.0e-12

        # PressureObservations are rejected for CustomPDEModel.
        p_obs = PressureObservations([0.0 0.0], [1.0])
        @test_throws ArgumentError solve(
            ODILSolver(; levels = 1, maxiters = 5),
            ODILProblem(state, model, (obs, p_obs)),
        )
    end

    @testset "2D axisymmetric Solov'ev PDE with fitted parameters" begin
        c1_true = 2.0
        c2_true = 1.0
        # ψ = (c1/8) R^4 + (c2/2) Z^2 + 0.3 R^2 Z^2 satisfies:
        # Δ*ψ = c1 R^2 + c2 + 0.6 (Z^2 + R^2) - 0.6 Z^2 = (c1 + 0.6) R^2 + c2
        a1 = c1_true + 0.6
        a2 = c2_true
        ψ_true(R, Z) = (c1_true / 8) * R^4 + (c2_true / 2) * Z^2 + 0.3 * R^2 * Z^2
        BR_true(R, Z) = -(c2_true * Z + 0.6 * R^2 * Z) / R
        BZ_true(R, Z) = (0.5 * c1_true * R^3 + 0.6 * R * Z^2) / R
        Rs = range(0.7, 1.3; length = 4)
        Zs = range(-0.4, 0.4; length = 4)
        pos = reduce(vcat, [[R Z] for Z in Zs, R in Rs])
        B_obs = hcat(
            [BR_true(pos[k, 1], pos[k, 2]) for k in axes(pos, 1)],
            fill(0.5, size(pos, 1)),
            [BZ_true(pos[k, 1], pos[k, 2]) for k in axes(pos, 1)],
        )
        # Constant B_phi = 0.5 tests :grid axial mode inside CustomPDEModel.
        obs = FieldObservations(pos, B_obs; uncertainties = fill(0.01, size(B_obs)))
        fl_obs = FluxObservations([1.0 0.0], [ψ_true(1.0, 0.0)]; uncertainties = [1.0e-3])
        state = FluxGrid2D((0.6, 1.4, -0.5, 0.5); grid_size = (13, 13))
        pde(s, p) = s.laplacian - p[1] * s.x^2 - p[2]
        model = CustomPDEModel(pde; params = [1.0, 0.5], scale = 2.0)
        fit = solve(
            ODILSolver(; levels = 2, pde_weight = 20.0, maxiters = 40, store_covariance = true),
            ODILProblem(state, model, (obs, fl_obs)),
        )
        @test fit.diagnostics.physics === :custom
        @test fit.diagnostics.params !== nothing
        @test isapprox(fit.diagnostics.params[1], a1; rtol = 5.0e-2)
        @test isapprox(fit.diagnostics.params[2], a2; rtol = 5.0e-2)
        @test isapprox(fit(SA[1.0, 0.0, 0.1])[2], 0.5; atol = 2.0e-2)
        Σ = field_covariance(fit, SA[1.0, 0.0, 0.1])
        @test Σ ≈ transpose(Σ) atol = 1.0e-15
        @test minimum(eigvals(Symmetric(Matrix(Σ)))) >= -1.0e-12
    end

    @testset "2D multi-equation tuple residual" begin
        state = FluxGrid2D((-1.0, 1.0, -1.0, 1.0); grid_size = (9, 9), geometry = :planar)
        pos = [-0.5 -0.5; 0.5 -0.5; -0.5 0.5; 0.5 0.5]
        B_obs = repeat([0.0 0.0 0.0], 4)
        # Constant second equation exercises non-Dual constant entry handling.
        pde(s) = (s.laplacian, 0.0)
        fit = solve(
            ODILSolver(; levels = 1, maxiters = 15),
            ODILProblem(
                state,
                CustomPDEModel(pde),
                (
                    FieldObservations(pos, B_obs),
                    FluxObservations([0.0 0.0], [0.0]),
                ),
            ),
        )
        @test fit.diagnostics.physics === :custom
        @test fit.diagnostics.pde_residual_rms < 1.0e-10
    end

    @testset "3D ScalarPotentialGrid3D screened Poisson PDE" begin
        k_true = 1.0
        ϕ_true(x, y, z) = exp(k_true * x) * cos(0.0 * y)
        xs = range(-0.5, 0.5; length = 3)
        ys = range(-0.5, 0.5; length = 3)
        zs = range(-0.5, 0.5; length = 3)
        pos = reduce(vcat, [[x y z] for z in zs, y in ys, x in xs])
        B_obs = hcat(
            [-k_true * exp(k_true * pos[m, 1]) for m in axes(pos, 1)],
            zeros(size(pos, 1)),
            zeros(size(pos, 1)),
        )
        obs = FieldObservations(pos, B_obs; uncertainties = fill(0.01, size(B_obs)))
        dom = (-0.6, 0.6, -0.6, 0.6, -0.6, 0.6)
        state = ScalarPotentialGrid3D(dom; grid_size = (7, 7, 7))
        pde(s, p) = s.laplacian - p[1] * s.phi
        model = CustomPDEModel(pde; params = [0.5], scale = 1.0)
        fit = solve(
            ODILSolver(; levels = 1, pde_weight = 10.0, maxiters = 40, store_covariance = true),
            ODILProblem(
                state, model, obs; initial_state = (x, y, z) -> 1.0 + 0.8 * x
            ),
        )
        @test fit.diagnostics.physics === :custom
        @test isapprox(fit.diagnostics.params[1], k_true^2; rtol = 5.0e-2)
        @test isapprox(fit(SA[0.1, 0.0, 0.0])[1], -k_true * exp(0.1); atol = 5.0e-2)
        Σ = field_covariance(fit, SA[0.1, 0.0, 0.0])
        @test Σ ≈ transpose(Σ) atol = 1.0e-15
        @test minimum(eigvals(Symmetric(Matrix(Σ)))) >= -1.0e-12
    end

    @testset "3D VectorPotentialGrid3D parametric force-free PDE" begin
        α_true = 1.2
        B_true(x, y, z) = SA[sin(α_true * z), cos(α_true * z), 0.0]
        xs = range(-0.4, 0.4; length = 3)
        ys = range(-0.4, 0.4; length = 3)
        zs = range(-0.4, 0.4; length = 3)
        pos = reduce(vcat, [[x y z] for z in zs, y in ys, x in xs])
        B_obs = reduce(
            vcat, [transpose(Vector(B_true(pos[m, 1], pos[m, 2], pos[m, 3]))) for m in axes(pos, 1)]
        )
        obs = FieldObservations(pos, B_obs; uncertainties = fill(0.01, size(B_obs)))
        dom = (-0.5, 0.5, -0.5, 0.5, -0.5, 0.5)
        state = VectorPotentialGrid3D(dom; grid_size = (6, 6, 6))
        pde(s, p) = s.curlB - p[1] * s.B
        model = CustomPDEModel(pde; params = [0.6], scale = 1.0)
        fit = solve(
            ODILSolver(; levels = 1, pde_weight = 10.0, maxiters = 40, store_covariance = true),
            ODILProblem(state, model, obs),
        )
        @test fit.diagnostics.physics === :custom
        @test isapprox(fit.diagnostics.params[1], α_true; rtol = 5.0e-2)
        @test norm(fit(SA[0.0, 0.0, 0.1]) - B_true(0.0, 0.0, 0.1)) < 5.0e-2
        Σ = field_covariance(fit, SA[0.0, 0.0, 0.1])
        @test Σ ≈ transpose(Σ) atol = 1.0e-15
        @test minimum(eigvals(Symmetric(Matrix(Σ)))) >= -1.0e-12
    end

    @testset "CustomPDEModel directional, current, prolongation, and A-dependent branches" begin
        # 2D planar with DirectionalObservations, CurrentObservations, and initial_state matrix
        st2 = FluxGrid2D((-1.0, 1.0, -1.0, 1.0); grid_size = (11, 11), geometry = :planar)
        init_m = zeros(5, 5)
        f_obs2 = FieldObservations([0.0 0.0; 0.5 0.0], [0.0 0.0 0.2; 0.0 0.0 0.2])
        d_obs2 = DirectionalObservations(
            [-0.5 0.0; 0.5 0.0], [0.0 1.0 0.0; 0.0 0.0 1.0], [0.0, 0.2]
        )
        j_obs2 = CurrentObservations([0.0 0.0], [0.0])
        fit2 = solve(
            ODILSolver(; levels = 2, maxiters = 10),
            ODILProblem(
                st2,
                CustomPDEModel(s -> s.laplacian),
                (f_obs2, d_obs2, j_obs2);
                initial_state = init_m,
            ),
        )
        @test fit2.diagnostics.physics === :custom
        @test fit2.diagnostics.directional_rms !== nothing
        @test fit2.diagnostics.current_rms !== nothing

        # 3D ScalarPotentialGrid3D with DirectionalObservations and 2-level prolongation
        dom = (-0.5, 0.5, -0.5, 0.5, -0.5, 0.5)
        st_sp = ScalarPotentialGrid3D(dom; grid_size = (7, 7, 7))
        f_sp = FieldObservations([0.0 0.0 0.0; 0.2 0.0 0.0], [0.0 0.0 0.1; 0.0 0.0 0.1])
        d_sp = DirectionalObservations([0.0 0.2 0.0], [0.0 0.0 1.0], [0.1])
        fit_sp = solve(
            ODILSolver(; levels = 2, maxiters = 15),
            ODILProblem(
                st_sp,
                CustomPDEModel((s, p) -> s.laplacian - p[1] * s.phi; params = [0.0]),
                (f_sp, d_sp);
                initial_state = zeros(4, 4, 4),
            ),
        )
        @test fit_sp.diagnostics.physics === :custom
        @test fit_sp.diagnostics.directional_rms !== nothing

        # 3D VectorPotentialGrid3D with DirectionalObservations, CurrentObservations,
        # 2-level prolongation, initial_state array, and A-dependent residual.
        st_vp = VectorPotentialGrid3D(dom; grid_size = (6, 6, 6))
        d_vp = DirectionalObservations(
            [0.0 0.0 0.0; 0.1 0.0 0.0],
            [0.0 0.0 1.0; 1.0 / sqrt(2.0) 1.0 / sqrt(2.0) 0.0],
            [0.1, 0.0],
        )
        j_vp = CurrentObservations([0.0 0.0 0.0], [0.0 0.0 0.0])
        f_vp = FieldObservations([0.2 0.0 0.0; -0.2 0.0 0.0], [0.0 0.0 0.1; 0.0 0.0 0.1])
        fit_vp = solve(
            ODILSolver(; levels = 2, maxiters = 15),
            ODILProblem(
                st_vp,
                CustomPDEModel((s, p) -> s.curlB + p[1] * s.A; params = [0.0]),
                (f_vp, d_vp, j_vp);
                initial_state = zeros(3, 4, 4, 4),
            ),
        )
        @test fit_vp.diagnostics.physics === :custom
        @test fit_vp.diagnostics.directional_rms !== nothing
        @test fit_vp.diagnostics.current_rms !== nothing
    end

    @testset "Shift-sensitive pins and initialized probing" begin
        # Constant A-dependent residual with zero obs and zero initial state must not be
        # biased by a center pin.
        dom = (-0.5, 0.5, -0.5, 0.5, -0.5, 0.5)
        st_vp = VectorPotentialGrid3D(dom; grid_size = (5, 5, 5))
        obs_zero = FieldObservations([0.0 0.0 0.0], [0.0 0.0 0.0])
        fit_a = solve(
            ODILSolver(; levels = 1, pde_weight = 10.0, maxiters = 20),
            ODILProblem(st_vp, CustomPDEModel(s -> s.A - SA[1.0, 0.0, 0.0]), obs_zero),
        )
        @test isapprox(vector_potential(fit_a, SA[0.0, 0.0, 0.0]), SA[1.0, 0.0, 0.0]; atol = 1.0e-6)

        # Partial shift invariance: only A[1] is constrained by the PDE.
        fit_a1 = solve(
            ODILSolver(; levels = 1, pde_weight = 10.0, maxiters = 20),
            ODILProblem(st_vp, CustomPDEModel(s -> s.A[1] - 1.0), obs_zero),
        )
        @test isapprox(vector_potential(fit_a1, SA[0.0, 0.0, 0.0])[1], 1.0; atol = 1.0e-6)

        # Domain-restricted residuals valid on the initialized state must not throw during probing.
        st2 = FluxGrid2D((-1.0, 1.0, -1.0, 1.0); grid_size = (7, 7), geometry = :planar)
        obs2 = FieldObservations([0.0 0.0], [0.0 -1.0 0.0])
        fit2_dom = solve(
            ODILSolver(; levels = 1, maxiters = 10),
            ODILProblem(
                st2,
                CustomPDEModel(s -> sqrt(s.dx - 0.5) - sqrt(0.5)),
                obs2;
                initial_state = (x, y) -> x,
            ),
        )
        @test isapprox(fit2_dom(SA[0.0, 0.0, 0.0])[2], -1.0; atol = 1.0e-5)

        st_sp = ScalarPotentialGrid3D(dom; grid_size = (5, 5, 5))
        obs_sp = FieldObservations([0.0 0.0 0.0], [-1.0 0.0 0.0])
        fit_sp_dom = solve(
            ODILSolver(; levels = 1, maxiters = 10),
            ODILProblem(
                st_sp,
                CustomPDEModel(s -> sqrt(s.dx - 0.5) - sqrt(0.5)),
                obs_sp;
                initial_state = (x, y, z) -> x,
            ),
        )
        @test isapprox(fit_sp_dom(SA[0.0, 0.0, 0.0])[1], -1.0; atol = 1.0e-5)

        obs_vp = FieldObservations([0.0 0.0 0.0], [0.0 0.0 1.0])
        fit_vp_dom = solve(
            ODILSolver(; levels = 1, maxiters = 10),
            ODILProblem(
                st_vp,
                CustomPDEModel(s -> sqrt(s.B[3] - 0.5) - sqrt(0.5)),
                obs_vp;
                initial_state = (x, y, z) -> SA[0.0, x, 0.0],
            ),
        )
        @test isapprox(fit_vp_dom(SA[0.0, 0.0, 0.0])[3], 1.0; atol = 1.0e-5)

        # NamedTuple offset/scale options, validation errors, and DomainError shift check.
        fit2_nt = solve(
            ODILSolver(; levels = 1, maxiters = 10),
            ODILProblem(
                st2,
                CustomPDEModel(s -> sqrt(0.5 - s.psi)),
                FieldObservations([0.0 0.0], [0.0 0.0 0.0]);
                initial_state = (; flux = (_, _) -> 0.495, flux_offset = 0.0, flux_scale = 1.0),
            ),
        )
        @test fit2_nt.diagnostics.physics === :custom
        @test_throws ArgumentError solve(
            ODILSolver(; levels = 1, maxiters = 2),
            ODILProblem(
                st2,
                CustomPDEModel(s -> s.laplacian),
                obs2;
                initial_state = (; flux = zeros(5, 5), flux_offset = NaN),
            ),
        )
        @test_throws ArgumentError solve(
            ODILSolver(; levels = 1, maxiters = 2),
            ODILProblem(
                st2,
                CustomPDEModel(s -> s.laplacian),
                obs2;
                initial_state = (; flux = zeros(5, 5), flux_scale = -1.0),
            ),
        )
        @test_throws ArgumentError solve(
            ODILSolver(; levels = 1, maxiters = 2),
            ODILProblem(
                st_sp,
                CustomPDEModel(s -> s.laplacian),
                obs_sp;
                initial_state = (; potential = zeros(5, 5, 5), potential_offset = NaN),
            ),
        )
        @test_throws ArgumentError solve(
            ODILSolver(; levels = 1, maxiters = 2),
            ODILProblem(
                st_sp,
                CustomPDEModel(s -> s.laplacian),
                obs_sp;
                initial_state = (; potential = zeros(5, 5, 5), potential_scale = 0.0),
            ),
        )
        @test_throws ArgumentError solve(
            ODILSolver(; levels = 1, maxiters = 2),
            ODILProblem(
                st_vp,
                CustomPDEModel(s -> s.curlB),
                obs_vp;
                initial_state = (; scale = -1.0),
            ),
        )
    end
end

end # module test_odil_custom_pde
