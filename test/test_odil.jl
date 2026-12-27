module test_odil

using Test
using Magnetostatics
using StaticArrays
using LinearAlgebra
using LinearSolve: UMFPACKFactorization

point_matrix(points) = [p[k] for p in vec(collect(points)), k in 1:3]

function manufactured_planar_problem()
    ex, ez = normalize(SVector(1.0, 2.0, 1.0)), normalize(SVector(-1.0, 0.0, 1.0))
    frame = hcat(ex, cross(ez, ex), ez)
    origin = SVector(0.3, -0.2, 0.1)
    A(x, y) = 0.001x^2 - 0.0005y^2 + 0.0003x * y + 0.001x + 0.003y
    Bz(a) = 0.01 + 0.2a
    Pt(a) = 1000.0 - 0.001a / Magnetostatics.μ₀
    p(x, y) = Pt(A(x, y)) - Bz(A(x, y))^2 / (2 * Magnetostatics.μ₀)
    function local_field(x, y)
        return SVector(0.003 - 0.001y + 0.0003x, -0.002x - 0.001 - 0.0003y, Bz(A(x, y)))
    end
    times = collect(range(0.0, 1.0; length = 31))
    xs = 2 .* (times .- 0.5)
    observed = point_matrix(frame * local_field(x, 0.0) for x in xs)
    pressures = [p(x, 0.0) for x in xs]
    return (; times, xs, observed, pressures, frame, origin, A, Bz, p, local_field)
end

function island_problem(; noise = 0.0, y_half = 0.3e6)
    B0, L, epsilon, guide, offset = 20.0e-9, 1.0e6, 0.3, 5.0e-9, 0.2e6
    island = FadeevIsland(B0, L, L, epsilon)
    function truth(point)
        field = island(SVector(point[1] + π * L, 0.0, point[2] + offset))
        return SVector(field[1], field[3], guide)
    end
    function pressure(point)
        f = cosh((point[2] + offset) / L) - epsilon * cos(point[1] / L)
        return 0.1e-9 + B0^2 * (1 - epsilon^2) / (2 * Magnetostatics.μ₀ * f^2)
    end
    function current_z(point)
        f = cosh((point[2] + offset) / L) - epsilon * cos(point[1] / L)
        return B0 * (1 - epsilon^2) / (Magnetostatics.μ₀ * L * f^2)
    end
    times = collect(range(-40.0, 40.0; length = 121))
    positions = [SVector(50.0e3 * t, 0.0, 0.0) for t in times]
    observed = point_matrix(truth(p) for p in positions)
    observed .+= noise .* reshape(sin.(1:length(observed)), size(observed))
    pressures = [pressure(p) for p in positions]
    return (; times, positions, observed, pressures, truth, pressure, current_z, y_half)
end

@testset "2D not-a-knot cubic B-spline" begin
    xs = range(-1.2, 0.8; length = 11)
    ys = range(0.3, 2.1; length = 9)
    P(x, y) = 0.5 + 1.2x - 0.7y + 0.3x^2 - 0.4x * y + 0.8y^2 +
        0.15x^3 - 0.25x^2 * y + 0.1x * y^2 - 0.35y^3
    Px(x, y) = 1.2 + 0.6x - 0.4y + 0.45x^2 - 0.5x * y + 0.1y^2
    Py(x, y) = -0.7 - 0.4x + 1.6y - 0.25x^2 + 0.2x * y - 1.05y^2
    Pxx(x, y) = 0.6 + 0.9x - 0.5y
    Pyy(x, y) = 1.6 + 0.2x - 2.1y

    psi = [P(x, y) for x in xs, y in ys]
    coeffs = Magnetostatics._fit_bspline_2d(psi)
    for x in (-1.2, -0.73, 0.05, 0.8), y in (0.3, 0.77, 1.41, 2.1)
        val, dx, dy, dxx, dyy = Magnetostatics._eval_bspline_2d(coeffs, xs, ys, x, y)
        @test val ≈ P(x, y) atol = 1.0e-12
        @test dx ≈ Px(x, y) atol = 1.0e-11
        @test dy ≈ Py(x, y) atol = 1.0e-11
        @test dxx ≈ Pxx(x, y) atol = 1.0e-10
        @test dyy ≈ Pyy(x, y) atol = 1.0e-10
    end
end

@testset "Analytic Jacobian vs finite differences" begin
    configs = (
        (:planar, true, :Bz, (-0.8, 0.8, -0.5, 0.5)),
        (:planar, false, :Bz, (-0.8, 0.8, -0.5, 0.5)),
        (:axisymmetric, true, :F, (0.6, 1.6, -0.5, 0.5)),
        (:axisymmetric, false, :F, (0.6, 1.6, -0.5, 0.5)),
        (:axisymmetric, false, :FFprime, (0.6, 1.6, -0.5, 0.5)),
    )
    solver = ODILSolver(; pde_weight = 2.0, smoothness = 1.0e-2, profile_regularization = 1.0e-4)
    for (geom, has_p, tmode, dom) in configs
        pos = geom === :planar ? [-0.3 -0.2; 0.2 0.1; 0.4 -0.1] : [0.8 -0.2; 1.2 0.1; 1.0 0.3]
        B_obs = [0.1 0.5 -0.2; -0.15 0.45 0.1; 0.05 0.48 0.2]
        tmode === :FFprime && (B_obs[:, 2] .= NaN)
        d_dirs = point_matrix(
            (normalize(SVector(1.0, 0.0, 0.0)), normalize(SVector(0.3, 0.6, -0.7)), normalize(SVector(0.0, 0.0, 1.0)))
        )
        d_vals = [0.12, -0.05, 0.18]
        obs_list = AbstractObservation[
            FieldObservations(pos, B_obs; uncertainties = fill(0.1, size(B_obs))),
            DirectionalObservations(pos, d_dirs, d_vals; uncertainties = fill(0.15, 3)),
            FluxObservations(pos[1:1, :], [0.3]; uncertainties = [0.05]),
            CurrentObservations(pos[2:2, :], [1.0e3]; uncertainties = [5.0e2]),
        ]
        if has_p
            push!(obs_list, PressureObservations(pos, [1.2, 1.5, 1.1]; uncertainties = fill(0.2, 3)))
        end
        state = FluxGrid2D(dom; grid_size = (6, 5), geometry = geom)
        phys = GradShafranovModel(; pressure_degree = 2, axial_degree = 2)
        obs_tup = Tuple(obs_list)
        data = Magnetostatics._collect_flux2d_obs(state, obs_tup)
        sc = Magnetostatics._Flux2DScales{Float64}(
            1.0, 0.5, 1.0, 0.5^2 / Magnetostatics.μ₀, 0.5, 0.25,
            0.1, 0.4, 5.0, 0.0, tmode, has_p, false, 2, 2,
            fill(0.1, size(B_obs)), fill(0.15, 3), [0.05],
            has_p ? fill(0.2, 3) : Float64[], [5.0e2],
        )
        ctx = Magnetostatics._build_flux2d_ctx(state, :grad_shafranov, sc, solver, data)
        z = [0.15 * sin(0.7 * k) for k in 1:ctx.n_unknowns]
        r0 = zeros(ctx.n_res)
        _, J_an = Magnetostatics._odil_eval_residual_and_jacobian!(r0, z, ctx)
        J_an_dense = Matrix(J_an)
        h = 1.0e-7
        J_fd = zeros(ctx.n_res, ctx.n_unknowns)
        rp = zeros(ctx.n_res)
        rm = zeros(ctx.n_res)
        zp = copy(z)
        zm = copy(z)
        for k in 1:ctx.n_unknowns
            zp[k] = z[k] + h
            zm[k] = z[k] - h
            Magnetostatics._odil_eval_residual!(rp, zp, ctx)
            Magnetostatics._odil_eval_residual!(rm, zm, ctx)
            J_fd[:, k] .= (rp .- rm) ./ (2h)
            zp[k] = z[k]
            zm[k] = z[k]
        end
        @test isapprox(J_an_dense, J_fd; rtol = 1.0e-6, atol = 1.0e-7)
    end
end

@testset "Planar manufactured quadratic equilibrium" begin
    prob = manufactured_planar_problem()
    odil_prob = ODILProblem(
        prob.times, prob.observed, prob.pressures;
        crossing_velocity = 2 * prob.frame[:, 1] + 3 * prob.frame[:, 3],
        invariant_axis = prob.frame[:, 3],
        origin = prob.origin,
        y = collect(range(-0.15, 0.15; length = 17)),
        nx = 33, ny = 17,
        pressure_degree = 1, axial_degree = 1,
    )
    solver = ODILSolver(; pde_weight = 50.0, smoothness = 1.0e-5, profile_regularization = 1.0e-10)
    field = solve(solver, odil_prob)
    @test field isa FluxField2D
    @test field.diagnostics.converged
    for x in (-0.9, -0.37, 0.13, 0.9), y in (-0.12, -0.02, 0.0, 0.07, 0.12)
        pt = prob.origin + prob.frame * SVector(x, y, 0.0)
        expected = prob.frame * prob.local_field(x, y)
        @test field(pt) ≈ expected rtol = 1.0e-2 atol = 5.0e-5
        expected_flux = prob.A(x, y) - prob.A(-1.0, 0.0)
        @test flux_function(field, pt) ≈ expected_flux atol = 2.0e-5
        @test thermal_pressure(field, pt) ≈ prob.p(x, y) rtol = 1.0e-3 atol = 2.0e-2
    end
    pt = prob.origin + prob.frame * SVector(0.13, 0.07, 0.0)
    @test abs(tr(field_jacobian(field, pt; h = 1.0e-5))) < 1.0e-9
    h = 1.0e-5
    dp = SVector{3}(
        ntuple(3) do k
            s = h * SVector{3}(ntuple(i -> i == k, 3))
            (thermal_pressure(field, pt + s) - thermal_pressure(field, pt - s)) / (2h)
        end
    )
    @test cross(current_density(field, pt), field(pt)) ≈ dp rtol = 5.0e-2 atol = 1.0e-3
    @test_throws DomainError field(prob.origin + 1.05 * prob.frame[:, 1])
    @test_throws ArgumentError poloidal_flux(field, pt)

    # Spatial-probe planar API with FieldObservations + DirectionalObservations
    pts_2d = reduce(
        vcat,
        [reshape([x, y], 1, 2) for x in range(-0.8, 0.8; length = 7) for y in (-0.12, 0.12)],
    )
    B_2d = point_matrix(prob.frame * prob.local_field(r[1], r[2]) for r in eachrow(pts_2d))
    p_2d = [prob.p(r[1], r[2]) for r in eachrow(pts_2d)]
    dirs = repeat(transpose(collect(prob.frame[:, 3])), size(pts_2d, 1), 1)
    dvals = [prob.Bz(prob.A(r[1], r[2])) for r in eachrow(pts_2d)]
    state_2d = FluxGrid2D(
        (-1.0, 1.0, -0.15, 0.15);
        grid_size = (25, 17), geometry = :planar, frame = prob.frame, origin = prob.origin,
    )
    phys_2d = GradShafranovModel(; pressure_degree = 1, axial_degree = 1)
    prob_2d = ODILProblem(
        state_2d,
        phys_2d,
        (
            FieldObservations(pts_2d, B_2d),
            PressureObservations(pts_2d, p_2d),
            DirectionalObservations(pts_2d, dirs, dvals),
        ),
    )
    field_2d = solve(
        ODILSolver(; pde_weight = 50.0, smoothness = 1.0e-8, profile_regularization = 1.0e-10),
        prob_2d,
    )
    @test field_2d.diagnostics.directional_rms !== nothing
    @test field_2d(pt) ≈ prob.frame * prob.local_field(0.13, 0.07) rtol = 2.0e-3 atol = 2.0e-5
end

@testset "Planar FadeevIsland (crossing, wide strip, multi-track)" begin
    solver = ODILSolver(; pde_weight = 10.0, smoothness = 1.0e-6, profile_regularization = 1.0e-8)
    for noise in (0.0, 0.02e-9)
        prob = island_problem(; noise, y_half = 0.3e6)
        odil_prob = ODILProblem(
            prob.times, prob.observed, prob.pressures;
            crossing_velocity = SVector(50.0e3, 0.0, 0.0),
            invariant_axis = SVector(0.0, 0.0, 1.0),
            y = collect(range(-0.3e6, 0.3e6; length = 33)),
            nx = 49, ny = 25,
            pressure_degree = 5, axial_degree = 0,
        )
        field = solve(solver, odil_prob)
        heldout = [
            SVector(x, y, 0.0) for x in range(-1.7e6, 1.7e6; length = 15),
                y in (-0.23e6, 0.17e6, 0.27e6)
        ]
        expected_B = point_matrix(prob.truth(p) for p in heldout)
        predicted_B = point_matrix(field(p) for p in heldout)
        @test norm(predicted_B - expected_B) / norm(expected_B) < 0.03
        expected_p = [prob.pressure(p) for p in heldout]
        predicted_p = [thermal_pressure(field, p) for p in heldout]
        @test norm(predicted_p - expected_p) / norm(expected_p) < 0.03
        expected_J = point_matrix(SVector(0.0, 0.0, prob.current_z(p)) for p in heldout)
        predicted_J = point_matrix(current_density(field, p) for p in heldout)
        @test norm(predicted_J - expected_J) / norm(expected_J) < 0.05
    end

    prob_wide = island_problem(; noise = 0.0, y_half = 0.6e6)
    odil_wide = ODILProblem(
        prob_wide.times, prob_wide.observed, prob_wide.pressures;
        crossing_velocity = SVector(50.0e3, 0.0, 0.0),
        invariant_axis = SVector(0.0, 0.0, 1.0),
        y = collect(range(-0.6e6, 0.6e6; length = 33)),
        nx = 49, ny = 33,
        pressure_degree = 5, axial_degree = 0,
    )
    field_wide = solve(solver, odil_wide)
    heldout_wide = [
        SVector(x, y, 0.0) for x in range(-1.7e6, 1.7e6; length = 11),
            y in (-0.5e6, -0.25e6, 0.25e6, 0.5e6)
    ]
    exp_w = point_matrix(prob_wide.truth(p) for p in heldout_wide)
    pred_w = point_matrix(field_wide(p) for p in heldout_wide)
    @test all(isfinite, pred_w)
    @test norm(pred_w - exp_w) / norm(exp_w) < 0.08

    xs_t = range(-2.0e6, 2.0e6; length = 41)
    pts_2t = reduce(vcat, [reshape([x, y], 1, 2) for x in xs_t for y in (-0.2e6, 0.2e6)])
    B_2t = point_matrix(prob_wide.truth(SVector(r[1], r[2], 0.0)) for r in eachrow(pts_2t))
    p_2t = [prob_wide.pressure(SVector(r[1], r[2], 0.0)) for r in eachrow(pts_2t)]
    prob_2t = ODILProblem(
        FluxGrid2D((-2.0e6, 2.0e6, -0.6e6, 0.6e6); grid_size = (49, 33), geometry = :planar),
        GradShafranovModel(; pressure_degree = 5, axial_degree = 0),
        [FieldObservations(pts_2t, B_2t), PressureObservations(pts_2t, p_2t)],
    )
    field_2t = solve(solver, prob_2t)
    pred_2t = point_matrix(field_2t(p) for p in heldout_wide)
    @test norm(pred_2t - exp_w) / norm(exp_w) < 0.03
end

@testset "Axisymmetric SolovevEquilibrium" begin
    eq = SolovevEquilibrium(2.0, 1.5, 1.5, 1.2)
    dom = (0.8, 2.1, -0.7, 0.7)
    pts_rz = reduce(
        vcat,
        [reshape([R, Z], 1, 2) for R in range(0.85, 2.05; length = 7) for Z in range(-0.65, 0.65; length = 6)],
    )
    B_rz = point_matrix(eq(SVector(r[1], 0.0, r[2])) for r in eachrow(pts_rz))
    state = FluxGrid2D(dom; grid_size = (33, 33), geometry = :axisymmetric)
    solver = ODILSolver(; pde_weight = 20.0, smoothness = 1.0e-5, profile_regularization = 1.0e-8)

    fit = solve(
        solver,
        ODILProblem(state, GradShafranovModel(; pressure_degree = 2, axial_degree = 1), FieldObservations(pts_rz, B_rz)),
    )
    @test fit isa FluxField2D
    heldout = [
        SVector(R, 0.0, Z) for R in range(0.95, 1.95; length = 6)
            for Z in range(-0.5, 0.5; length = 5)
    ]
    exp_B = point_matrix(eq(p) for p in heldout)
    pred_B = point_matrix(fit(p) for p in heldout)
    @test norm(pred_B - exp_B) / norm(exp_B) < 0.01
    exp_J = point_matrix(current_density(eq, p) for p in heldout)
    pred_J = point_matrix(current_density(fit, p) for p in heldout)
    @test norm(pred_J - exp_J) / norm(exp_J) < 0.02

    exp_psi = [poloidal_flux(eq, p) for p in heldout]
    pred_psi = [poloidal_flux(fit, p) for p in heldout]
    @test norm((pred_psi .- pred_psi[1]) .- (exp_psi .- exp_psi[1])) /
        norm(exp_psi .- exp_psi[1]) < 0.01

    cp = locate_poloidal_critical_point(fit, (1.45, 0.05); bounds = dom)
    @test cp.status === :converged
    @test cp.kind === :O_point
    @test hypot(cp.R - eq.R0, cp.Z) < 0.01

    pt = SVector(1.3, 0.25, -0.15)
    @test abs(tr(field_jacobian(fit, pt; h = 1.0e-5))) < 1.0e-9

    p_prime = -(2 * eq.psi0 * (1 + inv(eq.kappa^2))) / (Magnetostatics.μ₀ * eq.R0^4)
    p_obs = [1.0e5 + p_prime * poloidal_flux(eq, SVector(r[1], 0.0, r[2])) for r in eachrow(pts_rz)]
    bdy_pos = reduce(
        vcat, [reshape([R, Z], 1, 2) for R in (dom[1], dom[2]) for Z in (-0.5, 0.0, 0.5)]
    )
    bdy_flux = [poloidal_flux(eq, SVector(r[1], 0.0, r[2])) for r in eachrow(bdy_pos)]
    fit_p = solve(
        solver,
        ODILProblem(
            state,
            GradShafranovModel(; pressure_degree = 1, axial_degree = 1),
            (
                FieldObservations(pts_rz, B_rz),
                PressureObservations(pts_rz, p_obs),
                FluxObservations(bdy_pos, bdy_flux),
            ),
        ),
    )
    @test norm(point_matrix(fit_p(p) for p in heldout) - exp_B) / norm(exp_B) < 0.01
    exp_p = [1.0e5 + p_prime * poloidal_flux(eq, p) for p in heldout]
    pred_p = [thermal_pressure(fit_p, p) for p in heldout]
    @test norm(pred_p - exp_p) / norm(exp_p) < 0.01
end

@testset "Axisymmetric FLARECoils vacuum & directional probes" begin
    flare = FLARECoils(; I_pf = 40.0e3, I_ef = 10.0e3, B_guide = 0.015)
    dom = (0.45, 1.25, -0.28, 0.28)
    pts_rz = reduce(
        vcat,
        [reshape([R, Z], 1, 2) for R in range(0.48, 1.22; length = 6) for Z in range(-0.25, 0.25; length = 5)],
    )
    B_rz = point_matrix(flare(SVector(r[1], 0.0, r[2])) for r in eachrow(pts_rz))
    bdy_top = reduce(vcat, [reshape([R, dom[4]], 1, 2) for R in range(0.5, 1.2; length = 6)])
    n_top = repeat([0.0 0.0 1.0], size(bdy_top, 1), 1)
    bn_top = [flare(SVector(r[1], 0.0, r[2]))[3] for r in eachrow(bdy_top)]

    prob = ODILProblem(
        FluxGrid2D(dom; grid_size = (33, 25), geometry = :axisymmetric),
        VacuumModel(),
        (
            FieldObservations(pts_rz, B_rz),
            DirectionalObservations(bdy_top, n_top, bn_top),
        ),
    )
    fit = solve(ODILSolver(; pde_weight = 20.0, smoothness = 1.0e-6), prob)
    heldout = [
        SVector(R, 0.0, Z) for R in range(0.52, 1.18; length = 7)
            for Z in range(-0.22, 0.22; length = 5)
    ]
    exp_B = point_matrix(flare(p) for p in heldout)
    pred_B = point_matrix(fit(p) for p in heldout)
    @test norm(pred_B - exp_B) / norm(exp_B) < 0.01
    @test fit.diagnostics.directional_rms !== nothing
    @test fit.diagnostics.directional_rms < 1.0e-3

    cp_true = locate_poloidal_critical_point(flare, (0.75, 0.0); bounds = dom)
    cp_fit = locate_poloidal_critical_point(fit, (0.75, 0.0); bounds = dom)
    @test cp_fit.status === :converged
    @test cp_fit.kind === :X_point
    @test hypot(cp_fit.R - cp_true.R, cp_fit.Z - cp_true.Z) < 0.01

    # Custom LinearSolve backend matches default CHOLMOD solve
    fit_lu = solve(
        ODILSolver(; pde_weight = 20.0, smoothness = 1.0e-6, linsolve = UMFPACKFactorization()),
        prob,
    )
    @test norm(point_matrix(fit_lu(p) for p in heldout) - pred_B) / norm(exp_B) < 1.0e-10
end

@testset "Input validation" begin
    pts = [0.6 -0.2; 1.0 0.0; 1.4 0.2]
    B = [0.1 0.2 0.3; 0.0 0.2 0.1; -0.1 0.2 -0.2]
    dom = (0.5, 1.5, -0.5, 0.5)
    @test_throws ArgumentError FluxGrid2D((0.0, 1.5, -0.5, 0.5); geometry = :axisymmetric)
    @test_throws ArgumentError FluxGrid2D(dom; geometry = :invalid)
    @test_throws ArgumentError FluxGrid2D(dom; grid_size = (3, 9))
    @test_throws ArgumentError GradShafranovModel(; pressure_degree = 0)
    @test_throws ArgumentError GradShafranovModel(; axial_degree = -2)
    @test_throws ArgumentError ODILSolver(; pde_weight = -1.0)
    @test_throws ArgumentError ODILSolver(; levels = 0)
    @test_throws ArgumentError FieldObservations(pts, B[:, 1:2])
    @test_throws ArgumentError FieldObservations(pts, B; uncertainties = fill(-1.0, size(B)))
    @test_throws ArgumentError DirectionalObservations(pts, repeat([2.0 0.0 0.0], 3, 1), [1.0, 2.0, 3.0])
    @test_throws ArgumentError ODILProblem(FluxGrid2D(dom), VacuumModel(), ())
    @test_throws ArgumentError solve(
        ODILSolver(),
        ODILProblem(FluxGrid2D(dom), VacuumModel(), CurrentObservations(pts, B)),
    )
end

end # module test_odil
