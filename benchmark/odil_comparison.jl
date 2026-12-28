using BenchmarkTools
using Magnetostatics
using StaticArrays
using LinearAlgebra
using Printf

point_matrix(points) = [p[k] for p in vec(collect(points)), k in 1:3]

function rel_err(pred, truth)
    return norm(pred - truth) / max(norm(truth), eps())
end

function run_planar_comparison()
    println("=== Scenario 1: Planar FadeevIsland ===")
    B0, L, eps_i, guide, offset = 20.0e-9, 1.0e6, 0.3, 5.0e-9, 0.2e6
    island = FadeevIsland(B0, L, L, eps_i)
    truth(p) = let f = island(SVector(p[1] + π * L, 0.0, p[2] + offset))
        SVector(f[1], f[3], guide)
    end
    press(p) = begin
        f = cosh((p[2] + offset) / L) - eps_i * cos(p[1] / L)
        0.1e-9 + B0^2 * (1 - eps_i^2) / (2 * Magnetostatics.μ₀ * f^2)
    end
    curr_z(p) = begin
        f = cosh((p[2] + offset) / L) - eps_i * cos(p[1] / L)
        B0 * (1 - eps_i^2) / (Magnetostatics.μ₀ * L * f^2)
    end

    times = collect(range(-40.0, 40.0; length = 121))
    positions = [SVector(50.0e3 * t, 0.0, 0.0) for t in times]
    p_obs = [press(p) for p in positions]
    @printf(
        "%-26s | %-9s | %-9s | %-9s | %-10s | %-8s | %-8s\n",
        "Case / Solver", "rel_B", "rel_p", "rel_J", "gs_res", "fit_ms", "eval_ns"
    )
    println("-"^95)

    for (strip_lbl, y_half) in (("narrow ±0.3L", 0.3e6), ("wide ±0.6L", 0.6e6)),
            noise in (0.0, 0.02e-9)
        observed = point_matrix(truth(p) for p in positions)
        observed .+= noise .* reshape(sin.(1:length(observed)), size(observed))
        ys = collect(range(-y_half, y_half; length = 61))
        heldout = [
            SVector(x, y, 0.0) for x in range(-1.7e6, 1.7e6; length = 15),
                y in (-0.8 * y_half, -0.4 * y_half, 0.4 * y_half, 0.8 * y_half)
        ]
        exp_B = point_matrix(truth(p) for p in heldout)
        exp_p = [press(p) for p in heldout]
        exp_J = point_matrix(SVector(0.0, 0.0, curr_z(p)) for p in heldout)
        pt0 = SVector(0.2e6, 0.1e6, 0.0)
        n_lbl = noise == 0.0 ? "clean" : "noisy"

        gsr_kw = (;
            crossing_velocity = SVector(50.0e3, 0.0, 0.0),
            invariant_axis = SVector(0.0, 0.0, 1.0),
            y = ys, spatial_degree = 10, pressure_degree = 6, axial_degree = 0,
        )
        f_gsr = reconstruct_grad_shafranov(times, observed, p_obs; gsr_kw...)
        t_fit = @belapsed reconstruct_grad_shafranov(
            $times, $observed, $p_obs; $gsr_kw...
        ) samples = 3 evals = 1
        t_ev = @belapsed $f_gsr($pt0) seconds = 0.1
        @printf(
            "%-26s | %9.3e | %9.3e | %9.3e | %10.3e | %8.2f | %8.1f\n",
            "GSR $strip_lbl $n_lbl",
            rel_err(point_matrix(f_gsr(p) for p in heldout), exp_B),
            rel_err([thermal_pressure(f_gsr, p) for p in heldout], exp_p),
            rel_err(point_matrix(current_density(f_gsr, p) for p in heldout), exp_J),
            f_gsr.diagnostics.gs_residual_rms, 1.0e3 * t_fit, 1.0e9 * t_ev
        )

        prob_odil = ODILProblem(
            times, observed, p_obs;
            crossing_velocity = SVector(50.0e3, 0.0, 0.0),
            invariant_axis = SVector(0.0, 0.0, 1.0),
            y = ys, nx = 49, ny = 33, pressure_degree = 5, axial_degree = 0,
        )
        solv_odil = ODILSolver(;
            pde_weight = 10.0,
            smoothness = noise == 0.0 ? 1.0e-6 : 1.0e-5,
            profile_regularization = 1.0e-8,
        )
        f_odil = solve(solv_odil, prob_odil)
        t_fit = @belapsed solve($solv_odil, $prob_odil) samples = 3 evals = 1
        t_ev = @belapsed $f_odil($pt0) seconds = 0.1
        @printf(
            "%-26s | %9.3e | %9.3e | %9.3e | %10.3e | %8.2f | %8.1f\n",
            "ODIL $strip_lbl $n_lbl",
            rel_err(point_matrix(f_odil(p) for p in heldout), exp_B),
            rel_err([thermal_pressure(f_odil, p) for p in heldout], exp_p),
            rel_err(point_matrix(current_density(f_odil, p) for p in heldout), exp_J),
            f_odil.diagnostics.pde_residual_rms, 1.0e3 * t_fit, 1.0e9 * t_ev
        )
    end

    y_half = 0.6e6
    xs_t = range(-2.0e6, 2.0e6; length = 41)
    pts_2t = reduce(vcat, [reshape([x, y], 1, 2) for x in xs_t for y in (-0.2e6, 0.2e6)])
    B_2t = point_matrix(truth(SVector(r[1], r[2], 0.0)) for r in eachrow(pts_2t))
    p_2t = [press(SVector(r[1], r[2], 0.0)) for r in eachrow(pts_2t)]
    heldout = [
        SVector(x, y, 0.0) for x in range(-1.7e6, 1.7e6; length = 15),
            y in (-0.8 * y_half, -0.4 * y_half, 0.4 * y_half, 0.8 * y_half)
    ]
    exp_B = point_matrix(truth(p) for p in heldout)
    exp_p = [press(p) for p in heldout]
    exp_J = point_matrix(SVector(0.0, 0.0, curr_z(p)) for p in heldout)
    prob_2t = ODILProblem(
        FluxGrid2D((-2.0e6, 2.0e6, -y_half, y_half); grid_size = (49, 33), geometry = :planar),
        GradShafranovModel(; pressure_degree = 5, axial_degree = 0),
        (FieldObservations(pts_2t, B_2t), PressureObservations(pts_2t, p_2t)),
    )
    solv_2t = ODILSolver(; pde_weight = 10.0, smoothness = 1.0e-6, profile_regularization = 1.0e-8)
    f_2t = solve(solv_2t, prob_2t)
    t_fit = @belapsed solve($solv_2t, $prob_2t) samples = 3 evals = 1
    t_ev = @belapsed $f_2t($(SVector(0.2e6, 0.1e6, 0.0))) seconds = 0.1
    @printf(
        "%-26s | %9.3e | %9.3e | %9.3e | %10.3e | %8.2f | %8.1f\n",
        "ODIL 2-track ±0.6L clean",
        rel_err(point_matrix(f_2t(p) for p in heldout), exp_B),
        rel_err([thermal_pressure(f_2t, p) for p in heldout], exp_p),
        rel_err(point_matrix(current_density(f_2t, p) for p in heldout), exp_J),
        f_2t.diagnostics.pde_residual_rms, 1.0e3 * t_fit, 1.0e9 * t_ev
    )
    return println()
end

function run_solovev_comparison()
    println("=== Scenario 2: Axisymmetric SolovevEquilibrium ===")
    eq = SolovevEquilibrium(2.0, 1.5, 1.5, 1.2)
    dom = (0.85, 2.05, -0.65, 0.65)
    pts_rz = reduce(
        vcat,
        [reshape([R, Z], 1, 2) for R in range(0.9, 2.0; length = 6) for Z in range(-0.6, 0.6; length = 5)],
    )
    heldout = [
        SVector(R, 0.0, Z) for R in range(0.95, 1.95; length = 7)
            for Z in range(-0.5, 0.5; length = 6)
    ]
    exp_B = point_matrix(eq(p) for p in heldout)
    exp_J = point_matrix(current_density(eq, p) for p in heldout)
    pt0 = SVector(1.3, 0.15, 0.1)
    el_pts = reduce(
        vcat,
        [reshape([R, Z], 1, 2) for R in range(1.0, 1.9; length = 5) for Z in range(-0.45, 0.45; length = 5)],
    )
    state = FluxGrid2D(dom; grid_size = (33, 33), geometry = :axisymmetric)
    phys = GradShafranovModel(; pressure_degree = 2, axial_degree = 1)

    @printf(
        "%-28s | %-9s | %-9s | %-9s | %-8s | %-8s\n",
        "Case / Solver", "rel_B", "rel_J", "O_pt_err", "fit_ms", "eval_ns"
    )
    println("-"^85)

    for noise in (0.0, 1.0e-3)
        B_rz = point_matrix(eq(SVector(r[1], 0.0, r[2])) for r in eachrow(pts_rz))
        B_rz .+= noise .* reshape(sin.(1:length(B_rz)), size(B_rz))
        n_lbl = noise == 0.0 ? "clean" : "noisy"

        kw_w = (;
            domain = dom, length_scale = 0.65, kernel = :wendland_c2,
            regularization = noise == 0.0 ? 1.0e-12 : 1.0e-6,
            uncertainties = fill(max(noise, 1.0e-6), size(B_rz)),
        )
        kw_g = (;
            domain = dom, length_scale = 0.65, kernel = :gaussian,
            regularization = noise == 0.0 ? 1.0e-12 : 1.0e-6,
            uncertainties = fill(max(noise, 1.0e-6), size(B_rz)),
        )
        kw_el = (;
            domain = dom, length_scale = 0.65, kernel = :wendland_c2,
            current_element_positions = el_pts,
            regularization = noise == 0.0 ? 1.0e-12 : 1.0e-6,
            uncertainties = fill(max(noise, 1.0e-6), size(B_rz)),
        )
        for (lbl, kw) in (
                ("Axi Wendland $n_lbl", kw_w),
                ("Axi Gaussian $n_lbl", kw_g),
                ("Axi CurrElem $n_lbl", kw_el),
            )
            f = reconstruct_axisymmetric_field(pts_rz, B_rz; kw...)
            t_fit = @belapsed reconstruct_axisymmetric_field(
                $pts_rz, $B_rz; $kw...
            ) samples = 3 evals = 1
            t_ev = @belapsed $f($pt0) seconds = 0.1
            rb = rel_err(point_matrix(f(p) for p in heldout), exp_B)
            rj = rel_err(point_matrix(current_density(f, p) for p in heldout), exp_J)
            cp = locate_poloidal_critical_point(f, (1.45, 0.05); bounds = dom)
            oerr = cp.status === :converged ? hypot(cp.R - eq.R0, cp.Z) : NaN
            @printf(
                "%-28s | %9.3e | %9.3e | %9.3e | %8.2f | %8.1f\n",
                lbl, rb, rj, oerr, 1.0e3 * t_fit, 1.0e9 * t_ev
            )
        end

        unc = noise == 0.0 ? nothing : fill(noise, size(B_rz))
        prob = ODILProblem(state, phys, FieldObservations(pts_rz, B_rz; uncertainties = unc))
        solv = ODILSolver(;
            pde_weight = 20.0,
            smoothness = noise == 0.0 ? 1.0e-5 : 1.0e-4,
            profile_regularization = 1.0e-8,
        )
        f = solve(solv, prob)
        t_fit = @belapsed solve($solv, $prob) samples = 3 evals = 1
        t_ev = @belapsed $f($pt0) seconds = 0.1
        rb = rel_err(point_matrix(f(p) for p in heldout), exp_B)
        rj = rel_err(point_matrix(current_density(f, p) for p in heldout), exp_J)
        cp = locate_poloidal_critical_point(f, (1.45, 0.05); bounds = dom)
        oerr = cp.status === :converged ? hypot(cp.R - eq.R0, cp.Z) : NaN
        @printf(
            "%-28s | %9.3e | %9.3e | %9.3e | %8.2f | %8.1f\n",
            "ODIL GS (33x33) $n_lbl", rb, rj, oerr, 1.0e3 * t_fit, 1.0e9 * t_ev
        )
    end
    return println()
end

function run_flare_comparison()
    println("=== Scenario 3: Axisymmetric FLARECoils (vacuum X-point) ===")
    flare = FLARECoils(; I_pf = 40.0e3, I_ef = 10.0e3, B_guide = 0.015)
    dom = (0.45, 1.25, -0.28, 0.28)
    pts_rz = reduce(
        vcat,
        [reshape([R, Z], 1, 2) for R in range(0.48, 1.22; length = 6) for Z in range(-0.25, 0.25; length = 5)],
    )
    B_rz = point_matrix(flare(SVector(r[1], 0.0, r[2])) for r in eachrow(pts_rz))
    heldout = [
        SVector(R, 0.0, Z) for R in range(0.52, 1.18; length = 7)
            for Z in range(-0.22, 0.22; length = 5)
    ]
    exp_B = point_matrix(flare(p) for p in heldout)
    cp_true = locate_poloidal_critical_point(flare, (0.75, 0.0); bounds = dom)
    pt0 = SVector(0.82, 0.0, 0.13)

    fil_pts = reduce(
        vcat,
        [
            reshape([R, Z], 1, 2) for (R, Z) in vcat(
                    [(R, -0.38) for R in range(0.4, 1.3; length = 7)],
                    [(R, 0.38) for R in range(0.4, 1.3; length = 7)],
                    [(0.35, Z) for Z in range(-0.3, 0.3; length = 5)],
                    [(1.35, Z) for Z in range(-0.3, 0.3; length = 5)],
                )
        ],
    )

    @printf(
        "%-26s | %-9s | %-9s | %-8s | %-8s\n",
        "Solver", "rel_B", "X_pt_err", "fit_ms", "eval_ns"
    )
    println("-"^72)

    for (lbl, kw) in (
            (
                "Axi Wendland RBF",
                (; domain = dom, length_scale = 0.35, regularization = 1.0e-12),
            ),
            (
                "Axi Filaments",
                (;
                    domain = dom, length_scale = 0.35, regularization = 1.0e-12,
                    filament_positions = fil_pts,
                ),
            ),
        )
        f = reconstruct_axisymmetric_field(pts_rz, B_rz; kw...)
        t_fit = @belapsed reconstruct_axisymmetric_field(
            $pts_rz, $B_rz; $kw...
        ) samples = 3 evals = 1
        t_ev = @belapsed $f($pt0) seconds = 0.1
        rb = rel_err(point_matrix(f(p) for p in heldout), exp_B)
        cp = locate_poloidal_critical_point(f, (0.75, 0.0); bounds = dom)
        xerr = cp.status === :converged ? hypot(cp.R - cp_true.R, cp.Z - cp_true.Z) : NaN
        @printf("%-26s | %9.3e | %9.3e | %8.2f | %8.1f\n", lbl, rb, xerr, 1.0e3 * t_fit, 1.0e9 * t_ev)
    end

    prob = ODILProblem(
        FluxGrid2D(dom; grid_size = (33, 25), geometry = :axisymmetric),
        VacuumModel(),
        FieldObservations(pts_rz, B_rz),
    )
    solv = ODILSolver(; pde_weight = 20.0, smoothness = 1.0e-6)
    f = solve(solv, prob)
    t_fit = @belapsed solve($solv, $prob) samples = 3 evals = 1
    t_ev = @belapsed $f($pt0) seconds = 0.1
    rb = rel_err(point_matrix(f(p) for p in heldout), exp_B)
    cp = locate_poloidal_critical_point(f, (0.75, 0.0); bounds = dom)
    xerr = cp.status === :converged ? hypot(cp.R - cp_true.R, cp.Z - cp_true.Z) : NaN
    @printf(
        "%-26s | %9.3e | %9.3e | %8.2f | %8.1f\n",
        "ODIL Vacuum (33x25)", rb, xerr, 1.0e3 * t_fit, 1.0e9 * t_ev
    )
    return println()
end

function run_grid_scaling()
    println("=== Scenario 4: ODIL Grid-Resolution Scaling (SolovevEquilibrium) ===")
    eq = SolovevEquilibrium(2.0, 1.5, 1.5, 1.2)
    dom = (0.85, 2.05, -0.65, 0.65)
    pts_rz = reduce(
        vcat,
        [reshape([R, Z], 1, 2) for R in range(0.9, 2.0; length = 6) for Z in range(-0.6, 0.6; length = 5)],
    )
    B_rz = point_matrix(eq(SVector(r[1], 0.0, r[2])) for r in eachrow(pts_rz))
    heldout = [
        SVector(R, 0.0, Z) for R in range(0.95, 1.95; length = 7)
            for Z in range(-0.5, 0.5; length = 6)
    ]
    exp_B = point_matrix(eq(p) for p in heldout)
    exp_J = point_matrix(current_density(eq, p) for p in heldout)
    pt0 = SVector(1.3, 0.15, 0.1)
    phys = GradShafranovModel(; pressure_degree = 2, axial_degree = 1)
    solv = ODILSolver(; pde_weight = 20.0, smoothness = 1.0e-5, profile_regularization = 1.0e-8)

    @printf(
        "%-12s | %-9s | %-9s | %-10s | %-12s | %-8s | %-8s\n",
        "Grid", "rel_B", "rel_J", "pde_res", "lvl_iters", "fit_ms", "eval_ns"
    )
    println("-"^84)
    for gs in ((25, 25), (49, 49), (97, 97))
        prob = ODILProblem(
            FluxGrid2D(dom; grid_size = gs, geometry = :axisymmetric),
            phys,
            FieldObservations(pts_rz, B_rz),
        )
        f = solve(solv, prob)
        t_fit = @belapsed solve($solv, $prob) samples = 3 evals = 1
        t_ev = @belapsed $f($pt0) seconds = 0.1
        @printf(
            "%-12s | %9.3e | %9.3e | %10.3e | %-12s | %8.2f | %8.1f\n",
            "$(gs[1])x$(gs[2])",
            rel_err(point_matrix(f(p) for p in heldout), exp_B),
            rel_err(point_matrix(current_density(f, p) for p in heldout), exp_J),
            f.diagnostics.pde_residual_rms,
            string(f.diagnostics.level_iterations),
            1.0e3 * t_fit, 1.0e9 * t_ev
        )
    end
    return
end

run_planar_comparison()
run_solovev_comparison()
run_flare_comparison()
run_grid_scaling()
