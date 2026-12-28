using Magnetostatics
using StaticArrays
using LinearAlgebra
using Printf

point_matrix(points) = [p[k] for p in vec(collect(points)), k in 1:3]

function rotation_matrix(axis::SVector{3, Float64}, angle::Float64)
    k = normalize(axis)
    c, s = cos(angle), sin(angle)
    K = @SMatrix [
        0.0 -k[3] k[2];
        k[3] 0.0 -k[1];
        -k[2] k[1] 0.0
    ]
    return I + s * K + (1 - c) * (K * K)
end

function rotated_field(base, R)
    return pos -> R * base(R' * pos)
end

function regular_probes(dom, n)
    xs = range(dom[1], dom[2]; length = n)
    ys = range(dom[3], dom[4]; length = n)
    zs = range(dom[5], dom[6]; length = n)
    pts = Matrix{Float64}(undef, n^3, 3)
    idx = 0
    for z in zs, y in ys, x in xs
        idx += 1
        pts[idx, 1] = x
        pts[idx, 2] = y
        pts[idx, 3] = z
    end
    return pts
end

function eval_bench(field, heldout, n_rep = 200)
    acc = 0.0
    for p in heldout
        acc += field(p)[1]
    end
    t0 = time_ns()
    for _ in 1:n_rep, p in heldout
        acc += field(p)[1]
    end
    dt_ns = (time_ns() - t0) / (n_rep * length(heldout))
    return dt_ns, acc
end

function report_row(name, fit, truth_B, truth_J, heldout, fit_ms)
    exp_B = point_matrix(truth_B(p) for p in heldout)
    pred_B = point_matrix(fit(p) for p in heldout)
    rel_B = norm(pred_B - exp_B) / norm(exp_B)
    rel_J = if truth_J === nothing
        NaN
    else
        exp_J = point_matrix(truth_J(p) for p in heldout)
        pred_J = point_matrix(current_density(fit, p) for p in heldout)
        norm(exp_J) > 0 ? norm(pred_J - exp_J) / norm(exp_J) : norm(pred_J)
    end
    eval_ns, _ = eval_bench(fit, heldout)
    return @printf(
        "%-30s %10.3e %10.3e %10.2f %10.1f\n",
        name, rel_B, rel_J, fit_ms, eval_ns
    )
end

dom = (-0.5, 0.5, -0.5, 0.5, -0.5, 0.5)
pts = regular_probes(dom, 5)
heldout = [
    SVector(x, y, z)
        for x in (-0.31, 0.09, 0.29), y in (-0.27, 0.13, 0.33), z in (-0.35, 0.03, 0.28)
]
R_rot = rotation_matrix(SA[1.0, 2.0, -1.0], 0.65)

println("=== 3D ODIL vs reconstruct_field_3d Benchmark ===")
@printf("%-30s %10s %10s %10s %10s\n", "Case", "rel_B", "rel_J", "fit_ms", "eval_ns")

# 1. Vacuum Dipole + CurrentLoop
dip_loop = Dipole(SA[2.0e3, -1.0e3, 3.0e3], SA[0.1, -0.2, 1.8]) +
    CurrentLoopAnalytic(
    CurrentLoop(0.8, 1.5e3, SA[0.0, 0.0, -1.6], SA[0.2, -0.1, 1.0])
)
B_vac = point_matrix(dip_loop(SVector{3}(r)) for r in eachrow(pts))
for (label, fn) in (
        (
            "Dipole+Loop RBF curl_free",
            () -> reconstruct_field_3d(
                pts, B_vac; domain = dom, model = :curl_free, length_scale = 0.55
            ),
        ),
        (
            "Dipole+Loop ODIL Phi 11^3",
            () -> solve(
                ODILSolver(; levels = 2, pde_weight = 20.0, smoothness = 1.0e-6),
                ODILProblem(
                    ScalarPotentialGrid3D(dom; grid_size = (11, 11, 11)),
                    VacuumModel(),
                    FieldObservations(pts, B_vac),
                ),
            ),
        ),
        (
            "Dipole+Loop ODIL A 9^3 vac",
            () -> solve(
                ODILSolver(; levels = 2, pde_weight = 15.0, smoothness = 1.0e-5),
                ODILProblem(
                    VectorPotentialGrid3D(dom; grid_size = (9, 9, 9)),
                    VacuumModel(),
                    FieldObservations(pts, B_vac),
                ),
            ),
        ),
    )
    fn() # warmup
    t0 = time_ns()
    fit = fn()
    fit_ms = (time_ns() - t0) / 1.0e6
    report_row(label, fit, dip_loop, nothing, heldout, fit_ms)
end

# 2. Rotated TaylorState (LFFF)
ts_base = TaylorState(1.0, 1.2)
ts_B = rotated_field(ts_base, R_rot)
ts_J = rotated_field(p -> current_density(ts_base, p), R_rot)
B_ts = point_matrix(ts_B(SVector{3}(r)) for r in eachrow(pts))
for (label, fn) in (
        (
            "Taylor RBF div_free",
            () -> reconstruct_field_3d(
                pts, B_ts; domain = dom, model = :div_free, length_scale = 0.55
            ),
        ),
        (
            "Taylor ODIL A 9^3 kinematic",
            () -> solve(
                ODILSolver(; levels = 2, pde_weight = 10.0, smoothness = 1.0e-5),
                ODILProblem(
                    VectorPotentialGrid3D(dom; grid_size = (9, 9, 9)),
                    FieldObservations(pts, B_ts),
                ),
            ),
        ),
        (
            "Taylor ODIL A 9^3 LFFF free",
            () -> solve(
                ODILSolver(; levels = 2, pde_weight = 10.0, smoothness = 1.0e-5),
                ODILProblem(
                    VectorPotentialGrid3D(dom; grid_size = (9, 9, 9)),
                    ForceFreeModel(; alpha = :free),
                    FieldObservations(pts, B_ts),
                ),
            ),
        ),
    )
    fn()
    t0 = time_ns()
    fit = fn()
    fit_ms = (time_ns() - t0) / 1.0e6
    report_row(label, fit, ts_B, ts_J, heldout, fit_ms)
end

# 3. Rotated GoldHoyleFluxTube (NLFFF)
gh_base = GoldHoyleFluxTube(1.0, 0.8)
gh_B = rotated_field(gh_base, R_rot)
gh_J = rotated_field(p -> current_density(gh_base, p), R_rot)
B_gh = point_matrix(gh_B(SVector{3}(r)) for r in eachrow(pts))
for (label, fn) in (
        (
            "GoldHoyle RBF div_free",
            () -> reconstruct_field_3d(
                pts, B_gh; domain = dom, model = :div_free, length_scale = 0.55
            ),
        ),
        (
            "GoldHoyle ODIL A 9^3 NLFFF",
            () -> solve(
                ODILSolver(; levels = 2, pde_weight = 10.0, smoothness = 1.0e-5),
                ODILProblem(
                    VectorPotentialGrid3D(dom; grid_size = (9, 9, 9)),
                    ForceFreeModel(),
                    FieldObservations(pts, B_gh),
                ),
            ),
        ),
    )
    fn()
    t0 = time_ns()
    fit = fn()
    fit_ms = (time_ns() - t0) / 1.0e6
    report_row(label, fit, gh_B, gh_J, heldout, fit_ms)
end
