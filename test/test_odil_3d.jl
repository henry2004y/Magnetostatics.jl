module test_odil_3d

using Test
using Magnetostatics
using StaticArrays
using LinearAlgebra
using SparseArrays
using LinearSolve: UMFPACKFactorization

point_matrix(points) = [p[k] for p in vec(collect(points)), k in 1:3]

struct _TinyMFNonlinearCtx
    n_res::Int
    n_unknowns::Int
end

Magnetostatics._odil_use_matrix_free(::_TinyMFNonlinearCtx) = true
Magnetostatics._odil_is_linear(::_TinyMFNonlinearCtx) = false

function Magnetostatics._odil_eval_residual!(
        r::Vector{Float64}, z::Vector{Float64}, ::_TinyMFNonlinearCtx
    )
    r[1] = z[1]^2 - 1.0
    r[2] = z[2] - 0.5
    return r
end

function Magnetostatics._odil_eval_residual_and_jacobian!(
        r::Vector{Float64}, z::Vector{Float64}, ctx::_TinyMFNonlinearCtx
    )
    Magnetostatics._odil_eval_residual!(r, z, ctx)
    return r, sparse([1, 2], [1, 2], [2.0 * z[1], 1.0], 2, 2)
end

struct _TinyLinearFallbackCtx
    n_res::Int
    n_unknowns::Int
    A::SparseMatrixCSC{Float64, Int}
    b::Vector{Float64}
end

Magnetostatics._odil_is_linear(::_TinyLinearFallbackCtx) = true

function Magnetostatics._odil_eval_residual!(
        r::Vector{Float64}, z::Vector{Float64}, ctx::_TinyLinearFallbackCtx
    )
    mul!(r, ctx.A, z)
    r .-= ctx.b
    return r
end

function Magnetostatics._odil_eval_residual_and_jacobian!(
        r::Vector{Float64}, z::Vector{Float64}, ctx::_TinyLinearFallbackCtx
    )
    Magnetostatics._odil_eval_residual!(r, z, ctx)
    return r, ctx.A
end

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

function rotated_field(base, R, origin = SA[0.0, 0.0, 0.0])
    return pos -> R * base(R' * (pos - origin))
end

function fd_jacobian(ctx, z; h = 1.0e-7)
    r0 = zeros(ctx.n_res)
    _, J_an = Magnetostatics._odil_eval_residual_and_jacobian!(r0, z, ctx)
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
    return Matrix(J_an), J_fd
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

@testset "3D not-a-knot cubic B-spline and prolongation" begin
    xs = range(-1.1, 0.7; length = 7)
    ys = range(0.2, 1.4; length = 6)
    zs = range(-0.5, 0.9; length = 7)
    P(x, y, z) = 0.4 + 1.1x - 0.6y + 0.8z +
        0.3x^2 - 0.2y^2 + 0.5z^2 + 0.4x * y - 0.3x * z + 0.2y * z +
        0.15x^3 - 0.1y^3 + 0.12z^3 - 0.08x^2 * y + 0.06y^2 * z + 0.09x * z^2
    Px(x, y, z) = 1.1 + 0.6x + 0.4y - 0.3z + 0.45x^2 - 0.16x * y + 0.09z^2
    Py(x, y, z) = -0.6 - 0.4y + 0.4x + 0.2z - 0.3y^2 - 0.08x^2 + 0.12y * z
    Pz(x, y, z) = 0.8 + 1.0z - 0.3x + 0.2y + 0.36z^2 + 0.06y^2 + 0.18x * z
    Pxx(x, y, z) = 0.6 + 0.9x - 0.16y
    Pyy(x, y, z) = -0.4 - 0.6y + 0.12z
    Pzz(x, y, z) = 1.0 + 0.72z + 0.18x
    Pxy(x, y, z) = 0.4 - 0.16x
    Pxz(x, y, z) = -0.3 + 0.18z
    Pyz(x, y, z) = 0.2 + 0.12y

    arr = [P(x, y, z) for x in xs, y in ys, z in zs]
    coeffs = Magnetostatics._fit_bspline_3d(arr)
    for x in (-1.1, -0.35, 0.7), y in (0.2, 0.83, 1.4), z in (-0.5, 0.27, 0.9)
        v, dx, dy, dz = Magnetostatics._eval_bspline_3d_grad(coeffs, xs, ys, zs, x, y, z)
        @test v ≈ P(x, y, z) atol = 1.0e-12
        @test dx ≈ Px(x, y, z) atol = 1.0e-11
        @test dy ≈ Py(x, y, z) atol = 1.0e-11
        @test dz ≈ Pz(x, y, z) atol = 1.0e-11
        hvals = Magnetostatics._eval_bspline_3d_hess(coeffs, xs, ys, zs, x, y, z)
        @test hvals[1] ≈ P(x, y, z) atol = 1.0e-12
        @test hvals[5] ≈ Pxx(x, y, z) atol = 1.0e-10
        @test hvals[6] ≈ Pyy(x, y, z) atol = 1.0e-10
        @test hvals[7] ≈ Pzz(x, y, z) atol = 1.0e-10
        @test hvals[8] ≈ Pxy(x, y, z) atol = 1.0e-10
        @test hvals[9] ≈ Pxz(x, y, z) atol = 1.0e-10
        @test hvals[10] ≈ Pyz(x, y, z) atol = 1.0e-10
    end

    # Trilinear prolongation is exact on trilinear polynomials
    L(x, y, z) = 1.0 + 2.0x - 1.5y + 0.7z + 0.3x * y - 0.2y * z + 0.4x * z
    xs_f = range(-1.1, 0.7; length = 11)
    ys_f = range(0.2, 1.4; length = 9)
    zs_f = range(-0.5, 0.9; length = 10)
    f_c = [L(x, y, z) for x in xs, y in ys, z in zs]
    f_f = Magnetostatics._prolongate_grid_3d(f_c, xs, ys, zs, xs_f, ys_f, zs_f)
    @test f_f ≈ [L(x, y, z) for x in xs_f, y in ys_f, z in zs_f] atol = 1.0e-12
end

@testset "Boundary 3D curl-curl stencils" begin
    xs = range(-0.6, 0.6; length = 5)
    ys = range(-0.4, 0.8; length = 5)
    zs = range(0.0, 1.0; length = 5)
    n1, n2, n3 = length(xs), length(ys), length(zs)
    n_nodes = n1 * n2 * n3

    Ax(x, y, z) = y^2 + z^2 + 0.5x * y - 0.3x * z + 0.2x^2 * y
    Ay(x, y, z) = x^2 + z^2 + 0.4y * z - 0.2x * y + 0.1y^2 * z
    Az(x, y, z) = x^2 + y^2 + 0.6x * z - 0.1y * z + 0.15x * z^2
    # Exact curl(curl(A)) = ∇(∇·A) - ∇²A
    cc_ex(x, y, z) = SVector(
        -(2.0 + 2.0) + (-0.2) + (0.6 + 0.3 * z),
        (0.5 + 0.4 * x) - (2.0 + 2.0) + (-0.1),
        (-0.3) + (0.4 + 0.2 * y) - (2.0 + 2.0),
    )

    z_vec = zeros(3 * n_nodes)
    for k in 1:n3, j in 1:n2, i in 1:n1
        idx = Magnetostatics._odil_grid_idx_3d(i, j, k, n1, n2)
        z_vec[idx] = Ax(xs[i], ys[j], zs[k])
        z_vec[n_nodes + idx] = Ay(xs[i], ys[j], zs[k])
        z_vec[2 * n_nodes + idx] = Az(xs[i], ys[j], zs[k])
    end

    face_pts = (
        (-0.6, 0.2, 0.5),
        (0.6, 0.2, 0.5),
        (0.0, -0.4, 0.5),
        (0.0, 0.8, 0.5),
        (0.0, 0.2, 0.0),
        (0.0, 0.2, 1.0),
        (-0.6, -0.4, 0.0),
        (0.6, 0.8, 1.0),
    )
    for (x, y, z) in face_pts
        sts = Magnetostatics._curl_curl_stencils_3d(xs, ys, zs, x, y, z)
        got = SVector(ntuple(c -> Magnetostatics._eval_stencil(sts[c], z_vec), 3))
        @test got ≈ cc_ex(x, y, z) atol = 1.0e-10
    end
end

@testset "3D analytic Jacobians vs finite differences" begin
    dom = (-0.5, 0.5, -0.5, 0.5, -0.5, 0.5)
    pos = [-0.2 -0.1 0.3; 0.25 0.15 -0.2; 0.0 0.3 0.1]
    B_obs = [0.1 -0.2 0.8; -0.15 0.25 0.7; 0.05 NaN 0.75]
    dirs = point_matrix(
        (
            normalize(SA[1.0, 0.0, 0.0]),
            normalize(SA[0.3, -0.6, 0.7]),
            normalize(SA[0.0, 1.0, 0.0]),
        )
    )
    d_vals = [0.12, 0.45, -0.1]
    J_obs = [1.0e4 -2.0e4 3.0e4; 0.5e4 1.5e4 NaN; -1.0e4 2.0e4 0.5e4]
    solver = ODILSolver(; pde_weight = 2.0, smoothness = 1.0e-2)

    # ScalarPotentialGrid3D + VacuumModel
    sp_state = ScalarPotentialGrid3D(dom; grid_size = (5, 5, 5))
    sp_obs = (
        FieldObservations(pos, B_obs; uncertainties = fill(0.1, size(B_obs))),
        DirectionalObservations(pos, dirs, d_vals; uncertainties = fill(0.15, 3)),
    )
    sc_sp, z_sp, meta_sp = Magnetostatics._odil_prepare(
        sp_state, VacuumModel(), sp_obs, solver, nothing
    )
    ctx_sp = Magnetostatics._odil_build_level_ctx(
        sp_state, VacuumModel(), sp_obs, solver, sc_sp, meta_sp
    )
    z_sp_t = [0.1 * sin(0.5 * k) for k in 1:ctx_sp.n_unknowns]
    J_an, J_fd = fd_jacobian(ctx_sp, z_sp_t)
    @test isapprox(J_an, J_fd; rtol = 1.0e-6, atol = 1.0e-7)

    # VectorPotentialGrid3D across all physics modes
    vp_state = VectorPotentialGrid3D(dom; grid_size = (5, 5, 5))
    vp_obs = (
        FieldObservations(pos, B_obs; uncertainties = fill(0.1, size(B_obs))),
        DirectionalObservations(pos, dirs, d_vals; uncertainties = fill(0.15, 3)),
        CurrentObservations(pos, J_obs; uncertainties = fill(1.0e4, size(J_obs))),
    )
    for phys in (
            nothing,
            VacuumModel(),
            ForceFreeModel(; alpha = 1.2),
            ForceFreeModel(; alpha = :free),
            ForceFreeModel(),
        )
        sc_vp, _, meta_vp = Magnetostatics._odil_prepare(
            vp_state, phys, vp_obs, solver, nothing
        )
        ctx_vp = Magnetostatics._odil_build_level_ctx(
            vp_state, phys, vp_obs, solver, sc_vp, meta_vp
        )
        z_vp = [0.12 * sin(0.37 * k) for k in 1:ctx_vp.n_unknowns]
        J_an_v, J_fd_v = fd_jacobian(ctx_vp, z_vp)
        @test isapprox(J_an_v, J_fd_v; rtol = 1.0e-5, atol = 1.0e-6)
    end
end

@testset "ScalarPotentialGrid3D vacuum (Dipole + CurrentLoop)" begin
    dom = (-0.5, 0.5, -0.5, 0.5, -0.5, 0.5)
    truth = Dipole(SA[2.0e3, -1.0e3, 3.0e3], SA[0.1, -0.2, 1.8]) +
        CurrentLoopAnalytic(
        CurrentLoop(0.8, 1.5e3, SA[0.0, 0.0, -1.6], SA[0.2, -0.1, 1.0])
    )
    pts = regular_probes(dom, 5)
    B_obs = point_matrix(truth(SVector{3}(r)) for r in eachrow(pts))
    B_obs[2:7:end, 3] .= NaN
    # Boundary normal directional observations on ±z faces
    bdy_top = hcat(
        vec([x for x in range(-0.4, 0.4; length = 3), y in range(-0.4, 0.4; length = 3)]),
        vec([y for x in range(-0.4, 0.4; length = 3), y in range(-0.4, 0.4; length = 3)]),
        fill(0.5, 9),
    )
    n_top = repeat([0.0 0.0 1.0], 9, 1)
    bn_top = [truth(SVector{3}(r))[3] for r in eachrow(bdy_top)]
    obs = (
        FieldObservations(pts, B_obs),
        DirectionalObservations(bdy_top, n_top, bn_top),
    )

    state = ScalarPotentialGrid3D(dom; grid_size = (11, 11, 11))
    solver = ODILSolver(; levels = 2, pde_weight = 20.0, smoothness = 1.0e-6)
    fit = solve(solver, ODILProblem(state, VacuumModel(), obs))
    @test fit isa ScalarPotentialField3D
    @test fit.diagnostics.converged
    @test fit.diagnostics.directional_rms !== nothing

    heldout = [
        SVector(x, y, z)
            for x in (-0.33, 0.07, 0.31), y in (-0.28, 0.12, 0.35), z in (-0.36, 0.05, 0.29)
    ]
    exp_B = point_matrix(truth(p) for p in heldout)
    pred_B = point_matrix(fit(p) for p in heldout)
    @test norm(pred_B - exp_B) / norm(exp_B) < 0.015

    pt = SVector(0.11, -0.17, 0.23)
    @test isfinite(scalar_potential(fit, pt))
    @test current_density(fit, pt) == SA[0.0, 0.0, 0.0]
    JB = field_jacobian(fit, pt; h = 1.0e-5)
    @test abs(tr(JB)) < 1.0e-2 * norm(JB)
    @test norm(JB - JB') < 1.0e-9 * norm(JB)
    @test_throws DomainError fit(SA[0.7, 0.0, 0.0])

    # Custom LinearSolve backend
    fit_lu = solve(
        ODILSolver(; levels = 1, pde_weight = 20.0, smoothness = 1.0e-6, linsolve = UMFPACKFactorization()),
        ODILProblem(ScalarPotentialGrid3D(dom; grid_size = (9, 9, 9)), VacuumModel(), obs),
    )
    @test norm(point_matrix(fit_lu(p) for p in heldout) - exp_B) / norm(exp_B) < 0.02

    # Matrix-free Jacobi-PCG path (> 3000 unknowns: 15^3 = 3375)
    fit_pcg = solve(
        ODILSolver(;
            levels = 2,
            pde_weight = 20.0,
            smoothness = 1.0e-6,
            abstol = 1.0e-4,
            reltol = 1.0e-4,
            maxiters = 10,
        ),
        ODILProblem(
            ScalarPotentialGrid3D(dom; grid_size = (15, 15, 15)), VacuumModel(), obs
        ),
    )
    @test fit_pcg.diagnostics.converged
    @test norm(point_matrix(fit_pcg(p) for p in heldout) - exp_B) / norm(exp_B) < 0.02
end

@testset "VectorPotentialGrid3D vacuum, kinematic, and force-free" begin
    dom = (-0.5, 0.5, -0.5, 0.5, -0.5, 0.5)
    pts = regular_probes(dom, 5)
    heldout = [
        SVector(x, y, z)
            for x in (-0.31, 0.09, 0.29), y in (-0.27, 0.13, 0.33), z in (-0.35, 0.03, 0.28)
    ]

    # 1. Vacuum Dipole
    dip = Dipole(SA[2.0e3, -1.0e3, 3.0e3], SA[0.1, -0.2, 1.8])
    B_dip = point_matrix(dip(SVector{3}(r)) for r in eachrow(pts))
    fit_vac = solve(
        ODILSolver(; levels = 2, pde_weight = 15.0, smoothness = 1.0e-5),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (9, 9, 9)),
            VacuumModel(),
            FieldObservations(pts, B_dip),
        ),
    )
    @test fit_vac isa VectorPotentialField3D
    exp_d = point_matrix(dip(p) for p in heldout)
    pred_d = point_matrix(fit_vac(p) for p in heldout)
    @test norm(pred_d - exp_d) / norm(exp_d) < 0.02
    pt = SVector(0.11, -0.17, 0.23)
    B_fp, A_fp = field_and_potential(fit_vac, pt)
    @test B_fp ≈ fit_vac(pt)
    @test A_fp ≈ vector_potential(fit_vac, pt)
    @test abs(tr(field_jacobian(fit_vac, pt; h = 1.0e-5))) < 1.0e-9 * max(1.0, norm(B_fp))
    @test_throws DomainError fit_vac(SA[0.0, 0.8, 0.0])

    # 2. Kinematic (physics = nothing) with 3D Field + Directional + CurrentObservations
    hs = Dipole(SA[2.0e3, -1.0e3, 3.0e3], SA[0.1, -0.2, 1.8]) + 0.5 * HarrisSheet(1.0, 0.4)
    B_hs = point_matrix(hs(SVector{3}(r)) for r in eachrow(pts))
    J_hs = point_matrix(current_density(hs, SVector{3}(r)) for r in eachrow(pts))
    dirs = repeat([0.0 0.0 1.0], 9, 1)
    dpos = pts[1:9, :]
    dvals = [hs(SVector{3}(r))[3] for r in eachrow(dpos)]
    fit_kin = solve(
        ODILSolver(; levels = 2, pde_weight = 10.0, smoothness = 1.0e-5),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (9, 9, 9)),
            (
                FieldObservations(pts, B_hs),
                DirectionalObservations(dpos, dirs, dvals),
                CurrentObservations(pts, J_hs),
            ),
        ),
    )
    @test fit_kin.diagnostics.physics === :none
    @test fit_kin.diagnostics.pde_residual_rms === nothing
    @test fit_kin.diagnostics.current_rms !== nothing
    @test fit_kin.diagnostics.directional_rms !== nothing
    exp_hs = point_matrix(hs(p) for p in heldout)
    pred_hs = point_matrix(fit_kin(p) for p in heldout)
    @test norm(pred_hs - exp_hs) / norm(exp_hs) < 0.03
    exp_jhs = point_matrix(current_density(hs, p) for p in heldout)
    pred_jhs = point_matrix(current_density(fit_kin, p) for p in heldout)
    @test norm(pred_jhs - exp_jhs) / norm(exp_jhs) < 0.1
    @test abs(tr(field_jacobian(fit_kin, pt; h = 1.0e-5))) < 1.0e-9 * max(1.0, norm(hs(pt)))

    # 3. Linear Force-Free (fixed alpha and free alpha) on rotated TaylorState
    R_rot = rotation_matrix(SA[1.0, 2.0, -1.0], 0.65)
    alpha_true = 1.2
    ts_base = TaylorState(1.0, alpha_true)
    ts_B = rotated_field(ts_base, R_rot)
    ts_J = rotated_field(p -> current_density(ts_base, p), R_rot)
    B_ts = point_matrix(ts_B(SVector{3}(r)) for r in eachrow(pts))
    exp_ts = point_matrix(ts_B(p) for p in heldout)
    exp_jts = point_matrix(ts_J(p) for p in heldout)

    fit_lfff = solve(
        ODILSolver(; levels = 2, pde_weight = 10.0, smoothness = 1.0e-5),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (9, 9, 9)),
            ForceFreeModel(; alpha = alpha_true),
            FieldObservations(pts, B_ts),
        ),
    )
    @test fit_lfff.diagnostics.alpha ≈ alpha_true
    @test norm(point_matrix(fit_lfff(p) for p in heldout) - exp_ts) / norm(exp_ts) < 0.02
    @test norm(
        point_matrix(current_density(fit_lfff, p) for p in heldout) - exp_jts
    ) / norm(exp_jts) < 0.05

    fit_free = solve(
        ODILSolver(; levels = 2, pde_weight = 10.0, smoothness = 1.0e-5),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (9, 9, 9)),
            ForceFreeModel(; alpha = :free),
            FieldObservations(pts, B_ts),
        ),
    )
    @test fit_free.diagnostics.alpha ≈ alpha_true rtol = 0.03
    @test norm(point_matrix(fit_free(p) for p in heldout) - exp_ts) / norm(exp_ts) < 0.02

    # 4. Nonlinear Force-Free (NLFFF) on rotated GoldHoyleFluxTube
    gh_base = GoldHoyleFluxTube(1.0, 0.8)
    gh_B = rotated_field(gh_base, R_rot)
    gh_J = rotated_field(p -> current_density(gh_base, p), R_rot)
    B_gh = point_matrix(gh_B(SVector{3}(r)) for r in eachrow(pts))
    exp_gh = point_matrix(gh_B(p) for p in heldout)
    exp_jgh = point_matrix(gh_J(p) for p in heldout)
    fit_nlfff = solve(
        ODILSolver(; levels = 2, pde_weight = 10.0, smoothness = 1.0e-5),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (9, 9, 9)),
            ForceFreeModel(),
            FieldObservations(pts, B_gh),
        ),
    )
    pred_gh = point_matrix(fit_nlfff(p) for p in heldout)
    pred_jgh = point_matrix(current_density(fit_nlfff, p) for p in heldout)
    @test norm(pred_gh - exp_gh) / norm(exp_gh) < 0.03
    @test norm(pred_jgh - exp_jgh) / norm(exp_jgh) < 0.08
    misalign = [
        norm(cross(current_density(fit_nlfff, p), fit_nlfff(p))) /
            (norm(current_density(fit_nlfff, p)) * norm(fit_nlfff(p)))
            for p in heldout
    ]
    @test sum(misalign) / length(misalign) < 0.05

    # 5. CHOLMOD vs UMFPACK on 11^3 and matrix-free PCG on 13^3 (6591 unknowns > 6000)
    fit_lu = solve(
        ODILSolver(; levels = 1, pde_weight = 10.0, smoothness = 1.0e-5, linsolve = UMFPACKFactorization()),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (11, 11, 11)),
            VacuumModel(),
            FieldObservations(pts, B_dip),
        ),
    )
    fit_chol = solve(
        ODILSolver(; levels = 1, pde_weight = 10.0, smoothness = 1.0e-5),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (11, 11, 11)),
            VacuumModel(),
            FieldObservations(pts, B_dip),
        ),
    )
    pred_lu = point_matrix(fit_lu(p) for p in heldout)
    pred_chol = point_matrix(fit_chol(p) for p in heldout)
    @test norm(pred_chol - pred_lu) / norm(pred_lu) < 1.0e-8

    fit_pcg = solve(
        ODILSolver(;
            levels = 2,
            pde_weight = 10.0,
            smoothness = 1.0e-5,
            abstol = 1.0e-5,
            reltol = 1.0e-5,
            maxiters = 10,
        ),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (13, 13, 13)),
            VacuumModel(),
            FieldObservations(pts, B_dip),
        ),
    )
    @test fit_pcg.diagnostics.converged
    pred_pcg = point_matrix(fit_pcg(p) for p in heldout)
    @test norm(pred_pcg - exp_d) / norm(exp_d) < 0.02
end

@testset "3D warm-start, PCG defensive paths, and validation" begin
    dom = (-0.5, 0.5, -0.5, 0.5, -0.5, 0.5)
    pts = regular_probes(dom, 4)
    dip = Dipole(SA[2.0e3, -1.0e3, 3.0e3], SA[0.1, -0.2, 1.8])
    B_dip = point_matrix(dip(SVector{3}(r)) for r in eachrow(pts))

    # ScalarPotentialGrid3D warm-starts (3D array and callable)
    phi_arr = zeros(6, 6, 6)
    fit_sp_arr = solve(
        ODILSolver(; levels = 1),
        ODILProblem(
            ScalarPotentialGrid3D(dom; grid_size = (7, 7, 7)),
            VacuumModel(),
            FieldObservations(pts, B_dip);
            initial_state = (; potential = phi_arr, potential_offset = 0.0, potential_scale = 1.0),
        ),
    )
    @test fit_sp_arr isa ScalarPotentialField3D
    fit_sp_fn = solve(
        ODILSolver(; levels = 1),
        ODILProblem(
            ScalarPotentialGrid3D(dom; grid_size = (7, 7, 7)),
            VacuumModel(),
            FieldObservations(pts, B_dip);
            initial_state = (x, y, z) -> 0.0,
        ),
    )
    @test fit_sp_fn isa ScalarPotentialField3D

    # VectorPotentialGrid3D warm-starts (4D array and callable + custom scale/alpha)
    A_arr = zeros(3, 5, 5, 5)
    fit_vp_arr = solve(
        ODILSolver(; levels = 1),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (6, 6, 6)),
            ForceFreeModel(; alpha = :free),
            FieldObservations(pts, B_dip);
            initial_state = (; vector_potential = A_arr, scale = 1.0, alpha = 0.1),
        ),
    )
    @test fit_vp_arr isa VectorPotentialField3D
    fit_vp_fn = solve(
        ODILSolver(; levels = 1),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (6, 6, 6)),
            VacuumModel(),
            FieldObservations(pts, B_dip);
            initial_state = (x, y, z) -> SA[0.0, 0.0, 0.0],
        ),
    )
    @test fit_vp_fn isa VectorPotentialField3D

    # PCG 3-tuple (step, ok, reached_tol) and defensive paths
    J_id = sparse([1.0 0.0; 0.0 1.0])
    bufs = Magnetostatics._PCGBuffers{Float64}(2, 2)
    h_d = zeros(2)
    d = zeros(2)
    Magnetostatics._col_sq_norms!(h_d, d, J_id)
    x0, ok0, tol0 = Magnetostatics._solve_normal_eq_pcg!(bufs, J_id, zeros(2), h_d, d, 1.0e-6)
    @test ok0 && tol0 && iszero(x0)
    x_ok, ok_ok, tol_ok = Magnetostatics._solve_normal_eq_pcg!(
        bufs, J_id, [-1.0, 2.0], h_d, d, 0.0
    )
    @test ok_ok && tol_ok && x_ok ≈ [1.0, -2.0]
    _, ok_zero, tol_zero = Magnetostatics._solve_normal_eq_pcg!(
        bufs, sparse(Int[], Int[], Float64[], 2, 2), [1.0, 1.0], [0.0, 0.0], [0.0, 0.0], 0.0
    )
    @test !ok_zero && !tol_zero
    J_nan = sparse([1, 2], [1, 2], [NaN, 1.0], 2, 2)
    _, ok_nan, tol_nan = Magnetostatics._solve_normal_eq_pcg!(
        bufs, J_nan, [1.0, 1.0], [1.0, 1.0], [1.0, 1.0], 0.0
    )
    @test !ok_nan && !tol_nan
    # Partial step when maxiters is exhausted before reaching rtol
    J_ill = sparse([1.0 1.0; 0.0 1.0e-2])
    h_ill = zeros(2)
    d_ill = zeros(2)
    Magnetostatics._col_sq_norms!(h_ill, d_ill, J_ill)
    x_part, ok_part, tol_part = Magnetostatics._solve_normal_eq_pcg!(
        bufs, J_ill, [1.0, 2.0], h_ill, d_ill, 0.0; rtol = 1.0e-12, maxiters = 1
    )
    @test ok_part && !tol_part && all(isfinite, x_part)
    # Non-decreasing residual (maxiters = 0) reports failure
    _, ok_fail, tol_fail = Magnetostatics._solve_normal_eq_pcg!(
        bufs, J_id, [1.0, 1.0], h_d, d, 0.0; maxiters = 0
    )
    @test !ok_fail && !tol_fail

    # Nonlinear matrix-free PCG inside _solve_odil_lm
    z_nl, _, _, conv_nl, _ = Magnetostatics._solve_odil_lm(
        [2.0, 0.0],
        _TinyMFNonlinearCtx(2, 2);
        maxiters = 30,
        abstol = 1.0e-9,
        reltol = 1.0e-9,
    )
    @test conv_nl
    @test z_nl ≈ [1.0, 0.5] atol = 1.0e-7

    # Linear fast path checks undamped gradient and falls through to LM refinement
    A_wk = sparse([1, 2], [1, 2], [1.0, 1.0e-5], 2, 2)
    z_lin, _, _, conv_lin, iters_lin = Magnetostatics._solve_odil_lm(
        [0.0, 0.0],
        _TinyLinearFallbackCtx(2, 2, A_wk, [1.0, 1.0e-5]);
        maxiters = 20,
        abstol = 1.0e-12,
        reltol = 1.0e-12,
    )
    @test z_lin ≈ [1.0, 1.0] atol = 0.02
    @test iters_lin > 1

    # 2-arg vector observation constructor (covers ODILProblem vector forwarding)
    fit_vec2 = solve(
        ODILSolver(; levels = 1),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (5, 5, 5)),
            [FieldObservations(pts, B_dip)],
        ),
    )
    @test fit_vec2 isa VectorPotentialField3D

    # Normalization scale-invariance for ScalarPotentialGrid3D and VectorPotentialGrid3D
    pt_chk = SVector(0.11, -0.17, 0.23)
    sp_def = solve(
        ODILSolver(; levels = 1, pde_weight = 15.0, smoothness = 1.0e-5),
        ODILProblem(
            ScalarPotentialGrid3D(dom; grid_size = (7, 7, 7)),
            VacuumModel(),
            FieldObservations(pts, B_dip),
        ),
    )
    sp_sc = solve(
        ODILSolver(; levels = 1, pde_weight = 15.0, smoothness = 1.0e-5),
        ODILProblem(
            ScalarPotentialGrid3D(dom; grid_size = (7, 7, 7)),
            VacuumModel(),
            FieldObservations(pts, B_dip);
            initial_state = (; potential_scale = 100.0),
        ),
    )
    @test sp_sc(pt_chk) ≈ sp_def(pt_chk) rtol = 1.0e-5

    vp_def = solve(
        ODILSolver(; levels = 1, pde_weight = 10.0, smoothness = 1.0e-5),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (6, 6, 6)),
            VacuumModel(),
            FieldObservations(pts, B_dip),
        ),
    )
    vp_sc = solve(
        ODILSolver(; levels = 1, pde_weight = 10.0, smoothness = 1.0e-5),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (6, 6, 6)),
            VacuumModel(),
            FieldObservations(pts, B_dip);
            initial_state = (; scale = 100.0),
        ),
    )
    @test vp_sc(pt_chk) ≈ vp_def(pt_chk) rtol = 1.0e-6

    # Input validation
    @test_throws ArgumentError ScalarPotentialGrid3D((0.0, 1.0, 0.0, 1.0))
    @test_throws ArgumentError ScalarPotentialGrid3D(dom; grid_size = (4, 5, 5))
    @test_throws ArgumentError ScalarPotentialGrid3D((1.0, 0.0, 0.0, 1.0, 0.0, 1.0))
    @test_throws ArgumentError VectorPotentialGrid3D(dom; grid_size = (5, 3, 5))
    @test_throws ArgumentError ForceFreeModel(; alpha = :invalid)
    @test_throws ArgumentError ForceFreeModel(; alpha = NaN)
    @test_throws ArgumentError solve(
        ODILSolver(),
        ODILProblem(ScalarPotentialGrid3D(dom; grid_size = (5, 5, 5)), FieldObservations(pts, B_dip)),
    )
    @test_throws ArgumentError solve(
        ODILSolver(),
        ODILProblem(
            ScalarPotentialGrid3D(dom; grid_size = (5, 5, 5)),
            VacuumModel(),
            CurrentObservations(pts, B_dip),
        ),
    )
    @test_throws ArgumentError solve(
        ODILSolver(),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (5, 5, 5)),
            CurrentObservations(pts, ones(size(pts, 1))),
        ),
    )
    @test_throws ArgumentError solve(
        ODILSolver(),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (5, 5, 5)),
            PressureObservations(pts, ones(size(pts, 1))),
        ),
    )
    @test_throws ArgumentError solve(
        ODILSolver(),
        ODILProblem(
            ScalarPotentialGrid3D(dom; grid_size = (5, 5, 5)),
            VacuumModel(),
            FieldObservations(pts, B_dip);
            initial_state = (; potential_scale = 0.0),
        ),
    )
    @test_throws ArgumentError solve(
        ODILSolver(),
        ODILProblem(
            ScalarPotentialGrid3D(dom; grid_size = (5, 5, 5)),
            VacuumModel(),
            FieldObservations(pts, B_dip);
            initial_state = (; potential_offset = NaN),
        ),
    )
    @test_throws ArgumentError solve(
        ODILSolver(),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (5, 5, 5)),
            VacuumModel(),
            FieldObservations(pts, B_dip);
            initial_state = (; scale = -1.0),
        ),
    )
    @test_throws ArgumentError solve(
        ODILSolver(),
        ODILProblem(
            VectorPotentialGrid3D(dom; grid_size = (5, 5, 5)),
            VacuumModel(),
            FieldObservations(pts, B_dip);
            initial_state = (; vector_potential = zeros(2, 5, 5, 5)),
        ),
    )
end

end # module test_odil_3d
