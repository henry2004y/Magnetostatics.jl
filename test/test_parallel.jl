module test_parallel

using Test
using Magnetostatics
using StaticArrays
using LinearAlgebra
using SparseArrays
using Random
using LinearSolve: CholeskyFactorization, KLUFactorization, KrylovJL_CG, KrylovJL_LSMR

const FFTW = Magnetostatics.FFTW

@testset "Threaded sparse adjoint multiply" begin
    let rng = MersenneTwister(42)
        for (m, n, p) in ((80, 60, 0.05), (400, 300, 0.25))
            A = sprand(rng, m, n, p)
            At = SparseMatrixCSC(A')
            x = randn(rng, m)
            v = randn(rng, n)
            y_adj = zeros(Float64, n)
            y_fwd = zeros(Float64, m)
            Magnetostatics._threaded_mul_adj!(y_adj, A, x; min_nnz = 16_384)
            Magnetostatics._threaded_mul_adj!(y_fwd, At, v; min_nnz = 16_384)
            @test y_adj ≈ A' * x rtol = 1.0e-12
            @test y_fwd ≈ A * v rtol = 1.0e-12
        end
    end
end

@testset "BiotSavart batch and ConductingSphere" begin
    let loop = CurrentLoop(0.8, 2.5, SA[0.0, 0.0, 0.4], SA[0.0, 0.0, 1.0]),
            wire = discretize_loop(loop, 48),
            ms = MultiSource(wire, loop),
            pts_small = [SVector(0.1 * cos(i), 0.1 * sin(i), 0.15) for i in 1:10],
            pts_large = [
                SVector(0.2 * cos(0.1 * i), 0.2 * sin(0.1 * i), 0.1 + 0.005 * i)
                    for i in 1:80
            ],
            solvers = (
                BiotSavart(),
                BiotSavart(ConductingWall(3, -0.5)),
                BiotSavart(PeriodicBoundary((2.5, 2.5, 0.0); n_images = (1, 1, 0))),
                BiotSavart(PrescribedBoundary(r -> SA[0.0, 0.0, 1.0e-4])),
            )
        for solver in solvers, src in (wire, loop, ms)
            for pts in (pts_small, pts_large)
                B_batch = Magnetostatics.solve(solver, src, pts)
                B_ref = [Magnetostatics.solve(solver, src, p) for p in pts]
                @test B_batch ≈ B_ref rtol = 1.0e-13
            end
        end
    end

    let wire = Wire([SA[0.0, 0.0, -2.0], SA[0.0, 0.0, 2.0]], 1.5),
            bc = ConductingSphere(SA[0.0, 0.0, 0.0], 0.5, 8, 16),
            mesh = compute_surface_current(bc, wire),
            bare = BiotSavart()
        @test length(mesh.centers) == 128
        max_res = maximum(eachindex(mesh.centers)) do i
            rp = mesh.centers[i]
            abs(dot(mesh.normals[i], bare(wire, rp) + bare(mesh, rp)))
        end
        b_peak = maximum(i -> norm(bare(wire, mesh.centers[i])), eachindex(mesh.centers))
        @test max_res / b_peak < 0.1
    end
end

@testset "FFTSolver threaded paths and global state" begin
    nt_before = FFTW.get_num_threads()
    let N = 40, dx = 0.05
        xs = range(-1.0, 1.0; length = N + 1)[1:N]
        ys = xs
        zs = xs
        J = zeros(Float64, 3, N, N, N)
        k0 = 2π / (N * dx)
        for k in 1:N, j in 1:N, i in 1:N
            s = sin(k0 * xs[i] + k0 * ys[j])
            c = cos(k0 * zs[k])
            J[1, i, j, k] = -k0 * cos(k0 * xs[i] + k0 * ys[j]) * c
            J[2, i, j, k] = k0 * cos(k0 * xs[i] + k0 * ys[j]) * c
            J[3, i, j, k] = s * sin(k0 * zs[k])
        end
        p_u = FFTSolver()
        p_c = FFTSolver(PeriodicBoundary(SA[0.0, 0.0, 0.0]), (N, N, N), dx)
        B_u = Magnetostatics.solve(p_u, J, dx)
        B_c = Magnetostatics.solve(p_c, J, dx)
        @test isapprox(B_u, B_c; atol = 1.0e-14, rtol = 1.0e-13)
        A_u = vector_potential(p_u, J, dx)
        A_c = vector_potential(p_c, J, dx)
        @test isapprox(A_u, A_c; atol = 1.0e-14, rtol = 1.0e-13)
    end

    let N = 32, h = (0.1, 0.12, 0.15)
        J_pt = zeros(Float64, 3, N, N, N)
        src_ijk = (5, 7, 6)
        dV = prod(h)
        I_vec = SA[0.4, -0.2, 0.9]
        J_pt[:, src_ijk...] .= I_vec ./ dV
        s_u = FFTSolver(OpenBoundary())
        s_c = FFTSolver(OpenBoundary(), (N, N, N), h)
        B_u = Magnetostatics.solve(s_u, J_pt, h)
        B_c = Magnetostatics.solve(s_c, J_pt, h)
        @test isapprox(B_u, B_c; atol = 1.0e-15, rtol = 1.0e-13)
        A_u = vector_potential(s_u, J_pt, h)
        A_c = vector_potential(s_c, J_pt, h)
        @test isapprox(A_u, A_c; atol = 1.0e-15, rtol = 1.0e-13)
        probe = (25, 22, 24)
        dr = SVector(
            (probe[1] - src_ijk[1]) * h[1],
            (probe[2] - src_ijk[2]) * h[2],
            (probe[3] - src_ijk[3]) * h[3]
        )
        B_exact = Magnetostatics.μ0_4π * cross(I_vec, dr) / norm(dr)^3
        A_exact = Magnetostatics.μ0_4π * I_vec / norm(dr)
        @test isapprox(SVector{3}(B_u[:, probe...]), B_exact; rtol = 1.0e-12)
        @test isapprox(SVector{3}(A_u[:, probe...]), A_exact; rtol = 1.0e-12)
    end
    @test FFTW.get_num_threads() == nt_before
end

@testset "PoissonSolver and multipole_boundary" begin
    let nx = 12, ny = 12, nz = 12
        xs = range(-0.5, 0.5; length = nx)
        ys = range(-0.6, 0.6; length = ny)
        zs = range(-0.4, 0.4; length = nz)
        J = zeros(Float64, 3, nx, ny, nz)
        bnd = zeros(Float64, 3, nx, ny, nz)
        for k in 1:nz, j in 1:ny, i in 1:nx
            x, y, z = xs[i], ys[j], zs[k]
            if 1 < i < nx && 1 < j < ny && 1 < k < nz
                J[1, i, j, k] = exp(-3 * (x^2 + y^2 + z^2))
                J[2, i, j, k] = x * exp(-2 * (y^2 + z^2))
                J[3, i, j, k] = -0.5 * cos(y) * exp(-2 * z^2)
            end
            bnd[1, i, j, k] = 0.2 * x - 0.1 * y
            bnd[2, i, j, k] = 0.15 * y + 0.05 * z
            bnd[3, i, j, k] = -0.1 * x + 0.25 * z
        end
        s_klu = PoissonSolver(xs, ys, zs; alg = KLUFactorization())
        s_chol = PoissonSolver(xs, ys, zs; alg = CholeskyFactorization())
        s_cg = PoissonSolver(xs, ys, zs; alg = KrylovJL_CG())
        s_dst = PoissonSolver(xs, ys, zs; alg = DSTFactorization())
        A_klu = Magnetostatics.solve(s_klu, J)
        @test isapprox(
            Magnetostatics.solve(s_chol, J), A_klu; atol = 1.0e-13, rtol = 1.0e-12
        )
        @test isapprox(
            Magnetostatics.solve(s_dst, J), A_klu; atol = 1.0e-13, rtol = 1.0e-12
        )
        @test isapprox(Magnetostatics.solve(s_cg, J), A_klu; rtol = 1.0e-3)
        A_klu_b = Magnetostatics.solve(s_klu, J; boundary = bnd)
        @test isapprox(
            Magnetostatics.solve(s_dst, J; boundary = bnd),
            A_klu_b; atol = 1.0e-13, rtol = 1.0e-12
        )
        @test isapprox(
            Magnetostatics.solve(s_cg, J; boundary = bnd), A_klu_b; rtol = 1.0e-3
        )
    end

    let N = 32
        xs = range(-1.0, 1.0; length = N)
        J = zeros(Float64, 3, N, N, N)
        dV = step(xs)^3
        pts = ((14, 15, 16, SA[1.0, -0.5, 0.25]), (19, 17, 15, SA[-0.4, 0.8, 0.3]))
        for (i, j, k, val) in pts
            J[:, i, j, k] .= val ./ dV
        end
        for order in (0, 1, 2)
            bc = multipole_boundary(J, xs, xs, xs; order = order)
            @test maximum(abs, bc[:, 2:(N - 1), 2:(N - 1), 2:(N - 1)]) == 0.0
            m0 = zeros(3)
            m1 = zeros(3, 3)
            m2 = zeros(3, 3, 3)
            for (i, j, k, w) in pts
                rx, ry, rz = xs[i], xs[j], xs[k]
                m0 .+= w
                if order >= 1
                    m1[:, 1] .+= w .* rx; m1[:, 2] .+= w .* ry; m1[:, 3] .+= w .* rz
                end
                if order >= 2
                    r2 = rx^2 + ry^2 + rz^2
                    q11, q22, q33 = 3rx^2 - r2, 3ry^2 - r2, 3rz^2 - r2
                    q12, q13, q23 = 3rx * ry, 3rx * rz, 3ry * rz
                    for c in 1:3
                        m2[c, 1, 1] += w[c] * q11; m2[c, 2, 2] += w[c] * q22
                        m2[c, 3, 3] += w[c] * q33
                        m2[c, 1, 2] += w[c] * q12; m2[c, 2, 1] += w[c] * q12
                        m2[c, 1, 3] += w[c] * q13; m2[c, 3, 1] += w[c] * q13
                        m2[c, 2, 3] += w[c] * q23; m2[c, 3, 2] += w[c] * q23
                    end
                end
            end
            for (i, j, k) in ((1, 10, 20), (N, 12, 8), (15, 1, 17), (15, 18, N))
                Rx, Ry, Rz = xs[i], xs[j], xs[k]
                r2 = Rx^2 + Ry^2 + Rz^2
                ir = inv(sqrt(r2))
                ref = zeros(3)
                for c in 1:3
                    v = m0[c] * ir
                    if order >= 1
                        v += (m1[c, 1] * Rx + m1[c, 2] * Ry + m1[c, 3] * Rz) * ir / r2
                    end
                    if order >= 2
                        q = Rx * (m2[c, 1, 1] * Rx + m2[c, 1, 2] * Ry + m2[c, 1, 3] * Rz) +
                            Ry * (m2[c, 2, 1] * Rx + m2[c, 2, 2] * Ry + m2[c, 2, 3] * Rz) +
                            Rz * (m2[c, 3, 1] * Rx + m2[c, 3, 2] * Ry + m2[c, 3, 3] * Rz)
                        v += 0.5 * q * ir / r2^2
                    end
                    ref[c] = Magnetostatics.μ0_4π * v
                end
                @test bc[:, i, j, k] ≈ ref rtol = 1.0e-12
            end
        end
    end
end

@testset "ODIL matrix-free PCG threaded path" begin
    let rng = MersenneTwister(7), n = 120, m = 240
        J = sprand(rng, m, n, 0.7)
        J_t = SparseMatrixCSC(J')
        @test nnz(J) >= 16_384
        g = randn(rng, n)
        h_diag = zeros(Float64, n)
        d = zeros(Float64, n)
        Magnetostatics._col_sq_norms!(h_diag, d, J)
        @test h_diag ≈ vec(sum(abs2, Matrix(J); dims = 1)) rtol = 1.0e-12
        buf1 = Magnetostatics._PCGBuffers{Float64}(m, n)
        buf2 = Magnetostatics._PCGBuffers{Float64}(m, n)
        x1, ok1, tm1 = Magnetostatics._solve_normal_eq_pcg!(
            buf1, J, g, h_diag, d, 1.0e-3; rtol = 1.0e-8, maxiters = 200
        )
        x2, ok2, tm2 = Magnetostatics._solve_normal_eq_pcg!(
            buf2, J, g, h_diag, d, 1.0e-3; rtol = 1.0e-8, maxiters = 200, J_t = J_t
        )
        @test ok1 && ok2 && tm1 && tm2
        @test x1 ≈ x2 rtol = 1.0e-11
    end
end

@testset "Reconstruction threaded assembly and SpMV" begin
    let dom = (-0.5, 0.5, -0.5, 0.5, -0.5, 0.5),
            truth = Dipole(SA[2.0e3, -1.0e3, 3.0e3], SA[0.1, -0.2, 1.8]),
            to_mat(ps) = [p[i] for p in ps, i in 1:3],
            lat(r) = vec([SVector(x, y, z) for x in r, y in r, z in r]),
            probes = lat(range(-0.45, 0.45; length = 4)),
            pos = to_mat(probes),
            B = to_mat(truth.(probes)),
            centers = to_mat(lat(range(-0.5, 0.5; length = 4)))
        fit = reconstruct_field_3d(
            pos, B;
            domain = dom, kernel = :gaussian, length_scale = 0.9,
            basis_centers = centers, regularization_grid = (5, 5, 5),
            uncertainties = fill(1.0e-5, size(B)), algorithm = KrylovJL_LSMR()
        )
        L_par, unsup_par, npts_par = Magnetostatics._regularizer_3d(
            fit.centers, fit.length_scale, fit.kernel, fit.domain,
            fit.grid_bins, (5, 5, 5), :field, Float64, nothing
        )
        points, weights = Magnetostatics._quadrature_3d(dom, (5, 5, 5), Float64)
        reg_ref = Magnetostatics._TripletRows3D{Float64}()
        unsup_ref = Magnetostatics._fill_reg_chunk_3d!(
            reg_ref, points, weights, fit.centers, fit.length_scale, fit.kernel,
            fit.domain, fit.grid_bins, true, nothing, 1:size(points, 1)
        )
        nc = 3 + 3 * size(fit.centers, 1)
        for k in 1:nc
            row = (reg_ref.nrows += 1)
            Magnetostatics._push_triplet!(reg_ref, row, k, sqrt(eps(Float64)))
        end
        L_ref = Magnetostatics._sparse_matrix(reg_ref, nc)
        @test npts_par == 125
        @test unsup_par == unsup_ref
        @test L_par == L_ref
        @test fit(SA[0.1, -0.1, 0.2]) ≈ truth(SA[0.1, -0.1, 0.2]) rtol = 5.0e-2
    end
end

@testset "Grid utilities threaded paths" begin
    let N = 36
        xs = range(-1.0, 1.0; length = N)
        ys = range(-1.2, 1.2; length = N)
        zs = range(-0.8, 0.8; length = N)
        J = set_current_wire(xs, ys, zs, SA[0.0, 0.0, 0.0], SA[0.0, 0.0, 1.0], 2.0, 0.4)
        @test all(iszero, J[1, :, :, :])
        @test all(iszero, J[2, :, :, :])
        ic, jc, kc = N ÷ 2, N ÷ 2, N ÷ 2
        r2 = xs[ic]^2 + ys[jc]^2
        @test J[3, ic, jc, kc] ≈ (2.0 / (π * 0.16)) * exp(-r2 / 0.16) rtol = 1.0e-12

        A = zeros(Float64, 3, N, N, N)
        for k in 1:N, j in 1:N, i in 1:N
            A[1, i, j, k] = ys[j] * zs[k]
            A[2, i, j, k] = xs[i] * zs[k]
            A[3, i, j, k] = xs[i] * ys[j] + 2.0 * ys[j]
        end
        B = compute_curl(A, xs, ys, zs)
        for k in 2:(N - 1), j in 2:(N - 1), i in 2:(N - 1)
            @test B[1, i, j, k] ≈ 2.0 rtol = 1.0e-12
            @test B[2, i, j, k] ≈ 0.0 atol = 1.0e-12
            @test B[3, i, j, k] ≈ 0.0 atol = 1.0e-12
        end
    end
end

end # module test_parallel
