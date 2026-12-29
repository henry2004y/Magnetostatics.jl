module test_conducting_cylinder

using Test
using Magnetostatics
using StaticArrays
using LinearAlgebra
const Bessels = Magnetostatics.Bessels

function _fourier_bessel_psi_ind(R, z, a, I_cur, R_w; k_max = 35.0, n_pts = 4000)
    dk = k_max / n_pts
    acc = 0.0
    for m in 1:n_pts
        k = (m - 0.5) * dk
        ratio = Bessels.besselk(1, k * R_w) / Bessels.besseli(1, k * R_w)
        val = ratio * Bessels.besseli(1, k * a) * Bessels.besseli(1, k * R) * cos(k * z)
        acc += val
    end
    return -(Magnetostatics.μ₀ * I_cur * a * R / π) * acc * dk
end

@testset "ConductingCylinder mesh and geometry" begin
    bc = ConductingCylinder(1.2, 0.8; n_axial = 20, n_radial = 10)
    mesh = cylinder_mesh(bc)
    @test length(mesh.R) == 40
    @test count(==(:outer), mesh.segment) == 20
    @test count(==(:top), mesh.segment) == 10
    @test count(==(:bottom), mesh.segment) == 10
    @test all(>(0.0), mesh.R)
    @test in_chamber(bc, SA[0.5, 0.2, -0.3])
    @test !in_chamber(bc, SA[1.3, 0.0, 0.0])
    @test !in_chamber(bc, SA[0.5, 0.0, 0.9])

    Rs, Zs = chamber_outline(bc)
    @test length(Rs) == 4 && length(Zs) == 4

    bc_open = ConductingCylinder(1.0, 0.5; n_axial = 12, n_radial = 0)
    @test length(cylinder_mesh(bc_open).R) == 12
    @test length(chamber_outline(bc_open)[1]) == 2

    bc_ann = ConductingCylinder(1.15, 0.6; inner_radius = 0.25, n_axial = 14, n_radial = 8)
    m_ann = cylinder_mesh(bc_ann)
    @test length(m_ann.R) == 44
    @test count(==(:inner), m_ann.segment) == 14
    @test !in_chamber(bc_ann, SA[0.1, 0.0, 0.0])
    @test in_chamber(bc_ann, SA[0.5, 0.0, 0.0])
    @test length(chamber_outline(bc_ann)[1]) == 5

    bc_open_ann = ConductingCylinder(
        1.15, 0.6; inner_radius = 0.25, n_axial = 10, n_radial = 0
    )
    rs_oa, zs_oa = chamber_outline(bc_open_ann)
    @test length(rs_oa) == 5 && isnan(rs_oa[3]) && isnan(zs_oa[3])

    bc_shift = ConductingCylinder(SA[0.3, -0.2, 0.5], 1.0, 0.4; n_axial = 10, n_radial = 6)
    @test in_chamber(bc_shift, SA[0.5, -0.2, 0.7])
    @test !in_chamber(bc_shift, SA[0.5, -0.2, 1.0])

    @test_throws ArgumentError ConductingCylinder(-1.0, 0.5)
    @test_throws ArgumentError ConductingCylinder(1.0, -0.5)
    @test_throws ArgumentError ConductingCylinder(1.0, 0.5; inner_radius = 1.0)
    @test_throws ArgumentError ConductingCylinder(1.0, 0.5; n_axial = 1)
    @test_throws ArgumentError ConductingCylinder(1.0, 0.5; n_radial = -1)
    @test_throws ArgumentError ConductingCylinder(1.0, 0.5; resistivity = -1.0e-7)
    @test_throws ArgumentError ConductingCylinder(1.0, 0.5; wall_thickness = 0.0)
end

@testset "Analytical Fourier-Bessel benchmark" begin
    a = 0.5
    I_cur = 1.0e4
    R_w = 1.0
    loop = CurrentLoop(a, I_cur, SA[0.0, 0.0, 0.0], SA[0.0, 0.0, 1.0])
    bc = ConductingCylinder(R_w, 4.0; n_axial = 80, n_radial = 20)
    asc = compute_surface_current(bc, loop)

    h = 1.0e-4
    for (R, z) in ((0.4, 0.0), (0.65, 0.35), (0.8, -0.5))
        psi_bem = poloidal_flux(asc, SA[R, 0.0, z])
        psi_ref = _fourier_bessel_psi_ind(R, z, a, I_cur, R_w)
        @test isapprox(psi_bem, psi_ref; rtol = 2.0e-3)

        br_ref = -(
            _fourier_bessel_psi_ind(R, z + h, a, I_cur, R_w) -
                _fourier_bessel_psi_ind(R, z - h, a, I_cur, R_w)
        ) / (2 * h * R)
        bz_ref = (
            _fourier_bessel_psi_ind(R + h, z, a, I_cur, R_w) -
                _fourier_bessel_psi_ind(R - h, z, a, I_cur, R_w)
        ) / (2 * h * R)
        B_ind = solve(BiotSavart(), asc, SA[R, 0.0, z])
        @test isapprox(B_ind[1], br_ref; rtol = 5.0e-3, atol = 1.0e-6)
        @test isapprox(B_ind[3], bz_ref; rtol = 5.0e-3, atol = 1.0e-6)
    end
end

@testset "Ideal flux conservation, shielding, and vector identities" begin
    loop = CurrentLoop(0.55, 2.0e4, SA[0.0, 0.0, 0.1], SA[0.0, 0.0, 1.0])
    bc = ConductingCylinder(1.0, 0.7; n_axial = 40, n_radial = 20)
    f = solve(bc, loop)
    mesh = f.wall_currents.mesh

    psi_inc = Magnetostatics._incident_flux_vector(loop, mesh)
    M = Magnetostatics._mutual_flux_matrix(mesh)
    bem_res = maximum(abs, M * f.wall_currents.currents + psi_inc) / maximum(abs, psi_inc)
    @test bem_res < 1.0e-12

    B_scale = maximum(
        i -> norm(getB_loop(SA[mesh.R[i], 0.0, mesh.Z[i]], loop)),
        eachindex(mesh.R)
    )
    bn_max = maximum(eachindex(mesh.R)) do i
        B = f(SA[mesh.R[i] - 0.005 * mesh.nR[i], 0.0, mesh.Z[i] - 0.005 * mesh.nZ[i]])
        abs(B[1] * mesh.nR[i] + B[3] * mesh.nZ[i])
    end
    @test bn_max / B_scale < 0.1

    for pt in (SA[1.8, 0.0, 0.0], SA[0.0, 0.0, 1.6], SA[1.3, 1.1, 0.8])
        B_inc = getB_loop(pt, loop)
        B_tot = f(pt)
        @test norm(B_tot) / norm(B_inc) < 5.0e-2
    end

    # Finite-difference div(B) = 0 and curl(A) = B inside chamber
    pt = SA[0.42, 0.18, -0.22]
    h = 1.0e-5
    ex = SA[h, 0.0, 0.0]
    ey = SA[0.0, h, 0.0]
    ez = SA[0.0, 0.0, h]
    dBx = (f(pt + ex) - f(pt - ex)) / (2h)
    dBy = (f(pt + ey) - f(pt - ey)) / (2h)
    dBz = (f(pt + ez) - f(pt - ez)) / (2h)
    divB = dBx[1] + dBy[2] + dBz[3]
    @test abs(divB) < 1.0e-6 * norm(f(pt)) / 1.0

    dAx = (vector_potential(f, pt + ex) - vector_potential(f, pt - ex)) / (2h)
    dAy = (vector_potential(f, pt + ey) - vector_potential(f, pt - ey)) / (2h)
    dAz = (vector_potential(f, pt + ez) - vector_potential(f, pt - ez)) / (2h)
    curlA = SA[dAy[3] - dAz[2], dAz[1] - dAx[3], dAx[2] - dAy[1]]
    @test isapprox(curlA, f(pt); rtol = 1.0e-7)
    @test isapprox(solve(VectorPotential(), f, pt), vector_potential(f, pt); rtol = 1.0e-12)
    @test length(surface_current_density(f)) == length(mesh.R)
end

@testset "General axisymmetric sources and annular chamber" begin
    bc = ConductingCylinder(1.15, 0.65; n_axial = 28, n_radial = 14)
    mesh = cylinder_mesh(bc)
    sources = (
        CurrentLoop(0.5, 1.0e4, SA[0.0, 0.0, 0.0], SA[0.0, 0.0, 1.0]),
        CurrentLoopAnalytic(CurrentLoop(0.5, 1.0e4, SA[0.0, 0.0, 0.0], SA[0.0, 0.0, 1.0])),
        Solenoid(0.4, 0.6, 5.0e3),
        HelmholtzCoil(0.5, 5.0e3),
        Dipole(SA[0.0, 0.0, 1.0e4]),
        UniformField(0.0, 0.0, 0.05),
        FLARECoils(; I_pf = 45.0e3, I_ef = 12.0e3, I_p = 10.0e3),
    )
    M_bc = Magnetostatics._mutual_flux_matrix(mesh)
    for src in sources
        f = src isa FLARECoils ? solve(bc, src; screen_ef = true) : solve(bc, src)
        psi_inc = Magnetostatics._incident_flux_vector(src, mesh)
        psi_res = maximum(abs, M_bc * f.wall_currents.currents + psi_inc)
        @test psi_res / maximum(abs, psi_inc) < 1.0e-12
    end

    # Annular chamber with inner conducting center column
    bc_ann = ConductingCylinder(1.15, 0.6; inner_radius = 0.25, n_axial = 24, n_radial = 12)
    loop_ann = CurrentLoop(0.7, 1.0e4, SA[0.0, 0.0, 0.0], SA[0.0, 0.0, 1.0])
    f_ann = solve(bc_ann, loop_ann)
    m_ann = f_ann.wall_currents.mesh
    M_ann = Magnetostatics._mutual_flux_matrix(m_ann)
    psi_inc_ann = Magnetostatics._incident_flux_vector(loop_ann, m_ann)
    psi_tot_ann = M_ann * f_ann.wall_currents.currents + psi_inc_ann
    psi_scale_ann = maximum(abs, psi_inc_ann)
    for seg in (:outer, :top, :bottom, :inner)
        seg_res = maximum(
            i -> abs(psi_tot_ann[i]),
            findall(==(seg), m_ann.segment)
        )
        @test seg_res / psi_scale_ann < 1.0e-12
    end
end

@testset "FLARE two-timescale screening and PPPL wall time constant" begin
    bc = ConductingCylinder(1.15, 0.6; n_axial = 30, n_radial = 15)
    flare = FLARECoils(;
        R_pf = 0.75, z_pf = 0.4, I_pf = 45.0e3,
        R_ef = 1.3, z_ef = 0.7, I_ef = 12.0e3,
        R_p = 0.75, I_p = 0.0, B_guide = 0.02
    )
    flare_pf = FLARECoils(;
        R_pf = 0.75, z_pf = 0.4, I_pf = 45.0e3,
        R_ef = 1.3, z_ef = 0.7, I_ef = 0.0
    )
    flare_ef = FLARECoils(;
        R_pf = 0.75, z_pf = 0.4, I_pf = 0.0,
        R_ef = 1.3, z_ef = 0.7, I_ef = 12.0e3, B_guide = 0.02
    )

    f_dc_ef = solve(bc, flare; screen_ef = false)
    f_all = solve(bc, flare; screen_ef = true)
    f_pf = solve(bc, flare_pf; screen_ef = true)

    pt = SA[0.72, 0.15, 0.12]
    @test isapprox(f_dc_ef(pt) - f_pf(pt), flare_ef(pt); rtol = 1.0e-12)
    @test norm(f_dc_ef(pt) - f_all(pt)) / norm(flare_ef(pt)) > 0.1

    # Chamber shifts midplane X-point inward relative to free space
    cp_free = locate_poloidal_critical_point(
        flare, (1.1, 0.02); bounds = (0.3, 1.4, -0.4, 0.4)
    )
    cp_ch = locate_poloidal_critical_point(
        f_dc_ef, (0.85, 0.02); bounds = (0.3, 1.12, -0.4, 0.4)
    )
    @test cp_free.status === :converged && cp_free.kind === :X_point
    @test cp_ch.status === :converged && cp_ch.kind === :X_point
    @test cp_ch.R < cp_free.R

    # PPPL Type 304 stainless-steel vessel scale
    pppl = ConductingCylinder(
        1.5, 1.23; n_axial = 30, n_radial = 15,
        resistivity = 7.2e-7, wall_thickness = 9.4e-3
    )
    taus = wall_time_constants(pppl)
    @test all(>(0.0), taus)
    @test issorted(taus; rev = true)
    @test 0.008 <= taus[1] <= 0.016
    @test_throws ArgumentError wall_time_constants(ConductingCylinder(1.0, 0.5))
end

@testset "Finite-resistivity time-dependent eddy currents" begin
    bc = ConductingCylinder(
        1.15, 0.6; n_axial = 18, n_radial = 9,
        resistivity = 7.2e-7, wall_thickness = 9.4e-3
    )
    mesh = cylinder_mesh(bc)
    M = Magnetostatics._mutual_flux_matrix(mesh)
    R_tilde = Magnetostatics._ring_resistances_per_rad(bc, mesh)
    inv_sqrt_R = inv.(sqrt.(R_tilde))
    eig = eigen(Symmetric((inv_sqrt_R .* M) .* inv_sqrt_R'))
    tau1 = eig.values[end]
    v1 = 1.0e4 .* normalize(inv_sqrt_R .* eig.vectors[:, end])

    # Dominant eigenmode free decay + 2nd-order Crank-Nicolson convergence
    t_end = 2 * tau1
    t_coarse = range(0.0, t_end; length = 21)
    t_fine = range(0.0, t_end; length = 41)
    ecf_c = solve_eddy_currents(
        bc, _ -> NullField(), t_coarse; initial_currents = v1, method = :crank_nicolson
    )
    ecf_f = solve_eddy_currents(
        bc, _ -> NullField(), t_fine; initial_currents = v1, method = :crank_nicolson
    )
    exact_end = exp(-t_end / tau1) .* v1
    err_c = norm(wall_currents(ecf_c, t_end) - exact_end) / norm(v1)
    err_f = norm(wall_currents(ecf_f, t_end) - exact_end) / norm(v1)
    @test err_f < 1.0e-3
    @test err_c / err_f > 3.7

    # Energy balance: W(t1) - W(t2) == ∫ P_Ω(t) dt
    t_quad = range(0.0, tau1; length = 101)
    ecf_e = solve_eddy_currents(
        bc, _ -> NullField(), t_quad; initial_currents = v1, method = :crank_nicolson
    )
    dW = magnetic_energy(ecf_e, 0.0) - magnetic_energy(ecf_e, tau1)
    dt_q = step(t_quad)
    powers = [ohmic_power(ecf_e, t) for t in t_quad]
    int_P = dt_q * (sum(powers) - 0.5 * (powers[1] + powers[end]))
    @test isapprox(dW, int_P; rtol = 1.0e-3)

    # Sinusoidal AC steady state vs complex-impedance solution
    loop = CurrentLoop(0.6, 5.0e3, SA[0.0, 0.0, 0.0], SA[0.0, 0.0, 1.0])
    freq = 50.0
    ω = 2π * freq
    T_per = inv(freq)
    times_ac = range(0.0, 5 * T_per; length = 401)
    ecf_ac = solve_eddy_currents(
        bc, loop, t -> sin(ω * t), times_ac;
        initial_currents = :zero, method = :crank_nicolson
    )
    psi_amp = Magnetostatics._incident_flux_vector(loop, mesh)
    I_hat = (Diagonal(R_tilde) + im * ω * M) \ (-im * ω * psi_amp)
    t_check = 4.6 * T_per
    I_exact = imag.(I_hat .* exp(im * ω * t_check))
    @test isapprox(wall_currents(ecf_ac, t_check), I_exact; rtol = 2.0e-2)

    # Ideal limit (resistivity = 0) matches static compute_surface_current
    bc_id = ConductingCylinder(1.15, 0.6; n_axial = 18, n_radial = 9, resistivity = 0.0)
    ecf_id = solve_eddy_currents(
        bc_id, loop, t -> sin(0.5 * π * t), range(0.0, 1.0; length = 11);
        initial_currents = :zero
    )
    asc_static = compute_surface_current(bc_id, loop)
    @test isapprox(wall_currents(ecf_id, 1.0), asc_static.currents; rtol = 1.0e-12)

    # Resistive soak-through limit (t >> tau1) approaches free-space field
    times_soak = range(0.0, 10 * tau1; length = 61)
    ecf_soak = solve_eddy_currents(
        bc, loop, t -> 1.0, times_soak;
        initial_currents = :flux_conserving, method = :crank_nicolson
    )
    pt = SA[0.5, 0.1, 0.2]
    @test norm(ecf_soak(pt, 10 * tau1) - getB_loop(pt, loop)) /
        norm(getB_loop(pt, loop)) < 1.0e-3

    # Time-dependent AbstractMagneticField interface & backward Euler
    t_mid = 3 * tau1
    bound = Magnetostatics.at(ecf_soak, t_mid)
    @test isapprox(bound(pt), ecf_soak(pt, t_mid); rtol = 1.0e-12)
    @test isapprox(
        vector_potential(bound, pt), vector_potential(ecf_soak, pt, t_mid); rtol = 1.0e-12
    )
    @test isapprox(
        poloidal_flux(bound, pt), poloidal_flux(ecf_soak, pt, t_mid); rtol = 1.0e-12
    )
    @test isapprox(ecf_soak(pt), ecf_soak(pt, last(times_soak)); rtol = 1.0e-12)
    @test_throws DomainError ecf_soak(pt, -1.0)
    @test_throws DomainError ecf_soak(pt, last(times_soak) + 1.0)

    ecf_be = solve_eddy_currents(
        bc, loop, t -> 1.0, range(0.0, 2 * tau1; length = 21);
        initial_currents = :flux_conserving, method = :backward_euler
    )
    @test all(isfinite, wall_currents(ecf_be, tau1))
    @test length(surface_current_density(ecf_be, tau1)) == length(mesh.R)
    @test isapprox(
        vector_potential(ecf_be, pt), vector_potential(ecf_be, pt, 2 * tau1); rtol = 1.0e-12
    )
    @test isapprox(
        poloidal_flux(ecf_be, pt), poloidal_flux(ecf_be, pt, 2 * tau1); rtol = 1.0e-12
    )
    @test current_density(ecf_be, pt) == SA[0.0, 0.0, 0.0]

    # Float32 CurrentLoop with Float64 waveform promotes cleanly
    loop32 = CurrentLoop(
        0.6f0, 5.0f3, SA[0.0f0, 0.0f0, 0.0f0], SA[0.0f0, 0.0f0, 1.0f0]
    )
    ecf32 = solve_eddy_currents(
        bc, loop32, _ -> 1.0, range(0.0, tau1; length = 6);
        initial_currents = :flux_conserving
    )
    @test all(isfinite, ecf32(pt, 0.5 * tau1))

    # unscreened_fn returning raw AbstractCurrentSource works for both (r, t) and at()
    unscr_loop = CurrentLoop(1.3, 8.0e3, SA[0.0, 0.0, 0.7], SA[0.0, 0.0, 1.0])
    ecf_ul = solve_eddy_currents(
        bc, _ -> loop, [0.0, 0.3 * tau1, tau1];
        unscreened_fn = _ -> unscr_loop, initial_currents = :flux_conserving
    )
    bound_ul = Magnetostatics.at(ecf_ul, 0.3 * tau1)
    @test isapprox(bound_ul(pt), ecf_ul(pt, 0.3 * tau1); rtol = 1.0e-12)
    @test isapprox(
        vector_potential(bound_ul, pt), vector_potential(ecf_ul, pt, 0.3 * tau1);
        rtol = 1.0e-12
    )
    @test isapprox(
        poloidal_flux(bound_ul, pt), poloidal_flux(ecf_ul, pt, 0.3 * tau1); rtol = 1.0e-12
    )
    @test current_density(bound_ul, pt) == SA[0.0, 0.0, 0.0]

    # Non-FLARE AbstractMagneticField + waveform and FLARE screen_ef = true
    ecf_hh = solve_eddy_currents(
        bc, HelmholtzCoil(0.5, 5.0e3), t -> t / tau1, [0.0, 0.4 * tau1, tau1]
    )
    @test all(isfinite, ecf_hh(pt, 0.5 * tau1))
    ecf_fl_scr = solve_eddy_currents(
        bc, FLARECoils(; I_pf = 40.0e3, I_ef = 10.0e3), _ -> 1.0,
        range(0.0, tau1; length = 4); screen_ef = true, initial_currents = :flux_conserving
    )
    @test all(isfinite, ecf_fl_scr(pt, 0.5 * tau1))

    # Argument validation error paths
    @test_throws ArgumentError solve_eddy_currents(bc, loop, _ -> 1.0, [0.0])
    @test_throws ArgumentError solve_eddy_currents(bc, loop, _ -> 1.0, [0.0, 0.0])
    @test_throws ArgumentError solve_eddy_currents(
        bc, loop, _ -> 1.0, [0.0, 1.0e-3]; method = :rk4
    )
    @test_throws ArgumentError solve_eddy_currents(
        bc, loop, _ -> 1.0, [0.0, 1.0e-3]; initial_currents = :bogus
    )
    @test_throws ArgumentError solve_eddy_currents(
        bc, loop, _ -> 1.0, [0.0, 1.0e-3]; initial_currents = zeros(3)
    )
    @test_throws ArgumentError Magnetostatics._cholesky_factor(zeros(2, 3))
    @test_throws ArgumentError Magnetostatics._cholesky_factor([-1.0 0.0; 0.0 1.0])
    @test_throws ArgumentError Magnetostatics._cholesky_solve(
        [1.0 0.0; 0.0 1.0], zeros(3)
    )
end

@testset "Shifted gauge invariance, on-wall flux, and core_radius" begin
    # Shifted chamber in UniformField matches centered chamber to machine precision
    u = UniformField(0.0, 0.0, 0.05)
    bc0 = ConductingCylinder(SA[0.0, 0.0, 0.0], 1.0, 0.6; n_axial = 20, n_radial = 10)
    bc1 = ConductingCylinder(SA[0.4, -0.3, 0.2], 1.0, 0.6; n_axial = 20, n_radial = 10)
    f0 = solve(bc0, u)
    f1 = solve(bc1, u)
    @test isapprox(f1.wall_currents.currents, f0.wall_currents.currents; rtol = 1.0e-12)
    pt0 = SA[0.35, 0.15, -0.1]
    pt1 = pt0 + SA[0.4, -0.3, 0.2]
    @test isapprox(f1(pt1), f0(pt0); rtol = 1.0e-12)
    @test isapprox(poloidal_flux(f1, pt1), poloidal_flux(f0, pt0); rtol = 1.0e-12)

    # Consistent finite-width panel flux on wall centers, off-center points, and axis
    loop = CurrentLoop(0.55, 2.0e4, SA[0.0, 0.0, 0.1], SA[0.0, 0.0, 1.0])
    f = solve(bc0, loop)
    m = f.wall_currents.mesh
    psi_inc = Magnetostatics._incident_flux_vector(loop, m)
    psi_wall_eval = [poloidal_flux(f, SA[m.R[i], 0.0, m.Z[i]]) for i in eachindex(m.R)]
    @test all(isfinite, psi_wall_eval)
    @test maximum(abs, psi_wall_eval) / maximum(abs, psi_inc) < 2.0e-3
    off_pt = SA[m.R[1] + 0.2 * m.ds[1] * m.tR[1], 0.0, m.Z[1] + 0.2 * m.ds[1] * m.tZ[1]]
    @test isfinite(poloidal_flux(f.wall_currents, off_pt))
    @test isfinite(poloidal_flux(f, off_pt))
    @test poloidal_flux(f.wall_currents, SA[0.0, 0.0, 0.1]) == 0.0
    @test isfinite(poloidal_flux(f.wall_currents, SA[1.0e-4, 0.0, 0.1]))

    # Finite core_radius path for B, A, and poloidal_flux
    f_cr = solve(bc0, loop; core_radius = 0.02)
    bs_cr = BiotSavart(; core_radius = 0.02)
    @test isapprox(
        solve(bs_cr, f_cr.wall_currents, pt0),
        solve(BiotSavart(), f_cr.wall_currents, pt0); rtol = 1.0e-12
    )
    @test isapprox(
        solve(VectorPotential(), f_cr.wall_currents, pt0),
        vector_potential(f_cr, pt0) - solve(VectorPotential(), loop, pt0); rtol = 1.0e-12
    )
    @test isfinite(poloidal_flux(f_cr.wall_currents, pt0))
    @test isfinite(poloidal_flux(f_cr, pt0))
    @test current_density(f_cr, pt0) == SA[0.0, 0.0, 0.0]

    # Resistive eddy-current core_radius poloidal_flux path
    bc_r = ConductingCylinder(
        1.0, 0.6; n_axial = 12, n_radial = 6,
        resistivity = 7.2e-7, wall_thickness = 9.4e-3
    )
    ecf_cr = solve_eddy_currents(
        bc_r, loop, _ -> 1.0, range(0.0, 2.0e-3; length = 4);
        initial_currents = :flux_conserving, core_radius = 0.02
    )
    @test isfinite(poloidal_flux(ecf_cr, pt0, 1.0e-3))
end

end # module test_conducting_cylinder
