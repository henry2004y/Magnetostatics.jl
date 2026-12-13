@testset "Analytical Fields" begin
    @testset "Harris Sheet" begin
        B0 = 1.0
        L = 2.0
        harris = HarrisSheet(B0, L)

        @test harris(SVector(0.0, 0.0, 0.0)) == SVector(0.0, 0.0, 0.0)
        @test isapprox(harris(SVector(0.0, 0.0, 100.0))[1], B0, rtol = 1.0e-5)
        @test isapprox(harris(SVector(0.0, 0.0, -100.0))[1], -B0, rtol = 1.0e-5)
    end

    @testset "UniformField" begin
        B0 = SVector(1.0, 2.0, 3.0)
        field = UniformField(B0)
        r = SVector(4.0, 5.0, 6.0)

        @test field(r) == field(4.0, 5.0, 6.0) == field(Tuple(r)) == field(Vector(r)) == B0
    end

    @testset "Asymmetric Harris Sheet" begin
        B1, B2, L = 2.0, 1.0, 2.0
        harris = AsymmetricHarrisSheet(B1, B2, L)
        @test isapprox(harris(SVector(0.0, 0.0, 100.0))[1], B1, rtol = 1.0e-5)
        @test isapprox(harris(SVector(0.0, 0.0, -100.0))[1], B2, rtol = 1.0e-5)
        @test isapprox(harris(SVector(0.0, 0.0, 0.0))[1], (B1 + B2) / 2, rtol = 1.0e-5)
    end

    @testset "Force-Free Harris Sheet" begin
        B0, L = 1.0, 2.0
        harris = ForceFreeHarrisSheet(B0, L)
        # Bx = B0 * tanh(z/L), By = B0 * sech(z/L)
        # B^2 = B0^2 (tanh^2 + sech^2) = B0^2
        z = 1.5
        B = harris(SVector(0.0, 0.0, z))
        @test isapprox(norm(B), B0, rtol = 1.0e-5)
        @test isapprox(B[1], B0 * tanh(z / L), rtol = 1.0e-5)
        @test isapprox(B[2], B0 * sech(z / L), rtol = 1.0e-5)
    end

    @testset "Bifurcated Harris Sheet" begin
        B0, L, d = 1.0, 2.0, 1.0
        harris = BifurcatedHarrisSheet(B0, L, d)
        # Bx = B0/2 * [tanh((z - d)/L) + tanh((z + d)/L)]
        @test isapprox(harris(SVector(0.0, 0.0, 100.0))[1], B0, rtol = 1.0e-5)
        @test isapprox(harris(SVector(0.0, 0.0, -100.0))[1], -B0, rtol = 1.0e-5)
        @test isapprox(harris(SVector(0.0, 0.0, 0.0))[1], 0.0, atol = 1.0e-10)
    end

    @testset "Fadeev Island" begin
        B0, L, Lx, ε = 1.0, 2.0, 10.0, 0.5
        fadeev = FadeevIsland(B0, L, Lx, ε)
        # Bx = -B0 * sinh(z/L) / [cosh(z/L) + ε * cos(x/Lx)]
        # Bz = -B0 * L * ε * sin(x/Lx) / Lx / [cosh(z/L) + ε * cos(x/Lx)]
        x, z = 1.0, 1.0
        B = fadeev(SVector(x, 0.0, z))
        denom = cosh(z / L) + ε * cos(x / Lx)
        @test isapprox(B[1], -B0 * sinh(z / L) / denom, rtol = 1.0e-5)
        @test isapprox(B[3], -B0 * L * ε * sin(x / Lx) / Lx / denom, rtol = 1.0e-5)
    end

    @testset "Dipole" begin
        M = SVector(0.0, 0.0, 1.0)
        dipole = Dipole(M)

        # On z-axis, B = (mu0/4pi) * 2M / z^3
        z = 2.0
        B_z = dipole(SVector(0.0, 0.0, z))
        expected = Magnetostatics.μ0_4π * 2 * 1.0 / z^3

        @test isapprox(B_z[3], expected, rtol = 1.0e-5)

        # On x-axis, B = -(mu0/4pi) * M / x^3
        x = 2.0
        B_x = dipole(SVector(x, 0.0, 0.0))
        expected_x = -Magnetostatics.μ0_4π * 1.0 / x^3

        @test isapprox(B_x[3], expected_x, rtol = 1.0e-5)
    end

    @testset "InfiniteWire" begin
        I = 1.0
        r_wire = 0.1
        wire = InfiniteWire(I, r_wire) # default z-axis

        # Outside wire
        x = 1.0
        B_out = wire(SVector(x, 0.0, 0.0))
        expected_mag = Magnetostatics.μ₀ * I / (2 * π * x)
        @test isapprox(B_out[2], expected_mag, rtol = 1.0e-5)

        # Inside wire
        x_in = 0.05
        B_in = wire(SVector(x_in, 0.0, 0.0))
        expected_in_mag = Magnetostatics.μ₀ * I * x_in / (2 * π * r_wire^2)
        @test isapprox(B_in[2], expected_in_mag, rtol = 1.0e-5)

        # Arbitrary offset and direction
        wire_arb = InfiniteWire(I, r_wire, SVector(1.0, 1.0, 0.0), SVector(0.0, 1.0, 0.0))
        B_arb_out = wire_arb(SVector(2.0, 1.0, 0.0))
        # Distance to wire (1,1,0) along y is 1.0 (at x=2.0).
        # B should be in -z direction.
        @test isapprox(B_arb_out[3], -expected_mag, rtol = 1.0e-5)

        @test wire_arb(2.0, 1.0, 0.0) ≈ B_arb_out
    end

    @testset "CurrentLoop" begin
        # Test on-axis field strength
        R = 1.0
        I = 1.0
        center = SVector(0.0, 0.0, 0.0)
        normal = SVector(0.0, 0.0, 1.0)
        loop = CurrentLoop(R, I, center, normal)

        # At center
        B_center = getB_loop(center, loop)
        expected_center = Magnetostatics.μ₀ * I / (2 * R)
        @test isapprox(B_center[3], expected_center, rtol = 1.0e-5)
        @test abs(B_center[1]) < 1.0e-10 && abs(B_center[2]) < 1.0e-10

        # At z = R
        z = R
        r = SVector(0.0, 0.0, z)
        B_z = getB_loop(r, loop)
        expected_z = Magnetostatics.μ₀ * I * R^2 / (2 * (R^2 + z^2)^(3 / 2))
        @test isapprox(B_z[3], expected_z, rtol = 1.0e-5)

        # Test off-axis (symmetry check)
        r_pos = SVector(0.5, 0.0, 0.5)
        r_neg = SVector(-0.5, 0.0, 0.5)
        B_pos = getB_loop(r_pos, loop)
        B_neg = getB_loop(r_neg, loop)

        @test isapprox(B_pos[1], -B_neg[1], rtol = 1.0e-10) &&
            isapprox(B_pos[3], B_neg[3], rtol = 1.0e-10)
    end

    @testset "Configurations" begin
        @testset "getB_tokamak_coil" begin
            # User provided test
            # x, y, z, a, b, ICoils, IPlasma
            val = getB_tokamak_coil(1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0)[1]
            @test val ≈ -1.2473997957952395e-6
        end

        @testset "getB_tokamak_profile" begin
            q_profile(nr) = nr^2 + 2 * nr + 0.5
            val = getB_tokamak_profile(1.0, 1.0, 1.0, q_profile, 2.0, 1.0, 1.0)[1]
            @test val ≈ -0.7666260799054282
        end

        @testset "getB_mirror" begin
            # x, y, z, distance, a, I1
            B = getB_mirror(0.0, 0.0, 0.0, 1.0, 1.0, 1.0)
            @test B[3] ≈ 8.99176285573213e-7
        end

        @testset "getB_bottle" begin
            # x, y, z, distance, a, b, I1, I2
            B = getB_bottle(0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0)
            @test B[3] ≈ 1.5274948162911718e-6

            # Test offset and rotation to verify the transformations apply to entire bottle
            B_offset = getB_bottle(1.0, 2.0, 3.0, 1.0, 1.0, 1.0, 1.0, 1.0; center = SVector(1.0, 2.0, 3.0))
            @test B_offset ≈ B

            B_rot = getB_bottle(0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0; normal = SVector(0.0, 1.0, 0.0))
            @test B_rot[2] ≈ B[3]
            @test abs(B_rot[1]) < 1.0e-15 && abs(B_rot[3]) < 1.0e-15
        end

        @testset "getB_zpinch" begin
            # Check B field at distance r from wire with current I
            # B = mu0 * I / (2 * pi * r)
            x = 1.0
            y = 0.0
            z = 0.0
            I = 1.0
            a = 0.1 # radius

            # Outside wire
            B = getB_zpinch(x, y, z, I, a)
            expected_mag = Magnetostatics.μ₀ * I / (2 * π * x)
            # Direction should be tangent to circle, here B_y
            @test isapprox(B[2], expected_mag, rtol = 1.0e-5)

            # Inside wire
            x_in = 0.05
            B_in = getB_zpinch(x_in, y, z, I, a)
            # B = mu0 * I * r / (2 * pi * a^2)
            expected_in_mag = Magnetostatics.μ₀ * I * x_in / (2 * π * a^2)
            @test isapprox(B_in[2], expected_in_mag, rtol = 1.0e-5)
        end
    end
    @testset "SVector Dispatch" begin
        r = SVector(1.0, 1.0, 1.0)

        # getB_mirror
        B_mirror_s = getB_mirror(r, 1.0, 1.0, 1.0)
        B_mirror_c = getB_mirror(1.0, 1.0, 1.0, 1.0, 1.0, 1.0)
        @test B_mirror_s == B_mirror_c

        # getB_bottle
        B_bottle_s = getB_bottle(r, 1.0, 1.0, 1.0, 1.0, 1.0)
        B_bottle_c = getB_bottle(1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0)
        @test B_bottle_s == B_bottle_c

        c_kw = SVector(0.1, 0.2, 0.3)
        n_kw = SVector(1.0, 0.0, 0.0)
        B_bottle_kw_s = getB_bottle(r, 1.0, 1.0, 1.0, 1.0, 1.0; center = c_kw, normal = n_kw)
        B_bottle_kw_c = getB_bottle(1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0; center = c_kw, normal = n_kw)
        @test B_bottle_kw_s == B_bottle_kw_c

        # getB_tokamak_coil
        B_tok_coil_s = getB_tokamak_coil(r, 1.0, 1.0, 1.0, 1.0)
        B_tok_coil_c = getB_tokamak_coil(1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0)
        @test B_tok_coil_s == B_tok_coil_c

        # getB_tokamak_profile
        q_profile(nr) = nr^2 + 2 * nr + 0.5
        B_tok_prof_s = getB_tokamak_profile(r, q_profile, 2.0, 1.0, 1.0)
        B_tok_prof_c = getB_tokamak_profile(1.0, 1.0, 1.0, q_profile, 2.0, 1.0, 1.0)
        @test B_tok_prof_s == B_tok_prof_c

        # getB_zpinch
        B_zpinch_s = getB_zpinch(r, 1.0, 0.1)
        B_zpinch_c = getB_zpinch(1.0, 1.0, 1.0, 1.0, 0.1)
        @test B_zpinch_s == B_zpinch_c

        # HarrisSheet and Dipole with AbstractVector
        harris = HarrisSheet(1.0, 2.0)
        r_vec = [0.0, 0.0, 0.0]
        @test harris(r_vec) == SVector(0.0, 0.0, 0.0)

        dipole = Dipole(SVector(0.0, 0.0, 1.0))
        @test dipole(r_vec) == SVector(0.0, 0.0, 0.0)

        r_vec_z = [0.0, 0.0, 2.0]
        B_dipole = dipole(r_vec_z)
        @test B_dipole isa SVector
        @test isapprox(B_dipole[3], Magnetostatics.μ0_4π * 2 / 8, rtol = 1.0e-5)

        inf_wire = InfiniteWire(1.0, 0.1)
        B_inf_wire = inf_wire(r_vec)
        @test B_inf_wire isa SVector
    end

    @testset "Tuple Inputs" begin
        r_tuple = (1.0, 1.0, 1.0)

        # HarrisSheet
        harris = HarrisSheet(1.0, 2.0)
        @test harris(r_tuple) isa SVector && harris(r_tuple)[1] ≈ harris(SVector(r_tuple...))[1]

        # Dipole
        dipole = Dipole(SVector(0.0, 0.0, 1.0))
        @test dipole(r_tuple) isa SVector && dipole(r_tuple) ≈ dipole(SVector(r_tuple...))

        # InfiniteWire
        inf_wire = InfiniteWire(1.0, 0.1)
        @test inf_wire(r_tuple) isa SVector && inf_wire(r_tuple) ≈ inf_wire(SVector(r_tuple...))

        # getB_loop
        loop = CurrentLoop(1.0, 1.0, SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0))
        @test getB_loop(r_tuple, loop) isa SVector &&
            getB_loop(r_tuple, loop) ≈ getB_loop(SVector(r_tuple...), loop)

        # getB_mirror
        @test getB_mirror(r_tuple, 1.0, 1.0, 1.0) isa SVector &&
            getB_mirror(r_tuple, 1.0, 1.0, 1.0) ≈ getB_mirror(SVector(r_tuple...), 1.0, 1.0, 1.0)

        # getB_bottle
        @test getB_bottle(r_tuple, 1.0, 1.0, 1.0, 1.0, 1.0) isa SVector &&
            getB_bottle(r_tuple, 1.0, 1.0, 1.0, 1.0, 1.0) ≈ getB_bottle(SVector(r_tuple...), 1.0, 1.0, 1.0, 1.0, 1.0)

        c_kw = SVector(0.1, 0.2, 0.3)
        n_kw = SVector(1.0, 0.0, 0.0)
        @test getB_bottle(r_tuple, 1.0, 1.0, 1.0, 1.0, 1.0; center = c_kw, normal = n_kw) isa SVector &&
            getB_bottle(r_tuple, 1.0, 1.0, 1.0, 1.0, 1.0; center = c_kw, normal = n_kw) ≈ getB_bottle(SVector(r_tuple...), 1.0, 1.0, 1.0, 1.0, 1.0; center = c_kw, normal = n_kw)

        # getB_tokamak_coil
        @test getB_tokamak_coil(r_tuple, 1.0, 1.0, 1.0, 1.0) isa SVector &&
            getB_tokamak_coil(r_tuple, 1.0, 1.0, 1.0, 1.0) ≈ getB_tokamak_coil(SVector(r_tuple...), 1.0, 1.0, 1.0, 1.0)

        # getB_tokamak_profile
        q_profile(nr) = nr^2 + 2 * nr + 0.5
        @test getB_tokamak_profile(r_tuple, q_profile, 2.0, 1.0, 1.0) isa SVector &&
            getB_tokamak_profile(r_tuple, q_profile, 2.0, 1.0, 1.0) ≈ getB_tokamak_profile(SVector(r_tuple...), q_profile, 2.0, 1.0, 1.0)

        # getB_zpinch
        @test getB_zpinch(r_tuple, 1.0, 0.1) isa SVector &&
            getB_zpinch(r_tuple, 1.0, 0.1) ≈ getB_zpinch(SVector(r_tuple...), 1.0, 0.1)
    end

    @testset "NullField" begin
        field = NullField()
        r = SVector(1.0, 2.0, 3.0)
        @test field(r) == SVector(0.0, 0.0, 0.0)
        @test vector_potential(field, r) == SVector(0.0, 0.0, 0.0)
    end

    @testset "AnalyticalMagnetosphere" begin
        # Test basic instantiation with defaults
        mag = AnalyticalMagnetosphere()
        r = SVector(0.0, 0.0, 0.0)
        # All defaults are NullField, so result should be zero
        @test mag(r) == SVector(0.0, 0.0, 0.0)
        @test vector_potential(mag, r) == SVector(0.0, 0.0, 0.0)

        # Test with a simple dipole
        dip = Dipole(SVector(0.0, 0.0, 1.0))
        mag_dip = AnalyticalMagnetosphere(; intrinsic_dipole = dip, mp_standoff = 10.0, has_shock = false)

        # Inside the magnetosphere, at the origin, it should be zero (due to singularity handling in Dipole)
        @test mag_dip(r) == SVector(0.0, 0.0, 0.0)

        # Test field at some distance
        r_test = SVector(1.0, 0.0, 0.0)
        @test isapprox(mag_dip(r_test), dip(r_test), atol = 1.0e-5)

        # Test draped_imf_field
        imf = UniformField(SVector(1.0, 2.0, 3.0))
        r = SVector(10.0, 4.0, 6.0)
        mp_standoff = 10.0
        @test draped_imf_field(imf, r, mp_standoff) ≈ [-0.3, 2.0, 3.0]
        # Test fallback for non-UniformField
        dip = Dipole(SVector(0.0, 0.0, 1.0))
        @test draped_imf_field(dip, r, mp_standoff) == dip(r)
    end

    @testset "Struct Callables" begin
        r = SVector(1.0, 2.0, 3.0)
        loop = CurrentLoop(1.0, 1.0, SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0))

        # CurrentLoopAnalytic check
        field = CurrentLoopAnalytic(loop)
        @test field(r) ≈ getB_loop(r, loop)
        @test field(Tuple(r)) ≈ getB_loop(r, loop)
        @test field(Vector(r)) ≈ getB_loop(r, loop)

        # BiotSavart callable check
        wire = Wire([SVector(0.0, 0.0, -1.0), SVector(0.0, 0.0, 1.0)], 1.0)
        solver = BiotSavart()
        @test solver(wire, r) ≈ solve(solver, wire, r)
        @test solver(wire, Tuple(r)) ≈ solve(solver, wire, r)
        @test solver(wire, Vector(r)) ≈ solve(solver, wire, r)

        # MagneticMirror struct check
        mirror = MagneticMirror(1.0, 1.0, 1.0)
        @test mirror(r) ≈ getB_mirror(r, 1.0, 1.0, 1.0)
        @test mirror(1.0, 2.0, 3.0) ≈ mirror(r)
        dr = zeros(3)
        dr .= mirror(r)
        @test dr ≈ mirror(r)
        @test_throws ArgumentError mirror(dr, r)

        # MagneticBottle struct check
        bottle = MagneticBottle(1.0, 1.0, 0.5, 1.0, 2.0)
        @test bottle(r) ≈ getB_bottle(r, 1.0, 1.0, 0.5, 1.0, 2.0)
        @test bottle(1.0, 2.0, 3.0) ≈ bottle(r)

        # TokamakCoils struct check
        tok_coils = TokamakCoils(1.0, 1.0, 1.0, 1.0)
        @test tok_coils(r) ≈ getB_tokamak_coil(r, 1.0, 1.0, 1.0, 1.0)

        # TokamakProfile struct check
        q_prof(nr) = nr^2 + 2 * nr + 0.5
        tok_prof = TokamakProfile(q_prof, 0.5, 1.0, 1.0)
        r_tok = SVector(1.1, 0.0, 0.1)
        @test tok_prof(r_tok) ≈ getB_tokamak_profile(r_tok, q_prof, 0.5, 1.0, 1.0)
        tok_bdy = TokamakProfile(q_prof, 1.0, 3.0, 2.0)
        @test all(isfinite, tok_bdy(SVector(3.6, 0.0, 0.8)))
        @test_throws OverflowError tok_bdy(SVector(3.7, 0.0, 0.8))

        # ZPinch struct check
        zpinch = ZPinch(1.0, 0.1)
        @test zpinch(r) ≈ getB_zpinch(r, 1.0, 0.1)
        @test zpinch(1.0, 2.0, 3.0) ≈ zpinch(r)
        jz_inside = current_density(zpinch, SVector(0.05, 0.0, 0.0))
        @test jz_inside ≈ SVector(0.0, 0.0, 1.0 / (π * 0.1^2))
        jz_outside = current_density(zpinch, SVector(0.2, 0.0, 0.0))
        @test jz_outside == SVector(0.0, 0.0, 0.0)
        az_test = vector_potential(zpinch, SVector(0.05, 0.0, 0.0))
        @test az_test[1] == 0.0 && az_test[2] == 0.0 && az_test[3] < 0.0
    end
end
