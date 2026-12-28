@setup_workload begin
    let wire = Wire([SVector(0.0, 0.0, -1.0), SVector(0.0, 0.0, 1.0)], 1.0),
            loop = CurrentLoop(1.0, 1.0, SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0)),
            harris = HarrisSheet(1.0, 1.0),
            dipole = Dipole(SVector(0.0, 1.0, 0.0)),
            mag = AnalyticalMagnetosphere(),
            loop_analytic = CurrentLoopAnalytic(loop),
            r = SVector(0.5, 0.0, 0.0),
            points = [SVector(0.1, 0.1, 0.1)],
            bs_solver = BiotSavart(),
            vp_solver = VectorPotential(),
            fft_solver = FFTSolver(),
            Nx = 8, Ny = 8, Nz = 8,
            dx = 0.1,
            x_grid = collect(range(-1, 1, length = 10)),
            y_grid = collect(range(-1, 1, length = 10)),
            z_grid = collect(range(-1, 1, length = 10))

        J_fft = zeros(3, Nx, Ny, Nz)
        J_fft[3, :, :, :] .= 1.0

        @compile_workload begin
            # BiotSavart
            solve(bs_solver, wire, r)
            for p in points
                solve(bs_solver, wire, p)
            end

            # VectorPotential
            solve(vp_solver, wire, r)
            solve(vp_solver, loop, r)
            solve(vp_solver, harris, r)
            solve(vp_solver, dipole, r)
            solve(vp_solver, mag, r)
            vector_potential(mag, r)

            # Analytical Fields & Field Algebra
            harris(r)
            dipole(r)
            loop_analytic(r)
            mag(r)
            getB_loop(r, loop)
            solenoid = Solenoid(0.5, 1.0, 100.0)
            solenoid(r)
            (dipole + harris)(r)

            # Utilities
            getB_mirror(0.5, 0.0, 0.0, 1.0, 1.0, 1.0)
            getB_bottle(0.5, 0.0, 0.0, 1.0, 1.0, 0.5, 1.0, 1.0)
            getB_tokamak_coil(0.5, 0.0, 0.0, 1.0, 2.0, 1.0, 1.0)
            getB_zpinch(0.5, 0.0, 0.0, 1.0, 0.1)

            # FFT Solver
            solve(fft_solver, J_fft, dx)

            # Poisson Solver
            p_grid = range(-1.0, 1.0; length = 4)
            p_solver = PoissonSolver(p_grid, p_grid, p_grid)
            J_p = zeros(3, 4, 4, 4)
            solve(p_solver, J_p)
            dst_solver = PoissonSolver(p_grid, p_grid, p_grid; alg = DSTFactorization())
            solve(dst_solver, J_p)

            # Grid Field & Topology
            gf = GridMagneticField(zeros(3, 4, 4, 4), p_grid, p_grid, p_grid)
            gf(SVector(0.1, 0.1, 0.1))
            current_density(gf, SVector(0.1, 0.1, 0.1))
            locate_magnetic_null(AntiHelmholtzCoil(1.0, 1.0), SVector(0.05, -0.04, 0.03))

            # Helper set_current_wire!
            J_wire = zeros(3, 10, 10, 10)
            set_current_wire!(
                J_wire, x_grid, y_grid, z_grid,
                SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0), 1.0, 0.1
            )
            set_current_wire(
                x_grid, y_grid, z_grid,
                SVector(0.0, 0.0, 0.0), SVector(0.0, 0.0, 1.0), 1.0, 0.1
            )

            # Discretize loop
            discretize_loop(1.0, 10, 1.0)
            discretize_loop(loop, 10)

            # ConductingCylinder ideal and resistive eddy currents
            bc_cyl = ConductingCylinder(
                1.15, 0.6; n_axial = 8, n_radial = 4,
                resistivity = 7.2e-7, wall_thickness = 9.4e-3
            )
            fl = FLARECoils()
            solve(bc_cyl, fl; screen_ef = false)
            solve_eddy_currents(
                bc_cyl, fl, t -> 1.0, range(0.0, 1.0e-3; length = 3);
                initial_currents = :flux_conserving
            )
        end
    end
end
