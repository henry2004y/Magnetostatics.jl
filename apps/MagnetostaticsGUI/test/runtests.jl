using LinearAlgebra
using MagnetostaticsCore
using MagnetostaticsGUI
using StaticArrays
using Strata
using Test

@testset "MagnetostaticsGUI" begin
    @testset "Headless CLI and screenshots" begin
        @test run_gui(; args = ["--cpu", "--headless", "--frames=3"]) == Cint(0)
        mktempdir() do tmp
            p1 = joinpath(tmp, "helmholtz.png")
            @test render_screenshot(p1; preset_id = Int32(1))
            @test isfile(p1) && filesize(p1) > 1000
            @test open(io -> read(io, 4), p1) == UInt8[0x89, 0x50, 0x4e, 0x47]

            p2 = joinpath(tmp, "flare_no_slice.png")
            @test render_screenshot(
                p2; preset_id = Int32(5), sidebar_tab = Int32(4), show_slice = false,
            )
            @test isfile(p2) && filesize(p2) > 1000
        end
    end

    @testset "Physics and topology diagnostics" begin
        app_h = AppState(; preset_id = Int32(1))
        @test app_h.metrics.uniformity_pct < 2.0
        @test app_h.metrics.b_center_t > 0.0

        app_a = AppState(; preset_id = Int32(2))
        @test any(np -> !np.is_poloidal && (np.kind === :A || np.kind === :B), app_a.nulls)

        app_m = AppState(; preset_id = Int32(3))
        @test app_m.metrics.mirror_ratio > 1.2
        @test 0.0 < app_m.metrics.loss_cone_deg < 90.0

        app_f = AppState(; preset_id = Int32(5))
        @test any(np -> np.is_poloidal && np.kind === :X_point, app_f.nulls)

        app_s = AppState(; preset_id = Int32(6))
        @test any(np -> np.is_poloidal && np.kind === :O_point, app_s.nulls)
        @test !any(np -> !np.is_poloidal, app_s.nulls)
        op = first(filter(np -> np.is_poloidal && np.kind === :O_point, app_s.nulls))
        @test abs(op.point.x - 1.8) < 1.0e-4
        b_axis = eval_b(app_s.scene, Vec3(0.0, 0.0, 0.15))
        @test all(isnan, (b_axis.x, b_axis.y, b_axis.z))

        @test isnan(app_a.metrics.uniformity_pct)
        @test occursin("N/A", app_a.metrics.summary_str)
        @test app_a.plot_config.default_domain.y_min < 0.0

        # Translated Solov'ev flux tracks source-local center and offset X-Z slice
        s_tr = TopologyScene(; preset_id = Int32(6))
        s_tr.sources[1].center = Vec3(0.5, 0.0, 0.0)
        @test abs(eval_psi(s_tr, 2.3, 0.0, 0.0) - eval_psi(app_s.scene, 1.8, 0.0, 0.0)) <
            1.0e-12
        sl_mid = SliceData(16, 16)
        sl_off = SliceData(16, 16)
        sample_slice!(sl_mid, app_s.scene; plane = Int32(2), qty = Int32(7), frac = 0.5f0)
        sample_slice!(sl_off, app_s.scene; plane = Int32(2), qty = Int32(7), frac = 0.8f0)
        @test maximum(abs.(sl_off.psi_vals .- sl_mid.psi_vals)) > 0.1

        # Marching squares asymptotic decider
        cu = Float64[]
        cv = Float64[]
        grid_pos = [2.0 -1.0; -1.0 2.0]
        MagnetostaticsGUI._extract_contours!(
            cu, cv, [0.0, 1.0], [0.0, 1.0], grid_pos, [0.0],
        )
        @test length(cu) == 4
        # Should isolate negative corners (10 at x=1,y=0 and 01 at x=0,y=1)
        @test abs(cu[1] - 2.0 / 3.0) < 1.0e-12 && abs(cv[2] - 1.0 / 3.0) < 1.0e-12
        empty!(cu); empty!(cv)
        grid_sad = [1.0 -1.0; -1.0 1.0]
        MagnetostaticsGUI._extract_contours!(
            cu, cv, [0.0, 1.0], [0.0, 1.0], grid_sad, [0.0],
        )
        @test length(cu) == 4
        @test abs(cu[1] - 0.5) < 1.0e-12 && abs(cu[2] - 0.5) < 1.0e-12

        for pid in Int32(1):Int32(length(PRESET_NAMES))
            app = AppState(; preset_id = pid)
            @test !isempty(app.lines)
            @test all(isfinite, app.slice.values)
        end
    end

    @testset "Zero-eval expression VM" begin
        for tmpl in MagnetostaticsGUI.EXPR_TEMPLATES
            ok, err, prog = compile_expr_program(tmpl)
            @test ok && isempty(err)
            b = eval_expr_b(prog, SA[0.2, -0.1, 0.3])
            @test all(isfinite, b)
        end
        ok_bad, err_bad, _ = compile_expr_program("Bx = sin(")
        @test !ok_bad && !isempty(err_bad)
    end

    @testset "Exports and project JSON roundtrip" begin
        mktempdir() do tmp
            app = AppState(; preset_id = Int32(5))
            vti_p = joinpath(tmp, "field.vti")
            vtk_p = joinpath(tmp, "field.vtk")
            vtp_p = joinpath(tmp, "lines.vtp")
            csv_p = joinpath(tmp, "cut.csv")
            jl_p = joinpath(tmp, "scene.jl")
            json_p = joinpath(tmp, "project.json")

            @test write_field_vti(vti_p, app.scene, (9, 9, 9))
            @test write_field_vtk(vtk_p, app.scene, (9, 9, 9))
            @test write_geometry_vtp(vtp_p, app.lines)
            @test write_cut_csv(csv_p, app.cut)
            @test write_julia_script(jl_p, app.scene)
            @test save_project_json(json_p, app.scene)

            @test filesize(vti_p) > 500
            @test filesize(vtk_p) > 500
            @test filesize(vtp_p) > 500
            @test filesize(csv_p) > 200
            @test occursin("FLARECoils", read(jl_p, String))

            scene2 = TopologyScene(; preset_id = Int32(1))
            ok, err = load_project_json(json_p, scene2)
            @test ok && isempty(err)
            @test scene2.preset_id == Int32(5)
            @test length(scene2.sources) == length(app.scene.sources)
            @test MagnetostaticsGUI.vnorm(
                eval_b(scene2, Vec3(0.75, 0.0, 0.1)) -
                eval_b(app.scene, Vec3(0.75, 0.0, 0.1))
            ) < 1.0e-12

            # Empty sources array clears destination sources
            empty_scene = TopologyScene(; preset_id = Int32(1))
            empty!(empty_scene.sources)
            empty_scene.use_custom_expr = true
            MagnetostaticsGUI.set_custom_expr!(empty_scene, "Bx = 0\nBy = 0\nBz = 0.015")
            ep = joinpath(tmp, "empty_src.json")
            @test save_project_json(ep, empty_scene)
            dst_scene = TopologyScene(; preset_id = Int32(1))
            ok_e, err_e = load_project_json(ep, dst_scene)
            @test ok_e && isempty(err_e)
            @test isempty(dst_scene.sources)
            @test dst_scene.use_custom_expr

            # --project-in refreshes editor buffer
            shot_in = joinpath(tmp, "proj_in.png")
            @test run_gui(;
                args = ["--cpu", "--headless", "--project-in=$ep", "--screenshot=$shot_in"],
            ) == Cint(0)

            # Invalid custom expression rejects script export
            bad_scene = TopologyScene(; preset_id = Int32(1))
            bad_scene.use_custom_expr = true
            MagnetostaticsGUI.set_custom_expr!(bad_scene, "Bx = sin(")
            @test_throws ArgumentError generate_julia_script(bad_scene)
            @test !write_julia_script(joinpath(tmp, "bad.jl"), bad_scene)

            # Solenoid, Dipole cutoff, TorusKnot + Uniform, and Custom expr scripts
            s_sol = TopologyScene(; preset_id = Int32(1))
            empty!(s_sol.sources)
            add_source!(s_sol, Int32(4)) # SRC_SOLENOID
            sc_sol = generate_julia_script(s_sol)
            @test occursin("CompositeField", sc_sol) && !occursin("Solenoid(", sc_sol)

            s_dip = TopologyScene(; preset_id = Int32(1))
            empty!(s_dip.sources)
            add_source!(s_dip, Int32(5)) # SRC_DIPOLE
            sc_dip = generate_julia_script(s_dip)
            @test occursin("_CallableField", sc_dip)

            s_knot = TopologyScene(; preset_id = Int32(1))
            empty!(s_knot.sources)
            add_source!(s_knot, Int32(7)) # SRC_TORUS_KNOT
            add_source!(s_knot, Int32(6)) # SRC_UNIFORM
            sc_knot = generate_julia_script(s_knot)
            @test occursin("cross(ref, nh)", sc_knot) &&
                occursin("CompositeField((src_1, src_2))", sc_knot)

            s_expr = TopologyScene(; preset_id = Int32(1))
            s_expr.use_custom_expr = true
            MagnetostaticsGUI.set_custom_expr!(s_expr, "Bx = 0\nBy = 0\nBz = 0.005")
            sc_expr = generate_julia_script(s_expr)
            @test occursin("_custom_expr", sc_expr) && occursin("src_expr", sc_expr)
        end
    end

    @testset "WorkerBridge in-memory protocol and Solvers tab" begin
        app = AppState(; preset_id = Int32(1), sidebar_tab = Int32(5))
        ws = app.worker
        wb = worker_connect_inmemory!(ws)
        @test ws.connected
        ws.task_id = WORKER_TASK_FFT
        ws.grid_n = Int32(10)
        @test worker_send_solve!(ws)
        # Changing dropdown before polling must not alter published result metadata
        ws.task_id = WORKER_TASK_POISSON
        ok, cmd = Strata.shm_poll_cmd!(wb)
        @test ok && cmd.kind == Strata.SHM_CMD_SET_PARAM
        sc = Strata.shm_writer_scalars(wb)
        sc[1] = Float64(WORKER_TASK_FFT)
        sc[3] = 4.2
        sc[8] = 0.0
        sc[9] = 1.0
        sc[13] = Float64(WORKER_VIEW_RECON)
        sc[16] = 1.0
        y1 = Strata.shm_writer_ys(wb, 1)
        fill!(y1, 1.0)
        y1[1] = NaN
        Strata.shm_writer_set_meta!(wb, 0.0042, Int64(1), Int32(128), Int32(1))
        Strata.shm_publish!(wb)
        @test worker_poll!(ws)
        @test ws.has_result
        @test ws.solve_count == Int64(1)
        @test occursin("FFTSolver", ws.plot_config.title)
        @test isfinite(ws.plot_config.default_domain.y_min) &&
            isfinite(ws.plot_config.default_domain.y_max)
        @test worker_texture(ws) !== nothing
        mktempdir() do tmp
            ps = joinpath(tmp, "solvers_tab.png")
            @test MagnetostaticsGUI._render_app_to_png!(app, ps)
            @test isfile(ps) && filesize(ps) > 1000
        end
        worker_stop!(ws)
        @test !ws.connected
        @test !ws.has_result
        Strata.shm_close!(wb)
    end

    @testset "Worker view metadata, ring guard, and error log refresh" begin
        @test worker_task_has_uncertainty(WORKER_TASK_RECON_AXI)
        @test worker_task_has_uncertainty(WORKER_TASK_RECON_3D)
        @test !worker_task_has_uncertainty(WORKER_TASK_RECON_GSR)
        @test !worker_task_has_uncertainty(WORKER_TASK_FFT)
        @test !worker_task_has_uncertainty(WORKER_TASK_POISSON)
        @test !worker_task_has_uncertainty(WORKER_TASK_CONDUCTING_SPHERE)

        gsr_views = worker_task_view_names(WORKER_TASK_RECON_GSR)
        @test gsr_views[3] == "Flux |A|"
        @test worker_view_unit(WORKER_TASK_RECON_GSR, WORKER_VIEW_SIGMA) == "T·m"
        @test worker_view_unit(WORKER_TASK_RECON_GSR, WORKER_VIEW_RECON) == "T"
        @test length(worker_task_view_names(WORKER_TASK_FFT)) == 2
        @test worker_normalize_view(WORKER_TASK_FFT, WORKER_VIEW_SIGMA) ==
            WORKER_VIEW_RECON
        @test worker_task_view_names(WORKER_TASK_CONDUCTING_SPHERE) ==
            String["Total |B|", "Induced |B_ind|", "Incident |B_inc|"]

        app = AppState(; preset_id = Int32(1), sidebar_tab = Int32(5))
        ws = app.worker
        wb = worker_connect_inmemory!(ws)

        # Legend label tracks task uncertainty support rather than raw view_mode
        for (tid, vid, expected_lbl) in (
            (WORKER_TASK_RECON_AXI, WORKER_VIEW_SIGMA, "σ|B| [T]"),
            (WORKER_TASK_FFT, WORKER_VIEW_SIGMA, "True / Ref [T]"),
            (WORKER_TASK_CONDUCTING_SPHERE, WORKER_VIEW_SIGMA, "Incident |B_inc| [T]"),
        )
            sc = Strata.shm_writer_scalars(wb)
            sc[1] = Float64(tid)
            sc[13] = Float64(vid)
            sc[16] = 1.0
            Strata.shm_writer_set_meta!(wb, 0.001, Int64(1), Int32(16), Int32(1))
            Strata.shm_publish!(wb)
            @test worker_poll!(ws)
            @test ws.series_views[2].label == expected_lbl
        end

        # Late-arriving error log refreshes error status; new solve clears in_error
        sc = Strata.shm_writer_scalars(wb)
        sc[1] = Float64(WORKER_TASK_FFT)
        sc[16] = -1.0
        Strata.shm_writer_set_meta!(wb, 0.0, Int64(2), Int32(0), Int32(0))
        Strata.shm_publish!(wb)
        @test worker_poll!(ws)
        @test ws.in_error
        @test ws.status_str == "Worker error"
        Strata.shm_push_log!(wb, "boom")
        @test !worker_poll!(ws)
        @test ws.status_str == "Worker error: boom"
        @test worker_send_solve!(ws)
        @test !ws.in_error
        @test startswith(ws.status_str, "Solving ")
        Strata.shm_push_log!(wb, "info")
        @test !worker_poll!(ws)
        @test startswith(ws.status_str, "Solving ")
        while Strata.shm_poll_cmd!(wb)[1]
        end

        # Ring capacity guard rejects solve before enqueueing a partial request
        for _ in 1:9
            @test worker_send_solve!(ws)
        end
        free_before = MagnetostaticsGUI._shm_cmd_ring_free(ws.bridge)
        @test free_before == 1
        @test !worker_send_solve!(ws)
        @test MagnetostaticsGUI._shm_cmd_ring_free(ws.bridge) == 1
        @test Strata.shm_send_cmd!(
            ws.bridge, Strata.ShmCommand(Strata.SHM_CMD_SHUTDOWN),
        )
        worker_stop!(ws)
        Strata.shm_close!(wb)
    end
end
