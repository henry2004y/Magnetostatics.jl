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

            p3 = joinpath(tmp, "light_mode.png")
            @test render_screenshot(
                p3; preset_id = Int32(1), theme_preset = MagnetostaticsGUI.THEME_LIGHT,
            )
            @test isfile(p3) && filesize(p3) > 1000
        end
    end

    @testset "SDF font atlas and theme tokens" begin
        atlas = MagnetostaticsGUI._load_gui_atlas()
        @test atlas.loaded

        ui = UIContext(atlas, InputState())
        app_light = AppState(; theme_preset = MagnetostaticsGUI.THEME_LIGHT)
        MagnetostaticsGUI._apply_theme_and_density!(ui, app_light)
        lt = light_theme()
        @test ui.theme.text == lt.text
        @test ui.tokens.surface_overlay == theme_tokens(lt).surface_overlay

        app_dark = AppState(; theme_preset = MagnetostaticsGUI.THEME_DARK)
        MagnetostaticsGUI._apply_theme_and_density!(ui, app_dark)
        dt = dark_theme()
        @test ui.theme.text == dt.text
        @test ui.tokens.surface_overlay == theme_tokens(dt).surface_overlay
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
        @test app_f.scene.chamber.enabled
        @test app_f.scene.chamber.tau1_ms > 0.0
        @test any(np -> np.is_poloidal && np.kind === :X_point, app_f.nulls)

        # Toggling vacuum chamber and resistive pulse time updates field
        b_ch = eval_b(app_f.scene, Vec3(0.85, 0.0, 0.0))
        app_f.scene.chamber.time_ms = 20.0
        update_chamber_cache!(app_f.scene)
        b_soak = eval_b(app_f.scene, Vec3(0.85, 0.0, 0.0))
        app_f.scene.chamber.enabled = false
        update_chamber_cache!(app_f.scene)
        b_free = eval_b(app_f.scene, Vec3(0.85, 0.0, 0.0))
        @test MagnetostaticsGUI.vnorm(b_ch - b_free) > 1.0e-4
        @test MagnetostaticsGUI.vnorm(b_soak - b_free) <
            MagnetostaticsGUI.vnorm(b_ch - b_free)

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
            @test occursin("ConductingCylinder", read(jl_p, String))

            scene2 = TopologyScene(; preset_id = Int32(1))
            ok, err = load_project_json(json_p, scene2)
            @test ok && isempty(err)
            @test scene2.preset_id == Int32(5)
            @test scene2.chamber.enabled
            @test scene2.chamber.radius ≈ app.scene.chamber.radius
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

            # Custom expression + conducting chamber is rejected explicitly
            s_expr.chamber = default_chamber(; enabled = true)
            @test_throws ArgumentError generate_julia_script(s_expr)
            @test !write_julia_script(joinpath(tmp, "expr_ch.jl"), s_expr)

            # Dipole + chamber exports vector_potential on _CallableField
            s_dc = TopologyScene(; preset_id = Int32(1))
            empty!(s_dc.sources)
            add_source!(s_dc, Int32(5))
            s_dc.chamber = default_chamber(; enabled = true)
            sc_dc = generate_julia_script(s_dc)
            @test occursin("vector_potential(dip, r)", sc_dc)

            # TorusKnot + chamber exports vector_potential on _CallableField
            s_kc = TopologyScene(; preset_id = Int32(1))
            empty!(s_kc.sources)
            add_source!(s_kc, Int32(7))
            s_kc.chamber = default_chamber(; enabled = true)
            sc_kc = generate_julia_script(s_kc)
            @test occursin("solve(VectorPotential(), wire_1, pos)", sc_kc)

            # Multi-source FLARE + Loop splits fast/slow EF when screen_ef = false
            s_mf = TopologyScene(; preset_id = Int32(5))
            add_source!(s_mf, Int32(1))
            sc_mf = generate_julia_script(s_mf)
            @test occursin("src_1_fast", sc_mf) && occursin("src_1_slow", sc_mf) &&
                occursin("unscreened_field = src_1_slow", sc_mf)

            # JSON load clamps invalid inner_radius >= radius
            s_bad_r = TopologyScene(; preset_id = Int32(5))
            s_bad_r.chamber.radius = 0.5
            s_bad_r.chamber.inner_radius = 0.8
            p_br = joinpath(tmp, "bad_r.json")
            @test save_project_json(p_br, s_bad_r)
            s_ok_r = TopologyScene(; preset_id = Int32(1))
            ok_br, err_br = load_project_json(p_br, s_ok_r)
            @test ok_br && isempty(err_br)
            @test s_ok_r.chamber.inner_radius < s_ok_r.chamber.radius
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
        @test !worker_task_has_uncertainty(WORKER_TASK_CONDUCTING_CYLINDER)

        gsr_views = worker_task_view_names(WORKER_TASK_RECON_GSR)
        @test gsr_views[3] == "Flux |A|"
        @test worker_view_unit(WORKER_TASK_RECON_GSR, WORKER_VIEW_SIGMA) == "T·m"
        @test worker_view_unit(WORKER_TASK_RECON_GSR, WORKER_VIEW_RECON) == "T"
        @test length(worker_task_view_names(WORKER_TASK_FFT)) == 2
        @test worker_normalize_view(WORKER_TASK_FFT, WORKER_VIEW_SIGMA) ==
            WORKER_VIEW_RECON
        @test worker_task_view_names(WORKER_TASK_CONDUCTING_SPHERE) ==
            String["Total |B|", "Induced |B_ind|", "Incident |B_inc|"]
        @test worker_task_view_names(WORKER_TASK_CONDUCTING_CYLINDER) ==
            String["Total |B|", "Induced |B_ind|", "Incident |B_inc|"]

        app = AppState(; preset_id = Int32(1), sidebar_tab = Int32(5))
        ws = app.worker
        wb = worker_connect_inmemory!(ws)

        # Legend label tracks task uncertainty support rather than raw view_mode
        for (tid, vid, expected_lbl) in (
                (WORKER_TASK_RECON_AXI, WORKER_VIEW_SIGMA, "σ|B| [T]"),
                (WORKER_TASK_FFT, WORKER_VIEW_SIGMA, "True / Ref [T]"),
                (WORKER_TASK_CONDUCTING_SPHERE, WORKER_VIEW_SIGMA, "Incident |B_inc| [T]"),
                (
                    WORKER_TASK_CONDUCTING_CYLINDER, WORKER_VIEW_SIGMA,
                    "Incident |B_inc| [T]",
                ),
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

    @testset "MCP Agent Bridge, undo stack, and TestParticleGUI handoff" begin
        mktempdir() do tmp
            app = AppState(; preset_id = Int32(1))
            app.mcp = McpServer(; config_dir = tmp)
            # JSON-RPC initialize, ping, tools/list
            code, resp = MagnetostaticsGUI._handle_mcp_jsonrpc!(
                app.mcp, app,
                "{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"initialize\",\"params\":{}}",
            )
            @test code == 200 && occursin("magnetostatics-gui", resp)
            code, resp = MagnetostaticsGUI._handle_mcp_jsonrpc!(
                app.mcp, app, "{\"jsonrpc\":\"2.0\",\"id\":2,\"method\":\"ping\"}",
            )
            @test code == 200 && occursin("\"result\"", resp)
            code, resp = MagnetostaticsGUI._handle_mcp_jsonrpc!(
                app.mcp, app, "{\"jsonrpc\":\"2.0\",\"id\":3,\"method\":\"tools/list\"}",
            )
            @test code == 200 && occursin("send_to_testparticle", resp)
            @test length(agent_tool_schemas().arr) == 12

            # Dispatch tools and undo
            is_err, _ = dispatch_agent_tool!(
                app, "set_preset",
                MagnetostaticsGUI.j_obj("preset" => MagnetostaticsGUI.j_str("FLARE")),
            )
            @test !is_err && app.scene.preset_id == Int32(5)
            ok_u, _ = undo_agent_edit!(app)
            @test ok_u && app.scene.preset_id == Int32(1)

            is_err, _ = dispatch_agent_tool!(
                app, "manage_sources",
                MagnetostaticsGUI.j_obj(
                    "action" => MagnetostaticsGUI.j_str("add"),
                    "kind" => MagnetostaticsGUI.j_str("Dipole"),
                ),
            )
            @test !is_err && length(app.scene.sources) == 2
            is_err, _ = dispatch_agent_tool!(
                app, "manage_sources",
                MagnetostaticsGUI.j_obj(
                    "action" => MagnetostaticsGUI.j_str("delete"),
                    "id" => MagnetostaticsGUI.j_int(2),
                ),
            )
            @test !is_err && length(app.scene.sources) == 1

            is_err, _ = dispatch_agent_tool!(
                app, "set_analytical_field",
                MagnetostaticsGUI.j_obj(
                    "code" => MagnetostaticsGUI.j_str("Bx = 0\nBy = 0\nBz = 0.02"),
                ),
            )
            @test !is_err && app.scene.use_custom_expr
            is_err, res = dispatch_agent_tool!(
                app, "evaluate_field",
                MagnetostaticsGUI.j_obj(
                    "point" => MagnetostaticsGUI.j_arr(
                        MagnetostaticsGUI.JsonVal[
                            MagnetostaticsGUI.j_num(0.0),
                            MagnetostaticsGUI.j_num(0.0),
                            MagnetostaticsGUI.j_num(0.0),
                        ]
                    ),
                ),
            )
            @test !is_err && occursin("0.02", res.arr[1].obj_vals[2].s)

            shot_p = joinpath(tmp, "mcp_shot.png")
            is_err, _ = dispatch_agent_tool!(
                app, "capture_screenshot",
                MagnetostaticsGUI.j_obj("path" => MagnetostaticsGUI.j_str(shot_p)),
            )
            @test !is_err && isfile(shot_p) && filesize(shot_p) > 1000

            vti_p = joinpath(tmp, "mcp_out.vti")
            is_err, _ = dispatch_agent_tool!(
                app, "export_outputs",
                MagnetostaticsGUI.j_obj(
                    "format" => MagnetostaticsGUI.j_str("vti"),
                    "path" => MagnetostaticsGUI.j_str(vti_p),
                    "resolution" => MagnetostaticsGUI.j_int(9),
                ),
            )
            @test !is_err && isfile(vti_p) && filesize(vti_p) > 400

            # Live TCP server auth, Host guard, and loopback handoff
            @test mcp_server_start!(app.mcp; port = UInt16(0), config_dir = tmp)
            port = app.mcp.port
            tok = app.mcp.token
            try
                function _raw_http(req_str::String)::String
                    ep = Strata.IOPollEndpoint(; rx_capacity = 65536)
                    @assert Strata.io_open_tcp!(
                        ep, "127.0.0.1", port; timeout_ms = Int32(500),
                    )
                    bytes = Vector{UInt8}(codeunits(req_str))
                    for _ in 1:50
                        Strata.io_poll_writable(ep) && break
                        sleep(0.005)
                    end
                    Strata.io_send_tcp(ep, bytes, 0, length(bytes))
                    rx = UInt8[]
                    t0 = time()
                    while time() - t0 < 2.0
                        mcp_server_poll!(app.mcp, app)
                        nr = Strata.io_poll_read!(ep; timeout_ms = Int32(0))
                        if nr > 0
                            append!(rx, ep.rx_buf[1:nr])
                            ok_r, _, _ = MagnetostaticsGUI._parse_http_client_response(
                                rx, length(rx), false,
                            )
                            ok_r && break
                        elseif nr < 0
                            break
                        else
                            sleep(0.005)
                        end
                    end
                    Strata.io_close!(ep)
                    return String(rx)
                end

                hp = "127.0.0.1:" * string(port)
                r_health = _raw_http(
                    "GET /health HTTP/1.1\r\nHost: $hp\r\nConnection: close\r\n\r\n",
                )
                @test occursin("200 OK", r_health) &&
                    occursin("MagnetostaticsGUI", r_health)

                body = "{\"jsonrpc\":\"2.0\",\"id\":9,\"method\":\"ping\"}"
                r_401 = _raw_http(
                    "POST /mcp HTTP/1.1\r\nHost: $hp\r\n" *
                        "Content-Length: $(ncodeunits(body))" *
                        "\r\nConnection: close\r\n\r\n$body",
                )
                @test occursin("401 Unauthorized", r_401)

                r_403 = _raw_http(
                    "POST /mcp HTTP/1.1\r\nHost: evil.example\r\n" *
                        "Authorization: Bearer $tok\r\nContent-Length: $(ncodeunits(body))" *
                        "\r\nConnection: close\r\n\r\n$body",
                )
                @test occursin("403 Forbidden", r_403)

                r_200 = _raw_http(
                    "POST /mcp HTTP/1.1\r\nHost: $hp\r\n" *
                        "Authorization: Bearer $tok\r\nContent-Length: $(ncodeunits(body))" *
                        "\r\nConnection: close\r\n\r\n$body",
                )
                @test occursin("200 OK", r_200) && occursin("\"result\"", r_200)
            finally
                mcp_server_stop!(app.mcp)
            end

            # Handoff offline fallback
            tp_empty = joinpath(tmp, "tp_empty")
            mkpath(tp_empty)
            ho_p = joinpath(tmp, "handoff.vti")
            ok_h, mode_h, _ = send_to_testparticle!(
                app; dims = (9, 9, 9), path = ho_p, tp_config_dir = tp_empty,
            )
            @test ok_h && mode_h == "exported_file" && isfile(ho_p)

            # Handoff live loopback mock TestParticleGUI MCP server
            tp_live = joinpath(tmp, "tp_live")
            mkpath(tp_live)
            mock_srv = Strata.IOPollEndpoint(; rx_capacity = 256)
            @test Strata.io_listen_tcp!(
                mock_srv; host = "127.0.0.1", port = UInt16(0), backlog = Int32(4),
            )
            mport = Strata.io_local_port(mock_srv)
            mtok = "mocktoken12345678"
            write(
                joinpath(tp_live, "agent.json"),
                MagnetostaticsGUI.json_string(
                    MagnetostaticsGUI.j_obj(
                        "port" => MagnetostaticsGUI.j_int(Int64(mport)),
                        "require_auth" => MagnetostaticsGUI.j_bool(true),
                        "token" => MagnetostaticsGUI.j_str(mtok),
                    )
                ),
            )
            got_req = Ref("")
            srv_task = @async begin
                t0 = time()
                while time() - t0 < 5.0
                    if Strata.io_has_pending_accept(mock_srv)
                        cli = Strata.IOPollEndpoint(; rx_capacity = 65536)
                        if Strata.io_accept_tcp!(mock_srv, cli)
                            buf = UInt8[]
                            t1 = time()
                            while time() - t1 < 2.0
                                nr = Strata.io_poll_read!(cli; timeout_ms = Int32(10))
                                nr > 0 && append!(buf, cli.rx_buf[1:nr])
                                s = String(copy(buf))
                                if occursin("\r\n\r\n", s) && occursin("set_field", s)
                                    got_req[] = s
                                    break
                                end
                                nr < 0 && break
                            end
                            rb = "{\"jsonrpc\":\"2.0\",\"id\":1,\"result\":{}}"
                            rstr = "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\n" *
                                "Content-Length: $(ncodeunits(rb))\r\n" *
                                "Connection: close\r\n\r\n$rb"
                            rbytes = Vector{UInt8}(codeunits(rstr))
                            for _ in 1:40
                                Strata.io_poll_writable(cli) && break
                                sleep(0.005)
                            end
                            Strata.io_send_tcp(cli, rbytes, 0, length(rbytes))
                            Strata.io_close!(cli)
                            break
                        end
                    end
                    sleep(0.005)
                end
            end
            ho_live = joinpath(tmp, "handoff_live.vti")
            ok_hl, mode_hl, _ = send_to_testparticle!(
                app; dims = (9, 9, 9), path = ho_live, tp_config_dir = tp_live,
            )
            wait(srv_task)
            Strata.io_close!(mock_srv)
            @test ok_hl && mode_hl == "mcp_live"
            @test occursin("Bearer $mtok", got_req[])
            @test occursin("set_field", got_req[])
            @test occursin("handoff_live.vti", got_req[])

            # Stdio headless line processing
            hbox = AppState[]
            emit, sresp = MagnetostaticsGUI._process_stdio_line!(
                "{\"jsonrpc\":\"2.0\",\"id\":7,\"method\":\"ping\"}", hbox, tp_empty,
            )
            @test emit && occursin("\"result\"", sresp)

            # Failed manage_sources / set_analytical_field must not pollute undo stack
            app_u = AppState(; preset_id = Int32(1))
            n_src0 = length(app_u.scene.sources)
            empty!(app_u.agent_undo_stack)
            err_act, _ = dispatch_agent_tool!(
                app_u, "manage_sources",
                MagnetostaticsGUI.j_obj("action" => MagnetostaticsGUI.j_str("bogus")),
            )
            @test err_act && isempty(app_u.agent_undo_stack)
            err_id, _ = dispatch_agent_tool!(
                app_u, "manage_sources",
                MagnetostaticsGUI.j_obj(
                    "action" => MagnetostaticsGUI.j_str("delete"),
                    "id" => MagnetostaticsGUI.j_int(99),
                ),
            )
            @test err_id && isempty(app_u.agent_undo_stack)
            err_last, _ = dispatch_agent_tool!(
                app_u, "manage_sources",
                MagnetostaticsGUI.j_obj(
                    "action" => MagnetostaticsGUI.j_str("delete"),
                    "id" => MagnetostaticsGUI.j_int(1),
                ),
            )
            @test err_last && isempty(app_u.agent_undo_stack) &&
                length(app_u.scene.sources) == n_src0
            err_expr, _ = dispatch_agent_tool!(
                app_u, "set_analytical_field",
                MagnetostaticsGUI.j_obj(
                    "code" => MagnetostaticsGUI.j_str("Bx = sin("),
                ),
            )
            @test err_expr && isempty(app_u.agent_undo_stack) &&
                !app_u.scene.use_custom_expr

            # evaluate_field uses 3-arg eval_psi on translated Solov'ev
            app_sol = AppState(; preset_id = Int32(6))
            app_sol.scene.sources[1].center = Vec3(0.5, 0.0, 0.0)
            err_ev, res_ev = dispatch_agent_tool!(
                app_sol, "evaluate_field",
                MagnetostaticsGUI.j_obj(
                    "point" => MagnetostaticsGUI.j_arr(
                        MagnetostaticsGUI.JsonVal[
                            MagnetostaticsGUI.j_num(2.3),
                            MagnetostaticsGUI.j_num(0.0),
                            MagnetostaticsGUI.j_num(0.0),
                        ]
                    ),
                ),
            )
            @test !err_ev
            ev_txt = MagnetostaticsGUI.j_str_field(res_ev.arr[1], "text", "")
            ok_ev, _, ev_json = MagnetostaticsGUI.json_parse(ev_txt)
            @test ok_ev
            ev_samples = MagnetostaticsGUI.j_get(ev_json, "samples").arr
            psi_ev = MagnetostaticsGUI.j_f64_field(ev_samples[1], "psi", NaN)
            psi_ref = eval_psi(app_sol.scene, 2.3, 0.0, 0.0)
            @test isfinite(psi_ev) && abs(psi_ev - psi_ref) < 1.0e-12

            # send_to_testparticle! falls back when HTTP 200 reports RPC isError
            tp_err = joinpath(tmp, "tp_err")
            mkpath(tp_err)
            mock_err = Strata.IOPollEndpoint(; rx_capacity = 256)
            @test Strata.io_listen_tcp!(
                mock_err; host = "127.0.0.1", port = UInt16(0), backlog = Int32(4),
            )
            eport = Strata.io_local_port(mock_err)
            write(
                joinpath(tp_err, "agent.json"),
                MagnetostaticsGUI.json_string(
                    MagnetostaticsGUI.j_obj(
                        "port" => MagnetostaticsGUI.j_int(Int64(eport)),
                        "require_auth" => MagnetostaticsGUI.j_bool(false),
                    )
                ),
            )
            err_task = @async begin
                t0 = time()
                while time() - t0 < 5.0
                    if Strata.io_has_pending_accept(mock_err)
                        cli = Strata.IOPollEndpoint(; rx_capacity = 65536)
                        if Strata.io_accept_tcp!(mock_err, cli)
                            t1 = time()
                            buf = UInt8[]
                            while time() - t1 < 2.0
                                nr = Strata.io_poll_read!(cli; timeout_ms = Int32(10))
                                nr > 0 && append!(buf, cli.rx_buf[1:nr])
                                occursin("\r\n\r\n", String(copy(buf))) && break
                                nr < 0 && break
                            end
                            rb = "{\"jsonrpc\":\"2.0\",\"id\":1," *
                                "\"result\":{\"isError\":true}}"
                            rstr = "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\n" *
                                "Content-Length: $(ncodeunits(rb))\r\n" *
                                "Connection: close\r\n\r\n$rb"
                            rbytes = Vector{UInt8}(codeunits(rstr))
                            for _ in 1:40
                                Strata.io_poll_writable(cli) && break
                                sleep(0.005)
                            end
                            Strata.io_send_tcp(cli, rbytes, 0, length(rbytes))
                            Strata.io_close!(cli)
                            break
                        end
                    end
                    sleep(0.005)
                end
            end
            ho_err = joinpath(tmp, "handoff_err.vti")
            ok_he, mode_he, _ = send_to_testparticle!(
                app; dims = (9, 9, 9), path = ho_err, tp_config_dir = tp_err,
            )
            wait(err_task)
            Strata.io_close!(mock_err)
            @test ok_he && mode_he == "exported_file" && isfile(ho_err)

            # _read_live_agent_discovery ignores dead PID entries
            dead_dir = joinpath(tmp, "tp_dead")
            mkpath(dead_dir)
            dead_pid = Int32(99999999)
            write(
                joinpath(dead_dir, "agent.json"),
                MagnetostaticsGUI.json_string(
                    MagnetostaticsGUI.j_obj(
                        "pid" => MagnetostaticsGUI.j_int(Int64(dead_pid)),
                        "port" => MagnetostaticsGUI.j_int(47321),
                        "require_auth" => MagnetostaticsGUI.j_bool(false),
                    )
                ),
            )
            found_dead, _, _ = MagnetostaticsGUI._read_live_agent_discovery(dead_dir)
            if !Strata._shm_pid_alive(dead_pid)
                @test !found_dead
            end

            # manage_sources(add, enabled=false) keeps new source disabled
            app_dis = AppState(; preset_id = Int32(1))
            b_before = eval_b(app_dis.scene, Vec3(0.0, 0.0, 0.0))
            err_dis, _ = dispatch_agent_tool!(
                app_dis, "manage_sources",
                MagnetostaticsGUI.j_obj(
                    "action" => MagnetostaticsGUI.j_str("add"),
                    "kind" => MagnetostaticsGUI.j_str("Uniform"),
                    "current" => MagnetostaticsGUI.j_num(1.0),
                    "enabled" => MagnetostaticsGUI.j_bool(false),
                ),
            )
            @test !err_dis
            @test length(app_dis.scene.sources) == 2
            @test !app_dis.scene.sources[2].enabled
            b_after = eval_b(app_dis.scene, Vec3(0.0, 0.0, 0.0))
            @test MagnetostaticsGUI.vnorm(b_after - b_before) < 1.0e-12

            # Private atomic token & discovery writes leave no temp files
            sec_dir = joinpath(tmp, "sec_cfg")
            @test MagnetostaticsGUI.save_agent_token!(sec_dir, "0123456789abcdef")
            tok_f = joinpath(sec_dir, "agent_token")
            @test isfile(tok_f)
            @test readdir(sec_dir) == String["agent_token"]
            sec_srv = McpServer(; config_dir = sec_dir)
            sec_srv.active = true
            sec_srv.port = UInt16(47399)
            sec_srv.owner_id = "inst1"
            sec_srv.token = "0123456789abcdef"
            @test MagnetostaticsGUI._write_agent_discovery!(sec_srv)
            disc_f = joinpath(sec_dir, "agent.json")
            @test isfile(disc_f)
            @test sort!(readdir(sec_dir)) == String["agent.json", "agent_token"]
            if !Sys.iswindows()
                @test (filemode(tok_f) & 0o777) == 0o600
                @test (filemode(disc_f) & 0o777) == 0o600
            end

            # Non-blocking GUI handoff completes via poll_testparticle_handoff!
            tp_nb = joinpath(tmp, "tp_nb")
            mkpath(tp_nb)
            mock_nb = Strata.IOPollEndpoint(; rx_capacity = 256)
            @test Strata.io_listen_tcp!(
                mock_nb; host = "127.0.0.1", port = UInt16(0), backlog = Int32(4),
            )
            nb_port = Strata.io_local_port(mock_nb)
            write(
                joinpath(tp_nb, "agent.json"),
                MagnetostaticsGUI.json_string(
                    MagnetostaticsGUI.j_obj(
                        "port" => MagnetostaticsGUI.j_int(Int64(nb_port)),
                        "require_auth" => MagnetostaticsGUI.j_bool(false),
                    )
                ),
            )
            nb_task = @async begin
                t0 = time()
                while time() - t0 < 5.0
                    if Strata.io_has_pending_accept(mock_nb)
                        cli = Strata.IOPollEndpoint(; rx_capacity = 65536)
                        if Strata.io_accept_tcp!(mock_nb, cli)
                            t1 = time()
                            buf = UInt8[]
                            while time() - t1 < 2.0
                                nr = Strata.io_poll_read!(cli; timeout_ms = Int32(10))
                                nr > 0 && append!(buf, cli.rx_buf[1:nr])
                                occursin("\r\n\r\n", String(copy(buf))) && break
                                nr < 0 && break
                            end
                            rb = "{\"jsonrpc\":\"2.0\",\"id\":1,\"result\":{}}"
                            rstr = "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\n" *
                                "Content-Length: $(ncodeunits(rb))\r\n" *
                                "Connection: close\r\n\r\n$rb"
                            rbytes = Vector{UInt8}(codeunits(rstr))
                            for _ in 1:40
                                Strata.io_poll_writable(cli) && break
                                sleep(0.005)
                            end
                            Strata.io_send_tcp(cli, rbytes, 0, length(rbytes))
                            Strata.io_close!(cli)
                            break
                        end
                    end
                    sleep(0.005)
                end
            end
            ho_nb = joinpath(tmp, "handoff_nb.vti")
            start_msg = MagnetostaticsGUI.start_testparticle_handoff!(
                app; dims = (9, 9, 9), path = ho_nb, tp_config_dir = tp_nb,
            )
            @test startswith(start_msg, "Sending ")
            @test app.handoff.active
            done_nb = false
            t_nb = time()
            while time() - t_nb < 5.0
                if MagnetostaticsGUI.poll_testparticle_handoff!(app)
                    done_nb = true
                    break
                end
                sleep(0.01)
            end
            wait(nb_task)
            Strata.io_close!(mock_nb)
            @test done_nb && !app.handoff.active
            @test occursin("Sent ", app.status_msg) &&
                occursin("live TestParticleGUI", app.status_msg)

            # Re-entry guard and pipelined capture_screenshot + ping ordering
            @test mcp_server_start!(app.mcp; port = UInt16(0), config_dir = tmp)
            try
                app.mcp.in_poll = true
                @test mcp_server_poll!(app.mcp, app) == Int32(0)
                app.mcp.in_poll = false

                pipe_shot = joinpath(tmp, "pipe_shot.png")
                esc_shot = replace(pipe_shot, "\\" => "\\\\")
                b1 = "{\"jsonrpc\":\"2.0\",\"id\":101,\"method\":\"tools/call\"," *
                    "\"params\":{\"name\":\"capture_screenshot\"," *
                    "\"arguments\":{\"path\":\"$esc_shot\"}}}"
                b2 = "{\"jsonrpc\":\"2.0\",\"id\":102,\"method\":\"ping\"}"
                hp = "127.0.0.1:$(app.mcp.port)"
                tok = app.mcp.token
                req_all = "POST /mcp HTTP/1.1\r\nHost: $hp\r\n" *
                    "Authorization: Bearer $tok\r\n" *
                    "Content-Length: $(ncodeunits(b1))\r\n" *
                    "Connection: keep-alive\r\n\r\n$b1" *
                    "POST /mcp HTTP/1.1\r\nHost: $hp\r\n" *
                    "Authorization: Bearer $tok\r\n" *
                    "Content-Length: $(ncodeunits(b2))\r\n" *
                    "Connection: close\r\n\r\n$b2"
                cli = Strata.IOPollEndpoint(; rx_capacity = 65536)
                @test Strata.io_open_tcp!(
                    cli, "127.0.0.1", app.mcp.port;
                    timeout_ms = Int32(1000)
                )
                rb = Vector{UInt8}(codeunits(req_all))
                Strata.io_send_tcp(cli, rb, 0, length(rb))
                resp_buf = UInt8[]
                t_p = time()
                while time() - t_p < 10.0
                    mcp_server_poll!(app.mcp, app)
                    nr = Strata.io_poll_read!(cli; timeout_ms = Int32(10))
                    nr > 0 && append!(resp_buf, cli.rx_buf[1:nr])
                    nr < 0 && break
                    s_cur = String(copy(resp_buf))
                    occursin("\"id\":101", s_cur) && occursin("\"id\":102", s_cur) && break
                end
                Strata.io_close!(cli)
                resp_s = String(copy(resp_buf))
                idx1 = findfirst("\"id\":101", resp_s)
                idx2 = findfirst("\"id\":102", resp_s)
                @test idx1 !== nothing && idx2 !== nothing && first(idx1) < first(idx2)
                @test isfile(pipe_shot) && filesize(pipe_shot) > 1000
            finally
                mcp_server_stop!(app.mcp)
            end
        end
    end

    @testset "Permanent magnet sources and preset" begin
        M0 = 1.0e6
        b_cube_ref = (2.0 / 3.0) * MagnetostaticsCore.μ₀ * M0

        # SphereMagnet: uniform interior, exact dipole exterior, finite psi, script export
        s_sph = TopologyScene(; preset_id = Int32(1))
        empty!(s_sph.sources)
        add_source!(s_sph, MagnetostaticsGUI.SRC_SPHERE_MAGNET)
        b_in = eval_b(s_sph, Vec3(0.1, -0.05, 0.08))
        @test isapprox(b_in.z, b_cube_ref; rtol = 1.0e-12)
        @test abs(b_in.x) < 1.0e-12 && abs(b_in.y) < 1.0e-12
        R_sph = s_sph.sources[1].radius
        dip_ref = Dipole(SA[0.0, 0.0, (4.0 * π / 3.0) * R_sph^3 * M0])
        b_out = eval_b(s_sph, Vec3(0.8, 0.3, -0.2))
        b_dip = dip_ref(SA[0.8, 0.3, -0.2])
        @test isapprox(SVector(b_out.x, b_out.y, b_out.z), b_dip; rtol = 1.0e-12)
        @test isfinite(eval_psi(s_sph, 0.25, 0.0, 0.1))
        @test isfinite(eval_psi(s_sph, 0.8, 0.0, 0.2))
        @test occursin("SphereMagnet(", generate_julia_script(s_sph))

        # Transverse magnetization and off-axis center contribute to SphereMagnet flux
        s_sph.sources[1].normal = Vec3(1.0, 0.0, 0.0)
        s_sph.sources[1].center = Vec3(0.1, -0.2, 0.05)
        dip_off = Dipole(
            SA[(4.0 * π / 3.0) * R_sph^3 * M0, 0.0, 0.0], SA[0.1, -0.2, 0.05],
        )
        psi_sph_ext = eval_psi(s_sph, 0.8, 0.0, 0.2)
        psi_dip_ref = 0.8 * vector_potential(dip_off, SA[0.8, 0.0, 0.2])[2]
        @test abs(psi_sph_ext) > 0.0
        @test isapprox(psi_sph_ext, psi_dip_ref; rtol = 1.0e-12)
        r_in_rel = SA[0.2, 0.0, 0.1] - SA[0.1, -0.2, 0.05]
        psi_in_ref = 0.2 * (
            (MagnetostaticsCore.μ₀ / 3.0) * cross(SA[M0, 0.0, 0.0], r_in_rel)
        )[2]
        @test isapprox(eval_psi(s_sph, 0.2, 0.0, 0.1), psi_in_ref; rtol = 1.0e-12)

        # CylinderMagnet: exact on-axis formula, finite off-axis B & psi, script export
        s_cyl = TopologyScene(; preset_id = Int32(1))
        empty!(s_cyl.sources)
        add_source!(s_cyl, MagnetostaticsGUI.SRC_CYLINDER_MAGNET)
        R_cyl = s_cyl.sources[1].radius
        L_cyl = s_cyl.sources[1].sep_or_len
        b_cyl0 = eval_b(s_cyl, Vec3(0.0, 0.0, 0.0))
        b_cyl_ref = MagnetostaticsCore.μ₀ * M0 * (0.5 * L_cyl) /
            hypot(0.5 * L_cyl, R_cyl)
        @test isapprox(b_cyl0.z, b_cyl_ref; rtol = 1.0e-12)
        b_cyl_off = eval_b(s_cyl, Vec3(0.45, -0.2, 0.35))
        @test all(isfinite, (b_cyl_off.x, b_cyl_off.y, b_cyl_off.z))
        psi_cyl_pos = eval_psi(s_cyl, 0.45, 0.0, 0.35)
        @test isfinite(psi_cyl_pos) && abs(psi_cyl_pos) > 0.0
        s_cyl.sources[1].normal = Vec3(0.0, 0.0, -1.0)
        @test isapprox(eval_psi(s_cyl, 0.45, 0.0, 0.35), -psi_cyl_pos; rtol = 1.0e-12)
        s_cyl.sources[1].normal = Vec3(1.0, 0.0, 0.0)
        s_cyl.sources[1].center = Vec3(0.1, -0.1, 0.05)
        psi_cyl_tr = eval_psi(s_cyl, 0.45, 0.0, 0.35)
        @test isfinite(psi_cyl_tr) && abs(psi_cyl_tr) > 0.0
        @test occursin("CylinderMagnet(", generate_julia_script(s_cyl))

        # CuboidMagnet: cube identity, edge-extension smoothness (PR #115), demag trace
        s_cub = TopologyScene(; preset_id = Int32(9))
        @test s_cub.sources[1].kind == MagnetostaticsGUI.SRC_CUBOID_MAGNET
        cube_src = s_cub.sources[1]
        cube_src.radius = 0.8
        cube_src.p1 = 0.8
        cube_src.sep_or_len = 0.8
        @test isapprox(eval_b(s_cub, Vec3(0.0, 0.0, 0.0)).z, b_cube_ref; rtol = 1.0e-12)

        # General cuboid: demagnetization trace sum Nx + Ny + Nz = 1
        lx, ly, lz = 0.6, 1.0, 1.4
        s_d = TopologyScene(; preset_id = Int32(9))
        sd = s_d.sources[1]
        sd.radius = lx; sd.p1 = ly; sd.sep_or_len = lz
        sd.normal = Vec3(0.0, 0.0, 1.0)
        bz_c = eval_b(s_d, Vec3(0.0, 0.0, 0.0)).z
        # Same cuboid with M along local z rotated to world x and world y
        sd.radius = lz; sd.p1 = ly; sd.sep_or_len = lx
        sd.normal = Vec3(1.0, 0.0, 0.0)
        bx_c = eval_b(s_d, Vec3(0.0, 0.0, 0.0)).x
        sd.radius = lx; sd.p1 = lz; sd.sep_or_len = ly
        sd.normal = Vec3(0.0, 1.0, 0.0)
        by_c = eval_b(s_d, Vec3(0.0, 0.0, 0.0)).y
        @test isapprox(
            (bx_c + by_c + bz_c) / (MagnetostaticsCore.μ₀ * M0), 2.0; rtol = 1.0e-12,
        )

        # PR #115: smooth evaluation along cuboid edge extension
        s_edge = TopologyScene(; preset_id = Int32(9))
        se = s_edge.sources[1]
        se.radius = lx; se.p1 = ly; se.sep_or_len = lz
        pt_e = Vec3(0.5 * lx, 0.5 * ly, 1.2)
        b_on = eval_b(s_edge, pt_e)
        b_off = eval_b(s_edge, Vec3(pt_e.x + 1.0e-9, pt_e.y + 1.0e-9, pt_e.z + 1.0e-9))
        @test isapprox(
            SVector(b_on.x, b_on.y, b_on.z),
            SVector(b_off.x, b_off.y, b_off.z);
            rtol = 1.0e-7,
        )
        b_face = eval_b(s_edge, Vec3(0.0, 0.0, 0.5 * lz))
        b_in_f = eval_b(s_edge, Vec3(0.0, 0.0, 0.5 * lz - 1.0e-8))
        b_out_f = eval_b(s_edge, Vec3(0.0, 0.0, 0.5 * lz + 1.0e-8))
        @test isapprox(b_face.z, 0.5 * (b_in_f.z + b_out_f.z); rtol = 1.0e-7)
        @test occursin("CuboidMagnet(", generate_julia_script(s_edge))

        # Rotated cuboid emits rotation matrix in exported script
        st, ct = sincos(0.5)
        se.normal = Vec3(st, 0.0, ct)
        b_rot = eval_b(s_edge, Vec3(0.4, 0.1, 0.9))
        @test all(isfinite, (b_rot.x, b_rot.y, b_rot.z))
        sc_rot = generate_julia_script(s_edge)
        @test occursin("CuboidMagnet(", sc_rot) && occursin("rotation = rot", sc_rot)

        # JSON roundtrip with all three magnet sources + headless screenshot of preset 9
        mktempdir() do tmp
            s_all = TopologyScene(; preset_id = Int32(9))
            add_source!(s_all, MagnetostaticsGUI.SRC_SPHERE_MAGNET)
            add_source!(s_all, MagnetostaticsGUI.SRC_CYLINDER_MAGNET)
            jp = joinpath(tmp, "magnets.json")
            @test save_project_json(jp, s_all)
            s_rt = TopologyScene(; preset_id = Int32(1))
            ok, err = load_project_json(jp, s_rt)
            @test ok && isempty(err)
            @test s_rt.preset_id == Int32(9)
            @test length(s_rt.sources) == 3
            pt_q = Vec3(0.45, -0.25, 0.8)
            @test MagnetostaticsGUI.vnorm(
                eval_b(s_rt, pt_q) - eval_b(s_all, pt_q)
            ) < 1.0e-12

            shot_p = joinpath(tmp, "cuboid_magnet.png")
            @test render_screenshot(shot_p; preset_id = Int32(9))
            @test isfile(shot_p) && filesize(shot_p) > 1000

            # CuboidMagnet + conducting chamber is rejected during script export
            s_edge.chamber = default_chamber(; enabled = true)
            @test_throws ArgumentError generate_julia_script(s_edge)
            @test !write_julia_script(joinpath(tmp, "cub_ch.jl"), s_edge)
            s_edge.sources[1].enabled = false
            @test occursin("ConductingCylinder", generate_julia_script(s_edge))
        end
    end
end
