const MAX_AGENT_UNDO = 10

function capture_agent_snapshot(app::AppState, label::String)::AgentSnapshot
    return AgentSnapshot(
        label,
        copy_scene(app.scene),
        app.slice_plane,
        app.slice_qty,
        app.slice_frac,
        app.n_seeds,
        app.show_slice,
        app.show_metrics,
        app.show_contours,
        app.show_roi,
        app.sidebar_tab,
        app.theme_preset,
    )
end

function _push_agent_snapshot!(app::AppState, label::String)::Nothing
    snap = capture_agent_snapshot(app, label)
    push!(app.agent_undo_stack, snap)
    while length(app.agent_undo_stack) > MAX_AGENT_UNDO
        popfirst!(app.agent_undo_stack)
    end
    return nothing
end

function _restore_agent_snapshot!(app::AppState, snap::AgentSnapshot)::Nothing
    app.scene = copy_scene(snap.scene)
    app.slice_plane = snap.slice_plane
    app.slice_qty = snap.slice_qty
    app.slice_frac = snap.slice_frac
    app.n_seeds = snap.n_seeds
    app.show_slice = snap.show_slice
    app.show_metrics = snap.show_metrics
    app.show_contours = snap.show_contours
    app.show_roi = snap.show_roi
    app.sidebar_tab = snap.sidebar_tab
    app.theme_preset = snap.theme_preset
    app.code_buf = CodeBuffer(app.scene.expr_code; capacity = 16384)
    recompute_all!(app)
    return nothing
end

function undo_agent_edit!(app::AppState)::Tuple{Bool, String}
    isempty(app.agent_undo_stack) && return false, "Nothing to undo."
    snap = pop!(app.agent_undo_stack)
    _restore_agent_snapshot!(app, snap)
    app.agent_last_action = "Undid: " * snap.label
    app.status_msg = app.agent_last_action
    return true, snap.label
end

function _tool_text_result(msg::String; is_error::Bool = false)::Tuple{Bool, JsonVal}
    content = j_arr(JsonVal[j_obj("type" => j_str("text"), "text" => j_str(msg))])
    return is_error, content
end

function _tool_json_result(val::JsonVal; is_error::Bool = false)::Tuple{Bool, JsonVal}
    return _tool_text_result(json_string(val); is_error = is_error)
end

function _match_choice(
        v::JsonVal, names::Vector{String}, default_idx::Int32 = Int32(0),
    )::Int32
    if v.kind == J_NUM
        iv = v.is_int ? v.i : round(Int64, v.n)
        if 1 <= iv <= length(names)
            return Int32(iv)
        end
        return default_idx
    elseif v.kind == J_STR
        key = lowercase(String(strip(v.s)))
        for i in eachindex(names)
            lowercase(names[i]) == key && return Int32(i)
        end
        for i in eachindex(names)
            occursin(key, lowercase(names[i])) && return Int32(i)
        end
    end
    return default_idx
end

function _source_to_json(s::SourceSpec, idx::Int)::JsonVal
    kidx = clamp(Int(s.kind), 1, length(SOURCE_KIND_NAMES))
    return j_obj(
        "id" => j_int(idx),
        "kind" => j_str(SOURCE_KIND_NAMES[kidx]),
        "kind_id" => j_int(s.kind),
        "enabled" => j_bool(s.enabled),
        "label" => j_str(s.label),
        "center" => j_arr(JsonVal[j_num(s.center.x), j_num(s.center.y), j_num(s.center.z)]),
        "normal" => j_arr(JsonVal[j_num(s.normal.x), j_num(s.normal.y), j_num(s.normal.z)]),
        "radius" => j_num(s.radius),
        "sep_or_len" => j_num(s.sep_or_len),
        "current" => j_num(s.current),
    )
end

function _null_to_json(np::NullPointInfo)::JsonVal
    return j_obj(
        "kind" => j_str(string(np.kind)),
        "is_poloidal" => j_bool(np.is_poloidal),
        "point" => j_arr(JsonVal[j_num(np.point.x), j_num(np.point.y), j_num(np.point.z)]),
        "residual" => j_num(np.residual),
    )
end

function _state_json(app::AppState)::JsonVal
    pidx = clamp(Int(app.scene.preset_id), 1, length(PRESET_NAMES))
    s_arr = JsonVal[
        _source_to_json(app.scene.sources[i], i) for i in eachindex(app.scene.sources)
    ]
    n_arr = JsonVal[_null_to_json(np) for np in app.nulls]
    return j_obj(
        "preset_id" => j_int(app.scene.preset_id),
        "preset_name" => j_str(PRESET_NAMES[pidx]),
        "sources" => j_arr(s_arr),
        "use_custom_expr" => j_bool(app.scene.use_custom_expr),
        "expr_ok" => j_bool(app.scene.expr_ok),
        "slice_plane" => j_str(SLICE_PLANE_NAMES[Int(app.slice_plane)]),
        "slice_qty" => j_str(SLICE_QTY_NAMES[Int(app.slice_qty)]),
        "slice_frac" => j_num(app.slice_frac),
        "n_seeds" => j_int(app.n_seeds),
        "metrics" => j_obj(
            "b_center_t" => j_num(app.metrics.b_center_t),
            "b_min_t" => j_num(app.metrics.b_min_t),
            "b_max_t" => j_num(app.metrics.b_max_t),
            "mirror_ratio" => j_num(app.metrics.mirror_ratio),
            "loss_cone_deg" => j_num(app.metrics.loss_cone_deg),
            "uniformity_pct" => j_num(app.metrics.uniformity_pct),
            "summary" => j_str(app.metrics.summary_str),
        ),
        "nulls" => j_arr(n_arr),
        "worker_connected" => j_bool(app.worker.connected),
        "worker_has_result" => j_bool(app.worker.has_result),
        "worker_status" => j_str(app.worker.status_str),
        "undo_depth" => j_int(length(app.agent_undo_stack)),
    )
end

function _build_testparticle_body(out_path::String)::String
    call_obj = j_obj(
        "jsonrpc" => j_str("2.0"),
        "id" => j_int(1),
        "method" => j_str("tools/call"),
        "params" => j_obj(
            "name" => j_str("set_field"),
            "arguments" => j_obj(
                "source" => j_str("file"),
                "path" => j_str(out_path),
            ),
        ),
    )
    return json_string(call_obj)
end

function _build_testparticle_request(
        port::UInt16, token::String, out_path::String,
    )::Vector{UInt8}
    body_str = _build_testparticle_body(out_path)
    req_io = IOBuffer()
    write(req_io, "POST /mcp HTTP/1.1\r\n")
    write(req_io, "Host: 127.0.0.1:")
    print(req_io, port)
    write(req_io, "\r\nContent-Type: application/json\r\n")
    write(req_io, "Accept: application/json, text/event-stream\r\n")
    isempty(token) || write(req_io, "Authorization: Bearer " * token * "\r\n")
    write(req_io, "Content-Length: ")
    print(req_io, ncodeunits(body_str))
    write(req_io, "\r\nConnection: close\r\n\r\n")
    write(req_io, body_str)
    return take!(req_io)
end

function _interpret_testparticle_response(
        out_path::String, port::UInt16, status::Int, resp::String,
    )::Tuple{Bool, String, String}
    if status == 200
        ok_p, _, rval = json_parse(resp)
        rpc_err = !ok_p || rval.kind != J_OBJ || j_has(rval, "error") ||
            (
            j_has(rval, "result") &&
                j_bool_field(j_get(rval, "result"), "isError", false)
        )
        if !rpc_err
            msg = "Sent " * out_path * " to live TestParticleGUI (port " *
                string(port) * ")"
            return true, "mcp_live", msg
        end
        msg = "Exported " * out_path * " (TestParticleGUI RPC error)"
        return true, "exported_file", msg * " | " * resp
    end
    msg = "Exported " * out_path * " (TestParticleGUI HTTP " * string(status) * ")"
    return true, "exported_file", msg * " | " * resp
end

function _offline_handoff_msg(out_path::String)::String
    tp_bin = Sys.which("testparticle-gui")
    if tp_bin !== nothing
        return "Exported " * out_path * " (load in TestParticleGUI: " * tp_bin * ")"
    end
    return "Exported " * out_path * " (open TestParticleGUI to load .vti)"
end

function send_to_testparticle!(
        app::AppState;
        dims::NTuple{3, Int} = (25, 25, 25),
        path::String = "",
        tp_config_dir::String = _default_testparticle_config_dir(),
    )::Tuple{Bool, String, String}
    out_path = isempty(strip(path)) ?
        joinpath(_default_user_dir(), "magnetostatics_handoff.vti") :
        abspath(strip(path))
    ok_vti = write_field_vti(out_path, app.scene, dims)
    ok_vti || return false, "export_failed", "Failed to export .vti to " * out_path

    found, port, tok = _read_live_agent_discovery(tp_config_dir)
    if found
        body = _build_testparticle_body(out_path)
        outcome, status, resp = _http_post_mcp(port, tok, body)
        if outcome == MCP_FWD_OK
            ok, mode, detail = _interpret_testparticle_response(
                out_path, port, status, resp,
            )
            app.status_msg = mode == "mcp_live" ? detail :
                split(detail, " | ")[1]
            return ok, mode, detail
        end
        app.status_msg = "Exported " * out_path *
            " (TestParticleGUI unreachable)"
        return true, "exported_file", app.status_msg
    end

    msg = _offline_handoff_msg(out_path)
    app.status_msg = msg
    return true, "exported_file", msg
end

function start_testparticle_handoff!(
        app::AppState;
        dims::NTuple{3, Int} = (25, 25, 25),
        path::String = "",
        tp_config_dir::String = _default_testparticle_config_dir(),
    )::String
    hs = app.handoff
    handoff_reset!(hs)
    out_path = isempty(strip(path)) ?
        joinpath(_default_user_dir(), "magnetostatics_handoff.vti") :
        abspath(strip(path))
    if !write_field_vti(out_path, app.scene, dims)
        return "Failed to export .vti to " * out_path
    end
    found, port, tok = _read_live_agent_discovery(tp_config_dir)
    if !found
        return _offline_handoff_msg(out_path)
    end
    if !Strata.io_begin_connect_tcp!(hs.ep, "127.0.0.1", port)
        handoff_reset!(hs)
        return "Exported " * out_path * " (TestParticleGUI unreachable)"
    end
    hs.port = port
    hs.out_path = out_path
    hs.tx_buf = _build_testparticle_request(port, tok, out_path)
    hs.tx_offset = 0
    empty!(hs.rx_buf)
    hs.phase = hs.ep.connected ? Int32(2) : Int32(1)
    hs.deadline_ns = time_ns() + UInt64(5_000_000_000)
    hs.active = true
    return "Sending " * out_path * " to TestParticleGUI..."
end

function poll_testparticle_handoff!(app::AppState)::Bool
    hs = app.handoff
    hs.active || return false
    now_ns = time_ns()
    if now_ns >= hs.deadline_ns
        app.status_msg = "Exported " * hs.out_path * " (TestParticleGUI timed out)"
        handoff_reset!(hs)
        return true
    end
    if hs.phase == Int32(1)
        rc = Strata.io_poll_connect_tcp!(hs.ep)
        if rc < Int32(0)
            app.status_msg = "Exported " * hs.out_path * " (TestParticleGUI unreachable)"
            handoff_reset!(hs)
            return true
        elseif rc == Int32(0)
            return false
        end
        hs.phase = Int32(2)
        hs.deadline_ns = now_ns + UInt64(5_000_000_000)
    end
    if hs.phase == Int32(2)
        tot = length(hs.tx_buf)
        while hs.tx_offset < tot
            io_poll_writable(hs.ep) || return false
            w = io_send_tcp(hs.ep, hs.tx_buf, hs.tx_offset, tot - hs.tx_offset)
            if w < 0
                app.status_msg = "Exported " * hs.out_path *
                    " (TestParticleGUI send failed)"
                handoff_reset!(hs)
                return true
            elseif w == 0
                return false
            end
            hs.tx_offset += w
        end
        hs.phase = Int32(3)
        hs.deadline_ns = now_ns + UInt64(30_000_000_000)
    end
    eof = false
    for _ in 1:8
        nr = io_poll_read!(hs.ep; timeout_ms = Int32(0))
        if nr > 0
            old_n = length(hs.rx_buf)
            resize!(hs.rx_buf, old_n + nr)
            @inbounds for i in 1:nr
                hs.rx_buf[old_n + i] = hs.ep.rx_buf[i]
            end
        elseif nr < 0
            eof = true
            break
        else
            break
        end
    end
    done, status, resp_body = _parse_http_client_response(
        hs.rx_buf, length(hs.rx_buf), eof,
    )
    if done
        _, mode, detail = _interpret_testparticle_response(
            hs.out_path, hs.port, status, resp_body,
        )
        app.status_msg = mode == "mcp_live" ? detail :
            String(split(detail, " | ")[1])
        handoff_reset!(hs)
        return true
    elseif eof
        app.status_msg = "Exported " * hs.out_path * " (TestParticleGUI recv failed)"
        handoff_reset!(hs)
        return true
    end
    return false
end

function _schema_obj(props::JsonVal, req::Vector{String} = String[])::JsonVal
    s = j_obj("type" => j_str("object"), "properties" => props)
    if !isempty(req)
        j_set!(s, "required", j_arr(JsonVal[j_str(r) for r in req]))
    end
    return s
end

function _tool_def(name::String, desc::String, schema::JsonVal)::JsonVal
    return j_obj(
        "name" => j_str(name),
        "description" => j_str(desc),
        "inputSchema" => schema,
    )
end

function agent_tool_schemas()::JsonVal
    tools = JsonVal[
        _tool_def(
            "get_state",
            "Return current scene, sources, metrics, nulls, and worker status.",
            _schema_obj(j_obj()),
        ),
        _tool_def(
            "set_preset",
            "Switch to one of the built-in magnetic topology presets.",
            _schema_obj(
                j_obj("preset" => j_obj("type" => j_str("string"))),
                String["preset"],
            ),
        ),
        _tool_def(
            "manage_sources",
            "Add, update, toggle, or delete sources in the active topology scene.",
            _schema_obj(
                j_obj(
                    "action" => j_obj("type" => j_str("string")),
                    "id" => j_obj("type" => j_str("integer")),
                    "kind" => j_obj("type" => j_str("string")),
                    "enabled" => j_obj("type" => j_str("boolean")),
                    "radius" => j_obj("type" => j_str("number")),
                    "sep_or_len" => j_obj("type" => j_str("number")),
                    "current" => j_obj("type" => j_str("number")),
                    "p1" => j_obj("type" => j_str("number")),
                    "center" => j_obj("type" => j_str("array")),
                    "normal" => j_obj("type" => j_str("array")),
                ),
                String["action"],
            ),
        ),
        _tool_def(
            "set_analytical_field",
            "Compile and optionally enable a custom B(x,y,z) expression script.",
            _schema_obj(
                j_obj(
                    "code" => j_obj("type" => j_str("string")),
                    "enabled" => j_obj("type" => j_str("boolean")),
                ),
                String["code"],
            ),
        ),
        _tool_def(
            "evaluate_field",
            "Evaluate B [T], |B| [T], and flux psi at [x,y,z] point(s) in SI units.",
            _schema_obj(
                j_obj(
                    "point" => j_obj("type" => j_str("array")),
                    "points" => j_obj("type" => j_str("array")),
                ),
            ),
        ),
        _tool_def(
            "analyze_topology",
            "Re-run null search, ROI uniformity/mirror metrics, and 1D cut summary.",
            _schema_obj(j_obj()),
        ),
        _tool_def(
            "run_reconstruction",
            "Dispatch a heavy solver or inverse reconstruction to the Strata.Shm worker.",
            _schema_obj(
                j_obj(
                    "task" => j_obj("type" => j_str("string")),
                    "grid_n" => j_obj("type" => j_str("integer")),
                    "reg_log10" => j_obj("type" => j_str("number")),
                    "noise_pct" => j_obj("type" => j_str("number")),
                    "length_scale" => j_obj("type" => j_str("number")),
                    "view_mode" => j_obj("type" => j_str("string")),
                ),
            ),
        ),
        _tool_def(
            "set_view",
            "Configure 2D slice, overlays, field-line count, sidebar tab, or theme.",
            _schema_obj(
                j_obj(
                    "slice_plane" => j_obj("type" => j_str("string")),
                    "slice_qty" => j_obj("type" => j_str("string")),
                    "slice_frac" => j_obj("type" => j_str("number")),
                    "n_seeds" => j_obj("type" => j_str("integer")),
                    "show_slice" => j_obj("type" => j_str("boolean")),
                    "show_metrics" => j_obj("type" => j_str("boolean")),
                    "show_contours" => j_obj("type" => j_str("boolean")),
                    "show_roi" => j_obj("type" => j_str("boolean")),
                    "sidebar_tab" => j_obj("type" => j_str("integer")),
                    "theme" => j_obj("type" => j_str("string")),
                ),
            ),
        ),
        _tool_def(
            "capture_screenshot",
            "Render the current GUI state headlessly to a PNG file.",
            _schema_obj(
                j_obj(
                    "path" => j_obj("type" => j_str("string")),
                    "width" => j_obj("type" => j_str("integer")),
                    "height" => j_obj("type" => j_str("integer")),
                ),
                String["path"],
            ),
        ),
        _tool_def(
            "export_outputs",
            "Export field/lines/cut/script/project (vti, vtk, vtp, csv, jl, json).",
            _schema_obj(
                j_obj(
                    "format" => j_obj("type" => j_str("string")),
                    "path" => j_obj("type" => j_str("string")),
                    "resolution" => j_obj("type" => j_str("integer")),
                ),
                String["format", "path"],
            ),
        ),
        _tool_def(
            "send_to_testparticle",
            "Export SI-unit .vti and hand off to live TestParticleGUI MCP if running.",
            _schema_obj(
                j_obj(
                    "path" => j_obj("type" => j_str("string")),
                    "resolution" => j_obj("type" => j_str("integer")),
                ),
            ),
        ),
        _tool_def(
            "undo_agent_edit",
            "Undo the most recent agent-initiated scene/view modification.",
            _schema_obj(j_obj()),
        ),
    ]
    return j_arr(tools)
end

function _parse_point_arr(v::JsonVal)::Tuple{Bool, Vec3}
    (v.kind == J_ARR && length(v.arr) >= 3) || return false, Vec3(0.0, 0.0, 0.0)
    vals = Float64[
        v.arr[k].kind == J_NUM ? Float64(v.arr[k].is_int ? v.arr[k].i : v.arr[k].n) : NaN
            for k in 1:3
    ]
    all(isfinite, vals) || return false, Vec3(0.0, 0.0, 0.0)
    return true, Vec3(vals[1], vals[2], vals[3])
end

function dispatch_agent_tool!(
        app::AppState, name::String, args::JsonVal,
    )::Tuple{Bool, JsonVal}
    if name == "get_state"
        return _tool_json_result(_state_json(app))
    elseif name == "set_preset"
        j_has(args, "preset") || return _tool_text_result("Missing preset"; is_error = true)
        pid = _match_choice(j_get(args, "preset"), PRESET_NAMES)
        pid == Int32(0) && return _tool_text_result("Unknown preset"; is_error = true)
        _push_agent_snapshot!(app, "set_preset")
        load_preset!(app.scene, pid)
        if pid == PRESET_FLARE || pid == PRESET_SOLOVEV
            app.slice_plane = SLICE_PLANE_RZ
            app.slice_qty = SLICE_QTY_PSI
        else
            app.slice_plane = SLICE_PLANE_XZ
            app.slice_qty = SLICE_QTY_LOGB
        end
        recompute_all!(app)
        return _tool_json_result(_state_json(app))
    elseif name == "manage_sources"
        act = lowercase(strip(j_str_field(args, "action", "")))
        if act == "add"
            _push_agent_snapshot!(app, "manage_sources:" * act)
            kid = j_has(args, "kind") ?
                _match_choice(j_get(args, "kind"), SOURCE_KIND_NAMES, SRC_LOOP) : SRC_LOOP
            idx = Int(add_source!(app.scene, kid))
            s = app.scene.sources[idx]
            j_has(args, "enabled") &&
                (s.enabled = j_bool_field(args, "enabled", s.enabled))
            j_has(args, "radius") && (s.radius = j_f64_field(args, "radius", s.radius))
            j_has(args, "sep_or_len") &&
                (s.sep_or_len = j_f64_field(args, "sep_or_len", s.sep_or_len))
            j_has(args, "current") && (s.current = j_f64_field(args, "current", s.current))
            j_has(args, "p1") && (s.p1 = j_f64_field(args, "p1", s.p1))
            if j_has(args, "center")
                okc, cv = _parse_point_arr(j_get(args, "center"))
                okc && (s.center = cv)
            end
            if j_has(args, "normal")
                okn, nv = _parse_point_arr(j_get(args, "normal"))
                okn && (s.normal = nv)
            end
        elseif act == "update" || act == "toggle" || act == "delete"
            idx = Int(j_i64_field(args, "id", Int64(app.scene.selected_source)))
            (1 <= idx <= length(app.scene.sources)) ||
                return _tool_text_result("Invalid source id"; is_error = true)
            if act == "delete"
                length(app.scene.sources) > 1 ||
                    return _tool_text_result("Cannot delete last source"; is_error = true)
                _push_agent_snapshot!(app, "manage_sources:" * act)
                deleteat!(app.scene.sources, idx)
                app.scene.selected_source =
                    Int32(clamp(idx, 1, length(app.scene.sources)))
            elseif act == "toggle"
                _push_agent_snapshot!(app, "manage_sources:" * act)
                app.scene.sources[idx].enabled = !app.scene.sources[idx].enabled
            else
                _push_agent_snapshot!(app, "manage_sources:" * act)
                s = app.scene.sources[idx]
                j_has(args, "enabled") &&
                    (s.enabled = j_bool_field(args, "enabled", s.enabled))
                j_has(args, "radius") && (s.radius = j_f64_field(args, "radius", s.radius))
                j_has(args, "sep_or_len") &&
                    (s.sep_or_len = j_f64_field(args, "sep_or_len", s.sep_or_len))
                j_has(args, "current") &&
                    (s.current = j_f64_field(args, "current", s.current))
                j_has(args, "p1") && (s.p1 = j_f64_field(args, "p1", s.p1))
                if j_has(args, "center")
                    okc, cv = _parse_point_arr(j_get(args, "center"))
                    okc && (s.center = cv)
                end
                if j_has(args, "normal")
                    okn, nv = _parse_point_arr(j_get(args, "normal"))
                    okn && (s.normal = nv)
                end
            end
        else
            return _tool_text_result("Unknown action: " * act; is_error = true)
        end
        recompute_all!(app)
        return _tool_json_result(_state_json(app))
    elseif name == "set_analytical_field"
        code = j_str_field(args, "code", "")
        enabled = j_bool_field(args, "enabled", true)
        ok_c, err_c, _ = compile_expr_program(code)
        ok_c || return _tool_text_result(err_c; is_error = true)
        _push_agent_snapshot!(app, "set_analytical_field")
        ok = set_custom_expr!(app.scene, code)
        app.code_buf = CodeBuffer(code; capacity = 16384)
        app.scene.use_custom_expr = ok && enabled
        recompute_all!(app)
        return _tool_json_result(_state_json(app))
    elseif name == "evaluate_field"
        pts = Vec3[]
        if j_has(args, "point")
            okp, pv = _parse_point_arr(j_get(args, "point"))
            okp || return _tool_text_result("Invalid point"; is_error = true)
            push!(pts, pv)
        elseif j_has(args, "points")
            parr = j_get(args, "points")
            parr.kind == J_ARR ||
                return _tool_text_result("points must be an array"; is_error = true)
            for item in parr.arr
                okp, pv = _parse_point_arr(item)
                okp || return _tool_text_result("Invalid point in points"; is_error = true)
                push!(pts, pv)
            end
        else
            push!(pts, Vec3(0.0, 0.0, 0.0))
        end
        out = JsonVal[]
        for p in pts
            b = eval_b(app.scene, p)
            psi = eval_psi(app.scene, p.x, p.y, p.z)
            push!(
                out, j_obj(
                    "point" => j_arr(JsonVal[j_num(p.x), j_num(p.y), j_num(p.z)]),
                    "B_T" => j_arr(JsonVal[j_num(b.x), j_num(b.y), j_num(b.z)]),
                    "Bmag_T" => j_num(vnorm(b)),
                    "psi" => j_num(psi),
                )
            )
        end
        return _tool_json_result(j_obj("samples" => j_arr(out)))
    elseif name == "analyze_topology"
        detect_nulls!(app.nulls, app.scene)
        compute_cut_and_metrics!(app.cut, app.metrics, app.scene)
        _refresh_null_summary!(app)
        _refresh_plot!(app)
        return _tool_json_result(
            j_obj(
                "metrics" => j_obj(
                    "b_center_t" => j_num(app.metrics.b_center_t),
                    "b_min_t" => j_num(app.metrics.b_min_t),
                    "b_max_t" => j_num(app.metrics.b_max_t),
                    "mirror_ratio" => j_num(app.metrics.mirror_ratio),
                    "loss_cone_deg" => j_num(app.metrics.loss_cone_deg),
                    "uniformity_pct" => j_num(app.metrics.uniformity_pct),
                ),
                "nulls" => j_arr(JsonVal[_null_to_json(np) for np in app.nulls]),
                "null_summary" => j_str(app.null_summary_str),
            )
        )
    elseif name == "run_reconstruction"
        ws = app.worker
        if !ws.connected
            return _tool_text_result(
                "Stock-Julia worker not connected; start via Solvers tab or --with-worker";
                is_error = true,
            )
        end
        if j_has(args, "task")
            tid = _match_choice(j_get(args, "task"), WORKER_TASK_NAMES)
            tid == Int32(0) &&
                return _tool_text_result("Unknown worker task"; is_error = true)
            ws.task_id = tid
        end
        if j_has(args, "view_mode")
            vval = j_get(args, "view_mode")
            vid = _match_choice(vval, worker_task_view_names(ws.task_id))
            vid == Int32(0) && (vid = _match_choice(vval, WORKER_VIEW_NAMES))
            vid > Int32(0) && (ws.view_mode = vid)
        end
        ws.view_mode = worker_normalize_view(ws.task_id, ws.view_mode)
        j_has(args, "grid_n") &&
            (ws.grid_n = Int32(clamp(j_i64_field(args, "grid_n", Int64(ws.grid_n)), 6, 24)))
        j_has(args, "reg_log10") &&
            (
            ws.reg_log10 = Float32(
                clamp(
                    j_f64_field(args, "reg_log10", Float64(ws.reg_log10)), -10.0, -1.0,
                )
            )
        )
        j_has(args, "noise_pct") &&
            (
            ws.noise_pct = Float32(
                clamp(
                    j_f64_field(args, "noise_pct", Float64(ws.noise_pct)), 0.0, 10.0,
                )
            )
        )
        j_has(args, "length_scale") &&
            (
            ws.length_scale = Float32(
                clamp(
                    j_f64_field(args, "length_scale", Float64(ws.length_scale)), 0.2, 2.0,
                )
            )
        )
        ok = worker_send_solve!(ws)
        return _tool_json_result(
            j_obj(
                "queued" => j_bool(ok),
                "task" => j_str(worker_task_name(ws.task_id)),
                "status" => j_str(ws.status_str),
            ); is_error = !ok
        )
    elseif name == "set_view"
        _push_agent_snapshot!(app, "set_view")
        if j_has(args, "slice_plane")
            pl = _match_choice(j_get(args, "slice_plane"), SLICE_PLANE_NAMES)
            pl > Int32(0) && (app.slice_plane = pl)
        end
        if j_has(args, "slice_qty")
            qt = _match_choice(j_get(args, "slice_qty"), SLICE_QTY_NAMES)
            qt > Int32(0) && (app.slice_qty = qt)
        end
        j_has(args, "slice_frac") &&
            (
            app.slice_frac = Float32(
                clamp(
                    j_f64_field(args, "slice_frac", Float64(app.slice_frac)), 0.0, 1.0,
                )
            )
        )
        j_has(args, "n_seeds") &&
            (
            app.n_seeds = Int32(
                clamp(
                    j_i64_field(args, "n_seeds", Int64(app.n_seeds)), 2, 16,
                )
            )
        )
        j_has(args, "show_slice") &&
            (app.show_slice = j_bool_field(args, "show_slice", app.show_slice))
        j_has(args, "show_metrics") &&
            (app.show_metrics = j_bool_field(args, "show_metrics", app.show_metrics))
        j_has(args, "show_contours") &&
            (app.show_contours = j_bool_field(args, "show_contours", app.show_contours))
        j_has(args, "show_roi") &&
            (app.show_roi = j_bool_field(args, "show_roi", app.show_roi))
        j_has(args, "sidebar_tab") &&
            (
            app.sidebar_tab = Int32(
                clamp(
                    j_i64_field(args, "sidebar_tab", Int64(app.sidebar_tab)),
                    1, length(SIDEBAR_TABS),
                )
            )
        )
        if j_has(args, "theme")
            th = _match_choice(j_get(args, "theme"), THEME_PRESET_NAMES)
            th > Int32(0) && (app.theme_preset = th)
        end
        recompute_all!(app)
        return _tool_json_result(_state_json(app))
    elseif name == "capture_screenshot"
        path = j_str_field(args, "path", "")
        isempty(strip(path)) && return _tool_text_result("Missing path"; is_error = true)
        w = Int(clamp(j_i64_field(args, "width", Int64(1280)), 320, 3840))
        h = Int(clamp(j_i64_field(args, "height", Int64(800)), 240, 2160))
        ok = _render_app_to_png!(app, path; width = w, height = h)
        return _tool_json_result(
            j_obj("ok" => j_bool(ok), "path" => j_str(path)); is_error = !ok,
        )
    elseif name == "export_outputs"
        fmt = lowercase(strip(j_str_field(args, "format", "")))
        path = j_str_field(args, "path", "")
        isempty(strip(path)) && return _tool_text_result("Missing path"; is_error = true)
        res = Int(clamp(j_i64_field(args, "resolution", Int64(25)), 5, 97))
        ok = if fmt == "vti"
            write_field_vti(path, app.scene, (res, res, res))
        elseif fmt == "vtk"
            write_field_vtk(path, app.scene, (res, res, res))
        elseif fmt == "vtp"
            write_geometry_vtp(path, app.lines)
        elseif fmt == "csv"
            write_cut_csv(path, app.cut)
        elseif fmt == "jl"
            write_julia_script(path, app.scene)
        elseif fmt == "json"
            save_project_json(path, app.scene)
        else
            return _tool_text_result("Unsupported format: " * fmt; is_error = true)
        end
        return _tool_json_result(
            j_obj("ok" => j_bool(ok), "format" => j_str(fmt), "path" => j_str(path));
            is_error = !ok,
        )
    elseif name == "send_to_testparticle"
        path = j_str_field(args, "path", "")
        res = Int(clamp(j_i64_field(args, "resolution", Int64(25)), 5, 97))
        ok, mode, detail = send_to_testparticle!(app; dims = (res, res, res), path = path)
        return _tool_json_result(
            j_obj("ok" => j_bool(ok), "mode" => j_str(mode), "detail" => j_str(detail));
            is_error = !ok,
        )
    elseif name == "undo_agent_edit"
        ok, msg = undo_agent_edit!(app)
        return _tool_json_result(
            j_obj("ok" => j_bool(ok), "message" => j_str(msg)); is_error = !ok,
        )
    end
    return _tool_text_result("Unknown tool: " * name; is_error = true)
end
