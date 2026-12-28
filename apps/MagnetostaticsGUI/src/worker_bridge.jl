mutable struct WorkerBridgeState
    bridge::Union{Nothing, Strata.ShmBridge}
    shm_name::String
    connected::Bool
    owns_bridge::Bool
    spawned_worker::Bool
    has_result::Bool
    in_error::Bool
    task_id::Int32
    view_mode::Int32
    grid_n::Int32
    reg_log10::Float32
    noise_pct::Float32
    length_scale::Float32
    scalars::Vector{Float64}
    xs::Vector{Float64}
    ys1::Vector{Float64}
    ys2::Vector{Float64}
    valid_len::Int
    solve_count::Int64
    solve_time_ms::Float64
    field_min::Float64
    field_max::Float64
    table_cells::Matrix{String}
    logs::Strata.LogBuffer
    last_log::String
    status_str::String
    plot_state::PlotState
    plot_config::PlotConfig
    series_views::Vector{PlotSeriesView}
end

function _default_worker_table()::Matrix{String}
    return fill("", WORKER_TABLE_ROWS, WORKER_TABLE_COLS)
end

function WorkerBridgeState()
    xs = collect(range(-1.0, 1.0; length = WORKER_SERIES_LEN))
    ys1 = zeros(Float64, WORKER_SERIES_LEN)
    ys2 = zeros(Float64, WORKER_SERIES_LEN)
    dom = PlotDomain(-1.0, 1.0, 0.0, 1.0)
    sv = PlotSeriesView[
        PlotSeriesView(xs, ys1, rgba(248, 113, 113); label = "Worker", stroke_w = 2.0f0),
        PlotSeriesView(xs, ys2, rgba(56, 189, 248); label = "Ref", stroke_w = 1.6f0),
    ]
    cfg = PlotConfig(;
        title = "Worker 1D Profile",
        x_label = "Position",
        y_label = "|B| [T]",
        kind = PLOT_LINE,
        show_legend = true,
        default_domain = dom,
    )
    return WorkerBridgeState(
        nothing,
        "",
        false,
        false,
        false,
        false,
        false,
        WORKER_TASK_RECON_AXI,
        WORKER_VIEW_RECON,
        Int32(12),
        -6.0f0,
        1.0f0,
        0.7f0,
        zeros(Float64, 16),
        xs,
        ys1,
        ys2,
        WORKER_SERIES_LEN,
        Int64(0),
        0.0,
        0.0,
        1.0,
        _default_worker_table(),
        Strata.LogBuffer(64),
        "",
        "Disconnected (start worker or pass --with-worker)",
        PlotState(dom),
        cfg,
        sv,
    )
end

function _make_shm_name()::String
    pid_part = string(getpid())
    seq_part = string(time_ns() & 0xffff, base = 16)
    return "/mg_" * pid_part * "_" * seq_part
end

function _worker_refresh_plot!(ws::WorkerBridgeState)::Nothing
    n = clamp(ws.valid_len, 2, WORKER_SERIES_LEN)
    xv = @view ws.xs[1:n]
    y1v = @view ws.ys1[1:n]
    y2v = @view ws.ys2[1:n]
    x_arr = Vector{Float64}(xv)
    y1_arr = Vector{Float64}(y1v)
    y2_arr = Vector{Float64}(y2v)
    res_task = _safe_worker_task_id(ws.scalars[WSCAL_TASK])
    res_view = worker_normalize_view(
        res_task, _safe_worker_view_id(ws.scalars[WSCAL_VIEW_MODE]),
    )
    empty!(ws.series_views)
    is_cond = res_task == WORKER_TASK_CONDUCTING_SPHERE ||
        res_task == WORKER_TASK_CONDUCTING_CYLINDER
    lbl1 = is_cond ? "|B_total| [T]" : "Solved |B| [T]"
    lbl2 = if worker_task_has_uncertainty(res_task) && res_view == WORKER_VIEW_SIGMA
        "σ|B| [T]"
    elseif is_cond
        "Incident |B_inc| [T]"
    else
        "True / Ref [T]"
    end
    push!(
        ws.series_views,
        PlotSeriesView(x_arr, y1_arr, rgba(248, 113, 113); label = lbl1, stroke_w = 2.0f0),
    )
    push!(
        ws.series_views,
        PlotSeriesView(x_arr, y2_arr, rgba(56, 189, 248); label = lbl2, stroke_w = 1.6f0),
    )
    xmin = Inf
    xmax = -Inf
    for x in x_arr
        if isfinite(x)
            x < xmin && (xmin = x)
            x > xmax && (xmax = x)
        end
    end
    if !isfinite(xmin) || !isfinite(xmax) || xmax <= xmin
        xmin = -1.0
        xmax = 1.0
    end
    ymin = Inf
    ymax = -Inf
    for y in y1_arr
        if isfinite(y)
            y < ymin && (ymin = y)
            y > ymax && (ymax = y)
        end
    end
    for y in y2_arr
        if isfinite(y)
            y < ymin && (ymin = y)
            y > ymax && (ymax = y)
        end
    end
    if !isfinite(ymin) || !isfinite(ymax)
        ymin = 0.0
        ymax = 1.0
    elseif ymax <= ymin
        pad = max(abs(ymin) * 0.1, 1.0e-6)
        ymin -= pad
        ymax += pad
    end
    dom = PlotDomain(xmin, xmax, ymin, ymax)
    ws.plot_config = PlotConfig(;
        title = worker_task_name(res_task) * " — 1D Profile",
        x_label = "Position",
        y_label = "T",
        kind = PLOT_LINE,
        show_legend = true,
        default_domain = dom,
    )
    ws.plot_state = PlotState(dom)
    return nothing
end

function worker_connect_inmemory!(ws::WorkerBridgeState)::Strata.ShmBridge
    worker_stop!(ws)
    host_b, worker_b = Strata.shm_create_inmemory(mg_shm_spec())
    ws.bridge = host_b
    ws.shm_name = ":inmemory:"
    ws.connected = true
    ws.owns_bridge = true
    ws.spawned_worker = false
    ws.in_error = false
    ws.status_str = "Connected (in-memory)"
    return worker_b
end

function worker_attach!(ws::WorkerBridgeState, shm_name::String)::Bool
    isempty(shm_name) && return false
    worker_stop!(ws)
    try
        b = Strata.shm_create(shm_name, mg_shm_spec())
        ws.bridge = b
        ws.shm_name = shm_name
        ws.connected = true
        ws.owns_bridge = true
        ws.spawned_worker = false
        ws.in_error = false
        ws.status_str = "Waiting for worker on " * shm_name
        return true
    catch err
        ws.status_str = "SHM create failed: " * @_caught_error_msg(err)
        return false
    end
end

function _default_julia_exe()::String
    exe = joinpath(Sys.BINDIR, Base.julia_exename())
    isfile(exe) && return exe
    found = Sys.which("julia")
    return found === nothing ? "julia" : found
end

function worker_start!(
        ws::WorkerBridgeState;
        worker_dir::String = normpath(joinpath(@__DIR__, "..", "worker")),
        shm_name::String = _make_shm_name(),
        julia_exe::String = _default_julia_exe(),
    )::Bool
    worker_stop!(ws)
    script_path = joinpath(worker_dir, "run_worker.jl")
    if !isfile(script_path)
        ws.status_str = "Worker script missing: " * script_path
        return false
    end
    b = try
        Strata.shm_create(shm_name, mg_shm_spec())
    catch err
        ws.status_str = "SHM create failed: " * @_caught_error_msg(err)
        return false
    end
    log_path = joinpath(tempdir(), "magnetostatics_worker_" * string(getpid()) * ".log")
    ok = Strata.shm_spawn_worker(
        script_path, shm_name;
        project_dir = worker_dir,
        julia_exe = julia_exe,
        log_path = log_path,
        host = b,
    )
    if !ok
        Strata.shm_close!(b)
        ws.status_str = "Failed to spawn stock-Julia worker"
        return false
    end
    ws.bridge = b
    ws.shm_name = shm_name
    ws.connected = true
    ws.owns_bridge = true
    ws.spawned_worker = true
    ws.in_error = false
    ws.status_str = "Worker booting (" * shm_name * ")..."
    return true
end

function _shm_cmd_ring_free(b::Strata.ShmBridge)::Int
    (b.is_open && b.base_ptr != C_NULL) || return 0
    cap = UInt64(b.spec.cmd_ring_cap)
    head = Strata._shm_atomic_load(b.base_ptr, Strata.SHM_OFF_CMD_HEAD)
    tail = Strata._shm_atomic_load(b.base_ptr, Strata.SHM_OFF_CMD_TAIL)
    used = head - tail
    return used >= cap ? 0 : Int(cap - used)
end

function _terminate_worker_pid!(b::Strata.ShmBridge, wpid::Int64)::Nothing
    @static if Sys.iswindows()
        if b.win_worker_handle != C_NULL &&
                Strata._shm_win_process_alive(b.win_worker_handle, b.win_worker_pid)
            ccall(
                (:TerminateProcess, "kernel32.dll"), Cint,
                (Ptr{Cvoid}, UInt32), b.win_worker_handle, UInt32(1),
            )
        end
    else
        if wpid > Int64(0) && wpid != Int64(getpid()) &&
                Strata._shm_pid_alive(Int32(wpid))
            ccall(:kill, Cint, (Cint, Cint), Cint(wpid), Cint(15))
            t0 = time()
            while time() - t0 < 0.2
                Strata._shm_pid_alive(Int32(wpid)) || return nothing
                sleep(0.01)
            end
            if Strata._shm_pid_alive(Int32(wpid))
                ccall(:kill, Cint, (Cint, Cint), Cint(wpid), Cint(9))
            end
        end
    end
    return nothing
end

function worker_stop!(
        ws::WorkerBridgeState; shutdown_timeout_s::Float64 = 0.5,
    )::Nothing
    b = ws.bridge
    if b !== nothing
        try
            if b.is_open
                cmd = Strata.ShmCommand(Strata.SHM_CMD_SHUTDOWN)
                sent = Strata.shm_send_cmd!(b, cmd)
                t0 = time()
                while !sent && (time() - t0) < shutdown_timeout_s
                    sleep(0.01)
                    sent = Strata.shm_send_cmd!(b, cmd)
                end
                if ws.spawned_worker
                    wait_s = max(shutdown_timeout_s, 0.1)
                    tw = time()
                    while (time() - tw) < wait_s
                        st = Strata.shm_worker_status(b)
                        wpid = Strata.shm_worker_pid(b)
                        if st == Strata.SHM_STATUS_STOPPED ||
                                (wpid > Int64(0) && !Strata._shm_pid_alive(Int32(wpid)))
                            break
                        end
                        sleep(0.01)
                    end
                    wpid = Strata.shm_worker_pid(b)
                    alive = @static if Sys.iswindows()
                        b.win_worker_handle != C_NULL && Strata._shm_win_process_alive(
                            b.win_worker_handle, b.win_worker_pid,
                        )
                    else
                        wpid > Int64(0) && Strata._shm_pid_alive(Int32(wpid))
                    end
                    alive && _terminate_worker_pid!(b, wpid)
                elseif sent && ws.shm_name != ":inmemory:"
                    sleep(0.05)
                end
                Strata.shm_close!(b)
            end
        catch
        end
    end
    ws.bridge = nothing
    ws.connected = false
    ws.owns_bridge = false
    ws.spawned_worker = false
    ws.has_result = false
    ws.in_error = false
    ws.shm_name = ""
    ws.status_str = "Disconnected"
    return nothing
end

function worker_send_solve!(ws::WorkerBridgeState)::Bool
    b = ws.bridge
    (b === nothing || !b.is_open) && return false
    _shm_cmd_ring_free(b) >= (WORKER_SOLVE_CMD_COUNT + 1) || return false
    reg_val = 10.0^Float64(ws.reg_log10)
    noise_val = Float64(ws.noise_pct) / 100.0
    view_id = worker_normalize_view(ws.task_id, ws.view_mode)
    ok = true
    ok &= Strata.shm_send_cmd!(
        b, Strata.ShmCommand(
            Strata.SHM_CMD_SET_PARAM; param_id = WPARAM_TASK, arg_i64 = Int64(ws.task_id),
        )
    )
    ok &= Strata.shm_send_cmd!(
        b, Strata.ShmCommand(
            Strata.SHM_CMD_SET_PARAM; param_id = WPARAM_REG, arg_f64 = reg_val,
        )
    )
    ok &= Strata.shm_send_cmd!(
        b, Strata.ShmCommand(
            Strata.SHM_CMD_SET_PARAM; param_id = WPARAM_GRID_N, arg_i64 = Int64(ws.grid_n),
        )
    )
    ok &= Strata.shm_send_cmd!(
        b, Strata.ShmCommand(
            Strata.SHM_CMD_SET_PARAM; param_id = WPARAM_NOISE, arg_f64 = noise_val,
        )
    )
    ok &= Strata.shm_send_cmd!(
        b, Strata.ShmCommand(
            Strata.SHM_CMD_SET_PARAM;
            param_id = WPARAM_LENGTH_SCALE,
            arg_f64 = Float64(ws.length_scale),
        )
    )
    ok &= Strata.shm_send_cmd!(
        b, Strata.ShmCommand(
            Strata.SHM_CMD_SET_PARAM;
            param_id = WPARAM_VIEW_MODE,
            arg_i64 = Int64(view_id),
        )
    )
    ok &= Strata.shm_send_cmd!(
        b, Strata.ShmCommand(
            Strata.SHM_CMD_ACTION; arg_i64 = WACT_SOLVE,
        )
    )
    if ok
        ws.in_error = false
        ws.status_str = "Solving " * worker_task_name(ws.task_id) * "..."
    end
    return ok
end

function worker_poll!(ws::WorkerBridgeState)::Bool
    b = ws.bridge
    (b === nothing || !b.is_open) && return false
    Strata.shm_host_heartbeat!(b)
    nlogs = Strata.shm_drain_logs!(b, ws.logs)
    if nlogs > Int32(0) && ws.logs.count > Int32(0)
        ws.last_log = Strata.log_get_line(ws.logs, Int(ws.logs.count))
    end
    updated = Strata.shm_acquire!(b)
    if updated
        nlogs2 = Strata.shm_drain_logs!(b, ws.logs)
        if nlogs2 > Int32(0) && ws.logs.count > Int32(0)
            ws.last_log = Strata.log_get_line(ws.logs, Int(ws.logs.count))
        end
        meta = Strata.shm_reader_meta(b)
        sc = Strata.shm_reader_scalars(b)
        copyto!(ws.scalars, 1, sc, 1, min(length(ws.scalars), length(sc)))
        n = clamp(Int(meta.series_valid_len), 0, WORKER_SERIES_LEN)
        ws.valid_len = n
        if n >= 2
            xs = Strata.shm_reader_xs(b)
            y1 = Strata.shm_reader_ys(b, 1)
            y2 = Strata.shm_reader_ys(b, 2)
            copyto!(ws.xs, 1, xs, 1, n)
            copyto!(ws.ys1, 1, y1, 1, n)
            copyto!(ws.ys2, 1, y2, 1, n)
            _worker_refresh_plot!(ws)
        end
        for r in 1:WORKER_TABLE_ROWS, c in 1:WORKER_TABLE_COLS
            ws.table_cells[r, c] = Strata.shm_reader_table_cell(b, r, c)
        end
        ws.solve_count = meta.step_count
        ws.solve_time_ms = ws.scalars[WSCAL_TIME_MS]
        ws.field_min = ws.scalars[WSCAL_FIELD_MIN]
        ws.field_max = ws.scalars[WSCAL_FIELD_MAX]
        ws.has_result = meta.tex_valid != Int32(0)
        st_code = ws.scalars[WSCAL_STATUS]
        if st_code < 0.0
            ws.in_error = true
            ws.status_str = isempty(ws.last_log) ? "Worker error" :
                "Worker error: " * ws.last_log
        else
            ws.in_error = false
            res_task = _safe_worker_task_id(ws.scalars[WSCAL_TASK])
            ws.status_str = worker_task_name(res_task) *
                " done in " * string(round(ws.solve_time_ms; digits = 1)) * " ms"
        end
    elseif nlogs > Int32(0) && ws.in_error && !isempty(ws.last_log)
        ws.status_str = "Worker error: " * ws.last_log
    end
    return updated
end

function worker_texture(ws::WorkerBridgeState)::Union{Nothing, Texture2D}
    b = ws.bridge
    (b === nothing || !b.is_open || !ws.has_result) && return nothing
    return Strata.shm_reader_texture(b)
end
