const MCP_DEFAULT_PORT = UInt16(47322)
const MCP_MAX_CONNS = 8
const MCP_MAX_RX_BYTES = 4 * 1024 * 1024
const MCP_TX_INIT_CAP = 65536
const MCP_CONN_RX_INIT = 65536

function copy_scene(s::TopologyScene)::TopologyScene
    srcs = SourceSpec[copy_source(src) for src in s.sources]
    return TopologyScene(
        s.preset_id, srcs, s.selected_source, s.use_custom_expr,
        s.expr_code, s.expr_prog, s.expr_ok, s.expr_err,
        s.bmin, s.bmax, s.roi_min, s.roi_max, copy_chamber(s.chamber),
    )
end

struct AgentSnapshot
    label::String
    scene::TopologyScene
    slice_plane::Int32
    slice_qty::Int32
    slice_frac::Float32
    n_seeds::Int32
    show_slice::Bool
    show_metrics::Bool
    show_contours::Bool
    show_roi::Bool
    sidebar_tab::Int32
    theme_preset::Int32
end

mutable struct McpConn
    ep::IOPollEndpoint
    rx_buf::Vector{UInt8}
    rx_len::Int
    tx_buf::Vector{UInt8}
    tx_offset::Int
    tx_len::Int
    close_after_tx::Bool
    last_active_ns::UInt64
end

function McpConn()
    return McpConn(
        IOPollEndpoint(; rx_capacity = MCP_CONN_RX_INIT),
        Vector{UInt8}(undef, MCP_CONN_RX_INIT),
        0,
        Vector{UInt8}(undef, MCP_TX_INIT_CAP),
        0,
        0,
        false,
        UInt64(0),
    )
end

mutable struct HandoffState
    active::Bool
    phase::Int32
    ep::IOPollEndpoint
    port::UInt16
    out_path::String
    tx_buf::Vector{UInt8}
    tx_offset::Int
    rx_buf::Vector{UInt8}
    deadline_ns::UInt64
end

function HandoffState()
    return HandoffState(
        false,
        Int32(0),
        IOPollEndpoint(; rx_capacity = 65536),
        UInt16(0),
        "",
        UInt8[],
        0,
        UInt8[],
        UInt64(0),
    )
end

function handoff_reset!(hs::HandoffState)::Nothing
    io_close!(hs.ep)
    hs.active = false
    hs.phase = Int32(0)
    hs.port = UInt16(0)
    hs.out_path = ""
    empty!(hs.tx_buf)
    hs.tx_offset = 0
    empty!(hs.rx_buf)
    hs.deadline_ns = UInt64(0)
    return nothing
end

mutable struct McpServer
    listener::IOPollEndpoint
    conns::Vector{McpConn}
    port::UInt16
    active::Bool
    in_poll::Bool
    require_auth::Bool
    token::String
    session_id::String
    owner_id::String
    request_count::Int64
    last_client_ns::UInt64
    last_error::String
    config_dir::String
    discovery_path::String
    status_url_str::String
    status_stats_str::String
    token_preview_str::String
end

function _default_agent_config_dir()::String
    home = get(ENV, "HOME", get(ENV, "USERPROFILE", ""))
    !isempty(home) && return joinpath(home, ".magnetostatics-gui")
    local_app = get(ENV, "LOCALAPPDATA", "")
    !isempty(local_app) && return joinpath(local_app, "MagnetostaticsGUI")
    return joinpath(pwd(), ".magnetostatics-gui")
end

function _default_testparticle_config_dir()::String
    home = get(ENV, "HOME", get(ENV, "USERPROFILE", ""))
    !isempty(home) && return joinpath(home, ".testparticle-gui")
    local_app = get(ENV, "LOCALAPPDATA", "")
    !isempty(local_app) && return joinpath(local_app, "TestParticleGUI")
    return joinpath(pwd(), ".testparticle-gui")
end

function _bytes_to_hex(raw::Vector{UInt8})::String
    n = length(raw)
    out = Vector{UInt8}(undef, 2 * n)
    @inbounds for i in 1:n
        b = raw[i]
        hi = (b >> 4) & 0x0f
        lo = b & 0x0f
        out[2 * i - 1] = hi < 0x0a ? UInt8('0') + hi : UInt8('a') + (hi - 0x0a)
        out[2 * i] = lo < 0x0a ? UInt8('0') + lo : UInt8('a') + (lo - 0x0a)
    end
    return String(out)
end

function _csprng_bytes(n::Int)::Tuple{Bool, Vector{UInt8}}
    n <= 0 && return true, UInt8[]
    if Sys.iswindows()
        buf = Vector{UInt8}(undef, n)
        st = ccall(
            (:BCryptGenRandom, "bcrypt.dll"),
            Int32,
            (Ptr{Cvoid}, Ptr{UInt8}, UInt32, UInt32),
            C_NULL, buf, UInt32(n), UInt32(0x00000002),
        )
        return st == Int32(0), st == Int32(0) ? buf : UInt8[]
    end
    ischardev("/dev/urandom") || return false, UInt8[]
    return try
        io = open("/dev/urandom", "r")
        raw = try
            read(io, n)
        finally
            close(io)
        end
        length(raw) == n ? (true, raw) : (false, UInt8[])
    catch
        false, UInt8[]
    end
end

function _generate_secret_hex()::String
    ok, raw = _csprng_bytes(16)
    return ok ? _bytes_to_hex(raw) : ""
end

function _mask_token_preview(tok::String)::String
    n = ncodeunits(tok)
    n <= 8 && return isempty(tok) ? "(none)" : "****"
    return "Bearer " * SubString(tok, 1, 6) * "..." * SubString(tok, n - 3, n)
end

function _update_mcp_status_strings!(srv::McpServer)::Nothing
    if srv.active
        srv.status_url_str = "http://127.0.0.1:" * string(srv.port) * "/mcp"
    else
        srv.status_url_str = "Inactive (default port " * string(MCP_DEFAULT_PORT) * ")"
    end
    auth_str = srv.require_auth ? "Token required" : "No auth (open localhost)"
    srv.status_stats_str = "Requests: " * string(srv.request_count) * "  |  " * auth_str
    srv.token_preview_str = srv.require_auth ? _mask_token_preview(srv.token) : "Disabled"
    return nothing
end

function McpServer(; config_dir::String = _default_agent_config_dir())
    conns = McpConn[McpConn() for _ in 1:MCP_MAX_CONNS]
    srv = McpServer(
        IOPollEndpoint(; rx_capacity = 256),
        conns,
        UInt16(0),
        false,
        false,
        true,
        "",
        "",
        "",
        Int64(0),
        UInt64(0),
        "",
        config_dir,
        "",
        "",
        "",
        "",
    )
    _update_mcp_status_strings!(srv)
    return srv
end

function _ensure_dir(dir::String)::Bool
    isempty(dir) && return false
    isdir(dir) && return true
    return try
        mkpath(dir)
        if !Sys.iswindows()
            try
                chmod(dir, 0o700)
            catch
            end
        end
        isdir(dir)
    catch
        false
    end
end

function _write_private_atomic!(
        dir::String, target_path::String, content::String,
    )::Bool
    _ensure_dir(dir) || return false
    tmp_path = ""
    return try
        tmp_path, io = mktemp(dir; cleanup = false)
        try
            write(io, content)
        finally
            close(io)
        end
        if !Sys.iswindows()
            chmod(tmp_path, 0o600)
        end
        mv(tmp_path, target_path; force = true)
        true
    catch
        if !isempty(tmp_path) && isfile(tmp_path)
            try
                rm(tmp_path; force = true)
            catch
            end
        end
        false
    end
end

function save_agent_token!(config_dir::String, token::String)::Bool
    tok_path = joinpath(config_dir, "agent_token")
    return _write_private_atomic!(config_dir, tok_path, token)
end

function load_or_create_agent_token(config_dir::String)::String
    tok_path = joinpath(config_dir, "agent_token")
    if isfile(tok_path)
        existing = try
            String(strip(read(tok_path, String)))
        catch
            ""
        end
        length(existing) >= 16 && return existing
    end
    tok = _generate_secret_hex()
    isempty(tok) && return ""
    return save_agent_token!(config_dir, tok) ? tok : ""
end

function _acquire_discovery_lock(config_dir::String)::String
    _ensure_dir(config_dir) || return ""
    lock_dir = joinpath(config_dir, "agent.lock")
    for _ in 1:50
        ok_mk = try
            mkdir(lock_dir)
            true
        catch
            false
        end
        ok_mk && return lock_dir
        if isdir(lock_dir)
            age = try
                time() - mtime(lock_dir)
            catch
                0.0
            end
            if age > 10.0
                try
                    rm(lock_dir; force = true, recursive = true)
                catch
                end
            end
        end
        sleep(0.002)
    end
    return ""
end

function _release_discovery_lock!(lock_dir::String)::Nothing
    isempty(lock_dir) && return nothing
    try
        rm(lock_dir; force = true, recursive = true)
    catch
    end
    return nothing
end

function _write_agent_discovery!(srv::McpServer)::Bool
    srv.active || return false
    _ensure_dir(srv.config_dir) || return false
    lock_dir = _acquire_discovery_lock(srv.config_dir)
    isempty(lock_dir) && return false
    dpath = joinpath(srv.config_dir, "agent.json")
    url = "http://127.0.0.1:" * string(srv.port) * "/mcp"
    obj = j_obj(
        "pid" => j_int(Int64(getpid())),
        "port" => j_int(Int64(srv.port)),
        "instance_id" => j_str(srv.owner_id),
        "url" => j_str(url),
        "require_auth" => j_bool(srv.require_auth),
        "token" => j_str(srv.require_auth ? srv.token : ""),
    )
    return try
        ok = _write_private_atomic!(srv.config_dir, dpath, json_string(obj) * "\n")
        ok && (srv.discovery_path = dpath)
        ok
    finally
        _release_discovery_lock!(lock_dir)
    end
end

function _remove_agent_discovery!(srv::McpServer)::Nothing
    dpath = srv.discovery_path
    isempty(dpath) && return nothing
    lock_dir = _acquire_discovery_lock(srv.config_dir)
    try
        if isfile(dpath)
            raw = try
                read(dpath, String)
            catch
                ""
            end
            ok, _, val = json_parse(raw)
            if ok && val.kind == J_OBJ
                file_pid = j_i64_field(val, "pid", Int64(-1))
                file_port = j_i64_field(val, "port", Int64(-1))
                file_iid = j_str_field(val, "instance_id", "")
                same_owner = file_pid == Int64(getpid()) &&
                    file_port == Int64(srv.port) &&
                    (isempty(file_iid) || file_iid == srv.owner_id)
                if same_owner
                    try
                        rm(dpath; force = true)
                    catch
                    end
                end
            end
        end
    finally
        _release_discovery_lock!(lock_dir)
    end
    srv.discovery_path = ""
    return nothing
end
