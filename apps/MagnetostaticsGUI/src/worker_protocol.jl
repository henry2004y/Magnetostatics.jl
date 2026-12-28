const WORKER_TASK_RECON_AXI = Int32(1)
const WORKER_TASK_RECON_3D = Int32(2)
const WORKER_TASK_RECON_GSR = Int32(3)
const WORKER_TASK_FFT = Int32(4)
const WORKER_TASK_POISSON = Int32(5)
const WORKER_TASK_CONDUCTING_SPHERE = Int32(6)
const WORKER_TASK_CONDUCTING_CYLINDER = Int32(7)

const WORKER_TASK_NAMES = String[
    "Axisymmetric Recon",
    "3D Div-Free Recon",
    "Spacecraft GSR",
    "FFTSolver 3D",
    "PoissonSolver DST",
    "Conducting Sphere",
    "Conducting Cylinder",
]

const WORKER_VIEW_RECON = Int32(1)
const WORKER_VIEW_ERROR = Int32(2)
const WORKER_VIEW_SIGMA = Int32(3)

const WORKER_VIEW_NAMES_RECON = String[
    "Reconstructed |B|",
    "|B - B_true|",
    "Uncertainty σ|B|",
]

const WORKER_VIEW_NAMES_GSR = String[
    "Reconstructed |B|",
    "|B - B_true|",
    "Flux |A|",
]

const WORKER_VIEW_NAMES_GRID = String[
    "Solved |B|",
    "|B - B_ref|",
]

const WORKER_VIEW_NAMES_SPHERE = String[
    "Total |B|",
    "Induced |B_ind|",
    "Incident |B_inc|",
]

const WORKER_VIEW_NAMES = WORKER_VIEW_NAMES_RECON

const WORKER_SOLVE_CMD_COUNT = 7

const WPARAM_TASK = Int32(1)
const WPARAM_REG = Int32(2)
const WPARAM_GRID_N = Int32(3)
const WPARAM_NOISE = Int32(4)
const WPARAM_LENGTH_SCALE = Int32(5)
const WPARAM_VIEW_MODE = Int32(6)

const WACT_SOLVE = Int64(1)

const WSCAL_TASK = 1
const WSCAL_SOLVE_COUNT = 2
const WSCAL_TIME_MS = 3
const WSCAL_RMS_ERR = 4
const WSCAL_MAX_ERR = 5
const WSCAL_MAX_SIGMA = 6
const WSCAL_RESIDUAL = 7
const WSCAL_FIELD_MIN = 8
const WSCAL_FIELD_MAX = 9
const WSCAL_GRID_N = 10
const WSCAL_REG = 11
const WSCAL_NOISE = 12
const WSCAL_VIEW_MODE = 13
const WSCAL_NSAMPLES = 14
const WSCAL_LSCALE = 15
const WSCAL_STATUS = 16

const WORKER_TEX_W = 48
const WORKER_TEX_H = 48
const WORKER_SERIES_LEN = 128
const WORKER_TABLE_ROWS = 8
const WORKER_TABLE_COLS = 3
const WORKER_RPC_SOLVE = UInt16(1)

function mg_shm_spec()::Strata.ShmSpec
    return Strata.ShmSpec(;
        n_scalars = 16,
        n_series = 2,
        series_len = WORKER_SERIES_LEN,
        tex_w = WORKER_TEX_W,
        tex_h = WORKER_TEX_H,
        log_cap_bytes = 16384,
        cmd_ring_cap = 64,
        table_rows = WORKER_TABLE_ROWS,
        table_cols = WORKER_TABLE_COLS,
        table_cell_bytes = 32,
        rpc_slots = 2,
    )
end

function worker_task_name(task_id::Int32)::String
    idx = clamp(Int(task_id), 1, length(WORKER_TASK_NAMES))
    return WORKER_TASK_NAMES[idx]
end

function worker_task_has_uncertainty(task_id::Int32)::Bool
    return task_id == WORKER_TASK_RECON_AXI || task_id == WORKER_TASK_RECON_3D
end

function worker_task_view_names(task_id::Int32)::Vector{String}
    if task_id == WORKER_TASK_RECON_GSR
        return WORKER_VIEW_NAMES_GSR
    elseif task_id == WORKER_TASK_FFT || task_id == WORKER_TASK_POISSON
        return WORKER_VIEW_NAMES_GRID
    elseif task_id == WORKER_TASK_CONDUCTING_SPHERE ||
            task_id == WORKER_TASK_CONDUCTING_CYLINDER
        return WORKER_VIEW_NAMES_SPHERE
    end
    return WORKER_VIEW_NAMES_RECON
end

function worker_normalize_view(task_id::Int32, view_id::Int32)::Int32
    names = worker_task_view_names(task_id)
    return 1 <= Int(view_id) <= length(names) ? view_id : WORKER_VIEW_RECON
end

function worker_view_name(view_id::Int32)::String
    idx = clamp(Int(view_id), 1, length(WORKER_VIEW_NAMES))
    return WORKER_VIEW_NAMES[idx]
end

function worker_view_name(task_id::Int32, view_id::Int32)::String
    names = worker_task_view_names(task_id)
    eff = worker_normalize_view(task_id, view_id)
    return names[Int(eff)]
end

function worker_view_unit(task_id::Int32, view_id::Int32)::String
    eff = worker_normalize_view(task_id, view_id)
    if task_id == WORKER_TASK_RECON_GSR && eff == WORKER_VIEW_SIGMA
        return "T·m"
    end
    return "T"
end

function _safe_worker_task_id(x::Float64)::Int32
    isfinite(x) || return Int32(1)
    return Int32(clamp(round(Int, x), 1, length(WORKER_TASK_NAMES)))
end

function _safe_worker_view_id(x::Float64)::Int32
    isfinite(x) || return Int32(1)
    return Int32(clamp(round(Int, x), 1, length(WORKER_VIEW_NAMES)))
end
