module MagnetostaticsGUI

using LinearAlgebra: cross, det, dot, norm, normalize
using MagnetostaticsCore
using MagnetostaticsCore: μ₀, μ0_4π, _current_loop_unchecked, _ellipke, _cel
using StaticArrays: SA, SMatrix, SVector
using Strata

export Vec3, Vec3f, SourceSpec, ChamberSpec, default_chamber, update_chamber_cache!
export TopologyScene, FieldLineData, SliceData
export NullPointInfo, LineCutData, TopologyMetrics, AppState, WorkerBridgeState
export PRESET_NAMES, SOURCE_KIND_NAMES, SLICE_PLANE_NAMES, SLICE_QTY_NAMES
export WORKER_TASK_NAMES, WORKER_VIEW_NAMES
export WORKER_TASK_RECON_AXI, WORKER_TASK_RECON_3D, WORKER_TASK_RECON_GSR
export WORKER_TASK_FFT, WORKER_TASK_POISSON, WORKER_TASK_CONDUCTING_SPHERE
export WORKER_TASK_CONDUCTING_CYLINDER
export WORKER_VIEW_RECON, WORKER_VIEW_ERROR, WORKER_VIEW_SIGMA
export mg_shm_spec, worker_connect_inmemory!, worker_attach!, worker_start!
export worker_stop!, worker_send_solve!, worker_poll!, worker_texture
export worker_task_view_names, worker_view_unit
export worker_task_has_uncertainty, worker_normalize_view
export MCP_DEFAULT_PORT, AgentSnapshot, McpServer
export mcp_server_start!, mcp_server_stop!, mcp_server_poll!, mcp_endpoint_url
export agent_tool_schemas, dispatch_agent_tool!, undo_agent_edit!
export send_to_testparticle!, run_mcp_stdio
export load_preset!, add_source!, eval_b, eval_psi, compile_expr_program, eval_expr_b
export trace_scene_fieldlines!, sample_slice!, detect_nulls!, compute_cut_and_metrics!
export write_field_vti, write_field_vtk, write_geometry_vtp, write_cut_csv
export save_project_json, load_project_json, generate_julia_script, write_julia_script
export run_gui, render_screenshot, recompute_all!

include("vec3.jl")
include("json_mini.jl")
include("atlas_io.jl")
include("expr_vm.jl")
include("sources.jl")
include("field_eval.jl")
include("tracing.jl")
include("viewport3d.jl")
include("io_vtk.jl")
include("io_project.jl")
include("worker_protocol.jl")
include("worker_bridge.jl")
include("agent_state.jl")
include("app.jl")
include("agent_tools.jl")
include("mcp_server.jl")

function (@main)(args::Vector{String})::Cint
    return run_gui(; args = args)
end

end # module MagnetostaticsGUI
