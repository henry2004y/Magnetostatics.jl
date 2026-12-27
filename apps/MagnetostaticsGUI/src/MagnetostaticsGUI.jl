module MagnetostaticsGUI

using LinearAlgebra: cross, det, dot, norm, normalize
using MagnetostaticsCore
using MagnetostaticsCore: μ₀, μ0_4π, _current_loop_unchecked
using StaticArrays: SA, SMatrix, SVector
using Strata

export Vec3, Vec3f, SourceSpec, TopologyScene, FieldLineData, SliceData
export NullPointInfo, LineCutData, TopologyMetrics, AppState
export PRESET_NAMES, SOURCE_KIND_NAMES, SLICE_PLANE_NAMES, SLICE_QTY_NAMES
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
include("app.jl")

function (@main)(args::Vector{String})::Cint
    return run_gui(; args = args)
end

end # module MagnetostaticsGUI
