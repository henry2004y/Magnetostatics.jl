module WasmDemos

include("common.jl")
include("dipole.jl")
include("permanent_magnets.jl")
include("current_loop.jl")
include("magnetic_mirror.jl")
include("flare.jl")
include("tokamak_solovev.jl")
include("current_sheet.jl")
include("trefoil_knot.jl")
include("magnetosphere.jl")
include("biot_savart.jl")
include("parker_spiral.jl")
include("taylor_state.jl")
include("reconstruction_preview.jl")

const DEMO_MODULES = (
    DipoleDemo,
    PermanentMagnetsDemo,
    CurrentLoopDemo,
    MagneticMirrorDemo,
    FlareDemo,
    TokamakSolovevDemo,
    CurrentSheetDemo,
    TrefoilKnotDemo,
    MagnetosphereDemo,
    BiotSavartDemo,
    ParkerSpiralDemo,
    TaylorStateDemo,
    ReconstructionPreviewDemo,
)

function build_all_wasm(
        out_dir::AbstractString;
        only::Union{Nothing, Vector{String}} = nothing,
        force::Bool = false,
    )::Vector{String}
    WasmDemoCommon.write_shared_assets(out_dir; force)
    built = String[]
    for mod in DEMO_MODULES
        if only === nothing || mod.SPEC.name in only
            push!(built, mod.build!(out_dir; force))
        end
    end
    return built
end

end # module WasmDemos
