module TaylorStateDemo

using Magnetostatics
using StaticArrays: SA
import WasmMakie
using ..WasmDemoCommon

const J0_FIRST_ZERO = 2.4048255577

const SPEC = DemoSpec(
    "taylor_state",
    "Woltjer-Taylor Force-Free State (RFP Reversal)",
    "render_taylor_state",
    860,
    450,
    CameraSpec(235.0, 22.0, 100.0),
    ControlSpec[
        slider_spec(
            "alpha", "Parameter α", 0.5, 5.5, 0.1, 3.0; unit = "1/m", decimals = 1,
        ),
        slider_spec(
            "r_seed", "Outer Seed r", 0.2, 1.0, 0.05, 0.6; unit = "m", decimals = 2,
        ),
    ],
    PresetSpec[
        PresetSpec("low", "Low Twist (α=1.5)", ["alpha" => 1.5, "r_seed" => 0.6]),
        PresetSpec("rfp", "RFP Reversal (α=3.0)", ["alpha" => 3.0, "r_seed" => 0.9]),
        PresetSpec("high", "High Twist (α=4.8)", ["alpha" => 4.8, "r_seed" => 0.85]),
    ],
)

function build_figure(
        alpha::Float64, r_seed::Float64,
        az_deg::Float64, el_deg::Float64, zoom_pct::Float64,
    )::WasmMakie.Figure
    state = TaylorState(1.0, alpha; center = SA[0.0, 0.0])
    r_rev = J0_FIRST_ZERO / alpha
    r_max = 1.4

    fig = WasmMakie.Figure(; size = (860.0, 450.0), fontsize = 13)
    rev_str = string(round(r_rev; digits = 2))
    ax1 = WasmMakie.Axis(
        fig[1, 1];
        title = "Radial Profiles  (r_rev = " * rev_str * " m)",
        xlabel = "r [m]",
        ylabel = "B / B₀",
    )

    rs = collect(range(0.0, r_max; length = 101))
    bz = Vector{Float64}(undef, length(rs))
    bt = Vector{Float64}(undef, length(rs))
    for i in eachindex(rs)
        b = state(SA[rs[i], 0.0, 0.0])
        bt[i] = b[2]
        bz[i] = b[3]
    end
    WasmMakie.lines!(ax1, rs, bz; color = :steelblue, linewidth = 2.1)
    WasmMakie.lines!(ax1, rs, bt; color = :crimson, linewidth = 2.1)
    WasmMakie.lines!(
        ax1, Float64[0.0, r_max], Float64[0.0, 0.0];
        color = (:gray, 0.6), linewidth = 1.0,
    )
    if r_rev <= r_max
        WasmMakie.lines!(
            ax1, Float64[r_rev, r_rev], Float64[-0.5, 1.0];
            color = :forestgreen, linewidth = 1.4,
        )
        WasmMakie.scatter!(
            ax1, Float64[r_rev], Float64[0.0]; color = :forestgreen, markersize = 9,
        )
    end

    lim_r = max(1.0, r_seed + 0.15)
    ax2 = WasmMakie.Axis3(
        fig[1, 2];
        title = "3D Helical Field Lines",
        xlabel = "x [m]",
        ylabel = "y [m]",
        zlabel = "z [m]",
        aspect = :data,
        azimuth = az_deg * (Float64(pi) / 180.0),
        elevation = el_deg * (Float64(pi) / 180.0),
        zoom_mult = zoom_pct / 100.0,
        perspectiveness = 0.25,
        limits = (-lim_r, lim_r, -lim_r, lim_r, -1.8, 1.8),
    )

    stop_fn = r -> (abs(r[3]) > 1.8 || hypot(r[1], r[2]) > lim_r + 0.2)
    r_in = 0.45 * r_seed
    x1f, y1f, z1f, _ = trace_fieldline_3d(
        state, SA[r_in, 0.0, 0.0], 0.05, Int64(180), 1.0, stop_fn,
    )
    x1b, y1b, z1b, _ = trace_fieldline_3d(
        state, SA[r_in, 0.0, 0.0], 0.05, Int64(180), -1.0, stop_fn,
    )
    x2f, y2f, z2f, _ = trace_fieldline_3d(
        state, SA[r_seed, 0.0, 0.0], 0.05, Int64(220), 1.0, stop_fn,
    )
    x2b, y2b, z2b, _ = trace_fieldline_3d(
        state, SA[r_seed, 0.0, 0.0], 0.05, Int64(220), -1.0, stop_fn,
    )
    WasmMakie.lines!(ax2, x1f, y1f, z1f; color = :steelblue, linewidth = 1.6)
    WasmMakie.lines!(ax2, x1b, y1b, z1b; color = :steelblue, linewidth = 1.6)
    WasmMakie.lines!(ax2, x2f, y2f, z2f; color = :crimson, linewidth = 1.6)
    WasmMakie.lines!(ax2, x2b, y2b, z2b; color = :crimson, linewidth = 1.6)
    return fig
end

function render_taylor_state(
        alpha::Float64, r_seed::Float64,
        az_deg::Float64, el_deg::Float64, zoom_pct::Float64,
    )::Nothing
    fig = build_figure(alpha, r_seed, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    st = TaylorState(1.0, 3.0; center = SA[0.0, 0.0])
    r_rev = J0_FIRST_ZERO / 3.0
    @assert abs(st(SA[r_rev, 0.0, 0.0])[3]) < 1.0e-6
    fig = build_figure(3.0, 0.9, 235.0, 22.0, 100.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_taylor_state, ntuple(_ -> Float64, 5), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module TaylorStateDemo
