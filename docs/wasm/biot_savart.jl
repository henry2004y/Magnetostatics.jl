module BiotSavartDemo

using LinearAlgebra: norm
using Magnetostatics
using StaticArrays: SVector, SA
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "biot_savart",
    "Biot-Savart Wire Loop & Conducting Wall",
    "render_biot_savart",
    860,
    430,
    nothing,
    ControlSpec[
        slider_spec("tilt_deg", "Loop Tilt", 0.0, 60.0, 2.0, 20.0; unit = "°"),
        slider_spec(
            "wall_h", "Wall Distance h", 0.75, 1.8, 0.05, 0.9; unit = "m", decimals = 2,
        ),
        toggle_spec("use_wall", "Conducting Wall (z = -h)", true),
    ],
    PresetSpec[
        PresetSpec(
            "free", "Free-Space Loop",
            ["tilt_deg" => 0.0, "wall_h" => 1.0, "use_wall" => 0.0],
        ),
        PresetSpec(
            "tilted", "Tilted Loop",
            ["tilt_deg" => 35.0, "wall_h" => 1.0, "use_wall" => 0.0],
        ),
        PresetSpec(
            "wall", "Conducting Wall",
            ["tilt_deg" => 25.0, "wall_h" => 0.8, "use_wall" => 1.0],
        ),
    ],
)

function _discretize_loop_typed(
        radius::Float64, current::Float64,
        st::Float64, ct::Float64, nseg::Int,
    )::Wire{Float64}
    u = SA[ct, 0.0, -st]
    v = SA[0.0, 1.0, 0.0]
    pts = Vector{SVector{3, Float64}}(undef, nseg + 1)
    for i in 1:(nseg + 1)
        th = 2.0 * Float64(pi) * Float64(i - 1) / Float64(nseg)
        s, c = sincos(th)
        pts[i] = radius * (c * u + s * v)
    end
    return Wire(pts, current)
end

function _plot_fieldlines!(
        ax1::WasmMakie.Axis, bs, wire::Wire{Float64},
        st::Float64, ct::Float64, xlim::Float64, zmin::Float64, zmax::Float64,
    )
    field = pos -> solve(bs, wire, pos)
    n_seeds = Int64(7)
    k = Int64(1)
    while k <= n_seeds
        frac = -0.8 + 1.6 * Float64(k - 1) / Float64(n_seeds - 1)
        x0 = frac * 0.55 * ct
        z0 = -frac * 0.55 * st
        xf, zf = trace_fieldline_2d_xz(
            field, x0, z0, 0.04, Int64(140), 1.0, -xlim, xlim, zmin, zmax,
        )
        xb, zb = trace_fieldline_2d_xz(
            field, x0, z0, 0.04, Int64(140), -1.0, -xlim, xlim, zmin, zmax,
        )
        WasmMakie.lines!(ax1, xf, zf; color = :steelblue, linewidth = 1.3)
        WasmMakie.lines!(ax1, xb, zb; color = :steelblue, linewidth = 1.3)
        k += Int64(1)
    end
    return nothing
end

function build_figure(
        tilt_deg::Float64, wall_h::Float64, use_wall_val::Float64,
    )::WasmMakie.Figure
    use_wall = use_wall_val > 0.5
    st, ct = sincos(tilt_deg * (Float64(pi) / 180.0))
    eff_h = max(wall_h, 0.75 * abs(st) + 0.06)
    wire = _discretize_loop_typed(0.75, 1.0e3, st, ct, 48)
    bs_open = BiotSavart(; core_radius = 0.04)
    zmin = use_wall ? -eff_h : -1.6
    zmax = 1.6
    xlim = 1.8

    fig = WasmMakie.Figure(; size = (860.0, 430.0), fontsize = 13)
    ax1 = WasmMakie.Axis(
        fig[1, 1];
        title = use_wall ? "Field Lines (With Image Wall)" : "Field Lines (Open Space)",
        xlabel = "x [m]",
        ylabel = "z [m]",
        aspect = WasmMakie.DataAspect(),
        limits = (-xlim, xlim, min(-1.6, -eff_h - 0.15), zmax),
    )

    if use_wall
        bs_wall = BiotSavart(ConductingWall(3, -eff_h); core_radius = 0.04)
        _plot_fieldlines!(ax1, bs_wall, wire, st, ct, xlim, zmin, zmax)
    else
        _plot_fieldlines!(ax1, bs_open, wire, st, ct, xlim, zmin, zmax)
    end

    # Loop intersection points in the x-z plane
    lx = 0.75 * ct
    lz = -0.75 * st
    WasmMakie.scatter!(
        ax1, Float64[-lx, lx], Float64[-lz, lz]; color = :crimson, markersize = 10,
    )
    if use_wall
        WasmMakie.lines!(
            ax1, Float64[-xlim, xlim], Float64[-eff_h, -eff_h];
            color = :black, linewidth = 2.4,
        )
    end

    ax2 = WasmMakie.Axis(
        fig[1, 2];
        title = "Normal Field Bz at z = -h + 0.02",
        xlabel = "x [m]",
        ylabel = "Bz [mT]",
    )
    xs = collect(range(-xlim, xlim; length = 91))
    z_probe = -eff_h + 0.02
    bz_open = Float64[solve(bs_open, wire, SA[x, 0.0, z_probe])[3] * 1.0e3 for x in xs]
    WasmMakie.lines!(ax2, xs, bz_open; color = (:steelblue, 0.65), linewidth = 1.6)
    if use_wall
        bs_wall = BiotSavart(ConductingWall(3, -eff_h); core_radius = 0.04)
        bz_wall = Float64[solve(bs_wall, wire, SA[x, 0.0, z_probe])[3] * 1.0e3 for x in xs]
        WasmMakie.lines!(ax2, xs, bz_wall; color = :crimson, linewidth = 2.2)
    end
    WasmMakie.lines!(
        ax2, Float64[-xlim, xlim], Float64[0.0, 0.0]; color = (:gray, 0.5), linewidth = 1.0,
    )
    return fig
end

function render_biot_savart(
        tilt_deg::Float64, wall_h::Float64, use_wall_val::Float64,
    )::Nothing
    fig = build_figure(tilt_deg, wall_h, use_wall_val)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    st, ct = sincos(25.0 * (Float64(pi) / 180.0))
    wire = _discretize_loop_typed(0.75, 1.0e3, st, ct, 48)
    bs_wall = BiotSavart(ConductingWall(3, -0.8); core_radius = 0.04)
    bz = solve(bs_wall, wire, SA[0.2, 0.0, -0.8])[3]
    @assert isfinite(bz) && abs(bz) < 1.0e-12
    @assert 0.75 * sin(60.0 * (Float64(pi) / 180.0)) + 0.04 < 0.75
    fig = build_figure(20.0, 0.9, 1.0)
    fig_max = build_figure(60.0, 0.75, 1.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    rec_max = WasmMakie.RecordingCtx(; canvas_w = fig_max.width, canvas_h = fig_max.height)
    WasmMakie.render!(fig_max, rec_max)
    @assert length(rec.commands) > 40
    @assert length(rec_max.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_biot_savart, (Float64, Float64, Float64), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module BiotSavartDemo
