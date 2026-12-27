module TrefoilKnotDemo

using LinearAlgebra: norm
using Magnetostatics
using StaticArrays: SA
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "trefoil_knot",
    "Interactive 3D Torus Knot Wire & Biot-Savart Field",
    "render_trefoil_knot",
    860,
    500,
    CameraSpec(240.0, 26.0, 100.0),
    ControlSpec[
        slider_spec("p_wind", "Toroidal p", 2.0, 4.0, 1.0, 2.0),
        slider_spec("q_wind", "Poloidal q", 3.0, 7.0, 1.0, 3.0),
        slider_spec("minor_r", "Minor Radius r", 0.15, 0.55, 0.05, 0.3; decimals = 2),
        slider_spec("n_lines", "Field Lines", 4.0, 10.0, 2.0, 6.0),
    ],
    PresetSpec[
        PresetSpec(
            "trefoil", "Trefoil (2,3)",
            ["p_wind" => 2.0, "q_wind" => 3.0, "minor_r" => 0.3, "n_lines" => 6.0],
        ),
        PresetSpec(
            "cinquefoil", "Cinquefoil (2,5)",
            ["p_wind" => 2.0, "q_wind" => 5.0, "minor_r" => 0.32, "n_lines" => 6.0],
        ),
        PresetSpec(
            "knot34", "(3,4) Knot",
            ["p_wind" => 3.0, "q_wind" => 4.0, "minor_r" => 0.35, "n_lines" => 6.0],
        ),
    ],
)

function _knot_wire_points(R::Float64, r::Float64, p::Int64, q::Int64, nseg::Int64)
    n = Int(nseg)
    xs = Vector{Float64}(undef, n + 1)
    ys = Vector{Float64}(undef, n + 1)
    zs = Vector{Float64}(undef, n + 1)
    pf = Float64(p)
    qf = Float64(q)
    i = 1
    while i <= n + 1
        t = 2.0 * Float64(pi) * Float64(i - 1) / Float64(n)
        sq, cq = sincos(qf * t)
        sp, cp = sincos(pf * t)
        rad = R + r * cq
        xs[i] = rad * cp
        ys[i] = rad * sp
        zs[i] = r * sq
        i += 1
    end
    return xs, ys, zs
end

function build_figure(
        p_wind::Float64, q_wind::Float64, minor_r::Float64, n_lines::Float64,
        az_deg::Float64, el_deg::Float64, zoom_pct::Float64,
    )::WasmMakie.Figure
    p = max(1, round(Int64, p_wind))
    q = max(1, round(Int64, q_wind))
    R = 1.0
    knot = TorusKnot(R, minor_r, Int(p), Int(q), 10.0)
    wire = discretize_knot(knot, 120)
    bs = BiotSavart(; core_radius = 0.04)
    field = pos -> solve(bs, wire, pos)

    wx, wy, wz = _knot_wire_points(R, minor_r, p, q, Int64(120))
    lim = R + minor_r + 0.8

    fig = WasmMakie.Figure(; size = (860.0, 500.0), fontsize = 13)
    ax = WasmMakie.Axis3(
        fig[1, 1];
        title = "Torus Knot (" * string(p) * ", " * string(q) * ") Biot-Savart Field",
        xlabel = "x",
        ylabel = "y",
        zlabel = "z",
        aspect = :data,
        azimuth = az_deg * (Float64(pi) / 180.0),
        elevation = el_deg * (Float64(pi) / 180.0),
        zoom_mult = zoom_pct / 100.0,
        perspectiveness = 0.25,
        limits = (-lim, lim, -lim, lim, -0.75 * lim, 0.75 * lim),
    )

    WasmMakie.lines!(ax, wx, wy, wz; color = :crimson, linewidth = 3.0)

    nseed = max(2, round(Int64, n_lines))
    stop_fn = r -> (abs(r[1]) > lim || abs(r[2]) > lim || abs(r[3]) > lim)
    i = Int64(1)
    while i <= nseed
        phi = 2.0 * Float64(pi) * Float64(i - 1) / Float64(nseed)
        sp, cp = sincos(phi)
        r0 = SA[0.55 * cp, 0.55 * sp, 0.0]
        xf, yf, zf, _ = trace_fieldline_3d(field, r0, 0.06, Int64(120), 1.0, stop_fn)
        xb, yb, zb, _ = trace_fieldline_3d(field, r0, 0.06, Int64(120), -1.0, stop_fn)
        WasmMakie.lines!(ax, xf, yf, zf; color = (:steelblue, 0.75), linewidth = 1.2)
        WasmMakie.lines!(ax, xb, yb, zb; color = (:steelblue, 0.75), linewidth = 1.2)
        i += Int64(1)
    end
    return fig
end

function render_trefoil_knot(
        p_wind::Float64, q_wind::Float64, minor_r::Float64, n_lines::Float64,
        az_deg::Float64, el_deg::Float64, zoom_pct::Float64,
    )::Nothing
    fig = build_figure(p_wind, q_wind, minor_r, n_lines, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    knot = TrefoilKnot(1.0, 0.3, 10.0)
    wire = discretize_knot(knot, 120)
    b0 = solve(BiotSavart(), wire, SA[0.0, 0.0, 0.0])
    @assert all(isfinite, b0) && norm(b0) > 0.0
    fig = build_figure(2.0, 3.0, 0.3, 6.0, 240.0, 26.0, 100.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_trefoil_knot, ntuple(_ -> Float64, 7), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module TrefoilKnotDemo
