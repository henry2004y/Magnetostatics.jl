module MagneticMirrorDemo

using LinearAlgebra: norm
using Magnetostatics
using StaticArrays: SA
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "magnetic_mirror",
    "Magnetic Mirror & Bottle Confinement",
    "render_magnetic_mirror",
    860,
    430,
    nothing,
    ControlSpec[
        slider_spec("dist", "Coil Spacing d", 1.2, 4.0, 0.1, 2.2; unit = "m", decimals = 1),
        slider_spec("radius", "Coil Radius R", 0.4, 1.4, 0.05, 0.8; unit = "m", decimals = 2),
        slider_spec("i_center", "Center Coil I_c/I_s", 0.0, 1.5, 0.05, 0.0; decimals = 2),
    ],
    PresetSpec[
        PresetSpec(
            "mirror", "Standard Mirror", ["dist" => 2.2, "radius" => 0.8, "i_center" => 0.0],
        ),
        PresetSpec(
            "bottle", "Magnetic Bottle", ["dist" => 2.4, "radius" => 0.7, "i_center" => 0.5],
        ),
        PresetSpec(
            "tight", "High Mirror Ratio", ["dist" => 3.2, "radius" => 0.5, "i_center" => 0.0],
        ),
    ],
)

function _make_field(dist::Float64, radius::Float64, i_center::Float64)
    if i_center <= 1.0e-4
        return MagneticMirror(dist, radius, 1.0e3)
    end
    return MagneticBottle(dist, radius, 1.15 * radius, 1.0e3, i_center * 1.0e3)
end

function build_figure(dist::Float64, radius::Float64, i_center::Float64)::WasmMakie.Figure
    field = _make_field(dist, radius, i_center)
    xmax = max(1.4, 1.45 * radius)
    zmax = max(1.8, 0.75 * dist + 0.6)

    b_mid = norm(field(SA[0.0, 0.0, 0.0]))
    b_max = norm(field(SA[0.0, 0.0, 0.5 * dist]))
    z_scan = collect(range(-zmax, zmax; length = 101))
    b_prof = Vector{Float64}(undef, length(z_scan))
    for i in eachindex(z_scan)
        bm = norm(field(SA[0.0, 0.0, z_scan[i]]))
        b_prof[i] = bm * 1.0e3
        bm > b_max && (b_max = bm)
    end
    rm = b_mid > 1.0e-18 ? b_max / b_mid : 1.0
    lc_deg = rm > 1.0 ? asin(clamp(1.0 / sqrt(rm), 0.0, 1.0)) * (180.0 / Float64(pi)) : 90.0

    fig = WasmMakie.Figure(; size = (860.0, 430.0), fontsize = 13)
    ax1 = WasmMakie.Axis(
        fig[1, 1];
        title = "Field Lines (x-z)",
        xlabel = "x [m]",
        ylabel = "z [m]",
        aspect = WasmMakie.DataAspect(),
        limits = (-xmax, xmax, -zmax, zmax),
    )

    n_seeds = Int64(7)
    k = Int64(1)
    while k <= n_seeds
        frac = -0.8 + 1.6 * Float64(k - 1) / Float64(n_seeds - 1)
        x0 = frac * 0.65 * radius
        xf, zf = trace_fieldline_2d_xz(
            field, x0, 0.0, 0.04, Int64(160), 1.0, -xmax, xmax, -zmax, zmax,
        )
        xb, zb = trace_fieldline_2d_xz(
            field, x0, 0.0, 0.04, Int64(160), -1.0, -xmax, xmax, -zmax, zmax,
        )
        WasmMakie.lines!(ax1, xf, zf; color = :steelblue, linewidth = 1.3)
        WasmMakie.lines!(ax1, xb, zb; color = :steelblue, linewidth = 1.3)
        k += Int64(1)
    end
    WasmMakie.scatter!(
        ax1, Float64[-radius, radius, -radius, radius],
        Float64[-0.5 * dist, -0.5 * dist, 0.5 * dist, 0.5 * dist];
        color = :crimson, markersize = 10,
    )
    if i_center > 1.0e-4
        rc = 1.15 * radius
        WasmMakie.scatter!(
            ax1, Float64[-rc, rc], Float64[0.0, 0.0]; color = :navy, markersize = 10,
        )
    end

    rm_str = string(round(rm; digits = 2))
    lc_str = string(round(lc_deg; digits = 1))
    ax2 = WasmMakie.Axis(
        fig[1, 2];
        title = "On-Axis |B(z)|  (Rm=" * rm_str * ", α=" * lc_str * "°)",
        xlabel = "z [m]",
        ylabel = "|B| [mT]",
    )
    WasmMakie.lines!(ax2, z_scan, b_prof; color = :crimson, linewidth = 2.0)
    WasmMakie.scatter!(
        ax2, Float64[-0.5 * dist, 0.0, 0.5 * dist],
        Float64[
            norm(field(SA[0.0, 0.0, -0.5 * dist])) * 1.0e3,
            b_mid * 1.0e3,
            norm(field(SA[0.0, 0.0, 0.5 * dist])) * 1.0e3,
        ];
        color = :navy, markersize = 8,
    )
    return fig
end

function render_magnetic_mirror(dist::Float64, radius::Float64, i_center::Float64)::Nothing
    fig = build_figure(dist, radius, i_center)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    m = MagneticMirror(2.2, 0.8, 1.0e3)
    @assert mirror_ratio(m, SA[0.0, 0.0, 0.0], SA[0.0, 0.0, 1.1]) > 1.0
    fig = build_figure(2.2, 0.8, 0.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_magnetic_mirror, (Float64, Float64, Float64), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module MagneticMirrorDemo
