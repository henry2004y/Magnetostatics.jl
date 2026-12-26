module TokamakSolovevDemo

using Magnetostatics
using StaticArrays: SA
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "tokamak_solovev",
    "Solov'ev Equilibrium & 3D Helical Flux Surfaces",
    "render_tokamak_solovev",
    860,
    460,
    CameraSpec(230.0, 24.0, 100.0),
    ControlSpec[
        slider_spec("kappa", "Elongation κ", 0.8, 2.2, 0.05, 1.5; decimals = 2),
        slider_spec("q0", "Safety Factor q₀", 0.8, 3.0, 0.05, 1.2; decimals = 2),
        slider_spec(
            "r0", "Major Radius R₀", 1.2, 2.4, 0.05, 1.8; unit = "m", decimals = 2,
        ),
    ],
    PresetSpec[
        PresetSpec(
            "circular", "Circular (κ=1.0)", ["kappa" => 1.0, "q0" => 1.2, "r0" => 1.8],
        ),
        PresetSpec(
            "elongated", "Elongated (κ=1.6)", ["kappa" => 1.6, "q0" => 1.2, "r0" => 1.8],
        ),
        PresetSpec(
            "high_q", "High q₀ (q₀=2.2)", ["kappa" => 1.5, "q0" => 2.2, "r0" => 1.8],
        ),
    ],
)

function build_figure(
        kappa::Float64, q0::Float64, r0::Float64,
        az_deg::Float64, el_deg::Float64, zoom_pct::Float64,
    )::WasmMakie.Figure
    eq = SolovevEquilibrium(2.0, r0, kappa, q0)
    a_r = 0.45 * r0
    z_lim = 1.25 * kappa * a_r

    fig = WasmMakie.Figure(; size = (860.0, 460.0), fontsize = 13)
    ax1 = WasmMakie.Axis(
        fig[1, 1];
        title = "Poloidal Flux ψ(R, Z)",
        xlabel = "R [m]",
        ylabel = "Z [m]",
        aspect = WasmMakie.DataAspect(),
        limits = (r0 - 1.25 * a_r, r0 + 1.25 * a_r, -z_lim, z_lim),
    )

    nr = 41
    nz = 41
    rs = collect(range(r0 - 1.2 * a_r, r0 + 1.2 * a_r; length = nr))
    zs = collect(range(-z_lim, z_lim; length = nz))
    psi = Matrix{Float64}(undef, nr, nz)
    pmax = 0.0
    for j in 1:nz, i in 1:nr
        v = poloidal_flux(eq, SA[rs[i], 0.0, zs[j]])
        psi[i, j] = v
        v > pmax && (pmax = v)
    end
    levels = Float64[pmax * Float64(k) / 14.0 for k in 1:12]
    plot_contours_2d!(ax1, rs, zs, psi, levels; color = :steelblue, linewidth = 1.2)

    res = locate_poloidal_critical_point(
        eq, (r0 + 0.1, 0.05); bounds = (0.3 * r0, 2.0 * r0, -z_lim, z_lim),
    )
    if res.status === :converged
        WasmMakie.scatter!(
            ax1, Float64[res.R], Float64[res.Z]; color = :crimson, markersize = 11,
        )
    end

    lim3 = r0 + 1.2 * a_r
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
        limits = (-lim3, lim3, -lim3, lim3, -z_lim, z_lim),
    )
    stop_fn = r -> (hypot(r[1], r[2]) < 0.25 * r0 || abs(r[3]) > 1.5 * z_lim)
    x1, y1, z1, _ = trace_fieldline_3d(
        eq, SA[r0 + 0.35 * a_r, 0.0, 0.0], 0.08, Int64(420), 1.0, stop_fn,
    )
    x2, y2, z2, _ = trace_fieldline_3d(
        eq, SA[r0 + 0.65 * a_r, 0.0, 0.0], 0.08, Int64(420), 1.0, stop_fn,
    )
    WasmMakie.lines!(ax2, x1, y1, z1; color = :crimson, linewidth = 1.5)
    WasmMakie.lines!(ax2, x2, y2, z2; color = :steelblue, linewidth = 1.2)
    return fig
end

function render_tokamak_solovev(
        kappa::Float64, q0::Float64, r0::Float64,
        az_deg::Float64, el_deg::Float64, zoom_pct::Float64,
    )::Nothing
    fig = build_figure(kappa, q0, r0, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    eq = SolovevEquilibrium(2.0, 1.8, 1.5, 1.2)
    res = locate_poloidal_critical_point(eq, (2.0, 0.05))
    @assert res.status === :converged && res.kind === :O_point
    @assert abs(res.R - 1.8) < 1.0e-8
    fig = build_figure(1.5, 1.2, 1.8, 230.0, 24.0, 100.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_tokamak_solovev, ntuple(_ -> Float64, 6), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module TokamakSolovevDemo
