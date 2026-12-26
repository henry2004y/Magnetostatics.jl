module DipoleDemo

using LinearAlgebra: norm
using Magnetostatics
using StaticArrays: SVector, SA
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "dipole",
    "Interactive 3D Magnetic Dipole Field",
    "render_dipole",
    860,
    500,
    CameraSpec(255.6, 22.5, 100.0),
    ControlSpec[
        slider_spec("tilt_deg", "Dipole Tilt", -45.0, 45.0, 1.0, 0.0; unit = "°"),
        slider_spec("l_shell", "Shell Radius L", 1.5, 4.0, 0.1, 2.5; decimals = 1),
        slider_spec("n_planes", "Azimuth Planes", 4.0, 12.0, 1.0, 8.0),
        toggle_spec("color_bmag", "Color by log₁₀|B|", true; group = "style"),
    ],
    PresetSpec[
        PresetSpec(
            "aligned", "Aligned Dipole",
            ["tilt_deg" => 0.0, "l_shell" => 2.5, "n_planes" => 8.0, "color_bmag" => 1.0],
        ),
        PresetSpec(
            "tilted", "Tilted (+25°)",
            ["tilt_deg" => 25.0, "l_shell" => 3.0, "n_planes" => 8.0, "color_bmag" => 1.0],
        ),
        PresetSpec(
            "dense", "Dense Shells",
            ["tilt_deg" => 10.0, "l_shell" => 3.5, "n_planes" => 12.0, "color_bmag" => 0.0],
        ),
    ],
)

function _make_dipole(tilt_deg::Float64)
    st, ct = sincos(tilt_deg * (Float64(pi) / 180.0))
    return Dipole(SA[st, 0.0, ct])
end

function build_figure(
        tilt_deg::Float64,
        l_shell::Float64,
        n_planes::Float64,
        color_bmag::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    dip = _make_dipole(tilt_deg)
    st, ct = sincos(tilt_deg * (Float64(pi) / 180.0))
    m_hat = SA[st, 0.0, ct]
    e1 = SA[ct, 0.0, -st]
    e2 = SA[0.0, 1.0, 0.0]

    lim = max(2.2, l_shell + 0.4)
    fig = WasmMakie.Figure(; size = (860.0, 500.0), fontsize = 13)
    ax = WasmMakie.Axis3(
        fig[1, 1];
        title = "3D Magnetic Dipole Field Lines",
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

    add_sphere_wireframe!(ax, 1.0; color = (:steelblue, 0.45), linewidth = 0.9)

    nphi = max(2, round(Int64, n_planes))
    stop_fn = r -> (r[1]^2 + r[2]^2 + r[3]^2 < 1.0)
    use_color = color_bmag > 0.5
    last_ln = nothing

    ip = Int64(1)
    while ip <= nphi
        phi = 2.0 * Float64(pi) * Float64(ip - 1) / Float64(nphi)
        sp, cp = sincos(phi)
        eq_dir = cp * e1 + sp * e2
        r0 = l_shell * eq_dir
        xf, yf, zf, bf = trace_fieldline_3d(dip, r0, 0.04, Int64(220), 1.0, stop_fn)
        xb, yb, zb, bb = trace_fieldline_3d(dip, r0, 0.04, Int64(220), -1.0, stop_fn)
        nb = length(xb)
        nf = length(xf)
        ntot = nb + max(0, nf - 1)
        xs = Vector{Float64}(undef, ntot)
        ys = Vector{Float64}(undef, ntot)
        zs = Vector{Float64}(undef, ntot)
        cs = Vector{Float64}(undef, ntot)
        k = 1
        while k <= nb
            idx = nb - k + 1
            xs[k] = xb[idx]
            ys[k] = yb[idx]
            zs[k] = zb[idx]
            cs[k] = log10(max(bb[idx], 1.0e-12))
            k += 1
        end
        j = 2
        while j <= nf
            xs[k] = xf[j]
            ys[k] = yf[j]
            zs[k] = zf[j]
            cs[k] = log10(max(bf[j], 1.0e-12))
            k += 1
            j += 1
        end
        if use_color
            last_ln = WasmMakie.lines!(ax, xs, ys, zs; color = cs, colormap = :plasma, linewidth = 1.8)
        else
            WasmMakie.lines!(ax, xs, ys, zs; color = :tomato, linewidth = 1.5)
        end
        ip += Int64(1)
    end

    WasmMakie.lines!(
        ax,
        Float64[-1.4 * m_hat[1], 1.4 * m_hat[1]],
        Float64[0.0, 0.0],
        Float64[-1.4 * m_hat[3], 1.4 * m_hat[3]];
        color = :black,
        linewidth = 2.0,
    )
    if use_color && last_ln !== nothing
        WasmMakie.Colorbar(fig[1, 2], last_ln; label = "log₁₀|B|")
    end
    return fig
end

function render_dipole(
        tilt_deg::Float64, l_shell::Float64, n_planes::Float64, color_bmag::Float64,
        az_deg::Float64, el_deg::Float64, zoom_pct::Float64,
    )::Nothing
    fig = build_figure(tilt_deg, l_shell, n_planes, color_bmag, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    dip = _make_dipole(0.0)
    @assert norm(dip(SA[1.0, 0.0, 0.0])) ≈ 1.0e-7 rtol = 1.0e-10
    fig = build_figure(0.0, 2.5, 8.0, 1.0, 255.6, 22.5, 100.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 50
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_dipole, ntuple(_ -> Float64, 7), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module DipoleDemo
