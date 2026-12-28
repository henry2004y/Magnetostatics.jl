module CurrentSheetDemo

using Magnetostatics
using StaticArrays: SA
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "current_sheet",
    "Harris, Asymmetric, Guide-Field & Fadeev Current Sheets",
    "render_current_sheet",
    860,
    430,
    nothing,
    ControlSpec[
        slider_spec("eps", "Island Amplitude ε", 0.0, 0.6, 0.02, 0.3; decimals = 2),
        slider_spec("L", "Half-Width L", 0.3, 1.5, 0.05, 0.8; decimals = 2),
        slider_spec("bg", "Guide Field B_g", 0.0, 1.0, 0.05, 0.0; decimals = 2),
        slider_spec("asym", "Asymmetry (B₁-B₂)/2", 0.0, 0.6, 0.05, 0.0; decimals = 2),
    ],
    PresetSpec[
        PresetSpec(
            "harris", "Harris Sheet",
            ["eps" => 0.0, "L" => 0.8, "bg" => 0.0, "asym" => 0.0],
        ),
        PresetSpec(
            "fadeev", "Fadeev Island",
            ["eps" => 0.35, "L" => 0.8, "bg" => 0.0, "asym" => 0.0],
        ),
        PresetSpec(
            "asym", "Asymmetric",
            ["eps" => 0.0, "L" => 0.8, "bg" => 0.0, "asym" => 0.45],
        ),
        PresetSpec(
            "guide", "Guide Field",
            ["eps" => 0.3, "L" => 0.8, "bg" => 0.6, "asym" => 0.0],
        ),
    ],
)

@inline function _sheet_psi(
        x::Float64, z::Float64, L::Float64, eps::Float64, asym::Float64,
    )
    if eps > 1.0e-3
        return -L * log(cosh(z / L) + eps * cos(x / L)) - asym * z
    end
    return -L * log(cosh(z / L)) - asym * z
end

@inline function _sheet_bx_jy(
        z::Float64, L::Float64, eps::Float64, asym::Float64,
    )
    u = z / L
    if eps > 1.0e-3
        denom = cosh(u) + eps
        bx = sinh(u) / denom + asym
        jy = (1.0 - eps * eps) / (L * denom * denom)
        return bx, jy
    end
    t = tanh(u)
    s2 = sech(u)^2
    return t + asym, s2 / L
end

function build_figure(
        eps::Float64, L::Float64, bg::Float64, asym::Float64,
    )::WasmMakie.Figure
    xlim = 4.2 * L
    zlim = 2.6 * L

    fig = WasmMakie.Figure(; size = (860.0, 430.0), fontsize = 13)
    ax1 = WasmMakie.Axis(
        fig[1, 1];
        title = "In-Plane Flux ψ(x, z) & Nulls",
        xlabel = "x",
        ylabel = "z",
        aspect = WasmMakie.DataAspect(),
        limits = (-xlim, xlim, -zlim, zlim),
    )

    nx = 55
    nz = 41
    xs = collect(range(-xlim, xlim; length = nx))
    zs = collect(range(-zlim, zlim; length = nz))
    psi = Matrix{Float64}(undef, nx, nz)
    pmin = Inf
    pmax = -Inf
    for j in 1:nz, i in 1:nx
        v = _sheet_psi(xs[i], zs[j], L, eps, asym)
        psi[i, j] = v
        v < pmin && (pmin = v)
        v > pmax && (pmax = v)
    end
    levels = Float64[pmin + (pmax - pmin) * Float64(k) / 14.0 for k in 1:13]
    plot_contours_2d!(ax1, xs, zs, psi, levels; color = :steelblue, linewidth = 1.2)

    if eps > 1.0e-3 && abs(asym) < 1.0e-3
        fad = FadeevIsland(1.0, L, L, eps)
        rx = locate_magnetic_null(fad, SA[0.05, 0.0, 0.04])
        ro = locate_magnetic_null(fad, SA[Float64(pi) * L - 0.05, 0.0, 0.04])
        if rx.status === :converged
            WasmMakie.scatter!(
                ax1, Float64[0.0], Float64[0.0]; color = :orange, markersize = 11,
            )
        end
        if ro.status === :converged
            WasmMakie.scatter!(
                ax1, Float64[-Float64(pi) * L, Float64(pi) * L],
                Float64[0.0, 0.0]; color = :crimson, markersize = 11,
            )
        end
    end

    ax2 = WasmMakie.Axis(
        fig[1, 2];
        title = "Profiles Bx(z), By(z), Jy(z)",
        xlabel = "z",
        ylabel = "Normalized Value",
    )
    zline = collect(range(-zlim, zlim; length = 101))
    bx = Vector{Float64}(undef, length(zline))
    jy = Vector{Float64}(undef, length(zline))
    by = fill(bg, length(zline))
    for i in eachindex(zline)
        bxi, jyi = _sheet_bx_jy(zline[i], L, eps, asym)
        bx[i] = bxi
        jy[i] = jyi
    end
    WasmMakie.lines!(ax2, zline, bx; color = :steelblue, linewidth = 2.0)
    WasmMakie.lines!(ax2, zline, jy; color = :crimson, linewidth = 2.0)
    if bg > 1.0e-3
        WasmMakie.lines!(ax2, zline, by; color = :forestgreen, linewidth = 1.6)
    end
    WasmMakie.lines!(
        ax2, Float64[-zlim, zlim], Float64[0.0, 0.0]; color = (:gray, 0.5), linewidth = 1.0,
    )
    return fig
end

function render_current_sheet(
        eps::Float64, L::Float64, bg::Float64, asym::Float64,
    )::Nothing
    fig = build_figure(eps, L, bg, asym)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    fad = FadeevIsland(1.0, 0.8, 0.8, 0.35)
    res_x = locate_magnetic_null(fad, SA[0.05, 0.0, 0.04])
    @assert res_x.status === :converged
    dz = 1.0e-6
    z0 = 0.2
    for eps_val in (0.0, 0.3)
        dpsi = -(
            _sheet_psi(0.0, z0 + dz, 0.8, eps_val, 0.45) -
                _sheet_psi(0.0, z0 - dz, 0.8, eps_val, 0.45)
        ) / (2.0 * dz)
        @assert isapprox(dpsi, _sheet_bx_jy(z0, 0.8, eps_val, 0.45)[1]; atol = 1.0e-7)
    end
    jy_ref = current_density(fad, SA[0.0, 0.0, z0])[2] * Magnetostatics.μ₀
    @assert isapprox(_sheet_bx_jy(z0, 0.8, 0.35, 0.0)[2], jy_ref; rtol = 1.0e-12)
    fig = build_figure(0.35, 0.8, 0.0, 0.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_current_sheet, ntuple(_ -> Float64, 4), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module CurrentSheetDemo
