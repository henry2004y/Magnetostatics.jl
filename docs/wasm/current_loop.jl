module CurrentLoopDemo

using Magnetostatics
using StaticArrays: SA
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "current_loop",
    "Current Loop, Helmholtz & Anti-Helmholtz Coils",
    "render_current_loop",
    860,
    430,
    nothing,
    ControlSpec[
        slider_spec("radius", "Coil Radius R", 0.4, 1.5, 0.05, 1.0; unit = "m", decimals = 2),
        slider_spec("sep", "Separation d", 0.0, 2.0, 0.05, 1.0; unit = "m", decimals = 2),
        slider_spec("i_ratio", "Current Ratio I₂/I₁", -1.5, 1.5, 0.05, 1.0; decimals = 2),
    ],
    PresetSpec[
        PresetSpec("single", "Single Loop", ["radius" => 1.0, "sep" => 0.0, "i_ratio" => 0.0]),
        PresetSpec("helmholtz", "Helmholtz", ["radius" => 1.0, "sep" => 1.0, "i_ratio" => 1.0]),
        PresetSpec(
            "anti", "Anti-Helmholtz Cusp", ["radius" => 1.0, "sep" => 1.0, "i_ratio" => -1.0],
        ),
    ],
)

function _make_loops(R::Float64, sep::Float64, i_ratio::Float64)
    z1 = -0.5 * sep
    z2 = 0.5 * sep
    l1 = CurrentLoopAnalytic(CurrentLoop(R, 1.0e3, SA[0.0, 0.0, z1], SA[0.0, 0.0, 1.0]))
    l2 = CurrentLoopAnalytic(
        CurrentLoop(R, 1.0e3 * i_ratio, SA[0.0, 0.0, z2], SA[0.0, 0.0, 1.0])
    )
    return l1, l2
end

@inline function _pair_psi(l1, l2, x::Float64, z::Float64)
    rho = abs(x)
    rho < 1.0e-6 && return 0.0
    a1 = vector_potential(l1, SA[rho, 0.0, z])
    a2 = vector_potential(l2, SA[rho, 0.0, z])
    return rho * (a1[2] + a2[2])
end

function build_figure(R::Float64, sep::Float64, i_ratio::Float64)::WasmMakie.Figure
    l1, l2 = _make_loops(R, sep, i_ratio)
    field = l1 + l2
    lim = max(1.8, 1.45 * R, 0.9 * sep + 0.6)

    fig = WasmMakie.Figure(; size = (860.0, 430.0), fontsize = 13)
    ax1 = WasmMakie.Axis(
        fig[1, 1];
        title = "Poloidal Flux ψ(x, z)",
        xlabel = "x [m]",
        ylabel = "z [m]",
        aspect = WasmMakie.DataAspect(),
        limits = (-lim, lim, -lim, lim),
    )

    nx = 45
    nz = 45
    xs = collect(range(-lim, lim; length = nx))
    zs = collect(range(-lim, lim; length = nz))
    psi = Matrix{Float64}(undef, nx, nz)
    pmin = Inf
    pmax = -Inf
    for j in 1:nz, i in 1:nx
        v = _pair_psi(l1, l2, xs[i], zs[j])
        if isfinite(v)
            psi[i, j] = v
            v < pmin && (pmin = v)
            v > pmax && (pmax = v)
        else
            psi[i, j] = NaN
        end
    end
    span = max(abs(pmin), abs(pmax), 1.0e-12)
    cap = 0.65 * span
    levels = Float64[
        -cap + (2.0 * cap) * Float64(k - 1) / 14.0 for k in 1:15
    ]
    plot_contours_2d!(ax1, xs, zs, psi, levels; color = :steelblue, linewidth = 1.2)

    z1 = -0.5 * sep
    z2 = 0.5 * sep
    WasmMakie.scatter!(ax1, Float64[-R, R], Float64[z1, z1]; color = :crimson, markersize = 10)
    if abs(i_ratio) > 1.0e-3 && sep > 0.0
        c2 = i_ratio >= 0.0 ? :crimson : :navy
        WasmMakie.scatter!(ax1, Float64[-R, R], Float64[z2, z2]; color = c2, markersize = 10)
    end

    if i_ratio < -0.05 && sep > 0.05
        res = locate_magnetic_null(
            field, SA[0.0, 0.0, 0.0];
            bounds = (-0.8 * R, 0.8 * R, -0.8 * R, 0.8 * R, -0.8 * sep, 0.8 * sep),
        )
        if res.status === :converged
            WasmMakie.scatter!(
                ax1, Float64[res.point[1]], Float64[res.point[3]];
                color = :orange, markersize = 12,
            )
        end
    end

    ax2 = WasmMakie.Axis(
        fig[1, 2];
        title = "On-Axis Field Bz(z)",
        xlabel = "z [m]",
        ylabel = "Bz [mT]",
    )
    zline = collect(range(-lim, lim; length = 121))
    bz = Float64[field(SA[0.0, 0.0, z])[3] * 1.0e3 for z in zline]
    WasmMakie.lines!(ax2, zline, bz; color = :crimson, linewidth = 2.0)
    WasmMakie.lines!(
        ax2, Float64[-lim, lim], Float64[0.0, 0.0]; color = (:gray, 0.6), linewidth = 1.0,
    )
    return fig
end

function render_current_loop(R::Float64, sep::Float64, i_ratio::Float64)::Nothing
    fig = build_figure(R, sep, i_ratio)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    l1, l2 = _make_loops(1.0, 1.0, -1.0)
    res = locate_magnetic_null(l1 + l2, SA[0.05, -0.02, 0.04])
    @assert res.status === :converged
    @assert abs(res.point[3]) < 1.0e-9
    fig = build_figure(1.0, 1.0, 1.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_current_loop, (Float64, Float64, Float64), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module CurrentLoopDemo
