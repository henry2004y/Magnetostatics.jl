module FlareDemo

using Magnetostatics
using StaticArrays: SA
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "flare",
    "FLARE Reconnection Coils & X-Point Topology",
    "render_flare",
    860,
    430,
    nothing,
    ControlSpec[
        slider_spec("i_pf", "PF Current I_pf", 20.0, 70.0, 1.0, 45.0; unit = "kA"),
        slider_spec("i_ef", "EF Current I_ef", 0.0, 30.0, 1.0, 12.0; unit = "kA"),
        slider_spec("i_p", "Plasma Current I_p", -10.0, 30.0, 1.0, 0.0; unit = "kA"),
        slider_spec(
            "b_guide", "Guide Field B_g", 0.0, 0.1, 0.005, 0.0; unit = "T", decimals = 3,
        ),
    ],
    PresetSpec[
        PresetSpec(
            "vacuum", "Vacuum X-Line",
            ["i_pf" => 45.0, "i_ef" => 12.0, "i_p" => 0.0, "b_guide" => 0.0],
        ),
        PresetSpec(
            "driven", "Driven Reconnection",
            ["i_pf" => 45.0, "i_ef" => 12.0, "i_p" => 18.0, "b_guide" => 0.0],
        ),
        PresetSpec(
            "ef_shift", "Strong EF Shift",
            ["i_pf" => 45.0, "i_ef" => 26.0, "i_p" => 0.0, "b_guide" => 0.0],
        ),
        PresetSpec(
            "guide", "Guide Field",
            ["i_pf" => 45.0, "i_ef" => 12.0, "i_p" => 15.0, "b_guide" => 0.05],
        ),
    ],
)

function build_figure(
        i_pf_ka::Float64, i_ef_ka::Float64, i_p_ka::Float64, b_guide::Float64,
    )::WasmMakie.Figure
    flare = FLARECoils(;
        R_pf = 0.75, z_pf = 0.40, I_pf = i_pf_ka * 1.0e3,
        R_ef = 1.30, z_ef = 0.70, I_ef = i_ef_ka * 1.0e3,
        R_p = 0.75, I_p = i_p_ka * 1.0e3, B_guide = b_guide,
    )

    fig = WasmMakie.Figure(; size = (860.0, 430.0), fontsize = 13)
    ax1 = WasmMakie.Axis(
        fig[1, 1];
        title = "Poloidal Flux ψ(R, Z)",
        xlabel = "R [m]",
        ylabel = "Z [m]",
        aspect = WasmMakie.DataAspect(),
        limits = (0.15, 1.55, -0.85, 0.85),
    )

    nr = 45
    nz = 45
    rs = collect(range(0.15, 1.55; length = nr))
    zs = collect(range(-0.85, 0.85; length = nz))
    psi = Matrix{Float64}(undef, nr, nz)
    for j in 1:nz, i in 1:nr
        v = poloidal_flux(flare, SA[rs[i], 0.0, zs[j]])
        psi[i, j] = isfinite(v) ? clamp(v, -0.25, 0.25) : NaN
    end
    p_lo = -0.02
    p_hi = 0.08
    levels = Float64[p_lo + (p_hi - p_lo) * Float64(k - 1) / 15.0 for k in 1:16]
    plot_contours_2d!(ax1, rs, zs, psi, levels; color = :steelblue, linewidth = 1.1)

    WasmMakie.scatter!(
        ax1, Float64[0.75, 0.75], Float64[0.40, -0.40]; color = :crimson, markersize = 10,
    )
    WasmMakie.scatter!(
        ax1, Float64[1.30, 1.30], Float64[0.70, -0.70]; color = :navy, markersize = 10,
    )

    res = locate_poloidal_critical_point(
        flare, (0.75, 0.02); bounds = (0.25, 1.45, -0.5, 0.5),
    )
    if res.status === :converged
        psi_x = poloidal_flux(flare, SA[res.R, 0.0, res.Z])
        if isfinite(psi_x)
            plot_contours_2d!(
                ax1, rs, zs, psi, Float64[psi_x]; color = :orange, linewidth = 2.0,
            )
        end
        mcol = res.kind === :X_point ? :orange : :green
        WasmMakie.scatter!(ax1, Float64[res.R], Float64[res.Z]; color = mcol, markersize = 12)
    end

    ax2 = WasmMakie.Axis(
        fig[1, 2];
        title = "Midplane Bz(R), Bφ(R) & Axial BR(Z)",
        xlabel = "Coordinate [m]",
        ylabel = "Field [mT]",
    )
    rline = collect(range(0.2, 1.45; length = 100))
    bz_mid = Float64[flare(SA[r, 0.0, 0.0])[3] * 1.0e3 for r in rline]
    bphi_mid = Float64[flare(SA[r, 0.0, 0.0])[2] * 1.0e3 for r in rline]
    WasmMakie.lines!(ax2, rline, bz_mid; color = :crimson, linewidth = 2.0, label = "Bz(R, 0)")
    WasmMakie.lines!(
        ax2, rline, bphi_mid; color = :seagreen, linewidth = 2.0, label = "Bφ(R, 0)",
    )
    zline = collect(range(-0.6, 0.6; length = 100))
    br_ax = Float64[flare(SA[0.75, 0.0, z])[1] * 1.0e3 for z in zline]
    WasmMakie.lines!(ax2, zline, br_ax; color = :navy, linewidth = 2.0, label = "BR(0.75, Z)")
    WasmMakie.lines!(
        ax2, Float64[-0.6, 1.45], Float64[0.0, 0.0]; color = (:gray, 0.6), linewidth = 1.0,
    )
    return fig
end

function render_flare(
        i_pf_ka::Float64, i_ef_ka::Float64, i_p_ka::Float64, b_guide::Float64,
    )::Nothing
    fig = build_figure(i_pf_ka, i_ef_ka, i_p_ka, b_guide)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    flare = FLARECoils(; I_pf = 45.0e3, I_ef = 12.0e3, I_p = 15.0e3)
    res = locate_poloidal_critical_point(
        flare, (0.85, 0.05); bounds = (0.3, 1.5, -0.5, 0.5),
    )
    @assert res.status === :converged && res.kind === :X_point
    flare_g = FLARECoils(; B_guide = 0.05)
    @assert flare_g(SA[0.75, 0.0, 0.0])[2] > 0.04
    fig = build_figure(45.0, 12.0, 0.0, 0.0)
    fig_g = build_figure(45.0, 12.0, 15.0, 0.05)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    rec_g = WasmMakie.RecordingCtx(; canvas_w = fig_g.width, canvas_h = fig_g.height)
    WasmMakie.render!(fig_g, rec_g)
    @assert length(rec.commands) > 40
    @assert length(rec_g.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_flare, ntuple(_ -> Float64, 4), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module FlareDemo
