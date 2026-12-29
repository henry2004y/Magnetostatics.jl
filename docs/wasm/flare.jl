module FlareDemo

using Magnetostatics
using StaticArrays: SA
import WasmMakie
using ..WasmDemoCommon

const CHAMBER_R = 1.15
const CHAMBER_Z = 0.6

const SPEC = DemoSpec(
    "flare",
    "FLARE Reconnection Coils & Conducting Vacuum Chamber",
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
        toggle_spec("chamber", "Vacuum Chamber", true),
        slider_spec(
            "time_ms", "Pulse Time t", 0.0, 40.0, 0.5, 0.0; unit = "ms", decimals = 1,
        ),
    ],
    PresetSpec[
        PresetSpec(
            "ideal_chamber", "Ideal Chamber",
            [
                "i_pf" => 45.0, "i_ef" => 12.0, "i_p" => 0.0, "b_guide" => 0.0,
                "chamber" => 1.0, "time_ms" => 0.0,
            ],
        ),
        PresetSpec(
            "resistive_soak", "Resistive Soak",
            [
                "i_pf" => 45.0, "i_ef" => 12.0, "i_p" => 0.0, "b_guide" => 0.0,
                "chamber" => 1.0, "time_ms" => 12.0,
            ],
        ),
        PresetSpec(
            "driven", "Driven Reconnection",
            [
                "i_pf" => 45.0, "i_ef" => 12.0, "i_p" => 18.0, "b_guide" => 0.0,
                "chamber" => 1.0, "time_ms" => 1.0,
            ],
        ),
        PresetSpec(
            "free_space", "Free-Space Coils",
            [
                "i_pf" => 45.0, "i_ef" => 12.0, "i_p" => 0.0, "b_guide" => 0.0,
                "chamber" => 0.0, "time_ms" => 0.0,
            ],
        ),
    ],
)

function _flare_active_field(
        flare::FLARECoils{Float64},
        bc::ConductingCylinder{Float64},
        chamber_on::Bool,
        time_ms::Float64,
    )::ConductingChamberField{Float64, Float64, FLARECoils{Float64}, FLARECoils{Float64}}
    fast, slow = Magnetostatics._split_flare_sources(flare)
    if !chamber_on
        mesh = cylinder_mesh(bc)
        asc = AxisymmetricSurfaceCurrent{Float64}(
            mesh, zeros(Float64, length(mesh.R)), 0.0,
        )
        return ConductingChamberField(bc, fast, slow, asc)
    end
    if time_ms <= 1.0e-6
        return solve(bc, flare; screen_ef = false)
    end
    t_end = time_ms * 1.0e-3
    times = collect(range(0.0, t_end; length = 13))
    ecf = solve_eddy_currents(
        bc, _ -> fast, times;
        unscreened_fn = _ -> slow,
        initial_currents = :flux_conserving,
        method = :crank_nicolson,
    )
    return Magnetostatics.at(ecf, t_end)
end

function build_figure(
        i_pf_ka::Float64, i_ef_ka::Float64, i_p_ka::Float64, b_guide::Float64,
        chamber_val::Float64, time_ms::Float64,
    )::WasmMakie.Figure
    flare = FLARECoils(;
        R_pf = 0.75, z_pf = 0.4, I_pf = i_pf_ka * 1.0e3,
        R_ef = 1.3, z_ef = 0.7, I_ef = i_ef_ka * 1.0e3,
        R_p = 0.75, I_p = i_p_ka * 1.0e3, B_guide = b_guide,
    )
    chamber_on = chamber_val > 0.5
    bc = ConductingCylinder(
        CHAMBER_R, CHAMBER_Z; n_axial = 20, n_radial = 10,
        resistivity = 7.2e-7, wall_thickness = 9.4e-3,
    )
    field = _flare_active_field(flare, bc, chamber_on, time_ms)

    title_str = if !chamber_on
        "Poloidal Flux ψ(R, Z) — Free Space"
    elseif time_ms <= 1.0e-6
        "Poloidal Flux ψ(R, Z) — Ideal Chamber"
    else
        "Poloidal Flux ψ(R, Z) — Resistive Soak"
    end

    fig = WasmMakie.Figure(; size = (860.0, 430.0), fontsize = 13)
    ax1 = WasmMakie.Axis(
        fig[1, 1];
        title = title_str,
        xlabel = "R [m]",
        ylabel = "Z [m]",
        aspect = WasmMakie.DataAspect(),
        limits = (0.15, 1.55, -0.85, 0.85),
    )

    nr = 41
    nz = 41
    rs = collect(range(0.15, 1.55; length = nr))
    zs = collect(range(-0.85, 0.85; length = nz))
    psi = Matrix{Float64}(undef, nr, nz)
    for j in 1:nz, i in 1:nr
        v = poloidal_flux(field, SA[rs[i], 0.0, zs[j]])
        psi[i, j] = isfinite(v) ? clamp(v, -0.25, 0.25) : NaN
    end
    p_lo = -0.02
    p_hi = 0.08
    levels = Float64[p_lo + (p_hi - p_lo) * Float64(k - 1) / 15.0 for k in 1:16]
    plot_contours_2d!(ax1, rs, zs, psi, levels; color = :steelblue, linewidth = 1.1)

    if chamber_on
        r_wall, z_wall = chamber_outline(bc)
        WasmMakie.lines!(ax1, r_wall, z_wall; color = :darkslategray, linewidth = 2.4)
    end

    WasmMakie.scatter!(
        ax1, Float64[0.75, 0.75], Float64[0.4, -0.4]; color = :crimson, markersize = 10,
    )
    WasmMakie.scatter!(
        ax1, Float64[1.3, 1.3], Float64[0.7, -0.7]; color = :navy, markersize = 10,
    )

    rmax_s = chamber_on ? CHAMBER_R - 0.04 : 1.45
    res = locate_poloidal_critical_point(
        field, (0.8, 0.02); bounds = (0.25, rmax_s, -0.5, 0.5),
    )
    if res.status === :converged
        psi_x = poloidal_flux(field, SA[res.R, 0.0, res.Z])
        if isfinite(psi_x)
            plot_contours_2d!(
                ax1, rs, zs, psi, Float64[psi_x]; color = :orange, linewidth = 2.0,
            )
        end
        mcol = res.kind === :X_point ? :orange : :green
        WasmMakie.scatter!(
            ax1, Float64[res.R], Float64[res.Z]; color = mcol, markersize = 12,
        )
    end

    ax2 = WasmMakie.Axis(
        fig[1, 2];
        title = chamber_on ? "Midplane Bz (Total vs Free), Bφ & BR" :
            "Midplane Bz(R), Bφ(R) & Axial BR(Z)",
        xlabel = "Coordinate [m]",
        ylabel = "Field [mT]",
    )
    rline = collect(range(0.2, 1.45; length = 90))
    bz_mid = Float64[field(SA[r, 0.0, 0.0])[3] * 1.0e3 for r in rline]
    bphi_mid = Float64[field(SA[r, 0.0, 0.0])[2] * 1.0e3 for r in rline]
    if chamber_on
        bz_free = Float64[flare(SA[r, 0.0, 0.0])[3] * 1.0e3 for r in rline]
        WasmMakie.lines!(
            ax2, rline, bz_free; color = (:crimson, 0.35), linewidth = 1.6,
            label = "Bz free",
        )
    end
    WasmMakie.lines!(
        ax2, rline, bz_mid; color = :crimson, linewidth = 2.0, label = "Bz(R, 0)",
    )
    WasmMakie.lines!(
        ax2, rline, bphi_mid; color = :seagreen, linewidth = 2.0, label = "Bφ(R, 0)",
    )
    zline = collect(range(-0.55, 0.55; length = 90))
    br_ax = Float64[field(SA[0.75, 0.0, z])[1] * 1.0e3 for z in zline]
    WasmMakie.lines!(
        ax2, zline, br_ax; color = :navy, linewidth = 2.0, label = "BR(0.75, Z)",
    )
    WasmMakie.lines!(
        ax2, Float64[-0.6, 1.45], Float64[0.0, 0.0]; color = (:gray, 0.6), linewidth = 1.0,
    )
    return fig
end

function render_flare(
        i_pf_ka::Float64, i_ef_ka::Float64, i_p_ka::Float64, b_guide::Float64,
        chamber_val::Float64, time_ms::Float64,
    )::Nothing
    fig = build_figure(i_pf_ka, i_ef_ka, i_p_ka, b_guide, chamber_val, time_ms)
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
    for args in (
            (45.0, 12.0, 0.0, 0.0, 0.0, 0.0),
            (45.0, 12.0, 0.0, 0.0, 1.0, 0.0),
            (45.0, 12.0, 15.0, 0.05, 1.0, 12.0),
        )
        fig = build_figure(args...)
        rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
        WasmMakie.render!(fig, rec)
        @assert length(rec.commands) > 40
    end
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_flare, ntuple(_ -> Float64, 6), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module FlareDemo
