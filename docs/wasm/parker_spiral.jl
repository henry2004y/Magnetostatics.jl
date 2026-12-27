module ParkerSpiralDemo

using LinearAlgebra: norm
using Magnetostatics
using StaticArrays: SA
import WasmMakie
using ..WasmDemoCommon

const AU_M = 1.496e11
const R0_M = 2.5 * 6.96e8
const B0_REF = 5.0e-9 * (AU_M / R0_M)^2
const OMEGA0 = 2.865e-6

const SPEC = DemoSpec(
    "parker_spiral",
    "Parker Spiral Interplanetary Magnetic Field",
    "render_parker_spiral",
    860,
    430,
    nothing,
    ControlSpec[
        slider_spec("v_sw", "Solar Wind v_sw", 200.0, 800.0, 10.0, 400.0; unit = "km/s"),
        slider_spec("omega_m", "Rotation ×Ω☉", 0.5, 2.0, 0.1, 1.0; decimals = 1),
        slider_spec("n_arms", "Spiral Arms", 4.0, 12.0, 2.0, 8.0),
    ],
    PresetSpec[
        PresetSpec(
            "nominal", "Nominal (400 km/s)",
            ["v_sw" => 400.0, "omega_m" => 1.0, "n_arms" => 8.0],
        ),
        PresetSpec(
            "fast", "Fast Wind (750 km/s)",
            ["v_sw" => 750.0, "omega_m" => 1.0, "n_arms" => 8.0],
        ),
        PresetSpec(
            "slow", "Slow Wind (250 km/s)",
            ["v_sw" => 250.0, "omega_m" => 1.0, "n_arms" => 8.0],
        ),
    ],
)

function _trace_arm_xy(spiral, phi0::Float64, r_max_au::Float64, npts::Int64)
    ds = 0.025
    r0_au = 0.12
    sp, cp = sincos(phi0)
    x = r0_au * cp
    y = r0_au * sp
    xs = Float64[x]
    ys = Float64[y]
    sizehint!(xs, Int(npts) + 1)
    sizehint!(ys, Int(npts) + 1)
    i = Int64(1)
    while i <= npts
        b = spiral(SA[x * AU_M, y * AU_M, 0.0])
        bm = hypot(b[1], b[2])
        (!isfinite(bm) || bm < 1.0e-20) && break
        k1x = b[1] / bm
        k1y = b[2] / bm
        b2 = spiral(SA[(x + 0.5 * ds * k1x) * AU_M, (y + 0.5 * ds * k1y) * AU_M, 0.0])
        bm2 = hypot(b2[1], b2[2])
        (!isfinite(bm2) || bm2 < 1.0e-20) && break
        k2x = b2[1] / bm2
        k2y = b2[2] / bm2
        b3 = spiral(SA[(x + 0.5 * ds * k2x) * AU_M, (y + 0.5 * ds * k2y) * AU_M, 0.0])
        bm3 = hypot(b3[1], b3[2])
        (!isfinite(bm3) || bm3 < 1.0e-20) && break
        k3x = b3[1] / bm3
        k3y = b3[2] / bm3
        b4 = spiral(SA[(x + ds * k3x) * AU_M, (y + ds * k3y) * AU_M, 0.0])
        bm4 = hypot(b4[1], b4[2])
        (!isfinite(bm4) || bm4 < 1.0e-20) && break
        k4x = b4[1] / bm4
        k4y = b4[2] / bm4
        x += (ds / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
        y += (ds / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
        push!(xs, x)
        push!(ys, y)
        hypot(x, y) > r_max_au && break
        i += Int64(1)
    end
    return xs, ys
end

function build_figure(
        v_sw_kms::Float64, omega_m::Float64, n_arms_val::Float64,
    )::WasmMakie.Figure
    spiral = ParkerSpiral(B0_REF, R0_M; v_sw = v_sw_kms * 1.0e3, Omega = OMEGA0 * omega_m)
    b1 = spiral(SA[AU_M, 0.0, 0.0])
    psi1 = atan(abs(b1[2]), abs(b1[1])) * (180.0 / Float64(pi))
    lim = 2.5

    fig = WasmMakie.Figure(; size = (860.0, 430.0), fontsize = 13)
    ax1 = WasmMakie.Axis(
        fig[1, 1];
        title = "Ecliptic Parker Spiral (x-y)",
        xlabel = "x [AU]",
        ylabel = "y [AU]",
        aspect = WasmMakie.DataAspect(),
        limits = (-lim, lim, -lim, lim),
    )

    n_arms = max(2, round(Int64, n_arms_val))
    k = Int64(1)
    while k <= n_arms
        phi0 = 2.0 * Float64(pi) * Float64(k - 1) / Float64(n_arms)
        xs, ys = _trace_arm_xy(spiral, phi0, lim * 1.2, Int64(900))
        col = isodd(k) ? :steelblue : :crimson
        WasmMakie.lines!(ax1, xs, ys; color = col, linewidth = 1.6)
        k += Int64(1)
    end

    # 1 AU orbit circle
    nc = 65
    ox = Vector{Float64}(undef, nc)
    oy = Vector{Float64}(undef, nc)
    for i in 1:nc
        th = 2.0 * Float64(pi) * Float64(i - 1) / Float64(nc - 1)
        s, c = sincos(th)
        ox[i] = c
        oy[i] = s
    end
    WasmMakie.lines!(ax1, ox, oy; color = (:gray, 0.65), linewidth = 1.1)
    WasmMakie.scatter!(ax1, Float64[0.0], Float64[0.0]; color = :orange, markersize = 12)
    WasmMakie.scatter!(ax1, Float64[1.0], Float64[0.0]; color = :royalblue, markersize = 8)

    psi_str = string(round(psi1; digits = 1))
    ax2 = WasmMakie.Axis(
        fig[1, 2];
        title = "Spiral Angle ψ(r)  (1 AU: " * psi_str * "°)",
        xlabel = "r [AU]",
        ylabel = "ψ [deg]",
    )
    rs = collect(range(0.1, 2.5; length = 97))
    psis = Vector{Float64}(undef, length(rs))
    for i in eachindex(rs)
        b = spiral(SA[rs[i] * AU_M, 0.0, 0.0])
        psis[i] = atan(abs(b[2]), abs(b[1])) * (180.0 / Float64(pi))
    end
    WasmMakie.lines!(ax2, rs, psis; color = :crimson, linewidth = 2.0)
    WasmMakie.scatter!(ax2, Float64[1.0], Float64[psi1]; color = :royalblue, markersize = 9)
    return fig
end

function render_parker_spiral(
        v_sw_kms::Float64, omega_m::Float64, n_arms_val::Float64,
    )::Nothing
    fig = build_figure(v_sw_kms, omega_m, n_arms_val)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    sp = ParkerSpiral(B0_REF, R0_M; v_sw = 4.0e5, Omega = OMEGA0)
    b = sp(SA[AU_M, 0.0, 0.0])
    psi = atan(abs(b[2]), abs(b[1])) * (180.0 / Float64(pi))
    @assert 40.0 < psi < 55.0
    sp_worst = ParkerSpiral(B0_REF, R0_M; v_sw = 2.0e5, Omega = 2.0 * OMEGA0)
    wx, wy = _trace_arm_xy(sp_worst, 0.0, 3.0, Int64(900))
    @assert hypot(wx[end], wy[end]) >= 3.0
    fig = build_figure(400.0, 1.0, 8.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_parker_spiral, (Float64, Float64, Float64), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module ParkerSpiralDemo
