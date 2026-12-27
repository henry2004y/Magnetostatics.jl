module ReconstructionPreviewDemo

using LinearAlgebra: norm
using Magnetostatics
using StaticArrays: SVector, SA
import WasmMakie
using ..WasmDemoCommon

const N_CENTERS = 8
const CX = Float64[-0.75, -0.75, -0.25, -0.25, 0.25, 0.25, 0.75, 0.75]
const CZ = Float64[-0.35, 0.35, -0.35, 0.35, -0.35, 0.35, -0.35, 0.35]
const L_RBF = 0.65

const SPEC = DemoSpec(
    "reconstruction_preview",
    "Sparse Div-Free Reconstruction & Hidden Topology",
    "render_reconstruction_preview",
    860,
    430,
    nothing,
    ControlSpec[
        slider_spec("n_probes", "Probe Count", 4.0, 16.0, 2.0, 10.0),
        slider_spec(
            "x_min_p", "Leftmost Probe x", -0.85, 0.15, 0.05, -0.85; decimals = 2,
        ),
        slider_spec("log_reg", "log₁₀(λ)", -7.0, -1.0, 0.5, -4.0; decimals = 1),
        toggle_spec("show_truth", "Show Ground Truth", true),
    ],
    PresetSpec[
        PresetSpec(
            "full", "Full Coverage (12)",
            [
                "n_probes" => 12.0, "x_min_p" => -0.85,
                "log_reg" => -4.0, "show_truth" => 1.0,
            ],
        ),
        PresetSpec(
            "sparse", "Sparse (6)",
            ["n_probes" => 6.0, "x_min_p" => -0.85, "log_reg" => -4.0, "show_truth" => 1.0],
        ),
        PresetSpec(
            "onesided", "One-Sided Array",
            ["n_probes" => 10.0, "x_min_p" => 0.10, "log_reg" => -4.0, "show_truth" => 1.0],
        ),
    ],
)

@inline function _truth_field(r::SVector{3, Float64})
    fad = FadeevIsland(0.8, 0.7, 0.7, 0.35)
    return fad(SA[r[1] + 0.45, 0.0, r[3]])
end

@inline function _eval_basis_xz(idx::Int, x::Float64, z::Float64)
    if idx == 1
        return 1.0, 0.0
    elseif idx == 2
        return 0.0, 1.0
    end
    k = idx - 2
    dx = (x - CX[k]) / L_RBF
    dz = (z - CZ[k]) / L_RBF
    r2 = dx * dx + dz * dz
    e = exp(-0.5 * r2)
    # Div-free 2D curl of Gaussian streamfunction: Bx = -dψ/dz, Bz = dψ/dx
    return dz * e / L_RBF, -dx * e / L_RBF
end

struct _MiniRecon
    coeffs::Vector{Float64}
end

function (f::_MiniRecon)(r::SVector{3, Float64})
    x = r[1]
    z = r[3]
    bx = 0.0
    bz = 0.0
    for k in 1:(N_CENTERS + 2)
        ck = f.coeffs[k]
        bkx, bkz = _eval_basis_xz(k, x, z)
        bx += ck * bkx
        bz += ck * bkz
    end
    return SA[bx, 0.0, bz]
end

function _solve_spd(A::Matrix{Float64}, b::Vector{Float64})
    m = length(b)
    M = copy(A)
    y = copy(b)
    for k in 1:m
        piv = M[k, k]
        abs(piv) < 1.0e-18 && (piv = 1.0e-18)
        for i in (k + 1):m
            fac = M[i, k] / piv
            for j in k:m
                M[i, j] -= fac * M[k, j]
            end
            y[i] -= fac * y[k]
        end
    end
    x = zeros(Float64, m)
    for i in m:-1:1
        s = y[i]
        for j in (i + 1):m
            s -= M[i, j] * x[j]
        end
        piv = M[i, i]
        x[i] = abs(piv) > 1.0e-18 ? s / piv : 0.0
    end
    return x
end

function _fit_recon(n_probes::Int, x_min_p::Float64, log_reg::Float64)
    px = Vector{Float64}(undef, n_probes)
    pz = Vector{Float64}(undef, n_probes)
    nhalf = cld(n_probes, 2)
    xmax_p = 0.85
    for i in 1:n_probes
        row = i <= nhalf ? 0 : 1
        col = row == 0 ? i : (i - nhalf)
        ncol = row == 0 ? nhalf : max(1, n_probes - nhalf)
        frac = ncol > 1 ? Float64(col - 1) / Float64(ncol - 1) : 0.5
        px[i] = x_min_p + frac * (xmax_p - x_min_p)
        pz[i] = row == 0 ? -0.45 : 0.45
    end

    m = N_CENTERS + 2
    ATA = zeros(Float64, m, m)
    ATb = zeros(Float64, m)
    for i in 1:n_probes
        bt = _truth_field(SA[px[i], 0.0, pz[i]])
        bx_obs = bt[1]
        bz_obs = bt[3]
        for j in 1:m
            bjx, bjz = _eval_basis_xz(j, px[i], pz[i])
            ATb[j] += bjx * bx_obs + bjz * bz_obs
            for k in 1:m
                bkx, bkz = _eval_basis_xz(k, px[i], pz[i])
                ATA[j, k] += bjx * bkx + bjz * bkz
            end
        end
    end
    reg = 10.0^log_reg
    for k in 1:m
        ATA[k, k] += k <= 2 ? 1.0e-10 : reg
    end
    return _MiniRecon(_solve_spd(ATA, ATb)), px, pz
end

function build_figure(
        n_probes_val::Float64, x_min_p::Float64, log_reg::Float64, show_truth::Float64,
    )::WasmMakie.Figure
    n_probes = max(4, round(Int, n_probes_val))
    rec, px, pz = _fit_recon(n_probes, x_min_p, log_reg)

    fig = WasmMakie.Figure(; size = (860.0, 430.0), fontsize = 13)
    ax1 = WasmMakie.Axis(
        fig[1, 1];
        title = "Field Lines: Fit (Red) vs Truth (Blue)",
        xlabel = "x",
        ylabel = "z",
        aspect = WasmMakie.DataAspect(),
        limits = (-1.0, 1.0, -1.0, 1.0),
    )

    k = Int64(1)
    while k <= Int64(6)
        x0 = -0.8 + 1.6 * Float64(k - 1) / 5.0
        if show_truth > 0.5
            xf, zf = trace_fieldline_2d_xz(
                _truth_field, x0, 0.0, 0.04, Int64(80), 1.0, -1.0, 1.0, -1.0, 1.0,
            )
            xb, zb = trace_fieldline_2d_xz(
                _truth_field, x0, 0.0, 0.04, Int64(80), -1.0, -1.0, 1.0, -1.0, 1.0,
            )
            WasmMakie.lines!(ax1, xf, zf; color = (:steelblue, 0.75), linewidth = 1.4)
            WasmMakie.lines!(ax1, xb, zb; color = (:steelblue, 0.75), linewidth = 1.4)
        end
        rfx, rfz = trace_fieldline_2d_xz(
            rec, x0, 0.0, 0.04, Int64(80), 1.0, -1.0, 1.0, -1.0, 1.0,
        )
        rbx, rbz = trace_fieldline_2d_xz(
            rec, x0, 0.0, 0.04, Int64(80), -1.0, -1.0, 1.0, -1.0, 1.0,
        )
        WasmMakie.lines!(ax1, rfx, rfz; color = :crimson, linewidth = 1.5)
        WasmMakie.lines!(ax1, rbx, rbz; color = :crimson, linewidth = 1.5)
        k += Int64(1)
    end
    WasmMakie.scatter!(ax1, px, pz; color = :orange, markersize = 10)

    ax2 = WasmMakie.Axis(
        fig[1, 2];
        title = "Relative Error Along z = 0",
        xlabel = "x",
        ylabel = "|B_fit - B_true| / |B_true|",
    )
    xs = collect(range(-0.95, 0.95; length = 81))
    errs = Vector{Float64}(undef, length(xs))
    for i in eachindex(xs)
        bt = _truth_field(SA[xs[i], 0.0, 0.0])
        br = rec(SA[xs[i], 0.0, 0.0])
        errs[i] = norm(br - bt) / max(norm(bt), 1.0e-12)
    end
    WasmMakie.lines!(ax2, xs, errs; color = :crimson, linewidth = 2.0)
    WasmMakie.lines!(
        ax2, Float64[x_min_p, x_min_p], Float64[0.0, max(0.2, maximum(errs))];
        color = (:orange, 0.8), linewidth = 1.4,
    )
    return fig
end

function render_reconstruction_preview(
        n_probes_val::Float64, x_min_p::Float64, log_reg::Float64, show_truth::Float64,
    )::Nothing
    fig = build_figure(n_probes_val, x_min_p, log_reg, show_truth)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    rec_full, _, _ = _fit_recon(12, -0.85, -4.0)
    rec_one, _, _ = _fit_recon(10, 0.10, -4.0)
    p_hidden = SA[-0.75, 0.0, 0.0]
    err_full = norm(rec_full(p_hidden) - _truth_field(p_hidden))
    err_one = norm(rec_one(p_hidden) - _truth_field(p_hidden))
    @assert isfinite(err_full) && isfinite(err_one)
    @assert err_full < 0.2 * err_one
    fig = build_figure(10.0, -0.85, -4.0, 1.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_reconstruction_preview, ntuple(_ -> Float64, 4),
        verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module ReconstructionPreviewDemo
