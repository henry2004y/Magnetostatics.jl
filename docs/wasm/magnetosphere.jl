module MagnetosphereDemo

using LinearAlgebra: norm
using Magnetostatics
using StaticArrays: SA
import WasmMakie
using ..WasmDemoCommon

const SPEC = DemoSpec(
    "magnetosphere",
    "Analytical Magnetosphere (Noon-Midnight Meridian)",
    "render_magnetosphere",
    860,
    460,
    nothing,
    ControlSpec[
        slider_spec("imf_bz", "IMF Bz", -10.0, 10.0, 0.5, -5.0; unit = "nT", decimals = 1),
        slider_spec("tilt_deg", "Dipole Tilt", -30.0, 30.0, 1.0, 0.0; unit = "°"),
        slider_spec(
            "mp_standoff", "MP Standoff", 7.0, 13.0, 0.5, 10.0; unit = "Re", decimals = 1,
        ),
    ],
    PresetSpec[
        PresetSpec(
            "south", "Southward IMF",
            ["imf_bz" => -5.0, "tilt_deg" => 0.0, "mp_standoff" => 10.0],
        ),
        PresetSpec(
            "north", "Northward IMF",
            ["imf_bz" => 5.0, "tilt_deg" => 0.0, "mp_standoff" => 10.0],
        ),
        PresetSpec(
            "tilted", "Tilted (+25°)",
            ["imf_bz" => -5.0, "tilt_deg" => 25.0, "mp_standoff" => 10.0],
        ),
    ],
)

function _make_mag(imf_bz_nt::Float64, tilt_deg::Float64, mp_r::Float64)
    st, ct = sincos(tilt_deg * (Float64(pi) / 180.0))
    m_vec = 31000.0e-9 * SA[st, 0.0, -ct]
    dip = Dipole(m_vec; k = 1.0)
    sh = Dipole(m_vec; k = 1.0)
    tail = HarrisSheet(15.0e-9, 2.0) + UniformField(SA[0.0, 0.0, -3.0e-9])
    imf = UniformField(SA[0.0, 0.0, imf_bz_nt * 1.0e-9])
    return AnalyticalMagnetosphere(;
        intrinsic_dipole = dip,
        shielding_dipole = sh,
        tail_field = tail,
        imf_field = imf,
        shielding_dipole_pos = SA[2.0 * mp_r, 0.0, 0.0],
        mp_standoff = mp_r,
        mp_thickness = 1.0,
        bs_standoff = mp_r + 3.0,
        bs_flaring = 0.04,
        bs_hyperboloid = 2.0,
        bs_thickness = 0.5,
        ms_compression = 3.0,
        has_shock = true,
    )
end

function build_figure(
        imf_bz_nt::Float64, tilt_deg::Float64, mp_r::Float64,
    )::WasmMakie.Figure
    mag = _make_mag(imf_bz_nt, tilt_deg, mp_r)
    xmin, xmax = -24.0, 18.0
    zmin, zmax = -15.0, 15.0

    fig = WasmMakie.Figure(; size = (860.0, 460.0), fontsize = 13)
    ax = WasmMakie.Axis(
        fig[1, 1];
        title = "Analytical Magnetosphere (x-z Plane)",
        xlabel = "x [Re]",
        ylabel = "z [Re]",
        aspect = WasmMakie.DataAspect(),
        limits = (xmin, xmax, zmin, zmax),
    )

    nlat = Int64(14)
    k = Int64(1)
    while k <= nlat
        lat = (20.0 + 62.0 * Float64(k - 1) / Float64(nlat - 1)) * (Float64(pi) / 180.0)
        sl, cl = sincos(lat)
        for sx in (1.0, -1.0), sz in (1.0, -1.0)
            x0 = 1.15 * sx * cl
            z0 = 1.15 * sz * sl
            xf, zf = trace_fieldline_2d_xz(
                mag, x0, z0, 0.2, Int64(180), 1.0, xmin, xmax, zmin, zmax,
            )
            xb, zb = trace_fieldline_2d_xz(
                mag, x0, z0, 0.2, Int64(180), -1.0, xmin, xmax, zmin, zmax,
            )
            WasmMakie.lines!(ax, xf, zf; color = (:steelblue, 0.8), linewidth = 1.1)
            WasmMakie.lines!(ax, xb, zb; color = (:steelblue, 0.8), linewidth = 1.1)
        end
        k += Int64(1)
    end

    # Solar wind IMF lines
    iz = Int64(1)
    while iz <= Int64(4)
        x0 = mp_r + 4.5 + 1.0 * Float64(iz - 1)
        xf, zf = trace_fieldline_2d_xz(
            mag, x0, 0.0, 0.25, Int64(140), 1.0, xmin, xmax, zmin, zmax,
        )
        xb, zb = trace_fieldline_2d_xz(
            mag, x0, 0.0, 0.25, Int64(140), -1.0, xmin, xmax, zmin, zmax,
        )
        WasmMakie.lines!(ax, xf, zf; color = (:darkorange, 0.75), linewidth = 1.1)
        WasmMakie.lines!(ax, xb, zb; color = (:darkorange, 0.75), linewidth = 1.1)
        iz += Int64(1)
    end

    # Magnetopause and bow shock reference curves
    nmp = 61
    zs = collect(range(zmin, zmax; length = nmp))
    xmp = Float64[mp_r - (z * z) / (2.0 * mp_r) for z in zs]
    bs_r = mp_r + 3.0
    xbs = Float64[bs_r - sqrt(0.04 * z * z + 4.0) + 2.0 for z in zs]
    WasmMakie.lines!(ax, xmp, zs; color = :crimson, linewidth = 1.8)
    WasmMakie.lines!(ax, xbs, zs; color = (:black, 0.65), linewidth = 1.4)

    # Earth circle
    ne = 49
    ex = Vector{Float64}(undef, ne)
    ez = Vector{Float64}(undef, ne)
    for i in 1:ne
        th = 2.0 * Float64(pi) * Float64(i - 1) / Float64(ne - 1)
        s, c = sincos(th)
        ex[i] = c
        ez[i] = s
    end
    WasmMakie.lines!(ax, ex, ez; color = :black, linewidth = 2.0)
    return fig
end

function render_magnetosphere(
        imf_bz_nt::Float64, tilt_deg::Float64, mp_r::Float64,
    )::Nothing
    fig = build_figure(imf_bz_nt, tilt_deg, mp_r)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    mag = _make_mag(-5.0, 0.0, 10.0)
    b = mag(SA[5.0, 0.0, 0.0])
    @assert all(isfinite, b) && norm(b) > 0.0
    fig = build_figure(-5.0, 0.0, 10.0)
    rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
    WasmMakie.render!(fig, rec)
    @assert length(rec.commands) > 40
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_magnetosphere, (Float64, Float64, Float64), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module MagnetosphereDemo
