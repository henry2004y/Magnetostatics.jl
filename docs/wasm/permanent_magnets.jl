module PermanentMagnetsDemo

using Magnetostatics
using StaticArrays: @SMatrix, SA, SMatrix, SVector
import WasmMakie
using ..WasmDemoCommon

const M0 = 1.0e6

const SPEC = DemoSpec(
    "permanent_magnets",
    "Permanent Magnets: Cuboid, Cylinder & Sphere",
    "render_permanent_magnets",
    860,
    450,
    CameraSpec(235.0, 22.0, 100.0),
    ControlSpec[
        slider_spec("shape", "Geometry (1=Cuboid, 2=Cyl, 3=Sph)", 1.0, 3.0, 1.0, 1.0),
        slider_spec(
            "width", "Width lx / 2R", 0.2, 1.8, 0.05, 0.6; unit = "m", decimals = 2,
        ),
        slider_spec(
            "height", "Height lz / L", 0.2, 1.8, 0.05, 1.0; unit = "m", decimals = 2,
        ),
        slider_spec("tilt_deg", "Tilt Angle", -60.0, 60.0, 2.0, 0.0; unit = "°"),
        toggle_spec("show_edge", "Edge-Extension Cut (Cuboid)", true),
    ],
    PresetSpec[
        PresetSpec(
            "bar", "Bar Cuboid",
            [
                "shape" => 1.0, "width" => 0.5, "height" => 1.4,
                "tilt_deg" => 0.0, "show_edge" => 1.0,
            ],
        ),
        PresetSpec(
            "cube", "Cube",
            [
                "shape" => 1.0, "width" => 0.8, "height" => 0.8,
                "tilt_deg" => 0.0, "show_edge" => 1.0,
            ],
        ),
        PresetSpec(
            "tilted", "Tilted Cuboid",
            [
                "shape" => 1.0, "width" => 0.5, "height" => 1.2,
                "tilt_deg" => 30.0, "show_edge" => 1.0,
            ],
        ),
        PresetSpec(
            "cylinder", "Cylinder",
            [
                "shape" => 2.0, "width" => 0.6, "height" => 1.0,
                "tilt_deg" => 0.0, "show_edge" => 0.0,
            ],
        ),
        PresetSpec(
            "sphere", "Sphere",
            [
                "shape" => 3.0, "width" => 0.9, "height" => 0.9,
                "tilt_deg" => 0.0, "show_edge" => 0.0,
            ],
        ),
    ],
)

@inline function _rot_y(tilt_deg::Float64)::SMatrix{3, 3, Float64, 9}
    st, ct = sincos(tilt_deg * (Float64(pi) / 180.0))
    return @SMatrix [
        ct 0.0 st
        0.0 1.0 0.0
        -st 0.0 ct
    ]
end

function _add_seg!(
        ax::WasmMakie.Axis3,
        a::SVector{3, Float64},
        b::SVector{3, Float64},
        color,
        linewidth::Float64,
    )::Nothing
    WasmMakie.lines!(
        ax,
        Float64[a[1], b[1]],
        Float64[a[2], b[2]],
        Float64[a[3], b[3]];
        color,
        linewidth,
    )
    return nothing
end

function _add_cuboid_wireframe!(
        ax::WasmMakie.Axis3,
        hx::Float64,
        hy::Float64,
        hz::Float64,
        R::SMatrix{3, 3, Float64, 9},
    )::Nothing
    c1 = R * SA[-hx, -hy, -hz]
    c2 = R * SA[hx, -hy, -hz]
    c3 = R * SA[hx, hy, -hz]
    c4 = R * SA[-hx, hy, -hz]
    c5 = R * SA[-hx, -hy, hz]
    c6 = R * SA[hx, -hy, hz]
    c7 = R * SA[hx, hy, hz]
    c8 = R * SA[-hx, hy, hz]
    _add_seg!(ax, c1, c2, :navy, 2.0)
    _add_seg!(ax, c2, c3, :navy, 2.0)
    _add_seg!(ax, c3, c4, :navy, 2.0)
    _add_seg!(ax, c4, c1, :navy, 2.0)
    _add_seg!(ax, c5, c6, :crimson, 2.0)
    _add_seg!(ax, c6, c7, :crimson, 2.0)
    _add_seg!(ax, c7, c8, :crimson, 2.0)
    _add_seg!(ax, c8, c5, :crimson, 2.0)
    _add_seg!(ax, c1, c5, :darkslategray, 1.4)
    _add_seg!(ax, c2, c6, :darkslategray, 1.4)
    _add_seg!(ax, c3, c7, :darkslategray, 1.4)
    _add_seg!(ax, c4, c8, :darkslategray, 1.4)
    return nothing
end

function _add_cylinder_wireframe!(
        ax::WasmMakie.Axis3,
        rad::Float64,
        hz::Float64,
        R::SMatrix{3, 3, Float64, 9},
    )::Nothing
    m_hat = R * SA[0.0, 0.0, 1.0]
    add_circle_3d!(ax, hz * m_hat, m_hat, rad; color = :crimson, linewidth = 2.0)
    add_circle_3d!(ax, -hz * m_hat, m_hat, rad; color = :navy, linewidth = 2.0)
    k = Int64(0)
    while k < Int64(8)
        th = 2.0 * Float64(pi) * Float64(k) / 8.0
        st, ct = sincos(th)
        a = R * SA[rad * ct, rad * st, -hz]
        b = R * SA[rad * ct, rad * st, hz]
        _add_seg!(ax, a, b, :darkslategray, 1.2)
        k += Int64(1)
    end
    return nothing
end

function _populate_panels!(
        ax1::WasmMakie.Axis,
        ax2::WasmMakie.Axis3,
        field_1d::F1,
        field_3d::F3,
        R::SMatrix{3, 3, Float64, 9},
        ishape::Int64,
        width::Float64,
        height::Float64,
        show_edge::Bool,
        lim::Float64,
    ) where {F1, F3}
    m_hat = R * SA[0.0, 0.0, 1.0]
    z_face = ishape == Int64(3) ? 0.5 * width : 0.5 * height
    s_max = max(1.6, z_face + 1.0)
    ns = 161
    ss = collect(range(-s_max, s_max; length = ns))
    b_ax = Vector{Float64}(undef, ns)
    ymin = Inf
    ymax = -Inf
    for i in 1:ns
        val = field_1d(SA[0.0, 0.0, ss[i]])[3]
        b_ax[i] = val
        if isfinite(val)
            val < ymin && (ymin = val)
            val > ymax && (ymax = val)
        end
    end
    WasmMakie.lines!(ax1, ss, b_ax; color = :crimson, linewidth = 2.0)

    if ishape == Int64(1) && show_edge
        b_edge = Vector{Float64}(undef, ns)
        hw = 0.5 * width
        for i in 1:ns
            val = field_1d(SA[hw, hw, ss[i]])[3]
            b_edge[i] = val
            if isfinite(val)
                val < ymin && (ymin = val)
                val > ymax && (ymax = val)
            end
        end
        WasmMakie.lines!(ax1, ss, b_edge; color = :steelblue, linewidth = 1.6)
    end

    if !isfinite(ymin) || !isfinite(ymax) || ymax <= ymin
        ymin, ymax = -0.2, 1.2
    end
    WasmMakie.lines!(
        ax1, Float64[-s_max, s_max], Float64[0.0, 0.0];
        color = (:gray, 0.55), linewidth = 1.0,
    )
    WasmMakie.lines!(
        ax1, Float64[-z_face, -z_face], Float64[ymin, ymax];
        color = (:gray, 0.55), linewidth = 1.0,
    )
    WasmMakie.lines!(
        ax1, Float64[z_face, z_face], Float64[ymin, ymax];
        color = (:gray, 0.55), linewidth = 1.0,
    )

    if ishape == Int64(1)
        hw = 0.5 * width
        _add_cuboid_wireframe!(ax2, hw, hw, 0.5 * height, R)
    elseif ishape == Int64(2)
        _add_cylinder_wireframe!(ax2, 0.5 * width, 0.5 * height, R)
    else
        rad = 0.5 * width
        add_sphere_wireframe!(ax2, rad; color = (:steelblue, 0.55), linewidth = 1.0)
        _add_seg!(ax2, SA[0.0, 0.0, 0.0], (1.35 * rad) * m_hat, :crimson, 2.2)
        _add_seg!(ax2, (-1.35 * rad) * m_hat, SA[0.0, 0.0, 0.0], :navy, 2.2)
    end

    stop_fn = r -> (abs(r[1]) > lim || abs(r[2]) > lim || abs(r[3]) > lim)
    r_seed = 0.35 * width
    nseed = Int64(8)
    k = Int64(1)
    while k <= nseed
        phi = 2.0 * Float64(pi) * Float64(k - 1) / Float64(nseed)
        sp, cp = sincos(phi)
        r0 = R * SA[r_seed * cp, r_seed * sp, 0.0]
        xf, yf, zf, _ = trace_fieldline_3d(field_3d, r0, 0.045, Int64(130), 1.0, stop_fn)
        xb, yb, zb, _ = trace_fieldline_3d(field_3d, r0, 0.045, Int64(130), -1.0, stop_fn)
        WasmMakie.lines!(ax2, xf, yf, zf; color = (:steelblue, 0.8), linewidth = 1.3)
        WasmMakie.lines!(ax2, xb, yb, zb; color = (:steelblue, 0.8), linewidth = 1.3)
        k += Int64(1)
    end
    return nothing
end

function build_figure(
        shape::Float64,
        width::Float64,
        height::Float64,
        tilt_deg::Float64,
        show_edge_val::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::WasmMakie.Figure
    ishape = clamp(round(Int64, shape), Int64(1), Int64(3))
    show_edge = show_edge_val > 0.5
    R = _rot_y(tilt_deg)
    m_hat = R * SA[0.0, 0.0, 1.0]
    lim = max(1.6, 0.9 * max(width, height) + 0.7)

    fig = WasmMakie.Figure(; size = (860.0, 450.0), fontsize = 13)
    if ishape == Int64(1)
        box_loc = CuboidMagnet(SA[width, width, height], SA[0.0, 0.0, M0])
        box_rot = CuboidMagnet(SA[width, width, height], SA[0.0, 0.0, M0]; rotation = R)
        b0 = box_loc(SA[0.0, 0.0, 0.0])[3]
        nz_d = 1.0 - b0 / (Magnetostatics.μ₀ * M0)
        title1 = "Axis B∥(s)  (B₀=" * string(round(b0; digits = 2)) *
            " T, Nz=" * string(round(nz_d; digits = 2)) * ")"
        ax1 = WasmMakie.Axis(
            fig[1, 1]; title = title1, xlabel = "s [m]", ylabel = "B∥ [T]",
        )
        ax2 = WasmMakie.Axis3(
            fig[1, 2];
            title = "3D Cuboid Field Lines",
            xlabel = "x [m]",
            ylabel = "y [m]",
            zlabel = "z [m]",
            aspect = :data,
            azimuth = az_deg * (Float64(pi) / 180.0),
            elevation = el_deg * (Float64(pi) / 180.0),
            zoom_mult = zoom_pct / 100.0,
            perspectiveness = 0.25,
            limits = (-lim, lim, -lim, lim, -lim, lim),
        )
        _populate_panels!(
            ax1, ax2, box_loc, box_rot, R, ishape, width, height, show_edge, lim,
        )
    elseif ishape == Int64(2)
        cyl_loc = CylinderMagnet(0.5 * width, height, M0)
        cyl_rot = CylinderMagnet(0.5 * width, height, M0; normal = m_hat)
        b0 = cyl_loc(SA[0.0, 0.0, 0.0])[3]
        nz_d = 1.0 - b0 / (Magnetostatics.μ₀ * M0)
        title1 = "Axis B∥(s)  (B₀=" * string(round(b0; digits = 2)) *
            " T, Nz=" * string(round(nz_d; digits = 2)) * ")"
        ax1 = WasmMakie.Axis(
            fig[1, 1]; title = title1, xlabel = "s [m]", ylabel = "B∥ [T]",
        )
        ax2 = WasmMakie.Axis3(
            fig[1, 2];
            title = "3D Cylinder Field Lines",
            xlabel = "x [m]",
            ylabel = "y [m]",
            zlabel = "z [m]",
            aspect = :data,
            azimuth = az_deg * (Float64(pi) / 180.0),
            elevation = el_deg * (Float64(pi) / 180.0),
            zoom_mult = zoom_pct / 100.0,
            perspectiveness = 0.25,
            limits = (-lim, lim, -lim, lim, -lim, lim),
        )
        _populate_panels!(
            ax1, ax2, cyl_loc, cyl_rot, R, ishape, width, height, false, lim,
        )
    else
        sph_loc = SphereMagnet(SA[0.0, 0.0, M0], 0.5 * width)
        sph_rot = SphereMagnet(M0 * m_hat, 0.5 * width)
        b0 = sph_loc(SA[0.0, 0.0, 0.0])[3]
        nz_d = 1.0 - b0 / (Magnetostatics.μ₀ * M0)
        title1 = "Axis B∥(s)  (B₀=" * string(round(b0; digits = 2)) *
            " T, Nz=" * string(round(nz_d; digits = 2)) * ")"
        ax1 = WasmMakie.Axis(
            fig[1, 1]; title = title1, xlabel = "s [m]", ylabel = "B∥ [T]",
        )
        ax2 = WasmMakie.Axis3(
            fig[1, 2];
            title = "3D Sphere Field Lines",
            xlabel = "x [m]",
            ylabel = "y [m]",
            zlabel = "z [m]",
            aspect = :data,
            azimuth = az_deg * (Float64(pi) / 180.0),
            elevation = el_deg * (Float64(pi) / 180.0),
            zoom_mult = zoom_pct / 100.0,
            perspectiveness = 0.25,
            limits = (-lim, lim, -lim, lim, -lim, lim),
        )
        _populate_panels!(
            ax1, ax2, sph_loc, sph_rot, R, ishape, width, height, false, lim,
        )
    end
    return fig
end

function render_permanent_magnets(
        shape::Float64,
        width::Float64,
        height::Float64,
        tilt_deg::Float64,
        show_edge::Float64,
        az_deg::Float64,
        el_deg::Float64,
        zoom_pct::Float64,
    )::Nothing
    fig = build_figure(shape, width, height, tilt_deg, show_edge, az_deg, el_deg, zoom_pct)
    WasmMakie.render!(fig, WasmMakie.WasmCtx())
    return nothing
end

function verify_native()
    cube = CuboidMagnet(SA[0.8, 0.8, 0.8], SA[0.0, 0.0, M0])
    b_cube = (2.0 / 3.0) * Magnetostatics.μ₀ * M0
    @assert isapprox(cube(SA[0.0, 0.0, 0.0])[3], b_cube; rtol = 1.0e-12)

    sph = SphereMagnet(SA[0.0, 0.0, M0], 0.45)
    @assert isapprox(sph(SA[0.0, 0.0, 0.0])[3], b_cube; rtol = 1.0e-12)

    cyl = CylinderMagnet(0.3, 1.0, M0)
    b_cyl = Magnetostatics.μ₀ * M0 * 0.5 / hypot(0.5, 0.3)
    @assert isapprox(cyl(SA[0.0, 0.0, 0.0])[3], b_cyl; rtol = 1.0e-12)

    box = CuboidMagnet(SA[0.5, 0.5, 1.4], SA[0.0, 0.0, M0])
    pt = SA[0.25, 0.25, 1.2]
    @assert isapprox(box(pt), box(pt + SA[1.0e-9, 1.0e-9, 1.0e-9]); rtol = 1.0e-7)

    for (sh, w, h, tilt) in (
            (1.0, 0.5, 1.4, 0.0),
            (1.0, 0.5, 1.2, 30.0),
            (2.0, 0.6, 1.0, 0.0),
            (3.0, 0.9, 0.9, 0.0),
        )
        fig = build_figure(sh, w, h, tilt, 1.0, 235.0, 22.0, 100.0)
        rec = WasmMakie.RecordingCtx(; canvas_w = fig.width, canvas_h = fig.height)
        WasmMakie.render!(fig, rec)
        @assert length(rec.commands) > 50
    end
    return nothing
end

function build!(out_dir::AbstractString; force::Bool = false)
    return build_demo!(
        SPEC, render_permanent_magnets, ntuple(_ -> Float64, 8), verify_native, out_dir;
        source_files = [String(@__FILE__)], force,
    )
end

end # module PermanentMagnetsDemo
