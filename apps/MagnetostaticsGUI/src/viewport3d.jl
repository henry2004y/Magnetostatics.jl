mutable struct Camera3D
    az::Float32
    el::Float32
    zoom::Float32
    dragging::Bool
    last_mx::Float32
    last_my::Float32
end

Camera3D() = Camera3D(4.18f0, 0.38f0, 1.0f0, false, 0.0f0, 0.0f0)

function reset_camera!(cam::Camera3D)::Nothing
    cam.az = 4.18f0
    cam.el = 0.38f0
    cam.zoom = 1.0f0
    cam.dragging = false
    return nothing
end

function handle_viewport_input!(
        cam::Camera3D, ui::UIContext, r::Rect, can_interact::Bool,
    )::Nothing
    inp = ui.input
    inp.mouse_down || (cam.dragging = false)
    can_interact || return nothing
    in_rect = inp.mouse_x >= r.x && inp.mouse_x <= r.x + r.w &&
        inp.mouse_y >= r.y && inp.mouse_y <= r.y + r.h
    if in_rect && inp.mouse_clicked && inp.mouse_down
        cam.dragging = true
        cam.last_mx = inp.mouse_x
        cam.last_my = inp.mouse_y
    elseif cam.dragging && inp.mouse_down
        cam.az -= (inp.mouse_x - cam.last_mx) * 0.008f0
        cam.el = clamp(cam.el + (inp.mouse_y - cam.last_my) * 0.008f0, -1.52f0, 1.52f0)
        cam.last_mx = inp.mouse_x
        cam.last_my = inp.mouse_y
    end
    if in_rect && inp.wheel_y != 0.0f0
        cam.zoom = clamp(cam.zoom * (1.0f0 + inp.wheel_y * 0.1f0), 0.35f0, 4.0f0)
    end
    return nothing
end

@inline function _cam_basis(az::Float32, el::Float32)
    sa, ca = sincos(az)
    se, ce = sincos(el)
    right = (Float32(-sa), Float32(ca), 0.0f0)
    up = (Float32(-se * ca), Float32(-se * sa), Float32(ce))
    fwd = (Float32(ce * ca), Float32(ce * sa), Float32(se))
    return right, up, fwd
end

struct _Proj3D
    center::Vec3f
    inv_span::Float32
    right::NTuple{3, Float32}
    up::NTuple{3, Float32}
    fwd::NTuple{3, Float32}
    cx::Float32
    cy::Float32
    scale0::Float32
end

@inline function _make_proj(cam::Camera3D, bmin::Vec3, bmax::Vec3, r::Rect)::_Proj3D
    center = Vec3f(
        Float32(0.5 * (bmin.x + bmax.x)),
        Float32(0.5 * (bmin.y + bmax.y)),
        Float32(0.5 * (bmin.z + bmax.z)),
    )
    span = max(
        Float32(bmax.x - bmin.x),
        Float32(bmax.y - bmin.y),
        Float32(bmax.z - bmin.z),
        1.0f-3,
    )
    right, up, fwd = _cam_basis(cam.az, cam.el)
    return _Proj3D(
        center, 1.0f0 / (0.55f0 * span), right, up, fwd,
        r.x + 0.5f0 * r.w, r.y + 0.5f0 * r.h, 0.42f0 * min(r.w, r.h) * cam.zoom,
    )
end

@inline function _proj(p::_Proj3D, x::Float64, y::Float64, z::Float64)
    nx = (Float32(x) - p.center.x) * p.inv_span
    ny = (Float32(y) - p.center.y) * p.inv_span
    nz = (Float32(z) - p.center.z) * p.inv_span
    u = nx * p.right[1] + ny * p.right[2] + nz * p.right[3]
    v = nx * p.up[1] + ny * p.up[2] + nz * p.up[3]
    d = nx * p.fwd[1] + ny * p.fwd[2] + nz * p.fwd[3]
    persp = 1.0f0 / (1.0f0 - clamp(d * 0.22f0, -0.65f0, 0.65f0))
    sc = p.scale0 * persp
    return (p.cx + u * sc, p.cy - v * sc)
end

@inline function _seg3d!(
        list::DrawList, p::_Proj3D, a::Vec3, b::Vec3, col::ColorRGBA, lw::Float32,
    )::Nothing
    x1, y1 = _proj(p, a.x, a.y, a.z)
    x2, y2 = _proj(p, b.x, b.y, b.z)
    draw!(list, Line(Strata.Vec2(x1, y1), Strata.Vec2(x2, y2)), Stroke(col, lw))
    return nothing
end

function _draw_box3d!(
        list::DrawList, p::_Proj3D, lo::Vec3, hi::Vec3, col::ColorRGBA, lw::Float32,
    )::Nothing
    c = (
        Vec3(lo.x, lo.y, lo.z), Vec3(hi.x, lo.y, lo.z),
        Vec3(hi.x, hi.y, lo.z), Vec3(lo.x, hi.y, lo.z),
        Vec3(lo.x, lo.y, hi.z), Vec3(hi.x, lo.y, hi.z),
        Vec3(hi.x, hi.y, hi.z), Vec3(lo.x, hi.y, hi.z),
    )
    edges = (
        (1, 2), (2, 3), (3, 4), (4, 1),
        (5, 6), (6, 7), (7, 8), (8, 5),
        (1, 5), (2, 6), (3, 7), (4, 8),
    )
    for (i, j) in edges
        _seg3d!(list, p, c[i], c[j], col, lw)
    end
    return nothing
end

function _draw_circle3d!(
        list::DrawList, p::_Proj3D, ctr::Vec3, nrm::Vec3, rad::Float64,
        col::ColorRGBA, lw::Float32; nseg::Int = 36,
    )::Nothing
    nh = vnormalize(nrm)
    ref = abs(nh.z) < 0.9 ? Vec3(0.0, 0.0, 1.0) : Vec3(1.0, 0.0, 0.0)
    u = vnormalize(vcross(ref, nh))
    v = vcross(nh, u)
    prev = ctr + rad * u
    for i in 1:nseg
        th = 2.0 * Float64(pi) * Float64(i) / Float64(nseg)
        s, c = sincos(th)
        cur = ctr + rad * (c * u + s * v)
        _seg3d!(list, p, prev, cur, col, lw)
        prev = cur
    end
    return nothing
end

function _draw_chamber3d!(
        list::DrawList, p::_Proj3D, ch::ChamberSpec, light::Bool,
    )::Nothing
    ch.enabled || return nothing
    col = light ? rgba(51, 65, 85, 165) : rgba(148, 163, 184, 145)
    col_mid = light ? rgba(71, 85, 105, 100) : rgba(148, 163, 184, 85)
    zh = Vec3(0.0, 0.0, 1.0)
    rw = ch.radius
    zw = ch.half_length
    _draw_circle3d!(list, p, Vec3(0.0, 0.0, zw), zh, rw, col, 1.6f0)
    _draw_circle3d!(list, p, Vec3(0.0, 0.0, -zw), zh, rw, col, 1.6f0)
    _draw_circle3d!(list, p, Vec3(0.0, 0.0, 0.0), zh, rw, col_mid, 1.0f0)
    for k in 0:7
        th = 2.0 * Float64(pi) * Float64(k) / 8.0
        st, ct = sincos(th)
        _seg3d!(
            list, p, Vec3(rw * ct, rw * st, -zw), Vec3(rw * ct, rw * st, zw), col_mid, 1.0f0
        )
    end
    if ch.inner_radius > 0.0
        ri = ch.inner_radius
        _draw_circle3d!(list, p, Vec3(0.0, 0.0, zw), zh, ri, col, 1.3f0)
        _draw_circle3d!(list, p, Vec3(0.0, 0.0, -zw), zh, ri, col, 1.3f0)
        for k in 0:3
            th = 0.5 * Float64(pi) * Float64(k)
            st, ct = sincos(th)
            _seg3d!(
                list, p, Vec3(ri * ct, ri * st, -zw),
                Vec3(ri * ct, ri * st, zw), col_mid, 1.0f0
            )
        end
    end
    return nothing
end

function _draw_source3d!(
        list::DrawList, p::_Proj3D, s::SourceSpec, is_sel::Bool, light::Bool,
    )::Nothing
    s.enabled || return nothing
    coil_c = is_sel ? rgba(251, 146, 60) :
        (light ? rgba(185, 28, 28) : rgba(248, 113, 113))
    alt_c = light ? rgba(30, 64, 175) : rgba(96, 165, 250)
    lw = is_sel ? 2.8f0 : 2.1f0
    nh = vnormalize(s.normal)
    k = s.kind
    if k == SRC_LOOP
        _draw_circle3d!(list, p, s.center, nh, s.radius, coil_c, lw)
    elseif k == SRC_HELMHOLTZ
        off = (0.5 * s.sep_or_len) * nh
        _draw_circle3d!(list, p, s.center - off, nh, s.radius, coil_c, lw)
        _draw_circle3d!(list, p, s.center + off, nh, s.radius, coil_c, lw)
    elseif k == SRC_ANTI_HELMHOLTZ
        off = (0.5 * s.sep_or_len) * nh
        _draw_circle3d!(list, p, s.center - off, nh, s.radius, coil_c, lw)
        _draw_circle3d!(list, p, s.center + off, nh, s.radius, alt_c, lw)
    elseif k == SRC_SOLENOID
        for frac in (-0.5, -0.25, 0.0, 0.25, 0.5)
            _draw_circle3d!(
                list, p, s.center + (frac * s.sep_or_len) * nh, nh, s.radius, coil_c, lw,
            )
        end
    elseif k == SRC_DIPOLE
        _draw_circle3d!(list, p, s.center, Vec3(0.0, 0.0, 1.0), 0.35, alt_c, 1.3f0)
        _draw_circle3d!(list, p, s.center, Vec3(1.0, 0.0, 0.0), 0.35, alt_c, 1.1f0)
        _seg3d!(list, p, s.center - 0.6 * nh, s.center + 0.6 * nh, coil_c, lw)
    elseif k == SRC_TORUS_KNOT
        R = max(s.radius, 0.05)
        mr = max(s.sep_or_len, 0.01)
        pf = Float64(max(1, round(Int, s.p1)))
        qf = Float64(max(1, round(Int, s.p2)))
        ref = abs(nh.z) < 0.9 ? Vec3(0.0, 0.0, 1.0) : Vec3(1.0, 0.0, 0.0)
        u = vnormalize(vcross(ref, nh))
        v = vcross(nh, u)
        prev = s.center + (R + mr) * u
        for i in 1:96
            t = 2.0 * Float64(pi) * Float64(i) / 96.0
            sq, cq = sincos(qf * t)
            sp, cp = sincos(pf * t)
            cur = s.center + (R + mr * cq) * (cp * u + sp * v) + (mr * sq) * nh
            _seg3d!(list, p, prev, cur, coil_c, lw)
            prev = cur
        end
    elseif k == SRC_FLARE
        zh = Vec3(0.0, 0.0, 1.0)
        _draw_circle3d!(list, p, Vec3(0.0, 0.0, s.sep_or_len), zh, s.radius, coil_c, lw)
        _draw_circle3d!(list, p, Vec3(0.0, 0.0, -s.sep_or_len), zh, s.radius, coil_c, lw)
        _draw_circle3d!(list, p, Vec3(0.0, 0.0, s.p2), zh, s.p1, alt_c, lw)
        _draw_circle3d!(list, p, Vec3(0.0, 0.0, -s.p2), zh, s.p1, alt_c, lw)
    elseif k == SRC_SOLOVEV
        _draw_circle3d!(list, p, s.center, Vec3(0.0, 0.0, 1.0), s.radius, coil_c, 1.6f0)
    elseif k == SRC_SPHERE_MAGNET
        rad = max(s.radius, 0.02)
        _draw_circle3d!(list, p, s.center, Vec3(0.0, 0.0, 1.0), rad, alt_c, 1.3f0)
        _draw_circle3d!(list, p, s.center, Vec3(1.0, 0.0, 0.0), rad, alt_c, 1.1f0)
        _draw_circle3d!(list, p, s.center, Vec3(0.0, 1.0, 0.0), rad, alt_c, 1.1f0)
        _seg3d!(list, p, s.center, s.center + (1.35 * rad) * nh, coil_c, lw)
        _seg3d!(list, p, s.center - (1.35 * rad) * nh, s.center, alt_c, lw)
    elseif k == SRC_CYLINDER_MAGNET
        rad = max(s.radius, 0.02)
        hz = 0.5 * max(s.sep_or_len, 0.02)
        ref = abs(nh.z) < 0.9 ? Vec3(0.0, 0.0, 1.0) : Vec3(1.0, 0.0, 0.0)
        u = vnormalize(vcross(ref, nh))
        v = vcross(nh, u)
        side_c = light ? rgba(71, 85, 105, 210) : rgba(148, 163, 184, 210)
        _draw_circle3d!(list, p, s.center + hz * nh, nh, rad, coil_c, lw)
        _draw_circle3d!(list, p, s.center - hz * nh, nh, rad, alt_c, lw)
        for dir_v in (u, -u, v, -v)
            _seg3d!(
                list, p,
                s.center + rad * dir_v - hz * nh,
                s.center + rad * dir_v + hz * nh,
                side_c, 1.4f0,
            )
        end
    elseif k == SRC_CUBOID_MAGNET
        hx = 0.5 * max(s.radius, 0.02)
        hy = 0.5 * max(s.p1 > 0.0 ? s.p1 : s.radius, 0.02)
        hz = 0.5 * max(s.sep_or_len, 0.02)
        rmat = _magnet_frame(to_sv3(nh))
        ctr = to_sv3(s.center)
        side_c = light ? rgba(71, 85, 105, 210) : rgba(148, 163, 184, 210)
        c1 = from_sv3(ctr + rmat * SA[-hx, -hy, -hz])
        c2 = from_sv3(ctr + rmat * SA[hx, -hy, -hz])
        c3 = from_sv3(ctr + rmat * SA[hx, hy, -hz])
        c4 = from_sv3(ctr + rmat * SA[-hx, hy, -hz])
        c5 = from_sv3(ctr + rmat * SA[-hx, -hy, hz])
        c6 = from_sv3(ctr + rmat * SA[hx, -hy, hz])
        c7 = from_sv3(ctr + rmat * SA[hx, hy, hz])
        c8 = from_sv3(ctr + rmat * SA[-hx, hy, hz])
        for (a, b) in ((c1, c2), (c2, c3), (c3, c4), (c4, c1))
            _seg3d!(list, p, a, b, alt_c, lw)
        end
        for (a, b) in ((c5, c6), (c6, c7), (c7, c8), (c8, c5))
            _seg3d!(list, p, a, b, coil_c, lw)
        end
        for (a, b) in ((c1, c5), (c2, c6), (c3, c7), (c4, c8))
            _seg3d!(list, p, a, b, side_c, 1.4f0)
        end
    end
    return nothing
end

@inline function _plasma_color(t::Float64)::ColorRGBA
    tc = clamp(t, 0.0, 1.0)
    rv = round(UInt8, clamp(255.0 * (0.05 + 1.45 * tc - 0.5 * tc * tc), 0.0, 255.0))
    gv = round(UInt8, clamp(255.0 * (0.03 + 0.15 * tc + 0.8 * tc * tc), 0.0, 255.0))
    bv = round(
        UInt8, clamp(
            255.0 * (0.55 + 0.45 * sin(Float64(pi) * tc) - 0.4 * tc),
            0.0, 255.0
        )
    )
    return rgba(rv, gv, bv, UInt8(230))
end

function draw_viewport3d!(
        list::DrawList, ui::UIContext, r::Rect, cam::Camera3D,
        scene::TopologyScene, lines::Vector{FieldLineData},
        nulls::Vector{NullPointInfo}, slice_plane::Int32, slice_frac::Float32,
        show_roi::Bool, light::Bool,
    )::Nothing
    (r.w <= 8.0f0 || r.h <= 8.0f0) && return nothing
    bg = light ? rgba(244, 246, 250) : rgba(13, 18, 28)
    bdr = light ? rgba(190, 200, 214) : rgba(42, 54, 72)
    draw!(list, r, Fill(bg))
    draw!(list, r, Stroke(bdr, 1.0f0))

    p = _make_proj(cam, scene.bmin, scene.bmax, r)
    grid_col = light ? rgba(15, 23, 42, 24) : rgba(148, 163, 184, 30)
    _draw_box3d!(list, p, scene.bmin, scene.bmax, grid_col, 1.0f0)

    f = Float64(clamp(slice_frac, 0.0f0, 1.0f0))
    sc_col = rgba(56, 189, 248, 120)
    if slice_plane == SLICE_PLANE_XY
        zf = scene.bmin.z + f * (scene.bmax.z - scene.bmin.z)
        _draw_box3d!(
            list, p, Vec3(scene.bmin.x, scene.bmin.y, zf),
            Vec3(scene.bmax.x, scene.bmax.y, zf), sc_col, 1.2f0
        )
    elseif slice_plane == SLICE_PLANE_XZ || slice_plane == SLICE_PLANE_RZ
        yf = slice_plane == SLICE_PLANE_RZ ? 0.0 :
            scene.bmin.y + f * (scene.bmax.y - scene.bmin.y)
        _draw_box3d!(
            list, p, Vec3(scene.bmin.x, yf, scene.bmin.z),
            Vec3(scene.bmax.x, yf, scene.bmax.z), sc_col, 1.2f0
        )
    else
        xf = scene.bmin.x + f * (scene.bmax.x - scene.bmin.x)
        _draw_box3d!(
            list, p, Vec3(xf, scene.bmin.y, scene.bmin.z),
            Vec3(xf, scene.bmax.y, scene.bmax.z), sc_col, 1.2f0
        )
    end

    if show_roi
        _draw_box3d!(list, p, scene.roi_min, scene.roi_max, rgba(52, 211, 153, 190), 1.3f0)
    end

    _draw_chamber3d!(list, p, scene.chamber, light)

    lb_min = Inf
    lb_max = -Inf
    for fl in lines, bm in fl.bmags
        v = log10(max(bm, 1.0e-12))
        v < lb_min && (lb_min = v)
        v > lb_max && (lb_max = v)
    end
    lb_span = (isfinite(lb_max) && lb_max > lb_min) ? (lb_max - lb_min) : 1.0

    for fl in lines
        n = length(fl.xs)
        n < 2 && continue
        for i in 1:(n - 1)
            t = (log10(max(fl.bmags[i], 1.0e-12)) - lb_min) / lb_span
            x1, y1 = _proj(p, fl.xs[i], fl.ys[i], fl.zs[i])
            x2, y2 = _proj(p, fl.xs[i + 1], fl.ys[i + 1], fl.zs[i + 1])
            draw!(
                list, Line(Strata.Vec2(x1, y1), Strata.Vec2(x2, y2)),
                Stroke(_plasma_color(t), 1.45f0)
            )
        end
    end

    for (idx, s) in enumerate(scene.sources)
        _draw_source3d!(list, p, s, Int32(idx) == scene.selected_source, light)
    end

    for np in nulls
        sx, sy = _proj(p, np.point.x, np.point.y, np.point.z)
        mc = if np.kind === :X || np.kind === :X_point
            rgba(249, 115, 22)
        elseif np.kind === :O || np.kind === :O_point
            rgba(34, 197, 94)
        else
            rgba(250, 204, 21)
        end
        draw!(list, Circle(sx, sy, 5.5f0), Fill(mc))
        draw!(list, Circle(sx, sy, 5.5f0), Stroke(rgba(15, 23, 42), 1.2f0))
    end

    ox = r.x + 36.0f0
    oy = r.y + r.h - 36.0f0
    draw!(
        list, Circle(ox, oy, 26.0f0), Fill(
            light ? rgba(255, 255, 255, 190) :
                rgba(15, 23, 42, 180)
        )
    )
    draw!(list, Circle(ox, oy, 26.0f0), Stroke(bdr, 1.0f0))
    rt, up, _ = _cam_basis(cam.az, cam.el)
    draw!(
        list, Line(
            Strata.Vec2(ox, oy), Strata.Vec2(
                ox + 20.0f0 * rt[1],
                oy - 20.0f0 * up[1]
            )
        ), Stroke(rgba(239, 68, 68), 2.0f0)
    )
    draw!(
        list, Line(
            Strata.Vec2(ox, oy), Strata.Vec2(
                ox + 20.0f0 * rt[2],
                oy - 20.0f0 * up[2]
            )
        ), Stroke(rgba(34, 197, 94), 2.0f0)
    )
    draw!(
        list, Line(
            Strata.Vec2(ox, oy), Strata.Vec2(
                ox + 20.0f0 * rt[3],
                oy - 20.0f0 * up[3]
            )
        ), Stroke(rgba(59, 130, 246), 2.0f0)
    )
    txt_c = light ? rgba(30, 41, 59) : rgba(203, 213, 225)
    draw_sdf_text!(
        list, ui.atlas, r.x + 10.0f0, r.y + 8.0f0,
        "3D Viewport · Drag to orbit · Scroll to zoom", 12.0f0, txt_c
    )
    return nothing
end
