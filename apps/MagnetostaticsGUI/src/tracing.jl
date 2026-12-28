const SLICE_PLANE_XY = Int32(1)
const SLICE_PLANE_XZ = Int32(2)
const SLICE_PLANE_YZ = Int32(3)
const SLICE_PLANE_RZ = Int32(4)

const SLICE_PLANE_NAMES = String["X-Y", "X-Z", "Y-Z", "R-Z"]

const SLICE_QTY_BMAG = Int32(1)
const SLICE_QTY_LOGB = Int32(2)
const SLICE_QTY_BX = Int32(3)
const SLICE_QTY_BY = Int32(4)
const SLICE_QTY_BZ = Int32(5)
const SLICE_QTY_GRADB = Int32(6)
const SLICE_QTY_PSI = Int32(7)

const SLICE_QTY_NAMES = String[
    "|B|", "log₁₀|B|", "Bx/BR", "By/Bφ", "Bz/BZ", "|∇B|", "ψ (Flux)",
]

struct FieldLineData
    xs::Vector{Float64}
    ys::Vector{Float64}
    zs::Vector{Float64}
    bmags::Vector{Float64}
end

struct NullPointInfo
    point::Vec3
    kind::Symbol
    residual::Float64
    is_poloidal::Bool
end

mutable struct SliceData
    nx::Int
    ny::Int
    xmin::Float64
    xmax::Float64
    ymin::Float64
    ymax::Float64
    values::Matrix{Float64}
    psi_vals::Matrix{Float64}
    contour_u1::Vector{Float64}
    contour_v1::Vector{Float64}
    contour_u2::Vector{Float64}
    contour_v2::Vector{Float64}
    min_val::Float64
    max_val::Float64
end

function SliceData(nx::Int = 56, ny::Int = 56)
    return SliceData(
        nx, ny, -1.0, 1.0, -1.0, 1.0,
        zeros(Float64, ny, nx), zeros(Float64, ny, nx),
        Float64[], Float64[], Float64[], Float64[],
        0.0, 1.0,
    )
end

mutable struct LineCutData
    coords::Vector{Float64}
    bmag_mt::Vector{Float64}
    bz_mt::Vector{Float64}
    xlabel::String
end

LineCutData() = LineCutData(Float64[], Float64[], Float64[], "z [m]")

mutable struct TopologyMetrics
    b_center_t::Float64
    b_min_t::Float64
    b_max_t::Float64
    mirror_ratio::Float64
    loss_cone_deg::Float64
    uniformity_pct::Float64
    summary_str::String
end

function TopologyMetrics()
    return TopologyMetrics(0.0, 0.0, 0.0, 1.0, 90.0, 0.0, "")
end

@inline function _in_domain(scene::TopologyScene, r::Vec3)::Bool
    return scene.bmin.x <= r.x <= scene.bmax.x &&
        scene.bmin.y <= r.y <= scene.bmax.y &&
        scene.bmin.z <= r.z <= scene.bmax.z
end

@inline function _unit_b_dir(scene::TopologyScene, r::Vec3, dir::Float64)
    b = eval_b(scene, r)
    bm = vnorm(b)
    if !isfinite(bm) || bm < 1.0e-18
        return Vec3(0.0, 0.0, 0.0), 0.0, false
    end
    return b * (dir / bm), bm, true
end

function _trace_half_line(
        scene::TopologyScene, r0::Vec3, ds::Float64, nsteps::Int, dir::Float64,
    )::FieldLineData
    xs = Float64[]
    ys = Float64[]
    zs = Float64[]
    bs = Float64[]
    sizehint!(xs, nsteps + 1)
    sizehint!(ys, nsteps + 1)
    sizehint!(zs, nsteps + 1)
    sizehint!(bs, nsteps + 1)
    r = r0
    _, bm0, ok0 = _unit_b_dir(scene, r, dir)
    ok0 || return FieldLineData(xs, ys, zs, bs)
    push!(xs, r.x)
    push!(ys, r.y)
    push!(zs, r.z)
    push!(bs, bm0)
    for _ in 1:nsteps
        k1, _, ok1 = _unit_b_dir(scene, r, dir)
        ok1 || break
        k2, _, ok2 = _unit_b_dir(scene, r + (0.5 * ds) * k1, dir)
        ok2 || break
        k3, _, ok3 = _unit_b_dir(scene, r + (0.5 * ds) * k2, dir)
        ok3 || break
        k4, _, ok4 = _unit_b_dir(scene, r + ds * k3, dir)
        ok4 || break
        rn = r + (ds / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        (isfinite(rn.x) && isfinite(rn.y) && isfinite(rn.z)) || break
        _, bmn, okn = _unit_b_dir(scene, rn, dir)
        okn || break
        push!(xs, rn.x)
        push!(ys, rn.y)
        push!(zs, rn.z)
        push!(bs, bmn)
        r = rn
        _in_domain(scene, r) || break
    end
    return FieldLineData(xs, ys, zs, bs)
end

function trace_scene_fieldlines!(
        out::Vector{FieldLineData},
        scene::TopologyScene;
        n_seeds::Int = 8,
        nsteps::Int = 140,
    )::Nothing
    empty!(out)
    span = max(
        scene.bmax.x - scene.bmin.x,
        scene.bmax.y - scene.bmin.y,
        scene.bmax.z - scene.bmin.z,
        0.5,
    )
    ds = 0.028 * span
    cx = 0.5 * (scene.roi_min.x + scene.roi_max.x)
    cy = 0.5 * (scene.roi_min.y + scene.roi_max.y)
    cz = 0.5 * (scene.roi_min.z + scene.roi_max.z)
    rx = max(0.35 * (scene.roi_max.x - scene.roi_min.x), 0.12 * span)
    ry = max(0.35 * (scene.roi_max.y - scene.roi_min.y), 0.12 * span)

    for k in 1:n_seeds
        th = 2.0 * Float64(pi) * Float64(k - 1) / Float64(n_seeds)
        s, c = sincos(th)
        seed = Vec3(cx + rx * c, cy + ry * s, cz)
        push!(out, _trace_half_line(scene, seed, ds, nsteps, 1.0))
        push!(out, _trace_half_line(scene, seed, ds, nsteps, -1.0))
    end
    if !isempty(scene.sources) && scene.sources[1].kind == SRC_FLARE
        for r_s in (0.45, 0.65, 0.85, 1.05)
            seed = Vec3(r_s, 0.0, 0.04)
            push!(out, _trace_half_line(scene, seed, ds, nsteps, 1.0))
            push!(out, _trace_half_line(scene, seed, ds, nsteps, -1.0))
        end
    end
    return nothing
end

@inline function _edge_t(v0::Float64, v1::Float64, lvl::Float64)::Float64
    dv = v1 - v0
    return abs(dv) > 1.0e-30 ? clamp((lvl - v0) / dv, 0.0, 1.0) : 0.5
end

@inline function _push_contour_seg!(
        cu::Vector{Float64}, cv::Vector{Float64},
        u1::Float64, v1::Float64, u2::Float64, v2::Float64,
    )::Nothing
    push!(cu, u1)
    push!(cv, v1)
    push!(cu, u2)
    push!(cv, v2)
    return nothing
end

function _extract_contours!(
        cu::Vector{Float64}, cv::Vector{Float64},
        xs::Vector{Float64}, ys::Vector{Float64},
        grid::Matrix{Float64}, levels::Vector{Float64},
    )::Nothing
    empty!(cu)
    empty!(cv)
    ny, nx = size(grid)
    for lvl in levels
        for j in 1:(ny - 1)
            y0 = ys[j]
            y1 = ys[j + 1]
            for i in 1:(nx - 1)
                x0 = xs[i]
                x1 = xs[i + 1]
                v00 = grid[j, i]
                v10 = grid[j, i + 1]
                v11 = grid[j + 1, i + 1]
                v01 = grid[j + 1, i]
                (isfinite(v00) && isfinite(v10) && isfinite(v11) && isfinite(v01)) ||
                    continue
                code = (v00 >= lvl ? 1 : 0) | (v10 >= lvl ? 2 : 0) |
                    (v11 >= lvl ? 4 : 0) | (v01 >= lvl ? 8 : 0)
                (code == 0 || code == 15) && continue
                t0 = _edge_t(v00, v10, lvl)
                t1 = _edge_t(v10, v11, lvl)
                t2 = _edge_t(v01, v11, lvl)
                t3 = _edge_t(v00, v01, lvl)
                ex0, ey0 = x0 + t0 * (x1 - x0), y0
                ex1, ey1 = x1, y0 + t1 * (y1 - y0)
                ex2, ey2 = x0 + t2 * (x1 - x0), y1
                ex3, ey3 = x0, y0 + t3 * (y1 - y0)
                if code == 1 || code == 14
                    _push_contour_seg!(cu, cv, ex3, ey3, ex0, ey0)
                elseif code == 2 || code == 13
                    _push_contour_seg!(cu, cv, ex0, ey0, ex1, ey1)
                elseif code == 3 || code == 12
                    _push_contour_seg!(cu, cv, ex3, ey3, ex1, ey1)
                elseif code == 4 || code == 11
                    _push_contour_seg!(cu, cv, ex1, ey1, ex2, ey2)
                elseif code == 5 || code == 10
                    denom = (v00 + v11) - (v10 + v01)
                    v_saddle = abs(denom) > 1.0e-18 ?
                        (v00 * v11 - v10 * v01) / denom :
                        0.25 * (v00 + v10 + v11 + v01)
                    if abs(v_saddle - lvl) <= 1.0e-15 * max(1.0, abs(lvl))
                        _push_contour_seg!(cu, cv, ex0, ey0, ex2, ey2)
                        _push_contour_seg!(cu, cv, ex3, ey3, ex1, ey1)
                    elseif (code == 5 && v_saddle > lvl) ||
                            (code == 10 && v_saddle < lvl)
                        _push_contour_seg!(cu, cv, ex0, ey0, ex1, ey1)
                        _push_contour_seg!(cu, cv, ex3, ey3, ex2, ey2)
                    else
                        _push_contour_seg!(cu, cv, ex3, ey3, ex0, ey0)
                        _push_contour_seg!(cu, cv, ex1, ey1, ex2, ey2)
                    end
                elseif code == 6 || code == 9
                    _push_contour_seg!(cu, cv, ex0, ey0, ex2, ey2)
                elseif code == 7 || code == 8
                    _push_contour_seg!(cu, cv, ex3, ey3, ex2, ey2)
                end
            end
        end
    end
    return nothing
end

function sample_slice!(
        slice::SliceData,
        scene::TopologyScene;
        plane::Int32 = SLICE_PLANE_XZ,
        qty::Int32 = SLICE_QTY_LOGB,
        frac::Float32 = 0.5f0,
    )::Nothing
    nx = slice.nx
    ny = slice.ny
    f = Float64(clamp(frac, 0.0f0, 1.0f0))
    if plane == SLICE_PLANE_XY
        u_lo, u_hi = scene.bmin.x, scene.bmax.x
        v_lo, v_hi = scene.bmin.y, scene.bmax.y
        fixed = scene.bmin.z + f * (scene.bmax.z - scene.bmin.z)
    elseif plane == SLICE_PLANE_XZ
        u_lo, u_hi = scene.bmin.x, scene.bmax.x
        v_lo, v_hi = scene.bmin.z, scene.bmax.z
        fixed = scene.bmin.y + f * (scene.bmax.y - scene.bmin.y)
    elseif plane == SLICE_PLANE_YZ
        u_lo, u_hi = scene.bmin.y, scene.bmax.y
        v_lo, v_hi = scene.bmin.z, scene.bmax.z
        fixed = scene.bmin.x + f * (scene.bmax.x - scene.bmin.x)
    else
        r_max = max(abs(scene.bmin.x), abs(scene.bmax.x), 0.5)
        u_lo, u_hi = 0.05, r_max
        v_lo, v_hi = scene.bmin.z, scene.bmax.z
        fixed = 0.0
    end
    slice.xmin = u_lo
    slice.xmax = u_hi
    slice.ymin = v_lo
    slice.ymax = v_hi

    us = collect(range(u_lo, u_hi; length = nx))
    vs = collect(range(v_lo, v_hi; length = ny))
    h_grad = 1.0e-4 * max(u_hi - u_lo, v_hi - v_lo)
    vmin = Inf
    vmax = -Inf
    pmin = Inf
    pmax = -Inf

    for j in 1:ny
        v = vs[j]
        row_idx = ny - j + 1
        for i in 1:nx
            u = us[i]
            pos = if plane == SLICE_PLANE_XY
                Vec3(u, v, fixed)
            elseif plane == SLICE_PLANE_XZ
                Vec3(u, fixed, v)
            elseif plane == SLICE_PLANE_YZ
                Vec3(fixed, u, v)
            else
                Vec3(u, 0.0, v)
            end
            b = eval_b(scene, pos)
            bm = vnorm(b)
            psi_val = (plane == SLICE_PLANE_RZ || plane == SLICE_PLANE_XZ) ?
                eval_psi(scene, pos.x, pos.y, pos.z) : 0.0
            slice.psi_vals[j, i] = psi_val
            if isfinite(psi_val)
                psi_val < pmin && (pmin = psi_val)
                psi_val > pmax && (pmax = psi_val)
            end
            val = if qty == SLICE_QTY_BMAG
                bm
            elseif qty == SLICE_QTY_LOGB
                log10(max(bm, 1.0e-12))
            elseif qty == SLICE_QTY_BX
                b.x
            elseif qty == SLICE_QTY_BY
                b.y
            elseif qty == SLICE_QTY_BZ
                b.z
            elseif qty == SLICE_QTY_GRADB
                gx = (
                    vnorm(eval_b(scene, pos + Vec3(h_grad, 0.0, 0.0))) -
                        vnorm(eval_b(scene, pos - Vec3(h_grad, 0.0, 0.0)))
                ) / (2.0 * h_grad)
                gy = (
                    vnorm(eval_b(scene, pos + Vec3(0.0, h_grad, 0.0))) -
                        vnorm(eval_b(scene, pos - Vec3(0.0, h_grad, 0.0)))
                ) / (2.0 * h_grad)
                gz = (
                    vnorm(eval_b(scene, pos + Vec3(0.0, 0.0, h_grad))) -
                        vnorm(eval_b(scene, pos - Vec3(0.0, 0.0, h_grad)))
                ) / (2.0 * h_grad)
                sqrt(gx * gx + gy * gy + gz * gz)
            else
                psi_val
            end
            if !isfinite(val)
                val = 0.0
            end
            slice.values[row_idx, i] = val
            val < vmin && (vmin = val)
            val > vmax && (vmax = val)
        end
    end
    slice.min_val = isfinite(vmin) ? vmin : 0.0
    slice.max_val = (isfinite(vmax) && vmax > vmin) ? vmax : slice.min_val + 1.0

    if (plane == SLICE_PLANE_RZ || plane == SLICE_PLANE_XZ) && pmax > pmin + 1.0e-18
        span = pmax - pmin
        lo_c = pmin + 0.1 * span
        hi_c = pmax - 0.1 * span
        levels = Float64[lo_c + (hi_c - lo_c) * Float64(k - 1) / 9.0 for k in 1:10]
        _extract_contours!(
            slice.contour_u1, slice.contour_v1, us, vs, slice.psi_vals, levels,
        )
    else
        empty!(slice.contour_u1)
        empty!(slice.contour_v1)
    end
    return nothing
end

@inline function _jacobi_pair_g(
        wp::SVector{3, Float64}, wq::SVector{3, Float64},
        vp::SVector{3, Float64}, vq::SVector{3, Float64},
    )
    a = dot(wp, wp)
    b = dot(wq, wq)
    g = dot(wp, wq)
    (a == 0.0 || b == 0.0 || abs(g) <= 1.0e-15 * sqrt(a * b)) &&
        return wp, wq, vp, vq, true
    tau = (b - a) / (2.0 * g)
    t = copysign(inv(abs(tau) + hypot(1.0, tau)), tau)
    c = inv(hypot(1.0, t))
    s = t * c
    return c * wp - s * wq, s * wp + c * wq, c * vp - s * vq, s * vp + c * vq, false
end

function _svd_3x3_gui(A::SMatrix{3, 3, Float64, 9})
    w1 = SA[A[1, 1], A[2, 1], A[3, 1]]
    w2 = SA[A[1, 2], A[2, 2], A[3, 2]]
    w3 = SA[A[1, 3], A[2, 3], A[3, 3]]
    v1 = SA[1.0, 0.0, 0.0]
    v2 = SA[0.0, 1.0, 0.0]
    v3 = SA[0.0, 0.0, 1.0]
    for _ in 1:15
        w1, w2, v1, v2, c12 = _jacobi_pair_g(w1, w2, v1, v2)
        w1, w3, v1, v3, c13 = _jacobi_pair_g(w1, w3, v1, v3)
        w2, w3, v2, v3, c23 = _jacobi_pair_g(w2, w3, v2, v3)
        c12 && c13 && c23 && break
    end
    return w1, w2, w3, v1, v2, v3
end

function _field_jac_3d(scene::TopologyScene, r::Vec3, h::Float64)::SMatrix{3, 3, Float64, 9}
    inv2h = inv(2.0 * h)
    c1 = to_sv3(
        eval_b(scene, r + Vec3(h, 0.0, 0.0)) -
            eval_b(scene, r - Vec3(h, 0.0, 0.0))
    ) * inv2h
    c2 = to_sv3(
        eval_b(scene, r + Vec3(0.0, h, 0.0)) -
            eval_b(scene, r - Vec3(0.0, h, 0.0))
    ) * inv2h
    c3 = to_sv3(
        eval_b(scene, r + Vec3(0.0, 0.0, h)) -
            eval_b(scene, r - Vec3(0.0, 0.0, h))
    ) * inv2h
    return hcat(c1, c2, c3)
end

function _classify_3d_gui(J::SMatrix{3, 3, Float64, 9})::Symbol
    scale = maximum(abs, J)
    scale <= 1.0e-18 && return :degenerate
    w1, w2, w3, _, _, _ = _svd_3x3_gui(J / scale)
    s1 = norm(w1)
    s2 = norm(w2)
    s3 = norm(w3)
    s1 < s2 && ((s1, s2) = (s2, s1))
    s2 < s3 && ((s2, s3) = (s3, s2))
    s1 < s2 && ((s1, s2) = (s2, s1))
    s1 <= 1.0e-14 && return :degenerate
    if s3 <= 1.0e-6 * s1
        s2 <= 1.0e-6 * s1 && return :degenerate
        disc = J[1, 1] * J[1, 1] + J[2, 2] * J[2, 2] + J[3, 3] * J[3, 3] +
            2.0 * (J[1, 2] * J[2, 1] + J[1, 3] * J[3, 1] + J[2, 3] * J[3, 2])
        return disc > 0.0 ? :X : :O
    end
    return det(J) > 0.0 ? :A : :B
end

function _locate_3d_null(scene::TopologyScene, start::Vec3, h::Float64)
    x = start
    f = to_sv3(eval_b(scene, x))
    all(isfinite, f) || return x, NaN, :degenerate
    res = norm(f)
    for _ in 1:24
        J = _field_jac_3d(scene, x, h)
        all(isfinite, J) || return x, res, :degenerate
        scale = maximum(abs, J)
        scale <= 1.0e-16 && break
        w1, w2, w3, v1, v2, v3 = _svd_3x3_gui(J / scale)
        g = f / scale
        step = zero(SVector{3, Float64})
        c2 = 1.0e-14
        d1 = dot(w1, w1)
        d1 > c2 && (step -= (dot(w1, g) / d1) * v1)
        d2 = dot(w2, w2)
        d2 > c2 && (step -= (dot(w2, g) / d2) * v2)
        d3 = dot(w3, w3)
        d3 > c2 && (step -= (dot(w3, g) / d3) * v3)
        res <= 1.0e-9 && norm(step) <= 1.0e-8 && break
        alpha = 1.0
        accepted = false
        for _ in 1:12
            cand = Vec3(x.x + alpha * step[1], x.y + alpha * step[2], x.z + alpha * step[3])
            if _in_domain(scene, cand)
                fc = to_sv3(eval_b(scene, cand))
                if all(isfinite, fc)
                    rc = norm(fc)
                    if isfinite(rc) && rc < res
                        x, f, res = cand, fc, rc
                        accepted = true
                        break
                    end
                end
            end
            alpha *= 0.5
        end
        accepted || break
    end
    J_end = _field_jac_3d(scene, x, h)
    all(isfinite, J_end) || return x, res, :degenerate
    kind = res <= 1.0e-7 ? _classify_3d_gui(J_end) : :unconverged
    return x, res, kind
end

function _locate_poloidal_crit(scene::TopologyScene, R0::Float64, Z0::Float64, h::Float64)
    R, Z = R0, Z0
    rmin = 0.05
    rmax = max(abs(scene.bmin.x), abs(scene.bmax.x), 0.5)
    zmin, zmax = scene.bmin.z, scene.bmax.z
    b0 = eval_b(scene, Vec3(R, 0.0, Z))
    f1, f2 = b0.x, b0.z
    (isfinite(f1) && isfinite(f2)) || return R, Z, NaN, :degenerate
    res = hypot(f1, f2)
    inv2h = inv(2.0 * h)
    for _ in 1:24
        bRp = eval_b(scene, Vec3(R + h, 0.0, Z))
        bRm = eval_b(scene, Vec3(R - h, 0.0, Z))
        bZp = eval_b(scene, Vec3(R, 0.0, Z + h))
        bZm = eval_b(scene, Vec3(R, 0.0, Z - h))
        (
            isfinite(bRp.x) && isfinite(bRp.z) && isfinite(bRm.x) && isfinite(bRm.z) &&
                isfinite(bZp.x) && isfinite(bZp.z) && isfinite(bZm.x) && isfinite(bZm.z)
        ) ||
            return R, Z, res, :degenerate
        j11 = (bRp.x - bRm.x) * inv2h
        j21 = (bRp.z - bRm.z) * inv2h
        j12 = (bZp.x - bZm.x) * inv2h
        j22 = (bZp.z - bZm.z) * inv2h
        dt = j11 * j22 - j12 * j21
        abs(dt) <= 1.0e-18 && return R, Z, res, :degenerate
        sR = -(j22 * f1 - j12 * f2) / dt
        sZ = -(-j21 * f1 + j11 * f2) / dt
        (res <= 1.0e-9 && hypot(sR, sZ) <= 1.0e-8) && break
        alpha = 1.0
        accepted = false
        for _ in 1:12
            Rc = R + alpha * sR
            Zc = Z + alpha * sZ
            if rmin <= Rc <= rmax && zmin <= Zc <= zmax
                bc = eval_b(scene, Vec3(Rc, 0.0, Zc))
                rc = (isfinite(bc.x) && isfinite(bc.z)) ? hypot(bc.x, bc.z) : NaN
                if isfinite(rc) && rc < res
                    R, Z, f1, f2, res = Rc, Zc, bc.x, bc.z, rc
                    accepted = true
                    break
                end
            end
            alpha *= 0.5
        end
        accepted || break
    end
    bRp = eval_b(scene, Vec3(R + h, 0.0, Z))
    bRm = eval_b(scene, Vec3(R - h, 0.0, Z))
    bZp = eval_b(scene, Vec3(R, 0.0, Z + h))
    bZm = eval_b(scene, Vec3(R, 0.0, Z - h))
    (
        isfinite(bRp.x) && isfinite(bRp.z) && isfinite(bRm.x) && isfinite(bRm.z) &&
            isfinite(bZp.x) && isfinite(bZp.z) && isfinite(bZm.x) && isfinite(bZm.z)
    ) ||
        return R, Z, res, :degenerate
    j11 = (bRp.x - bRm.x) * inv2h
    j21 = (bRp.z - bRm.z) * inv2h
    j12 = (bZp.x - bZm.x) * inv2h
    j22 = (bZp.z - bZm.z) * inv2h
    dt = j11 * j22 - j12 * j21
    kind = res <= 1.0e-7 ? (dt < 0.0 ? :X_point : :O_point) : :unconverged
    return R, Z, res, kind
end

function _is_dup_null(nulls::Vector{NullPointInfo}, p::Vec3, is_pol::Bool, tol::Float64)
    @inbounds for n in nulls
        if n.is_poloidal == is_pol && vnorm(n.point - p) < tol
            return true
        end
    end
    return false
end

function detect_nulls!(nulls::Vector{NullPointInfo}, scene::TopologyScene)::Nothing
    empty!(nulls)
    h = 1.0e-5
    seeds3d = Vec3[
        Vec3(0.02, 0.01, 0.02),
        Vec3(-0.05, 0.02, 0.03),
        Vec3(0.05, -0.02, 0.03),
        Vec3(0.0, 0.0, 0.15),
    ]
    for s0 in seeds3d
        _in_domain(scene, s0) || continue
        pt, res, kind = _locate_3d_null(scene, s0, h)
        if kind !== :unconverged && kind !== :degenerate &&
                !_is_dup_null(nulls, pt, false, 0.05)
            push!(nulls, NullPointInfo(pt, kind, res, false))
        end
    end
    has_axi = false
    for s in scene.sources
        if s.enabled && (s.kind == SRC_FLARE || s.kind == SRC_SOLOVEV)
            has_axi = true
            break
        end
    end
    if has_axi
        rmax = max(abs(scene.bmin.x), abs(scene.bmax.x), 0.5)
        for frac in (0.35, 0.5, 0.65, 0.8)
            R0 = 0.15 + frac * (rmax - 0.3)
            R, Z, res, kind = _locate_poloidal_crit(scene, R0, 0.03, h)
            pt = Vec3(R, 0.0, Z)
            if (kind === :X_point || kind === :O_point) &&
                    !_is_dup_null(nulls, pt, true, 0.05)
                push!(nulls, NullPointInfo(pt, kind, res, true))
            end
        end
    end
    return nothing
end

function compute_cut_and_metrics!(
        cut::LineCutData, metrics::TopologyMetrics, scene::TopologyScene,
    )::Nothing
    n = 101
    resize!(cut.coords, n)
    resize!(cut.bmag_mt, n)
    resize!(cut.bz_mt, n)
    has_axi = any(
        s -> s.enabled && (s.kind == SRC_FLARE || s.kind == SRC_SOLOVEV),
        scene.sources
    )
    b_min = Inf
    b_max = 0.0
    if has_axi
        r_lo = 0.2
        r_hi = max(abs(scene.bmin.x), abs(scene.bmax.x), 0.5) - 0.05
        cut.xlabel = "R [m]"
        for i in 1:n
            R = r_lo + (r_hi - r_lo) * Float64(i - 1) / Float64(n - 1)
            b = eval_b(scene, Vec3(R, 0.0, 0.0))
            bm = vnorm(b)
            cut.coords[i] = R
            if isfinite(bm)
                cut.bmag_mt[i] = bm * 1.0e3
                cut.bz_mt[i] = b.z * 1.0e3
                bm < b_min && (b_min = bm)
                bm > b_max && (b_max = bm)
            else
                cut.bmag_mt[i] = 0.0
                cut.bz_mt[i] = 0.0
            end
        end
    else
        z_lo, z_hi = scene.bmin.z, scene.bmax.z
        cut.xlabel = "z [m]"
        for i in 1:n
            z = z_lo + (z_hi - z_lo) * Float64(i - 1) / Float64(n - 1)
            b = eval_b(scene, Vec3(0.0, 0.0, z))
            bm = vnorm(b)
            cut.coords[i] = z
            if isfinite(bm)
                cut.bmag_mt[i] = bm * 1.0e3
                cut.bz_mt[i] = b.z * 1.0e3
                bm < b_min && (b_min = bm)
                bm > b_max && (b_max = bm)
            else
                cut.bmag_mt[i] = 0.0
                cut.bz_mt[i] = 0.0
            end
        end
    end

    ctr = Vec3(
        0.5 * (scene.roi_min.x + scene.roi_max.x),
        0.5 * (scene.roi_min.y + scene.roi_max.y),
        0.5 * (scene.roi_min.z + scene.roi_max.z),
    )
    b0 = vnorm(eval_b(scene, ctr))
    rmin_roi = Inf
    rmax_roi = 0.0
    for iz in 0:3, iy in 0:3, ix in 0:3
        px = scene.roi_min.x + (Float64(ix) / 3.0) * (scene.roi_max.x - scene.roi_min.x)
        py = scene.roi_min.y + (Float64(iy) / 3.0) * (scene.roi_max.y - scene.roi_min.y)
        pz = scene.roi_min.z + (Float64(iz) / 3.0) * (scene.roi_max.z - scene.roi_min.z)
        bm = vnorm(eval_b(scene, Vec3(px, py, pz)))
        if isfinite(bm)
            bm < rmin_roi && (rmin_roi = bm)
            bm > rmax_roi && (rmax_roi = bm)
        end
    end

    metrics.b_center_t = isfinite(b0) ? b0 : NaN
    metrics.b_min_t = isfinite(b_min) ? b_min : 0.0
    metrics.b_max_t = b_max
    rm = b_min > 1.0e-18 ? b_max / b_min : 1.0
    metrics.mirror_ratio = max(1.0, rm)
    metrics.loss_cone_deg = asin(clamp(1.0 / sqrt(metrics.mirror_ratio), 0.0, 1.0)) *
        (180.0 / Float64(pi))
    metrics.uniformity_pct = (isfinite(b0) && b0 > 1.0e-18 && isfinite(rmin_roi)) ?
        100.0 * (rmax_roi - rmin_roi) / b0 : NaN
    rm_s = string(round(metrics.mirror_ratio; digits = 2))
    lc_s = string(round(metrics.loss_cone_deg; digits = 1))
    un_s = isfinite(metrics.uniformity_pct) ?
        (string(round(metrics.uniformity_pct; digits = 2)) * "%") : "N/A"
    bm_s = string(round(metrics.b_max_t * 1.0e3; digits = 2))
    metrics.summary_str = "Rm=" * rm_s * "  α_lc=" * lc_s * "°  ROI ΔB/B₀=" *
        un_s * "  |B|max=" * bm_s * " mT"
    return nothing
end
