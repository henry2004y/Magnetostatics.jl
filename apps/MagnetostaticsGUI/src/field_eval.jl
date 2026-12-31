@inline function _loop_b(
        r::SVector{3, Float64}, radius::Float64, current::Float64,
        center::SVector{3, Float64}, normal::SVector{3, Float64},
    )::SVector{3, Float64}
    radius <= 1.0e-9 && return zero(SVector{3, Float64})
    cl = _current_loop_unchecked(radius, current, center, normal)
    return getB_loop(r, cl)
end

@inline function _loop_psi_rz(
        R::Float64, Z::Float64, radius::Float64, current::Float64,
        center::SVector{3, Float64}, normal::SVector{3, Float64},
    )::Float64
    (radius <= 1.0e-9 || abs(R) < 1.0e-9) && return 0.0
    rho = abs(R)
    cl = _current_loop_unchecked(radius, current, center, normal)
    A = vector_potential(CurrentLoopAnalytic(cl), SA[rho, 0.0, Z])
    return rho * A[2]
end

function _biot_savart_seg(
        r::SVector{3, Float64}, p1::SVector{3, Float64}, p2::SVector{3, Float64},
        current::Float64, core_r::Float64,
    )::SVector{3, Float64}
    dl = p2 - p1
    a = r - p1
    b = r - p2
    c = cross(dl, a)
    c2 = dot(c, c) + (core_r * core_r) * dot(dl, dl)
    c2 < 1.0e-24 && return zero(SVector{3, Float64})
    na = sqrt(dot(a, a) + core_r * core_r)
    nb = sqrt(dot(b, b) + core_r * core_r)
    factor = μ0_4π * current * (dot(dl, a) / na - dot(dl, b) / nb) / c2
    return factor * c
end

function _eval_knot_b(s::SourceSpec, r::SVector{3, Float64})::SVector{3, Float64}
    R = max(s.radius, 0.05)
    mr = max(s.sep_or_len, 0.01)
    p = max(1, round(Int, s.p1))
    q = max(1, round(Int, s.p2))
    n_hat = to_sv3(vnormalize(s.normal))
    ref = abs(n_hat[3]) < 0.9 ? SA[0.0, 0.0, 1.0] : SA[1.0, 0.0, 0.0]
    u = normalize(cross(ref, n_hat))
    v = cross(n_hat, u)
    ctr = to_sv3(s.center)
    nseg = 72
    pf = Float64(p)
    qf = Float64(q)
    b_sum = zero(SVector{3, Float64})
    sq0, cq0 = sincos(0.0)
    sp0, cp0 = sincos(0.0)
    rad0 = R + mr * cq0
    prev = ctr + (rad0 * cp0) * u + (rad0 * sp0) * v + (mr * sq0) * n_hat
    for i in 1:nseg
        t = 2.0 * Float64(pi) * Float64(i) / Float64(nseg)
        sq, cq = sincos(qf * t)
        sp, cp = sincos(pf * t)
        rad = R + mr * cq
        cur = ctr + (rad * cp) * u + (rad * sp) * v + (mr * sq) * n_hat
        b_sum += _biot_savart_seg(r, prev, cur, s.current, 0.04)
        prev = cur
    end
    return b_sum
end

@inline function _magnet_frame(n_hat::SVector{3, Float64})::SMatrix{3, 3, Float64, 9}
    ref = abs(n_hat[3]) < 0.9 ? SA[0.0, 0.0, 1.0] : SA[1.0, 0.0, 0.0]
    v = normalize(cross(n_hat, ref))
    u = cross(v, n_hat)
    return SMatrix{3, 3, Float64, 9}(
        u[1], u[2], u[3],
        v[1], v[2], v[3],
        n_hat[1], n_hat[2], n_hat[3],
    )
end

@inline function _gui_stable_log_minus(R::Float64, d::Float64, rp2::Float64)::Float64
    fmin = floatmin(Float64)
    return if d > 0.0
        # `rp2` cancels between the corners of an edge, `R + d` does not: clamp only `rp2`
        log(max(rp2, fmin)) - log(R + d)
    else
        log(max(R - d, fmin))
    end
end

@inline function _gui_cuboid_atan(num::Float64, den::Float64)::Float64
    if abs(den) >= abs(num)
        !(abs(den) > 0.0) && return 0.0
        return atan(num / den)
    end
    half_pi = 0.5 * Float64(pi)
    if den > 0.0
        return (num > 0.0 ? half_pi : -half_pi) - atan(den / num)
    elseif den < 0.0
        return (num > 0.0 ? -half_pi : half_pi) - atan(den / num)
    end
    return -atan(den / num)
end

function _eval_sphere_magnet_b(
        s::SourceSpec, r::SVector{3, Float64},
    )::SVector{3, Float64}
    R = max(s.radius, 1.0e-4)
    ctr = to_sv3(s.center)
    n_hat = to_sv3(vnormalize(s.normal))
    M_vec = s.current * n_hat
    r_rel = r - ctr
    if dot(r_rel, r_rel) <= R * R
        return ((2.0 / 3.0) * μ₀) * M_vec
    end
    m = ((4.0 / 3.0) * Float64(pi) * R^3) * M_vec
    return Dipole(m, ctr)(r)
end

function _eval_cylinder_magnet_b(
        s::SourceSpec, r::SVector{3, Float64},
    )::SVector{3, Float64}
    R = max(s.radius, 1.0e-4)
    L = max(s.sep_or_len, 1.0e-4)
    ctr = to_sv3(s.center)
    n_hat = to_sv3(vnormalize(s.normal))
    dr = r - ctr
    z = dot(dr, n_hat)
    rho_vec = dr - z * n_hat
    rho_sq = dot(rho_vec, rho_vec)
    b0 = μ₀ * s.current
    zp = z + 0.5 * L
    zm = z - 0.5 * L
    if rho_sq <= (1.0e-8 * R)^2
        dp2 = zp * zp + R * R
        dm2 = zm * zm + R * R
        dp = sqrt(dp2)
        dm = sqrt(dm2)
        bz = 0.5 * b0 * (zp / dp - zm / dm)
        b_over_rho = 0.25 * b0 * R * R * (inv(dm2 * dm) - inv(dp2 * dp))
        return b_over_rho * rho_vec + bz * n_hat
    end
    rho = sqrt(rho_sq)
    rp = R + rho
    rm = R - rho
    dp = hypot(zp, rp)
    dm = hypot(zm, rp)
    kp = hypot(zp, rm) / dp
    km = hypot(zm, rm) / dm
    (kp < 1.0e-14 || km < 1.0e-14) && return zero(SVector{3, Float64})
    ap = R / dp
    am = R / dm
    bp = zp / dp
    bm = zm / dm
    gam = rm / rp
    p = gam * gam
    b_rho = (b0 / Float64(pi)) *
        (ap * _cel(kp, 1.0, 1.0, -1.0) - am * _cel(km, 1.0, 1.0, -1.0))
    bz = (b0 * R / (Float64(pi) * rp)) *
        (bp * _cel(kp, p, 1.0, gam) - bm * _cel(km, p, 1.0, gam))
    return (b_rho / rho) * rho_vec + bz * n_hat
end

@inline function _gui_box_indicator(coord::Float64, h::Float64)::Float64
    a = abs(coord)
    return a < h ? 1.0 : (a == h ? 0.5 : 0.0)
end

function _eval_cuboid_magnet_b(
        s::SourceSpec, r::SVector{3, Float64},
    )::SVector{3, Float64}
    lx = max(s.radius, 1.0e-4)
    ly = max(s.p1 > 0.0 ? s.p1 : s.radius, 1.0e-4)
    lz = max(s.sep_or_len, 1.0e-4)
    dims = SA[lx, ly, lz]
    half = 0.5 * dims
    ctr = to_sv3(s.center)
    n_hat = to_sv3(vnormalize(s.normal))
    R_mat = _magnet_frame(n_hat)
    r_loc = R_mat' * (r - ctr)
    M_loc = SA[0.0, 0.0, s.current]
    corner_tol = 1.0e-14 * maximum(dims)

    Hx = 0.0
    Hy = 0.0
    Hz = 0.0
    for sz in (-1.0, 1.0), sy in (-1.0, 1.0), sx in (-1.0, 1.0)
        sgn = sx * sy * sz
        dx = r_loc[1] - sx * half[1]
        dy = r_loc[2] - sy * half[2]
        dz = r_loc[3] - sz * half[3]
        R2 = dx * dx + dy * dy + dz * dz
        R2 <= corner_tol * corner_tol && continue
        R = sqrt(R2)
        lx_t = _gui_stable_log_minus(R, dx, dy * dy + dz * dz)
        ly_t = _gui_stable_log_minus(R, dy, dz * dz + dx * dx)
        lz_t = _gui_stable_log_minus(R, dz, dx * dx + dy * dy)
        tx = _gui_cuboid_atan(dy * dz, dx * R)
        ty = _gui_cuboid_atan(dz * dx, dy * R)
        tz = _gui_cuboid_atan(dx * dy, dz * R)
        Hx += sgn * (M_loc[1] * tx + M_loc[2] * lz_t + M_loc[3] * ly_t)
        Hy += sgn * (M_loc[1] * lz_t + M_loc[2] * ty + M_loc[3] * lx_t)
        Hz += sgn * (M_loc[1] * ly_t + M_loc[2] * lx_t + M_loc[3] * tz)
    end
    H = SA[Hx, Hy, Hz] / (4.0 * Float64(pi))
    w = _gui_box_indicator(r_loc[1], half[1]) *
        _gui_box_indicator(r_loc[2], half[2]) *
        _gui_box_indicator(r_loc[3], half[3])
    B_loc = μ₀ * (H + w * M_loc)
    return R_mat * B_loc
end

@inline function _gui_solenoid_a_kernel(kc::Float64, p::Float64)::Float64
    c1 = _cel(kc, 1.0, 0.0, 1.0)
    !(abs(p) > 0.0) && return c1
    return c1 - _cel(kc, p, 0.0, p)
end

function _eval_sphere_magnet_a(
        s::SourceSpec, r::SVector{3, Float64},
    )::SVector{3, Float64}
    R = max(s.radius, 1.0e-4)
    ctr = to_sv3(s.center)
    n_hat = to_sv3(vnormalize(s.normal))
    M_vec = s.current * n_hat
    r_rel = r - ctr
    r_sq = dot(r_rel, r_rel)
    if r_sq <= R * R
        return (μ₀ / 3.0) * cross(M_vec, r_rel)
    end
    rmag = sqrt(r_sq)
    m = ((4.0 / 3.0) * Float64(pi) * R^3) * M_vec
    return (μ0_4π / (r_sq * rmag)) * cross(m, r_rel)
end

function _eval_cylinder_magnet_a(
        s::SourceSpec, r::SVector{3, Float64},
    )::SVector{3, Float64}
    R = max(s.radius, 1.0e-4)
    L = max(s.sep_or_len, 1.0e-4)
    ctr = to_sv3(s.center)
    n_hat = to_sv3(vnormalize(s.normal))
    dr = r - ctr
    z_loc = dot(dr, n_hat)
    rho_vec = dr - z_loc * n_hat
    rho_sq = dot(rho_vec, rho_vec)
    b0 = μ₀ * s.current
    zp = z_loc + 0.5 * L
    zm = z_loc - 0.5 * L
    if rho_sq <= (1.0e-8 * R)^2
        dp = sqrt(zp * zp + R * R)
        dm = sqrt(zm * zm + R * R)
        bz = 0.5 * b0 * (zp / dp - zm / dm)
        return (0.5 * bz) * cross(n_hat, rho_vec)
    end
    rho_loc = sqrt(rho_sq)
    rp = R + rho_loc
    rm = R - rho_loc
    dp = hypot(zp, rp)
    dm = hypot(zm, rp)
    kp = hypot(zp, rm) / dp
    km = hypot(zm, rm) / dm
    (kp < 1.0e-14 || km < 1.0e-14) && return zero(SVector{3, Float64})
    bp = zp / dp
    bm = zm / dm
    gam = rm / rp
    p = gam * gam
    a_phi = (b0 * R / Float64(pi)) *
        (bp * _gui_solenoid_a_kernel(kp, p) - bm * _gui_solenoid_a_kernel(km, p))
    return (a_phi / rho_loc) * cross(n_hat, rho_vec)
end

function _eval_source_b(s::SourceSpec, r::SVector{3, Float64})::SVector{3, Float64}
    k = s.kind
    ctr = to_sv3(s.center)
    n_hat = to_sv3(vnormalize(s.normal))
    if k == SRC_LOOP
        return _loop_b(r, s.radius, s.current, ctr, n_hat)
    elseif k == SRC_HELMHOLTZ
        off = (0.5 * s.sep_or_len) * n_hat
        return _loop_b(r, s.radius, s.current, ctr - off, n_hat) +
            _loop_b(r, s.radius, s.current, ctr + off, n_hat)
    elseif k == SRC_ANTI_HELMHOLTZ
        off = (0.5 * s.sep_or_len) * n_hat
        return _loop_b(r, s.radius, s.current, ctr - off, n_hat) +
            _loop_b(r, s.radius, -s.current, ctr + off, n_hat)
    elseif k == SRC_SOLENOID
        nturns = max(2, round(Int, s.p1))
        L = max(s.sep_or_len, 1.0e-3)
        b_sum = zero(SVector{3, Float64})
        for i in 1:nturns
            zoff = -0.5 * L + L * Float64(i - 1) / Float64(nturns - 1)
            b_sum += _loop_b(r, s.radius, s.current, ctr + zoff * n_hat, n_hat)
        end
        return b_sum
    elseif k == SRC_DIPOLE
        dip = Dipole(s.current * n_hat, ctr)
        d = r - ctr
        if dot(d, d) < (0.12 * max(s.radius, 0.1))^2
            return zero(SVector{3, Float64})
        end
        return dip(r)
    elseif k == SRC_UNIFORM
        return s.current * n_hat
    elseif k == SRC_TORUS_KNOT
        return _eval_knot_b(s, r)
    elseif k == SRC_HARRIS
        L = max(s.radius, 1.0e-4)
        z = r[3] - ctr[3]
        return SA[s.current * tanh(z / L), 0.0, 0.0]
    elseif k == SRC_FADEEV
        L = max(s.radius, 1.0e-4)
        Lx = max(s.sep_or_len, 1.0e-4)
        eps = s.p1
        x = r[1] - ctr[1]
        z = r[3] - ctr[3]
        denom = cosh(z / L) + eps * cos(x / Lx)
        abs(denom) < 1.0e-12 && return SA[NaN, NaN, NaN]
        bx = -s.current * sinh(z / L) / denom
        bz = -s.current * (L * eps / Lx) * sin(x / Lx) / denom
        return SA[bx, 0.0, bz]
    elseif k == SRC_SOLOVEV
        R0 = max(s.radius, 0.1)
        kappa = max(s.sep_or_len, 0.1)
        B0 = s.current
        q0 = max(s.p1, 0.1)
        psi0 = (R0 * B0 * kappa) / (2.0 * q0)
        x = r[1] - ctr[1]
        y = r[2] - ctr[2]
        z = r[3] - ctr[3]
        R2 = x * x + y * y
        R2 < 1.0e-12 && return SA[NaN, NaN, NaN]
        inv_R04 = inv(R0^4)
        br_r = -2.0 * psi0 * inv_R04 * z / (kappa * kappa)
        bp_r = (R0 * B0) / R2
        bx = br_r * x - bp_r * y
        by = br_r * y + bp_r * x
        bz = psi0 * inv_R04 * ((2.0 * z * z) / (kappa * kappa) + (R2 - R0 * R0))
        return SA[bx, by, bz]
    elseif k == SRC_FLARE
        R_pf = max(s.radius, 0.05)
        z_pf = s.sep_or_len
        I_pf = s.current
        R_ef = max(s.p1, 0.05)
        z_ef = s.p2
        I_ef = s.p3
        I_p = s.p4
        z_hat = SA[0.0, 0.0, 1.0]
        b = _loop_b(r, R_pf, I_pf, SA[0.0, 0.0, z_pf], z_hat) +
            _loop_b(r, R_pf, I_pf, SA[0.0, 0.0, -z_pf], z_hat) +
            _loop_b(r, R_ef, I_ef, SA[0.0, 0.0, z_ef], z_hat) +
            _loop_b(r, R_ef, I_ef, SA[0.0, 0.0, -z_ef], z_hat)
        if abs(I_p) > 1.0e-6
            b += _loop_b(r, R_pf, I_p, SA[0.0, 0.0, 0.0], z_hat)
        end
        return b
    elseif k == SRC_SPHERE_MAGNET
        return _eval_sphere_magnet_b(s, r)
    elseif k == SRC_CYLINDER_MAGNET
        return _eval_cylinder_magnet_b(s, r)
    elseif k == SRC_CUBOID_MAGNET
        return _eval_cuboid_magnet_b(s, r)
    end
    return zero(SVector{3, Float64})
end

function eval_b(scene::TopologyScene, r::Vec3)::Vec3
    rv = to_sv3(r)
    bs = zero(SVector{3, Float64})
    @inbounds for i in eachindex(scene.sources)
        s = scene.sources[i]
        s.enabled || continue
        bs += _eval_source_b(s, rv)
    end
    ch = scene.chamber
    if ch.enabled && !isempty(ch.ring_I)
        zh = SA[0.0, 0.0, 1.0]
        @inbounds for j in eachindex(ch.ring_I)
            Ij = ch.ring_I[j]
            Ij == 0.0 && continue
            bs += _loop_b(rv, ch.ring_R[j], Ij, SA[0.0, 0.0, ch.ring_Z[j]], zh)
        end
    end
    if scene.use_custom_expr && scene.expr_ok
        bs += eval_expr_b(scene.expr_prog, rv)
    end
    (isfinite(bs[1]) && isfinite(bs[2]) && isfinite(bs[3])) ||
        return Vec3(NaN, NaN, NaN)
    return from_sv3(bs)
end

function _eval_source_psi(
        s::SourceSpec, x::Float64, y::Float64, z::Float64,
    )::Float64
    k = s.kind
    ctr = to_sv3(s.center)
    n_hat = to_sv3(vnormalize(s.normal))
    rho = hypot(x, y)
    if k == SRC_LOOP
        return _loop_psi_rz(rho, z, s.radius, s.current, ctr, n_hat)
    elseif k == SRC_HELMHOLTZ
        off = (0.5 * s.sep_or_len) * n_hat
        return _loop_psi_rz(rho, z, s.radius, s.current, ctr - off, n_hat) +
            _loop_psi_rz(rho, z, s.radius, s.current, ctr + off, n_hat)
    elseif k == SRC_ANTI_HELMHOLTZ
        off = (0.5 * s.sep_or_len) * n_hat
        return _loop_psi_rz(rho, z, s.radius, s.current, ctr - off, n_hat) +
            _loop_psi_rz(rho, z, s.radius, -s.current, ctr + off, n_hat)
    elseif k == SRC_SOLENOID
        nturns = max(2, round(Int, s.p1))
        L = max(s.sep_or_len, 1.0e-3)
        acc = 0.0
        for i in 1:nturns
            zoff = -0.5 * L + L * Float64(i - 1) / Float64(nturns - 1)
            acc += _loop_psi_rz(rho, z, s.radius, s.current, ctr + zoff * n_hat, n_hat)
        end
        return acc
    elseif k == SRC_DIPOLE
        rho < 1.0e-9 && return 0.0
        dip = Dipole(s.current * n_hat, ctr)
        A = vector_potential(dip, SA[rho, 0.0, z])
        return rho * A[2]
    elseif k == SRC_UNIFORM
        return 0.5 * rho * rho * s.current * n_hat[3]
    elseif k == SRC_HARRIS
        L = max(s.radius, 1.0e-4)
        return -s.current * L * log(cosh((z - ctr[3]) / L))
    elseif k == SRC_FADEEV
        L = max(s.radius, 1.0e-4)
        Lx = max(s.sep_or_len, 1.0e-4)
        val = cosh((z - ctr[3]) / L) + s.p1 * cos((x - ctr[1]) / Lx)
        return val > 1.0e-12 ? -s.current * L * log(val) : 0.0
    elseif k == SRC_SOLOVEV
        R0 = max(s.radius, 0.1)
        kappa = max(s.sep_or_len, 0.1)
        B0 = s.current
        q0 = max(s.p1, 0.1)
        psi0 = (R0 * B0 * kappa) / (2.0 * q0)
        lx = x - ctr[1]
        ly = y - ctr[2]
        lz = z - ctr[3]
        R2 = lx * lx + ly * ly
        return psi0 * inv(R0^4) *
            ((R2 * lz * lz) / (kappa * kappa) + 0.25 * (R2 - R0^2)^2)
    elseif k == SRC_FLARE
        R_pf = max(s.radius, 0.05)
        z_pf = s.sep_or_len
        I_pf = s.current
        R_ef = max(s.p1, 0.05)
        z_ef = s.p2
        I_ef = s.p3
        I_p = s.p4
        zh = SA[0.0, 0.0, 1.0]
        acc = _loop_psi_rz(rho, z, R_pf, I_pf, SA[0.0, 0.0, z_pf], zh) +
            _loop_psi_rz(rho, z, R_pf, I_pf, SA[0.0, 0.0, -z_pf], zh) +
            _loop_psi_rz(rho, z, R_ef, I_ef, SA[0.0, 0.0, z_ef], zh) +
            _loop_psi_rz(rho, z, R_ef, I_ef, SA[0.0, 0.0, -z_ef], zh)
        if abs(I_p) > 1.0e-6
            acc += _loop_psi_rz(rho, z, R_pf, I_p, SA[0.0, 0.0, 0.0], zh)
        end
        return acc
    elseif k == SRC_SPHERE_MAGNET
        rho < 1.0e-9 && return 0.0
        A = _eval_sphere_magnet_a(s, SA[rho, 0.0, z])
        return rho * A[2]
    elseif k == SRC_CYLINDER_MAGNET
        rho < 1.0e-9 && return 0.0
        A = _eval_cylinder_magnet_a(s, SA[rho, 0.0, z])
        return rho * A[2]
    end
    return 0.0
end

function eval_psi(
        scene::TopologyScene, x::Float64, y::Float64, z::Float64,
    )::Float64
    acc = 0.0
    @inbounds for i in eachindex(scene.sources)
        s = scene.sources[i]
        s.enabled || continue
        acc += _eval_source_psi(s, x, y, z)
    end
    ch = scene.chamber
    if ch.enabled && !isempty(ch.ring_I)
        rho = hypot(x, y)
        @inbounds for j in eachindex(ch.ring_I)
            Ij = ch.ring_I[j]
            Ij == 0.0 && continue
            acc += Ij * _gui_ring_psi(rho, z, ch.ring_R[j], ch.ring_Z[j])
        end
    end
    return isfinite(acc) ? acc : NaN
end

function eval_psi(scene::TopologyScene, R::Float64, Z::Float64)::Float64
    return eval_psi(scene, R, 0.0, Z)
end

const _GUI_GL4_XI = (
    -0.8611363115940526, -0.3399810435848563,
    0.3399810435848563, 0.8611363115940526,
)
const _GUI_GL4_WI = (
    0.3478548451374538, 0.6521451548625461,
    0.6521451548625461, 0.3478548451374538,
)

@inline function _gui_ring_psi(
        R::Float64, Z::Float64, Rs::Float64, Zs::Float64,
    )::Float64
    (R <= 0.0 || Rs <= 0.0) && return 0.0
    dZ = Z - Zs
    beta2 = (R + Rs)^2 + dZ^2
    k2 = (4.0 * R * Rs) / beta2
    if k2 < 1.0e-4
        rr = R * Rs
        return (μ₀ / 4.0) * (rr * rr / (beta2 * sqrt(beta2))) *
            (1.0 + 0.75 * k2 + (75.0 / 128.0) * k2 * k2)
    end
    K_val, E_val = _ellipke(k2)
    return (μ₀ / (2.0 * Float64(pi))) * sqrt(R * Rs) *
        (((2.0 - k2) * K_val - 2.0 * E_val) / sqrt(k2))
end

function _gui_cholesky_factor(A::Matrix{Float64})::Matrix{Float64}
    n = size(A, 1)
    L = zeros(Float64, n, n)
    @inbounds for j in 1:n
        s = A[j, j]
        for k in 1:(j - 1)
            ljk = L[j, k]
            s -= ljk * ljk
        end
        ljj = sqrt(max(s, 1.0e-30))
        L[j, j] = ljj
        inv_ljj = inv(ljj)
        for i in (j + 1):n
            si = A[i, j]
            for k in 1:(j - 1)
                si -= L[i, k] * L[j, k]
            end
            L[i, j] = si * inv_ljj
        end
    end
    return L
end

function _gui_cholesky_solve(L::Matrix{Float64}, b::Vector{Float64})::Vector{Float64}
    n = length(b)
    y = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        s = b[i]
        for k in 1:(i - 1)
            s -= L[i, k] * y[k]
        end
        y[i] = s / L[i, i]
    end
    x = Vector{Float64}(undef, n)
    @inbounds for i in n:-1:1
        s = y[i]
        for k in (i + 1):n
            s -= L[k, i] * x[k]
        end
        x[i] = s / L[i, i]
    end
    return x
end

function _eval_source_psi_screened(
        s::SourceSpec, R::Float64, Z::Float64, screen_ef::Bool,
    )::Float64
    if !screen_ef && s.kind == SRC_FLARE
        R_pf = max(s.radius, 0.05)
        z_pf = s.sep_or_len
        I_pf = s.current
        I_p = s.p4
        zh = SA[0.0, 0.0, 1.0]
        acc = _loop_psi_rz(R, Z, R_pf, I_pf, SA[0.0, 0.0, z_pf], zh) +
            _loop_psi_rz(R, Z, R_pf, I_pf, SA[0.0, 0.0, -z_pf], zh)
        if abs(I_p) > 1.0e-6
            acc += _loop_psi_rz(R, Z, R_pf, I_p, SA[0.0, 0.0, 0.0], zh)
        end
        return acc
    end
    return _eval_source_psi(s, R, 0.0, Z)
end

function update_chamber_cache!(scene::TopologyScene)::Nothing
    ch = scene.chamber
    if !ch.enabled
        empty!(ch.ring_R)
        empty!(ch.ring_Z)
        empty!(ch.ring_I)
        empty!(ch.ring_ds)
        ch.tau1_ms = 0.0
        ch.peak_k_ka_m = 0.0
        return nothing
    end
    rw = max(ch.radius, 0.2)
    zw = max(ch.half_length, 0.1)
    rin = clamp(ch.inner_radius, 0.0, rw - 0.05)
    n_ax = max(Int(ch.n_axial), 6)
    n_rad = max(Int(ch.n_radial), 0)
    has_in = rin > 0.0
    n = n_ax + 2 * n_rad + (has_in ? n_ax : 0)

    rs = Vector{Float64}(undef, n)
    zs = Vector{Float64}(undef, n)
    ds = Vector{Float64}(undef, n)
    tr = Vector{Float64}(undef, n)
    tz = Vector{Float64}(undef, n)
    idx = 0
    dz = (2.0 * zw) / n_ax
    for i in 1:n_ax
        idx += 1
        rs[idx] = rw; zs[idx] = -zw + (i - 0.5) * dz
        ds[idx] = dz; tr[idx] = 0.0; tz[idx] = 1.0
    end
    if n_rad > 0
        dr = (rw - rin) / n_rad
        for i in 1:n_rad
            idx += 1
            rs[idx] = rw - (i - 0.5) * dr; zs[idx] = zw
            ds[idx] = dr; tr[idx] = -1.0; tz[idx] = 0.0
        end
        for i in 1:n_rad
            idx += 1
            rs[idx] = rin + (i - 0.5) * dr; zs[idx] = -zw
            ds[idx] = dr; tr[idx] = 1.0; tz[idx] = 0.0
        end
    end
    if has_in
        for i in 1:n_ax
            idx += 1
            rs[idx] = rin; zs[idx] = zw - (i - 0.5) * dz
            ds[idx] = dz; tr[idx] = 0.0; tz[idx] = -1.0
        end
    end

    M = Matrix{Float64}(undef, n, n)
    pref = μ₀ / (2.0 * Float64(pi))
    for i in 1:n
        Ri, Zi, dsi = rs[i], zs[i], ds[i]
        a = 0.5 * dsi
        c = pref * Ri
        rem = 0.0
        for q in 1:4
            u = a * _GUI_GL4_XI[q]
            pq = _gui_ring_psi(Ri, Zi, Ri + u * tr[i], Zi + u * tz[i])
            rem += 0.5 * _GUI_GL4_WI[q] * (pq - c * log(a / abs(u)))
        end
        M[i, i] = c + rem
        for j in (i + 1):n
            Rj, Zj, dsj = rs[j], zs[j], ds[j]
            val = if hypot(Ri - Rj, Zi - Zj) < 3.0 * max(dsi, dsj)
                aj = 0.5 * dsj
                acc = 0.0
                for q in 1:4
                    u = aj * _GUI_GL4_XI[q]
                    acc += 0.5 * _GUI_GL4_WI[q] *
                        _gui_ring_psi(Ri, Zi, Rj + u * tr[j], Zj + u * tz[j])
                end
                acc
            else
                _gui_ring_psi(Ri, Zi, Rj, Zj)
            end
            M[i, j] = val
            M[j, i] = val
        end
    end

    rhs = zeros(Float64, n)
    for i in 1:n
        psi_i = 0.0
        @inbounds for s in scene.sources
            s.enabled || continue
            psi_i += _eval_source_psi_screened(s, rs[i], zs[i], ch.screen_ef)
        end
        rhs[i] = -psi_i
    end
    L_M = _gui_cholesky_factor(M)
    I_cur = _gui_cholesky_solve(L_M, rhs)

    tau1_ms = 0.0
    if ch.resistivity > 0.0 && ch.wall_thickness > 0.0
        R_tilde = Float64[
            rs[i] * ch.resistivity / (ch.wall_thickness * ds[i]) for i in 1:n
        ]
        v = fill(1.0 / sqrt(Float64(n)), n)
        lam = 0.0
        for _ in 1:15
            w = M * v
            @inbounds for i in 1:n
                w[i] /= R_tilde[i]
            end
            nrm = norm(w)
            nrm > 0.0 || break
            v .= w ./ nrm
            lam = nrm
        end
        tau1_ms = lam * 1.0e3
        if ch.time_ms > 0.0
            nsteps = 12
            dt = (ch.time_ms * 1.0e-3) / nsteps
            A_step = copy(M)
            @inbounds for i in 1:n
                A_step[i, i] += 0.5 * dt * R_tilde[i]
            end
            L_step = _gui_cholesky_factor(A_step)
            for _ in 1:nsteps
                b_rhs = M * I_cur
                @inbounds for i in 1:n
                    b_rhs[i] -= 0.5 * dt * R_tilde[i] * I_cur[i]
                end
                I_cur = _gui_cholesky_solve(L_step, b_rhs)
            end
        end
    end

    ch.ring_R = rs
    ch.ring_Z = zs
    ch.ring_I = I_cur
    ch.ring_ds = ds
    ch.tau1_ms = tau1_ms
    peak_k = 0.0
    @inbounds for i in 1:n
        kval = abs(I_cur[i] / ds[i]) * 1.0e-3
        kval > peak_k && (peak_k = kval)
    end
    ch.peak_k_ka_m = peak_k
    return nothing
end
