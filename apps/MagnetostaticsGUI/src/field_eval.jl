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
    return isfinite(acc) ? acc : NaN
end

function eval_psi(scene::TopologyScene, R::Float64, Z::Float64)::Float64
    return eval_psi(scene, R, 0.0, Z)
end
