# Stack-allocated 3D value + gradient helper (intentionally not <: Real so it
# never collides with ForwardDiff.Dual or Real dispatch).
struct _ValGrad{T}
    val::T
    grad::SVector{3, T}
end

@inline Base.:+(a::_ValGrad, b::_ValGrad) = _ValGrad(a.val + b.val, a.grad + b.grad)
@inline Base.:-(a::_ValGrad, b::_ValGrad) = _ValGrad(a.val - b.val, a.grad - b.grad)
@inline Base.:-(a::_ValGrad) = _ValGrad(-a.val, -a.grad)
@inline function Base.:*(a::_ValGrad, b::_ValGrad)
    return _ValGrad(a.val * b.val, b.val * a.grad + a.val * b.grad)
end
@inline function Base.:/(a::_ValGrad, b::_ValGrad)
    inv_b = inv(b.val)
    return _ValGrad(a.val * inv_b, (b.val * a.grad - a.val * b.grad) * (inv_b * inv_b))
end

@inline function Base.:+(a::_ValGrad{T}, b::Real) where {T}
    U = promote_type(T, typeof(b))
    return _ValGrad(U(a.val + b), SVector{3, U}(a.grad))
end
@inline Base.:+(a::Real, b::_ValGrad) = b + a
@inline function Base.:-(a::_ValGrad{T}, b::Real) where {T}
    U = promote_type(T, typeof(b))
    return _ValGrad(U(a.val - b), SVector{3, U}(a.grad))
end
@inline function Base.:-(a::Real, b::_ValGrad{T}) where {T}
    U = promote_type(T, typeof(a))
    return _ValGrad(U(a - b.val), -SVector{3, U}(b.grad))
end
@inline Base.:*(a::_ValGrad, b::Real) = _ValGrad(a.val * b, a.grad * b)
@inline Base.:*(a::Real, b::_ValGrad) = _ValGrad(a * b.val, a * b.grad)
@inline Base.:/(a::_ValGrad, b::Real) = _ValGrad(a.val / b, a.grad / b)

@inline function Base.inv(a::_ValGrad)
    inv_a = inv(a.val)
    return _ValGrad(inv_a, (-inv_a * inv_a) * a.grad)
end
@inline function Base.sqrt(a::_ValGrad)
    s = sqrt(a.val)
    return _ValGrad(s, a.grad / (2 * s))
end
@inline function Base.tanh(a::_ValGrad)
    t = tanh(a.val)
    return _ValGrad(t, (one(t) - t * t) * a.grad)
end
@inline function Base.exp(a::_ValGrad)
    e = exp(a.val)
    return _ValGrad(e, e * a.grad)
end
@inline function Base.log(a::_ValGrad)
    return _ValGrad(log(a.val), a.grad / a.val)
end

@inline _smooth_pos(a, eps) = (a + sqrt(a * a + eps * eps)) / 2
@inline _smooth_abs(a, eps) = sqrt(a * a + eps * eps)
@inline _smooth_step(x, width) = (1 + tanh(x / width)) / 2

@inline function _splitmix64(x::UInt64)
    z = x + 0x9e3779b97f4a7c15
    z = (z ⊻ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ⊻ (z >> 27)) * 0x94d049bb133111eb
    return z ⊻ (z >> 31)
end

@inline function _rand01(state::UInt64)
    s = _splitmix64(state)
    return s, Float64(s >> 11) * (1.0 / 9007199254740992.0)
end

@inline function _extract_imf_vec(imf::UniformField)
    return SVector{3}(imf.B0)
end
@inline function _extract_imf_vec(imf::AbstractVector)
    length(imf) >= 3 || throw(ArgumentError("IMF vector must have at least 3 elements."))
    return SVector{3}(imf[1], imf[2], imf[3])
end
@inline function _extract_imf_vec(imf::Tuple)
    length(imf) >= 3 || throw(ArgumentError("IMF tuple must have at least 3 elements."))
    return SVector{3}(imf[1], imf[2], imf[3])
end

@inline function _orthonormal_perp(b_hat::SVector{3, T}) where {T}
    ref = abs(b_hat[1]) < T(0.9) ? SVector{3, T}(one(T), zero(T), zero(T)) :
        SVector{3, T}(zero(T), one(T), zero(T))
    t1 = normalize(cross(b_hat, ref))
    t2 = cross(b_hat, t1)
    return t1, t2
end

"""
    AbstractBowShock

Abstract supertype for smooth analytical bow shock surfaces `g(r) = 0`, where
`g(r) > 0` upstream (solar wind) and `g(r) < 0` downstream (magnetosheath).
"""
abstract type AbstractBowShock end

"""
    ParaboloidBowShock{T <: Real} <: AbstractBowShock

Axisymmetric paraboloid bow shock surface:
`g(r) = x - standoff + (y^2 + z^2) / (2 * curvature)`.

# Fields
- `standoff::T`: Subsolar bow shock standoff distance.
- `curvature::T`: Nose radius of curvature (same units as `standoff`).
- `thickness::T`: Transition layer half-width.
"""
struct ParaboloidBowShock{T <: Real} <: AbstractBowShock
    standoff::T
    curvature::T
    thickness::T
end

function ParaboloidBowShock(; standoff = 13.0, curvature = 24.0, thickness = 0.5)
    (standoff > 0 && curvature > 0 && thickness > 0) ||
        throw(ArgumentError("standoff, curvature, and thickness must be positive."))
    T = float(promote_type(typeof(standoff), typeof(curvature), typeof(thickness)))
    return ParaboloidBowShock{T}(T(standoff), T(curvature), T(thickness))
end

"""
    HyperboloidBowShock{T <: Real} <: AbstractBowShock

Axisymmetric hyperboloid bow shock surface matching [`AnalyticalMagnetosphere`](@ref):
`g(r) = x - standoff + sqrt(flaring * (y^2 + z^2) + hyperboloid^2) - hyperboloid`.

# Fields
- `standoff::T`: Subsolar bow shock standoff distance.
- `flaring::T`: Asymptotic flaring parameter `A`.
- `hyperboloid::T`: Hyperboloid nose parameter `B`.
- `thickness::T`: Transition layer half-width.
"""
struct HyperboloidBowShock{T <: Real} <: AbstractBowShock
    standoff::T
    flaring::T
    hyperboloid::T
    thickness::T
end

function HyperboloidBowShock(;
        standoff = 13.0, flaring = 0.35, hyperboloid = 4.0, thickness = 0.5
    )
    (standoff > 0 && flaring > 0 && hyperboloid > 0 && thickness > 0) ||
        throw(
        ArgumentError(
            "standoff, flaring, hyperboloid, and thickness must be positive."
        )
    )
    T = float(
        promote_type(
            typeof(standoff), typeof(flaring), typeof(hyperboloid), typeof(thickness)
        )
    )
    return HyperboloidBowShock{T}(T(standoff), T(flaring), T(hyperboloid), T(thickness))
end

"""
    bow_shock(mag::AnalyticalMagnetosphere) -> HyperboloidBowShock

Extract the bow shock surface parameters from `mag`.
"""
function bow_shock(mag::AnalyticalMagnetosphere)
    return HyperboloidBowShock(;
        standoff = mag.bs_standoff,
        flaring = mag.bs_flaring,
        hyperboloid = mag.bs_hyperboloid,
        thickness = mag.bs_thickness,
    )
end

"""
    jelinek_bow_shock(; pdyn = 2.0, thickness = 0.5, length_scale = 1.0)

Construct a [`ParaboloidBowShock`](@ref) using the Jelínek et al. (2012) empirical
Earth bow shock scaling:
`R_bs = 15.02 * pdyn^(-1 / 6.55) * length_scale`,
`curvature = 2 * 1.17 * R_bs`.
"""
function jelinek_bow_shock(; pdyn = 2.0, thickness = 0.5, length_scale = 1.0)
    (pdyn > 0 && thickness > 0 && length_scale > 0) ||
        throw(ArgumentError("pdyn, thickness, and length_scale must be positive."))
    T = float(promote_type(typeof(pdyn), typeof(thickness), typeof(length_scale)))
    r_bs = T(15.02) * T(pdyn)^(-one(T) / T(6.55)) * T(length_scale)
    curvature = T(2) * T(1.17) * r_bs
    return ParaboloidBowShock(;
        standoff = r_bs, curvature, thickness = T(thickness) * T(length_scale)
    )
end

"""
    shue_magnetopause(; pdyn = 2.0, bz_imf = -2.0, length_scale = 1.0)

Return `(; standoff, alpha)` from the Shue et al. (1998) empirical magnetopause model.
"""
function shue_magnetopause(; pdyn = 2.0, bz_imf = -2.0, length_scale = 1.0)
    (pdyn > 0 && length_scale > 0) ||
        throw(ArgumentError("pdyn and length_scale must be positive."))
    T = float(promote_type(typeof(pdyn), typeof(bz_imf), typeof(length_scale)))
    p = T(pdyn)
    bz = T(bz_imf)
    standoff = (T(10.22) + T(1.29) * tanh(T(0.184) * (bz + T(8.14)))) *
        p^(-one(T) / T(6.6)) * T(length_scale)
    alpha = (T(0.58) - T(0.007) * bz) * (one(T) + T(0.024) * log(p))
    return (; standoff, alpha)
end

"""
    ulf_wave_frequency(B_imf_nT)

Empirical foreshock "30-s" ULF wave frequency [Hz] from the Takahashi / Le & Russell
relation `f ≈ 7.6e-3 * B_imf_nT`.
"""
@inline ulf_wave_frequency(B_imf_nT) = float(B_imf_nT) * oftype(float(B_imf_nT), 7.6e-3)

@inline function _bs_dist_and_grad(bs::ParaboloidBowShock, r::SVector{3, FT}) where {FT}
    x, y, z = r[1], r[2], r[3]
    dist = x - bs.standoff + (y * y + z * z) / (2 * bs.curvature)
    grad = SVector{3, FT}(one(FT), y / bs.curvature, z / bs.curvature)
    return dist, grad
end

@inline function _bs_dist_and_grad(bs::HyperboloidBowShock, r::SVector{3, FT}) where {FT}
    x, y, z = r[1], r[2], r[3]
    A, B = bs.flaring, bs.hyperboloid
    rad = sqrt(A * (y * y + z * z) + B * B)
    dist = x - bs.standoff + rad - B
    grad = SVector{3, FT}(one(FT), A * y / rad, A * z / rad)
    return dist, grad
end

@inline function _bs_connection(
        bs::ParaboloidBowShock, x, y, z, u_hat, b_hat, edge_width, ::Type{FT}
    ) where {FT}
    R_bs = FT(bs.standoff)
    R_c = FT(bs.curvature)
    d_bs = FT(bs.thickness)
    g = x - R_bs + (y * y + z * z) / (2 * R_c)
    a = (u_hat[2] * u_hat[2] + u_hat[3] * u_hat[3]) / (2 * R_c)
    q = u_hat[1] + (y * u_hat[2] + z * u_hat[3]) / R_c
    Delta = q * q - 4 * a * g

    g_pos = _smooth_pos(g, FT(0.05) * d_bs)
    q_pos = _smooth_pos(q, FT(0.05))
    Delta_pos = _smooth_pos(Delta, FT(0.02))
    s_conn = (2 * g_pos) / (q_pos + sqrt(Delta_pos + FT(1.0e-4)))

    rc_y = y - s_conn * u_hat[2]
    rc_z = z - s_conn * u_hat[3]
    ny = rc_y / R_c
    nz = rc_z / R_c
    inv_n = inv(sqrt(one(FT) + ny * ny + nz * nz))
    bn = (b_hat[1] + ny * b_hat[2] + nz * b_hat[3]) * inv_n
    cos_theta_bn = _smooth_abs(bn, FT(1.0e-3))

    w_conn = _smooth_step(Delta, edge_width) * _smooth_step(q, edge_width)
    return g, s_conn, cos_theta_bn, w_conn
end

@inline function _bs_connection(
        bs::HyperboloidBowShock, x, y, z, u_hat, b_hat, edge_width, ::Type{FT}
    ) where {FT}
    R_bs = FT(bs.standoff)
    A = FT(bs.flaring)
    B = FT(bs.hyperboloid)
    d_bs = FT(bs.thickness)

    x0 = R_bs + B
    px = x - x0
    rho2 = y * y + z * z
    rad = sqrt(A * rho2 + B * B)
    g = px + rad

    ux, uy, uz = FT(u_hat[1]), FT(u_hat[2]), FT(u_hat[3])
    u_perp2 = uy * uy + uz * uz
    u_perp = sqrt(u_perp2)
    a_h = ux * ux - A * u_perp2
    b_h = -2 * (px * ux - A * (y * uy + z * uz))
    c_h = px * px - A * rho2 - B * B
    Delta_h = b_h * b_h - 4 * a_h * c_h
    B2 = B * B

    if a_h > FT(1.0e-6)
        sqrt_D = sqrt(_smooth_pos(Delta_h, FT(1.0e-6) * B2) + FT(1.0e-12) * B2)
        s_raw = (-b_h + sqrt_D) / (2 * a_h)
        s_conn = _smooth_pos(s_raw, FT(0.05) * d_bs)
        w_conn = one(FT)
    elseif a_h < -FT(1.0e-6)
        inv_up = inv(u_perp)
        t0 = (y * uy + z * uz) * inv_up
        dy = y - t0 * (uy * inv_up)
        dz = z - t0 * (uz * inv_up)
        Rd = sqrt(A * (dy * dy + dz * dz) + B2)
        g_min = px - (ux * inv_up) * t0 + (sqrt(-a_h) / (sqrt(A) * u_perp)) * Rd
        xi_star = (ux / sqrt(-A * a_h)) * Rd
        s_star = (t0 + xi_star) * inv_up
        L_edge = edge_width * max(R_bs, B)
        w_conn = _smooth_step(-g_min, L_edge) * _smooth_step(s_star, L_edge)
        sqrt_D = sqrt(_smooth_pos(Delta_h, FT(1.0e-4) * B2) + FT(1.0e-10) * B2)
        s_raw = (-b_h + sqrt_D) / (2 * a_h)
        s_conn = _smooth_pos(s_raw, FT(0.05) * d_bs)
    else
        u_p_safe = max(u_perp, FT(1.0e-12))
        inv_up = inv(u_p_safe)
        t0 = (y * uy + z * uz) * inv_up
        g_min = px - (ux * inv_up) * t0
        L_edge = edge_width * max(R_bs, B)
        w_conn = _smooth_step(-g_min, L_edge)
        b_pos = _smooth_pos(b_h, FT(0.05) * B)
        s_conn = _smooth_pos(-c_h / b_pos, FT(0.05) * d_bs)
    end

    rc_y = y - s_conn * uy
    rc_z = z - s_conn * uz
    rad_c = sqrt(A * (rc_y * rc_y + rc_z * rc_z) + B2)
    ny = A * rc_y / rad_c
    nz = A * rc_z / rad_c
    inv_n = inv(sqrt(one(FT) + ny * ny + nz * nz))
    bn = (b_hat[1] + ny * b_hat[2] + nz * b_hat[3]) * inv_n
    cos_theta_bn = _smooth_abs(bn, FT(1.0e-3))

    return g, s_conn, cos_theta_bn, w_conn
end

"""
    ForeshockWaveMode{T <: Real}

Single plane-wave oblique ULF mode used inside [`ForeshockField`](@ref).
"""
struct ForeshockWaveMode{T <: Real}
    k::SVector{3, T}
    e1::SVector{3, T}
    e2::SVector{3, T}
    amp::T
    eps1::T
    eps2::T
    omega::T
    phase::T
    inv_k::T
end

"""
    ForeshockField{N, BS <: AbstractBowShock, T <: Real} <: AbstractMagneticField

Divergence-free analytical foreshock magnetic field perturbation defined via a
smoothly modulated wave vector potential:
`A_fs(r, t) = w_fs(r) * A_wave(r, t)`,
`B_fs(r, t) = w_fs(r) * B_wave(r, t) + ∇w_fs(r) × A_wave(r, t)`.

The envelope `w_fs(r)` smoothly selects the upstream (or weakly transmitted
magnetosheath) region connected to the quasi-parallel bow shock along the
`E × B`-swept backstreaming ion beam direction, with exponential decay upstream.
"""
struct ForeshockField{N, BS <: AbstractBowShock, T <: Real} <:
    AbstractMagneticField
    bow_shock::BS
    b_hat::SVector{3, T}
    u_hat::SVector{3, T}
    modes::SVector{N, ForeshockWaveMode{T}}
    cos_theta_crit::T
    cos_theta_width::T
    edge_width::T
    decay_length::T
    sheath_transmission::T
    steepening::T
end

function _build_foreshock_modes(
        ::Type{T}, b_hat::SVector{3, T}, v_sw::SVector{3, T}, target_amp::T,
        wavelength::T, n_modes::Int, obliquity_deg::T, polarization::Symbol,
        ellipticity::T, phase_speed_ratio::T, seed::UInt64
    ) where {T <: AbstractFloat}
    t1, t2 = _orthonormal_perp(b_hat)
    obliq_rad = deg2rad(obliquity_deg)
    golden_angle = T(2π) / T((1 + sqrt(5)) / 2)
    v_sw_mag = norm(v_sw)
    v_ph = phase_speed_ratio * v_sw_mag

    eps1 = one(T)
    eps2 = polarization === :right ? -ellipticity : ellipticity

    state = seed
    raw = Vector{ForeshockWaveMode{T}}(undef, n_modes)
    ms_sum = zero(T)

    for j in 1:n_modes
        frac = n_modes == 1 ? T(0.5) : T(j - 1) / T(n_modes - 1)
        log_scale = log(T(0.65)) + frac * (log(T(1.5)) - log(T(0.65)))
        lam_j = wavelength * exp(log_scale)
        k_mag = T(2π) / lam_j
        inv_k = inv(k_mag)

        state, r_theta = _rand01(state)
        state, r_phi = _rand01(state)
        state, r_phase = _rand01(state)

        theta_j = obliq_rad * (T(0.65) + T(0.7) * T(r_theta))
        phi_j = T(j - 1) * golden_angle + T(0.25) * T(r_phi - 0.5)
        st, ct = sincos(theta_j)
        sp, cp = sincos(phi_j)
        k_hat = ct * b_hat + st * (cp * t1 + sp * t2)
        k_hat = normalize(k_hat)

        e1_raw = cross(k_hat, b_hat)
        e1_norm = norm(e1_raw)
        e1 = e1_norm > T(1.0e-6) ? e1_raw / e1_norm : t1
        e2 = cross(k_hat, e1)

        k_vec = k_mag * k_hat
        omega_j = dot(k_vec, v_sw) + v_ph * k_mag
        phase_j = T(2π) * T(r_phase)

        # Peak-weighted envelope around the central wavelength
        u_w = (frac - T(0.5)) / T(0.4)
        w_j = exp(-T(0.5) * u_w * u_w)
        ms_sum += T(0.5) * w_j * w_j * (eps1 * eps1 + eps2 * eps2)

        raw[j] = ForeshockWaveMode{T}(
            k_vec, e1, e2, w_j, eps1, eps2, omega_j, phase_j, inv_k
        )
    end

    norm_fac = ms_sum > zero(T) ? target_amp / sqrt(ms_sum) : zero(T)
    return ntuple(n_modes) do j
        m = raw[j]
        ForeshockWaveMode{T}(
            m.k, m.e1, m.e2, m.amp * norm_fac, m.eps1, m.eps2, m.omega, m.phase, m.inv_k
        )
    end
end

function ForeshockField(;
        bow_shock::AbstractBowShock = ParaboloidBowShock(),
        imf = SA[4.0e-9, -4.0e-9, 0.0],
        v_sw = SA[-1.0, 0.0, 0.0],
        relative_amplitude = 0.5,
        amplitude = nothing,
        wavelength = 2.0,
        n_modes::Int = 8,
        obliquity_deg = 20.0,
        polarization::Symbol = :left,
        ellipticity = 0.85,
        phase_speed_ratio = 0.15,
        beam_speed_ratio = 2.0,
        theta_crit_deg = 45.0,
        theta_width = 0.1,
        edge_width = 0.15,
        decay_length = nothing,
        sheath_transmission = 0.0,
        steepening = 0.0,
        seed::UInt64 = UInt64(0x5f3759df),
    )
    B0_raw = _extract_imf_vec(imf)
    v_raw = _extract_imf_vec(v_sw)
    polarization in (:left, :right, :elliptical) ||
        throw(ArgumentError("polarization must be :left, :right, or :elliptical."))
    n_modes >= 1 || throw(ArgumentError("n_modes must be at least 1."))
    wavelength > 0 || throw(ArgumentError("wavelength must be positive."))
    (zero(steepening) <= steepening < one(steepening)) ||
        throw(ArgumentError("steepening must satisfy 0 <= steepening < 1."))
    (zero(sheath_transmission) <= sheath_transmission <= one(sheath_transmission)) ||
        throw(ArgumentError("sheath_transmission must be in [0, 1]."))
    (theta_width > 0 && edge_width > 0) ||
        throw(ArgumentError("theta_width and edge_width must be positive."))

    BS_T = typeof(bow_shock.standoff)
    amp_in = amplitude === nothing ? relative_amplitude : amplitude
    dec_in = decay_length === nothing ? BS_T(1.2) * bow_shock.standoff : decay_length
    dec_in > 0 || throw(ArgumentError("decay_length must be positive."))

    T = float(
        promote_type(
            BS_T, eltype(B0_raw), eltype(v_raw), typeof(amp_in), typeof(wavelength)
        )
    )
    B0 = SVector{3, T}(B0_raw)
    B_mag = norm(B0)
    B_mag > zero(T) || throw(ArgumentError("IMF magnitude must be positive."))
    v_vec = SVector{3, T}(v_raw)

    b_hat_raw = B0 / B_mag
    b_hat = b_hat_raw[1] < zero(T) ? -b_hat_raw : b_hat_raw

    v_mag = norm(v_vec)
    u_hat = if isinf(beam_speed_ratio) || iszero(v_mag)
        b_hat
    else
        u_eff = T(beam_speed_ratio) * v_mag * b_hat + v_vec
        u_norm = norm(u_eff)
        u_norm > T(1.0e-12) ? u_eff / u_norm : b_hat
    end

    target_amp = amplitude === nothing ? T(relative_amplitude) * B_mag : T(amplitude)
    modes_tup = _build_foreshock_modes(
        T, b_hat, v_vec, target_amp, T(wavelength), n_modes, T(obliquity_deg),
        polarization, T(ellipticity), T(phase_speed_ratio), seed
    )
    modes = SVector{n_modes, ForeshockWaveMode{T}}(modes_tup)
    bs_conv = _convert_bow_shock(T, bow_shock)

    return ForeshockField{n_modes, typeof(bs_conv), T}(
        bs_conv, b_hat, u_hat, modes,
        cos(deg2rad(T(theta_crit_deg))), T(theta_width), T(edge_width),
        T(dec_in), T(sheath_transmission), T(steepening),
    )
end

function _convert_bow_shock(::Type{T}, bs::ParaboloidBowShock) where {T}
    return ParaboloidBowShock{T}(T(bs.standoff), T(bs.curvature), T(bs.thickness))
end
function _convert_bow_shock(::Type{T}, bs::HyperboloidBowShock) where {T}
    return HyperboloidBowShock{T}(
        T(bs.standoff), T(bs.flaring), T(bs.hyperboloid), T(bs.thickness)
    )
end

"""
    ForeshockField(mag::AnalyticalMagnetosphere; imf = nothing, kwargs...)

Construct a [`ForeshockField`](@ref) matched to the bow shock geometry and IMF of `mag`.
"""
function ForeshockField(mag::AnalyticalMagnetosphere; imf = nothing, kwargs...)
    imf_src = if imf !== nothing
        imf
    elseif mag.imf_field isa UniformField
        mag.imf_field
    else
        throw(
            ArgumentError(
                "Pass `imf` explicitly when `mag.imf_field` is not a UniformField."
            )
        )
    end
    return ForeshockField(; bow_shock = bow_shock(mag), imf = imf_src, kwargs...)
end

const _RE_KM = 6371.2
const _RE_M = 6.3712e6

"""
    empirical_foreshock(; pdyn = 2.0, imf = SA[4.0, -4.0, -1.0], v_sw = 400.0,
                        units = :RE_nT, kwargs...)

Construct a [`ForeshockField`](@ref) parameterized by solar wind dynamic pressure
`pdyn` [nPa], `imf` ([nT] for `:RE_nT`, [T] for `:SI`), and solar wind speed `v_sw`
([km/s] for `:RE_nT`, [m/s] for `:SI`), using [`jelinek_bow_shock`](@ref) and
[`ulf_wave_frequency`](@ref).
"""
function empirical_foreshock(;
        pdyn = 2.0, imf = SA[4.0, -4.0, -1.0], v_sw = 400.0, units::Symbol = :RE_nT,
        kwargs...
    )
    B0 = _extract_imf_vec(imf)
    B_mag = norm(B0)
    B_mag > 0 || throw(ArgumentError("IMF magnitude must be positive."))
    if units === :RE_nT
        v_re_s = float(v_sw) / _RE_KM
        f_ulf = ulf_wave_frequency(B_mag)
        lam = v_re_s / f_ulf
        bs = jelinek_bow_shock(; pdyn, length_scale = 1.0)
        return ForeshockField(;
            bow_shock = bs, imf = B0, v_sw = SA[-v_re_s, 0.0, 0.0],
            wavelength = lam, kwargs...
        )
    elseif units === :SI
        f_ulf = ulf_wave_frequency(B_mag * 1.0e9)
        lam = float(v_sw) / f_ulf
        bs = jelinek_bow_shock(; pdyn, length_scale = _RE_M)
        return ForeshockField(;
            bow_shock = bs, imf = B0, v_sw = SA[-float(v_sw), 0.0, 0.0],
            wavelength = lam, kwargs...
        )
    else
        throw(ArgumentError("units must be :RE_nT or :SI."))
    end
end

@inline function _foreshock_envelope_impl(
        fs::ForeshockField, x, y, z, ::Type{FT}
    ) where {FT}
    bs = fs.bow_shock
    d_bs = FT(bs.thickness)
    g, s_conn, cos_theta_bn, w_conn = _bs_connection(
        bs, x, y, z, fs.u_hat, fs.b_hat, FT(fs.edge_width), FT
    )
    w_up_raw = _smooth_step(g, d_bs)
    tau = FT(fs.sheath_transmission)
    w_up = if tau > zero(FT)
        w_up_raw + tau * (one(FT) - w_up_raw) *
            exp(-_smooth_pos(-g, FT(0.05) * d_bs) / (2 * d_bs))
    else
        w_up_raw
    end
    w_theta = _smooth_step(cos_theta_bn - FT(fs.cos_theta_crit), FT(fs.cos_theta_width))
    w_decay = exp(-s_conn / FT(fs.decay_length))
    return w_up * w_conn * w_theta * w_decay
end

@inline function _foreshock_envelope(fs::ForeshockField, r_vec::SVector{3, FT}) where {FT}
    return _foreshock_envelope_impl(fs, r_vec[1], r_vec[2], r_vec[3], FT)
end

@inline function _foreshock_envelope_and_grad(
        fs::ForeshockField, r_vec::SVector{3, FT}
    ) where {FT}
    x = _ValGrad(r_vec[1], SVector{3, FT}(one(FT), zero(FT), zero(FT)))
    y = _ValGrad(r_vec[2], SVector{3, FT}(zero(FT), one(FT), zero(FT)))
    z = _ValGrad(r_vec[3], SVector{3, FT}(zero(FT), zero(FT), one(FT)))
    w = _foreshock_envelope_impl(fs, x, y, z, FT)
    return w.val, w.grad
end

@inline function _eval_waves_A_and_B(
        modes::SVector{N, ForeshockWaveMode{T}}, steepening::T,
        r_vec::SVector{3, FT}, t::FT
    ) where {N, T, FT}
    A = zero(SVector{3, FT})
    B = zero(SVector{3, FT})
    st = FT(steepening)
    @inbounds for j in 1:N
        m = modes[j]
        psi = dot(m.k, r_vec) - FT(m.omega) * t + FT(m.phase)
        s, c = sincos(psi)
        e1 = m.e1
        e2 = m.e2
        amp = FT(m.amp)
        amp_ik = amp * FT(m.inv_k)
        ep1 = FT(m.eps1)
        ep2 = FT(m.eps2)
        A += amp_ik * (ep1 * s * e2 - ep2 * c * e1)
        B += amp * (-ep1 * c * e1 + ep2 * s * e2)
        if st > zero(FT)
            c2 = st / FT(2)
            s2, c2_t = sincos(FT(2) * psi)
            A += (c2 * amp_ik / FT(2)) * (ep1 * s2 * e2 - ep2 * c2_t * e1)
            B += (c2 * amp) * (-ep1 * c2_t * e1 + ep2 * s2 * e2)

            c3 = (st * st) / FT(3)
            s3, c3_t = sincos(FT(3) * psi)
            A += (c3 * amp_ik / FT(3)) * (ep1 * s3 * e2 - ep2 * c3_t * e1)
            B += (c3 * amp) * (-ep1 * c3_t * e1 + ep2 * s3 * e2)
        end
    end
    return A, B
end

@inline function _eval_waves_A(
        modes::SVector{N, ForeshockWaveMode{T}}, steepening::T,
        r_vec::SVector{3, FT}, t::FT
    ) where {N, T, FT}
    A = zero(SVector{3, FT})
    st = FT(steepening)
    @inbounds for j in 1:N
        m = modes[j]
        psi = dot(m.k, r_vec) - FT(m.omega) * t + FT(m.phase)
        s, c = sincos(psi)
        e1 = m.e1
        e2 = m.e2
        amp_ik = FT(m.amp) * FT(m.inv_k)
        ep1 = FT(m.eps1)
        ep2 = FT(m.eps2)
        A += amp_ik * (ep1 * s * e2 - ep2 * c * e1)
        if st > zero(FT)
            c2 = st / FT(2)
            s2, c2_t = sincos(FT(2) * psi)
            A += (c2 * amp_ik / FT(2)) * (ep1 * s2 * e2 - ep2 * c2_t * e1)

            c3 = (st * st) / FT(3)
            s3, c3_t = sincos(FT(3) * psi)
            A += (c3 * amp_ik / FT(3)) * (ep1 * s3 * e2 - ep2 * c3_t * e1)
        end
    end
    return A
end

@inline function (fs::ForeshockField{N, BS, T})(r, t) where {N, BS, T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    FT = promote_type(_promote_float(T, r), float(typeof(t)))
    @inbounds r_vec = SVector{3, FT}(r[1], r[2], r[3])
    w, grad_w = _foreshock_envelope_and_grad(fs, r_vec)
    A_w, B_w = _eval_waves_A_and_B(fs.modes, fs.steepening, r_vec, FT(t))
    return w * B_w + cross(grad_w, A_w)
end

@inline function (fs::ForeshockField{N, BS, T})(r) where {N, BS, T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    FT = _promote_float(T, r)
    @inbounds r_vec = SVector{3, FT}(r[1], r[2], r[3])
    w, grad_w = _foreshock_envelope_and_grad(fs, r_vec)
    A_w, B_w = _eval_waves_A_and_B(fs.modes, fs.steepening, r_vec, zero(FT))
    return w * B_w + cross(grad_w, A_w)
end

@inline function at(
        fs::ForeshockField{N, BS, T}, t, args...; kw...
    ) where {N, BS, T}
    U = float(promote_type(T, typeof(t)))
    tt = U(t)
    new_modes = SVector{N, ForeshockWaveMode{U}}(
        ntuple(N) do j
            m = fs.modes[j]
            ForeshockWaveMode{U}(
                SVector{3, U}(m.k), SVector{3, U}(m.e1), SVector{3, U}(m.e2),
                U(m.amp), U(m.eps1), U(m.eps2),
                zero(U), U(m.phase) - U(m.omega) * tt, U(m.inv_k),
            )
        end
    )
    bs_u = U === T ? fs.bow_shock : _convert_bow_shock(U, fs.bow_shock)
    return ForeshockField{N, typeof(bs_u), U}(
        bs_u, SVector{3, U}(fs.b_hat), SVector{3, U}(fs.u_hat), new_modes,
        U(fs.cos_theta_crit), U(fs.cos_theta_width), U(fs.edge_width),
        U(fs.decay_length), U(fs.sheath_transmission), U(fs.steepening),
    )
end

"""
    KobelFluckigerMagnetosheath{T <: Real} <: AbstractMagneticField

Analytical potential-flow magnetosheath model (Kobel & Flückiger 1994) between
confocal paraboloidal magnetopause and bow shock surfaces.

Evaluated from a smoothly regularized vector potential so `∇⋅B = 0` and
`B = ∇ × A` hold everywhere, including near the parabolic focus.
"""
struct KobelFluckigerMagnetosheath{T <: Real} <: AbstractMagneticField
    B0::SVector{3, T}
    mp_standoff::T
    bs_standoff::T
    C::T
    x_focus::T
    mu_mp2::T
    eps_s::T
end

function KobelFluckigerMagnetosheath(imf, mp_standoff, bs_standoff)
    B0_raw = _extract_imf_vec(imf)
    (mp_standoff > 0 && bs_standoff > mp_standoff) ||
        throw(ArgumentError("Must satisfy 0 < mp_standoff < bs_standoff."))
    T = float(promote_type(eltype(B0_raw), typeof(mp_standoff), typeof(bs_standoff)))
    B0 = SVector{3, T}(B0_raw)
    r_mp = T(mp_standoff)
    r_bs = T(bs_standoff)
    x_focus = r_mp / T(2)
    mu_mp2 = r_mp
    mu_bs2 = T(2) * r_bs - r_mp
    C = mu_bs2 / (mu_bs2 - mu_mp2)
    eps_s = T(1.0e-3) * r_mp
    return KobelFluckigerMagnetosheath{T}(B0, r_mp, r_bs, C, x_focus, mu_mp2, eps_s)
end

@inline function _kf_potential_impl(
        kf::KobelFluckigerMagnetosheath{T}, x, y, z, ::Type{FT}
    ) where {T, FT}
    xt = x - FT(kf.x_focus)
    eps_s = FT(kf.eps_s)
    r_eps = eps_s * FT(0.1)
    r = sqrt(xt * xt + y * y + z * z + r_eps * r_eps)
    s = _smooth_pos(r + xt, eps_s)
    ln_s = log(s / FT(kf.mu_mp2))
    B0x, B0y, B0z = FT(kf.B0[1]), FT(kf.B0[2]), FT(kf.B0[3])
    c1 = FT(0.5) * FT(kf.C)
    c2 = FT(kf.C) * FT(kf.mu_mp2)
    Ax = c1 * (B0y * z - B0z * y) + c2 * ((B0z * y - B0y * z) / s)
    Ay = c1 * (B0z * x - B0x * z) + c2 * (B0z * ln_s + FT(0.5) * B0x * z / s)
    Az = c1 * (B0x * y - B0y * x) + c2 * (-B0y * ln_s - FT(0.5) * B0x * y / s)
    return Ax, Ay, Az
end

@inline function (kf::KobelFluckigerMagnetosheath{T})(r) where {T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    FT = _promote_float(T, r)
    @inbounds begin
        x = _ValGrad(FT(r[1]), SVector{3, FT}(one(FT), zero(FT), zero(FT)))
        y = _ValGrad(FT(r[2]), SVector{3, FT}(zero(FT), one(FT), zero(FT)))
        z = _ValGrad(FT(r[3]), SVector{3, FT}(zero(FT), zero(FT), one(FT)))
    end
    Ax, Ay, Az = _kf_potential_impl(kf, x, y, z, FT)
    return SVector{3, FT}(
        Az.grad[2] - Ay.grad[3],
        Ax.grad[3] - Az.grad[1],
        Ay.grad[1] - Ax.grad[2],
    )
end

"""
    GlobalMagnetosphere{VPBlend, IN, IMF, SH, FS, BS, T} <: AbstractMagneticField

Coupled global magnetosphere, magnetosheath, bow shock, and foreshock model.

Inside the magnetopause (`dist_mp < 0`), the field transitions to `inner_field`
(either an analytical model supporting `vector_potential`, or an empirical model
such as `IGRF + T96` from `GeoCotrans.jl` and `TsyganenkoModels.jl`). Across the
bow shock, the magnetosheath and IMF are always blended through their vector
potentials so `∇⋅B = 0` holds in the sheath, bow shock, and foreshock.

When `VPBlend == true`, the magnetopause transition is also blended via vector
potential (`∇⋅B = 0` everywhere). When `VPBlend == false`, direct `B`-blending is
used across the magnetopause transition layer for empirical inner models that do
not define `vector_potential`.
"""
struct GlobalMagnetosphere{
        VPBlend,
        IN <: AbstractMagneticField,
        IMF <: AbstractMagneticField,
        SH <: AbstractMagneticField,
        FS <: AbstractMagneticField,
        BS <: AbstractBowShock,
        T <: Real,
    } <: AbstractMagneticField
    inner_field::IN
    imf_field::IMF
    sheath_field::SH
    foreshock::FS
    bow_shock::BS
    mp_standoff::T
    mp_curvature::T
    mp_thickness::T
end

function GlobalMagnetosphere(
        inner_field::AbstractMagneticField;
        pdyn = 2.0,
        imf = SA[4.0, -4.0, -2.0],
        v_sw = 400.0,
        units::Symbol = :RE_nT,
        mp_standoff = nothing,
        mp_curvature = nothing,
        mp_thickness = nothing,
        bow_shock = nothing,
        sheath_field = nothing,
        include_foreshock::Bool = true,
        foreshock = nothing,
        potential_blend::Union{Nothing, Bool} = nothing,
        relative_amplitude = 0.5,
        n_modes::Int = 8,
        obliquity_deg = 20.0,
        beam_speed_ratio = 2.0,
        steepening = 0.0,
        sheath_transmission = 0.0,
    )
    units in (:RE_nT, :SI) || throw(ArgumentError("units must be :RE_nT or :SI."))
    length_scale = units === :RE_nT ? 1.0 : _RE_M

    imf_field = imf isa UniformField ? imf : UniformField(_extract_imf_vec(imf))
    B0 = _extract_imf_vec(imf_field)

    r_mp = if mp_standoff === nothing
        bz_nT = units === :RE_nT ? B0[3] : B0[3] * 1.0e9
        shue_magnetopause(; pdyn, bz_imf = bz_nT, length_scale).standoff
    else
        mp_standoff
    end
    r_mp > 0 || throw(ArgumentError("mp_standoff must be positive."))

    rc_mp = mp_curvature === nothing ? r_mp : mp_curvature
    rc_mp > 0 || throw(ArgumentError("mp_curvature must be positive."))

    d_mp = mp_thickness === nothing ? 0.5 * length_scale : mp_thickness
    d_mp > 0 || throw(ArgumentError("mp_thickness must be positive."))

    bs = if bow_shock === nothing
        bs_emp = jelinek_bow_shock(; pdyn, length_scale)
        if bs_emp.standoff <= r_mp
            r_bs = r_mp + 2.5 * length_scale
            ParaboloidBowShock(;
                standoff = r_bs, curvature = 2 * 1.17 * r_bs,
                thickness = bs_emp.thickness,
            )
        else
            bs_emp
        end
    else
        bow_shock
    end
    bs.standoff > r_mp ||
        throw(ArgumentError("bow_shock.standoff must be greater than mp_standoff."))

    sh = if sheath_field === nothing
        KobelFluckigerMagnetosheath(imf_field, r_mp, bs.standoff)
    else
        sheath_field
    end

    fs = if foreshock !== nothing
        foreshock
    elseif include_foreshock
        v_conv = units === :RE_nT ? float(v_sw) / _RE_KM : float(v_sw)
        B_nT = units === :RE_nT ? norm(B0) : norm(B0) * 1.0e9
        lam = v_conv / ulf_wave_frequency(B_nT)
        ForeshockField(;
            bow_shock = bs, imf = imf_field, v_sw = SA[-v_conv, 0.0, 0.0],
            wavelength = lam, relative_amplitude, n_modes, obliquity_deg,
            beam_speed_ratio, steepening, sheath_transmission,
        )
    else
        NullField()
    end

    T = float(promote_type(typeof(r_mp), typeof(rc_mp), typeof(d_mp), typeof(bs.standoff)))
    vp_blend = if potential_blend === nothing
        try
            vector_potential(inner_field, SVector{3, T}(T(r_mp) / T(2), zero(T), zero(T)))
            true
        catch err
            if err isa MethodError || err isa ArgumentError
                false
            else
                rethrow()
            end
        end
    else
        potential_blend
    end

    bs_conv = _convert_bow_shock(T, bs)
    return GlobalMagnetosphere{
        vp_blend, typeof(inner_field), typeof(imf_field), typeof(sh),
        typeof(fs), typeof(bs_conv), T,
    }(inner_field, imf_field, sh, fs, bs_conv, T(r_mp), T(rc_mp), T(d_mp))
end

@inline function _gm_outer_eval(
        gm::GlobalMagnetosphere, r_vec::SVector{3, FT}
    ) where {FT}
    A_imf = vector_potential(gm.imf_field, r_vec)
    B_imf = gm.imf_field(r_vec)
    A_sh = vector_potential(gm.sheath_field, r_vec)
    B_sh = gm.sheath_field(r_vec)
    dist_bs, grad_dist_bs = _bs_dist_and_grad(gm.bow_shock, r_vec)
    w_bs, dw_bs = tanh_weight(dist_bs, FT(gm.bow_shock.thickness))
    grad_w_bs = dw_bs * grad_dist_bs
    A_out = w_bs * A_sh + (one(FT) - w_bs) * A_imf
    B_out = w_bs * B_sh + (one(FT) - w_bs) * B_imf + cross(grad_w_bs, A_sh - A_imf)
    return A_out, B_out
end

@inline function _gm_outer_eval(
        gm::GlobalMagnetosphere, r_vec::SVector{3, FT}, t::FT
    ) where {FT}
    imf_t = at(gm.imf_field, t)
    sh_t = at(gm.sheath_field, t)
    B_imf = imf_t === gm.imf_field ? gm.imf_field(r_vec, t) : imf_t(r_vec)
    A_imf = vector_potential(imf_t, r_vec)
    B_sh = sh_t === gm.sheath_field ? gm.sheath_field(r_vec, t) : sh_t(r_vec)
    A_sh = vector_potential(sh_t, r_vec)
    dist_bs, grad_dist_bs = _bs_dist_and_grad(gm.bow_shock, r_vec)
    w_bs, dw_bs = tanh_weight(dist_bs, FT(gm.bow_shock.thickness))
    grad_w_bs = dw_bs * grad_dist_bs
    A_out = w_bs * A_sh + (one(FT) - w_bs) * A_imf
    B_out = w_bs * B_sh + (one(FT) - w_bs) * B_imf + cross(grad_w_bs, A_sh - A_imf)
    return A_out, B_out
end

@inline function (gm::GlobalMagnetosphere{true, IN, IMF, SH, FS, BS, T})(
        r
    ) where {IN, IMF, SH, FS, BS, T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    FT = _promote_float(T, r)
    @inbounds r_vec = SVector{3, FT}(r[1], r[2], r[3])
    rc = FT(gm.mp_curvature)
    dist_mp = r_vec[1] - FT(gm.mp_standoff) + (r_vec[2]^2 + r_vec[3]^2) / (2 * rc)
    w_mp, dw_mp = tanh_weight(dist_mp, FT(gm.mp_thickness))
    grad_w_mp = dw_mp * SVector{3, FT}(one(FT), r_vec[2] / rc, r_vec[3] / rc)
    B_in = gm.inner_field(r_vec)
    A_in = vector_potential(gm.inner_field, r_vec)
    A_out, B_out = _gm_outer_eval(gm, r_vec)
    return w_mp * B_in + (one(FT) - w_mp) * B_out +
        cross(grad_w_mp, A_in - A_out) + gm.foreshock(r_vec)
end

@inline function (gm::GlobalMagnetosphere{false, IN, IMF, SH, FS, BS, T})(
        r
    ) where {IN, IMF, SH, FS, BS, T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    FT = _promote_float(T, r)
    @inbounds r_vec = SVector{3, FT}(r[1], r[2], r[3])
    rc = FT(gm.mp_curvature)
    dist_mp = r_vec[1] - FT(gm.mp_standoff) + (r_vec[2]^2 + r_vec[3]^2) / (2 * rc)
    w_mp, _ = tanh_weight(dist_mp, FT(gm.mp_thickness))
    B_in = gm.inner_field(r_vec)
    _, B_out = _gm_outer_eval(gm, r_vec)
    return w_mp * B_in + (one(FT) - w_mp) * B_out + gm.foreshock(r_vec)
end

@inline function (gm::GlobalMagnetosphere{true, IN, IMF, SH, FS, BS, T})(
        r, t; kw...
    ) where {IN, IMF, SH, FS, BS, T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    FT = promote_type(_promote_float(T, r), float(typeof(t)))
    @inbounds r_vec = SVector{3, FT}(r[1], r[2], r[3])
    tt = FT(t)
    rc = FT(gm.mp_curvature)
    dist_mp = r_vec[1] - FT(gm.mp_standoff) + (r_vec[2]^2 + r_vec[3]^2) / (2 * rc)
    w_mp, dw_mp = tanh_weight(dist_mp, FT(gm.mp_thickness))
    grad_w_mp = dw_mp * SVector{3, FT}(one(FT), r_vec[2] / rc, r_vec[3] / rc)
    in_t = isempty(kw) ? at(gm.inner_field, tt) : at(gm.inner_field, tt; kw...)
    B_in = in_t === gm.inner_field ?
        (isempty(kw) ? gm.inner_field(r_vec, tt) : gm.inner_field(r_vec, tt; kw...)) :
        in_t(r_vec)
    A_in = vector_potential(in_t, r_vec)
    A_out, B_out = _gm_outer_eval(gm, r_vec, tt)
    return w_mp * B_in + (one(FT) - w_mp) * B_out +
        cross(grad_w_mp, A_in - A_out) + gm.foreshock(r_vec, tt)
end

@inline function (gm::GlobalMagnetosphere{false, IN, IMF, SH, FS, BS, T})(
        r, t; kw...
    ) where {IN, IMF, SH, FS, BS, T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    FT = promote_type(_promote_float(T, r), float(typeof(t)))
    @inbounds r_vec = SVector{3, FT}(r[1], r[2], r[3])
    tt = FT(t)
    rc = FT(gm.mp_curvature)
    dist_mp = r_vec[1] - FT(gm.mp_standoff) + (r_vec[2]^2 + r_vec[3]^2) / (2 * rc)
    w_mp, _ = tanh_weight(dist_mp, FT(gm.mp_thickness))
    in_t = isempty(kw) ? at(gm.inner_field, tt) : at(gm.inner_field, tt; kw...)
    B_in = in_t === gm.inner_field ?
        (isempty(kw) ? gm.inner_field(r_vec, tt) : gm.inner_field(r_vec, tt; kw...)) :
        in_t(r_vec)
    _, B_out = _gm_outer_eval(gm, r_vec, tt)
    return w_mp * B_in + (one(FT) - w_mp) * B_out + gm.foreshock(r_vec, tt)
end

@inline function at(
        gm::GlobalMagnetosphere{VPBlend, IN, IMF, SH, FS, BS, T}, t, args...; kw...
    ) where {VPBlend, IN, IMF, SH, FS, BS, T}
    in_at = isempty(kw) ? at(gm.inner_field, t, args...) :
        at(gm.inner_field, t, args...; kw...)
    imf_at = at(gm.imf_field, t)
    sh_at = at(gm.sheath_field, t)
    fs_at = isempty(kw) ? at(gm.foreshock, t, args...) :
        at(gm.foreshock, t, args...; kw...)
    if in_at === gm.inner_field && imf_at === gm.imf_field &&
            sh_at === gm.sheath_field && fs_at === gm.foreshock
        return gm
    end
    return GlobalMagnetosphere{
        VPBlend, typeof(in_at), typeof(imf_at), typeof(sh_at),
        typeof(fs_at), BS, T,
    }(
        in_at, imf_at, sh_at, fs_at, gm.bow_shock, gm.mp_standoff, gm.mp_curvature,
        gm.mp_thickness
    )
end
