module test_foreshock

using Test
using Magnetostatics
using StaticArrays
using LinearAlgebra

function _zero_alloc(f, r)
    f(r)
    return @allocated f(r)
end

function _zero_alloc_t(f, r, t)
    f(r, t)
    return @allocated f(r, t)
end

function _fd_div(f, r; h = 1.0e-5)
    ex = SVector(h, 0.0, 0.0)
    ey = SVector(0.0, h, 0.0)
    ez = SVector(0.0, 0.0, h)
    return (f(r + ex)[1] - f(r - ex)[1]) / (2h) +
        (f(r + ey)[2] - f(r - ey)[2]) / (2h) +
        (f(r + ez)[3] - f(r - ez)[3]) / (2h)
end

function _fd_curl(f, r; h = 1.0e-5)
    ex = SVector(h, 0.0, 0.0)
    ey = SVector(0.0, h, 0.0)
    ez = SVector(0.0, 0.0, h)
    dfx = (f(r + ex) - f(r - ex)) / (2h)
    dfy = (f(r + ey) - f(r - ey)) / (2h)
    dfz = (f(r + ez) - f(r - ez)) / (2h)
    return SVector(dfy[3] - dfz[2], dfz[1] - dfx[3], dfx[2] - dfy[1])
end

struct _MockEmpiricalField{T <: AbstractFloat} <: AbstractMagneticField
    B0::SVector{3, T}
    frame::Symbol
end

@inline (f::_MockEmpiricalField)(r) = f.B0
@inline (f::_MockEmpiricalField)(r, t) = f.B0
@inline function Magnetostatics.at(
        f::_MockEmpiricalField{T}, t; from::Symbol = :GSM
    ) where {T}
    return _MockEmpiricalField{T}(f.B0 + SVector(T(t), zero(T), zero(T)), from)
end

struct _TimeScaledField{F <: AbstractMagneticField} <: AbstractMagneticField
    base::F
end

@inline (f::_TimeScaledField)(r) = f.base(r)
@inline (f::_TimeScaledField)(r, t) = (1 + 0.1 * t) * f.base(r)
@inline function Magnetostatics.vector_potential(f::_TimeScaledField, r)
    return vector_potential(f.base, r)
end
@inline Magnetostatics.at(f::_TimeScaledField, t, args...) = (1 + 0.1 * t) * f.base

struct _ErrorVPField <: AbstractMagneticField end
@inline (::_ErrorVPField)(r) = SA[0.0, 0.0, 0.0]
function Magnetostatics.vector_potential(::_ErrorVPField, r)
    throw(ErrorException("unexpected vp error"))
end

@testset "Bow shock geometry and empirical scaling" begin
    bs_p = ParaboloidBowShock(; standoff = 13.0, curvature = 24.0, thickness = 0.5)
    @test bs_p.standoff == 13.0
    @test bs_p.curvature == 24.0
    @test bs_p.thickness == 0.5
    @test_throws ArgumentError ParaboloidBowShock(; standoff = 0.0)
    @test_throws ArgumentError ParaboloidBowShock(; curvature = -1.0)
    @test_throws ArgumentError ParaboloidBowShock(; thickness = 0.0)

    bs_h = HyperboloidBowShock(;
        standoff = 13.0, flaring = 0.35, hyperboloid = 4.0, thickness = 0.5
    )
    @test bs_h.flaring == 0.35
    @test_throws ArgumentError HyperboloidBowShock(; flaring = 0.0)

    mag = AnalyticalMagnetosphere(;
        bs_standoff = 14.0, bs_flaring = 0.08, bs_hyperboloid = 2.5, bs_thickness = 0.6
    )
    bs_mag = bow_shock(mag)
    @test bs_mag isa HyperboloidBowShock
    @test bs_mag.standoff == 14.0
    @test bs_mag.flaring == 0.08
    @test bs_mag.hyperboloid == 2.5
    @test bs_mag.thickness == 0.6

    bs_jel = jelinek_bow_shock(; pdyn = 2.0)
    @test bs_jel isa ParaboloidBowShock
    @test 12.0 < bs_jel.standoff < 15.0
    @test bs_jel.curvature ≈ 2 * 1.17 * bs_jel.standoff
    bs_jel_si = jelinek_bow_shock(; pdyn = 2.0, length_scale = 6.3712e6)
    @test bs_jel_si.standoff ≈ bs_jel.standoff * 6.3712e6
    @test_throws ArgumentError jelinek_bow_shock(; pdyn = 0.0)

    mp = shue_magnetopause(; pdyn = 2.0, bz_imf = -2.0)
    @test 8.5 < mp.standoff < 12.0
    @test mp.alpha > 0.5
    @test_throws ArgumentError shue_magnetopause(; pdyn = -1.0)

    @test ulf_wave_frequency(5.0) ≈ 0.038
end

@testset "ForeshockField physics and dispatch" begin
    bs = ParaboloidBowShock(; standoff = 13.0, curvature = 24.0, thickness = 0.5)
    imf = SA[4.0, -4.0, 0.0] # 45° Parker-spiral IMF in [nT]

    # Quasi-parallel (y < 0, dawn) vs quasi-perpendicular (y > 0, dusk)
    fs = ForeshockField(;
        bow_shock = bs, imf = imf, v_sw = SA[-0.06, 0.0, 0.0],
        wavelength = 2.0, relative_amplitude = 0.5, n_modes = 8,
    )
    rms_qpar = sqrt(
        sum(abs2(norm(fs(SA[15.0, -12.0 + 0.3 * i, 0.0]))) for i in 0:10) / 11
    )
    rms_qperp = sqrt(
        sum(abs2(norm(fs(SA[15.0, 6.0 + 0.3 * i, 0.0]))) for i in 0:10) / 11
    )
    @test rms_qpar > 0.5
    @test rms_qperp < 0.05 * rms_qpar

    # Vanishes downstream in magnetosheath when sheath_transmission == 0
    @test norm(fs(SA[8.0, -4.0, 0.0])) < 1.0e-4 * rms_qpar

    # E x B sweep-back: finite beam_speed_ratio sweeps edge downstream (toward -y)
    # relative to tangent IMF (beam_speed_ratio = Inf)
    fs_inf = ForeshockField(;
        bow_shock = bs, imf = imf, v_sw = SA[-0.06, 0.0, 0.0],
        wavelength = 2.0, relative_amplitude = 0.5, beam_speed_ratio = Inf,
    )
    @test fs.u_hat != fs_inf.u_hat
    @test abs(fs.u_hat[2]) > abs(fs_inf.u_hat[2])

    # Radial IMF: nonsingular, axisymmetric envelope, decays upstream
    fs_rad = ForeshockField(;
        bow_shock = bs, imf = SA[5.0, 0.0, 0.0], v_sw = SA[-0.06, 0.0, 0.0],
        wavelength = 2.0, relative_amplitude = 0.5, n_modes = 4,
    )
    b_near = norm(fs_rad(SA[15.0, 0.0, 0.0]))
    b_far = norm(fs_rad(SA[60.0, 0.0, 0.0]))
    @test isfinite(b_near) && isfinite(b_far)
    @test b_near > 0.1
    @test b_far < 0.1 * b_near

    # Perpendicular IMF: suppressed at subsolar nose
    fs_perp = ForeshockField(;
        bow_shock = bs, imf = SA[0.0, 0.0, -5.0], v_sw = SA[-0.06, 0.0, 0.0],
        wavelength = 2.0, relative_amplitude = 0.5, n_modes = 4,
    )
    @test norm(fs_perp(SA[15.0, 0.0, 0.0])) < 0.15

    # Single-mode time-dependent advection and at(fs, t) consistency
    fs_1 = ForeshockField(;
        bow_shock = bs, imf = SA[5.0, 0.0, 0.0], v_sw = SA[-1.0, 0.0, 0.0],
        wavelength = 4.0, amplitude = 2.0, n_modes = 1, obliquity_deg = 0.0,
        phase_speed_ratio = 0.0, decay_length = 1.0e6,
    )
    r_adv = SA[20.0, 0.0, 0.0]
    t_adv = 1.3
    bound_fs = Magnetostatics.at(fs_1, t_adv)
    @test bound_fs(r_adv) ≈ fs_1(r_adv, t_adv) rtol = 1.0e-12
    @test _fd_curl(p -> vector_potential(bound_fs, p), r_adv) ≈
        bound_fs(r_adv) rtol = 1.0e-5
    # Verify earthward convection: psi(x, t) = k*(x - v_x*t) = k*(x + t)
    # So fs_1(r + (-1, 0, 0)*dt, dt) matches wave phase at (r, 0)
    k1 = fs_1.modes[1].k
    @test isapprox(fs_1.modes[1].omega, dot(k1, SA[-1.0, 0.0, 0.0]); rtol = 1.0e-12)
    @test fs_1.modes[1].omega < 0

    # Shocklet steepening & sheath transmission
    fs_steep = ForeshockField(;
        bow_shock = bs, imf = imf, v_sw = SA[-0.06, 0.0, 0.0],
        wavelength = 2.0, relative_amplitude = 0.5, steepening = 0.35,
    )
    r_up = SA[15.0, -5.0, 0.3]
    @test _fd_curl(p -> vector_potential(fs_steep, p), r_up) ≈
        fs_steep(r_up) rtol = 1.0e-5
    @test abs(_fd_div(fs_steep, r_up)) < 1.0e-5

    fs_trans = ForeshockField(;
        bow_shock = bs, imf = imf, v_sw = SA[-0.06, 0.0, 0.0],
        wavelength = 2.0, relative_amplitude = 0.5, sheath_transmission = 0.3,
    )
    @test norm(fs_trans(SA[11.0, -4.0, 0.0])) > 10 * norm(fs(SA[11.0, -4.0, 0.0]))
    @test norm(fs_trans(SA[4.0, -4.0, 0.0])) < 1.0e-3

    # HyperboloidBowShock in all three a_h regimes (a_h > 0, a_h < 0, a_h ≈ 0)
    for (flaring, imf_h, r_h) in (
            (0.04, SA[4.0, -4.0, 0.0], SA[16.0, -4.0, 0.2]),    # a_h > 0
            (2.0, SA[4.0, -6.0, 0.0], SA[16.0, -6.0, 0.2]),     # a_h < 0
            (1.0, SA[1.0, -1.0, 0.0], SA[16.0, -5.0, 0.2]),     # a_h ≈ 0
        )
        bs_reg = HyperboloidBowShock(;
            standoff = 13.0, flaring = flaring, hyperboloid = 3.0, thickness = 0.5
        )
        fs_reg = ForeshockField(;
            bow_shock = bs_reg, imf = imf_h, v_sw = SA[-0.01, 0.0, 0.0],
            beam_speed_ratio = Inf, wavelength = 2.0, relative_amplitude = 0.5,
        )
        b_reg = fs_reg(r_h)
        @test all(isfinite, b_reg)
        @test _fd_curl(p -> vector_potential(fs_reg, p), r_h) ≈ b_reg rtol = 1.0e-5
    end

    # ForeshockField(mag::AnalyticalMagnetosphere) & composition at()
    mag = AnalyticalMagnetosphere(;
        intrinsic_dipole = Dipole(SA[0.0, 0.0, -3.1e4]),
        imf_field = UniformField(SA[4.0, -4.0, -1.0]),
        has_shock = true,
    )
    fs_mag = ForeshockField(mag; relative_amplitude = 0.4, wavelength = 2.0)
    comp = mag + fs_mag
    @test Magnetostatics.at(comp, 0.7)(r_up) ≈ comp(r_up, 0.7) rtol = 1.0e-12
    mag_null = AnalyticalMagnetosphere()
    @test_throws ArgumentError ForeshockField(mag_null)

    # empirical_foreshock in :RE_nT and :SI
    fs_re = empirical_foreshock(; pdyn = 2.0, imf = SA[4.0, -4.0, -1.0], units = :RE_nT)
    fs_si = empirical_foreshock(;
        pdyn = 2.0, imf = SA[4.0e-9, -4.0e-9, -1.0e-9], v_sw = 4.0e5, units = :SI
    )
    @test all(isfinite, fs_re(SA[15.0, -4.0, 0.0]))
    @test all(isfinite, fs_si(SA[15.0 * 6.3712e6, -4.0 * 6.3712e6, 0.0]))
    @test_throws ArgumentError empirical_foreshock(; units = :CGS)

    # Zero allocations, Float32 preservation, and input dispatch
    @test _zero_alloc(fs, r_up) == 0
    @test _zero_alloc_t(fs, r_up, 0.5) == 0
    @test fs(r_up) ≈ fs(Tuple(r_up)) ≈ fs(Vector(r_up)) ≈ fs(r_up[1], r_up[2], r_up[3])

    bs32 = ParaboloidBowShock(; standoff = 13.0f0, curvature = 24.0f0, thickness = 0.5f0)
    fs32 = ForeshockField(;
        bow_shock = bs32, imf = SA[4.0f0, -4.0f0, 0.0f0],
        v_sw = SA[-0.06f0, 0.0f0, 0.0f0], wavelength = 2.0f0,
        relative_amplitude = 0.5f0,
    )
    b32 = fs32(SA[15.0f0, -5.0f0, 0.2f0])
    @test eltype(b32) === Float32
    @test all(isfinite, b32)

    # Trailing positional & keyword context forwarded through at()
    @test Magnetostatics.at(comp, 1.2, :GSM)(r_up) ≈ comp(r_up, 1.2) rtol = 1.0e-12
    @test !(Magnetostatics.at(comp, 1.2, :GSM)(r_up) ≈ comp(r_up, 0.0))
    @test Magnetostatics.at(fs, 1.2, :GSM; extra = true)(r_up) ≈ fs(r_up, 1.2) rtol = 1.0e-12

    # Tuple inputs, polarizations, zero solar wind, explicit imf override
    fs_tup = ForeshockField(;
        bow_shock = bs, imf = (4.0, -4.0, 0.0), v_sw = (-0.06, 0.0, 0.0),
        wavelength = 2.0, polarization = :right,
    )
    @test all(isfinite, fs_tup(r_up))
    fs_ell = ForeshockField(;
        bow_shock = bs, imf = SA[4.0, -4.0, 0.0], v_sw = SA[0.0, 0.0, 0.0],
        wavelength = 2.0, polarization = :elliptical,
    )
    @test fs_ell.u_hat == fs_ell.b_hat
    fs_ovr = ForeshockField(mag; imf = SA[4.0, -4.0, 0.0], wavelength = 2.0)
    @test fs_ovr.b_hat ≈ normalize(SA[4.0, -4.0, 0.0])

    # Validation and short-input errors
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, imf = [1.0, 2.0])
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, imf = (1.0, 2.0))
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, imf = SA[0.0, 0.0, 0.0])
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, polarization = :invalid)
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, n_modes = 0)
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, wavelength = 0.0)
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, steepening = 1.0)
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, sheath_transmission = 1.5)
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, theta_width = 0.0)
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, edge_width = 0.0)
    @test_throws ArgumentError ForeshockField(; bow_shock = bs, decay_length = 0.0)
    @test_throws ArgumentError fs(SA[1.0, 2.0])
    @test_throws ArgumentError fs(SA[1.0, 2.0], 0.5)
end

@testset "KobelFluckigerMagnetosheath" begin
    r_mp, r_bs = 10.0, 14.0
    imf = SA[2.0, 3.0, -5.0]
    kf = KobelFluckigerMagnetosheath(imf, r_mp, r_bs)
    @test_throws ArgumentError KobelFluckigerMagnetosheath(imf, 14.0, 10.0)

    # Subsolar nose pile-up: Bx ≈ 0, B_perp ≈ 2 * C * B0_perp
    b_nose = kf(SA[r_mp, 0.0, 0.0])
    @test abs(b_nose[1]) < 1.0e-3 * norm(b_nose)
    @test b_nose[2] ≈ 2 * kf.C * imf[2] rtol = 1.0e-4
    @test b_nose[3] ≈ 2 * kf.C * imf[3] rtol = 1.0e-4

    # Normal field vanishes on magnetopause paraboloid
    for (y, z) in ((0.0, 0.0), (4.0, 2.0), (-5.0, 3.0))
        x = r_mp - (y^2 + z^2) / (2 * r_mp)
        n = normalize(SA[1.0, y / r_mp, z / r_mp])
        @test abs(dot(kf(SA[x, y, z]), n)) < 1.0e-3 * norm(kf(SA[x, y, z]))
    end

    # Normal field matches IMF on confocal bow shock paraboloid
    mu_bs2 = 2 * r_bs - r_mp
    for (y, z) in ((0.0, 0.0), (4.0, -3.0), (-6.0, 2.0))
        x = r_bs - (y^2 + z^2) / (2 * mu_bs2)
        n = normalize(SA[1.0, y / mu_bs2, z / mu_bs2])
        @test dot(kf(SA[x, y, z]), n) ≈ dot(imf, n) rtol = 1.0e-3 atol = 1.0e-4
    end

    # Curl-free inside sheath and finite at focus / origin
    r_sh = SA[12.0, 3.0, -2.0]
    @test norm(_fd_curl(kf, r_sh)) < 1.0e-3
    @test all(isfinite, kf(SA[r_mp / 2, 0.0, 0.0]))
    @test all(isfinite, kf(SA[0.0, 0.0, 0.0]))
    @test _zero_alloc(kf, r_sh) == 0
    @test_throws ArgumentError kf(SA[1.0, 2.0])
end

@testset "GlobalMagnetosphere" begin
    dip = Dipole(SA[0.0, 0.0, -3.1e4])
    imf = SA[4.0, -4.0, -2.0]

    # Analytical inner field -> VPBlend == true
    gm_vp = GlobalMagnetosphere(dip; pdyn = 2.0, imf = imf, v_sw = 400.0)
    @test gm_vp isa GlobalMagnetosphere{true}

    r_in = SA[2.0, 0.0, 0.0]
    r_up = SA[20.0, -8.0, 0.0]
    @test gm_vp(r_in) ≈ dip(r_in) rtol = 1.0e-4
    @test gm_vp(r_up) ≈ imf + gm_vp.foreshock(r_up) rtol = 1.0e-3
    @test _fd_curl(p -> vector_potential(gm_vp, p), r_up) ≈ gm_vp(r_up) rtol = 1.0e-5
    @test _zero_alloc(gm_vp, r_up) == 0
    @test _zero_alloc_t(gm_vp, r_up, 1.5) == 0

    # Mock empirical inner field lacking vector_potential -> VPBlend == false
    mock = _MockEmpiricalField(SA[10.0, 20.0, 30.0], :GEO)
    gm_emp = GlobalMagnetosphere(mock; pdyn = 2.0, imf = imf, v_sw = 400.0)
    @test gm_emp isa GlobalMagnetosphere{false}
    @test gm_emp(r_in) ≈ mock(r_in) rtol = 1.0e-4
    @test gm_emp(r_up) ≈ imf + gm_emp.foreshock(r_up) rtol = 1.0e-3
    @test abs(_fd_div(gm_emp, r_up)) < 1.0e-4
    @test_throws ArgumentError vector_potential(gm_emp, r_in)

    # Keyword forwarding through at()
    gm_bound = Magnetostatics.at(gm_emp, 2.5; from = :GSM)
    @test gm_bound.inner_field.frame === :GSM
    @test gm_bound.inner_field.B0 ≈ SA[12.5, 20.0, 30.0]
    @test gm_bound(r_up) ≈ gm_emp(r_up, 2.5) rtol = 1.0e-3

    # SI units check
    gm_si = GlobalMagnetosphere(
        Dipole(SA[0.0, 0.0, -8.0e22]);
        pdyn = 2.0, imf = SA[4.0e-9, -4.0e-9, -2.0e-9], v_sw = 4.0e5, units = :SI,
    )
    @test gm_si.mp_standoff > 1.0e7
    @test all(isfinite, gm_si(SA[18.0 * 6.3712e6, -6.0 * 6.3712e6, 0.0]))

    # Unit-invariant Kobel-Fluckiger gauge between :RE_nT and :SI at transitions
    re_m = 6.3712e6
    gm_re_s = GlobalMagnetosphere(
        Dipole(SA[0.0, 0.0, -3.1e4]; k = 1.0);
        pdyn = 2.0, imf = SA[4.0, -4.0, -2.0], v_sw = 400.0,
        units = :RE_nT, include_foreshock = false,
    )
    gm_si_s = GlobalMagnetosphere(
        Dipole(SA[0.0, 0.0, -3.1e4 * 1.0e-9 * re_m^3]; k = 1.0);
        pdyn = 2.0, imf = SA[4.0e-9, -4.0e-9, -2.0e-9], v_sw = 4.0e5,
        units = :SI, include_foreshock = false,
    )
    for r_chk in (
            SA[gm_re_s.mp_standoff, 2.0, 0.5],
            SA[11.8, -2.0, 0.5],
            SA[gm_re_s.bow_shock.standoff, -2.0, 0.5],
            SA[16.0, -8.0, 0.5],
        )
        @test gm_si_s(re_m * r_chk) ≈ 1.0e-9 * gm_re_s(r_chk) rtol = 1.0e-6
    end
    @test Magnetostatics.at(gm_re_s, 1.0) === gm_re_s

    # Time-consistent inner & sheath potentials across both transitions
    kf_td = KobelFluckigerMagnetosheath(imf, 10.0, 14.0)
    gm_td = GlobalMagnetosphere(
        _TimeScaledField(dip);
        mp_standoff = 10.0, mp_curvature = 10.0, mp_thickness = 0.5,
        bow_shock = ParaboloidBowShock(; standoff = 14.0, curvature = 18.0, thickness = 0.5),
        sheath_field = _TimeScaledField(kf_td),
        imf = imf,
        foreshock = NullField(),
        potential_blend = true,
    )
    t_td = 1.7
    gm_td_t = Magnetostatics.at(gm_td, t_td)
    for r_tr in (SA[10.0, 2.0, 0.5], SA[14.0, -2.0, 0.5])
        @test gm_td(r_tr, t_td) ≈ gm_td_t(r_tr) rtol = 1.0e-12
        @test abs(_fd_div(p -> gm_td(p, t_td), r_tr)) < 1.0e-4 * max(1.0, norm(gm_td(r_tr, t_td)))
    end

    # Explicit overrides: mp_standoff >= empirical bs_standoff, hyperboloid bs, errors
    gm_exp = GlobalMagnetosphere(
        dip;
        pdyn = 2.0, imf = imf, mp_standoff = 15.0, mp_curvature = 16.0, mp_thickness = 0.6,
        potential_blend = false,
    )
    @test gm_exp isa GlobalMagnetosphere{false}
    @test gm_exp.bow_shock.standoff > 15.0

    gm_hyp = GlobalMagnetosphere(
        dip;
        imf = imf, mp_standoff = 10.0,
        bow_shock = HyperboloidBowShock(;
            standoff = 13.5, flaring = 0.35, hyperboloid = 4.0, thickness = 0.5
        ),
        include_foreshock = false,
    )
    @test all(isfinite, gm_hyp(SA[13.5, 2.0, 1.0]))

    @test_throws ArgumentError GlobalMagnetosphere(dip; units = :CGS)
    @test_throws ArgumentError GlobalMagnetosphere(dip; mp_standoff = -1.0)
    @test_throws ArgumentError GlobalMagnetosphere(
        dip; mp_standoff = 15.0, bow_shock = ParaboloidBowShock(; standoff = 14.0)
    )
    @test_throws ErrorException GlobalMagnetosphere(_ErrorVPField(); mp_standoff = 10.0)
    @test_throws ArgumentError gm_vp(SA[1.0, 2.0])
    @test_throws ArgumentError gm_vp(SA[1.0, 2.0], 0.5)
    @test_throws ArgumentError gm_emp(SA[1.0, 2.0])
    @test_throws ArgumentError gm_emp(SA[1.0, 2.0], 0.5)
end

end # module test_foreshock
