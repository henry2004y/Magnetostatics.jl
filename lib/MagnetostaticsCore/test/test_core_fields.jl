module test_core_fields

using LinearAlgebra: cross, dot, norm
using MagnetostaticsCore
using StaticArrays: @SMatrix, SVector
using Test

function finite_diff_curl(f, r; h::Float64 = 1.0e-6)
    ex = SVector(h, 0.0, 0.0)
    ey = SVector(0.0, h, 0.0)
    ez = SVector(0.0, 0.0, h)
    dA_dx = (f(r + ex) - f(r - ex)) / (2 * h)
    dA_dy = (f(r + ey) - f(r - ey)) / (2 * h)
    dA_dz = (f(r + ez) - f(r - ez)) / (2 * h)
    return SVector(
        dA_dy[3] - dA_dz[2],
        dA_dz[1] - dA_dx[3],
        dA_dx[2] - dA_dy[1]
    )
end

function _zero_alloc_eval(field, r)
    field(r)
    return @allocated field(r)
end

function _zero_alloc_eval_xyz(field, x, y, z)
    field(x, y, z)
    return @allocated field(x, y, z)
end

function _zero_alloc_ws(ws, field, r)
    evaluate!(ws, field, r)
    return @allocated evaluate!(ws, field, r)
end

function _zero_alloc_eval2(field, r, t)
    field(r, t)
    return @allocated field(r, t)
end

function _zero_alloc_at(field, t)
    MagnetostaticsCore.at(field, t)
    return @allocated MagnetostaticsCore.at(field, t)
end

struct _MockBoundField{T <: AbstractFloat} <: AbstractMagneticField
    val::SVector{3, T}
end

@inline (_f::_MockBoundField)(r) = _f.val

struct _MockTDField{T <: AbstractFloat} <: AbstractMagneticField
    scale::T
end

@inline function (f::_MockTDField{T})(r, t = nothing; frame::Symbol = :CART) where {T}
    FT = float(promote_type(T, eltype(r)))
    tf = t === nothing ? one(FT) : FT(t)
    shift = frame === :GSM ? FT(10) : zero(FT)
    return SVector{3, FT}(FT(f.scale) * tf + shift, FT(r[2]), FT(r[3]))
end

function MagnetostaticsCore.at(
        f::_MockTDField{T}, t, frame::Symbol = :CART; scale::Real = one(T)
    ) where {T}
    FT = float(promote_type(T, typeof(scale)))
    val = SVector{3, FT}(
        FT(f.scale) * FT(t) * FT(scale) + (frame === :GSM ? FT(10) : zero(FT)),
        zero(FT), zero(FT)
    )
    return _MockBoundField{FT}(val)
end

@testset "Dependencies remain lightweight" begin
    proj = joinpath(@__DIR__, "..", "Project.toml")
    txt = read(proj, String)
    @test !occursin("FFTW", txt)
    @test !occursin("LinearSolve", txt)
    @test !occursin("SparseArrays", txt)
    @test !occursin("SpecialFunctions", txt)
end

@testset "NullField, UniformField, and composition" begin
    nf = NullField()
    r = SVector(0.3, -0.4, 0.5)
    @test nf(r) == SVector(0.0, 0.0, 0.0)
    @test vector_potential(nf, r) == SVector(0.0, 0.0, 0.0)
    B0, A0 = field_and_potential(nf, r)
    @test B0 == SVector(0.0, 0.0, 0.0)
    @test A0 == SVector(0.0, 0.0, 0.0)

    uf = UniformField([1.0, -2.0, 3.0])
    @test uf(r) == SVector(1.0, -2.0, 3.0)
    @test uf(r[1], r[2], r[3]) == SVector(1.0, -2.0, 3.0)
    @test finite_diff_curl(x -> vector_potential(uf, x), r) ≈ uf(r) atol = 1.0e-9

    uf2 = UniformField([0.0, 1.0, -1.0])
    cf = uf + 2.0 * uf2 - uf2
    @test cf(r) ≈ uf(r) + uf2(r)
    @test vector_potential(cf, r) ≈ vector_potential(uf, r) + vector_potential(uf2, r)

    rot_mat = @SMatrix [
        0.0 -1.0 0.0;
        1.0 0.0 0.0;
        0.0 0.0 1.0
    ]
    tf = rotate_field(translate_field(uf, SVector(1.0, 0.0, 0.0)), rot_mat)
    @test tf(r) ≈ SVector(2.0, 1.0, 3.0)
    @test finite_diff_curl(x -> vector_potential(tf, x), r) ≈ tf(r) atol = 1.0e-9

    uf32 = UniformField(SVector(1.0f0, -2.0f0, 3.0f0))
    r32 = SVector(0.3f0, -0.4f0, 0.5f0)
    rot32 = Float32.(rot_mat)
    @test eltype(TransformedField(uf32, SVector(1.0f0, 0.0f0, 0.0f0))(r32)) === Float32
    @test eltype(rotate_field(uf32, rot32)(r32)) === Float32
end

@testset "Dipole and LineDipole2D" begin
    d = Dipole([0.0, 0.0, 1.0]; center = [0.1, -0.2, 0.0], r_min = 0.25, k = 1.0)
    r_far = SVector(1.5, 0.4, -0.3)
    B, A = field_and_potential(d, r_far)
    @test B ≈ d(r_far)
    @test A ≈ vector_potential(d, r_far)
    @test finite_diff_curl(x -> vector_potential(d, x), r_far) ≈ B atol = 1.0e-9
    @test current_density(d, r_far) == SVector(0.0, 0.0, 0.0)

    # Inside softening radius r_min = 0.25: bounded field at center
    @test norm(d(SVector(0.1, -0.2, 0.0))) < 100.0
    r_in = SVector(0.12, -0.18, 0.05)
    @test norm(d(r_in)) == norm(field_and_potential(d, r_in)[1])

    ld = LineDipole2D([0.0, 1.5], [0.2, -0.1]; r_min = 0.2, k = 1.0)
    r2d = SVector(1.2, 0.7, 0.3)
    B2, A2 = field_and_potential(ld, r2d)
    @test B2 ≈ ld(r2d)
    @test A2 ≈ vector_potential(ld, r2d)
    @test B2[3] == 0.0
    @test finite_diff_curl(x -> vector_potential(ld, x), r2d) ≈ B2 atol = 1.0e-9
    @test current_density(ld, r2d) == SVector(0.0, 0.0, 0.0)
    dr = zeros(3)
    dr .= ld(r2d)
    @test dr ≈ Vector(B2)
    @test_throws ArgumentError ld(dr, r2d)
end

@testset "InfiniteWire, WireSegment, CurrentLoopAnalytic, ToroidalField" begin
    r = SVector(0.8, -0.5, 0.4)

    # InfiniteWire with Plummer core and k = 1.0
    w_core = InfiniteWire(
        2.5, 0.0, [0.1, 0.2, 0.0], [0.0, 0.0, 1.0];
        core_radius = 0.2, k = 1.0
    )
    Bw, Aw = field_and_potential(w_core, r)
    @test Bw ≈ w_core(r)
    @test Aw ≈ vector_potential(w_core, r)
    @test finite_diff_curl(x -> vector_potential(w_core, x), r) ≈ Bw atol = 1.0e-9
    @test current_density(w_core, SVector(0.1, 0.2, 0.0)) == SVector(0.0, 0.0, 0.0)

    # WireSegment with Plummer core
    seg = WireSegment(
        [0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 3.0;
        core_radius = 0.15, k = 1.0
    )
    Bs, As = field_and_potential(seg, r)
    @test Bs ≈ seg(r)
    @test As ≈ vector_potential(seg, r)
    @test finite_diff_curl(x -> vector_potential(seg, x), r) ≈ Bs atol = 1.0e-9
    @test current_density(seg, r) == SVector(0.0, 0.0, 0.0)

    # CurrentLoopAnalytic with Plummer core and k = 1.0
    lp = CurrentLoop(1.0, 2.0, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0])
    la_soft = CurrentLoopAnalytic(lp; core_radius = 0.1, k = 1.0)
    Bl, Al = field_and_potential(la_soft, r)
    @test Bl ≈ la_soft(r)
    @test Al ≈ vector_potential(la_soft, r)
    @test finite_diff_curl(x -> vector_potential(la_soft, x), r) ≈ Bl atol = 1.0e-8
    @test finite_diff_curl(
        x -> vector_potential(CurrentLoopAnalytic(lp), x), r
    ) ≈ getB_loop(r, lp) atol = 1.0e-12

    # Near-axis CurrentLoopAnalytic stays finite
    @test all(isfinite, la_soft(SVector(0.0, 0.0, 0.5)))

    # ToroidalField with Plummer core
    tf = ToroidalField(1.8; center = [0.1, -0.1, 0.0], core_radius = 0.25)
    Bt, At = field_and_potential(tf, r)
    @test Bt ≈ tf(r)
    @test At ≈ vector_potential(tf, r)
    @test finite_diff_curl(x -> vector_potential(tf, x), r) ≈ Bt atol = 1.0e-9
end

@testset "SphericalHarmonicField and Workspace" begin
    # Monopole degree 0 (nmax = 1)
    sh0 = SphericalHarmonicField(fill(2.0, 1, 1), zeros(1, 1), 1.5)
    r_mono = SVector(2.0, -1.0, 1.5)
    @test sh0(r_mono) ≈ 2.0 * (1.5^2 / norm(r_mono)^3) * r_mono rtol = 1.0e-13

    # Tilted 3D dipole (degree 1) matches Dipole outside, inside r_ref, and at poles
    g1 = zeros(2, 2)
    h1 = zeros(2, 2)
    g1[2, 1] = 1.0
    g1[2, 2] = 0.3
    h1[2, 2] = -0.2
    d_tilt = Dipole([0.3, -0.2, 1.0]; k = 1.0)
    sh1 = SphericalHarmonicField(g1, h1, 1.0)
    r_out = SVector(1.4, -0.7, 0.9)
    r_in = SVector(0.3, -0.2, 0.36)
    @test sh1(r_out) ≈ d_tilt(r_out) rtol = 1.0e-13
    @test sh1(SVector(0.0, 0.0, 2.0)) ≈ d_tilt(SVector(0.0, 0.0, 2.0)) rtol = 1.0e-13
    @test sh1(SVector(0.0, 0.0, -2.0)) ≈ d_tilt(SVector(0.0, 0.0, -2.0)) rtol = 1.0e-13
    @test sh1(r_in) ≈ d_tilt(r_in) rtol = 1.0e-13
    @test sh1(SVector(0.0, 0.0, 0.0)) == SVector(0.0, 0.0, 0.0)

    # Higher degrees (even and odd), scalar vs SIMD parity, and workspace compatibility
    g = zeros(14, 14)
    h = zeros(14, 14)
    for l in 1:13, m in 0:l
        g[l + 1, m + 1] = 0.05 * cos(0.7 * l + 0.3 * m)
        m > 0 && (h[l + 1, m + 1] = 0.04 * sin(0.5 * l - 0.9 * m))
    end
    r_ref = 1.0
    sh2 = SphericalHarmonicField(g, h, r_ref; center = [0.2, -0.1, 0.05])
    sh_even = SphericalHarmonicField(
        g[1:13, 1:13], h[1:13, 1:13], r_ref; center = [0.2, -0.1, 0.05]
    )
    ws = SphericalHarmonicWorkspace(sh2.nmax)
    @test evaluate!(ws, sh2, r_out) ≈ sh2(r_out) rtol = 1.0e-14
    @test MagnetostaticsCore._eval_sh_scalar(sh2, r_out, Float64) ≈
        sh2(r_out) rtol = 1.0e-13
    @test MagnetostaticsCore._eval_sh_scalar(sh_even, r_out, Float64) ≈
        sh_even(r_out) rtol = 1.0e-13
    @test_throws ArgumentError evaluate!(SphericalHarmonicWorkspace(2), sh2, r_out)

    # Scalar-vs-SIMD parity inside r_ref and r_ref-rescaling invariance
    r_in2 = SVector(0.4, 0.1, 0.1)
    @test all(isfinite, sh2(r_in2))
    @test MagnetostaticsCore._eval_sh_scalar(sh2, r_in2, Float64) ≈
        sh2(r_in2) rtol = 1.0e-12
    r_ref2 = 2.0 * r_ref
    g_s = [g[l + 1, m + 1] * (r_ref / r_ref2)^(l + 2) for l in 0:4, m in 0:4]
    h_s = [h[l + 1, m + 1] * (r_ref / r_ref2)^(l + 2) for l in 0:4, m in 0:4]
    sh_orig = SphericalHarmonicField(g[1:5, 1:5], h[1:5, 1:5], r_ref)
    sh_scaled = SphericalHarmonicField(g_s, h_s, r_ref2)
    @test sh_scaled(SVector(2.3, -1.1, 0.8)) ≈
        sh_orig(SVector(2.3, -1.1, 0.8)) rtol = 1.0e-13
    @test sh_scaled(r_in) ≈ sh_orig(r_in) rtol = 1.0e-13

    # Zero-allocation checks (Float64 SIMD + Float32 scalar)
    @test _zero_alloc_eval(sh2, r_out) == 0
    @test _zero_alloc_eval_xyz(sh2, r_out[1], r_out[2], r_out[3]) == 0
    @test _zero_alloc_ws(ws, sh2, r_out) == 0
    sh32 = SphericalHarmonicField(
        Float32.(g), Float32.(h), Float32(r_ref); center = Float32[0.2, -0.1, 0.05]
    )
    r32 = SVector(1.4f0, -0.7f0, 0.9f0)
    @test eltype(sh32(r32)) === Float32
    @test sh32(r32) ≈ Float32.(sh2(r_out)) rtol = 1.0e-5
    @test _zero_alloc_eval(sh32, r32) == 0

    # Thread-safe concurrent evaluation across multiple degrees
    sh4 = SphericalHarmonicField(g[1:4, 1:4], h[1:4, 1:4], r_ref)
    pts_t = [SVector(1.2 + 0.05 * i, -0.4, 0.6) for i in 1:16]
    ref_4 = [sh4(p) for p in pts_t]
    ref_14 = [sh2(p) for p in pts_t]
    out_4 = Vector{SVector{3, Float64}}(undef, length(pts_t))
    out_14 = Vector{SVector{3, Float64}}(undef, length(pts_t))
    Threads.@threads for i in eachindex(pts_t)
        out_4[i] = sh4(pts_t[i])
        out_14[i] = sh2(pts_t[i])
    end
    @test out_4 == ref_4
    @test out_14 == ref_14

    # High-precision BigFloat uses full-precision recurrence constants (not Float64 cache)
    g_bf = zeros(BigFloat, 3, 3)
    h_bf = zeros(BigFloat, 3, 3)
    g_bf[3, 3] = one(BigFloat)
    sh_bf = SphericalHarmonicField(g_bf, h_bf, one(BigFloat))
    r_bf = SVector(one(BigFloat), zero(BigFloat), zero(BigFloat))
    B_bf = sh_bf(r_bf)
    @test eltype(B_bf) === BigFloat
    exact_bx = BigFloat(3) * sqrt(BigFloat(3)) / BigFloat(2)
    @test abs(B_bf[1] - exact_bx) < BigFloat(1.0e-70)
    @test B_bf[2] == zero(BigFloat) && B_bf[3] == zero(BigFloat)
    g_f64 = [0.0 0.0 0.0; 0.0 0.0 0.0; 0.0 0.0 1.0]
    sh_f64_g22 = SphericalHarmonicField(g_f64, zeros(3, 3), 1.0)
    @test abs(sh_f64_g22(r_bf)[1] - exact_bx) < BigFloat(1.0e-70)
end

@testset "Time-dependent interface and broadcasting" begin
    let r = SVector(1.5, -0.4, 0.7),
            u = UniformField(SVector(1.0, -2.0, 3.0)),
            d = Dipole(SVector(0.0, 0.0, 1.0); k = 1.0),
            w = InfiniteWire(1.0, 0.1; k = 1.0),
            tf = ToroidalField(1.0; core_radius = 0.05),
            ws = WireSegment([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 1.0; k = 1.0),
            ld = LineDipole2D([0.0, 1.5], [0.2, -0.1]; r_min = 0.2, k = 1.0),
            dr = zeros(3)
        @test u(r, 2.0) == u(r)
        @test d(r, nothing) == d(r)
        @test d(r, :t0) == d(r)
        @test ld(r[1], r[2]) == ld(r)
        @test ld(r, 3.0) == ld(r)

        u32 = UniformField(SVector(1.0f0, -2.0f0, 3.0f0))
        r32 = SVector(0.3f0, -0.4f0, 0.5f0)
        @test eltype(u32(r32, 2.5)) === Float32

        cf_static = u + d + w + tf + ws
        sf_static = 2.0 * d
        rot = @SMatrix [
            0.0 -1.0 0.0;
            1.0 0.0 0.0;
            0.0 0.0 1.0
        ]
        tr_static = rotate_field(translate_field(u, SVector(1.0, 0.0, 0.0)), rot)
        for f in (u, d, ld, cf_static, sf_static, tr_static)
            @test_throws ArgumentError f(dr, r)
            @test_throws ArgumentError f(dr, (r[1], r[2], r[3]))
        end

        m1 = _MockTDField(2.0)
        m2 = _MockTDField(3.0)
        @test m1(r) == SVector(2.0, r[2], r[3])
        @test m1(r, 3.0) == SVector(6.0, r[2], r[3])
        @test m1(r, 3.0; frame = :GSM) == SVector(16.0, r[2], r[3])

        mix = m1 + u
        @test mix(r, 3.0) ≈ m1(r, 3.0) + u(r)
        @test (m1 + m2)(r, 3.0; frame = :GSM) ≈
            m1(r, 3.0; frame = :GSM) + m2(r, 3.0; frame = :GSM)
        @test (2.0 * m1)(r, 3.0; frame = :GSM) ≈ 2.0 * m1(r, 3.0; frame = :GSM)
        @test_throws MethodError mix(r, 3.0; frame = :GSM)
        @test_throws MethodError (2.0 * u)(r, 3.0; frame = :GSM)

        tr_m = rotate_field(translate_field(m1, SVector(1.0, 0.0, 0.0)), rot)
        @test tr_m(r, 3.0) ≈ rot * m1(rot' * r - SVector(1.0, 0.0, 0.0), 3.0)
        @test_throws MethodError tr_m(r, 3.0; frame = :GSM)

        @test MagnetostaticsCore.at(cf_static, 1.0) === cf_static
        @test MagnetostaticsCore.at(sf_static, 1.0) === sf_static
        @test MagnetostaticsCore.at(tr_static, 1.0) === tr_static

        bound_mix = MagnetostaticsCore.at(mix, 2.0, :GSM)
        @test bound_mix(r) ≈ SVector(14.0, 0.0, 0.0) + u(r)
        @test MagnetostaticsCore.at(m1 + m2, 2.0; scale = 3.0)(r) ==
            SVector(30.0, 0.0, 0.0)
        @test_throws MethodError MagnetostaticsCore.at(mix, 2.0; scale = 3.0)

        m32 = _MockTDField(2.0f0)
        tr_m32 = translate_field(m32, SVector(1.0f0, 0.0f0, 0.0f0))
        bound_tr32 = MagnetostaticsCore.at(tr_m32, 2.0f0, :GSM)
        @test eltype(bound_tr32(r32)) === Float32
        @test bound_tr32(r32) == SVector(14.0f0, 0.0f0, 0.0f0)

        @test _zero_alloc_eval2(cf_static, r, 1.0) == 0
        @test _zero_alloc_at(mix, 2.0) == 0

        rs = [SVector(1.0, 0.2, 0.3), SVector(0.5, -0.4, 0.8)]
        ts = [1.0, 2.5]
        @test d.(rs) ≈ [d(p) for p in rs] rtol = 1.0e-14
        @test MagnetostaticsCore.at(m1, 2.0).(rs) ≈
            [MagnetostaticsCore.at(m1, 2.0)(p) for p in rs]
        @test m1.(rs, ts) ≈ [m1(p, t) for (p, t) in zip(rs, ts)]
        @test vector_potential.(d, rs) ≈ [vector_potential(d, p) for p in rs] rtol = 1.0e-14
        @test current_density.(d, rs) == [current_density(d, p) for p in rs]
        bound_ts = MagnetostaticsCore.at.(m1, ts)
        @test [b(r) for b in bound_ts] ≈ [MagnetostaticsCore.at(m1, t)(r) for t in ts]

        @test isempty(Test.detect_ambiguities(MagnetostaticsCore))
        @test isempty(Test.detect_ambiguities(test_core_fields, MagnetostaticsCore))
    end
end

end
