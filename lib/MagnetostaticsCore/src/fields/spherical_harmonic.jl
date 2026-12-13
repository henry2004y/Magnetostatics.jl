"""
    SphericalHarmonicWorkspace{T}

Legacy scratch workspace kept for backwards compatibility with [`evaluate!`](@ref).
[`SphericalHarmonicField`](@ref) now evaluates directly via `field(r)` with zero
allocations, so preallocating a workspace is no longer required.
"""
struct SphericalHarmonicWorkspace{T <: AbstractFloat}
    nmax::Int
    rnm::Matrix{T}
    aorn::Vector{T}
    xpcos::Vector{T}
    xpsin::Vector{T}
end

function SphericalHarmonicWorkspace{T}(nmax::Int) where {T <: AbstractFloat}
    nmax >= 1 || throw(ArgumentError("nmax must be at least 1"))
    return SphericalHarmonicWorkspace{T}(
        nmax,
        zeros(T, nmax + 1, nmax + 1),
        zeros(T, nmax + 2),
        zeros(T, nmax),
        zeros(T, nmax)
    )
end

function SphericalHarmonicWorkspace(nmax::Int; T::Type{<:AbstractFloat} = Float64)
    return SphericalHarmonicWorkspace{T}(nmax)
end

mutable struct _SchmidtTable
    const α::Vector{Float64}
    const γ::Vector{Float64}
    const s::Vector{Float64}
    const sec::Vector{Float64}
end

mutable struct _SchmidtCache
    @atomic table::_SchmidtTable
end

const _SCHMIDT_CACHE = _SchmidtCache(
    _SchmidtTable(Float64[], Float64[], Float64[], Float64[])
)

@inline _tri_idx(l::Int, m::Int) = ((l * (l + 1)) >> 1) + 1 + m
@inline _tri_size(n::Int) = ((n + 1) * (n + 2)) >> 1

@inline function _schmidt_table(n::Int)
    tab = @atomic _SCHMIDT_CACHE.table
    return length(tab.α) < _tri_size(n) ? _grow_schmidt_table!(n) : tab
end

@noinline function _grow_schmidt_table!(n::Int)
    need = _tri_size(n)
    α = Vector{Float64}(undef, need)
    γ = Vector{Float64}(undef, need)
    s = Vector{Float64}(undef, need)
    @inbounds for l in 0:n, m in 0:l
        idx = _tri_idx(l, m)
        sv = sqrt(Float64((l - m) * (l + m)))
        sp = sqrt(Float64((l + 1 - m) * (l + 1 + m)))
        α[idx] = (2 * l + 1) / sp
        γ[idx] = sv / sp
        s[idx] = sv
    end
    sec = [sqrt(Float64(2 * m + 1) / Float64(2 * m + 2)) for m in 1:max(n, 1)]
    new_tab = _SchmidtTable(α, γ, s, sec)
    while true
        old = @atomic _SCHMIDT_CACHE.table
        length(old.α) >= need && return old
        (_, ok) = @atomicreplace _SCHMIDT_CACHE.table old => new_tab
        ok && return new_tab
    end
    return
end

const _Vec2 = NTuple{2, VecElement{Float64}}
@inline _vec2(a, b) = (VecElement(Float64(a)), VecElement(Float64(b)))
@inline _vec2(a) = _vec2(a, a)
@inline _hsum(x::_Vec2) = x[1].value + x[2].value

@inline function _vadd(x::_Vec2, y::_Vec2)
    return Base.llvmcall(
        "%3 = fadd <2 x double> %0, %1\nret <2 x double> %3",
        _Vec2, Tuple{_Vec2, _Vec2}, x, y
    )
end

@inline function _vmul(x::_Vec2, y::_Vec2)
    return Base.llvmcall(
        "%3 = fmul <2 x double> %0, %1\nret <2 x double> %3",
        _Vec2, Tuple{_Vec2, _Vec2}, x, y
    )
end

let ir = "declare <2 x double> @llvm.fmuladd.v2f64(" *
        "<2 x double>, <2 x double>, <2 x double>)\n" *
        "define <2 x double> @entry(" *
        "<2 x double> %0, <2 x double> %1, <2 x double> %2) alwaysinline {\n" *
        "  %4 = call <2 x double> @llvm.fmuladd.v2f64(" *
        "<2 x double> %0, <2 x double> %1, <2 x double> %2)\n" *
        "  ret <2 x double> %4\n}"
    @eval @inline function _vfma(x::_Vec2, y::_Vec2, z::_Vec2)
        return Base.llvmcall(($ir, "entry"), _Vec2, Tuple{_Vec2, _Vec2, _Vec2}, x, y, z)
    end
end

"""
    SphericalHarmonicField{T} <: AbstractMagneticField

Immutable, thread-safe Schmidt semi-normalized spherical-harmonic field for `r > 0`:
`V = r_ref ∑_{n=0}^N (r_ref / r)^{n+1} ∑_{m=0}^n P_n^m(cosθ) ×`
`(g_{nm} cos mφ + h_{nm} sin mφ)`, `B = -∇V` (returning zero at `r == center`).

Valid only outside the field sources. Below the altitude of the data the coefficients
were fitted to, downward continuation amplifies high-degree errors as
`(r_ref / r)^(n + 2)`.

If bounded values inside a radius `r_min` are needed (e.g., interior body cells in a
simulation), wrap the field:

```julia
struct RadialClamp{F <: AbstractMagneticField, T} <: AbstractMagneticField
    field::F
    center::SVector{3, T}
    r_min::T
end

function (w::RadialClamp)(r)
    d = r - w.center
    ρ = norm(d)
    return 0 < ρ < w.r_min ? w.field(w.center + (w.r_min / ρ) * d) : w.field(r)
end
```

Evaluates directly via `field(r)` with zero heap allocations.
"""
struct SphericalHarmonicField{T <: AbstractFloat} <: AbstractMagneticField
    center::SVector{3, T}
    r_ref::T
    nmax::Int
    g::Matrix{T}
    h::Matrix{T}

    function SphericalHarmonicField(
            g::AbstractMatrix,
            h::AbstractMatrix,
            r_ref::Real;
            center::AbstractVector = SVector(0, 0, 0),
        )
        n = size(g, 1)
        n >= 1 || throw(ArgumentError("coefficient matrices must be non-empty"))
        size(g) == (n, n) == size(h) ||
            throw(ArgumentError("coefficient matrices must be square nmax × nmax"))
        r_ref > 0 || throw(ArgumentError("r_ref must be positive"))
        T = float(promote_type(eltype(g), eltype(h), typeof(r_ref), eltype(center)))
        return new{T}(
            SVector{3, T}(center[1], center[2], center[3]),
            T(r_ref),
            n,
            Matrix{T}(g),
            Matrix{T}(h),
        )
    end
end

@inline _high_precision(::Type{FT}) where {FT} = eps(FT) < eps(Float64)

@inline function _schmidt_ag0(tab::_SchmidtTable, idx0::Int, ::Int, ::Type{FT}) where {FT}
    @inbounds return (FT(tab.α[idx0]), FT(tab.γ[idx0]))
end
@inline function _schmidt_ag0(::Nothing, ::Int, l::Int, ::Type{FT}) where {FT}
    return (FT(2 * l - 1) / FT(l), FT(l - 1) / FT(l))
end

@inline function _schmidt_ag(
        tab::_SchmidtTable, idx::Int, ::Int, ::Int, ::Type{FT}
    ) where {FT}
    @inbounds return (FT(tab.α[idx]), FT(tab.γ[idx]))
end
@inline function _schmidt_ag(::Nothing, ::Int, l::Int, m::Int, ::Type{FT}) where {FT}
    sv = sqrt(FT((l - m) * (l + m)))
    sp = sqrt(FT((l + 1 - m) * (l + 1 + m)))
    return (FT(2 * l + 1) / sp, sv / sp)
end

@inline function _schmidt_sec(tab::_SchmidtTable, m::Int, ::Type{FT}) where {FT}
    @inbounds return FT(tab.sec[m])
end
@inline function _schmidt_sec(::Nothing, m::Int, ::Type{FT}) where {FT}
    return sqrt(FT(2 * m + 1) / FT(2 * m + 2))
end

function _eval_sh_scalar(
        field::SphericalHarmonicField{T}, r, ::Type{FT}
    ) where {T, FT}
    tab = _high_precision(FT) ? nothing : _schmidt_table(field.nmax - 1)
    return _eval_sh_pines(field, r, FT, tab)
end

# Pole-smooth Cartesian Pines recurrence preserves exact derivatives at both poles.
function _eval_sh_pines(
        field::SphericalHarmonicField{T}, r, ::Type{FT}, tab
    ) where {T, FT}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    @inbounds begin
        xc = FT(r[1]) - FT(field.center[1])
        yc = FT(r[2]) - FT(field.center[2])
        zc = FT(r[3]) - FT(field.center[3])
    end
    r² = xc * xc + yc * yc + zc * zc
    r² <= zero(FT) && return zero(SVector{3, FT})
    inv_r = inv(sqrt(r²))
    xhat = xc * inv_r
    yhat = yc * inv_r
    zhat = zc * inv_r
    a = FT(field.r_ref) * inv_r
    a² = a * a
    na² = -a²
    ξ = a * xhat
    η = a * yhat
    ζ = a * zhat
    N = field.nmax - 1
    g = field.g
    h = field.h

    @inbounds begin
        R = a²
        R₋ = zero(FT)
        D = zero(FT)
        D₋ = zero(FT)
        Ar = R * FT(g[1, 1])
        Az = zero(FT)
        idx0 = 1
        for l in 1:N
            α, γ = _schmidt_ag0(tab, idx0, l, FT)
            idx0 += l
            R, R₋ = muladd(α * ζ, R, (γ * na²) * R₋), R
            D, D₋ = muladd(α * a, muladd(zhat, D, R₋), (γ * na²) * D₋), D
            gl = FT(g[l + 1, 1])
            Ar = muladd(muladd(FT(l + 1), R, zhat * D), gl, Ar)
            Az = muladd(D, gl, Az)
        end

        Ax = zero(FT)
        Ay = zero(FT)
        C_prev = one(FT)
        S_prev = zero(FT)
        Rmm = a²
        for m in 1:N
            C_m = muladd(C_prev, ξ, -S_prev * η)
            S_m = muladd(S_prev, ξ, C_prev * η)
            R = Rmm
            R₋ = zero(FT)
            D = zero(FT)
            D₋ = zero(FT)
            sx = zero(FT)
            sy = zero(FT)
            idx = _tri_idx(m, m)
            for l in m:N
                gl = FT(g[l + 1, m + 1])
                hl = FT(h[l + 1, m + 1])
                Y = muladd(gl, C_m, hl * S_m)
                Ar = muladd(muladd(FT(l + m + 1), R, zhat * D), Y, Ar)
                Az = muladd(D, Y, Az)
                sx = muladd(muladd(gl, C_prev, hl * S_prev), R, sx)
                sy = muladd(muladd(hl, C_prev, -gl * S_prev), R, sy)
                if l < N
                    α, γ = _schmidt_ag(tab, idx, l, m, FT)
                    idx += l + 1
                    R, R₋ = muladd(α * ζ, R, (γ * na²) * R₋), R
                    D, D₋ = muladd(α * a, muladd(zhat, D, R₋), (γ * na²) * D₋), D
                end
            end
            ma = FT(m) * a
            Ax = muladd(ma, sx, Ax)
            Ay = muladd(ma, sy, Ay)
            C_prev, S_prev = C_m, S_m
            m < N && (Rmm *= _schmidt_sec(tab, m, FT))
        end

        return SVector{3, FT}(Ar * xhat - Ax, Ar * yhat - Ay, Ar * zhat - Az)
    end
end

@inline function _sph_to_cart(
        br::FT, bth::FT, bph::FT, sinθ::FT, cosθ::FT, sinφ::FT, cosφ::FT
    ) where {FT}
    return SVector{3, FT}(
        br * (sinθ * cosφ) + bth * (cosθ * cosφ) - bph * sinφ,
        br * (sinθ * sinφ) + bth * (cosθ * sinφ) + bph * cosφ,
        br * cosθ - bth * sinθ
    )
end

function _eval_sh_simd2(field::SphericalHarmonicField{Float64}, r)
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    @inbounds begin
        xc = Float64(r[1]) - field.center[1]
        yc = Float64(r[2]) - field.center[2]
        zc = Float64(r[3]) - field.center[3]
    end
    ρ² = xc * xc + yc * yc
    r² = ρ² + zc * zc
    r² <= 0.0 && return zero(SVector{3, Float64})
    inv_r = inv(sqrt(r²))
    ρ = sqrt(ρ²)
    sinθ = ρ * inv_r
    cosθ = zc * inv_r
    sinφ, cosφ = iszero(ρ) ? (0.0, 1.0) : (yc / ρ, xc / ρ)
    a = field.r_ref * inv_r
    a² = a * a
    na² = -a²
    acosθ = a * cosθ
    asinθ = a * sinθ
    N = field.nmax - 1
    tab = _schmidt_table(N)
    g = field.g
    h = field.h

    @inbounds begin
        Br = g[1, 1] * a²
        Bθ = 0.0
        P, P₋, D, D₋ = a², 0.0, 0.0, 0.0
        idx0 = 1
        for l in 1:N
            α = tab.α[idx0]
            γ = tab.γ[idx0]
            idx0 += l
            P, P₋ = muladd(α * acosθ, P, (γ * na²) * P₋), P
            D, D₋ = muladd(α, muladd(acosθ, D, -asinθ * P₋), (γ * na²) * D₋), D
            gl = g[l + 1, 1]
            Br = muladd((l + 1) * gl, P, Br)
            Bθ = muladd(gl, D, Bθ)
        end

        S₀ = 0.0
        S₁ = 0.0
        S₂ = 0.0
        Bφ = 0.0
        V₀ = _vec2(0.0)
        V₁ = _vec2(0.0)
        V₂ = _vec2(0.0)
        vacosθ = _vec2(acosθ)
        vna² = _vec2(na²)
        Qmm = a² * a
        sin_mφ = 0.0
        cos_mφ = 1.0
        for m in 1:2:N
            s1 = muladd(sin_mφ, cosφ, cos_mφ * sinφ)
            c1 = muladd(cos_mφ, cosφ, -sin_mφ * sinφ)
            if m == N
                gl = g[N + 1, N + 1]
                hl = h[N + 1, N + 1]
                Y = muladd(gl, c1, hl * s1)
                YQ = Y * Qmm
                S₀ += YQ
                S₁ = muladd(N, YQ, S₁)
                Bφ = muladd(N, muladd(hl, c1, -gl * s1) * Qmm, Bφ)
                break
            end
            s2 = muladd(s1, cosφ, c1 * sinφ)
            c2 = muladd(c1, cosφ, -s1 * sinφ)
            Qmm2 = Qmm * tab.sec[m] * asinθ

            gm = g[m + 1, m + 1]
            hm = h[m + 1, m + 1]
            Ym = muladd(gm, c1, hm * s1)
            YQm = Ym * Qmm
            S₀ += YQm
            S₁ = muladd(m, YQm, S₁)
            sφ1 = muladd(hm, c1, -gm * s1) * Qmm

            Q = _vec2(tab.α[_tri_idx(m, m)] * acosθ * Qmm, Qmm2)
            Q₋ = _vec2(Qmm, 0.0)
            cos_p = _vec2(c1, c2)
            sin_p = _vec2(s1, s2)
            nsin_p = _vec2(-s1, -s2)
            Vφ = _vec2(sφ1, 0.0)
            idx = _tri_idx(m + 1, m)
            for l in (m + 1):N
                α = _vec2(tab.α[idx], tab.α[idx + 1])
                γ = _vec2(tab.γ[idx], tab.γ[idx + 1])
                σ = _vec2(tab.s[idx], tab.s[idx + 1])
                idx += l + 1
                gv = _vec2(g[l + 1, m + 1], g[l + 1, m + 2])
                hv = _vec2(h[l + 1, m + 1], h[l + 1, m + 2])
                Y = _vfma(gv, cos_p, _vmul(hv, sin_p))
                YQ = _vmul(Y, Q)
                V₀ = _vadd(V₀, YQ)
                V₁ = _vfma(_vec2(Float64(l)), YQ, V₁)
                V₂ = _vfma(Y, _vmul(σ, Q₋), V₂)
                Vφ = _vfma(_vfma(hv, cos_p, _vmul(gv, nsin_p)), Q, Vφ)
                Q, Q₋ = _vfma(_vmul(α, vacosθ), Q, _vmul(_vmul(γ, vna²), Q₋)), Q
            end
            Bφ = muladd(m, Vφ[1].value, muladd(m + 1, Vφ[2].value, Bφ))
            Qmm = Qmm2 * tab.sec[m + 1] * asinθ
            sin_mφ, cos_mφ = s2, c2
        end
        S₀ += _hsum(V₀)
        S₁ += _hsum(V₁)
        S₂ += _hsum(V₂)

        br = Br + sinθ * (S₀ + S₁)
        bth = -Bθ - cosθ * S₁ + a * S₂
        bph = -Bφ
        return _sph_to_cart(br, bth, bph, sinθ, cosθ, sinφ, cosφ)
    end
end

"""
    evaluate!(
        ws::SphericalHarmonicWorkspace, field::SphericalHarmonicField, r
    ) -> SVector{3}

Evaluate `field` at 3D point `r`. Kept for backwards compatibility; calling `field(r)`
directly is now allocation-free.
"""
function evaluate!(
        ws::SphericalHarmonicWorkspace{FT},
        field::SphericalHarmonicField{T},
        r
    ) where {FT <: AbstractFloat, T <: AbstractFloat}
    ws.nmax >= field.nmax ||
        throw(ArgumentError("workspace nmax $(ws.nmax) < field nmax $(field.nmax)"))
    ResT = _promote_float(FT, r)
    if T === Float64 && ResT === Float64
        return _eval_sh_simd2(field, r)
    end
    return _eval_sh_scalar(field, r, ResT)
end

function (field::SphericalHarmonicField{T})(r) where {T}
    FT = _promote_float(T, r)
    if T === Float64 && FT === Float64
        return _eval_sh_simd2(field, r)
    end
    return _eval_sh_scalar(field, r, FT)
end

@inline function current_density(::SphericalHarmonicField{T}, r) where {T}
    return zero(SVector{3, _promote_float(T, r)})
end
