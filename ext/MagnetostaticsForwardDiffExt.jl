module MagnetostaticsForwardDiffExt

using ForwardDiff
using Magnetostatics
using StaticArrays

struct _ODILTag end

@inline function _extract_dual_row!(
        vals::Vector{T}, J_q::Matrix{T}, row::Int, out, ::Val{K}
    ) where {K, T}
    if out isa ForwardDiff.Dual
        vals[row] = T(ForwardDiff.value(out))
        ps = ForwardDiff.partials(out)
        @inbounds for j in 1:K
            J_q[row, j] = T(ps[j])
        end
    else
        vals[row] = T(out)
        @inbounds for j in 1:K
            J_q[row, j] = zero(T)
        end
    end
    return nothing
end

function Magnetostatics._odil_local_val_and_jac!(
        vals::Vector{T},
        J_q::Matrix{T},
        J_p::Matrix{T},
        f,
        q::SVector{K, T},
        ::Nothing,
    ) where {K, T}
    q_dual = SVector{K}(
        ntuple(Val(K)) do j
            p = ForwardDiff.Partials(ntuple(i -> i == j ? one(T) : zero(T), Val(K)))
            ForwardDiff.Dual{_ODILTag}(q[j], p)
        end
    )
    out = f(q_dual)
    if out isa Real
        _extract_dual_row!(vals, J_q, 1, out, Val(K))
    else
        @inbounds for e in eachindex(vals)
            _extract_dual_row!(vals, J_q, e, out[e], Val(K))
        end
    end
    return nothing
end

@inline function _to_vec_out(out)
    out isa Real && return SVector{1}(out)
    out isa Tuple && return SVector(out)
    return out
end

function Magnetostatics._odil_local_val_and_jac!(
        vals::Vector{T},
        J_q::Matrix{T},
        J_p::Matrix{T},
        f,
        q::SVector{K, T},
        p::Vector{T},
    ) where {K, T}
    np = length(p)
    x = Vector{T}(undef, K + np)
    @inbounds begin
        for i in 1:K
            x[i] = q[i]
        end
        for i in 1:np
            x[K + i] = p[i]
        end
    end
    J_all = Matrix{T}(undef, length(vals), K + np)
    res = ForwardDiff.DiffResults.MutableDiffResult(vals, (J_all,))
    function g(xv)
        qv = SVector{K}(ntuple(i -> @inbounds(xv[i]), Val(K)))
        pv = @view xv[(K + 1):end]
        return _to_vec_out(f(qv, pv))
    end
    ForwardDiff.jacobian!(res, g, x)
    @inbounds begin
        J_q .= @view J_all[:, 1:K]
        J_p .= @view J_all[:, (K + 1):end]
    end
    return nothing
end

@inline function Magnetostatics._erf(x::ForwardDiff.Dual{T}) where {T}
    v = ForwardDiff.value(x)
    vf = float(v)
    d = (2 / sqrt(one(vf) * π)) * exp(-vf * vf)
    return ForwardDiff.Dual{T}(Magnetostatics._erf(v), d * ForwardDiff.partials(x))
end

@inline function Magnetostatics._besselj0(x::ForwardDiff.Dual{T}) where {T}
    v = ForwardDiff.value(x)
    return ForwardDiff.Dual{T}(
        Magnetostatics._besselj0(v),
        -Magnetostatics._besselj1(v) * ForwardDiff.partials(x),
    )
end

@inline function Magnetostatics._besselj1(x::ForwardDiff.Dual{T}) where {T}
    v = ForwardDiff.value(x)
    j1 = Magnetostatics._besselj1(v)
    j0 = Magnetostatics._besselj0(v)
    d = abs(v) < 1.0e-4 ?
        oftype(j0, 0.5) - oftype(j0, 0.1875) * (v * v) :
        j0 - j1 / v
    return ForwardDiff.Dual{T}(j1, d * ForwardDiff.partials(x))
end

end # module MagnetostaticsForwardDiffExt
