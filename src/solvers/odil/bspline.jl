function _bspline_nak_matrix(n::Int, ::Type{T}) where {T}
    n >= 4 || throw(ArgumentError("grid size must be >= 4 for not-a-knot B-spline"))
    m = n + 2
    I = Int[]
    J = Int[]
    V = T[]
    sizehint!(I, 3n + 10)
    sizehint!(J, 3n + 10)
    sizehint!(V, 3n + 10)
    nak = (T(-1), T(4), T(-6), T(4), T(-1))
    for k in 1:5
        push!(I, 1)
        push!(J, k)
        push!(V, nak[k])
    end
    b0, b1, b2 = T(1) / T(6), T(4) / T(6), T(1) / T(6)
    for r in 1:n
        row = r + 1
        push!(I, row)
        push!(J, r)
        push!(V, b0)
        push!(I, row)
        push!(J, r + 1)
        push!(V, b1)
        push!(I, row)
        push!(J, r + 2)
        push!(V, b2)
    end
    for k in 1:5
        push!(I, m)
        push!(J, n - 3 + k)
        push!(V, nak[k])
    end
    return sparse(I, J, V, m, m)
end

function _fit_bspline_2d(psi::AbstractMatrix{T}) where {T}
    n1, n2 = size(psi)
    F1 = lu(_bspline_nak_matrix(n1, T))
    F2 = lu(_bspline_nak_matrix(n2, T))
    tmp = Matrix{T}(undef, n1 + 2, n2)
    rhs1 = zeros(T, n1 + 2)
    @inbounds for j in 1:n2
        for i in 1:n1
            rhs1[i + 1] = psi[i, j]
        end
        tmp[:, j] .= F1 \ rhs1
    end
    coeffs = Matrix{T}(undef, n1 + 2, n2 + 2)
    rhs2 = zeros(T, n2 + 2)
    @inbounds for i in 1:(n1 + 2)
        for j in 1:n2
            rhs2[j + 1] = tmp[i, j]
        end
        coeffs[i, :] .= F2 \ rhs2
    end
    return coeffs
end

@inline function _bspline_basis_1d(t::FT) where {FT}
    u = one(FT) - t
    t2 = t * t
    t3 = t2 * t
    u2 = u * u
    u3 = u2 * u
    inv6 = inv(FT(6))
    half = FT(0.5)
    b = SVector{4, FT}(
        u3 * inv6,
        (3t3 - 6t2 + 4) * inv6,
        (-3t3 + 3t2 + 3t + 1) * inv6,
        t3 * inv6,
    )
    db = SVector{4, FT}(
        -u2 * half,
        (3t2 - 4t) * half,
        (-3t2 + 2t + 1) * half,
        t2 * half,
    )
    d2b = SVector{4, FT}(u, 3t - 2, -3t + 1, t)
    return b, db, d2b
end

@inline function _find_cell_index(grid::AbstractRange, x)
    n = length(grid)
    lo = 1
    hi = n
    @inbounds while hi - lo > 1
        mid = (lo + hi) >>> 1
        if grid[mid] <= x
            lo = mid
        else
            hi = mid
        end
    end
    return clamp(lo, 1, n - 1)
end

function _eval_bspline_2d(
        coeffs::Matrix{T}, xs::AbstractRange, ys::AbstractRange, u_in, v_in
    ) where {T}
    FT = promote_type(T, typeof(u_in), typeof(v_in))
    u = FT(u_in)
    v = FT(v_in)
    i = _find_cell_index(xs, u)
    j = _find_cell_index(ys, v)
    inv_hx = inv(FT(step(xs)))
    inv_hy = inv(FT(step(ys)))
    tu = (u - FT(xs[i])) * inv_hx
    tv = (v - FT(ys[j])) * inv_hy
    bu, dbu, d2bu = _bspline_basis_1d(tu)
    bv, dbv, d2bv = _bspline_basis_1d(tv)

    val = zero(FT)
    d1 = zero(FT)
    d2 = zero(FT)
    d11 = zero(FT)
    d22 = zero(FT)
    @inbounds for a in 1:4
        bua = bu[a]
        dbua = dbu[a]
        d2bua = d2bu[a]
        ia = i + a - 1
        s0 = zero(FT)
        s1 = zero(FT)
        s2 = zero(FT)
        for b in 1:4
            c = FT(coeffs[ia, j + b - 1])
            s0 += c * bv[b]
            s1 += c * dbv[b]
            s2 += c * d2bv[b]
        end
        val += bua * s0
        d1 += dbua * s0
        d2 += bua * s1
        d11 += d2bua * s0
        d22 += bua * s2
    end
    return val, d1 * inv_hx, d2 * inv_hy, d11 * inv_hx^2, d22 * inv_hy^2
end

function _prolongate_grid_2d(
        psi_c::Matrix{T},
        xs_c::AbstractRange{T},
        ys_c::AbstractRange{T},
        xs_f::AbstractRange{T},
        ys_f::AbstractRange{T},
    ) where {T}
    n1_f, n2_f = length(xs_f), length(ys_f)
    psi_f = Matrix{T}(undef, n1_f, n2_f)
    inv_hxc = inv(step(xs_c))
    inv_hyc = inv(step(ys_c))
    @inbounds for j in 1:n2_f
        v = ys_f[j]
        jc = _find_cell_index(ys_c, v)
        ty = clamp((v - ys_c[jc]) * inv_hyc, zero(T), one(T))
        wy0, wy1 = one(T) - ty, ty
        for i in 1:n1_f
            u = xs_f[i]
            ic = _find_cell_index(xs_c, u)
            tx = clamp((u - xs_c[ic]) * inv_hxc, zero(T), one(T))
            wx0, wx1 = one(T) - tx, tx
            psi_f[i, j] = wy0 * (wx0 * psi_c[ic, jc] + wx1 * psi_c[ic + 1, jc]) +
                wy1 * (wx0 * psi_c[ic, jc + 1] + wx1 * psi_c[ic + 1, jc + 1])
        end
    end
    return psi_f
end
