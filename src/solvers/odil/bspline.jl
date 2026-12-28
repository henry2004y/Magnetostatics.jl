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

function _fit_bspline_3d(f::AbstractArray{T, 3}) where {T}
    n1, n2, n3 = size(f)
    F1 = lu(_bspline_nak_matrix(n1, T))
    F2 = lu(_bspline_nak_matrix(n2, T))
    F3 = lu(_bspline_nak_matrix(n3, T))
    m1, m2, m3 = n1 + 2, n2 + 2, n3 + 2

    tmp1 = Array{T, 3}(undef, m1, n2, n3)
    rhs1 = zeros(T, m1)
    @inbounds for k in 1:n3, j in 1:n2
        for i in 1:n1
            rhs1[i + 1] = f[i, j, k]
        end
        tmp1[:, j, k] .= F1 \ rhs1
    end

    tmp2 = Array{T, 3}(undef, m1, m2, n3)
    rhs2 = zeros(T, m2)
    @inbounds for k in 1:n3, i in 1:m1
        for j in 1:n2
            rhs2[j + 1] = tmp1[i, j, k]
        end
        tmp2[i, :, k] .= F2 \ rhs2
    end

    coeffs = Array{T, 3}(undef, m1, m2, m3)
    rhs3 = zeros(T, m3)
    @inbounds for j in 1:m2, i in 1:m1
        for k in 1:n3
            rhs3[k + 1] = tmp2[i, j, k]
        end
        coeffs[i, j, :] .= F3 \ rhs3
    end
    return coeffs
end

function _eval_bspline_3d_grad(
        coeffs::Array{T, 3},
        xs::AbstractRange,
        ys::AbstractRange,
        zs::AbstractRange,
        x_in,
        y_in,
        z_in,
    ) where {T}
    FT = promote_type(T, typeof(x_in), typeof(y_in), typeof(z_in))
    x, y, z = FT(x_in), FT(y_in), FT(z_in)
    i = _find_cell_index(xs, x)
    j = _find_cell_index(ys, y)
    k = _find_cell_index(zs, z)
    inv_hx = inv(FT(step(xs)))
    inv_hy = inv(FT(step(ys)))
    inv_hz = inv(FT(step(zs)))
    bx, dbx, _ = _bspline_basis_1d((x - FT(xs[i])) * inv_hx)
    by, dby, _ = _bspline_basis_1d((y - FT(ys[j])) * inv_hy)
    bz, dbz, _ = _bspline_basis_1d((z - FT(zs[k])) * inv_hz)

    val = zero(FT)
    dx = zero(FT)
    dy = zero(FT)
    dz = zero(FT)
    @inbounds for c in 1:4
        kc = k + c - 1
        bzc, dbzc = bz[c], dbz[c]
        z0 = zero(FT)
        zx = zero(FT)
        zy = zero(FT)
        for b in 1:4
            jb = j + b - 1
            byb, dbyb = by[b], dby[b]
            s0 = zero(FT)
            sx = zero(FT)
            for a in 1:4
                cv = FT(coeffs[i + a - 1, jb, kc])
                s0 += cv * bx[a]
                sx += cv * dbx[a]
            end
            z0 += byb * s0
            zx += byb * sx
            zy += dbyb * s0
        end
        val += bzc * z0
        dx += bzc * zx
        dy += bzc * zy
        dz += dbzc * z0
    end
    return val, dx * inv_hx, dy * inv_hy, dz * inv_hz
end

function _eval_bspline_3d_hess(
        coeffs::Array{T, 3},
        xs::AbstractRange,
        ys::AbstractRange,
        zs::AbstractRange,
        x_in,
        y_in,
        z_in,
    ) where {T}
    FT = promote_type(T, typeof(x_in), typeof(y_in), typeof(z_in))
    x, y, z = FT(x_in), FT(y_in), FT(z_in)
    i = _find_cell_index(xs, x)
    j = _find_cell_index(ys, y)
    k = _find_cell_index(zs, z)
    inv_hx = inv(FT(step(xs)))
    inv_hy = inv(FT(step(ys)))
    inv_hz = inv(FT(step(zs)))
    bx, dbx, d2bx = _bspline_basis_1d((x - FT(xs[i])) * inv_hx)
    by, dby, d2by = _bspline_basis_1d((y - FT(ys[j])) * inv_hy)
    bz, dbz, d2bz = _bspline_basis_1d((z - FT(zs[k])) * inv_hz)

    val = zero(FT)
    dx = zero(FT)
    dy = zero(FT)
    dz = zero(FT)
    dxx = zero(FT)
    dyy = zero(FT)
    dzz = zero(FT)
    dxy = zero(FT)
    dxz = zero(FT)
    dyz = zero(FT)
    @inbounds for c in 1:4
        kc = k + c - 1
        bzc, dbzc, d2bzc = bz[c], dbz[c], d2bz[c]
        z0 = zero(FT)
        zx = zero(FT)
        zy = zero(FT)
        zxx = zero(FT)
        zyy = zero(FT)
        zxy = zero(FT)
        for b in 1:4
            jb = j + b - 1
            byb, dbyb, d2byb = by[b], dby[b], d2by[b]
            s0 = zero(FT)
            sx = zero(FT)
            sxx = zero(FT)
            for a in 1:4
                cv = FT(coeffs[i + a - 1, jb, kc])
                s0 += cv * bx[a]
                sx += cv * dbx[a]
                sxx += cv * d2bx[a]
            end
            z0 += byb * s0
            zx += byb * sx
            zy += dbyb * s0
            zxx += byb * sxx
            zyy += d2byb * s0
            zxy += dbyb * sx
        end
        val += bzc * z0
        dx += bzc * zx
        dy += bzc * zy
        dz += dbzc * z0
        dxx += bzc * zxx
        dyy += bzc * zyy
        dzz += d2bzc * z0
        dxy += bzc * zxy
        dxz += dbzc * zx
        dyz += dbzc * zy
    end
    return (
        val,
        dx * inv_hx,
        dy * inv_hy,
        dz * inv_hz,
        dxx * inv_hx^2,
        dyy * inv_hy^2,
        dzz * inv_hz^2,
        dxy * inv_hx * inv_hy,
        dxz * inv_hx * inv_hz,
        dyz * inv_hy * inv_hz,
    )
end

function _prolongate_grid_3d(
        f_c::Array{T, 3},
        xs_c::AbstractRange{T},
        ys_c::AbstractRange{T},
        zs_c::AbstractRange{T},
        xs_f::AbstractRange{T},
        ys_f::AbstractRange{T},
        zs_f::AbstractRange{T},
    ) where {T}
    n1_f, n2_f, n3_f = length(xs_f), length(ys_f), length(zs_f)
    f_f = Array{T, 3}(undef, n1_f, n2_f, n3_f)
    inv_hxc = inv(step(xs_c))
    inv_hyc = inv(step(ys_c))
    inv_hzc = inv(step(zs_c))
    @inbounds for k in 1:n3_f
        z = zs_f[k]
        kc = _find_cell_index(zs_c, z)
        tz = clamp((z - zs_c[kc]) * inv_hzc, zero(T), one(T))
        wz0, wz1 = one(T) - tz, tz
        for j in 1:n2_f
            y = ys_f[j]
            jc = _find_cell_index(ys_c, y)
            ty = clamp((y - ys_c[jc]) * inv_hyc, zero(T), one(T))
            wy0, wy1 = one(T) - ty, ty
            for i in 1:n1_f
                x = xs_f[i]
                ic = _find_cell_index(xs_c, x)
                tx = clamp((x - xs_c[ic]) * inv_hxc, zero(T), one(T))
                wx0, wx1 = one(T) - tx, tx
                c00 = wx0 * f_c[ic, jc, kc] + wx1 * f_c[ic + 1, jc, kc]
                c10 = wx0 * f_c[ic, jc + 1, kc] + wx1 * f_c[ic + 1, jc + 1, kc]
                c01 = wx0 * f_c[ic, jc, kc + 1] + wx1 * f_c[ic + 1, jc, kc + 1]
                c11 = wx0 * f_c[ic, jc + 1, kc + 1] +
                    wx1 * f_c[ic + 1, jc + 1, kc + 1]
                c0 = wy0 * c00 + wy1 * c10
                c1 = wy0 * c01 + wy1 * c11
                f_f[i, j, k] = wz0 * c0 + wz1 * c1
            end
        end
    end
    return f_f
end
