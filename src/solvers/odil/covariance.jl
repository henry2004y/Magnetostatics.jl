struct _ODILCovariance2D{T <: AbstractFloat, CH, LU1, LU2}
    chol::CH
    F1::LU1
    F2::LU2
    n1::Int
    n2::Int
    n_unknowns::Int
    psi_scale::T
    B0::T
    F0::T
    offset_f::Int
    n_f_active::Int
end

function Base.show(io::IO, cov::_ODILCovariance2D{T}) where {T}
    return print(io, "_ODILCovariance2D{", T, "}(", cov.n_unknowns, " unknowns)")
end

struct _ODILCovariance3D{T <: AbstractFloat, CH, LU1, LU2, LU3}
    chol::CH
    F1::LU1
    F2::LU2
    F3::LU3
    n1::Int
    n2::Int
    n3::Int
    n_unknowns::Int
    scale::T
end

function Base.show(io::IO, cov::_ODILCovariance3D{T}) where {T}
    return print(io, "_ODILCovariance3D{", T, "}(", cov.n_unknowns, " unknowns)")
end

function _factor_laplace_precision(J::SparseMatrixCSC{T, Int}) where {T}
    H = J' * J
    try
        return cholesky(Symmetric(H))
    catch err
        err isa PosDefException || rethrow()
    end
    n = size(H, 1)
    pos_sum = zero(T)
    pos_cnt = 0
    @inbounds for k in 1:n
        hk = H[k, k]
        if isfinite(hk) && hk > zero(T)
            pos_sum += hk
            pos_cnt += 1
        end
    end
    mean_pos = pos_cnt > 0 ? pos_sum / T(pos_cnt) : one(T)
    d = Vector{T}(undef, n)
    @inbounds for k in 1:n
        hk = H[k, k]
        d[k] = (isfinite(hk) && hk > zero(T)) ? hk : mean_pos
    end
    for lam in (T(1.0e-12), T(1.0e-10), T(1.0e-8), T(1.0e-6), T(1.0e-4))
        H_reg = H + sparse(1:n, 1:n, lam .* d, n, n)
        try
            return cholesky(Symmetric(H_reg))
        catch err
            err isa PosDefException || rethrow()
        end
    end
    throw(ErrorException("failed to factor Gauss-Newton precision matrix"))
end

function _bspline_1d_sensitivities(F_lu, grid::AbstractRange{T}, x::T) where {T}
    n = length(grid)
    i = _find_cell_index(grid, x)
    inv_h = inv(step(grid))
    b, db, _ = _bspline_basis_1d((x - grid[i]) * inv_h)
    v0 = zeros(T, n + 2)
    v1 = zeros(T, n + 2)
    @inbounds for a in 1:4
        v0[i + a - 1] = b[a]
        v1[i + a - 1] = db[a] * inv_h
    end
    s0 = F_lu' \ v0
    s1 = F_lu' \ v1
    return s0[2:(n + 1)], s1[2:(n + 1)]
end

function _build_odil_cov_2d(J::SparseMatrixCSC{T, Int}, ctx) where {T}
    chol = _factor_laplace_precision(J)
    F1 = lu(_bspline_nak_matrix(ctx.n1, T))
    F2 = lu(_bspline_nak_matrix(ctx.n2, T))
    return _ODILCovariance2D{T, typeof(chol), typeof(F1), typeof(F2)}(
        chol,
        F1,
        F2,
        ctx.n1,
        ctx.n2,
        ctx.n_unknowns,
        ctx.scales.psi_scale,
        ctx.scales.B0,
        ctx.scales.F0,
        ctx.offset_f,
        ctx.n_f_active,
    )
end

function _build_odil_cov_3d(J::SparseMatrixCSC{T, Int}, ctx, scale::T) where {T}
    chol = _factor_laplace_precision(J)
    F1 = lu(_bspline_nak_matrix(ctx.n1, T))
    F2 = lu(_bspline_nak_matrix(ctx.n2, T))
    F3 = lu(_bspline_nak_matrix(ctx.n3, T))
    return _ODILCovariance3D{T, typeof(chol), typeof(F1), typeof(F2), typeof(F3)}(
        chol, F1, F2, F3, ctx.n1, ctx.n2, ctx.n3, ctx.n_unknowns, scale
    )
end

function _require_odil_covariance(field)
    hasproperty(field.diagnostics, :covariance) &&
        field.diagnostics.covariance !== nothing &&
        return field.diagnostics.covariance
    throw(
        ArgumentError("solve with ODILSolver(; store_covariance = true) to compute covariance")
    )
end

function field_covariance(field::FluxField2D{T}, pos) where {T}
    cov = _require_odil_covariance(field)
    if field.geometry === :axisymmetric && length(pos) == 2
        all(isfinite, pos) || throw(ArgumentError("position must be finite"))
        R_in, Z_in = T(pos[1]), T(pos[2])
        xmin, xmax = first(field.xs), last(field.xs)
        ymin, ymax = first(field.ys), last(field.ys)
        tol = T(16) * eps(T) * max(xmax - xmin, ymax - ymin)
        (xmin - tol <= R_in <= xmax + tol && ymin - tol <= Z_in <= ymax + tol) ||
            throw(DomainError(pos, "position is outside the ODIL reconstruction domain"))
        u = clamp(R_in, xmin, xmax)
        v = clamp(Z_in, ymin, ymax)
        cphi, sphi = one(T), zero(T)
        psi_val = first(_eval_bspline_2d(field.spline_coeffs, field.xs, field.ys, u, v))
    else
        u_raw, v_raw, cphi_raw, sphi_raw, vals = _flux2d_terms_3d(field, pos)
        u, v = T(u_raw), T(v_raw)
        cphi, sphi = T(cphi_raw), T(sphi_raw)
        psi_val = T(vals[1])
    end

    wx0, wx1 = _bspline_1d_sensitivities(cov.F1, field.xs, u)
    wy0, wy1 = _bspline_1d_sensitivities(cov.F2, field.ys, v)
    n1, n2 = cov.n1, cov.n2
    G = zeros(T, cov.n_unknowns, 3)

    if field.geometry === :planar
        ps = cov.psi_scale
        @inbounds for j in 1:n2
            wy0j = wy0[j]
            wy1j = wy1[j]
            base = (j - 1) * n1
            for i in 1:n1
                idx = base + i
                G[idx, 1] = ps * wx0[i] * wy1j
                G[idx, 2] = -ps * wx1[i] * wy0j
            end
        end
        if field.toroidal_mode === :grid && cov.n_f_active > 0
            B0 = cov.B0
            off_f = cov.offset_f
            @inbounds for j in 1:n2
                wy0j = wy0[j]
                base = off_f + (j - 1) * n1
                for i in 1:n1
                    G[base + i, 3] = B0 * wx0[i] * wy0j
                end
            end
        elseif field.toroidal_mode === :Bz && !isempty(field.axial_coefficients)
            su = (psi_val - field.flux_offset) / field.flux_scale
            _, dBz_du, _ = _chebyshev_sum(field.axial_coefficients, su)
            @inbounds for j in 1:n2
                wy0j = wy0[j]
                base = (j - 1) * n1
                for i in 1:n1
                    G[base + i, 3] = dBz_du * wx0[i] * wy0j
                end
            end
            nf = cov.n_f_active
            cb = Vector{T}(undef, nf)
            cb_d1 = Vector{T}(undef, nf)
            cb_d2 = Vector{T}(undef, nf)
            _chebyshev_basis_vdd!(cb, cb_d1, cb_d2, nf - 1, su)
            B0 = cov.B0
            off_f = cov.offset_f
            @inbounds for k in 1:nf
                G[off_f + k, 3] = B0 * cb[k]
            end
        end
        Q = field.frame
    else
        inv_R = inv(u)
        ps_invR = cov.psi_scale * inv_R
        @inbounds for j in 1:n2
            wy0j = wy0[j]
            wy1j = wy1[j]
            base = (j - 1) * n1
            for i in 1:n1
                idx = base + i
                G[idx, 1] = -ps_invR * wx0[i] * wy1j
                G[idx, 3] = ps_invR * wx1[i] * wy0j
            end
        end
        if field.toroidal_mode === :grid && cov.n_f_active > 0
            F0_invR = cov.F0 * inv_R
            off_f = cov.offset_f
            @inbounds for j in 1:n2
                wy0j = wy0[j]
                base = off_f + (j - 1) * n1
                for i in 1:n1
                    G[base + i, 2] = F0_invR * wx0[i] * wy0j
                end
            end
        elseif field.toroidal_mode === :F && !isempty(field.axial_coefficients)
            su = (psi_val - field.flux_offset) / field.flux_scale
            _, dF_du, _ = _chebyshev_sum(field.axial_coefficients, su)
            dF_invR = dF_du * inv_R
            @inbounds for j in 1:n2
                wy0j = wy0[j]
                base = (j - 1) * n1
                for i in 1:n1
                    G[base + i, 2] = dF_invR * wx0[i] * wy0j
                end
            end
            nf = cov.n_f_active
            cb = Vector{T}(undef, nf)
            cb_d1 = Vector{T}(undef, nf)
            cb_d2 = Vector{T}(undef, nf)
            _chebyshev_basis_vdd!(cb, cb_d1, cb_d2, nf - 1, su)
            F0_invR = cov.F0 * inv_R
            off_f = cov.offset_f
            @inbounds for k in 1:nf
                G[off_f + k, 2] = F0_invR * cb[k]
            end
        end
        Q = @SMatrix [
            cphi -sphi zero(T);
            sphi cphi zero(T);
            zero(T) zero(T) one(T)
        ]
    end

    X = cov.chol \ G
    Σ_loc = SMatrix{3, 3, T, 9}(transpose(G) * X)
    Σ_B = Q * Σ_loc * transpose(Q)
    return SMatrix{3, 3, T, 9}(T(0.5) * (Σ_B + transpose(Σ_B)))
end

function field_covariance(field::ScalarPotentialField3D{T}, pos) where {T}
    cov = _require_odil_covariance(field)
    x_raw, y_raw, z_raw = _clamp_domain_3d(field.xs, field.ys, field.zs, pos, T)
    x, y, z = T(x_raw), T(y_raw), T(z_raw)
    wx0, wx1 = _bspline_1d_sensitivities(cov.F1, field.xs, x)
    wy0, wy1 = _bspline_1d_sensitivities(cov.F2, field.ys, y)
    wz0, wz1 = _bspline_1d_sensitivities(cov.F3, field.zs, z)
    n1, n2, n3 = cov.n1, cov.n2, cov.n3
    neg_sc = -cov.scale
    G = zeros(T, cov.n_unknowns, 3)
    @inbounds for k in 1:n3
        wz0k = wz0[k]
        wz1k = wz1[k]
        for j in 1:n2
            wy0j = wy0[j]
            wy1j = wy1[j]
            base = ((k - 1) * n2 + (j - 1)) * n1
            s_yz = neg_sc * wy0j * wz0k
            s_dy = neg_sc * wy1j * wz0k
            s_dz = neg_sc * wy0j * wz1k
            for i in 1:n1
                idx = base + i
                wx0i = wx0[i]
                G[idx, 1] = s_yz * wx1[i]
                G[idx, 2] = s_dy * wx0i
                G[idx, 3] = s_dz * wx0i
            end
        end
    end
    X = cov.chol \ G
    Σ_B = SMatrix{3, 3, T, 9}(transpose(G) * X)
    return SMatrix{3, 3, T, 9}(T(0.5) * (Σ_B + transpose(Σ_B)))
end

function field_covariance(field::VectorPotentialField3D{T}, pos) where {T}
    cov = _require_odil_covariance(field)
    x_raw, y_raw, z_raw = _clamp_domain_3d(field.xs, field.ys, field.zs, pos, T)
    x, y, z = T(x_raw), T(y_raw), T(z_raw)
    wx0, wx1 = _bspline_1d_sensitivities(cov.F1, field.xs, x)
    wy0, wy1 = _bspline_1d_sensitivities(cov.F2, field.ys, y)
    wz0, wz1 = _bspline_1d_sensitivities(cov.F3, field.zs, z)
    n1, n2, n3 = cov.n1, cov.n2, cov.n3
    n_nodes = n1 * n2 * n3
    off_y = n_nodes
    off_z = 2 * n_nodes
    sc = cov.scale
    G = zeros(T, cov.n_unknowns, 3)
    @inbounds for k in 1:n3
        wz0k = wz0[k]
        wz1k = wz1[k]
        for j in 1:n2
            wy0j = wy0[j]
            wy1j = wy1[j]
            base = ((k - 1) * n2 + (j - 1)) * n1
            d_x_fac = sc * wy0j * wz0k
            d_y_fac = sc * wy1j * wz0k
            d_z_fac = sc * wy0j * wz1k
            for i in 1:n1
                idx = base + i
                wx0i = wx0[i]
                gx = d_x_fac * wx1[i]
                gy = d_y_fac * wx0i
                gz = d_z_fac * wx0i
                # B = ∇ × A = (∂y Az - ∂z Ay, ∂z Ax - ∂x Az, ∂x Ay - ∂y Ax)
                G[idx, 2] = gz
                G[idx, 3] = -gy
                G[off_y + idx, 1] = -gz
                G[off_y + idx, 3] = gx
                G[off_z + idx, 1] = gy
                G[off_z + idx, 2] = -gx
            end
        end
    end
    X = cov.chol \ G
    Σ_B = SMatrix{3, 3, T, 9}(transpose(G) * X)
    return SMatrix{3, 3, T, 9}(T(0.5) * (Σ_B + transpose(Σ_B)))
end
