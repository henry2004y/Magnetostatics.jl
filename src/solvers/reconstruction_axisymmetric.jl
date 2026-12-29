struct _GridBins2D
    origin::NTuple{2, Int}
    dims::NTuple{2, Int}
    offsets::Vector{Int}
    indices::Vector{Int}
end

function _to_grid_bins_2d(bins::Dict{Tuple{Int, Int}, Vector{Int}})
    isempty(bins) && return _GridBins2D((0, 0), (0, 0), Int[1], Int[])
    min_r, min_z = typemax(Int), typemax(Int)
    max_r, max_z = typemin(Int), typemin(Int)
    total = 0
    for (cell, vec) in bins
        cr, cz = cell
        cr < min_r && (min_r = cr); cr > max_r && (max_r = cr)
        cz < min_z && (min_z = cz); cz > max_z && (max_z = cz)
        total += length(vec)
    end
    origin = (min_r, min_z)
    dims = (max_r - min_r + 1, max_z - min_z + 1)
    nr, _ = dims
    ncells = nr * dims[2]
    counts = zeros(Int, ncells)
    for (cell, vec) in bins
        cidx = (cell[2] - min_z) * nr + (cell[1] - min_r) + 1
        @inbounds counts[cidx] += length(vec)
    end
    offsets = Vector{Int}(undef, ncells + 1)
    offsets[1] = 1
    @inbounds for c in 1:ncells
        offsets[c + 1] = offsets[c] + counts[c]
    end
    indices = Vector{Int}(undef, total)
    fill!(counts, 0)
    for (cell, vec) in bins
        cidx = (cell[2] - min_z) * nr + (cell[1] - min_r) + 1
        pos = offsets[cidx] + counts[cidx]
        @inbounds for v in vec
            indices[pos] = v
            pos += 1
        end
        counts[cidx] += length(vec)
    end
    return _GridBins2D(origin, dims, offsets, indices)
end

"""
    AxisymmetricFieldReconstruction <: AbstractMagneticField

Continuous axisymmetric magnetic field reconstructed from sparse measurements
using a compactly supported Wendland C2 radial-basis expansion of the poloidal
flux `ψ(R, Z)` by default, optionally augmented with global vacuum
(homogeneous Grad–Shafranov) polynomial solutions, virtual external filaments,
and softened toroidal current elements that carry net plasma current.
The poloidal field is divergence-free by construction. The toroidal field is
fit independently when toroidal measurements are supplied.
Unlike [`FieldReconstruction3D`](@ref), this model assumes azimuthal symmetry
about the z axis and fits cylindrical probe components on an `(R, Z)` domain.
"""
struct AxisymmetricFieldReconstruction{T, D} <: AbstractMagneticField
    centers::Matrix{T}
    psi_coefficients::Vector{T}
    toroidal_coefficients::Vector{T}
    length_scale::T
    domain::NTuple{4, T}
    kernel::Symbol
    center_bins::Dict{Tuple{Int, Int}, Vector{Int}}
    grid_bins::_GridBins2D
    vacuum_coefficients::Vector{T}
    vacuum_degree::Int
    vacuum_scale::T
    filament_positions::Matrix{T}
    filament_currents::Vector{T}
    element_positions::Matrix{T}
    element_currents::Vector{T}
    element_width::T
    diagnostics::D
end

function AxisymmetricFieldReconstruction(
        centers::Matrix{T}, psi_coefficients::Vector{T}, toroidal_coefficients::Vector{T},
        length_scale::T, domain::NTuple{4, T}, kernel::Symbol,
        center_bins::Dict{Tuple{Int, Int}, Vector{Int}}
    ) where {T}
    return AxisymmetricFieldReconstruction(
        centers, psi_coefficients, toroidal_coefficients, length_scale, domain,
        kernel, center_bins, _to_grid_bins_2d(center_bins), T[], -1, one(T),
        zeros(T, 0, 2), T[], zeros(T, 0, 2), T[], one(T), nothing
    )
end

function AxisymmetricFieldReconstruction(
        centers::Matrix{T}, psi_coefficients::Vector{T}, toroidal_coefficients::Vector{T},
        length_scale::T, domain::NTuple{4, T}, kernel::Symbol,
        center_bins::Dict{Tuple{Int, Int}, Vector{Int}},
        vacuum_coefficients::Vector{T}, vacuum_degree::Int, vacuum_scale::T,
        filament_positions::Matrix{T}, filament_currents::Vector{T},
        element_positions::Matrix{T}, element_currents::Vector{T}, element_width::T
    ) where {T}
    return AxisymmetricFieldReconstruction(
        centers, psi_coefficients, toroidal_coefficients, length_scale, domain,
        kernel, center_bins, _to_grid_bins_2d(center_bins),
        vacuum_coefficients, vacuum_degree, vacuum_scale,
        filament_positions, filament_currents,
        element_positions, element_currents, element_width, nothing
    )
end

_n_vacuum_terms(degree::Int) = degree < 0 ? 0 : max(1, degree)

# The basis is traversed term by term: `f(k, ψ, ∂ψ/∂R, ∂ψ/∂Z, Δ*ψ)` is called for
# every column `k` that may be nonzero at `(R, Z)`, so that fitting and evaluation
# share one non-allocating implementation.

# Values and first derivatives of the constant and the degree `2:degree`
# polynomial solutions of `Δ*ψ = ∂²ψ/∂R² - (1/R)∂ψ/∂R + ∂²ψ/∂Z² = 0`, evaluated in
# coordinates normalized by `scale`. Each degree `n` contributes
# `Σ_j a_j R^(n-j) Z^j` with `a_(j+2) = -a_j m (m - 2) / ((j + 1)(j + 2))`,
# `m = n - j`, so even degrees are up-down symmetric and odd degrees antisymmetric.
function _foreach_vacuum_term(f::F, R, Z, offset, degree::Int, scale) where {F}
    degree < 0 && return nothing
    T = promote_type(typeof(R), typeof(Z), typeof(scale))
    x, z = R / scale, Z / scale
    f(offset + 1, one(T), zero(T), zero(T), zero(T))
    for n in 2:degree
        value, dR, dZ = zero(T), zero(T), zero(T)
        j = isodd(n) ? 1 : 0
        a = one(T)
        while n - j >= 2
            m = n - j
            value += a * x^m * z^j
            dR += a * m * x^(m - 1) * z^j / scale
            j > 0 && (dZ += a * j * x^m * z^(j - 1) / scale)
            a = -a * m * (m - 2) / ((j + 1) * (j + 2))
            j += 2
        end
        f(offset + n, value, dR, dZ, zero(T))
    end
    return nothing
end

function _vacuum_terms(R, Z, degree::Int, scale)
    T = promote_type(typeof(R), typeof(Z), typeof(scale))
    n_terms = _n_vacuum_terms(degree)
    values, dR, dZ = zeros(T, n_terms), zeros(T, n_terms), zeros(T, n_terms)
    _foreach_vacuum_term(R, Z, 0, degree, scale) do k, v, d_r, d_z, _
        values[k], dR[k], dZ[k] = v, d_r, d_z
    end
    return values, dR, dZ
end

# Flux `ψ`, `B_ρ`, `B_z` and `∂B_ρ/∂z` of a coaxial loop of radius `a` carrying
# `1/μ₀` amperes, at cylindrical radius `ρ` and height `z` above the loop plane.
function _unit_loop_terms(a, ρ, z)
    α2 = (a - ρ)^2 + z^2
    β2 = (a + ρ)^2 + z^2
    β = sqrt(β2)
    m = 4 * a * ρ / β2
    K, E = _ellipke(m)
    s2 = a^2 + ρ^2 + z^2
    psi = sqrt(a * ρ / m) * ((1 - m / 2) * K - E) / π
    B_z = (K + (a^2 - ρ^2 - z^2) / α2 * E) / (2π * β)
    P = z / (2π * ρ * β)
    G = s2 / α2
    B_ρ = P * (-K + G * E)
    dK = (E - (1 - m) * K) / (2m * (1 - m))
    dE = (E - K) / (2m)
    dm = -8 * a * ρ * z / β2^2
    dP = (1 / β - z^2 / (β * β2)) / (2π * ρ)
    dG = 2z / α2 - 2z * s2 / α2^2
    dB_ρ = dP * (-K + G * E) + P * (-dK * dm + dG * E + G * dE * dm)
    return psi, B_ρ, B_z, dB_ρ
end

# Poloidal flux and its derivatives for coaxial filaments carrying `1/μ₀` amperes,
# so that the fitted coefficients are `μ₀ I` and comparable in scale to the flux.
# Filaments lie outside the domain, so `Δ*ψ = 0`.
function _foreach_filament_term(f::F, R, Z, offset, filaments) where {F}
    T = promote_type(typeof(R), typeof(Z), eltype(filaments))
    for k in axes(filaments, 1)
        psi, B_ρ, B_z, _ = _unit_loop_terms(filaments[k, 1], R, Z - filaments[k, 2])
        f(offset + k, psi, R * B_z, -R * B_ρ, zero(T))
    end
    return nothing
end

# Flux, its first derivatives and `Δ*ψ` for softened toroidal current elements
# carrying `1/μ₀` amperes. Each element is the loop flux evaluated at the shifted
# height `Zₖ + √((Z - Zₖ)² + ε²)`, which is smooth everywhere, carries the full
# current and reduces to the loop field far from the element. Near the element,
# `J_ϕ ≈ (I/π) ε² / (d² + ε²)²`.
function _foreach_element_term(f::F, R, Z, offset, elements, width) where {F}
    ε2 = width^2
    for k in axes(elements, 1)
        ΔZ = Z - elements[k, 2]
        u = sqrt(ΔZ^2 + ε2)
        psi, B_ρ, B_z, dB_ρ = _unit_loop_terms(elements[k, 1], R, u)
        f(
            offset + k, psi, R * B_z, -R * B_ρ * ΔZ / u,
            ε2 * R / u^2 * (dB_ρ - B_ρ / u)
        )
    end
    return nothing
end

function _element_terms(R, Z, elements, width)
    T = promote_type(typeof(R), typeof(Z), eltype(elements), typeof(width))
    n = size(elements, 1)
    values, dR, dZ, delta = zeros(T, n), zeros(T, n), zeros(T, n), zeros(T, n)
    _foreach_element_term(R, Z, 0, elements, width) do k, v, d_r, d_z, gs
        values[k], dR[k], dZ[k], delta[k] = v, d_r, d_z, gs
    end
    return values, dR, dZ, delta
end

function _build_center_bins(centers, domain, length_scale)
    Rmin, _, Zmin, _ = domain
    bins = Dict{Tuple{Int, Int}, Vector{Int}}()
    for i in axes(centers, 1)
        cell = (
            floor(Int, (centers[i, 1] - Rmin) / length_scale),
            floor(Int, (centers[i, 2] - Zmin) / length_scale),
        )
        push!(get!(bins, cell, Int[]), i)
    end
    return bins
end

@inline function _rbf_kernel_terms(dr, dz, R, length_scale, inv_scale2, kernel::Symbol)
    T = promote_type(typeof(dr), typeof(dz), typeof(R), typeof(inv_scale2))
    d2 = muladd(dr, dr, dz * dz)
    if kernel === :gaussian
        u = d2 * inv_scale2
        value = exp(-T(0.5) * u)
        val_s2 = value * inv_scale2
        d_r = -dr * val_s2
        d_z = -dz * val_s2
        delta = (u - T(2)) * val_s2 - d_r / R
        return true, T(value), T(d_r), T(d_z), T(delta)
    elseif kernel === :wendland_c2
        q2 = d2 * inv_scale2
        q2 >= one(T) && return false, zero(T), zero(T), zero(T), zero(T)
        q = sqrt(q2)
        one_minus_q = one(T) - q
        omq2 = one_minus_q * one_minus_q
        value = (omq2 * omq2) * muladd(T(4), q, one(T))
        phi_prime_over_q = -T(20) * (omq2 * one_minus_q)
        d_r = phi_prime_over_q * dr * inv_scale2
        d_z = phi_prime_over_q * dz * inv_scale2
        radial_hessian = -T(20) * omq2 * muladd(-T(4), q, one(T)) * inv_scale2
        tangential_hessian = phi_prime_over_q * inv_scale2
        delta = radial_hessian + tangential_hessian - d_r / R
        return true, T(value), T(d_r), T(d_z), T(delta)
    end
    throw(ArgumentError("kernel must be :wendland_c2 or :gaussian"))
end

@inline function _rbf_term(
        f::F, i, R, Z, centers, length_scale, inv_scale2, kernel
    ) where {F}
    supported, value, d_r, d_z, delta = _rbf_kernel_terms(
        R - centers[i, 1], Z - centers[i, 2], R, length_scale, inv_scale2, kernel
    )
    supported && f(i, value, d_r, d_z, delta)
    return nothing
end

function _foreach_rbf_term(
        f::F, R, Z, centers, length_scale, kernel,
        domain = nothing, grid_bins::Union{Nothing, _GridBins2D} = nothing
    ) where {F}
    inv_scale2 = inv(length_scale^2)
    if kernel === :wendland_c2 && grid_bins !== nothing && !isempty(grid_bins.indices)
        Rmin, _, Zmin, _ = domain
        ir0 = floor(Int, (R - Rmin) / length_scale) - grid_bins.origin[1] + 1
        iz0 = floor(Int, (Z - Zmin) / length_scale) - grid_bins.origin[2] + 1
        nr, nz = grid_bins.dims
        @inbounds for iz in max(1, iz0 - 1):min(nz, iz0 + 1)
            zoff = (iz - 1) * nr
            for ir in max(1, ir0 - 1):min(nr, ir0 + 1)
                cidx = zoff + ir
                for ptr in grid_bins.offsets[cidx]:(grid_bins.offsets[cidx + 1] - 1)
                    _rbf_term(
                        f, grid_bins.indices[ptr], R, Z, centers,
                        length_scale, inv_scale2, kernel
                    )
                end
            end
        end
    else
        for i in axes(centers, 1)
            _rbf_term(f, i, R, Z, centers, length_scale, inv_scale2, kernel)
        end
    end
    return nothing
end

function _rbf_terms(
        R, Z, centers, length_scale, kernel, domain = nothing, grid_bins = nothing
    )
    buffer = _TermBuffer{
        promote_type(typeof(R), typeof(Z), eltype(centers), typeof(length_scale)),
    }()
    _foreach_rbf_term(buffer, R, Z, centers, length_scale, kernel, domain, grid_bins)
    n = size(centers, 1)
    sparse_terms(values) = sparsevec(buffer.indices, values, n)
    return sparse_terms(buffer.values), sparse_terms(buffer.dR),
        sparse_terms(buffer.dZ), sparse_terms(buffer.delta)
end

# `basis` is either an `AxisymmetricFieldReconstruction` or a named tuple with the
# same basis property names. Columns are ordered as RBF centers, vacuum terms,
# filaments and current elements. With `flux = false` only `Δ*ψ` is required, so
# the current-free vacuum and filament terms are skipped.
function _foreach_basis_term(f::F, basis, R, Z; flux::Bool = true) where {F}
    centers = basis.centers
    _foreach_rbf_term(
        f, R, Z, centers, basis.length_scale, basis.kernel, basis.domain,
        basis.grid_bins
    )
    offset = size(centers, 1)
    if flux
        _foreach_vacuum_term(f, R, Z, offset, basis.vacuum_degree, basis.vacuum_scale)
    end
    offset += _n_vacuum_terms(basis.vacuum_degree)
    flux && _foreach_filament_term(f, R, Z, offset, basis.filament_positions)
    offset += size(basis.filament_positions, 1)
    _foreach_element_term(
        f, R, Z, offset, basis.element_positions, basis.element_width
    )
    return nothing
end

struct _TermBuffer{T}
    indices::Vector{Int}
    values::Vector{T}
    dR::Vector{T}
    dZ::Vector{T}
    delta::Vector{T}
end

function _TermBuffer{T}(cap::Int = 0) where {T}
    indices = Int[]
    values = T[]
    dR = T[]
    dZ = T[]
    delta = T[]
    if cap > 0
        sizehint!(indices, cap)
        sizehint!(values, cap)
        sizehint!(dR, cap)
        sizehint!(dZ, cap)
        sizehint!(delta, cap)
    end
    return _TermBuffer{T}(indices, values, dR, dZ, delta)
end

@inline function (buffer::_TermBuffer)(k, value, dR, dZ, delta)
    push!(buffer.indices, k)
    push!(buffer.values, value)
    push!(buffer.dR, dR)
    push!(buffer.dZ, dZ)
    push!(buffer.delta, delta)
    return nothing
end

function _collect_basis_terms!(buffer::_TermBuffer, basis, R, Z; flux::Bool = true)
    empty!(buffer.indices)
    empty!(buffer.values)
    empty!(buffer.dR)
    empty!(buffer.dZ)
    empty!(buffer.delta)
    _foreach_basis_term(buffer, basis, R, Z; flux)
    return buffer
end

# Sums of `(ψ, ∂ψ/∂R, ∂ψ/∂Z, Δ*ψ)` with the poloidal coefficients and of
# `(F, ∂F/∂R, ∂F/∂Z)` with the toroidal RBF coefficients, where `B_ϕ = F`.
function _basis_sums(
        field::AxisymmetricFieldReconstruction, R_in, Z_in; flux::Bool = true
    )
    T = promote_type(eltype(field.psi_coefficients), typeof(R_in), typeof(Z_in))
    R = T(R_in)
    Z = T(Z_in)
    centers = field.centers
    psi_c = field.psi_coefficients
    tor_c = field.toroidal_coefficients
    scale = field.length_scale
    inv_scale2 = inv(scale^2)
    kernel = field.kernel

    s_psi = zero(T); s_dR = zero(T); s_dZ = zero(T); s_delta = zero(T)
    s_F = zero(T); s_dFR = zero(T); s_dFZ = zero(T)

    if kernel === :wendland_c2
        gb = field.grid_bins
        if !isempty(gb.indices)
            Rmin, _, Zmin, _ = field.domain
            ir0 = floor(Int, (R - Rmin) / scale) - gb.origin[1] + 1
            iz0 = floor(Int, (Z - Zmin) / scale) - gb.origin[2] + 1
            nr, nz = gb.dims
            @inbounds for iz in max(1, iz0 - 1):min(nz, iz0 + 1)
                zoff = (iz - 1) * nr
                for ir in max(1, ir0 - 1):min(nr, ir0 + 1)
                    cidx = zoff + ir
                    for ptr in gb.offsets[cidx]:(gb.offsets[cidx + 1] - 1)
                        i = gb.indices[ptr]
                        supported, val, dR, dZ, delta = _rbf_kernel_terms(
                            R - centers[i, 1], Z - centers[i, 2], R, scale, inv_scale2,
                            kernel
                        )
                        supported || continue
                        c = psi_c[i]
                        t = tor_c[i]
                        s_psi += c * val; s_dR += c * dR; s_dZ += c * dZ
                        s_delta += c * delta
                        s_F += t * val; s_dFR += t * dR; s_dFZ += t * dZ
                    end
                end
            end
        end
    else
        @inbounds for i in axes(centers, 1)
            supported, val, dR, dZ, delta = _rbf_kernel_terms(
                R - centers[i, 1], Z - centers[i, 2], R, scale, inv_scale2, kernel
            )
            supported || continue
            c = psi_c[i]
            t = tor_c[i]
            s_psi += c * val; s_dR += c * dR; s_dZ += c * dZ; s_delta += c * delta
            s_F += t * val; s_dFR += t * dR; s_dFZ += t * dZ
        end
    end

    if flux && field.vacuum_degree >= 0
        vac = field.vacuum_coefficients
        vscale = field.vacuum_scale
        x, z = R / vscale, Z / vscale
        @inbounds s_psi += vac[1]
        @inbounds for n in 2:field.vacuum_degree
            value = zero(T); dR = zero(T); dZ = zero(T)
            j = isodd(n) ? 1 : 0
            a = one(T)
            while n - j >= 2
                m = n - j
                value += a * x^m * z^j
                dR += a * m * x^(m - 1) * z^j / vscale
                j > 0 && (dZ += a * j * x^m * z^(j - 1) / vscale)
                a = -a * m * (m - 2) / ((j + 1) * (j + 2))
                j += 2
            end
            cv = vac[n]
            s_psi += cv * value
            s_dR += cv * dR
            s_dZ += cv * dZ
        end
    end

    if flux
        filaments = field.filament_positions
        fcurrents = field.filament_currents
        @inbounds for k in eachindex(fcurrents)
            psi, B_ρ, B_z, _ = _unit_loop_terms(filaments[k, 1], R, Z - filaments[k, 2])
            cf = T(μ₀) * fcurrents[k]
            s_psi += cf * psi
            s_dR += cf * R * B_z
            s_dZ -= cf * R * B_ρ
        end
    end

    elements = field.element_positions
    ecurrents = field.element_currents
    if !isempty(ecurrents)
        ε2 = field.element_width^2
        @inbounds for k in eachindex(ecurrents)
            ΔZ = Z - elements[k, 2]
            u = sqrt(ΔZ^2 + ε2)
            psi, B_ρ, B_z, dB_ρ = _unit_loop_terms(elements[k, 1], R, u)
            ce = T(μ₀) * ecurrents[k]
            s_psi += ce * psi
            s_dR += ce * R * B_z
            s_dZ -= ce * R * B_ρ * ΔZ / u
            s_delta += ce * ε2 * R / u^2 * (dB_ρ - B_ρ / u)
        end
    end

    return SVector{7, T}(s_psi, s_dR, s_dZ, s_delta, s_F, s_dFR, s_dFZ)
end

# Weighted least-squares rows `A[i, J] = V / σᵢ`, `b[i] = targetᵢ / σᵢ` in
# coordinate or preallocated dense format.
struct _FitRows{T}
    I::Vector{Int}
    J::Vector{Int}
    V::Vector{T}
    b::Vector{T}
end

function _FitRows{T}(row_cap::Int = 0, nnz_cap::Int = 0) where {T}
    I = Int[]
    J = Int[]
    V = T[]
    b = T[]
    if nnz_cap > 0
        sizehint!(I, nnz_cap)
        sizehint!(J, nnz_cap)
        sizehint!(V, nnz_cap)
    end
    row_cap > 0 && sizehint!(b, row_cap)
    return _FitRows{T}(I, J, V, b)
end

_row_count(rows::_FitRows) = length(rows.b)

function _push_row!(rows::_FitRows, indices, terms, factor, target, ncolumns)
    row = length(rows.b) + 1
    @inbounds for p in eachindex(indices, terms)
        k = indices[p]
        k <= ncolumns || continue
        value = factor * terms[p]
        iszero(value) && continue
        push!(rows.I, row)
        push!(rows.J, k)
        push!(rows.V, value)
    end
    push!(rows.b, target)
    return nothing
end

mutable struct _DenseFitRows{T}
    const A::Matrix{T}
    const b::Vector{T}
    nrows::Int
end

function _DenseFitRows{T}(max_rows::Int, ncolumns::Int) where {T}
    return _DenseFitRows{T}(
        zeros(T, max_rows + ncolumns, ncolumns),
        zeros(T, max_rows + ncolumns),
        0
    )
end

_row_count(rows::_DenseFitRows) = rows.nrows

@inline function _push_row!(
        rows::_DenseFitRows{T}, indices, terms, factor, target, ncolumns
    ) where {T}
    row = rows.nrows + 1
    rows.nrows = row
    A = rows.A
    @inbounds for p in eachindex(indices, terms)
        k = indices[p]
        k <= ncolumns && (A[row, k] = factor * terms[p])
    end
    @inbounds rows.b[row] = target
    return nothing
end

function _append_weighted_row!(
        rows, indices, terms, factor, target, uncertainty,
        ncolumns = typemax(Int)
    )
    isfinite(target) || return nothing
    isfinite(uncertainty) && uncertainty > 0 ||
        throw(ArgumentError("uncertainties must be finite and positive"))
    weight = inv(uncertainty)
    _push_row!(rows, indices, terms, factor * weight, target * weight, ncolumns)
    return nothing
end

# Sparse QR is slower and uses more memory than dense QR once the design matrix is
# mostly filled, e.g. for the global Gaussian kernel or many current elements.
function _qr_design_matrix(A::SparseMatrixCSC, algorithm)
    algorithm isa QRFactorization && 3 * nnz(A) > length(A) || return A
    return Matrix(A)
end

function _qr_covariance(A, n_obs::Int, basis, ::Type{T}) where {T}
    n_coeff = size(A, 2)
    n_obs == 0 && return zeros(T, n_coeff, n_coeff)
    basis !== nothing && size(basis, 2) == 0 && return zeros(T, n_coeff, n_coeff)
    Az = basis === nothing ? Matrix(A) : Matrix(A * basis)
    F = qr(Az)
    Q_dense = Matrix(F.Q)
    K_u = UpperTriangular(F.R) \ transpose(@view Q_dense[1:n_obs, :])
    K = basis === nothing ? K_u : basis * K_u
    return Matrix{T}(Symmetric(K * transpose(K)))
end

function _spmv_csc!(y, x, u, A, t)
    T = eltype(y)
    fill!(y, zero(T))
    rv, nzv = rowvals(A), nonzeros(A)
    @inbounds for j in 1:size(A, 2)
        xj = x[j]
        iszero(xj) && continue
        for ptr in nzrange(A, j)
            y[rv[ptr]] += nzv[ptr] * xj
        end
    end
    return y
end

function _spmv_csc_t!(x, y, u, A, t)
    T = eltype(x)
    rv, nzv = rowvals(A), nonzeros(A)
    @inbounds for j in 1:size(A, 2)
        s = zero(T)
        @simd for ptr in nzrange(A, j)
            s += nzv[ptr] * y[rv[ptr]]
        end
        x[j] = s
    end
    return x
end

function _subtract_obs!(res::Vector{T}, A::Matrix{T}, u::Vector{T}, nrows::Int) where {T}
    mul!(res, @view(A[1:nrows, :]), u, one(T), -one(T))
    return res
end

function _subtract_obs!(
        res::Vector{T}, A::SparseMatrixCSC{T, Int}, u::Vector{T}, nrows::Int
    ) where {T}
    rv, nzv = rowvals(A), nonzeros(A)
    @inbounds for j in 1:size(A, 2)
        uj = u[j]
        for ptr in nzrange(A, j)
            r = rv[ptr]
            r > nrows && break
            res[r] -= nzv[ptr] * uj
        end
    end
    return res
end

function _obs_residual_norm(A, b::Vector{T}, u::Vector{T}, nrows::Int) where {T}
    nrows == 0 && return zero(T)
    res = copyto!(Vector{T}(undef, nrows), 1, b, 1, nrows)
    _subtract_obs!(res, A, u, nrows)
    return norm(res)
end

function _solve_fit_system(
        A, b::Vector{T}, nrows::Int, ncoefficients::Int, exact::_FitRows{T},
        algorithm, store_covariance::Bool
    ) where {T}
    if isempty(exact.b)
        u = if A isa SparseMatrixCSC && algorithm isa LinearSolve.KrylovJL
            if _use_threads(nnz(A), 32_768)
                op = LinearSolve.FunctionOperator(
                    _spmv_pair_fwd!, zeros(T, ncoefficients), zeros(T, size(A, 1));
                    op_adjoint = _spmv_pair_adj!, p = (A, SparseMatrixCSC(A')),
                    isinplace = true, isconstant = true
                )
                LinearSolve.solve(LinearProblem(op, b), algorithm).u
            else
                op = LinearSolve.FunctionOperator(
                    _spmv_csc!, zeros(T, ncoefficients), zeros(T, size(A, 1));
                    op_adjoint = _spmv_csc_t!, p = A, isinplace = true, isconstant = true
                )
                LinearSolve.solve(LinearProblem(op, b), algorithm).u
            end
        else
            LinearSolve.solve(LinearProblem(A, b), algorithm).u
        end
        cov = store_covariance ? _qr_covariance(A, nrows, nothing, T) : nothing
        return u, cov, _obs_residual_norm(A, b, u, nrows)
    end

    C = zeros(T, length(exact.b), ncoefficients)
    for (i, j, v) in zip(exact.I, exact.J, exact.V)
        C[i, j] = v
    end
    d = exact.b
    particular = pinv(C) * d
    residual = norm(C * particular - d, Inf)
    tolerance = 100 * eps(T) * max(norm(d, Inf), one(T))
    residual <= tolerance ||
        throw(ArgumentError("exact boundary flux constraints are inconsistent"))

    nullspace_basis = nullspace(C)
    if size(nullspace_basis, 2) == 0
        cov = store_covariance ? zeros(T, ncoefficients, ncoefficients) : nothing
        return particular, cov, _obs_residual_norm(A, b, particular, nrows)
    end
    reduced = A * nullspace_basis
    correction = LinearSolve.solve(
        LinearProblem(reduced, b - A * particular), algorithm
    ).u
    u = particular + nullspace_basis * correction
    cov = store_covariance ? _qr_covariance(A, nrows, nullspace_basis, T) : nothing
    return u, cov, _obs_residual_norm(A, b, u, nrows)
end

function _fit_rbf_with_cov(
        rows::_FitRows{T}, regularization, ncoefficients, exact::_FitRows{T},
        algorithm, store_covariance::Bool
    ) where {T}
    nrows = length(rows.b)
    regularization_weight = sqrt(regularization)
    append!(rows.I, (nrows + 1):(nrows + ncoefficients))
    append!(rows.J, 1:ncoefficients)
    append!(rows.V, Iterators.repeated(regularization_weight, ncoefficients))
    A = sparse(rows.I, rows.J, rows.V, nrows + ncoefficients, ncoefficients)
    A = _qr_design_matrix(A, algorithm)
    append!(rows.b, Iterators.repeated(zero(T), ncoefficients))
    return _solve_fit_system(
        A, rows.b, nrows, ncoefficients, exact, algorithm, store_covariance
    )
end

function _fit_rbf_with_cov(
        rows::_DenseFitRows{T}, regularization, ncoefficients, exact::_FitRows{T},
        algorithm, store_covariance::Bool
    ) where {T}
    nrows = rows.nrows
    regularization_weight = sqrt(regularization)
    A = rows.A
    @inbounds for j in 1:ncoefficients
        A[nrows + j, j] = regularization_weight
    end
    return _solve_fit_system(
        A, rows.b, nrows, ncoefficients, exact, algorithm, store_covariance
    )
end

function _validate_rz_positions(positions, domain, name)
    size(positions, 2) == 2 ||
        throw(ArgumentError("$name must have columns (R, Z)"))
    all(isfinite, positions) || throw(ArgumentError("$name must be finite"))
    Rmin, Rmax, Zmin, Zmax = domain
    all(Rmin .<= positions[:, 1] .<= Rmax) ||
        throw(ArgumentError("$name radii must lie inside domain"))
    all(Zmin .<= positions[:, 2] .<= Zmax) ||
        throw(ArgumentError("$name heights must lie inside domain"))
    return nothing
end

function _median_spacing(points, fallback)
    n = size(points, 1)
    n < 2 && return fallback
    nearest = map(1:n) do i
        minimum(
            hypot(points[i, 1] - points[j, 1], points[i, 2] - points[j, 2])
                for j in 1:n if j != i
        )
    end
    spacing = sort(nearest)[cld(n, 2)]
    return spacing > 0 ? spacing : fallback
end

function _default_rbf_centers(domain, nsamples, ::Type{T}) where {T}
    Rmin, Rmax, Zmin, Zmax = domain
    nside = max(2, ceil(Int, sqrt(nsamples)))
    Rs = range(Rmin, Rmax; length = nside)
    Zs = range(Zmin, Zmax; length = nside)
    return reduce(vcat, [reshape(T[R, Z], 1, 2) for R in Rs for Z in Zs])
end

function _populate_fit_rows!(
        psi_rows::P, toroidal_rows::R, exact_boundary_rows::_FitRows{T}, basis,
        ncenters::Int, n_psi::Int, sample_positions::Matrix{T}, observed::Matrix{T},
        uncertainty_values::Matrix{T}, boundary_positions, boundary_flux, bdy_sigma,
        current_positions, current_density, cur_sigma
    ) where {T, P, R}
    terms = _TermBuffer{T}(n_psi)
    @inbounds for i in axes(sample_positions, 1)
        Rp, Zp = sample_positions[i, 1], sample_positions[i, 2]
        _collect_basis_terms!(terms, basis, Rp, Zp)
        for component in 1:3
            target = observed[i, component]
            isfinite(target) || continue
            sigma = uncertainty_values[i, component]
            if component == 1
                _append_weighted_row!(
                    psi_rows, terms.indices, terms.dZ, -inv(Rp), target, sigma
                )
            elseif component == 2
                _append_weighted_row!(
                    toroidal_rows, terms.indices, terms.values, one(T), target, sigma,
                    ncenters
                )
            else
                _append_weighted_row!(
                    psi_rows, terms.indices, terms.dR, inv(Rp), target, sigma
                )
            end
        end
    end

    if boundary_positions !== nothing
        for i in eachindex(boundary_flux)
            _collect_basis_terms!(
                terms, basis, T(boundary_positions[i, 1]), T(boundary_positions[i, 2])
            )
            if bdy_sigma === nothing
                isfinite(boundary_flux[i]) ||
                    throw(ArgumentError("boundary_flux must be finite"))
                _push_row!(
                    exact_boundary_rows, terms.indices, terms.values, one(T),
                    T(boundary_flux[i]), typemax(Int)
                )
            else
                _append_weighted_row!(
                    psi_rows, terms.indices, terms.values, one(T),
                    T(boundary_flux[i]), bdy_sigma[i]
                )
            end
        end
    end

    if current_positions !== nothing
        for i in eachindex(current_density)
            Rc, Zc = T(current_positions[i, 1]), T(current_positions[i, 2])
            _collect_basis_terms!(terms, basis, Rc, Zc; flux = false)
            target = -T(μ₀) * Rc * T(current_density[i])
            _append_weighted_row!(
                psi_rows, terms.indices, terms.delta, one(T), target,
                T(μ₀) * Rc * cur_sigma[i]
            )
        end
    end
    return nothing
end

"""
    reconstruct_axisymmetric_field(positions, B_observed; domain, length_scale,
                                   regularization, uncertainties, algorithm, ...)

Fit a continuous axisymmetric field to sparse magnetic-field samples. `positions`
is an `n × 2` matrix of `(R, Z)` coordinates and `B_observed` is an `n × 3`
matrix of cylindrical `(B_R, B_ϕ, B_Z)` components. Non-finite field components
are treated as missing measurements. The default `:wendland_c2` kernel has
support radius `length_scale` and produces a sparse design matrix; `:gaussian`
selects a global Gaussian basis. The default iterative algorithm is LSMR and can
be customized with `algorithm`.

`vacuum_degree = N` augments the local basis with the constant and the
degree `2:N` polynomial solutions of `Δ*ψ = 0` (current-free fields such as a
uniform `B_Z`, quadrupole, and hexapole components, normalized by `Rmax`).
These global terms capture the smooth field from distant coils that a compact
basis alone represents poorly; the radial basis then models local currents.

`filament_positions` is an `m × 2` matrix of `(R, Z)` locations, outside the
domain, of virtual coaxial current filaments whose currents are fit
(method of fundamental solutions). Each filament field is current-free inside the
domain, so they efficiently represent fields from nearby external coils; place
them between the domain and the real sources, e.g. on a curve surrounding the
domain. Fitted currents are stored in `filament_currents` [A].

`current_element_positions` is an `m × 2` matrix of `(R, Z)` locations of
softened toroidal current elements whose currents are fit and stored in
`element_currents` [A]. Each element is a coaxial loop with a smooth core of
width `current_element_width` (default: median nearest-neighbor spacing of the
elements), with current density `J_ϕ ≈ (I/π) ε² / (d² + ε²)²` and the vacuum loop
field far away. Unlike radial basis functions, elements carry net toroidal current,
so `sum(field.element_currents)` estimates the plasma current. Place them on a
grid covering the region where plasma current may flow, with spacing comparable
to the smallest current structure.

`boundary_positions` and `boundary_flux` impose exact poloidal-flux constraints.
Supply `boundary_uncertainties` to treat them as weighted observations instead.
`current_positions` and `current_density` add toroidal-current samples
through the Grad–Shafranov equation, weighted by `current_uncertainties` in the
same units as `current_density` (A/m²). Setting `current_density` to zero at
collocation points imposes a vacuum prior; a loose uncertainty (comparable to the
expected plasma current density) instead acts as a minimum-current regularization.
Compactly supported `ψ` bumps carry no net toroidal current, so for fields with
a distributed plasma current add current elements (or use the `:gaussian`
kernel, whose wide tails can place return currents outside the domain). The fitted
current density is available through `current_density(field, pos)`. The domain is
`(Rmin, Rmax, Zmin, Zmax)`;
evaluation outside it throws `DomainError`. Singular sources such as coil
filaments cannot be represented and should lie outside the domain. The default
current uncertainty is `1` A/m². Exact boundary constraints currently
use a dense null-space reduction; pass boundary uncertainties for the scalable
iterative path. Pass `store_covariance = true` to store the frequentist parameter
covariance in `field.diagnostics.coefficient_covariance` for use with
[`field_covariance`](@ref).
"""
function reconstruct_axisymmetric_field(
        positions::AbstractMatrix{<:Real}, B_observed::AbstractMatrix{<:Real};
        domain, length_scale, regularization = 1.0e-8,
        uncertainties = ones(size(B_observed)),
        algorithm = KrylovJL_LSMR(),
        kernel = :wendland_c2,
        basis_centers = nothing,
        boundary_positions = nothing, boundary_flux = nothing,
        boundary_uncertainties = nothing,
        current_positions = nothing, current_density = nothing,
        current_uncertainties = nothing,
        vacuum_degree::Union{Nothing, Integer} = nothing,
        filament_positions = nothing,
        current_element_positions = nothing,
        current_element_width = nothing,
        store_covariance::Bool = false
    )
    size(positions, 2) == 2 ||
        throw(ArgumentError("positions must have columns (R, Z)"))
    size(B_observed) == (size(positions, 1), 3) ||
        throw(ArgumentError("B_observed must have columns (B_R, B_ϕ, B_Z)"))
    size(uncertainties) == size(B_observed) ||
        throw(ArgumentError("uncertainties must have the same size as B_observed"))
    length(domain) == 4 ||
        throw(ArgumentError("domain must be (Rmin, Rmax, Zmin, Zmax)"))

    T = promote_type(Float64, eltype(positions), eltype(B_observed), typeof(length_scale))
    domain_t = T.(domain)
    Rmin, Rmax, Zmin, Zmax = domain_t
    all(isfinite, domain_t) && Rmin > 0 && Rmax > Rmin && Zmax > Zmin ||
        throw(ArgumentError("domain must have Rmin > 0, Rmax > Rmin, Zmax > Zmin"))
    isfinite(length_scale) && length_scale > 0 ||
        throw(ArgumentError("length_scale must be finite and positive"))
    isfinite(regularization) && regularization > 0 ||
        throw(ArgumentError("regularization must be finite and positive"))
    kernel in (:wendland_c2, :gaussian) ||
        throw(ArgumentError("kernel must be :wendland_c2 or :gaussian"))

    sample_positions = Matrix{T}(positions)
    observed = Matrix{T}(B_observed)
    uncertainty_values = Matrix{T}(uncertainties)
    domain_typed = (Rmin, Rmax, Zmin, Zmax)
    _validate_rz_positions(sample_positions, domain_typed, "positions")

    centers = basis_centers === nothing ?
        _default_rbf_centers(domain_typed, size(sample_positions, 1), T) :
        Matrix{T}(basis_centers)
    _validate_rz_positions(centers, domain_typed, "basis_centers")
    size(centers, 1) > 0 || throw(ArgumentError("at least one basis center is required"))
    center_bins = _build_center_bins(centers, domain_typed, T(length_scale))
    grid_bins = _to_grid_bins_2d(center_bins)
    vacuum_degree_int = vacuum_degree === nothing ? -1 : Int(vacuum_degree)
    vacuum_degree_int >= 0 || vacuum_degree === nothing ||
        throw(ArgumentError("vacuum_degree must be nonnegative"))
    vacuum_scale = Rmax
    filaments = filament_positions === nothing ? zeros(T, 0, 2) :
        Matrix{T}(filament_positions)
    size(filaments, 2) == 2 ||
        throw(ArgumentError("filament_positions must have columns (R, Z)"))
    all(isfinite, filaments) && all(>(0), view(filaments, :, 1)) ||
        throw(ArgumentError("filament_positions must be finite with R > 0"))
    any(
        Rmin <= filaments[k, 1] <= Rmax && Zmin <= filaments[k, 2] <= Zmax
            for k in axes(filaments, 1)
    ) && throw(ArgumentError("filament_positions must lie outside the domain"))
    elements = current_element_positions === nothing ? zeros(T, 0, 2) :
        Matrix{T}(current_element_positions)
    size(elements, 2) == 2 ||
        throw(ArgumentError("current_element_positions must have columns (R, Z)"))
    all(isfinite, elements) && all(>(0), view(elements, :, 1)) ||
        throw(ArgumentError("current_element_positions must be finite with R > 0"))
    width = current_element_width === nothing ?
        _median_spacing(elements, T(length_scale)) : current_element_width
    isfinite(width) && width > 0 ||
        throw(ArgumentError("current_element_width must be finite and positive"))
    element_width = T(width)
    ncenters = size(centers, 1)
    n_vacuum = _n_vacuum_terms(vacuum_degree_int)
    n_filaments = size(filaments, 1)
    basis = (;
        centers, length_scale = T(length_scale), kernel, domain = domain_typed,
        grid_bins, vacuum_degree = vacuum_degree_int, vacuum_scale,
        filament_positions = filaments, element_positions = elements, element_width,
    )

    bdy_sigma = if boundary_positions !== nothing || boundary_flux !== nothing
        boundary_positions !== nothing && boundary_flux !== nothing ||
            throw(
            ArgumentError(
                "boundary_positions and boundary_flux must be given together"
            )
        )
        size(boundary_positions, 1) == length(boundary_flux) ||
            throw(ArgumentError("boundary_positions and boundary_flux lengths differ"))
        _validate_rz_positions(boundary_positions, domain_typed, "boundary_positions")
        sigma = boundary_uncertainties === nothing ? nothing : T.(boundary_uncertainties)
        sigma === nothing || length(sigma) == length(boundary_flux) ||
            throw(ArgumentError("boundary_uncertainties length differs"))
        sigma
    else
        nothing
    end

    cur_sigma = if current_positions !== nothing || current_density !== nothing
        current_positions !== nothing && current_density !== nothing ||
            throw(
            ArgumentError(
                "current_positions and current_density must be given together"
            )
        )
        size(current_positions, 1) == length(current_density) ||
            throw(ArgumentError("current_positions and current_density lengths differ"))
        _validate_rz_positions(current_positions, domain_typed, "current_positions")
        sigma = current_uncertainties === nothing ?
            ones(T, length(current_density)) : T.(current_uncertainties)
        length(sigma) == length(current_density) ||
            throw(ArgumentError("current_uncertainties length differs"))
        sigma
    else
        nothing
    end

    n_b_pol = 0
    n_tor = 0
    @inbounds for i in axes(observed, 1)
        isfinite(observed[i, 1]) && (n_b_pol += 1)
        isfinite(observed[i, 2]) && (n_tor += 1)
        isfinite(observed[i, 3]) && (n_b_pol += 1)
    end
    n_bdy_pol = bdy_sigma === nothing ? 0 : count(v -> isfinite(T(v)), boundary_flux)
    n_cur_pol = cur_sigma === nothing ? 0 : count(
            i -> isfinite(-T(μ₀) * T(current_positions[i, 1]) * T(current_density[i])),
            eachindex(current_density)
        )
    n_pol = n_b_pol + n_bdy_pol + n_cur_pol

    n_elements = size(elements, 1)
    n_psi = ncenters + n_vacuum + n_filaments + n_elements
    min_psi_nnz = (n_b_pol + n_bdy_pol) * (n_vacuum + n_filaments + n_elements) +
        n_cur_pol * n_elements + n_psi
    dense_psi = algorithm isa QRFactorization && n_pol > 0 && (
        kernel === :gaussian || 3 * min_psi_nnz > (n_pol + n_psi) * n_psi
    )
    dense_tor = algorithm isa QRFactorization && n_tor > 0 && kernel === :gaussian

    avg_rbf = if kernel === :gaussian
        ncenters
    else
        domain_area = (Rmax - Rmin) * (Zmax - Zmin)
        support_fraction = T(π) * T(length_scale)^2 / domain_area
        min(ncenters, ceil(Int, support_fraction * ncenters) + 4)
    end
    est_psi_nnz = min_psi_nnz + n_pol * avg_rbf
    est_tor_nnz = n_tor * avg_rbf + ncenters

    psi_rows = dense_psi ? _DenseFitRows{T}(n_pol, n_psi) :
        _FitRows{T}(n_pol > 0 ? n_pol + n_psi : 0, n_pol > 0 ? est_psi_nnz : 0)
    toroidal_rows = dense_tor ? _DenseFitRows{T}(n_tor, ncenters) :
        _FitRows{T}(n_tor > 0 ? n_tor + ncenters : 0, n_tor > 0 ? est_tor_nnz : 0)
    exact_boundary_rows = _FitRows{T}()

    _populate_fit_rows!(
        psi_rows, toroidal_rows, exact_boundary_rows, basis, ncenters, n_psi,
        sample_positions, observed, uncertainty_values,
        boundary_positions, boundary_flux, bdy_sigma,
        current_positions, current_density, cur_sigma
    )

    _row_count(psi_rows) == 0 && isempty(exact_boundary_rows.b) &&
        throw(ArgumentError("poloidal or boundary constraints are required"))
    all_psi_coefficients, psi_cov, pol_norm = _fit_rbf_with_cov(
        psi_rows, T(regularization), n_psi, exact_boundary_rows,
        algorithm, store_covariance
    )
    psi_coefficients = all_psi_coefficients[1:ncenters]
    vacuum_coefficients = all_psi_coefficients[(ncenters + 1):(ncenters + n_vacuum)]
    n_external = ncenters + n_vacuum + n_filaments
    filament_currents =
        all_psi_coefficients[(ncenters + n_vacuum + 1):n_external] ./ T(μ₀)
    element_currents = all_psi_coefficients[(n_external + 1):end] ./ T(μ₀)
    if _row_count(toroidal_rows) == 0
        toroidal_coefficients = zeros(T, ncenters)
        tor_cov = store_covariance ? zeros(T, ncenters, ncenters) : nothing
        tor_norm = zero(T)
    else
        toroidal_coefficients, tor_cov, tor_norm = _fit_rbf_with_cov(
            toroidal_rows, T(regularization), ncenters, _FitRows{T}(),
            algorithm, store_covariance
        )
    end

    total_obs = n_pol + n_tor
    weighted_rms = total_obs == 0 ? nothing :
        hypot(pol_norm, tor_norm) / sqrt(total_obs)
    diagnostics = (
        weighted_rms = weighted_rms,
        poloidal_rms = n_pol == 0 ? nothing : pol_norm / sqrt(n_pol),
        toroidal_rms = n_tor == 0 ? nothing : tor_norm / sqrt(n_tor),
        coefficient_count = n_psi + (n_tor == 0 ? 0 : ncenters),
        observation_count = total_obs,
        coefficient_covariance = store_covariance ?
            (; psi = psi_cov, toroidal = tor_cov) : nothing,
    )

    return AxisymmetricFieldReconstruction(
        centers, psi_coefficients, toroidal_coefficients,
        T(length_scale), domain_typed, kernel, center_bins, grid_bins,
        vacuum_coefficients, vacuum_degree_int, vacuum_scale,
        filaments, filament_currents, elements, element_currents, element_width,
        diagnostics
    )
end

function poloidal_flux(field::AxisymmetricFieldReconstruction, pos)
    R = length(pos) == 2 ? pos[1] : hypot(pos[1], pos[2])
    Z = length(pos) == 2 ? pos[2] : pos[3]
    Rmin, Rmax, Zmin, Zmax = field.domain
    Rmin <= R <= Rmax && Zmin <= Z <= Zmax ||
        throw(DomainError(pos, "position is outside the reconstruction domain"))
    return _basis_sums(field, R, Z)[1]
end

function _cylindrical_field(field::AxisymmetricFieldReconstruction, R, Z)
    sums = _basis_sums(field, R, Z)
    return -sums[3] / R, sums[5], sums[2] / R
end

function (field::AxisymmetricFieldReconstruction)(pos)
    x, y, z = pos[1], pos[2], pos[3]
    R = hypot(x, y)
    Rmin, Rmax, Zmin, Zmax = field.domain
    Rmin <= R <= Rmax && Zmin <= z <= Zmax ||
        throw(DomainError(pos, "position is outside the reconstruction domain"))

    B_R, B_phi, B_Z = _cylindrical_field(field, R, z)
    cos_phi, sin_phi = x / R, y / R
    return SVector(
        B_R * cos_phi - B_phi * sin_phi,
        B_R * sin_phi + B_phi * cos_phi,
        B_Z
    )
end

function current_density(field::AxisymmetricFieldReconstruction, pos)
    x, y, z = pos[1], pos[2], pos[3]
    R = hypot(x, y)
    Rmin, Rmax, Zmin, Zmax = field.domain
    Rmin <= R <= Rmax && Zmin <= z <= Zmax ||
        throw(DomainError(pos, "position is outside the reconstruction domain"))

    sums = _basis_sums(field, R, z; flux = false)
    B_phi = sums[5]
    J_R = -sums[7] / μ₀
    J_phi = -sums[4] / (μ₀ * R)
    J_Z = (sums[6] + B_phi / R) / μ₀
    cos_phi, sin_phi = x / R, y / R
    return SVector(
        J_R * cos_phi - J_phi * sin_phi,
        J_R * sin_phi + J_phi * cos_phi,
        J_Z
    )
end
