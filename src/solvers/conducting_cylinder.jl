# Axisymmetric conducting cylinder Ring-BEM and finite-resistivity eddy currents.
# Assembly, factorization, and time-stepping are pure Julia (no BLAS/LAPACK calls)
# so the solver runs natively under WasmTarget and ForwardDiff.Dual.

const _GL4_XI = (
    -0.8611363115940526,
    -0.3399810435848563,
    0.3399810435848563,
    0.8611363115940526,
)
const _GL4_WI = (
    0.3478548451374538,
    0.6521451548625461,
    0.6521451548625461,
    0.3478548451374538,
)

"""
    AxisymmetricWallMesh{T <: AbstractFloat}

Coaxial ring-panel discretization of an axisymmetric conducting chamber wall.
`R` and `Z` are cylinder-local coordinates relative to `center`.
"""
struct AxisymmetricWallMesh{T <: AbstractFloat}
    center::SVector{3, T}
    R::Vector{T}
    Z::Vector{T}
    ds::Vector{T}
    tR::Vector{T}
    tZ::Vector{T}
    nR::Vector{T}
    nZ::Vector{T}
    segment::Vector{Symbol}
end

"""
    cylinder_mesh(bc::ConductingCylinder) -> AxisymmetricWallMesh

Build the uniform coaxial ring-panel mesh for `bc`.
"""
function cylinder_mesh(bc::ConductingCylinder{T}) where {T}
    n_ax = bc.n_axial
    n_rad = bc.n_radial
    has_inner = bc.inner_radius > zero(T)
    n_tot = n_ax + 2 * n_rad + (has_inner ? n_ax : 0)

    R = Vector{T}(undef, n_tot)
    Z = Vector{T}(undef, n_tot)
    ds = Vector{T}(undef, n_tot)
    tR = Vector{T}(undef, n_tot)
    tZ = Vector{T}(undef, n_tot)
    nR = Vector{T}(undef, n_tot)
    nZ = Vector{T}(undef, n_tot)
    segment = Vector{Symbol}(undef, n_tot)

    idx = 0
    dz = (2 * bc.half_length) / n_ax
    for i in 1:n_ax
        idx += 1
        R[idx] = bc.radius
        Z[idx] = -bc.half_length + (T(i) - T(0.5)) * dz
        ds[idx] = dz
        tR[idx] = zero(T)
        tZ[idx] = one(T)
        nR[idx] = one(T)
        nZ[idx] = zero(T)
        segment[idx] = :outer
    end

    if n_rad > 0
        dr = (bc.radius - bc.inner_radius) / n_rad
        for i in 1:n_rad
            idx += 1
            R[idx] = bc.radius - (T(i) - T(0.5)) * dr
            Z[idx] = bc.half_length
            ds[idx] = dr
            tR[idx] = -one(T)
            tZ[idx] = zero(T)
            nR[idx] = zero(T)
            nZ[idx] = one(T)
            segment[idx] = :top
        end
        for i in 1:n_rad
            idx += 1
            R[idx] = bc.inner_radius + (T(i) - T(0.5)) * dr
            Z[idx] = -bc.half_length
            ds[idx] = dr
            tR[idx] = one(T)
            tZ[idx] = zero(T)
            nR[idx] = zero(T)
            nZ[idx] = -one(T)
            segment[idx] = :bottom
        end
    end

    if has_inner
        for i in 1:n_ax
            idx += 1
            R[idx] = bc.inner_radius
            Z[idx] = bc.half_length - (T(i) - T(0.5)) * dz
            ds[idx] = dz
            tR[idx] = zero(T)
            tZ[idx] = -one(T)
            nR[idx] = -one(T)
            nZ[idx] = zero(T)
            segment[idx] = :inner
        end
    end

    return AxisymmetricWallMesh{T}(bc.center, R, Z, ds, tR, tZ, nR, nZ, segment)
end

"""
    in_chamber(bc::ConductingCylinder, pos) -> Bool

Return `true` if Cartesian point `pos` lies inside (or on) the chamber cavity.
"""
function in_chamber(bc::ConductingCylinder{T}, pos) where {T}
    @boundscheck length(pos) >= 3 ||
        throw(ArgumentError("position must have at least 3 elements"))
    dx = pos[1] - bc.center[1]
    dy = pos[2] - bc.center[2]
    dz = pos[3] - bc.center[3]
    R = hypot(dx, dy)
    return bc.inner_radius <= R <= bc.radius && abs(dz) <= bc.half_length
end

"""
    chamber_outline(bc::ConductingCylinder) -> (Rs, Zs)

Return the poloidal `(R, Z)` wall outline in global `Z` coordinates for plotting.
For an open annular cylinder (`n_radial == 0` and `inner_radius > 0`), the outer
and inner wall segments are separated by `NaN`.
"""
function chamber_outline(bc::ConductingCylinder{T}) where {T}
    zc = bc.center[3]
    rw = bc.radius
    rin = bc.inner_radius
    zmin = zc - bc.half_length
    zmax = zc + bc.half_length
    return if bc.n_radial > 0
        if rin == zero(T)
            Rs = T[zero(T), rw, rw, zero(T)]
            Zs = T[zmin, zmin, zmax, zmax]
            return (Rs, Zs)
        else
            Rs = T[rin, rw, rw, rin, rin]
            Zs = T[zmin, zmin, zmax, zmax, zmin]
            return (Rs, Zs)
        end
    else
        if rin == zero(T)
            return (T[rw, rw], T[zmin, zmax])
        else
            nan_t = T(NaN)
            return (T[rw, rw, nan_t, rin, rin], T[zmin, zmax, nan_t, zmin, zmax])
        end
    end
end

@inline function _ring_poloidal_flux(R, Z, R_src, Z_src)
    FT = float(promote_type(typeof(R), typeof(Z), typeof(R_src), typeof(Z_src)))
    Rf = FT(R)
    Rs = FT(R_src)
    (Rf <= zero(FT) || Rs <= zero(FT)) && return zero(FT)
    dZ = FT(Z) - FT(Z_src)
    beta2 = (Rf + Rs)^2 + dZ^2
    k2 = (4 * Rf * Rs) / beta2
    if k2 < FT(1.0e-4)
        beta = sqrt(beta2)
        rr = Rf * Rs
        return (FT(μ₀) / 4) * (rr * rr / (beta2 * beta)) *
            (one(FT) + FT(0.75) * k2 + FT(75 / 128) * k2 * k2)
    end
    K_val, E_val = _ellipke(k2)
    k = sqrt(k2)
    return (FT(μ₀) / (2 * FT(π))) * sqrt(Rf * Rs) *
        (((2 - k2) * K_val - 2 * E_val) / k)
end

function _mutual_flux_matrix(mesh::AxisymmetricWallMesh{T}) where {T}
    N = length(mesh.R)
    M = Matrix{T}(undef, N, N)
    (; R, Z, ds, tR, tZ) = mesh
    pref = T(μ₀) / (2 * T(π))
    half = T(0.5)

    for i in 1:N
        Ri, Zi, dsi = R[i], Z[i], ds[i]
        tRi, tZi = tR[i], tZ[i]
        a = half * dsi
        c = pref * Ri
        rem_int = zero(T)
        for q in 1:4
            u = a * T(_GL4_XI[q])
            psi_q = _ring_poloidal_flux(Ri, Zi, Ri + u * tRi, Zi + u * tZi)
            rem_int += half * T(_GL4_WI[q]) * (psi_q - c * log(a / abs(u)))
        end
        M[i, i] = c + rem_int

        for j in (i + 1):N
            Rj, Zj, dsj = R[j], Z[j], ds[j]
            dist = hypot(Ri - Rj, Zi - Zj)
            val = if dist < 3 * max(dsi, dsj)
                aj = half * dsj
                tRj, tZj = tR[j], tZ[j]
                acc = zero(T)
                for q in 1:4
                    u = aj * T(_GL4_XI[q])
                    acc += half * T(_GL4_WI[q]) *
                        _ring_poloidal_flux(Ri, Zi, Rj + u * tRj, Zj + u * tZj)
                end
                acc
            else
                _ring_poloidal_flux(Ri, Zi, Rj, Zj)
            end
            M[i, j] = val
            M[j, i] = val
        end
    end

    for i in 1:N
        for j in (i + 1):N
            avg = half * (M[i, j] + M[j, i])
            M[i, j] = avg
            M[j, i] = avg
        end
    end
    return M
end

function _cholesky_factor(A::Matrix{T}) where {T}
    n = size(A, 1)
    size(A, 2) == n || throw(ArgumentError("matrix must be square"))
    L = zeros(T, n, n)
    @inbounds for j in 1:n
        s = A[j, j]
        for k in 1:(j - 1)
            ljk = L[j, k]
            s -= ljk * ljk
        end
        s > zero(T) || throw(ArgumentError("matrix is not positive definite"))
        ljj = sqrt(s)
        L[j, j] = ljj
        inv_ljj = inv(ljj)
        for i in (j + 1):n
            si = A[i, j]
            for k in 1:(j - 1)
                si -= L[i, k] * L[j, k]
            end
            L[i, j] = si * inv_ljj
        end
    end
    return L
end

function _cholesky_solve(L::Matrix{T}, b::AbstractVector) where {T}
    n = size(L, 1)
    length(b) == n || throw(ArgumentError("RHS length mismatch"))
    RT = float(promote_type(T, eltype(b)))
    y = Vector{RT}(undef, n)
    @inbounds for i in 1:n
        s = RT(b[i])
        for k in 1:(i - 1)
            s -= L[i, k] * y[k]
        end
        y[i] = s / L[i, i]
    end
    x = Vector{RT}(undef, n)
    @inbounds for i in n:-1:1
        s = y[i]
        for k in (i + 1):n
            s -= L[k, i] * x[k]
        end
        x[i] = s / L[i, i]
    end
    return x
end

function _ring_resistances_per_rad(
        bc::ConductingCylinder{T}, mesh::AxisymmetricWallMesh{T}
    ) where {T}
    n = length(mesh.R)
    R_tilde = Vector{T}(undef, n)
    fac = bc.resistivity / bc.wall_thickness
    @inbounds for i in 1:n
        R_tilde[i] = mesh.R[i] * fac / mesh.ds[i]
    end
    return R_tilde
end

@inline function _eval_source_B(source::AbstractMagneticField, r)
    return source(r)
end
@inline function _eval_source_B(source::_BiotSavartSource, r)
    return solve(BiotSavart(), source, r)
end

@inline function _eval_source_A(source::AbstractMagneticField, r)
    return vector_potential(source, r)
end
@inline function _eval_source_A(source::_BiotSavartSource, r)
    return solve(VectorPotential(), source, r)
end

@inline function _eval_source_J(source::AbstractMagneticField, r)
    return current_density(source, r)
end
@inline function _eval_source_J(source::_BiotSavartSource, r)
    return zero(SVector{3, _promote_float(_source_eltype(source), r)})
end

@inline function _incident_poloidal_flux(source, R_loc, Z_loc, center)
    FT = float(promote_type(typeof(R_loc), typeof(Z_loc), eltype(center)))
    R = FT(R_loc)
    R <= zero(FT) && return zero(FT)
    z = FT(center[3]) + FT(Z_loc)
    if center[1] == zero(center[1]) && center[2] == zero(center[2])
        A = _eval_source_A(source, SVector(R, zero(FT), z))
        return R * A[2]
    end
    cx, cy = FT(center[1]), FT(center[2])
    Ap = _eval_source_A(source, SVector(cx + R, cy, z))
    Am = _eval_source_A(source, SVector(cx - R, cy, z))
    Aq = _eval_source_A(source, SVector(cx, cy + R, z))
    Ar = _eval_source_A(source, SVector(cx, cy - R, z))
    return (R / 4) * ((Ap[2] - Am[2]) + (Ar[1] - Aq[1]))
end

function _incident_flux_vector(source, mesh::AxisymmetricWallMesh{T}) where {T}
    n = length(mesh.R)
    psi1 = _incident_poloidal_flux(source, mesh.R[1], mesh.Z[1], mesh.center)
    RT = float(promote_type(T, typeof(psi1)))
    psi = Vector{RT}(undef, n)
    psi[1] = RT(psi1)
    @inbounds for i in 2:n
        psi[i] = RT(_incident_poloidal_flux(source, mesh.R[i], mesh.Z[i], mesh.center))
    end
    return psi
end

function _panel_poloidal_flux(R, Z, Rj, Zj, dsj, tRj, tZj)
    FT = float(promote_type(typeof(R), typeof(Z), typeof(Rj), typeof(Zj), typeof(dsj)))
    Rf, Zf = FT(R), FT(Z)
    Rjf, Zjf, dsjf = FT(Rj), FT(Zj), FT(dsj)
    tRjf, tZjf = FT(tRj), FT(tZj)
    dR = Rf - Rjf
    dZ = Zf - Zjf
    dist = hypot(dR, dZ)
    if dist >= 3 * dsjf
        return _ring_poloidal_flux(Rf, Zf, Rjf, Zjf)
    end
    a = FT(0.5) * dsjf
    s_proj = dR * tRjf + dZ * tZjf
    n_proj = abs(-dR * tZjf + dZ * tRjf)
    if n_proj < FT(1.0e-10) * dsjf && abs(s_proj) <= a + FT(1.0e-10) * dsjf
        s = clamp(s_proj, -a, a)
        dp = a - s
        dm = a + s
        c = (FT(μ₀) / (2 * FT(π))) * Rf
        tp = dp > zero(FT) ? dp * log(dp / a) : zero(FT)
        tm = dm > zero(FT) ? dm * log(dm / a) : zero(FT)
        acc = c * (one(FT) - (tp + tm) / (2 * a))
        if dp > FT(1.0e-14) * a
            w_sub = dp / (2 * a)
            half_dp = FT(0.5) * dp
            mid_p = s + half_dp
            for q in 1:4
                u = mid_p + half_dp * FT(_GL4_XI[q])
                pq = _ring_poloidal_flux(Rf, Zf, Rjf + u * tRjf, Zjf + u * tZjf)
                acc += w_sub * FT(0.5) * FT(_GL4_WI[q]) * (pq - c * log(a / abs(u - s)))
            end
        end
        if dm > FT(1.0e-14) * a
            w_sub = dm / (2 * a)
            half_dm = FT(0.5) * dm
            mid_m = -a + half_dm
            for q in 1:4
                u = mid_m + half_dm * FT(_GL4_XI[q])
                pq = _ring_poloidal_flux(Rf, Zf, Rjf + u * tRjf, Zjf + u * tZjf)
                acc += w_sub * FT(0.5) * FT(_GL4_WI[q]) * (pq - c * log(a / abs(u - s)))
            end
        end
        return acc
    end
    acc = zero(FT)
    for q in 1:4
        u = a * FT(_GL4_XI[q])
        acc += FT(0.5) * FT(_GL4_WI[q]) *
            _ring_poloidal_flux(Rf, Zf, Rjf + u * tRjf, Zjf + u * tZjf)
    end
    return acc
end

"""
    AxisymmetricSurfaceCurrent{TM <: AbstractFloat, TI <: Real} <: AbstractCurrentSource

Discretized toroidal surface currents on an [`AxisymmetricWallMesh`](@ref).
Each panel `i` carries toroidal current `currents[i]` [A] over arc length `ds[i]`.
"""
struct AxisymmetricSurfaceCurrent{
        TM <: AbstractFloat, TI <: Real,
    } <: AbstractCurrentSource
    mesh::AxisymmetricWallMesh{TM}
    currents::Vector{TI}
    core_radius::TM
end

function AxisymmetricSurfaceCurrent{T}(
        mesh::AxisymmetricWallMesh{T}, currents::Vector{T}, core_radius::T
    ) where {T <: AbstractFloat}
    return AxisymmetricSurfaceCurrent{T, T}(mesh, currents, core_radius)
end

@inline function _source_eltype(::AxisymmetricSurfaceCurrent{TM, TI}) where {TM, TI}
    return float(promote_type(TM, TI))
end

"""
    surface_current_density(asc::AxisymmetricSurfaceCurrent) -> Vector

Return the toroidal surface current density `K_φ = I_j / ds_j` [A/m] at each wall panel.
"""
function surface_current_density(asc::AxisymmetricSurfaceCurrent)
    return asc.currents ./ asc.mesh.ds
end

function _eval_rings_B(
        mesh::AxisymmetricWallMesh{T}, currents::AbstractVector,
        core_radius::Real, r
    ) where {T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    CT = float(promote_type(T, eltype(currents)))
    FT = float(promote_type(CT, _pos_eltype(r), typeof(core_radius)))
    B = zero(SVector{3, FT})
    z_hat = SVector{3, CT}(zero(CT), zero(CT), one(CT))
    cx, cy, cz = CT(mesh.center[1]), CT(mesh.center[2]), CT(mesh.center[3])
    cr = FT(core_radius)
    @inbounds for j in eachindex(currents)
        Ij = currents[j]
        Ij == zero(Ij) && continue
        cl = _current_loop_unchecked(
            CT(mesh.R[j]), CT(Ij), SVector(cx, cy, cz + CT(mesh.Z[j])), z_hat
        )
        B += getB_loop(r, cl; core_radius = cr)
    end
    return B
end

function _eval_rings_A(
        mesh::AxisymmetricWallMesh{T}, currents::AbstractVector,
        core_radius::Real, r
    ) where {T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    CT = float(promote_type(T, eltype(currents)))
    FT = float(promote_type(CT, _pos_eltype(r), typeof(core_radius)))
    A = zero(SVector{3, FT})
    z_hat = SVector{3, CT}(zero(CT), zero(CT), one(CT))
    cx, cy, cz = CT(mesh.center[1]), CT(mesh.center[2]), CT(mesh.center[3])
    cr = FT(core_radius)
    @inbounds for j in eachindex(currents)
        Ij = currents[j]
        Ij == zero(Ij) && continue
        cl = _current_loop_unchecked(
            CT(mesh.R[j]), CT(Ij), SVector(cx, cy, cz + CT(mesh.Z[j])), z_hat
        )
        _, Aj = _loop_BE(
            r[1], r[2], r[3], cl, cr, nothing; need_B = false, need_A = true
        )
        A += Aj
    end
    return A
end

function _eval_rings_psi(
        mesh::AxisymmetricWallMesh{T}, currents::AbstractVector,
        core_radius::Real, r
    ) where {T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    FT = float(promote_type(T, eltype(currents), _pos_eltype(r), typeof(core_radius)))
    dx = FT(r[1]) - mesh.center[1]
    dy = FT(r[2]) - mesh.center[2]
    if core_radius > 0
        A = _eval_rings_A(mesh, currents, core_radius, r)
        return dx * A[2] - dy * A[1]
    end
    R = hypot(dx, dy)
    Z = FT(r[3]) - mesh.center[3]
    psi = zero(FT)
    @inbounds for j in eachindex(currents)
        Ij = currents[j]
        Ij == zero(Ij) && continue
        psi += Ij * _panel_poloidal_flux(
            R, Z, mesh.R[j], mesh.Z[j], mesh.ds[j], mesh.tR[j], mesh.tZ[j]
        )
    end
    return psi
end

function _solve_bs(
        ::OpenBoundary, core_radius::Float64,
        asc::AxisymmetricSurfaceCurrent{T}, r::SVector{3}
    ) where {T}
    cr = core_radius > 0.0 ? core_radius : Float64(asc.core_radius)
    return _eval_rings_B(asc.mesh, asc.currents, cr, r)
end

function solve(::VectorPotential, asc::AxisymmetricSurfaceCurrent, r)
    return _eval_rings_A(asc.mesh, asc.currents, asc.core_radius, r)
end

function poloidal_flux(asc::AxisymmetricSurfaceCurrent, r)
    return _eval_rings_psi(asc.mesh, asc.currents, asc.core_radius, r)
end

"""
    ConductingChamberField{T, TI, S, U} <: AbstractMagneticField

Total magnetic field produced by a screened source, an optional unscreened DC source,
and the induced toroidal eddy currents on a [`ConductingCylinder`](@ref) wall.
"""
struct ConductingChamberField{
        T <: AbstractFloat, TI <: Real, S, U,
    } <: AbstractMagneticField
    chamber::ConductingCylinder{T}
    screened_source::S
    unscreened_source::U
    wall_currents::AxisymmetricSurfaceCurrent{T, TI}
end

function (f::ConductingChamberField)(r)
    B_wall = _eval_rings_B(
        f.wall_currents.mesh, f.wall_currents.currents,
        f.wall_currents.core_radius, r
    )
    return _eval_source_B(f.screened_source, r) +
        _eval_source_B(f.unscreened_source, r) + B_wall
end

function vector_potential(f::ConductingChamberField, r)
    A_wall = _eval_rings_A(
        f.wall_currents.mesh, f.wall_currents.currents,
        f.wall_currents.core_radius, r
    )
    return _eval_source_A(f.screened_source, r) +
        _eval_source_A(f.unscreened_source, r) + A_wall
end

function solve(::VectorPotential, f::ConductingChamberField, r)
    return vector_potential(f, r)
end

function poloidal_flux(f::ConductingChamberField{T}, r) where {T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    FT = _promote_float(T, r)
    c = f.chamber.center
    dx = FT(r[1]) - c[1]
    dy = FT(r[2]) - c[2]
    R = hypot(dx, dy)
    Z = FT(r[3]) - c[3]
    psi_wall = _eval_rings_psi(
        f.wall_currents.mesh, f.wall_currents.currents,
        f.wall_currents.core_radius, r
    )
    return _incident_poloidal_flux(f.screened_source, R, Z, c) +
        _incident_poloidal_flux(f.unscreened_source, R, Z, c) + psi_wall
end

function current_density(f::ConductingChamberField, r)
    return _eval_source_J(f.screened_source, r) +
        _eval_source_J(f.unscreened_source, r)
end

function surface_current_density(f::ConductingChamberField)
    return surface_current_density(f.wall_currents)
end

function _split_flare_sources(flare::FLARECoils{T}) where {T}
    z = zero(T)
    fast = FLARECoils(;
        R_pf = flare.R_pf, z_pf = flare.z_pf, I_pf = flare.I_pf,
        R_ef = flare.R_ef, z_ef = flare.z_ef, I_ef = z,
        R_p = flare.R_p, I_p = flare.I_p, B_guide = z
    )
    slow = FLARECoils(;
        R_pf = flare.R_pf, z_pf = flare.z_pf, I_pf = z,
        R_ef = flare.R_ef, z_ef = flare.z_ef, I_ef = flare.I_ef,
        R_p = flare.R_p, I_p = z, B_guide = flare.B_guide
    )
    return (fast, slow)
end

"""
    compute_surface_current(bc::ConductingCylinder, source; core_radius = 0.0)
        -> AxisymmetricSurfaceCurrent

Solve the axisymmetric Ring-BEM linear system `M * I_w = -ψ_inc` for the ideal
flux-conserving toroidal surface currents on `bc` generated by `source`.
"""
function compute_surface_current(
        bc::ConductingCylinder{T}, source; core_radius::Real = 0.0
    ) where {T}
    mesh = cylinder_mesh(bc)
    M = _mutual_flux_matrix(mesh)
    psi_inc = _incident_flux_vector(source, mesh)
    L = _cholesky_factor(M)
    I_w = _cholesky_solve(L, -psi_inc)
    TI = eltype(I_w)
    return AxisymmetricSurfaceCurrent{T, TI}(mesh, I_w, T(core_radius))
end

function compute_surface_current(
        bc::ConductingCylinder, flare::FLARECoils;
        screen_ef::Bool = false, core_radius::Real = 0.0
    )
    if screen_ef
        return compute_surface_current(
            bc, _flare_as_field(flare); core_radius = core_radius
        )
    end
    fast, _ = _split_flare_sources(flare)
    return compute_surface_current(bc, _flare_as_field(fast); core_radius = core_radius)
end

@inline _flare_as_field(f::FLARECoils) = CompositeField((f, NullField()))

"""
    solve(bc::ConductingCylinder, source; core_radius = 0.0) -> ConductingChamberField

Compute the ideal flux-conserving magnetic field of `source` inside/outside `bc`.
For [`FLARECoils`](@ref), the keyword `screen_ef = false` (default) treats external EF
coils and the toroidal guide field as DC-soaked through the vessel while screening fast
PF and plasma currents.
"""
function solve(bc::ConductingCylinder, source; core_radius::Real = 0.0)
    asc = compute_surface_current(bc, source; core_radius = core_radius)
    return ConductingChamberField(bc, source, NullField(), asc)
end

function solve(
        bc::ConductingCylinder, flare::FLARECoils;
        screen_ef::Bool = false, core_radius::Real = 0.0
    )
    if screen_ef
        asc = compute_surface_current(
            bc, flare; screen_ef = true, core_radius = core_radius
        )
        return ConductingChamberField(bc, flare, NullField(), asc)
    end
    fast, slow = _split_flare_sources(flare)
    asc = compute_surface_current(bc, flare; screen_ef = false, core_radius = core_radius)
    return ConductingChamberField(bc, fast, slow, asc)
end

# ---------------------------------------------------------------------------
# Finite-resistivity time-dependent eddy-current solver
# ---------------------------------------------------------------------------

"""
    EddyCurrentField{T, F, U} <: AbstractMagneticField

Time-dependent magnetic field solution of the coupled axisymmetric `L/R` eddy-current
circuit equations on a finite-resistivity [`ConductingCylinder`](@ref).

Supports `field(r, t)` and `MagnetostaticsCore.at(field, t)` for any `t` in
`[first(times), last(times)]`, plus [`wall_currents`](@ref),
[`surface_current_density`](@ref), [`ohmic_power`](@ref), and [`magnetic_energy`](@ref).
"""
struct EddyCurrentField{T <: AbstractFloat, F, U} <: AbstractMagneticField
    chamber::ConductingCylinder{T}
    mesh::AxisymmetricWallMesh{T}
    source_fn::F
    unscreened_fn::U
    times::Vector{T}
    currents::Matrix{T}
    mutual_flux::Matrix{T}
    resistances::Vector{T}
    core_radius::T
end

@inline function _null_source_fn(_)
    return NullField()
end

"""
    solve_eddy_currents(bc::ConductingCylinder, source_fn, times; ...)
        -> EddyCurrentField

Integrate the coupled resistive-wall eddy-current equations
`M * dI/dt + R̃ * I = -dψ_inc/dt` over strictly increasing `times` [s].

# Keywords
- `unscreened_fn = nothing`: optional callable `t -> field` added unscreened to `B`.
- `initial_currents = :zero`: `:zero`, `:flux_conserving`, or a vector of length `N`.
- `method::Symbol = :crank_nicolson`: `:crank_nicolson` (2nd-order A-stable) or
  `:backward_euler` (1st-order L-stable).
- `core_radius::Real = 0.0`: optional Plummer softening for wall ring evaluation.
"""
function solve_eddy_currents(
        bc::ConductingCylinder{T},
        source_fn::F,
        times::AbstractVector{<:Real};
        unscreened_fn::U = nothing,
        initial_currents::IC = :zero,
        method::Symbol = :crank_nicolson,
        core_radius::Real = 0.0
    ) where {T, F, U, IC}
    nt = length(times)
    nt >= 2 || throw(ArgumentError("times must contain at least 2 points"))
    t_vec = Vector{T}(undef, nt)
    for m in 1:nt
        t_vec[m] = T(times[m])
        if m > 1 && t_vec[m] <= t_vec[m - 1]
            throw(ArgumentError("times must be strictly increasing"))
        end
    end
    theta = if method === :crank_nicolson
        T(0.5)
    elseif method === :backward_euler
        one(T)
    else
        throw(ArgumentError("method must be :crank_nicolson or :backward_euler"))
    end

    mesh = cylinder_mesh(bc)
    n = length(mesh.R)
    M = _mutual_flux_matrix(mesh)
    R_tilde = _ring_resistances_per_rad(bc, mesh)
    R_ohm = (2 * T(π)) .* R_tilde

    psi_prev = _incident_flux_vector(source_fn(t_vec[1]), mesh)
    I_hist = Matrix{T}(undef, n, nt)
    if initial_currents === :zero
        @inbounds for i in 1:n
            I_hist[i, 1] = zero(T)
        end
    elseif initial_currents === :flux_conserving
        L_M = _cholesky_factor(M)
        I_0 = _cholesky_solve(L_M, -psi_prev)
        @inbounds for i in 1:n
            I_hist[i, 1] = I_0[i]
        end
    elseif initial_currents isa AbstractVector
        length(initial_currents) == n ||
            throw(ArgumentError("initial_currents must have length $n"))
        @inbounds for i in 1:n
            I_hist[i, 1] = T(initial_currents[i])
        end
    else
        throw(
            ArgumentError(
                "initial_currents must be :zero, :flux_conserving, or a vector"
            )
        )
    end

    dt_cached = T(-1)
    A_step = Matrix{T}(undef, n, n)
    L_step = Matrix{T}(undef, n, n)
    rhs = Vector{T}(undef, n)
    I_prev = Vector{T}(undef, n)
    @inbounds for i in 1:n
        I_prev[i] = I_hist[i, 1]
    end

    for m in 2:nt
        dt = t_vec[m] - t_vec[m - 1]
        if dt_cached <= zero(T) ||
                abs(dt - dt_cached) > T(1.0e-12) * max(dt, dt_cached)
            tdt = theta * dt
            @inbounds for j in 1:n
                for i in 1:n
                    A_step[i, j] = M[i, j]
                end
                A_step[j, j] += tdt * R_tilde[j]
            end
            L_step = _cholesky_factor(A_step)
            dt_cached = dt
        end

        psi_cur = _incident_flux_vector(source_fn(t_vec[m]), mesh)
        omtdt = (one(T) - theta) * dt
        @inbounds for i in 1:n
            acc = zero(T)
            for j in 1:n
                acc += M[i, j] * I_prev[j]
            end
            rhs[i] = acc - omtdt * R_tilde[i] * I_prev[i] - (psi_cur[i] - psi_prev[i])
        end
        I_cur = _cholesky_solve(L_step, rhs)
        @inbounds for i in 1:n
            I_hist[i, m] = I_cur[i]
            I_prev[i] = I_cur[i]
            psi_prev[i] = psi_cur[i]
        end
    end

    ufn = unscreened_fn === nothing ? _null_source_fn : unscreened_fn
    return EddyCurrentField{T, F, typeof(ufn)}(
        bc, mesh, source_fn, ufn, t_vec, I_hist, M, R_ohm, T(core_radius)
    )
end

@inline function _scale_source(source::AbstractMagneticField, s)
    return s * source
end
@inline function _scale_source(source::CurrentLoop, s)
    return CurrentLoop(source.radius, s * source.current, source.center, source.normal)
end

function solve_eddy_currents(
        bc::ConductingCylinder,
        source::Union{AbstractMagneticField, CurrentLoop},
        waveform::W,
        times::AbstractVector{<:Real};
        unscreened_fn::U = nothing,
        initial_currents::IC = :zero,
        method::Symbol = :crank_nicolson,
        core_radius::Real = 0.0
    ) where {W, U, IC}
    src_fn = t -> _scale_source(source, waveform(t))
    return solve_eddy_currents(
        bc, src_fn, times;
        unscreened_fn = unscreened_fn,
        initial_currents = initial_currents,
        method = method,
        core_radius = core_radius
    )
end

function solve_eddy_currents(
        bc::ConductingCylinder,
        flare::FLARECoils,
        waveform::W,
        times::AbstractVector{<:Real};
        screen_ef::Bool = false,
        initial_currents::IC = :zero,
        method::Symbol = :crank_nicolson,
        core_radius::Real = 0.0
    ) where {W, IC}
    if screen_ef
        return solve_eddy_currents(
            bc, t -> waveform(t) * flare, times;
            initial_currents = initial_currents,
            method = method,
            core_radius = core_radius
        )
    end
    fast, slow = _split_flare_sources(flare)
    return solve_eddy_currents(
        bc, t -> waveform(t) * fast, times;
        unscreened_fn = _ -> slow,
        initial_currents = initial_currents,
        method = method,
        core_radius = core_radius
    )
end

function _time_interp_idx(times::Vector{T}, t::Real) where {T}
    t0, t1 = first(times), last(times)
    tol = T(16) * eps(T) * max(one(T), t1 - t0)
    (t0 - tol <= t <= t1 + tol) ||
        throw(DomainError(t, "time is outside [$t0, $t1]"))
    tc = clamp(T(t), t0, t1)
    k = searchsortedlast(times, tc)
    if k >= length(times)
        return (length(times), length(times), zero(T))
    end
    k = max(k, 1)
    dt = times[k + 1] - times[k]
    w = dt > zero(T) ? (tc - times[k]) / dt : zero(T)
    return (k, k + 1, w)
end

"""
    wall_currents(ecf::EddyCurrentField, t) -> Vector

Linearly interpolated toroidal wall ring currents [A] at time `t` [s].
"""
function wall_currents(ecf::EddyCurrentField{T}, t::Real) where {T}
    k1, k2, w = _time_interp_idx(ecf.times, t)
    n = size(ecf.currents, 1)
    out = Vector{T}(undef, n)
    omw = one(T) - w
    @inbounds for i in 1:n
        out[i] = omw * ecf.currents[i, k1] + w * ecf.currents[i, k2]
    end
    return out
end

function surface_current_density(ecf::EddyCurrentField, t::Real)
    return wall_currents(ecf, t) ./ ecf.mesh.ds
end

"""
    ohmic_power(ecf::EddyCurrentField, t) -> Real

Total instantaneous Ohmic dissipation `∑ R_i I_i(t)^2` [W] in the chamber wall.
"""
function ohmic_power(ecf::EddyCurrentField{T}, t::Real) where {T}
    I_t = wall_currents(ecf, t)
    p = zero(T)
    @inbounds for i in eachindex(I_t)
        p += ecf.resistances[i] * I_t[i]^2
    end
    return p
end

"""
    magnetic_energy(ecf::EddyCurrentField, t) -> Real

Self-inductive magnetic energy `0.5 * I' * L * I` [J] stored in the wall eddy currents.
"""
function magnetic_energy(ecf::EddyCurrentField{T}, t::Real) where {T}
    I_t = wall_currents(ecf, t)
    n = length(I_t)
    acc = zero(T)
    @inbounds for i in 1:n
        row = zero(T)
        for j in 1:n
            row += ecf.mutual_flux[i, j] * I_t[j]
        end
        acc += I_t[i] * row
    end
    return T(π) * acc
end

"""
    wall_time_constants(bc::ConductingCylinder) -> Vector

Return the resistive wall `L/R` eigenmode decay time constants [s] sorted descending.
Requires `bc.resistivity > 0`.
"""
function wall_time_constants(bc::ConductingCylinder{T}) where {T}
    bc.resistivity > zero(T) ||
        throw(ArgumentError("wall_time_constants requires positive resistivity"))
    mesh = cylinder_mesh(bc)
    M = _mutual_flux_matrix(mesh)
    R_tilde = _ring_resistances_per_rad(bc, mesh)
    inv_sqrt_R = inv.(sqrt.(R_tilde))
    S = Symmetric((inv_sqrt_R .* M) .* inv_sqrt_R')
    return sort(eigvals(S); rev = true)
end

function at(ecf::EddyCurrentField{T}, t::Real) where {T}
    I_t = wall_currents(ecf, t)
    asc = AxisymmetricSurfaceCurrent{T}(ecf.mesh, I_t, ecf.core_radius)
    return ConductingChamberField(ecf.chamber, ecf.source_fn(t), ecf.unscreened_fn(t), asc)
end

function (ecf::EddyCurrentField{T})(r, t::Real) where {T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    k1, k2, w = _time_interp_idx(ecf.times, t)
    omw = one(T) - w
    FT = _promote_float(T, r)
    B_wall = zero(SVector{3, FT})
    z_hat = SVector{3, T}(zero(T), zero(T), one(T))
    cx, cy, cz = ecf.mesh.center[1], ecf.mesh.center[2], ecf.mesh.center[3]
    cr = FT(ecf.core_radius)
    @inbounds for j in eachindex(ecf.mesh.R)
        Ij = omw * ecf.currents[j, k1] + w * ecf.currents[j, k2]
        Ij == zero(T) && continue
        cl = _current_loop_unchecked(
            ecf.mesh.R[j], Ij, SVector(cx, cy, cz + ecf.mesh.Z[j]), z_hat
        )
        B_wall += getB_loop(r, cl; core_radius = cr)
    end
    return _eval_source_B(ecf.source_fn(t), r) +
        _eval_source_B(ecf.unscreened_fn(t), r) + B_wall
end

(ecf::EddyCurrentField)(r) = ecf(r, last(ecf.times))

function vector_potential(ecf::EddyCurrentField{T}, r, t::Real) where {T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    k1, k2, w = _time_interp_idx(ecf.times, t)
    omw = one(T) - w
    FT = _promote_float(T, r)
    A_wall = zero(SVector{3, FT})
    z_hat = SVector{3, T}(zero(T), zero(T), one(T))
    cx, cy, cz = ecf.mesh.center[1], ecf.mesh.center[2], ecf.mesh.center[3]
    cr = FT(ecf.core_radius)
    @inbounds for j in eachindex(ecf.mesh.R)
        Ij = omw * ecf.currents[j, k1] + w * ecf.currents[j, k2]
        Ij == zero(T) && continue
        cl = _current_loop_unchecked(
            ecf.mesh.R[j], Ij, SVector(cx, cy, cz + ecf.mesh.Z[j]), z_hat
        )
        _, Aj = _loop_BE(
            r[1], r[2], r[3], cl, cr, nothing; need_B = false, need_A = true
        )
        A_wall += Aj
    end
    return _eval_source_A(ecf.source_fn(t), r) +
        _eval_source_A(ecf.unscreened_fn(t), r) + A_wall
end

vector_potential(ecf::EddyCurrentField, r) = vector_potential(ecf, r, last(ecf.times))

function poloidal_flux(ecf::EddyCurrentField{T}, r, t::Real) where {T}
    @boundscheck length(r) >= 3 ||
        throw(ArgumentError("Input must have at least 3 elements."))
    k1, k2, w = _time_interp_idx(ecf.times, t)
    omw = one(T) - w
    FT = _promote_float(T, r)
    c = ecf.chamber.center
    dx = FT(r[1]) - c[1]
    dy = FT(r[2]) - c[2]
    R = hypot(dx, dy)
    Z = FT(r[3]) - c[3]
    psi_wall = if ecf.core_radius > zero(T)
        A = vector_potential(ecf, r, t)
        return dx * A[2] - dy * A[1]
    else
        acc = zero(FT)
        @inbounds for j in eachindex(ecf.mesh.R)
            Ij = omw * ecf.currents[j, k1] + w * ecf.currents[j, k2]
            Ij == zero(T) && continue
            acc += Ij * _panel_poloidal_flux(
                R, Z, ecf.mesh.R[j], ecf.mesh.Z[j],
                ecf.mesh.ds[j], ecf.mesh.tR[j], ecf.mesh.tZ[j]
            )
        end
        acc
    end
    return _incident_poloidal_flux(ecf.source_fn(t), R, Z, c) +
        _incident_poloidal_flux(ecf.unscreened_fn(t), R, Z, c) + psi_wall
end

poloidal_flux(ecf::EddyCurrentField, r) = poloidal_flux(ecf, r, last(ecf.times))

function current_density(ecf::EddyCurrentField, r)
    t = last(ecf.times)
    return _eval_source_J(ecf.source_fn(t), r) +
        _eval_source_J(ecf.unscreened_fn(t), r)
end
