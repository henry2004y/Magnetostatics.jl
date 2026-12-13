"""
    AbstractMagneticField

Abstract supertype for all magnetic field representations.

# Call Contract
- `field(r)`: evaluate Cartesian **B** at 3D Cartesian position `r` in the field's own
  coordinate system and units (SI meters/teslas by default, normalized code units when `k`
  is set, or model-native units for external packages).
- `field(x, y, z)`: scalar convenience form forwarding to `field(SVector(x, y, z))`.
- `field(r, t)`: evaluate at position `r` and time `t`. Static fields ignore `t`;
  time-dependent subtypes override this method (and optionally accept keyword arguments).
- `MagnetostaticsCore.at(field, t, args...)`: bind time `t` (and optional trailing context
  `args...`) and return an `AbstractMagneticField` callable as `bound(r)`.
- Broadcasting treats `field` as a scalar (`Base.broadcastable(field) = Ref(field)`),
  enabling `field.(rs)` and `field.(rs, ts)`. To fill a buffer, use `dr .= field(r)`.
"""
abstract type AbstractMagneticField end

@inline (field::AbstractMagneticField)(x, y, z) = field(SVector(x, y, z))

@inline function (field::AbstractMagneticField)(r, t)
    if r isa AbstractVector && (t isa AbstractVector || t isa Tuple)
        throw(
            ArgumentError(
                "in-place `field(dr, r)` was removed; use `dr .= field(r)`"
            )
        )
    end
    return field(r)
end

"""
    at(field::AbstractMagneticField, t, args...) -> AbstractMagneticField

Return `field` with time bound to `t` (and optional trailing context `args...`, such as
a coordinate frame), callable as `bound(r)` with time-only state precomputed. Static
fields return themselves unchanged.
"""
@inline at(field::AbstractMagneticField, t, args...) = field

Base.broadcastable(field::AbstractMagneticField) = Ref(field)

"""
    AbstractCurrentSource

Abstract supertype for all current sources.
"""
abstract type AbstractCurrentSource end

"""
    AbstractSolver

Abstract supertype for all magnetic field solvers.
"""
abstract type AbstractSolver end

"""
    current_density(field::AbstractMagneticField, r)

Return the current density vector [A/m²] at position `r` for the given magnetic field model.
"""
function current_density end

"""
    vector_potential(field::AbstractMagneticField, r)

Return the magnetic vector potential **A** at position `r` for the given field model.
"""
function vector_potential end

"""
    field_and_potential(field::AbstractMagneticField, r) -> (B, A)

Return `(B, A)` at position `r`, where `B = field(r)` and `A = vector_potential(field, r)`.
"""
@inline function field_and_potential(field::AbstractMagneticField, r)
    return (field(r), vector_potential(field, r))
end

@inline function field_and_potential(field::AbstractMagneticField, x, y, z)
    return field_and_potential(field, SVector(x, y, z))
end

"""
    evaluate!(ws, field::AbstractMagneticField, r)

Evaluate `field` at `r` using preallocated scratch workspace `ws`.
"""
function evaluate! end

"""
    poloidal_flux(field::AbstractMagneticField, r)

Return the poloidal magnetic flux `ψ` at position `r` for axisymmetric field models.
"""
function poloidal_flux end

@inline _pos_eltype(::AbstractVector{T}) where {T} = T
@inline function _pos_eltype(r::Tuple)
    n = length(r)
    n == 2 && return promote_type(typeof(r[1]), typeof(r[2]))
    return promote_type(typeof(r[1]), typeof(r[2]), typeof(r[3]))
end
@inline _pos_eltype(r) = eltype(r)

@inline _promote_float(::Type{T}, r) where {T} = float(promote_type(T, _pos_eltype(r)))
@inline _promote_float(r) = float(_pos_eltype(r))

"""
    NullField <: AbstractMagneticField

A magnetic field that is zero everywhere.
"""
struct NullField <: AbstractMagneticField end

@inline (::NullField)(r) = zero(SVector{3, _promote_float(r)})
@inline function (::NullField)(x, y, z)
    return zero(SVector{3, float(promote_type(typeof(x), typeof(y), typeof(z)))})
end
@inline current_density(::NullField, r) = zero(SVector{3, _promote_float(r)})
@inline vector_potential(::NullField, r) = zero(SVector{3, _promote_float(r)})
@inline function field_and_potential(::NullField, r)
    z = zero(SVector{3, _promote_float(r)})
    return (z, z)
end
