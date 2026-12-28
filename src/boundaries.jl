"""
    AbstractBoundary

Abstract supertype for all magnetic field boundary conditions.
"""
abstract type AbstractBoundary end

"""
    OpenBoundary <: AbstractBoundary

Free-space boundary condition: the field decays naturally to zero at infinity.
This is the default for point-source solvers such as `BiotSavart`.
"""
struct OpenBoundary <: AbstractBoundary end

"""
    PeriodicBoundary <: AbstractBoundary

Periodic boundary condition: sources are replicated at integer multiples of the given
period in each Cartesian direction before field summation.

# Fields
- `period::SVector{3, Float64}`: box side lengths (Lx, Ly, Lz) [m].
- `n_images::NTuple{3, Int}`: number of periodic image layers `(nx, ny, nz)` summed in
  each direction for direct `BiotSavart` summation (axes with `period[k] <= 0` are
  treated as non-periodic).
"""
struct PeriodicBoundary <: AbstractBoundary
    period::SVector{3, Float64}
    n_images::NTuple{3, Int}
end

function PeriodicBoundary(period; n_images = (1, 1, 1))
    length(period) >= 3 || throw(ArgumentError("period must have 3 components"))
    imgs = (Int(n_images[1]), Int(n_images[2]), Int(n_images[3]))
    all(>=(0), imgs) || throw(ArgumentError("n_images must be non-negative"))
    p = SVector{3, Float64}(period[1], period[2], period[3])
    return PeriodicBoundary(p, imgs)
end

"""
    ConductingWall <: AbstractBoundary

Planar perfectly-conducting wall boundary condition, implemented via the
method of images.  The wall is an infinite plane whose normal points along one
of the Cartesian axes.

# Fields
- `axis::Int`: axis perpendicular to the wall (1 = x, 2 = y, 3 = z).
- `position::Float64`: coordinate of the wall along that axis [m].
"""
struct ConductingWall <: AbstractBoundary
    axis::Int
    position::Float64
end

"""
    ConductingSphere <: AbstractBoundary

Perfectly-conducting spherical boundary condition solved numerically via a
boundary-element method (BEM).  The sphere surface is discretized into patches;
a linear system is solved for the induced surface current **K** that cancels the
normal component of the incident field at every patch centre.

# Fields
- `center::SVector{3,Float64}`: centre of the sphere [m].
- `radius::Float64`: radius of the sphere [m].
- `n_theta::Int`: number of patches in the polar (latitude) direction.
- `n_phi::Int`: number of patches in the azimuthal (longitude) direction.
"""
struct ConductingSphere{T <: AbstractFloat} <: AbstractBoundary
    center::SVector{3, T}
    radius::T
    n_theta::Int
    n_phi::Int

    function ConductingSphere(
            center::AbstractVector, radius::Real,
            n_theta::Int, n_phi::Int
        )
        T = promote_type(eltype(center), typeof(radius))
        T = T <: AbstractFloat ? T : Float64
        return new{T}(SVector{3, T}(center), T(radius), n_theta, n_phi)
    end
end

"""
    ConductingCylinder{T <: AbstractFloat} <: AbstractBoundary

Perfectly-conducting or finite-resistivity axisymmetric cylindrical vacuum chamber
boundary condition solved via a 1D axisymmetric ring boundary-element method
(Ring-BEM).

The chamber is centered at `center` with axis along `z`. Setting `n_radial = 0`
models an open cylindrical shell without endcaps. Setting `inner_radius > 0` adds
a coaxial inner conducting center column. Setting `resistivity > 0` enables
finite-resistivity time-dependent eddy-current evolution via
[`solve_eddy_currents`](@ref) and eigenmode decay times via
[`wall_time_constants`](@ref).

# Fields
- `center::SVector{3, T}`: chamber center [m].
- `radius::T`: outer cylinder radius [m].
- `half_length::T`: axial half-length [m] (endcaps at `center[3] ± half_length`).
- `inner_radius::T`: optional inner column radius [m] (`0` for no center column).
- `n_axial::Int`: number of axial panels along the cylindrical wall(s).
- `n_radial::Int`: number of radial panels per endcap (`0` for open cylinder).
- `resistivity::T`: wall electrical resistivity [Ω·m] (`0` for ideal conductor).
- `wall_thickness::T`: wall thickness [m].
"""
struct ConductingCylinder{T <: AbstractFloat} <: AbstractBoundary
    center::SVector{3, T}
    radius::T
    half_length::T
    inner_radius::T
    n_axial::Int
    n_radial::Int
    resistivity::T
    wall_thickness::T

    function ConductingCylinder(
            center::AbstractVector,
            radius::Real,
            half_length::Real;
            inner_radius::Real = 0.0,
            n_axial::Int = 40,
            n_radial::Int = 20,
            resistivity::Real = 0.0,
            wall_thickness::Real = 0.01
        )
        length(center) >= 3 || throw(ArgumentError("center must have 3 components"))
        radius > 0 || throw(ArgumentError("radius must be positive"))
        half_length > 0 || throw(ArgumentError("half_length must be positive"))
        0 <= inner_radius < radius ||
            throw(ArgumentError("inner_radius must satisfy 0 <= inner_radius < radius"))
        n_axial >= 2 || throw(ArgumentError("n_axial must be >= 2"))
        n_radial >= 0 || throw(ArgumentError("n_radial must be >= 0"))
        resistivity >= 0 || throw(ArgumentError("resistivity must be >= 0"))
        wall_thickness > 0 || throw(ArgumentError("wall_thickness must be positive"))
        T = float(
            promote_type(
                eltype(center), typeof(radius), typeof(half_length),
                typeof(inner_radius), typeof(resistivity), typeof(wall_thickness)
            )
        )
        return new{T}(
            SVector{3, T}(center[1], center[2], center[3]),
            T(radius),
            T(half_length),
            T(inner_radius),
            n_axial,
            n_radial,
            T(resistivity),
            T(wall_thickness)
        )
    end
end

function ConductingCylinder(
        radius::Real,
        half_length::Real;
        center::AbstractVector = SVector(0.0, 0.0, 0.0),
        inner_radius::Real = 0.0,
        n_axial::Int = 40,
        n_radial::Int = 20,
        resistivity::Real = 0.0,
        wall_thickness::Real = 0.01
    )
    return ConductingCylinder(
        center, radius, half_length;
        inner_radius = inner_radius,
        n_axial = n_axial,
        n_radial = n_radial,
        resistivity = resistivity,
        wall_thickness = wall_thickness
    )
end

"""
    PrescribedBoundary{F} <: AbstractBoundary

Dirichlet-type background boundary condition: a prescribed magnetic field
`field_func(r)` is added to the source-computed field everywhere in space.

# Fields
- `field_func::F`: callable with signature `(r::SVector{3}) -> SVector{3}`.
"""
struct PrescribedBoundary{F} <: AbstractBoundary
    field_func::F
end
