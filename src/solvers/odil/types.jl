"""
    AbstractODILState

Abstract supertype for discrete state representations optimized by [`ODILSolver`](@ref),
such as [`FluxGrid2D`](@ref) (and future 3D potential or field grids).
"""
abstract type AbstractODILState end

"""
    AbstractPhysicsModel

Abstract supertype for PDE physics constraints enforced by [`ODILSolver`](@ref),
such as [`VacuumModel`](@ref) and [`GradShafranovModel`](@ref).
"""
abstract type AbstractPhysicsModel end

"""
    AbstractObservation

Abstract supertype for weighted measurement sets supplied to [`ODILProblem`](@ref).
"""
abstract type AbstractObservation end

function _validate_obs_positions(positions::AbstractMatrix{<:Real})
    nd = size(positions, 2)
    (nd == 2 || nd == 3) ||
        throw(ArgumentError("observation positions must have 2 or 3 columns"))
    all(isfinite, positions) ||
        throw(ArgumentError("observation positions must be finite"))
    return nothing
end

function _validate_obs_unc(uncertainties, values, ::Type{T}, name::AbstractString) where {T}
    uncertainties === nothing && return nothing
    size(uncertainties) == size(values) ||
        throw(ArgumentError("$name must match observation values shape"))
    out = similar(values, T)
    out .= uncertainties
    for k in eachindex(out, values)
        isfinite(values[k]) || continue
        isfinite(out[k]) && out[k] > 0 ||
            throw(ArgumentError("$name must be finite and positive"))
    end
    return out
end

function _obs_float_type(positions, values, uncertainties)
    T = promote_type(Float64, eltype(positions), eltype(values))
    uncertainties === nothing && return T
    return promote_type(T, eltype(uncertainties))
end

"""
    FieldObservations(positions, values; uncertainties = nothing) <: AbstractObservation

Vector magnetic field measurements `values` (`n × 3`, in tesla) at `positions`
(`n × 2` for 2D grids or `n × 3` for 3D grids). Non-finite components of `values`
denote missing measurements.
"""
struct FieldObservations{T <: AbstractFloat, U <: Union{Nothing, Matrix{T}}} <:
    AbstractObservation
    positions::Matrix{T}
    values::Matrix{T}
    uncertainties::U
end

function FieldObservations(
        positions::AbstractMatrix{<:Real},
        values::AbstractMatrix{<:Real};
        uncertainties = nothing,
    )
    _validate_obs_positions(positions)
    size(values) == (size(positions, 1), 3) ||
        throw(ArgumentError("FieldObservations values must be an n × 3 matrix"))
    T = _obs_float_type(positions, values, uncertainties)
    pos_T = Matrix{T}(positions)
    val_T = Matrix{T}(values)
    unc_T = _validate_obs_unc(uncertainties, val_T, T, "uncertainties")
    return FieldObservations{T, typeof(unc_T)}(pos_T, val_T, unc_T)
end

"""
    DirectionalObservations(positions, directions, values; uncertainties = nothing)

Scalar projections `d̂ ⋅ B` (`values`, length `n`, in tesla) along unit vectors
`directions` (`n × 3`) at `positions` (`n × 2` or `n × 3`). Covers single-axis
probes and boundary normal-field constraints (`n̂ ⋅ B`).
"""
struct DirectionalObservations{T <: AbstractFloat, U <: Union{Nothing, Vector{T}}} <:
    AbstractObservation
    positions::Matrix{T}
    directions::Matrix{T}
    values::Vector{T}
    uncertainties::U
end

function DirectionalObservations(
        positions::AbstractMatrix{<:Real},
        directions::AbstractMatrix{<:Real},
        values::AbstractVector{<:Real};
        uncertainties = nothing,
    )
    _validate_obs_positions(positions)
    n = size(positions, 1)
    size(directions) == (n, 3) ||
        throw(ArgumentError("DirectionalObservations directions must be an n × 3 matrix"))
    all(isfinite, directions) ||
        throw(ArgumentError("DirectionalObservations directions must be finite"))
    length(values) == n ||
        throw(ArgumentError("DirectionalObservations values length must match positions"))
    for row in eachrow(directions)
        isapprox(norm(row), 1; atol = 1.0e-8, rtol = 1.0e-8) ||
            throw(ArgumentError("DirectionalObservations directions must be unit vectors"))
    end
    T = promote_type(
        Float64, eltype(positions), eltype(directions), eltype(values),
        uncertainties === nothing ? Float64 : eltype(uncertainties),
    )
    pos_T = Matrix{T}(positions)
    dir_T = Matrix{T}(directions)
    val_T = Vector{T}(values)
    unc_T = _validate_obs_unc(uncertainties, val_T, T, "uncertainties")
    return DirectionalObservations{T, typeof(unc_T)}(pos_T, dir_T, val_T, unc_T)
end

"""
    FluxObservations(positions, values; uncertainties = nothing) <: AbstractObservation

Scalar flux measurements (`ψ` [T·m²/rad] for axisymmetric fields or `A` [T·m] for planar
fields) at `positions` (`n × 2` or `n × 3`).
"""
struct FluxObservations{T <: AbstractFloat, U <: Union{Nothing, Vector{T}}} <:
    AbstractObservation
    positions::Matrix{T}
    values::Vector{T}
    uncertainties::U
end

function FluxObservations(
        positions::AbstractMatrix{<:Real},
        values::AbstractVector{<:Real};
        uncertainties = nothing,
    )
    _validate_obs_positions(positions)
    length(values) == size(positions, 1) ||
        throw(ArgumentError("FluxObservations values length must match positions"))
    T = _obs_float_type(positions, values, uncertainties)
    pos_T = Matrix{T}(positions)
    val_T = Vector{T}(values)
    unc_T = _validate_obs_unc(uncertainties, val_T, T, "uncertainties")
    return FluxObservations{T, typeof(unc_T)}(pos_T, val_T, unc_T)
end

"""
    PressureObservations(positions, values; uncertainties = nothing) <: AbstractObservation

Isotropic thermal pressure measurements [Pa] at `positions` (`n × 2` or `n × 3`).
"""
struct PressureObservations{T <: AbstractFloat, U <: Union{Nothing, Vector{T}}} <:
    AbstractObservation
    positions::Matrix{T}
    values::Vector{T}
    uncertainties::U
end

function PressureObservations(
        positions::AbstractMatrix{<:Real},
        values::AbstractVector{<:Real};
        uncertainties = nothing,
    )
    _validate_obs_positions(positions)
    length(values) == size(positions, 1) ||
        throw(ArgumentError("PressureObservations values length must match positions"))
    T = _obs_float_type(positions, values, uncertainties)
    pos_T = Matrix{T}(positions)
    val_T = Vector{T}(values)
    unc_T = _validate_obs_unc(uncertainties, val_T, T, "uncertainties")
    return PressureObservations{T, typeof(unc_T)}(pos_T, val_T, unc_T)
end

"""
    CurrentObservations(positions, values; uncertainties = nothing) <: AbstractObservation

Current density measurements [A/m²] at `positions`. `values` is a length-`n` vector for
scalar out-of-plane current (`J_ϕ` or `J_z` in 2D) or an `n × 3` matrix for full 3D `J`.
"""
struct CurrentObservations{
        T <: AbstractFloat,
        V <: Union{Vector{T}, Matrix{T}},
        U <: Union{Nothing, V},
    } <: AbstractObservation
    positions::Matrix{T}
    values::V
    uncertainties::U
end

function CurrentObservations(
        positions::AbstractMatrix{<:Real},
        values::AbstractVector{<:Real};
        uncertainties = nothing,
    )
    _validate_obs_positions(positions)
    length(values) == size(positions, 1) ||
        throw(ArgumentError("CurrentObservations values length must match positions"))
    T = _obs_float_type(positions, values, uncertainties)
    pos_T = Matrix{T}(positions)
    val_T = Vector{T}(values)
    unc_T = _validate_obs_unc(uncertainties, val_T, T, "uncertainties")
    return CurrentObservations{T, Vector{T}, typeof(unc_T)}(pos_T, val_T, unc_T)
end

function CurrentObservations(
        positions::AbstractMatrix{<:Real},
        values::AbstractMatrix{<:Real};
        uncertainties = nothing,
    )
    _validate_obs_positions(positions)
    size(values) == (size(positions, 1), 3) ||
        throw(ArgumentError("CurrentObservations matrix values must be n × 3"))
    T = _obs_float_type(positions, values, uncertainties)
    pos_T = Matrix{T}(positions)
    val_T = Matrix{T}(values)
    unc_T = _validate_obs_unc(uncertainties, val_T, T, "uncertainties")
    return CurrentObservations{T, Matrix{T}, typeof(unc_T)}(pos_T, val_T, unc_T)
end

"""
    VacuumModel() <: AbstractPhysicsModel

Current-free physics constraint (`Δ*ψ = 0` for axisymmetric [`FluxGrid2D`](@ref),
`∇²A = 0` for planar [`FluxGrid2D`](@ref)).
"""
struct VacuumModel <: AbstractPhysicsModel end

"""
    GradShafranovModel(; pressure_degree = 3, axial_degree = 2) <: AbstractPhysicsModel

2D magnetohydrostatic equilibrium physics model coupling nodal flux with Chebyshev
flux-function profiles for pressure (`pressure_degree >= 1`) and axial/toroidal field
(`axial_degree >= -1`; `-1` or absent out-of-plane magnetic measurements disable the
profile).
"""
struct GradShafranovModel <: AbstractPhysicsModel
    pressure_degree::Int
    axial_degree::Int
end

function GradShafranovModel(; pressure_degree::Integer = 3, axial_degree::Integer = 2)
    pressure_degree >= 1 || throw(ArgumentError("pressure_degree must be >= 1"))
    axial_degree >= -1 || throw(ArgumentError("axial_degree must be >= -1"))
    return GradShafranovModel(Int(pressure_degree), Int(axial_degree))
end

"""
    FluxGrid2D(domain; grid_size = (49, 49), geometry = :axisymmetric,
               frame = I, origin = 0) <: AbstractODILState

Uniform 2D scalar-flux grid state for [`ODILProblem`](@ref), producing a divergence-free
C² [`FluxField2D`](@ref).

- `geometry = :axisymmetric`: `domain = (Rmin, Rmax, Zmin, Zmax)` with `Rmin > 0`.
- `geometry = :planar`: `domain = (xmin, xmax, ymin, ymax)` in the local frame defined
  by orthogonal `frame` and Cartesian `origin`.
"""
struct FluxGrid2D{T <: AbstractFloat} <: AbstractODILState
    domain::NTuple{4, T}
    grid_size::Tuple{Int, Int}
    geometry::Symbol
    frame::SMatrix{3, 3, T, 9}
    origin::SVector{3, T}
end

function FluxGrid2D(
        domain;
        grid_size::Tuple{Integer, Integer} = (49, 49),
        geometry::Symbol = :axisymmetric,
        frame = one(SMatrix{3, 3, Float64, 9}),
        origin = zero(SVector{3, Float64}),
    )
    geometry in (:axisymmetric, :planar) ||
        throw(ArgumentError("geometry must be :axisymmetric or :planar"))
    length(domain) == 4 || throw(ArgumentError("domain must contain four bounds"))
    grid_size[1] >= 5 && grid_size[2] >= 5 ||
        throw(ArgumentError("grid_size entries must be >= 5"))
    size(frame) == (3, 3) && all(isfinite, frame) ||
        throw(ArgumentError("frame must be a finite 3 × 3 matrix"))
    length(origin) == 3 && all(isfinite, origin) ||
        throw(ArgumentError("origin must contain three finite coordinates"))
    T = promote_type(Float64, eltype(domain), eltype(frame), eltype(origin))
    dom = NTuple{4, T}(T.(Tuple(domain)))
    all(isfinite, dom) && dom[2] > dom[1] && dom[4] > dom[3] ||
        throw(ArgumentError("domain bounds must be finite and strictly increasing"))
    if geometry === :axisymmetric
        dom[1] > 0 || throw(ArgumentError("domain Rmin must be positive"))
    end
    frame_T = SMatrix{3, 3, T, 9}(frame)
    tol = max(T(1.0e-8), 100 * eps(T))
    isapprox(frame_T' * frame_T, one(SMatrix{3, 3, T, 9}); atol = tol, rtol = tol) &&
        det(frame_T) > 0 ||
        throw(ArgumentError("frame must be a right-handed orthonormal 3 × 3 matrix"))
    return FluxGrid2D{T}(
        dom,
        (Int(grid_size[1]), Int(grid_size[2])),
        geometry,
        frame_T,
        SVector{3, T}(origin),
    )
end

"""
    ODILProblem(state, physics, observations; initial_state = nothing)
    ODILProblem(state, observations; initial_state = nothing)

Inverse problem specification combining a discrete [`AbstractODILState`](@ref), an
optional [`AbstractPhysicsModel`](@ref), one or more [`AbstractObservation`](@ref) sets,
and an optional `initial_state` warm-start. Omitting `physics` (or passing
`physics = nothing`) solves a kinematic fit enforcing only the state's built-in
`∇·B = 0`, gauge/smoothness regularization, and the supplied observations. Solve with
[`solve`](@ref)`(ODILSolver(...), prob)`.
"""
struct ODILProblem{
        S <: AbstractODILState,
        P <: Union{Nothing, AbstractPhysicsModel},
        O <: Tuple{Vararg{AbstractObservation}},
        I,
    }
    state::S
    physics::P
    observations::O
    initial_state::I
end

function ODILProblem(
        state::S,
        physics::P,
        observations::Tuple{Vararg{AbstractObservation}};
        initial_state = nothing,
    ) where {S <: AbstractODILState, P <: Union{Nothing, AbstractPhysicsModel}}
    isempty(observations) &&
        throw(ArgumentError("at least one observation set is required"))
    return ODILProblem{S, P, typeof(observations), typeof(initial_state)}(
        state, physics, observations, initial_state
    )
end

function ODILProblem(
        state::AbstractODILState,
        physics::Union{Nothing, AbstractPhysicsModel},
        observation::AbstractObservation;
        initial_state = nothing,
    )
    return ODILProblem(state, physics, (observation,); initial_state)
end

function ODILProblem(
        state::AbstractODILState,
        physics::Union{Nothing, AbstractPhysicsModel},
        observations::AbstractVector{<:AbstractObservation};
        initial_state = nothing,
    )
    isempty(observations) &&
        throw(ArgumentError("at least one observation set is required"))
    return ODILProblem(state, physics, Tuple(observations); initial_state)
end

function ODILProblem(
        state::AbstractODILState,
        observations::Tuple{Vararg{AbstractObservation}};
        initial_state = nothing,
    )
    return ODILProblem(state, nothing, observations; initial_state)
end

function ODILProblem(
        state::AbstractODILState,
        observation::AbstractObservation;
        initial_state = nothing,
    )
    return ODILProblem(state, nothing, (observation,); initial_state)
end

function ODILProblem(
        state::AbstractODILState,
        observations::AbstractVector{<:AbstractObservation};
        initial_state = nothing,
    )
    return ODILProblem(state, nothing, observations; initial_state)
end

"""
    ODILSolver(; levels = 3, pde_weight = 10.0, smoothness = 1.0e-5,
               profile_regularization = 1.0e-8, maxiters = 50,
               abstol = 1.0e-9, reltol = 1.0e-9, linsolve = nothing,
               store_covariance = false) <: AbstractSolver

Multiresolution sparse Levenberg-Marquardt solver for [`ODILProblem`](@ref).

Uses SuiteSparse CHOLMOD on the damped normal equations when `linsolve === nothing`, or
any `LinearSolve.jl` algorithm supplied via `linsolve`. Set `store_covariance = true` to
store the Gauss-Newton Laplace posterior covariance factor in `field.diagnostics.covariance`
for use with [`field_covariance`](@ref).
"""
struct ODILSolver{T <: AbstractFloat, ALG} <: AbstractSolver
    levels::Int
    pde_weight::T
    smoothness::T
    profile_regularization::T
    maxiters::Int
    abstol::T
    reltol::T
    linsolve::ALG
    store_covariance::Bool
end

function ODILSolver(;
        levels::Integer = 3,
        pde_weight::Real = 10.0,
        smoothness::Real = 1.0e-5,
        profile_regularization::Real = 1.0e-8,
        maxiters::Integer = 50,
        abstol::Real = 1.0e-9,
        reltol::Real = 1.0e-9,
        linsolve = nothing,
        store_covariance::Bool = false,
    )
    levels >= 1 || throw(ArgumentError("levels must be >= 1"))
    maxiters >= 1 || throw(ArgumentError("maxiters must be >= 1"))
    for (name, val) in (
            ("pde_weight", pde_weight),
            ("smoothness", smoothness),
            ("profile_regularization", profile_regularization),
            ("abstol", abstol),
            ("reltol", reltol),
        )
        isfinite(val) && val > 0 ||
            throw(ArgumentError("$name must be finite and positive"))
    end
    T = promote_type(
        Float64,
        typeof(pde_weight),
        typeof(smoothness),
        typeof(profile_regularization),
        typeof(abstol),
        typeof(reltol),
    )
    return ODILSolver{T, typeof(linsolve)}(
        Int(levels),
        T(pde_weight),
        T(smoothness),
        T(profile_regularization),
        Int(maxiters),
        T(abstol),
        T(reltol),
        linsolve,
        Bool(store_covariance),
    )
end

function _validate_grid3d(domain, grid_size::Tuple{Integer, Integer, Integer})
    length(domain) == 6 || throw(ArgumentError("domain must contain six bounds"))
    all(>=(5), grid_size) || throw(ArgumentError("grid_size entries must be >= 5"))
    T = promote_type(Float64, eltype(domain))
    dom = NTuple{6, T}(T.(Tuple(domain)))
    all(isfinite, dom) && dom[2] > dom[1] && dom[4] > dom[3] && dom[6] > dom[5] ||
        throw(ArgumentError("domain bounds must be finite and strictly increasing"))
    return dom, (Int(grid_size[1]), Int(grid_size[2]), Int(grid_size[3]))
end

"""
    ScalarPotentialGrid3D(domain; grid_size = (21, 21, 21)) <: AbstractODILState

Uniform 3D magnetic scalar-potential grid state (`B = -∇Φ`) for [`ODILProblem`](@ref),
producing a curl-free C² [`ScalarPotentialField3D`](@ref) over
`domain = (xmin, xmax, ymin, ymax, zmin, zmax)`.
"""
struct ScalarPotentialGrid3D{T <: AbstractFloat} <: AbstractODILState
    domain::NTuple{6, T}
    grid_size::Tuple{Int, Int, Int}
end

function ScalarPotentialGrid3D(
        domain; grid_size::Tuple{Integer, Integer, Integer} = (21, 21, 21)
    )
    dom, gs = _validate_grid3d(domain, grid_size)
    return ScalarPotentialGrid3D{eltype(dom)}(dom, gs)
end

"""
    VectorPotentialGrid3D(domain; grid_size = (17, 17, 17)) <: AbstractODILState

Uniform 3D magnetic vector-potential grid state (`B = ∇ × A`) for [`ODILProblem`](@ref),
producing a divergence-free C² [`VectorPotentialField3D`](@ref) over
`domain = (xmin, xmax, ymin, ymax, zmin, zmax)`.
"""
struct VectorPotentialGrid3D{T <: AbstractFloat} <: AbstractODILState
    domain::NTuple{6, T}
    grid_size::Tuple{Int, Int, Int}
end

function VectorPotentialGrid3D(
        domain; grid_size::Tuple{Integer, Integer, Integer} = (17, 17, 17)
    )
    dom, gs = _validate_grid3d(domain, grid_size)
    return VectorPotentialGrid3D{eltype(dom)}(dom, gs)
end

"""
    ForceFreeModel(; alpha = nothing) <: AbstractPhysicsModel

3D force-free equilibrium constraint for [`VectorPotentialGrid3D`](@ref):

- `alpha = nothing`: nonlinear force-free (NLFFF) constraint `J × B = 0`.
- `alpha = :free`: linear force-free constraint `∇ × B = α B` with jointly fitted scalar
  `α` [1/m].
- `alpha::Real`: linear force-free constraint `∇ × B = α B` with fixed `α` [1/m].
"""
struct ForceFreeModel{A <: Union{Nothing, Symbol, AbstractFloat}} <: AbstractPhysicsModel
    alpha::A
end

function ForceFreeModel(; alpha = nothing)
    if alpha === nothing
        return ForceFreeModel{Nothing}(nothing)
    elseif alpha === :free
        return ForceFreeModel{Symbol}(:free)
    elseif alpha isa Real
        a = float(alpha)
        isfinite(a) || throw(ArgumentError("alpha must be finite"))
        return ForceFreeModel{typeof(a)}(a)
    end
    throw(ArgumentError("alpha must be nothing, :free, or a finite real number"))
end

"""
    CustomPDEModel(residual; params = nothing, scale = 1.0) <: AbstractPhysicsModel

User-defined pointwise discrete PDE constraint for [`ODILProblem`](@ref), differentiated
automatically via the `ForwardDiff` package extension (load `using ForwardDiff` before
calling [`solve`](@ref)).

`residual` accepts a local jet `NamedTuple` `s` (and optionally a parameter vector `p`
when `params !== nothing`) and returns a scalar, tuple, or vector of PDE residual values
enforced at every interior grid node:

- [`FluxGrid2D`](@ref): `s = (; psi, dx, dy, dxx, dyy, laplacian, x, y)` where
  `laplacian` is `Δ*ψ` for `:axisymmetric` and `∇²A` for `:planar`.
- [`ScalarPotentialGrid3D`](@ref):
  `s = (; phi, dx, dy, dz, dxx, dyy, dzz, laplacian, B, x, y, z)`.
- [`VectorPotentialGrid3D`](@ref): `s = (; A, B, curlB, J, x, y, z)`.

`scale` divides the raw residual to normalize its units relative to `pde_weight`.
"""
struct CustomPDEModel{F, T <: AbstractFloat, P <: Union{Nothing, Vector{T}}} <:
    AbstractPhysicsModel
    residual::F
    params::P
    scale::T
end

function CustomPDEModel(residual; params = nothing, scale::Real = 1.0)
    isfinite(scale) && scale > 0 ||
        throw(ArgumentError("scale must be finite and positive"))
    if params === nothing
        T = promote_type(Float64, typeof(scale))
        return CustomPDEModel{typeof(residual), T, Nothing}(residual, nothing, T(scale))
    end
    params isa AbstractVector{<:Real} ||
        throw(ArgumentError("params must be nothing or a vector of finite real numbers"))
    isempty(params) && throw(ArgumentError("params must be non-empty"))
    all(isfinite, params) || throw(ArgumentError("params must be finite"))
    T = promote_type(Float64, eltype(params), typeof(scale))
    p_T = Vector{T}(params)
    return CustomPDEModel{typeof(residual), T, Vector{T}}(residual, p_T, T(scale))
end
