# [ODIL Inverse Solver](@id inverse_odil)

**Optimizing a Discrete Loss (ODIL)** formulates inverse field reconstruction as
direct optimization over nodal potential values on a uniform grid, rather than
global radial-basis expansions or Cauchy marching. [`ODILSolver`](@ref) minimizes
a weighted nonlinear least-squares objective combining observations, discrete
PDE residuals, and smoothness/profile regularization via multiresolution sparse
Levenberg–Marquardt.

See [ODIL Inverse Reconstruction](@ref odil_example) for worked 2D and 3D demos.

## Composable problem specification

An [`ODILProblem`](@ref) pairs a discrete **state**, an optional **physics model**,
and one or more **observation sets**:

```julia
prob = ODILProblem(state, physics, observations; initial_state = nothing)
field = solve(ODILSolver(; ...), prob)
```

Omitting `physics` (or passing `physics = nothing`) solves a **kinematic** fit
that enforces only the state's built-in ``\nabla \cdot \mathbf{B} = 0``,
gauge/smoothness regularization, and the supplied observations.

### Discrete states

| State | Representation | Returned field | Compatible physics |
|:--|:--|:--|:--|
| [`FluxGrid2D`](@ref) (`geometry = :axisymmetric`) | Uniform ``(R, Z)`` poloidal flux ``\psi`` with ``R_{\min} > 0`` | [`FluxField2D`](@ref) (``C^2`` B-spline) | `nothing`, [`VacuumModel`](@ref), [`GradShafranovModel`](@ref), [`CustomPDEModel`](@ref) |
| [`FluxGrid2D`](@ref) (`geometry = :planar`) | Uniform ``(x, y)`` flux ``A`` in a supplied local `frame` and `origin` | [`FluxField2D`](@ref) (``C^2`` B-spline) | `nothing`, [`VacuumModel`](@ref), [`GradShafranovModel`](@ref), [`CustomPDEModel`](@ref) |
| [`ScalarPotentialGrid3D`](@ref) | Uniform 3D scalar potential ``\Phi`` (``\mathbf{B} = -\nabla\Phi``) | [`ScalarPotentialField3D`](@ref) (``C^2`` B-spline) | [`VacuumModel`](@ref), [`CustomPDEModel`](@ref) |
| [`VectorPotentialGrid3D`](@ref) | Uniform 3D vector potential ``\mathbf{A}`` (``\mathbf{B} = \nabla \times \mathbf{A}``) | [`VectorPotentialField3D`](@ref) (``C^2`` B-spline) | `nothing`, [`VacuumModel`](@ref), [`ForceFreeModel`](@ref), [`CustomPDEModel`](@ref) |

### Physics models

- **`nothing`**: kinematic divergence-free fit with no equilibrium PDE.
- [`VacuumModel`](@ref)`()`: enforces ``\Delta^*\psi = 0`` (axisymmetric 2D),
  ``\nabla^2 A = 0`` (planar 2D), ``\nabla^2 \Phi = 0`` (3D scalar potential),
  or ``\nabla \times \mathbf{B} = 0`` (3D vector potential).
- [`GradShafranovModel`](@ref)`(; pressure_degree = 3, axial_degree = 2)`:
  couples 2D nodal flux with Chebyshev flux-function profiles for thermal
  pressure and axial/toroidal field. Set `axial_degree = -1` to disable the
  out-of-plane profile.
- [`ForceFreeModel`](@ref)`(; alpha = nothing)`: 3D constraint on
  [`VectorPotentialGrid3D`](@ref):
  - `alpha = nothing`: nonlinear force-free (NLFFF) ``\mathbf{J} \times \mathbf{B} = 0``.
  - `alpha = :free`: linear force-free ``\nabla \times \mathbf{B} = \alpha \mathbf{B}``
    with jointly fitted scalar ``\alpha`` [1/m].
  - `alpha::Real`: linear force-free with fixed ``\alpha`` [1/m].
- [`CustomPDEModel`](@ref)`(residual; params = nothing, scale = 1.0)`: arbitrary
  pointwise discrete PDE constraint with optional jointly fitted parameters (see
  [Custom PDEs with ForwardDiff](@ref odil_custom_pde) below).

### Observation sets

Supply a single observation object, a tuple, or a vector of:

- [`FieldObservations`](@ref)`(positions, values; uncertainties = nothing)`:
  vector probes (`n × 3` in tesla; non-finite entries mark missing components).
- [`DirectionalObservations`](@ref)`(positions, directions, values; uncertainties = nothing)`:
  scalar projections ``\hat{\mathbf{d}} \cdot \mathbf{B}`` (single-axis probes
  or normal-field boundary samples).
- [`FluxObservations`](@ref)`(positions, values; uncertainties = nothing)`:
  poloidal flux ``\psi`` or planar flux ``A`` (2D flux grids).
- [`PressureObservations`](@ref)`(positions, values; uncertainties = nothing)`:
  isotropic thermal pressure [Pa] (used with [`GradShafranovModel`](@ref)).
- [`CurrentObservations`](@ref)`(positions, values; uncertainties = nothing)`:
  scalar out-of-plane current (2D) or `n × 3` vector current density (3D) [A/m²].

For single planar spacecraft crossings, the convenience constructor
`ODILProblem(times, B_observed, pressure; crossing_velocity, invariant_axis, y, ...)`
mirrors [`reconstruct_grad_shafranov`](@ref) and integrates ``A(x, 0) = -\int B_y\,dx``
for warm-start and gauge fixing.

## Solver controls and linear backends

[`ODILSolver`](@ref) accepts:

- `levels = 3`: number of coarse-to-fine multiresolution grid levels.
- `pde_weight = 10.0`: relative weight multiplying normalized PDE residuals.
- `smoothness = 1.0e-5`: weight on second-derivative smoothness regularization.
- `profile_regularization = 1.0e-8`: regularization for Chebyshev profile modes.
- `maxiters = 50`, `abstol = 1.0e-9`, `reltol = 1.0e-9`: Levenberg–Marquardt
  iteration and stopping tolerances.
- `linsolve = nothing`: uses sparse CHOLMOD on the damped normal equations by
  default (with automatic matrix-free Jacobi-PCG on large 3D grids). Pass any
  `LinearSolve.jl` algorithm (e.g., `UMFPACKFactorization()`) to override.
- `store_covariance = false`: set to `true` to store the Gauss–Newton Laplace
  covariance factor for [`field_covariance`](@ref).

When calibrated `uncertainties` are supplied, observation residuals are weighted
by ``1 / \sigma_i``. PDE weights also include ``B_0 / \sigma_{B,\mathrm{ref}}``,
where ``\sigma_{B,\mathrm{ref}}`` is the median magnetic uncertainty. Uniformly
reducing magnetic uncertainties therefore does not by itself weaken the PDE
constraints relative to magnetic observations or require increasing `pde_weight`.

## [Custom PDEs with ForwardDiff](@id odil_custom_pde)

[`CustomPDEModel`](@ref) uses an optional `ForwardDiff` package extension to
differentiate only the local stencil jet at each interior grid node into exact
sparse Jacobian triplets—no global graph coloring is required. Load
`using ForwardDiff` before calling [`solve`](@ref).

`residual(s)` (or `residual(s, p)` when `params !== nothing`) returns a real
scalar, tuple, or vector of PDE residual entries evaluated on the local jet `s`:

- [`FluxGrid2D`](@ref): `s = (; psi, dx, dy, dxx, dyy, laplacian, x, y)` where
  `laplacian` is ``\Delta^*\psi`` (`:axisymmetric`) or ``\nabla^2 A`` (`:planar`).
- [`ScalarPotentialGrid3D`](@ref):
  `s = (; phi, dx, dy, dz, dxx, dyy, dzz, laplacian, B, x, y, z)`.
- [`VectorPotentialGrid3D`](@ref): `s = (; A, B, curlB, J, x, y, z)`.

`scale` divides raw residuals to normalize their units before multiplying by
`pde_weight`. `PressureObservations` is reserved for [`GradShafranovModel`](@ref).

## Evaluation, diagnostics, and Laplace uncertainty

All returned field types are callable at Cartesian positions in metres and
return Cartesian ``\mathbf{B}`` in tesla (raising `DomainError` outside the
grid box). All support [`current_density`](@ref) and `field.diagnostics`
(convergence flag, iteration counts, per-observation RMS residuals,
`pde_residual_rms`, and model-specific outputs such as `alpha` or `params`).
Additional accessors depend on the state:

- [`FluxField2D`](@ref): [`poloidal_flux`](@ref), [`flux_function`](@ref),
  [`thermal_pressure`](@ref) (when fitted with [`GradShafranovModel`](@ref)).
- [`ScalarPotentialField3D`](@ref): [`scalar_potential`](@ref).
- [`VectorPotentialField3D`](@ref): [`vector_potential`](@ref),
  [`field_and_potential`](@ref).

When `store_covariance = true`, [`field_covariance`](@ref)`(field, pos)` returns
the ``3 \times 3`` conditional covariance matrix ``\Sigma_B(\mathbf{x})`` in T²
propagated from the Gauss–Newton normal matrix ``H = J^\mathsf{T} J`` (with
exact not-a-knot cubic B-spline adjoint sensitivities, marginalizing over free
``\alpha`` or custom `params` when present). Because this is a **local Laplace
approximation**, it reflects the assumed measurement uncertainties, discrete PDE
weights, and grid resolution—not unmodeled physics or full nonlinear posteriors.

## Validation and related guides

- [ODIL Inverse Reconstruction](@ref odil_example): worked 2D planar
  multi-spacecraft, 2D axisymmetric tokamak, 3D force-free, and
  `CustomPDEModel` demos.
- [Choosing an inverse method](@ref inverse_methods): assumptions and
  trade-offs compared with RBF and spacecraft GSR solvers.
- [API Reference](@ref): complete type and keyword listings.
