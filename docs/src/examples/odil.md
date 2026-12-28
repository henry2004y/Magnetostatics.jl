# [ODIL Inverse Reconstruction](@id odil_example)

**Optimizing a Discrete Loss (ODIL)** replaces global basis expansions and
Cauchy marching with direct optimization of nodal potential values ``\mathbf{u}``
(and any optional profile or PDE parameters ``\boldsymbol{\theta}``) on a
uniform grid:

```math
\min_{\mathbf{u},\,\boldsymbol{\theta}}\;
\frac{1}{2}\left\| \mathbf{r}_{\mathrm{obs}}(\mathbf{u}, \boldsymbol{\theta}) \right\|_2^2
+ \frac{w_{\mathrm{pde}}^2}{2}\left\| \mathbf{r}_{\mathrm{pde}}(\mathbf{u}, \boldsymbol{\theta}) \right\|_2^2
+ \frac{1}{2}\left\| \mathbf{r}_{\mathrm{reg}}(\mathbf{u}, \boldsymbol{\theta}) \right\|_2^2.
```

Because observations, PDEs, and regularization enter as weighted residual blocks,
one multiresolution sparse Levenberg–Marquardt solver ([`ODILSolver`](@ref))
handles single- and multi-spacecraft equilibrium fits, axisymmetric tokamak
reconstructions, 3D force-free fields, and user-defined PDEs differentiated via
`ForwardDiff`. See the [ODIL method guide](@ref inverse_odil) for full API
details.

This page walks through four self-contained demonstrations:

1. **2D planar Grad–Shafranov & multi-spacecraft fusion** with Laplace
   uncertainty (`FluxGrid2D` + `GradShafranovModel`).
2. **2D axisymmetric tokamak equilibrium** fusing probes, flux loops, and
   pressure (`FluxGrid2D` + `GradShafranovModel`).
3. **3D linear force-free vs. kinematic reconstruction** (`VectorPotentialGrid3D`
   + `ForceFreeModel` vs. `physics = nothing`).
4. **Custom PDE parameter inference** via automatic differentiation
   (`CustomPDEModel` + `ForwardDiff`).

```@example odil
using Magnetostatics, StaticArrays, LinearAlgebra
using CairoMakie, FieldTracer, ForwardDiff, Markdown

point_matrix(points) = [p[k] for p in vec(collect(points)), k in 1:3]
rel_err(pred, truth) = norm(pred - truth) / norm(truth)
nothing # hide
```

## 1. Planar Equilibrium, Multi-Spacecraft Fusion & Uncertainty

We revisit the **Fadeev magnetic island** from the
[spacecraft GSR example](@ref grad_shafranov_example), but over a wider strip
``y \in [-0.6L, 0.6L]`` with deterministic 1% magnetic noise of
``0.2\,\mathrm{nT}`` and pressure noise of ``1.5\,\mathrm{pPa}``. Cauchy
marching ([`reconstruct_grad_shafranov`](@ref)) amplifies high-wavenumber noise
exponentially with ``|y|``. ODIL enforces the discrete Grad–Shafranov equation
globally across the strip—and adding a second spacecraft track is simply a
matter of passing more rows to [`FieldObservations`](@ref) and
[`PressureObservations`](@ref).

```@example odil
B0, L, eps_i = 20.0e-9, 1.0e6, 0.3
guide, offset, p0 = 5.0e-9, 0.2e6, 0.1e-9
island = FadeevIsland(B0, L, L, eps_i)

function island_truth(point)
    B = island(SVector(point[1] + π * L, 0.0, point[2] + offset))
    return SVector(B[1], B[3], guide)
end

denom(x, y) = cosh((y + offset) / L) - eps_i * cos(x / L)
island_flux(x, y) = -B0 * L * log(denom(x, y))
island_pressure(x, y) = p0 +
    B0^2 * (1 - eps_i^2) / (2 * Magnetostatics.μ₀ * denom(x, y)^2)
island_jz(x, y) = B0 * (1 - eps_i^2) / (Magnetostatics.μ₀ * L * denom(x, y)^2)

times = collect(range(-40.0, 40.0; length = 121))
v_sc = SVector(50.0e3, 0.0, 0.0)
ez_axis = SVector(0.0, 0.0, 1.0)
track_x = v_sc[1] .* times
sigma_B = 0.2e-9
sigma_p = 1.5e-12

B_1t = point_matrix(island_truth(SVector(x, 0.0, 0.0)) for x in track_x)
B_1t .+= sigma_B .* reshape(sin.(1:length(B_1t)), size(B_1t))
p_1t = [island_pressure(x, 0.0) for x in track_x]
p_1t .+= sigma_p .* cos.(1:length(p_1t))

y_half = 0.6L
ys_strip = collect(range(-y_half, y_half; length = 61))
heldout_2d = [
    SVector(x, y, 0.0) for x in range(-1.7L, 1.7L; length = 15),
        y in (-0.48L, -0.24L, 0.24L, 0.48L)
]
exp_B_2d = point_matrix(island_truth(p) for p in heldout_2d)
exp_J_2d = point_matrix(SVector(0.0, 0.0, island_jz(p[1], p[2])) for p in heldout_2d)

# 1. Baseline single-track Cauchy GSR continuation
fit_gsr = reconstruct_grad_shafranov(
    times, B_1t, p_1t;
    crossing_velocity = v_sc, invariant_axis = ez_axis,
    y = ys_strip, spatial_degree = 14, pressure_degree = 6, axial_degree = 0,
)

# 2. Single-track ODIL with Laplace covariance
prob_1t = ODILProblem(
    times, B_1t, p_1t;
    crossing_velocity = v_sc, invariant_axis = ez_axis,
    y = ys_strip, nx = 49, ny = 33, pressure_degree = 5, axial_degree = 0,
    uncertainties = fill(sigma_B, size(B_1t)),
    pressure_uncertainties = fill(sigma_p, length(p_1t)),
)
solver_gs = ODILSolver(;
    pde_weight = 10.0,
    smoothness = 1.0e-5,
    profile_regularization = 1.0e-8,
    store_covariance = true,
)
fit_1t = solve(solver_gs, prob_1t)

# 3. Two-spacecraft ODIL fusion along y = ±0.2L
xs_2t = range(-2.0L, 2.0L; length = 41)
pts_2t = reduce(vcat, [reshape([x, y], 1, 2) for x in xs_2t for y in (-0.2L, 0.2L)])
B_2t = point_matrix(island_truth(SVector(r[1], r[2], 0.0)) for r in eachrow(pts_2t))
B_2t .+= sigma_B .* reshape(sin.(1:length(B_2t)), size(B_2t))
p_2t = [island_pressure(r[1], r[2]) for r in eachrow(pts_2t)]
p_2t .+= sigma_p .* cos.(1:length(p_2t))

prob_2t = ODILProblem(
    FluxGrid2D((-2.0L, 2.0L, -y_half, y_half); grid_size = (49, 33), geometry = :planar),
    GradShafranovModel(; pressure_degree = 5, axial_degree = 0),
    (
        FieldObservations(pts_2t, B_2t; uncertainties = fill(sigma_B, size(B_2t))),
        PressureObservations(pts_2t, p_2t; uncertainties = fill(sigma_p, length(p_2t))),
    ),
)
fit_2t = solve(solver_gs, prob_2t)

err_B_gsr = rel_err(point_matrix(fit_gsr(p) for p in heldout_2d), exp_B_2d)
err_J_gsr = rel_err(
    point_matrix(current_density(fit_gsr, p) for p in heldout_2d), exp_J_2d
)
err_B_1t = rel_err(point_matrix(fit_1t(p) for p in heldout_2d), exp_B_2d)
err_J_1t = rel_err(
    point_matrix(current_density(fit_1t, p) for p in heldout_2d), exp_J_2d
)
err_B_2t = rel_err(point_matrix(fit_2t(p) for p in heldout_2d), exp_B_2d)
err_J_2t = rel_err(
    point_matrix(current_density(fit_2t, p) for p in heldout_2d), exp_J_2d
)

sigma_off_1t = [sqrt(tr(field_covariance(fit_1t, p))) for p in heldout_2d]
sigma_off_2t = [sqrt(tr(field_covariance(fit_2t, p))) for p in heldout_2d]
mean_sig_1t = sum(sigma_off_1t) / length(sigma_off_1t)
mean_sig_2t = sum(sigma_off_2t) / length(sigma_off_2t)

@assert fit_1t.diagnostics.converged && fit_2t.diagnostics.converged
@assert err_B_1t < 0.07
@assert err_B_2t < 0.02
@assert mean_sig_2t < mean_sig_1t

rows_gs = [
    "| GSR (1-track, deg 14) | $(round(100err_B_gsr; digits = 2))% | " *
    "$(round(100err_J_gsr; digits = 2))% | " *
    "$(round(fit_gsr.diagnostics.gs_residual_rms; sigdigits = 3)) | — |",
    "| ODIL (1-track) | $(round(100err_B_1t; digits = 2))% | " *
    "$(round(100err_J_1t; digits = 2))% | " *
    "$(round(fit_1t.diagnostics.pde_residual_rms; sigdigits = 3)) | " *
    "$(round(1.0e9 * mean_sig_1t; digits = 3)) |",
    "| ODIL (2-track) | $(round(100err_B_2t; digits = 2))% | " *
    "$(round(100err_J_2t; digits = 2))% | " *
    "$(round(fit_2t.diagnostics.pde_residual_rms; sigdigits = 3)) | " *
    "$(round(1.0e9 * mean_sig_2t; digits = 3)) |",
]
Markdown.parse(join(vcat([
    "| Method | Held-out B error | Held-out Jz error | PDE residual RMS | " *
    "Mean off-track σ_B [nT] |",
    "|:--|--:|--:|--:|--:|",
], rows_gs), "\n"))
```

Because `store_covariance = true` retains the sparse CHOLMOD factor of the
Gauss–Newton normal matrix, [`field_covariance`](@ref) maps measurement
uncertainties and PDE constraints directly into a ``3 \times 3`` conditional
field covariance at any point inside the strip:

```@example odil
xs_p = range(-1.9L, 1.9L; length = 65)
ys_p = range(-y_half, y_half; length = 33)
gauge_isl = island_flux(first(track_x), 0.0)
A_true_p = [1.0e3 * (island_flux(x, y) - gauge_isl) for x in xs_p, y in ys_p]
A_1t_p = [1.0e3 * flux_function(fit_1t, SVector(x, y, 0.0)) for x in xs_p, y in ys_p]
gauge_2t = flux_function(fit_2t, SVector(first(track_x), 0.0, 0.0))
A_2t_p = [1.0e3 * (flux_function(fit_2t, SVector(x, y, 0.0)) - gauge_2t)
    for x in xs_p, y in ys_p]
sig_1t_map = [
    1.0e9 * sqrt(tr(field_covariance(fit_1t, SVector(x, y, 0.0))))
        for x in xs_p, y in ys_p
]
sig_2t_map = [
    1.0e9 * sqrt(tr(field_covariance(fit_2t, SVector(x, y, 0.0))))
        for x in xs_p, y in ys_p
]
levels_isl = range(minimum(A_true_p), maximum(A_true_p); length = 14)
sig_max = max(maximum(sig_1t_map), maximum(sig_2t_map))

fig_gs = Figure(; size = (1150, 680), fontsize = 16)
for (col, A_fit, tracks, title) in (
        (1, A_1t_p, [0.0], "1-track ODIL flux (true solid, fit dashed)"),
        (2, A_2t_p, [-0.2L, 0.2L], "2-track ODIL flux (true solid, fit dashed)"),
    )
    ax = Axis(fig_gs[1, col]; xlabel = "x [km]", ylabel = "y [km]", title)
    contour!(ax, xs_p ./ 1000, ys_p ./ 1000, A_true_p;
        levels = levels_isl, color = :steelblue, linewidth = 2)
    contour!(ax, xs_p ./ 1000, ys_p ./ 1000, A_fit;
        levels = levels_isl, color = :darkorange, linestyle = :dash, linewidth = 2)
    hlines!(ax, tracks ./ 1000; color = :black, linestyle = :dot)
end
for (col, smap, tracks, title) in (
        (1, sig_1t_map, [0.0], "1-track Laplace σ_B [nT]"),
        (2, sig_2t_map, [-0.2L, 0.2L], "2-track Laplace σ_B [nT]"),
    )
    ax = Axis(fig_gs[2, col]; xlabel = "x [km]", ylabel = "y [km]", title)
    heatmap!(
        ax, xs_p ./ 1000, ys_p ./ 1000, smap;
        colorrange = (0.0, sig_max), colormap = :inferno,
    )
    hlines!(ax, tracks ./ 1000; color = :white, linestyle = :dot)
end
Colorbar(
    fig_gs[2, 3];
    colorrange = (0.0, sig_max), colormap = :inferno, label = "√tr(Σ_B) [nT]",
)
fig_gs
```

Single-track ODIL matches Cauchy GSR accuracy on the noisy strip while also
providing calibrated conditional uncertainties. The uncertainty grows away from
the spacecraft track as expected for an elliptic inverse problem; adding a
second crossing cuts the held-out field error by nearly a factor of five and
tightens the conditional field standard deviation across the interior.

## 2. Axisymmetric Tokamak Equilibrium

Switching `geometry` to `:axisymmetric` replaces the planar Laplacian with the
cylindrical Grad–Shafranov operator ``\Delta^*\psi``. Here we reconstruct a
[`SolovevEquilibrium`](@ref) by fusing sparse magnetic probes, six wall flux
loops ([`FluxObservations`](@ref)), and thermal pressure samples.

```@example odil
eq = SolovevEquilibrium(2.0, 1.5, 1.5, 1.2)
dom_tok = (0.8, 2.1, -0.7, 0.7)
pts_rz = reduce(
    vcat,
    [
        reshape([R, Z], 1, 2)
            for R in range(0.85, 2.05; length = 7),
                Z in range(-0.65, 0.65; length = 6)
    ],
)
sigma_B_tok = 5.0e-3
B_tok = point_matrix(eq(SVector(r[1], 0.0, r[2])) for r in eachrow(pts_rz))
B_tok .+= sigma_B_tok .* reshape(sin.(1:length(B_tok)), size(B_tok))

bdy_rz = reduce(
    vcat,
    [
        reshape([R, Z], 1, 2)
            for R in (dom_tok[1], dom_tok[2]) for Z in (-0.5, 0.0, 0.5)
    ],
)
psi_bdy = [poloidal_flux(eq, SVector(r[1], 0.0, r[2])) for r in eachrow(bdy_rz)]
p_prime = -(2 * eq.psi0 * (1 + inv(eq.kappa^2))) / (Magnetostatics.μ₀ * eq.R0^4)
p_tok = [
    1.0e5 + p_prime * poloidal_flux(eq, SVector(r[1], 0.0, r[2]))
        for r in eachrow(pts_rz)
]
sigma_p_tok = 1.0e3
p_tok .+= sigma_p_tok .* cos.(1:length(p_tok))

prob_tok = ODILProblem(
    FluxGrid2D(dom_tok; grid_size = (33, 33), geometry = :axisymmetric),
    GradShafranovModel(; pressure_degree = 1, axial_degree = 1),
    (
        FieldObservations(pts_rz, B_tok; uncertainties = fill(sigma_B_tok, size(B_tok))),
        FluxObservations(bdy_rz, psi_bdy; uncertainties = fill(1.0e-3, length(psi_bdy))),
        PressureObservations(
            pts_rz, p_tok; uncertainties = fill(sigma_p_tok, length(p_tok))
        ),
    ),
)
fit_tok = solve(
    ODILSolver(;
        pde_weight = 20.0,
        smoothness = 1.0e-5,
        profile_regularization = 1.0e-8,
        store_covariance = true,
    ),
    prob_tok,
)

heldout_tok = [
    SVector(R, 0.0, Z) for R in range(0.95, 1.95; length = 6),
        Z in range(-0.5, 0.5; length = 5)
]
rel_B_tok = rel_err(
    point_matrix(fit_tok(p) for p in heldout_tok),
    point_matrix(eq(p) for p in heldout_tok),
)
rel_J_tok = rel_err(
    point_matrix(current_density(fit_tok, p) for p in heldout_tok),
    point_matrix(current_density(eq, p) for p in heldout_tok),
)
axis_fit = locate_poloidal_critical_point(fit_tok, (1.45, 0.05); bounds = dom_tok)

@assert fit_tok.diagnostics.converged
@assert rel_B_tok < 0.02
@assert rel_J_tok < 0.04
@assert axis_fit.status === :converged && axis_fit.kind === :O_point
@assert hypot(axis_fit.R - eq.R0, axis_fit.Z) < 0.02

println("Held-out B error: ", round(100rel_B_tok; digits = 3), "%")
println("Held-out J error: ", round(100rel_J_tok; digits = 3), "%")
println("Recovered magnetic axis: R = ", round(axis_fit.R; digits = 4),
    " m, Z = ", round(axis_fit.Z; digits = 4), " m (true: R0 = $(eq.R0), Z = 0)")
```

```@example odil
Rs = range(dom_tok[1], dom_tok[2]; length = 65)
Zs = range(dom_tok[3], dom_tok[4]; length = 65)
psi_ex = [poloidal_flux(eq, SVector(R, 0.0, Z)) for R in Rs, Z in Zs]
psi_od = [poloidal_flux(fit_tok, SVector(R, 0.0, Z)) for R in Rs, Z in Zs]
psi_shift = psi_od[33, 33] - psi_ex[33, 33]
levels_tok = range(minimum(psi_ex), maximum(psi_ex); length = 12)

mid_pts = [SVector(R, 0.0, 0.0) for R in Rs]
Bz_ex = [eq(p)[3] for p in mid_pts]
Bz_od = [fit_tok(p)[3] for p in mid_pts]
Bz_sig = [sqrt(max(field_covariance(fit_tok, p)[3, 3], 0.0)) for p in mid_pts]
Jphi_ex = [1.0e-6 * current_density(eq, p)[2] for p in mid_pts]
Jphi_od = [1.0e-6 * current_density(fit_tok, p)[2] for p in mid_pts]

fig_tok = Figure(; size = (1150, 520), fontsize = 16)
ax_psi = Axis(
    fig_tok[1:2, 1]; xlabel = "R [m]", ylabel = "Z [m]",
    aspect = DataAspect(), title = "Poloidal flux ψ(R, Z)",
)
contour!(ax_psi, Rs, Zs, psi_ex; levels = levels_tok, color = :steelblue, linewidth = 2)
contour!(ax_psi, Rs, Zs, psi_od .- psi_shift;
    levels = levels_tok, color = :darkorange, linestyle = :dash, linewidth = 2)
scatter!(ax_psi, pts_rz[:, 1], pts_rz[:, 2]; color = (:gray, 0.6), markersize = 6,
    label = "Magnetic probes")
scatter!(ax_psi, bdy_rz[:, 1], bdy_rz[:, 2]; color = :black, marker = :rect,
    markersize = 8, label = "Flux loops")
scatter!(ax_psi, [eq.R0], [0.0]; color = :steelblue, marker = :star5, markersize = 16,
    label = "True axis")
scatter!(ax_psi, [axis_fit.R], [axis_fit.Z]; color = :darkorange, marker = :xcross,
    markersize = 14, label = "ODIL axis")
axislegend(ax_psi; position = :rb, nbanks = 2, labelsize = 13)

ax_bz = Axis(
    fig_tok[1, 2]; ylabel = "B_Z [T]", title = "Midplane profiles (Z = 0)",
)
band!(ax_bz, Rs, Bz_od .- 2 .* Bz_sig, Bz_od .+ 2 .* Bz_sig;
    color = (:darkorange, 0.25), label = "ODIL ±2σ")
lines!(ax_bz, Rs, Bz_ex; color = :steelblue, linewidth = 2.5, label = "Truth")
lines!(ax_bz, Rs, Bz_od; color = :darkorange, linestyle = :dash, linewidth = 2,
    label = "ODIL")
axislegend(ax_bz; position = :rb, labelsize = 13)

ax_j = Axis(fig_tok[2, 2]; xlabel = "R [m]", ylabel = "J_ϕ [MA/m²]")
lines!(ax_j, Rs, Jphi_ex; color = :steelblue, linewidth = 2.5, label = "Truth")
lines!(ax_j, Rs, Jphi_od; color = :darkorange, linestyle = :dash, linewidth = 2,
    label = "ODIL")
axislegend(ax_j; position = :lt, labelsize = 13)
fig_tok
```

## 3. 3D Force-Free vs. Kinematic Reconstruction

For 3D current-carrying fields, [`VectorPotentialGrid3D`](@ref) guarantees
``\nabla \cdot \mathbf{B} = 0`` by construction. Here we compare two choices
of physics model on noisy probes of a rotated [`TaylorState`](@ref)
(``\nabla \times \mathbf{B} = \alpha \mathbf{B}`` with ``\alpha = 1.2\,\mathrm{m}^{-1}``):

- **Kinematic (`physics = nothing`)**: fits only observations and smoothness
  regularization.
- **Linear force-free (`ForceFreeModel(; alpha = :free)`)**: enforces the
  force-free equation and **jointly infers** ``\alpha`` from the data.

```@example odil
function rotation_matrix(axis::SVector{3, Float64}, angle::Float64)
    k = normalize(axis)
    c, s = cos(angle), sin(angle)
    K = @SMatrix [
        0.0 -k[3] k[2];
        k[3] 0.0 -k[1];
        -k[2] k[1] 0.0
    ]
    return I + s * K + (1 - c) * (K * K)
end

dom_3d = (-0.5, 0.5, -0.5, 0.5, -0.5, 0.5)
alpha_true = 1.2
R_rot = rotation_matrix(SA[1.0, 2.0, -1.0], 0.65)
ts_field = rotate_field(TaylorState(1.0, alpha_true), R_rot)

probe_pts_3d = reduce(
    vcat,
    [
        reshape([x, y, z], 1, 3)
            for z in range(-0.5, 0.5; length = 4),
                y in range(-0.5, 0.5; length = 4),
                x in range(-0.5, 0.5; length = 4)
    ],
)
sigma_3d = 5.0e-3
B_ts = point_matrix(ts_field(SVector{3}(r)) for r in eachrow(probe_pts_3d))
B_ts .+= sigma_3d .* reshape(sin.(1:length(B_ts)), size(B_ts))
obs_3d = FieldObservations(probe_pts_3d, B_ts; uncertainties = fill(sigma_3d, size(B_ts)))

state_3d = VectorPotentialGrid3D(dom_3d; grid_size = (9, 9, 9))
solver_3d = ODILSolver(; levels = 2, pde_weight = 5.0, smoothness = 1.0e-3)
fit_kin = solve(solver_3d, ODILProblem(state_3d, obs_3d))
fit_ff = solve(solver_3d, ODILProblem(state_3d, ForceFreeModel(; alpha = :free), obs_3d))

heldout_3d = [
    SVector(x, y, z)
        for x in (-0.31, 0.09, 0.29),
            y in (-0.27, 0.13, 0.33),
            z in (-0.35, 0.03, 0.28)
]
exp_B_3d = point_matrix(ts_field(p) for p in heldout_3d)
exp_J_3d = point_matrix(current_density(ts_field, p) for p in heldout_3d)

function lorentz_misalignment(field, pts)
    vals = [
        norm(cross(current_density(field, p), field(p))) /
            max(norm(current_density(field, p)) * norm(field(p)), 1.0e-12)
            for p in pts
    ]
    return sum(vals) / length(vals)
end

rel_B_kin = rel_err(point_matrix(fit_kin(p) for p in heldout_3d), exp_B_3d)
rel_J_kin = rel_err(
    point_matrix(current_density(fit_kin, p) for p in heldout_3d), exp_J_3d
)
rel_B_ff = rel_err(point_matrix(fit_ff(p) for p in heldout_3d), exp_B_3d)
rel_J_ff = rel_err(
    point_matrix(current_density(fit_ff, p) for p in heldout_3d), exp_J_3d
)
mis_kin = lorentz_misalignment(fit_kin, heldout_3d)
mis_ff = lorentz_misalignment(fit_ff, heldout_3d)

@assert fit_kin.diagnostics.converged && fit_ff.diagnostics.converged
@assert isapprox(fit_ff.diagnostics.alpha, alpha_true; rtol = 0.05)
@assert rel_B_ff < 0.03
@assert rel_J_ff < rel_J_kin
@assert mis_ff < mis_kin

Markdown.parse(
    "| Physics model | Inferred α [m⁻¹] | Held-out B error | Held-out J error | " *
    "Mean ‖J×B‖/(‖J‖‖B‖) |\n" *
    "|:--|--:|--:|--:|--:|\n" *
    "| Kinematic (`nothing`) | — | $(round(100rel_B_kin; digits = 2))% | " *
    "$(round(100rel_J_kin; digits = 2))% | $(round(mis_kin; digits = 3)) |\n" *
    "| `ForceFreeModel(; alpha = :free)` | " *
    "$(round(fit_ff.diagnostics.alpha; digits = 3)) | " *
    "$(round(100rel_B_ff; digits = 2))% | " *
    "$(round(100rel_J_ff; digits = 2))% | $(round(mis_ff; digits = 3)) |"
)
```

```@example odil
function trace_in_box(field, seed, box; ds = 0.015)
    isoutside(p, s) = any(p[k] < box[2k - 1] || p[k] > box[2k] for k in 1:3)
    res = trace((p, s) -> field(p), collect(seed); ds, max_length = 4.0, isoutside)
    return vcat(reverse(res.backward.points), res.forward.points[2:end])
end

seeds_3d = [
    SVector(-0.25, -0.2, 0.0),
    SVector(0.0, -0.2, 0.0),
    SVector(0.25, -0.2, 0.0),
    SVector(-0.2, 0.25, 0.0),
    SVector(0.2, 0.25, 0.0),
]
xs_3d = range(-0.5, 0.5; length = 33)
ys_3d = range(-0.5, 0.5; length = 33)
jerr_kin = [
    norm(current_density(fit_kin, SVector(x, y, 0.0)) -
        current_density(ts_field, SVector(x, y, 0.0)))
        for x in xs_3d, y in ys_3d
]
jerr_ff = [
    norm(current_density(fit_ff, SVector(x, y, 0.0)) -
        current_density(ts_field, SVector(x, y, 0.0)))
        for x in xs_3d, y in ys_3d
]
jerr_max = max(maximum(jerr_kin), maximum(jerr_ff))

fig_3d = Figure(; size = (1280, 440), fontsize = 15)
ax_lines = Axis3(
    fig_3d[1, 1]; title = "3D field lines (true solid, LFFF dashed)",
    xlabel = "x [m]", ylabel = "y [m]", zlabel = "z [m]",
    aspect = :data, azimuth = 1.15π, elevation = 0.22π,
)
for seed in seeds_3d
    lines!(ax_lines, Point3f.(trace_in_box(ts_field, seed, dom_3d));
        color = :steelblue, linewidth = 3)
    lines!(ax_lines, Point3f.(trace_in_box(fit_ff, seed, dom_3d));
        color = :darkorange, linestyle = :dash, linewidth = 2)
end
scatter!(ax_lines, Point3f.(eachrow(probe_pts_3d)); color = (:gray, 0.45), markersize = 5)
limits!(ax_lines, -0.5, 0.5, -0.5, 0.5, -0.5, 0.5)

ax_jk = Axis(fig_3d[1, 2]; title = "Kinematic |ΔJ| at z = 0",
    xlabel = "x [m]", ylabel = "y [m]", aspect = DataAspect())
heatmap!(ax_jk, xs_3d, ys_3d, jerr_kin; colorrange = (0.0, jerr_max), colormap = :magma)

ax_jf = Axis(fig_3d[1, 3]; title = "Force-free |ΔJ| at z = 0",
    xlabel = "x [m]", ylabel = "y [m]", aspect = DataAspect())
hm_j = heatmap!(ax_jf, xs_3d, ys_3d, jerr_ff;
    colorrange = (0.0, jerr_max), colormap = :magma)
Colorbar(fig_3d[1, 4], hm_j; label = "|J_fit - J_true| [A/m²]")
fig_3d
```

The force-free constraint substantially reduces the inferred current-density
error and Lorentz misalignment while recovering ``\alpha`` directly from the
noisy field probes.

## 4. Custom Physics with Automatic Differentiation

When a problem needs a PDE that is not built in, [`CustomPDEModel`](@ref) lets
you write a pointwise residual function `residual(s, p)`. Loading
`ForwardDiff` activates the optional `MagnetostaticsForwardDiffExt` extension,
which differentiates only the local stencil jet at each node to assemble exact
sparse Jacobians—no graph coloring or hand-coded derivatives needed.

Here we infer the two source coefficients ``(p_1, p_2)`` of an axisymmetric
Solov'ev-type PDE ``\Delta^*\psi - p_1 R^2 - p_2 = 0`` (true values
``p_1 = 2.6, p_2 = 1.0``) from 25 magnetic probes and one flux gauge point,
starting from the initial guess `params = [1.0, 0.5]`.

```@example odil
c1_true, c2_true = 2.0, 1.0
p1_true, p2_true = c1_true + 0.6, c2_true
psi_c(R, Z) = (c1_true / 8) * R^4 + (c2_true / 2) * Z^2 + 0.3 * R^2 * Z^2
BR_c(R, Z) = -(c2_true * Z + 0.6 * R^2 * Z) / R
BZ_c(R, Z) = (0.5 * c1_true * R^3 + 0.6 * R * Z^2) / R

pos_c = reduce(
    vcat,
    [
        reshape([R, Z], 1, 2)
            for R in range(0.7, 1.3; length = 5),
                Z in range(-0.4, 0.4; length = 5)
    ],
)
B_c = hcat(
    [BR_c(r[1], r[2]) for r in eachrow(pos_c)],
    fill(0.5, size(pos_c, 1)),
    [BZ_c(r[1], r[2]) for r in eachrow(pos_c)],
)
obs_c = (
    FieldObservations(pos_c, B_c; uncertainties = fill(0.01, size(B_c))),
    FluxObservations([1.0 0.0], [psi_c(1.0, 0.0)]; uncertainties = [1.0e-3]),
)
state_c = FluxGrid2D((0.6, 1.4, -0.5, 0.5); grid_size = (21, 21))
pde_c(s, p) = s.laplacian - p[1] * s.x^2 - p[2]
model_c = CustomPDEModel(pde_c; params = [1.0, 0.5], scale = 2.0)

fit_custom = solve(
    ODILSolver(;
        levels = 2, pde_weight = 20.0, smoothness = 1.0e-6,
        maxiters = 40, store_covariance = true,
    ),
    ODILProblem(state_c, model_c, obs_c),
)

@assert fit_custom.diagnostics.converged
@assert isapprox(fit_custom.diagnostics.params[1], p1_true; rtol = 0.05)
@assert isapprox(fit_custom.diagnostics.params[2], p2_true; rtol = 0.05)

println("Recovered params: ", round.(fit_custom.diagnostics.params; digits = 4),
    " (true: [", p1_true, ", ", p2_true, "])")
println(
    "PDE residual RMS: ",
    round(fit_custom.diagnostics.pde_residual_rms; sigdigits = 3),
)
```

```@example odil
Rs_c = range(0.6, 1.4; length = 49)
Zs_c = range(-0.5, 0.5; length = 49)
psi_c_true = [psi_c(R, Z) for R in Rs_c, Z in Zs_c]
psi_c_fit = [poloidal_flux(fit_custom, SVector(R, 0.0, Z)) for R in Rs_c, Z in Zs_c]
sig_c = [
    sqrt(tr(field_covariance(fit_custom, SVector(R, 0.0, Z))))
        for R in Rs_c, Z in Zs_c
]
levels_c = range(minimum(psi_c_true), maximum(psi_c_true); length = 12)

fig_c = Figure(; size = (960, 420), fontsize = 16)
ax_c1 = Axis(
    fig_c[1, 1]; xlabel = "R [m]", ylabel = "Z [m]",
    aspect = DataAspect(), title = "Custom PDE flux (true solid, fit dashed)",
)
contour!(ax_c1, Rs_c, Zs_c, psi_c_true;
    levels = levels_c, color = :steelblue, linewidth = 2)
contour!(ax_c1, Rs_c, Zs_c, psi_c_fit;
    levels = levels_c, color = :darkorange, linestyle = :dash, linewidth = 2)
scatter!(ax_c1, pos_c[:, 1], pos_c[:, 2]; color = :black, markersize = 7, label = "Probes")
axislegend(ax_c1; position = :rb)

ax_c2 = Axis(
    fig_c[1, 2]; xlabel = "R [m]", ylabel = "Z [m]",
    aspect = DataAspect(), title = "Laplace σ_B [T] (marginal over params)",
)
hm_c = heatmap!(ax_c2, Rs_c, Zs_c, sig_c; colormap = :inferno)
scatter!(ax_c2, pos_c[:, 1], pos_c[:, 2]; color = :white, markersize = 6)
Colorbar(fig_c[1, 3], hm_c; label = "√tr(Σ_B) [T]")
fig_c
```

Both the reconstructed flux surfaces and the inferred PDE parameters match the
ground truth closely, and [`field_covariance`](@ref) automatically marginalizes
over the jointly fitted parameters ``(p_1, p_2)``.
