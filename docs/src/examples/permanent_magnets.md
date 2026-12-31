# [Permanent Magnets](@id permanent_magnets_example)

`Magnetostatics.jl` provides exact analytical field models for three uniformly
magnetized permanent magnet geometries:

- **[`SphereMagnet`](@ref)**: Produces a uniform interior field
  ``\mathbf{B} = \frac{2}{3}\mu_0 \mathbf{M}`` for ``r \le R`` and an exact exterior
  dipole field with magnetic moment ``\mathbf{m} = \frac{4}{3}\pi R^3 \mathbf{M}``.
- **[`CylinderMagnet`](@ref)**: Models a uniformly axially magnetized circular cylinder
  via the exact bound surface current equivalence ``K_b = M`` (reusing [`Solenoid`](@ref)
  evaluated with Bulirsch's generalized complete elliptic integral ``\operatorname{cel}``).
- **[`CuboidMagnet`](@ref)**: Models a uniformly magnetized rectangular prism with side
  lengths ``(l_x, l_y, l_z)``, local magnetization ``\mathbf{M}``, `center`, and proper
  orientation matrix `rotation`. It uses an exact, cancellation-free 8-corner magnetic
  surface charge summation:
  ```math
  \mathbf{B}(\mathbf{r}) = \begin{cases}
  \mu_0 \bigl(\mathbf{H}(\mathbf{r}) + \mathbf{M}\bigr), & \text{inside the cuboid} \\
  \mu_0 \mathbf{H}(\mathbf{r}), & \text{outside the cuboid}
  \end{cases}
  ```
  At the center of any axis-aligned cuboid, the field components satisfy
  ``B_k(0) = \mu_0 (1 - N_k) M_k``, where the demagnetization factors obey the trace
  identity ``N_x + N_y + N_z = 1`` (and ``N_x = N_y = N_z = 1/3`` for a cube).

## Interactive Demo

```@raw html
<ClientOnly>
  <WasmMakieDemo name="permanent_magnets" />
</ClientOnly>
```

## Comparing Sphere, Cylinder, and Cuboid Magnets

To compare the three shapes on equal footing, construct a sphere, cylinder, and cuboid
with the same volume ``V = 0.24\,\text{m}^3`` and axial magnetization
``M_z = 10^6\,\text{A/m}`` (NdFeB-like remanence ``B_r = \mu_0 M_z \approx 1.26\,\text{T}``),
so all three share the exact same magnetic dipole moment ``m = V M_z``.

```@example permanent_magnets
using Magnetostatics, StaticArrays, LinearAlgebra
using CairoMakie, UniformStreamlines, FieldTracer

Mz = 1.0e6
dims = SA[0.4, 0.6, 1.0]
V = prod(dims)
M = SA[0.0, 0.0, Mz]

R_sph = cbrt(3 * V / (4 * π))
R_cyl = 0.3
L_cyl = V / (π * R_cyl^2)

sph = SphereMagnet(M, R_sph)
cyl = CylinderMagnet(R_cyl, L_cyl, Mz)
box = CuboidMagnet(dims, M)
dip = Dipole(V * M)

pt_far = SA[15.0, -10.0, 20.0]
B_far_dip = dip(pt_far)
for (name, mag) in (("Sphere", sph), ("Cylinder", cyl), ("Cuboid", box))
    b0 = mag(SA[0.0, 0.0, 0.0])[3]
    nz_demag = 1.0 - b0 / (Magnetostatics.μ₀ * Mz)
    rel_err = norm(mag(pt_far) - B_far_dip) / norm(B_far_dip)
    println(
        "$name: Bz(0) = $(round(b0; digits = 4)) T, " *
        "Nz = $(round(nz_demag; digits = 4)), " *
        "far-field rel err = $(round(rel_err; sigdigits = 3))",
    )
end

cube = CuboidMagnet(SA[0.8, 0.8, 0.8], M)
println(
    "Cube center Bz = $(round(cube(SA[0.0, 0.0, 0.0])[3]; digits = 6)) T " *
    "(2/3 * μ₀ * Mz = $(round((2 / 3) * Magnetostatics.μ₀ * Mz; digits = 6)) T)",
)
```

Visualizing ``\log_{10}|\mathbf{B}|`` and in-plane streamlines in the ``x``–``z`` plane
for all three equal-moment magnets:

```@example permanent_magnets
xs = range(-1.8, 1.8; length = 61)
zs = range(-1.8, 1.8; length = 61)

mags = (
    ("SphereMagnet", sph),
    ("CylinderMagnet", cyl),
    ("CuboidMagnet", box),
)
bmags = [
    [log10(norm(mag(SA[x, 0.0, z])) + 1.0e-6) for x in xs, z in zs]
    for (_, mag) in mags
]
crange = (
    minimum(minimum, bmags),
    maximum(maximum, bmags),
)

fig = Figure(; size = (1140, 420), fontsize = 15)
for (idx, (title, mag)) in enumerate(mags)
    ax = Axis(
        fig[1, idx];
        title,
        xlabel = "x [m]",
        ylabel = idx == 1 ? "z [m]" : "",
        aspect = DataAspect(),
    )
    heatmap!(ax, xs, zs, bmags[idx]; colormap = :plasma, colorrange = crange)
    field_xz(x, z) = mag(SA[x, 0.0, z])[SA[1, 3]]
    str = evenstream(xs, zs, field_xz; min_density = 1.6)
    streamlines!(ax, str; color = :white, linewidth = 1.2, with_arrows = true)
    if idx == 1
        th = range(0, 2π; length = 121)
        lines!(ax, R_sph .* cos.(th), R_sph .* sin.(th); color = :cyan, linewidth = 2.0)
    elseif idx == 2
        lines!(
            ax,
            [-R_cyl, R_cyl, R_cyl, -R_cyl, -R_cyl],
            [-0.5 * L_cyl, -0.5 * L_cyl, 0.5 * L_cyl, 0.5 * L_cyl, -0.5 * L_cyl];
            color = :cyan,
            linewidth = 2.0,
        )
    else
        hx, hz = 0.5 * dims[1], 0.5 * dims[3]
        lines!(
            ax,
            [-hx, hx, hx, -hx, -hx],
            [-hz, -hz, hz, hz, -hz];
            color = :cyan,
            linewidth = 2.0,
        )
    end
end
Colorbar(fig[1, 4]; limits = crange, colormap = :plasma, label = "log₁₀(|B| [T])")
fig
```

## Axial Profiles and Cuboid Edge-Extension Smoothness

Along the symmetry axis ``(0, 0, z)``, the normal component ``B_z`` is continuous across
the north and south pole faces of every geometry, while the peak value differs according
to each shape's aspect ratio and demagnetization factor. For `CuboidMagnet`, evaluating
directly along an edge extension ``(\pm l_x/2, \pm l_y/2, z)`` with ``|z| > l_z/2`` is
also smooth and artifact-free.

!!! note
    When an evaluation point lies exactly on the extension of a cuboid edge, the
    transverse squared distance ``\rho_\perp^2 = dy^2 + dz^2`` (or its cyclic
    permutations) vanishes while ``R + d`` stays finite and cancels differently between
    the corners of the edge. Clamping only ``\rho_\perp^2`` inside
    `log(max(rp2, fmin)) - log(R + d)` preserves the finite contribution so the field
    remains smooth across all 12 edge-extension lines (fixed in PR #115).

```@example permanent_magnets
z_line = range(-2.0, 2.0; length = 401)
hx, hy, hz = 0.5 * dims

bz_sph = [sph(SA[0.0, 0.0, z])[3] for z in z_line]
bz_cyl = [cyl(SA[0.0, 0.0, z])[3] for z in z_line]
bz_box = [box(SA[0.0, 0.0, z])[3] for z in z_line]
bz_edge = [box(SA[hx, hy, z])[3] for z in z_line]

pt_edge = SA[hx, hy, 1.2]
b_on = box(pt_edge)
b_off = box(pt_edge + SA[1.0e-9, 1.0e-9, 1.0e-9])
edge_diff = norm(b_on - b_off) / norm(b_on)
println("Edge-extension continuity at $pt_edge: rel diff = $(edge_diff)")

fig_prof = Figure(; size = (780, 420), fontsize = 15)
axp = Axis(
    fig_prof[1, 1];
    title = "Longitudinal Field Along Axis and Cuboid Edge Extension",
    xlabel = "z [m]",
    ylabel = "Bz [T]",
)
lines!(axp, z_line, bz_sph; label = "Sphere (0, 0, z)", linewidth = 2.0)
lines!(axp, z_line, bz_cyl; label = "Cylinder (0, 0, z)", linewidth = 2.0)
lines!(axp, z_line, bz_box; label = "Cuboid (0, 0, z)", linewidth = 2.0)
lines!(
    axp, z_line, bz_edge;
    label = "Cuboid edge (lx/2, ly/2, z)", linestyle = :dash, linewidth = 2.0,
)
vlines!(axp, [-hz, hz]; color = (:gray, 0.5), linestyle = :dot)
hlines!(axp, [0.0]; color = (:gray, 0.5))
axislegend(axp; position = :rt)
fig_prof
```

## Rotated Cuboids, Superposition, and 3D Field Lines

Pass a proper ``3 \times 3`` orthogonal matrix `rotation` (with ``\det R = +1``) to
orient a `CuboidMagnet` arbitrarily in 3D, and combine multiple magnets with `+` to
model multi-magnet assemblies such as an opposing-pole gradient pair.

```@example permanent_magnets
θ = deg2rad(30.0)
R_tilt = @SMatrix [
    cos(θ) 0.0 sin(θ)
    0.0 1.0 0.0
    -sin(θ) 0.0 cos(θ)
]
box_rot = CuboidMagnet(dims, M; rotation = R_tilt)

# Compose two opposing cuboids separated along z
pair = CuboidMagnet(SA[0.4, 0.4, 0.4], SA[0.0, 0.0, Mz]; center = SA[0.0, 0.0, -0.7]) +
    CuboidMagnet(SA[0.4, 0.4, 0.4], SA[0.0, 0.0, -Mz]; center = SA[0.0, 0.0, 0.7])
println("Opposing-pair field at origin: $(pair(SA[0.0, 0.0, 0.0])) T")

lim = 1.6
cuboid_field(p, s) = box_rot(p)
outside_box(p, s) = abs(p[1]) > lim || abs(p[2]) > lim || abs(p[3]) > lim

fig3d = Figure(; size = (820, 620), fontsize = 15)
ax3 = Axis3(
    fig3d[1, 1];
    title = "Rotated CuboidMagnet (30° Tilt) — 3D Field Lines",
    xlabel = "x [m]",
    ylabel = "y [m]",
    zlabel = "z [m]",
    aspect = :data,
    limits = (-lim, lim, -lim, lim, -lim, lim),
    azimuth = 235 * π / 180,
    elevation = 22 * π / 180,
)

corners = [
    R_tilt * SA[sx * hx, sy * hy, sz * hz]
    for sz in (-1.0, 1.0), sy in (-1.0, 1.0), sx in (-1.0, 1.0)
]
for (a, b, col) in (
        ((1, 1, 1), (1, 1, 2), :navy), ((1, 1, 2), (1, 2, 2), :navy),
        ((1, 2, 2), (1, 2, 1), :navy), ((1, 2, 1), (1, 1, 1), :navy),
        ((2, 1, 1), (2, 1, 2), :crimson), ((2, 1, 2), (2, 2, 2), :crimson),
        ((2, 2, 2), (2, 2, 1), :crimson), ((2, 2, 1), (2, 1, 1), :crimson),
        ((1, 1, 1), (2, 1, 1), :darkslategray), ((1, 1, 2), (2, 1, 2), :darkslategray),
        ((1, 2, 2), (2, 2, 2), :darkslategray), ((1, 2, 1), (2, 2, 1), :darkslategray),
    )
    pa = corners[a...]
    pb = corners[b...]
    lines!(ax3, [pa[1], pb[1]], [pa[2], pb[2]], [pa[3], pb[3]]; color = col, linewidth = 2.5)
end

for φ in range(0, 2π; length = 9)[1:(end - 1)]
    seed = R_tilt * SA[0.75 * hx * cos(φ), 0.75 * hy * sin(φ), 0.0]
    for dir in ("forward", "backward")
        res = trace(
            cuboid_field, collect(seed);
            ds = 0.03, max_length = 6.0, direction = dir, isoutside = outside_box,
        )
        lines!(
            ax3, [Point3f(p) for p in res.points];
            color = (:steelblue, 0.85), linewidth = 1.6,
        )
    end
end
fig3d
```
