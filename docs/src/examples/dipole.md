# [Magnetic Dipole](@id dipole_example)

The magnetic field of a dipole moment $\mathbf{M}$ at position $\mathbf{r}$ relative to the origin is given by:
```math
\mathbf{B}(\mathbf{r}) = \frac{\mu_0}{4\pi r^3} \left( 3(\mathbf{M} \cdot \hat{\mathbf{n}})\hat{\mathbf{n}} - \mathbf{M} \right)
```
where ``\hat{\mathbf{n}} = \mathbf{r}/r`` is the unit vector and ``r = |\mathbf{r}|``.

Calculate the field of a magnetic dipole moment ``\mathbf{M} = (0,0,1)`` at various points.

```@example dipole
using Magnetostatics, StaticArrays, LinearAlgebra
using CairoMakie, UniformStreamlines

M = SVector(0.0, 0.0, 1.0)
dipole = Dipole(M)

r = SVector(1.0, 0.0, 0.0) # Point on x-axis
B = dipole(r)
println("B at $r: $B [T]")
```

## Interactive Demo

```@raw html
<ClientOnly>
  <WasmMakieDemo name="dipole" />
</ClientOnly>
```

Visualizing the field in the xz-plane:

```@example dipole
xs = range(-2, 2, length=51)
zs = range(-2, 2, length=51)

field_xz_dipole(x, z) = dipole(SVector(x, zero(eltype(x)), z))[SA[1, 3]]

fig = Figure(size = (700, 600), fontsize=20)
ax = Axis(fig[1, 1];
    xlabel="x", ylabel="z", aspect=DataAspect(), title="Magnetic Dipole Field")

Bmag = [norm(dipole(SVector(x, 0.0, z))) for x in xs, z in zs]
hm = heatmap!(ax, xs, zs, log10.(Bmag .+ 1e-9), colormap=:plasma)
Colorbar(fig[1, 2], hm, label="log10(|B|)")

str = evenstream(xs, zs, field_xz_dipole; min_density=2)
streamlines!(ax, str; color = :white, linewidth = 1.5, with_arrows = true)

fig
```
