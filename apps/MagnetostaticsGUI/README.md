# MagnetostaticsGUI (Strata.jl App)

Standalone pure-Julia interactive desktop GUI for designing 3D magnetic field topologies, built on [Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/) and `MagnetostaticsCore.jl`. The core frontend uses zero runtime `eval` and zero GPL/SciML dependencies so it stays fast to load and `juliac --trim=safe` compatible.

## Features

- **8 Built-in Topology Presets**: Helmholtz, Anti-Helmholtz (3D Null), Magnetic Mirror, Magnetic Bottle, FLARE Reconnection, Solov'ev Equilibrium, Fadeev Island, and Tilted Dipole + Guide.
- **11 Magnetic Source Kinds**: Current Loop, Helmholtz/Anti-Helmholtz Pair, Solenoid, Magnetic Dipole, Uniform Field, Torus Knot Wire, Harris Sheet, Fadeev Island, Solov'ev Equilibrium, and FLARE Coils.
- **Sandboxed Custom `B(x, y, z)` VM**: Edit and evaluate analytical magnetic fields safely without runtime `eval`.
- **Interactive 3D Viewport & 2D Slice**: Orbit/zoom 3D field lines, live `ψ` flux contours, pure-Julia Jacobi 3×3 SVD 3D magnetic null and poloidal X/O-point search, 1D cut plots, and ROI uniformity / mirror-ratio / loss-cone metrics.
- **Optional Stock-Julia `Strata.Shm` Worker (`--with-worker`)**: Heavy/GPL-bound solvers run in an isolated `apps/MagnetostaticsGUI/worker` process connected over zero-copy triple-buffered shared memory:
  - `reconstruct_axisymmetric_field` + `field_covariance`
  - `reconstruct_field_3d` (`:div_free`) + `field_covariance`
  - `reconstruct_grad_shafranov` (spacecraft GSR)
  - `FFTSolver` 3D open-boundary convolution
  - `PoissonSolver` (`DSTFactorization` / `FFTW.RODFT00`)
  - `ConductingSphere` BEM (`compute_surface_current`)
- **Exports & Project Persistence**: ParaView/TestParticleGUI-ready `.vti`, `.vtk`, `.vtp`, 1D cut `.csv`, JSON project save/load, and reproducible `Magnetostatics.jl` `.jl` scripts.
- **One-click "Send to TestParticleGUI" Handoff**: Exports an SI-unit `.vti` grid and, if `TestParticleGUI` is running with its local MCP bridge (`~/.testparticle-gui/agent.json`), dispatches `set_field(source="file", path=...)` directly.
- **Built-in Localhost MCP Agent Bridge**: Default port `47322` (`http://127.0.0.1:47322/mcp`), distinct from `TestParticleGUI` (`47321`) so both apps can run side-by-side. Supports Bearer auth, localhost `Host`/`Origin` checks, a 10-step undo stack, and an auto-discovering `--mcp-stdio` bridge.

## Running & Installing

### From a repository checkout

```bash
julia --project=apps/MagnetostaticsGUI -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/MagnetostaticsGUI apps/MagnetostaticsGUI/run.jl
```

To enable the optional stock-Julia solver worker:

```bash
julia --project=apps/MagnetostaticsGUI/worker -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/MagnetostaticsGUI apps/MagnetostaticsGUI/run.jl --with-worker
```

### Via `Pkg.Apps` (Julia 1.12+)

```julia
using Pkg
Pkg.Apps.add("MagnetostaticsGUI")
```

Or from a repository checkout:

```julia
using Pkg
Pkg.Apps.develop(; path = "apps/MagnetostaticsGUI")
```

With `~/.julia/bin` on your `PATH`, run `magnetostatics-gui`.

### Building a Standalone Bundle Locally

```bash
julia --startup-file=no --project=apps/MagnetostaticsGUI/scripts -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=apps/MagnetostaticsGUI/scripts \
  apps/MagnetostaticsGUI/scripts/build_bundle.jl --archive
```

Bundles and archives are written to `apps/MagnetostaticsGUI/build/dist/`.

## CLI Flags

- `--preset=1..8`: Initial magnetic topology preset
- `--cpu`: Use software CPU rasterizer instead of OpenGL 3.3
- `--light` / `--theme=dark|light|starship|high-contrast`: Theme preset
- `--density=compact|standard|comfortable`: UI density
- `--headless --frames=N`: Headless smoke run
- `--screenshot=out.png`: Render a headless PNG screenshot and exit
- `--export-vti=out.vti`, `--export-vtk=out.vtk`, `--export-vtp=out.vtp`, `--export-jl=out.jl`
- `--project-in=in.json`, `--project-out=out.json`
- `--with-worker` / `--shm=<name>`: Spawn or attach to the optional `Strata.Shm` solver worker
- `--mcp`, `--mcp-port=N`, `--mcp-no-auth`, `--mcp-stdio`: Control the localhost MCP Agent Bridge

## MCP Tools

`get_state`, `set_preset`, `manage_sources`, `set_analytical_field`, `evaluate_field`, `analyze_topology`, `run_reconstruction`, `set_view`, `capture_screenshot`, `export_outputs`, `send_to_testparticle`, and `undo_agent_edit`.
