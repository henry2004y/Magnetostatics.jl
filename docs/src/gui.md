# [Desktop GUI (`MagnetostaticsGUI`)](@id gui_guide)

`MagnetostaticsGUI` is a standalone pure-Julia interactive desktop application for
designing and inspecting 3D magnetic field topologies, located under
`apps/MagnetostaticsGUI/`. It is built on
[Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/) and `MagnetostaticsCore.jl`
with zero runtime `eval` and zero GPL or SciML dependencies, keeping it fast to start and
`juliac --trim=safe` compatible. An optional stock-Julia `Strata.Shm` worker adds the
heavy forward and inverse solvers from `Magnetostatics.jl`.

![FLARE Reconnection preset with conducting vacuum chamber and R-Z poloidal flux slice in MagnetostaticsGUI](assets/gui_flare.png)

![Anti-Helmholtz 3D null preset with custom B(x, y, z) expression editor and 2D slice heatmap in MagnetostaticsGUI](assets/gui_custom_field.png)

## Prebuilt Standalone Apps (No Julia Required)

Once `MagnetostaticsGUI` completes registration in the Julia General registry and its
first release is tagged, prebuilt native bundles will be attached to
`MagnetostaticsGUI-v*` entries on
[GitHub Releases](https://github.com/henry2004y/Magnetostatics.jl/releases):

- **macOS (`arm64`)**: open `magnetostatics-gui-macos-aarch64.dmg`, drag
  `MagnetostaticsGUI.app` to **Applications**, and launch it. Because the release builds
  are unsigned/unnotarized, macOS Gatekeeper will prompt on first launch — bypass it via
  **System Settings → Privacy & Security → Open Anyway**, or run
  `xattr -cr /Applications/MagnetostaticsGUI.app` in Terminal (CLI flags work via
  `/Applications/MagnetostaticsGUI.app/Contents/MacOS/magnetostatics-gui`). To install
  without browser quarantine prompts, download and copy via Terminal (replace `<TAG>`
  with the desired `MagnetostaticsGUI-v*` release tag):

  ```bash
  curl -fLO https://github.com/henry2004y/Magnetostatics.jl/releases/download/<TAG>/magnetostatics-gui-macos-aarch64.dmg
  hdiutil attach magnetostatics-gui-macos-aarch64.dmg
  cp -R /Volumes/MagnetostaticsGUI/MagnetostaticsGUI.app /Applications/
  hdiutil detach /Volumes/MagnetostaticsGUI
  ```

- **Windows (`x86_64`)**: extract the entire `magnetostatics-gui-windows-x86_64.zip`
  archive and run `bin\magnetostatics-gui.exe` (if SmartScreen prompts, choose
  **More info → Run anyway**).
- **Linux (`x86_64`)**: install system SDL2 (`sudo apt install libsdl2-2.0-0`; fonts are
  pre-baked with no runtime FreeType dependency), extract
  `magnetostatics-gui-linux-x86_64.tar.gz`, and run `./MagnetostaticsGUI` (or
  `bin/magnetostatics-gui`).

## Installing & Launching (Julia 1.12+)

`MagnetostaticsGUI` is currently awaiting registration in the Julia General registry.
Install directly from GitHub now, or from the General registry once registration
completes:

```julia
using Pkg
# Available immediately from GitHub:
Pkg.Apps.add(; url = "https://github.com/henry2004y/Magnetostatics.jl", subdir = "apps/MagnetostaticsGUI")
# Once registered in the Julia General registry:
Pkg.Apps.add("MagnetostaticsGUI")
```

With `~/.julia/bin` on your `PATH`, launch from any terminal:

```bash
magnetostatics-gui
```

Or run directly from a `Magnetostatics.jl` repository checkout:

```bash
julia --project=apps/MagnetostaticsGUI -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/MagnetostaticsGUI apps/MagnetostaticsGUI/run.jl
```

To enable the optional stock-Julia solver worker for inverse reconstructions and
grid/boundary solvers, instantiate `apps/MagnetostaticsGUI/worker` and pass
`--with-worker`:

```bash
julia --project=apps/MagnetostaticsGUI/worker -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/MagnetostaticsGUI apps/MagnetostaticsGUI/run.jl --with-worker
```

### Command-Line Options

| Flag | Description |
| :--- | :--- |
| `--preset=1..8` | Initial preset (`1`: Helmholtz, `2`: Anti-Helmholtz (3D Null), `3`: Magnetic Mirror, `4`: Magnetic Bottle, `5`: FLARE Reconnection, `6`: Solov'ev Equilibrium, `7`: Fadeev Island, `8`: Tilted Dipole + Guide) |
| `--cpu` | Use the software CPU rasterizer instead of OpenGL 3.3 |
| `--light` | Start in the light UI theme |
| `--theme=dark\|light\|starship\|high-contrast` | Start with the specified UI theme preset |
| `--density=compact\|standard\|comfortable` | Start with the specified UI layout density |
| `--headless --frames=N` | Run `N` headless frames (defaults to `5` when `--headless` is set) and exit |
| `--screenshot=PATH` | Render a single headless PNG screenshot and exit |
| `--export-vti=PATH` | Export the 3D magnetic field grid to VTK XML ImageData (`.vti`) in SI units |
| `--export-vtk=PATH` | Export the 3D magnetic field grid to legacy VTK (`.vtk`) in SI units |
| `--export-vtp=PATH` | Export traced 3D field lines to VTK PolyData (`.vtp`) |
| `--export-jl=PATH` | Export a reproducible `Magnetostatics.jl` script (`.jl`) |
| `--project-in=PATH` | Load a saved scene from a JSON project file |
| `--project-out=PATH` | Save the active scene to a JSON project file |
| `--with-worker` | Spawn the optional stock-Julia `Strata.Shm` solver worker |
| `--shm=NAME` | Attach to an existing `Strata.Shm` solver worker by name |
| `--mcp` | Start with the local MCP Agent Bridge enabled on `127.0.0.1:47322` |
| `--mcp-port=N` | Start with the local MCP Agent Bridge on port `N` (`0` for an ephemeral port) |
| `--mcp-no-auth` | Disable Bearer token verification on localhost `/mcp` |
| `--mcp-stdio` | Run the auto-discovering MCP stdio bridge (attaches live to an open GUI window or runs headlessly) |

## Building a Standalone Bundle Locally

`apps/MagnetostaticsGUI/` depends only on `Strata.jl`, `MagnetostaticsCore.jl`,
`StaticArrays.jl`, and `LinearAlgebra`, and defines a package-level `@main` entrypoint
in `apps/MagnetostaticsGUI/src/MagnetostaticsGUI.jl`, so it compiles with
`JuliaC.jl --trim=safe` into a standalone native bundle:

```bash
julia --startup-file=no --project=apps/MagnetostaticsGUI/scripts -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=apps/MagnetostaticsGUI/scripts \
  apps/MagnetostaticsGUI/scripts/build_bundle.jl --archive
```

The bundle and archive are written to `apps/MagnetostaticsGUI/build/dist/` (`.zip` on
Windows, `.dmg` containing `MagnetostaticsGUI.app` on macOS, and `.tar.gz` with
top-level `./MagnetostaticsGUI` on Linux). The build script compiles in an isolated
`lib_source = "system"` stage, bundles the Julia runtime libraries, a pre-baked SDF font
atlas (`Strata.bake_atlas`, no runtime FreeType dependency), and `SDL2` on Windows/macOS
(Linux uses system `libsdl2-2.0-0`), and runs isolated headless and screenshot smoke
tests automatically.

## Key Capabilities

- **Topology Presets, Sources & Vacuum Chamber**: Explore 8 built-in presets
  (**Helmholtz**, **Anti-Helmholtz (3D Null)**, **Magnetic Mirror**, **Magnetic Bottle**,
  **FLARE Reconnection**, **Solov'ev Equilibrium**, **Fadeev Island**, **Tilted Dipole +
  Guide**) and compose scenes from 11 source kinds (`Current Loop`, `Helmholtz Pair`,
  `Anti-Helmholtz Pair`, `Solenoid`, `Magnetic Dipole`, `Uniform Field`,
  `Torus Knot Wire`, `Harris Sheet`, `Fadeev Island`, `Solov'ev Equilibrium`,
  `FLARE Coils`). Toggle the live `ConductingCylinder` vacuum chamber with controls for
  `Wall R`, `Wall Z`, `Inner R`, `Pulse Time t [ms]`, and `Screen External EF`, alongside
  live $\tau_1$ and $\max|K|$ readouts.
- **Custom Analytical `B(x, y, z)` Editor**: Edit and evaluate analytical magnetic
  fields in SI units using a sandboxed zero-`eval` bytecode VM with 4 starter templates
  (**Harris Sheet**, **3D Quadrupole Null**, **Helical Flux Rope**, **Tilted Dipole**).
- **3D Viewport, 2D Slice & Diagnostics**: Orbit and zoom interactive 3D field lines
  alongside a 2D slice heatmap across `X-Y`, `X-Z`, `Y-Z`, and `R-Z` planes displaying
  `|B|`, `log₁₀|B|`, `Bx/BR`, `By/Bφ`, `Bz/BZ`, `|∇B|`, or `ψ (Flux)`. Includes live `ψ`
  contours, pure-Julia Jacobi 3×3 SVD 3D magnetic null and poloidal X/O-point search, a
  1D cut plot, and ROI uniformity, mirror-ratio, and loss-cone metrics.
- **Optional Stock-Julia Solver Worker (`--with-worker`)**: Runs 7 heavy or GPL-bound
  solvers in an isolated `apps/MagnetostaticsGUI/worker` process over zero-copy
  triple-buffered `Strata.Shm`: `Axisymmetric Recon`, `3D Div-Free Recon`,
  `Spacecraft GSR`, `FFTSolver 3D`, `PoissonSolver DST`, `Conducting Sphere`, and
  `Conducting Cylinder`.
- **Exports, Project Persistence & `TestParticleGUI` Handoff**: Export SI-unit `.vti`,
  `.vtk`, and `.vtp` files for ParaView or `TestParticleGUI`, 1D cut `.csv` tables,
  `.json` project files, and reproducible `Magnetostatics.jl` `.jl` scripts. Clicking
  **Send to TestParticleGUI** exports a `.vti` grid and dispatches it over MCP directly
  if `TestParticleGUI` is running with its local Agent Bridge enabled (falling back to
  file export otherwise).

See
[apps/MagnetostaticsGUI/README.md](https://github.com/henry2004y/Magnetostatics.jl/blob/main/apps/MagnetostaticsGUI/README.md)
for the expression VM reference, standalone bundle details, and complete MCP setup guide.

## Connecting AI Agents (MCP)

`MagnetostaticsGUI` includes a built-in **Model Context Protocol (MCP)** server listening
on `http://127.0.0.1:47322/mcp` (distinct from `TestParticleGUI`'s default port `47321`
so both apps can run side-by-side).

1. Click **`Agent: Off`** in the top header bar to toggle the local MCP server on (or
   launch with `--mcp` / `--mcp-port=N`).
2. Connect using either:
   - **Streamable HTTP (Live Window)**: Point your MCP client at
     `http://127.0.0.1:47322/mcp` with the `Authorization: Bearer <TOKEN>` header read
     from `~/.magnetostatics-gui/agent_token` (`%USERPROFILE%\.magnetostatics-gui\agent_token`
     on Windows).
   - **Zero-Config Stdio Auto-Bridge (`--mcp-stdio`)**: Configure your MCP client with
     command `magnetostatics-gui` (or `bin\magnetostatics-gui.exe` in Windows bundles)
     and argument `--mcp-stdio`. Each request attaches automatically to a running GUI
     window if the bridge is active, or falls back to an in-process headless session.
3. Click **`Undo`** in the header bar (or call the `undo_agent_edit` tool) to revert
   agent-initiated changes across a 10-step undo stack.

See
[apps/MagnetostaticsGUI/README.md](https://github.com/henry2004y/Magnetostatics.jl/blob/main/apps/MagnetostaticsGUI/README.md#ai-agent-integration-mcp)
for full client configuration snippets, example prompts, troubleshooting, and the 12-tool
reference.
