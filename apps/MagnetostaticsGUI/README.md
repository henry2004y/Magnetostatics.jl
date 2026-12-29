# MagnetostaticsGUI (Strata.jl App)

Standalone pure-Julia interactive desktop GUI for designing 3D magnetic field topologies,
built on [Strata.jl](https://dustinthomas.github.io/Strata.jl/stable/) and
`MagnetostaticsCore.jl`. The core frontend uses zero runtime `eval` and zero GPL/SciML
dependencies so it stays fast to load and `juliac --trim=safe` compatible.

See the [Desktop GUI documentation](https://henry2004y.github.io/Magnetostatics.jl/dev/gui)
for screenshots and an overview.

## Features

- **8 Built-in Topology Presets**: Helmholtz, Anti-Helmholtz (3D Null), Magnetic Mirror,
  Magnetic Bottle, FLARE Reconnection, Solov'ev Equilibrium, Fadeev Island, and Tilted
  Dipole + Guide.
- **11 Magnetic Source Kinds**: Current Loop, Helmholtz Pair, Anti-Helmholtz Pair,
  Solenoid, Magnetic Dipole, Uniform Field, Torus Knot Wire, Harris Sheet, Fadeev Island,
  Solov'ev Equilibrium, and FLARE Coils.
- **Live Conducting Vacuum Chamber (`ConductingCylinder`)**: Toggle the axisymmetric
  conducting vessel on/off, adjust `Wall R`, `Wall Z`, `Inner R`, `Pulse Time t [ms]`,
  and `Screen External EF`, and inspect live `τ₁` and `max|K|` readouts.
- **Sandboxed Custom `B(x, y, z)` VM**: Edit and evaluate analytical magnetic fields
  safely without runtime `eval`, with 4 starter templates (**Harris Sheet**,
  **3D Quadrupole Null**, **Helical Flux Rope**, **Tilted Dipole**).
  - Variables & constants: `x, y, z, t, r, rho`, `pi, e, Re, R_e, c`.
  - Operators & functions: `+ - * / ^`, `sin, cos, tan, asin, acos, atan, atan2, sinh, cosh, tanh, exp, log, log10, sqrt, abs, sign, step, hypot, min, max, clamp`.
- **Interactive 3D Viewport, 2D Slice & Diagnostics**: Orbit/zoom 3D field lines, switch
  between 4 UI themes (`Dark`, `Light`, `Starship`, `High Contrast`) and 3 layout
  densities (`Compact`, `Standard`, `Comfortable`), inspect 2D slices across `X-Y`, `X-Z`,
  `Y-Z`, and `R-Z` planes (`|B|`, `log₁₀|B|`, `Bx/BR`, `By/Bφ`, `Bz/BZ`, `|∇B|`,
  `ψ (Flux)`), overlay live `ψ` contours and chamber walls, run pure-Julia Jacobi 3×3
  SVD 3D magnetic null and poloidal X/O-point search, and view 1D cut plots plus ROI
  uniformity / mirror-ratio / loss-cone metrics.
- **Optional Stock-Julia `Strata.Shm` Worker (`--with-worker`)**: Heavy/GPL-bound solvers
  run in an isolated `apps/MagnetostaticsGUI/worker` process connected over zero-copy
  triple-buffered shared memory:
  - `Axisymmetric Recon` (`reconstruct_axisymmetric_field` + `field_covariance`)
  - `3D Div-Free Recon` (`reconstruct_field_3d` (`:div_free`) + `field_covariance`)
  - `Spacecraft GSR` (`reconstruct_grad_shafranov`)
  - `FFTSolver 3D` (open-boundary convolution)
  - `PoissonSolver DST` (`DSTFactorization` / `FFTW.RODFT00`)
  - `Conducting Sphere` (BEM `compute_surface_current`)
  - `Conducting Cylinder` (axisymmetric chamber eddy-current / screening solve)
- **Exports & Project Persistence**: ParaView/`TestParticleGUI`-ready `.vti`, `.vtk`,
  `.vtp`, 1D cut `.csv`, JSON project save/load, and reproducible `Magnetostatics.jl`
  `.jl` scripts (grid resolutions `25³`, `41³`, and `65³`).
- **One-Click "Send to TestParticleGUI" Handoff**: Exports an SI-unit `.vti` grid and,
  if `TestParticleGUI` is running with its local MCP bridge
  (`~/.testparticle-gui/agent.json`), dispatches `set_field(source="file", path=...)`
  directly.
- **Built-in Localhost MCP Agent Bridge**: Default port `47322`
  (`http://127.0.0.1:47322/mcp`), distinct from `TestParticleGUI` (`47321`) so both apps
  can run side-by-side. Supports Bearer auth, localhost `Host`/`Origin` checks, a 10-step
  undo stack, and an auto-discovering `--mcp-stdio` bridge.

## Running & Installing

### For Julia users (`Pkg.Apps`, Julia 1.12+)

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

Or develop from a local repository checkout:

```julia
using Pkg
Pkg.Apps.develop(; path = "apps/MagnetostaticsGUI")
```

With `~/.julia/bin` on your `PATH`, launch from any terminal:

```bash
magnetostatics-gui
```

Or run directly from a repository checkout:

```bash
julia --project=apps/MagnetostaticsGUI -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/MagnetostaticsGUI apps/MagnetostaticsGUI/run.jl
```

To enable the optional stock-Julia solver worker:

```bash
julia --project=apps/MagnetostaticsGUI/worker -e 'using Pkg; Pkg.instantiate()'
julia --project=apps/MagnetostaticsGUI apps/MagnetostaticsGUI/run.jl --with-worker
```

### For non-Julia users (Standalone Bundles)

Once `MagnetostaticsGUI` completes General registration and its first release is tagged,
prebuilt native bundles (compiled with `JuliaC.jl --trim=safe`, no Julia installation
required) will be attached to `MagnetostaticsGUI-v*` entries on
[GitHub Releases](https://github.com/henry2004y/Magnetostatics.jl/releases):

- **Windows (`x86_64`)**: extract `magnetostatics-gui-windows-x86_64.zip` and run
  `bin\magnetostatics-gui.exe` (if SmartScreen prompts on first launch, choose
  **More info → Run anyway**).
- **macOS (`arm64`)**: open `magnetostatics-gui-macos-aarch64.dmg`, drag
  `MagnetostaticsGUI.app` to **Applications**, and launch it. Because the release is
  currently unsigned/unnotarized, click **Open Anyway** in
  **System Settings → Privacy & Security** or run
  `xattr -cr /Applications/MagnetostaticsGUI.app` (CLI path:
  `/Applications/MagnetostaticsGUI.app/Contents/MacOS/magnetostatics-gui`). To install
  without browser quarantine prompts, download and copy via Terminal (replace `<TAG>`
  with the desired `MagnetostaticsGUI-v*` release tag):

  ```bash
  curl -fLO https://github.com/henry2004y/Magnetostatics.jl/releases/download/<TAG>/magnetostatics-gui-macos-aarch64.dmg
  hdiutil attach magnetostatics-gui-macos-aarch64.dmg
  cp -R /Volumes/MagnetostaticsGUI/MagnetostaticsGUI.app /Applications/
  hdiutil detach /Volumes/MagnetostaticsGUI
  ```

- **Linux (`x86_64`)**: install system SDL2 (`sudo apt install libsdl2-2.0-0`; fonts are
  pre-baked via `Strata.bake_atlas` with no runtime FreeType dependency), extract
  `magnetostatics-gui-linux-x86_64.tar.gz`, and run `./MagnetostaticsGUI` (or
  `bin/magnetostatics-gui`).

### Building a Standalone Bundle Locally

```bash
julia --startup-file=no --project=apps/MagnetostaticsGUI/scripts -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=apps/MagnetostaticsGUI/scripts \
  apps/MagnetostaticsGUI/scripts/build_bundle.jl --archive
```

Bundles and archives are written to `apps/MagnetostaticsGUI/build/dist/`.

### Optional CLI Flags

- `--preset=1..8`: Initial magnetic topology preset (`1`: Helmholtz, `2`: Anti-Helmholtz
  (3D Null), `3`: Magnetic Mirror, `4`: Magnetic Bottle, `5`: FLARE Reconnection,
  `6`: Solov'ev Equilibrium, `7`: Fadeev Island, `8`: Tilted Dipole + Guide)
- `--cpu`: Use software CPU rasterizer instead of OpenGL 3.3
- `--light` / `--theme=dark|light|starship|high-contrast`: Theme preset
- `--density=compact|standard|comfortable`: UI layout density
- `--headless --frames=N`: Headless smoke run (defaults to `5` frames when `--headless`
  is set)
- `--screenshot=out.png`: Render a headless PNG screenshot and exit
- `--export-vti=out.vti`, `--export-vtk=out.vtk`, `--export-vtp=out.vtp`,
  `--export-jl=out.jl`
- `--project-in=in.json`, `--project-out=out.json`
- `--with-worker` / `--shm=<name>`: Spawn or attach to the optional `Strata.Shm` solver
  worker
- `--mcp`: Start with the local MCP Agent Bridge enabled on `127.0.0.1:47322`
- `--mcp-port=N`: Start with the local MCP Agent Bridge on port `N` (`0` for an ephemeral
  port)
- `--mcp-no-auth`: Disable Bearer token verification on localhost `/mcp`
- `--mcp-stdio`: Run the auto-discovering MCP stdio bridge (attaches live to an open GUI
  window or runs headlessly if none is open)

## AI Agent Integration (MCP)

`MagnetostaticsGUI` includes a built-in **Model Context Protocol (MCP)** server so you
can connect **Gemini Antigravity**, **Gemini CLI**, or any MCP-compatible AI agent to
co-work inside the live desktop app—building coil geometries, editing custom `B(x, y, z)`
expressions, searching for magnetic nulls, dispatching inverse solver reconstructions,
capturing screenshots, exporting files, and handing off `.vti` grids to
`TestParticleGUI`.

### Quick Start

1. Launch `MagnetostaticsGUI`.
2. Click **`Agent: Off`** in the top header bar to start the local MCP server on
   `http://127.0.0.1:47322/mcp` (or launch with `--mcp` / `--mcp-port=N`).
3. Retrieve your persisted Bearer token from `~/.magnetostatics-gui/agent_token`
   (`%USERPROFILE%\.magnetostatics-gui\agent_token` on Windows) for Option A, or use
   Option B (`--mcp-stdio`) with no token configuration.

---

### Option A: Live Window Connection (Streamable HTTP)

Best when you keep the `MagnetostaticsGUI` window open side-by-side with your agent. All
updates appear immediately in the 3D viewport and slice view, and you can revert edits at
any time by clicking **`Undo`** in the header bar or calling `undo_agent_edit`.

- **Default endpoint:** `http://127.0.0.1:47322/mcp` (distinct from `TestParticleGUI`'s
  default port `47321`; use `--mcp-port=N` to override)
- **Authentication:** `Authorization: Bearer <TOKEN>` persisted in
  `~/.magnetostatics-gui/agent_token` (`%USERPROFILE%\.magnetostatics-gui\agent_token` on
  Windows)

#### Gemini Antigravity

Add the following entry to your Antigravity MCP configuration (`mcp_config.json`, via
the MCP Servers panel → *Manage MCP Servers* → *View raw config*), then reload MCP
servers:

```json
{
  "mcpServers": {
    "magnetostatics-gui": {
      "serverUrl": "http://127.0.0.1:47322/mcp",
      "headers": {
        "Authorization": "Bearer <YOUR_TOKEN>"
      }
    }
  }
}
```

#### Gemini CLI

Run:

```bash
gemini mcp add --transport http magnetostatics-gui http://127.0.0.1:47322/mcp -H "Authorization: Bearer <YOUR_TOKEN>"
```

Or add the entry manually to `~/.gemini/settings.json` (`%USERPROFILE%\.gemini\settings.json`
on Windows):

```json
{
  "mcpServers": {
    "magnetostatics-gui": {
      "httpUrl": "http://127.0.0.1:47322/mcp",
      "headers": {
        "Authorization": "Bearer <YOUR_TOKEN>"
      }
    }
  }
}
```

#### Other MCP Clients (Claude Code, Cursor, Claude Desktop, VS Code Copilot)

Point any Streamable HTTP MCP client at `http://127.0.0.1:47322/mcp` with the
`Authorization: Bearer <YOUR_TOKEN>` header (for example,
`claude mcp add --transport http magnetostatics-gui http://127.0.0.1:47322/mcp --header "Authorization: Bearer <YOUR_TOKEN>"`),
or use Option B (`--mcp-stdio`) below for zero-token setup.

---

### Option B: Zero-Config Stdio Auto-Bridge (`--mcp-stdio`)

If you prefer **no manual port or token management**, configure your MCP client to
launch `magnetostatics-gui` with `--mcp-stdio`. On each request, the stdio bridge:

1. Checks `~/.magnetostatics-gui/agent.json` (`%USERPROFILE%\.magnetostatics-gui\agent.json`
   on Windows) for a running `MagnetostaticsGUI` window with Agent Bridge enabled.
2. **If a GUI window is running:** forwards every command directly into your live window
   so you see updates in real time.
3. **If no GUI window is open:** transparently falls back to an in-process headless
   `MagnetostaticsGUI` session so field evaluation, screenshots, and exports still work
   without a window.

Add one of the following snippets to Antigravity's `mcp_config.json` or Gemini CLI's
`~/.gemini/settings.json`:

- **Installed via `Pkg.Apps`** (`~/.julia/bin/magnetostatics-gui` on `PATH`):

  ```json
  {
    "mcpServers": {
      "magnetostatics-gui": {
        "command": "magnetostatics-gui",
        "args": ["--mcp-stdio"]
      }
    }
  }
  ```

- **Standalone Bundle** (no Julia installation required; use your extracted path):

  ```json
  {
    "mcpServers": {
      "magnetostatics-gui": {
        "command": "C:\\path\\to\\magnetostatics-gui-windows-x86_64\\bin\\magnetostatics-gui.exe",
        "args": ["--mcp-stdio"]
      }
    }
  }
  ```

  *(On macOS, use `"/Applications/MagnetostaticsGUI.app/Contents/MacOS/magnetostatics-gui"`;
  on Linux, use `"/path/to/magnetostatics-gui-linux-x86_64/bin/magnetostatics-gui"`.)*

- **From a `Magnetostatics.jl` Repository Checkout**:

  ```json
  {
    "mcpServers": {
      "magnetostatics-gui": {
        "command": "julia",
        "args": [
          "--startup-file=no",
          "--project=/path/to/Magnetostatics/apps/MagnetostaticsGUI",
          "/path/to/Magnetostatics/apps/MagnetostaticsGUI/run.jl",
          "--mcp-stdio"
        ]
      }
    }
  }
  ```

---

### Example Prompts to Try

- *"Switch `MagnetostaticsGUI` to the Magnetic Bottle preset, evaluate `B` at `[0, 0, 0]` and `[0, 0, 1]`, report the mirror ratio and loss-cone angle, and save a screenshot."*
- *"Load the FLARE Reconnection preset, switch the 2D slice to `R-Z` `ψ (Flux)`, run `analyze_topology` to locate the X-point, and export both a `.jl` script and a `.vti` grid."*
- *"Design a custom helical flux rope using `set_analytical_field`, inspect its field lines, and call `send_to_testparticle` to hand the SI-unit `.vti` grid off to `TestParticleGUI`."*

---

### Available MCP Tools

| Tool | Category | Purpose & Key Arguments |
| :--- | :--- | :--- |
| `get_state` | Inspect | Return current preset, sources, custom expression status, slice settings, metrics, nulls, worker status, and undo depth. |
| `set_preset` | Setup | Switch to one of the 8 built-in magnetic topology presets (`preset`). |
| `manage_sources` | Setup | `add`, `update`, `toggle`, or `delete` sources (`action`, `id`, `kind`, `enabled`, `radius`, `sep_or_len`, `current`, `center`, `normal`). |
| `set_analytical_field` | Setup | Compile and optionally enable a custom `B(x, y, z)` script in the zero-`eval` bytecode VM (`code`, `enabled`). |
| `evaluate_field` | Analyze | Evaluate `B` `[T]`, `|B|` `[T]`, and flux `psi` at `[x, y, z]` `point` or `points` in SI units. |
| `analyze_topology` | Analyze | Re-run null search, ROI uniformity/mirror metrics, and 1D cut summary. |
| `run_reconstruction` | Solver | Dispatch a heavy or inverse solver task to the `Strata.Shm` worker (`task`, `grid_n`, `reg_log10`, `noise_pct`, `length_scale`, `view_mode`). |
| `set_view` | View | Configure `slice_plane`, `slice_qty`, `slice_frac`, `n_seeds`, `show_slice`, `show_metrics`, `show_contours`, `show_roi`, `sidebar_tab`, and `theme`. |
| `capture_screenshot` | Output | Render the current GUI state headlessly to a PNG file (`path`, optional `width`, `height`). |
| `export_outputs` | Output | Export field/lines/cut/script/project (`format`: `vti`, `vtk`, `vtp`, `csv`, `jl`, `json`; `path`; optional `resolution`). |
| `send_to_testparticle` | Handoff | Export an SI-unit `.vti` grid and hand it off to a live `TestParticleGUI` MCP server if running (`path`, `resolution`). |
| `undo_agent_edit` | History | Undo the most recent agent-initiated scene/view modification (10-step stack). |

---

### Security, Persistence & Troubleshooting

- **Localhost-only:** The HTTP server binds strictly to `127.0.0.1` (never `0.0.0.0`) and
  validates `Host` and `Origin` headers to prevent cross-origin and DNS-rebinding
  access.
- **Persisted files** (in `~/.magnetostatics-gui/` on macOS/Linux,
  `%USERPROFILE%\.magnetostatics-gui\` on Windows):
  - `agent_token` — stores the Bearer token (`chmod 600` on macOS/Linux).
  - `agent.json` — active discovery file created while the bridge is listening and
    removed on stop/exit.
- **Port already in use:** If port `47322` is occupied, `MagnetostaticsGUI` automatically
  falls back to an available ephemeral localhost port—check the status message or use
  `--mcp-stdio` (which reads `agent.json` automatically).
- **Local testing without auth:** Pass `--mcp-no-auth` on launch.
- **Undoing agent changes:** Click **`Undo`** in the top header bar or call
  `undo_agent_edit` (stores up to 10 snapshots).
