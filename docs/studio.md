# 2026+ Pure-Fortran TUI Studio, Auto-Hiding HUD & 4-PDE Quad Wall

Every visual mode in `swirltran` renders in 100% pure standard Fortran 2018 with zero C libraries, zero external fonts, and atomic DEC 2026 synchronized terminal frames.

## Hold the vortex rings

Run `swirltran 3d` in a live color POSIX terminal, or select Act XIV from `swirltran play`. On native Windows, [play or rebuild the loop](night-watch.md#rebuild-the-loop) or run the Linux build under WSL2. Use a build from main for these keys.

| Control | What changes in Act XIV with the menu closed |
|---|---|
| Space, then `.` | Freeze time. Each tap of `.` advances one displayed frame, two lattice steps. |
| `f` | Toggle between a fixed camera and auto-orbit. Either transition clears the lift. Physics can still run. |
| `i` / `k` | Hold the camera and raise or lower the eye by 0.10 in screen-up units. Six taps from center reach either limit. |
| `z` | Return to zero lift at the current yaw and pitch. The orbit setting stays as it was. |
| Drag | Clear lift and orbit manually. A press alone leaves the view still. |
| `m` | Switch between colored emission and the positive-Q volume. |
| `s` | Save a PNG from the current viewpoint. Numbered snapshots skip existing names from 0001 through 9999. |
| `a` / `r` | Change scene cycling / restart the scene. Scene changes and restarts discard the lift. |

Try moving the eye while paused, then pressing `z` and stepping with the eye fixed. Watch the opening in the upper ring. The [projection test](math/ring-view.md) explains why the near and far rims move in opposite directions. The camera is virtual and keyboard controlled. No sensors are involved.

This applies to the live Studio only. Specialized flags such as `--les` and `--qcrit` launch the standalone solver. The explorer, Quad, finite headless runs and other Studio acts keep their own controls.

## Studio and Quad

![swirltran simultaneous 4-PDE Quad-Physics Command Wall](media/swirltran-quad-showcase.png)

![swirltran pure-Fortran 2026+ Studio Command Palette and status bar](media/swirltran-studio-tui.png)

| OLED true `[0,0,0]` black (`--display oled`) | CRT halation + scanlines (`--display crt`) | Tektronix storage scope (`--display vector`) |
|---|---|---|
| ![swirltran Jupiter OLED](media/swirltran-jupiter.png) | ![swirltran Jupiter CRT](media/swirltran-jupiter-crt.png) | ![swirltran Jupiter Vector](media/swirltran-jupiter-vector.png) |

## Auto-Hiding Cinema HUD & Floating Command Palette

- **Pure borderless viewing by default:** across Studio (`swirltran play`), all 18 curated studio acts (including true 3D D3Q19 volumetric fluid `swirltran 3d`, 2D compressible Euler Mach-3 bow shock `swirltran euler`, 2D compressible MHD Orszag-Tang turbulence `swirltran mhd`, 2-layer baroclinic Earth, and the 3D Sedov-Taylor blast), the 4-PDE Quad Command Wall (`swirltran quad`), and the 3D Earth Viewer (`swirltran earth`), the bottom status bar appears for **4 seconds** on launch, scene change, or any key/mouse input, then vanishes cleanly into borderless full-screen fluid art.
- **Instant `h` toggle:** cycles `Auto-Hide (4s) -> Pinned -> Equation Placard -> Zen Hidden` live (`--hud` pins permanently; `--no-hud` starts hidden).
- **Floating Command Palette (`Tab` or `/`):** centered rounded-corner modal rendered directly over the live fluid canvas with three tabs (**Scenes**, **Look & Optics**, **Controls**), arrow/`j`/`k`/`Enter`/`Esc` keyboard navigation, and SGR 1006 mouse click selection.

## Simultaneous 4-PDE Quad-Physics Command Wall (`swirltran quad`)

`swirltran quad` evolves four distinct verified PDEs simultaneously in one live 2x2 terminal window (or exports a `1120x688` pure-Fortran SDF showcase PNG via `--screenshot`). Press `m` live (or pass `--quad-mode flagship|3d|classic`) to switch walls. `baroclinic` and `volumetric` are aliases of `3d`.

- **Flagship 24-bit RGB Wall (default, `--quad-mode flagship`):**
  1. **3D Blue Marble Earth Weather** (global atmosphere + clouds + wind drifters)
  2. **3D D3Q19 Colliding Vortex Rings** (volumetric Beer-Lambert raymarcher)
  3. **Mach-3 Compressible Euler Bow Shock** (Toro HLLC + Optical Schlieren)
  4. **2.5D Compressible Flux-CT MHD** (Orszag-Tang magnetoplasma turbulence, `div(B) = 0`)
- **3D / Baroclinic Wall (`--quad-mode 3d`):**
  1. **2-Layer Baroclinic Earth** (Phillips cyclogenesis and warm/cold fronts)
  2. **3D D3Q19 Q-Criterion Turbulence** (Smagorinsky LES Taylor-Green breakdown)
  3. **3D Euler Sedov-Taylor Blast** (MUSCL-HLLC volumetric Schlieren)
  4. **2.5D Compressible Flux-CT MHD** (Orszag-Tang magnetoplasma turbulence)
- **Classic 4-Palette Wall (`--quad-mode classic`):**
  1. **Jupiter Zonal Jets & Great Red Spot** (`amber` OKLab, beta-plane vorticity + RK2 drifters)
  2. **Gulf Stream Double-Gyre** (`thermal` OKLab, Stommel western boundary current + RK2 drifters)
  3. **Rayleigh-Taylor Plumes** (`p31` emerald OKLab, Chandrasekhar viscous instability)
  4. **Kelvin-Helmholtz Billows** (`ice` glacial OKLab, Miles-Howard stratified shear)

## Live Controls & Accessibility

- **Studio keys:** `Tab`/`/` menu, `h` HUD mode, `Left`/`Right` switch scene, `t` cycle 7 OKLab themes, `d` cycle 4 optics profiles (`oled`, `crt`, `vector`, `lcd`), `o` toggle RK2 drifters, `l` toggle flow LIC, `c` toggle contours, `e` toggle 2.5D relief, `m` cycle view mode (`smoke`/`3d`/`euler`/`mhd`), `v` vortex/blast/flux-rope pulse, `r` reset, `Space` pause, `.` single-step, `[`/`]` playback speed (`10..60 fps`), `a` auto-cycle lock, `s` PNG snapshot (24-bit HiDPI RGB on Lava/3D/Euler/MHD acts), `?` help, `q` quit.
- **Standalone 3D & Data Explorer controls:** In `3d`/`tg3d` (`--les --qcrit`) and `euler3d`/`blast3d`/`bubble3d` (`--export-vtk`), use arrows or mouse drag to orbit, `=`/`-` or wheel to zoom, `x` & `[`/`]` for cutaway slicing, `b` wireframe box, and `m` to cycle volumetric views (`positive Q`/`emission` or `Schlieren`/`Density`/`Mach`). In `swirltran explore`, use arrows/click to probe cells, `f` cycle fields, `g` cycle derived physics, `,/.` scrub frames or vertical levels, `v` toggle 2D slice and 3D raymarch (`--3d`), `t`/`d` cycle palette and optics, `p` percentile clip, `L` symlog scale, `k` toggle live Scientific Scope, `c` toggle contours, and `w` / `--figure` write a colorbar and transect PNG. In the 2D view, `x`/`y` jump to extrema. In the 3D view, arrows or drag orbit, `+`/`-` zoom, `c` cycles the cutaway, `[`/`]` move the slice, `b` toggles the box, and `a` toggles auto-orbit. `--headless --frames N` steps N stored frames in the 2D view and the screenshot is the last one. The 3D view keeps the whole volume. Output paths may use a forward-slash drive prefix such as `C:/out.png`. Backslashes stay rejected.
- **Mouse controls:** SGR 1006 left-drag stirs fluid/vortices across 10 studio solvers (and `runup`, right-drag paints obstacles in `smoke`), orbits 3D volumes (`3d`/`euler3d`), spins/probes the 3D Earth globe, and clicks HUD buttons or Command Palette items.
- **Multi-resolution & 4K UHD export:** auto-detects 24-bit truecolor and terminal dimensions (`--scale tiny|retro|small|medium|large|ultra|720p|1080p|1440p|4k|auto`, `--size WxH` up to `4096x4096`). Export smooth bicubic `1080p` or `4K UHD (3840x2160)` PNGs with `--cinema --screenshot hd.png` or `--4k out.png`. Use `--record-apng movie.png` or `--record-gif movie.gif` for Studio or standalone fluid scenes. Quad Wall and Earth export still images. [Capture and verification limits](users-guide.md#6-record-a-standalone-scene) apply.
- **Accessible CLI & screen-reader safety:** `swirltran help` prints a scannable 1-screen quickstart with focused topic guides (`swirltran help scenes|studio|optics|bench|data|all`), Levenshtein typo hints (`swirltran jupter` -> `jupiter`), and spotless zero-ESC prose under `NO_COLOR=1` or `--plain`.
