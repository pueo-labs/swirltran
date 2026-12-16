# Architecture, code quality, and toolchain guide

Status: live design contract (Waves 0 through 55, enforced permanently by `test/check_hygiene.f90` across Linux x86_64, macOS arm64, and Windows x86_64 on GCC gfortran and LLVM Flang). Every module, test, and build target obeys [the language rule](../README.md#the-language-rule): standard Fortran 2018 only, no C, no OpenMP, no libraries, and optional extras isolated in one module that is off by default.

## 1. Core separation: headless library, thin terminal client

The solver, diagnostics, colour pipeline, random source, and scene-pack I/O form a reusable, terminal-free Fortran library under `src/`. The terminal renderer and optional interactive controller are thin clients on top of it. An outside test harness or research script can `use` any core module and reproduce a run without a terminal, without ANSI escape codes, and without `stty`.

### Module layout

```text
src/
  core/
    swirltran_kinds.f90          ! Single source of truth for wp, sp, dp, i32, i64
    swirltran_status.f90         ! Status codes and fixed-length error messages
    swirltran_reduce.f90         ! Fixed-tree pairwise real64 sum, norms, bit checksum
    swirltran_rng.f90            ! xoshiro128** in int64 + stateless counter hash (K1)
    swirltran_palette.f90        ! OKLab transforms, gamut bisection, 7 themes, OLED/CRT/Vector/LCD optics (K2)
    swirltran_gif.f90            ! Indexed delta-cropped GIF89a animation encoder with LZW
    swirltran_png.f90            ! DEFLATE PNG/APNG encoder and streaming structure and CRC-32 verifier
    swirltran_sha256.f90         ! Pure-Fortran FIPS 180-4 SHA-256 (--sha256)
    swirltran_fft.f90            ! 5-smooth mixed-radix (2, 3, 5) Stockham FFT and Makhoul DCT-II
    swirltran_grid.f90           ! MAC grid state, masks, boundary conditions, D and G (K4)
    swirltran_advect.f90         ! Bilinear and clamped MacCormack advection (K5)
    swirltran_pressure.f90       ! Exact DCT (loop + matmul), RB-SOR, 5-smooth FFT-DCT, prealloc MG V(2,2) (K6)
    swirltran_forcing.f90        ! Diffusion, vorticity confinement, buoyancy (K7, K8, K10)
    swirltran_smoke.f90          ! 2D MAC smoke solver, mouse stir, real-terrain masks
    swirltran_convect.f90        ! Boussinesq Rayleigh-Benard convection & budgets (K10)
    swirltran_moist.f90          ! Bolton e_s, Newton sat-adjust, Kessler clouds (K11)
    swirltran_lbm.f90            ! Pull-fused SoA D2Q9 + D2Q5 Lattice Boltzmann (K12)
    swirltran_3d.f90             ! True 3D D3Q19 AA-LBM + Smagorinsky LES + Q-criterion + volumetric raymarcher (K21b)
    swirltran_karman.f90         ! Masked cylinder von Karman vortex street (--preset karman)
    swirltran_vorticity.f90      ! Barotropic beta-plane cyclone & Fujiwhara merger (K14)
    swirltran_gyre.f90           ! Stommel/Munk wind-driven ocean double-gyre & Gulf Stream
    swirltran_jupiter.f90        ! Jovian Rhines banded zonal jets & Marcus Great Red Spot
    swirltran_particles.f90      ! RK2 Lagrangian fluorescent particle drifter advector
    swirltran_kh.f90             ! Stratified double-shear Kelvin-Helmholtz billows (--preset kh)
    swirltran_rt.f90             ! Boussinesq Rayleigh-Taylor mushroom plumes (--preset rt)
    swirltran_lava.f90           ! Coupled Cahn-Hilliard + Boussinesq two-phase Lava Lamp (--preset lava)
    swirltran_swe.f90            ! Sadourny C-grid rotating shallow-water & tsunami shoaling
    swirltran_sphere_swe.f90     ! 1- & 2-layer coupled baroclinic spherical Arakawa C-grid SWE + 5-smooth polar FFT (K23)
    swirltran_shoreline.f90      ! Audusse (2004) Hydrostatic-Reconstruction wetting/drying coastal run-up (K21c)
    swirltran_flowviz.f90        ! Animated RK2 LIC, anti-aliased contours, 2.5D relief, particle ribbons
    swirltran_analysis.f90       ! Stats, diff, slices, FFT E(k), Helmholtz-Hodge, Snapshot POD, derived fields, find
    swirltran_netcdf.f90         ! Pure-Fortran NetCDF-3 (CDF-1/2/5), 2D/3D VTK (SCALARS+VECTORS), Fortran-seq & raw binary I/O
    swirltran_bench.f90          ! Multi-variant MAC/LBM benchmark harness + SwirlMark + triad BW + JSONL
    swirltran_modes.f90          ! --scale presets (tiny..4k/auto), 18-act --art & adaptive dwell
    swirltran_plot.f90           ! Terminal-free publication figures: field, spectrum, line, POD/EOF
    swirltran_geolab.f90         ! Regrid, climatology, forecast scores, ensemble, doctor report
    swirltran_viz.f90            ! 3-line external Fortran embedding API (PNG/APNG/GIF/figure/diff/normalize)
    swirltran_scenario.f90       ! Versioned .nml scenario loader & SWIRLTRAN_INPUT_V1 logs
    swirltran_scene.f90          ! Versioned offline SWRLPK01 scene-pack reader/writer
    swirltran_scene_display.f90  ! Fixed physical scales, provenance.nml, no-cov, cell query
    swirltran_scene_gen.f90      ! Offline pure-Fortran synthetic scene-pack generators (8 cases)
    swirltran_ingest.f90         ! CSV/TSV, blocked NumPy and ESRI imports, terrain and radar analysis
    swirltran_hurdat.f90         ! Pure-Fortran NOAA HURDAT2 cyclone analytics & Holland 1980 vortex
    swirltran_buoy.f90           ! Pure-Fortran NOAA NDBC ocean buoy & deep-water wave-power engine
    swirltran_space.f90          ! Pure-Fortran NOAA SWPC geomagnetic indices & auroral oval engine
    swirltran_earth.f90          ! 3D Blue Marble Earth, spherical wind, real Open-Meteo & NOAA HURDAT2 overlays
    swirltran_euler.f90          ! 2D Compressible Euler MUSCL-HLLC & WENO5-Z/SSP-RK3 + Optical Schlieren RGB renderer (K21d)
    swirltran_euler3d.f90        ! True 3D Compressible Euler MUSCL-HLLC + SSP-RK2 + volumetric Schlieren/Mach raymarcher (K24)
    swirltran_mhd.f90            ! 2.5D Compressible Ideal/Resistive MHD + Flux-CT div(B)=0 + magnetic LIC RGB renderer (K22)
    swirltran_mhd3d.f90          ! 3D compressible ideal/resistive MHD with staggered Flux-CT (K25)
    swirltran_summary.f90        ! 1957-heritage 80-column plain-text run summary
  term/
    swirltran_ansi.f90           ! Escape sequences, UTF-8 box/UI glyphs, 2026 terminal truecolor detection
    swirltran_gfx.f90            ! Pure-Fortran Kitty PNG + a=f animation, compact/persistent Sixel RLE, Sextant & Braille
    swirltran_render.f90         ! Preallocated frame buffer, half-block pack, RGB diff, sync, SSH governor (K3)
    swirltran_plain.f90          ! Screen-reader-friendly append-only text mode
    swirltran_tty.f90            ! Isolated stty -g/size/VTIME, /dev/tty poll, CSI/SS3 keys, SGR 1006 mouse
    swirltran_tui.f90            ! 2026+ Studio status bar, floating Command Palette, rounded CLI cards
    swirltran_live.f90           ! 3-line external Fortran live SSH/terminal monitor facade (fit_terminal)
  extras/                        ! Default stub, interop enabled only by --profile extras
    swirltran_extras.F90         ! Optional C-interop extension hook (off by default)
app/
  swirltran_cli_util.f90         ! Shared CLI parsing, string utilities, iterative heapsort/percentiles, scene PNG helper
  swirltran_data_cli.f90         ! Scientific Data Lab CLI (info, stats, diff --contract v1, find, slice, spectrum, helmholtz, pod, export, import)
  swirltran_explore_cli.f90      ! Interactive BYOD Data Explorer (2D probe, 3D raymarch, derived physics, scope, figure PNG)
  swirltran_quad_cli.f90         ! 4-PDE Quad Command Wall (flagship, 3d/baroclinic, classic)
  swirltran_studio_cli.f90       ! 18-act OLED/CRT studio runner (play / --art)
  swirltran_bench_cli.f90        ! SwirlMark ladder, archetype scorecard, and bench mhd3d
  swirltran_geo_cli.f90          ! regrid, clim, verify, ensemble, and doctor
  swirltran_noaa_cli.f90         ! Real NOAA archive CLI (HURDAT2 tropical cyclones, NDBC ocean buoys, SWPC space weather)
  swirltran_gallery.f90          ! README sampling, Earth palette and paired GIF captures
  main.f90                       ! CLI dispatch, 1-word subcommands, terminal lifecycle guard, solvers
example/
  embed_heat_demo.f90            ! Runnable 3-line external Fortran 2D live/APNG embedding example
  embed_3d_raymarch.f90          ! Runnable external Fortran 3D volumetric raymarcher PNG embedding example
skills/
  swirltran-data-lab/SKILL.md    ! Portable Agent Skill for the offline Data Lab --contract v1 flow
scenarios/                       ! Versioned .nml presets, .asc terrains (Earth + Mars), NOAA samples, Data Lab fixtures
test/
  check*.f90                     ! 47 pure-Fortran unit, oracle, convergence, TUI & hygiene suites
experiments/                     ! Non-fpm spikes (keyboard #4, coarray #10, GPU #14)
```

### Dependency rule

The CI coverage job measures executable lines in `src/` and `app/` together and requires 80% or more. Its command-line checks verify the packaged version, generated scene metadata, input selection, provenance and output errors. The CLI and scene writer use `SWIRLTRAN_VERSION` from `swirltran_scene`. Keep it synchronized with `fpm.toml`, `CITATION.cff`, the changelog, the [manifest example](scene-pack.md) and [packaging recipes](packaging.md).

Dependencies flow strictly downward:

```text
app/ -> src/term/ -> src/core/
app/ -> src/core/
test/ -> src/core/ and src/term/
```

No module in `src/core/` may `use` any module in `src/term/` or `src/extras/`, emit escape codes, query environment variables for colour, or call `execute_command_line`. All `stty` invocations live exclusively in `src/term/swirltran_tty.f90`.

## 2. Fortran 2018 code quality standard

Code quality is enforced by compiler flags, automated hygiene tests, and review rules. Every file in `src/`, `app/`, and `test/` follows these rules:

### Declarations and visibility
- **No implicit typing or external interfaces:** `fpm.toml` sets `implicit-typing = false`, `implicit-external = false`, and `source-form = "free"`. Every module and program also writes `implicit none` explicitly (and uses module procedures so interfaces are always explicit).
- **Private by default:** every module starts with `private` and exports only its documented API via explicit `public :: ...` statements.
- **Explicit imports:** every `use` statement specifies `only:` (for example `use, intrinsic :: iso_fortran_env, only: real32, real64, int64`).
- **Explicit intent:** every dummy argument declares `intent(in)`, `intent(out)`, or `intent(inout)`.
- **No implicit `save`:** never initialize a local variable in its declaration (`real(wp) :: acc = 0.0_wp` gives `acc` the `save` attribute in Fortran and breaks re-entrancy). Use `parameter` for constants and executable assignment for local variables.

### Precision, determinism, and array discipline
- **Single kind module:** `swirltran_kinds` defines `sp = real32`, `dp = real64`, `i32 = int32`, `i64 = int64`, and the solver working precision `wp`. Default `real` without a kind specifier is forbidden in numerical code.
- **Suffixed literals:** every floating literal carries an explicit kind suffix (`0.5_wp`, `1.0_dp`) so single-precision constants never silently contaminate double-precision expressions.
- **Double-precision reductions:** all global diagnostics (energy, enstrophy, Nusselt budgets, mass/water drift, norms) accumulate in `real64` using the fixed-tree pairwise sum in `swirltran_reduce`, regardless of `wp`.
- **No-overflow integers:** bit-level RNG and hash algorithms hold 32-bit unsigned values inside `integer(i64)` masked with `iand(..., 4294967295_i64)` so signed overflow never occurs (see [docs/math/display.md](math/display.md)).
- **Column-major layout:** 2D fields are stored `(nx, ny)` with `i` (the x-axis) contiguous and innermost in every loop nest. Multi-population LBM arrays use structure-of-arrays layout `f(nx, ny, 0:8)` so each direction is a contiguous plane.
- **Vector and `do concurrent` readiness:** every computational routine called inside `do concurrent` is `pure` (or `pure elemental`). Every stencil kernel reads from an input array and writes to a distinct output array (no in-place read/write aliasing). Use `do concurrent` with Fortran 2018 locality specifiers (`local`, `local_init`, `shared`, `default(none)`); never use Fortran 2023 `reduce`.
- **Zero hot-loop allocation:** workspaces, transform matrices, LUTs, and the terminal frame buffer are allocated once in `init` and reused across every step and frame.

### Error handling and lifecycle
- **Library routines never abort:** no procedure in `src/core/` or `src/term/` calls `stop` or `error stop`. Failures return an integer `stat` (`STAT_OK = 0`, non-zero on error) and populate a caller-provided or module-defined message buffer.
- **Guaranteed cleanup at the app boundary:** `app/main.f90` tracks whether alternate screen, hidden cursor, or raw tty mode were entered, and calls a single `terminal_restore` routine before returning on normal exit or calling `error stop` on failure.

### Documentation and provenance
- **Equation citations in code:** every physics kernel carries a short docblock naming the equation, the corresponding section of [docs/math.md](math.md), the boundary conditions assumed, and the relevant stability or conservation property.
- **Clean writing rules:** no AI or tool attribution anywhere in source, comments, commits, or docs; no em dashes, en dashes, or emoji in repository files.

## 3. Standard enforcement, `fpm` profiles, and source hygiene (Issue #6)

`fpm` v0.14.0 (released November 2026) supports `[features]` and `[profiles]` directly in `fpm.toml` alongside default parallel builds (`--jobs`). Wave 1 wires these profiles into `fpm.toml` without changing the zero-flag developer workflow (`fpm build && fpm test && fpm run`):

| Profile / feature | Purpose | gfortran flags (starting point) |
|---|---|---|
| default (`fpm build`) | Clean pure-Fortran build | Standard fpm defaults; no C, no OpenMP, no extras |
| `--profile strict` | Language-rule conformance gate | `-std=f2018 -pedantic -Wall -Wextra -Wimplicit-interface` |
| `--profile debug` | Bounds, overflow, and NaN traps | `-std=f2018 -g -O0 -fcheck=all -ftrapv -ffpe-trap=invalid,zero,overflow -finit-real=snan` |
| `--profile release` | Display and benchmark optimization | `-std=f2018 -O3` (never `-fexternal-blas` or `-fexternal-blas64`) |
| `--profile release_native` | Native-ISA host SIMD optimization | `-std=f2018 -O3 -march=native` |
| `--profile determinism` | Bitwise-repeatable verification | `-std=f2018 -O2 -ffp-contract=off -fprotect-parens` |
| `--profile extras` | Opt-in C-interop module (off by default) | Enables the preprocessed interop branch in `src/extras/` |

The [manifest](../fpm.toml) defines strict flags for GCC, Flang and `ifx`, plus release optimization for GCC and Flang. CI runs GCC and Flang.

### Pure-Fortran source hygiene checker

The source-hygiene gate [check_hygiene](../test/check_hygiene.f90) runs as part of `fpm test` and uses Git to enumerate tracked files. It reads the source tree and fails if any file outside `src/extras/` contains `iso_c_binding`, `bind(c)`, `!$omp` (including `!$omp simd`), `use omp_lib`, `omp_`, `-fopenmp`, `-fexternal-blas`, or `cutensorex`. Because it is pure Fortran, it runs identically on Linux, macOS, and native Windows. A self-test feeds a synthetic string containing `bind(c)` and verifies the checker rejects it.

## 4. Execution modes and terminal contract

Four distinct modes keep terminal behavior separate from numerical verification:

1. **Headless mode** (`--bench`, `--verify-png`, `--gen-scene`, `--replay --headless`): emits zero ANSI escape bytes, never mutates tty state, never reads `/dev/tty`, and prints a plain-text run summary (and optional JSON-lines metrics). Works identically on Linux, macOS, WSL2, and native Windows.
2. **Plain / screen-reader mode** (`--plain`, `NO_COLOR=1`, or `TERM=dumb`): append-only plain ASCII lines, zero escape codes, zero cursor addressing, no braille-dot pixel art, and short rule-based diagnostic sentences from a fixed template list.
3. **Finite render mode** (`--demo noise --fps 30 --seconds 60 --stats`, or finite smoke/preset runs): draws to the terminal for a fixed duration or frame count without requiring raw keyboard input or `stty`, then restores cursor and alternate screen and prints frame-build, write, byte-count, and pacing statistics. Piping stdout is never treated as proof of real terminal frame rate.
4. **Interactive mode** (Wave 7, POSIX terminals only): isolates all `stty` calls in `swirltran_tty`. Saves the exact prior terminal state via `stty -g` before entering raw mode, restores that exact saved state plus cursor, colours, and alternate screen on normal exit, Ctrl-C byte, and handled errors, and never claims restoration after a forced kill (`SIGKILL`).

## 5. Development environment and toolchain reference (December 2026)

Toolchain versions checked on 7 December 2026:

| Component | Latest stable (Dec 2026) | Role in swirltran |
|---|---|---|
| GCC / gfortran | **16.2** (Aug 2026; minimum **15.0** for `do concurrent` locality specifiers) | Reference compiler; CI uses `gcc:latest` (16.2.0); native shared-memory coarrays (`-fcoarray=lib -lcaf_shmem`) |
| fpm | **0.14.0** (Nov 2026) | Build, test, and run workflow; parallel builds, `[features]` and `[profiles]` |
| `fortran-lang/setup-fpm` | **v12** (defaults to fpm 0.14.0) | Pinned by commit SHA in `.github/workflows/ci.yml` |
| `actions/checkout` | **v7.0.1** (Jun 2026+) | Pinned by commit SHA in `.github/workflows/ci.yml` |
| LLVM Flang | **23.1.7** (Dec 2026) | Research reference. CI tries the available Flang 22, 21 and 20 packages in that order |
| Intel oneAPI (`ifx`) | **2026** (`ifort` discontinued) | Secondary CPU compiler; Intel GPU `do concurrent` offload spike (#14) |
| NVIDIA HPC SDK (`nvfortran`) | **26.11** (Nov 2026; plus `26.11ng-beta` LLVM Flang) | NVIDIA GPU `-stdpar=gpu` offload spike (#14) |
| LFortran | **0.69** (late 2026, alpha) | Periodic conformance and build check |

### Linux primary workflow (recommended)

Install GCC 16.2 (or run inside the official `gcc:latest` container matching CI) and `fpm` 0.14.0, then run:

```sh
fpm build
fpm test
fpm run
```

CI runs on GitHub-hosted `ubuntu-latest` inside `gcc:latest` with `fortran-lang/setup-fpm@v12`, keeping the CI environment and local Linux container identical.

### Working from Windows right now

- **For full development (including Wave 1 terminal, PTY, and `stty` work):** use **WSL2** (Ubuntu) with GCC 16.2 and fpm 0.14.0 (or Docker Desktop running `gcc:latest`), launched in Windows Terminal (which supports 24-bit colour, UTF-8 half-blocks, and DEC synchronized output). This gives a real POSIX PTY and matches Linux CI.
- **For native Windows (headless core only):** MSYS2 UCRT64 (MinGW gfortran) + fpm 0.14.0 can build and test the headless library, unit oracles, synthetic scene generator, and CPU benchmarks, because `src/core/` has zero POSIX dependency. Interactive `stty` / `/dev/tty` features remain POSIX-only (Linux, macOS, WSL2).
