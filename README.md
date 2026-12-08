# swirltran

[![CI](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml/badge.svg)](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml)
[![Fortran 2018](https://img.shields.io/badge/Fortran-2018-734f96)](docs/architecture.md)
[![Zero Dependencies](https://img.shields.io/badge/dependencies-zero-2ea44f)](README.md#the-language-rule)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue)](LICENSE)

**Where 1957 atmospheric physics meets luminous CRT and OLED phosphor art.** A verified fluid and geophysical simulator, public-data weather lab, reusable `fpm` visualization library, and multi-compiler numerical benchmark running directly in your terminal, written in **100% standard Fortran 2018** with zero external dependencies.

| Amber phosphor smoke (`swirltran smoke`) | Kelvin-Helmholtz billows (`swirltran kh`) | Rayleigh-Taylor plumes (`swirltran rt`) |
|---|---|---|
| ![swirltran P3 amber phosphor smoke animation](docs/media/swirltran-smoke-anim.png) | ![swirltran Kelvin-Helmholtz animated billow roll-up](docs/media/swirltran-kh-anim.png) | ![swirltran Rayleigh-Taylor animated mushroom plumes](docs/media/swirltran-rt-anim.png) |

| Gulf Stream double-gyre (`swirltran gyre`) | Jupiter Great Red Spot (`swirltran jupiter`) | NOAA Hurricane Patricia (`swirltran hurdat2`) |
|---|---|---|
| ![swirltran Gulf Stream double-gyre animated jet and drifters](docs/media/swirltran-gyre-anim.png) | ![swirltran Jupiter Great Red Spot and Rhines zonal jets animation](docs/media/swirltran-jupiter-anim.png) | ![swirltran NOAA HURDAT2 Hurricane Patricia animated Holland 1980 track](docs/media/swirltran-patricia-anim.png) |

*Every looping 24-bit Animated PNG above was computed directly by `swirltran`'s pure Fortran 2018 solvers and NOAA data engines, colored through its perceptual OKLab phosphor pipeline (`max_jnd = 0.0049`), and written by its zero-dependency Fortran PNG/APNG encoder (`fpm run --profile release -- --capture-readme`). See [docs/gallery.md](docs/gallery.md) for all 12 full-size solver captures and the 7-theme OKLab palette sheet.*

```
> be me
> simulating weather since 1957
> the language that did it is still the fastest thing at it
> mfw whole-array math still beats my loops
```

## Quickstart

Download a clean-host-verified prebuilt binary from [GitHub Releases](https://github.com/pueo-labs/swirltran/releases) (static Linux x86_64, bundled macOS arm64, static Windows x86_64 with `SHA256SUMS.txt`), or install from source with **gfortran 15+** (or **LLVM Flang 21+**) and [fpm](https://fpm.fortran-lang.org/):

```sh
fpm install --profile release   # installs `swirltran` to ~/.local/bin (or run via `fpm run --profile release -- ...`)

# Launch the 2026+ interactive 12-scene Phosphor Studio (auto-hiding Cinema HUD, Tab = menu)
swirltran play

# 3D Spinning Global Weather Viewer + SimCity-Style Planetary Disasters!
swirltran earth                     # live keys: p=Globe/Map, l=Wind/Clouds/Temp/Vort, 1-6=Disasters!, x=Random, c=Clear
swirltran earth --disaster all      # unleash Asteroid Lamb shockwave, Hypercane, Supervolcano, Carrington Aurora & Tsunami!

# Simultaneous 4-PDE Quad-Physics Command Wall (4 live solvers x 4 OKLab palettes in 1 window)
swirltran quad

# Or jump straight into any live simulation (zero env vars, Tab menu + drifters + modern status bar)
swirltran jupiter
swirltran gyre --theme thermal
swirltran rt --theme p31 --display crt

# Export a silky 4K UHD (3840x2160) pure-Fortran fluid wallpaper PNG
swirltran jupiter --frames 45 --4k jupiter_4k.png

# "Can It Run Swirltran?" multi-resolution Retro CRT -> 4K UHD hardware benchmark
swirltran crysis --screenshot bench_card.png

# Universal 1-word data opener (.npy, .csv, .asc, SWRLPK01 packs, NOAA HURDAT2/buoy/solar)
swirltran open scenarios/hurdat2_legends.txt --storm PATRICIA
swirltran open scenarios/ndbc_46041_sample.txt
swirltran open my_field.npy
```

Run `swirltran` with no arguments for the interactive OKLab welcome dashboard, `swirltran list` to browse all 12 solvers and bundled datasets, or `python tools/swirltran_fetch.py list` for extensible Hugging Face (*The Well*, *PDEBench*, *WeatherBench 2 / ERA5*), NOAA, and local home data adapters. Every classic `--preset`, `--demo`, and `--art` flag remains 100% supported for scripts and CI. Set `NO_COLOR=1` or `--plain` for zero-ESC screen-reader and batch-log prose ([docs/packaging.md](docs/packaging.md), [CHANGELOG.md](CHANGELOG.md)).

## 3D Spinning Global Weather Viewer, Planetary Disasters & 4-PDE Quad Wall (4K OLED & Retro CRT)

| Global Weather Viewer (`swirltran earth`) | Planetary Disasters (`swirltran earth --disaster all`) |
|---|---|
| ![swirltran 3D Spinning Earth Global Weather Viewer rendered in 100% pure Fortran 2018](docs/media/swirltran-earth-globe.png) | ![swirltran 3D Earth Planetary Disasters: Asteroid Lamb shockwave, Hypercane, Supervolcano, Carrington Aurora and Mega-Tsunami](docs/media/swirltran-earth-disasters.png) |

![swirltran simultaneous 4-PDE Quad-Physics Command Wall in 4 independent OKLab palettes rendered in 100% pure Fortran 2018](docs/media/swirltran-quad-showcase.png)

![swirltran 1.1 pure-Fortran 2026+ Studio Command Palette and status bar over live Jupiter zonal jets](docs/media/swirltran-studio-tui.png)

| OLED true `[0,0,0]` black (`--display oled`) | CRT halation + scanlines (`--display crt`) | Tektronix storage scope (`--display vector`) |
|---|---|---|
| ![swirltran Jupiter OLED true-black phosphor render](docs/media/swirltran-jupiter.png) | ![swirltran Jupiter CRT halation and scanlines render](docs/media/swirltran-jupiter-crt.png) | ![swirltran Jupiter Tektronix vector storage-tube render](docs/media/swirltran-jupiter-vector.png) |

- **Floating Command Palette & modern TUI chrome (100% pure Fortran 2018):** press **`Tab`** (or `/`) inside `swirltran play` or ANY live solver (including `--terrain`, `--scenario`, and custom-parameter runs) to open a centered rounded-corner (`╭─╮│╰─╯`) **Command Palette** with three tabs (**Scenes**, **Look & Optics**, **Controls**), full arrow/`j`/`k` navigation, and mouse click selection. A phosphor-styled bottom status bar shows the active scene, theme/optics pills, gallery progress bar, clickable quick actions, and transient toast badges (`h` cycles Studio Bar -> Equation Placard -> pure borderless Zen mode; `?` opens the Controls card).
- **Zero-config terminal ergonomics & 4K UHD cinema export:** 24-bit truecolor auto-detects across Ghostty, Kitty, WezTerm, Alacritty, iTerm2, Warp, Rio, Foot, Konsole, VTE, VS Code, Zed, Cursor, and Windows Terminal (`WT_SESSION`), and live sessions auto-fit your actual terminal dimensions (`COLUMNS`/`LINES` and POSIX `stty size`) from classic retro `80x24` up to 4K/OLED (`--scale retro|small|medium|large|ultra|720p|1080p|1440p|4k|auto`, `--size WxH` up to `4096x4096`). Export silky smooth bilinear `1080p` or `4K UHD (3840x2160)` wallpapers directly from pure Fortran with `--cinema` or `--4k out.png`.
- **True pixel-off OLED black and physical display optics (`--display oled|crt|vector|lcd`, live `d` key):** all 6 sequential OKLab themes (`amber`, `green`, `p31`, `p39`, `thermal`, `ice`) start at exact `[0, 0, 0]` (`idx256 = 16`, pixels completely off on OLED), while `--display crt` adds 2D Gaussian electron-beam halation, physical current-modulated scanlines, and off-axis tube vignette; `--display vector` renders Tektronix 4010 storage-tube glowing filaments; and `--display lcd` applies a BT.1886 shadow-toe lift for daylight matte panels. Each phosphor tube carries its authentic afterglow time constant (`P31 = 130 ms` to `P39 = 550 ms`) with atomic DEC 2026 synchronized frames ([docs/display-optics.md](docs/display-optics.md)).
- **Physics-adaptive continuous visuals & tactile controls:** interactive sessions run indefinitely (driven flows run continuously; transient instabilities like `kh`, `rt`, `fujiwhara`, `tsunami` smoothly re-seed or transition after climax; batch/headless/non-TTY runs stay strictly finite). SGR 1006 mouse left-drag stirs fluid/vortices across 9 solvers (right-drag paints obstacles in `smoke`), alongside `←`/`→` scene switching, `Space` pause (`.` single-step), `r` scene reset, `[`/`]` live speed (`10..60 fps`), `a` auto-cycle lock, `t` theme, `d` optics, `o` RK2 drifters, `v` vortex/plume pulse, `s` WYSIWYG PNG snapshot, and streaming APNG capture (`--record-apng`).

## Embed in your own Fortran project (3 lines, zero dependencies)

Add `swirltran` to any `fpm.toml` to get direct-from-Fortran OKLab PNGs, looping APNGs, and SSH/Slurm-safe live terminal monitoring from any `real32` or `real64` 2D array ([example/embed_heat_demo.f90](example/embed_heat_demo.f90), [docs/embedding-and-vision.md](docs/embedding-and-vision.md)):

```fortran
use swirltran_viz,  only: swirl_movie_t, swirl_save_png, swirl_movie_open, swirl_movie_frame, swirl_movie_close
use swirltran_live, only: swirl_live_t, swirl_live_open, swirl_live_draw, swirl_live_close

call swirl_save_png('snapshot.png', temp_dp, st, theme='thermal')
call swirl_movie_open(mov, 'evolution.png', nx, ny, st, theme='amber', fps=12)
call swirl_live_open(view, nx, ny, st, theme='p39')   ! auto-falls back to zero-ESC plain text in batch logs
```

Run the included external-user example directly: `fpm run --profile release --example embed_heat_demo`.

## Verified Physics & Public Data Lab (34 Pure-Fortran Test Suites)

| Domain | Commands | Verified Oracles & Real Public Datasets (Zero API Keys) |
|---|---|---|
| Global Weather Earth | `swirltran earth`, `weather`, `globe` | Exact Williamson (1992) Rossby-Haurwitz spherical jet (`div_S = 0`), antisymmetric Coriolis (`NH CCW` / `SH CW`), built-in world coastlines, 3D Globe + 2D Map, ERA5/Open-Meteo draping |
| Incompressible CFD | `swirltran smoke`, `karman`, `lbm` | Ghia-Ghia-Shin (1982) cavity `Re=100` (`0.15%` L2) & `Re=400` (`0.71%` L2); `St = 0.1737`; LBM vs MAC onset (`0.25%`) |
| Convection & Clouds | `swirltran thermal`, `clouds` | Exact discrete MAC `Ra_c^h` onset (`0.24%`); Bolton/Newton moist adiabat (`0.058 K`, `q_t` drift `7.8e-17`) |
| Stratified Instabilities | `swirltran kh`, `rt` | Miles-Howard `Ri_c = 1/4` (`72.3x` vs `1.00x`); Chandrasekhar (1961) viscous RT growth (`4.84%`, `dmass = 2.9e-9`) |
| Geophysical & Planetary | `swirltran cyclone`, `fujiwhara`, `gyre`, `jupiter` | Arakawa invariants (`<= 7.6e-18`); Stommel (1948) WBC (`0.298%` L2, `11.0x`); Rhines (1975) Jovian jets (`0.719` vs `0.421`) & Great Red Spot; RK2 drifters (`p = 2.00`) |
| Waves & Real Terrain | `swirltran shallow-water`, `tsunami --terrain` | Sadourny Poincare dispersion (`5.94e-10`), exact lake-at-rest (`0.00`), Green's Law (`1.434x`); Cascadia, Cascades & Mars Valles Marineris `.asc` DEMs |
| NOAA Weather & Space | `swirltran hurdat2`, `buoy`, `solar`, `open` | Verbatim NOAA HURDAT2 (Patricia `185 kt / 872 hPa / +105 kt` RI), NDBC `46041` (`128.14 kW/m`), SWPC `DGD.txt` (`Kp=5`, `55.5 deg` aurora), `KATX` NEXRAD radar & FIPS 180-4 SHA-256 |
| Universal & Hugging Face Data | `swirltran open <file>`, `import`, `tools/swirltran_fetch.py` | Pure-Fortran native `.npy` (2D/3D/4D `f32`/`f64`) & `.csv`/`.tsv` ingest; extensible adapters for Hugging Face *The Well* (15 TB), *PDEBench*, *WeatherBench 2 / ERA5*, and custom home plugins |

CI-verified under default, strict `-std=f2018 -pedantic -Wall -Wextra`, and debug FPE/sNaN traps across **Linux x86_64** (`GCC 16.2.0` + `LLVM Flang 22.1.8`), **macOS arm64** (`GCC 16.2.0`), and **Windows x86_64** (`MSYS2 UCRT64 GCC 16.2.0`), plus 60-second 4-terminal renderer verification (`30.00 FPS` on `tmux`, `XTerm`, and `GNU Screen`; [docs/renderer-results.md](docs/renderer-results.md)).

## "Can It Run Swirltran?" Multi-Resolution Benchmark (Retro CRT -> 4K UHD)

![swirltran pure-Fortran Can It Run Swirltran hardware benchmark scorecard](docs/media/swirltran-bench-card.png)

Run `swirltran crysis` (or `swirltran crysis --screenshot bench_card.png --jsonl bench.jsonl`) to test your hardware across 6 calibrated resolution tiers from classic `160x96` CRT up to `4K UHD (3840x2160)` on both MAC RB-SOR20 Navier-Stokes (L2-cache temporal wavefront blocked) and D2Q9+D2Q5 Thermal LBM (branch-free boundary-peeled SIMD `do concurrent`). Measured on **AMD Ryzen 9 5950X** (`gfortran 16.2.0 -std=f2018 -O3 -march=native`, 1 CPU thread, `25.0 GB/s` triad) vs **NVIDIA GeForce RTX 4090 24 GB** (`903.2 GB/s` triad, exact same MAC/LBM equations GPU roofline reference):

| Tier | Grid (Cells) | Ryzen 9 5950X 1T (MAC / LBM FPS) | RTX 4090 GPU (MAC / LBM FPS) | 4090 Speedup (MAC / LBM) |
|---|---:|---:|---:|---:|
| **Retro CRT** | `160x96` (15.4K) | `4,942.7` / `12,703.3 fps` | `1,603.5` / `122,621.2 fps` | `0.32x` (launch-bound) / `9.7x` |
| **Ref 512** | `512x512` (262K) | `262.1` / `402.0 fps` | `1,556.7` / `82,829.7 fps` | `5.9x` / `206x` (72 MB L2) |
| **720p HD** | `1280x720` (0.92M) | `77.7` / `109.6 fps` | `1,480.4` / `9,205.9 fps` | `19.1x` / `84.0x` |
| **1080p FHD** | `1920x1080` (2.07M) | `33.4` / `49.1 fps` | `1,276.3` / `3,517.9 fps` | `38.2x` / `71.6x` |
| **1440p QHD** | `2560x1440` (3.69M) | `17.4` / `28.8 fps` | `935.7` / `2,015.1 fps` | `53.8x` / `70.0x` |
| **4K UHD** | `3840x2160` (8.29M) | `7.7` / `12.5 fps` | **`567.1` / `901.0 fps`** | **`73.6x` / `72.1x`** |
| **SwirlMark** | Composite | **`924` (`1080P FHD CRUISER`)** | **`45,222` (`4K EXASCALE READY`)** | **`48.9x`** |

### CPU, coarray, and multi-compiler benchmarks (`512x512`, zero `!$omp` in source)

Run `swirltran bench` or `swirltran bench all --jsonl bench.jsonl` to reproduce locally. Measured in CI on GitHub-hosted Linux x86_64 (every row gated on numerical equivalence):

| Solver | Compiler & compile-only flags | Precision | Best Fortran 2018 variant | Throughput | Key takeaway |
|---|---|---|---:|---:|---|
| MAC (`mac_rbsor20`) | GCC 16.2 `-std=f2018 -O3` | `f32` / `f64` | `do_concurrent` / `explicit_loop` | `77.7` / `46.5 MCUPS` | Matches `explicit_loop` (`0.00` drift), 59% triad BW |
| MAC (`mac_rbsor20`) | LLVM Flang 22.1.8 `-fdo-concurrent-to-openmp=host` | `f32` / `f64` | `do_concurrent` (multi-core) | **`81.5` / `66.3 MCUPS`** | **1.60x / 1.42x multi-core** (82% triad BW), zero `!$omp`, `0.00` drift |
| LBM (`lbm_d2q9_d2q5`) | GCC 16.2 `-std=f2018 -O3` | `f32` (`256x256`) / `f64` (`512x512`) | `whole_array` / `do_concurrent` | `116.4` / `45.5 MLUPS` | **5.3x** in cache (`whole_array`); **4.4x** over L3 spill |
| LBM (`lbm_d2q9_d2q5`) | LLVM Flang 22.1.8 `-fdo-concurrent-to-openmp=host` | `f32` / `f64` | `whole_array` / `do_concurrent` | `75.9` / `43.2 MLUPS` | **2.02x multi-core `do_concurrent` scaling** in `f64` |
| Coarray MAC (`libcaf_shmem`) | GCC 16.2 `-fcoarray=lib` | `f64` | 2 images (`GFORTRAN_NUM_IMAGES=2`) | `37.5 MCUPS` | **1.40x speedup** over 1 image, `0.000E+00` drift |

The same unmodified `do concurrent` kernels are ready for GPU offload via `nvfortran -stdpar=gpu`, `flang -fdo-concurrent-to-openmp=device`, or `ifx -fopenmp-target-do-concurrent` ([docs/benchmarks.md](docs/benchmarks.md), [docs/coarray-results.md](docs/coarray-results.md), [docs/gpu-results.md](docs/gpu-results.md)).

## The language rule

> Standard Fortran 2018 only. No C, no OpenMP, no libraries. Optional extras live in one module, off by default.

- **Default build:** zero `iso_c_binding`, zero `!$omp`, zero external libraries, zero network calls, zero telemetry, enforced permanently across `src/`, `app/`, `test/`, `example/`, and `fpm.toml` by `test/check_hygiene.f90`.
- **Architecture:** thin ANSI/TTY client (`src/term/`) over a reusable terminal-free Fortran library (`src/core/`). Optional C-interop lives strictly behind `fpm build --profile extras` (`src/extras/swirltran_extras.F90`).

## Docs & Reproducibility

- [docs/gallery.md](docs/gallery.md): all 6 live pure-Fortran APNG animations (including Jupiter and Hurricane Patricia), all 12 solver captures, and the 7-theme OKLab palette sheet.
- [docs/display-optics.md](docs/display-optics.md): OLED, CRT electron-beam halation/scanlines, Tektronix vector scope, and IPS LCD optics guide (`--display`, live `d` key) with side-by-side renders.
- [docs/embedding-and-vision.md](docs/embedding-and-vision.md): 3-line Fortran library embedding guide (`swirltran_viz` / `swirltran_live`) and long-term Fortran vision.
- [docs/datasets.md](docs/datasets.md): zero-API-key public datasets lab (NOAA HURDAT2, NDBC buoys, SWPC space weather, NEXRAD, Cascadia bathymetry, Mars MOLA, SciML).
- [docs/users-guide.md](docs/users-guide.md): physics solvers, 32 verification oracles, `--terrain` & interactive controls, and unsupported regimes.
- [ROADMAP.md](ROADMAP.md), [CHANGELOG.md](CHANGELOG.md), [docs/architecture.md](docs/architecture.md), [docs/math.md](docs/math.md), [docs/scene-pack.md](docs/scene-pack.md), [docs/puget-sound-recipe.md](docs/puget-sound-recipe.md), [docs/packaging.md](docs/packaging.md), [docs/heritage.md](docs/heritage.md).
- **Cite & verify:** see [CITATION.cff](CITATION.cff); reproduce every oracle with `fpm test --profile strict && fpm test --profile debug`.

## License

Apache License 2.0. See [LICENSE](LICENSE).
