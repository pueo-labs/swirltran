# swirltran

[![CI](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml/badge.svg)](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml)
[![Fortran 2018](https://img.shields.io/badge/Fortran-2018-734f96)](docs/architecture.md)
[![Zero Dependencies](https://img.shields.io/badge/dependencies-zero-2ea44f)](README.md#the-language-rule)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue)](LICENSE)

**Fluid dynamics in phosphor light.** Explore shear instabilities, rising smoke, ocean currents and planetary waves in the terminal. The same solver library runs headlessly, reads offline scientific data, benchmarks numerical kernels and writes PNGs and looping animations. The entire application is standard Fortran 2018 with no external libraries.

[What the numerical tests prove](docs/math/verification.md) · [Synthetic Earth and modeled weather](docs/earth.md) · [Roadmap](ROADMAP.md)

**Click any animation for the full-size loop.** The two Earth views open at 1152 x 720 (real Open-Meteo global atmosphere and real NOAA NHC HURDAT2 Hurricane Katrina 2005). The six field animations open at 1024 x 640.

| Real global weather · `earth scenarios/global_weather_sample` | Hurricane Katrina (2005) · `earth --storm KATRINA` |
|---|---|
| [![Real Open-Meteo global wind, cloud cover, and 2m temperature on a rotating Blue Marble globe](docs/media/swirltran-earth-globe-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-globe.gif) | [![Real NOAA NHC HURDAT2 Hurricane Katrina 2005 best track and Holland 1980 vortex over the Gulf of Mexico](docs/media/swirltran-earth-disasters-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-disasters.gif) |

| Amber smoke · `smoke` | Kelvin-Helmholtz · `kh` | Rayleigh-Taylor · `rt` |
|---|---|---|
| [![A plume of amber smoke rising and curling](docs/media/swirltran-smoke-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-smoke.gif) | [![Two shear layers rolling into billows](docs/media/swirltran-kh-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-kh.gif) | [![Green plumes rising through a heavier fluid](docs/media/swirltran-rt-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-rt.gif) |

| Gulf Stream · `gyre` | Jupiter · `jupiter` | Hurricane Patricia · `hurdat2` |
|---|---|---|
| [![Drifters following a double gyre](docs/media/swirltran-gyre-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-gyre.gif) | [![Banded jets around the Great Red Spot](docs/media/swirltran-jupiter-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-jupiter.gif) | [![Wind reconstruction along the NOAA best track for Hurricane Patricia](docs/media/swirltran-patricia-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-patricia.gif) |

The [gallery](docs/gallery.md) includes stills and 24-bit APNGs. All eight GIFs come from the same Fortran simulations and offline data readers.

## Quickstart

**Linux x86_64 or macOS on Apple silicon**

```sh
setup=$(curl -fsSL https://raw.githubusercontent.com/pueo-labs/swirltran/main/install.sh) && sh -c "$setup" && export PATH="$HOME/.local/bin:$PATH"
```

**Windows x86_64 in PowerShell**

```powershell
$file = Join-Path $env:TEMP "install-swirltran-$([guid]::NewGuid()).ps1"; Invoke-WebRequest -UseBasicParsing https://raw.githubusercontent.com/pueo-labs/swirltran/main/install.ps1 -OutFile $file -ErrorAction Stop; & $file
```

The [shell](install.sh) and [PowerShell](install.ps1) installers verify the latest release archive against its SHA-256 checksum, install the bundled scenarios and run without administrator rights. Rerun to update. See [install locations, PATH and removal](docs/packaging.md#one-command-install) or [download an archive](https://github.com/pueo-labs/swirltran/releases/latest).

**First run** works on all three platforms. The animation stops after 120 frames.

```sh
swirltran earth --frames 120
swirltran swirlmark --max-tier 1
```

## Explore

```sh
swirltran kh --headless --frames 120 --record-apng billows.png
swirltran --verify-png billows.png
swirltran play                         # 16-scene OLED/CRT studio (auto-hiding HUD, Tab = menu)
swirltran euler                        # Mach-3 compressible Euler bow shock + Optical Schlieren (bubble, blast, sod)
swirltran 3d                           # true 3D D3Q19 dual-channel vortex rings + volumetric raymarcher
swirltran runup --terrain scenarios/cascadia_trench.asc # Audusse 2004 wetting/drying coastal tsunami run-up
swirltran earth scenarios/global_weather_sample --events scenarios/global_events_sample.nml # 3D Blue Marble Earth + weather + hazards (--utc, --lon/--lat/--zoom, --lic)
swirltran earth --storm KATRINA        # real NOAA NHC HURDAT2 Hurricane Katrina (2005) track & Holland vortex
swirltran lava                         # thermal two-phase Cahn-Hilliard lava lamp (v = heat pulse, drag = stir)
swirltran mhd                          # 2D compressible MHD Orszag-Tang turbulence (Flux-CT div B = 0, magnetic LIC)
swirltran tg3d                         # 3D Taylor-Green vortex breakdown (x: cutaway slice, [/]: move, =/-: zoom)
swirltran quad                         # Flagship 24-bit RGB 2x2 wall: Earth + 3D + Mach-3 Euler + 2D MHD (m: classic)
swirltran swirlmark --screenshot card.png # CPU/GPU 6-tier Retro -> 4K benchmark scorecard
swirltran bench 3d --size 128x128      # 1-array AA 3D D3Q19 multi-core / GPU do concurrent MLUPS benchmark
swirltran bench euler --size 512x512   # flat-array GPU-offloadable SSP-RK2 MUSCL-HLLC Euler benchmark
bash tools/swirlmark.sh                # full-rig CPU 1T + CPU Multi-Core + GPU offload (2D + 3D + Euler)
python3 tools/swirltran_fetch.py fetch open-meteo-earth --hours 24 --out live_24h && swirltran earth live_24h # 24h animated live global weather
python3 tools/swirltran_fetch.py fetch usgs-quakes --out quakes.nml && swirltran earth --events quakes.nml # live USGS M4.5+ quakes (or nasa-eonet)
swirltran jupiter --4k jupiter_4k.png  # export silky 3840x2160 compressed pure-Fortran PNG
swirltran kh --gfx kitty --lic --contours --shade # Kitty/Sixel/Sextant/Braille inline graphics + live LIC + contours + 2.5D relief
swirltran smoke --scale tiny --eco     # low-CPU potato-PC / slow-SSH mode (--record-gif loop.gif)
swirltran open my_field.nc --level 1   # inspect CF-1.8 NetCDF-3 (.nc), VTK (.vtk), .npy, .csv, .asc, --raw, or SWRLPK01
swirltran stats my_field.nc --json     # quantiles, mean, std, RMS, skew, histogram, checksum
swirltran diff run_a.nc run_b.nc --tol 1e-5 --screenshot diff.png # 3-panel [A | B | A-B] PNG + CI gate
swirltran spectrum my_field.nc --csv   # 2D isotropic radial power spectrum E(k) via 5-smooth FFT
swirltran export pack/ --format nc --out field.nc # convert between SWRLPK01, NetCDF-3, VTK, .npy, .csv, .asc
swirltran help                         # 1-screen accessible quickstart + topic guides (NO_COLOR=1 safe)
```

For a finite, non-interactive run, add `--frames N --headless`. Live keyboard controls require a POSIX terminal. On native Windows, use finite runs or launch the Linux build in WSL2. The installers make the bundled NOAA examples available from any directory. Local files take precedence. The Earth demo is synthetic. Imported fields show their own coverage and units. The optional downloader in `tools/` runs separately from the offline Fortran application.

Build from source with [fpm](https://fpm.fortran-lang.org/) and gfortran 15+ or LLVM Flang 21+ using `fpm install --profile release` (or `--profile release_native`). See the [user guide](docs/users-guide.md) for controls and [version 1.8.0](CHANGELOG.md) for changes.

## Highlights (44 Pure-Fortran Test Suites)

| Area | Commands | Highlights & Deep-Dive Docs |
|---|---|---|
| **3D Blue Marble Earth v2 & Real Data** | `earth scenarios/global_weather_sample`, `earth --utc 2026-06-21T16:30:00Z --lic`, `earth --storm KATRINA` | True Spencer (1971) UTC solar terminator (`--utc`, `u`), mid-ocean ridges & subduction trenches bathymetry hillshade, population-corridor nightside city lights, 960 curved 5-point wind-speed-colored ribbons, spherical `cos(lat)` wind LIC (`--lic`, `f`), CLI camera flags (`--lon/--lat/--zoom`), cached HiDPI terrain, 24h Open-Meteo atmosphere, USGS/EONET hazard beacons (`e`), and real NOAA HURDAT2 tracks ([docs/earth.md](docs/earth.md)) |
| **Studio (16 Acts), Flagship Quad & Optics** | `play`, `quad`, `3d`, `tg3d`, `mhd`, `euler`, `lava`, `--gfx kitty`, `--lic`, `--eco` | Flagship 24-bit RGB 2x2 Command Wall (`Earth + 3D + Mach-3 Euler + 2D MHD`, `m` for classic OKLab wall), 16-act Studio with inline `--gfx` + live `l`/`c`/`e`/`m`, fast `do concurrent` 3D tetrahedral raymarcher with interactive cutaway slice (`x`, `[`/`]`, `=`/`-`, `b`), compressed DEFLATE PNG/APNG & delta GIF ([docs/studio.md](docs/studio.md), [docs/display-optics.md](docs/display-optics.md)) |
| **17 Physics Solvers (2D 4K + 3D + MHD)** | `mhd`, `euler`, `3d`, `tg3d`, `runup`, `jupiter`, `lava`, `gyre`, `rt`, `kh`, `smoke`, `clouds`, `lbm`... | 2.5D Compressible Ideal/Resistive MHD with Flux-CT (`div_h(B)_rel < 1e-14`, Orszag-Tang/Harris+SWPC/Brio-Wu/Alfven), 2D Compressible Euler MUSCL-HLLC (`784 MCUPS` / `2991 FPS` on AMD GPU `gfx1151`), 1-array AA-pattern 2D & 3D D3Q19 LBM (`23,275` CPU 16C / `13,401` AMD GPU SwirlMark; `812 MLUPS` CPU 16C / `1068 MLUPS` GPU at `128^3` with half memory), 3D Taylor-Green vortex breakdown, Audusse (2004) wetting/drying tsunami run-up ([docs/users-guide.md](docs/users-guide.md), [docs/math.md](docs/math.md)) |
| **Scientific CLI & Data Lab v2** | `open`, `info`, `stats`, `diff`, `slice`, `spectrum`, `export` | Pure-Fortran CF-1.8 multi-variable NetCDF-3 (`CDF-1/2/5`, 4D `--level N`), Legacy VTK, O(1) raw binary streams, `.npy`/`.csv`/`.asc`, NOAA archives, `--csv`, `--all-frames` diff, `--probe-latlon --all-fields`, Hovmoller PNG, `--window hann`, `open --lic`, `--watch`, `--json` ([docs/datasets.md](docs/datasets.md)) |
| **3-Line Fortran Library** | `use swirltran_viz` / `swirltran_live` | Drop into any `fpm.toml` for zero-dep OKLab PNGs, RGB APNGs, delta GIFs, 3-panel diff PNGs, and `fit_terminal` SSH/Slurm-safe live monitors ([docs/embedding-and-vision.md](docs/embedding-and-vision.md)) |

## SwirlMark (`swirltran swirlmark`)

![SwirlMark scorecard for a six-tier CPU and GPU run](docs/media/swirltran-bench-card.png)

Run `swirltran swirlmark` to time the MAC pressure solver and thermal lattice Boltzmann kernels at six sizes from 160 x 96 through 3840 x 2160, or run `bash tools/swirlmark.sh` to benchmark CPU 1-Core, CPU Multi-Core, and GPU Offload side by side from the exact same standard Fortran 2018 source. Each tier checks the result against the reference loop before scoring. Add `--compare-cpu`, `--screenshot card.png`, or `--jsonl rows.jsonl` for CPU-vs-target comparison and machine-readable logs.

The scorecard above shows a real six-tier GPU offload run with its in-binary CPU single-core speedup on AMD Ryzen AI Max+ PRO 495 + Radeon 8065S (`gfx1151`). Compiler flags, clock speed and competing work affect the score. See [CPU measurements](docs/benchmarks.md), [GPU estimates and measurements](docs/gpu-results.md) and [coarrays](docs/coarray-results.md).

## The language rule

> Standard Fortran 2018 only. No C, no OpenMP, no libraries. Optional extras live in one module, off by default.

Enforced permanently by `test/check_hygiene.f90` across Linux (`GCC 16.2` + `LLVM Flang 22.1`), macOS arm64, and Windows x86_64 CI (default, strict `-std=f2018 -pedantic`, and debug FPE/sNaN traps). Zero network calls and zero telemetry in Fortran.

## Docs & License

- [docs/earth.md](docs/earth.md) | [docs/studio.md](docs/studio.md) | [docs/gallery.md](docs/gallery.md) | [docs/display-optics.md](docs/display-optics.md) | [docs/datasets.md](docs/datasets.md)
- [docs/benchmarks.md](docs/benchmarks.md) | [docs/users-guide.md](docs/users-guide.md) | [docs/embedding-and-vision.md](docs/embedding-and-vision.md) | [docs/architecture.md](docs/architecture.md) | [docs/math.md](docs/math.md)
- [CHANGELOG.md](CHANGELOG.md) | [ROADMAP.md](ROADMAP.md) | [CITATION.cff](CITATION.cff) | [docs/packaging.md](docs/packaging.md) | [docs/heritage.md](docs/heritage.md)
- **License:** Apache License 2.0 ([LICENSE](LICENSE)).
