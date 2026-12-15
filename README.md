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
swirltran earth --prognostic galewsky  # true global prognostic spherical SWE (Williamson 2/5/6, Galewsky 2004, open-meteo)
swirltran earth scenarios/global_weather_sample --events scenarios/global_events_sample.nml # 3D Blue Marble Earth + weather + hazards
swirltran earth --storm KATRINA        # real NOAA NHC HURDAT2 Hurricane Katrina (2005) track & Holland vortex
swirltran 3d                           # true 3D D3Q19 vortex rings + volumetric raymarcher (--les, --qcrit, --export-vtk)
swirltran tg3d --les --qcrit           # 3D Taylor-Green vortex breakdown with Smagorinsky LES & Q-criterion cores
swirltran euler                        # Mach-3 compressible Euler bow shock + Optical Schlieren (--order 2|5, shuosher, bubble, sod)
swirltran mhd                          # 2.5D compressible MHD Orszag-Tang turbulence (Flux-CT div B = 0, magnetic LIC)
swirltran runup --terrain scenarios/cascadia_trench.asc # Audusse 2004 wetting/drying coastal tsunami run-up
swirltran lava                         # thermal two-phase Cahn-Hilliard lava lamp (v = heat pulse, drag = stir)
swirltran quad                         # Flagship 24-bit RGB 2x2 wall: Earth + 3D + Mach-3 Euler + 2D MHD (m: classic)
swirltran explore scenarios/global_weather_sample --derived speed --scope # interactive BYOD Data Explorer (probe, derive, jump, scope)
swirltran find scenarios/global_weather_sample --derived speed --top 10 --bbox 0,90,-180,180 # pure-Fortran hotspot & threshold search
swirltran helmholtz scenarios/global_weather_sample --u-field 1 --v-field 2 # spectral 2D Helmholtz-Hodge velocity split
swirltran pod my_run/ --modes 5 --screenshot eof1.png # pure-Fortran Sirovich Snapshot POD/EOF (zero LAPACK)
swirltran open my_field.nc --level 1   # inspect CF-1.8 NetCDF-3 (.nc), VTK (.vtk), .npy, .csv, .asc, --fortran-seq, --raw, SWRLPK01
swirltran diff run_a.nc run_b.nc --contract v1 --tol 1e-5 --screenshot diff.png # scientific metadata gate + 3-panel diff PNG
swirltran export pack/ --format nc --out field.nc # convert between SWRLPK01, NetCDF-3, VTK, .npy, .csv, .asc
swirltran swirlmark --screenshot card.png # 6-tier Retro -> 4K CPU/GPU Roofline benchmark scorecard
swirltran bench mhd --size 512x512     # GPU-offloadable Flux-CT MHD, FFT (bench fft), Euler (bench euler), 3D LBM (bench 3d)
bash tools/swirlmark.sh                # 6-archetype CPU 1T + CPU Multi-Core + GPU rig suite (MAC+LBM+3D+Euler+MHD+FFT)
python3 tools/swirltran_fetch.py search "Seattle" && python3 tools/swirltran_fetch.py latest --region pnw --out pnw_now # zero-API-key discovery & live weather
swirltran jupiter --4k jupiter_4k.png  # export silky 3840x2160 compressed pure-Fortran PNG
swirltran kh --gfx kitty --lic --contours --shade # Kitty/Sixel/Sextant/Braille inline graphics + live LIC + contours + 2.5D relief
swirltran smoke --scale tiny --eco     # low-CPU potato-PC / slow-SSH mode (--record-gif loop.gif)
swirltran help                         # 1-screen accessible quickstart + topic guides (NO_COLOR=1 safe)
```

For a finite, non-interactive run, add `--frames N --headless`. Live keyboard controls require a POSIX terminal. On native Windows, use finite runs or launch the Linux build in WSL2. The installers make the bundled NOAA examples available from any directory. Local files take precedence. The Earth demo is synthetic. Imported fields show their own coverage and units. The optional downloader in `tools/` runs separately from the offline Fortran application.

Build from source with [fpm](https://fpm.fortran-lang.org/) and gfortran 15+ or LLVM Flang 21+ using `fpm install --profile release` (or `--profile release_native`). See the [user guide](docs/users-guide.md) for controls and [version 2.0.0](CHANGELOG.md) for changes.

## Highlights (45 Pure-Fortran Test Suites)

| Area | Commands | Highlights & Deep-Dive Docs |
|---|---|---|
| **3D Blue Marble Earth & Prognostic Spherical SWE** | `earth --prognostic galewsky`, `earth scenarios/global_weather_sample`, `earth --storm KATRINA` | True Sadourny (1975) Arakawa C-grid global spherical shallow-water dynamical core + 5-smooth polar FFT + RK4 (`check_sphere_swe` #45: Williamson 2/5/6, Galewsky 2004 barotropic jet roll-up, live Open-Meteo prognostic init), Spencer (1971) UTC solar terminator, mid-ocean ridges/trenches, city corridors, 960 curved wind ribbons, USGS/EONET hazard beacons, and NOAA HURDAT2 tracks ([docs/earth.md](docs/earth.md)) |
| **18 Verified Physics Solvers (2D, 3D LES, WENO5-Z, MHD)** | `mhd`, `euler --order 5`, `shuosher`, `3d --les --qcrit`, `tg3d`, `runup`, `jupiter`, `lava`, `gyre` | 3D D3Q19 LBM with Smagorinsky LES (`--les`), Hunt-Wray-Moin Q-criterion isosurfaces (`--qcrit`), cutaway slice, and ParaView VTK export (`--export-vtk`); 5th-order WENO5-Z + SSP-RK3 (`p = 4.37`); 2.5D Flux-CT MHD (`div_h(B)_rel < 1e-14`); Audusse (2004) wetting/drying tsunami run-up ([docs/users-guide.md](docs/users-guide.md), [docs/math.md](docs/math.md)) |
| **Interactive BYOD Data Explorer & Scientific Lab** | `explore`, `find`, `helmholtz`, `pod`, `diff --contract v1`, `info`, `stats`, `slice`, `spectrum`, `export` | Interactive BYOD Explorer (mouse/keyboard probe, `--derived` grad/laplacian/anomaly/speed/vorticity/divergence/ke, hotspot jump, 2-98% contrast, ASCII `--scope`), pure-Fortran `find` (`--gt`/`--lt`/`--between`/`--top`/`--bbox`), spectral Helmholtz-Hodge (`ortho = 2.86E-17`), Snapshot POD/EOF (zero LAPACK), `--fortran-seq` / NetCDF-3 / VTK / `.npy` / `.csv` / `.asc`, `--contract v1` receipts, and zero-API-key `tools/swirltran_fetch.py search\|latest\|scan` ([docs/datasets.md](docs/datasets.md)) |
| **6-Archetype CPU + GPU Roofline Benchmarks** | `swirlmark`, `bench 3d\|euler\|mhd\|fft`, `bash tools/swirlmark.sh` | Zero-directive standard Fortran 2018 `do concurrent` offloading all 6 PDE archetypes (`MAC`, `2D LBM`, `3D D3Q19 LBM`, `2D Euler HLLC`, `2.5D Flux-CT MHD`, `2D 5-Smooth FFT`) on AMD `gfx1151`: `328.5 MCUPS` MHD (`1,253 FPS`, `111.5% BW`), `48.89 GFLOP/s` FFT (`466 FPS`, `86.2% BW`), `1,070.7 MLUPS` 3D LBM, `765.8 MCUPS` Euler, `13,170` GPU / `25,653` CPU 16C SwirlMark ([docs/benchmarks.md](docs/benchmarks.md), [docs/gpu-results.md](docs/gpu-results.md)) |
| **Drop-In 2D & 3D Fortran Library** | `use swirltran_viz` / `swirltran_live` / `swirltran_3d` | Add to any `fpm.toml` for zero-dep OKLab PNGs, RGB APNGs, delta GIFs, 3-panel diff PNGs, SSH/Slurm live monitors ([example/embed_heat_demo.f90](example/embed_heat_demo.f90)), and external 3D volumetric raymarching ([example/embed_3d_raymarch.f90](example/embed_3d_raymarch.f90)) ([docs/embedding-and-vision.md](docs/embedding-and-vision.md)) |

## SwirlMark (`swirltran swirlmark`)

![SwirlMark scorecard for a six-tier CPU and GPU run](docs/media/swirltran-bench-card.png)

Run `swirltran swirlmark` to time the MAC pressure solver and thermal lattice Boltzmann kernels at six sizes from 160 x 96 through 3840 x 2160, or run `bash tools/swirlmark.sh` to benchmark CPU 1-Core, CPU Multi-Core, and GPU Offload across all 6 PDE archetypes (2D MAC, 2D LBM, 3D D3Q19 LBM, 2D Euler HLLC, 2.5D Flux-CT MHD, and 2D 5-Smooth FFT) with Roofline `%BW` and `FLOP/B` intensity from the exact same standard Fortran 2018 source. Each tier checks the result against the reference loop before scoring. Add `--compare-cpu`, `--screenshot card.png`, or `--jsonl rows.jsonl` for CPU-vs-target comparison and machine-readable logs.

The scorecard above shows a real six-tier GPU offload run with its in-binary CPU single-core speedup on AMD Ryzen AI Max+ PRO 495 + Radeon 8065S (`gfx1151`). Compiler flags, clock speed and competing work affect the score. See [CPU measurements](docs/benchmarks.md), [GPU estimates and measurements](docs/gpu-results.md) and [coarrays](docs/coarray-results.md).

## The language rule

> Standard Fortran 2018 only. No C, no OpenMP, no libraries. Optional extras live in one module, off by default.

Enforced permanently by `test/check_hygiene.f90` across Linux (`GCC 16.2` + `LLVM Flang 22.1`), macOS arm64, and Windows x86_64 CI (default, strict `-std=f2018 -pedantic`, and debug FPE/sNaN traps). Zero network calls and zero telemetry in Fortran.

## Docs & License

- [docs/earth.md](docs/earth.md) | [docs/studio.md](docs/studio.md) | [docs/gallery.md](docs/gallery.md) | [docs/display-optics.md](docs/display-optics.md) | [docs/datasets.md](docs/datasets.md)
- [docs/benchmarks.md](docs/benchmarks.md) | [docs/users-guide.md](docs/users-guide.md) | [docs/embedding-and-vision.md](docs/embedding-and-vision.md) | [docs/architecture.md](docs/architecture.md) | [docs/math.md](docs/math.md)
- [CHANGELOG.md](CHANGELOG.md) | [ROADMAP.md](ROADMAP.md) | [CITATION.cff](CITATION.cff) | [docs/packaging.md](docs/packaging.md) | [docs/heritage.md](docs/heritage.md)
- **License:** Apache License 2.0 ([LICENSE](LICENSE)).
