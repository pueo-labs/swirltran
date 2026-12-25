# swirltran

[![CI](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml/badge.svg)](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml)
[![Fortran 2018](https://img.shields.io/badge/Fortran-2018-734f96)](docs/architecture.md)
[![Zero Dependencies](https://img.shields.io/badge/dependencies-zero-2ea44f)](README.md#the-language-rule)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue)](LICENSE)

**Fluid dynamics in phosphor light.** Explore shear instabilities, rising smoke, ocean currents and planetary waves in the terminal. The same solver library runs headlessly, reads offline scientific data, benchmarks numerical kernels and writes PNGs and looping animations. The entire application is standard Fortran 2018 with no external libraries.

[What the numerical tests prove](docs/math/verification.md) · [Synthetic Earth and modeled weather](docs/earth.md) · [Roadmap](ROADMAP.md)

| Amber smoke · `smoke` | Global weather · `earth scenarios/global_weather_sample` |
|---|---|
| [![A plume of amber smoke rising and curling](docs/media/swirltran-smoke-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-smoke.gif) | [![Open-Meteo wind, clouds and temperature on a rotating globe](docs/media/swirltran-earth-globe-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-globe.gif) |

[Open the full gallery](docs/gallery.md) for all eight animations, stills and the SwirlMark scorecard.

**Can a vortex ring close while time stands still?** [Take the night watch at Bell Sound](docs/night-watch.md), a short story with a four-second Fortran animation and three experiments. The [science notes](docs/math/ring-view.md) explain how to tell motion of the fluid from motion of the eye.

## Quickstart

**Linux (x86_64 or ARM64) or macOS on Apple silicon**

```sh
setup=$(curl -fsSL https://raw.githubusercontent.com/pueo-labs/swirltran/main/install.sh) && sh -c "$setup" && export PATH="$HOME/.local/bin:$PATH"
```

**Windows x86_64 in PowerShell**

```powershell
$file = Join-Path $env:TEMP "install-swirltran-$([guid]::NewGuid()).ps1"; Invoke-WebRequest -UseBasicParsing https://raw.githubusercontent.com/pueo-labs/swirltran/main/install.ps1 -OutFile $file -ErrorAction Stop; & $file
```

The [shell](install.sh) and [PowerShell](install.ps1) installers verify the latest release archive against its SHA-256 checksum and, when `gh` is authenticated, its GitHub build provenance attestation; they install the bundled scenarios and run without administrator rights. Rerun to update. See [install locations, PATH and removal](docs/packaging.md#one-command-install) or [download an archive](https://github.com/pueo-labs/swirltran/releases/latest).

**First run** works on all three platforms. The animation stops after 120 frames.

```sh
swirltran earth --frames 120
swirltran swirlmark --max-tier 1
```

## Explore

```sh
swirltran play                              # 18-scene studio. Tab opens the menu.
swirltran 3d                                # Studio rings. Space pauses, i/k lift, z centers.
swirltran earth --storm KATRINA             # NOAA HURDAT2 track on the globe
swirltran quad --quad-mode 3d               # 2x2 wall: flagship, 3d, or classic
swirltran blast3d --export-vtk vol.vtk      # 3D Euler blast, then a VTK volume
swirltran explore vol.vtk --3d --figure fig.png
swirltran diff a.nc b.nc --contract v1 --tol 1e-5 --screenshot diff.png
swirltran info scenarios/grib2_sample.grib2 # Native GRIB2 (T5.0/5.2/5.3/5.42 CCSDS)
swirltran verify order                      # 18-family observed convergence order table
swirltran bench euler3d-pencil --size 64x64 # Vectorized single-side HLLC 3D Euler
swirltran swirlmark --max-tier 1
swirltran doctor                            # version, kinds, compiler, terminal
swirltran help                              # one screen. help data, studio, bench, all
```

For a finite, non-interactive run, add `--frames N --headless`. The [users' guide](docs/users-guide.md) has every command, flag, and live key. The [studio notes](docs/studio.md) cover the menu, HUD, and quad walls. The [data guide](docs/datasets.md) covers NetCDF, VTK, figures, and `--contract v1`. Live keyboard controls require a POSIX terminal. On native Windows, use finite runs or launch the Linux build in WSL2. Output paths use forward slashes, including `C:/out.png`. The installers make the bundled NOAA examples available from any directory. Local files take precedence. The Earth demo is synthetic. Imported fields show their own coverage and units. The optional downloader in `tools/` runs separately from the offline Fortran application.

Build from source with [fpm](https://fpm.fortran-lang.org/) and gfortran 15+ or LLVM Flang 21+ using `fpm install --profile release` (or `--profile release_native`, or `bash tools/swirlmark.sh --install-fast ~/.local/bin/swirltran` for multi-core/GPU `do concurrent` builds).

**New in [v2.3.0](CHANGELOG.md)** Hold the [3D rings](docs/studio.md#hold-the-vortex-rings) with `f`, lift the eye with `i` or `k` and recenter with `z`. Try `swirltran bench euler-faces` or `swirltran bench euler3d-faces` to [measure the cost of storing fluxes](docs/euler-results.md). See the [oblique magnetic wave](docs/math/oblique-wave.md) for a test that distinguishes magnetic divergence from propagation.

## Highlights (51 Pure-Fortran Test Suites)

| Area | Commands | Highlights & Deep-Dive Docs |
|---|---|---|
| **3D Blue Marble Earth & 1-/2-Layer Prognostic SWE** | `earth --prognostic baroclinic`, `earth --prognostic galewsky`, `earth --storm KATRINA` | True Sadourny (1975) Arakawa C-grid global 1-layer and 2-layer coupled baroclinic spherical shallow-water dynamical cores + 5-smooth polar FFT + RK4 (`check_sphere_swe` #45: Williamson 2/5/6, Galewsky 2004 jet, Phillips 1954 baroclinic cyclogenesis & warm/cold fronts, live Open-Meteo prognostic init), Spencer (1971) UTC twilight, mid-ocean ridges/trenches, city corridors, USGS/EONET hazard beacons, and NOAA HURDAT2 tracks ([docs/earth.md](docs/earth.md)) |
| **20 Verified Physics Solvers (2D, 3D Euler/LBM, LES, MHD)** | `blast3d`, `bubble3d`, `3d --les --qcrit`, `mhd`, `bench mhd3d`, `euler --order 5`, `shuosher`, `runup`, `jupiter`, `lava` | True 3D compressible Euler finite-volume solver (`swirltran_euler3d`, Suite #46 `check_euler3d`: Toro 3D HLLC, MUSCL, SSP-RK2, 3D Sedov-Taylor `t^(2/5)` blast & Mach-2.4 shock-sphere volumetric Schlieren raymarching, `--export-vtk`); 3D D3Q19 LBM with Smagorinsky LES (`--les`) & Q-criterion (`--qcrit`); 5th-order WENO5-Z + SSP-RK3 (`p = 4.37`); 2.5D Flux-CT MHD (`div_h(B)_rel < 1e-14`); 3D Flux-CT MHD (`swirltran_mhd3d`, Suite #48 `check_mhd3d`, `div_rel < 1e-14`); Audusse (2004) wetting/drying tsunami run-up ([docs/users-guide.md](docs/users-guide.md), [docs/math.md](docs/math.md)) |
| **Interactive 2D/3D BYOD Data Explorer & Scientific Lab** | `explore --3d`, `find`, `helmholtz`, `pod`, `diff --contract v1`, `regrid`, `clim`, `verify order`, `doctor`, `info`, `stats`, `slice`, `spectrum`, `export` | Pure-Fortran GRIB2 reader (`swirltran_grib2`, Suite #51 `check_grib2`: Templates 3.0 with global `0..360` longitude alignment, 5.0, 5.2, 5.3 NOAA GFS, 5.42 ECMWF IFS/AIFS CCSDS, Section 6 bitmaps, multi-step stacking, WMO Table 1.4 provenance including ML codes 10/11, native multi-message GRIB2 Earth globe winds), volumetric BYOD explorer (`explore --3d`, live `v` between 2D slice and Beer-Lambert raymarch, 4D NetCDF level scrub, `--gfx`/`--contours`, `--figure` colorbar+transect PNG), pure-Fortran `swirltran_plot` figures (log-log `E(k)` with `-5/3` and `-3` guides, 1D slices, POD scree + 2x2 EOF; Suite #47 `check_plot`), spectral Helmholtz-Hodge, Snapshot POD/EOF, `--contract v1` receipts, 18-family `verify order` convergence suite (`swirltran_order`, Suite #50 `check_order`), and local `regrid`, `clim`, `verify`, and `ensemble` with `--json` ([docs/datasets.md](docs/datasets.md)) |
| **7-Archetype CPU + GPU Roofline Benchmarks** | `swirlmark`, `bench archetypes`, `bench mhd3d`, `bench euler3d-pencil`, `bench 3d\|euler\|euler3d\|mhd\|fft`, `bash tools/swirlmark.sh` | Zero-directive standard Fortran 2018 `do concurrent` offloading all 7 PDE archetypes (`MAC`, `2D LBM`, `3D D3Q19 LBM`, `2D Euler`, `3D Euler`, `2.5D Flux-CT MHD`, `2D 5-Smooth FFT`) plus single-side compact SIMD variants (`euler3d-pencil`, `euler-pencil`, `mhd-pencil`) verified vectorized on GCC 16 and Flang 22 (bit-exact under `-ffp-contract=off`, `21.79` / `18.07 MCUPS` / `83.1` / `68.9 FPS` at `64^3` 3D Euler and `48.31` / `38.20 MCUPS` 2D Euler on one ARM64 core; `10.45 MCUPS` / `3.63x` vectorized `real64` 3D Flux-CT MHD). AMD `gfx1151` GPU offload: `283.2 MCUPS` (`320 FPS`, `67.8x` vs 1T, `70.9% BW`) 3D Euler `96^3`, `327.8 MCUPS` (`1,250 FPS`, `111.2% BW`) MHD, `49.65 GFLOP/s` (`474 FPS`, `87.3% BW`) FFT, `1,068 MLUPS` 3D LBM, `782.4 MCUPS` 2D Euler, `12,924 - 13,401` GPU / `17,739 - 25,653` CPU 16C SwirlMark. Host scorecard: 11-point `bench archetypes` (with `euler-simd`, `euler3d-simd`, `mhd-simd`, and in-register `fma_peak_f32`/`fma_peak_f64` compute roofs) or `swirlmark --all`. `bench mhd3d` reports median `[min..max]` MCUPS and `div_rel` ([docs/benchmarks.md](docs/benchmarks.md), [docs/euler-results.md](docs/euler-results.md), [docs/gpu-results.md](docs/gpu-results.md)) |
| **Drop-In 2D & 3D Fortran Library** | `use swirltran_viz` / `swirltran_plot` / `swirltran_live` / `swirltran_3d` | Add to any `fpm.toml` for zero-dep OKLab PNGs, publication field figures (`swirl_save_figure_png`), RGB APNGs, delta GIFs, 3-panel diff PNGs, SSH/Slurm live monitors ([example/embed_heat_demo.f90](example/embed_heat_demo.f90)), and external 3D volumetric raymarching ([example/embed_3d_raymarch.f90](example/embed_3d_raymarch.f90)) ([docs/embedding-and-vision.md](docs/embedding-and-vision.md)) |

## SwirlMark (`swirltran swirlmark`)

Run `swirltran swirlmark` to time the MAC pressure solver and thermal lattice Boltzmann kernels at six sizes from 160 x 96 through 3840 x 2160, or run `bash tools/swirlmark.sh` to benchmark CPU 1-Core, CPU Multi-Core, and GPU Offload across all 7 PDE archetypes (2D MAC, 2D LBM, 3D D3Q19 LBM, 2D Euler HLLC, 3D Euler HLLC, 2.5D Flux-CT MHD, and 2D 5-Smooth FFT) with Roofline `%BW` and `FLOP/B` intensity from the exact same standard Fortran 2018 source. Each tier checks the result against the reference loop before scoring. Add `--compare-cpu`, `--screenshot card.png`, `--jsonl rows.jsonl`, or `--install-fast PATH` to save a persistent accelerated binary. `swirltran bench archetypes` and `swirltran swirlmark --all` print a host model card for those seven kernels plus an FMA microkernel. `swirltran bench mhd3d` times a small 3D Flux-CT blast and prints `div_rel`. The Gorgon Halo rows above stay the published machine results.

The [gallery scorecard](docs/gallery.md) shows a real six-tier GPU offload run with its in-binary CPU single-core speedup on AMD Ryzen AI Max+ PRO 495 + Radeon 8065S (`gfx1151`). Compiler flags, clock speed and competing work affect the score. See [CPU measurements](docs/benchmarks.md), [GPU estimates and measurements](docs/gpu-results.md) and [coarrays](docs/coarray-results.md).

## The language rule

> Standard Fortran 2018 only. No C, no OpenMP, no libraries. Optional extras live in one module, off by default.

Enforced permanently by `test/check_hygiene.f90` across Linux (`GCC 16.2` + `LLVM Flang 22.1`), macOS arm64, and Windows x86_64 CI (default, strict `-std=f2018 -pedantic`, and debug FPE/sNaN traps). Zero network calls and zero telemetry in Fortran.

## Docs & License

- [docs/earth.md](docs/earth.md) | [docs/studio.md](docs/studio.md) | [docs/gallery.md](docs/gallery.md) | [docs/display-optics.md](docs/display-optics.md) | [docs/datasets.md](docs/datasets.md) | [docs/scene-pack.md](docs/scene-pack.md)
- [docs/benchmarks.md](docs/benchmarks.md) | [docs/gpu-results.md](docs/gpu-results.md) | [docs/users-guide.md](docs/users-guide.md) | [docs/embedding-and-vision.md](docs/embedding-and-vision.md) | [docs/architecture.md](docs/architecture.md) | [docs/math.md](docs/math.md)
- [CHANGELOG.md](CHANGELOG.md) | [ROADMAP.md](ROADMAP.md) | [CITATION.cff](CITATION.cff) | [docs/packaging.md](docs/packaging.md) | [docs/research.md](docs/research.md) | [docs/heritage.md](docs/heritage.md) | [skills/swirltran-data-lab/SKILL.md](skills/swirltran-data-lab/SKILL.md)
- **License:** Apache License 2.0 ([LICENSE](LICENSE)).
