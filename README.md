# swirltran

[![CI](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml/badge.svg)](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml)
[![Fortran 2018](https://img.shields.io/badge/Fortran-2018-734f96)](docs/architecture.md)
[![Zero Dependencies](https://img.shields.io/badge/dependencies-zero-2ea44f)](README.md#the-language-rule)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue)](LICENSE)

**Where 1957 atmospheric physics meets luminous CRT and 4K OLED phosphor art.** A verified fluid & global weather simulator, 3D spinning Earth viewer with SimCity-style planetary disasters, public-data lab, reusable `fpm` library, and multi-resolution hardware benchmark written in **100% standard Fortran 2018** with zero external dependencies.

| Amber smoke (`swirltran smoke`) | Kelvin-Helmholtz (`swirltran kh`) | Rayleigh-Taylor (`swirltran rt`) |
|---|---|---|
| ![swirltran amber smoke animation](docs/media/swirltran-smoke-anim.png) | ![swirltran Kelvin-Helmholtz animation](docs/media/swirltran-kh-anim.png) | ![swirltran Rayleigh-Taylor animation](docs/media/swirltran-rt-anim.png) |

| Gulf Stream (`swirltran gyre`) | Jupiter GRS (`swirltran jupiter`) | NOAA Hurricane Patricia (`swirltran hurdat2`) |
|---|---|---|
| ![swirltran Gulf Stream animation](docs/media/swirltran-gyre-anim.png) | ![swirltran Jupiter animation](docs/media/swirltran-jupiter-anim.png) | ![swirltran Hurricane Patricia animation](docs/media/swirltran-patricia-anim.png) |

| 3D Global Weather (`swirltran earth`) | Planetary Disasters (`swirltran earth --disaster all`) |
|---|---|
| ![swirltran 3D Spinning Earth Global Weather Viewer](docs/media/swirltran-earth-globe.png) | ![swirltran 3D Earth Planetary Disasters](docs/media/swirltran-earth-disasters.png) |

*Every PNG and looping 24-bit APNG above was computed and encoded directly by `swirltran`'s pure Fortran 2018 solvers, perceptual OKLab pipeline, and zero-dependency PNG/APNG/SDF engine. See [docs/gallery.md](docs/gallery.md) and [docs/studio.md](docs/studio.md).*

```
> be me
> simulating weather since 1957
> the language that did it is still the fastest thing at it
> mfw whole-array math still beats my loops
```

## Quickstart

Download prebuilt static binaries from [GitHub Releases](https://github.com/pueo-labs/swirltran/releases) (Linux x86_64, macOS arm64, Windows x86_64 + `SHA256SUMS.txt`), or build with **gfortran 15+** / **LLVM Flang 21+** and [fpm](https://fpm.fortran-lang.org/):

```sh
fpm install --profile release

swirltran play                         # 12-scene OLED/CRT studio (auto-hiding HUD, Tab = menu)
swirltran earth                        # 3D spinning Global Weather Viewer (1-6 = Disasters, p = Map, l = Layer)
swirltran earth --disaster all         # unleash Asteroid Lamb wave, Hypercane, Supervolcano, Aurora & Tsunami
swirltran quad                         # 4 live PDEs simultaneously in 4 OKLab palettes
swirltran crysis --screenshot card.png # "Can It Run Swirltran?" Retro CRT -> 4K UHD SwirlMark benchmark
swirltran jupiter --4k jupiter_4k.png  # export silky 3840x2160 pure-Fortran fluid wallpaper
swirltran open my_field.npy            # auto-open .npy, .csv, .asc, SWRLPK01 packs, or NOAA archives
swirltran help                         # 1-screen accessible quickstart + topic guides (NO_COLOR=1 safe)
```

## Highlights (34 Verified Pure-Fortran Test Suites)

| Area | Commands | Highlights & Deep-Dive Docs |
|---|---|---|
| **3D Earth & Disasters** | `earth`, `earth --disaster all` | Williamson Rossby-Haurwitz jets (`div_S = 1.27e-10`), antisymmetric Coriolis, vector coastlines, 6 SimCity disasters, ERA5/Open-Meteo draping ([docs/earth.md](docs/earth.md)) |
| **Studio & Quad Wall** | `play`, `quad`, `--display crt` | Auto-hiding 4s Cinema HUD, floating `Tab` Command Palette, 4-PDE multi-palette wall, OLED/CRT/Vector/LCD optics, 4K PNG/APNG ([docs/studio.md](docs/studio.md), [docs/display-optics.md](docs/display-optics.md)) |
| **12 Physics Solvers** | `jupiter`, `gyre`, `rt`, `kh`, `smoke`, `clouds`, `lbm`... | Verified against Ghia-Ghia-Shin, Stommel, Rhines, Miles-Howard, Chandrasekhar, Sadourny, and Bolton/Newton oracles ([docs/users-guide.md](docs/users-guide.md), [docs/math.md](docs/math.md)) |
| **Universal Data Lab** | `open <path>`, `hurdat2`, `buoy`, `solar` | Native Fortran `.npy` (2D/3D/4D) & `.csv`/`.tsv`, NOAA archives, Cascadia/Mars DEMs, plus Hugging Face *The Well* / *PDEBench* / *ERA5* / *Open-Meteo* hub ([docs/datasets.md](docs/datasets.md)) |
| **3-Line Fortran Library** | `use swirltran_viz` / `swirltran_live` | Drop into any `fpm.toml` for zero-dep OKLab PNGs, APNGs, and SSH/Slurm-safe live monitors ([docs/embedding-and-vision.md](docs/embedding-and-vision.md)) |

## "Can It Run Swirltran?" & SwirlMark (`swirltran crysis`)

![swirltran pure-Fortran Can It Run Swirltran hardware benchmark scorecard](docs/media/swirltran-bench-card.png)

Benchmarks MAC RB-SOR20 Navier-Stokes (unit-stride split Red/Black L2 wavefront) and D2Q9+D2Q5 Thermal LBM (branch-free SIMD `do concurrent`) across 6 resolution tiers from `Retro CRT (160x96)` to `4K UHD (3840x2160)`. Measured **Ryzen 9 5950X** (`gfortran 16.2 -O3 -march=native`, 1 core): **`71.5 fps` at 1080p / `35.6 fps` at 1440p / `15.7 fps` at 4K** (`SwirlMark 1,309`, `1440P QHD TITAN`) vs **NVIDIA RTX 4090** GPU roofline: **`567.1 fps` MAC / `901.0 fps` LBM at 4K UHD** (`SwirlMark 45,222`, `903.2 GB/s` triad). Full CPU, LLVM Flang `do concurrent`, coarray, and GPU tables live in [docs/benchmarks.md](docs/benchmarks.md), [docs/gpu-results.md](docs/gpu-results.md), and [docs/coarray-results.md](docs/coarray-results.md).

## The language rule

> Standard Fortran 2018 only. No C, no OpenMP, no libraries. Optional extras live in one module, off by default.

Enforced permanently by `test/check_hygiene.f90` across Linux (`GCC 16.2` + `LLVM Flang 22.1`), macOS arm64, and Windows x86_64 CI (default, strict `-std=f2018 -pedantic`, and debug FPE/sNaN traps). Zero network calls and zero telemetry in Fortran.

## Docs & License

- [docs/earth.md](docs/earth.md) | [docs/studio.md](docs/studio.md) | [docs/gallery.md](docs/gallery.md) | [docs/display-optics.md](docs/display-optics.md) | [docs/datasets.md](docs/datasets.md)
- [docs/benchmarks.md](docs/benchmarks.md) | [docs/users-guide.md](docs/users-guide.md) | [docs/embedding-and-vision.md](docs/embedding-and-vision.md) | [docs/architecture.md](docs/architecture.md) | [docs/math.md](docs/math.md)
- [CHANGELOG.md](CHANGELOG.md) | [ROADMAP.md](ROADMAP.md) | [CITATION.cff](CITATION.cff) | [docs/packaging.md](docs/packaging.md) | [docs/heritage.md](docs/heritage.md)
- **License:** Apache License 2.0 ([LICENSE](LICENSE)).
