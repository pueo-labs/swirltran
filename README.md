# swirltran

[![CI](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml/badge.svg)](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml)
[![Fortran 2018](https://img.shields.io/badge/Fortran-2018-734f96)](docs/architecture.md)
[![Zero Dependencies](https://img.shields.io/badge/dependencies-zero-2ea44f)](README.md#the-language-rule)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue)](LICENSE)

**Fluid dynamics in phosphor light.** Explore shear instabilities, rising smoke, ocean currents and planetary waves in the terminal. The same solver library runs headlessly, reads offline scientific data, benchmarks numerical kernels and writes PNGs and looping animations. The entire application is standard Fortran 2018 with no external libraries.

[What the numerical tests prove](docs/math/verification.md) · [Synthetic Earth and modeled weather](docs/earth.md) · [Roadmap](ROADMAP.md)

**Click any animation for the full-size loop.** The two synthetic Earth views open at 1152 x 720. The six field animations open at 1024 x 640.

| Global weather · `swirltran earth` | Planetary disasters · `swirltran earth --disaster all` |
|---|---|
| [![Synthetic wind jets moving across a rotating globe](docs/media/swirltran-earth-globe-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-globe.gif) | [![Five illustrative disasters with expanding atmospheric and ocean waves](docs/media/swirltran-earth-disasters-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-disasters.gif) |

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
swirltran play                         # 12-scene OLED/CRT studio (auto-hiding HUD, Tab = menu)
swirltran earth                        # 3D spinning Global Weather Viewer (1-6 = Disasters, p = Map, l = Layer)
swirltran earth --disaster all         # unleash Asteroid Lamb wave, Hypercane, Supervolcano, Aurora & Tsunami
swirltran quad                         # 4 live PDEs simultaneously in 4 OKLab palettes
swirltran swirlmark --screenshot card.png # full benchmark with a shareable scorecard
swirltran jupiter --4k jupiter_4k.png  # export silky 3840x2160 pure-Fortran fluid wallpaper
swirltran open my_field.npy            # inspect an offline array or scene pack
swirltran open my_field.npy --frame 1 --frames 1 --headless --screenshot first.png
swirltran help                         # 1-screen accessible quickstart + topic guides (NO_COLOR=1 safe)
```

For a finite, non-interactive run, add `--frames N --headless`. Live keyboard controls require a POSIX terminal. On native Windows, use finite runs or launch the Linux build in WSL2. The installers make the bundled NOAA examples available from any directory. Local files take precedence. The Earth demo is synthetic. Imported fields show their own coverage and units. The optional downloader in `tools/` runs separately from the offline Fortran application.

Build from source with [fpm](https://fpm.fortran-lang.org/) and gfortran 15+ or LLVM Flang 21+ using `fpm install --profile release`. See the [user guide](docs/users-guide.md) for controls and [version 1.4.0](CHANGELOG.md) for changes.

## Highlights (34 Pure-Fortran Test Suites)

| Area | Commands | Highlights & Deep-Dive Docs |
|---|---|---|
| **3D Earth & Disasters** | `earth`, `earth --disaster all` | Prescribed Rossby-Haurwitz wind with an absolute-vorticity check, illustrative disasters, labeled local data with a missing-coverage mask ([docs/earth.md](docs/earth.md)) |
| **Studio & Quad Wall** | `play`, `quad`, `--display crt` | Auto-hiding 4s Cinema HUD, floating `Tab` Command Palette, 4-PDE multi-palette wall, OLED/CRT/Vector/LCD optics, 4K PNG/APNG ([docs/studio.md](docs/studio.md), [docs/display-optics.md](docs/display-optics.md)) |
| **12 Physics Solvers** | `jupiter`, `gyre`, `rt`, `kh`, `smoke`, `clouds`, `lbm`... | Verified against Ghia-Ghia-Shin, Stommel, Rhines, Miles-Howard, Chandrasekhar, Sadourny, and Bolton/Newton oracles ([docs/users-guide.md](docs/users-guide.md), [docs/math.md](docs/math.md)) |
| **Universal Data Lab** | `open <path>`, `hurdat2`, `buoy`, `solar` | Native Fortran `.npy` (2D/3D/4D) & `.csv`/`.tsv`, NOAA archives, Cascadia/Mars DEMs, plus Hugging Face *The Well* / *PDEBench* / *ERA5* / *Open-Meteo* hub ([docs/datasets.md](docs/datasets.md)) |
| **3-Line Fortran Library** | `use swirltran_viz` / `swirltran_live` | Drop into any `fpm.toml` for zero-dep OKLab PNGs, APNGs, and SSH/Slurm-safe live monitors ([docs/embedding-and-vision.md](docs/embedding-and-vision.md)) |

## SwirlMark (`swirltran swirlmark`)

![SwirlMark scorecard for a six-tier CPU run](docs/media/swirltran-bench-card.png)

Run `swirltran swirlmark` to time the MAC pressure solver and thermal lattice Boltzmann kernels at six sizes from 160 x 96 through 3840 x 2160. Each tier checks the result against the reference loop before scoring. Add `--screenshot card.png` to save your scorecard or `--jsonl rows.jsonl` for the underlying measurements.

The example above is a single CPU run. Compiler flags, clock speed and competing work affect the score. See [CPU measurements](docs/benchmarks.md), [GPU estimates and measurements](docs/gpu-results.md) and [coarrays](docs/coarray-results.md).

## The language rule

> Standard Fortran 2018 only. No C, no OpenMP, no libraries. Optional extras live in one module, off by default.

Enforced permanently by `test/check_hygiene.f90` across Linux (`GCC 16.2` + `LLVM Flang 22.1`), macOS arm64, and Windows x86_64 CI (default, strict `-std=f2018 -pedantic`, and debug FPE/sNaN traps). Zero network calls and zero telemetry in Fortran.

## Docs & License

- [docs/earth.md](docs/earth.md) | [docs/studio.md](docs/studio.md) | [docs/gallery.md](docs/gallery.md) | [docs/display-optics.md](docs/display-optics.md) | [docs/datasets.md](docs/datasets.md)
- [docs/benchmarks.md](docs/benchmarks.md) | [docs/users-guide.md](docs/users-guide.md) | [docs/embedding-and-vision.md](docs/embedding-and-vision.md) | [docs/architecture.md](docs/architecture.md) | [docs/math.md](docs/math.md)
- [CHANGELOG.md](CHANGELOG.md) | [ROADMAP.md](ROADMAP.md) | [CITATION.cff](CITATION.cff) | [docs/packaging.md](docs/packaging.md) | [docs/heritage.md](docs/heritage.md)
- **License:** Apache License 2.0 ([LICENSE](LICENSE)).
