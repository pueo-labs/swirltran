# swirltran

[![CI](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml/badge.svg)](https://github.com/pueo-labs/swirltran/actions/workflows/ci.yml)
[![Fortran 2018](https://img.shields.io/badge/Fortran-2018-734f96)](docs/architecture.md)
[![Zero Dependencies](https://img.shields.io/badge/dependencies-zero-2ea44f)](README.md#the-language-rule)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue)](LICENSE)

**Fluid dynamics in phosphor light.** Explore shear instabilities, rising smoke, ocean currents and planetary waves in the terminal. The same solver library runs headlessly, reads offline scientific data, benchmarks numerical kernels and writes PNGs and looping animations. The entire application is standard Fortran 2018 with no external libraries.

[What the numerical tests prove](docs/math/verification.md) · [Synthetic Earth and modeled weather](docs/earth.md) · [Cloud Watching](docs/cloud-watching.md) · [Roadmap](ROADMAP.md)

| Ambient 29-world shop screensaver · `swirltran vibe [earth\|cosmos\|calm]` | Cloud Watching (7 clouds x 5 landscapes) · `swirltran sky` |
|---|---|
| [![Seamless optical cross-dissolve loop of swirltran vibe gliding across NASA Blue Marble Earth, Carrington Aurora & VIIRS Night Lights, Equal Earth Ertel PV, and 3D MUSCL-CT Magnetic Blast](docs/media/swirltran-vibe-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-vibe.gif) | [![Animated 28-frame coastal Cumulus humilis drift and buoyant evolution over a calm Pacific horizon](docs/media/swirltran-sky-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky.gif) |

| Northern Lights & Milky Way Fjord · `swirltran nightsky` | Open-Ocean Dispersive Swells · `swirltran ocean` |
|---|---|
| [![Animated 24-frame volumetric Aurora Borealis curtains with 557.7 nm emerald lower edge, 630.0 nm violet-crimson upper rays, pinpoint stars, and rippled fjord water reflections](docs/media/swirltran-nightsky-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-nightsky.gif) | [![Animated 24-frame 8-train dispersive deep-water Pacific ocean swells at golden sunset with Fresnel sky reflection and backlit emerald wave crests](docs/media/swirltran-ocean-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-ocean.gif) |

| Global weather · `earth scenarios/global_weather_sample` | 2-layer baroclinic cyclogenesis · `earth --prognostic baroclinic` |
|---|---|
| [![Open-Meteo wind, clouds and temperature on a rotating globe](docs/media/swirltran-earth-globe-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-globe.gif) | [![2-layer coupled baroclinic spherical shallow-water fronts rotating on 3D globe](docs/media/swirltran-earth-baroclinic-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-baroclinic.gif) |

| 2nd-order 3D MUSCL-CT MHD · `mhdblast3d` | Hurricane Katrina NOAA track · `earth --storm KATRINA` |
|---|---|
| [![Expanding and rotating 3D Flux-CT MHD magnetic blast shock and current sheets](docs/media/swirltran-mhd3d-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-mhd3d.gif) | [![Real NOAA HURDAT2 Hurricane Katrina track and Holland vortex over the Gulf](docs/media/swirltran-earth-disasters-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-disasters.gif) |

*Click any animation above to open the full-resolution GIF in full detail. [Open the full gallery](docs/gallery.md) for all 15 animations, stills, and the SwirlMark scorecard.*

### Cinema VFX, Relativistic Black Hole, Coral Morphogenesis, Satellite Earth & Operational NWP (100% Pure Fortran, Click for Full Resolution)

| Relativistic Schwarzschild Black Hole (`swirltran blackhole`) | Gray-Scott Bioluminescent Coral (`swirltran coral`) |
|---|---|
| [![Pure-Fortran 72-step RK4 Binet null-geodesic raytracer of a Schwarzschild black hole showing gravitationally lensed upper and lower accretion arches, Einstein photon ring, Doppler-beamed plasma disk, lensed starfield, and HDR ACES optical bloom](docs/media/swirltran-blackhole.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-blackhole.png) | [![Pure-Fortran 9-point isotropic Mehrstellen Gray-Scott reaction-diffusion morphogenesis rendered with smooth 2.5D bioluminescent glossy coral shading and HDR ACES bloom](docs/media/swirltran-coral.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-coral.png) |

| Carrington Aurora & NASA VIIRS Black Marble Night Lights (`swirltran vibe earth`) | NASA Blue Marble & VIIRS Night Lights (`earth --zoom 1.45 --utc`) |
|---|---|
| [![3D nightside globe over Europe, North America, and the Arctic showing real NASA VIIRS Black Marble city lights beneath shimmering emerald-violet geomagnetic auroral ovals, Natural Earth 1:50m coastlines, and anti-aliased wind streamlines](docs/media/swirltran-earth-aurora.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-aurora.png) | [![Zoomed 3D globe over Africa, Europe, and India showing NASA Blue Marble Next Generation surface albedo, 0.125-deg Natural Earth 1:50m coastlines and Rift lakes, SRTM15+ bathymetry, Open-Meteo winds, and real NASA VIIRS Black Marble night lights](docs/media/swirltran-earth-africa.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-africa.png) |

| Equal Earth (`--proj equal-earth --contours`, NASA Blue Marble + Natural Earth 1:50m) | Live NOAA HRRR 3 km CONUS Radar (`1799x1059` + Auto Natural Earth Coastlines) |
|---|---|
| [![Savric 2018 Equal Earth equal-area map with NASA Blue Marble Next Generation land albedo, 0.125-deg Natural Earth 1:50m coastlines, SRTM15+ V2.7 bathymetry, synoptic isobars, H/L pressure centers, anti-aliased streamlines, and temperature colorbar](docs/media/swirltran-earth-map.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-map.png) | [![Live NOAA HRRR 3 km CONUS composite radar reflectivity decoded and plotted in pure Fortran with exact Snyder 1987 Lambert Conformal Natural Earth 1:50m coastlines and Great Lakes](docs/media/swirltran-hrrr-radar.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-hrrr-radar.png) |

| 2-Layer Baroclinic Ertel Potential Vorticity (`earth --prognostic baroclinic --layer pv`) | Multi-lead GFS 500 hPa skill scorecard (`verify --all-frames --figure`) |
|---|---|
| [![2-layer prognostic baroclinic spherical shallow-water Ertel Potential Vorticity in PVU with geopotential isobars, H/L pressure centers, and colorbar](docs/media/swirltran-earth-pv.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-pv.png) | [![Pure-Fortran dual-panel NWP forecast verification scorecard showing ACC, RMSE, and Bias](docs/media/swirltran-verify-skill.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-verify-skill.png) |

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
swirltran sky                               # Cloud Watching: 7 WMO cloud families x 5 landscapes (m, l, v, w, x:music)
swirltran nightsky --sound                  # Northern Lights & Milky Way over a mirror fjord + pure-Fortran ambient music
swirltran ocean                             # Open-ocean dispersive swells, backlit emerald crests & sea-foam lace
swirltran soundtrack sky --seconds 30 --out ambient.wav # Generate offline 44.1 kHz stereo WAV in 100% pure Fortran
swirltran vibe                              # Zen 29-world HD Sixel/Kitty shop screensaver (u:quality, x:music, g:mood)
swirltran vibe --quality low                # Potato PC / SSH mode (compact 48-64 color Sixel, 22-29 FPS 1T)
swirltran vibe calm --sound                 # Serene multi-hour ambient deck (all, earth, cosmos, calm) + generative music
swirltran blackhole --quality ultra         # Relativistic Schwarzschild black hole (up to 4K / 96-step RK4)
swirltran coral                             # Gray-Scott 2.5D bioluminescent coral reaction-diffusion
swirltran play                              # 29-scene interactive studio. Tab opens the menu.
swirltran 3d                                # Studio rings. Space pauses, i/k lift, z centers.
swirltran earth --storm KATRINA             # NOAA HURDAT2 track on the NASA Blue Marble globe
swirltran earth --proj equal-earth --layer pv --contours # Equal Earth Ertel PV, isobars & H/L centers
swirltran quad --quad-mode 3d               # 2x2 wall: flagship, 3d, or classic
swirltran blast3d --export-vtk vol.vtk      # 3D Euler blast, then a VTK volume
swirltran mhdblast3d --screenshot mhd3d.png # 2nd-order 3D MUSCL-CT MHD (div B = 0)
swirltran explore vol.vtk --3d --figure fig.png
swirltran diff a.nc b.nc --contract v1 --tol 1e-5 --screenshot diff.png
swirltran info scenarios/grib2_sample.grib2 # Native GRIB2 (T3.0/3.30, T5.0/5.2/5.3/5.42 CCSDS)
swirltran verify fcst.grib2 obs.grib2 --all-frames --figure skill.png
swirltran verify order                      # 18-family observed convergence order table
swirltran bench euler3d-pencil --size 64x64 # Vectorized single-side HLLC 3D Euler
swirltran bench archetypes --screenshot roof.png
swirltran swirlmark --max-tier 1
swirltran doctor                            # version, kinds, compiler, terminal
swirltran help                              # one screen. help data, studio, bench, all
```

For a finite, non-interactive run, add `--frames N --headless`. The [users' guide](docs/users-guide.md) has every command, flag, and live key. The [studio notes](docs/studio.md) cover the menu, HUD, and quad walls. The [data guide](docs/datasets.md) covers GRIB2, NetCDF, VTK, figures, and `--contract v1`. Live keyboard controls require a POSIX terminal. On native Windows, use finite runs or launch the Linux build in WSL2. Output paths use forward slashes, including `C:/out.png`. The installers make the bundled NOAA examples available from any directory. Local files take precedence. The Earth demo is synthetic. Imported fields show their own coverage and units. The optional downloader in `tools/` runs separately from the offline Fortran application.

Build from source with [fpm](https://fpm.fortran-lang.org/) and gfortran 15+ or LLVM Flang 21+ using `fpm install --profile release` (or `--profile release_native`, or `bash tools/swirlmark.sh --install-fast ~/.local/bin/swirltran` for multi-core/GPU `do concurrent` builds).

**New in [v2.6.0](CHANGELOG.md)** Full **Cloud Watching** expansion (7 WMO cloud families including stationary orographic lee-wave *Altocumulus lenticularis*, *Altocumulus mackerel*, *Cirrus uncinus*, and towering *Cumulonimbus incus* thunderheads with anvils; 5 landscapes from *Pacific Coast* to *Alpine Ridge*, *Green Meadow*, *Tropical Lagoon*, and *Open Desert*; moving volumetric cloud shadows; wind/cloud-racing key `w`), two new sister ambient nature worlds (**Act XXVIII `swirltran nightsky`** Northern Lights & Milky Way over a mirror fjord, Suite #54 `check_nightsky`; **Act XXIX `swirltran ocean`** 8-train dispersive deep-water ocean swells with backlit emerald crests and sea-foam lace, Suite #55 `check_ocean`), and **100% pure-Fortran generative ambient music** (`src/core/swirltran_audio.f90`, Suite #56 `check_audio`: 44.1 kHz 16-bit stereo RIFF/WAVE modal synth with pink-noise breeze/surf & Schroeder reverb, toggled live with `x` / `--sound` or exported offline via `swirltran soundtrack [mood] --out file.wav`). Built on **v2.5.0**'s coastal Cloud Watching, zero-fork `EV_RESIZE`, Bloom-Before-Upscale HDR, adaptive potato-to-4K/HPC governor, multi-core `do concurrent` builds, Black Hole & Coral, NASA Blue Marble + VIIRS Earth, Equal Earth, Ertel PV, native GRIB2, 3D MUSCL-CT MHD, and 18-family `verify order`.

## Highlights (56 Pure-Fortran Test Suites)

| Area | Commands | Highlights & Deep-Dive Docs |
|---|---|---|
| **Cloud Watching, Northern Lights, Open Ocean, Pure-Fortran Audio & 29-World Vibe** | `sky` / `cloudwatch` / `cloudrace`, `nightsky`, `ocean`, `soundtrack`, `vibe [earth\|cosmos\|calm] --sound`, `blackhole`, `coral`, `earth --prognostic baroclinic --layer pv`, `earth --proj equal-earth --contours` | Expanded Cloud Watching (`swirltran_sky`, Suite #53 `check_sky`: 7 WMO cloud families including stationary lee-wave *Altocumulus lenticularis* and *Cumulonimbus incus* anvils, 5 landscapes, moving cloud shadows, wind key `w`, [docs/cloud-watching.md](docs/cloud-watching.md)); volumetric Northern Lights & Milky Way (`swirltran_nightsky`, Suite #54 `check_nightsky`: 557.7 nm / 630.0 nm aurora curtains, pinpoint stars, mirror fjord reflections); 8-train dispersive Open-Ocean Swells (`swirltran_ocean`, Suite #55 `check_ocean`: backlit emerald crests, capillary facets, organic sea-foam lace); optional 100% pure-Fortran generative ambient music (`swirltran_audio`, Suite #56 `check_audio`: `--sound`, live `x` toggle, `swirltran soundtrack` WAV writer); automatic full-window native Sixel/Kitty pixel graphics with live zero-fork `CSI 14 t` window resize (`EV_RESIZE`), opaque RLE Sixel, Bloom-Before-Upscale HDR + ACES filmic tonemapping + frosted-glass plaques, Relativistic Schwarzschild Black Hole, Gray-Scott 2.5D bioluminescent coral, Sadourny (1975) 1-/2-layer spherical SWE with SRTM15+ orography and Ertel PV, embedded `2880x1440` Natural Earth 1:50m coastlines + 465 lakes, NASA Blue Marble + VIIRS Black Marble night lights, Equal Earth projection, synoptic isobars + `H`/`L` markers, 2,200 streamlines, and **`swirltran vibe [earth\|cosmos\|calm]` / `screensaver`** zen full-bleed 29-world ambient mode ([docs/earth.md](docs/earth.md)) |
| **20 Verified Physics Solvers (2D, 3D Euler/LBM/MHD, LES)** | `mhdblast3d`, `fluxrope3d`, `blast3d`, `bubble3d`, `3d --les --qcrit`, `mhd`, `euler --order 5`, `shuosher`, `runup`, `jupiter`, `lava` | 2nd-order MUSCL-CT 3D compressible MHD (`swirltran_mhd3d`, Suite #48 `check_mhd3d`: rolling L1 slope buffers, `p = 2.05 / 1.69`, `11.7x` lower oblique-wave L2 error, `div(B) ~ 1.5e-15`, Beer-Lambert volumetric `|B|+|J|` raymarcher with octant cutaway, `--export-vtk`); 3D compressible Euler (`swirltran_euler3d`, Suite #46: Toro 3D HLLC, MUSCL, SSP-RK2, 3D Sedov-Taylor blast & shock-sphere volumetric Schlieren); 3D D3Q19 LBM with Smagorinsky LES (`--les`) & Q-criterion (`--qcrit`); 5th-order WENO5-Z + SSP-RK3 (`p = 4.37`); 2.5D Flux-CT MHD (`div_h(B)_rel < 1e-14`); Audusse (2004) wetting/drying tsunami run-up ([docs/users-guide.md](docs/users-guide.md), [docs/math.md](docs/math.md)) |
| **Interactive 2D/3D BYOD Data Lab & Operational GRIB2** | `explore --3d`, `find`, `helmholtz`, `pod`, `diff --contract v1`, `verify --all-frames --figure`, `verify order`, `regrid`, `clim`, `ensemble`, `info`, `stats`, `slice`, `spectrum`, `export`, `doctor` | Pure-Fortran GRIB2 reader (`swirltran_grib2`, Suite #51 `check_grib2`: Template `3.0` with global `0..360` alignment, Template `3.30` Lambert Conformal for NOAA HRRR 3 km CONUS verified to 6 digits vs `ecCodes 2.34.1`, Templates `5.0`/`5.2`/`5.3`/`5.42` CCSDS, Section 6 bitmaps, multi-step stacking, WMO Table 1.4 provenance including ML codes `10`/`11`, native Earth GRIB2 winds and 250/850 hPa baroclinic init), zero-API-key Byte-Range adapters (`noaa-gfs-grib2`, `noaa-hrrr-grib2`, `ecmwf-ifs-grib2`, `ecmwf-aifs-grib2`), volumetric BYOD explorer (`explore --3d`), pure-Fortran `swirltran_plot` figures (dual-panel NWP skill scorecards, log-log `E(k)` spectra, POD scree + 2x2 EOF; Suite #47 `check_plot`), 18-family `verify order` convergence suite (`swirltran_order`, Suite #50 `check_order`), `--contract v1` receipts, and 4096-dim `regrid`/`clim`/`verify`/`ensemble` with `--json` ([docs/datasets.md](docs/datasets.md)) |
| **7-Archetype CPU + GPU Roofline Benchmarks** | `swirlmark`, `bench archetypes`, `bench mhd3d`, `bench euler3d-pencil`, `bench 3d\|euler\|euler3d\|mhd\|fft`, `bash tools/swirlmark.sh` | Zero-directive standard Fortran 2018 `do concurrent` offloading all 7 PDE archetypes (`MAC`, `2D LBM`, `3D D3Q19 LBM`, `2D Euler`, `3D Euler`, `2.5D Flux-CT MHD`, `2D 5-Smooth FFT`) plus single-side compact SIMD variants (`euler3d-pencil`, `euler-pencil`, `mhd-pencil`) verified vectorized on GCC 16 and Flang 22 (bit-exact under `-ffp-contract=off`, `21.79` / `18.07 MCUPS` / `83.1` / `68.9 FPS` at `64^3` 3D Euler and `48.31` / `38.20 MCUPS` 2D Euler on one ARM64 core; `10.45 MCUPS` / `3.63x` vectorized `real64` 3D Flux-CT MHD). AMD `gfx1151` GPU offload: `283.2 MCUPS` (`320 FPS`, `67.8x` vs 1T, `70.9% BW`) 3D Euler `96^3`, `327.8 MCUPS` (`1,250 FPS`, `111.2% BW`) MHD, `49.65 GFLOP/s` (`474 FPS`, `87.3% BW`) FFT, `1,068 MLUPS` 3D LBM, `782.4 MCUPS` 2D Euler, `12,924 - 13,401` GPU / `17,739 - 25,653` CPU 16C SwirlMark. Host scorecard: 11-point `bench archetypes` (with `euler-simd`, `euler3d-simd`, `mhd-simd`, and in-register `fma_peak_f32`/`fma_peak_f64` compute roofs) or `swirlmark --all`. `bench mhd3d` reports median `[min..max]` MCUPS and `div_rel` ([docs/benchmarks.md](docs/benchmarks.md), [docs/euler-results.md](docs/euler-results.md), [docs/gpu-results.md](docs/gpu-results.md)) |
| **Drop-In 2D & 3D Fortran Library** | `use swirltran_viz` / `swirltran_plot` / `swirltran_live` / `swirltran_3d` | Add to any `fpm.toml` for zero-dep OKLab PNGs, publication field figures (`swirl_save_figure_png`), RGB APNGs, delta GIFs, 3-panel diff PNGs, SSH/Slurm live monitors ([example/embed_heat_demo.f90](example/embed_heat_demo.f90)), and external 3D volumetric raymarching ([example/embed_3d_raymarch.f90](example/embed_3d_raymarch.f90)) ([docs/embedding-and-vision.md](docs/embedding-and-vision.md)) |

## SwirlMark (`swirltran swirlmark`)

Run `swirltran swirlmark` to time the MAC pressure solver and thermal lattice Boltzmann kernels at six sizes from 160 x 96 through 3840 x 2160, or run `bash tools/swirlmark.sh` to benchmark CPU 1-Core, CPU Multi-Core, and GPU Offload across all 7 PDE archetypes (2D MAC, 2D LBM, 3D D3Q19 LBM, 2D Euler HLLC, 3D Euler HLLC, 2.5D Flux-CT MHD, and 2D 5-Smooth FFT) with Roofline `%BW` and `FLOP/B` intensity from the exact same standard Fortran 2018 source. Each tier checks the result against the reference loop before scoring. Add `--compare-cpu`, `--screenshot card.png`, `--jsonl rows.jsonl`, or `--install-fast PATH` to save a persistent accelerated binary. `swirltran bench archetypes` and `swirltran swirlmark --all` print a host model card for those seven kernels plus an FMA microkernel. `swirltran bench mhd3d` times a small 3D Flux-CT blast and prints `div_rel`. The Gorgon Halo rows above stay the published machine results.

The [gallery scorecard](docs/gallery.md) shows a real six-tier GPU offload run with its in-binary CPU single-core speedup on AMD Ryzen AI Max+ PRO 495 + Radeon 8065S (`gfx1151`). Compiler flags, clock speed and competing work affect the score. See [CPU measurements](docs/benchmarks.md), [GPU estimates and measurements](docs/gpu-results.md) and [coarrays](docs/coarray-results.md).

[Compare the ocean lighting](docs/ocean-light.md) at the same clock time.
In v2.8.1, [a red horizon test](docs/ocean-light.md#diffuse-light-from-the-interpolated-sky)
shows how the sky just above the water lights foam even when the sun is hidden.
On balanced and higher settings, a marine cloud crossing the sun also
dims its glitter path, foam highlights and light through the wave crests.

## The language rule

> Standard Fortran 2018 only. No C, no OpenMP, no libraries. Optional extras live in one module, off by default.

Enforced permanently by `test/check_hygiene.f90` across Linux (`GCC 16.2` + `LLVM Flang 22.1`), macOS arm64, and Windows x86_64 CI (default, strict `-std=f2018 -pedantic`, and debug FPE/sNaN traps). Zero network calls and zero telemetry in Fortran.

## Docs & License

- [docs/cloud-watching.md](docs/cloud-watching.md) | [docs/earth.md](docs/earth.md) | [docs/studio.md](docs/studio.md) | [docs/gallery.md](docs/gallery.md) | [docs/display-optics.md](docs/display-optics.md) | [docs/datasets.md](docs/datasets.md) | [docs/scene-pack.md](docs/scene-pack.md)
- [docs/benchmarks.md](docs/benchmarks.md) | [docs/gpu-results.md](docs/gpu-results.md) | [docs/users-guide.md](docs/users-guide.md) | [docs/embedding-and-vision.md](docs/embedding-and-vision.md) | [docs/architecture.md](docs/architecture.md) | [docs/math.md](docs/math.md)
- [CHANGELOG.md](CHANGELOG.md) | [ROADMAP.md](ROADMAP.md) | [CITATION.cff](CITATION.cff) | [docs/packaging.md](docs/packaging.md) | [docs/research.md](docs/research.md) | [docs/heritage.md](docs/heritage.md) | [skills/swirltran-data-lab/SKILL.md](skills/swirltran-data-lab/SKILL.md)
- **License:** Apache License 2.0 ([LICENSE](LICENSE)).
