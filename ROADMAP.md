# Roadmap

**On `main` (post-v2.8.1)** couples horizon silhouettes, rippled mountain and
headland reflections, Tropical Lagoon diffuse fill, and transmission-weighted
directional aerial perspective across `sky`, `ocean`, and `nightsky` on
balanced and higher tiers (`> 24` steps), keeping low/potato tiers unchanged
([docs/ocean-light.md](docs/ocean-light.md#horizon-silhouettes-reflections-and-aerial-perspective),
refs [#141](https://github.com/pueo-labs/swirltran/issues/141)).

**v2.8.1** integrates diffuse light from the interpolated sky, including the
first band above the horizon. [Native tests and matched frames](docs/ocean-light.md#diffuse-light-from-the-interpolated-sky)
measure the effect on foam and fjord lighting.

**v2.8.0** brought all three ambient nature worlds (`ocean`, `sky`, and `nightsky`)
onto one bounded stack-allocated directional light-field module
(`src/core/swirltran_light_field.f90`, 12.1 KiB, zero heap allocations) on
balanced and higher tiers while the two lowest tiers (`<= 24` steps) retain
their original fast path. In the [paired CPU trial](docs/ocean-light.md),
driving `ocean` from `sky`'s 48 by 12 volumetric directional cache via the
optional `ext_light` interface adds 1.06 to 1.31 ms/frame (~6% to 7% at 160 by
90, 36 steps) with exact grazing horizon continuity (`0.00E+00`), so `ocean`
keeps its zero-setup marine cloud table by default while supporting coupled
`sky -> ocean` lighting on demand. In `nightsky`, replacing per-pixel fjord
water aurora raymarching with the shared 48 by 12 aurora-and-moonlight cache
keeps the 28-step default at 30.89 ms mean / 32.27 ms p95 (vs 30.77 ms / 35.64
ms at 24 uncoupled steps). Live terminal frame pacing remains tracked in
[#141](https://github.com/pueo-labs/swirltran/issues/141).

**v2.6.0** completes Wave 96 across 56 pure-Fortran test suites: full **Cloud Watching** expansion (`src/core/swirltran_sky.f90`, Suite #53 `check_sky`: 7 WMO cloud families including stationary orographic lee-wave *Altocumulus lenticularis*, *Altocumulus mackerel*, *Cirrus uncinus*, and towering *Cumulonimbus incus* thunderheads with anvils; 5 landscapes from *Pacific Coast* to *Alpine Ridge*, *Green Meadow*, *Tropical Lagoon*, and *Open Desert*; moving 2D cloud shadows; near-field overhead detail; wind/cloud-racing `w` key & `cloudrace` alias), two new sister ambient nature worlds expanding Studio and `swirltran vibe` to 29 acts (**Act XXVIII `swirltran nightsky`** Northern Lights & Milky Way over a mirror fjord, `src/core/swirltran_nightsky.f90`, Suite #54 `check_nightsky`; **Act XXIX `swirltran ocean`** 8-train dispersive deep-water ocean swells with backlit emerald crests and sea-foam lace, `src/core/swirltran_ocean.f90`, Suite #55 `check_ocean`), and **100% pure-Fortran generative ambient music** (`src/core/swirltran_audio.f90`, Suite #56 `check_audio`: 44.1 kHz 16-bit stereo RIFF/WAVE modal synth with pink-noise breeze/surf & Schroeder reverb, toggled live via `x` / `--sound` or exported offline via `swirltran soundtrack`).

**v2.5.0** completes Waves 90 through 95 across 53 pure-Fortran test suites: ground-level coastal **Cloud Watching** (`swirltran sky` / `swirltran cloudwatch`, Act XXVII, `src/core/swirltran_sky.f90`, Suite #53 `check_sky`, [docs/cloud-watching.md](docs/cloud-watching.md)) with deterministic baked `32^3` 3D Perlin-Worley cauliflower LUTs, curved planetary cloud shell, 3 WMO-inspired cloud families, 5 times of day, Fresnel ocean horizon, and bit-exact playback-speed determinism; pure-Fortran zero-fork async live terminal resize (`EV_RESIZE` via `CSI 14 t` + `Ctrl-L` refit); **Bloom-Before-Upscale** HDR acceleration; full-window Sixel lock with zero-ghost opaque RLE compression (`v2.4.3`); adaptive potato-to-4K/HPC performance governor (`src/core/swirltran_perf.f90`, Suite #52 `check_perf`, `--quality`, multi-core `do concurrent` visual builds, `v2.4.2`); and full-window HD Sixel/Kitty auto-probing, HDR bloom + ACES, Relativistic Schwarzschild Black Hole, Gray-Scott Coral, and 27-world optical cross-dissolve `swirltran vibe [earth|cosmos|calm]` (`v2.4.1`).

**v2.4.0** completes Waves 64 through 89 across 51 pure-Fortran test suites: embedded real satellite Earth and global cartography (`src/core/swirltran_earth_geo.f90`: `2880x1440` Natural Earth 1:50m coastlines and 465 lakes + `720x360` SRTM15+ V2.7 bathymetry/topography + NASA Blue Marble Next Generation land albedo + NASA VIIRS Black Marble night lights), Savric (2018) Equal Earth equal-area projection (`--proj equal-earth`), Ertel Potential Vorticity (`--layer pv`), automatic synoptic `H`/`L` pressure-center markers, 2,200 anti-aliased streamlines, real Earth orography in the 2-layer prognostic baroclinic SWE solver, scientific colorbars on Earth captures, automatic Natural Earth 1:50m coastlines on operational GRIB2/HRRR Lambert Conformal `--figure` plots, 3D volumetric Blinn-Phong + Fresnel shading for 3D MHD/Euler, **`swirltran vibe` / `swirltran screensaver`** (zen full-bleed 21-world multi-hour ambient shop screensaver), and upgraded full-resolution click-through animated GIFs; native pure-Fortran GRIB2 decoding (Templates `3.0` lat-lon, `3.30` Lambert Conformal for NOAA HRRR 3 km CONUS, `5.0`/`5.2`/`5.3`/`5.42` CCSDS, global `0..360` alignment, multi-step stacking, WMO Table 1.4 provenance, and zero-API-key Byte-Range adapters for GFS, HRRR, IFS, and AIFS); 2nd-order MUSCL-CT 3D MHD with volumetric raymarching (`mhd3d`/`fluxrope3d`/`mhdblast3d`, `11.7x` lower L2 error, `div(B) ~ 1.5e-15`); vectorized single-side compact HLLC/HLLE kernels (`48.31` / `21.79 MCUPS` Euler, `10.45 MCUPS` 1st-order / `5.72 MCUPS` 2nd-order `real64` 3D MHD, 11-point SIMD roofline); vectorized spherical SWE with paired complex polar FFTs (`2.89x` faster baroclinic Earth) and direct 250/850 hPa GRIB2 prognostic initialization; 18-family `verify order` convergence suite; and multi-lead `verify --all-frames --figure` forecast skill scorecards.

**v2.3.0** completes Waves 59 through 63. Hold a [3D view](docs/studio.md#hold-the-vortex-rings), follow the [night watch](docs/night-watch.md), test a [traveling magnetic wave](docs/math/oblique-wave.md), compare [Euler kernels](docs/euler-results.md) and audit an [installed comparison](docs/data-qualification.md). The application remains offline standard Fortran 2018. See the [changelog](CHANGELOG.md) for file and terminal fixes.

**v2.1.0** completes Waves 51 through 53 across 46 pure-Fortran test suites: 2-Layer Coupled Baroclinic Spherical Shallow-Water Dynamical Core (`sphere_swe2_t` in `src/core/swirltran_sphere_swe.f90`, exact thermal-wind balance `dM/M = 1.67E-16`, `dE/E = 2.17E-16`, Phillips 1954 baroclinic cyclogenesis & warm/cold fronts via `earth --prognostic baroclinic`); True 3D Compressible Euler Finite-Volume Solver (`src/core/swirltran_euler3d.f90`, Kernel K24, Suite #46 `check_euler3d`, 3D Toro HLLC + MUSCL + SSP-RK2, 3D Sedov-Taylor `t^(2/5)` blast & Mach-2.4 shock-sphere volumetric Schlieren cutaway raymarching via `blast3d`/`bubble3d`, `--export-vtk`, and 7th GPU-offloadable PDE archetype `bench euler3d` reaching **`283.2 MCUPS` / `320.1 FPS` / `67.8x` vs 1T / `70.9% BW`** on AMD `gfx1151` GPU); pure-Fortran 3D VTK multi-slice & `VECTORS` reader enabling end-to-end 3D volume exploration (`blast3d --export-vtk vol.vtk && explore vol.vtk`); and persistent multi-core/GPU fast binary installation via `tools/swirlmark.sh --install-fast PATH`. Wave 55 adds `explore --3d` volumetric raymarching, pure-Fortran publication figures (`swirltran_plot`, Suite #47), Studio Acts XVII-XVIII, and `quad --quad-mode 3d` across 47 test suites. The default build remains offline standard Fortran 2018 with zero external dependencies. [Release history](CHANGELOG.md) and [verification limits](docs/math/verification.md) give the scope of the results.

**v2.2.0** completes Waves 56 through 58 across 49 pure-Fortran test suites: a 250 hPa and 850 hPa sibling wind pack with `sphere_swe2_init_from_two_levels`, geophysical `regrid`, `clim`, `verify`, `ensemble`, and `diff --regrid`, `swirltran doctor`, the host scorecard `bench archetypes` and `swirlmark --all` (`bench all` remains the MAC and LBM sweep), a one-image coarray Euler smoke outside the default build, and 3D Flux-CT MHD (`swirltran_mhd3d`, Kernel K25, Suite #48 `check_mhd3d`, `div_rel < 1e-14`).

Numbers marked *target* are starting points to be revisited once measured. The reasoning behind them is in [docs/research.md](docs/research.md). Module boundaries, Fortran 2018 code quality rules, and toolchain setup are in [docs/architecture.md](docs/architecture.md). The mathematics of every kernel (equations, discrete operators, boundary conditions, stability analysis, test oracles and tolerances, GPU fit) is in [docs/math.md](docs/math.md), with its kernel-to-wave table.

## Wave overview

| Wave | Focus | Issues | Primary platform |
|---|---|---|---|
| 0 | Skeleton, initial ANSI palette, CI (done) | - | Linux / Windows |
| 1 | Terminal renderer, perceptual palette, strict f2018 enforcement, keyboard spike, 4-terminal 60s proof (done) | #4, #5, #6, #9 | Linux / macOS / Windows |
| 2 | 2D MAC smoke solver, exact + SOR projection, offline scene-pack core (done) | #7, #12 (core) | Linux / Windows (headless core) |
| 3 | Benchmark harness (explicit loops, whole-array, `do concurrent`, FFT-DCT & MG, coarray & GPU checks) (done) | #8, #10, #14 | Linux (multi-compiler / GPU) |
| 4 | Dry convection (canonical conduction, exact discrete `Ra_c^h` onset, `--preset thermal`) (done) | #12 (`thermal`), #26 | Linux / Windows |
| 5 | Moisture and clouds (saturation adjustment, water budget, diurnal cycle) (done) | - | Linux / Windows |
| 6 | Second solver: D2Q9 + D2Q5 lattice Boltzmann (done) | - | Linux / Windows |
| 7 | Coarrays, interactive controls, presets (`karman`, `cyclone`), Puget Sound replay, release (done) | #10, #12, #13 | Linux / macOS |
| 8 | Apple Silicon macOS CI + BSD PTY contract + `src/core/` seam gate (done) | #4 | Linux / macOS |
| 9 | `--scale` presets, `--art` gallery, `--bench-all`, uniform interactive keys (done) | - | Linux / macOS |
| 10 | Honest observed KATX radar replay, fixed physical scale, `provenance.nml`, cell query (done) | #36 | Linux / macOS |
| 11 | Museum-grade CRT `--art` polish (endless loop, smoothstep fade, P39 LBM, 3-way placard) (done) | - | Linux / macOS |
| 12 | Deep solver bug-hunt, security hardening, pure-Fortran FIPS 180-4 SHA-256, all 8 generators (done) | - | Linux / macOS |
| 13 | Kelvin-Helmholtz billows (Miles-Howard), Fujiwhara merger, 8-act gallery, `v`/`s` keys (done) | - | Linux / macOS |
| 14 | Rotating shallow-water (Sadourny C-grid), Ghia 1982 `Re=100` cavity, native Windows CI (done) | - | Linux / macOS / Windows |
| 15 | Pure-Fortran SGR 1006 mouse stirring, live `m` views, `1`-`9` act keys, `--list`, pure-Fortran APNG (done) | - | Linux / macOS / Windows |
| 16 | Pure-Fortran ESRI `.asc` ingest, Marshall-Palmer radar analytics, tsunami shoaling, Ghia `Re=400`, `--verify-png` (done) | - | Linux / macOS / Windows |
| 17 | Zero-Ruby repo polish, `.gitattributes`, pure-Fortran/sh CI checks, Windows release `.zip`, `CITATION.cff`, doc sync (done) | #41 (prep) | Linux / macOS / Windows |
| 18 | Real-terrain `--terrain .asc` flow, pure-Fortran APNG gallery capture, LLVM Flang 22.1.8 2nd-compiler CI, 4-terminal 60s renderer proof (#5), doc & README refresh (done) | #5 (closed), #41 (prep) | Linux (GCC + Flang) / macOS / Windows |
| 19 | Gulf Stream double-gyre (Stommel 1948 WBC), RK2 Lagrangian drifters (`p=2.00`), embedding guide, PhD audit (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 20 | NOAA HURDAT2 cyclone lab (Patricia/Katrina/Andrew), NDBC ocean buoy wave power, Mars MOLA canyon, mouse stirring (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 21 | 3-line Fortran embedding API (`swirltran_viz`/`swirltran_live`), Rayleigh-Taylor plumes (Chandrasekhar 1961), HiDPI scaling, live-motion README (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 22 | Jupiter Rhines zonal jets & Great Red Spot, NOAA SWPC space weather & aurora (`--solar`), 12-act adaptive OLED/CRT gallery, 3-round security/UX hardening (done) | #41 (prep) | Linux (GCC + Flang) / macOS / Windows |
| 23 | 2026+ Pure-Fortran TUI Studio (`swirltran_tui`), floating Command Palette (`Tab`), zero-flag 1-word CLI (`swirltran play`, `jupiter`, `hurdat2`), 2026 terminal auto-detection & real terminal auto-fit (`v0.10.0`) (done) | #41 (prep) | Linux (GCC + Flang) / macOS / Windows |
| 24 | Unified 2026+ TUI across all 12 standalone/specialized solvers, live `r` reset & `[`/`]` FPS speed, pure-Fortran Studio TUI showcase PNG (`swirltran-studio-tui.png`), and `v1.0.0` release (done) | #41 (`v1.0.0`) | Linux (GCC + Flang) / macOS / Windows |
| 25 | Rectangular MAC reflection and signed curl, shallow-water repair volume and geostrophic residual (done) | #64, #65, #66 | Linux / macOS / Windows |
| 26 | Modeled snapshot provenance, geographic rendering, independent wave transport, import safety, APNG and executable coverage (done) | #63, #68, #69, #70, #71, #72 | Linux / macOS / Windows |
| 27 | Replay accuracy, import validation, capture conflicts, streaming PNG verification and documentation checks (done) | #74 | Linux / macOS / Windows |
| 28 | One-command installers, `swirlmark` naming, and full-size animated README GIF gallery (done) | - | Linux / macOS / Windows |
| 29 | Low-CPU `--eco` pacing, SSH bandwidth governor, diffed RGB renderer, OKLab optics, pure-Fortran DEFLATE PNG & delta GIF (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 30 | Pure-Fortran Kitty/Sixel/Sextant/Braille graphics, animated LIC, contours, 2.5D relief, 8-vertex particle ribbons, 3D Earth sun glint & city lights (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 31 | Pure-Fortran NetCDF-3/VTK/raw interop, 5-smooth FFT, scientific CLI (`info`/`stats`/`diff`/`slice`/`spectrum`/`export`), `--watch`, `swirl_save_diff_png`, `fit_terminal` (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 32 | 5-smooth O(N log N) spectral solvers, `MAX_GRID_DIM=4096`, preallocated MG & forcing, production SIMD/GPU-ready LBM, pure 2D `do concurrent` bench, 2D-tile coarray LBM (`v1.5.0`) (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 33 | 3D Blue Marble Earth biomes & hillshading, real Open-Meteo global weather + NOAA HURDAT2 Katrina/Patricia/Andrew, Cahn-Hilliard Lava Lamp, Mountain-Valley Diamond Tiling (`8134` CPU MC / `7290` AMD GPU SwirlMark) (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 34 | True 3D D3Q19 Lattice Boltzmann fluid solver + pure-Fortran Beer-Lambert volumetric raymarcher (`swirltran 3d`, Studio Act XIV, `bench 3d` at `852 MLUPS` / `3251 FPS` on AMD GPU `gfx1151`, `check_3d` #41) (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 35 | Audusse (2004) well-balanced wetting/drying shoreline & coastal tsunami run-up finite-volume solver (`swirltran runup`, `scenarios/runup.nml`, `check_shoreline` #42: lake-at-rest `1.11e-16`, Ritter, Thacker 1981, Cascadia `.asc`) (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 36 | Multi-frame 24h animated Open-Meteo global weather loops (`--hours 24`), zero-API-key USGS earthquakes & NASA EONET volcano/storm adapters (`--events`), and prognostic RK2 spherical barotropic transport (`ratio = 3.98`) (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 37 | Cache-aware bit-exact pure-scalar `W = 2` VGPR-wavefront GPU MAC (`760.6 MCUPS` / `91.7 FPS` at 4K, **`7639`** AMD GPU SwirlMark), Kitty in-place animation frames (`a=f`/`a=a`), compact/persistent Sixel palettes, modular `app/` CLI (`swirltran_cli_util`, `swirltran_data_cli`, `swirltran_noaa_cli`), and `v1.6.0` release (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 38 | Deep numerical bug-hunt across 6 solvers (RK4 barotropic, dateline HURDAT2, 3D plume momentum, North-up shoreline, moisture, direct-Laplacian lava), 5-smooth O(N log N) DST-I gyre, CF-1.8 4D NetCDF-3 (`--level N`), and upgraded `tools/swirltran_fetch.py` (`--upper-air`, `open-meteo-marine`) (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 39 | Row-Bundled Padded SoA 2D/3D LBM (`1130 MLUPS` `128^3` / `1055 MLUPS` `192^3` 3D GPU; `6652 MLUPS` `Ref 512` CPU) and occupancy-tuned bit-exact `W = 2` VGPR-wavefront GPU MAC (`16,557` CPU 16C / `12,587` AMD GPU / `2,904` CPU 1T SwirlMark on Gorgon Halo `gfx1151`) (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 40 | 2D Compressible Euler shock-capturing gas dynamics (`swirltran_euler`: MUSCL-HLLC, Hu-Adams-Shu positivity, SSP-RK2, Optical Schlieren, Studio Act XV, `scenarios/euler.nml`, `check_euler` #43: Sod, Shu `p=2.39/2.64`, Sedov, Mach-3 bow shock) (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 41 | 24-bit multi-material RGB renderers (`3d`, `runup`, `lava`) + `apng_add_rgb_frame`, 5 Blue Marble Earth lighting upgrades + zoom & click-to-inspect probe, live animated LIC (`--lic`, `l`/`c`/`e`) with unified TUI chrome, refreshed media PNGs/GIFs, and `v1.7.0` release (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 42 | Deep bug-hunt & zero-churn RGB renderers, Studio Acts XIII-XV 24-bit RGB + inline `--gfx`, multi-variable NetCDF-3 & strict VTK, Data Lab v2 (`--csv`, `--all-frames` diff, `--probe-latlon --all-fields`, Hovmoller PNG, `--window hann`, `open --lic`) (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 43 | 2.5D Compressible Ideal/Resistive MHD with staggered Flux-CT Constrained Transport (`swirltran_mhd`, `div_h(B)_rel < 1e-14`, Orszag-Tang/Harris+SWPC/Brio-Wu/Alfven, Studio Act XVI, `scenarios/mhd.nml`, `check_mhd` #44) (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 44 | 1-array bit-exact AA-pattern 2D & 3D D3Q19 LBM (`23,275` CPU 16C / `13,401` AMD GPU SwirlMark; `812` CPU / `1068 MLUPS` GPU `128^3` at half memory), odd-128B row-bundled GPU MAC (`113 FPS` 4K), and flat-array GPU Euler bench (`784 MCUPS` / `2991 FPS` on `gfx1151`) (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 45 | Earth Viewer v2 (UTC solar terminator, mid-ocean ridges/trenches, city corridors, 960 wind ribbons, spherical LIC, CLI camera & cached HiDPI), 3D tetrahedral raymarcher v2 + cutaway + Taylor-Green (`tg3d`), Flagship 24-bit RGB Quad Wall, and `v1.8.0` release (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 46 | Scientific Data Lab `--contract v1` (`inspect -> compare -> show` receipts, metadata refusal exit codes `0..5`, NetCDF JSON inventory, no-clobber guard, `scenarios/compare_fixtures/`, `skills/swirltran-data-lab/SKILL.md`) & modular `app/swirltran_bench_cli.f90` (done) | #91 | Linux (GCC + Flang) / macOS / Windows |
| 47 | 3D Smagorinsky LES (`--les`), Q-criterion isosurfaces (`--qcrit`) & 3D VTK export (`--export-vtk`); 5th-order WENO5-Z + SSP-RK3 (`--order 5`, Shu-Osher, `p=4.37`); 2D Helmholtz-Hodge (`helmholtz`), Snapshot POD/EOF (`pod`, zero LAPACK), & Fortran sequential binary reader (`--fortran-seq`) (done) | - | Linux (GCC + Flang + AMD) / macOS / Windows |
| 48 | Global Prognostic Spherical Shallow-Water Atmosphere (`swirltran_sphere_swe`, Kernel K23, Suite #45 `check_sphere_swe`, Williamson Cases 2/5/6 + Galewsky 2004 barotropic jet + Open-Meteo prognostic init via `earth --prognostic`) (done) | - | Linux (GCC + Flang + AMD) / macOS / Windows |
| 49 | Interactive BYOD Data Explorer (`explore`), pure-Fortran in-dataset hotspot/threshold/bbox search (`find`), derived physics (`--derived`), robust 2-98% clipping, ASCII Scientific Scope (`--scope`), and zero-API-key `tools/swirltran_fetch.py search|latest|scan` (done) | - | Linux (GCC + Flang + AMD) / macOS / Windows |
| 50 | 6-archetype Roofline CPU+GPU `do concurrent` suite (`bench mhd` `328.5 MCUPS` / `1,253 FPS` & `bench fft` `48.89 GFLOP/s` / `466 FPS` on AMD `gfx1151`), `example/embed_3d_raymarch.f90`, prognostic SWE hero PNG, and `v2.0.0` release (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 51 | 2-Layer Coupled Baroclinic Spherical Shallow-Water Dynamical Core (`sphere_swe2_t`, exact thermal-wind balance `< 2.2e-16`, Phillips 1954 cyclogenesis & warm/cold fronts via `earth --prognostic baroclinic`, `docs/media/swirltran-earth-baroclinic.png`) (done) | - | Linux (GCC + Flang + AMD) / macOS / Windows |
| 52 | True 3D Compressible Euler Finite-Volume Solver (`swirltran_euler3d`, Kernel K24, Suite #46 `check_euler3d`: 3D Toro HLLC + MUSCL + SSP-RK2, 3D Sedov-Taylor `t^(2/5)` blast & Mach-2.4 shock-sphere raymarcher, `--export-vtk`, and 7th GPU archetype `bench euler3d` at `283.2 MCUPS` / `320 FPS` / `67.8x` vs 1T on AMD `gfx1151`) (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 53 | Pure-Fortran 3D VTK multi-slice & `VECTORS` reader (`explore`/`find`/`helmholtz` on 3D VTK volumes), `tools/swirlmark.sh --install-fast` persistent multi-core/GPU binary builder, 7-archetype Gorgon Halo scorecard refresh, and `v2.1.0` release (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 54 | Deep bug-hunt, zero-IEEE-exception hardening (`amdflang` CPU/GPU), interactive/CLI/VTK/explore fixes, TUI help parity, and full docs & roadmap overhaul (done) | - | Linux (GCC + Flang + AMD GPU) / macOS / Windows |
| 55 | Interactive 3D volumetric BYOD explorer (`explore --3d`, 4D NetCDF level scrub), pure-Fortran scientific plotting (`swirltran_plot.f90`, Suite #47), Studio Acts XVII-XVIII, `quad --quad-mode 3d`, and `app/swirltran_studio_cli.f90` (done) | - | Linux / macOS / Windows |
| 56 | Real 250+850 hPa sibling pack, `sphere_swe2_init_from_two_levels`, `regrid`, `clim`, `verify`, `ensemble`, and `diff --regrid` (done) | - | Linux / macOS / Windows |
| 57 | Host scorecard (`bench archetypes`, `swirlmark --all`), `swirltran doctor`, one-image coarray Euler smoke, and `v2.2.0` release (done) | #41 (prep) | Linux / macOS / Windows |
| 58 | 3D Flux-CT MHD (`swirltran_mhd3d`, Kernel K25, Suite #48, `div_rel < 1e-14`, `bench mhd3d`) (done) | - | Linux / macOS / Windows |
| 59 | Frozen ring views, rotation and strain tests, CLI and file safeguards | #109, #110, #111, #115 | POSIX live keys, portable Fortran example |
| 60 | Oblique circularly polarized magnetic wave, four grids and a negative control | #112 | Portable Fortran |
| 61 | Independent Euler planes, ordered flux accumulation and whole-state comparison | #114 | Serial and threaded Flang |
| 62 | Optional Euler face fluxes and corrected GPU neighbor indexing | #113 | CPU and NVIDIA GPU measurements |
| 63 | Installed Data Lab host trace and v2.3.0 distribution checks | #91, #41 (prep) | Windows host and three release platforms |
| 64 | `bench mhd3d` median/steps/reps fix and `bench archetypes` in-register FMA peak roofline ceilings (done) | #123, #124 | Linux / macOS / Windows |
| 65 | Observed-order verification suite (`swirltran_order`, Suite #50 `check_order`, `verify order`), tightened 3D Sod L1 gate, 3D oblique linear waves (done) | #120 | Linux (GCC + Flang) / macOS / Windows |
| 66 | Pencil-batched branch-free SIMD HLLC/HLLE kernels (`euler3d-pencil`, `euler-pencil`, `mhd-pencil`, `4.7x-6.3x` Euler / `2.4x-2.7x` MHD) and GCC/Flang CI vectorizer gates (done) | #119 | Linux (GCC + Flang) / macOS / Windows |
| 67 | 1D IGR vs branch-free HLLC evaluation probe (`experiments/euler/igr_1d_probe.f90`, measured No-Go recorded in `docs/euler-results.md`) (done) | #122 | Linux (GCC + Flang) |
| 68 | Pure-Fortran GRIB2 reader (`swirltran_grib2`, Suite #51 `check_grib2`: T3.0, T5.0/5.2/5.3 GFS, T5.42 ECMWF CCSDS, Section 6 bitmaps) and Data Lab integration (done) | #121 | Linux (GCC + Flang) / macOS / Windows |
| 69 | GRIB2 adversarial security hardening (`int64` descriptor/group guards, non-finite `ref_val`, CCSDS delta bounds) and full 51-suite cross-compiler verification (done) | #121, #118 | Linux (GCC + Flang) / macOS / Windows |
| 70 | Dual-compiler 51-suite verification, live GFS/ECMWF ecCodes cross-checks, and PR #130 merge to `main` (done) | #118-#124 | Linux (GCC + Flang) / macOS / Windows |
| 71 | Global `0..360` GRIB2 longitude alignment (`[-180, +179.75]`), multi-step forecast stacking, contract v1 GRIB2 units, and 4096-dim universal `regrid`/`clim`/`verify`/`ensemble` CLI (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 72 | Roofline card visual layout polish (decade ticks, anti-overlap dot/label placement, leader lines) and WMO Code Table 1.4 GRIB2 provenance in `--contract v1` (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 73 | Single-side compact branch-free Toro HLLC across 2D/3D Euler (`48.31` / `21.79 MCUPS` GCC 16, `38.20` / `18.07 MCUPS` Flang 22, interactive 3D `2.45x`, deduplicated WENO5-Z) (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 74 | Vectorized interactive 2.5D/3D Flux-CT MHD (`mhd3d` `2.88 -> 10.45 MCUPS`, `3.63x`; `mhd` `1317 -> 858 ms` GCC / `701 ms` Flang) and 11-point SIMD roofline scorecard (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 75 | Zero-API-key HTTP Byte-Range GRIB2 adapters (`noaa-gfs-grib2`, `ecmwf-ifs-grib2`, `ecmwf-aifs-grib2`), WMO Table 1.4 ML codes `10`/`11`, native Earth GRIB2 winds, and geolab `--json` (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 76 | Expand `swirltran verify order` from 12 to 18 solver families (`advect`, `pressure`, `convect`, `shoreline`, `lbm3d`, `sphere_swe2`) and fix RFC 8259 JSON floats (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 77 | Round 2 HTTPS-only / SSRF redirect hardening in `tools/swirltran_fetch.py` and full documentation refresh across Waves 71-77 (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 79 | 2nd-order MUSCL-CT 3D MHD (`11.7x` lower L2 error, `p = 2.05 / 1.69`, `div(B) ~ 1.5e-15`), Beer-Lambert volumetric raymarcher (`mhd3d_render_rgb`), and `mhd3d`/`fluxrope3d`/`mhdblast3d` CLI + `--export-vtk` (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 80 | Vectorized 1-/2-layer spherical SWE kernels and exact 2-row complex polar FFT packing (`baroclinic` `2.89x`, `galewsky` `1.85x`, identical diagnostics on GCC 16 and Flang 22) (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 81 | GRIB2 Template `3.30` Lambert Conformal (NOAA HRRR 3 km CONUS, 6-digit exact vs `ecCodes 2.34.1`), `noaa-hrrr-grib2` Byte-Range adapter, and direct 250/850 hPa GRIB2 baroclinic Earth init (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 82 | Multi-lead NWP verification (`verify --all-frames` text/JSON) and pure-Fortran dual-panel skill scorecard PNG (`plot_verify_skill_png`, ACC + 0.60 skill line + RMSE/Bias) (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 83 | `--profile strict` `-O2` CI speedup (zero warnings across 126 files), 51-suite `--profile debug` verification, CLI help parity, and Round 3 security/bug audit (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 84-86 | Transparent-delta GIF89a + 24-bit RGB quantizer (`swirltran_gif`), MHD3D SIMD + raymarcher speedup, crisp `512x320`/`576x360` -> `1024x640`/`1152x720` animated README GIFs (3D MHD, 3D Euler, Baroclinic Earth), live HRRR radar & scorecards (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 87 | Real Natural Earth 1:50m (`2880x1440`) coastlines + 465 lakes & SRTM15+ V2.7 (`720x360`) relief (`swirltran_earth_geo`), Savric (2018) Equal Earth projection (`--proj equal-earth`), real-orography 2-layer SWE, and anti-aliased synoptic isobars (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 88 | NASA Blue Marble Next Generation land albedo + VIIRS Black Marble night lights, Ertel PV (`--layer pv`), synoptic `H`/`L` markers, 2,200 anti-aliased streamlines, Earth colorbars, auto Natural Earth coastlines on HRRR/GRIB2 figures, and 3D Blinn-Phong + Fresnel shading (done) | - | Linux (GCC + Flang) / macOS / Windows |
| 89 | Zen full-bleed `swirltran vibe` / `swirltran screensaver` ambient mode (21 curated worlds, shuffled non-repeating multi-hour deck, slow smoothstep fades, gentle pulsing) and `v2.4.0` release (done) | #41 (`v2.4.0`) | Linux (GCC + Flang) / macOS / Windows |

The renderer stays a thin client of reusable headless Fortran solver and scene-replay modules throughout, so every wave can be verified headlessly without a terminal.

## Wave 0: skeleton (done)

- fpm project builds, no dependencies.
- ANSI module with the phosphor palette (green and amber), truecolor and 256-color output, plain fallback, `NO_COLOR` honored.
- A test pattern program and unit checks run by `fpm test`.
- CI runs `fpm build`, `fpm test` and `fpm run`.

**Exit:** `fpm build && fpm test && fpm run` succeeds on a clean checkout and in CI.

## Wave 1: terminal and renderer (done)

The terminal is a throughput limit as often as the solver is, so it is built and measured first. Issues: #4 (keyboard test), #5 (renderer), #6 (language-rule enforcement), #9 (palette).

Implemented and verified in CI (GCC 16.2.0, fpm 0.14.0, Linux x86_64):
- Pure-Fortran core modules (`src/core/`): `swirltran_kinds`, `swirltran_status`, `swirltran_rng` (xoshiro128** in `int64` matching all 16 reference vectors + order-independent counter hash), `swirltran_palette` (2021 OKLab matrices, chroma-bisection gamut mapping, 6 themes, `max_jnd = 0.0049 <= 0.02`, corrected xterm `[0, 95, 135, 175, 215, 255]` cube mapping, NaN/Inf guards).
- Terminal client (`src/term/`): `swirltran_ansi` (`E2 96 80` half-block self-test, DEC 2026 sync, precomputed SGR LUT), `swirltran_render` (preallocated frame buffer, solid-cell space elision, run-length elision, cost-aware cursor jumps, diff verification against a virtual reference canvas, hysteresis, sanitized HUD), `swirltran_plain` (zero-ESC append-only screen-reader text mode), `swirltran_tty` (isolated `stty -g` save/restore with strict path and `stty -g` allowlists).
- Strict `-std=f2018 -pedantic -Wall -Wextra -Wimplicit-interface` (`--profile strict`), runtime debug traps (`--profile debug`), opt-in `--profile extras` stub (`src/extras/swirltran_extras.F90`), pure-Fortran source-hygiene gate (`test/check_hygiene.f90`), and security checks (`test/check_security.f90`).
- Real Linux PTY verification of `experiments/keyboard/test_keyboard.f90` committed in [docs/keyboard-results.md](docs/keyboard-results.md) (exact `termios` restoration via `stty -g`, `/dev/tty` stream poll, `'q'` = 113, Ctrl-C = 3, `CSI 18 t` = 11/11 bytes).
- Measured 60-frame 160x96 swirl demo in CI (piped, GCC 16.2.0, `hysteresis = 4`, `quant_step = 3`): `field_gen_ms` p50 = 2.72 ms, `frame_build_ms` p50 = 0.52 ms / p99 = 0.56 ms, initial full paint `frame1_bytes` = 137.6 KB, steady-state frames `2..60` mean = 49.7 KB/frame (p50 = 50.6 KB, p99 = 57.2 KB; `check_renderer` frames `31..60` mean = 49.8 KB/frame), `pacing_cpu` = 100.0% (confirming busy-wait `system_clock` cost).

- Measured 60-second 160x96 swirl runs across **4 real terminals** (`tmux 3.5a`, graphical `XTerm(398)` under Xvfb, `GNU Screen 4.09.01`, and a deliberately slow `115,200 bps` serial PTY) plus 300 KB single-write 0-newline verification on both **GCC 16.2.0** and **LLVM Flang 22.1.8**, recorded verbatim in [docs/renderer-results.md](docs/renderer-results.md) (closing Issue #5).

## Wave 2: smoke (done)

Issue: #7 (closed with measured CI evidence; full tables in [docs/wave2-validation.md](docs/wave2-validation.md)).

Implemented and verified in CI (GCC 16.2.0, `fpm 0.14.0`, default + `--profile strict` + `--profile debug` + `-O3`):
- Staggered MAC operators and exact adjoint `D`/`G` (`src/core/swirltran_grid.f90`), fixed-tree `real64` pairwise reductions and canonicalized `-0.0` raw IEEE bit checksums (`src/core/swirltran_reduce.f90`).
- Interchangeable pressure projection backends (`src/core/swirltran_pressure.f90`): exact `real64`-basis DCT/periodic-DFT matmul, explicit fixed-order loop oracle, and stride-2 red-black SOR with Young's optimal `omega` and odd-periodic rejection.
- Midpoint RK2 semi-Lagrangian bilinear and clamped MacCormack advection (`src/core/swirltran_advect.f90`), auto-substepped FTCS diffusion and vorticity confinement (`src/core/swirltran_forcing.f90`), and the 2D MAC rising smoke plume solver (`src/core/swirltran_smoke.f90`).
- 1957-heritage 80-column plain-text run summary (`src/core/swirltran_summary.f90`) and hardened version 1 offline scene-pack I/O + pure-Fortran synthetic scene generators (`src/core/swirltran_scene.f90`, `src/core/swirltran_scene_gen.f90`).
- Measured CI results: 160x96 projection `div_sf = 1.41e-6` (`<= 1e-5`); 64x64 rotation MacCormack `relL2 = 9.98e-2` / `peak = 0.9419` vs bilinear `3.76e-1` / `0.5325`; 64x64 Taylor-Green `nu_num = 8.35e-4` (MacCormack) vs `2.90e-3` (bilinear); 160x96 `-O3` headless MAC smoke `4.187 ms/step` (239 FPS), `div_sf = 4.50e-6`, deterministic checksum `0xEDDA0F33`; real MAC smoke captures embedded in [README.md](README.md).

## Wave 3: benchmark harness (done)

Issues: #8 (benchmark harness), #10 (early coarray toolchain check), #14 (GPU offload spike). Full measured tables in [docs/benchmarks.md](docs/benchmarks.md), [docs/coarray-results.md](docs/coarray-results.md), and [docs/gpu-results.md](docs/gpu-results.md).

Implemented and verified in CI (GCC 16.2.0, `fpm 0.14.0`, Linux x86_64):
- Fast pressure solvers (`src/core/swirltran_pressure.f90`, Kernel K6b): own pure-Fortran radix-2 FFT + Makhoul DCT-II/IDCT-II (`PRES_FFT_DCT`) and geometric multigrid V(2,2) with red-black Gauss-Seidel and obstacle-mask support (`PRES_MG_V22`), verified against exact DCT and masked obstacles in `test/check_operators.f90`.
- Headless `--bench` and `--bench-sweep` harness (`src/core/swirltran_bench.f90`, `test/check_bench.f90`): times `explicit_loop`, `whole_array`, and `do_concurrent` (Fortran 2018 `local(...)` specifiers) in both `real32` and `real64` with 64-bit `system_clock`, warm-up + 5 reps (median + `[min..max]`), own `real64` triad bandwidth ceiling (`44.25 GB/s`), correctness receipts (`dc_vs_loop(f64) = 0.00E+00`, `f32_vs_f64 = 3.50E-05` at `512x512`), JSONL output (`--jsonl`, verified with `json.loads`), and `-fopt-info-vec` / `-fopt-info-loop` serial-fallback audit (`77.7 MCUPS` `f32` / `46.5 MCUPS` `f64` at `512x512`).
- Early coarray toolchain check (`experiments/coarray/halo_check.f90`, `#10`): confirmed `gcc:latest` ships native `libcaf_shmem`; passed bit-exact 2-image (`10.43 us/exch`, `785.74 MB/s`) and 4-image (`25.55 us/exch`, `320.59 MB/s`) periodic halo exchanges.
- GPU offload spike (`experiments/gpu/dc_offload_spike.f90`, `#14`): verified zero-directive `do concurrent` CPU reference (`89.23 MCUPS`, `0.000E+00` drift); documented gfortran and Apple GPU as unsupported and NVIDIA/AMD/Intel as not tested on CPU-only CI.

## Wave 4: dry convection (done)

Issues: #26 (exact discrete MAC onset `Ra_c^h` oracle, closed), #12 (`--preset thermal` landed).

Implemented and verified in CI (GCC 16.2.0, `fpm 0.14.0`, default + `--profile strict` + `--profile debug` + `--profile release`):
- Boussinesq Rayleigh-Benard solver (`src/core/swirltran_convect.f90`, Kernel K10): evolves perturbation `theta = T - (1 - z)` with Dirichlet top/bottom plates (preserving `T = 1 - z` identically), free-slip insulating side walls, configurable `--ra` and `--pr`, and `--preset thermal` with a stably stratified upper inversion layer.
- Verified in `test/check_convection.f90`: pure conduction motionless (`Nu = 1.0000`); exact discrete `Ra_c^h` matches issue #26 (`681.4804` at `ny=24`, `680.8452` at `48`, `680.6869` at `96`); nonlinear MAC solver growth rates match discrete theory within `2.4%` (`-0.5796 vs -0.5661` subcritical, `+0.5264 vs +0.5393` supercritical) and bisected onset `683.1309` matches `Ra_c^h` within `0.242%`; Shraiman-Siggia Nusselt triad at `Ra = 4000` (`Nu_wall = 3.369`, `Nu_flux = 3.475`, `Nu_diss = 3.392`) agrees within `3.1%` and shrinks spread from `0.172` (`30x18`) to `0.106` (`50x30`); real 160x96 `--preset thermal` capture embedded in [README.md](README.md).

## Wave 5: moisture and clouds (done)

Implemented and verified in CI (GCC 16.2.0, `fpm 0.14.0`, default + `--profile strict` + `--profile debug` + `--profile release`):
- Moist cumulus solver (`src/core/swirltran_moist.f90`, Kernel K11): Bolton (1980) saturation vapour pressure `e_s(T)`, branch-free 4-step exact-derivative Newton saturation adjustment conserving `q_t` and `theta_l`, moist Boussinesq buoyancy with virtual-temperature and liquid-loading terms, resolution-independent physical-depth surface heating and evaporation, optional Kessler warm rain autoconversion and fallout, diurnal heating/entrainment cycle, optical-depth cloud + thermal display mapping (`--demo clouds`), and `docs/media/swirltran-clouds.png` showcase capture.
- Verified in `test/check_moist.f90`: lifted saturated parcel 900 to 500 hPa (`4000 x 10 Pa` steps) gives `T_adj = 265.877 K` vs RK4 ODE `265.819 K` (`max|dT| = 0.0576 K <= 0.1 K`, `q_t` drift `7.81e-17`); single-cell condensation and evaporation conserve `q_t` to `<= 1e-15` and `theta_l` to `<= 1e-11` with `|q_v - q_s| <= 1e-12`; closed-domain `48x32` water budget over 120 s shows relative drift `-4.39e-6` (`-1.32e-4` or `-0.013%` per simulated hour, `div_sf = 7.33e-7`); 600 s diurnal cycle forms real cumulus (`peak_qc = 1.21 g/kg`, `peak_cf = 5.0%`) and clears cleanly (`end_cf = 0.0%`, `cw_ratio = 0.00`).

## Wave 6: second solver (done)

Implemented and verified in CI (GCC 16.2.0, `fpm 0.14.0`, default + `--profile strict` + `--profile debug` + `--profile release`):
- Pull-fused SoA D2Q9 BGK + D2Q5 thermal Lattice Boltzmann solver (`src/core/swirltran_lbm.f90`, Kernel K12) with Guo (2002) body forcing, halfway bounce-back channel/obstacle boundaries, exact mass-conserving free-slip specular walls, and Dirichlet anti-bounce-back temperature plates, exposed via `--demo lbm` and `--bench-sweep --solver both`.
- Verified in `test/check_lbm.f90`: equilibrium moments exact to `<= 1e-14`; periodic mass and momentum conserved to `<= 1e-12`; Taylor-Green viscosity matches `(tau - 0.5)/3` within `0.06-0.09%` across `tau = 0.55, 0.80, 1.20` with error shrinking under refinement; Poiseuille parabolic profile matches to `0.37%` L2 error; Rayleigh-Benard onset on `40x24` (`Ra_LBM = 679.77`) matches exact discrete MAC onset (`Ra_MAC = 681.48`) within **`0.25%`**.
- Measured MAC vs LBM throughput recorded in [docs/benchmarks.md](docs/benchmarks.md) (`116.4 MLUPS` LBM `whole_array` `f32` in cache at `256x256`; `45.5 MLUPS` `do_concurrent` `f64` at `512x512`; 36/36 valid JSONL rows), and default-solver decision (MAC default, LBM second solver) recorded in [docs/research.md](docs/research.md).

## Wave 7: coarrays, interaction, scenarios (done)

Issues: #10 (coarray solver), #12 (named presets + PSCZ offline replay, closed), #13 (distribution, release workflow, Homebrew formula, README showcase).

Implemented and verified in CI (GCC 16.2.0, `fpm 0.14.0`, default + `--profile strict` + `--profile debug` + `--profile release`):
- Named presets and oracles:
  - `--preset karman` (`src/core/swirltran_karman.f90`, `test/check_karman.f90`): no-slip circular cylinder mask (`D_eff = 2h*sqrt(N_s/pi)`), clamped MacCormack, masked geometric multigrid V(2,2); exact zero solid-face velocity, `Re=20` symmetry `4.32e-7` (`div_sf = 9.65e-6`), `Re=100` periodic shedding `St = 0.1737` (`div_sf = 9.90e-6`), verified capture `docs/media/swirltran-karman.png`.
  - `--preset cyclone` (`src/core/swirltran_vorticity.f90`, `test/check_vorticity.f90`): barotropic beta-plane vorticity with Arakawa (1966) Jacobian, exact periodic spectral Poisson solve, and RK4; conservation `<= 7.6e-18`, 2nd-order `p = 1.94`, Rossby dispersion `rel_err = 5.14e-10`, northwestward beta-drift `dx = -0.1063, dy = +0.4809`, verified capture `docs/media/swirltran-cyclone.png`.
- Scenarios, live keys, and offline archive replay (`src/core/swirltran_scenario.f90`, `test/check_scenario.f90`, `scenarios/*.nml`, `docs/puget-sound-recipe.md`):
  - Versioned Fortran 2018 namelist scenario files (`--scenario scenarios/{smoke,thermal,karman,cyclone}.nml`) with `format_version` and path-safety checks.
  - Interactive POSIX controls (`--interactive`: `p` pause, `.` step, `t` cycle theme, `+` pulse, `q`/Ctrl-C clean `stty -g` restore) and deterministic `SWIRLTRAN_INPUT_V1` recorded input replay (`--record-input`, `--replay-input`), verified bit-exact.
  - Zero-network offline scene-pack replay (`--replay DIR`) and Puget Sound Convergence Zone generator (`--gen-scene puget_sound_pscz`) strictly separated from synthetic solver validation.
- Coarray 2D MAC solver (`experiments/coarray/mac_coarray_solver.f90`, [docs/coarray-results.md](docs/coarray-results.md)): verified bit-exact (`rel_L2 = 0.000E+00`) against single-image `do concurrent` on 1, 2, and 4 images via GCC 16.2.0 `libcaf_shmem`, measuring `1.40x` fixed-size speedup (`6.99` vs `9.75 ms/step`) on 2 images with fixed-size and growing-size series published.
- Users' guide ([docs/users-guide.md](docs/users-guide.md)), visual gallery ([docs/gallery.md](docs/gallery.md)), tag-triggered Linux x86_64, macOS arm64, and Windows x86_64 release workflow ([.github/workflows/release.yml](.github/workflows/release.yml)), and distribution templates ([docs/packaging.md](docs/packaging.md)).

## Wave 8: cross-platform verification and architectural seam enforcement (done)

Issues: #4 (closed after Apple Silicon macOS PTY verification).

Implemented and verified in CI (Ubuntu `gcc:latest` + Apple Silicon `macos-15` Homebrew GCC 16.2.0):
- Added `macos-verify` CI job running full `fpm build` and `fpm test` (default and `--profile strict`) plus live BSD `stty -g` (`gfmt1:`) + split/partial `CSI 18 t` + `'q'` (113) + Ctrl-C (3) verification in a real macOS PTY (`604,701` empty polls); recorded row in [docs/keyboard-results.md](docs/keyboard-results.md).
- Hardened `test/check_hygiene.f90` to permanently enforce `AGENTS.md` seams: `src/core/` never imports `src/term/` or `src/extras/`, never calls `execute_command_line`, and never calls `stop`/`error stop`; only `src/term/swirltran_tty.f90` in `src/` may call `execute_command_line`.

## Wave 9: QoL scale presets, CRT phosphor art mode, and uniform interactive controls (done)

Implemented and verified in CI (18 pure-Fortran test suites on Linux x86_64 and macOS arm64):
- Pure terminal-free Fortran 2018 helper module (`src/core/swirltran_modes.f90`, `test/check_modes.f90`):
  - `--scale small|medium|large|auto` resolving validated even-height grid sizes for both visual demos (`80x48`, `160x96`, `240x120`, terminal-fitted `auto`) and benchmarks (`160x96`, `256x256`, `512x512`).
  - `--art` (and `--act-sec S`): full-bleed 6-act CRT phosphor exhibition cycling real `smoke` (amber), `thermal`, `clouds` (ice), `karman`, `cyclone` (anomaly), and `smoke` (P1 green) with smooth phosphor fade transitions, default `220 ms` afterglow, and live keys (`n`/Space next act, `t` theme, `p` pause, `h` caption, `q`/Ctrl-C clean `stty -g` restore).
  - `--bench-all`: one-flag MAC + LBM multi-variant benchmark sweep.
- Unified live POSIX keyboard controls (`--interactive`) across all individual visual solvers (`smoke`, `thermal`, `clouds`, `karman`, `cyclone`, and `lbm`).

## Wave 10: honest observed radar replay, provenance sidecar, and cell query (done)

Issues: #36 (verified archived Seattle KATX radar + terrain replay, fixed physical scale, distinct no-coverage/gap handling, provenance sidecar, raw cell query).

Implemented and verified in CI (19 pure-Fortran test suites on Linux x86_64 and macOS arm64):
- Pure terminal-free Fortran 2018 module (`src/core/swirltran_scene_display.f90`, `test/check_scene_display.f90`): fixed physical field scaling (`-10..65 dBZ` standard NWS scale, never per-frame min/max), explicit separation of valid clear-air no-echo vs no-coverage sentinel (`-9999`), unavailable-timestamp gap clearing, documented `provenance.nml` sidecar (required for `archive`/`model` packs, 100% backward compatible with v1 synthetic packs), unmistakable data-kind badges (`OBSERVED ARCHIVE`, `MODELED FIELD`, `SYNTHETIC SCHEMATIC; NO ARCHIVED DATA`), and exact raw cell query (`--query ix,iy`, `--query-latlon lat,lon`).
- Renderer no-coverage hatch (`src/term/swirltran_render.f90`): renders no-coverage cells as neutral slate-grey `'/'` (and plain-mode `'/'` with zero ESC bytes) distinct from dark clear-air no-echo, verified against the virtual reference canvas.
- Reproducible external archive builder (`tools/build_seattle_pscz_pack.py`, strictly outside `fpm build`/`fpm test`, Python 3 stdlib only) and verified clock-audit recipe ([docs/puget-sound-recipe.md](docs/puget-sound-recipe.md)) pinning NOAA NEXRAD Level II `KATX20250421_052529_V06` (`2025-04-21T05:25:29Z`, SHA-256 verified) + 4 zoom-7 Terrarium terrain tiles (`payload_checksum = 0x81D02F90`).

## Wave 11: museum-grade CRT art exhibition polish (done)

Implemented and verified in CI (19 pure-Fortran test suites on Linux x86_64 and macOS arm64):
- Upgraded `--art` into a continuous gallery installation: endless looping by default (finite when `--seconds`, `--frames`, `--headless`, or `--plain` is passed), smoothstep S-curve (`3u^2 - 2u^3`) analog fade envelope with dark phosphor breath between acts, `renderer_clear_persist` across theme switches (zero cross-color ghosting), `260 ms` default afterglow, P39 radar green LBM act, deterministic advancing per-cycle seeds (`art_act_seed`), and 3-way `h` toggle (*Equation Placard -> Live Controls -> Pure Full-Bleed*).

## Wave 12: deep solver bug-hunt, security hardening, and pure-Fortran SHA-256 (done)

Implemented and verified in CI (20 pure-Fortran test suites on Linux x86_64 and macOS arm64, default + strict + debug traps):
- Solver & numerical fixes: corrected 4x shear viscous dissipation factor in `src/core/swirltran_convect.f90` (verified by exact Couette shear oracle in `test/check_convection.f90`), input-guard div-by-zero ordering across all solvers, moist vapor buoyancy (`R_v/R_d - 1`) + `qr` advection/diffusion/exact exponential warm-rain decay in `src/core/swirltran_moist.f90`, D2Q5 obstacle bounce-back + periodic channel wrap + `tau_t` clamp in `src/core/swirltran_lbm.f90`, `O(N^2)` circular-mean centroid in `src/core/swirltran_vorticity.f90`, and preserved write-error status on file close across scene/bench/PNG writers.
- Security hardening: ASCII control/escape sanitization (`scene_sanitize_ascii`) across all replay outputs, enlarged `stty` command buffer with leading-dash guard, strict ASCII integer/real CLI parsers rejecting `/` and `NaN`/`Inf` under `-ffpe-trap=invalid`, `MAX_LOG_LINES` anti-DoS cap on input logs, `is_safe_png_path`, and `NO_COLOR` truncation fix.
- Pure-Fortran FIPS 180-4 SHA-256 (`src/core/swirltran_sha256.f90`, `test/check_sha256.f90`, `--sha256 FILE`), all 8 documented scene-pack generator cases in `src/core/swirltran_scene_gen.f90`, and `fpm.toml` `v0.9.0` publish metadata (tracked for `v1.0.0` registries in issue #41).

## Wave 13: Kelvin-Helmholtz billows, Fujiwhara merger, and 8-act interactive gallery (done)

Implemented and verified in CI (21 pure-Fortran test suites on Linux x86_64 and macOS arm64):
- Pure terminal-free Fortran 2018 Kelvin-Helmholtz stratified double-shear solver (`src/core/swirltran_kh.f90`, `test/check_kh.f90`, `--preset kh`, `--ri R`, `scenarios/kh.nml`): perturbation buoyancy `b' = b - N^2 y` on doubly periodic MAC grid with symplectic internal-wave coupling and exact periodic spectral projection, verified against the Miles-Howard stability theorem (1961) (`Ri = 0.04 < 1/4` billow rollup vs `Ri = 0.60 > 1/4` stabilized internal waves).
- Fujiwhara twin-cyclone merger (`vort_init_fujiwhara_preset` and `vort_inject_pulse` in `src/core/swirltran_vorticity.f90`, `--preset fujiwhara`, `scenarios/fujiwhara.nml`): verified against the Melander-Zabusky-McWilliams (1988) critical merger threshold (`d/R0 = 2.4 < 3.3` merges into a single central core vs `d/R0 = 5.0 > 3.3` co-orbits stably).
- Expanded `--art` to 8 curated alternating-theme acts across all verified physics solvers (`smoke`, `kh`, `clouds`, `thermal`, `fujiwhara`, `karman`, `cyclone`, `lbm`) with live swirl/vortex pulse injection (`v`) and instant pure-Fortran PNG exhibition snapshots (`s`), plus pure-Fortran showcase captures `docs/media/swirltran-kh.png` and `docs/media/swirltran-fujiwhara.png`.

## Wave 14: rotating shallow-water equations, Ghia (1982) cavity oracle, and 3-OS native CI (done)

Implemented and verified in CI (23 pure-Fortran test suites across Linux x86_64, macOS arm64, and native Windows x86_64 MSYS2 UCRT64):
- Pure terminal-free Fortran 2018 2D rotating shallow-water solver (`src/core/swirltran_swe.f90`, `test/check_swe.f90`, `--preset shallow-water`, `scenarios/shallow_water.nml`): Sadourny (1975) energy-conserving Arakawa C-grid + RK4, verified against exact Poincare inertia-gravity wave dispersion (`omega^2 = f^2 + g H k^2`), inviscid mass (`<= 1e-13`) and energy (`<= 1e-5`) conservation, and Rossby (1938) anticyclonic geostrophic adjustment. Added as Act VIII (`Ice` theme) of the 9-act museum `--art` exhibition with live splash drops (`v`) and showcase capture `docs/media/swirltran-swe.png`.
- Canonical CFD validation oracle (`test/check_ghia.f90`): validates `swirltran_grid` + `swirltran_pressure` (`PRES_EXACT_DCT`) against all 17 published `u(0.5, y)` and `v(x, 0.5)` centerline reference points from Ghia, Ghia & Shin (1982) for the `Re = 100` lid-driven cavity.
- Native Windows CI (`windows-verify` on `windows-latest` MSYS2 UCRT64 `gfortran` + `fpm`) and OS-portable test directory/enumeration helpers across `check_hygiene`, `check_scenario`, `check_scene_pack`, and `check_scene_display`.

## Wave 15: tactile SGR 1006 mouse stirring, live field views, and pure-Fortran APNG (done)

Implemented and verified in CI (23 pure-Fortran test suites across Linux x86_64, macOS arm64, and Windows x86_64):
- Pure-Fortran SGR 1006 mouse tracking (`tty_enable_mouse`, `parse_sgr_mouse_seq`, `tty_poll_event` in `src/term/swirltran_tty.f90`, unit-tested in `test/check_security.f90`, cleanly disabled in `tty_restore`) plus fixed negative-handle `newunit` guards in both `swirltran_tty` and `swirltran_png`.
- Tactile fluid stirring (`smoke_stir`, `kh_stir`, `vort_stir`, `swe_stir`), right-drag obstacle painting in `smoke`, live `m` observable cycling (`dye -> vorticity -> speed -> pressure`), direct `1`-`9` museum act keys, and `--list` catalog.
- Zero-dependency pure-Fortran Animated PNG (APNG) streaming writer (`apng_begin`, `apng_add_field_frame`, `apng_finish`, `--record-apng PATH.png`) and pure-Fortran PNG/APNG CRC-32 & sequence verifier (`verify_png_file`, verified in `test/check_png.f90`).

## Wave 16: pure-Fortran ESRI `.asc` ingest, radar analytics, tsunami shoaling, and Ghia `Re=400` (done)

Implemented and verified in CI (24 pure-Fortran test suites across Linux x86_64, macOS arm64, and Windows x86_64):
- Pure-Fortran ESRI ASCII Grid (`.asc`) ingest (`src/core/swirltran_ingest.f90`, `test/check_ingest.f90`, `--import-asc FILE.asc --out DIR`) compiling USGS/NOAA/ETOPO/PRISM rasters directly into `SWRLPK01` + `provenance.nml`.
- Pure-Fortran quantitative radar & orography storm analytics (`--analyze-pack DIR`): Marshall-Palmer rain rates (`Z = 200 R^1.6`), 95th-percentile reflectivity, storm centroid `(lat, lon)`, and lowland-vs-mountain orographic split; measured on the real archived Seattle `KATX` 2025-04-21 05:25Z volume (`peak = 49.0 dBZ / 42.11 mm/hr`, centroid `47.6617N, -122.2578E`, mountain `11.17 dBZ` vs lowland `6.57 dBZ`).
- Variable-bathymetry tsunami shoaling (`--preset tsunami`, `scenarios/tsunami.nml`) in `src/core/swirltran_swe.f90` verified against exact lake-at-rest (`0.00E+00`) and Green's Law shoaling (`1.434x` vs `4^(1/4) = 1.414`, mass `1.28e-16`), plus Ghia-Ghia-Shin (1982) `Re = 400` (`u_L2 = 7.11e-3`, `v_L2 = 9.55e-3`, `div_sf = 6.61e-8`) and pure-Fortran `--verify-png` replacing CI's inline Python PNG script.

## Wave 17: 100% Fortran repository polish, 3-OS release packaging, and documentation sync (done)

Implemented and verified in CI (24 pure-Fortran test suites across Linux x86_64, macOS arm64, and Windows x86_64):
- Removed Ruby formula file from the repository (documented tap template in [docs/packaging.md](docs/packaging.md) for #41), added `.gitattributes` scoping optional `tools/` ingest scripts, replaced remaining CI Python JSONL and replay text assertions with POSIX shell checks, added native Windows x86_64 `.zip` packaging to [.github/workflows/release.yml](.github/workflows/release.yml), added [CITATION.cff](CITATION.cff), and synced [README.md](README.md), [ROADMAP.md](ROADMAP.md), and [docs/users-guide.md](docs/users-guide.md).

## Wave 18: real-terrain `.asc` flow, multi-compiler LLVM Flang CI, 4-terminal proof, and museum polish (done)

Issues: #5 (closed with verbatim 60-second 4-terminal and 2-compiler evidence), #41 (distribution templates ready for `v1.0.0`).

Implemented and verified in CI (24 pure-Fortran test suites across Linux GCC 16.2.0, Linux LLVM Flang 22.1.8, macOS arm64 GCC 16.2.0, and Windows x86_64 MSYS2 UCRT64 GCC 16.2.0):
- Real-terrain ESRI `.asc` fluid flow (`--terrain FILE.asc`): pure-Fortran bilinear resampling (`asc_resample_bilinear`), bathymetry mapping (`asc_to_bathymetry`), and MAC obstacle mask generation (`asc_to_obstacle_mask`) feeding `--preset tsunami` (Sadourny lake-at-rest `0.00` preserved, volume conserved `<= 1e-12`) and `--demo smoke` (auto-selecting masked geometric multigrid `PRES_MG_V22`), bundled with `scenarios/cascade_ridge.asc`.
- Second independent Fortran 2018 compiler in CI (`flang-verify`, Ubuntu LLVM Flang 22.1.8): builds and passes all 24 test suites, verifies the 300 KB single-write 0-newline guarantee (`bytes=307200 newlines=0`), benchmarks MAC + LBM (`64.2 MLUPS` `f32` LBM), and caught/fixed both LLVM `-O3` triad DCE and an upstream nested-`cshift` miscompile.
- Measured `gfortran -O3 -ftree-parallelize-loops=4` (`triad BW = 52.70 GB/s`, LBM `whole_array f64` 3.2x speedup to `33.27 MLUPS`) in [docs/benchmarks.md](docs/benchmarks.md) and 60-second 4-terminal renderer benchmarks (`tmux`, `XTerm(398)`, `GNU Screen`, `115,200 bps` slow PTY) in [docs/renderer-results.md](docs/renderer-results.md).
- Generated and verified the live looping pure-Fortran Kelvin-Helmholtz Animated PNG (`docs/media/swirltran-kh-anim.png`) featured in [docs/gallery.md](docs/gallery.md), promoted verified primary literature citations in [docs/math.md](docs/math.md), updated [docs/architecture.md](docs/architecture.md) and [docs/packaging.md](docs/packaging.md) (including 2026 `conda-forge` v1 `recipe.yaml`), and refreshed [README.md](README.md).

## Wave 19: Gulf Stream ocean double-gyre, RK2 Lagrangian drifters, embedding guide, and PhD audit (done)

Implemented and verified in CI (26 pure-Fortran test suites across Linux GCC 16.2.0, Linux LLVM Flang 22.1.8, macOS arm64 GCC 16.2.0, and Windows x86_64 MSYS2 UCRT64 GCC 16.2.0):
- Wind-driven ocean double-gyre & Gulf Stream western boundary current solver (`src/core/swirltran_gyre.f90`, `test/check_gyre.f90`, `--preset gyre`, `scenarios/gyre.nml`): Stommel (1948) / Munk (1950) barotropic QG vorticity with Arakawa (1966) Jacobian, exact orthonormal DST-I Dirichlet Poisson solve in `real64`, and RK4; verified against Stommel's exact 1948 analytical solution (`rel_L2 = 2.98e-3`, `11.01x` westward intensification, clean east-coast reversal for `beta < 0`, and sustained nonlinear production stability).
- Pure-Fortran RK2 Lagrangian fluorescent particle drifter advector (`src/core/swirltran_particles.f90`, `test/check_particles.f90`, `--particles`, live `o` key toggle) with zero hot-loop allocations, verified to exact `order_p = 2.00` second-order convergence on solid-body `2*pi` rotation.
- Expanded `--art` to 10 curated alternating-theme museum acts (Act VIII: Gulf Stream Double-Gyre with glowing drifters, `0`-`9` act keys), added `scenarios/cascadia_trench.asc` subduction bathymetry raster, captured and visually verified `docs/media/swirltran-gyre.png` and looping `docs/media/swirltran-gyre-anim.png` in [docs/gallery.md](docs/gallery.md), and authored [docs/embedding-and-vision.md](docs/embedding-and-vision.md) for embedding `swirltran` in external Fortran/HPC codebases.
- Full PhD numerical and security audit fixes: `i64` chunk/size bounds and 0-frame rejection in `swirltran_png`, strict character tokenizer (rejecting `/` and `*` exploits), bbox validation, and O(1)-stack iterative heapsort in `swirltran_ingest` and `app/main.f90`, native Windows guard + `set -C` noclobber safety + empty-field SGR guard in `swirltran_tty`, automatic masked-SOR dispatch for live painted smoke obstacles in `swirltran_pressure`, and advective/diffusive/gravity-wave CFL auto-scaling across `gyre` and `swe`.

## Wave 20: NOAA HURDAT2 hurricane lab, NDBC ocean buoy wave power, Mars MOLA canyon, and QoL polish (done)

Implemented and verified in CI (28 pure-Fortran test suites across Linux GCC 16.2.0, Linux LLVM Flang 22.1.8, macOS arm64 GCC 16.2.0, and Windows x86_64 MSYS2 UCRT64 GCC 16.2.0):
- Pure-Fortran NOAA NHC HURDAT2 tropical cyclone archive engine (`src/core/swirltran_hurdat.f90`, `test/check_hurdat.f90`, `--hurdat2 FILE.txt [--storm ID|NAME]`): strict character-validated 20/21-column CSV parser, Bell et al. (2000) ACE, Saffir-Simpson scale, Kaplan-DeMaria (2003) exact 24-hour Gregorian Rapid Intensification, Haversine track distance, and exact Holland (1980) gradient-wind + MSLP vortex reconstructor exporting versioned `SWRLPK01` scene packs (with pure-Fortran FIPS 180-4 SHA-256 provenance), peak eyewall PNGs, and looping track APNGs. Bundled with verbatim public-domain NOAA records for Hurricanes Andrew (`AL041992`), Katrina (`AL122005`, `+50 kt/24h`), and Patricia (`EP202015`, `185 kt / 872 hPa / +105 kt/24h` record) in `scenarios/hurdat2_legends.txt`.
- Pure-Fortran NOAA NDBC ocean buoy analyzer (`src/core/swirltran_buoy.f90`, `test/check_buoy.f90`, `--buoy FILE.txt`): handles per-column `MM` missing tokens cleanly, computes deep-water irregular wave power flux (`P = (rho*g^2/64pi)*Hs^2*Te`, kW/m), dispersion wavelength `L0`, wave steepness `Hs/L0`, and WMO Beaufort scale; bundled with verbatim Station `46041` Cape Elizabeth WA winter swell observations in `scenarios/ndbc_46041_sample.txt`.
- Planetary Mars MOLA-inspired canyon topography (`scenarios/mars_valles_marineris.asc`, 7 km Valles Marineris trough + Candor Mensa plateau for `--terrain`), dedicated public-data guide ([docs/datasets.md](docs/datasets.md)), SGR 1006 mouse stirring across standalone `--preset kh|cyclone|fujiwhara|shallow-water|tsunami --interactive`, and unfaded full-brightness `'s'` exhibition snapshots in `--art`.

## Wave 21: 3-line Fortran embedding API, Rayleigh-Taylor instability, HiDPI scaling, and live-motion README (done)

Implemented and verified in CI (30 pure-Fortran test suites across Linux GCC 16.2.0, Linux LLVM Flang 22.1.8, macOS arm64 GCC 16.2.0, and Windows x86_64 MSYS2 UCRT64 GCC 16.2.0):
- High-level 3-line Fortran 2018 embedding API (`src/core/swirltran_viz.f90`, `src/term/swirltran_live.f90`, `test/check_viz.f90` #29, runnable `example/embed_heat_demo.f90`): generic `real32`/`real64` `swirl_save_png`, `swirl_movie_open/frame/close`, and `swirl_live_open/draw/close` (with automatic zero-ESC plain fallback for HPC batch logs), tested permanently in CI including `check_hygiene` coverage of `example/`.
- 2D Boussinesq Rayleigh-Taylor instability solver (`src/core/swirltran_rt.f90`, `test/check_rt.f90` #30, `--preset rt`, `--atwood A`, `scenarios/rt.nml`, Act IV of 11-act `--art`): heavy-over-light MAC DCT solver with exact hydrostatic-mean subtraction in `real64` and iterative refinement (`div_sf <= 1e-6`), verified against Chandrasekhar (1961) viscous linear growth (`rel_err = 4.84%`, `dmass = 2.9e-9`), mushroom plume mixing-width growth, and bit-exact determinism.
- HiDPI/OLED/CRT visual polish: added `--scale ultra` (`320x192`), raised `--scale auto` cap to `640x384`, added `hurdat_overlay_track` radar breadcrumb trail + north-up framing to `--hurdat2`, visually verified `swirltran-smoke-anim.png`, `swirltran-rt.png`, `swirltran-rt-anim.png`, and `swirltran-patricia-anim.png`, and upgraded [README.md](README.md) with a 2x2 live looping pure-Fortran APNG hero gallery.

## Wave 22: Jupiter Great Red Spot, NOAA SWPC space weather, adaptive OLED/CRT gallery, and multi-round security/UX hardening (done)

Implemented and verified in CI (32 pure-Fortran test suites across Linux GCC 16.2.0, Linux LLVM Flang 22.1.8, macOS arm64 GCC 16.2.0, and Windows x86_64 MSYS2 UCRT64 GCC 16.2.0):
- Jovian banded zonal jets & Great Red Spot solver (`src/core/swirltran_jupiter.f90`, `test/check_jupiter.f90` #31, `--preset jupiter`, `scenarios/jupiter.nml`, Act X of 12-act `--art`): barotropic beta-plane QG vorticity with biharmonic hyperviscosity (`-nu4 nabla^4 zeta`), verified against exact biharmonic damping (`1.55e-13`), odd-`n` DFT orthonormality (`1.91e-15`), exact Rossby wave phase speed (`1.43e-7`), spontaneous Rhines (1975) zonostrophic jet emergence (`0.719` vs `0.421`), and Marcus (1988) matching-sign shear-band anticyclonic GRS + Oval BA placement, with pure-Fortran captures `docs/media/swirltran-jupiter.png` and looping `docs/media/swirltran-jupiter-anim.png`.
- Pure-Fortran NOAA SWPC space weather & auroral oval analyzer (`src/core/swirltran_space.f90`, `test/check_space.f90` #32, `--solar FILE.txt`, `scenarios/swpc_geomag_sample.txt`): fixed-column non-list-directed parser handling packed `(8i2)` partial-day rows, NOAA G1-G5 geomagnetic storm scale, and Starkov (1994) equatorward auroral oval latitude (`30` real days parsed, `peak_Kp = 5.00`, `55.5 deg` oval).
- Physics-adaptive continuous live visuals (`activity_tracker_t`, `art_act_frames`, `art_early_fade_frames` in `src/core/swirltran_modes.f90`): interactive live sessions run indefinitely with automatic re-seeding or smooth zero-jump early fade after transient instability climax (`kh`, `rt`, `fujiwhara`, `tsunami`), while non-TTY/Windows/batch/capture runs stay strictly finite.
- OLED/CRT visual & UX polish: exact `[0, 0, 0]` (`idx256 = 16`) pixel-off OLED black across all 6 sequential OKLab themes, physical display optics profiles (`--display oled|crt|vector|lcd`, live `d` key: separable Gaussian CRT halation bloom + current-modulated scanlines + deflection vignette, Tektronix 4010 storage-tube gradient filaments, and BT.1886 LCD shadow-toe lift; [docs/display-optics.md](docs/display-optics.md)), symmetric diverging persistence for `anomaly`, per-tube CRT afterglow constants (`130 ms` P31 to `550 ms` P39 radar), phosphor-etched HUD with clean hide clearing, native Windows Terminal `WT_SESSION` truecolor detection, `?` live help overlay, and 5-section grouped `--help`.
- Three full-codebase bug-hunt & security audits: global printable-ASCII sanitization in `status_fail` (CWE-150), split non-short-circuit bounds/NaN guards, unified path-traversal checks across all file I/O modules, `i64` chunk/buffer overflow guards, anti-DoS line caps, hardened least-privilege `.github/workflows/release.yml` with standalone static Windows builds and verified `SHA256SUMS.txt`, and `CHANGELOG.md`.

## Wave 23: 2026+ modern TUI Studio, Command Palette, zero-flag CLI, and real terminal auto-fit (done)

Implemented and verified in CI (33 pure-Fortran test suites across Linux GCC 16.2.0, Linux LLVM Flang 22.1.8, macOS arm64 GCC 16.2.0, and Windows x86_64 MSYS2 UCRT64 GCC 16.2.0):
- Dedicated pure-Fortran 2018 TUI studio chrome module (`src/term/swirltran_tui.f90`, `test/check_tui.f90` #33, seam-checked in `test/check_hygiene.f90`):
  - Centered rounded-corner (`╭─╮│╰─╯`) **Floating Command Palette** (`Tab` or `/`) with 3 tabs (`Scenes`, `Look & Optics`, `Controls`), keyboard (`↑`/`↓`/`j`/`k`/`←`/`→`/`Tab`/`Enter`/`Esc`) and SGR 1006 mouse click navigation, and flicker-free DEC 2026 atomic frame splicing (`tui_write_frame_with_chrome`).
  - Phosphor-styled bottom **Studio Status Bar** with active dot, OKLab theme/optics/drifter/lock badges, smooth progress gauge (`━━━╸───`), clickable action hitboxes, transient diamond toast pills, and 3-way `h` toggle (*Studio Bar -> Equation Placard -> Zen Full-Bleed*).
  - Rounded-box OKLab Welcome Dashboard (`swirltran`), modern catalog (`swirltran list`), and scannable `--help`, degrading cleanly to zero-ESC pure ASCII in `MODE_PLAIN` / `NO_COLOR=1`.
- Ergonomic 1-word subcommands & scene shortcuts (`swirltran play`, `jupiter`, `gyre`, `rt`, `kh`, `smoke`, `clouds`, `thermal`, `karman`, `cyclone`, `fujiwhara`, `shallow-water`, `tsunami`, `lbm`, `hurdat2`, `buoy`, `solar`, `bench`, `list`, `themes`, `menu`) with 100% backward compatibility for all `--preset`/`--demo`/`--art` flags and seamless locked-scene Studio entry on live interactive terminals (`--lock`, `--menu`, `--no-hud`, `--color`).
- Full ANSI CSI/SS3 arrow/Home/End/PgUp/PgDn key decoding (`parse_ansi_key_seq`) and hardened POSIX `stty size < /dev/tty` terminal size detection (`tty_query_size`) in `src/term/swirltran_tty.f90`, plus 2026+ terminal truecolor auto-detection across Ghostty, Kitty, WezTerm, Alacritty, iTerm2, Warp, Rio, Foot, Konsole, VTE, VS Code, Zed, Cursor, and Windows Terminal in `src/term/swirltran_ansi.f90`.

## Wave 24: unified 2026+ TUI across all solvers, pure-Fortran Studio PNG, and `v1.0.0` release (done)

Implemented and verified in CI (33 pure-Fortran test suites across Linux GCC 16.2.0, Linux LLVM Flang 22.1.8, macOS arm64 GCC 16.2.0, and Windows x86_64 MSYS2 UCRT64 GCC 16.2.0):
- Unified the 2026+ Studio Status Bar, transient toast pills, and floating `Tab`/`?` Look & Optics / Controls Command Palette (with keyboard & SGR 1006 mouse clicks) across all 12 standalone specialized solver loops (`smoke`, `clouds`, `thermal`, `karman`, `cyclone`, `kh`, `rt`, `fujiwhara`, `gyre`, `jupiter`, `shallow-water`/`tsunami`, `lbm`) via `write_modern_frame` and upgraded `poll_live_controls`.
- Added live `r` (reset & re-seed active scene) and `[` / `]` (live playback speed steps `10..60 fps`) controls in Studio mode.
- Added `write_studio_tui_png` in `src/core/swirltran_png.f90` (pure-Fortran rounded translucent glass compositing + 5x7 bitmap pixel font) generating and CRC-32 verifying `docs/media/swirltran-studio-tui.png` in `--capture-readme` and CI.
- Promoted `fpm.toml`, `CITATION.cff`, `app/main.f90`, and `CHANGELOG.md` to `1.0.0` and published `v1.0.0` clean-host-verified 3-OS archives + `SHA256SUMS.txt`.

## From v1.0 to v1.4 (Waves 25 through 31)

The [v1.1 through v1.4 releases](CHANGELOG.md) hardened verification, data safety, packaging, low-power terminal optics, inline Kitty/Sixel/Sextant graphics, and pure-Fortran NetCDF-3/VTK/FFT analysis.

### Wave 25. Numerical verification (done)

Verified [MAC and shallow-water checks](docs/math/verification.md) covering grid reflection, a manufactured pressure solution, geostrophic force balance, fourth-order temporal convergence on fully wet waves, and post-RK4 repair-volume accounting.

### Wave 26. Data, art, security and QA (done)

Verified offline Open-Meteo snapshot provenance (`288` cells, gap discrimination, single valid time carried into exported PNGs), atomic malformed-snapshot rejection, second-order planetary wave vorticity transport, verifiable two-frame animations on every standalone solver, and 80%+ combined executable and library line coverage in CI.

### Wave 27. File integrity and replay (done)

Verified 513-frame Fortran-order tensor round-trips, source SHA-256 receipts, one-based frame ranges, output path conflict rejection, missing-frame APNG rejection even with valid CRCs, and manifest sync between Fortran and documentation.

### Wave 28. Installation, SwirlMark and animated gallery (done)

Shipped verified one-command installers (with repeat install, tamper rejection, and standalone packaged examples), eight full-size animated README GIFs, and unified SwirlMark naming across CLI, help, scorecard, and Quad Wall.

### Wave 29. Low-power pacing, OKLab optics, and pure-Fortran DEFLATE PNG / delta GIF (done)

Added kernel-blocking POSIX `VTIME` `--eco` / pause pacing, `--scale tiny`, closed-loop SSH bandwidth adaptation, diffed RGB half-block rendering for `quad` and `earth`, continuous-hue OKLab `thermal` ramp, dual-radius CRT halation, ordered Bayer + IGN dithering, pure-Fortran RFC 1951 DEFLATE PNG compression with adaptive row filtering, and streaming delta-cropped GIF89a (`--record-gif`, `swirl_gif_*`).

### Wave 30. Inline terminal graphics, flow visualization, and 3D Earth polish (done)

Added pure-Fortran Kitty Graphics Protocol (chunked Base64 compressed PNG), Sixel RLE, Unicode 13 Sextants, and Unicode Braille (`src/term/swirltran_gfx.f90`, `--gfx`), animated RK2 Line Integral Convolution, anti-aliased contours (`--contours`), 2.5D Lambertian + Blinn-Phong heightfield shading (`src/core/swirltran_flowviz.f90`, `--shade`), 8-vertex tapered RGB particle ribbons, 3D Earth 23.4 deg solar tilt / ocean specular glint / nightside lights, and inline TUI colorbar/sparkline widgets.

### Wave 31. Scientific CLI and pure-Fortran NetCDF-3 / VTK / raw binary interop (done)

Added 5-smooth mixed-radix (2, 3, 5) Stockham FFT and Makhoul DCT-II (`src/core/swirltran_fft.f90`), pure-Fortran NetCDF-3 (`CDF-1`/`CDF-2`/`CDF-5`) and Legacy VTK / raw binary stream readers and bidirectional exporters (`src/core/swirltran_netcdf.f90`), field statistics / diffing / 3-panel diff PNG / 1D slices / 2D radial power spectrum (`src/core/swirltran_analysis.f90`), CLI subcommands (`info`, `stats`, `diff`, `slice`, `spectrum`, `export`, `--vmin/--vmax/--log`, `--watch`, `--seed`, `--json`), `swirl_save_diff_png`, and `swirl_live_open(..., fit_terminal=.true.)`.

## From v1.5 to v1.8 (Waves 32 through 45)

### Wave 32. 4K O(N log N) spectral solvers, zero-heap MG, production SIMD LBM, and 2D-tile coarrays (done)

Integrated 5-smooth O(N log N) FFTs into `swirltran_pressure` (`BC_WALL` and `BC_PERIODIC`, auto-FFT above 65,536 cells), `swirltran_vorticity`, and `swirltran_jupiter`; raised `MAX_GRID_DIM` to `4096`; preallocated the geometric multigrid hierarchy, vorticity confinement buffers, and `swirltran_reduce` column sums; promoted branch-free flat-array `do concurrent` into production `lbm_step`; restored pure 2D `do concurrent` scaling in `swirltran_bench`; added `release_native` profile; upgraded `mac_coarray_solver.f90` to point-to-point `sync images` + `co_sum`/`co_max`; and added 2D-tile `experiments/coarray/lbm_coarray_solver.f90` (39 pure-Fortran test suites, `v1.5.0`).

### Wave 33. Blue Marble Earth, real weather & Katrina tracks, Lava Lamp, and Mountain-Valley Diamond Tiling (done)

Upgraded `swirltran_earth` to natural Blue Marble biomes, 3D hillshaded topography, ocean bathymetry, real Open-Meteo global atmosphere snapshots (`scenarios/global_weather_sample`), and single-disaster real NOAA NHC HURDAT2 tracks (`earth --storm KATRINA`). Added coupled Cahn-Hilliard + Boussinesq two-phase Lava Lamp (`swirltran_lava`, `check_lava` #40, Studio Act XIII), unified CPU+GPU `tools/swirlmark.sh`, Mountain-Valley Diamond Tiling (`cpu-mp` SwirlMark `8134`, `179.8 FPS` at 4K MAC), and low-VGPR GPU offload (`gfx1151` SwirlMark `7290`).

### Wave 34. True 3D D3Q19 Lattice Boltzmann + Beer-Lambert volumetric raymarcher (done)

Added `src/core/swirltran_3d.f90`: full 3D D3Q19 BGK + Guo (2002) forced Lattice Boltzmann solver (`vortex_rings`, `plume`, `shear_wave`, `poiseuille`), trilinear 3D semi-Lagrangian dye advection, 3D `|curl u|` field, Kay-Kajiya ray-box slab intersection, Beer-Lambert volumetric raymarcher with directional self-shadowing and wireframe cube, Studio Act XIV (`ART_ACT_VORTEX3D`), `scenarios/vortex3d.nml`, `docs/media/swirltran-3d.png`, and `swirltran bench 3d` reaching **`852.37 MLUPS` (`3,251.5 FPS`, `50.5x` vs 1T)** at `64^3` and **`582.25 MLUPS` (`82.3 FPS`)** at `192^3` (7.08M voxels) on AMD GPU `gfx1151` from untouched Fortran 2018 `do concurrent`. Verified in `test/check_3d.f90` (41 pure-Fortran test suites).

### Wave 35. Audusse (2004) well-balanced wetting/drying shoreline and coastal tsunami run-up (done)

Added `src/core/swirltran_shoreline.f90`: 2D finite-volume shallow-water solver with Audusse et al. (2004) Hydrostatic Reconstruction, 2nd-order MUSCL minmod slopes on wet interiors, HLL Riemann flux with Einfieldt-Davis dry-bed speeds, SSP-RK2 (Heun) adaptive 2D CFL (`cfl = 0.22`) preserving strict `h >= 0` with zero artificial depth floor, and semi-implicit Manning bed friction. Wired `swirltran runup` / `shoreline` (with `--terrain FILE.asc` real topography), `scenarios/runup.nml`, and `docs/media/swirltran-runup.png`. Verified in `test/check_shoreline.f90` (42 pure-Fortran test suites): emerging dry island lake-at-rest `max|d_eta| = 1.11e-16`, Ritter (1892) wet-dry dam break `L1(128) = 7.79e-3` (converging from `3.01e-2` at 64), Thacker (1981) 2D parabolic bowl oscillating shoreline `relL2 = 3.80e-2`, and real Cascadia `.asc` coastal inundation (`dM/M = 2.83e-16`, `floor_repairs = 0`).

### Wave 36. Multi-frame 24h live global weather, USGS/NASA EONET hazard overlays, and spherical barotropic dynamics (done)

Upgraded `tools/swirltran_fetch.py` with `open-meteo-earth --hours 2..48` animated multi-frame global forecast loops (`SWRLPK01`, `nt = hours`, `dt_s = 3600`) plus zero-API-key `usgs-quakes` (USGS M4.5+ GeoJSON) and `nasa-eonet` (NASA EONET v3 active volcanoes, severe storms, wildfires) adapters writing versioned Fortran `&earth_events` namelists. Upgraded `src/core/swirltran_earth.f90` with smooth linear time-interpolated `earth_attach_atmosphere_series`, pure-Fortran `earth_read_events_nml` / `--events` pulsing beacon overlays on both 3D Globe and 2D Map (`scenarios/global_events_sample.nml`, `docs/media/swirltran-earth-events.png`), and prognostic RK2 spherical barotropic transport (`earth_step_barotropic`, 2nd-order ratio `3.98` across `64x32 -> 128x64` in `check_earth`). Extended offline mocked test suite `tools/check_open_meteo.py` to 11 tests.

### Wave 37. Bit-exact GPU VGPR-wavefront MAC, Kitty animation frames, Sixel palette reuse, and modular `app/` CLI (`v1.6.0`, done)

Added `sor_gpu_scalar_w2_f32` in `src/core/swirltran_bench.f90` (cache-aware bit-exact `0.00E+00` pure-scalar `W = 2` overlapped 2.5D VGPR-wavefront RB-SOR engaged at `>= 4.5M` cells to eliminate the 32 MB L2/MALL cache cliff with zero local array stack spills), lifting AMD `gfx1151` 4K UHD MAC from `484.7` to **`760.64 MCUPS` (`91.7 FPS`, `106% BW`, `16.59x` vs CPU 1T)** and setting a new AMD GPU SwirlMark record of **`7639`** (`7.07x` vs CPU 1T) alongside **`8328`** CPU Multi-Core SwirlMark (`180.9 FPS` 4K MAC on 16C Zen 5). Upgraded `src/term/swirltran_gfx.f90` with Kitty native in-place animation frame replacement (`a=f,r=1,X=1`), animation control (`gfx_build_kitty_anim_ctrl`), dense Sixel register compaction, and persistent Sixel palette reuse (`gfx_build_sixel_palette_init`, `emit_palette=.false.`). Modularized `app/main.f90` into `app/swirltran_cli_util.f90`, `app/swirltran_data_cli.f90`, and `app/swirltran_noaa_cli.f90`, and synced manifests and docs for `v1.6.0`.

### Wave 38. Numerical bug-hunt, 5-smooth O(N log N) DST-I gyre, CF-1.8 NetCDF-3, and data adapters (done)

Fixed physics and numerical edge cases across `swirltran_earth`, `swirltran_3d`, `swirltran_shoreline`, `swirltran_moist`, `swirltran_lava`, and `swirltran_advect` / `swirltran_karman`. Added 5-smooth O(N log N) `fft_dst1_1d` for `swirltran_gyre`, upgraded `swirltran_netcdf` with CF-1.8 scaling/fill metadata, 4D vertical level slicing (`--level N`), latitude auto-orientation, `ncdump`-style `nc3_write_info`, clean `BINARY` VTK rejection, and O(1) raw seek, and upgraded `tools/swirltran_fetch.py` (`--upper-air`, `open-meteo-marine`, ERA5 orientation, `.nc` ingest).

### Wave 39. Row-Bundled Padded SoA 2D/3D LBM and occupancy-tuned GPU MAC (done)

Implemented Row-Bundled Padded SoA 2D LBM `q(ldx, 0:13, ny)` (1D outer `do concurrent` + L1D-blocked AVX-512 SIMD on CPU, single 128B-aligned low-VGPR kernel on GPU), Row-Bundled Doubly-Padded SoA 3D D3Q19 LBM `f(ldx, 0:18, ldy, nz)` (`1130.29 MLUPS` at `128^3` / `1055.41 MLUPS` at `192^3` on AMD GPU `gfx1151`), and occupancy-tuned bit-exact `W = 2` VGPR-wavefront GPU MAC (`0.00E+00` drift across `>= 250K` cells). Verified on Gorgon Halo APU (`amdflang 24.0.0`): CPU 1T `2904`, CPU 16C `16557`, AMD GPU `12587` (`10.87x` vs 1T, `106.3 FPS` 4K MAC, `180.0 FPS` 4K LBM).

### Wave 40. 2D Compressible Euler shock-capturing gas dynamics and Optical Schlieren (done)

Added `src/core/swirltran_euler.f90` (MUSCL generalized-minmod + HLLC contact-resolving Riemann flux + Hu-Adams-Shu positivity fallback + SSP-RK2 + rigid mirror obstacle + Optical Schlieren/Density/Mach/Pressure + sub-pixel anti-aliased RGB renderer), `test/check_euler.f90` (Suite #43: Sod shock tube, Shu isentropic vortex 2nd-order convergence, Sedov cylindrical blast, Mach-3 bow shock), Studio Act XV (`ART_ACT_EULER`, `ART_NUM_ACTS = 15`), `scenarios/euler.nml`, and `docs/media/swirltran-euler.png`.

### Wave 41. Multi-material 24-bit RGB renderers, Blue Marble lighting and probe, live LIC, and `v1.7.0` release (done)

Added 24-bit multi-material RGB renderers for 3D volumetric vortex rings (`fluid3d_render_rgb` dual-channel amber + cyan + Blinn-Phong gradients), coastal tsunami run-up (`shore_render_rgb` C0-smooth hillshaded terrain + persistent wet-sand high-water mark `max_h_land` + foaming bore), molten Lava Lamp (`lava_render_rgb` analytic sub-pixel glass vessel + C0-smooth glossy blackbody wax), and direct RGB APNG frames (`apng_add_rgb_frame`). Upgraded `swirltran_earth` with sun-weighted Rayleigh twilight limb, cloud-occluded Blinn-Phong ocean glint, organic FBM nightside city lights, solar-projected cloud shadows, clean polar graticule & spectral starfield, smooth `0.6x..3.5x` zoom, `+/-89.5 deg` pole tilt, click-to-inspect telemetry (`earth_screen_to_latlon`/`earth_probe_point`), `e` hazard-beacon cycling, and `r` reset. Wired live animated LIC (`--lic`, `l`/`c`/`e` keys) and unified `write_modern_frame` / `write_modern_rgb_frame` TUI chrome across all RGB and flow-overlay modes, refreshed showcase PNGs/GIFs, and released `v1.7.0`.

### Wave 42. Bug-hunt, zero-churn RGB renderers, Studio RGB + inline gfx, and Data Lab v2 (done)

Fixed core solver edge cases (cloud-shadow direction, Euler obstacle reflections, shoreline `do concurrent` scoping for LLVM Flang), eliminated per-frame heap churn across RGB renderers, upgraded Studio Acts XIII-XV to native 24-bit RGB with inline `--gfx` and live `l`/`c`/`e`/`m` controls, added co-gridded multi-variable NetCDF-3 and strict VTK parsing, and expanded Data Lab v2 (`--csv`, `--all-frames` diff, `--probe-latlon --all-fields`, Hovmoller PNG, `--window hann`, `open --lic`).

### Wave 43. 2.5D Compressible MHD with staggered Flux-CT Constrained Transport (done)

Added `src/core/swirltran_mhd.f90` (8-variable ideal/resistive MHD, staggered face-centered Flux-CT preserving `div_h(B)_rel < 1e-14`, HLLE + MUSCL minmod + positivity fallback + SSP-RK2 + energy-conserving Ohmic Poynting flux, Orszag-Tang/Harris+SWPC/Brio-Wu/Alfven presets, 24-bit RGB magnetoplasma + `|Jz|` current sheets + magnetic-field LIC), Studio Act XVI (`ART_NUM_ACTS = 16`), `scenarios/mhd.nml`, `docs/media/swirltran-mhd.png`, and Suite #44 `test/check_mhd.f90`.

### Wave 44. 1-array AA-pattern 2D/3D LBM, GPU MAC roofline, and GPU Euler benchmark (done)

Implemented bit-exact (`0.00E+00`) 1-array AA-pattern streaming for 2D D2Q9+D2Q5 and 3D D3Q19 LBM (halving DRAM footprint), odd-128B row-bundled `W = 2` GPU MAC with fused pack/div/grad/unpack and `W = 2` scalar `q` wavefront, and flat-array GPU-offloadable 2D Euler benchmark (`swirltran bench euler` + unified `tools/swirlmark.sh` 2D/3D/Euler rig table). Measured on Gorgon Halo (`amdflang 24.0.0`, `gfx1151`): CPU 16C SwirlMark `23,275` (`+40.6%`), GPU SwirlMark `13,401` (`11.97x` vs 1T, `113.0 FPS` 4K MAC), 3D `128^3` `812.1` CPU / `1068.5 MLUPS` GPU (half memory), and 2D Euler `512x512` `784.2 MCUPS` (`2991 FPS`, `92.8x` vs 1T) on GPU.

### Wave 45. Earth Viewer v2, 3D raymarcher v2 & Taylor-Green, Flagship RGB Quad Wall, and `v1.8.0` release (done)

Upgraded `swirltran_earth` with Spencer (1971) UTC solar terminator (`--utc`, `u`), mid-ocean ridge and subduction trench bathymetry hillshading, global population-corridor nightside city lights, 960 curved 5-point wind-speed-colored ribbons, spherical `cos(lat)` wind LIC (`--lic`, `f`), CLI camera flags (`--lon/--lat/--zoom`), and cached HiDPI terrain. Upgraded `swirltran_3d` with `do concurrent` tetrahedral-normal adaptive raymarching, interactive cutaway slice plane (`x`, `[`/`]`, `=`/`-`, `b`, arrows), unrolled `do concurrent` stepping, and 3D Taylor-Green vortex breakdown (`tg3d`, verified `1.93x` 3D vortex-stretching enstrophy growth). Added the Flagship 24-bit RGB 2x2 Quad Command Wall (`Earth + 3D + Mach-3 Euler + 2D MHD`, `write_quad_rgb_showcase_png`, live `m` classic toggle, inline `--gfx`), refreshed showcase media PNGs, and released `v1.8.0`.

## From v2.0 to v2.1 (Waves 46 through 54)

### Wave 46. Scientific Data Lab Contract v1 (Issue #91) & Modular Benchmark CLI (done)

Implemented the opt-in versioned `swirltran.data.v1` comparison contract (`--contract v1`, `--index-space`, `--force`) across `info`, `stats`, `diff`, and `export` in `swirltran_analysis`, `swirltran_netcdf`, and `swirltran_data_cli`, with distinct exit codes (`0..5`), non-inferential provenance disclosure, NetCDF-3 JSON schema inventory, no-clobber artifact protection separating `compute_ok` from `artifact.produced`, bundled sanitized fixtures (`scenarios/compare_fixtures/`), portable Agent Skill (`skills/swirltran-data-lab/SKILL.md`), 3-OS verification (`tools/check_data_contract.py`), and extraction of `app/swirltran_bench_cli.f90` from `app/main.f90`.

### Wave 47. 3D Smagorinsky LES & Q-criterion, WENO5-Z + SSP-RK3, Helmholtz-Hodge & Snapshot POD, and Fortran binary reader (done)

Upgraded `swirltran_3d` with local algebraic Smagorinsky LES (`--les`, verified `2.52x` enstrophy growth at `tau = 0.501`, `dM/M = 2.65e-14`), 3D Hunt-Wray-Moin Q-criterion glossy isosurface raymarching (`--qcrit`, live `m` toggle), and 3D ParaView VTK export (`--export-vtk`, `vtk_write_volume_3d`). Upgraded `swirltran_euler` with 5th-order Borges (2008) WENO5-Z + 3-stage SSP-RK3 (`--order 5`, Shu vortex `p = 4.37`, `dE/E < 1e-13`) and Shu-Osher shock-entropy preset (`swirltran shuosher`, `6` peaks, `amp = 1.011` vs `0.641` MUSCL). Added `fft_c2c_2d`, spectral 2D Helmholtz-Hodge decomposition (`swirltran helmholtz`, `ortho = 8.67e-17`), Sirovich Snapshot POD/EOF via pure-Fortran cyclic Jacobi eigensolver (`swirltran pod --modes N`, `|<EOF1,EOF2>| = 4.49e-16`), and native Fortran unformatted sequential binary ingestion (`--fortran-seq`).

### Wave 48. Global prognostic spherical shallow-water atmosphere (Williamson 1992 & Galewsky 2004, done)

Added `src/core/swirltran_sphere_swe.f90` (Kernel K23, Suite #45 `test/check_sphere_swe.f90`): Sadourny (1975) energy-conserving Arakawa C-grid spherical shallow-water dynamical core with 5-smooth FFT zonal polar filtering and RK4 CFL stepping. Verified on Williamson et al. (1992) Cases 2 (`p = 2.04`, `dM/M = 0.00E+00`, `dE/E = 9.74E-14`), 5 (5-day 2000 m mountain Rossby wave train, `dM/M = 1.79E-16`, `dE/E = 3.48E-06`), 6 (3-day Rossby-Haurwitz wave, `dM/M = 2.11E-16`), Galewsky et al. (2004) barotropic jet roll-up (`bal|v| = 0.34` vs `pert|v| = 16.90 m/s`, `|zeta| = 1.19E-04 s^-1`), and real Open-Meteo lat-lon prognostic forecasting wired into `swirltran earth --prognostic`.

### Wave 49. Interactive BYOD Data Explorer, pure-Fortran search & derived physics, and live weather discovery hub (done)

Added `app/swirltran_explore_cli.f90` (`swirltran explore <path>`) with live crosshair probing, field/frame scrubbing, derived physics cycling (`--derived`: `grad`, `laplacian`, `anomaly`, `speed`, `vorticity`, `divergence`, `ke`), instant max/min jump, robust 2nd-98th percentile clipping, `log10`, and live Scientific Scope X-transect + histogram (`--scope`, `k`). Added pure-Fortran in-dataset hotspot & threshold search (`swirltran find <path>` with `--gt`, `--lt`, `--between`, `--top`, `--bottom`, `--bbox`, `--all-frames`, `--json`/`--csv`) in `swirltran_analysis` and `swirltran_data_cli`, plus zero-API-key `search`, `latest` (global + regional `LAT,LON` weather bundles), and `scan` commands in `tools/swirltran_fetch.py` verified offline in `tools/check_open_meteo.py`.

### Wave 50. 6-archetype Roofline GPU+CPU suite, 3D raymarch embedding, and `v2.0.0` release (done)

Added flat-array GPU-offloadable 2.5D Flux-CT MHD (`bench mhd`: `328.5 MCUPS` / `1,253 FPS` / `111.2% BW` on AMD `gfx1151`) and 2D 5-Smooth Stockham FFT (`bench fft`: `48.89 GFLOP/s` / `466 FPS` / `87.3% BW`), runnable external 3D volumetric raymarching example (`example/embed_3d_raymarch.f90`), Galewsky prognostic Earth hero PNG (`docs/media/swirltran-earth-prognostic.png`), and `v2.0.0` version sync.

### Wave 51. 2-Layer coupled baroclinic spherical shallow-water atmosphere (done)

Added `sphere_swe2_t` in `src/core/swirltran_sphere_swe.f90` (Phillips 1954 / Sadourny 1975 C-grid, `rho_1/rho_2 = 0.80`, exact 40-iteration discrete thermal-wind balance `dM1/M1 = 1.67e-16`, `dE/E = 2.17e-16`, `max|v| = 1.08e-12 m/s`, Phillips subcritical vs supercritical baroclinic cyclogenesis converting APE into EKE with zero floor repairs), wired into `swirltran earth --prognostic baroclinic` + live `w` cycling and `docs/media/swirltran-earth-baroclinic.png`.

### Wave 52. True 3D compressible Euler finite-volume solver & 7th GPU archetype (done)

Added `src/core/swirltran_euler3d.f90` (Kernel K24, Suite #46 `test/check_euler3d.f90`): 5-variable MUSCL-minmod + Hu-Adams-Shu positivity + Toro 3D HLLC + SSP-RK2 (`blast3d`, `bubble3d`, `sod3d`, `vortex3d_comp`), volumetric 3D Optical Schlieren/Density/Mach cutaway raymarcher (`docs/media/swirltran-euler3d.png`), `--export-vtk`, and 7th GPU archetype `bench euler3d` reaching **`283.22 MCUPS` (`320.1 FPS`, `141.6 GB/s`, `70.9% BW`, `67.8x` vs 1T)** on AMD `gfx1151` GPU.

### Wave 53. 3D VTK multi-slice & `VECTORS` reader, `--install-fast`, and `v2.1.0` (done)

Upgraded `vtk_read_to_scene_pack` to load full 3D VTK `STRUCTURED_POINTS` volumes (`nt = nz`, `VTK-ZSLICE-XXXX`) and 3-component `VECTORS` blocks (`<name>_x/_y/_z`), added `tools/swirlmark.sh --install-fast PATH [--install-target auto|gpu|cpump|cpu1t]`, refreshed 7-archetype Gorgon Halo results, and synced `v2.1.0`.

### Wave 54. Deep bug-hunt, zero-IEEE-exception hardening, QoL polish, and full docs/roadmap sync (done)

Eliminated speculative-lane IEEE `DIVBYZERO`/`INVALID`/`UNDERFLOW` signals across `swirltran_mhd`, `swirltran_euler`, `swirltran_euler3d`, `swirltran_3d`, `swirltran_sphere_swe`, and `swirltran_earth` (verified clean on ROCm `amdflang 24.0.0` CPU and `gfx1151` GPU); fixed interactive `'m'` view switching in standalone `3d`/`euler3d`/`euler` and Studio Act XIV, VTK `velocity_x/y` auto-detection, `--json` stdout guards across 6 runners, `explore` optics/symlog/terminal-sizing/NODATA/snapshots, `diff --all-frames` `art_fail` latching, VTK/Fortran-seq reader safety, TUI help/catalog/suggestion parity, and brought all documentation and `ROADMAP.md` up to date.

### Wave 55. Interactive 3D volumetric BYOD explorer, pure-Fortran plotting, and Studio/Quad cohesion (done)

Wired `fluid3d_render_rgb` into `swirltran explore --3d` (live `v` toggles 2D slice and 3D volumetric raymarching, 4D NetCDF vertical-level scrubbing, `--gfx` and `--contours`). Added terminal-free `src/core/swirltran_plot.f90` (Suite #47 `check_plot`: annotated 2D colorbar and transect figures, log-log `E(k)` spectra with `-5/3` and `-3` guides, 1D slices, POD scree and 2x2 EOF PNGs, plus `swirl_save_figure_png`). Promoted 2-layer baroclinic Earth and the 3D Euler blast into Studio Acts XVII-XVIII (`ART_NUM_ACTS = 18`) and `quad --quad-mode 3d`. Extracted `app/swirltran_quad_cli.f90` and `app/swirltran_studio_cli.f90`.

### Wave 56. Two-level winds and a geophysical lab (done)

`tools/swirltran_fetch.py --upper-air` also requests 850 hPa wind and writes a sibling `<out>_baroclinic` pack (`u250_ms`, `v250_ms`, `u850_ms`, `v850_ms`). The original eight-field pack is unchanged. `scenarios/global_baroclinic_sample/` is a constant-wind offline fixture. `sphere_swe2_init_from_two_levels` sets the upper layer from 250 hPa and the lower layer from 850 hPa. The Lorenz index is EKE / (EKE + APE). New commands: `regrid`, `clim`, `verify`, `ensemble`, and `diff --regrid`. A shape change under `--contract v1` prints a regrid disclosure and records that the inputs were resampled.

### Wave 57. Archetype scorecard, doctor, coarray Euler smoke, and `v2.2.0` (done)

`swirltran bench archetypes`, `--solver archetypes`, and `swirltran swirlmark --all` time the seven PDE kernels plus an FMA microkernel and can write a roofline PNG (`write_roofline_card_png`). Model GFLOP/s on that card use the published arithmetic-intensity constants times the host rate. `swirltran bench all` remains the MAC and LBM sweep. `swirltran doctor` and `swirltran doctor --json` report the library version, real kind sizes, a small arithmetic check, the compiler, and the terminal size when the host can name one. `experiments/coarray/euler_coarray_solver.f90` is a one-image periodic Lax-Friedrichs Euler program outside the default build and `fpm test`.

### Wave 58. 3D compressible Flux-CT MHD (done)

Added `src/core/swirltran_mhd3d.f90` (Kernel K25, Suite #48 `test/check_mhd3d.f90`). Eight conserved cell variables, staggered face magnetic fields, and edge-centered EMFs. Constrained transport keeps `div_rel` under 1e-14 on a uniform field, a circularly polarized Alfven wave, periodic Brio-Wu states, a magnetized blast, and a resistive flux rope. The Alfven check on a 32x4x4 grid at t = 0.18 measured relative L2 of By 7.543e-2 and correlation 0.9996, with `div_rel = 0`. The blast `div_rel` was 6.325e-16. `swirltran bench mhd3d` times a small blast and prints cell updates per second and `div_rel`.

### Wave 59. Looking through the rings

[Issue #115](https://github.com/pueo-labs/swirltran/issues/115) asked whether a virtual viewpoint would help in one scene. Act XIV keeps its default orbit. Vertical lift holds the center plane fixed, with six steps each way. The [comparison](docs/math/ring-view.md) records projection errors, frame construction time and encoded bytes. Leave sideways motion and rollout to other scenes for a separate decision after real-terminal viewing tests. Device capture is outside the offline Fortran design.

Acceptance checks cover preserved solver state, signed motion, recentering, positive-Q mapping and numbered snapshots. The command-line review also covers input and output collisions, manifest controls, directory creation, quiet handled exits and the absence of a controlling terminal.

### Wave 60. Propagation across all three axes

The [wave test](docs/math/oblique-wave.md) tracks amplitude, phase, vector error, target time and magnetic divergence independently. The last grid refines only y and z. The two measured uniform-refinement slopes are diagnostics.

### Wave 61. Threading interactive Euler

The [trajectory comparison](docs/euler-results.md#interactive-3d-euler) keeps the same per-cell accumulation order. CI compares four steps of blast and axial Sod on each of four grids between serial and host-parallel builds.

### Wave 62. Face reuse in benchmark Euler

Separate [benchmark rows](docs/euler-results.md#stored-face-fluxes) expose extra storage and traffic. Keep the historical scorecard kernels. Explicit periodic neighbor indices restore transport on the optimized NVIDIA build. Every CLI Euler row checks all conserved fields before timing.

### Wave 63. Installed comparison and distribution checks

The [host trace](docs/data-qualification.md) separates manifest validation, read-only comparison and explicit artifact testing. The [release workflow](.github/workflows/release.yml) stages three archives, checks tampering and runs clean-host smoke tests.

## Remaining

### Ambient presentation

[Issue #141](https://github.com/pueo-labs/swirltran/issues/141) still needs live
terminal pacing and visual review. The headless timings exclude presentation.

### Distribution

[Issue #41](https://github.com/pueo-labs/swirltran/issues/41) tracks third-party distribution (`fortran-lang/webpage`, `fpm-registry`, Homebrew tap, `conda-forge`) separately from the published GitHub Release archives. The [packaging guide](docs/packaging.md) describes prerequisites.

## Resolved and remaining open questions

- **Optional extras module (resolved, Wave 1):** `[features]` and `[profiles]` in `fpm.toml` (`--profile extras` with `SWIRLTRAN_EXTRAS`) keep the default build 100% free of C/interop, enforced by `test/check_hygiene.f90`.
- **Frame pacing without sleep (resolved, Waves 1, 18, and 29):** Wave 1/18 measured `system_clock` busy-wait CPU use; Wave 29 added `--eco` and pause kernel-blocking POSIX `stty min 0 time 1` pacing for near-zero idle CPU on laptops and SSH links while keeping standard Fortran 2018 purity.
- **Interrupt handling (resolved, Waves 1 and 8):** raw mode catches Ctrl-C (byte 3) and `'q'` (byte 113) and restores exact `stty -g`, verified in real Linux x86_64 and macOS arm64 PTYs ([docs/keyboard-results.md](docs/keyboard-results.md)).
- **Single vs double precision (resolved, Waves 2, 3, and 6):** `real32` for display runs with `real64` transform bases and pairwise reductions; benchmarks report both `real32` and `real64` plus exact `rel_L2` drift (`3.5e-5` at `512x512`).
- **Multi-terminal and multi-compiler verification (resolved, Wave 18):** 4 real terminals measured for 60 seconds ([docs/renderer-results.md](docs/renderer-results.md)) and 2 independent Fortran 2018 compilers (`GCC 16.2.0` + `LLVM Flang 22.1.8`) verified in CI ([docs/benchmarks.md](docs/benchmarks.md)).
- **External distribution:** See issue #41 for the registry and tap submissions still outstanding.
