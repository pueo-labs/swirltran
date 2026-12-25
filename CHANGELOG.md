# Changelog

All notable changes to `swirltran` are documented in this file.
Every release obeys the language rule: 100% standard Fortran 2018 in the default
build, zero external dependencies, zero C/OpenMP directives, zero network calls,
and zero telemetry.

## [Unreleased]

- **Wave 69 (GRIB2 parser hardening):** Added `int64` range guards before 32-bit casts on Section 3/5 descriptors, `int64` group-width/length arithmetic, non-finite `ref_val` and `real32` scaling overflow guards, order-2 spatial-differencing accumulator bounds, and CCSDS decoded-delta range validation, verified under `--profile debug` traps in `test/check_grib2.f90`.
- **Wave 68 (Pure-Fortran GRIB2 reader, #121):** Added `src/core/swirltran_grib2.f90` and Suite #51 (`test/check_grib2.f90`) with an offline `ecCodes`-encoded 6-message fixture (`scenarios/grib2_sample.grib2`). Supports multi-message offset scanning, regular lat-lon grids (Template 3.0 with scanning modes), WMO parameter/level/center metadata, Templates 5.0 (simple), 5.2 (complex), 5.3 (complex + order-1/2 spatial differencing, NOAA GFS), 5.42 (CCSDS 121.0-B-3 / AEC including 0-bit constant fields, ECMWF IFS/AIFS), and Section 6 bitmaps (inline 0 and reuse 254). Integrated across `info`, `stats`, `explore`, `open`, `earth`, `regrid`, `diff`, `verify`, `find`, `slice`, `spectrum`, `export`, and `import` with zero external libraries. Cross-checked against `ecCodes 2.34.1` on live 0.25-degree NOAA GFS `PRMSL` (T5.3) and ECMWF IFS `2t` (T5.42) with zero mismatches across all 1,038,240 grid points each.
- **Wave 67 (1D IGR evaluation probe, #122):** Added standalone `experiments/euler/igr_1d_probe.f90` comparing Information Geometric Regularization (unlimited linear reconstruction, local Lax-Friedrichs flux, 5 and 10 warm-started Jacobi sweeps, SSP-RK2) against inline branch-free MUSCL-HLLC on a 4096-cell `real32` Sod tube under GCC 16.2.0 and LLVM Flang 22.1.8. Recorded measured No-Go in `docs/euler-results.md`: once HLLC is vectorized, IGR-5 runs 1.02x-1.10x and IGR-10 runs 0.79x-0.83x of branch-free HLLC with 4.0x-5.2x larger Sod L1 density error.
- **Wave 66 (Pencil-batched SIMD HLLC/HLLE kernels & CI vectorizer gates, #119):** Added `euler3d_bench_step_pencil_sp`, `euler_bench_step_pencil_sp`, and `mhd_bench_step_pencil_sp` with branch-free minmod, branch-free positivity fallback, and inline 0/1-weighted HLLC/HLLE fluxes exposed as `bench euler3d-pencil`, `bench euler-pencil`, and `bench mhd-pencil` (`variant="pencil_simd"`). Verified bit-identical (`0` bit mismatches under `-ffp-contract=off`) and vectorized on both GCC 16.2.0 and LLVM Flang 22.1.8, reaching `15.67` / `17.23` MCUPS at `64^3` 3D Euler (`4.7x-5.5x`, `60-66 FPS` on one ARM64 core), `32.52` / `37.04` MCUPS 2D Euler (`5.0x-6.3x`), and `30.32-31.94` MCUPS 2.5D MHD (`2.4x-2.7x`). Added automated vectorizer remark gates to GCC and Flang CI jobs.
- **Wave 65 (Observed-order verification suite & `verify order`, #120):** Tightened 3D Sod L1 gate from `< 0.03` to `< 0.017` with a 1st-order negative control; added 3D oblique linear entropy/sound wave refinement checks (`|R-L|/R < 1e-11`, 1st-order negative control, and `real32` benchmark kernel wave check) in `test/check_euler3d.f90`. Added `src/core/swirltran_order.f90`, Suite #50 (`test/check_order.f90`), and `swirltran verify order [<family|all>] [--json]` reporting observed spatial/temporal order across 12 registered solver families plus a noise-floor symmetry check.
- **Wave 64 (Benchmark harness & roofline ceilings, #123, #124):** Fixed `bench mhd3d` to honor `--steps` without `--size`, removed the `--reps` cap of 3, and reported median + `[min..max]` in text and JSONL (`median_s`, `min_s`, `max_s`, `median_mcups`, `min_mcups`, `max_mcups`). Added true in-register `fma_peak_f32` and `fma_peak_f64` microkernels in `src/core/swirltran_bench.f90`, renamed the streaming row in `bench archetypes` to `axpy_stream`, noted cache-resident default grids, and added empirical f32/f64 horizontal compute roofs to `write_roofline_card_png` (and allowed `--screenshot` on `bench archetypes`).

## [2.3.2] - 2026-12-24

- Build, check and publish a static Linux arm64 archive, and select it in `install.sh`.

## [2.3.1] - 2026-12-23

- Generate GitHub build provenance attestations (`actions/attest-build-provenance`) in `.github/workflows/release.yml` and publish tagged releases draft-first.
- Verify release archive build provenance via `gh attestation verify` pinned to `pueo-labs/swirltran/.github/workflows/release.yml` in `install.sh` and `install.ps1` when `gh` is authenticated (with an explicit SHA-256-only fallback note when `gh` is absent or unauthenticated).

## [2.3.0] - 2026-12-17

- Check [oblique magnetic-wave transport](docs/math/oblique-wave.md) on four meshes and reject a deliberately reversed perturbation even when divergence stays small.
- Parallelize independent planes of the interactive 3D Euler solver in host builds that support it. Compare all five conserved fields and step metadata byte for byte in CI.
- Add optional [Euler face-flux benchmarks](docs/euler-results.md) with separate memory models and JSONL labels. Fix an optimized NVIDIA build that could leave the interior nearly stationary. Verify four steps against the serial reference.
- Record an [installed Data Lab comparison](docs/data-qualification.md) including known mismatches and a bit-exact array with unknown metadata.

- Hold the virtual eye in Studio Act XIV with `f`, lift with `i` or `k` and recenter with `z`. A mouse press no longer changes pitch. The [night watch](docs/night-watch.md) includes a runnable Fortran example and [measured limits](docs/math/ring-view.md).
- Distinguish rotation from shear with three linear velocity tests. Label the positive-Q view as a shaded volume.
- Preserve existing numbered Studio and Explorer images, reject conflicting output paths, restrict shell-based directory creation and check scene text for control characters.
- Keep handled CLI errors concise and suppress terminal-probe noise when no controlling terminal is present.
- Keep two previews in the README and link the [complete gallery](docs/gallery.md).

## [2.2.0] - 2026-12-16

### Wave 58: 3D compressible Flux-CT MHD
- Added `src/core/swirltran_mhd3d.f90` (Kernel K25, Suite #48 `test/check_mhd3d`). Eight conserved cell variables plus staggered face magnetic fields and edge-centered EMFs. Constrained transport keeps `div_rel` under 1e-14 on a uniform field, a circularly polarized Alfven wave, periodic Brio-Wu states, a magnetized blast, and a resistive flux rope.
- The Alfven check on a 32x4x4 grid at t = 0.18 measured relative L2 of By 7.543e-2 and correlation 0.9996, with `div_rel = 0`. The blast `div_rel` was 6.325e-16. `do concurrent` and serial updates matched to 0.
- `swirltran bench mhd3d` times a small blast and prints cell updates per second and `div_rel`. It does not claim a GFLOP model or a GPU rate. No 3D MHD wall was added to CI.

### Wave 57: Archetype scorecard, doctor, and a coarray Euler smoke
- `swirltran bench archetypes`, `--solver archetypes`, and `swirltran swirlmark --all` run the seven existing PDE kernels plus an FMA microkernel and write an optional roofline PNG. `swirltran bench all` remains the MAC + LBM sweep.
- Model GFLOP/s on the card use the published arithmetic-intensity constants times the rate measured on the host. They are not a new Gorgon Halo result. `bench mhd3d` is reported in MCUPS beside that table.
- `swirltran doctor` and `swirltran doctor --json` report the library version, real kind sizes, a small arithmetic check, the compiler, and the terminal size when the host can name one.
- `experiments/coarray/euler_coarray_solver.f90` is a one-image-safe periodic Lax-Friedrichs Euler program. It is outside the default build and `fpm test`.

### Wave 56: Two-level winds and a geophysical lab
- `tools/swirltran_fetch.py --upper-air` also requests 850 hPa wind and writes a sibling `<out>_baroclinic` pack (`u250_ms`, `v250_ms`, `u850_ms`, `v850_ms`). The original eight-field pack is unchanged. The Fortran program still performs no network calls.
- `scenarios/global_baroclinic_sample/` is a constant-wind offline fixture. `sphere_swe2_init_from_two_levels` sets the upper layer from 250 hPa and the lower layer from 850 hPa. The Lorenz index is EKE / (EKE + APE), a partition ratio, not a closed energy cycle.
- New commands: `regrid`, `clim`, `verify`, `ensemble`, and `diff --regrid`. A shape change under `--contract v1` prints a regrid disclosure and does not claim the inputs were natively comparable.

## [2.1.0] - 2026-12-16

### Polish: path allowlist, headless explore frames, and help
- Path checks accept one Windows drive prefix (`C:/out.png`, `D:/data/pack`) and still reject backslashes, `..`, drive-relative `C:name`, URL colons, and NTFS stream names. The same rule covers PNG output, scene directories, and file inputs.
- `explore --headless --frames N` and `--plain --frames N` now step N stored frames in the 2D view. The report and screenshot stay on that last frame. Omitting `--frames` still inspects one frame. The 3D view keeps the whole volume.
- `--quad-mode volumetric` is accepted as an alias of `3d`, matching `baroclinic`. The error text names `flagship`, `3d`, or `classic`.
- Topic help lists the explorer's 2D and 3D keys (`v`, `w`, orbit, cutaway) and the `--3d` / `--figure` flags.

### Wave 55: Interactive 3D Volumetric Explorer, Pure-Fortran Plotting, and Studio/Quad Cohesion
- Wired `fluid3d_render_rgb` into `swirltran explore --3d` (live `v` toggles a 2D slice and a Beer-Lambert volumetric raymarch, 4D NetCDF vertical levels scrub with the frame keys, `--gfx` and `--contours`). Publication figures (`--figure`, live `w`) go through `plot_field_figure_png`.
- Added terminal-free `src/core/swirltran_plot.f90` and Suite #47 `test/check_plot.f90`: annotated 2D field figures (colorbar, crosshair transects, histogram), log-log `E(k)` spectra with `-5/3` and `-3` guides, 1D transect PNGs, and POD scree plus 2x2 EOF figures. `spectrum`, `slice`, and `pod --screenshot` use those figures. `swirl_save_figure_png` in `swirltran_viz` is the one-line `real32`/`real64` embedding entry.
- Promoted 2-layer baroclinic Earth and the 3D Sedov-Taylor blast to Studio Acts XVII-XVIII (`ART_NUM_ACTS = 18`) and added `quad --quad-mode 3d` (baroclinic Earth, Q-criterion turbulence, 3D Euler blast, Flux-CT MHD). Extracted `app/swirltran_quad_cli.f90` and `app/swirltran_studio_cli.f90`.

### Wave 54: IEEE hardening, interactive fixes, and docs sync
- Clamped speculative divisors and guarded non-short-circuiting `ieee_is_finite` checks in the MHD, Euler, 3D Euler, 3D LBM, spherical shallow-water, and Earth solvers.
- Restored `m` view cycling, 3D VTK `velocity_x` / `velocity_y` detection, JSON run-summary framing, Euler LIC orientation, `--contract v1` diff latching, NetCDF `info --json` fallback, bench subcommand case, and the FPS format width.
- Explorer gained live display optics, symlog scaling, NODATA display, and numbered snapshot toasts. The VTK reader rejects a bad dataset, an oversized file, and a multi-component block.

### Wave 53: Pure-Fortran 3D VTK Multi-Slice & Vector Explorer, Persistent Fast Binary Builder & v2.1.0 Release
- Upgraded `vtk_read_to_scene_pack` in `src/core/swirltran_netcdf.f90` (and `load_any_grid_to_pack` in `app/swirltran_data_cli.f90` / `app/main.f90`) to load full 3D VTK `STRUCTURED_POINTS` volumes (`nx x ny x nz`) as multi-slice packs (`nt = nz`, `VTK-ZSLICE-XXXX`) AND parse `VECTORS <name>` blocks into 3 component fields (`<name>_x`, `<name>_y`, `<name>_z`), while preserving explicit `--level N` single-slice selection. Enables full end-to-end pure-Fortran 3D workflows (`swirltran blast3d --export-vtk vol.vtk && swirltran explore vol.vtk`, `find --all-frames`, and `helmholtz --u-field 2 --v-field 3`), verified in `test/check_netcdf.f90`.
- Added `--install-fast PATH [--install-target auto|gpu|cpump|cpu1t]` to `tools/swirlmark.sh` so Linux/ROCm/HPC users can build and install a persistent multi-core or GPU-offloaded `swirltran` binary from unmodified standard Fortran 2018 source with one command.
- Measured all 7 PDE archetypes live on Gorgon Halo (`AMD Ryzen AI Max+ PRO 495` + `Radeon 8065S gfx1151`, ROCm `amdflang 24.0.0`, `OMPX_EAGER_ZERO_COPY_MAPS=1`, zero `!$omp` or HIP in source): 3D Compressible Euler `96^3` reached **`283.22 MCUPS` (`320.12 FPS`, `141.61 GB/s`, `70.9% BW`, `67.8x` vs CPU 1T, `dc_vs_loop = 1.73E-08`)** on AMD GPU and `62.24 MCUPS` (`14.9x` vs 1T) on 16 Zen 5 CPU cores, alongside `1,067.7 MLUPS` 3D LBM, `782.4 MCUPS` 2D Euler, `327.8 MCUPS` Flux-CT MHD, and `49.65 GFLOP/s` 2D 5-smooth FFT; synchronized all `v2.1.0` manifests, docs, and 46 pure-Fortran test suites.

### Wave 52: True 3D Compressible Euler Finite-Volume Solver (`swirltran euler3d|blast3d|bubble3d`) & 7th GPU-Offloadable PDE Archetype
- Added `src/core/swirltran_euler3d.f90` (Kernel K24, 100% pure Fortran 2018): 5-variable conservative 3D compressible Euler solver (`[rho, rho*u, rho*v, rho*w, E]`) with 2nd-order primitive MUSCL-minmod reconstruction + Hu-Adams-Shu positivity fallback, exact 3D Toro (1994) HLLC approximate Riemann solver, 2nd-order SSP-RK2 under 3D unsplit CFL, built-in 3D presets (`blast3d` spherical Sedov-Taylor point blast, `bubble3d` Mach-2.4 shock-sphere interaction, `sod3d` X/Y/Z shock tubes, `vortex3d_comp` isentropic vortex tube), volumetric 3D Optical Schlieren / Density / Mach cutaway raymarcher (`docs/media/swirltran-euler3d.png`), and 3D ParaView VTK export (`--export-vtk`).
- Added Suite #46 (`test/check_euler3d.f90`) verifying 3D Sod shock tube against Toro's exact oracle (`L1 = 1.09E-02`, X/Y/Z symmetry `< 6.66E-16`), 3D spherical Sedov-Taylor point blast (`R2/R1 = 1.402` vs exact `(t2/t1)^(2/5) = 1.443`, octahedral 3D symmetry `4.22E-15`, `dM/M = 6.66E-16`, `dE/E = 2.21E-16`, zero floor repairs), periodic 3D vortex conservation (`dM/M = 0.00E+00`, `dE/E = 1.24E-16`), and bit-exact `0.00E+00` `do concurrent` parity on the flat `real32` 3D GPU benchmark kernel.
- Added flat odd-128B padded `real32` 3D SoA GPU-offloadable benchmark kernel (`euler3d_bench_step_sp`, `500 B/cell`, `AI = 2.56 FLOP/B`), wired into `swirltran bench euler3d`, `--solver euler3d`, and `tools/swirlmark.sh` (7th PDE archetype).
- Hardened both 3D raymarchers (`swirltran_euler3d.f90` and `swirltran_3d.f90`) against grazing-ray `real32` step-size stalls.

### Wave 51: 2-Layer Coupled Baroclinic Spherical Shallow-Water Dynamical Core (`--prognostic baroclinic`)
- Extended `src/core/swirltran_sphere_swe.f90` with a true 2-layer coupled density-stratified spherical shallow-water dynamical core (`sphere_swe2_t`, Phillips 1954 / Sadourny 1975 energy-conserving staggered Arakawa C-grid with `rho_1 / rho_2 = 0.80`, reduced gravity `g' = g(1 - rho_1/rho_2)`, coupled upper/lower Montgomery potentials, exact 1D discrete thermal-wind initialization, 5-smooth polar FFT filtering, and RK4 time integration).
- Extended Suite #45 (`test/check_sphere_swe.f90`) with 2-layer balanced conservation (`dM1/M1 = 1.67E-16`, `dM2/M2 = 0.00E+00`, `dE/E = 2.17E-16`, `max|v| = 1.08E-12 m/s`), Phillips subcritical (`10 m/s`) vs supercritical (`58 m/s`) baroclinic cyclogenesis verification (spontaneous APE -> EKE conversion, westward vertical phase tilt, zero floor repairs), and bit-exact deterministic real lat-lon initialization.
- Wired `swirltran earth --prognostic baroclinic` (aliases: `phillips`, `cyclogenesis`, `fronts`, `2layer`) and live `w` key cycling into `src/core/swirltran_earth.f90`, `app/main.f90`, `src/term/swirltran_tui.f90`, and `test/check_earth.f90`, exporting eddy warm/cold frontal temperature waves, tropospheric vorticity, and warm-conveyor-belt cyclone clouds onto the 3D Blue Marble globe (`docs/media/swirltran-earth-baroclinic.png`).

## [2.0.0] - 2026-12-15

### Wave 50: 6-Archetype CPU+GPU Roofline Benchmark (`bench mhd`, `bench fft`), 3D Embedding Example & v2.0.0 Release
- Added flat odd-128B padded `real32` GPU-offloadable 2.5D Flux-CT MHD (`mhd_bench_ldx`, `mhd_bench_init_sp`, `mhd_bench_step_sp` in `src/core/swirltran_mhd.f90`, bit-exact `0.00E+00` `do concurrent` parity and `max|div_h(B)| = 1.79E-07`) and flat split-complex `real32` 2D 5-smooth Stockham FFT (`fft_bench_plan_sp`, `fft_bench_2d_sp` in `src/core/swirltran_fft.f90`, `0.00E+00` parity and `1.00E-07` vs `real64` oracle), wired into `swirltran bench mhd`, `swirltran bench fft`, `--solver mhd|fft`, and `tools/swirlmark.sh` (fixed topological `.mod` build pass and AMD GPU offload compatibility across all 6 kernel modules).
- Added self-calibrating Roofline `%BW` of STREAM Triad and Arithmetic Intensity (`AI = FLOP/byte`) reporting across all 6 PDE archetypes (`MAC`, `2D LBM`, `3D D3Q19 LBM`, `2D Euler HLLC`, `2.5D Flux-CT MHD`, `2D 5-Smooth FFT`).
- Measured all 6 archetypes live on Gorgon Halo (`AMD Ryzen AI Max+ PRO 495` + `Radeon 8065S gfx1151`, ROCm `amdflang 24.0.0`, `OMPX_EAGER_ZERO_COPY_MAPS=1`, zero `!$omp` or HIP in source): CPU 16C SwirlMark `23,178 - 25,653`, AMD GPU `gfx1151` SwirlMark `13,170` (`11.16x` vs 1T loop, `112.9 FPS` 4K MAC / `177.7 FPS` 4K LBM), 3D `128^3` `1,070.7 MLUPS` (`510.5 FPS`, `81.2% BW`), 2D Euler `512^2` `765.8 MCUPS` (`2,921 FPS`, `128.8% BW`), 2.5D Flux-CT MHD `512^2` `328.5 MCUPS` (`1,253 FPS`, `111.5% BW`, `26.0x` vs 1T, `divB = 1.49E-07`), and 2D 5-smooth FFT `1024^2` `48.89 GFLOP/s` (`466.3 FPS`, `86.2% BW`, `14.3x` vs 1T).
- Added runnable 3D volumetric raymarcher embedding example `example/embed_3d_raymarch.f90` (two Hopf-linked 3D vortex rings raymarched directly from an external Fortran 3D array with zero OpenGL/VTK/C), fixed prognostic spherical SWE PNG placard telemetry in `save_earth_view`, captured `docs/media/swirltran-earth-prognostic.png`, refreshed `docs/media/swirltran-bench-card.png`, and synchronized all `v2.0.0` manifests, documentation, and CI gates across 45 pure-Fortran test suites.

### Wave 49: Interactive BYOD Data Explorer, Pure-Fortran In-Dataset Search & Derived Physics, and Live Weather Discovery Hub
- Added `app/swirltran_explore_cli.f90` (`swirltran explore <path>`): 100% pure-Fortran interactive BYOD Data Explorer for `.nc`, `.vtk`, `.npy`, `.csv`, `.asc`, `--raw`, `--fortran-seq`, and `SWRLPK01` files with live crosshair probing (arrow keys and mouse click/drag showing `(ix, iy)`, georeferenced `(lat, lon)`, units, and value), live field cycling (`f`/`F`), frame scrubbing (`,`/`.`/`Space`), instant global max/min hotspot jump (`x`/`y`), robust 2nd-98th percentile contrast clipping (`p`), `log10` (`L`), live derived physics (`g`), live Scientific Scope X-transect sparkline + histogram (`k` / `--scope`), OKLab palette/optics cycling (`t`/`d`), and HiDPI PNG snapshot (`s` / `--screenshot`).
- Added pure-Fortran derived physics operators (`compute_derived_field`: `raw`, `grad`, `laplacian`, `anomaly`, `speed`, `vorticity`, `divergence`, `ke` via `--derived`), regional bounding-box & threshold search (`swirltran find <path>` with `--gt`, `--lt`, `--between`, `--top`, `--bottom`, `--bbox`, `--all-frames`, `--json`/`--csv`), robust percentile bounds (`compute_robust_bounds`), and ASCII Scientific Scope (`format_scope_line`) in `src/core/swirltran_analysis.f90` and `app/swirltran_data_cli.f90`.
- Added zero-API-key scientist discovery and one-command weather workflows to `tools/swirltran_fetch.py` (`search "<query>"` across adapter catalog, Open-Meteo geocoding, Hugging Face datasets, and NOAA NDBC buoys with `--near LAT,LON`; `latest --region global|us|pnw|europe|pacific|north-atlantic|japan|LAT,LON [--with-events] --out DIR`; and `scan [DIR]`), fully verified offline in `tools/check_open_meteo.py`.

### Wave 48: Global Prognostic Spherical Shallow-Water Atmosphere (Williamson 1992 & Galewsky 2004)
- Added `src/core/swirltran_sphere_swe.f90` (Kernel K23, 100% pure Fortran 2018): Sadourny (1975) / Arakawa-Lamb (1981) energy-conserving staggered Arakawa C-grid spherical shallow-water dynamical core with exact area weights `dmu_j = sin(phi_{j+1/2}) - sin(phi_{j-1/2})`, 5-smooth mixed-radix Stockham FFT zonal polar filtering (preserving `m = 0` mass to machine precision), RK4 CFL time integration, and optional scale-selective 4th-order spherical hyperdiffusion.
- Verified all canonical GCM dynamical-core benchmarks in Suite #45 (`test/check_sphere_swe.f90`): Williamson et al. (1992) Case 2 steady geostrophic flow (`p = 2.04`, `dM/M = 0.00E+00`, `dE/E = 9.74E-14`), Case 5 zonal flow over a 2000 m isolated mountain (5-day Rossby lee-wave train `max|v| = 18.74 m/s`, `dM/M = 1.79E-16`, `dE/E = 3.48E-06`), Case 6 nonlinear wavenumber-4 Rossby-Haurwitz wave (`33.8 deg` 3-day eastward shift, `dM/M = 2.11E-16`), Galewsky et al. (2004) barotropic jet roll-up (balanced `0.34 m/s` vs perturbed 6-day cyclone roll-up `max|v| = 16.90 m/s`, `|zeta| = 1.19E-04 s^-1`), and deterministic real Open-Meteo lat-lon prognostic initialization.
- Integrated prognostic global forecasting into `swirltran earth --prognostic galewsky|williamson2|williamson5|williamson6|open-meteo` (and live `w` key cycling on the spinning 3D Blue Marble globe).

### Wave 47: 3D Smagorinsky LES & Q-Criterion, WENO5-Z + SSP-RK3, Helmholtz-Hodge & Snapshot POD, Fortran Binary Reader
- Added local algebraic Smagorinsky LES (`--les`, zero extra arrays, exact local non-equilibrium momentum flux `Pi^(1)`) and 3D Hunt-Wray-Moin Q-criterion vortex-core isosurface raymarching (`--qcrit`, live `m` toggle) in `src/core/swirltran_3d.f90`, plus 3D ParaView-ready VTK volume export (`--export-vtk PATH`, `vtk_write_volume_3d`), verified on `tau = 0.501` 3D Taylor-Green (`2.52x` enstrophy growth, `dM/M = 2.65e-14`).
- Added 5th-order Borges (2008) WENO5-Z + 3-stage Gottlieb-Shu SSP-RK3 (`--order 5`) and the Shu-Osher (1989) Mach-3 shock-entropy preset (`swirltran shuosher`) in `src/core/swirltran_euler.f90`, verified to `p = 4.37` convergence on the 2D Shu vortex (`dE/E < 1e-13`) and `6` post-shock acoustic-entropy wave peaks on `300x4` Shu-Osher (`amp 1.011` vs `0.641` MUSCL, zero floor repairs).
- Added general 2D complex FFT (`fft_c2c_2d` in `src/core/swirltran_fft.f90`), spectral 2D Helmholtz-Hodge velocity decomposition (`swirltran helmholtz`, verified `rel_rot = 2.23e-8`, `ortho = 8.67e-17`), and pure-Fortran Sirovich (1987) Snapshot POD / EOF with cyclic Jacobi eigensolver (zero LAPACK, `swirltran pod --modes N [--screenshot eof1.png]`, `|<EOF1,EOF2>| = 4.49e-16`) in `src/core/swirltran_analysis.f90`.
- Added native Fortran unformatted sequential binary ingestion (`--fortran-seq --shape WxH --dtype f32|f64 [--endian le|be]`, `fseq_read_to_scene_pack` in `src/core/swirltran_netcdf.f90`) with strict 4-byte record-marker validation.

### Wave 46: Scientific Data Lab Contract v1 (Issue #91) & Modular Benchmark CLI
- Added opt-in versioned machine contract `--contract v1` (`swirltran.data.v1`) across `info`, `stats`, `diff`, and `export`, preserving all existing default and `--json` outputs unchanged.
- `diff --contract v1` evaluates scientific comparability (grid shape, known units, geographic bbox / grid spacing / CRS, ISO-8601 valid UTC time, and provenance disclosure without filename inference): refuses disagreements in known metadata with exit code `3` (explicit `--index-space` override available), tags missing metadata as `index_space_only` (`scientific_pass: false`) distinct from disagreement, separates `compute_ok` from `artifact.produced`, enforces no-clobber destination protection (`--force` required to overwrite, exit `5`), and uses distinct exit codes (`0=ok`, `1=read`, `2=usage/selection`, `3=metadata mismatch`, `4=tol miss`, `5=write error`) with clean Fortran 2018 `stop N, quiet=.true.` stderr.
- Added `nc3_write_info_json` in `src/core/swirltran_netcdf.f90` so `info --contract v1` exposes full NetCDF-3 dimension and variable inventories in JSON mode, plus actionable bad-selection recovery hints on stderr.
- Added bundled sanitized fixtures under `scenarios/compare_fixtures/`, portable Agent Skill `skills/swirltran-data-lab/SKILL.md`, cross-OS verification suite `tools/check_data_contract.py`, and extracted `app/swirltran_bench_cli.f90` from `app/main.f90`.

## [1.8.0] - 2026-12-15

### Wave 42: Core Bug-Hunt, Zero-Churn RGB Renderers, Studio RGB + Inline Gfx & Data Lab v2
- Fixed solver and rendering edge cases (solar cloud-shadow vector direction, Euler obstacle reflections, Flang-compatible `do concurrent` scoping in `swirltran_shoreline`) and removed per-frame heap churn from RGB renderers.
- Upgraded Studio Acts XIII-XV to native 24-bit RGB with inline `--gfx` protocol output and live `l`/`c`/`e`/`m` toggles.
- Expanded pure-Fortran Data Lab v2 with co-gridded multi-variable NetCDF-3 loading, strict Legacy VTK parsing, `import -> open` provenance preservation, `--csv` output, `--all-frames` diff, `--probe-latlon --all-fields`, Hovmoller PNG export, `--window hann` spectra, and `open --lic`.

### Wave 43: 2.5D Compressible Ideal/Resistive MHD with Flux-CT Constrained Transport
- Added `src/core/swirltran_mhd.f90`: 8-variable compressible MHD solver with staggered face-centered Flux-CT Constrained Transport (`div_h(B)_rel < 1e-14`), HLLE flux, MUSCL minmod reconstruction, positivity fallback, SSP-RK2 time integration, and energy-conserving Ohmic Poynting flux.
- Wired `swirltran mhd` / `orszag` / `reconnection` (with NOAA SWPC `--solar` Kp coupling) / `briowu` / `alfven`, Studio Act XVI (`ART_NUM_ACTS = 16`), `scenarios/mhd.nml`, `docs/media/swirltran-mhd.png`, and Suite #44 `test/check_mhd.f90`.

### Wave 44: 1-Array AA-Pattern 2D/3D LBM, GPU MAC Wavefront & GPU Euler Benchmark
- Implemented bit-exact (`0.00E+00`) 1-array AA-pattern streaming for 2D D2Q9+D2Q5 (`lbm_bench_step_aa_sp`) and 3D D3Q19 LBM (`lbm3d_bench_step_aa_sp`), halving DRAM footprint (`930 -> 465 MB` at 4K 2D, `330 -> 165 MB` at `128^3` 3D) and eliminating x86 RFO write-allocate.
- Upgraded GPU MAC with odd-128B row-bundled `p_rb`/`d_rb` `W = 2` VGPR wavefront, fused `pack+div`/`grad+unpack`, and bit-exact `W = 2` scalar `q_wavefront_w2_f32`.
- Added flat-array GPU-offloadable 2D Euler benchmark (`swirltran bench euler`) and extended `tools/swirlmark.sh` to report unified 2D + 3D + Euler CPU/GPU rig scores.
- Verified on Gorgon Halo APU (`amdflang 24.0.0`, `gfx1151`): CPU 16C SwirlMark `23,275` (`+40.6%`), AMD GPU SwirlMark `13,401` (`11.97x` vs 1T, `113.0 FPS` 4K MAC), 3D `128^3` `812.1` CPU 16C / `1068.5 MLUPS` GPU, and 2D Euler `512x512` `784.2 MCUPS` (`2991 FPS`, `92.8x` vs 1T) on GPU.

### Wave 45: Earth Viewer v2, 3D Raymarcher v2 & Taylor-Green, Flagship RGB Quad Wall & v1.8.0
- Upgraded `swirltran_earth` with Spencer (1971) astronomical UTC sub-solar position (`--utc`, `u`), mid-ocean ridge and subduction trench bathymetry hillshade, realistic global population-corridor nightside city lights, 960 curved 5-point wind-speed-colored drifter ribbons, spherical `cos(lat)` wind LIC (`--lic`, `f`), CLI camera flags (`--lon/--lat/--zoom`), and cached HiDPI terrain.
- Upgraded `swirltran_3d` with `do concurrent` fused 3-volume trilinear + 4-tap tetrahedral-normal adaptive raymarching, interactive cutaway slice plane (`x`, `[`/`]`, `=`/`-`, `b`, arrow orbit), unrolled `do concurrent` stepping, and 3D Taylor-Green vortex breakdown (`tg3d` / `taylor3d`, verified `1.93x` 3D vortex-stretching enstrophy growth).
- Added the Flagship 24-bit RGB 2x2 Command Wall (`Earth Globe + 3D Vortex Rings + Mach-3 Euler + 2D MHD`, `--quad-mode flagship|classic`, live `m` toggle, inline `--gfx`, native 1120x688 `write_quad_rgb_showcase_png`) and refreshed showcase media PNGs.

## [1.7.0] - 2026-12-15

### Wave 38: Numerical Bug-Hunt, 5-Smooth O(N log N) DST-I Gyre, CF-1.8 NetCDF-3 & Data Adapters
- Fixed six physics and numerical edge cases across `swirltran_earth` (RK4 spherical barotropic vorticity advector, dateline-safe HURDAT2 longitude wrap, idempotent `earth_set_hurdat_pos`), `swirltran_3d` (zero-mean Guo thermal plume momentum conservation), `swirltran_shoreline` (North-up display orientation and `preserve_sea_level` DEM nodata guard), `swirltran_moist` (surface moisture evaporation), `swirltran_lava` (direct-Laplacian Cahn-Hilliard determinism), and `swirltran_advect` / `swirltran_karman` (boundary reflection guards).
- Added 5-smooth O(N log N) Type-I Discrete Sine Transform (`fft_dst1_1d`) in `src/core/swirltran_fft.f90` and accelerated `swirltran_gyre` Poisson solves.
- Upgraded pure-Fortran NetCDF-3 (`src/core/swirltran_netcdf.f90`) with CF-1.8 metadata (`_FillValue`, `scale_factor`, `add_offset`, `units`), 4D `(time, lev, lat, lon)` vertical level slicing (`--level N`), ascending/descending latitude auto-orientation, `ncdump`-style `nc3_write_info`, clean `BINARY` VTK rejection, and O(1) raw binary seek.
- Upgraded `tools/swirltran_fetch.py` (`LocalHomeAdapter` `.nc` support, `WeatherBench2ERA5Adapter` longitude roll + latitude flip, `open-meteo-earth --upper-air`, and zero-API-key `open-meteo-marine`) with expanded offline verification in `tools/check_open_meteo.py`.

### Wave 39: Row-Bundled Padded SoA 2D/3D LBM & Occupancy-Tuned GPU MAC (16,557 CPU / 12,587 GPU SwirlMark)
- Added Row-Bundled Padded SoA 2D LBM `q(ldx, 0:13, ny)` (`lbm_bundled_ldx`, `lbm_bench_step_bundled_sp`) with 1D outer `do concurrent (j=1:ny)` + L1D-blocked (`IB=256`) AVX-512 CPU SIMD and a single 128B-aligned low-VGPR GPU kernel.
- Added Row-Bundled Doubly-Padded SoA 3D D3Q19 LBM `f(ldx, 0:18, ldy, nz)` (`lbm3d_opt_ldx`, `lbm3d_opt_ldy`, `lbm3d_bench_step_opt_sp`), lifting AMD `gfx1151` `128^3` GPU throughput `2.52x` to `1130.29 MLUPS` (`85.9%` of Triad BW) and `192^3` to `1055.41 MLUPS` (`80.2%` BW).
- Eliminated `132.8 MB` of dead copies, 128B-aligned FTCS diffusion, and tuned occupancy-matched bit-exact `W = 2` VGPR-wavefront GPU MAC (`0.00E+00` drift) across all GPU tiers `>= 250K` cells.
- Measured new verified records on AMD Ryzen AI Max+ PRO 495 + Radeon 8065S (`gfx1151`): CPU 1T SwirlMark `1768 -> 2904`, CPU 16C SwirlMark `8328 -> 16557` (`Ref 512` LBM `6651.9 MLUPS`, 4K MAC `1495.5 MCUPS / 180.3 FPS`), and AMD GPU SwirlMark `7639 -> 12587` (`10.87x` vs 1T, 4K MAC `881.6 MCUPS / 106.3 FPS`, 4K LBM `1493.0 MLUPS / 180.0 FPS`).

### Wave 40: 2D Compressible Euler Shock-Capturing Gas Dynamics & Optical Schlieren
- Added `src/core/swirltran_euler.f90`: 2D ideal-gas compressible Euler finite-volume solver using MUSCL generalized-minmod reconstruction, HLLC contact-resolving Riemann flux, Hu-Adams-Shu (2013) positivity-preserving fallback, SSP-RK2 adaptive CFL, rigid mirror solid obstacles, and Optical Schlieren / Density / Mach / Pressure views with sub-pixel anti-aliased brushed-titanium obstacle RGB rendering.
- Wired `swirltran euler` / `shock` / `mach` / `schlieren` / `bubble` / `blast` / `riemann` / `sod`, Studio Act XV (`ART_ACT_EULER`, `ART_NUM_ACTS = 15`), `scenarios/euler.nml`, `docs/media/swirltran-euler.png`, and `test/check_euler.f90` (#43: exact 1D Sod shock tube `L1(400)=2.49E-3`, 2D Shu isentropic vortex 2nd-order convergence `p=2.39/2.64`, Sedov cylindrical blast symmetry `8.88E-15`, Mach-3 bow shock `rho_nose/rho_inf=3.95`, 0 repairs).

### Wave 41: Multi-Material 24-Bit RGB Renderers, Blue Marble Lighting & Probe, Live LIC & Unified TUI Chrome
- Added 24-bit multi-material RGB renderers and live terminal/APNG/HiDPI PNG output for 3D volumetric vortex rings (`fluid3d_render_rgb` dual-channel amber-gold vs electric-cyan + 3D Blinn-Phong gradients), coastal tsunami run-up (`shore_render_rgb` with C0-smooth hillshaded terrain, elevation contours, persistent wet-sand high-water mark `max_h_land`, and foaming overland bore), thermal Lava Lamp (`lava_render_rgb` with analytic sub-pixel glass vessel, C0-smooth glossy blackbody wax normals, and halogen glow), and direct RGB APNG streaming (`apng_add_rgb_frame` + optional `pad` in `apng_begin`).
- Upgraded `swirltran_earth` with five physical lighting upgrades (sun-weighted exterior Rayleigh limb + warm amber twilight cusps, Blinn-Phong ocean specular glint occluded by clouds, organic FBM lowland/coastal nightside city lights occluded by `(1 - cl_a)^2`, solar-projected cloud shadows on Globe and 2D Map + smooth Katrina cloud shadow, and polar graticule clamp `|lat| <= 75 deg` + spectral celestial starfield), plus smooth zoom (`+/-`, mouse wheel, `0.6x..3.5x`), full `+/-89.5 deg` pole tilt, click-to-inspect telemetry (`earth_screen_to_latlon`, `earth_probe_point`, `earth_format_probe`), `e` hazard-beacon cycling, and `r` reset.
- Wired live animated Line Integral Convolution (`--lic`, live `l`/`c`/`e` toggles for LIC, contours, and 2.5D relief) and unified `write_modern_frame` / `write_modern_rgb_frame` so the 2026+ TUI status bar and floating `Tab` Command Palette remain live across all RGB and flow-overlay modes.
- Refreshed showcase PNGs/GIFs (`swirltran-3d.png`, `swirltran-runup.png`, `swirltran-lava.png`, `swirltran-studio-tui.png`, and `swirltran-earth-*`) and synced manifests and docs to `v1.7.0`.

## [1.6.0] - 2026-12-15

### Wave 33: Blue Marble Earth, Real Weather & Katrina Tracks, Lava Lamp, and Mountain-Valley Tiling
- Upgraded `swirltran_earth` with natural Blue Marble biomes, 3D hillshaded topography, ocean bathymetry, real Open-Meteo global atmosphere replay (`scenarios/global_weather_sample`), and single-disaster real NOAA NHC HURDAT2 tracks (`swirltran earth --storm KATRINA`).
- Added coupled Cahn-Hilliard + Boussinesq two-phase Lava Lamp (`src/core/swirltran_lava.f90`, Studio Act XIII, `test/check_lava.f90` #40) and unified CPU + GPU `tools/swirlmark.sh` runner.
- Added Mountain-Valley Diamond-Tiled Split Red/Black MAC (`steps_diamond_dc_f32`) and low-VGPR device-resident LBM (`lbm_dc_opt_sp`), reaching `8328` CPU Multi-Core SwirlMark (`180.9 FPS` at 4K MAC on 16C Zen 5).

### Wave 34: True 3D D3Q19 Lattice Boltzmann Fluid Solver & Volumetric Raymarcher
- Added `src/core/swirltran_3d.f90`: full 3D D3Q19 BGK + Guo (2002) forced Lattice Boltzmann solver (`vortex_rings`, `plume`, `shear_wave`, `poiseuille`), trilinear 3D semi-Lagrangian dye advection, 3D vorticity magnitude `|curl u|`, and Kay-Kajiya Beer-Lambert volumetric raymarcher with directional self-shadowing and wireframe cube.
- Wired `swirltran 3d` / `plume3d` / `bench 3d`, Studio Act XIV (`ART_ACT_VORTEX3D`), `scenarios/vortex3d.nml`, `docs/media/swirltran-3d.png`, and `test/check_3d.f90` (#41). Measured `852.37 MLUPS` (`3,251.5 FPS`, `50.5x` vs 1T) at `64^3` and `582.25 MLUPS` (`82.3 FPS`) at `192^3` (7.08M voxels) on AMD GPU `gfx1151`.

### Wave 35: Audusse (2004) Well-Balanced Wetting/Drying Shoreline & Coastal Tsunami Run-Up
- Added `src/core/swirltran_shoreline.f90`: 2D finite-volume shallow-water solver with Audusse et al. (2004) Hydrostatic Reconstruction, MUSCL minmod slopes on wet interiors, HLL Riemann flux with dry-bed wave speeds, SSP-RK2 (Heun) adaptive CFL preserving strict `h >= 0` with zero artificial floor, and semi-implicit Manning bed friction.
- Wired `swirltran runup` / `shoreline` (including `--terrain FILE.asc`), `scenarios/runup.nml`, `docs/media/swirltran-runup.png`, and `test/check_shoreline.f90` (#42: emerging dry island lake-at-rest `1.11e-16`, Ritter 1892, Thacker 1981 bowl, and Cascadia `.asc` coastal run-up).

### Wave 36: 24h Animated Live Global Weather, USGS/NASA EONET Hazard Beacons & Spherical Barotropic Step
- Upgraded `tools/swirltran_fetch.py` with `open-meteo-earth --hours 2..48` multi-frame forecast loops (`SWRLPK01`, `nt = hours`, `dt_s = 3600`) plus zero-API-key `usgs-quakes` (USGS M4.5+ GeoJSON) and `nasa-eonet` (NASA EONET v3 volcanoes, severe storms, wildfires) adapters writing Fortran `&earth_events` namelists.
- Upgraded `src/core/swirltran_earth.f90` with smooth linear time-interpolated `earth_attach_atmosphere_series`, pure-Fortran `earth_read_events_nml` / `--events` pulsing beacon overlays (`scenarios/global_events_sample.nml`, `docs/media/swirltran-earth-events.png`), and prognostic RK2 spherical barotropic transport (`earth_step_barotropic`, 2nd-order ratio `3.98`).

### Wave 37: Bit-Exact GPU VGPR-Wavefront MAC, Kitty Animation Frames, Sixel Palette Reuse & Modular App CLI
- Added cache-aware bit-exact (`0.00E+00` drift) pure-scalar `W = 2` Overlapped 2.5D VGPR-Wavefront RB-SOR (`sor_gpu_scalar_w2_f32`) in `src/core/swirltran_bench.f90` for out-of-cache GPU grids (`>= 4.5M` cells), eliminating the 4K cache cliff on AMD `gfx1151` (`484.7` -> `760.64 MCUPS` / `91.7 FPS`, `106% BW`, `16.59x` vs CPU 1T) and setting a new AMD GPU SwirlMark record of `7639` (`7.07x` vs CPU 1T).
- Upgraded `src/term/swirltran_gfx.f90` with Kitty native in-place root animation frame replacement (`a=f,r=1,X=1`) and animation control (`gfx_build_kitty_anim_ctrl`), dense Sixel color register compaction (`0..n_used-1`), and persistent Sixel palette reuse (`gfx_build_sixel_palette_init` + `emit_palette=.false.`).
- Modularized `app/main.f90` by extracting cohesive standard Fortran 2018 CLI modules: `app/swirltran_cli_util.f90`, `app/swirltran_data_cli.f90`, and `app/swirltran_noaa_cli.f90`.

## [1.5.0] - 2026-12-14

### Wave 29: Low-Power Pacing, SSH Bandwidth Governor, OKLab Optics & Pure-Fortran DEFLATE PNG / Delta GIF
- Added `--eco` low-CPU pacing (POSIX `stty min 0 time 1` kernel-blocking wait during pause/eco mode), `--scale tiny` (`64x36`), `--quant-step N`, `--dither`/`--no-dither`, closed-loop SSH bandwidth adaptation (`renderer_adapt_bandwidth`), lazy display-optics allocation, and diffed RGB half-block rendering (`renderer_build_rgb_frame`) across `quad` and `earth`.
- Upgraded `swirltran_palette` with a continuous-hue OKLab `thermal` spiral, dual-radius CRT TIR halation bloom, and ordered Bayer + Interleaved Gradient Noise dithering; completed `DISPLAY_LCD`, `DISPLAY_VECTOR`, and `DISPLAY_CRT` optics across both 3D Globe and 2D World Map projections in `swirltran_earth`.
- Implemented a 100% pure-Fortran RFC 1951 Fixed-Huffman LZ77 DEFLATE compressor with adaptive None/Sub/Up/Paeth PNG row filtering (`swirltran_png`, 3.6x to 60x smaller PNGs), streaming dirty-rectangle delta GIF89a (`swirltran_gif`, `--record-gif`, `swirl_gif_open/frame/close`), and linear-light LUT interpolation in `write_cinema_png`.

### Wave 30: Pure-Fortran Inline Graphics, Flow Visualization & 3D Earth Polish
- Added `src/term/swirltran_gfx.f90` implementing pure-Fortran Kitty Graphics Protocol (chunked Base64 compressed PNG), Sixel RLE (232-color Bayer-dithered), Unicode 13 Sextants (2x3), and Unicode Braille (2x4) via `--gfx auto|half|sextant|braille|sixel|kitty`.
- Added `src/core/swirltran_flowviz.f90` with animated RK2 Line Integral Convolution (LIC), anti-aliased iso-contours (`--contours`), and 2.5D Lambertian + Blinn-Phong relief shading (`--shade`).
- Upgraded `swirltran_particles` with an 8-vertex trail ring buffer and tapered anti-aliased RGB particle ribbons; added 23.4 deg solar declination tilt, ocean sun glint, and nightside city lights to synthetic `swirltran_earth` layers; added inline OKLab colorbar and sparkline widgets to `swirltran_tui`.

### Wave 31: Scientific CLI, Pure-Fortran NetCDF-3 / VTK / Raw Binary Interop & 5-Smooth FFT
- Added `src/core/swirltran_fft.f90` (5-smooth mixed-radix 2/3/5 Stockham FFT, Makhoul O(N log N) DCT-II, and 2D power spectrum), `src/core/swirltran_netcdf.f90` (pure-Fortran NetCDF-3 `CDF-1`/`CDF-2`/`CDF-5` reader and `CDF-1` writer, Legacy VTK reader/writer, raw binary stream reader, and `.npy`/`.csv`/`.asc` exporters), and `src/core/swirltran_analysis.f90` (distribution stats, field diff + 3-panel diff PNG, 1D slices, and 2D radial spectrum).
- Added 1-word scientific CLI subcommands: `info`, `stats`, `diff` (`--tol`, `--screenshot`), `slice` (`--slice-x`, `--slice-y`, `--probe`), `spectrum`, and `export`, plus `--vmin`, `--vmax`, `--log`, `--watch`, `--raw` (`--shape`, `--dtype`, `--order`, `--endian`, `--skip-bytes`), `--json`, `--csv`, `--var`, `--all-frames`, and `--seed` (also wired to namelist `scfg%seed`).
- Added `swirl_save_diff_png` to `swirltran_viz` and `fit_terminal=.true.` auto-resampling for arbitrary/odd grids to `swirl_live_open`.

### Wave 32: 4K O(N log N) Spectral Solvers, Preallocated Multigrid, Production SIMD LBM & 2D-Tile Coarrays
- Integrated 5-smooth O(N log N) FFTs into `swirltran_pressure` (supporting all even 5-smooth grids for both `BC_WALL` and `BC_PERIODIC`, with automatic FFT dispatch above 65,536 cells), `swirltran_vorticity`, and `swirltran_jupiter`, and raised `MAX_GRID_DIM` from `2048` to `4096`.
- Replaced recursive multigrid heap allocations with an iterative preallocated `mg_level_t` hierarchy and 2D `do concurrent` sweeps; eliminated per-step heap allocations in vorticity confinement and `swirltran_reduce` pairwise sums.
- Promoted the branch-free flat-array `do concurrent` interior kernel into production `lbm_step`, restored pure 2D `do concurrent` multi-core/GPU scaling across all grid sizes in `swirltran_bench`, added `[profiles.release_native]` (`-O3 -march=native`), upgraded `mac_coarray_solver.f90` to point-to-point `sync images` + `co_sum`/`co_max`, and added `experiments/coarray/lbm_coarray_solver.f90` (2D-tile coarray D2Q9+D2Q5 LBM with 1 halo exchange per step).

## [1.4.0] - 2026-12-14

- Install or update the latest verified binary and examples with one shell or PowerShell command. Bundled examples work outside the checkout, with local files taking precedence.
- Run `swirltran swirlmark` for the six-tier benchmark. The help, scorecard, display wall and Fortran API use the same name. Existing command aliases and Fortran imports remain compatible.
- Click any of eight README animations to see a full-size loop. Both global views animate. The offline Fortran capture now writes GIF89a previews and full-size images alongside the original PNGs and APNGs.

## [1.3.1] - 2026-12-14

- Replay starts at the requested one-based frame and respects the frame limit. Queries and analysis report out-of-range selections instead of silently substituting a frame or field.
- Capture commands reject conflicting filenames and unsupported output requests before writing. Earth reports unknown projection, layer and disaster names.
- NumPy imports validate metadata and payload length before allocating a scene, stream data in blocks and preserve all 1,000 supported frame labels. The native CSV reader rejects mixed numeric and text first rows. The optional Python converter also preserves long frame lists and checks array bounds.
- Grid imports record source SHA-256 and scene checksums. The viewer, analysis and globe agree on the exact missing-data code. Newly generated packs report the running version.
- PNG verification streams chunk checksums through a 32 KiB buffer and rejects incomplete animations, invalid frame bounds, invalid pixel formats and misplaced image data.

## [1.3.0] - 2026-12-14

- Shallow-water diagnostics now measure geostrophic imbalance, raw depth minima, clipped cells and added volume. A repaired run cannot receive a passing conservation verdict.
- Independent rectangular MAC and planetary vorticity tests check signed orientation, pressure, phase motion and refinement. See [verification and limits](docs/math/verification.md).
- The optional Open-Meteo adapter validates provider units, positions and valid times, publishes complete modeled snapshots and scopes authentication to its intended origin.
- Earth maps now wrap cell centers, hatch missing coverage and show data provenance in terminal and PNG exports. Imported fields exclude synthetic trails and disasters.
- All standalone fluid scenes support `--record-apng`. The CLI rejects identical still and animation output paths.
- CI verifies actual two-frame captures and measures line coverage across the library and executable with an 80% minimum.

## [1.2.1] - 2026-12-08 (Bug Hunt, Optical Earth Polish, 10x Faster 4K PNGs & SwirlMark Boost)

### Performance Optimizations (100% Standard Fortran 2018)
- **Zero-Allocation Preallocated Terminal Buffers (`app/main.f90`, `src/term/swirltran_tui.f90`):** eliminated `O(N^2)` per-cell string reallocations in `run_earth_mode` and `run_quad_mode` (replacing with fixed preallocated buffers, SGR run-length elision, and space elision for uniform space cells) and eliminated double full-frame string copying in `tui_write_frame_with_chrome`.
- **~10x Faster 4K PNG Encoding & Verification (`src/core/swirltran_png.f90`):** replaced bit-by-bit CRC-32 with a compile-time 256-entry IEEE 802.3 lookup table + streaming `crc32_update`, upgraded Adler-32 to 5552-byte chunked deferred modulo, and streamed scanlines directly into stored deflate blocks without allocating intermediate `raw` or `crc_in` full-image buffers (~50 MB less RAM at 4K UHD).
- **Unit-Stride Split Red/Black Wavefront RB-SOR & LBM Optimizations (`src/core/swirltran_bench.f90`, `src/core/swirltran_lbm.f90`):** packed `p` and `div` into contiguous `(nx/2, ny)` Red and Black planes for 100% unit-stride SIMD `do concurrent` sweeps inside the L2 diagonal wavefront (`Ref 512` through `4K`, `f32` & `f64`, bit-exact `0.00` drift); replaced `O(nx*ny)` LBM boundary peel with 4 perimeter edge loops, factored repeated FLOPs, and switched production `lbm_step` to O(1) `move_alloc` buffer swaps.
- **5x Faster 3D Earth & HiDPI Coastlines (`src/core/swirltran_earth.f90`):** single-pass `land_mask` (1 PIP/pixel instead of 5), simplified trig-free orthographic inverse projection, and hoisted 3D unit-vector dot products for active disasters.

### Visual Polish (`src/core/swirltran_earth.f90`, `src/core/swirltran_png.f90`)
- **Optical 3D Earth Rendering:** sub-pixel anti-aliased planet limb silhouette, day-weighted sapphire Rayleigh halo with warm amber-coral twilight terminator scattering, polar ice-cap tinting, smoothstep Hypercane eyewall + logarithmic spiral rainbands, night-brightened emerald-to-violet Carrington aurora curtains, coastal breaking-foam glow on Mega-Tsunami waves, and resolution-scaled soft wind streamlines.
- **Silky 4K Cinema & Crisp SDF Typography:** upgraded `write_cinema_png` to 4-tap Catmull-Rom bicubic upsampling + continuous OKLab LUT interpolation + subtle deterministic dithering, switched SDF text blending to gamma-2.0 linear light (`sqrt`), added elevated drop shadows to Earth/Cinema telemetry cards, updated the Studio badge to `v1.2`, and added `[`, `]`, `!`, `#`, `*`, `;` SDF glyphs.

### Bug Fixes (Deep Codebase Audit)
- Fixed uninitialized `lat_r` in 2D World Map HiDPI coastline rendering (`src/core/swirltran_earth.f90`), spurious South Pole coastline ring, globe drifter jump streak (`dx=0; dy=0`), `atan2(0,0)` pole/storm-center guards, missing 2D Map LCD/Vector optics, and North-South inversion + NODATA handling in `earth_attach_grid`.
- Fixed unstoppable infinite loop in `run_quad_mode` (`--seconds` / non-TTY), 60-second wait before `swirltran earth --4k` / `--screenshot` export, uninitialized `f1..f4` on frame-0 `s` snapshot, pause/lag catch-up burst in `run_earth_mode` & `run_quad_mode`, scroll-wheel drag interference, CLI `theme_id`/`display_prof` initialization order, auto-capped PNG scale for `1080p`/`1440p`/`4k` screenshots, odd-height `.csv`/`.npy`/`.asc` padding in `swirltran open`, narrow-terminal status bar/palette overflow, and invisible palette key hijack in `run_scene_replay`.
- Fixed 32-bit overflow on crafted `.npy` v2/v3 header lengths, CSV Pass 1/Pass 2 header consistency + CRLF blank lines + trailing empty cells, and `asc_read_grid` `xllcenter` detection in `src/core/swirltran_ingest.f90`.

## [1.2.0] - 2026-12-08 (3D Spinning Global Weather Viewer, Auto-Hiding Cinema HUD & Accessible CLI Help)

### 3D Spinning Global Weather Viewer (`swirltran earth` / `weather` / `globe`, `src/core/swirltran_earth.f90`)
- **Dual-Projection Planetary Weather Lab:** launches a live spinning **3D Orthographic Earth Globe** with atmospheric Rayleigh limb glow, day/night solar terminator shading, 30-degree lat/lon graticule, and built-in pure-Fortran world continental coastlines (`p` toggles seamlessly between **3D Globe** and **2D Equirectangular World Map**; Left/Right/Up/Down or Mouse Drag spins Earth anywhere).
- **Verified Spherical Atmospheric Physics (`test/check_earth.f90`, 34th test suite):** implements the exact **Williamson et al. (1992) Test Case 6 Rossby-Haurwitz (1940)** non-divergent spherical planetary jet stream (`div_S(u,v) = 0`, exact analytical vorticity `zeta = lap_S(psi)`), exact antisymmetric spherical Coriolis `f(phi) = 2 * Omega * sin(phi)`, hemispheric-signed synoptic cyclones (counter-clockwise in NH, clockwise in SH), equatorial ITCZ + advected cloud/moisture deck, 2m temperature, relative vorticity, and 560 RK2 spherical wind-stream drifters (`l` cycles Wind Jets -> IR Clouds -> Temp 2m -> Vorticity; `o` toggles streamlines).
- **Real Global Dataset Draping & Live Fetcher (Zero Network in Fortran):** `swirltran earth <file|pack>` drapes any local equirectangular `.npy`, `.csv`/`.tsv`, `.asc`, or `SWRLPK01` dataset (ERA5 / WeatherBench 2 / NOAA GFS / Open-Meteo) straight onto the spinning 3D globe; optional `tools/swirltran_fetch.py fetch open-meteo-global` fetches free zero-key live global weather snapshots outside Fortran.
- **SimCity-Style Planetary Disasters (`1..6`, `x` random, `c` clear, `--disaster`):** unleash 6 physically modeled disasters live on the spinning 3D globe or 2D world map: `1` **Cat-5 Hypercane** (`95 m/s` hemispheric-signed eyewall vortex), `2` **Asteroid Impact** (spherical Lamb acoustic-gravity shockwave expanding at `310 m/s` to the antipode + superheated ejecta dome), `3` **Supervolcano Eruption** (caldera + downwind stratospheric ash ribbon + volcanic winter cooling), `4` **Polar Vortex Collapse** (SSW jet amplification + Arctic outbreak lobes), `5` **Carrington X45 Solar Storm** (shimmering emerald-violet auroral curtains down to `35 deg` latitude), and `6` **Mega-Tsunami Ring** (deep-ocean gravity wave trains racing across open ocean and stopped at land coastlines).
- **HiDPI & 4K UHD Earth Export (`docs/media/swirltran-earth-globe.png`, `docs/media/swirltran-earth-disasters.png`):** `write_earth_showcase_png` in `src/core/swirltran_png.f90` exports crisp pure-Fortran 3D Earth globe PNGs with SDF telemetry cards at `1120x640` or `3840x2160` (`--4k`).

### Auto-Hiding Cinema HUD Everywhere (`app/main.f90`, `src/term/swirltran_tui.f90`)
- **Pure Borderless OLED Viewing by Default:** across Studio (`swirltran play`), all 12 standalone physics solvers, the 4-PDE Quad Command Wall (`swirltran quad`), and the 3D Global Weather Viewer (`swirltran earth`), the bottom status bar appears for 4 seconds on launch, scene switch, or input and then vanishes cleanly into borderless full-screen fluid art.
- **Instant HUD Toggle (`h`):** cycles `Auto-Hide (4s) -> Pinned -> Equation Placard -> Zen Hidden` live; `--hud` pins the HUD permanently and `--no-hud` starts hidden.

### Accessible Topic-Focused CLI Help & Typo Suggestions (`src/term/swirltran_tui.f90`, `app/main.f90`)
- **Breathable 1-Screen Quickstart (`swirltran --help` / `swirltran help`):** scannable overview grouped by intent with focused topic guides (`swirltran help scenes|studio|optics|bench|data|all` and `--help-all`) and zero-ESC screen-reader prose under `NO_COLOR=1` or `--plain`.
- **Pure-Fortran "Did You Mean?" Hints (`tui_suggest_command`):** Levenshtein distance (`<= 2`) suggestion on mistyped commands and scenes, verified in `test/check_tui.f90`.

## [1.1.0] - 2026-12-08 (SwirlMark 4K Benchmarks, SDF Typography & Universal Data Hub)

### Pure-Fortran Anti-Aliased SDF Typography & Frosted-Glass Showcase (`src/core/swirltran_png.f90`)
- **HiDPI Studio UI Showcase (`docs/media/swirltran-studio-tui.png`):** upgraded `write_studio_tui_png` to a `960x612` bilinearly upsampled fluid canvas with a 3-pass separable frosted-glass backdrop blur, soft elevated SDF drop shadows, luminous phosphor accents, keycap pills, and a pure-Fortran anti-aliased Signed Distance Field (SDF) geometric monospace typeface (`A-Z`, `a-z`, `0-9`, punctuation, and vector arrows) with zero external fonts or libraries.
- **4K UHD Cinema Export (`--4k out.png`, `--cinema`):** added `write_cinema_png` supporting smooth bilinear upsampling up to `3840x2160` (`4K UHD`) with subtle cinema vignette and translucent SDF corner placard across all 12 solvers and dataset replays.
- **Pure-Fortran Benchmark Scorecard PNG (`write_bench_card_png`):** `swirltran swirlmark --screenshot card.png` exports a `960x560` dark-obsidian + phosphor scorecard PNG (`docs/media/swirltran-bench-card.png`).

### SwirlMark Multi-Resolution Benchmark Mode (`src/core/swirltran_bench.f90`)
- **6-Tier Resolution Stress Ladder (`swirltran swirlmark` / `--can-it-run` / `--ladder`):** benchmarks both MAC RB-SOR20 Navier-Stokes and D2Q9+D2Q5 Thermal Lattice Boltzmann (`do concurrent` real32, validated against `explicit_loop`) across `Retro CRT (160x96)`, `Ref 512 (512x512)`, `720p HD (1280x720)`, `1080p FHD (1920x1080)`, `1440p QHD (2560x1440)`, and `4K UHD (3840x2160)`, reporting SwirlMark score, real-time equivalent FPS, STREAM triad memory bandwidth ceiling, JSONL export, and Verdict tier (`RETRO CRT READY` through `4K EXASCALE READY`).
- **Simultaneous 4-PDE Quad-Physics Command Wall (`swirltran quad`, `docs/media/swirltran-quad-showcase.png`):** evolves 4 completely different verified PDEs simultaneously (Jupiter zonal jets in Amber, Gulf Stream double-gyre in full-spectrum Thermal, Rayleigh-Taylor plumes in Emerald P31, and Kelvin-Helmholtz billows in Glacial Ice) in a single live multi-palette 2x2 terminal frame or HiDPI `1120x688` pure-Fortran showcase PNG (`write_quad_showcase_png`).
- **Pure-Fortran 2018 SIMD & Cache-Wavefront Speedup:** added branch-free boundary-peeled SIMD `do concurrent` LBM (`lbm_dc_opt_sp`/`dp`, **5.2x faster** on AVX2: `103.6 MLUPS` / `49.1 fps` at 1080p on 1 single core!) and bit-exact L2-cache temporal wavefront RB-SOR (`rbsor_wavefront_f32`, **+42% faster** at 4K UHD), lifting single-core Ryzen 9 5950X SwirlMark from `444` to **`924` (+108%)**.
- **Native Multi-Resolution up to 4K Everywhere:** lifted all solver, scenario, renderer, and scene-pack dimension caps cleanly to `4096x4096` (`retro`, `720p`, `1080p`, `1440p`, `4k`).
- **Measured Hardware Roofline (`docs/benchmarks.md`, `docs/gpu-results.md`):** recorded 6-tier `Retro -> 4K` benchmarks on AMD Ryzen 9 5950X (`gfortran 16.2.0 -O3 -march=native`, `49.1 FPS` LBM at 1080p, `12.5 FPS` at 4K, SwirlMark `924`) vs NVIDIA GeForce RTX 4090 24 GB (`567.1 FPS` MAC / `901.0 FPS` LBM at 4K UHD, `903.2 GB/s` triad, SwirlMark `45,222`).

### Universal Zero-Dep Data Ingest & Extensible Hugging Face Adapter Hub
- **Native Pure-Fortran `.npy` & `.csv`/`.tsv` Readers (`src/core/swirltran_ingest.f90`):** parses NumPy `.npy` v1.0/v2.0/v3.0 tensors (2D/3D/4D, float32/float64, C-order and Fortran-order, NaN -> NODATA) and universal gridded `.csv`/`.tsv` matrices directly in pure Fortran 2018 (`--import-npy`, `--import-csv`).
- **One-Word Universal Opener (`swirltran open <path>` & `swirltran import <file>`):** automatically detects and opens `.npy`, `.csv`/`.tsv`, `.asc`, `SWRLPK01` scene packs, NOAA HURDAT2, NDBC buoy, and SWPC geomagnetic archives without flag memorization.
- **Extensible Dataset Adapter Hub (`tools/swirltran_fetch.py`):** modular Python adapter registry strictly outside `fpm build` with built-in adapters for Hugging Face *The Well* (`hf-the-well`), *PDEBench* (`hf-pdebench`), *WeatherBench 2 / ERA5* (`weatherbench2`), generic Hugging Face Hub (`hf-generic`), NOAA live feeds (`noaa-hurdat2`, `noaa-ndbc`, `noaa-swpc`), local home grids (`local`), and custom `--adapter-file` user plugins.

## [1.0.0] - 2026-12-08 (Stable 1.0 Release: Unified 2026+ Pure-Fortran TUI Studio)

### Unified 2026+ TUI Across All Solvers & Live Controls
- **Unified Studio Chrome Everywhere:** all 12 standalone specialized solver loops (`smoke`, `clouds`, `thermal`, `karman`, `cyclone`, `kh`, `rt`, `fujiwhara`, `gyre`, `jupiter`, `shallow-water`/`tsunami`, `lbm`), including `--terrain`, `--scenario`, and custom dimensionless-parameter runs, now share the 2026+ phosphor Studio Status Bar, transient toast pills, and floating `Tab`/`?` Look & Optics / Controls Command Palette with keyboard and SGR 1006 mouse click support.
- **Live Scene Reset & Speed Controls:** added `r` (reset and re-seed active scene cleanly) and `[` / `]` (step live playback speed across `10, 15, 20, 30, 45, 60 fps` with toast confirmation) in Studio mode.
- **Pure-Fortran Studio TUI Showcase (`docs/media/swirltran-studio-tui.png`):** added `write_studio_tui_png` in `src/core/swirltran_png.f90` (translucent rounded glass compositing and a crisp 5x7 bitmap pixel font in 100% pure Fortran 2018), generated by `--capture-readme`, CRC-32 verified in CI, and featured in `README.md` and `docs/gallery.md`.
- **Stable `v1.0.0` Milestone:** promotes `swirltran` to `1.0.0` across `fpm.toml`, `CITATION.cff`, `app/main.f90`, and 3-OS clean-host-verified GitHub Release archives (`Linux x86_64`, `macOS arm64`, `Windows x86_64`, plus `SHA256SUMS.txt`), backed by 33 pure-Fortran verification suites across GCC 16.2.0 and LLVM Flang 22.1.8.

## [0.10.0] - 2026-12-08 (Wave 23: 2026+ Modern TUI Studio & Zero-Flag CLI)

### 2026+ Pure-Fortran TUI Studio (`src/term/swirltran_tui.f90`)
- **Floating Command Palette (`Tab` or `/`):** centered rounded-corner (`╭─╮│╰─╯`) modal overlay rendered in 100% standard Fortran 2018 over the live fluid canvas inside a single atomic DEC 2026 synchronized burst, with 3 tabs (**Scenes**, **Look & Optics**, **Controls**), arrow/`j`/`k`/`Enter`/`Esc` keyboard control, and SGR 1006 mouse click selection & outside-click dismiss.
- **Modern Studio Status Bar:** phosphor-styled bottom bar with live status indicator, OKLab theme/optics/drifter/lock badges, gallery progress bar (`━━━╸───`), clickable quick-action hitboxes, transient diamond toast pills, and 3-way `h` cycling (*Studio Bar -> Equation Placard -> Zen Full-Bleed*). Enabled by default on live interactive color terminals (`--no-hud` to hide).
- **Rounded-Box CLI Welcome Dashboard & Catalog:** running `swirltran` with no arguments, `swirltran list`, or `swirltran --help` displays a crisp OKLab rounded-box card in color terminals and spotless zero-ESC ASCII in `--plain` / `NO_COLOR=1` mode.

### Zero-Flag CLI Ergonomics & 2026 Terminal Auto-Detection
- **1-Word Commands & Scene Shortcuts:** `swirltran play`, `swirltran jupiter`, `swirltran gyre --theme thermal`, `swirltran rt --display crt`, `swirltran hurdat2`, `swirltran buoy`, `swirltran solar`, `swirltran bench`, `swirltran list`, `swirltran themes`, and `swirltran menu` work out of the box with zero environment-variable prefixes and bundled NOAA archive defaults. All classic `--preset`, `--demo`, and `--art` flags remain 100% backward compatible.
- **Seamless Unified Studio:** launching any standard live simulation directly (e.g. `swirltran jupiter`) enters the interactive Studio locked on that scene (with drifters active on `jupiter` and `gyre`), so you can switch scenes, themes, optics, or enable gallery auto-cycle (`a`) live via `Tab` without restarting.
- **2026+ Truecolor & Real Terminal Size Auto-Detection:** auto-enables 24-bit OKLab truecolor across Ghostty, Kitty, WezTerm, Alacritty, iTerm2, Warp, Rio, Foot, Konsole, VTE, VS Code, Zed, Cursor, and Windows Terminal (`WT_SESSION`), adds `--color auto|truecolor|256|plain`, decodes ANSI CSI/SS3 arrow/Home/End/PgUp/PgDn keys (`parse_ansi_key_seq`), and auto-fits live sessions via `COLUMNS`/`LINES` + hardened POSIX `stty size < /dev/tty` (`tty_query_size`).
- **Verification (33 Pure-Fortran Test Suites):** added `test/check_tui.f90` covering terminal color detection, ANSI navigation key parsing, Command Palette keyboard/mouse state machines, status-bar hit-testing, rounded-box rendering, zero-ESC plain safety, and CWE-150 control-byte sanitization, plus `swirltran_tui` seam enforcement in `test/check_hygiene.f90`.

## [0.9.0] - 2026-12-08 (Waves 0 through 22)

### Physics Solvers and Verified Analytical Oracles (32 Pure-Fortran Test Suites)
- **2D Incompressible MAC Smoke (`--demo smoke`):** staggered MAC grid, RK2 clamped MacCormack advection, exact `real64`-basis DCT-II, pure-Fortran radix-2 FFT + Makhoul DCT-II, stride-2 RB-SOR, and obstacle-masked geometric multigrid V(2,2), verified by Ghia-Ghia-Shin (1982) lid-driven cavity at `Re = 100` (`0.15%` L2) and `Re = 400` (`0.71%` L2).
- **Dry Rayleigh-Benard Convection (`--preset thermal`):** exact discrete MAC onset `Ra_c^h` within `0.24%` and Shraiman-Siggia Nusselt triad within `3.1%`.
- **Moist Cumulus Clouds (`--demo clouds`):** Bolton (1980) `e_s(T)`, 4-step exact-derivative Newton saturation adjustment (`0.058 K` parcel adiabat, `7.8e-17` `q_t` drift), Kessler warm rain, and diurnal cycle.
- **Lattice Boltzmann (`--demo lbm`):** pull-fused SoA D2Q9 BGK + D2Q5 thermal solver with Guo (2002) body forcing (`0.09%` viscosity, `0.37%` Poiseuille, `0.25%` RB onset agreement vs MAC).
- **von Karman Vortex Street (`--preset karman`):** masked circular cylinder (`Re = 20` symmetry `4.32e-7`, `Re = 100` shedding `St = 0.1737`).
- **Barotropic Vorticity, Fujiwhara Merger, and Jupiter Banded Zonal Jets (`--preset cyclone`, `--preset fujiwhara`, `--preset jupiter`):** Arakawa (1966) energy/enstrophy-conserving Jacobian (`<= 7.6e-18`), exact periodic spectral Poisson solve, biharmonic hyperviscosity (`1.55e-13`), Rossby phase velocity (`1.43e-7`), Melander-Zabusky-McWilliams critical merger (`d/R0 = 3.3`), spontaneous Rhines (1975) zonostrophic jet emergence (`0.719` vs `0.421`), and Marcus (1988) Great Red Spot & Oval BA shear-band vortices.
- **Kelvin-Helmholtz Stratified Shear (`--preset kh`):** Miles-Howard (`Ri_c = 1/4`) breaking billow rollup (`72.3x` vs `1.00x`).
- **Rayleigh-Taylor Heavy-over-Light Plumes (`--preset rt`):** Chandrasekhar (1961) viscous linear growth (`4.84%`, `dmass = 2.9e-9`).
- **Gulf Stream Ocean Double-Gyre & Lagrangian Drifters (`--preset gyre`, `--particles`):** Stommel (1948) exact western boundary current (`0.298%` L2, `11.01x` westward intensification) + 2nd-order RK2 fluorescent particle drifters (`p = 2.00`).
- **Rotating Shallow-Water & Variable-Bathymetry Tsunami (`--preset shallow-water`, `--preset tsunami`):** Sadourny (1975) energy-conserving C-grid (`5.94e-10` Poincare dispersion, `0.00` lake-at-rest, `1.434x` Green's Law shelf shoaling).

### Public Geophysical Datasets Lab (Zero API Keys, 100% Pure Fortran)
- **NOAA NHC HURDAT2 Tropical Cyclones (`--hurdat2`):** ACE, Saffir-Simpson scale, exact 24-hour Gregorian Rapid Intensification (reproducing Hurricane Patricia `185 kt / 872 hPa / +105 kt`), Holland (1980) gradient-wind `SWRLPK01` export, and looping track APNGs.
- **NOAA NDBC Ocean Buoys (`--buoy`):** `MM`-safe parser, deep-water wave power flux (`kW/m`), steepness, and Beaufort scale.
- **NOAA SWPC Geomagnetic Indices & Auroral Oval (`--solar`):** real-time/archive `DGD.txt` parser (`(8i2)` partial-day aware), NOAA G1-G5 storm classification, Starkov (1994) auroral oval latitude, and geomagnetic storm diagnostics.
- **Earth & Mars ESRI `.asc` Topography (`--terrain`, `--import-asc`):** live tsunami refraction and mountain/canyon wakes over Cascadia trench, Cascade ridge, and Mars Valles Marineris DEMs.
- **NOAA NEXRAD Radar Replay (`--replay`, `--analyze-pack`, `--query-latlon`):** fixed physical dBZ scaling, `provenance.nml` sidecar, distinct no-coverage `/` hatching, Marshall-Palmer rain rates, and FIPS 180-4 SHA-256 verification (`--sha256`).

### OLED/CRT Renderer, Adaptive Live Visuals, and 3-Line Fortran Embedding API
- **True OLED Pixel-Off Black & Physical Display Optics (`--display oled|crt|vector|lcd`, live `d` key):** all 6 sequential phosphor themes (`amber`, `green`, `p31`, `p39`, `ice`, `thermal`) start at exact `[0, 0, 0]` (`idx256 = 16`) with `max_jnd = 0.0049`, symmetric diverging phosphor persistence for `anomaly`, per-tube CRT afterglow constants (`130 ms` P31 to `550 ms` P39 radar), separable Gaussian CRT halation bloom + current-modulated scanlines + deflection vignette (`crt`), Tektronix 4010 storage-tube glowing filament edges (`vector`), BT.1886 shadow-toe lift for daylight matte panels (`lcd`), phosphor-etched HUD with clean hide clearing, DEC 2026 synchronized frames, and native Windows Terminal (`WT_SESSION`) 24-bit truecolor detection (`docs/display-optics.md`).
- **Physics-Adaptive Continuous Live Visuals:** live interactive terminal sessions run indefinitely (`--art` 12-act gallery and standalone solvers), while transient instabilities (`rt`, `kh`, `fujiwhara`, `tsunami`) monitor live domain activity and automatically re-seed or perform a smooth zero-jump transition after climax, while non-TTY/Windows/batch invocations stay strictly finite.
- **Tactile Controls & Zero-Dependency Media:** pure-Fortran SGR 1006 mouse stirring and obstacle painting, live keys (`1-9/0/-/=`, `d`, `m`, `o`, `v`, `s`, `h`, `?`, `t`, `p`, `.`, `q`), WYSIWYG display-optics PNG & looping APNG encoder + CRC-32 verifier (`--screenshot`, `--record-apng`, `--verify-png`), transient snapshot toast feedback, `&swirltran_scenario` namelist support for `display` and `atwood` with CLI override precedence, and screen-reader-friendly `--plain` / `NO_COLOR=1` output.
- **3-Line External Fortran Library Facade (`swirltran_viz`, `swirltran_live`):** generic `real32`/`real64` PNG, APNG, and SSH/Slurm-safe live terminal monitoring with optional `display=` optics and `afterglow_ms=` arguments plus runnable `example/embed_heat_demo.f90`.

### Multi-Compiler, Multi-OS, and Security Verification
- Verified across **Linux x86_64** (`GCC 16.2.0` + `LLVM Flang 22.1.8`), **macOS arm64** (`GCC 16.2.0`), and **Windows x86_64** (`MSYS2 UCRT64 GCC 16.2.0`) under default, strict `-std=f2018 -pedantic -Wall -Wextra`, and debug FPE/sNaN trap profiles.
- Four full-codebase security, numerical, and UX audits hardened path validation, global CWE-150 printable-ASCII error/HUD sanitization, strict non-list-directed parsers, anti-DoS line caps, `i64` chunk/buffer bounds, NaN/Inf safety across solvers and diverging optics, and standalone clean-host-verified 3-OS release binaries (static Linux x86_64, bundled macOS arm64 with ad-hoc signed runtime dylibs, static Windows x86_64) with combined `SHA256SUMS.txt` and tamper-rejection checks.
