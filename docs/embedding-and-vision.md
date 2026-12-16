# Using swirltran as a Fortran 2018 Library & Long-Term Vision

Most people meet `swirltran` as a luminous terminal fluid and weather simulator. Underneath the CLI, however, `src/core/` and `src/term/` form a **zero-dependency Fortran 2018 library** built with strict architectural seams (`src/core/` never touches a terminal, never calls `stop`, and never imports C or OpenMP).

That makes `swirltran` directly useful as a drop-in extension for **other Fortran scientific and HPC projects**, especially codes running over SSH on headless Linux clusters, Slurm nodes, and supercomputers where X11 forwarding, ParaView servers, or Python/matplotlib environments are slow, unavailable, or fragile.

## 1. Where swirltran Fits in Real Fortran Projects

### A. Live In-Situ SSH Monitoring of Your Own Fortran Solver
When you are SSH'd into an HPC cluster (Perlmutter, Derecho, Frontier, or a university lab server) running a 2D slice of a climate, ocean, CFD, plasma, or seismic code, you often wait hours before opening a plotting tool just to discover a boundary instability or CFL blow-up.

With `swirltran` added as an `fpm` dependency, **3 lines of standard Fortran** (`swirltran_live` and `swirltran_viz`) turn any `real32` or `real64` 2D array into a flicker-free, diff-compressed (`~5x` bandwidth reduction), perceptually uniform OKLab 24-bit half-block live monitor right inside your SSH session (and zero-ESC plain-text logging with `NO_COLOR=1` for Slurm output). See the runnable CI-tested example in [example/embed_heat_demo.f90](../example/embed_heat_demo.f90) (`fpm run --profile release --example embed_heat_demo`):

```toml
# In your project's fpm.toml
[dependencies]
swirltran = { git = "https://github.com/pueo-labs/swirltran", tag = "v2.2.0" }
```

```fortran
program monitor_my_solver
  use, intrinsic :: iso_fortran_env, only: real64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_viz, only: swirl_movie_t, swirl_save_png, &
       swirl_movie_open, swirl_movie_frame, swirl_movie_close
  use swirltran_live, only: swirl_live_t, swirl_live_open, swirl_live_draw, &
       swirl_live_close
  implicit none

  integer, parameter :: NX = 160, NY = 96
  real(real64) :: temp(NX, NY)
  type(swirl_live_t) :: view
  type(swirl_movie_t) :: mov
  type(status_t) :: st
  integer :: step

  call swirl_live_open(view, NX, NY, st, theme='thermal', display='crt', vmin=-1.0_real64, vmax=1.0_real64)
  if (.not. status_is_ok(st)) error stop 1
  call swirl_movie_open(mov, 'evolution.png', NX, NY, st, theme='thermal', display='crt', fps=12, &
       vmin=-1.0_real64, vmax=1.0_real64)
  if (.not. status_is_ok(st)) error stop 1

  do step = 1, 200
    temp = sin(0.05_real64 * step)  ! Replace with your solver field.
    call swirl_live_draw(view, temp, st, hud='my_solver live')
    if (.not. status_is_ok(st)) exit
    call swirl_movie_frame(mov, temp, st)
    if (.not. status_is_ok(st)) exit
  end do

  call swirl_live_close(view)
  if (.not. status_is_ok(st)) error stop 1
  call swirl_movie_close(mov, st)
  if (.not. status_is_ok(st)) error stop 1
  call swirl_save_png('final_frame.png', temp, st, theme='thermal', scale=3)
  if (.not. status_is_ok(st)) error stop 1
end program monitor_my_solver
```

### B. Direct-From-Fortran Publication PNG, APNG, GIF89a & 3D Volumetric Raymarching (Zero `libpng` / Zero OpenGL / Zero Python)
Instead of writing raw binary dumps and maintaining separate Python or ParaView post-processing scripts just to inspect an experiment, any Fortran code can call `swirl_save_png`, `swirl_save_diff_png`, `swirl_movie_*` (compressed APNG), or `swirl_gif_*` (delta-cropped GIF89a), plus terminal-adaptive `fit_terminal`, directly from the solver loop, and verify output CRCs with `verify_png_file`.

For 3D solvers, [example/embed_3d_raymarch.f90](../example/embed_3d_raymarch.f90) (`fpm run --profile release --example embed_3d_raymarch`) shows how any external 3D Fortran scalar field can be passed directly into `fluid3d_render_rgb` (or `euler3d_render_rgb`) + `write_rgb_png` (zero D3Q19 lattice allocation required) to render a 24-bit volumetric Beer-Lambert raymarched PNG with tetrahedral Blinn-Phong normals and optional cutaway slicing in under 60 lines of standard Fortran 2018.

```fortran
use swirltran_png, only: write_field_png, apng_writer_t, apng_begin, &
     apng_add_field_frame, apng_finish, verify_png_file
use swirltran_palette, only: THEME_ICE
```

- **Zero external C libraries:** no `libpng`, no `zlib`, no `ffmpeg`, no `matplotlib`.
- CI exercises the library on Linux, macOS and Windows with GCC and on Linux with LLVM Flang.

### C. Reusable Verified Numerical & Provenance Building Blocks (`src/core/`)
Every module in `src/core/` is terminal-free and independently reusable in research codes and CI pipelines:

| Module | What another Fortran project gets for free |
|---|---|
| `swirltran_reduce` | Fixed-tree `real64` pairwise summation (`pairwise_sum2d_dp`) + canonicalized `-0.0` IEEE raw-bit checksums (`bit_checksum_dp`) for bit-exact CI regression testing across coarrays and compilers |
| `swirltran_pressure` & `swirltran_fft` | Drop-in 2D elliptic Poisson solvers (exact `real64` DCT-II, pure-Fortran 5-smooth mixed-radix 2/3/5 FFT + Makhoul DCT-II, stride-2 RB-SOR, obstacle-masked geometric multigrid V(2,2)) plus GPU-offloadable 2D 5-smooth FFT |
| `swirltran_netcdf` & `swirltran_analysis` | Zero-dep NetCDF-3 (CDF-1/2/5), 2D/3D ASCII VTK (`SCALARS`+`VECTORS`), Fortran sequential binary, and raw binary I/O + `--contract v1` comparability gates, `find`, 2D radial `E(k)` spectra, Helmholtz-Hodge decomposition, and Sirovich Snapshot POD/EOF |
| `swirltran_flowviz` & `swirltran_particles` | 2nd-order RK2 bilinear Lagrangian drifters + flow-aligned Line Integral Convolution (LIC), marching-squares iso-contours, and 2.5D shaded relief |
| `swirltran_3d`, `swirltran_euler`, `swirltran_euler3d`, `swirltran_mhd`, `swirltran_sphere_swe`, `swirltran_shoreline` | Verified reusable solvers: 3D D3Q19 AA-LBM + Smagorinsky LES/Q-criterion, 2D/3D compressible Euler (MUSCL-HLLC & WENO5-Z/SSP-RK3), 2.5D Flux-CT MHD (`div(B)=0`), 1- & 2-layer prognostic spherical SWE, and Audusse 2004 wetting/drying shoreline run-up |
| `swirltran_sha256` | Pure-Fortran FIPS 180-4 SHA-256 (`sha256_file`) for cryptographic data-provenance receipts inside air-gapped HPC jobs |
| `swirltran_ingest` & `swirltran_scene` | Pure-Fortran ESRI ASCII Grid (`.asc`) GIS raster ingest, bilinear resampling, Marshall-Palmer radar analytics, and checksummed `SWRLPK01` archive replay |
| `swirltran_rng` | Verified `xoshiro128**` (overflow-free `int64`) + order-independent counter-based hash safe inside `do concurrent` |

### D. Teaching Computational Fluid Dynamics, Geophysical Fluid Dynamics, and Modern Fortran
For university courses in CFD, atmospheric dynamics, or scientific computing, `swirltran` is a self-contained laboratory:
- Students read **one clean Fortran 2018 file per canonical PDE** (Navier-Stokes MAC, Rayleigh-Benard Boussinesq, moist Bolton/Kessler clouds, D2Q9/D2Q5 LBM, Arakawa beta-plane vorticity, Kelvin-Helmholtz Miles-Howard shear, Rayleigh-Taylor Chandrasekhar plumes, Sadourny shallow-water / tsunami shoaling, Stommel/Munk ocean double-gyre, and Rhines/Marcus Jovian zonal jets & Great Red Spot).
- Every solver ships with an **automated analytical or published benchmark oracle** (Ghia-Ghia-Shin 1982 `Re=100`/`Re=400`, Chandrasekhar / exact discrete `Ra_c^h`, Miles-Howard `Ri_c=1/4`, Chandrasekhar viscous RT growth, Melander-Zabusky-McWilliams `d/R0=3.3`, Poincare dispersion, Green's Law `H^(-1/4)`, Stommel 1948 exact analytical western boundary layer `0.298%` L2, and Rhines 1975 zonostrophic jet emergence) so students see both the equations **and** how to prove a numerical code is right.

## 2. Open Scientific Datasets Lab (Shipped and Upcoming)

Modern Fortran excels at chewing through plain-text and binary scientific archives with zero runtime overhead. Every dataset below runs in 100% pure Fortran 2018 with zero API keys (see [docs/datasets.md](datasets.md) for runnable commands and verbatim bundled samples):

1. **NOAA NHC HURDAT2 Tropical Cyclone Archive (Shipped, `--hurdat2`):**
   - Parses official NOAA HURDAT2 plain-ASCII CSV files directly, computing **Accumulated Cyclone Energy (ACE)**, **Saffir-Simpson category**, **24-hour rapid intensification (`dV/24h >= 30 kt`)**, Haversine track distance, and live Holland (1980) gradient-wind `SWRLPK01` packs and looping track APNGs.
2. **NOAA NDBC Ocean Buoy Telemetry (Shipped, `--buoy`):**
   - Pure-Fortran parser computing significant wave height `Hs`, wave steepness, and deep-water wave energy flux `P = (rho g^2 / 64 pi) Hs^2 Te` (kW/m) directly from real Pacific/Atlantic buoy records (`scenarios/ndbc_46041_sample.txt`).
3. **NOAA SWPC Daily Geomagnetic Indices & Auroral Oval (Shipped, `--solar`):**
   - Parses real NOAA SWPC `DGD.txt` records (including packed `(8i2)` partial-day rows), classifying NOAA G1-G5 geomagnetic storms and Starkov (1994) auroral oval latitude (`scenarios/swpc_geomag_sample.txt`).
4. **Earth Bathymetry & Mars MOLA Topography (Shipped, `--terrain`, `--import-asc`):**
   - Standard `.asc` cutouts (`scenarios/cascadia_trench.asc`, `scenarios/cascade_ridge.asc`, `scenarios/mars_valles_marineris.asc`, plus external NOAA ETOPO 2022 and NASA PDS MOLA DEMs) feed straight into live tsunami refraction and Martian canyon dust wakes.
5. **Interactive BYOD Data Lab & Machine Contract (`explore`, `find`, `helmholtz`, `pod`, `--contract v1`):**
   - Pure-Fortran readers for NetCDF-3 (CDF-1/2/5), 2D/3D ASCII VTK (`SCALARS` + `VECTORS`), `.npy`, `.csv`, `.asc`, `--fortran-seq`, `--raw`, and `SWRLPK01` packs power interactive exploration (`explore --scope`), hotspot search (`find`), Helmholtz-Hodge decomposition, Snapshot POD/EOF, and strict `--contract v1` scientific comparison receipts. Optional Python adapters in `tools/swirltran_fetch.py` fetch live Open-Meteo weather/marine, USGS/EONET hazards, and Hugging Face SciML datasets (`polymathic-ai/the_well`, `pdebench`, `WeatherBench 2`).

## 3. Longer-Term Cutting-Edge Fortran Vision

Keeping the default build 100% standard Fortran with zero C, zero OpenMP directives, and zero dependencies continues to open a rare, forward-looking trajectory:

1. **Interactive 3D Volumetric BYOD Exploration & Pure-Fortran Publication Plotting (Shipped, Wave 55):**
   - `swirltran explore --3d` raymarches any 3D VTK or 3D/4D NetCDF cube with live vertical level scrubbing (`v`), and terminal-free `swirltran_plot` writes publication field figures, log-log `E(k)` spectra, 1D transects, and POD scree/EOF grids (`swirl_save_figure_png`). Empirical Roofline scorecard PNGs shipped with Wave 57.
2. **Real-Data 2-Layer Winds and a Geophysical Lab (Shipped, Wave 56):**
   - `tools/swirltran_fetch.py --upper-air` also requests 850 hPa wind and writes a sibling `<out>_baroclinic` pack (`u250_ms`, `v250_ms`, `u850_ms`, `v850_ms`). The original eight-field pack is unchanged. The Fortran program still performs no network calls. `sphere_swe2_init_from_two_levels` maps 250 hPa onto the upper layer and 850 hPa onto the lower layer. `regrid`, `clim`, `verify`, `ensemble`, and `diff --regrid` operate on local packs. `scenarios/global_baroclinic_sample/` is the offline constant-wind fixture.
3. **Archetype Scorecard, `swirltran doctor`, and a Coarray Euler Smoke (Shipped, Wave 57):**
   - `swirltran bench archetypes`, `--solver archetypes`, and `swirltran swirlmark --all` time the seven PDE kernels plus an FMA microkernel and can write a roofline PNG. Model GFLOP/s on that card use the published arithmetic-intensity constants times the rate measured on the host. The live AMD `gfx1151` measurements stay in [docs/gpu-results.md](gpu-results.md). `swirltran bench all` remains the MAC and LBM sweep. `swirltran doctor` and `swirltran doctor --json` report the library version, real kind sizes, a small arithmetic check, the compiler, and the terminal size when the host can name one. `experiments/coarray/euler_coarray_solver.f90` is outside the default build and `fpm test`.
4. **True 3D Compressible Flux-CT MHD (Shipped, Wave 58, Kernel K25):**
   - `src/core/swirltran_mhd3d.f90` (Suite #48 `check_mhd3d`) advances eight conserved cell variables with staggered face magnetic fields and edge-centered EMFs. Constrained transport keeps `div_rel` under 1e-14 on the uniform field, circularly polarized Alfven wave, periodic Brio-Wu states, magnetized blast, and resistive flux rope. `swirltran bench mhd3d` times a small blast and prints cell updates per second and `div_rel`.
5. **[External distribution](packaging.md) ([issue #41](https://github.com/pueo-labs/swirltran/issues/41))**
   - Publish `swirltran` to `fortran-lang.org/packages`, `fpm-registry`, Homebrew tap, and `conda-forge` so any scientist can install the CLI or add `swirltran` to their `fpm.toml` in one line.
