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
swirltran = { git = "https://github.com/pueo-labs/swirltran", tag = "v2.0.0" }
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

### B. Direct-From-Fortran Publication PNG, APNG & 3D Volumetric Raymarching (Zero `libpng` / Zero OpenGL / Zero Python)
Instead of writing raw binary dumps and maintaining separate Python or ParaView post-processing scripts just to inspect an experiment, any Fortran code can call `swirl_save_png` / `swirl_movie_*` (or low-level `swirltran_png`) to emit RFC-compliant, perceptually uniform **24-bit OKLab PNG snapshots** and **looping Animated PNG (APNG) movies** directly from the solver loop, plus verify its own output CRCs with `verify_png_file`.

For 3D solvers, [example/embed_3d_raymarch.f90](../example/embed_3d_raymarch.f90) (`fpm run --profile release --example embed_3d_raymarch`) shows how any external 3D Fortran scalar field can be passed directly into `fluid3d_render_rgb` + `write_rgb_png` (zero D3Q19 lattice allocation required) to render a 24-bit volumetric Beer-Lambert raymarched PNG with tetrahedral Blinn-Phong normals and optional cutaway slicing in under 60 lines of standard Fortran 2018.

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
| `swirltran_pressure` | Drop-in 2D elliptic Poisson solvers: exact `real64`-basis DCT-II, pure-Fortran radix-2 FFT + Makhoul DCT-II, stride-2 red-black SOR, and obstacle-masked geometric multigrid V(2,2) |
| `swirltran_particles` | 2nd-order RK2 bilinear Lagrangian drifter/tracer advector (`particles_step_mac`, `particles_step_psi`, `particles_splat`) for visualizing flow streamlines over any MAC velocity grid or streamfunction |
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
5. **Hugging Face SciML PDE Suites (`polymathic-ai/the_well`, `pdebench`, `WeatherBench 2`):**
   - Use the optional adapters to inspect exported arrays and compare them with the [verified cases](math/verification.md) when grids, units, initial conditions and boundary conditions match.

## 3. Longer-Term Cutting-Edge Fortran Vision

Keeping the default build 100% standard Fortran with zero C, zero OpenMP directives, and zero dependencies opens a rare, forward-looking trajectory:

1. **Portable Multi-Core & Multi-GPU `do concurrent` Benchmarks:**
   - Wave 18 already proved **1.42x-2.02x multi-core speedup** on **LLVM Flang 22.1.8** (`-fdo-concurrent-to-openmp=host`) with zero `!$omp` directives in source. As **Fortran 2023 `do concurrent ... reduce(+: ...)`** matures across GCC, LLVM Flang, Intel `ifx`, and NVIDIA `nvfortran`, the exact same unmodified PDE kernels can scale across CPU cores and discrete GPUs (`-stdpar=gpu` / `-fdo-concurrent-to-openmp=device`) while preserving our strict `0.00E+00` equivalence receipt.
2. **First-Class Multi-Image Coarray Solver Profile:**
   - Promote the verified bit-exact `libcaf_shmem` 2D domain-decomposed MAC solver from `experiments/coarray/` into a documented optional `fpm` profile for multi-image workstation and cluster runs (`GFORTRAN_NUM_IMAGES=N`).
3. **Fortran-Native Terminal Science Widgets (`swirltran_widgets`):**
   - Add small, composable, zero-dependency terminal instruments for embedding in other Fortran HPC codes: live residual/CFL sparklines, 2D contour/colorbar legends, and split-pane side-by-side field diffs (e.g., `MAC vs LBM` or `Fortran PDE vs Neural Surrogate` in one SSH window).
4. **Pure-Fortran Binary Geophysical Readers:**
   - Implement minimal, fuzz-tested, zero-dependency pure-Fortran readers for NetCDF-3 classic format (`CDF\x01`, simple big-endian header + contiguous arrays) and binary Mars MOLA `.img` / NOAA `.asc` rasters, letting HPC Fortran codes visualize and analyze real archive grids directly with zero C library linkage headaches.
5. **[External distribution](packaging.md) ([issue #41](https://github.com/pueo-labs/swirltran/issues/41))**
   - Publish `swirltran` to `fortran-lang.org/packages`, `fpm-registry`, Homebrew tap, and `conda-forge` so any scientist can install the CLI or add `swirltran` to their `fpm.toml` in one line.
