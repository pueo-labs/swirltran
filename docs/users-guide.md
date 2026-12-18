# swirltran Users' Guide

Use the [ring controls](studio.md#hold-the-vortex-rings) for a stationary 3D view, [Data Lab receipts](data-qualification.md) to check a comparison and the [Euler experiments](euler-results.md) to measure the cost of storing face fluxes.

`swirltran` is a 100% standard Fortran 2018 fluid and weather simulation,
terminal renderer, and multi-variant Fortran benchmark with zero external
dependencies, zero network access, and zero telemetry.

Use the [one-command installers](../README.md#quickstart) or [build from source](packaging.md). Try `swirltran earth --frames 120` for a finite introduction or `swirltran swirlmark --max-tier 1` for a short benchmark. The installed CLI resolves bundled examples when a matching local file is absent. Your current directory remains the destination for relative output paths. Absolute paths use forward slashes, including a Windows drive prefix such as `C:/out.png`. Backslashes, `..`, and any colon that is not that drive prefix are rejected.

## 1. What swirltran Computes

| Command / Preset | Equations | Numerical Method |
|---|---|---|
| `--demo smoke` | 2D incompressible Navier-Stokes + passive dye | Staggered MAC grid, RK2 clamped MacCormack advection, FTCS diffusion, exact DCT / FFT-DCT / MG V(2,2) / RB-SOR projection |
| `--preset thermal` | 2D Boussinesq Rayleigh-Benard convection (+ optional upper inversion cap) | Perturbation `theta = T - (1 - z)` on MAC grid, Dirichlet plates, free-slip insulating side walls, configurable `--ra` and `--pr` |
| `--demo clouds` | 2D moist Boussinesq cumulus convection | Bolton (1980) `e_s(T)`, 4-step exact-derivative Newton saturation adjustment, virtual-temperature + liquid-loading buoyancy, Kessler warm rain, diurnal cycle |
| `--demo lbm` | Weakly compressible 2D Navier-Stokes + thermal advection-diffusion | Pull-fused SoA D2Q9 BGK fluid + D2Q5 thermal Lattice Boltzmann with Guo (2002) body forcing |
| `--preset karman` | 2D incompressible flow past a circular cylinder | No-slip masked cylinder on MAC grid (`D_eff = 2h*sqrt(N_s/pi)`), clamped MacCormack, masked geometric multigrid V(2,2) |
| `--preset cyclone` | 2D barotropic vorticity on a doubly periodic beta-plane | Arakawa (1966) 2nd-order energy/enstrophy-conserving Jacobian, exact periodic spectral Poisson solve, classical RK4 |
| `--preset kh` | 2D Boussinesq stratified double shear layer (`--ri R`) | Perturbation buoyancy `b' = b - N^2 y` on doubly periodic MAC grid, exact periodic DFT projection, Miles-Howard (`Ri_c = 1/4`) breaking billows |
| `--preset rt` | 2D Boussinesq Rayleigh-Taylor heavy-over-light mixing (`--atwood A`) | Clamped MacCormack MAC solver with exact hydrostatic-mean subtraction & DCT-II projection, Chandrasekhar (1961) viscous linear growth & mushroom plumes |
| `--preset fujiwhara` | 2D co-rotating twin-cyclone merger (f-plane, `d/R0 = 2.5`) | Arakawa (1966) Jacobian + RK4 + spectral Poisson, super-Gaussian cores below Melander-Zabusky-McWilliams critical ratio (`3.3`) |
| `--preset gyre` | 2D wind-driven ocean double-gyre & Gulf Stream western boundary current | Stommel (1948) / Munk (1950) barotropic QG vorticity, Arakawa (1966) Jacobian, exact orthonormal DST-I Dirichlet Poisson solve, RK4 |
| `--preset jupiter` | 2D Jovian banded zonal jets & Great Red Spot (`scenarios/jupiter.nml`) | Beta-plane barotropic QG vorticity with biharmonic hyperviscosity (`-nu4 nabla^4 zeta`), Rhines (1975) zonostrophic jets, and Marcus (1988) matching-sign shear-band vortices |
| `--particles` / `o` | Glowing Lagrangian fluorescent fluid drifters | Second-order RK2 midpoint advector (`particles_step_mac` / `particles_step_psi`) with bilinear velocity interpolation and phosphor splat |
| `--preset shallow-water` | 2D nonlinear rotating shallow-water equations (f-plane) | Sadourny (1975) energy-conserving Arakawa C-grid + RK4; Poincare inertia-gravity waves & Rossby (1938) geostrophic adjustment |
| `--preset tsunami` | 2D variable-bathymetry shallow-water wave shoaling | Well-balanced Sadourny C-grid (`B = g*(h+b) + KE`) over submerged volcanic seamounts & shelf (or real `--terrain FILE.asc`), Green's Law (`eta ~ H^(-1/4)`) |
| `runup` / `shoreline` (`--preset runup`) | 2D nonlinear shallow-water coastal inundation with genuine wet-dry fronts (`scenarios/runup.nml`) | Audusse (2004) Hydrostatic Reconstruction + 2nd-order MUSCL minmod + HLL Riemann flux + SSP-RK2 adaptive CFL + Manning bed friction (`h >= 0`, zero depth floor, supports `--terrain FILE.asc`) |
| `--terrain FILE.asc` | Real-topography fluid flow from ESRI `.asc` rasters | Bilinearly resamples local DEM/bathymetry rasters (`scenarios/cascadia_trench.asc`, `scenarios/cascade_ridge.asc`, `scenarios/mars_valles_marineris.asc`) into `--preset tsunami` seafloor `b(x,y)` or `--demo smoke` masked obstacles (auto-switches to masked MG V(2,2)) |
| `--preset lava` | 2D two-phase Cahn-Hilliard + Boussinesq thermal Lava Lamp (`scenarios/lava.nml`) | Immiscible wax phase-field `phi`, chemical potential `mu = 2*phi*(1-phi)*(1-2*phi) - eps^2 lap(phi)`, Korteweg surface tension, thermal buoyancy inversion, tapered hourglass glass vessel, interactive `v` heat pulse & drag stir |
| `earth` (`--prognostic ...`) | 3D Blue Marble Earth, real weather, NOAA tracks, and 1-layer / 2-layer prognostic spherical SWE (`baroclinic`, `galewsky`, `williamson2`, `williamson5`, `williamson6`, `open-meteo`) | Sadourny (1975) C-grid + 5-smooth zonal polar FFT filter + RK4 (`sphere_swe_t` & coupled Phillips 1954 2-layer `sphere_swe2_t`), real Open-Meteo / USGS / EONET / HURDAT2 overlays |
| `3d` / `plume3d` / `tg3d` (`--preset vortex3d`, `--les`, `--qcrit`, `--export-vtk`) | True 3D weakly compressible Navier-Stokes + 3D dye advection (`scenarios/vortex3d.nml`) | Pull-fused SoA 3D D3Q19 BGK + Guo (2002) forced Lattice Boltzmann + Smagorinsky LES + positive-Q volume shading, trilinear 3D dye, Kay-Kajiya Beer-Lambert raymarcher, 3D VTK export, GPU/multi-core `bench 3d` |
| `euler3d` / `blast3d` / `bubble3d` / `sod3d` (`--export-vtk`) | True 3D compressible ideal-gas Euler gas dynamics (`scenarios/euler3d.nml`) | 5-var `[rho, mx, my, mz, E]` MUSCL-minmod + Hu-Adams-Shu positivity + Toro 3D HLLC + SSP-RK2 + volumetric 3D Optical Schlieren/Density/Mach cutaway raymarcher + 3D VTK export + GPU `bench euler3d` |
| `euler` / `shock` / `bubble` / `blast` / `riemann` / `sod` / `shuosher` | 2D compressible ideal-gas Euler gas dynamics (`scenarios/euler.nml`, `--order 2|5`) | 2nd-order primitive MUSCL-HLLC + SSP-RK2 or 5th-order WENO5-Z + GLF + SSP-RK3 (`--order 5`) + reflective obstacle mask + optical Schlieren / Mach / Density / Pressure RGB renderer |
| `mhd` / `orszag` / `reconnection` / `briowu` / `alfven` | 2D compressible ideal/resistive MHD plasma (`scenarios/mhd.nml`) | 8-var 2.5D HLLE + MUSCL minmod + Evans-Hawley/Toth staggered Constrained Transport (`div_h(B) < 1e-14`) + Ohmic Poynting flux + NOAA SWPC `--solar` Kp driving + 24-bit plasma / `|Jz|` current-sheet / B-LIC RGB renderer |
| `quad` (`--quad-mode flagship|3d|classic`) | Simultaneous 4-PDE live 2x2 Command Wall | Flagship 24-bit RGB wall (`Earth + 3D + Mach-3 Euler + 2.5D MHD`, default), 3D wall (`2-layer Earth + Q-criterion + 3D Euler blast + MHD`; `baroclinic` and `volumetric` alias `3d`), or Classic 4-palette wall (`Jupiter + Gyre + RT + KH`, toggle live with `m`) |
| `explore` / `find` / `info` / `stats` / `diff` / `slice` / `spectrum` / `helmholtz` / `pod` / `export` / `import` | Offline BYOD Scientific Data Lab (`.nc`, 2D/3D `.vtk`, `.npy`, `.csv`, `.asc`, `--fortran-seq`, `--raw`, `SWRLPK01`) | Interactive crosshair/scope explorer, `explore --3d` volumetric raymarch (`v`), 4D level scrub, `--figure` publication PNGs, derived physics (`grad`/`laplacian`/`anomaly`/`speed`/`vorticity`/`divergence`/`ke`), hotspot search, `--contract v1` comparability receipts, 5-smooth FFT `E(k)` log-log figures, 2D Helmholtz-Hodge split, Sirovich Snapshot POD/EOF |
| `swirlmark` / `bench archetypes` / `bench mhd3d` / `bench 3d|euler|euler3d|mhd|fft` | 6-tier ladder, host scorecard, and small 3D Flux-CT timing | `bench archetypes` and `swirlmark --all` time the seven PDE kernels plus an FMA microkernel. `bench all` remains the MAC and LBM sweep. `bench mhd3d` prints cell updates and `div_rel` on a small blast (`tools/swirlmark.sh --install-fast`) |
| `regrid` / `clim` / `verify` / `ensemble` / `doctor` | Geophysical lab on local scene packs | Longitude-periodic bilinear and area-conservative regrid, zonal and meridional means, temporal anomaly, OLS trend, cos(lat) ACC/RMSE/bias, ensemble mean and spread, and `doctor` / `doctor --json` |
| `--art` | Endless 18-act museum CRT/OLED phosphor exhibition | Physics-adaptive cycling across all 18 real physics acts (`smoke`, `kh`, `clouds`, `rt`, `thermal`, `fujiwhara`, `karman`, `cyclone`, `gyre`, `jupiter`, `shallow-water`, `lbm`, `lava`, `3d`, `euler`, `mhd`, `baroclinic`, `euler3d`) with 24-bit multi-material RGB rendering on Lava/3D/Euler/MHD/baroclinic/Euler3D acts, smoothstep fades, dark breaths, per-tube CRT afterglow, `--display oled|crt|vector|lcd` (`d` key), `--gfx` Kitty/Sixel/Sextant/Braille, live `l`/`c`/`e` (LIC/contours/relief), SGR 1006 mouse stirring, act keys, `p` pause, `.` single-step, `m` views, `o` drifters, `v` pulse, `s` WYSIWYG PNG snap with toast feedback, `h` placard, and `?` live help |
| `--display PROFILE` | Physical display optics (`oled`, `crt`, `vector`, `lcd`; live `d` key, also supported in `&swirltran_scenario` namelists) | True `[0,0,0]` OLED black (`oled`), Gaussian beam halation + current-modulated scanlines + vignette (`crt`), Tektronix 4010 storage-tube gradient glow (`vector`), and BT.1886 shadow-toe lift (`lcd`); see [docs/display-optics.md](display-optics.md) |
| `--import-asc` / `--analyze-pack` | Pure-Fortran ESRI `.asc` GIS ingest & radar analytics | Compiles local `.asc` DEM/bathymetry/precip rasters to `SWRLPK01`; computes Marshall-Palmer rain rates (`Z=200 R^1.6`), centroid `(lat, lon)`, and lowland-vs-mountain orographic split |
| `--hurdat2` / `--buoy` / `--solar` | Pure-Fortran NOAA HURDAT2, NDBC buoy & SWPC space weather lab | Parses verbatim NOAA HURDAT2 cyclone archives (ACE, Saffir-Simpson, 24h RI, Holland 1980 vortex -> `SWRLPK01`/PNG/APNG), NDBC ocean buoy telemetry (wave power kW/m, steepness, Beaufort), and SWPC `DGD.txt` geomagnetic indices (G1-G5 storm scale, Starkov auroral oval latitude) |
| `--record-apng` / `--record-gif` / `--verify-png` | Zero-dependency DEFLATE PNG/APNG, delta GIF & CRC verifier | Streams compressed looping APNG (`acTL`/`fcTL`/`IDAT`/`fdAT`) or delta-cropped GIF89a and validates PNG/APNG signatures, CRC-32s, and sequence numbers in pure Fortran |
| `--scale S` | Ergonomic grid-size preset (`tiny`, `retro`, `small`, `medium`, `large`, `ultra`, `720p`, `1080p`, `1440p`, `4k`, `auto`) | Visual: `64x36` (`tiny`), `80x48` (`small`), `160x96` (`medium`/`retro`), `240x120` (`large`), `320x192` (`ultra`), HD/4K presets, or terminal-fitted `auto` (up to `640x384`); Benchmark: `128x128` through `3840x2160` |
| `--bench-all` | One-flag MAC + LBM benchmark sweep | Runs `explicit_loop`, `whole_array`, and `do_concurrent` across `160x96`, `256x256`, `512x512` in `f32`/`f64` for both solvers |
| `--replay DIR` | Offline playback & raw cell query (`--query`, `--query-latlon`) | Validates `SWRLPK01` header + `provenance.nml`, fixed physical scales, distinct no-coverage `/` hatch, data-gap clearing, zero network |

## 2. How the kernels are verified

All 49 Fortran suites run on Linux, macOS arm64 and Windows x86_64 with GCC in the default and strict profiles. Linux also runs the debug traps and a second compiler, LLVM Flang. CI requires at least 80% line coverage across the application and library combined. The table gives representative measurements, including a native Windows GCC 16.2 run. Last digits, timings and terminal byte counts can vary by build. The [verification notes](math/verification.md) explain the tolerances and limits.

| Suite | Physical or numerical check | Representative result |
|---|---|---|
| `check_earth` | Absolute vorticity transport, prognostic RK4 spherical barotropic convergence, 1- & 2-layer prognostic Earth mode (`galewsky`/`baroclinic`), multi-frame 24h atmosphere, `--events` overlays, solar cloud shadows, seam, poles & gap mask | Residual `3.325e-14 s^-2`; prognostic `64x32 -> 128x64` ratio `3.97` (`relL2 = 7.05e-4`); 2-layer baroclinic Earth, 8-event overlay & 3-frame loop verified |
| `check_sphere_swe` | Williamson-2 steady zonal flow (2nd order), Williamson-5 mountain Rossby wave, Williamson-6 Rossby-Haurwitz, Galewsky (2004) barotropic jet, 2-layer exact discrete thermal-wind balance, and Phillips (1954) baroclinic cyclogenesis (`APE -> EKE`) | W2 `p = 2.04`, `dM/M = 0.00`; 2-layer balanced `dM1/M1 = 1.67e-16`, `dE/E = 2.17e-16`, `max|v| = 1.08e-12`; Phillips supercritical `EKE_x = 19.5x` (`64x32` 8d) |
| `check_tui` | Studio keyboard, hit testing, help and accessible output | Command palette and terminal controls checked headlessly |
| `check_palette` | OKLab perceptual uniformity + true `[0,0,0]` black + xterm-256 + 4 display optics profiles (`oled`/`crt`/`vector`/`lcd`) | `max_jnd = 0.0074 <= 0.02`, 7 themes exact, CRT halation/scanlines & Vector/LCD verified |
| `check_rng` | xoshiro128** 16 reference vectors + 64-bit seed fold + chi2 | `chi2 = 249.91`, 16/16 reference vectors |
| `check_renderer` | Virtual canvas diff + zero-ESC plain mode + steady byte budget | 160x96 steady mean `48,819 B/frame` (`K=4, s=3`) |
| `check_operators` | Exact MAC `D`/`G` adjointness + DCT/FFT/MG/SOR projection | 160x96 `div_sf = 1.41e-6 <= 1e-5` |
| `check_smoke` | 64x64 rotation + Taylor-Green numerical viscosity + determinism | MacCormack `relL2 = 0.0998`, `nu_num = 8.35e-4`, bit-exact |
| `check_bench` | 3-variant parity + triad BW + JSONL parsing | `dc_vs_loop(f64) = 0.00`, `f32_vs_f64 = 3.5e-5`, 36/36 JSONL valid |
| `check_convection` | Conduction `Nu=1`, exact discrete MAC `Ra_c^h`, Shraiman-Siggia triad | Bisected onset within `0.24%` of `Ra_c^h`; triad within `3.1%` |
| `check_moist` | Saturated parcel 900 to 500 hPa vs RK4 ODE + closed water budget + diurnal cycle | `max abs(dT) = 0.058 K`, `q_t` drift `2.26e-17`, `-0.013%/sim-hr`, diurnal clouds form & clear |
| `check_lbm` | D2Q9/D2Q5 moments, Taylor-Green `nu`, Poiseuille, RB onset vs MAC | `nu` within `0.09%`, Poiseuille `0.37%`, LBM vs MAC onset within `0.25%` |
| `check_karman` | Exact solid-face no-slip, `Re=20` symmetry, `Re=100` vortex shedding | `sym_err = 4.32e-7`, `St = 0.1737`, `div_sf = 9.90e-6` |
| `check_vorticity` | Arakawa conservation & 2nd order, Rossby dispersion, beta-drift, Fujiwhara critical merger | Conservation `<= 7.6e-18`, `p = 1.94`, Rossby `5.14e-10`, NW drift `(-0.70, +0.51)`, `d=2.4R0` merges vs `d=5.0R0` orbits |
| `check_gyre` | Stommel (1948) exact western boundary current, `beta < 0` coast flip, nonlinear double-gyre stability | Stommel `rel_L2 = 2.98e-3`, `11.01x` westward intensification, `beta < 0` flips cleanly east (`0.108`), bit-exact |
| `check_jupiter` | Exact biharmonic damping, odd-`n` DFT orthonormality, Rossby phase speed, Rhines (1975) spontaneous jet emergence & Marcus (1988) GRS | Biharmonic `1.58e-13`, DFT `1.89e-15`, Rossby phase `1.43e-7`, Rhines jet fraction `0.719` (`beta=45`) vs `0.421` (`beta=0`), bit-exact |
| `check_particles` | RK2 solid-body `2*pi` rotation convergence (`dt -> dt/2`), zero-drift bounds & splat | Exact 2nd-order convergence `order_p = 2.00` (`err_240 = 7.58e-3`), bit-exact |
| `check_kh` | Miles-Howard (1961) stratified shear threshold (`Ri = 0.04` vs `Ri = 0.60`) | Subcritical `E_v = 72.3x` billow rollup vs supercritical `1.00x`, `div_sf = 1.23e-7`, bit-exact |
| `check_rt` | Chandrasekhar (1961) viscous Rayleigh-Taylor linear growth, mass conservation & mushroom plumes | `sig_meas = 5.24` vs `5.50` (`4.84%`), `dmass = 2.95e-9`, `div_sf <= 1e-5`, bit-exact |
| `check_viz` | High-level `swirltran_viz` / `swirltran_live` embedding API (`sp`/`dp`, PNG, APNG, zero-ESC plain) | Fixed-range + `flip_y` exact, PNG/4-frame APNG CRC-32 verified, 0 ESC bytes in plain mode |
| `check_swe` | Poincare dispersion, Sadourny mass/energy conservation, Rossby adjustment, lake-at-rest & Green's Law shoaling | Discrete dispersion `5.94e-10`, mass `1.79e-16`, energy `1.19e-11`, lake-at-rest `0.00`, shelf shoaling `1.434x` (`4^(1/4)=1.414`) |
| `check_ghia` | Ghia, Ghia & Shin (1982) lid-driven cavity (`Re = 100` & `Re = 400`, 17-pt profiles) | `Re=100`: `u_L2 = 1.51e-3`, `v_L2 = 4.02e-3`; `Re=400`: `u_L2 = 7.11e-3`, `v_L2 = 9.55e-3`, `div_sf = 6.61e-8` |
| `check_ingest` | CSV and ESRI grids, 513-frame NumPy round trip, Marshall-Palmer `Z = 200 R^1.6`, orographic split | Exact Z-R (`1.000 mm/hr` at `Z=200`), exact north-south flip & `NODATA`, KATX peak `42.11 mm/hr` & mountain `+4.60 dBZ` |
| `check_hurdat` | Holland (1980) cyclostrophic exact peak, Haversine arc, verbatim NOAA Andrew/Katrina/Patricia + `SWRLPK01` export | Exact Holland peak `< 1e-11`, Patricia `185 kt / 872 hPa / +105 kt` RI, Katrina `150 kt / 902 hPa / +50 kt` RI, SHA-256 pack verified |
| `check_buoy` | Exact deep-water wave power `(rho*g^2/64pi)*Hs^2*Te`, `L0`, verbatim NOAA NDBC `46041` telemetry | Exact wave-power formula `< 1e-12`, 48 real NDBC observations with `MM` gaps parsed cleanly |
| `check_space` | NOAA SWPC `DGD.txt` parser (incl. `(8i2)` partial day), G1-G5 storm scale, Starkov (1994) auroral oval & injection rejection | 30 real days parsed (`peak_Kp = 5.00`, `G1 Minor`, `55.5 deg` oval); overlong, ESC, and `/` inputs rejected |
| `check_png` | RFC CRC-32/Adler-32, static PNG & 4-frame APNG stream round-trip | Both default-image layouts pass. Missing frames, bad bounds and invalid formats fail even with valid CRCs |
| `check_sha256` | FIPS 180-4 SHA-256 pure Fortran 2018 (`--sha256 FILE`) | Exact NIST vectors (`""`, `"abc"`, 448-bit, 896-bit, 1,000,000 `'a'`) |
| `check_scenario` & `check_scene_pack` | Versioned `.nml` presets, input replay, `SWRLPK01` fault injection | Bit-exact recorded session replay; tampered/truncated/NaN packs rejected |
| `check_scene_display` | Fixed dBZ scale, uniform nonzero frame, no-echo vs no-coverage, gap clearing, `provenance.nml`, cell query | Proves old per-frame min-max fails (`drift > 0.50`); distinct `/` no-coverage + gap diff exact |
| `check_lava` | Cahn-Hilliard two-phase Lava Lamp mass conservation, `div_sf`, buoyancy convection, stir/pulse & determinism | `div_sf <= 1e-5`, wax mass conserved cleanly, bit-exact determinism |
| `check_3d` | True 3D D3Q19 moments, 3D mass/momentum conservation, 3D shear-wave viscosity, 3D plane-Poiseuille, Smagorinsky LES & Hunt-Wray-Moin Q-criterion, Kay-Kajiya ray-box & Beer-Lambert raymarching, AA-LBM `lbm3d_bench_step_aa_sp` parity & determinism | Mass `< 1e-13`, shear `nu` `1.42e-3`, 3D Poiseuille `relL2 = 3.67e-3`, LES & Q-criterion verified, bench parity `< 1e-5`, bit-exact |
| `check_shoreline` | Emerging-island lake-at-rest, Ritter (1892) dry-bed dam break convergence, Thacker (1981) 2D parabolic oscillating shoreline, real Cascadia `.asc` coastal run-up, Manning friction & determinism | Lake-at-rest `1.11e-16`, Ritter `L1 = 7.68e-3`, Thacker `relL2 = 3.79e-2`, Cascadia `dM/M = 4.24e-16`, `floor_repairs = 0`, bit-exact |
| `check_euler` | Exact 1D Sod (1978), 2D Shu (1998) vortex (MUSCL & 5th-order WENO5-Z/SSP-RK3), 2D Sedov-Taylor blast, Mach-3 bow shock, Shu-Osher (1989) shock-entropy & flat-array GPU bench parity | Sod `L1(400) = 2.49e-3`; Shu `p = 2.39/2.64` (MUSCL), `p = 4.37` (WENO5-Z); Shu-Osher 6 peaks; GPU bench `dc_diff = 0.00` |
| `check_euler3d` | True 3D Sod X/Y/Z axis-permutation symmetry, 3D Sedov-Taylor `t^(2/5)` blast & octant symmetry, 3D periodic vortex conservation, volumetric 3D Schlieren/Density/Mach raymarching & GPU bench parity | 3D Sod `L1 = 1.09e-2`, `|X-Y|=0`, `|X-Z|=6.66e-16`; Sedov `oct_sym = 4.22e-15`, `dM/M = 6.66e-16`, `dE/E = 2.21e-16`; GPU bench `dc_vs_loop = 0.00` |
| `check_mhd` | Oblique 45 deg circularly polarized Alfven wave (Toth 2000), Brio-Wu (1988) shock tube, Orszag-Tang (1979) turbulence, resistive Harris reconnection, SWPC Kp drive & flat-array GPU bench parity | Alfven `p = 1.76`, `divB_rel = 5.19e-15`; Brio-Wu `max|divB| = 0.00`; Orszag-Tang `dE/E = 0.00`; GPU bench `dc_diff = 0.00` |
| `check_fft` | 5-smooth mixed-radix (2, 3, 5) Stockham FFT, Makhoul DCT-II forward/inverse round-trip (even & odd `n`) & GPU-offloadable 2D 5-smooth FFT bench parity | Machine-precision round-trip & orthonormal DCT-II parity (`<= 1e-12`), GPU 2D FFT `dc_diff = 0.00` |
| `check_netcdf` | Pure-Fortran NetCDF-3 (`CDF-1/2/5`) + `nc3_write_info_json`, 2D/3D Legacy VTK (`SCALARS` + `VECTORS` multi-slice), `--fortran-seq`, `--raw` round-trips & safety/DoS rejection | Exact multi-slice 3D VTK + `VECTORS`, Fortran sequential `sp`/`dp`, CDF-5, path/bounds/dataset/multi-comp guards verified |
| `check_analysis` | Field stats, `diff` + `--contract v1` comparability gates, 1D slices, 2D radial FFT `E(k)`, 2D Helmholtz-Hodge split, Sirovich Snapshot POD/EOF, derived physics & `find` hotspot search | Helmholtz `ortho = 7.36e-17`, POD `|<EOF1,EOF2>| = 4.49e-16`, `E1=0.90/E2=0.10`, `--contract v1` refusal & `find` verified |
| `check_gfx` | Kitty Graphics Base64 PNG, Sixel RLE, Unicode 13 Sextant & Braille rendering + `MODE_256`/plain guards | Valid protocol framing (`ST` / `APC`), zero 24-bit SGR leakage in 256-color |
| `check_flowviz` | Animated RK2 LIC, anti-aliased contours, 2.5D Lambertian + Blinn-Phong relief & particle ribbons | Deterministic normalized outputs and gradient shading orientation checks |
| `check_plot` | Publication PNGs: field+colorbar+transects, log-log `E(k)` with `-5/3` and `-3` guides, 1D NODATA gaps, POD scree + 2x2 EOFs, `swirl_save_figure_png` | CRC-valid fixed canvases (`1080x680`, `960x600`, `960x540`, `1120x680`); path traversal and `n < 2` rejected |
| `check_geolab` | Bilinear and conservative regrid, zonal mean, ACC, OLS trend, ensemble spread, doctor kinds, FMA parity, roofline PNG, two-level wind fixture | Constant regrid exact; identical ACC `1`, anti-correlated ACC `-1`; OLS slope `3`, `R^2 = 1`; two-level Lorenz index `0.00527` on `32x16` |
| `check_mhd3d` | 3D Flux-CT: uniform field, circularly polarized Alfven wave, periodic Brio-Wu states, magnetized blast, resistive flux rope, `do concurrent` parity | Alfven `relL2 = 7.543e-2`, `corr = 0.9996`, `div_rel = 0`; blast `div_rel = 6.325e-16`; parity `diff = 0` |
| `check_modes` | `--scale` visual/bench presets, `tiny`/`ultra`/`auto` clamping, 18-act `--art`, physics-adaptive dwell & smooth early fade | All scale presets, 18 alternating-theme acts, smoothstep + early-fade envelope, activity plateau detection & 3-way placard verified |
| `check`, `check_hygiene` & `check_security` | Core ANSI/terminal checks, language rule & `src/core/` seam scan, `stty -g` & path allowlists, global printable-ASCII sanitization | Zero C/OpenMP/network in default build; `src/core/` strictly terminal-free |

## 3. Running Scenarios, Replay, and Interactive Controls

In a live color terminal, `swirltran 3d` starts [Studio Act XIV](studio.md#hold-the-vortex-rings). Press Space to freeze the rings, `f` to hold the camera, `i` or `k` to move the eye, `z` to recenter and `s` to save. A [short story and reproducible loop](night-watch.md) walk through the experiment without requiring live input.

```sh
# Install `swirltran` onto PATH (or prefix commands with `fpm run --profile release -- `)
fpm install --profile release

# Launch the 2026+ interactive 18-scene Phosphor Studio (auto-truecolor, auto-fitted)
# Keys: Tab Command Palette, <-/-> switch scenes, Space pause, t theme, d optics, o drifters, l LIC, c contours, e relief, s snap, ? help, q quit
swirltran play

# Jump directly into live solvers & 3D flagship scenes
swirltran earth --prognostic baroclinic
swirltran blast3d --export-vtk blast3d.vtk
swirltran tg3d --les --qcrit
swirltran shuosher --order 5
swirltran quad
swirltran euler
swirltran mhd
swirltran reconnection --solar scenarios/swpc_geomag_sample.txt
swirltran 3d
swirltran lava
swirltran jupiter

# BYOD Scientific Data Lab (NetCDF-3, 2D/3D VTK, NPY, CSV, ASC, --fortran-seq, SWRLPK01)
swirltran explore blast3d.vtk --3d --scope --figure blast3d_fig.png
swirltran find blast3d.vtk --top 5 --all-frames --json
swirltran helmholtz blast3d.vtk --json
swirltran info scenarios/compare_fixtures/model_a --contract v1
swirltran diff scenarios/compare_fixtures/model_a scenarios/compare_fixtures/obs_b_match --contract v1 --tol 0.05

# 6-tier SwirlMark ladder, host scorecard, 3D MHD timing, and fast multi-core/GPU install
swirltran swirlmark --max-tier 4
swirltran bench euler3d --steps 20 --reps 3
swirltran bench all --jsonl bench.jsonl
swirltran bench archetypes
swirltran bench mhd3d
swirltran doctor
swirltran clim scenarios/global_baroclinic_sample zonal
bash tools/swirlmark.sh --install-fast ~/.local/bin/swirltran

# Bundled NOAA hurricane, ocean buoy, and space-weather archives (zero API keys)
swirltran hurdat2 --storm PATRICIA
swirltran buoy
swirltran solar

# Load a versioned Fortran namelist preset or real ESRI .asc topography
swirltran --scenario scenarios/karman.nml
swirltran tsunami --terrain scenarios/cascadia_trench.asc --theme p39
swirltran smoke --terrain scenarios/mars_valles_marineris.asc --theme amber

# Record and deterministically replay a session (identical checksum even headlessly)
swirltran smoke --interactive --record-input session.log
swirltran smoke --headless --replay-input session.log

# Generate and replay the built-in synthetic schematic demo (zero network, no archived data)
mkdir -p data/puget_sound_pscz
swirltran --gen-scene puget_sound_pscz --out data/puget_sound_pscz --size 160x96 --frames 24
swirltran --replay data/puget_sound_pscz --theme ice --fps 8

# Or reproduce, analyze, and query one verified archived Seattle KATX radar + terrain frame (docs/puget-sound-recipe.md)
python3 tools/build_seattle_pscz_pack.py --out data/seattle_katx_20250421
swirltran --analyze-pack data/seattle_katx_20250421
swirltran --replay data/seattle_katx_20250421 --theme ice --interactive
swirltran --replay data/seattle_katx_20250421 --query-latlon 47.6062,-122.3321
```

## 4. Expected Use and Unsupported Regimes

- **Expected use:** interactive terminal fluid visualization, educational demonstrations of canonical fluid/atmospheric instabilities, offline replay of local scene packs, and reproducible Fortran 2018 compiler/vectorization/coarray benchmarking.
- **Not a forecast or engineering CFD tool:** no output from `swirltran` is certified for weather forecasting, aviation, marine, structural, or safety decisions.
- **LBM BGK regime limits:** single-relaxation-time BGK becomes inaccurate or unstable as `tau -> 0.5` (enforced floor `tau > 0.502`) and incurs `O(Ma^2)` compressibility error above `u ~ 0.1` (`Ma ~ 0.17`). Use the default MAC solver for high-Rayleigh convection or moist clouds.
- **Barotropic vorticity (`--preset cyclone`):** evolves 2D non-divergent flow on a periodic beta-plane (`f = f_0 + beta*y`), reproducing Rossby waves and cyclonic northwestward beta-drift; it does not model surface friction convergence, eyewall thermodynamics, or 3D tropical cyclones.
- **Interactive terminal limits:** live single-key polling (`--interactive`) relies on POSIX `stty -g` and `/dev/tty` (Linux, macOS, WSL2). On native Windows consoles, use finite demos, `--headless`, `--scenario`, `--replay-input`, and `--bench`.

## 5. Select an offline frame

```sh
swirltran open data/puget_sound_pscz --frame 3 --frames 2 --headless
swirltran open data/puget_sound_pscz --frame 3 --frames 1 --field 2 --headless --screenshot u3.png
swirltran open data/puget_sound_pscz --query 12,8 --frame 3
```

`--frame` sets the first frame and `--frames` sets the maximum count. The first command reads frames 3 and 4. The second captures the horizontal wind at frame 3. Query coordinates are one-based, with the first row at the south edge of a geographic grid. Choose a cell or latitude and longitude. A query prints all fields and exits. A replay screenshot uses the last displayed frame. See the [scene-pack format](scene-pack.md) and [local input guide](datasets.md).

## 6. Record a standalone scene

```sh
swirltran kh --ri 0.04 --size 160x96 --headless --frames 120 --record-apng shear.png --screenshot final.png
swirltran --verify-png shear.png
```

Each recorded frame uses the current field and palette. The file loops with
a playback rate capped at 30 frames per second for the fluid scenes. All
standalone solver scenes including `tsunami`, `3d`, and `blast3d`/`euler3d`, plus `play`,
`noise` and `hurdat2`, support DEFLATE-compressed APNG and delta-cropped GIF89a animation.
Earth and Quad Wall support stills. Give the still and the animation distinct paths. Existing
output files are replaced. Use a short test capture to check dimensions and disk usage before
recording a long animation sequence.

Use forward slashes in PNG paths on every platform. Keep them within 240 bytes and avoid `..`, backslashes, drive prefixes and doubled separators. The CLI compares paths after removing `./` components and folding ASCII case. Use separate destinations for each output and avoid aliases through links. The comparison cannot resolve filesystem links.

`--verify-png` checks PNG signature, header, chunk order, frame rectangles, animation sequence, data presence and CRC-32. It reads with a 32 KiB buffer, accepts files up to 256 MiB and checks dimensions up to 16,384 pixels per axis. It does not decompress or visually inspect pixels. The writer limits each output axis to 4,096 pixels including any border and scale. See the [PNG specification](https://www.w3.org/TR/png-3/) for the two legal placements of the default image.
