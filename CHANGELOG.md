# Changelog

All notable changes to `swirltran` are documented in this file.
Every release obeys the language rule: 100% standard Fortran 2018 in the default
build, zero external dependencies, zero C/OpenMP directives, zero network calls,
and zero telemetry.

## [1.1.0] - 2026-12-08 (Can It Run Swirltran? 4K Benchmarks, SDF Typography & Universal Data Hub)

### Pure-Fortran Anti-Aliased SDF Typography & Frosted-Glass Showcase (`src/core/swirltran_png.f90`)
- **HiDPI Studio UI Showcase (`docs/media/swirltran-studio-tui.png`):** upgraded `write_studio_tui_png` to a `960x612` bilinearly upsampled fluid canvas with a 3-pass separable frosted-glass backdrop blur, soft elevated SDF drop shadows, luminous phosphor accents, keycap pills, and a pure-Fortran anti-aliased Signed Distance Field (SDF) geometric monospace typeface (`A-Z`, `a-z`, `0-9`, punctuation, and vector arrows) with zero external fonts or libraries.
- **4K UHD Cinema Export (`--4k out.png`, `--cinema`):** added `write_cinema_png` supporting smooth bilinear upsampling up to `3840x2160` (`4K UHD`) with subtle cinema vignette and translucent SDF corner placard across all 12 solvers and dataset replays.
- **Pure-Fortran Benchmark Scorecard PNG (`write_bench_card_png`):** `swirltran crysis --screenshot card.png` exports a `960x560` dark-obsidian + phosphor scorecard PNG (`docs/media/swirltran-bench-card.png`).

### "Can It Run Swirltran?" Multi-Resolution Benchmark Mode (`src/core/swirltran_bench.f90`)
- **6-Tier Resolution Stress Ladder (`swirltran crysis` / `--can-it-run` / `--ladder`):** benchmarks both MAC RB-SOR20 Navier-Stokes and D2Q9+D2Q5 Thermal Lattice Boltzmann (`do concurrent` real32, validated against `explicit_loop`) across `Retro CRT (160x96)`, `Ref 512 (512x512)`, `720p HD (1280x720)`, `1080p FHD (1920x1080)`, `1440p QHD (2560x1440)`, and `4K UHD (3840x2160)`, reporting SwirlMark score, real-time equivalent FPS, STREAM triad memory bandwidth ceiling, JSONL export, and Verdict tier (`RETRO CRT READY` through `4K EXASCALE READY`).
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
