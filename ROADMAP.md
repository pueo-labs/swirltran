# Roadmap

Status: early idea. Waves are ordered; each one has an exit criterion that can be checked, so a wave is either done or not. Dates are intentionally absent. Every wave obeys [the language rule](README.md#the-language-rule): standard Fortran 2018, no C, no OpenMP, no libraries, optional extras in one module that is off by default.

Numbers marked *target* are starting points to be revisited once measured. The reasoning behind them is in [docs/research.md](docs/research.md). Module boundaries, Fortran 2018 code quality rules, and toolchain setup are in [docs/architecture.md](docs/architecture.md). The mathematics of every kernel (equations, discrete operators, boundary conditions, stability analysis, test oracles and tolerances, GPU fit) is in [docs/math.md](docs/math.md), with its kernel-to-wave table.

## Wave overview

| Wave | Focus | Issues | Primary platform |
|---|---|---|---|
| 0 | Skeleton, initial ANSI palette, CI (done) | - | Linux / Windows |
| 1 | Terminal renderer, perceptual palette, strict f2018 enforcement, keyboard spike (core landed; multi-compiler / 3-terminal table ongoing) | #4, #5, #6, #9 | Linux / WSL2 (POSIX PTY) |
| 2 | 2D MAC smoke solver, exact + SOR projection, offline scene-pack core (done) | #7, #12 (core) | Linux / Windows (headless core) |
| 3 | Benchmark harness (explicit loops, whole-array, `do concurrent`, FFT-DCT & MG, coarray & GPU checks) (done) | #8, #10, #14 | Linux (multi-compiler / GPU) |
| 4 | Dry convection (canonical conduction/onset control, then `--preset thermal`) | #12 (`thermal`) | Linux / Windows |
| 5 | Moisture and clouds (saturation adjustment, water budget, diurnal cycle) | - | Linux / Windows |
| 6 | Second solver: D2Q9 + D2Q5 lattice Boltzmann | - | Linux / Windows |
| 7 | Coarrays, interactive controls, presets (`karman`, `cyclone`), Puget Sound replay, release | #10, #12, #13 | Linux / macOS |

The renderer stays a thin client of reusable headless Fortran solver and scene-replay modules throughout, so every wave can be verified headlessly without a terminal.

## Wave 0: skeleton (done)

- fpm project builds, no dependencies.
- ANSI module with the phosphor palette (green and amber), truecolor and 256-color output, plain fallback, `NO_COLOR` honored.
- A test pattern program and unit checks run by `fpm test`.
- CI runs `fpm build`, `fpm test` and `fpm run`.

**Exit:** `fpm build && fpm test && fpm run` succeeds on a clean checkout and in CI.

## Wave 1: terminal and renderer (core landed; multi-terminal & multi-compiler rows open)

The terminal is a throughput limit as often as the solver is, so it is built and measured first. Issues: #4 (keyboard test), #5 (renderer), #6 (language-rule enforcement), #9 (palette).

Implemented and verified in CI (GCC 16.2.0, fpm 0.14.0, Linux x86_64):
- Pure-Fortran core modules (`src/core/`): `swirltran_kinds`, `swirltran_status`, `swirltran_rng` (xoshiro128** in `int64` matching all 16 reference vectors + order-independent counter hash), `swirltran_palette` (2021 OKLab matrices, chroma-bisection gamut mapping, 6 themes, `max_jnd = 0.0049 <= 0.02`, corrected xterm `[0, 95, 135, 175, 215, 255]` cube mapping, NaN/Inf guards).
- Terminal client (`src/term/`): `swirltran_ansi` (`E2 96 80` half-block self-test, DEC 2026 sync, precomputed SGR LUT), `swirltran_render` (preallocated frame buffer, solid-cell space elision, run-length elision, cost-aware cursor jumps, diff verification against a virtual reference canvas, hysteresis, sanitized HUD), `swirltran_plain` (zero-ESC append-only screen-reader text mode), `swirltran_tty` (isolated `stty -g` save/restore with strict path and `stty -g` allowlists).
- Strict `-std=f2018 -pedantic -Wall -Wextra -Wimplicit-interface` (`--profile strict`), runtime debug traps (`--profile debug`), opt-in `--profile extras` stub (`src/extras/swirltran_extras.F90`), pure-Fortran source-hygiene gate (`test/check_hygiene.f90`), and security checks (`test/check_security.f90`).
- Real Linux PTY verification of `experiments/keyboard/test_keyboard.f90` committed in [docs/keyboard-results.md](docs/keyboard-results.md) (exact `termios` restoration via `stty -g`, `/dev/tty` stream poll, `'q'` = 113, Ctrl-C = 3, `CSI 18 t` = 11/11 bytes).
- Measured 60-frame 160x96 swirl demo in CI (piped, GCC 16.2.0, `hysteresis = 4`, `quant_step = 3`): `field_gen_ms` p50 = 2.72 ms, `frame_build_ms` p50 = 0.52 ms / p99 = 0.56 ms, initial full paint `frame1_bytes` = 137.6 KB, steady-state frames `2..60` mean = 49.7 KB/frame (p50 = 50.6 KB, p99 = 57.2 KB; `check_renderer` frames `31..60` mean = 49.8 KB/frame), `pacing_cpu` = 100.0% (confirming busy-wait `system_clock` cost).

Remaining hardware observations to append as machines are available: 60-second runs on three real terminals (including one deliberately slow terminal) and `#4` rows for macOS gfortran, flang, ifx, and LFortran.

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

## Wave 4: dry convection

- Canonical Rayleigh-Benard control first: conduction profile (`T = 1 - z`), exact box onset test (`Ra_c(W)`), and Shraiman-Siggia energy and thermal dissipation budgets (`<w theta>`, three independent Nusselt estimates whose spread measures numerical diffusion and shrinks under refinement).
- Stylized atmosphere preset (`--preset thermal`, issue #12): Boussinesq buoyancy with Rayleigh and Prandtl numbers exposed as user-facing knobs, periodic sides, a warm ground, and a stably stratified layer above the convecting layer.
- Diagnostics in a restrained optional instrument line and the headless summary: Nusselt number, boundary-layer resolution `delta / h`, Reynolds number, kinetic energy, and budget spread.

**Exit:** the canonical conduction and onset tests pass (perturbations decay below `Ra_c(W)` and grow above it with measured growth rate matching linear theory, and box onset bisection within tolerance), the three Nusselt estimates and dissipation budgets agree within tolerance and tighten under refinement, and heat input raises the mean temperature as expected. Any comparison against published 2D DNS (such as Johnston and Doering 2009, `arXiv:0811.0401`) is reported only with matching geometry, boundary conditions, Prandtl number, and averaging, and is otherwise informational rather than a gate.

## Wave 5: moisture and clouds

- Potential temperature, vapor and cloud water, saturation adjustment, surface evaporation, optional warm rain, and a slow diurnal cycle.
- Palette modes that map temperature and condensate onto the phosphor ramps (for example one phosphor per field).

**Exit:** a lifted saturated parcel follows the moist adiabat in a test; total water budget drift is measured and reported per hour of simulated time; a documented scenario forms and dissipates clouds within a ten-minute run.

## Wave 6: second solver

- A lattice Boltzmann (D2Q9) solver, with a temperature distribution for convection, behind the same render and benchmark interface.
- Throughput in million lattice updates per second, across the same variants and grid sizes.

**Exit:** the benchmark table covers both solvers and every variant; the two solvers agree on convection onset within a stated tolerance; the research notes record which solver is the default and why.

## Wave 7: coarrays, interaction, scenarios

- Coarray variant with a halo exchange, if compiler support is solid enough by then. The early coarray toolchain check is issue #10 and happens well before this wave. Published coarray numbers include a single-image `do concurrent` baseline in absolute time, a fixed-size and a growing-size series, and spread (see [docs/heritage.md](docs/heritage.md)).
- Interactive controls: pause, step, change theme, add heat or smoke. Input path as decided in wave 1.
- Scenario files read with standard namelist input, plain text with comment lines and a format version so old files keep working or fail clearly, and a recorded input replay file so an interactive session can be reproduced and benchmarked.
- Named presets, each a namelist file plus a flag, shipped only when the physics that makes them honest exists (issue #12):
  - `--preset thermal`: Rayleigh-Benard plumes, from the wave 4 solver.
  - `--preset karman`: a vortex street behind a cylinder. This needs a no-slip obstacle and the iterative pressure solver (red-black SOR or multigrid) from #7, and ships only if the measured numerical viscosity from wave 2 meets the feasibility rule (`Re_eff >= 70` at target `Re = 100`).
  - `--preset cyclone`: barotropic vorticity on a beta-plane with the Arakawa Jacobian. That is a different equation set from smoke and from Rayleigh-Benard, so this preset waits for that module and is not faked with the smoke solver.
- Real-world archive replay showcase ([docs/scene-pack.md](docs/scene-pack.md), issue #12): offline replay of a verified historical Puget Sound Convergence Zone episode (candidate: Seattle and I-90, April 20, 2025) from a pinned local scene pack, with a separate developer-side open-data recipe, provenance manifest, and no-network playback test. Can be prototyped as soon as the wave 1 renderer and wave 2 scene-pack reader exist, kept strictly separate from synthetic solver validation.
- A headless mode that can write fields in the documented versioned scene-pack format.
- A short users' guide: what the program computes, how it was tested, measured error, expected use, and unsupported regimes.
- Distribution (issue #13), without changing the existing CI build-and-test job: tagged release binaries for Linux x86_64 and macOS arm64 on GitHub-hosted runners; a Homebrew tap; a short amber-phosphor recording of a real run directly under the README title (shipped as soon as wave 2 smoke is watchable, without waiting for coarrays or live controls); and the benchmark table in the README. The program itself stays free of telemetry and of runtime dependencies.

**Exit:** the coarray variant matches the serial result within tolerance and runs on at least two images; a replayed input file reproduces a session exactly; `--preset thermal` runs once wave 4 exists; the README leads with a real demo recording and documents how to install a release binary.

## Open questions

- **Optional extras module:** `fpm` v0.14.0 supports `[features]` and `[profiles]` in `fpm.toml`; wave 1 (#6) tests the exact manifest feature versus preprocessor mechanism to guarantee the default build has zero C-library references.
- **Frame pacing without a sleep:** standard Fortran has no sleep, so pacing from `system_clock` means waiting in a loop. Wave 1 measures the CPU cost and decides whether a smarter loop is needed.
- **Interrupt handling:** standard Fortran has no signal handling. With raw mode on, Ctrl-C arrives as a byte the program can handle and restore `stty -g`; outside raw mode it cannot restore the terminal. Wave 1 decides what the non-interactive modes do.
- **Native Windows console:** interactive `stty` / `/dev/tty` is POSIX-only (Linux, macOS, WSL2). Because `src/core/` is headless standard Fortran, the non-interactive library, unit tests, scene generator, and CPU benchmarks are designed to build on Windows (MSYS2/MinGW gfortran + fpm 0.14.0) as well, verified when a native Windows toolchain is tested.
- **Single or double precision (plan):** `real32` for the display run (with `real64`-built transform bases and `real64` reductions); the benchmark reports both `real32` and `real64`, and the drift between them.
