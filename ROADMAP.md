# Roadmap

Status: early idea. Waves are ordered; each one has an exit criterion that can be checked, so a wave is either done or not. Dates are intentionally absent. Every wave obeys [the language rule](README.md#the-language-rule): standard Fortran 2018, no C, no OpenMP, no libraries, optional extras in one module that is off by default.

Numbers marked *target* are starting points to be revisited once measured. The reasoning behind them is in [docs/research.md](docs/research.md). Module boundaries, Fortran 2018 code quality rules, and toolchain setup are in [docs/architecture.md](docs/architecture.md). The mathematics of every kernel (equations, discrete operators, boundary conditions, stability analysis, test oracles and tolerances, GPU fit) is in [docs/math.md](docs/math.md), with its kernel-to-wave table.

## Wave overview

| Wave | Focus | Issues | Primary platform |
|---|---|---|---|
| 0 | Skeleton, initial ANSI palette, CI (done) | - | Linux / Windows |
| 1 | Terminal renderer, perceptual palette, strict f2018 enforcement, keyboard spike | #4, #5, #6, #9 | Linux / WSL2 (POSIX PTY) |
| 2 | 2D MAC smoke solver, exact + SOR projection, offline scene-pack core | #7, #12 (core) | Linux / Windows (headless core) |
| 3 | Benchmark harness (explicit loops, whole-array, `do concurrent`, GPU offload) | #8, #10 (early check), #14 | Linux (multi-compiler / GPU) |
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

## Wave 1: terminal and renderer (before any physics)

The terminal is a throughput limit as often as the solver is, so it is built and measured first. Issues: #4 (keyboard test), #5 (renderer), #6 (language-rule enforcement), #9 (palette).

- Half-block cells: the Unicode upper half block `▀` (U+2580), with the foreground color as the top pixel and the background color as the bottom pixel, so a 160x96 grid is drawn as 160 columns by 48 rows and the usual 2:1 cell aspect is compensated. Verify `achar(226)//achar(150)//achar(128)` emits `E2 96 80` on each compiler.
- A frame buffer allocated once to a worst-case size (39 bytes/cell combined fg+bg SGR = 299,520 bytes at 160x48, or 41 bytes/cell separate = 314,880 bytes, before cursor/row/sync controls), reused across frames, and written once per frame.
- Perceptual OKLab phosphor palette (#9) quantized to 256 levels with precomputed escape sequences, warm green and amber defaults, classic and vibrant modern phosphor themes (such as P1, P3, P31, P39), and a corrected xterm 256-color fallback using the actual non-uniform cube levels (`0, 95, 135, 175, 215, 255`) tested for progression, distinct levels, and endpoint contrast. Run-length color elision, frame diffing (checked against a reference canvas), and flicker hysteresis.
- Synchronized output (DEC private mode 2026) where the terminal supports it, harmless where it does not.
- Alternate screen (`ESC[?1049h`) and hidden cursor (`ESC[?25l`), with both restored (`ESC[?1049l`, `ESC[?25h`) on normal exit and on handled error paths.
- Terminal size from the terminal's escape-code reply or from environment variables, with a fixed default.
- Frame pacing from `system_clock`, with frame-build time, write time, pacing CPU use, and real-terminal display behavior reported separately (piping stdout is not proof of real terminal FPS).
- **Standard-Fortran enforcement** (#6): strict `-std=f2018 -pedantic -Wall -Wextra` fpm profile, pure-Fortran source-hygiene check (forbidding `iso_c_binding`, `bind(c)`, `!$omp`, `use omp_lib`, `-fopenmp`, `-fexternal-blas`, `cutensorex` outside the single opt-in extras module), and verified opt-in extras mechanism.
- **Keyboard test** (#4): run the raw-mode and non-blocking-read experiment on a real PTY across each available compiler (gfortran, ifx, flang, and LFortran if feasible) using exact tty save/restore (`stty -g`), testing no-key to key, partial reply, resize, Ctrl-C, and injected I/O failure, and record the results. Never claim restoration after forced kill (`SIGKILL`). If a standard route works, live input stays in the default program; if it fails on a target compiler, that compiler gets line-mode input (a key followed by Enter) in the default build, and live keys move to the optional extras module. Keep all `stty` calls in one module.
- A finite render demo `--demo noise --fps 30 --stats` that runs without requiring keyboard raw mode, distinct from genuinely headless modes (which emit no ANSI escapes and make no tty mutations).
- A plain, screen-reader-friendly mode: append-only lines, no cursor movement, no escape codes, and short rule-based sentences from the diagnostics (never generated text). Braille-dot characters used as pixels stay out of this mode, because they are unreadable on a braille display.

**Exit:** a 60-second finite render run of the noise demo reports frame-build time, write time, pacing CPU, frame-time p50 and p99, and bytes per frame (mean and p99), with real-terminal observations across at least three terminals. *Targets:* p99 under 33 ms and under 40 KB per frame typical. The strict `-std=f2018` build and hygiene check pass, the keyboard-test results table is committed, and the README's language rule is updated to match what the tests showed.

## Wave 2: smoke

Issue: #7.

- 2D incompressible smoke on a staggered (MAC) grid: semi-Lagrangian advection with a midpoint backtrace, a limited MacCormack correction (bilinear retained as selectable baseline), and an exact pressure projection (DCT basis and eigenvalues built in `real64` and rounded for `real32`, plus red-black SOR behind the same interface). Vorticity confinement as a switchable extra for smoke only.
- Fixed-time-step main loop with double buffering, rendered through the wave 1 renderer (finite deterministic amber demo shipped without waiting for live keyboard input).
- Headless tests with matching fixtures: operator adjointness and projection identities, closed-wall manufactured fixture for the cosine backend, periodic fixture for Taylor-Green vortex decay (measuring numerical diffusion per advection scheme), solid-body rotation of a scalar blob (L2 error, peak loss, signed and max dye drift under refinement), uniform-shift exact conservation, and same-build bitwise determinism.
- Versioned offline scene-pack reader/writer and pure-Fortran synthetic scene generator ([docs/scene-pack.md](docs/scene-pack.md)) producing solver-independent truth sets and showcase/fault-injection sets.
- A slow, obviously correct path of the solver is kept and is the test oracle for any later optimized path.
- A plain-text run summary at the end of every headless run: scenario, grid, steps, compiler version and rounding-relevant flags, divergence, signed/max dye drift, checksum, timing and a pass or fail line (format sketched in [docs/heritage.md](docs/heritage.md)). As further fields exist, the same summary records energy, enstrophy, heat and water, with numerical diffusion reported separately from any physical diffusion.

**Exit:** a seeded run is reproducible bit for bit on one compiler and flags, with the flags that affect rounding recorded in the run summary; scale-free divergence after projection satisfies `h * max|Du| / max|u| <= 1e-5` in single precision; the Taylor-Green table is published for each advection scheme; signed and max dye drift are measured against explicit scenario tolerances (without falsely claiming non-uniform semi-Lagrangian interpolation is conservative); the synthetic truth-set round-trip passes; and solver speed is reported separately from real terminal frame rate at 160x96 (target 30 FPS on a recent laptop CPU).

## Wave 3: benchmark harness

Issue: #8.

- A headless `--bench` mode with no rendering. A default one-command run (starting suggestion: 500 steps on a 512x512 grid) prints MCUPS and an estimated GB/s for each variant that exists; a documented second command produces the full grid-sweep table.
- Equivalence rule (#8): hold equations, boundaries, precision, pressure solver, and residual target constant within every variant comparison; label solver changes separately and distinguish stage/sweep from full-step metrics.
- Variants of the same solver: explicit loops (baseline), whole-array statements, and `do concurrent` with Fortran 2018 locality specifiers.
- A grid-size sweep large enough to leave the cache-resident regime (using red-black SOR, geometric multigrid V(2,2), and own FFT-DCT on power-of-two grids, keeping matmul-DCT as the small-grid reference), reporting MCUPS, nanoseconds per cell update, modeled bytes/cell `B`, and fraction of measured memory bandwidth from an own Fortran triad kernel.
- Warm-up runs, repeated timed runs (at least 5), median and order-statistic range with stated coverage, `system_clock` with 64-bit counts.
- Automatic environment capture (`compiler_version()`, `compiler_options()`, CPU description, core count, commit hash) and correctness receipt before timing counts: exact bit checksum for same-build deterministic replay and frozen `real64` error norms for cross-variant or cross-toolchain rounding. A mismatch invalidates the timing.
- Raw results written as JSON lines.
- A rule for hand-tuned variants: one with manual blocking or unrolling is kept only if it beats the plain whole-array version by a margin stated in advance on every supported compiler. Otherwise it is deleted and the result is reported.
- Independent concurrency evidence: for each variant and flag set, record compiler optimization reports (on gfortran, `-fopt-info-vec` and `-fopt-info-loop`) and runtime thread/device confirmation, marking a serial fallback whenever the compiler did not vectorize or parallelize the hot loops. Never enable `-fexternal-blas`, `-fexternal-blas64`, or `cutensorex`.
- GPU rows in the same `--bench` table (issue #14): the `do concurrent` variant, same source, offloaded with compile-only flags. Each GPU row reports MCUPS and short-horizon drift against the CPU `do concurrent` reference on the same grid and step count. The default `fpm build` stays on the CPU. gfortran has no `do concurrent` GPU offload, and no Fortran compiler in this plan targets an Apple GPU; those paths are recorded as unsupported rather than stretched to fit.
- Early coarray toolchain check (#10) runs here or alongside wave 3 so halo latency/bandwidth and `libcaf_shmem` availability are known well before wave 7.
- A compiler and flag matrix documented, including the compilers' own `do concurrent` parallelization options. A compile-only flag used solely to parallelize `do concurrent`, with no OpenMP in the source, is allowed under the language rule (for example flang's `-fopenmp` together with `-fdo-concurrent-to-openmp`). Those rows belong in the published tables. The default build does not use the flag.

**Exit:** one command reproduces the results table; the table shows which variant wins and by how much at each grid size, with variance across at least five runs; the committed data includes the compiler version and flags for every row; each published row records vectorization, parallelization, or a serial fallback; GPU rows, where a compiler can offload, include MCUPS and the drift against the CPU reference.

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
