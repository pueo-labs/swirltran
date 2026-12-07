# Roadmap

Status: early idea. Waves are ordered; each one has an exit criterion that can be checked, so a wave is either done or not. Dates are intentionally absent. Every wave obeys [the language rule](README.md#the-language-rule): standard Fortran 2018, no C, no OpenMP, no libraries, optional extras in one module that is off by default.

Numbers marked *target* are starting points to be revisited once measured. The reasoning behind them is in [docs/research.md](docs/research.md). The mathematics of every kernel (equations, discrete operators, boundary conditions, stability analysis, test oracles and tolerances, GPU fit) is in [docs/math.md](docs/math.md), with its kernel-to-wave table.

## Wave 0: skeleton (done)

- fpm project builds, no dependencies.
- ANSI module with the phosphor palette (green and amber), truecolor and 256-color output, plain fallback, `NO_COLOR` honored.
- A test pattern program and unit checks run by `fpm test`.
- CI runs `fpm build`, `fpm test` and `fpm run`.

**Exit:** `fpm build && fpm test && fpm run` succeeds on a clean checkout and in CI.

## Wave 1: terminal and renderer (before any physics)

The terminal is a throughput limit as often as the solver is, so it is built and measured first. Issues: #4 (keyboard test), #5 (renderer), #6 (language-rule enforcement), #9 (palette).

- Half-block cells: the Unicode upper half block `▀` (U+2580), with the foreground color as the top pixel and the background color as the bottom pixel, so a 160x96 grid is drawn as 160 columns by 48 rows and the usual 2:1 cell aspect is compensated.
- A frame buffer allocated once to a worst-case size, reused across frames, and written once per frame.
- Palette quantized to a fixed number of levels, with each level's escape sequence precomputed. Run-length color elision, frame diffing, and a hysteresis rule that removes flicker.
- Synchronized output (DEC private mode 2026) where the terminal supports it, harmless where it does not.
- Alternate screen (`ESC[?1049h`) and hidden cursor (`ESC[?25l`), with both restored (`ESC[?1049l`, `ESC[?25h`) on normal exit and on `error stop` paths.
- Terminal size from the terminal's escape-code reply or from environment variables, with a fixed default.
- Frame pacing from `system_clock`, with CPU use measured.
- **Keyboard test** (#4): run the raw-mode and non-blocking-read experiment on each available compiler (gfortran, ifx, flang, and LFortran if feasible) and record the results. If a standard route works, live input stays in the default program. If it fails on a target compiler, that compiler gets line-mode input (a key followed by Enter) in the default build, and live keys move to the optional extras module. Keep the `stty` calls in one module.
- A headless `--demo noise --fps 30 --stats` mode.
- A plain, screen-reader-friendly mode: append-only lines, no cursor movement, no escape codes, and short rule-based sentences from the diagnostics (never generated text). Braille-dot characters used as pixels stay out of this mode, because they are unreadable on a braille display.

**Exit:** a 60-second run of the noise demo prints frame-time p50 and p99 and bytes per frame (mean and p99). *Targets:* p99 under 33 ms and under 40 KB per frame typical. The keyboard-test results table is committed, and the README's language rule is updated to match what the tests showed.

## Wave 2: smoke

Issue: #7.

- 2D incompressible smoke on a staggered (MAC) grid: semi-Lagrangian advection with a midpoint backtrace, a limited MacCormack correction, and an exact pressure projection. Vorticity confinement as a switchable extra for smoke.
- Fixed-time-step main loop with double buffering, rendered through the wave 1 renderer.
- Headless tests: divergence after projection, Taylor-Green decay (which measures the numerical diffusion of each advection scheme), solid-body rotation of a scalar blob, and run-to-run determinism.
- A slow, obviously correct path of the solver is kept and is the test oracle for any later optimized path.
- A plain-text run summary at the end of every headless run: scenario, grid, steps, compiler version and rounding-relevant flags, divergence, mass drift, checksum, timing and a pass or fail line (format sketched in [docs/heritage.md](docs/heritage.md)). As further fields exist, the same summary records energy, enstrophy, heat and water, with numerical diffusion reported separately from any physical diffusion.

**Exit:** a seeded run is reproducible bit for bit on one compiler and flags, with the flags that affect rounding recorded in the run summary; divergence after projection is below a stated tolerance (*target* 1e-5 in single precision); the Taylor-Green table is published for each advection scheme; dye mass is conserved within a stated tolerance in a closed box; the smoke runs at 30 frames per second on a 160x96 grid on a recent laptop CPU.

## Wave 3: benchmark harness

Issue: #8.

- A headless `--bench` mode with no rendering. A default one-command run (starting suggestion: 500 steps on a 512x512 grid) prints MCUPS and an estimated GB/s for each variant that exists; a documented second command produces the full grid-sweep table.
- Variants of the same solver: whole-array statements and `do concurrent`, plus explicit loops as the baseline.
- A grid-size sweep large enough to leave the cache-resident regime, reporting nanoseconds per cell update and cells per second as a fraction of measured memory bandwidth.
- Warm-up runs, repeated timed runs, median and a percentile interval, `system_clock` with 64-bit counts.
- Automatic environment capture (`compiler_version()`, `compiler_options()`, CPU description, core count) and a final-state checksum compared against a reference run. A mismatch invalidates the timing.
- Raw results written as JSON lines.
- A rule for hand-tuned variants: one with manual blocking or unrolling is kept only if it beats the plain whole-array version by a margin stated in advance on every supported compiler. Otherwise it is deleted and the result is reported.
- For each variant and flag set, record whether the compiler actually vectorized or parallelized the hot loops (on gfortran, from `-fopt-info-vec` and `-fopt-info-loop`), and mark a serial fallback when the report or the timing against the explicit-loop baseline shows that it did not.
- GPU rows in the same `--bench` table (issue #14): the `do concurrent` variant, same source, offloaded with compile-only flags. Each GPU row reports MCUPS and a stated drift or tolerance against a CPU reference on the same grid and step count. The default `fpm build` stays on the CPU. gfortran has no `do concurrent` GPU offload, and no Fortran compiler in this plan targets an Apple GPU; those paths are recorded as unsupported rather than stretched to fit.
- A compiler and flag matrix documented, including the compilers' own `do concurrent` parallelization options. A compile-only flag used solely to parallelize `do concurrent`, with no OpenMP in the source, is allowed under the language rule (for example flang's `-fopenmp` together with `-fdo-concurrent-to-openmp`). Those rows belong in the published tables. The default build does not use the flag.

**Exit:** one command reproduces the results table; the table shows which variant wins and by how much at each grid size, with variance across at least five runs; the committed data includes the compiler version and flags for every row; each published row records vectorization, parallelization, or a serial fallback; GPU rows, where a compiler can offload, include MCUPS and the drift against the CPU reference.

## Wave 4: dry convection

- A temperature field with Boussinesq buoyancy, Rayleigh and Prandtl numbers exposed as the user-facing knobs, periodic sides, a warm ground and a stably stratified layer above the convecting layer. This is the `--preset thermal` case (issue #12).
- Diagnostics in a status line and the benchmark output: Nusselt number, Reynolds number, kinetic energy.

**Exit:** the onset test passes (perturbations decay below the critical Rayleigh number and grow above it, for the chosen boundary conditions), and Nusselt versus Rayleigh number agrees with a cited published 2D dataset within a stated tolerance. A test checks that heat input raises the mean temperature as expected.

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
  - `--preset thermal`: Rayleigh–Bénard plumes, from the wave 4 solver.
  - `--preset karman`: a vortex street behind a cylinder. This needs a no-slip obstacle and the iterative pressure solver from #7; the exact rectangle transform cannot represent a cylinder.
  - `--preset cyclone`: barotropic vorticity or shallow water with Coriolis. That is a different equation set from smoke and from Rayleigh–Bénard, so this preset waits for that module and is not faked with the smoke solver.
- A headless mode that can write fields in a documented format.
- A short users' guide: what the program computes, how it was tested, and its limits.
- Distribution (issue #13), without changing the existing CI build-and-test job: tagged release binaries for Linux x86_64 and macOS arm64 on GitHub-hosted runners; a Homebrew tap; a short amber-phosphor recording of a real run directly under the README title; and the benchmark table in the README. The program itself stays free of telemetry and of runtime dependencies.

**Exit:** the coarray variant matches the serial result within tolerance and runs on at least two images; a replayed input file reproduces a session exactly; `--preset thermal` runs once wave 4 exists; the README leads with a real demo recording and documents how to install a release binary.

## Open questions

- **Optional extras module:** how the build flag is expressed in fpm (a preprocessor macro or a manifest feature) has not been tested. It must leave the default build free of any C-library reference.
- **Frame pacing without a sleep:** standard Fortran has no sleep, so pacing from `system_clock` means waiting in a loop. Wave 1 measures the CPU cost and decides whether a smarter loop is needed.
- **Interrupt handling:** standard Fortran has no signal handling. With raw mode on, Ctrl-C arrives as a byte the program can handle; outside raw mode it cannot restore the terminal. Wave 1 decides what the non-interactive modes do.
- **Native Windows console:** out of scope for interactive features. Whether the non-interactive parts should still build there is open.
- **Single or double precision (plan):** Float32 for the display run; the benchmark reports both Float32 and Float64, and the drift between them.
