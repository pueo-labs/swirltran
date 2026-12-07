# swirltran

A real fluid and weather simulation that runs and draws itself in your terminal, written in 100% Fortran, in luminous green and amber phosphor colors.

| Amber phosphor smoke (P3 default) | Green phosphor smoke (P1 classic) |
|---|---|
| ![swirltran amber phosphor render](docs/media/swirltran-amber.png) | ![swirltran green phosphor render](docs/media/swirltran-green.png) |

| Rayleigh-Benard thermal plumes (`--preset thermal`) | Moist cumulus clouds (`--demo clouds`) |
|---|---|
| ![swirltran thermal convection plumes](docs/media/swirltran-thermal.png) | ![swirltran moist cumulus clouds](docs/media/swirltran-clouds.png) |

*Real 160x96 captures from swirltran's 2D MAC Navier-Stokes smoke solver, Wave 4 Boussinesq Rayleigh-Benard convection (`--preset thermal`), and Wave 5 moist cumulus cloud solver (`--demo clouds`), written directly by swirltran's zero-dependency Fortran 2018 PNG encoder (`fpm run --profile release -- --capture-readme`).*

![swirltran OKLab phosphor palettes](docs/media/swirltran-palettes.png)

*Perceptual OKLab themes (top to bottom): `amber` (P3), `green` (P1), `p31`, `p39`, `thermal` (sequential cool-to-warm), `ice`, and `anomaly` (symmetric diverging around neutral midpoint).*

```
> be me
> simulating weather since 1957
> the language that did it is still the fastest thing at it
> mfw whole-array math still beats my loops
```

**Status: Wave 6 landed (D2Q9 + D2Q5 thermal Lattice Boltzmann second solver, `0.25%` MAC-vs-LBM Rayleigh-Benard onset agreement, and MAC vs LBM MLUPS/MCUPS benchmarks).** Today the repo builds under strict `-std=f2018 -pedantic -Wall -Wextra -Werror` and runtime debug traps, passes 14 pure-Fortran test suites (LBM Taylor-Green viscosity within `0.09%`, Poiseuille profile `0.37%`, LBM vs MAC convection onset within `0.25%`, moist parcel within `0.058 K` of RK4 ODE, closed-domain water drift `-0.013% / sim-hr`), runs 160x96 MAC smoke at `4.19 ms/step`, benchmarks both MAC and LBM across `explicit_loop`, `whole_array`, and `do_concurrent` in `real32`/`real64` (`116.4 MLUPS` LBM `whole_array` `f32` in cache; `46.5 MCUPS` MAC / `45.5 MLUPS` LBM `do_concurrent` `f64` at `512x512`), and verifies 2-image and 4-image shared-memory coarrays on GCC 16.2.0 (`libcaf_shmem`). Wave 7 (presets `karman` and `cyclone`, Puget Sound replay, coarray solver, interactive controls, users' guide, and release packaging) is next. [ROADMAP.md](ROADMAP.md) tracks every wave and exit criterion.

## Why Fortran

In 1954 John Backus's group at IBM set out to let a scientist write a numerical procedure in "a concise language like that of mathematics" and still get a program as fast as one coded by hand. Most listeners did not believe it. The compiler took more than two years to finish, and its authors were astonished at what it did to their loops.

That is the spirit this project borrows, brought into a modern take. It is built as a craft-obsessed passion project that honors every decade of Fortran, from the 1957 IBM 704 pioneers to 1970s and 1980s phosphor terminals to someone seeing Fortran and live terminal physics for the very first time. The solver should read like the equations it solves, one short named routine per step. The compiler gets to be clever so the source does not have to be. A run should end the way a good run did in 1957, with a plain printed result you can check. The whole program should stay small, standard and free of dependencies, so that it still builds in twenty years.

The history, with sources and its limits, is in [docs/heritage.md](docs/heritage.md).

## Pitch

Fortran was built to turn formulas into fast array math, and weather and fluid codes are still written in it. This project asks a plain question: how good is standard Fortran 2018 (explicit loops, whole-array statements, `do concurrent`, and later coarrays) at a small, honest fluid simulation that you can watch, and how fast does it go on an ordinary CPU, and with compile-only flags on a GPU?

Two jobs, one program:

1. **A thing to look at.** Smoke, heat and swirls rendered with 24-bit ANSI escape codes in a luminous CRT phosphor look (warm green and amber by default, with classic and modern phosphor themes as options), backed by a reusable headless Fortran solver and offline scene-replay core.
2. **A benchmark.** The same solver written across explicit loops (baseline), whole-array statements, and `do concurrent`, timed on the same grid and swept across grid sizes, with the numbers published. Coarrays join as a later toolchain-gated experiment. When a compiler can offload `do concurrent` with a compile-only flag, that run is a row in the same table.

## The language rule

> Standard Fortran 2018 only. No C, no OpenMP, no libraries. Optional extras live in one module, off by default.

What that means in practice:

- **Default build:** zero C calls (no `iso_c_binding`), no OpenMP directives, no dependencies. `fpm build` is all it takes and does not pass `-fopenmp`.
- **Parallelism:** standard `do concurrent` and coarrays only. If a compiler runs `do concurrent` on its own threading runtime, that is the compiler's business and is fine. A compile-only flag used solely to parallelize or offload `do concurrent`, with no OpenMP in the source, is also fine. Examples are flang's `-fopenmp` together with `-fdo-concurrent-to-openmp` (including `=device` for a GPU) and nvfortran's `-stdpar=gpu`. Those flags belong on benchmark rows, not on the default build. The default build is a single image; a multi-image coarray run is opt-in, using the compiler's own runtime.
- **No OpenMP in the source:** that includes comment directives such as `!$omp simd`. A compile flag whose name contains OpenMP is still allowed when it only parallelizes or offloads `do concurrent`.
- **Terminal:** the terminal renderer is a thin client over headless Fortran solver and scene-replay modules. Finite render demos run without requiring keyboard raw mode. For the optional interactive path, the keyboard saves exact terminal state via `stty -g` and enters raw mode through standard `execute_command_line`, isolated in one module, restoring the exact saved state on normal and handled-error exits. Screen size comes from the terminal's escape-code reply or from environment variables. Frames are paced from `system_clock`.
- **One known gap:** standard Fortran does not guarantee a non-blocking keyboard read. On the reference compiler (gfortran 16.2.0 on Linux, tested inside a real PTY; see [docs/keyboard-results.md](docs/keyboard-results.md)), `/dev/tty` unformatted stream polling with exact `stty -g` save/restore passed for no-key polling, key reads, `CSI 18 t` size replies, and Ctrl-C capture with zero C bindings. Untested compilers (macOS gfortran, flang, ifx, LFortran) remain listed as not tested; any target compiler that fails the stream route gets line-mode input (a key followed by Enter) in the default build, with live keys in the optional extras module (`--profile extras`).
- **Optional extras:** a single module (`src/extras/swirltran_extras.F90`), gated behind `fpm build --profile extras` (`SWIRLTRAN_EXTRAS`) and off by default, is the only place that may touch the C library. Nothing in the default program depends on it.
- **Fortran 2023 features are not used.** The `reduce` locality specifier of `do concurrent` and conditional expressions are examples. CI enforces `fpm build --profile strict` (`-std=f2018 -pedantic -Wall -Wextra -Wimplicit-interface`), `fpm test --profile debug`, and the pure-Fortran source-hygiene test (`test/check_hygiene.f90`).

## Goals

- 100% standard Fortran 2018 (see [the language rule](#the-language-rule)). No C, Rust or Python in the build or the program, no OpenMP, and no libraries beyond what the compiler itself ships.
- `fpm build`, `fpm test` and `fpm run` are the whole workflow.
- Fast: frame time and cells per second are tracked, not guessed.
- Truecolor when the terminal has it, 256 colors when it does not, plain characters when colors are off. `NO_COLOR` is honored.
- Perceptually smooth phosphor palettes built in OKLab so brightness steps feel even and highlights bloom cleanly, with warm green and amber defaults and classic or vibrant modern themes as options.
- Fast frames: the terminal is the bottleneck as often as the solver, so bytes per frame are budgeted and measured too.
- Privacy first. No network access, no telemetry, nothing written outside what the user asks for.
- Readable numerics. Each solver step is a short, named routine with a source cited in the code.

## Non-goals

- Not a research-grade or validated CFD code. It is a visual simulation that is physically motivated, with checks against simple known cases.
- No GUI, no windowing system, no GPU graphics. The terminal is the display. A GPU may run the solver in the benchmark, through compile-only `do concurrent` offload, but it is never the display.
- Not a forecast tool. No run is presented as advice for real-world weather or safety decisions.
- No third-party dependencies, including other Fortran packages, unless a later decision says otherwise.
- No telemetry, accounts, or network features.
- Not tied to one compiler. gfortran is the first target; others are tracked in [docs/research.md](docs/research.md). The codebase is small, standard Fortran 2018 with zero dependencies, so it can serve as a real-world test case for compilers such as Flang and, where it compiles, LFortran, and compiler bugs found get reported upstream.
- No raw C-library access in the default build. Interactive input on a native Windows console is not a target of the interactive wave, because it relies on a POSIX terminal and `stty`; Linux, macOS and WSL are the platforms.

## Build and run

You need a Fortran 2018 compiler (**gfortran 15 or newer** is required for Fortran 2018 `do concurrent ... local(...)` locality specifiers; GCC 16.2 is the CI reference) and [fpm](https://fpm.fortran-lang.org/).

```sh
fpm build
fpm test
fpm run
fpm build --profile strict && fpm test --profile strict
fpm test --profile debug
COLORTERM=truecolor fpm run --profile release -- --preset thermal --theme thermal --fps 30 --seconds 10 --hud
COLORTERM=truecolor fpm run --profile release -- --demo clouds --theme ice --fps 30 --seconds 15 --hud
fpm run --profile release -- --demo smoke --headless --size 160x96 --frames 60
fpm run --profile release -- --bench-sweep --solver both --steps 20 --reps 5 --jsonl bench.jsonl
```

Interactive features need a POSIX terminal. For colors, use a terminal that sets `COLORTERM=truecolor`, or one whose `TERM` ends in `256color`. Set `NO_COLOR=1` to turn colors off.

## Docs

- [ROADMAP.md](ROADMAP.md): waves of work, each with an exit criterion.
- [docs/architecture.md](docs/architecture.md): headless core vs thin terminal client, Fortran 2018 code quality standard, `fpm` profiles, and December 2026 Linux/Windows toolchain guide.
- [docs/scene-pack.md](docs/scene-pack.md): versioned offline scene packet format, pure-Fortran synthetic scene generator, and Puget Sound archive replay plan.
- [docs/research.md](docs/research.md): prior art, solver choice, toolchain notes, citations.
- [docs/keyboard-results.md](docs/keyboard-results.md): Wave 1 PTY keyboard and `stty -g` verification results table.
- [docs/wave2-validation.md](docs/wave2-validation.md): Wave 2 MAC operator, rotation, Taylor-Green numerical viscosity, 160x96 performance, and scene-pack validation results.
- [docs/benchmarks.md](docs/benchmarks.md): Wave 3 multi-variant CPU benchmark sweep, triad bandwidth ceiling, Float32/Float64 drift, and `-fopt-info-vec` audit.
- [docs/coarray-results.md](docs/coarray-results.md): Issue #10 early coarray halo-exchange latency/bandwidth verification on GCC 16.2.0 `libcaf_shmem`.
- [docs/gpu-results.md](docs/gpu-results.md): Issue #14 compile-only `do concurrent` GPU offload spike and target matrix.
- [docs/math.md](docs/math.md): the mathematics of every kernel, with derivations, stability analysis, test oracles and measured numbers; all hand-written standard Fortran, no libraries.
- [docs/heritage.md](docs/heritage.md): the Fortran history this project borrows from, with sources, and what each part means for the code.

## License

Apache License 2.0. See [LICENSE](LICENSE).
