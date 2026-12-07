# swirltran

A real fluid and weather simulation that runs and draws itself in your terminal, written in 100% Fortran, in warm green and amber phosphor colors.

```
> be me
> simulating weather since 1957
> the language that did it is still the fastest thing at it
> mfw whole-array math still beats my loops
```

**Status: early idea.** Today the repo builds, tests, and prints a phosphor-colored test pattern. There is no solver yet. [ROADMAP.md](ROADMAP.md) says what comes next and how we will know each step is done.

## Pitch

Fortran was built to turn formulas into fast array math, and weather and fluid codes are still written in it. This project asks a plain question: how good is modern Fortran (2018 and 2023 features, `do concurrent`, maybe coarrays) at a small, honest fluid simulation that you can watch, and how fast does it go on an ordinary CPU?

Two jobs, one program:

1. **A thing to look at.** Smoke, heat and swirls rendered with ANSI escape codes in a muted CRT look. Warm green or amber, never neon.
2. **A CPU benchmark.** The same solver written three ways (whole-array statements, `do concurrent`, coarrays), timed on the same grid, with the numbers published.

## Goals

- 100% Fortran. No C, Rust or Python in the build or the program. No libraries beyond the Fortran standard library that ships with the compiler.
- `fpm build`, `fpm test` and `fpm run` are the whole workflow.
- Fast: frame time and cells per second are tracked, not guessed.
- Truecolor when the terminal has it, 256 colors when it does not, plain characters when colors are off. `NO_COLOR` is honored.
- Privacy first. No network access, no telemetry, nothing written outside what the user asks for.
- Readable numerics. Each solver step is a short, named routine with a source cited in the code.

## Non-goals

- Not a research-grade or validated CFD code. It is a visual simulation that is physically motivated, with checks against simple known cases.
- No GUI, no windowing system, no GPU graphics. The terminal is the display.
- No third-party dependencies, including other Fortran packages, unless a later decision says otherwise.
- No telemetry, accounts, or network features.
- Not tied to one compiler. gfortran is the first target; others are tracked in [docs/research.md](docs/research.md).

## Build and run

You need a Fortran compiler (gfortran is the reference) and [fpm](https://fpm.fortran-lang.org/).

```
fpm build
fpm test
fpm run
```

For colors, use a terminal that sets `COLORTERM=truecolor`, or one whose `TERM` ends in `256color`. Set `NO_COLOR=1` to turn colors off.

## Docs

- [ROADMAP.md](ROADMAP.md): waves of work, each with an exit criterion.
- [docs/research.md](docs/research.md): prior art, solver choice, toolchain notes, citations.

## License

Apache License 2.0. See [LICENSE](LICENSE).
