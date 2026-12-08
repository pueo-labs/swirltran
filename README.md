# swirltran

A real fluid and weather simulation that runs and draws itself in your terminal, written in 100% standard Fortran 2018, in luminous green and amber phosphor colors.

| Amber phosphor smoke (`--demo smoke`) | Rayleigh-Benard plumes (`--preset thermal`) |
|---|---|
| ![swirltran amber phosphor smoke](docs/media/swirltran-amber.png) | ![swirltran thermal convection plumes](docs/media/swirltran-thermal.png) |

| Moist cumulus clouds (`--demo clouds`) | von Karman vortex street (`--preset karman`) |
|---|---|
| ![swirltran moist cumulus clouds](docs/media/swirltran-clouds.png) | ![swirltran von Karman vortex street](docs/media/swirltran-karman.png) |

*Real solver captures rendered through swirltran's perceptual OKLab phosphor themes and written directly by its zero-dependency Fortran 2018 PNG/APNG encoder (`fpm run --profile release -- --capture-readme`). See [docs/gallery.md](docs/gallery.md) for P1 green smoke, Kelvin-Helmholtz cat's-eye billows (`--preset kh`), Fujiwhara twin-cyclone merger (`--preset fujiwhara`), barotropic beta-plane vorticity (`--preset cyclone`), rotating shallow-water waves (`--preset shallow-water`), and the full 7-theme OKLab palette sheet.*

```
> be me
> simulating weather since 1957
> the language that did it is still the fastest thing at it
> mfw whole-array math still beats my loops
```

**Status: Waves 0 through 17 complete and CI-verified on Linux x86_64, macOS arm64, and Windows x86_64.** Builds with zero dependencies under `-std=f2018 -pedantic -Wall -Wextra -Werror` and runtime debug traps (`-fcheck=all -ftrapv -ffpe-trap=invalid,zero,overflow -finit-real=snan`), passes **24 pure-Fortran test suites** (exact MAC projection, Ghia-Ghia-Shin 1982 lid-driven cavity at `Re=100` (`0.15%` L2) and `Re=400` (`0.71%` L2), Rayleigh-Benard onset within `0.24%` of discrete `Ra_c^h`, LBM vs MAC onset within `0.25%`, moist parcel adiabat within `0.058 K`, von Karman shedding `St = 0.1737`, Arakawa Jacobian conservation `<= 7.6e-18`, Rossby dispersion `5.14e-10`, Miles-Howard KH billow threshold `72.3x` vs `1.00x`, Fujiwhara critical merger, Sadourny shallow-water Poincare dispersion `5.94e-10` & Green's Law shoaling `1.434x` & lake-at-rest `0.00`, FIPS 180-4 SHA-256, pure-Fortran APNG/PNG CRC verification, ESRI `.asc` GIS ingest, and Marshall-Palmer radar + orography analytics), verifies Linux + macOS PTY keyboard controls, and runs bit-exact 2-image and 4-image Fortran coarrays (`libcaf_shmem`, `0.000E+00` drift).

## Install and run

### Prebuilt binaries and packaging

- **GitHub Releases (Linux x86_64, macOS arm64, and Windows x86_64):** tagged `v*` releases publish self-contained archives with `SHA256SUMS.txt` and `scenarios/` via [.github/workflows/release.yml](.github/workflows/release.yml).
- **Packaging & Homebrew tap guide:** see [docs/packaging.md](docs/packaging.md) (`fpm install --profile release` and the tap formula template for `v1.0.0`).

### Build from source

Requires a Fortran 2018 compiler (**gfortran 15 or newer** for Fortran 2018 `do concurrent ... local(...)`; GCC 16.2 is the CI reference) and [fpm](https://fpm.fortran-lang.org/).

```sh
fpm build
fpm test
fpm run
```

Try the live solvers, presets, and offline replay (set `COLORTERM=truecolor` for 24-bit OKLab output, or `NO_COLOR=1` / `--plain` for screen-reader text):

```sh
COLORTERM=truecolor fpm run --profile release -- --art --scale auto
COLORTERM=truecolor fpm run --profile release -- --demo smoke --scale medium --interactive --hud
COLORTERM=truecolor fpm run --profile release -- --preset kh --theme thermal --interactive --hud
COLORTERM=truecolor fpm run --profile release -- --preset fujiwhara --theme p31 --interactive --hud
COLORTERM=truecolor fpm run --profile release -- --preset shallow-water --theme ice --interactive --hud
COLORTERM=truecolor fpm run --profile release -- --preset tsunami --theme p39 --interactive --hud
fpm run --profile release -- --list
fpm run --profile release -- --bench-all --jsonl bench.jsonl
```

Use `--art` for an endless museum-grade CRT phosphor exhibition cycling all **9** verified real-physics acts (`smoke`, `kh`, `clouds`, `thermal`, `fujiwhara`, `karman`, `cyclone`, `shallow-water`, and P39 `lbm`) with smoothstep analog fades, dark phosphor breaths, pure-Fortran **SGR 1006 mouse stirring** (left-drag stirs fluid/vortices, right-drag paints obstacles in `smoke`), live observable views (`m`: `dye -> vorticity -> speed -> pressure`), direct act hotkeys (`1`-`9`), live swirl/splash pulses (`v`), instant pure-Fortran PNG snapshots (`s`), and a 3-way equation placard toggle (`h`). Export looping 24-bit Animated PNGs directly in Fortran with `--record-apng anim.png`, compile local USGS/NOAA/ETOPO ESRI `.asc` rasters with `--import-asc FILE.asc --out DIR`, and run quantitative Marshall-Palmer radar + orography storm analysis on offline scene packs with `--analyze-pack DIR`. Full usage lives in [docs/users-guide.md](docs/users-guide.md).

## Benchmark summary (GCC 16.2.0 `-std=f2018 -O3`)

Measured in CI on GitHub-hosted Linux x86_64 (`44.25 GB/s` own real64 triad BW; every row passes its numerical equivalence receipt before timing counts):

| Solver | Grid | Precision | Best Fortran 2018 variant | Throughput | Key takeaway |
|---|---|---|---|---:|---|
| MAC (`mac_rbsor20`) | `512x512` | `f32` / `f64` | `do_concurrent` / `explicit_loop` | `77.7` / `46.5 MCUPS` | Matches `explicit_loop` (`dc_vs_loop = 0.00`), 59% triad BW |
| LBM (`lbm_d2q9_d2q5`) | `256x256` | `f32` | `whole_array` (`cshift`) | `116.4 MLUPS` | **5.3x faster** than `explicit_loop` in cache (branch-free SIMD) |
| LBM (`lbm_d2q9_d2q5`) | `512x512` | `f64` | `do_concurrent` | `45.5 MLUPS` | **2.75x faster** than `explicit_loop`, **4.4x** over L3-spilling `whole_array` |
| Coarray MAC (`libcaf_shmem`) | `512x512` | `f64` | 2 images (`GFORTRAN_NUM_IMAGES=2`) | `37.5 MCUPS` (`6.99 ms/step`) | **1.40x speedup** over single-image `do_concurrent`, `0.000E+00` drift |

Full tables, `[min..max]` spreads, Float32/Float64 drift, `-fopt-info-vec` audit, and GPU offload notes live in [docs/benchmarks.md](docs/benchmarks.md), [docs/coarray-results.md](docs/coarray-results.md), and [docs/gpu-results.md](docs/gpu-results.md).

## The language rule

> Standard Fortran 2018 only. No C, no OpenMP, no libraries. Optional extras live in one module, off by default.

- **Default build:** zero `iso_c_binding`, zero `!$omp` directives, zero third-party dependencies, zero network calls, zero telemetry. `fpm build` is all it takes.
- **Parallelism:** standard `do concurrent` (Fortran 2018 `local(...)`, no Fortran 2023 `reduce`) and standard Fortran 2018 coarrays (`libcaf_shmem`). Compile-only flags that parallelize or offload `do concurrent` belong only on documented benchmark rows, never in the default build.
- **Terminal:** thin ANSI client over reusable headless Fortran core (`src/core/`). Live keys use `/dev/tty` stream polling and exact `stty -g` save/restore isolated in `src/term/swirltran_tty.f90` (verified inside real Linux x86_64 and macOS arm64 PTYs; see [docs/keyboard-results.md](docs/keyboard-results.md)). Optional C-interop lives strictly behind `fpm build --profile extras` (`src/extras/swirltran_extras.F90`).

## Why Fortran

In 1954 John Backus's group at IBM set out to let a scientist write a numerical procedure in "a concise language like that of mathematics" and still get a program as fast as one coded by hand. `swirltran` brings that craft into a modern take: each solver reads like the equations it solves, runs end-to-end with zero dependencies, and finishes headless runs with a plain 80-column printed summary you can verify. See [docs/heritage.md](docs/heritage.md).

## Docs

- [docs/users-guide.md](docs/users-guide.md): what `swirltran` computes, verification error table, interactive/replay commands, and unsupported regimes.
- [docs/gallery.md](docs/gallery.md): all solver captures and the 7-theme OKLab phosphor palette sheet.
- [ROADMAP.md](ROADMAP.md): complete wave-by-wave record and exit criteria.
- [docs/architecture.md](docs/architecture.md): module seams, Fortran 2018 code quality contract, `fpm` profiles, and toolchain guide.
- [docs/math.md](docs/math.md): kernel equations, derivations, stability analysis, and verified Fortran oracles.
- [docs/benchmarks.md](docs/benchmarks.md), [docs/coarray-results.md](docs/coarray-results.md), [docs/gpu-results.md](docs/gpu-results.md): MAC, LBM, coarray, and GPU measurements.
- [docs/scene-pack.md](docs/scene-pack.md) and [docs/puget-sound-recipe.md](docs/puget-sound-recipe.md): versioned offline scene-pack format and Puget Sound Convergence Zone replay recipe.
- [docs/research.md](docs/research.md), [docs/wave2-validation.md](docs/wave2-validation.md), [docs/keyboard-results.md](docs/keyboard-results.md), [docs/heritage.md](docs/heritage.md): prior art, default-solver rationale, validation receipts, and Fortran history.

## License

Apache License 2.0. See [LICENSE](LICENSE).
