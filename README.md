# swirltran

**Where 1957 atmospheric physics meets luminous CRT phosphor art.** A real fluid and weather simulation, geophysical data analyzer, and numerical benchmark that runs and draws itself in your terminal, written in **100% standard Fortran 2018** with zero external dependencies.

| Amber phosphor smoke (`--demo smoke`) | Rayleigh-Benard plumes (`--preset thermal`) |
|---|---|
| ![swirltran amber phosphor smoke](docs/media/swirltran-amber.png) | ![swirltran thermal convection plumes](docs/media/swirltran-thermal.png) |

| Moist cumulus clouds (`--demo clouds`) | von Karman vortex street (`--preset karman`) |
|---|---|
| ![swirltran moist cumulus clouds](docs/media/swirltran-clouds.png) | ![swirltran von Karman vortex street](docs/media/swirltran-karman.png) |

*Real PDE solver captures colored through swirltran's perceptual OKLab phosphor pipeline (`max_jnd = 0.0049`) and written directly by its zero-dependency Fortran 2018 PNG/APNG encoder (`fpm run --profile release -- --capture-readme`). Open [docs/gallery.md](docs/gallery.md) to watch the **live looping pure-Fortran Kelvin-Helmholtz and Gulf Stream Double-Gyre Animated PNGs**, plus P1 green smoke, Fujiwhara twin-cyclone merger, barotropic beta-plane vorticity, rotating shallow-water interference, and the full 7-theme OKLab palette sheet.*

```
> be me
> simulating weather since 1957
> the language that did it is still the fastest thing at it
> mfw whole-array math still beats my loops
```

## Where art and science come together

- **Museum-grade CRT art driven by real PDEs:** launch `--art` for an endless 10-act phosphor exhibition (`smoke`, `kh`, `clouds`, `thermal`, `fujiwhara`, `karman`, `cyclone`, Gulf Stream `gyre` with glowing Lagrangian drifters, `shallow-water`, and P39 `lbm`) with smoothstep analog fades, dark phosphor breaths, pure-Fortran **SGR 1006 mouse stirring** (left-drag stirs fluid and vortices; right-drag paints obstacles in `smoke`), live observable views (`m`: `dye -> vorticity -> speed -> pressure` or `jet -> vorticity -> streamfunction`), fluorescent RK2 Lagrangian particle drifters (`--particles` / `o`), direct `0`-`9` act hotkeys, instant vortex/eddy pulses (`v`), PNG snapshots (`s`), and looping Animated PNG export (`--record-apng`).
- **28 verified physics, geophysical, and numerical oracles:** exact MAC projection (`1e-7`), Ghia-Ghia-Shin (1982) lid-driven cavity at `Re=100` (`0.15%` L2) and `Re=400` (`0.71%` L2), Rayleigh-Benard onset within `0.24%` of discrete `Ra_c^h`, LBM vs MAC onset within `0.25%`, moist parcel adiabat (`0.058 K`), von Karman shedding (`St = 0.1737`), Arakawa Jacobian conservation (`<= 7.6e-18`), Rossby dispersion (`5.14e-10`), Stommel (1948) exact western boundary current (`0.298%` L2, `11.0x` westward intensification), RK2 Lagrangian solid-body advection (`p = 2.00`), Miles-Howard KH billow threshold (`72.3x` vs `1.00x`), Fujiwhara critical merger, Sadourny shallow-water Poincare dispersion (`5.94e-10`) and Green's Law tsunami shoaling (`1.434x` vs `4^(1/4)`), Holland (1980) gradient-wind hurricane vortex & NOAA HURDAT2 ACE/RI, NDBC deep-water wave power flux, and FIPS 180-4 SHA-256.
- **Real public geophysical & planetary data, 100% Fortran:** analyze official NOAA NHC HURDAT2 tropical cyclone archives (`--hurdat2 scenarios/hurdat2_legends.txt`, reproducing Hurricane Patricia's `+105 kt/24h` rapid intensification and compiling moving Holland 1980 vortex scene packs / APNGs), compute deep-water wave power from real NOAA NDBC ocean buoys (`--buoy scenarios/ndbc_46041_sample.txt`), load Earth or Martian ESRI `.asc` elevation/bathymetry straight into live tsunami refraction or canyon wakes (`--terrain scenarios/cascadia_trench.asc` or `scenarios/mars_valles_marineris.asc`), and run quantitative Marshall-Palmer (`Z = 200 R^1.6`) radar analysis (`--analyze-pack`, verified on archived Seattle `KATX` 2025-04-21 05:25Z: peak `49.0 dBZ / 42.11 mm/hr`, mountain `+4.60 dBZ`). See [docs/datasets.md](docs/datasets.md).
- **Two independent compilers, three operating systems, four real terminals:** CI-verified under default, strict `-std=f2018 -pedantic -Wall -Wextra`, and debug FPE/sNaN traps on **Linux x86_64** (`GCC 16.2.0` + `LLVM Flang 22.1.8`), **macOS arm64** (`GCC 16.2.0`), and **Windows x86_64** (`MSYS2 UCRT64 GCC 16.2.0`), plus bit-exact 2/4-image Fortran coarrays (`0.000E+00` drift) and 60-second 4-terminal renderer verification (`30.00 FPS` on `tmux`, `XTerm`, and `GNU Screen`; see [docs/renderer-results.md](docs/renderer-results.md)).

## Install and run

### Prebuilt binaries and packaging

- **GitHub Releases (Linux x86_64, macOS arm64, Windows x86_64):** tagged `v*` releases publish self-contained archives with `SHA256SUMS.txt` and `scenarios/` via [.github/workflows/release.yml](.github/workflows/release.yml).
- **Packaging guide (`v1.0.0` registries):** see [docs/packaging.md](docs/packaging.md) for `fpm install`, `fortran-lang.org/packages`, `fpm-registry`, Homebrew tap, and `conda-forge` v1 `recipe.yaml`.

### Build from source

Requires a Fortran 2018 compiler (**gfortran 15+** or **LLVM Flang 21+** for `do concurrent ... local(...)`) and [fpm](https://fpm.fortran-lang.org/):

```sh
fpm build
fpm test
fpm run
```

### Experience it live

Set `COLORTERM=truecolor` for 24-bit OKLab phosphor output, or `NO_COLOR=1` / `--plain` for zero-ESC screen-reader prose:

```sh
# Endless 10-act CRT phosphor museum gallery (mouse stirring + keys 0-9, m, o, t, v, s, h, q)
COLORTERM=truecolor fpm run --profile release -- --art --scale auto

# Interactive individual solvers (+ optional glowing Lagrangian drifters with --particles)
COLORTERM=truecolor fpm run --profile release -- --demo smoke --scale medium --particles --interactive --hud
COLORTERM=truecolor fpm run --profile release -- --preset gyre --theme thermal --particles --interactive --hud
COLORTERM=truecolor fpm run --profile release -- --preset kh --theme thermal --interactive --hud
COLORTERM=truecolor fpm run --profile release -- --preset fujiwhara --theme p31 --interactive --hud
COLORTERM=truecolor fpm run --profile release -- --preset shallow-water --theme ice --interactive --hud

# Real-terrain tsunami shoaling & Mars Valles Marineris canyon wakes over ESRI .asc topography
COLORTERM=truecolor fpm run --profile release -- --preset tsunami --terrain scenarios/cascadia_trench.asc --theme p39
COLORTERM=truecolor fpm run --profile release -- --demo smoke --terrain scenarios/mars_valles_marineris.asc --theme amber

# Pure-Fortran NOAA HURDAT2 hurricane archive & NOAA NDBC ocean buoy wave-power analyzer
fpm run --profile release -- --hurdat2 scenarios/hurdat2_legends.txt
fpm run --profile release -- --hurdat2 scenarios/hurdat2_legends.txt --storm PATRICIA --theme thermal --record-apng patricia.png
fpm run --profile release -- --buoy scenarios/ndbc_46041_sample.txt

# Export looping pure-Fortran Animated PNG, inspect catalog, or run full MAC + LBM benchmark
fpm run --profile release -- --demo smoke --headless --size 128x80 --frames 24 --record-apng smoke.png
fpm run --profile release -- --list
fpm run --profile release -- --bench-all --jsonl bench.jsonl
```

Full CLI, interactive controls, and offline radar replay commands live in [docs/users-guide.md](docs/users-guide.md).

## Benchmark summary (`512x512`, zero `!$omp` in source)

Measured in CI on GitHub-hosted Linux x86_64 (every row must pass its numerical equivalence receipt before timing counts):

| Solver | Compiler & flags | Precision | Best Fortran 2018 variant | Throughput | Key takeaway |
|---|---|---|---:|---:|---|
| MAC (`mac_rbsor20`) | GCC 16.2 `-std=f2018 -O3` | `f32` / `f64` | `do_concurrent` / `explicit_loop` | `77.7` / `46.5 MCUPS` | Matches `explicit_loop` (`dc_vs_loop = 0.00`), 59% triad BW |
| MAC (`mac_rbsor20`) | LLVM Flang 22.1.8 `-fdo-concurrent-to-openmp=host` | `f32` / `f64` | `do_concurrent` (multi-core) | **`81.5` / `66.3 MCUPS`** | **1.60x / 1.42x multi-core speedup** (82% triad BW), zero `!$omp` in source, `0.00` drift |
| LBM (`lbm_d2q9_d2q5`) | GCC 16.2 `-std=f2018 -O3` | `f32` (`256x256`) / `f64` (`512x512`) | `whole_array` / `do_concurrent` | `116.4` / `45.5 MLUPS` | **5.3x** in cache (`whole_array`); **4.4x** over L3 spill (`do_concurrent`) |
| LBM (`lbm_d2q9_d2q5`) | LLVM Flang 22.1.8 `-fdo-concurrent-to-openmp=host` | `f32` / `f64` | `whole_array` / `do_concurrent` | `75.9` / `43.2 MLUPS` | **2.02x multi-core `do_concurrent` scaling** in `f64`; `dc_vs_loop = 0.00` |
| Coarray MAC (`libcaf_shmem`) | GCC 16.2 `-fcoarray=lib` | `f64` | 2 images (`GFORTRAN_NUM_IMAGES=2`) | `37.5 MCUPS` (`6.99 ms/step`) | **1.40x speedup** over single-image `do_concurrent`, `0.000E+00` drift |

Full tables (including `gfortran -O3 -ftree-parallelize-loops=4`, LLVM Flang 22.1.8, Float32/Float64 drift, `-fopt-info-vec` audit, and GPU notes) live in [docs/benchmarks.md](docs/benchmarks.md), [docs/coarray-results.md](docs/coarray-results.md), and [docs/gpu-results.md](docs/gpu-results.md).

## The language rule

> Standard Fortran 2018 only. No C, no OpenMP, no libraries. Optional extras live in one module, off by default.

- **Default build:** zero `iso_c_binding`, zero `!$omp` directives, zero third-party dependencies, zero network calls, zero telemetry, enforced permanently by `test/check_hygiene.f90`.
- **Parallelism:** standard `do concurrent` (Fortran 2018 `local(...)`, no Fortran 2023 `reduce`) and standard Fortran 2018 coarrays (`libcaf_shmem`). Compile-only parallel flags belong strictly on documented benchmark rows, never in the default build.
- **Terminal:** thin ANSI client (`src/term/`) over a reusable headless Fortran library (`src/core/`). Live keyboard and SGR 1006 mouse tracking use `/dev/tty` stream polling and exact `stty -g` save/restore isolated in `src/term/swirltran_tty.f90` (verified in real Linux and macOS PTYs; see [docs/keyboard-results.md](docs/keyboard-results.md)). Optional C-interop lives strictly behind `fpm build --profile extras` (`src/extras/swirltran_extras.F90`).

## Why Fortran

In 1954 John Backus's group at IBM set out to let a scientist write a numerical procedure in "a concise language like that of mathematics" and still get a program as fast as one coded by hand. `swirltran` brings that craft into a modern terminal: each solver reads like the equations it solves, draws luminous phosphor beauty directly from conserved fields, and finishes headless runs with a plain 80-column printed receipt you can verify. See [docs/heritage.md](docs/heritage.md).

## Docs

- [docs/gallery.md](docs/gallery.md): live pure-Fortran APNG animations (KH billows + Gulf Stream gyre), all 10 solver captures, and the 7-theme OKLab phosphor palette sheet.
- [docs/datasets.md](docs/datasets.md): zero-API-key public scientific datasets lab (NOAA HURDAT2, NOAA NDBC buoys, NOAA NEXRAD, Cascadia bathymetry, Mars MOLA canyon topography, Hugging Face SciML).
- [docs/embedding-and-vision.md](docs/embedding-and-vision.md): embedding `swirltran` as a zero-dependency `fpm` library in other Fortran/HPC projects and long-term Fortran vision.
- [docs/users-guide.md](docs/users-guide.md): physics solvers, 28 verification oracles, `--terrain` & interactive controls, and unsupported regimes.
- [ROADMAP.md](ROADMAP.md): complete wave-by-wave record (Waves 0-20) and path to `v1.0.0`.
- [docs/architecture.md](docs/architecture.md): module seams, Fortran 2018 code quality contract, `fpm` profiles, and toolchain guide.
- [docs/math.md](docs/math.md): kernel equations, derivations, stability analysis, verified oracles, and primary citations.
- [docs/benchmarks.md](docs/benchmarks.md), [docs/renderer-results.md](docs/renderer-results.md), [docs/coarray-results.md](docs/coarray-results.md), [docs/gpu-results.md](docs/gpu-results.md): MAC, LBM, multi-compiler, 4-terminal 60s renderer, coarray, and GPU measurements.
- [docs/scene-pack.md](docs/scene-pack.md) and [docs/puget-sound-recipe.md](docs/puget-sound-recipe.md): offline `SWRLPK01` scene-pack format and verified Seattle `KATX` radar replay recipe.
- [docs/packaging.md](docs/packaging.md), [docs/research.md](docs/research.md), [docs/wave2-validation.md](docs/wave2-validation.md), [docs/keyboard-results.md](docs/keyboard-results.md), [docs/heritage.md](docs/heritage.md): distribution templates, prior art, validation receipts, PTY keyboard matrix, and Fortran heritage.

## License

Apache License 2.0. See [LICENSE](LICENSE).
