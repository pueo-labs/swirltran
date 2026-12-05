# Research notes

Collected 5 December 2026 from the sources linked inline. Status: early idea; these notes pick a direction and list what still has to be measured. Anything marked "to verify" has not been run here yet.

## 1. Prior art

### Fluid solvers in Fortran

- [modern-fortran/tsunami](https://github.com/modern-fortran/tsunami): a parallel 2D shallow-water solver written as a teaching project for modern Fortran. It uses `do concurrent` for initialization and coarrays for halo exchange, and writes results to files. Closest in spirit to the benchmark side of this project. No terminal rendering.
- [loiseaujc/CFDFortran](https://github.com/loiseaujc/CFDFortran): lessons on incompressible Navier-Stokes in modern Fortran (Poiseuille and lid-driven cavity), with a closing lesson on `do concurrent`, coarrays and MPI. A teaching resource, not a visual simulation.
- [scarpma/ns_game](https://github.com/scarpma/ns_game): a Fortran implementation of Jos Stam's stable-fluids algorithm, with a real-space and a Fourier-space branch. Written as a physics course project, and notes the method's weak convergence properties. Not a terminal program.
- [andreamontessori/Openacc_LB](https://github.com/andreamontessori/Openacc_LB): a Fortran lattice Boltzmann code with OpenACC. It adds directives and has no terminal output.

### Fluid sims in the terminal (other languages)

- [jackjerrold/fluidterm](https://github.com/jackjerrold/fluidterm): Rust, one dependency, stable fluids with vorticity confinement, truecolor half-block rendering, mouse stirring. Reports about 1.5 ms per solver frame on a 200x100 grid (its README's own number, not measured here).
- [Strange4/terminal-fluid-sim](https://github.com/Strange4/terminal-fluid-sim): Rust, truecolor, mouse support, cargo benchmarks.
- [esimov/ascii-fluid](https://github.com/esimov/ascii-fluid): Go with tcell, based on Stam's paper, driven by a webcam.

### Terminal graphics in Fortran

- [urbanjost/M_matrix](https://urbanjost.github.io/M_matrix/fpm-ford/sourcefile/tv.f90.html): an fpm package with a small text-mode visualizer using ANSI cursor positioning and colored intensity characters.
- [lazy-fortran/fortplot](https://github.com/lazy-fortran/fortplot): a plotting library with an ASCII backend and a text-animation player.
- [Text-mode 2D graphics for Fortran](https://sites.google.com/site/akohlmey/random-hacks/text-mode-2d-graphics-for-fortran): an older write-up of the same idea.

### What is new here (as far as this search found)

The search found Fortran fluid solvers that write files, and terminal fluid simulations that are written in Rust, Go and others. It did not find a pure-Fortran fluid or weather simulation that renders live in the terminal, and none that ships a three-way comparison (whole-array, `do concurrent`, coarray) of the same solver as a benchmark. That is the gap. This is a web and GitHub search on one day, not proof; to verify again before any public claim.

## 2. Solver options

| Method | Strengths | Weaknesses | Fit |
|---|---|---|---|
| Stable fluids (Stam) | Unconditionally stable with large steps, small code, good looking smoke and swirls. [Paper and C code](https://www.dgp.toronto.edu/~stam/reality/Research/pdf/GDC03.pdf) | Numerical diffusion smears small vortices; the pressure solve is iterative and is the cost center; not physically exact. | Best first solver for something to look at. |
| Lattice Boltzmann (D2Q9) | Local update per cell, very parallel, no global pressure solve, handles obstacles naturally. | Nine distributions per cell (memory heavy), compressibility error at high speed, less intuitive to render. | Strong second solver and a clean benchmark kernel. |
| Shallow water | Real weather-flavored equations, simple stencils, matches existing Fortran examples ([tsunami](https://github.com/modern-fortran/tsunami)). | Single layer, less visually rich than smoke. | Optional third solver. |

**Choice for now:** start with stable fluids on a collocated grid, because it gives the most visible result for the least code. Make the pressure solve red-black or Jacobi so that it can be written as whole-array operations and `do concurrent`, not Gauss-Seidel, which is order-dependent. Add buoyancy and a moisture field for the weather wave. Keep the solver behind an interface so a lattice Boltzmann solver can be dropped in and benchmarked against it. This is a plan, not a measurement; wave 2 of the roadmap is where it gets tested.

## 3. Modern Fortran and toolchain status

### Standard

- [ISO/IEC 1539-1:2023](https://www.iso.org/standard/82170.html) (Fortran 2023) is the current standard, published November 2023; the ISO page shows it entering its periodic review in February 2026. See also [WG5's Fortran 2023 page](https://wg5-fortran.org/f2023.html).
- Relevant features for this project: whole-array expressions and array sections (long standing), `do concurrent` (Fortran 2008, extended in 2018 with locality specifiers, and in 2023 with a `reduce` specifier), coarrays and collectives (2008, extended in 2018), and interoperability that this project deliberately does not use.

### Compilers

- **gfortran.** The [FortranCon 2025 status talk](https://events.fortrancon.org/event/1/contributions/15/attachments/8/25/FortCon2025.pdf) says most of 2003 and 2008 and a growing part of 2018 and 2023 are implemented, with much of the coarray and teams work landing in the 16 development line. See also the [gfortran 2018 status page](https://gcc.gnu.org/wiki/Fortran2018Status). `do concurrent` is not automatically parallel in gfortran; the [fortran-lang discussion](https://fortran-lang.discourse.group/t/do-concurrent-compiler-flags-to-enable-parallelization/4300) points to `-ftree-parallelize-loops=N`. Reference compiler for this project. Coarrays on gfortran normally need an extra runtime library (OpenCoarrays) before version 16; to verify what the 16 line needs, since coarrays are only planned for the last wave.
- **LLVM Flang.** The [standards support table](https://flang.llvm.org/docs/FortranStandardsSupport.html) lists partial Fortran 2023 support and names coarrays and parameterized derived types with length parameters as the two major missing features. The [`do concurrent` page](https://flang.llvm.org/docs/DoConcurrent.html) describes mapping loops to OpenMP on host or device with a compiler flag. Worth testing for the benchmark; coarray variants will not run there.
- **LFortran.** The [user guide](https://docs.lfortran.org/en/usage/) calls it alpha, with partial Fortran 2023 support behind `--std=f23`. Not a target yet; worth a periodic build check.

### Package manager

- [fpm](https://github.com/fortran-lang/fpm) is the Fortran package manager and build system. The [manifest reference](https://fpm.fortran-lang.org/spec/manifest.html) covers `fpm.toml`: executables from `app/`, tests from `test/` (each test program's exit status is the verdict), no `license` field required. `fpm build`, `fpm test` and `fpm run` are the whole workflow here.
- The fpm package registry's old index in [fortran-lang/fpm-registry](https://github.com/fortran-lang/fpm-registry) is stale (its `index.json` is dated 2021), and the hosted registry API returned errors from this environment on the day of the check, so registry name availability for the chosen name was checked against the stale index only. To verify again before any publish.

### Terminal color

- 24-bit color uses `ESC[38;2;R;G;Bm` (foreground) and `ESC[48;2;R;G;Bm` (background), and support is detected with the `COLORTERM` variable set to `truecolor` or `24bit`. Source: [termstandard/colors](https://github.com/termstandard/colors) and the [terminal support list](https://gist.github.com/XVilka/8346728).
- 256-color uses `ESC[38;5;Nm` and `ESC[48;5;Nm`, where indexes 16 to 231 are a 6x6x6 color cube. Source: [xterm control sequences](https://invisible-island.net/xterm/ctlseqs/ctlseqs.html).
- [NO_COLOR](https://no-color.org/): when the variable is present and not empty, programs should not emit color. This project honors it.
- Standard Fortran has no `isatty` and no terminal-size query, so color mode is chosen from environment variables, and size will come from an option or a cursor-position query. Roadmap wave 1 settles this.

## 4. Look and feel

Two phosphor ramps, each three stops (dark tint, body, soft highlight), interpolated linearly: a muted P1-style green and an amber. They stay deliberately off the saturated end (no pure 0,255,0). The 256-color fallback maps to the nearest cube color. Plain mode uses a ten-step density ramp of ASCII characters so the picture still reads without color.

## 5. Open items

- Measure: pressure-solve iteration count versus visual quality, and frame time per variant (wave 2).
- Verify which compilers build the code cleanly: gfortran (current release), LLVM Flang, LFortran.
- Decide terminal size handling without non-Fortran helpers.
- License choice.
