# Research notes

Collected 5 December 2026 and updated 17 December 2026. The original architectural research is preserved below the verification review. See [the roadmap](../ROADMAP.md) for the wave history and measured results in [benchmarks.md](benchmarks.md), [renderer-results.md](renderer-results.md), [keyboard-results.md](keyboard-results.md), [coarray-results.md](coarray-results.md), [gpu-results.md](gpu-results.md), and [display-optics.md](display-optics.md). Each claim carries a tag: **checked** (confirmed in a primary source or by running it, with the source or setup stated), **derived** (arithmetic done here), or **to verify** (not confirmed yet).

## Waves 60 through 63

- **Checked.** A sign reversal in the [oblique Alfven test](math/oblique-wave.md) preserves discrete divergence and fails the phase-sensitive check. The measured errors bound this implementation on these grids.
- **Derived and checked.** Sharing Euler fluxes removes half the face solves, adding 128 or 240 modeled bytes per cell per step. [Paired measurements](euler-results.md) separate that tradeoff from host threading in the interactive solver.
- **Checked.** All five inputs in the [Data Lab host run](data-qualification.md) have mean 12. Only one candidate supports a scientific comparison with the reference under contract v1.

## How to read a moving volume

**Checked.** [One field, many views](math/ring-view.md) compares the Act XIV camera with pitch orbit at three terminal sizes. On a frozen field, the measured displacement of an off-center reference was 0.060 RGB sample. At 120 x 36 the prototype used 3.4% more encoded bytes per frame than pitch. The sideways trial added 27.7% relative to yaw. The vertical control is limited to the rings. The [reproducible plate](night-watch.md#rebuild-the-loop) uses the production renderer.

**Derived.** Signed travel depends on inverse depth relative to a fixed plane. A separate linear-flow experiment holds curl constant while changing strain. Read the [derivation and numerical checks](math/ring-view.md) before interpreting bright edges as vortices. [The two lights of Bell Sound](night-watch.md) pairs the checks with a fictional watch log and notes on composition.

**To verify.** Measure end-to-end latency on real terminals and ask viewers to rank rim order under orbit and lift in a randomized, matched comparison. Record time to answer and incorrect or uncertain responses. Byte counts cannot settle that question.

## December 2026 verification review

The original planning record follows this update. Current measurements
and limits are collected in [verification and limits](math/verification.md).
The checks address different ways a plausible visualization can mislead.

| Claim | Independent check | Scope |
|---|---|---|
| The projection respects axes | Manufactured divergence and Fourier pressure, signed curl and a deliberately incorrect reflection | Square cells in a rectangular periodic domain |
| Shallow water conserves volume | Separate RK4 flux cancellation from the exact volume added by depth clipping | Fully wet periodic flow, separate accounting for interactive sources |
| The planetary jet travels consistently | Refine the material derivative of absolute vorticity and reverse the time derivative as a control | Analytic barotropic wind only |
| Color represents the imported field | Map valid samples to a labeled ramp, mask gaps with a pattern and suppress simulated illumination and trajectories | Display interpolation, with physical values available from source queries |

The [scientific colour guidance of Crameri et al.](https://www.nature.com/articles/s41467-020-19160-7)
motivates separating the scalar scale from lighting. An identical sample
should keep its color across the terminator. The OLED profile and a
sequential palette are the clearest choice for reading a scalar field.
The terminal color cube, display optics and diverging palettes change
the transfer function. The gradient and hatching complement the plain
text range and missing count. No claim of color-vision accessibility is
based solely on use of OKLab.

Updated (Wave 35): the well-balanced shoreline solver is now implemented in
`src/core/swirltran_shoreline.f90` (`swirltran runup`, `test/check_shoreline.f90`)
using Audusse et al. (2004) hydrostatic reconstruction, verified on emerging-island
lake-at-rest (`1.11e-16`), Ritter (1892) dry-bed dam break, Thacker (1981) 2D
parabolic oscillating shoreline, and real Cascadia `.asc` coastal inundation
with zero artificial depth floor (`floor_repairs = 0`).

## 1. Prior art

### Fluid solvers in Fortran

- [modern-fortran/tsunami](https://github.com/modern-fortran/tsunami): a parallel 2D shallow-water solver written as a teaching project for modern Fortran. It uses `do concurrent` for initialization and coarrays for halo exchange, and writes results to files. Closest in spirit to the benchmark side of this project. No terminal rendering.
- [loiseaujc/CFDFortran](https://github.com/loiseaujc/CFDFortran): lessons on incompressible Navier-Stokes in modern Fortran (Poiseuille and lid-driven cavity), with a closing lesson on `do concurrent`, coarrays and MPI. A teaching resource, not a visual simulation.
- [scarpma/ns_game](https://github.com/scarpma/ns_game): a Fortran implementation of Jos Stam's stable-fluids algorithm, with a real-space and a Fourier-space branch. Written as a physics course project, and notes the method's weak convergence properties. Not a terminal program.
- [andreamontessori/Openacc_LB](https://github.com/andreamontessori/Openacc_LB): a Fortran lattice Boltzmann code with OpenACC. It adds directives and has no terminal output.
- [mrnorman/miniWeather](https://github.com/mrnorman/miniWeather): a 2D compressible atmosphere training mini-app (the basis of the SPEC HPC2021 weather benchmark, see its [SPEC page](https://www.spec.org/hpc2021/Docs/benchmarks/635.weather_s.html)). Its Fortran directory has serial, MPI, OpenMP, OpenACC and `do concurrent` variants (**checked** on the repository on 6 December 2026: `miniWeather_mpi_do_concurrent.F90`). It has no coarray variant, no moisture and no live view.
- Parallel-model comparisons exist for other workloads: [HipFT](https://arxiv.org/abs/2408.07843) (a production solar-flux code ported with `do concurrent` across GPU vendors) and BabelStream's Fortran port (bandwidth kernels). Neither is a small visual physics code with a coarray variant. The BabelStream paper itself was not opened here (**to verify** before citing).

### Fluid sims in the terminal (other languages)

- [jackjerrold/fluidterm](https://github.com/jackjerrold/fluidterm): Rust, one dependency, stable fluids with vorticity confinement, truecolor half-block rendering, mouse stirring. Reports about 1.5 ms per solver frame on a 200x100 grid (its README's own number, not measured here).
- [cgmb/euler](https://github.com/cgmb/euler): an ASCII-art fluid simulator in C (**checked**: repository description, last push 2020).
- [Strange4/terminal-fluid-sim](https://github.com/Strange4/terminal-fluid-sim): Rust, truecolor, mouse support, cargo benchmarks.
- [esimov/ascii-fluid](https://github.com/esimov/ascii-fluid): Go with tcell, based on Stam's paper, driven by a webcam.

### Terminal graphics in Fortran

- [urbanjost/M_matrix](https://urbanjost.github.io/M_matrix/fpm-ford/sourcefile/tv.f90.html): an fpm package with a small text-mode visualizer using ANSI cursor positioning and colored intensity characters.
- [lazy-fortran/fortplot](https://github.com/lazy-fortran/fortplot): a plotting library with an ASCII backend and a text-animation player.
- [Text-mode 2D graphics for Fortran](https://sites.google.com/site/akohlmey/random-hacks/text-mode-2d-graphics-for-fortran): an older write-up of the same idea.

### What is new here (as far as this search found)

The search found Fortran fluid solvers that write files, and terminal fluid simulations that are written in Rust, Go and others. It did not find a pure-Fortran fluid or weather simulation that renders live in the terminal, and none that ships a three-way comparison (whole-array, `do concurrent`, coarray) of the same solver as a benchmark. miniWeather is the nearest benchmark relative and has a `do concurrent` variant but no coarray variant. That is the gap. This is a web and GitHub search on one day, not proof; to verify again before any public claim.

## 2. Solver options

| Method | Strengths | Weaknesses | Fit |
|---|---|---|---|
| Stable fluids (Stam) | Unconditionally stable with large steps, small code, good looking smoke and swirls. [Paper and C code](https://www.dgp.toronto.edu/~stam/reality/Research/pdf/GDC03.pdf) | Numerical diffusion smears small vortices; the pressure solve is iterative and is the cost center; not physically exact. | Best first solver for something to look at. |
| Lattice Boltzmann (D2Q9) | Local update per cell, very parallel, no global pressure solve, handles obstacles naturally. | Nine distributions per cell (memory heavy), compressibility error at high speed, less intuitive to render. | Strong second solver and a clean benchmark kernel. |
| Shallow water | Real weather-flavored equations, simple stencils, matches existing Fortran examples ([tsunami](https://github.com/modern-fortran/tsunami)). | Single layer, less visually rich than smoke. | Optional third solver. |

**Choice for now:** start with stable fluids because it gives the most visible result for the least code. Stam's own code ([paper and C listing](https://www.dgp.toronto.edu/~stam/reality/Research/pdf/GDC03.pdf)) uses cell-centered values and 20 Gauss-Seidel sweeps for the pressure solve (**checked**, read in the PDF). This project departs from it in three ways, each tested in wave 2:

1. **Staggered (MAC) grid** (Harlow and Welch, 1965) instead of collocated. With velocity on cell faces and pressure at centers, the projected field is divergence-free to round-off and there is no checkerboard pressure mode. Cost: per-component interpolation offsets in the advection step. (The checkerboard behavior of central differences on a collocated grid is textbook material; **to verify** against a primary text such as Bridson's *Fluid Simulation for Computer Graphics* before it is quoted.)
2. **Exact pressure solve** by fast diagonalization: for a rectangle with wall (Neumann) pressure conditions, the five-point Laplacian is diagonalized by cosine-transform vectors, so the Poisson solve is two dense matrix products, a division by eigenvalues, and two more products, all standard `matmul`. Wall-clock check (**checked**, one run, gfortran 16.2 with `-O3 -march=native`, single precision, 160x96, a shared 8-vCPU machine): 1.29 ms per solve, with a small residual against the discrete Laplacian. This also suits the whole-array benchmark variant.
3. **Advection quality:** a midpoint backtrace plus a limited MacCormack correction ([Selle et al., 2008](https://yingjie.math.gatech.edu/publications/SFKLR.pdf)). **Derived:** linear interpolation behaves like a numerical viscosity of about `dx^2 * a * (1 - a) / (2 * dt)` for a fractional cell displacement `a`. For a layer 48 cells deep with velocity 0.3 and step 0.05 in free-fall units that is about 8.7e-4, the same size as the physical viscosity `sqrt(Pr/Ra)` = 8.4e-4 at Ra = 1e6 and Pr = 0.7. Plain bilinear advection would therefore swamp the physical viscosity at the convection settings planned for wave 4. The Taylor-Green test in wave 2 turns this into a measured number per scheme.

**Limit of the exact solver (derived):** the dense transform costs about `2 * (ny * nx^2 + nx * ny^2)` multiply-adds, which is cubic in grid size. At 160x96 that is about 7.9 million; at 1280x768 it is about 4.0 billion per solve. It is the right default for the screen-sized grid and the wrong one for the large end of the benchmark sweep, where red-black SOR, multigrid, or a hand-written FFT is needed. The harness must keep that in mind, or it will measure matrix multiplication instead of the solver.

Add buoyancy and a moisture field for the weather waves. Keep the solver behind an interface so a lattice Boltzmann solver can be dropped in and benchmarked against it.

### Default-solver decision (recorded after Wave 6 measurements)

Both solvers are implemented, verified, and benchmarked head-to-head in CI (`test/check_convection.f90`, `test/check_lbm.f90`, [docs/benchmarks.md](benchmarks.md)):
- **Cross-solver physics agreement (checked):** on a `40x24` Rayleigh-Benard box (`Pr = 0.7`), the D2Q9+D2Q5 Guo-forced LBM solver's bisected onset (`Ra_c = 679.77`) matches the MAC solver's exact discrete onset (`Ra_c^h = 681.48`) within **`0.25%`**, and LBM reproduces Taylor-Green viscosity `nu = (tau - 0.5)/3` within `0.09%` and Poiseuille parabolic velocity within `0.37%`.
- **Decision: staggered MAC remains the default solver (`--demo smoke`, `--preset thermal`, `--demo clouds`).** Reasons:
  1. **No Mach ceiling or BGK stability floor:** MAC solves the exact incompressible projection (`div_sf <= 1e-6`) with large advective steps (`CFL ~ 0.5-1.0`) across arbitrary Rayleigh numbers (`Ra = 1e5`+) and moist thermodynamic fields, whereas single-relaxation-time BGK LBM is restricted to `u <= 0.1` (`Ma <= 0.17`) and `tau > 0.505`, requiring many small sub-steps per displayed frame at high `Ra`.
  2. **Sharp scalar transport and moisture:** clamped MacCormack on the MAC grid keeps smoke filaments, thermal plumes, and cloud boundaries crisp while coupling directly to Bolton saturation adjustment and hydrostatic vertical profiles.
  3. **Where LBM excels (`--demo lbm`, `--solver lbm`):** local bounce-back obstacle handling, zero global elliptic solve, and a textbook Fortran array/vectorization benchmark (`116.4 MLUPS` `whole_array` in cache at `256x256 f32`, `45.5 MLUPS` `do_concurrent` out of cache at `512x512 f64`). Keeping both solvers gives users the strongest visual/weather default and an honest two-solver numerical benchmark.

## 3. Modern Fortran and toolchain status

### Standard

- [ISO/IEC 1539-1:2023](https://www.iso.org/standard/82170.html) (Fortran 2023) is the current standard, published November 2023; the ISO page shows it entering its periodic review in February 2026. See also [WG5's Fortran 2023 page](https://wg5-fortran.org/f2023.html).
- Relevant features for this project: whole-array expressions and array sections (long standing), `do concurrent` (Fortran 2008, extended in 2018 with locality specifiers; the `reduce` specifier is Fortran 2023 and is not used), coarrays and collectives (2008, extended in 2018 with teams and events), and the C interoperability features, which the default build does not use.

### Compilers

- **gfortran.** GCC 16.1 released 30 April 2026 and **GCC 16.2** released 7 August 2026 (**checked**, GNU release announcements on 7 December 2026). GCC 16 added native shared-memory coarrays for a single machine, Fortran 2018 `TEAM`, `IMPORT` extensions, `REDUCE` intrinsic, `GENERIC`, and `-fexternal-blas64` (which must stay off on benchmark rows alongside `-fexternal-blas`). The [shared-memory coarray manual page](https://gcc.gnu.org/onlinedocs/gfortran/Shared-memory-Coarrays.html) describes `-fcoarray=lib`, linking `-lcaf_shmem`, and the `GFORTRAN_NUM_IMAGES` and `GFORTRAN_SHARED_MEMORY_SIZE` variables (**checked**: page text; not run, because the conda-forge gfortran 16.2 build used for local checks ships no `libcaf_shmem`; subsequent GCC CI runs are documented in [coarray results](coarray-results.md)). `-fcoarray=single` builds and runs coarray code on one image (**checked**, same local build). `do concurrent` is not automatically parallel in gfortran; the [fortran-lang discussion](https://fortran-lang.discourse.group/t/do-concurrent-compiler-flags-to-enable-parallelization/4300) points to `-ftree-parallelize-loops=N`, which uses the compiler's own threading runtime. Reference compiler for this project. The `local` locality specifier compiles under `-std=f2018` and `reduce` is rejected there as Fortran 2023 (**checked**, gfortran 16.2).
- **LLVM Flang.** Latest stable LLVM release is **LLVM 23.1.7** (released 2 December 2026; 23.1.0 released 26 August 2026, **checked** 7 December 2026). The [standards support table](https://flang.llvm.org/docs/FortranStandardsSupport.html) lists partial Fortran 2023 support and names coarrays and parameterized derived types with length parameters as the two major missing features. The [`do concurrent` page](https://flang.llvm.org/docs/DoConcurrent.html) and the [OpenMP mapping page](https://flang.llvm.org/docs/DoConcurrentConversionToOpenMP.html) describe mapping loops to the host or a device with `-fdo-concurrent-to-openmp`, which is available only together with `-fopenmp` (**checked**, page text on 6 December 2026). The source stays free of OpenMP. The compile flags `-fopenmp` and `-fdo-concurrent-to-openmp` are allowed under the language rule because they only ask the compiler to parallelize `do concurrent`; they belong on benchmark rows, not on the default build. Multi-image features remain experimental via PRIF/Caffeine, with coindexed access and atomic subroutines unsupported (**checked**); coarray halo exchange should not be expected to run there yet.

**GPU offload of `do concurrent`, compile-only flags (checked 6-7 December 2026).** The source stays free of OpenMP and of vendor directives. These flags belong on `--bench` rows, not on the default build.

- **NVIDIA, nvfortran:** latest release is **NVIDIA HPC SDK 26.11** (November 2026; also ships `26.11ng-beta`, an LLVM Flang-based next-generation `nvfortran`, **checked** 7 December 2026). `-stdpar=gpu` (or `-stdpar`, which defaults to GPU) offloads `do concurrent` to an NVIDIA GPU, Pascal or newer, with implicit data movement ([HPC Compilers User's Guide](https://docs.nvidia.com/hpc-sdk/compilers/hpc-compilers-user-guide/), section 8.3, **checked**). `-stdpar=multicore` is the CPU-thread counterpart.
- **Intel, ifx:** consolidated into the **Intel oneAPI Toolkit 2026** (legacy `ifort` is discontinued, **checked** 7 December 2026). `-fiopenmp -fopenmp-targets=spir64 -fopenmp-target-do-concurrent` offloads `do concurrent` to Intel GPUs. The exact flag line was transcribed from the HipFT study ([arXiv:2408.07843](https://arxiv.org/abs/2408.07843), **checked** in the PDF). The compiler's official offload pages were not fetched from this environment (HTTP 403). Implicit host-device copies after each loop are the default; extra OpenMP data directives would violate the language rule and are not used.
- **AMD:** LLVM flang / ROCm `amdflang` device mapping (`-fopenmp -fdo-concurrent=device --offload-arch=gfx1151`, upstream `-fdo-concurrent-to-openmp=device`) is the portable path in this plan ([flang mapping page](https://flang.llvm.org/docs/DoConcurrentConversionToOpenMP.html), **checked**). Waves 33-53 verified live `amdflang 24.0.0` GPU offload across all 7 production archetypes on AMD Radeon 8065S (`gfx1151`, see [docs/gpu-results.md](gpu-results.md)). HPE's CCE has also been used for AMD offload in HipFT; it is not a required compiler here.
- **Not supported in this plan:** gfortran has no `do concurrent` GPU offload. No Fortran compiler in the plan targets an Apple GPU (Apple Silicon is a CPU target only).

- **LFortran.** Late-2026 releases are in the **0.67 to 0.69** alpha series (compiling `fpm` and LAPACK, with LLVM 23 alignment, **checked** 7 December 2026). The [user guide](https://docs.lfortran.org/en/usage/) calls it alpha, with partial Fortran 2023 support behind `--std=f23`. Not a target yet; worth a periodic build check.

### Package manager

- [fpm](https://github.com/fortran-lang/fpm) is the Fortran package manager and build system; latest release is **v0.14.0** (released 20 November 2026, **checked** 7 December 2026), adding default parallel builds (`--jobs`), refined `[features]` and `[profiles]` support (introduced in v0.13.0), expanded compiler support (Flang, LFortran, gfortran), and self-contained release binaries. `fortran-lang/setup-fpm` **v12** defaults to fpm v0.14.0. The [manifest reference](https://fpm.fortran-lang.org/spec/manifest.html) covers `fpm.toml`: executables from `app/`, tests from `test/` (each test program's exit status is the verdict), no `license` field required. `fpm build`, `fpm test` and `fpm run` are the whole workflow here.
- The fpm package registry's old index in [fortran-lang/fpm-registry](https://github.com/fortran-lang/fpm-registry) is stale (its `index.json` is dated 2021), and the hosted registry API returned errors from this environment on the day of the check, so registry name availability for the chosen name was checked against the stale index only. To verify again before any publish.

### Terminal color

- 24-bit color uses `ESC[38;2;R;G;Bm` (foreground) and `ESC[48;2;R;G;Bm` (background), and support is detected with the `COLORTERM` variable set to `truecolor` or `24bit`. Source: [termstandard/colors](https://github.com/termstandard/colors) and the [terminal support list](https://gist.github.com/XVilka/8346728).
- 256-color uses `ESC[38;5;Nm` and `ESC[48;5;Nm`, where indexes 16 to 231 are a 6x6x6 color cube with non-uniform channel levels `0, 95, 135, 175, 215, 255` (the wave 0 `rgb_to_256` rounds against equal spacing and must be fixed in wave 1 / issue #9 so dark values such as 40 map to 0 rather than 95). Source: [xterm control sequences](https://invisible-island.net/xterm/ctlseqs/ctlseqs.html).
- [NO_COLOR](https://no-color.org/): when the variable is present and not empty, programs should not emit color. This project honors it.
- Standard Fortran has no `isatty` and no terminal-size query, so color mode is chosen from environment variables. Terminal size comes from the terminal's escape-code reply or from environment variables. Roadmap wave 1 settles the details.
- Synchronized output: [DEC private mode 2026](https://github.com/contour-terminal/vt-extensions/blob/master/synchronized-output.md). `CSI ? 2026 h` starts a batched frame and `CSI ? 2026 l` ends it. A terminal that does not know the mode ignores it, and support can be probed with `CSI ? 2026 $ p` (**checked**: specification text).
- Display cells use the Unicode upper half block `▀` (U+2580): foreground is the top pixel, background is the bottom pixel (issue #5). That doubles vertical resolution and compensates for the usual 2:1 character aspect.
- Output volume: a full-color cell with both colors set is about 39 bytes (**derived**: 36 bytes of sequence at three-digit values plus 3 bytes of UTF-8 for a half block), so a full 160x48 repaint is about 300 KB. Writing a 261 KB string with `write(output_unit, '(a)', advance='no')` inserted no newlines on gfortran 16.2 (**checked**, one compiler, standard output piped to a counter). The later [renderer measurements](renderer-results.md) include GCC and Flang.

## 4. Look and feel

The original two sRGB ramps have become seven [OKLab](https://bottosson.github.io/posts/oklab/) themes in [swirltran_palette](../src/core/swirltran_palette.f90). [Display optics](display-optics.md) documents the OLED, CRT, vector and LCD profiles. [Renderer measurements](renderer-results.md) cover the bandwidth tradeoff on real terminals. Plain mode uses text and a density ramp.

The historical colors are references for the artwork. A [Sylvania Type 139 / ESPI](https://www.espimetals.com/index.php/technical-data/184-Phosphor%20Type%20139) sheet for P31 lists a 535 nm peak and CIE x = 0.285, y = 0.580 (checked 6 December 2026). Other CRT tables disagree. A theme cannot specify a unique physical P31 color across displays.

## 5. Verification status

- The [Wave 2 measurements](wave2-validation.md) and [benchmark tables](benchmarks.md) cover solver error and cost. The [numerical checks](math/verification.md) distinguish manufactured solutions from visual demonstrations.
- GCC and LLVM Flang run in [CI](../.github/workflows/ci.yml). LFortran remains a research candidate.
- [Keyboard results](keyboard-results.md) and CI cover POSIX terminal behavior. Native Windows supports batch use without POSIX raw input.

## 6. Language rule: what is checked

The rule (README): standard Fortran 2018 only, no C, no OpenMP, no libraries, optional extras in one module that is off by default.

**Historical baseline from 6 December 2026**

The observations below describe the original prototype. The [architecture guide](architecture.md) and [source hygiene checks](../test/check_hygiene.f90) describe the current build, including the optional extras module and Fortran 2018 locality features.

- No source or manifest file references `iso_c_binding`, `bind(c)`, OpenMP, or `ioctl`. The CI container's GCC is 16.2.0 (read from the CI log).
- The code compiles with `gfortran -std=f2018 -pedantic -Wall -Wextra` (gfortran 16.2) with no diagnostics. This is a one-compiler check; issue #6 tracks making it a standing gate.
- Features actually used: modules, deferred-length allocatable characters, `get_environment_variable`, `achar`, `nint`, `error stop` with an integer code, `iso_fortran_env` kinds. All are in Fortran 2008 or earlier, so the "2018 only" wording is conservative for the current code.

**Terminal plan under the rule:**

- Raw mode: save the exact prior tty state via `stty -g` through `execute_command_line`, enter raw mode with `stty raw -echo min 0 time 0`, and restore the saved `stty -g` state at exit (Fortran 2008). `stty` is a POSIX utility, not a library. Finite render demos do not enter raw mode.
- Non-blocking read, **checked once** (gfortran 16.2, Linux, a pseudo-terminal driven by a script, standard output captured):
  - A formatted read of `input_unit` with `advance='no'` returned end-of-file on the first poll with no key pending, and every later read returned error 5001 (a read after the end-of-file marker). It never recovered, so the plain formatted route does not work on this compiler.
  - Opening `/dev/tty` with `access='stream', form='unformatted'` and reading one byte repeatedly returned end-of-file while no key was pending, then returned the key (code 113 for `q`) on a later poll. This route works on this compiler, with the caveat that the file name `/dev/tty` is POSIX-specific.
  - This is one run on one compiler and one terminal type. The test must be repeated on gfortran on macOS, ifx, flang and LFortran before the project relies on it. Live input moves to the optional module only if the standard route fails on a target compiler.
- Pacing: standard Fortran has no sleep, so frames are paced by waiting in a `system_clock` loop. That burns a core while waiting; wave 1 measures it.
- Size: the escape-code reply to a cursor-position or text-area-size query needs the same non-blocking read; the environment variables `COLUMNS` and `LINES` are often not exported by the shell, so a fixed default is the fallback.
- Interrupts: standard Fortran has no signal handling. With `stty raw`, Ctrl-C arrives as a byte the program reads and can act on. Outside raw mode Ctrl-C ends the program without restoring the terminal.

## 7. An external research note, checked

An outside research note on the roadmap was reviewed on 6 December 2026. The pieces that shaped this repository's docs and issues were checked against primary sources, with these results.

**Confirmed**

- Critical Rayleigh numbers for convection between free-slip plates: 27 pi^4 / 4 = 657.51 and critical wavenumber pi / sqrt(2) = 2.221 (**derived**, recomputed here; the no-slip values 1707.76 and 1100.65 are standard literature values, **to verify** against Chandrasekhar's *Hydrodynamic and Hydromagnetic Stability* before they go into a test tolerance).
- The numerical-viscosity estimate for linear semi-Lagrangian interpolation and its worked example (section 2; **derived**).
- The exact transform projection and its cost (section 2; **checked** by running it).
- GCC 16 shared-memory coarrays, their link flag and environment variables (section 3; **checked** in the manual, not run).
- Synchronized output mode and its probe sequence (section 3; **checked**).
- Standard `iso_fortran_env` provides `compiler_version()` and `compiler_options()` for recording the build in benchmark output (Fortran 2008).

**Corrected or not supported**

- The note said miniWeather has no `do concurrent` variant. It does (`miniWeather_mpi_do_concurrent.F90` in its Fortran directory). The prior-art entry above is corrected.
- The note gave a fit `Nu ~ 0.14 Ra^0.29` for 2D convection and pointed to a 2025 scaling paper ([arXiv:2506.13213](https://arxiv.org/abs/2506.13213)) to verify it. That paper's abstract assumes classical `Nu ~ Ra^(1/3)` scaling and derives a Reynolds-number scaling; it does not provide that fit. The actual primary 2D DNS reference with that scaling is Johnston and Doering (2009), *Phys. Rev. Lett.* 102, 064501 ([arXiv:0811.0401](https://arxiv.org/abs/0811.0401), **checked** 7 December 2026), which reports `Nu ~ 0.138 Ra^0.285` (consistent with `2/7`) for fixed-temperature and fixed-flux rigid-plate 2D Rayleigh-Benard convection up to `Ra = 10^10`. Wave 4 compares against it only with matching geometry, boundary conditions, Prandtl number, and averaging, and gates primarily on exact linear onset and internal Shraiman-Siggia budgets.
- The note said flang's `do concurrent` mapping lists `reduce` as supported. The mapping page says LLVM 22 has partial support for `reduce` (**checked**).
- The note said flang's status page lists events as unsupported. The standards table says events have experimental support through PRIF; image selectors and atomic subroutines are listed as unsupported (**checked**).
- The note proposed calling libc (terminal attributes, sleep, size query, signals) through `iso_c_binding`. That conflicts with the language rule and is dropped from the default build.
- The note's per-compiler flags for ifx and nvfortran were not checked and are left out of the plan until a machine with those compilers is available.

**Adopted** (reflected in the roadmap and issues)

- Terminal and renderer work before physics, with a bytes-per-frame budget; staggered grid; exact projection with its cubic-cost caveat; Taylor-Green and rotation tests for advection quality.
- Benchmark rules: sweep the grid size, report nanoseconds per cell update, median and percentile intervals, checksum validation before timing, automatic environment capture, raw data published. The first-principles reason is that at 160x96 the whole state is cache-resident, so timings there mostly measure loop overhead and synchronization (**derived** from the state size).
- Palette in a perceptual color space with theme options; phosphor persistence as an option.
- Namelist scenario files and an input replay file (both standard Fortran, no dependencies).
- A coarray toolchain check early, because the toolchain is the risk.

**Deferred or not adopted**

- Writing a data file format by hand for external analysis, probes and sounding diagrams, lesson packs, a history-of-forecasting mode, ensembles and data assimilation, a global-circulation mode, and a split-out compiler conformance suite. These are interesting, but each is beyond the stated purpose (a terminal simulation and a benchmark). They can be reconsidered after wave 4.
- Machine-learning coupling, a shared multi-user session, and anything needing a library or network access: they conflict with the no-library, no-network goals.
- Outreach to other benchmark authors: not a repository task.
