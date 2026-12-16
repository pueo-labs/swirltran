# Heritage

swirltran is written in Fortran because of what Fortran was at its best: a language in which a scientist could write the equations, trust the compiler with the speed, and get an answer on paper. This page records that history with sources and says what each part of it means for the code. It is not a claim that the project reproduces that era. It is a set of habits borrowed on purpose.

## What Fortran was at its finest

This is a short, sourced account. It is deliberately about the first years and the library era, not about every dialect that followed.

**Mathematics that reads like the formula.** The 1954 goal was to let a programmer state a numerical procedure "using a concise language like that of mathematics" and still get an efficient program (Backus et al. 1957, p. 188). The 1957 paper's first example is the quadratic root as a single statement, and it points out that the translator computes `(B/2.0)` once and squares it by multiplication (p. 189).

**A compiler that did the clever part.** Backus wrote that the group "always regarded the real problem to be that of consistently producing object programs about as efficient as hand coded ones, because we figured that if we didn't do that, no one would use the system" (Backus 1981, presentation). The compiler had six sections. Robert Nelson and Irving Ziller built the one that analysed loops and array subscripts. Peter Sheridan optimised arithmetic expressions. Lois Haibt planned and programmed the section that split programs into basic blocks and estimated, by a Monte Carlo simulation, how often each would run. Sheldon Best wrote the register allocation that used those estimates (Backus 1981, pp. 33-35). The authors were "astonished" at transformations they "would not have thought to make as programmers ourselves" (p. 35).

**A scientist who owned the whole program.** Part of the aim was "a language which would make it possible for engineers and scientists to write programs themselves" (Backus 1981, p. 29). The 1957 paper gives one self-selected case: a programmer took a one-day course, wrote a 47-statement job in four hours, found his one error by reading the output, and estimated that hand coding would have taken about three days plus debugging (Backus et al. 1957, p. 188).

**Numbers and programs that travelled.** FORTRAN 66 was the first programming language standardised nationally and then internationally (Seven Ages). In 1962 Cleve Moler wrote a Fortran program for simultaneous equations whose card decks were passed around widely, including through the SHARE user group (Moler). EISPACK began as a translation of Algol procedures from the Wilkinson-Reinsch handbook into Fortran; its manual appeared in 1976 and LINPACK's in 1979 (Moler).

**Small, sharp, shared tools.** The BLAS drew a line between machine-tuned building blocks and the linear algebra written on top of them (BLAS). They were specified as Fortran subprograms in three levels, in 1979, 1988 and 1990. Netlib began in 1985 so that a researcher could fetch one routine instead of a tape-sized package, and it still hosts EISPACK, LINPACK, FFTPACK and LAPACK (Netlib). Moler wrote the first MATLAB so that students could use EISPACK and LINPACK without writing Fortran (Moler).

**The joy of a run that works.** On 20 April 1957 an unlabelled copy of the compiler deck reached the Westinghouse Bettis installation. Working largely by guesswork, the people there got it to compile a test program, got a diagnostic naming a missing comma in a particular statement, and then received 28 pages of correct results (Backus 1981, pp. 38-39). The 1957 paper ends by calling "the intellectual satisfaction of having formulated and solved some difficult problems of translation" almost a sufficient reward for the work. Lois Haibt, looking back in 2001, described the flow-analysis work as challenging rather than drudge work, and the project as exciting because it was new to the world (Haibt 2001).

**A promise that was measured.** The efficiency claim was made in 1954 "on the basis more of faith than of knowledge" (Backus 1981, p. 29). The 1957 paper then reported that the compiler does not normally produce programs appreciably longer than the corresponding hand-coded ones (Backus et al. 1957, p. 197), and the group recorded its own misses: a completion estimate of about six months that ran to April 1957, and early optimism that debugging would nearly disappear (Backus 1981, pp. 30-32).

The people on the 1957 paper were Backus, Beeber, Best, Goldberg, Haibt, Herrick, Nelson, Sayre, Sheridan, Stern, Ziller, Hughes and Nutt. Grace Mitchell joined in spring 1957 and wrote the Programmer's Primer (Backus 1981, p. 40).

## From value to practice

Each practice below is live in the repository and verified across Waves 0 through 53 ([ROADMAP.md](../ROADMAP.md)).

| Value from the history | What it means in this project |
|---|---|
| Source that reads like the formula | Each solver step is a short, named routine. Its header comment states the equation it implements and cites the source, and names follow the symbols in that source. The whole-array form is the teaching source; an explicit-loop form is kept as a measured baseline, and which is faster is published per compiler (ROADMAP wave 3). |
| Trust the compiler | The whole-array and `do concurrent` variants are the reference source. A hand-tuned variant (manual blocking, unrolling) is kept only if it beats the plain version by a margin stated in advance on every supported compiler. Otherwise it is deleted and the result is reported (ROADMAP wave 3). |
| A person owns the whole program | `fpm build`, `fpm test` and `fpm run` are the whole workflow. There are no dependencies, so one reader can follow a frame from scenario file to terminal without leaving the repository. |
| Portable numbers | Standard Fortran 2018 only, checked with `-std=f2018` (issue #6). Real kinds are named, never assumed. Reproducibility claims name compiler, flags and CPU, as under Honest limits. |
| Programs and libraries that outlive their machines | No dependencies, no C, committed reference outputs checked by `fpm test`, and a version number in every scenario file so old inputs keep working or fail with a clear message (`src/core/swirltran_scenario.f90`, `src/core/swirltran_scene.f90`). |
| Small, sharp tools | Advection, projection, buoyancy and rendering are separate routines that can each be run and tested headless. |
| A deck you can read and hand to someone | A scenario is a small plain-text namelist file with comment lines and a format version, one run per file (ROADMAP wave 7). The recorded input replay file is its companion. |
| A run that ends in a printed result | Every headless run ends with a plain-text summary in 80 columns, in the spirit of a line-printer listing. A sketch follows. |
| Built to last decades | The standard-only rule, a small surface and tests are the whole strategy. |

## A run summary, sketched

This is the 80-column plain-text format emitted by `src/core/swirltran_summary.f90` at the end of headless runs (shown with placeholder values):

```
SWIRLTRAN RUN SUMMARY
  scenario       plume.nml (format 1)
  solver         smoke, MAC grid, semi-Lagrangian with limited MacCormack
  grid           NNN x NNN    steps NNNN    dt N.NNNN
  real kind      real32
  compiler       gfortran X.Y    flags <as built>
  max |div u|    N.Ne-NN after projection    (limit 1e-5)
  dye mass       drift N.Ne-NN
  checksum       XXXXXXXX
  wall time      N.NN s       cells/s N.Ne+NN
  status         PASS
```


## Later practice that fits the same values

The history above is from the first years and the library era. Later Fortran practice added habits that still serve those values. This section records the ones this project is taking, including where the advice disagrees, and what the language rule buys and costs. A first look may come from novelty; a tool is kept because it is polished and because its numbers can be checked.

### Where the advice disagrees

| Question | The disagreement | What this project does |
|---|---|---|
| Whole-array syntax or explicit loops? | Whole-array form states the result in one go; many performance engineers trust simple loops more. Backus's 1977 lecture argued against word-at-a-time thinking (Backus 1978), which is our reason for keeping a whole-array path, not a claim he endorsed this project. | Keep both. The published variants (explicit loops, whole-array statements, `do concurrent`, and later coarrays) show which wins, per compiler (ROADMAP wave 3). |
| Derived types in hot code? | Abstract types help at the edges; indirection in inner loops is a risk. | Derived types may be used at the outer level. Kernels use plain arrays and plain loops. If dispatch is used, its cost is measured and must be negligible. |
| Coarrays or not? | Under the language rule, coarrays are the only standard way to split a run across images. Their value is not assumed. | A coarray run is always compared with a single-image `do concurrent` run on the same problem. Multi-node runs that need an extra library are out of scope. |
| Bit-for-bit or tolerance? | Some work demands bit-identical results; some accepts a stated tolerance. | Both, clearly labeled: a reproducible mode with a fixed reduction order, and a fast mode with documented tolerances. No speed number is published without saying which mode it used. |
| Is `execute_command_line` with `stty` still just Fortran? | It is a standard intrinsic, but it runs an external program. | Accepted as the least impure option, isolated in one module. Live input moves to the optional extras module only if the compiler test fails (see the language rule and issue #4). |
| Directives? | Vendor or OpenMP directives are everyday tools in some shops. | The default build has none. Experiments do not belong in the default build. |

### What we keep and measure

These practices are live in the repository and checked by `fpm test` and CI. None of them changes the language rule.

1. **Per-kernel, per-compiler numbers against the machine.** End-to-end times sit beside cells per second as a fraction of measured memory bandwidth, for each variant and each compiler.
2. **Tests with known answers and stored reference data.** `fpm test` on a clean checkout needs no other program. Closed-form or widely published cases (Taylor-Green decay, convection onset, and other simple known cases as they land) report error versus grid size.
3. **Budgets and conservation.** As the fields exist, mass, energy, enstrophy, heat and water are accounted for, with forcing and dissipation visible in the run summary and checked in tests. Numerical diffusion is reported separately from any physical diffusion. This is a diagnostic habit, not a claim that the program is a validated CFD code.
4. **A written reproducibility contract.** It states which results are bit-identical across runs, thread counts, image counts and compilers, and which are not. Stored checksums in CI enforce what is claimed. A fixed-reduction-order mode is available where it is needed, and its cost is measured.
5. **A compiler matrix with the strict standard.** gfortran is first; others follow as they allow. Builds used for published numbers use strict standard flags. A compile-only flag that only parallelizes `do concurrent` may appear on a labeled benchmark row, never on the default build.
6. **Named precision.** Real kinds are named. Once both are measured, 32-bit and 64-bit drift is reported.
7. **A readable reference path kept for good.** A slow, obviously correct version of each solver is kept as the test oracle for every later optimized path, and as the text a new reader starts with.
8. **A small kernel layer.** Advection, projection, buoyancy and rendering stay as separate, tested routines; the rest of the program is written in terms of them.
9. **Honest scaling.** For `do concurrent` and coarrays, report both a fixed-size (strong) and a growing-size (weak) series, with a single-image or single-thread baseline in absolute time, and with spread. Speedup is never published without that baseline (Hoefler and Belli, SC 2015).
10. **A short users' guide.** A plain document that states what the program computes, how it was tested, and its limits. It sits under the README, not in place of it.
11. **Composability.** A headless mode can write fields in a documented format so another program can read them.
12. **No GPU feature that needs code changes.** If a compiler can run the same source on a GPU with a flag and no source edits, that is an optional measurement, not a product goal. The display remains the terminal.

### What the language rule buys and costs

The rule (standard Fortran 2018, no C, no OpenMP in the source, no libraries, optional extras in one module off by default) is a portability and honesty constraint, not an aesthetic.

It buys a clean comparison of compiled Fortran with a carefully written competitor, a program that other people can build with `fpm` and a compiler and nothing else, and a single source text that does not depend on a vendor directive set.

It costs vendor directives, OpenMP in the source, MPI, C interop in the default build, and any Fortran library including stdlib. Those are accepted costs. In particular, binding to the C library for raw terminal control is not a loophole in the default build; it stays in the optional extras module, off by default.

The one practical cost is live keyboard input: standard Fortran has no guaranteed non-blocking read. Waves 1 and 8 resolved and verified POSIX `stty -g` + `/dev/tty` polling on real Linux and macOS PTYs ([docs/keyboard-results.md](keyboard-results.md)), keeping C interop out of the default build.

## Honest limits

- **Same code, same answers is a claim about a setup, not about the language.** The Fortran standard lets a processor "evaluate any mathematically equivalent expression, provided that the integrity of parentheses is not violated", and states that "mathematically equivalent expressions of numeric type can produce different computational results" (Fortran 2018 draft, 10.1.5.2.4). It also notes that parentheses can be used to control "the magnitude and accuracy of intermediate values". gfortran honours parentheses by default unless `-Ofast` is given (GNU Fortran manual), and fused multiply-add contraction is controlled by `-ffp-contract` (GCC manual). So any bit-for-bit claim here names a compiler, a version, the flags that affect rounding, and a CPU.
- **Parallel loops give up an order.** `do concurrent` iterations may execute in any order, so a reduction's summation order is a decision the project has to make and record, not something the language gives for free.
- **What lasts is often the algorithm and the interface, not the source.** SciPy has now replaced all of its Fortran 77 with other implementations, and contributors on that tracking issue name arithmetic IFs and computed GOTOs as the hard part of reading it (SciPy issue 18566). Modern Fortran dropped the arithmetic IF (Fortran 2018 draft, introduction). Writing in the modern subset is part of building for the long term.
- **Backus's own verdict was mixed.** In his 1977 lecture he argued that conventional languages, "Fortran and Algol 68" alike, keep us thinking one word at a time, and added that "some might say that I bear some responsibility" (Backus 1978, section 4). In the 1981 paper he wrote that it was "perhaps natural and inevitable" that languages like Fortran developed out of the von Neumann computer as they did, and he regretted that the FORTRAN IV compiler tried to be both fast and optimising (Backus 1981, pp. 41-42). Whole-array statements and `do concurrent` let a program state the shape of a result rather than walk it. That is our reading of where modern Fortran went, not something Backus said.
- **Weather history is easy to overstate.** The first computer forecasts, on ENIAC in 1950, were programmed "at the level of machine code; high-level languages such as FORTRAN were still in the future" (Lynch 2008). Fortran first reached IBM 704 sites in April 1957 (Backus 1981, p. 39). Fortran is a large part of modern weather and climate modelling, for example the Weather Research and Forecasting model, which its users' guide says is "primarily written in standard Fortran 90 (with some 2003 capabilities)" (WRF), but the 1950s forecasts were not Fortran.

## Style notes

The terminal look pairs warm, luminous phosphor green or amber defaults on a dark background with modern 24-bit perceptual colour and optional classic or vibrant themes. Printed output assumes 80 columns. The aesthetic honors every era of Fortran, from 1957 line-printer summaries and classic CRT scopes to a newcomer seeing live terminal fluid physics for the first time, without getting in the way of the physics or of plain output when colors are off.

## Sources

Accessed 6 December 2026. Page numbers for Backus (1981) are those of the Academic Press printing.

- **Backus 1981.** John Backus, "The History of FORTRAN I, II, and III", in R. L. Wexelblat (ed.), *History of Programming Languages*, Academic Press / ACM, 1981, pp. 25-45 (first published in ACM SIGPLAN Notices 13(8), August 1978). <https://softwarepreservation.computerhistory.org/FORTRAN/paper/p25-backus.pdf>
- **Backus 1981, presentation.** The transcript of Backus's talk at the same conference, same volume, pp. 45-66. <https://softwarepreservation.computerhistory.org/FORTRAN/paper/p45-backus.pdf>
- **Preliminary Report 1954.** J. W. Backus et al., *Preliminary Report, Specifications for the IBM Mathematical FORmula TRANslating System, FORTRAN*, IBM, 10 November 1954. <https://softwarepreservation.computerhistory.org/FORTRAN/BackusEtAl-Preliminary%20Report-1954.pdf>
- **Manual 1956.** *The FORTRAN Automatic Coding System for the IBM 704 EDPM: Programmer's Reference Manual*, IBM, 15 October 1956. <https://archive.computerhistory.org/resources/text/Fortran/102649787.05.01.acc.pdf>
- **Backus et al. 1957.** J. W. Backus, R. J. Beeber, S. Best, R. Goldberg, L. M. Haibt, H. L. Herrick, R. A. Nelson, D. Sayre, P. B. Sheridan, H. Stern, I. Ziller, R. A. Hughes and R. Nutt, "The FORTRAN Automatic Coding System", Proceedings of the Western Joint Computer Conference, Los Angeles, February 1957, pp. 188-198. <https://archive.computerhistory.org/resources/text/Fortran/102663113.05.01.acc.pdf>
- **Backus 1978.** John Backus, "Can Programming Be Liberated from the von Neumann Style? A Functional Style and Its Algebra of Programs" (1977 Turing Award Lecture), Communications of the ACM 21(8), 1978, pp. 613-641. <https://dl.acm.org/doi/10.1145/359576.359579>
- **Haibt 2001.** Lois Haibt, oral history conducted by Janet Abbate, IEEE History Center, 2 August 2001. <https://ethw.org/Oral-History:Lois_Haibt> (paraphrased here, not quoted).
- **Fortran 2018 draft.** ISO/IEC 1539-1:2018 final working draft J3/18-007r1, 28 August 2018, clauses 10.1.5.2.4 and 15.5.2.13 and the introduction. <https://j3-fortran.org/doc/year/18/18-007r1.pdf>
- **GNU Fortran manual,** "Options for Code Generation Conventions" (`-fno-protect-parens`), and the GCC manual, "Optimize Options" (`-ffp-contract`). <https://gcc.gnu.org/onlinedocs/>
- **Seven Ages.** Michael Metcalf et al., "The Seven Ages of Fortran", Journal of Computer Science & Technology 11(1), April 2011. <https://fortran.bcs.org/2011/JCST-Apr11-1.pdf>
- **Moler.** Cleve Moler, "The Origins of MATLAB", MathWorks. <https://www.mathworks.com/company/technical-articles/the-origins-of-matlab.html>
- **Netlib.** "The Netlib Mathematical Software Repository". <https://netlib.org/srwn/srwn21.html>
- **LAPACK.** LAPACK home page and FAQ. <https://www.netlib.org/lapack/>
- **BLAS.** J. Dongarra, "Basic Linear Algebra Subprograms" (CRC handbook chapter, 2005), <https://netlib.org/utk/people/JackDongarra/PAPERS/CRC-BLAS-2005.pdf>, whose reference list gives the three BLAS papers: Lawson, Hanson, Kincaid and Krogh, ACM TOMS 5:308-323 (1979); Dongarra, Du Croz, Hammarling and Hanson, ACM TOMS 14:1-17 (1988); Dongarra, Du Croz, Duff and Hammarling, ACM TOMS 16:1-17 (1990).
- **Lynch 2008.** Peter Lynch, "The ENIAC Forecasts: A Re-creation", Bulletin of the American Meteorological Society 89(1), 2008, pp. 45-55. <https://maths.ucd.ie/~plynch/Publications/ENIAC-BAMS-08.pdf>
- **WRF.** Weather Research and Forecasting model users' guide, "Compiling". <https://www2.mmm.ucar.edu/wrf/site/users_guide/compiling.html>
- **SciPy issue 18566.** "META: FORTRAN Code inventory", SciPy project, closed 18 December 2025. <https://github.com/scipy/scipy/issues/18566>
- **Hoefler and Belli, 2015.** Torsten Hoefler and Roberto Belli, "Scientific benchmarking of parallel computing systems: twelve ways to tell the masses when reporting performance results", SC '15, ACM, 2015. <https://dl.acm.org/doi/10.1145/2807591.2807644>
