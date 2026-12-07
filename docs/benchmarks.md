# Wave 3 Benchmark Results

Measured on GitHub-hosted Linux x86_64 CI (`gcc:latest`, GCC 16.2.0, `fpm 0.14.0`, `-std=f2018 -O3 -march=x86-64`).

Reproduce with one command:

```sh
fpm run --profile release -- --bench-sweep --steps 20 --reps 5 --jsonl bench.jsonl
```

## Methodology and Equivalence Rule (Issue #8)

- Every variant executes the exact same 2D staggered MAC divergence + 20 red-black SOR pressure sweeps + pressure-gradient projection + FTCS scalar diffusion step (`solver = mac_rbsor20`).
- Modeled memory traffic per cell update per step: `B_cell = (3 * 20 + 10) * elem_bytes = 280 B/cell` (`real32`) and `560 B/cell` (`real64`), printed alongside estimated GB/s so it is never confused with a measured hardware STREAM counter.
- Timing uses 64-bit `system_clock`, excludes warm-up steps, and reports median and exact `[min..max]` order-statistic range across `reps = 5` (93.75% exact nonparametric coverage).
- Every row must pass the correctness receipt (`rel_l2_vs_loop <= 1e-5` in `real32`, `<= 1e-12` in `real64`, and `rel_l2_vs_f64 <= 1e-3`) before timing counts.

## Memory Bandwidth Ceiling (Own Pure-Fortran Triad Kernel)

- Kernel: `a(i) = b(i) + s * c(i)` on 2,000,000 `real64` elements (`24 B/elem` modeled traffic, 48 MB total footprint).
- Measured CI median: **`44.25 GB/s`** (`GCC 16.2.0 -O3 -march=x86-64`).

## Multi-Variant Grid Sweep (GCC 16.2.0, `-std=f2018 -O3`)

| Grid | Variant | Precision | Median MCUPS | `[min..max]` | ns/cell | Est. GB/s | % Triad BW | Concurrency / Vectorization Status | Receipt |
|---|---|---|---:|---|---:|---:|---:|---|---|
| `160x96` | `explicit_loop` | `f32` | `77.44` | `[76.50..77.48]` | `12.91` | `21.68` | `49%` | Serial, 16-byte SIMD vectorized | PASS |
| `160x96` | `whole_array` | `f32` | `74.98` | `[70.56..75.10]` | `13.34` | `21.00` | `47%` | Serial, 16-byte SIMD vectorized | PASS |
| `160x96` | `do_concurrent` | `f32` | `78.36` | `[77.95..78.45]` | `12.76` | `21.94` | `50%` | Serial fallback (single-thread, 16-byte SIMD) | PASS |
| `160x96` | `explicit_loop` | `f64` | `50.16` | `[49.67..50.31]` | `19.94` | `28.09` | `63%` | Serial, 16-byte SIMD vectorized | PASS |
| `160x96` | `whole_array` | `f64` | `50.80` | `[38.45..51.02]` | `19.68` | `28.45` | `64%` | Serial, 16-byte SIMD vectorized | PASS |
| `160x96` | `do_concurrent` | `f64` | `50.90` | `[50.72..51.08]` | `19.65` | `28.50` | `64%` | Serial fallback (single-thread, 16-byte SIMD) | PASS |
| `256x256` | `explicit_loop` | `f32` | `77.52` | `[76.70..77.89]` | `12.90` | `21.71` | `49%` | Serial, 16-byte SIMD vectorized | PASS |
| `256x256` | `whole_array` | `f32` | `72.55` | `[71.04..73.59]` | `13.78` | `20.31` | `46%` | Serial, 16-byte SIMD vectorized | PASS |
| `256x256` | `do_concurrent` | `f32` | `77.81` | `[76.95..78.20]` | `12.85` | `21.79` | `49%` | Serial fallback (single-thread, 16-byte SIMD) | PASS |
| `256x256` | `explicit_loop` | `f64` | `47.73` | `[47.52..47.96]` | `20.95` | `26.73` | `60%` | Serial, 16-byte SIMD vectorized | PASS |
| `256x256` | `whole_array` | `f64` | `43.32` | `[42.95..43.50]` | `23.08` | `24.26` | `55%` | Serial, 16-byte SIMD vectorized | PASS |
| `256x256` | `do_concurrent` | `f64` | `48.12` | `[47.99..48.27]` | `20.78` | `26.95` | `61%` | Serial fallback (single-thread, 16-byte SIMD) | PASS |
| `512x512` | `explicit_loop` | `f32` | `77.62` | `[77.19..77.99]` | `12.88` | `21.73` | `49%` | Serial, 16-byte SIMD vectorized | PASS |
| `512x512` | `whole_array` | `f32` | `65.10` | `[64.63..65.97]` | `15.36` | `18.23` | `41%` | Serial, 16-byte SIMD vectorized | PASS |
| `512x512` | `do_concurrent` | `f32` | `77.65` | `[76.97..78.58]` | `12.88` | `21.74` | `49%` | Serial fallback (single-thread, 16-byte SIMD) | PASS |
| `512x512` | `explicit_loop` | `f64` | `46.59` | `[45.74..46.84]` | `21.47` | `26.09` | `59%` | Serial, 16-byte SIMD vectorized | PASS |
| `512x512` | `whole_array` | `f64` | `40.39` | `[40.25..40.67]` | `24.76` | `22.62` | `51%` | Serial, 16-byte SIMD vectorized | PASS |
| `512x512` | `do_concurrent` | `f64` | `46.45` | `[45.53..46.92]` | `21.53` | `26.01` | `59%` | Serial fallback (single-thread, 16-byte SIMD) | PASS |

## Cross-Variant and Precision Drift

| Grid | `do_concurrent` vs `explicit_loop` (`f64` rel L2) | `f32` vs `f64` (rel L2) |
|---|---:|---:|
| `160x96` | `0.00E+00` | `2.14E-06` |
| `256x256` | `0.00E+00` | `3.81E-05` |
| `512x512` | `0.00E+00` | `3.50E-05` |

## Optimization Report Audit (`-fopt-info-vec-optimized -fopt-info-loop-optimized`)

- gfortran 16.2.0 vectorizes hot stencil loops with 16-byte SSE2 vectors (`-march=x86-64`, unroll factor 2) and hoists loop invariants.
- Without parallelization flags, gfortran executes `do concurrent` on a single thread; its throughput matches `explicit_loop` within the `[min..max]` interval and is therefore explicitly marked **serial fallback** above.
- At `512x512`, `whole_array` trails `explicit_loop` and `do_concurrent` by 13-16% because stride-2 red-black array sections split each colour into two separate passes over memory, doubling cache-line traffic relative to row-interleaved stride-2 sweeps.

## Compiler & Parallelization Flag Matrix

| Compiler | Parallel `do concurrent` flags (compile-only, zero `!$omp` in source) | Status |
|---|---|---|
| GCC / gfortran 16.2.0 | `-std=f2018 -O3` (serial baseline; tested in CI above) | Verified |
| GCC / gfortran 16.2.0 | `-std=f2018 -O3 -ftree-parallelize-loops=4` | Not tested yet |
| LLVM Flang 23.1.7 | `-O3 -fopenmp -fdo-concurrent-to-openmp=host` | Not tested (compiler not installed on CI) |
| Intel `ifx` 2026 | `-O3 -qopenmp -fopenmp-do-concurrent` | Not tested (compiler not installed on CI) |
| NVIDIA `nvfortran` 26.11 | `-O3 -stdpar=multicore` / `-stdpar=gpu` | Not tested (compiler/GPU not installed on CI) |
