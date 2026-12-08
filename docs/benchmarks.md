# CPU, Vectorization, and Multi-Compiler Benchmark Results

Measured on GitHub-hosted Linux x86_64 CI (`gcc:latest`, GCC 16.2.0, `fpm 0.14.0`, `-std=f2018 -O3 -march=x86-64`).

Reproduce both solvers with one command:

```sh
fpm run --profile release -- --bench-sweep --solver both --steps 20 --reps 5 --jsonl bench.jsonl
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

## Wave 6 LBM Grid Sweep (`lbm_d2q9_d2q5`, MLUPS, GCC 16.2.0 `-std=f2018 -O3`)

Pull-fused SoA D2Q9 BGK fluid + D2Q5 thermal lattice with Guo (2002) forcing (`modeled_b_cell = 112 B/cell` in `f32`, `224 B/cell` in `f64`, measured alongside `39.48 GB/s` own real64 triad BW on CI run `47897664991`):

| Grid | Variant | Precision | Median MLUPS | `[min..max]` | ns/cell | Est. GB/s | % Triad BW | `f32` vs `f64` / `dc` vs `loop` | Receipt |
|---|---|---|---:|---|---:|---:|---:|---|---|
| `160x96` | `explicit_loop` | `f32` | `26.65` | `[26.58..26.71]` | `37.52` | `2.98` | `8%` | `3.89E-07` | PASS |
| `160x96` | `whole_array` | `f32` | `115.21` | `[114.03..115.50]` | `8.68` | `12.90` | `33%` | `3.89E-07` | PASS |
| `160x96` | `do_concurrent` | `f32` | `26.91` | `[26.85..26.91]` | `37.17` | `3.01` | `8%` | `3.89E-07` | PASS |
| `160x96` | `explicit_loop` | `f64` | `20.10` | `[19.97..20.11]` | `49.76` | `4.50` | `11%` | `0.00E+00` | PASS |
| `160x96` | `whole_array` | `f64` | `59.47` | `[59.12..59.54]` | `16.82` | `13.32` | `34%` | `0.00E+00` | PASS |
| `160x96` | `do_concurrent` | `f64` | `56.90` | `[56.82..56.95]` | `17.58` | `12.75` | `32%` | `0.00E+00` | PASS |
| `256x256` | `explicit_loop` | `f32` | `21.91` | `[20.49..22.43]` | `45.63` | `2.45` | `6%` | `3.10E-07` | PASS |
| `256x256` | `whole_array` | `f32` | `116.44` | `[115.34..117.28]` | `8.59` | `13.04` | `33%` | `3.10E-07` | PASS |
| `256x256` | `do_concurrent` | `f32` | `22.97` | `[22.83..22.99]` | `43.53` | `2.57` | `7%` | `3.10E-07` | PASS |
| `256x256` | `explicit_loop` | `f64` | `20.30` | `[20.19..20.31]` | `49.25` | `4.55` | `12%` | `0.00E+00` | PASS |
| `256x256` | `whole_array` | `f64` | `54.00` | `[52.96..55.05]` | `18.52` | `12.10` | `31%` | `0.00E+00` | PASS |
| `256x256` | `do_concurrent` | `f64` | `56.51` | `[55.87..56.85]` | `17.70` | `12.66` | `32%` | `0.00E+00` | PASS |
| `512x512` | `explicit_loop` | `f32` | `22.15` | `[22.13..22.19]` | `45.15` | `2.48` | `6%` | `2.30E-07` | PASS |
| `512x512` | `whole_array` | `f32` | `75.35` | `[72.05..76.12]` | `13.27` | `8.44` | `21%` | `2.30E-07` | PASS |
| `512x512` | `do_concurrent` | `f32` | `22.80` | `[22.77..22.84]` | `43.86` | `2.55` | `6%` | `2.30E-07` | PASS |
| `512x512` | `explicit_loop` | `f64` | `16.52` | `[16.48..16.52]` | `60.53` | `3.70` | `9%` | `0.00E+00` | PASS |
| `512x512` | `whole_array` | `f64` | `10.25` | `[9.08..10.27]` | `97.56` | `2.30` | `6%` | `0.00E+00` | PASS |
| `512x512` | `do_concurrent` | `f64` | `45.53` | `[45.50..45.60]` | `21.96` | `10.20` | `26%` | `0.00E+00` | PASS |

### Key MAC vs LBM Observations

- **Whole-array `cshift` wins in cache (`256x256 f32`: `116.44` vs `21.91 MLUPS`, 5.3x faster):** lifting periodic wrap-around out of the inner cell loop lets gfortran vectorize the D2Q9+D2Q5 arithmetic cleanly.
- **Whole-array spills out of L3 cache (`512x512 f64`: `10.25 MLUPS`):** allocating 20 temporary `512x512` `real64` planes (`~40 MB`) causes DRAM thrashing, whereas `do_concurrent` stays fused in registers (`45.53 MLUPS`, 2.75x faster than `explicit_loop` and 4.4x faster than `whole_array`).
- **MAC vs LBM wall-clock parity:** at `512x512 f64`, MAC `do_concurrent` (`46.45 MCUPS`) and LBM `do_concurrent` (`45.53 MLUPS`) run at nearly identical cell rates, while LBM uses 2.5x less modeled traffic per update (`224` vs `560 B/cell`) and requires no global elliptic pressure solve, at the cost of acoustic CFL time-step sizing (`u <= 0.1` lattice units per step).

## Optimization Report Audit (`-fopt-info-vec-optimized -fopt-info-loop-optimized`)

- gfortran 16.2.0 vectorizes hot stencil loops with 16-byte SSE2 vectors (`-march=x86-64`, unroll factor 2) and hoists loop invariants.
- Without parallelization flags, gfortran executes `do concurrent` on a single thread; its throughput matches `explicit_loop` within the `[min..max]` interval and is therefore explicitly marked **serial fallback** above.
- At `512x512`, `whole_array` trails `explicit_loop` and `do_concurrent` by 13-16% because stride-2 red-black array sections split each colour into two separate passes over memory, doubling cache-line traffic relative to row-interleaved stride-2 sweeps.

## Compiler & Parallelization Flag Matrix (Updated Wave 18)

| Compiler | Parallel / optimization flags (compile-only, zero `!$omp` in source) | Status | Key `512x512` result |
|---|---|---|---|
| **GCC / gfortran 16.2.0** | `-std=f2018 -O3` (serial baseline) | Verified in CI | MAC `77.7` (`f32`) / `46.5` (`f64`) MCUPS; LBM `75.4` (`f32`) / `45.5` (`f64`) MLUPS |
| **GCC / gfortran 16.2.0** | `-std=f2018 -O3 -ftree-parallelize-loops=4` | Verified in CI (run `47961997417`) | Triad `52.70 GB/s` (+28%); LBM `whole_array f64` `33.27 MLUPS` (3.2x over serial `10.25`); MAC RB-SOR slows (`41.5` `f32` / `28.4` `f64`) due to thread barrier overhead per stride-2 sweep |
| **LLVM Flang 22.1.8** | `-O3` (serial baseline, 2nd compiler) | Verified in CI (run `47964155044`) | Triad `40.83 GB/s`; MAC `51.1` (`f32`) / `46.6` (`f64`) MCUPS; LBM `whole_array f32` `74.2 MLUPS`, `do_concurrent f32` `62.5 MLUPS` (2.7x faster than gfortran `f32` LBM), `dc_vs_loop = 0.00E+00` |
| **LLVM Flang 22.1.8** | `-O3 -fopenmp -fdo-concurrent-to-openmp=host` | Verified in CI (run `47964155044`) | **Zero `!$omp` in source, real multi-core `do concurrent` scaling:** MAC `do_concurrent` **`81.51 MCUPS` (`f32`, 1.60x)** and **`66.27 MCUPS` (`f64`, 1.42x, 82% triad BW)**; LBM `do_concurrent f64` **`43.17 MLUPS` (2.02x)**; all `dc_vs_loop(f64) = 0.00E+00` |
| Intel `ifx` 2026 | `-O3 -qopenmp -fopenmp-do-concurrent` | Not tested (compiler not installed on CI) | - |
| NVIDIA `nvfortran` 26.11 | `-O3 -stdpar=multicore` / `-stdpar=gpu` | Not tested (compiler/GPU not installed on CI) | - |

### Multi-Compiler Correctness Receipt Catch (Wave 18)

Running the strict `rel_l2_vs_loop` receipt on **LLVM Flang 22.1.8** immediately caught two real cross-compiler subtleties:
1. **Triad DCE:** LLVM `-O3` dead-code-eliminated a pure repeated `a = b + s*c` loop until `measure_triad_gbs` varied `scalar` per repetition and fed a Fortran `volatile` sink (`triad BW = 14.87 GB/s` serial on Flang 22.1.8).
2. **Nested `cshift`:** LLVM Flang 22.1.8 silently miscompiled nested `cshift(cshift(f(:,:,q), s1, dim=1), s2, dim=2)` in LBM `whole_array`. Replacing nested `cshift` with pure whole-array periodic array-section pulls restored `0.00E+00` equivalence across both compilers.
