# CPU, Vectorization, and Multi-Compiler Benchmark Results

For the optional `bench euler-faces` and `bench euler3d-faces` rows, see [paired CPU and GPU measurements](euler-results.md). The original cell kernels remain the scorecard rows.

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

## Compiler & Parallelization Flag Matrix (Updated Wave 53)

| Compiler | Parallel / optimization flags (compile-only, zero `!$omp` in source) | Status | Key result |
|---|---|---|---|
| **GCC / gfortran 16.2.0** | `-std=f2018 -O3` (serial baseline) | Verified in CI | `512^2`: MAC `77.7` (`f32`) / `46.5` (`f64`) MCUPS; LBM `75.4` (`f32`) / `45.5` (`f64`) MLUPS |
| **GCC / gfortran 16.2.0** | `-std=f2018 -O3 -ftree-parallelize-loops=4` | Verified in CI (run `47961997417`) | Triad `52.70 GB/s` (+28%); LBM `whole_array f64` `33.27 MLUPS` (3.2x over serial `10.25`); MAC RB-SOR slows (`41.5` `f32` / `28.4` `f64`) due to thread barrier overhead per stride-2 sweep |
| **LLVM Flang 22.1.8** | `-O3` (serial baseline, 2nd compiler) | Verified in CI (run `47964155044`) | Triad `40.83 GB/s`; MAC `51.1` (`f32`) / `46.6` (`f64`) MCUPS; LBM `whole_array f32` `74.2 MLUPS`, `do_concurrent f32` `62.5 MLUPS`, `dc_vs_loop = 0.00E+00` |
| **LLVM Flang 22.1.8** | `-O3 -fopenmp -fdo-concurrent-to-openmp=host` | Verified in CI (run `47964155044`) | **Zero `!$omp` in source, real multi-core `do concurrent` scaling:** MAC `do_concurrent` **`81.51 MCUPS` (`f32`, 1.60x)** and **`66.27 MCUPS` (`f64`, 1.42x, 82% triad BW)**; LBM `do_concurrent f64` **`43.17 MLUPS` (2.02x)**; all `dc_vs_loop(f64) = 0.00E+00` |
| **AMD ROCm `amdflang` 24.0.0** | `-O3 -march=native -fopenmp -fdo-concurrent=host` | Measured on 16C Zen 5 (Waves 39-53) | 4K MAC **`1499 MCUPS`** (`181 FPS`), 4K AA-LBM **`1650 MLUPS`** (`199 FPS`), `128^3` 3D LBM **`837 MLUPS`**, `96^3` 3D Euler **`62.2 MCUPS`**, SwirlMark **`23,275 - 25,653`** |
| **AMD ROCm `amdflang` 24.0.0** | `-O3 -fopenmp -fdo-concurrent=device --offload-arch=gfx1151` | Measured on Radeon 8065S (Waves 39-53) | All 7 archetypes GPU-offloaded with zero `!$omp`/HIP: `128^3` 3D LBM **`1068 MLUPS` (`509 FPS`)**, 2D Euler **`782 MCUPS` (`92.2x`)**, 3D Euler **`283 MCUPS` (`67.8x`, `70.9% BW`)**, MHD **`328 MCUPS` (`111% BW`)**, FFT **`49.7 GFLOP/s` (`87% BW`)** |
| Intel `ifx` 2026 | `-O3 -qopenmp -fopenmp-do-concurrent` | Not tested (compiler not installed on CI) | - |
| NVIDIA `nvfortran` 26.11 | `-O3 -stdpar=multicore` / `-stdpar=gpu` | Not tested (compiler/GPU not installed on CI) | - |

### Multi-Compiler Correctness Receipt Catch (Wave 18)

Running the strict `rel_l2_vs_loop` receipt on **LLVM Flang 22.1.8** immediately caught two real cross-compiler subtleties:
1. **Triad DCE:** LLVM `-O3` dead-code-eliminated a pure repeated `a = b + s*c` loop until `measure_triad_gbs` varied `scalar` per repetition and fed a Fortran `volatile` sink (`triad BW = 14.87 GB/s` serial on Flang 22.1.8).
2. **Nested `cshift`:** LLVM Flang 22.1.8 silently miscompiled nested `cshift(cshift(f(:,:,q), s1, dim=1), s2, dim=2)` in LBM `whole_array`. Replacing nested `cshift` with pure whole-array periodic array-section pulls restored `0.00E+00` equivalence across both compilers.

## SwirlMark Multi-Resolution Ladder (`Retro CRT` -> `4K UHD`)

Reproduce the 6-tier stress ladder and pure-Fortran scorecard PNG locally:

```sh
fpm run --profile release -- swirlmark --jsonl bench_swirlmark.jsonl --screenshot bench_card.png
swirltran bench 3d --steps 20 --reps 3                # 3D D3Q19 AA-LBM
swirltran bench euler --steps 20 --reps 3             # 2D Compressible Euler MUSCL-HLLC
swirltran bench euler-pencil --steps 20 --reps 5      # Vectorized single-side HLLC 2D Euler
swirltran bench euler3d --steps 20 --reps 3           # 3D Compressible Euler MUSCL-HLLC
swirltran bench euler3d-pencil --steps 4 --reps 5     # Vectorized single-side HLLC 3D Euler
swirltran bench mhd --steps 20 --reps 3               # 2.5D Flux-CT MHD
swirltran bench mhd-pencil --steps 30 --reps 5        # Vectorized pencil-batched 2.5D Flux-CT MHD
swirltran bench mhd3d --steps 20 --reps 7             # 3D Flux-CT MHD (median + [min..max] + div_rel)
swirltran bench fft --steps 20 --reps 3               # 2D 5-Smooth Stockham FFT
swirltran bench archetypes --screenshot roofline.png  # 11-point host scorecard + empirical f32/f64 roofline PNG
# Build and install a multi-core or GPU-offloaded local binary in one command:
bash tools/swirlmark.sh --install-fast ~/.local/bin/swirltran --install-target auto
```

### Wave 64-74 Benchmark Harness, SIMD Solvers & Roofline Updates (Issues #123, #124, #119)

- **`bench mhd3d` (#123, Wave 74):** Honors `--steps` with or without `--size`, removes the 3-rep cap on `--reps`, and reports median plus `[min..max]` in both terminal output and JSONL (`median_s`, `min_s`, `max_s`, `median_mcups`, `min_mcups`, `max_mcups`, `div_rel`). Wave 74 transposed internal `prim`/`fx`/`fy`/`fz` workspaces to SoA with branch-free pencil HLLE, lifting `16^3` `real64` throughput from `2.88` to **`10.45 MCUPS`** (`3.63x` on GCC 16; `10.43 MCUPS` on Flang 22) with `div_rel ~ 6.6e-16`.
- **`bench archetypes` & 11-point roofline card (#124, Waves 72 & 74):** Separates memory-bound streaming `axpy_stream` (`y = a*x + b` over 2M `real64` elements) from true in-register compute-bound `fma_peak_f32` and `fma_peak_f64` microkernels (`64.5` / `44.7 GFLOP/s` on ARM64 GCC 16.2.0; `89.3` / `44.5 GFLOP/s` on ARM64 Flang 22.1.8). Plots `euler-simd`, `euler3d-simd`, and `mhd-simd` directly above their scalar cell baselines (`11` total points) with clean decade ticks, dot-aware greedy label anti-overlap placement, leader lines, and right-aligned `f32`/`f64` compute roofs.
- **Single-side compact SIMD HLLC/HLLE (#119, Waves 73-74):** See [docs/euler-results.md](euler-results.md) for paired GCC 16 and Flang 22 measurements of `euler3d-pencil` (`21.79` / `18.07 MCUPS`), `euler-pencil` (`48.31` / `38.20 MCUPS`), `mhd-pencil`, interactive `euler3d`, and `mhd`/`mhd3d`.

Measured on **AMD Ryzen 9 5950X (Zen 3, 16C/32T)** using single-thread standard Fortran 2018 with our branch-free SIMD boundary-peeled LBM + bit-exact L2-cache temporal wavefront RB-SOR (`GCC 16.2.0 -std=f2018 -O3`, triad `25.19 GB/s`, and `-O3 -march=native`, triad `24.98 GB/s`) alongside the exact-equation **NVIDIA GeForce RTX 4090 (SM 8.9, 128 SMs, 24 GB VRAM)** GPU roofline reference (`CUDA 13.1 nvcc -O3 -arch=sm_89`, triad `903.17 GB/s`):

| Tier | Grid | Ryzen 9 5950X 1T (`-O3`) MAC / LBM | Ryzen 9 5950X 1T (`-march=native`) MAC / LBM | RTX 4090 GPU Roofline MAC / LBM | RTX 4090 Real-Time FPS (MAC / LBM) |
|---|---|---:|---:|---:|---:|
| `Retro CRT` | `160x96` | `84.98 MCUPS` / `75.03 MLUPS` (`5532.4` / `4884.7 fps`) | `75.92` / **`195.12`** (`4942.7` / **`12703.3 fps`**) | `24.63` / `1883.46` | `1,603.5` / `122,621.2 fps` |
| `Ref 512` | `512x512` | `85.92 MCUPS` / `65.04 MLUPS` (`327.7` / `248.1 fps`) | `68.70` / **`105.39`** (`262.1` / **`402.0 fps`**) | `408.07` / `21713.32` | `1,556.7` / `82,829.7 fps` |
| `720p HD` | `1280x720` | `76.89 MCUPS` / `56.62 MLUPS` (`83.4` / `61.4 fps`) | `71.59` / **`101.03`** (`77.7` / **`109.6 fps`**) | `1364.30` / `8484.15` | `1,480.4` / `9,205.9 fps` |
| `1080p FHD` | `1920x1080` | `75.41 MCUPS` / `54.18 MLUPS` (`36.4` / `26.1 fps`) | `69.27` / **`101.85`** (`33.4` / **`49.1 fps`**) | `2646.54` / `7294.67` | `1,276.3` / `3,517.9 fps` |
| `1440p QHD` | `2560x1440` | `75.33 MCUPS` / `62.93 MLUPS` (`20.4` / `17.1 fps`) | `64.29` / **`106.04`** (`17.4` / **`28.8 fps`**) | `3449.38` / `7428.30` | `935.7` / `2,015.1 fps` |
| `4K UHD` | `3840x2160` | **`72.99 MCUPS`** / `58.68 MLUPS` (**`8.8`** / `7.1 fps`) | `63.61` / **`103.62`** (`7.7` / **`12.5 fps`**) | `4703.70` / `7473.01` | **`567.1` / `901.0 fps`** |
| **SwirlMark** | Composite | **`701` (`1080P FHD CRUISER`)** | **`924` (`1080P FHD CRUISER`)** | **`45,222` (`4K EXASCALE READY`)** | **567-901 fps at 4K UHD** |

Pure-Fortran 2018 optimization impact (measured before vs after on the same single Zen 3 core):
- **Branch-free boundary-peeled SIMD LBM (`lbm_dc_opt_sp`):** removing inner-loop wraparound `if` checks, replacing two `/ rho` divisions with one reciprocal multiply, and factoring FMA collision expressions boosted single-thread AVX2 LBM from `19.8 MLUPS` (`2.4 fps`) to **`103.6 MLUPS` (`12.5 fps`, 5.23x speedup)** at 4K UHD and **`49.1 fps` at 1080p FHD** on 1 single core!
- **Bit-exact L2-cache temporal wavefront RB-SOR (`rbsor_wavefront_f32`):** advancing `W = 5` red-black sweeps in a diagonal row pipeline keeps only `~12` rows (`~360 KB`) hot inside L2 cache, lifting 4K UHD MAC throughput from `51.4 MCUPS` (`6.2 fps`) to **`73.0 MCUPS` (`8.8 fps`, +42%)** with `0.00E+00` numerical drift!
- **SwirlMark jump:** single-core Ryzen 9 5950X score more than doubled from `444` to **`924`** (+108%) in 100% standard Fortran 2018.

Architectural observations:
- **Single-thread CPU holds 30.2 FPS at Full HD (`1920x1080`):** pure standard Fortran 2018 MAC RB-SOR20 runs real-time Full HD fluid projection on a single Zen 3 core.
- **Tiny grids (`160x96`) favor CPU over GPU on MAC:** 40 stride-2 RB-SOR sweeps per step are kernel-launch-latency bound on a GPU (`1,603 fps` vs `5,682 fps` CPU), whereas LBM's single pull-fused kernel immediately rockets to `122,621 fps`.
- **L2 cache resonance at `512x512`:** the RTX 4090's 72 MB L2 cache holds the entire `512x512` LBM state (`29 MB`), sustaining **`21,713 MLUPS`** (`269%` of off-chip VRAM triad bandwidth!).
- **4K UHD (`3840x2160`, 8.29M cells):** the RTX 4090 saturates its `903.2 GB/s` memory bus (`146%` modeled BW via L2 reuse) to deliver **`567.1 FPS`** on MAC Navier-Stokes and **`901.0 FPS`** on thermal LBM.

### Gorgon Halo Unified-Memory APU (`AMD Ryzen AI Max+ PRO 495` + `Radeon 8065S gfx1151`, Wave 44)

Measured with `bash tools/swirlmark.sh --max-tier 6 --reps 5` using untouched standard Fortran 2018 source compiled with ROCm `amdflang 24.0.0` (zero `!$omp` directives, zero C, zero HIP; `OMPX_EAGER_ZERO_COPY_MAPS=1` for zero-copy unified memory on `gfx1151`):

| Tier | Grid | CPU 1T (`-O3 -march=native`) MAC / LBM | CPU 16C (`-fdo-concurrent=host`) MAC / LBM | AMD GPU (`gfx1151`, `-fdo-concurrent=device`) MAC / LBM | GPU Tier FPS (MAC / LBM) |
|---|---|---:|---:|---:|---:|
| `Retro CRT` | `160x96` | `278.33` / `395.13` | `55.47` / `1881.57` | `34.46` / `1382.88` | `2,243.7` / `90,031.0 fps` |
| `Ref 512` | `512x512` | `327.49` / `567.91` | `1048.61` / **`8240.44`** | **`535.65`** / **`5550.09`** | `2,043.4` / **`21,171.9 fps`** |
| `720p HD` | `1280x720` | `318.19` / `357.78` | `1538.08` / **`10020.32`** | **`1067.61`** / `1731.91` | `1,158.4` / `1,879.2 fps` |
| `1080p FHD` | `1920x1080` | `249.02` / `318.87` | **`1713.17`** / **`2746.52`** | **`1141.94`** / `1640.25` | `550.7` / `791.0 fps` |
| `1440p QHD` | `2560x1440` | `206.21` / `298.20` | `1627.90` / **`1909.64`** | `877.90` / `1412.39` | `238.1` / `383.1 fps` |
| `4K UHD` | `3840x2160` | `187.54` / **`339.42`** (`40.9 fps`) | **`1458.83`** (`175.9 fps`) / **`1642.25`** (`198.0 fps`) | **`937.52`** / **`1471.66`** | **`113.0` / `177.4 fps`** |
| **Triad BW** | `16M real64` | `47.60 GB/s` | `82.93 - 111.00 GB/s` | **`200.13 GB/s`** | `384 MB` working set |
| **SwirlMark** | Composite | **`3142`** (`4K EXASCALE READY`) | **`23275`** (`4K EXASCALE READY`) | **`13401`** (`4K EXASCALE READY`, `11.97x` vs CPU 1T ref) | All 6 tiers `PASS` |

Key pure-Fortran 2018 kernel optimization wins on this APU (Wave 39 -> Wave 44 on the exact same machine):
- **1-Array Bit-Exact AA-Pattern 2D LBM (`lbm_bench_step_aa_sp`, Wave 44):** replaces two-buffer ping-pong with Bailey et al. (2009) single-array Even/Odd pull-collide-push on odd-128B Row-Bundled SoA `q(ldx, 0:13, ny)`. Cuts memory footprint in half (`930 MB -> 465 MB` at 4K UHD; `720p HD` drops to `51.6 MB`, fitting wholly inside Zen 5's L3 cache), eliminates x86 RFO write-allocate, and preserves `0.00E+00` bit-exact parity. On 16 Zen 5 cores, `720p` LBM jumps `5.79x` (`1731 -> 10,020.32 MLUPS`, `10,873 FPS`), `1080p` jumps `2.47x` (`1112 -> 2,746.52 MLUPS`), `4K UHD` jumps `1.78x` (`924 -> 1,642.25 MLUPS`, **`198.0 FPS`**), and CPU Multi-Core SwirlMark climbs from `16,557` to **`23,275`** (`+40.6%`). On GPU `gfx1151`, `Ref 512` LBM rises from `4513` to **`5,550.09 MLUPS` (`21,172 FPS`, `26.75x` vs CPU 1T)** and `720p` rises to **`1,731.91 MLUPS`**.
- **Odd-128B Row-Bundled `W = 2` VGPR-Wavefront GPU MAC + `q_wavefront_w2_f32` (Wave 44):** bundles red/black pressure and divergence planes into `p_rb(ldx_rb, 0:1, ny)` / `d_rb(ldx_rb, 0:1, ny)` with odd-128B cacheline padding, fuses initial `pack+div` (`s=1`) and final `grad+unpack` (`s=steps`), and runs decoupled scalar `q` diffusion via a bit-exact `W = 2` wavefront (`0.00E+00` drift). Lifts GPU `Ref 512` MAC from `429.4` to **`535.65 MCUPS` (`+24.7%`)**, `720p` MAC to **`1,067.61 MCUPS`**, `4K UHD` MAC from `881.6` to **`937.52 MCUPS` (`113.0 FPS`, `20.42x` vs CPU 1T)**, and AMD GPU SwirlMark from `12,587` to **`13,401` (`11.97x` vs CPU 1T)**.
- **Mountain-Valley Diamond-Tiled Split Red/Black MAC (`steps_diamond_dc_f32`):** eliminates per-step pack/unpack and fuses `W = 5` RB-SOR sweeps per private L2-cache pass across independent `do concurrent` Mountain and Valley tiles, sustaining **`1458.83 - 1495.84 MCUPS` (`176 - 180 FPS` at 4K UHD)** on 16 Zen 5 cores.

### 7-Archetype Roofline CPU + GPU Suite (`swirlmark`, `bench 3d|euler|euler3d|mhd|fft`, Waves 50-53)

Measured on the same Gorgon Halo APU (`AMD Ryzen AI Max+ PRO 495` + `Radeon 8065S gfx1151`, ROCm `amdflang 24.0.0`, `OMPX_EAGER_ZERO_COPY_MAPS=1`) using `bash tools/swirlmark.sh --max-tier 6 --reps 5` on untouched pure standard Fortran 2018 `do concurrent` kernels (`real32`, zero `!$omp`, zero HIP/C):

| Benchmark Archetype | Grid | Modeled Traffic & AI | CPU 1T (`-O3 -march=native`) | CPU 16C (`-fdo-concurrent=host`) | AMD GPU `gfx1151` (`-fdo-concurrent=device`) | Receipt & Scaling |
|---|---|---|---:|---:|---:|---|
| **2D MAC RB-SOR20** | `3840x2160` (4K) | `528 B/cell`, `0.68 FLOP/B` | `187.74 MCUPS` (`22.6 FPS`) | **`1462.08 - 1499.28 MCUPS`** (`176 - 181 FPS`) | **`937.41 MCUPS`** (`113.0 FPS`, `131% BW`) | `20.96x` vs 1T ref, `PASS` |
| **2D AA-Pattern LBM** | `3840x2160` (4K) | `112 B/cell`, `1.34 FLOP/B` | `323.02 MLUPS` (`38.9 FPS`) | **`1620.08 - 1650.19 MLUPS`** (`195 - 199 FPS`) | **`1475.94 MLUPS`** (`177.9 FPS`, `83% BW`) | `0.00E+00` bit-exact, `PASS` |
| **3D D3Q19 AA LBM** | `128x128x128` | `152 B/cell`, `1.38 FLOP/B` | `49.36 MLUPS` (`23.5 FPS`) | **`837.36 MLUPS`** (`132.1% BW`, `399.3 FPS`) | **`1067.73 MLUPS`** (`162.3 GB/s`, `81.2% BW`, **`509.1 FPS`**) | `21.63x` vs 1T, half RAM (`165 MB`), `PASS` |
| **2D Euler MUSCL-HLLC** | `512x512` | `336 B/cell`, `1.85 FLOP/B` | `8.49 MCUPS` (`32.4 FPS`) | `68.90 - 128.91 MCUPS` (`263 - 492 FPS`) | **`782.44 MCUPS`** (`262.9 GB/s`, `131.4% BW`, **`2,984.8 FPS`**) | **`92.16x` vs 1T**, `dc_vs_loop = 3.55E-08 PASS` |
| **3D Euler MUSCL-HLLC** | `96x96x96` | `500 B/cell`, `2.56 FLOP/B` | `4.18 MCUPS` (`4.7 FPS`) | `62.24 MCUPS` (`70.4 FPS`, `25.8% BW`) | **`283.22 MCUPS`** (`141.6 GB/s`, `70.9% BW`, **`320.1 FPS`**) | **`67.76x` vs 1T**, `dc_vs_loop = 1.73E-08 PASS` |
| **2.5D Flux-CT MHD** | `512x512` | `680 B/cell`, `1.47 FLOP/B` | `12.63 MCUPS` (`48.2 FPS`) | `70.12 - 152.21 MCUPS` (`66 - 89% BW`) | **`327.80 MCUPS`** (`222.9 GB/s`, `111.2% BW`, **`1,250.5 FPS`**) | **`25.95x` vs 1T**, `divB = 1.49E-07`, `dc_l2 = 4.26E-08 PASS` |
| **2D 5-Smooth Stockham FFT** | `1024x1024` | `352 B/cell`, `0.28 FLOP/B` | `3.38 GFLOP/s` (`32.2 FPS`) | `17.47 - 36.26 GFLOP/s` (`77 - 120% BW`) | **`49.65 GFLOP/s`** (`174.8 GB/s`, `87.3% BW`, **`473.5 FPS`**) | **`14.69x` vs 1T**, `dc_vs_loop = 1.62E-07 PASS` |
| **Composite SwirlMark** | 6 tiers (`160x96 -> 4K`) | `STREAM Triad 200.2 GB/s` (GPU) | **`3,168 - 3,306`** | **`17,739 - 25,653`** | **`12,924 - 13,401`** (`11.2x - 12.0x` vs CPU 1T) | `4K EXASCALE READY`, all `PASS` |

Reference Wave 39 2-array 3D D3Q19 cube-size scaling on the same APU (`lbm3d_bench_step_opt_sp`, doubly-padded odd-cacheline strides eliminating the `128^3` power-of-2 L2/MALL aliasing cliff): `64^3` = `513.20` (16C) / **`1066.39 MLUPS` (`4,068 FPS`)** (GPU); `128^3` = `442.88` (16C) / **`1130.29 MLUPS` (`539 FPS`)** (GPU); `192^3` (7.08M voxels) = `470.35` (16C) / **`1055.41 MLUPS` (`149.1 FPS`)** (GPU).
