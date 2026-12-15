# GPU Offload Spike Results (Issue #14)

Test program: [experiments/gpu/dc_offload_spike.f90](../experiments/gpu/dc_offload_spike.f90) (100% standard Fortran 2018 `do concurrent` with zero `!$omp`, zero `!$acc`, zero CUDA, zero C). Runs 10 steps x 20 stride-2 red-black SOR sweeps on a `512x512` `real32` grid, keeps state resident across timed steps, and measures MCUPS and short-horizon drift against the explicit-loop CPU reference.

## Target & Compiler Status Table

| Target / Vendor | Compiler & Compile-Only Offload Flags | Status | Median MCUPS | Drift vs CPU Reference | Notes |
|---|---|---|---:|---|---|
| CPU reference (x86_64 CI) | `gfortran 16.2.0 -std=f2018 -O3` | **PASS (CPU ref)** | `89.23` | `rel_l2 = 0.000E+00`, `max_abs = 0.000E+00` | Verified on GitHub-hosted Linux CI |
| **gfortran GPU** | None | **Unsupported** | - | - | gfortran has no `do concurrent` GPU offload |
| **Apple GPU (Metal)** | None | **Unsupported** | - | - | No Fortran compiler in this plan offloads `do concurrent` to Apple Metal; Apple Silicon is CPU-only |
| **NVIDIA GPU (Fortran `do concurrent`)** | `nvfortran 26.11 -O3 -stdpar=gpu` | **Not tested** | - | - | Requires NVIDIA HPC SDK (`nvfortran`) |
| **NVIDIA RTX 4090 24 GB (GPU roofline ref)** | `CUDA 13.1 nvcc -O3 -arch=sm_89` (external scratch harness, zero CUDA in repo) | **Measured (6-tier)** | `408.1` (`512x512`) / `4703.7` (`4K MAC`) / `7473.0` (`4K LBM`) | Same MAC RB-SOR20 + LBM D2Q9+D2Q5 equations | `903.17 GB/s` triad; **`567.1 FPS` MAC & `901.0 FPS` LBM at 4K UHD (`3840x2160`)**, SwirlMark `45,222` |
| **AMD GPU (`gfx1151`, Radeon 8065S)** | `amdflang 24.0.0 -O3 -fopenmp -fdo-concurrent=device --offload-arch=gfx1151` (`OMPX_EAGER_ZERO_COPY_MAPS=1`) | **PASS (6-tier + 3D + Euler)** | `535.7` (`512x512 MAC`) / `1141.9` (`1080p MAC`) / `937.5` (`4K MAC`) / `5550.1` (`512x512 AA LBM`) / `1471.7` (`4K AA LBM`) / `1068.5` (`128^3 3D AA LBM`) / `784.2` (`512x512 2D Euler`) | `PASS` (`0.00E+00` 2D/3D AA-pattern & VGPR-wavefront parity vs `explicit_loop`, `3.55E-08` f32 GPU FMA vs CPU on Euler HLLC) | `200.13 GB/s` triad; **`113.0 FPS` MAC (`131% BW`, `20.42x` vs CPU 1T) & `177.4 FPS` AA-LBM at 4K UHD (half DRAM footprint)**, **`509.5 FPS` (`128^3`, `81.1% BW`, 165 MB) 3D D3Q19 AA**, **`2,991.3 FPS` (`92.8x` vs CPU 1T, `6.08x` vs 16C Zen 5) 2D SSP-RK2 MUSCL-HLLC Euler**, SwirlMark **`13401`** (`11.97x` vs CPU 1T); zero `!$omp` or HIP in source |
| **Intel GPU** | `ifx 2026 -O3 -fiopenmp -fopenmp-targets=spir64 -fopenmp-target-do-concurrent` | **Not tested** | - | - | Requires Intel GPU + oneAPI `ifx` |

## Acceptance Rules Preserved

- Zero `!$omp`, `!$acc`, or CUDA in any source file; the default `fpm build` stays CPU single-image.
- When GPU hardware and vendor compilers are run, rows append directly to this table and to `--bench` JSONL output, gated on short-horizon drift `<= 10x` the CPU-vs-CPU `explicit_loop` vs `do_concurrent` drift.
