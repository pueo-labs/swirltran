# GPU Offload Spike Results (Issue #14)

Test program: [experiments/gpu/dc_offload_spike.f90](../experiments/gpu/dc_offload_spike.f90) (100% standard Fortran 2018 `do concurrent` with zero `!$omp`, zero `!$acc`, zero CUDA, zero C). Runs 10 steps x 20 stride-2 red-black SOR sweeps on a `512x512` `real32` grid, keeps state resident across timed steps, and measures MCUPS and short-horizon drift against the explicit-loop CPU reference.

## Target & Compiler Status Table

| Target / Vendor | Compiler & Compile-Only Offload Flags | Status | Median MCUPS | Drift vs CPU Reference | Notes |
|---|---|---|---:|---|---|
| CPU reference (x86_64 CI) | `gfortran 16.2.0 -std=f2018 -O3` | **PASS (CPU ref)** | `89.23` | `rel_l2 = 0.000E+00`, `max_abs = 0.000E+00` | Verified on GitHub-hosted Linux CI |
| **gfortran GPU** | None | **Unsupported** | - | - | gfortran has no `do concurrent` GPU offload |
| **Apple GPU (Metal)** | None | **Unsupported** | - | - | No Fortran compiler in this plan offloads `do concurrent` to Apple Metal; Apple Silicon is CPU-only |
| **NVIDIA GPU** | `nvfortran 26.11 -O3 -stdpar=gpu` | **Not tested** | - | - | Requires NVIDIA GPU + HPC SDK (not present on CPU-only CI) |
| **AMD GPU** | `flang 23.1.7 -O3 -fopenmp -fdo-concurrent-to-openmp=device --offload-arch=<arch>` | **Not tested** | - | - | Requires AMD ROCm GPU + LLVM Flang |
| **Intel GPU** | `ifx 2026 -O3 -fiopenmp -fopenmp-targets=spir64 -fopenmp-target-do-concurrent` | **Not tested** | - | - | Requires Intel GPU + oneAPI `ifx` |

## Acceptance Rules Preserved

- Zero `!$omp`, `!$acc`, or CUDA in any source file; the default `fpm build` stays CPU single-image.
- When GPU hardware and vendor compilers are run, rows append directly to this table and to `--bench` JSONL output, gated on short-horizon drift `<= 10x` the CPU-vs-CPU `explicit_loop` vs `do_concurrent` drift.
