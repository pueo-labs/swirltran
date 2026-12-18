# GPU Offload & 7-Archetype Roofline Results (Issue #14, Waves 3-53)

For the newer NVIDIA Euler measurements, including the corrected periodic cell path, see [the paired results](euler-results.md). The historical tables below describe earlier experiments.

Covers both the Wave 3 `512x512` MAC offload spike ([experiments/gpu/dc_offload_spike.f90](../experiments/gpu/dc_offload_spike.f90)) and all 7 production standard Fortran 2018 `do concurrent` benchmark archetypes (`swirlmark`, `bench 3d|euler|euler3d|mhd|fft`, orchestrated via `bash tools/swirlmark.sh` with zero `!$omp`, zero `!$acc`, zero CUDA/HIP, zero C). Every run keeps state resident on the device across timed steps and verifies short-horizon drift against the explicit-loop CPU reference.

## Target & Compiler Status Table

| Target / Vendor | Compiler & Compile-Only Offload Flags | Status | Median MCUPS | Drift vs CPU Reference | Notes |
|---|---|---|---:|---|---|
| CPU reference (x86_64 CI) | `gfortran 16.2.0 -std=f2018 -O3` | **PASS (CPU ref)** | `89.23` | `rel_l2 = 0.000E+00`, `max_abs = 0.000E+00` | Verified on GitHub-hosted Linux CI |
| **gfortran GPU** | None | **Unsupported** | - | - | gfortran has no `do concurrent` GPU offload |
| **Apple GPU (Metal)** | None | **Unsupported** | - | - | No Fortran compiler in this plan offloads `do concurrent` to Apple Metal; Apple Silicon is CPU-only |
| **NVIDIA GPU (Fortran `do concurrent`)** | `nvfortran 26.11 -O3 -stdpar=gpu` | **Not tested** | - | - | Requires NVIDIA HPC SDK (`nvfortran`) |
| **NVIDIA RTX 4090 24 GB (GPU roofline ref)** | `CUDA 13.1 nvcc -O3 -arch=sm_89` (external scratch harness, zero CUDA in repo) | **Measured (6-tier)** | `408.1` (`512x512`) / `4703.7` (`4K MAC`) / `7473.0` (`4K LBM`) | Same MAC RB-SOR20 + LBM D2Q9+D2Q5 equations | `903.17 GB/s` triad; **`567.1 FPS` MAC & `901.0 FPS` LBM at 4K UHD (`3840x2160`)**, SwirlMark `45,222` |
| **AMD GPU (`gfx1151`, Radeon 8065S)** | `amdflang 24.0.0 -O3 -fopenmp -fdo-concurrent=device --offload-arch=gfx1151` (`OMPX_EAGER_ZERO_COPY_MAPS=1`) | **PASS (all 7 archetypes)** | `937.4` (`4K MAC`) / `1475.9` (`4K AA LBM`) / `1067.7` (`128^3 3D AA LBM`) / `782.4` (`512^2 2D Euler`) / `283.2` (`96^3 3D Euler`) / `327.8` (`512^2 MHD`) / `49.65 GFLOP/s` (`1024^2 FFT`) | `PASS` (`0.00E+00` 2D/3D AA-LBM & MAC; `3.55E-08` 2D Euler; `1.73E-08` 3D Euler; `4.26E-08` & `divB=1.49E-07` MHD; `1.62E-07` FFT) | `200.19 GB/s` triad; **`113.0 FPS` MAC & `177.9 FPS` AA-LBM at 4K UHD**, **`509.1 FPS` (`81.2% BW`) 3D `128^3`**, **`2,985 FPS` (`92.2x` vs 1T) 2D Euler**, **`320.1 FPS` (`67.8x` vs 1T, `70.9% BW`) 3D Euler `96^3`**, **`1,250 FPS` (`111.2% BW`, `26.0x` vs 1T) 2.5D Flux-CT MHD**, **`473.5 FPS` (`87.3% BW`, `14.7x` vs 1T) 2D 5-smooth FFT**, SwirlMark **`12,924 - 13,401`**; zero `!$omp` or HIP in source |
| **Intel GPU** | `ifx 2026 -O3 -fiopenmp -fopenmp-targets=spir64 -fopenmp-target-do-concurrent` | **Not tested** | - | - | Requires Intel GPU + oneAPI `ifx` |

## Acceptance Rules Preserved

- Zero `!$omp`, `!$acc`, or CUDA in any source file; the default `fpm build` stays CPU single-image.
- When GPU hardware and vendor compilers are run, rows append directly to this table and to `--bench` JSONL output, gated on short-horizon drift `<= 10x` the CPU-vs-CPU `explicit_loop` vs `do_concurrent` drift.
