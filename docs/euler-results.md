# Euler measurements

The real64 solver behind `swirltran euler3d` and the real32 benchmark have different grids, boundaries and timing contracts. This comparison uses an AMD Ryzen 9 5950X (16 cores, 32 logical CPUs), WSL2 on Windows, LLVM Flang 23.1.7 and an RTX 4090 with NVIDIA Fortran 26.11. These are local measurements. Host load varied, particularly during the face tests. Ranges show the spread of five repetitions, with no outlier removal.

## Interactive 3D Euler

A finite-volume cell needs the difference between the two fluxes normal to each axis. Adjacent faces can update the same cell, so concurrent iterations cover whole independent planes. X and Y passes own one z plane each. For Z, a worker owns a y row across z and preserves ascending k order. Each plane counts its own pressure and density repairs. The sum happens after the loop. [Flang's host mapping](https://flang.llvm.org/docs/DoConcurrentConversionToOpenMP.html) can distribute these loops with compiler flags. The default build stays serial.

[trajectory.f90](../experiments/euler/trajectory.f90) initializes a blast and a z-directed Sod problem with outflow boundaries at four sizes. It writes all five conserved arrays, step size, elapsed simulation time, step number and repair count after **each** of four CFL steps during an untimed warm-up. It then times five fresh four-step runs without rendering or writes.

| Grid | Initial state | Original serial | Revised serial | 16 threads | 16-thread min to max |
| --- | --- | ---: | ---: | ---: | ---: |
| 20 cubed | Blast | 4.13 | 3.69 | 1.30 | 1.13 to 1.43 |
| 20 cubed | Sod Z | 4.52 | 3.53 | 1.17 | 1.12 to 1.28 |
| 28 cubed | Blast | 11.13 | 9.01 | 2.95 | 2.75 to 4.47 |
| 28 cubed | Sod Z | 10.72 | 7.37 | 2.92 | 2.66 to 3.20 |
| 36 cubed | Blast | 21.55 | 18.18 | 5.86 | 5.58 to 6.03 |
| 36 cubed | Sod Z | 20.71 | 20.06 | 5.85 | 5.60 to 6.07 |
| 40 cubed | Blast | 29.88 | 25.61 | 7.88 | 7.60 to 8.14 |
| 40 cubed | Sod Z | 28.79 | 24.42 | 8.25 | 7.26 to 8.74 |

Units are median milliseconds per step except the last column. The 40 cubed blast ran 3.25 times as fast in the threaded build as in revised serial. Plane count limits concurrency and serial work remains. All three streams, including the [original solver](https://github.com/pueo-labs/swirltran/blob/11c769f4e8d106d61abec63a30e351c6ca2420d4/src/core/swirltran_euler3d.f90), matched byte for byte on this host (44,995,328 bytes, SHA-256 `38f7a7c33736d14b12d95ac4a380472f220793ae17f650a30b43a9b9ab1311c6`). The stream uses native representations. Compare builds on the same platform. CI repeats the serial versus threaded comparison with two workers.

## Stored face fluxes

```sh
swirltran bench euler         --size 512x512 --steps 4 --reps 5 --jsonl cell2.jsonl
swirltran bench euler-faces   --size 512x512 --steps 4 --reps 5 --jsonl face2.jsonl
swirltran bench euler3d       --size 96x96   --steps 4 --reps 5 --jsonl cell3.jsonl
swirltran bench euler3d-faces --size 96x96   --steps 4 --reps 5 --jsonl face3.jsonl
```

The original `do_concurrent` row solves both bounding faces of every cell in each direction. The optional `face_flux` row solves only positive faces into caller-owned storage. A second pass gathers the current and previous faces with periodic wrap. This halves HLLC calls while preserving the directional order, SSP-RK2 update and positivity repair. The approach trades arithmetic for data movement, as in [finite-volume GPU comparisons](https://www.mdpi.com/2076-3417/13/10/6193).

| Real32 case | HLLC solves per cell per stage | Extra storage per padded cell | Modeled bytes per active cell per full step |
| --- | ---: | ---: | ---: |
| 2D cell | 4 | 0 | 336 |
| 2D face | 2 | 32 B | 464 |
| 3D cell | 6 | 0 | 500 |
| 3D face | 3 | 60 B | 740 |

Storage is four bytes times components times dimensions. A padded stride of 96 at 96 cubed needs 53,084,160 extra bytes (50.625 MiB). The traffic estimate assumes one store and one memory read of each face vector per stage, with the neighbor's second read served from cache. Two stages add four times the storage per active cell. Padding, spills and cache misses can change measured traffic. The historical arithmetic intensities do not apply to the face rows.

[faces.f90](../experiments/euler/faces.f90) calls the same kernels as the CLI, bypassing the triad and text output. It alternates the two methods after one warm-up each. One sample times four full steps from a fresh vortex (2D, dt/dx 0.08) or periodic pressure pulse with shear (3D, 0.04). The timer excludes initialization and checking. Each sample must agree with the explicit serial result to relative L2 at most `1e-5` over all active conserved components.

| Target | Grid | Cell MCUPS, median (min to max) | Face MCUPS, median (min to max) |
| --- | --- | ---: | ---: |
| Flang one core | 512 squared | 2.997 (2.690 to 3.168) | 3.749 (1.864 to 4.403) |
| Flang 16 threads | 512 squared | 26.850 (18.676 to 30.519) | 33.319 (18.110 to 34.528) |
| NVIDIA GPU | 512 squared | 3.905 (3.076 to 4.783) | 2.703 (2.511 to 3.082) |
| Flang one core | 96 cubed | 1.356 (0.950 to 1.468) | 1.580 (1.519 to 2.021) |
| Flang 16 threads | 96 cubed | 13.964 (5.536 to 15.322) | 14.115 (5.501 to 15.556) |
| NVIDIA GPU | 96 cubed | 6.216 (5.606 to 7.045) | 5.156 (4.868 to 6.073) |

MCUPS counts millions of complete cell updates per second. Both CPU rows reported zero relative error. Both GPU variants reported `1.12e-8` in 2D and `1.68e-8` in 3D. A separate run with `NVCOMPILER_ACC_NOTIFY=1` confirmed CUDA launches for both stages of the face path. The table uses a run with tracing off. It includes launch, synchronization and any migration costs on WSL2. Device residency and hardware bandwidth were not measured.

**Decision.** Keep face storage opt-in across all targets. CPU medians favor it in 2D, the threaded 3D ranges nearly coincide and both GPU medians favor the cell kernel. Recheck on the intended machine before choosing. Neither scorecard nor historical throughput rows change.

**GPU regression.** The original 2D cell code under `-O3 -stdpar=gpu -gpu=cc89` barely moved the vortex. After one step the norm of the change was about `1.07e-4` against `0.432` in the serial loop. The four-step relative error was `8.73e-4` with contraction disabled. Reproducing on the original source and then passing indices by value with explicit periodic boundary branches isolated a working correction. The underlying compiler mechanism is unconfirmed. The CLI now checks four full steps of every field. The determinism profile also compares active bits after each step on smaller meshes.

## Reproduction

Run in Bash from the repository root with the compilers available. Use separate directories because the trajectory writer refuses to overwrite an existing stream. For the original timing, replace only the 3D solver with the linked revision. The experiment sources live outside the default build.

```sh
root=$PWD
work=$(mktemp -d)
src=$root/src/core
for build in serial host; do
  mkdir "$work/$build"
  cd "$work/$build"
  flags=(-O3 -ffp-contract=off)
  if [ "$build" = host ]; then
    flags+=(-fopenmp -fdo-concurrent-to-openmp=host)
  fi
  export OMP_NUM_THREADS=16 OMP_PROC_BIND=spread OMP_PLACES=cores
  flang "${flags[@]}" "$src"/swirltran_{kinds,status,rng,reduce,palette,euler,euler3d}.f90 \
    "$root/experiments/euler/trajectory.f90" -o trajectory
  ./trajectory
  flang "${flags[@]}" "$src"/swirltran_{kinds,status,rng,reduce,palette,euler,euler3d}.f90 \
    "$root/experiments/euler/faces.f90" -o faces
  if [ "$build" = serial ]; then taskset -c 0 ./faces; else ./faces; fi
done
cmp "$work/serial/trajectory.bin" "$work/host/trajectory.bin"
mkdir "$work/gpu"
cd "$work/gpu"
nvfortran -O0 -c "$src"/swirltran_{kinds,status,rng,reduce,palette}.f90
nvfortran -O3 -stdpar=gpu -gpu=cc89 -Minfo=accel "$src"/swirltran_{euler,euler3d}.f90 \
  "$root/experiments/euler/faces.f90" ./*.o -o faces
./faces
```

The NVIDIA build targets compute capability 8.9. Choose the matching architecture for other hardware using the [compiler guide](https://docs.nvidia.com/hpc-sdk/compilers/hpc-compilers-user-guide/index.html). The palette module triggered an internal compiler error with `-stdpar` on this installation. Compiling auxiliary modules for the host kept both timed solvers on the same optimized flags.

## Pencil-batched SIMD HLLC and HLLE (Wave 66, Issue #119)

The historical `do_concurrent` and `face_flux` rows call a per-face subroutine with data-dependent branches (`if (sL >= 0)` / `if (sS >= 0)` / `if (sR <= 0)`), which blocks auto-vectorization on both GCC and Flang. The optional `pencil_simd` variants (`euler3d_bench_step_pencil_sp`, `euler_bench_step_pencil_sp`, `mhd_bench_step_pencil_sp`) inline branch-free `minmod`, branch-free positivity blending, and 0/1-weighted HLLC/HLLE fluxes over unit-stride `i` pencils using L1-resident row buffers without allocating full 3D face-flux arrays.

```sh
swirltran bench euler3d-pencil --size 64x64 --steps 4 --reps 5 --jsonl e3p.jsonl
swirltran bench euler-pencil   --size 256x256 --steps 8 --reps 5 --jsonl e2p.jsonl
swirltran bench mhd-pencil     --size 256x256 --steps 30 --reps 5 --jsonl mp.jsonl
```

Single-core Linux arm64 measurements (default `-O3`, five reps, median MCUPS):

| Solver | Grid | GCC 16.2.0 baseline | GCC 16.2.0 `pencil_simd` | GCC ratio | Flang 22.1.8 baseline | Flang 22.1.8 `pencil_simd` | Flang ratio |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 3D Euler HLLC | 64 cubed | 2.86 (3.72 faces) | 15.67 (59.8 FPS) | 5.48x (4.21x vs faces) | 3.66 (5.55 faces) | 17.23 (65.7 FPS) | 4.71x (3.10x vs faces) |
| 2D Euler HLLC | 256 squared | 5.19 | 32.52 (496 FPS) | 6.27x | 7.46 | 37.04 (565 FPS) | 4.97x |
| 2.5D Flux-CT MHD | 256 squared | 13.55 | 31.94 (487 FPS) | 2.36x | 11.14 | 30.32 (463 FPS) | 2.72x |

Verification receipts:
- Under `-O3 -ffp-contract=off` (`--profile determinism`), `test/check_euler3d.f90`, `test/check_euler.f90`, and `test/check_mhd.f90` confirm zero bit mismatches between `pencil_simd` and scalar reference kernels across all conserved variables, plus Mach-50 near-vacuum positivity tests.
- Under default `-O3`, FMA contraction gives `simd_vs_scalar = 2.34e-8` to `3.41e-8` and `dc_vs_loop = 0.00e+00`.
- Both GCC (`-fopt-info-vec-optimized`) and Flang (`-Rpass=loop-vectorize`) CI jobs fail if `swirltran_euler3d.f90`, `swirltran_euler.f90`, or `swirltran_mhd.f90` lose SIMD loop vectorization.

## 1D IGR vs branch-free HLLC evaluation (Wave 67, Issue #122, No-Go)

[igr_1d_probe.f90](../experiments/euler/igr_1d_probe.f90) implements the Issue #122 first check: a standalone `real32` 1D Information Geometric Regularization step (unlimited linear reconstruction, local Lax-Friedrichs flux, warm-started Jacobi sweeps for entropic pressure `Sigma` with `alpha = 5 * dx^2`, SSP-RK2) against inline branch-free 1D MUSCL-HLLC on a 4096-cell Sod shock tube (1000 steps, 5 reps, pinned single arm64 core).

| Compiler | Inline branch-free HLLC | IGR-5 (5 Jacobi sweeps) | IGR-10 (10 Jacobi sweeps) | Sod L1(128) HLLC vs IGR-5 | Sod L1(4096) HLLC vs IGR-5 |
| --- | ---: | ---: | ---: | --- | --- |
| GCC 16.2.0 `-O3` | 36.55 MCUPS | 37.36 MCUPS (1.022x) | 28.90 MCUPS (0.791x) | 4.03e-3 vs 2.10e-2 (5.2x worse) | 2.21e-4 vs 8.84e-4 (4.0x worse) |
| Flang 22.1.8 `-O3` | 34.90 MCUPS | 38.30 MCUPS (1.097x) | 28.98 MCUPS (0.830x) | 4.03e-3 vs 2.10e-2 (5.2x worse) | 2.21e-4 vs 8.84e-4 (4.0x worse) |

Both compilers vectorized every loop of both solvers (`16 byte vectors, unroll 4` on GCC 16.2.0; `width: 4` on Flang 22.1.8). Because `euler3d-pencil` already reaches `15.7-17.2 MCUPS` (`60-66 FPS` at `64^3` on one core) and vectorized IGR with 5-10 Jacobi sweeps delivers `0.79x-1.10x` of vectorized HLLC (below the Issue #122 2x Go gate) with 4x-5x larger Sod L1 density error, Issue #122 was closed as a measured No-Go and the probe remains in `experiments/euler/igr_1d_probe.f90`.

## Single-side compact HLLC and vectorized interactive Euler / MHD (Waves 73-74)

In Wave 73, the branch-free HLLC flux formulation was refactored from computing both left and right star states (`fsl` and `fsr`, 9 divisions and ~50 live vector registers) to single-side compact Toro HLLC (`F = F_K + S_K_eff * (U*_K - U_K)`), selecting side `K in {L, R}` once via `wL_s` and cutting divisions to 4-5 and live vector registers to ~18. This accelerated both `real32` `pencil_simd` benchmarks and interactive `real64` solvers on both compilers with zero bit mismatches under `--profile determinism` (`-ffp-contract=off`). In Wave 74, the same SoA + branch-free pencil approach was applied to interactive `real64` 2.5D and 3D Flux-CT MHD (`swirltran_mhd.f90`, `swirltran_mhd3d.f90`).

Single-core Linux arm64 measurements (default `-O3`, five reps, median):

| Kernel / Workload | Grid | Precision | Prior baseline | Wave 73-74 GCC 16.2.0 | Wave 73-74 Flang 22.1.8 | Speedup (GCC) |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| `bench euler-pencil` | 256 squared | `real32` | 5.19 cell / 32.52 W66 MCUPS | **48.31 MCUPS** (737 FPS) | **38.20 MCUPS** (583 FPS) | 9.31x vs cell (1.49x vs W66) |
| `bench euler3d-pencil` | 64 cubed | `real32` | 2.86 cell / 15.67 W66 MCUPS | **21.79 MCUPS** (83.1 FPS) | **18.07 MCUPS** (68.9 FPS) | 7.62x vs cell (1.39x vs W66) |
| Interactive `euler3d` (`trajectory` blast) | 36 cubed | `real64` | 15.73 ms/step (GCC 1T) | **6.43 ms/step** (1T) | 11.00 ms/step (1T) / **3.92 ms/step** (4T, `cmp` exact) | 2.45x |
| Interactive `euler --order 5` (WENO5-Z) | 160x96, 10f | `real64` | 1949 ms | **1628 ms** | - | 1.20x |
| `bench mhd3d` (3D Flux-CT MHD) | 16 cubed | `real64` | 2.88 MCUPS | **10.45 MCUPS** (`div_rel = 6.70e-16`) | **10.43 MCUPS** (`div_rel = 6.55e-16`) | 3.63x |
| Interactive `mhd` (2.5D Flux-CT MHD) | 160x96, 20f | `real64` | 1317 ms | **858 ms** (`div_rel < 5e-15`) | **701 ms** (`div_rel < 5e-15`) | 1.53x (1.88x Flang) |
