# Coarray Toolchain Check and Wave 7 Solver Scaling Results (Issue #10)

All coarray programs use 100% standard Fortran 2018 coarrays (`-fcoarray=lib -lcaf_shmem`
on GCC 16.2.0): zero C, zero MPI, zero OpenMP.

## 1. Early Halo-Exchange Microbenchmark (`experiments/coarray/halo_check.f90`)

1D row-slab periodic north/south halo exchange (`512x64` `real64` slab per image,
`8,192 bytes/exchange`, 2,000 timed exchanges, bit-for-bit verification):

| Compiler / Version | Build Command | Images | Halo Latency (us/exch) | Halo Bandwidth (MB/s) | Verdict |
|---|---|---:|---:|---:|---|
| GCC 16.2.0 (`gcc:latest` CI) | `gfortran -std=f2018 -O3 -fcoarray=single halo_check.f90` | 1 | local copy | local copy | **PASS** |
| GCC 16.2.0 (`gcc:latest` CI) | `gfortran -std=f2018 -O3 -fcoarray=lib halo_check.f90 -lcaf_shmem` | 2 | **`10.426`** | **`785.74`** | **PASS** |
| GCC 16.2.0 (`gcc:latest` CI) | `gfortran -std=f2018 -O3 -fcoarray=lib halo_check.f90 -lcaf_shmem` | 4 | **`25.553`** | **`320.59`** | **PASS** |
| LLVM Flang 23.1.7 | N/A | N/A | N/A | N/A | Unsupported today |
| Intel `ifx` 2026 / LFortran 0.69 | N/A | - | - | - | Not tested on CI |

## 2. Wave 7 Multi-Image Coarray 2D MAC Solver (`experiments/coarray/mac_coarray_solver.f90`)

Decomposes the 2D staggered MAC divergence + 20 red-black SOR sweeps + projection +
FTCS scalar diffusion step (`real64`, 12 steps, 5 timed repetitions after warm-up)
across `num_images()` 1D row slabs with exact global red-black parity and coindexed
north/south halo exchange.

Measured in CI (run `47907135979`, GCC 16.2.0 `-std=f2018 -O3 -fcoarray=lib -lcaf_shmem`,
GitHub-hosted Linux x86_64 4-vCPU runner):

### Exact Parity Against Single-Image Serial `do concurrent`

| Images | Grid | `rel_L2` (`p` and `q` vs serial `do_concurrent`) | Verdict |
|---:|---|---:|---|
| 1 | `64x64` | `0.000E+00` | **PASS** |
| 2 | `64x64` | `0.000E+00` | **PASS** |
| 4 | `64x64` | `0.000E+00` | **PASS** |

### Fixed-Size Strong Scaling (`512x512` total grid, `real64`)

| Images | Coarray (ms/step) | Serial `do_concurrent` baseline (ms/step) | Median MCUPS | `[min..max]` | Speedup vs serial `do_concurrent` |
|---:|---:|---:|---:|---|---:|
| 1 | `12.04` | `9.97` | `21.77` | `[21.51..21.83]` | `0.83x` |
| 2 | **`6.99`** | `9.75` | **`37.49`** | `[25.39..38.22]` | **`1.40x`** |
| 4 | `7.39` | `9.75` | `35.48` | `[22.16..35.55]` | `1.32x` |

### Growing-Size Weak Scaling (`512 x 128*nimg`, constant work per image, `real64`)

| Images | Global Grid | Coarray (ms/step) | Serial `do_concurrent` baseline (ms/step) | Median MCUPS | `[min..max]` | Speedup vs serial `do_concurrent` |
|---:|---|---:|---:|---:|---|---:|
| 1 | `512x128` | `2.99` | `2.41` | `21.92` | `[21.56..22.11]` | `0.81x` |
| 2 | `512x256` | `3.78` | `4.87` | `34.68` | `[34.57..34.81]` | `1.29x` |
| 4 | `512x512` | `7.42` | `9.72` | `35.32` | `[34.50..35.44]` | `1.31x` |

## 3. Observations and GCC 16.2.0 Compiler Note

- **Real multi-core speedup with zero MPI/OpenMP/C:** 2-image `libcaf_shmem` cuts `512x512` `real64` step time from `9.75 ms` (single-image `do concurrent`) to `6.99 ms` (`1.40x`), bit-exact to `0.000E+00`.
- **Why 4 images plateaus on the 4-vCPU runner:** 20 red-black SOR sweeps require 40 colour-level `sync all` + halo exchanges per step (86 barriers total including velocity/scalar halos). On a shared 4-vCPU cloud VM, DRAM bandwidth saturation plus 4-image barrier latency (`25.6 us * 86 = 2.2 ms/step`) offsets the halved per-image compute.
- **Compiler bug found and avoided (GCC 16.2.0):** passing an explicit-shape dummy coarray (`real(real64) :: a(nx, 0:ny_loc+1)[*]`) into a contained helper subroutine triggered an internal compiler error (`nx from exchange_halo referenced in _caf_accessor_main_a_4`). Direct coindexed access on allocatable coarrays (`p(:, 0) = p(:, ny_loc)[south]`) compiles cleanly and passes bit-exact parity.
