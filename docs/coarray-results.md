# Early Coarray Toolchain Check Results (Issue #10)

Test program: [experiments/coarray/halo_check.f90](../experiments/coarray/halo_check.f90) (100% standard Fortran 2018, zero C, zero MPI, zero OpenMP). Performs a 1D row-slab periodic north/south halo exchange (`512x64` `real64` slab per image, `2 * 512 * 8 = 8,192 bytes/exchange`, 2,000 timed exchanges) and verifies every received halo element bit-for-bit.

## Compiler & Runtime Results Table

| Compiler / Version | Build Command | Images | Halo Latency (us/exch) | Halo Bandwidth (MB/s) | Verdict | Notes |
|---|---|---:|---:|---:|---|---|
| GCC / gfortran `16.2.0` (`gcc:latest` CI) | `gfortran -std=f2018 -O3 -fcoarray=single experiments/coarray/halo_check.f90` | 1 | single-image local copy | local copy | **PASS** | Baseline single-image build |
| GCC / gfortran `16.2.0` (`gcc:latest` CI) | `gfortran -std=f2018 -O3 -fcoarray=lib experiments/coarray/halo_check.f90 -lcaf_shmem` | 2 (`GFORTRAN_NUM_IMAGES=2`) | **`10.426`** | **`785.74`** | **PASS** | Native `libcaf_shmem` ships in `gcc:latest` |
| GCC / gfortran `16.2.0` (`gcc:latest` CI) | `gfortran -std=f2018 -O3 -fcoarray=lib experiments/coarray/halo_check.f90 -lcaf_shmem` | 4 (`GFORTRAN_NUM_IMAGES=4`) | **`25.553`** | **`320.59`** | **PASS** | Clean 4-image shared-memory halo exchange |
| LLVM Flang `23.1.7` | N/A | N/A | N/A | N/A | **Unsupported today** | Coindexed image selectors (`u(:,1)[north]`) remain unsupported in upstream Flang per standards table |
| Intel `ifx` `2026` | `ifx -O3 -coarray=shared halo_check.f90` | - | - | - | **Not tested** | Compiler not installed on GitHub-hosted CI |
| LFortran `0.69` | N/A | N/A | N/A | N/A | **Not tested** | Multi-image coarrays experimental / not installed on CI |

## Implications for Wave 7 Coarray Solver

- **Confirmed feasible on GCC 16.2.0:** the official `gcc:latest` CI container ships `libcaf_shmem` and passes 2-image and 4-image periodic coindexed halo exchanges bit-for-bit with zero MPI and zero C dependencies.
- **Latency budget:** at `10.4 us` (2 images) to `25.6 us` (4 images) per `sync all` + halo exchange, per-sweep red-black SOR exchanges (`40 sync all` calls per 20 sweeps) cost `~0.4 - 1.0 ms/step`. At `512x512` (where a single serial step takes `~3.4 ms` in `real32` and `~5.6 ms` in `real64`), 2-image and 4-image coarray slab decomposition is latency-viable for Wave 7!
