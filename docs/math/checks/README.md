# Check programs behind the numbers marked *checked*

Small standard-Fortran 2018 programs, not part of the fpm build (fpm only builds `src/`, `app/` and `test/`). Each prints the numbers quoted in the sibling documents. They are reference scripts for the maths, not the solver: the shipped kernels are tested against the same oracles by `test/`. No libraries; the only intrinsics used are `random_number`, `system_clock` and the usual maths.

Compiled and run with gfortran 16.2.0, `-std=f2018 -ffree-line-length-none -O2`, one run each. Programs that draw random numbers (`random_number`, default seed) give slightly different digits between runs and compilers; the documents quote ranges where that matters.

## Build

Programs that use the Poisson module need a precision selector compiled first. For example:

```text
gfortran -std=f2018 -ffree-line-length-none -O2 pm_prec64.f90 pm.f90 core.f90 -o core
gfortran -std=f2018 -ffree-line-length-none -O2 variance.f90 -o variance
```

Precision rows of [pressure.md](../pressure.md#3-exact-solve-by-fast-diagonalization-reference): build `projection_precision.f90` three times, with `pm_prec64.f90`, `pm_prec32.f90` (basis built in `real32`) or `pm_prec32d.f90` (basis built in `real64`, rounded) in front of `pm.f90`.

## Programs

| Program | Needs | Checks | Documented in |
|---|---|---|---|
| `core.f90` | `pm_prec64`, `pm` | operator adjointness, eigenvalues of the Neumann Laplacian, projector identities, semi-Lagrangian $`\lvert g\rvert`$, FTCS threshold, solid-body rotation orders and mass drift for bilinear and MacCormack | [operators](../operators.md), [advection](../advection.md), [diffusion](../diffusion-and-forcing.md) |
| `variance.f90` | - | variance growth $`\alpha(1-\alpha)h^2`$ per semi-Lagrangian step | [advection §3](../advection.md#3-consistency-numerical-diffusion-and-von-neumann-analysis) |
| `mass_uniform_shift.f90` | - | exact conservation of bilinear gather under uniform shift | [advection §5](../advection.md#5-conservation) |
| `projection_solenoidal.f90` | `pm_prec64`, `pm` | gradient removal and invariance of discrete-solenoidal fields | [operators §7](../operators.md#7-oracles-and-tolerances) |
| `projection_precision.f90` | `pm_prec*`, `pm` | divergence after projection at $`160\times96`$ in `real64` and `real32` | [pressure §3](../pressure.md#3-exact-solve-by-fast-diagonalization-reference) |
| `poisson_study.f90` | `pm_prec64`, `pm` | Jacobi formula, SOR at the formula $`\omega`$, red-black Gauss-Seidel, multigrid V(2,2) and V(1,1) cycle factors, own FFT-DCT against matmul-DCT, timing | [pressure §3 and §4](../pressure.md) |
| `scan_sor.f90`, `scan_sor_fine.f90` | `pm_prec64`, `pm` | SOR sweeps against $`\omega`$, weighted Jacobi, plain Jacobi non-convergence | [pressure §4](../pressure.md#4-iterative-solvers-analysed) |
| `neutral_curve.f90` | - | free-slip Rayleigh-Bénard neutral curve, $`27\pi^4/4`$, growth rates | [convection §1](../convection.md#1-linear-stability-the-onset-oracle) |
| `arakawa.f90` | - | conservation properties and order of the Arakawa Jacobian | [obstacles and vorticity §2](../obstacles-and-vorticity.md) |
| `moist_parcel.f90` | - | saturation adjustment against the pseudo-adiabat ODE, $`q_t`$ conservation | [weather and lbm §2](../weather-and-lbm.md) |
| `lbm_taylor_green.f90` | - | D2Q9 equilibrium moments and $`\nu=(\tau-\tfrac12)/3`$ | [weather and lbm §6](../weather-and-lbm.md) |
| `oklab.f90` | - | OKLab round trip, hand-written cube root | [display §2](../display.md#2-colour-pipeline) |
| `rng.f90` | - | xoshiro128\*\* with 32-bit words in `int64`, jump, seeding, statistics | [display §1](../display.md#1-random-source-in-standard-fortran-no-unsigned-type) |

## Reference vectors for the random source

The authors' C reference (Blackman and Vigna, public domain; `xoshiro128**` 1.1 with the published jump) was compiled on the box and gave exactly these 16 lines, which `rng.f90` reproduces (state words `12345678 9abcdef0 0fedcba9 87654321` in hexadecimal, then seeded with 42 through the Weyl and murmur3-finalizer scheme of [display §1](../display.md#1-random-source-in-standard-fortran-no-unsigned-type)):

```text
RAW
99981812
66666962
D3905550
309CBE4F
06991CB1
4EF39F2D
JUMP
08F2B73A
3AF55A38
609F9D07
SEED
 3805EA2C EB5CD984 1327AACB C5BA443D
A91E1CAC
207B36E9
1C987FFA
```

(The C source is not kept in this repository, which is C-free; it is the unmodified reference from the xoshiro authors' site with a small driver.) These vectors belong in the unit tests of wave 1.
