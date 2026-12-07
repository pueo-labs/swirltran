# Wave 2 Validation Results

Measured on GitHub-hosted Linux x86_64 CI (`gcc:latest`, GCC 16.2.0, `fpm 0.14.0`) across default, `--profile strict` (`-std=f2018 -pedantic -Wall -Wextra -Werror`), `--profile debug` (`-fcheck=all -ftrapv -ffpe-trap=invalid,zero,overflow -finit-real=snan`), and `-O3` release runs.

## 1. Discrete MAC Operators & Pressure Projection (`test/check_operators.f90`)

| Check | Result | Gate |
|---|---|---|
| Exact adjointness `<G p, w>_f = -<p, D w>_c` (closed box + obstacle mask) | Pass (`rel err <= 1e-13` in `real64`) | Exact adjoint pair |
| Neumann cosine eigenmode `L phi = lambda phi` | Pass (`rel err <= 1e-5` in `real32`) | Exact eigenmode |
| Projector idempotence `P^2 = P` and symmetry `<P u, v> = <u, P v>` | Pass | `<= 1e-5` |
| 160x96 `real32` projection (DCT basis built in `real64`) | `div_sf = 1.41e-6` (`8.24e-7` default) | `<= 1e-5` |
| 3-solver agreement (`PRES_EXACT_DCT`, `PRES_EXACT_LOOP`, `PRES_RB_SOR`) | Pass (`max |p_a - p_b| <= 1e-4`) | Interchangeable |
| Doubly periodic projection (`BC_PERIODIC` orthonormal real DFT) | Pass (`div_sf <= 1e-5`) | `<= 1e-5` |
| Periodic red-black SOR odd-dimension guard | Rejected cleanly (`status_t` error) | No silent corruption |

## 2. Advection: Solid-Body Gaussian Rotation (`64x64`, 1 full turn, 128 steps)

| Advection scheme | Relative L2 error | Peak (exact = 1.0) | Signed mass drift | Positivity |
|---|---|---|---|---|
| Semi-Lagrangian bilinear (`ADV_BILINEAR`) | `3.756e-1` | `0.5325` | `+7.60e-3` | `min >= -1e-6` |
| Clamped MacCormack (`ADV_MACCORMACK`) | `9.984e-2` | `0.9419` | `+2.86e-3` | `min >= -1e-6` |

MacCormack reduces relative L2 error by **3.76x** and preserves **94.2%** of peak amplitude versus 53.3% for bilinear. Uniform-shift periodic bilinear advection conserves total mass to `<= 1e-5`.

## 3. Periodic Taylor-Green Vortex Decay (`64x64`, `nu_phys = 5.0e-3`, `dt = 8.0e-3`, 50 steps)

| Advection scheme | Total viscosity `nu_tot = nu + nu_num` | Numerical viscosity `nu_num` | Post-projection `div_sf` |
|---|---|---|---|
| Semi-Lagrangian bilinear (`ADV_BILINEAR`) | `7.899e-3` | `2.899e-3` | `2.71e-7` |
| Clamped MacCormack (`ADV_MACCORMACK`) | `5.835e-3` | `8.351e-4` | `2.61e-7` |

Clamped MacCormack cuts numerical viscosity by **3.47x** relative to bilinear semi-Lagrangian advection (`nu_num = 8.35e-4`, or `0.167 * nu_phys <= 0.43 * nu_phys`), comfortably satisfying the Wave 7 Karman vortex-shedding feasibility rule (`Re_eff >= 70` at target `Re = 100`).

## 4. Vorticity Confinement Oracles (`test/check_smoke.f90`)

- Uniform flow: exact `0.0` force.
- Solid-body rotation (constant vorticity): `<= 1e-5` interior perturbation (mirrors corner vorticity at walls).
- Localized Gaussian vortex: positive kinetic-energy spin-up (`KE_1 > KE_0`).

## 5. 160x96 Headless MAC Smoke Solver Performance (`-O3`, GCC 16.2.0)

Command: `fpm run --flag "-O3" -- --demo smoke --headless --size 160x96 --frames 60`

- Grid: `160x96`, `BC_WALL`, `ADV_MACCORMACK`, `PRES_EXACT_DCT`, `dt = 0.025`, `nu_phys = 1.5e-4`, `vort_eps = 0.35`
- Measured wall time: `251.20 ms` for 60 steps = **`4.187 ms/step`** (**239 FPS** headless)
- Post-projection scale-free divergence: **`div_sf = 4.497e-6`** (`<= 1e-5` gate)
- Kinetic energy / enstrophy at step 60: `KE = 1.535e-1`, `enstrophy = 2.707e+1`
- Bitwise deterministic checksum: **`0xEDDA0F33`** (exact match across repeated runs on the same toolchain)

## 6. Offline Scene-Pack Verification & Security Hardening (`test/check_scene_pack.f90`)

- Independent hand-calculated 4x4 linear ramp oracle round-trips bit-for-bit, including single-quote escaping (`'` -> `''`) in Fortran namelist strings.
- Pure-Fortran synthetic generators (`taylor_green` truth set and `ridge_split` showcase set) round-trip cleanly with verified 8-hex-digit canonicalized IEEE bit checksums.
- Negative fault-injection and security gates all pass: `..` traversal rejection, control-character and backslash path rejection, >256 MB OOM DoS cap verified before allocation, NaN payload rejection, tampered binary payload checksum rejection, bad magic rejection, and truncated binary rejection.

## 7. Bug-Hunt Findings Resolved During Wave 2

1. **Stack overflow prevention for large grids:** moved 6 velocity-advection scratch arrays (`u_hat`, `u_lo`, `u_hi`, `v_hat`, `v_lo`, `v_hi`) into preallocated `mac_grid_t` workspaces and made vorticity confinement scratch arrays `allocatable`, keeping hot-loop stack usage flat even at `2048x2048`.
2. **Eager `merge()` out-of-bounds read caught by `--profile debug`:** replaced `merge(u(i, 1), u(i, j - 1), j == 1)` in `diffuse_velocity_ftcs` with `u(i, max(1, j - 1))` (and likewise for `ny`, `nx`).
3. **gfortran `-ftrapv` descriptor overflow on `allocatable = transpose(...)`:** replaced `ps%tx_t = transpose(ps%tx)` in `pressure_init` with explicit loops, passing all `--profile debug` traps cleanly.
4. **C preprocessor `/*` comment trap under `fpm -cpp`:** removed `docs/media/*.png` wildcard text from Fortran comments/strings in `app/main.f90`.
5. **Scene-pack OOM & namelist injection hardening:** added pre-allocation `inquire(size=...)` verification, 256 MB element-count cap, finite positive `dx_m`/`dy_m`/`dt_s` checks, and `nml_quote()` escaping.
