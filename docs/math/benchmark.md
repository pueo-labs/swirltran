# Benchmark metrics: throughput, bytes, drift, determinism, scaling

Notation: [math.md](../math.md#notation-defined-once). Applies to the wave 3 harness ([#8](https://github.com/pueo-labs/swirltran/issues/8)), the GPU rows ([#14](https://github.com/pueo-labs/swirltran/issues/14)) and the coarray series ([#10](https://github.com/pueo-labs/swirltran/issues/10)). Everything is **derived** unless tagged.

## 1. Throughput

One *cell update* is one cell advanced by one full time step of the named solver; for the smoke solver that includes the pressure solve, so its iteration count (or cycle count) must be reported next to MCUPS, or two solvers with different pressure algorithms are not comparable. Per-kernel rows (advection, projection, ...) count one pass over the cells.

```math
\mathrm{MCUPS}=\frac{N_{\rm cells}\,N_{\rm steps}}{10^{6}\,t},\qquad t_{\rm ns/update}=\frac{10^{3}}{\mathrm{MCUPS}},\qquad \mathrm{GB/s}=\frac{\mathrm{MCUPS}\cdot B}{10^{3}},
```

with $`B`$ the modelled bytes per cell update (§2); $`1\ \mathrm{MCUPS}\times1\ \mathrm{B}=10^{6}`$ B/s $`=10^{-3}`$ GB/s, with GB $`=10^9`$ bytes.

**Timer.** `system_clock(count, count_rate)` with `integer(int64)` arguments; a timed block must last at least $`10^{3}`$ clock ticks so that the quantization error is below $`0.1`$ percent. Warm-up runs are discarded (page faults and first touch, cache fill, the compiler's runtime start-up). **Interval:** for $`n`$ timed runs the range $`[t_{(1)},t_{(n)}]`$ contains the median with probability $`1-2^{1-n}`$ (order statistics): $`n=5`$ gives $`87.5`$ percent, $`n=7`$ $`96.9`$ percent, $`n=10`$ $`99.8`$ percent. Report the range and its coverage, not an unqualified "95 percent interval".

## 2. The bytes-moved model

Model bytes assume every array element is read or written once per pass and that the stencil neighbours come from cache. Then the model is a *lower bound* on traffic and the reported GB/s is a lower bound on the bandwidth used: the model never overstates efficiency. Bytes per cell, `real32` (double for `real64`):

| Kernel | Model | $`B`$ (`real32`) | Flops per cell (order) |
|---|---|---|---|
| divergence $`D`$ | read $`u,v`$, write one | $`12`$ | $`4`$ |
| gradient $`G`$ | read $`p`$, write two | $`12`$ | $`2`$ |
| red-black SOR or weighted Jacobi sweep | read $`p,d`$, write $`p`$ | $`12`$ | $`\sim8`$ |
| bilinear advection, one scalar | read $`q`$, $`u`$, $`v`$, write $`q`$ | $`16`$ | $`\sim30`$ |
| MacCormack, one scalar | three passes: forward, backward, correct+clamp | $`\sim48`$ | $`\sim90`$ |
| multigrid V(2,2) | $`\approx7`$ fine sweeps | $`\sim84`$ | $`\sim60`$ |
| exact transform solve (`matmul`) | compute-bound, not modelled in bytes | - | $`2(n_x+n_y)`$ multiply-adds, i.e. $`4(n_x+n_y)`$ flops: $`1{,}024`$ at $`160\times96`$ |
| D2Q9 pull-fused step | read $`9`$, write $`9`$ | $`72`$ ($`144`$ in `real64`); with a D2Q5 temperature about $`112`$ | $`\sim150`$ |
| triad $`a=b+sc`$ (ceiling) | three streams | $`12`$ | $`2`$ |

(Flop count of the exact solve: two forward and two inverse transforms cost $`2(n_yn_x^2+n_xn_y^2)`$ multiply-adds in total, which is $`2(n_x+n_y)`$ per cell, $`7.9\times10^6`$ at $`160\times96`$. Flop counts are rough orders for the roofline argument, not measurements.)

**Roofline.** With arithmetic intensity $`I=\text{flops}/B`$ well below one for every stencil row, the kernels are memory-bound and the throughput ceiling is $`\mathrm{MCUPS}_{\max}=10^{3}\cdot\mathrm{BW}[\mathrm{GB/s}]/B`$; for the D2Q9 step with $`\mathrm{BW}=20`$ GB/s that is $`278`$ MCUPS (`real32`). **The bandwidth ceiling is measured, not quoted:** an own Fortran triad over arrays much larger than the last-level cache (STREAM convention counts three streams, ignoring write-allocate traffic; **source**: McCalpin, STREAM documentation; not re-read). Report each row as a fraction of the triad's GB/s.

## 3. Drift against a reference and the validation gate

A row's timing is valid only if its result agrees with a reference of the same grid and step count ([ROADMAP](../../ROADMAP.md), wave 3: "a mismatch invalidates the timing").

```math
\mathrm{drift}_2=\frac{\lVert q-q_{\rm ref}\rVert_2}{\lVert q_{\rm ref}\rVert_2},\qquad \mathrm{drift}_\infty=\frac{\lVert q-q_{\rm ref}\rVert_\infty}{\lVert q_{\rm ref}\rVert_\infty},
```

with $`q_{\rm ref}`$ the explicit-loop `real64` CPU result for the same state (so `real32` rows show the precision loss as drift). Tolerance classes:

- **Bitwise**: same compiler, same flags, same machine, serial or deterministic parallel: equal checksums. The checksum is an integer hash of the raw bit patterns (`transfer` to `int32`, FNV-style folding with the 32-bit multiply of [display §1](display.md#1-random-source-in-standard-fortran-no-unsigned-type)), reproducible and independent of print formatting.
- **Round-off class**: different compilers, vectorization or contraction (fused multiply-add), or whole-array vs `do concurrent`, same precision: for $`N`$ steps of a stable, nearly linear kernel the drift grows at most like $`N\,c\,\epsilon_{\rm m}`$ with $`c`$ the number of floating operations along a dependence chain (**derived**: linear accumulation of independent round-off). **Do not assert bitwise equality between whole-array and `do concurrent` variants**: the standard does not fix evaluation order or contraction.
- **Class T for devices**: a GPU row passes if its drift after the short horizon is at most $`10\times`$ the CPU-versus-CPU drift measured between the explicit-loop and `do concurrent` variants on the same machine (a baseline of what legitimate reordering produces).
- **Horizons.** The clamp in MacCormack and the maximum principle are discontinuous operations, and chaotic flows (convection at high $`\mathrm{Ra}`$) amplify any difference exponentially, so long-horizon drift is not comparable between devices. Gate on a short horizon (about $`10`$ steps) and report a long one for information only.

**Reductions.** `sum` and `maxval` have unspecified evaluation order, and device reductions differ. A sequential sum of $`n`$ terms has a worst-case relative error bound growing as $`n\epsilon_{\rm m}`$ and a pairwise (tree) sum as $`\epsilon_{\rm m}\log_2n`$ (Higham, "The accuracy of floating-point summation", SIAM J. Sci. Comput., 1993; **source**: standard result, not re-read). Diagnostics that enter checksums or acceptance gates use an own fixed-tree pairwise sum in `real64`; `maxval` is order independent and exact.

## 4. Coarray scaling and the time split

For $`p`$ images, report $`T_1/T_p`$ and efficiency $`T_1/(pT_p)`$ in absolute time against the single-image `do concurrent` baseline ([ROADMAP](../../ROADMAP.md), wave 7, and the heritage note), both fixed-size (strong) and growing-size (weak) series, with spread. Split each step's time into three buckets: *local* (stencil and point kernels), *halo* (nearest-neighbour exchange), *global* (pressure solve and reductions). For a one-dimensional decomposition of $`n_y`$ rows over $`p`$ images, the computation per image scales as $`n_xn_y/p`$ and the halo as $`n_x`$ values per side, so the halo-to-compute ratio is proportional to $`p/n_y`$ (**derived**): strong scaling ends once the strip is a few rows deep. The pressure solve changes the picture: red-black SOR and multigrid exchange a halo every sweep (latency-bound at small strips), while the exact transform needs a global transpose (communication of the whole array, proportional to $`n_xn_y`$ per step); which is better depends on measured latency and bandwidth, so the bucket totals, not the algorithm's flop count, decide.

## 5. GPU suitability summary (compile-only plan, [#14](https://github.com/pueo-labs/swirltran/issues/14))

| Kernel | Pattern | Fit | Main risk |
|---|---|---|---|
| $`D`$, $`G`$, $`L`$, diffusion, buoyancy, confinement | unit-stride stencil, one output | excellent | none; memory-bound |
| semi-Lagrangian advection | data-dependent gather | good | irregular reads; FMA contraction differs, so drift |
| MacCormack + clamp | three gathers, min/max | good | clamp is discontinuous, so drift near extrema |
| red-black SOR, Jacobi | stencil, two colour passes | good, but needs many sweeps | iteration counts of $`10^2`$ to $`10^4`$ |
| multigrid | stencil on shrinking grids | fair | coarse levels cannot fill a device; masked levels |
| matmul-DCT | dense, regular | depends on compiler `matmul` codegen without library substitution | **to verify** per compiler; explicit loop nest as fallback |
| FFT-DCT | strided butterflies, transposes | fair | communication-heavy at small sizes |
| saturation adjustment | pointwise transcendental | excellent | `exp` last-bit differences across compilers |
| LBM 2D/3D AA-LBM (`lbm`, `3d`) | 1-array fused gather/scatter | excellent | memory-bound (`1.34-1.38 FLOP/B`); odd-128B padding avoids bank conflicts |
| 2D & 3D Compressible Euler (`euler`, `euler3d`) | flat-array MUSCL-HLLC SSP-RK2 | excellent | high AI (`1.85-2.56 FLOP/B`); measured `70.9%` Triad BW on AMD `gfx1151` |
| 2.5D Flux-CT MHD (`mhd`) | HLLE + edge-EMF CT update | excellent | `1.47 FLOP/B`; `div_h(B) ~ 1e-7` in `f32`, measured `81.8%` Triad BW on AMD `gfx1151` |
| 2D 5-Smooth FFT (`fft`) | batched Stockham stages + transpose | good | lowest AI (`0.28 FLOP/B`), memory-latency sensitive at small sizes |
| reductions (Nu, energy, budgets) | tree reduce | fair | order differs from CPU: T-class gate |
| renderer and keyboard | serial byte stream | not offloaded | output-bound |

See [docs/gpu-results.md](../gpu-results.md) for measured 7-archetype GPU and 16-core CPU numbers (`amdflang 24.0.0`, AMD Radeon 8065S `gfx1151`, `OMPX_EAGER_ZERO_COPY_MAPS=1`).

Unified-memory offload (`nvfortran -stdpar=gpu`, `amdflang -fdo-concurrent=device`) means host-device traffic is hidden in page migration unless data stays resident across steps; the harness keeps state resident on the device across timed repetitions and reports exact `dc_vs_loop` verification receipts.
