# The pressure Poisson solve

Notation: [math.md](../math.md#notation-defined-once). Operators, solvability, the projection theorem: [operators](operators.md). Every number tagged *checked* is from the programs in [checks](checks/README.md), `real64`, one random mean-free right-hand side per grid, relative residual $`\lVert d-Lp\rVert_2/\lVert d\rVert_2\le10^{-4}`$ unless stated. Counts vary by a few percent with the right-hand side.

## 1. The problem

```math
Lp=d,\qquad d=\frac{1}{\Delta t}Du^*,\qquad \sum d=0,
```

with $`L`$ the five-point Neumann operator of [operators §2](operators.md#2-the-operators-exactly), solved every step. It is the dominant cost of an incompressible step and the only global (non-local) operation.

## 2. Spectrum of $`L`$ on the full rectangle

**Neumann on all sides** (closed box). Let $`\theta=k\pi/n_x`$ and $`c_k(i)=\cos\big(\theta(i-\tfrac12)\big)`$, $`k=0,\dots,n_x-1`$. Then $`c_k(i+1)+c_k(i-1)=2\cos\theta\,c_k(i)`$ for interior $`i`$, and at $`i=1`$ the missing neighbour is replaced by nothing, which equals the mirror value $`c_k(0)=\cos(-\theta/2)=c_k(1)`$. So $`c_k`$ is an eigenvector of the one-dimensional operator with eigenvalue $`-\tfrac{2}{h^2}(1-\cos\theta)=-\tfrac{4}{h^2}\sin^2\tfrac{\theta}{2}`$. The two-dimensional eigenpairs are products:

```math
\lambda_{kl}=-\frac{4}{h^2}\Big(\sin^2\frac{k\pi}{2n_x}+\sin^2\frac{l\pi}{2n_y}\Big),\qquad \phi_{kl}(i,j)=\cos\frac{k\pi(i-\frac12)}{n_x}\cos\frac{l\pi(j-\frac12)}{n_y}.
```

*Checked*: $`L\phi_{3,2}=\lambda_{3,2}\phi_{3,2}`$ to $`3\times10^{-14}`$ relative on a $`48\times32`$ grid.

**Periodic**: eigenvectors $`e^{2\pi{\rm i}kj/n}`$, $`\lambda=-\tfrac4{h^2}\sin^2\tfrac{\pi k}{n}`$. **Dirichlet at the faces** (ghost $`=-p`$): $`\sin\frac{k\pi(i-\frac12)}{n}`$, $`k=1,\dots,n`$, $`\lambda=-\tfrac4{h^2}\sin^2\tfrac{k\pi}{2n}`$ (the same algebra: the ghost value $`\sin(-\theta/2)=-\sin(\theta/2)`$). A mix (periodic in $`x`$, walls in $`y`$) uses the matching transform in each direction.

**Condition number** of $`L`$ on $`\mathbf1^\perp`$, with $`n_x\ge n_y`$:

```math
\kappa=\frac{\lambda_{\max}}{\lambda_{\min}}=\frac{\sin^2\frac{(n_x-1)\pi}{2n_x}+\sin^2\frac{(n_y-1)\pi}{2n_y}}{\sin^2\frac{\pi}{2n_x}}\approx\frac{8n_x^2}{\pi^2}\ \ (\text{about }2.1\times10^4\text{ at }160\times96,\ 1.3\times10^4\text{ at }128^2).
```

## 3. Exact solve by fast diagonalization (reference)

With the orthonormal DCT-II matrices $`C_x,C_y`$ ($`C_x(k,i)=a_k\cos\frac{k\pi(i-1/2)}{n_x}`$, $`a_0=\sqrt{1/n_x}`$, $`a_k=\sqrt{2/n_x}`$), the solution is

```math
\hat d=C_x\,d\,C_y^{\!\top},\qquad \hat p_{kl}=\frac{\hat d_{kl}}{\lambda_{kl}}\ (\hat p_{00}=0),\qquad p=C_x^{\!\top}\,\hat p\,C_y.
```

This is the fast-diagonalization method (Lynch, Rice and Thomas, 1964; Hockney, 1965; **source**: both are standard citations in the fast Poisson solver literature, titles not re-read). It is a direct solve, exact to round-off, with no iteration and no tuning.

**Cost, as `matmul`.** Four matrix products, $`2(n_yn_x^2+n_xn_y^2)`$ multiply-adds: $`7.9\times10^6`$ at $`160\times96`$, $`6.7\times10^7`$ at $`256^2`$ (**derived**). The matrices are built once. The mean removal and the $`\hat p_{00}=0`$ gauge implement [Lemma 2](operators.md#3-adjointness-solvability-and-the-projection-theorem).

**Cost, as an own FFT.** A DCT-II of length $`N`$ can be computed with one complex FFT of length $`N`$ (Makhoul, 1980; **source**: the reordering is standard; verified here by the residual below): reorder $`v_m=x_{2m}`$, $`v_{N-1-m}=x_{2m+1}`$ for $`m\lt N/2`$, take $`V=\mathrm{FFT}(v)`$ and set $`X_k=\operatorname{Re}\big(e^{-{\rm i}\pi k/2N}V_k\big)`$. The inverse applies the mirrored steps. A radix-2 Cooley-Tukey FFT with bit reversal needs $`N`$ a power of two. **The default grid $`160\times96`$ is not**: $`160=2^5\cdot5`$, $`96=2^5\cdot3`$. Options: mixed radix 2-3-5 (more code), or the FFT variant is benchmarked at power-of-two sizes only (the benchmark sweep already uses $`2^k`$), and the matmul form serves the non-power-of-two display grid. Twiddle factors must be computed directly with `cos` and `sin` (a table), not by repeated complex multiplication, whose error grows with the length in `real32`.

*Checked*, `real64`, $`\lVert d-Lp\rVert/\lVert d\rVert`$: own FFT-DCT $`4.7\times10^{-14}`$, matmul-DCT $`2.9\times10^{-14}`$; the two solutions agree to $`4.1\times10^{-14}`$. Timing, unoptimized, one run (the matmul time includes building the matrices):

| grid | own FFT-DCT | matmul-DCT |
|---|---|---|
| $`64^2`$ | 0.43 ms | 0.28 ms |
| $`128^2`$ | 1.74 ms | 1.65 ms |
| $`256^2`$ | 7.6 ms | 12.3 ms |

The crossover lies between $`128^2`$ and $`256^2`$; asymptotically FFT is $`O(n^2\log n)`$ against $`O(n^3)`$. A timing like this is a starting point for the wave 3 benchmark, not a result.

**Precision in `real32`** (*checked*, $`160\times96`$, random velocity, divergence reported as $`h\max\lvert Du\rvert/\max\lvert u\rvert`$):

| variant | after projection |
|---|---|
| `real32` throughout, cosines and eigenvalues built in `real32` | $`7.1\times10^{-5}`$ ($`600\,\epsilon_{\rm m}`$) |
| matrices and eigenvalues built in `real64`, rounded to `real32` | $`1.5\times10^{-6}`$ ($`13\,\epsilon_{\rm m}`$) |
| either `real32` variant, two projection passes | $`2.4\times10^{-7}`$ ($`2\,\epsilon_{\rm m}`$) |
| `real64` | $`1.5\times10^{-13}`$; two passes $`4\times10^{-16}`$ |

The orthogonality error of a `real32`-built basis is what limits the first row, so build in double. The wave 2 target "$`10^{-5}`$ in single precision" is met by the second row, and only if stated in the scale-free form of [operators §3](operators.md#3-adjointness-solvability-and-the-projection-theorem).

## 4. Iterative solvers, analysed

Write $`L=-\tfrac1{h^2}(\mathcal D-\mathcal N)`$ with $`\mathcal D`$ the diagonal of neighbour counts and $`\mathcal N`$ the neighbour adjacency.

**Jacobi.** $`p^{m+1}=(1-\omega)\,p^m+\omega\,\mathcal D^{-1}(\mathcal Np^m-h^2d)`$; the error iteration matrix is $`B_\omega=(1-\omega)I+\omega\mathcal D^{-1}\mathcal N`$. On the interior (constant diagonal $`4`$) its eigenvalues on $`\phi_{kl}`$ are $`\mu_{kl}=1-\sin^2\frac{k\pi}{2n_x}-\sin^2\frac{l\pi}{2n_y}`$ for $`\omega=1`$. The slowest decaying nonconstant mode is $`(k,l)=(1,0)`$ along the longer side:

```math
\rho_J=\tfrac12\Big(1+\cos\frac{\pi}{n_{\max}}\Big)=1-\sin^2\frac{\pi}{2n_{\max}}\approx1-\frac{\pi^2}{4n_{\max}^2}.
```

**Plain Jacobi does not converge on the closed box.** For the Neumann operator with $`\mathcal D_{ii}=`$ the number of fluid neighbours, the checkerboard vector $`s_{i,j}=(-1)^{i+j}`$ satisfies $`\mathcal N s=-\mathcal D s`$ exactly, so $`\mathcal D^{-1}\mathcal N`$ has the eigenvalue $`-1`$ and that component of the error never decays (the bipartite structure also gives $`+1`$ for the constants). Any $`\omega\lt 1`$ moves it to $`1-2\omega`$, inside the unit circle. *Checked*: plain Jacobi did not reach $`10^{-4}`$ in $`2\times10^5`$ iterations on either grid below.

**Gauss-Seidel, SOR, and red-black ordering.** The five-point matrix is consistently ordered, and red-black is a consistent ordering, so Young's theory applies (**source**: Young, 1950/1971; Varga, *Matrix Iterative Analysis*, standard result, not re-read here): $`\rho_{GS}=\rho_J^2`$ and

```math
\omega_{\rm opt}=\frac{2}{1+\sqrt{1-\rho_J^2}},\qquad \rho_{SOR}=\omega_{\rm opt}-1.
```

Each colour update reads only the other colour, so a colour sweep is a race-free `do concurrent`. Red-black Gauss-Seidel is also the smoother of choice for multigrid (it damps the high-frequency half of the spectrum by a factor about $`\tfrac14`$ per sweep in local Fourier analysis; **source**: Brandt 1977 / Briggs, Henson, McCormick, *A Multigrid Tutorial*, standard result, not re-read; the measured cycle factors below are the real evidence).

**Measured** ($`10^{-4}`$ residual reduction; $`\rho_J`$ from the formula above):

| | $`128\times128`$ | $`160\times96`$ |
|---|---|---|
| $`\rho_J`$ | $`0.999849`$ | $`0.999904`$ |
| $`\omega_{\rm opt}`$ (formula) | $`1.9658`$ | $`1.9726`$ |
| best SOR $`\omega`$ scanned | $`1.970`$ | $`1.975`$ |
| Jacobi, $`\omega=1`$ | no convergence in $`2\times10^5`$ | no convergence in $`2\times10^5`$ |
| weighted Jacobi $`\omega=0.95`$ (iterations) | 31,400 | 40,700 |
| weighted Jacobi $`\omega=0.8`$ | 37,300 | 48,300 |
| red-black Gauss-Seidel (sweeps) | 16,760 | 26,440 |
| red-black SOR at the formula $`\omega`$ (sweeps) | 350 | 405 |
| red-black SOR, best $`\omega`$ scanned (sweeps) | 335 | 400 |
| multigrid V(2,2), cycles | 3 | 3 |

The scanned optimum sits within $`0.005`$ of the formula and costs within $`5`$ percent of it, and the sweeps rise sharply on the high side of the optimum ($`\omega=1.995`$: about $`2000`$), so use the formula as the starting point. The measured counts are about 40 to 55 percent of the asymptotic estimate $`\ln(10^4)/(1-\rho)`$ for Jacobi and Gauss-Seidel because the criterion is the residual of a random right-hand side, whose initial norm is dominated by fast modes; SOR is 20 to 25 percent *above* its asymptotic estimate $`\ln(10^4)/(1-\rho_{SOR})\approx270,\,336`$ because of the transient at the optimum (a defective eigenvalue). Scaling: iterations grow as $`n^2`$ (Jacobi, Gauss-Seidel), $`n`$ (SOR), constant (multigrid); work per sweep grows as $`n^2`$.

**Multigrid.** Cell-centred geometric multigrid for the Neumann problem: restriction by averaging the four children, prolongation by bilinear interpolation with weights $`\tfrac9{16},\tfrac3{16},\tfrac3{16},\tfrac1{16}`$ (edge cells replicate the nearest coarse value, which is the Neumann reflection), coarse operator by rediscretization with $`2h`$, V(2,2) cycle with red-black Gauss-Seidel, recursion down to a grid with an odd side or a side of 4 or less, where the prototype relaxes 60 sweeps. *Checked*: residual reduction per cycle $`0.017`$ (first), then $`0.052,\,0.065,\,0.071,\,0.075,\,0.078,\,0.080,\,0.081`$ at $`128\times128`$, tending to about $`0.08`$ to $`0.09`$; the same at $`160\times96`$. V(1,1): $`0.107`$ and $`0.105`$ per cycle on average over six cycles. No textbook factor is quoted here: the measurements are the claim. Plan for the shipped version: solve the coarsest grid exactly with the dense DCT of §3 (a few hundred multiply-adds) instead of relaxing, and make the number of levels depend on the size's factors of two ($`160\times96`$ gives six grids, down to $`5\times3`$).

A V(2,2) cycle costs about 7 fine-grid sweeps (*derived*: four smoothing sweeps, one residual, transfers, times $`\tfrac43`$ for the coarse levels), so three cycles are about 21 sweep-equivalents against 335 to 400 for tuned SOR: a factor of 16 to 19.

## 5. Stopping rule and tolerance

By [operators §3](operators.md#3-adjointness-solvability-and-the-projection-theorem) the divergence left after an iterative projection is $`\Delta t\,\lVert r\rVert_\infty`$ exactly. Stop when

```math
\Delta t\,\lVert d-Lp\rVert_\infty\le\tau_{\rm div}\,\frac{\max(\lvert u\rvert,\lvert v\rvert)}{h}\quad(\tau_{\rm div}=10^{-5}\ \text{in }\texttt{real32},\ 10^{-9}\ \text{in }\texttt{real64}),
```

with a maximum iteration count that the run summary reports when reached. The residual is evaluated in `real64` accumulation. Warm-starting $`p`$ from the previous step cuts the iteration count (the pressure changes slowly) and costs nothing; the exact solve is unaffected.

## 6. Recommendation

| Role | Solver | Why |
|---|---|---|
| reference and display default, rectangle | exact DCT solve, matmul form, explicit loops for the oracle path | direct, exact to round-off, $`7.9\times10^6`$ multiply-adds at $`160\times96`$, no parameters; cannot represent obstacles |
| oracle for everything else | the same, `real64` | $`\sim10^{-14}`$ |
| wave 2 iterative baseline | red-black SOR, $`\omega`$ from the formula then tuned | roadmap's named solver; 335 to 405 sweeps |
| benchmark variant, power-of-two grids | own FFT-DCT | $`O(n^2\log n)`$, wins from about $`256^2`$ in the unoptimized check |
| large grids and obstacles (wave 7, `karman`) | multigrid V(2,2), red-black GS, exact coarsest solve; masked $`L`$ | grid-independent: about 21 sweep-equivalents for $`10^{-4}`$ |
| baseline for the parallelism comparison only | weighted Jacobi, $`\omega\le0.95`$ | trivially parallel, hopeless scaling ($`n^4`$ total work) |

## 7. GPU suitability (compile-only plan, [#14](https://github.com/pueo-labs/swirltran/issues/14))

| Solver | Parallelism | Concern |
|---|---|---|
| Jacobi | fully parallel, one output per cell | memory-bound, but needs tens of thousands of sweeps |
| red-black GS/SOR | parallel within a colour | write the colours as two loops with stride-2 inner index, not a `mod` test; two kernel launches per sweep |
| multigrid | parallel within a level | levels below about $`64^2`$ cannot fill a GPU and are latency-bound; the dense exact coarsest solve is tiny |
| matmul-DCT | dense, regular | relies on the compiler turning `matmul` into a good kernel without calling a library; use an explicit `do concurrent` loop nest if the intrinsic offloads poorly (**to verify**, per compiler) |
| FFT-DCT | butterflies with strided access plus transposes | communication-heavy at small sizes; needs a power-of-two grid |

## 8. Oracles and tolerances

| Test | Statement | Class, tolerance |
|---|---|---|
| manufactured | $`p^*=\cos\frac{2\pi x}{L_x}\cos\frac{\pi y}{L_y}`$ (satisfies the Neumann condition, zero mean), $`d=\nabla^2p^*`$ sampled at cell centres; solve exactly; error after mean removal $`=O(h^2)`$ | **D**: order $`2\pm0.25`$ between two refinements |
| cross-solver | every solver's $`p`$ (after mean removal) against the `real64` exact solve | exact variants **R** $`\le10^{-10}`$; iterative at its stopping rule: $`\lVert p-p_{\rm exact}\rVert_2/\lVert p_{\rm exact}\rVert_2\le\kappa\,\mathrm{tol}`$ with $`\kappa`$ from §2 as the bound |
| projection | [operators §7](operators.md#7-oracles-and-tolerances) projector checks on the shipped solver | as there; `real32` $`\le20\,\epsilon_{\rm m}`$ with the double-built basis and one pass |
| iteration counts | SOR at the formula $`\omega`$ reaches the stopping rule within 1.5 times the §4 count on the same grid; multigrid within 4 cycles | **T** |
| MG factor | measured asymptotic residual factor per V(2,2) cycle $`\le0.15`$ | **T**, from $`0.08`$ |
| gauge | $`\sum p=0`$ and $`\sum d=0`$ after removal, to $`10^{3}\epsilon_{\rm m}\cdot n\cdot\max\lvert d\rvert`$ | **R** |
