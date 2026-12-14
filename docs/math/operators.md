# Grid, discrete operators, boundary conditions, projection

Notation: [math.md](../math.md#notation-defined-once). Everything in this file is **derived** unless a number is tagged *checked*.

## 1. Grid and storage

A marker-and-cell (staggered) grid. Fortran is column-major, so the first index is contiguous and the $`x`$ direction is the inner loop.

```fortran
real(wp) :: p(1:nx, 1:ny)      ! cell centres: p, T, q, zeta
real(wp) :: u(0:nx, 1:ny)      ! u(i,j): x-velocity on the right face of cell (i,j); u(0,j) is the left wall
real(wp) :: v(1:nx, 0:ny)      ! v(i,j): y-velocity on the top face of cell (i,j);  v(i,0) is the bottom wall
```

Why staggered: with velocities on faces and pressure at centres, the pressure gradient across a face uses two *adjacent* cells, so the discrete operators are exact adjoints (§3) and the checkerboard pressure mode that a collocated grid cannot see does not exist. **Source**: Harlow and Welch, 1965 (cited from memory, **to verify**); the staggered grid and its projection are described in Bridson and Müller-Fischer, SIGGRAPH 2007 course notes, ch. 2 and 4 (read).

An optional solid mask $`m_{i,j}\in\{0,1\}`$ (1 = fluid) defines a face weight

```math
\mu^x_{i,j}=m_{i,j}\,m_{i+1,j},\qquad \mu^y_{i,j}=m_{i,j}\,m_{i,j+1},
```

with $`\mu=0`$ on the domain boundary unless that boundary is an inflow or outflow. A face with $`\mu=0`$ carries the prescribed wall velocity (normally $`0`$ in the normal direction).

## 2. The operators, exactly

```math
(Du)_{i,j}=\frac{u_{i,j}-u_{i-1,j}}{h}+\frac{v_{i,j}-v_{i,j-1}}{h}
```

```math
(Gp)^x_{i,j}=\mu^x_{i,j}\,\frac{p_{i+1,j}-p_{i,j}}{h},\qquad (Gp)^y_{i,j}=\mu^y_{i,j}\,\frac{p_{i,j+1}-p_{i,j}}{h}
```

```math
(Lp)_{i,j}=(DGp)_{i,j}=\frac1{h^2}\Big[\mu^x_{i,j}(p_{i+1,j}-p_{i,j})-\mu^x_{i-1,j}(p_{i,j}-p_{i-1,j})+\mu^y_{i,j}(p_{i,j+1}-p_{i,j})-\mu^y_{i,j-1}(p_{i,j}-p_{i,j-1})\Big]
```

This is the five-point Laplacian with a Neumann condition built in: a missing neighbour (wall or solid) simply drops out of the sum, so the diagonal entry is $`-n_{i,j}/h^2`$ with $`n_{i,j}`$ the number of fluid neighbours. No ghost cell is needed for the pressure.

Consistency: $`D`$ and $`G`$ are second-order accurate at the cell and face centres (central differences over one cell), and in the interior $`(Lp)_{i,j}=\nabla^2p+\tfrac{h^2}{12}(p_{xxxx}+p_{yyyy})+\dots`$ (Taylor). A wall that coincides with a cell edge is the standard second-order cell-centred Neumann treatment: the reflection about the edge is exact. For a staircase cylinder the boundary is not aligned with the true body and first-order behaviour near it is expected (**to verify** in wave 7, see [obstacles](obstacles-and-vorticity.md)).

## 3. Adjointness, solvability and the projection theorem

Let $`\langle\cdot,\cdot\rangle_c=h^2\sum_{\rm cells}`$ and $`\langle\cdot,\cdot\rangle_f=h^2\sum_{\rm fluid\ faces}`$, and let $`w`$ be any face field that vanishes on faces with $`\mu=0`$.

**Lemma 1 (summation by parts).** $`\langle Gp,w\rangle_f=-\langle p,Dw\rangle_c`$.

*Proof.* In $`\sum_{i,j}(p_{i+1,j}-p_{i,j})\,w^x_{i,j}`$ shift the index of the first term: the sum equals $`-\sum_{i,j}p_{i,j}(w^x_{i,j}-w^x_{i-1,j})`$ plus boundary terms $`p\,w^x`$ at $`i=0`$ and $`i=n_x`$, which vanish because $`w^x_{0,j}=w^x_{n_x,j}=0`$. The $`y`$ sum is identical. Both $`G`$ and $`D`$ carry a factor $`1/h`$, matching the $`h^2`$ weights. $`\square`$

Hence $`G=-D^{*}`$ and $`L=DG=-D D^{*}`$ is symmetric and negative semidefinite: $`\langle p,Lp\rangle_c=-\lVert Gp\rVert_f^2\le0`$. Its null space is the set of fields constant on each connected piece of fluid.

**Lemma 2 (solvability).** $`\mathbf 1\perp\operatorname{range}(D)`$ for a closed domain. *Proof*: $`\langle\mathbf 1,Dw\rangle=-\langle G\mathbf 1,w\rangle=0`$. Therefore $`Lp=d`$ is solvable iff $`\sum d=0`$. In code: subtract the mean of the right-hand side before solving, and subtract the mean of $`p`$ afterwards (the gauge). Both are no-ops in exact arithmetic and necessary in floating point.

**Theorem (projection).** Let $`P=I-G\,L^{+}D`$ ($`L^+`$ the pseudo-inverse). Then (a) $`DPw=0`$; (b) $`P^2=P`$; (c) $`P^{*}=P`$; (d) $`\lVert Pw\rVert_f\le\lVert w\rVert_f`$; (e) $`\langle Pw,Gq\rangle_f=0`$ for every $`q`$.

*Proof.* (a) $`DPw=Dw-DGL^+Dw=Dw-LL^+Dw=0`$, because $`LL^+`$ is the orthogonal projector onto $`\operatorname{range}(L)=\mathbf 1^{\perp}`$ and $`Dw\in\mathbf 1^\perp`$ by Lemma 2. (b) $`P^2w=Pw-GL^+DPw=Pw`$ by (a). (c) $`(GL^+D)^*=D^*(L^+)^*G^*=(-G)L^+(-D)=GL^+D`$. (b) and (c) make $`P`$ an orthogonal projector, which gives (d). (e) $`\langle Pw,Gq\rangle=-\langle DPw,q\rangle=0`$ by (a). $`\square`$

So the projection removes exactly the component of the velocity that is a discrete gradient (a discrete Helmholtz-Hodge decomposition), cannot add energy, and is idempotent. With a mask, the same proof holds with $`\mu`$ inside $`G`$.

**Inflow and outflow.** If part of the boundary prescribes the normal velocity (inflow) and the rest has $`p=0`$ (outflow), $`L`$ is the Neumann operator with a Dirichlet row on the outflow side: take the ghost value $`p_{n_x+1,j}=-p_{n_x,j}`$, which places $`p=0`$ at the face, and the diagonal entry of the last column gains $`-2/h^2`$ in place of the missing neighbour. $`L`$ is then negative definite, there is no solvability condition and no gauge, and the net inflow is balanced by the outflow face velocity the solve produces. If all boundaries have prescribed normal velocity the net flux must be zero, since $`\sum_{\rm cells}Du\,h^2=\text{(net flux)}`$ by telescoping.

**Divergence after an iterative solve is the residual.** With $`r=d-Lp`$ and $`d=Du^*/\Delta t`$,

```math
D u^{n+1}=Du^*-\Delta t\,Lp=\Delta t\,r\quad\text{exactly.}
```

So $`\max|Du^{n+1}|=\Delta t\,\lVert r\rVert_\infty`$. A stopping rule on $`\Delta t\lVert r\rVert_\infty`$ *is* a divergence tolerance, and the "divergence below $`10^{-5}`$ in single precision" target of wave 2 is scale-free only if stated as

```math
\frac{h\,\max|Du^{n+1}|}{\max(\lvert u\rvert,\lvert v\rvert)}\le\tau_{\rm div},
```

the divergence relative to the velocity jump across one cell.

## 4. Boundary conditions as equations

Velocities live on faces, so a wall sits *on* a face: the normal component is a face value and the tangential component needs a ghost value half a cell outside the wall. Bottom wall at $`y=0`$ ($`j=0`$ ghost row, wall midway between the ghost row and row 1), wall speed $`U_w`$:

| Condition | Face or ghost equation |
|---|---|
| impermeable | $`v_{i,0}=0`$, $`v_{i,n_y}=0`$, $`u_{0,j}=u_{n_x,j}=0`$ |
| no-slip | $`\tfrac12(u_{i,0}+u_{i,1})=U_w\;\Rightarrow\;u_{i,0}=2U_w-u_{i,1}`$ |
| free-slip | $`\partial_yu=0\;\Rightarrow\;u_{i,0}=u_{i,1}`$ |
| scalar, fixed value $`T_w`$ | $`\tfrac12(T_{i,0}+T_{i,1})=T_w\;\Rightarrow\;T_{i,0}=2T_w-T_{i,1}`$ |
| scalar, insulating | $`\partial_yT=0\;\Rightarrow\;T_{i,0}=T_{i,1}`$ |
| periodic in $`x`$ | indices modulo $`n_x`$: $`u_{0,j}\equiv u_{n_x,j}`$, $`T_{0,j}\equiv T_{n_x,j}`$, $`T_{n_x+1,j}\equiv T_{1,j}`$ |
| pressure at a wall | no equation: the neighbour term is absent from $`L`$ (§2) |
| pressure at an outflow | $`p_{n_x+1,j}=-p_{n_x,j}`$ |
| solid body, no-slip | face velocity $`0`$ on every face with $`\mu=0`$; tangential ghost by the same $`2U_w-u`$ rule across the solid cell |
| semi-Lagrangian foot outside | the foot is clamped into $`[x_{\min},x_{\max}]\times[y_{\min},y_{\max}]`$ before interpolation (a continuous map, so no spurious source) |

The second-order accuracy of the ghost rules is the standard statement that $`\tfrac12(a+b)`$ is the midpoint value to $`O(h^2)`$.

## 5. Time stepping: the splitting and its order

One step is the composition (Stam, 1999, "Stable Fluids"; the same sequence in Bridson and Müller-Fischer 2007, §3 and the algorithm summary)

```math
\mathbf u^{n+1}=P\,\mathcal S_{\rm diff}\,\mathcal S_{\rm adv}\,\mathcal S_{\rm force}\,\mathbf u^n.
```

Each factor is individually consistent, but the factors do not commute, so this is a Lie (Lie-Trotter) splitting with local error $`\tfrac12\Delta t^2[\mathcal A,\mathcal B]`$ and **global order one in $`\Delta t`$** (**derived**; standard). The semi-Lagrangian step with a midpoint foot adds first-order error for unsteady flow, because $`\mathbf u^n`$ is held fixed over the step. Consequences for the oracles:

- Kernel tests (advection of a prescribed rotation, diffusion of a mode, one projection) can observe order 2 in $`h`$.
- Full-step tests (Taylor-Green with all factors on) must expect order **1** in $`\Delta t`$ when $`\Delta t\propto h`$. Do not freeze a tolerance that assumes 2.

Time step selection: the semi-Lagrangian step is unconditionally stable (Stam 1999, **source**: "unconditionally stable"; proof by the maximum principle in [advection](advection.md)), but accuracy degrades once the foot travels many cells. The rule of thumb in the SIGGRAPH 2007 course notes is $`\Delta t\le 5h/u_{\max}`$ (**source**, read: eq. 3.10, attributed there to Foster and Fedkiw 2001), applied as $`\Delta t=\min(\Delta t_{\rm user},\,C\,h/\max(u_{\max},\epsilon_{\rm m}))`$ with $`C\in[1,5]`$ chosen per preset. Explicit diffusion and buoyancy add their own limits ([diffusion and forcing](diffusion-and-forcing.md)).

## 6. Fortran form

- $`D`$, $`G`$, $`L`$ as `do concurrent (j=1:ny, i=1:nx)` kernels, each writing one output array. Inner index $`i`$ contiguous. Whole-array form (`u(1:nx,:) - u(0:nx-1,:)`) is the variant to benchmark against; both are written once and must agree to round-off (**R**).
- The face weights $`\mu`$ are precomputed `real(wp)` arrays (0 or 1), so the masked and unmasked paths are the same code. Multiplying by $`\mu`$ costs one multiply per face and removes a branch.
- Halo for coarrays: one cell for $`D`$, $`G`$, $`L`$; the advection halo depends on the maximum foot distance and is discussed in [advection](advection.md).
- GPU suitability: all three are streaming stencils with no data dependence and no reductions: ideal `do concurrent` kernels (arithmetic intensity about $`0.5`$ flop per byte, so they sit at the memory roofline; see [benchmark](benchmark.md)).

## 7. Oracles and tolerances

| Test | Statement | Class and tolerance | Measured |
|---|---|---|---|
| adjointness | $`\lvert\langle Gp,w\rangle+\langle p,Dw\rangle\rvert/\lvert\langle Gp,w\rangle\rvert`$ for random $`p,w`$ with $`w=0`$ on wall faces | **R**: $`\le10^{-13}`$ in `real64` | $`2\times10^{-15}`$ to $`2\times10^{-14}`$ over repeated runs (48x32), *checked* |
| spectrum | $`L`$ applied to $`\cos\frac{k\pi(i-1/2)}{n_x}\cos\frac{l\pi(j-1/2)}{n_y}`$ returns $`\lambda_{kl}`$ times it, $`\lambda_{kl}=-\frac4{h^2}\big(\sin^2\frac{k\pi}{2n_x}+\sin^2\frac{l\pi}{2n_y}\big)`$ | **R**: $`\le10^{-12}`$ relative | $`3.4\times10^{-14}`$, *checked* |
| projection | $`h\max\lvert DPw\rvert/\max\lvert w\rvert`$ | **R**: $`\le10^{-12}`$ (`real64`, exact solve) | $`3.0\times10^{-14}`$ to $`3.2\times10^{-14}`$, *checked* |
| idempotence | $`\max\lvert P(Pw)-Pw\rvert`$ | **R**: $`\le10^{-12}`$ | $`5.3\times10^{-15}`$, *checked* |
| symmetry | $`\lvert\langle Pw,z\rangle-\langle w,Pz\rangle\rvert/\lvert\langle Pw,z\rangle\rvert`$ | **R**: $`\le10^{-12}`$ | $`6.5\times10^{-16}`$ to $`9.4\times10^{-16}`$, *checked* |
| no energy gain | $`\tfrac12\lVert Pw\rVert^2\le\tfrac12\lVert w\rVert^2`$ | exact inequality plus $`10^{-12}`$ slack | kinetic energy of random noise roughly halves ($`126\to61.5`$ in one run), *checked* |
| gradient removal | $`w=Gq`$ for random $`q`$: $`Pw\approx0`$ | **R**: $`\le10^{-12}\lVert w\rVert`$ | $`1.0\times10^{-14}`$ to $`1.2\times10^{-14}`$, *checked* |
| solenoidal invariance | $`w=`$ the discrete curl of a corner streamfunction $`\psi`$ ($`\psi=0`$ on the boundary): $`w^x_{i,j}=(\psi_{i,j}-\psi_{i,j-1})/h`$, $`w^y_{i,j}=-(\psi_{i,j}-\psi_{i-1,j})/h`$ with $`\psi`$ at cell corners, is divergence free to round-off, so $`Pw=w`$ | **R**: $`\le10^{-12}\lVert w\rVert`$ | divergence $`0`$ exactly and $`Pw=w`$ exactly (random $`\psi`$, $`48\times32`$), *checked* |
| Taylor-Green | $`u=\sin x\cos y\,e^{-2\nu t}`$, $`v=-\cos x\sin y\,e^{-2\nu t}`$, $`p=\tfrac14(\cos2x+\cos2y)e^{-4\nu t}`$ on $`[0,2\pi]^2`$ periodic is an exact Navier-Stokes solution; kinetic energy per area $`=\tfrac14e^{-4\nu t}`$ | **D**: full step order 1 ([§5](#5-time-stepping-the-splitting-and-its-order)); measured $`\nu_{\rm eff}`$ of each advection scheme is the published output | wave 2 |
| lid-driven cavity | Unit square with unit lid speed. [check_ghia](../../test/check_ghia.f90) compares 17 centreline samples in each direction with Ghia, Ghia and Shin (1982) at $`48^2`$ | **T**. At $`\mathrm{Re}=100`$ both profile L2 errors must be at most 0.025 and both maximum errors at most 0.05. At $`\mathrm{Re}=400`$ both L2 errors must be at most 0.045. Both tests require `div_sf <= 1e-5`. | waves 14 and 16 |

The solenoidal construction needs the corner streamfunction because a periodic Taylor-Green initial state sampled on the staggered grid is divergence free only to $`O(h^2)`$, not exactly.
