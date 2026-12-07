# Diffusion, vorticity confinement, buoyancy

Notation: [math.md](../math.md#notation-defined-once). Operators and boundary conditions: [operators](operators.md).

## 1. Diffusion

```math
\partial_tq=D_c\nabla^2q,
```

with $`D_c=\nu`$ for a velocity component or $`\kappa`$ for a scalar. Let $`\delta_x^2q_{i,j}=q_{i+1,j}-2q_{i,j}+q_{i-1,j}`$ (ghost values from [operators §4](operators.md#4-boundary-conditions-as-equations)) and $`d=D_c\Delta t/h^2`$.

**Explicit (FTCS).** $`q^{n+1}=q^n+d\,(\delta_x^2+\delta_y^2)q^n`$. Mode $`e^{{\rm i}(\xi_xi+\xi_yj)}`$ is multiplied by

```math
g=1-4d\Big(\sin^2\frac{\xi_x}{2}+\sin^2\frac{\xi_y}{2}\Big)\in[1-8d,\,1],
```

so $`\lvert g\rvert\le1`$ for all modes iff $`\boxed{d\le\tfrac14}`$, the worst mode being the checkerboard $`\xi_x=\xi_y=\pi`$ with $`g=1-8d`$. *Checked*: measured checkerboard growth per step $`0.920`$ at $`d=0.24`$ and $`1.080`$ at $`d=0.26`$, equal to $`\lvert1-8d\rvert`$. In one dimension the bound is $`d\le\tfrac12`$. The scheme is second-order accurate in space and first-order in time; $`g`$ matches the exact factor $`e^{-D_c\Delta t\,(\xi_x^2+\xi_y^2)/h^2}`$ up to terms of order $`\xi^4`$.

**Implicit (backward Euler).** $`(I-D_c\Delta t\,L_c)q^{n+1}=q^n`$, with $`L_c`$ the five-point Laplacian including its boundary rule. Amplification $`g=1/\big(1+4d(\sin^2\tfrac{\xi_x}{2}+\sin^2\tfrac{\xi_y}{2})\big)\in(0,1]`$ for every $`d`$: unconditionally stable and monotone (no oscillation). Crank-Nicolson, $`g=(1-2ds)/(1+2ds)`$ with $`s=\sin^2\frac{\xi_x}2+\sin^2\frac{\xi_y}2`$, tends to $`-1`$ for stiff modes, so it rings; it is not used. Solution methods:

- *Scalars with Neumann or periodic sides:* the same transforms as the pressure solve diagonalize $`L_c`$, so $`\hat q_{kl}=\hat r_{kl}/(1-D_c\Delta t\,\lambda_{kl})`$ ([pressure §2](pressure.md#2-spectrum-of-l-on-the-full-rectangle)). No tolerance, exact to round-off.
- *Velocity with no-slip walls* (or any mask): red-black Gauss-Seidel. The matrix $`I-D_c\Delta tL_c`$ is strictly diagonally dominant (diagonal $`1+4d`$, off-diagonal sum $`4d`$), so Jacobi converges with rate at most $`4d/(1+4d)`$ (Gershgorin; **derived**), for example $`0.8`$ at $`d=1`$ and $`0.29`$ at $`d=0.1`$, independent of the grid: a handful of sweeps at $`d\le0.1`$ and a few tens at $`d=1`$ (Gauss-Seidel is faster than the Jacobi bound).

**Conservation.** With Neumann or periodic sides $`\sum q`$ is unchanged by both schemes (the stencil telescopes). With a Dirichlet scalar the heat flux through the wall is the diagnostic, used for the Nusselt number ([convection](convection.md)).

**Which limit binds.** Explicit diffusion at the thermal preset ($`96`$ cells in height, free-fall units, $`\Pr=0.7`$, $`\mathrm{Ra}=10^6`$): $`\kappa=(\mathrm{Ra}\Pr)^{-1/2}=1.195\times10^{-3}`$, so $`\Delta t\le\tfrac14h^2/\kappa=0.0227`$, while the advective step at one cell per step is $`h/u\approx0.0104/u`$ (velocity in free-fall units is $`O(1)`$). The diffusion limit never binds there, and the wave 4 scalar step stays explicit. It binds immediately for smoke with a visible viscosity; the implicit scalar form costs two matmul transforms and is available.

**Oracles.**

| Test | Statement | Class, tolerance |
|---|---|---|
| single-mode decay | one sine mode on a periodic grid: measured amplification per step equals $`g(\xi)`$ above | **R**: $`\le10^{3}\epsilon_{\rm m}`$ |
| stability threshold | checkerboard amplitude growth is $`\lvert1-8d\rvert`$ at $`d=0.24,0.26`$ | **R**; explicit step must be refused or sub-stepped above $`d=\tfrac14`$ |
| exact steady state | Couette: walls at $`y=0`$ ($`u=0`$) and $`y=H`$ ($`u=U_w`$), steady state $`u=U_wy/H`$; the linear profile is reproduced to round-off by the five-point scheme with the ghost rule of [operators §4](operators.md#4-boundary-conditions-as-equations) | **R** (a linear function has zero second difference) |
| transient | Stokes' first problem or the decay of $`\sin(\pi y/H)`$ between no-slip walls: amplitude $`e^{-\nu\pi^2t/H^2}`$ | **D**: order 2 in $`h`$ at fixed $`d`$; time order 1 explicit, 1 implicit |
| conservation | $`\sum q`$ constant, Neumann or periodic | **R**: $`10^{3}\epsilon_{\rm m}\cdot n\cdot\max\lvert q\rvert`$ |

## 2. Vorticity confinement

Purpose: restore small-scale rotation that numerical diffusion ([advection §3](advection.md#3-consistency-numerical-diffusion-and-von-neumann-analysis)) removes. It is a heuristic body force, **not** derived from the Navier-Stokes equations (Fedkiw, Stam and Jensen, 2001, as presented in Bridson and Müller-Fischer, SIGGRAPH 2007 course notes, §5.1, eqs. 5.3 to 5.5; **source**, read: $`\mathbf f_{\rm conf}=\epsilon\,\Delta x\,(\mathbf N\times\boldsymbol\omega)`$, with $`\Delta x`$ so that the fix vanishes as the grid is refined), and it adds energy. It is a switchable extra for smoke only.

**Equation (2D).** Scalar vorticity $`\omega=\partial_xv-\partial_yu`$; $`\boldsymbol\omega=\omega\hat z`$;

```math
\mathbf N=\frac{\nabla\lvert\omega\rvert}{\lVert\nabla\lvert\omega\rvert\rVert},\qquad \mathbf f=\epsilon\,h\,(\mathbf N\times\boldsymbol\omega)=\epsilon\,h\,\omega\,(N_y,\,-N_x).
```

**Why it spins vortices up.** For an axisymmetric vortex with $`\omega\gt 0`$ decaying outward, $`\lvert\omega\rvert`$ increases toward the centre, so $`\mathbf N=-\hat r`$ and $`\mathbf f=\epsilon h\omega\,(-\sin\varphi,\cos\varphi)=\epsilon h\omega\,\hat\varphi`$: tangential, in the sense of the rotation (**derived**; the same holds for $`\omega\lt 0`$).

**Discretization.** Vorticity at the cell corners (corner $`(i,j)`$ is the upper-right corner of cell $`(i,j)`$):

```math
\omega_{i,j}=\frac{v_{i+1,j}-v_{i,j}}{h}-\frac{u_{i,j+1}-u_{i,j}}{h},
```

second-order accurate at the corner. Cell-centred $`\lvert\omega\rvert_c`$ is the mean of the four absolute corner values (using $`\lvert\cdot\rvert`$ before averaging), $`\nabla\lvert\omega\rvert_c`$ by central differences, $`\mathbf N=\nabla\lvert\omega\rvert_c/\max(\lVert\nabla\lvert\omega\rvert_c\rVert,\,\epsilon_{\rm g})`$ with $`\epsilon_{\rm g}=10^{-20}`$ in `real64` and $`10^{-10}`$ in `real32` (so a flat region gives $`\mathbf N=0`$, not NaN), and $`\omega_c`$ the plain mean of the corners. The force is evaluated at cell centres and averaged to the faces. (The notes average the velocities to cell centres and use central differences for the vorticity; the corner form above is equivalent in order and avoids the averaging.) Wall corners use the boundary rule for $`u,v`$. Add $`\Delta t\,\mathbf f`$ to the face velocities before advection.

**Parameter and limits.** $`\epsilon`$ is dimensionless, a tuned starting value is a **T**-class choice (try $`0.1`$ to $`0.5`$). The force magnitude is bounded by $`\epsilon h\lvert\omega\rvert`$. No stability bound is claimed: the force injects energy, so the extra is validated by the kinetic-energy and enstrophy diagnostics of the run summary and is off by default for every preset except smoke.

**Oracles.**

| Test | Statement | Class, tolerance |
|---|---|---|
| zero force | uniform flow, solid-body rotation ($`\omega`$ constant, $`\nabla\lvert\omega\rvert=0`$), and a shear with constant $`\omega`$ give $`\mathbf f=0`$ | **R**: exactly $`0`$ |
| direction | discretized Gaussian vortex: $`\mathbf f\cdot\hat\varphi\gt 0`$ on every cell with $`r\in[\sigma,2\sigma]`$, and $`\lvert\mathbf f\rvert\approx\epsilon h\lvert\omega\rvert`$ there | sign exact; magnitude **T**: within $`25\%`$ |
| symmetry | rotating the field by $`90^\circ`$ rotates $`\mathbf f`$ identically | **R**: $`\le10^{3}\epsilon_{\rm m}`$ |

## 3. Buoyancy and the Boussinesq equations

**Dimensionless form.** For a layer of depth $`d_0`$ with temperature difference $`\Delta T`$, gravity $`g`$ and expansion coefficient $`\alpha_T`$, take length $`d_0`$, velocity $`U=\sqrt{g\alpha_T\Delta T\,d_0}`$ (free-fall), time $`d_0/U`$, temperature $`\Delta T`$. Then

```math
\partial_t\mathbf u+\mathbf u\cdot\nabla\mathbf u=-\nabla p+\sqrt{\tfrac{\Pr}{\mathrm{Ra}}}\,\nabla^2\mathbf u+T\,\hat z,\qquad \partial_tT+\mathbf u\cdot\nabla T=\frac1{\sqrt{\mathrm{Ra}\,\Pr}}\nabla^2T,\qquad\nabla\cdot\mathbf u=0,
```

because $`\nu/(Ud_0)=\nu/\sqrt{g\alpha_T\Delta Td_0^3}=\sqrt{\Pr/\mathrm{Ra}}`$ and $`\kappa/(Ud_0)=\sqrt{1/(\mathrm{Ra}\Pr)}`$ with $`\mathrm{Ra}=g\alpha_T\Delta Td_0^3/(\nu\kappa)`$ (**derived**; the same scaling is standard in the convection literature). So the user-facing knobs $`\mathrm{Ra},\Pr`$ set $`\nu=\sqrt{\Pr/\mathrm{Ra}}`$ and $`\kappa=1/\sqrt{\mathrm{Ra}\Pr}`$ directly.

**Discretization.** The pressure absorbs the hydrostatic part, so use $`T-T_{\rm ref}`$ with $`T_{\rm ref}`$ a constant (the mean temperature): the vertical force on face $`v_{i,j}`$ is $`\tfrac12\big(T_{i,j}+T_{i,j+1}\big)-T_{\rm ref}`$, added as $`v_{i,j}\mathrel{+}=\Delta t\,[\tfrac12(T_{i,j}+T_{i,j+1})-T_{\rm ref}]`$ in the force substep. Using a constant reference rather than the horizontal mean keeps the force a pure pointwise operation; a constant offset adds a force $`c\,\hat z`$, which is the gradient of $`cy`$ and is removed exactly by the projection ($`P\,Gq=Gq-GL^{+}Lq=0`$ for every $`q`$, [operators §3](operators.md#3-adjointness-solvability-and-the-projection-theorem)).

**Stable stratification and the order of operations.** With a background gradient $`N^2=dT_0/dz\gt 0`$ (warm above) the linearized force/advect pair is $`v^{n+1}=v^n+\Delta t\,T'^n`$, then $`T'^{n+1}=T'^n-\Delta t\,N^2v^{n+1}`$ (the semi-Lagrangian foot moves $`T`$ by $`-\Delta t\,v\,\partial_zT`$). Updating $`v`$ first with the old $`T'`$, then $`T'`$ with the new $`v`$ is the force-then-advect order of the splitting ([operators §5](operators.md#5-time-stepping-the-splitting-and-its-order)); its amplification matrix $`\begin{pmatrix}1&\Delta t\\-N^2\Delta t&1-N^2\Delta t^2\end{pmatrix}`$ has determinant $`1`$ and trace $`2-N^2\Delta t^2`$, so both eigenvalues have modulus $`1`$ iff $`\lvert2-N^2\Delta t^2\rvert\le2`$, i.e.

```math
\boxed{N\,\Delta t\le2},\qquad \cos(\tilde\omega\Delta t)=1-\tfrac12N^2\Delta t^2,\quad\text{i.e.}\quad\tilde\omega=\frac2{\Delta t}\arcsin\frac{N\Delta t}2.
```

Updating both from the old values (forward Euler) gives $`\lvert\lambda\rvert^2=1+N^2\Delta t^2\gt 1`$: unconditionally unstable, so the order matters. (**derived**: a $`2\times2`$ matrix; the discrete frequency $`\tilde\omega\approx N(1+\tfrac1{24}N^2\Delta t^2)`$.) The physical oscillation period is $`2\pi/N`$.

**Oracles.**

| Test | Statement | Class, tolerance |
|---|---|---|
| discrete frequency | the two-variable oscillator above, from $`v=0,T'=1`$: $`T'_n=\cos\big((n+\tfrac12)\theta\big)/\cos\tfrac\theta2`$ with $`\theta=\tilde\omega\Delta t`$ (exact solution of the recurrence $`T'_{n+1}+T'_{n-1}=(2-N^2\Delta t^2)T'_n`$) | **R** for the two-variable update; the full-grid version **D** |
| ordering | forward-Euler ordering must show growth $`\sqrt{1+N^2\Delta t^2}`$ per step (test of the test) | **R** |
| zero force | uniform $`T=T_{\rm ref}`$ gives no force and no motion | exact |
| onset and Nusselt number | [convection](convection.md) | see there |
