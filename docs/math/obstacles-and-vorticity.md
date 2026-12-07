# Cylinder (Kármán street) and barotropic vorticity (wave 7)

Notation: [math.md](../math.md#notation-defined-once). Both presets are shipped only when the physics that makes them honest exists ([ROADMAP](../../ROADMAP.md), wave 7).

## 1. The cylinder mask and the vortex street (`karman`)

**Geometry.** A cell is solid if its centre lies within radius $`R`$ of the cylinder centre, $`m_{i,j}=0`$ iff $`(x_i-x_c)^2+(y_j-y_c)^2\le R^2`$. Faces take $`\mu=m_{i,j}m_{i+1,j}`$ and $`\mu=m_{i,j}m_{i,j+1}`$ ([operators §1](operators.md#1-grid-and-storage)); the velocity on solid faces is set to $`0`$ before and after the projection (no-slip, normal and tangential). The staircase body has area $`N_{\rm s}h^2`$ with $`N_{\rm s}`$ the solid-cell count; define the effective diameter $`D_{\rm eff}=2h\sqrt{N_{\rm s}/\pi}`$ and use it in $`\mathrm{Re}`$ and $`\mathrm{St}`$. The exact transform of [pressure §3](pressure.md#3-exact-solve-by-fast-diagonalization-reference) cannot represent the mask; the masked $`L`$ is solved by multigrid or SOR ([pressure §6](pressure.md#6-recommendation)).

**Boundary conditions.** Inflow face velocity $`u_{0,j}=U`$ with zero tangential velocity at the inflow face (ghost $`v_{0,j}=-v_{1,j}`$); outflow $`p_{n_x+1,j}=-p_{n_x,j}`$ ([operators §3](operators.md#3-adjointness-solvability-and-the-projection-theorem)); free-slip top and bottom ($`v=0`$, $`u_{i,0}=u_{i,1}`$). Start from uniform flow $`U`$ plus a small asymmetry (a $`10^{-3}U`$ perturbation, or a slightly off-axis cylinder), since a symmetric start sheds only after round-off grows.

**Numbers.** $`\mathrm{Re}=UD_{\rm eff}/\nu`$, $`\mathrm{St}=fD_{\rm eff}/U`$ with $`f`$ the dominant frequency of $`v`$ at a probe about $`3D`$ downstream on the axis.

- Onset of shedding: critical $`\mathrm{Re}`$ quoted between $`40`$ and $`49`$ in the literature, with $`47`$ a common value (**source**: Trávníček 2005 conference review of Kovasznay, Collis and Williams, Fey et al., Williamson; not the primary papers).
- Strouhal law for laminar shedding, $`49\lt \mathrm{Re}\lt 180`$: $`\mathrm{St}=0.2665-1.0175/\sqrt{\mathrm{Re}}`$, a two-term truncation of the Williamson-Brown series (**source**: quoted in Trávníček 2005; the original, J. Fluids Struct. 12, 1998, gives a different two-term fit, $`0.2698-1.0271/\sqrt{\mathrm{Re}}`$, over a larger range of $`\mathrm{Re}`$). At $`\mathrm{Re}=100`$ the first gives $`\mathrm{St}=0.165`$. The two fits differ by about $`1.5`$ percent there, so a tolerance below $`3`$ percent is meaningless.

**Feasibility rule (the honest condition).** The semi-Lagrangian scheme has $`\nu_{\rm num}\le\tfrac12Uh`$ ([advection §3](advection.md#3-consistency-numerical-diffusion-and-von-neumann-analysis)); with $`h=D/n_D`$ ($`n_D`$ cells across the diameter) and $`\mathrm{Re}=100`$,

```math
\frac{\nu_{\rm num}}{\nu}\le\frac{\mathrm{Re}}{2n_D},\qquad\text{and at one-half cell per step the typical value is }\tfrac12\text{ of that}.
```

At $`n_D=16`$: up to $`3.1`$, typically $`1.6`$ (the local speed near the body exceeds $`U`$, so these are optimistic). Then $`\mathrm{Re}_{\rm eff}=UD/(\nu+\nu_{\rm num})=UD/\nu_{\rm tot}\approx100/(1+1.6)=38\lt 47`$: **bilinear semi-Lagrangian cannot be expected to shed at this resolution**. The preset ships only if the measured numerical viscosity $`\nu_{\rm num}=\nu_{\rm tot}-\nu`$ (from the wave 2 Taylor-Green table, for the shipped advection scheme) satisfies $`\mathrm{Re}/(1+\nu_{\rm num}/\nu)\ge70`$, i.e. $`\nu_{\rm num}\le0.43\,\nu`$ (equivalently $`\nu_{\rm tot}\le1.43\,\nu`$) at the target $`\mathrm{Re}=100`$; the limit $`70`$ is a margin of $`1.5`$ over the onset of shedding. Otherwise the preset is dropped or the target $`\mathrm{Re}`$ is raised, not the claim softened. Also: with $`96`$ rows and $`D=16`$ the blockage is $`1/6`$, which raises $`\mathrm{St}`$ above the unbounded law; use a smaller $`D/H`$ or accept a documented offset.

**Cost.** Run length: the shedding period is $`D/(\mathrm{St}\,U)\approx6D/U`$; ten periods is $`60D/U`$, about $`2\times10^3`$ steps at $`0.5`$ cell per step with $`D=16`$.

**Oracles.**

| Test | Statement | Class, tolerance |
|---|---|---|
| mask area | $`N_{\rm s}h^2`$ vs $`\pi R^2`$ | **D**: relative error $`O(h/R)`$; reported, not gated |
| no-slip | velocity on every solid face is exactly $`0`$ after every projection | **R**: exact |
| no-penetration | $`\max\lvert Du\rvert`$ in fluid cells $`\le\tau_{\rm div}`$ with the masked $`L`$ | as [operators §7](operators.md#7-oracles-and-tolerances) |
| steady cylinder at low $`\mathrm{Re}`$ | at $`\mathrm{Re}\le20`$ the flow is steady and symmetric about the axis: $`\lvert v\rvert`$ at mirrored probes cancels to $`T`$-class $`1`$ percent of $`U`$ | **T** |
| onset | no shedding at $`\mathrm{Re}=30`$ (envelope of $`v`$ decays); shedding at $`\mathrm{Re}=70`$ if the feasibility rule holds | qualitative gate |
| Strouhal | $`\mathrm{St}`$ at $`\mathrm{Re}=100`$ against $`0.165`$ | **T**: 10 percent (blockage, grid and the literature spread dominate; frozen after measurement) |
| convergence | $`\mathrm{St}`$ at $`D=12,16,24`$ cells approaches a limit | informational |

**GPU suitability.** The mask is data (an array of $`\mu`$), so the kernels are the same stencils; multigrid on a masked operator is where the GPU plan is hardest (irregular coarse levels), so the `karman` row is CPU-first.

## 2. Barotropic vorticity on a β-plane (`cyclone`)

**Equation.** For incompressible 2D flow with Coriolis parameter $`f=f_0+\beta y`$, the absolute vorticity $`\zeta+f`$ is materially conserved; since $`Df/Dt=\beta v`$,

```math
\partial_t\zeta+J(\psi,\zeta)+\beta\,\partial_x\psi=\nu\nabla^2\zeta-\mu\zeta,\qquad\nabla^2\psi=\zeta,\quad u=-\partial_y\psi,\ v=\partial_x\psi,
```

with $`J(\psi,\zeta)=\psi_x\zeta_y-\psi_y\zeta_x=\mathbf u\cdot\nabla\zeta`$, and $`\mu`$ a linear drag (**derived**). **The constant $`f_0`$ drops out**: it enters only through $`f`$, whose material derivative sees only $`\beta`$. So this preset is a barotropic vortex on a $`\beta`$-plane, which produces *beta drift* (a cyclone, $`\zeta\gt 0`$, drifts toward the north-west for $`\beta\gt 0`$; **to verify** against the beta-drift literature; used as a qualitative gate only); it is not a tropical cyclone, which needs the shallow-water or primitive equations. The documentation says so. The only way the preset is "with Coriolis" is the $`\beta`$ term, and a periodic domain is allowed because only $`v=\psi_x`$ appears.

**Discretization: Arakawa's Jacobian.** Fields at cell centres, doubly periodic, $`\zeta=L\psi`$ with the five-point $`L`$ of [operators §2](operators.md#2-the-operators-exactly) (no walls). With $`\delta`$ differences over $`2h`$,

```math
J^{++}=\frac{(\psi_{i+1,j}-\psi_{i-1,j})(\zeta_{i,j+1}-\zeta_{i,j-1})-(\psi_{i,j+1}-\psi_{i,j-1})(\zeta_{i+1,j}-\zeta_{i-1,j})}{4h^2},
```

```math
J^{+\times}=\frac1{4h^2}\Big[\psi_{i+1,j}(\zeta_{i+1,j+1}-\zeta_{i+1,j-1})-\psi_{i-1,j}(\zeta_{i-1,j+1}-\zeta_{i-1,j-1})-\psi_{i,j+1}(\zeta_{i+1,j+1}-\zeta_{i-1,j+1})+\psi_{i,j-1}(\zeta_{i+1,j-1}-\zeta_{i-1,j-1})\Big],
```

```math
J^{\times+}=\frac1{4h^2}\Big[\zeta_{i,j+1}(\psi_{i+1,j+1}-\psi_{i-1,j+1})-\zeta_{i,j-1}(\psi_{i+1,j-1}-\psi_{i-1,j-1})-\zeta_{i+1,j}(\psi_{i+1,j+1}-\psi_{i+1,j-1})+\zeta_{i-1,j}(\psi_{i-1,j+1}-\psi_{i-1,j-1})\Big],
```

```math
\boxed{J_A=\tfrac13\big(J^{++}+J^{+\times}+J^{\times+}\big)}.
```

**Citation and properties** (**source**: A. Arakawa, "Computational design for long-term numerical integration of the equations of fluid motion: two-dimensional incompressible flow. Part I", J. Comput. Phys. 1, 119-143 (1966), read: the abstract states that conservation of mean kinetic energy and mean square vorticity requires this restricted form of the Jacobian, which prevents nonlinear computational instability). *Checked* on random periodic fields ($`64^2`$), sums relative to the sum of absolute values:

| form | $`\sum J`$ | $`\sum\psi J`$ (energy) | $`\sum\zeta J`$ (enstrophy) |
|---|---|---|---|
| $`J^{++}`$ | $`-3\times10^{-18}`$ | $`-1.5\times10^{-2}`$ | $`-1.3\times10^{-2}`$ |
| $`J^{+\times}`$ | $`-3\times10^{-18}`$ | $`1.5\times10^{-2}`$ | $`4\times10^{-18}`$ |
| $`J^{\times+}`$ | $`7\times10^{-19}`$ | $`4\times10^{-18}`$ | $`1.2\times10^{-2}`$ |
| $`J_A`$ | $`2\times10^{-17}`$ | $`-1\times10^{-18}`$ | $`1\times10^{-17}`$ |

Each form conserves a subset; only the average conserves all three, to round-off. Second-order accuracy: *checked* on the smooth test pair $`\psi=\sin x\cos2y+0.3\cos(x+y)`$, $`\zeta=\cos(x-y)+\sin2x\sin y`$ on $`[0,2\pi]^2`$: maximum error $`0.885,\,0.262,\,0.0674,\,0.0170`$ at $`n=16,32,64,128`$, observed order $`1.75,\,1.96,\,1.99`$. The energy conservation $`\sum\psi J=0`$ is the statement that discrete kinetic energy $`\tfrac12\sum\lvert G\psi\rvert^2=-\tfrac12\sum\psi L\psi`$ is constant, which requires $`\zeta`$ to be exactly $`L\psi`$ (the same $`L`$), not an independent discretization.

**Time stepping and limits.** Classical RK4 on $`\partial_t\zeta=-J_A-\beta\psi_x+\nu L\zeta-\mu\zeta`$, with $`\psi`$ re-solved at each stage. The imaginary-axis stability limit of RK4 is $`2\sqrt2\approx2.83`$ and the centred advection operator has eigenvalues of modulus at most $`(\lvert u\rvert_{\max}+\lvert v\rvert_{\max})/h`$ (**derived**, standard), so $`\Delta t\le2\,h/(\lvert u\rvert_{\max}+\lvert v\rvert_{\max})`$ with a safety factor; the real-axis limit $`2.785`$ gives, for explicit viscosity, $`8d\le2.785`$, i.e. $`d\le0.348`$ (diffusion number of [diffusion and forcing](diffusion-and-forcing.md)). The Poisson solve is the periodic spectral one of [pressure §2](pressure.md#2-spectrum-of-l-on-the-full-rectangle) (own DFT on power-of-two grids), with the mean of $`\zeta`$ removed.

**Rossby waves: the quantitative oracle.** Linearize about rest: $`\partial_t\nabla^2\psi+\beta\partial_x\psi=0`$; for $`\psi=e^{{\rm i}(kx+ly-\omega t)}`$, $`{\rm i}\omega K^2+{\rm i}\beta k=0`$, so

```math
\omega=-\frac{\beta k}{k^2+l^2}.
```

A single Fourier mode has $`\zeta=-K^2\psi`$ and so $`J(\psi,\zeta)=0`$: it is an exact nonlinear solution (**derived**), and for $`J_A`$ with $`\zeta=L\psi`$ the three forms cancel identically for $`\zeta\propto\psi`$ (the forms are antisymmetric under $`\psi\leftrightarrow\zeta`$ up to the exchange $`J^{+\times}\leftrightarrow J^{\times+}`$). On the grid the dispersion relation is

```math
\tilde\omega=-\frac{\beta\,\sin(kh)/h}{\tilde K^2},\qquad\tilde K^2=\frac4{h^2}\Big(\sin^2\frac{kh}2+\sin^2\frac{lh}2\Big),
```

the central difference for $`\partial_x`$ over the discrete $`\tilde K^2`$ (**derived**), with the RK4 phase error added on top.

**Oracles.**

| Test | Statement | Class, tolerance |
|---|---|---|
| conservation | $`\sum\zeta`$, $`\sum\lvert G\psi\rvert^2`$, $`\sum\zeta^2`$ constant for $`\nu=\mu=0`$, $`\beta=0`$ under the time integrator | **R** for the spatial operator ($`\le10^{-12}`$ relative, *checked* at $`10^{-17}`$); **D** for the integrator: drift falls as $`\Delta t^4`$ |
| Jacobian order | smooth fields as above | **D**: order $`2\pm0.25`$, *checked* |
| Rossby wave | one mode, $`\beta\gt 0`$: phase speed from the position of the crest vs $`\tilde\omega/k`$ above | **D**: $`O(h^2)`$, then **T** 1 percent at 16 points per wavelength |
| single-mode nonlinear | single mode with $`\beta=0`$ stays steady | **R**: $`\le10^{3}\epsilon_{\rm m}\cdot\lvert\zeta\rvert\,\Delta t`$ per step |
| beta drift | an initial cyclonic Gaussian vortex ($`\zeta\gt 0`$) moves in the direction $`(-,+)`$ (north-west) | qualitative gate; magnitude informational |
| viscous decay | $`\beta=0`$, one mode: $`\zeta\propto e^{-\nu\tilde K^2t}`$ | **R** (exact discrete rate) |

**GPU suitability.** Pure nine-point stencils plus a periodic spectral solve: the best fit of any wave 7 kernel. The spectral solve is the same matmul-DFT or FFT as in pressure, so the same `do concurrent` caveats apply.
