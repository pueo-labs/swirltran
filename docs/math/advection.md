# Semi-Lagrangian advection and MacCormack correction

Notation: [math.md](../math.md#notation-defined-once). Operators and boundary conditions: [operators](operators.md).

## 1. Equation and characteristic

For a transported quantity $`q`$ (a velocity component, $`T`$, a tracer):

```math
\partial_tq+\mathbf u\cdot\nabla q=0\quad\Longleftrightarrow\quad q\ \text{is constant along}\ \frac{d\mathbf X}{ds}=\mathbf u(\mathbf X,s).
```

The semi-Lagrangian update (traced to Courant, Isaacson and Rees, 1952, not re-read here; brought to graphics by Stam, 1999) evaluates the quantity where the fluid *came from*:

```math
q^{n+1}(\mathbf x)=q^n\big(\mathbf X_{\rm d}(\mathbf x)\big),\qquad \mathbf X_{\rm d}=\text{foot of the characteristic ending at }\mathbf x.
```

## 2. The foot and the interpolation

**Foot, midpoint (RK2).** $`\mathbf x_{\rm m}=\mathbf x-\tfrac12\Delta t\,\mathbf u(\mathbf x)`$, $`\mathbf X_{\rm d}=\mathbf x-\Delta t\,\mathbf u(\mathbf x_{\rm m})`$. For a steady field the local error is $`O(\Delta t^3)`$, and the velocity inside the step is held at $`\mathbf u^n`$, so for unsteady flow the time error is first order ([operators §5](operators.md#5-time-stepping-the-splitting-and-its-order)). The velocity at $`\mathbf x_{\rm m}`$ is itself bilinearly interpolated from the face arrays.

**Interpolation, bilinear.** For a point with array coordinates $`(\xi,\eta)`$, $`i_0=\lfloor\xi\rfloor`$, $`j_0=\lfloor\eta\rfloor`$, $`f_x=\xi-i_0`$, $`f_y=\eta-j_0`$:

```math
q=(1-f_x)(1-f_y)\,q_{i_0,j_0}+f_x(1-f_y)\,q_{i_0+1,j_0}+(1-f_x)f_y\,q_{i_0,j_0+1}+f_xf_y\,q_{i_0+1,j_0+1}.
```

Array coordinates by storage ([operators §1](operators.md#1-grid-and-storage)): cell-centred $`(\xi,\eta)=(x/h+\tfrac12,\;y/h+\tfrac12)`$; $`u`$: $`(x/h,\;y/h+\tfrac12)`$; $`v`$: $`(x/h+\tfrac12,\;y/h)`$, with $`x,y`$ measured from the lower-left corner of the domain.

**Maximum principle (unconditional stability).** The four weights are nonnegative and sum to one, so $`\min q^n\le q^{n+1}\le\max q^n`$ pointwise. Hence $`\lVert q^{n+1}\rVert_\infty\le\lVert q^n\rVert_\infty`$ for any $`\Delta t`$: no CFL condition (Stam 1999, **source**, read: "unconditionally stable"; Bridson and Müller-Fischer 2007, §3.2, read, which gives the same argument and notes that the CFL condition is vacuous for semi-Lagrangian schemes). Stability is not accuracy: see §3.

## 3. Consistency, numerical diffusion and von Neumann analysis

Take uniform velocity $`U`$ in one direction and write the displacement as $`U\Delta t/h=m+\alpha`$, $`m`$ integer, $`\alpha\in[0,1)`$. One step is $`q^{n+1}_i=(1-\alpha)\,q_{i-m}+\alpha\,q_{i-m-1}`$.

**Modified equation.** The linear interpolation error at a point at distance $`\alpha h`$ from the left node is $`\tfrac12\,(\xi-x_a)(\xi-x_b)\,q''=-\tfrac12\alpha(1-\alpha)h^2q''`$ (Taylor, or the standard remainder of linear interpolation). Therefore

```math
q^{n+1}(x)=q^n(x-U\Delta t)+\tfrac12\alpha(1-\alpha)h^2\,q''+O(h^3),
```

which is one step of the exact translation plus one step of diffusion with

```math
\boxed{\;\nu_{\rm num}=\frac{\alpha(1-\alpha)\,h^2}{2\Delta t}\;}\qquad\text{and}\qquad \nu_{\rm num}\le\min\Big(\frac{Uh}{2},\ \frac{h^2}{8\Delta t}\Big).
```

For $`m=0`$ this is $`\tfrac12Uh(1-\alpha)`$; for $`m\ge1`$ the second bound is the smaller. The diffusion per *step* is fixed by $`\alpha`$, so per unit *time* it grows as $`\Delta t`$ shrinks: refining time alone worsens the diffusion. In two dimensions with bilinear weights the operator is a tensor product, giving $`\nu^x_{\rm num}`$ and $`\nu^y_{\rm num}`$ from the two fractional displacements and no cross term at this order (**derived**). With a variable velocity use the local $`\alpha`$.

**Exact second moment (a test with no discretization error).** The weights $`(1-\alpha,\alpha)`$ are a Bernoulli($`\alpha`$) distribution on the lattice, so after one step of uniform shift with periodic or far boundaries the centre of mass moves by exactly $`(m+\alpha)h`$ and the *variance* of the mass distribution grows by exactly $`\alpha(1-\alpha)h^2`$, whatever the initial profile. *Checked* ($`m=3`$, $`\alpha=0.1,0.25,0.5,0.8`$, Gaussian): growth per step $`0.0900000`$, $`0.1875000`$, $`0.2500000`$, $`0.1600000`$ in units of $`h^2`$, equal to $`\alpha(1-\alpha)`$ to the printed digits.

**Von Neumann.** For $`q_j=e^{{\rm i}\xi j}`$, $`g(\xi)=e^{-{\rm i}m\xi}\big[(1-\alpha)+\alpha e^{-{\rm i}\xi}\big]`$, the characteristic function of a lattice shift by $`m+B`$ with $`B\sim`$ Bernoulli($`\alpha`$). Its cumulants are $`\kappa_1=\alpha`$, $`\kappa_2=\alpha(1-\alpha)`$, $`\kappa_3=\alpha(1-\alpha)(1-2\alpha)`$, so

```math
\ln g=-{\rm i}(m+\alpha)\xi-\tfrac12\alpha(1-\alpha)\xi^2+\tfrac{\rm i}{6}\alpha(1-\alpha)(1-2\alpha)\xi^3+O(\xi^4),
```

```math
\lvert g\rvert^2=1-2\alpha(1-\alpha)(1-\cos\xi)\le1.
```

The first term is the exact translation, the second the damping (consistent with $`\nu_{\rm num}`$: $`e^{-\nu_{\rm num}\Delta t\,(\xi/h)^2}`$), the third a dispersion error, third order in the wavenumber. The $`2h`$ wave ($`\xi=\pi`$) is damped by $`\lvert1-2\alpha\rvert`$ per step, so $`\alpha=\tfrac12`$ kills it in one step. *Checked*: measured $`\lvert g\rvert`$ equals the formula to six digits at $`\alpha=0.25,0.50,0.80`$ ($`0.943486`$, $`0.923880`$, $`0.951984`$ for a wave with $`\xi=\pi/4`$ in the test).

**What it means for the presets.** With $`\mathrm{Re}_{\rm eff}=UD/(\nu+\nu_{\rm num})=UD/\nu_{\rm tot}`$ the scheme replaces the physical viscosity whenever $`\nu_{\rm num}\gtrsim\nu`$. The Kármán test in wave 7 is conditional on $`\nu_{\rm num}\le0.43\,\nu`$ ([obstacles](obstacles-and-vorticity.md)); the Rayleigh-Bénard onset is shifted by it ([convection](convection.md)). The wave 2 Taylor-Green table measures total effective viscosity $`\nu_{\rm tot}=\nu+\nu_{\rm num}`$ directly by fitting the energy decay and reports both $`\nu_{\rm tot}`$ and $`\nu_{\rm num}=\nu_{\rm tot}-\nu`$, once per advection scheme.

## 4. MacCormack correction (Selle et al.)

```math
\hat q=\mathcal A\,q^n,\qquad \tilde q=\mathcal A^{-1}\hat q\ \ (\text{advect }\hat q\text{ with }-\mathbf u),\qquad q^{n+1}=\hat q+\tfrac12\,(q^n-\tilde q).
```

**Why second order (uniform velocity).** Write $`\mathcal A=S+\mathcal E`$ with $`S`$ the exact shift and $`\mathcal E q=\epsilon=\tfrac12\alpha(1-\alpha)h^2q''`$ to leading order. The reverse pass interpolates at distance $`\alpha h`$ from the other node, so its error has the same value: $`\mathcal A^{-1}=S^{-1}+\mathcal E'`$, $`\mathcal E'q=\epsilon`$. Then $`\hat q=Sq+\epsilon`$, $`\tilde q=q+S^{-1}\epsilon+\epsilon=q+2\epsilon+O(h^3)`$, so

```math
q^{n+1}=Sq+\epsilon+\tfrac12(q-q-2\epsilon)=Sq+O(h^3):
```

the leading error cancels and the scheme has local error $`O(h^3)`$, global order two for $`\Delta t\propto h`$ (**derived**; for smooth variable flow it follows from Selle et al., **source**). *Checked* below.

**Limiter.** Clamp $`q^{n+1}`$ to the minimum and maximum of the four first-pass source values $`q^n`$ at the foot (Selle, Fedkiw, Kim, Liu and Rossignac, J. Sci. Comput. 35, 2008; **source**, preprint read: "clamp"). Because those values lie in the global range, the global maximum principle is restored. Alternative from the same paper: where the clamp would act, revert to $`\hat q`$ (the unclamped first pass); the clamp is the default here, the revert is a switch. Where the limiter acts the scheme is locally first order, so the observed global order is slightly below 2 on fields with extrema.

**Cost.** Two interpolation passes plus the correction: about $`2`$ to $`3`$ times the memory traffic of the plain step per advected quantity ([benchmark](benchmark.md)).

## 5. Conservation

- **Uniform velocity**: exactly conservative. The weights of a source cell over all targets are $`(1-\alpha)`$ and $`\alpha`$, summing to one. *Checked*: a unit sample displaced $`(0.7071,0.7071)`$ cells gives target weights $`0.0858,\,0.2071,\,0.2071,\,0.5000`$ with total $`1.000000000`$ (periodic gather).
- **Non-uniform, divergence-free velocity**: *not* conservative: the weights of one target cell do not sum to one, and the error does not telescope. *Checked*, solid-body rotation of a Gaussian ($`\sigma=0.08`$, one turn, about 1.25 cells per step): relative mass change

| $`n`$ | 32 | 64 | 128 | 256 |
|---|---|---|---|---|
| bilinear | $`2.3\times10^{-2}`$ | $`7.5\times10^{-3}`$ | $`2.9\times10^{-3}`$ | $`1.5\times10^{-3}`$ |
| MacCormack + clamp | $`7.0\times10^{-2}`$ | $`2.9\times10^{-3}`$ | $`7.6\times10^{-5}`$ | $`3.0\times10^{-4}`$ |

  The bilinear row falls by a factor $`3.1,\,2.6,\,1.9`$ per doubling, a decreasing rate: no asymptotic order is claimed from these four points. The MacCormack row is not monotone: the clamp is a nonlinear, non-conservative operation.
- **Conservative tracer alternative (design study).** Flux form $`q^{n+1}_{i,j}=q^n_{i,j}-\Delta t\,(F_{i,j}-F_{i-1,j}+G_{i,j}-G_{i,j-1})/h`$ with upwind face values telescopes: $`\sum q`$ changes only by boundary flux, to round-off. With a divergence-free velocity first-order upwind keeps $`q\ge0`$ and satisfies the maximum principle iff $`\Delta t\,(\lvert u\rvert_{\max}+\lvert v\rvert_{\max})/h\le1`$ (**derived**: each update is a convex combination under that condition). It is much more diffusive than bilinear semi-Lagrangian at the same CFL (first order, $`\nu_{\rm num}=\tfrac12Uh(1-\mathrm{CFL})`$), so the shipped moist solver uses semi-Lagrangian transport. There is no runtime flux-form switch.

## 6. Observed order: solid-body rotation of a Gaussian

*Checked*, $`\sigma=0.08`$, centre $`r=0.25`$ from the rotation axis, one full turn, $`\Delta t`$ fixed so that the maximum displacement is about $`1.25h`$. Relative $`\ell^2`$ error against the exact (undistorted) Gaussian, and the remaining peak (exact: 1):

| $`n`$ | bilinear error | local order | peak | MacCormack + clamp error | local order | peak |
|---|---|---|---|---|---|---|
| 32 | 0.543 | - | 0.369 | 0.290 | - | 0.785 |
| 64 | 0.376 | 0.53 | 0.533 | 0.0999 | 1.54 | 0.942 |
| 128 | 0.235 | 0.68 | 0.690 | 0.0267 | 1.90 | 0.987 |
| 256 | 0.135 | 0.80 | 0.814 | 0.00674 | 1.98 | 0.997 |

The bilinear order tends to 1 from below (the diffusion error scales as $`h`$ at fixed CFL, consistent with $`\nu_{\rm num}\propto Uh`$); MacCormack tends to 2.

## 7. Boundaries, time step, Fortran form

- Foot outside the domain: clamp the foot into the domain ([operators §4](operators.md#4-boundary-conditions-as-equations)). At an inflow the clamped foot reads the nearest stored value, which the boundary fill sets to the inflow value.
- $`\Delta t=\min(\Delta t_{\rm user},\,C\,h/u_{\max})`$, $`C\le5`$ ([operators §5](operators.md#5-time-stepping-the-splitting-and-its-order)). Halo width for coarrays: $`\lceil C\rceil+2`$ cells (foot distance plus the interpolation stencil).
- Fortran: a *gather* kernel, `do concurrent (j=1:ny, i=1:nx)`, each cell writes only its own output from an input array that is not written in the same loop, so there is no race. The interpolation is an `elemental` or `pure` function. The unlimited and limited versions, and a plain explicit-loop version, are separate procedures.
- GPU suitability: the reads are a data-dependent gather (four neighbours of a computed point), which defeats unit-stride vector loads but stays within a small neighbourhood for $`C\le5`$: caches (or the unified-memory pages of `-stdpar=gpu`) handle it. It is the kernel most likely to differ between CPU and GPU in rounding because the foot arithmetic may be contracted into fused multiply-add differently; that is why drift is reported ([benchmark](benchmark.md)).

## 8. Oracles and tolerances

| Test | Statement | Class and tolerance |
|---|---|---|
| integer shift | displacement an integer number of cells on a periodic grid: output equals the shifted input | **R**: bitwise equal (weights are exactly $`1`$ and $`0`$) |
| variance | position variance grows by $`\alpha(1-\alpha)h^2`$ per step, $`0\lt \alpha\lt 1`$, far from boundaries | **R**: $`\le10^{3}\epsilon_{\rm m}`$ relative |
| amplification | $`\lvert g(\xi)\rvert`$ of a sine mode matches the formula in §3 | **R**: $`\le10^{3}\epsilon_{\rm m}`$ for one step, `real64` |
| max principle | $`\min q^n\le q^{n+1}\le\max q^n`$ for bilinear and for clamped MacCormack, random field, random velocity, $`\Delta t`$ up to $`5h/u_{\max}`$ | exact (no slack beyond one ulp) |
| uniform-velocity mass | $`\sum q`$ after one step on a periodic grid with uniform velocity | **R**: $`\le10^{3}\epsilon_{\rm m}`$ relative |
| rotation order | the §6 test: observed order of MacCormack between $`n=128`$ and $`256`$ is at least $`1.8`$; of bilinear at least $`0.5`$ | **D** |
| rotation error | MacCormack relative $`\ell^2`$ error $`\le0.04`$ at $`n=128`$ and $`\le0.01`$ at $`n=256`$; peak $`\ge0.98`$ at $`n=128`$ | **T**: 1.5 times the numbers above, to be re-frozen from the shipped kernel |
| Taylor-Green | $`\nu_{\rm eff}`$ from the energy decay for each scheme, with $`\nu=0`$ and with $`\nu\gt 0`$ | published table, wave 2 |
