# Boussinesq convection (wave 4)

Notation: [math.md](../math.md#notation-defined-once). Equations, scaling and buoyancy discretization: [diffusion and forcing §3](diffusion-and-forcing.md#3-buoyancy-and-the-boussinesq-equations). Free-fall units: $`\nu=\sqrt{\Pr/\mathrm{Ra}}`$, $`\kappa=1/\sqrt{\mathrm{Ra}\Pr}`$. A plane layer of depth $`1`$, temperature $`T=1`$ at the bottom and $`T=0`$ at the top, so the conduction profile is $`T=1-z`$.

## 1. Linear stability: the onset oracle

Write $`T=1-z+\theta`$ and linearize about rest. In diffusive units (length $`1`$, time $`1/\kappa`$, so the perturbation equations carry $`\Pr`$ and $`\mathrm{Ra}`$ only):

```math
\partial_t\theta=w+\nabla^2\theta,\qquad \partial_t\nabla^2w=\Pr\nabla^4w+\Pr\,\mathrm{Ra}\,\nabla_h^2\theta.
```

(The second is the curl-curl of the momentum equation; the pressure drops out.) For **free-slip, fixed-temperature** top and bottom ($`w=\partial_z^2w=\theta=0`$), the modes $`w=W\cos(ax)\sin(\pi z)\,e^{\sigma t}`$, $`\theta=\Theta\cos(ax)\sin(\pi z)\,e^{\sigma t}`$ satisfy the boundary conditions. With $`k^2=\pi^2+a^2`$:

```math
(\sigma+k^2)\Theta=W,\qquad(\sigma+\Pr\,k^2)\,W=\Pr\,\mathrm{Ra}\,\frac{a^2}{k^2}\,\Theta\;\Longrightarrow\;(\sigma+\Pr\,k^2)(\sigma+k^2)=\frac{\Pr\,\mathrm{Ra}\,a^2}{k^2}.
```

- **Neutral curve** ($`\sigma=0`$): $`\mathrm{Ra}(a)=k^6/a^2=(\pi^2+a^2)^3/a^2`$. Setting $`d/d(a^2)=0`$ gives $`(\pi^2+a^2)^2(2a^2-\pi^2)=0`$, so $`a_c=\pi/\sqrt2`$ and
```math
\mathrm{Ra}_c=\frac{27\pi^4}{4}=657.511\ldots,\qquad\lambda_c=\frac{2\pi}{a_c}=2\sqrt2\approx2.828.
```
*Checked*: a scan of the curve gives its minimum $`657.5114`$ at $`a=2.22144`$, equal to $`27\pi^4/4`$ and $`\pi/\sqrt2`$.
- **Growth rate:** $`\sigma=\tfrac12\Big[-(1+\Pr)k^2+\sqrt{(1-\Pr)^2k^4+4\Pr\,\mathrm{Ra}\,a^2/k^2}\Big]`$ (in units $`\kappa/d_0^2`$). Near onset $`\sigma\approx\frac{\Pr}{1+\Pr}\,k^2\,(\mathrm{Ra}/\mathrm{Ra}_c-1)`$ (**derived**: differentiate the quadratic at $`\sigma=0`$ and use $`\mathrm{Ra}_ca^2=k^6`$). *Checked*, $`\Pr=0.7`$, $`a=a_c`$: $`\mathrm{Ra}=0.9\,\mathrm{Ra}_c`$ gives $`\sigma=-0.625`$, $`\mathrm{Ra}_c`$ gives $`0`$, $`1.1\,\mathrm{Ra}_c`$ gives $`+0.5955`$ (the linear formula gives $`0.610`$ at $`1.1`$).
- **Conversion** to free-fall time: $`\sigma_{\rm ff}=\sigma/\sqrt{\mathrm{Ra}\Pr}`$ (because $`\kappa/(U d_0)=1/\sqrt{\mathrm{Ra}\Pr}`$).
- **Other boundary conditions** (not re-derived; **source**: Scholarpedia, "Rayleigh-Bénard convection"; Chandrasekhar 1961 gives the rounded 1707.8, 1100.7, 657.5): two rigid plates $`\mathrm{Ra}_c=1707.762`$ at $`a_c=3.117`$; one rigid and one free plate $`1100.657`$ at $`a_c=2.682`$. Neither has a closed form.

**Finite box.** In a box of width $`W`$ with free-slip insulating side walls the allowed wavenumbers are $`a=m\pi/W`$, so the first mode to go unstable is at $`\mathrm{Ra}_c(W)=\min_m(\pi^2+a_m^2)^3/a_m^2`$ (**derived**). At the default $`160\times96`$ grid ($`W=5/3`$) that is $`m=1`$, $`a=1.885`$, $`\mathrm{Ra}=680.6`$, 3.5 percent above $`\mathrm{Ra}_c`$: the test must use the box formula, or a periodic box of width $`\lambda_c`$ (about $`272`$ cells at $`96`$ cells of depth).

**What the onset test measures.** With semi-Lagrangian advection the numerical diffusion is $`\nu_{\rm num}\le\tfrac12\lvert\mathbf u\rvert h`$ ([advection §3](advection.md#3-consistency-numerical-diffusion-and-von-neumann-analysis)); the perturbation velocity in the linear regime is arbitrarily small, and the base state $`1-z`$ is linear, which linear interpolation reproduces exactly. So advection does not shift the onset; the growth rate tests the discrete Laplacians, buoyancy coupling and projection, with an $`O(h^2)`$ error, which is the right quantity to gate on. The same algebra also shows why a threshold test cannot detect advective diffusion; the budgets of §3 can.

**Exact discrete MAC onset `Ra_c^h` (issue #26).** On the staggered MAC grid with free-slip walls and vertical buoyancy/advection averaging between cell centres and `w` faces, the sampled continuous normal modes are exact discrete eigenvectors with eigenvalues
```math
\tilde a^2=\frac{4}{h^2}\sin^2\frac{ah}{2},\qquad \tilde\pi^2=\frac{4}{h^2}\sin^2\frac{\pi h}{2},\qquad \tilde K^2=\tilde a^2+\tilde\pi^2,\qquad \mathrm{Ra}_c^h(a)=\frac{\tilde K^6}{\tilde a^2\cos^2(\pi h/2)}.
```
*Checked* (`test/check_convection.f90`, `40x24` box `W = 5/3`, `Pr = 0.7`): `Ra_c^h(24) = 681.4804`, `Ra_c^h(48) = 680.8452`, `Ra_c^h(96) = 680.6869`; nonlinear MAC solver growth rates match discrete theory within 2.4% (`sub: -0.5796 vs -0.5661`, `sup: +0.5264 vs +0.5393`), and bisected onset `Ra_bisect = 683.1309` matches `Ra_c^h(24)` within **`0.242%`** (`2.42e-3`).

**Oracle (onset).** Start from the eigenfunction ($`w`$ and $`\theta`$ above, amplitude $`10^{-6}`$), integrate, and fit $`\ln\max\lvert w\rvert`$ over the window where it is linear. (a) $`\sigma_{\rm measured}`$ against the discrete formula at $`\mathrm{Ra}=0.9,1.1\,\mathrm{Ra}_c^h`$ (sign must be right; magnitude within 5 percent). (b) Bisecting on $`\mathrm{Ra}`$ for $`\sigma=0`$ reproduces $`\mathrm{Ra}_c^h`$ within 0.5 percent (with continuum $`\mathrm{Ra}_c(W)`$ reported alongside).

## 2. Nonlinear regime: numerical diffusion shows up here

Advective diffusion is proportional to the velocity, so it appears once the flow is vigorous. If numerical diffusion acts as an added Laplacian ($`\nu_n=\kappa_n`$ for the semi-Lagrangian scheme, which advects $`\mathbf u`$ and $`T`$ identically), the system behaves as one with $`\nu'=\nu+\nu_n`$, $`\kappa'=\kappa+\kappa_n`$, i.e.

```math
\mathrm{Ra}_{\rm eff}=\mathrm{Ra}\,\frac{\nu\kappa}{\nu'\kappa'}=\frac{\mathrm{Ra}}{(1+\nu_n/\nu)(1+\kappa_n/\kappa)}\qquad(\textbf{derived};\ \text{assumes a constant isotropic }\nu_n).
```

With the bound $`\nu_n\lesssim\tfrac12u_{\rm rms}h`$: at $`\mathrm{Ra}=10^6`$, $`\Pr=0.7`$ ($`\nu=8.4\times10^{-4}`$, $`\kappa=1.2\times10^{-3}`$), $`96`$ cells, $`u_{\rm rms}\approx0.3`$ (free-fall units, assumed), $`\nu_n\le1.6\times10^{-3}`$ and $`\mathrm{Ra}_{\rm eff}\ge\mathrm{Ra}/6.7`$. The bilinear scheme therefore cannot honour a requested $`\mathrm{Ra}=10^6`$ at that resolution; the MacCormack scheme (order 2) reduces it, but the amount is **to be measured**, not assumed. Conclusion for the plan: the wave 4 exit criterion must report the effective numerical diffusion (from the budgets below) next to every $`\mathrm{Nu}`$ it quotes.

## 3. Exact budgets (the internal consistency gate)

With $`\langle\cdot\rangle`$ the average over the domain (unit depth) and a statistically steady state, free-slip or no-slip walls, fixed $`T`$ top and bottom:

```math
\langle wT\rangle=\langle w\theta\rangle=\frac{\mathrm{Nu}-1}{\sqrt{\mathrm{Ra}\Pr}},\qquad \nu\langle\lvert\nabla\mathbf u\rvert^2\rangle=\langle w\theta\rangle,\qquad \langle\lvert\nabla T\rvert^2\rangle=\mathrm{Nu},\qquad\langle\lvert\nabla\theta\rvert^2\rangle=\mathrm{Nu}-1,
```

with $`\theta=T-(1-z)`$.

*Derivation.* Horizontally averaging the temperature equation, $`F=\langle wT\rangle_h-\kappa\,\partial_z\langle T\rangle_h`$ is independent of $`z`$; at a wall $`w=0`$, so $`F=-\kappa\,\partial_z\langle T\rangle_h=\kappa\,\mathrm{Nu}`$ (definition of $`\mathrm{Nu}`$, conduction alone giving $`\kappa`$). Averaging $`F`$ over $`z`$ and using $`\langle\partial_zT\rangle=-1`$ (fixed end values) gives $`\langle wT\rangle+\kappa=\kappa\,\mathrm{Nu}`$, the first identity ($`\langle wT\rangle=\langle w\theta\rangle`$ because continuity with impermeable or periodic side walls gives zero horizontal mean vertical velocity $`\langle w\rangle_h(z)=0`$ at every height $`z`$; on the MAC grid this holds to the projection divergence tolerance, so the bulk-flux Nusselt estimate inherits the wave 2 divergence gate). Multiplying the momentum equation by $`\mathbf u`$ and averaging: the kinetic energy is steady, the pressure and advective terms vanish for a divergence-free field with impermeable walls, and the viscous boundary terms vanish for no-slip or free-slip walls, leaving $`\langle wT\rangle=\nu\langle\lvert\nabla\mathbf u\rvert^2\rangle`$. Multiplying the temperature equation by $`T`$ and averaging: $`0=-\kappa\langle\lvert\nabla T\rvert^2\rangle+\kappa\,[\langle T\partial_zT\rangle_h]_{z=0}^{z=1}`$, and the bracket is $`0-1\cdot(-\mathrm{Nu})=\mathrm{Nu}`$. The last follows from $`\lvert\nabla T\rvert^2=1-2\partial_z\theta+\lvert\nabla\theta\rvert^2`$ and $`\langle\partial_z\theta\rangle=0`$. These are the exact relations of Shraiman and Siggia (1990) (**source**: Phys. Rev. A 42, 3650, found only as summarized in the literature: the viscous relation $`\varepsilon_u=\nu^3(\mathrm{Nu}-1)\mathrm{Ra}/(d^4\Pr^2)`$ becomes the second identity above in free-fall units, since $`(\Pr/\mathrm{Ra})^{3/2}\mathrm{Ra}/\Pr^2=1/\sqrt{\mathrm{Ra}\Pr}`$; the paper itself was not re-read). The derivation above is the check. **The discrete versions are diagnostics, not identities.**

Three independent Nusselt estimates follow: from the wall gradient, from the bulk flux $`1+\sqrt{\mathrm{Ra}\Pr}\langle w\theta\rangle`$, and from the thermal dissipation $`\langle\lvert\nabla T\rvert^2\rangle`$. In the discrete scheme numerical dissipation removes variance in the advection step, so the estimates separate; their disagreement is a *measurement of the numerical diffusion* that needs no reference dataset. The momentum budget gives the same for viscous dissipation.

**Oracle:** after the flow is statistically steady, the three $`\mathrm{Nu}`$ estimates agree within **T** 10 percent at the shipped resolution; their spread is printed in the run summary. For a given $`\mathrm{Ra},\Pr`$ the spread must shrink on refinement.

## 4. Nusselt number against the literature

Near onset: $`\mathrm{Nu}-1\approx2\,(\mathrm{Ra}/\mathrm{Ra}_c-1)`$ for free-slip rolls (Lorenz three-mode truncation gives $`\mathrm{Nu}=3-2/r`$ with $`r=\mathrm{Ra}/\mathrm{Ra}_c`$. **Source** for the linear rise of $`\mathrm{Nu}-1`$ with $`\mathrm{Ra}-\mathrm{Ra}_c`$: Malkus and Veronis, J. Fluid Mech. 4, 225 (1958), abstract level only; the slope $`2`$ is **to verify**). It is a first-order small-$`\epsilon`$ statement; a numerical check at $`r=1.05`$ to $`1.2`$ with tolerance **T** 20 percent is the useful gate.

Far from onset the 2D $`\mathrm{Nu}(\mathrm{Ra})`$ at $`\Pr\approx1`$ depends on the roll state (one pair of rolls, several, or time dependence) and on the aspect ratio, so scatter between published 2D datasets exceeds a few percent. The current wave 4 exit criterion ("agrees with a cited published 2D dataset within a stated tolerance") is therefore only well-posed if the dataset, aspect ratio, boundary conditions, $`\Pr`$ and roll count are all pinned. Recommendation: pin one dataset and state its configuration, or demote the comparison to informational and gate on §1 and §3 instead (the issue is [#12](https://github.com/pueo-labs/swirltran/issues/12) for the preset; wave 4 itself has no issue yet).

## 5. Resolution rule

The thermal boundary layer has thickness $`\delta\approx1/(2\,\mathrm{Nu})`$; it must hold at least about 3 cells ($`\delta/h\ge3`$), a customary criterion (**to verify** reference). At $`96`$ cells depth that allows $`\mathrm{Nu}\lesssim16`$. Resolution is reported as $`\delta/h`$ with $`\mathrm{Nu}`$.

## 6. Fortran form and GPU fit

The kernels are those of [advection](advection.md), [diffusion](diffusion-and-forcing.md) and [pressure](pressure.md); the new pieces are the buoyancy add (one pointwise kernel), the Dirichlet boundary rows, and the diagnostics: $`\mathrm{Nu}`$, kinetic energy, and the three budget terms, each a single-pass reduction accumulated in `real64`. Reductions are written as `sum`/`maxval` over a contiguous array in a fixed order; on GPU their summation order differs and the budget values are compared at **T**-class, not bitwise ([benchmark](benchmark.md)).

## 7. Oracles collected

| Test | Class, tolerance |
|---|---|
| neutral curve and $`\mathrm{Ra}_c`$ formula (unit test of the formula itself) | **R**: $`\le10^{-12}`$ relative, *checked* |
| growth rate vs formula at $`0.9`$, $`1.1`$ times $`\mathrm{Ra}_c^{\rm box}`$ | sign exact; **D**, then **T** 5 percent |
| box onset bisection | **T** 2 percent |
| stratified layer: oscillation at $`N`$ ([diffusion and forcing §3](diffusion-and-forcing.md#3-buoyancy-and-the-boussinesq-equations)) | **R** for the two-variable update; **D** on the grid |
| three $`\mathrm{Nu}`$ estimates and the dissipation budgets | **T** 10 percent, spread must shrink on refinement |
| near-onset $`\mathrm{Nu}-1\approx2\epsilon`$ | **T** 20 percent at $`r\in[1.05,1.2]`$ (**to verify** slope) |
| heat budget: with insulating walls and a uniform source $`Q`$, $`d\langle T\rangle/dt=Q`$ | the stencil telescopes, but semi-Lagrangian advection does not conserve $`\sum T`$: tolerance from the measured drift of [advection §5](advection.md#5-conservation); **R** would require a conservative transport scheme |
