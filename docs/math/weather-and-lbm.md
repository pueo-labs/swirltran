# Moisture and clouds (wave 5); lattice Boltzmann (wave 6)

Notation: [math.md](../math.md#notation-defined-once). The moisture kernels extend the Boussinesq solver of [convection](convection.md); both here are optional waves and remain inside the roadmap's scope (wave 5: potential temperature, vapour and cloud water, saturation adjustment, surface evaporation, optional warm rain; no ensembles, assimilation or data products, which the research notes cut).

## 1. Moist thermodynamics

Constants (dimensional, SI): $`c_p=1004`$, $`R_d=287`$, $`R_v=461.5`$ $`\mathrm{J\,kg^{-1}\,K^{-1}}`$, $`L=2.5\times10^6`$ $`\mathrm{J\,kg^{-1}}`$, $`\varepsilon=R_d/R_v=0.622`$, $`p_0=10^5`$ Pa; Exner function $`\Pi=(p/p_0)^{R_d/c_p}`$ from a fixed hydrostatic base state $`\bar p(z)`$ (the Boussinesq/anelastic simplification: pressure perturbations do not feed back on the thermodynamics).

State: potential temperature $`\theta=T/\Pi`$, vapour $`q_v`$, cloud water $`q_c`$. Transport by the flow and the diffusion operators as for $`T`$; sources only from condensation and optional rain:

```math
\frac{D\theta}{Dt}=\frac{L}{c_p\Pi}\,C,\qquad\frac{Dq_v}{Dt}=-C,\qquad\frac{Dq_c}{Dt}=C-A,
```

with $`C`$ the net condensation rate and $`A`$ an autoconversion sink (§4). Buoyancy uses the density temperature,

```math
b=g\,\frac{\theta_\rho-\theta_{\rho0}}{\theta_{\rho0}},\qquad\theta_\rho=\theta\,\big(1+(R_v/R_d-1)\,q_v-q_c\big),\qquad R_v/R_d-1=0.608,
```

(**derived** from the ideal gas law for the mixture: vapour lowers the density, liquid adds weight; with $`q_r`$ rain included when rain is on). The coefficient $`0.608`$ is rounded to $`0.61`$ in textbooks; use the computed value.

**Saturation vapour pressure.** Bolton's fit (Bolton, 1980, Mon. Weather Rev. 108; fit quality **to verify** against the paper), $`T`$ in kelvin:

```math
e_s(T)=611.2\,\exp\!\Big(\frac{17.67\,(T-273.15)}{T-29.65}\Big)\ \text{Pa},\qquad q_s=\frac{\varepsilon\,e_s}{p-(1-\varepsilon)\,e_s}\ \text{(specific humidity)},\quad r_s=\frac{\varepsilon e_s}{p-e_s}\ \text{(mixing ratio)}.
```

Using the mixing-ratio form $`r_s`$ for a field called $`q`$ is an $`O(q)`$, about $`1`$ percent inconsistency at $`q\sim10^{-2}`$; the kernel is written for one declared variable and the oracle uses the same one. $`de_s/dT=e_s\cdot17.67\cdot243.5/(T-273.15+243.5)^2`$ (the derivative of the exponent; $`243.5=273.15-29.65`$).

## 2. Saturation adjustment

After advection and mixing, $`(\theta^*,q_v^*,q_c^*)`$ may be supersaturated or contain cloud in subsaturated air. Find the phase change $`\delta`$ (positive = condensation) such that the final state is saturated if cloud remains:

```math
F(\delta)=q_v^*-\delta-q_s\!\Big(T^*+\tfrac{L}{c_p}\delta\Big)=0,\qquad\delta\ge-q_c^*.
```

Newton's method from $`\delta=0`$: with $`T^*=\theta^*\Pi`$ and $`q_s'=dq_s/dT`$,

```math
\delta\leftarrow\delta+\frac{q_v^*-\delta-q_s(T^*+\tfrac{L}{c_p}\delta)}{1+\tfrac{L}{c_p}\,q_s'(T^*+\tfrac{L}{c_p}\delta)},\qquad\text{then clamp }\delta\ge-q_c^*,
```

and update $`q_v=q_v^*-\delta`$, $`q_c=q_c^*+\delta`$, $`\theta=\theta^*+L\delta/(c_p\Pi)`$. The first step is the familiar $`\delta=(q_v^*-q_s)/(1+Lq_s'/c_p)`$. $`F`$ is monotone decreasing and smooth ($`F'\le-1`$), so Newton's method is well behaved; four iterations were used in the check and no convergence failure was seen (a fixed iteration count keeps the kernel branch-free, which `do concurrent` prefers).

**Exact conservation** (**derived**, algebra): $`q_t=q_v+q_c`$ is unchanged because $`\delta`$ is subtracted from one and added to the other; the liquid-water potential temperature $`\theta_l=\theta-\tfrac{L}{c_p\Pi}q_c`$ is unchanged because $`\Delta\theta=\tfrac{L}{c_p\Pi}\delta=\tfrac{L}{c_p\Pi}\Delta q_c`$. Both hold to round-off at any iteration count: convergence of the Newton iteration affects only whether the final state is exactly saturated, not conservation. *Checked*: $`q_t`$ drift $`-1.2\times10^{-17}`$ over $`4000`$ adjustment steps.

**Pseudo-adiabat oracle.** For a saturated parcel retaining its liquid and neglecting the liquid's heat capacity, $`c_p\,dT-\tfrac{R_dT}{p}dp=-L\,dr_s`$. With $`\partial r_s/\partial T=r_sL/(R_vT^2)`$ (Clausius-Clapeyron) and $`\partial r_s/\partial p\approx-r_s/p`$,

```math
\frac{dT}{dp}=\frac{R_dT+L\,r_s}{p\,\big(c_p+L^2r_s/(R_vT^2)\big)}\qquad(\textbf{derived}).
```

*Checked*: a saturated parcel started at $`900`$ hPa, $`290`$ K, lifted dry-then-adjusted in $`4000`$ steps of $`10`$ Pa to $`500`$ hPa gives $`T=265.877`$ K against $`265.819`$ K from RK4 integration of the ODE with the same $`e_s`$; maximum difference along the path $`0.058`$ K; liquid water at the top $`9.1\times10^{-3}`$ $`\mathrm{kg\,kg^{-1}}`$. The remaining difference is the splitting error of "lift, then adjust" and the simplified derivative used in Newton, not the kernel's conservation. **Oracle:** $`\max\lvert\Delta T\rvert\le0.2`$ K (**T**, from $`0.058`$ K) with $`10`$ Pa steps; the check tests the numerics against the same $`e_s`$ and does not validate the Bolton fit.

## 3. Water budget

```math
\frac{d}{dt}\int(q_v+q_c+q_r)\,dV=\int E\,dA-\int P\,dA,
```

with surface evaporation $`E`$ (bulk formula, optional) and surface precipitation $`P`$. The adjustment conserves $`q_t`$ locally; the budget drift therefore comes from the transport step and from clamping. Semi-Lagrangian transport changes $`\sum q`$ (no order claimed) for non-uniform flow ([advection §5](advection.md#5-conservation)), measured at $`10^{-3}`$ to $`10^{-2}`$ per solid-body turn on a coarse grid; the flux-form switch makes it round-off. Negative values from the limiter or interpolation are clamped to zero and the mass thereby created is accumulated and reported. **Oracle:** closed box, no $`E`$, no $`P`$: relative drift of $`\int q_t`$ per hour of simulated time reported (the roadmap's exit criterion) and bounded by **T** from the measured rate; with the flux-form switch on, $`\le10^{3}\epsilon_{\rm m}\cdot n`$ over the run (**R**).

## 4. Optional warm rain

Kessler-type autoconversion $`A=k_1\max(q_c-q_{c0},0)`$ with the commonly used constants $`k_1=10^{-3}\ \mathrm{s^{-1}}`$ and $`q_{c0}=10^{-3}`$ $`\mathrm{kg\,kg^{-1}}`$ (Kessler, 1969; as used in the cloud-model literature; constants **to verify** against the primary text if rain ships). Rain $`q_r`$ is removed at the lower boundary within one step (instant fallout) and counted in $`P`$; accretion, rain evaporation and sedimentation are out of scope for the roadmap's "optional warm rain" and are not planned. The oracle is the exact decay of $`q_c`$ above the threshold: $`q_c-q_{c0}`$ decays as $`e^{-k_1t}`$ at fixed other terms, integrated exactly by $`q_c\leftarrow q_{c0}+(q_c-q_{c0})e^{-k_1\Delta t}`$ (unconditionally stable; **R**).

## 5. Fortran form, precision, GPU

Per-cell, pure, branch-free: `pure elemental` functions for $`e_s`$, $`q_s`$, $`q_s'`$ and a fixed four-iteration Newton loop, called from `do concurrent`. `real32` is adequate for $`\theta`$ at the $`0.01`$ K level over $`300`$ K ($`\epsilon_{\rm m}\cdot300=3.6\times10^{-5}`$ K); the budget sums accumulate in `real64`. Pure pointwise kernels with transcendental functions (`exp`, `log`): compute-bound, the best GPU fit in the plan, but `exp` implementations differ between compilers at the last bits, so cross-compiler drift in $`\theta`$ is reported, not asserted to vanish ([benchmark](benchmark.md)).

## 6. D2Q9 lattice Boltzmann (wave 6)

**Model.** Nine discrete velocities $`\mathbf c_i`$ ($`0`$; four axis; four diagonal), weights $`w=\tfrac49,\tfrac19,\tfrac1{36}`$, units with $`\Delta x=\Delta t=1`$:

```math
f_i(\mathbf x+\mathbf c_i,t+1)=f_i(\mathbf x,t)-\frac{1}{\tau}\big(f_i-f_i^{\rm eq}\big),\qquad f_i^{\rm eq}=w_i\rho\Big[1+3\,\mathbf c_i\!\cdot\!\mathbf u+\tfrac92(\mathbf c_i\!\cdot\!\mathbf u)^2-\tfrac32\lvert\mathbf u\rvert^2\Big],
```

$`\rho=\sum f_i`$, $`\rho\mathbf u=\sum\mathbf c_if_i`$. The Chapman-Enskog expansion gives the Navier-Stokes equations at low Mach number with sound speed $`c_s^2=\tfrac13`$, pressure $`p=\rho/3`$ and

```math
\nu=\frac{\tau-\tfrac12}{3}\qquad(\textbf{source}\ \text{standard; checked below}).
```

*Checked*: the equilibrium reproduces $`\rho`$ and $`\rho\mathbf u`$ to $`2\times10^{-16}`$. Taylor-Green decay on a periodic $`64^2`$ grid, $`u_0=0.04`$, one e-fold: measured $`\nu/[(\tau-\tfrac12)/3]=1.0092`$ ($`\tau=0.55`$), $`1.0057`$ ($`0.8`$), $`1.0046`$ ($`1.2`$); mass drift $`\le4\times10^{-10}`$ over $`4096`$ cells and the net momentum $`\le1.3\times10^{-13}`$ (**R** conserved quantities).

**Stability and accuracy limits** (heuristics: **source** standard, unverified here): $`\tau\gt \tfrac12`$ always; BGK becomes inaccurate and unstable as $`\tau\to\tfrac12`$ (practical floor about $`0.505`$ to $`0.51`$); the lattice Mach number $`\mathrm{Ma}=u/c_s`$ must be small because the model is only weakly compressible with $`O(\mathrm{Ma}^2)`$ error, usually $`u\le0.1`$ ($`\mathrm{Ma}\approx0.17`$).

**Mapping the convection knobs** (**derived**). In lattice units take $`N_z`$ cells of depth and fix the free-fall velocity $`U=\sqrt{g\alpha_T\Delta T\,N_z}`$ at the Mach cap $`0.1`$. Then $`\nu=UN_z\sqrt{\Pr/\mathrm{Ra}}`$ and $`\kappa=UN_z/\sqrt{\mathrm{Ra}\Pr}`$, so $`\tau=3\nu+\tfrac12`$. For $`\Pr=0.7`$, $`\mathrm{Ra}=10^6`$: $`N_z=48`$ gives $`\nu=4.0\times10^{-3}`$ and $`\tau=0.512`$; $`N_z=96`$ gives $`\tau=0.524`$. At $`\tau=0.512`$ BGK is at its limit, so high $`\mathrm{Ra}`$ with few cells forces a different collision operator: a documented limit of the plan, not hidden.

**Temperature.** A D2Q5 distribution ($`w_0=\tfrac13`$, $`w_{1..4}=\tfrac16`$, $`c_s^2=\tfrac13`$) with $`\kappa=(\tau_T-\tfrac12)/3`$ (**to verify**), advected by the local $`\mathbf u`$; buoyancy enters as a body force by the Guo scheme (Guo, Zheng and Shi, 2002; **to verify** the exact form before implementation), $`F_i=(1-\tfrac1{2\tau})w_i[3(\mathbf c_i-\mathbf u)+9(\mathbf c_i\!\cdot\!\mathbf u)\mathbf c_i]\!\cdot\!\mathbf F`$ with $`\rho\mathbf u=\sum\mathbf c_if_i+\tfrac12\mathbf F`$.

**Boundaries.** Halfway bounce-back: wall midway between a fluid node and a solid node, $`f_{\bar i}(\mathbf x_f,t+1)=f_i^{*}(\mathbf x_f,t)`$ with $`\bar i`$ the opposite direction (second order for grid-aligned walls; **source** standard). Periodic by modular indices. Heat walls: anti-bounce-back (**to verify**).

**Layout and cost.** $`f`$ stored as `f(nx,ny,0:8)` so each direction is a contiguous plane; fused pull-streaming with collision reads nine values from shifted positions and writes nine: $`72`$ bytes per cell update in `real32` ($`144`$ in `real64`), about $`112`$ with the D2Q5 temperature. Memory-bound; the throughput ceiling is bandwidth over bytes ([benchmark](benchmark.md)). Pull form writes each output once, race-free in `do concurrent`.

**Oracles.**

| Test | Statement | Class, tolerance |
|---|---|---|
| equilibrium moments | $`\sum f^{\rm eq}=\rho`$, $`\sum\mathbf c f^{\rm eq}=\rho\mathbf u`$ | **R**: $`\le10^{3}\epsilon_{\rm m}`$, *checked* |
| conservation | $`\sum f`$ and $`\sum\mathbf cf`$ constant on a periodic grid | **R** |
| viscosity | Taylor-Green decay rate gives $`\nu=(\tau-\tfrac12)/3`$ | **D**: within $`1.5`$ percent at $`64^2`$ ($`0.5`$ to $`0.9`$ percent, *checked*); falls with refinement |
| Poiseuille | body-forced channel with bounce-back: parabolic profile; wall position at the half-link | **D** |
| convection onset | the same free-slip / box onset oracle as [convection §1](convection.md#1-linear-stability-the-onset-oracle) | **T**; both solvers within the same tolerance of the formula |
