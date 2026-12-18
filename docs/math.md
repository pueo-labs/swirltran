# The mathematics of swirltran

The [roadmap](../ROADMAP.md) links the solvers and their validation history. The notes below cover discrete operators, boundary conditions, stability, consistency and test oracles. See [verification and limits](math/verification.md) for the rectangular MAC reflection and the shallow-water budget.

| File | Content |
|---|---|
| [ring view](math/ring-view.md) | off-axis projection, motion parallax, rotation versus strain, dye and opacity, measurements at terminal resolution |
| [operators](math/operators.md) | grid, exact discrete operators, boundary conditions, the projection theorem, time splitting |
| [pressure](math/pressure.md) | the Poisson problem: exact transform solve, own FFT, Jacobi, red-black SOR, multigrid, with measured rates and a recommendation |
| [advection](math/advection.md) | semi-Lagrangian advection, its modified equation and von Neumann analysis, MacCormack and its limiter |
| [diffusion and forcing](math/diffusion-and-forcing.md) | diffusion, vorticity confinement, buoyancy and stratification |
| [convection](math/convection.md) | Boussinesq convection: onset from linear theory, exact budgets, Nusselt number |
| [obstacles and vorticity](math/obstacles-and-vorticity.md) | the cylinder mask (Kármán street) and barotropic vorticity with the Arakawa Jacobian |
| [weather and lattice Boltzmann](math/weather-and-lbm.md) | moisture and clouds (wave 5), D2Q9 lattice Boltzmann (wave 6) |
| [display](math/display.md) | random source, colour pipeline and LUT, half-block packing, persistence |
| [benchmark](math/benchmark.md) | MCUPS, the bytes-moved model, drift, determinism, coarray split, GPU fit |
| [checks](math/checks/README.md) | the Fortran programs behind every number marked *checked*, with build lines and reference vectors |

## Rules every kernel obeys

- Only the language's own intrinsics (`sqrt`, `exp`, `log`, `sin`, `cos`, `matmul`, `sum`, `maxval`, bit functions). Options that substitute a library are off on every benchmark row: gfortran's `-fexternal-blas` and GCC 16's `-fexternal-blas64` ("generate calls to BLAS functions for some matrix operations like MATMUL", **source**: [gfortran manual](https://gcc.gnu.org/onlinedocs/gfortran/Code-Gen-Options.html)), and nvfortran's `use cutensorex`, which maps `matmul` to cuTENSOR (**source**: NVIDIA technical blog; the module is a source-level `use`, so it is simply never written).
- Two real kinds, chosen once in one module: `real32` for the display run and `real64` for the reference. Every oracle runs in `real64`. Global diagnostics (energy, budgets, norms) accumulate in `real64` whichever kind the state uses.
- Procedures called inside `do concurrent` are `pure`. Loops write each output once and never read an array they write in the same loop; every stencil kernel has a distinct output array.

## Notation (defined once)

| Symbol | Meaning |
|---|---|
| $`n_x,n_y`$; $`h`$ | cells in $`x`$ and $`y`$; cell width (square cells) |
| $`(i,j)`$; $`x_i=(i-\tfrac12)h,\;y_j=(j-\tfrac12)h`$ | cell indices and cell-centre coordinates, $`1\le i\le n_x`$, $`1\le j\le n_y`$ |
| $`p_{i,j},\,T_{i,j},\,q_{i,j},\,\zeta_{i,j}`$ | cell-centred scalars |
| $`u_{i,j}`$ at $`(ih,\,y_j)`$; $`v_{i,j}`$ at $`(x_i,\,jh)`$ | face velocities (right face of cell $`i`$; top face of cell $`j`$); $`0\le i\le n_x`$, $`0\le j\le n_y`$ |
| $`\Delta t`$; $`\mathbf u=(u,v)`$ | time step; velocity |
| $`D,\;G,\;L=DG`$ | divergence, gradient, pressure Laplacian ([operators](math/operators.md)) |
| $`\mathbf 1`$ | the constant field; $`\langle a,b\rangle=h^2\sum ab`$ over the cells (or over the interior faces) |
| $`\lVert a\rVert_2,\;\lVert a\rVert_\infty`$ | discrete $`\ell^2`$ norm $`(\sum a^2)^{1/2}`$ and max norm; relative errors divide by the same norm of the reference |
| $`\epsilon_{\rm m}`$ | machine epsilon of the kind: $`1.19\times10^{-7}`$ (`real32`), $`2.22\times10^{-16}`$ (`real64`) |
| $`\nu,\kappa,\Pr=\nu/\kappa,\;\mathrm{Ra}`$ | viscosity, diffusivity, Prandtl and Rayleigh numbers |
| $`d=D_c\Delta t/h^2`$ | diffusion number for diffusivity $`D_c`$ |
| $`\alpha`$ | fractional part of the semi-Lagrangian displacement in cells |

## Tags and tolerance classes

- **checked**: reproduced numerically here by a program in [checks](math/checks/README.md) (gfortran 16.2, `-std=f2018`, one run unless stated; random right-hand sides, so digits vary slightly between runs); **source**: read in the cited primary source; **derived**: derived here, with the derivation shown; **to verify**: not yet confirmed.
- Tolerance classes. **R**: round-off, a stated multiple of $`\epsilon_{\rm m}`$ times the natural scale. **D**: discretization, an observed convergence order within 0.25 of the formal order. **T**: a starting target measured once, then frozen at 1.5 times the measured value in the wave that ships the kernel; a T number is never a claim about physics.

## Kernel order

| # | Kernel | Wave | Issue | Needs |
|---|---|---|---|---|
| K1 | random source ([display](math/display.md)) | 1 | [#5](https://github.com/pueo-labs/swirltran/issues/5) (also [#12](https://github.com/pueo-labs/swirltran/issues/12) scene generator) | none |
| K2 | OKLab colour pipeline and 256-entry LUT | 0, 1 | [#9](https://github.com/pueo-labs/swirltran/issues/9) | none |
| K3 | half-block packing, persistence | 1 | [#5](https://github.com/pueo-labs/swirltran/issues/5) | K2 |
| K4 | divergence, gradient, masks ([operators](math/operators.md)) | 2 | [#7](https://github.com/pueo-labs/swirltran/issues/7) | none |
| K5 | semi-Lagrangian advection, MacCormack | 2 | [#7](https://github.com/pueo-labs/swirltran/issues/7) | K4 |
| K6 | pressure: exact transform, red-black SOR, weighted Jacobi | 2 | [#7](https://github.com/pueo-labs/swirltran/issues/7) | K4 |
| K7 | vorticity confinement | 2 | [#7](https://github.com/pueo-labs/swirltran/issues/7) | K4, K5 |
| K8 | diffusion (explicit; implicit by transform) | 2, 4 | [#7](https://github.com/pueo-labs/swirltran/issues/7), Wave 4 (`check_convection`) | K6 |
| K9 | benchmark metrics, bytes model, drift | 3 | [#8](https://github.com/pueo-labs/swirltran/issues/8), [#14](https://github.com/pueo-labs/swirltran/issues/14) | all |
| K6b | own 5-smooth FFT-DCT, multigrid | 3, 31 | [#7](https://github.com/pueo-labs/swirltran/issues/7), [#8](https://github.com/pueo-labs/swirltran/issues/8) (`check_fft`) | K6 |
| K10 | Boussinesq buoyancy and temperature | 4 | [#12](https://github.com/pueo-labs/swirltran/issues/12) (`thermal`, `check_convection`) | K5, K6, K8 |
| K11 | moisture and clouds | 5 | `check_moist` (Bolton 1980, Kessler 1969) | K10 |
| K12 | D2Q9 + D2Q5 lattice Boltzmann | 6 | `check_lbm` (Guo 2002 forcing, AA-LBM) | K9, K10 |
| K13 | cylinder mask (Kármán) | 7 | [#12](https://github.com/pueo-labs/swirltran/issues/12) (`karman`) | K6b |
| K14 | barotropic vorticity, Arakawa Jacobian | 7 | [#12](https://github.com/pueo-labs/swirltran/issues/12) (`cyclone`) | K6b |
| K15 | coarray split | 7 | [#10](https://github.com/pueo-labs/swirltran/issues/10) | K5, K6 |
| K16 | stratified double-shear Kelvin-Helmholtz (`swirltran_kh`) & Fujiwhara merger | 13 | Miles-Howard `Ri_c=1/4`, MZM `d/R0=3.3` | K5, K6 |
| K17 | rotating shallow-water & tsunami shoaling (`swirltran_swe`, Sadourny C-grid) | 14, 16 | Poincare dispersion, Green's Law `H^(-1/4)` | K4 |
| K18 | Stommel/Munk ocean double-gyre (`swirltran_gyre`) & RK2 particles (`swirltran_particles`) | 19 | Stommel (1948) exact WBC, RK2 `p=2.00` | K14 |
| K19 | Boussinesq Rayleigh-Taylor plumes (`swirltran_rt`) | 21 | Chandrasekhar (1961) viscous growth | K5, K6, K8 |
| K20 | Jovian Rhines banded zonal jets & Marcus Great Red Spot (`swirltran_jupiter`) | 22 | Biharmonic damping, Rossby phase, Rhines (1975) jets | K14 |
| K21 | Prescribed spherical flow and geographic data display (`swirltran_earth`) | 24 to 27 | [Absolute vorticity transport and coverage](math/verification.md) | K2, K3 |
| K21a | Two-phase Cahn-Hilliard + Boussinesq Lava Lamp (`swirltran_lava`) | 33 | Wax mass conservation, `div_sf <= 1e-5` (`check_lava`) | K5, K6 |
| K21b | 3D D3Q19 AA-LBM + Smagorinsky LES + Q-criterion raymarching (`swirltran_3d`) | 34, 47 | 3D Poiseuille `3.67e-3`, shear `nu`, rotation excess and signed eye motion (`check_3d`) | K9, K12 |
| K21c | Audusse (2004) Hydrostatic-Reconstruction wetting/drying shoreline (`swirltran_shoreline`) | 35 | Lake-at-rest `1.11e-16`, Ritter, Thacker (`check_shoreline`) | K17 |
| K21d | 2D compressible Euler MUSCL-HLLC & 5th-order WENO5-Z/SSP-RK3 (`swirltran_euler`) | 40, 47 | Sod, Shu vortex (`p=4.37`), Sedov, Bow Shock, Shu-Osher (`check_euler`) | K2, K9 |
| K22 | 2.5D compressible ideal/resistive MHD with staggered Constrained Transport (`swirltran_mhd`) | 43 | Toth (2000) Alfven (`p=1.76`), Brio-Wu (1988), Orszag-Tang, Harris (`divB_rel < 1e-14`) | K2, K9 |
| K23 | 1-layer & 2-layer coupled baroclinic spherical Arakawa C-grid SWE (`swirltran_sphere_swe`) | 48, 51 | Williamson-2/5/6, Galewsky (2004), Phillips (1954) baroclinic cyclogenesis (`check_sphere_swe`) | K6b, K21 |
| K24 | True 3D compressible Euler MUSCL-HLLC + SSP-RK2 & volumetric Schlieren (`swirltran_euler3d`) | 52 | 3D Sod X/Y/Z symmetry, 3D Sedov-Taylor `t^(2/5)` (`oct_sym=4.22e-15`), GPU bench (`check_euler3d`) | K2, K9 |
| K25 | 3D compressible ideal/resistive MHD with staggered Flux-CT (`swirltran_mhd3d`) | 58, 60 | Axis and [oblique Alfven](math/oblique-wave.md) waves, periodic Brio-Wu states, blast, flux rope (`div_rel < 1e-14`, `check_mhd3d`) | K22 |

## Numerical methods and scope

1. **Pressure.** The exact transform solve is the display-size default and the oracle for every other solver. It exists in two forms: explicit loops with a fixed summation order (the reference, bitwise repeatable on one build) and intrinsic `matmul` (a benchmark variant). Its cosine matrices and eigenvalues are built in `real64` and rounded: in `real32` that cuts the post-projection divergence 47-fold (**checked**: $`7.1\times10^{-5}`$ to $`1.5\times10^{-6}`$ relative to $`u_{\max}/h`$). The FFT-based solve introduced in wave 3 won in the original timing study from about $`256^2`$ cells (**checked**, unoptimized). Obstacles and large grids use geometric multigrid V(2,2) with red-black Gauss-Seidel (**checked**: factor about 0.08 per cycle, 3 cycles to $`10^{-4}`$), with tuned red-black SOR as its oracle. Plain Jacobi does not converge on a closed box and is only ever used damped. Details and numbers: [pressure](math/pressure.md).
2. **Advection.** Bilinear semi-Lagrangian is the baseline; the default is MacCormack with the stencil clamp. Observed orders on solid-body rotation: 1 and 2 respectively, with numbers ([advection](math/advection.md)).
3. **Time stepping depends on the solver.** The split MAC smoke step uses first-order Lie splitting. The fully wet shallow-water solver uses RK4 and has a [fourth-order temporal refinement check](math/verification.md).
4. **Kármán street.** The original feasibility criterion at display resolution was that the numerical viscosity $`\nu_{\rm num}=\nu_{\rm tot}-\nu`$ measured from the wave 2 Taylor-Green table must keep $`\mathrm{Re}_{\rm eff}=UD/(\nu+\nu_{\rm num})\ge70`$ at the target $`\mathrm{Re}=100`$, i.e. $`\nu_{\rm num}\le0.43\,\nu`$ (equivalently $`\nu_{\rm tot}\le1.43\,\nu`$). A derived bound says bilinear advection at 16 cells across the cylinder would fail it ([obstacles](math/obstacles-and-vorticity.md)).
5. **Cyclone.** In the non-divergent barotropic equation the constant Coriolis parameter $`f_0`$ drops out; only $`\beta=\partial_y f`$ acts. The preset is a barotropic vortex on a $`\beta`$-plane (beta drift), and is described as that.
6. **Random numbers.** xoshiro128\*\* held in 32-bit values inside `int64`, so no integer ever overflows; a stateless counter hash for per-cell noise inside `do concurrent`. Verified bit for bit against the authors' C reference ([display](math/display.md)).
7. **Geophysical lab.** Longitude is periodic on -180 to 180 and latitude runs from -90 to 90. The conservative remap uses equal longitude bins and d(sin lat). Bilinear interpolation is periodic in longitude and clamped in latitude. Any missing corner stays missing. Zonal means are unweighted along longitude. Meridional means and verification scores use cos(lat). ACC is the weighted anomaly correlation. Identical constants score 1. When both anomaly energies are at roundoff, ACC is 1. OLS needs at least three frames. Ensemble spread is the population RMS, dividing by the member count. A missing member stores missing values in the mean and the spread.
8. **Two-level winds.** The upper layer is 250 hPa and the lower layer is 850 hPa. Zonal shear is the mean of u_250 minus u_850. A non-finite sample, or a sample near the NODATA value -9999, becomes calm. Reduced gravity is g' = g (1 - rho_ratio). Heights are iterated and clamped to 1000 to 9000 m. The Lorenz index is EKE / (EKE + APE), a partition ratio. A zero energy sum stores 0. Potential vorticity RMS is the cell-center proxy (f + zeta) / h. The stepper advects C-grid PV.
9. **3D constrained transport.** Face fields sit at bxf(i,j,k) = Bx(i+1/2,j,k), byf at (i,j+1/2,k), and bzf at (i,j,k+1/2). Cell B is the average of the two faces. The discrete divergence is (bxf(i) - bxf(i-1)) / dx and the cyclic partners, with periodic wrap. `div_rel` is max|div| times min(dx,dy,dz) divided by max(1e-12, max|B|), and the bound is under 1e-14. Edge EMFs use the Balsara-Spicer average. When z-derivatives vanish, Ez reduces to the verified 2.5D stencil ez = 0.25 * (-fx7 - fx7(j+1) + fy6 + fy6(i+1)), with ey and ex the cyclic partners. The face update is bxf += dt * (-d(ez)/dy + d(ey)/dz), and the cyclic forms for the other faces. Hydrodynamic Godunov fluxes do not update B. After the face update, cell B is replaced by the face average and the energy is floored. A flux rope stores Bx and By as a discrete curl of a corner vector potential, so the initial divergence telescopes to zero, plus a z-invariant Bz.

## Verification log

What was computed (gfortran 16.2.0, `real64` unless noted; programs in [checks](math/checks/README.md)) and what it confirmed.

| Item | Result | Where used |
|---|---|---|
| operator adjointness, spectrum, projector identities | $`10^{-15}`$ to $`10^{-14}`$ | [operators §7](math/operators.md#7-oracles-and-tolerances) |
| exact solve, own FFT-DCT vs matmul-DCT | residual $`3`$ to $`5\times10^{-14}`$, agree to $`4\times10^{-14}`$ | [pressure §3](math/pressure.md) |
| `real32` projection, three basis choices | $`7.1\times10^{-5}`$, $`1.5\times10^{-6}`$, $`2.4\times10^{-7}`$ (two passes) | [pressure §3](math/pressure.md) |
| Jacobi, Gauss-Seidel, SOR, multigrid counts at $`128^2`$ and $`160\times96`$ | tables; SOR formula $`\omega`$ within $`0.005`$ of the scanned optimum; multigrid about $`0.08`$ per V(2,2) cycle | [pressure §4](math/pressure.md#4-iterative-solvers-analysed) |
| semi-Lagrangian $`\lvert g\rvert`$, variance growth, uniform-shift conservation | formula equals measurement to the digits printed | [advection §3, §5](math/advection.md) |
| rotation convergence, bilinear vs MacCormack | observed orders $`0.53\to0.80`$ and $`1.54\to1.98`$ | [advection §6](math/advection.md#6-observed-order-solid-body-rotation-of-a-gaussian) |
| FTCS threshold | growth $`\lvert1-8d\rvert`$ at $`d=0.24,0.26`$ | [diffusion §1](math/diffusion-and-forcing.md) |
| free-slip neutral curve and growth rates | $`657.5114`$ at $`a=2.22144`$ | [convection §1](math/convection.md) |
| Arakawa Jacobian conservation and order | three invariants to $`10^{-17}`$; order $`1.99`$ | [obstacles §2](math/obstacles-and-vorticity.md) |
| saturated-parcel lift, $`q_t`$ | $`0.058`$ K against the ODE; $`q_t`$ drift $`10^{-17}`$ | [weather §2](math/weather-and-lbm.md) |
| D2Q9 equilibrium moments, viscosity | $`10^{-16}`$; $`\nu`$ within $`0.5`$ to $`0.9`$ percent of $`(\tau-\tfrac12)/3`$ at $`64^2`$ | [weather §6](math/weather-and-lbm.md) |
| OKLab round trip, hand-written cube root | $`2.6\times10^{-7}`$; $`1.1\times10^{-16}`$ | [display §2](math/display.md) |
| xoshiro128\*\* against the C reference | 16 of 16 lines identical; $`\chi^2=249.9`$ (255 dof) | [display §1](math/display.md) |

Pitfalls the checks exposed: the slowest Jacobi mode is $`(k,l)=(1,0)`$ along the longer side, so $`\rho_J=\tfrac12(1+\cos\frac{\pi}{n_{\max}})`$ (using the $`(1,1)`$ mode mispredicts the SOR optimum); a uniform-shift bilinear gather conserves mass exactly, so the 45-degree total of $`1.343`$ quoted in an early version of the wave 2 issue cannot occur; the onset of convection is **not** shifted by semi-Lagrangian numerical diffusion, which scales with the velocity; the Strouhal law has two published two-term fits, and the Kármán acceptance has to be conditional on a measured $`\nu_{\rm eff}`$.

## Open items

Remaining hardware-dependent checks: whether `matmul` offloads without an external BLAS library on GPU Fortran toolchains (`nvfortran`, `ifx`).

## References

Read or numerically reproduced against primary sources: Stam, "Stable Fluids", SIGGRAPH 1999; Bridson and Müller-Fischer, *Fluid Simulation*, SIGGRAPH 2007 course notes (§3 advection, §5.1 confinement); Selle, Fedkiw, Kim, Liu and Rossignac, "An unconditionally stable MacCormack method", J. Sci. Comput. 35 (2008); Arakawa, J. Comput. Phys. 1, 119-143 (1966); Ottosson, "A perceptual color space for image processing" (Oklab), 23 Dec 2020 (updated 25 Jan 2021); CSS Color Module Level 4 (gamut mapping, JND); Blackman and Vigna, xoshiro128\*\* 1.1 reference implementation (public domain); Ghia, Ghia and Shin, "High-Re solutions for incompressible flow using the Navier-Stokes equations and a multigrid method", J. Comput. Phys. 48(3), 387-411 (1982); Sadourny, "The dynamics of finite-difference models of the shallow-water equations", J. Atmos. Sci. 32(4), 680-689 (1975); Miles, J. Fluid Mech. 10, 496-508 (1961) and Howard, J. Fluid Mech. 10, 509-512 (1961); Melander, Zabusky and McWilliams, "Symmetric vortex merger in two dimensions", J. Fluid Mech. 195, 303-340 (1988); Marshall and Palmer, "The distribution of raindrops with size", J. Meteor. 5, 165-166 (1948).

Bibliographic details confirmed against primary catalogues/monographs: Chandrasekhar, *Hydrodynamic and Hydromagnetic Stability*, Oxford Univ. Press (1961) (`Ra_c = 1707.762` rigid-rigid, `27 pi^4/4 = 657.511` free-free); Courant, Isaacson and Rees, "On the solution of nonlinear hyperbolic differential equations by finite differences", Comm. Pure Appl. Math. 5, 243-255 (1952); Young, "Iterative Methods for Solving Partial Difference Equations of Elliptic Type", Ph.D. thesis, Harvard (1950) and Trans. AMS 76, 92-111 (1954); Bolton, "The computation of equivalent potential temperature", Mon. Wea. Rev. 108(7), 1046-1053 (1980); Kessler, *On the Distribution and Continuity of Water Substance in Atmospheric Circulations*, Meteor. Monogr. 10(32), AMS (1969); Guo, Zheng and Shi, "Discrete lattice effects on the forcing term in the lattice Boltzmann method", Phys. Rev. E 65, 046308 (2002); Higham, "The accuracy of floating point summation", SIAM J. Sci. Comput. 14(4), 783-799 (1993); Makhoul, IEEE Trans. ASSP 28(1), 27-34 (1980); Lynch, Rice and Thomas, Numer. Math. 6, 185-199 (1964); Hockney, J. ACM 12(1), 95-113 (1965); Williamson and Brown, J. Fluids Struct. 12 (1998); Malkus and Veronis, J. Fluid Mech. 4, 225 (1958); Shraiman and Siggia, Phys. Rev. A 42, 3650 (1990); Brandt, Math. Comp. 31, 333-390 (1977); Briggs, Henson and McCormick, *A Multigrid Tutorial* (2nd ed., SIAM, 2000); McCalpin, IEEE TCCA Newsletter (1995, STREAM).

Waves 56-58 add the geophysical operators above, the two-level partition index, and the 3D edge EMF. The EMF average follows Balsara and Spicer, J. Comput. Phys. 149, 270-292 (1999).

Additional primary references for Waves 33-52 kernels: Bailey et al., "Accelerating Lattice Boltzmann Fluid Flow Simulations Using Graphics Processors", ICPP (2009, AA-LBM); Smagorinsky, Mon. Wea. Rev. 91(3), 99-164 (1963); Hunt, Wray and Moin, CTR-S88, 193-208 (1988, Q-criterion); Audusse, Bouchut, Bristeau, Klein and Perthame, SIAM J. Sci. Comput. 25(6), 2050-2065 (2004, hydrostatic reconstruction); Toro, Spruce and Speares, Shock Waves 4, 25-34 (1994, HLLC); Borges, Carmona, Costa and Don, J. Comput. Phys. 227(6), 3191-3211 (2008, WENO5-Z); Gottlieb, Shu and Tadmor, SIAM Rev. 43(1), 89-112 (2001, SSP-RK); Hu, Adams and Shu, J. Comput. Phys. 242, 169-180 (2013, positivity-preserving limiter); Sirovich, Q. Appl. Math. 45, 561-571 (1987, Snapshot POD); Evans and Hawley, Astrophys. J. 332, 659-677 (1988, Constrained Transport); Toth, J. Comput. Phys. 161(2), 605-652 (2000, Flux-CT MHD); Williamson et al., J. Comput. Phys. 102(1), 211-224 (1992, spherical SWE suite); Galewsky, Scott and Polvani, Tellus A 56(5), 429-440 (2004, barotropic jet); Phillips, Tellus 6(3), 273-286 (1954, 2-layer baroclinic cyclogenesis).
