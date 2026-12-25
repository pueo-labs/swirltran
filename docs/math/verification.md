# Verification and limits

The [oblique Alfven test](oblique-wave.md) measures transport on four grids and includes a divergence-free negative control.

## Frozen volume and local rotation

[The Act XIV tests](ring-view.md) compare signed displacements in the rendered RGB image with a pinhole prediction at three depths. They check an off-axis point on the fixed plane, exact recentering and equality after the next solver step. Three linear velocity fields have the same curl and different rotation excess. These tests check projection and scalar mapping. They cannot establish a vortex reconnection event or a viewer's ability to judge depth.

## MAC grid reflection

[Manufactured solutions](https://www.sandia.gov/research/publications/details/code-verification-by-the-method-of-manufactured-solutions-2000-06-01/)
can catch errors shared by several implementations. In `check_operators`, sample

$$u=0.7\sin(\pi x)+0.4\sin(2\pi y),\quad v=0.9\sin(3\pi x)+0.2\sin(4\pi y)$$

on their respective faces of a periodic 2 by 1 domain. The 64 by 32
and 32 by 64 grids both have square cells of width 1/32. The coordinate swap
has determinant -1. Divergence and pressure transpose as scalars, the face
families exchange, and signed corner curl reverses sign. Periodic seams
duplicate faces. There is no solid wall flux to compare here.

For each differentiated sinusoid of amplitude A and wavenumber k the
staggered difference replaces k with $K(k)=2\sin(kh/2)/h$. Taylor's theorem
bounds the pointwise derivative error by $|A|k^3h^2/24$. The test sums those
bounds and adds 0.00002 for single precision. The zero-mean solution of
$DGp=Du$ is exactly $-0.7\cos(\pi x)/K(\pi)-0.2\cos(4\pi y)/K(4\pi)$
on this discrete grid. This tighter check isolates Poisson and gauge errors.
Keeping components unswapped must exceed ten times the divergence tolerance.

## Rotating shallow water

The [Sadourny C-grid](https://journals.ametsoc.org/view/journals/atsc/32/4/1520-0469_1975_032_0680_tdofdm_2_0_co_2.xml)
uses an energy-conserving spatial operator. RK4 can introduce temporal
energy error. This formulation has no potential-enstrophy conservation
guarantee. Use it for smooth, fully wet periodic flows with depths above
0.0001 in model units throughout the stages. A positive reference depth
alone cannot guarantee that condition.

Every RK4 continuity stage sums to zero by periodic face cancellation.
With cell area $A=\Delta x^2$, the final safeguard adds

$$V_{repair}=A\sum_{ij}\max(0,10^{-4}-h^*_{ij}).$$

In `swe_diagnostics`, `mass` denotes volume at unit density. The `floor`
component records the last raw minimum, affected cell count, added volume
and cumulative volume since initialization. Before the first step these
entries are zero. For unforced steps compare the volume change with the
sum of repairs. Interactive injections are independent external sources.
The separate corner-depth denominator guard changes momentum, not the
continuity budget. A repaired run fails the summary gate. The floor cannot
model shoreline motion. Genuine wetting and drying shoreline inundation is
implemented separately in `swirltran_shoreline.f90` (Wave 35, `check_shoreline`),
using [Audusse et al. (2004) hydrostatic reconstruction](https://publications.imp.fu-berlin.de/478/)
with non-negative depth preservation (`h >= 0`), emerging-island lake-at-rest
exactness (`1.11e-16`), Ritter (1892) dry-bed convergence, and Thacker (1981)
2D parabolic shoreline oscillation.

`check_swe` exercises uniform depths on either side of the threshold,
a two-cell deficit at non-unit area and a traveling wave of mean depth
0.00013. At fixed grid and final time it compares 4, 8 and 16 steps using
the base-two log of successive maximum-norm differences. The expected
temporal order is four within 0.25 when no repairs occur.

`geo_imbalance` is the largest absolute face component of
$f\hat z\times\mathbf u+g\nabla(h+b)$ in acceleration units. Interpolate
the transverse velocity from its four neighboring faces. A sinusoidal
bed with constant depth admits a discrete geostrophic current with the
half-cell averaging factor $\cos(k\Delta x/2)$ included. Both current
directions, rest and a stationary slope are tested. Advection, viscosity
and local tendencies are excluded from this balance diagnostic.

## Planetary wave transport

[Williamson et al. (1992), case 6](https://doi.org/10.1016/S0021-9991(05)80016-6)
uses the Rossby-Haurwitz wave as an initial condition. As
[St-Cyr et al. explain](https://www.image.ucar.edu/staff/amik/manuscripts/st-cyr_MWR.pdf),
the analytic traveling wave solves the nondivergent barotropic vorticity
equation. In default viewer mode (`swirltran earth`) the wave is prescribed;
true global prognostic 1-layer and 2-layer baroclinic spherical shallow-water
evolution is implemented separately in `swirltran_sphere_swe.f90` (Waves 48
and 51, `--prognostic galewsky|baroclinic|williamson2|williamson5|williamson6`)
and verified independently in `check_sphere_swe`. Storms, clouds and disaster
effects remain illustrative overlays and are excluded from the analytic test.

Let $\lambda$ be longitude, $\phi$ latitude, $a$ the sphere radius,
$\zeta$ the vertical component of relative vorticity and
$f=2\Omega\sin\phi$. Parcel conservation of absolute vorticity gives

$$R=\partial_t\zeta+\frac{u}{a\cos\phi}\partial_\lambda\zeta
+\frac{v}{a}(\partial_\phi\zeta+2\Omega\cos\phi)=0.$$

`check_earth` samples the wind and vorticity functions independently.
It uses centered differences of angular step h and time step
$h/\Omega$, with the planetary derivative evaluated analytically.
The maximum over 16 longitudes, nine latitudes from 80 S to 80 N and
three times (0, 12 and 24 hours) tests the metric factors and phase
motion together. Coordinate singularities at the poles are excluded.

| h (radians) | Max absolute R (1/s squared) |
|---:|---:|
| 0.0100 | 5.320e-13 |
| 0.0050 | 1.330e-13 |
| 0.0025 | 3.325e-14 |

These Windows gfortran debug measurements give second order under both
refinements. Reversing only the instantaneous propagation direction gives
1.237e-9 at the finest spacing. The test requires order 2 within 0.05,
a finest residual under 1e-13 and at least a factor of 1000 separation
from that negative control. It measures differential consistency of this
analytic field. It gives no error bound on atmospheric predictions.

## Wave 46-52 solvers and scientific diagnostics

- **1-layer & 2-layer spherical SWE (`swirltran_sphere_swe`, `check_sphere_swe`):** Sadourny (1975) C-grid with 5-smooth zonal polar FFT filter and RK4; verified on Williamson-2 (`p = 2.04`, `dM/M = 0`), Williamson-5, Williamson-6, Galewsky (2004) barotropic jet, 2-layer exact discrete thermal-wind balance (`max|v| = 1.08e-12 m/s`, `dE/E = 2.17e-16`), and Phillips (1954) subcritical-vs-supercritical baroclinic cyclogenesis (`APE -> EKE`).
- **2D WENO5-Z/SSP-RK3 (`swirltran_euler`, `check_euler`):** 5th-order WENO5-Z + GLF + SSP-RK3 verified on Shu (1998) isentropic vortex (`p = 4.37`) and Shu-Osher (1989) Mach-3 shock-entropy wave interaction (6 post-shock acoustic peaks preserved without oscillations).
- **True 3D Compressible Euler (`swirltran_euler3d`, `check_euler3d`):** 5-variable MUSCL-minmod + Hu-Adams-Shu positivity + Toro 3D HLLC + SSP-RK2 verified on 3D Sod X/Y/Z axis-permutation symmetry (`|X-Y| = 0`, `|X-Z| = 6.66e-16`), 3D Sedov-Taylor `t^(2/5)` blast (`oct_sym = 4.22e-15`, `dM/M = 6.66e-16`, `dE/E = 2.21e-16`), and 3D periodic vortex conservation.
- **3D Smagorinsky LES & Q-Criterion (`swirltran_3d`, `check_3d`):** Verified eddy viscosity activation and Hunt-Wray-Moin `Q = 0.5*(||Omega||^2 - ||S||^2)` vortex-core detection.
- **Helmholtz-Hodge & Snapshot POD (`swirltran_analysis`, `check_analysis`):** Verified exact L2 orthogonality (`7.36e-17`) of rotational/divergent components via 5-smooth FFT and exact orthonormal spatial EOF modes (`|<EOF1,EOF2>| = 4.49e-16`) via Jacobi eigendecomposition.

## Wave 65 observed-order suite and 3D Euler linear waves (Issue #120)

- **Tightened 3D Sod gate (`test/check_euler3d.f90`):** Tightened the 48-cell 3D Sod density L1 bound from `< 0.03` to `< 0.017` (measured `1.09e-2`) and added a 1st-order (`lim_theta = 0`) negative control that must exceed `0.020`.
- **3D Euler oblique linear waves (`test/check_euler3d.f90`):** Advances small-amplitude (`1e-4`) oblique entropy and right/left-going acoustic waves along `(1, 1, 1)` on `8^3`, `16^3`, and `32^3` periodic grids:
  - Oblique entropy wave: `L1(16) = 9.74e-6`, `L1(32) = 3.79e-6`, ratio `0.389` (second-order minmod-limited slope).
  - Oblique right/left sound waves: `L1(32) = 4.19e-6`, ratio `0.416`, opposite-going symmetry `|R - L| / R = 4.39e-13`.
  - Negative control: 1st-order (`lim_theta = 0`) gives ratio `0.646` (`> 0.52`), separating second-order reconstruction from 1st-order Godunov.
  - `real32` benchmark kernel (`euler3d_bench_step_sp`): oblique entropy wave amplitude `1e-3`, `L1(32) = 3.80e-5`, ratio `0.393`.
- **Unified multi-solver order table (`src/core/swirltran_order.f90`, Suite #50 `test/check_order.f90`, `swirltran verify order [<family|all>] [--json]`):** Measures observed spatial or temporal refinement ratio `r` and order `p = -log2(r)` across 18 registered solver families (`mac` `p=2.00`, `swe` `p=4.04`, `vorticity` `p=1.96`, `particles` `p=2.00`, `euler2d_muscl` `p=2.13`, `euler2d_weno5` `p=4.04`, `euler3d` `p=1.36` minmod-limited, `mhd2d` `p=1.90`, `mhd3d` `p=0.97` honest 1st-order Godunov HLLE, `lbm2d` `p=2.10`, `sphere_swe` `p=2.02`, `gyre` `p=1.93`, `advect` `p=2.03`, `pressure` `p=2.00`, `convect` `p=2.01`, `shoreline` `p=2.31`, `lbm3d` `p=2.02`, and `sphere_swe2` `p=4.07`) plus `noise_floor_check_dp` symmetry receipts. All 18 families run in `1.18 s` (release) and pass on GCC 16 (`strict`/`debug`/`release`) and Flang 22.
