# Verification and limits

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
model shoreline motion. A future wetting and drying method would need an
independent positivity and lake-at-rest study, for example using
[hydrostatic reconstruction](https://publications.imp.fu-berlin.de/478/).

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
equation. Global shallow-water evolution is a different problem. In the
viewer the wave is prescribed. Storms, clouds and disaster effects are
illustrative overlays and are excluded from the analytic test.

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
