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