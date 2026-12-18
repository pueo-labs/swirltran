# Does the magnetic wave travel?

A magnetic field can stay divergence free while the wave travels the wrong way. The [3D MHD test](../../test/check_mhd3d.f90) therefore measures transport and the discrete constraint separately. It keeps the original axis-aligned control. Run `fpm test --profile strict check_mhd3d`.

## Exact wave and discrete initial state

Use the inclined periodic domain from [Gardiner and Stone, section 6.3](https://arxiv.org/pdf/0712.2634#page=24), with side lengths $(3, 3/2, 3/2)$. Take an orthonormal frame

$$
d=(1,2,2)/3,\quad e=(-2,1,0)/\sqrt{5},\quad g=d\times e=(-2,-4,5)/\sqrt{45}.
$$

With density 1, gas pressure 0.1, $\gamma=5/3$ and magnetic permeability 1, put

$$
\theta=2\pi(d\cdot x-t),\qquad b=0.1(e\cos\theta+g\sin\theta),\qquad B=d+b,\qquad v=-b.
$$

Each translation by a box length advances the phase by one cycle. The transverse perturbation has constant magnitude and zero divergence. Total pressure is constant and $b\cdot\nabla$ annihilates every wave variable. Momentum and induction both reduce to $(\partial_t+d\cdot\nabla)b=0$. The speed is one along $d$.

A point sample at the center of a face would miss the averaging performed by a finite volume. For spacings $h_j$ define $s_j=\sin(\pi d_j h_j)/(\pi d_j h_j)$. Integrating the sinusoid across positive face $i$ gives

$$
\bar B_i=d_i+b_i(\theta_c+\pi d_i h_i)\prod_{j\ne i}s_j.
$$

Here $b_i$ is evaluated as a function of phase and $\theta_c$ is the cell-center phase. By the divergence theorem the signed sum of these integrated fluxes is zero. Velocity gets all three sinc factors. Cell magnetic energy uses the arithmetic mean of opposing face fields to keep the recovered gas pressure consistent with the solver. This pressure-preserving initialization differs from a direct integral of continuum total energy.

## What the test measures

At the actual final time $t=0.25$ (CFL 0.35), construct an independent reference $r$ from fractional face indices, subtract $d$ from the computed faces to get $u$, and compare $\|u-r\|_2/\|r\|_2$. For the quadrature template $q$ use $e\sin\theta-g\cos\theta$ with the same face factors. Over complete periodic cycles the two templates have equal squared norms and zero inner product. The complex coefficient

$$
c=\frac{\langle u,r\rangle + \mathrm{i}\langle u,q\rangle}{\langle r,r\rangle}
$$

gives gain $|c|$ and signed angle $\arg c$ for the convention $b(\theta-\arg c)$. Residual harmonics still count in the vector error.

| Cells | Time | Relative error | Gain | Angle (rad) | Relative divergence | Observed order |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 x 6 x 6 | 0.250000 | 0.692469 | 0.464269 | -0.651972 | 7.205e-16 | |
| 24 x 12 x 12 | 0.250000 | 0.410617 | 0.625144 | -0.211636 | 1.052e-15 | 0.7540 |
| 48 x 24 x 24 | 0.250000 | 0.225943 | 0.784732 | -0.077333 | 1.992e-15 | 0.8618 |
| 48 x 48 x 48 | 0.250000 | 0.131397 | 0.873168 | -0.036722 | 2.157e-15 | |

Measured with gfortran 16.2 on Windows. Only the middle two rows halve every spacing, so only they have $\log_2(E_h/E_{h/2})$. The x dimension reaches the solver's 48-cell limit first. Coarse grids damp the wave heavily and the time step also changes. These slopes describe this run only. The test checks decreasing error, positive pressure, zero repairs, target time and divergence below `1e-14`. On the last grid it requires error below 0.25, gain within 0.15 of one and absolute angle below 0.05 radians.

**Negative control.** Reverse the final perturbation in the fixture with $B'=2d-B$. Its relative divergence remains `2.157e-15` while the vector error jumps to **1.872855**. A divergence-only check would accept this half-cycle error.
