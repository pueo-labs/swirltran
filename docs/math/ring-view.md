# One field, many views

**Question.** When the dark opening in a vortex ring closes, has the fluid changed or has the line of sight changed? Freeze the field, move the eye, then reverse the procedure. The [four-second loop and field notes](../night-watch.md) show the first experiment. The second uses the same Studio controls.

## A prediction in screen rows

[Projective cameras](https://www.pbr-book.org/4ed/Cameras_and_Film/Projective_Camera_Models) trace rays through a screen. Take an orthonormal frame with forward `F`, right `R` and up `U`. The volume is the cube `[-1,1]^3`. Put the original eye at `E = -D F`. Studio moves the eye in **screen up**, which depends on pitch. At lift `s` the ray for screen slopes `u,v` is

```text
origin    = E + s U
direction = normalize(F + u R + (v - s/D) U)
```

Before normalization the coefficient of `F` is one. At forward depth `D` the two lift terms cancel exactly. Every point on that plane keeps its projected position. A tilt about the center rotates the frame. For example, a point `Y U` on that plane has vertical slope `Y cos(theta)/(D - Y sin(theta))` after a pitch orbit, so even a point on the plane can move. This is why the test puts the reference **above** the optical axis.

For a stationary point of original forward depth `Z` and up coordinate `Y`, solve `Y = s + Z(v - s/D)`. Increasing the eye height by `delta_s` changes the image row by

```text
delta_row = H delta_s / (2 * 0.62) * (1/Z - 1/D)
```

`H` counts RGB samples, twice the drawable rows for half blocks. The vertical half-angle has tangent 0.62. Rows increase downward. Raise the eye and near points move down, distant points up. A rigid pan cannot give opposite signs. The sensitivity falls as `1/Z^2`, so equal depth intervals near the eye occupy more of the screen.

### Check against the rendered image

[check_3d](../../test/check_3d.f90) places three markers separately in a 33 cubed field. With zero yaw and pitch the eye looks along negative X. Each marker occupies 3 x 5 x 3 nodes at value 0.8. With the box off, the red-channel sum in each row weights its centroid. Sweep from -0.60 to +0.60 at `D = 3` in an 80 x 64 image. The calculation above uses only the known centers. The measured column comes from the actual RGB raymarcher.

| Marker (x, y, z) | Z | Predicted shift in rows | Measured |
|---|---:|---:|---:|
| Far (-0.75, 0, 0) | 3.75 | -4.129 | -4.105 |
| Reference (0, 0, 0.6875) | 3.00 | 0 | +0.060 |
| Near (0.75, 0, 0) | 2.25 | +6.882 | +7.018 |

The finite extent, discrete rays and view-dependent highlights affect the centroid. The test allows 0.55 sample per marker, with a tighter 0.25 bound on the reference. It also checks direction and relative magnitude. A ring is translucent. Its brightest pixel need not follow one cell. Do not invert a highlight's displacement to estimate its depth.

The [renderer](../../src/core/swirltran_3d.f90) clamps a finite `eye_lift` to [-0.60, 0.60] and ignores nonfinite values. Omitting it or giving zero uses the original camera arithmetic. Frozen-ring checks require exact restoration of the RGB and scalar images, an unchanged visual checksum and step count, and identical populations and both dyes after one more solver update against an untouched copy. The checksum by itself covers only `vis`.

## What the light represents

The two toroidal dye profiles start with major radius 0.54 and Gaussian core scale 0.16 in cube units. Their centers are near `z = +/-0.34`. One is tilted by 0.22 radians. A threefold azimuthal perturbation has a seed-dependent phase. The [example](../../example/ring_watch.f90) uses seed 280, periodic boundaries and 14 updates on a 28 cubed grid. That puts just **2.24 grid spacings** across one core scale, since `dx = 2/28`. Enlarging the picture supplies more rays through that same coarse field.

The weakly compressible D3Q19 lattice Boltzmann model relaxes 19 populations per cell. For the single relaxation time used here, `nu = (tau - 1/2)/3 = 0.04` in lattice units at `tau = 0.62`. The suite checks the viscosity independently by shear-wave decay. The two unforced ring dyes are transported by backtracing one step, trilinearly interpolating, multiplying by 0.9992 and clipping to [0,1]. Interpolation smooths fine structure. Even a spatially uniform dye would lose about 1.1% over these 14 updates. A dimming filament is poor evidence of dissipation of kinetic energy.

[McKeown and colleagues](https://pubmed.ncbi.nlm.nih.gov/32158950/) studied how an elliptical instability produces secondary filaments during ring collisions. Establishing that mechanism here would require, at minimum, matched initial geometry and Reynolds number, a resolution study and tracking the growth of azimuthal modes in the velocity field. A bright crossing alone establishes neither vortex reconnection nor a cascade.

### One curl, three answers

Let `A_ij = d u_i / d x_j`, `S = (A + A^T)/2` and `Omega = (A - A^T)/2`. The second Studio view uses local rotation excess, discussed alongside other identification criteria by [Chakraborty, Balachandar and Adrian](https://www.oist.jp/sites/default/files/img/pages/units/fm/chakraborty-pinaki-pubs/vortex_identification_jfm05.pdf). Norms here are Frobenius norms.

```text
Qrot = (||Omega||^2 - ||S||^2)/2 = -tr(A^2)/2
II(A) = ((tr A)^2 - tr(A^2))/2 = Qrot + (div u)^2/2
```

These agree when divergence vanishes. Weak compressibility makes it worth stating which quantity is plotted. The renderer maps `Qrot` to `min(1, 38 sqrt(max(0,Qrot)))`. Centered differences are exact on linear fields away from the periodic seam. The following three interior checks in `check_3d` all have curl `(0,0,2a)`, with `a = 1/64` and `b = a/2`.

| Velocity | Qrot | What survives the display mapping |
|---|---:|---|
| `(-ay, ax, 0)` | `a^2` | Uniform positive signal of 0.59375 |
| `(-ay + bx, ax + by, bz)` | `a^2 - 3b^2/2` | Weaker signal despite unchanged curl |
| `(-2ay, 0, 0)` | 0 | Simple shear disappears |

The ordinary ring view instead uses `d = clamp(0.85 max(c1,c2) + 0.70 min(1,14 |curl u|), 0, 1)` with dye samples `c1,c2` at the nodes. Switching views changes the displayed scalar, so its checksum can change too. Neither quantity measures temperature.

### How a bright edge can hide a gap

The RGB path uses [front-to-back volume compositing](https://developer.nvidia.com/gpugems/gpugems/part-vi-beyond-triangles/chapter-39-volume-rendering-techniques). A ray crosses the clipped box in nominal increments `ds = path_length/60`, with deterministic sample jitter, empty-space skipping and early termination. Each contributing sample has opacity `alpha = 1 - exp(-k ds)`. A sample behind it receives the remaining transmittance `T (1 - alpha)`.

- In emission mode `k = 5.4 d (0.28 + 0.72 d)`. The two dyes tint the light amber and cyan.
- In positive-Q mode `k = 9.5 max(0, d - 0.08)` with the mapped Q value above. This shades a **volume**. No constant-Q surface mesh is extracted.

A constant layer at `d = 1` across 0.5 cube units transmits only `exp(-2.7)`, about 6.7%, in emission mode. A small change in path length can reveal a far rim. Gradient lighting, rim highlights, palette and clipping are artistic choices. Pixel intensity is unsuitable for recovering a raw field value.

## Orbit or lift at terminal size

The [#115 study](https://github.com/pueo-labs/swirltran/issues/115) used a local prototype against [v2.2.0](https://github.com/pueo-labs/swirltran/tree/c78aa7fd7fd8e6215651a424f4677842f4aa3059) on a Ryzen 9 5950X, Windows x86-64, gfortran 16.2.0, `-std=f2018 -pedantic -O3`. Hold step 14, yaw 0.816, pitch 0.34, distance 3.35, light and transfer function fixed. Use 24 cubed at width 80 and 28 cubed otherwise. Sweep lift sinusoidally to +/-0.60. Compare with pitch changes of `asin(s/D)`. After one warm-up, alternate order for five cycles of 72 frames per method. Use Ice, OLED, synchronized true-color half blocks, quantization 3, hysteresis 4 and the wireframe.

| Terminal | RGB height | Median ms, orbit / lift | 95th percentile ms | Mean bytes, orbit / lift |
|---|---:|---:|---:|---:|
| 80 x 24 | 44 | 1.19 / 1.20 | 1.26 / 1.27 | 4,138 / 4,277 |
| 120 x 36 | 68 | 2.72 / 2.76 | 2.83 / 2.89 | 9,264 / 9,583 |
| 160 x 50 | 96 | 5.31 / 5.39 | 5.50 / 5.55 | 17,751 / 18,436 |

Times cover camera setup, rendering and frame construction. They exclude writes to the terminal, input, solver, HUD and encoding the example animation. At 80 x 24 with the box hidden, the blue value at sample (40,19) spanned 21 to 255 under lift and 20 to 255 under orbit. Both reveal the opening. The reason to keep vertical lift is the repeatable reference plane. At 120 x 36 the byte cost rose 3.4% relative to pitch. A sideways trial cost 27.7% more bytes than yaw at that size, so it remains out of scope.

[Motion parallax research](https://pubmed.ncbi.nlm.nih.gov/27343185/) explains why relative motion alone can leave depth order ambiguous. The sign of the commanded movement matters. These are image and computation checks. A blinded comparison of viewing accuracy and end-to-end latency on real terminals remains open.

Run `fpm test --profile strict check_3d` for the numerical checks. For a repeatable visual inspection, [rebuild the loop](../night-watch.md#rebuild-the-loop) or use the [Studio keys](../studio.md#hold-the-vortex-rings).
