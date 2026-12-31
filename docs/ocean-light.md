# A cloud crossing the sun in Open Ocean

Run `swirltran ocean --quality high`. Look below the sun as clouds pass.
The sky and water now use the same fraction of unobstructed sunlight.
A thin cloud softens the glitter path while the reflected cloud remains
visible. Moonlight uses the same rule.

| v2.6.0 | Shared marine light |
| --- | --- |
| [![Earlier bright reflection beneath a clouded sun](media/ocean-light-before.png)](media/ocean-light-before.png) | [![Softer glitter and a continuous golden horizon](media/ocean-light-after.png)](media/ocean-light-after.png) |

These native 640 by 360 PNGs use seed 2026, calm water, Golden Sunset,
simulation time 289 seconds, the initial camera, OLED and 36 march steps.
The direct transmission at the sun is about 45%. Both images use the
same wave geometry, cloud density and exposure. The comparison isolates
the headless ocean kernel before terminal scaling or extra bloom.

## What changes

At more than 24 march steps (balanced, high and ultra quality tiers; bypassed
at 18 and 24 steps so low and potato tiers remain unchanged), all three ambient
nature worlds (`swirltran_ocean`, `swirltran_sky` and `swirltran_nightsky`)
share one pure-Fortran directional light-field module
(`src/core/swirltran_light_field.f90`, stack-allocated `light_field_t`,
12,352 bytes, zero heap allocations, no history or view-dependent state):

- **Shared core (`swirltran_light_field`):** defines `light_field_t`, grid-to-ray
  mapping with quadratic horizon spacing (`y = u^2`), periodic `+/-pi` bilinear
  sampling, exact horizon-ring lookup (`y = 0`), cosine-weighted upper-hemisphere
  diffuse irradiance integration (`y * dy = 2 * u^3 * du`), and finite/non-negative
  validity checks.
- **Open Ocean (`swirltran_ocean`):** precomputes a 64 by 16 disk-free,
  star-free azimuth-by-elevation sky radiance table inside `light_field_t`
  (L1-resident) with quadratic elevation spacing (`y = u^2`) and periodic wrapping
  across `+/-pi`. Cosine-weighted integration over the upper hemisphere supplies
  28% of the indirect diffuse foam fill alongside 72% horizon color, with no
  solar disk in the environment table so direct specular glitter never
  double-counts sun energy. Marine cloud opacity along the sun or moon direction
  scales glitter, crest translucency and the direct part of foam lighting.
  Low-amplitude, 6-component analytic dispersive gravity-capillary ripple normals
  replace the 4-term ripple perturbation with a distance envelope that prevents
  distant shimmer or tiling. Each facet samples the shared directional table along
  its normalized reflected ray, and distant water converges smoothly to the exact
  directional horizon radiance at `y = 0`. `ocean_render_rgb` and
  `ocean_render_scalar` also accept an optional `ext_light` argument
  (`type(light_field_t)`) so Open Ocean waves can render directly under Cloud
  Watching's volumetric directional light field while keeping the built-in marine
  cloud table as the zero-setup default.
- **Cloud Watching (`swirltran_sky`):** exports `sky_build_light_field` to build
  a 48 by 12 disk-free volumetric sky-and-cloud radiance table inside
  `light_field_t` (zero pixel jitter) plus exact volumetric cloud optical
  transmission along the sun ray and cosine-weighted hemispheric diffuse fill.
  On water landscapes (Pacific Coast, Alpine Ridge tarn and Tropical Lagoon),
  low-amplitude 6-component analytic dispersive ripple normals replace ad-hoc 2D
  noise and sample the shared volumetric sky table along the normalized reflection
  vector so overhead cumulus, lenticularis and anvil clouds appear in the water
  at the mirror direction. Direct solar glitter and ground illumination follow
  the coherent volumetric sun transmission while depth-consistent exponential
  aerial perspective converges cleanly to the directional horizon radiance. Both
  scalar and RGB paths use the same light field.
- **Northern Lights (`swirltran_nightsky`):** exports `nightsky_build_light_field`
  and `nightsky_sample_light_field`. Above 24 march steps it precomputes a 48 by 12
  disk-free, star-free directional aurora-and-night-sky table inside
  `light_field_t` once per frame (replacing per-pixel volumetric aurora marching
  on water pixels), uses 6-component analytic dispersive fjord ripples along exact
  normalized reflected rays, adds single-source direct lunar specular glitter on
  Moonlit Fjord (normalizing the moon direction vector so the lunar disk appears
  once in visible sky and never in the reflected table), and couples live
  cosine-weighted auroral/moonlit diffuse fill into fjord water, snow-capped peaks
  and the boreal valley floor. Low/potato tiers (`<= 24` steps) remain unchanged.

The [water rendering discussion by Finch](https://developer.nvidia.com/gpugems/gpugems/part-i-natural-effects/chapter-1-effective-water-simulation-physical-models)
motivates keeping the analytical wave normals separate from lighting.
[Bruneton and Neyret](https://doi.org/10.1111/j.1467-8659.2008.01245.x)
describe precomputing directional atmospheric transport. Here the reusable
part is bounded and compact: each frame holds the directional table, sun or
moon optical transmission and hemispheric diffuse fill with no history or
view-dependent state.

> **Scope note:** `swirltran ocean`, `swirltran sky` and `swirltran nightsky`
> render synthetic ambient presentation only. None of these modules is an
> atmospheric radiative transfer solver, numerical weather forecast, magnetospheric
> MHD forecast or coupled ocean-atmosphere simulation. All scientific solver
> outputs, units and verification suites remain untouched.

## Diffuse light from the interpolated sky

In v2.8.1 the diffuse term integrates the same directional field that a
reflecting facet samples. In v2.8.0 the trapezoid rule gave the horizon row
zero weight. Its radiance still influences directions **above** the horizon
because the sampler blends adjacent rows. On a two-row test sky fading from
red at the horizon to black at the zenith, that difference changes the red
fill from zero to one fifth.

For a horizontal surface, the [irradiance integral](https://www.pbr-book.org/4ed/Radiometry,_Spectra,_and_Color/Working_with_Radiometric_Integrals)
weights incoming radiance by the cosine of the angle to the normal. At
vertical direction cosine `y = u^2`, the normalized irradiance `E/pi` is
the integral of `4 u^3 L(u)` from zero to one, where `L` is the azimuthal
mean. Periodic linear interpolation gives each azimuth node the same
integrated weight. The remaining interpolant is linear between rows in
`u`. Integrating each triangular basis function against `4 u^3` gives the
following weights for rows `k = 0..n`, with `n` equal to the number of bands.
Divide each entry by `5 n^4`.

| Row | Weight numerator |
| --- | ---: |
| Horizon | 1 |
| Interior | `10 k (2 k^2 + 1)` |
| Zenith | `10 n^2 (n - 1) + 5 n - 1` |

All weights are positive and sum to one after division. The implementation
accumulates ring sums in real64 and returns real32. The result is exact for
the bilinear table up to rounding. Angular resolution still limits how well
that table represents a continuous sky. The disk, glitter, wave geometry
and Open Ocean's 72/28 color mix are unchanged.

Run `fpm test --profile strict check_light_field`. The [native test](../test/check_light_field.f90)
checks all supported heights and the red-horizon control through the actual
foam renderer. An independent check queries the public sampler at azimuth
midpoints and uses [three-point Gauss quadrature](https://dlmf.nist.gov/3.5#v)
in each elevation band. That rule integrates the degree-four product.
Maximum absolute channel differences from this reference on Windows x86-64
with gfortran 16.2, `-std=f2018 -O3`, were

| Fixture, seed 2026 | v2.8.0 | v2.8.1 |
| --- | ---: | ---: |
| Golden coastal humilis, 289 s, 36 steps | 1.2760e-3 | 1.8076e-8 |
| Calm golden ocean after color mix, 289 s, 36 steps | 4.5411e-4 | 1.4474e-8 |
| Moonlit fjord with curtains, 4 s, 32 steps | 5.8637e-4 | 2.0063e-9 |

### Matched frame check

On a Ryzen 9 5950X, render OLED RGB at 160 by 90, seed 2026. Warm up once
then set both clocks to `282 + k/10` seconds for `k = 0..149`. For coastal
humilis, point the level camera at the preset sun azimuth and pass
`sky_build_light_field` output to `ocean_render_rgb`. Use 36 steps except
for the low control. The gust case uses golden light, 24 m/s cloud drift
and the storm sea preset. For the moonlit fjord use curtains, pitch 0.08
and 32 steps. Compare every RGB triplet against v2.8.0.

| 15 s sequence | Changed pixels out of 2,160,000 | Largest channel change (8-bit) | v2.8.1 mean / p95 ms | PNG bytes at 289 s |
| --- | ---: | ---: | ---: | ---: |
| Dawn, calm | 0 | 0 | 11.86 / 14.28 | 24,218 |
| Noon, calm | 0 | 0 | 11.76 / 13.12 | 24,360 |
| Golden, calm | 0 | 0 | 11.66 / 12.78 | 24,352 |
| Gust | 20,095 | 1 | 12.42 / 13.10 | 25,916 |
| Moonlit fjord | 71,404 | 1 | 23.39 / 32.49 | 25,769 |
| Golden, 24 steps | 0 | 0 | 9.20 / 11.37 | 27,143 |

No sky pixel changed in the gust sequence. Reversing build order reproduced
the counts and all six PNGs per build. The first fjord p95 rose from 26.89
to 32.49 ms. Three further trials alternating builds per frame gave p95
ranges of 25.72 to 28.12 ms before and 25.56 to 30.75 ms after. Timing
includes light-field construction and rendering, excludes PNG encoding
and terminal output, and establishes no speedup. The table storage is
unchanged. Live presentation and human viewing remain open in [#141](https://github.com/pueo-labs/swirltran/issues/141).

## Horizon silhouettes, reflections and aerial perspective

On balanced and higher quality tiers (`max_steps > 24`; low and potato tiers
`<= 24` remain unchanged), horizon silhouettes, reflected terrain, and
mid-distance aerial perspective now share the same directional light field
across all three ambient nature worlds:

- **Cloud Watching (`swirltran_sky`):** horizon silhouettes (Alpine snow-capped
  peaks, Desert red-rock mesas, Pacific Coast headlands, Meadow hills and the
  Tropical volcanic island) receive cloud-attenuated direct sunlight
  (`sun_rgb * light%sun_trans`) and directional horizon radiance from
  `light_field_sample_horizon` instead of unattenuated scalar terms. On water
  landscapes (Pacific Coast, Alpine Ridge tarn and Tropical Lagoon), the
  rippled reflection ray evaluates the same silhouette geometry and lighting
  and occludes direct solar glitter behind reflected peaks or headlands.
  Tropical Lagoon shallow water also receives cosine-weighted indirect sky
  diffuse fill (`light%fill`), and distant clouds blend into the exact
  directional horizon radiance.
- **Open Ocean (`swirltran_ocean`):** near- and mid-field marine aerial
  perspective scales directional horizon glow by `light%transmission**2` so
  occluded-sun water dims coherently with the glitter path while clear-sun
  mid-distance water tracks the directional horizon azimuth, converging
  smoothly to exact grazing horizon radiance (`0.00E+00` error) toward the
  horizon.
- **Northern Lights (`swirltran_nightsky`):** fjord and tarn water reflections
  evaluate the shared ridge-height helper at the rippled reflection azimuth
  and elevation (`az_r`, `rdy`), replacing the static `-dy < far_h * 0.92`
  cutout with anti-aliased, rippled snow-lit peak reflections and smooth lunar
  glitter occlusion behind reflected peaks while skipping ridge noise above
  `dy > 0.19`.

On Linux x86_64 with GNU Fortran 16.2.0 (`-std=f2018 -O2`, 160 by 90 RGB, 40
frames, `experiments/ocean/sky_ocean_trial.f90`):

| Scene / tier | Before mean / p95 (ms) | After mean / p95 (ms) | Grazing horizon error |
| --- | ---: | ---: | ---: |
| `sky -> ocean` Golden (36 steps, combined) | 25.55 / 26.69 | 28.34 / 31.85 | 0.00E+00 |
| `sky -> ocean` Noon (36 steps, combined) | 25.21 / 26.05 | 27.31 / 35.10 | 0.00E+00 |
| `sky -> ocean` Dusk (36 steps, combined) | 25.13 / 25.78 | 26.49 / 28.82 | 0.00E+00 |
| Nightsky Moonlit Fjord (28 steps, coupled LUT) | 35.42 / 38.70 | 33.45 / 34.91 | - |
| Nightsky Moonlit Fjord (36 steps, coupled LUT) | 43.46 / 47.17 | 42.22 / 46.08 | - |

Suite #57 (`test/check_light_field.f90`) adds deterministic checks and negative
controls for Alpine snow and Desert mesa cloud-crossing dimming, Alpine tarn
mountain silhouette reflections, Tropical Lagoon diffuse fill under cloud
occlusion, asymmetric `ext_light` mid-distance marine haze (with exact G/B
invariance and `sun_trans = 0` suppression), and rippled Lofoten fjord peak
reflections.

## Fixed-clock trial

The [Fortran trial](../experiments/ocean/light_trial.f90) links against
either the original `bc33e5d` ocean module or the current one. From a new
empty directory set `root` to this checkout and run

```sh
core="$root/src/core"
gfortran -std=f2018 -O2 "$core/swirltran_kinds.f90" "$core/swirltran_status.f90" \
  "$core/swirltran_light_field.f90" "$core/swirltran_palette.f90" "$core/swirltran_png.f90" \
  "$core/swirltran_ocean.f90" "$root/experiments/ocean/light_trial.f90" -o trial
./trial --frames
```

For the baseline, use another empty directory and substitute the old
ocean source in the compile command. Both runs create `coast.png`.
Omit `--frames` for timing without a raw dump. The optional `frames.bin`
stores the 1,800 consecutive RGB arrays as native default integers, with
channel varying fastest. On this build it occupies 311,040,000 bytes.
The files are created only if absent.

The trial covers 150 frames per scene at 0.1 second intervals starting
at 282 seconds, with 18, 24 and 36 steps in order. Scene order is calm
golden sunset, calm noon, calm dusk and stormy golden sunset. All 1,200
frame pairs at 18 and 24 steps were byte-identical. These are the
minimum and potato tiers. The high tier had the following frame times
in milliseconds for a single 160 by 90 RGB render. The p95 is the
143rd sorted time for each 150-frame run.

| Scene (Open Ocean, 36 steps) | `origin/main` mean | `origin/main` p95 | Shared LUT mean | Shared LUT p95 |
| --- | ---: | ---: | ---: | ---: |
| Golden sunset | 17.448 | 18.599 | 18.160 | 18.839 |
| Noon | 17.224 | 18.470 | 17.629 | 18.674 |
| Dusk | 17.899 | 18.691 | 16.880 | 18.826 |
| Storm | 18.625 | 19.797 | 19.172 | 20.119 |

A matching 40-frame headless trial of `swirltran_sky` (Pacific Coast, Golden
Hour, 160 by 90 RGB, seed 2026) measured the 48 by 12 volumetric sky LUT
across quality tiers on the same host:

| Cloud Watching tier | `origin/main` mean | `origin/main` p95 | Shared LUT mean | Shared LUT p95 |
| --- | ---: | ---: | ---: | ---: |
| Low / Potato (24 steps, bypassed) | 46.624 | 48.775 | 47.609 | 48.550 |
| Balanced (30 steps) | 57.303 | 57.998 | 59.048 | 59.815 |
| High (36 steps) | 73.850 | 75.190 | 72.639 | 75.963 |

These paired observations used one Windows x86-64 workstation with GNU Fortran
16.2 at `-O2` under shared workstation load. Low and potato tiers (18 and 24
steps) bypass LUT precomputation completely. On balanced and higher tiers,
the stack-allocated environment tables occupy 12,288 bytes (`ocean_light_t`,
64 by 16) and 6,912 bytes (`sky_light_t`, 48 by 12) with zero extra heap
allocation, compared to 172,800 bytes for a 160 by 90 RGB destination. The
640 by 360 Open Ocean still PNG size changed from 266,844 to 252,767 bytes.
Timing excludes file writes, terminal protocols, presentation and audio.

A second paired fixed-clock trial ([`experiments/ocean/sky_ocean_trial.f90`](../experiments/ocean/sky_ocean_trial.f90),
40 frames at 160 by 90 RGB, seed 2026, 36 steps, Windows x86-64, GNU Fortran 16.2 `-O2`)
directly compares standalone Open Ocean (64 by 16 marine cloud LUT) against Open Ocean
driven by Cloud Watching's 48 by 12 volumetric directional cache (`ext_light`) at
identical sun elevation, azimuth and simulation clock:

| Scene (36 steps, matched sun & clock) | Ocean standalone mean / p95 (ms) | `sky_build_light_field` mean (ms) | Ocean with `ext_light` mean (ms) | Combined mean / p95 (ms) | Water RGB delta | Grazing horizon error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Golden (`el=6.2`, `az=-16.0`) | 17.776 / 18.490 | 1.659 | 17.175 | 18.834 / 19.559 | 17.32 | 0.00E+00 |
| Noon (`el=36.0`, `az=-20.0`) | 17.789 / 18.787 | 1.651 | 17.450 | 19.101 / 20.044 | 14.26 | 0.00E+00 |
| Dusk (`el=2.5`, `az=-18.0`) | 17.375 / 18.705 | 1.638 | 16.994 | 18.632 / 19.877 | 8.53 | 0.00E+00 |

Building Cloud Watching's 48 by 12 volumetric cache takes 1.64 to 1.66 ms/frame
and makes Open Ocean's pixel loop 0.34 to 0.60 ms faster (net combined overhead
+1.06 to +1.31 ms/frame, about 6% to 7%) with exact horizon continuity
(`0.00E+00`) and coherent volumetric cloud-crossing dimming. Because sampling a
48 by 12 cache on direct sky pixels softens crisp overhead cloud silhouettes and
requires initializing Cloud Watching's 256 KB 3D cloud LUTs, Open Ocean retains
its zero-setup built-in marine cloud table by default while exposing `ext_light`
as an opt-in cross-world coupling interface.

On the same host, `sky_ocean_trial` also timed Northern Lights (`swirltran_nightsky`,
Moonlit Fjord, Dancing Curtains, `cam_pitch=0.08`, 160 by 90 RGB, 40 frames):

| Northern Lights tier | Mode | Mean (ms) | p95 (ms) |
| --- | --- | ---: | ---: |
| Low / Potato (24 steps) | Uncoupled per-pixel water aurora march (preserved) | 30.771 | 35.637 |
| Balanced default (28 steps) | Coupled 48 by 12 shared aurora+moonlight LUT | 30.893 | 32.265 |
| High (36 steps) | Coupled 48 by 12 shared aurora+moonlight LUT | 37.568 | 39.042 |

Eliminating per-pixel volumetric aurora marching on fjord water pixels lets the
28-step balanced default match the 24-step uncoupled mean frame time while
lowering p95 latency by 3.37 ms and adding dispersive ripples, single-source
lunar glitter and live auroral mountain/snow fill.

`fpm test check_ocean check_sky check_nightsky check_light_field --profile strict`
and `--profile debug` verify sun/moon disk subtraction (zero double-counting),
azimuth wrap continuity across `+/-pi`, zenith finiteness, analytic cosine-weighted
quadrature, calm-water reflection alignment, coherent cloud-crossing attenuation
across sky radiance, reflection, glitter and foam, cross-world `sky -> ocean`
coupling and planted negative controls (mismatched sun direction, double-counted
solar disk, forced uncoupled transmission), reproducibility across playback speeds,
camera panning and skipped frames, grazing horizon continuity and preservation of
the low-quality fast path. Live terminal frame pacing and visual review remain
open in [#141](https://github.com/pueo-labs/swirltran/issues/141).
