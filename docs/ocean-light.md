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
at 18 and 24 steps so low and potato tiers remain unchanged), both
`swirltran_ocean` and `swirltran_sky` build a frame-local, view-independent
directional sky light field once per frame on the stack with zero heap
allocations:

- **Open Ocean (`swirltran_ocean`):** precomputes a 64 by 16 disk-free,
  star-free azimuth-by-elevation sky radiance table (12,288 bytes, L1-resident)
  with quadratic elevation spacing (`y = u^2`) for fine resolution near the
  horizon and periodic wrapping across `+/-pi`. Cosine-weighted integration
  over the upper hemisphere (`y * dy = 2 * u^3 * du`) supplies 28% of the
  indirect diffuse foam fill alongside 72% horizon color, with no solar disk
  in the environment table so direct specular glitter never double-counts sun
  energy. Marine cloud opacity along the sun or moon direction scales glitter,
  crest translucency and the direct part of foam lighting. Low-amplitude,
  6-component analytic dispersive gravity-capillary ripple normals replace the
  4-term ripple perturbation with a distance envelope that prevents distant
  shimmer or tiling. Each facet samples the shared directional table along its
  normalized reflected ray, and distant water converges smoothly to the exact
  directional horizon radiance at `y = 0`.
- **Cloud Watching (`swirltran_sky`):** precomputes a 48 by 12 disk-free
  volumetric sky-and-cloud radiance table (6,912 bytes, L1-resident, zero
  pixel jitter) plus exact volumetric cloud optical transmission along the sun
  ray and cosine-weighted hemispheric diffuse fill. On water landscapes
  (Pacific Coast, Alpine Ridge tarn and Tropical Lagoon), low-amplitude
  6-component analytic dispersive ripple normals replace ad-hoc 2D noise and
  sample the shared volumetric sky table along the normalized reflection
  vector so overhead cumulus, lenticularis and anvil clouds appear in the
  water at the mirror direction. Direct solar glitter and ground illumination
  follow the coherent volumetric sun transmission while depth-consistent
  exponential aerial perspective converges cleanly to the directional horizon
  radiance. Both scalar and RGB paths use the same light field.

The [water rendering discussion by Finch](https://developer.nvidia.com/gpugems/gpugems/part-i-natural-effects/chapter-1-effective-water-simulation-physical-models)
motivates keeping the analytical wave normals separate from lighting.
[Bruneton and Neyret](https://doi.org/10.1111/j.1467-8659.2008.01245.x)
describe precomputing directional atmospheric transport. Here the reusable
part is bounded and compact: each frame holds the directional table, sun or
moon optical transmission and hemispheric diffuse fill with no history or
view-dependent state.

> **Scope note:** `swirltran ocean` and `swirltran sky` render synthetic
> ambient presentation only. Neither module is an atmospheric radiative
> transfer solver, numerical weather forecast or coupled ocean-atmosphere
> simulation. All scientific solver outputs, units and verification suites
> remain untouched.

## Fixed-clock trial

The [Fortran trial](../experiments/ocean/light_trial.f90) links against
either the original `bc33e5d` ocean module or the current one. From a new
empty directory set `root` to this checkout and run

```sh
core="$root/src/core"
gfortran -std=f2018 -O2 "$core/swirltran_kinds.f90" "$core/swirltran_status.f90" \
  "$core/swirltran_palette.f90" "$core/swirltran_png.f90" "$core/swirltran_ocean.f90" \
  "$root/experiments/ocean/light_trial.f90" -o trial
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

`fpm test check_ocean check_sky --profile strict` and `--profile debug`
verify sun-disk subtraction (zero double-counting), azimuth wrap continuity
across `+/-pi`, zenith finiteness, calm-water reflection alignment, coherent
cloud-crossing attenuation across sky radiance, reflection, glitter and foam,
reproducibility across playback speeds, camera panning and skipped frames,
grazing horizon continuity and preservation of the low-quality fast path.
Live terminal frame pacing remains open in
[#141](https://github.com/pueo-labs/swirltran/issues/141).
