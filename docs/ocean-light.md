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

At more than 24 march steps the renderer evaluates the existing marine
cloud opacity once per frame along the sun or moon direction. Its complement
scales glitter, crest translucency and the direct part of foam lighting.
Four disk-free sky samples at 45 degrees elevation supply 20% of the foam
fill. The remaining 80% comes from the horizon color. All directions are
fixed in world space. The frame has no dependence on earlier presentations.

Each facet samples the existing sky along its reflected direction, normalized
after the grazing clamps. The reflected environment omits the disk because
the glitter term already represents direct specular light. At long range
the existing haze transitions smoothly to the exact sky color along the
horizontal viewing direction. This avoids a constant-color strip under
the sun. The scalar and RGB paths use the same lighting.

The [water rendering discussion by Finch](https://developer.nvidia.com/gpugems/gpugems/part-i-natural-effects/chapter-1-effective-water-simulation-physical-models)
motivates keeping the analytical wave normals separate from lighting.
[Bruneton and Neyret](https://doi.org/10.1111/j.1467-8659.2008.01245.x)
describe precomputing directional atmospheric transport. Here the reusable
part is much smaller. The frame holds a direction, colors, the cloud clock,
one transmission value and the diffuse fill. The synthetic marine sky
still differs from the volumetric `sky` world. There is no atmospheric
transport solver, spatial cloud shadow map or forecast.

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

| Scene | Earlier mean | Earlier p95 | New mean | New p95 |
| --- | ---: | ---: | ---: | ---: |
| Golden sunset | 19.455 | 21.375 | 19.208 | 21.559 |
| Noon | 19.858 | 22.648 | 19.246 | 21.327 |
| Dusk | 19.238 | 22.837 | 19.243 | 21.856 |
| Storm | 18.679 | 21.165 | 21.697 | 25.729 |

These observations used one Windows x86-64 workstation with a Ryzen 9
5950X and GNU Fortran 16.2 at `-O2` under variable load. Storm p95 rose
by 4.564 ms in this sample. Repeat on the intended host before budgeting
for a larger sky cache. The 160 by 90 RGB destination takes 172,800
bytes at four bytes per integer. The light record adds 88 bytes with
four-byte reals, integer and logical, with no extra image allocation.
The still PNG sizes were 267,355 and 266,844 bytes respectively. Timing
excludes file writes, terminal protocols, presentation and audio.

`fpm test check_ocean --profile strict` checks the disk subtraction,
off-axis radiance, cloud transmission over 15 seconds, water response
at equal wave resolution, camera independence and grazing continuity
across all lighting presets. The trial leaves the comparison with
volumetric clouds and live terminal frame pacing open in
[#141](https://github.com/pueo-labs/swirltran/issues/141).
