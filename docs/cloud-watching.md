# Cloud Watching (`swirltran sky` / `swirltran cloudwatch`)

Ground-level ambient sky watching in 100% standard Fortran 2018. Stand on a quiet Pacific coastal overlook with a low open ocean horizon and watch fair-weather clouds drift, grow, and dissolve overhead.

> **Scope and honesty note:** Cloud Watching renders **synthetic procedural volumetric clouds and atmospheric scattering optics** for quiet ambient observation. It is **not** a cloud microphysics solver or weather forecast. For Swirltran's 2D Boussinesq moist convection solver with saturation adjustment and water-budget verification, use `swirltran --demo clouds` or Studio Act III (`clouds`), both of which remain unchanged.

## Quick start

```sh
swirltran sky                      # Quiet fullscreen coastal sky (no HUD by default)
swirltran cloudwatch               # Alias for swirltran sky
swirltran sky --quality low        # Potato PC / SSH mode (compact Sixel, faster marching)
swirltran sky --quality ultra      # High-step raymarch & up to 4K Kitty / 192-color Sixel
swirltran vibe calm                # Serene multi-hour ambient deck (includes Cloud Watching)
```

Cloud Watching automatically negotiates native Sixel or Kitty pixel graphics on capable terminals (`foot`, Kitty, Ghostty, WezTerm, iTerm2, XTerm) via live pure-Fortran `DA1` + `CSI 14 t` probing, and falls back cleanly to 24-bit half-blocks or Braille on plain terminals (`--gfx half` or `--gfx plain`).

## Visual gallery (click any image for full resolution)

| Animated 98 s drift & buoyant evolution (`640x360` GIF) | Late Morning · WMO *Cumulus humilis* (`960x540` PNG) |
|---|---|
| [![Animated 28-frame coastal Cumulus humilis drift and slow vertical evolution](media/swirltran-sky-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky.gif) | [![Late morning coastal Cumulus humilis with flat LCL condensation bases, sunlit cauliflower tops, high cirrus wisps, and a calm Pacific horizon](media/swirltran-sky.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky.png) |

| Midday · *Cumulus & Cirrus* (`960x540` PNG) | Dawn · *Coastal Stratocumulus* (`960x540` PNG) |
|---|---|
| [![Midday Cumulus mediocris cauliflower domes with 9.4 km high-altitude cirrus filaments over the ocean](media/swirltran-sky-cumulus-cirrus.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky-cumulus-cirrus.png) | [![Dawn broken marine Stratocumulus rolls with warm sunlit breaks over a calm ocean](media/swirltran-sky-stratocumulus.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky-stratocumulus.png) |

| Twilight Dusk · *Cumulus humilis* alpenglow (`960x540` PNG) |
|---|
| [![Twilight dusk coastal sky with setting sun over a distant headland, coral-lit cumulus puffs, and golden ocean wave glitter](media/swirltran-sky-dusk.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky-dusk.png) |

## Interactive controls

Cloud Watching starts quietly with no HUD. Press `h` or `?` at any time to reveal the key legend.

| Key / Input | Action |
|---|---|
| `Space` | Pause / resume simulated cloud time (`sim_time_s` freezes completely) |
| `m` | Cycle cloud family: *Cumulus humilis*, *Cumulus & Cirrus*, *Coastal Stratocumulus* |
| `v` or `+` | Cycle time of day: *Dawn*, *Late Morning*, *Midday*, *Golden Hour*, *Twilight Dusk* |
| `[` / `]` | Slow down or speed up playback (`0.25x` to `32x`) |
| Arrow keys / `WASD` / mouse drag | Look around the sky (yaw and pitch); camera motion never advances `sim_time_s` |
| `u` | Cycle adaptive quality preset (`auto`, `low`, `medium`, `high`, `ultra`) |
| `a` | Toggle scene lock (unlock to browse all 27 Studio worlds) |
| `s` | Save a truecolor PNG screenshot (verified CRC-32) |
| `h` / `?` | Toggle quiet placard / control legend |
| `Ctrl-L` | Re-query terminal window pixel size and redraw |
| `q` | Quit cleanly |

## Rendering model and determinism

Implemented in `src/core/swirltran_sky.f90` (tested in Suite #53 `test/check_sky.f90`):

1. **Deterministic volumetric field:** At `sky_init`, two compact periodic `32^3` 3D Perlin-Worley cauliflower lookup tables (`base_lut` and `detail_lut`, ~256 KB total, L2-cache resident) are baked purely from `seed`. During raymarching, cloud extinction is a pure closed-form function of `(seed, cloud_type, world_pos, sim_time_s)` combining a non-repeating rotated 2D macro weather coverage map, height-dependent wind shear, slow vertical buoyant rise, a sharp flat lifting condensation level (LCL) base profile, and multi-scale 3D cauliflower floret erosion.
2. **Playback and view invariance:** Stepping 100 times at `1x` (`dt = 0.28 s`) and stepping 10 times at `10x` (`dt = 0.28 s`) land on the exact same `sim_time_s` and produce bit-identical RGB pixels (verified in `test/check_sky.f90`). Panning or tilting the camera (`sky_pan`) never modifies `sim_time_s`, and pausing freezes `sim_time_s`.
3. **Curved planetary optics:** Rays intersect a curved spherical cloud shell (`R_EARTH = 6371 km`) so distant clouds recede naturally toward the horizon under aerial perspective. Sky luminance uses a Rayleigh horizon-to-zenith gradient with Henyey-Greenstein Mie forward scattering, 3-octave Wrenninge multiple scattering, Beer-Powder edge sculpting, high-altitude Cirrus wisps at 9.4 km, and a low (~16%) Fresnel-reflective Pacific Ocean horizon with subtle misty layered headlands.

## WMO Cloud Atlas references

- [WMO International Cloud Atlas: Cumulus](https://cloudatlas.wmo.int/en/clouds-definitions-cumulus.html)
- [WMO International Cloud Atlas: Cumulus humilis](https://cloudatlas.wmo.int/en/species-cumulus-humilis.html)
- [WMO International Cloud Atlas: Stratocumulus](https://cloudatlas.wmo.int/en/clouds-definitions-stratocumulus.html)
- [WMO International Cloud Atlas: Cirrus](https://cloudatlas.wmo.int/en/clouds-definitions-cirrus.html)

## Visual assessment and known realism gaps

Visual inspection of rendered `960x540` PNGs and 28-frame (`98 s`) drift animations confirmed recognizable flat LCL bases, sunlit cauliflower domes, smooth organic buoyant evolution without wallpaper sliding, clean golden/dusk alpenglow, and crisp zero-banding ocean reflections. Honest remaining gaps for future waves:

1. **Overhead cloud belly scale:** When a large cumulus puff passes directly overhead (`< 2.5 km` from the observer), its bottom face fills a wide visual angle and can read softer than crisp mid-distance puffs because the `32^3` base LUT is sampled close up. A future higher-octave near-field erosion blend or `48^3` LUT would sharpen overhead undersides further.
2. **No cloud shadows on the ocean or crepuscular rays:** The ocean reflects the sky dome and solar glitter path, but does not yet project volumetric cloud shadows onto the sea surface or trace god-rays beneath sunlit gaps.
3. **Single-layer cumulus plus thin cirrus:** Deep multi-layer convection (for example *Cumulus congestus* or *Cumulonimbus* anvils with virga rain shafts) and real local sounding / live weather-driven cloud bases are not yet modeled.
4. **Sixel 1080p frame pacing on 1 thread:** At full `1916x1056` Sixel output on a single ARM64 core, Sixel quantization and RLE encoding itself takes ~135 ms/frame alongside raymarching; multi-core Flang builds (`bash tools/swirlmark.sh --install-fast`) cut raymarching time by 3.4x to 3.9x.

## Measured performance (ARM64 Linux)

Measured on the local ARM64 Linux host (`GCC 16.2 -O3 -march=native` single-threaded vs `LLVM Flang 22.1 -O3 -mcpu=native -fdo-concurrent-to-openmp=host` multi-core, zero OpenMP directives in source):

| Tier / Workload | Internal Render | Ray Steps | GCC 16 (1T) Kernel | Flang 22 (Multi-Core `do concurrent`) | Speedup |
|---|---|---|---|---|---|
| Potato (`--quality low`) | `288 x 168` | 24 | `70.1 ms/f` (14.3 FPS) | `20.4 ms/f` (49.0 FPS) | **3.4x** |
| Balanced (`--quality medium`) | `384 x 224` | 30 | `150.5 ms/f` (6.6 FPS) | `42.9 ms/f` (23.3 FPS) | **3.5x** |
| Showcase PNG (`--quality ultra`) | `960 x 540` | 56 | `1,710 ms` | `437.7 ms` | **3.9x** |

End-to-end 1080p Sixel PTY (`1916x1056`, GCC 16 1T, `foot` protocol): `sky --quality low` runs at `5.0 FPS` (`219 KB/frame`), `sky` default runs at `2.5 FPS` (`190 KB/frame`), and live `CSI 14 t` window resizes (`960x1080 -> 1920x1080`) refit cleanly in-place with zero ghost pixels.
