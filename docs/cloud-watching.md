# Cloud Watching & Ambient Sky Worlds (`swirltran sky`, `nightsky`, `ocean`)

Ground-level ambient nature watching in 100% standard Fortran 2018. Stand on a coastal overlook, alpine ridge, green meadow, tropical lagoon, or open desert to watch seven WMO cloud families drift overhead, step under dancing Northern Lights mirrored in a sub-Arctic fjord, or gaze across sunlit open-ocean swells, with optional 100% pure-Fortran generative ambient music (`--sound` / live `x` key).

> **Scope and honesty note:** `sky`, `nightsky`, and `ocean` render **synthetic procedural volumetric clouds, thermospheric aurora curtains, and dispersive deep-water gravity waves** for quiet ambient observation. They are **not** numerical weather, magnetospheric MHD, or tsunami forecasts. Use `swirltran --demo clouds` (Boussinesq moist convection), `swirltran mhd` / `mhdblast3d` (Flux-CT MHD), and `swirltran runup` (Audusse 2004 shallow-water run-up) for those solvers.

## Quick start

```sh
swirltran sky                      # Quiet fullscreen coastal sky (no HUD by default)
swirltran cloudwatch               # Alias for swirltran sky
swirltran cloudrace                # Fast high-wind cloud-racing preset
swirltran sky --sound              # Cloud Watching with pure-Fortran generative ambient music
swirltran nightsky                 # Act XXVIII: Northern Lights & Milky Way over a sub-Arctic fjord
swirltran ocean                    # Act XXIX: Open-ocean dispersive swells & backlit emerald crests
swirltran soundtrack sky --seconds 30 --out ambient.wav  # Render offline pure-Fortran WAV soundtrack
swirltran sky --quality low        # Potato PC / SSH mode (compact Sixel, faster marching)
swirltran sky --quality ultra      # High-step raymarch & up to 4K Kitty / 192-color Sixel
swirltran vibe calm                # Serene multi-hour ambient deck (includes sky, nightsky, and ocean)
```

Cloud Watching, Northern Lights, and Open Ocean automatically negotiate native Sixel or Kitty pixel graphics on capable terminals (`foot`, Kitty, Ghostty, WezTerm, iTerm2, XTerm) via live pure-Fortran `DA1` + `CSI 14 t` probing, and fall back cleanly to 24-bit half-blocks or Braille on plain terminals (`--gfx half` or `--gfx plain`).

## Visual gallery (click any image for full resolution)

| Animated 98 s drift & buoyant evolution (`640x360` GIF) | Late Morning · WMO *Cumulus humilis* (`960x540` PNG) |
|---|---|
| [![Animated 28-frame coastal Cumulus humilis drift and slow vertical evolution](media/swirltran-sky-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky.gif) | [![Late morning coastal Cumulus humilis with flat LCL condensation bases, sunlit cauliflower tops, high cirrus wisps, and a calm Pacific horizon](media/swirltran-sky.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky.png) |

| Alpine Ridge · Stationary *Altocumulus lenticularis* (`960x540` PNG) | Green Meadow · *Cumulonimbus incus* Thunderhead (`960x540` PNG) |
|---|---|
| [![Golden hour snow-capped alpine peaks with stationary orographic lee-wave Altocumulus lenticularis stacks and mirror lake reflection](media/swirltran-sky-alpine.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky-alpine.png) | [![Sun-dappled green meadow beneath a towering Cumulonimbus incus thunderhead with sheared anvil top and flanking cumulus](media/swirltran-sky-anvil.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky-anvil.png) |

| Midday · *Cumulus & Cirrus* (`960x540` PNG) | Dawn · *Coastal Stratocumulus* (`960x540` PNG) |
|---|---|
| [![Midday Cumulus mediocris cauliflower domes with 9.4 km high-altitude cirrus filaments over the ocean](media/swirltran-sky-cumulus-cirrus.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky-cumulus-cirrus.png) | [![Dawn broken marine Stratocumulus rolls with warm sunlit breaks over a calm ocean](media/swirltran-sky-stratocumulus.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky-stratocumulus.png) |

| Twilight Dusk · *Cumulus humilis* alpenglow (`960x540` PNG) | Northern Lights · Sub-Arctic Fjord (`swirltran nightsky`) |
|---|---|
| [![Twilight dusk coastal sky with setting sun over a distant headland, coral-lit cumulus puffs, and golden ocean wave glitter](media/swirltran-sky-dusk.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-sky-dusk.png) | [![Animated 24-frame Aurora Borealis curtains with 557.7 nm emerald lower border, 630.0 nm crimson-violet upper rays, pinpoint stars, and fjord reflections](media/swirltran-nightsky-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-nightsky.gif) |

| Open-Ocean Dispersive Swells (`swirltran ocean`) | Open-Ocean Still · Golden Sunset (`960x540` PNG) |
|---|---|
| [![Animated 24-frame dispersive deep-water ocean swells with Fresnel sky reflection and backlit emerald wave crests](media/swirltran-ocean-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-ocean.gif) | [![Golden sunset over rolling deep-water dispersive Pacific swells with seamless horizon and backlit translucent wave crests](media/swirltran-ocean.png)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-ocean.png) |

## Interactive controls

All three ambient worlds start quietly with no HUD. Press `h` or `?` at any time to reveal the key legend.

| Key / Input | Action |
|---|---|
| `Space` | Pause / resume simulated time (`sim_time_s` freezes completely) |
| `m` | Cycle primary state: 7 cloud families (`sky`), 3 aurora levels (`nightsky`), or 3 sea states (`ocean`) |
| `l` | Cycle landscape: *Pacific Coast*, *Alpine Ridge*, *Green Meadow*, *Tropical Lagoon*, *Open Desert* (`sky`); *Sub-Arctic Fjord*, *Alpine Tarn*, *Boreal Ridge* (`nightsky`) |
| `v` or `+` | Cycle lighting / time of day (*Dawn*, *Late Morning*, *Midday*, *Golden Hour*, *Twilight Dusk*; *Midnight*, *Twilight*, *Moonlit*; *Golden Sunset*, *Silver Moonrise*, *Trade-Wind Noon*, *Blue-Hour Dusk*) |
| `w` | Cycle wind speed in `sky` (*Calm 6 m/s*, *Breeze 11.5 m/s*, *Cloud-Racing Gale 24 m/s*) |
| `x` | Toggle optional 100% pure-Fortran generative ambient music on/off (automatically matches current world mood) |
| `[` / `]` | Slow down or speed up playback (`0.25x` to `32x`) |
| Arrow keys / `WASD` / mouse drag | Look around the sky or horizon (yaw and pitch); camera motion never advances `sim_time_s` |
| `u` | Cycle adaptive quality preset (`auto`, `low`, `medium`, `high`, `ultra`) |
| `a` | Toggle scene lock (unlock to browse all 29 Studio worlds) |
| `s` | Save a truecolor PNG screenshot (verified CRC-32) |
| `h` / `?` | Toggle quiet placard / control legend |
| `Ctrl-L` | Re-query terminal window pixel size and redraw |
| `q` | Quit cleanly (stops ambient audio child process if running) |

## Rendering model, audio synthesis, and determinism

Implemented in `src/core/swirltran_sky.f90` (Suite #53 `check_sky`), `src/core/swirltran_nightsky.f90` (Suite #54 `check_nightsky`), `src/core/swirltran_ocean.f90` (Suite #55 `check_ocean`), and `src/core/swirltran_audio.f90` (Suite #56 `check_audio`):

1. **Seven WMO cloud families & five landscapes (`swirltran_sky`):** At `sky_init`, two compact periodic `32^3` 3D Perlin-Worley cauliflower lookup tables (~256 KB total, L2-cache resident) are baked purely from `seed`. Cloud extinction supports *Cumulus humilis*, *Cumulus & Cirrus*, *Coastal Stratocumulus*, stationary orographic lee-wave *Altocumulus lenticularis* (stationary almond caps with visible laminar streamline flow passing through), *Altocumulus mackerel* wavelets, high-altitude *Cirrus uncinus*, and towering *Cumulonimbus incus* thunderheads with downwind-sheared flat anvils, plus moving 2D cloud shadows projected onto sea and land and an extra near-field detail octave for overhead clouds (`< 4.8 km`).
2. **Northern Lights & Milky Way (`swirltran_nightsky`):** Marches volumetric geomagnetic ribbons across a curved thermospheric shell (`105..275 km` above `R_EARTH = 6371 km`) with authentic 557.7 nm OI emerald lower borders, fine vertical field-aligned rays, and 630.0 nm crimson-violet tops against pinpoint Planck blackbody stars, a galactic Milky Way dust rift, snow-dusted fjord peaks, and rippled mirror water reflections.
3. **Open-Ocean Dispersive Swells (`swirltran_ocean`):** Marches an 8-train directional deep-water gravity wave spectrum (`omega^2 = g * k`) with steepened crests, 3-step binary root refinement, distance-damped seamless horizon blending, analytical multi-directional capillary facets, Schlick Fresnel sky reflections, backlit emerald-turquoise crest translucency, and 4-octave domain-warped sea-foam lace.
4. **100% Pure-Fortran Generative Ambient Music (`swirltran_audio`):** Offline standard Fortran 2018 DSP synthesizing 44.1 kHz 16-bit stereo RIFF/WAVE soundscapes (`sky-lydian`, `aurora-shimmer`, `ocean-surf`, `cosmos-drone`, `zen-pentatonic`) with detuned modal harmonic pads, crystalline generative bell chimes, Paul Kellet 3-pole pink noise sculpted into breeze or rolling ocean surf, breathing low-pass filter, 4-tap stereo Schroeder feedback reverb, equal-power loop crossfade, and soft `tanh` limiting. `src/core/swirltran_audio.f90` contains zero OS calls; optional live playback (`--sound` / live `x`) plays the generated WAV cleanly through the host audio player (`pw-play`, `paplay`, `aplay`, or `afplay`) via `src/term/swirltran_tty.f90` with guaranteed cleanup on exit.
5. **Playback and view invariance:** Stepping 100 times at `1x` and stepping 10 times at `10x` land on the exact same `sim_time_s` and produce bit-identical RGB pixels across `sky`, `nightsky`, and `ocean`. Panning or tilting the camera never modifies `sim_time_s`.

### Marine light

At balanced quality or higher, the direct light on water follows the
clouds crossing the sun or moon. See the [same-clock comparison](ocean-light.md)
for the reflection model, timing data and limits of this experiment.

## WMO Cloud Atlas references

- [WMO International Cloud Atlas: Cumulus](https://cloudatlas.wmo.int/en/clouds-definitions-cumulus.html)
- [WMO International Cloud Atlas: Cumulus humilis](https://cloudatlas.wmo.int/en/species-cumulus-humilis.html)
- [WMO International Cloud Atlas: Stratocumulus](https://cloudatlas.wmo.int/en/clouds-definitions-stratocumulus.html)
- [WMO International Cloud Atlas: Cirrus](https://cloudatlas.wmo.int/en/clouds-definitions-cirrus.html)

## Visual assessment and known realism gaps

Visual inspection of all rendered `960x540` PNGs and animated GIFs confirmed flat LCL cloud bases, sunlit cauliflower domes, smooth lee-wave lenticularis stacks over snow-capped alpine peaks, towering supercell anvils over sun-dappled meadows, razor-crisp emerald-to-violet aurora ribbons mirrored in fjord water, and seamless dispersive ocean swells with organic sea-foam lace. Honest remaining gaps for future waves:

1. **Crepuscular rays and rain virga:** Moving 2D cloud shadows are now projected onto sea and land, and an extra near-field detail octave sharpens overhead clouds (`< 4.8 km`), but volumetric god-rays and rain curtains beneath *Cumulonimbus* cloudbases are not yet traced.
2. **Live local-sounding clouds:** Cloud layers remain deterministic procedural models rather than ingested radiosonde/METAR ceiling layers.
3. **Sixel 1080p frame pacing on 1 thread:** At full `1916x1056` Sixel output on a single ARM64 core, Sixel quantization and RLE encoding itself takes ~135 ms/frame alongside raymarching; multi-core Flang builds (`bash tools/swirlmark.sh --install-fast`) parallelize `sky`, `nightsky`, and `ocean` across all host CPU cores.

## Measured performance (ARM64 Linux)

Measured on the local ARM64 Linux host (`GCC 16.2 -O3 -march=native` single-threaded vs `LLVM Flang 22.1 -O3 -mcpu=native -fdo-concurrent-to-openmp=host` multi-core, zero OpenMP directives in source):

| Tier / Workload | Internal Render | Ray Steps | GCC 16 (1T) Kernel | Flang 22 (Multi-Core `do concurrent`) | Speedup |
|---|---|---|---|---|---|
| Potato (`--quality low`) | `288 x 168` | 24 | `70.1 ms/f` (14.3 FPS) | `20.4 ms/f` (49.0 FPS) | **3.4x** |
| Balanced (`--quality medium`) | `384 x 224` | 30 | `150.5 ms/f` (6.6 FPS) | `42.9 ms/f` (23.3 FPS) | **3.5x** |
| Showcase PNG (`--quality ultra`) | `960 x 540` | 56 | `1,710 ms` | `437.7 ms` | **3.9x** |

End-to-end 1080p Sixel PTY (`1916x1056`, GCC 16 1T, `foot` protocol): `sky --quality low` runs at `5.0 FPS` (`219 KB/frame`), `sky` default runs at `2.5 FPS` (`190 KB/frame`), and live `CSI 14 t` window resizes (`960x1080 -> 1920x1080`) refit cleanly in-place with zero ghost pixels.
