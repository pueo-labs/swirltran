# Visual Gallery and Phosphor Themes

Every image and animation below is computed directly by `swirltran`'s pure Fortran 2018
solvers and public-data engines, colored through its perceptual OKLab phosphor pipeline
(`max_jnd = 0.0049`, starting from exact `[0, 0, 0]` pixel-off OLED black), and written
directly by its zero-dependency Fortran PNG/APNG encoder
(`fpm run --profile release -- --capture-readme`, verified with `--verify-png`).

## 2026+ Pure-Fortran TUI Studio (`swirltran play`)

![swirltran 1.0 pure-Fortran Studio Command Palette and status bar](media/swirltran-studio-tui.png)

## Live Motion in 100% Pure Fortran (24-bit Animated PNG)

| P3 Amber phosphor smoke (`--demo smoke --theme amber`) | Kelvin-Helmholtz billows (`--preset kh --theme thermal`) |
|---|---|
| ![swirltran P3 amber phosphor smoke animation](media/swirltran-smoke-anim.png) | ![swirltran Kelvin-Helmholtz animated billow roll-up](media/swirltran-kh-anim.png) |

| Rayleigh-Taylor mushroom plumes (`--preset rt --theme p31`) | Gulf Stream double-gyre + drifters (`--preset gyre --particles`) |
|---|---|
| ![swirltran Rayleigh-Taylor animated mushroom plumes](media/swirltran-rt-anim.png) | ![swirltran Gulf Stream double-gyre animated jet and drifters](media/swirltran-gyre-anim.png) |

| Jupiter Great Red Spot & Rhines jets (`--preset jupiter --particles`) | Real NOAA HURDAT2 Hurricane Patricia (`EP202015`, `185 kt / 872 hPa`) |
|---|---|
| ![swirltran Jupiter Great Red Spot and Rhines zonal jets animation](media/swirltran-jupiter-anim.png) | ![swirltran NOAA HURDAT2 Hurricane Patricia animated Holland 1980 track](media/swirltran-patricia-anim.png) |

*Generated directly by `src/core/swirltran_png.f90` (`apng_begin` / `apng_add_field_frame` / `apng_finish`, zero external image libraries) from `swirltran_smoke`, `swirltran_kh`, `swirltran_rt`, `swirltran_gyre`, `swirltran_jupiter` + `swirltran_particles`, and verbatim NOAA NHC HURDAT2 best-track data via `swirltran_hurdat` (Holland 1980 gradient-wind vortex + radar track trail).*

## Solver and Preset Captures

| Amber phosphor smoke (`--demo smoke --theme amber`) | Green phosphor smoke (`--demo smoke --theme green`) |
|---|---|
| ![swirltran amber phosphor smoke](media/swirltran-amber.png) | ![swirltran green phosphor smoke](media/swirltran-green.png) |

| Rayleigh-Benard thermal plumes (`--preset thermal`) | Moist cumulus cloud towers (`--demo clouds --theme ice`) |
|---|---|
| ![swirltran thermal convection plumes](media/swirltran-thermal.png) | ![swirltran moist cumulus clouds](media/swirltran-clouds.png) |

| von Karman vortex street (`--preset karman`) | Barotropic beta-plane vorticity (`--preset cyclone`) |
|---|---|
| ![swirltran von Karman vortex street](media/swirltran-karman.png) | ![swirltran beta-plane cyclone vorticity](media/swirltran-cyclone.png) |

| Kelvin-Helmholtz breaking billows (`--preset kh --theme thermal`) | Rayleigh-Taylor mushroom plumes (`--preset rt --theme amber`) |
|---|---|
| ![swirltran Kelvin-Helmholtz cat's-eye billows](media/swirltran-kh.png) | ![swirltran Rayleigh-Taylor mushroom plumes](media/swirltran-rt.png) |

| Fujiwhara twin-cyclone merger (`--preset fujiwhara --theme p31`) | Rotating shallow-water interference (`--preset shallow-water --theme ice`) |
|---|---|
| ![swirltran Fujiwhara twin-cyclone spiral merger](media/swirltran-fujiwhara.png) | ![swirltran rotating shallow-water waves](media/swirltran-swe.png) |

| Gulf Stream ocean double-gyre + drifters (`--preset gyre --particles --theme thermal`) | Jupiter banded jets & Great Red Spot (`--preset jupiter --particles --theme amber`) |
|---|---|
| ![swirltran Gulf Stream ocean double-gyre with Lagrangian drifters](media/swirltran-gyre.png) | ![swirltran Jupiter Great Red Spot and zonal jets with drifters](media/swirltran-jupiter.png) |

## Perceptual OKLab Phosphor Palettes

![swirltran OKLab phosphor palettes](media/swirltran-palettes.png)

Top to bottom:
1. `amber` (P3 warm amber phosphor, default, `240 ms` CRT afterglow, `[0,0,0]` OLED black)
2. `green` (P1 classic green phosphor, `220 ms` CRT afterglow, `[0,0,0]` OLED black)
3. `p31` (bright high-contrast green oscilloscope phosphor, `130 ms` CRT afterglow, `[0,0,0]` OLED black)
4. `p39` (long-persistence green radar phosphor, `550 ms` CRT afterglow, `[0,0,0]` OLED black)
5. `thermal` (sequential cool-to-warm luminance ramp, `180 ms` afterglow, `[0,0,0]` OLED black)
6. `ice` (cloud/condensate cyan-white optical-depth ramp, `180 ms` afterglow, `[0,0,0]` OLED black)
7. `anomaly` (symmetric diverging ramp around neutral midpoint `t = 0.5`, `210 ms` symmetric persistence)

Inspect every palette's lightness endpoints and peak OKLab chroma directly in your
terminal with `fpm run -- --palette-test`, compare OLED, CRT halation/scanlines,
Tektronix vector storage-tube, and IPS LCD optics in [docs/display-optics.md](display-optics.md)
(`--display oled|crt|vector|lcd`, live `d` key), or launch the endless 12-act CRT/OLED
museum exhibition with `COLORTERM=truecolor fpm run --profile release -- --art --scale auto`.
