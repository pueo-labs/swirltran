# Visual Gallery and Phosphor Themes

Every image and animation below is computed directly by `swirltran`'s pure Fortran 2018
solvers, colored through its perceptual OKLab phosphor pipeline (`max_jnd = 0.0049`), and
written directly by its zero-dependency Fortran PNG/APNG encoder
(`fpm run --profile release -- --capture-readme`, verified with `--verify-png`).

## Live Motion in 100% Pure Fortran (Animated PNG)

| Kelvin-Helmholtz billow roll-up (`--preset kh --theme thermal`, 18-frame APNG) | Gulf Stream double-gyre + drifters (`--preset gyre --particles --theme thermal`, 18-frame APNG) |
|---|---|
| ![swirltran Kelvin-Helmholtz animated billow roll-up](media/swirltran-kh-anim.png) | ![swirltran Gulf Stream double-gyre animated jet and drifters](media/swirltran-gyre-anim.png) |

*Generated directly by `src/core/swirltran_png.f90` (`apng_begin` / `apng_add_field_frame` / `apng_finish`, zero external image libraries) from `src/core/swirltran_kh.f90` (`Ri = 0.04 < 1/4`, Miles-Howard instability) and `src/core/swirltran_gyre.f90` + `src/core/swirltran_particles.f90` (Stommel 1948 / Munk 1950 barotropic ocean gyre + RK2 Lagrangian drifters).*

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

| Kelvin-Helmholtz breaking billows (`--preset kh --theme thermal`) | Fujiwhara twin-cyclone merger (`--preset fujiwhara --theme p31`) |
|---|---|
| ![swirltran Kelvin-Helmholtz cat's-eye billows](media/swirltran-kh.png) | ![swirltran Fujiwhara twin-cyclone spiral merger](media/swirltran-fujiwhara.png) |

| Rotating shallow-water interference (`--preset shallow-water --theme ice`) | Gulf Stream ocean double-gyre + drifters (`--preset gyre --particles --theme thermal`) |
|---|---|
| ![swirltran rotating shallow-water waves](media/swirltran-swe.png) | ![swirltran Gulf Stream ocean double-gyre with Lagrangian drifters](media/swirltran-gyre.png) |

## Perceptual OKLab Phosphor Palettes

![swirltran OKLab phosphor palettes](media/swirltran-palettes.png)

Top to bottom:
1. `amber` (P3 warm amber phosphor, default)
2. `green` (P1 classic green phosphor)
3. `p31` (brighter high-contrast green data-display phosphor)
4. `p39` (long-persistence green phosphor)
5. `thermal` (sequential cool-to-warm luminance ramp)
6. `ice` (cloud/condensate cyan-white optical-depth ramp)
7. `anomaly` (symmetric diverging ramp around neutral midpoint `t = 0.5`)

Inspect every palette's lightness endpoints and peak OKLab chroma directly in your
terminal with `fpm run -- --palette-test`, or launch the endless 10-act CRT museum
exhibition with `COLORTERM=truecolor fpm run --profile release -- --art --scale auto`.
