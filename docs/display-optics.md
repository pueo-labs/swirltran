# Display Physics & Optics Guide (OLED, CRT, Vector Scope, and LCD)

`swirltran` is built to look luminous across four fundamentally different display
technologies, from 1970s electron-beam cathode-ray tubes and Tektronix storage
oscilloscopes to 2026 4K OLED monitors and daylight matte IPS laptops. Every optical
transform lives in 100% standard Fortran 2018 (`src/core/swirltran_palette.f90` and
`src/term/swirltran_render.f90`) with zero external shader libraries and zero hot-loop
allocations.

Select any display optics profile at launch with `--display oled|crt|vector|lcd`, or
press **`d`** live inside `--art` or `--interactive` to cycle optics on the fly while
the PDE solver keeps running.

## Side-by-Side Comparison on Identical Jovian Turbulence (`--preset jupiter`)

The three frames below come from the exact same `160x96` barotropic beta-plane Great
Red Spot and Rhines zonal-jet state, rendered through three distinct physical display
models in pure Fortran 2018:

| `--display oled` (`amber`, true `[0,0,0]` black) | `--display crt` (`amber`, beam bloom + scanlines) | `--display vector` (`p31`, Tektronix scope) |
|---|---|---|
| ![swirltran Jupiter OLED true-black phosphor render](media/swirltran-jupiter.png) | ![swirltran Jupiter CRT halation and scanlines render](media/swirltran-jupiter-crt.png) | ![swirltran Jupiter Tektronix vector storage-tube render](media/swirltran-jupiter-vector.png) |

## 1. Self-Emissive OLED & MicroLED (`--display oled`, default)

- **Physics of the panel:** each OLED subpixel emits its own light and turns completely
  off at zero luminance (`~0.000 nits`, infinite static contrast). However, because the
  human Contrast Sensitivity Function (CSF) follows the logarithmic Weber-Fechner law,
  poorly calibrated dark ramps expose near-black posterization and black crush right
  above RGB 0.
- **How `swirltran` optimizes for OLED:**
  - All 6 sequential OKLab themes (`amber`, `green`, `p31`, `p39`, `thermal`, `ice`)
    start at exact `[0, 0, 0]` (`idx256 = 16`, pixel completely off on OLED).
  - Ramps step linearly in perceptual OKLab lightness `L` (cube-root luminance), keeping
    adjacent perceptual steps below `max_jnd = 0.0074` (well below the CSS Color 4
    just-noticeable-difference threshold of `0.02`, including the continuous-hue OKLab
    `thermal` spiral) so wisps emerge smoothly from true black without banding or crush.
  - On 256-color and Sixel terminals, ordered 4x4 Bayer and Interleaved Gradient Noise (IGN)
    dithering (`--dither` / `--no-dither`) breaks up palette quantization bands cleanly.
  - Zero artificial blur or scanline darkening: HiDPI/4K OLED panels (`--scale ultra` or
    `--scale auto` up to `640x384`) display every fine Kelvin-Helmholtz filament and
    fluorescent RK2 Lagrangian drifter with razor micro-contrast.

## 2. Cathode-Ray Tubes & Electron-Beam Phosphor (`--display crt`)

- **Physics of an electron-beam CRT:** high-voltage electrons (`10-30 kV`) focused into
  a 2D Gaussian beam spot $J(r) = J_0 \exp(-r^2 / 2\sigma^2)$ excite crystalline
  phosphors behind thick faceplate glass:
  - **Space-charge blooming & faceplate TIR halation:** intense electron beam currents
    repel radially and isotropically illuminate phosphor grains; light reflecting inside
    the thick glass faceplate via total internal reflection (TIR) wraps bright vortex
    cores in a soft luminous halo.
  - **Current-dependent scanline width:** on a real CRT raster, dark scan rows leave
    crisp inter-line gaps, while high-current bright regions physically widen the electron
    spot and fuse across adjacent scanlines.
  - **Authentic phosphor decay & CIE 1931 chemistry:** `swirltran` assigns each tube
    theme its physical afterglow time constant (`P31` `ZnS:Cu` fast oscilloscope
    `130 ms`; `P1` `Zn2SiO4:Mn` classic green `220 ms`; `P3` `ZnBeSiO4:Mn` warm amber
    `240 ms`; `P39` `Zn2SiO4:Mn,As` long-persistence radar `550 ms`), applied BEFORE
    optical halation so afterglow wakes bloom naturally too.
- **How `--display crt` models this in pure Fortran:**
  1. Dual-radius TIR faceplate halation (`swirltran_palette.f90`): tight 5-tap Gaussian core
     bloom (`[1, 4, 6, 4, 1]/16`) plus wide-radius secondary faceplate scatter on highlight
     excess (`e > 0.42`).
  2. Physical luminance-modulated scanlines `1 - 0.22 * (1 - e)^1.5` on even rows
     (dark troughs show crisp raster texture; incandescent cores swell seamlessly).
  3. Subtle `0.020` aluminized faceplate phosphor floor and `1 - 0.12 * (rx^2 + ry^2)`
     off-axis electron deflection falloff toward the tube corners.

## 3. Analog Vector & Storage-Tube Oscilloscopes (`--display vector`)

- **Inspiration:** Tektronix 4010 direct-view bistable storage tubes and 1970s NASA
  flight-dynamics vector scopes.
- **How `--display vector` models this in pure Fortran:**
  - Blends fluid intensity with centered finite-difference spatial gradient energy
    `1 - exp(-5 * |grad f|)` so shear layers, shock fronts, Kelvin-Helmholtz cat's eyes,
    and Rossby wave crests ignite like high-voltage phosphor filaments on pitch-black
    glass, wrapped in a tight 3-tap `[1, 2, 1]/4` beam focus halo and `e^0.82` core
    incandescence.
  - Try `swirltran kh --theme p31 --display vector`
    or `swirltran jupiter --theme p39 --display vector`.

## 4. Matte IPS / VA Laptop LCDs in Daylight (`--display lcd`)

- **Physics of transmissive LCDs:** liquid crystals leak backlight (`0.3-1.2 nits` black
  floor, `1000:1-1500:1` native contrast), which washes out low-luminance details in
  bright offices or lecture halls.
- **How `--display lcd` compensates:**
  - Applies a BT.1886-inspired lifted shadow toe (`0.85 * v^0.82 + 0.15 * smoothstep(v)`,
    symmetric around `0.5` for diverging `anomaly`), raising faint smoke wisps and dark
    zonal shear bands cleanly above backlight bleed while pinning `0.0` and `1.0` exact.

## Per-Tube Phosphor Chemistry Reference

| Theme | Phosphor | Chemistry | Approximate CIE 1931 `(x, y)` | Peak Wavelength | `swirltran` Afterglow |
|---|---|---|---|---:|---:|
| `amber` | P3 | `ZnBeSiO4:Mn` | `(0.540, 0.420)` | `~602 nm` | `240 ms` |
| `green` | P1 | `Zn2SiO4:Mn` (Willemite) | `(0.208, 0.704)` | `~525 nm` | `220 ms` |
| `p31` | P31 | `ZnS:Cu` | `(0.287, 0.521)` | `~530 nm` | `130 ms` |
| `p39` | P39 | `Zn2SiO4:Mn,As` | `(0.195, 0.697)` | `~525 nm` | `550 ms` |
| `thermal` | Sequential | Continuous-hue OKLab spiral (`L: 0.0 -> 0.96`) | Perceptual blue-to-incandescent | Wide | `180 ms` |
| `ice` | Sequential | Cyan-white OKLab (`L: 0.0 -> 0.96`) | Optical-depth cloud/wave | Wide | `180 ms` |
| `anomaly` | Diverging | Symmetric OKLab (`L_mid = 0.05`) | Dual amber/cyan around `0.5` | Wide | `210 ms` |
