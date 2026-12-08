# 3D Global Weather Viewer & Planetary Disasters (`swirltran earth`)

`swirltran earth` (aliases: `swirltran weather`, `swirltran globe`) is a 100% pure standard Fortran 2018 planetary weather viewer running directly in your terminal or exporting up to **4K UHD (`3840x2160`)** PNGs with zero external map files, fonts, shaders, or libraries.

| Global Weather Viewer (`swirltran earth`) | Planetary Disasters (`swirltran earth --disaster all`) |
|---|---|
| ![swirltran 3D Spinning Earth Global Weather Viewer](media/swirltran-earth-globe.png) | ![swirltran 3D Earth Planetary Disasters](media/swirltran-earth-disasters.png) |

## Quickstart

```sh
swirltran earth                              # 3D spinning Earth (Williamson Rossby-Haurwitz jets + cyclones)
swirltran earth --proj map --layer clouds    # 2D equirectangular World Map, IR satellite clouds
swirltran earth --disaster meteor            # launch directly into an Asteroid Impact Lamb shockwave
swirltran earth --disaster all               # unleash 5 simultaneous planetary disasters
swirltran earth --4k earth_4k.png            # export silky 3840x2160 pure-Fortran 3D Earth wallpaper
swirltran earth my_era5_grid.npy             # drape any local global .npy/.csv/.asc/SWRLPK01 onto the 3D globe
```

## Verified Spherical Atmospheric Physics (`test/check_earth.f90`)

- **Exact Williamson et al. (1992) Test Case 6 Rossby-Haurwitz (1940) Wave:** analytical non-divergent planetary jet stream (`div_S(u, v) = 1.27e-10`, exact analytical vorticity `zeta = lap_S(psi)` within `2.15e-10`).
- **Exact Spherical Coriolis (`f(phi) = 2 * Omega * sin(phi)`):** Northern Hemisphere cyclones spin counter-clockwise (`zeta > 0`); Southern Hemisphere cyclones spin clockwise (`zeta < 0`).
- **4 Live Atmospheric Layers (`l` key):** Wind Jets (`m/s`), Advected IR Clouds + ITCZ + spiral cyclone decks, 2m Global Temperature (`C`), and Relative Vorticity (`s^-1`), plus 560 RK2 spherical wind streamlines (`o` key).
- **Built-in Pure-Fortran World Coastlines:** vectorized continental polygons rendered at HiDPI 1-pixel sharpness with atmospheric sapphire Rayleigh limb glow, day/night solar terminator, and 30-degree lat/lon graticule (`g` key).

## SimCity-Style Planetary Disasters (`1..6`, `x`, `c`)

Press **`1`..`6`** live to unleash physically modeled disasters right at the coordinates you are viewing (up to 6 active simultaneously):

| Key | CLI `--disaster` | Physical Effect |
|---|---|---|
| `1` | `hurricane` | **Cat-5 Hypercane:** `95 m/s` hemispheric-signed super-vortex with dark clear eye and eyewall cloud deck |
| `2` | `meteor` | **Asteroid Impact:** spherical Lamb acoustic-gravity shockwave expanding at `310 m/s` to the antipode and back + `+48 C` thermal dome |
| `3` | `volcano` | **Supervolcano Eruption:** incandescent caldera + downwind stratospheric ash ribbon sheared by the jet + `-18 C` volcanic winter cooling |
| `4` | `polar` | **Polar Vortex Collapse:** Sudden Stratospheric Warming amplifying Rossby-Haurwitz jets (`+65%`) and plunging Arctic cold lobes into mid-latitudes |
| `5` | `solar` | **Carrington X45 Solar Storm:** shimmering emerald-violet geomagnetic auroral curtains expanding down to `35 deg` latitude in both hemispheres |
| `6` | `tsunami` | **Mega-Tsunami Ring:** concentric deep-ocean gravity wave train (`200 m/s`) racing across open oceans and physically stopped at land coastlines |
| `x` | `all` | **Mystery Random Disaster** (or `all` from CLI for 5 simultaneous disasters) |
| `c` | - | **Clear Disasters:** restore calm Rossby-Haurwitz baseline climate |

## Live Controls

- **`p`**: Toggle **3D Spinning Globe** <-> **2D Equirectangular World Map**
- **`l`**: Cycle **Wind Jets -> IR Clouds -> Temp 2m -> Vorticity** (+ loaded **Dataset**)
- **`Arrows` or Mouse Left-Drag**: Spin longitude and tilt latitude anywhere on Earth (`a` toggles auto-spin)
- **`t` / `d`**: Cycle 7 OKLab palettes (`thermal`, `ice`, `amber`, `p31`, `p39`, `green`, `anomaly`) & 4 display optics (`oled`, `crt`, `vector`, `lcd`)
- **`o` / `g`**: Toggle spherical wind streamlines / 30-deg lat-lon graticule
- **`h`**: Cycle Auto-Hiding Cinema HUD (Auto-Hide 4s -> Pinned -> Zen Hidden)
- **`Space` / `.` / `s` / `q`**: Pause / single-step / save HiDPI `earth_snap.png` / clean quit

## Viewing Real Live Global Weather (Zero Network in Fortran)

The Fortran core performs zero network calls. Use the optional Python adapter hub (`tools/swirltran_fetch.py`, strictly outside `fpm build`) to fetch real-time free zero-key global weather via Open-Meteo or convert WeatherBench 2 / ERA5 / NOAA GFS grids into a verified `SWRLPK01` pack:

```sh
python tools/swirltran_fetch.py fetch open-meteo-global --field wind_speed_10m --out data/earth_live
swirltran earth data/earth_live
```
