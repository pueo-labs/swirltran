# 3D Global Weather Viewer & Planetary Disasters (`swirltran earth`)

`swirltran earth` (aliases: `swirltran weather`, `swirltran globe`) is a 100% pure standard Fortran 2018 planetary weather viewer running directly in your terminal or exporting up to **4K UHD (`3840x2160`)** PNGs with zero external map files, fonts, shaders, or libraries.

| Real global weather · `earth scenarios/global_weather_sample` | Hurricane Katrina (2005) · `earth --storm KATRINA` |
|---|---|
| [![Real Open-Meteo global wind, cloud cover, and 2m temperature on a rotating Blue Marble globe](media/swirltran-earth-globe-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-globe.gif) | [![Real NOAA NHC HURDAT2 Hurricane Katrina 2005 best track and Holland 1980 vortex over the Gulf of Mexico](media/swirltran-earth-disasters-preview.gif)](https://raw.githubusercontent.com/pueo-labs/swirltran/main/docs/media/swirltran-earth-disasters.gif) |

Click either animation for the 1152 x 720 loop. For a static view, see [real global weather](media/swirltran-earth-globe.png) or [Hurricane Katrina (2005)](media/swirltran-earth-disasters.png).

## Quickstart

```sh
swirltran earth scenarios/global_weather_sample   # 3D Blue Marble Earth with bundled Open-Meteo global weather
swirltran earth --prognostic baroclinic           # True 2-layer Phillips baroclinic cyclogenesis & warm/cold fronts
swirltran earth --prognostic galewsky             # True prognostic spherical SWE: Galewsky (2004) barotropic jet roll-up
swirltran earth --prognostic williamson5          # True prognostic spherical SWE: 2000m Rockies mountain Rossby wave train
swirltran earth scenarios/global_weather_sample --prognostic open-meteo # Live forecast initialized from Open-Meteo winds
swirltran earth --utc 2026-06-21T19:00:00Z --lon -30 --lat 22 --zoom 1.05 # Spencer (1971) UTC twilight & city lights
swirltran earth --lic --utc 2026-12-21T06:00:00Z  # spherical wind LIC + winter solstice solar terminator
swirltran earth scenarios/global_weather_sample --events scenarios/global_events_sample.nml # weather + seismic/volcanic beacons
swirltran earth --storm KATRINA                   # real NOAA NHC HURDAT2 Hurricane Katrina (2005) on 3D globe
swirltran earth --storm PATRICIA                  # real NOAA NHC HURDAT2 Hurricane Patricia (2015) on 3D globe
swirltran earth --proj map --layer clouds         # 2D equirectangular World Map, cloud deck
swirltran earth --4k earth_4k.png                 # export 3840x2160 3D Earth wallpaper PNG
swirltran earth my_era5_grid.nc                   # drape any local global .nc/.vtk/.npy/.csv/.asc/--fortran-seq/--raw/SWRLPK01 onto the 3D globe
```

## Prognostic Global Spherical Shallow-Water Atmosphere (Waves 48 & 51)

| 1-Layer Galewsky Barotropic Jet (`--prognostic galewsky`) | 2-Layer Phillips Baroclinic Cyclogenesis (`--prognostic baroclinic`) |
|---|---|
| ![Prognostic spherical shallow-water Galewsky 2004 barotropic jet roll-up on the 3D Blue Marble globe](media/swirltran-earth-prognostic.png) | ![2-Layer baroclinic spherical shallow-water Phillips cyclogenesis and warm/cold fronts on the 3D Blue Marble globe](media/swirltran-earth-baroclinic.png) |

Run `swirltran earth --prognostic baroclinic` (2-layer coupled baroclinic cyclogenesis with exact Montgomery potentials, APE -> EKE conversion, and warm/cold fronts) or `galewsky`, `williamson2`, `williamson5`, `williamson6`, or `scenarios/global_weather_sample --prognostic open-meteo` to integrate a true global Sadourny (1975) energy-conserving Arakawa C-grid shallow-water atmosphere directly on the sphere with 5-smooth FFT zonal polar filtering and RK4 time stepping (`src/core/swirltran_sphere_swe.f90`, Suite #45 `test/check_sphere_swe.f90`). Press `w` live in `swirltran earth` to cycle prognostic cases.

## Live 24-Hour Animated Global Weather, USGS Quakes & NASA EONET Hazards (Wave 36)

![3D Blue Marble Earth with live Open-Meteo global weather and real seismic/volcanic hazard beacons](media/swirltran-earth-events.png)

Use the optional zero-API-key downloader (`tools/swirltran_fetch.py`) to pull multi-frame animated global atmosphere loops and live global hazard feeds, then render offline in pure Fortran:

```sh
# One-command latest global weather + live seismic/volcanic events:
python3 tools/swirltran_fetch.py latest --region global --with-events --out data/latest_earth
swirltran earth data/latest_earth --events data/latest_earth/events.nml

# 24-hour animated global wind, clouds, 2m temp & 250 hPa upper-air jet loop:
python3 tools/swirltran_fetch.py fetch open-meteo-earth --hours 24 --upper-air --out data/earth_24h
swirltran earth data/earth_24h

# Live USGS M4.5+ earthquakes (public domain GeoJSON -> Fortran &earth_events namelist):
python3 tools/swirltran_fetch.py fetch usgs-quakes --out data/quakes.nml
swirltran earth data/earth_24h --events data/quakes.nml

# Live NASA EONET v3 active volcanoes, severe storms & wildfires:
python3 tools/swirltran_fetch.py fetch nasa-eonet --out data/eonet.nml
swirltran earth --events data/eonet.nml --proj map
```

## What the spherical tests establish

- **Global Prognostic 1-Layer & 2-Layer Spherical Shallow-Water Dynamical Core (`src/core/swirltran_sphere_swe.f90`, Waves 48 & 51):** Sadourny (1975) / Arakawa-Lamb (1981) energy-conserving staggered Arakawa C-grid solver with exact spherical area weights, 5-smooth mixed-radix Stockham FFT zonal polar filtering (zero mass drift, uniform polar CFL), and RK4 time integration. Suite #45 (`test/check_sphere_swe.f90`) verifies Williamson et al. (1992) Case 2 (`p = 2.04`, `dM/M = 0.00E+00`, `dE/E = 9.74E-14`), Case 5 (5-day 2000 m mountain Rossby wave train, `dM/M = 1.79E-16`, `dE/E = 3.48E-06`), Case 6 (3-day nonlinear Rossby-Haurwitz wave, `dM/M = 2.11E-16`), Galewsky et al. (2004) barotropic jet instability roll-up (`max|v| = 16.90 m/s`, `|zeta| = 1.19E-04 s^-1`), deterministic real Open-Meteo lat-lon prognostic initialization, and the Wave 51 **2-Layer Coupled Baroclinic Core** (`sphere_swe2_t`, `rho_1 / rho_2 = 0.80`, reduced gravity `g' = g(1 - rho_1/rho_2)`): exact discrete thermal-wind balance (`dM1/M1 = 1.67E-16`, `dM2/M2 = 0.00E+00`, `dE/E = 2.17E-16`, `max|v| = 1.08E-12 m/s`) and Phillips (1954) baroclinic cyclogenesis threshold (subcritical `10 m/s` calm vs supercritical `58 m/s` cyclone eruption converting APE into EKE with zero floor repairs).
- The synthetic viewer prescribes the analytic wavenumber-four Rossby-Haurwitz wind from the initial state of Williamson case 6, and `swirltran_earth` also provides a prognostic 4th-order RK4 spherical barotropic absolute-vorticity advector (`earth_step_barotropic`) verified to converge at 2nd order in space (`ratio = 3.97` across `64x32 -> 128x64`) in `check_earth`. `check_earth` tests divergence, signed curl, prognostic spherical transport, solar cloud drop shadows, multi-frame atmosphere interpolation, and `--events` namelist rendering across both 3D Globe and 2D Map.
- **Exact Spherical Coriolis (`f(phi) = 2 * Omega * sin(phi)`):** Northern Hemisphere cyclones spin counter-clockwise (`zeta > 0`); Southern Hemisphere cyclones spin clockwise (`zeta < 0`).
- **4 Live Atmospheric Layers (`l` key):** Wind Jets (`m/s`), Advected IR Clouds + ITCZ + spiral cyclone decks, 2m Global Temperature (`C`), and Relative Vorticity (`s^-1`), plus 960 curved 5-point wind-speed-colored RK2 spherical ribbons (`o` key) and spherical `cos(lat)`-aware wind LIC (`--lic` / `f` key).
- **Earth Viewer v2 (Wave 45):** Spencer (1971) UTC solar declination and subsolar longitude (`--utc YYYY-MM-DDTHH:MM:SSZ`, `u` key steps +2 h), procedural mid-ocean ridges (Mid-Atlantic Ridge, East Pacific Rise, Indian Ocean ridges) and subduction trenches (Mariana, Tonga-Kermadec, Peru-Chile, Aleutian), global population-corridor nightside city lights, cached HiDPI terrain/elevation maps, atmospheric sapphire Rayleigh limb glow, and 30-degree lat/lon graticule (`g` key).

## SimCity-Style Planetary Disasters (`1..6`, `x`, `c`)

Press **`1`..`6`** live to unleash illustrative disaster effects right at the coordinates you are viewing (up to 6 active simultaneously):

| Key | CLI `--disaster` | Physical Effect |
|---|---|---|
| `1` | `hurricane` | **Cat-5 Hypercane:** `95 m/s` hemispheric-signed super-vortex with dark clear eye and eyewall cloud deck |
| `2` | `meteor` | **Asteroid Impact:** spherical Lamb acoustic-gravity shockwave expanding at `310 m/s` to the antipode and back + `+48 C` thermal dome |
| `3` | `volcano` | **Supervolcano Eruption:** incandescent caldera + downwind stratospheric ash ribbon sheared by the jet + `-18 C` volcanic winter cooling |
| `4` | `polar` | **Polar Vortex Collapse:** Sudden Stratospheric Warming amplifying Rossby-Haurwitz jets (`+65%`) and plunging Arctic cold lobes into mid-latitudes |
| `5` | `solar` | **Carrington X45 Solar Storm:** shimmering emerald-violet geomagnetic auroral curtains expanding down to `35 deg` latitude in both hemispheres |
| `6` | `tsunami` | **Mega-Tsunami Ring:** concentric deep-ocean gravity wave train (`200 m/s`) racing across open oceans and masked over land |
| `x` | `all` | **Mystery Random Disaster** (or `all` from CLI for 5 simultaneous disasters) |
| `c` | - | **Clear Disasters:** restore calm Rossby-Haurwitz baseline climate |

The CLI checks projection, layer and disaster names before rendering. A typo produces an error. For example, `--proj map --layer vort` selects the flat vorticity map. On an imported grid, only cells equal to the stored missing code or nonfinite values are missing. The neighboring representable values retain their coverage.

## Live Controls

- **`p`**: Toggle **3D Spinning Globe** <-> **2D Equirectangular World Map**
- **`l`**: Cycle **Wind Jets -> IR Clouds -> Temp 2m -> Vorticity** (+ loaded **Dataset**)
- **`Arrows` or Mouse Left-Drag**: Spin longitude and tilt latitude up to `+/-89.5 deg` poles (`a` toggles auto-spin)
- **`+` / `-` or Mouse Wheel**: Smooth zoom (`0.6x` to `3.5x`) on both 3D Globe and 2D World Map
- **Mouse Click (or Right-Click)**: Click-to-inspect telemetry probe (lat/lon, land/ocean, elevation, wind, temp, clouds) with glowing crosshair reticle (`c` or space click clears)
- **`e` / `r`**: Cycle attached geolocated hazard beacons (`--events`) / reset camera, zoom, and probe
- **`t` / `d`**: Cycle 7 OKLab palettes (`thermal`, `ice`, `amber`, `p31`, `p39`, `green`, `anomaly`) & 4 display optics (`oled`, `crt`, `vector`, `lcd`)
- **`o` / `f` / `g` / `w`**: Toggle 960 curved wind ribbons / spherical wind LIC overlay / 30-deg lat-lon graticule / live prognostic spherical SWE presets (`2-Layer Baroclinic -> Galewsky -> Williamson-5 -> Williamson-6 -> Off`)
- **`u`**: Step UTC solar clock forward by +2 hours (updates Spencer solar declination, subsolar longitude, and nightside city lights)
- **`h`**: Cycle Auto-Hiding Cinema HUD (Auto-Hide 4s -> Pinned -> Zen Hidden)
- **`Space` / `.` / `s` / `q`**: Pause / single-step / save HiDPI `earth_snap.png` / clean quit

## Preview a modeled Open-Meteo snapshot

The application reads local files only. For multi-field animated global atmosphere loops (wind, clouds, 2m temperature, MSLP, and optional `--upper-air` 250 hPa jets), prefer `open-meteo-earth --hours 24` above; for a minimal single-field 24x12 preview, `open-meteo-global` requests [current model conditions](https://open-meteo.com/en/docs). Read the [service terms](https://open-meteo.com/en/terms) before using it. The free endpoint is for non-commercial use. Credit Open-Meteo under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and identify resampling when sharing an image.

```sh
python tools/swirltran_fetch.py fetch open-meteo-global --field wind_speed_10m --out data/earth_live
swirltran earth data/earth_live --headless --frames 1 --proj map --screenshot field.png
swirltran --replay data/earth_live --query-latlon 7.5,-7.5
```

Choose a fresh directory for each snapshot. The tool requires one UTC
valid time, GMT offset zero and matching units for all 288 responses.
A missing row, wrong location, mixed time or unexpected unit prevents
publication. A null or absent value in a complete record becomes NODATA.
The four accepted fields are `wind_speed_10m` (km/h), `temperature_2m`
(degrees Celsius, written as C), `cloud_cover` (%) and `pressure_msl` (hPa).

The 24 by 12 grid samples WGS84 cell centers every 15 degrees. It stores
longitude fastest from 172.5 W to 172.5 E and latitude from 82.5 S to
82.5 N. The provider may return the nearest model center within that
cell. The global bounding box describes outer edges. Metric spacing in
the v1 header is nominal at the equator. Longitude spacing in meters
decreases with latitude. Use the bounding box for coordinates. The
sidecar records the valid time, separate retrieval timestamp and SHA-256
of the 12 raw response bodies concatenated in request order, north first.

The globe displays the first frame and field. The gradient spans the
valid source range, with a constant field at midscale. Longitude wraps,
polar rows clamp and bilinear weights exclude missing neighbors.
Diagonal hatching marks missing source cells at display resolution.
Coastlines and grid lines remain orientation aids. Simulated wind trails,
disasters and day/night shading are excluded from the data layer. Use
the replay query for source values. This sparse preview cannot resolve
storms and is unsuitable for navigation or hazard decisions.

To exercise the complete import and PNG path offline with deterministic
fixtures, run `fpm run --runner "python3 -B tools/check_open_meteo.py"`.
The fixture intercepts the HTTP helper and disables outbound requests.
