# Public Scientific Datasets Lab (Zero API Keys, 100% Pure Fortran 2018)

`swirltran` performs **zero network calls** from Fortran. Instead, it reads standard
plain-text and binary scientific archives directly from disk in 100% standard Fortran
2018, letting you feed real public-domain hurricane tracks, Pacific ocean buoy swells,
Earth and Martian topography, weather radar volumes, and SciML PDE datasets straight
into verified Fortran physics kernels and OKLab phosphor visualizations.

## 1. NOAA NHC HURDAT2 Tropical Cyclone Archive (`--hurdat2`)

The National Hurricane Center publishes the complete best-track history of North
Atlantic (1851 to present) and Northeast/North Central Pacific (1949 to present)
tropical cyclones as **plain-ASCII CSV files** (US Government public domain, zero API
keys):

- Archive index: `https://www.nhc.noaa.gov/data/hurdat/`
- Bundled verbatim NOAA excerpt: `scenarios/hurdat2_legends.txt` (Hurricane Andrew
  `AL041992`, Hurricane Katrina `AL122005`, and Hurricane Patricia `EP202015`).

What `src/core/swirltran_hurdat.f90` computes in 100% pure Fortran 2018:
- **Accumulated Cyclone Energy (ACE, Bell et al. 2000):** `10^-4 * sum(V_max^2)` over
  synoptic `00/06/12/18Z` tropical/subtropical fixes with `V_max >= 34 kt`.
- **Saffir-Simpson Wind Scale** (`TD`, `TS`, `Cat 1`..`Cat 5`) and official landfall count.
- **24-hour Rapid Intensification (Kaplan & DeMaria 2003):** scans exact 24-hour
  Gregorian epoch windows to compute `max dV/24h` and flag `>= 30 kt` (reproducing
  Hurricane Patricia's Western Hemisphere record `+105 kt / 24h` and Hurricane Katrina's
  `+50 kt / 24h`).
- **Great-circle Haversine track distance (km)** and peak translational speed (kt).
- **Holland (1980) analytical gradient-wind & sea-level pressure vortex** calibrated from
  `(V_max, delta_p)` with Coriolis term `f*r/2` and translational right-front quadrant
  asymmetry, exported directly as a versioned `SWRLPK01` scene pack + `provenance.nml`
  (with pure-Fortran FIPS 180-4 SHA-256 of the HURDAT2 file) or rendered to PNG/APNG.

```sh
# Inspect every storm in the bundled verbatim NOAA HURDAT2 legends archive
fpm run --profile release -- --hurdat2 scenarios/hurdat2_legends.txt

# Detailed meteorological report for Hurricane Patricia (185 kt, 872 hPa, +105 kt/24h RI)
fpm run --profile release -- --hurdat2 scenarios/hurdat2_legends.txt --storm PATRICIA

# Compile Katrina into a versioned SWRLPK01 scene pack + replay in thermal phosphor
mkdir -p data/katrina_2005
fpm run --profile release -- --hurdat2 scenarios/hurdat2_legends.txt --storm KATRINA --out data/katrina_2005
COLORTERM=truecolor fpm run --profile release -- --replay data/katrina_2005 --theme thermal --fps 6

# Export a looping pure-Fortran Animated PNG of Hurricane Patricia marching to landfall
fpm run --profile release -- --hurdat2 scenarios/hurdat2_legends.txt --storm PATRICIA \
  --theme thermal --size 160x96 --record-apng patricia_track.png
fpm run --profile release -- --verify-png patricia_track.png
```

To analyze the entire 1851 to present Atlantic database (over 1,900 storms) directly
in Fortran, download `hurdat2-1851-*.txt` from `nhc.noaa.gov/data/hurdat/` and pass
its local path to `--hurdat2`.

## 2. NOAA NDBC Ocean Buoy Telemetry (`--buoy`)

NOAA's National Data Buoy Center publishes real-time 45-day plain-text meteorological
and directional wave spectra for hundreds of ocean buoys worldwide:

- Station files: `https://www.ndbc.noaa.gov/data/realtime2/<STATION_ID>.txt`
- Bundled verbatim sample: `scenarios/ndbc_46041_sample.txt` (Station `46041`, Cape
  Elizabeth, Washington, off the Cascadia/Olympic Peninsula coast).

What `src/core/swirltran_buoy.f90` computes in 100% pure Fortran 2018:
- Per-column `MM` missing-token handling with strict non-list-directed parsing.
- **Deep-water irregular wave energy flux (kW/m):**
  `P = (rho_w * g^2 / (64*pi)) * Hs^2 * Te` with JONSWAP energy period `Te = 0.90 * Tp`.
- **Deep-water linear dispersion wavelength** `L0 = g * Tp^2 / (2*pi)` and **wave
  steepness** `Hs / L0`.
- Peak/mean `Hs`, `Tp`, sustained wind and gust (m/s & kt), minimum sea-level pressure,
  mean sea-surface temperature, and WMO Beaufort wind force.

```sh
fpm run --profile release -- --buoy scenarios/ndbc_46041_sample.txt
```

## 3. Earth Bathymetry & Planetary Mars MOLA Topography (`--terrain`, `--import-asc`)

Any standard GIS **ESRI ASCII Grid (`.asc`)** elevation or bathymetry file loads
directly into live fluid dynamics or compiles to `SWRLPK01` via
`src/core/swirltran_ingest.f90`:

- **Cascadia subduction trench bathymetry (`scenarios/cascadia_trench.asc`):**
  refract and shoal shallow-water tsunami waves across trench, axial seamount, and
  continental shelf (`--preset tsunami --terrain scenarios/cascadia_trench.asc`).
- **Cascade mountain ridge (`scenarios/cascade_ridge.asc`):** mountain-wake smoke or
  coastal tsunami refraction (`--demo smoke --terrain scenarios/cascade_ridge.asc`).
- **Mars Valles Marineris canyon topography (`scenarios/mars_valles_marineris.asc`):**
  NASA PDS Mars MOLA-inspired 7 km equatorial canyon relief with central Candor Mensa
  plateau for Martian canyon dust wakes (`--demo smoke --terrain scenarios/mars_valles_marineris.asc --theme amber`).
- **External Earth & planetary DEMs:** NOAA NCEI ETOPO 2022 global 15-arcsecond
  bathymetry/topography, USGS 3DEP elevation rasters, and NASA PDS MOLA MEGDR Mars
  grids can be exported to ESRI `.asc` and loaded directly with zero code changes.

## 4. NOAA NEXRAD Level II Weather Radar (`--replay`, `--analyze-pack`, `--query-latlon`)

`tools/build_seattle_pscz_pack.py` (Python 3 stdlib only, strictly outside `fpm build`)
downloads and SHA-256-verifies one archived NOAA NEXRAD Level II radar volume
(`KATX20250421_052529_V06`, Seattle/Camano Island WA) plus terrain tiles into a
`SWRLPK01` scene pack + `provenance.nml`. `swirltran` then replays, queries exact
`(lat, lon)` dBZ values with distinct no-coverage `/` hatching, and computes pure-Fortran
Marshall-Palmer (`Z = 200 R^1.6`) rain rates and lowland-vs-mountain orographic splits.
See [docs/puget-sound-recipe.md](puget-sound-recipe.md).

## 6. NOAA SWPC Daily Geomagnetic Indices & Auroral Oval (`--solar`)

NOAA's Space Weather Prediction Center publishes the official daily planetary geomagnetic
index archive (`DGD.txt`, US Government public domain, zero API keys):

- Archive index: `https://services.swpc.noaa.gov/text/daily-geomagnetic-indices.txt`
- Bundled verbatim NOAA sample: `scenarios/swpc_geomag_sample.txt` (30-day rolling record
  including partial-day packed Fortran `(8i2)` rows with `-1` future slots).

What `src/core/swirltran_space.f90` computes in 100% pure Fortran 2018:
- Fixed-column, non-list-directed parsing of Fredericksburg (`A`, `8 x K`), College/Alaska
  (`A`, `8 x K`), and Planetary (`Ap`, `8 x Kp`) 3-hour indices, including packed `-1`
  fill tokens and strict control-character/overlong-line guards.
- Official **NOAA Space Weather G-Scale** (`G0 Quiet` through `G5 Extreme`, `Kp = 5..9`).
- **Starkov (1994) equatorward auroral oval boundary** in geomagnetic latitude
  (`phi_eq = 67.0 - 2.3 * Kp`), active storm count (`Kp >= 5`), and peak `Kp`/`Ap` dates.

```sh
fpm run --profile release -- --solar scenarios/swpc_geomag_sample.txt
```

## 7. Universal Local Data (`.npy`, `.csv`) & Extensible Hugging Face Adapter Hub

### Zero-Dependency Pure-Fortran Native Ingest (`swirltran open` & `swirltran import`)

`swirltran` natively parses **NumPy `.npy`** (v1.0/v2.0/v3.0, 2D/3D/4D, little-endian `float32` `<f4` and `float64` `<f8`, both C-order and Fortran-order, automatic `NaN`/`Inf` -> `NODATA`) and **gridded `.csv`/`.tsv`** matrices (with `#` comments, optional column headers, and `NaN`/`NA`/`MM` missing tokens) in **100% pure Fortran 2018** with zero Python or C dependencies:

```sh
# One-word smart opener: auto-detects .npy, .csv/.tsv, .asc, SWRLPK01 packs, HURDAT2, NDBC, SWPC
swirltran open my_simulation.npy --theme thermal
swirltran open home_weather_grid.csv --theme amber
swirltran open scenarios/hurdat2_legends.txt --storm PATRICIA

# Or compile any local .npy / .csv / .asc into a versioned SWRLPK01 pack + provenance.nml
swirltran import my_simulation.npy --out data/my_pack
swirltran import home_weather_grid.csv --out data/home_pack
```

### Extensible Adapter Hub (`tools/swirltran_fetch.py`, Strictly Outside Fortran)

For multi-terabyte Hugging Face SciML suites, petabyte-scale global reanalyses, live NOAA feeds, or custom home sensor pipelines, `tools/swirltran_fetch.py` provides a modular plugin registry that streams only the requested slice into a verified `SWRLPK01` + `provenance.nml` pack (with exact SHA-256 and FNV-1a receipts):

| Adapter | Ecosystem | What It Connects |
|---|---|---|
| `hf-the-well` | Hugging Face (`polymathic-ai/the_well`, 15 TB) | 2D Rayleigh-Benard, shear layers, turbulent radiative layers, MHD, Euler, active matter |
| `hf-pdebench` | PDEBench (2D CFD / NS / SWE / Diff-React) | Single trajectory slice extraction from multi-GB PDEBench HDF5 archives |
| `weatherbench2` | Google WeatherBench 2 / Copernicus ERA5 | Global atmospheric Zarr/NetCDF slices (`z500`, `t850`, `u10`/`v10`, `tcwv`) with exact lat/lon bbox |
| `hf-generic` | Any Hugging Face Hub dataset (`--repo` + `--file`) | Direct `/resolve/main/` fetch + SHA-256 verification + auto-conversion to `SWRLPK01` |
| `noaa-hurdat2` / `noaa-ndbc` / `noaa-swpc` | NOAA Public Domain Feeds (zero API keys) | Latest full HURDAT2 archive, any of 1,300+ live NDBC buoys, live SWPC geomagnetic DGD |
| `local` & `--adapter-file` | Home & Custom Pipelines | `.npy`, `.npz`, `.csv`, `.tsv`, `.h5`, `.nc`, or a 15-line custom Python plugin for home weather stations / MQTT / IoT grids |

```sh
# Browse all built-in dataset adapters and recipes
python tools/swirltran_fetch.py list
python tools/swirltran_fetch.py info hf-the-well

# Convert a local Hugging Face The Well or PDEBench slice into a verified SWRLPK01 pack
python tools/swirltran_fetch.py convert rayleigh_benard.hdf5 --adapter hf-the-well --field buoyancy --max-frames 24 --out data/well_rb
swirltran open data/well_rb --theme thermal

# Fetch a live Pacific ocean buoy directly (zero API keys) and analyze in Fortran
python tools/swirltran_fetch.py fetch noaa-ndbc --station 46041 --out data/buoy_46041.txt
swirltran open data/buoy_46041.txt

# Plug in your own custom home sensor or API adapter
python tools/swirltran_fetch.py convert home_sensors.dat --adapter-file my_adapter.py --out data/home_pack
```

Any 2D or 3D slice compiled to `SWRLPK01` ([docs/scene-pack.md](scene-pack.md)) supports up to `4096x4096` grids, fixed physical scales, cell-by-cell `(lat, lon)` queries, and direct comparison against `swirltran`'s analytical PDE oracles (`check_ghia`, `check_convection`, `check_kh`, `check_rt`, `check_gyre`, `check_jupiter`, `check_swe`). See [docs/embedding-and-vision.md](embedding-and-vision.md).
