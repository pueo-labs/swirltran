# Public Scientific Datasets Lab (Zero API Keys, 100% Pure Fortran 2018)

The [installed CLI comparison](data-qualification.md) shows how identical arrays can pass numerically while scientific comparability is unknown.

`swirltran` performs **zero network calls** from Fortran. Instead, it reads standard
plain-text and binary scientific archives directly from disk in 100% standard Fortran
2018, letting you inspect, scientifically compare, and visualize local grids, hurricane
tracks, ocean buoy swells, topography, weather radar volumes, and SciML PDE datasets.

## Protect local files

Use distinct paths for inputs, figures, captures, logs and output packs. The CLI checks names before writing, including `scene.nml`, `fields.bin` and `provenance.nml` inside named packs. It compares names case-insensitively and folds redundant separators, `./` components and trailing slashes. These are lexical checks. Relative versus absolute names, links, filesystem aliases and concurrent directory changes can still refer to the same file. Work in a trusted directory and choose a fresh output name.

Explorer snapshots and figures created with live keys skip occupied numbers. The PNG writer checks the path again before opening with `status='new'`. In [the Flang 22.1.8 regression run](https://github.com/pueo-labs/swirltran/actions/runs/50213253569/job/154862679350), a refused open left the original file missing. The extra check avoids that cleanup path for known collisions. Give concurrent sessions separate output directories. Explicit paths such as `--figure` can still replace unrelated files. The separate `--contract v1` overwrite rules below apply to the supported data commands.

For `regrid` and `ensemble`, automatic creation of a missing output directory accepts ASCII letters, digits, spaces, slash, dot, hyphen and underscore, with an optional drive prefix such as `C:/`. Avoid a leading space or hyphen. Create other valid scene directories yourself before running the command. Existing directories use direct file I/O.

## 0. Data Lab: Inspect -> Compare -> Show (`--contract v1`)

For reproducible workflows (human terminals, CI gates, or automated agents using the
bundled [skills/swirltran-data-lab/SKILL.md](../skills/swirltran-data-lab/SKILL.md)),
lead with `info -> stats -> diff --contract v1 -> optional --screenshot + --verify-png`
using the installed `swirltran` binary directly (no `fpm` required).

### Read-only inspection and comparison (POSIX and PowerShell)

```sh
# 1. Inspect shape, fields, units, coordinates, provenance, and NetCDF-3 inventory
swirltran info "scenarios/compare_fixtures/model_a" --contract v1
swirltran info "scenarios/compare_fixtures/obs_b_match" --contract v1

# 2. Summary statistics (single JSON object, or JSON Lines with --all-frames)
swirltran stats "scenarios/compare_fixtures/model_a" --contract v1
swirltran stats "scenarios/global_weather_sample" --all-frames --contract v1

# 3. Scientific comparison: matched control passes (scientific_pass = true, exit 0)
swirltran diff "scenarios/compare_fixtures/model_a" "scenarios/compare_fixtures/obs_b_match" \
  --contract v1 --tol 0.05

# Negative controls: equal-sized grids with identical values but mismatched units or valid time
# are refused (exit 3, scientific_pass = false, no output written)
swirltran diff "scenarios/compare_fixtures/model_a" "scenarios/compare_fixtures/mismatch_units" --contract v1
swirltran diff "scenarios/compare_fixtures/model_a" "scenarios/compare_fixtures/mismatch_time" --contract v1

# Unknown metadata (plain CSV/NPY without units/coords/time) is distinguished from disagreement:
# comparability = "index_space_only", caveat = "index-space comparison only", scientific_pass = false
swirltran diff "scenarios/compare_fixtures/model_a" "scenarios/compare_fixtures/unknown_meta.csv" --contract v1

# 4. Optional visual diff artifact (refuses to overwrite existing file without --force; verify separately)
swirltran diff "scenarios/compare_fixtures/model_a" "scenarios/compare_fixtures/obs_b_match" \
  --contract v1 --screenshot "out/diff pair.png"
swirltran --verify-png "out/diff pair.png"
```

On Windows PowerShell, quote paths with spaces identically and use forward slashes in
relative output paths (`swirltran diff "my run/a" "my run/b" --contract v1 --screenshot "out/diff pair.png"`).
If a selection fails (`--field`, `--frame`, `--var`, `--level`), stderr lists the valid
indices/variables and prints the exact `swirltran info` recovery command.

### Machine-mode stdout, stderr, and exit semantics (`--contract v1`)

- **Stdout:** strictly ANSI-free, valid JSON (`"framing":"json"`) or JSON Lines (`"framing":"jsonl"` for `--all-frames`) with `"schema":"swirltran.data.v1"`. No terminal UI or prompts.
- **No silent inference:** standalone `.nc`, `.vtk`, `.npy`, `.csv`, `.asc`, `--fortran-seq`, and `--raw` inputs never infer provenance from filenames (`"provenance_kind":"unknown"`). No implicit unit conversion, interpolation, or reprojection is ever performed. `diff --regrid` resamples only when that flag is present. If the shapes differ, stdout is a `regrid-disclosure` object (`native_comparable` false, `comparable_after_regrid` true) and is not a `swirltran.data.v1` comparable receipt. If the shapes already match, the command reports that the values were not resampled and continues with the normal comparison.
- **Separate compute vs. export status:** `diff --contract v1` reports `"compute_ok"` independently of `"artifact":{"requested", "path", "produced", "error"}`. Pre-existing files are never overwritten unless `--force` is passed.
- **Exit codes:** `0` = success, `1` = read/malformed input error, `2` = usage or invalid selection, `3` = metadata incompatibility refusal (override explicitly with `--index-space`), `4` = numerical tolerance exceeded (`--tol` or `mask_mismatch > 0`), `5` = artifact write refused (destination exists without `--force`) or write I/O failure.

## 0b. Geophysical lab (Waves 56, 71, 75, 81, 82)

```sh
swirltran regrid scenarios/grib2_sample.grib2 --var TMP --out out/regrid --shape 16x8 --method conservative --json
swirltran clim scenarios/grib2_sample.grib2 zonal --var TMP --json
swirltran verify gfs_f00_60.grib2 gfs_f00.grib2 --all-frames --figure skill_card.png --json
swirltran ensemble gfs_t850.grib2 ec_t850.grib2 --out out/ensemble --json
swirltran doctor --json
```

All four commands (`regrid`, `clim`, `verify`, `ensemble`) accept scene packs, NetCDF-3, GRIB2 (Templates `3.0` and `3.30` up to `4096x4096`), VTK, NumPy `.npy`, CSV, and ESRI `.asc` directly, and support `--json` output. `clim` modes are `zonal`, `meridional`, `anomaly`, and `trend`. `verify` prints cos(lat) ACC, RMSE, and bias, supports `--all-frames` across multi-lead forecast files plus `--figure` / `--screenshot` for a pure-Fortran dual-panel verification scorecard PNG (`ACC(t)` with WMO `0.60` useful-skill line + `RMSE(t)` and `Bias(t)`), and asks for `--regrid` when the grids differ. `ensemble` accepts two to eight inputs that share a grid and writes a mean and spread pack. Output directories use forward slashes.

## 0c. BYOD Interactive Data Explorer, 3D VTK, Helmholtz/POD & Search (Waves 47-55)

Drop any local NetCDF-3 (`.nc`), 2D or 3D ASCII VTK (`.vtk`, loading all `nt = nz` Z-slices as `VTK-ZSLICE-XXXX` plus 3-component `VECTORS` blocks as `<name>_x/_y/_z`), NumPy (`.npy`), `.csv`/`.tsv`, ESRI `.asc`, `--raw`, `--fortran-seq` (standard Fortran unformatted sequential binary records), or `SWRLPK01` dataset into the pure-Fortran explorer and analysis tools:

```sh
# Interactive BYOD Data Explorer (probe, f:fields, g:derived, ,/.:frames/levels, v:2D/3D, x/y:extrema, p:clip, L:symlog, k:scope, w/--figure)
swirltran explore scenarios/global_weather_sample
swirltran explore scenarios/global_weather_sample --derived speed --scope --headless --screenshot wind_speed.png --figure wind_fig.png

# End-to-end 3D solver VTK export -> slice, volumetric raymarch, search & Helmholtz-Hodge split
swirltran blast3d --headless --frames 20 --export-vtk blast3d.vtk
swirltran info blast3d.vtk --json
swirltran explore blast3d.vtk --3d --headless --frames 2 --screenshot blast3d_vol.png
swirltran explore blast3d.vtk --scope --headless --screenshot blast3d_slice.png
swirltran find blast3d.vtk --top 5 --all-frames --json
swirltran helmholtz blast3d.vtk --json     # auto-detects velocity_x / velocity_y

# Sirovich Snapshot POD / EOF modal analysis & Fortran unformatted sequential binary ingest
swirltran pod scenarios/global_weather_sample --modes 3 --json --screenshot eof1.png
swirltran stats sim_dump.bin --fortran-seq --shape 64x64 --dtype f32 --json

# Pure-Fortran in-dataset hotspot & regional threshold search (--derived, --bbox, --gt/--lt/--between, --top/--bottom, --json/--csv)
swirltran find scenarios/global_weather_sample --derived speed --top 5
swirltran find scenarios/global_weather_sample --derived vorticity --bbox 20,65,-140,-50 --top 5 --json
swirltran stats scenarios/global_weather_sample --derived speed --json

# Zero-API-key Discovery & One-Command Latest Weather Hub (optional Python adapter)
python tools/swirltran_fetch.py search "Seattle" --near 47.6,-122.3
python tools/swirltran_fetch.py latest --region global --with-events --out data/latest_earth
python tools/swirltran_fetch.py latest --region 47.61,-122.33 --span-deg 14 --hours 12 --out data/seattle_wx
python tools/swirltran_fetch.py scan scenarios
```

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

## 5. NOAA SWPC Daily Geomagnetic Indices & Auroral Oval (`--solar`)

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

## 6. Universal Local Data (`.grib2`, `.nc`, `.vtk`, `.npy`, `.csv`, `--raw`) & Extensible Adapter Hub

### Zero-Dependency Pure-Fortran Native Ingest (`swirltran open` & `swirltran import`)

`swirltran` natively parses **GRIB2** (`.grib2`/`.grb2`/`.grib` or `"GRIB"` edition-2 magic bytes, including extensionless `gfs.t00z.pgrb2.0p25.f000` files: Template `3.0` regular lat-lon grids with scanning modes and automatic `0..360` -> `[-180, +179.75]` global longitude alignment, Template `3.30` Lambert Conformal regional grids used by NOAA HRRR 3 km CONUS / NAM with Snyder spherical bounding boxes and `REFC`/`REFD` dBZ radar reflectivity metadata, multi-step forecast stacking with Gregorian `valid_utc`, WMO Code Table 1.4 provenance including ML forecast/analysis codes `10`/`11` for ECMWF AIFS, Templates `5.0` simple, `5.2` complex, `5.3` complex with order-1/2 spatial differencing used by NOAA GFS/HRRR, `5.42` CCSDS 121.0-B-3 / AEC including 0-bit constant fields used by ECMWF IFS/AIFS, and Section 6 bitmaps), **NetCDF-3** (`CDF-1`/`CDF-2`/`CDF-5`), **Legacy VTK** (`STRUCTURED_POINTS`/`STRUCTURED_GRID`), **raw binary streams** (`--raw`), **NumPy `.npy`** (v1.0/v2.0/v3.0, 2D/3D/4D, little-endian `float32` `<f4` and `float64` `<f8`, both C-order and Fortran-order, automatic `NaN`/`Inf` -> `NODATA`), and **gridded `.csv`/`.tsv`** matrices (with `#` comments, optional column headers, and `NaN`/`NA`/`MM` missing tokens) in **100% pure Fortran 2018** with zero Python, ecCodes, libaec, or C dependencies:

```sh
# Fetch compact multi-variable operational GRIB2 slices via HTTP Byte-Range (optional Python stdlib hub, zero API key)
python tools/swirltran_fetch.py fetch noaa-gfs-grib2 --vars 10u,10v,tcdc,2t --step 0 --out data/gfs_atmo.grib2
python tools/swirltran_fetch.py fetch noaa-gfs-grib2 --vars u250,v250,u850,v850 --step 0 --out data/gfs_upper.grib2
python tools/swirltran_fetch.py fetch noaa-hrrr-grib2 --vars refc,2t,10u,10v --step 0 --out data/hrrr_conus.grib2
python tools/swirltran_fetch.py fetch ecmwf-ifs-grib2 --vars 10u,10v,2t,msl --step 0 --out data/ifs_atmo.grib2
python tools/swirltran_fetch.py fetch ecmwf-aifs-grib2 --vars 10u,10v,2t,msl --step 6 --out data/aifs_atmo.grib2

# Inspect, compare, verify, or run prognostic global forecasts straight from GRIB2 in pure Fortran
swirltran info data/hrrr_conus.grib2 --contract v1
swirltran diff data/gfs_atmo.grib2 data/ifs_atmo.grib2 --var TMP --contract v1
swirltran earth data/gfs_atmo.grib2                             # auto-detects UGRD/VGRD/TMP/TCDC -> 3D wind ribbons & C temp
swirltran earth --data data/gfs_upper.grib2 --prognostic baroclinic  # 2-layer baroclinic SWE initialized from real 250/850 hPa winds
swirltran explore scenarios/grib2_sample.grib2 --var TMP
swirltran open my_field.nc --theme thermal
swirltran open my_simulation.npy --theme thermal
swirltran open home_weather_grid.csv --theme amber
swirltran open scenarios/hurdat2_legends.txt --storm PATRICIA

# Create the pack directories first. Choose fresh locations for each import.
mkdir -p data/my_pack data/home_pack
swirltran import scenarios/grib2_sample.grib2 --out data/my_pack
swirltran import home_weather_grid.csv --out data/home_pack
```

The native GRIB2 reader (`src/core/swirltran_grib2.f90`, Suite #51 `test/check_grib2.f90`) scans message headers by file offset without unpacking unselected messages, keeping memory bounded on multi-hundred-message GFS files. Use `--var NAME` (e.g. `PRMSL`, `TMP`, `UGRD`, `VGRD`, `SST`) or `--level N` (1-based message index) to select a single field. Offline regression coverage uses the 1,965-byte `ecCodes`-encoded 6-message fixture `scenarios/grib2_sample.grib2` plus malformed-input tests (uint32 overflow, NaN reference values, overlong CCSDS fundamental sequences, truncated sections). Against `ecCodes 2.34.1`, the reader decoded live 0.25-degree NOAA GFS `PRMSL` (Template 5.3, 1,038,240 points) and ECMWF IFS `2t` (Template 5.42, 1,038,240 points) with zero mismatches beyond `real32` rounding (`max_diff = 3.125e-3 Pa` and `1.526e-5 K`). JPEG2000 (5.40), PNG (5.41), and non-regular grids remain out of scope.

The native reader accepts one [NumPy array](https://numpy.org/doc/stable/reference/generated/numpy.lib.format.html) per file. Axes are `(y,x)`, `(time,y,x)` or `(time,channel,y,x)`. The header must supply a float dtype, a Boolean `fortran_order` and the shape. Header size is limited to 65,535 bytes. The data length must match exactly. The reader checks this before allocating the scene and reads blocks of up to 4,096 values. Both spatial axes must be 2 to 4,096 cells. Allow at most eight channels, 1,000 frames and 64 million values overall. Values outside the finite `real32` range become missing.

Grid row one is the northern row in the input file. A plain text header is optional. Mixed numbers and text in the first CSV row are ambiguous and rejected. Use a consistent column count and unquoted cells. Empty cells, `NA`, `NaN`, `MM`, `null` and `nodata` denote missing values. The stored `real32` code `-9999` is reserved for missing data. Adjacent representable values remain valid. Native import and direct replay report the scene checksum and SHA-256 of the source file. Keep the file unchanged while reading it.

### Optional adapter hub (`tools/swirltran_fetch.py`)

This separate Python utility prepares local files for offline viewing. Some adapters need optional packages such as h5py, NumPy or xarray. Downloads have a size limit of 512 MiB per request, with tighter limits for weather snapshots. Download digests record the bytes received. Compare them with a trusted reference when one is available. Only use `--adapter-file` with code you trust because the adapter runs as Python in your account.

| Adapter | Ecosystem | What It Connects |
|---|---|---|
| `hf-the-well` | Hugging Face (`polymathic-ai/the_well`, 15 TB) | 2D Rayleigh-Benard, shear layers, turbulent radiative layers, MHD, Euler, active matter |
| `hf-pdebench` | PDEBench (2D CFD / NS / SWE / Diff-React) | Single trajectory slice extraction from multi-GB PDEBench HDF5 archives |
| `weatherbench2` | Google WeatherBench 2 / Copernicus ERA5 | Local Zarr/NetCDF slices. Check axis order and coordinates before geographic use |
| `hf-generic` | Any Hugging Face Hub dataset (`--repo` + `--file`) | Single-file download with SHA-256 receipt. Supported arrays can be converted to `SWRLPK01` |
| `noaa-hurdat2` / `noaa-ndbc` / `noaa-swpc` | NOAA Public Domain Feeds (zero API keys) | Latest full HURDAT2 archive, any of 1,300+ live NDBC buoys, live SWPC geomagnetic DGD |
| `open-meteo-earth` / `open-meteo-global` | Modeled weather | [Timestamped global atmosphere snapshot](earth.md) (`--hours`, `--upper-air` 250 hPa jets, wind, clouds, 2m temp, MSLP) with explicit units and missing-cell mask |
| `open-meteo-marine` | Modeled ocean/swell | Global/regional wave height, swell period, and surface currents into `SWRLPK01` |
| `usgs-quakes` / `nasa-eonet` | Public hazard feeds (zero API keys) | Live USGS M4.5+ earthquakes and NASA EONET v3 volcanoes, severe storms, and wildfires into `&earth_events` namelists |
| `local` & `--adapter-file` | Home and custom pipelines | `.npy`, `.npz`, `.csv`, `.tsv`, `.h5`, `.hdf5` or a trusted custom converter |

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

Use `--query IX,IY` on a [scene pack](scene-pack.md). Geographic queries require a valid bounding box. The [solver checks](math/verification.md) verify specific numerical cases independently of imported data.
