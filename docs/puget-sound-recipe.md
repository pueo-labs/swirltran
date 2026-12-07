# Puget Sound Convergence Zone Offline Replay Recipe

This document specifies how to reproduce and inspect **one verified archived
Seattle convergence-zone radar frame with registered terrain** in `swirltran`
([issue #36](https://github.com/pueo-labs/swirltran/issues/36)), strictly
separated from the built-in synthetic schematic demo and from solver validation.

## 1. Offline, Provenance, and Non-Forecast Contract

- The `swirltran` Fortran binary performs **zero network calls** and reads only
  local directories passed to `--replay DIR`.
- Every replay view keeps the data-kind badge, valid UTC time, fixed physical
  scale and units, no-coverage legend (`/` = no coverage), and source visible
  in interactive, `--plain`, and `--headless` paths so observed radar, optional
  modeled fields, and synthetic schematics cannot be confused:
  - `scene_kind = 'archive'` -> `[OBSERVED ARCHIVE]` (requires `provenance.nml`)
  - `scene_kind = 'model'` -> `[MODELED FIELD]` (requires `provenance.nml`)
  - `scene_kind = 'showcase'` / `'archive_demo'` -> `[SYNTHETIC SCHEMATIC; NO ARCHIVED DATA]`
- Nothing in `swirltran` is an operational weather forecast or safety product,
  and archive replay is not solver validation.

## 2. Clock Audit: Evening of April 20, 2025 (03:00 to 09:00 UTC on April 21)

The [Washington State Climate Office April 2025 report](https://climate.uw.edu/2025/05/05/aprilnotableweatherevents/)
cites a convergence-zone radar image at "22:25 PST" on April 20, 2025, while
Seattle civil time in April is Pacific Daylight Time (PDT, UTC-7). To avoid
assuming either clock convention without measurement, both UTC timestamps were
inspected directly from NOAA NEXRAD Level II (`KATX`, Camano Island, WA,
`48.19461N, -122.49570E`, `195 m` MSL, lowest surveillance sweep) and
cross-checked against Iowa Environmental Mesonet N0Q composite mosaics:

| Timestamp | Clock interpretation | KATX Level II object (SHA-256 prefix) | Seattle (`47.6062,-122.3321`) | Sea-Tac (`47.4502,-122.3088`) | Bellevue/I-90 (`47.5800,-122.1500`) | Tacoma (`47.2529,-122.4443`) | Olympia (`47.0379,-122.9007`) |
|---|---|---|---|---|---|---|---|
| `2025-04-21T05:25:29Z` | 22:25 PDT (local civil time) | `KATX20250421_052529_V06` (`f67a4a75...`) | `23.5 dBZ` (IEM `31.5 dBZ`) | `26.5 dBZ` (IEM `29.5 dBZ`) | `35.0 dBZ` (IEM `28.5 dBZ`) | `VALID_NO_ECHO` (`-32.0 dBZ`) | `VALID_NO_ECHO` (`-32.0 dBZ`) |
| `2025-04-21T06:26:56Z` | ~22:25 literal PST | `KATX20250421_062656_V06` (`783f0989...`) | `22.0 dBZ` (IEM `22.0 dBZ`) | `-4.5 dBZ` (IEM no echo) | `34.0 dBZ` (IEM `28.0 dBZ`) | `1.5 dBZ` | `VALID_NO_ECHO` (`-32.0 dBZ`) |

Both timestamps show an active convergence band over Seattle and Bellevue/I-90;
at `05:25:29Z` (22:25 PDT) the band also covers Sea-Tac Airport (`26.5 dBZ` on
KATX, `29.5 dBZ` on IEM N0Q) while Tacoma and Olympia are coverage-confirmed
dry. We pin `2025-04-21T05:25:29Z` and label the pack strictly by its archived
UTC timestamp without claiming a pixel-exact reproduction of the published
figure.

## 3. Pinned Public Archive Inputs and Redistribution

No archived binary payload is bundled in this repository. Any user can reproduce
the exact offline pack locally with zero accounts, zero paid services, and only
Python 3's standard library via [tools/build_seattle_pscz_pack.py](../tools/build_seattle_pscz_pack.py):

- **Observed radar (pinned single object):**
  - Product: NOAA NEXRAD Level II WSR-88D Base Reflectivity (`KATX`, `el_num = 1`, `720` radials at `0.5 deg`, `1832` gates at `250 m`, first gate `2,125 m`).
  - URL: `https://unidata-nexrad-level2.s3.amazonaws.com/2025/04/21/KATX/KATX20250421_052529_V06`
  - Size: `7,003,224` bytes
  - SHA-256: `f67a4a75204c729032a937cef410550f310a41e037c1f312efd09b0e8d2f105f`
  - Redistribution: US Government work in the public domain (17 U.S.C. 105).
- **Registered terrain overlay (4 pinned zoom-7 tiles):**
  - Source: AWS Open Data `s3://elevation-tiles-prod/terrarium/7/{19,20}/{44,45}.png` (US region derived from USGS 3DEP/NED; free public access with attribution).
  - Tile SHA-256 hashes:
    - `7/19/44`: `709c9cf63f315de3f077ee027b6964c34514e54c85d4d6158a02f559ef62279b`
    - `7/19/45`: `61b894b9bc6432c96d3a8423023253d3cf6f1f191faaf16f09d02d242f575fa7`
    - `7/20/44`: `9b9925f7eb15aa871e540bfa6314eb1bb2515fa3d4b6c5bb4672b102e2fad960`
    - `7/20/45`: `d12726089ab9afbe0930b6ff5729d2f691b32e3df4e252d2b9c2a138d6383f97`
  - Combined bundle SHA-256: `58fe0c2baefb91ccde65a9297517bb2cfbe644c90d91004b82f9f36caf45b9c9`
- **Grid, crop, and missingness policy:**
  - `160x96` EPSG:4326 box `46.8N-48.3N, -124.2E..-121.4E`, nearest-gate polar sampling (no smoothing).
  - Fixed display scale: `-10.0` to `+65.0 dBZ` (`no_echo_threshold = -10.0 dBZ`).
  - Missingness: WSR-88D `raw == 0` -> `-32.0 dBZ` (`VALID_NO_ECHO`, dark clear air); `raw == 1` or outside first/last gate (including KATX cone of silence `r < 2,125 m`) -> `-9999.0` (`NO_COVERAGE`, neutral `/` hatch).

## 4. Reproduce, Replay, and Query Locally

```sh
# 1. Build the verified observed pack locally (optional external tool; zero pip deps)
python3 tools/build_seattle_pscz_pack.py --out data/seattle_katx_20250421

# 2. Replay offline in a terminal (fixed -10..65 dBZ scale, visible UTC + provenance)
COLORTERM=truecolor fpm run --profile release -- --replay data/seattle_katx_20250421 --theme ice --interactive

# 3. Equivalent offline headless and plain-text readouts
fpm run --profile release -- --replay data/seattle_katx_20250421 --headless
NO_COLOR=1 fpm run --profile release -- --replay data/seattle_katx_20250421 --plain

# 4. Query raw physical dBZ, terrain elevation, and coverage at source-checked cells
fpm run --profile release -- --replay data/seattle_katx_20250421 --query-latlon 47.6062,-122.3321
fpm run --profile release -- --replay data/seattle_katx_20250421 --query-latlon 47.5800,-122.1500
fpm run --profile release -- --replay data/seattle_katx_20250421 --query-latlon 47.2529,-122.4443
fpm run --profile release -- --replay data/seattle_katx_20250421 --query-latlon 48.1946,-122.4957
```

Expected pack verification summary (`payload_checksum = 0xCDD46DC5`, `echo = 5240`, `valid_no_echo = 10114`, `no_coverage = 6`):

| Landmark | Lat, Lon | Grid Cell | Raw Source dBZ | Pack Grid dBZ | Coverage Status | Terrain Elev (Grid) |
|---|---|---|---:|---:|---|---:|
| Seattle | `47.6062, -122.3321` | `(107, 52)` | `23.5` | `24.5` | `VALID_ECHO` | `29.0 m` |
| Bellevue / I-90 | `47.5800, -122.1500` | `(118, 50)` | `35.0` | `38.5` | `VALID_ECHO` | `136.0 m` |
| Sea-Tac | `47.4502, -122.3088` | `(109, 42)` | `26.5` | `20.5` | `VALID_ECHO` | `113.0 m` |
| Tacoma (dry comparison) | `47.2529, -122.4443` | `(101, 29)` | `-32.0` | `-32.0` | `VALID_NO_ECHO` | `20.0 m` |
| Olympia (dry comparison) | `47.0379, -122.9007` | `(75, 16)` | `-32.0` | `-32.0` | `VALID_NO_ECHO` | `11.0 m` |
| KATX Cone of Silence | `48.1946, -122.4957` | `(98, 90)` | `-9999.0` | `-9999.0` | `NO_COVERAGE` | `140.0 m` |
| Mount Olympus | `47.8013, -123.7108` | `(28, 65)` | `-32.0` | `-32.0` | `VALID_NO_ECHO` | `1833.0 m` |
| Snoqualmie Pass | `47.4240, -121.4137` | `(160, 40)` | `23.5` | `23.5` | `VALID_ECHO` | `927.0 m` |
| Mount Rainier | `46.8523, -121.7603` | `(140, 4)` | `12.5` | `11.0` | `VALID_ECHO` | `4166.0 m` |
| Puget Sound water | `47.6200, -122.4300` | `(102, 53)` | `21.0` | `13.0` | `VALID_ECHO` | `-184.0 m` |

## 5. Optional Modeled HRRR Wind Comparison

Modeled 10 m winds from NOAA HRRR (`https://registry.opendata.aws/noaa-hrrr-pds/`)
are intentionally kept separate from observed KATX reflectivity. If exported as
a comparison pack, write it with `scene_kind = 'model'`, its own `valid_utc`,
and explicit `wind_convention = 'u_east_v_north'` (after rotating HRRR
Lambert-conformal grid-relative winds to earth-relative) in `provenance.nml` so
`swirltran` renders it under the distinct `[MODELED FIELD]` badge. Lack of
agreement between modeled winds and observed echoes is a valid scientific result.

## 6. Offline Synthetic Schematic Demo (Zero External Data)

For a 100% pure-Fortran offline demo with no downloaded files, generate the
formula-built schematic (explicitly labeled `Synthetic schematic; no archived
data` in CLI, manifest, and viewer):

```sh
mkdir -p data/puget_sound_pscz
fpm run --profile release -- --gen-scene puget_sound_pscz --out data/puget_sound_pscz --size 160x96 --frames 24
COLORTERM=truecolor fpm run --profile release -- --replay data/puget_sound_pscz --theme ice --fps 8
```
