# Offline scene packs, synthetic generator, and archive replay

Status: specification for the reusable scene-pack layer (issue [#12](https://github.com/pueo-labs/swirltran/issues/12) and the external-adoption design). All runtime reading, validation, and synthetic generation are 100% standard Fortran 2018 with zero libraries and zero network access.

## 1. Why one versioned offline format

Separating scene data from the solver and renderer gives swirltran three capabilities without breaking the zero-dependency rule:

1. **Solver-independent truth sets.** Analytical fields and expected invariants generated independently of the solver under test, so verification does not rely on the solver grading its own homework.
2. **Synthetic showcase scenes.** Stylized islands, ridges, shorelines, split/rejoin flow, moving bands, and controlled corruption or missing-data fixtures, generated offline in pure Fortran for renderer stress tests and ingestion tests.
3. **Archived real-world weather replay.** Historical events such as a Puget Sound Convergence Zone episode, prepared offline by a separate developer-side importer from public NOAA and USGS archives, and replayed deterministically in the zero-dependency Fortran app with full provenance.

An external user or lab can also bring their own gridded observations, terrain, or model output by writing the same documented packet locally, keeping their data outside the repository and running offline with no accounts, paid APIs, or telemetry.

## 2. Scene pack format (version 1)

A scene pack is a single directory containing a human-readable standard Fortran namelist manifest (`scene.nml`) and a flat stream-binary field payload (`fields.bin`).

```text
<scene_dir>/
  scene.nml      ! Standard Fortran 2018 namelist manifest (format v1)
  fields.bin     ! Fortran unformatted stream payload with 40-byte header and slabs
  provenance.nml ! Optional v1 sidecar (required when scene_kind is 'archive' or 'model')
```

### Manifest (`scene.nml`) and Provenance Sidecar (`provenance.nml`)

Standard Fortran namelist input needs no parser library. Comments start with `!`. Every manifest begins with `&scene_meta` and declares `format_version = 1`; the reader rejects unknown versions with a clear message instead of guessing. Every key in `scene.nml` is read strictly by `swirltran_scene`; extended archive provenance, fixed display scale bounds, geographic bounding box, and per-frame UTC timestamps live in the explicit documented sidecar `provenance.nml` (`provenance_version = 1`), read and strictly validated by `swirltran_scene_display` so no manifest key is ever silently ignored. Existing format v1 synthetic packs remain 100% compatible without a sidecar.

```fortran
! swirltran scene pack manifest (format v1)
&scene_meta
  format_version = 1
  scene_kind     = 'truth'        ! 'truth', 'showcase', or 'archive'
  scene_id       = 'taylor_green_64'
  title          = 'Periodic Taylor-Green vortex truth pack'
  generator_rev  = 'swirltran-0.9.0'
  seed           = 42
/

&grid_spec
  nx             = 64
  ny             = 64
  nt             = 10
  nfields        = 3
  dx_m           = 1.0d0
  dy_m           = 1.0d0
  dt_s           = 0.05d0
  real_kind      = 'real64'       ! 'real32' or 'real64'
  endianness     = 'little'
  nodata_value   = -9999.0d0
  crs_desc       = 'cartesian-local'
  x_min          = 0.0d0
  x_max          = 64.0d0
  y_min          = 0.0d0
  y_max          = 64.0d0
  wind_convention = 'u_east_v_north'
/

&fields_spec
  field_names(1:3) = 'u', 'v', 'mask'
  field_units(1:3) = 'm/s', 'm/s', '1'
  field_roles(1:3) = 'analysis', 'analysis', 'mask'
  has_missing(1:3) = .false., .false., .false.
/

&provenance
  source_desc    = 'Analytical Taylor-Green formula'
  source_urls    = 'none (synthetic)'
  ref_time_utc   = '1970-01-01T00:00:00Z'
  valid_start_utc = '1970-01-01T00:00:00Z'
  resampling_policy = 'none'
  redistribution = 'Apache-2.0'
  payload_checksum = '00000000'   ! 32-bit FNV-style bit hash from swirltran_reduce
/

&expected_oracles
  expected_div_max = 1.0d-14
  expected_ke_0    = 0.25d0
  expected_ke_end  = 0.20d0
  tolerance_class  = 'R'
/
```

### Binary payload (`fields.bin`)

Written and read with standard Fortran 2008 `access='stream', form='unformatted'`:

| Offset (bytes) | Type | Value / meaning |
|---|---|---|
| `0..7` | `character(len=8)` | Magic bytes `'SWRLPK01'` |
| `8..11` | `integer(int32)` | `format_version` (`1`) |
| `12..15` | `integer(int32)` | Endianness tag `16909060` (`0x01020304`) |
| `16..19` | `integer(int32)` | `nx` |
| `20..23` | `integer(int32)` | `ny` |
| `24..27` | `integer(int32)` | `nt` |
| `28..31` | `integer(int32)` | `nfields` |
| `32..35` | `integer(int32)` | Element byte width (`4` for `real32`, `8` for `real64`) |
| `36..39` | `integer(int32)` | Reserved (`0`) |
| `40..` | `real(wp)` slabs | Contiguous column-major `(nx, ny)` slabs, ordered by `t = 1..nt`, then `f = 1..nfields` |

### Reader validation contract

Before any replay or rendering starts, `swirltran_scene` verifies:

1. `format_version == 1` in both `scene.nml` and `fields.bin`, and magic equals `'SWRLPK01'`.
2. Endianness tag equals `16909060_int32` (failing clearly on byte-order mismatch rather than reading garbage).
3. File byte length equals `40 + int(nx, int64) * ny * nt * nfields * elem_bytes` exactly.
4. Payload checksum matches `payload_checksum` in `scene.nml`.
5. No `NaN` or `Inf` values appear in any slab (missing data uses the explicit `nodata_value` sentinel, never silent zeros or unflagged NaNs).
6. Visual effects (palette mapping, tone mapping, persistence) never overwrite or contaminate the stored physical field values.

## 3. Pure-Fortran synthetic scene generator

The CLI (`app/main.f90 --gen-scene CASE --out DIR`, backed by `src/core/swirltran_scene_gen.f90`) generates versioned scene packs from a named case, seed, grid, and step count using 100% standard Fortran 2018 (no Python or GIS tools).

### Truth set (analytical, solver-independent)
- `uniform_shift`: constant velocity translating a scalar blob across the grid (exact conservation oracle).
- `divfree_plus_grad`: manufactured solenoidal velocity field plus a known scalar potential gradient with consistent boundary conditions (exact projection oracle).
- `taylor_green`: periodic analytical Taylor-Green decay over `nt` time slices.
- `solid_rotation`: rigid-body rotation of a Gaussian scalar blob.
- `dry_conduction`: linear thermal conduction profile `T = 1 - z` with zero velocity (Wave 4 control).

### Showcase and fault-injection set
- `ridge_split`: stylized island/ridge terrain mask with split-and-rejoin wind vectors and a moving synthetic convergence band (explicitly labeled `scene_kind = 'showcase'`, never presented as physical validation).
- `corrupt_missing`: controlled negative fixtures with missing time slices, terrain NoData regions, truncated payload, and bad checksums to prove the reader fails cleanly or displays gaps honestly without inventing weather.

### Hand-calculated oracle check
Unit tests include one tiny hand-calculated 4x4 scene pack whose manifest, binary header, byte size, and checksum are verified independently of `swirltran_scene_gen.f90`, preventing a shared bug in both generator and reader from hiding.

## 4. Real place, real sky: Puget Sound archive replay

Once the renderer (Wave 1) and scene-pack reader are working, the signature real-world showcase replays a historical [Puget Sound Convergence Zone](https://www.weather.gov/zse/PSCZ) episode over the Olympic Peninsula, Puget Sound, and the Cascades.

### Strict boundaries
- **Archive replay, not a forecast.** Displays archived fields with their source name, field role (observed radar vs model analysis/forecast), and UTC valid timestamp. Never presented as operational weather advice.
- **Importer stays outside the core app.** A separate developer-side script or tool (not part of `fpm build` or the runtime) handles external GRIB2/GIS downloads and converts them into a standard version-1 scene pack.
- **No silent invention.** Missing radar coverage or missing archive hours render explicitly as NoData gaps, distinct from clear air. Observed radar reflectivity and modeled HRRR winds keep separate timestamps, labels, and provenance.
- **Redistribution discipline.** Only redistribute archived data assets if their redistribution terms are verified and recorded in `provenance`; otherwise publish a reproducible recipe using free public archives alongside a tiny synthetic free pack.

### First archive candidate: Seattle and I-90, April 20, 2025
- **Discovery window:** 03:00 to 09:00 UTC on April 21, 2025 (from the [Washington State Climate Office event report](https://climate.uw.edu/2025/05/05/aprilnotableweatherevents/)).
- **Clock audit requirement:** the report caption writes "22:25 PST" while Seattle was on PDT; compare archived frames near both 05:25 UTC (local civil time) and 06:25 UTC (literal PST) before claiming a match, and always label frames by their actual archived UTC timestamps.
- **Candidate free public sources:**
  - Terrain: USGS 3DEP bare-earth elevation and a sourced shoreline mask, resampled onto the native weather grid (extra terrain pixels do not increase weather resolution).
  - Winds: NOAA HRRR 3 km hourly 10 m vector winds (`noaa-hrrr-pds`).
  - Observed precipitation/reflectivity: KATX NEXRAD archive or Iowa Environmental Mesonet N0Q mosaic.
- **Acceptance checks for the event pack:**
  1. Landmark registration check (Olympic crest, Puget Sound shoreline, Seattle, Everett, Tacoma, Cascades).
  2. Wind vector orientation check on known test vectors (grid-relative vs earth-relative rotation verified in provenance).
  3. Spot-check representative cell values and UTC timestamps before and after conversion.
  4. Offline, no-network playback test reproduces a timestamped frame deterministically from the pack manifest, distinguishes observed echoes from modeled winds, and renders missing hours as gaps.
