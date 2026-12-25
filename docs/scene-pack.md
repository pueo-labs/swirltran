# Offline scene packs, synthetic generator, and archive replay

The application reads, validates and generates scene packs offline in standard Fortran 2018. A pack keeps the physical samples separate from their display settings.

## 1. Why one versioned offline format

Separating scene data from the solver and renderer gives swirltran three capabilities without breaking the zero-dependency rule:

1. **Solver-independent truth sets.** Analytical fields and expected invariants generated independently of the solver under test, so verification does not rely on the solver grading its own homework.
2. **Synthetic showcase scenes.** Stylized islands, ridges, shorelines, split/rejoin flow, moving bands, and controlled corruption or missing-data fixtures, generated offline in pure Fortran for renderer stress tests and ingestion tests.
3. **Archived real-world weather replay.** Historical events such as a Puget Sound Convergence Zone episode, prepared offline by a separate developer-side importer from public NOAA and USGS archives, and replayed deterministically in the zero-dependency Fortran app with full provenance.

An external user or lab can also bring their own gridded observations, terrain, or model output by writing the same documented packet locally, keeping their data outside the repository and running offline with no accounts, paid APIs, or telemetry.

## 2. Scene pack format (version 1)

Keep manifest metadata and provenance text on one line per value. ASCII controls (0 through 31, including tab and ESC, and 127) are rejected in checked text fields. Use spaces in labels. See [output path handling](datasets.md#protect-local-files) before writing a derived pack.

A scene pack is a single directory containing a human-readable standard Fortran namelist manifest (`scene.nml`) and a flat stream-binary field payload (`fields.bin`).

```text
<scene_dir>/
  scene.nml      ! Standard Fortran 2018 namelist manifest (format v1)
  fields.bin     ! Fortran unformatted stream payload with 40-byte header and slabs
  provenance.nml ! Required for archive, observed, model and modeled scenes
```

### Manifest (`scene.nml`) and Provenance Sidecar (`provenance.nml`)

Generate this small example from a fresh directory. The manifest below comes from the Fortran writer. Its checksum covers the two frames of data, including both zero velocity fields.

```sh
mkdir conduction
swirltran --gen-scene dry_conduction --size 8x4 --frames 2 --out conduction
swirltran open conduction --headless --frame 2 --frames 1
swirltran open conduction --query 1,1 --frame 2
```

```fortran
! swirltran scene pack manifest (format v1)
&scene_meta
  format_version = 1
  scene_kind     = 'truth'
  scene_id       = 'dry_conduction'
  title          = 'Analytical quiescent linear conduction profile T = 1 - z'
  generator_rev  = 'swirltran-2.4.2'
  seed           = 42
/
&grid_spec
  nx             = 8
  ny             = 4
  nt             = 2
  nfields        = 3
  dx_m           =   1.250000000000E-01
  dy_m           =   2.500000000000E-01
  dt_s           =   5.000000000000E-02
  nodata_value   =  -9.99900000E+03
  crs_desc       = 'cartesian-local'
  wind_convention = 'u_east_v_north'
/
&fields_spec
  field_names(1) = 'temp'
  field_units(1) = '1'
  field_names(2) = 'u'
  field_units(2) = 'm/s'
  field_names(3) = 'v'
  field_units(3) = 'm/s'
/
&provenance
  source_desc      = 'Closed-form Rayleigh-Benard conduction steady state (Nu = 1)'
  payload_checksum = '3CD64AC5'
/
```

The reader expects these four namelist groups in order. Fortran comments start with `!`. The software revision identifies the writer. The separate `format_version` identifies the binary layout. Version 1 accepts dimensions from 1 to 4,096 on each axis, 1 to 8 fields and 1 to 1,000 frames. The product of these four counts must be at most 64,000,000.

The optional `provenance.nml` contains the groups `&archive_provenance` and `&frame_times` in that order. The [reader and writer](../src/core/swirltran_scene_display.f90) define the accepted names. Archives and modeled scenes require version 1, a product ID, source object, 64 hexadecimal SHA-256 characters and at least one time entry per frame. Missing times use `UNAVAILABLE`. A grid imported from a local file can have labels such as `NPY-FRAME-0002` instead of UTC measurements. An explicit scale applies to the first field. Geographic bounds, when supplied, are outer cell edges in degrees.

The source digest records the original local file for CSV, TSV, NumPy and ESRI imports. Reading a pack checks its payload checksum and digest syntax. It does not retrieve or authenticate the original source. Older local packs can contain a placeholder of 64 zeros. To compare the original independently, use `swirltran --sha256 FILE`.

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
| `32..35` | `integer(int32)` | Element byte width (must be `4` for `real32`) |
| `36..39` | `integer(int32)` | Reserved (`0`) |
| `40..` | `real(real32)` slabs | Contiguous column-major `(nx, ny)` slabs, ordered by `t = 1..nt`, then `f = 1..nfields` |

### Reader validation contract

Before any replay or rendering starts, `swirltran_scene` verifies:

1. `format_version == 1` in both `scene.nml` and `fields.bin`, and magic equals `'SWRLPK01'`.
2. Endianness tag equals `16909060_int32` (failing clearly on byte-order mismatch rather than reading garbage).
3. File byte length equals `40 + int(nx, int64) * ny * nt * nfields * elem_bytes` exactly.
4. The eight-digit hexadecimal payload checksum matches `payload_checksum` in `scene.nml`. It is a deterministic regression check, separate from the SHA-256 source digest.
5. No `NaN` or `Inf` values appear in any slab (missing data uses the explicit `nodata_value` sentinel, never silent zeros or unflagged NaNs).
6. The reader requires matching dimensions, four-byte elements and a zero reserved word.

The first grid index increases eastward and the second northward for geographic packs. The sample in the southwest corner is `(1,1)`. The viewer flips rows for display, preserves the underlying values and treats only an exact match to the stored `real32` missing code as absent. The default code is `-9999`. Use `--field F` to select a displayed field. Queries report all fields. `--frame N` selects the first playback frame or the frame for a query or analysis. `--frames K` limits playback to the next K frames including N, ending at the last available frame. Indices start at one.

## 3. Pure-Fortran synthetic scene generator

The CLI (`app/main.f90 --gen-scene CASE --out DIR`, backed by `src/core/swirltran_scene_gen.f90`) generates versioned scene packs from a named case, grid and frame count (seed 42 by default) using 100% standard Fortran 2018 (no Python or GIS tools).

### Truth set (analytical, solver-independent)
- `uniform_shift`: constant velocity translating a scalar blob across the grid (exact conservation oracle).
- `divfree_plus_grad`: manufactured solenoidal velocity field plus a known scalar potential gradient with consistent boundary conditions (exact projection oracle).
- `taylor_green`: periodic analytical Taylor-Green decay over `nt` time slices.
- `solid_rotation`: rigid-body rotation of a Gaussian scalar blob.
- `dry_conduction`: linear thermal conduction profile `T = 1 - z` with zero velocity (Wave 4 control).

### Showcase and fault-injection set
- `ridge_split`: stylized island/ridge terrain mask with split-and-rejoin wind vectors and a moving synthetic convergence band (explicitly labeled `scene_kind = 'showcase'`, never presented as physical validation).
- `corrupt_missing` writes a structurally valid fixture with missing cells and a missing time slice. The [pack tests](../test/check_scene_pack.f90) separately exercise truncation and incorrect checksums.
- `puget_sound_pscz` generates a synthetic convergence band, wind and terrain for display tests. It contains no archived measurements.

### Hand-calculated oracle check
Unit tests include one tiny hand-calculated 4x4 scene pack whose manifest, binary header, byte size, and checksum are verified independently of `swirltran_scene_gen.f90`, preventing a shared bug in both generator and reader from hiding.

## 4. Real place, real sky: Puget Sound archive replay

The [Puget Sound replay recipe](puget-sound-recipe.md) reproduces one archived KATX radar frame at `2025-04-21T05:25:29Z` with registered terrain. It documents the timestamp audit, upstream data, redistribution limits and cell checks. The optional preparation script runs separately from the offline Fortran reader. No HRRR winds are included in that frame.

For a modeled global grid, see the [Earth guide](earth.md). For local arrays and station files, see the [data guide](datasets.md). Archive playback is for inspection and teaching. It does not provide an operational forecast.
