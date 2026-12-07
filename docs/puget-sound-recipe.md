# Puget Sound Convergence Zone Offline Replay Recipe

This document describes the offline Puget Sound Convergence Zone (PSCZ) showcase
scene pack (`puget_sound_pscz`, [ROADMAP.md](../ROADMAP.md) Wave 7, issue #12).

## Privacy and Offline Contract

- The `swirltran` Fortran binary performs **zero network calls** and reads only
  local files or directories explicitly passed on the command line (`--replay DIR`).
- Offline archive replay is strictly separated from synthetic solver validation
  (`test/check_operators.f90`, `test/check_convection.f90`, `test/check_karman.f90`,
  `test/check_vorticity.f90`, `test/check_lbm.f90`).
- No replay or simulation output is presented as weather forecast or safety advice.

## Quick Offline Generation and Replay (100% Pure Fortran)

Generate the local schematic PSCZ scene pack (`scene_kind = 'archive_demo'`) and
replay it in truecolor or headlessly without any network access:

```sh
mkdir -p data/puget_sound_pscz
fpm run --profile release -- --gen-scene puget_sound_pscz --out data/puget_sound_pscz --size 160x96 --frames 24
COLORTERM=truecolor fpm run --profile release -- --replay data/puget_sound_pscz --theme ice --fps 8 --hud
fpm run --profile release -- --replay data/puget_sound_pscz --headless
```

The pack contains:
- `scene.nml`: standard Fortran 2018 namelist manifest (`format_version = 1`,
  `scene_kind = 'archive_demo'`, WGS84 bounding box `46.8N-48.3N, 124.2W-121.4W`,
  `dx_m = 1500`, `dy_m = 1500`, `dt_s = 300`, fields `band`, `u`, `v`, `terrain`,
  and payload CRC/bit checksum).
- `fields.bin`: raw `SWRLPK01` little-endian `real32` slabs validated for magic,
  version, endianness, exact byte size, finiteness, and checksum before any frame
  renders.

## Developer-Side Real Historical Archive Recipe (April 20, 2025 Candidate)

To build a real historical PSCZ pack offline on a developer workstation from public
open meteorological archives (never fetched by `swirltran` at runtime):

1. Obtain archived NOAA HRRR 3 km or UW WRF 1.33 km surface wind (`u10`, `v10`)
   and NOAA MRMS composite reflectivity / precipitation rate over the bounding box
   `46.8N-48.3N, 124.2W-121.4W` for the target episode (candidate: 2025-04-20 UTC).
2. Regrid onto a uniform `(nx, ny)` Cartesian box (`even ny`, e.g. `160x96`),
   normalize precipitation/reflectivity into `band` `[0, 1]`, and export column-major
   `real32` slabs matching the `SWRLPK01` binary layout in [docs/scene-pack.md](scene-pack.md).
3. Write `scene.nml` with `scene_kind = 'archive'`, cite the exact NOAA/UW source
   and timestamp in `source_desc`, compute the bit checksum via `swirltran_scene`,
   and verify offline playback with `fpm run -- --replay <dir> --headless`.
