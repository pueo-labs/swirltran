#!/usr/bin/env python3
"""Reproducible offline builder for one verified Seattle convergence-zone radar
frame + registered terrain overlay in swirltran SWRLPK01 + provenance.nml format.

Uses ONLY Python 3 standard library (zero external packages, zero API keys,
zero paid services). Strictly outside swirltran's Fortran build and runtime.

Pinned public archive inputs:
  1. Radar: NOAA NEXRAD Level II WSR-88D volume scan from KATX (Camano Island, WA)
     Object: 2025/04/21/KATX/KATX20250421_052529_V06
     Valid UTC (el_num=1, 0.27 deg): 2025-04-21T05:25:29Z (22:25 PDT, April 20 evening)
     License: US Government Public Domain (17 U.S.C. 105)
  2. Terrain: AWS Open Data elevation-tiles-prod Terrarium zoom-7 PNG tiles
     (7/19/44, 7/19/45, 7/20/44, 7/20/45; US region derived from USGS 3DEP/NED).
"""

import argparse
import bz2
from datetime import datetime, timedelta, timezone
import hashlib
import math
from pathlib import Path
import struct
import sys
import urllib.request
import zlib

KATX_OBJECT = "2025/04/21/KATX/KATX20250421_052529_V06"
KATX_URL = f"https://unidata-nexrad-level2.s3.amazonaws.com/{KATX_OBJECT}"
KATX_SHA256 = "f67a4a75204c729032a937cef410550f310a41e037c1f312efd09b0e8d2f105f"

TERRAIN_ZOOM = 7
TERRAIN_TILES = {
    (19, 44): "709c9cf63f315de3f077ee027b6964c34514e54c85d4d6158a02f559ef62279b",
    (19, 45): "61b894b9bc6432c96d3a8423023253d3cf6f1f191faaf16f09d02d242f575fa7",
    (20, 44): "9b9925f7eb15aa871e540bfa6314eb1bb2515fa3d4b6c5bb4672b102e2fad960",
    (20, 45): "d12726089ab9afbe0930b6ff5729d2f691b32e3df4e252d2b9c2a138d6383f97",
}

LON_MIN, LON_MAX = -124.2, -121.4
LAT_MIN, LAT_MAX = 46.8, 48.3
NX, NY = 160, 96
NODATA = -9999.0
NO_ECHO_DBZ = -32.0

LANDMARKS = [
    ("KATX_cone",    48.1946, -122.4957),
    ("Seattle",      47.6062, -122.3321),
    ("Bellevue_I90", 47.5800, -122.1500),
    ("SeaTac",       47.4502, -122.3088),
    ("Everett",      47.9790, -122.2021),
    ("Tacoma",       47.2529, -122.4443),
    ("Olympia",      47.0379, -122.9007),
    ("Mt_Olympus",   47.8013, -123.7108),
    ("SnoqualmiePs", 47.4240, -121.4137),
    ("Mt_Rainier",   46.8523, -121.7603),
    ("Puget_Sound",  47.6200, -122.4300),
]


MAX_ARCHIVE_BYTES = 64 * 1024 * 1024


def fetch_verified(url: str, cache_path: Path, expected_sha256: str) -> bytes:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    if cache_path.exists():
        data = cache_path.read_bytes()
        got = hashlib.sha256(data).hexdigest()
        if got != expected_sha256:
            raise RuntimeError(
                f"SHA-256 mismatch for cached {cache_path.name}: got {got}, expected {expected_sha256}"
            )
        return data
    req = urllib.request.Request(url, headers={"User-Agent": "swirltran-archive-tool/1.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = resp.read(MAX_ARCHIVE_BYTES + 1)
    if len(data) > MAX_ARCHIVE_BYTES:
        raise RuntimeError(f"Download exceeds {MAX_ARCHIVE_BYTES} byte safety cap: {url}")
    got = hashlib.sha256(data).hexdigest()
    if got != expected_sha256:
        raise RuntimeError(
            f"SHA-256 mismatch for {cache_path.name}: got {got}, expected {expected_sha256}"
        )
    tmp_path = cache_path.with_suffix(cache_path.suffix + ".tmp")
    tmp_path.write_bytes(data)
    tmp_path.replace(cache_path)
    return data


def decode_katx_lowest_ref(raw: bytes):
    pos = 24
    radials = []
    vol_date = None
    vol_ms = None
    while pos + 4 <= len(raw):
        blk_len, = struct.unpack(">i", raw[pos : pos + 4])
        pos += 4
        if blk_len == 0:
            break
        nbytes = abs(blk_len)
        if pos + nbytes > len(raw):
            raise RuntimeError("Truncated NEXRAD block")
        chunk = raw[pos : pos + nbytes]
        pos += nbytes
        if chunk[:2] == b"BZ":
            dec = bz2.BZ2Decompressor()
            data = dec.decompress(chunk, max_length=MAX_ARCHIVE_BYTES + 1)
            if len(data) > MAX_ARCHIVE_BYTES:
                raise RuntimeError("NEXRAD decompressed block exceeds safety cap")
        else:
            data = chunk
        off = 0
        while off + 28 <= len(data):
            msz_hw, _, mtype, _, _, _, _, _ = struct.unpack(">HBBHHIHH", data[off + 12 : off + 28])
            if mtype == 31:
                mbytes = msz_hw * 2
                end_m = off + 12 + mbytes
                if end_m > len(data) or mbytes < 48:
                    break
                m = data[off + 28 : end_m]
                if len(m) < 32:
                    break
                col_ms, col_date, _, az_ang = struct.unpack(">IHHf", m[4:16])
                _, _, _, _, _, el_num, _, el_ang = struct.unpack(">BBHBBBBf", m[16:28])
                if el_num == 1:
                    if vol_date is None:
                        vol_date, vol_ms = col_date, col_ms
                    nblk, = struct.unpack(">H", m[30:32])
                    if 32 + 4 * nblk > len(m):
                        break
                    ptrs = struct.unpack(f">{nblk}I", m[32 : 32 + 4 * nblk])
                    lat = lon = elev_m = None
                    for p in ptrs:
                        if p == 0 or p + 4 > len(m):
                            continue
                        tag = m[p : p + 4]
                        if tag == b"RVOL" and p + 20 <= len(m):
                            lat, lon, site_h, feed_h = struct.unpack(">ffhH", m[p + 8 : p + 20])
                            elev_m = site_h + feed_h
                        elif tag == b"DREF" and p + 28 <= len(m):
                            ng, fg, gs, _, _, _, _, sc, of = struct.unpack(
                                ">HHHHHBBff", m[p + 8 : p + 28]
                            )
                            if p + 28 + ng <= len(m):
                                gates = m[p + 28 : p + 28 + ng]
                                radials.append((az_ang, el_ang, fg, gs, sc, of, gates, lat, lon, elev_m))
                off += 12 + max(mbytes, 16)
            else:
                off += 2432
    if vol_date is None or vol_ms is None or not radials:
        raise RuntimeError("No valid NEXRAD lowest-elevation reflectivity radials decoded")
    radials.sort(key=lambda r: r[0])
    t_utc = datetime(1970, 1, 1, tzinfo=timezone.utc) + timedelta(
        days=vol_date - 1, milliseconds=vol_ms
    )
    return t_utc.strftime("%Y-%m-%dT%H:%M:%SZ"), radials


def decode_rgb_png(data: bytes):
    if len(data) < 8 or data[:8] != b"\x89PNG\r\n\x1a\n":
        raise RuntimeError("Invalid PNG signature")
    pos = 8
    idat = bytearray()
    w = h = bd = ct = 0
    while pos + 12 <= len(data):
        ln, = struct.unpack(">I", data[pos : pos + 4])
        if pos + 12 + ln > len(data):
            raise RuntimeError("Truncated PNG chunk")
        ctype = data[pos + 4 : pos + 8]
        pay = data[pos + 8 : pos + 8 + ln]
        if ctype == b"IHDR":
            if ln < 13:
                raise RuntimeError("Malformed PNG IHDR")
            w, h, bd, ct = struct.unpack(">IIBB", pay[:10])
        elif ctype == b"IDAT":
            if len(idat) + ln > MAX_ARCHIVE_BYTES:
                raise RuntimeError("PNG IDAT exceeds safety cap")
            idat.extend(pay)
        elif ctype == b"IEND":
            break
        pos += 12 + ln
    if w <= 0 or h <= 0 or bd != 8 or ct not in (2, 6):
        raise RuntimeError(f"Unsupported PNG format: {w}x{h} bd={bd} ct={ct}")
    bpp = 3 if ct == 2 else 4
    zdec = zlib.decompressobj()
    raw = zdec.decompress(bytes(idat), MAX_ARCHIVE_BYTES + 1)
    if len(raw) > MAX_ARCHIVE_BYTES:
        raise RuntimeError("PNG decompressed raster exceeds safety cap")
    stride = w * bpp + 1
    if len(raw) < h * stride:
        raise RuntimeError("Truncated PNG scanline buffer")
    rows = []
    prev = bytearray(w * bpp)
    for y in range(h):
        ft = raw[y * stride]
        row = bytearray(raw[y * stride + 1 : (y + 1) * stride])
        if ft == 1:
            for i in range(bpp, len(row)):
                row[i] = (row[i] + row[i - bpp]) & 0xFF
        elif ft == 2:
            for i in range(len(row)):
                row[i] = (row[i] + prev[i]) & 0xFF
        elif ft == 3:
            for i in range(len(row)):
                a = row[i - bpp] if i >= bpp else 0
                row[i] = (row[i] + ((a + prev[i]) >> 1)) & 0xFF
        elif ft == 4:
            for i in range(len(row)):
                a = row[i - bpp] if i >= bpp else 0
                b = prev[i]
                c = prev[i - bpp] if i >= bpp else 0
                p = a + b - c
                pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
                pr = a if (pa <= pb and pa <= pc) else (b if pb <= pc else c)
                row[i] = (row[i] + pr) & 0xFF
        rows.append(row)
        prev = row
    return w, h, bpp, rows


def sample_katx(radials, lat: float, lon: float):
    rlat, rlon = radials[0][7], radials[0][8]
    dlat = (lat - rlat) * 111194.9266
    dlon = (lon - rlon) * 111194.9266 * math.cos(math.radians(0.5 * (lat + rlat)))
    rng = math.hypot(dlat, dlon)
    az = math.degrees(math.atan2(dlon, dlat)) % 360.0
    # Binary search nearest radial by azimuth (radials sorted 0..360)
    lo, hi = 0, len(radials) - 1
    while lo < hi:
        mid = (lo + hi) // 2
        if radials[mid][0] < az:
            lo = mid + 1
        else:
            hi = mid
    cand = [radials[lo], radials[(lo - 1) % len(radials)]]
    best = min(cand, key=lambda r: min(abs(r[0] - az), 360.0 - abs(r[0] - az)))
    gi = int(round((rng - best[2]) / best[3]))
    if gi < 0 or gi >= len(best[6]):
        return NODATA
    raw_v = best[6][gi]
    if raw_v == 0:
        return NO_ECHO_DBZ
    if raw_v == 1:
        return NODATA
    return (raw_v - best[5]) / best[4]


def sample_terrain(tile_imgs, lat: float, lon: float) -> float:
    n = 2 ** TERRAIN_ZOOM
    fx = (lon + 180.0) / 360.0 * n
    lat_r = math.radians(lat)
    fy = (1.0 - math.log(math.tan(lat_r) + 1.0 / math.cos(lat_r)) / math.pi) / 2.0 * n
    tx, ty = int(fx), int(fy)
    w, h, bpp, rows = tile_imgs[(tx, ty)]
    px = min(w - 1, max(0, int((fx - tx) * w)))
    py = min(h - 1, max(0, int((fy - ty) * h)))
    r = rows[py][px * bpp]
    g = rows[py][px * bpp + 1]
    b = rows[py][px * bpp + 2]
    return (r * 256.0 + g + b / 256.0) - 32768.0


def fnv_bit_checksum_sp(slabs_col_major) -> str:
    """Exact match to swirltran_reduce::bit_checksum_sp (byte-wise 32-bit FNV-1a on IEEE float32)."""
    h = 2166136261
    mask = 0xFFFFFFFF
    for slab in slabs_col_major:
        for v in slab:
            fv = 0.0 if v == 0.0 else float(v)
            for b in struct.pack("<f", fv):
                h = ((h ^ b) * 16777619) & mask
    return f"{h:08X}"


def main():
    ap = argparse.ArgumentParser(description="Build verified Seattle KATX radar + terrain SWRLPK01 pack")
    ap.add_argument("--out", required=True, help="Output scene-pack directory")
    ap.add_argument("--cache", default=".agents/archive_cache", help="Local cache for downloaded inputs")
    args = ap.parse_args()

    out_dir = Path(args.out)
    cache_dir = Path(args.cache)
    out_dir.mkdir(parents=True, exist_ok=True)

    print("1. Fetching & SHA-256 verifying pinned NOAA NEXRAD Level II KATX volume...")
    katx_raw = fetch_verified(KATX_URL, cache_dir / "KATX20250421_052529_V06", KATX_SHA256)
    valid_utc, radials = decode_katx_lowest_ref(katx_raw)
    r0 = radials[0]
    mean_el = sum(r[1] for r in radials) / len(radials)
    print(f"   Verified KATX: valid_utc={valid_utc} radials={len(radials)} mean_el={mean_el:.2f}deg "
          f"first_gate={r0[2]}m sp={r0[3]}m")

    print("2. Fetching & SHA-256 verifying 4 AWS Open Data Terrarium zoom-7 terrain tiles...")
    tile_imgs = {}
    terrain_hasher = hashlib.sha256()
    for (tx, ty), exp_sha in sorted(TERRAIN_TILES.items()):
        url = f"https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{TERRAIN_ZOOM}/{tx}/{ty}.png"
        tbytes = fetch_verified(url, cache_dir / f"terrarium_{TERRAIN_ZOOM}_{tx}_{ty}.png", exp_sha)
        terrain_hasher.update(tbytes)
        tile_imgs[(tx, ty)] = decode_rgb_png(tbytes)
    terrain_bundle_sha = terrain_hasher.hexdigest()
    print(f"   Verified 4 terrain tiles: combined sha256={terrain_bundle_sha}")

    print(f"3. Gridding onto {NX}x{NY} EPSG:4326 ({LAT_MIN}N..{LAT_MAX}N, {LON_MIN}E..{LON_MAX}E)...")
    # Column-major order: ix varies fastest (1..NX), then iy (1..NY)
    refl_slab = []
    terr_slab = []
    n_echo = n_no_echo = n_nocov = 0
    for iy in range(1, NY + 1):
        lat = LAT_MIN + (iy - 0.5) / NY * (LAT_MAX - LAT_MIN)
        for ix in range(1, NX + 1):
            lon = LON_MIN + (ix - 0.5) / NX * (LON_MAX - LON_MIN)
            dbz = sample_katx(radials, lat, lon)
            elev = sample_terrain(tile_imgs, lat, lon)
            refl_slab.append(struct.unpack("<f", struct.pack("<f", dbz))[0])
            terr_slab.append(struct.unpack("<f", struct.pack("<f", elev))[0])
            if abs(dbz - NODATA) < 1.0:
                n_nocov += 1
            elif dbz <= -10.0:
                n_no_echo += 1
            else:
                n_echo += 1

    checksum = fnv_bit_checksum_sp([refl_slab, terr_slab])
    print(f"   Grid counts: echo={n_echo} valid_no_echo={n_no_echo} no_coverage={n_nocov} "
          f"pack_checksum=0x{checksum}")

    # Write fields.bin (SWRLPK01)
    bin_path = out_dir / "fields.bin"
    with bin_path.open("wb") as f:
        f.write(b"SWRLPK01")
        f.write(struct.pack("<8i", 1, 0x01020304, NX, NY, 1, 2, 4, 0))
        f.write(struct.pack(f"<{len(refl_slab)}f", *refl_slab))
        f.write(struct.pack(f"<{len(terr_slab)}f", *terr_slab))

    # Write scene.nml (v1)
    dx_m = (LON_MAX - LON_MIN) * 111194.9266 * math.cos(math.radians(0.5 * (LAT_MIN + LAT_MAX))) / NX
    dy_m = (LAT_MAX - LAT_MIN) * 111194.9266 / NY
    nml = f"""! swirltran scene pack manifest (format v1)
&scene_meta
  format_version = 1
  scene_kind     = 'archive'
  scene_id       = 'seattle_katx_20250421_0525z'
  title          = 'Observed KATX {mean_el:.2f} deg reflectivity and terrain (Seattle PSCZ, {valid_utc})'
  generator_rev  = 'build_seattle_pscz_pack-1.0'
  seed           = 0
/
&grid_spec
  nx             = {NX}
  ny             = {NY}
  nt             = 1
  nfields        = 2
  dx_m           = {dx_m:.12e}
  dy_m           = {dy_m:.12e}
  dt_s           = 3.000000000000e+02
  nodata_value   = -9.99900000e+03
  crs_desc       = 'EPSG:4326:46.8N-48.3N,-124.2E--121.4E'
  wind_convention = 'none'
/
&fields_spec
  field_names(1) = 'reflectivity_dbz'
  field_units(1) = 'dBZ'
  field_names(2) = 'terrain_m'
  field_units(2) = 'm'
/
&provenance
  source_desc      = 'NOAA NEXRAD Level II KATX ({mean_el:.2f} deg REF) + AWS Terrarium z7 terrain'
  payload_checksum = '{checksum}'
/
"""
    (out_dir / "scene.nml").write_text(nml, encoding="utf-8")

    # Write provenance.nml sidecar (v1)
    prov = f"""! swirltran scene pack provenance sidecar (version 1)
&archive_provenance
  provenance_version = 1
  product_id         = 'NOAA_NEXRAD_L2_KATX'
  archive_object     = '{KATX_OBJECT}'
  archive_sha256     = '{KATX_SHA256}'
  source_url         = '{KATX_URL}'
  redistribution     = 'US Govt Public Domain (NEXRAD, 17 USC 105); AWS Open Data Terrarium z7 (attribution)'
  source_geometry    = 'KATX {r0[7]:.5f}N {r0[8]:.5f}E elev {r0[9]}m; el={mean_el:.2f}deg 720x0.5deg 1832x250m first=2125m'
  crop_reprojection  = 'nearest-gate polar to 160x96 EPSG:4326 box 46.8N-48.3N, -124.2E..-121.4E'
  missingness_policy = 'raw=0 -> -32.0 dBZ valid clear-air no-echo; raw=1 or out-of-range/cone -> -9999.0 NO_COVERAGE'
  terrain_source     = 's3://elevation-tiles-prod/terrarium/7/{{19,20}}/{{44,45}}.png'
  terrain_sha256     = '{terrain_bundle_sha}'
  has_explicit_scale = .true.
  scale_min          = -1.00000000e+01
  scale_max          =  6.50000000e+01
  scale_units        = 'dBZ'
  no_echo_threshold  = -1.00000000e+01
  has_bbox           = .true.
  lon_min            = -1.242000000000e+02
  lon_max            = -1.214000000000e+02
  lat_min            =  4.680000000000e+01
  lat_max            =  4.830000000000e+01
/
&frame_times
  n_times = 1
  valid_utc(1) = '{valid_utc}'
/
"""
    (out_dir / "provenance.nml").write_text(prov, encoding="utf-8")

    # 4. Landmark & source-vs-grid verification table
    print("4. Landmark & source-vs-gridded verification:")
    print(f"   {'Landmark':14s} {'Cell':>9s} {'Src dBZ':>9s} {'Grid dBZ':>9s} {'Src Elev':>9s} {'Grid Elev':>10s}")
    for name, lat, lon in LANDMARKS:
        ix = max(1, min(NX, int(math.floor((lon - LON_MIN) / (LON_MAX - LON_MIN) * NX)) + 1))
        iy = max(1, min(NY, int(math.floor((lat - LAT_MIN) / (LAT_MAX - LAT_MIN) * NY)) + 1))
        idx = (iy - 1) * NX + (ix - 1)
        src_dbz = sample_katx(radials, lat, lon)
        grd_dbz = refl_slab[idx]
        src_el = sample_terrain(tile_imgs, lat, lon)
        grd_el = terr_slab[idx]
        print(f"   {name:14s} ({ix:3d},{iy:2d}) {src_dbz:9.1f} {grd_dbz:9.1f} {src_el:8.1f}m {grd_el:9.1f}m")
    print(f"Wrote verified pack to {out_dir} (payload_checksum=0x{checksum})")


if __name__ == "__main__":
    main()
