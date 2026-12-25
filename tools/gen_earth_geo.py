#!/usr/bin/env python3
"""Generate src/core/swirltran_earth_geo.f90 from public-domain Natural Earth 1:50m,
SRTM15+ V2.7 (Tozer et al., 2019), NASA Blue Marble Next Generation, and NASA
VIIRS Black Marble global datasets.

Reproducible offline builder (developer tool; runtime swirltran stays 100% pure
standard Fortran 2018 with zero external dependencies and zero network calls).

Inputs (cached locally, never committed):
  - ne_50m_land.geojson   (Natural Earth 1:50m Land, Public Domain / CC0)
  - ne_50m_lakes.geojson  (Natural Earth 1:50m Lakes, Public Domain / CC0)
  - srtm15_15m_z.bin      (SRTM15+ V2.7 15-arcmin elevation int16 LE, scale 0.5 m)
  - earth_day_720x360.rgb (NASA Blue Marble Next Generation 30m RGB24, Public Domain)
  - earth_night_720x360.rgb (NASA VIIRS Black Marble 30m RGB24, Public Domain)
"""
import argparse
import json
import os
import random
import struct

B64 = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz-_"
LAND_NX = 2880
LAND_NY = 1440
DEM_NX = 720
DEM_NY = 360


def iter_rings(fc):
    rings = []
    for feat in fc["features"]:
        g = feat.get("geometry")
        if not g:
            continue
        t = g["type"]
        if t == "Polygon":
            for r in g["coordinates"]:
                rings.append(r)
        elif t == "MultiPolygon":
            for poly in g["coordinates"]:
                for r in poly:
                    rings.append(r)
    return rings


def rasterize_even_odd(rings, nx, ny):
    edges_by_row = [[] for _ in range(ny)]
    for ring in rings:
        n = len(ring)
        for k in range(n - 1):
            x0, y0 = ring[k][0], ring[k][1]
            x1, y1 = ring[k + 1][0], ring[k + 1][1]
            if y0 == y1:
                continue
            if y0 > y1:
                x0, y0, x1, y1 = x1, y1, x0, y0
            j_top = max(0, int((90.0 - y1) * ny / 180.0 - 0.5) - 1)
            j_bot = min(ny - 1, int((90.0 - y0) * ny / 180.0 - 0.5) + 1)
            inv_dy = (x1 - x0) / (y1 - y0)
            for j in range(j_top, j_bot + 1):
                lat = 90.0 - (j + 0.5) * 180.0 / ny
                if y0 < lat <= y1:
                    lon = x0 + (lat - y0) * inv_dy
                    edges_by_row[j].append(lon)
    spans_by_row = []
    for j in range(ny):
        xs = sorted(edges_by_row[j])
        row_spans = []
        for k in range(0, len(xs) - 1, 2):
            i0 = max(0, min(nx, int((xs[k] + 180.0) * nx / 360.0 + 0.5)))
            i1 = max(0, min(nx, int((xs[k + 1] + 180.0) * nx / 360.0 + 0.5)))
            if i1 > i0:
                if row_spans and i0 <= row_spans[-1][1]:
                    row_spans[-1] = (row_spans[-1][0], max(row_spans[-1][1], i1))
                else:
                    row_spans.append((i0, i1))
        spans_by_row.append(row_spans)
    return spans_by_row


def build_land_spans(land_path, lakes_path):
    land = json.load(open(land_path, "r", encoding="utf-8"))
    lakes = json.load(open(lakes_path, "r", encoding="utf-8"))
    land_rings = iter_rings(land)
    lake_rings = iter_rings(lakes)

    land_sp = rasterize_even_odd(land_rings, LAND_NX, LAND_NY)
    lake_sp = rasterize_even_odd(lake_rings, LAND_NX, LAND_NY)
    row_off = [1]
    spans = []
    for j in range(LAND_NY):
        row = bytearray(LAND_NX)
        for a, b in land_sp[j]:
            row[a:b] = b"\x01" * (b - a)
        for a, b in lake_sp[j]:
            row[a:b] = b"\x00" * (b - a)
        i = 0
        while i < LAND_NX:
            if row[i]:
                i0 = i + 1
                while i < LAND_NX and row[i]:
                    i += 1
                spans.append((i0, i))
            else:
                i += 1
        row_off.append(len(spans) + 1)

    # Also build 720x360 land mask for satellite albedo/night-light masking.
    land_sp_d = rasterize_even_odd(land_rings, DEM_NX, DEM_NY)
    lake_sp_d = rasterize_even_odd(lake_rings, DEM_NX, DEM_NY)
    land_mask_720 = bytearray(DEM_NX * DEM_NY)
    for j in range(DEM_NY):
        row = bytearray(DEM_NX)
        for a, b in land_sp_d[j]:
            row[a:b] = b"\x01" * (b - a)
        for a, b in lake_sp_d[j]:
            row[a:b] = b"\x00" * (b - a)
        land_mask_720[j * DEM_NX : (j + 1) * DEM_NX] = row

    return row_off, spans, land_mask_720


def quant_elev(m):
    if m >= 0.0:
        return min(63, int(round(63.0 * (min(6400.0, m) / 6400.0) ** 0.65)))
    return -min(63, int(round(63.0 * (min(9000.0, -m) / 9000.0) ** 0.65)))


def build_dem_nibbles(srtm15_bin):
    zs = struct.unpack(f"<{1440 * 720}h", open(srtm15_bin, "rb").read())
    row_nib_off = [0]
    nibs = []
    for j_ns in range(DEM_NY):
        j0 = 719 - 2 * j_ns
        j1 = 718 - 2 * j_ns
        row_q = []
        for i in range(DEM_NX):
            vs = [
                zs[j0 * 1440 + 2 * i] * 0.5,
                zs[j0 * 1440 + 2 * i + 1] * 0.5,
                zs[j1 * 1440 + 2 * i] * 0.5,
                zs[j1 * 1440 + 2 * i + 1] * 0.5,
            ]
            pos = [v for v in vs if v > 0.0]
            neg = [v for v in vs if v <= 0.0]
            if len(pos) >= 2:
                val = sum(pos) / len(pos)
            elif len(neg) == 4:
                val = sum(neg) * 0.25
            else:
                val = sum(vs) * 0.25
            row_q.append(quant_elev(val))
        prev = 0
        i = 0
        while i < DEM_NX:
            r = 0
            while i + r < DEM_NX and row_q[i + r] == prev and r < 273:
                r += 1
            if r >= 18:
                rem = r - 18
                nibs.extend([15, (rem >> 4) & 15, rem & 15])
                i += r
                continue
            if r >= 3:
                nibs.extend([13, r - 2])
                i += r
                continue
            d = row_q[i] - prev
            if -6 <= d <= 6:
                nibs.append(d + 6)
            else:
                av = row_q[i] + 64
                nibs.extend([14, (av >> 4) & 15, av & 15])
            prev = row_q[i]
            i += 1
        row_nib_off.append(len(nibs))
    return row_nib_off, nibs


def build_nasa_albedo(day_rgb_path, land_mask):
    raw = open(day_rgb_path, "rb").read()
    # Normalize July Antarctic twilight gray (lat < -64) to natural sunlit snow albedo
    # so dynamic solar terminator shading renders Antarctica accurately year-round.
    rgb = bytearray(raw)
    for j in range(DEM_NY):
        lat = 90.0 - (j + 0.5) * 180.0 / DEM_NY
        if lat < -64.0:
            for i in range(DEM_NX):
                idx = j * DEM_NX + i
                if land_mask[idx]:
                    k = idx * 3
                    # Preserve subtle sastrugi/topographic brightness variation around bright ice.
                    lum = (rgb[k] + rgb[k + 1] + rgb[k + 2]) / 3.0
                    f = max(0.85, min(1.04, 0.90 + (lum - 140.0) / 300.0))
                    rgb[k] = min(250, int(round(230.0 * f)))
                    rgb[k + 1] = min(252, int(round(237.0 * f)))
                    rgb[k + 2] = min(255, int(round(247.0 * f)))

    # Collect interior land RGB pixels for 63-color perceptual k-means palette.
    pts = []
    for j in range(1, DEM_NY - 1):
        for i in range(DEM_NX):
            idx = j * DEM_NX + i
            il = j * DEM_NX + ((i - 1) % DEM_NX)
            ir = j * DEM_NX + ((i + 1) % DEM_NX)
            if land_mask[idx] and land_mask[il] and land_mask[ir] and land_mask[idx - DEM_NX] and land_mask[idx + DEM_NX]:
                k = idx * 3
                pts.append((rgb[k], rgb[k + 1], rgb[k + 2]))

    rng = random.Random(2026)
    centers = [list(pts[rng.randrange(len(pts))]) for _ in range(63)]
    sample = pts[::2]
    for _ in range(14):
        sums = [[0.0, 0.0, 0.0, 0] for _ in range(63)]
        for r, g, b in sample:
            best_c, best_d = 0, 1e18
            for ci, (cr, cg, cb) in enumerate(centers):
                # Perceptual RGB weighting (2, 4, 3).
                d = 2.0 * (r - cr) ** 2 + 4.0 * (g - cg) ** 2 + 3.0 * (b - cb) ** 2
                if d < best_d:
                    best_d, best_c = d, ci
            s = sums[best_c]
            s[0] += r
            s[1] += g
            s[2] += b
            s[3] += 1
        for ci, s in enumerate(sums):
            if s[3] > 0:
                centers[ci] = [s[0] / s[3], s[1] / s[3], s[2] / s[3]]

    pal = [(0, 0, 0)] + [
        (max(0, min(255, int(round(c[0])))),
         max(0, min(255, int(round(c[1])))),
         max(0, min(255, int(round(c[2])))))
        for c in centers
    ]

    # Quantize every land pixel (replacing any ocean-blue coastal bleed from nearest pure-land cell).
    qgrid = [0] * (DEM_NX * DEM_NY)
    for j in range(DEM_NY):
        for i in range(DEM_NX):
            idx = j * DEM_NX + i
            if not land_mask[idx]:
                continue
            k = idx * 3
            r, g, b = rgb[k], rgb[k + 1], rgb[k + 2]
            if b > r + 18 and b > g + 18 and 1 < j < DEM_NY - 2:
                found = False
                for rad in (1, 2):
                    for dj in range(-rad, rad + 1):
                        for di in range(-rad, rad + 1):
                            ii = (i + di) % DEM_NX
                            jj = max(0, min(DEM_NY - 1, j + dj))
                            if land_mask[jj * DEM_NX + ii]:
                                kk = (jj * DEM_NX + ii) * 3
                                rr, gg, bb = rgb[kk], rgb[kk + 1], rgb[kk + 2]
                                if not (bb > rr + 18 and bb > gg + 18):
                                    r, g, b = rr, gg, bb
                                    found = True
                                    break
                        if found:
                            break
                    if found:
                        break
            best_c, best_d = 1, 1e18
            for ci in range(1, 64):
                cr, cg, cb = pal[ci]
                d = 2.0 * (r - cr) ** 2 + 4.0 * (g - cg) ** 2 + 3.0 * (b - cb) ** 2
                if d < best_d:
                    best_d, best_c = d, ci
            qgrid[idx] = best_c

    # Encode 720x360 albedo indices as RLE byte stream:
    #   0..63   -> literal palette index
    #   64..127 -> repeat 0 (ocean) (b - 62) times [2..65]
    #   128..255 -> repeat prev (b - 126) times [2..129]
    out = bytearray()
    for j in range(DEM_NY):
        i = 0
        prev = 0
        row_base = j * DEM_NX
        while i < DEM_NX:
            v = qgrid[row_base + i]
            r = 1
            while i + r < DEM_NX and qgrid[row_base + i + r] == v and r < 129:
                r += 1
            if v == 0 and r >= 2:
                take = min(r, 65)
                out.append(62 + take)
                prev = 0
                i += take
            elif v == prev and r >= 2:
                out.append(126 + r)
                i += r
            else:
                out.append(v)
                prev = v
                i += 1
    return pal, bytes(out)


def build_nasa_night(night_rgb_path, land_mask):
    raw = open(night_rgb_path, "rb").read()
    # Extract pure VIIRS urban night lights above the moonlit blue-gray land floor.
    # Pack each lit cell into 24 bits (4 base64 chars):
    #   ix (10 bits, 1..720), iy (9 bits, 1..360), q (4 bits, 1..15)
    cells = []
    for j in range(DEM_NY):
        for i in range(DEM_NX):
            idx = j * DEM_NX + i
            if not land_mask[idx]:
                continue
            k = idx * 3
            r, g, b = raw[k], raw[k + 1], raw[k + 2]
            city = max(0, max(r - max(36, int(b * 0.74)), (r + g) // 2 - 58))
            if city >= 4:
                q = min(15, 1 + (city - 4) * 14 // 96)
                cells.append((i + 1, j + 1, q))
    return cells


def encode_spans_b64(spans):
    chars = []
    for i0, i1 in spans:
        chars.append(B64[(i0 >> 6) & 63])
        chars.append(B64[i0 & 63])
        chars.append(B64[(i1 >> 6) & 63])
        chars.append(B64[i1 & 63])
    s = "".join(chars)
    return [s[k : k + 96].ljust(96, "0") for k in range(0, len(s), 96)]


def encode_nibs_b64(nibs):
    pad = (-len(nibs)) % 3
    arr = list(nibs) + [6] * pad
    chars = []
    for k in range(0, len(arr), 3):
        v = (arr[k] << 8) | (arr[k + 1] << 4) | arr[k + 2]
        chars.append(B64[(v >> 6) & 63])
        chars.append(B64[v & 63])
    s = "".join(chars)
    return [s[k : k + 96].ljust(96, "0") for k in range(0, len(s), 96)]


def encode_bytes_b64(data):
    # Pack 3 bytes (24 bits) into 4 base64 chars -> 72 bytes per 96-char line.
    pad = (-len(data)) % 3
    arr = data + b"\x00" * pad
    chars = []
    for k in range(0, len(arr), 3):
        v = (arr[k] << 16) | (arr[k + 1] << 8) | arr[k + 2]
        chars.append(B64[(v >> 18) & 63])
        chars.append(B64[(v >> 12) & 63])
        chars.append(B64[(v >> 6) & 63])
        chars.append(B64[v & 63])
    s = "".join(chars)
    return [s[k : k + 96].ljust(96, "0") for k in range(0, len(s), 96)]


def encode_night_b64(cells):
    # Pack (ix[1..720], iy[1..360], q[1..15]) into 24 bits -> 4 base64 chars (24 cells/line).
    chars = []
    for ix, iy, q in cells:
        v = ix | (iy << 10) | (q << 19)
        chars.append(B64[(v >> 18) & 63])
        chars.append(B64[(v >> 12) & 63])
        chars.append(B64[(v >> 6) & 63])
        chars.append(B64[v & 63])
    s = "".join(chars)
    return [s[k : k + 96].ljust(96, "0") for k in range(0, len(s), 96)]


def fmt_int_array(name, vals, per_line=12):
    out = [f"  integer(int32), parameter :: {name}({len(vals)}) = [ &"]
    for k in range(0, len(vals), per_line):
        chunk = vals[k : k + per_line]
        tail = " ]" if k + per_line >= len(vals) else ", &"
        out.append("    " + ", ".join(f"{v:6d}" for v in chunk) + tail)
    return "\n".join(out)


def fmt_str_array(name, lines, max_chunk=200):
    if len(lines) <= max_chunk:
        out = [f"  character(len=96), parameter :: {name}({len(lines)}) = [ &"]
        for idx, ln in enumerate(lines):
            tail = " ]" if idx == len(lines) - 1 else ", &"
            out.append(f"    '{ln}'{tail}")
        return "\n".join(out)
    out = []
    parts = []
    for cidx in range(0, len(lines), max_chunk):
        sub = lines[cidx : cidx + max_chunk]
        pname = f"{name}_{len(parts) + 1:02d}"
        parts.append(pname)
        out.append(f"  character(len=96), parameter :: {pname}({len(sub)}) = [ &")
        for idx, ln in enumerate(sub):
            tail = " ]" if idx == len(sub) - 1 else ", &"
            out.append(f"    '{ln}'{tail}")
    out.append(f"  character(len=96), parameter :: {name}({len(lines)}) = [ &")
    out.append("    " + ", ".join(parts) + " ]")
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--src-dir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    row_off, spans, land_mask_720 = build_land_spans(
        os.path.join(args.src_dir, "ne_50m_land.geojson"),
        os.path.join(args.src_dir, "ne_50m_lakes.geojson"),
    )
    dem_row_off, dem_nibs = build_dem_nibbles(
        os.path.join(args.src_dir, "srtm15_15m_z.bin")
    )
    alb_pal, alb_bytes = build_nasa_albedo(
        os.path.join(args.src_dir, "earth_day_720x360.rgb"), land_mask_720
    )
    night_cells = build_nasa_night(
        os.path.join(args.src_dir, "earth_night_720x360.rgb"), land_mask_720
    )

    land_lines = encode_spans_b64(spans)
    dem_lines = encode_nibs_b64(dem_nibs)
    alb_lines = encode_bytes_b64(alb_bytes)
    night_lines = encode_night_b64(night_cells)

    b64_lut = [0] * 128
    for idx, ch in enumerate(B64):
        b64_lut[ord(ch)] = idx

    elev_lut = []
    for q in range(-63, 64):
        if q >= 0:
            elev_lut.append(6400.0 * (q / 63.0) ** (1.0 / 0.65))
        else:
            elev_lut.append(-9000.0 * ((-q) / 63.0) ** (1.0 / 0.65))

    pal_r = [c[0] for c in alb_pal]
    pal_g = [c[1] for c in alb_pal]
    pal_b = [c[2] for c in alb_pal]

    src = f"""!> High-resolution pure-Fortran 2018 global cartography, relief & satellite albedo.
!>
!> Embedded static datasets (zero external runtime files, 100% pure & thread-safe):
!>   1. Real coastline & lake mask at 0.125 deg (2880 x 1440, ~13.9 km at equator),
!>      rasterized from Natural Earth 1:50m Land minus 465 Lakes (Public Domain / CC0).
!>   2. Real global topography & ocean bathymetry at 0.5 deg (720 x 360),
!>      derived from SRTM15+ V2.7 (Tozer et al., 2019, doi:10.1029/2019EA000658).
!>   3. Real NASA Blue Marble Next Generation satellite land surface albedo at 0.5 deg
!>      (720 x 360, 63-color perceptual palette, US Government Public Domain).
!>   4. Real NASA VIIRS Black Marble urban night lights at 0.5 deg (720 x 360, Public Domain).
!>
!> Generated reproducibly by tools/gen_earth_geo.py.
module swirltran_earth_geo
  use, intrinsic :: iso_fortran_env, only: int32
  use swirltran_kinds, only: sp, dp
  implicit none
  private

  public :: GEO_LAND_NX, GEO_LAND_NY, GEO_DEM_NX, GEO_DEM_NY
  public :: earth_geo_is_land_cell, earth_geo_land_frac_deg, earth_geo_is_land_deg
  public :: earth_geo_decode_dem, earth_geo_elev_from_grid, earth_geo_elev_deg
  public :: earth_geo_decode_albedo, earth_geo_albedo_from_grid
  public :: earth_geo_decode_night, earth_geo_night_from_grid

  integer, parameter :: GEO_LAND_NX   = {LAND_NX}
  integer, parameter :: GEO_LAND_NY   = {LAND_NY}
  integer, parameter :: GEO_DEM_NX    = {DEM_NX}
  integer, parameter :: GEO_DEM_NY    = {DEM_NY}
  integer, parameter :: N_LAND_SPANS  = {len(spans)}
  integer, parameter :: N_ALB_BYTES   = {len(alb_bytes)}
  integer, parameter :: N_NIGHT_CELLS = {len(night_cells)}

{fmt_int_array('B64_DEC(0:127)_TMP', b64_lut, 12).replace('B64_DEC(0:127)_TMP(128)', 'B64_DEC(0:127)')}

{fmt_int_array('ALB_R(0:63)_TMP', pal_r, 12).replace('ALB_R(0:63)_TMP(64)', 'ALB_R(0:63)')}

{fmt_int_array('ALB_G(0:63)_TMP', pal_g, 12).replace('ALB_G(0:63)_TMP(64)', 'ALB_G(0:63)')}

{fmt_int_array('ALB_B(0:63)_TMP', pal_b, 12).replace('ALB_B(0:63)_TMP(64)', 'ALB_B(0:63)')}

  real(sp), parameter :: ELEV_LUT(-63:63) = [ &
"""
    for k in range(0, len(elev_lut), 8):
        chunk = elev_lut[k : k + 8]
        tail = " ]" if k + 8 >= len(elev_lut) else ", &"
        src += "    " + ", ".join(f"{v:8.1f}_sp" for v in chunk) + tail + "\n"

    src += "\n" + fmt_int_array("LAND_ROW_OFF", row_off, 12) + "\n\n"
    src += fmt_str_array("LAND_B64", land_lines) + "\n\n"
    src += fmt_int_array("DEM_ROW_NIB", dem_row_off, 12) + "\n\n"
    src += fmt_str_array("DEM_B64", dem_lines) + "\n\n"
    src += fmt_str_array("ALB_B64", alb_lines) + "\n\n"
    src += fmt_str_array("NIGHT_B64", night_lines) + "\n"

    src += """
contains

  pure integer function b64_val(ch) result(v)
    character(len=1), intent(in) :: ch
    integer :: ic
    ic = iachar(ch)
    if (ic >= 0 .and. ic <= 127) then
      v = B64_DEC(ic)
    else
      v = 0
    end if
  end function b64_val

  pure subroutine decode_land_span(k, i0, i1)
    integer, intent(in) :: k
    integer, intent(out) :: i0, i1
    integer :: ln, c
    ln = (k - 1) / 24 + 1
    c = mod(k - 1, 24) * 4 + 1
    i0 = b64_val(LAND_B64(ln)(c:c)) * 64 + b64_val(LAND_B64(ln)(c + 1:c + 1))
    i1 = b64_val(LAND_B64(ln)(c + 2:c + 2)) * 64 + b64_val(LAND_B64(ln)(c + 3:c + 3))
  end subroutine decode_land_span

  !> Exact O(log K) binary-search land lookup at 0.125-deg grid cell (ix, iy).
  pure logical function earth_geo_is_land_cell(ix, iy) result(is_land)
    integer, intent(in) :: ix, iy
    integer :: j, i, lo, hi, mid, i0, i1

    is_land = .false.
    j = max(1, min(GEO_LAND_NY, iy))
    i = modulo(ix - 1, GEO_LAND_NX) + 1
    lo = LAND_ROW_OFF(j)
    hi = LAND_ROW_OFF(j + 1) - 1
    if (lo > hi) return

    do while (lo <= hi)
      mid = (lo + hi) / 2
      call decode_land_span(mid, i0, i1)
      if (i < i0) then
        hi = mid - 1
      else if (i > i1) then
        lo = mid + 1
      else
        is_land = .true.
        return
      end if
    end do
  end function earth_geo_is_land_cell

  !> Sub-pixel bilinear land coverage fraction in [0, 1] at (lon_deg, lat_deg).
  pure real(dp) function earth_geo_land_frac_deg(lon_deg, lat_deg) result(frac)
    real(dp), intent(in) :: lon_deg, lat_deg
    real(dp) :: lon, lat, fx, fy, tx, ty, v00, v10, v01, v11
    integer :: ix0, ix1, iy0, iy1

    lat = max(-90.0_dp, min(90.0_dp, lat_deg))
    lon = modulo(lon_deg + 180.0_dp, 360.0_dp) - 180.0_dp
    fx = (lon + 180.0_dp) * (real(GEO_LAND_NX, dp) / 360.0_dp) + 0.5_dp
    fy = (90.0_dp - lat) * (real(GEO_LAND_NY, dp) / 180.0_dp) + 0.5_dp
    ix0 = floor(fx)
    iy0 = floor(fy)
    tx = fx - real(ix0, dp)
    ty = fy - real(iy0, dp)
    ix1 = modulo(ix0, GEO_LAND_NX) + 1
    ix0 = modulo(ix0 - 1, GEO_LAND_NX) + 1
    iy1 = max(1, min(GEO_LAND_NY, iy0 + 1))
    iy0 = max(1, min(GEO_LAND_NY, iy0))

    v00 = merge(1.0_dp, 0.0_dp, earth_geo_is_land_cell(ix0, iy0))
    v10 = merge(1.0_dp, 0.0_dp, earth_geo_is_land_cell(ix1, iy0))
    v01 = merge(1.0_dp, 0.0_dp, earth_geo_is_land_cell(ix0, iy1))
    v11 = merge(1.0_dp, 0.0_dp, earth_geo_is_land_cell(ix1, iy1))
    frac = (1.0_dp - ty) * ((1.0_dp - tx) * v00 + tx * v10) + &
           ty * ((1.0_dp - tx) * v01 + tx * v11)
  end function earth_geo_land_frac_deg

  !> Exact Natural Earth 1:50m (0.125 deg) land-vs-water predicate.
  pure logical function earth_geo_is_land_deg(lon_deg, lat_deg) result(is_land)
    real(dp), intent(in) :: lon_deg, lat_deg
    real(dp) :: lon, lat
    integer :: ix, iy

    if (lat_deg < -90.0_dp .or. lat_deg > 90.0_dp) then
      is_land = .false.
      return
    end if
    lat = lat_deg
    lon = modulo(lon_deg + 180.0_dp, 360.0_dp) - 180.0_dp
    ix = modulo(int(floor((lon + 180.0_dp) * (real(GEO_LAND_NX, dp) / 360.0_dp))), GEO_LAND_NX) + 1
    iy = max(1, min(GEO_LAND_NY, int(floor((90.0_dp - lat) * (real(GEO_LAND_NY, dp) / 180.0_dp))) + 1))
    is_land = earth_geo_is_land_cell(ix, iy)
  end function earth_geo_is_land_deg

  pure integer function dem_nibble(idx0) result(nib)
    integer, intent(in) :: idx0
    integer :: grp, sub, ln, c, v
    grp = idx0 / 3
    sub = idx0 - grp * 3
    ln = grp / 48 + 1
    c = (grp - (ln - 1) * 48) * 2 + 1
    v = b64_val(DEM_B64(ln)(c:c)) * 64 + b64_val(DEM_B64(ln)(c + 1:c + 1))
    if (sub == 0) then
      nib = ishft(v, -8)
    else if (sub == 1) then
      nib = iand(ishft(v, -4), 15)
    else
      nib = iand(v, 15)
    end if
  end function dem_nibble

  pure subroutine decode_dem_row(iy, row_m)
    integer, intent(in) :: iy
    real(sp), intent(out) :: row_m(GEO_DEM_NX)
    integer :: j, p, p_end, col, prev, code, r, av, k

    j = max(1, min(GEO_DEM_NY, iy))
    p = DEM_ROW_NIB(j)
    p_end = DEM_ROW_NIB(j + 1)
    col = 1
    prev = 0
    row_m = 0.0_sp
    do while (col <= GEO_DEM_NX .and. p < p_end)
      code = dem_nibble(p)
      p = p + 1
      if (code <= 12) then
        prev = max(-63, min(63, prev + code - 6))
        row_m(col) = ELEV_LUT(prev)
        col = col + 1
      else if (code == 13) then
        r = dem_nibble(p) + 2
        p = p + 1
        do k = 1, r
          if (col > GEO_DEM_NX) exit
          row_m(col) = ELEV_LUT(prev)
          col = col + 1
        end do
      else if (code == 14) then
        av = dem_nibble(p) * 16 + dem_nibble(p + 1)
        p = p + 2
        prev = max(-63, min(63, av - 64))
        row_m(col) = ELEV_LUT(prev)
        col = col + 1
      else
        r = dem_nibble(p) * 16 + dem_nibble(p + 1) + 18
        p = p + 2
        do k = 1, r
          if (col > GEO_DEM_NX) exit
          row_m(col) = ELEV_LUT(prev)
          col = col + 1
        end do
      end if
    end do
  end subroutine decode_dem_row

  !> Decode the complete 720 x 360 SRTM15+ V2.7 global DEM into memory (< 1 ms).
  pure subroutine earth_geo_decode_dem(dem_m)
    real(sp), intent(out) :: dem_m(GEO_DEM_NX, GEO_DEM_NY)
    integer :: j
    do concurrent (j = 1:GEO_DEM_NY)
      call decode_dem_row(j, dem_m(:, j))
    end do
  end subroutine earth_geo_decode_dem

  !> Fast O(1) bilinear elevation/bathymetry lookup [m] from pre-decoded DEM grid.
  pure real(dp) function earth_geo_elev_from_grid(dem_m, lon_deg, lat_deg) result(elev)
    real(sp), intent(in) :: dem_m(GEO_DEM_NX, GEO_DEM_NY)
    real(dp), intent(in) :: lon_deg, lat_deg
    real(dp) :: lon, lat, fx, fy, tx, ty
    integer :: ix0, ix1, iy0, iy1

    lat = max(-90.0_dp, min(90.0_dp, lat_deg))
    lon = modulo(lon_deg + 180.0_dp, 360.0_dp) - 180.0_dp
    fx = (lon + 180.0_dp) * (real(GEO_DEM_NX, dp) / 360.0_dp) + 0.5_dp
    fy = (90.0_dp - lat) * (real(GEO_DEM_NY, dp) / 180.0_dp) + 0.5_dp
    ix0 = floor(fx)
    iy0 = floor(fy)
    tx = fx - real(ix0, dp)
    ty = fy - real(iy0, dp)
    ix1 = modulo(ix0, GEO_DEM_NX) + 1
    ix0 = modulo(ix0 - 1, GEO_DEM_NX) + 1
    iy1 = max(1, min(GEO_DEM_NY, iy0 + 1))
    iy0 = max(1, min(GEO_DEM_NY, iy0))

    elev = (1.0_dp - ty) * ((1.0_dp - tx) * real(dem_m(ix0, iy0), dp) + tx * real(dem_m(ix1, iy0), dp)) + &
           ty * ((1.0_dp - tx) * real(dem_m(ix0, iy1), dp) + tx * real(dem_m(ix1, iy1), dp))
  end function earth_geo_elev_from_grid

  !> Standalone pure bilinear elevation/bathymetry lookup [m] (decodes only 2 rows).
  pure real(dp) function earth_geo_elev_deg(lon_deg, lat_deg) result(elev)
    real(dp), intent(in) :: lon_deg, lat_deg
    real(sp) :: r0(GEO_DEM_NX), r1(GEO_DEM_NX)
    real(dp) :: lon, lat, fx, fy, tx, ty
    integer :: ix0, ix1, iy0, iy1

    lat = max(-90.0_dp, min(90.0_dp, lat_deg))
    lon = modulo(lon_deg + 180.0_dp, 360.0_dp) - 180.0_dp
    fx = (lon + 180.0_dp) * (real(GEO_DEM_NX, dp) / 360.0_dp) + 0.5_dp
    fy = (90.0_dp - lat) * (real(GEO_DEM_NY, dp) / 180.0_dp) + 0.5_dp
    ix0 = floor(fx)
    iy0 = floor(fy)
    tx = fx - real(ix0, dp)
    ty = fy - real(iy0, dp)
    ix1 = modulo(ix0, GEO_DEM_NX) + 1
    ix0 = modulo(ix0 - 1, GEO_DEM_NX) + 1
    iy1 = max(1, min(GEO_DEM_NY, iy0 + 1))
    iy0 = max(1, min(GEO_DEM_NY, iy0))

    call decode_dem_row(iy0, r0)
    if (iy1 == iy0) then
      elev = (1.0_dp - tx) * real(r0(ix0), dp) + tx * real(r0(ix1), dp)
    else
      call decode_dem_row(iy1, r1)
      elev = (1.0_dp - ty) * ((1.0_dp - tx) * real(r0(ix0), dp) + tx * real(r0(ix1), dp)) + &
             ty * ((1.0_dp - tx) * real(r1(ix0), dp) + tx * real(r1(ix1), dp))
    end if
  end function earth_geo_elev_deg

  pure integer function alb_byte(idx0) result(bval)
    integer, intent(in) :: idx0
    integer :: grp, sub, ln, c, v
    grp = idx0 / 3
    sub = idx0 - grp * 3
    ln = grp / 24 + 1
    c = (grp - (ln - 1) * 24) * 4 + 1
    v = ishft(b64_val(ALB_B64(ln)(c:c)), 18) + &
        ishft(b64_val(ALB_B64(ln)(c + 1:c + 1)), 12) + &
        ishft(b64_val(ALB_B64(ln)(c + 2:c + 2)), 6) + &
        b64_val(ALB_B64(ln)(c + 3:c + 3))
    if (sub == 0) then
      bval = iand(ishft(v, -16), 255)
    else if (sub == 1) then
      bval = iand(ishft(v, -8), 255)
    else
      bval = iand(v, 255)
    end if
  end function alb_byte

  !> Decode NASA Blue Marble Next Generation 720x360 land albedo RGB into memory
  !> with 2-pass coastal dilation so bilinear sub-pixel land lookup never bleeds black.
  pure subroutine earth_geo_decode_albedo(alb_rgb)
    integer, intent(out) :: alb_rgb(3, GEO_DEM_NX, GEO_DEM_NY)
    integer :: q(GEO_DEM_NX, GEO_DEM_NY), q2(GEO_DEM_NX, GEO_DEM_NY)
    integer :: p, j, i, bv, prev, rep, k, im, ip, jm, jp, pass, ci

    q = 0
    p = 0
    do j = 1, GEO_DEM_NY
      i = 1
      prev = 0
      do while (i <= GEO_DEM_NX .and. p < N_ALB_BYTES)
        bv = alb_byte(p)
        p = p + 1
        if (bv <= 63) then
          q(i, j) = bv
          prev = bv
          i = i + 1
        else if (bv <= 127) then
          rep = bv - 62
          do k = 1, rep
            if (i > GEO_DEM_NX) exit
            q(i, j) = 0
            i = i + 1
          end do
          prev = 0
        else
          rep = bv - 126
          do k = 1, rep
            if (i > GEO_DEM_NX) exit
            q(i, j) = prev
            i = i + 1
          end do
        end if
      end do
    end do

    ! 2-pass nearest-land coastal dilation prevents zero/ocean bleed across coastlines.
    do pass = 1, 2
      q2 = q
      do j = 1, GEO_DEM_NY
        jm = max(1, j - 1); jp = min(GEO_DEM_NY, j + 1)
        do i = 1, GEO_DEM_NX
          if (q(i, j) == 0) then
            im = merge(GEO_DEM_NX, i - 1, i == 1)
            ip = merge(1, i + 1, i == GEO_DEM_NX)
            if (q(ip, j) > 0) then
              q2(i, j) = q(ip, j)
            else if (q(im, j) > 0) then
              q2(i, j) = q(im, j)
            else if (q(i, jm) > 0) then
              q2(i, j) = q(i, jm)
            else if (q(i, jp) > 0) then
              q2(i, j) = q(i, jp)
            end if
          end if
        end do
      end do
      q = q2
    end do

    do concurrent (j = 1:GEO_DEM_NY, i = 1:GEO_DEM_NX) local(ci)
      ci = q(i, j)
      if (ci > 0) then
        alb_rgb(1, i, j) = ALB_R(ci)
        alb_rgb(2, i, j) = ALB_G(ci)
        alb_rgb(3, i, j) = ALB_B(ci)
      else
        alb_rgb(1, i, j) = 68
        alb_rgb(2, i, j) = 96
        alb_rgb(3, i, j) = 54
      end if
    end do
  end subroutine earth_geo_decode_albedo

  !> Fast O(1) bilinear NASA Blue Marble land albedo RGB lookup in [0, 255].
  pure subroutine earth_geo_albedo_from_grid(alb_rgb, lon_deg, lat_deg, rgb_out)
    integer, intent(in) :: alb_rgb(3, GEO_DEM_NX, GEO_DEM_NY)
    real(dp), intent(in) :: lon_deg, lat_deg
    integer, intent(out) :: rgb_out(3)
    real(dp) :: lon, lat, fx, fy, tx, ty, w00, w10, w01, w11
    integer :: ix0, ix1, iy0, iy1, ch

    lat = max(-90.0_dp, min(90.0_dp, lat_deg))
    lon = modulo(lon_deg + 180.0_dp, 360.0_dp) - 180.0_dp
    fx = (lon + 180.0_dp) * (real(GEO_DEM_NX, dp) / 360.0_dp) + 0.5_dp
    fy = (90.0_dp - lat) * (real(GEO_DEM_NY, dp) / 180.0_dp) + 0.5_dp
    ix0 = floor(fx); iy0 = floor(fy)
    tx = fx - real(ix0, dp); ty = fy - real(iy0, dp)
    ix1 = modulo(ix0, GEO_DEM_NX) + 1
    ix0 = modulo(ix0 - 1, GEO_DEM_NX) + 1
    iy1 = max(1, min(GEO_DEM_NY, iy0 + 1))
    iy0 = max(1, min(GEO_DEM_NY, iy0))
    w00 = (1.0_dp - tx) * (1.0_dp - ty)
    w10 = tx * (1.0_dp - ty)
    w01 = (1.0_dp - tx) * ty
    w11 = tx * ty
    do ch = 1, 3
      rgb_out(ch) = max(0, min(255, nint( &
           w00 * real(alb_rgb(ch, ix0, iy0), dp) + w10 * real(alb_rgb(ch, ix1, iy0), dp) + &
           w01 * real(alb_rgb(ch, ix0, iy1), dp) + w11 * real(alb_rgb(ch, ix1, iy1), dp))))
    end do
  end subroutine earth_geo_albedo_from_grid

  !> Decode NASA VIIRS Black Marble sparse night lights into 720x360 [0..1] grid (< 0.1 ms).
  pure subroutine earth_geo_decode_night(night_lum)
    real(sp), intent(out) :: night_lum(GEO_DEM_NX, GEO_DEM_NY)
    integer :: k, ln, c, v, ix, iy, q

    night_lum = 0.0_sp
    do k = 1, N_NIGHT_CELLS
      ln = (k - 1) / 24 + 1
      c = mod(k - 1, 24) * 4 + 1
      v = ishft(b64_val(NIGHT_B64(ln)(c:c)), 18) + &
          ishft(b64_val(NIGHT_B64(ln)(c + 1:c + 1)), 12) + &
          ishft(b64_val(NIGHT_B64(ln)(c + 2:c + 2)), 6) + &
          b64_val(NIGHT_B64(ln)(c + 3:c + 3))
      ix = iand(v, 1023)
      iy = iand(ishft(v, -10), 511)
      q  = iand(ishft(v, -19), 15)
      if (ix >= 1 .and. ix <= GEO_DEM_NX .and. iy >= 1 .and. iy <= GEO_DEM_NY) then
        night_lum(ix, iy) = real(q, sp) / 15.0_sp
      end if
    end do
  end subroutine earth_geo_decode_night

  !> Fast O(1) bilinear NASA VIIRS Black Marble night-light intensity in [0, 1].
  pure real(dp) function earth_geo_night_from_grid(night_lum, lon_deg, lat_deg) result(lum)
    real(sp), intent(in) :: night_lum(GEO_DEM_NX, GEO_DEM_NY)
    real(dp), intent(in) :: lon_deg, lat_deg
    real(dp) :: lon, lat, fx, fy, tx, ty
    integer :: ix0, ix1, iy0, iy1

    lat = max(-90.0_dp, min(90.0_dp, lat_deg))
    lon = modulo(lon_deg + 180.0_dp, 360.0_dp) - 180.0_dp
    fx = (lon + 180.0_dp) * (real(GEO_DEM_NX, dp) / 360.0_dp) + 0.5_dp
    fy = (90.0_dp - lat) * (real(GEO_DEM_NY, dp) / 180.0_dp) + 0.5_dp
    ix0 = floor(fx); iy0 = floor(fy)
    tx = fx - real(ix0, dp); ty = fy - real(iy0, dp)
    ix1 = modulo(ix0, GEO_DEM_NX) + 1
    ix0 = modulo(ix0 - 1, GEO_DEM_NX) + 1
    iy1 = max(1, min(GEO_DEM_NY, iy0 + 1))
    iy0 = max(1, min(GEO_DEM_NY, iy0))
    lum = (1.0_dp - ty) * ((1.0_dp - tx) * real(night_lum(ix0, iy0), dp) + tx * real(night_lum(ix1, iy0), dp)) + &
          ty * ((1.0_dp - tx) * real(night_lum(ix0, iy1), dp) + tx * real(night_lum(ix1, iy1), dp))
  end function earth_geo_night_from_grid

end module swirltran_earth_geo
"""
    with open(args.out, "w", encoding="utf-8") as f:
        f.write(src)
    print(
        f"Wrote {args.out}: {len(spans)} land spans ({len(land_lines)} lines), "
        f"{len(dem_nibs)} DEM nibbles ({len(dem_lines)} lines), "
        f"{len(alb_bytes)} albedo bytes ({len(alb_lines)} lines), "
        f"{len(night_cells)} VIIRS night cells ({len(night_lines)} lines), "
        f"total {len(src) / 1024:.1f} KB"
    )


if __name__ == "__main__":
    main()
