#!/usr/bin/env python3
"""swirltran extensible scientific dataset & Hugging Face adapter hub.

Strictly outside swirltran's pure-Fortran 2018 build and runtime. Uses Python 3
standard library at its core (zero API keys, zero paid services), and supports
optional scientific Python packages (numpy, h5py, xarray, zarr, pyarrow) when
streaming slices from multi-terabyte Hugging Face, ERA5, or HDF5/NetCDF archives.

Every adapter emits either:
  - A canonical versioned SWRLPK01 binary scene pack + scene.nml + provenance.nml
    (with exact FNV-1a payload checksum matching swirltran_reduce::bit_checksum_sp
    and FIPS 180-4 SHA-256 of the source artifact), or
  - A verified plain-text NOAA archive ready for `swirltran open <path>`.

Examples:
  python tools/swirltran_fetch.py list
  python tools/swirltran_fetch.py info hf-the-well
  python tools/swirltran_fetch.py convert my_field.npy --out data/my_pack
  python tools/swirltran_fetch.py fetch noaa-ndbc --station 46041 --out data/buoy_46041.txt
  python tools/swirltran_fetch.py fetch hf-generic --repo org/dataset --file slice.npy --out data/hf_pack
  python tools/swirltran_fetch.py convert local.h5 --adapter hf-the-well --field density --out data/well_pack
  python tools/swirltran_fetch.py convert custom.dat --adapter-file my_plugin.py --out data/custom_pack
"""

from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.util
import ipaddress
import json
import math
import os
from pathlib import Path
import struct
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

NODATA = -9999.0
MAX_DOWNLOAD_BYTES = 512 * 1024 * 1024  # 512 MiB safety cap per streamed slice
MAX_PACK_DIM = 4096
MAX_PACK_FRAMES = 1000
MAX_PACK_ELEMENTS = 64_000_000


def file_sha256(src: Path) -> str:
    """Hash large local scientific files without materializing them in memory."""
    digest = hashlib.sha256()
    with src.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


# ---------------------------------------------------------------------------
# Canonical SWRLPK01 writer (byte-exact match to src/core/swirltran_scene.f90)
# ---------------------------------------------------------------------------

def fnv_bit_checksum_sp(slabs_col_major: Sequence[Sequence[float]]) -> str:
    """Exact match to swirltran_reduce::bit_checksum_sp (32-bit FNV-1a on IEEE f32)."""
    h = 2166136261
    mask = 0xFFFFFFFF
    for slab in slabs_col_major:
        for v in slab:
            fv = 0.0 if (v == 0.0 or not math.isfinite(v)) else float(v)
            for b in struct.pack("<f", fv):
                h = ((h ^ b) * 16777619) & mask
    return f"{h:08X}"


def sanitize_nml_str(s: str, max_len: int = 120) -> str:
    cleaned = "".join(ch if (32 <= ord(ch) <= 126 and ch != "'") else " " for ch in s)
    return cleaned.strip()[:max_len]


def write_swrlpk01_pack(
    out_dir: Path,
    *,
    nx: int,
    ny: int,
    nt: int,
    field_names: Sequence[str],
    field_units: Sequence[str],
    slabs_col_major: Sequence[Sequence[float]],
    scene_id: str,
    title: str,
    source_desc: str,
    product_id: str,
    source_url: str = "",
    archive_object: str = "",
    archive_sha256: str = "",
    redistribution: str = "Open scientific dataset",
    source_geometry: str = "",
    missingness_policy: str = "",
    scene_kind: str = "model",
    bbox: Optional[Tuple[float, float, float, float]] = None,
    valid_times: Optional[Sequence[str]] = None,
    dx_m: float = 1.0,
    dy_m: float = 1.0,
    dt_s: float = 1.0,
) -> str:
    """Write fields.bin (SWRLPK01), scene.nml, and provenance.nml with exact checksum."""
    nfields = len(field_names)
    if nx < 2 or ny < 2 or nx > MAX_PACK_DIM or ny > MAX_PACK_DIM:
        raise ValueError(f"Grid dimensions {nx}x{ny} out of valid range 2..{MAX_PACK_DIM}")
    if not 1 <= nt <= MAX_PACK_FRAMES or not 1 <= nfields <= 8 or len(field_units) != nfields:
        raise ValueError("Expected 1..1000 frames and 1..8 named fields with matching units")
    if nx * ny * nt * nfields > MAX_PACK_ELEMENTS:
        raise ValueError("Scene exceeds the 64 million element limit")
    if len(slabs_col_major) != nt * nfields:
        raise ValueError("Slab count must equal nt * nfields")
    if valid_times is not None and len(valid_times) != nt:
        raise ValueError("Expected exactly one time label per frame")

    out_dir.mkdir(parents=True, exist_ok=True)
    # Quantize to float32 and compute scale bounds on field 1.
    f32_slabs: List[List[float]] = []
    vmin = None
    vmax = None
    for idx, slab in enumerate(slabs_col_major):
        if len(slab) != nx * ny:
            raise ValueError(f"Slab {idx} has {len(slab)} cells, expected {nx * ny}")
        qslab: List[float] = []
        is_f1 = (idx % nfields) == 0
        for v in slab:
            if not math.isfinite(v) or abs(v) > 3.0e38:
                fv = NODATA
            else:
                fv = struct.unpack("<f", struct.pack("<f", float(v)))[0]
                if is_f1 and fv != NODATA:
                    vmin = fv if vmin is None else min(vmin, fv)
                    vmax = fv if vmax is None else max(vmax, fv)
            qslab.append(fv)
        f32_slabs.append(qslab)

    if vmin is None or vmax is None or vmax <= vmin:
        vmin, vmax = 0.0, 1.0

    checksum = fnv_bit_checksum_sp(f32_slabs)
    bin_path = out_dir / "fields.bin"
    with bin_path.open("wb") as fh:
        fh.write(b"SWRLPK01")
        fh.write(struct.pack("<8i", 1, 0x01020304, nx, ny, nt, nfields, 4, 0))
        for qslab in f32_slabs:
            fh.write(struct.pack(f"<{len(qslab)}f", *qslab))

    field_lines = []
    for i, (fn, fu) in enumerate(zip(field_names, field_units), start=1):
        field_lines.append(f"  field_names({i}) = '{sanitize_nml_str(fn, 32)}'")
        field_lines.append(f"  field_units({i}) = '{sanitize_nml_str(fu, 16)}'")
    fields_block = "\n".join(field_lines)

    crs_desc = "cartesian"
    if bbox is not None:
        lon_min, lon_max, lat_min, lat_max = bbox
        crs_desc = f"EPSG:4326:{lat_min:.2f}N-{lat_max:.2f}N,{lon_min:.2f}E-{lon_max:.2f}E"

    scene_nml = f"""! swirltran scene pack manifest (format v1)
&scene_meta
  format_version = 1
  scene_kind     = '{sanitize_nml_str(scene_kind, 16)}'
  scene_id       = '{sanitize_nml_str(scene_id, 48)}'
  title          = '{sanitize_nml_str(title, 120)}'
  generator_rev  = 'swirltran_fetch-1.1'
  seed           = 0
/
&grid_spec
  nx             = {nx}
  ny             = {ny}
  nt             = {nt}
  nfields        = {nfields}
  dx_m           = {dx_m:.12e}
  dy_m           = {dy_m:.12e}
  dt_s           = {dt_s:.12e}
  nodata_value   = -9.99900000e+03
  crs_desc       = '{sanitize_nml_str(crs_desc, 64)}'
  wind_convention = 'none'
/
&fields_spec
{fields_block}
/
&provenance
  source_desc      = '{sanitize_nml_str(source_desc, 120)}'
  payload_checksum = '{checksum}'
/
"""
    (out_dir / "scene.nml").write_text(scene_nml, encoding="utf-8")

    sha_hex = archive_sha256 if len(archive_sha256) == 64 else ("0" * 64)
    has_bbox = ".true." if bbox is not None else ".false."
    lon_min, lon_max, lat_min, lat_max = bbox if bbox is not None else (0.0, 0.0, 0.0, 0.0)
    t_list = list(valid_times) if valid_times else [f"FRAME-{i:04d}" for i in range(1, nt + 1)]
    time_lines = "\n".join(
        f"  valid_utc({i}) = '{sanitize_nml_str(ts, 32)}'" for i, ts in enumerate(t_list, start=1)
    )

    prov_nml = f"""! swirltran scene pack provenance sidecar (version 1)
&archive_provenance
  provenance_version = 1
  product_id         = '{sanitize_nml_str(product_id, 48)}'
  archive_object     = '{sanitize_nml_str(archive_object, 120)}'
  archive_sha256     = '{sha_hex}'
  source_url         = '{sanitize_nml_str(source_url, 120)}'
  redistribution     = '{sanitize_nml_str(redistribution, 120)}'
  source_geometry    = '{sanitize_nml_str(source_geometry)}'
  missingness_policy = '{sanitize_nml_str(missingness_policy)}'
  has_explicit_scale = .true.
  scale_min          = {vmin:.8e}
  scale_max          = {vmax:.8e}
  scale_units        = '{sanitize_nml_str(field_units[0], 16)}'
  has_bbox           = {has_bbox}
  lon_min            = {lon_min:.12e}
  lon_max            = {lon_max:.12e}
  lat_min            = {lat_min:.12e}
  lat_max            = {lat_max:.12e}
/
&frame_times
  n_times = {len(t_list)}
{time_lines}
/
"""
    (out_dir / "provenance.nml").write_text(prov_nml, encoding="utf-8")
    return checksum


# ---------------------------------------------------------------------------
# Stdlib readers for .npy, .csv, and .asc (zero external dependencies)
# ---------------------------------------------------------------------------

def read_npy_stdlib(path: Path) -> Tuple[Tuple[int, ...], List[float], bool]:
    """Pure-stdlib NumPy .npy reader supporting v1/v2/v3 <f4/<f8 tensors."""
    if path.stat().st_size > 8 * MAX_PACK_ELEMENTS + 65535 + 12:
        raise ValueError("NumPy file exceeds the supported tensor size")
    raw = path.read_bytes()
    if len(raw) < 10 or raw[:6] != b"\x93NUMPY":
        raise ValueError(f"{path}: invalid .npy magic")
    maj = raw[6]
    if maj == 1:
        hlen = struct.unpack("<H", raw[8:10])[0]
        off = 10 + hlen
        hdr_text = raw[10:off].decode("latin1")
    elif maj in (2, 3) and len(raw) >= 12:
        hlen = struct.unpack("<I", raw[8:12])[0]
        off = 12 + hlen
        hdr_text = raw[12:off].decode("latin1")
    else:
        raise ValueError(f"{path}: unsupported .npy version {maj}")

    if raw[7] != 0 or hlen > 65535 or off > len(raw) or not hdr_text.endswith("\n"):
        raise ValueError("Invalid NumPy version or header length")
    import ast
    node = ast.parse(hdr_text.strip(), mode="eval").body
    if not isinstance(node, ast.Dict) or len(node.keys) != 3:
        raise ValueError("Expected a NumPy dictionary with three keys")
    hdr = ast.literal_eval(node)
    if set(hdr) != {"descr", "fortran_order", "shape"} or type(hdr["fortran_order"]) is not bool:
        raise ValueError("Invalid NumPy metadata")
    descr = str(hdr["descr"])
    fortran_order = hdr["fortran_order"]
    shape = hdr["shape"]
    if (not isinstance(shape, tuple) or not 2 <= len(shape) <= 4
            or any(type(d) is not int or not 1 <= d <= MAX_PACK_DIM for d in shape)
            or min(shape[-2:]) < 2 or (len(shape) >= 3 and shape[0] > MAX_PACK_FRAMES)
            or (len(shape) == 4 and shape[1] > 8) or math.prod(shape) > MAX_PACK_ELEMENTS):
        raise ValueError("NumPy shape exceeds scene bounds")
    n_elems = math.prod(shape)
    payload = raw[off:]
    if descr in ("<f4", "=f4", "f4"):
        fmt = "f"
    elif descr in ("<f8", "=f8", "f8"):
        fmt = "d"
    else:
        raise ValueError(f"{path}: unsupported dtype {descr} (need <f4 or <f8)")
    if len(payload) != n_elems * struct.calcsize("<" + fmt):
        raise ValueError("NumPy payload length mismatch")
    return shape, [v for (v,) in struct.iter_unpack("<" + fmt, payload)], fortran_order


def tensor_to_col_major_slabs(
    shape: Tuple[int, ...],
    vals: Sequence[float],
    fortran_order: bool = False,
    max_frames: int = 32,
) -> Tuple[int, int, int, int, List[List[float]]]:
    """Convert 2D (ny,nx), 3D (nt,ny,nx), or 4D (nt,nc,ny,nx) flat list into SWRLPK01 slabs."""
    ndim = len(shape)
    if ndim == 2:
        nt, nc, ny, nx = 1, 1, shape[0], shape[1]
    elif ndim == 3:
        nt, nc, ny, nx = shape[0], 1, shape[1], shape[2]
    elif ndim == 4:
        nt, nc, ny, nx = shape[0], shape[1], shape[2], shape[3]
    else:
        raise ValueError(f"Expected 2D, 3D, or 4D tensor, got shape {shape}")

    nt_use = min(nt, max_frames)
    if not 1 <= nt_use <= MAX_PACK_FRAMES or not 1 <= nc <= 8:
        raise ValueError("Expected 1..1000 frames and 1..8 channels")
    if not (2 <= nx <= MAX_PACK_DIM and 2 <= ny <= MAX_PACK_DIM) or nx * ny * nt_use * nc > MAX_PACK_ELEMENTS:
        raise ValueError("Requested tensor exceeds scene bounds")
    nc_use = nc
    slabs: List[List[float]] = []
    for t in range(nt_use):
        for c in range(nc_use):
            slab = [0.0] * (nx * ny)
            for j in range(ny):
                j_out = ny - 1 - j
                for i in range(nx):
                    if fortran_order:
                        if ndim == 2:
                            idx = j + i * ny
                        elif ndim == 3:
                            idx = t + j * nt + i * nt * ny
                        else:
                            idx = t + c * nt + j * nt * nc + i * nt * nc * ny
                    else:
                        idx = (((t * nc + c) * ny + j) * nx) + i
                    slab[j_out * nx + i] = float(vals[idx])
            slabs.append(slab)
    return nx, ny, nt_use, nc_use, slabs


def read_csv_grid_stdlib(path: Path) -> Tuple[int, int, List[float]]:
    """Read a 2D numeric CSV/TSV matrix (skipping # comments and optional header)."""
    rows: List[List[float]] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        sample = ""
        lines = []
        for raw_line in fh:
            s = raw_line.strip()
            if not s or s.startswith("#"):
                continue
            if not sample:
                sample = s
            lines.append(s)
    if not lines:
        raise ValueError(f"{path}: empty CSV")
    delim = "," if "," in sample else ("\t" if "\t" in sample else (";" if ";" in sample else None))
    for ridx, s in enumerate(lines):
        parts = [p.strip() for p in (s.split(delim) if delim else s.split())]
        parsed: List[float] = []
        is_hdr = False
        for p in parts:
            low = p.lower()
            if low in ("", "nan", "na", "null", "mm", "nodata"):
                parsed.append(NODATA)
            else:
                try:
                    parsed.append(float(p))
                except ValueError:
                    if ridx == 0:
                        is_hdr = True
                        break
                    raise ValueError(f"{path}: non-numeric token {p!r} at row {ridx + 1}")
        if is_hdr:
            continue
        rows.append(parsed)
    ny = len(rows)
    if ny < 2 or len(rows[0]) < 2:
        raise ValueError(f"{path}: need at least a 2x2 numeric grid")
    nx = len(rows[0])
    slab = [0.0] * (nx * ny)
    for j, row in enumerate(rows):
        if len(row) != nx:
            raise ValueError(f"{path}: ragged CSV width at row {j + 1}")
        j_out = ny - 1 - j
        for i, v in enumerate(row):
            slab[j_out * nx + i] = v
    return nx, ny, slab


def _validate_public_url(url: str, *, require_https: bool = False) -> urllib.parse.SplitResult:
    """Enforce http(s):// scheme and reject localhost/private/link-local SSRF targets."""
    origin = urllib.parse.urlsplit(url)
    allowed = ("https",) if require_https else ("https", "http")
    if origin.scheme not in allowed or not origin.hostname:
        raise ValueError(f"Unsupported or disallowed URL scheme: {origin.scheme!r}")
    host = origin.hostname.lower().rstrip(".")
    if (
        host in ("localhost", "ip6-localhost")
        or host.endswith(".localhost")
        or host.endswith(".local")
        or host.endswith(".internal")
    ):
        raise ValueError(f"Refusing local host URL: {host!r}")
    try:
        ip = ipaddress.ip_address(host)
    except ValueError:
        ip = None
    if ip is not None and (
        ip.is_private
        or ip.is_loopback
        or ip.is_link_local
        or ip.is_reserved
        or ip.is_multicast
        or ip.is_unspecified
    ):
        raise ValueError(f"Refusing non-public IP URL: {host!r}")
    return origin


class _HttpsOnlyRedirectHandler(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        resolved = urllib.parse.urljoin(req.full_url, newurl)
        _validate_public_url(resolved, require_https=True)
        return super().redirect_request(req, fp, code, msg, headers, resolved)


urllib.request.install_opener(urllib.request.build_opener(_HttpsOnlyRedirectHandler()))


def http_fetch_bytes(url: str, headers: Optional[Dict[str, str]] = None, *,
                     max_bytes: int = MAX_DOWNLOAD_BYTES) -> Tuple[bytes, str]:
    origin = _validate_public_url(url, require_https=False)
    req_headers = {"User-Agent": "swirltran-fetch/1.1"}
    if headers:
        req_headers.update(headers)
    token = os.environ.get("HF_TOKEN")
    req = urllib.request.Request(url, headers=req_headers)
    if token and origin.scheme == "https" and origin.netloc.lower() in ("huggingface.co", "huggingface.co:443"):
        req.add_unredirected_header("Authorization", f"Bearer {token}")
    with urllib.request.urlopen(req, timeout=60) as resp:
        data = resp.read(max_bytes + 1)
    if len(data) > max_bytes:
        raise RuntimeError(f"Download exceeded {max_bytes} byte safety cap: {url}")
    return data, hashlib.sha256(data).hexdigest()


# ---------------------------------------------------------------------------
# Extensible Adapter Registry
# ---------------------------------------------------------------------------

class DatasetAdapter:
    name: str = ""
    category: str = ""
    summary: str = ""
    homepage: str = ""
    scale_note: str = ""
    example_cmd: str = ""

    def convert(self, src: Path, out_dir: Path, args: argparse.Namespace) -> str:
        raise NotImplementedError(f"Adapter {self.name} does not implement convert()")

    def fetch(self, out_path: Path, args: argparse.Namespace) -> str:
        raise NotImplementedError(f"Adapter {self.name} does not implement fetch()")


ADAPTERS: Dict[str, DatasetAdapter] = {}


def register_adapter(cls: type) -> type:
    inst = cls()
    ADAPTERS[inst.name] = inst
    return cls


def _extract_hdf5_slice(
    src: Path, field_hint: Optional[str], sample_idx: int, max_frames: int
) -> Tuple[int, int, int, int, List[str], List[List[float]]]:
    try:
        import h5py  # type: ignore
        import numpy as np  # type: ignore
    except ImportError as exc:
        raise RuntimeError(
            "Converting HDF5 (.h5/.hdf5) requires optional Python packages `h5py` and `numpy` "
            "(pip install h5py numpy). Or export a slice to .npy and pass it directly to `swirltran open`."
        ) from exc

    with h5py.File(src, "r") as hf:
        candidates: List[Tuple[str, Any]] = []

        def visit(name: str, obj: Any) -> None:
            if isinstance(obj, h5py.Dataset) and obj.ndim >= 2 and np.issubdtype(obj.dtype, np.number):
                candidates.append((name, obj))

        hf.visititems(visit)
        if not candidates:
            raise ValueError(f"{src}: no 2D+ numeric datasets found inside HDF5 file")

        chosen_name, ds = candidates[0]
        if field_hint:
            for name, obj in candidates:
                if field_hint.lower() in name.lower():
                    chosen_name, ds = name, obj
                    break

        if sample_idx < 0:
            raise ValueError(f"sample_idx must be >= 0 (got {sample_idx})")
        arr = ds
        # Handle The Well (N, T, H, W[, C]) or PDEBench (N, T, H, W) or (T, H, W) or (H, W).
        if arr.ndim == 5:
            s_idx = min(sample_idx, arr.shape[0] - 1)
            t_use = min(max_frames, arr.shape[1])
            c_use = min(8, arr.shape[4])
            sub = np.asarray(arr[s_idx, :t_use, :, :, :c_use], dtype=np.float32)
            # Transpose (T, H, W, C) -> (T, C, H, W) so all channels are preserved in SWRLPK01.
            sub = np.ascontiguousarray(np.transpose(sub, (0, 3, 1, 2)))
        elif arr.ndim == 4:
            s_idx = min(sample_idx, arr.shape[0] - 1)
            t_use = min(max_frames, arr.shape[1])
            sub = np.asarray(arr[s_idx, :t_use, :, :], dtype=np.float32)
        elif arr.ndim == 3:
            t_use = min(max_frames, arr.shape[0])
            sub = np.asarray(arr[:t_use, :, :], dtype=np.float32)
        else:
            sub = np.asarray(arr[:, :], dtype=np.float32)

        nx, ny, nt, nc, slabs = tensor_to_col_major_slabs(
            tuple(int(d) for d in sub.shape), sub.ravel().tolist(), False, max_frames=max_frames
        )
        short_name = chosen_name.split("/")[-1][:28]
        if nc == 1:
            fnames = [short_name]
        elif nc == 2 and short_name.lower() in ("velocity", "vel", "wind"):
            fnames = ["u", "v"]
        else:
            fnames = [f"{short_name}_{c + 1}"[:32] for c in range(nc)]
        return nx, ny, nt, nc, fnames, slabs


@register_adapter
class LocalHomeAdapter(DatasetAdapter):
    name = "local"
    category = "Home & Local"
    summary = "Universal local converter (.npy, .npz, .csv, .tsv, .h5/.hdf5, .nc) -> SWRLPK01"
    homepage = "docs/datasets.md"
    scale_note = "Works at home with zero network; supports up to 4096x4096 4K grids"
    example_cmd = "python tools/swirltran_fetch.py convert field.npy --out data/my_pack"

    def convert(self, src: Path, out_dir: Path, args: argparse.Namespace) -> str:
        sha = file_sha256(src)
        ext = src.suffix.lower()
        fname = args.field or src.stem[:32]
        units = args.units or "1"

        if ext == ".npy":
            shape, vals, f_ord = read_npy_stdlib(src)
            nx, ny, nt, nc, slabs = tensor_to_col_major_slabs(
                shape, vals, f_ord, max_frames=args.max_frames
            )
            fnames = [fname if i == 0 else f"{fname}_{i+1}" for i in range(nc)]
            funits = [units] * nc
        elif ext in (".csv", ".tsv", ".txt"):
            nx, ny, slab = read_csv_grid_stdlib(src)
            nt, nc, slabs = 1, 1, [slab]
            fnames, funits = [fname], [units]
        elif ext in (".h5", ".hdf5"):
            nx, ny, nt, nc, fnames, slabs = _extract_hdf5_slice(
                src, args.field, args.sample, args.max_frames
            )
            funits = [units] * nc
        elif ext == ".npz":
            try:
                import numpy as np  # type: ignore
            except ImportError as exc:
                raise RuntimeError("Reading .npz requires numpy (or unpack to .npy first).") from exc
            with np.load(src) as data:
                key = args.field if (args.field and args.field in data.files) else data.files[0]
                arr = np.asarray(data[key], dtype=np.float32)
            nx, ny, nt, nc, slabs = tensor_to_col_major_slabs(
                tuple(int(d) for d in arr.shape), arr.ravel().tolist(), False, max_frames=args.max_frames
            )
            fnames, funits = [key[:32]] * nc, [units] * nc
        elif ext in (".nc", ".cdf"):
            try:
                import numpy as np  # type: ignore
                import xarray as xr  # type: ignore
            except ImportError as exc:
                raise RuntimeError(
                    "Converting .nc/.cdf via Python requires optional `xarray` and `numpy` "
                    "(or open/import NetCDF-3 directly in pure Fortran with zero Python: "
                    "`swirltran open <file.nc>` / `swirltran import <file.nc> --out <dir>`)."
                ) from exc
            ds = xr.open_dataset(src)
            try:
                if not ds.data_vars:
                    raise ValueError(f"{src}: dataset contains no data variables")
                var = args.field if (args.field and args.field in ds.data_vars) else next(iter(ds.data_vars))
                da = ds[var]
                lev_req = max(1, int(getattr(args, "level", 1) or 1))
                while da.ndim > 3:
                    nlev_d = int(da.shape[1])
                    if lev_req > nlev_d:
                        raise ValueError(f"--level {lev_req} exceeds dimension {da.dims[1]} length {nlev_d}")
                    da = da.isel({da.dims[1]: lev_req - 1})
                    lev_req = 1
                if da.ndim == 3:
                    da = da.isel({da.dims[0]: slice(0, args.max_frames)})
                arr = np.asarray(da.values, dtype=np.float32)
                lat_k = next((k for k in ("latitude", "lat") if k in ds.coords), None)
                lon_k = next((k for k in ("longitude", "lon") if k in ds.coords), None)
                if lon_k:
                    lons = np.asarray(ds.coords[lon_k].values, dtype=np.float64)
                    if lons.ndim == 1 and lons.size == arr.shape[-1] and np.max(lons) > 180.0:
                        order = np.argsort(((lons + 180.0) % 360.0) - 180.0)
                        arr = np.take(arr, order, axis=-1)
                if lat_k:
                    lats = np.asarray(ds.coords[lat_k].values, dtype=np.float64)
                    if lats.ndim == 1 and lats.size == arr.shape[-2] and lats[0] < lats[-1]:
                        arr = np.flip(arr, axis=-2)
                nx, ny, nt, nc, slabs = tensor_to_col_major_slabs(
                    tuple(int(d) for d in arr.shape), arr.ravel().tolist(), False, max_frames=args.max_frames
                )
                fnames = [str(var)[:32]] * nc
                funits = [str(da.attrs.get("units", units))[:16]] * nc
            finally:
                ds.close()
        else:
            raise ValueError(f"Unsupported local extension {ext} (use .npy, .npz, .csv, .tsv, .h5, .nc)")

        ck = write_swrlpk01_pack(
            out_dir,
            nx=nx, ny=ny, nt=nt,
            field_names=fnames, field_units=funits,
            slabs_col_major=slabs,
            scene_id=f"local_{src.stem[:32]}",
            title=f"Local scientific dataset: {src.name}",
            source_desc=f"Converted from {src.name} via swirltran_fetch local adapter",
            product_id="LOCAL_SCIENTIFIC_DATA",
            archive_object=src.name,
            archive_sha256=sha,
        )
        return f"Wrote {out_dir} ({nx}x{ny}x{nt}, checksum=0x{ck})"


@register_adapter
class HuggingFaceTheWellAdapter(DatasetAdapter):
    name = "hf-the-well"
    category = "Hugging Face SciML"
    summary = "Polymathic AI The Well (15 TB physics suite: Rayleigh-Benard, shear, MHD, Euler)"
    homepage = "https://huggingface.co/datasets/polymathic-ai/the_well"
    scale_note = "Streams a single trajectory slice from 15 TB collection without downloading the full dataset"
    example_cmd = (
        "python tools/swirltran_fetch.py convert rayleigh_benard.hdf5 "
        "--adapter hf-the-well --field buoyancy --max-frames 24 --out data/well_rb"
    )

    def convert(self, src: Path, out_dir: Path, args: argparse.Namespace) -> str:
        sha = file_sha256(src)
        nx, ny, nt, nc, fnames, slabs = _extract_hdf5_slice(
            src, args.field, args.sample, args.max_frames
        )
        ck = write_swrlpk01_pack(
            out_dir,
            nx=nx, ny=ny, nt=nt,
            field_names=fnames, field_units=[args.units or "1"] * nc,
            slabs_col_major=slabs,
            scene_id=f"well_{src.stem[:32]}",
            title=f"Polymathic AI The Well: {src.stem} ({fnames[0]})",
            source_desc="Polymathic AI The Well Hugging Face SciML dataset slice",
            product_id="HF_THE_WELL",
            source_url=self.homepage,
            archive_object=src.name,
            archive_sha256=sha,
            redistribution="CC-BY-4.0 (Polymathic AI The Well)",
        )
        return f"Wrote The Well pack to {out_dir} ({nx}x{ny}x{nt}, field={fnames[0]}, checksum=0x{ck})"


@register_adapter
class HuggingFacePDEBenchAdapter(DatasetAdapter):
    name = "hf-pdebench"
    category = "Hugging Face SciML"
    summary = "PDEBench 2D CFD, Incompressible Navier-Stokes, Shallow Water, Diffusion-Reaction"
    homepage = "https://github.com/pdebench/PDEBench"
    scale_note = "Extracts single verified trajectory from multi-GB PDEBench HDF5 archives"
    example_cmd = (
        "python tools/swirltran_fetch.py convert 2D_rdb_NA_NA.h5 "
        "--adapter hf-pdebench --sample 0 --max-frames 24 --out data/pdebench_swe"
    )

    def convert(self, src: Path, out_dir: Path, args: argparse.Namespace) -> str:
        sha = file_sha256(src)
        nx, ny, nt, nc, fnames, slabs = _extract_hdf5_slice(
            src, args.field, args.sample, args.max_frames
        )
        ck = write_swrlpk01_pack(
            out_dir,
            nx=nx, ny=ny, nt=nt,
            field_names=fnames, field_units=[args.units or "1"] * nc,
            slabs_col_major=slabs,
            scene_id=f"pdebench_{src.stem[:28]}",
            title=f"PDEBench benchmark slice: {src.stem}",
            source_desc="PDEBench 2D scientific benchmark trajectory slice",
            product_id="PDEBENCH_2D",
            source_url=self.homepage,
            archive_object=src.name,
            archive_sha256=sha,
            redistribution="MIT / CC-BY-4.0 (PDEBench)",
        )
        return f"Wrote PDEBench pack to {out_dir} ({nx}x{ny}x{nt}, checksum=0x{ck})"


@register_adapter
class WeatherBench2ERA5Adapter(DatasetAdapter):
    name = "weatherbench2"
    category = "Global Atmosphere"
    summary = "Google WeatherBench 2 & Copernicus ERA5 global reanalysis (Zarr / NetCDF)"
    homepage = "https://github.com/google-research/weatherbench2"
    scale_note = "Slices 1 variable & time window from petabyte-scale ERA5 / WeatherBench 2 Zarr/NetCDF"
    example_cmd = (
        "python tools/swirltran_fetch.py convert era5_z500.nc "
        "--adapter weatherbench2 --field geopotential --max-frames 16 --out data/era5_z500"
    )

    def convert(self, src: Path, out_dir: Path, args: argparse.Namespace) -> str:
        try:
            import numpy as np  # type: ignore
            import xarray as xr  # type: ignore
        except ImportError as exc:
            raise RuntimeError(
                "WeatherBench 2 / ERA5 NetCDF/Zarr slicing requires optional `xarray` and `numpy` "
                "(pip install xarray netcdf4 zarr)."
            ) from exc

        ds = xr.open_zarr(src) if src.suffix == ".zarr" or src.is_dir() else xr.open_dataset(src)
        try:
            if not ds.data_vars:
                raise ValueError(f"{src}: dataset contains no data variables")
            var = args.field if (args.field and args.field in ds.data_vars) else next(iter(ds.data_vars))
            da = ds[var]
            # Collapse extra vertical/ensemble dims cleanly to (time, lat, lon) or (lat, lon).
            lev_req = max(1, int(getattr(args, "level", 1) or 1))
            while da.ndim > 3:
                nlev_d = int(da.shape[1])
                if lev_req > nlev_d:
                    raise ValueError(f"--level {lev_req} exceeds dimension {da.dims[1]} length {nlev_d}")
                da = da.isel({da.dims[1]: lev_req - 1})
                lev_req = 1
            if da.ndim == 3:
                da = da.isel({da.dims[0]: slice(0, args.max_frames)})
            arr = np.asarray(da.values, dtype=np.float32)
            bbox = None
            lat_k = next((k for k in ("latitude", "lat") if k in ds.coords), None)
            lon_k = next((k for k in ("longitude", "lon") if k in ds.coords), None)
            if lat_k and lon_k:
                lats = np.asarray(ds.coords[lat_k].values, dtype=np.float64)
                lons = np.asarray(ds.coords[lon_k].values, dtype=np.float64)
                if lons.ndim == 1 and lons.size == arr.shape[-1] and np.max(lons) > 180.0:
                    lons_w = ((lons + 180.0) % 360.0) - 180.0
                    order = np.argsort(lons_w)
                    arr = np.take(arr, order, axis=-1)
                    lons = lons_w[order]
                elif np.max(lons) > 180.0:
                    lons = ((lons + 180.0) % 360.0) - 180.0
                if lats.ndim == 1 and lats.size == arr.shape[-2] and lats[0] < lats[-1]:
                    arr = np.flip(arr, axis=-2)
                    lats = lats[::-1]
                lat_lo = max(-90.0, float(np.min(lats)))
                lat_hi = min(90.0, float(np.max(lats)))
                lon_lo = max(-180.0, float(np.min(lons)))
                lon_hi = min(180.0, float(np.max(lons)))
                if lon_hi > lon_lo and lat_hi > lat_lo:
                    bbox = (lon_lo, lon_hi, lat_lo, lat_hi)
            nx, ny, nt, nc, slabs = tensor_to_col_major_slabs(
                tuple(int(d) for d in arr.shape), arr.ravel().tolist(), False, max_frames=args.max_frames
            )
            units = str(da.attrs.get("units", args.units or "1"))[:16]
        finally:
            ds.close()

        ck = write_swrlpk01_pack(
            out_dir,
            nx=nx, ny=ny, nt=nt,
            field_names=[str(var)[:32]], field_units=[units],
            slabs_col_major=slabs,
            scene_id=f"wb2_{str(var)[:32]}",
            title=f"WeatherBench 2 / ERA5: {var}",
            source_desc="ERA5 / WeatherBench 2 atmospheric reanalysis slice",
            product_id="WEATHERBENCH2_ERA5",
            source_url=self.homepage,
            archive_object=src.name,
            redistribution="CC-BY-4.0 / Copernicus ERA5 License",
            scene_kind="archive",
            bbox=bbox,
        )
        return f"Wrote WeatherBench 2 pack to {out_dir} ({nx}x{ny}x{nt}, var={var}, checksum=0x{ck})"


@register_adapter
class HuggingFaceGenericAdapter(DatasetAdapter):
    name = "hf-generic"
    category = "Hugging Face Hub"
    summary = "Fetch any file (.npy, .csv, .asc, .h5) from Hugging Face Hub and compile to SWRLPK01"
    homepage = "https://huggingface.co/datasets"
    scale_note = "Downloads only the exact file requested via HF Hub /resolve/main/ with SHA-256 receipt"
    example_cmd = (
        "python tools/swirltran_fetch.py fetch hf-generic "
        "--repo polymathic-ai/the_well --file README.md --out data/hf_out"
    )

    def fetch(self, out_path: Path, args: argparse.Namespace) -> str:
        if not args.repo or not args.file:
            raise ValueError("hf-generic fetch requires --repo <org/dataset> and --file <path/in/repo>")
        rev_raw = args.revision or "main"
        for field_name, val in (("repo", args.repo), ("revision", rev_raw), ("file", args.file)):
            if ".." in val or "?" in val or "#" in val or any(ord(c) < 32 for c in val):
                raise ValueError(f"Unsafe {field_name} parameter for Hugging Face URL: {val!r}")
        rev = urllib.parse.quote(rev_raw, safe="")
        repo_q = urllib.parse.quote(args.repo, safe="/")
        file_q = urllib.parse.quote(args.file, safe="/")
        url = f"https://huggingface.co/datasets/{repo_q}/resolve/{rev}/{file_q}"
        data, sha = http_fetch_bytes(url)
        ext = Path(args.file).suffix.lower()
        conv_exts = (".npy", ".npz", ".csv", ".tsv", ".h5", ".hdf5", ".nc", ".cdf")
        cache_file = out_path / Path(args.file).name if ext in conv_exts else out_path
        cache_file.parent.mkdir(parents=True, exist_ok=True)
        cache_file.write_bytes(data)
        if ext in conv_exts:
            try:
                msg = ADAPTERS["local"].convert(cache_file, out_path, args)
            finally:
                cache_file.unlink(missing_ok=True)
            return f"Fetched {url} (sha256={sha[:12]}...) -> {msg}"
        return f"Fetched {url} -> {cache_file} ({len(data)} bytes, sha256={sha})"


@register_adapter
class NoaaNdbcAdapter(DatasetAdapter):
    name = "noaa-ndbc"
    category = "NOAA Live Feeds"
    summary = "NOAA NDBC 45-day real-time ocean buoy telemetry (1,300+ global stations, zero API key)"
    homepage = "https://www.ndbc.noaa.gov/"
    scale_note = "Plain-ASCII public domain text; open directly with `swirltran open <file>`"
    example_cmd = "python tools/swirltran_fetch.py fetch noaa-ndbc --station 46041 --out data/buoy_46041.txt"

    def fetch(self, out_path: Path, args: argparse.Namespace) -> str:
        st_id = (args.station or "46041").upper()
        if not st_id.isalnum() or len(st_id) > 8:
            raise ValueError(f"Invalid NDBC station id: {st_id}")
        url = f"https://www.ndbc.noaa.gov/data/realtime2/{st_id}.txt"
        data, sha = http_fetch_bytes(url)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(data)
        return f"Fetched NDBC station {st_id} -> {out_path} ({len(data)} bytes, sha256={sha[:16]}...)"


@register_adapter
class NoaaSwpcAdapter(DatasetAdapter):
    name = "noaa-swpc"
    category = "NOAA Live Feeds"
    summary = "NOAA Space Weather Prediction Center 30-day daily geomagnetic Kp/Ap archive"
    homepage = "https://services.swpc.noaa.gov/text/daily-geomagnetic-indices.txt"
    scale_note = "Plain-ASCII US Government public domain; open directly with `swirltran open <file>`"
    example_cmd = "python tools/swirltran_fetch.py fetch noaa-swpc --out data/swpc_dgd.txt"

    def fetch(self, out_path: Path, args: argparse.Namespace) -> str:
        url = self.homepage
        data, sha = http_fetch_bytes(url)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(data)
        return f"Fetched NOAA SWPC DGD -> {out_path} ({len(data)} bytes, sha256={sha[:16]}...)"


@register_adapter
class NoaaHurdat2Adapter(DatasetAdapter):
    name = "noaa-hurdat2"
    category = "NOAA Live Feeds"
    summary = "NOAA NHC HURDAT2 complete Atlantic (1851+) or Pacific (1949+) cyclone archive"
    homepage = "https://www.nhc.noaa.gov/data/hurdat/"
    scale_note = "1,900+ historic hurricanes in plain ASCII; open directly with `swirltran open <file>`"
    example_cmd = "python tools/swirltran_fetch.py fetch noaa-hurdat2 --basin atlantic --out data/hurdat2.txt"

    def fetch(self, out_path: Path, args: argparse.Namespace) -> str:
        basin = (args.basin or "atlantic").lower()
        index_html, _ = http_fetch_bytes(self.homepage)
        text = index_html.decode("utf-8", errors="replace")
        prefix = "hurdat2-nepac-" if basin in ("pacific", "epac", "nepac") else "hurdat2-1851-"
        import re
        matches = sorted(set(re.findall(rf"{re.escape(prefix)}[0-9\-]+\.txt", text)))
        if not matches:
            raise RuntimeError(f"Could not locate latest {prefix}*.txt at {self.homepage}")
        fname = matches[-1]
        url = f"{self.homepage}{fname}"
        data, sha = http_fetch_bytes(url)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(data)
        return f"Fetched {fname} -> {out_path} ({len(data)} bytes, sha256={sha[:16]}...)"


@register_adapter
class OpenMeteoGlobalAdapter(DatasetAdapter):
    name = "open-meteo-global"
    category = "Modeled weather"
    summary = "Coarse Open-Meteo current model snapshot for swirltran earth"
    homepage = "https://open-meteo.com/"
    scale_note = "Samples 24 x 12 cell centers at 15 degree spacing. No storm or navigation use."
    example_cmd = "python tools/swirltran_fetch.py fetch open-meteo-global --field wind_speed_10m --out data/earth_live"
    endpoint = "https://api.open-meteo.com/v1/forecast"
    # Provider spelling, ASCII pack spelling, accepted physical range.
    fields = {
        "wind_speed_10m": ("km/h", "km/h", 0, 1000),
        "temperature_2m": ("\u00b0C", "C", -150, 100),
        "cloud_cover": ("%", "%", 0, 100),
        "pressure_msl": ("hPa", "hPa", 500, 1200),
    }

    @staticmethod
    def number(value: Any, low: float, high: float) -> float:
        if type(value) not in (float, int) or not low <= value <= high:
            raise ValueError("Invalid Open-Meteo coordinate or field value")
        return float(value)

    def fetch(self, out_dir: Path, args: argparse.Namespace) -> str:
        field = (args.field or "wind_speed_10m").strip()
        if field not in self.fields:
            raise ValueError("Unsupported Open-Meteo field")
        provider_unit, unit, low, high = self.fields[field]
        if args.units not in ("", "1", unit, provider_unit):
            raise ValueError(f"Expected {unit} for {field}")
        if out_dir.exists() or out_dir.is_symlink():
            raise ValueError("Choose a new snapshot directory")
        nx, ny = 24, 12
        lons = [-172.5 + 15 * i for i in range(nx)]
        slab = [NODATA] * (nx * ny)
        valid = None
        digest = hashlib.sha256()
        for j in range(ny):
            lat = 82.5 - 15 * j
            params = urllib.parse.urlencode({
                "latitude": ",".join([str(lat)] * nx),
                "longitude": ",".join(map(str, lons)),
                "current": field, "timezone": "GMT", "cell_selection": "nearest",
            }, safe=",")
            raw, _ = http_fetch_bytes(f"{self.endpoint}?{params}", max_bytes=1024 * 1024)
            digest.update(raw)
            items = json.loads(raw)
            if not isinstance(items, list) or len(items) != nx:
                raise ValueError(f"Expected {nx} locations at latitude {lat}")
            for i, rec in enumerate(items):
                if not isinstance(rec, dict) or rec.get("utc_offset_seconds") != 0:
                    raise ValueError("Expected Open-Meteo GMT records")
                # Provider grid centers can differ slightly from requested coordinates.
                y = self.number(rec.get("latitude"), -90, 90)
                x = self.number(rec.get("longitude"), -180, 180)
                if abs(y - lat) >= 7.5 or abs(x - lons[i]) >= 7.5:
                    raise ValueError("Open-Meteo response outside requested cell")
                cur, units = rec.get("current"), rec.get("current_units")
                if not isinstance(cur, dict) or not isinstance(units, dict) or units.get(field) != provider_unit:
                    raise ValueError(f"Missing current data or unexpected units for {field}")
                if units.get("time") != "iso8601" or not isinstance(cur.get("time"), str):
                    raise ValueError("Expected ISO 8601 valid time")
                stamp = datetime.strptime(cur["time"], "%Y-%m-%dT%H:%M").strftime("%Y-%m-%dT%H:%M:00Z")
                if valid is not None and valid != stamp:
                    raise ValueError("Mixed Open-Meteo valid times. Retry the whole snapshot.")
                valid = stamp
                if cur.get(field) is not None:
                    slab[(ny - 1 - j) * nx + i] = self.number(cur[field], low, high)
        missing = slab.count(NODATA)
        if missing == len(slab):
            raise ValueError("Open-Meteo field has no coverage")
        retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        out_dir.parent.mkdir(parents=True, exist_ok=True)
        # Stage beside the destination so readers only see complete snapshots.
        with tempfile.TemporaryDirectory(dir=out_dir.parent) as tmp:
            stage = Path(tmp) / "snapshot"
            ck = write_swrlpk01_pack(
                stage, nx=nx, ny=ny, nt=1, field_names=[field], field_units=[unit],
                slabs_col_major=[slab], scene_id="open_meteo_global", scene_kind="model",
                title=f"Open-Meteo {field}", source_desc=f"Open-Meteo current model retrieved {retrieved}",
                product_id="Open-Meteo", source_url=self.endpoint, archive_sha256=digest.hexdigest(),
                archive_object=f"12 consecutive forecast responses for {field} retrieved {retrieved}",
                source_geometry="24x12 WGS84 cell centers at 15 degrees, south to north",
                missingness_policy=f"NODATA for null or absent values. Missing {missing}/{len(slab)}",
                redistribution="Open-Meteo CC BY 4.0, see provider terms", valid_times=[valid],
                bbox=(-180, 180, -90, 90), dx_m=1667923.9, dy_m=1667923.9, dt_s=900,
            )
            stage.rename(out_dir)
        return f"Open-Meteo modeled {field} valid {valid} missing {missing}/{len(slab)} -> {out_dir} (checksum=0x{ck})"


@register_adapter
class OpenMeteoEarthAdapter(DatasetAdapter):
    name = "open-meteo-earth"
    category = "Live global weather"
    summary = "Live 24x12 global atmosphere (u_ms, v_ms, clouds, temp_c; optional --hours 24 loop)"
    homepage = "https://open-meteo.com/"
    scale_note = "Samples 24 x 12 (15-deg) global live wind, clouds, and 2m temperature (current or --hours 2..48 animated loop) with SHA-256 provenance."
    example_cmd = "python tools/swirltran_fetch.py fetch open-meteo-earth --hours 24 --out data/earth_24h"
    endpoint = "https://api.open-meteo.com/v1/forecast"

    def fetch(self, out_dir: Path, args: argparse.Namespace) -> str:
        if out_dir.exists() or out_dir.is_symlink():
            raise ValueError("Choose a new snapshot directory")
        hours = int(getattr(args, "hours", 0) or 0)
        if hours != 0 and not (2 <= hours <= 48):
            raise ValueError("open-meteo-earth --hours must be 0 (current) or in 2..48")
        upper_air = bool(getattr(args, "upper_air", False))
        baro_dir = out_dir.parent / (out_dir.name + "_baroclinic")
        if upper_air and (baro_dir.exists() or baro_dir.is_symlink()):
            raise ValueError("Choose a new baroclinic snapshot directory")
        grid_spec = (getattr(args, "grid", "") or "24x12").lower().strip()
        if grid_spec == "24x12":
            nx, ny, rows_per_batch = 24, 12, 3
        elif grid_spec == "36x18":
            nx, ny, rows_per_batch = 36, 18, 2
        elif grid_spec == "48x24":
            nx, ny, rows_per_batch = 48, 24, 2
        else:
            raise ValueError("open-meteo-earth --grid supports 24x12, 36x18, or 48x24")
        dlon = 360.0 / nx
        dlat = 180.0 / ny
        lons = [-180.0 + 0.5 * dlon + dlon * i for i in range(nx)]
        lats = [90.0 - 0.5 * dlat - dlat * j for j in range(ny)]
        nt = hours if hours >= 2 else 1
        use_hourly = (hours >= 2) or upper_air
        u_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
        v_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
        c_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
        t_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
        u250_slabs = [[NODATA] * (nx * ny) for _ in range(nt)] if upper_air else []
        v250_slabs = [[NODATA] * (nx * ny) for _ in range(nt)] if upper_air else []
        u850_slabs = [[NODATA] * (nx * ny) for _ in range(nt)] if upper_air else []
        v850_slabs = [[NODATA] * (nx * ny) for _ in range(nt)] if upper_air else []
        mslp_slabs = [[NODATA] * (nx * ny) for _ in range(nt)] if upper_air else []
        z500_slabs = [[NODATA] * (nx * ny) for _ in range(nt)] if upper_air else []
        valid_times: List[str] = []
        digest = hashlib.sha256()
        nbatches = (ny + rows_per_batch - 1) // rows_per_batch
        base_vars = "wind_speed_10m,wind_direction_10m,cloud_cover,temperature_2m"
        req_vars = (
            base_vars + ",wind_speed_250hPa,wind_direction_250hPa,"
            "wind_speed_850hPa,wind_direction_850hPa,pressure_msl,geopotential_height_500hPa"
            if upper_air else base_vars
        )
        # Batch <= 96 points per HTTP call with polite spacing so Open-Meteo's free tier
        # serves the entire planet without rate-limiting.
        for b0 in range(0, ny, rows_per_batch):
            if b0 > 0:
                time.sleep(0.50)
            batch_rows = range(b0, min(ny, b0 + rows_per_batch))
            q_lats: List[str] = []
            q_lons: List[str] = []
            coords: List[Tuple[int, int]] = []
            for j in batch_rows:
                lat = lats[j]
                for i, lon in enumerate(lons):
                    q_lats.append(f"{lat:.1f}")
                    q_lons.append(f"{lon:.1f}")
                    coords.append((i, j))
            query: Dict[str, Any] = {
                "latitude": ",".join(q_lats),
                "longitude": ",".join(q_lons),
                "wind_speed_unit": "ms",
                "timezone": "GMT",
                "cell_selection": "nearest",
            }
            if use_hourly:
                query["hourly"] = req_vars
                query["forecast_hours"] = str(nt)
            else:
                query["current"] = req_vars
            params = urllib.parse.urlencode(query, safe=",")
            url = f"{self.endpoint}?{params}"
            raw = b""
            for attempt in range(4):
                try:
                    raw, _ = http_fetch_bytes(url, max_bytes=8 * 1024 * 1024)
                    break
                except urllib.error.HTTPError as exc:
                    if exc.code == 429 and attempt < 3:
                        time.sleep(2.0 * (attempt + 1))
                        continue
                    raise
            digest.update(raw)
            items = json.loads(raw)
            if not isinstance(items, list) or len(items) != len(coords):
                raise ValueError(f"Expected {len(coords)} locations in batch starting at row {b0}")
            for (i, j), rec in zip(coords, items):
                if not isinstance(rec, dict):
                    continue
                idx = (ny - 1 - j) * nx + i
                if use_hourly:
                    hr = rec.get("hourly")
                    if not isinstance(hr, dict):
                        continue
                    times_raw = hr.get("time")
                    if not isinstance(times_raw, list) or len(times_raw) < nt:
                        continue
                    rec_times = [
                        datetime.strptime(str(ts), "%Y-%m-%dT%H:%M").strftime("%Y-%m-%dT%H:%M:00Z")
                        for ts in times_raw[:nt]
                    ]
                    if not valid_times:
                        valid_times = rec_times
                    elif rec_times != valid_times:
                        raise ValueError(
                            f"Open-Meteo hourly timestamp drift across batches: {rec_times[0]} vs {valid_times[0]}"
                        )
                    ws_a = hr.get("wind_speed_10m") or []
                    wd_a = hr.get("wind_direction_10m") or []
                    cc_a = hr.get("cloud_cover") or []
                    tc_a = hr.get("temperature_2m") or []
                    ws2_a = (hr.get("wind_speed_250hPa") or []) if upper_air else []
                    wd2_a = (hr.get("wind_direction_250hPa") or []) if upper_air else []
                    ws8_a = (hr.get("wind_speed_850hPa") or []) if upper_air else []
                    wd8_a = (hr.get("wind_direction_850hPa") or []) if upper_air else []
                    p_a = (hr.get("pressure_msl") or []) if upper_air else []
                    z5_a = (hr.get("geopotential_height_500hPa") or []) if upper_air else []
                    for t in range(nt):
                        ws = ws_a[t] if t < len(ws_a) else None
                        wd = wd_a[t] if t < len(wd_a) else None
                        cc = cc_a[t] if t < len(cc_a) else None
                        tc = tc_a[t] if t < len(tc_a) else None
                        if type(ws) in (float, int) and type(wd) in (float, int):
                            ws_f, wd_f = float(ws), float(wd)
                            if math.isfinite(ws_f) and math.isfinite(wd_f):
                                rad = math.radians(wd_f)
                                u_slabs[t][idx] = -ws_f * math.sin(rad)
                                v_slabs[t][idx] = -ws_f * math.cos(rad)
                        if type(cc) in (float, int):
                            cc_f = float(cc)
                            if math.isfinite(cc_f):
                                c_slabs[t][idx] = max(0.0, min(1.0, cc_f * 0.01))
                        if type(tc) in (float, int):
                            tc_f = float(tc)
                            if math.isfinite(tc_f):
                                t_slabs[t][idx] = tc_f
                        if upper_air:
                            ws2 = ws2_a[t] if t < len(ws2_a) else None
                            wd2 = wd2_a[t] if t < len(wd2_a) else None
                            pv = p_a[t] if t < len(p_a) else None
                            z5 = z5_a[t] if t < len(z5_a) else None
                            if type(ws2) in (float, int) and type(wd2) in (float, int):
                                ws2_f, wd2_f = float(ws2), float(wd2)
                                if math.isfinite(ws2_f) and math.isfinite(wd2_f):
                                    rad2 = math.radians(wd2_f)
                                    u250_slabs[t][idx] = -ws2_f * math.sin(rad2)
                                    v250_slabs[t][idx] = -ws2_f * math.cos(rad2)
                            ws8 = ws8_a[t] if t < len(ws8_a) else None
                            wd8 = wd8_a[t] if t < len(wd8_a) else None
                            if type(ws8) in (float, int) and type(wd8) in (float, int):
                                ws8_f, wd8_f = float(ws8), float(wd8)
                                if math.isfinite(ws8_f) and math.isfinite(wd8_f):
                                    rad8 = math.radians(wd8_f)
                                    u850_slabs[t][idx] = -ws8_f * math.sin(rad8)
                                    v850_slabs[t][idx] = -ws8_f * math.cos(rad8)
                            if type(pv) in (float, int) and math.isfinite(float(pv)):
                                mslp_slabs[t][idx] = float(pv)
                            if type(z5) in (float, int) and math.isfinite(float(z5)):
                                z500_slabs[t][idx] = float(z5)
                else:
                    cur = rec.get("current")
                    if not isinstance(cur, dict) or not isinstance(cur.get("time"), str):
                        continue
                    stamp = datetime.strptime(cur["time"], "%Y-%m-%dT%H:%M").strftime("%Y-%m-%dT%H:%M:00Z")
                    if not valid_times:
                        valid_times = [stamp]
                    elif stamp != valid_times[0]:
                        raise ValueError(
                            f"Open-Meteo current timestamp mismatch across batches: {stamp} vs {valid_times[0]}"
                        )
                    ws = cur.get("wind_speed_10m")
                    wd = cur.get("wind_direction_10m")
                    cc = cur.get("cloud_cover")
                    tc = cur.get("temperature_2m")
                    if type(ws) in (float, int) and type(wd) in (float, int):
                        ws_f, wd_f = float(ws), float(wd)
                        if math.isfinite(ws_f) and math.isfinite(wd_f):
                            rad = math.radians(wd_f)
                            u_slabs[0][idx] = -ws_f * math.sin(rad)
                            v_slabs[0][idx] = -ws_f * math.cos(rad)
                    if type(cc) in (float, int):
                        cc_f = float(cc)
                        if math.isfinite(cc_f):
                            c_slabs[0][idx] = max(0.0, min(1.0, cc_f * 0.01))
                    if type(tc) in (float, int):
                        tc_f = float(tc)
                        if math.isfinite(tc_f):
                            t_slabs[0][idx] = tc_f
        if len(valid_times) != nt or u_slabs[0].count(NODATA) == len(u_slabs[0]):
            raise ValueError("Open-Meteo live earth atmosphere has no coverage")
        all_slabs: List[List[float]] = []
        for t in range(nt):
            all_slabs.extend([u_slabs[t], v_slabs[t], c_slabs[t], t_slabs[t]])
            if upper_air:
                all_slabs.extend([u250_slabs[t], v250_slabs[t], mslp_slabs[t], z500_slabs[t]])
        fnames = ["u_ms", "v_ms", "clouds", "temp_c"]
        funits = ["m/s", "m/s", "1", "C"]
        if upper_air:
            fnames.extend(["u250_ms", "v250_ms", "mslp_hpa", "z500_m"])
            funits.extend(["m/s", "m/s", "hPa", "m"])
        retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        out_dir.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out_dir.parent) as tmp:
            stage = Path(tmp) / "snapshot"
            ck = write_swrlpk01_pack(
                stage, nx=nx, ny=ny, nt=nt,
                field_names=fnames,
                field_units=funits,
                slabs_col_major=all_slabs,
                scene_id="open_meteo_earth", scene_kind="model",
                title="Live Global Atmosphere" if nt == 1 else f"Live Global Atmosphere ({nt}h)",
                source_desc=f"Open-Meteo global wind, cloud, and temperature retrieved {retrieved}",
                product_id="Open-Meteo Global", source_url=self.endpoint,
                archive_sha256=digest.hexdigest(),
                archive_object=f"{nbatches} global latitude batches ({nx}x{ny}x{nt}) retrieved {retrieved}",
                source_geometry=f"{nx}x{ny} WGS84 cell centers at {dlon:g} degrees, south to north",
                missingness_policy="NODATA for absent cells",
                redistribution="Open-Meteo CC BY 4.0, see provider terms",
                valid_times=valid_times,
                bbox=(-180, 180, -90, 90), dx_m=111194.93 * dlon, dy_m=111194.93 * dlat,
                dt_s=3600 if nt > 1 else 900,
            )
            stage.rename(out_dir)
        if upper_air:
            baro_slabs: List[List[float]] = []
            for t in range(nt):
                baro_slabs.extend([u250_slabs[t], v250_slabs[t], u850_slabs[t], v850_slabs[t]])
            write_swrlpk01_pack(
                baro_dir, nx=nx, ny=ny, nt=nt,
                field_names=["u250_ms", "v250_ms", "u850_ms", "v850_ms"],
                field_units=["m/s", "m/s", "m/s", "m/s"],
                slabs_col_major=baro_slabs,
                scene_id="open_meteo_earth_baroclinic", scene_kind="model",
                title="Live 250 hPa and 850 hPa winds",
                source_desc=f"Open-Meteo 250/850 hPa wind retrieved {retrieved}",
                product_id="Open-Meteo Global", source_url=self.endpoint,
                archive_sha256=digest.hexdigest(),
                archive_object=f"{nbatches} global latitude batches ({nx}x{ny}x{nt}) retrieved {retrieved}",
                source_geometry=f"{nx}x{ny} WGS84 cell centers at {dlon:g} degrees, south to north",
                missingness_policy="NODATA for absent cells",
                redistribution="Open-Meteo CC BY 4.0, see provider terms",
                valid_times=valid_times,
                bbox=(-180, 180, -90, 90), dx_m=111194.93 * dlon, dy_m=111194.93 * dlat,
                dt_s=3600 if nt > 1 else 900,
            )
        span_note = f" ({nt}h loop)" if nt > 1 else ""
        air_note = "+250hPa/850hPa/MSLP/Z500" if upper_air else ""
        return f"Live global atmosphere ({nx}x{ny} u,v,clouds,T{air_note}{span_note}) valid {valid_times[0]} -> {out_dir} (checksum=0x{ck})"


@register_adapter
class OpenMeteoMarineAdapter(DatasetAdapter):
    name = "open-meteo-marine"
    category = "Live Global Ocean"
    summary = "Live Open-Meteo global sea state (wave height, swell period, SST, currents -> SWRLPK01)"
    homepage = "https://open-meteo.com/en/docs/marine-weather-api"
    scale_note = "Zero API key global marine pack (land points marked NODATA); open via `swirltran earth <dir>` or `swirltran open <dir>`."
    example_cmd = "python tools/swirltran_fetch.py fetch open-meteo-marine --out data/marine_live"
    endpoint = "https://marine-api.open-meteo.com/v1/marine"

    def fetch(self, out_dir: Path, args: argparse.Namespace) -> str:
        if out_dir.exists() or out_dir.is_symlink():
            raise ValueError("Choose a new snapshot directory")
        hours = int(getattr(args, "hours", 0) or 0)
        if hours != 0 and not (2 <= hours <= 48):
            raise ValueError("open-meteo-marine --hours must be 0 (current) or in 2..48")
        grid_spec = (getattr(args, "grid", "") or "24x12").lower().strip()
        if grid_spec == "24x12":
            nx, ny, rows_per_batch = 24, 12, 3
        elif grid_spec == "36x18":
            nx, ny, rows_per_batch = 36, 18, 2
        elif grid_spec == "48x24":
            nx, ny, rows_per_batch = 48, 24, 2
        else:
            raise ValueError("open-meteo-marine --grid supports 24x12, 36x18, or 48x24")
        dlon = 360.0 / nx
        dlat = 180.0 / ny
        lons = [-180.0 + 0.5 * dlon + dlon * i for i in range(nx)]
        lats = [90.0 - 0.5 * dlat - dlat * j for j in range(ny)]
        nt = hours if hours >= 2 else 1
        wh_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
        sp_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
        sst_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
        cur_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
        cu_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
        cv_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
        valid_times: List[str] = []
        digest = hashlib.sha256()
        nbatches = (ny + rows_per_batch - 1) // rows_per_batch
        m_vars = "wave_height,swell_wave_period,sea_surface_temperature,ocean_current_velocity,ocean_current_direction"
        for b0 in range(0, ny, rows_per_batch):
            if b0 > 0:
                time.sleep(0.50)
            batch_rows = range(b0, min(ny, b0 + rows_per_batch))
            q_lats: List[str] = []
            q_lons: List[str] = []
            coords: List[Tuple[int, int]] = []
            for j in batch_rows:
                lat = lats[j]
                for i, lon in enumerate(lons):
                    q_lats.append(f"{lat:.1f}")
                    q_lons.append(f"{lon:.1f}")
                    coords.append((i, j))
            query: Dict[str, Any] = {
                "latitude": ",".join(q_lats),
                "longitude": ",".join(q_lons),
                "timezone": "GMT",
                "cell_selection": "sea",
            }
            if hours >= 2:
                query["hourly"] = m_vars
                query["forecast_hours"] = str(nt)
            else:
                query["current"] = m_vars
            url = f"{self.endpoint}?{urllib.parse.urlencode(query, safe=',')}"
            raw = b""
            for attempt in range(4):
                try:
                    raw, _ = http_fetch_bytes(url, max_bytes=8 * 1024 * 1024)
                    break
                except urllib.error.HTTPError as exc:
                    if exc.code == 429 and attempt < 3:
                        time.sleep(2.0 * (attempt + 1))
                        continue
                    raise
            digest.update(raw)
            items = json.loads(raw)
            if not isinstance(items, list) or len(items) != len(coords):
                raise ValueError(f"Expected {len(coords)} marine locations in batch starting at row {b0}")
            for (i, j), rec in zip(coords, items):
                if not isinstance(rec, dict):
                    continue
                idx = (ny - 1 - j) * nx + i
                if hours >= 2:
                    hr = rec.get("hourly")
                    if not isinstance(hr, dict):
                        continue
                    times_raw = hr.get("time")
                    if not isinstance(times_raw, list) or len(times_raw) < nt:
                        continue
                    rec_times = [
                        datetime.strptime(str(ts), "%Y-%m-%dT%H:%M").strftime("%Y-%m-%dT%H:%M:00Z")
                        for ts in times_raw[:nt]
                    ]
                    if not valid_times:
                        valid_times = rec_times
                    elif rec_times != valid_times:
                        raise ValueError(
                            f"Open-Meteo marine hourly timestamp drift: {rec_times[0]} vs {valid_times[0]}"
                        )
                    wh_a = hr.get("wave_height") or []
                    sp_a = hr.get("swell_wave_period") or []
                    sst_a = hr.get("sea_surface_temperature") or []
                    cur_a = hr.get("ocean_current_velocity") or []
                    cdir_a = hr.get("ocean_current_direction") or []
                    for t in range(nt):
                        for arr_in, slab in ((wh_a, wh_slabs), (sp_a, sp_slabs), (sst_a, sst_slabs), (cur_a, cur_slabs)):
                            v = arr_in[t] if t < len(arr_in) else None
                            if type(v) in (float, int) and math.isfinite(float(v)):
                                slab[t][idx] = float(v)
                        cs = cur_a[t] if t < len(cur_a) else None
                        cd = cdir_a[t] if t < len(cdir_a) else None
                        if type(cs) in (float, int) and type(cd) in (float, int):
                            cs_f, cd_f = float(cs), float(cd)
                            if math.isfinite(cs_f) and math.isfinite(cd_f):
                                # Oceanographic current direction is direction of flow (toward), deg CW from N.
                                rad = math.radians(cd_f)
                                cu_slabs[t][idx] = cs_f * math.sin(rad)
                                cv_slabs[t][idx] = cs_f * math.cos(rad)
                else:
                    cur = rec.get("current")
                    if not isinstance(cur, dict) or not isinstance(cur.get("time"), str):
                        continue
                    stamp = datetime.strptime(cur["time"], "%Y-%m-%dT%H:%M").strftime("%Y-%m-%dT%H:%M:00Z")
                    if not valid_times:
                        valid_times = [stamp]
                    elif stamp != valid_times[0]:
                        raise ValueError(
                            f"Open-Meteo marine current timestamp mismatch: {stamp} vs {valid_times[0]}"
                        )
                    for key, slab in (
                        ("wave_height", wh_slabs),
                        ("swell_wave_period", sp_slabs),
                        ("sea_surface_temperature", sst_slabs),
                        ("ocean_current_velocity", cur_slabs),
                    ):
                        v = cur.get(key)
                        if type(v) in (float, int) and math.isfinite(float(v)):
                            slab[0][idx] = float(v)
                    cs = cur.get("ocean_current_velocity")
                    cd = cur.get("ocean_current_direction")
                    if type(cs) in (float, int) and type(cd) in (float, int):
                        cs_f, cd_f = float(cs), float(cd)
                        if math.isfinite(cs_f) and math.isfinite(cd_f):
                            rad = math.radians(cd_f)
                            cu_slabs[0][idx] = cs_f * math.sin(rad)
                            cv_slabs[0][idx] = cs_f * math.cos(rad)
        if len(valid_times) != nt or (
            wh_slabs[0].count(NODATA) == len(wh_slabs[0]) and sst_slabs[0].count(NODATA) == len(sst_slabs[0])
        ):
            raise ValueError("Open-Meteo live marine feed has no sea coverage")
        all_slabs: List[List[float]] = []
        for t in range(nt):
            all_slabs.extend([wh_slabs[t], sp_slabs[t], sst_slabs[t], cur_slabs[t], cu_slabs[t], cv_slabs[t]])
        retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        out_dir.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out_dir.parent) as tmp:
            stage = Path(tmp) / "snapshot"
            ck = write_swrlpk01_pack(
                stage, nx=nx, ny=ny, nt=nt,
                field_names=["wave_h_m", "swell_s", "sst_c", "curr_ms", "curr_u_ms", "curr_v_ms"],
                field_units=["m", "s", "C", "m/s", "m/s", "m/s"],
                slabs_col_major=all_slabs,
                scene_id="open_meteo_marine", scene_kind="model",
                title="Live Global Ocean State" if nt == 1 else f"Live Global Ocean State ({nt}h)",
                source_desc=f"Open-Meteo Marine wave height, swell, SST, and currents retrieved {retrieved}",
                product_id="Open-Meteo Marine", source_url=self.endpoint,
                archive_sha256=digest.hexdigest(),
                archive_object=f"{nbatches} global marine batches ({nx}x{ny}x{nt}) retrieved {retrieved}",
                source_geometry=f"{nx}x{ny} WGS84 cell centers at {dlon:g} degrees, south to north (land=NODATA)",
                missingness_policy="NODATA for land and absent ocean cells",
                redistribution="Open-Meteo CC BY 4.0, see provider terms",
                valid_times=valid_times,
                bbox=(-180, 180, -90, 90), dx_m=111194.93 * dlon, dy_m=111194.93 * dlat,
                dt_s=3600 if nt > 1 else 900,
            )
            stage.rename(out_dir)
        span_note = f" ({nt}h loop)" if nt > 1 else ""
        return f"Live global ocean ({nx}x{ny} waves,swell,SST,currents{span_note}) valid {valid_times[0]} -> {out_dir} (checksum=0x{ck})"


def write_earth_events_nml(
    out_path: Path,
    source_desc: str,
    retrieved_utc: str,
    events: Sequence[Tuple[str, float, float, float, str, str]],
) -> None:
    """Write versioned pure-Fortran &earth_events namelist (max 32 events)."""
    capped = list(events[:32])
    lines = [
        "! swirltran global hazard events manifest (format_version = 1)",
        "&earth_events",
        "  format_version = 1",
        f"  source_desc    = '{sanitize_nml_str(source_desc, 96)}'",
        f"  retrieved_utc  = '{sanitize_nml_str(retrieved_utc, 32)}'",
        f"  n_events       = {len(capped)}",
    ]
    for i, (kind, lon, lat, mag, label, utc) in enumerate(capped, start=1):
        lines.append(f"  ev_kind({i})  = '{sanitize_nml_str(kind, 16)}'")
        lines.append(f"  ev_lon({i})   = {lon:.4f}")
        lines.append(f"  ev_lat({i})   = {lat:.4f}")
        lines.append(f"  ev_mag({i})   = {mag:.2f}")
        lines.append(f"  ev_label({i}) = '{sanitize_nml_str(label, 48)}'")
        lines.append(f"  ev_utc({i})   = '{sanitize_nml_str(utc, 24)}'")
    lines.append("/")
    lines.append("")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines), encoding="utf-8")


@register_adapter
class UsgsQuakesAdapter(DatasetAdapter):
    name = "usgs-quakes"
    category = "Live Earth Hazards"
    summary = "Live USGS global M4.5+ earthquakes (GeoJSON -> Fortran earth_events.nml, zero API key)"
    homepage = "https://earthquake.usgs.gov/earthquakes/feed/v1.0/geojson.php"
    scale_note = "Public-domain US Government GeoJSON feed; load directly via `swirltran earth --events FILE.nml`."
    example_cmd = "python tools/swirltran_fetch.py fetch usgs-quakes --out data/quakes.nml"
    feeds = {
        "4.5_week": "https://earthquake.usgs.gov/earthquakes/feed/v1.0/summary/4.5_week.geojson",
        "2.5_day": "https://earthquake.usgs.gov/earthquakes/feed/v1.0/summary/2.5_day.geojson",
        "significant_month": "https://earthquake.usgs.gov/earthquakes/feed/v1.0/summary/significant_month.geojson",
    }

    def fetch(self, out_path: Path, args: argparse.Namespace) -> str:
        feed = (getattr(args, "feed", "") or "4.5_week").strip()
        if feed not in self.feeds:
            raise ValueError(f"Unsupported USGS feed {feed!r}; choose 4.5_week, 2.5_day, or significant_month")
        raw_mm = getattr(args, "min_mag", None)
        min_mag = 4.5 if raw_mm is None else float(raw_mm)
        max_ev = max(1, min(32, int(getattr(args, "max_frames", 24) or 24)))
        raw, sha = http_fetch_bytes(self.feeds[feed], max_bytes=4 * 1024 * 1024)
        doc = json.loads(raw)
        feats = doc.get("features") if isinstance(doc, dict) else None
        if not isinstance(feats, list):
            raise ValueError("USGS GeoJSON missing features list")
        parsed: List[Tuple[str, float, float, float, str, str]] = []
        for f in feats:
            if not isinstance(f, dict):
                continue
            props = f.get("properties") or {}
            geom = f.get("geometry") or {}
            coords = geom.get("coordinates") or []
            if not isinstance(coords, list) or len(coords) < 2:
                continue
            mag = props.get("mag")
            lon, lat = coords[0], coords[1]
            if type(mag) not in (int, float) or type(lon) not in (int, float) or type(lat) not in (int, float):
                continue
            mag_f, lon_f, lat_f = float(mag), float(lon), float(lat)
            if not (math.isfinite(mag_f) and math.isfinite(lon_f) and math.isfinite(lat_f)):
                continue
            if mag_f < min_mag or not (-180.0 <= lon_f <= 180.0 and -90.0 <= lat_f <= 90.0):
                continue
            t_ms = props.get("time")
            if type(t_ms) in (int, float) and math.isfinite(float(t_ms)):
                utc = datetime.fromtimestamp(float(t_ms) / 1000.0, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
            else:
                utc = "UNKNOWN"
            place = str(props.get("place") or f"M{mag_f:.1f} earthquake")
            parsed.append(("quake", lon_f, lat_f, mag_f, place, utc))
        parsed.sort(key=lambda e: e[3], reverse=True)
        chosen = parsed[:max_ev]
        if not chosen:
            raise ValueError(f"No USGS earthquakes found with mag >= {min_mag}")
        retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        write_earth_events_nml(
            out_path,
            source_desc=f"USGS Earthquakes ({feed}, sha256={sha[:12]})",
            retrieved_utc=retrieved,
            events=chosen,
        )
        return f"USGS quakes ({feed}, n={len(chosen)}, max M{chosen[0][3]:.1f}) -> {out_path}"


@register_adapter
class NasaEonetAdapter(DatasetAdapter):
    name = "nasa-eonet"
    category = "Live Earth Hazards"
    summary = "Live NASA EONET v3 active volcanoes, severe storms, and wildfires (zero API key)"
    homepage = "https://eonet.gsfc.nasa.gov/docs/v3"
    scale_note = "Public-domain NASA Earth Observatory Natural Event Tracker; load via `swirltran earth --events FILE.nml`."
    example_cmd = "python tools/swirltran_fetch.py fetch nasa-eonet --out data/eonet.nml"
    endpoint = "https://eonet.gsfc.nasa.gov/api/v3/events?status=open&limit=40"

    cat_map = {
        "volcanoes": ("volcano", 6.5),
        "severestorms": ("storm", 6.0),
        "wildfires": ("wildfire", 5.2),
        "earthquakes": ("quake", 5.8),
        "sealakeice": ("ice", 4.8),
        "floods": ("flood", 5.0),
    }

    def fetch(self, out_path: Path, args: argparse.Namespace) -> str:
        max_ev = max(1, min(32, int(getattr(args, "max_frames", 24) or 24)))
        raw, sha = http_fetch_bytes(self.endpoint, max_bytes=4 * 1024 * 1024)
        doc = json.loads(raw)
        evs = doc.get("events") if isinstance(doc, dict) else None
        if not isinstance(evs, list):
            raise ValueError("NASA EONET response missing events list")
        parsed: List[Tuple[str, float, float, float, str, str]] = []
        for ev in evs:
            if not isinstance(ev, dict):
                continue
            cats = ev.get("categories") or []
            geoms = ev.get("geometry") or []
            if not isinstance(geoms, list) or not geoms:
                continue
            cid = str(cats[0].get("id", "")).lower() if (isinstance(cats, list) and cats and isinstance(cats[0], dict)) else ""
            kind, mag = self.cat_map.get(cid, ("hazard", 5.0))
            pt = None
            utc = "UNKNOWN"
            for g in reversed(geoms):
                if isinstance(g, dict) and g.get("type") == "Point":
                    c = g.get("coordinates")
                    if isinstance(c, list) and len(c) >= 2 and type(c[0]) in (int, float) and type(c[1]) in (int, float):
                        lon_f, lat_f = float(c[0]), float(c[1])
                        if math.isfinite(lon_f) and math.isfinite(lat_f) and -180.0 <= lon_f <= 180.0 and -90.0 <= lat_f <= 90.0:
                            pt = (lon_f, lat_f)
                            utc = str(g.get("date") or "UNKNOWN")[:24]
                            break
            if pt is None:
                continue
            title = str(ev.get("title") or kind)
            parsed.append((kind, pt[0], pt[1], mag, title, utc))
        chosen = parsed[:max_ev]
        if not chosen:
            raise ValueError("NASA EONET returned no geolocated open events")
        retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        write_earth_events_nml(
            out_path,
            source_desc=f"NASA EONET v3 open events (sha256={sha[:12]})",
            retrieved_utc=retrieved,
            events=chosen,
        )
        return f"NASA EONET active hazards (n={len(chosen)}) -> {out_path}"


NWP_GRIB2_ALLOWED_HOSTS = frozenset({
    "noaa-gfs-bdp-pds.s3.amazonaws.com",
    "noaa-hrrr-bdp-pds.s3.amazonaws.com",
    "nomads.ncep.noaa.gov",
    "data.ecmwf.int",
    "ecmwf-forecasts.s3.eu-central-1.amazonaws.com",
})

GFS_VAR_SHORTCUTS: Dict[str, Tuple[str, str]] = {
    "2t": ("TMP", "2 m above ground"),
    "tmp2m": ("TMP", "2 m above ground"),
    "10u": ("UGRD", "10 m above ground"),
    "u10": ("UGRD", "10 m above ground"),
    "10v": ("VGRD", "10 m above ground"),
    "v10": ("VGRD", "10 m above ground"),
    "msl": ("PRMSL", "mean sea level"),
    "prmsl": ("PRMSL", "mean sea level"),
    "tcdc": ("TCDC", "entire atmosphere"),
    "clouds": ("TCDC", "entire atmosphere"),
    "refc": ("REFC", "entire atmosphere"),
    "refd": ("REFD", "1000 m above ground"),
    "gust": ("GUST", "surface"),
    "cape": ("CAPE", "surface"),
    "t850": ("TMP", "850 mb"),
    "u850": ("UGRD", "850 mb"),
    "v850": ("VGRD", "850 mb"),
    "gh500": ("HGT", "500 mb"),
    "hgt500": ("HGT", "500 mb"),
    "u250": ("UGRD", "250 mb"),
    "v250": ("VGRD", "250 mb"),
    "q700": ("SPFH", "700 mb"),
}

ECMWF_PL_SHORTCUTS: Dict[str, Tuple[str, str]] = {
    "t850": ("t", "850"),
    "u850": ("u", "850"),
    "v850": ("v", "850"),
    "t500": ("t", "500"),
    "gh500": ("gh", "500"),
    "z500": ("z", "500"),
    "u250": ("u", "250"),
    "v250": ("v", "250"),
    "q700": ("q", "700"),
}


def resolve_nwp_cycle(cycle_str: str, lag_hours: int = 6, hourly: bool = False) -> Tuple[str, str]:
    """Validate YYYYMMDD/HH or compute the latest available synoptic (6h) or hourly cycle."""
    raw = (cycle_str or "latest").strip().lower()
    if raw == "latest":
        now = datetime.now(timezone.utc)
        ts = now.timestamp() - lag_hours * 3600
        dt = datetime.fromtimestamp(ts, tz=timezone.utc)
        hh = dt.hour if hourly else (dt.hour // 6) * 6
        return dt.strftime("%Y%m%d"), f"{hh:02d}"
    parts = raw.replace("z", "").split("/")
    valid_hh = tuple(f"{h:02d}" for h in range(24)) if hourly else ("00", "06", "12", "18")
    if len(parts) != 2 or len(parts[0]) != 8 or not parts[0].isdigit() or parts[1] not in valid_hh:
        raise ValueError(f"Invalid --cycle {cycle_str!r}: expected 'latest' or YYYYMMDD/HH")
    datetime.strptime(parts[0], "%Y%m%d")
    return parts[0], parts[1]


def parse_noaa_gfs_idx(text: str) -> List[Dict[str, Any]]:
    """Parse NOAA GFS .idx inventory into byte-range message records."""
    entries: List[Dict[str, Any]] = []
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        parts = line.split(":")
        if len(parts) < 6:
            continue
        try:
            offset = int(parts[1])
        except ValueError:
            continue
        if offset < 0:
            continue
        entries.append({
            "msg": parts[0],
            "offset": offset,
            "end": None,
            "var": parts[3].strip(),
            "level": parts[4].strip(),
            "fhr": parts[5].strip(),
        })
    for idx in range(len(entries) - 1):
        nxt = entries[idx + 1]["offset"]
        if nxt > entries[idx]["offset"]:
            entries[idx]["end"] = nxt - 1
    return entries


def match_gfs_vars(entries: Sequence[Dict[str, Any]], var_specs: Sequence[str]) -> List[Tuple[int, Optional[int], str]]:
    """Match requested GFS variable shorthands or VAR:LEVEL pairs against parsed .idx entries."""
    if not var_specs or len(var_specs) > 16:
        raise ValueError("Specify between 1 and 16 GRIB2 variables via --vars")
    ranges: List[Tuple[int, Optional[int], str]] = []
    seen_offsets: set[int] = set()
    for raw in var_specs:
        tok = raw.strip()
        if not tok or len(tok) > 64 or any(ord(c) < 32 or c in ";|&$`\\" for c in tok):
            raise ValueError(f"Unsafe GRIB2 variable selector: {raw!r}")
        low = tok.lower()
        if low in GFS_VAR_SHORTCUTS:
            want_var, want_lvl = GFS_VAR_SHORTCUTS[low]
        elif ":" in tok:
            v_p, l_p = tok.split(":", 1)
            want_var, want_lvl = v_p.strip().upper(), l_p.strip()
        else:
            want_var, want_lvl = tok.upper(), ""
        hit = None
        for ent in entries:
            if ent["var"].upper() != want_var:
                continue
            if want_lvl and ent["level"].lower() != want_lvl.lower():
                continue
            hit = ent
            break
        if hit is None:
            raise ValueError(f"GFS .idx has no message matching {tok!r}")
        if hit["offset"] not in seen_offsets:
            seen_offsets.add(hit["offset"])
            ranges.append((hit["offset"], hit["end"], f"{hit['var']}:{hit['level']}"))
    return ranges


def parse_ecmwf_index(text: str) -> List[Dict[str, Any]]:
    """Parse ECMWF Open Data JSON-lines .index inventory into byte-range records."""
    entries: List[Dict[str, Any]] = []
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        rec = json.loads(line)
        if not isinstance(rec, dict):
            continue
        off = rec.get("_offset")
        length = rec.get("_length")
        if type(off) is not int or type(length) is not int or off < 0 or length <= 0:
            continue
        entries.append({
            "offset": off,
            "end": off + length - 1,
            "length": length,
            "param": str(rec.get("param", "")).strip().lower(),
            "levtype": str(rec.get("levtype", "")).strip().lower(),
            "levelist": str(rec.get("levelist", "")).strip().lower(),
            "step": str(rec.get("step", "")).strip(),
        })
    return entries


def match_ecmwf_vars(entries: Sequence[Dict[str, Any]], var_specs: Sequence[str]) -> List[Tuple[int, Optional[int], str]]:
    """Match requested ECMWF variable shorthands (2t, 10u, 10v, msl, t850, gh500, param:level)."""
    if not var_specs or len(var_specs) > 16:
        raise ValueError("Specify between 1 and 16 GRIB2 variables via --vars")
    ranges: List[Tuple[int, Optional[int], str]] = []
    seen_offsets: set[int] = set()
    for raw in var_specs:
        tok = raw.strip().lower()
        if not tok or len(tok) > 48 or any(ord(c) < 32 or c in ";|&$`\\" for c in tok):
            raise ValueError(f"Unsafe ECMWF variable selector: {raw!r}")
        if tok in ECMWF_PL_SHORTCUTS:
            want_param, want_lvl = ECMWF_PL_SHORTCUTS[tok]
            want_lt = "pl"
        elif ":" in tok:
            want_param, want_lvl = tok.split(":", 1)
            want_param, want_lvl = want_param.strip(), want_lvl.strip()
            want_lt = "pl" if want_lvl.isdigit() else want_lvl
            if not want_lvl.isdigit():
                want_lvl = ""
        else:
            want_param, want_lvl, want_lt = tok, "", "sfc"
        hit = None
        for ent in entries:
            if ent["param"] != want_param:
                continue
            if want_lt and ent["levtype"] != want_lt:
                continue
            if want_lvl and ent["levelist"] != want_lvl:
                continue
            hit = ent
            break
        if hit is None:
            raise ValueError(f"ECMWF .index has no message matching {raw!r}")
        if hit["offset"] not in seen_offsets:
            seen_offsets.add(hit["offset"])
            lbl = f"{hit['param']}:{hit['levelist']}" if hit["levelist"] else hit["param"]
            ranges.append((hit["offset"], hit["end"], lbl))
    return ranges


def fetch_grib2_byte_ranges(
    grib_url: str,
    ranges: Sequence[Tuple[int, Optional[int], str]],
    *,
    max_total_bytes: int = 64 * 1024 * 1024,
) -> Tuple[bytes, str]:
    """Download selected GRIB2 messages using verified HTTP Byte-Range requests."""
    parsed = urllib.parse.urlsplit(grib_url)
    if parsed.scheme != "https" or parsed.hostname not in NWP_GRIB2_ALLOWED_HOSTS:
        raise ValueError(f"Refusing untrusted GRIB2 host: {parsed.hostname!r}")
    if not ranges:
        raise ValueError("No GRIB2 byte ranges selected")
    chunks: List[bytes] = []
    total = 0
    for start, end, label in ranges:
        if type(start) is not int or start < 0:
            raise ValueError(f"Invalid GRIB2 byte offset for {label}: {start!r}")
        if end is not None:
            if type(end) is not int or end < start:
                raise ValueError(f"Invalid GRIB2 byte end for {label}: {end!r}")
            chunk_cap = min(32 * 1024 * 1024, end - start + 1)
            hdr = {"Range": f"bytes={start}-{end}"}
        else:
            chunk_cap = min(32 * 1024 * 1024, max_total_bytes - total)
            hdr = {"Range": f"bytes={start}-"}
        if total + chunk_cap > max_total_bytes:
            raise ValueError(f"Requested GRIB2 selection exceeds {max_total_bytes} byte safety cap")
        raw, _ = http_fetch_bytes(grib_url, headers=hdr, max_bytes=chunk_cap)
        if len(raw) < 20 or not raw.startswith(b"GRIB") or not raw.endswith(b"7777"):
            raise ValueError(f"Byte-range slice for {label} is not a valid GRIB2 message")
        chunks.append(raw)
        total += len(raw)
    payload = b"".join(chunks)
    return payload, hashlib.sha256(payload).hexdigest()


@register_adapter
class NoaaGfsGrib2Adapter(DatasetAdapter):
    name = "noaa-gfs-grib2"
    category = "Operational NWP"
    summary = "NOAA GFS 0.25-1.0 deg operational GRIB2 via .idx HTTP Byte-Range (zero API key)"
    homepage = "https://registry.opendata.aws/noaa-gfs-bdp-pds/"
    scale_note = "Downloads only requested variables (~200-900 KB/field) instead of full 500 MB GFS files"
    example_cmd = (
        "python tools/swirltran_fetch.py fetch noaa-gfs-grib2 "
        "--vars 10u,10v,tcdc,2t --step 0 --out data/gfs_atmo.grib2"
    )

    def fetch(self, out_path: Path, args: argparse.Namespace) -> str:
        ymd, hh = resolve_nwp_cycle(getattr(args, "cycle", "latest"), lag_hours=5)
        step = int(getattr(args, "step", 0) or 0)
        if not 0 <= step <= 240:
            raise ValueError(f"GFS --step must be in 0..240 (got {step})")
        res = (getattr(args, "res", "0p25") or "0p25").strip().lower()
        if res not in ("0p25", "0p50", "1p00"):
            raise ValueError(f"GFS --res must be 0p25, 0p50, or 1p00 (got {res!r})")
        var_raw = getattr(args, "vars", "") or "10u,10v,tcdc,2t"
        var_specs = [v.strip() for v in var_raw.split(",") if v.strip()]
        base = f"https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{ymd}/{hh}/atmos/gfs.t{hh}z.pgrb2.{res}.f{step:03d}"
        idx_raw, _ = http_fetch_bytes(base + ".idx", max_bytes=4 * 1024 * 1024)
        entries = parse_noaa_gfs_idx(idx_raw.decode("utf-8", errors="replace"))
        ranges = match_gfs_vars(entries, var_specs)
        payload, sha = fetch_grib2_byte_ranges(base, ranges)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload)
        labels = ",".join(r[2] for r in ranges)
        return f"NOAA GFS {res} {ymd}/{hh}Z f{step:03d} [{labels}] -> {out_path} ({len(payload)} bytes, sha256={sha[:12]})"


@register_adapter
class NoaaHrrrGrib2Adapter(DatasetAdapter):
    name = "noaa-hrrr-grib2"
    category = "Operational NWP"
    summary = "NOAA HRRR 3 km CONUS Lambert Conformal GRIB2 via .idx Byte-Range (zero API key)"
    homepage = "https://registry.opendata.aws/noaa-hrrr-pds/"
    scale_note = "Downloads only requested 3 km CONUS fields (~0.5-2 MB) instead of full 140 MB wrfsfcf files"
    example_cmd = (
        "python tools/swirltran_fetch.py fetch noaa-hrrr-grib2 "
        "--vars refc,2t,10u,10v --step 0 --out data/hrrr_conus.grib2"
    )

    def fetch(self, out_path: Path, args: argparse.Namespace) -> str:
        ymd, hh = resolve_nwp_cycle(getattr(args, "cycle", "latest"), lag_hours=2, hourly=True)
        step = int(getattr(args, "step", 0) or 0)
        if not 0 <= step <= 48:
            raise ValueError(f"HRRR --step must be in 0..48 (got {step})")
        var_raw = getattr(args, "vars", "") or "refc,2t,10u,10v"
        var_specs = [v.strip() for v in var_raw.split(",") if v.strip()]
        base = (
            f"https://noaa-hrrr-bdp-pds.s3.amazonaws.com/hrrr.{ymd}/conus/"
            f"hrrr.t{hh}z.wrfsfcf{step:02d}.grib2"
        )
        idx_raw, _ = http_fetch_bytes(base + ".idx", max_bytes=4 * 1024 * 1024)
        entries = parse_noaa_gfs_idx(idx_raw.decode("utf-8", errors="replace"))
        ranges = match_gfs_vars(entries, var_specs)
        payload, sha = fetch_grib2_byte_ranges(base, ranges)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload)
        labels = ",".join(r[2] for r in ranges)
        return (
            f"NOAA HRRR 3km CONUS {ymd}/{hh}Z f{step:02d} [{labels}] -> "
            f"{out_path} ({len(payload)} bytes, sha256={sha[:12]})"
        )


@register_adapter
class EcmwfIfsGrib2Adapter(DatasetAdapter):
    name = "ecmwf-ifs-grib2"
    category = "Operational NWP"
    summary = "ECMWF IFS 0.25 deg operational CCSDS GRIB2 via .index Byte-Range (zero API key)"
    homepage = "https://www.ecmwf.int/en/forecasts/datasets/open-data"
    scale_note = "Streams selected CCSDS messages directly into pure-Fortran swirltran earth / diff / verify"
    example_cmd = (
        "python tools/swirltran_fetch.py fetch ecmwf-ifs-grib2 "
        "--vars 10u,10v,2t,msl --step 0 --out data/ifs_atmo.grib2"
    )
    model_slug = "ifs"

    def fetch(self, out_path: Path, args: argparse.Namespace) -> str:
        ymd, hh = resolve_nwp_cycle(getattr(args, "cycle", "latest"), lag_hours=8)
        step = int(getattr(args, "step", 0) or 0)
        if not 0 <= step <= 240 or step % 3 != 0:
            raise ValueError(f"ECMWF --step must be a multiple of 3 in 0..240 (got {step})")
        var_raw = getattr(args, "vars", "") or "10u,10v,2t,msl"
        var_specs = [v.strip() for v in var_raw.split(",") if v.strip()]
        base = (
            f"https://data.ecmwf.int/forecasts/{ymd}/{hh}z/{self.model_slug}/0p25/oper/"
            f"{ymd}{hh}0000-{step}h-oper-fc"
        )
        idx_raw, _ = http_fetch_bytes(base + ".index", max_bytes=4 * 1024 * 1024)
        entries = parse_ecmwf_index(idx_raw.decode("utf-8", errors="replace"))
        ranges = match_ecmwf_vars(entries, var_specs)
        payload, sha = fetch_grib2_byte_ranges(base + ".grib2", ranges)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_bytes(payload)
        labels = ",".join(r[2] for r in ranges)
        return (
            f"ECMWF {self.model_slug.upper()} 0p25 {ymd}/{hh}Z +{step}h [{labels}] -> "
            f"{out_path} ({len(payload)} bytes, sha256={sha[:12]})"
        )


@register_adapter
class EcmwfAifsGrib2Adapter(EcmwfIfsGrib2Adapter):
    name = "ecmwf-aifs-grib2"
    category = "AI Weather NWP"
    summary = "ECMWF AIFS-Single 0.25 deg AI-weather CCSDS GRIB2 via .index Byte-Range (zero API key)"
    homepage = "https://www.ecmwf.int/en/forecasts/datasets/open-data"
    scale_note = "Compare operational AI weather (AIFS) vs physics NWP (IFS / GFS) directly in swirltran"
    example_cmd = (
        "python tools/swirltran_fetch.py fetch ecmwf-aifs-grib2 "
        "--vars 10u,10v,2t,msl --step 6 --out data/aifs_atmo.grib2"
    )
    model_slug = "aifs-single"


def load_plugin_adapter(plugin_path: Path) -> Callable[[Path, Path, argparse.Namespace], str]:
    """Load a user-supplied Python adapter file defining convert(src, out_dir, args) -> str."""
    spec = importlib.util.spec_from_file_location("swirltran_user_adapter", plugin_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load adapter plugin: {plugin_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    fn = getattr(mod, "convert", None)
    if not callable(fn):
        raise RuntimeError(f"Plugin {plugin_path} must define callable convert(src, out_dir, args)")
    return fn


def cmd_list() -> int:
    print("swirltran Extensible Dataset Adapter Hub (zero-network pure-Fortran core)")
    print("-" * 78)
    print(f"{'ADAPTER':<16s} {'CATEGORY':<20s} DESCRIPTION")
    print("-" * 78)
    for name, ad in ADAPTERS.items():
        print(f"{name:<16s} {ad.category:<20s} {ad.summary}")
    print("-" * 78)
    print("Tip: Drop any .npy, .csv, .asc, SWRLPK01 pack, HURDAT2, NDBC, or SWPC file")
    print("     straight into `swirltran open <path>` with zero Python required.")
    print("Custom sources: pass `--adapter-file my_source.py` to plug in any home sensor or API.")
    return 0


def cmd_info(name: str) -> int:
    if name not in ADAPTERS:
        print(f"Unknown adapter: {name}. Run `list` to see available adapters.", file=sys.stderr)
        return 2
    ad = ADAPTERS[name]
    print(f"Adapter:     {ad.name} ({ad.category})")
    print(f"Summary:     {ad.summary}")
    print(f"Homepage:    {ad.homepage}")
    print(f"Scale note:  {ad.scale_note}")
    print(f"Example:     {ad.example_cmd}")
    return 0


# Curated public NOAA NDBC ocean buoys for zero-API-key regional / proximity discovery.
NDBC_BUOY_CATALOG: List[Tuple[str, str, float, float, str]] = [
    ("46041", "Cape Elizabeth, WA (Pacific NW)", 47.353, -124.731, "pacific washington seattle swell"),
    ("46029", "Columbia River Bar, OR", 46.163, -124.487, "pacific oregon swell"),
    ("46026", "San Francisco, CA", 37.755, -122.839, "pacific california bay"),
    ("46086", "San Clemente Basin, CA", 32.499, -118.052, "pacific california socal"),
    ("46001", "Gulf of Alaska (SW of Kodiak)", 56.304, -148.018, "pacific alaska storm"),
    ("51001", "NW Hawaii (Kauai)", 24.475, -162.030, "pacific hawaii tropical"),
    ("41002", "South Hatteras, NC (Gulf Stream)", 31.759, -74.936, "atlantic gulf stream hurricane"),
    ("41010", "Canaveral East, FL", 28.878, -78.485, "atlantic florida hurricane"),
    ("42001", "Mid-Gulf of Mexico", 25.926, -89.662, "gulf mexico hurricane"),
    ("42040", "Luke Offshore Platform, LA", 29.207, -88.237, "gulf louisiana hurricane"),
    ("44013", "Boston 16 NM East, MA", 42.346, -70.651, "atlantic boston noreaster"),
    ("44025", "Long Island 30 NM South, NY", 40.251, -73.164, "atlantic new york"),
    ("45007", "South Lake Michigan", 42.674, -87.026, "great lakes michigan"),
]

REGION_PRESETS: Dict[str, Tuple[float, float, float, float, str]] = {
    "us": (24.0, 50.0, -126.0, -66.0, "CONUS Atmosphere"),
    "pnw": (41.0, 52.0, -130.0, -114.0, "Pacific Northwest Atmosphere"),
    "europe": (35.0, 65.0, -12.0, 32.0, "Europe Atmosphere"),
    "pacific": (10.0, 60.0, 130.0, 235.0, "North Pacific Atmosphere"),
    "north-atlantic": (15.0, 62.0, -82.0, -5.0, "North Atlantic Atmosphere"),
    "japan": (26.0, 48.0, 124.0, 150.0, "Japan & NW Pacific Atmosphere"),
}


def haversine_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    r = 6371.0
    p1, p2 = math.radians(lat1), math.radians(lat2)
    dp = math.radians(lat2 - lat1)
    dl = math.radians(lon2 - lon1)
    a = math.sin(dp * 0.5) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl * 0.5) ** 2
    return 2.0 * r * math.asin(min(1.0, math.sqrt(max(0.0, a))))


def scan_local_datasets(root: Path) -> List[Dict[str, Any]]:
    """Inventory local SWRLPK01 packs, .nc, .vtk, .npy, .csv/.tsv, .asc, and NOAA .txt files."""
    items: List[Dict[str, Any]] = []
    if not root.exists():
        return items
    seen_packs: set[Path] = set()
    for dirpath, dirnames, filenames in os.walk(root):
        dp = Path(dirpath)
        if "scene.nml" in filenames and "fields.bin" in filenames:
            seen_packs.add(dp)
            sz = (dp / "fields.bin").stat().st_size
            items.append({
                "path": str(dp).replace("\\", "/"),
                "format": "swrlpk01",
                "bytes": sz,
                "cmd": f"swirltran explore {str(dp).replace(chr(92), '/')}",
            })
            dirnames[:] = []
            continue
        for fn in sorted(filenames):
            fp = dp / fn
            ext = fp.suffix.lower()
            fmt = ""
            if ext in (".nc", ".cdf"):
                fmt = "netcdf3"
            elif ext in (".grib2", ".grb2", ".grib"):
                fmt = "grib2"
            elif ext == ".vtk":
                fmt = "vtk"
            elif ext == ".npy":
                fmt = "npy"
            elif ext in (".csv", ".tsv"):
                fmt = "csv"
            elif ext == ".asc":
                fmt = "asc"
            elif ext == ".txt" and any(k in fn.lower() for k in ("hurdat", "ndbc", "swpc", "geomag")):
                fmt = "noaa_txt"
            if fmt:
                rel = str(fp).replace("\\", "/")
                items.append({
                    "path": rel,
                    "format": fmt,
                    "bytes": fp.stat().st_size,
                    "cmd": f"swirltran {'open' if fmt == 'noaa_txt' else 'explore'} {rel}",
                })
    items.sort(key=lambda d: (d["format"], d["path"]))
    return items


def cmd_scan(target_dir: str, as_json: bool) -> int:
    root = Path(target_dir)
    if not root.exists():
        print(f"Directory not found: {root}", file=sys.stderr)
        return 2
    items = scan_local_datasets(root)
    if as_json:
        print(json.dumps({"root": str(root).replace("\\", "/"), "count": len(items), "datasets": items}))
        return 0
    print(f"swirltran Local Dataset Inventory: {root} ({len(items)} items)")
    print("-" * 78)
    print(f"{'FORMAT':<10s} {'SIZE':>10s}  {'PATH':<34s} NEXT COMMAND")
    print("-" * 78)
    for it in items:
        kb = f"{it['bytes'] / 1024.0:8.1f}KB" if it["bytes"] >= 1024 else f"{it['bytes']:9d}B"
        print(f"{it['format']:<10s} {kb:>10s}  {it['path']:<34s} {it['cmd']}")
    print("-" * 78)
    return 0


def cmd_search(query: str, source: str, near: str, limit: int, as_json: bool) -> int:
    q = query.strip()
    ql = q.lower()
    src = source.lower().strip()
    lim = max(1, min(25, limit))
    out: Dict[str, Any] = {"query": q, "source": src, "catalog": [], "places": [], "hf": [], "noaa": []}

    if src in ("all", "catalog"):
        for name, ad in ADAPTERS.items():
            hay = f"{name} {ad.category} {ad.summary} {ad.scale_note}".lower()
            if not ql or all(tok in hay for tok in ql.split()):
                out["catalog"].append({
                    "adapter": name,
                    "category": ad.category,
                    "summary": ad.summary,
                    "example": ad.example_cmd,
                })

    if src in ("all", "noaa"):
        near_ll: Optional[Tuple[float, float]] = None
        if near:
            parts = [p.strip() for p in near.split(",")]
            if len(parts) != 2:
                print("--near must be LAT,LON (e.g. 47.6,-122.3)", file=sys.stderr)
                return 2
            near_ll = (float(parts[0]), float(parts[1]))
        scored: List[Tuple[float, Tuple[str, str, float, float, str]]] = []
        for row in NDBC_BUOY_CATALOG:
            sid, desc, lat, lon, tags = row
            hay = f"{sid} {desc} {tags}".lower()
            if near_ll is not None:
                dist = haversine_km(near_ll[0], near_ll[1], lat, lon)
                scored.append((dist, row))
            elif not ql or any(tok in hay for tok in ql.split()):
                scored.append((0.0, row))
        scored.sort(key=lambda t: t[0])
        for dist, (sid, desc, lat, lon, _) in scored[:lim]:
            rec = {
                "station": sid,
                "name": desc,
                "lat": lat,
                "lon": lon,
                "cmd": f"python tools/swirltran_fetch.py fetch noaa-ndbc --station {sid} --out data/buoy_{sid}.txt",
            }
            if near_ll is not None:
                rec["dist_km"] = round(dist, 1)
            out["noaa"].append(rec)

    if src in ("all", "place") and q:
        url = "https://geocoding-api.open-meteo.com/v1/search?" + urllib.parse.urlencode(
            {"name": q, "count": str(lim), "language": "en", "format": "json"}
        )
        try:
            raw, _ = http_fetch_bytes(url, max_bytes=1024 * 1024)
            doc = json.loads(raw)
            for item in (doc.get("results") or [])[:lim]:
                lat_f = float(item.get("latitude", 0.0))
                lon_f = float(item.get("longitude", 0.0))
                slug = "".join(ch if ch.isalnum() else "_" for ch in str(item.get("name", "region")).lower()).strip("_")
                out["places"].append({
                    "name": str(item.get("name", "")),
                    "admin1": str(item.get("admin1", "")),
                    "country": str(item.get("country", "")),
                    "lat": round(lat_f, 4),
                    "lon": round(lon_f, 4),
                    "elevation_m": item.get("elevation"),
                    "cmd": f"python tools/swirltran_fetch.py latest --region {lat_f:.2f},{lon_f:.2f} --out data/{slug or 'region'}_wx",
                })
        except (ValueError, OSError, urllib.error.URLError) as exc:
            out["place_error"] = str(exc)

    if src in ("all", "hf") and q:
        url = "https://huggingface.co/api/datasets?" + urllib.parse.urlencode(
            {"search": q, "limit": str(lim), "sort": "downloads", "direction": "-1"}
        )
        try:
            raw, _ = http_fetch_bytes(url, max_bytes=2 * 1024 * 1024)
            docs = json.loads(raw)
            if isinstance(docs, list):
                for d in docs[:lim]:
                    if not isinstance(d, dict) or not d.get("id"):
                        continue
                    rid = str(d["id"])
                    out["hf"].append({
                        "repo": rid,
                        "downloads": int(d.get("downloads") or 0),
                        "likes": int(d.get("likes") or 0),
                        "cmd": f"python tools/swirltran_fetch.py fetch hf-generic --repo {rid} --file <path.npy> --out data/hf_pack",
                    })
        except (ValueError, OSError, urllib.error.URLError) as exc:
            out["hf_error"] = str(exc)

    if as_json:
        print(json.dumps(out))
        return 0

    print(f"swirltran Discovery Search: '{q}' (source={src})")
    print("=" * 78)
    if out["catalog"]:
        print("Built-in Adapters:")
        for c in out["catalog"]:
            print(f"  {c['adapter']:<18s} {c['summary']}")
            print(f"    -> {c['example']}")
    if out["places"]:
        print("Places (Open-Meteo Geocoding, zero API key):")
        for p in out["places"]:
            loc = ", ".join(x for x in (p["name"], p["admin1"], p["country"]) if x)
            print(f"  {loc:<36s} ({p['lat']:+.3f}N, {p['lon']:+.3f}E)")
            print(f"    -> {p['cmd']}")
    if out["noaa"]:
        print("NOAA NDBC Ocean Buoys:")
        for b in out["noaa"]:
            dn = f" [{b['dist_km']} km]" if "dist_km" in b else ""
            print(f"  #{b['station']} {b['name']}{dn} ({b['lat']:+.2f}N, {b['lon']:+.2f}E)")
            print(f"    -> {b['cmd']}")
    if out["hf"]:
        print("Hugging Face Datasets:")
        for h in out["hf"]:
            print(f"  {h['repo']:<44s} downloads={h['downloads']} likes={h['likes']}")
            print(f"    -> {h['cmd']}")
    if not (out["catalog"] or out["places"] or out["noaa"] or out["hf"]):
        print("No matches found. Try broader keywords or `--source catalog|place|hf|noaa`.")
    print("=" * 78)
    return 0


def fetch_open_meteo_region(
    out_dir: Path,
    lat_min: float,
    lat_max: float,
    lon_min: float,
    lon_max: float,
    title: str,
    nx: int = 16,
    ny: int = 12,
    hours: int = 0,
) -> str:
    """Fetch a live regional Open-Meteo atmosphere pack (u, v, clouds, temp, mslp) on any bbox."""
    if out_dir.exists() or out_dir.is_symlink():
        raise ValueError("Choose a new output directory for latest weather")
    if hours != 0 and not (2 <= hours <= 48):
        raise ValueError("--hours must be 0 (current) or in 2..48")
    dlon = (lon_max - lon_min) / nx
    dlat = (lat_max - lat_min) / ny
    lons = [lon_min + (i + 0.5) * dlon for i in range(nx)]
    lats = [lat_max - (j + 0.5) * dlat for j in range(ny)]
    nt = hours if hours >= 2 else 1
    u_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
    v_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
    c_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
    t_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
    p_slabs = [[NODATA] * (nx * ny) for _ in range(nt)]
    valid_times: List[str] = []
    digest = hashlib.sha256()
    endpoint = OpenMeteoEarthAdapter.endpoint
    vars_str = "wind_speed_10m,wind_direction_10m,cloud_cover,temperature_2m,pressure_msl"
    rows_per_batch = max(1, min(4, 64 // max(1, nx)))

    for b0 in range(0, ny, rows_per_batch):
        if b0 > 0:
            time.sleep(0.35)
        batch_rows = range(b0, min(ny, b0 + rows_per_batch))
        q_lats: List[str] = []
        q_lons: List[str] = []
        coords: List[Tuple[int, int]] = []
        for j in batch_rows:
            for i, lon in enumerate(lons):
                lon_w = ((lon + 180.0) % 360.0) - 180.0
                q_lats.append(f"{lats[j]:.3f}")
                q_lons.append(f"{lon_w:.3f}")
                coords.append((i, j))
        query: Dict[str, Any] = {
            "latitude": ",".join(q_lats),
            "longitude": ",".join(q_lons),
            "wind_speed_unit": "ms",
            "timezone": "GMT",
        }
        if hours >= 2:
            query["hourly"] = vars_str
            query["forecast_hours"] = str(nt)
        else:
            query["current"] = vars_str
        url = f"{endpoint}?{urllib.parse.urlencode(query, safe=',')}"
        raw, _ = http_fetch_bytes(url, max_bytes=8 * 1024 * 1024)
        digest.update(raw)
        items = json.loads(raw)
        if not isinstance(items, list) or len(items) != len(coords):
            raise ValueError(f"Expected {len(coords)} regional Open-Meteo records")
        for (i, j), rec in zip(coords, items):
            row_s2n = ny - 1 - j
            idx = row_s2n * nx + i
            if hours >= 2:
                hr = rec.get("hourly")
                if not isinstance(hr, dict) or not isinstance(hr.get("time"), list):
                    continue
                times = [datetime.strptime(s, "%Y-%m-%dT%H:%M").strftime("%Y-%m-%dT%H:%M:00Z") for s in hr["time"][:nt]]
                if not valid_times:
                    valid_times = times
                ws_a = hr.get("wind_speed_10m") or []
                wd_a = hr.get("wind_direction_10m") or []
                cc_a = hr.get("cloud_cover") or []
                tc_a = hr.get("temperature_2m") or []
                pm_a = hr.get("pressure_msl") or []
                for t in range(min(nt, len(times))):
                    ws = ws_a[t] if t < len(ws_a) else None
                    wd = wd_a[t] if t < len(wd_a) else None
                    cc = cc_a[t] if t < len(cc_a) else None
                    tc = tc_a[t] if t < len(tc_a) else None
                    pm = pm_a[t] if t < len(pm_a) else None
                    if type(ws) in (float, int) and type(wd) in (float, int) and math.isfinite(ws) and math.isfinite(wd):
                        rad = math.radians(float(wd))
                        u_slabs[t][idx] = -float(ws) * math.sin(rad)
                        v_slabs[t][idx] = -float(ws) * math.cos(rad)
                    if type(cc) in (float, int) and math.isfinite(cc):
                        c_slabs[t][idx] = max(0.0, min(1.0, float(cc) * 0.01))
                    if type(tc) in (float, int) and math.isfinite(tc):
                        t_slabs[t][idx] = float(tc)
                    if type(pm) in (float, int) and math.isfinite(pm):
                        p_slabs[t][idx] = float(pm)
            else:
                cur = rec.get("current")
                if not isinstance(cur, dict) or not isinstance(cur.get("time"), str):
                    continue
                stamp = datetime.strptime(cur["time"], "%Y-%m-%dT%H:%M").strftime("%Y-%m-%dT%H:%M:00Z")
                if not valid_times:
                    valid_times = [stamp]
                ws, wd = cur.get("wind_speed_10m"), cur.get("wind_direction_10m")
                cc, tc, pm = cur.get("cloud_cover"), cur.get("temperature_2m"), cur.get("pressure_msl")
                if type(ws) in (float, int) and type(wd) in (float, int) and math.isfinite(ws) and math.isfinite(wd):
                    rad = math.radians(float(wd))
                    u_slabs[0][idx] = -float(ws) * math.sin(rad)
                    v_slabs[0][idx] = -float(ws) * math.cos(rad)
                if type(cc) in (float, int) and math.isfinite(cc):
                    c_slabs[0][idx] = max(0.0, min(1.0, float(cc) * 0.01))
                if type(tc) in (float, int) and math.isfinite(tc):
                    t_slabs[0][idx] = float(tc)
                if type(pm) in (float, int) and math.isfinite(pm):
                    p_slabs[0][idx] = float(pm)
    if len(valid_times) != nt or u_slabs[0].count(NODATA) == len(u_slabs[0]):
        raise ValueError("Regional Open-Meteo snapshot returned no valid coverage")
    all_slabs: List[List[float]] = []
    for t in range(nt):
        all_slabs.extend([u_slabs[t], v_slabs[t], c_slabs[t], t_slabs[t], p_slabs[t]])
    retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    out_dir.parent.mkdir(parents=True, exist_ok=True)
    mid_cos = max(0.2, math.cos(math.radians(0.5 * (lat_min + lat_max))))
    with tempfile.TemporaryDirectory(dir=out_dir.parent) as tmp:
        stage = Path(tmp) / "regional"
        ck = write_swrlpk01_pack(
            stage, nx=nx, ny=ny, nt=nt,
            field_names=["u_ms", "v_ms", "clouds", "temp_c", "mslp_hpa"],
            field_units=["m/s", "m/s", "1", "C", "hPa"],
            slabs_col_major=all_slabs,
            scene_id="open_meteo_region", scene_kind="model",
            title=title if nt == 1 else f"{title} ({nt}h)",
            source_desc=f"Open-Meteo regional atmosphere retrieved {retrieved}",
            product_id="Open-Meteo Regional", source_url=endpoint,
            archive_sha256=digest.hexdigest(),
            archive_object=f"Regional {nx}x{ny}x{nt} bbox=[{lat_min:.2f},{lat_max:.2f},{lon_min:.2f},{lon_max:.2f}]",
            source_geometry=f"{nx}x{ny} WGS84 regional cell centers, south to north",
            missingness_policy="NODATA for absent cells",
            redistribution="Open-Meteo CC BY 4.0, see provider terms",
            valid_times=valid_times,
            bbox=(lon_min, lon_max, lat_min, lat_max),
            dx_m=111194.93 * dlon * mid_cos, dy_m=111194.93 * dlat,
            dt_s=3600 if nt > 1 else 900,
        )
        stage.rename(out_dir)
    return f"Regional live weather ({title}, {nx}x{ny}x{nt}) valid {valid_times[0]} -> {out_dir} (checksum=0x{ck})"


def cmd_latest(args: argparse.Namespace) -> int:
    out_dir = Path(args.out)
    reg = (args.region or "global").strip().lower()
    if reg == "global":
        msg = ADAPTERS["open-meteo-earth"].fetch(out_dir, args)
        print(msg)
        ev_note = ""
        if getattr(args, "with_events", False):
            ev_path = out_dir / "earth_events.nml"
            try:
                ev_msg = ADAPTERS["usgs-quakes"].fetch(ev_path, args)
                print(ev_msg)
                ev_note = f" --events {str(ev_path).replace(chr(92), '/')}"
            except (ValueError, OSError, RuntimeError) as exc:
                print(f"Note: skipped live events ({exc})", file=sys.stderr)
        p_s = str(out_dir).replace("\\", "/")
        print(f"Next: swirltran earth {p_s}{ev_note}")
        print(f"      swirltran explore {p_s} --derived speed")
        print(f"      swirltran find {p_s} --derived speed --top 5")
        return 0
    if reg in REGION_PRESETS:
        lat0, lat1, lon0, lon1, title = REGION_PRESETS[reg]
    elif "," in reg:
        parts = [p.strip() for p in reg.split(",")]
        if len(parts) != 2:
            print("--region LAT,LON requires two numbers", file=sys.stderr)
            return 2
        clat, clon = float(parts[0]), float(parts[1])
        half = max(2.0, min(45.0, float(getattr(args, "span_deg", 16.0) or 16.0) * 0.5))
        lat0, lat1 = max(-85.0, clat - half), min(85.0, clat + half)
        lon0, lon1 = max(-180.0, clon - half), min(180.0, clon + half)
        title = f"Regional Weather ({clat:+.2f}N, {clon:+.2f}E)"
    else:
        print(f"Unknown --region '{args.region}'. Use global, us, pnw, europe, pacific, north-atlantic, japan, or LAT,LON", file=sys.stderr)
        return 2
    msg = fetch_open_meteo_region(
        out_dir, lat0, lat1, lon0, lon1, title,
        nx=16, ny=12, hours=int(getattr(args, "hours", 0) or 0),
    )
    print(msg)
    p_s = str(out_dir).replace("\\", "/")
    print(f"Next: swirltran explore {p_s}")
    print(f"      swirltran find {p_s} --derived speed --top 5")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="swirltran_fetch.py",
        description="Extensible scientific dataset & Hugging Face adapter hub for swirltran",
    )
    sub = p.add_subparsers(dest="cmd", required=True)
    sub.add_parser("list", help="List built-in dataset adapters")

    pi = sub.add_parser("info", help="Show details and example command for one adapter")
    pi.add_argument("adapter", help="Adapter name (e.g. hf-the-well, weatherbench2, local)")

    pc = sub.add_parser("convert", help="Convert a local file/slice into a SWRLPK01 scene pack")
    pc.add_argument("src", help="Source file (.npy, .npz, .csv, .tsv, .h5, .hdf5, .nc, .zarr)")
    pc.add_argument("--out", required=True, help="Output SWRLPK01 pack directory")
    pc.add_argument("--adapter", default="local", help="Built-in adapter name (default: local)")
    pc.add_argument("--adapter-file", default="", help="Custom Python plugin file defining convert()")
    pc.add_argument("--field", default="", help="Dataset field/variable name hint")
    pc.add_argument("--units", default="1", help="Physical units label (default: 1)")
    pc.add_argument("--sample", type=int, default=0, help="Trajectory sample index for batched HDF5")
    pc.add_argument("--level", type=int, default=1, help="1-based vertical level index for 4D NetCDF/Zarr (default: 1)")
    pc.add_argument("--max-frames", type=int, default=24, help="Max time frames to extract (default: 24)")

    pf = sub.add_parser("fetch", help="Fetch a verified public dataset slice (HF Hub or NOAA)")
    pf.add_argument("adapter", help="Adapter name (hf-generic, noaa-ndbc, noaa-swpc, noaa-hurdat2, open-meteo-global)")
    pf.add_argument("--out", required=True, help="Output file or SWRLPK01 pack directory")
    pf.add_argument("--repo", default="", help="Hugging Face dataset repo (org/name)")
    pf.add_argument("--file", default="", help="File path inside Hugging Face repo")
    pf.add_argument("--revision", default="main", help="Hugging Face git revision (default: main)")
    pf.add_argument("--station", default="46041", help="NOAA NDBC buoy station ID")
    pf.add_argument("--basin", default="atlantic", help="NOAA HURDAT2 basin (atlantic|pacific)")
    pf.add_argument("--grid", default="24x12", help="Global grid resolution for open-meteo-earth/marine (24x12|36x18|48x24)")
    pf.add_argument("--hours", type=int, default=0, help="Animated forecast hours for open-meteo-earth/marine (0=current, 2..48=loop)")
    pf.add_argument("--upper-air", action="store_true", help="Include 250 hPa and 850 hPa winds, MSLP, and 500 hPa height; 850 hPa is written to <out>_baroclinic")
    pf.add_argument("--feed", default="4.5_week", help="USGS earthquake feed (4.5_week|2.5_day|significant_month)")
    pf.add_argument("--min-mag", type=float, default=4.5, help="Minimum earthquake magnitude for usgs-quakes")
    pf.add_argument("--cycle", default="latest", help="NWP forecast cycle for GRIB2 adapters (latest or YYYYMMDD/HH)")
    pf.add_argument("--step", type=int, default=0, help="Forecast lead hour for GRIB2 adapters (e.g. 0, 6, 12, 24)")
    pf.add_argument("--res", default="0p25", help="NOAA GFS grid resolution (0p25|0p50|1p00)")
    pf.add_argument("--vars", default="", help="Comma-separated GRIB2 variables (e.g. 10u,10v,tcdc,2t or t850,gh500)")
    pf.add_argument("--field", default="", help="Field name hint for SWRLPK01 conversion")
    pf.add_argument("--units", default="1", help="Physical units label")
    pf.add_argument("--sample", type=int, default=0, help="Trajectory sample index")
    pf.add_argument("--max-frames", type=int, default=24, help="Max time frames to extract")

    ps = sub.add_parser("search", help="Search adapters, places (Open-Meteo), HF datasets, and NOAA buoys")
    ps.add_argument("query", nargs="?", default="", help="Search keywords or place name (e.g. 'Seattle', 'hurricane', 'turbulence')")
    ps.add_argument("--source", default="all", choices=["all", "catalog", "place", "hf", "noaa"], help="Search source (default: all)")
    ps.add_argument("--near", default="", help="Rank NOAA buoys near LAT,LON (e.g. 47.6,-122.3)")
    ps.add_argument("--limit", type=int, default=8, help="Max results per source (default: 8)")
    ps.add_argument("--json", action="store_true", help="Emit JSON search results")

    pl = sub.add_parser("latest", help="One-command latest live weather bundle (global or regional LAT,LON)")
    pl.add_argument("--out", required=True, help="New output directory for SWRLPK01 weather pack")
    pl.add_argument("--region", default="global", help="global | us | pnw | europe | pacific | north-atlantic | japan | LAT,LON")
    pl.add_argument("--span-deg", type=float, default=16.0, help="Box span in degrees when --region is LAT,LON (default: 16)")
    pl.add_argument("--grid", default="24x12", help="Global grid resolution (24x12|36x18|48x24)")
    pl.add_argument("--hours", type=int, default=0, help="Forecast hours (0=current, 2..48=animated loop)")
    pl.add_argument("--upper-air", action="store_true", help="Include 250 hPa and 850 hPa winds, MSLP, and 500 hPa height; 850 hPa is written to <out>_baroclinic")
    pl.add_argument("--with-events", action="store_true", help="Also bundle latest USGS earthquakes into earth_events.nml")
    pl.add_argument("--feed", default="4.5_week", help="USGS earthquake feed when --with-events is set")
    pl.add_argument("--min-mag", type=float, default=4.5, help="Minimum magnitude when --with-events is set")
    pl.add_argument("--max-frames", type=int, default=24, help="Max event markers")

    psc = sub.add_parser("scan", help="Inventory local scientific datasets (.nc, .vtk, .npy, .csv, .asc, SWRLPK01)")
    psc.add_argument("dir", nargs="?", default="scenarios", help="Directory to scan (default: scenarios)")
    psc.add_argument("--json", action="store_true", help="Emit JSON inventory")
    return p


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)
    if args.cmd == "list":
        return cmd_list()
    if args.cmd == "info":
        return cmd_info(args.adapter)
    if args.cmd == "search":
        return cmd_search(args.query, args.source, args.near, args.limit, args.json)
    if args.cmd == "scan":
        return cmd_scan(args.dir, args.json)
    if args.cmd == "latest":
        try:
            return cmd_latest(args)
        except (ValueError, OSError, RuntimeError) as exc:
            print(f"Latest weather fetch failed: {ascii(str(exc))}", file=sys.stderr)
            return 2
    if args.cmd == "convert":
        src = Path(args.src)
        out_dir = Path(args.out)
        if not src.exists():
            print(f"Error: source not found: {src}", file=sys.stderr)
            return 2
        if args.adapter_file:
            fn = load_plugin_adapter(Path(args.adapter_file))
            print(fn(src, out_dir, args))
            return 0
        if args.adapter not in ADAPTERS:
            print(f"Unknown adapter: {args.adapter}", file=sys.stderr)
            return 2
        try:
            print(ADAPTERS[args.adapter].convert(src, out_dir, args))
        except (ValueError, OSError, RuntimeError, SyntaxError, TypeError) as exc:
            print(f"Conversion failed: {ascii(str(exc))}", file=sys.stderr)
            return 2
        return 0
    if args.cmd == "fetch":
        if args.adapter not in ADAPTERS:
            print(f"Unknown adapter: {args.adapter}", file=sys.stderr)
            return 2
        try:
            print(ADAPTERS[args.adapter].fetch(Path(args.out), args))
        except (ValueError, OSError, RuntimeError) as exc:
            print(f"Fetch failed: {ascii(str(exc))}", file=sys.stderr)
            return 2
        return 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
