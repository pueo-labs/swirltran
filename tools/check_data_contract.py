#!/usr/bin/env python3
"""Offline end-to-end verification of the swirltran Data Lab --contract v1 flow (Issue #91).

Stdlib-only. Verifies across Linux, macOS, and Windows:
  - Read-only inspect -> stats -> diff without ANSI escapes or noisy backtraces.
  - Matched control passes scientifically (scientific_pass=True, exit 0).
  - Equal-sized grids with identical values but mismatched units or valid_utc are refused (exit 3).
  - Explicit --index-space override runs numerical diff while keeping scientific_pass=False.
  - Unknown metadata (CSV / standalone NetCDF-3) reports index_space_only distinct from disagreement.
  - Tolerance miss returns exit 4 distinct from read failure (exit 1) and usage/selection error (exit 2).
  - Source file hashes and protected destination files remain unchanged on refusal / no-clobber (exit 5).
  - Explicit --screenshot with spaces in path writes a valid PNG passing --verify-png.
  - NetCDF-3 info --contract v1 includes dims/vars inventory and honest unknown provenance.
  - stats --all-frames --contract v1 emits valid JSON Lines (framing="jsonl").
"""

from __future__ import annotations

import hashlib
import json
import platform
import shutil
import subprocess
import sys
import unittest
from pathlib import Path

EXE = ""
ROOT = Path("scenarios/compare_fixtures")


def sha256_path(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run_cli(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run([EXE, *args], capture_output=True, text=True, check=False)


class DataLabContractV1Test(unittest.TestCase):
    def setUp(self) -> None:
        self.work = Path(".agents/check_data_contract_tmp")
        if self.work.exists():
            shutil.rmtree(self.work)
        self.work.mkdir(parents=True, exist_ok=True)

    def tearDown(self) -> None:
        if self.work.exists():
            shutil.rmtree(self.work)

    def _run_json(self, *args: str) -> tuple[int, dict, str]:
        p = run_cli(*args)
        self.assertNotIn("\x1b", p.stdout, f"ANSI escape in stdout for {args}")
        self.assertNotIn("Backtrace", p.stderr, f"Noisy backtrace in stderr for {args}: {p.stderr}")
        obj = json.loads(p.stdout.strip())
        return p.returncode, obj, p.stderr

    def test_info_and_stats_framing(self) -> None:
        rc, info, _ = self._run_json("info", (ROOT / "model_a").as_posix(), "--contract", "v1")
        self.assertEqual(rc, 0)
        self.assertEqual(info["schema"], "swirltran.data.v1")
        self.assertEqual(info["framing"], "json")
        self.assertEqual(info["input"]["units"], "m/s")
        self.assertEqual(info["input"]["provenance_kind"], "modeled")
        self.assertEqual(info["input"]["valid_utc"], "2026-12-14T12:00:00Z")

        rc, st, _ = self._run_json("stats", (ROOT / "model_a").as_posix(), "--contract", "v1")
        self.assertEqual(rc, 0)
        self.assertEqual(st["framing"], "json")
        self.assertEqual(st["input"]["units"], "m/s")

        p = run_cli("stats", "scenarios/global_weather_sample", "--all-frames", "--contract", "v1")
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertNotIn("\x1b", p.stdout)
        lines = [ln for ln in p.stdout.splitlines() if ln.strip()]
        self.assertGreaterEqual(len(lines), 1)
        for ln in lines:
            row = json.loads(ln)
            self.assertEqual(row["schema"], "swirltran.data.v1")
            self.assertEqual(row["framing"], "jsonl")

    def test_matched_control_and_tolerance_miss(self) -> None:
        rc, d_ok, _ = self._run_json(
            "diff",
            (ROOT / "model_a").as_posix(),
            (ROOT / "obs_b_match").as_posix(),
            "--contract",
            "v1",
            "--tol",
            "0.05",
        )
        self.assertEqual(rc, 0)
        self.assertEqual(d_ok["comparability"], "comparable")
        self.assertTrue(d_ok["compute_ok"])
        self.assertTrue(d_ok["numerical_pass"])
        self.assertTrue(d_ok["scientific_pass"])
        self.assertEqual(d_ok["mismatches"], [])
        self.assertEqual(d_ok["unknown_axes"], [])

        rc, d_tol, err = self._run_json(
            "diff",
            (ROOT / "model_a").as_posix(),
            (ROOT / "obs_b_match").as_posix(),
            "--contract",
            "v1",
            "--tol",
            "1e-4",
        )
        self.assertEqual(rc, 4)
        self.assertEqual(d_tol["outcome"], "tolerance_exceeded")
        self.assertTrue(d_tol["compute_ok"])
        self.assertFalse(d_tol["numerical_pass"])
        self.assertFalse(d_tol["scientific_pass"])
        self.assertIn("tolerance exceeded", err)

    def test_mismatched_units_and_time_refused_and_hashes_unchanged(self) -> None:
        src_a = ROOT / "model_a" / "fields.bin"
        src_u = ROOT / "mismatch_units" / "fields.bin"
        src_t = ROOT / "mismatch_time" / "fields.bin"
        ha0, hu0, ht0 = sha256_path(src_a), sha256_path(src_u), sha256_path(src_t)

        prot = self.work / "untouched.png"
        prot.write_bytes(b"KEEP_ME")
        hp0 = sha256_path(prot)

        rc, du, erru = self._run_json(
            "diff",
            (ROOT / "model_a").as_posix(),
            (ROOT / "mismatch_units").as_posix(),
            "--contract",
            "v1",
            "--screenshot",
            prot.as_posix(),
        )
        self.assertEqual(rc, 3)
        self.assertEqual(du["comparability"], "incompatible")
        self.assertIn("units_mismatch", du["mismatches"])
        self.assertFalse(du["compute_ok"])
        self.assertFalse(du["scientific_pass"])
        self.assertFalse(du["artifact"]["produced"])
        self.assertIn("next:", erru)
        self.assertEqual(sha256_path(prot), hp0)

        rc, dt, _ = self._run_json(
            "diff",
            (ROOT / "model_a").as_posix(),
            (ROOT / "mismatch_time").as_posix(),
            "--contract",
            "v1",
        )
        self.assertEqual(rc, 3)
        self.assertEqual(dt["comparability"], "incompatible")
        self.assertIn("valid_time_mismatch", dt["mismatches"])
        self.assertFalse(dt["scientific_pass"])

        # Explicit --index-space override computes numeric diff but never grants scientific_pass
        rc, dov, _ = self._run_json(
            "diff",
            (ROOT / "model_a").as_posix(),
            (ROOT / "mismatch_units").as_posix(),
            "--contract",
            "v1",
            "--index-space",
        )
        self.assertEqual(rc, 0)
        self.assertEqual(dov["comparability"], "index_space_override")
        self.assertTrue(dov["compute_ok"])
        self.assertFalse(dov["scientific_pass"])
        self.assertIn("units_mismatch", dov["mismatches"])

        self.assertEqual(sha256_path(src_a), ha0)
        self.assertEqual(sha256_path(src_u), hu0)
        self.assertEqual(sha256_path(src_t), ht0)

    def test_unknown_metadata_distinct_from_disagreement(self) -> None:
        rc, d_unk, _ = self._run_json(
            "diff",
            (ROOT / "model_a").as_posix(),
            (ROOT / "unknown_meta.csv").as_posix(),
            "--contract",
            "v1",
        )
        self.assertEqual(rc, 0)
        self.assertEqual(d_unk["comparability"], "index_space_only")
        self.assertEqual(d_unk["caveat"], "index-space comparison only")
        self.assertEqual(d_unk["mismatches"], [])
        self.assertIn("units", d_unk["unknown_axes"])
        self.assertIn("valid_time", d_unk["unknown_axes"])
        self.assertFalse(d_unk["scientific_pass"])
        self.assertTrue(d_unk["numerical_pass"])

    def test_no_clobber_unwritable_space_path_and_verify_png(self) -> None:
        prot = self.work / "protected.png"
        prot.write_bytes(b"PROTECTED_BYTES")
        h0 = sha256_path(prot)
        rc, d_nc, err_nc = self._run_json(
            "diff",
            (ROOT / "model_a").as_posix(),
            (ROOT / "obs_b_match").as_posix(),
            "--contract",
            "v1",
            "--screenshot",
            prot.as_posix(),
        )
        self.assertEqual(rc, 5)
        self.assertTrue(d_nc["compute_ok"])
        self.assertTrue(d_nc["artifact"]["requested"])
        self.assertFalse(d_nc["artifact"]["produced"])
        self.assertIn("next:", err_nc)
        self.assertEqual(sha256_path(prot), h0)

        bad_dst = (self.work / "missing_dir" / "out.png").as_posix()
        rc, d_bad, _ = self._run_json(
            "diff",
            (ROOT / "model_a").as_posix(),
            (ROOT / "obs_b_match").as_posix(),
            "--contract",
            "v1",
            "--screenshot",
            bad_dst,
        )
        self.assertEqual(rc, 5)
        self.assertTrue(d_bad["compute_ok"])
        self.assertFalse(d_bad["artifact"]["produced"])

        sp_dir = self.work / "folder with spaces"
        sp_dir.mkdir()
        out_png = sp_dir / "diff result.png"
        rc, d_ok, _ = self._run_json(
            "diff",
            (ROOT / "model_a").as_posix(),
            (ROOT / "obs_b_match").as_posix(),
            "--contract",
            "v1",
            "--screenshot",
            out_png.as_posix(),
        )
        self.assertEqual(rc, 0)
        self.assertTrue(d_ok["artifact"]["produced"])
        self.assertTrue(out_png.exists())

        pv = run_cli("--verify-png", out_png.as_posix())
        self.assertEqual(pv.returncode, 0, pv.stderr)

        # --force allows explicit overwrite
        rc, d_f, _ = self._run_json(
            "diff",
            (ROOT / "model_a").as_posix(),
            (ROOT / "obs_b_match").as_posix(),
            "--contract",
            "v1",
            "--screenshot",
            prot.as_posix(),
            "--force",
        )
        self.assertEqual(rc, 0)
        self.assertTrue(d_f["artifact"]["produced"])
        self.assertNotEqual(sha256_path(prot), h0)
        self.assertEqual(run_cli("--verify-png", prot.as_posix()).returncode, 0)

    def test_netcdf_inventory_and_selection_errors(self) -> None:
        nc_path = (self.work / "exported.nc").as_posix()
        pe = run_cli("export", (ROOT / "model_a").as_posix(), "--format", "nc", "--out", nc_path)
        self.assertEqual(pe.returncode, 0, pe.stderr)

        # Export --contract v1 refuses clobbering existing file without --force
        pe2 = run_cli(
            "export", (ROOT / "model_a").as_posix(), "--format", "nc", "--out", nc_path, "--contract", "v1"
        )
        self.assertEqual(pe2.returncode, 5)

        rc, nc_info, _ = self._run_json("info", nc_path, "--contract", "v1")
        self.assertEqual(rc, 0)
        self.assertIn("netcdf", nc_info)
        self.assertGreaterEqual(len(nc_info["netcdf"]["dims"]), 2)
        self.assertGreaterEqual(len(nc_info["netcdf"]["vars"]), 1)
        self.assertEqual(nc_info["input"]["provenance_kind"], "unknown")

        # Invalid selection gives exit 2 with available fields and actionable recovery hint on stderr
        p_bad_f = run_cli("stats", (ROOT / "model_a").as_posix(), "--field", "2", "--contract", "v1")
        self.assertEqual(p_bad_f.returncode, 2)
        self.assertNotIn("Backtrace", p_bad_f.stderr)
        self.assertIn("wind_speed_10m", p_bad_f.stderr)
        self.assertIn("swirltran info", p_bad_f.stderr)

        # Malformed / missing input gives exit 1 (distinct from exit 4 tolerance miss)
        p_miss = run_cli("info", (self.work / "does_not_exist.nc").as_posix(), "--contract", "v1")
        self.assertEqual(p_miss.returncode, 1)

    def test_grib2_contract_and_geolab_workflows(self) -> None:
        grib = "scenarios/grib2_sample.grib2"
        rc, gi, _ = self._run_json("info", grib, "--contract", "v1")
        self.assertEqual(rc, 0)
        self.assertEqual(gi["schema"], "swirltran.data.v1")
        self.assertEqual(gi["input"]["format"], "grib2")
        self.assertTrue(gi["input"]["has_units"])
        self.assertEqual(gi["input"]["units"], "Pa")
        self.assertEqual(gi["input"]["coordinates"]["crs"], "wgs84-latlon")
        self.assertEqual(gi["input"]["valid_utc"], "2026-12-21T06:00:00Z")
        self.assertEqual(gi["grib2"]["message_count"], 6)

        rc, gt, _ = self._run_json("stats", grib, "--var", "TMP", "--contract", "v1")
        self.assertEqual(rc, 0)
        self.assertEqual(gt["input"]["units"], "K")

        rc, gs, _ = self._run_json("stats", grib, "--var", "UGRD", "--contract", "v1")
        self.assertEqual(rc, 0)
        self.assertEqual(gs["input"]["units"], "m/s")

        rc, gd, _ = self._run_json("diff", grib, grib, "--var", "TMP", "--contract", "v1")
        self.assertEqual(rc, 0)
        self.assertEqual(gd["comparability"], "comparable")
        self.assertTrue(gd["scientific_pass"])
        self.assertEqual(gd["mismatches"], [])

        # Universal geolab CLI commands accept GRIB2 directly (both text and --json).
        pv = run_cli("verify", grib, grib, "--var", "TMP")
        self.assertEqual(pv.returncode, 0, pv.stderr)
        self.assertIn("acc=  1.0000", pv.stdout)
        self.assertIn("rmse=  0.0000E+00", pv.stdout)

        rc, vj, _ = self._run_json("verify", grib, grib, "--var", "TMP", "--json")
        self.assertEqual(rc, 0)
        self.assertEqual(vj["command"], "verify")
        self.assertEqual(vj["field"], "TMP")
        self.assertAlmostEqual(vj["acc"], 1.0, places=5)
        self.assertAlmostEqual(vj["rmse"], 0.0, places=5)

        # Multi-lead verification (--all-frames) + dual-panel skill scorecard PNG (--figure)
        v_png = (self.work / "verify_skill.png").as_posix()
        rc, vj_all, _ = self._run_json(
            "verify", grib, grib, "--var", "TMP", "--all-frames", "--json", "--figure", v_png
        )
        self.assertEqual(rc, 0)
        self.assertEqual(vj_all["n_frames"], 1)
        self.assertEqual(len(vj_all["frames"]), 1)
        self.assertAlmostEqual(vj_all["mean_acc"], 1.0, places=5)
        self.assertEqual(run_cli("--verify-png", v_png).returncode, 0)

        pc = run_cli("clim", grib, "zonal", "--var", "TMP")
        self.assertEqual(pc.returncode, 0, pc.stderr)
        self.assertIn("clim zonal TMP", pc.stdout)

        rc, cj, _ = self._run_json("clim", grib, "zonal", "--var", "TMP", "--json")
        self.assertEqual(rc, 0)
        self.assertEqual(cj["command"], "clim")
        self.assertEqual(cj["mode"], "zonal")
        self.assertEqual(cj["field"], "TMP")
        self.assertEqual(cj["units"], "K")

        regrid_out = (self.work / "grib_regrid_pack").as_posix()
        rc, rj, _ = self._run_json(
            "regrid", grib, "--var", "TMP", "--shape", "16x8", "--method", "bilinear",
            "--out", regrid_out, "--json",
        )
        self.assertEqual(rc, 0)
        self.assertEqual(rj["command"], "regrid")
        self.assertEqual(rj["dst_nx"], 16)
        self.assertEqual(rj["dst_ny"], 8)
        rc, ri, _ = self._run_json("info", regrid_out, "--contract", "v1")
        self.assertEqual(rc, 0)
        self.assertEqual(ri["input"]["units"], "K")

        ens_out = (self.work / "grib_ens_pack").as_posix()
        rc, ej, _ = self._run_json("ensemble", grib, grib, "--var", "TMP", "--out", ens_out, "--json")
        self.assertEqual(rc, 0)
        self.assertEqual(ej["command"], "ensemble")
        self.assertEqual(ej["members"], 2)
        self.assertEqual(ej["units"], "K")
        rc, ei, _ = self._run_json("info", ens_out, "--contract", "v1")
        self.assertEqual(rc, 0)
        self.assertEqual(ei["input"]["units"], "K")

        # Multi-message GRIB2 (UGRD + VGRD + TMP) loads directly onto the 3D Earth globe.
        earth_png = (self.work / "earth_grib2.png").as_posix()
        pe = run_cli("earth", grib, "--headless", "--frames", "2", "--screenshot", earth_png)
        self.assertEqual(pe.returncode, 0, pe.stderr)
        self.assertEqual(run_cli("--verify-png", earth_png).returncode, 0)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("Usage: python3 -B tools/check_data_contract.py <path/to/swirltran>")
    EXE = sys.argv.pop(1)
    print(f"Testing Data Lab --contract v1 on {platform.system()} {platform.machine()} ({EXE})")
    unittest.main()
