"""Offline acceptance checks for Open-Meteo and the shared scene writer."""

import hashlib
import io
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from urllib.parse import parse_qs, urlsplit

import swirltran_fetch as hub


def frozen_row(j):
    """North first. Use unique values, including a true zero and a gap."""
    return [
        {"latitude": 82.5 - 15 * j, "longitude": -172.5 + 15 * i, "utc_offset_seconds": 0,
         "current_units": {"time": "iso8601", "wind_speed_10m": "km/h"},
         "current": {"time": "2025-02-03T04:15", "wind_speed_10m": None if (j, i) == (5, 11) else 24 * j + i}}
        for i in range(24)
    ]


class Snapshot(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(dir=".")
        self.addCleanup(temp.cleanup)
        self.pack = Path(os.path.relpath(temp.name)) / "field"
        self.args = ["fetch", "open-meteo-global", "--field", "wind_speed_10m", "--out", self.pack.as_posix()]
        self.rows = [frozen_row(j) for j in range(12)]
        self.calls = []
        block = patch("urllib.request.urlopen", side_effect=AssertionError("network disabled"))
        self.network = block.start()
        self.addCleanup(block.stop)

    def response(self, url, **kwargs):
        j = len(self.calls)
        params = parse_qs(urlsplit(url).query)
        self.assertEqual(params["current"], [self.args[3]])
        self.assertEqual(params["timezone"], ["GMT"])
        self.assertEqual(list(map(float, params["latitude"][0].split(","))), [82.5 - 15 * j] * 24)
        self.assertEqual(list(map(float, params["longitude"][0].split(","))), [(i * 30 - 345) / 2 for i in range(24)])
        raw = json.dumps(self.rows[j]).encode()
        self.calls.append(raw)
        return raw, hashlib.sha256(raw).hexdigest()

    def fetch(self):
        self.calls.clear()
        with patch.object(hub, "http_fetch_bytes", self.response):
            result = hub.main(self.args)
        self.network.assert_not_called()
        return result

    def test_snapshot(self):
        self.assertEqual(self.fetch(), 0)
        self.assertEqual(len(self.calls), 12)
        data = (self.pack / "fields.bin").read_bytes()
        self.assertEqual(struct.unpack("<8s8i", data[:40]), (b"SWRLPK01", 1, 0x01020304, 24, 12, 1, 1, 4, 0))
        raw = struct.unpack("<288f", data[40:])
        expected = [24 * j + i for j in reversed(range(12)) for i in range(24)]
        expected[6 * 24 + 11] = -9999
        self.assertEqual(list(raw), expected)
        prov = (self.pack / "provenance.nml").read_text()
        self.assertIn(hashlib.sha256(b"".join(self.calls)).hexdigest(), prov)
        self.assertIn("retrieved ", prov)
        image = self.pack / "globe.png"
        def run(*args):
            result = subprocess.run([EXE, *args], text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            return result.stdout
        output = run("earth", self.pack.as_posix(), "--headless", "--frames", "1", "--screenshot", image.as_posix())
        run("--verify-png", image.as_posix())
        png = image.read_bytes()
        start = png.index(b"tEXtDescription\x00")
        label = png[start+16:start + 4 + int.from_bytes(png[start-4:start], "big")].decode("ascii")
        for receipt in (output, label):
            for term in ("MODELED FIELD", "Open-Meteo", "2025-02-03T04:15:00Z", "wind_speed_10m", "km/h",
                         "24x12", "missing 1/288"):
                self.assertIn(term, receipt)
            self.assertNotIn("max_wind", receipt)
            self.assertNotIn("T_range", receipt)
        for coord, term in (("82.5,-172.5", "0.000 km/h"), ("-82.5,172.5", "287.000 km/h"),
                            ("7.5,-7.5", "NO_COVERAGE")):
            self.assertIn(term, run("--replay", self.pack.as_posix(), "--query-latlon", coord))
        self.assertIn("synthetic", run("earth", "--headless", "--frames", "1"))
        (self.pack / "provenance.nml").unlink()
        result = subprocess.run([EXE, "earth", self.pack.as_posix(), "--headless"], capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(b"provenance", result.stderr)

    def test_celsius(self):
        self.args[3] = "temperature_2m"
        for row in self.rows:
            for rec in row:
                rec["current_units"] = {"time": "iso8601", "temperature_2m": "\u00b0C"}
                rec["current"]["temperature_2m"] = -7.25
        self.assertEqual(self.fetch(), 0)
        self.assertIn("field_units(1) = 'C'", (self.pack / "scene.nml").read_text())
        self.assertEqual(struct.unpack_from("<f", (self.pack / "fields.bin").read_bytes(), 40)[0], -7.25)

    def test_no_partial_snapshot(self):
        with patch.object(hub, "write_swrlpk01_pack", side_effect=OSError("fixture write failure")):
            with patch("sys.stderr", new_callable=io.StringIO):
                self.assertEqual(self.fetch(), 2)
            self.assertFalse(self.pack.exists())
        self.pack.mkdir()
        with patch("sys.stderr", new_callable=io.StringIO):
            self.assertEqual(self.fetch(), 2)
        self.assertFalse(self.calls)

    def test_rejected(self):
        for bad in ("time", "short", "units", "offset", "position", "nonfinite", "unknown", "relabel"):
            with self.subTest(bad=bad):
                row = frozen_row(11)
                self.rows[11] = row
                if bad == "time":
                    row[8]["current"]["time"] = "2025-02-03T04:30"
                elif bad == "short":
                    row.pop()
                elif bad == "units":
                    row[2]["current_units"]["wind_speed_10m"] = "mph"
                elif bad == "offset":
                    row[1]["utc_offset_seconds"] = 3600
                elif bad == "position":
                    row.reverse()
                elif bad == "nonfinite":
                    row[6]["current"]["wind_speed_10m"] = float("nan")
                elif bad == "unknown":
                    self.args[3] = "unknown"
                else:
                    self.args[3] = "wind_speed_10m"
                    self.args.extend(["--units", "m/s"])
                with patch("sys.stderr", new_callable=io.StringIO) as err:
                    self.assertEqual(self.fetch(), 2)
                self.assertIn("Fetch failed", err.getvalue())
                self.assertFalse(self.pack.exists())

    def test_auth_scope(self):
        with patch.dict(os.environ, {"HF_TOKEN": "fixture"}):
            for url in ("https://huggingface.co/example", "https://example.org/huggingface.co", "http://huggingface.co"):
                with patch("urllib.request.urlopen", return_value=io.BytesIO(b"ok")) as mock:
                    hub.http_fetch_bytes(url)
                    req = mock.call_args[0][0]
                    self.assertEqual(req.has_header("Authorization"), url == "https://huggingface.co/example")
                    self.assertNotIn("Authorization", req.headers)


    def test_local_tensor_parity(self):
        src = self.pack.parent / "grid.npy"
        header = b"{'descr':'<f4','shape':(257,2,2),'fortran_order':False,}\n"
        raw = b"\x93NUMPY\x01\x00" + struct.pack("<H", len(header)) + header
        raw += struct.pack("<4f", -9999, -9998, 0, 1) * 257
        src.write_bytes(raw)
        args = ["convert", src.as_posix(), "--out", self.pack.as_posix(), "--max-frames", "257"]
        self.assertEqual(hub.main(args), 0)
        prov = (self.pack / "provenance.nml").read_text()
        self.assertIn(hashlib.sha256(raw).hexdigest(), prov)
        self.assertIn("FRAME-0257", prov)
        outputs = []
        for path in [src, self.pack]:
            result = subprocess.run([EXE, "open", path.as_posix(), "--frame", "257", "--headless"],
                                    text=True, capture_output=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("no_cov=1", result.stdout)
            self.assertIn("-9998.00", result.stdout)
            outputs.append(result.stdout.split("checksum=0x")[1][:8])
        self.assertEqual(outputs[0], outputs[1])
        for invalid in (raw + b"x", raw[:-1], raw.replace(b"False", b"None ")):
            src.write_bytes(invalid)
            with self.assertRaises(ValueError):
                hub.read_npy_stdlib(src)
        self.network.assert_not_called()

    def test_open_meteo_earth_pack(self):
        earth_pack = self.pack.parent / "earth_live"
        calls = []

        def earth_response(url, **kwargs):
            params = parse_qs(urlsplit(url).query)
            self.assertEqual(
                params["current"],
                ["wind_speed_10m,wind_direction_10m,cloud_cover,temperature_2m"],
            )
            self.assertEqual(params["wind_speed_unit"], ["ms"])
            self.assertEqual(params["timezone"], ["GMT"])
            qlats = [float(x) for x in params["latitude"][0].split(",")]
            qlons = [float(x) for x in params["longitude"][0].split(",")]
            self.assertEqual(len(qlats), 72)
            self.assertEqual(len(qlons), 72)
            items = [
                {
                    "latitude": lat,
                    "longitude": lon,
                    "utc_offset_seconds": 0,
                    "current": {
                        "time": "2026-12-14T12:00",
                        "wind_speed_10m": 12.0 + 0.05 * abs(lon),
                        "wind_direction_10m": 270.0,
                        "cloud_cover": 45.0 if idx % 2 == 0 else 15.0,
                        "temperature_2m": 26.0 - 0.55 * abs(lat),
                    },
                }
                for idx, (lat, lon) in enumerate(zip(qlats, qlons))
            ]
            raw = json.dumps(items).encode()
            calls.append(raw)
            return raw, hashlib.sha256(raw).hexdigest()

        with patch.object(hub, "http_fetch_bytes", earth_response), patch.object(hub.time, "sleep"):
            rc = hub.main(["fetch", "open-meteo-earth", "--out", earth_pack.as_posix()])
        self.assertEqual(rc, 0)
        self.assertEqual(len(calls), 4)
        self.network.assert_not_called()
        data = (earth_pack / "fields.bin").read_bytes()
        self.assertEqual(struct.unpack("<8s8i", data[:40]), (b"SWRLPK01", 1, 0x01020304, 24, 12, 1, 4, 4, 0))
        prov = (earth_pack / "provenance.nml").read_text()
        self.assertIn(hashlib.sha256(b"".join(calls)).hexdigest(), prov)
        image = self.pack.parent / "earth_live.png"
        res = subprocess.run(
            [EXE, "earth", earth_pack.as_posix(), "--headless", "--frames", "2", "--screenshot", image.as_posix()],
            text=True, capture_output=True,
        )
        self.assertEqual(res.returncode, 0, res.stderr)
        v = subprocess.run([EXE, "--verify-png", image.as_posix()], text=True, capture_output=True)
        self.assertEqual(v.returncode, 0, v.stderr)

    def test_open_meteo_earth_masks_nonfinite_as_nodata(self):
        earth_nan = self.pack.parent / "earth_nan"

        def nan_response(url, **kwargs):
            params = parse_qs(urlsplit(url).query)
            qlats = [float(x) for x in params["latitude"][0].split(",")]
            qlons = [float(x) for x in params["longitude"][0].split(",")]
            items = [
                {
                    "latitude": lat,
                    "longitude": lon,
                    "utc_offset_seconds": 0,
                    "current": {
                        "time": "2026-12-14T12:00",
                        "wind_speed_10m": float("nan") if idx == 0 else 10.0,
                        "wind_direction_10m": 180.0,
                        "cloud_cover": float("inf") if idx == 1 else 20.0,
                        "temperature_2m": 15.0,
                    },
                }
                for idx, (lat, lon) in enumerate(zip(qlats, qlons))
            ]
            raw = json.dumps(items).encode()
            return raw, hashlib.sha256(raw).hexdigest()

        with patch.object(hub, "http_fetch_bytes", nan_response), patch.object(hub.time, "sleep"):
            rc = hub.main(["fetch", "open-meteo-earth", "--out", earth_nan.as_posix()])
        self.assertEqual(rc, 0)
        data = (earth_nan / "fields.bin").read_bytes()
        vals = struct.unpack("<1152f", data[40:])
        self.assertTrue(all(v == v and abs(v) < 1e30 for v in vals), "no NaN/Inf leaked into SWRLPK01")
        # Row 0 (north -> y=11), col 0 in u_slab and v_slab must be exact NODATA (-9999.0).
        self.assertEqual(vals[11 * 24 + 0], -9999.0)
        self.assertEqual(vals[288 + 11 * 24 + 0], -9999.0)
        # Row 0, col 1 in c_slab (offset 2*288) must be exact NODATA (-9999.0).
        self.assertEqual(vals[576 + 11 * 24 + 1], -9999.0)

    def test_hf_generic_rejects_unsafe_repo(self):
        out_f = self.pack.parent / "hf_bad.npy"
        with patch("sys.stderr", new_callable=io.StringIO) as err:
            rc = hub.main(["fetch", "hf-generic", "--repo", "../evil/repo", "--file", "a.npy", "--out", out_f.as_posix()])
        self.assertEqual(rc, 2)
        self.assertIn("Fetch failed", err.getvalue())
        self.assertFalse(out_f.exists())

    def test_open_meteo_earth_24h_animated_loop(self):
        earth_loop = self.pack.parent / "earth_loop"

        def hourly_response(url, **kwargs):
            params = parse_qs(urlsplit(url).query)
            self.assertEqual(
                params["hourly"],
                ["wind_speed_10m,wind_direction_10m,cloud_cover,temperature_2m"],
            )
            self.assertEqual(params["forecast_hours"], ["6"])
            qlats = [float(x) for x in params["latitude"][0].split(",")]
            qlons = [float(x) for x in params["longitude"][0].split(",")]
            times = [f"2026-12-14T{h:02d}:00" for h in range(6)]
            items = [
                {
                    "latitude": lat,
                    "longitude": lon,
                    "utc_offset_seconds": 0,
                    "hourly": {
                        "time": times,
                        "wind_speed_10m": [10.0 + h for h in range(6)],
                        "wind_direction_10m": [270.0 for _ in range(6)],
                        "cloud_cover": [20.0 + 10.0 * h for h in range(6)],
                        "temperature_2m": [20.0 - 0.4 * abs(lat) + 0.5 * h for h in range(6)],
                    },
                }
                for lat, lon in zip(qlats, qlons)
            ]
            raw = json.dumps(items).encode()
            return raw, hashlib.sha256(raw).hexdigest()

        with patch.object(hub, "http_fetch_bytes", hourly_response), patch.object(hub.time, "sleep"):
            rc = hub.main(["fetch", "open-meteo-earth", "--hours", "6", "--out", earth_loop.as_posix()])
        self.assertEqual(rc, 0)
        self.network.assert_not_called()
        data = (earth_loop / "fields.bin").read_bytes()
        self.assertEqual(struct.unpack("<8s8i", data[:40]), (b"SWRLPK01", 1, 0x01020304, 24, 12, 6, 4, 4, 0))
        img = self.pack.parent / "earth_loop.png"
        res = subprocess.run(
            [EXE, "earth", earth_loop.as_posix(), "--headless", "--frames", "6", "--screenshot", img.as_posix()],
            text=True, capture_output=True,
        )
        self.assertEqual(res.returncode, 0, res.stderr)
        self.assertIn("animated atmosphere frames=6", res.stdout)
        v = subprocess.run([EXE, "--verify-png", img.as_posix()], text=True, capture_output=True)
        self.assertEqual(v.returncode, 0, v.stderr)

    def test_usgs_quakes_and_nasa_eonet_adapters(self):
        quakes_nml = self.pack.parent / "quakes.nml"
        eonet_nml = self.pack.parent / "eonet.nml"

        usgs_doc = {
            "features": [
                {
                    "properties": {"mag": 6.8, "place": "120 km E of Sendai, Japan", "time": 1797240000000},
                    "geometry": {"type": "Point", "coordinates": [142.3, 38.2, 35.0]},
                },
                {
                    "properties": {"mag": 3.1, "place": "Filtered minor quake", "time": 1797240000000},
                    "geometry": {"type": "Point", "coordinates": [-120.0, 36.0, 10.0]},
                },
                {
                    "properties": {"mag": 5.4, "place": "Tonga Trench", "time": 1797236400000},
                    "geometry": {"type": "Point", "coordinates": [-174.8, -20.4, 20.0]},
                },
            ]
        }
        eonet_doc = {
            "events": [
                {
                    "title": "Kilauea Volcano",
                    "categories": [{"id": "volcanoes"}],
                    "geometry": [{"type": "Point", "date": "2026-12-14T10:00:00Z", "coordinates": [-155.29, 19.42]}],
                },
                {
                    "title": "North Atlantic Extratropical Storm",
                    "categories": [{"id": "severeStorms"}],
                    "geometry": [{"type": "Point", "date": "2026-12-14T11:00:00Z", "coordinates": [-42.5, 48.2]}],
                },
            ]
        }

        def fake_usgs(url, **kwargs):
            self.assertIn("earthquake.usgs.gov", url)
            raw = json.dumps(usgs_doc).encode()
            return raw, hashlib.sha256(raw).hexdigest()

        def fake_eonet(url, **kwargs):
            self.assertIn("eonet.gsfc.nasa.gov", url)
            raw = json.dumps(eonet_doc).encode()
            return raw, hashlib.sha256(raw).hexdigest()

        with patch.object(hub, "http_fetch_bytes", fake_usgs):
            self.assertEqual(hub.main(["fetch", "usgs-quakes", "--out", quakes_nml.as_posix()]), 0)
        self.assertIn("n_events       = 2", quakes_nml.read_text())
        self.assertIn("Sendai", quakes_nml.read_text())
        img_q = self.pack.parent / "quakes.png"
        rq = subprocess.run(
            [EXE, "earth", "--events", quakes_nml.as_posix(), "--headless", "--frames", "2", "--screenshot", img_q.as_posix()],
            text=True, capture_output=True,
        )
        self.assertEqual(rq.returncode, 0, rq.stderr)
        self.assertIn("EVENTS(2)", rq.stdout)
        self.assertEqual(subprocess.run([EXE, "--verify-png", img_q.as_posix()], capture_output=True).returncode, 0)

        with patch.object(hub, "http_fetch_bytes", fake_eonet):
            self.assertEqual(hub.main(["fetch", "nasa-eonet", "--out", eonet_nml.as_posix()]), 0)
        self.assertIn("ev_kind(1)  = 'volcano'", eonet_nml.read_text())
        re = subprocess.run(
            [EXE, "earth", "--events", eonet_nml.as_posix(), "--proj", "map", "--headless", "--frames", "2"],
            text=True, capture_output=True,
        )
        self.assertEqual(re.returncode, 0, re.stderr)
        self.assertIn("EVENTS(2)", re.stdout)
        self.network.assert_not_called()

    def test_open_meteo_earth_upper_air_and_marine_adapters(self):
        upper_pack = self.pack.parent / "earth_upper"
        marine_pack = self.pack.parent / "marine_live"

        def upper_response(url, **kwargs):
            params = parse_qs(urlsplit(url).query)
            self.assertIn("wind_speed_250hPa", params["hourly"][0])
            self.assertIn("wind_speed_850hPa", params["hourly"][0])
            self.assertIn("geopotential_height_500hPa", params["hourly"][0])
            self.assertEqual(params["forecast_hours"], ["1"])
            qlats = [float(x) for x in params["latitude"][0].split(",")]
            qlons = [float(x) for x in params["longitude"][0].split(",")]
            items = [
                {
                    "latitude": lat,
                    "longitude": lon,
                    "utc_offset_seconds": 0,
                    "hourly": {
                        "time": ["2026-12-14T12:00"],
                        "wind_speed_10m": [10.0],
                        "wind_direction_10m": [270.0],
                        "cloud_cover": [30.0],
                        "temperature_2m": [18.0 - 0.3 * abs(lat)],
                        "wind_speed_250hPa": [42.0],
                        "wind_direction_250hPa": [265.0],
                        "wind_speed_850hPa": [12.0],
                        "wind_direction_850hPa": [250.0],
                        "pressure_msl": [1013.25 - 0.1 * abs(lat)],
                        "geopotential_height_500hPa": [5600.0 - 4.0 * abs(lat)],
                    },
                }
                for lat, lon in zip(qlats, qlons)
            ]
            raw = json.dumps(items).encode()
            return raw, hashlib.sha256(raw).hexdigest()

        with patch.object(hub, "http_fetch_bytes", upper_response), patch.object(hub.time, "sleep"):
            rc = hub.main(["fetch", "open-meteo-earth", "--upper-air", "--out", upper_pack.as_posix()])
        self.assertEqual(rc, 0)
        data = (upper_pack / "fields.bin").read_bytes()
        self.assertEqual(struct.unpack("<8s8i", data[:40]), (b"SWRLPK01", 1, 0x01020304, 24, 12, 1, 8, 4, 0))
        self.assertIn("z500_m", (upper_pack / "scene.nml").read_text())
        res_u = subprocess.run([EXE, "open", upper_pack.as_posix(), "--field", "8", "--headless"],
                               text=True, capture_output=True)
        self.assertEqual(res_u.returncode, 0, res_u.stderr)
        self.assertIn("valid_range=5270.00..5570.00", res_u.stdout)
        baro = upper_pack.parent / (upper_pack.name + "_baroclinic")
        baro_nml = (baro / "scene.nml").read_text()
        self.assertIn("u250_ms", baro_nml)
        self.assertIn("u850_ms", baro_nml)
        baro_hdr = struct.unpack("<8s8i", (baro / "fields.bin").read_bytes()[:40])
        self.assertEqual(baro_hdr[0], b"SWRLPK01")
        self.assertEqual(baro_hdr[6], 4)

        def marine_response(url, **kwargs):
            self.assertIn("marine-api.open-meteo.com", url)
            params = parse_qs(urlsplit(url).query)
            qlats = [float(x) for x in params["latitude"][0].split(",")]
            qlons = [float(x) for x in params["longitude"][0].split(",")]
            items = [
                {
                    "latitude": lat,
                    "longitude": lon,
                    "utc_offset_seconds": 0,
                    "current": {
                        "time": "2026-12-14T12:00",
                        "wave_height": None if idx % 3 == 0 else 2.4,
                        "swell_wave_period": None if idx % 3 == 0 else 11.5,
                        "sea_surface_temperature": None if idx % 3 == 0 else (24.0 - 0.35 * abs(lat)),
                        "ocean_current_velocity": None if idx % 3 == 0 else 0.45,
                        "ocean_current_direction": None if idx % 3 == 0 else 90.0,
                    },
                }
                for idx, (lat, lon) in enumerate(zip(qlats, qlons))
            ]
            raw = json.dumps(items).encode()
            return raw, hashlib.sha256(raw).hexdigest()

        with patch.object(hub, "http_fetch_bytes", marine_response), patch.object(hub.time, "sleep"):
            rc_m = hub.main(["fetch", "open-meteo-marine", "--out", marine_pack.as_posix()])
        self.assertEqual(rc_m, 0)
        mdata = (marine_pack / "fields.bin").read_bytes()
        self.assertEqual(struct.unpack("<8s8i", mdata[:40]), (b"SWRLPK01", 1, 0x01020304, 24, 12, 1, 6, 4, 0))
        sc_txt = (marine_pack / "scene.nml").read_text()
        self.assertIn("wave_h_m", sc_txt)
        self.assertIn("curr_u_ms", sc_txt)
        self.assertIn("curr_v_ms", sc_txt)
        res_m = subprocess.run([EXE, "open", marine_pack.as_posix(), "--headless"], text=True, capture_output=True)
        self.assertEqual(res_m.returncode, 0, res_m.stderr)
        self.assertIn("no_cov=96", res_m.stdout)
        self.assertIn("valid_range=2.40..2.40", res_m.stdout)
        self.network.assert_not_called()

    def test_usgs_min_mag_zero_and_open_meteo_time_mismatch(self):
        quakes_zero = self.pack.parent / "quakes_zero.nml"
        usgs_doc = {
            "features": [
                {
                    "properties": {"mag": 0.4, "place": "Micro-swarm", "time": 1797240000000},
                    "geometry": {"type": "Point", "coordinates": [-155.2, 19.4, 5.0]},
                }
            ]
        }

        def fake_usgs(url, **kwargs):
            raw = json.dumps(usgs_doc).encode()
            return raw, hashlib.sha256(raw).hexdigest()

        with patch.object(hub, "http_fetch_bytes", fake_usgs):
            rc0 = hub.main(["fetch", "usgs-quakes", "--min-mag", "0", "--out", quakes_zero.as_posix()])
        self.assertEqual(rc0, 0)
        self.assertIn("n_events       = 1", quakes_zero.read_text())

        # Cross-batch timestamp drift on open-meteo-earth must fail cleanly.
        drift_pack = self.pack.parent / "earth_drift"
        call_n = [0]

        def drift_response(url, **kwargs):
            call_n[0] += 1
            params = parse_qs(urlsplit(url).query)
            qlats = [float(x) for x in params["latitude"][0].split(",")]
            qlons = [float(x) for x in params["longitude"][0].split(",")]
            stamp = "2026-12-14T12:00" if call_n[0] == 1 else "2026-12-14T12:15"
            items = [
                {
                    "latitude": lat,
                    "longitude": lon,
                    "utc_offset_seconds": 0,
                    "current": {
                        "time": stamp,
                        "wind_speed_10m": 8.0,
                        "wind_direction_10m": 270.0,
                        "cloud_cover": 10.0,
                        "temperature_2m": 15.0,
                    },
                }
                for lat, lon in zip(qlats, qlons)
            ]
            raw = json.dumps(items).encode()
            return raw, hashlib.sha256(raw).hexdigest()

        with patch.object(hub, "http_fetch_bytes", drift_response), patch.object(hub.time, "sleep"):
            with patch("sys.stderr", new_callable=io.StringIO) as err:
                rc_d = hub.main(["fetch", "open-meteo-earth", "--out", drift_pack.as_posix()])
        self.assertEqual(rc_d, 2)
        self.assertIn("timestamp mismatch", err.getvalue())
        self.assertFalse(drift_pack.exists())
        self.network.assert_not_called()

    def test_wave49_search_scan_and_latest_weather(self):
        # 1. Local directory scan of scenarios/ finds packs, .asc, .txt, and JSON output parses cleanly.
        with patch("sys.stdout", new_callable=io.StringIO) as out_scan:
            rc_s = hub.main(["scan", "scenarios", "--json"])
        self.assertEqual(rc_s, 0)
        inv = json.loads(out_scan.getvalue())
        self.assertGreaterEqual(inv["count"], 5)
        fmts = {d["format"] for d in inv["datasets"]}
        self.assertIn("swrlpk01", fmts)
        self.assertIn("asc", fmts)

        # 2. Search across catalog, mocked Open-Meteo geocoding, mocked HF datasets, and NOAA buoys.
        def fake_discovery(url, **kwargs):
            if "geocoding-api.open-meteo.com" in url:
                doc = {
                    "results": [
                        {"name": "Seattle", "admin1": "Washington", "country": "United States",
                         "latitude": 47.6062, "longitude": -122.3321, "elevation": 56.0}
                    ]
                }
            elif "huggingface.co/api/datasets" in url:
                doc = [
                    {"id": "polymathic-ai/the-well", "downloads": 42000, "likes": 310}
                ]
            else:
                raise AssertionError(f"Unexpected URL: {url}")
            raw = json.dumps(doc).encode()
            return raw, hashlib.sha256(raw).hexdigest()

        with patch.object(hub, "http_fetch_bytes", fake_discovery):
            with patch("sys.stdout", new_callable=io.StringIO) as out_q:
                rc_q = hub.main(["search", "Seattle", "--source", "all", "--near", "47.6,-122.3", "--json"])
        self.assertEqual(rc_q, 0)
        res = json.loads(out_q.getvalue())
        self.assertEqual(res["places"][0]["name"], "Seattle")
        self.assertEqual(res["noaa"][0]["station"], "46041")
        self.assertEqual(res["hf"][0]["repo"], "polymathic-ai/the-well")

        # 3. One-command regional `latest --region 47.61,-122.33` -> round-trips into pure-Fortran explore & find!
        reg_dir = self.pack.parent / "seattle_latest"

        def fake_reg_wx(url, **kwargs):
            params = parse_qs(urlsplit(url).query)
            qlats = [float(x) for x in params["latitude"][0].split(",")]
            qlons = [float(x) for x in params["longitude"][0].split(",")]
            items = []
            for lat, lon in zip(qlats, qlons):
                items.append({
                    "latitude": lat,
                    "longitude": lon,
                    "utc_offset_seconds": 0,
                    "current": {
                        "time": "2026-12-15T12:00",
                        "wind_speed_10m": 12.0 + 0.4 * (lat - 40.0),
                        "wind_direction_10m": 250.0,
                        "cloud_cover": 65.0,
                        "temperature_2m": 8.5 - 0.3 * (lat - 40.0),
                        "pressure_msl": 1008.0 + 0.5 * (lon + 122.0),
                    },
                })
            raw = json.dumps(items).encode()
            return raw, hashlib.sha256(raw).hexdigest()

        with patch.object(hub, "http_fetch_bytes", fake_reg_wx), patch.object(hub.time, "sleep"):
            rc_l = hub.main(["latest", "--region", "47.61,-122.33", "--span-deg", "12", "--out", reg_dir.as_posix()])
        self.assertEqual(rc_l, 0)
        self.assertTrue((reg_dir / "scene.nml").is_file())
        self.assertTrue((reg_dir / "provenance.nml").is_file())

        # Pure-Fortran `swirltran find` & `swirltran explore` on the freshly generated regional pack.
        f_out = subprocess.check_output(
            [EXE, "find", reg_dir.as_posix(), "--derived", "speed", "--top", "3", "--json"],
            text=True,
        )
        f_doc = json.loads(f_out)
        self.assertEqual(f_doc["returned"], 3)
        self.assertGreater(f_doc["hits"][0]["value"], 15.0)

        e_out = subprocess.check_output(
            [EXE, "explore", reg_dir.as_posix(), "--derived", "speed", "--headless", "--scope"],
            text=True,
        )
        self.assertIn("SWIRLTRAN EXPLORE", e_out)
        self.assertIn("SCOPE y=", e_out)
        self.network.assert_not_called()

    def test_nwp_grib2_byte_range_adapters_and_security(self):
        # 1. NOAA GFS .idx parsing, matching, and HTTP Range fetch
        sample_idx = "\n".join([
            "1:0:d=2026122400:PRMSL:mean sea level:anl:",
            "2:100:d=2026122400:UGRD:10 m above ground:anl:",
            "3:260:d=2026122400:VGRD:10 m above ground:anl:",
            "4:420:d=2026122400:TMP:2 m above ground:anl:",
            "5:600:d=2026122400:TCDC:entire atmosphere:anl:",
        ])
        entries = hub.parse_noaa_gfs_idx(sample_idx)
        self.assertEqual(len(entries), 5)
        self.assertEqual(entries[1]["offset"], 100)
        self.assertEqual(entries[1]["end"], 259)
        self.assertIsNone(entries[4]["end"])

        ranges = hub.match_gfs_vars(entries, ["10u", "10v", "2t", "tcdc"])
        self.assertEqual([r[:2] for r in ranges], [(100, 259), (260, 419), (420, 599), (600, None)])

        seen_ranges = []
        fake_msg = b"GRIB" + b"\x00" * 24 + b"7777"

        def fake_gfs_http(url, headers=None, max_bytes=hub.MAX_DOWNLOAD_BYTES):
            if url.endswith(".idx"):
                raw = sample_idx.encode()
                return raw, hashlib.sha256(raw).hexdigest()
            seen_ranges.append((url, headers.get("Range") if headers else None))
            return fake_msg, hashlib.sha256(fake_msg).hexdigest()

        gfs_out = self.pack.parent / "gfs_test.grib2"
        with patch.object(hub, "http_fetch_bytes", fake_gfs_http):
            rc = hub.main([
                "fetch", "noaa-gfs-grib2", "--cycle", "20261224/00", "--step", "0",
                "--res", "0p25", "--vars", "10u,10v,2t", "--out", gfs_out.as_posix(),
            ])
        self.assertEqual(rc, 0)
        self.assertEqual(gfs_out.read_bytes(), fake_msg * 3)
        self.assertEqual([r[1] for r in seen_ranges], ["bytes=100-259", "bytes=260-419", "bytes=420-599"])

        # 2. ECMWF IFS & AIFS JSON-lines .index parsing, matching, and Byte-Range fetch
        sample_ec = "\n".join([
            json.dumps({"param": "10u", "levtype": "sfc", "step": "6", "_offset": 0, "_length": 32}),
            json.dumps({"param": "10v", "levtype": "sfc", "step": "6", "_offset": 32, "_length": 32}),
            json.dumps({"param": "2t", "levtype": "sfc", "step": "6", "_offset": 64, "_length": 32}),
            json.dumps({"param": "t", "levtype": "pl", "levelist": "850", "step": "6", "_offset": 96, "_length": 32}),
        ])
        ec_entries = hub.parse_ecmwf_index(sample_ec)
        ec_ranges = hub.match_ecmwf_vars(ec_entries, ["10u", "10v", "t850"])
        self.assertEqual([r[:2] for r in ec_ranges], [(0, 31), (32, 63), (96, 127)])

        ec_seen = []

        def fake_ec_http(url, headers=None, max_bytes=hub.MAX_DOWNLOAD_BYTES):
            if url.endswith(".index"):
                raw = sample_ec.encode()
                return raw, hashlib.sha256(raw).hexdigest()
            ec_seen.append((url, headers.get("Range") if headers else None))
            return fake_msg, hashlib.sha256(fake_msg).hexdigest()

        aifs_out = self.pack.parent / "aifs_test.grib2"
        with patch.object(hub, "http_fetch_bytes", fake_ec_http):
            rc = hub.main([
                "fetch", "ecmwf-aifs-grib2", "--cycle", "20261224/00", "--step", "6",
                "--vars", "10u,10v,2t,t850", "--out", aifs_out.as_posix(),
            ])
        self.assertEqual(rc, 0)
        self.assertEqual(aifs_out.read_bytes(), fake_msg * 4)
        self.assertTrue(all("aifs-single/0p25/oper/" in u for u, _ in ec_seen))
        self.assertEqual([r[1] for r in ec_seen], ["bytes=0-31", "bytes=32-63", "bytes=64-95", "bytes=96-127"])

        # 2b. NOAA HRRR 3 km CONUS hourly Lambert Conformal adapter via .idx Byte-Range
        hrrr_idx = "\n".join([
            "1:0:d=2026122509:REFC:entire atmosphere:anl:",
            "2:500:d=2026122509:TMP:2 m above ground:anl:",
            "3:900:d=2026122509:UGRD:10 m above ground:anl:",
            "4:1300:d=2026122509:VGRD:10 m above ground:anl:",
        ])
        hrrr_seen = []

        def fake_hrrr_http(url, headers=None, max_bytes=hub.MAX_DOWNLOAD_BYTES):
            if url.endswith(".idx"):
                raw = hrrr_idx.encode()
                return raw, hashlib.sha256(raw).hexdigest()
            hrrr_seen.append((url, headers.get("Range") if headers else None))
            return fake_msg, hashlib.sha256(fake_msg).hexdigest()

        hrrr_out = self.pack.parent / "hrrr_test.grib2"
        with patch.object(hub, "http_fetch_bytes", fake_hrrr_http):
            rc = hub.main([
                "fetch", "noaa-hrrr-grib2", "--cycle", "20261225/09", "--step", "0",
                "--vars", "refc,2t,10u,10v", "--out", hrrr_out.as_posix(),
            ])
        self.assertEqual(rc, 0)
        self.assertEqual(hrrr_out.read_bytes(), fake_msg * 4)
        self.assertTrue(all("noaa-hrrr-bdp-pds.s3.amazonaws.com/hrrr.20261225/conus/" in u for u, _ in hrrr_seen))
        self.assertEqual([r[1] for r in hrrr_seen], ["bytes=0-499", "bytes=500-899", "bytes=900-1299", "bytes=1300-"])

        # 3. Security checks: untrusted host, invalid magic, bad cycle, shell metachars in --vars
        with self.assertRaises(ValueError):
            hub.fetch_grib2_byte_ranges("https://evil.example.com/gfs.grib2", [(0, 31, "x")])
        with self.assertRaises(ValueError):
            hub.resolve_nwp_cycle("20261224/05")
        with self.assertRaises(ValueError):
            hub.match_gfs_vars(entries, ["10u;rm -rf /"])
        with patch.object(hub, "http_fetch_bytes", lambda url, headers=None, max_bytes=0: (b"<html>404</html>", "0" * 64)):
            with self.assertRaises(ValueError):
                hub.fetch_grib2_byte_ranges("https://data.ecmwf.int/forecasts/test.grib2", [(0, 31, "2t")])

        # 4. Scheme and SSRF guard on http_fetch_bytes and HTTPS-only redirect handler
        for bad_url in (
            "file:///etc/passwd",
            "ftp://example.com/a.grib2",
            "https://127.0.0.1/secret",
            "https://169.254.169.254/latest/meta-data/",
            "https://localhost/internal",
        ):
            with self.assertRaises(ValueError):
                hub.http_fetch_bytes(bad_url)
        rh = hub._HttpsOnlyRedirectHandler()
        dummy_req = hub.urllib.request.Request("https://data.ecmwf.int/forecasts/test.grib2")
        for bad_redir in ("http://example.com/downgrade", "http://169.254.169.254/meta", "file:///etc/passwd"):
            with self.assertRaises(ValueError):
                rh.redirect_request(dummy_req, None, 302, "Found", {}, bad_redir)
        self.network.assert_not_called()


if __name__ == "__main__":
    EXE = sys.argv.pop(1)
    unittest.main()
