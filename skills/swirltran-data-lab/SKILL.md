---
name: swirltran-data-lab
description: Inspect, search, analyze, scientifically compare, and optionally visualize local gridded scientific files (.nc, 2D/3D .vtk, .npy, .csv, .asc, --fortran-seq, --raw, SWRLPK01) using the installed offline swirltran CLI with versioned swirltran.data.v1 receipts.
---

# Swirltran Data Lab (`inspect -> compare -> show`)

Use the installed, offline `swirltran` Fortran binary directly. Do not install wrappers, fetch remote data, run a server, or invoke `fpm` when `swirltran` is already installed. Keep all operations read-only until the user explicitly requests an output file.

## 1. Discover the Installed Binary

```sh
swirltran --version
swirltran help data
```

Always quote literal local paths, including paths containing spaces:
- **POSIX (`sh` / `bash` / `zsh`):** `swirltran info "my run/field a.nc" --contract v1`
- **PowerShell:** `swirltran info "my run/field a.nc" --contract v1` (use forward slashes for `--screenshot` and `--out` relative paths; avoid `..` and drive-letter colons in PNG output paths).

## 2. Core Read-Only Flow (`info -> stats -> diff`)

1. **Inspect metadata, fields, coordinates, units, provenance, and NetCDF inventory:**
   ```sh
   swirltran info "<path_a>" --contract v1
   swirltran info "<path_b>" --contract v1
   ```
   If a selection fails (exit `2`), read stderr for available `--field`, `--frame`, `--var`, or `--level` choices and re-run `info`.

2. **Check distribution statistics, missing-data coverage, derived physics, and hotspots:**
   ```sh
   swirltran stats "<path_a>" --contract v1
   swirltran stats "<path_a>" --all-frames --contract v1   # JSON Lines (framing="jsonl")
   swirltran stats "<path_a>" --derived speed --json        # derived: grad|laplacian|anomaly|speed|vorticity|divergence|ke
   swirltran find "<path_a>" --top 5 --all-frames --json    # hotspot & threshold search (--gt/--lt/--between/--bbox)
   swirltran helmholtz "<path_a>" --json                    # 2D Helmholtz-Hodge rotational/divergent split
   swirltran pod "<path_a>" --modes 5 --json                # Sirovich Snapshot POD / EOF modal analysis
   ```
   3D ASCII VTK `STRUCTURED_POINTS` volumes load all Z-slices (`nt = nz`, `VTK-ZSLICE-XXXX`) plus 3-component `VECTORS` blocks (`<name>_x/_y/_z`); pass `--level N` for a single slice. Raw binaries and Fortran unformatted sequential binaries are supported via `--raw` / `--fortran-seq --shape WxH --dtype f32|f64 [--order c|f] [--endian le|be]`.
   Interactive human exploration (never for headless automation): `swirltran explore "<path_a>" --scope`. Add `--3d` when the file has at least two slices or vertical levels. `--figure out.png` writes a colorbar and transect figure. `spectrum` and `pod --screenshot` write log-log `E(k)` and EOF figures.

3. **Compare scientifically with `--contract v1`:**
   ```sh
   swirltran diff "<path_a>" "<path_b>" --contract v1 --tol 0.05
   ```
   Read the JSON receipt on stdout (guaranteed ANSI-free) and cite:
   - `comparability`: `"comparable"`, `"index_space_only"`, `"incompatible"`, or `"index_space_override"`
   - `scientific_pass` vs. `numerical_pass`
   - `caveat`, `mismatches`, `unknown_axes`, `provenance_note`, and `diff.mask_mismatch`

   Never treat `"index_space_only"` (missing units, coordinates, valid time, or provenance) or `"index_space_override"` as a scientific pass. Never convert units or infer provenance from filenames. Pass `--index-space` only when the user explicitly asks for an index-space numerical difference despite known metadata disagreement.

   Resample only when the user asks for `diff --regrid` or `regrid`. A shape change under `--regrid` prints `{"contract":"regrid-disclosure",...}` with `native_comparable` false. Cite that disclosure. It is not a `swirltran.data.v1` comparable receipt. `clim`, `verify`, `ensemble`, and `doctor` are separate commands; see `swirltran help data`.

4. **Show (optional, only when the user requests a visual artifact):**
   Write to a fresh explicit local path (no silent clobber; pass `--force` only if explicitly asked to overwrite), then verify CRC-32 integrity separately:
   ```sh
   swirltran diff "<path_a>" "<path_b>" --contract v1 --screenshot "out/diff_ab.png"
   swirltran --verify-png "out/diff_ab.png"
   ```
   Always check `artifact.produced` separately from `compute_ok`. A calculation pass does not prove an image was written.

## 3. Exit Codes & Output Framing (`--contract v1`)

| Exit Code | Meaning | Stdout | Stderr |
|---:|---|---|---|
| `0` | Success (`comparable` or `index_space_only` within tolerance; requested artifact written) | Valid JSON (`"framing":"json"`) or JSONL (`"framing":"jsonl"`) | Empty |
| `1` | Input read failure or malformed file | Empty or partial error | Diagnostic message |
| `2` | Usage error or invalid `--field`/`--frame`/`--var`/`--level`/`--contract` | Empty (or NetCDF schema JSON on `--var` miss) | Valid choices + `swirltran info` hint |
| `3` | Scientific comparison refused (`mismatches` non-empty: units, valid time, bbox/CRS/spacing, or shape) | Full refusal JSON receipt (`compute_ok:false`) | Reason + actionable `next:` line |
| `4` | Numerical tolerance exceeded (`--tol` or `mask_mismatch > 0`) | Full JSON receipt (`numerical_pass:false`) | Tolerance summary |
| `5` | Artifact write refused (destination exists without `--force`) or write I/O failure | Full JSON receipt (`compute_ok:true`, `artifact.produced:false`) | Reason + `next:` line |

## 4. Bundled Local Fixtures (Sanitized Controls)

Test the full workflow offline using the bundled fixtures in `scenarios/compare_fixtures/`:
- `scenarios/compare_fixtures/model_a` vs. `scenarios/compare_fixtures/obs_b_match`: matched `m/s`, identical WGS84 bbox and `2026-12-14T12:00:00Z` -> `"comparable"`, `scientific_pass: true` (exit `0` with `--tol 0.05`, exit `4` with `--tol 1e-4`).
- `scenarios/compare_fixtures/model_a` vs. `scenarios/compare_fixtures/mismatch_units`: identical array values, `km/h` vs. `m/s` -> refused with `units_mismatch` (exit `3`).
- `scenarios/compare_fixtures/model_a` vs. `scenarios/compare_fixtures/mismatch_time`: identical array values, `18:00Z` vs. `12:00Z` -> refused with `valid_time_mismatch` (exit `3`).
- `scenarios/compare_fixtures/model_a` vs. `scenarios/compare_fixtures/unknown_meta.csv`: plain CSV without units/coords/time/provenance -> `"index_space_only"`, `"caveat":"index-space comparison only"`, `scientific_pass: false` (exit `0`).

See [docs/datasets.md](../../docs/datasets.md#0-data-lab-inspect---compare---show---contract-v1) for full contract details.
