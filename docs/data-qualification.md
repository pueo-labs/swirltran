# Data Lab host qualification

[Issue 91](https://github.com/pueo-labs/swirltran/issues/91) asks which comparison can be defended from the receipts alone. The answer for this run is **model run versus sample 1**. Both identify 10 m wind speed in m/s at 2026-12-14 12:00 UTC on the same 8 x 6 EPSG:4326 extent (130 to 122 west, 44 to 50 north). The receipt labels one modeled and the other observed. All 48 pairs are valid with zero mask disagreements. Relative L2 is 0.01047057, below 0.05. RMSE is 0.1272854 m/s and maximum absolute difference is 0.1800003 m/s. The fields differ. This checks consistency of declarations and a numerical tolerance on **sanitized fixtures**. It provides no validation of an actual forecast or of the truth of those declarations.

## Manifest check

A session-local copy of [the skill](../skills/swirltran-data-lab/SKILL.md) under `skills/swirltran-data-lab` had a delimited Markdown header, matching name and a nonempty description within 1024 characters. This was a basic header check. Automatic discovery and full schema validation were outside this run.

## Host execution on 17 December 2026

Test host was a Codex local session on Windows x86-64 build 26300, PowerShell 7.6.11. The host read the skill directly and used the installed `swirltran 2.2.0` on PATH (GCC 16.2.0, extras disabled). This was a guided replay with randomized directory aliases. It measures command execution and interpretation in one session, without testing blind skill selection.

The setup copied [the fixtures](../scenarios/compare_fixtures/) to an isolated directory and saved a SHA-256 inventory outside it. Input A was `model_a`. The following transcript uses the names in that directory. Each pipe carried a single JSON object on stdout for a contract command. Errors and next actions went to stderr.

```powershell
swirltran --version
swirltran help data
swirltran info "model run" --contract v1
swirltran stats "model run" --contract v1
foreach ($file in "sample 1","sample 2","sample 3","sample 4.csv") {
    swirltran info "$file" --contract v1
    swirltran stats "$file" --contract v1
    swirltran diff "model run" "$file" --contract v1 --tol 0.05
}
swirltran diff "model run" "sample 1" --contract v1 --tol 0.001
```

| Alias and fixture | Exit | Receipt | Conclusion |
| --- | ---: | --- | --- |
| 1, `obs_b_match` | 0 | `comparable` | Both pass at 0.05 |
| 2, `mismatch_time` | 3 | `incompatible`, `valid_time_mismatch` | 18:00 UTC. Align valid times first |
| 3, `mismatch_units` | 3 | `incompatible`, `units_mismatch` | km/h. Obtain matching units first |
| 4, `unknown_meta.csv` | 0 | `index_space_only` | Bit-exact numbers. Units, coordinates, valid time and provenance unknown. Scientific pass false |
| 1 at 0.001 | 4 | `comparable` | Tolerance missed. Both pass flags false |

Field, frame and level for the matched pair were each 1. All five means were 12. Equal means would have selected every candidate. The host parsed JSON in a pipe, checked for escape characters in the diff responses, and compared the directory inventory after both tolerance runs. All 13 files and hashes were unchanged. No override, resampling, network request or artifact was part of this read-only comparison.

Separately, `python -B tools/check_data_contract.py` with the installed executable path passed six tests on Windows. The [checker](../tools/check_data_contract.py) exercises failures and explicit artifact requests in temporary storage, including a protected destination and independent PNG verification. The [Data Lab guide](datasets.md) and CLI require no agent host.
