# swirltran

A terminal fluid and weather simulation and numerical benchmark written in 100% standard Fortran, rendered in luminous phosphor green and amber (plus optional classic and modern themes). The terminal renderer stays a thin client over a reusable headless Fortran solver and offline scene-replay core. See [README.md](README.md) and [ROADMAP.md](ROADMAP.md).

## Layout and seams

- `src/core/`: terminal-free Fortran modules (kinds, status, pairwise reductions, RNG, OKLab palette, MAC/LBM/vorticity/SWE/Euler/MHD/3D/spherical-SWE solvers, NetCDF-3/VTK/scene-pack I/O, analysis, run summaries). Never imports `src/term/` or `src/extras/`, never emits escape codes, and never calls `stop` or `error stop`.
- `src/term/`: ANSI sequences, Kitty/Sixel/Sextant/Braille graphics (`swirltran_gfx`), preallocated half-block frame buffer, TUI studio (`swirltran_tui`), live embed facade (`swirltran_live`), plain screen-reader mode, and the sole module (`swirltran_tty`) allowed to invoke `stty` via `execute_command_line`.
- `src/extras/`: optional C-interop fallback, compiled only when explicitly enabled; never linked into the default build.
- `app/`: CLI executable (`main.f90` plus `swirltran_cli_util`, `swirltran_data_cli`, `swirltran_explore_cli`, `swirltran_bench_cli`, `swirltran_noaa_cli`, `swirltran_gallery`) owning terminal lifecycle and cleanup.
- `test/`: `fpm test` unit, oracle, determinism, and source-hygiene checks.
- Sources of truth: [README.md](README.md), [ROADMAP.md](ROADMAP.md), [docs/architecture.md](docs/architecture.md), [docs/math.md](docs/math.md), [docs/scene-pack.md](docs/scene-pack.md), and [fpm.toml](fpm.toml). Source, tests and manifests outrank prose.
- Agent scratch directory: `.agents/` (gitignored).

<!-- agent-baseline v1. Shared across repositories. Edit the canonical copy, not this block. -->
## Working agreements

### Start tidy, stop tidy
Work here may come from several agent tools, and sessions can end partway through a task.
- **Check first.** Before new work, run `git fetch --prune`, then check `git worktree list`, local and remote branches, and open PRs. Finish, merge or park leftover work instead of starting a parallel attempt. Squash merges hide merged work from ancestry, so check PR state, not only `git branch --merged`.
- **Checkpoint and hand off.** Commit and push at meaningful checkpoints. Before stopping, leave a short handoff note in the PR or commit message saying what is done and what is next.
- **Keep the tree clean.** Fixtures, scratch scripts, logs and generated output go only in the designated test or temp locations or this repository's gitignored agent scratch directory. Remove scratch artifacts before finishing.
- **Leave no orphans.** Merge promptly, delete merged branches, and close finished PRs and issues. Remove a worktree or branch only once its work is merged or pushed, never with `--force`. Run `git worktree prune` for entries whose directories are gone.
- **Goal state.** One `main` with CI passing. Never leave `main` red or work stranded on a side branch.
- **Ask when unclear.** If it is unclear whether leftover work should be finished, kept or removed, stop and ask instead of guessing.

### Evidence over assertion
- Done means the repository's own checks pass on the exact revision and the evidence matches the claim: a test, a smoke run, a measurement. Say which commands ran and what they showed.
- The author of a change never certifies its own work. Tests you wrote or changed are judged by CI or an independent reviewer, not by your summary.
- Never weaken, skip or delete a check, test or lint rule to get green. Fix the root cause, or stop and report.

### Stay current
- Use the latest stable release of dependencies, toolchains, actions and base images. Pins and lockfiles exist for reproducibility and are bumped by automation; they are never a reason to stay on an old version.
- Never downgrade or pin back to make CI pass. A hold needs a reason, a linked upstream issue and an expiry date, and is tracked as debt.
- Fix security advisories by updating.

### Privacy, spend and CI
- Privacy first: no telemetry, analytics or phone-home code. Network calls only for the product's stated purpose.
- No paid service calls, cloud resources or new spend without the owner's explicit approval. Add a dependency only with a stated need.
- Private repositories run CI only on the self-hosted runners, with no hosted fallback. Public repositories never use self-hosted runners.
- Never cancel CI runs, and never set `cancel-in-progress: true`.

### Writing and attribution
- No AI or tool attribution anywhere: no `Co-authored-by` trailer naming a tool, model or bot, no "Generated with" lines, and no tool names as credit in commits, PRs, issues, release notes, comments or docs.
- No em dashes, en dashes or emoji in anything written to the repository or forge.
- Instruction files name no individuals. Say "the owner" or "the maintainer".
<!-- end agent-baseline v1 -->

## Verify

Exact commands from [.github/workflows/ci.yml](.github/workflows/ci.yml):

```sh
fpm build
fpm test
fpm build --profile strict && fpm test --profile strict
fpm test --profile debug
fpm run
python3 -B tools/check_data_contract.py
python3 -B tools/check_open_meteo.py
```

Toolchain: configured in [.github/workflows/ci.yml](.github/workflows/ci.yml) and [fpm.toml](fpm.toml). Do not restate versions here.

## Repository gates

- **Language rule:** standard Fortran 2018 only in the default build; zero `iso_c_binding`, `bind(c)`, OpenMP directives (`!$omp`), external libraries, or BLAS/cuTENSOR substitution (`-fexternal-blas`, `-fexternal-blas64`, `cutensorex`). Compile-only flags that parallelize or offload `do concurrent` belong only on documented benchmark rows, never in the default build.
- **Zero network and zero telemetry:** the Fortran application performs no network calls and reads only local files or offline scene packs.
- **Public CI:** this repository is public and runs CI only on GitHub-hosted runners. Merge work back into one CI-passing `main` at the end of every wave.
- **Code quality:** follow the module, kind, `pure`, zero-implicit-`save`, and error-handling contract in [docs/architecture.md](docs/architecture.md).

## Deeper docs

- [README.md](README.md): pitch, language rule, goals and quickstart.
- [ROADMAP.md](ROADMAP.md): wave-by-wave plan and exit criteria.
- [docs/architecture.md](docs/architecture.md): module layout, Fortran code quality standard, `fpm` profiles and toolchain guide.
- [docs/math.md](docs/math.md): kernel equations, derivations, stability analysis and verified Fortran oracles.
- [docs/scene-pack.md](docs/scene-pack.md): offline versioned scene-pack format, synthetic generator and archive replay.
- [docs/research.md](docs/research.md) and [docs/heritage.md](docs/heritage.md): prior art, checked claims and Fortran heritage.
