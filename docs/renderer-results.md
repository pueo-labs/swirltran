# Wave 1 / Issue #5 Renderer Verification Results

Measured on GitHub-hosted Linux x86_64 CI (run `47963120846`, GCC 16.2.0 `-std=f2018 -O3`, `160x96` truecolor amber half-block swirl field, `hysteresis = 4`, `quant_step = 3`, DEC 2026 synchronized output enabled).

Reproduce locally on any POSIX terminal:

```sh
COLORTERM=truecolor fpm run --profile release -- --demo noise --fps 30 --seconds 60 --stats
```

## 1. Byte-Budget Accounting (`160x96` -> `160x48` Half-Block Cells)

| Representation | Bytes / frame | Reduction vs naive | Notes |
|---|---:|---:|---|
| Naive worst-case separate FG+BG 24-bit SGR (`41 B/cell`) | `314,880 B` | `1.00x` | Upper bound before sync/cursor controls |
| Naive worst-case combined 24-bit SGR (`39 B/cell`) | `299,520 B` | `1.05x` | Maximal-entropy cell-by-cell paint |
| Initial full paint (`frame 1`, run-length + solid-cell elision) | `137,634 B` | `2.18x` | Deterministic first frame |
| Steady-state `frames 2..1800` (`swirl`, mean / p50 / p99) | `59,151 B` / `57,343 B` / `83,278 B` | **`5.06x`** | Diffed + cost-aware cursor jumps + hysteresis (`K=4`) |
| Steady-state `check_renderer` (`frames 31..60` mean) | `49,772 B` | **`6.02x`** | Verified against virtual reference canvas |

## 2. 60-Second Real-Terminal Measurements (4 Distinct Terminal Environments)

All four terminals ran `--demo noise --fps 30 --seconds 60 --no-alt --stats` on real PTYs with full kernel backpressure (no stdout redirection to a pipe):

| Terminal | Class | Frames (60 s) | Achieved FPS | `frame_build` p50 / p99 | `frame_write` p50 / p99 | `frame_total` p50 / p99 | Steady mean bytes | Pacing CPU |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`tmux 3.5a`** (`160x50`) | Modern VT100 / 24-bit multiplexer | `1800` | **`30.00`** | `0.287 / 0.329 ms` | `3.493 / 9.559 ms` | `4.280 / 10.395 ms` | `59.2 KB` | `89.6%` |
| **`XTerm(398)`** (`160x50`, Xvfb) | Classic X11 graphical terminal emulator | `1800` | **`30.00`** | `0.289 / 0.329 ms` | `2.374 / 7.250 ms` | `3.125 / 7.942 ms` | `59.2 KB` | `91.8%` |
| **`GNU Screen 4.09.01`** (`160x50`) | Classic terminal multiplexer | `1800` | **`30.00`** | `0.294 / 0.331 ms` | `1.095 / 4.877 ms` | `1.887 / 5.632 ms` | `59.2 KB` | `96.5%` |
| **`115,200 bps` PTY** (`11.52 KB/s`) | Deliberately slow serial / congested link | `14` (`62.65 s`) | **`0.22`** | `0.294 / 0.309 ms` | `4450.9 / 11683.2 ms` | `4451.8 / 11684.0 ms` | `45.3 KB` | `0.0%` |

### Key Takeaways

- **Frame assembly is sub-millisecond everywhere:** `frame_build_ms` p99 is `0.33 ms` (< 1% of a `33.3 ms` 30 FPS budget), proving preallocated LUT + diff encoding is never the bottleneck.
- **All three local terminals clear the 33 ms p99 budget by 3x to 6x:** `tmux` (`10.4 ms`), graphical `XTerm(398)` (`7.9 ms`), and `GNU Screen` (`5.6 ms`) all lock cleanly at `30.00 FPS` over a full 60-second run.
- **Slow-link honesty:** on a `115,200 bps` (`11.52 KB/s`) serial link, even a `5x`-compressed `~45-59 KB` truecolor frame saturates the wire at `4.45 s/frame` (`0.22 FPS`, `0.0%` pacing CPU as `write()` blocks in the kernel). For genuinely bandwidth-constrained links, use `--plain` (zero-ESC append-only text) or `--scale small` (`80x48`).

## 3. Multi-Compiler 300 KB Single-Write & UTF-8 Half-Block Verification (Issue #5 Scope 1)

| Compiler | Platform | Single `write(output_unit, '(a)', advance='no')` size | Inserted newlines | `E2 96 80` (`▀`) self-test |
|---|---|---:|---:|---|
| **GCC gfortran 16.2.0** | Linux x86_64 / macOS arm64 / Windows x86_64 | `261 KB` / `307,200 B` | `0` | PASS (`T`) |
| **LLVM Flang 22.1.8** | Linux x86_64 (`ubuntu-latest`) | `307,200 B` | `0` | PASS (`T`) |
