# Wave 1 & Wave 8 keyboard and terminal-size experiment results (issue #4)

Program: `experiments/keyboard/test_keyboard.f90` (standard Fortran 2018, zero `iso_c_binding`, compiles cleanly under `-std=f2018 -pedantic -Wall -Wextra`).

## Methodology

Each test runs inside a real POSIX PTY (with controlling terminal `/dev/tty` attached), captures `termios` attributes before launch, verifies `stty -g` save/restore round-trip (GNU colon-hex on Linux, BSD `gfmt1:` on macOS), sends a split/partial `CSI 18 t` reply (`ESC[8;48;` followed by a 40 ms pause then `160t`, 11 bytes total), polls with no key pending, sends `'q'` (byte 113), then sends Ctrl-C (byte 3), and checks that post-exit `termios` attributes match pre-launch attributes bit for bit.

## Results table

| Compiler | Version | Platform | Strict `-std=f2018` build | Formatted `input_unit` poll | `/dev/tty` stream poll | Split `CSI 18 t` size reply | Ctrl-C byte 3 | Exact `stty -g` restore |
|---|---|---|---|---|---|---|---|---|
| gfortran | 16.2.0 (`gcc:latest`) | Linux x86_64 (GitHub-hosted PTY) | PASS (0 warnings) | FAIL (EOF sticky, does not recover) | PASS (435k+ empty polls, then `'q'` = 113) | PASS (11/11 bytes) | PASS (byte 3) | PASS (exact `termios` match) |
| gfortran | 16.2.0 (Homebrew GCC) | macOS 15 arm64 (Apple Silicon PTY) | PASS (0 warnings) | FAIL (EOF sticky, does not recover) | PASS (604,701 empty polls, then `'q'` = 113) | PASS (11/11 bytes) | PASS (byte 3) | PASS (exact BSD `termios` match) |
| LLVM flang | - | Linux x86_64 | not tested | not tested | not tested | not tested | not tested | not tested |
| Intel `ifx` | - | Linux x86_64 | not tested | not tested | not tested | not tested | not tested | not tested |
| LFortran | - | Linux x86_64 | not tested | not tested | not tested | not tested | not tested | not tested |

## Decision

- On both primary POSIX target platforms (Linux x86_64 and macOS arm64, GCC 16.2.0), the standard Fortran 2018 `/dev/tty` unformatted stream-read route with `stty -g` exact save/restore works cleanly for non-blocking keyboard polling, Ctrl-C capture, and split/partial `CSI 18 t` size replies with zero C bindings.
- Live interactive input (`--interactive`, `p` pause, `.` step, `t` theme, `h` HUD, `+` pulse, `q`/Ctrl-C clean exit) therefore stays in the default pure-Fortran build on passing compilers, with every `stty` invocation isolated in `src/term/swirltran_tty.f90` behind strict path and `stty -g` allowlists.
- Any future compiler that fails the `/dev/tty` stream route falls back to line-mode input in the default build, with live keys opt-in via `--profile extras`.
- Untested compilers remain explicitly listed as *not tested* until verified on real hardware.
