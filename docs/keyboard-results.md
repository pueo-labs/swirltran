# Wave 1 keyboard and terminal-size experiment results (issue #4)

Program: `experiments/keyboard/test_keyboard.f90` (standard Fortran 2018, zero `iso_c_binding`, compiles cleanly under `-std=f2018 -pedantic -Wall -Wextra`).

## Methodology

Each test runs inside a real POSIX PTY (with controlling terminal `/dev/tty` attached), captures `termios` attributes before launch, verifies `stty -g` save/restore round-trip, sends `CSI 18 t` (`ESC[8;48;160t`, 11 bytes), polls with no key pending, sends `'q'` (byte 113), then sends Ctrl-C (byte 3), and checks that post-exit `termios` attributes match pre-launch attributes bit for bit.

## Results table

| Compiler | Version | Platform | Strict `-std=f2018` build | Formatted `input_unit` poll | `/dev/tty` stream poll | `CSI 18 t` size reply | Ctrl-C byte 3 | Exact `stty -g` restore |
|---|---|---|---|---|---|---|---|---|
| gfortran | 16.2.0 (`gcc:latest`) | Linux x86_64 (GitHub-hosted PTY) | PASS (0 warnings) | FAIL (EOF sticky, does not recover) | PASS (435k+ empty polls, then `'q'` = 113) | PASS (11/11 bytes) | PASS (byte 3) | PASS (exact `termios` match) |
| gfortran | - | macOS arm64 | not tested | not tested | not tested | not tested | not tested | not tested |
| LLVM flang | - | Linux x86_64 | not tested | not tested | not tested | not tested | not tested | not tested |
| Intel `ifx` | - | Linux x86_64 | not tested | not tested | not tested | not tested | not tested | not tested |
| LFortran | - | Linux x86_64 | not tested | not tested | not tested | not tested | not tested | not tested |

## Decision (current)

- On the reference compiler (gfortran 16.2.0 on Linux), the standard Fortran 2018 `/dev/tty` unformatted stream-read route with `stty -g` exact save/restore works cleanly for non-blocking keyboard polling, Ctrl-C capture, and `CSI 18 t` size replies with zero C bindings.
- All `stty` invocations remain isolated in `src/term/swirltran_tty.f90` with strict path and `stty -g` allowlist validation.
- Live interactive input remains planned for the default pure-Fortran build on compilers passing this table; any future target compiler that fails the stream route falls back to line-mode input in the default build, with live keys opt-in via `--profile extras`.
- Untested compilers remain explicitly marked *not tested* until verified on real hardware.
