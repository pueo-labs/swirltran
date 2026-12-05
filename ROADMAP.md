# Roadmap

Status: early idea. Waves are ordered; each one has an exit criterion that can be checked, so a wave is either done or not. Dates are intentionally absent.

## Wave 0: skeleton (done when this commit lands)

- fpm project builds with gfortran, no dependencies.
- ANSI module with the phosphor palette (green and amber), truecolor and 256-color output, plain fallback, `NO_COLOR` honored.
- A test pattern program and unit checks run by `fpm test`.
- CI runs `fpm build` and `fpm test`.

**Exit:** `fpm build && fpm test && fpm run` succeeds on a clean checkout and in CI.

## Wave 1: first smoke

- 2D incompressible smoke solver using the stable-fluids method (semi-Lagrangian advection, pressure projection), on a fixed grid, serial, whole-array style where it is natural.
- Fixed-time-step main loop, double buffering, frame render to the terminal (one frame per cursor-home, no scrolling).
- Terminal size read without non-Fortran help (fixed default plus a command-line size option).
- Clean exit path: cursor restored and colors reset on quit or error.

**Exit:** a seeded run is reproducible bit for bit on the same compiler and flags, total mass of the dye field is conserved within a stated tolerance in a closed box, and the smoke visibly swirls at 30 frames per second on a 160x96 grid on a recent laptop CPU.

## Wave 2: benchmark harness

- A `bench` program that runs N steps with no rendering and prints cells per second and time per solver stage.
- The same solver in three variants: whole-array statements, `do concurrent`, and explicit loops as the baseline.
- Compiler flag matrix documented (including `-ftree-parallelize-loops` for gfortran).
- Results table committed with the compiler version, flags and CPU description.

**Exit:** one command reproduces the table; the table shows which variant wins and by how much, with variance across at least five runs.

## Wave 3: weather

- Add a temperature field and buoyancy (Boussinesq style): a warm floor and a cool ceiling give convection cells and plumes.
- Moisture and a simple condensation rule so clouds can form and fade.
- Palette modes that map temperature and cloud density onto the phosphor ramps.

**Exit:** a documented scenario produces recognisable rolling convection cells, and a test checks that heat input raises the mean temperature as expected.

## Wave 4: second solver

- Add a lattice Boltzmann (D2Q9) solver behind the same render and benchmark interface, and optionally a shallow-water solver.
- Compare solvers on speed and look, using the same harness.

**Exit:** the benchmark table covers every solver and variant; the research notes record which one is the default and why.

## Wave 5: parallel and polish

- Coarray version across images, with a halo exchange, if the compiler support is solid enough at that point.
- Interactive controls (keyboard only): pause, step, change palette, add heat or smoke.
- Scenario presets, a recorded demo, and a decision on distribution (packaging, registry listing).

**Exit:** the coarray variant matches the serial result within tolerance and scales on at least two images; the README shows a demo and the benchmark table.

## Open questions

- License. None is set yet.
- Minimum compiler: the code should stay inside the Fortran 2018 subset gfortran supports well. Fortran 2023 features are used only when more than one compiler accepts them.
- Terminal size without C: standard Fortran has no ioctl. Options are an environment variable, a command-line option, or an ANSI cursor-position query read back from stdin. Wave 1 decides.
