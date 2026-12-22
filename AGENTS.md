# AGENTS.md — Project instructions for AI agents

## Environment

The Fortran toolchain (`gfortran`, `fpm`) comes from the `fortran` micromamba environment. It is put on `PATH` by [.envrc](.envrc) (direnv), so run commands from the repo root with direnv loaded (`direnv allow` once). Without direnv: `micromamba activate fortran`.

## Project overview

`hrweno` is a modern-Fortran library of high-resolution WENO schemes (up to 5th order) and TVD time integrators (Runge-Kutta up to 3rd order, 3rd order multi-step) for hyperbolic conservation laws. All methods follow Shu, ICASE 97-65 (1997), see `doc/Shu-WENO-notes.pdf`; equation numbers are cited in comments, keep them when editing.

- Language: Fortran 2018, free-form (Python is used only for the plotting scripts in `example/`, which need numpy/matplotlib/pandas and are not part of the library or CI)
- Build systems: **fpm** and **Meson**. The list of source, test and example files is explicit in the `meson.build` files, so update them when adding or renaming files. Keep the version in `meson.build` equal to that in `fpm.toml`, and the `test-drive` commit in `subprojects/test-drive.wrap` consistent with `fpm.toml`
- Dependencies: none; dev: `test-drive`

## Source layout

```
src/       — library: hrweno_kinds, _status, _weno, _tvdode, _fluxes, _grids
test/      — test-drive tests (test_*.f90), driver in main.f90
example/   — example1 (1D Burgers), example2 (2D PBE) + Python plotting scripts; benchmark_weno
output/    — example results (gifs are tracked, data files are not)
doc/       — Shu's notes; also the FORD page_dir
```

## Building and testing

```sh
fpm test --profile debug
fpm test --profile release
fpm run --example "example1*" --profile release
fpm run --example "example2*" --profile release
```

With Meson:

```sh
meson setup build_debug --buildtype=debug -Dbuild_tests=true -Dbuild_examples=true
meson compile -C build_debug
meson test -C build_debug --suite hrweno
```

After changing `weno%reconstruct`, compare its speed before and after, on the same computer (not run in CI, because timings there are unreliable):

```sh
fpm run --example benchmark_weno --profile release
```

CI ([test.yml](.github/workflows/test.yml)) runs debug and release tests plus both examples on Linux and Windows with gfortran 14 and 16, with both fpm and Meson. Run debug (bounds checking) and release before declaring work done.

API docs: `ford ./api-doc-ford.md` (output in `_site/`, generated, do not edit).

## Code conventions

- Lower-case free-form Fortran, 3-space indentation, `implicit none`, no implicit typing.
- Real kind is `dp` (double precision, `real64`) from `hrweno_kinds`; never hard-code precision. Literals: `1.0_dp`.
- Modules are named `hrweno_*`; each is `private` by default with an explicit `public` list.
- Public procedures are documented with FORD comments (`!!` after the declaration, `!!` for every argument, LaTeX in `\( \)`).
- No `do concurrent` in `src/` (plain `do` loops); it is fine in tests and examples.
- Prefer `pure` procedures. `weno%reconstruct` is performance-critical (called per step per dimension): avoid allocations and extra branching in it.
- Error handling (see `src/hrweno_status.f90`): the library never stops the program on its own initiative. Errors are described by `status_type` (`code`, fixed-length `msg`, `origin`, method `ok()`). Procedures that can fail take an optional `status` argument: use `status_reset(status)` at the start and `status_raise(code, origin, detail, status)` to report; `origin` is `module::procedure`. If `status` is absent, `status_raise` stops with a message (like `allocate` without `stat`); that is the only `error stop` in `src/`, do not add others. Constructors written as functions never stop: they return an object whose `status` component the caller checks, and later calls on a failed object report `hrweno_invalid_state`. A procedure that fails leaves its outputs untouched.
- Tests use test-drive; each module has a `test_*.f90` registered in `test/main.f90`. Every bug fix needs a regression test.
- Keep numerical changes verifiable against the paper (order of accuracy, known solutions), not just "tests still pass".

## Important notes

- Do not edit `_site/`, `build/`, or generated output data.
- Changing `fpm.toml` dependencies or CI workflows is allowed, but ask for confirmation first.
- Do not commit unless asked. Work is done on a separate branch, created from an up-to-date `main` and merged into it through a PR (the branch is deleted after merging); never push to `main` directly.
