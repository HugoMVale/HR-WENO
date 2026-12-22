# Changelog

## Unreleased

### Added

* Meson build, as an alternative to fpm, with options to build the tests and the examples.

## 0.2.0 (2026-12-18)

This version fixes errors in the numerical results, makes the WENO reconstruction 5 to 13 times faster (3rd and 5th order), and changes the interface. Existing programs must be adapted, see [Breaking changes](#breaking-changes).

### Results that change

* **WENO on non-uniform grids.** The reconstruction at the left boundary of the cells (`vl`) used the constants of the wrong cell. On irregular grids it was only 1st order accurate. Results on uniform grids are not affected.
* **`mstvd` output times.** The integration now ends at the first step that reaches `tout`. Before, it always took at least 4 steps in the first call, and one step too many if `t` was equal to `tout`.
* **`rktvd` output times.** The last step is now shortened, so that the integration ends exactly at `tout`.

### Breaking changes

| 0.1.0 | 0.2.0 |
|---|---|
| `hrweno_kinds`: `rk`, with the precision chosen by a preprocessor macro (`REAL32`, `REAL64`, `REAL128`) | `dp`, always double precision |
| `weno`: `ierr`, `msg` | `status%code`, `status%msg` |
| `weno`: `k`, `ncells`, `eps` | `get_k()`, `get_ncells()`, `get_eps()` |
| `weno`: `cnu`; `hrweno_weno`: `c1`, `c2`, `c3` | removed |
| `rktvd`, `mstvd`: `msg` | `status%msg` |
| `rktvd`, `mstvd`: `neq`, `order`, `fevals` | `get_neq()`, `get_order()`, `get_fevals()` |
| `rktvd`, `mstvd`: `istate` | removed; to start another problem with `mstvd`, use `call ode%reset()` |
| `grid1`: `scale` | `spacing` |
| `grid1`: `left` and `right` are pointers | allocatable arrays |

The behavior in case of error has also changed:

* Constructors (`weno(...)`, `rktvd(...)`, `mstvd(...)`) no longer stop the program if an input is invalid. The returned object has `status%ok()` false, so **`status` must be checked** after creating an object.
* All other procedures that can fail have an optional argument `status`. If it is absent, an error stops the program.
* The following cases are now reported as errors:
    * arrays with the wrong size, and objects that were not successfully initialized;
    * `xedges` not strictly increasing, and values that are not finite;
    * grids with cells of zero width, or edges that overflow;
    * a time step that is zero or too small to change `t` (before, the integration could never end);
    * a different `dt` or `t` between calls to `mstvd%integrate`, unless `reset` is called (before, the results were wrong).

### Added

* Module `hrweno_status`, with the type `status_type` and the status codes.
* `godunov`: optional argument `vcrit`, with the stationary points of the flux function. It is required for correct results near sonic points, e.g., `vcrit=[0.0_dp]` for Burgers' equation.
* `mstvd`: method `reset`.
* Benchmark program for the WENO reconstruction (`benchmark_weno`).

### Fixed

* `weno`: undefined behavior if the argument `k` was omitted.
* `grid1%geometric`: invalid grid if `ratio` is equal or very close to 1, or if `ratio**ncells` overflows.
* `grid1%log`: invalid grid if `xmax/xmin` overflows.
* `grid1`: a copy of a grid depended on the original.
* `mstvd`: the number of function evaluations did not include all calls.
* Plotting scripts: error with pandas 3.

### Changed

* The library no longer depends on `stdlib`.
* The license in `fpm.toml` is now MIT, in agreement with `LICENSE.md` (before, it was Apache-2.0 or MIT).
* The documentation describes the limits of the WENO reconstruction (irregular grids, boundaries and choice of `eps`).

## 0.1.0

First version.
