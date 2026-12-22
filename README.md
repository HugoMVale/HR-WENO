# HR-WENO (High-Resolution Weighted Essentially Non-Oscillatory)

[![Test](https://github.com/HugoMVale/HR-WENO/actions/workflows/test.yml/badge.svg)](https://github.com/HugoMVale/HR-WENO/actions)
[![codecov](https://codecov.io/gh/HugoMVale/HR-WENO/branch/main/graph/badge.svg?token=1XL5LQSO9P)](https://codecov.io/gh/HugoMVale/HR-WENO)
[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)

<p align="center">
  <img src="output/example1/example1d.gif" width="500" alt="Solution of Burgers' equation with 5th order WENO">
</p>

## Description

This package is a modern-Fortran implementation of selected high-resolution [weighted essentially non-oscillatory (WENO)](https://en.wikipedia.org/wiki/WENO_methods) schemes and [total variation diminishing (TVD)](https://en.wikipedia.org/wiki/Total_variation_diminishing) integration methods for solving [hyperbolic conservation equations](https://en.wikipedia.org/wiki/Hyperbolic_partial_differential_equation).

In particular, the package includes:

* WENO schemes up to 5th order;
* explicit Runge-Kutta TVD methods up to 3rd order;
* explicit 3rd order multi-step TVD method.  

All numerical methods are described in detail by [Shu (1997)](doc/Shu-WENO-notes.pdf).

## Documentation

* This readme (start with that).
* [API Reference](https://hugomvale.github.io/HR-WENO/).
* [Changelog](CHANGELOG.md).

## Getting started

### Build

The easiest way to build/test the code and run the examples is by means of [`fpm`](https://fpm.fortran-lang.org/en/index.html). To run a given example, just do:

```sh
fpm run --example "example-filename" --profile release
```

and the numerical results will be stored in the [`output`](/output) subfolder. You can then use the provided Python scripts to read the data and plot the results.

To measure the speed of the WENO reconstruction on your computer, run:

```sh
fpm run --example benchmark_weno --profile release
```

Alternatively, the library can be built with [Meson](https://mesonbuild.com/). The tests and examples are optional (`build_tests` and `build_examples`). Run these commands from the root of the repository, because the examples write to the `output` subfolder:

```sh
meson setup build -Dbuild_tests=true -Dbuild_examples=true
meson compile -C build
meson test -C build --suite hrweno
./build/example/example1_burgers_1d_fv
```

### Usage

The ODE solvers (`rktvd` and `mstvd`) are called like most other solvers (e.g., LSODE): 

```fortran
use hrweno_tvdode, only: rktvd
...
type(rktvd) :: ode
...
! Initialize solver object
ode = rktvd(rhs, neq=size(u), order=3)
if (.not. ode%status%ok()) error stop ode%status%msg

! Integrate
time_start = 0.0_dp
time_end = 12.0_dp
dt = 1e-2_dp
time = time_start
num_time_points = 100
do i = 0, num_time_points
  time_out = time_end*i/num_time_points
  call ode%integrate(u, time, time_out, dt)
  call save_intermediate_results(u, time, ...)
end do
 ...
 ```

 The WENO reconstruction is even simpler to call:

 ```fortran
use hrweno_weno, only: weno
...
type(weno) :: myweno
...
! Initialize weno object
myweno = weno(ncells=100, k=3, eps=1e-6_dp)
if (.not. myweno%status%ok()) error stop myweno%status%msg

! Get reconstructed values at cell boundaries
call myweno%reconstruct(v, vl, vr)
...
```

Keep in mind that:

* the full order `(2k-1)` is reached on uniform grids and approached on smoothly varying ones, but it decreases to `k` on irregular grids;
* the reconstruction is only 1st order in the `k-1` cells next to each boundary, unless you include ghost cells in `v`;
* `eps` should scale with the square of the magnitude of `v`; the default (1e-6) is meant for values of order 1.

See the [API Reference](https://hugomvale.github.io/HR-WENO/) for details.

### Error handling

Constructors, such as `rktvd(...)` and `weno(...)`, never stop the program. If an input is invalid, the returned object has `status%ok()` false and a description in `status%msg`, so check `status` after creating an object, as shown above.

All other procedures that can fail take an optional `status` argument. If it is absent, an error stops the program with a message. To handle the error yourself, pass it:

```fortran
use hrweno_status, only: status_type
...
type(status_type) :: status
...
call ode%integrate(u, time, time_out, dt, status=status)
if (.not. status%ok()) print *, trim(status%origin), ": ", trim(status%msg)
```

## Examples

### Burgers' inviscid equation (1D)

This example ([`example1_burgers_1d_fv.f90`](/example/example1_burgers_1d_fv.f90)) illustrates the application of procedures `weno` and `rktvd` for solving [Burgers' inviscid equation](https://en.wikipedia.org/wiki/Burgers%27_equation) using a finite volume (FV) formulation. The results are depicted in the figure at the top of the page and demonstrate the excellent resolution of the shock wave.

### Population balance equation (2D)
This example ([`example2_pbe_2d_fv.f90`](/example/example2_pbe_2d_fv.f90)) illustrates the application of procedures `weno` and `mstvd` for solving a [population balance equation](https://en.wikipedia.org/wiki/Population_balance_equation) with 2 internal coordinates using a finite volume (FV) formulation. The results are depicted in the figure below and demonstrate the excellent resolution of the pulse.

<p align="center">
  <img src="output/example2/example2d.gif" width="600" alt="Solution of 2D PBE with 5th order WENO">
</p>
