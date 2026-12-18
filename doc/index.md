---
title: Numerical methods
---

All methods implemented in this library are described in the lecture notes of Shu:

> C.-W. Shu, *Essentially Non-Oscillatory and Weighted Essentially Non-Oscillatory Schemes for Hyperbolic Conservation Laws*, ICASE Report No. 97-65, 1997. [PDF](./Shu-WENO-notes.pdf)

The comments in the source code refer to the equations and pages of these notes:

| Method                                                   | Module              | Equations                              |
|----------------------------------------------------------|---------------------|----------------------------------------|
| WENO reconstruction (1st, 3rd and 5th order)             | [[hrweno_weno]]     | 2.10, 2.20, 2.51, 2.58-2.59, 2.62-2.63 |
| Godunov flux                                             | [[hrweno_fluxes]]   | 2.70                                   |
| Lax-Friedrichs flux                                      | [[hrweno_fluxes]]   | 2.72                                   |
| TVD Runge-Kutta (1st, 2nd and 3rd order)                 | [[hrweno_tvdode]]   | 4.10, 4.11                             |
| TVD multi-step (3rd order)                               | [[hrweno_tvdode]]   | 4.26                                   |

The order of accuracy of the WENO reconstruction depends on the grid, the treatment of the boundaries and the parameter `eps`. See the notes in the documentation of [[weno]].
