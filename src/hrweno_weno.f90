module hrweno_weno
!!   This module contains a collection of high-resolution weighted essentially non-oscillatory
!! (WENO) schemes for *arbitrary* (uniform or non-uniform) finite volume/difference methods.
!!   Source: ICASE 97-65 by Shu, 1997.

   use ieee_arithmetic, only: ieee_is_finite
   use hrweno_kinds, only: dp
   use hrweno_status, only: status_type, hrweno_invalid_argument, &
                            hrweno_size_mismatch, hrweno_invalid_state, &
                            status_reset, status_raise
   implicit none
   private

   public :: weno

   type :: weno
   !! WENO class.
      type(status_type) :: status = status_type(hrweno_invalid_state, "object not initialized", "")
         !! Status of the object: `status%ok()` is true if it was successfully initialized.
         !! Must be checked by the caller after initialization.
      integer, private :: ncells = 0
         !! Number of cells.
      integer, private :: k = 3
         !! Number of cells per candidate stencil (k = 1, 2 or 3). The order of the method is
         !! (2k - 1).
      real(dp), private :: eps = 1e-6_dp
         !! Numerical smoothing factor, see `reconstruct`.
      real(dp), allocatable, private :: c(:, :, :)
         !! Array(0:ncells, 0:k-1, -1:k-1) of constants \( c_{rj} \) of the candidate stencils.
         !! c(i, j, r) refers to the right boundary of cell i, \( x_{i+1/2} \); i = 0 is the left
         !! boundary of the grid. The cell is the first index, so that the loop over the cells can
         !! be vectorized. Not allocated if k = 1.
   contains
      procedure, pass(self) :: reconstruct => weno_reconstruct
      procedure, pass(self) :: get_ncells => weno_get_ncells
      procedure, pass(self) :: get_k => weno_get_k
      procedure, pass(self) :: get_eps => weno_get_eps
   end type weno

   interface weno
      module procedure :: weno_init
   end interface weno

contains

   pure type(weno) function weno_init(ncells, k, eps, xedges) result(self)
   !! Initialize `weno` object.
   !!
   !! @note
   !! If the grid is not uniform, the user must supply the edges of the grid.
   !!
   !! @note
   !! This function never stops the program. If an input is invalid, the returned object has
   !! `status%ok()` false and a description in `status%msg`; the caller must check `status`.
      integer, intent(in) :: ncells
         !! Number of cells.
      integer, intent(in), optional :: k
         !! (2k - 1) is the order of reconstruction within the cell (1 <= k <= 3). By default,
         !! k = 3, i.e. 5th order reconstruction.
      real(dp), intent(in), optional :: eps
         !! Numerical smoothing factor (default=1e-6). It should scale with the square of the
         !! magnitude of the data, see `reconstruct`.
      real(dp), intent(in), optional :: xedges(0:)
         !! Vector(0:ncells) of cell edges, strictly increasing;
         !! xedges(i) is the value of x at the right boundary of cell i, \( x_{i+1/2} \);
         !! xedges(i-1) is the value of x at the left boundary of cell i, \( x_{i-1/2} \).

      integer :: i

      ! Check inputs
      if (ncells < 1) then
         call fail("Invalid input 'ncells'. Valid range: ncells >= 1.")
         return
      end if

      if (present(k)) then
         if (k < 1 .or. k > 3) then
            call fail("Invalid input 'k'. Valid range: 1 <= k <= 3.")
            return
         end if
      end if

      if (present(eps)) then
         if (.not. ieee_is_finite(eps)) then
            call fail("Invalid input 'eps'. Valid range: eps > epsilon.")
            return
         end if
         if (.not. (eps > epsilon(1.0_dp))) then
            call fail("Invalid input 'eps'. Valid range: eps > epsilon.")
            return
         end if
      end if

      if (present(xedges)) then
         if (size(xedges) /= ncells + 1) then
            call fail("Invalid input 'xedges': size(xedges) /= ncells + 1.")
            return
         end if
         if (.not. all(ieee_is_finite(xedges))) then
            call fail("Invalid input 'xedges'. Valid range: strictly increasing values.")
            return
         end if
         if (.not. all(xedges(1:ncells) > xedges(0:ncells - 1))) then
            call fail("Invalid input 'xedges'. Valid range: strictly increasing values.")
            return
         end if
      end if

      ! Set object
      self%ncells = ncells
      if (present(k)) self%k = k
      if (present(eps)) self%eps = eps

      ! Compute constants of the candidate stencils; for k = 1 there is nothing to reconstruct
      if (self%k > 1) then
         allocate (self%c(0:ncells, 0:self%k - 1, -1:self%k - 1))
         if (present(xedges)) then
            call calc_constants(self%k, ncells, xedges, self%c)
         else
            ! The constants do not depend on the cell width, so that we can use a unit width
            call calc_constants(self%k, ncells, [(real(i, dp), i=0, ncells)], self%c)
         end if
      end if

      self%status = status_type()

   contains

      pure subroutine fail(text)
         character(*), intent(in) :: text
         self%status = status_type(hrweno_invalid_argument, text, "hrweno_weno::weno")
      end subroutine fail

   end function weno_init

   pure integer function weno_get_ncells(self) result(res)
   !! Number of cells.
      class(weno), intent(in) :: self
         !! Object.

      res = self%ncells

   end function weno_get_ncells

   pure integer function weno_get_k(self) result(res)
   !! Number of cells per candidate stencil. The order of the method is (2k - 1).
      class(weno), intent(in) :: self
         !! Object.

      res = self%k

   end function weno_get_k

   pure real(dp) function weno_get_eps(self) result(res)
   !! Numerical smoothing factor.
      class(weno), intent(in) :: self
         !! Object.

      res = self%eps

   end function weno_get_eps

   pure subroutine weno_reconstruct(self, v, vl, vr, status)
   !!   This subroutine implements the (2k-1)th order WENO method for *arbitrary* (uniform or
   !! non-uniform) finite volume/difference schemes described in ICASE 97-65 (Shu, 1997).
   !!   The method is applicable to scalar as well as multicomponent problems. In the latter
   !! case, the reconstruction is applied in a component-by-component fashion.
   !!   The scheme below depicts a generic finite *volume* discretization and the notation
   !! used (see Arguments).
   !!```
   !! --0--|--1--| ...  |--(i-1)--|-------(i)-------|--(i+1)--| .... |--nc--|--(ncells+1)---
   !!                              ^               ^
   !!                              vl(i)           vr(i)
   !!                              v_{i-1/2}^+     v_{i+1/2}^-
   !!```
   !!   The procedure can equally be used for finite difference methods. In that case, 'v'
   !! is not the average cell value, but rather the flux! See section 2.3.2, page 22.
   !!
   !! @note
   !!   The order (2k-1) is only reached on uniform grids, or approached on smoothly varying
   !! grids. The linear weights and the smoothness indicators are those of a uniform grid, so
   !! that the order decreases to k on irregular grids.
   !!
   !! @note
   !!   Beyond the domain, 'v' is assumed constant and equal to the value of the first/last
   !! cell. Therefore, the reconstruction is only 1st order in the (k-1) cells next to each
   !! boundary. To avoid this, include (k-1) ghost cells on each side in 'v' (and in 'ncells'
   !! and 'xedges'), with values according to the boundary conditions, and ignore the results in
   !! those cells.
   !!
   !! @note
   !!   The smoothness indicators are proportional to the square of 'v', and they are compared
   !! with 'eps'. If 'v' is much smaller than 1, the default 'eps' dominates and the scheme
   !! oscillates near discontinuities. Use, e.g., `eps = 1e-6*V**2`, where V is the
   !! typical magnitude of 'v', or scale 'v' to be of order 1 (required if V < 1e-5, because
   !! 'eps' must be larger than the machine epsilon).
   !!
   !! @note
   !!   For a scalar 1D problem, this procedure is called once per evaluation of the
   !! derivative. In contrast, for a scalar 2D problem, it is called (ncells1+ncells2) times. So,
   !! efficiency is very important. For this reason, there is a specific implementation for each
   !! order, without inner loops.
      class(weno), intent(in) :: self
         !! Object.
      real(dp), intent(in) :: v(:)
         !! Vector(ncells) of *average* cell values (if finite volume).
      real(dp), intent(out) :: vl(:)
         !! Vector(ncells) of reconstructed v at left boundary of cell i, \(v_{i-1/2}^+\).
      real(dp), intent(out) :: vr(:)
         !! Vector(ncells) of reconstructed v at right boundary of cell i, \(v_{i+1/2}^-\).
      type(status_type), intent(out), optional :: status
         !! Returned status: `status%code` is `hrweno_ok` on success, `hrweno_invalid_state` if
         !! the object was not successfully initialized, `hrweno_size_mismatch` if the size of an
         !! array is not `ncells`. If absent, an error stops the program.

      call status_reset(status)

      if (.not. self%status%ok()) then
         call status_raise(hrweno_invalid_state, "hrweno_weno::reconstruct", &
                           "weno object not initialized or initialization failed.", status)
         return
      end if

      if (size(v) /= self%ncells .or. size(vl) /= self%ncells .or. size(vr) /= self%ncells) then
         call status_raise(hrweno_size_mismatch, "hrweno_weno::reconstruct", &
                           "size of 'v', 'vl' and 'vr' must be equal to 'ncells'.", status)
         return
      end if

      select case (self%k)
      case (1)
         vl = v
         vr = v
      case (2)
         call reconstruct_k2(self%ncells, self%eps, self%c, v, vl, vr)
      case (3)
         call reconstruct_k3(self%ncells, self%eps, self%c, v, vl, vr)
      end select

   end subroutine weno_reconstruct

   pure subroutine reconstruct_k2(nc, eps, c, v, vl, vr)
   !! Reconstruction algorithm for k = 2 (3rd order), see `weno_reconstruct`. The arguments are
   !! assumed valid.
      integer, intent(in) :: nc
         !! Number of cells.
      real(dp), intent(in) :: eps
         !! Numerical smoothing factor.
      real(dp), intent(in) :: c(0:nc, 0:1, -1:1)
         !! Constants of the candidate stencils, see `weno`.
      real(dp), intent(in) :: v(:)
         !! Vector(nc) of average cell values.
      real(dp), intent(out) :: vl(:)
         !! Vector(nc) of reconstructed v at left boundary of cell i.
      real(dp), intent(out) :: vr(:)
         !! Vector(nc) of reconstructed v at right boundary of cell i.

      ! Linear weights
      real(dp), parameter :: d0 = 2.0_dp/3, d1 = 1.0_dp/3
      real(dp) :: vext(0:nc + 1)
      real(dp) :: beta0, beta1, w0, w1, vr0, vr1, vl0, vl1
      integer :: i

      ! Extend with 1 ghost cell on each side
      vext(1:nc) = v
      vext(0) = v(1)
      vext(nc + 1) = v(nc)

      do i = 1, nc

         ! Smoothness indicators, equation 2.62
         beta0 = (vext(i + 1) - vext(i))**2
         beta1 = (vext(i) - vext(i - 1))**2

         ! Nonlinear weights, except for the factor 'd' and the normalization,
         ! equations 2.58-2.59 and procedure 2.2-4
         w0 = 1/(eps + beta0)**2
         w1 = 1/(eps + beta1)**2

         ! Candidates at the right boundary (r = 0, 1), equations 2.10, 2.51
         vr0 = c(i, 0, 0)*vext(i) + c(i, 1, 0)*vext(i + 1)
         vr1 = c(i, 0, 1)*vext(i - 1) + c(i, 1, 1)*vext(i)

         ! Candidates at the left boundary, i.e., the right boundary of cell (i - 1)
         vl0 = c(i - 1, 0, -1)*vext(i) + c(i - 1, 1, -1)*vext(i + 1)
         vl1 = c(i - 1, 0, 0)*vext(i - 1) + c(i - 1, 1, 0)*vext(i)

         ! Procedure 2.2-5; the linear weights are reversed at the left boundary
         vr(i) = (d0*w0*vr0 + d1*w1*vr1)/(d0*w0 + d1*w1)
         vl(i) = (d1*w0*vl0 + d0*w1*vl1)/(d1*w0 + d0*w1)

      end do

   end subroutine reconstruct_k2

   pure subroutine reconstruct_k3(nc, eps, c, v, vl, vr)
   !! Reconstruction algorithm for k = 3 (5th order), see `weno_reconstruct`. The arguments are
   !! assumed valid.
      integer, intent(in) :: nc
         !! Number of cells.
      real(dp), intent(in) :: eps
         !! Numerical smoothing factor.
      real(dp), intent(in) :: c(0:nc, 0:2, -1:2)
         !! Constants of the candidate stencils, see `weno`.
      real(dp), intent(in) :: v(:)
         !! Vector(nc) of average cell values.
      real(dp), intent(out) :: vl(:)
         !! Vector(nc) of reconstructed v at left boundary of cell i.
      real(dp), intent(out) :: vr(:)
         !! Vector(nc) of reconstructed v at right boundary of cell i.

      ! Linear weights
      real(dp), parameter :: d0 = 0.3_dp, d1 = 0.6_dp, d2 = 0.1_dp
      real(dp) :: vext(-1:nc + 2)
      real(dp) :: beta0, beta1, beta2, w0, w1, w2, vr0, vr1, vr2, vl0, vl1, vl2
      integer :: i

      ! Extend with 2 ghost cells on each side
      vext(1:nc) = v
      vext(:0) = v(1)
      vext(nc + 1:) = v(nc)

      do i = 1, nc

         ! Smoothness indicators, equation 2.63
         beta0 = 13.0_dp/12*(vext(i) - 2*vext(i + 1) + vext(i + 2))**2 &
                 + 1.0_dp/4*(3*vext(i) - 4*vext(i + 1) + vext(i + 2))**2

         beta1 = 13.0_dp/12*(vext(i - 1) - 2*vext(i) + vext(i + 1))**2 &
                 + 1.0_dp/4*(vext(i - 1) - vext(i + 1))**2

         beta2 = 13.0_dp/12*(vext(i - 2) - 2*vext(i - 1) + vext(i))**2 &
                 + 1.0_dp/4*(vext(i - 2) - 4*vext(i - 1) + 3*vext(i))**2

         ! Nonlinear weights, except for the factor 'd' and the normalization,
         ! equations 2.58-2.59 and procedure 2.2-4
         w0 = 1/(eps + beta0)**2
         w1 = 1/(eps + beta1)**2
         w2 = 1/(eps + beta2)**2

         ! Candidates at the right boundary (r = 0, 1, 2), equations 2.10, 2.51
         vr0 = c(i, 0, 0)*vext(i) + c(i, 1, 0)*vext(i + 1) + c(i, 2, 0)*vext(i + 2)
         vr1 = c(i, 0, 1)*vext(i - 1) + c(i, 1, 1)*vext(i) + c(i, 2, 1)*vext(i + 1)
         vr2 = c(i, 0, 2)*vext(i - 2) + c(i, 1, 2)*vext(i - 1) + c(i, 2, 2)*vext(i)

         ! Candidates at the left boundary, i.e., the right boundary of cell (i - 1)
         vl0 = c(i - 1, 0, -1)*vext(i) + c(i - 1, 1, -1)*vext(i + 1) + c(i - 1, 2, -1)*vext(i + 2)
         vl1 = c(i - 1, 0, 0)*vext(i - 1) + c(i - 1, 1, 0)*vext(i) + c(i - 1, 2, 0)*vext(i + 1)
         vl2 = c(i - 1, 0, 1)*vext(i - 2) + c(i - 1, 1, 1)*vext(i - 1) + c(i - 1, 2, 1)*vext(i)

         ! Procedure 2.2-5; the linear weights are reversed at the left boundary
         vr(i) = (d0*w0*vr0 + d1*w1*vr1 + d2*w2*vr2)/(d0*w0 + d1*w1 + d2*w2)
         vl(i) = (d2*w0*vl0 + d1*w1*vl1 + d0*w2*vl2)/(d2*w0 + d1*w1 + d0*w2)

      end do

   end subroutine reconstruct_k3

   pure subroutine calc_constants(k, nc, xedges, c)
   !!   This subroutine computes the array of constants 'c(i,j,r)' of the candidate stencils, for
   !! an arbitrary grid.
   !!
   !! @note
   !!   This procedure is only called a small number of times (as many as the number of spatial
   !! dimensions) at the *start* of the simulation. So, there is no point in doing complex
   !! optimizations.
      integer, intent(in) :: k
         !! Number of cells per candidate stencil.
      integer, intent(in) :: nc
         !! Number of cells.
      real(dp), intent(in) :: xedges(0:)
         !! Vector(0:nc) of cell edges.
      real(dp), intent(out) :: c(0:, 0:, -1:)
         !! Array(0:nc, 0:k-1, -1:k-1) of constants, see `weno`.

      real(dp) :: prod1, prod2, sum1, sum2, dx
      real(dp), allocatable, target :: xext(:)
      real(dp), dimension(:), pointer :: xl, xr
      integer :: i, j, l, ng, m, q, r

      ! Allocate extended grid with (k+1) ghost cells on each side
      ng = k + 1
      allocate (xext(0 - ng:nc + ng))
      xext(0:nc) = xedges

      ! Extend to the left linearly
      dx = xext(1) - xext(0)
      do i = -1, lbound(xext, 1), -1
         xext(i) = xext(i + 1) - dx
      end do

      ! Extend to the right linearly
      dx = xext(nc) - xext(nc - 1)
      do i = nc + 1, ubound(xext, 1)
         xext(i) = xext(i - 1) + dx
      end do

      ! Get pointers to left and right cell boundaries
      xl(1 - ng:) => xext(lbound(xext, 1):ubound(xext, 1) - 1)
      xr(1 - ng:) => xext(lbound(xext, 1) + 1:ubound(xext, 1))

      ! Compute array of constants 'c' for each grid position
      ! Equation 2.20, page 6.
      ! i = 0 is required for the left boundary of the first cell
      do i = 0, nc
         do r = -1, k - 1
            do j = 0, k - 1

               sum2 = 0.0_dp
               do m = j + 1, k

                  prod2 = 1.0_dp
                  do l = 0, k
                     if (l == m) cycle
                     prod2 = prod2*(xl(i - r + m) - xl(i - r + l))
                  end do

                  sum1 = 0.0_dp
                  do l = 0, k

                     if (l == m) cycle

                     prod1 = 1.0_dp
                     do q = 0, k
                        if (q == m .or. q == l) cycle
                        prod1 = prod1*(xr(i) - xl(i - r + q))
                     end do

                     sum1 = sum1 + prod1

                  end do

                  sum2 = sum2 + sum1/prod2

               end do

               c(i, j, r) = sum2*(xr(i - r + j) - xl(i - r + j))

            end do
         end do
      end do

   end subroutine calc_constants

end module hrweno_weno
