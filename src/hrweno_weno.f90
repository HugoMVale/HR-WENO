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

   public :: weno, c1, c2, c3

   !> Parameter arrays for WENO methods
   real(dp), parameter :: d1(0:0) = 1.0_dp, &
                          d2(0:1) = [2.0_dp/3, 1.0_dp/3], &
                          d3(0:2) = [0.3_dp, 0.6_dp, 0.1_dp]
   real(dp), parameter :: &
      c1(0:0, -1:0) = reshape([1.0_dp, 1.0_dp], [1, 2], order=[1, 2]), &
      c2(0:1, -1:1) = reshape([3.0_dp/2, -1.0_dp/2, 1.0_dp/2, 1.0_dp/2, -1.0_dp/2, 3.0_dp/2], &
                              [2, 3], order=[1, 2]), &
      c3(0:2, -1:2) = reshape([11.0_dp/6, -7.0_dp/6, 1.0_dp/3, 1.0_dp/3, 5.0_dp/6, -1.0_dp/6, &
                               -1.0_dp/6, 5.0_dp/6, 1.0_dp/3, 1.0_dp/3, -7.0_dp/6, 11.0_dp/6], &
                              [3, 4], order=[1, 2])

   type :: weno
   !! WENO class.
      type(status_type) :: status = status_type(hrweno_invalid_state, "object not initialized", "")
         !! Status of the object: `status%ok()` is true if it was successfully initialized.
         !! Must be checked by the caller after initialization.
      integer :: ncells = 0
         !! Number of cells.
      integer :: k = 3
         !! Number of cells per candidate stencil (k = 1, 2 or 3). The order of the method is
         !! (2k - 1).
      real(dp) :: eps = 1e-6_dp
         !! Numerical smoothing factor, see `reconstruct`.
      real(dp), allocatable, private :: d(:)
         !! Array of constants.
      real(dp), allocatable, private :: c(:, :)
         !! Array of constants for uniform grid.
      logical, private :: uniform_grid = .true.
         !! Flag for uniform grid.
      real(dp), allocatable, private :: cnu(:, :, :)
         !! Array(0:k-1, -1:k-1, 0:ncells) of constants for a non-uniform grid. cnu(:, :, i)
         !! refers to the right boundary of cell i, \( x_{i+1/2} \); i = 0 is the left boundary
         !! of the grid.
   contains
      procedure, pass(self) :: reconstruct => weno_reconstruct
      procedure, pass(self), private :: calc_cnu => weno_calc_cnu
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

      ! Select constant parameters according to order of the method
      select case (self%k)
      case (1)
         self%d = d1
         self%c = c1
      case (2)
         self%d = d2
         self%c = c2
      case (3)
         self%d = d3
         self%c = c3
      end select

      if (present(xedges)) then
         self%uniform_grid = .false.
         allocate (self%cnu(0:self%k - 1, -1:self%k - 1, 0:ncells))
         call self%calc_cnu(xedges)
      else
         self%uniform_grid = .true.
      end if

      self%status = status_type()

   contains

      pure subroutine fail(text)
         character(*), intent(in) :: text
         self%status = status_type(hrweno_invalid_argument, text, "hrweno_weno::weno")
      end subroutine fail

   end function weno_init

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
   !!   For a scalar 1D problem, this procedure is called once per time step. In contrast,
   !! for a scalar 2D problem, it is called (ncells1+ncells2) times per step. So, efficiency
   !! is very important. The current implementation is rather general in terms of order and
   !! grid type, but at the cost of a number of 'select case' constructs. I wonder if it
   !! would be wise to make a specific version for k=2 (3rd order) and uniform grids to get
   !! maximum performance for multi-dimensional problems.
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

      call weno_reconstruct_kernel(self, v, vl, vr)

   end subroutine weno_reconstruct

   pure subroutine weno_reconstruct_kernel(self, v, vl, vr)
   !! Reconstruction algorithm, see `weno_reconstruct`. The arguments are assumed valid.
      class(weno), intent(in) :: self
      real(dp), intent(in) :: v(:)
      real(dp), intent(out) :: vl(:)
      real(dp), intent(out) :: vr(:)

      real(dp), dimension(0:self%k - 1) :: vlr, vrr, w, wtilde, alfa, alfatilde, beta
      real(dp), dimension(0:self%k - 1, -1:self%k - 1) :: cr, cl
      real(dp), dimension(1 - (self%k - 1):self%ncells + (self%k - 1)) :: vext
      integer :: i, r

      ! Algorithm
      ! Obtain the 'k' reconstructed values vi+1/2(r) & vi-1/2(r)
      associate (k => self%k, nc => self%ncells, eps => self%eps, d => self%d, c => self%c, &
                 cnu => self%cnu)
         cr = c
         cl = c
         vext(1:nc) = v
         vext(:0) = v(1)
         vext(nc + 1:) = v(nc)
         do i = 1, nc

            ! Equations 2.10, 2.51
            ! The left boundary of cell i is the right boundary of cell (i - 1)
            if (.not. (self%uniform_grid)) then
               cr = cnu(:, :, i)
               cl = cnu(:, :, i - 1)
            end if
            do r = 0, k - 1
               vrr(r) = sum(cr(:, r)*vext(i - r:i - r + k - 1))
               vlr(r) = sum(cl(:, r - 1)*vext(i - r:i - r + k - 1))
            end do

            select case (k)

            case (1)
               beta(0) = 0.0_dp

               ! Equation 2.62
            case (2)
               beta(0) = (vext(i + 1) - vext(i))**2
               beta(1) = (vext(i) - vext(i - 1))**2

               ! Equation 2.63
            case (3)
               beta(0) = 13.0_dp/12*(vext(i) - 2*vext(i + 1) + vext(i + 2))**2 &
                         + 1.0_dp/4*(3*vext(i) - 4*vext(i + 1) + vext(i + 2))**2

               beta(1) = 13.0_dp/12*(vext(i - 1) - 2*vext(i) + vext(i + 1))**2 &
                         + 1.0_dp/4*(vext(i - 1) - vext(i + 1))**2

               beta(2) = 13.0_dp/12*(vext(i - 2) - 2*vext(i - 1) + vext(i))**2 &
                         + 1.0_dp/4*(vext(i - 2) - 4*vext(i - 1) + 3*vext(i))**2

            end select

            ! Equations 2.58-2.59 and procedure 2.2-4
            alfa = d/(eps + beta)**2
            alfatilde = d(k - 1:0:-1)/(eps + beta)**2
            w = alfa/sum(alfa)
            wtilde = alfatilde/sum(alfatilde)

            ! Procedure 2.2-5
            vr(i) = sum(w*vrr)
            vl(i) = sum(wtilde*vlr)

         end do
      end associate

   end subroutine weno_reconstruct_kernel

   pure subroutine weno_calc_cnu(self, xedges)
   !!   This subroutine computes the array of constants 'c(j,r,i)' required to use 'weno'
   !! with non-uniform grids.
   !!
   !! @note
   !!   This procedure is only called a small number of times (as many as the number of spatial
   !! dimensions) at the *start* of the simulation. So, there is no point in doing complex
   !! optimizations.
      class(weno), intent(inout) :: self
         !! Object.
      real(dp), intent(in) :: xedges(0:)
         !! Vector(0:nc) of cell edges.

      real(dp) :: prod1, prod2, sum1, sum2, dx
      real(dp), allocatable, target :: xext(:)
      real(dp), dimension(:), pointer :: xl, xr
      integer :: i, j, l, ng, m, q, r

      associate (k => self%k, nc => self%ncells, cnu => self%cnu)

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

                  cnu(j, r, i) = sum2*(xr(i - r + j) - xl(i - r + j))

               end do
            end do
         end do
      end associate
   end subroutine weno_calc_cnu

end module hrweno_weno
