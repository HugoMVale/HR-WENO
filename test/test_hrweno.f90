module test_hrweno
!! Test for module 'hrweno' using test-drive.
   use iso_fortran_env, only: dp => real64, stderr => error_unit
   use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use hrweno_weno, only: weno
   use hrweno_status, only: status_type, hrweno_ok, hrweno_invalid_argument, hrweno_size_mismatch, &
                            hrweno_invalid_state
   use testdrive, only: new_unittest, unittest_type, error_type, check
   implicit none
   private

   public :: collect_tests_hrweno

   logical, parameter :: verbose = .false.

contains

   !> Collect all exported unit tests
   subroutine collect_tests_hrweno(testsuite)
      ! Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("weno with uniform grid", test_weno_uniform), &
                  new_unittest("weno uniform grid given by edges", test_weno_uniform_edges), &
                  new_unittest("weno with non-uniform grid", test_weno_nonuniform), &
                  new_unittest("weno order of accuracy", test_weno_order), &
                  new_unittest("weno reference values", test_weno_reference), &
                  new_unittest("weno non-contiguous arrays", test_weno_strided), &
                  new_unittest("weno exact for polynomials", test_weno_polynomial), &
                  new_unittest("weno default order (k=3)", test_weno_default_k), &
                  new_unittest("weno invalid inputs", test_weno_invalid_inputs), &
                  new_unittest("weno reconstruct errors", test_weno_reconstruct_errors) &
                  ]

   end subroutine

   subroutine test_weno_uniform(error)
      type(error_type), allocatable, intent(out) :: error
      type(weno) :: myweno
      integer, parameter :: nc = 30
      real(dp) :: atol, v(nc), vl(nc), vr(nc)
      integer :: i, k

      ! Run check for each order
      atol = 1e-6_dp
      do k = 1, 3

         ! Init weno object
         myweno = weno(nc, k, eps=1e-6_dp)

         ! Set cell average value
         ! Just a rectangular pulse __|¯¯|__
         v = 0
         v(nc/3:2*nc/3) = 1

         ! Perform reconstruction
         call myweno%reconstruct(v, vl, vr)

         ! Check error
         call check(error, v, vl, thr=atol)
         if (.not. (allocated(error))) then
            call check(error, v, vr, thr=atol)
         end if

         ! Detailed comparison for debugging
         if (allocated(error) .or. verbose) then
            write (stderr, '(2(a4),3(a26))') "k", "i", "v(i)", "vl(i)", "vr(i)"
            do i = 1, nc
               write (stderr, '(2(i4),3(es26.16e3))') k, i, v(i), vl(i), vr(i)
            end do
         end if
         if (allocated(error)) return

      end do

   end subroutine test_weno_uniform

   subroutine test_weno_uniform_edges(error)
   !! A uniform grid must give the same result with and without 'xedges', i.e., the constants
   !! computed for an arbitrary grid must reduce to those of a uniform grid. Includes grids with
   !! fewer cells than the stencil.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: nc(5) = [1, 2, 3, 4, 30]
      type(weno) :: w, wedges
      real(dp), allocatable :: xedges(:), v(:), vl(:), vr(:), vl_e(:), vr_e(:)
      integer :: i, j, k, n

      do k = 1, 3
         do j = 1, size(nc)
            n = nc(j)
            xedges = [(-1.0_dp + 0.1_dp*i, i=0, n)]
            ! Arbitrary non-smooth data
            v = [(sin(real(i**2, dp)), i=1, n)]
            if (allocated(vl)) deallocate (vl, vr, vl_e, vr_e)
            allocate (vl(n), vr(n), vl_e(n), vr_e(n))
            w = weno(n, k)
            wedges = weno(n, k, xedges=xedges)
            call w%reconstruct(v, vl, vr)
            call wedges%reconstruct(v, vl_e, vr_e)
            call check(error, vl_e, vl, thr=1e-12_dp)
            if (allocated(error)) return
            call check(error, vr_e, vr, thr=1e-12_dp)
            if (allocated(error)) return
         end do
      end do

   end subroutine test_weno_uniform_edges

   subroutine test_weno_nonuniform(error)
      type(error_type), allocatable, intent(out) :: error
      type(weno) :: myweno
      integer, parameter :: nc = 30
      real(dp) :: v(nc), vl(nc), vr(nc), xedges(0:nc)
      real(dp) :: atol, xmin, xmax
      integer :: i, k

      ! Allocate and define an arbitrary non-uniform grid
      xmin = 0.0_dp
      xmax = 1.0_dp
      do i = 0, nc
         xedges(i) = xmin + (xmax - xmin)*i/nc
      end do
      xedges = xedges**3

      ! Run check for each order
      atol = 1e-6_dp
      do k = 1, 3

         ! Init weno object
         myweno = weno(nc, k, xedges=xedges)

         ! Set cell average value
         ! Just a rectangular pulse __|¯¯|__
         v = 0
         v(nc/3:2*nc/3) = 1

         ! Perform reconstruction
         call myweno%reconstruct(v, vl, vr)

         ! Check error
         call check(error, vl, v, thr=atol)
         if (.not. (allocated(error))) then
            call check(error, vr, v, thr=atol)
         end if

         ! Detailed comparison for debugging
         if (allocated(error) .or. verbose) then
            write (stderr, '(2(a4),3(a26))') "k", "i", "v(i)", "vl(i)", "vr(i)"
            do i = 1, nc
               write (stderr, '(2(i4),3(es26.16e3))') k, i, v(i), vl(i), vr(i)
            end do
         end if
         if (allocated(error)) return

      end do

   end subroutine test_weno_nonuniform

   subroutine test_weno_order(error)
   !! The order of accuracy for a smooth function must be (2k - 1), on a uniform grid. Cells
   !! whose stencil includes ghost cells are excluded.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: nc(2) = [40, 80]
      type(weno) :: w
      real(dp), allocatable :: x(:), v(:), vl(:), vr(:)
      real(dp) :: errl(2), errr(2), order
      integer :: i, j, k, n
      character(80) :: msg

      do k = 1, 3
         do j = 1, 2
            n = nc(j)
            x = [(real(i, dp)/n, i=0, n)]
            v = (exp(x(2:)) - exp(x(:n)))*n
            if (allocated(vl)) deallocate (vl, vr)
            allocate (vl(n), vr(n))
            w = weno(n, k)
            call w%reconstruct(v, vl, vr)
            errl(j) = maxval(abs(vl(k:n - k + 1) - exp(x(k:n - k + 1))))
            errr(j) = maxval(abs(vr(k:n - k + 1) - exp(x(k + 1:n - k + 2))))
         end do
         order = min(log(errl(1)/errl(2)), log(errr(1)/errr(2)))/log(2.0_dp)
         write (msg, '(a, i0, a, f6.2)') "k = ", k, ", observed order = ", order
         call check(error, order > 2*k - 1 - 0.2_dp, trim(msg))
         if (allocated(error)) return
      end do

   end subroutine test_weno_order

   subroutine test_weno_reference(error)
   !! Reference values for non-smooth data, where the nonlinear weights matter, for all cells
   !! (including those next to the boundaries) of a uniform and of an irregular grid.
   !!   The values were computed in exact arithmetic from the definitions, not from the equations
   !! used in the code: the candidates are obtained by interpolation of the primitive function,
   !! and the smoothness indicators (those of a uniform grid, also for the irregular grid) from
   !! the integrals of the squared derivatives of the interpolating polynomials. The ghost cells
   !! have the same value and width as the first/last cell.
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: v(5) = [1.0_dp, 2.0_dp, 4.0_dp, 3.0_dp, 7.0_dp]
      real(dp), parameter :: xedges(0:5) = [0.0_dp, 1.0_dp, 1.5_dp, 3.0_dp, 3.75_dp, 5.0_dp]
      ! Second index is 'k'
      real(dp), parameter :: vl_uniform(5, 2:3) = reshape([ &
         0.9999754937999313_dp, 1.484627926811994_dp, 4.331112067680999_dp, &
         3.495035142875554_dp, 6.999998439452513_dp, 0.9999784522563566_dp, &
         1.329923732816231_dp, 3.195538526924906_dp, 3.431555493638754_dp, &
         6.999998067066577_dp], [5, 2])
      real(dp), parameter :: vr_uniform(5, 2:3) = reshape([ &
         1.000098010389101_dp, 2.556295977439667_dp, 3.546116219564019_dp, &
         2.519741810177492_dp, 7.0000003901371_dp, 1.000166164071635_dp, &
         2.839861296303632_dp, 4.275522748118563_dp, 3.426799078336404_dp, &
         7.000000318112106_dp], [5, 2])
      real(dp), parameter :: vl_irregular(5, 2:3) = reshape([ &
         0.9999673250665752_dp, 1.661542642270665_dp, 4.422717431094775_dp, &
         3.32969243810874_dp, 6.999998049315641_dp, 0.9999612140614419_dp, &
         1.58362417363531_dp, 2.688323833437591_dp, 3.358155671272853_dp, &
         6.999997270248292_dp], [5, 2])
      real(dp), parameter :: vr_irregular(5, 2:3) = reshape([ &
         1.000130680518802_dp, 2.352098659146556_dp, 3.39994565048136_dp, &
         2.681143994130161_dp, 7.000000487671375_dp, 1.000278786386855_dp, &
         2.437843562294631_dp, 4.331582454184254_dp, 3.278524415380021_dp, &
         7.000000451589239_dp], [5, 2])
      type(weno) :: w
      real(dp) :: vl(5), vr(5)
      integer :: k

      do k = 2, 3
         w = weno(5, k, eps=1e-2_dp)
         call w%reconstruct(v, vl, vr)
         call check(error, vl, vl_uniform(:, k), thr=1e-12_dp)
         if (allocated(error)) return
         call check(error, vr, vr_uniform(:, k), thr=1e-12_dp)
         if (allocated(error)) return

         w = weno(5, k, eps=1e-2_dp, xedges=xedges)
         call w%reconstruct(v, vl, vr)
         call check(error, vl, vl_irregular(:, k), thr=1e-12_dp)
         if (allocated(error)) return
         call check(error, vr, vr_irregular(:, k), thr=1e-12_dp)
         if (allocated(error)) return
      end do

   end subroutine test_weno_reference

   subroutine test_weno_strided(error)
   !! Non-contiguous arguments (e.g., a row of a 2D array) must give the same result as
   !! contiguous ones, and the elements in between must not be changed.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: nc = 11
      real(dp), parameter :: untouched = -99.0_dp
      type(weno) :: w
      real(dp) :: v(nc), vl(nc), vr(nc), v2(3, nc), vl2(3, nc), vr2(3, nc)
      integer :: i, k

      v = [(sin(real(i**2, dp)), i=1, nc)]
      do k = 1, 3
         w = weno(nc, k)
         call w%reconstruct(v, vl, vr)
         v2 = untouched
         vl2 = untouched
         vr2 = untouched
         v2(2, :) = v
         call w%reconstruct(v2(2, :), vl2(2, :), vr2(2, :))
         call check(error, vl2(2, :), vl, thr=1e-14_dp)
         if (allocated(error)) return
         call check(error, vr2(2, :), vr, thr=1e-14_dp)
         if (allocated(error)) return
         call check(error, all(vl2([1, 3], :) == untouched .and. &
                              vr2([1, 3], :) == untouched), .true.)
         if (allocated(error)) return
      end do

   end subroutine test_weno_strided

   subroutine test_weno_polynomial(error)
   !! On an irregular grid, polynomials of degree (k - 1) must be reconstructed exactly, because
   !! each candidate stencil is exact. Cells whose stencil includes ghost cells are excluded.
   !! Regression test: 'vl' was computed with the constants of cell i, instead of those of cell
   !! (i - 1), which is only equivalent on uniform grids.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: nc = 12
      real(dp), parameter :: width(nc) = [1.0_dp, 0.4_dp, 1.7_dp, 0.8_dp, 0.3_dp, 1.1_dp, &
                                          2.0_dp, 0.9_dp, 0.5_dp, 1.3_dp, 0.6_dp, 1.0_dp]
      type(weno) :: w
      real(dp) :: x(0:nc), v(nc), vl(nc), vr(nc)
      integer :: i, k

      x(0) = -2.0_dp
      do i = 1, nc
         x(i) = x(i - 1) + width(i)
      end do

      do k = 1, 3
         ! Cell averages of x**(k-1)
         v = (x(1:)**k - x(:nc - 1)**k)/(k*(x(1:) - x(:nc - 1)))
         w = weno(nc, k, xedges=x)
         call w%reconstruct(v, vl, vr)
         do i = k, nc - k + 1
            call check(error, vl(i), x(i - 1)**(k - 1), thr=1e-11_dp)
            if (allocated(error)) return
            call check(error, vr(i), x(i)**(k - 1), thr=1e-11_dp)
            if (allocated(error)) return
         end do
      end do

   end subroutine test_weno_polynomial

   subroutine test_weno_default_k(error)
   !! Regression test: omitting 'k' must give the default k=3 (uniform and non-uniform grid).
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: nc = 30
      type(weno) :: w_default, w_k3
      real(dp) :: xedges(0:nc), v(nc), vl_d(nc), vr_d(nc), vl_3(nc), vr_3(nc)
      integer :: i

      v = 0
      v(nc/3:2*nc/3) = 1

      ! Uniform grid
      w_default = weno(nc)
      w_k3 = weno(nc, k=3)
      call check(error, w_default%get_k(), 3)
      if (allocated(error)) return
      call check(error, w_default%get_ncells(), nc)
      if (allocated(error)) return
      call check(error, w_default%get_eps(), 1e-6_dp, thr=0.0_dp)
      if (allocated(error)) return
      call w_default%reconstruct(v, vl_d, vr_d)
      call w_k3%reconstruct(v, vl_3, vr_3)
      call check(error, maxval(abs(vl_d - vl_3)) + maxval(abs(vr_d - vr_3)), 0.0_dp, thr=0.0_dp)
      if (allocated(error)) return

      ! Non-uniform grid
      xedges = [(real(i, dp)**1.2_dp, i=0, nc)]
      w_default = weno(nc, xedges=xedges)
      w_k3 = weno(nc, k=3, xedges=xedges)
      call w_default%reconstruct(v, vl_d, vr_d)
      call w_k3%reconstruct(v, vl_3, vr_3)
      call check(error, maxval(abs(vl_d - vl_3)) + maxval(abs(vr_d - vr_3)), 0.0_dp, thr=0.0_dp)

   end subroutine test_weno_default_k

   subroutine test_weno_invalid_inputs(error)
   !! Invalid inputs must not stop the program: the object reports the error in 'status'.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: nc = 5
      type(weno) :: w
      real(dp) :: xedges(0:nc)

      xedges = [0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp, 5.0_dp]

      ! Valid object
      w = weno(nc, k=2, xedges=xedges)
      call check(error, w%status%code, hrweno_ok)
      if (allocated(error)) return
      call check(error, len_trim(w%status%msg), 0)
      if (allocated(error)) return

      ! A default-initialized object is not valid
      block
         type(weno) :: w0
         call check(error, w0%status%code, hrweno_invalid_state)
         if (allocated(error)) return
      end block

      w = weno(0)
      call check_failed(error, w, "ncells")
      if (allocated(error)) return

      w = weno(nc, k=0)
      call check_failed(error, w, "'k'")
      if (allocated(error)) return

      w = weno(nc, k=4)
      call check_failed(error, w, "'k'")
      if (allocated(error)) return

      w = weno(nc, eps=0.0_dp)
      call check_failed(error, w, "eps")
      if (allocated(error)) return

      w = weno(nc, eps=-1.0_dp)
      call check_failed(error, w, "eps")
      if (allocated(error)) return

      w = weno(nc, eps=ieee_value(1.0_dp, ieee_quiet_nan))
      call check_failed(error, w, "eps")
      if (allocated(error)) return

      w = weno(nc, xedges=xedges(1:))
      call check_failed(error, w, "xedges")
      if (allocated(error)) return

      xedges(2) = ieee_value(1.0_dp, ieee_quiet_nan)
      w = weno(nc, xedges=xedges)
      call check_failed(error, w, "xedges")
      if (allocated(error)) return
      xedges(2) = 2.0_dp

      xedges(3) = xedges(2)
      w = weno(nc, xedges=xedges)
      call check_failed(error, w, "xedges")

   end subroutine test_weno_invalid_inputs

   subroutine check_failed(error, w, what)
      type(error_type), allocatable, intent(out) :: error
      type(weno), intent(in) :: w
      character(*), intent(in) :: what

      call check(error, w%status%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, index(w%status%msg, what) > 0, .true.)
      if (allocated(error)) return
      call check(error, index(w%status%origin, "weno") > 0, .true.)

   end subroutine check_failed

   subroutine test_weno_reconstruct_errors(error)
   !! 'reconstruct' must report invalid objects and size mismatches through 'status'.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: nc = 10
      type(weno) :: w, wbad
      real(dp) :: v(nc), vl(nc), vr(nc)
      type(status_type) :: status

      v = 1.0_dp
      w = weno(nc)

      ! Valid call: status is ok
      call w%reconstruct(v, vl, vr, status)
      call check(error, status%code, hrweno_ok)
      if (allocated(error)) return
      call check(error, status%ok(), .true.)
      if (allocated(error)) return

      ! Wrong sizes
      call w%reconstruct(v(2:), vl, vr, status)
      call check(error, status%code, hrweno_size_mismatch)
      if (allocated(error)) return
      call check(error, len_trim(status%msg) > 0, .true.)
      if (allocated(error)) return
      call w%reconstruct(v, vl(2:), vr, status)
      call check(error, status%code, hrweno_size_mismatch)
      if (allocated(error)) return
      call w%reconstruct(v, vl, vr(2:), status)
      call check(error, status%code, hrweno_size_mismatch)
      if (allocated(error)) return

      ! Failed object
      wbad = weno(0)
      call wbad%reconstruct(v, vl, vr, status)
      call check(error, status%code, hrweno_invalid_state)
      if (allocated(error)) return
      call check(error, len_trim(status%msg) > 0, .true.)

   end subroutine test_weno_reconstruct_errors

end module test_hrweno
