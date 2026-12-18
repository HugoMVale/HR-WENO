module test_hrweno
!! Test for module 'hrweno' using test-drive.
   use iso_fortran_env, only: dp => real64, stderr => error_unit
   use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
   use hrweno_weno, only: weno, c1, c2, c3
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
                  new_unittest("array 'c' for non-uniform grid", test_calc_cnu), &
                  new_unittest("weno with non-uniform grid", test_weno_nonuniform), &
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
         ! Just a reactangular pulse __|¯¯|__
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

      end do

   end subroutine test_weno_uniform

   subroutine test_calc_cnu(error)
      type(error_type), allocatable, intent(out) :: error
      type(weno) :: myweno
      integer, parameter :: nc = 30
      real(dp) :: xedges(0:nc)
      real(dp), allocatable :: cref(:, :)
      real(dp) :: rtol, xmin, xmax
      integer :: i, k

      ! Allocate and define an abritrary uniform grid
      xmin = 0.0_dp
      xmax = 3.0_dp
      do i = 0, nc
         xedges(i) = xmin + (xmax - xmin)*i/nc
      end do

      ! Run check for each order
      rtol = 1e-5_dp
      do k = 1, 3

         ! Init weno object
         myweno = weno(nc, k, eps=1e-6_dp, xedges=xedges)

         ! Get reference solution
         if (allocated(cref)) deallocate (cref)
         select case (k)
         case (1)
            cref = c1
         case (2)
            cref = c2
         case (3)
            cref = c3
         end select

         ! Check error
         do i = 1, nc
            call check(error, reshape(myweno%cnu(:, :, i), [size(cref)]), &
                       reshape(cref, [size(cref)]), rel=.true., thr=rtol)
            if (allocated(error)) return
         end do

      end do

   end subroutine test_calc_cnu

   subroutine test_weno_nonuniform(error)
      type(error_type), allocatable, intent(out) :: error
      type(weno) :: myweno
      integer, parameter :: nc = 30
      real(dp) :: v(nc), vl(nc), vr(nc), xedges(0:nc)
      real(dp) :: atol, xmin, xmax
      integer :: i, k

      ! Allocate and define an abritrary non-uniform grid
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
         ! Just a reactangular pulse __|¯¯|__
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

      end do

   end subroutine test_weno_nonuniform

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
      call check(error, w_default%k, 3)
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
      if (allocated(error)) return
      call check(error, allocated(w%cnu), .false.)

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
