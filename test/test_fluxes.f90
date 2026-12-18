module test_fluxes
!! Test for module 'fluxes' using test-drive.
   
   use iso_fortran_env, only: dp => real64, stderr => error_unit
   use hrweno_fluxes, only: godunov, lax_friedrichs
   use testdrive, only: new_unittest, unittest_type, error_type, check
   implicit none
   private

   public :: collect_tests_fluxes
   
   logical, parameter :: verbose = .false.

contains

   !> Collect all exported unit tests
   subroutine collect_tests_fluxes(testsuite)
      ! Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("fluxes", test_allfluxes), &
                  new_unittest("godunov with stationary points", test_godunov_vcrit) &
                  ]

   end subroutine

   subroutine test_allfluxes(error)
      type(error_type), allocatable, intent(out) :: error
      real(dp) :: h, href, vm, vp, x(1), t, rtol

      ! General settings
      vm = 2.0_dp
      x = 3.0_dp
      t = 5.0_dp
      rtol = 1e-8_dp

      ! Check h(a,a) = h(a)
      write (stderr, *) "Check h(a,a) = h(a)"
      vp = vm
      href = f(vp, x, t)
      h = godunov(f, vm, vp, x, t)
      call check(error, h, href, rel=.true., thr=rtol)
      if (allocated(error)) return
      h = lax_friedrichs(f, vm, vp, x, t, x(1)*t)
      call check(error, h, href, rel=.true., thr=rtol)
      if (allocated(error)) return

      ! Check Check ->
      write (stderr, *) "Check ->"
      vp = -2*vm
      href = f(vm, x, t)
      h = godunov(f, vm, vp, x, t)
      call check(error, h, href, rel=.true., thr=rtol)
      if (allocated(error)) return
      h = lax_friedrichs(f, vm, vp, x, t, x(1)*t)
      call check(error, h, href, rel=.true., thr=rtol)
      if (allocated(error)) return

      ! Check Check <-
      write (stderr, *) "Check <-"
      vm = -vm
      vp = -vp
      href = f(vm, x, t)
      h = godunov(f, vm, vp, x, t)
      call check(error, h, href, rel=.true., thr=rtol)
      if (allocated(error)) return
      h = lax_friedrichs(f, vm, vp, x, t, x(1)*t)
      call check(error, h, href, rel=.true., thr=rtol)
      if (allocated(error)) return

   end subroutine test_allfluxes

   subroutine test_godunov_vcrit(error)
   !! Regression test: Godunov flux must account for stationary points of f inside [vm, vp].
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: x(1) = 1.0_dp, t = 0.0_dp, tol = 1e-14_dp

      ! Burgers (convex): sonic rarefaction, min of f over [-1, 1] is f(0) = 0
      call check(error, godunov(fburgers, -1.0_dp, 1.0_dp, x, t, [0.0_dp]), 0.0_dp, thr=tol)
      if (allocated(error)) return

      ! Burgers, shock (vm > vp): max over [-1, 1] is at the endpoints, f = 0.5
      call check(error, godunov(fburgers, 1.0_dp, -1.0_dp, x, t, [0.0_dp]), 0.5_dp, thr=tol)
      if (allocated(error)) return

      ! Interval not containing the stationary point: same as endpoint-based result
      call check(error, godunov(fburgers, 1.0_dp, 2.0_dp, x, t, [0.0_dp]), 0.5_dp, thr=tol)
      if (allocated(error)) return
      call check(error, godunov(fburgers, -1.0_dp, 2.0_dp, x, t, [0.0_dp]), 0.0_dp, thr=tol)
      if (allocated(error)) return

      ! Without vcrit: legacy behaviour (endpoint values only)
      call check(error, godunov(fburgers, -1.0_dp, 1.0_dp, x, t), 0.5_dp, thr=tol)
      if (allocated(error)) return

      ! vm == vp: h(a,a) = f(a), also when the stationary point coincides with a
      call check(error, godunov(fburgers, 0.0_dp, 0.0_dp, x, t, [0.0_dp]), 0.0_dp, thr=tol)
      if (allocated(error)) return

      ! Concave flux f = -u**2/2: mirror case. Shock (vm > vp) over [-1, 1]: max is f(0) = 0
      call check(error, godunov(fconcave, 1.0_dp, -1.0_dp, x, t, [0.0_dp]), 0.0_dp, thr=tol)
      if (allocated(error)) return
      call check(error, godunov(fconcave, -1.0_dp, 1.0_dp, x, t, [0.0_dp]), -0.5_dp, thr=tol)
      if (allocated(error)) return

      ! Cubic flux f = u**3 - u with stationary points +-1/sqrt(3), f = -+2/(3 sqrt(3))
      block
         real(dp) :: uc(2), fc
         uc = [-1.0_dp, 1.0_dp]/sqrt(3.0_dp)
         fc = 2.0_dp/(3.0_dp*sqrt(3.0_dp))
         ! Interval [-2, 2] contains both: min = f(-2) = -6, max = f(2) = 6 (endpoints)
         call check(error, godunov(fcubic, -2.0_dp, 2.0_dp, x, t, uc), -6.0_dp, thr=tol)
         if (allocated(error)) return
         ! Interval [-1, 0] contains only -1/sqrt(3), a local max: vm <= vp -> min = f(-1) = 0
         ! and f(0) = 0; interior value +fc must not be selected
         call check(error, godunov(fcubic, -1.0_dp, 0.0_dp, x, t, uc), 0.0_dp, thr=tol)
         if (allocated(error)) return
         ! Same interval, vm > vp: max over [-1, 0] is the interior local max, +fc
         call check(error, godunov(fcubic, 0.0_dp, -1.0_dp, x, t, uc), fc, thr=tol)
         if (allocated(error)) return
         ! Interval [0, 1] contains only +1/sqrt(3), a local min: vm <= vp -> min is -fc
         call check(error, godunov(fcubic, 0.0_dp, 1.0_dp, x, t, uc), -fc, thr=tol)
      end block

   end subroutine test_godunov_vcrit

   pure function fburgers(u, x, t)
      real(dp) :: fburgers
      real(dp), intent(in) :: u, x(:), t
      fburgers = u**2/2
   end function

   pure function fconcave(u, x, t)
      real(dp) :: fconcave
      real(dp), intent(in) :: u, x(:), t
      fconcave = -u**2/2
   end function

   pure function fcubic(u, x, t)
      real(dp) :: fcubic
      real(dp), intent(in) :: u, x(:), t
      fcubic = u**3 - u
   end function

   !> Simple flux function to test numerical fluxes
   pure function f(u, x, t)
      real(dp) :: f
      real(dp), intent(in) :: u, x(:), t
      f = u*x(1)*t
   end function

end module test_fluxes
