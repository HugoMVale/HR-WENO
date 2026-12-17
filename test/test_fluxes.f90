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
                  new_unittest("fluxes", test_allfluxes) &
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

   !> Simple flux function to test numerical fluxes
   pure function f(u, x, t)
      real(dp) :: f
      real(dp), intent(in) :: u, x(:), t
      f = u*x(1)*t
   end function

end module test_fluxes
