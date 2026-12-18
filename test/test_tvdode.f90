module test_tvdode
!! Test for module 'tvdode' using test-drive.
   use iso_fortran_env, only: dp => real64, stderr => error_unit
   use ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, ieee_is_finite
   use hrweno_tvdode, only: rktvd, mstvd
   use hrweno_status, only: status_type, hrweno_ok, hrweno_invalid_argument, hrweno_size_mismatch, &
                            hrweno_invalid_state, hrweno_no_progress
   use testdrive, only: new_unittest, unittest_type, error_type, check
   implicit none
   private

   public :: collect_tests_tvdode

   logical, parameter :: verbose = .false.
   integer, parameter :: nu = 10
   integer :: ii
   integer :: ncalls = 0 ! number of calls to 'fu_count'
   real(dp), parameter :: a(nu) = [(-1.0_dp + real(ii - 1, dp)*4/(nu - 1), ii=1, nu)]

contains

   !> Collect all exported unit tests
   subroutine collect_tests_tvdode(testsuite)
      ! Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("rktvd", test_rktvd), &
                  new_unittest("mstvd", test_mstvd), &
                  new_unittest("ode order of accuracy", test_ode_order), &
                  new_unittest("rktvd ends exactly at tout", test_rktvd_tout), &
                  new_unittest("mstvd stops at tout", test_mstvd_tout), &
                  new_unittest("rktvd function evaluations", test_rktvd_fevals), &
                  new_unittest("mstvd function evaluations", test_mstvd_fevals), &
                  new_unittest("ode properties", test_ode_properties), &
                  new_unittest("mstvd reuse and reset", test_mstvd_reset), &
                  new_unittest("ode invalid inputs", test_ode_invalid_inputs), &
                  new_unittest("ode integrate errors", test_ode_integrate_errors) &
                  ]

   end subroutine

   subroutine test_rktvd(error)
      type(error_type), allocatable, intent(out) :: error
      type(rktvd) :: ode
      integer :: order
      real(dp) :: t0, t, tout, dt, u(nu), u0(nu), uref(nu), rtol(3)
      integer :: i

      ! Initial conditions and ode settings
      t0 = -1.3_dp
      tout = 1.5_dp
      u0 = 0.1_dp
      dt = ((tout - t0)/3000)

      ! Run check for each order
      rtol = [2e-2_dp, 1e-3_dp, 1e-3_dp]
      do order = 1, 3

         ! Init ode object
         ode = rktvd(fu, nu, order)

         ! Numerical solution at t=tout
         u = u0
         t = t0
         call ode%integrate(u, t, tout, dt)

         ! Check error
         uref = usol(t0, u0, t)
         call check(error, u, uref, rel=.true., thr=rtol(order))

         ! Show results if test fails (for debugging)
         if (allocated(error) .or. verbose) then
            write (stderr, '(2(a6), 2(a26))') "order", "i", "u(i)", "uref(i)"
            do i = 1, size(u)
               write (stderr, '(2(i6), 2(es26.16e3))') order, i, u(i), uref(i)
            end do
         end if
         if (allocated(error)) return

      end do

   end subroutine test_rktvd

   subroutine test_rktvd_tout(error)
   !! The last step is shortened: `t == tout` on return, in both directions, and the solution
   !! is still accurate. `itask = 2` takes a full `dt` step.
      type(error_type), allocatable, intent(out) :: error
      type(rktvd) :: ode
      integer :: order, idir
      real(dp) :: t0, t, tout, dt, u(nu), u0(nu), uref(nu), s

      u0 = 0.1_dp
      do idir = 1, 2
         s = merge(1.0_dp, -1.0_dp, idir == 1)
         t0 = 0.2_dp
         tout = t0 + s*1.0_dp
         dt = s*0.3_dp ! does not divide the interval
         do order = 1, 3
            ode = rktvd(fu, nu, order)
            u = u0
            t = t0
            call ode%integrate(u, t, tout, dt/100)
            call check(error, t, tout, thr=0.0_dp)
            if (allocated(error)) return
            ode = rktvd(fu, nu, order)
            u = u0
            t = t0
            call ode%integrate(u, t, tout, dt/1000)
            uref = usol(t0, u0, t)
            call check(error, u, uref, rel=.true., thr=2e-2_dp)
            if (allocated(error)) return
         end do
      end do

      ! Single step is a full dt step
      ode = rktvd(fu, nu, 3)
      u = u0
      t = 0.0_dp
      call ode%integrate(u, t, 0.1_dp, 0.3_dp, itask=2)
      call check(error, t, 0.3_dp, thr=1e-14_dp)
      if (allocated(error)) return

      ! Coarse step that does not divide the interval
      ode = rktvd(fu, nu, 3)
      u = u0
      t = 0.0_dp
      call ode%integrate(u, t, 1.0_dp, 0.3_dp)
      call check(error, t, 1.0_dp, thr=0.0_dp)

   end subroutine test_rktvd_tout

   subroutine test_mstvd(error)
      type(error_type), allocatable, intent(out) :: error
      type(mstvd) :: ode
      real(dp) :: t0, t, tout, dt, u(nu), u0(nu), uref(nu)
      integer :: i

      ! Initial conditions and ode settings
      t0 = -1.3_dp
      tout = 1.5_dp
      u0 = 0.1_dp
      dt = 1e-3_dp

      ! Init ode object
      ode = mstvd(fu, nu)

      ! Numerical solution at t=tout
      u = u0
      t = t0
      call ode%integrate(u, t, tout, dt)

      ! Check error
      uref = usol(t0, u0, t)
      call check(error, u, uref, rel=.true., thr=1e-3_dp)

      ! Show results if test fails (for debugging)
      if (allocated(error) .or. verbose) then
         write (stderr, '(a4, 2(a26))') "i", "u(i)", "uref(i)"
         do i = 1, size(u)
            write (stderr, '(i4, 2(es26.16e3))') i, u(i), uref(i)
         end do
      end if

   end subroutine test_mstvd

   subroutine test_ode_order(error)
   !! Order of accuracy of all methods, for a problem where u' depends explicitly on time (so
   !! that the times of the intermediate stages are tested too).
      type(error_type), allocatable, intent(out) :: error
      real(dp), parameter :: dt(2) = [1.0_dp, 0.5_dp]/32, tout = 2.0_dp
      integer, parameter :: order_ref(4) = [1, 2, 3, 3]
      type(rktvd) :: ode
      type(mstvd) :: odems
      real(dp) :: u(1), t, err(2), order
      integer :: j, method
      character(80) :: msg

      ! Methods 1-3 are 'rktvd' of that order; method 4 is 'mstvd'
      do method = 1, 4
         do j = 1, 2
            u = 1.0_dp
            t = 0.0_dp
            if (method < 4) then
               ode = rktvd(fu_time, 1, method)
               call ode%integrate(u, t, tout, dt(j))
            else
               odems = mstvd(fu_time, 1)
               call odems%integrate(u, t, tout, dt(j))
            end if
            ! Exact solution at the time returned by the solver
            err(j) = abs(u(1) - exp(sin(t)))
         end do
         order = log(err(1)/err(2))/log(2.0_dp)
         write (msg, '(a, i0, a, f6.2)') "method ", method, ", observed order = ", order
         call check(error, order > order_ref(method) - 0.2_dp, trim(msg))
         if (allocated(error)) return
      end do

   end subroutine test_ode_order

   !> Time-dependent problem u'(t,u) = cos(t)*u, with solution u = exp(sin(t)) for u(0) = 1
   pure subroutine fu_time(t, u, udot)
      real(dp), intent(in) :: t, u(:)
      real(dp), intent(out) :: udot(:)
      udot = cos(t)*u
   end subroutine

   subroutine test_mstvd_tout(error)
   !! Regression test: the integration ends at the first step that reaches `tout`, also during
   !! the starting steps, in both directions. The result does not depend on the number of calls.
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: nsteps = 10
      type(mstvd) :: ode, ode1
      real(dp) :: u(nu), u1(nu), t, t1, dt
      integer :: i, idir

      do idir = 1, 2
         dt = merge(0.125_dp, -0.125_dp, idir == 1) ! exact in binary: no round-off in 't'
         ode = mstvd(fu, nu)
         u = 0.1_dp
         t = 0.0_dp

         ! t == tout: nothing to do, the initial condition is returned
         call ode%integrate(u, t, t, dt)
         call check(error, t, 0.0_dp, thr=0.0_dp)
         if (allocated(error)) return
         call check(error, all(u == 0.1_dp), .true.)
         if (allocated(error)) return
         call check(error, ode%get_fevals(), 0)
         if (allocated(error)) return

         ! One step per call
         do i = 1, nsteps
            call ode%integrate(u, t, i*dt, dt)
            call check(error, t, i*dt, thr=0.0_dp)
            if (allocated(error)) return
         end do

         ! All steps in one call
         ode1 = mstvd(fu, nu)
         u1 = 0.1_dp
         t1 = 0.0_dp
         call ode1%integrate(u1, t1, nsteps*dt, dt)
         call check(error, t1, t, thr=0.0_dp)
         if (allocated(error)) return
         call check(error, maxval(abs(u1 - u)), 0.0_dp, thr=0.0_dp)
         if (allocated(error)) return

         ! dt does not divide the interval: the last step is not shortened
         do i = 1, nsteps
            ode1 = mstvd(fu, nu)
            u1 = 0.1_dp
            t1 = 0.0_dp
            call ode1%integrate(u1, t1, (i - 0.5_dp)*dt, dt)
            call check(error, t1, i*dt, thr=0.0_dp)
            if (allocated(error)) return
         end do
      end do

   end subroutine test_mstvd_tout

   subroutine test_rktvd_fevals(error)
   !! The number of function evaluations must be the actual number of calls, also if the object
   !! is used for more than one problem.
      type(error_type), allocatable, intent(out) :: error
      type(rktvd) :: ode
      real(dp) :: u(nu), t
      integer :: i, order

      do order = 1, 3
         ncalls = 0
         ode = rktvd(fu_count, nu, order)
         do i = 1, 2
            u = 0.1_dp
            t = 0.0_dp
            call ode%integrate(u, t, 0.5_dp, 0.125_dp)
            call check(error, ode%get_fevals(), ncalls)
            if (allocated(error)) return
            call check(error, ncalls, 4*order*i)
            if (allocated(error)) return
         end do
      end do

   end subroutine test_rktvd_fevals

   subroutine test_ode_properties(error)
   !! Values returned by the 'get' functions.
      type(error_type), allocatable, intent(out) :: error
      type(rktvd) :: ode
      type(mstvd) :: odems

      ode = rktvd(fu, nu, 2)
      call check(error, ode%get_neq(), nu)
      if (allocated(error)) return
      call check(error, ode%get_order(), 2)
      if (allocated(error)) return
      call check(error, ode%get_fevals(), 0)
      if (allocated(error)) return

      odems = mstvd(fu, nu)
      call check(error, odems%get_neq(), nu)
      if (allocated(error)) return
      call check(error, odems%get_order(), 3)
      if (allocated(error)) return
      call check(error, odems%get_fevals(), 0)

   end subroutine test_ode_properties

   subroutine test_mstvd_fevals(error)
   !! Regression test: `fevals` must be the actual number of calls, including the starting steps.
      type(error_type), allocatable, intent(out) :: error
      type(mstvd) :: ode
      real(dp) :: u(nu), t
      integer :: i

      ncalls = 0
      ode = mstvd(fu_count, nu)
      do i = 1, 2
         u = 0.1_dp
         t = 0.0_dp
         call ode%integrate(u, t, 0.25_dp, 0.125_dp)
         call check(error, ode%get_fevals(), ncalls)
         if (allocated(error)) return
         call ode%integrate(u, t, 2.0_dp, 0.125_dp)
         call check(error, ode%get_fevals(), ncalls)
         if (allocated(error)) return
         call ode%reset()
      end do

   end subroutine test_mstvd_fevals

   subroutine test_mstvd_reset(error)
   !! Regression test: starting another problem with the history of the previous one must be
   !! reported, and `reset` must give the same result as a new object.
      type(error_type), allocatable, intent(out) :: error
      type(mstvd) :: ode, ode_new
      type(status_type) :: status
      real(dp) :: u(nu), u_new(nu), t, t_new
      real(dp), parameter :: dt(2) = [0.01_dp, 0.02_dp], tout = 1.0_dp
      integer :: i

      ode = mstvd(fu, nu)
      u = 0.1_dp
      t = 0.0_dp
      call ode%integrate(u, t, tout, dt(1))

      ! Without reset: error, and 'u' and 't' are untouched
      u = 0.2_dp
      t = 0.0_dp
      call ode%integrate(u, t, tout, dt(1), status=status)
      call check(error, status%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, index(status%msg, "reset") > 0, .true.)
      if (allocated(error)) return
      call check(error, t == 0.0_dp .and. all(u == 0.2_dp), .true.)
      if (allocated(error)) return

      ! With reset, also with another time step
      do i = 1, 2
         call ode%reset()
         u = 0.2_dp
         t = 0.0_dp
         call ode%integrate(u, t, tout, dt(i), status=status)
         call check(error, status%code, hrweno_ok)
         if (allocated(error)) return
         ode_new = mstvd(fu, nu)
         u_new = 0.2_dp
         t_new = 0.0_dp
         call ode_new%integrate(u_new, t_new, tout, dt(i))
         call check(error, t, t_new, thr=0.0_dp)
         if (allocated(error)) return
         call check(error, maxval(abs(u - u_new)), 0.0_dp, thr=0.0_dp)
         if (allocated(error)) return
      end do

      ! Reset does not make a failed object valid
      ode = mstvd(fu, 0)
      call ode%reset()
      call ode%integrate(u, t, tout, dt(1), status=status)
      call check(error, status%code, hrweno_invalid_state)

   end subroutine test_mstvd_reset

   !> Same as 'fu', but counts the number of calls
   subroutine fu_count(t, u, udot)
      real(dp), intent(in) :: t, u(:)
      real(dp), intent(out) :: udot(:)
      ncalls = ncalls + 1
      call fu(t, u, udot)
   end subroutine

   !> Simple linear u'(u) to test ode solvers
   pure subroutine fu(t, u, udot)
      real(dp), intent(in) :: t, u(:)
      real(dp), intent(out) :: udot(:)
      udot = a*u
   end subroutine

   !> Analytical solution of u'(u)=au to test ode solvers
   pure function usol(t0, u0, t)
      real(dp), intent(in) :: t0, t, u0(:)
      real(dp) :: usol(size(u0))
      usol = u0*exp(a*(t - t0))
   end function

   subroutine test_ode_invalid_inputs(error)
   !! Invalid inputs must not stop the program: the object reports the error in 'status'.
      type(error_type), allocatable, intent(out) :: error
      type(rktvd) :: ode
      type(mstvd) :: odems

      ode = rktvd(fu, nu, 3)
      call check(error, ode%status%code, hrweno_ok)
      if (allocated(error)) return
      call check(error, ode%status%ok(), .true.)
      if (allocated(error)) return

      ! A default-initialized object is not valid
      block
         type(rktvd) :: ode0
         call check(error, ode0%status%code, hrweno_invalid_state)
         if (allocated(error)) return
      end block

      ode = rktvd(fu, 0, 3)
      call check(error, ode%status%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, index(ode%status%msg, "neq") > 0, .true.)
      if (allocated(error)) return

      ode = rktvd(fu, nu, 0)
      call check(error, ode%status%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, index(ode%status%msg, "order") > 0, .true.)
      if (allocated(error)) return

      ode = rktvd(fu, nu, 4)
      call check(error, ode%status%code, hrweno_invalid_argument)
      if (allocated(error)) return

      odems = mstvd(fu, nu)
      call check(error, odems%status%code, hrweno_ok)
      if (allocated(error)) return

      odems = mstvd(fu, -1)
      call check(error, odems%status%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, index(odems%status%msg, "neq") > 0, .true.)

   end subroutine test_ode_invalid_inputs

   subroutine test_ode_integrate_errors(error)
   !! 'integrate' must report errors through 'status', and leave 'u' and 't' untouched.
      type(error_type), allocatable, intent(out) :: error
      type(rktvd) :: ode, odebad
      type(mstvd) :: odems
      real(dp) :: u(nu), t, tout, dt, nan, inf
      type(status_type) :: status

      nan = ieee_value(1.0_dp, ieee_quiet_nan)
      inf = ieee_value(1.0_dp, ieee_positive_inf)
      ode = rktvd(fu, nu, 2)
      u = 0.1_dp
      t = 0.0_dp
      tout = 1.0_dp
      dt = 0.01_dp

      ! Valid call
      call ode%integrate(u, t, tout, dt, status=status)
      call check(error, status%code, hrweno_ok)
      if (allocated(error)) return
      call check(error, status%ok(), .true.)
      if (allocated(error)) return

      ! Already beyond tout: nothing to do, not an error
      u = 0.1_dp
      t = 2.0_dp
      call ode%integrate(u, t, tout, dt, status=status)
      call check(error, status%code, hrweno_ok)
      if (allocated(error)) return
      call check(error, t, 2.0_dp)
      if (allocated(error)) return
      call check(error, all(u == 0.1_dp), .true.)
      if (allocated(error)) return

      ! Errors: status code, message, and no side effects
      t = 0.0_dp
      call expect(ode, u, t, tout, 0.0_dp, hrweno_no_progress)
      if (allocated(error)) return
      call expect(ode, u, t, tout, nan, hrweno_invalid_argument)
      if (allocated(error)) return
      call expect(ode, u, t, tout, inf, hrweno_invalid_argument)
      if (allocated(error)) return
      call expect(ode, u, nan, tout, dt, hrweno_invalid_argument)
      if (allocated(error)) return
      call expect(ode, u, t, nan, dt, hrweno_invalid_argument)
      if (allocated(error)) return
      call expect(ode, u(2:), t, tout, dt, hrweno_size_mismatch)
      if (allocated(error)) return

      call ode%integrate(u, t, tout, dt, itask=3, status=status)
      call check(error, status%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, index(status%msg, "itask") > 0, .true.)
      if (allocated(error)) return

      ! The object is still usable after an error
      call ode%integrate(u, t, tout, dt, status=status)
      call check(error, status%code, hrweno_ok)
      if (allocated(error)) return

      ! Failed object
      odebad = rktvd(fu, 0, 3)
      u = 0.1_dp
      t = 0.0_dp
      call expect(odebad, u, t, tout, dt, hrweno_invalid_state)
      if (allocated(error)) return

      ! 'dt' too small to change 't': error instead of an endless loop, in both directions
      t = 1.0_dp
      call expect(ode, u, t, 2.0_dp, 1e-17_dp, hrweno_no_progress)
      if (allocated(error)) return
      call expect(ode, u, t, -2.0_dp, -1e-17_dp, hrweno_no_progress)
      if (allocated(error)) return
      ! 't' can change at first, but not near 'tout'
      t = 0.0_dp
      call expect(ode, u, t, 1.0_dp, 1e-17_dp, hrweno_no_progress)
      if (allocated(error)) return
      ! With 'itask = 2', 'tout' is irrelevant
      call ode%integrate(u, t, huge(1.0_dp), dt, itask=2, status=status)
      call check(error, status%code, hrweno_ok)
      if (allocated(error)) return
      call check(error, t, dt, thr=0.0_dp)
      if (allocated(error)) return
      odems = mstvd(fu, nu)
      t = 1.0_dp
      call odems%integrate(u, t, 2.0_dp, 1e-17_dp, status=status)
      call check(error, status%code, hrweno_no_progress)
      if (allocated(error)) return
      call check(error, t, 1.0_dp, thr=0.0_dp)
      if (allocated(error)) return

      ! mstvd: same checks, and the time step must be constant
      odems = mstvd(fu, nu)
      u = 0.1_dp
      t = 0.0_dp
      call odems%integrate(u, t, 0.5_dp, dt, status=status)
      call check(error, status%code, hrweno_ok)
      if (allocated(error)) return
      call odems%integrate(u, t, 1.0_dp, dt, status=status)
      call check(error, status%code, hrweno_ok)
      if (allocated(error)) return
      call odems%integrate(u, t, 1.5_dp, dt/2, status=status)
      call check(error, status%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, index(status%msg, "dt") > 0, .true.)
      if (allocated(error)) return
      call odems%integrate(u, t, 1.5_dp, 0.0_dp, status=status)
      call check(error, status%code, hrweno_no_progress)

   contains

      subroutine expect(o, uu, tt, tto, ddt, code)
         !! Call 'integrate' and check that it fails with 'code' without changing 'uu' and 'tt'.
         class(rktvd), intent(inout) :: o
         real(dp), intent(inout) :: uu(:)
         real(dp), intent(inout) :: tt
         real(dp), intent(in) :: tto, ddt
         integer, intent(in) :: code
         real(dp) :: uu0(size(uu)), tt0
         uu0 = uu
         tt0 = tt
         call o%integrate(uu, tt, tto, ddt, status=status)
         call check(error, status%code, code)
         if (allocated(error)) return
         call check(error, len_trim(status%msg) > 0, .true.)
         if (allocated(error)) return
         call check(error, maxval(abs(uu - uu0)), 0.0_dp, thr=0.0_dp)
         if (allocated(error)) return
         ! (tt0 can be NaN)
         if (ieee_is_finite(tt0)) call check(error, tt, tt0, thr=0.0_dp)
      end subroutine expect

   end subroutine test_ode_integrate_errors

end module test_tvdode
