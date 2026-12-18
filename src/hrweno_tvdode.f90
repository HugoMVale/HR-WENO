module hrweno_tvdode
!!   This module contains two total variation diminishing (TVD) high-order schemes for solving
!! initial value problems. It is very important to use TVD schemes for time integration. Even
!! with a TVD spatial discretization, if the time discretization is done by a non-TVD method,
!! the result may be oscillatory.
!!   Source: ICASE 97-65 by Shu, 1997.

   use ieee_arithmetic, only: ieee_is_finite
   use hrweno_kinds, only: dp
   use hrweno_status, only: status_type, hrweno_invalid_argument, hrweno_size_mismatch, &
                            hrweno_invalid_state, hrweno_no_progress, &
                            status_reset, status_raise
   implicit none
   private

   public :: rktvd, mstvd

   type, abstract :: tvdode
   !! Abstract class for TVD ODE solvers.
      procedure(integrand), pointer, nopass, private :: fu => null()
         !! Subroutine with the derivative \( u'(t,u) \).
      integer, private :: neq = 0
         !! Number of equations.
      integer, private :: order = 0
         !! Order of the method.
      integer, private :: fevals = 0
         !! Number of function evaluations.
      type(status_type) :: status = status_type(hrweno_invalid_state, "object not initialized", "")
         !! Status of the object: `status%ok()` is true if it was successfully initialized.
         !! Must be checked by the caller after initialization.
      real(dp), allocatable, private :: ui(:)
      real(dp), allocatable, private :: udot(:)
   contains
      procedure, pass(self) :: get_neq => tvdode_get_neq
      procedure, pass(self) :: get_order => tvdode_get_order
      procedure, pass(self) :: get_fevals => tvdode_get_fevals
   end type tvdode

   type, extends(tvdode) :: rktvd
   !! Runge-Kutta TVD ODE solver class.
   contains
      procedure, pass(self) :: integrate => rktvd_integrate
   end type rktvd

   type, extends(tvdode) :: mstvd
   !! Multi-step TVD ODE solver class.
      real(dp), allocatable, private :: uold(:, :)
      real(dp), allocatable, private :: udotold(:, :)
      real(dp), private :: dt = 0.0_dp
         !! Time step used since the first call (it must remain constant).
      real(dp), private :: tlast = 0.0_dp
         !! Time returned by the last call (the history is only valid from there).
      integer, private :: nhist = 0
         !! Number of previous steps stored in the history (0 at the start of a problem).
   contains
      procedure, pass(self) :: integrate => mstvd_integrate
      procedure, pass(self) :: reset => mstvd_reset
   end type mstvd

   abstract interface
      subroutine integrand(t, u, udot)
      !!  Integrand for `tvdode` class
         import :: dp
         real(dp), intent(in) :: t, u(:)
         real(dp), intent(out) :: udot(:)
      end subroutine
   end interface

   interface rktvd
      module procedure :: rktvd_init
   end interface rktvd

   interface mstvd
      module procedure :: mstvd_init
   end interface mstvd

contains

   pure integer function tvdode_get_neq(self) result(res)
   !! Number of equations.
      class(tvdode), intent(in) :: self
         !! Object.

      res = self%neq

   end function tvdode_get_neq

   pure integer function tvdode_get_order(self) result(res)
   !! Order of the method.
      class(tvdode), intent(in) :: self
         !! Object.

      res = self%order

   end function tvdode_get_order

   pure integer function tvdode_get_fevals(self) result(res)
   !! Number of function evaluations since the object was initialized.
      class(tvdode), intent(in) :: self
         !! Object.

      res = self%fevals

   end function tvdode_get_fevals

   type(rktvd) function rktvd_init(fu, neq, order) result(self)
   !! Initialize `rktvd` object.
   !!
   !! @note
   !! This function never stops the program. If an input is invalid, the returned object has
   !! `status%ok()` false and a description in `status%msg`; the caller must check `status`.
      procedure(integrand) :: fu
         !! Subroutine with the derivative \( u'(t,u) \).
      integer, intent(in) :: neq
         !! Number of equations.
      integer, intent(in) :: order
         !! Order of the method (1, 2 or 3).

      self%fu => fu

      if (neq < 1) then
         self%status = status_type(hrweno_invalid_argument, &
                                   "Invalid input 'neq'. Valid range: neq >= 1.", &
                                   "hrweno_tvdode::rktvd")
         return
      end if

      if (order < 1 .or. order > 3) then
         self%status = status_type(hrweno_invalid_argument, &
                                   "Invalid input 'order'. Valid range: 1 <= order <= 3.", &
                                   "hrweno_tvdode::rktvd")
         return
      end if

      self%neq = neq
      self%order = order
      allocate (self%ui(neq), self%udot(neq))
      self%status = status_type()

   end function rktvd_init

   subroutine rktvd_integrate(self, u, t, tout, dt, itask, status)
   !!   This subroutine implements the optimal 1st, 2nd and 3rd order TVD RK methods described
   !! in ICASE 97-65 (Shu, 1997).
   !!   The routine was built to work similarly to LSODE.
   !!   If `t` is already beyond `tout` in the direction of integration (i.e., \( (t - tout)
   !! sign(dt) > 0 \)), nothing is done and the status is `hrweno_ok`.
   !!   With `itask = 1`, the last step is shortened so that the integration ends exactly at
   !! `tout`, i.e. `t == tout` on return.
   !!
   !! @note
   !!   There are also 4th and 5th order methods, but they have lower CFL coefficients and
   !! are more difficult to implement. See Equation 4.15, page 44.
      class(rktvd), intent(inout) :: self
         !! Object.
      real(dp), intent(inout) :: u(:)
         !! Vector(neq) with the variables to integrate \( u(t) \).
      real(dp), intent(inout) :: t
         !! Time; on return it will be the current value of \(t\) (close to tout).
      real(dp), intent(in) :: tout
         !! Time where next output is desired.
      real(dp), intent(in) :: dt
         !! Time step (the last step is shortened if `itask = 1`).
      integer, intent(in), optional :: itask
         !! Flag indicating the task to be performed:
         !! 1 normal integration until tout (default);
         !! 2 single full `dt` step (`tout` is not enforced).
      type(status_type), intent(out), optional :: status
         !! Returned status: `status%code` is `hrweno_ok` on success; `hrweno_invalid_state` if
         !! the object was not successfully initialized; `hrweno_size_mismatch` if
         !! `size(u) /= neq`; `hrweno_invalid_argument` if `t`, `tout` or `dt` are not finite or
         !! `itask` is invalid; `hrweno_no_progress` if `dt` is zero or too small to
         !! change \(t\). If absent, an error stops the program.

      integer :: itask_
      logical :: valid, last
      real(dp) :: h

      ! Check input conditions
      call status_reset(status)
      call check_args(self, "hrweno_tvdode::rktvd%integrate", u, t, tout, dt, status, valid)
      if (.not. valid) return
      itask_ = 1
      if (present(itask)) then
         if (itask /= 1 .and. itask /= 2) then
            call status_raise(hrweno_invalid_argument, "hrweno_tvdode::rktvd%integrate", &
                              "Invalid input 'itask'. Valid values: 1, 2.", status)
            return
         end if
         itask_ = itask
      end if
      if (is_done(t, tout, dt)) return
      if (itask_ == 1) then
         call check_step("hrweno_tvdode::rktvd%integrate", max(abs(t), abs(tout)), dt, &
                         status, valid)
      else
         call check_step("hrweno_tvdode::rktvd%integrate", abs(t), dt, status, valid)
      end if
      if (.not. valid) return

      ! Algorithm selection
      associate (ui => self%ui, udot => self%udot)
         select case (self%order)

            ! ------------------------------- 1st-order RK (Euler) ----------------------------
            ! Equation (4.10), page 43.
         case (1)
            do
               call next_step(t, tout, dt, itask_, h, last)
               call self%fu(t, u, udot)
               u = u + h*udot
               t = t + h
               if (last) t = tout
               self%fevals = self%fevals + 1
               if (last .or. itask_ == 2) exit
            end do

            ! --------------------------------- 2nd-order RK ----------------------------------
            ! Equation (4.10), page 43.
         case (2)
            do
               call next_step(t, tout, dt, itask_, h, last)
               call self%fu(t, u, udot)
               ui = u + h*udot
               call self%fu(t + h, ui, udot)
               u = (u + ui + h*udot)/2
               t = t + h
               if (last) t = tout
               self%fevals = self%fevals + 2
               if (last .or. itask_ == 2) exit
            end do

            ! --------------------------------- 3rd-order RK -------------------------------------
            ! Equation (4.11), page 43.
         case (3)
            do
               call next_step(t, tout, dt, itask_, h, last)
               call self%fu(t, u, udot)
               ui = u + h*udot
               call self%fu(t + h, ui, udot)
               ui = (3*u + ui + h*udot)/4
               call self%fu(t + h/2, ui, udot)
               u = (u + 2*ui + 2*h*udot)/3
               t = t + h
               if (last) t = tout
               self%fevals = self%fevals + 3
               if (last .or. itask_ == 2) exit
            end do

         end select
      end associate

   end subroutine rktvd_integrate

   type(mstvd) function mstvd_init(fu, neq) result(self)
   !! Initialize `mstvd` object.
   !!
   !! @note
   !! This function never stops the program. If an input is invalid, the returned object has
   !! `status%ok()` false and a description in `status%msg`; the caller must check `status`.
      procedure(integrand) :: fu
         !! Subroutine with the derivative \( u'(t,u) \).
      integer, intent(in) :: neq
         !! Number of equations.

      self%fu => fu

      if (neq < 1) then
         self%status = status_type(hrweno_invalid_argument, &
                                   "Invalid input 'neq'. Valid range: neq >= 1.", &
                                   "hrweno_tvdode::mstvd")
         return
      end if

      self%neq = neq
      self%order = 3
      allocate (self%ui(neq), self%udot(neq), &
                self%uold(neq, self%order + 1), self%udotold(neq, self%order + 1))
      self%status = status_type()

   end function mstvd_init

   subroutine mstvd_integrate(self, u, t, tout, dt, status)
   !!   This subroutine implements a 5-step, 3rd order TVD multi-step method described
   !! in ICASE 97-65 (Shu, 1997). In theory, this method should have an efficiency 1.5 times
   !! higher than the RK method of the same order. However, in practice they appear to be
   !! almost identical.
   !!   The routine was built to work similarly to LSODE.
   !!   The integration ends at the first step that reaches `tout`. Because the time step must be
   !! constant, the last step is not shortened and, on return, `t` can exceed `tout` by less than
   !! one `dt` (in the direction of integration). If `t` is already at or beyond `tout`, nothing
   !! is done and the status is `hrweno_ok`.
   !!   Successive calls must continue from the `u` and `t` returned by the previous call. To
   !! start another problem, or to change `u`, `t` or `dt`, call `reset` first. A change of `t`
   !! or `dt` without `reset` is reported as an error, but a change of `u` is not detected.
   !!
   !! @note
   !!   There is a 2nd order multi-step method, but the corresponding CFL value is half that
   !! of the 2nd order RK method. Thus, there is no reason to implement it.
      class(mstvd), intent(inout) :: self
         !! Object.
      real(dp), intent(inout) :: u(:)
         !! Vector(neq) with the variables to integrate \( u(t) \).
      real(dp), intent(inout) :: t
         !! Time; on return it will be the current value of \(t\) (at or less than one `dt`
         !! beyond `tout`).
      real(dp), intent(in) :: tout
         !! Time where next output is desired.
      real(dp), intent(in) :: dt
         !! Time step; it must be the same in all calls (unless `reset` is called), because the
         !! method uses the history of the previous steps.
      type(status_type), intent(out), optional :: status
         !! Returned status: as in `rktvd%integrate`, plus `hrweno_invalid_argument` if `dt`
         !! differs from the value used in the first call, or `t` from the value returned by the
         !! last call. If absent, an error stops the program.

      type(rktvd) :: ode_start
      type(status_type) :: status_start
      real(dp) :: tnew
      logical :: valid

      ! Check input conditions
      call status_reset(status)
      call check_args(self, "hrweno_tvdode::mstvd%integrate", u, t, tout, dt, status, valid)
      if (.not. valid) return
      if (self%nhist > 0) then
         if (dt /= self%dt) then
            call status_raise(hrweno_invalid_argument, "hrweno_tvdode::mstvd%integrate", &
                              "Invalid input 'dt'. The time step of 'mstvd' must be constant.", &
                              status)
            return
         end if
         if (t /= self%tlast) then
            call status_raise(hrweno_invalid_argument, "hrweno_tvdode::mstvd%integrate", &
                              "Invalid input 't'. It must be the value returned by the last "// &
                              "call, unless 'reset' is called.", status)
            return
         end if
      end if

      if (is_done(t, tout, dt) .or. t == tout) return
      call check_step("hrweno_tvdode::mstvd%integrate", max(abs(t), abs(tout)), dt, &
                      status, valid)
      if (.not. valid) return

      associate (ui => self%ui, udot => self%udot, uold => self%uold, udotold => self%udotold)
      do

         if (is_done(t, tout, dt) .or. t == tout) exit

         ! First step of a problem
         if (self%nhist == 0) self%dt = dt

         call self%fu(t, u, udot)
         self%fevals = self%fevals + 1

         if (self%nhist < self%order + 1) then
            ! The starting values must be computed with a single-step method: we chose the RK
            ! method of the same order. With 'itask=2', the value of 'tout' is not important, it
            ! just needs to be beyond 't'.
            ui = u
            tnew = t
            ode_start = rktvd(self%fu, self%neq, self%order)
            call ode_start%integrate(ui, tnew, t + 2*dt, dt, itask=2, status=status_start)
            self%fevals = self%fevals + ode_start%fevals
            if (.not. status_start%ok()) then
               call status_raise(status_start%code, "hrweno_tvdode::mstvd%integrate", &
                                 "Failed to compute the starting values: "//status_start%msg, &
                                 status)
               return
            end if
            self%nhist = self%nhist + 1
         else
            ! Equation (4.26), page 48.
            ui = (25*u + 50*dt*udot + 7*uold(:, 4) + 10*dt*udotold(:, 4))/32
            tnew = t + dt
         end if

         ! Shift u and udot values one step into the past
         udotold = eoshift(udotold, shift=-1, dim=2)
         uold = eoshift(uold, shift=-1, dim=2)
         udotold(:, 1) = udot
         uold(:, 1) = u
         u = ui
         t = tnew
         self%tlast = t

      end do
      end associate

   end subroutine mstvd_integrate

   pure subroutine mstvd_reset(self)
   !! Discard the history of the previous steps, so that the next call to `integrate` starts a
   !! new problem, with any `u`, `t` and `dt`. The number of function evaluations is not reset.
      class(mstvd), intent(inout) :: self
         !! Object.

      self%nhist = 0

   end subroutine mstvd_reset

   pure subroutine next_step(t, tout, dt, itask, h, last)
    !! Aux procedure to compute the size of the next step. With `itask = 1`, the step is
    !! shortened if it would go beyond `tout`.
      real(dp), intent(in) :: t
        !! Current time.
      real(dp), intent(in) :: tout
        !! Time where next output is desired.
      real(dp), intent(in) :: dt
        !! Nominal time step.
      integer, intent(in) :: itask
        !! Task flag, see `rktvd%integrate`.
      real(dp), intent(out) :: h
        !! Size of the next step.
      logical, intent(out) :: last
        !! True if the step ends at `tout`.

      h = dt
      last = .false.
      if (itask == 1) then
         if ((t + dt - tout)*sign(1.0_dp, dt) >= 0.0_dp) then
            h = tout - t
            last = .true.
         end if
      end if

   end subroutine next_step

   pure logical function is_done(t, tout, dt)
    !! Aux function to check if the integration is finished.
      real(dp), intent(in) :: t
        !! Current time.
      real(dp), intent(in) :: tout
        !! Time where next output is desired.
      real(dp), intent(in) :: dt
        !! Time step.

      is_done = (t - tout)*sign(1.0_dp, dt) > 0.0_dp

   end function is_done

   pure subroutine check_args(self, origin, u, t, tout, dt, status, valid)
   !! Aux procedure to check the arguments common to the `integrate` methods. If an error is
   !! found, it is reported through `status`, and `valid` is false.
      class(tvdode), intent(in) :: self
         !! Object.
      character(*), intent(in) :: origin
         !! Name of the calling procedure.
      real(dp), intent(in) :: u(:)
         !! Variables to integrate.
      real(dp), intent(in) :: t
         !! Current time.
      real(dp), intent(in) :: tout
         !! Time where next output is desired.
      real(dp), intent(in) :: dt
         !! Time step.
      type(status_type), intent(inout), optional :: status
         !! Status.
      logical, intent(out) :: valid
         !! True if all arguments are valid.

      valid = .false.

      if (.not. self%status%ok()) then
         call status_raise(hrweno_invalid_state, origin, &
                           "ode object not initialized or initialization failed.", status)
         return
      end if

      if (size(u) /= self%neq) then
         call status_raise(hrweno_size_mismatch, origin, "size(u) /= neq.", status)
         return
      end if

      if (.not. (ieee_is_finite(t) .and. ieee_is_finite(tout))) then
         call status_raise(hrweno_invalid_argument, origin, &
                           "Invalid input 't' or 'tout': not finite.", status)
         return
      end if

      if (.not. ieee_is_finite(dt)) then
         call status_raise(hrweno_invalid_argument, origin, "Invalid input 'dt': not finite.", &
                           status)
         return
      end if

      if (dt == 0.0_dp) then
         call status_raise(hrweno_no_progress, origin, "Invalid input 'dt'. Valid range: dt /= 0.", &
                           status)
         return
      end if

      valid = .true.

   end subroutine check_args

   pure subroutine check_step(origin, tmax, dt, status, valid)
   !! Aux procedure to check that the time step is large enough to change the time. Otherwise,
   !! the integration would never end.
      character(*), intent(in) :: origin
         !! Name of the calling procedure.
      real(dp), intent(in) :: tmax
         !! Largest absolute value of the time during the integration.
      real(dp), intent(in) :: dt
         !! Time step.
      type(status_type), intent(inout), optional :: status
         !! Status.
      logical, intent(out) :: valid
         !! True if the time step is valid.

      valid = abs(dt) >= spacing(tmax)
      if (.not. valid) then
         call status_raise(hrweno_no_progress, origin, &
                           "Invalid input 'dt'. Too small compared to 't' or 'tout'.", status)
      end if

   end subroutine check_step

end module hrweno_tvdode
