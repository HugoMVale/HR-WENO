module hrweno_status
!!   This module defines the status codes and the error-reporting convention used by all other
!! modules of the library.
!!   Convention: procedures that can fail accept the optional arguments `status` and `msg`.
!! If `status` is present, it returns `hrweno_ok` on success or one of the codes below on
!! failure, and the procedure never stops the program. If `status` is absent and an error
!! occurs, the procedure stops with an error message (like `allocate` without `stat`).
!! Constructors written as functions cannot have output arguments: they return an object
!! whose `status` component must be checked by the caller.
   implicit none
   private

   public :: status_text, status_reset, status_raise

   integer, parameter, public :: hrweno_ok = 0
      !! success
   integer, parameter, public :: hrweno_invalid_argument = 1
      !! an input argument is outside its valid range
   integer, parameter, public :: hrweno_size_mismatch = 2
      !! the size of an array argument is inconsistent with the object
   integer, parameter, public :: hrweno_invalid_state = 3
      !! the object is not initialized, or its initialization failed
   integer, parameter, public :: hrweno_no_progress = 4
      !! the requested operation cannot make progress (e.g., zero time step)

   integer, parameter :: text_len = 40

contains

   pure function status_text(status) result(text)
   !! Generic description of a status code.
      integer, intent(in) :: status
         !! status code
      character(text_len) :: text
         !! description

      select case (status)
      case (hrweno_ok)
         text = "success"
      case (hrweno_invalid_argument)
         text = "invalid argument"
      case (hrweno_size_mismatch)
         text = "array size mismatch"
      case (hrweno_invalid_state)
         text = "object not initialized or failed"
      case (hrweno_no_progress)
         text = "operation cannot make progress"
      case default
         text = "unknown status code"
      end select

   end function status_text

   pure subroutine status_reset(status, msg)
   !! Set the optional outputs to the success state. Call at the start of a procedure.
      integer, intent(out), optional :: status
         !! status code, set to `hrweno_ok`
      character(:), allocatable, intent(out), optional :: msg
         !! message, set to an empty string

      if (present(status)) status = hrweno_ok
      if (present(msg)) msg = ""

   end subroutine status_reset

   pure subroutine status_raise(code, detail, status, msg)
   !! Report an error. If `status` is present, return `code` and `detail`; otherwise stop the
   !! program with an error message.
      integer, intent(in) :: code
         !! error code (not `hrweno_ok`)
      character(*), intent(in) :: detail
         !! detailed description, e.g., "Invalid input 'k'. Valid range: 1 <= k <= 3."
      integer, intent(out), optional :: status
         !! status code returned to the caller
      character(:), allocatable, intent(out), optional :: msg
         !! message returned to the caller

      if (present(status)) then
         status = code
         if (present(msg)) msg = detail
      else
         error stop "hrweno: "//trim(status_text(code))//". "//detail
      end if

   end subroutine status_raise

end module hrweno_status
