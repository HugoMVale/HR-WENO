module hrweno_status
!!   This module defines the status type, the status codes and the error-reporting convention
!! used by all other modules of the library.
!!   Convention: procedures that can fail accept an optional argument `status` of type
!! `status_type`. If `status` is present, it returns `hrweno_ok` in `status%code` on success, or
!! one of the codes below on failure (with a description in `status%msg` and the failing
!! procedure in `status%origin`), and the procedure never stops the program. If `status` is
!! absent and an error occurs, the procedure stops with an error message (like `allocate`
!! without `stat`).
!!   Constructors written as functions cannot have output arguments: they return an object
!! whose `status` component must be checked by the caller.
   implicit none
   private

   public :: status_type
   public :: status_text, status_reset, status_raise

   integer, parameter, public :: hrweno_ok = 0
      !! Success.
   integer, parameter, public :: hrweno_invalid_argument = 1
      !! An input argument is outside its valid range.
   integer, parameter, public :: hrweno_size_mismatch = 2
      !! The size of an array argument is inconsistent with the object.
   integer, parameter, public :: hrweno_invalid_state = 3
      !! The object is not initialized, or its initialization failed.
   integer, parameter, public :: hrweno_no_progress = 4
      !! The requested operation cannot make progress (e.g., zero time step).

   integer, parameter :: text_len = 40
   integer, parameter :: msg_len = 128
   integer, parameter :: origin_len = 48

   type :: status_type
   !! Status of an operation.
      integer :: code = hrweno_ok
         !! Status code: `hrweno_ok` on success.
      character(msg_len) :: msg = ""
         !! Description of the error (truncated if longer than `msg_len`).
      character(origin_len) :: origin = ""
         !! Procedure where the error occurred.
   contains
      procedure, pass(self) :: ok => status_type_ok
   end type status_type

contains

   pure logical function status_type_ok(self) result(res)
   !! True if the status code is `hrweno_ok`.
      class(status_type), intent(in) :: self
         !! Object.

      res = (self%code == hrweno_ok)

   end function status_type_ok

   pure function status_text(code) result(text)
   !! Generic description of a status code.
      integer, intent(in) :: code
         !! Status code.
      character(text_len) :: text
         !! Description.

      select case (code)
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

   pure subroutine status_reset(status)
   !! Set the optional output to the success state. Call at the start of a procedure.
      type(status_type), intent(out), optional :: status
         !! Status, set to `hrweno_ok` with empty message and origin.

      if (present(status)) status = status_type()

   end subroutine status_reset

   pure subroutine status_raise(code, origin, detail, status)
   !! Report an error. If `status` is present, return it; otherwise stop the program with an
   !! error message.
      integer, intent(in) :: code
         !! Error code (not `hrweno_ok`).
      character(*), intent(in) :: origin
         !! Name of the procedure reporting the error, e.g., "hrweno_weno::reconstruct".
      character(*), intent(in) :: detail
         !! Detailed description, e.g., "Invalid input 'k'. Valid range: 1 <= k <= 3.".
      type(status_type), intent(out), optional :: status
         !! Status returned to the caller.

      if (present(status)) then
         status = status_type(code, detail, origin)
      else
         error stop "hrweno: "//trim(origin)//": "//trim(status_text(code))//". "//detail
      end if

   end subroutine status_raise

end module hrweno_status
