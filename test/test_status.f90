module test_status
!! Test for module 'status' using test-drive.
   use hrweno_status, only: hrweno_ok, hrweno_invalid_argument, hrweno_size_mismatch, &
                            hrweno_invalid_state, hrweno_no_progress, &
                            status_text, status_reset, status_raise
   use testdrive, only: new_unittest, unittest_type, error_type, check
   implicit none
   private

   public :: collect_tests_status

contains

   !> Collect all exported unit tests
   subroutine collect_tests_status(testsuite)
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("status codes and text", test_codes), &
                  new_unittest("reset and raise", test_raise) &
                  ]

   end subroutine

   subroutine test_codes(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: codes(5) = [hrweno_ok, hrweno_invalid_argument, &
                                        hrweno_size_mismatch, hrweno_invalid_state, &
                                        hrweno_no_progress]
      integer :: i, j

      ! Success is zero, so that 'status /= 0' means failure
      call check(error, hrweno_ok, 0)
      if (allocated(error)) return

      ! Codes are distinct, and have a distinct non-empty description
      do i = 1, size(codes)
         call check(error, len_trim(status_text(codes(i))) > 0, .true.)
         if (allocated(error)) return
         do j = i + 1, size(codes)
            call check(error, codes(i) /= codes(j), .true.)
            if (allocated(error)) return
            call check(error, status_text(codes(i)) /= status_text(codes(j)), .true.)
            if (allocated(error)) return
         end do
      end do

      ! Unknown codes are described too
      call check(error, trim(status_text(-1)), "unknown status code")

   end subroutine test_codes

   subroutine test_raise(error)
      type(error_type), allocatable, intent(out) :: error
      integer :: status
      character(:), allocatable :: msg

      ! Reset: success state
      status = -99
      call status_reset(status, msg)
      call check(error, status, hrweno_ok)
      if (allocated(error)) return
      call check(error, msg, "")
      if (allocated(error)) return

      ! Raise with status and msg present: returns code and detail, does not stop
      call status_raise(hrweno_invalid_argument, "Invalid input 'k'.", status, msg)
      call check(error, status, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, msg, "Invalid input 'k'.")
      if (allocated(error)) return

      ! Raise with status only: the message is optional
      status = hrweno_ok
      call status_raise(hrweno_size_mismatch, "size(v) /= ncells", status=status)
      call check(error, status, hrweno_size_mismatch)
      if (allocated(error)) return

      ! Reset and raise are also fine without any optional argument being used by the caller
      call status_reset()

      ! Note: the fallback without 'status' stops the program and cannot be tested here.

   end subroutine test_raise

end module test_status
