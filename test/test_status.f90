module test_status
!! Test for module 'status' using test-drive.
   use hrweno_status, only: status_type, hrweno_ok, hrweno_invalid_argument, &
                            hrweno_size_mismatch, hrweno_invalid_state, hrweno_no_progress, &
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
                  new_unittest("status type", test_type), &
                  new_unittest("reset and raise", test_raise) &
                  ]

   end subroutine

   subroutine test_codes(error)
      type(error_type), allocatable, intent(out) :: error
      integer, parameter :: codes(5) = [hrweno_ok, hrweno_invalid_argument, &
                                        hrweno_size_mismatch, hrweno_invalid_state, &
                                        hrweno_no_progress]
      integer :: i, j

      ! Success is zero, so that 'code /= 0' means failure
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

   subroutine test_type(error)
      type(error_type), allocatable, intent(out) :: error
      type(status_type) :: st, st2

      ! Default status is success, with empty message and origin
      call check(error, st%code, hrweno_ok)
      if (allocated(error)) return
      call check(error, st%ok(), .true.)
      if (allocated(error)) return
      call check(error, len_trim(st%msg) + len_trim(st%origin), 0)
      if (allocated(error)) return

      ! Failure
      st = status_type(hrweno_invalid_argument, "bad k", "mod::proc")
      call check(error, st%ok(), .false.)
      if (allocated(error)) return

      ! A status can be copied and compared by value (no pointers or allocatables)
      st2 = st
      st = status_type()
      call check(error, st2%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, trim(st2%msg), "bad k")
      if (allocated(error)) return
      call check(error, trim(st2%origin), "mod::proc")
      if (allocated(error)) return

      ! Over-long messages are truncated, not rejected
      st = status_type(hrweno_invalid_argument, repeat("x", 1000), repeat("y", 1000))
      call check(error, st%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, len_trim(st%msg) > 0 .and. len_trim(st%origin) > 0, .true.)

   end subroutine test_type

   subroutine test_raise(error)
      type(error_type), allocatable, intent(out) :: error
      type(status_type) :: status

      ! Reset: success state, whatever it was before
      status = status_type(hrweno_no_progress, "old", "old")
      call status_reset(status)
      call check(error, status%ok(), .true.)
      if (allocated(error)) return
      call check(error, len_trim(status%msg) + len_trim(status%origin), 0)
      if (allocated(error)) return

      ! Raise with status present: returns code, origin and detail, does not stop
      call status_raise(hrweno_invalid_argument, "hrweno_weno::weno", "Invalid input 'k'.", status)
      call check(error, status%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, trim(status%origin), "hrweno_weno::weno")
      if (allocated(error)) return
      call check(error, trim(status%msg), "Invalid input 'k'.")
      if (allocated(error)) return

      ! Reset without status is a no-op
      call status_reset()

      ! Note: the fallback without 'status' stops the program and cannot be tested here.

   end subroutine test_raise

end module test_status
