! SPDX-License-Identifier: MIT
!
! This file is derived from the test-drive driver template
! (https://github.com/fortran-lang/test-drive), which is available under either the
! Apache-2.0 or the MIT license, at the user's option. It is used here under the MIT
! license, see LICENSE.md.

!> Driver for unit testing
program tester
   use iso_fortran_env, only: error_unit
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type, &
     & select_suite, run_selected, get_argument
   use test_tvdode, only: collect_tests_tvdode
   use test_hrweno, only: collect_tests_hrweno
   use test_fluxes, only: collect_tests_fluxes
   use test_grid, only: collect_tests_grid
   use test_status, only: collect_tests_status

   implicit none

   integer :: stat, is
   character(len=:), allocatable :: suite_name, test_name
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
                new_testsuite("tvdode", collect_tests_tvdode), &
                new_testsuite("hrweno", collect_tests_hrweno), &
                new_testsuite("fluxes", collect_tests_fluxes), &
                new_testsuite("grid", collect_tests_grid), &
                new_testsuite("status", collect_tests_status) &
                ]

   call get_argument(1, suite_name)
   call get_argument(2, test_name)

   if (allocated(suite_name)) then
      is = select_suite(testsuites, suite_name)
      if (is > 0 .and. is <= size(testsuites)) then
         if (allocated(test_name)) then
            write (error_unit, fmt) "Suite:", testsuites(is)%name
            call run_selected(testsuites(is)%collect, test_name, error_unit, stat)
            if (stat < 0) then
               error stop 1
            end if
         else
            write (error_unit, fmt) "Testing:", testsuites(is)%name
            call run_testsuite(testsuites(is)%collect, error_unit, stat)
         end if
      else
         write (error_unit, fmt) "Available testsuites"
         do is = 1, size(testsuites)
            write (error_unit, fmt) "-", testsuites(is)%name
         end do
         error stop 1
      end if
   else
      do is = 1, size(testsuites)
         write (error_unit, fmt) "Testing:", testsuites(is)%name
         call run_testsuite(testsuites(is)%collect, error_unit, stat)
      end do
   end if

   if (stat > 0) then
      write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
      error stop 1
   end if

end program tester
