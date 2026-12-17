module test_grid
    !! Test for module 'grid' using test-drive.
   use iso_fortran_env, only: dp => real64, stderr => error_unit
   use hrweno_grids, only: grid1
   use testdrive, only: new_unittest, unittest_type, error_type, check
   implicit none
   private

   public :: collect_tests_grid

   logical, parameter :: verbose = .false.
   real(dp), parameter :: rtol = 1e-5_dp

contains

   !> Collect all exported unit tests
   subroutine collect_tests_grid(testsuite)
      ! Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
                  new_unittest("linear", test_linear), &
                  new_unittest("log", test_log), &
                  new_unittest("geometric", test_geometric), &
                  new_unittest("bilinear", test_bilinear), &
                  new_unittest("copy is independent", test_copy), &
                  new_unittest("reinit with another grid type", test_reinit), &
                  new_unittest("geometric limiting cases", test_geometric_limits) &
                  ]

   end subroutine

   subroutine test_linear(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid1) :: gx
      real(dp) :: xmin, xmax
      integer :: nc

      ! General settings
      xmin = 1.0_dp
      xmax = 1e3_dp
      nc = 10**6

      ! Make grid
      call gx%linear(xmin, xmax, nc, name="F [N]")

      ! Checks
      call check(error, gx%ncells, nc)
      if (allocated(error)) return
      call check(error, gx%edges(0), xmin, rel=.true., thr=rtol)
      if (allocated(error)) return
      call check(error, gx%edges(nc), xmax, rel=.true., thr=rtol)
      if (allocated(error)) return
      call check(error, gx%left, gx%edges(0:nc - 1))
      if (allocated(error)) return
      call check(error, gx%right, gx%edges(1:nc))
      if (allocated(error)) return
      call check(error, gx%width, gx%right - gx%left)
      if (allocated(error)) return
      call check(error, gx%center, (gx%left + gx%right)/2)
      if (allocated(error)) return

   end subroutine test_linear

   subroutine test_log(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid1) :: gx
      real(dp) :: xmin, xmax
      integer :: nc

      ! General settings
      xmin = 1e-1_dp
      xmax = 1e3_dp
      nc = 10**4

      ! Make grid
      call gx%log(xmin, xmax, nc, name="T [K]")

      ! Checks
      call check(error, gx%ncells, nc)
      if (allocated(error)) return
      call check(error, gx%edges(0), xmin, rel=.true., thr=rtol)
      if (allocated(error)) return
      call check(error, gx%edges(nc), xmax, rel=.true., thr=rtol)
      if (allocated(error)) return
      call check(error, gx%left, gx%edges(0:nc - 1))
      if (allocated(error)) return
      call check(error, gx%right, gx%edges(1:nc))
      if (allocated(error)) return
      call check(error, gx%width, gx%right - gx%left)
      if (allocated(error)) return
      call check(error, gx%center, (gx%left + gx%right)/2)
      if (allocated(error)) return

   end subroutine test_log

   subroutine test_geometric(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid1) :: gx
      real(dp) :: xmin, xmax, ratio
      integer :: nc

      ! General settings
      xmin = 1e1_dp
      xmax = 1e3_dp
      ratio = 1.1_dp
      nc = 10**2

      ! Make grid
      call gx%geometric(xmin, xmax, ratio, nc, name="P [W]")

      ! Checks
      call check(error, gx%ncells, nc)
      if (allocated(error)) return
      call check(error, gx%edges(0), xmin, rel=.true., thr=rtol)
      if (allocated(error)) return
      call check(error, gx%edges(nc), xmax, rel=.true., thr=rtol)
      if (allocated(error)) return
      call check(error, gx%left, gx%edges(0:nc - 1))
      if (allocated(error)) return
      call check(error, gx%right, gx%edges(1:nc))
      if (allocated(error)) return
      call check(error, gx%width, gx%right - gx%left)
      if (allocated(error)) return
      call check(error, gx%center, (gx%left + gx%right)/2)
      if (allocated(error)) return

   end subroutine test_geometric

   subroutine test_bilinear(error)
      type(error_type), allocatable, intent(out) :: error
      type(grid1) :: gx
      real(dp) :: xmin, xcross, xmax
      integer :: nc(2), ncsum

      ! General settings
      xmin = 0.0_dp
      xcross = 1e1_dp
      xmax = 1e3_dp
      nc = [124, 365]
      ncsum = sum(nc)

      ! Make grid
      call gx%bilinear(xmin, xcross, xmax, nc, name="W [J]")

      ! Checks
      call check(error, gx%ncells, ncsum)
      if (allocated(error)) return
      call check(error, gx%edges(0), xmin, rel=.true., thr=rtol)
      if (allocated(error)) return
      call check(error, gx%edges(nc(1)), xcross, rel=.true., thr=rtol)
      if (allocated(error)) return
      call check(error, gx%edges(ncsum), xmax, rel=.true., thr=rtol)
      if (allocated(error)) return
      call check(error, gx%left, gx%edges(0:ncsum - 1))
      if (allocated(error)) return
      call check(error, gx%right, gx%edges(1:ncsum))
      if (allocated(error)) return
      call check(error, gx%width, gx%right - gx%left)
      if (allocated(error)) return
      call check(error, gx%center, (gx%left + gx%right)/2)
      if (allocated(error)) return

   end subroutine test_bilinear

   subroutine test_copy(error)
   !! Regression test: a copy of a grid must not depend on the original.
      type(error_type), allocatable, intent(out) :: error
      type(grid1) :: g1, g2
      integer, parameter :: nc = 10

      call g1%linear(1.0_dp, 2.0_dp, nc)
      g2 = g1

      ! Re-initialize the original with a different grid
      call g1%linear(10.0_dp, 30.0_dp, 2*nc)

      ! The copy must still be consistent with its own edges
      call check(error, g2%ncells, nc)
      if (allocated(error)) return
      call check(error, g2%left, g2%edges(0:nc - 1))
      if (allocated(error)) return
      call check(error, g2%right, g2%edges(1:nc))
      if (allocated(error)) return
      call check(error, g2%left(1), 1.0_dp, rel=.true., thr=rtol)
      if (allocated(error)) return
      call check(error, g2%right(nc), 2.0_dp, rel=.true., thr=rtol)

   end subroutine test_copy

   subroutine test_reinit(error)
   !! Regression test: re-initializing a grid with another type leaves no trace of the old one.
      type(error_type), allocatable, intent(out) :: error
      type(grid1) :: g, ref
      integer, parameter :: nc = 10

      ! linear -> bilinear
      call g%linear(0.0_dp, 5.0_dp, 3*nc, name="old")
      call g%bilinear(1.0_dp, 2.0_dp, 4.0_dp, [nc, 2*nc], name="new")
      call ref%bilinear(1.0_dp, 2.0_dp, 4.0_dp, [nc, 2*nc], name="new")
      call check_same(error, g, ref)
      if (allocated(error)) return

      ! bilinear -> log (no name given: must reset to "")
      call g%log(1.0_dp, 1e3_dp, nc)
      call ref%log(1.0_dp, 1e3_dp, nc)
      call check_same(error, g, ref)

   end subroutine test_reinit

   subroutine check_same(error, g, ref)
      type(error_type), allocatable, intent(out) :: error
      type(grid1), intent(in) :: g, ref

      call check(error, g%scale, ref%scale)
      if (allocated(error)) return
      call check(error, g%name, ref%name)
      if (allocated(error)) return
      call check(error, g%ncells, ref%ncells)
      if (allocated(error)) return
      call check(error, size(g%edges), size(ref%edges))
      if (allocated(error)) return
      call check(error, size(g%left) + size(g%right) + size(g%center) + size(g%width), &
                 4*ref%ncells)
      if (allocated(error)) return
      call check(error, maxval(abs(g%edges - ref%edges)), 0.0_dp, thr=0.0_dp)

   end subroutine check_same

   subroutine test_geometric_limits(error)
   !! Regression test: ratio = 1 (and close to 1) must give a linear grid; large ratios
   !! must not produce NaN.
      type(error_type), allocatable, intent(out) :: error
      type(grid1) :: gx, glin
      real(dp), parameter :: xmin = 2.0_dp, xmax = 7.0_dp
      integer, parameter :: nc = 50
      real(dp) :: ratio(2), rdec_inc(2)
      integer :: k

      call glin%linear(xmin, xmax, nc)

      ratio = [1.0_dp, 1.0_dp + 1e-12_dp]
      do k = 1, size(ratio)
         call gx%geometric(xmin, xmax, ratio(k), nc)
         call check(error, all(gx%edges == gx%edges), .true.)
         if (allocated(error)) return
         call check(error, maxval(abs(gx%edges - glin%edges)), 0.0_dp, thr=1e-9_dp)
         if (allocated(error)) return
         call check(error, gx%edges(0), xmin)
         if (allocated(error)) return
         call check(error, gx%edges(nc), xmax)
         if (allocated(error)) return
      end do

      ! Decreasing and increasing widths: constant ratio between consecutive widths
      rdec_inc = [0.9_dp, 1.1_dp]
      do k = 1, 2
         call gx%geometric(xmin, xmax, rdec_inc(k), nc)
         call check(error, gx%width(nc/2 + 1)/gx%width(nc/2), rdec_inc(k), &
                    rel=.true., thr=1e-10_dp)
         if (allocated(error)) return
         call check(error, all(gx%width > 0.0_dp), .true.)
         if (allocated(error)) return
      end do

      ! Extreme ratio: no NaN
      call gx%geometric(xmin, xmax, 2.0_dp, 2000)
      call check(error, all(gx%edges == gx%edges), .true.)
      if (allocated(error)) return
      call check(error, gx%edges(2000), xmax)

   end subroutine test_geometric_limits

end module test_grid
