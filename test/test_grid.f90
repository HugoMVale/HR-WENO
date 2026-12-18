module test_grid
    !! Test for module 'grid' using test-drive.
   use iso_fortran_env, only: dp => real64, stderr => error_unit
   use ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf
   use hrweno_grids, only: grid1
   use hrweno_status, only: status_type, hrweno_ok, hrweno_invalid_argument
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
                  new_unittest("geometric limiting cases", test_geometric_limits), &
                  new_unittest("invalid inputs", test_invalid_inputs) &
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

      call check(error, g%spacing, ref%spacing)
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

      ! Large ratio: valid, as long as the smallest cell can be represented
      call gx%geometric(xmin, xmax, 2.0_dp, 40)
      call check(error, all(gx%width > 0.0_dp), .true.)
      if (allocated(error)) return
      call check(error, gx%edges(40), xmax)

   end subroutine test_geometric_limits

   subroutine test_invalid_inputs(error)
   !! Invalid inputs must not stop the program: the error is returned in 'status' and the grid
   !! is left unchanged.
      type(error_type), allocatable, intent(out) :: error
      type(grid1) :: g, gref
      real(dp) :: nan, inf
      type(status_type) :: status

      nan = ieee_value(1.0_dp, ieee_quiet_nan)
      inf = ieee_value(1.0_dp, ieee_positive_inf)

      ! Valid calls: status ok, empty message
      call g%linear(1.0_dp, 2.0_dp, 5, name="g", status=status)
      call check(error, status%code, hrweno_ok)
      if (allocated(error)) return
      call check(error, status%ok(), .true.)
      if (allocated(error)) return
      call gref%linear(1.0_dp, 2.0_dp, 5, name="g")

      ! linear
      call g%linear(2.0_dp, 1.0_dp, 5, status=status)
      call expect(error, g, gref, status, "xmax")
      if (allocated(error)) return
      call g%linear(1.0_dp, 2.0_dp, 0, status=status)
      call expect(error, g, gref, status, "ncells")
      if (allocated(error)) return
      call g%linear(nan, 2.0_dp, 5, status=status)
      call expect(error, g, gref, status, "finite")
      if (allocated(error)) return
      call g%linear(1.0_dp, inf, 5, status=status)
      call expect(error, g, gref, status, "finite")
      if (allocated(error)) return

      ! bilinear
      call g%bilinear(1.0_dp, 1.0_dp, 3.0_dp, [2, 2], status=status)
      call expect(error, g, gref, status, "xcross")
      if (allocated(error)) return
      call g%bilinear(1.0_dp, 2.0_dp, 2.0_dp, [2, 2], status=status)
      call expect(error, g, gref, status, "xmax")
      if (allocated(error)) return
      call g%bilinear(1.0_dp, 2.0_dp, 3.0_dp, [2, 0], status=status)
      call expect(error, g, gref, status, "ncells")
      if (allocated(error)) return
      call g%bilinear(1.0_dp, nan, 3.0_dp, [2, 2], status=status)
      call expect(error, g, gref, status, "finite")
      if (allocated(error)) return

      ! log
      call g%log(0.0_dp, 2.0_dp, 5, status=status)
      call expect(error, g, gref, status, "xmin")
      if (allocated(error)) return
      call g%log(2.0_dp, 1.0_dp, 5, status=status)
      call expect(error, g, gref, status, "xmax")
      if (allocated(error)) return
      call g%log(1.0_dp, 2.0_dp, -1, status=status)
      call expect(error, g, gref, status, "ncells")
      if (allocated(error)) return
      call g%log(1.0_dp, nan, 5, status=status)
      call expect(error, g, gref, status, "finite")
      if (allocated(error)) return

      ! geometric
      call g%geometric(2.0_dp, 1.0_dp, 1.1_dp, 5, status=status)
      call expect(error, g, gref, status, "xmax")
      if (allocated(error)) return
      call g%geometric(1.0_dp, 2.0_dp, 0.0_dp, 5, status=status)
      call expect(error, g, gref, status, "ratio")
      if (allocated(error)) return
      call g%geometric(1.0_dp, 2.0_dp, 1.1_dp, 0, status=status)
      call expect(error, g, gref, status, "ncells")
      if (allocated(error)) return
      call g%geometric(1.0_dp, 2.0_dp, nan, 5, status=status)
      call expect(error, g, gref, status, "finite")
      if (allocated(error)) return

      ! Valid inputs, but the cells have zero width or the edges overflow
      call g%linear(1.0_dp, 1.0_dp + 1e-15_dp, 100, status=status)
      call expect(error, g, gref, status, "edges")
      if (allocated(error)) return
      call g%linear(-huge(1.0_dp), huge(1.0_dp), 4, status=status)
      call expect(error, g, gref, status, "edges")
      if (allocated(error)) return
      call g%bilinear(0.0_dp, 1.0_dp, 1.0_dp + 1e-15_dp, [2, 100], status=status)
      call expect(error, g, gref, status, "edges")
      if (allocated(error)) return
      call g%log(1.0_dp, 1.0_dp + 1e-15_dp, 100, status=status)
      call expect(error, g, gref, status, "edges")
      if (allocated(error)) return
      call g%geometric(1.0_dp, 2.0_dp, 2.0_dp, 2000, status=status)
      call expect(error, g, gref, status, "edges")
      if (allocated(error)) return

      ! xmax/xmin overflows, but the log grid is valid
      block
         type(grid1) :: glog
         call glog%log(1e-200_dp, 1e200_dp, 4, status=status)
         call check(error, status%code, hrweno_ok)
         if (allocated(error)) return
         call check(error, glog%edges(2), 1.0_dp, rel=.true., thr=1e-10_dp)
         if (allocated(error)) return
      end block

      ! The status is also returned for a failure without any other optional argument
      call g%linear(1.0_dp, 2.0_dp, 0, status=status)
      call check(error, status%code, hrweno_invalid_argument)

   end subroutine test_invalid_inputs

   subroutine expect(error, g, gref, status, what)
   !! Check that a call failed with 'hrweno_invalid_argument', mentioning 'what', and that the
   !! grid is the same as 'gref'.
      type(error_type), allocatable, intent(out) :: error
      type(grid1), intent(in) :: g, gref
      type(status_type), intent(in) :: status
      character(*), intent(in) :: what

      call check(error, status%code, hrweno_invalid_argument)
      if (allocated(error)) return
      call check(error, index(status%origin, "grid1") > 0, .true.)
      if (allocated(error)) return
      call check(error, index(status%msg, what) > 0, .true.)
      if (allocated(error)) return
      call check(error, g%ncells, gref%ncells)
      if (allocated(error)) return
      call check(error, g%spacing, gref%spacing)
      if (allocated(error)) return
      call check(error, g%edges, gref%edges, thr=0.0_dp)

   end subroutine expect

end module test_grid
