module hrweno_grids
!!   This module implements a convenience 1D grid class. The module is mostly intended to help
!! write the examples. The WENO schemes themselves are completely independent from this module,
!! so that they can be used anywhere.

   use ieee_arithmetic, only: ieee_is_finite
   use hrweno_kinds, only: dp
   use hrweno_status, only: status_type, hrweno_invalid_argument, status_reset, status_raise
   implicit none
   private

   public :: grid1

   type :: grid1
    !! 1D grid class.
      character(:), allocatable :: name
        !! Variable name.
      character(:), allocatable :: spacing
        !! Spacing type of the grid (e.g., "linear", "log").
      integer :: ncells
        !! Number of cells.
      real(dp), allocatable :: edges(:)
        !! Vector(0:ncells) of cell edges.
      real(dp), allocatable :: center(:)
        !! Vector(ncells) of cell centers, \( x_i \).
      real(dp), allocatable :: width(:)
        !! Vector(ncells) of cell widths,  \( x_{i+1/2} - x_{i-1/2} \).
      real(dp), allocatable :: left(:)
        !! Vector(ncells) of left cell boundaries, \( x_{i-1/2} \).
      real(dp), allocatable :: right(:)
        !! Vector(ncells) of right cell boundaries, \( x_{i+1/2} \).
   contains
      procedure, pass(self) :: linear => grid1_linear
      procedure, pass(self) :: bilinear => grid1_bilinear
      procedure, pass(self) :: log => grid1_log
      procedure, pass(self) :: geometric => grid1_geometric
      procedure, pass(self), private :: compute => grid1_compute
   end type grid1

contains

   pure subroutine grid1_linear(self, xmin, xmax, ncells, name, status)
    !! Initialize **linear** grid. <br>
    !! Constant width: \( width(i) = width(i+1) \)
    !!
    !!```
    !!     |  ...  |------(i)------|------(i+1)------|  ...  |
    !!    xmin      <-  width(i) -> <- width(i+1)  ->       xmax
    !!```
    !!
      class(grid1), intent(inout) :: self
        !! Object.
      real(dp), intent(in) :: xmin
        !! Lower boundary of grid domain.
      real(dp), intent(in) :: xmax
        !! Upper boundary of grid domain.
      integer, intent(in) :: ncells
        !! Number of grid cells.
      character(*), intent(in), optional :: name
        !! Grid name (default="").
      type(status_type), intent(out), optional :: status
        !! Returned status: `status%code` is `hrweno_ok` on success, `hrweno_invalid_argument`
        !! if an input is invalid or if the cells cannot be represented in double precision,
        !! e.g. zero width (the grid is then left unchanged). If absent, an error stops the
        !! program.

      real(dp) :: xedges(0:ncells), rx
      integer :: i

      call status_reset(status)

      if (.not. (ieee_is_finite(xmin) .and. ieee_is_finite(xmax))) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%linear", &
                           "Invalid input 'xmin', 'xmax': not finite.", status)
         return
      end if

      ! Check input
      if (xmax <= xmin) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%linear", &
                           "Invalid input 'xmin', 'xmax'. Valid range: xmax > xmin.", status)
         return
      end if
      if (ncells < 1) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%linear", &
                           "Invalid input 'ncells'. Valid range: ncells >= 1.", status)
         return
      end if

      ! Compute mesh
      rx = (xmax - xmin)/ncells
      do i = 0, ncells
         xedges(i) = xmin + rx*i
      end do

      call self%compute(xedges, "linear", name, status)

   end subroutine grid1_linear

   pure subroutine grid1_bilinear(self, xmin, xcross, xmax, ncells, name, status)
    !! Initialize **bilinear** grid.
    !! Equivalent to 2 linear grids in series.
    !!
    !!```
    !!     |  ...  |--|--|--| ... | ... |---|---|---|  ...  |
    !!    xmin                  xcross                     xmax
    !!```
    !!
      class(grid1), intent(inout) :: self
        !! Object.
      real(dp), intent(in) :: xmin
        !! Lower boundary of grid domain.
      real(dp), intent(in) :: xcross
        !! Cross-over boundary of grid domain.
      real(dp), intent(in) :: xmax
        !! Upper boundary of grid domain.
      integer, intent(in) :: ncells(2)
        !! Number of grid cells in range [xmin, xcross] and [xcross, xmax].
      character(*), intent(in), optional :: name
        !! Grid name (default="").
      type(status_type), intent(out), optional :: status
        !! Returned status: `status%code` is `hrweno_ok` on success, `hrweno_invalid_argument`
        !! if an input is invalid or if the cells cannot be represented in double precision,
        !! e.g. zero width (the grid is then left unchanged). If absent, an error stops the
        !! program.

      real(dp) :: xedges(0:sum(ncells)), rx
      integer :: i

      call status_reset(status)

      if (.not. (ieee_is_finite(xmin) .and. ieee_is_finite(xcross) .and. ieee_is_finite(xmax))) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%bilinear", &
                           "Invalid input 'xmin', 'xcross', 'xmax': not finite.", status)
         return
      end if

      if (xcross <= xmin) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%bilinear", &
                           "Invalid input 'xmin', 'xcross'. Valid range: xcross > xmin.", status)
         return
      end if
      if (xmax <= xcross) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%bilinear", &
                           "Invalid input 'xcross', 'xmax'. Valid range: xmax > xcross.", status)
         return
      end if
      if (any(ncells < 1)) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%bilinear", &
                           "Invalid input 'ncells'. Valid range: ncells(i) >= 1.", status)
         return
      end if

      ! Compute mesh [xmin, xcross]
      rx = (xcross - xmin)/ncells(1)
      do i = 0, ncells(1)
         xedges(i) = xmin + rx*i
      end do

      ! Compute mesh [xcross, xmax]
      rx = (xmax - xcross)/ncells(2)
      do i = 1, ncells(2)
         xedges(ncells(1) + i) = xcross + rx*i
      end do

      call self%compute(xedges, "bilinear", name, status)

   end subroutine grid1_bilinear

   pure subroutine grid1_log(self, xmin, xmax, ncells, name, status)
   !! Initialize **logarithmic** grid. <br>
   !! Equivalent to a linear grid in terms of \( y=\log(x) \).
   !!
      class(grid1), intent(inout) :: self
        !! Object.
      real(dp), intent(in) :: xmin
        !! Lower boundary of grid domain (xmin>0).
      real(dp), intent(in) :: xmax
        !! Upper boundary of grid domain.
      integer, intent(in) :: ncells
        !! Number of grid cells.
      character(*), intent(in), optional :: name
        !! Grid name (default="").
      type(status_type), intent(out), optional :: status
        !! Returned status: `status%code` is `hrweno_ok` on success, `hrweno_invalid_argument`
        !! if an input is invalid or if the cells cannot be represented in double precision,
        !! e.g. zero width (the grid is then left unchanged). If absent, an error stops the
        !! program.

      real(dp) :: xedges(0:ncells), rx
      integer :: i

      call status_reset(status)

      if (.not. (ieee_is_finite(xmin) .and. ieee_is_finite(xmax))) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%log", &
                           "Invalid input 'xmin', 'xmax': not finite.", status)
         return
      end if

      ! Check input
      if (xmin <= 0.0_dp) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%log", &
                           "Invalid input 'xmin'. Valid range: xmin > 0.", status)
         return
      end if
      if (.not. (xmax > xmin)) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%log", &
                           "Invalid input 'xmin', 'xmax'. Valid range: xmax > xmin.", status)
         return
      end if
      if (ncells < 1) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%log", &
                           "Invalid input 'ncells'. Valid range: ncells >= 1.", status)
         return
      end if

      ! Compute mesh
      rx = (log(xmax) - log(xmin))/ncells ! xmax/xmin could overflow
      do i = 0, ncells
         xedges(i) = log(xmin) + rx*i
      end do
      xedges = exp(xedges)

      call self%compute(xedges, "log", name, status)

   end subroutine grid1_log

   pure subroutine grid1_geometric(self, xmin, xmax, ratio, ncells, name, status)
    !! Initialize **geometric** grid. <br>
    !! Geometrically increasing/decreasing width: \( width(i+1) = R \; width(i) \)
    !!
    !!```
    !!     |  ...  |------(i)------|------(i+1)------|  ...  |
    !!    xmin      <-  width(i) -> <- width(i+1)  ->       xmax
    !!```
    !!
      class(grid1), intent(inout) :: self
        !! Object.
      real(dp), intent(in) :: xmin
        !! Lower boundary of grid domain.
      real(dp), intent(in) :: xmax
        !! Upper boundary of grid domain.
      real(dp), intent(in) :: ratio
        !! Constant ratio \(R\) of geometric grid (R>0).
      integer, intent(in) :: ncells
        !! Number of grid cells.
      character(*), intent(in), optional :: name
        !! Grid name (default="").
      type(status_type), intent(out), optional :: status
        !! Returned status: `status%code` is `hrweno_ok` on success, `hrweno_invalid_argument`
        !! if an input is invalid or if the cells cannot be represented in double precision,
        !! e.g. zero width (the grid is then left unchanged). If absent, an error stops the
        !! program.

      real(dp) :: xedges(0:ncells), s(0:ncells), q, w
      integer :: i

      call status_reset(status)

      if (.not. (ieee_is_finite(xmin) .and. ieee_is_finite(xmax) .and. ieee_is_finite(ratio))) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%geometric", &
                           "Invalid input 'xmin', 'xmax', 'ratio': not finite.", status)
         return
      end if

      ! Check input
      if (xmax <= xmin) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%geometric", &
                           "Invalid input 'xmin', 'xmax'. Valid range: xmax > xmin.", status)
         return
      end if
      if (ratio <= 0.0_dp) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%geometric", &
                           "Invalid input 'ratio'. Valid range: ratio > 0.", status)
         return
      end if
      if (ncells < 1) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%geometric", &
                           "Invalid input 'ncells'. Valid range: ncells >= 1.", status)
         return
      end if

      ! Compute mesh
      ! The edges are built from the cumulative sum of the relative cell widths, which is
      ! well-behaved for ratio = 1 and ratio close to 1 (no 0/0 or cancellation). For
      ! ratio > 1 the grid is computed for 1/ratio and mirrored, so that no width exceeds 1
      ! and nothing overflows.
      q = min(ratio, 1.0_dp/ratio)
      s(0) = 0.0_dp
      w = 1.0_dp
      do i = 1, ncells
         s(i) = s(i - 1) + w
         w = w*q
      end do

      if (ratio <= 1.0_dp) then
         do i = 1, ncells - 1
            xedges(i) = xmin + (xmax - xmin)*(s(i)/s(ncells))
         end do
      else
         do i = 1, ncells - 1
            xedges(i) = xmax - (xmax - xmin)*(s(ncells - i)/s(ncells))
         end do
      end if
      xedges(0) = xmin
      xedges(ncells) = xmax

      call self%compute(xedges, "geometric", name, status)

   end subroutine grid1_geometric

   pure subroutine grid1_compute(self, xedges, spacing, name, status)
   !! Auxiliary procedure to compute/assign grid components. If the edges are not finite and
   !! strictly increasing, an error is reported and the grid is left unchanged.
      class(grid1), intent(inout) :: self
        !! Object.
      real(dp), intent(in) :: xedges(0:)
        !! Grid edges.
      character(*), intent(in) :: spacing
        !! Spacing type of the grid.
      character(*), intent(in), optional :: name
        !! Grid name (default="").
      type(status_type), intent(inout), optional :: status
        !! Status.

      logical :: valid

      ! Valid inputs can still give invalid edges, due to overflow or limited precision
      valid = all(ieee_is_finite(xedges))
      if (valid) valid = all(xedges(1:) > xedges(:ubound(xedges, 1) - 1))
      if (.not. valid) then
         call status_raise(hrweno_invalid_argument, "hrweno_grids::grid1%"//spacing, &
                           "Cell edges not finite or not strictly increasing: domain too "// &
                           "large or cells too small for double precision.", status)
         return
      end if

      ! Map values to grid object
      self%spacing = spacing
      self%ncells = ubound(xedges, 1)
      self%edges = xedges
      self%left = self%edges(0:self%ncells - 1)
      self%right = self%edges(1:self%ncells)
      self%center = (self%left + self%right)/2
      self%width = self%right - self%left
      if (present(name)) then
         self%name = name
      else
         self%name = ""
      end if

   end subroutine grid1_compute

end module hrweno_grids
