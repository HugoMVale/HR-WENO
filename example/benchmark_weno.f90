program benchmark_weno
!!   This program measures the time required by `weno%reconstruct`, for all orders, uniform and
!! non-uniform grids, and several grid sizes. It is meant to check the effect of changes to the
!! library on its performance:
!!```
!!   fpm run --example benchmark_weno --profile release
!!```
!!   The result is the time per cell. To reduce the influence of other processes, it is the
!! minimum of several measurements. Timings are only comparable on the same computer, with the
!! same compiler and options.

   use iso_fortran_env, only: dp => real64, int64, stdout => output_unit
   use hrweno_weno, only: weno
   use hrweno_grids, only: grid1
   implicit none

   integer, parameter :: ncells(3) = [20, 250, 2000]
      !! Grid sizes.
   integer, parameter :: cells_per_sample = 2*10**6
      !! Approximate number of cells reconstructed in each measurement.
   integer, parameter :: nsamples = 7
      !! Number of measurements.

   type(grid1) :: gx
   type(weno) :: w
   real(dp) :: time_uniform, time_nonuniform, checksum
   integer :: i, k, nc

   checksum = 0.0_dp
   write (stdout, '(1x, a)') "Time per cell (ns)"
   write (stdout, '(1x, a4, a8, 2(a14))') "k", "ncells", "uniform", "non-uniform"

   do k = 1, 3
      do i = 1, size(ncells)
         nc = ncells(i)

         w = weno(nc, k)
         call measure(w, time_uniform, checksum)

         call gx%geometric(xmin=0.0_dp, xmax=1.0_dp, ratio=1.0_dp + 1.0_dp/nc, ncells=nc)
         w = weno(nc, k, xedges=gx%edges)
         call measure(w, time_nonuniform, checksum)

         write (stdout, '(1x, i4, i8, 2(f14.2))') k, nc, time_uniform, time_nonuniform
      end do
   end do

   ! The results must be used, otherwise the compiler could skip the calculations
   write (stdout, '(1x, a, es24.16)') "Checksum:", checksum

contains

   subroutine measure(w, time_cell, checksum)
   !! Measure the time per cell, for data with a smooth part and a discontinuity.
      type(weno), intent(in) :: w
         !! WENO object.
      real(dp), intent(out) :: time_cell
         !! Time per cell (ns).
      real(dp), intent(inout) :: checksum
         !! Sum of some results.

      real(dp), dimension(w%get_ncells()) :: v, vl, vr
      integer(int64) :: tstart, tend, rate
      integer :: i, isample, n, ncalls

      n = w%get_ncells()
      ncalls = max(1, cells_per_sample/n)
      v = [(sin(9.0_dp*i/n) + merge(1.0_dp, 0.0_dp, i > n/2), i=1, n)]

      time_cell = huge(1.0_dp)
      do isample = 1, nsamples
         call system_clock(tstart, rate)
         do i = 1, ncalls
            ! Change the data, so that the calls are not identical
            v(1) = real(i, dp)/ncalls
            call w%reconstruct(v, vl, vr)
            checksum = checksum + vl(1) + vr(n)
         end do
         call system_clock(tend)
         time_cell = min(time_cell, 1e9_dp*real(tend - tstart, dp)/real(rate, dp)/ncalls/n)
      end do

   end subroutine measure

end program benchmark_weno
