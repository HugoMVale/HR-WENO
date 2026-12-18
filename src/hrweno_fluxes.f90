module hrweno_fluxes
!!   This module contains basic flux schemes for *scalar* problems. They are mostly intended
!! to help test the other modules. The WENO schemes themselves are applicable to scalar and
!! multiple component problems.
!!   Source: ICASE 97-65 by Shu, 1997.
   
   use hrweno_kinds, only: dp
   implicit none
   private

   public :: lax_friedrichs, godunov

   abstract interface
      pure function flux(u, x, t)
         import :: dp
         real(dp) :: flux
         real(dp), intent(in) :: u, x(:), t
      end function
   end interface

contains

   pure real(dp) function lax_friedrichs(f, vm, vp, x, t, alpha) result(res)
   !!   Monotone Lax-Friedrichs flux. It is more dissipative than the Godunov method, but
   !! computationally less demanding.
   !!   Source: Equation 2.72, page 21.
   !!
   !! @note
   !!   Although it might be useful, this procedure cannot be defined as *elemental*,
   !! because it has a dummy procedure as argument.
      procedure(flux) :: f
        !! Flux function, \( f(v, x, t) \).
      real(dp), intent(in) :: vm
        !! Left (minus) reconstruction, \( v_{i+1/2}^- \).
      real(dp), intent(in) :: vp
        !! Right (plus) reconstruction, \( v_{i+1/2}^+ = v_{(i+1)-1/2}^- \).
      real(dp), intent(in) :: x(:)
        !! \(x\) at flux interface, \( x_{i+1/2} \).
      real(dp), intent(in) :: t
        !! Time, \( t \).
      real(dp), intent(in) :: alpha
        !! \( \max(|f'(v)|) \) in the domain on the problem.

      res = (f(vm, x, t) + f(vp, x, t) - alpha*(vp - vm))/2

   end function lax_friedrichs

   pure real(dp) function godunov(f, vm, vp, x, t, vcrit) result(res)
   !!   Monotone Godunov flux. It is less dissipative than the Lax-Friedrichs method, but
   !! computationally more demanding because of the if constructs.
   !!   The flux is the minimum (if \( v^- \le v^+ \)) or the maximum (otherwise) of \( f \)
   !! over the interval between \( v^- \) and \( v^+ \). The extreme values of \( f \) occur
   !! at the end points or at the stationary points of \( f \) inside the interval. If \( f \)
   !! has such points, they *must* be given in `vcrit`; otherwise the flux is wrong in the
   !! neighbourhood of sonic points (e.g., \( v = 0 \) for Burgers).
   !!   Source: Equation 2.70, page 21.
   !!
   !! @note
   !!   See note about *elemental* in 'lax_friedrichs'.
      procedure(flux) :: f
        !! Flux function, \( f(v, x, t) \).
      real(dp), intent(in) :: vm
        !! Left (minus) reconstruction, \( v_{i+1/2}^- \).
      real(dp), intent(in) :: vp
        !! Right (plus) reconstruction, \( v_{i+1/2}^+ = v_{(i+1)-1/2}^- \).
      real(dp), intent(in) :: x(:)
        !! \(x\) at flux interface, \( x_{i+1/2} \).
      real(dp), intent(in) :: t
        !! Time, \( t \).
      real(dp), intent(in), optional :: vcrit(:)
        !! Values of \(v\) where \( f'(v) = 0 \) (stationary points of \( f \)), e.g.,
        !! `[0.0_dp]` for Burgers. If absent, \( f \) is assumed to be monotone between
        !! \( v^- \) and \( v^+ \).

      real(dp) :: fm, fp, fc, lo, hi
      integer :: j

      fm = f(vm, x, t)
      fp = f(vp, x, t)

      if (vm <= vp) then
         res = min(fm, fp)
      else
         res = max(fm, fp)
      end if

      ! Stationary points strictly inside the interval can hold the extreme value
      if (present(vcrit)) then
         lo = min(vm, vp)
         hi = max(vm, vp)
         do j = 1, size(vcrit)
            if (vcrit(j) > lo .and. vcrit(j) < hi) then
               fc = f(vcrit(j), x, t)
               if (vm <= vp) then
                  res = min(res, fc)
               else
                  res = max(res, fc)
               end if
            end if
         end do
      end if

   end function godunov

end module hrweno_fluxes
