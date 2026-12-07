program moist
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  integer, parameter :: wp = real64
  real(wp), parameter :: cp = 1004.0_wp, rd = 287.0_wp, rv = 461.5_wp, lv = 2.5e6_wp, eps = 0.622_wp, p0 = 1.0e5_wp
  real(wp) :: t, p, qv, qc, th, qs, pi_, dp, tode, pode, qt0, qt1, kappa, tmax, thl0, thl1
  integer :: n, i
  kappa = rd/cp
  ! start: saturated parcel at 900 hPa, T=290 K, no liquid; lift to 500 hPa
  p = 90000.0_wp; t = 290.0_wp; qv = qsat(t, p); qc = 0
  tode = t; pode = p
  pi_ = (p/p0)**kappa; th = t/pi_
  thl0 = th - lv/(cp*pi_)*qc; qt0 = qv + qc
  n = 4000; dp = -(90000.0_wp - 50000.0_wp)/n
  tmax = 0
  do i = 1, n
    ! dry lift step (theta, qv, qc conserved), then saturation adjustment at new p
    p = p + dp; pi_ = (p/p0)**kappa; t = th*pi_
    call adjust(t, p, qv, qc, th)
    ! ODE reference (pseudo-adiabat, Clausius-Clapeyron derivative), RK4 in p, using r_s from the same formula
    call rk4(tode, pode, dp)
    pode = pode + dp
    tmax = max(tmax, abs(t - tode))
  end do
  pi_ = (p/p0)**kappa
  thl1 = th - lv/(cp*pi_)*qc; qt1 = qv + qc
  print '(a,f8.3,a,f8.3,a,f8.3)', 'p=500hPa: T(adjust) = ', t, '  T(ODE) = ', tode, '   max |dT| along path = ', tmax
  print '(a,es10.2,a,es10.2)', 'qt drift  = ', qt1 - qt0, '   liquid water at top (kg/kg) = ', qc
contains
  pure function esat(tk) result(e)
    real(wp), intent(in) :: tk; real(wp) :: e, tc
    tc = tk - 273.15_wp
    e = 611.2_wp*exp(17.67_wp*tc/(tc + 243.5_wp))
  end function
  pure function qsat(tk, pp) result(q)
    real(wp), intent(in) :: tk, pp; real(wp) :: q
    q = eps*esat(tk)/(pp - esat(tk))      ! mixing ratio r_s
  end function
  subroutine adjust(t, p, qv, qc, th)
    real(wp), intent(inout) :: t, qv, qc, th
    real(wp), intent(in) :: p
    real(wp) :: qs, dqs, dl, tc, pi_
    integer :: k
    pi_ = (p/p0)**kappa
    do k = 1, 4
      tc = t - 273.15_wp
      qs = qsat(t, p)
      dqs = qs*17.67_wp*243.5_wp/(tc + 243.5_wp)**2
      dl = (qv - qs)/(1 + lv/cp*dqs)
      dl = max(dl, -qc)
      qv = qv - dl; qc = qc + dl
      t = t + lv/cp*dl
    end do
    th = t/pi_
  end subroutine
  subroutine rk4(tt, pp, dpp)
    real(wp), intent(inout) :: tt
    real(wp), intent(in) :: pp, dpp
    real(wp) :: k1, k2, k3, k4
    k1 = f(tt, pp); k2 = f(tt + 0.5_wp*dpp*k1, pp + 0.5_wp*dpp); k3 = f(tt + 0.5_wp*dpp*k2, pp + 0.5_wp*dpp); k4 = f(tt + dpp*k3, pp + dpp)
    tt = tt + dpp*(k1 + 2*k2 + 2*k3 + k4)/6
  end subroutine
  pure function f(tt, pp) result(dtdp)
    real(wp), intent(in) :: tt, pp; real(wp) :: dtdp, rs
    rs = qsat(tt, pp)
    dtdp = (rd*tt + lv*rs)/(pp*(cp + lv*lv*rs/(rv*tt*tt)))
  end function
end program
