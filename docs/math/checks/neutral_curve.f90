program rb
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  integer, parameter :: wp = real64
  real(wp), parameter :: pi = 3.14159265358979323846_wp
  real(wp) :: a, ra, best, abest, pr, k2, sig
  integer :: i
  character(len=10) :: lbl
  best = huge(1.0_wp)
  do i = 1, 400000
    a = 0.5_wp + 4.0_wp*i/400000
    ra = (pi*pi + a*a)**3/(a*a)
    if (ra < best) then; best = ra; abest = a; end if
  end do
  print '(a,f10.4,a,f9.5,a,f9.5,a,f10.4)', 'free-slip neutral curve min: Ra = ', best, ' at a = ', abest, ' (pi/sqrt2 = ', pi/sqrt(2.0_wp), ')  27pi^4/4 = ', 27*pi**4/4
  pr = 0.7_wp; a = pi/sqrt(2.0_wp); k2 = pi*pi + a*a
  do i = 1, 3
    ra = 0.8_wp*best + 0.1_wp*i*best
    sig = (-(1+pr)*k2 + sqrt((1-pr)**2*k2*k2 + 4*pr*ra*a*a/k2))/2
    if (abs(sig) <= 1.0e-6_wp) then
      lbl = ' (neutral)'
    else if (sig < 0.0_wp) then
      lbl = '  (decays)'
    else
      lbl = '  (grows) '
    end if
    print '(a,f8.1,a,f10.5,a)', 'Ra = ', ra, ':  growth rate sigma (units kappa/d^2) = ', sig, lbl
  end do
end program
