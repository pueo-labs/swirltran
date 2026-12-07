module oklab_m
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  integer, parameter :: wp = real64
contains
  pure elemental function cbrt(x) result(y)    ! hand-written: seed + 3 Newton steps, sign-safe
    real(wp), intent(in) :: x
    real(wp) :: y, ax
    integer :: i
    if (x == 0.0_wp) then; y = 0.0_wp; return; end if
    ax = abs(x)
    y = exp(log(ax)/3.0_wp)         ! seed (could be an exponent trick)
    do i = 1, 3; y = y - (y*y*y - ax)/(3.0_wp*y*y); end do
    y = sign(y, x)
  end function
  pure function lin2lab(c) result(lab)
    real(wp), intent(in) :: c(3); real(wp) :: lab(3), l, m, s
    l = cbrt(0.4122214708_wp*c(1) + 0.5363325363_wp*c(2) + 0.0514459929_wp*c(3))
    m = cbrt(0.2119034982_wp*c(1) + 0.6806995451_wp*c(2) + 0.1073969566_wp*c(3))
    s = cbrt(0.0883024619_wp*c(1) + 0.2817188376_wp*c(2) + 0.6299787005_wp*c(3))
    lab = [0.2104542553_wp*l + 0.7936177850_wp*m - 0.0040720468_wp*s, &
           1.9779984951_wp*l - 2.4285922050_wp*m + 0.4505937099_wp*s, &
           0.0259040371_wp*l + 0.7827717662_wp*m - 0.8086757660_wp*s]
  end function
  pure function lab2lin(lab) result(c)
    real(wp), intent(in) :: lab(3); real(wp) :: c(3), l, m, s
    l = (lab(1) + 0.3963377774_wp*lab(2) + 0.2158037573_wp*lab(3))**3
    m = (lab(1) - 0.1055613458_wp*lab(2) - 0.0638541728_wp*lab(3))**3
    s = (lab(1) - 0.0894841775_wp*lab(2) - 1.2914855480_wp*lab(3))**3
    c = [ 4.0767416621_wp*l - 3.3077115913_wp*m + 0.2309699292_wp*s, &
         -1.2684380046_wp*l + 2.6097574011_wp*m - 0.3413193965_wp*s, &
         -0.0041960863_wp*l - 0.7034186147_wp*m + 1.7076147010_wp*s]
  end function
end module
program t
  use oklab_m
  implicit none
  real(wp), parameter :: pi = 3.14159265358979323846_wp
  real(wp) :: c(3), lab(3), back(3), mx
  integer :: i, k
  real(wp) :: cols(3,4)
  character(8) :: nm(4)
  cols = reshape([1,1,1, 1,0,0, 0,1,0, 0,0,1], [3,4]); nm = ['white   ','red     ','green   ','blue    ']
  do k = 1, 4
    lab = lin2lab(cols(:,k)); back = lab2lin(lab)
    print '(a8,3f10.5,a,f9.3,a,f9.5)', nm(k), lab, '  C,h(deg)=', hypot(lab(2),lab(3)), ' ', atan2(lab(3),lab(2))*180/pi
    print '(a,3es10.2)', '   roundtrip err', back - cols(:,k)
  end do
  ! cbrt check against ** and negative
  mx = 0
  do i = 1, 100000
    c(1) = real(i,wp)*1e-5_wp
    mx = max(mx, abs(cbrt(c(1)) - c(1)**(1.0_wp/3.0_wp)))
  end do
  print '(a,es10.2)', 'cbrt max diff vs **(1/3):', mx
  print '(a,es10.2)', 'cbrt(-8)+2 =', cbrt(-8.0_wp) + 2.0_wp
end program
