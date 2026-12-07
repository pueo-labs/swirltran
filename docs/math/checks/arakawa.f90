program arakawa
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  integer, parameter :: wp = real64
  real(wp), parameter :: pi = 3.14159265358979323846_wp
  integer :: n, k
  real(wp), allocatable :: psi(:,:), zeta(:,:), jpp(:,:), jpx(:,:), jxp(:,:), ja(:,:)
  real(wp) :: h, x, y, err, ex(3)
  integer :: i, j
  ! 1) conservation with random periodic fields
  n = 64; h = 1.0_wp
  allocate(psi(n,n), zeta(n,n), jpp(n,n), jpx(n,n), jxp(n,n), ja(n,n))
  call random_number(psi); call random_number(zeta)
  call jacs(psi, zeta, h, jpp, jpx, jxp)
  ja = (jpp + jpx + jxp)/3
  print '(a)', 'sums of  J, psi*J, zeta*J  (relative to sum|J|, |psi J|, |zeta J|)'
  call rep('J++ ', jpp); call rep('J+x ', jpx); call rep('Jx+ ', jxp); call rep('J_A ', ja)
  ! 2) order of accuracy on smooth fields: psi = sin(x)cos(2y)+0.3cos(x+y), zeta = cos(x-y)+sin(2x)sin(y)
  print '(a)', 'order check (max error of J_A vs analytic, periodic [0,2pi]^2)'
  ex = 0
  do k = 1, 4
    n = 16*2**(k-1); h = 2*pi/n
    deallocate(psi, zeta, jpp, jpx, jxp, ja); allocate(psi(n,n), zeta(n,n), jpp(n,n), jpx(n,n), jxp(n,n), ja(n,n))
    do j = 1, n; do i = 1, n
      x = (i-0.5_wp)*h; y = (j-0.5_wp)*h
      psi(i,j) = sin(x)*cos(2*y) + 0.3_wp*cos(x+y)
      zeta(i,j) = cos(x-y) + sin(2*x)*sin(y)
    end do; end do
    call jacs(psi, zeta, h, jpp, jpx, jxp); ja = (jpp + jpx + jxp)/3
    err = 0
    do j = 1, n; do i = 1, n
      x = (i-0.5_wp)*h; y = (j-0.5_wp)*h
      err = max(err, abs(ja(i,j) - exact(x,y)))
    end do; end do
    print '(a,i4,a,es10.3,a,f6.2)', 'n=', n, ' max err ', err, '  observed order ', merge(log(ex(1)/err)/log(2.0_wp), 0.0_wp, k > 1)
    ex(1) = err
  end do
contains
  function exact(x, y) result(jv)
    real(wp), intent(in) :: x, y; real(wp) :: jv, px, py, zx, zy
    px = cos(x)*cos(2*y) - 0.3_wp*sin(x+y)
    py = -2*sin(x)*sin(2*y) - 0.3_wp*sin(x+y)
    zx = -sin(x-y) + 2*cos(2*x)*sin(y)
    zy =  sin(x-y) + sin(2*x)*cos(y)
    jv = px*zy - py*zx
  end function
  subroutine rep(nm, jj)
    character(*), intent(in) :: nm; real(wp), intent(in) :: jj(:,:)
    print '(a,3es11.2)', nm, sum(jj)/sum(abs(jj)), sum(psi*jj)/sum(abs(psi*jj)), sum(zeta*jj)/sum(abs(zeta*jj))
  end subroutine
  subroutine jacs(p, z, hh, jpp, jpx, jxp)
    real(wp), intent(in) :: p(:,:), z(:,:), hh
    real(wp), intent(out) :: jpp(:,:), jpx(:,:), jxp(:,:)
    integer :: nn, ii, jj, ie, iw, jn, js
    nn = size(p,1)
    do jj = 1, nn; do ii = 1, nn
      ie = mod(ii, nn) + 1; iw = mod(ii-2+nn, nn) + 1; jn = mod(jj, nn) + 1; js = mod(jj-2+nn, nn) + 1
      jpp(ii,jj) = ((p(ie,jj) - p(iw,jj))*(z(ii,jn) - z(ii,js)) - (p(ii,jn) - p(ii,js))*(z(ie,jj) - z(iw,jj)))/(4*hh*hh)
      jpx(ii,jj) = (p(ie,jj)*(z(ie,jn) - z(ie,js)) - p(iw,jj)*(z(iw,jn) - z(iw,js)) &
                  - p(ii,jn)*(z(ie,jn) - z(iw,jn)) + p(ii,js)*(z(ie,js) - z(iw,js)))/(4*hh*hh)
      jxp(ii,jj) = (z(ii,jn)*(p(ie,jn) - p(iw,jn)) - z(ii,js)*(p(ie,js) - p(iw,js)) &
                  - z(ie,jj)*(p(ie,jn) - p(ie,js)) + z(iw,jj)*(p(iw,jn) - p(iw,js)))/(4*hh*hh)
    end do; end do
  end subroutine
end program
