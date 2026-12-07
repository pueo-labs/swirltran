! Per-step growth of the position variance of a linearly interpolated (semi-Lagrangian) shift: exact value alpha(1-alpha)h^2.
program variance
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  integer, parameter :: wp = real64, n = 400
  real(wp) :: q(n), qn(n), alphas(4), m0, m1, var0, var1, h, a, xs, f
  integer :: k, i, i0, ia, nstep, it
  alphas = [0.1_wp, 0.25_wp, 0.5_wp, 0.8_wp]
  h = 1.0_wp
  do k = 1, 4
    a = alphas(k) + 3          ! displacement of 3 + alpha cells per step
    do i = 1, n
      q(i) = exp(-0.5_wp*((i - 100.0_wp)/6.0_wp)**2)
    end do
    nstep = 20
    call moments(q, m0, m1, var0)
    do it = 1, nstep
      do i = 1, n
        xs = i - a; i0 = floor(xs); f = xs - i0
        if (i0 >= 1 .and. i0 + 1 <= n) then
          qn(i) = (1 - f)*q(i0) + f*q(i0 + 1)
        else
          qn(i) = 0
        end if
      end do
      q = qn
    end do
    call moments(q, m0, m1, var1)
    print '(a,f5.2,a,es12.5,a,es12.5)', 'alpha=', alphas(k), '  variance growth per step = ', (var1 - var0)/nstep, '   alpha(1-alpha) = ', alphas(k)*(1 - alphas(k))
  end do
contains
  subroutine moments(q, m0, m1, var)
    real(wp), intent(in) :: q(:)
    real(wp), intent(out) :: m0, m1, var
    integer :: i
    m0 = sum(q); m1 = 0; var = 0
    do i = 1, size(q); m1 = m1 + i*q(i); end do
    m1 = m1/m0
    do i = 1, size(q); var = var + (i - m1)**2*q(i); end do
    var = var/m0
  end subroutine
end program
