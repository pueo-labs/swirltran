program mass
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  integer, parameter :: wp = real64, n = 33
  real(wp) :: q(n,n), qn(n,n), a, fx, fy, xs, ys, tot
  integer :: i, j, i0, j0, i1, j1
  real(wp), parameter :: pi = 3.14159265358979323846_wp
  ! (1) uniform diagonal shift of 1/sqrt(2) cells, periodic gather, unit delta at the centre
  q = 0; q(17,17) = 1
  a = 1.0_wp/sqrt(2.0_wp)
  do j = 1, n; do i = 1, n
    xs = i - a; ys = j - a
    i0 = floor(xs); j0 = floor(ys); fx = xs - i0; fy = ys - j0
    i1 = modulo(i0, n) + 1; j1 = modulo(j0, n) + 1; i0 = modulo(i0-1, n) + 1; j0 = modulo(j0-1, n) + 1
    qn(i,j) = (1-fx)*(1-fy)*q(i0,j0) + fx*(1-fy)*q(i1,j0) + (1-fx)*fy*q(i0,j1) + fx*fy*q(i1,j1)
  end do; end do
  tot = sum(qn)
  print '(a,f12.9,a,f10.6)', 'uniform shift, total after one step (gather, bilinear): ', tot, '   centre-cell weight ', qn(17,17)
  print '(a,4f9.5)', 'weights (17,17) (18,17) (17,18) (18,18): ', qn(17,17), qn(18,17), qn(17,18), qn(18,18)
end program
