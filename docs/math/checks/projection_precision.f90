program projection_precision
  use pm
  implicit none
  integer, parameter :: nx = 160, ny = 96
  real(wp) :: u(0:nx,ny), v(nx,0:ny), d(nx,ny), p(nx,ny), h, dt, dv(nx,ny), um
  integer :: i, j
  real(wp) :: a(0:nx,ny), b(nx,0:ny)
  h = 1.0_wp/ny; dt = 0.05_wp
  call random_number(a); call random_number(b)
  u = a - 0.5_wp; v = b - 0.5_wp
  u(0,:) = 0; u(nx,:) = 0; v(:,0) = 0; v(:,ny) = 0          ! closed box
  um = max(maxval(abs(u)), maxval(abs(v)))
  do j = 1, ny; do i = 1, nx
    d(i,j) = ((u(i,j) - u(i-1,j)) + (v(i,j) - v(i,j-1)))/h
  end do; end do
  print '(a,es10.2)', 'max|div| before = ', maxval(abs(d))
  d = d/dt; d = d - sum(d)/size(d)          ! rhs of  Lh p = div/dt, mean removed
  call solve_dct_matmul(d, h, p)
  do j = 1, ny; do i = 1, nx-1; u(i,j) = u(i,j) - dt*(p(i+1,j) - p(i,j))/h; end do; end do
  do j = 1, ny-1; do i = 1, nx; v(i,j) = v(i,j) - dt*(p(i,j+1) - p(i,j))/h; end do; end do
  do j = 1, ny; do i = 1, nx
    dv(i,j) = ((u(i,j) - u(i-1,j)) + (v(i,j) - v(i,j-1)))/h
  end do; end do
  print '(a,es10.2,a,es10.2)', 'max|div| after 1 pass = ', maxval(abs(dv)), '   relative to |u|max/h: ', maxval(abs(dv))/(um/h)
  ! one refinement pass: project the remaining divergence again
  d = dv/dt; d = d - sum(d)/size(d)
  call solve_dct_matmul(d, h, p)
  do j = 1, ny; do i = 1, nx-1; u(i,j) = u(i,j) - dt*(p(i+1,j) - p(i,j))/h; end do; end do
  do j = 1, ny-1; do i = 1, nx; v(i,j) = v(i,j) - dt*(p(i,j+1) - p(i,j))/h; end do; end do
  do j = 1, ny; do i = 1, nx
    dv(i,j) = ((u(i,j) - u(i-1,j)) + (v(i,j) - v(i,j-1)))/h
  end do; end do
  print '(a,es10.2,a,es10.2)', 'max|div| after 2 passes = ', maxval(abs(dv)), '   relative: ', maxval(abs(dv))/(um/h)
  print '(a,i0)', 'kind bytes = ', storage_size(h)/8
end program projection_precision
