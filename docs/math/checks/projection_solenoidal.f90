! Gradient removal and invariance of discrete-solenoidal fields under the exact projection (real64).
program solen
  use pm
  implicit none
  integer, parameter :: nx = 48, ny = 32
  real(wp) :: h, p(nx,ny), q(nx,ny), psi(0:nx,0:ny), u(0:nx,ny), v(nx,0:ny), pu(0:nx,ny), pv(nx,0:ny)
  real(wp) :: du(nx,ny), nrm0, e1, e2
  integer :: i, j
  h = 1.0_wp/ny
  ! (1) w = G q for random q: P w should vanish
  call random_number(q)
  u = 0; v = 0
  do j = 1, ny; do i = 1, nx-1; u(i,j) = (q(i+1,j) - q(i,j))/h; end do; end do
  do j = 1, ny-1; do i = 1, nx; v(i,j) = (q(i,j+1) - q(i,j))/h; end do; end do
  nrm0 = max(maxval(abs(u)), maxval(abs(v)))
  call project(u, v, h, pu, pv)
  print '(a,es10.2)', '[grad]  max|P G q| / max|G q|          = ', max(maxval(abs(pu)), maxval(abs(pv)))/nrm0
  ! (2) w = curl of corner streamfunction with psi = 0 on the boundary: div w = 0 and P w = w
  call random_number(psi)
  psi(0,:) = 0; psi(nx,:) = 0; psi(:,0) = 0; psi(:,ny) = 0
  u = 0; v = 0
  do j = 1, ny; do i = 1, nx-1; u(i,j) = (psi(i,j) - psi(i,j-1))/h; end do; end do
  do j = 1, ny-1; do i = 1, nx; v(i,j) = -(psi(i,j) - psi(i-1,j))/h; end do; end do
  ! wall faces: u(0,j), u(nx,j) and v(i,0), v(i,ny) are 0 (psi=0 on the boundary gives exactly 0 there)
  do j = 1, ny; u(0,j) = (psi(0,j) - psi(0,j-1))/h; u(nx,j) = (psi(nx,j) - psi(nx,j-1))/h; end do
  do i = 1, nx; v(i,0) = -(psi(i,0) - psi(i-1,0))/h; v(i,ny) = -(psi(i,ny) - psi(i-1,ny))/h; end do
  do j = 1, ny; do i = 1, nx; du(i,j) = ((u(i,j) - u(i-1,j)) + (v(i,j) - v(i,j-1)))/h; end do; end do
  nrm0 = max(maxval(abs(u)), maxval(abs(v)))
  call project(u, v, h, pu, pv)
  e1 = maxval(abs(du))*h/nrm0
  e2 = max(maxval(abs(pu - u)), maxval(abs(pv - v)))/nrm0
  print '(a,es10.2)', '[curl]  h max|div w| / max|w|           = ', e1
  print '(a,es10.2)', '[curl]  max|P w - w| / max|w|           = ', e2
contains
  subroutine project(u, v, h, pu, pv)
    real(wp), intent(in) :: u(0:,:), v(:,0:), h
    real(wp), intent(out) :: pu(0:,:), pv(:,0:)
    integer :: nx, ny, i, j
    real(wp), allocatable :: d(:,:), p(:,:)
    nx = size(u,1) - 1; ny = size(u,2)
    allocate(d(nx,ny), p(nx,ny))
    do j = 1, ny; do i = 1, nx; d(i,j) = ((u(i,j) - u(i-1,j)) + (v(i,j) - v(i,j-1)))/h; end do; end do
    d = d - sum(d)/size(d)
    call solve_dct_matmul(d, h, p)
    pu = u; pv = v
    do j = 1, ny; do i = 1, nx-1; pu(i,j) = u(i,j) - (p(i+1,j) - p(i,j))/h; end do; end do
    do j = 1, ny-1; do i = 1, nx; pv(i,j) = v(i,j) - (p(i,j+1) - p(i,j))/h; end do; end do
  end subroutine
end program
