! Poisson tools: Neumann five-point operator, weighted Jacobi, red-black SOR, V-cycle multigrid,
! own radix-2 FFT, DCT-II by the Makhoul reordering, exact solves (FFT form and matmul form).
module pm
  use pm_prec, only: wp, wb
  implicit none
  real(wp), parameter :: pi = 3.14159265358979323846_wp
  real(wb), parameter :: pib = 3.14159265358979323846_wb
contains
  ! ---------- operator: Lh p = sum_nbr (p_nbr - p)/h^2, Neumann (missing neighbour = no flux)
  subroutine lap(p, h, r)
    real(wp), intent(in) :: p(:,:), h
    real(wp), intent(out) :: r(:,:)
    integer :: i, j, nx, ny
    real(wp) :: s
    nx = size(p,1); ny = size(p,2)
    do j = 1, ny; do i = 1, nx
      s = 0
      if (i > 1)  s = s + p(i-1,j) - p(i,j)
      if (i < nx) s = s + p(i+1,j) - p(i,j)
      if (j > 1)  s = s + p(i,j-1) - p(i,j)
      if (j < ny) s = s + p(i,j+1) - p(i,j)
      r(i,j) = s/(h*h)
    end do; end do
  end subroutine
  function nrm(a) result(v)
    real(wp), intent(in) :: a(:,:); real(wp) :: v
    v = sqrt(sum(a*a))
  end function
  subroutine jacobi(p, d, h, w)           ! weighted Jacobi sweep
    real(wp), intent(inout) :: p(:,:); real(wp), intent(in) :: d(:,:), h, w
    real(wp), allocatable :: q(:,:)
    integer :: i, j, nx, ny, nn
    real(wp) :: s
    nx = size(p,1); ny = size(p,2); allocate(q, source=p)
    do j = 1, ny; do i = 1, nx
      s = 0; nn = 0
      if (i > 1)  then; s = s + p(i-1,j); nn = nn + 1; end if
      if (i < nx) then; s = s + p(i+1,j); nn = nn + 1; end if
      if (j > 1)  then; s = s + p(i,j-1); nn = nn + 1; end if
      if (j < ny) then; s = s + p(i,j+1); nn = nn + 1; end if
      q(i,j) = (1-w)*p(i,j) + w*(s - h*h*d(i,j))/nn
    end do; end do
    p = q
  end subroutine
  subroutine rbsor(p, d, h, w)           ! one red-black SOR sweep (both colours)
    real(wp), intent(inout) :: p(:,:); real(wp), intent(in) :: d(:,:), h, w
    integer :: i, j, nx, ny, nn, c
    real(wp) :: s
    nx = size(p,1); ny = size(p,2)
    do c = 0, 1
      do j = 1, ny; do i = 1, nx
        if (mod(i+j,2) /= c) cycle
        s = 0; nn = 0
        if (i > 1)  then; s = s + p(i-1,j); nn = nn + 1; end if
        if (i < nx) then; s = s + p(i+1,j); nn = nn + 1; end if
        if (j > 1)  then; s = s + p(i,j-1); nn = nn + 1; end if
        if (j < ny) then; s = s + p(i,j+1); nn = nn + 1; end if
        p(i,j) = (1-w)*p(i,j) + w*(s - h*h*d(i,j))/nn
      end do; end do
    end do
  end subroutine
  ! ---------- multigrid (cell-centred, Neumann): avg restriction, bilinear prolongation, RB-GS smoother
  recursive subroutine vcycle(p, d, h, n1, n2)
    real(wp), intent(inout) :: p(:,:); real(wp), intent(in) :: d(:,:), h
    integer, intent(in) :: n1, n2
    real(wp), allocatable :: r(:,:), rc(:,:), ec(:,:), e(:,:)
    integer :: nx, ny, k, i, j, ic, jc
    nx = size(p,1); ny = size(p,2)
    if (mod(nx,2) /= 0 .or. mod(ny,2) /= 0 .or. nx <= 4 .or. ny <= 4) then
      do k = 1, 60; call rbsor(p, d, h, 1.0_wp); end do
      p = p - sum(p)/size(p)
      return
    end if
    do k = 1, n1; call rbsor(p, d, h, 1.0_wp); end do
    allocate(r(nx,ny), rc(nx/2,ny/2), ec(nx/2,ny/2), e(nx,ny))
    call lap(p, h, r); r = d - r
    do jc = 1, ny/2; do ic = 1, nx/2
      rc(ic,jc) = 0.25_wp*(r(2*ic-1,2*jc-1) + r(2*ic,2*jc-1) + r(2*ic-1,2*jc) + r(2*ic,2*jc))
    end do; end do
    ec = 0
    call vcycle(ec, rc, 2*h, n1, n2)
    call prolong(ec, e)
    p = p + e
    do k = 1, n2; call rbsor(p, d, h, 1.0_wp); end do
  end subroutine
  subroutine prolong(ec, e)              ! bilinear, cell-centred, edge replication
    real(wp), intent(in) :: ec(:,:); real(wp), intent(out) :: e(:,:)
    integer :: nxc, nyc, i, j, ic, jc, ia, ja
    real(wp) :: wx, wy
    nxc = size(ec,1); nyc = size(ec,2)
    do j = 1, size(e,2); do i = 1, size(e,1)
      ic = (i+1)/2; jc = (j+1)/2
      ia = merge(ic-1, ic+1, mod(i,2) == 1); ja = merge(jc-1, jc+1, mod(j,2) == 1)
      ia = min(max(ia,1),nxc); ja = min(max(ja,1),nyc)
      e(i,j) = 0.5625_wp*ec(ic,jc) + 0.1875_wp*(ec(ia,jc) + ec(ic,ja)) + 0.0625_wp*ec(ia,ja)
    end do; end do
  end subroutine
  ! ---------- hand-written FFT (radix-2, in-place, bit-reversal) and DCT-II via Makhoul reorder
  subroutine fft(x, sgn)
    complex(wp), intent(inout) :: x(0:)
    integer, intent(in) :: sgn
    integer :: n, i, j, m, k, l
    complex(wp) :: w, wm, t, u
    n = size(x)
    j = 0
    do i = 0, n-2
      if (i < j) then; t = x(i); x(i) = x(j); x(j) = t; end if
      m = n/2
      do while (m >= 1 .and. j >= m); j = j - m; m = m/2; end do
      j = j + m
    end do
    l = 2
    do while (l <= n)
      wm = cmplx(cos(2*pi/l), sgn*sin(2*pi/l), wp)
      do k = 0, n-1, l
        w = (1.0_wp, 0.0_wp)
        do j = 0, l/2-1
          t = w*x(k+j+l/2); u = x(k+j)
          x(k+j) = u + t; x(k+j+l/2) = u - t
          w = w*wm
        end do
      end do
      l = l*2
    end do
  end subroutine
  subroutine dct2(x)                      ! X_k = sum x_n cos(pi k (n+1/2)/N), unnormalised, N power of 2
    real(wp), intent(inout) :: x(0:)
    complex(wp), allocatable :: v(:)
    integer :: n, i, k
    n = size(x); allocate(v(0:n-1))
    do i = 0, n/2-1; v(i) = x(2*i); v(n-1-i) = x(2*i+1); end do
    call fft(v, -1)
    do k = 0, n-1; x(k) = real(exp(cmplx(0.0_wp, -pi*k/(2*n), wp))*v(k)); end do
  end subroutine
  subroutine idct2(x)                     ! inverse of dct2 (DCT-III scaled)
    real(wp), intent(inout) :: x(0:)
    complex(wp), allocatable :: v(:)
    integer :: n, i, k
    n = size(x); allocate(v(0:n-1))
    v(0) = x(0)
    do k = 1, n-1; v(k) = exp(cmplx(0.0_wp, pi*k/(2*n), wp))*cmplx(x(k), -x(n-k), wp); end do
    call fft(v, +1)
    do i = 0, n/2-1; x(2*i) = real(v(i))/n; x(2*i+1) = real(v(n-1-i))/n; end do
  end subroutine
  subroutine solve_dct_fft(d, h, p)        ! exact Neumann solve via own FFT
    real(wp), intent(in) :: d(:,:), h; real(wp), intent(out) :: p(:,:)
    real(wp), allocatable :: row(:), col(:)
    integer :: nx, ny, i, j
    real(wp) :: lam
    nx = size(d,1); ny = size(d,2); p = d
    allocate(row(0:nx-1), col(0:ny-1))
    do j = 1, ny; row = p(:,j); call dct2(row); p(:,j) = row; end do
    do i = 1, nx; col = p(i,:); call dct2(col); p(i,:) = col; end do
    do j = 1, ny; do i = 1, nx
      if (i == 1 .and. j == 1) then; p(i,j) = 0; cycle; end if
      lam = -4.0_wp/(h*h)*(sin((i-1)*pi/(2*nx))**2 + sin((j-1)*pi/(2*ny))**2)
      p(i,j) = p(i,j)/lam
    end do; end do
    do i = 1, nx; col = p(i,:); call idct2(col); p(i,:) = col; end do
    do j = 1, ny; row = p(:,j); call idct2(row); p(:,j) = row; end do
  end subroutine
  subroutine solve_dct_matmul(d, h, p)     ! same solve with explicit cosine matrices
    real(wp), intent(in) :: d(:,:), h; real(wp), intent(out) :: p(:,:)
    real(wp), allocatable :: cx(:,:), cy(:,:), t(:,:)
    integer :: nx, ny, i, j, k
    real(wb) :: lam, a
    nx = size(d,1); ny = size(d,2)
    allocate(cx(nx,nx), cy(ny,ny), t(nx,ny))
    do j = 1, nx; do k = 1, nx   ! orthonormal DCT-II matrix C(k,j)
      a = sqrt(2.0_wb/nx); if (k == 1) a = sqrt(1.0_wb/nx)
      cx(k,j) = real(a*cos(pib*(k-1)*(j-0.5_wb)/nx), wp)
    end do; end do
    do j = 1, ny; do k = 1, ny
      a = sqrt(2.0_wb/ny); if (k == 1) a = sqrt(1.0_wb/ny)
      cy(k,j) = real(a*cos(pib*(k-1)*(j-0.5_wb)/ny), wp)
    end do; end do
    t = matmul(matmul(cx, d), transpose(cy))
    do j = 1, ny; do i = 1, nx
      if (i == 1 .and. j == 1) then; t(i,j) = 0; cycle; end if
      lam = -4.0_wb/(real(h,wb)*real(h,wb))*(sin((i-1)*pib/(2*nx))**2 + sin((j-1)*pib/(2*ny))**2)
      t(i,j) = real(real(t(i,j),wb)/lam, wp)
    end do; end do
    p = matmul(matmul(transpose(cx), t), cy)
  end subroutine
end module

