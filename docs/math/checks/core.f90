program core
  use pm
  implicit none
  real(wp), parameter :: eps = epsilon(1.0_wp)
  call ops_checks()
  call vn_checks()
  call rotation_study()
contains
  subroutine ops_checks()
    integer, parameter :: nx = 48, ny = 32
    real(wp) :: h, u(0:nx,ny), v(nx,0:ny), p(nx,ny), a(0:nx,ny), b(nx,0:ny)
    real(wp) :: gu(0:nx,ny), gv(nx,0:ny), du(nx,ny), l1, l2, ke0, ke1, d(nx,ny), e1, e2, ip, ip2
    real(wp) :: u2(0:nx,ny), v2(nx,0:ny), pu(0:nx,ny), pv(nx,0:ny), pu2(0:nx,ny), pv2(nx,0:ny), lp(nx,ny), mode(nx,ny), lam
    integer :: i, j, k, l
    h = 1.0_wp/ny
    ! (1) adjointness  <G p, w>_faces = - <p, D w>_cells  (interior faces; wall faces are zero)
    call random_number(p); call random_number(a); call random_number(b)
    u = a - 0.5_wp; v = b - 0.5_wp; u(0,:) = 0; u(nx,:) = 0; v(:,0) = 0; v(:,ny) = 0
    gu = 0; gv = 0
    do j = 1, ny; do i = 1, nx-1; gu(i,j) = (p(i+1,j) - p(i,j))/h; end do; end do
    do j = 1, ny-1; do i = 1, nx; gv(i,j) = (p(i,j+1) - p(i,j))/h; end do; end do
    do j = 1, ny; do i = 1, nx; du(i,j) = ((u(i,j) - u(i-1,j)) + (v(i,j) - v(i,j-1)))/h; end do; end do
    l1 = sum(gu*u) + sum(gv*v); l2 = -sum(p*du)
    print '(a,es10.2,a,es10.2)', '[ops] <Gp,w> = ', l1, '   -<p,Dw> = ', l2
    print '(a,es10.2)', '[ops] adjointness defect / (|<Gp,w>|) = ', abs(l1 - l2)/abs(l1)
    ! (2) eigenvalue of Neumann Laplacian on cosine mode
    k = 3; l = 2
    do j = 1, ny; do i = 1, nx
      mode(i,j) = cos(pi*k*(i-0.5_wp)/nx)*cos(pi*l*(j-0.5_wp)/ny)
    end do; end do
    call lap(mode, h, lp)
    lam = -4.0_wp/(h*h)*(sin(pi*k/(2.0_wp*nx))**2 + sin(pi*l/(2.0_wp*ny))**2)
    print '(a,es10.2)', '[ops] max|L c_kl - lambda_kl c_kl| / |lambda| = ', maxval(abs(lp - lam*mode))/abs(lam)
    ! (3) projector: P = I - G L^+ D  with the exact solver
    call project(u, v, h, pu, pv)
    call project(pu, pv, h, pu2, pv2)
    print '(a,es10.2)', '[proj] max|div Pu| *h/max|u|  = ', divmax(pu, pv, h)*h/max(maxval(abs(u)), maxval(abs(v)))
    print '(a,es10.2)', '[proj] idempotence max|P(Pu) - Pu| = ', max(maxval(abs(pu2 - pu)), maxval(abs(pv2 - pv)))
    ke0 = 0.5_wp*(sum(u*u) + sum(v*v)); ke1 = 0.5_wp*(sum(pu*pu) + sum(pv*pv))
    print '(a,es10.2,a,es10.2)', '[proj] KE before ', ke0, ' after ', ke1
    call random_number(a); call random_number(b)
    u2 = a - 0.5_wp; v2 = b - 0.5_wp; u2(0,:) = 0; u2(nx,:) = 0; v2(:,0) = 0; v2(:,ny) = 0
    call project(u2, v2, h, pu2, pv2)
    ip = sum(pu*u2) + sum(pv*v2); ip2 = sum(u*pu2) + sum(v*pv2)
    print '(a,es10.2)', '[proj] symmetry |<Pu,w> - <u,Pw>| / |<Pu,w>| = ', abs(ip - ip2)/abs(ip)
    d = 0; e1 = 0; e2 = 0
  end subroutine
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
  function divmax(u, v, h) result(m)
    real(wp), intent(in) :: u(0:,:), v(:,0:), h
    real(wp) :: m
    integer :: nx, ny, i, j
    nx = size(u,1) - 1; ny = size(u,2); m = 0
    do j = 1, ny; do i = 1, nx; m = max(m, abs((u(i,j) - u(i-1,j)) + (v(i,j) - v(i,j-1)))/h); end do; end do
  end function
  subroutine vn_checks()
    ! SL amplification |g|^2 = 1 - 2 a (1-a)(1-cos xi) vs measured shift of a sine wave; explicit diffusion threshold
    integer, parameter :: n = 64
    real(wp) :: q(n), qn(n), alpha, xi, amp0, amp1, pred, dd, f(n,n), fn(n,n), g0, g1
    integer :: i, j, k, s
    real(wp), parameter :: al(3) = [0.25_wp, 0.5_wp, 0.8_wp], dv(2) = [0.24_wp, 0.26_wp]
    xi = 2*pi*8/n
    do k = 1, 3
      alpha = al(k)
      do i = 1, n; q(i) = cos(xi*i); end do
      amp0 = sqrt(2.0_wp*sum(q*q)/n)
      do i = 1, n; qn(i) = (1-alpha)*q(modulo(i-2,n)+1) + alpha*q(modulo(i-3,n)+1); end do
      amp1 = sqrt(2.0_wp*sum(qn*qn)/n)
      pred = sqrt(1 - 2*alpha*(1-alpha)*(1-cos(xi)))
      print '(a,f5.2,a,f10.6,a,f10.6)', '[SL] alpha=', alpha, ' measured |g| ', amp1/amp0, ' formula ', pred
    end do
    ! explicit diffusion: checkerboard amplification 1 - 8 d  (2D): stable iff d <= 1/4
    do k = 1, 2
      dd = dv(k)
      do j = 1, n; do i = 1, n; f(i,j) = real(1 - 2*mod(i+j,2), wp); end do; end do
      g0 = sqrt(sum(f*f))
      do s = 1, 40
        do j = 1, n; do i = 1, n
          fn(i,j) = f(i,j) + dd*(f(modulo(i,n)+1,j) + f(modulo(i-2,n)+1,j) + f(i,modulo(j,n)+1) + f(i,modulo(j-2,n)+1) - 4*f(i,j))
        end do; end do
        f = fn
      end do
      g1 = sqrt(sum(f*f))
      print '(a,f5.2,a,es10.3,a,es10.3)', '[FTCS] d=', dd, ' checkerboard growth per step (measured) ', (g1/g0)**(1.0_wp/40), '  |1-8d| = ', abs(1 - 8*dd)
    end do
  end subroutine
  ! ---- 2D solid-body rotation of a Gaussian: bilinear SL vs clamped MacCormack
  subroutine rotation_study()
    integer :: n, k, nsteps, s
    real(wp), allocatable :: q(:,:), q0(:,:), qh(:,:), qb(:,:), qn(:,:), lo(:,:), hi(:,:), lo2(:,:), hi2(:,:)
    real(wp) :: h, dt, om, xc, yc, e2, pk
    integer :: i, j, scheme
    om = 2*pi; xc = 0.5_wp; yc = 0.5_wp
    print '(a)', '[rot] one full turn of a Gaussian (sigma=0.08, centre at r=0.25), CFL(max)~1.25 cells/step'
    do scheme = 1, 2
      do k = 1, 4
        n = 32*2**(k-1); h = 1.0_wp/n; nsteps = 2*n; dt = 1.0_wp/nsteps
        allocate(q(n,n), q0(n,n), qh(n,n), qb(n,n), qn(n,n), lo(n,n), hi(n,n), lo2(n,n), hi2(n,n))
        do j = 1, n; do i = 1, n
          q0(i,j) = exp(-(((i-0.5_wp)*h - 0.75_wp)**2 + ((j-0.5_wp)*h - 0.5_wp)**2)/(2*0.08_wp**2))
        end do; end do
        q = q0
        do s = 1, nsteps
          call sl(q, h, dt, om, xc, yc, qh, lo, hi)
          if (scheme == 1) then
            q = qh
          else
            call sl(qh, h, -dt, om, xc, yc, qb, lo2, hi2)
            qn = qh + 0.5_wp*(q - qb)
            qn = min(max(qn, lo), hi)
            q = qn
          end if
        end do
        e2 = sqrt(sum((q - q0)**2)/sum(q0**2)); pk = maxval(q)
        print '(a,a,i5,a,es10.3,a,f8.4,a,es10.2)', merge('[SL bilinear ]', '[MacCormack  ]', scheme == 1), ' n=', n, '  relL2 err ', e2, '  peak ', pk, '  mass drift ', sum(q)/sum(q0) - 1
        deallocate(q, q0, qh, qb, qn, lo, hi, lo2, hi2)
      end do
    end do
  end subroutine
  subroutine sl(q, h, dt, om, xc, yc, qn, lo, hi)
    real(wp), intent(in) :: q(:,:), h, dt, om, xc, yc
    real(wp), intent(out) :: qn(:,:), lo(:,:), hi(:,:)
    integer :: n, i, j, i0, j0, i1, j1
    real(wp) :: x, y, xm, ym, um, vm, xf, yf, fx, fy, a, b, c, d
    n = size(q,1)
    do j = 1, n; do i = 1, n
      x = (i-0.5_wp)*h; y = (j-0.5_wp)*h
      xm = x - 0.5_wp*dt*(-om*(y-yc)); ym = y - 0.5_wp*dt*(om*(x-xc))
      um = -om*(ym-yc); vm = om*(xm-xc)
      xf = x - dt*um; yf = y - dt*vm
      xf = min(max(xf/h + 0.5_wp, 1.0_wp), real(n,wp)); yf = min(max(yf/h + 0.5_wp, 1.0_wp), real(n,wp))
      i0 = min(int(xf), n-1); j0 = min(int(yf), n-1); i1 = i0 + 1; j1 = j0 + 1
      fx = xf - i0; fy = yf - j0
      a = q(i0,j0); b = q(i1,j0); c = q(i0,j1); d = q(i1,j1)
      qn(i,j) = (1-fx)*(1-fy)*a + fx*(1-fy)*b + (1-fx)*fy*c + fx*fy*d
      lo(i,j) = min(a,b,c,d); hi(i,j) = max(a,b,c,d)
    end do; end do
  end subroutine
end program
