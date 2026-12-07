program lbm
  use, intrinsic :: iso_fortran_env, only: real64
  implicit none
  integer, parameter :: wp = real64
  integer, parameter :: n = 64
  integer, parameter :: cx(0:8) = [0, 1, 0, -1, 0, 1, -1, -1, 1], cy(0:8) = [0, 0, 1, 0, -1, 1, 1, -1, -1]
  real(wp), parameter :: w(0:8) = [4.0_wp/9, 1.0_wp/9, 1.0_wp/9, 1.0_wp/9, 1.0_wp/9, 1.0_wp/36, 1.0_wp/36, 1.0_wp/36, 1.0_wp/36]
  real(wp), parameter :: pi = 3.14159265358979323846_wp
  real(wp) :: f(n,n,0:8), g(n,n,0:8), rho, ux, uy, cu, usq, feq, tau, nu, k, u0, amp, nuest, mass0, mom
  integer :: i, j, q, ip, jp, step, nsteps, it
  real(wp), parameter :: taus(3) = [0.55_wp, 0.8_wp, 1.2_wp]
  k = 2*pi/n; u0 = 0.04_wp
  do it = 1, 3
    tau = taus(it); nu = (tau - 0.5_wp)/3
    do j = 1, n; do i = 1, n
      ux = -u0*cos(k*(i-0.5_wp))*sin(k*(j-0.5_wp)); uy = u0*sin(k*(i-0.5_wp))*cos(k*(j-0.5_wp))
      do q = 0, 8
        cu = cx(q)*ux + cy(q)*uy; usq = ux*ux + uy*uy
        f(i,j,q) = w(q)*(1 + 3*cu + 4.5_wp*cu*cu - 1.5_wp*usq)
      end do
    end do; end do
    mass0 = sum(f)
    nsteps = nint(0.5_wp/(2*nu*k*k))     ! about one e-fold of the velocity amplitude
    do step = 1, nsteps
      ! pull streaming
      do q = 0, 8
        do j = 1, n; do i = 1, n
          ip = modulo(i-1-cx(q), n) + 1; jp = modulo(j-1-cy(q), n) + 1
          g(i,j,q) = f(ip,jp,q)
        end do; end do
      end do
      ! collide
      do j = 1, n; do i = 1, n
        rho = sum(g(i,j,:))
        ux = 0; uy = 0
        do q = 0, 8; ux = ux + cx(q)*g(i,j,q); uy = uy + cy(q)*g(i,j,q); end do
        ux = ux/rho; uy = uy/rho; usq = ux*ux + uy*uy
        do q = 0, 8
          cu = cx(q)*ux + cy(q)*uy
          feq = w(q)*rho*(1 + 3*cu + 4.5_wp*cu*cu - 1.5_wp*usq)
          f(i,j,q) = g(i,j,q) - (g(i,j,q) - feq)/tau
        end do
      end do; end do
    end do
    amp = 0
    do j = 1, n; do i = 1, n
      rho = sum(f(i,j,:)); ux = 0
      do q = 0, 8; ux = ux + cx(q)*f(i,j,q); end do
      amp = max(amp, abs(ux/rho))
    end do; end do
    nuest = -log(amp/u0)/(2*k*k*nsteps)
    mom = 0; do q = 0, 8; mom = mom + cx(q)*sum(f(:,:,q)); end do
    print '(a,f5.2,a,f9.6,a,f9.6,a,f8.4,a,es9.1,a,es9.1)', 'tau=', tau, '  nu=(tau-1/2)/3 = ', nu, '   measured nu = ', nuest, '   ratio ', nuest/nu, '   mass drift ', sum(f) - mass0, '  |momentum| ', abs(mom)
  end do
  ! equilibrium moments
  rho = 1.3_wp; ux = 0.05_wp; uy = -0.03_wp
  block
    real(wp) :: s0, sx, sy
    s0 = 0; sx = 0; sy = 0
    do q = 0, 8
      cu = cx(q)*ux + cy(q)*uy; usq = ux*ux + uy*uy
      feq = w(q)*rho*(1 + 3*cu + 4.5_wp*cu*cu - 1.5_wp*usq)
      s0 = s0 + feq; sx = sx + cx(q)*feq; sy = sy + cy(q)*feq
    end do
    print '(a,3es11.2)', 'feq moments minus (rho, rho ux, rho uy): ', s0 - rho, sx - rho*ux, sy - rho*uy
  end block
end program
