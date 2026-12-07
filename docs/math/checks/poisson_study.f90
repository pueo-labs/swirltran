program poisson_study
  use, intrinsic :: iso_fortran_env, only: int64
  use pm
  implicit none
  call rates(128, 128)
  call rates(160, 96)
  call exact_check(128, 128)
  call timing()
contains
  subroutine rates(nx, ny)
    integer, intent(in) :: nx, ny
    real(wp), allocatable :: d(:,:), p(:,:), r(:,:), rr(:,:)
    real(wp) :: r0, rho_j, wopt, muj, rho, f
    integer :: it, k, itmax
    allocate(d(nx,ny), p(nx,ny), r(nx,ny))
    call random_number(d); d = d - sum(d)/size(d)
    muj = 0.5_wp*(1.0_wp + cos(pi/real(max(nx,ny),wp)))   ! slowest Jacobi mode: (k,l)=(1,0) along the longer side
    wopt = 2.0_wp/(1.0_wp + sqrt(1.0_wp - muj*muj))
    print '(a,i0,a,i0)', '=== grid ', nx, ' x ', ny
    print '(a,f10.6,a,f8.5,a,f8.5)', 'Jacobi spectral radius (formula)=', muj, '  SOR w_opt=', wopt, '  rho_SOR=', wopt-1
    ! Jacobi (w=1)
    p = 0; call lap(p, 1.0_wp, r); r0 = nrm(d - r)
    do it = 1, 2000; call jacobi(p, d, 1.0_wp, 1.0_wp); end do
    call lap(p, 1.0_wp, r); f = nrm(d - r)/r0
    print '(a,es10.3,a,es10.3)', 'Jacobi 2000 its: residual ratio ', f, ' per-it factor(avg) ', f**(1.0_wp/2000)
    ! weighted Jacobi 0.8
    p = 0
    do it = 1, 200; call jacobi(p, d, 1.0_wp, 0.8_wp); end do
    call lap(p, 1.0_wp, r); f = nrm(d - r)/r0
    print '(a,es10.3)', 'weighted Jacobi(0.8) 200 its residual ratio ', f
    ! RB-GS and RB-SOR (w_opt)
    p = 0; do it = 1, 300; call rbsor(p, d, 1.0_wp, 1.0_wp); end do
    call lap(p, 1.0_wp, r); f = nrm(d - r)/r0
    print '(a,es10.3,a,es10.3)', 'RB-GS 300 sweeps ratio ', f, ' per-sweep(avg) ', f**(1.0_wp/300)
    p = 0; do it = 1, 300; call rbsor(p, d, 1.0_wp, wopt); end do
    call lap(p, 1.0_wp, r); f = nrm(d - r)/r0
    print '(a,es10.3,a,es10.3)', 'RB-SOR(wopt) 300 sweeps ratio ', f, ' per-sweep(avg) ', f**(1.0_wp/300)
    ! sweeps to reach 1e-4 for SOR
    p = 0; k = 0
    do
      call rbsor(p, d, 1.0_wp, wopt); k = k + 1
      if (mod(k,5) == 0) then; call lap(p, 1.0_wp, r); if (nrm(d - r)/r0 < 1e-4_wp .or. k > 5000) exit; end if
    end do
    print '(a,i0)', 'RB-SOR(wopt) sweeps to residual 1e-4: ', k
    ! Multigrid V(2,2)
    p = 0
    do it = 1, 8
      call vcycle(p, d, 1.0_wp, 2, 2)
      call lap(p, 1.0_wp, r); f = nrm(d - r)/r0
      print '(a,i0,a,es10.3)', '  MG V(2,2) cycle ', it, ' residual ratio ', f
    end do
    p = 0
    do it = 1, 6; call vcycle(p, d, 1.0_wp, 1, 1); end do
    call lap(p, 1.0_wp, r); f = nrm(d - r)/r0
    print '(a,es10.3,a,es10.3)', 'MG V(1,1) 6 cycles ratio ', f, ' factor/cycle ', f**(1.0_wp/6)
  end subroutine
  subroutine exact_check(nx, ny)
    integer, intent(in) :: nx, ny
    real(wp), allocatable :: d(:,:), p1(:,:), p2(:,:), r(:,:)
    allocate(d(nx,ny), p1(nx,ny), p2(nx,ny), r(nx,ny))
    call random_number(d); d = d - sum(d)/size(d)
    call solve_dct_fft(d, 1.0_wp, p1); call solve_dct_matmul(d, 1.0_wp, p2)
    call lap(p1, 1.0_wp, r); print '(a,es10.2)', 'own FFT-DCT residual ||d-Lp||/||d||  = ', nrm(d - r)/nrm(d)
    call lap(p2, 1.0_wp, r); print '(a,es10.2)', 'matmul-DCT  residual ||d-Lp||/||d||  = ', nrm(d - r)/nrm(d)
    print '(a,es10.2)', 'max|p_fft - p_matmul| (after mean removal) = ', maxval(abs((p1-sum(p1)/size(p1)) - (p2-sum(p2)/size(p2))))
  end subroutine
  subroutine timing()
    integer, parameter :: nn(3) = [64, 128, 256]
    real(wp), allocatable :: d(:,:), p(:,:)
    integer(int64) :: c0, c1, rate
    integer :: k, rep, nxy
    real(wp) :: tf, tm
    do k = 1, 3
      nxy = nn(k); allocate(d(nxy,nxy), p(nxy,nxy)); call random_number(d); d = d - sum(d)/size(d)
      call system_clock(c0, rate)
      do rep = 1, 5; call solve_dct_fft(d, 1.0_wp, p); end do
      call system_clock(c1); tf = real(c1-c0,wp)/rate/5*1e3
      call system_clock(c0)
      do rep = 1, 5; call solve_dct_matmul(d, 1.0_wp, p); end do
      call system_clock(c1); tm = real(c1-c0,wp)/rate/5*1e3
      print '(a,i0,a,f9.3,a,f9.3,a)', 'N=', nxy, '^2  fft-dct ', tf, ' ms   matmul-dct(+matrix build) ', tm, ' ms'
      deallocate(d, p)
    end do
  end subroutine
end program poisson_study
