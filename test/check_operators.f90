!> Mathematical oracle checks for MAC operators and pressure solvers (K4, K6, #7).
!>
!> Verifies discrete adjointness <Gp,w> = -<p,Dw>, Neumann Laplacian cosine
!> eigenvalue, projector identities (solenoidal, idempotent, symmetric, energy
!> non-increasing, gradient removal, solenoidal no-op), 160x96 real32 divergence
!> gate (h*max|Du|/max|u| <= 1e-5), agreement across exact DCT / loop oracle /
!> red-black SOR, and periodic boundary projection + odd-axis rejection.
program check_operators
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform32
  use swirltran_reduce, only: pairwise_sum2d_dp, l2_norm_sp
  use swirltran_grid, only: BC_WALL, BC_PERIODIC, mac_grid_t, grid_init, &
       grid_destroy, apply_velocity_bc, compute_divergence, &
       subtract_pressure_grad, scale_free_divergence, kinetic_energy_dp
  use swirltran_forcing, only: corner_vorticity
  use swirltran_pressure, only: PRES_EXACT_DCT, PRES_EXACT_LOOP, PRES_RB_SOR, &
       PRES_FFT_DCT, PRES_MG_V22, pressure_solver_t, pressure_init, &
       pressure_destroy, pressure_solve, compute_laplacian
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures
  real(dp) :: div_160

  failures = 0
  div_160 = 0.0_dp

  call test_adjoint_and_eigenvalue()
  call test_projector_identities()
  call test_160x96_divergence_gate(div_160)
  call test_three_pressure_solvers_agree()
  call test_fft_dct_and_multigrid()
  call test_periodic_projection_and_odd_sor()
  call test_rectangular_transpose()

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_operators: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a,es9.2,a)') 'check_operators: all passed (160x96 div_sf=', div_160, ')'

contains

  subroutine test_adjoint_and_eigenvalue()
    integer, parameter :: NX = 48, NY = 32
    real(sp) :: h, p(NX, NY), u(0:NX, NY), v(NX, 0:NY), div(NX, NY)
    real(sp) :: gu(0:NX, NY), gv(NX, 0:NY), mode(NX, NY), lp(NX, NY)
    integer :: mask(NX, NY), i, j
    real(dp) :: l1, l2, lam, rel_err, rv
    real(sp) :: r32
    type(rng_t) :: g

    h = 1.0_sp / real(NY, sp)
    mask = 1
    call rng_seed(g, 101_i64)
    do j = 1, NY
      do i = 1, NX
        call rng_uniform32(g, r32); p(i, j) = r32 - 0.5_sp
      end do
      do i = 0, NX
        call rng_uniform32(g, r32); u(i, j) = r32 - 0.5_sp
      end do
    end do
    do j = 0, NY
      do i = 1, NX
        call rng_uniform32(g, r32); v(i, j) = r32 - 0.5_sp
      end do
    end do
    call apply_velocity_bc(u, v, mask, NX, NY, BC_WALL)
    call compute_divergence(u, v, mask, div, NX, NY, h)

    gu = 0.0_sp; gv = 0.0_sp
    do j = 1, NY
      do i = 1, NX - 1
        gu(i, j) = (p(i + 1, j) - p(i, j)) / h
      end do
    end do
    do j = 1, NY - 1
      do i = 1, NX
        gv(i, j) = (p(i, j + 1) - p(i, j)) / h
      end do
    end do

    l1 = pairwise_sum2d_dp(real(gu(1:NX - 1, :), dp) * real(u(1:NX - 1, :), dp)) + &
         pairwise_sum2d_dp(real(gv(:, 1:NY - 1), dp) * real(v(:, 1:NY - 1), dp))
    l2 = -pairwise_sum2d_dp(real(p, dp) * real(div, dp))
    rel_err = abs(l1 - l2) / max(abs(l1), 1.0e-30_dp)
    call expect(rel_err <= 1.0e-5_dp, 'MAC adjointness <Gp,w> = -<p,Dw>')

    ! Neumann cosine eigenmode (k=3, l=2).
    do j = 1, NY
      do i = 1, NX
        rv = cos(PI_DP * 3.0_dp * (real(i, dp) - 0.5_dp) / real(NX, dp)) * &
             cos(PI_DP * 2.0_dp * (real(j, dp) - 0.5_dp) / real(NY, dp))
        mode(i, j) = real(rv, sp)
      end do
    end do
    call compute_laplacian(mode, mask, lp, NX, NY, h, BC_WALL)
    lam = -4.0_dp / (real(h, dp)**2) * &
         (sin(PI_DP * 3.0_dp / (2.0_dp * real(NX, dp)))**2 + &
          sin(PI_DP * 2.0_dp / (2.0_dp * real(NY, dp)))**2)
    rel_err = maxval(abs(real(lp, dp) - lam * real(mode, dp))) / abs(lam)
    call expect(rel_err <= 2.0e-5_dp, 'Neumann Laplacian cosine eigenmode')
  end subroutine test_adjoint_and_eigenvalue

  subroutine test_projector_identities()
    integer, parameter :: NX = 48, NY = 32
    real(sp) :: h, r32
    real(sp) :: u1(0:NX, NY), v1(NX, 0:NY), pu1(0:NX, NY), pv1(NX, 0:NY)
    real(sp) :: pu1b(0:NX, NY), pv1b(NX, 0:NY), u2(0:NX, NY), v2(NX, 0:NY)
    real(sp) :: pu2(0:NX, NY), pv2(NX, 0:NY), q(NX, NY), psi(0:NX, 0:NY)
    real(sp) :: div(NX, NY), p(NX, NY)
    integer :: mask(NX, NY), i, j
    type(pressure_solver_t) :: ps
    type(status_t) :: st
    type(rng_t) :: g
    real(dp) :: ke0, ke1, ip1, ip2, idem_err, grad_err, sol_err, x, y

    h = 1.0_sp / real(NY, sp)
    mask = 1
    call pressure_init(ps, NX, NY, h, BC_WALL, PRES_EXACT_DCT, st)
    call expect(status_is_ok(st), 'pressure_init 48x32 exact DCT')

    call rng_seed(g, 202_i64)
    do j = 1, NY
      do i = 0, NX
        call rng_uniform32(g, r32); u1(i, j) = r32 - 0.5_sp
        call rng_uniform32(g, r32); u2(i, j) = r32 - 0.5_sp
      end do
      do i = 1, NX
        call rng_uniform32(g, r32); q(i, j) = r32 - 0.5_sp
      end do
    end do
    do j = 0, NY
      do i = 1, NX
        call rng_uniform32(g, r32); v1(i, j) = r32 - 0.5_sp
        call rng_uniform32(g, r32); v2(i, j) = r32 - 0.5_sp
      end do
    end do
    call apply_velocity_bc(u1, v1, mask, NX, NY, BC_WALL)
    call apply_velocity_bc(u2, v2, mask, NX, NY, BC_WALL)

    call project_vec(ps, mask, u1, v1, pu1, pv1, div, p)
    call project_vec(ps, mask, pu1, pv1, pu1b, pv1b, div, p)
    call project_vec(ps, mask, u2, v2, pu2, pv2, div, p)

    ! Idempotence P(Pu) = Pu.
    idem_err = max(maxval(abs(pu1b - pu1)), maxval(abs(pv1b - pv1))) / &
         max(maxval(abs(pu1)), maxval(abs(pv1)))
    call expect(idem_err <= 2.0e-5_dp, 'projector idempotence P^2 = P')

    ! Energy non-increase ||Pu|| <= ||u||.
    ke0 = kinetic_energy_dp(u1, v1, NX, NY, h, BC_WALL)
    ke1 = kinetic_energy_dp(pu1, pv1, NX, NY, h, BC_WALL)
    call expect(ke1 <= ke0 * (1.0_dp + 1.0e-5_dp), 'projector non-expansive KE(Pu) <= KE(u)')

    ! Symmetry <Pu1, u2> = <u1, Pu2>.
    ip1 = pairwise_sum2d_dp(real(pu1(1:NX - 1, :), dp) * real(u2(1:NX - 1, :), dp)) + &
          pairwise_sum2d_dp(real(pv1(:, 1:NY - 1), dp) * real(v2(:, 1:NY - 1), dp))
    ip2 = pairwise_sum2d_dp(real(u1(1:NX - 1, :), dp) * real(pu2(1:NX - 1, :), dp)) + &
          pairwise_sum2d_dp(real(v1(:, 1:NY - 1), dp) * real(pv2(:, 1:NY - 1), dp))
    call expect(abs(ip1 - ip2) / max(abs(ip1), 1.0e-30_dp) <= 2.0e-5_dp, &
         'projector symmetry <Pu,w> = <u,Pw>')

    ! Exact gradient removal: P(G q) = 0.
    u1 = 0.0_sp; v1 = 0.0_sp
    do j = 1, NY
      do i = 1, NX - 1
        u1(i, j) = (q(i + 1, j) - q(i, j)) / h
      end do
    end do
    do j = 1, NY - 1
      do i = 1, NX
        v1(i, j) = (q(i, j + 1) - q(i, j)) / h
      end do
    end do
    call project_vec(ps, mask, u1, v1, pu1, pv1, div, p)
    grad_err = max(maxval(abs(pu1)), maxval(abs(pv1))) / &
         max(maxval(abs(u1)), maxval(abs(v1)))
    call expect(grad_err <= 2.0e-5_dp, 'projector removes pure discrete gradient')

    ! Solenoidal invariance: u = curl(psi) with psi = 0 on walls => Pu = u.
    do j = 0, NY
      y = real(j, dp) / real(NY, dp)
      do i = 0, NX
        x = real(i, dp) / real(NX, dp)
        psi(i, j) = real(sin(PI_DP * x) * sin(PI_DP * y) * sin(2.0_dp * PI_DP * x), sp)
      end do
    end do
    u1 = 0.0_sp; v1 = 0.0_sp
    do j = 1, NY
      do i = 1, NX - 1
        u1(i, j) = (psi(i, j) - psi(i, j - 1)) / h
      end do
    end do
    do j = 1, NY - 1
      do i = 1, NX
        v1(i, j) = -(psi(i, j) - psi(i - 1, j)) / h
      end do
    end do
    call project_vec(ps, mask, u1, v1, pu1, pv1, div, p)
    sol_err = max(maxval(abs(pu1 - u1)), maxval(abs(pv1 - v1))) / &
         max(maxval(abs(u1)), maxval(abs(v1)))
    call expect(sol_err <= 2.0e-5_dp, 'projector preserves solenoidal field')

    call pressure_destroy(ps)
  end subroutine test_projector_identities

  subroutine test_160x96_divergence_gate(d_sf)
    real(dp), intent(out) :: d_sf
    integer, parameter :: NX = 160, NY = 96
    type(mac_grid_t) :: gr
    type(pressure_solver_t) :: ps
    type(status_t) :: st
    type(rng_t) :: g
    real(sp) :: h, r32
    integer :: i, j

    h = 1.0_sp / real(NY, sp)
    call grid_init(gr, NX, NY, h, BC_WALL, st)
    call expect(status_is_ok(st), 'grid_init 160x96')
    call pressure_init(ps, NX, NY, h, BC_WALL, PRES_EXACT_DCT, st)
    call expect(status_is_ok(st), 'pressure_init 160x96')

    call rng_seed(g, 303_i64)
    do j = 1, NY
      do i = 0, NX
        call rng_uniform32(g, r32); gr%u(i, j) = r32 - 0.5_sp
      end do
    end do
    do j = 0, NY
      do i = 1, NX
        call rng_uniform32(g, r32); gr%v(i, j) = r32 - 0.5_sp
      end do
    end do
    call apply_velocity_bc(gr%u, gr%v, gr%mask, NX, NY, BC_WALL)
    call compute_divergence(gr%u, gr%v, gr%mask, gr%div, NX, NY, h)
    call pressure_solve(ps, gr%div, gr%mask, gr%p)
    call subtract_pressure_grad(gr%u, gr%v, gr%p, gr%mask, NX, NY, h, 1.0_sp, BC_WALL)
    d_sf = scale_free_divergence(gr%u, gr%v, gr%mask, NX, NY)
    call expect(d_sf <= 1.0e-5_dp, '160x96 real32 scale-free divergence <= 1e-5')

    call pressure_destroy(ps)
    call grid_destroy(gr)
  end subroutine test_160x96_divergence_gate

  subroutine test_three_pressure_solvers_agree()
    integer, parameter :: NX = 32, NY = 24
    real(sp) :: h, d(NX, NY), p_dct(NX, NY), p_loop(NX, NY), p_sor(NX, NY), r32
    integer :: mask(NX, NY), i, j
    type(pressure_solver_t) :: ps_dct, ps_loop, ps_sor
    type(status_t) :: st
    type(rng_t) :: g
    real(dp) :: err_loop, err_sor, ref_nrm

    h = 1.0_sp / real(NY, sp)
    mask = 1
    call rng_seed(g, 404_i64)
    do j = 1, NY
      do i = 1, NX
        call rng_uniform32(g, r32); d(i, j) = r32 - 0.5_sp
      end do
    end do

    call pressure_init(ps_dct, NX, NY, h, BC_WALL, PRES_EXACT_DCT, st)
    call pressure_init(ps_loop, NX, NY, h, BC_WALL, PRES_EXACT_LOOP, st)
    call pressure_init(ps_sor, NX, NY, h, BC_WALL, PRES_RB_SOR, st, max_iter=1500)

    p_dct = 0.0_sp; p_loop = 0.0_sp; p_sor = 0.0_sp
    call pressure_solve(ps_dct, d, mask, p_dct)
    call pressure_solve(ps_loop, d, mask, p_loop)
    call pressure_solve(ps_sor, d, mask, p_sor, abs_res_tol=1.0e-6_dp)

    ref_nrm = max(l2_norm_sp(p_loop), 1.0e-30_dp)
    err_loop = l2_norm_sp(p_dct - p_loop) / ref_nrm
    err_sor  = l2_norm_sp(p_sor - p_loop) / ref_nrm

    call expect(err_loop <= 1.0e-5_dp, 'exact matmul DCT agrees with explicit loop oracle')
    call expect(err_sor  <= 2.0e-4_dp, 'red-black SOR agrees with exact loop oracle')

    call pressure_destroy(ps_dct)
    call pressure_destroy(ps_loop)
    call pressure_destroy(ps_sor)
  end subroutine test_three_pressure_solvers_agree

  subroutine test_fft_dct_and_multigrid()
    integer, parameter :: NX = 64, NY = 64
    real(sp) :: h, r32, d(NX, NY), p_ref(NX, NY), p_fft(NX, NY), p_mg(NX, NY)
    real(sp) :: u(0:NX, NY), v(NX, 0:NY)
    integer :: mask(NX, NY), i, j
    type(pressure_solver_t) :: ps_ref, ps_fft, ps_mg, ps_bad
    type(status_t) :: st
    type(rng_t) :: g
    real(dp) :: ref_nrm, err_fft, err_mg, d_sf

    h = 1.0_sp / real(NY, sp)
    mask = 1
    call rng_seed(g, 606_i64)
    do j = 1, NY
      do i = 1, NX
        call rng_uniform32(g, r32); d(i, j) = r32 - 0.5_sp
      end do
    end do

    call pressure_init(ps_ref, NX, NY, h, BC_WALL, PRES_EXACT_DCT, st)
    call pressure_init(ps_fft, NX, NY, h, BC_WALL, PRES_FFT_DCT, st)
    call expect(status_is_ok(st), 'FFT-DCT 64x64 init')
    call pressure_init(ps_mg,  NX, NY, h, BC_WALL, PRES_MG_V22, st, max_iter=20)
    call expect(status_is_ok(st), 'MG V(2,2) 64x64 init')

    p_ref = 0.0_sp; p_fft = 0.0_sp; p_mg = 0.0_sp
    call pressure_solve(ps_ref, d, mask, p_ref)
    call pressure_solve(ps_fft, d, mask, p_fft)
    call pressure_solve(ps_mg,  d, mask, p_mg, abs_res_tol=1.0e-5_dp)

    ref_nrm = max(l2_norm_sp(p_ref), 1.0e-30_dp)
    err_fft = l2_norm_sp(p_fft - p_ref) / ref_nrm
    err_mg  = l2_norm_sp(p_mg  - p_ref) / ref_nrm
    call expect(err_fft <= 1.0e-5_dp, 'own FFT-DCT matches exact matmul DCT to 1e-5')
    call expect(err_mg  <= 2.0e-4_dp .and. ps_mg%last_iters <= 12, &
         'MG V(2,2) matches exact DCT in <= 12 V-cycles')

    ! Wave 32: 5-smooth mixed-radix FFT-DCT supports 48x32 (BC_WALL + BC_PERIODIC)
    ! while still rejecting non-5-smooth prime factors (46 = 2*23).
    block
      type(pressure_solver_t) :: ps_48_ref, ps_48_fft, ps_per_ref, ps_per_fft
      real(sp) :: d48(48, 32), p48_r(48, 32), p48_f(48, 32)
      integer :: m48(48, 32)
      m48 = 1
      d48 = d(1:48, 1:32)
      call pressure_init(ps_48_ref, 48, 32, h, BC_WALL, PRES_EXACT_DCT, st)
      call pressure_init(ps_48_fft, 48, 32, h, BC_WALL, PRES_FFT_DCT, st)
      call expect(status_is_ok(st), '5-smooth FFT-DCT accepts 48x32 BC_WALL')
      if (status_is_ok(st)) then
        call pressure_solve(ps_48_ref, d48, m48, p48_r)
        call pressure_solve(ps_48_fft, d48, m48, p48_f)
        call expect(l2_norm_sp(p48_f - p48_r) / max(l2_norm_sp(p48_r), 1.0e-30_dp) <= 1.0e-5_dp, &
             '5-smooth 48x32 BC_WALL FFT-DCT matches exact matmul DCT')
      end if
      call pressure_destroy(ps_48_ref); call pressure_destroy(ps_48_fft)

      call pressure_init(ps_per_ref, 48, 32, h, BC_PERIODIC, PRES_EXACT_DCT, st)
      call pressure_init(ps_per_fft, 48, 32, h, BC_PERIODIC, PRES_FFT_DCT, st)
      call expect(status_is_ok(st), '5-smooth FFT-DCT accepts 48x32 BC_PERIODIC')
      if (status_is_ok(st)) then
        call pressure_solve(ps_per_ref, d48, m48, p48_r)
        call pressure_solve(ps_per_fft, d48, m48, p48_f)
        call expect(l2_norm_sp(p48_f - p48_r) / max(l2_norm_sp(p48_r), 1.0e-30_dp) <= 1.0e-5_dp, &
             '5-smooth 48x32 BC_PERIODIC FFT matches exact matmul DFT')
      end if
      call pressure_destroy(ps_per_ref); call pressure_destroy(ps_per_fft)
    end block
    call pressure_init(ps_bad, 46, 32, h, BC_WALL, PRES_FFT_DCT, st)
    call expect(.not. status_is_ok(st), 'FFT-DCT rejects non-5-smooth grid (factor 23)')

    ! Masked solid cylinder obstacle projection via MG V(2,2).
    do j = 1, NY
      do i = 1, NX
        if ((i - 32)**2 + (j - 32)**2 <= 36) mask(i, j) = 0
        call rng_uniform32(g, r32); u(i, j) = r32 - 0.5_sp
        call rng_uniform32(g, r32); v(i, j) = r32 - 0.5_sp
      end do
    end do
    u(0, :) = 0.0_sp; v(:, 0) = 0.0_sp
    call apply_velocity_bc(u, v, mask, NX, NY, BC_WALL)
    call compute_divergence(u, v, mask, d, NX, NY, h)
    p_mg = 0.0_sp
    call pressure_solve(ps_mg, d, mask, p_mg, abs_res_tol=1.0e-5_dp)
    call subtract_pressure_grad(u, v, p_mg, mask, NX, NY, h, 1.0_sp, BC_WALL)
    d_sf = scale_free_divergence(u, v, mask, NX, NY)
    call expect(d_sf <= 2.0e-5_dp, 'MG V(2,2) projects masked obstacle domain cleanly')

    call pressure_destroy(ps_ref)
    call pressure_destroy(ps_fft)
    call pressure_destroy(ps_mg)
  end subroutine test_fft_dct_and_multigrid

  !> Independent MAC Fourier symbols on a 2 x 1 torus. Transposition is a reflection.
  subroutine test_rectangular_transpose()
    integer, parameter :: nx = 64, ny = 32
    real(dp), parameter :: h = 1.0_dp / ny, k = PI_DP, l = 2*k, m = 3*k, n = 4*k
    real(dp), parameter :: a = 0.7_dp, b = 0.4_dp, c = 0.9_dp, d = 0.2_dp
    real(dp), parameter :: kh = 2*sin(k*h/2)/h, nh = 2*sin(n*h/2)/h
    real(dp) :: x, y, div_ref(nx, ny), curl_ref(nx, ny), p_ref(nx, ny), div_tol, curl_tol
    real(sp) :: curl(0:nx, 0:ny), curl_t(0:ny, 0:nx)
    type(mac_grid_t) :: g, t
    type(status_t) :: st
    integer :: i, j

    call grid_init(g, nx, ny, real(h, sp), BC_PERIODIC, st)
    call expect(status_is_ok(st), 'rectangular grid')
    call grid_init(t, ny, nx, real(h, sp), BC_PERIODIC, st)
    call expect(status_is_ok(st), 'transposed grid')
    do j = 1, ny
      y = (j - 0.5_dp)*h
      do i = 1, nx
        x = (i - 0.5_dp)*h
        g%u(i,j) = real(a*sin(k*i*h) + b*sin(l*y), sp)
        g%v(i,j) = real(c*sin(m*x) + d*sin(n*j*h), sp)
        div_ref(i,j) = a*k*cos(k*x) + d*n*cos(n*y)
        curl_ref(i,j) = c*m*cos(m*i*h) - b*l*cos(l*j*h)
        p_ref(i,j) = -a*cos(k*x)/kh - d*cos(n*y)/nh
        ! Negative control. Swap coordinates but leave the velocity components in place.
        t%u(j,i) = real(a*sin(k*x) + b*sin(l*j*h), sp)
        t%v(j,i) = real(c*sin(m*i*h) + d*sin(n*y), sp)
      end do
    end do
    ! Each staggered difference has error bounded by h^2 max|f'''|/24 plus real32 roundoff.
    div_tol = h*h*(a*k**3 + d*n**3)/24 + 2e-5_dp
    curl_tol = h*h*(c*m**3 + b*l**3)/24 + 2e-5_dp
    call apply_velocity_bc(t%u, t%v, t%mask, ny, nx, BC_PERIODIC)
    call compute_divergence(t%u, t%v, t%mask, t%div, ny, nx, t%h)
    call expect(maxval(abs(transpose(t%div) - div_ref)) > 10*div_tol, 'unswapped components fail the oracle')

    call apply_velocity_bc(g%u, g%v, g%mask, nx, ny, BC_PERIODIC)
    t%u = transpose(g%v)
    t%v = transpose(g%u)
    call corner_vorticity(g%u, g%v, nx, ny, g%h, BC_PERIODIC, curl)
    call corner_vorticity(t%u, t%v, ny, nx, t%h, BC_PERIODIC, curl_t)
    call expect(maxval(abs(curl(1:, 1:) - curl_ref)) <= curl_tol, 'signed curl against analytic corner field')
    call expect(maxval(abs(curl + transpose(curl_t))) <= 2e-5_sp, 'reflection reverses signed curl including seam')
    call project_periodic(g)
    call project_periodic(t)
    call expect(maxval(abs(g%div - div_ref)) <= div_tol, 'divergence against analytic cell field')
    call expect(maxval(abs(g%div - transpose(t%div))) <= 2e-5_sp, 'divergence is a scalar under reflection')
    call expect(maxval(abs(g%p - p_ref)) <= 2e-6_dp, 'zero-mean pressure matches discrete Fourier solution')
    call expect(maxval(abs(g%p - transpose(t%p))) <= 2e-6_sp, 'pressure maps after fixing gauge')
    call expect(maxval(abs(g%u - transpose(t%v))) <= 2e-5_sp .and. &
         maxval(abs(g%v - transpose(t%u))) <= 2e-5_sp, 'projected faces swap under reflection')
    call grid_destroy(g)
    call grid_destroy(t)
  end subroutine test_rectangular_transpose

  subroutine project_periodic(g)
    type(mac_grid_t), intent(inout) :: g
    type(pressure_solver_t) :: ps
    type(status_t) :: st

    call pressure_init(ps, g%nx, g%ny, g%h, BC_PERIODIC, PRES_EXACT_DCT, st)
    call expect(status_is_ok(st), 'periodic rectangular pressure init')
    call compute_divergence(g%u, g%v, g%mask, g%div, g%nx, g%ny, g%h)
    call pressure_solve(ps, g%div, g%mask, g%p)
    g%p = g%p - real(pairwise_sum2d_dp(real(g%p, dp)) / size(g%p), sp)
    call subtract_pressure_grad(g%u, g%v, g%p, g%mask, g%nx, g%ny, g%h, 1.0_sp, BC_PERIODIC)
    call expect(scale_free_divergence(g%u, g%v, g%mask, g%nx, g%ny) <= 1e-5_dp, 'rectangular projection')
    call pressure_destroy(ps)
  end subroutine project_periodic

  subroutine test_periodic_projection_and_odd_sor()
    integer, parameter :: NX = 32, NY = 32
    real(sp) :: h, r32, u(0:NX, NY), v(NX, 0:NY), div(NX, NY), p(NX, NY)
    integer :: mask(NX, NY), i, j
    type(pressure_solver_t) :: ps, ps_odd
    type(status_t) :: st
    type(rng_t) :: g
    real(dp) :: d_sf

    h = 1.0_sp / real(NY, sp)
    mask = 1
    call pressure_init(ps, NX, NY, h, BC_PERIODIC, PRES_EXACT_DCT, st)
    call expect(status_is_ok(st), 'periodic exact DCT init')

    call rng_seed(g, 505_i64)
    do j = 1, NY
      do i = 1, NX
        call rng_uniform32(g, r32); u(i, j) = r32 - 0.5_sp
        call rng_uniform32(g, r32); v(i, j) = r32 - 0.5_sp
      end do
    end do
    call apply_velocity_bc(u, v, mask, NX, NY, BC_PERIODIC)
    call compute_divergence(u, v, mask, div, NX, NY, h)
    call pressure_solve(ps, div, mask, p)
    call subtract_pressure_grad(u, v, p, mask, NX, NY, h, 1.0_sp, BC_PERIODIC)
    d_sf = scale_free_divergence(u, v, mask, NX, NY)
    call expect(d_sf <= 1.0e-5_dp, 'periodic 32x32 scale-free divergence <= 1e-5')
    call pressure_destroy(ps)

    ! Issue #7 contract: reject odd periodic axes for red-black SOR.
    call pressure_init(ps_odd, 33, 32, h, BC_PERIODIC, PRES_RB_SOR, st)
    call expect(.not. status_is_ok(st), 'periodic red-black SOR rejects odd axis')
  end subroutine test_periodic_projection_and_odd_sor

  subroutine project_vec(ps, mask, u, v, pu, pv, div, p)
    type(pressure_solver_t), intent(inout) :: ps
    integer, intent(in) :: mask(:, :)
    real(sp), intent(in) :: u(0:, :), v(:, 0:)
    real(sp), intent(out) :: pu(0:, :), pv(:, 0:), div(:, :), p(:, :)
    pu = u; pv = v; p = 0.0_sp
    call compute_divergence(pu, pv, mask, div, ps%nx, ps%ny, ps%h)
    call pressure_solve(ps, div, mask, p)
    call subtract_pressure_grad(pu, pv, p, mask, ps%nx, ps%ny, ps%h, 1.0_sp, ps%bc)
  end subroutine project_vec

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_operators
