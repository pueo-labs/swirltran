!> Wave 7 barotropic beta-plane vorticity solver (--preset cyclone, issue #12).
!>
!> Solves the 2D incompressible barotropic vorticity equation on a doubly
!> periodic beta-plane in real64:
!>   d(zeta)/dt + J_A(psi, zeta) + beta * d(psi)/dx = nu * lap(zeta) - mu * zeta
!>   lap(psi) = zeta,   u = -d(psi)/dy,   v = d(psi)/dx
!>
!> Uses Arakawa's (1966) 2nd-order Jacobian J_A = (J++ + J+x + Jx+)/3 which
!> conserves discrete mean vorticity, kinetic energy, and enstrophy to machine
!> precision, coupled to an exact doubly-periodic spectral Poisson solver for
!> the 5-point discrete Laplacian and classical RK4 time integration.
!>
!> Note: this is a barotropic vortex on a beta-plane (producing Rossby waves
!> and northwestward beta drift for zeta > 0, beta > 0), not a full shallow-water
!> or primitive-equation tropical cyclone. See docs/math/obstacles-and-vorticity.md.
module swirltran_vorticity
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum2d_dp, bit_checksum_dp
  use swirltran_fft, only: fft_plan_t, fft_is_5smooth, fft_plan_init, fft_plan_destroy, fft_exec_1d
  implicit none
  private

  public :: vort_sim_t
  public :: arakawa_jacobian_dp, periodic_laplacian_dp
  public :: vort_init, vort_destroy, vort_solve_psi
  public :: vort_init_mode, vort_init_beta_vortex, vort_init_cyclone_preset
  public :: vort_init_fujiwhara_preset, vort_inject_pulse, vort_stir
  public :: vort_step, vort_invariants, vort_centroid, vort_display_field, vort_checksum

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: vort_sim_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: step_count = 0
    logical :: use_fft = .false.
    real(dp) :: h = 1.0_dp
    real(dp) :: lx = 1.0_dp
    real(dp) :: ly = 1.0_dp
    real(dp) :: dt = 0.01_dp
    real(dp) :: beta = 0.0_dp
    real(dp) :: nu = 0.0_dp
    real(dp) :: mu = 0.0_dp
    real(dp) :: sim_time = 0.0_dp
    real(dp), allocatable :: zeta(:, :)
    real(dp), allocatable :: psi(:, :)
    ! Preallocated O(N log N) 5-smooth FFT plans & buffers (or dense real-DFT fallback).
    type(fft_plan_t) :: plan_x, plan_y
    complex(dp), allocatable :: c_x1(:, :), c_x2(:, :), c_y1(:, :), c_y2(:, :)
    real(dp), allocatable :: tx(:, :)
    real(dp), allocatable :: tx_t(:, :)
    real(dp), allocatable :: ty(:, :)
    real(dp), allocatable :: ty_t(:, :)
    real(dp), allocatable :: inv_lam(:, :)
    ! Preallocated RK4 and spectral workspaces (zero per-step allocation).
    real(dp), allocatable :: k1(:, :), k2(:, :), k3(:, :), k4(:, :)
    real(dp), allocatable :: ztmp(:, :), w1(:, :), w2(:, :)
  end type vort_sim_t

contains

  !> Arakawa (1966) 2nd-order Jacobian J_A = (J++ + J+x + Jx+)/3 on periodic grid.
  pure subroutine arakawa_jacobian_dp(psi, zeta, nx, ny, h, jac)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: psi(nx, ny), zeta(nx, ny), h
    real(dp), intent(out) :: jac(nx, ny)
    integer :: i, j, im, ip, jm, jp
    real(dp) :: inv_12h2, jpp, jpx, jxp

    inv_12h2 = 1.0_dp / (12.0_dp * h * h)
    do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, jpp, jpx, jxp)
      im = i - 1; if (im < 1) im = nx
      ip = i + 1; if (ip > nx) ip = 1
      jm = j - 1; if (jm < 1) jm = ny
      jp = j + 1; if (jp > ny) jp = 1

      jpp = (psi(ip, j) - psi(im, j)) * (zeta(i, jp) - zeta(i, jm)) - &
            (psi(i, jp) - psi(i, jm)) * (zeta(ip, j) - zeta(im, j))

      jpx = psi(ip, j) * (zeta(ip, jp) - zeta(ip, jm)) - &
            psi(im, j) * (zeta(im, jp) - zeta(im, jm)) - &
            psi(i, jp) * (zeta(ip, jp) - zeta(im, jp)) + &
            psi(i, jm) * (zeta(ip, jm) - zeta(im, jm))

      jxp = zeta(i, jp) * (psi(ip, jp) - psi(im, jp)) - &
            zeta(i, jm) * (psi(ip, jm) - psi(im, jm)) - &
            zeta(ip, j) * (psi(ip, jp) - psi(ip, jm)) + &
            zeta(im, j) * (psi(im, jp) - psi(im, jm))

      jac(i, j) = inv_12h2 * (jpp + jpx + jxp)
    end do
  end subroutine arakawa_jacobian_dp

  !> Standard 5-point doubly-periodic discrete Laplacian.
  pure subroutine periodic_laplacian_dp(a, nx, ny, h, lap)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: a(nx, ny), h
    real(dp), intent(out) :: lap(nx, ny)
    integer :: i, j, im, ip, jm, jp
    real(dp) :: inv_h2

    inv_h2 = 1.0_dp / (h * h)
    do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp)
      im = i - 1; if (im < 1) im = nx
      ip = i + 1; if (ip > nx) ip = 1
      jm = j - 1; if (jm < 1) jm = ny
      jp = j + 1; if (jp > ny) jp = 1
      lap(i, j) = inv_h2 * (a(im, j) + a(ip, j) + a(i, jm) + a(i, jp) - 4.0_dp * a(i, j))
    end do
  end subroutine periodic_laplacian_dp

  !> Build orthonormal real-DFT basis matrix T(n, n) and 1D 5-point eigenvalues.
  pure subroutine build_periodic_basis_dp(n, h, tmat, ev)
    integer, intent(in) :: n
    real(dp), intent(in) :: h
    real(dp), intent(out) :: tmat(n, n), ev(n)
    integer :: col, i, k, half
    real(dp) :: sc, ang

    tmat = 0.0_dp
    ev = 0.0_dp
    ! Mode k = 0 (constant).
    sc = 1.0_dp / sqrt(real(n, dp))
    do i = 1, n
      tmat(i, 1) = sc
    end do
    ev(1) = 0.0_dp

    col = 1
    half = (n - 1) / 2
    sc = sqrt(2.0_dp / real(n, dp))
    do k = 1, half
      col = col + 1
      do i = 1, n
        ang = 2.0_dp * PI_DP * real(k, dp) * real(i - 1, dp) / real(n, dp)
        tmat(i, col) = sc * cos(ang)
      end do
      ev(col) = -(4.0_dp / (h * h)) * sin(PI_DP * real(k, dp) / real(n, dp))**2

      col = col + 1
      do i = 1, n
        ang = 2.0_dp * PI_DP * real(k, dp) * real(i - 1, dp) / real(n, dp)
        tmat(i, col) = sc * sin(ang)
      end do
      ev(col) = ev(col - 1)
    end do

    if (mod(n, 2) == 0) then
      col = col + 1
      sc = 1.0_dp / sqrt(real(n, dp))
      do i = 1, n
        tmat(i, col) = sc * merge(1.0_dp, -1.0_dp, mod(i - 1, 2) == 0)
      end do
      ev(col) = -4.0_dp / (h * h)
    end if
  end subroutine build_periodic_basis_dp

  !> Initialize barotropic vorticity solver on [0, Lx] x [0, Ly] with cell size h = Ly/ny.
  subroutine vort_init(sim, nx, ny, ly, beta, nu, mu, dt, st)
    type(vort_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: ly, beta, nu, mu, dt
    type(status_t), intent(out) :: st
    real(dp), allocatable :: evx(:), evy(:)
    real(dp) :: lam
    integer :: i, j

    st = status_ok()
    if (nx < 8 .or. ny < 8 .or. nx > 4096 .or. ny > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'vort_init: nx, ny must be in 8..4096')
      return
    end if
    if (.not. (ieee_is_finite(ly) .and. ieee_is_finite(beta) .and. &
               ieee_is_finite(nu) .and. ieee_is_finite(mu) .and. ieee_is_finite(dt))) then
      st = status_fail(STAT_INVALID_ARG, 'vort_init: non-finite physics parameter')
      return
    end if
    if (ly < 1.0e-3_dp .or. ly > 1.0e6_dp .or. dt <= 0.0_dp .or. &
        nu < 0.0_dp .or. mu < 0.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'vort_init: invalid ly, dt, nu, or mu')
      return
    end if

    sim%nx = nx
    sim%ny = ny
    sim%ly = ly
    sim%h = ly / real(ny, dp)
    sim%lx = sim%h * real(nx, dp)
    sim%beta = beta
    sim%nu = nu
    sim%mu = mu
    sim%dt = dt
    sim%step_count = 0
    sim%sim_time = 0.0_dp

    sim%use_fft = fft_is_5smooth(nx) .and. fft_is_5smooth(ny)
    allocate(sim%zeta(nx, ny), sim%psi(nx, ny))
    allocate(sim%inv_lam(nx, ny))
    allocate(sim%k1(nx, ny), sim%k2(nx, ny), sim%k3(nx, ny), sim%k4(nx, ny))
    allocate(sim%ztmp(nx, ny), sim%w1(nx, ny), sim%w2(nx, ny))

    if (sim%use_fft) then
      call fft_plan_init(sim%plan_x, nx, st)
      if (status_is_ok(st)) call fft_plan_init(sim%plan_y, ny, st)
      if (.not. status_is_ok(st)) return
      allocate(sim%c_x1(nx, ny), sim%c_x2(nx, ny), sim%c_y1(ny, nx), sim%c_y2(ny, nx))
      do j = 1, ny
        do i = 1, nx
          if (i == 1 .and. j == 1) then
            sim%inv_lam(i, j) = 0.0_dp
          else
            lam = -(4.0_dp / (sim%h * sim%h)) * ( &
                 sin(PI_DP * real(i - 1, dp) / real(nx, dp))**2 + &
                 sin(PI_DP * real(j - 1, dp) / real(ny, dp))**2)
            sim%inv_lam(i, j) = 1.0_dp / lam
          end if
        end do
      end do
    else
      allocate(sim%tx(nx, nx), sim%tx_t(nx, nx), sim%ty(ny, ny), sim%ty_t(ny, ny))
      allocate(evx(nx), evy(ny))
      call build_periodic_basis_dp(nx, sim%h, sim%tx, evx)
      call build_periodic_basis_dp(ny, sim%h, sim%ty, evy)
      do j = 1, nx
        do i = 1, nx
          sim%tx_t(i, j) = sim%tx(j, i)
        end do
      end do
      do j = 1, ny
        do i = 1, ny
          sim%ty_t(i, j) = sim%ty(j, i)
        end do
      end do
      do j = 1, ny
        do i = 1, nx
          lam = evx(i) + evy(j)
          if (i == 1 .and. j == 1) then
            sim%inv_lam(i, j) = 0.0_dp
          else
            sim%inv_lam(i, j) = 1.0_dp / lam
          end if
        end do
      end do
      deallocate(evx, evy)
    end if

    sim%zeta = 0.0_dp
    sim%psi = 0.0_dp
  end subroutine vort_init

  subroutine vort_destroy(sim)
    type(vort_sim_t), intent(inout) :: sim
    if (allocated(sim%zeta)) deallocate(sim%zeta)
    if (allocated(sim%psi)) deallocate(sim%psi)
    if (allocated(sim%tx)) deallocate(sim%tx)
    if (allocated(sim%tx_t)) deallocate(sim%tx_t)
    if (allocated(sim%ty)) deallocate(sim%ty)
    if (allocated(sim%ty_t)) deallocate(sim%ty_t)
    if (allocated(sim%c_x1)) deallocate(sim%c_x1)
    if (allocated(sim%c_x2)) deallocate(sim%c_x2)
    if (allocated(sim%c_y1)) deallocate(sim%c_y1)
    if (allocated(sim%c_y2)) deallocate(sim%c_y2)
    call fft_plan_destroy(sim%plan_x)
    call fft_plan_destroy(sim%plan_y)
    if (allocated(sim%inv_lam)) deallocate(sim%inv_lam)
    if (allocated(sim%k1)) deallocate(sim%k1)
    if (allocated(sim%k2)) deallocate(sim%k2)
    if (allocated(sim%k3)) deallocate(sim%k3)
    if (allocated(sim%k4)) deallocate(sim%k4)
    if (allocated(sim%ztmp)) deallocate(sim%ztmp)
    if (allocated(sim%w1)) deallocate(sim%w1)
    if (allocated(sim%w2)) deallocate(sim%w2)
    sim%use_fft = .false.
  end subroutine vort_destroy

  !> Exact O(N log N) 5-smooth FFT periodic Poisson solve lap(psi_out) = zeta_in.
  pure subroutine solve_psi_fft(plan_x, plan_y, inv_lam, nx, ny, zeta_in, psi_out, c_x1, c_x2, c_y1, c_y2)
    type(fft_plan_t), intent(in) :: plan_x, plan_y
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: inv_lam(nx, ny), zeta_in(nx, ny)
    real(dp), intent(out) :: psi_out(nx, ny)
    complex(dp), intent(inout) :: c_x1(nx, ny), c_x2(nx, ny), c_y1(ny, nx), c_y2(ny, nx)
    integer :: i, j

    do concurrent (j = 1:ny, i = 1:nx)
      c_x1(i, j) = cmplx(zeta_in(i, j), 0.0_dp, kind=dp)
    end do
    do concurrent (j = 1:ny)
      call fft_exec_1d(plan_x, c_x1(:, j), c_x2(:, j), inverse=.false.)
    end do
    do concurrent (i = 1:nx, j = 1:ny)
      c_y1(j, i) = c_x1(i, j)
    end do
    do concurrent (i = 1:nx)
      call fft_exec_1d(plan_y, c_y1(:, i), c_y2(:, i), inverse=.false.)
    end do
    do concurrent (i = 1:nx, j = 1:ny)
      c_y1(j, i) = c_y1(j, i) * inv_lam(i, j)
    end do
    do concurrent (i = 1:nx)
      call fft_exec_1d(plan_y, c_y1(:, i), c_y2(:, i), inverse=.true.)
    end do
    do concurrent (j = 1:ny, i = 1:nx)
      c_x1(i, j) = c_y1(j, i)
    end do
    do concurrent (j = 1:ny)
      call fft_exec_1d(plan_x, c_x1(:, j), c_x2(:, j), inverse=.true.)
    end do
    do concurrent (j = 1:ny, i = 1:nx)
      psi_out(i, j) = real(c_x1(i, j), dp)
    end do
  end subroutine solve_psi_fft

  !> Alias-free spectral Poisson solve lap(psi_out) = zeta_in (zero mean).
  pure subroutine solve_psi_arrays(tx, tx_t, ty, ty_t, inv_lam, nx, ny, zeta_in, psi_out, w1, w2)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: tx(nx, nx), tx_t(nx, nx), ty(ny, ny), ty_t(ny, ny)
    real(dp), intent(in) :: inv_lam(nx, ny), zeta_in(nx, ny)
    real(dp), intent(out) :: psi_out(nx, ny), w1(nx, ny), w2(nx, ny)

    w1 = matmul(tx_t, zeta_in)
    w2 = matmul(w1, ty)
    w2 = w2 * inv_lam
    w1 = matmul(tx, w2)
    psi_out = matmul(w1, ty_t)
  end subroutine solve_psi_arrays

  !> Exact doubly-periodic spectral Poisson solve lap(psi) = zeta (zero mean).
  pure subroutine vort_solve_psi(sim)
    type(vort_sim_t), intent(inout) :: sim
    if (sim%use_fft) then
      call solve_psi_fft(sim%plan_x, sim%plan_y, sim%inv_lam, sim%nx, sim%ny, &
           sim%zeta, sim%psi, sim%c_x1, sim%c_x2, sim%c_y1, sim%c_y2)
    else
      call solve_psi_arrays(sim%tx, sim%tx_t, sim%ty, sim%ty_t, sim%inv_lam, &
           sim%nx, sim%ny, sim%zeta, sim%psi, sim%w1, sim%w2)
    end if
  end subroutine vort_solve_psi

  !> Compute RHS d(zeta)/dt = -J_A(psi, zeta) - beta * d(psi)/dx + nu * lap(zeta) - mu * zeta.
  pure subroutine vort_rhs_sim(sim, z_in, rhs_out)
    type(vort_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: z_in(sim%nx, sim%ny)
    real(dp), intent(out) :: rhs_out(sim%nx, sim%ny)
    integer :: i, j, im, ip, nx, ny
    real(dp) :: inv_2h, dpsidx

    nx = sim%nx; ny = sim%ny
    if (sim%use_fft) then
      call solve_psi_fft(sim%plan_x, sim%plan_y, sim%inv_lam, nx, ny, &
           z_in, sim%psi, sim%c_x1, sim%c_x2, sim%c_y1, sim%c_y2)
    else
      call solve_psi_arrays(sim%tx, sim%tx_t, sim%ty, sim%ty_t, sim%inv_lam, &
           nx, ny, z_in, sim%psi, sim%w1, sim%w2)
    end if
    call arakawa_jacobian_dp(sim%psi, z_in, nx, ny, sim%h, rhs_out)
    rhs_out = -rhs_out

    if (sim%beta /= 0.0_dp) then
      inv_2h = 0.5_dp / sim%h
      do concurrent (j = 1:ny, i = 1:nx) local(im, ip, dpsidx)
        im = i - 1; if (im < 1) im = nx
        ip = i + 1; if (ip > nx) ip = 1
        dpsidx = (sim%psi(ip, j) - sim%psi(im, j)) * inv_2h
        rhs_out(i, j) = rhs_out(i, j) - sim%beta * dpsidx
      end do
    end if

    if (sim%nu > 0.0_dp) then
      call periodic_laplacian_dp(z_in, nx, ny, sim%h, sim%w1)
      rhs_out = rhs_out + sim%nu * sim%w1
    end if

    if (sim%mu > 0.0_dp) then
      rhs_out = rhs_out - sim%mu * z_in
    end if
  end subroutine vort_rhs_sim

  !> Advance one classical RK4 step of the barotropic vorticity equation.
  pure subroutine vort_step(sim)
    type(vort_sim_t), intent(inout) :: sim
    real(dp) :: dt

    dt = sim%dt
    call vort_rhs_sim(sim, sim%zeta, sim%k1)
    sim%ztmp = sim%zeta + 0.5_dp * dt * sim%k1
    call vort_rhs_sim(sim, sim%ztmp, sim%k2)
    sim%ztmp = sim%zeta + 0.5_dp * dt * sim%k2
    call vort_rhs_sim(sim, sim%ztmp, sim%k3)
    sim%ztmp = sim%zeta + dt * sim%k3
    call vort_rhs_sim(sim, sim%ztmp, sim%k4)

    sim%zeta = sim%zeta + (dt / 6.0_dp) * (sim%k1 + 2.0_dp * sim%k2 + 2.0_dp * sim%k3 + sim%k4)
    call vort_solve_psi(sim)
    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + dt
  end subroutine vort_step

  !> Initialize a single Fourier Rossby mode zeta = amp * cos(kx*x + ky*y).
  subroutine vort_init_mode(sim, mkx, mky, amp)
    type(vort_sim_t), intent(inout) :: sim
    integer, intent(in) :: mkx, mky
    real(dp), intent(in) :: amp
    integer :: i, j
    real(dp) :: kx, ky, x, y

    kx = 2.0_dp * PI_DP * real(mkx, dp) / sim%lx
    ky = 2.0_dp * PI_DP * real(mky, dp) / sim%ly
    do j = 1, sim%ny
      y = real(j - 1, dp) * sim%h
      do i = 1, sim%nx
        x = real(i - 1, dp) * sim%h
        sim%zeta(i, j) = amp * cos(kx * x + ky * y)
      end do
    end do
    call vort_solve_psi(sim)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
  end subroutine vort_init_mode

  !> Initialize a localized zero-mean cyclonic Gaussian vortex (zeta > 0 at core)
  !> for the beta-drift oracle.
  subroutine vort_init_beta_vortex(sim, amp, r0)
    type(vort_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: amp, r0
    integer :: i, j
    real(dp) :: xc, yc, dx, dy, r2, r_eff, zmean

    r_eff = max(sim%h, abs(r0))
    xc = 0.5_dp * sim%lx
    yc = 0.5_dp * sim%ly
    do j = 1, sim%ny
      dy = (real(j - 1, dp) * sim%h) - yc
      if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
      if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
      do i = 1, sim%nx
        dx = (real(i - 1, dp) * sim%h) - xc
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        r2 = (dx * dx + dy * dy) / (r_eff * r_eff)
        sim%zeta(i, j) = amp * exp(-r2)
      end do
    end do
    zmean = pairwise_sum2d_dp(sim%zeta) / real(sim%nx * sim%ny, dp)
    sim%zeta = sim%zeta - zmean
    call vort_solve_psi(sim)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
  end subroutine vort_init_beta_vortex

  !> Initialize a visually rich multi-vortex beta-plane cyclone + Rossby wave
  !> interaction field for --preset cyclone.
  subroutine vort_init_cyclone_preset(sim)
    type(vort_sim_t), intent(inout) :: sim
    integer :: i, j
    real(dp) :: x, y, r1, r2, r3, r4, s0, zmean

    s0 = 0.13_dp * sim%ly
    do j = 1, sim%ny
      y = real(j - 1, dp) * sim%h
      do i = 1, sim%nx
        x = real(i - 1, dp) * sim%h
        r1 = ((x - 0.56_dp * sim%lx)**2 + (y - 0.44_dp * sim%ly)**2) / (s0 * s0)
        r2 = ((x - 0.34_dp * sim%lx)**2 + (y - 0.56_dp * sim%ly)**2) / ((0.85_dp * s0)**2)
        r3 = ((x - 0.72_dp * sim%lx)**2 + (y - 0.64_dp * sim%ly)**2) / ((0.95_dp * s0)**2)
        r4 = ((x - 0.24_dp * sim%lx)**2 + (y - 0.34_dp * sim%ly)**2) / ((0.80_dp * s0)**2)
        ! Primary cyclone core + companion eddies + gentle Rossby wave background.
        sim%zeta(i, j) = 5.5_dp * exp(-r1) + 3.2_dp * exp(-r2) - 2.6_dp * exp(-r3) - 2.0_dp * exp(-r4) + &
             0.55_dp * sin(2.0_dp * PI_DP * x / sim%lx) * cos(2.0_dp * PI_DP * y / sim%ly)
      end do
    end do
    zmean = pairwise_sum2d_dp(sim%zeta) / real(sim%nx * sim%ny, dp)
    sim%zeta = sim%zeta - zmean
    call vort_solve_psi(sim)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
  end subroutine vort_init_cyclone_preset

  !> Initialize a symmetric equal-sign Fujiwhara twin-cyclone pair (Fujiwhara 1921,
  !> Melander-Zabusky-McWilliams 1988) using steep super-Gaussian cores of radius r0
  !> separated by center-to-center distance d = sep_ratio * r0.
  !> Merges below critical d/r0 ~ 3.3 and co-orbits stably above.
  subroutine vort_init_fujiwhara_preset(sim, sep_ratio, amp_in)
    type(vort_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: sep_ratio, amp_in
    integer :: i, j
    real(dp) :: r0, d_sep, amp, x, y, xc1, xc2, yc, dx1, dx2, dy, r1_2, r2_2, zmean

    r0 = 0.085_dp * sim%ly
    d_sep = 2.5_dp * r0
    if (present(sep_ratio)) d_sep = max(1.2_dp, min(6.0_dp, sep_ratio)) * r0
    amp = 10.0_dp
    if (present(amp_in)) amp = amp_in

    xc1 = 0.5_dp * sim%lx - 0.5_dp * d_sep
    xc2 = 0.5_dp * sim%lx + 0.5_dp * d_sep
    yc  = 0.5_dp * sim%ly

    do j = 1, sim%ny
      y = real(j - 1, dp) * sim%h
      dy = y - yc
      if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
      if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
      do i = 1, sim%nx
        x = real(i - 1, dp) * sim%h
        dx1 = x - xc1
        if (dx1 >  0.5_dp * sim%lx) dx1 = dx1 - sim%lx
        if (dx1 < -0.5_dp * sim%lx) dx1 = dx1 + sim%lx
        dx2 = x - xc2
        if (dx2 >  0.5_dp * sim%lx) dx2 = dx2 - sim%lx
        if (dx2 < -0.5_dp * sim%lx) dx2 = dx2 + sim%lx
        r1_2 = (dx1 * dx1 + dy * dy) / (r0 * r0)
        r2_2 = (dx2 * dx2 + dy * dy) / (r0 * r0)
        sim%zeta(i, j) = amp * (exp(-r1_2 * r1_2) + exp(-r2_2 * r2_2))
      end do
    end do
    zmean = pairwise_sum2d_dp(sim%zeta) / real(sim%nx * sim%ny, dp)
    sim%zeta = sim%zeta - zmean
    call vort_solve_psi(sim)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
  end subroutine vort_init_fujiwhara_preset

  !> Inject a localized cyclonic eddy pulse into the vorticity field (live 'v' key).
  subroutine vort_inject_pulse(sim)
    type(vort_sim_t), intent(inout) :: sim
    integer :: i, j, slot
    real(dp) :: r0, xc, yc, dx, dy, r2, sgn, zmean

    r0 = 0.075_dp * sim%ly
    slot = mod(sim%step_count / 7 + 1, 4)
    select case (slot)
    case (0); xc = 0.35_dp * sim%lx; yc = 0.35_dp * sim%ly; sgn =  1.0_dp
    case (1); xc = 0.65_dp * sim%lx; yc = 0.65_dp * sim%ly; sgn =  1.0_dp
    case (2); xc = 0.35_dp * sim%lx; yc = 0.65_dp * sim%ly; sgn = -0.8_dp
    case default; xc = 0.65_dp * sim%lx; yc = 0.35_dp * sim%ly; sgn = 1.0_dp
    end select
    do j = 1, sim%ny
      dy = real(j - 1, dp) * sim%h - yc
      if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
      if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
      do i = 1, sim%nx
        dx = real(i - 1, dp) * sim%h - xc
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        r2 = (dx * dx + dy * dy) / (r0 * r0)
        sim%zeta(i, j) = sim%zeta(i, j) + sgn * 6.0_dp * exp(-r2)
      end do
    end do
    zmean = pairwise_sum2d_dp(sim%zeta) / real(sim%nx * sim%ny, dp)
    sim%zeta = sim%zeta - zmean
    call vort_solve_psi(sim)
  end subroutine vort_inject_pulse

  !> Drop a localized vortex at normalized top-down screen coordinates (gx, gy).
  pure subroutine vort_stir(sim, gx, gy, sgn)
    type(vort_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, sgn
    integer :: i, j
    real(dp) :: r0, xc, yc, dx, dy, r2, zmean

    if (.not. (ieee_is_finite(gx) .and. ieee_is_finite(gy) .and. ieee_is_finite(sgn))) return
    r0 = 0.065_dp * sim%ly
    xc = max(0.0_dp, min(1.0_dp, real(gx, dp))) * sim%lx
    yc = (1.0_dp - max(0.0_dp, min(1.0_dp, real(gy, dp)))) * sim%ly
    do j = 1, sim%ny
      dy = real(j - 1, dp) * sim%h - yc
      if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
      if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
      do i = 1, sim%nx
        dx = real(i - 1, dp) * sim%h - xc
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        r2 = (dx * dx + dy * dy) / (r0 * r0)
        if (r2 < 9.0_dp) sim%zeta(i, j) = sim%zeta(i, j) + real(sgn, dp) * 5.0_dp * exp(-r2)
      end do
    end do
    zmean = pairwise_sum2d_dp(sim%zeta) / real(sim%nx * sim%ny, dp)
    sim%zeta = sim%zeta - zmean
    call vort_solve_psi(sim)
  end subroutine vort_stir

  !> Compute discrete circulation, kinetic energy -0.5*sum(psi*zeta)*h^2, and enstrophy.
  pure subroutine vort_invariants(sim, circ, ke, enst)
    type(vort_sim_t), intent(in) :: sim
    real(dp), intent(out) :: circ, ke, enst
    real(dp) :: h2

    h2 = sim%h * sim%h
    circ = pairwise_sum2d_dp(sim%zeta) * h2
    ke   = -0.5_dp * pairwise_sum2d_dp(sim%psi * sim%zeta) * h2
    enst = 0.5_dp * pairwise_sum2d_dp(sim%zeta * sim%zeta) * h2
  end subroutine vort_invariants

  !> Compute positive-vorticity circular-mean centroid (xc, yc) in O(nx*ny).
  pure subroutine vort_centroid(sim, xc, yc)
    type(vort_sim_t), intent(in) :: sim
    real(dp), intent(out) :: xc, yc
    integer :: i, j
    real(dp) :: z_thresh, w, sw, cx, sx, cy, sy, tx, ty

    z_thresh = 0.2_dp * maxval(sim%zeta)
    sw = 0.0_dp; cx = 0.0_dp; sx = 0.0_dp; cy = 0.0_dp; sy = 0.0_dp
    do j = 1, sim%ny
      ty = 2.0_dp * PI_DP * real(j - 1, dp) / real(sim%ny, dp)
      do i = 1, sim%nx
        if (sim%zeta(i, j) > z_thresh) then
          tx = 2.0_dp * PI_DP * real(i - 1, dp) / real(sim%nx, dp)
          w = sim%zeta(i, j)**2
          sw = sw + w
          cx = cx + w * cos(tx)
          sx = sx + w * sin(tx)
          cy = cy + w * cos(ty)
          sy = sy + w * sin(ty)
        end if
      end do
    end do
    if (sw > 0.0_dp) then
      xc = modulo(atan2(sx, cx), 2.0_dp * PI_DP) * sim%lx / (2.0_dp * PI_DP)
      yc = modulo(atan2(sy, cy), 2.0_dp * PI_DP) * sim%ly / (2.0_dp * PI_DP)
    else
      xc = 0.5_dp * sim%lx
      yc = 0.5_dp * sim%ly
    end if
  end subroutine vort_centroid

  !> Build top-down [0, 1] display field mapping signed vorticity cleanly
  !> (diverging around 0.5 for anomaly theme, or luminous magnitude).
  pure subroutine vort_display_field(sim, out_field, signed_mode)
    type(vort_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_field(sim%nx, sim%ny)
    logical, intent(in), optional :: signed_mode
    integer :: i, j, ny, j_disp
    real(dp) :: zscale, v
    logical :: is_signed

    is_signed = .true.
    if (present(signed_mode)) is_signed = signed_mode
    ny = sim%ny
    zscale = max(0.5_dp, 0.55_dp * maxval(abs(sim%zeta)))
    do j = 1, ny
      j_disp = ny - j + 1
      do i = 1, sim%nx
        if (is_signed) then
          v = 0.5_dp + 0.5_dp * tanh(sim%zeta(i, j) / zscale)
        else
          v = 1.0_dp - exp(-1.6_dp * abs(sim%zeta(i, j)) / zscale)
        end if
        out_field(i, j_disp) = real(max(0.0_dp, min(1.0_dp, v)), sp)
      end do
    end do
  end subroutine vort_display_field

  pure function vort_checksum(sim) result(h)
    type(vort_sim_t), intent(in) :: sim
    integer(i64) :: h
    h = bit_checksum_dp(sim%zeta)
  end function vort_checksum

end module swirltran_vorticity
