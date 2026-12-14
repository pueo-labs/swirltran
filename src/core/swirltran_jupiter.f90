!> Wave 22 2D planetary geostrophic turbulence & Jupiter banded zonal jets + Great Red Spot
!> solver on a doubly periodic beta-plane (Rhines 1975 / Williams 1978 / Vallis 2017).
!>
!> 100% standard Fortran 2018, terminal-free, zero external libraries.
!> Evolves barotropic vorticity with Arakawa (1966) energy/enstrophy-conserving Jacobian,
!> classical RK4 advection + Rossby beta-drift, exact 2D real-DFT spectral Poisson solve,
!> and exact unconditionally stable spectral exponential biharmonic hyperviscosity + Ekman drag:
!>   dzeta/dt + J(psi, zeta) + beta * dpsi/dx = -r_drag * zeta - nu4 * lap^2(zeta)
!>   lap(psi) = zeta
!>
!> Verified against:
!>   1. Exact spectral biharmonic eigenmode damping exp(-(r + nu4 * K^4) * t)
!>   2. Spontaneous Rhines (1975) zonostrophic jet emergence from isotropic turbulence
!>      (E_u / E_total surges for beta > 0 vs stays ~0.50 for beta = 0 control)
!>   3. Great Red Spot coherent vortex survival and bit-exact determinism.
module swirltran_jupiter
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum2d_dp, bit_checksum_dp
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform64
  use swirltran_fft, only: fft_plan_t, fft_is_5smooth, fft_plan_init, fft_plan_destroy, fft_exec_1d
  implicit none
  private

  public :: jupiter_sim_t, jupiter_diag_t
  public :: jupiter_init, jupiter_destroy
  public :: jupiter_init_eigenmode, jupiter_init_isotropic, jupiter_init_great_red_spot
  public :: jupiter_step, jupiter_inject_storm, jupiter_stir
  public :: jupiter_diagnostics, jupiter_display_field, jupiter_checksum

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: jupiter_sim_t
    integer :: nx = 0
    integer :: ny = 0
    logical :: use_fft = .false.
    real(dp) :: h = 1.0_dp
    real(dp) :: lx = 6.283185307179586_dp
    real(dp) :: ly = 6.283185307179586_dp
    real(dp) :: beta = 35.0_dp
    real(dp) :: r_drag = 0.0_dp
    real(dp) :: nu4 = 1.0e-5_dp
    real(dp) :: dt = 0.005_dp
    real(dp) :: sim_time = 0.0_dp
    integer :: step_count = 0
    ! Preallocated O(N log N) 5-smooth FFT plans & buffers (or dense real-DFT fallback).
    type(fft_plan_t) :: plan_x, plan_y
    complex(dp), allocatable :: c_x1(:, :), c_x2(:, :), c_y1(:, :), c_y2(:, :), c_save(:, :)
    real(dp), allocatable :: tx(:, :), ty(:, :)
    real(dp), allocatable :: inv_lap(:, :), damp(:, :)
    real(dp), allocatable :: zeta(:, :), psi(:, :)
    real(dp), allocatable :: k1(:, :), k2(:, :), k3(:, :), k4(:, :)
    real(dp), allocatable :: ztmp(:, :), ptmp(:, :), wspec(:, :)
  end type jupiter_sim_t

  type :: jupiter_diag_t
    real(dp) :: ke_total = 0.0_dp
    real(dp) :: ke_zonal = 0.0_dp
    real(dp) :: ke_merid = 0.0_dp
    real(dp) :: zonal_frac = 0.5_dp
    real(dp) :: u_rms = 0.0_dp
    real(dp) :: k_rhines = 0.0_dp
    real(dp) :: enstrophy = 0.0_dp
    real(dp) :: max_abs_zeta = 0.0_dp
  end type jupiter_diag_t

contains

  !> Build orthonormal real-DFT basis matrix T(n, n) for periodic dimension n
  !> and return corresponding discrete Laplacian 1D eigenvalues eig1d(n) >= 0.
  pure subroutine build_real_dft_basis(n, h, tmat, eig1d)
    integer, intent(in) :: n
    real(dp), intent(in) :: h
    real(dp), intent(out) :: tmat(n, n), eig1d(n)
    integer :: j, m, row, max_k
    real(dp) :: scale_c, ang, s

    tmat = 0.0_dp
    eig1d = 0.0_dp
    ! Mode 1: DC constant mode (k = 0).
    tmat(1, :) = 1.0_dp / sqrt(real(n, dp))
    eig1d(1) = 0.0_dp

    scale_c = sqrt(2.0_dp / real(n, dp))
    row = 1
    max_k = (n - 1) / 2
    do m = 1, max_k
      s = sin(PI_DP * real(m, dp) / real(n, dp))
      row = row + 1
      do j = 1, n
        ang = 2.0_dp * PI_DP * real(m * (j - 1), dp) / real(n, dp)
        tmat(row, j) = scale_c * cos(ang)
      end do
      eig1d(row) = 4.0_dp * s * s / (h * h)

      row = row + 1
      do j = 1, n
        ang = 2.0_dp * PI_DP * real(m * (j - 1), dp) / real(n, dp)
        tmat(row, j) = scale_c * sin(ang)
      end do
      eig1d(row) = 4.0_dp * s * s / (h * h)
    end do

    ! Nyquist mode when n is even (k = n/2).
    if (mod(n, 2) == 0 .and. row < n) then
      row = row + 1
      do j = 1, n
        tmat(row, j) = merge(1.0_dp, -1.0_dp, mod(j - 1, 2) == 0) / sqrt(real(n, dp))
      end do
      eig1d(row) = 4.0_dp / (h * h)
    end if
  end subroutine build_real_dft_basis

  subroutine jupiter_init(sim, nx, ny, ly, beta, r_drag, nu4, dt, st)
    type(jupiter_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: ly, beta, r_drag, nu4, dt
    type(status_t), intent(out) :: st
    real(dp), allocatable :: ex(:), ey(:)
    real(dp) :: k2, decay_arg
    integer :: i, j

    st = status_ok()
    if (.not. (ieee_is_finite(ly) .and. ieee_is_finite(beta) .and. &
               ieee_is_finite(r_drag) .and. ieee_is_finite(nu4) .and. &
               ieee_is_finite(dt))) then
      st = status_fail(STAT_INVALID_ARG, 'jupiter_init: non-finite physics parameter')
      return
    end if
    if (nx < 16 .or. ny < 16 .or. nx > 4096 .or. ny > 4096 .or. &
        ly < 1.0e-3_dp .or. ly > 1.0e6_dp .or. abs(beta) > 1.0e5_dp .or. &
        r_drag < 0.0_dp .or. r_drag > 1.0e4_dp .or. &
        nu4 < 0.0_dp .or. nu4 > 1.0e4_dp .or. dt <= 0.0_dp .or. dt > 10.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'jupiter_init: invalid grid or parameters')
      return
    end if

    sim%nx = nx; sim%ny = ny
    sim%ly = ly
    sim%h = ly / real(ny, dp)
    sim%lx = real(nx, dp) * sim%h
    sim%beta = beta
    sim%r_drag = r_drag
    sim%nu4 = nu4
    sim%dt = dt
    sim%sim_time = 0.0_dp
    sim%step_count = 0

    sim%use_fft = fft_is_5smooth(nx) .and. fft_is_5smooth(ny)
    allocate(sim%inv_lap(nx, ny), sim%damp(nx, ny))
    allocate(sim%zeta(nx, ny), sim%psi(nx, ny))
    allocate(sim%k1(nx, ny), sim%k2(nx, ny), sim%k3(nx, ny), sim%k4(nx, ny))
    allocate(sim%ztmp(nx, ny), sim%ptmp(nx, ny), sim%wspec(nx, ny))

    if (sim%use_fft) then
      call fft_plan_init(sim%plan_x, nx, st)
      if (status_is_ok(st)) call fft_plan_init(sim%plan_y, ny, st)
      if (.not. status_is_ok(st)) return
      allocate(sim%c_x1(nx, ny), sim%c_x2(nx, ny), sim%c_y1(ny, nx), sim%c_y2(ny, nx), sim%c_save(ny, nx))
      do j = 1, ny
        do i = 1, nx
          k2 = (4.0_dp / (sim%h * sim%h)) * ( &
               sin(PI_DP * real(i - 1, dp) / real(nx, dp))**2 + &
               sin(PI_DP * real(j - 1, dp) / real(ny, dp))**2)
          if (i == 1 .and. j == 1) then
            sim%inv_lap(i, j) = 0.0_dp
          else
            sim%inv_lap(i, j) = -1.0_dp / k2
          end if
          decay_arg = (r_drag + nu4 * k2 * k2) * dt
          if (decay_arg > 700.0_dp) then
            sim%damp(i, j) = 0.0_dp
          else
            sim%damp(i, j) = exp(-decay_arg)
          end if
        end do
      end do
    else
      allocate(sim%tx(nx, nx), sim%ty(ny, ny))
      allocate(ex(nx), ey(ny))
      call build_real_dft_basis(nx, sim%h, sim%tx, ex)
      call build_real_dft_basis(ny, sim%h, sim%ty, ey)
      do j = 1, ny
        do i = 1, nx
          k2 = ex(i) + ey(j)
          if (i == 1 .and. j == 1) then
            sim%inv_lap(i, j) = 0.0_dp
          else
            sim%inv_lap(i, j) = -1.0_dp / k2
          end if
          decay_arg = (r_drag + nu4 * k2 * k2) * dt
          if (decay_arg > 700.0_dp) then
            sim%damp(i, j) = 0.0_dp
          else
            sim%damp(i, j) = exp(-decay_arg)
          end if
        end do
      end do
      deallocate(ex, ey)
    end if

    sim%zeta = 0.0_dp
    sim%psi = 0.0_dp
    sim%k1 = 0.0_dp; sim%k2 = 0.0_dp; sim%k3 = 0.0_dp; sim%k4 = 0.0_dp
    sim%ztmp = 0.0_dp; sim%ptmp = 0.0_dp; sim%wspec = 0.0_dp
  end subroutine jupiter_init

  subroutine jupiter_destroy(sim)
    type(jupiter_sim_t), intent(inout) :: sim
    if (allocated(sim%tx)) deallocate(sim%tx)
    if (allocated(sim%ty)) deallocate(sim%ty)
    if (allocated(sim%c_x1)) deallocate(sim%c_x1)
    if (allocated(sim%c_x2)) deallocate(sim%c_x2)
    if (allocated(sim%c_y1)) deallocate(sim%c_y1)
    if (allocated(sim%c_y2)) deallocate(sim%c_y2)
    if (allocated(sim%c_save)) deallocate(sim%c_save)
    call fft_plan_destroy(sim%plan_x)
    call fft_plan_destroy(sim%plan_y)
    if (allocated(sim%inv_lap)) deallocate(sim%inv_lap)
    if (allocated(sim%damp)) deallocate(sim%damp)
    if (allocated(sim%zeta)) deallocate(sim%zeta)
    if (allocated(sim%psi)) deallocate(sim%psi)
    if (allocated(sim%k1)) deallocate(sim%k1)
    if (allocated(sim%k2)) deallocate(sim%k2)
    if (allocated(sim%k3)) deallocate(sim%k3)
    if (allocated(sim%k4)) deallocate(sim%k4)
    if (allocated(sim%ztmp)) deallocate(sim%ztmp)
    if (allocated(sim%ptmp)) deallocate(sim%ptmp)
    if (allocated(sim%wspec)) deallocate(sim%wspec)
    sim%use_fft = .false.
  end subroutine jupiter_destroy

  !> Exact periodic spectral Poisson solve lap(psi_out) = z_in (O(N log N) 5-smooth FFT or dense fallback).
  pure subroutine jupiter_solve_psi_sim(sim, z_in, psi_out)
    type(jupiter_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: z_in(sim%nx, sim%ny)
    real(dp), intent(out) :: psi_out(sim%nx, sim%ny)
    integer :: nx, ny, i, j

    nx = sim%nx; ny = sim%ny
    if (sim%use_fft) then
      do concurrent (j = 1:ny, i = 1:nx)
        sim%c_x1(i, j) = cmplx(z_in(i, j), 0.0_dp, kind=dp)
      end do
      do concurrent (j = 1:ny)
        call fft_exec_1d(sim%plan_x, sim%c_x1(:, j), sim%c_x2(:, j), inverse=.false.)
      end do
      do concurrent (i = 1:nx, j = 1:ny)
        sim%c_y1(j, i) = sim%c_x1(i, j)
      end do
      do concurrent (i = 1:nx)
        call fft_exec_1d(sim%plan_y, sim%c_y1(:, i), sim%c_y2(:, i), inverse=.false.)
      end do
      do concurrent (i = 1:nx, j = 1:ny)
        sim%c_y1(j, i) = sim%c_y1(j, i) * sim%inv_lap(i, j)
      end do
      do concurrent (i = 1:nx)
        call fft_exec_1d(sim%plan_y, sim%c_y1(:, i), sim%c_y2(:, i), inverse=.true.)
      end do
      do concurrent (j = 1:ny, i = 1:nx)
        sim%c_x1(i, j) = sim%c_y1(j, i)
      end do
      do concurrent (j = 1:ny)
        call fft_exec_1d(sim%plan_x, sim%c_x1(:, j), sim%c_x2(:, j), inverse=.true.)
      end do
      do concurrent (j = 1:ny, i = 1:nx)
        psi_out(i, j) = real(sim%c_x1(i, j), dp)
      end do
    else
      sim%wspec = matmul(sim%tx, z_in)
      psi_out = matmul(sim%wspec, transpose(sim%ty))
      psi_out = psi_out * sim%inv_lap
      sim%wspec = matmul(transpose(sim%tx), psi_out)
      psi_out = matmul(sim%wspec, sim%ty)
    end if
  end subroutine jupiter_solve_psi_sim

  !> Exact spectral biharmonic hyperviscosity + Ekman drag + Poisson solve in one round-trip.
  pure subroutine jupiter_damp_and_solve_sim(sim)
    type(jupiter_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j

    nx = sim%nx; ny = sim%ny
    if (sim%use_fft) then
      do concurrent (j = 1:ny, i = 1:nx)
        sim%c_x1(i, j) = cmplx(sim%zeta(i, j), 0.0_dp, kind=dp)
      end do
      do concurrent (j = 1:ny)
        call fft_exec_1d(sim%plan_x, sim%c_x1(:, j), sim%c_x2(:, j), inverse=.false.)
      end do
      do concurrent (i = 1:nx, j = 1:ny)
        sim%c_y1(j, i) = sim%c_x1(i, j)
      end do
      do concurrent (i = 1:nx)
        call fft_exec_1d(sim%plan_y, sim%c_y1(:, i), sim%c_y2(:, i), inverse=.false.)
      end do
      do concurrent (i = 1:nx, j = 1:ny)
        sim%c_y1(j, i) = sim%c_y1(j, i) * sim%damp(i, j)
        sim%c_save(j, i) = sim%c_y1(j, i) * sim%inv_lap(i, j)
      end do
      do concurrent (i = 1:nx)
        call fft_exec_1d(sim%plan_y, sim%c_y1(:, i), sim%c_y2(:, i), inverse=.true.)
      end do
      do concurrent (j = 1:ny, i = 1:nx)
        sim%c_x1(i, j) = sim%c_y1(j, i)
      end do
      do concurrent (j = 1:ny)
        call fft_exec_1d(sim%plan_x, sim%c_x1(:, j), sim%c_x2(:, j), inverse=.true.)
      end do
      do concurrent (j = 1:ny, i = 1:nx)
        sim%zeta(i, j) = real(sim%c_x1(i, j), dp)
      end do
      do concurrent (i = 1:nx)
        call fft_exec_1d(sim%plan_y, sim%c_save(:, i), sim%c_y2(:, i), inverse=.true.)
      end do
      do concurrent (j = 1:ny, i = 1:nx)
        sim%c_x1(i, j) = sim%c_save(j, i)
      end do
      do concurrent (j = 1:ny)
        call fft_exec_1d(sim%plan_x, sim%c_x1(:, j), sim%c_x2(:, j), inverse=.true.)
      end do
      do concurrent (j = 1:ny, i = 1:nx)
        sim%psi(i, j) = real(sim%c_x1(i, j), dp)
      end do
    else
      sim%wspec = matmul(sim%tx, sim%zeta)
      sim%psi = matmul(sim%wspec, transpose(sim%ty))
      sim%psi = sim%psi * sim%damp
      sim%wspec = matmul(transpose(sim%tx), sim%psi)
      sim%zeta = matmul(sim%wspec, sim%ty)
      sim%psi = sim%psi * sim%inv_lap
      sim%wspec = matmul(transpose(sim%tx), sim%psi)
      sim%psi = matmul(sim%wspec, sim%ty)
    end if
  end subroutine jupiter_damp_and_solve_sim

  !> Doubly periodic Arakawa (1966) 2nd-order Jacobian + Rossby beta-plane advection.
  pure subroutine jupiter_rhs(zeta, psi, nx, ny, h, beta, dz)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: zeta(nx, ny), psi(nx, ny), h, beta
    real(dp), intent(out) :: dz(nx, ny)
    integer :: i, j, im, ip, jm, jp
    real(dp) :: inv2h, inv12h2
    real(dp) :: pmx, ppx, pmy, ppy, pmm, ppm, pmp, ppp
    real(dp) :: zmx, zpx, zmy, zpy, zmm, zpm, zmp, zpp
    real(dp) :: jpp, jpx, jxp, jac, dpsi_dx

    inv2h = 0.5_dp / h
    inv12h2 = 1.0_dp / (12.0_dp * h * h)

    do concurrent (j = 1:ny, i = 1:nx) local( &
         im, ip, jm, jp, pmx, ppx, pmy, ppy, pmm, ppm, pmp, ppp, &
         zmx, zpx, zmy, zpy, zmm, zpm, zmp, zpp, jpp, jpx, jxp, jac, dpsi_dx)
      im = merge(nx, i - 1, i == 1)
      ip = merge(1, i + 1, i == nx)
      jm = merge(ny, j - 1, j == 1)
      jp = merge(1, j + 1, j == ny)

      pmx = psi(im, j);  ppx = psi(ip, j)
      pmy = psi(i, jm);  ppy = psi(i, jp)
      pmm = psi(im, jm); ppm = psi(ip, jm)
      pmp = psi(im, jp); ppp = psi(ip, jp)

      zmx = zeta(im, j);  zpx = zeta(ip, j)
      zmy = zeta(i, jm);  zpy = zeta(i, jp)
      zmm = zeta(im, jm); zpm = zeta(ip, jm)
      zmp = zeta(im, jp); zpp = zeta(ip, jp)

      jpp = (ppx - pmx) * (zpy - zmy) - (ppy - pmy) * (zpx - zmx)
      jpx = ppx * (zpp - zpm) - pmx * (zmp - zmm) - &
            ppy * (zpp - zmp) + pmy * (zpm - zmm)
      jxp = zpy * (ppp - pmp) - zmy * (ppm - pmm) - &
            zpx * (ppp - ppm) + zmx * (pmp - pmm)
      jac = (jpp + jpx + jxp) * inv12h2
      dpsi_dx = (ppx - pmx) * inv2h
      dz(i, j) = -jac - beta * dpsi_dx
    end do
  end subroutine jupiter_rhs

  !> Advance one step: classical RK4 for Arakawa + beta, followed by exact spectral
  !> exponential biharmonic hyperviscosity & Ekman drag.
  pure subroutine jupiter_step(sim)
    type(jupiter_sim_t), intent(inout) :: sim
    real(dp) :: dt

    dt = sim%dt
    call jupiter_rhs(sim%zeta, sim%psi, sim%nx, sim%ny, sim%h, sim%beta, sim%k1)

    sim%ztmp = sim%zeta + 0.5_dp * dt * sim%k1
    call jupiter_solve_psi_sim(sim, sim%ztmp, sim%ptmp)
    call jupiter_rhs(sim%ztmp, sim%ptmp, sim%nx, sim%ny, sim%h, sim%beta, sim%k2)

    sim%ztmp = sim%zeta + 0.5_dp * dt * sim%k2
    call jupiter_solve_psi_sim(sim, sim%ztmp, sim%ptmp)
    call jupiter_rhs(sim%ztmp, sim%ptmp, sim%nx, sim%ny, sim%h, sim%beta, sim%k3)

    sim%ztmp = sim%zeta + dt * sim%k3
    call jupiter_solve_psi_sim(sim, sim%ztmp, sim%ptmp)
    call jupiter_rhs(sim%ztmp, sim%ptmp, sim%nx, sim%ny, sim%h, sim%beta, sim%k4)

    sim%zeta = sim%zeta + (dt / 6.0_dp) * (sim%k1 + 2.0_dp * sim%k2 + 2.0_dp * sim%k3 + sim%k4)
    call jupiter_damp_and_solve_sim(sim)
    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + dt
  end subroutine jupiter_step

  !> Seed a single Fourier eigenmode cos(kx*x)*cos(ky*y) for exact biharmonic damping oracle.
  subroutine jupiter_init_eigenmode(sim, mx, my, amp)
    type(jupiter_sim_t), intent(inout) :: sim
    integer, intent(in) :: mx, my
    real(dp), intent(in) :: amp
    integer :: i, j
    real(dp) :: x, y

    do j = 1, sim%ny
      y = real(j - 1, dp) * sim%h
      do i = 1, sim%nx
        x = real(i - 1, dp) * sim%h
        sim%zeta(i, j) = amp * cos(2.0_dp * PI_DP * real(mx, dp) * x / sim%lx) * &
                               cos(2.0_dp * PI_DP * real(my, dp) * y / sim%ly)
      end do
    end do
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    call jupiter_solve_psi_sim(sim, sim%zeta, sim%psi)
  end subroutine jupiter_init_eigenmode

  !> Seed strictly isotropic random-phase mid-wavenumber turbulence (E_u / E_total ~ 0.50)
  !> to demonstrate spontaneous Rhines (1975) zonostrophic jet emergence on a beta-plane.
  subroutine jupiter_init_isotropic(sim, seed, amp)
    type(jupiter_sim_t), intent(inout) :: sim
    integer(i64), intent(in) :: seed
    real(dp), intent(in) :: amp
    type(rng_t) :: rng
    integer :: i, j, kx, ky
    real(dp) :: kmag, ph, x, y, r1, w_k, zmean

    call rng_seed(rng, seed)
    sim%zeta = 0.0_dp
    do ky = -9, 9
      do kx = 0, 9
        if (kx == 0 .and. ky <= 0) cycle
        kmag = hypot(real(kx, dp) * (sim%ly / sim%lx), real(ky, dp))
        if (kmag < 4.5_dp .or. kmag > 8.5_dp) cycle
        call rng_uniform64(rng, r1)
        ph = 2.0_dp * PI_DP * r1
        w_k = amp * exp(-0.25_dp * (kmag - 6.5_dp)**2)
        do j = 1, sim%ny
          y = real(j - 1, dp) * sim%h
          do i = 1, sim%nx
            x = real(i - 1, dp) * sim%h
            sim%zeta(i, j) = sim%zeta(i, j) + w_k * cos( &
                 2.0_dp * PI_DP * (real(kx, dp) * x / sim%lx + real(ky, dp) * y / sim%ly) + ph)
          end do
        end do
      end do
    end do
    zmean = pairwise_sum2d_dp(sim%zeta) / real(sim%nx * sim%ny, dp)
    sim%zeta = sim%zeta - zmean
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    call jupiter_solve_psi_sim(sim, sim%zeta, sim%psi)
  end subroutine jupiter_init_isotropic

  !> Seed Jupiter's alternating banded zonal jets + anticyclonic Great Red Spot oval
  !> + Oval BA + northern cyclonic barge, each embedded in matching-sign background
  !> zonal shear (Marcus 1988) plus Rossby-wave eddies for glowing cloud festoons.
  subroutine jupiter_init_great_red_spot(sim, seed)
    type(jupiter_sim_t), intent(inout) :: sim
    integer(i64), intent(in) :: seed
    type(rng_t) :: rng
    integer :: i, j, m
    real(dp) :: x, y, y_n, dx, dy, r2, zmean, ph, r1, kx, ky

    call rng_seed(rng, seed)
    sim%zeta = 0.0_dp
    do j = 1, sim%ny
      y = real(j - 1, dp) * sim%h
      y_n = 2.0_dp * PI_DP * y / sim%ly
      do i = 1, sim%nx
        x = real(i - 1, dp) * sim%h
        ! 1. Alternating Jovian zonal shear bands (strictly periodic for any ly).
        !    sin(3*y_n) > 0 anticyclonic zones center at y/ly = 0.083, 0.417, 0.750.
        sim%zeta(i, j) = 5.2_dp * sin(3.0_dp * y_n) + 1.6_dp * sin(6.0_dp * y_n + 0.35_dp)

        ! 2. Iconic anticyclonic Great Red Spot (22 S, zeta > 0 for f < 0) embedded cleanly
        !    inside the southern subtropical anticyclonic shear zone (y/ly = 0.417).
        dx = x - 0.38_dp * sim%lx
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        dy = y - 0.417_dp * sim%ly
        if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
        if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
        r2 = (dx / (0.11_dp * sim%lx))**2 + (dy / (0.072_dp * sim%ly))**2
        if (r2 < 5.0_dp) sim%zeta(i, j) = sim%zeta(i, j) + 14.0_dp * exp(-r2 * r2)

        ! 3. Companion anticyclonic Oval BA (33 S, zeta > 0) in adjacent southern zone (y/ly = 0.083).
        dx = x - 0.74_dp * sim%lx
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        dy = y - 0.083_dp * sim%ly
        if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
        if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
        r2 = (dx / (0.068_dp * sim%lx))**2 + (dy / (0.052_dp * sim%ly))**2
        if (r2 < 5.0_dp) sim%zeta(i, j) = sim%zeta(i, j) + 10.0_dp * exp(-r2 * r2)

        ! 4. Northern cyclonic brown barge (zeta < 0) in northern cyclonic belt (y/ly = 0.583).
        dx = x - 0.68_dp * sim%lx
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        dy = y - 0.583_dp * sim%ly
        if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
        if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
        r2 = (dx / (0.065_dp * sim%lx))**2 + (dy / (0.048_dp * sim%ly))**2
        if (r2 < 5.0_dp) sim%zeta(i, j) = sim%zeta(i, j) - 9.0_dp * exp(-r2 * r2)
      end do
    end do

    ! 4. Fine-scale Rossby turbulence perturbations to spark shear-band billows & festoons.
    do m = 1, 14
      call rng_uniform64(rng, r1); ph = 2.0_dp * PI_DP * r1
      kx = real(2 + mod(m * 3, 7), dp)
      ky = real(2 + mod(m * 5, 7), dp)
      do j = 1, sim%ny
        y = real(j - 1, dp) * sim%h
        do i = 1, sim%nx
          x = real(i - 1, dp) * sim%h
          sim%zeta(i, j) = sim%zeta(i, j) + 0.55_dp * cos( &
               2.0_dp * PI_DP * (kx * x / sim%lx + ky * y / sim%ly) + ph)
        end do
      end do
    end do

    zmean = pairwise_sum2d_dp(sim%zeta) / real(sim%nx * sim%ny, dp)
    sim%zeta = sim%zeta - zmean
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    call jupiter_solve_psi_sim(sim, sim%zeta, sim%psi)
  end subroutine jupiter_init_great_red_spot

  !> Erupt a fresh white-oval storm vortex along the equatorial Jovian band.
  subroutine jupiter_inject_storm(sim)
    type(jupiter_sim_t), intent(inout) :: sim
    integer :: i, j
    real(dp) :: x, y, x0, y0, dx, dy, r2, sgn, zmean

    x0 = modulo(0.18_dp * sim%lx + 0.19_dp * sim%lx * real(mod(sim%step_count, 5), dp), sim%lx)
    y0 = merge(0.52_dp, 0.25_dp, mod(sim%step_count, 2) == 0) * sim%ly
    sgn = merge(1.0_dp, -1.0_dp, mod(sim%step_count, 2) == 0)
    do j = 1, sim%ny
      y = real(j - 1, dp) * sim%h
      do i = 1, sim%nx
        x = real(i - 1, dp) * sim%h
        dx = x - x0
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        dy = y - y0
        if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
        if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
        r2 = (dx / (0.06_dp * sim%lx))**2 + (dy / (0.05_dp * sim%ly))**2
        if (r2 < 9.0_dp) sim%zeta(i, j) = sim%zeta(i, j) + sgn * 8.5_dp * exp(-r2)
      end do
    end do
    zmean = pairwise_sum2d_dp(sim%zeta) / real(sim%nx * sim%ny, dp)
    sim%zeta = sim%zeta - zmean
    call jupiter_solve_psi_sim(sim, sim%zeta, sim%psi)
  end subroutine jupiter_inject_storm

  !> Interactive SGR 1006 mouse vortex stirring on Jupiter's cloud deck.
  pure subroutine jupiter_stir(sim, gx, gy, sign_in)
    type(jupiter_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, sign_in
    integer :: i, j
    real(dp) :: x, y, x0, y0, dx, dy, r2, sgn, zmean

    if (.not. (ieee_is_finite(gx) .and. ieee_is_finite(gy) .and. ieee_is_finite(sign_in))) return
    x0 = max(0.0_dp, min(1.0_dp, real(gx, dp))) * sim%lx
    y0 = (1.0_dp - max(0.0_dp, min(1.0_dp, real(gy, dp)))) * sim%ly
    sgn = max(-1.0_dp, min(1.0_dp, real(sign_in, dp)))
    do j = 1, sim%ny
      y = real(j - 1, dp) * sim%h
      do i = 1, sim%nx
        x = real(i - 1, dp) * sim%h
        dx = x - x0
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        dy = y - y0
        if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
        if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
        r2 = (dx / (0.055_dp * sim%lx))**2 + (dy / (0.045_dp * sim%ly))**2
        if (r2 < 9.0_dp) sim%zeta(i, j) = sim%zeta(i, j) + sgn * 6.5_dp * exp(-r2)
      end do
    end do
    zmean = pairwise_sum2d_dp(sim%zeta) / real(sim%nx * sim%ny, dp)
    sim%zeta = sim%zeta - zmean
    call jupiter_solve_psi_sim(sim, sim%zeta, sim%psi)
  end subroutine jupiter_stir

  !> Compute exact zonal vs meridional kinetic energy partition, Rhines wavenumber k_beta,
  !> and enstrophy using double-precision pairwise reductions.
  pure subroutine jupiter_diagnostics(sim, dg)
    type(jupiter_sim_t), intent(in) :: sim
    type(jupiter_diag_t), intent(out) :: dg
    real(dp), allocatable :: u2(:, :), v2(:, :), z2(:, :)
    real(dp) :: inv2h, u_loc, v_loc, area_inv
    integer :: i, j, im, ip, jm, jp

    allocate(u2(sim%nx, sim%ny), v2(sim%nx, sim%ny), z2(sim%nx, sim%ny))
    inv2h = 0.5_dp / sim%h
    do j = 1, sim%ny
      jm = merge(sim%ny, j - 1, j == 1)
      jp = merge(1, j + 1, j == sim%ny)
      do i = 1, sim%nx
        im = merge(sim%nx, i - 1, i == 1)
        ip = merge(1, i + 1, i == sim%nx)
        u_loc = -(sim%psi(i, jp) - sim%psi(i, jm)) * inv2h
        v_loc =  (sim%psi(ip, j) - sim%psi(im, j)) * inv2h
        u2(i, j) = 0.5_dp * u_loc * u_loc
        v2(i, j) = 0.5_dp * v_loc * v_loc
        z2(i, j) = 0.5_dp * sim%zeta(i, j) * sim%zeta(i, j)
      end do
    end do

    area_inv = 1.0_dp / real(sim%nx * sim%ny, dp)
    dg%ke_zonal = pairwise_sum2d_dp(u2) * area_inv
    dg%ke_merid = pairwise_sum2d_dp(v2) * area_inv
    dg%ke_total = dg%ke_zonal + dg%ke_merid
    if (dg%ke_total > 1.0e-30_dp) then
      dg%zonal_frac = dg%ke_zonal / dg%ke_total
    else
      dg%zonal_frac = 0.5_dp
    end if
    dg%u_rms = sqrt(2.0_dp * max(0.0_dp, dg%ke_total))
    if (dg%u_rms > 1.0e-12_dp .and. abs(sim%beta) > 0.0_dp) then
      dg%k_rhines = sqrt(abs(sim%beta) / (2.0_dp * dg%u_rms))
    else
      dg%k_rhines = 0.0_dp
    end if
    dg%enstrophy = pairwise_sum2d_dp(z2) * area_inv
    dg%max_abs_zeta = maxval(abs(sim%zeta))
    deallocate(u2, v2, z2)
  end subroutine jupiter_diagnostics

  !> Map Jovian banded vorticity & Great Red Spot cloud filaments to [0, 1] (north-up).
  pure subroutine jupiter_display_field(sim, disp, signed_mode)
    type(jupiter_sim_t), intent(in) :: sim
    real(sp), intent(out) :: disp(sim%nx, sim%ny)
    logical, intent(in), optional :: signed_mode
    integer :: i, j, jd, jm, jp
    real(dp) :: inv2h, u_loc, z_val, scale_z, band_glow, val
    logical :: is_signed

    is_signed = .false.
    if (present(signed_mode)) is_signed = signed_mode
    inv2h = 0.5_dp / sim%h
    scale_z = max(6.0_dp, 0.72_dp * maxval(abs(sim%zeta)))

    do j = 1, sim%ny
      jd = sim%ny - j + 1
      jm = merge(sim%ny, j - 1, j == 1)
      jp = merge(1, j + 1, j == sim%ny)
      do i = 1, sim%nx
        z_val = sim%zeta(i, j) / scale_z
        if (is_signed) then
          val = 0.5_dp + 0.5_dp * tanh(1.4_dp * z_val)
        else
          ! Combine glowing anticyclonic Great Red Spot core + banded zonal jet shear sheen.
          u_loc = -(sim%psi(i, jp) - sim%psi(i, jm)) * inv2h
          band_glow = 0.22_dp + 0.28_dp * tanh(0.85_dp * u_loc)
          val = band_glow + 0.55_dp * tanh(1.35_dp * abs(z_val))
          if (z_val > 0.35_dp) val = val + 0.24_dp * tanh(1.8_dp * (z_val - 0.35_dp))
        end if
        disp(i, jd) = real(max(0.0_dp, min(1.0_dp, val)), sp)
      end do
    end do
  end subroutine jupiter_display_field

  pure function jupiter_checksum(sim) result(ck)
    type(jupiter_sim_t), intent(in) :: sim
    integer(i64) :: ck
    ck = bit_checksum_dp(sim%zeta)
  end function jupiter_checksum

end module swirltran_jupiter
