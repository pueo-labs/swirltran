!> Wave 6 second solver: D2Q9 + D2Q5 thermal Lattice Boltzmann Method (Kernel K12).
!>
!> Implements a pull-fused SoA D2Q9 BGK fluid lattice f(nx, ny, 0:8) coupled to
!> a D2Q5 advection-diffusion temperature lattice g(nx, ny, 0:4) via Guo (2002)
!> body forcing for Boussinesq buoyancy and pressure-driven channel flow.
!>
!> Supports periodic, halfway bounce-back channel, and free-slip / Dirichlet-T
!> thermal cavity boundary conditions (plus optional solid obstacle masks), in
!> real64 for exact verification oracles and real32/real64 for the multi-variant
!> (explicit_loop, whole_array, do_concurrent) MLUPS benchmark.
!> See docs/math/weather-and-lbm.md.
module swirltran_lbm
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform32
  use swirltran_reduce, only: pairwise_sum2d_dp, bit_checksum_dp
  implicit none
  private

  public :: LBM_BC_PERIODIC, LBM_BC_CHANNEL, LBM_BC_CAVITY_THERMAL
  public :: CX9, CY9, W9, OPP9, CX5, CY5, W5, OPP5
  public :: lbm_sim_t
  public :: lbm_eq9_dp, lbm_eq5_dp
  public :: lbm_init, lbm_destroy
  public :: lbm_init_taylor_green, lbm_init_poiseuille
  public :: lbm_init_rb_eigenmode, lbm_init_thermal_plumes
  public :: lbm_step, lbm_macro_fields, lbm_display_field, lbm_checksum
  public :: lbm_total_mass, lbm_total_momentum, lbm_kinetic_energy
  public :: lbm_bench_step_sp, lbm_bench_step_dp
  public :: lbm_bundled_ldx, lbm_bench_step_bundled_sp
  public :: lbm_bench_step_aa_sp, lbm_aa_unpack_dp

  integer, parameter :: LBM_BC_PERIODIC       = 0
  integer, parameter :: LBM_BC_CHANNEL        = 1
  integer, parameter :: LBM_BC_CAVITY_THERMAL = 2

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  ! D2Q9 lattice directions: 0 rest, 1..4 cardinal, 5..8 diagonal.
  integer, parameter :: CX9(0:8)   = [0,  1,  0, -1,  0,  1, -1, -1,  1]
  integer, parameter :: CY9(0:8)   = [0,  0,  1,  0, -1,  1,  1, -1, -1]
  integer, parameter :: OPP9(0:8)  = [0,  3,  4,  1,  2,  7,  8,  5,  6]
  integer, parameter :: FLIPX(0:8) = [0,  3,  2,  1,  4,  6,  5,  8,  7]
  integer, parameter :: FLIPY(0:8) = [0,  1,  4,  3,  2,  8,  7,  6,  5]
  real(dp), parameter :: W9(0:8) = [ &
       4.0_dp / 9.0_dp, &
       1.0_dp / 9.0_dp, 1.0_dp / 9.0_dp, 1.0_dp / 9.0_dp, 1.0_dp / 9.0_dp, &
       1.0_dp / 36.0_dp, 1.0_dp / 36.0_dp, 1.0_dp / 36.0_dp, 1.0_dp / 36.0_dp ]

  ! D2Q5 thermal lattice directions: 0 rest, 1..4 cardinal, cs^2 = 1/3.
  integer, parameter :: CX5(0:4)  = [0,  1,  0, -1,  0]
  integer, parameter :: CY5(0:4)  = [0,  0,  1,  0, -1]
  integer, parameter :: OPP5(0:4) = [0,  3,  4,  1,  2]
  real(dp), parameter :: W5(0:4) = [ &
       1.0_dp / 3.0_dp, &
       1.0_dp / 6.0_dp, 1.0_dp / 6.0_dp, 1.0_dp / 6.0_dp, 1.0_dp / 6.0_dp ]

  type :: lbm_sim_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: bc_mode = LBM_BC_PERIODIC
    integer :: step_count = 0
    integer(i64) :: seed = 42_i64
    type(rng_t) :: rng
    logical :: thermal_on = .false.
    real(dp) :: tau_f = 0.8_dp
    real(dp) :: tau_t = 0.8_dp
    real(dp) :: nu = 0.1_dp
    real(dp) :: kappa = 0.1_dp
    real(dp) :: fx_body = 0.0_dp
    real(dp) :: g_alpha = 0.0_dp
    real(dp) :: t_bot = 1.0_dp
    real(dp) :: t_top = 0.0_dp
    real(dp) :: t_ref = 0.5_dp
    ! SoA double buffers: contiguous 2D plane per discrete velocity.
    real(dp), allocatable :: f(:, :, :)
    real(dp), allocatable :: f_next(:, :, :)
    real(dp), allocatable :: g(:, :, :)
    real(dp), allocatable :: g_next(:, :, :)
    ! Macroscopic snapshots updated each step.
    real(dp), allocatable :: rho(:, :)
    real(dp), allocatable :: ux(:, :)
    real(dp), allocatable :: uy(:, :)
    real(dp), allocatable :: temp(:, :)
    ! Optional obstacle mask (1 = fluid, 0 = solid).
    integer, allocatable :: mask(:, :)
  end type lbm_sim_t

contains

  !> D2Q9 equilibrium distribution for a single cell.
  pure subroutine lbm_eq9_dp(rho, ux, uy, feq)
    real(dp), intent(in) :: rho, ux, uy
    real(dp), intent(out) :: feq(0:8)
    real(dp) :: u2, cu
    integer :: q

    u2 = 1.5_dp * (ux * ux + uy * uy)
    do q = 0, 8
      cu = 3.0_dp * (real(CX9(q), dp) * ux + real(CY9(q), dp) * uy)
      feq(q) = W9(q) * rho * (1.0_dp + cu + 0.5_dp * cu * cu - u2)
    end do
  end subroutine lbm_eq9_dp

  !> D2Q5 thermal equilibrium distribution for a single cell.
  pure subroutine lbm_eq5_dp(t_val, ux, uy, geq)
    real(dp), intent(in) :: t_val, ux, uy
    real(dp), intent(out) :: geq(0:4)
    real(dp) :: cu
    integer :: q

    do q = 0, 4
      cu = 3.0_dp * (real(CX5(q), dp) * ux + real(CY5(q), dp) * uy)
      geq(q) = W5(q) * t_val * (1.0_dp + cu)
    end do
  end subroutine lbm_eq5_dp

  !> Initialize LBM solver with validated relaxation times tau_f, tau_t > 0.5.
  subroutine lbm_init(sim, nx, ny, tau_f, bc_mode, st, thermal_on, tau_t, seed)
    type(lbm_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny, bc_mode
    real(dp), intent(in) :: tau_f
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: thermal_on
    real(dp), intent(in), optional :: tau_t
    integer(i64), intent(in), optional :: seed

    st = status_ok()
    if (nx < 4 .or. ny < 4 .or. nx > 4096 .or. ny > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'lbm_init: nx, ny must be in 4..4096')
      return
    end if
    if (.not. ieee_is_finite(tau_f)) then
      st = status_fail(STAT_INVALID_ARG, 'lbm_init: tau_f must be finite')
      return
    end if
    if (tau_f <= 0.502_dp .or. tau_f > 20.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'lbm_init: tau_f must be in (0.502, 20]')
      return
    end if
    if (bc_mode /= LBM_BC_PERIODIC .and. bc_mode /= LBM_BC_CHANNEL .and. &
         bc_mode /= LBM_BC_CAVITY_THERMAL) then
      st = status_fail(STAT_INVALID_ARG, 'lbm_init: invalid bc_mode')
      return
    end if

    sim%nx = nx
    sim%ny = ny
    sim%bc_mode = bc_mode
    sim%tau_f = tau_f
    sim%nu = (tau_f - 0.5_dp) / 3.0_dp
    sim%thermal_on = .false.
    if (present(thermal_on)) sim%thermal_on = thermal_on
    sim%tau_t = tau_f
    if (present(tau_t)) sim%tau_t = tau_t
    if (sim%thermal_on .or. present(tau_t)) then
      if (.not. ieee_is_finite(sim%tau_t)) then
        st = status_fail(STAT_INVALID_ARG, 'lbm_init: tau_t must be finite')
        return
      end if
      if (sim%tau_t <= 0.502_dp .or. sim%tau_t > 20.0_dp) then
        st = status_fail(STAT_INVALID_ARG, 'lbm_init: tau_t must be in (0.502, 20]')
        return
      end if
    end if
    sim%kappa = (sim%tau_t - 0.5_dp) / 3.0_dp
    sim%step_count = 0
    sim%fx_body = 0.0_dp
    sim%g_alpha = 0.0_dp
    sim%t_bot = 1.0_dp
    sim%t_top = 0.0_dp
    sim%t_ref = 0.5_dp
    sim%seed = 42_i64
    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)

    allocate(sim%f(nx, ny, 0:8), sim%f_next(nx, ny, 0:8))
    allocate(sim%rho(nx, ny), sim%ux(nx, ny), sim%uy(nx, ny), sim%mask(nx, ny))
    sim%mask = 1
    sim%rho = 1.0_dp
    sim%ux = 0.0_dp
    sim%uy = 0.0_dp
    ! Initialize to rest equilibrium (rho=1, u=0) so lbm_step never divides by zero.
    sim%f(:, :, 0) = W9(0); sim%f(:, :, 1) = W9(1); sim%f(:, :, 2) = W9(2)
    sim%f(:, :, 3) = W9(3); sim%f(:, :, 4) = W9(4); sim%f(:, :, 5) = W9(5)
    sim%f(:, :, 6) = W9(6); sim%f(:, :, 7) = W9(7); sim%f(:, :, 8) = W9(8)
    sim%f_next = sim%f
    if (sim%thermal_on) then
      allocate(sim%g(nx, ny, 0:4), sim%g_next(nx, ny, 0:4), sim%temp(nx, ny))
      sim%temp = 0.5_dp
      sim%g(:, :, 0) = W5(0) * 0.5_dp; sim%g(:, :, 1) = W5(1) * 0.5_dp
      sim%g(:, :, 2) = W5(2) * 0.5_dp; sim%g(:, :, 3) = W5(3) * 0.5_dp
      sim%g(:, :, 4) = W5(4) * 0.5_dp
      sim%g_next = sim%g
    end if
  end subroutine lbm_init

  subroutine lbm_destroy(sim)
    type(lbm_sim_t), intent(inout) :: sim
    if (allocated(sim%f)) deallocate(sim%f)
    if (allocated(sim%f_next)) deallocate(sim%f_next)
    if (allocated(sim%g)) deallocate(sim%g)
    if (allocated(sim%g_next)) deallocate(sim%g_next)
    if (allocated(sim%rho)) deallocate(sim%rho)
    if (allocated(sim%ux)) deallocate(sim%ux)
    if (allocated(sim%uy)) deallocate(sim%uy)
    if (allocated(sim%temp)) deallocate(sim%temp)
    if (allocated(sim%mask)) deallocate(sim%mask)
  end subroutine lbm_destroy

  !> Initialize doubly-periodic Taylor-Green vortex with consistent pressure density.
  subroutine lbm_init_taylor_green(sim, u0)
    type(lbm_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: u0
    integer :: i, j, nx, ny
    real(dp) :: kx, ky, x, y, ux0, uy0, rho0, feq(0:8), u0_s

    nx = sim%nx; ny = sim%ny
    u0_s = 0.0_dp
    if (ieee_is_finite(u0)) u0_s = max(-0.5_dp, min(0.5_dp, u0))
    kx = 2.0_dp * PI_DP / real(nx, dp)
    ky = 2.0_dp * PI_DP / real(ny, dp)
    sim%fx_body = 0.0_dp
    sim%g_alpha = 0.0_dp
    sim%step_count = 0

    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * ky
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * kx
        ux0 = -u0_s * cos(x) * sin(y)
        uy0 =  u0_s * sin(x) * cos(y)
        ! Consistent incompressible pressure perturbation p = -(u0^2/4)*(cos 2x + cos 2y), rho = 1 + 3*p.
        rho0 = 1.0_dp - 0.75_dp * u0_s * u0_s * (cos(2.0_dp * x) + cos(2.0_dp * y))
        sim%rho(i, j) = rho0
        sim%ux(i, j) = ux0
        sim%uy(i, j) = uy0
        call lbm_eq9_dp(rho0, ux0, uy0, feq)
        sim%f(i, j, 0:8) = feq
      end do
    end do
  end subroutine lbm_init_taylor_green

  !> Initialize Poiseuille channel from rest under uniform body force fx_body.
  subroutine lbm_init_poiseuille(sim, fx_body)
    type(lbm_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: fx_body
    integer :: i, j
    real(dp) :: feq(0:8)

    sim%fx_body = fx_body
    sim%g_alpha = 0.0_dp
    sim%step_count = 0
    call lbm_eq9_dp(1.0_dp, 0.0_dp, 0.0_dp, feq)
    do j = 1, sim%ny
      do i = 1, sim%nx
        sim%rho(i, j) = 1.0_dp
        sim%ux(i, j) = 0.0_dp
        sim%uy(i, j) = 0.0_dp
        sim%f(i, j, 0:8) = feq
      end do
    end do
  end subroutine lbm_init_poiseuille

  !> Initialize Rayleigh-Benard conduction + small m=1 eigenmode perturbation.
  subroutine lbm_init_rb_eigenmode(sim, ra, pr, eps_amp, mode_m)
    type(lbm_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: ra, pr, eps_amp
    integer, intent(in), optional :: mode_m
    integer :: i, j, nx, ny, m
    real(dp) :: x_n, z_n, t_lin, t_val, dtdz, a, ux0, uy0, aspect_w, rho0, k2_lat, w_amp
    real(dp) :: feq(0:8), geq(0:4)

    if (.not. sim%thermal_on .or. pr <= 0.0_dp) return
    m = 1
    if (present(mode_m)) m = max(1, mode_m)
    nx = sim%nx; ny = sim%ny
    aspect_w = real(nx, dp) / real(ny, dp)
    a = real(m, dp) * PI_DP / aspect_w

    sim%kappa = sim%nu / pr
    sim%tau_t = max(0.505_dp, 3.0_dp * sim%kappa + 0.5_dp)
    sim%kappa = (sim%tau_t - 0.5_dp) / 3.0_dp
    sim%g_alpha = ra * sim%nu * sim%kappa / (real(ny, dp)**3)
    sim%fx_body = 0.0_dp
    sim%t_bot = 1.0_dp
    sim%t_top = 0.0_dp
    sim%t_ref = 0.5_dp
    sim%step_count = 0

    dtdz = -1.0_dp / real(ny, dp)
    k2_lat = (a * a + PI_DP * PI_DP) / (real(ny, dp)**2)
    ! Divergence-free Stokes eigenmode velocity amplitude for fast settling.
    w_amp = eps_amp * sim%g_alpha * (a * a / (a * a + PI_DP * PI_DP)) / max(sim%nu * k2_lat, 1.0e-30_dp)
    do j = 1, ny
      z_n = (real(j, dp) - 0.5_dp) / real(ny, dp)
      t_lin = 1.0_dp - z_n
      ! Hydrostatic density balancing linear-conduction buoyancy g_alpha*(0.5 - z).
      rho0 = 1.0_dp + 3.0_dp * sim%g_alpha * real(ny, dp) * (0.5_dp * z_n - 0.5_dp * z_n * z_n - 1.0_dp / 12.0_dp)
      do i = 1, nx
        x_n = (real(i, dp) - 0.5_dp) / real(ny, dp)
        t_val = t_lin + eps_amp * cos(a * x_n) * sin(PI_DP * z_n)
        ux0 = -(PI_DP / a) * w_amp * sin(a * x_n) * cos(PI_DP * z_n)
        uy0 =  w_amp * cos(a * x_n) * sin(PI_DP * z_n)
        sim%rho(i, j) = rho0
        sim%ux(i, j) = ux0
        sim%uy(i, j) = uy0
        sim%temp(i, j) = t_val
        call lbm_eq9_dp(rho0, ux0, uy0, feq)
        sim%f(i, j, 0:8) = feq
        ! Include exact Chapman-Enskog non-equilibrium linear conduction term.
        call lbm_eq5_dp(t_val, ux0, uy0, geq)
        geq(2) = geq(2) - sim%tau_t * W5(2) * dtdz
        geq(4) = geq(4) + sim%tau_t * W5(4) * dtdz
        sim%g(i, j, 0:4) = geq
      end do
    end do
  end subroutine lbm_init_rb_eigenmode

  !> Initialize visually lively thermal plumes for --demo lbm / --solver lbm.
  subroutine lbm_init_thermal_plumes(sim, ra, pr, seed)
    type(lbm_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: ra, pr
    integer(i64), intent(in), optional :: seed
    integer :: i, j, nx, ny
    real(dp) :: x_f, z_n, t_val, dtdz, plume
    real(dp) :: feq(0:8), geq(0:4)
    real(sp) :: r

    if (.not. sim%thermal_on .or. pr <= 0.0_dp) return
    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)
    nx = sim%nx; ny = sim%ny
    sim%kappa = sim%nu / pr
    sim%tau_t = max(0.515_dp, 3.0_dp * sim%kappa + 0.5_dp)
    sim%kappa = (sim%tau_t - 0.5_dp) / 3.0_dp
    sim%g_alpha = ra * sim%nu * sim%kappa / (real(ny, dp)**3)
    sim%fx_body = 0.0_dp
    sim%t_bot = 1.0_dp
    sim%t_top = 0.0_dp
    sim%t_ref = 0.5_dp
    sim%step_count = 0

    dtdz = -1.0_dp / real(ny, dp)
    do j = 1, ny
      z_n = (real(j, dp) - 0.5_dp) / real(ny, dp)
      do i = 1, nx
        x_f = (real(i, dp) - 0.5_dp) / real(nx, dp)
        call rng_uniform32(sim%rng, r)
        plume = 0.28_dp * exp(-((x_f - 0.25_dp) / 0.09_dp)**2 - ((z_n - 0.14_dp) / 0.12_dp)**2) + &
                0.32_dp * exp(-((x_f - 0.52_dp) / 0.08_dp)**2 - ((z_n - 0.12_dp) / 0.11_dp)**2) + &
                0.26_dp * exp(-((x_f - 0.77_dp) / 0.09_dp)**2 - ((z_n - 0.15_dp) / 0.12_dp)**2) + &
                0.04_dp * (real(r, dp) - 0.5_dp) * sin(PI_DP * z_n)
        t_val = max(0.0_dp, min(1.0_dp, (1.0_dp - z_n) + plume))
        sim%rho(i, j) = 1.0_dp
        sim%ux(i, j) = 0.0_dp
        sim%uy(i, j) = 0.0_dp
        sim%temp(i, j) = t_val
        call lbm_eq9_dp(1.0_dp, 0.0_dp, 0.0_dp, feq)
        sim%f(i, j, 0:8) = feq
        call lbm_eq5_dp(t_val, 0.0_dp, 0.0_dp, geq)
        geq(2) = geq(2) - sim%tau_t * W5(2) * dtdz
        geq(4) = geq(4) + sim%tau_t * W5(4) * dtdz
        sim%g(i, j, 0:4) = geq
      end do
    end do
  end subroutine lbm_init_thermal_plumes

  !> Advance one pull-fused stream + Guo-forced BGK collision step (D2Q9 + D2Q5).
  !> Uses a branch-free flat-array do concurrent interior fast path (SIMD + GPU offload
  !> ready, zero derived-type indexing) whenever no solid obstacles are present.
  pure subroutine lbm_step(sim)
    type(lbm_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j, edge, bc
    real(dp) :: inv_tau_f, inv_tau_t, guo_pref
    real(dp), allocatable :: swap_tmp(:, :, :)

    nx = sim%nx
    ny = sim%ny
    bc = sim%bc_mode
    inv_tau_f = 1.0_dp / sim%tau_f
    if (sim%thermal_on) then
      inv_tau_t = 1.0_dp / sim%tau_t
    else
      inv_tau_t = 0.0_dp
    end if
    guo_pref = 1.0_dp - 0.5_dp * inv_tau_f

    if (nx >= 3 .and. ny >= 3 .and. all(sim%mask == 1)) then
      if (sim%thermal_on) then
        call lbm_interior_thermal_dc(sim%f, sim%f_next, sim%g, sim%g_next, &
             sim%rho, sim%ux, sim%uy, sim%temp, nx, ny, &
             inv_tau_f, inv_tau_t, sim%fx_body, sim%g_alpha, sim%t_ref)
      else
        call lbm_interior_iso_dc(sim%f, sim%f_next, sim%rho, sim%ux, sim%uy, &
             nx, ny, inv_tau_f, sim%fx_body)
      end if
      ! Exact boundary ring (top/bottom edges + left/right interior edges).
      do edge = 1, 2
        j = merge(1, ny, edge == 1)
        do i = 1, nx
          call lbm_step_cell_general(sim, i, j, bc, inv_tau_f, inv_tau_t, guo_pref)
        end do
      end do
      do j = 2, ny - 1
        call lbm_step_cell_general(sim, 1, j, bc, inv_tau_f, inv_tau_t, guo_pref)
        call lbm_step_cell_general(sim, nx, j, bc, inv_tau_f, inv_tau_t, guo_pref)
      end do
    else
      do concurrent (j = 1:ny, i = 1:nx)
        call lbm_step_cell_general(sim, i, j, bc, inv_tau_f, inv_tau_t, guo_pref)
      end do
    end if

    call move_alloc(sim%f, swap_tmp)
    call move_alloc(sim%f_next, sim%f)
    call move_alloc(swap_tmp, sim%f_next)
    if (sim%thermal_on) then
      call move_alloc(sim%g, swap_tmp)
      call move_alloc(sim%g_next, sim%g)
      call move_alloc(swap_tmp, sim%g_next)
    end if
    sim%step_count = sim%step_count + 1
  end subroutine lbm_step

  !> Branch-free flat-array GPU/SIMD interior D2Q9+D2Q5 kernel (real64).
  pure subroutine lbm_interior_thermal_dc(f, fn, g, gn, rho, ux, uy, temp, nx, ny, &
       inv_tau_f, inv_tau_t, fx_body, g_alpha, t_ref)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: f(nx, ny, 0:8), g(nx, ny, 0:4)
    real(dp), intent(inout) :: fn(nx, ny, 0:8), gn(nx, ny, 0:4)
    real(dp), intent(inout) :: rho(nx, ny), ux(nx, ny), uy(nx, ny), temp(nx, ny)
    real(dp), intent(in) :: inv_tau_f, inv_tau_t, fx_body, g_alpha, t_ref
    integer :: i, j
    real(dp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4
    real(dp) :: tc, rc, inv_r, uxc, uyc, u2, base_u, ux3, uy3, uxp, uxm
    real(dp) :: bx, by, bp, bm, r_w0, r_wa, r_wd, fy, gp, om_f, om_t
    real(dp) :: itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd, t_a
    real(dp) :: s0, s1, s2, s3, s4, s5, s6, s7, s8, uf_dot
    real(dp), parameter :: W0 = 4.0_dp / 9.0_dp, WA = 1.0_dp / 9.0_dp, WD = 1.0_dp / 36.0_dp
    real(dp), parameter :: T0 = 1.0_dp / 3.0_dp, TA = 1.0_dp / 6.0_dp

    om_f = 1.0_dp - inv_tau_f; om_t = 1.0_dp - inv_tau_t; gp = 1.0_dp - 0.5_dp * inv_tau_f
    itf_w0 = inv_tau_f * W0; itf_wa = inv_tau_f * WA; itf_wd = inv_tau_f * WD
    itt_t0 = inv_tau_t * T0; itt_ta = inv_tau_t * TA
    gp_w0 = gp * W0; gp_wa = gp * WA; gp_wd = gp * WD

    do concurrent (j = 2:ny - 1, i = 2:nx - 1) local( &
         f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
         tc, rc, inv_r, uxc, uyc, u2, base_u, ux3, uy3, uxp, uxm, &
         bx, by, bp, bm, r_w0, r_wa, r_wd, fy, t_a, uf_dot, s0, s1, s2, s3, s4, s5, s6, s7, s8)
      f0 = f(i, j, 0);     f1 = f(i - 1, j, 1);     f2 = f(i, j - 1, 2)
      f3 = f(i + 1, j, 3); f4 = f(i, j + 1, 4);     f5 = f(i - 1, j - 1, 5)
      f6 = f(i + 1, j - 1, 6); f7 = f(i + 1, j + 1, 7); f8 = f(i - 1, j + 1, 8)
      g0 = g(i, j, 0);     g1 = g(i - 1, j, 1);     g2 = g(i, j - 1, 2)
      g3 = g(i + 1, j, 3); g4 = g(i, j + 1, 4)

      tc = g0 + g1 + g2 + g3 + g4
      rc = max(1.0e-12_dp, f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8)
      inv_r = 1.0_dp / rc
      fy = g_alpha * (tc - t_ref)
      uxc = ((f1 - f3 + f5 - f6 - f7 + f8) + 0.5_dp * fx_body) * inv_r
      uyc = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_dp * fy) * inv_r
      rho(i, j) = rc; ux(i, j) = uxc; uy(i, j) = uyc; temp(i, j) = tc

      ux3 = 3.0_dp * uxc; uy3 = 3.0_dp * uyc
      t_a = itt_ta * tc
      gn(i, j, 0) = om_t * g0 + itt_t0 * tc
      gn(i, j, 1) = om_t * g1 + t_a * (1.0_dp + ux3)
      gn(i, j, 2) = om_t * g2 + t_a * (1.0_dp + uy3)
      gn(i, j, 3) = om_t * g3 + t_a * (1.0_dp - ux3)
      gn(i, j, 4) = om_t * g4 + t_a * (1.0_dp - uy3)

      u2 = 1.5_dp * (uxc * uxc + uyc * uyc); base_u = 1.0_dp - u2
      uxp = ux3 + uy3; uxm = ux3 - uy3
      bx = base_u + 0.5_dp * ux3 * ux3; by = base_u + 0.5_dp * uy3 * uy3
      bp = base_u + 0.5_dp * uxp * uxp; bm = base_u + 0.5_dp * uxm * uxm
      r_w0 = itf_w0 * rc; r_wa = itf_wa * rc; r_wd = itf_wd * rc

      uf_dot = -3.0_dp * (uxc * fx_body + uyc * fy)
      s0 = uf_dot
      s1 = uf_dot + 3.0_dp * fx_body + 9.0_dp * uxc * fx_body
      s2 = uf_dot + 3.0_dp * fy      + 9.0_dp * uyc * fy
      s3 = uf_dot - 3.0_dp * fx_body + 9.0_dp * uxc * fx_body
      s4 = uf_dot - 3.0_dp * fy      + 9.0_dp * uyc * fy
      s5 = uf_dot + 3.0_dp * (fx_body + fy) + 9.0_dp * (uxc + uyc) * (fx_body + fy)
      s6 = uf_dot + 3.0_dp * (fy - fx_body) + 9.0_dp * (uyc - uxc) * (fy - fx_body)
      s7 = uf_dot - 3.0_dp * (fx_body + fy) + 9.0_dp * (uxc + uyc) * (fx_body + fy)
      s8 = uf_dot + 3.0_dp * (fx_body - fy) + 9.0_dp * (uxc - uyc) * (fx_body - fy)

      fn(i, j, 0) = om_f * f0 + r_w0 * base_u + gp_w0 * s0
      fn(i, j, 1) = om_f * f1 + r_wa * (bx + ux3) + gp_wa * s1
      fn(i, j, 2) = om_f * f2 + r_wa * (by + uy3) + gp_wa * s2
      fn(i, j, 3) = om_f * f3 + r_wa * (bx - ux3) + gp_wa * s3
      fn(i, j, 4) = om_f * f4 + r_wa * (by - uy3) + gp_wa * s4
      fn(i, j, 5) = om_f * f5 + r_wd * (bp + uxp) + gp_wd * s5
      fn(i, j, 6) = om_f * f6 + r_wd * (bm - uxm) + gp_wd * s6
      fn(i, j, 7) = om_f * f7 + r_wd * (bp - uxp) + gp_wd * s7
      fn(i, j, 8) = om_f * f8 + r_wd * (bm + uxm) + gp_wd * s8
    end do
  end subroutine lbm_interior_thermal_dc

  !> Branch-free flat-array GPU/SIMD interior isothermal D2Q9 kernel (real64).
  pure subroutine lbm_interior_iso_dc(f, fn, rho, ux, uy, nx, ny, inv_tau_f, fx_body)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: f(nx, ny, 0:8)
    real(dp), intent(inout) :: fn(nx, ny, 0:8)
    real(dp), intent(inout) :: rho(nx, ny), ux(nx, ny), uy(nx, ny)
    real(dp), intent(in) :: inv_tau_f, fx_body
    integer :: i, j
    real(dp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8
    real(dp) :: rc, inv_r, uxc, uyc, u2, base_u, ux3, uy3, uxp, uxm
    real(dp) :: bx, by, bp, bm, r_w0, r_wa, r_wd, gp, om_f
    real(dp) :: itf_w0, itf_wa, itf_wd, gp_w0, gp_wa, gp_wd
    real(dp) :: uf_dot, f3x, f6ux, f9uy
    real(dp), parameter :: W0 = 4.0_dp / 9.0_dp, WA = 1.0_dp / 9.0_dp, WD = 1.0_dp / 36.0_dp

    om_f = 1.0_dp - inv_tau_f; gp = 1.0_dp - 0.5_dp * inv_tau_f
    itf_w0 = inv_tau_f * W0; itf_wa = inv_tau_f * WA; itf_wd = inv_tau_f * WD
    gp_w0 = gp * W0; gp_wa = gp * WA; gp_wd = gp * WD

    do concurrent (j = 2:ny - 1, i = 2:nx - 1) local( &
         f0, f1, f2, f3, f4, f5, f6, f7, f8, rc, inv_r, uxc, uyc, u2, base_u, &
         ux3, uy3, uxp, uxm, bx, by, bp, bm, r_w0, r_wa, r_wd, uf_dot, f3x, f6ux, f9uy)
      f0 = f(i, j, 0);     f1 = f(i - 1, j, 1);     f2 = f(i, j - 1, 2)
      f3 = f(i + 1, j, 3); f4 = f(i, j + 1, 4);     f5 = f(i - 1, j - 1, 5)
      f6 = f(i + 1, j - 1, 6); f7 = f(i + 1, j + 1, 7); f8 = f(i - 1, j + 1, 8)

      rc = max(1.0e-12_dp, f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8)
      inv_r = 1.0_dp / rc
      uxc = ((f1 - f3 + f5 - f6 - f7 + f8) + 0.5_dp * fx_body) * inv_r
      uyc = (f2 - f4 + f5 + f6 - f7 - f8) * inv_r
      rho(i, j) = rc; ux(i, j) = uxc; uy(i, j) = uyc

      u2 = 1.5_dp * (uxc * uxc + uyc * uyc); base_u = 1.0_dp - u2
      ux3 = 3.0_dp * uxc; uy3 = 3.0_dp * uyc; uxp = ux3 + uy3; uxm = ux3 - uy3
      bx = base_u + 0.5_dp * ux3 * ux3; by = base_u + 0.5_dp * uy3 * uy3
      bp = base_u + 0.5_dp * uxp * uxp; bm = base_u + 0.5_dp * uxm * uxm
      r_w0 = itf_w0 * rc; r_wa = itf_wa * rc; r_wd = itf_wd * rc

      uf_dot = -3.0_dp * uxc * fx_body
      f3x = 3.0_dp * fx_body; f6ux = 6.0_dp * uxc * fx_body; f9uy = 9.0_dp * uyc * fx_body

      fn(i, j, 0) = om_f * f0 + r_w0 * base_u + gp_w0 * uf_dot
      fn(i, j, 1) = om_f * f1 + r_wa * (bx + ux3) + gp_wa * (f3x + f6ux)
      fn(i, j, 2) = om_f * f2 + r_wa * (by + uy3) + gp_wa * uf_dot
      fn(i, j, 3) = om_f * f3 + r_wa * (bx - ux3) + gp_wa * (f6ux - f3x)
      fn(i, j, 4) = om_f * f4 + r_wa * (by - uy3) + gp_wa * uf_dot
      fn(i, j, 5) = om_f * f5 + r_wd * (bp + uxp) + gp_wd * (f3x + f6ux + f9uy)
      fn(i, j, 6) = om_f * f6 + r_wd * (bm - uxm) + gp_wd * (f6ux - f3x - f9uy)
      fn(i, j, 7) = om_f * f7 + r_wd * (bp - uxp) + gp_wd * (f6ux - f3x + f9uy)
      fn(i, j, 8) = om_f * f8 + r_wd * (bm + uxm) + gp_wd * (f3x + f6ux - f9uy)
    end do
  end subroutine lbm_interior_iso_dc

  !> Exact boundary/obstacle cell updater (used on border ring or masked domains).
  pure subroutine lbm_step_cell_general(sim, i, j, bc, inv_tau_f, inv_tau_t, guo_pref)
    type(lbm_sim_t), intent(inout) :: sim
    integer, intent(in) :: i, j, bc
    real(dp), intent(in) :: inv_tau_f, inv_tau_t, guo_pref
    integer :: nx, ny, q, ix, jy
    real(dp) :: fx, fy, fl(0:8), gl(0:4), feq(0:8), geq(0:4)
    real(dp) :: rho_c, ux_c, uy_c, t_c, cu, cf, src_q
    logical :: x_oob, y_oob

    nx = sim%nx; ny = sim%ny
    if (sim%mask(i, j) == 0) then
      sim%f_next(i, j, 0:8) = sim%f(i, j, 0:8)
      sim%rho(i, j) = 1.0_dp
      sim%ux(i, j) = 0.0_dp
      sim%uy(i, j) = 0.0_dp
      if (sim%thermal_on) then
        sim%g_next(i, j, 0:4) = sim%g(i, j, 0:4)
        sim%temp(i, j) = sim%t_ref
      end if
      return
    end if
    do q = 0, 8
      if (bc == LBM_BC_PERIODIC) then
        ix = modulo(i - 1 - CX9(q), nx) + 1
        jy = modulo(j - 1 - CY9(q), ny) + 1
        if (sim%mask(ix, jy) == 0) then
          fl(q) = sim%f(i, j, OPP9(q))
        else
          fl(q) = sim%f(ix, jy, q)
        end if
      else if (bc == LBM_BC_CHANNEL) then
        ix = modulo(i - 1 - CX9(q), nx) + 1
        jy = j - CY9(q)
        if (jy < 1 .or. jy > ny) then
          fl(q) = sim%f(i, j, OPP9(q))
        else if (sim%mask(ix, jy) == 0) then
          fl(q) = sim%f(i, j, OPP9(q))
        else
          fl(q) = sim%f(ix, jy, q)
        end if
      else
        ix = i - CX9(q)
        jy = j - CY9(q)
        x_oob = (ix < 1 .or. ix > nx)
        y_oob = (jy < 1 .or. jy > ny)
        if (x_oob .and. y_oob) then
          fl(q) = sim%f(i, j, OPP9(q))
        else if (y_oob) then
          if (sim%mask(ix, j) == 0) then
            fl(q) = sim%f(i, j, OPP9(q))
          else
            fl(q) = sim%f(ix, j, FLIPY(q))
          end if
        else if (x_oob) then
          if (sim%mask(i, jy) == 0) then
            fl(q) = sim%f(i, j, OPP9(q))
          else
            fl(q) = sim%f(i, jy, FLIPX(q))
          end if
        else if (sim%mask(ix, jy) == 0) then
          fl(q) = sim%f(i, j, OPP9(q))
        else
          fl(q) = sim%f(ix, jy, q)
        end if
      end if
    end do

    t_c = sim%t_ref
    if (sim%thermal_on) then
      gl(0) = sim%g(i, j, 0)
      if (bc == LBM_BC_PERIODIC) then
        ix = modulo(i - 2, nx) + 1
        gl(1) = merge(sim%g(ix, j, 1), sim%g(i, j, 3), sim%mask(ix, j) == 1)
        ix = modulo(i, nx) + 1
        gl(3) = merge(sim%g(ix, j, 3), sim%g(i, j, 1), sim%mask(ix, j) == 1)
        jy = modulo(j - 2, ny) + 1
        gl(2) = merge(sim%g(i, jy, 2), sim%g(i, j, 4), sim%mask(i, jy) == 1)
        jy = modulo(j, ny) + 1
        gl(4) = merge(sim%g(i, jy, 4), sim%g(i, j, 2), sim%mask(i, jy) == 1)
      else
        if (bc == LBM_BC_CHANNEL) then
          ix = modulo(i - 2, nx) + 1
          gl(1) = merge(sim%g(ix, j, 1), sim%g(i, j, 3), sim%mask(ix, j) == 1)
          ix = modulo(i, nx) + 1
          gl(3) = merge(sim%g(ix, j, 3), sim%g(i, j, 1), sim%mask(ix, j) == 1)
        else
          if (i == 1) then
            gl(1) = sim%g(1, j, 3)
          else if (sim%mask(i - 1, j) == 0) then
            gl(1) = sim%g(i, j, 3)
          else
            gl(1) = sim%g(i - 1, j, 1)
          end if
          if (i == nx) then
            gl(3) = sim%g(nx, j, 1)
          else if (sim%mask(i + 1, j) == 0) then
            gl(3) = sim%g(i, j, 1)
          else
            gl(3) = sim%g(i + 1, j, 3)
          end if
        end if
        if (j == 1) then
          gl(2) = (sim%t_bot / 3.0_dp) - sim%g(i, 1, 4)
        else if (sim%mask(i, j - 1) == 0) then
          gl(2) = sim%g(i, j, 4)
        else
          gl(2) = sim%g(i, j - 1, 2)
        end if
        if (j == ny) then
          gl(4) = (sim%t_top / 3.0_dp) - sim%g(i, ny, 2)
        else if (sim%mask(i, j + 1) == 0) then
          gl(4) = sim%g(i, j, 2)
        else
          gl(4) = sim%g(i, j + 1, 4)
        end if
      end if
      t_c = gl(0) + gl(1) + gl(2) + gl(3) + gl(4)
    end if

    rho_c = max(1.0e-12_dp, fl(0) + fl(1) + fl(2) + fl(3) + fl(4) + &
                fl(5) + fl(6) + fl(7) + fl(8))
    fx = sim%fx_body
    fy = 0.0_dp
    if (sim%thermal_on) fy = sim%g_alpha * (t_c - sim%t_ref)
    ux_c = ((fl(1) - fl(3) + fl(5) - fl(6) - fl(7) + fl(8)) + 0.5_dp * fx) / rho_c
    uy_c = ((fl(2) - fl(4) + fl(5) + fl(6) - fl(7) - fl(8)) + 0.5_dp * fy) / rho_c

    sim%rho(i, j) = rho_c
    sim%ux(i, j) = ux_c
    sim%uy(i, j) = uy_c
    if (sim%thermal_on) sim%temp(i, j) = t_c

    call lbm_eq9_dp(rho_c, ux_c, uy_c, feq)
    do q = 0, 8
      cu = real(CX9(q), dp) * ux_c + real(CY9(q), dp) * uy_c
      cf = real(CX9(q), dp) * fx + real(CY9(q), dp) * fy
      src_q = guo_pref * W9(q) * ( &
           3.0_dp * ((real(CX9(q), dp) - ux_c) * fx + (real(CY9(q), dp) - uy_c) * fy) + &
           9.0_dp * cu * cf)
      sim%f_next(i, j, q) = fl(q) - inv_tau_f * (fl(q) - feq(q)) + src_q
    end do

    if (sim%thermal_on) then
      call lbm_eq5_dp(t_c, ux_c, uy_c, geq)
      do q = 0, 4
        sim%g_next(i, j, q) = gl(q) - inv_tau_t * (gl(q) - geq(q))
      end do
    end if
  end subroutine lbm_step_cell_general

  !> Copy macroscopic velocity and temperature (optional) fields.
  pure subroutine lbm_macro_fields(sim, ux_out, uy_out, t_out)
    type(lbm_sim_t), intent(in) :: sim
    real(dp), intent(out) :: ux_out(sim%nx, sim%ny), uy_out(sim%nx, sim%ny)
    real(dp), intent(out), optional :: t_out(sim%nx, sim%ny)
    ux_out = sim%ux
    uy_out = sim%uy
    if (present(t_out)) then
      if (sim%thermal_on) then
        t_out = sim%temp
      else
        t_out = sim%t_ref
      end if
    end if
  end subroutine lbm_macro_fields

  !> Build top-down [0, 1] display field (temperature when thermal_on, else speed).
  pure subroutine lbm_display_field(sim, out_field)
    type(lbm_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_field(sim%nx, sim%ny)
    integer :: i, j, ny, j_disp
    real(dp) :: spd

    ny = sim%ny
    if (sim%thermal_on) then
      do j = 1, ny
        j_disp = ny - j + 1
        do i = 1, sim%nx
          out_field(i, j_disp) = real(max(0.0_dp, min(1.0_dp, sim%temp(i, j))), sp)
        end do
      end do
    else
      do j = 1, ny
        j_disp = ny - j + 1
        do i = 1, sim%nx
          spd = sqrt(sim%ux(i, j)**2 + sim%uy(i, j)**2)
          out_field(i, j_disp) = real(max(0.0_dp, min(1.0_dp, spd / 0.10_dp)), sp)
        end do
      end do
    end if
  end subroutine lbm_display_field

  pure function lbm_total_mass(sim) result(m)
    type(lbm_sim_t), intent(in) :: sim
    real(dp) :: m
    m = pairwise_sum2d_dp(sim%rho)
  end function lbm_total_mass

  pure subroutine lbm_total_momentum(sim, px, py)
    type(lbm_sim_t), intent(in) :: sim
    real(dp), intent(out) :: px, py
    real(dp), allocatable :: mx(:, :), my(:, :)
    allocate(mx(sim%nx, sim%ny), my(sim%nx, sim%ny))
    mx = sim%rho * sim%ux
    my = sim%rho * sim%uy
    px = pairwise_sum2d_dp(mx)
    py = pairwise_sum2d_dp(my)
    deallocate(mx, my)
  end subroutine lbm_total_momentum

  pure function lbm_kinetic_energy(sim) result(ke)
    type(lbm_sim_t), intent(in) :: sim
    real(dp) :: ke
    real(dp), allocatable :: e2(:, :)
    allocate(e2(sim%nx, sim%ny))
    e2 = 0.5_dp * (sim%ux * sim%ux + sim%uy * sim%uy)
    ke = pairwise_sum2d_dp(e2)
    deallocate(e2)
  end function lbm_kinetic_energy

  pure function lbm_checksum(sim) result(h)
    type(lbm_sim_t), intent(in) :: sim
    integer(i64) :: h
    h = bit_checksum_dp(sim%ux)
    h = bit_checksum_dp(sim%uy, h)
    if (sim%thermal_on) h = bit_checksum_dp(sim%temp, h)
  end function lbm_checksum

  ! ============================================================================
  ! Multi-variant periodic D2Q9 + D2Q5 benchmark kernels (real32 and real64)
  ! variant: 1 = explicit_loop, 2 = whole_array (cshift), 3 = do_concurrent
  ! Modeled memory traffic per cell update:
  !   real32: (9 + 5) * 2 * 4 = 112 bytes/cell
  !   real64: (9 + 5) * 2 * 8 = 224 bytes/cell
  ! ============================================================================

  pure subroutine lbm_bench_step_sp(f, fn, g, gn, nx, ny, inv_tau_f, inv_tau_t, g_alpha, variant)
    integer, intent(in) :: nx, ny, variant
    real(sp), intent(in) :: f(nx, ny, 0:8), g(nx, ny, 0:4)
    real(sp), intent(out) :: fn(nx, ny, 0:8), gn(nx, ny, 0:4)
    real(sp), intent(in) :: inv_tau_f, inv_tau_t, g_alpha
    integer :: i, j, im, ip, jm, jp
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8
    real(sp) :: g0, g1, g2, g3, g4
    real(sp) :: rho, ux, uy, tc, fy, u2, gp, cu, feq
    real(sp), allocatable :: p0(:,:), p1(:,:), p2(:,:), p3(:,:), p4(:,:)
    real(sp), allocatable :: p5(:,:), p6(:,:), p7(:,:), p8(:,:)
    real(sp), allocatable :: q0(:,:), q1(:,:), q2(:,:), q3(:,:), q4(:,:)
    real(sp), allocatable :: rh(:,:), vx(:,:), vy(:,:), tt(:,:), bf(:,:), uu(:,:)
    real(sp), parameter :: W0 = 4.0_sp / 9.0_sp, WA = 1.0_sp / 9.0_sp, WD = 1.0_sp / 36.0_sp
    real(sp), parameter :: T0 = 1.0_sp / 3.0_sp, TA = 1.0_sp / 6.0_sp

    gp = 1.0_sp - 0.5_sp * inv_tau_f

    select case (variant)
    case (1)
      do j = 1, ny
        jm = j - 1; if (jm < 1) jm = ny
        jp = j + 1; if (jp > ny) jp = 1
        do i = 1, nx
          im = i - 1; if (im < 1) im = nx
          ip = i + 1; if (ip > nx) ip = 1
          f0 = f(i,  j,  0); f1 = f(im, j,  1); f2 = f(i,  jm, 2)
          f3 = f(ip, j,  3); f4 = f(i,  jp, 4); f5 = f(im, jm, 5)
          f6 = f(ip, jm, 6); f7 = f(ip, jp, 7); f8 = f(im, jp, 8)
          g0 = g(i,  j,  0); g1 = g(im, j,  1); g2 = g(i,  jm, 2)
          g3 = g(ip, j,  3); g4 = g(i,  jp, 4)

          tc  = g0 + g1 + g2 + g3 + g4
          rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
          fy  = g_alpha * (tc - 0.5_sp)
          ux  = (f1 - f3 + f5 - f6 - f7 + f8) / rho
          uy  = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) / rho
          u2  = 1.5_sp * (ux * ux + uy * uy)

          feq = W0 * rho * (1.0_sp - u2)
          fn(i, j, 0) = f0 - inv_tau_f * (f0 - feq) + gp * W0 * (-3.0_sp * uy * fy)
          cu = 3.0_sp * ux
          feq = WA * rho * (1.0_sp + cu + 0.5_sp * cu * cu - u2)
          fn(i, j, 1) = f1 - inv_tau_f * (f1 - feq) + gp * WA * (-3.0_sp * uy * fy)
          cu = 3.0_sp * uy
          feq = WA * rho * (1.0_sp + cu + 0.5_sp * cu * cu - u2)
          fn(i, j, 2) = f2 - inv_tau_f * (f2 - feq) + gp * WA * (3.0_sp * (1.0_sp - uy) + 9.0_sp * uy) * fy
          cu = -3.0_sp * ux
          feq = WA * rho * (1.0_sp + cu + 0.5_sp * cu * cu - u2)
          fn(i, j, 3) = f3 - inv_tau_f * (f3 - feq) + gp * WA * (-3.0_sp * uy * fy)
          cu = -3.0_sp * uy
          feq = WA * rho * (1.0_sp + cu + 0.5_sp * cu * cu - u2)
          fn(i, j, 4) = f4 - inv_tau_f * (f4 - feq) + gp * WA * (3.0_sp * (-1.0_sp - uy) + 9.0_sp * uy) * fy
          cu = 3.0_sp * (ux + uy)
          feq = WD * rho * (1.0_sp + cu + 0.5_sp * cu * cu - u2)
          fn(i, j, 5) = f5 - inv_tau_f * (f5 - feq) + gp * WD * (3.0_sp * (1.0_sp - uy) + 9.0_sp * (ux + uy)) * fy
          cu = 3.0_sp * (-ux + uy)
          feq = WD * rho * (1.0_sp + cu + 0.5_sp * cu * cu - u2)
          fn(i, j, 6) = f6 - inv_tau_f * (f6 - feq) + gp * WD * (3.0_sp * (1.0_sp - uy) + 9.0_sp * (-ux + uy)) * fy
          cu = 3.0_sp * (-ux - uy)
          feq = WD * rho * (1.0_sp + cu + 0.5_sp * cu * cu - u2)
          fn(i, j, 7) = f7 - inv_tau_f * (f7 - feq) + gp * WD * (3.0_sp * (-1.0_sp - uy) - 9.0_sp * (-ux - uy)) * fy
          cu = 3.0_sp * (ux - uy)
          feq = WD * rho * (1.0_sp + cu + 0.5_sp * cu * cu - u2)
          fn(i, j, 8) = f8 - inv_tau_f * (f8 - feq) + gp * WD * (3.0_sp * (-1.0_sp - uy) - 9.0_sp * (ux - uy)) * fy

          gn(i, j, 0) = g0 - inv_tau_t * (g0 - T0 * tc)
          gn(i, j, 1) = g1 - inv_tau_t * (g1 - TA * tc * (1.0_sp + 3.0_sp * ux))
          gn(i, j, 2) = g2 - inv_tau_t * (g2 - TA * tc * (1.0_sp + 3.0_sp * uy))
          gn(i, j, 3) = g3 - inv_tau_t * (g3 - TA * tc * (1.0_sp - 3.0_sp * ux))
          gn(i, j, 4) = g4 - inv_tau_t * (g4 - TA * tc * (1.0_sp - 3.0_sp * uy))
        end do
      end do

    case (2)
      allocate(p0(nx,ny), p1(nx,ny), p2(nx,ny), p3(nx,ny), p4(nx,ny))
      allocate(p5(nx,ny), p6(nx,ny), p7(nx,ny), p8(nx,ny))
      allocate(q0(nx,ny), q1(nx,ny), q2(nx,ny), q3(nx,ny), q4(nx,ny))
      allocate(rh(nx,ny), vx(nx,ny), vy(nx,ny), tt(nx,ny), bf(nx,ny), uu(nx,ny))

      p0 = f(:, :, 0)
      p1(2:nx, :) = f(1:nx - 1, :, 1); p1(1, :) = f(nx, :, 1)
      p2(:, 2:ny) = f(:, 1:ny - 1, 2); p2(:, 1) = f(:, ny, 2)
      p3(1:nx - 1, :) = f(2:nx, :, 3); p3(nx, :) = f(1, :, 3)
      p4(:, 1:ny - 1) = f(:, 2:ny, 4); p4(:, ny) = f(:, 1, 4)
      p5(2:nx, 2:ny) = f(1:nx - 1, 1:ny - 1, 5); p5(1, 2:ny) = f(nx, 1:ny - 1, 5)
      p5(2:nx, 1) = f(1:nx - 1, ny, 5);          p5(1, 1) = f(nx, ny, 5)
      p6(1:nx - 1, 2:ny) = f(2:nx, 1:ny - 1, 6); p6(nx, 2:ny) = f(1, 1:ny - 1, 6)
      p6(1:nx - 1, 1) = f(2:nx, ny, 6);          p6(nx, 1) = f(1, ny, 6)
      p7(1:nx - 1, 1:ny - 1) = f(2:nx, 2:ny, 7); p7(nx, 1:ny - 1) = f(1, 2:ny, 7)
      p7(1:nx - 1, ny) = f(2:nx, 1, 7);          p7(nx, ny) = f(1, 1, 7)
      p8(2:nx, 1:ny - 1) = f(1:nx - 1, 2:ny, 8); p8(1, 1:ny - 1) = f(nx, 2:ny, 8)
      p8(2:nx, ny) = f(1:nx - 1, 1, 8);          p8(1, ny) = f(nx, 1, 8)

      q0 = g(:, :, 0)
      q1(2:nx, :) = g(1:nx - 1, :, 1); q1(1, :) = g(nx, :, 1)
      q2(:, 2:ny) = g(:, 1:ny - 1, 2); q2(:, 1) = g(:, ny, 2)
      q3(1:nx - 1, :) = g(2:nx, :, 3); q3(nx, :) = g(1, :, 3)
      q4(:, 1:ny - 1) = g(:, 2:ny, 4); q4(:, ny) = g(:, 1, 4)

      tt = q0 + q1 + q2 + q3 + q4
      rh = p0 + p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8
      bf = g_alpha * (tt - 0.5_sp)
      vx = (p1 - p3 + p5 - p6 - p7 + p8) / rh
      vy = ((p2 - p4 + p5 + p6 - p7 - p8) + 0.5_sp * bf) / rh
      uu = 1.5_sp * (vx * vx + vy * vy)

      fn(:, :, 0) = p0 - inv_tau_f * (p0 - W0 * rh * (1.0_sp - uu)) + gp * W0 * (-3.0_sp * vy * bf)
      fn(:, :, 1) = p1 - inv_tau_f * (p1 - WA * rh * (1.0_sp + 3.0_sp * vx + 4.5_sp * vx * vx - uu)) + &
           gp * WA * (-3.0_sp * vy * bf)
      fn(:, :, 2) = p2 - inv_tau_f * (p2 - WA * rh * (1.0_sp + 3.0_sp * vy + 4.5_sp * vy * vy - uu)) + &
           gp * WA * (3.0_sp * (1.0_sp - vy) + 9.0_sp * vy) * bf
      fn(:, :, 3) = p3 - inv_tau_f * (p3 - WA * rh * (1.0_sp - 3.0_sp * vx + 4.5_sp * vx * vx - uu)) + &
           gp * WA * (-3.0_sp * vy * bf)
      fn(:, :, 4) = p4 - inv_tau_f * (p4 - WA * rh * (1.0_sp - 3.0_sp * vy + 4.5_sp * vy * vy - uu)) + &
           gp * WA * (3.0_sp * (-1.0_sp - vy) + 9.0_sp * vy) * bf
      fn(:, :, 5) = p5 - inv_tau_f * (p5 - WD * rh * (1.0_sp + 3.0_sp * (vx + vy) + 4.5_sp * (vx + vy)**2 - uu)) + &
           gp * WD * (3.0_sp * (1.0_sp - vy) + 9.0_sp * (vx + vy)) * bf
      fn(:, :, 6) = p6 - inv_tau_f * (p6 - WD * rh * (1.0_sp + 3.0_sp * (-vx + vy) + 4.5_sp * (-vx + vy)**2 - uu)) + &
           gp * WD * (3.0_sp * (1.0_sp - vy) + 9.0_sp * (-vx + vy)) * bf
      fn(:, :, 7) = p7 - inv_tau_f * (p7 - WD * rh * (1.0_sp + 3.0_sp * (-vx - vy) + 4.5_sp * (-vx - vy)**2 - uu)) + &
           gp * WD * (3.0_sp * (-1.0_sp - vy) - 9.0_sp * (-vx - vy)) * bf
      fn(:, :, 8) = p8 - inv_tau_f * (p8 - WD * rh * (1.0_sp + 3.0_sp * (vx - vy) + 4.5_sp * (vx - vy)**2 - uu)) + &
           gp * WD * (3.0_sp * (-1.0_sp - vy) - 9.0_sp * (vx - vy)) * bf

      gn(:, :, 0) = q0 - inv_tau_t * (q0 - T0 * tt)
      gn(:, :, 1) = q1 - inv_tau_t * (q1 - TA * tt * (1.0_sp + 3.0_sp * vx))
      gn(:, :, 2) = q2 - inv_tau_t * (q2 - TA * tt * (1.0_sp + 3.0_sp * vy))
      gn(:, :, 3) = q3 - inv_tau_t * (q3 - TA * tt * (1.0_sp - 3.0_sp * vx))
      gn(:, :, 4) = q4 - inv_tau_t * (q4 - TA * tt * (1.0_sp - 3.0_sp * vy))

      deallocate(p0, p1, p2, p3, p4, p5, p6, p7, p8, q0, q1, q2, q3, q4, rh, vx, vy, tt, bf, uu)

    case default
      call lbm_dc_opt_sp(f, fn, g, gn, nx, ny, inv_tau_f, inv_tau_t, g_alpha)
    end select
  end subroutine lbm_bench_step_sp

  !> Branch-free, 100% device-resident SIMD/GPU Fortran 2018 do concurrent LBM (real32).
  pure subroutine lbm_dc_opt_sp(f, fn, g, gn, nx, ny, inv_tau_f, inv_tau_t, g_alpha)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: f(nx, ny, 0:8), g(nx, ny, 0:4)
    real(sp), intent(out) :: fn(nx, ny, 0:8), gn(nx, ny, 0:4)
    real(sp), intent(in) :: inv_tau_f, inv_tau_t, g_alpha
    integer :: i, j, im, ip, jm, jp, k, n_ring
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8
    real(sp) :: g0, g1, g2, g3, g4
    real(sp) :: rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, u2, base_u
    real(sp) :: bx, by, bp, bm, f3y, f6u, f9x, s_m3uy
    real(sp) :: r_w0, r_wa, r_wd, t_a, gp, om_f, om_t
    real(sp) :: itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd
    real(sp), parameter :: W0 = 4.0_sp / 9.0_sp, WA = 1.0_sp / 9.0_sp, WD = 1.0_sp / 36.0_sp
    real(sp), parameter :: T0 = 1.0_sp / 3.0_sp, TA = 1.0_sp / 6.0_sp

    om_f   = 1.0_sp - inv_tau_f
    om_t   = 1.0_sp - inv_tau_t
    gp     = 1.0_sp - 0.5_sp * inv_tau_f
    itf_w0 = inv_tau_f * W0
    itf_wa = inv_tau_f * WA
    itf_wd = inv_tau_f * WD
    itt_t0 = inv_tau_t * T0
    itt_ta = inv_tau_t * TA
    gp_w0  = gp * W0
    gp_wa  = gp * WA
    gp_wd  = gp * WD

    ! Hot interior: emit D2Q5 gn first to minimize live FP registers / GPU VGPRs.
    do concurrent (j = 2:ny - 1, i = 2:nx - 1) local( &
         f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
         rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, u2, base_u, &
         bx, by, bp, bm, f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy)
      g0 = g(i,     j,     0); g1 = g(i - 1, j,     1); g2 = g(i,     j - 1, 2)
      g3 = g(i + 1, j,     3); g4 = g(i,     j + 1, 4)
      f0 = f(i,     j,     0); f1 = f(i - 1, j,     1); f2 = f(i,     j - 1, 2)
      f3 = f(i + 1, j,     3); f4 = f(i,     j + 1, 4); f5 = f(i - 1, j - 1, 5)
      f6 = f(i + 1, j - 1, 6); f7 = f(i + 1, j + 1, 7); f8 = f(i - 1, j + 1, 8)

      tc      = g0 + g1 + g2 + g3 + g4
      rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
      inv_rho = 1.0_sp / rho
      fy      = g_alpha * (tc - 0.5_sp)
      ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
      uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) * inv_rho
      ux3     = 3.0_sp * ux
      uy3     = 3.0_sp * uy

      t_a = itt_ta * tc
      gn(i, j, 0) = om_t * g0 + itt_t0 * tc
      gn(i, j, 1) = om_t * g1 + t_a * (1.0_sp + ux3)
      gn(i, j, 2) = om_t * g2 + t_a * (1.0_sp + uy3)
      gn(i, j, 3) = om_t * g3 + t_a * (1.0_sp - ux3)
      gn(i, j, 4) = om_t * g4 + t_a * (1.0_sp - uy3)

      u2     = 1.5_sp * (ux * ux + uy * uy)
      base_u = 1.0_sp - u2
      uxp    = ux3 + uy3;    uxm = ux3 - uy3
      bx     = base_u + 0.5_sp * ux3 * ux3
      by     = base_u + 0.5_sp * uy3 * uy3
      bp     = base_u + 0.5_sp * uxp * uxp
      bm     = base_u + 0.5_sp * uxm * uxm
      r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
      f3y    = 3.0_sp * fy;  f6u  = 6.0_sp * uy * fy; f9x = 9.0_sp * ux * fy
      s_m3uy = -0.5_sp * f6u

      fn(i, j, 0) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy
      fn(i, j, 1) = om_f * f1 + r_wa * (bx + ux3) + gp_wa * s_m3uy
      fn(i, j, 2) = om_f * f2 + r_wa * (by + uy3) + gp_wa * (f3y + f6u)
      fn(i, j, 3) = om_f * f3 + r_wa * (bx - ux3) + gp_wa * s_m3uy
      fn(i, j, 4) = om_f * f4 + r_wa * (by - uy3) + gp_wa * (f6u - f3y)
      fn(i, j, 5) = om_f * f5 + r_wd * (bp + uxp) + gp_wd * (f3y + f9x + f6u)
      fn(i, j, 6) = om_f * f6 + r_wd * (bm - uxm) + gp_wd * (f3y - f9x + f6u)
      fn(i, j, 7) = om_f * f7 + r_wd * (bp - uxp) + gp_wd * (f9x + f6u - f3y)
      fn(i, j, 8) = om_f * f8 + r_wd * (bm + uxm) + gp_wd * (f6u - f3y - f9x)
    end do

    ! Exact O(nx + ny) 4-edge periodic boundary ring in ONE device-resident do concurrent.
    n_ring = 2 * nx + 2 * (ny - 2)
    do concurrent (k = 1:n_ring) local( &
         i, j, im, ip, jm, jp, &
         f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
         rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, u2, base_u, &
         bx, by, bp, bm, f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy)
      if (k <= nx) then
        i = k; j = 1
      else if (k <= 2 * nx) then
        i = k - nx; j = ny
      else if (k <= 2 * nx + ny - 2) then
        i = 1; j = k - 2 * nx + 1
      else
        i = nx; j = k - 2 * nx - (ny - 2) + 1
      end if
      im = merge(nx, i - 1, i == 1)
      ip = merge(1,  i + 1, i == nx)
      jm = merge(ny, j - 1, j == 1)
      jp = merge(1,  j + 1, j == ny)

      g0 = g(i,  j,  0); g1 = g(im, j,  1); g2 = g(i,  jm, 2)
      g3 = g(ip, j,  3); g4 = g(i,  jp, 4)
      f0 = f(i,  j,  0); f1 = f(im, j,  1); f2 = f(i,  jm, 2)
      f3 = f(ip, j,  3); f4 = f(i,  jp, 4); f5 = f(im, jm, 5)
      f6 = f(ip, jm, 6); f7 = f(ip, jp, 7); f8 = f(im, jp, 8)

      tc      = g0 + g1 + g2 + g3 + g4
      rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
      inv_rho = 1.0_sp / rho
      fy      = g_alpha * (tc - 0.5_sp)
      ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
      uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) * inv_rho
      ux3     = 3.0_sp * ux
      uy3     = 3.0_sp * uy

      t_a = itt_ta * tc
      gn(i, j, 0) = om_t * g0 + itt_t0 * tc
      gn(i, j, 1) = om_t * g1 + t_a * (1.0_sp + ux3)
      gn(i, j, 2) = om_t * g2 + t_a * (1.0_sp + uy3)
      gn(i, j, 3) = om_t * g3 + t_a * (1.0_sp - ux3)
      gn(i, j, 4) = om_t * g4 + t_a * (1.0_sp - uy3)

      u2     = 1.5_sp * (ux * ux + uy * uy)
      base_u = 1.0_sp - u2
      uxp    = ux3 + uy3;    uxm = ux3 - uy3
      bx     = base_u + 0.5_sp * ux3 * ux3
      by     = base_u + 0.5_sp * uy3 * uy3
      bp     = base_u + 0.5_sp * uxp * uxp
      bm     = base_u + 0.5_sp * uxm * uxm
      r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
      f3y    = 3.0_sp * fy;  f6u  = 6.0_sp * uy * fy; f9x = 9.0_sp * ux * fy
      s_m3uy = -0.5_sp * f6u

      fn(i, j, 0) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy
      fn(i, j, 1) = om_f * f1 + r_wa * (bx + ux3) + gp_wa * s_m3uy
      fn(i, j, 2) = om_f * f2 + r_wa * (by + uy3) + gp_wa * (f3y + f6u)
      fn(i, j, 3) = om_f * f3 + r_wa * (bx - ux3) + gp_wa * s_m3uy
      fn(i, j, 4) = om_f * f4 + r_wa * (by - uy3) + gp_wa * (f6u - f3y)
      fn(i, j, 5) = om_f * f5 + r_wd * (bp + uxp) + gp_wd * (f3y + f9x + f6u)
      fn(i, j, 6) = om_f * f6 + r_wd * (bm - uxm) + gp_wd * (f3y - f9x + f6u)
      fn(i, j, 7) = om_f * f7 + r_wd * (bp - uxp) + gp_wd * (f9x + f6u - f3y)
      fn(i, j, 8) = om_f * f8 + r_wd * (bm + uxm) + gp_wd * (f6u - f3y - f9x)
    end do
  end subroutine lbm_dc_opt_sp

  pure subroutine lbm_bench_step_dp(f, fn, g, gn, nx, ny, inv_tau_f, inv_tau_t, g_alpha, variant)
    integer, intent(in) :: nx, ny, variant
    real(dp), intent(in) :: f(nx, ny, 0:8), g(nx, ny, 0:4)
    real(dp), intent(out) :: fn(nx, ny, 0:8), gn(nx, ny, 0:4)
    real(dp), intent(in) :: inv_tau_f, inv_tau_t, g_alpha
    integer :: i, j, im, ip, jm, jp
    real(dp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8
    real(dp) :: g0, g1, g2, g3, g4
    real(dp) :: rho, ux, uy, tc, fy, u2, gp, cu, feq
    real(dp), allocatable :: p0(:,:), p1(:,:), p2(:,:), p3(:,:), p4(:,:)
    real(dp), allocatable :: p5(:,:), p6(:,:), p7(:,:), p8(:,:)
    real(dp), allocatable :: q0(:,:), q1(:,:), q2(:,:), q3(:,:), q4(:,:)
    real(dp), allocatable :: rh(:,:), vx(:,:), vy(:,:), tt(:,:), bf(:,:), uu(:,:)
    real(dp), parameter :: W0 = 4.0_dp / 9.0_dp, WA = 1.0_dp / 9.0_dp, WD = 1.0_dp / 36.0_dp
    real(dp), parameter :: T0 = 1.0_dp / 3.0_dp, TA = 1.0_dp / 6.0_dp

    gp = 1.0_dp - 0.5_dp * inv_tau_f

    select case (variant)
    case (1)
      do j = 1, ny
        jm = j - 1; if (jm < 1) jm = ny
        jp = j + 1; if (jp > ny) jp = 1
        do i = 1, nx
          im = i - 1; if (im < 1) im = nx
          ip = i + 1; if (ip > nx) ip = 1
          f0 = f(i,  j,  0); f1 = f(im, j,  1); f2 = f(i,  jm, 2)
          f3 = f(ip, j,  3); f4 = f(i,  jp, 4); f5 = f(im, jm, 5)
          f6 = f(ip, jm, 6); f7 = f(ip, jp, 7); f8 = f(im, jp, 8)
          g0 = g(i,  j,  0); g1 = g(im, j,  1); g2 = g(i,  jm, 2)
          g3 = g(ip, j,  3); g4 = g(i,  jp, 4)

          tc  = g0 + g1 + g2 + g3 + g4
          rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
          fy  = g_alpha * (tc - 0.5_dp)
          ux  = (f1 - f3 + f5 - f6 - f7 + f8) / rho
          uy  = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_dp * fy) / rho
          u2  = 1.5_dp * (ux * ux + uy * uy)

          feq = W0 * rho * (1.0_dp - u2)
          fn(i, j, 0) = f0 - inv_tau_f * (f0 - feq) + gp * W0 * (-3.0_dp * uy * fy)
          cu = 3.0_dp * ux
          feq = WA * rho * (1.0_dp + cu + 0.5_dp * cu * cu - u2)
          fn(i, j, 1) = f1 - inv_tau_f * (f1 - feq) + gp * WA * (-3.0_dp * uy * fy)
          cu = 3.0_dp * uy
          feq = WA * rho * (1.0_dp + cu + 0.5_dp * cu * cu - u2)
          fn(i, j, 2) = f2 - inv_tau_f * (f2 - feq) + gp * WA * (3.0_dp * (1.0_dp - uy) + 9.0_dp * uy) * fy
          cu = -3.0_dp * ux
          feq = WA * rho * (1.0_dp + cu + 0.5_dp * cu * cu - u2)
          fn(i, j, 3) = f3 - inv_tau_f * (f3 - feq) + gp * WA * (-3.0_dp * uy * fy)
          cu = -3.0_dp * uy
          feq = WA * rho * (1.0_dp + cu + 0.5_dp * cu * cu - u2)
          fn(i, j, 4) = f4 - inv_tau_f * (f4 - feq) + gp * WA * (3.0_dp * (-1.0_dp - uy) + 9.0_dp * uy) * fy
          cu = 3.0_dp * (ux + uy)
          feq = WD * rho * (1.0_dp + cu + 0.5_dp * cu * cu - u2)
          fn(i, j, 5) = f5 - inv_tau_f * (f5 - feq) + gp * WD * (3.0_dp * (1.0_dp - uy) + 9.0_dp * (ux + uy)) * fy
          cu = 3.0_dp * (-ux + uy)
          feq = WD * rho * (1.0_dp + cu + 0.5_dp * cu * cu - u2)
          fn(i, j, 6) = f6 - inv_tau_f * (f6 - feq) + gp * WD * (3.0_dp * (1.0_dp - uy) + 9.0_dp * (-ux + uy)) * fy
          cu = 3.0_dp * (-ux - uy)
          feq = WD * rho * (1.0_dp + cu + 0.5_dp * cu * cu - u2)
          fn(i, j, 7) = f7 - inv_tau_f * (f7 - feq) + gp * WD * (3.0_dp * (-1.0_dp - uy) - 9.0_dp * (-ux - uy)) * fy
          cu = 3.0_dp * (ux - uy)
          feq = WD * rho * (1.0_dp + cu + 0.5_dp * cu * cu - u2)
          fn(i, j, 8) = f8 - inv_tau_f * (f8 - feq) + gp * WD * (3.0_dp * (-1.0_dp - uy) - 9.0_dp * (ux - uy)) * fy

          gn(i, j, 0) = g0 - inv_tau_t * (g0 - T0 * tc)
          gn(i, j, 1) = g1 - inv_tau_t * (g1 - TA * tc * (1.0_dp + 3.0_dp * ux))
          gn(i, j, 2) = g2 - inv_tau_t * (g2 - TA * tc * (1.0_dp + 3.0_dp * uy))
          gn(i, j, 3) = g3 - inv_tau_t * (g3 - TA * tc * (1.0_dp - 3.0_dp * ux))
          gn(i, j, 4) = g4 - inv_tau_t * (g4 - TA * tc * (1.0_dp - 3.0_dp * uy))
        end do
      end do

    case (2)
      allocate(p0(nx,ny), p1(nx,ny), p2(nx,ny), p3(nx,ny), p4(nx,ny))
      allocate(p5(nx,ny), p6(nx,ny), p7(nx,ny), p8(nx,ny))
      allocate(q0(nx,ny), q1(nx,ny), q2(nx,ny), q3(nx,ny), q4(nx,ny))
      allocate(rh(nx,ny), vx(nx,ny), vy(nx,ny), tt(nx,ny), bf(nx,ny), uu(nx,ny))

      p0 = f(:, :, 0)
      p1(2:nx, :) = f(1:nx - 1, :, 1); p1(1, :) = f(nx, :, 1)
      p2(:, 2:ny) = f(:, 1:ny - 1, 2); p2(:, 1) = f(:, ny, 2)
      p3(1:nx - 1, :) = f(2:nx, :, 3); p3(nx, :) = f(1, :, 3)
      p4(:, 1:ny - 1) = f(:, 2:ny, 4); p4(:, ny) = f(:, 1, 4)
      p5(2:nx, 2:ny) = f(1:nx - 1, 1:ny - 1, 5); p5(1, 2:ny) = f(nx, 1:ny - 1, 5)
      p5(2:nx, 1) = f(1:nx - 1, ny, 5);          p5(1, 1) = f(nx, ny, 5)
      p6(1:nx - 1, 2:ny) = f(2:nx, 1:ny - 1, 6); p6(nx, 2:ny) = f(1, 1:ny - 1, 6)
      p6(1:nx - 1, 1) = f(2:nx, ny, 6);          p6(nx, 1) = f(1, ny, 6)
      p7(1:nx - 1, 1:ny - 1) = f(2:nx, 2:ny, 7); p7(nx, 1:ny - 1) = f(1, 2:ny, 7)
      p7(1:nx - 1, ny) = f(2:nx, 1, 7);          p7(nx, ny) = f(1, 1, 7)
      p8(2:nx, 1:ny - 1) = f(1:nx - 1, 2:ny, 8); p8(1, 1:ny - 1) = f(nx, 2:ny, 8)
      p8(2:nx, ny) = f(1:nx - 1, 1, 8);          p8(1, ny) = f(nx, 1, 8)

      q0 = g(:, :, 0)
      q1(2:nx, :) = g(1:nx - 1, :, 1); q1(1, :) = g(nx, :, 1)
      q2(:, 2:ny) = g(:, 1:ny - 1, 2); q2(:, 1) = g(:, ny, 2)
      q3(1:nx - 1, :) = g(2:nx, :, 3); q3(nx, :) = g(1, :, 3)
      q4(:, 1:ny - 1) = g(:, 2:ny, 4); q4(:, ny) = g(:, 1, 4)

      tt = q0 + q1 + q2 + q3 + q4
      rh = p0 + p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8
      bf = g_alpha * (tt - 0.5_dp)
      vx = (p1 - p3 + p5 - p6 - p7 + p8) / rh
      vy = ((p2 - p4 + p5 + p6 - p7 - p8) + 0.5_dp * bf) / rh
      uu = 1.5_dp * (vx * vx + vy * vy)

      fn(:, :, 0) = p0 - inv_tau_f * (p0 - W0 * rh * (1.0_dp - uu)) + gp * W0 * (-3.0_dp * vy * bf)
      fn(:, :, 1) = p1 - inv_tau_f * (p1 - WA * rh * (1.0_dp + 3.0_dp * vx + 4.5_dp * vx * vx - uu)) + &
           gp * WA * (-3.0_dp * vy * bf)
      fn(:, :, 2) = p2 - inv_tau_f * (p2 - WA * rh * (1.0_dp + 3.0_dp * vy + 4.5_dp * vy * vy - uu)) + &
           gp * WA * (3.0_dp * (1.0_dp - vy) + 9.0_dp * vy) * bf
      fn(:, :, 3) = p3 - inv_tau_f * (p3 - WA * rh * (1.0_dp - 3.0_dp * vx + 4.5_dp * vx * vx - uu)) + &
           gp * WA * (-3.0_dp * vy * bf)
      fn(:, :, 4) = p4 - inv_tau_f * (p4 - WA * rh * (1.0_dp - 3.0_dp * vy + 4.5_dp * vy * vy - uu)) + &
           gp * WA * (3.0_dp * (-1.0_dp - vy) + 9.0_dp * vy) * bf
      fn(:, :, 5) = p5 - inv_tau_f * (p5 - WD * rh * (1.0_dp + 3.0_dp * (vx + vy) + 4.5_dp * (vx + vy)**2 - uu)) + &
           gp * WD * (3.0_dp * (1.0_dp - vy) + 9.0_dp * (vx + vy)) * bf
      fn(:, :, 6) = p6 - inv_tau_f * (p6 - WD * rh * (1.0_dp + 3.0_dp * (-vx + vy) + 4.5_dp * (-vx + vy)**2 - uu)) + &
           gp * WD * (3.0_dp * (1.0_dp - vy) + 9.0_dp * (-vx + vy)) * bf
      fn(:, :, 7) = p7 - inv_tau_f * (p7 - WD * rh * (1.0_dp + 3.0_dp * (-vx - vy) + 4.5_dp * (-vx - vy)**2 - uu)) + &
           gp * WD * (3.0_dp * (-1.0_dp - vy) - 9.0_dp * (-vx - vy)) * bf
      fn(:, :, 8) = p8 - inv_tau_f * (p8 - WD * rh * (1.0_dp + 3.0_dp * (vx - vy) + 4.5_dp * (vx - vy)**2 - uu)) + &
           gp * WD * (3.0_dp * (-1.0_dp - vy) - 9.0_dp * (vx - vy)) * bf

      gn(:, :, 0) = q0 - inv_tau_t * (q0 - T0 * tt)
      gn(:, :, 1) = q1 - inv_tau_t * (q1 - TA * tt * (1.0_dp + 3.0_dp * vx))
      gn(:, :, 2) = q2 - inv_tau_t * (q2 - TA * tt * (1.0_dp + 3.0_dp * vy))
      gn(:, :, 3) = q3 - inv_tau_t * (q3 - TA * tt * (1.0_dp - 3.0_dp * vx))
      gn(:, :, 4) = q4 - inv_tau_t * (q4 - TA * tt * (1.0_dp - 3.0_dp * vy))

      deallocate(p0, p1, p2, p3, p4, p5, p6, p7, p8, q0, q1, q2, q3, q4, rh, vx, vy, tt, bf, uu)

    case default
      call lbm_dc_opt_dp(f, fn, g, gn, nx, ny, inv_tau_f, inv_tau_t, g_alpha)
    end select
  end subroutine lbm_bench_step_dp

  !> Branch-free, 100% device-resident SIMD/GPU Fortran 2018 do concurrent LBM (real64).
  pure subroutine lbm_dc_opt_dp(f, fn, g, gn, nx, ny, inv_tau_f, inv_tau_t, g_alpha)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: f(nx, ny, 0:8), g(nx, ny, 0:4)
    real(dp), intent(out) :: fn(nx, ny, 0:8), gn(nx, ny, 0:4)
    real(dp), intent(in) :: inv_tau_f, inv_tau_t, g_alpha
    integer :: i, j, im, ip, jm, jp, k, n_ring
    real(dp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8
    real(dp) :: g0, g1, g2, g3, g4
    real(dp) :: rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, u2, base_u
    real(dp) :: bx, by, bp, bm, f3y, f6u, f9x, s_m3uy
    real(dp) :: r_w0, r_wa, r_wd, t_a, gp, om_f, om_t
    real(dp) :: itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd
    real(dp), parameter :: W0 = 4.0_dp / 9.0_dp, WA = 1.0_dp / 9.0_dp, WD = 1.0_dp / 36.0_dp
    real(dp), parameter :: T0 = 1.0_dp / 3.0_dp, TA = 1.0_dp / 6.0_dp

    om_f   = 1.0_dp - inv_tau_f
    om_t   = 1.0_dp - inv_tau_t
    gp     = 1.0_dp - 0.5_dp * inv_tau_f
    itf_w0 = inv_tau_f * W0
    itf_wa = inv_tau_f * WA
    itf_wd = inv_tau_f * WD
    itt_t0 = inv_tau_t * T0
    itt_ta = inv_tau_t * TA
    gp_w0  = gp * W0
    gp_wa  = gp * WA
    gp_wd  = gp * WD

    do concurrent (j = 2:ny - 1, i = 2:nx - 1) local( &
         f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
         rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, u2, base_u, &
         bx, by, bp, bm, f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy)
      g0 = g(i,     j,     0); g1 = g(i - 1, j,     1); g2 = g(i,     j - 1, 2)
      g3 = g(i + 1, j,     3); g4 = g(i,     j + 1, 4)
      f0 = f(i,     j,     0); f1 = f(i - 1, j,     1); f2 = f(i,     j - 1, 2)
      f3 = f(i + 1, j,     3); f4 = f(i,     j + 1, 4); f5 = f(i - 1, j - 1, 5)
      f6 = f(i + 1, j - 1, 6); f7 = f(i + 1, j + 1, 7); f8 = f(i - 1, j + 1, 8)

      tc      = g0 + g1 + g2 + g3 + g4
      rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
      inv_rho = 1.0_dp / rho
      fy      = g_alpha * (tc - 0.5_dp)
      ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
      uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_dp * fy) * inv_rho
      ux3     = 3.0_dp * ux
      uy3     = 3.0_dp * uy

      t_a = itt_ta * tc
      gn(i, j, 0) = om_t * g0 + itt_t0 * tc
      gn(i, j, 1) = om_t * g1 + t_a * (1.0_dp + ux3)
      gn(i, j, 2) = om_t * g2 + t_a * (1.0_dp + uy3)
      gn(i, j, 3) = om_t * g3 + t_a * (1.0_dp - ux3)
      gn(i, j, 4) = om_t * g4 + t_a * (1.0_dp - uy3)

      u2     = 1.5_dp * (ux * ux + uy * uy)
      base_u = 1.0_dp - u2
      uxp    = ux3 + uy3;    uxm = ux3 - uy3
      bx     = base_u + 0.5_dp * ux3 * ux3
      by     = base_u + 0.5_dp * uy3 * uy3
      bp     = base_u + 0.5_dp * uxp * uxp
      bm     = base_u + 0.5_dp * uxm * uxm
      r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
      f3y    = 3.0_dp * fy;  f6u  = 6.0_dp * uy * fy; f9x = 9.0_dp * ux * fy
      s_m3uy = -0.5_dp * f6u

      fn(i, j, 0) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy
      fn(i, j, 1) = om_f * f1 + r_wa * (bx + ux3) + gp_wa * s_m3uy
      fn(i, j, 2) = om_f * f2 + r_wa * (by + uy3) + gp_wa * (f3y + f6u)
      fn(i, j, 3) = om_f * f3 + r_wa * (bx - ux3) + gp_wa * s_m3uy
      fn(i, j, 4) = om_f * f4 + r_wa * (by - uy3) + gp_wa * (f6u - f3y)
      fn(i, j, 5) = om_f * f5 + r_wd * (bp + uxp) + gp_wd * (f3y + f9x + f6u)
      fn(i, j, 6) = om_f * f6 + r_wd * (bm - uxm) + gp_wd * (f3y - f9x + f6u)
      fn(i, j, 7) = om_f * f7 + r_wd * (bp - uxp) + gp_wd * (f9x + f6u - f3y)
      fn(i, j, 8) = om_f * f8 + r_wd * (bm + uxm) + gp_wd * (f6u - f3y - f9x)
    end do

    n_ring = 2 * nx + 2 * (ny - 2)
    do concurrent (k = 1:n_ring) local( &
         i, j, im, ip, jm, jp, &
         f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
         rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, u2, base_u, &
         bx, by, bp, bm, f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy)
      if (k <= nx) then
        i = k; j = 1
      else if (k <= 2 * nx) then
        i = k - nx; j = ny
      else if (k <= 2 * nx + ny - 2) then
        i = 1; j = k - 2 * nx + 1
      else
        i = nx; j = k - 2 * nx - (ny - 2) + 1
      end if
      im = merge(nx, i - 1, i == 1)
      ip = merge(1,  i + 1, i == nx)
      jm = merge(ny, j - 1, j == 1)
      jp = merge(1,  j + 1, j == ny)

      g0 = g(i,  j,  0); g1 = g(im, j,  1); g2 = g(i,  jm, 2)
      g3 = g(ip, j,  3); g4 = g(i,  jp, 4)
      f0 = f(i,  j,  0); f1 = f(im, j,  1); f2 = f(i,  jm, 2)
      f3 = f(ip, j,  3); f4 = f(i,  jp, 4); f5 = f(im, jm, 5)
      f6 = f(ip, jm, 6); f7 = f(ip, jp, 7); f8 = f(im, jp, 8)

      tc      = g0 + g1 + g2 + g3 + g4
      rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
      inv_rho = 1.0_dp / rho
      fy      = g_alpha * (tc - 0.5_dp)
      ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
      uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_dp * fy) * inv_rho
      ux3     = 3.0_dp * ux
      uy3     = 3.0_dp * uy

      t_a = itt_ta * tc
      gn(i, j, 0) = om_t * g0 + itt_t0 * tc
      gn(i, j, 1) = om_t * g1 + t_a * (1.0_dp + ux3)
      gn(i, j, 2) = om_t * g2 + t_a * (1.0_dp + uy3)
      gn(i, j, 3) = om_t * g3 + t_a * (1.0_dp - ux3)
      gn(i, j, 4) = om_t * g4 + t_a * (1.0_dp - uy3)

      u2     = 1.5_dp * (ux * ux + uy * uy)
      base_u = 1.0_dp - u2
      uxp    = ux3 + uy3;    uxm = ux3 - uy3
      bx     = base_u + 0.5_dp * ux3 * ux3
      by     = base_u + 0.5_dp * uy3 * uy3
      bp     = base_u + 0.5_dp * uxp * uxp
      bm     = base_u + 0.5_dp * uxm * uxm
      r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
      f3y    = 3.0_dp * fy;  f6u  = 6.0_dp * uy * fy; f9x = 9.0_dp * ux * fy
      s_m3uy = -0.5_dp * f6u

      fn(i, j, 0) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy
      fn(i, j, 1) = om_f * f1 + r_wa * (bx + ux3) + gp_wa * s_m3uy
      fn(i, j, 2) = om_f * f2 + r_wa * (by + uy3) + gp_wa * (f3y + f6u)
      fn(i, j, 3) = om_f * f3 + r_wa * (bx - ux3) + gp_wa * s_m3uy
      fn(i, j, 4) = om_f * f4 + r_wa * (by - uy3) + gp_wa * (f6u - f3y)
      fn(i, j, 5) = om_f * f5 + r_wd * (bp + uxp) + gp_wd * (f3y + f9x + f6u)
      fn(i, j, 6) = om_f * f6 + r_wd * (bm - uxm) + gp_wd * (f3y - f9x + f6u)
      fn(i, j, 7) = om_f * f7 + r_wd * (bp - uxp) + gp_wd * (f9x + f6u - f3y)
      fn(i, j, 8) = om_f * f8 + r_wd * (bm + uxm) + gp_wd * (f6u - f3y - f9x)
    end do
  end subroutine lbm_dc_opt_dp

  !> Odd multiple of 32 real32 floats (128 B cache line) >= nx to eliminate L1D/L2/MALL
  !> power-of-2 set-associative aliasing across Row-Bundled Padded SoA planes q(ldx, 0:13, ny).
  pure integer function lbm_bundled_ldx(nx) result(ldx)
    integer, intent(in) :: nx
    ldx = ((max(1, nx) + 31) / 32) * 32
    if (mod(ldx / 32, 2) == 0) ldx = ldx + 32
  end function lbm_bundled_ldx

  !> Wave 39 Roofline-tuned 2D D2Q9+D2Q5 thermal LBM step on Row-Bundled Padded SoA
  !> q(ldx, 0:13, ny) (planes 0:8 = fluid f, planes 9:13 = thermal g).
  !> - GPU path (is_gpu=.true.): single full-domain aligned do concurrent (j=1:ny, i=1:nx),
  !>   zero 2nd boundary kernel launch, 14x lower TLB pressure, pair-wise low-VGPR register release.
  !> - CPU path (is_gpu=.false.): 1D outer do concurrent (j=1:ny) with L1D-blocked (IB=256)
  !>   unit-stride sequential interior loop so 16-wide AVX-512 vectorization runs at full width.
  pure subroutine lbm_bench_step_bundled_sp(q, qn, nx, ny, ldx, inv_tau_f, inv_tau_t, g_alpha, is_gpu)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(in) :: q(ldx, 0:13, ny)
    real(sp), intent(out) :: qn(ldx, 0:13, ny)
    real(sp), intent(in) :: inv_tau_f, inv_tau_t, g_alpha
    logical, intent(in) :: is_gpu
    integer, parameter :: IB = 256
    integer :: i, j, i0, i1, im, ip, jm, jp
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8
    real(sp) :: g0, g1, g2, g3, g4
    real(sp) :: rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, base_u
    real(sp) :: bb, f3y, f6u, f9x, s_m3uy
    real(sp) :: r_w0, r_wa, r_wd, t_a, gp, om_f, om_t
    real(sp) :: itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd
    real(sp), parameter :: W0 = 4.0_sp / 9.0_sp, WA = 1.0_sp / 9.0_sp, WD = 1.0_sp / 36.0_sp
    real(sp), parameter :: T0 = 1.0_sp / 3.0_sp, TA = 1.0_sp / 6.0_sp

    om_f   = 1.0_sp - inv_tau_f
    om_t   = 1.0_sp - inv_tau_t
    gp     = 1.0_sp - 0.5_sp * inv_tau_f
    itf_w0 = inv_tau_f * W0
    itf_wa = inv_tau_f * WA
    itf_wd = inv_tau_f * WD
    itt_t0 = inv_tau_t * T0
    itt_ta = inv_tau_t * TA
    gp_w0  = gp * W0
    gp_wa  = gp * WA
    gp_wd  = gp * WD

    if (is_gpu) then
      ! Single full-domain 128B-aligned GPU kernel (zero 2nd boundary launch, <=96 VGPRs).
      do concurrent (j = 1:ny, i = 1:nx) local( &
           im, ip, jm, jp, f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
           rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, base_u, bb, &
           f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy)
        im = merge(nx, i - 1, i == 1)
        ip = merge(1,  i + 1, i == nx)
        jm = merge(ny, j - 1, j == 1)
        jp = merge(1,  j + 1, j == ny)

        g0 = q(i,  9,  j);  g1 = q(im, 10, j);  g2 = q(i,  11, jm)
        g3 = q(ip, 12, j);  g4 = q(i,  13, jp)
        tc = g0 + g1 + g2 + g3 + g4
        qn(i, 9, j) = om_t * g0 + itt_t0 * tc

        f0 = q(i,  0, j);  f1 = q(im, 1, j);  f2 = q(i,  2, jm)
        f3 = q(ip, 3, j);  f4 = q(i,  4, jp); f5 = q(im, 5, jm)
        f6 = q(ip, 6, jm); f7 = q(ip, 7, jp); f8 = q(im, 8, jp)

        rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
        inv_rho = 1.0_sp / rho
        fy      = g_alpha * (tc - 0.5_sp)
        ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
        uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) * inv_rho
        ux3     = 3.0_sp * ux
        uy3     = 3.0_sp * uy

        t_a = itt_ta * tc
        qn(i, 10, j) = om_t * g1 + t_a * (1.0_sp + ux3)
        qn(i, 11, j) = om_t * g2 + t_a * (1.0_sp + uy3)
        qn(i, 12, j) = om_t * g3 + t_a * (1.0_sp - ux3)
        qn(i, 13, j) = om_t * g4 + t_a * (1.0_sp - uy3)

        base_u = 1.0_sp - 1.5_sp * (ux * ux + uy * uy)
        r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
        f3y    = 3.0_sp * fy;  f6u  = 6.0_sp * uy * fy; f9x = 9.0_sp * ux * fy
        s_m3uy = -0.5_sp * f6u

        qn(i, 0, j) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy

        bb = base_u + 0.5_sp * ux3 * ux3
        qn(i, 1, j) = om_f * f1 + r_wa * (bb + ux3) + gp_wa * s_m3uy
        qn(i, 3, j) = om_f * f3 + r_wa * (bb - ux3) + gp_wa * s_m3uy

        bb = base_u + 0.5_sp * uy3 * uy3
        qn(i, 2, j) = om_f * f2 + r_wa * (bb + uy3) + gp_wa * (f3y + f6u)
        qn(i, 4, j) = om_f * f4 + r_wa * (bb - uy3) + gp_wa * (f6u - f3y)

        uxp = ux3 + uy3
        bb  = base_u + 0.5_sp * uxp * uxp
        qn(i, 5, j) = om_f * f5 + r_wd * (bb + uxp) + gp_wd * (f3y + f9x + f6u)
        qn(i, 7, j) = om_f * f7 + r_wd * (bb - uxp) + gp_wd * (f9x + f6u - f3y)

        uxm = ux3 - uy3
        bb  = base_u + 0.5_sp * uxm * uxm
        qn(i, 6, j) = om_f * f6 + r_wd * (bb - uxm) + gp_wd * (f3y - f9x + f6u)
        qn(i, 8, j) = om_f * f8 + r_wd * (bb + uxm) + gp_wd * (f6u - f3y - f9x)
      end do
    else
      ! CPU 1D row-parallel AVX-512 kernel with L1D blocking (IB=256) and peeled x-boundaries.
      do concurrent (j = 1:ny) local( &
           jm, jp, i0, i1, i, f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
           rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, base_u, bb, &
           f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy)
        jm = merge(ny, j - 1, j == 1)
        jp = merge(1,  j + 1, j == ny)

        ! Left boundary i = 1.
        call lbm_bundled_cell_sp(q, qn, ldx, ny, 1, j, nx, min(nx, 2), jm, jp, &
             om_f, om_t, itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd, g_alpha)

        ! L1D-blocked branch-free SIMD interior (i = 2 .. nx - 1).
        do i0 = 2, nx - 1, IB
          i1 = min(nx - 1, i0 + IB - 1)
          do i = i0, i1
            g0 = q(i,     9,  j);  g1 = q(i - 1, 10, j);  g2 = q(i,     11, jm)
            g3 = q(i + 1, 12, j);  g4 = q(i,     13, jp)
            tc = g0 + g1 + g2 + g3 + g4
            qn(i, 9, j) = om_t * g0 + itt_t0 * tc

            f0 = q(i,     0, j);  f1 = q(i - 1, 1, j);  f2 = q(i,     2, jm)
            f3 = q(i + 1, 3, j);  f4 = q(i,     4, jp); f5 = q(i - 1, 5, jm)
            f6 = q(i + 1, 6, jm); f7 = q(i + 1, 7, jp); f8 = q(i - 1, 8, jp)

            rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
            inv_rho = 1.0_sp / rho
            fy      = g_alpha * (tc - 0.5_sp)
            ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
            uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) * inv_rho
            ux3     = 3.0_sp * ux
            uy3     = 3.0_sp * uy

            t_a = itt_ta * tc
            qn(i, 10, j) = om_t * g1 + t_a * (1.0_sp + ux3)
            qn(i, 11, j) = om_t * g2 + t_a * (1.0_sp + uy3)
            qn(i, 12, j) = om_t * g3 + t_a * (1.0_sp - ux3)
            qn(i, 13, j) = om_t * g4 + t_a * (1.0_sp - uy3)

            base_u = 1.0_sp - 1.5_sp * (ux * ux + uy * uy)
            r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
            f3y    = 3.0_sp * fy;  f6u  = 6.0_sp * uy * fy; f9x = 9.0_sp * ux * fy
            s_m3uy = -0.5_sp * f6u

            qn(i, 0, j) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy

            bb = base_u + 0.5_sp * ux3 * ux3
            qn(i, 1, j) = om_f * f1 + r_wa * (bb + ux3) + gp_wa * s_m3uy
            qn(i, 3, j) = om_f * f3 + r_wa * (bb - ux3) + gp_wa * s_m3uy

            bb = base_u + 0.5_sp * uy3 * uy3
            qn(i, 2, j) = om_f * f2 + r_wa * (bb + uy3) + gp_wa * (f3y + f6u)
            qn(i, 4, j) = om_f * f4 + r_wa * (bb - uy3) + gp_wa * (f6u - f3y)

            uxp = ux3 + uy3
            bb  = base_u + 0.5_sp * uxp * uxp
            qn(i, 5, j) = om_f * f5 + r_wd * (bb + uxp) + gp_wd * (f3y + f9x + f6u)
            qn(i, 7, j) = om_f * f7 + r_wd * (bb - uxp) + gp_wd * (f9x + f6u - f3y)

            uxm = ux3 - uy3
            bb  = base_u + 0.5_sp * uxm * uxm
            qn(i, 6, j) = om_f * f6 + r_wd * (bb - uxm) + gp_wd * (f3y - f9x + f6u)
            qn(i, 8, j) = om_f * f8 + r_wd * (bb + uxm) + gp_wd * (f6u - f3y - f9x)
          end do
        end do

        ! Right boundary i = nx.
        if (nx > 1) then
          call lbm_bundled_cell_sp(q, qn, ldx, ny, nx, j, nx - 1, 1, jm, jp, &
               om_f, om_t, itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd, g_alpha)
        end if
      end do
    end if
  end subroutine lbm_bench_step_bundled_sp

  pure subroutine lbm_bundled_cell_sp(q, qn, ldx, ny, i, j, im, ip, jm, jp, &
       om_f, om_t, itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd, g_alpha)
    integer, intent(in) :: ldx, ny, i, j, im, ip, jm, jp
    real(sp), intent(in) :: q(ldx, 0:13, ny)
    real(sp), intent(inout) :: qn(ldx, 0:13, ny)
    real(sp), intent(in) :: om_f, om_t, itf_w0, itf_wa, itf_wd, itt_t0, itt_ta
    real(sp), intent(in) :: gp_w0, gp_wa, gp_wd, g_alpha
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4
    real(sp) :: rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, base_u, bb
    real(sp) :: f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy

    g0 = q(i,  9,  j);  g1 = q(im, 10, j);  g2 = q(i,  11, jm)
    g3 = q(ip, 12, j);  g4 = q(i,  13, jp)
    tc = g0 + g1 + g2 + g3 + g4
    qn(i, 9, j) = om_t * g0 + itt_t0 * tc

    f0 = q(i,  0, j);  f1 = q(im, 1, j);  f2 = q(i,  2, jm)
    f3 = q(ip, 3, j);  f4 = q(i,  4, jp); f5 = q(im, 5, jm)
    f6 = q(ip, 6, jm); f7 = q(ip, 7, jp); f8 = q(im, 8, jp)

    rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
    inv_rho = 1.0_sp / rho
    fy      = g_alpha * (tc - 0.5_sp)
    ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
    uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) * inv_rho
    ux3     = 3.0_sp * ux
    uy3     = 3.0_sp * uy

    t_a = itt_ta * tc
    qn(i, 10, j) = om_t * g1 + t_a * (1.0_sp + ux3)
    qn(i, 11, j) = om_t * g2 + t_a * (1.0_sp + uy3)
    qn(i, 12, j) = om_t * g3 + t_a * (1.0_sp - ux3)
    qn(i, 13, j) = om_t * g4 + t_a * (1.0_sp - uy3)

    base_u = 1.0_sp - 1.5_sp * (ux * ux + uy * uy)
    r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
    f3y    = 3.0_sp * fy;  f6u  = 6.0_sp * uy * fy; f9x = 9.0_sp * ux * fy
    s_m3uy = -0.5_sp * f6u

    qn(i, 0, j) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy
    bb = base_u + 0.5_sp * ux3 * ux3
    qn(i, 1, j) = om_f * f1 + r_wa * (bb + ux3) + gp_wa * s_m3uy
    qn(i, 3, j) = om_f * f3 + r_wa * (bb - ux3) + gp_wa * s_m3uy
    bb = base_u + 0.5_sp * uy3 * uy3
    qn(i, 2, j) = om_f * f2 + r_wa * (bb + uy3) + gp_wa * (f3y + f6u)
    qn(i, 4, j) = om_f * f4 + r_wa * (bb - uy3) + gp_wa * (f6u - f3y)
    uxp = ux3 + uy3; bb = base_u + 0.5_sp * uxp * uxp
    qn(i, 5, j) = om_f * f5 + r_wd * (bb + uxp) + gp_wd * (f3y + f9x + f6u)
    qn(i, 7, j) = om_f * f7 + r_wd * (bb - uxp) + gp_wd * (f9x + f6u - f3y)
    uxm = ux3 - uy3; bb = base_u + 0.5_sp * uxm * uxm
    qn(i, 6, j) = om_f * f6 + r_wd * (bb - uxm) + gp_wd * (f3y - f9x + f6u)
    qn(i, 8, j) = om_f * f8 + r_wd * (bb + uxm) + gp_wd * (f6u - f3y - f9x)
  end subroutine lbm_bundled_cell_sp

  !> Wave 44 1-Array Bit-Exact AA-Pattern (Bailey et al. 2009) 2D D2Q9+D2Q5 LBM step
  !> on Row-Bundled Odd-128B Padded SoA q(ldx, 0:13, ny).
  !>   - Halves memory footprint (1 array instead of 2) and eliminates x86 RFO write-allocate.
  !>   - Odd step (step_odd=.true.): pull-collide-push in-place to exact same neighbor slot
  !>     with opposite direction index (100% race-free bijection across all cells and 128B planes).
  !>   - Even step (step_odd=.false.): 100% local zero-neighbor in-place read-OPP / write-dir.
  !>   - Bit-exact (0.00E+00 drift) against 2-array lbm_bench_step_bundled_sp for any step count.
  pure subroutine lbm_bench_step_aa_sp(q, nx, ny, ldx, inv_tau_f, inv_tau_t, g_alpha, step_odd, is_gpu)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(inout) :: q(ldx, 0:13, ny)
    real(sp), intent(in) :: inv_tau_f, inv_tau_t, g_alpha
    logical, intent(in) :: step_odd, is_gpu
    integer, parameter :: IB = 256
    integer :: i, j, i0, i1, im, ip, jm, jp
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8
    real(sp) :: g0, g1, g2, g3, g4
    real(sp) :: rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, base_u
    real(sp) :: bb, f3y, f6u, f9x, s_m3uy
    real(sp) :: r_w0, r_wa, r_wd, t_a, gp, om_f, om_t
    real(sp) :: itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd
    real(sp), parameter :: W0 = 4.0_sp / 9.0_sp, WA = 1.0_sp / 9.0_sp, WD = 1.0_sp / 36.0_sp
    real(sp), parameter :: T0 = 1.0_sp / 3.0_sp, TA = 1.0_sp / 6.0_sp

    om_f   = 1.0_sp - inv_tau_f
    om_t   = 1.0_sp - inv_tau_t
    gp     = 1.0_sp - 0.5_sp * inv_tau_f
    itf_w0 = inv_tau_f * W0
    itf_wa = inv_tau_f * WA
    itf_wd = inv_tau_f * WD
    itt_t0 = inv_tau_t * T0
    itt_ta = inv_tau_t * TA
    gp_w0  = gp * W0
    gp_wa  = gp * WA
    gp_wd  = gp * WD

    if (.not. step_odd) then
      ! AA-Even: 100% local in-place (zero neighbors, zero boundaries, 100% coalesced).
      if (is_gpu) then
        do concurrent (j = 1:ny, i = 1:nx) local( &
             f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
             rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, base_u, bb, &
             f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy)
          g0 = q(i,  9, j);  g1 = q(i, 12, j);  g2 = q(i, 13, j)
          g3 = q(i, 10, j);  g4 = q(i, 11, j)
          tc = g0 + g1 + g2 + g3 + g4
          q(i, 9, j) = om_t * g0 + itt_t0 * tc

          f0 = q(i, 0, j);  f1 = q(i, 3, j);  f2 = q(i, 4, j)
          f3 = q(i, 1, j);  f4 = q(i, 2, j);  f5 = q(i, 7, j)
          f6 = q(i, 8, j);  f7 = q(i, 5, j);  f8 = q(i, 6, j)

          rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
          inv_rho = 1.0_sp / rho
          fy      = g_alpha * (tc - 0.5_sp)
          ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
          uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) * inv_rho
          ux3     = 3.0_sp * ux
          uy3     = 3.0_sp * uy

          t_a = itt_ta * tc
          q(i, 10, j) = om_t * g1 + t_a * (1.0_sp + ux3)
          q(i, 11, j) = om_t * g2 + t_a * (1.0_sp + uy3)
          q(i, 12, j) = om_t * g3 + t_a * (1.0_sp - ux3)
          q(i, 13, j) = om_t * g4 + t_a * (1.0_sp - uy3)

          base_u = 1.0_sp - 1.5_sp * (ux * ux + uy * uy)
          r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
          f3y    = 3.0_sp * fy;  f6u  = 6.0_sp * uy * fy; f9x = 9.0_sp * ux * fy
          s_m3uy = -0.5_sp * f6u

          q(i, 0, j) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy

          bb = base_u + 0.5_sp * ux3 * ux3
          q(i, 1, j) = om_f * f1 + r_wa * (bb + ux3) + gp_wa * s_m3uy
          q(i, 3, j) = om_f * f3 + r_wa * (bb - ux3) + gp_wa * s_m3uy

          bb = base_u + 0.5_sp * uy3 * uy3
          q(i, 2, j) = om_f * f2 + r_wa * (bb + uy3) + gp_wa * (f3y + f6u)
          q(i, 4, j) = om_f * f4 + r_wa * (bb - uy3) + gp_wa * (f6u - f3y)

          uxp = ux3 + uy3
          bb  = base_u + 0.5_sp * uxp * uxp
          q(i, 5, j) = om_f * f5 + r_wd * (bb + uxp) + gp_wd * (f3y + f9x + f6u)
          q(i, 7, j) = om_f * f7 + r_wd * (bb - uxp) + gp_wd * (f9x + f6u - f3y)

          uxm = ux3 - uy3
          bb  = base_u + 0.5_sp * uxm * uxm
          q(i, 6, j) = om_f * f6 + r_wd * (bb - uxm) + gp_wd * (f3y - f9x + f6u)
          q(i, 8, j) = om_f * f8 + r_wd * (bb + uxm) + gp_wd * (f6u - f3y - f9x)
        end do
      else
        do concurrent (j = 1:ny) local( &
             i0, i1, i, f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
             rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, base_u, bb, &
             f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy)
          do i0 = 1, nx, IB
            i1 = min(nx, i0 + IB - 1)
            do i = i0, i1
              g0 = q(i,  9, j);  g1 = q(i, 12, j);  g2 = q(i, 13, j)
              g3 = q(i, 10, j);  g4 = q(i, 11, j)
              tc = g0 + g1 + g2 + g3 + g4
              q(i, 9, j) = om_t * g0 + itt_t0 * tc

              f0 = q(i, 0, j);  f1 = q(i, 3, j);  f2 = q(i, 4, j)
              f3 = q(i, 1, j);  f4 = q(i, 2, j);  f5 = q(i, 7, j)
              f6 = q(i, 8, j);  f7 = q(i, 5, j);  f8 = q(i, 6, j)

              rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
              inv_rho = 1.0_sp / rho
              fy      = g_alpha * (tc - 0.5_sp)
              ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
              uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) * inv_rho
              ux3     = 3.0_sp * ux
              uy3     = 3.0_sp * uy

              t_a = itt_ta * tc
              q(i, 10, j) = om_t * g1 + t_a * (1.0_sp + ux3)
              q(i, 11, j) = om_t * g2 + t_a * (1.0_sp + uy3)
              q(i, 12, j) = om_t * g3 + t_a * (1.0_sp - ux3)
              q(i, 13, j) = om_t * g4 + t_a * (1.0_sp - uy3)

              base_u = 1.0_sp - 1.5_sp * (ux * ux + uy * uy)
              r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
              f3y    = 3.0_sp * fy;  f6u  = 6.0_sp * uy * fy; f9x = 9.0_sp * ux * fy
              s_m3uy = -0.5_sp * f6u

              q(i, 0, j) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy

              bb = base_u + 0.5_sp * ux3 * ux3
              q(i, 1, j) = om_f * f1 + r_wa * (bb + ux3) + gp_wa * s_m3uy
              q(i, 3, j) = om_f * f3 + r_wa * (bb - ux3) + gp_wa * s_m3uy

              bb = base_u + 0.5_sp * uy3 * uy3
              q(i, 2, j) = om_f * f2 + r_wa * (bb + uy3) + gp_wa * (f3y + f6u)
              q(i, 4, j) = om_f * f4 + r_wa * (bb - uy3) + gp_wa * (f6u - f3y)

              uxp = ux3 + uy3
              bb  = base_u + 0.5_sp * uxp * uxp
              q(i, 5, j) = om_f * f5 + r_wd * (bb + uxp) + gp_wd * (f3y + f9x + f6u)
              q(i, 7, j) = om_f * f7 + r_wd * (bb - uxp) + gp_wd * (f9x + f6u - f3y)

              uxm = ux3 - uy3
              bb  = base_u + 0.5_sp * uxm * uxm
              q(i, 6, j) = om_f * f6 + r_wd * (bb - uxm) + gp_wd * (f3y - f9x + f6u)
              q(i, 8, j) = om_f * f8 + r_wd * (bb + uxm) + gp_wd * (f6u - f3y - f9x)
            end do
          end do
        end do
      end if
      return
    end if

    ! AA-Odd: pull-collide-push in-place to the exact same neighbor slots with OPP swap.
    if (is_gpu) then
      do concurrent (j = 1:ny, i = 1:nx) local( &
           im, ip, jm, jp, f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
           rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, base_u, bb, &
           f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy)
        im = merge(nx, i - 1, i == 1)
        ip = merge(1,  i + 1, i == nx)
        jm = merge(ny, j - 1, j == 1)
        jp = merge(1,  j + 1, j == ny)

        g0 = q(i,  9,  j);  g1 = q(im, 10, j);  g2 = q(i,  11, jm)
        g3 = q(ip, 12, j);  g4 = q(i,  13, jp)
        tc = g0 + g1 + g2 + g3 + g4
        q(i, 9, j) = om_t * g0 + itt_t0 * tc

        f0 = q(i,  0, j);  f1 = q(im, 1, j);  f2 = q(i,  2, jm)
        f3 = q(ip, 3, j);  f4 = q(i,  4, jp); f5 = q(im, 5, jm)
        f6 = q(ip, 6, jm); f7 = q(ip, 7, jp); f8 = q(im, 8, jp)

        rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
        inv_rho = 1.0_sp / rho
        fy      = g_alpha * (tc - 0.5_sp)
        ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
        uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) * inv_rho
        ux3     = 3.0_sp * ux
        uy3     = 3.0_sp * uy

        t_a = itt_ta * tc
        q(ip, 12, j)  = om_t * g1 + t_a * (1.0_sp + ux3)
        q(i,  13, jp) = om_t * g2 + t_a * (1.0_sp + uy3)
        q(im, 10, j)  = om_t * g3 + t_a * (1.0_sp - ux3)
        q(i,  11, jm) = om_t * g4 + t_a * (1.0_sp - uy3)

        base_u = 1.0_sp - 1.5_sp * (ux * ux + uy * uy)
        r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
        f3y    = 3.0_sp * fy;  f6u  = 6.0_sp * uy * fy; f9x = 9.0_sp * ux * fy
        s_m3uy = -0.5_sp * f6u

        q(i, 0, j) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy

        bb = base_u + 0.5_sp * ux3 * ux3
        q(ip, 3, j) = om_f * f1 + r_wa * (bb + ux3) + gp_wa * s_m3uy
        q(im, 1, j) = om_f * f3 + r_wa * (bb - ux3) + gp_wa * s_m3uy

        bb = base_u + 0.5_sp * uy3 * uy3
        q(i, 4, jp) = om_f * f2 + r_wa * (bb + uy3) + gp_wa * (f3y + f6u)
        q(i, 2, jm) = om_f * f4 + r_wa * (bb - uy3) + gp_wa * (f6u - f3y)

        uxp = ux3 + uy3
        bb  = base_u + 0.5_sp * uxp * uxp
        q(ip, 7, jp) = om_f * f5 + r_wd * (bb + uxp) + gp_wd * (f3y + f9x + f6u)
        q(im, 5, jm) = om_f * f7 + r_wd * (bb - uxp) + gp_wd * (f9x + f6u - f3y)

        uxm = ux3 - uy3
        bb  = base_u + 0.5_sp * uxm * uxm
        q(im, 8, jp) = om_f * f6 + r_wd * (bb - uxm) + gp_wd * (f3y - f9x + f6u)
        q(ip, 6, jm) = om_f * f8 + r_wd * (bb + uxm) + gp_wd * (f6u - f3y - f9x)
      end do
    else
      do concurrent (j = 1:ny) local( &
           jm, jp, i0, i1, i, f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
           rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, base_u, bb, &
           f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy)
        jm = merge(ny, j - 1, j == 1)
        jp = merge(1,  j + 1, j == ny)

        call lbm_aa_odd_cell_sp(q, ldx, ny, 1, j, nx, min(nx, 2), jm, jp, &
             om_f, om_t, itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd, g_alpha)

        do i0 = 2, nx - 1, IB
          i1 = min(nx - 1, i0 + IB - 1)
          do i = i0, i1
            g0 = q(i,     9,  j);  g1 = q(i - 1, 10, j);  g2 = q(i,     11, jm)
            g3 = q(i + 1, 12, j);  g4 = q(i,     13, jp)
            tc = g0 + g1 + g2 + g3 + g4
            q(i, 9, j) = om_t * g0 + itt_t0 * tc

            f0 = q(i,     0, j);  f1 = q(i - 1, 1, j);  f2 = q(i,     2, jm)
            f3 = q(i + 1, 3, j);  f4 = q(i,     4, jp); f5 = q(i - 1, 5, jm)
            f6 = q(i + 1, 6, jm); f7 = q(i + 1, 7, jp); f8 = q(i - 1, 8, jp)

            rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
            inv_rho = 1.0_sp / rho
            fy      = g_alpha * (tc - 0.5_sp)
            ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
            uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) * inv_rho
            ux3     = 3.0_sp * ux
            uy3     = 3.0_sp * uy

            t_a = itt_ta * tc
            q(i + 1, 12, j)  = om_t * g1 + t_a * (1.0_sp + ux3)
            q(i,     13, jp) = om_t * g2 + t_a * (1.0_sp + uy3)
            q(i - 1, 10, j)  = om_t * g3 + t_a * (1.0_sp - ux3)
            q(i,     11, jm) = om_t * g4 + t_a * (1.0_sp - uy3)

            base_u = 1.0_sp - 1.5_sp * (ux * ux + uy * uy)
            r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
            f3y    = 3.0_sp * fy;  f6u  = 6.0_sp * uy * fy; f9x = 9.0_sp * ux * fy
            s_m3uy = -0.5_sp * f6u

            q(i, 0, j) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy

            bb = base_u + 0.5_sp * ux3 * ux3
            q(i + 1, 3, j) = om_f * f1 + r_wa * (bb + ux3) + gp_wa * s_m3uy
            q(i - 1, 1, j) = om_f * f3 + r_wa * (bb - ux3) + gp_wa * s_m3uy

            bb = base_u + 0.5_sp * uy3 * uy3
            q(i, 4, jp) = om_f * f2 + r_wa * (bb + uy3) + gp_wa * (f3y + f6u)
            q(i, 2, jm) = om_f * f4 + r_wa * (bb - uy3) + gp_wa * (f6u - f3y)

            uxp = ux3 + uy3
            bb  = base_u + 0.5_sp * uxp * uxp
            q(i + 1, 7, jp) = om_f * f5 + r_wd * (bb + uxp) + gp_wd * (f3y + f9x + f6u)
            q(i - 1, 5, jm) = om_f * f7 + r_wd * (bb - uxp) + gp_wd * (f9x + f6u - f3y)

            uxm = ux3 - uy3
            bb  = base_u + 0.5_sp * uxm * uxm
            q(i - 1, 8, jp) = om_f * f6 + r_wd * (bb - uxm) + gp_wd * (f3y - f9x + f6u)
            q(i + 1, 6, jm) = om_f * f8 + r_wd * (bb + uxm) + gp_wd * (f6u - f3y - f9x)
          end do
        end do

        if (nx > 1) then
          call lbm_aa_odd_cell_sp(q, ldx, ny, nx, j, nx - 1, 1, jm, jp, &
               om_f, om_t, itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd, g_alpha)
        end if
      end do
    end if
  end subroutine lbm_bench_step_aa_sp

  pure subroutine lbm_aa_odd_cell_sp(q, ldx, ny, i, j, im, ip, jm, jp, &
       om_f, om_t, itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd, g_alpha)
    integer, intent(in) :: ldx, ny, i, j, im, ip, jm, jp
    real(sp), intent(inout) :: q(ldx, 0:13, ny)
    real(sp), intent(in) :: om_f, om_t, itf_w0, itf_wa, itf_wd, itt_t0, itt_ta
    real(sp), intent(in) :: gp_w0, gp_wa, gp_wd, g_alpha
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4
    real(sp) :: rho, inv_rho, ux, uy, ux3, uy3, uxp, uxm, tc, fy, base_u, bb
    real(sp) :: f3y, f6u, f9x, r_w0, r_wa, r_wd, t_a, s_m3uy

    g0 = q(i,  9,  j);  g1 = q(im, 10, j);  g2 = q(i,  11, jm)
    g3 = q(ip, 12, j);  g4 = q(i,  13, jp)
    tc = g0 + g1 + g2 + g3 + g4
    q(i, 9, j) = om_t * g0 + itt_t0 * tc

    f0 = q(i,  0, j);  f1 = q(im, 1, j);  f2 = q(i,  2, jm)
    f3 = q(ip, 3, j);  f4 = q(i,  4, jp); f5 = q(im, 5, jm)
    f6 = q(ip, 6, jm); f7 = q(ip, 7, jp); f8 = q(im, 8, jp)

    rho     = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
    inv_rho = 1.0_sp / rho
    fy      = g_alpha * (tc - 0.5_sp)
    ux      = (f1 - f3 + f5 - f6 - f7 + f8) * inv_rho
    uy      = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_sp * fy) * inv_rho
    ux3     = 3.0_sp * ux
    uy3     = 3.0_sp * uy

    t_a = itt_ta * tc
    q(ip, 12, j)  = om_t * g1 + t_a * (1.0_sp + ux3)
    q(i,  13, jp) = om_t * g2 + t_a * (1.0_sp + uy3)
    q(im, 10, j)  = om_t * g3 + t_a * (1.0_sp - ux3)
    q(i,  11, jm) = om_t * g4 + t_a * (1.0_sp - uy3)

    base_u = 1.0_sp - 1.5_sp * (ux * ux + uy * uy)
    r_w0   = itf_w0 * rho; r_wa = itf_wa * rho; r_wd = itf_wd * rho
    f3y    = 3.0_sp * fy;  f6u  = 6.0_sp * uy * fy; f9x = 9.0_sp * ux * fy
    s_m3uy = -0.5_sp * f6u

    q(i, 0, j) = om_f * f0 + r_w0 * base_u + gp_w0 * s_m3uy
    bb = base_u + 0.5_sp * ux3 * ux3
    q(ip, 3, j) = om_f * f1 + r_wa * (bb + ux3) + gp_wa * s_m3uy
    q(im, 1, j) = om_f * f3 + r_wa * (bb - ux3) + gp_wa * s_m3uy
    bb = base_u + 0.5_sp * uy3 * uy3
    q(i, 4, jp) = om_f * f2 + r_wa * (bb + uy3) + gp_wa * (f3y + f6u)
    q(i, 2, jm) = om_f * f4 + r_wa * (bb - uy3) + gp_wa * (f6u - f3y)
    uxp = ux3 + uy3; bb = base_u + 0.5_sp * uxp * uxp
    q(ip, 7, jp) = om_f * f5 + r_wd * (bb + uxp) + gp_wd * (f3y + f9x + f6u)
    q(im, 5, jm) = om_f * f7 + r_wd * (bb - uxp) + gp_wd * (f9x + f6u - f3y)
    uxm = ux3 - uy3; bb = base_u + 0.5_sp * uxm * uxm
    q(im, 8, jp) = om_f * f6 + r_wd * (bb - uxm) + gp_wd * (f3y - f9x + f6u)
    q(ip, 6, jm) = om_f * f8 + r_wd * (bb + uxm) + gp_wd * (f6u - f3y - f9x)
  end subroutine lbm_aa_odd_cell_sp

  !> Unpack 1-array AA lattice q(ldx, 0:13, ny) to canonical (f_out, g_out) after even or odd steps.
  pure subroutine lbm_aa_unpack_dp(q, f_out, g_out, nx, ny, ldx, after_odd)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(in) :: q(ldx, 0:13, ny)
    logical, intent(in) :: after_odd
    real(dp), intent(out) :: f_out(nx, ny, 0:8), g_out(nx, ny, 0:4)
    integer :: i, j, im, ip, jm, jp, p

    if (.not. after_odd) then
      do j = 1, ny
        do p = 0, 8; f_out(1:nx, j, p) = real(q(1:nx, p, j), dp); end do
        do p = 0, 4; g_out(1:nx, j, p) = real(q(1:nx, 9 + p, j), dp); end do
      end do
    else
      do j = 1, ny
        jm = merge(ny, j - 1, j == 1)
        jp = merge(1,  j + 1, j == ny)
        do i = 1, nx
          im = merge(nx, i - 1, i == 1)
          ip = merge(1,  i + 1, i == nx)
          f_out(i, j, 0) = real(q(i,  0, j),  dp)
          f_out(i, j, 1) = real(q(ip, 3, j),  dp)
          f_out(i, j, 2) = real(q(i,  4, jp), dp)
          f_out(i, j, 3) = real(q(im, 1, j),  dp)
          f_out(i, j, 4) = real(q(i,  2, jm), dp)
          f_out(i, j, 5) = real(q(ip, 7, jp), dp)
          f_out(i, j, 6) = real(q(im, 8, jp), dp)
          f_out(i, j, 7) = real(q(im, 5, jm), dp)
          f_out(i, j, 8) = real(q(ip, 6, jm), dp)
          g_out(i, j, 0) = real(q(i,  9,  j),  dp)
          g_out(i, j, 1) = real(q(ip, 12, j),  dp)
          g_out(i, j, 2) = real(q(i,  13, jp), dp)
          g_out(i, j, 3) = real(q(im, 10, j),  dp)
          g_out(i, j, 4) = real(q(i,  11, jm), dp)
        end do
      end do
    end if
  end subroutine lbm_aa_unpack_dp

end module swirltran_lbm
