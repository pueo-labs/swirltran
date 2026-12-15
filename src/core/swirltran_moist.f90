!> Wave 5 moisture, saturation adjustment, and cumulus cloud solver (Kernel K11).
!>
!> Implements Bolton (1980) saturation vapour pressure, branch-free 4-step
!> Newton saturation adjustment conserving total water q_t = q_v + q_c and
!> liquid-water potential temperature theta_l to round-off, moist Boussinesq
!> buoyancy b = g * (theta_v' / theta_0 - q_c - q_r), surface evaporation,
!> optional Kessler warm rain, and a diurnal heating/cooling cycle on a
!> staggered 2D MAC grid. See docs/math/weather-and-lbm.md.
module swirltran_moist
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform32
  use swirltran_reduce, only: pairwise_sum2d_sp, bit_checksum_sp
  use swirltran_grid, only: BC_WALL, mac_grid_t, grid_init, grid_destroy, grid_zero, &
       apply_velocity_bc, compute_divergence, subtract_pressure_grad, &
       scale_free_divergence, max_velocity
  use swirltran_pressure, only: PRES_EXACT_DCT, pressure_solver_t, &
       pressure_init, pressure_destroy, pressure_solve
  use swirltran_advect, only: ADV_MACCORMACK, advect_scalar, advect_velocity
  use swirltran_forcing, only: diffuse_scalar_ftcs, diffuse_velocity_ftcs
  implicit none
  private

  public :: CP_DRY, RD_DRY, RV_VAP, LV_COND, EPS_MOIST, P0_REF, G_ACCEL
  public :: moist_sim_t, moist_diag_t
  public :: bolton_esat_dp, qsat_dp, saturation_adjust_dp, saturation_adjust_sp
  public :: moist_init, moist_destroy, moist_init_clouds, moist_step
  public :: moist_diagnostics, moist_display_field, moist_checksum

  real(dp), parameter :: CP_DRY    = 1004.0_dp
  real(dp), parameter :: RD_DRY    = 287.0_dp
  real(dp), parameter :: RV_VAP    = 461.5_dp
  real(dp), parameter :: LV_COND   = 2.5e6_dp
  real(dp), parameter :: EPS_MOIST = 0.622_dp
  real(dp), parameter :: P0_REF    = 1.0e5_dp
  real(dp), parameter :: G_ACCEL   = 9.81_dp
  real(dp), parameter :: KAPPA_DRY = RD_DRY / CP_DRY
  real(sp), parameter :: RV_OVER_RD_M1 = real(RV_VAP / RD_DRY - 1.0_dp, sp)
  real(dp), parameter :: PI_DP     = 3.14159265358979323846_dp

  type :: moist_diag_t
    real(dp) :: total_water = 0.0_dp
    real(dp) :: cloud_water = 0.0_dp
    real(dp) :: rain_water = 0.0_dp
    real(dp) :: max_qc = 0.0_dp
    real(dp) :: cloud_frac = 0.0_dp
    real(dp) :: max_w = 0.0_dp
    real(dp) :: div_sf = 0.0_dp
  end type moist_diag_t

  type :: moist_sim_t
    type(mac_grid_t) :: grid
    type(pressure_solver_t) :: pres
    integer :: adv_scheme = ADV_MACCORMACK
    integer :: step_count = 0
    integer(i64) :: seed = 42_i64
    type(rng_t) :: rng
    real(sp) :: domain_h_m = 4000.0_sp
    real(sp) :: dt = 2.0_sp
    real(sp) :: nu = 8.0_sp
    real(sp) :: kappa = 8.0_sp
    real(sp) :: theta0 = 300.0_sp
    real(dp) :: sim_time = 0.0_dp
    real(dp) :: last_div_sf = 0.0_dp
    logical :: surface_flux_on = .true.
    logical :: warm_rain_on = .false.
    logical :: diurnal_on = .true.
    real(dp) :: diurnal_period_s = 600.0_dp
    real(sp) :: heat_flux = 0.060_sp
    real(sp) :: evap_flux = 2.4e-5_sp
    real(sp) :: rain_thresh = 1.2e-3_sp
    real(sp) :: rain_tau = 45.0_sp
    real(sp) :: rain_vfall = 4.0_sp
    ! Hydrostatic vertical profiles (1:ny, j=1 ground, j=ny top).
    real(sp), allocatable :: p_ref(:)
    real(sp), allocatable :: exner(:)
    real(sp), allocatable :: theta_bg(:)
    real(sp), allocatable :: theta_v_bg(:)
    ! Prognostic thermodynamic scalars (1:nx, 1:ny).
    real(sp), allocatable :: theta(:, :)
    real(sp), allocatable :: qv(:, :)
    real(sp), allocatable :: qc(:, :)
    real(sp), allocatable :: qr(:, :)
    real(sp), allocatable :: tmp(:, :)
  end type moist_sim_t

contains

  !> Bolton (1980) saturation vapour pressure e_s(T) in Pa for T in K.
  pure elemental function bolton_esat_dp(tk) result(es)
    real(dp), intent(in) :: tk
    real(dp) :: es, tc
    tc = max(-80.0_dp, min(80.0_dp, tk - 273.15_dp))
    es = 611.2_dp * exp(17.67_dp * tc / (tc + 243.5_dp))
  end function bolton_esat_dp

  !> Saturation mixing ratio r_s(T, p) = eps * e_s / (p - e_s).
  pure elemental function qsat_dp(tk, p_pa) result(qs)
    real(dp), intent(in) :: tk, p_pa
    real(dp) :: qs, es
    es = bolton_esat_dp(tk)
    qs = EPS_MOIST * es / max(100.0_dp, p_pa - es)
  end function qsat_dp

  !> 4-step branch-free exact Newton saturation adjustment in real64.
  !> Conserves q_t = q_v + q_c and theta_l = theta - (L_v / (c_p * Pi)) * q_c.
  pure subroutine saturation_adjust_dp(tk, p_pa, qv, qc, th)
    real(dp), intent(inout) :: tk, qv, qc, th
    real(dp), intent(in) :: p_pa
    real(dp) :: pi_ex, es, qs, dqs, dl, tc, p_s
    integer :: k

    p_s = max(100.0_dp, p_pa)
    pi_ex = (p_s / P0_REF)**KAPPA_DRY
    do k = 1, 4
      tc = max(-80.0_dp, min(80.0_dp, tk - 273.15_dp))
      es = bolton_esat_dp(tk)
      qs = EPS_MOIST * es / max(100.0_dp, p_s - es)
      ! Exact d(r_s)/dT = r_s * (p / (p - e_s)) * (17.67 * 243.5 / (Tc + 243.5)^2).
      dqs = qs * (p_s / max(100.0_dp, p_s - es)) * &
            17.67_dp * 243.5_dp / ((tc + 243.5_dp)**2)
      dl = (qv - qs) / (1.0_dp + (LV_COND / CP_DRY) * dqs)
      dl = max(-qc, min(qv, dl))
      qv = qv - dl
      qc = qc + dl
      tk = tk + (LV_COND / CP_DRY) * dl
    end do
    qv = max(0.0_dp, qv)
    qc = max(0.0_dp, qc)
    th = tk / pi_ex
  end subroutine saturation_adjust_dp

  !> Single-precision cell wrapper executing saturation adjustment in real64 internally.
  pure subroutine saturation_adjust_sp(th, qv, qc, p_pa, exner_val)
    real(sp), intent(inout) :: th, qv, qc
    real(sp), intent(in) :: p_pa, exner_val
    real(dp) :: tk_d, qv_d, qc_d, th_d, p_d

    th_d = real(th, dp)
    p_d = real(p_pa, dp)
    tk_d = th_d * real(exner_val, dp)
    qv_d = max(0.0_dp, real(qv, dp))
    qc_d = max(0.0_dp, real(qc, dp))
    call saturation_adjust_dp(tk_d, p_d, qv_d, qc_d, th_d)
    th = real(th_d, sp)
    qv = real(qv_d, sp)
    qc = real(qc_d, sp)
  end subroutine saturation_adjust_sp

  !> Initialize moist cloud solver and hydrostatic reference atmosphere.
  subroutine moist_init(sim, nx, ny, domain_h_m, dt, adv_scheme, st, seed)
    type(moist_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny, adv_scheme
    real(sp), intent(in) :: domain_h_m, dt
    type(status_t), intent(out) :: st
    integer(i64), intent(in), optional :: seed
    real(sp) :: h_m
    real(dp) :: z_m, t_env, p_z
    integer :: j

    st = status_ok()
    if (nx < 4 .or. ny < 4) then
      st = status_fail(STAT_INVALID_ARG, 'moist_init: nx and ny must be >= 4')
      return
    end if
    if (.not. ieee_is_finite(domain_h_m) .or. .not. ieee_is_finite(dt)) then
      st = status_fail(STAT_INVALID_ARG, 'moist_init: domain_h_m and dt must be finite')
      return
    end if
    if (domain_h_m <= 100.0_sp .or. dt <= 0.0_sp) then
      st = status_fail(STAT_INVALID_ARG, 'moist_init: domain_h_m > 100 and dt > 0 required')
      return
    end if
    h_m = domain_h_m / real(ny, sp)
    call grid_init(sim%grid, nx, ny, h_m, BC_WALL, st)
    if (.not. status_is_ok(st)) return

    call pressure_init(sim%pres, nx, ny, h_m, BC_WALL, PRES_EXACT_DCT, st)
    if (.not. status_is_ok(st)) then
      call grid_destroy(sim%grid)
      return
    end if

    sim%domain_h_m = domain_h_m
    sim%dt = dt
    sim%adv_scheme = adv_scheme
    sim%nu = 6.0_sp
    sim%kappa = 6.0_sp
    sim%theta0 = 300.0_sp
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%last_div_sf = 0.0_dp
    sim%seed = 42_i64
    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)

    allocate(sim%p_ref(ny), sim%exner(ny), sim%theta_bg(ny), sim%theta_v_bg(ny))
    allocate(sim%theta(nx, ny), sim%qv(nx, ny), sim%qc(nx, ny), sim%qr(nx, ny), sim%tmp(nx, ny))

    ! Conditionally unstable cumulus sounding: T_surf = 296 K, lapse rate 8.0 K/km
    ! (dry-stable since < 9.8 K/km, moist-unstable once lifted past LCL).
    do j = 1, ny
      z_m = (real(j, dp) - 0.5_dp) * real(h_m, dp)
      t_env = max(180.0_dp, 296.0_dp - 0.0080_dp * z_m)
      p_z = P0_REF * (t_env / 296.0_dp)**(G_ACCEL / (RD_DRY * 0.0080_dp))
      sim%p_ref(j) = real(p_z, sp)
      sim%exner(j) = real((p_z / P0_REF)**KAPPA_DRY, sp)
      sim%theta_bg(j) = real(t_env / ((p_z / P0_REF)**KAPPA_DRY), sp)
      sim%theta_v_bg(j) = sim%theta_bg(j)
    end do
    sim%theta = 0.0_sp
    sim%qv = 0.0_sp
    sim%qc = 0.0_sp
    sim%qr = 0.0_sp
    sim%tmp = 0.0_sp
  end subroutine moist_init

  subroutine moist_destroy(sim)
    type(moist_sim_t), intent(inout) :: sim
    if (allocated(sim%p_ref)) deallocate(sim%p_ref)
    if (allocated(sim%exner)) deallocate(sim%exner)
    if (allocated(sim%theta_bg)) deallocate(sim%theta_bg)
    if (allocated(sim%theta_v_bg)) deallocate(sim%theta_v_bg)
    if (allocated(sim%theta)) deallocate(sim%theta)
    if (allocated(sim%qv)) deallocate(sim%qv)
    if (allocated(sim%qc)) deallocate(sim%qc)
    if (allocated(sim%qr)) deallocate(sim%qr)
    if (allocated(sim%tmp)) deallocate(sim%tmp)
    call pressure_destroy(sim%pres)
    call grid_destroy(sim%grid)
  end subroutine moist_destroy

  !> Initialize a humid boundary layer with gentle buoyant warm/moist thermals
  !> that lift through the lifting condensation level (LCL) into cumulus clouds.
  subroutine moist_init_clouds(sim, seed, warm_rain, diurnal)
    type(moist_sim_t), intent(inout) :: sim
    integer(i64), intent(in), optional :: seed
    logical, intent(in), optional :: warm_rain, diurnal
    integer :: nx, ny, i, j
    real(dp) :: h_m, z_m, x_frac, qs_bg, rh_z, t_env, bubble
    real(sp) :: r

    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)
    call grid_zero(sim%grid)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%surface_flux_on = .true.
    sim%warm_rain_on = .false.
    if (present(warm_rain)) sim%warm_rain_on = warm_rain
    sim%diurnal_on = .true.
    if (present(diurnal)) sim%diurnal_on = diurnal

    nx = sim%grid%nx
    ny = sim%grid%ny
    h_m = real(sim%grid%h, dp)

    do j = 1, ny
      z_m = (real(j, dp) - 0.5_dp) * h_m
      t_env = real(sim%theta_bg(j), dp) * real(sim%exner(j), dp)
      qs_bg = qsat_dp(t_env, real(sim%p_ref(j), dp))
      ! Humid marine boundary layer (RH ~ 94% near surface), drier aloft.
      rh_z = min(0.95_dp, 0.93_dp * exp(-z_m / 3600.0_dp) + 0.14_dp)
      sim%theta_v_bg(j) = sim%theta_bg(j) * (1.0_sp + RV_OVER_RD_M1 * real(rh_z * qs_bg, sp))
      do i = 1, nx
        x_frac = (real(i, dp) - 0.5_dp) / real(nx, dp)
        call rng_uniform32(sim%rng, r)
        ! Three warm moist surface thermals to trigger lively cumulus towers.
        bubble = 1.8_dp * exp(-((x_frac - 0.28_dp) / 0.12_dp)**2 - ((z_m - 450.0_dp) / 380.0_dp)**2) + &
                 2.1_dp * exp(-((x_frac - 0.54_dp) / 0.11_dp)**2 - ((z_m - 400.0_dp) / 350.0_dp)**2) + &
                 1.6_dp * exp(-((x_frac - 0.78_dp) / 0.11_dp)**2 - ((z_m - 440.0_dp) / 360.0_dp)**2) + &
                 0.18_dp * (real(r, dp) - 0.5_dp) * exp(-z_m / 900.0_dp)
        sim%theta(i, j) = sim%theta_bg(j) + real(bubble, sp)
        sim%qv(i, j) = real(min(0.99_dp, rh_z + 0.08_dp * bubble / 2.1_dp) * qs_bg, sp)
        sim%qc(i, j) = 0.0_sp
        sim%qr(i, j) = 0.0_sp
      end do
    end do
  end subroutine moist_init_clouds

  !> Advance one time step of the moist cumulus cloud solver.
  pure subroutine moist_step(sim)
    type(moist_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j, j_heat
    real(sp) :: h, dt, b_lo, b_hi, phase_gain, auto_r, fall_frac, w_z, z_m
    real(dp) :: umax, res_tol, phase

    nx = sim%grid%nx
    ny = sim%grid%ny
    h = sim%grid%h
    dt = sim%dt

    ! 1. Surface sensible heat & moisture evaporation (diurnal cycle).
    if (sim%surface_flux_on) then
      if (sim%diurnal_on) then
        phase = sim%sim_time / max(1.0_dp, sim%diurnal_period_s)
        ! Positive solar heating in first half-cycle, radiative cooling in second half.
        phase_gain = real(sin(2.0_dp * PI_DP * phase), sp)
      else
        phase_gain = 1.0_sp
      end if
      j_heat = max(1, min(ny, nint(375.0_sp / h)))
      do j = 1, j_heat
        z_m = (real(j, sp) - 0.5_sp) * h
        w_z = 1.25_sp * exp(-z_m / 230.0_sp)
        do i = 1, nx
          if (phase_gain >= 0.0_sp) then
            sim%theta(i, j) = sim%theta(i, j) + dt * sim%heat_flux * phase_gain * w_z
            sim%qv(i, j) = sim%qv(i, j) + dt * sim%evap_flux * phase_gain * w_z
          else
            ! Evening surface cooling relaxes warm surface layer back toward background.
            sim%theta(i, j) = sim%theta(i, j) + dt * 0.015_sp * phase_gain * &
                 max(0.0_sp, sim%theta(i, j) - sim%theta_bg(j)) * w_z
          end if
        end do
      end do
      if (sim%diurnal_on .and. phase_gain < 0.0_sp) then
        ! Evening dry-air entrainment and subsidence mixing dissolves clouds once
        ! daytime solar heating ends (rate-independent exponential decay).
        do concurrent (j = 1:ny, i = 1:nx)
          sim%theta(i, j) = sim%theta_bg(j) + (sim%theta(i, j) - sim%theta_bg(j)) * &
               exp(dt * 0.014_sp * phase_gain)
          sim%qv(i, j) = sim%qv(i, j) * exp(dt * 0.015_sp * phase_gain)
          sim%qc(i, j) = sim%qc(i, j) * exp(dt * 0.018_sp * phase_gain)
        end do
      end if
    end if

    ! 2. Advect and diffuse MAC velocity.
    call advect_velocity(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
         BC_WALL, sim%adv_scheme, sim%grid%u_tmp, sim%grid%v_tmp, &
         sim%grid%u_hat, sim%grid%u_lo, sim%grid%u_hi, &
         sim%grid%v_hat, sim%grid%v_lo, sim%grid%v_hi)
    sim%grid%u = sim%grid%u_tmp
    sim%grid%v = sim%grid%v_tmp
    if (sim%nu > 0.0_sp) then
      call diffuse_velocity_ftcs(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, &
           h, dt, sim%nu, BC_WALL, sim%grid%u_tmp, sim%grid%v_tmp)
    end if

    ! 3. Moist Boussinesq buoyancy force on vertical faces v(i, j):
    !    b = g * ((theta_v - theta_v_bg) / theta_v_bg - q_c - q_r), zero for resting humid air.
    do concurrent (j = 1:ny - 1, i = 1:nx) local(b_lo, b_hi)
      b_lo = real(G_ACCEL, sp) * ( &
           (sim%theta(i, j) * (1.0_sp + RV_OVER_RD_M1 * sim%qv(i, j)) - sim%theta_v_bg(j)) / &
           max(1.0_sp, sim%theta_v_bg(j)) - sim%qc(i, j) - sim%qr(i, j))
      b_hi = real(G_ACCEL, sp) * ( &
           (sim%theta(i, j + 1) * (1.0_sp + RV_OVER_RD_M1 * sim%qv(i, j + 1)) - sim%theta_v_bg(j + 1)) / &
           max(1.0_sp, sim%theta_v_bg(j + 1)) - sim%qc(i, j + 1) - sim%qr(i, j + 1))
      sim%grid%v(i, j) = sim%grid%v(i, j) + 0.5_sp * dt * (b_lo + b_hi)
    end do

    ! 4. Exact incompressible pressure projection.
    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, BC_WALL)
    call compute_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, sim%grid%div, nx, ny, h)
    sim%grid%div = sim%grid%div / dt
    umax = max_velocity(sim%grid%u, sim%grid%v, nx, ny)
    res_tol = 1.0e-5_dp * max(umax, 1.0e-9_dp) / (real(dt, dp) * real(h, dp))
    call pressure_solve(sim%pres, sim%grid%div, sim%grid%mask, sim%grid%p, res_tol)
    call subtract_pressure_grad(sim%grid%u, sim%grid%v, sim%grid%p, sim%grid%mask, &
         nx, ny, h, dt, BC_WALL)
    sim%last_div_sf = scale_free_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny)

    ! 5. Advect and diffuse theta, qv, qc (and optional qr).
    call advect_scalar(sim%theta, sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
         BC_WALL, sim%adv_scheme, sim%tmp, sim%grid%s_hat, sim%grid%s_back, &
         sim%grid%s_lo, sim%grid%s_hi)
    sim%theta = sim%tmp
    call advect_scalar(sim%qv, sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
         BC_WALL, sim%adv_scheme, sim%tmp, sim%grid%s_hat, sim%grid%s_back, &
         sim%grid%s_lo, sim%grid%s_hi)
    sim%qv = max(0.0_sp, sim%tmp)
    call advect_scalar(sim%qc, sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
         BC_WALL, sim%adv_scheme, sim%tmp, sim%grid%s_hat, sim%grid%s_back, &
         sim%grid%s_lo, sim%grid%s_hi)
    sim%qc = max(0.0_sp, sim%tmp)
    if (sim%warm_rain_on) then
      call advect_scalar(sim%qr, sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
           BC_WALL, sim%adv_scheme, sim%tmp, sim%grid%s_hat, sim%grid%s_back, &
           sim%grid%s_lo, sim%grid%s_hi)
      sim%qr = max(0.0_sp, sim%tmp)
    end if

    if (sim%kappa > 0.0_sp) then
      call diffuse_scalar_ftcs(sim%theta, sim%grid%mask, nx, ny, h, dt, sim%kappa, BC_WALL, sim%tmp)
      call diffuse_scalar_ftcs(sim%qv, sim%grid%mask, nx, ny, h, dt, sim%kappa, BC_WALL, sim%tmp)
      call diffuse_scalar_ftcs(sim%qc, sim%grid%mask, nx, ny, h, dt, sim%kappa, BC_WALL, sim%tmp)
      if (sim%warm_rain_on) then
        call diffuse_scalar_ftcs(sim%qr, sim%grid%mask, nx, ny, h, dt, sim%kappa, BC_WALL, sim%tmp)
      end if
    end if

    ! 6. 4-step Newton saturation adjustment (latent heat release + cloud formation).
    do concurrent (j = 1:ny, i = 1:nx)
      call saturation_adjust_sp(sim%theta(i, j), sim%qv(i, j), sim%qc(i, j), &
           sim%p_ref(j), sim%exner(j))
    end do

    ! 7. Optional Kessler warm rain exact exponential autoconversion + sedimentation.
    if (sim%warm_rain_on) then
      do concurrent (j = 1:ny, i = 1:nx) local(auto_r)
        if (sim%qc(i, j) > sim%rain_thresh) then
          auto_r = (sim%qc(i, j) - sim%rain_thresh) * &
               (1.0_sp - exp(-dt / max(sim%rain_tau, 1.0e-3_sp)))
          sim%qc(i, j) = sim%qc(i, j) - auto_r
          sim%qr(i, j) = sim%qr(i, j) + auto_r
        end if
      end do
      fall_frac = min(0.8_sp, sim%rain_vfall * dt / h)
      sim%tmp = sim%qr
      do j = 1, ny
        do i = 1, nx
          if (j < ny) then
            sim%qr(i, j) = (1.0_sp - fall_frac) * sim%tmp(i, j) + fall_frac * sim%tmp(i, j + 1)
          else
            sim%qr(i, j) = (1.0_sp - fall_frac) * sim%tmp(i, j)
          end if
        end do
      end do
    end if

    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + real(dt, dp)
  end subroutine moist_step

  !> Compute water budget, cloud fraction, peak liquid water, and divergence.
  pure function moist_diagnostics(sim) result(d)
    type(moist_sim_t), intent(in) :: sim
    type(moist_diag_t) :: d
    real(dp) :: cell_area
    integer :: ncloud

    cell_area = real(sim%grid%h, dp)**2
    d%cloud_water = pairwise_sum2d_sp(sim%qc) * cell_area
    d%rain_water  = pairwise_sum2d_sp(sim%qr) * cell_area
    d%total_water = pairwise_sum2d_sp(sim%qv) * cell_area + d%cloud_water + d%rain_water
    d%max_qc = real(maxval(sim%qc), dp)
    ncloud = count(sim%qc > 1.0e-5_sp)
    d%cloud_frac = real(ncloud, dp) / real(sim%grid%nx * sim%grid%ny, dp)
    d%max_w = max_velocity(sim%grid%u, sim%grid%v, sim%grid%nx, sim%grid%ny)
    d%div_sf = sim%last_div_sf
  end function moist_diagnostics

  !> Build top-down [0, 1] display field blending luminous cloud liquid water
  !> (Beer-Lambert optical depth) with subtle sub-cloud buoyant thermal glow.
  pure subroutine moist_display_field(sim, out_field)
    type(moist_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_field(sim%grid%nx, sim%grid%ny)
    integer :: i, j, ny, j_disp
    real(sp) :: cloud_lum, therm_glow

    ny = sim%grid%ny
    do j = 1, ny
      j_disp = ny - j + 1
      do i = 1, sim%grid%nx
        cloud_lum = 1.0_sp - exp(-950.0_sp * max(0.0_sp, sim%qc(i, j)))
        therm_glow = 0.22_sp * max(0.0_sp, min(1.0_sp, (sim%theta(i, j) - sim%theta_bg(j)) / 2.2_sp))
        out_field(i, j_disp) = max(0.0_sp, min(1.0_sp, max(cloud_lum, therm_glow) + 0.16_sp * cloud_lum))
      end do
    end do
  end subroutine moist_display_field

  pure function moist_checksum(sim) result(h)
    type(moist_sim_t), intent(in) :: sim
    integer(i64) :: h
    h = bit_checksum_sp(sim%theta)
    h = bit_checksum_sp(sim%qv, h)
    h = bit_checksum_sp(sim%qc, h)
    h = bit_checksum_sp(sim%qr, h)
    h = bit_checksum_sp(sim%grid%u, h)
    h = bit_checksum_sp(sim%grid%v, h)
  end function moist_checksum

end module swirltran_moist
