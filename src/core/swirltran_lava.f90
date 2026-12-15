!> Thermal two-phase Cahn-Hilliard + Boussinesq Lava Lamp convection solver.
!>
!> Pure standard Fortran 2018, terminal-free, zero external libraries.
!> Couples an incompressible staggered MAC Navier-Stokes fluid to an immiscible
!> wax phase-field phi in [0, 1] and temperature T in [0, 1] inside a tapered
!> hourglass glass vessel:
!>   - Cahn-Hilliard chemical potential:
!>       mu = 2 * phi * (1 - phi) * (1 - 2 * phi) - eps^2 * lap(phi)
!>       d(phi)/dt + (u . grad) phi = div(M * grad(mu))   (flux-conserving!)
!>   - Thermal buoyancy inversion (hot wax rises, cool wax sinks):
!>       F_y = g_wax * phi * (T - T_neutral) + g_fluid * (T - 0.5)
!>   - Korteweg capillary surface tension:
!>       F_st = sigma * mu * grad(phi)
!>   - Tapered glass lamp immersed boundary so blobs glide along the glass walls.
module swirltran_lava
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum2d_sp, bit_checksum_sp
  use swirltran_palette, only: DISPLAY_OLED, DISPLAY_CRT, DISPLAY_VECTOR, DISPLAY_LCD
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform64
  use swirltran_grid, only: mac_grid_t, BC_WALL, grid_init, grid_destroy, grid_zero, &
       apply_velocity_bc, compute_divergence, subtract_pressure_grad, &
       scale_free_divergence, max_velocity, kinetic_energy_dp
  use swirltran_advect, only: ADV_MACCORMACK, advect_velocity, advect_scalar
  use swirltran_pressure, only: pressure_solver_t, PRES_EXACT_DCT, &
       pressure_init, pressure_destroy, pressure_solve
  use swirltran_forcing, only: diffuse_velocity_ftcs, diffuse_scalar_ftcs
  implicit none
  private

  public :: lava_sim_t, lava_diag_t
  public :: lava_init, lava_destroy, lava_step, lava_stir, lava_pulse_heat
  public :: lava_diagnostics, lava_display_field, lava_render_rgb, lava_checksum

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: lava_sim_t
    type(mac_grid_t) :: grid
    type(pressure_solver_t) :: pres
    real(sp), allocatable :: temp(:, :)
    real(sp), allocatable :: temp_tmp(:, :)
    real(sp), allocatable :: mu(:, :)
    real(sp), allocatable :: coil_x(:)       ! precomputed 1D bottom heater Gaussian in x
    real(sp), allocatable :: coil_y(:)       ! precomputed 1D bottom heater Gaussian in y
    real(sp), allocatable :: bulb_x(:)       ! precomputed 1D display bulb glow in x
    real(sp), allocatable :: bulb_y(:)       ! precomputed 1D display bulb glow in y
    real(sp), allocatable :: vessel(:, :)    ! 1 inside glass lamp, 0 outside
    real(sp), allocatable :: rim(:, :)       ! glass specular rim highlight
    real(sp), allocatable :: gdx(:, :)       ! preallocated wax normal gradient x
    real(sp), allocatable :: gdy(:, :)       ! preallocated wax normal gradient y
    real(sp) :: g_wax = 5.4_sp
    real(sp) :: g_fluid = 0.55_sp
    real(sp) :: t_neutral = 0.49_sp
    real(sp) :: sigma = 0.16_sp
    real(sp) :: nu = 0.0022_sp
    real(sp) :: kappa = 0.0014_sp
    real(sp) :: heat_boost = 0.0_sp
    real(sp) :: dt = 0.006_sp
    real(dp) :: sim_time = 0.0_dp
    real(dp) :: init_wax_mass = 0.0_dp
    real(dp) :: last_div_sf = 0.0_dp
    integer :: step_count = 0
    logical :: show_vessel = .true.
  end type lava_sim_t

  type :: lava_diag_t
    real(dp) :: ke = 0.0_dp
    real(dp) :: wax_mass = 0.0_dp
    real(dp) :: mass_drift = 0.0_dp
    real(dp) :: mean_temp = 0.0_dp
    real(dp) :: div_sf = 0.0_dp
  end type lava_diag_t

contains

  !> Tapered classic hourglass glass vessel half-width x_half(y_norm) in normalized [0, 1].
  pure real(dp) function vessel_half_width(yn, aspect) result(hw)
    real(dp), intent(in) :: yn, aspect
    real(dp) :: base_w, w_prof

    ! Classic tapered bulb: widest near y=0.28, narrowing smoothly toward base and cap.
    if (yn < 0.28_dp) then
      w_prof = 0.72_dp + 0.28_dp * sin(0.5_dp * PI_DP * max(0.0_dp, yn) / 0.28_dp)
    else
      w_prof = 1.0_dp - 0.52_dp * ((min(1.0_dp, yn) - 0.28_dp) / 0.72_dp)**1.18_dp
    end if
    ! Keep graceful lamp proportions on wide terminal viewports.
    base_w = min(0.46_dp, 0.34_dp / max(0.75_dp, aspect * 0.56_dp))
    hw = max(0.14_dp, base_w * w_prof)
  end function vessel_half_width

  !> Initialize Lava Lamp solver with warm bottom wax pool and floating buoyant blobs.
  subroutine lava_init(sim, nx, ny, seed, st)
    type(lava_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny
    integer(i64), intent(in) :: seed
    type(status_t), intent(out) :: st
    type(rng_t) :: rng
    integer :: i, j, b
    real(dp) :: xn, yn, aspect, hw, dx_c, dist_w, phi_v, r_d, bx, by, br, u1, u2, u3
    real(dp) :: b_x(5), b_y(5), b_r(5), b_t(5), t_v

    st = status_ok()
    if (nx < 16 .or. ny < 16 .or. nx > 4096 .or. ny > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'lava_init: dimensions must be in 16..4096')
      return
    end if

    call grid_init(sim%grid, nx, ny, 1.0_sp / real(ny, sp), BC_WALL, st)
    if (.not. status_is_ok(st)) return
    call grid_zero(sim%grid)

    call pressure_init(sim%pres, nx, ny, sim%grid%h, BC_WALL, PRES_EXACT_DCT, st)
    if (.not. status_is_ok(st)) then
      call grid_destroy(sim%grid)
      return
    end if

    allocate(sim%temp(nx, ny), sim%temp_tmp(nx, ny), sim%mu(nx, ny))
    allocate(sim%coil_x(nx), sim%coil_y(ny), sim%bulb_x(nx), sim%bulb_y(ny))
    allocate(sim%vessel(nx, ny), sim%rim(nx, ny), sim%gdx(nx, ny), sim%gdy(nx, ny))

    do i = 1, nx
      xn = (real(i, dp) - 0.5_dp) / real(nx, dp) - 0.5_dp
      sim%coil_x(i) = real(exp(-(xn / 0.18_dp)**2), sp)
      sim%bulb_x(i) = real(exp(-(xn / 0.28_dp)**2), sp)
    end do
    do j = 1, ny
      yn = (real(j, dp) - 0.5_dp) / real(ny, dp)
      sim%coil_y(j) = real(exp(-((yn - 0.04_dp) / 0.065_dp)**2), sp)
      sim%bulb_y(j) = real(exp(-(yn / 0.42_dp)**2), sp)
    end do

    aspect = real(nx, dp) / real(ny, dp)
    call rng_seed(rng, seed)

    ! Seed 5 initial lava blobs (rising warm blobs + cooling sinking blobs) for instant life.
    b_x = [0.46_dp, 0.56_dp, 0.43_dp, 0.55_dp, 0.50_dp]
    b_y = [0.34_dp, 0.52_dp, 0.68_dp, 0.78_dp, 0.25_dp]
    b_r = [0.095_dp, 0.088_dp, 0.078_dp, 0.072_dp, 0.105_dp]
    b_t = [0.84_dp, 0.72_dp, 0.24_dp, 0.16_dp, 0.90_dp]
    do b = 1, 5
      call rng_uniform64(rng, u1)
      call rng_uniform64(rng, u2)
      call rng_uniform64(rng, u3)
      b_x(b) = 0.5_dp + (b_x(b) - 0.5_dp) * min(1.0_dp, 1.15_dp / max(1.0_dp, aspect)) + (u1 - 0.5_dp) * 0.04_dp
      b_y(b) = max(0.22_dp, min(0.82_dp, b_y(b) + (u2 - 0.5_dp) * 0.05_dp))
      b_r(b) = b_r(b) * (0.90_dp + 0.20_dp * u3)
    end do

    do j = 1, ny
      yn = (real(j, dp) - 0.5_dp) / real(ny, dp)
      hw = vessel_half_width(yn, aspect)
      do i = 1, nx
        xn = (real(i, dp) - 0.5_dp) / real(nx, dp)
        dx_c = abs(xn - 0.5_dp)
        if (yn >= 0.04_dp .and. yn <= 0.96_dp) then
          dist_w = (hw - dx_c) / max(0.015_dp, 2.0_dp / real(nx, dp))
          sim%vessel(i, j) = real(max(0.0_dp, min(1.0_dp, 0.5_dp + 0.5_dp * tanh(dist_w))), sp)
          sim%rim(i, j) = real(exp(-((dx_c - hw) / max(0.008_dp, 1.4_dp / real(nx, dp)))**2), sp)
        else
          sim%vessel(i, j) = 0.0_sp
          sim%rim(i, j) = 0.0_sp
        end if

        ! Undulating warm bottom wax pool + seeded rounded orbs inside the glass vessel.
        phi_v = 0.5_dp * (1.0_dp - tanh((yn - (0.18_dp + 0.032_dp * cos(4.0_dp * PI_DP * (xn - 0.5_dp)))) / 0.025_dp))
        t_v = 0.94_dp - 0.80_dp * yn
        do b = 1, 5
          bx = (xn - b_x(b)) * aspect
          by = yn - b_y(b)
          br = b_r(b)
          r_d = sqrt(bx * bx + by * by)
          if (r_d < br * 2.2_dp) then
            u1 = 0.5_dp * (1.0_dp - tanh((r_d - br) / 0.022_dp))
            if (u1 > phi_v) then
              phi_v = u1
              t_v = t_v * (1.0_dp - u1) + b_t(b) * u1
            else
              phi_v = min(1.0_dp, phi_v + 0.35_dp * u1)
            end if
          end if
        end do

        sim%grid%dye(i, j) = real(phi_v * real(sim%vessel(i, j), dp), sp)
        sim%temp(i, j)     = real(max(0.05_dp, min(1.0_dp, t_v)), sp)
      end do
    end do

    sim%temp_tmp = sim%temp
    sim%mu = 0.0_sp
    sim%sim_time = 0.0_dp
    sim%step_count = 0
    sim%heat_boost = 0.0_sp
    sim%init_wax_mass = pairwise_sum2d_sp(sim%grid%dye)
    call refresh_lava_grad(sim)
  end subroutine lava_init

  subroutine lava_destroy(sim)
    type(lava_sim_t), intent(inout) :: sim
    call pressure_destroy(sim%pres)
    call grid_destroy(sim%grid)
    if (allocated(sim%temp)) deallocate(sim%temp)
    if (allocated(sim%temp_tmp)) deallocate(sim%temp_tmp)
    if (allocated(sim%mu)) deallocate(sim%mu)
    if (allocated(sim%coil_x)) deallocate(sim%coil_x)
    if (allocated(sim%coil_y)) deallocate(sim%coil_y)
    if (allocated(sim%bulb_x)) deallocate(sim%bulb_x)
    if (allocated(sim%bulb_y)) deallocate(sim%bulb_y)
    if (allocated(sim%vessel)) deallocate(sim%vessel)
    if (allocated(sim%rim)) deallocate(sim%rim)
    if (allocated(sim%gdx)) deallocate(sim%gdx, sim%gdy)
    sim%step_count = 0
  end subroutine lava_destroy

  !> Advance the Lava Lamp by one coupled Cahn-Hilliard + thermal MAC timestep.
  subroutine lava_step(sim, st)
    type(lava_sim_t), intent(inout) :: sim
    type(status_t), intent(out) :: st
    integer :: nx, ny, i, j, sub, im, ip, jm, jp
    real(sp) :: h, dt, dt_eff, cfl_dt, inv_h2, eps2, mob_dt
    real(sp) :: phi_c, t_c, fy, lap_p, gx, gy, vm, t_bot, t_top, rad_x, yn
    real(dp) :: umax, res_tol

    st = status_ok()
    nx = sim%grid%nx
    ny = sim%grid%ny
    h = sim%grid%h
    dt = sim%dt

    umax = max_velocity(sim%grid%u, sim%grid%v, nx, ny)
    if (umax > 1.0e-5_dp) then
      cfl_dt = 0.35_sp * h / real(umax, sp)
      dt_eff = min(dt, cfl_dt)
    else
      dt_eff = dt
    end if
    dt_eff = max(1.0e-4_sp, dt_eff)

    ! 1. Thermal heating coil (bottom) & passive cooling cap (top) + ambient decay of boost.
    sim%heat_boost = max(0.0_sp, sim%heat_boost * 0.96_sp)
    t_bot = min(1.0_sp, 0.98_sp + 0.15_sp * sim%heat_boost)
    t_top = 0.06_sp
    do concurrent (j = 1:ny, i = 1:nx) local(yn, rad_x)
      yn = (real(j, sp) - 0.5_sp) / real(ny, sp)
      if (yn < 0.14_sp) then
        rad_x = sim%coil_x(i) * sim%coil_y(j)
        sim%temp(i, j) = sim%temp(i, j) + (0.045_sp + 0.06_sp * sim%heat_boost) * rad_x * (t_bot - sim%temp(i, j))
      else if (yn > 0.84_sp) then
        sim%temp(i, j) = sim%temp(i, j) + 0.055_sp * ((yn - 0.84_sp) / 0.16_sp) * (t_top - sim%temp(i, j))
      end if
    end do

    ! 2. Compute Cahn-Hilliard chemical potential mu = 2*phi*(1-phi)*(1-2*phi) - eps^2 * lap(phi).
    !    With eps = 1.15*h and mob_dt = 0.006*h^2, biharmonic checkerboard gain is
    !    0.006 * 1.3225 * 64 = 0.508 < 1.0 (strictly von Neumann stable, zero oscillations).
    inv_h2 = 1.0_sp / (h * h)
    eps2 = (1.15_sp * h)**2
    call compute_chem_potential(sim%grid%dye, sim%vessel, sim%show_vessel, sim%mu, nx, ny, inv_h2, eps2)

    ! 3. Thermal buoyancy inversion + Korteweg capillary surface-tension momentum forcing.
    do concurrent (j = 1:ny - 1, i = 1:nx) local(phi_c, t_c, fy, gy)
      phi_c = 0.5_sp * (sim%grid%dye(i, j) + sim%grid%dye(i, j + 1))
      t_c   = 0.5_sp * (sim%temp(i, j) + sim%temp(i, j + 1))
      fy = sim%g_wax * phi_c * (t_c - sim%t_neutral) + sim%g_fluid * (t_c - 0.5_sp)
      gy = (sim%grid%dye(i, j + 1) - sim%grid%dye(i, j)) / h
      fy = fy + sim%sigma * 0.5_sp * (sim%mu(i, j) + sim%mu(i, j + 1)) * gy
      sim%grid%v(i, j) = sim%grid%v(i, j) + dt_eff * fy
    end do
    do concurrent (j = 1:ny, i = 1:nx - 1) local(gx)
      gx = (sim%grid%dye(i + 1, j) - sim%grid%dye(i, j)) / h
      sim%grid%u(i, j) = sim%grid%u(i, j) + dt_eff * sim%sigma * 0.5_sp * (sim%mu(i, j) + sim%mu(i + 1, j)) * gx
    end do

    ! 4. Immersed-boundary tapered glass vessel damping (blobs glide smoothly inside the glass).
    if (sim%show_vessel) then
      do concurrent (j = 1:ny, i = 1:nx - 1) local(vm)
        vm = 0.5_sp * (sim%vessel(i, j) + sim%vessel(i + 1, j))
        sim%grid%u(i, j) = sim%grid%u(i, j) * (0.08_sp + 0.92_sp * vm)
      end do
      do concurrent (j = 1:ny - 1, i = 1:nx) local(vm)
        vm = 0.5_sp * (sim%vessel(i, j) + sim%vessel(i, j + 1))
        sim%grid%v(i, j) = sim%grid%v(i, j) * (0.08_sp + 0.92_sp * vm)
      end do
    end if

    ! 5. Viscous syrupy momentum diffusion + advection + exact DCT-II incompressible projection.
    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, sim%grid%bc)
    call diffuse_velocity_ftcs(sim%grid%u, sim%grid%v, sim%grid%mask, &
         nx, ny, h, dt_eff, sim%nu, sim%grid%bc, sim%grid%u_tmp, sim%grid%v_tmp)
    call advect_velocity(sim%grid%u, sim%grid%v, sim%grid%mask, &
         nx, ny, h, dt_eff, sim%grid%bc, ADV_MACCORMACK, &
         sim%grid%u_tmp, sim%grid%v_tmp, &
         sim%grid%u_hat, sim%grid%u_lo, sim%grid%u_hi, &
         sim%grid%v_hat, sim%grid%v_lo, sim%grid%v_hi)
    sim%grid%u = sim%grid%u_tmp
    sim%grid%v = sim%grid%v_tmp
    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, sim%grid%bc)
    call compute_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, sim%grid%div, nx, ny, h)
    sim%grid%div = sim%grid%div / dt_eff
    umax = max_velocity(sim%grid%u, sim%grid%v, nx, ny)
    res_tol = 1.0e-5_dp * max(umax, 1.0e-6_dp) / (real(dt_eff, dp) * real(h, dp))
    call pressure_solve(sim%pres, sim%grid%div, sim%grid%mask, sim%grid%p, res_tol)
    call subtract_pressure_grad(sim%grid%u, sim%grid%v, sim%grid%p, sim%grid%mask, &
         nx, ny, h, dt_eff, sim%grid%bc)
    sim%last_div_sf = scale_free_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny)
    if (sim%last_div_sf > 2.0e-6_dp) then
      call compute_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, sim%grid%div, nx, ny, h)
      sim%grid%div = sim%grid%div / dt_eff
      call pressure_solve(sim%pres, sim%grid%div, sim%grid%mask, sim%grid%p, res_tol)
      call subtract_pressure_grad(sim%grid%u, sim%grid%v, sim%grid%p, sim%grid%mask, &
           nx, ny, h, dt_eff, sim%grid%bc)
      sim%last_div_sf = scale_free_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny)
    end if

    ! 6. Advect & diffuse temperature field T.
    call advect_scalar(sim%temp, sim%grid%u, sim%grid%v, sim%grid%mask, &
         nx, ny, h, dt_eff, sim%grid%bc, ADV_MACCORMACK, &
         sim%temp_tmp, sim%grid%s_hat, sim%grid%s_back, sim%grid%s_lo, sim%grid%s_hi)
    sim%temp = max(0.0_sp, min(1.0_sp, sim%temp_tmp))
    call diffuse_scalar_ftcs(sim%temp, sim%grid%mask, nx, ny, h, dt_eff, sim%kappa, sim%grid%bc, sim%temp_tmp)
    sim%temp = max(0.0_sp, min(1.0_sp, sim%temp))

    ! 7. Advect wax phase field phi + conservative Cahn-Hilliard interface sharpening (4 stable substeps).
    call advect_scalar(sim%grid%dye, sim%grid%u, sim%grid%v, sim%grid%mask, &
         nx, ny, h, dt_eff, sim%grid%bc, ADV_MACCORMACK, &
         sim%grid%dye_tmp, sim%grid%s_hat, sim%grid%s_back, sim%grid%s_lo, sim%grid%s_hi)
    sim%grid%dye = max(0.0_sp, min(1.0_sp, sim%grid%dye_tmp))
    mob_dt = 0.006_sp * h * h
    do sub = 1, 4
      call compute_chem_potential(sim%grid%dye, sim%vessel, sim%show_vessel, sim%mu, nx, ny, inv_h2, eps2)
      ! Conservative 5-point zero-flux Neumann Laplacian of mu respecting curved glass vessel wall.
      do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, lap_p)
        if (sim%show_vessel .and. sim%vessel(i, j) < 0.05_sp) then
          sim%grid%dye(i, j) = 0.0_sp
        else
          im = max(1, i - 1); ip = min(nx, i + 1)
          jm = max(1, j - 1); jp = min(ny, j + 1)
          if (sim%show_vessel) then
            if (sim%vessel(im, j) < 0.05_sp) im = i
            if (sim%vessel(ip, j) < 0.05_sp) ip = i
            if (sim%vessel(i, jm) < 0.05_sp) jm = j
            if (sim%vessel(i, jp) < 0.05_sp) jp = j
          end if
          lap_p = (sim%mu(im, j) + sim%mu(ip, j) + sim%mu(i, jm) + sim%mu(i, jp) - 4.0_sp * sim%mu(i, j)) * inv_h2
          sim%grid%dye(i, j) = max(0.0_sp, min(1.0_sp, sim%grid%dye(i, j) + mob_dt * lap_p))
        end if
      end do
    end do

    sim%sim_time = sim%sim_time + real(dt_eff, dp)
    sim%step_count = sim%step_count + 1
    call refresh_lava_grad(sim)
  end subroutine lava_step

  pure subroutine compute_chem_potential(phi, vessel, use_vessel, mu, nx, ny, inv_h2, eps2)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: phi(nx, ny), vessel(nx, ny), inv_h2, eps2
    logical, intent(in) :: use_vessel
    real(sp), intent(out) :: mu(nx, ny)
    integer :: i, j, im, ip, jm, jp
    real(sp) :: p, lap_p

    do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, p, lap_p)
      if (use_vessel .and. vessel(i, j) < 0.05_sp) then
        mu(i, j) = 0.0_sp
      else
        im = max(1, i - 1); ip = min(nx, i + 1)
        jm = max(1, j - 1); jp = min(ny, j + 1)
        if (use_vessel) then
          if (vessel(im, j) < 0.05_sp) im = i
          if (vessel(ip, j) < 0.05_sp) ip = i
          if (vessel(i, jm) < 0.05_sp) jm = j
          if (vessel(i, jp) < 0.05_sp) jp = j
        end if
        p = max(-0.05_sp, min(1.05_sp, phi(i, j)))
        lap_p = (phi(im, j) + phi(ip, j) + phi(i, jm) + phi(i, jp) - 4.0_sp * p) * inv_h2
        mu(i, j) = 2.0_sp * p * (1.0_sp - p) * (1.0_sp - 2.0_sp * p) - eps2 * lap_p
      end if
    end do
  end subroutine compute_chem_potential

  !> Gentle interactive swirl impulse inside the lava lamp.
  subroutine lava_stir(sim, cx_frac, cy_frac, strength)
    type(lava_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: cx_frac, cy_frac, strength
    integer :: nx, ny, i, j
    real(sp) :: dx, dy, r2, w

    nx = sim%grid%nx; ny = sim%grid%ny
    do concurrent (j = 1:ny, i = 1:nx - 1) local(dx, dy, r2, w)
      dx = real(i, sp) / real(nx, sp) - cx_frac
      dy = (real(j, sp) - 0.5_sp) / real(ny, sp) - cy_frac
      r2 = dx * dx + dy * dy
      w = exp(-r2 / 0.018_sp)
      sim%grid%u(i, j) = sim%grid%u(i, j) - strength * dy * w
    end do
    do concurrent (j = 1:ny - 1, i = 1:nx) local(dx, dy, r2, w)
      dx = (real(i, sp) - 0.5_sp) / real(nx, sp) - cx_frac
      dy = real(j, sp) / real(ny, sp) - cy_frac
      r2 = dx * dx + dy * dy
      w = exp(-r2 / 0.018_sp)
      sim%grid%v(i, j) = sim%grid%v(i, j) + strength * dx * w
    end do
    call refresh_lava_grad(sim)
  end subroutine lava_stir

  !> Pulse the bottom halogen coil (triggers a fresh plume of rising wax blobs).
  subroutine lava_pulse_heat(sim)
    type(lava_sim_t), intent(inout) :: sim
    sim%heat_boost = min(2.0_sp, sim%heat_boost + 1.2_sp)
  end subroutine lava_pulse_heat

  subroutine lava_diagnostics(sim, dg)
    type(lava_sim_t), intent(in) :: sim
    type(lava_diag_t), intent(out) :: dg
    real(dp) :: ncells

    ncells = real(max(1, sim%grid%nx * sim%grid%ny), dp)
    dg%ke = kinetic_energy_dp(sim%grid%u, sim%grid%v, sim%grid%nx, sim%grid%ny, sim%grid%h, BC_WALL)
    dg%wax_mass = pairwise_sum2d_sp(sim%grid%dye)
    dg%mass_drift = (dg%wax_mass - sim%init_wax_mass) / max(1.0_dp, sim%init_wax_mass)
    dg%mean_temp = pairwise_sum2d_sp(sim%temp) / ncells
    dg%div_sf = sim%last_div_sf
  end subroutine lava_diagnostics

  !> Compose volumetric glowing Lava Lamp display scalar [0, 1] (y=1 at top).
  !> Combines subsurface-lit hot wax blobs, warm bottom halogen glow, and glass rim speculars.
  pure subroutine lava_display_field(sim, out_f)
    type(lava_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_f(sim%grid%nx, sim%grid%ny)
    integer :: nx, ny, i, j, js
    real(sp) :: p, t, vm, bulb_glow, wax_lum, liq_lum, rim_s

    nx = sim%grid%nx; ny = sim%grid%ny
    do concurrent (j = 1:ny, i = 1:nx) local(js, p, t, vm, bulb_glow, wax_lum, liq_lum, rim_s)
      js = ny - j + 1
      p  = max(0.0_sp, min(1.0_sp, sim%grid%dye(i, js)))
      t  = max(0.0_sp, min(1.0_sp, sim%temp(i, js)))
      vm = merge(sim%vessel(i, js), 1.0_sp, sim%show_vessel)

      ! Warm incandescent glow radiating upward from the bottom bulb through the clear liquid.
      bulb_glow = sim%bulb_x(i) * sim%bulb_y(js)
      liq_lum = (0.06_sp + 0.19_sp * bulb_glow + 0.05_sp * t) * vm
      ! Smooth molten wax core with soft subsurface gradient (bright hot belly, deeper cool rim).
      wax_lum = (0.56_sp + 0.28_sp * t + 0.16_sp * bulb_glow) * (p * p * (3.0_sp - 2.0_sp * p)) * vm
      rim_s = merge(0.26_sp * sim%rim(i, js) * (0.45_sp + 0.55_sp * bulb_glow), 0.0_sp, sim%show_vessel)

      out_f(i, j) = max(0.0_sp, min(1.0_sp, liq_lum * (1.0_sp - p) + wax_lum + rim_s))
    end do
  end subroutine lava_display_field

  !> Direct 24-bit RGB multi-material Lava Lamp renderer: obsidian exterior, cool
  !> specular glass hourglass walls, midnight liquid warmed by bottom halogen glow,
  !> and 3D glossy blackbody-lit rising/sinking molten wax blobs.
  pure subroutine refresh_lava_grad(sim)
    type(lava_sim_t), intent(inout) :: sim
    integer :: nx, ny, i0, j0, im, ip, jm, jp

    nx = sim%grid%nx; ny = sim%grid%ny
    if (nx <= 0 .or. ny <= 0 .or. (.not. allocated(sim%gdx))) return
    do concurrent (j0 = 1:ny, i0 = 1:nx) local(im, ip, jm, jp)
      im = max(1, i0 - 1); ip = min(nx, i0 + 1)
      jm = max(1, j0 - 1); jp = min(ny, j0 + 1)
      sim%gdx(i0, j0) = (sim%grid%dye(ip, j0) - sim%grid%dye(im, j0)) * 2.4_sp
      sim%gdy(i0, j0) = (sim%grid%dye(i0, jp) - sim%grid%dye(i0, jm)) * 2.4_sp
    end do
  end subroutine refresh_lava_grad

  pure subroutine lava_render_rgb(sim, disp_prof, rgb, w_px, h_px)
    type(lava_sim_t), intent(in) :: sim
    integer, intent(in) :: disp_prof, w_px, h_px
    integer, intent(out) :: rgb(3, w_px, h_px)
    integer :: nx, ny, px, py, i0, i1, j0, j1
    real(sp) :: fx, fy, gx, gy, wx, wy, w00, w10, w01, w11
    real(sp) :: phi, temp, t_q, t_g, t_b, vm, rim_v, bx, by, bulb, dpx, dpy, nz_w, ndot, spec_w
    real(sp) :: wr, wg, wb, lr, lg, lb, cr, cg, cb, wax_a, scan_m, rim_g, edge_s
    real(dp) :: aspect, hw_px, dx_c, dist_w

    nx = sim%grid%nx; ny = sim%grid%ny
    aspect = real(nx, dp) / real(max(1, ny), dp)

    do concurrent (py = 1:h_px, px = 1:w_px) &
         local(fy, gy, j0, j1, wy, by, hw_px, scan_m, fx, gx, i0, i1, wx, w00, w10, w01, w11, &
               phi, temp, t_q, t_g, t_b, dx_c, dist_w, vm, edge_s, rim_v, bx, bulb, &
               lr, lg, lb, wax_a, dpx, dpy, nz_w, ndot, spec_w, wr, wg, wb, cr, cg, cb, rim_g)
      fy = 1.0_sp - (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)
      gy = max(1.0_sp, min(real(ny, sp), fy * real(ny, sp) + 0.5_sp))
      j0 = max(1, min(ny, int(gy))); j1 = min(ny, j0 + 1); wy = gy - real(j0, sp)
      by = (1.0_sp - wy) * sim%bulb_y(j0) + wy * sim%bulb_y(j1)
      hw_px = vessel_half_width(real(fy, dp), aspect)
      scan_m = 1.0_sp
      if (disp_prof == DISPLAY_CRT .and. mod(py, 2) == 0) scan_m = 0.86_sp
      if (disp_prof == DISPLAY_VECTOR) scan_m = 1.12_sp

      fx = (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp)
      gx = max(1.0_sp, min(real(nx, sp), fx * real(nx, sp) + 0.5_sp))
      i0 = max(1, min(nx, int(gx))); i1 = min(nx, i0 + 1); wx = gx - real(i0, sp)
      w00 = (1.0_sp - wx) * (1.0_sp - wy)
      w10 = wx            * (1.0_sp - wy)
      w01 = (1.0_sp - wx) * wy
      w11 = wx            * wy

      phi   = max(0.0_sp, min(1.0_sp, w00*sim%grid%dye(i0,j0) + w10*sim%grid%dye(i1,j0) + &
                                       w01*sim%grid%dye(i0,j1) + w11*sim%grid%dye(i1,j1)))
      temp  = max(0.0_sp, min(1.0_sp, w00*sim%temp(i0,j0) + w10*sim%temp(i1,j0) + &
                                       w01*sim%temp(i0,j1) + w11*sim%temp(i1,j1)))
      if (sim%show_vessel) then
        dx_c = abs(real(fx, dp) - 0.5_dp)
        if (fy >= 0.04_sp .and. fy <= 0.96_sp) then
          dist_w = (hw_px - dx_c) / max(0.0025_dp, 1.5_dp / real(max(1, w_px), dp))
          vm = real(max(0.0_dp, min(1.0_dp, 0.5_dp + 0.5_dp * tanh(dist_w))), sp)
          edge_s = real(exp(-((dx_c - hw_px) / max(0.0038_dp, 2.2_dp / real(max(1, w_px), dp)))**2), sp)
          rim_v = edge_s * min(1.0_sp, min((fy - 0.04_sp) * 35.0_sp, (0.96_sp - fy) * 35.0_sp))
        else
          vm = 0.0_sp; rim_v = 0.0_sp
        end if
      else
        vm = 1.0_sp; rim_v = 0.0_sp
      end if
      bx = (1.0_sp - wx) * sim%bulb_x(i0) + wx * sim%bulb_x(i1)
      bulb = bx * by

      lr = 10.0_sp + 56.0_sp * bulb + 22.0_sp * temp * (0.3_sp + 0.7_sp * bulb)
      lg = 12.0_sp + 26.0_sp * bulb + 10.0_sp * temp
      lb = 34.0_sp + 24.0_sp * (1.0_sp - bulb) + 16.0_sp * bulb

      wax_a = phi * phi * (3.0_sp - 2.0_sp * phi)
      dpx = w00*sim%gdx(i0,j0) + w10*sim%gdx(i1,j0) + w01*sim%gdx(i0,j1) + w11*sim%gdx(i1,j1)
      dpy = w00*sim%gdy(i0,j0) + w10*sim%gdy(i1,j0) + w01*sim%gdy(i0,j1) + w11*sim%gdy(i1,j1)
      nz_w = 1.0_sp / sqrt(1.0_sp + dpx * dpx + dpy * dpy)
      ndot = max(0.0_sp, (-0.42_sp * dpx + 0.52_sp * dpy + 0.74_sp) * nz_w)
      spec_w = max(0.0_sp, (-0.30_sp * dpx + 0.45_sp * dpy + 0.84_sp) * nz_w)**14

      t_q = sqrt(sqrt(temp))
      t_g = temp * t_q
      t_b = temp * temp * t_q
      wr = (168.0_sp + 87.0_sp * temp) * (0.48_sp + 0.58_sp * ndot) + 90.0_sp * spec_w + 30.0_sp * bulb
      wg = ( 22.0_sp + 178.0_sp * t_g) * (0.42_sp + 0.62_sp * ndot) + 75.0_sp * spec_w + 26.0_sp * bulb
      wb = ( 30.0_sp +  76.0_sp * t_b) * (0.38_sp + 0.55_sp * ndot) + 52.0_sp * spec_w

      cr = (lr * (1.0_sp - wax_a) + wr * wax_a) * vm
      cg = (lg * (1.0_sp - wax_a) + wg * wax_a) * vm
      cb = (lb * (1.0_sp - wax_a) + wb * wax_a) * vm

      if (rim_v > 0.005_sp) then
        rim_g = rim_v * (0.45_sp + 0.55_sp * bulb)
        cr = cr + 135.0_sp * rim_g + 48.0_sp * rim_v * bulb
        cg = cg + 165.0_sp * rim_g + 28.0_sp * rim_v * bulb
        cb = cb + 215.0_sp * rim_g
      end if

      if (disp_prof == DISPLAY_LCD) then
        cr = cr + 8.0_sp * (1.0_sp - vm)
        cg = cg + 10.0_sp * (1.0_sp - vm)
        cb = cb + 14.0_sp * (1.0_sp - vm)
      end if

      rgb(1, px, py) = max(0, min(255, nint(cr * scan_m)))
      rgb(2, px, py) = max(0, min(255, nint(cg * scan_m)))
      rgb(3, px, py) = max(0, min(255, nint(cb * scan_m)))
    end do
  end subroutine lava_render_rgb

  pure integer(i64) function lava_checksum(sim) result(ck)
    type(lava_sim_t), intent(in) :: sim
    ck = bit_checksum_sp(sim%grid%dye, bit_checksum_sp(sim%temp))
  end function lava_checksum

end module swirltran_lava
