!> Wave 4 Boussinesq dry convection solver (Kernel K10, issues #12 & #26).
!>
!> Solves dimensionless free-fall Rayleigh-Benard convection on a staggered
!> 2D MAC grid (x in [0, W], z in [0, 1], j=1 bottom hot plate, j=ny top cold
!> plate, free-slip insulating side walls):
!>   du/dt + (u . grad) u = -grad p + nu * lap(u) + theta * e_z
!>   dtheta/dt + (u . grad) theta - w = kappa * lap(theta)
!> where T = (1 - z) + theta, nu = sqrt(Pr / Ra), kappa = 1 / sqrt(Ra * Pr).
!>
!> Evolving perturbation theta with Dirichlet top/bottom plates (theta = 0 at
!> z = 0, 1 via ghost reflection) preserves T = 1 - z identically and matches
!> the exact discrete MAC onset Ra_c^h(a) = K_t^6 / (a_t^2 * cos^2(pi*h/2))
!> (issue #26). Also supports --preset thermal with a stably stratified upper
!> inversion layer. See docs/math/convection.md.
module swirltran_convect
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform32
  use swirltran_reduce, only: pairwise_sum2d_dp, bit_checksum_sp
  use swirltran_grid, only: BC_WALL, mac_grid_t, grid_init, grid_destroy, grid_zero, &
       apply_velocity_bc, compute_divergence, subtract_pressure_grad, &
       scale_free_divergence, max_velocity, kinetic_energy_dp
  use swirltran_pressure, only: PRES_EXACT_DCT, pressure_solver_t, &
       pressure_init, pressure_destroy, pressure_solve
  use swirltran_advect, only: ADV_MACCORMACK, advect_scalar, advect_velocity
  use swirltran_forcing, only: diffuse_velocity_ftcs
  implicit none
  private

  public :: convect_sim_t, convect_diag_t
  public :: convect_init, convect_destroy, convect_init_eigenmode
  public :: convect_init_thermal_preset, convect_step, convect_diagnostics
  public :: convect_temperature_field, convect_checksum
  public :: discrete_mac_rac, discrete_mac_sigma

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: convect_diag_t
    real(dp) :: nu_wall = 1.0_dp
    real(dp) :: nu_flux = 1.0_dp
    real(dp) :: nu_diss = 1.0_dp
    real(dp) :: nu_spread = 0.0_dp
    real(dp) :: w_theta = 0.0_dp
    real(dp) :: eps_u = 0.0_dp
    real(dp) :: ke = 0.0_dp
    real(dp) :: re_rms = 0.0_dp
    real(dp) :: delta_over_h = 0.0_dp
    real(dp) :: mean_temp = 0.5_dp
    real(dp) :: max_w = 0.0_dp
    real(dp) :: div_sf = 0.0_dp
  end type convect_diag_t

  type :: convect_sim_t
    type(mac_grid_t) :: grid
    type(pressure_solver_t) :: pres
    integer :: adv_scheme = ADV_MACCORMACK
    integer :: step_count = 0
    integer(i64) :: seed = 42_i64
    type(rng_t) :: rng
    real(dp) :: ra = 1000.0_dp
    real(dp) :: pr = 0.7_dp
    real(sp) :: nu = 0.0_sp
    real(sp) :: kappa = 0.0_sp
    real(sp) :: dt = 0.01_sp
    real(dp) :: sim_time = 0.0_dp
    real(dp) :: last_div_sf = 0.0_dp
    logical :: stratified_cap = .false.
    real(sp) :: cap_z = 0.76_sp
    real(sp) :: cap_damping = 1.8_sp
    real(sp) :: cap_stab = 3.0_sp
  end type convect_sim_t

contains

  !> Exact discrete MAC critical Rayleigh number Ra_c^h for free-slip walls
  !> and mode m in box of aspect ratio W = nx / ny (issue #26).
  pure function discrete_mac_rac(ny, aspect_w, mode_m) result(rac)
    integer, intent(in) :: ny
    real(dp), intent(in) :: aspect_w
    integer, intent(in), optional :: mode_m
    real(dp) :: rac, h, a, at2, pit2, kt2, cph
    integer :: m

    if (ny < 2 .or. .not. ieee_is_finite(aspect_w)) then
      rac = 0.0_dp
      return
    end if
    if (aspect_w <= 1.0e-6_dp) then
      rac = 0.0_dp
      return
    end if
    m = 1
    if (present(mode_m)) m = max(1, mode_m)
    h = 1.0_dp / real(ny, dp)
    a = real(m, dp) * PI_DP / aspect_w
    at2 = (4.0_dp / (h * h)) * sin(0.5_dp * a * h)**2
    pit2 = (4.0_dp / (h * h)) * sin(0.5_dp * PI_DP * h)**2
    kt2 = at2 + pit2
    cph = cos(0.5_dp * PI_DP * h)
    if (at2 <= 1.0e-30_dp .or. abs(cph) <= 1.0e-12_dp) then
      rac = 0.0_dp
    else
      rac = (kt2**3) / (at2 * cph * cph)
    end if
  end function discrete_mac_rac

  !> Exact discrete MAC linear growth rate sigma_h (in diffusive units kappa/d^2)
  !> for mode m on a box of depth ny and aspect ratio W (issue #26).
  pure function discrete_mac_sigma(ra, pr, ny, aspect_w, mode_m) result(sig)
    real(dp), intent(in) :: ra, pr, aspect_w
    integer, intent(in) :: ny
    integer, intent(in), optional :: mode_m
    real(dp) :: sig, h, a, at2, pit2, kt2, cph, disc
    integer :: m

    m = 1
    if (present(mode_m)) m = max(1, mode_m)
    h = 1.0_dp / real(ny, dp)
    a = real(m, dp) * PI_DP / aspect_w
    at2 = (4.0_dp / (h * h)) * sin(0.5_dp * a * h)**2
    pit2 = (4.0_dp / (h * h)) * sin(0.5_dp * PI_DP * h)**2
    kt2 = at2 + pit2
    cph = cos(0.5_dp * PI_DP * h)
    disc = (1.0_dp - pr)**2 * kt2 * kt2 + 4.0_dp * pr * ra * at2 * cph * cph / kt2
    sig = 0.5_dp * (-(1.0_dp + pr) * kt2 + sqrt(max(0.0_dp, disc)))
  end function discrete_mac_sigma

  !> Initialize Boussinesq convection solver on (nx, ny) with Rayleigh & Prandtl numbers.
  subroutine convect_init(sim, nx, ny, ra, pr, dt, adv_scheme, st, seed)
    type(convect_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny, adv_scheme
    real(dp), intent(in) :: ra, pr
    real(sp), intent(in) :: dt
    type(status_t), intent(out) :: st
    integer(i64), intent(in), optional :: seed
    real(sp) :: h

    st = status_ok()
    if (nx < 4 .or. ny < 4) then
      st = status_fail(STAT_INVALID_ARG, 'convect_init: nx and ny must be >= 4')
      return
    end if
    if (.not. ieee_is_finite(ra) .or. .not. ieee_is_finite(pr) .or. .not. ieee_is_finite(dt)) then
      st = status_fail(STAT_INVALID_ARG, 'convect_init: Ra, Pr, and dt must be finite')
      return
    end if
    if (ra < 1.0e-6_dp .or. ra > 1.0e12_dp .or. &
        pr < 1.0e-6_dp .or. pr > 1.0e6_dp .or. dt <= 0.0_sp .or. dt > 100.0_sp) then
      st = status_fail(STAT_INVALID_ARG, 'convect_init: Ra, Pr, or dt out of safe range')
      return
    end if
    h = 1.0_sp / real(ny, sp)
    call grid_init(sim%grid, nx, ny, h, BC_WALL, st)
    if (.not. status_is_ok(st)) return

    call pressure_init(sim%pres, nx, ny, h, BC_WALL, PRES_EXACT_DCT, st)
    if (.not. status_is_ok(st)) then
      call grid_destroy(sim%grid)
      return
    end if

    sim%ra = ra
    sim%pr = pr
    sim%nu = real(sqrt(pr / ra), sp)
    sim%kappa = real(1.0_dp / sqrt(ra * pr), sp)
    sim%dt = dt
    sim%adv_scheme = adv_scheme
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%last_div_sf = 0.0_dp
    sim%stratified_cap = .false.
    sim%seed = 42_i64
    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)
  end subroutine convect_init

  subroutine convect_destroy(sim)
    type(convect_sim_t), intent(inout) :: sim
    call pressure_destroy(sim%pres)
    call grid_destroy(sim%grid)
  end subroutine convect_destroy

  !> Seed the exact discrete MAC normal mode m with amplitude amp for onset tests.
  !> Stores temperature perturbation theta = T - (1 - z) in sim%grid%dye.
  subroutine convect_init_eigenmode(sim, amp, mode_m)
    type(convect_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: amp
    integer, intent(in), optional :: mode_m
    integer :: nx, ny, i, j, m
    real(dp) :: h, w_aspect, a, u_ratio, x, z, at2, pit2, kt2, sig_ff, th_amp

    m = 1
    if (present(mode_m)) m = max(1, mode_m)
    nx = sim%grid%nx
    ny = sim%grid%ny
    h = 1.0_dp / real(ny, dp)
    w_aspect = real(nx, dp) / real(ny, dp)
    a = real(m, dp) * PI_DP / w_aspect

    ! Discrete divergence-free ratio U0 / W0 = -sin(pi*h/2) / sin(a*h/2).
    u_ratio = -sin(0.5_dp * PI_DP * h) / sin(0.5_dp * a * h)

    ! Linear eigenvector ratio theta0 / w0 = cos(pi*h/2) / (sigma_ff + kappa * K_t^2).
    at2 = (4.0_dp / (h * h)) * sin(0.5_dp * a * h)**2
    pit2 = (4.0_dp / (h * h)) * sin(0.5_dp * PI_DP * h)**2
    kt2 = at2 + pit2
    sig_ff = discrete_mac_sigma(sim%ra, sim%pr, ny, w_aspect, m) / sqrt(sim%ra * sim%pr)
    th_amp = amp * cos(0.5_dp * PI_DP * h) / max(1.0e-12_dp, sig_ff + real(sim%kappa, dp) * kt2)

    call grid_zero(sim%grid)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%stratified_cap = .false.

    do j = 1, ny
      z = (real(j, dp) - 0.5_dp) * h
      do i = 1, nx - 1
        x = real(i, dp) * h
        sim%grid%u(i, j) = real(amp * u_ratio * sin(a * x) * cos(PI_DP * z), sp)
      end do
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        sim%grid%dye(i, j) = real(th_amp * cos(a * x) * sin(PI_DP * z), sp)
      end do
    end do
    do j = 1, ny - 1
      z = real(j, dp) * h
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        sim%grid%v(i, j) = real(amp * cos(a * x) * sin(PI_DP * z), sp)
      end do
    end do
    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, BC_WALL)
  end subroutine convect_init_eigenmode

  !> Initialize the --preset thermal atmospheric convection showcase (issue #12):
  !> supercritical convective layer with warm ground perturbations and a stably
  !> stratified upper inversion cap so rising plumes mushroom cleanly.
  subroutine convect_init_thermal_preset(sim, seed)
    type(convect_sim_t), intent(inout) :: sim
    integer(i64), intent(in), optional :: seed
    integer :: nx, ny, i, j
    real(dp) :: h, w_aspect, x, z, wave
    real(sp) :: r

    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)
    call grid_zero(sim%grid)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%stratified_cap = .true.
    sim%cap_z = 0.78_sp
    sim%cap_damping = 1.6_sp
    sim%cap_stab = 2.4_sp

    nx = sim%grid%nx
    ny = sim%grid%ny
    h = 1.0_dp / real(ny, dp)
    w_aspect = real(nx, dp) / real(ny, dp)

    ! Multi-wavelength warm plumes seeded near the lower boundary layer.
    do j = 1, ny
      z = (real(j, dp) - 0.5_dp) * h
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        call rng_uniform32(sim%rng, r)
        wave = 0.14_dp * cos(3.0_dp * PI_DP * x / w_aspect) + &
               0.11_dp * cos(5.0_dp * PI_DP * x / w_aspect + 0.8_dp) + &
               0.07_dp * cos(8.0_dp * PI_DP * x / w_aspect - 0.4_dp) + &
               0.04_dp * (real(r, dp) - 0.5_dp)
        sim%grid%dye(i, j) = real(wave * sin(PI_DP * z) * exp(-2.5_dp * z), sp)
      end do
    end do
  end subroutine convect_init_thermal_preset

  !> Advance one Lie-split Boussinesq convection time step.
  pure subroutine convect_step(sim)
    type(convect_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j
    real(sp) :: h, dt, z, cap_w, w_c
    real(dp) :: umax, res_tol

    nx = sim%grid%nx
    ny = sim%grid%ny
    h = sim%grid%h
    dt = sim%dt

    ! 1. Advect velocity u, v (skip negligible cost? No, always run full nonlinear path).
    call advect_velocity(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
         BC_WALL, sim%adv_scheme, sim%grid%u_tmp, sim%grid%v_tmp, &
         sim%grid%u_hat, sim%grid%u_lo, sim%grid%u_hi, &
         sim%grid%v_hat, sim%grid%v_lo, sim%grid%v_hi)
    sim%grid%u = sim%grid%u_tmp
    sim%grid%v = sim%grid%v_tmp

    ! 2. Viscous diffusion (free-slip outer walls).
    call diffuse_velocity_ftcs(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, &
         h, dt, sim%nu, BC_WALL, sim%grid%u_tmp, sim%grid%v_tmp)

    ! 3. Vertical Boussinesq buoyancy force on v faces: dv/dt += theta_face.
    do concurrent (j = 1:ny - 1, i = 1:nx) local(z, cap_w)
      sim%grid%v(i, j) = sim%grid%v(i, j) + &
           0.5_sp * dt * (sim%grid%dye(i, j) + sim%grid%dye(i, j + 1))
      if (sim%stratified_cap) then
        z = real(j, sp) * h
        if (z > sim%cap_z) then
          cap_w = (z - sim%cap_z) / max(1.0e-4_sp, 1.0_sp - sim%cap_z)
          sim%grid%v(i, j) = sim%grid%v(i, j) / (1.0_sp + dt * sim%cap_damping * cap_w * cap_w)
        end if
      end if
    end do

    ! 4. Exact Helmholtz-Hodge incompressible projection.
    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, BC_WALL)
    call compute_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, sim%grid%div, nx, ny, h)
    sim%grid%div = sim%grid%div / dt
    umax = max_velocity(sim%grid%u, sim%grid%v, nx, ny)
    res_tol = 1.0e-5_dp * max(umax, 1.0e-12_dp) / (real(dt, dp) * real(h, dp))
    call pressure_solve(sim%pres, sim%grid%div, sim%grid%mask, sim%grid%p, res_tol)
    call subtract_pressure_grad(sim%grid%u, sim%grid%v, sim%grid%p, sim%grid%mask, &
         nx, ny, h, dt, BC_WALL)
    sim%last_div_sf = scale_free_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny)

    ! 5. Advect temperature perturbation theta (exact Dirichlet zero at walls)
    !    plus linear background advection +w_c (since -w * d(1-z)/dz = +w).
    call advect_scalar(sim%grid%dye, sim%grid%u, sim%grid%v, sim%grid%mask, &
         nx, ny, h, dt, BC_WALL, sim%adv_scheme, sim%grid%dye_tmp, &
         sim%grid%s_hat, sim%grid%s_back, sim%grid%s_lo, sim%grid%s_hi)

    do concurrent (j = 1:ny, i = 1:nx) local(w_c, z, cap_w)
      w_c = 0.5_sp * (sim%grid%v(i, j - 1) + sim%grid%v(i, j))
      if (sim%stratified_cap) then
        z = (real(j, sp) - 0.5_sp) * h
        if (z > sim%cap_z) then
          cap_w = (z - sim%cap_z) / max(1.0e-4_sp, 1.0_sp - sim%cap_z)
          ! Stably stratified inversion opposes rising warm parcels in upper layer.
          sim%grid%dye(i, j) = (sim%grid%dye_tmp(i, j) + dt * w_c * (1.0_sp - sim%cap_stab * cap_w)) / &
               (1.0_sp + dt * sim%cap_damping * cap_w * cap_w)
        else
          sim%grid%dye(i, j) = sim%grid%dye_tmp(i, j) + dt * w_c
        end if
      else
        sim%grid%dye(i, j) = sim%grid%dye_tmp(i, j) + dt * w_c
      end if
    end do

    ! 6. Thermal diffusion of theta with Dirichlet top/bottom plates (theta = 0)
    !    and insulating (Neumann) side walls, auto-substepped for d <= 0.20.
    call diffuse_theta_dirichlet_z(sim%grid%dye, nx, ny, h, dt, sim%kappa, sim%grid%dye_tmp)

    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + real(dt, dp)
  end subroutine convect_step

  !> FTCS diffusion for theta with Neumann x-walls and Dirichlet z-plates (theta=0).
  !> Ghost reflection theta(i, 0) = -theta(i, 1), theta(i, ny+1) = -theta(i, ny)
  !> gives exact eigenvalue -4/h^2 * sin^2(pi*h/2) for sin(pi*(j-0.5)*h).
  pure subroutine diffuse_theta_dirichlet_z(th, nx, ny, h, dt, kappa, tmp)
    integer, intent(in) :: nx, ny
    real(sp), intent(inout) :: th(nx, ny), tmp(nx, ny)
    real(sp), intent(in) :: h, dt, kappa
    real(sp) :: d_total, d_sub, xm, xp, zm, zp
    integer :: nsub, sub, i, j

    if (kappa <= 0.0_sp .or. dt <= 0.0_sp) return
    d_total = kappa * dt / (h * h)
    if (d_total >= 2.0e5_sp) then
      nsub = 1000000
    else
      nsub = max(1, ceiling(d_total / 0.20_sp))
    end if
    d_sub = d_total / real(nsub, sp)

    do sub = 1, nsub
      do concurrent (j = 1:ny, i = 1:nx) local(xm, xp, zm, zp)
        xm = th(max(1, i - 1), j)
        xp = th(min(nx, i + 1), j)
        if (j == 1) then
          zm = -th(i, 1)
        else
          zm = th(i, j - 1)
        end if
        if (j == ny) then
          zp = -th(i, ny)
        else
          zp = th(i, j + 1)
        end if
        tmp(i, j) = th(i, j) + d_sub * (xm + xp + zm + zp - 4.0_sp * th(i, j))
      end do
      th = tmp
    end do
  end subroutine diffuse_theta_dirichlet_z

  !> Reconstruct full temperature T = (1 - z) + theta oriented for top-down display
  !> (row 1 = top cold sky, row ny = bottom warm ground) clamped to [0, 1].
  pure subroutine convect_temperature_field(sim, out_field, anomaly_only)
    type(convect_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_field(sim%grid%nx, sim%grid%ny)
    logical, intent(in), optional :: anomaly_only
    logical :: want_anom
    integer :: i, j, ny, j_disp
    real(sp) :: z, t_val

    want_anom = .false.
    if (present(anomaly_only)) want_anom = anomaly_only
    ny = sim%grid%ny
    do j = 1, ny
      z = (real(j, sp) - 0.5_sp) * sim%grid%h
      j_disp = ny - j + 1
      do i = 1, sim%grid%nx
        if (want_anom) then
          ! Map theta in [-0.45, +0.45] onto [0, 1] centered at 0.5 for anomaly theme.
          t_val = 0.5_sp + sim%grid%dye(i, j) / 0.90_sp
        else
          t_val = (1.0_sp - z) + sim%grid%dye(i, j)
        end if
        out_field(i, j_disp) = max(0.0_sp, min(1.0_sp, t_val))
      end do
    end do
  end subroutine convect_temperature_field

  !> Compute all three Shraiman-Siggia Nusselt estimates and energy budgets in real64.
  pure function convect_diagnostics(sim) result(d)
    type(convect_sim_t), intent(in) :: sim
    type(convect_diag_t) :: d
    integer :: nx, ny, i, j
    real(dp) :: h, area_inv, sum_bot, sum_top, w_c, th_ij, z
    real(dp) :: dtx, dtz, dux, duz, dvx, dvz, t_ij, t_xm, t_xp, t_zm, t_zp
    real(dp), allocatable :: wt(:, :), gt2(:, :), gu2(:, :), t_arr(:, :)

    nx = sim%grid%nx
    ny = sim%grid%ny
    h = real(sim%grid%h, dp)
    area_inv = 1.0_dp / real(nx * ny, dp)
    allocate(wt(nx, ny), gt2(nx, ny), gu2(nx, ny), t_arr(nx, ny))

    sum_bot = 0.0_dp
    sum_top = 0.0_dp
    d%max_w = 0.0_dp

    do j = 1, ny
      z = (real(j, dp) - 0.5_dp) * h
      do i = 1, nx
        t_arr(i, j) = (1.0_dp - z) + real(sim%grid%dye(i, j), dp)
      end do
    end do

    do i = 1, nx
      sum_bot = sum_bot + (1.0_dp - t_arr(i, 1)) / (0.5_dp * h)
      sum_top = sum_top + (t_arr(i, ny) - 0.0_dp) / (0.5_dp * h)
    end do
    d%nu_wall = 0.5_dp * (sum_bot + sum_top) / real(nx, dp)

    do j = 1, ny
      do i = 1, nx
        w_c = 0.5_dp * (real(sim%grid%v(i, j - 1), dp) + real(sim%grid%v(i, j), dp))
        if (abs(w_c) > d%max_w) d%max_w = abs(w_c)
        th_ij = real(sim%grid%dye(i, j), dp)
        wt(i, j) = w_c * th_ij

        t_ij = t_arr(i, j)
        t_xm = t_arr(max(1, i - 1), j)
        t_xp = t_arr(min(nx, i + 1), j)
        if (j == 1) then
          t_zm = 2.0_dp - t_arr(i, 1)
        else
          t_zm = t_arr(i, j - 1)
        end if
        if (j == ny) then
          t_zp = -t_arr(i, ny)
        else
          t_zp = t_arr(i, j + 1)
        end if
        ! Face-centred thermal gradient squares averaged to cell centre (exact discrete dissipation).
        dtx = 0.5_dp * ((t_xp - t_ij)**2 + (t_ij - t_xm)**2) / (h * h)
        dtz = 0.5_dp * ((t_zp - t_ij)**2 + (t_ij - t_zm)**2) / (h * h)
        gt2(i, j) = dtx + dtz

        dux = (real(sim%grid%u(i, j), dp) - real(sim%grid%u(i - 1, j), dp)) / h
        dvz = (real(sim%grid%v(i, j), dp) - real(sim%grid%v(i, j - 1), dp)) / h
        ! Proper cell-centred velocity (average of opposite MAC faces) for shear derivatives.
        duz = 0.5_dp * ((real(sim%grid%u(i, min(ny, j + 1)), dp) + real(sim%grid%u(i - 1, min(ny, j + 1)), dp)) - &
                        (real(sim%grid%u(i, max(1, j - 1)), dp)  + real(sim%grid%u(i - 1, max(1, j - 1)), dp))) / &
              (real(max(1, min(ny, j + 1) - max(1, j - 1)), dp) * h)
        dvx = 0.5_dp * ((real(sim%grid%v(min(nx, i + 1), j), dp) + real(sim%grid%v(min(nx, i + 1), j - 1), dp)) - &
                        (real(sim%grid%v(max(1, i - 1), j), dp) + real(sim%grid%v(max(1, i - 1), j - 1), dp))) / &
              (real(max(1, min(nx, i + 1) - max(1, i - 1)), dp) * h)
        gu2(i, j) = dux * dux + dvz * dvz + duz * duz + dvx * dvx
      end do
    end do

    d%w_theta = pairwise_sum2d_dp(wt) * area_inv
    d%nu_flux = 1.0_dp + sqrt(sim%ra * sim%pr) * d%w_theta
    d%nu_diss = pairwise_sum2d_dp(gt2) * area_inv
    d%nu_spread = max(d%nu_wall, d%nu_flux, d%nu_diss) - min(d%nu_wall, d%nu_flux, d%nu_diss)
    d%eps_u = real(sim%nu, dp) * pairwise_sum2d_dp(gu2) * area_inv
    d%ke = kinetic_energy_dp(sim%grid%u, sim%grid%v, nx, ny, sim%grid%h, BC_WALL)
    d%re_rms = sqrt(2.0_dp * d%ke / (real(nx, dp) / real(ny, dp))) / max(real(sim%nu, dp), 1.0e-30_dp)
    d%delta_over_h = real(ny, dp) / max(2.0_dp * d%nu_wall, 1.0e-6_dp)
    d%mean_temp = pairwise_sum2d_dp(t_arr) * area_inv
    d%div_sf = sim%last_div_sf

    deallocate(wt, gt2, gu2, t_arr)
  end function convect_diagnostics

  pure function convect_checksum(sim) result(h)
    type(convect_sim_t), intent(in) :: sim
    integer(i64) :: h
    h = bit_checksum_sp(sim%grid%u)
    h = bit_checksum_sp(sim%grid%v, h)
    h = bit_checksum_sp(sim%grid%dye, h)
  end function convect_checksum

end module swirltran_convect
