!> Wave 21 2D Boussinesq Rayleigh-Taylor instability solver on a staggered MAC grid.
!>
!> 100% standard Fortran 2018, terminal-free, zero external libraries.
!> Evolves heavy-over-light fluid mixing under gravity g with Atwood number At:
!>   du/dt + (u . grad) u = -grad(p) + nu * lap(u) - 2 * At * g * (c - 1/2) * y_hat
!>   dc/dt + (u . grad) c = kappa * lap(c),   div(u) = 0
!>
!> Uses clamped MacCormack RK2 advection, FTCS diffusion, and exact DCT-II
!> Neumann pressure projection (div_sf <= 1e-6). Verified against Chandrasekhar
!> (1961) viscous linear growth rate sigma(k) = sqrt(At*g*k*tanh(k*Ly/2) + nu^2*k^4) - nu*k^2.
module swirltran_rt
  use swirltran_kinds, only: wp, sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum2d_dp, bit_checksum_wp
  use swirltran_grid, only: mac_grid_t, BC_WALL, grid_init, grid_destroy, &
       apply_velocity_bc, apply_scalar_bc, kinetic_energy_dp
  use swirltran_advect, only: advect_velocity_maccormack, advect_scalar_maccormack
  use swirltran_pressure, only: pressure_solver_t, PRES_EXACT_DCT, &
       pressure_init, pressure_destroy, project_velocity
  use swirltran_forcing, only: diffuse_field_ftcs
  implicit none
  private

  public :: rt_sim_t, rt_diag_t
  public :: rt_init, rt_destroy, rt_init_single_mode, rt_init_multimode
  public :: rt_step, rt_inject_plume, rt_stir, rt_diagnostics
  public :: rt_display_field, rt_checksum, rt_chandrasekhar_sigma

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: rt_sim_t
    type(mac_grid_t) :: grid
    type(pressure_solver_t) :: pres
    real(wp) :: atwood = 0.25_wp
    real(wp) :: grav = 9.81_wp
    real(wp) :: nu = 1.5e-4_wp
    real(wp) :: kappa = 7.5e-5_wp
    real(wp) :: dt = 0.004_wp
    real(dp) :: sim_time = 0.0_dp
    real(dp) :: last_div_sf = 0.0_dp
    integer :: step_count = 0
    real(wp), allocatable :: u_tmp(:, :), v_tmp(:, :), c_tmp(:, :)
  end type rt_sim_t

  type :: rt_diag_t
    real(dp) :: ke = 0.0_dp
    real(dp) :: ke_vert = 0.0_dp
    real(dp) :: mass_mean = 0.0_dp
    real(dp) :: mix_width = 0.0_dp
    real(dp) :: div_sf = 0.0_dp
  end type rt_diag_t

contains

  !> Chandrasekhar (1961) / Bellman-Pennington viscous Rayleigh-Taylor growth rate:
  !>   sigma(k) = sqrt(At * g * k * tanh(k * Ly / 2) + nu^2 * k^4) - nu * k^2.
  pure function rt_chandrasekhar_sigma(atwood, grav, nu, k_wave, ly) result(sig)
    real(dp), intent(in) :: atwood, grav, nu, k_wave, ly
    real(dp) :: sig, s0_sq, visc_k2

    if (atwood <= 0.0_dp .or. grav <= 0.0_dp .or. k_wave <= 0.0_dp) then
      sig = 0.0_dp; return
    end if
    s0_sq = atwood * grav * k_wave * tanh(0.5_dp * k_wave * ly)
    visc_k2 = max(0.0_dp, nu) * k_wave * k_wave
    ! Rationalized form avoids cancellation when visc_k2 >> sqrt(s0_sq).
    sig = s0_sq / (sqrt(s0_sq + visc_k2 * visc_k2) + visc_k2)
  end function rt_chandrasekhar_sigma

  subroutine rt_init(sim, nx, ny, atwood, grav, nu, dt, st, kappa)
    type(rt_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: atwood, grav, nu, dt
    type(status_t), intent(out) :: st
    real(dp), intent(in), optional :: kappa
    real(wp) :: h, kap_use

    st = status_ok()
    if (nx < 16 .or. ny < 16 .or. atwood <= 0.0_dp .or. atwood > 1.0_dp .or. &
        grav <= 0.0_dp .or. nu < 0.0_dp .or. dt <= 0.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'rt_init: invalid grid, Atwood, gravity, nu, or dt')
      return
    end if

    h = 1.0_wp / real(ny, wp)
    if (present(kappa)) then
      if (kappa < 0.0_dp) then
        st = status_fail(STAT_INVALID_ARG, 'rt_init: kappa must be >= 0')
        return
      end if
      kap_use = real(kappa, wp)
    else
      kap_use = 0.5_wp * real(nu, wp)
    end if

    call grid_init(sim%grid, nx, ny, h, BC_WALL, st)
    if (.not. status_is_ok(st)) return
    call pressure_init(sim%pres, nx, ny, h, BC_WALL, PRES_EXACT_DCT, st)
    if (.not. status_is_ok(st)) then
      call grid_destroy(sim%grid); return
    end if

    sim%atwood = real(atwood, wp)
    sim%grav = real(grav, wp)
    sim%nu = real(nu, wp)
    sim%kappa = kap_use
    sim%dt = real(dt, wp)
    sim%sim_time = 0.0_dp
    sim%last_div_sf = 0.0_dp
    sim%step_count = 0

    allocate(sim%u_tmp(nx + 1, ny), sim%v_tmp(nx, ny + 1), sim%c_tmp(nx, ny))
    sim%u_tmp = 0.0_wp; sim%v_tmp = 0.0_wp; sim%c_tmp = 0.0_wp
  end subroutine rt_init

  subroutine rt_destroy(sim)
    type(rt_sim_t), intent(inout) :: sim
    if (allocated(sim%u_tmp)) deallocate(sim%u_tmp)
    if (allocated(sim%v_tmp)) deallocate(sim%v_tmp)
    if (allocated(sim%c_tmp)) deallocate(sim%c_tmp)
    call pressure_destroy(sim%pres)
    call grid_destroy(sim%grid)
  end subroutine rt_destroy

  !> Initialize a clean single cosine mode eta(x) = y0 + amp * cos(m * pi * x / Lx)
  !> for exact Chandrasekhar (1961) linear growth-rate verification.
  subroutine rt_init_single_mode(sim, mode_m, amp, width)
    type(rt_sim_t), intent(inout) :: sim
    integer, intent(in) :: mode_m
    real(dp), intent(in) :: amp
    real(dp), intent(in), optional :: width
    integer :: i, j, nx, ny
    real(dp) :: h, lx, ly, x, y, y_int, w0

    nx = sim%grid%nx; ny = sim%grid%ny
    h = real(sim%grid%h, dp)
    lx = real(nx, dp) * h
    ly = real(ny, dp) * h
    w0 = 2.0_dp * h
    if (present(width)) w0 = max(0.5_dp * h, width)

    sim%grid%u = 0.0_wp
    sim%grid%v = 0.0_wp
    sim%grid%p = 0.0_wp
    sim%step_count = 0
    sim%sim_time = 0.0_dp

    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * h
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        y_int = 0.5_dp * ly + amp * cos(real(mode_m, dp) * PI_DP * x / lx)
        sim%grid%dye(i, j) = real(0.5_dp * (1.0_dp + tanh((y - y_int) / w0)), wp)
      end do
    end do
    call apply_velocity_bc(sim%grid)
    call apply_scalar_bc(sim%grid, sim%grid%dye)
  end subroutine rt_init_single_mode

  !> Initialize rich multi-mode heavy-over-light interface producing iconic
  !> mushroom spikes, rising buoyant bubbles, and secondary KH crown curls.
  subroutine rt_init_multimode(sim)
    type(rt_sim_t), intent(inout) :: sim
    integer :: i, j, nx, ny
    real(dp) :: h, lx, ly, x, y, y_int, w0

    nx = sim%grid%nx; ny = sim%grid%ny
    h = real(sim%grid%h, dp)
    lx = real(nx, dp) * h
    ly = real(ny, dp) * h
    w0 = max(0.014_dp, 1.35_dp * h)

    sim%grid%u = 0.0_wp
    sim%grid%v = 0.0_wp
    sim%grid%p = 0.0_wp
    sim%step_count = 0
    sim%sim_time = 0.0_dp

    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * h
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        y_int = 0.54_dp * ly + &
             0.022_dp * ly * cos(4.0_dp * PI_DP * x / lx) + &
             0.015_dp * ly * cos(6.0_dp * PI_DP * x / lx + 0.7_dp) + &
             0.010_dp * ly * cos(10.0_dp * PI_DP * x / lx - 0.4_dp) + &
             0.006_dp * ly * cos(14.0_dp * PI_DP * x / lx + 1.2_dp)
        sim%grid%dye(i, j) = real(0.5_dp * (1.0_dp + tanh((y - y_int) / w0)), wp)
      end do
    end do
    call apply_velocity_bc(sim%grid)
    call apply_scalar_bc(sim%grid, sim%grid%dye)
  end subroutine rt_init_multimode

  !> Advance one Boussinesq Rayleigh-Taylor step with exact DCT-II projection.
  subroutine rt_step(sim)
    type(rt_sim_t), intent(inout) :: sim
    integer :: i, j, nx, ny, iters
    real(wp) :: dt, h, grav_c, c_face
    real(dp) :: div_sf

    nx = sim%grid%nx; ny = sim%grid%ny
    dt = sim%dt; h = sim%grid%h

    ! 1. Clamped MacCormack RK2 advection of momentum and heavy-fluid fraction c.
    call advect_velocity_maccormack(sim%grid%u, sim%grid%v, sim%u_tmp, sim%v_tmp, &
         nx, ny, h, dt, BC_WALL)
    sim%grid%u = sim%u_tmp
    sim%grid%v = sim%v_tmp
    call advect_scalar_maccormack(sim%grid%dye, sim%c_tmp, sim%grid%u, sim%grid%v, &
         nx, ny, h, dt, BC_WALL)
    sim%grid%dye = max(0.0_wp, min(1.0_wp, sim%c_tmp))

    ! 2. Viscous & scalar FTCS diffusion (guarded for explicit stability).
    if (sim%nu > 0.0_wp .and. sim%nu * dt / (h * h) < 0.24_wp) then
      call diffuse_field_ftcs(sim%grid%u, sim%u_tmp, sim%nu, h, dt, BC_WALL)
      sim%grid%u = sim%u_tmp
      call diffuse_field_ftcs(sim%grid%v, sim%v_tmp, sim%nu, h, dt, BC_WALL)
      sim%grid%v = sim%v_tmp
    end if
    if (sim%kappa > 0.0_wp .and. sim%kappa * dt / (h * h) < 0.24_wp) then
      call diffuse_field_ftcs(sim%grid%dye, sim%c_tmp, sim%kappa, h, dt, BC_WALL)
      sim%grid%dye = max(0.0_wp, min(1.0_wp, sim%c_tmp))
    end if

    ! 3. Boussinesq Atwood gravity forcing on interior vertical faces:
    !    dv/dt = -2 * At * g * (c - 1/2).
    grav_c = 2.0_wp * sim%atwood * sim%grav * dt
    do concurrent (j = 2:ny, i = 1:nx) local(c_face)
      c_face = 0.5_wp * (sim%grid%dye(i, j - 1) + sim%grid%dye(i, j))
      sim%grid%v(i, j) = sim%grid%v(i, j) - grav_c * (c_face - 0.5_wp)
    end do

    ! 4. Enforce walls and exact DCT-II divergence-free projection.
    call apply_velocity_bc(sim%grid)
    call project_velocity(sim%pres, sim%grid, iters, div_sf)
    sim%last_div_sf = div_sf
    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + real(dt, dp)
  end subroutine rt_step

  !> Drop a fresh heavy dense plume into the upper half of the mixing layer.
  subroutine rt_inject_plume(sim)
    type(rt_sim_t), intent(inout) :: sim
    integer :: i, j, nx, ny, cx, cy
    real(dp) :: r2, rad2

    nx = sim%grid%nx; ny = sim%grid%ny
    cx = max(2, min(nx - 1, nx / 2 + mod(sim%step_count * 13, max(3, nx / 3)) - nx / 6))
    cy = max(2, min(ny - 1, nint(0.70_dp * real(ny, dp))))
    rad2 = max(9.0_dp, (0.075_dp * real(ny, dp))**2)
    do j = 1, ny
      do i = 1, nx
        r2 = real((i - cx)**2 + (j - cy)**2, dp)
        if (r2 < 3.5_dp * rad2) then
          sim%grid%dye(i, j) = min(1.0_wp, sim%grid%dye(i, j) + real(0.75_dp * exp(-r2 / rad2), wp))
          if (j >= 2 .and. j <= ny) then
            sim%grid%v(i, j) = sim%grid%v(i, j) - real(0.45_dp * exp(-r2 / rad2), wp)
          end if
        end if
      end do
    end do
  end subroutine rt_inject_plume

  !> Interactive SGR 1006 mouse stirring for Rayleigh-Taylor mixing layer.
  subroutine rt_stir(sim, gx, gy, vx_in, vy_in)
    type(rt_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, vx_in, vy_in
    integer :: i, j, nx, ny, cx, cy
    real(dp) :: r2, rad2, g_w

    nx = sim%grid%nx; ny = sim%grid%ny
    cx = max(2, min(nx - 1, nint(max(0.0_sp, min(1.0_sp, gx)) * real(nx - 1, sp)) + 1))
    ! Display is flipped (top of screen = j=ny), so map screen gy to grid y = 1 - gy.
    cy = max(2, min(ny - 1, nint((1.0_sp - max(0.0_sp, min(1.0_sp, gy))) * real(ny - 1, sp)) + 1))
    rad2 = max(6.0_dp, (0.06_dp * real(ny, dp))**2)
    do j = 2, ny - 1
      do i = 2, nx - 1
        r2 = real((i - cx)**2 + (j - cy)**2, dp)
        if (r2 < 3.0_dp * rad2) then
          g_w = exp(-r2 / rad2)
          sim%grid%u(i, j) = sim%grid%u(i, j) + real(0.35_dp * real(vx_in, dp) * g_w, wp)
          sim%grid%v(i, j) = sim%grid%v(i, j) - real(0.35_dp * real(vy_in, dp) * g_w, wp)
        end if
      end do
    end do
  end subroutine rt_stir

  !> Compute exact double-precision kinetic energy, vertical KE, mass mean, and mixing width.
  function rt_diagnostics(sim) result(dg)
    type(rt_sim_t), intent(in) :: sim
    type(rt_diag_t) :: dg
    integer :: i, j, nx, ny
    real(dp), allocatable :: c_dp(:, :), v_sq(:, :)
    real(dp) :: cbar, h, mix_sum

    nx = sim%grid%nx; ny = sim%grid%ny
    h = real(sim%grid%h, dp)
    allocate(c_dp(nx, ny), v_sq(nx, ny))
    c_dp = real(sim%grid%dye, dp)
    do j = 1, ny
      do i = 1, nx
        v_sq(i, j) = 0.5_dp * (0.5_dp * real(sim%grid%v(i, j) + sim%grid%v(i, j + 1), dp))**2
      end do
    end do

    dg%ke = kinetic_energy_dp(sim%grid%u, sim%grid%v, nx, ny, sim%grid%h)
    dg%ke_vert = pairwise_sum2d_dp(v_sq) * (h * h)
    dg%mass_mean = pairwise_sum2d_dp(c_dp) / real(nx * ny, dp)
    dg%div_sf = sim%last_div_sf

    ! Integral mixing-zone thickness W = 6 * int c_bar(y) * (1 - c_bar(y)) dy.
    mix_sum = 0.0_dp
    do j = 1, ny
      cbar = sum(c_dp(:, j)) / real(nx, dp)
      mix_sum = mix_sum + 6.0_dp * cbar * (1.0_dp - cbar) * h
    end do
    dg%mix_width = mix_sum
    deallocate(c_dp, v_sq)
  end function rt_diagnostics

  !> Map Rayleigh-Taylor density & mixing interface to display [0, 1] (top = heavy fluid).
  pure subroutine rt_display_field(sim, disp, signed_mode)
    type(rt_sim_t), intent(in) :: sim
    real(sp), intent(out) :: disp(:, :)
    logical, intent(in), optional :: signed_mode
    integer :: i, j, jd, nx, ny, im, ip, jm, jp
    real(sp) :: c_val, gx, gy, grad_m, val
    logical :: is_signed

    nx = sim%grid%nx; ny = sim%grid%ny
    is_signed = .false.
    if (present(signed_mode)) is_signed = signed_mode

    do j = 1, ny
      jd = ny - j + 1
      jm = max(1, j - 1); jp = min(ny, j + 1)
      do i = 1, nx
        im = max(1, i - 1); ip = min(nx, i + 1)
        c_val = real(sim%grid%dye(i, j), sp)
        if (is_signed) then
          disp(i, jd) = max(0.0_sp, min(1.0_sp, c_val))
        else
          ! Luminous mixing-rim glow: highlight steep heavy/light interface curls + heavy core.
          gx = 0.5_sp * real(sim%grid%dye(ip, j) - sim%grid%dye(im, j), sp)
          gy = 0.5_sp * real(sim%grid%dye(i, jp) - sim%grid%dye(i, jm), sp)
          grad_m = min(1.0_sp, 2.2_sp * hypot(gx, gy))
          val = 0.62_sp * c_val + 0.58_sp * grad_m
          disp(i, jd) = max(0.0_sp, min(1.0_sp, val))
        end if
      end do
    end do
  end subroutine rt_display_field

  function rt_checksum(sim) result(ck)
    type(rt_sim_t), intent(in) :: sim
    integer(i64) :: ck
    ck = bit_checksum_wp(sim%grid%dye)
  end function rt_checksum

end module swirltran_rt
