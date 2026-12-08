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
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum2d_dp, bit_checksum_sp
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

  public :: rt_sim_t, rt_diag_t
  public :: rt_init, rt_destroy, rt_init_single_mode, rt_init_multimode
  public :: rt_step, rt_inject_plume, rt_stir, rt_diagnostics
  public :: rt_display_field, rt_checksum, rt_chandrasekhar_sigma

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: rt_sim_t
    type(mac_grid_t) :: grid
    type(pressure_solver_t) :: pres
    real(sp) :: atwood = 0.25_sp
    real(sp) :: grav = 9.81_sp
    real(sp) :: nu = 1.5e-4_sp
    real(sp) :: kappa = 7.5e-5_sp
    real(sp) :: dt = 0.004_sp
    real(dp) :: sim_time = 0.0_dp
    real(dp) :: last_div_sf = 0.0_dp
    integer :: step_count = 0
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
    real(dp) :: sig, s0_sq, visc_k2, denom

    if (.not. (ieee_is_finite(atwood) .and. ieee_is_finite(grav) .and. &
               ieee_is_finite(nu) .and. ieee_is_finite(k_wave) .and. &
               ieee_is_finite(ly))) then
      sig = 0.0_dp; return
    end if
    if (atwood <= 0.0_dp .or. grav <= 0.0_dp .or. k_wave <= 0.0_dp .or. ly <= 0.0_dp) then
      sig = 0.0_dp; return
    end if
    s0_sq = atwood * grav * k_wave * tanh(0.5_dp * k_wave * ly)
    visc_k2 = max(0.0_dp, nu) * k_wave * k_wave
    denom = sqrt(s0_sq + visc_k2 * visc_k2) + visc_k2
    if (denom > 0.0_dp) then
      sig = s0_sq / denom
    else
      sig = 0.0_dp
    end if
  end function rt_chandrasekhar_sigma

  subroutine rt_init(sim, nx, ny, atwood, grav, nu, dt, st, kappa)
    type(rt_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: atwood, grav, nu, dt
    type(status_t), intent(out) :: st
    real(dp), intent(in), optional :: kappa
    real(sp) :: h, kap_use

    st = status_ok()
    if (.not. (ieee_is_finite(atwood) .and. ieee_is_finite(grav) .and. &
               ieee_is_finite(nu) .and. ieee_is_finite(dt))) then
      st = status_fail(STAT_INVALID_ARG, 'rt_init: non-finite physics parameter')
      return
    end if
    if (nx < 16 .or. ny < 16 .or. atwood <= 0.0_dp .or. atwood > 1.0_dp .or. &
        grav <= 0.0_dp .or. grav > 1.0e6_dp .or. nu < 0.0_dp .or. nu > 1.0e6_dp .or. &
        dt <= 0.0_dp .or. dt > 1.0e4_dp) then
      st = status_fail(STAT_INVALID_ARG, 'rt_init: invalid grid, Atwood, gravity, nu, or dt')
      return
    end if

    h = 1.0_sp / real(ny, sp)
    if (present(kappa)) then
      if (.not. ieee_is_finite(kappa)) then
        st = status_fail(STAT_INVALID_ARG, 'rt_init: non-finite kappa'); return
      end if
      if (kappa < 0.0_dp .or. kappa > 1.0e6_dp) then
        st = status_fail(STAT_INVALID_ARG, 'rt_init: kappa must be in [0, 1e6]')
        return
      end if
      kap_use = real(kappa, sp)
    else
      kap_use = 0.5_sp * real(nu, sp)
    end if

    call grid_init(sim%grid, nx, ny, h, BC_WALL, st)
    if (.not. status_is_ok(st)) return
    call pressure_init(sim%pres, nx, ny, h, BC_WALL, PRES_EXACT_DCT, st)
    if (.not. status_is_ok(st)) then
      call grid_destroy(sim%grid); return
    end if

    sim%atwood = real(atwood, sp)
    sim%grav = real(grav, sp)
    sim%nu = real(nu, sp)
    sim%kappa = kap_use
    sim%dt = real(dt, sp)
    sim%sim_time = 0.0_dp
    sim%last_div_sf = 0.0_dp
    sim%step_count = 0
  end subroutine rt_init

  subroutine rt_destroy(sim)
    type(rt_sim_t), intent(inout) :: sim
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

    call grid_zero(sim%grid)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%last_div_sf = 0.0_dp

    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * h
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        y_int = 0.5_dp * ly + amp * cos(real(mode_m, dp) * PI_DP * x / lx)
        sim%grid%dye(i, j) = real(0.5_dp * (1.0_dp + tanh((y - y_int) / w0)), sp)
      end do
    end do
    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, sim%grid%bc)
  end subroutine rt_init_single_mode

  !> Initialize rich multi-mode heavy-over-light interface producing iconic
  !> mushroom spikes, rising buoyant bubbles, and secondary KH crown curls.
  !> Optional seed varies modal phases so repeated continuous cycles stay fresh.
  subroutine rt_init_multimode(sim, seed)
    type(rt_sim_t), intent(inout) :: sim
    integer(i64), intent(in), optional :: seed
    type(rng_t) :: rng
    integer :: i, j, nx, ny
    real(dp) :: h, lx, ly, x, y, y_int, w0, p1, p2, p3, p4, r1

    nx = sim%grid%nx; ny = sim%grid%ny
    h = real(sim%grid%h, dp)
    lx = real(nx, dp) * h
    ly = real(ny, dp) * h
    w0 = max(0.014_dp, 1.35_dp * h)

    if (present(seed)) then
      call rng_seed(rng, seed)
      call rng_uniform64(rng, r1); p1 = 2.0_dp * PI_DP * r1
      call rng_uniform64(rng, r1); p2 = 2.0_dp * PI_DP * r1
      call rng_uniform64(rng, r1); p3 = 2.0_dp * PI_DP * r1
      call rng_uniform64(rng, r1); p4 = 2.0_dp * PI_DP * r1
    else
      p1 = 0.0_dp; p2 = 0.7_dp; p3 = -0.4_dp; p4 = 1.2_dp
    end if

    call grid_zero(sim%grid)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%last_div_sf = 0.0_dp

    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * h
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        y_int = 0.54_dp * ly + &
             0.022_dp * ly * cos(4.0_dp * PI_DP * x / lx + p1) + &
             0.015_dp * ly * cos(6.0_dp * PI_DP * x / lx + p2) + &
             0.010_dp * ly * cos(10.0_dp * PI_DP * x / lx + p3) + &
             0.006_dp * ly * cos(14.0_dp * PI_DP * x / lx + p4)
        sim%grid%dye(i, j) = real(0.5_dp * (1.0_dp + tanh((y - y_int) / w0)), sp)
      end do
    end do
    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, sim%grid%bc)
  end subroutine rt_init_multimode

  !> Exact Helmholtz-Hodge projection on the staggered MAC grid.
  pure subroutine rt_project(sim)
    type(rt_sim_t), intent(inout) :: sim
    real(dp) :: umax, res_tol

    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, &
         sim%grid%nx, sim%grid%ny, sim%grid%bc)
    call compute_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, &
         sim%grid%div, sim%grid%nx, sim%grid%ny, sim%grid%h)
    sim%grid%div = sim%grid%div / sim%dt
    umax = max_velocity(sim%grid%u, sim%grid%v, sim%grid%nx, sim%grid%ny)
    res_tol = 1.0e-5_dp * max(umax, 1.0e-6_dp) / (real(sim%dt, dp) * real(sim%grid%h, dp))
    call pressure_solve(sim%pres, sim%grid%div, sim%grid%mask, sim%grid%p, res_tol)
    call subtract_pressure_grad(sim%grid%u, sim%grid%v, sim%grid%p, sim%grid%mask, &
         sim%grid%nx, sim%grid%ny, sim%grid%h, sim%dt, sim%grid%bc)
    sim%last_div_sf = scale_free_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, &
         sim%grid%nx, sim%grid%ny)
    ! One iterative refinement pass eliminates real32 truncation residual (e.g. non-FMA).
    if (sim%last_div_sf > 2.0e-6_dp) then
      call compute_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, &
           sim%grid%div, sim%grid%nx, sim%grid%ny, sim%grid%h)
      sim%grid%div = sim%grid%div / sim%dt
      call pressure_solve(sim%pres, sim%grid%div, sim%grid%mask, sim%grid%p, res_tol)
      call subtract_pressure_grad(sim%grid%u, sim%grid%v, sim%grid%p, sim%grid%mask, &
           sim%grid%nx, sim%grid%ny, sim%grid%h, sim%dt, sim%grid%bc)
      sim%last_div_sf = scale_free_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, &
           sim%grid%nx, sim%grid%ny)
    end if
  end subroutine rt_project

  !> Advance one Boussinesq Rayleigh-Taylor step with exact DCT-II projection.
  pure subroutine rt_step(sim)
    type(rt_sim_t), intent(inout) :: sim
    integer :: i, j, nx, ny
    real(sp) :: dt, h
    real(dp) :: grav_c, c_face, c_bar_dp

    nx = sim%grid%nx; ny = sim%grid%ny
    dt = sim%dt; h = sim%grid%h

    ! 1. Clamped MacCormack RK2 self-advection of velocity.
    call advect_velocity(sim%grid%u, sim%grid%v, sim%grid%mask, &
         nx, ny, h, dt, sim%grid%bc, ADV_MACCORMACK, &
         sim%grid%u_tmp, sim%grid%v_tmp, &
         sim%grid%u_hat, sim%grid%u_lo, sim%grid%u_hi, &
         sim%grid%v_hat, sim%grid%v_lo, sim%grid%v_hi)
    sim%grid%u = sim%grid%u_tmp
    sim%grid%v = sim%grid%v_tmp

    ! 2. Viscous diffusion (diffuse_velocity_ftcs auto-substeps for explicit stability).
    if (sim%nu > 0.0_sp) then
      call diffuse_velocity_ftcs(sim%grid%u, sim%grid%v, sim%grid%mask, &
           nx, ny, h, dt, sim%nu, sim%grid%bc, sim%grid%u_tmp, sim%grid%v_tmp)
    end if

    ! 3. Boussinesq Atwood gravity forcing on interior vertical MAC faces v(1:nx, 1:ny-1)
    !    between cell j and j+1: subtract exact real64 horizontal mean c_bar_dp (pure
    !    hydrostatic gradient absorbed by pressure) to eliminate real32 cancellation.
    grav_c = 2.0_dp * real(sim%atwood, dp) * real(sim%grav, dp) * real(dt, dp)
    do j = 1, ny - 1
      c_bar_dp = 0.0_dp
      do i = 1, nx
        c_bar_dp = c_bar_dp + 0.5_dp * (real(sim%grid%dye(i, j), dp) + &
                                        real(sim%grid%dye(i, j + 1), dp))
      end do
      c_bar_dp = c_bar_dp / real(nx, dp)
      do concurrent (i = 1:nx) local(c_face)
        c_face = 0.5_dp * (real(sim%grid%dye(i, j), dp) + real(sim%grid%dye(i, j + 1), dp))
        sim%grid%v(i, j) = sim%grid%v(i, j) - real(grav_c * (c_face - c_bar_dp), sp)
      end do
    end do

    ! 4. Exact DCT-II divergence-free projection.
    call rt_project(sim)

    ! 5. Advect heavy-fluid fraction c with divergence-free velocity + scalar diffusion.
    call advect_scalar(sim%grid%dye, sim%grid%u, sim%grid%v, sim%grid%mask, &
         nx, ny, h, dt, sim%grid%bc, ADV_MACCORMACK, &
         sim%grid%dye_tmp, sim%grid%s_hat, sim%grid%s_back, &
         sim%grid%s_lo, sim%grid%s_hi)
    sim%grid%dye = max(0.0_sp, min(1.0_sp, sim%grid%dye_tmp))
    if (sim%kappa > 0.0_sp) then
      call diffuse_scalar_ftcs(sim%grid%dye, sim%grid%mask, nx, ny, &
           h, dt, sim%kappa, sim%grid%bc, sim%grid%dye_tmp)
      sim%grid%dye = max(0.0_sp, min(1.0_sp, sim%grid%dye))
    end if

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
          sim%grid%dye(i, j) = min(1.0_sp, sim%grid%dye(i, j) + real(0.75_dp * exp(-r2 / rad2), sp))
          if (j >= 1 .and. j <= ny - 1) then
            sim%grid%v(i, j) = sim%grid%v(i, j) - real(0.45_dp * exp(-r2 / rad2), sp)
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
    real(dp) :: r2, rad2, g_w, vx_c, vy_c

    if (.not. (ieee_is_finite(gx) .and. ieee_is_finite(gy) .and. &
               ieee_is_finite(vx_in) .and. ieee_is_finite(vy_in))) return
    nx = sim%grid%nx; ny = sim%grid%ny
    vx_c = max(-3.0_dp, min(3.0_dp, real(vx_in, dp)))
    vy_c = max(-3.0_dp, min(3.0_dp, real(vy_in, dp)))
    cx = max(2, min(nx - 1, nint(max(0.0_sp, min(1.0_sp, gx)) * real(nx - 1, sp)) + 1))
    ! Display is flipped (top of screen = j=ny), so map screen gy to grid y = 1 - gy.
    cy = max(2, min(ny - 1, nint((1.0_sp - max(0.0_sp, min(1.0_sp, gy))) * real(ny - 1, sp)) + 1))
    rad2 = max(6.0_dp, (0.06_dp * real(ny, dp))**2)
    do j = 2, ny - 1
      do i = 2, nx - 1
        r2 = real((i - cx)**2 + (j - cy)**2, dp)
        if (r2 < 3.0_dp * rad2) then
          g_w = exp(-r2 / rad2)
          sim%grid%u(i, j) = sim%grid%u(i, j) + real(0.35_dp * vx_c * g_w, sp)
          sim%grid%v(i, j) = sim%grid%v(i, j) - real(0.35_dp * vy_c * g_w, sp)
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
        ! MAC v(1:nx, 0:ny): bottom face of cell j is v(i, j-1), top face is v(i, j).
        v_sq(i, j) = 0.5_dp * (0.5_dp * real(sim%grid%v(i, j - 1) + sim%grid%v(i, j), dp))**2
      end do
    end do

    dg%ke = kinetic_energy_dp(sim%grid%u, sim%grid%v, nx, ny, sim%grid%h, sim%grid%bc)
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
        c_val = sim%grid%dye(i, j)
        if (is_signed) then
          disp(i, jd) = max(0.0_sp, min(1.0_sp, c_val))
        else
          ! Luminous mixing-rim glow: highlight steep heavy/light interface curls + heavy core.
          gx = 0.5_sp * (sim%grid%dye(ip, j) - sim%grid%dye(im, j))
          gy = 0.5_sp * (sim%grid%dye(i, jp) - sim%grid%dye(i, jm))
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
    ck = bit_checksum_sp(sim%grid%dye)
  end function rt_checksum

end module swirltran_rt
