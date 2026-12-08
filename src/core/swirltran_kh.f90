!> Wave 13 Kelvin-Helmholtz stratified shear-layer solver (Kernel K13).
!>
!> Evolves a 2D incompressible Boussinesq stratified double shear layer on a
!> doubly periodic staggered MAC grid using perturbation buoyancy
!> b(x, y, t) = N^2 * y + b'(x, y, t) with uniform background stratification
!> N^2 = Ri_0 * (U_0 / delta)^2:
!>   Du/Dt = -grad p + nu lap u + b' y_hat
!>   Db'/Dt = -N^2 v + kappa lap b'
!>
!> Reproduces the Miles-Howard stability theorem (1961): unstable breaking
!> cat's-eye billow waves for Ri_0 < 1/4 and buoyancy-stabilized internal waves
!> for Ri_0 > 1/4, with exact periodic spectral pressure projection.
module swirltran_kh
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform32
  use swirltran_reduce, only: pairwise_sum2d_dp, bit_checksum_sp
  use swirltran_grid, only: BC_PERIODIC, mac_grid_t, grid_init, grid_destroy, grid_zero, &
       apply_velocity_bc, compute_divergence, subtract_pressure_grad, &
       scale_free_divergence, max_velocity, kinetic_energy_dp
  use swirltran_pressure, only: PRES_EXACT_DCT, pressure_solver_t, &
       pressure_init, pressure_destroy, pressure_solve
  use swirltran_advect, only: ADV_MACCORMACK, advect_scalar, advect_velocity
  use swirltran_forcing, only: diffuse_scalar_ftcs, diffuse_velocity_ftcs
  implicit none
  private

  public :: kh_sim_t, kh_diag_t
  public :: kh_init, kh_destroy, kh_init_shear, kh_step
  public :: kh_inject_pulse, kh_stir, kh_diagnostics, kh_display_field, kh_checksum

  real(dp), parameter :: PI_DP  = 3.14159265358979323846_dp
  real(dp), parameter :: TWO_PI = 6.28318530717958647692_dp

  type :: kh_diag_t
    real(dp) :: ke_total = 0.0_dp
    real(dp) :: ke_vert = 0.0_dp
    real(dp) :: max_v = 0.0_dp
    real(dp) :: div_sf = 0.0_dp
  end type kh_diag_t

  type :: kh_sim_t
    type(mac_grid_t) :: grid
    type(pressure_solver_t) :: pres
    type(rng_t) :: rng
    real(sp), allocatable :: bpert(:, :)   ! perturbation buoyancy b' (nx, ny)
    real(sp), allocatable :: tmp(:, :)     ! workspace (nx, ny)
    real(dp) :: ri = 0.04_dp
    real(dp) :: u0 = 1.0_dp
    real(dp) :: delta = 0.045_dp
    real(dp) :: n2 = 0.0_dp
    real(sp) :: dt = 0.008_sp
    real(sp) :: nu = 1.5e-4_sp
    real(sp) :: kappa = 1.5e-4_sp
    integer :: adv_scheme = ADV_MACCORMACK
    integer :: step_count = 0
    real(dp) :: sim_time = 0.0_dp
    real(dp) :: last_div_sf = 0.0_dp
    integer(i64) :: seed = 42_i64
  end type kh_sim_t

contains

  !> Initialize Kelvin-Helmholtz stratified shear solver on doubly periodic (nx, ny).
  subroutine kh_init(sim, nx, ny, ri, dt, st, nu, delta, seed)
    type(kh_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: ri
    real(sp), intent(in) :: dt
    type(status_t), intent(out) :: st
    real(sp), intent(in), optional :: nu
    real(dp), intent(in), optional :: delta
    integer(i64), intent(in), optional :: seed
    real(sp) :: h

    st = status_ok()
    if (nx < 8 .or. ny < 8 .or. mod(nx, 2) /= 0 .or. mod(ny, 2) /= 0) then
      st = status_fail(STAT_INVALID_ARG, 'kh_init: even nx, ny >= 8 required')
      return
    end if
    if (.not. ieee_is_finite(ri) .or. .not. ieee_is_finite(dt)) then
      st = status_fail(STAT_INVALID_ARG, 'kh_init: Ri and dt must be finite')
      return
    end if
    if (ri < 0.0_dp .or. dt <= 0.0_sp) then
      st = status_fail(STAT_INVALID_ARG, 'kh_init: Ri >= 0 and dt > 0 required')
      return
    end if

    h = 1.0_sp / real(ny, sp)
    call grid_init(sim%grid, nx, ny, h, BC_PERIODIC, st)
    if (.not. status_is_ok(st)) return

    call pressure_init(sim%pres, nx, ny, h, BC_PERIODIC, PRES_EXACT_DCT, st)
    if (.not. status_is_ok(st)) then
      call grid_destroy(sim%grid)
      return
    end if

    allocate(sim%bpert(nx, ny), sim%tmp(nx, ny))
    sim%bpert = 0.0_sp
    sim%tmp = 0.0_sp

    sim%ri = ri
    sim%u0 = 1.0_dp
    sim%delta = 0.045_dp
    if (present(delta)) then
      if (ieee_is_finite(delta)) then
        if (delta > 0.005_dp .and. delta < 0.25_dp) sim%delta = delta
      end if
    end if
    sim%n2 = sim%ri * (sim%u0 / sim%delta)**2
    sim%dt = dt
    sim%nu = 1.5e-4_sp
    if (present(nu)) then
      if (ieee_is_finite(nu)) sim%nu = max(0.0_sp, nu)
    end if
    sim%kappa = sim%nu
    sim%adv_scheme = ADV_MACCORMACK
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%last_div_sf = 0.0_dp
    sim%seed = 42_i64
    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)
  end subroutine kh_init

  subroutine kh_destroy(sim)
    type(kh_sim_t), intent(inout) :: sim
    if (allocated(sim%bpert)) deallocate(sim%bpert)
    if (allocated(sim%tmp)) deallocate(sim%tmp)
    call pressure_destroy(sim%pres)
    call grid_destroy(sim%grid)
  end subroutine kh_destroy

  !> Initialize double stratified shear layer + seeded wavenumber perturbation + luminous dye ribbon.
  subroutine kh_init_shear(sim, eps_amp, wave_m, seed)
    type(kh_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: eps_amp
    integer, intent(in), optional :: wave_m
    integer(i64), intent(in), optional :: seed
    integer :: i, j, nx, ny, m
    real(dp) :: h, lx, x, y, amp, d_inv, env, u_bg, v_p, d_rib
    real(sp) :: r_val
    real(dp) :: umax, res_tol

    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)
    call grid_zero(sim%grid)
    sim%bpert = 0.0_sp

    nx = sim%grid%nx; ny = sim%grid%ny
    h = real(sim%grid%h, dp)
    lx = real(nx, dp) * h
    amp = 0.04_dp
    if (present(eps_amp)) amp = eps_amp
    m = max(2, nint(0.42_dp * lx / (TWO_PI * sim%delta)))
    if (present(wave_m)) m = max(1, wave_m)
    d_inv = 1.0_dp / sim%delta

    ! Horizontal shear u(y) on u-faces (0..nx, 1..ny).
    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * h
      u_bg = sim%u0 * (tanh((y - 0.25_dp) * d_inv) - tanh((y - 0.75_dp) * d_inv) - 1.0_dp)
      do i = 0, nx
        sim%grid%u(i, j) = real(u_bg, sp)
      end do
    end do

    ! Vertical perturbation v(x, y) concentrated on both shear interfaces.
    do j = 0, ny
      y = real(j, dp) * h
      env = exp(-((y - 0.25_dp) / (2.2_dp * sim%delta))**2) + &
            exp(-((y - 0.75_dp) / (2.2_dp * sim%delta))**2)
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        call rng_uniform32(sim%rng, r_val)
        v_p = amp * (sin(TWO_PI * real(m, dp) * x / lx) + &
                     0.35_dp * sin(TWO_PI * real(m + 1, dp) * x / lx + 0.7_dp) + &
                     0.08_dp * (real(r_val, dp) - 0.5_dp)) * env
        sim%grid%v(i, j) = real(v_p, sp)
      end do
    end do

    ! Luminous passive dye silk ribbon along both shear interfaces (crisp for spiral rollup).
    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * h
      d_rib = exp(-((y - 0.25_dp) / (1.05_dp * sim%delta))**2) + &
              exp(-((y - 0.75_dp) / (1.05_dp * sim%delta))**2)
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        sim%grid%dye(i, j) = real(min(1.0_dp, d_rib * (0.85_dp + 0.15_dp * cos(TWO_PI * x / lx))), sp)
      end do
    end do

    ! Project initial velocity to be cleanly divergence-free.
    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, BC_PERIODIC)
    call compute_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, sim%grid%div, nx, ny, sim%grid%h)
    sim%grid%div = sim%grid%div / sim%dt
    umax = max_velocity(sim%grid%u, sim%grid%v, nx, ny)
    res_tol = 1.0e-5_dp * max(umax, 1.0e-9_dp) / (real(sim%dt, dp) * h)
    call pressure_solve(sim%pres, sim%grid%div, sim%grid%mask, sim%grid%p, res_tol)
    call subtract_pressure_grad(sim%grid%u, sim%grid%v, sim%grid%p, sim%grid%mask, &
         nx, ny, sim%grid%h, sim%dt, BC_PERIODIC)
    sim%last_div_sf = scale_free_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
  end subroutine kh_init_shear

  !> Inject a live localized swirl pulse into the shear layer (for interactive 'v' key).
  subroutine kh_inject_pulse(sim)
    type(kh_sim_t), intent(inout) :: sim
    integer :: i, j, nx, ny
    real(dp) :: h, lx, x, y, xc, yc, dx, dy, r2, s0
    real(sp) :: rv

    nx = sim%grid%nx; ny = sim%grid%ny
    h = real(sim%grid%h, dp)
    lx = real(nx, dp) * h
    s0 = 0.075_dp
    call rng_uniform32(sim%rng, rv)
    xc = (0.20_dp + 0.60_dp * real(rv, dp)) * lx
    yc = merge(0.25_dp, 0.75_dp, mod(sim%step_count, 2) == 0)
    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * h
      dy = y - yc
      if (dy >  0.5_dp) dy = dy - 1.0_dp
      if (dy < -0.5_dp) dy = dy + 1.0_dp
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        dx = x - xc
        if (dx >  0.5_dp * lx) dx = dx - lx
        if (dx < -0.5_dp * lx) dx = dx + lx
        r2 = (dx * dx + dy * dy) / (s0 * s0)
        if (r2 < 9.0_dp) then
          sim%grid%v(i, j) = sim%grid%v(i, j) + real(0.40_dp * sin(PI_DP * dx / s0) * exp(-r2), sp)
          sim%grid%dye(i, j) = min(1.0_sp, sim%grid%dye(i, j) + real(0.60_dp * exp(-r2), sp))
        end if
      end do
    end do
    sim%grid%v(:, 0) = sim%grid%v(:, ny)
  end subroutine kh_inject_pulse

  !> Tactile pointer stir at normalized top-down screen coordinates (gx, gy).
  pure subroutine kh_stir(sim, gx, gy, vx_in, vy_in)
    type(kh_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, vx_in, vy_in
    integer :: i, j, nx, ny
    real(dp) :: h, lx, xc, yc, dx, dy, r2, s0, w, vx, vy

    if (.not. (ieee_is_finite(gx) .and. ieee_is_finite(gy) .and. &
               ieee_is_finite(vx_in) .and. ieee_is_finite(vy_in))) return
    nx = sim%grid%nx; ny = sim%grid%ny
    h = real(sim%grid%h, dp)
    lx = real(nx, dp) * h
    xc = max(0.0_dp, min(1.0_dp, real(gx, dp))) * lx
    yc = (1.0_dp - max(0.0_dp, min(1.0_dp, real(gy, dp))))
    s0 = 0.07_dp
    vx = max(-2.5_dp, min(2.5_dp, real(vx_in, dp)))
    vy = max(-2.5_dp, min(2.5_dp, -real(vy_in, dp)))
    do j = 1, ny
      dy = (real(j, dp) - 0.5_dp) * h - yc
      if (dy >  0.5_dp) dy = dy - 1.0_dp
      if (dy < -0.5_dp) dy = dy + 1.0_dp
      do i = 1, nx
        dx = (real(i, dp) - 0.5_dp) * h - xc
        if (dx >  0.5_dp * lx) dx = dx - lx
        if (dx < -0.5_dp * lx) dx = dx + lx
        r2 = (dx * dx + dy * dy) / (s0 * s0)
        if (r2 < 9.0_dp) then
          w = exp(-r2)
          sim%grid%u(i, j) = sim%grid%u(i, j) + real(0.5_dp * vx * w, sp)
          sim%grid%v(i, j) = sim%grid%v(i, j) + real(0.5_dp * vy * w, sp)
          sim%grid%dye(i, j) = min(1.0_sp, sim%grid%dye(i, j) + real(0.7_dp * w, sp))
        end if
      end do
    end do
    sim%grid%u(0, :) = sim%grid%u(nx, :)
    sim%grid%v(:, 0) = sim%grid%v(:, ny)
  end subroutine kh_stir

  !> Advance one Boussinesq stratified shear time step (exact periodic projection).
  subroutine kh_step(sim)
    type(kh_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j, jp
    real(sp) :: h, dt, b_face, v_c
    real(dp) :: umax, res_tol

    nx = sim%grid%nx; ny = sim%grid%ny
    h = sim%grid%h; dt = sim%dt

    ! 1. Advect & diffuse velocity.
    call advect_velocity(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
         BC_PERIODIC, sim%adv_scheme, sim%grid%u_tmp, sim%grid%v_tmp, &
         sim%grid%u_hat, sim%grid%u_lo, sim%grid%u_hi, &
         sim%grid%v_hat, sim%grid%v_lo, sim%grid%v_hi)
    sim%grid%u = sim%grid%u_tmp
    sim%grid%v = sim%grid%v_tmp
    if (sim%nu > 0.0_sp) then
      call diffuse_velocity_ftcs(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, &
           h, dt, sim%nu, BC_PERIODIC, sim%grid%u_tmp, sim%grid%v_tmp)
    end if

    ! 2. Buoyancy forcing on vertical faces v(i, j) from perturbation buoyancy b'.
    if (sim%n2 > 0.0_dp) then
      do concurrent (j = 1:ny, i = 1:nx) local(jp, b_face)
        jp = merge(1, j + 1, j == ny)
        b_face = 0.5_sp * (sim%bpert(i, j) + sim%bpert(i, jp))
        sim%grid%v(i, j) = sim%grid%v(i, j) + dt * b_face
      end do
      sim%grid%v(:, 0) = sim%grid%v(:, ny)
    end if

    ! 3. Exact doubly periodic spectral pressure projection.
    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, BC_PERIODIC)
    call compute_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, sim%grid%div, nx, ny, h)
    sim%grid%div = sim%grid%div / dt
    umax = max_velocity(sim%grid%u, sim%grid%v, nx, ny)
    res_tol = 1.0e-5_dp * max(umax, 1.0e-9_dp) / (real(dt, dp) * real(h, dp))
    call pressure_solve(sim%pres, sim%grid%div, sim%grid%mask, sim%grid%p, res_tol)
    call subtract_pressure_grad(sim%grid%u, sim%grid%v, sim%grid%p, sim%grid%mask, &
         nx, ny, h, dt, BC_PERIODIC)
    sim%last_div_sf = scale_free_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny)

    ! 4. Advect & diffuse perturbation buoyancy b' + background stratification term -N^2 v.
    if (sim%n2 > 0.0_dp) then
      call advect_scalar(sim%bpert, sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
           BC_PERIODIC, sim%adv_scheme, sim%tmp, sim%grid%s_hat, sim%grid%s_back, &
           sim%grid%s_lo, sim%grid%s_hi)
      sim%bpert = sim%tmp
      do concurrent (j = 1:ny, i = 1:nx) local(v_c)
        v_c = 0.5_sp * (sim%grid%v(i, j - 1) + sim%grid%v(i, j))
        sim%bpert(i, j) = sim%bpert(i, j) - dt * real(sim%n2, sp) * v_c
      end do
      if (sim%kappa > 0.0_sp) then
        call diffuse_scalar_ftcs(sim%bpert, sim%grid%mask, nx, ny, h, dt, sim%kappa, &
             BC_PERIODIC, sim%tmp)
      end if
    end if

    ! 5. Advect & gently diffuse passive luminous dye ribbon.
    call advect_scalar(sim%grid%dye, sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
         BC_PERIODIC, sim%adv_scheme, sim%tmp, sim%grid%s_hat, sim%grid%s_back, &
         sim%grid%s_lo, sim%grid%s_hi)
    sim%grid%dye = max(0.0_sp, min(1.0_sp, sim%tmp))
    if (sim%kappa > 0.0_sp) then
      call diffuse_scalar_ftcs(sim%grid%dye, sim%grid%mask, nx, ny, h, dt, 0.5_sp * sim%kappa, &
           BC_PERIODIC, sim%tmp)
    end if

    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + real(dt, dp)
  end subroutine kh_step

  !> Compute total kinetic energy, vertical kinetic energy E_v, peak |v|, and divergence.
  pure function kh_diagnostics(sim) result(d)
    type(kh_sim_t), intent(in) :: sim
    type(kh_diag_t) :: d
    real(dp), allocatable :: v2(:, :)
    real(dp) :: h2, vc
    integer :: i, j, nx, ny

    nx = sim%grid%nx; ny = sim%grid%ny
    h2 = real(sim%grid%h, dp)**2
    allocate(v2(nx, ny))
    d%max_v = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        vc = 0.5_dp * (real(sim%grid%v(i, j - 1), dp) + real(sim%grid%v(i, j), dp))
        v2(i, j) = vc * vc
        if (abs(vc) > d%max_v) d%max_v = abs(vc)
      end do
    end do
    d%ke_total = kinetic_energy_dp(sim%grid%u, sim%grid%v, nx, ny, sim%grid%h, BC_PERIODIC)
    d%ke_vert  = 0.5_dp * pairwise_sum2d_dp(v2) * h2
    d%div_sf   = sim%last_div_sf
    deallocate(v2)
  end function kh_diagnostics

  !> Build luminous top-down [0, 1] display blending braided dye silk + vorticity glow.
  pure subroutine kh_display_field(sim, out_field)
    type(kh_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_field(sim%grid%nx, sim%grid%ny)
    integer :: i, j, nx, ny, im, ip, jm, jp, j_disp
    real(sp) :: inv2h, omg, v_glow, dye_v

    nx = sim%grid%nx; ny = sim%grid%ny
    inv2h = 0.5_sp / sim%grid%h
    do j = 1, ny
      j_disp = ny - j + 1
      jm = merge(ny, j - 1, j == 1)
      jp = merge(1,  j + 1, j == ny)
      do i = 1, nx
        im = merge(nx, i - 1, i == 1)
        ip = merge(1,  i + 1, i == nx)
        omg = ((sim%grid%v(ip, j) + sim%grid%v(ip, j - 1)) - &
               (sim%grid%v(im, j) + sim%grid%v(im, j - 1))) * 0.5_sp * inv2h - &
              ((sim%grid%u(i, jp) + sim%grid%u(i - 1, jp)) - &
               (sim%grid%u(i, jm) + sim%grid%u(i - 1, jm))) * 0.5_sp * inv2h
        v_glow = 1.0_sp - exp(-0.085_sp * abs(omg))
        dye_v = max(0.0_sp, min(1.0_sp, sim%grid%dye(i, j)))
        out_field(i, j_disp) = max(0.0_sp, min(1.0_sp, 0.62_sp * dye_v + 0.42_sp * v_glow))
      end do
    end do
  end subroutine kh_display_field

  pure function kh_checksum(sim) result(h)
    type(kh_sim_t), intent(in) :: sim
    integer(i64) :: h
    h = bit_checksum_sp(sim%grid%u)
    h = bit_checksum_sp(sim%grid%v, h)
    h = bit_checksum_sp(sim%bpert, h)
    h = bit_checksum_sp(sim%grid%dye, h)
  end function kh_checksum

end module swirltran_kh
