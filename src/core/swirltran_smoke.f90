!> Wave 2 incompressible 2D MAC smoke solver (issue #7).
!>
!> Combines staggered MAC operators (swirltran_grid), selectable semi-Lagrangian
!> or clamped MacCormack advection (swirltran_advect), exact DCT / loop oracle /
!> red-black SOR pressure projection (swirltran_pressure), explicit FTCS
!> diffusion, and optional vorticity confinement (swirltran_forcing).
module swirltran_smoke
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform32
  use swirltran_reduce, only: pairwise_sum2d_sp, bit_checksum_sp
  use swirltran_grid, only: mac_grid_t, grid_init, grid_destroy, grid_zero, &
       apply_velocity_bc, compute_divergence, subtract_pressure_grad, &
       scale_free_divergence, max_velocity
  use swirltran_pressure, only: PRES_EXACT_DCT, pressure_solver_t, &
       pressure_init, pressure_destroy, pressure_solve
  use swirltran_advect, only: ADV_MACCORMACK, advect_scalar, advect_velocity
  use swirltran_forcing, only: diffuse_scalar_ftcs, diffuse_velocity_ftcs, &
       apply_vorticity_confinement
  implicit none
  private

  public :: smoke_sim_t
  public :: SMOKE_VIEW_DYE, SMOKE_VIEW_VORT, SMOKE_VIEW_SPEED, SMOKE_VIEW_PRES
  public :: smoke_init, smoke_destroy, smoke_init_plume, smoke_step
  public :: smoke_stir, smoke_set_obstacles, smoke_display_field, smoke_view_name
  public :: smoke_checksum, smoke_dye_mass_dp, smoke_project

  integer, parameter :: SMOKE_VIEW_DYE   = 1
  integer, parameter :: SMOKE_VIEW_VORT  = 2
  integer, parameter :: SMOKE_VIEW_SPEED = 3
  integer, parameter :: SMOKE_VIEW_PRES  = 4

  type :: smoke_sim_t
    type(mac_grid_t) :: grid
    type(pressure_solver_t) :: pres
    integer :: adv_scheme = ADV_MACCORMACK
    integer :: pres_method = PRES_EXACT_DCT
    integer :: step_count = 0
    integer(i64) :: seed = 42_i64
    type(rng_t) :: rng
    real(sp) :: dt = 0.025_sp
    real(sp) :: nu = 0.0_sp
    real(sp) :: kappa = 0.0_sp
    real(sp) :: vort_eps = 0.0_sp
    real(dp) :: sim_time = 0.0_dp
    logical :: emitter_on = .false.
    real(sp) :: emitter_strength = 1.0_sp
    real(sp) :: jet_speed = 1.6_sp
    real(dp) :: last_div_sf = 0.0_dp
    real(sp), allocatable :: om_corner(:, :)
  end type smoke_sim_t

contains

  !> Initialize smoke solver state and preallocated workspaces.
  subroutine smoke_init(sim, nx, ny, h, dt, bc, adv_scheme, pres_method, st, &
       nu, kappa, vort_eps, seed)
    type(smoke_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny, bc, adv_scheme, pres_method
    real(sp), intent(in) :: h, dt
    type(status_t), intent(out) :: st
    real(sp), intent(in), optional :: nu, kappa, vort_eps
    integer(i64), intent(in), optional :: seed

    if (.not. ieee_is_finite(dt)) then
      st = status_fail(STAT_INVALID_ARG, 'smoke_init: dt must be finite')
      return
    end if
    if (dt <= 0.0_sp) then
      st = status_fail(STAT_INVALID_ARG, 'smoke_init: dt must be > 0')
      return
    end if

    call grid_init(sim%grid, nx, ny, h, bc, st)
    if (.not. status_is_ok(st)) return

    call pressure_init(sim%pres, nx, ny, h, bc, pres_method, st)
    if (.not. status_is_ok(st)) then
      call grid_destroy(sim%grid)
      return
    end if

    sim%adv_scheme = adv_scheme
    sim%pres_method = pres_method
    sim%dt = dt
    sim%nu = 0.0_sp
    if (present(nu)) then
      if (ieee_is_finite(nu)) sim%nu = max(0.0_sp, nu)
    end if
    sim%kappa = 0.0_sp
    if (present(kappa)) then
      if (ieee_is_finite(kappa)) sim%kappa = max(0.0_sp, kappa)
    end if
    sim%vort_eps = 0.0_sp
    if (present(vort_eps)) then
      if (ieee_is_finite(vort_eps)) sim%vort_eps = max(0.0_sp, vort_eps)
    end if
    sim%seed = 42_i64
    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)

    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%emitter_on = .false.
    sim%last_div_sf = 0.0_dp
    allocate(sim%om_corner(0:nx, 0:ny))
    sim%om_corner = 0.0_sp
  end subroutine smoke_init

  subroutine smoke_destroy(sim)
    type(smoke_sim_t), intent(inout) :: sim
    if (allocated(sim%om_corner)) deallocate(sim%om_corner)
    call pressure_destroy(sim%pres)
    call grid_destroy(sim%grid)
  end subroutine smoke_destroy

  !> Configure the signature rising smoke plume showcase (closed box, rising jet
  !> from the bottom centre with subtle seeded eddy perturbation for vortex roll-up).
  subroutine smoke_init_plume(sim, seed)
    type(smoke_sim_t), intent(inout) :: sim
    integer(i64), intent(in), optional :: seed

    call grid_zero(sim%grid)
    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%emitter_on = .true.
    sim%emitter_strength = 1.0_sp
    sim%jet_speed = 1.85_sp
    sim%vort_eps = 0.35_sp
    sim%nu = 1.5e-4_sp
    sim%kappa = 1.0e-4_sp
    call inject_plume_source(sim)
    call smoke_project(sim)
  end subroutine smoke_init_plume

  !> Exact Helmholtz-Hodge projection of sim%grid velocity.
  pure subroutine smoke_project(sim)
    type(smoke_sim_t), intent(inout) :: sim
    real(dp) :: umax, res_tol

    call apply_velocity_bc(sim%grid%u, sim%grid%v, sim%grid%mask, &
         sim%grid%nx, sim%grid%ny, sim%grid%bc)
    call compute_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, &
         sim%grid%div, sim%grid%nx, sim%grid%ny, sim%grid%h)

    ! Scale RHS by 1/dt so u <- u - dt * G p removes divergence exactly.
    sim%grid%div = sim%grid%div / sim%dt
    umax = max_velocity(sim%grid%u, sim%grid%v, sim%grid%nx, sim%grid%ny)
    res_tol = 1.0e-5_dp * max(umax, 1.0e-6_dp) / (real(sim%dt, dp) * real(sim%grid%h, dp))
    call pressure_solve(sim%pres, sim%grid%div, sim%grid%mask, sim%grid%p, res_tol)
    call subtract_pressure_grad(sim%grid%u, sim%grid%v, sim%grid%p, sim%grid%mask, &
         sim%grid%nx, sim%grid%ny, sim%grid%h, sim%dt, sim%grid%bc)
    sim%last_div_sf = scale_free_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, &
         sim%grid%nx, sim%grid%ny)
  end subroutine smoke_project

  !> Advance one Lie-split time step of the incompressible smoke solver.
  pure subroutine smoke_step(sim)
    type(smoke_sim_t), intent(inout) :: sim

    ! 1. Optional rising plume emitter (showcase mode only).
    if (sim%emitter_on) call inject_plume_source(sim)

    ! 2. Optional vorticity confinement (smoke showcase only, zero per-step heap alloc).
    if (sim%vort_eps > 0.0_sp) then
      call apply_vorticity_confinement(sim%grid%u, sim%grid%v, sim%grid%mask, &
           sim%grid%nx, sim%grid%ny, sim%grid%h, sim%dt, sim%vort_eps, sim%grid%bc, &
           sim%om_corner, sim%grid%s_hat, sim%grid%s_back, sim%grid%s_lo, sim%grid%s_hi)
    end if

    ! 3. Self-advect MAC velocity field (zero stack/heap allocation).
    call advect_velocity(sim%grid%u, sim%grid%v, sim%grid%mask, &
         sim%grid%nx, sim%grid%ny, sim%grid%h, sim%dt, sim%grid%bc, &
         sim%adv_scheme, sim%grid%u_tmp, sim%grid%v_tmp, &
         sim%grid%u_hat, sim%grid%u_lo, sim%grid%u_hi, &
         sim%grid%v_hat, sim%grid%v_lo, sim%grid%v_hi)
    sim%grid%u = sim%grid%u_tmp
    sim%grid%v = sim%grid%v_tmp

    ! 4. Optional physical viscosity diffusion.
    if (sim%nu > 0.0_sp) then
      call diffuse_velocity_ftcs(sim%grid%u, sim%grid%v, sim%grid%mask, &
           sim%grid%nx, sim%grid%ny, sim%grid%h, sim%dt, sim%nu, sim%grid%bc, &
           sim%grid%u_tmp, sim%grid%v_tmp)
    end if

    ! 5. Incompressible pressure projection.
    call smoke_project(sim)

    ! 6. Advect dye scalar using divergence-free velocity.
    call advect_scalar(sim%grid%dye, sim%grid%u, sim%grid%v, sim%grid%mask, &
         sim%grid%nx, sim%grid%ny, sim%grid%h, sim%dt, sim%grid%bc, &
         sim%adv_scheme, sim%grid%dye_tmp, sim%grid%s_hat, sim%grid%s_back, &
         sim%grid%s_lo, sim%grid%s_hi)
    sim%grid%dye = sim%grid%dye_tmp

    ! 7. Optional scalar diffusion.
    if (sim%kappa > 0.0_sp) then
      call diffuse_scalar_ftcs(sim%grid%dye, sim%grid%mask, sim%grid%nx, sim%grid%ny, &
           sim%grid%h, sim%dt, sim%kappa, sim%grid%bc, sim%grid%dye_tmp)
    end if

    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + real(sim%dt, dp)
  end subroutine smoke_step

  !> Inject a focused luminous rising jet from bottom centre (j near ny for top-down display,
  !> rising upward toward j = 1) with gentle deterministic cross-sway so twin vortices roll up.
  pure subroutine inject_plume_source(sim)
    type(smoke_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j
    real(sp) :: cx, cy, rx, ry, x, y, r2, w, sway, jitter
    real(sp), parameter :: PI_SP = 3.14159265_sp

    nx = sim%grid%nx
    ny = sim%grid%ny
    cx = 0.50_sp * real(nx, sp)
    cy = 0.87_sp * real(ny, sp)
    rx = max(3.0_sp, 0.065_sp * real(nx, sp))
    ry = max(2.5_sp, 0.045_sp * real(ny, sp))

    call rng_uniform32(sim%rng, jitter)
    sway = 0.28_sp * sin(real(sim%sim_time, sp) * 2.2_sp * PI_SP * 0.45_sp) &
         + 0.08_sp * (jitter - 0.5_sp)

    do j = max(2, nint(cy - 2.5_sp * ry)), min(ny - 1, nint(cy + 2.5_sp * ry))
      do i = max(2, nint(cx - 2.5_sp * rx)), min(nx - 1, nint(cx + 2.5_sp * rx))
        x = (real(i, sp) - cx) / rx
        y = (real(j, sp) - cy) / ry
        r2 = x * x + y * y
        if (r2 < 5.0_sp) then
          w = exp(-1.6_sp * r2)
          sim%grid%dye(i, j) = min(1.0_sp, max(sim%grid%dye(i, j), sim%emitter_strength * w))
          ! Upward jet (negative j moves toward top of screen j=1) + gentle sway.
          sim%grid%v(i, j) = sim%grid%v(i, j) * (1.0_sp - 0.45_sp * w) - &
               sim%jet_speed * 0.45_sp * w
          sim%grid%u(i, j) = sim%grid%u(i, j) + sway * sim%jet_speed * 0.30_sp * w
        end if
      end do
    end do

    ! Gentle dye buoyancy lift everywhere dye is concentrated (gives lively plume head).
    do concurrent (j = 2:ny - 1, i = 1:nx)
      sim%grid%v(i, j) = sim%grid%v(i, j) - &
           0.55_sp * sim%dt * 0.5_sp * (sim%grid%dye(i, j) + sim%grid%dye(i, j + 1))
    end do
  end subroutine inject_plume_source

  !> Tactile mouse/pointer stir at normalized screen coordinates (gx, gy) in [0,1].
  !> Left-drag injects luminous dye + momentum; right-drag paints solid obstacles.
  pure subroutine smoke_stir(sim, gx, gy, vx_in, vy_in, paint_solid)
    type(smoke_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, vx_in, vy_in
    logical, intent(in), optional :: paint_solid
    integer :: nx, ny, cx, cy, rad, i, j
    real(sp) :: dx, dy, r2, w, vx, vy
    logical :: do_solid

    if (.not. (ieee_is_finite(gx) .and. ieee_is_finite(gy) .and. &
               ieee_is_finite(vx_in) .and. ieee_is_finite(vy_in))) return
    do_solid = .false.
    if (present(paint_solid)) do_solid = paint_solid
    nx = sim%grid%nx; ny = sim%grid%ny
    cx = max(2, min(nx - 1, nint(max(0.0_sp, min(1.0_sp, gx)) * real(nx - 1, sp)) + 1))
    cy = max(2, min(ny - 1, nint(max(0.0_sp, min(1.0_sp, gy)) * real(ny - 1, sp)) + 1))
    rad = max(2, min(8, nint(0.045_sp * real(min(nx, ny), sp))))
    vx = max(-3.0_sp, min(3.0_sp, vx_in))
    vy = max(-3.0_sp, min(3.0_sp, vy_in))

    do j = max(2, cy - rad), min(ny - 1, cy + rad)
      do i = max(2, cx - rad), min(nx - 1, cx + rad)
        dx = real(i - cx, sp) / real(rad, sp)
        dy = real(j - cy, sp) / real(rad, sp)
        r2 = dx * dx + dy * dy
        if (r2 <= 1.0_sp) then
          if (do_solid) then
            sim%grid%mask(i, j) = 0
            sim%grid%dye(i, j) = 0.0_sp
            sim%grid%u(i - 1, j) = 0.0_sp; sim%grid%u(i, j) = 0.0_sp
            sim%grid%v(i, j - 1) = 0.0_sp; sim%grid%v(i, j) = 0.0_sp
          else if (sim%grid%mask(i, j) == 1) then
            w = exp(-2.2_sp * r2)
            sim%grid%dye(i, j) = min(1.0_sp, sim%grid%dye(i, j) + 0.85_sp * w)
            sim%grid%u(i, j) = sim%grid%u(i, j) + vx * w
            sim%grid%v(i, j) = sim%grid%v(i, j) + vy * w
          end if
        end if
      end do
    end do
  end subroutine smoke_stir

  !> Apply an external solid terrain obstacle mask (0 = solid, 1 = fluid) to the
  !> staggered MAC smoke grid, zeroing blocked cells/faces and projecting.
  pure subroutine smoke_set_obstacles(sim, mask_in)
    type(smoke_sim_t), intent(inout) :: sim
    integer, intent(in) :: mask_in(sim%grid%nx, sim%grid%ny)
    integer :: i, j

    do j = 1, sim%grid%ny
      do i = 1, sim%grid%nx
        if (mask_in(i, j) == 0) then
          sim%grid%mask(i, j) = 0
          sim%grid%dye(i, j) = 0.0_sp
          sim%grid%u(i - 1, j) = 0.0_sp
          sim%grid%u(i, j) = 0.0_sp
          sim%grid%v(i, j - 1) = 0.0_sp
          sim%grid%v(i, j) = 0.0_sp
        else
          sim%grid%mask(i, j) = 1
        end if
      end do
    end do
    call smoke_project(sim)
  end subroutine smoke_set_obstacles

  !> Human-readable observable name for HUD display.
  pure function smoke_view_name(view_mode) result(name)
    integer, intent(in) :: view_mode
    character(len=10) :: name
    select case (view_mode)
    case (SMOKE_VIEW_VORT);  name = 'vorticity'
    case (SMOKE_VIEW_SPEED); name = 'speed'
    case (SMOKE_VIEW_PRES);  name = 'pressure'
    case default;            name = 'dye'
    end select
  end function smoke_view_name

  !> Map live smoke solver observable (dye, vorticity, speed, or pressure) to [0,1].
  pure subroutine smoke_display_field(sim, out_field, view_mode)
    type(smoke_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_field(sim%grid%nx, sim%grid%ny)
    integer, intent(in), optional :: view_mode
    integer :: vm, i, j, nx, ny, im, ip, jm, jp
    real(sp) :: inv2h, omg, uc, vc, spd, p_scale

    vm = SMOKE_VIEW_DYE
    if (present(view_mode)) vm = view_mode
    nx = sim%grid%nx; ny = sim%grid%ny
    inv2h = 0.5_sp / sim%grid%h

    select case (vm)
    case (SMOKE_VIEW_VORT)
      do j = 1, ny
        jm = max(1, j - 1); jp = min(ny, j + 1)
        do i = 1, nx
          im = max(1, i - 1); ip = min(nx, i + 1)
          omg = ((sim%grid%v(ip, j) + sim%grid%v(ip, j - 1)) - &
                 (sim%grid%v(im, j) + sim%grid%v(im, j - 1))) * 0.5_sp * inv2h - &
                ((sim%grid%u(i, jp) + sim%grid%u(i - 1, jp)) - &
                 (sim%grid%u(i, jm) + sim%grid%u(i - 1, jm))) * 0.5_sp * inv2h
          out_field(i, j) = 1.0_sp - exp(-0.085_sp * abs(omg))
        end do
      end do
    case (SMOKE_VIEW_SPEED)
      do j = 1, ny
        do i = 1, nx
          uc = 0.5_sp * (sim%grid%u(i - 1, j) + sim%grid%u(i, j))
          vc = 0.5_sp * (sim%grid%v(i, j - 1) + sim%grid%v(i, j))
          spd = sqrt(uc * uc + vc * vc)
          out_field(i, j) = 1.0_sp - exp(-0.95_sp * spd)
        end do
      end do
    case (SMOKE_VIEW_PRES)
      p_scale = max(1.0e-3_sp, 0.5_sp * maxval(abs(sim%grid%p)))
      do j = 1, ny
        do i = 1, nx
          out_field(i, j) = 0.5_sp + 0.5_sp * tanh(sim%grid%p(i, j) / p_scale)
        end do
      end do
    case default
      do j = 1, ny
        do i = 1, nx
          if (sim%grid%mask(i, j) == 0) then
            out_field(i, j) = 0.22_sp
          else
            out_field(i, j) = 1.0_sp - exp(-2.4_sp * max(0.0_sp, sim%grid%dye(i, j)))
          end if
        end do
      end do
    end select
  end subroutine smoke_display_field

  !> Total discrete dye mass h^2 * sum(dye) accumulated in dp.
  pure function smoke_dye_mass_dp(sim) result(mass)
    type(smoke_sim_t), intent(in) :: sim
    real(dp) :: mass
    mass = pairwise_sum2d_sp(sim%grid%dye) * real(sim%grid%h, dp)**2
  end function smoke_dye_mass_dp

  !> Combined deterministic raw-bit checksum across u, v, and dye.
  pure function smoke_checksum(sim) result(h)
    type(smoke_sim_t), intent(in) :: sim
    integer(i64) :: h

    h = bit_checksum_sp(sim%grid%u)
    h = bit_checksum_sp(sim%grid%v, h)
    h = bit_checksum_sp(sim%grid%dye, h)
  end function smoke_checksum

end module swirltran_smoke
