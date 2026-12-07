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
  public :: smoke_init, smoke_destroy, smoke_init_plume, smoke_step
  public :: smoke_checksum, smoke_dye_mass_dp, smoke_project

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
    if (present(nu)) sim%nu = max(0.0_sp, nu)
    sim%kappa = 0.0_sp
    if (present(kappa)) sim%kappa = max(0.0_sp, kappa)
    sim%vort_eps = 0.0_sp
    if (present(vort_eps)) sim%vort_eps = max(0.0_sp, vort_eps)
    sim%seed = 42_i64
    if (present(seed)) sim%seed = seed
    call rng_seed(sim%rng, sim%seed)

    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%emitter_on = .false.
    sim%last_div_sf = 0.0_dp
  end subroutine smoke_init

  subroutine smoke_destroy(sim)
    type(smoke_sim_t), intent(inout) :: sim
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

    ! 2. Optional vorticity confinement (smoke showcase only).
    if (sim%vort_eps > 0.0_sp) then
      call apply_vorticity_confinement(sim%grid%u, sim%grid%v, sim%grid%mask, &
           sim%grid%nx, sim%grid%ny, sim%grid%h, sim%dt, sim%vort_eps, sim%grid%bc)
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
