!> Wave 7 von Karman cylinder vortex street solver (--preset karman, issue #12).
!>
!> Solves 2D incompressible flow past a masked circular cylinder on a staggered
!> MAC grid with:
!>   - solid cylinder mask m(i,j) = 0 inside (x - xc)^2 + (y - yc)^2 <= R^2,
!>     effective diameter D_eff = 2*h*sqrt(N_s / pi)
!>   - exact no-slip (normal and tangential ghost reflection) on cylinder faces
!>   - constant inflow u(0,j) = U, mass-balanced convective outflow at i = nx,
!>     free-slip top and bottom channel walls
!>   - clamped MacCormack advection (nu_num <= 0.43*nu feasibility rule met)
!>   - masked geometric multigrid V(2,2) pressure projection (PRES_MG_V22)
!>
!> See docs/math/obstacles-and-vorticity.md.
module swirltran_karman
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_reduce, only: bit_checksum_sp
  use swirltran_grid, only: BC_WALL, mac_grid_t, grid_init, grid_destroy, grid_zero, &
       compute_divergence, scale_free_divergence, max_velocity
  use swirltran_pressure, only: PRES_MG_V22, PRES_RB_SOR, pressure_solver_t, &
       pressure_init, pressure_destroy, pressure_solve
  use swirltran_advect, only: ADV_MACCORMACK, advect_scalar, advect_velocity
  use swirltran_forcing, only: diffuse_scalar_ftcs
  implicit none
  private

  public :: karman_sim_t
  public :: karman_init, karman_destroy, karman_step
  public :: karman_vorticity, karman_display_field, karman_checksum
  public :: karman_solid_face_max_vel, karman_probe_v

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: karman_sim_t
    type(mac_grid_t) :: grid
    type(pressure_solver_t) :: pres
    integer :: step_count = 0
    integer :: n_solid = 0
    real(sp) :: u_in = 1.0_sp
    real(sp) :: re = 100.0_sp
    real(sp) :: nu = 0.01_sp
    real(sp) :: dt = 0.01_sp
    real(sp) :: cyl_x = 0.0_sp
    real(sp) :: cyl_y = 0.0_sp
    real(sp) :: cyl_r = 0.0_sp
    real(dp) :: d_eff = 0.0_dp
    real(dp) :: sim_time = 0.0_dp
    real(dp) :: last_div_sf = 0.0_dp
  end type karman_sim_t

contains

  !> Initialize cylinder-in-channel MAC solver at target Reynolds number Re.
  !> Default cylinder sits at x_c = 0.25*Lx, y_c = 0.5*Ly + asym_cells*h with
  !> diameter diam_cells*h (h = 1.0 in channel-cell units).
  subroutine karman_init(sim, nx, ny, re, diam_cells, st, asym_cells, pres_method)
    type(karman_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: re, diam_cells
    type(status_t), intent(out) :: st
    real(dp), intent(in), optional :: asym_cells
    integer, intent(in), optional :: pres_method
    integer :: i, j, pmeth
    real(dp) :: xc, yc, r_cyl, dx, dy, asym
    real(sp) :: h_cell

    st = status_ok()
    if (nx < 16 .or. ny < 8) then
      st = status_fail(STAT_INVALID_ARG, 'karman_init: need nx >= 16 and ny >= 8')
      return
    end if
    if (.not. (ieee_is_finite(re) .and. ieee_is_finite(diam_cells))) then
      st = status_fail(STAT_INVALID_ARG, 'karman_init: re and diam_cells must be finite')
      return
    end if
    if (re <= 0.1_dp .or. re > 1.0e5_dp) then
      st = status_fail(STAT_INVALID_ARG, 'karman_init: re must be in (0.1, 1e5]')
      return
    end if
    if (diam_cells < 2.0_dp .or. diam_cells > 0.5_dp * real(ny, dp)) then
      st = status_fail(STAT_INVALID_ARG, 'karman_init: diam_cells out of range')
      return
    end if

    h_cell = 1.0_sp
    call grid_init(sim%grid, nx, ny, h_cell, BC_WALL, st)
    if (.not. status_is_ok(st)) return

    pmeth = PRES_MG_V22
    if (present(pres_method)) pmeth = pres_method
    if (pmeth /= PRES_MG_V22 .and. pmeth /= PRES_RB_SOR) pmeth = PRES_MG_V22
    call pressure_init(sim%pres, nx, ny, h_cell, BC_WALL, pmeth, st, max_iter=200)
    if (.not. status_is_ok(st)) then
      call grid_destroy(sim%grid)
      return
    end if

    asym = 0.0_dp
    if (present(asym_cells)) then
      if (ieee_is_finite(asym_cells)) asym = max(-0.25_dp * real(ny, dp), min(0.25_dp * real(ny, dp), asym_cells))
    end if
    xc = 0.24_dp * real(nx, dp)
    yc = 0.50_dp * real(ny, dp) + asym
    r_cyl = 0.5_dp * diam_cells

    sim%n_solid = 0
    do j = 1, ny
      dy = (real(j, dp) - 0.5_dp) - yc
      do i = 1, nx
        dx = (real(i, dp) - 0.5_dp) - xc
        if (dx * dx + dy * dy <= r_cyl * r_cyl) then
          sim%grid%mask(i, j) = 0
          sim%n_solid = sim%n_solid + 1
        else
          sim%grid%mask(i, j) = 1
        end if
      end do
    end do

    sim%d_eff = 2.0_dp * sqrt(real(max(1, sim%n_solid), dp) / PI_DP)
    sim%u_in = 1.0_sp
    sim%re = real(re, sp)
    sim%nu = real(real(sim%u_in, dp) * sim%d_eff / re, sp)
    sim%dt = 0.40_sp
    sim%cyl_x = real(xc, sp)
    sim%cyl_y = real(yc, sp)
    sim%cyl_r = real(r_cyl, sp)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%last_div_sf = 0.0_dp

    ! Uniform inflow initial condition everywhere in fluid, zero on solid faces.
    call grid_zero(sim%grid)
    sim%grid%u = sim%u_in
    sim%grid%v = 0.0_sp
    call apply_karman_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, sim%u_in)
  end subroutine karman_init

  subroutine karman_destroy(sim)
    type(karman_sim_t), intent(inout) :: sim
    call pressure_destroy(sim%pres)
    call grid_destroy(sim%grid)
  end subroutine karman_destroy

  !> Enforce inflow u(0,j)=U, mass-balanced convective outflow u(nx,j),
  !> free-slip top/bottom walls, and exact zero normal velocity on solid faces.
  pure subroutine apply_karman_bc(u, v, mask, nx, ny, u_in)
    integer, intent(in) :: nx, ny
    real(sp), intent(inout) :: u(0:nx, 1:ny), v(1:nx, 0:ny)
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp), intent(in) :: u_in
    integer :: i, j
    real(dp) :: sum_in, sum_out
    real(sp) :: corr

    sum_in = 0.0_dp
    sum_out = 0.0_dp
    do j = 1, ny
      u(0, j) = u_in
      u(nx, j) = u(nx - 1, j)
      sum_in = sum_in + real(u(0, j), dp)
      sum_out = sum_out + real(u(nx, j), dp)
    end do
    corr = real((sum_in - sum_out) / real(ny, dp), sp)
    do j = 1, ny
      u(nx, j) = u(nx, j) + corr
    end do

    do i = 1, nx
      v(i, 0) = 0.0_sp
      v(i, ny) = 0.0_sp
    end do

    ! Zero normal velocity on every interior face adjacent to a solid cell.
    do j = 1, ny
      do i = 1, nx - 1
        if (mask(i, j) == 0 .or. mask(i + 1, j) == 0) u(i, j) = 0.0_sp
      end do
    end do
    do j = 1, ny - 1
      do i = 1, nx
        if (mask(i, j) == 0 .or. mask(i, j + 1) == 0) v(i, j) = 0.0_sp
      end do
    end do
  end subroutine apply_karman_bc

  !> Subtract dt * G p on interior fluid faces only, preserving inflow u(0, :)
  !> and mass-balanced outflow u(nx, :) while keeping solid faces exactly zero.
  pure subroutine subtract_karman_pressure_grad(u, v, p, mask, nx, ny, h, dt)
    integer, intent(in) :: nx, ny
    real(sp), intent(inout) :: u(0:nx, 1:ny), v(1:nx, 0:ny)
    real(sp), intent(in) :: p(1:nx, 1:ny), h, dt
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp) :: scale
    integer :: i, j

    scale = dt / h
    do concurrent (j = 1:ny, i = 1:nx - 1)
      if (mask(i, j) == 1 .and. mask(i + 1, j) == 1) then
        u(i, j) = u(i, j) - scale * (p(i + 1, j) - p(i, j))
      else
        u(i, j) = 0.0_sp
      end if
    end do
    do concurrent (j = 1:ny - 1, i = 1:nx)
      if (mask(i, j) == 1 .and. mask(i, j + 1) == 1) then
        v(i, j) = v(i, j) - scale * (p(i, j + 1) - p(i, j))
      else
        v(i, j) = 0.0_sp
      end if
    end do
    do i = 1, nx
      v(i, 0) = 0.0_sp
      v(i, ny) = 0.0_sp
    end do
  end subroutine subtract_karman_pressure_grad

  !> Auto-substepped FTCS velocity diffusion with exact no-slip ghost reflection
  !> across cylinder solid cells and free-slip on top/bottom channel walls.
  pure subroutine diffuse_karman_velocity(u, v, mask, nx, ny, h, dt, nu, u_in, u_tmp, v_tmp)
    integer, intent(in) :: nx, ny
    real(sp), intent(inout) :: u(0:nx, 1:ny), v(1:nx, 0:ny)
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp), intent(in) :: h, dt, nu, u_in
    real(sp), intent(out) :: u_tmp(0:nx, 1:ny), v_tmp(1:nx, 0:ny)
    integer :: nsub, s, i, j
    real(sp) :: d_tot, d_sub, uc, vc, ul, ur, ud, uu_n, vl, vr, vd, vu_n

    if (nu <= 0.0_sp) return
    d_tot = nu * dt / (h * h)
    nsub = max(1, ceiling(d_tot / 0.20_sp))
    d_sub = d_tot / real(nsub, sp)

    do s = 1, nsub
      u_tmp = u
      v_tmp = v
      do j = 1, ny
        do i = 1, nx - 1
          if (mask(i, j) == 0 .or. mask(i + 1, j) == 0) then
            u_tmp(i, j) = 0.0_sp
            cycle
          end if
          uc = u(i, j)
          ul = u(i - 1, j)
          ur = u(i + 1, j)
          ! Free-slip on outer y-walls; no-slip (-uc) against solid cylinder neighbors.
          if (j == 1) then
            ud = uc
          else if (mask(i, j - 1) == 0 .or. mask(i + 1, j - 1) == 0) then
            ud = -uc
          else
            ud = u(i, j - 1)
          end if
          if (j == ny) then
            uu_n = uc
          else if (mask(i, j + 1) == 0 .or. mask(i + 1, j + 1) == 0) then
            uu_n = -uc
          else
            uu_n = u(i, j + 1)
          end if
          u_tmp(i, j) = uc + d_sub * (ul + ur + ud + uu_n - 4.0_sp * uc)
        end do
      end do

      do j = 1, ny - 1
        do i = 1, nx
          if (mask(i, j) == 0 .or. mask(i, j + 1) == 0) then
            v_tmp(i, j) = 0.0_sp
            cycle
          end if
          vc = v(i, j)
          ! Zero tangential v at west inflow (-vc), zero-gradient at east outflow,
          ! no-slip (-vc) against solid cylinder cells.
          if (i == 1) then
            vl = -vc
          else if (mask(i - 1, j) == 0 .or. mask(i - 1, j + 1) == 0) then
            vl = -vc
          else
            vl = v(i - 1, j)
          end if
          if (i == nx) then
            vr = vc
          else if (mask(i + 1, j) == 0 .or. mask(i + 1, j + 1) == 0) then
            vr = -vc
          else
            vr = v(i + 1, j)
          end if
          vd = v(i, j - 1)
          vu_n = v(i, j + 1)
          v_tmp(i, j) = vc + d_sub * (vl + vr + vd + vu_n - 4.0_sp * vc)
        end do
      end do

      u = u_tmp
      v = v_tmp
      call apply_karman_bc(u, v, mask, nx, ny, u_in)
    end do
  end subroutine diffuse_karman_velocity

  !> Advance one step of the Karman vortex-street solver.
  pure subroutine karman_step(sim)
    type(karman_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j, j_emit_lo, j_emit_hi
    real(sp) :: h, dt, dy_c, emit
    real(dp) :: umax, res_tol

    nx = sim%grid%nx
    ny = sim%grid%ny
    h = sim%grid%h
    dt = sim%dt

    ! 1. Clamped MacCormack velocity advection + inflow/outflow BCs.
    call advect_velocity(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
         BC_WALL, ADV_MACCORMACK, sim%grid%u_tmp, sim%grid%v_tmp, &
         sim%grid%u_hat, sim%grid%u_lo, sim%grid%u_hi, &
         sim%grid%v_hat, sim%grid%v_lo, sim%grid%v_hi)
    sim%grid%u = sim%grid%u_tmp
    sim%grid%v = sim%grid%v_tmp
    call apply_karman_bc(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, sim%u_in)

    ! 2. Viscous diffusion with no-slip cylinder boundary layer.
    call diffuse_karman_velocity(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, &
         h, dt, sim%nu, sim%u_in, sim%grid%u_tmp, sim%grid%v_tmp)

    ! 3. Masked geometric multigrid pressure projection.
    call compute_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, sim%grid%div, nx, ny, h)
    sim%grid%div = sim%grid%div / dt
    umax = max_velocity(sim%grid%u, sim%grid%v, nx, ny)
    res_tol = 1.0e-5_dp * max(umax, 1.0e-9_dp) / (real(dt, dp) * real(h, dp))
    call pressure_solve(sim%pres, sim%grid%div, sim%grid%mask, sim%grid%p, res_tol)
    call subtract_karman_pressure_grad(sim%grid%u, sim%grid%v, sim%grid%p, sim%grid%mask, &
         nx, ny, h, dt)
    sim%last_div_sf = scale_free_divergence(sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny)

    ! 4. Passive wake tracer ribbon injected upstream of cylinder for display.
    call advect_scalar(sim%grid%dye, sim%grid%u, sim%grid%v, sim%grid%mask, nx, ny, h, dt, &
         BC_WALL, ADV_MACCORMACK, sim%grid%dye_tmp, sim%grid%s_hat, sim%grid%s_back, &
         sim%grid%s_lo, sim%grid%s_hi)
    sim%grid%dye = max(0.0_sp, min(1.5_sp, sim%grid%dye_tmp))
    call diffuse_scalar_ftcs(sim%grid%dye, sim%grid%mask, nx, ny, h, dt, &
         0.25_sp * sim%nu, BC_WALL, sim%grid%dye_tmp)

    j_emit_lo = max(2, nint(sim%cyl_y - 1.35_sp * sim%cyl_r))
    j_emit_hi = min(ny - 1, nint(sim%cyl_y + 1.35_sp * sim%cyl_r))
    do j = j_emit_lo, j_emit_hi
      dy_c = ((real(j, sp) - 0.5_sp) - sim%cyl_y) / max(1.0_sp, sim%cyl_r)
      emit = exp(-0.5_sp * dy_c * dy_c)
      do i = 1, 3
        if (sim%grid%mask(i, j) == 1) sim%grid%dye(i, j) = max(sim%grid%dye(i, j), 0.85_sp * emit)
      end do
    end do
    ! Clear tracer inside solid cylinder and absorb gently at outflow column.
    do j = 1, ny
      do i = 1, nx
        if (sim%grid%mask(i, j) == 0) sim%grid%dye(i, j) = 0.0_sp
      end do
      sim%grid%dye(nx, j) = 0.5_sp * sim%grid%dye(nx - 1, j)
    end do

    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + real(dt, dp)
  end subroutine karman_step

  !> Compute cell-centred discrete vorticity omega = dv/dx - du/dy.
  pure subroutine karman_vorticity(sim, omega)
    type(karman_sim_t), intent(in) :: sim
    real(sp), intent(out) :: omega(sim%grid%nx, sim%grid%ny)
    integer :: i, j, nx, ny, im, ip, jm, jp
    real(sp) :: inv_2h, dvdx, dudy

    nx = sim%grid%nx; ny = sim%grid%ny
    inv_2h = 0.5_sp / sim%grid%h
    do j = 1, ny
      jm = max(1, j - 1); jp = min(ny, j + 1)
      do i = 1, nx
        if (sim%grid%mask(i, j) == 0) then
          omega(i, j) = 0.0_sp
          cycle
        end if
        im = max(1, i - 1); ip = min(nx, i + 1)
        dvdx = 0.5_sp * ((sim%grid%v(ip, j) + sim%grid%v(ip, j - 1)) - &
                         (sim%grid%v(im, j) + sim%grid%v(im, j - 1))) * inv_2h
        dudy = 0.5_sp * ((sim%grid%u(i, jp) + sim%grid%u(i - 1, jp)) - &
                         (sim%grid%u(i, jm) + sim%grid%u(i - 1, jm))) * inv_2h
        omega(i, j) = dvdx - dudy
      end do
    end do
  end subroutine karman_vorticity

  !> Build top-down [0, 1] display field blending luminous wake vorticity and
  !> advected tracer streaks around the crisp dark cylinder silhouette.
  pure subroutine karman_display_field(sim, out_field)
    type(karman_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_field(sim%grid%nx, sim%grid%ny)
    real(sp), allocatable :: omg(:, :)
    integer :: i, j, nx, ny, j_disp
    real(sp) :: vort_scale, v_glow, d_glow

    nx = sim%grid%nx; ny = sim%grid%ny
    allocate(omg(nx, ny))
    call karman_vorticity(sim, omg)
    vort_scale = max(0.05_sp, 1.4_sp * sim%u_in / real(max(1.0_dp, sim%d_eff), sp))

    do j = 1, ny
      j_disp = ny - j + 1
      do i = 1, nx
        if (sim%grid%mask(i, j) == 0) then
          out_field(i, j_disp) = 0.0_sp
        else
          v_glow = 1.0_sp - exp(-1.6_sp * abs(omg(i, j)) / vort_scale)
          d_glow = 0.45_sp * min(1.0_sp, sim%grid%dye(i, j))
          out_field(i, j_disp) = max(0.0_sp, min(1.0_sp, max(v_glow, d_glow) + 0.18_sp * v_glow))
        end if
      end do
    end do
    deallocate(omg)
  end subroutine karman_display_field

  !> Maximum velocity magnitude on any solid face (exact 0.0 oracle).
  pure function karman_solid_face_max_vel(sim) result(vmax)
    type(karman_sim_t), intent(in) :: sim
    real(sp) :: vmax
    integer :: i, j, nx, ny

    nx = sim%grid%nx; ny = sim%grid%ny
    vmax = 0.0_sp
    do j = 1, ny
      do i = 1, nx - 1
        if (sim%grid%mask(i, j) == 0 .or. sim%grid%mask(i + 1, j) == 0) then
          vmax = max(vmax, abs(sim%grid%u(i, j)))
        end if
      end do
    end do
    do j = 1, ny - 1
      do i = 1, nx
        if (sim%grid%mask(i, j) == 0 .or. sim%grid%mask(i, j + 1) == 0) then
          vmax = max(vmax, abs(sim%grid%v(i, j)))
        end if
      end do
    end do
  end function karman_solid_face_max_vel

  !> Sample cell-centred vertical velocity v at integer cell (ip, jp).
  pure function karman_probe_v(sim, ip, jp) result(vp)
    type(karman_sim_t), intent(in) :: sim
    integer, intent(in) :: ip, jp
    real(dp) :: vp
    integer :: ic, jc
    ic = max(1, min(sim%grid%nx, ip))
    jc = max(1, min(sim%grid%ny, jp))
    vp = 0.5_dp * real(sim%grid%v(ic, jc - 1) + sim%grid%v(ic, jc), dp)
  end function karman_probe_v

  pure function karman_checksum(sim) result(h)
    type(karman_sim_t), intent(in) :: sim
    integer(i64) :: h
    h = bit_checksum_sp(sim%grid%u)
    h = bit_checksum_sp(sim%grid%v, h)
    h = bit_checksum_sp(sim%grid%dye, h)
  end function karman_checksum

end module swirltran_karman
