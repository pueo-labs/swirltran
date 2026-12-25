!> Wave 92: 2D Gray-Scott Reaction-Diffusion Morphogenesis (Pearson 1993) in
!> 100% pure standard Fortran 2018.
!>
!> Solves the coupled periodic reaction-diffusion PDE:
!>   du/dt = D_u * lap(u) - u * v^2 + F * (1 - u)
!>   dv/dt = D_v * lap(v) + u * v^2 - (F + k) * v
!> using a 9-point isotropic Mehrstellen Laplacian and slowly breathing (F, k)
!> trajectories across branching coral, labyrinth, and soliton regimes, rendered
!> with 2.5D normal-mapped glossy bioluminescent coral shading.
module swirltran_grayscott
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform64
  use swirltran_palette, only: DISPLAY_CRT, DISPLAY_LCD, DISPLAY_VECTOR
  implicit none
  private

  public :: gs_sim_t, gs_init, gs_destroy, gs_step, gs_pulse, gs_stir
  public :: gs_display_field, gs_render_rgb

  type :: gs_sim_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: step_count = 0
    real(sp) :: du = 0.16_sp
    real(sp) :: dv = 0.08_sp
    real(sp) :: feed = 0.0545_sp
    real(sp) :: kill = 0.0620_sp
    real(sp) :: sim_time = 0.0_sp
    real(sp), allocatable :: u(:, :), v(:, :), u_next(:, :), v_next(:, :)
    type(rng_t) :: rng
  end type gs_sim_t

contains

  subroutine gs_init(sim, nx, ny, seed, st)
    type(gs_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny
    integer(i64), intent(in) :: seed
    type(status_t), intent(out) :: st
    integer :: i, j, k, cx, cy, rad, di, dj, ii, jj
    real(dp) :: r1, r2, r3, n_val

    st = status_ok()
    if (nx < 16 .or. ny < 16 .or. nx > 1024 .or. ny > 1024) then
      st = status_fail(STAT_INVALID_ARG, 'gs_init: nx, ny must be in 16..1024')
      return
    end if
    sim%nx = nx
    sim%ny = ny
    sim%step_count = 0
    sim%sim_time = 0.0_sp
    sim%du = 0.20_sp
    sim%dv = 0.10_sp
    sim%feed = 0.0370_sp
    sim%kill = 0.0600_sp
    allocate(sim%u(nx, ny), sim%v(nx, ny), sim%u_next(nx, ny), sim%v_next(nx, ny))
    sim%u = 1.0_sp
    sim%v = 0.0_sp
    call rng_seed(sim%rng, ieor(seed, int(z'51F09A23', i64)))

    ! Seed rich organic coral nucleation clusters across the entire canvas.
    do k = 1, 42
      call rng_uniform64(sim%rng, r1)
      call rng_uniform64(sim%rng, r2)
      call rng_uniform64(sim%rng, r3)
      cx = 1 + int(r1 * real(nx - 1, dp))
      cy = 1 + int(r2 * real(ny - 1, dp))
      rad = max(2, min(7, 2 + int(r3 * 4.5_dp)))
      do dj = -rad, rad
        jj = modulo(cy + dj - 1, ny) + 1
        do di = -rad, rad
          if (di * di + dj * dj <= rad * rad) then
            ii = modulo(cx + di - 1, nx) + 1
            call rng_uniform64(sim%rng, n_val)
            sim%u(ii, jj) = 0.50_sp + 0.04_sp * real(n_val - 0.5_dp, sp)
            sim%v(ii, jj) = 0.25_sp + 0.04_sp * real(n_val - 0.5_dp, sp)
          end if
        end do
      end do
    end do
    do j = 1, ny
      do i = 1, nx
        sim%u(i, j) = max(0.0_sp, min(1.0_sp, sim%u(i, j)))
        sim%v(i, j) = max(0.0_sp, min(1.0_sp, sim%v(i, j)))
      end do
    end do
  end subroutine gs_init

  pure subroutine gs_destroy(sim)
    type(gs_sim_t), intent(inout) :: sim
    if (allocated(sim%u)) deallocate(sim%u)
    if (allocated(sim%v)) deallocate(sim%v)
    if (allocated(sim%u_next)) deallocate(sim%u_next)
    if (allocated(sim%v_next)) deallocate(sim%v_next)
    sim%nx = 0; sim%ny = 0
  end subroutine gs_destroy

  !> Advance nsub explicit reaction-diffusion steps with gentle Pearson (F, k) drift.
  subroutine gs_step(sim, nsub)
    type(gs_sim_t), intent(inout) :: sim
    integer, intent(in), optional :: nsub
    integer :: s, ns, nx, ny, i, j, im, ip, jm, jp
    real(sp) :: f_now, k_now, du, dv, uv, vv, lap_u, lap_v, uvv, phase
    real(sp), allocatable :: tmp(:, :)

    if (sim%nx < 4 .or. sim%ny < 4) return
    ns = 8
    if (present(nsub)) ns = max(1, min(64, nsub))
    nx = sim%nx; ny = sim%ny
    du = sim%du; dv = sim%dv

    do s = 1, ns
      sim%step_count = sim%step_count + 1
      sim%sim_time = sim%sim_time + 1.0_sp
      phase = sim%sim_time * 0.00055_sp
      ! Smoothly breathe between branching coral (0.044, 0.0605) and lush labyrinths (0.034, 0.059).
      f_now = 0.0390_sp + 0.0055_sp * cos(phase)
      k_now = 0.0598_sp + 0.0008_sp * sin(phase * 0.7_sp)
      sim%feed = f_now
      sim%kill = k_now

      do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, uv, vv, lap_u, lap_v, uvv)
        im = merge(nx, i - 1, i == 1)
        ip = merge(1,  i + 1, i == nx)
        jm = merge(ny, j - 1, j == 1)
        jp = merge(1,  j + 1, j == ny)
        uv = sim%u(i, j)
        vv = sim%v(i, j)
        lap_u = 0.20_sp * (sim%u(im, j) + sim%u(ip, j) + sim%u(i, jm) + sim%u(i, jp)) + &
                0.05_sp * (sim%u(im, jm) + sim%u(ip, jm) + sim%u(im, jp) + sim%u(ip, jp)) - uv
        lap_v = 0.20_sp * (sim%v(im, j) + sim%v(ip, j) + sim%v(i, jm) + sim%v(i, jp)) + &
                0.05_sp * (sim%v(im, jm) + sim%v(ip, jm) + sim%v(im, jp) + sim%v(ip, jp)) - vv
        uvv = uv * vv * vv
        sim%u_next(i, j) = max(0.0_sp, min(1.0_sp, uv + (du * lap_u - uvv + f_now * (1.0_sp - uv))))
        sim%v_next(i, j) = max(0.0_sp, min(1.0_sp, vv + (dv * lap_v + uvv - (f_now + k_now) * vv)))
      end do
      call move_alloc(sim%u, tmp); call move_alloc(sim%u_next, sim%u); call move_alloc(tmp, sim%u_next)
      call move_alloc(sim%v, tmp); call move_alloc(sim%v_next, sim%v); call move_alloc(tmp, sim%v_next)
    end do
  end subroutine gs_step

  !> Seed a fresh living coral bud at a pseudo-random location.
  subroutine gs_pulse(sim)
    type(gs_sim_t), intent(inout) :: sim
    real(dp) :: r1, r2
    call rng_uniform64(sim%rng, r1)
    call rng_uniform64(sim%rng, r2)
    call gs_stir(sim, real(r1, sp), real(r2, sp), 1.0_sp)
  end subroutine gs_pulse

  !> Paint catalyst V at normalized coordinates (gx, gy) in [0, 1].
  pure subroutine gs_stir(sim, gx, gy, strength)
    type(gs_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, strength
    integer :: cx, cy, rad, di, dj, ii, jj

    if (sim%nx < 4 .or. sim%ny < 4) return
    cx = max(1, min(sim%nx, 1 + nint(max(0.0_sp, min(1.0_sp, gx)) * real(sim%nx - 1, sp))))
    cy = max(1, min(sim%ny, 1 + nint(max(0.0_sp, min(1.0_sp, gy)) * real(sim%ny - 1, sp))))
    rad = max(3, min(8, sim%ny / 16))
    do dj = -rad, rad
      jj = modulo(cy + dj - 1, sim%ny) + 1
      do di = -rad, rad
        if (di * di + dj * dj <= rad * rad) then
          ii = modulo(cx + di - 1, sim%nx) + 1
          if (strength >= 0.0_sp) then
            sim%u(ii, jj) = 0.48_sp
            sim%v(ii, jj) = 0.28_sp
          else
            sim%u(ii, jj) = 1.0_sp
            sim%v(ii, jj) = 0.0_sp
          end if
        end if
      end do
    end do
  end subroutine gs_stir

  pure subroutine gs_display_field(sim, disp)
    type(gs_sim_t), intent(in) :: sim
    real(sp), intent(out) :: disp(sim%nx, sim%ny)
    integer :: i, j

    do concurrent (j = 1:sim%ny, i = 1:sim%nx)
      disp(i, j) = max(0.0_sp, min(1.0_sp, sim%v(i, j) * 2.6_sp))
    end do
  end subroutine gs_display_field

  !> Render 2.5D normal-mapped glossy bioluminescent coral at arbitrary HD (w_px, h_px).
  pure subroutine gs_render_rgb(sim, disp_prof, rgb, w_px, h_px)
    type(gs_sim_t), intent(in) :: sim
    integer, intent(in) :: disp_prof, w_px, h_px
    integer, intent(out) :: rgb(3, w_px, h_px)
    integer :: nx, ny, px, py, i0, i1, j0, j1, i, j, im, ip, jm, jp
    real(sp), allocatable :: gx_v(:, :), gy_v(:, :)
    real(sp) :: gx, gy, fx, fy, w00, w10, w01, w11
    real(sp) :: vc, dx, dy, inv_n, nx_v, ny_v, nz_v
    real(sp) :: ndl, spec, rim, h_val, t_hue, cr, cg, cb, scan_m

    nx = sim%nx; ny = sim%ny
    t_hue = 0.5_sp + 0.5_sp * sin(sim%sim_time * 0.0012_sp)

    ! Precompute smooth cell-centered gradients so bilinearly interpolated normals are C0-smooth.
    allocate(gx_v(nx, ny), gy_v(nx, ny))
    do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp)
      im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
      jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
      gx_v(i, j) = 0.5_sp * (sim%v(ip, j) - sim%v(im, j))
      gy_v(i, j) = 0.5_sp * (sim%v(i, jp) - sim%v(i, jm))
    end do

    do concurrent (py = 1:h_px, px = 1:w_px) &
         local(gx, gy, i0, i1, j0, j1, fx, fy, w00, w10, w01, w11, &
               vc, dx, dy, inv_n, nx_v, ny_v, nz_v, ndl, spec, rim, &
               h_val, cr, cg, cb, scan_m)
      gx = (real(px, sp) - 0.5_sp) * real(nx, sp) / real(max(1, w_px), sp) + 0.5_sp
      gy = (real(py, sp) - 0.5_sp) * real(ny, sp) / real(max(1, h_px), sp) + 0.5_sp
      i0 = modulo(floor(gx) - 1, nx) + 1; i1 = merge(1, i0 + 1, i0 == nx)
      j0 = modulo(floor(gy) - 1, ny) + 1; j1 = merge(1, j0 + 1, j0 == ny)
      fx = gx - real(floor(gx), sp); fy = gy - real(floor(gy), sp)
      w00 = (1.0_sp - fx) * (1.0_sp - fy); w10 = fx * (1.0_sp - fy)
      w01 = (1.0_sp - fx) * fy;            w11 = fx * fy

      vc = w00 * sim%v(i0, j0) + w10 * sim%v(i1, j0) + w01 * sim%v(i0, j1) + w11 * sim%v(i1, j1)
      dx = (w00 * gx_v(i0, j0) + w10 * gx_v(i1, j0) + w01 * gx_v(i0, j1) + w11 * gx_v(i1, j1)) * 18.0_sp
      dy = (w00 * gy_v(i0, j0) + w10 * gy_v(i1, j0) + w01 * gy_v(i0, j1) + w11 * gy_v(i1, j1)) * 18.0_sp
      inv_n = 1.0_sp / sqrt(dx * dx + dy * dy + 1.0_sp)
      nx_v = -dx * inv_n; ny_v = -dy * inv_n; nz_v = inv_n

      ! Key light from upper-left + crisp Blinn-Phong glossy specular + bioluminescent rim.
      ndl = max(0.0_sp, -0.52_sp * nx_v - 0.48_sp * ny_v + 0.70_sp * nz_v)
      spec = max(0.0_sp, -0.32_sp * nx_v - 0.30_sp * ny_v + 0.90_sp * nz_v) ** 28
      rim = (1.0_sp - nz_v) * (1.0_sp - nz_v)
      h_val = max(0.0_sp, min(1.0_sp, (vc - 0.08_sp) * 3.1_sp))

      if (h_val < 0.04_sp) then
        ! Deep obsidian-indigo seafloor background.
        cr = 3.0_sp + 6.0_sp * h_val
        cg = 6.0_sp + 14.0_sp * h_val
        cb = 14.0_sp + 26.0_sp * h_val
      else
        ! Slowly breathing bioluminescent reef palette: teal-cyan-emerald <-> violet-rose-gold.
        cr = (12.0_sp + 115.0_sp * t_hue) * h_val + (125.0_sp - 45.0_sp * t_hue) * h_val * h_val
        cg = (170.0_sp - 70.0_sp * t_hue) * h_val + (85.0_sp + 60.0_sp * t_hue) * h_val * h_val
        cb = (205.0_sp + 35.0_sp * t_hue) * h_val + (50.0_sp - 20.0_sp * t_hue) * h_val * h_val
        cr = cr * (0.28_sp + 0.92_sp * ndl) + 195.0_sp * spec * h_val + (70.0_sp + 90.0_sp * t_hue) * rim * h_val
        cg = cg * (0.28_sp + 0.92_sp * ndl) + 215.0_sp * spec * h_val + (185.0_sp - 45.0_sp * t_hue) * rim * h_val
        cb = cb * (0.28_sp + 0.92_sp * ndl) + 235.0_sp * spec * h_val + 220.0_sp * rim * h_val
      end if

      scan_m = 1.0_sp
      if (disp_prof == DISPLAY_CRT .and. mod(py, 2) == 0) scan_m = 0.88_sp
      if (disp_prof == DISPLAY_VECTOR) scan_m = 1.12_sp
      if (disp_prof == DISPLAY_LCD) then
        cr = cr + 6.0_sp; cg = cg + 8.0_sp; cb = cb + 10.0_sp
      end if
      rgb(1, px, py) = max(0, min(255, nint(cr * scan_m)))
      rgb(2, px, py) = max(0, min(255, nint(cg * scan_m)))
      rgb(3, px, py) = max(0, min(255, nint(cb * scan_m)))
    end do
    deallocate(gx_v, gy_v)
  end subroutine gs_render_rgb

end module swirltran_grayscott
