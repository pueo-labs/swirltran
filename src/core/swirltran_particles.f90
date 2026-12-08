!> Wave 19 pure-Fortran RK2 Lagrangian tracer/drifter particle advector and
!> luminous phosphor streak overlay for MAC velocity grids and QG streamfunctions.
!>
!> Terminal-free standard Fortran 2018 core module (zero external dependencies).
module swirltran_particles
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform64
  implicit none
  private

  public :: particle_cloud_t
  public :: particles_init, particles_destroy
  public :: particles_step_mac, particles_step_psi, particles_splat

  type :: particle_cloud_t
    integer :: n = 0
    integer :: nx = 0
    integer :: ny = 0
    real(dp), allocatable :: x(:)      ! cell-index coordinate in [1, nx]
    real(dp), allocatable :: y(:)      ! cell-index coordinate in [1, ny]
    real(dp), allocatable :: x_prev(:) ! previous position for phosphor streak tail
    real(dp), allocatable :: y_prev(:)
    real(dp), allocatable :: uc(:, :)  ! preallocated cell-centered velocity scratch
    real(dp), allocatable :: vc(:, :)
    integer, allocatable :: age(:)
    integer :: max_age = 160
    type(rng_t) :: rng
  end type particle_cloud_t

contains

  !> Seed N deterministic Lagrangian drifters across [1, nx] x [1, ny].
  subroutine particles_init(pc, n_part, nx, ny, seed, max_age)
    type(particle_cloud_t), intent(out) :: pc
    integer, intent(in) :: n_part, nx, ny
    integer(i64), intent(in) :: seed
    integer, intent(in), optional :: max_age
    integer :: k
    real(dp) :: rx, ry

    pc%n = max(1, min(4096, n_part))
    pc%nx = max(4, nx)
    pc%ny = max(4, ny)
    pc%max_age = 160
    if (present(max_age)) pc%max_age = max(0, max_age)
    call rng_seed(pc%rng, seed)

    allocate(pc%x(pc%n), pc%y(pc%n), pc%x_prev(pc%n), pc%y_prev(pc%n), pc%age(pc%n))
    allocate(pc%uc(pc%nx, pc%ny), pc%vc(pc%nx, pc%ny))
    pc%uc = 0.0_dp; pc%vc = 0.0_dp
    do k = 1, pc%n
      call rng_uniform64(pc%rng, rx)
      call rng_uniform64(pc%rng, ry)
      pc%x(k) = 1.5_dp + rx * real(pc%nx - 2, dp)
      pc%y(k) = 1.5_dp + ry * real(pc%ny - 2, dp)
      pc%x_prev(k) = pc%x(k)
      pc%y_prev(k) = pc%y(k)
      pc%age(k) = mod(k * 7, max(1, pc%max_age))
    end do
  end subroutine particles_init

  subroutine particles_destroy(pc)
    type(particle_cloud_t), intent(inout) :: pc
    if (allocated(pc%x)) deallocate(pc%x)
    if (allocated(pc%y)) deallocate(pc%y)
    if (allocated(pc%x_prev)) deallocate(pc%x_prev)
    if (allocated(pc%y_prev)) deallocate(pc%y_prev)
    if (allocated(pc%uc)) deallocate(pc%uc)
    if (allocated(pc%vc)) deallocate(pc%vc)
    if (allocated(pc%age)) deallocate(pc%age)
    pc%n = 0
  end subroutine particles_destroy

  !> Bilinearly sample cell-centered velocity (uc, vc) at continuous cell coords (px, py).
  pure subroutine sample_vel_dp(uc, vc, nx, ny, px, py, periodic, u_out, v_out)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: uc(nx, ny), vc(nx, ny), px, py
    logical, intent(in) :: periodic
    real(dp), intent(out) :: u_out, v_out
    real(dp) :: cx, cy, fx, fy
    integer :: i0, i1, j0, j1

    if (periodic) then
      cx = 1.0_dp + modulo(px - 1.0_dp, real(nx, dp))
      cy = 1.0_dp + modulo(py - 1.0_dp, real(ny, dp))
      i0 = max(1, min(nx, int(floor(cx))))
      j0 = max(1, min(ny, int(floor(cy))))
      i1 = merge(1, i0 + 1, i0 == nx)
      j1 = merge(1, j0 + 1, j0 == ny)
    else
      cx = max(1.0_dp, min(real(nx, dp) - 1.0e-9_dp, px))
      cy = max(1.0_dp, min(real(ny, dp) - 1.0e-9_dp, py))
      i0 = max(1, min(nx - 1, int(floor(cx))))
      j0 = max(1, min(ny - 1, int(floor(cy))))
      i1 = i0 + 1
      j1 = j0 + 1
    end if
    fx = max(0.0_dp, min(1.0_dp, cx - real(i0, dp)))
    fy = max(0.0_dp, min(1.0_dp, cy - real(j0, dp)))

    u_out = (1.0_dp - fx) * (1.0_dp - fy) * uc(i0, j0) + &
            fx * (1.0_dp - fy) * uc(i1, j0) + &
            (1.0_dp - fx) * fy * uc(i0, j1) + &
            fx * fy * uc(i1, j1)
    v_out = (1.0_dp - fx) * (1.0_dp - fy) * vc(i0, j0) + &
            fx * (1.0_dp - fy) * vc(i1, j0) + &
            (1.0_dp - fx) * fy * vc(i0, j1) + &
            fx * fy * vc(i1, j1)
  end subroutine sample_vel_dp

  !> Advance particles by one RK2 midpoint step on a cell-centered velocity field.
  subroutine advect_cloud_rk2(pc, uc, vc, nx, ny, h, dt, periodic, respawn)
    type(particle_cloud_t), intent(inout) :: pc
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: uc(nx, ny), vc(nx, ny), h, dt
    logical, intent(in) :: periodic, respawn
    integer :: k
    real(dp) :: inv_h, u1, v1, xm, ym, u2, v2, xn, yn, rx, ry

    inv_h = 1.0_dp / max(1.0e-12_dp, h)
    do k = 1, pc%n
      pc%x_prev(k) = pc%x(k)
      pc%y_prev(k) = pc%y(k)

      call sample_vel_dp(uc, vc, nx, ny, pc%x(k), pc%y(k), periodic, u1, v1)
      xm = pc%x(k) + 0.5_dp * dt * u1 * inv_h
      ym = pc%y(k) + 0.5_dp * dt * v1 * inv_h
      call sample_vel_dp(uc, vc, nx, ny, xm, ym, periodic, u2, v2)
      xn = pc%x(k) + dt * u2 * inv_h
      yn = pc%y(k) + dt * v2 * inv_h

      if (periodic) then
        xn = 1.0_dp + modulo(xn - 1.0_dp, real(nx, dp))
        yn = 1.0_dp + modulo(yn - 1.0_dp, real(ny, dp))
      else
        xn = max(1.1_dp, min(real(nx, dp) - 0.1_dp, xn))
        yn = max(1.1_dp, min(real(ny, dp) - 0.1_dp, yn))
      end if

      pc%x(k) = xn
      pc%y(k) = yn
      pc%age(k) = pc%age(k) + 1

      if (respawn .and. pc%max_age > 0 .and. pc%age(k) > pc%max_age) then
        call rng_uniform64(pc%rng, rx)
        call rng_uniform64(pc%rng, ry)
        pc%x(k) = 1.5_dp + rx * real(nx - 2, dp)
        pc%y(k) = 1.5_dp + ry * real(ny - 2, dp)
        pc%x_prev(k) = pc%x(k)
        pc%y_prev(k) = pc%y(k)
        pc%age(k) = 0
      end if
    end do
  end subroutine advect_cloud_rk2

  !> Advance Lagrangian tracers on a staggered real32 MAC grid u(0:nx,ny), v(nx,0:ny).
  subroutine particles_step_mac(pc, u, v, nx, ny, h, dt, periodic, respawn)
    type(particle_cloud_t), intent(inout) :: pc
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: u(0:nx, ny), v(nx, 0:ny), h, dt
    logical, intent(in) :: periodic
    logical, intent(in), optional :: respawn
    integer :: i, j
    logical :: do_resp

    if (nx /= pc%nx .or. ny /= pc%ny) return
    do_resp = .true.
    if (present(respawn)) do_resp = respawn
    do concurrent (j = 1:ny, i = 1:nx)
      pc%uc(i, j) = 0.5_dp * real(u(i - 1, j) + u(i, j), dp)
      pc%vc(i, j) = 0.5_dp * real(v(i, j - 1) + v(i, j), dp)
    end do
    call advect_cloud_rk2(pc, pc%uc, pc%vc, nx, ny, real(h, dp), real(dt, dp), periodic, do_resp)
  end subroutine particles_step_mac

  !> Advance Lagrangian tracers on a real64 streamfunction psi(nx, ny)
  !> where u = -dpsi/dy and v = +dpsi/dx (Dirichlet or periodic).
  subroutine particles_step_psi(pc, psi, nx, ny, h, dt, periodic, respawn)
    type(particle_cloud_t), intent(inout) :: pc
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: psi(nx, ny), h, dt
    logical, intent(in) :: periodic
    logical, intent(in), optional :: respawn
    real(dp) :: inv2h, pmx, ppx, pmy, ppy
    integer :: i, j, im, ip, jm, jp
    logical :: do_resp

    if (nx /= pc%nx .or. ny /= pc%ny) return
    do_resp = .true.
    if (present(respawn)) do_resp = respawn
    inv2h = 0.5_dp / max(1.0e-12_dp, h)
    do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, pmx, ppx, pmy, ppy)
      if (periodic) then
        im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
        jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
        pmx = psi(im, j); ppx = psi(ip, j)
        pmy = psi(i, jm); ppy = psi(i, jp)
      else
        if (i > 1) then; pmx = psi(i - 1, j); else; pmx = 0.0_dp; end if
        if (i < nx) then; ppx = psi(i + 1, j); else; ppx = 0.0_dp; end if
        if (j > 1) then; pmy = psi(i, j - 1); else; pmy = 0.0_dp; end if
        if (j < ny) then; ppy = psi(i, j + 1); else; ppy = 0.0_dp; end if
      end if
      pc%uc(i, j) = -(ppy - pmy) * inv2h
      pc%vc(i, j) =  (ppx - pmx) * inv2h
    end do
    call advect_cloud_rk2(pc, pc%uc, pc%vc, nx, ny, h, dt, periodic, do_resp)
  end subroutine particles_step_psi

  !> Splat glowing fluorescent phosphor drifter sparks and short velocity streaks
  !> onto a [0,1] display buffer (flip_y=.true. converts south-to-north to top-down).
  pure subroutine particles_splat(pc, disp, nx, ny, flip_y, gain)
    type(particle_cloud_t), intent(in) :: pc
    integer, intent(in) :: nx, ny
    real(sp), intent(inout) :: disp(nx, ny)
    logical, intent(in) :: flip_y
    real(sp), intent(in), optional :: gain
    real(sp) :: g_val, sx, sy, dx, dy
    integer :: k, ix, iy, iy_d, s

    g_val = 0.42_sp
    if (present(gain)) g_val = max(0.05_sp, min(1.0_sp, gain))

    do k = 1, pc%n
      dx = real(pc%x(k) - pc%x_prev(k), sp)
      dy = real(pc%y(k) - pc%y_prev(k), sp)
      ! Skip periodic wrap-around streaks across the whole domain.
      if (abs(dx) > 0.25_sp * real(nx, sp) .or. abs(dy) > 0.25_sp * real(ny, sp)) then
        dx = 0.0_sp; dy = 0.0_sp
      end if
      do s = 0, 2
        sx = real(pc%x(k), sp) - 0.45_sp * real(s, sp) * dx
        sy = real(pc%y(k), sp) - 0.45_sp * real(s, sp) * dy
        ix = max(1, min(nx, nint(sx)))
        iy = max(1, min(ny, nint(sy)))
        iy_d = merge(ny - iy + 1, iy, flip_y)
        disp(ix, iy_d) = min(1.0_sp, max(disp(ix, iy_d), &
             disp(ix, iy_d) + g_val * (1.0_sp - 0.30_sp * real(s, sp))))
      end do
    end do
  end subroutine particles_splat

end module swirltran_particles
