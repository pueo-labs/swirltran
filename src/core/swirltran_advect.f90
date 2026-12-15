!> Semi-Lagrangian and clamped MacCormack advection on a MAC grid (Kernel K5).
!>
!> Implements midpoint (RK2) backtrace with bilinear interpolation (baseline)
!> and limited MacCormack correction (Selle et al., J. Sci. Comput. 35, 2008):
!>   q_hat = SL(q, +dt);  q_back = SL(q_hat, -dt)
!>   q_new = clamp(q_hat + 0.5*(q - q_back), min_stencil(q), max_stencil(q))
!>
!> Supports both closed walls (BC_WALL) and doubly periodic (BC_PERIODIC).
!> See docs/math/advection.md.
module swirltran_advect
  use swirltran_kinds, only: sp
  use swirltran_grid, only: BC_WALL, BC_PERIODIC, apply_velocity_bc
  implicit none
  private

  public :: ADV_BILINEAR, ADV_MACCORMACK
  public :: sample_u, sample_v, sample_scalar_bounds
  public :: advect_scalar, advect_velocity

  integer, parameter :: ADV_BILINEAR   = 1
  integer, parameter :: ADV_MACCORMACK = 2

contains

  !> Bilinear sample of MAC x-velocity u(0:nx, 1:ny) at physical (x, y).
  !> u(i, j) sits at (i*h, (j - 0.5)*h).
  pure function sample_u(u, nx, ny, h, x, y, bc) result(val)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: u(0:nx, 1:ny), h, x, y
    real(sp) :: val
    real(sp) :: gx, gy, fx, fy
    integer :: i0, i1, j0, j1

    if (bc == BC_PERIODIC) then
      gx = modulo(x / h, real(nx, sp))
      i0 = min(nx - 1, max(0, int(gx)))
      i1 = i0 + 1
      fx = gx - real(i0, sp)

      gy = modulo(y / h - 0.5_sp, real(ny, sp))
      j0 = min(ny, max(1, int(gy) + 1))
      j1 = merge(1, j0 + 1, j0 == ny)
      fy = gy - real(j0 - 1, sp)
    else
      gx = min(max(x / h, 0.0_sp), real(nx, sp))
      i0 = min(nx - 1, max(0, int(gx)))
      i1 = i0 + 1
      fx = gx - real(i0, sp)

      gy = min(max(y / h + 0.5_sp, 1.0_sp), real(ny, sp))
      j0 = min(ny - 1, max(1, int(gy)))
      j1 = j0 + 1
      fy = gy - real(j0, sp)
    end if

    val = (1.0_sp - fx) * (1.0_sp - fy) * u(i0, j0) + &
          fx            * (1.0_sp - fy) * u(i1, j0) + &
          (1.0_sp - fx) * fy            * u(i0, j1) + &
          fx            * fy            * u(i1, j1)
  end function sample_u

  !> Bilinear sample of MAC y-velocity v(1:nx, 0:ny) at physical (x, y).
  !> v(i, j) sits at ((i - 0.5)*h, j*h).
  pure function sample_v(v, nx, ny, h, x, y, bc) result(val)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: v(1:nx, 0:ny), h, x, y
    real(sp) :: val
    real(sp) :: gx, gy, fx, fy
    integer :: i0, i1, j0, j1

    if (bc == BC_PERIODIC) then
      gx = modulo(x / h - 0.5_sp, real(nx, sp))
      i0 = min(nx, max(1, int(gx) + 1))
      i1 = merge(1, i0 + 1, i0 == nx)
      fx = gx - real(i0 - 1, sp)

      gy = modulo(y / h, real(ny, sp))
      j0 = min(ny - 1, max(0, int(gy)))
      j1 = j0 + 1
      fy = gy - real(j0, sp)
    else
      gx = min(max(x / h + 0.5_sp, 1.0_sp), real(nx, sp))
      i0 = min(nx - 1, max(1, int(gx)))
      i1 = i0 + 1
      fx = gx - real(i0, sp)

      gy = min(max(y / h, 0.0_sp), real(ny, sp))
      j0 = min(ny - 1, max(0, int(gy)))
      j1 = j0 + 1
      fy = gy - real(j0, sp)
    end if

    val = (1.0_sp - fx) * (1.0_sp - fy) * v(i0, j0) + &
          fx            * (1.0_sp - fy) * v(i1, j0) + &
          (1.0_sp - fx) * fy            * v(i0, j1) + &
          fx            * fy            * v(i1, j1)
  end function sample_v

  !> Bilinear sample of cell-centred scalar q(1:nx, 1:ny) plus 4-corner min/max.
  pure subroutine sample_scalar_bounds(q, nx, ny, h, x, y, bc, val, qlo, qhi)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: q(1:nx, 1:ny), h, x, y
    real(sp), intent(out) :: val, qlo, qhi
    real(sp) :: gx, gy, fx, fy, a, b, c, d
    integer :: i0, i1, j0, j1

    if (bc == BC_PERIODIC) then
      gx = modulo(x / h - 0.5_sp, real(nx, sp))
      i0 = min(nx, max(1, int(gx) + 1))
      i1 = merge(1, i0 + 1, i0 == nx)
      fx = gx - real(i0 - 1, sp)

      gy = modulo(y / h - 0.5_sp, real(ny, sp))
      j0 = min(ny, max(1, int(gy) + 1))
      j1 = merge(1, j0 + 1, j0 == ny)
      fy = gy - real(j0 - 1, sp)
    else
      gx = min(max(x / h + 0.5_sp, 1.0_sp), real(nx, sp))
      i0 = min(nx - 1, max(1, int(gx)))
      i1 = i0 + 1
      fx = gx - real(i0, sp)

      gy = min(max(y / h + 0.5_sp, 1.0_sp), real(ny, sp))
      j0 = min(ny - 1, max(1, int(gy)))
      j1 = j0 + 1
      fy = gy - real(j0, sp)
    end if

    a = q(i0, j0); b = q(i1, j0); c = q(i0, j1); d = q(i1, j1)
    val = (1.0_sp - fx) * (1.0_sp - fy) * a + &
          fx            * (1.0_sp - fy) * b + &
          (1.0_sp - fx) * fy            * c + &
          fx            * fy            * d
    qlo = min(min(a, b), min(c, d))
    qhi = max(max(a, b), max(c, d))
  end subroutine sample_scalar_bounds

  pure subroutine sample_u_bounds(u, nx, ny, h, x, y, bc, val, qlo, qhi)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: u(0:nx, 1:ny), h, x, y
    real(sp), intent(out) :: val, qlo, qhi
    real(sp) :: gx, gy, fx, fy, a, b, c, d
    integer :: i0, i1, j0, j1

    if (bc == BC_PERIODIC) then
      gx = modulo(x / h, real(nx, sp))
      i0 = min(nx - 1, max(0, int(gx)))
      i1 = i0 + 1
      fx = gx - real(i0, sp)

      gy = modulo(y / h - 0.5_sp, real(ny, sp))
      j0 = min(ny, max(1, int(gy) + 1))
      j1 = merge(1, j0 + 1, j0 == ny)
      fy = gy - real(j0 - 1, sp)
    else
      gx = min(max(x / h, 0.0_sp), real(nx, sp))
      i0 = min(nx - 1, max(0, int(gx)))
      i1 = i0 + 1
      fx = gx - real(i0, sp)

      gy = min(max(y / h + 0.5_sp, 1.0_sp), real(ny, sp))
      j0 = min(ny - 1, max(1, int(gy)))
      j1 = j0 + 1
      fy = gy - real(j0, sp)
    end if

    a = u(i0, j0); b = u(i1, j0); c = u(i0, j1); d = u(i1, j1)
    val = (1.0_sp - fx) * (1.0_sp - fy) * a + &
          fx            * (1.0_sp - fy) * b + &
          (1.0_sp - fx) * fy            * c + &
          fx            * fy            * d
    qlo = min(min(a, b), min(c, d))
    qhi = max(max(a, b), max(c, d))
  end subroutine sample_u_bounds

  pure subroutine sample_v_bounds(v, nx, ny, h, x, y, bc, val, qlo, qhi)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: v(1:nx, 0:ny), h, x, y
    real(sp), intent(out) :: val, qlo, qhi
    real(sp) :: gx, gy, fx, fy, a, b, c, d
    integer :: i0, i1, j0, j1

    if (bc == BC_PERIODIC) then
      gx = modulo(x / h - 0.5_sp, real(nx, sp))
      i0 = min(nx, max(1, int(gx) + 1))
      i1 = merge(1, i0 + 1, i0 == nx)
      fx = gx - real(i0 - 1, sp)

      gy = modulo(y / h, real(ny, sp))
      j0 = min(ny - 1, max(0, int(gy)))
      j1 = j0 + 1
      fy = gy - real(j0, sp)
    else
      gx = min(max(x / h + 0.5_sp, 1.0_sp), real(nx, sp))
      i0 = min(nx - 1, max(1, int(gx)))
      i1 = i0 + 1
      fx = gx - real(i0, sp)

      gy = min(max(y / h, 0.0_sp), real(ny, sp))
      j0 = min(ny - 1, max(0, int(gy)))
      j1 = j0 + 1
      fy = gy - real(j0, sp)
    end if

    a = v(i0, j0); b = v(i1, j0); c = v(i0, j1); d = v(i1, j1)
    val = (1.0_sp - fx) * (1.0_sp - fy) * a + &
          fx            * (1.0_sp - fy) * b + &
          (1.0_sp - fx) * fy            * c + &
          fx            * fy            * d
    qlo = min(min(a, b), min(c, d))
    qhi = max(max(a, b), max(c, d))
  end subroutine sample_v_bounds

  !> One midpoint semi-Lagrangian pass on cell-centred scalar q.
  pure subroutine sl_scalar_pass(q_in, u, v, nx, ny, h, dt, bc, q_out, q_lo, q_hi)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: q_in(1:nx, 1:ny), u(0:nx, 1:ny), v(1:nx, 0:ny), h, dt
    real(sp), intent(out) :: q_out(1:nx, 1:ny), q_lo(1:nx, 1:ny), q_hi(1:nx, 1:ny)
    real(sp) :: x, y, u0, v0, xm, ym, um, vm, xf, yf, val, lo, hi
    integer :: i, j

    do concurrent (j = 1:ny, i = 1:nx) &
         local(x, y, u0, v0, xm, ym, um, vm, xf, yf, val, lo, hi)
      x = (real(i, sp) - 0.5_sp) * h
      y = (real(j, sp) - 0.5_sp) * h
      u0 = 0.5_sp * (u(i - 1, j) + u(i, j))
      v0 = 0.5_sp * (v(i, j - 1) + v(i, j))
      xm = x - 0.5_sp * dt * u0
      ym = y - 0.5_sp * dt * v0
      um = sample_u(u, nx, ny, h, xm, ym, bc)
      vm = sample_v(v, nx, ny, h, xm, ym, bc)
      xf = x - dt * um
      yf = y - dt * vm
      call sample_scalar_bounds(q_in, nx, ny, h, xf, yf, bc, val, lo, hi)
      q_out(i, j) = val
      q_lo(i, j) = lo
      q_hi(i, j) = hi
    end do
  end subroutine sl_scalar_pass

  !> Advect cell-centred scalar q using bilinear SL or clamped MacCormack.
  !> Zero heap allocation: caller supplies preallocated workspace arrays.
  pure subroutine advect_scalar(q_in, u, v, mask, nx, ny, h, dt, bc, scheme, &
       q_out, q_hat, q_back, q_lo, q_hi)
    integer, intent(in) :: nx, ny, bc, scheme
    real(sp), intent(in) :: q_in(1:nx, 1:ny), u(0:nx, 1:ny), v(1:nx, 0:ny), h, dt
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp), intent(out) :: q_out(1:nx, 1:ny)
    real(sp), intent(inout) :: q_hat(1:nx, 1:ny), q_back(1:nx, 1:ny)
    real(sp), intent(inout) :: q_lo(1:nx, 1:ny), q_hi(1:nx, 1:ny)
    real(sp) :: corr
    integer :: i, j

    if (scheme == ADV_BILINEAR) then
      call sl_scalar_pass(q_in, u, v, nx, ny, h, dt, bc, q_out, q_lo, q_hi)
    else
      call sl_scalar_pass(q_in, u, v, nx, ny, h, dt, bc, q_hat, q_lo, q_hi)
      ! Reuse q_out temporarily for unused reverse bounds? Keep clean: call pass into q_back.
      call sl_scalar_pass_nobounds(q_hat, u, v, nx, ny, h, -dt, bc, q_back)
      do concurrent (j = 1:ny, i = 1:nx) local(corr)
        corr = q_hat(i, j) + 0.5_sp * (q_in(i, j) - q_back(i, j))
        q_out(i, j) = min(max(corr, q_lo(i, j)), q_hi(i, j))
      end do
    end if

    do concurrent (j = 1:ny, i = 1:nx)
      if (mask(i, j) == 0) q_out(i, j) = 0.0_sp
    end do
  end subroutine advect_scalar

  pure subroutine sl_scalar_pass_nobounds(q_in, u, v, nx, ny, h, dt, bc, q_out)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: q_in(1:nx, 1:ny), u(0:nx, 1:ny), v(1:nx, 0:ny), h, dt
    real(sp), intent(out) :: q_out(1:nx, 1:ny)
    real(sp) :: x, y, u0, v0, xm, ym, um, vm, xf, yf, val, lo, hi
    integer :: i, j

    do concurrent (j = 1:ny, i = 1:nx) &
         local(x, y, u0, v0, xm, ym, um, vm, xf, yf, val, lo, hi)
      x = (real(i, sp) - 0.5_sp) * h
      y = (real(j, sp) - 0.5_sp) * h
      u0 = 0.5_sp * (u(i - 1, j) + u(i, j))
      v0 = 0.5_sp * (v(i, j - 1) + v(i, j))
      xm = x - 0.5_sp * dt * u0
      ym = y - 0.5_sp * dt * v0
      um = sample_u(u, nx, ny, h, xm, ym, bc)
      vm = sample_v(v, nx, ny, h, xm, ym, bc)
      xf = x - dt * um
      yf = y - dt * vm
      call sample_scalar_bounds(q_in, nx, ny, h, xf, yf, bc, val, lo, hi)
      q_out(i, j) = val
    end do
  end subroutine sl_scalar_pass_nobounds

  !> Advect staggered MAC velocity (u, v) by itself (bilinear or clamped MacCormack).
  !> Uses caller-supplied workspaces to avoid both heap and stack allocation per step.
  pure subroutine advect_velocity(u_in, v_in, mask, nx, ny, h, dt, bc, scheme, &
       u_out, v_out, u_hat, u_lo, u_hi, v_hat, v_lo, v_hi)
    integer, intent(in) :: nx, ny, bc, scheme
    real(sp), intent(in) :: u_in(0:nx, 1:ny), v_in(1:nx, 0:ny), h, dt
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp), intent(out) :: u_out(0:nx, 1:ny), v_out(1:nx, 0:ny)
    real(sp), intent(inout) :: u_hat(0:nx, 1:ny), u_lo(0:nx, 1:ny), u_hi(0:nx, 1:ny)
    real(sp), intent(inout) :: v_hat(1:nx, 0:ny), v_lo(1:nx, 0:ny), v_hi(1:nx, 0:ny)
    real(sp) :: x, y, u0, v0, xm, ym, um, vm, xf, yf, val, lo, hi, ub, vb
    integer :: i, j, iu_hi, jv_hi

    iu_hi = merge(nx, nx - 1, bc == BC_PERIODIC)
    jv_hi = merge(ny, ny - 1, bc == BC_PERIODIC)
    u_out = 0.0_sp
    v_out = 0.0_sp

    ! Forward SL pass for u faces.
    u_hat = 0.0_sp; u_lo = 0.0_sp; u_hi = 0.0_sp
    do concurrent (j = 1:ny, i = 1:iu_hi) &
         local(x, y, u0, v0, xm, ym, um, vm, xf, yf, val, lo, hi)
      x = real(i, sp) * h
      y = (real(j, sp) - 0.5_sp) * h
      u0 = u_in(i, j)
      v0 = sample_v(v_in, nx, ny, h, x, y, bc)
      xm = x - 0.5_sp * dt * u0
      ym = y - 0.5_sp * dt * v0
      um = sample_u(u_in, nx, ny, h, xm, ym, bc)
      vm = sample_v(v_in, nx, ny, h, xm, ym, bc)
      xf = x - dt * um
      yf = y - dt * vm
      call sample_u_bounds(u_in, nx, ny, h, xf, yf, bc, val, lo, hi)
      u_hat(i, j) = val
      u_lo(i, j) = lo
      u_hi(i, j) = hi
    end do
    if (bc == BC_PERIODIC) then
      u_hat(0, :) = u_hat(nx, :)
    else
      u_hat(0, :) = u_in(0, :)
      u_hat(nx, :) = u_in(nx, :)
    end if

    ! Forward SL pass for v faces.
    v_hat = 0.0_sp; v_lo = 0.0_sp; v_hi = 0.0_sp
    do concurrent (j = 1:jv_hi, i = 1:nx) &
         local(x, y, u0, v0, xm, ym, um, vm, xf, yf, val, lo, hi)
      x = (real(i, sp) - 0.5_sp) * h
      y = real(j, sp) * h
      u0 = sample_u(u_in, nx, ny, h, x, y, bc)
      v0 = v_in(i, j)
      xm = x - 0.5_sp * dt * u0
      ym = y - 0.5_sp * dt * v0
      um = sample_u(u_in, nx, ny, h, xm, ym, bc)
      vm = sample_v(v_in, nx, ny, h, xm, ym, bc)
      xf = x - dt * um
      yf = y - dt * vm
      call sample_v_bounds(v_in, nx, ny, h, xf, yf, bc, val, lo, hi)
      v_hat(i, j) = val
      v_lo(i, j) = lo
      v_hi(i, j) = hi
    end do
    if (bc == BC_PERIODIC) then
      v_hat(:, 0) = v_hat(:, ny)
    else
      v_hat(:, 0) = v_in(:, 0)
      v_hat(:, ny) = v_in(:, ny)
    end if

    if (scheme == ADV_BILINEAR) then
      u_out = u_hat
      v_out = v_hat
    else
      ! Reverse pass + clamped MacCormack correction for u.
      do concurrent (j = 1:ny, i = 1:iu_hi) &
           local(x, y, u0, v0, xm, ym, um, vm, xf, yf, ub)
        x = real(i, sp) * h
        y = (real(j, sp) - 0.5_sp) * h
        u0 = u_in(i, j)
        v0 = sample_v(v_in, nx, ny, h, x, y, bc)
        xm = x + 0.5_sp * dt * u0
        ym = y + 0.5_sp * dt * v0
        um = sample_u(u_in, nx, ny, h, xm, ym, bc)
        vm = sample_v(v_in, nx, ny, h, xm, ym, bc)
        xf = x + dt * um
        yf = y + dt * vm
        ub = sample_u(u_hat, nx, ny, h, xf, yf, bc)
        u_out(i, j) = min(max(u_hat(i, j) + 0.5_sp * (u_in(i, j) - ub), &
             u_lo(i, j)), u_hi(i, j))
      end do
      ! Reverse pass + clamped MacCormack correction for v.
      do concurrent (j = 1:jv_hi, i = 1:nx) &
           local(x, y, u0, v0, xm, ym, um, vm, xf, yf, vb)
        x = (real(i, sp) - 0.5_sp) * h
        y = real(j, sp) * h
        u0 = sample_u(u_in, nx, ny, h, x, y, bc)
        v0 = v_in(i, j)
        xm = x + 0.5_sp * dt * u0
        ym = y + 0.5_sp * dt * v0
        um = sample_u(u_in, nx, ny, h, xm, ym, bc)
        vm = sample_v(v_in, nx, ny, h, xm, ym, bc)
        xf = x + dt * um
        yf = y + dt * vm
        vb = sample_v(v_hat, nx, ny, h, xf, yf, bc)
        v_out(i, j) = min(max(v_hat(i, j) + 0.5_sp * (v_in(i, j) - vb), &
             v_lo(i, j)), v_hi(i, j))
      end do
    end if

    call apply_velocity_bc(u_out, v_out, mask, nx, ny, bc)
  end subroutine advect_velocity

end module swirltran_advect
