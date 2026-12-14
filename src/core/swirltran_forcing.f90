!> Explicit FTCS diffusion and vorticity confinement (Kernels K7 and K8).
!>
!> - FTCS diffusion (docs/math/diffusion-and-forcing.md section 1):
!>   automatically sub-steps so d_sub = D_c * dt_sub / h^2 <= 0.20 < 0.25,
!>   preserving stability while matching single-step FTCS when d <= 0.20.
!> - Vorticity confinement (Fedkiw, Stam, Jensen 2001; section 2):
!>   corner vorticity omega, cell-centred |omega|, central gradient N,
!>   f = eps * h * omega * (N_y, -N_x) averaged to faces. Switchable extra
!>   for smoke only; off in physics benchmarks.
module swirltran_forcing
  use swirltran_kinds, only: sp
  use swirltran_grid, only: BC_WALL, BC_PERIODIC, apply_velocity_bc
  implicit none
  private

  public :: diffuse_scalar_ftcs, diffuse_velocity_ftcs
  public :: apply_vorticity_confinement, corner_vorticity

contains

  !> Signed curl at MAC corners, including the periodic seam or mirrored walls.
  pure subroutine corner_vorticity(u, v, nx, ny, h, bc, om_corner)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: u(0:nx, ny), v(nx, 0:ny), h
    real(sp), intent(out) :: om_corner(0:nx, 0:ny)
    integer :: i, j, ip, jp
    real(sp) :: inv_h

    inv_h = 1.0_sp / h
    ! Corner vorticity omega(i, j) at upper-right corner of cell (i, j).
    om_corner = 0.0_sp
    do concurrent (j = 1:ny - 1, i = 1:nx - 1)
      om_corner(i, j) = ((v(i + 1, j) - v(i, j)) - (u(i, j + 1) - u(i, j))) * inv_h
    end do
    if (bc == BC_PERIODIC) then
      do j = 1, ny
        jp = merge(1, j + 1, j == ny)
        om_corner(nx, j) = ((v(1, j) - v(nx, j)) - (u(nx, jp) - u(nx, j))) * inv_h
        om_corner(0, j) = om_corner(nx, j)
      end do
      do i = 1, nx
        ip = merge(1, i + 1, i == nx)
        om_corner(i, ny) = ((v(ip, ny) - v(i, ny)) - (u(i, 1) - u(i, ny))) * inv_h
        om_corner(i, 0) = om_corner(i, ny)
      end do
      om_corner(0, 0) = om_corner(nx, ny)
    else
      ! Mirror interior corner vorticity onto outer boundary corners so constant
      ! vorticity fields (solid-body rotation, constant shear) give zero gradient.
      do j = 1, ny - 1
        om_corner(0, j) = om_corner(1, j)
        om_corner(nx, j) = om_corner(nx - 1, j)
      end do
      do i = 0, nx
        om_corner(i, 0) = om_corner(i, 1)
        om_corner(i, ny) = om_corner(i, ny - 1)
      end do
    end if
  end subroutine corner_vorticity

  !> Explicit FTCS scalar diffusion with automatic sub-stepping for d <= 0.20.
  pure subroutine diffuse_scalar_ftcs(q, mask, nx, ny, h, dt, kappa, bc, q_tmp)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(inout) :: q(1:nx, 1:ny), q_tmp(1:nx, 1:ny)
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp), intent(in) :: h, dt, kappa
    integer, parameter :: MAX_DIFF_SUBSTEPS = 256
    real(sp) :: d_total, d_sub, s, req_sub
    integer :: nsub, sub, i, j, im, ip, jm, jp

    if (kappa <= 0.0_sp .or. dt <= 0.0_sp .or. h <= 1.0e-12_sp) return
    d_total = kappa * dt / (h * h)
    req_sub = d_total / 0.20_sp
    if (req_sub >= real(MAX_DIFF_SUBSTEPS, sp)) then
      nsub = MAX_DIFF_SUBSTEPS
    else
      nsub = max(1, ceiling(req_sub))
    end if
    d_sub = min(0.20_sp, d_total / real(nsub, sp))

    do sub = 1, nsub
      if (bc == BC_WALL) then
        do concurrent (j = 1:ny, i = 1:nx) local(s)
          if (mask(i, j) == 0) then
            q_tmp(i, j) = 0.0_sp
          else
            s = 0.0_sp
            if (i > 1) then
              if (mask(i - 1, j) == 1) s = s + (q(i - 1, j) - q(i, j))
            end if
            if (i < nx) then
              if (mask(i + 1, j) == 1) s = s + (q(i + 1, j) - q(i, j))
            end if
            if (j > 1) then
              if (mask(i, j - 1) == 1) s = s + (q(i, j - 1) - q(i, j))
            end if
            if (j < ny) then
              if (mask(i, j + 1) == 1) s = s + (q(i, j + 1) - q(i, j))
            end if
            q_tmp(i, j) = q(i, j) + d_sub * s
          end if
        end do
      else
        do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp)
          im = merge(nx, i - 1, i == 1)
          ip = merge(1, i + 1, i == nx)
          jm = merge(ny, j - 1, j == 1)
          jp = merge(1, j + 1, j == ny)
          q_tmp(i, j) = q(i, j) + d_sub * &
               (q(im, j) + q(ip, j) + q(i, jm) + q(i, jp) - 4.0_sp * q(i, j))
        end do
      end if
      q = q_tmp
    end do
  end subroutine diffuse_scalar_ftcs

  !> Explicit FTCS velocity diffusion with automatic sub-stepping for d <= 0.20.
  pure subroutine diffuse_velocity_ftcs(u, v, mask, nx, ny, h, dt, nu, bc, u_tmp, v_tmp)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(inout) :: u(0:nx, 1:ny), v(1:nx, 0:ny)
    real(sp), intent(inout) :: u_tmp(0:nx, 1:ny), v_tmp(1:nx, 0:ny)
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp), intent(in) :: h, dt, nu
    integer, parameter :: MAX_DIFF_SUBSTEPS = 256
    real(sp) :: d_total, d_sub, um, up, vm, vp, req_sub
    integer :: nsub, sub, i, j, im, ip, jm, jp

    if (nu <= 0.0_sp .or. dt <= 0.0_sp .or. h <= 1.0e-12_sp) return
    d_total = nu * dt / (h * h)
    req_sub = d_total / 0.20_sp
    if (req_sub >= real(MAX_DIFF_SUBSTEPS, sp)) then
      nsub = MAX_DIFF_SUBSTEPS
    else
      nsub = max(1, ceiling(req_sub))
    end if
    d_sub = min(0.20_sp, d_total / real(nsub, sp))

    do sub = 1, nsub
      u_tmp = u
      v_tmp = v
      if (bc == BC_PERIODIC) then
        do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp)
          im = merge(nx, i - 1, i == 1)
          ip = merge(1, i + 1, i == nx)
          jm = merge(ny, j - 1, j == 1)
          jp = merge(1, j + 1, j == ny)
          u_tmp(i, j) = u(i, j) + d_sub * &
               (u(im, j) + u(ip, j) + u(i, jm) + u(i, jp) - 4.0_sp * u(i, j))
          v_tmp(i, j) = v(i, j) + d_sub * &
               (v(im, j) + v(ip, j) + v(i, jm) + v(i, jp) - 4.0_sp * v(i, j))
        end do
      else
        ! Closed box: free-slip tangential reflection on outer walls.
        do concurrent (j = 1:ny, i = 1:nx - 1) local(um, up)
          um = u(i, max(1, j - 1))
          up = u(i, min(ny, j + 1))
          u_tmp(i, j) = u(i, j) + d_sub * &
               (u(i - 1, j) + u(i + 1, j) + um + up - 4.0_sp * u(i, j))
        end do
        do concurrent (j = 1:ny - 1, i = 1:nx) local(vm, vp)
          vm = v(max(1, i - 1), j)
          vp = v(min(nx, i + 1), j)
          v_tmp(i, j) = v(i, j) + d_sub * &
               (vm + vp + v(i, j - 1) + v(i, j + 1) - 4.0_sp * v(i, j))
        end do
      end if
      u = u_tmp
      v = v_tmp
      call apply_velocity_bc(u, v, mask, nx, ny, bc)
    end do
  end subroutine diffuse_velocity_ftcs

  !> Vorticity confinement force added to face velocities (smoke showcase extra).
  !> Zero force for uniform flow, solid-body rotation, or constant shear.
  !> Pass optional preallocated scratch arrays for zero per-step heap allocation.
  pure subroutine apply_vorticity_confinement(u, v, mask, nx, ny, h, dt, eps_conf, bc, &
       om_corner_ws, om_abs_ws, om_c_ws, fx_ws, fy_ws)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(inout) :: u(0:nx, 1:ny), v(1:nx, 0:ny)
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp), intent(in) :: h, dt, eps_conf
    real(sp), intent(inout), optional :: om_corner_ws(0:nx, 0:ny)
    real(sp), intent(inout), optional :: om_abs_ws(1:nx, 1:ny), om_c_ws(1:nx, 1:ny)
    real(sp), intent(inout), optional :: fx_ws(1:nx, 1:ny), fy_ws(1:nx, 1:ny)
    real(sp), allocatable :: om_corner(:, :), om_abs(:, :), om_c(:, :)
    real(sp), allocatable :: fx(:, :), fy(:, :)

    if (eps_conf <= 0.0_sp .or. dt <= 0.0_sp) return
    if (present(om_corner_ws) .and. present(om_abs_ws) .and. present(om_c_ws) .and. &
        present(fx_ws) .and. present(fy_ws)) then
      call apply_vorticity_confinement_ws(u, v, mask, nx, ny, h, dt, eps_conf, bc, &
           om_corner_ws, om_abs_ws, om_c_ws, fx_ws, fy_ws)
    else
      allocate(om_corner(0:nx, 0:ny), om_abs(1:nx, 1:ny), om_c(1:nx, 1:ny))
      allocate(fx(1:nx, 1:ny), fy(1:nx, 1:ny))
      call apply_vorticity_confinement_ws(u, v, mask, nx, ny, h, dt, eps_conf, bc, &
           om_corner, om_abs, om_c, fx, fy)
      deallocate(om_corner, om_abs, om_c, fx, fy)
    end if
  end subroutine apply_vorticity_confinement

  pure subroutine apply_vorticity_confinement_ws(u, v, mask, nx, ny, h, dt, eps_conf, bc, &
       om_corner, om_abs, om_c, fx, fy)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(inout) :: u(0:nx, 1:ny), v(1:nx, 0:ny)
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp), intent(in) :: h, dt, eps_conf
    real(sp), intent(out) :: om_corner(0:nx, 0:ny), om_abs(1:nx, 1:ny), om_c(1:nx, 1:ny)
    real(sp), intent(out) :: fx(1:nx, 1:ny), fy(1:nx, 1:ny)
    real(sp) :: inv_h, gx, gy, gmag, nx_v, ny_v
    real(sp), parameter :: EPS_G = 1.0e-10_sp
    integer :: i, j, im, ip, jm, jp

    inv_h = 1.0_sp / h

    call corner_vorticity(u, v, nx, ny, h, bc, om_corner)

    do concurrent (j = 1:ny, i = 1:nx)
      om_abs(i, j) = 0.25_sp * (abs(om_corner(i - 1, j - 1)) + abs(om_corner(i, j - 1)) + &
                                abs(om_corner(i - 1, j))     + abs(om_corner(i, j)))
      om_c(i, j)   = 0.25_sp * (om_corner(i - 1, j - 1) + om_corner(i, j - 1) + &
                                om_corner(i - 1, j)     + om_corner(i, j))
    end do

    fx = 0.0_sp
    fy = 0.0_sp
    do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, gx, gy, gmag, nx_v, ny_v)
      if (bc == BC_PERIODIC) then
        im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
        jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
        gx = 0.5_sp * (om_abs(ip, j) - om_abs(im, j)) * inv_h
        gy = 0.5_sp * (om_abs(i, jp) - om_abs(i, jm)) * inv_h
      else if (i > 1 .and. i < nx .and. j > 1 .and. j < ny) then
        gx = 0.5_sp * (om_abs(i + 1, j) - om_abs(i - 1, j)) * inv_h
        gy = 0.5_sp * (om_abs(i, j + 1) - om_abs(i, j - 1)) * inv_h
      else
        gx = 0.0_sp; gy = 0.0_sp
      end if
      gmag = sqrt(gx * gx + gy * gy)
      if (gmag > EPS_G) then
        nx_v = gx / gmag
        ny_v = gy / gmag
        fx(i, j) =  eps_conf * h * om_c(i, j) * ny_v
        fy(i, j) = -eps_conf * h * om_c(i, j) * nx_v
      end if
    end do

    ! Average cell-centred force to faces and add dt * f.
    do concurrent (j = 1:ny, i = 1:nx - 1)
      u(i, j) = u(i, j) + 0.5_sp * dt * (fx(i, j) + fx(i + 1, j))
    end do
    do concurrent (j = 1:ny - 1, i = 1:nx)
      v(i, j) = v(i, j) + 0.5_sp * dt * (fy(i, j) + fy(i, j + 1))
    end do
    if (bc == BC_PERIODIC) then
      do j = 1, ny
        u(nx, j) = u(nx, j) + 0.5_sp * dt * (fx(nx, j) + fx(1, j))
        u(0, j) = u(nx, j)
      end do
      do i = 1, nx
        v(i, ny) = v(i, ny) + 0.5_sp * dt * (fy(i, ny) + fy(i, 1))
        v(i, 0) = v(i, ny)
      end do
    end if
    call apply_velocity_bc(u, v, mask, nx, ny, bc)
  end subroutine apply_vorticity_confinement_ws

end module swirltran_forcing
