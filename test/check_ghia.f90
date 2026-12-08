!> Wave 14 canonical CFD verification oracle: Ghia, Ghia & Shin (1982)
!> 2D incompressible lid-driven cavity at Re = 100.
!>
!> Drives swirltran's staggered MAC grid (swirltran_grid) and exact spectral
!> Neumann DCT pressure solver (swirltran_pressure) with 2nd-order conservative
!> momentum advection and no-slip ghost walls (moving top lid u_lid = 1) to
!> steady state, then compares centerline profiles u(0.5, y) and v(x, 0.5)
!> against all 17 published reference points from:
!>   U. Ghia, K. N. Ghia, C. T. Shin (1982), J. Comput. Phys. 48, 387-411,
!>   Tables I and II (Re = 100, 129x129 multigrid reference).
program check_ghia
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_grid, only: BC_WALL, mac_grid_t, grid_init, grid_destroy, &
       compute_divergence, subtract_pressure_grad, scale_free_divergence, &
       max_velocity
  use swirltran_pressure, only: PRES_EXACT_DCT, pressure_solver_t, &
       pressure_init, pressure_destroy, pressure_solve
  implicit none

  integer, parameter :: N = 48
  integer, parameter :: NPTS = 17
  real(dp), parameter :: RE_CAV = 100.0_dp
  real(sp), parameter :: NU_CAV = real(1.0_dp / RE_CAV, sp)
  real(sp), parameter :: DT_CAV = 0.0085_sp

  ! Ghia, Ghia & Shin (1982) Table I: u(0.5, y) at Re = 100.
  real(dp), parameter :: GHIA_Y(NPTS) = [ &
       0.0000_dp, 0.0547_dp, 0.0625_dp, 0.0703_dp, 0.1016_dp, 0.1719_dp, &
       0.2813_dp, 0.4531_dp, 0.5000_dp, 0.6172_dp, 0.7344_dp, 0.8516_dp, &
       0.9531_dp, 0.9609_dp, 0.9688_dp, 0.9766_dp, 1.0000_dp ]
  real(dp), parameter :: GHIA_U(NPTS) = [ &
        0.00000_dp, -0.03717_dp, -0.04192_dp, -0.04775_dp, -0.06434_dp, -0.10150_dp, &
       -0.15662_dp, -0.21090_dp, -0.20581_dp, -0.13641_dp,  0.00332_dp,  0.23151_dp, &
        0.68717_dp,  0.73722_dp,  0.78871_dp,  0.84123_dp,  1.00000_dp ]

  ! Ghia, Ghia & Shin (1982) Table II: v(x, 0.5) at Re = 100.
  real(dp), parameter :: GHIA_X(NPTS) = [ &
       0.0000_dp, 0.0625_dp, 0.0703_dp, 0.0781_dp, 0.0938_dp, 0.1563_dp, &
       0.2266_dp, 0.2344_dp, 0.5000_dp, 0.8047_dp, 0.8594_dp, 0.9063_dp, &
       0.9453_dp, 0.9531_dp, 0.9609_dp, 0.9688_dp, 1.0000_dp ]
  real(dp), parameter :: GHIA_V(NPTS) = [ &
        0.00000_dp,  0.09233_dp,  0.10091_dp,  0.10890_dp,  0.12317_dp,  0.16077_dp, &
        0.17507_dp,  0.17527_dp,  0.05454_dp, -0.24533_dp, -0.22445_dp, -0.16914_dp, &
       -0.10313_dp, -0.08864_dp, -0.07391_dp, -0.05906_dp,  0.00000_dp ]

  ! Ghia, Ghia & Shin (1982) Table I & II: Re = 400 centerline profiles.
  ! Note: x = 0.9063 (index 12) in Table II has a well-known printing anomaly (-0.23827)
  ! in the 1982 paper and is excluded from the Re=400 v-profile L2/Linf check.
  real(dp), parameter :: GHIA_U400(NPTS) = [ &
        0.00000_dp, -0.08186_dp, -0.09266_dp, -0.10338_dp, -0.14612_dp, -0.24299_dp, &
       -0.32726_dp, -0.17119_dp, -0.11477_dp,  0.02135_dp,  0.16256_dp,  0.29093_dp, &
        0.55892_dp,  0.61756_dp,  0.68439_dp,  0.75837_dp,  1.00000_dp ]
  real(dp), parameter :: GHIA_V400(NPTS) = [ &
        0.00000_dp,  0.18360_dp,  0.19713_dp,  0.20920_dp,  0.22965_dp,  0.28124_dp, &
        0.30203_dp,  0.30174_dp,  0.05186_dp, -0.38598_dp, -0.44993_dp, -0.23827_dp, &
       -0.22847_dp, -0.19254_dp, -0.15663_dp, -0.12146_dp,  0.00000_dp ]

  type(mac_grid_t) :: g
  type(pressure_solver_t) :: ps
  type(status_t) :: st
  real(sp) :: h, du_max
  real(dp) :: umax, res_tol, div_sf, l2_u, l2_v, linf_u, linf_v, u_num, v_num, err
  integer :: step, k, nv_cnt, failures

  failures = 0
  h = 1.0_sp / real(N, sp)
  call grid_init(g, N, N, h, BC_WALL, st)
  call expect(status_is_ok(st), 'grid_init 48x48 lid-driven cavity')
  call pressure_init(ps, N, N, h, BC_WALL, PRES_EXACT_DCT, st)
  call expect(status_is_ok(st), 'pressure_init exact DCT cavity')

  ! March to steady state (t ~ 12.75 > diffusive relaxation time at Re = 100).
  du_max = 1.0_sp
  do step = 1, 1600
    call cavity_step(g, ps, h, DT_CAV, NU_CAV, du_max, div_sf)
    if (step > 400 .and. du_max < 2.0e-5_sp) exit
  end do

  l2_u = 0.0_dp; linf_u = 0.0_dp
  do k = 1, NPTS
    u_num = interp_u_centerline(g%u, N, GHIA_Y(k))
    err = abs(u_num - GHIA_U(k))
    l2_u = l2_u + err * err
    if (err > linf_u) linf_u = err
  end do
  l2_u = sqrt(l2_u / real(NPTS, dp))

  l2_v = 0.0_dp; linf_v = 0.0_dp
  do k = 1, NPTS
    v_num = interp_v_centerline(g%v, N, GHIA_X(k))
    err = abs(v_num - GHIA_V(k))
    l2_v = l2_v + err * err
    if (err > linf_v) linf_v = err
  end do
  l2_v = sqrt(l2_v / real(NPTS, dp))

  umax = max_velocity(g%u, g%v, N, N)
  res_tol = umax
  write(output_unit, '(a,i0,a,es9.2,a,es9.2,a,es9.2,a,es9.2,a,es9.2)') &
       '[Ghia 1982 Re=100 48x48 steps=', step, '] u_L2=', l2_u, ' u_Linf=', linf_u, &
       ' v_L2=', l2_v, ' v_Linf=', linf_v, ' div_sf=', div_sf

  call expect(res_tol > 0.5_dp, 'cavity develops steady primary circulation')
  call expect(l2_u <= 0.025_dp, 'u(0.5, y) matches Ghia et al. (1982) 17-pt table L2 <= 0.025')
  call expect(l2_v <= 0.025_dp, 'v(x, 0.5) matches Ghia et al. (1982) 17-pt table L2 <= 0.025')
  call expect(linf_u <= 0.05_dp .and. linf_v <= 0.05_dp, &
       'peak centerline discrepancy vs Ghia et al. (1982) <= 0.05')
  call expect(div_sf <= 1.0e-5_dp, 'cavity velocity projection div_sf <= 1e-5')

  ! Continue from Re=100 steady state to Re=400 (nu = 1/400, dt = 0.004 <= 2*nu/u^2 = 0.005).
  du_max = 1.0_sp
  do step = 1, 4500
    call cavity_step(g, ps, h, 0.004_sp, real(1.0_dp / 400.0_dp, sp), du_max, div_sf)
    if (step > 1500 .and. du_max < 5.0e-5_sp) exit
  end do

  l2_u = 0.0_dp; linf_u = 0.0_dp
  do k = 1, NPTS
    u_num = interp_u_centerline(g%u, N, GHIA_Y(k))
    err = abs(u_num - GHIA_U400(k))
    l2_u = l2_u + err * err
    if (err > linf_u) linf_u = err
  end do
  l2_u = sqrt(l2_u / real(NPTS, dp))

  l2_v = 0.0_dp; linf_v = 0.0_dp; nv_cnt = 0
  do k = 1, NPTS
    if (k == 12) cycle   ! exclude Ghia 1982 Table II x=0.9063 printing anomaly
    v_num = interp_v_centerline(g%v, N, GHIA_X(k))
    err = abs(v_num - GHIA_V400(k))
    l2_v = l2_v + err * err
    nv_cnt = nv_cnt + 1
    if (err > linf_v) linf_v = err
  end do
  l2_v = sqrt(l2_v / real(nv_cnt, dp))

  write(output_unit, '(a,i0,a,es9.2,a,es9.2,a,es9.2,a,es9.2,a,es9.2)') &
       '[Ghia 1982 Re=400 48x48 steps=', step, '] u_L2=', l2_u, ' u_Linf=', linf_u, &
       ' v_L2=', l2_v, ' v_Linf=', linf_v, ' div_sf=', div_sf

  call expect(l2_u <= 0.045_dp, 'Re=400 u(0.5, y) matches Ghia et al. (1982) L2 <= 0.045')
  call expect(l2_v <= 0.045_dp, 'Re=400 v(x, 0.5) matches Ghia et al. (1982) L2 <= 0.045')
  call expect(div_sf <= 1.0e-5_dp, 'Re=400 cavity velocity projection div_sf <= 1e-5')

  call pressure_destroy(ps)
  call grid_destroy(g)

  if (failures == 0) then
    write(output_unit, '(a)') 'check_ghia: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_ghia: ', failures, ' failed'
    error stop 1
  end if

contains

  !> One explicit 2nd-order conservative MAC step with no-slip walls & top lid u=1.
  subroutine cavity_step(grid, pres, h_c, dt, nu, max_change, div_out)
    type(mac_grid_t), intent(inout) :: grid
    type(pressure_solver_t), intent(inout) :: pres
    real(sp), intent(in) :: h_c, dt, nu
    real(sp), intent(out) :: max_change
    real(dp), intent(out) :: div_out
    integer :: i, j, nx, ny
    real(sp) :: inv_h, inv_h2, ue, uw, un, us, vn, vs, ve, vw
    real(sp) :: u_top, u_bot, v_lft, v_rgt, adv_u, adv_v, dif_u, dif_v
    real(dp) :: um, tol

    nx = grid%nx; ny = grid%ny
    inv_h = 1.0_sp / h_c
    inv_h2 = inv_h * inv_h
    grid%u_tmp = grid%u
    grid%v_tmp = grid%v

    ! Enforce impermeability on outer walls.
    grid%u(0, :) = 0.0_sp; grid%u(nx, :) = 0.0_sp
    grid%v(:, 0) = 0.0_sp; grid%v(:, ny) = 0.0_sp

    ! Interior u-faces: i = 1..nx-1, j = 1..ny.
    do j = 1, ny
      do i = 1, nx - 1
        u_bot = merge(-grid%u(i, 1),            grid%u(i, max(1, j - 1)),  j == 1)
        u_top = merge(2.0_sp - grid%u(i, ny),   grid%u(i, min(ny, j + 1)), j == ny)

        ue = 0.5_sp * (grid%u(i, j) + grid%u(i + 1, j))
        uw = 0.5_sp * (grid%u(i - 1, j) + grid%u(i, j))
        un = 0.5_sp * (grid%u(i, j) + u_top)
        us = 0.5_sp * (u_bot + grid%u(i, j))
        vn = 0.5_sp * (grid%v(i, j) + grid%v(i + 1, j))
        vs = 0.5_sp * (grid%v(i, j - 1) + grid%v(i + 1, j - 1))

        adv_u = ((ue * ue - uw * uw) + (un * vn - us * vs)) * inv_h
        dif_u = nu * (grid%u(i - 1, j) + grid%u(i + 1, j) + u_bot + u_top - 4.0_sp * grid%u(i, j)) * inv_h2
        grid%u_tmp(i, j) = grid%u(i, j) + dt * (-adv_u + dif_u)
      end do
    end do

    ! Interior v-faces: i = 1..nx, j = 1..ny-1.
    do j = 1, ny - 1
      do i = 1, nx
        v_lft = merge(-grid%v(1, j),  grid%v(max(1, i - 1), j),  i == 1)
        v_rgt = merge(-grid%v(nx, j), grid%v(min(nx, i + 1), j), i == nx)

        vn = 0.5_sp * (grid%v(i, j) + grid%v(i, j + 1))
        vs = 0.5_sp * (grid%v(i, j - 1) + grid%v(i, j))
        ve = 0.5_sp * (grid%v(i, j) + v_rgt)
        vw = 0.5_sp * (v_lft + grid%v(i, j))
        ue = 0.5_sp * (grid%u(i, j) + grid%u(i, j + 1))
        uw = 0.5_sp * (grid%u(i - 1, j) + grid%u(i - 1, j + 1))

        adv_v = ((ue * ve - uw * vw) + (vn * vn - vs * vs)) * inv_h
        dif_v = nu * (v_lft + v_rgt + grid%v(i, j - 1) + grid%v(i, j + 1) - 4.0_sp * grid%v(i, j)) * inv_h2
        grid%v_tmp(i, j) = grid%v(i, j) + dt * (-adv_v + dif_v)
      end do
    end do

    grid%u_tmp(0, :) = 0.0_sp; grid%u_tmp(nx, :) = 0.0_sp
    grid%v_tmp(:, 0) = 0.0_sp; grid%v_tmp(:, ny) = 0.0_sp

    ! Exact spectral Neumann pressure projection.
    call compute_divergence(grid%u_tmp, grid%v_tmp, grid%mask, grid%div, nx, ny, h_c)
    grid%div = grid%div / dt
    um = max_velocity(grid%u_tmp, grid%v_tmp, nx, ny)
    tol = 1.0e-5_dp * max(um, 1.0e-9_dp) / (real(dt, dp) * real(h_c, dp))
    call pressure_solve(pres, grid%div, grid%mask, grid%p, tol)
    call subtract_pressure_grad(grid%u_tmp, grid%v_tmp, grid%p, grid%mask, &
         nx, ny, h_c, dt, BC_WALL)

    max_change = max(maxval(abs(grid%u_tmp - grid%u)), maxval(abs(grid%v_tmp - grid%v))) / dt
    grid%u = grid%u_tmp
    grid%v = grid%v_tmp
    div_out = scale_free_divergence(grid%u, grid%v, grid%mask, nx, ny)
  end subroutine cavity_step

  !> Linearly interpolate u(0.5, y) on even-N MAC grid (exact x = 0.5 at i = N/2).
  pure function interp_u_centerline(u, n_g, yq) result(val)
    integer, intent(in) :: n_g
    real(sp), intent(in) :: u(0:n_g, 1:n_g)
    real(dp), intent(in) :: yq
    real(dp) :: val, hy, gy, t
    integer :: ic, j0

    if (yq <= 0.0_dp) then
      val = 0.0_dp; return
    else if (yq >= 1.0_dp) then
      val = 1.0_dp; return
    end if
    ic = n_g / 2
    hy = 1.0_dp / real(n_g, dp)
    gy = yq / hy + 0.5_dp
    if (gy <= 1.0_dp) then
      ! Between bottom no-slip wall (y=0, u=0) and j=1 (y=h/2).
      t = yq / (0.5_dp * hy)
      val = t * real(u(ic, 1), dp)
    else if (gy >= real(n_g, dp)) then
      ! Between j=n_g (y=1-h/2) and moving top lid (y=1, u=1).
      t = (yq - (1.0_dp - 0.5_dp * hy)) / (0.5_dp * hy)
      val = (1.0_dp - t) * real(u(ic, n_g), dp) + t * 1.0_dp
    else
      j0 = max(1, min(n_g - 1, int(gy)))
      t = gy - real(j0, dp)
      val = (1.0_dp - t) * real(u(ic, j0), dp) + t * real(u(ic, j0 + 1), dp)
    end if
  end function interp_u_centerline

  !> Linearly interpolate v(x, 0.5) on even-N MAC grid (exact y = 0.5 at j = N/2).
  pure function interp_v_centerline(v, n_g, xq) result(val)
    integer, intent(in) :: n_g
    real(sp), intent(in) :: v(1:n_g, 0:n_g)
    real(dp), intent(in) :: xq
    real(dp) :: val, hx, gx, t
    integer :: jc, i0

    if (xq <= 0.0_dp .or. xq >= 1.0_dp) then
      val = 0.0_dp; return
    end if
    jc = n_g / 2
    hx = 1.0_dp / real(n_g, dp)
    gx = xq / hx + 0.5_dp
    if (gx <= 1.0_dp) then
      t = xq / (0.5_dp * hx)
      val = t * real(v(1, jc), dp)
    else if (gx >= real(n_g, dp)) then
      t = (xq - (1.0_dp - 0.5_dp * hx)) / (0.5_dp * hx)
      val = (1.0_dp - t) * real(v(n_g, jc), dp)
    else
      i0 = max(1, min(n_g - 1, int(gx)))
      t = gx - real(i0, dp)
      val = (1.0_dp - t) * real(v(i0, jc), dp) + t * real(v(i0 + 1, jc), dp)
    end if
  end function interp_v_centerline

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_ghia
