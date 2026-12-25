!> Wave 35 2D well-balanced wetting/drying shoreline and coastal tsunami run-up solver.
!>
!> Solves the 2D nonlinear shallow-water equations with arbitrary topography z(x, y)
!> and genuine wet-dry fronts (h >= 0, zero artificial depth floor) using:
!>   - Audusse, Bouchut, Bristeau, Klein & Perthame (2004, SIAM J. Sci. Comput. 25(6))
!>     Hydrostatic Reconstruction at every cell interface (exact lake-at-rest even with
!>     dry emerging islands and sloping shorelines).
!>   - 2nd-order MUSCL minmod reconstruction on wet interiors (dropping cleanly to
!>     piecewise constant across wet-dry fronts to preserve exact positivity & rest).
!>   - HLL Riemann flux with Einfieldt-Davis dry-bed wave speeds.
!>   - 2nd-order Strong Stability Preserving Runge-Kutta (SSP-RK2 / Heun) with adaptive
!>     2D CFL substepping (cfl = 0.22 <= 0.25 for unconditional positivity h >= 0).
!>   - Optional semi-implicit Manning bed friction (unconditionally stable at h -> 0).
!>
!> Verified against emerging-island lake-at-rest (< 1e-14), Ritter (1892) dry-bed dam
!> break, Thacker (1981) 2D parabolic oscillating shoreline, and real Cascadia coastal
!> inundation in test/check_shoreline.f90.
!>
!> Terminal-free standard Fortran 2018 core module.
module swirltran_shoreline
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum_dp, pairwise_sum2d_dp, bit_checksum_dp
  use swirltran_palette, only: DISPLAY_OLED, DISPLAY_CRT, DISPLAY_VECTOR, DISPLAY_LCD
  implicit none
  private

  public :: SHORE_BC_WALL, SHORE_BC_PERIODIC
  public :: SHORE_H_DRY, SHORE_CFL_SAFE
  public :: shore_sim_t, shore_diag_t
  public :: shore_init, shore_destroy
  public :: shore_init_island_rest, shore_init_dam_break, shore_init_thacker
  public :: shore_init_coastal_preset, shore_init_terrain
  public :: shore_thacker_exact, shore_ritter_exact
  public :: shore_step, shore_step_cfl
  public :: shore_inject_wave, shore_stir
  public :: shore_diagnostics, shore_display_field, shore_render_rgb, shore_checksum

  integer, parameter :: SHORE_BC_WALL     = 1
  integer, parameter :: SHORE_BC_PERIODIC = 2

  real(dp), parameter :: PI_DP          = 3.14159265358979323846_dp
  real(dp), parameter :: SHORE_H_DRY    = 1.0e-12_dp
  real(dp), parameter :: H_DESING_EPS2  = 1.0e-12_dp
  real(dp), parameter :: H_SLOPE_MIN    = 1.0e-5_dp
  real(dp), parameter :: SHORE_CFL_SAFE = 0.22_dp

  type :: shore_diag_t
    real(dp) :: mass = 0.0_dp
    real(dp) :: min_h = 0.0_dp
    real(dp) :: max_h = 0.0_dp
    real(dp) :: max_eta = 0.0_dp
    real(dp) :: max_speed = 0.0_dp
    real(dp) :: max_runup_z = 0.0_dp
    real(dp) :: ke = 0.0_dp
    real(dp) :: pe = 0.0_dp
    real(dp) :: energy = 0.0_dp
    integer :: wet_cells = 0
    integer :: dry_cells = 0
    integer :: inundated_cells = 0
    integer :: floor_repairs = 0
  end type shore_diag_t

  type :: shore_sim_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: bc_x = SHORE_BC_WALL
    integer :: bc_y = SHORE_BC_WALL
    integer :: step_count = 0
    integer :: substeps_total = 0
    integer :: floor_repairs = 0
    real(dp) :: dx = 1.0_dp
    real(dp) :: lx = 1.0_dp
    real(dp) :: ly = 1.0_dp
    real(dp) :: g = 9.81_dp
    real(dp) :: manning_n = 0.0_dp
    real(dp) :: cfl = SHORE_CFL_SAFE
    real(dp) :: sea_level = 0.0_dp
    real(dp) :: sim_time = 0.0_dp
    real(dp) :: max_runup_ever = 0.0_dp
    logical :: second_order = .true.
    ! Conservative state (h, hu, hv), static bottom elevation z, and persistent wet-sand watermark.
    real(dp), allocatable :: h(:, :), hu(:, :), hv(:, :), z(:, :), max_h_land(:, :)
    ! Preallocated SSP-RK2 stage and reconstruction workspaces (zero hot-loop alloc).
    real(dp), allocatable :: h1(:, :), hu1(:, :), hv1(:, :)
    real(dp), allocatable :: rh(:, :), rhu(:, :), rhv(:, :)
    real(dp), allocatable :: u(:, :), v(:, :), eta(:, :)
    real(dp), allocatable :: dhx(:, :), dex(:, :), dux(:, :), dvx(:, :)
    real(dp), allocatable :: dhy(:, :), dey(:, :), duy(:, :), dvy(:, :)
    ! Preallocated render scratch (zero per-frame heap churn).
    real(dp), allocatable :: gzx(:, :), gzy(:, :), spd_g(:, :), gex(:, :), gey(:, :)
  end type shore_sim_t

contains

  pure subroutine reset_clock(sim)
    type(shore_sim_t), intent(inout) :: sim
    sim%step_count = 0
    sim%substeps_total = 0
    sim%floor_repairs = 0
    sim%sim_time = 0.0_dp
    sim%max_runup_ever = 0.0_dp
    if (allocated(sim%max_h_land)) sim%max_h_land = 0.0_dp
  end subroutine reset_clock

  !> Initialize 2D finite-volume wetting/drying shoreline solver on [0, Lx] x [0, Ly].
  subroutine shore_init(sim, nx, ny, ly, g, manning_n, bc_x, bc_y, st, second_order)
    type(shore_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny, bc_x, bc_y
    real(dp), intent(in) :: ly, g, manning_n
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: second_order

    st = status_ok()
    if (nx < 8 .or. ny < 8 .or. nx > 2048 .or. ny > 2048) then
      st = status_fail(STAT_INVALID_ARG, 'shore_init: nx, ny must be in 8..2048')
      return
    end if
    if (.not. ieee_is_finite(ly) .or. .not. ieee_is_finite(g) .or. &
        .not. ieee_is_finite(manning_n)) then
      st = status_fail(STAT_INVALID_ARG, 'shore_init: parameters must be finite')
      return
    end if
    if (ly <= 0.0_dp .or. g <= 0.0_dp .or. manning_n < 0.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'shore_init: invalid ly, g, or manning_n')
      return
    end if
    if ((bc_x /= SHORE_BC_WALL .and. bc_x /= SHORE_BC_PERIODIC) .or. &
        (bc_y /= SHORE_BC_WALL .and. bc_y /= SHORE_BC_PERIODIC)) then
      st = status_fail(STAT_INVALID_ARG, 'shore_init: invalid boundary mode')
      return
    end if

    sim%nx = nx
    sim%ny = ny
    sim%bc_x = bc_x
    sim%bc_y = bc_y
    sim%ly = ly
    sim%dx = ly / real(ny, dp)
    sim%lx = sim%dx * real(nx, dp)
    sim%g = g
    sim%manning_n = manning_n
    sim%cfl = SHORE_CFL_SAFE
    sim%sea_level = 0.0_dp
    sim%second_order = .true.
    if (present(second_order)) sim%second_order = second_order
    call reset_clock(sim)

    allocate(sim%h(nx, ny), sim%hu(nx, ny), sim%hv(nx, ny), sim%z(nx, ny), sim%max_h_land(nx, ny))
    allocate(sim%h1(nx, ny), sim%hu1(nx, ny), sim%hv1(nx, ny))
    allocate(sim%rh(nx, ny), sim%rhu(nx, ny), sim%rhv(nx, ny))
    allocate(sim%u(nx, ny), sim%v(nx, ny), sim%eta(nx, ny))
    allocate(sim%dhx(nx, ny), sim%dex(nx, ny), sim%dux(nx, ny), sim%dvx(nx, ny))
    allocate(sim%dhy(nx, ny), sim%dey(nx, ny), sim%duy(nx, ny), sim%dvy(nx, ny))
    allocate(sim%gzx(nx, ny), sim%gzy(nx, ny), sim%spd_g(nx, ny), sim%gex(nx, ny), sim%gey(nx, ny))

    sim%h = 0.0_dp
    sim%hu = 0.0_dp
    sim%hv = 0.0_dp
    sim%z = 0.0_dp
    sim%max_h_land = 0.0_dp
    sim%gzx = 0.0_dp; sim%gzy = 0.0_dp; sim%spd_g = 0.0_dp; sim%gex = 0.0_dp; sim%gey = 0.0_dp
  end subroutine shore_init

  subroutine shore_destroy(sim)
    type(shore_sim_t), intent(inout) :: sim
    if (allocated(sim%h))   deallocate(sim%h)
    if (allocated(sim%hu))  deallocate(sim%hu)
    if (allocated(sim%hv))  deallocate(sim%hv)
    if (allocated(sim%z))          deallocate(sim%z)
    if (allocated(sim%max_h_land)) deallocate(sim%max_h_land)
    if (allocated(sim%h1))  deallocate(sim%h1)
    if (allocated(sim%hu1)) deallocate(sim%hu1)
    if (allocated(sim%hv1)) deallocate(sim%hv1)
    if (allocated(sim%rh))  deallocate(sim%rh)
    if (allocated(sim%rhu)) deallocate(sim%rhu)
    if (allocated(sim%rhv)) deallocate(sim%rhv)
    if (allocated(sim%u))   deallocate(sim%u)
    if (allocated(sim%v))   deallocate(sim%v)
    if (allocated(sim%eta)) deallocate(sim%eta)
    if (allocated(sim%dhx)) deallocate(sim%dhx)
    if (allocated(sim%dex)) deallocate(sim%dex)
    if (allocated(sim%dux)) deallocate(sim%dux)
    if (allocated(sim%dvx)) deallocate(sim%dvx)
    if (allocated(sim%dhy)) deallocate(sim%dhy)
    if (allocated(sim%dey)) deallocate(sim%dey)
    if (allocated(sim%duy)) deallocate(sim%duy)
    if (allocated(sim%dvy)) deallocate(sim%dvy)
    if (allocated(sim%gzx)) deallocate(sim%gzx, sim%gzy, sim%spd_g, sim%gex, sim%gey)
    sim%nx = 0
    sim%ny = 0
  end subroutine shore_destroy

  !> Symmetric minmod slope limiter (TVD, exact zero on constant fields).
  pure real(dp) function minmod2(a, b) result(m)
    real(dp), intent(in) :: a, b
    if (a * b <= 0.0_dp) then
      m = 0.0_dp
    else if (abs(a) < abs(b)) then
      m = a
    else
      m = b
    end if
  end function minmod2

  !> Desingularized velocity recovery (Kurganov & Petrova 2007):
  !> exact hu/h when h >= 1e-6, smooth -> 0 as h -> 0.
  pure subroutine recover_vel(h, hu, hv, u, v)
    real(dp), intent(in) :: h, hu, hv
    real(dp), intent(out) :: u, v
    real(dp) :: h2, denom
    if (h <= SHORE_H_DRY) then
      u = 0.0_dp
      v = 0.0_dp
    else
      h2 = h * h
      denom = h2 + max(h2, H_DESING_EPS2)
      u = (2.0_dp * h * hu) / denom
      v = (2.0_dp * h * hv) / denom
    end if
  end subroutine recover_vel

  !> HLL Riemann flux for 1D normal shallow-water problem with exact dry-bed wave speeds.
  pure subroutine hll_flux_1d(hl, unl, utl, hr, unr, utr, g, fh, fun, fut)
    real(dp), intent(in) :: hl, unl, utl, hr, unr, utr, g
    real(dp), intent(out) :: fh, fun, fut
    real(dp) :: cl, cr, sl, sr, inv_ds
    real(dp) :: fl1, fl2, fl3, fr1, fr2, fr3

    if (hl <= 0.0_dp .and. hr <= 0.0_dp) then
      fh = 0.0_dp; fun = 0.0_dp; fut = 0.0_dp
      return
    end if

    cl = sqrt(g * max(0.0_dp, hl))
    cr = sqrt(g * max(0.0_dp, hr))

    if (hl <= 0.0_dp) then
      sl = unr - 2.0_dp * cr
      sr = unr + cr
    else if (hr <= 0.0_dp) then
      sl = unl - cl
      sr = unl + 2.0_dp * cl
    else
      sl = min(unl - cl, unr - cr)
      sr = max(unl + cl, unr + cr)
    end if

    fl1 = hl * unl
    fl2 = hl * unl * unl + 0.5_dp * g * hl * hl
    fl3 = hl * unl * utl

    fr1 = hr * unr
    fr2 = hr * unr * unr + 0.5_dp * g * hr * hr
    fr3 = hr * unr * utr

    if (sl >= 0.0_dp) then
      fh = fl1; fun = fl2; fut = fl3
    else if (sr <= 0.0_dp) then
      fh = fr1; fun = fr2; fut = fr3
    else
      inv_ds = 1.0_dp / (sr - sl)
      fh  = (sr * fl1 - sl * fr1 + sl * sr * (hr - hl)) * inv_ds
      fun = (sr * fl2 - sl * fr2 + sl * sr * (hr * unr - hl * unl)) * inv_ds
      fut = (sr * fl3 - sl * fr3 + sl * sr * (hr * utr - hl * utl)) * inv_ds
    end if
  end subroutine hll_flux_1d

  !> Evaluate Audusse (2004) Hydrostatic-Reconstruction finite-volume RHS (rh, rhu, rhv).
  pure subroutine shore_rhs(h, hu, hv, z, nx, ny, dx, g, bc_x, bc_y, second_order, &
       u, v, eta, dhx, dex, dux, dvx, dhy, dey, duy, dvy, rh, rhu, rhv)
    integer, intent(in) :: nx, ny, bc_x, bc_y
    real(dp), intent(in) :: h(nx, ny), hu(nx, ny), hv(nx, ny), z(nx, ny), dx, g
    logical, intent(in) :: second_order
    real(dp), intent(out) :: u(nx, ny), v(nx, ny), eta(nx, ny)
    real(dp), intent(out) :: dhx(nx, ny), dex(nx, ny), dux(nx, ny), dvx(nx, ny)
    real(dp), intent(out) :: dhy(nx, ny), dey(nx, ny), duy(nx, ny), dvy(nx, ny)
    real(dp), intent(out) :: rh(nx, ny), rhu(nx, ny), rhv(nx, ny)

    integer :: i, j, im, ip, jm, jp, ib, i_hi
    real(dp) :: inv_dx, h_l, h_r, z_l, z_r, e_l, e_r, u_l, u_r, v_l, v_r
    real(dp) :: z_star, hl_s, hr_s, fh, fn, ft, f_minus_n, f_plus_n
    real(dp) :: hm, hp, zm, zp, half_g
    logical :: wet_x, wet_y

    inv_dx = 1.0_dp / dx
    half_g = 0.5_dp * g

    ! 1. Recover primitive velocities and water surface elevation eta = h + z.
    do concurrent (j = 1:ny, i = 1:nx)
      call recover_vel(h(i, j), hu(i, j), hv(i, j), u(i, j), v(i, j))
      eta(i, j) = h(i, j) + z(i, j)
      rh(i, j)  = 0.0_dp
      rhu(i, j) = 0.0_dp
      rhv(i, j) = 0.0_dp
    end do

    ! 2. TVD minmod slopes in x and y (zero on or adjacent to dry/emerging cells).
    if (second_order) then
      do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, wet_x, wet_y)
        if (bc_x == SHORE_BC_PERIODIC) then
          im = merge(nx, i - 1, i == 1)
          ip = merge(1,  i + 1, i == nx)
          wet_x = (h(i, j) > H_SLOPE_MIN .and. h(im, j) > H_SLOPE_MIN .and. h(ip, j) > H_SLOPE_MIN)
        else
          im = max(1, i - 1)
          ip = min(nx, i + 1)
          wet_x = (i > 1 .and. i < nx .and. &
                   h(i, j) > H_SLOPE_MIN .and. h(im, j) > H_SLOPE_MIN .and. h(ip, j) > H_SLOPE_MIN)
        end if
        if (wet_x) then
          dhx(i, j) = minmod2(h(i, j)   - h(im, j),   h(ip, j)   - h(i, j))
          dex(i, j) = minmod2(eta(i, j) - eta(im, j), eta(ip, j) - eta(i, j))
          dux(i, j) = minmod2(u(i, j)   - u(im, j),   u(ip, j)   - u(i, j))
          dvx(i, j) = minmod2(v(i, j)   - v(im, j),   v(ip, j)   - v(i, j))
        else
          dhx(i, j) = 0.0_dp; dex(i, j) = 0.0_dp; dux(i, j) = 0.0_dp; dvx(i, j) = 0.0_dp
        end if

        if (bc_y == SHORE_BC_PERIODIC) then
          jm = merge(ny, j - 1, j == 1)
          jp = merge(1,  j + 1, j == ny)
          wet_y = (h(i, j) > H_SLOPE_MIN .and. h(i, jm) > H_SLOPE_MIN .and. h(i, jp) > H_SLOPE_MIN)
        else
          jm = max(1, j - 1)
          jp = min(ny, j + 1)
          wet_y = (j > 1 .and. j < ny .and. &
                   h(i, j) > H_SLOPE_MIN .and. h(i, jm) > H_SLOPE_MIN .and. h(i, jp) > H_SLOPE_MIN)
        end if
        if (wet_y) then
          dhy(i, j) = minmod2(h(i, j)   - h(i, jm),   h(i, jp)   - h(i, j))
          dey(i, j) = minmod2(eta(i, j) - eta(i, jm), eta(i, jp) - eta(i, j))
          duy(i, j) = minmod2(u(i, j)   - u(i, jm),   u(i, jp)   - u(i, j))
          dvy(i, j) = minmod2(v(i, j)   - v(i, jm),   v(i, jp)   - v(i, j))
        else
          dhy(i, j) = 0.0_dp; dey(i, j) = 0.0_dp; duy(i, j) = 0.0_dp; dvy(i, j) = 0.0_dp
        end if
      end do
    else
      do concurrent (j = 1:ny, i = 1:nx)
        dhx(i, j) = 0.0_dp; dex(i, j) = 0.0_dp; dux(i, j) = 0.0_dp; dvx(i, j) = 0.0_dp
        dhy(i, j) = 0.0_dp; dey(i, j) = 0.0_dp; duy(i, j) = 0.0_dp; dvy(i, j) = 0.0_dp
      end do
    end if

    ! 3. X-direction hydrostatic-reconstructed HLL fluxes + centered 2nd-order source.
    do concurrent (j = 1:ny) local(i, h_l, e_l, z_l, u_l, v_l, h_r, e_r, z_r, u_r, v_r, &
                                   z_star, hl_s, hr_s, fh, fn, ft, f_minus_n, f_plus_n, hm, hp, zm, zp)
      ! Interior x-faces between cell i and cell i+1.
      do i = 1, nx - 1
        h_l = max(0.0_dp, h(i, j)     + 0.5_dp * dhx(i, j))
        e_l = eta(i, j)               + 0.5_dp * dex(i, j)
        z_l = e_l - h_l
        u_l = u(i, j)                 + 0.5_dp * dux(i, j)
        v_l = v(i, j)                 + 0.5_dp * dvx(i, j)

        h_r = max(0.0_dp, h(i + 1, j) - 0.5_dp * dhx(i + 1, j))
        e_r = eta(i + 1, j)           - 0.5_dp * dex(i + 1, j)
        z_r = e_r - h_r
        u_r = u(i + 1, j)             - 0.5_dp * dux(i + 1, j)
        v_r = v(i + 1, j)             - 0.5_dp * dvx(i + 1, j)

        z_star = max(z_l, z_r)
        hl_s = max(0.0_dp, h_l + z_l - z_star)
        hr_s = max(0.0_dp, h_r + z_r - z_star)

        call hll_flux_1d(hl_s, u_l, v_l, hr_s, u_r, v_r, g, fh, fn, ft)

        f_minus_n = fn + half_g * (h_l * h_l - hl_s * hl_s)
        f_plus_n  = fn + half_g * (h_r * h_r - hr_s * hr_s)

        rh(i, j)      = rh(i, j)      - fh * inv_dx
        rhu(i, j)     = rhu(i, j)     - f_minus_n * inv_dx
        rhv(i, j)     = rhv(i, j)     - ft * inv_dx

        rh(i + 1, j)  = rh(i + 1, j)  + fh * inv_dx
        rhu(i + 1, j) = rhu(i + 1, j) + f_plus_n * inv_dx
        rhv(i + 1, j) = rhv(i + 1, j) + ft * inv_dx
      end do

      ! X-domain outer boundary faces (periodic seam or solid reflective wall).
      if (bc_x == SHORE_BC_PERIODIC) then
        h_l = max(0.0_dp, h(nx, j) + 0.5_dp * dhx(nx, j))
        e_l = eta(nx, j)           + 0.5_dp * dex(nx, j)
        z_l = e_l - h_l
        u_l = u(nx, j)             + 0.5_dp * dux(nx, j)
        v_l = v(nx, j)             + 0.5_dp * dvx(nx, j)

        h_r = max(0.0_dp, h(1, j)  - 0.5_dp * dhx(1, j))
        e_r = eta(1, j)            - 0.5_dp * dex(1, j)
        z_r = e_r - h_r
        u_r = u(1, j)              - 0.5_dp * dux(1, j)
        v_r = v(1, j)              - 0.5_dp * dvx(1, j)

        z_star = max(z_l, z_r)
        hl_s = max(0.0_dp, h_l + z_l - z_star)
        hr_s = max(0.0_dp, h_r + z_r - z_star)

        call hll_flux_1d(hl_s, u_l, v_l, hr_s, u_r, v_r, g, fh, fn, ft)
        f_minus_n = fn + half_g * (h_l * h_l - hl_s * hl_s)
        f_plus_n  = fn + half_g * (h_r * h_r - hr_s * hr_s)

        rh(nx, j)  = rh(nx, j)  - fh * inv_dx
        rhu(nx, j) = rhu(nx, j) - f_minus_n * inv_dx
        rhv(nx, j) = rhv(nx, j) - ft * inv_dx

        rh(1, j)   = rh(1, j)   + fh * inv_dx
        rhu(1, j)  = rhu(1, j)  + f_plus_n * inv_dx
        rhv(1, j)  = rhv(1, j)  + ft * inv_dx
      else
        ! Left reflective wall at i = 1 (exact zero-suction reflective wall momentum flux).
        h_r = max(0.0_dp, h(1, j))
        fn = wall_momentum_flux_1d(h_r, -u(1, j), g)
        rhu(1, j) = rhu(1, j) + fn * inv_dx

        ! Right reflective wall at i = nx.
        h_l = max(0.0_dp, h(nx, j))
        fn = wall_momentum_flux_1d(h_l, u(nx, j), g)
        rhu(nx, j) = rhu(nx, j) - fn * inv_dx
      end if

      ! Centered 2nd-order hydrostatic source term in x (Audusse et al. 2004 eq. 3.12).
      if (second_order) then
        do i = 1, nx
          if (abs(dhx(i, j)) > 0.0_dp .or. abs(dex(i, j)) > 0.0_dp) then
            hm = max(0.0_dp, h(i, j) - 0.5_dp * dhx(i, j))
            hp = max(0.0_dp, h(i, j) + 0.5_dp * dhx(i, j))
            zm = (eta(i, j) - 0.5_dp * dex(i, j)) - hm
            zp = (eta(i, j) + 0.5_dp * dex(i, j)) - hp
            rhu(i, j) = rhu(i, j) + half_g * (hm + hp) * (zm - zp) * inv_dx
          end if
        end do
      end if
    end do

    ! 4. Y-direction hydrostatic-reconstructed HLL fluxes (32-col cache-tiled do concurrent).
    do concurrent (ib = 1:nx:32) local(i_hi, i, j, h_l, e_l, z_l, u_l, v_l, h_r, e_r, z_r, u_r, v_r, &
                                       z_star, hl_s, hr_s, fh, fn, ft, f_minus_n, f_plus_n)
        i_hi = min(nx, ib + 31)
        do j = 1, ny - 1
          do i = ib, i_hi
            h_l = max(0.0_dp, h(i, j)     + 0.5_dp * dhy(i, j))
            e_l = eta(i, j)               + 0.5_dp * dey(i, j)
            z_l = e_l - h_l
            u_l = u(i, j)                 + 0.5_dp * duy(i, j)
            v_l = v(i, j)                 + 0.5_dp * dvy(i, j)

            h_r = max(0.0_dp, h(i, j + 1) - 0.5_dp * dhy(i, j + 1))
            e_r = eta(i, j + 1)           - 0.5_dp * dey(i, j + 1)
            z_r = e_r - h_r
            u_r = u(i, j + 1)             - 0.5_dp * duy(i, j + 1)
            v_r = v(i, j + 1)             - 0.5_dp * dvy(i, j + 1)

            z_star = max(z_l, z_r)
            hl_s = max(0.0_dp, h_l + z_l - z_star)
            hr_s = max(0.0_dp, h_r + z_r - z_star)

            call hll_flux_1d(hl_s, v_l, u_l, hr_s, v_r, u_r, g, fh, fn, ft)

            f_minus_n = fn + half_g * (h_l * h_l - hl_s * hl_s)
            f_plus_n  = fn + half_g * (h_r * h_r - hr_s * hr_s)

            rh(i, j)      = rh(i, j)      - fh * inv_dx
            rhv(i, j)     = rhv(i, j)     - f_minus_n * inv_dx
            rhu(i, j)     = rhu(i, j)     - ft * inv_dx

            rh(i, j + 1)  = rh(i, j + 1)  + fh * inv_dx
            rhv(i, j + 1) = rhv(i, j + 1) + f_plus_n * inv_dx
            rhu(i, j + 1) = rhu(i, j + 1) + ft * inv_dx
          end do
        end do

        ! Y-domain outer boundary faces.
        do i = ib, i_hi
          if (bc_y == SHORE_BC_PERIODIC) then
            h_l = max(0.0_dp, h(i, ny) + 0.5_dp * dhy(i, ny))
            e_l = eta(i, ny)           + 0.5_dp * dey(i, ny)
            z_l = e_l - h_l
            u_l = u(i, ny)             + 0.5_dp * duy(i, ny)
            v_l = v(i, ny)             + 0.5_dp * dvy(i, ny)

            h_r = max(0.0_dp, h(i, 1)  - 0.5_dp * dhy(i, 1))
            e_r = eta(i, 1)            - 0.5_dp * dey(i, 1)
            z_r = e_r - h_r
            u_r = u(i, 1)              - 0.5_dp * duy(i, 1)
            v_r = v(i, 1)              - 0.5_dp * dvy(i, 1)

            z_star = max(z_l, z_r)
            hl_s = max(0.0_dp, h_l + z_l - z_star)
            hr_s = max(0.0_dp, h_r + z_r - z_star)

            call hll_flux_1d(hl_s, v_l, u_l, hr_s, v_r, u_r, g, fh, fn, ft)
            f_minus_n = fn + half_g * (h_l * h_l - hl_s * hl_s)
            f_plus_n  = fn + half_g * (h_r * h_r - hr_s * hr_s)

            rh(i, ny)  = rh(i, ny)  - fh * inv_dx
            rhv(i, ny) = rhv(i, ny) - f_minus_n * inv_dx
            rhu(i, ny) = rhu(i, ny) - ft * inv_dx

            rh(i, 1)   = rh(i, 1)   + fh * inv_dx
            rhv(i, 1)  = rhv(i, 1)  + f_plus_n * inv_dx
            rhu(i, 1)  = rhu(i, 1)  + ft * inv_dx
          else
            h_r = max(0.0_dp, h(i, 1))
            fn = wall_momentum_flux_1d(h_r, -v(i, 1), g)
            rhv(i, 1) = rhv(i, 1) + fn * inv_dx

            h_l = max(0.0_dp, h(i, ny))
            fn = wall_momentum_flux_1d(h_l, v(i, ny), g)
            rhv(i, ny) = rhv(i, ny) - fn * inv_dx
        end if
      end do
    end do

    if (second_order) then
      do concurrent (j = 1:ny, i = 1:nx) local(hm, hp, zm, zp)
        if (abs(dhy(i, j)) > 0.0_dp .or. abs(dey(i, j)) > 0.0_dp) then
          hm = max(0.0_dp, h(i, j) - 0.5_dp * dhy(i, j))
          hp = max(0.0_dp, h(i, j) + 0.5_dp * dhy(i, j))
          zm = (eta(i, j) - 0.5_dp * dey(i, j)) - hm
          zp = (eta(i, j) + 0.5_dp * dey(i, j)) - hp
          rhv(i, j) = rhv(i, j) + half_g * (hm + hp) * (zm - zp) * inv_dx
        end if
      end do
    end if
  end subroutine shore_rhs

  !> Exact non-negative reflective wall normal momentum flux (u_into > 0 flows into wall).
  !> Prevents unphysical mirror-HLL suction when high-Froude flow pulls away from a wall.
  pure real(dp) function wall_momentum_flux_1d(h_w, u_into, g) result(fn)
    real(dp), intent(in) :: h_w, u_into, g
    real(dp) :: c_w, h_star, fh_tmp, ft_tmp

    if (h_w <= SHORE_H_DRY) then
      fn = 0.0_dp
    else if (u_into >= 0.0_dp) then
      call hll_flux_1d(h_w, u_into, 0.0_dp, h_w, -u_into, 0.0_dp, g, fh_tmp, fn, ft_tmp)
      fn = max(0.0_dp, fn)
    else
      c_w = sqrt(g * h_w)
      if (u_into <= -2.0_dp * c_w) then
        fn = 0.0_dp
      else
        h_star = h_w * (1.0_dp + 0.5_dp * u_into / c_w)**2
        fn = 0.5_dp * g * h_star * h_star
      end if
    end if
  end function wall_momentum_flux_1d

  !> Maximum 2D unsplit + dry-bed characteristic wave speed over wet cells.
  pure real(dp) function max_wave_speed(sim) result(smax)
    type(shore_sim_t), intent(in) :: sim
    integer :: i, j
    real(dp) :: u_c, v_c, c_c, s_c

    smax = 0.0_dp
    do j = 1, sim%ny
      do i = 1, sim%nx
        if (sim%h(i, j) > SHORE_H_DRY) then
          call recover_vel(sim%h(i, j), sim%hu(i, j), sim%hv(i, j), u_c, v_c)
          c_c = sqrt(sim%g * sim%h(i, j))
          s_c = abs(u_c) + abs(v_c) + 2.0_dp * c_c
          if (s_c > smax) smax = s_c
        end if
      end do
    end do
  end function max_wave_speed

  !> Single SSP-RK2 (Heun) step of size dt with optional semi-implicit Manning bed friction.
  pure subroutine step_ssprk2(sim, dt)
    type(shore_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: dt
    integer :: i, j, nx, ny
    real(dp) :: u_c, v_c, spd, h_eff, drag, fac

    nx = sim%nx; ny = sim%ny

    ! Stage 1: U1 = U^n + dt * L(U^n)
    call shore_rhs(sim%h, sim%hu, sim%hv, sim%z, nx, ny, sim%dx, sim%g, &
         sim%bc_x, sim%bc_y, sim%second_order, &
         sim%u, sim%v, sim%eta, sim%dhx, sim%dex, sim%dux, sim%dvx, &
         sim%dhy, sim%dey, sim%duy, sim%dvy, sim%rh, sim%rhu, sim%rhv)

    do concurrent (j = 1:ny, i = 1:nx)
      sim%h1(i, j)  = sim%h(i, j)  + dt * sim%rh(i, j)
      sim%hu1(i, j) = sim%hu(i, j) + dt * sim%rhu(i, j)
      sim%hv1(i, j) = sim%hv(i, j) + dt * sim%rhv(i, j)
      if (sim%h1(i, j) <= SHORE_H_DRY) then
        if (sim%h1(i, j) < 0.0_dp) sim%h1(i, j) = 0.0_dp
        sim%hu1(i, j) = 0.0_dp
        sim%hv1(i, j) = 0.0_dp
      end if
    end do

    ! Stage 2: U^{n+1} = 0.5 * U^n + 0.5 * (U1 + dt * L(U1))
    call shore_rhs(sim%h1, sim%hu1, sim%hv1, sim%z, nx, ny, sim%dx, sim%g, &
         sim%bc_x, sim%bc_y, sim%second_order, &
         sim%u, sim%v, sim%eta, sim%dhx, sim%dex, sim%dux, sim%dvx, &
         sim%dhy, sim%dey, sim%duy, sim%dvy, sim%rh, sim%rhu, sim%rhv)

    do j = 1, ny
      do i = 1, nx
        sim%h(i, j)  = 0.5_dp * (sim%h(i, j)  + sim%h1(i, j)  + dt * sim%rh(i, j))
        sim%hu(i, j) = 0.5_dp * (sim%hu(i, j) + sim%hu1(i, j) + dt * sim%rhu(i, j))
        sim%hv(i, j) = 0.5_dp * (sim%hv(i, j) + sim%hv1(i, j) + dt * sim%rhv(i, j))
        if (sim%h(i, j) < 0.0_dp) then
          if (sim%h(i, j) < -1.0e-11_dp) sim%floor_repairs = sim%floor_repairs + 1
          sim%h(i, j) = 0.0_dp
          sim%hu(i, j) = 0.0_dp
          sim%hv(i, j) = 0.0_dp
        else if (sim%h(i, j) <= SHORE_H_DRY) then
          sim%hu(i, j) = 0.0_dp
          sim%hv(i, j) = 0.0_dp
        else if (sim%manning_n > 0.0_dp) then
          ! Semi-implicit Manning bed friction: unconditionally stable, preserves direction.
          call recover_vel(sim%h(i, j), sim%hu(i, j), sim%hv(i, j), u_c, v_c)
          spd = sqrt(u_c * u_c + v_c * v_c)
          h_eff = max(sim%h(i, j), 1.0e-4_dp)
          drag = dt * sim%g * (sim%manning_n * sim%manning_n) * spd / (h_eff**(4.0_dp / 3.0_dp))
          fac = 1.0_dp / (1.0_dp + drag)
          sim%hu(i, j) = sim%hu(i, j) * fac
          sim%hv(i, j) = sim%hv(i, j) * fac
        end if

        if (sim%h(i, j) > 1.0e-3_dp .and. sim%z(i, j) > sim%sea_level) then
          if (sim%h(i, j) > sim%max_h_land(i, j)) sim%max_h_land(i, j) = sim%h(i, j)
          if (sim%z(i, j) - sim%sea_level > sim%max_runup_ever) then
            sim%max_runup_ever = sim%z(i, j) - sim%sea_level
          end if
        end if
      end do
    end do

    sim%sim_time = sim%sim_time + dt
    sim%substeps_total = sim%substeps_total + 1
  end subroutine step_ssprk2

  !> Advance one adaptive CFL SSP-RK2 substep (capped by dt_max if provided).
  pure subroutine shore_step_cfl(sim, dt_used, dt_max)
    type(shore_sim_t), intent(inout) :: sim
    real(dp), intent(out) :: dt_used
    real(dp), intent(in), optional :: dt_max
    real(dp) :: smax, dt_cfl

    smax = max_wave_speed(sim)
    if (smax > 1.0e-10_dp) then
      dt_cfl = sim%cfl * sim%dx / smax
    else
      dt_cfl = sim%cfl * sim%dx
    end if
    if (present(dt_max)) then
      dt_used = min(dt_cfl, dt_max)
    else
      dt_used = dt_cfl
    end if
    call step_ssprk2(sim, dt_used)
    sim%step_count = sim%step_count + 1
    call refresh_shore_vis_cache(sim, update_bed=.false.)
  end subroutine shore_step_cfl

  !> Advance the shoreline solver by exact physical interval dt_target via adaptive CFL substeps.
  pure subroutine shore_step(sim, dt_target)
    type(shore_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: dt_target
    integer, parameter :: MAX_SUBSTEPS = 64
    real(dp) :: rem, smax, dt_sub
    integer :: sub

    if (.not. ieee_is_finite(dt_target)) return
    if (dt_target <= 0.0_dp) return
    rem = dt_target
    do sub = 1, MAX_SUBSTEPS
      if (rem <= 1.0e-14_dp * dt_target) exit
      smax = max_wave_speed(sim)
      if (smax > 1.0e-10_dp) then
        dt_sub = min(rem, sim%cfl * sim%dx / smax)
      else
        dt_sub = rem
      end if
      call step_ssprk2(sim, dt_sub)
      rem = rem - dt_sub
    end do
    sim%step_count = sim%step_count + 1
    call refresh_shore_vis_cache(sim, update_bed=.false.)
  end subroutine shore_step

  !> Preset 1: Emerging dry volcanic island in a resting ocean (lake-at-rest oracle).
  pure subroutine shore_init_island_rest(sim, eta0)
    type(shore_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: eta0
    integer :: i, j
    real(dp) :: x, y, xc, yc, r2, s2, z_val

    call reset_clock(sim)
    sim%sea_level = eta0
    xc = 0.5_dp * sim%lx
    yc = 0.5_dp * sim%ly
    s2 = (0.18_dp * min(sim%lx, sim%ly))**2

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dx
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        r2 = (x - xc)**2 + (y - yc)**2
        ! Emerging central peak (z = eta0 + 0.45 > eta0) + sloping coastal beach on right.
        z_val = (eta0 + 0.45_dp) * exp(-r2 / s2) + &
                max(0.0_dp, (x - 0.80_dp * sim%lx) / (0.20_dp * sim%lx)) * (eta0 + 0.35_dp)
        sim%z(i, j) = z_val
        sim%h(i, j) = max(0.0_dp, eta0 - z_val)
        sim%hu(i, j) = 0.0_dp
        sim%hv(i, j) = 0.0_dp
      end do
    end do
    call refresh_shore_vis_cache(sim, update_bed=.true.)
  end subroutine shore_init_island_rest

  !> Preset 2: 1D Ritter (1892) wet-dry dam break on a flat dry bed (z = 0).
  pure subroutine shore_init_dam_break(sim, h_left, x_dam)
    type(shore_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: h_left, x_dam
    integer :: i, j
    real(dp) :: x

    call reset_clock(sim)
    sim%sea_level = 0.0_dp
    do j = 1, sim%ny
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        sim%z(i, j) = 0.0_dp
        if (x < x_dam) then
          sim%h(i, j) = h_left
        else
          sim%h(i, j) = 0.0_dp
        end if
        sim%hu(i, j) = 0.0_dp
        sim%hv(i, j) = 0.0_dp
      end do
    end do
    call refresh_shore_vis_cache(sim, update_bed=.true.)
  end subroutine shore_init_dam_break

  !> Exact Ritter (1892) analytical dry-bed dam-break depth at (x, t).
  pure real(dp) function shore_ritter_exact(x, t, x_dam, h_left, g) result(h_ex)
    real(dp), intent(in) :: x, t, x_dam, h_left, g
    real(dp) :: c0, xi

    c0 = sqrt(g * h_left)
    if (t <= 0.0_dp) then
      h_ex = merge(h_left, 0.0_dp, x < x_dam)
      return
    end if
    xi = (x - x_dam) / t
    if (xi <= -c0) then
      h_ex = h_left
    else if (xi >= 2.0_dp * c0) then
      h_ex = 0.0_dp
    else
      h_ex = ((2.0_dp * c0 - xi)**2) / (9.0_dp * g)
    end if
  end function shore_ritter_exact

  !> Preset 3: Thacker (1981) 2D parabolic bowl with exact oscillating planar shoreline.
  !> Bottom z(r) = h0 * r^2 / a^2; at t = 0, water surface is tilted plane
  !> eta(x, y, 0) = h0 + (eta_amp * h0 / a^2) * (2*(x-xc) - eta_amp), u = 0, v = omega*eta_amp.
  pure subroutine shore_init_thacker(sim, h0, a_rad, eta_amp)
    type(shore_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: h0, a_rad, eta_amp
    real(dp), allocatable :: h_ex(:, :), u_ex(:, :), v_ex(:, :)
    integer :: i, j
    real(dp) :: x, y, xc, yc, r2

    call reset_clock(sim)
    sim%sea_level = h0
    xc = 0.5_dp * sim%lx
    yc = 0.5_dp * sim%ly

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dx
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        r2 = (x - xc)**2 + (y - yc)**2
        sim%z(i, j) = h0 * r2 / (a_rad * a_rad)
      end do
    end do

    allocate(h_ex(sim%nx, sim%ny), u_ex(sim%nx, sim%ny), v_ex(sim%nx, sim%ny))
    call shore_thacker_exact(sim, 0.0_dp, h0, a_rad, eta_amp, h_ex, u_ex, v_ex)
    sim%h  = h_ex
    sim%hu = h_ex * u_ex
    sim%hv = h_ex * v_ex
    deallocate(h_ex, u_ex, v_ex)
    call refresh_shore_vis_cache(sim, update_bed=.true.)
  end subroutine shore_init_thacker

  !> Exact Thacker (1981, JFM 107:499-508) planar oscillating solution in 2D parabolic bowl.
  pure subroutine shore_thacker_exact(sim, t, h0, a_rad, eta_amp, h_ex, u_ex, v_ex)
    type(shore_sim_t), intent(in) :: sim
    real(dp), intent(in) :: t, h0, a_rad, eta_amp
    real(dp), intent(out) :: h_ex(sim%nx, sim%ny), u_ex(sim%nx, sim%ny), v_ex(sim%nx, sim%ny)
    integer :: i, j
    real(dp) :: omega, ct, st, xc, yc, x, y, dx_c, dy_c, eta_val, h_val

    omega = sqrt(2.0_dp * sim%g * h0) / a_rad
    ct = cos(omega * t)
    st = sin(omega * t)
    xc = 0.5_dp * sim%lx
    yc = 0.5_dp * sim%ly

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dx
      dy_c = y - yc
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        dx_c = x - xc
        eta_val = h0 + (eta_amp * h0 / (a_rad * a_rad)) * &
                  (2.0_dp * dx_c * ct + 2.0_dp * dy_c * st - eta_amp)
        h_val = eta_val - sim%z(i, j)
        if (h_val > 0.0_dp) then
          h_ex(i, j) = h_val
          u_ex(i, j) = -eta_amp * omega * st
          v_ex(i, j) =  eta_amp * omega * ct
        else
          h_ex(i, j) = 0.0_dp
          u_ex(i, j) = 0.0_dp
          v_ex(i, j) = 0.0_dp
        end if
      end do
    end do
  end subroutine shore_thacker_exact

  !> Preset 4: Coastal archipelago & sloping bay hit by a solitary tsunami wave.
  pure subroutine shore_init_coastal_preset(sim)
    type(shore_sim_t), intent(inout) :: sim
    integer :: i, j
    real(dp) :: xn, yn, shelf, headland, bay, island1, island2, z_val, wave_eta, c0

    call reset_clock(sim)
    sim%sea_level = 0.0_dp

    do j = 1, sim%ny
      yn = (real(j, dp) - 0.5_dp) / real(sim%ny, dp)
      do i = 1, sim%nx
        xn = (real(i, dp) - 0.5_dp) / real(sim%nx, dp)
        ! Deep ocean trench on west (xn < 0.45), rising continental slope to dry coast on east.
        shelf = -1.15_dp + 1.65_dp * (0.5_dp + 0.5_dp * tanh((xn - 0.62_dp) / 0.14_dp))
        ! Two coastal headlands framing a low-lying inundation bay around yn = 0.50.
        headland = 0.24_dp * (exp(-((yn - 0.18_dp) / 0.14_dp)**2) + &
                              exp(-((yn - 0.82_dp) / 0.14_dp)**2)) * &
                   max(0.0_dp, (xn - 0.45_dp) / 0.55_dp)
        bay = -0.18_dp * exp(-((yn - 0.50_dp) / 0.17_dp)**2) * &
              exp(-((xn - 0.78_dp) / 0.18_dp)**2)
        ! Two offshore volcanic islands creating diffraction & lee-side wrap-around run-up.
        island1 = 1.38_dp * exp(-((xn - 0.44_dp)**2 / 0.0055_dp + (yn - 0.36_dp)**2 / 0.0090_dp))
        island2 = 1.25_dp * exp(-((xn - 0.50_dp)**2 / 0.0040_dp + (yn - 0.70_dp)**2 / 0.0065_dp))
        z_val = shelf + headland + bay + island1 + island2
        sim%z(i, j) = z_val

        ! Offshore eastward-propagating solitary tsunami crest (h_eq + eta_wave) with shallow-water u.
        wave_eta = 0.36_dp * exp(-((xn - 0.18_dp) / 0.055_dp)**2) * &
                   (0.75_dp + 0.25_dp * cos(2.0_dp * PI_DP * (yn - 0.5_dp)))
        if (z_val < 0.0_dp) then
          sim%h(i, j) = max(0.0_dp, -z_val + wave_eta)
          c0 = sqrt(sim%g * max(0.1_dp, -z_val))
          sim%hu(i, j) = sim%h(i, j) * (wave_eta / max(0.25_dp, -z_val)) * c0
          sim%hv(i, j) = 0.0_dp
        else
          sim%h(i, j) = 0.0_dp
          sim%hu(i, j) = 0.0_dp
          sim%hv(i, j) = 0.0_dp
        end if
      end do
    end do
    call refresh_shore_vis_cache(sim, update_bed=.true.)
  end subroutine shore_init_coastal_preset

  !> Preset 5: Real-topography coastal run-up from a resampled elevation grid elev_in(nx, ny).
  !> Maps the top ~30% of elevation to dry coastal land (z > 0) and bottom ~70% to ocean (z < 0),
  !> launching an offshore tsunami surge from the deepest side toward the dry shoreline.
  pure subroutine shore_init_terrain(sim, elev_in, wave_amp, nodata, preserve_sea_level)
    type(shore_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: elev_in(sim%nx, sim%ny)
    real(dp), intent(in), optional :: wave_amp
    real(sp), intent(in), optional :: nodata
    logical, intent(in), optional :: preserve_sea_level
    integer :: i, j
    real(dp) :: emin, emax, span, z_val, xn, yn, amp, wave_eta, c0, mean_w, mean_e, ev, sc_sl
    logical :: ocean_on_west, has_nd, keep_sl, first_v
    real(sp) :: nd_val

    call reset_clock(sim)
    sim%sea_level = 0.0_dp
    amp = 0.34_dp
    if (present(wave_amp)) amp = max(0.02_dp, min(0.8_dp, wave_amp))
    has_nd = present(nodata)
    nd_val = -9999.0_sp
    if (has_nd) nd_val = nodata
    keep_sl = .false.
    if (present(preserve_sea_level)) keep_sl = preserve_sea_level

    emin = 0.0_dp; emax = 1.0_dp; first_v = .true.
    do j = 1, sim%ny
      do i = 1, sim%nx
        if (ieee_is_finite(elev_in(i, j))) then
          if ((.not. has_nd) .or. abs(elev_in(i, j) - nd_val) > 1.0e-3_sp) then
            ev = real(elev_in(i, j), dp)
            if (first_v) then
              emin = ev; emax = ev; first_v = .false.
            else
              emin = min(emin, ev); emax = max(emax, ev)
            end if
          end if
        end if
      end do
    end do
    span = max(1.0e-6_dp, emax - emin)
    sc_sl = 1.0_dp / max(1.0e-6_dp, max(abs(emin), abs(emax)))

    ! Detect which side (west vs east) is deeper ocean (debug-sNaN safe).
    mean_w = 0.0_dp; mean_e = 0.0_dp
    do j = 1, sim%ny
      ev = emin
      if (ieee_is_finite(elev_in(1, j))) then
        if ((.not. has_nd) .or. abs(elev_in(1, j) - nd_val) > 1.0e-3_sp) ev = real(elev_in(1, j), dp)
      end if
      mean_w = mean_w + ev
      ev = emin
      if (ieee_is_finite(elev_in(sim%nx, j))) then
        if ((.not. has_nd) .or. abs(elev_in(sim%nx, j) - nd_val) > 1.0e-3_sp) ev = real(elev_in(sim%nx, j), dp)
      end if
      mean_e = mean_e + ev
    end do
    ocean_on_west = (mean_w <= mean_e)

    do j = 1, sim%ny
      yn = (real(j, dp) - 0.5_dp) / real(sim%ny, dp)
      do i = 1, sim%nx
        xn = (real(i, dp) - 0.5_dp) / real(sim%nx, dp)
        ev = emin
        if (ieee_is_finite(elev_in(i, j))) then
          if ((.not. has_nd) .or. abs(elev_in(i, j) - nd_val) > 1.0e-3_sp) ev = real(elev_in(i, j), dp)
        end if
        if (keep_sl .and. emin < 0.0_dp .and. emax > 0.0_dp) then
          ! Preserve exact z = 0 m coastline while normalizing depth/relief to [-1.1, +1.1].
          z_val = ev * sc_sl * 1.10_dp
        else
          ! Map [emin..emax] -> [-1.10 .. +0.48] so ~70% is ocean (z<0) and ~30% is dry coast (z>0).
          z_val = -1.10_dp + 1.58_dp * ((ev - emin) / span)
        end if
        sim%z(i, j) = z_val

        if (ocean_on_west) then
          wave_eta = amp * exp(-((xn - 0.16_dp) / 0.06_dp)**2) * &
                     (0.80_dp + 0.20_dp * cos(2.0_dp * PI_DP * (yn - 0.5_dp)))
        else
          wave_eta = amp * exp(-((xn - 0.84_dp) / 0.06_dp)**2) * &
                     (0.80_dp + 0.20_dp * cos(2.0_dp * PI_DP * (yn - 0.5_dp)))
        end if

        if (z_val < 0.0_dp) then
          sim%h(i, j) = max(0.0_dp, -z_val + wave_eta)
          c0 = sqrt(sim%g * max(0.1_dp, -z_val))
          if (ocean_on_west) then
            sim%hu(i, j) =  sim%h(i, j) * (wave_eta / max(0.25_dp, -z_val)) * c0
          else
            sim%hu(i, j) = -sim%h(i, j) * (wave_eta / max(0.25_dp, -z_val)) * c0
          end if
          sim%hv(i, j) = 0.0_dp
        else
          sim%h(i, j) = 0.0_dp
          sim%hu(i, j) = 0.0_dp
          sim%hv(i, j) = 0.0_dp
        end if
      end do
    end do
    call refresh_shore_vis_cache(sim, update_bed=.true.)
  end subroutine shore_init_terrain

  !> Inject a fresh offshore tsunami surge (for interactive 'v' key).
  pure subroutine shore_inject_wave(sim)
    type(shore_sim_t), intent(inout) :: sim
    integer :: i, j
    real(dp) :: xn, yn, bump, c0

    do j = 1, sim%ny
      yn = (real(j, dp) - 0.5_dp) / real(sim%ny, dp)
      do i = 1, sim%nx
        xn = (real(i, dp) - 0.5_dp) / real(sim%nx, dp)
        if (sim%z(i, j) < sim%sea_level) then
          bump = 0.28_dp * exp(-((xn - 0.15_dp) / 0.055_dp)**2) * &
                 (0.8_dp + 0.2_dp * sin(PI_DP * yn))
          sim%h(i, j) = sim%h(i, j) + bump
          c0 = sqrt(sim%g * max(0.1_dp, sim%h(i, j)))
          sim%hu(i, j) = sim%hu(i, j) + bump * c0
        end if
      end do
    end do
    call refresh_shore_vis_cache(sim, update_bed=.false.)
  end subroutine shore_inject_wave

  !> Interactive splash/wave impulse at normalized grid coords (gx, gy) in [0, 1].
  pure subroutine shore_stir(sim, gx, gy, strength)
    type(shore_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, strength
    integer :: i, j
    real(dp) :: cx, cy, r2, s2, bump, x, y

    cx = max(0.05_dp, min(0.95_dp, real(gx, dp))) * sim%lx
    cy = (1.0_dp - max(0.05_dp, min(0.95_dp, real(gy, dp)))) * sim%ly
    s2 = (0.06_dp * min(sim%lx, sim%ly))**2

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dx
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        r2 = (x - cx)**2 + (y - cy)**2
        if (r2 < 9.0_dp * s2) then
          bump = 0.25_dp * abs(real(strength, dp)) * exp(-r2 / s2)
          sim%h(i, j) = sim%h(i, j) + bump
          sim%hu(i, j) = sim%hu(i, j) + 0.4_dp * bump * sqrt(sim%g * max(0.1_dp, sim%h(i, j)))
        end if
      end do
    end do
    call refresh_shore_vis_cache(sim, update_bed=.false.)
  end subroutine shore_stir

  !> Refresh preallocated topography and surface-gradient render caches (zero per-frame allocs).
  pure subroutine refresh_shore_vis_cache(sim, update_bed)
    type(shore_sim_t), intent(inout) :: sim
    logical, intent(in) :: update_bed
    integer :: nx, ny, i0, j0, im, ip, jm, jp
    real(dp) :: inv2dx, u_c, v_c

    nx = sim%nx; ny = sim%ny
    if (nx <= 0 .or. ny <= 0 .or. (.not. allocated(sim%gzx))) return
    inv2dx = 1.0_dp / max(1.0e-12_dp, 2.0_dp * sim%dx)
    if (update_bed) then
      do concurrent (j0 = 1:ny, i0 = 1:nx) local(im, ip, jm, jp)
        im = max(1, i0 - 1); ip = min(nx, i0 + 1)
        jm = max(1, j0 - 1); jp = min(ny, j0 + 1)
        sim%gzx(i0, j0) = (sim%z(ip, j0) - sim%z(im, j0)) * inv2dx
        sim%gzy(i0, j0) = (sim%z(i0, jp) - sim%z(i0, jm)) * inv2dx
      end do
    end if
    do concurrent (j0 = 1:ny, i0 = 1:nx) local(im, ip, jm, jp, u_c, v_c)
      im = max(1, i0 - 1); ip = min(nx, i0 + 1)
      jm = max(1, j0 - 1); jp = min(ny, j0 + 1)
      if (sim%h(i0, j0) > SHORE_H_DRY) then
        call recover_vel(sim%h(i0, j0), sim%hu(i0, j0), sim%hv(i0, j0), u_c, v_c)
        sim%spd_g(i0, j0) = sqrt(u_c * u_c + v_c * v_c)
      else
        sim%spd_g(i0, j0) = 0.0_dp
      end if
      sim%gex(i0, j0) = ((sim%h(ip, j0) + sim%z(ip, j0)) - (sim%h(im, j0) + sim%z(im, j0))) * inv2dx
      sim%gey(i0, j0) = ((sim%h(i0, jp) + sim%z(i0, jp)) - (sim%h(i0, jm) + sim%z(i0, jm))) * inv2dx
    end do
  end subroutine refresh_shore_vis_cache

  !> Exact double-precision pairwise diagnostics (zero 2D heap allocations).
  pure subroutine shore_diagnostics(sim, diag)
    type(shore_sim_t), intent(in) :: sim
    type(shore_diag_t), intent(out) :: diag
    integer :: i, j, nx, ny
    real(dp) :: cell_area, u_c, v_c, spd, h_c, eta_c
    real(dp) :: row_ke(sim%nx), row_pe(sim%nx), col_ke(sim%ny), col_pe(sim%ny)

    nx = sim%nx; ny = sim%ny
    cell_area = sim%dx * sim%dx

    diag%mass = pairwise_sum2d_dp(sim%h) * cell_area
    diag%min_h = minval(sim%h)
    diag%max_h = maxval(sim%h)
    diag%max_eta = -1.0e30_dp
    diag%max_speed = 0.0_dp
    diag%max_runup_z = 0.0_dp
    diag%wet_cells = 0
    diag%dry_cells = 0
    diag%inundated_cells = 0
    diag%floor_repairs = sim%floor_repairs

    do j = 1, ny
      do i = 1, nx
        h_c = sim%h(i, j)
        if (h_c > SHORE_H_DRY) then
          diag%wet_cells = diag%wet_cells + 1
          call recover_vel(h_c, sim%hu(i, j), sim%hv(i, j), u_c, v_c)
          spd = sqrt(u_c * u_c + v_c * v_c)
          if (spd > diag%max_speed) diag%max_speed = spd
          eta_c = h_c + sim%z(i, j)
          if (eta_c > diag%max_eta) diag%max_eta = eta_c
          row_ke(i) = 0.5_dp * h_c * (u_c * u_c + v_c * v_c)
          row_pe(i) = 0.5_dp * sim%g * h_c * h_c + sim%g * h_c * sim%z(i, j)
          if (h_c > 1.0e-3_dp .and. sim%z(i, j) > sim%sea_level) then
            diag%inundated_cells = diag%inundated_cells + 1
            if (sim%z(i, j) - sim%sea_level > diag%max_runup_z) then
              diag%max_runup_z = sim%z(i, j) - sim%sea_level
            end if
          end if
        else
          diag%dry_cells = diag%dry_cells + 1
          row_ke(i) = 0.0_dp
          row_pe(i) = 0.0_dp
        end if
      end do
      col_ke(j) = pairwise_sum_dp(row_ke, 1, nx)
      col_pe(j) = pairwise_sum_dp(row_pe, 1, nx)
    end do

    if (diag%wet_cells == 0) diag%max_eta = sim%sea_level
    diag%ke = pairwise_sum_dp(col_ke, 1, ny) * cell_area
    diag%pe = pairwise_sum_dp(col_pe, 1, ny) * cell_area
    diag%energy = diag%ke + diag%pe
  end subroutine shore_diagnostics

  !> Render 2D coastal run-up field into [0, 1] scalar for OKLab phosphor themes:
  !> dry land shows subtle topographic contours (0.04..0.24), ocean waves glow (0.28..0.88),
  !> and active wet-over-dry inundation surge flares brightly (0.78..1.00) at the shoreline.
  pure subroutine shore_display_field(sim, out_f)
    type(shore_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_f(sim%nx, sim%ny)
    integer :: i, j, im, ip, jm, jp
    real(dp) :: h_c, z_c, eta_c, val, dzdx, dzdy, hill, cont, u_c, v_c, spd
    logical :: is_shore

    do j = 1, sim%ny
      jm = max(1, j - 1); jp = min(sim%ny, j + 1)
      do i = 1, sim%nx
        im = max(1, i - 1); ip = min(sim%nx, i + 1)
        h_c = sim%h(i, j)
        z_c = sim%z(i, j) - sim%sea_level

        if (h_c <= 2.0e-3_dp) then
          ! Dry land: gentle 2.5D topographic relief + faint elevation contour bands.
          dzdx = (sim%z(ip, j) - sim%z(im, j)) / (2.0_dp * sim%dx)
          dzdy = (sim%z(i, jp) - sim%z(i, jm)) / (2.0_dp * sim%dx)
          hill = max(0.0_dp, min(1.0_dp, 0.55_dp - 0.18_dp * dzdx + 0.14_dp * dzdy))
          cont = abs(sin(PI_DP * z_c * 9.0_dp))
          val = 0.04_dp + 0.14_dp * max(0.0_dp, min(1.0_dp, z_c * 1.6_dp)) * hill + &
                0.05_dp * (1.0_dp - cont**6)
        else
          eta_c = (h_c + sim%z(i, j)) - sim%sea_level
          call recover_vel(h_c, sim%hu(i, j), sim%hv(i, j), u_c, v_c)
          spd = sqrt(u_c * u_c + v_c * v_c)
          ! Detect wet/dry shoreline frontier cell for luminous breaker/foam edge.
          is_shore = (sim%h(im, j) <= 2.0e-3_dp .or. sim%h(ip, j) <= 2.0e-3_dp .or. &
                      sim%h(i, jm) <= 2.0e-3_dp .or. sim%h(i, jp) <= 2.0e-3_dp)
          if (z_c > 0.0_dp) then
            ! Active overland coastal inundation (bright incandescent flood tongue).
            val = 0.72_dp + 0.28_dp * tanh(2.5_dp * h_c + 0.35_dp * spd)
          else
            ! Ocean water: deep ambient base + luminous wave crest + 2.5D wave-slope highlight.
            dzdx = ((sim%h(ip, j) + sim%z(ip, j)) - (sim%h(im, j) + sim%z(im, j))) / (2.0_dp * sim%dx)
            dzdy = ((sim%h(i, jp) + sim%z(i, jp)) - (sim%h(i, jm) + sim%z(i, jm))) / (2.0_dp * sim%dx)
            hill = max(-0.18_dp, min(0.28_dp, -0.35_dp * dzdx + 0.22_dp * dzdy))
            val = 0.28_dp + 0.48_dp * tanh(2.8_dp * max(-0.25_dp, eta_c) + 0.22_dp * spd) + hill
          end if
          if (is_shore) val = min(1.0_dp, val + 0.22_dp)
        end if
        out_f(i, sim%ny - j + 1) = real(max(0.0_dp, min(1.0_dp, val)), sp)
      end do
    end do
  end subroutine shore_display_field

  !> Direct 24-bit RGB coastal bathymetry, hillshaded terrain, wet-sand inundation
  !> watermark, sunlit ocean wave glints, and foaming tsunami bore renderer.
  pure subroutine shore_render_rgb(sim, disp_prof, rgb, w_px, h_px)
    type(shore_sim_t), intent(in) :: sim
    integer, intent(in) :: disp_prof, w_px, h_px
    integer, intent(out) :: rgb(3, w_px, h_px)
    integer :: nx, ny, px, py, i0, i1, j0, j1
    real(dp) :: fx, fy, gx, gy, wx, wy, w00, w10, w01, w11
    real(dp) :: h_b, z_b, eta_b, wm_b, spd_b
    real(dp) :: dzdx, dzdy, hill, cont, z_n, wet_k, dep_k, foam, crest, glint, caust
    real(dp) :: cr, cg, cb, br, bg, bb, scan_m

    nx = sim%nx; ny = sim%ny
    do concurrent (py = 1:h_px, px = 1:w_px) &
         local(fy, gy, j0, j1, wy, scan_m, fx, gx, i0, i1, wx, w00, w10, w01, w11, &
               h_b, z_b, eta_b, wm_b, spd_b, dzdx, dzdy, hill, cont, z_n, wet_k, &
               dep_k, foam, crest, glint, caust, cr, cg, cb, br, bg, bb)
      fy = 1.0_dp - (real(py, dp) - 0.5_dp) / real(max(1, h_px), dp)
      gy = max(1.0_dp, min(real(ny, dp), fy * real(ny, dp) + 0.5_dp))
      j0 = max(1, min(ny, int(gy))); j1 = min(ny, j0 + 1); wy = gy - real(j0, dp)
      scan_m = 1.0_dp
      if (disp_prof == DISPLAY_CRT .and. mod(py, 2) == 0) scan_m = 0.86_dp
      if (disp_prof == DISPLAY_VECTOR) scan_m = 1.12_dp

      fx = (real(px, dp) - 0.5_dp) / real(max(1, w_px), dp)
      gx = max(1.0_dp, min(real(nx, dp), fx * real(nx, dp) + 0.5_dp))
      i0 = max(1, min(nx, int(gx))); i1 = min(nx, i0 + 1); wx = gx - real(i0, dp)
      w00 = (1.0_dp - wx) * (1.0_dp - wy)
      w10 = wx            * (1.0_dp - wy)
      w01 = (1.0_dp - wx) * wy
      w11 = wx            * wy

      h_b   = w00*sim%h(i0,j0) + w10*sim%h(i1,j0) + w01*sim%h(i0,j1) + w11*sim%h(i1,j1)
      z_b   = (w00*sim%z(i0,j0) + w10*sim%z(i1,j0) + w01*sim%z(i0,j1) + w11*sim%z(i1,j1)) - sim%sea_level
      wm_b  = w00*sim%max_h_land(i0,j0) + w10*sim%max_h_land(i1,j0) + &
              w01*sim%max_h_land(i0,j1) + w11*sim%max_h_land(i1,j1)
      spd_b = w00*sim%spd_g(i0,j0) + w10*sim%spd_g(i1,j0) + w01*sim%spd_g(i0,j1) + w11*sim%spd_g(i1,j1)

      if (h_b <= 3.0e-3_dp) then
        ! Dry coastal terrain: C0-smooth hillshaded sand -> forest -> ridge -> volcanic crest.
        dzdx = w00*sim%gzx(i0,j0) + w10*sim%gzx(i1,j0) + w01*sim%gzx(i0,j1) + w11*sim%gzx(i1,j1)
        dzdy = w00*sim%gzy(i0,j0) + w10*sim%gzy(i1,j0) + w01*sim%gzy(i0,j1) + w11*sim%gzy(i1,j1)
        hill = max(0.55_dp, min(1.38_dp, 0.96_dp - 0.55_dp * dzdx + 0.42_dp * dzdy))
        z_n = max(0.0_dp, min(1.0_dp, z_b * 1.9_dp))
        if (z_n < 0.16_dp) then
          br = 205.0_dp - 135.0_dp * (z_n / 0.16_dp)
          bg = 186.0_dp -  72.0_dp * (z_n / 0.16_dp)
          bb = 142.0_dp -  76.0_dp * (z_n / 0.16_dp)
        else if (z_n < 0.62_dp) then
          br =  70.0_dp +  52.0_dp * ((z_n - 0.16_dp) / 0.46_dp)
          bg = 114.0_dp -   8.0_dp * ((z_n - 0.16_dp) / 0.46_dp)
          bb =  66.0_dp +  22.0_dp * ((z_n - 0.16_dp) / 0.46_dp)
        else
          br = 122.0_dp +  76.0_dp * ((z_n - 0.62_dp) / 0.38_dp)
          bg = 106.0_dp +  92.0_dp * ((z_n - 0.62_dp) / 0.38_dp)
          bb =  88.0_dp + 114.0_dp * ((z_n - 0.62_dp) / 0.38_dp)
        end if
        cont = abs(sin(PI_DP * z_b * 10.0_dp))
        if (cont < 0.08_dp) hill = hill * 0.86_dp
        if (wm_b > 0.004_dp) then
          wet_k = min(1.0_dp, wm_b * 12.0_dp)
          br = br * (1.0_dp - 0.42_dp * wet_k) + 24.0_dp * wet_k
          bg = bg * (1.0_dp - 0.34_dp * wet_k) + 34.0_dp * wet_k
          bb = bb * (1.0_dp - 0.24_dp * wet_k) + 46.0_dp * wet_k
        end if
        cr = br * hill; cg = bg * hill; cb = bb * hill
      else
        eta_b = h_b + z_b
        dzdx = w00*sim%gex(i0,j0) + w10*sim%gex(i1,j0) + w01*sim%gex(i0,j1) + w11*sim%gex(i1,j1)
        dzdy = w00*sim%gey(i0,j0) + w10*sim%gey(i1,j0) + w01*sim%gey(i0,j1) + w11*sim%gey(i1,j1)
        glint = max(0.0_dp, -0.60_dp * dzdx + 0.45_dp * dzdy)
        if (z_b > 0.0_dp) then
          foam = min(1.0_dp, 0.38_dp + 0.62_dp * tanh(2.4_dp * h_b + 0.45_dp * spd_b))
          cr =  42.0_dp + 195.0_dp * foam + 35.0_dp * glint
          cg = 148.0_dp + 102.0_dp * foam + 35.0_dp * glint
          cb = 188.0_dp +  67.0_dp * foam + 30.0_dp * glint
        else
          dep_k = max(0.0_dp, min(1.0_dp, -z_b / 1.05_dp))
          crest = max(0.0_dp, min(1.0_dp, tanh(2.8_dp * max(0.0_dp, eta_b))))
          foam = max(0.0_dp, min(1.0_dp, 0.55_dp * crest + 0.35_dp * max(0.0_dp, spd_b - 0.6_dp) * (1.0_dp - dep_k)))
          ! Optical sunlight caustics focused onto shallow seafloor by wave-surface curvature.
          caust = max(0.0_dp, 1.0_dp - dep_k) * &
                  max(0.0_dp, 0.55_dp * sin(18.0_dp * fx + 9.0_dp * dzdx + 2.4_dp * sim%sim_time) * &
                              cos(16.0_dp * fy + 9.0_dp * dzdy - 1.9_dp * sim%sim_time) + &
                              0.45_dp * max(0.0_dp, crest - 0.15_dp))
          caust = caust * caust * (1.0_dp - foam)
          cr =  28.0_dp * (1.0_dp - dep_k) +  10.0_dp * dep_k + 150.0_dp * foam + 95.0_dp * glint + 48.0_dp * caust
          cg = 148.0_dp * (1.0_dp - dep_k) +  36.0_dp * dep_k + 102.0_dp * foam + 90.0_dp * glint + 78.0_dp * caust
          cb = 176.0_dp * (1.0_dp - dep_k) +  82.0_dp * dep_k +  78.0_dp * foam + 80.0_dp * glint + 64.0_dp * caust
        end if
      end if

      if (disp_prof == DISPLAY_LCD) then
        cr = cr + 8.0_dp; cg = cg + 10.0_dp; cb = cb + 14.0_dp
      end if
      rgb(1, px, py) = max(0, min(255, nint(cr * scan_m)))
      rgb(2, px, py) = max(0, min(255, nint(cg * scan_m)))
      rgb(3, px, py) = max(0, min(255, nint(cb * scan_m)))
    end do
  end subroutine shore_render_rgb

  !> Deterministic 32-bit raw IEEE bit checksum of h, hu, hv.
  pure integer(i64) function shore_checksum(sim) result(crc)
    type(shore_sim_t), intent(in) :: sim
    integer(i64) :: c1, c2, c3
    c1 = bit_checksum_dp(sim%h)
    c2 = bit_checksum_dp(sim%hu)
    c3 = bit_checksum_dp(sim%hv)
    crc = iand(ieor(c1, ieor(ishft(c2, 1), ishft(c3, 2))), 4294967295_i64)
  end function shore_checksum

end module swirltran_shoreline
