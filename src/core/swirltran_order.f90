!> Wave 65 observed-order verification suite and noise-floor receipt (issue #120).
!>
!> Provides a unified, terminal-free convergence-order table across swirltran's
!> solver families (Trixi.jl / Athena++ style) plus a perturbation noise-floor
!> receipt (SpeedyWeather.jl style) for non-bitwise backends (FMA contraction,
!> threaded reductions, or GPU offload).
module swirltran_order
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_grid, only: BC_PERIODIC, mac_grid_t, grid_init, grid_destroy, compute_divergence
  use swirltran_swe, only: swe_sim_t, swe_init, swe_destroy, swe_step
  use swirltran_vorticity, only: arakawa_jacobian_dp
  use swirltran_particles, only: particle_cloud_t, particles_init, particles_destroy, particles_step_psi
  use swirltran_euler, only: EULER_BC_PERIODIC, EULER_RECON_MUSCL, EULER_RECON_WENO5Z, &
       euler_sim_t, euler_init, euler_destroy, euler_set_order, &
       euler_init_shu_vortex, euler_step, euler_shu_vortex_exact
  use swirltran_euler3d, only: EULER3D_BC_PERIODIC, euler3d_sim_t, &
       euler3d_init, euler3d_destroy, euler3d_step
  use swirltran_mhd, only: MHD_BC_PERIODIC, mhd_sim_t, &
       mhd_init, mhd_destroy, mhd_init_alfven, mhd_step, mhd_alfven_exact
  use swirltran_mhd3d, only: mhd3d_t, mhd3d_init, mhd3d_destroy, &
       mhd3d_init_alfven, mhd3d_step, mhd3d_suggest_dt, mhd3d_alfven_exact
  use swirltran_lbm, only: LBM_BC_PERIODIC, lbm_sim_t, lbm_init, lbm_destroy, &
       lbm_init_taylor_green, lbm_step, lbm_kinetic_energy
  use swirltran_sphere_swe, only: SPHERE_RADIUS_M, SPHERE_GRAV, sphere_swe_t, &
       sphere_swe_init, sphere_swe_destroy, sphere_swe_init_williamson2, &
       sphere_swe_step, sphere_swe_williamson2_exact
  use swirltran_gyre, only: GYRE_FORCING_STOMMEL, gyre_sim_t, gyre_init, &
       gyre_destroy, gyre_init_stommel_oracle, gyre_step, gyre_stommel_exact_psi
  implicit none
  private

  public :: ORDER_NUM_FAMILIES, order_row_t
  public :: order_family_name, order_run_family, order_run_all
  public :: noise_floor_check_dp

  integer, parameter :: ORDER_NUM_FAMILIES = 12
  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: order_row_t
    character(len=20) :: family = ''
    character(len=36) :: test_case = ''
    integer :: n_res = 0
    integer :: res(3) = 0
    real(dp) :: l1_err(3) = 0.0_dp
    real(dp) :: linf_err(3) = 0.0_dp
    real(dp) :: ratio_last = 0.0_dp
    real(dp) :: obs_order = 0.0_dp
    real(dp) :: min_order = 0.0_dp
    logical :: passed = .false.
  end type order_row_t

contains

  pure function order_family_name(idx) result(name)
    integer, intent(in) :: idx
    character(len=20) :: name
    select case (idx)
    case (1);  name = 'mac'
    case (2);  name = 'swe'
    case (3);  name = 'vorticity'
    case (4);  name = 'particles'
    case (5);  name = 'euler2d_muscl'
    case (6);  name = 'euler2d_weno5'
    case (7);  name = 'euler3d'
    case (8);  name = 'mhd2d'
    case (9);  name = 'mhd3d'
    case (10); name = 'lbm2d'
    case (11); name = 'sphere_swe'
    case (12); name = 'gyre'
    case default; name = ''
    end select
  end function order_family_name

  pure function lower_ascii(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: k, ic
    do k = 1, len(s)
      ic = iachar(s(k:k))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        out(k:k) = achar(ic + 32)
      else
        out(k:k) = s(k:k)
      end if
    end do
  end function lower_ascii

  !> Run the observed-order convergence check for one named solver family.
  subroutine order_run_family(family, row, st)
    character(len=*), intent(in) :: family
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    character(len=32) :: key

    st = status_ok()
    key = adjustl(lower_ascii(trim(family)))
    select case (trim(key))
    case ('mac')
      call run_order_mac(row, st)
    case ('swe')
      call run_order_swe(row, st)
    case ('vorticity', 'arakawa')
      call run_order_vorticity(row, st)
    case ('particles', 'drifters')
      call run_order_particles(row, st)
    case ('euler2d', 'euler2d_muscl', 'euler')
      call run_order_euler2d(EULER_RECON_MUSCL, 'euler2d_muscl', 1.75_dp, row, st)
    case ('euler2d_weno5', 'weno5')
      call run_order_euler2d(EULER_RECON_WENO5Z, 'euler2d_weno5', 3.50_dp, row, st)
    case ('euler3d')
      call run_order_euler3d(row, st)
    case ('mhd2d', 'mhd')
      call run_order_mhd2d(row, st)
    case ('mhd3d')
      call run_order_mhd3d(row, st)
    case ('lbm2d', 'lbm')
      call run_order_lbm2d(row, st)
    case ('sphere_swe', 'williamson2')
      call run_order_sphere_swe(row, st)
    case ('gyre', 'stommel')
      call run_order_gyre(row, st)
    case default
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown solver family "' // trim(family) // &
           '". Expected one of: mac, swe, vorticity, particles, euler2d_muscl, ' // &
           'euler2d_weno5, euler3d, mhd2d, mhd3d, lbm2d, sphere_swe, gyre, or all')
    end select
  end subroutine order_run_family

  !> Run all registered solver families and populate rows(1:ORDER_NUM_FAMILIES).
  subroutine order_run_all(rows, n_out, st)
    type(order_row_t), intent(out) :: rows(:)
    integer, intent(out) :: n_out
    type(status_t), intent(out) :: st
    integer :: k

    st = status_ok()
    n_out = 0
    if (size(rows) < ORDER_NUM_FAMILIES) then
      st = status_fail(STAT_INVALID_ARG, 'order_run_all: output rows array too small')
      return
    end if
    do k = 1, ORDER_NUM_FAMILIES
      call order_run_family(trim(order_family_name(k)), rows(k), st)
      if (.not. status_is_ok(st)) return
      n_out = k
    end do
  end subroutine order_run_all

  !> Perturbation noise-floor receipt (SpeedyWeather.jl style) for non-bitwise
  !> backends such as FMA contraction, threaded reductions, or GPU offload.
  !> Passes when all arrays are finite, ref_spread > 0, and candidate difference
  !> from reference stays within factor * ref_spread (default factor = 2.0).
  pure subroutine noise_floor_check_dp(ref_vals, pert_vals, cand_vals, n, &
       ref_spread, cand_diff, passed, factor_opt)
    integer, intent(in) :: n
    real(dp), intent(in) :: ref_vals(n), pert_vals(n), cand_vals(n)
    real(dp), intent(out) :: ref_spread, cand_diff
    logical, intent(out) :: passed
    real(dp), intent(in), optional :: factor_opt
    real(dp) :: fac, d_p, d_c
    integer :: i

    fac = 2.0_dp
    if (present(factor_opt)) fac = factor_opt
    ref_spread = 0.0_dp
    cand_diff = 0.0_dp
    passed = .false.
    if (n < 1 .or. (.not. ieee_is_finite(fac)) .or. fac <= 0.0_dp) return

    do i = 1, n
      if (.not. ieee_is_finite(ref_vals(i)) .or. &
          .not. ieee_is_finite(pert_vals(i)) .or. &
          .not. ieee_is_finite(cand_vals(i))) return
      d_p = abs(pert_vals(i) - ref_vals(i))
      d_c = abs(cand_vals(i) - ref_vals(i))
      if (d_p > ref_spread) ref_spread = d_p
      if (d_c > cand_diff) cand_diff = d_c
    end do

    if (cand_diff == 0.0_dp) then
      passed = .true.
    else if (ref_spread > 0.0_dp) then
      passed = (cand_diff <= fac * ref_spread)
    else
      passed = .false.
    end if
  end subroutine noise_floor_check_dp

  pure subroutine finalize_row(row, min_ord, max_ratio_opt)
    type(order_row_t), intent(inout) :: row
    real(dp), intent(in) :: min_ord
    real(dp), intent(in), optional :: max_ratio_opt
    integer :: k
    real(dp) :: e_prev, e_cur

    row%min_order = min_ord
    k = row%n_res
    if (k < 2) then
      row%ratio_last = 1.0_dp; row%obs_order = 0.0_dp; row%passed = .false.; return
    end if
    e_prev = row%l1_err(k - 1)
    e_cur  = row%l1_err(k)
    if ((.not. ieee_is_finite(e_prev)) .or. (.not. ieee_is_finite(e_cur)) .or. &
        e_prev <= 1.0e-30_dp .or. e_cur <= 0.0_dp) then
      row%ratio_last = 1.0_dp; row%obs_order = 0.0_dp; row%passed = .false.; return
    end if
    row%ratio_last = e_cur / e_prev
    row%obs_order = -log(row%ratio_last) / log(2.0_dp)
    if (present(max_ratio_opt)) then
      row%passed = (row%ratio_last <= max_ratio_opt .and. row%obs_order >= min_ord)
    else
      row%passed = (row%obs_order >= min_ord)
    end if
  end subroutine finalize_row

  ! 1. MAC staggered divergence operator MMS (periodic [0, 2*pi]^2).
  subroutine run_order_mac(row, st)
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    type(mac_grid_t) :: g
    integer, parameter :: NS(3) = [16, 32, 64]
    integer :: ir, n, i, j
    real(dp) :: dx, x, y, ex, d_val, l1, linf
    real(sp), allocatable :: div_f(:, :)

    st = status_ok()
    row%family = 'mac'
    row%test_case = 'MAC divergence MMS'
    row%n_res = 3
    row%res = NS
    do ir = 1, 3
      n = NS(ir)
      dx = 2.0_dp * PI_DP / real(n, dp)
      call grid_init(g, n, n, real(dx, sp), BC_PERIODIC, st)
      if (.not. status_is_ok(st)) return
      do j = 1, n
        y = (real(j, dp) - 0.5_dp) * dx
        do i = 0, n
          x = real(i, dp) * dx
          g%u(i, j) = real(sin(x) * cos(y), sp)
        end do
      end do
      do j = 0, n
        y = real(j, dp) * dx
        do i = 1, n
          x = (real(i, dp) - 0.5_dp) * dx
          g%v(i, j) = real(cos(x) * sin(y), sp)
        end do
      end do
      allocate(div_f(n, n))
      call compute_divergence(g%u, g%v, g%mask, div_f, n, n, real(dx, sp))
      l1 = 0.0_dp; linf = 0.0_dp
      do j = 1, n
        y = (real(j, dp) - 0.5_dp) * dx
        do i = 1, n
          x = (real(i, dp) - 0.5_dp) * dx
          ex = 2.0_dp * cos(x) * cos(y)
          d_val = abs(real(div_f(i, j), dp) - ex)
          l1 = l1 + d_val
          if (d_val > linf) linf = d_val
        end do
      end do
      row%l1_err(ir) = l1 / real(n * n, dp)
      row%linf_err(ir) = linf
      deallocate(div_f)
      call grid_destroy(g)
    end do
    call finalize_row(row, 1.85_dp)
  end subroutine run_order_mac

  ! 2. Rotating SWE Sadourny C-grid RK4 temporal self-convergence (4, 8, 16 steps).
  subroutine run_order_swe(row, st)
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    type(swe_sim_t) :: s4, s8, s16, s32
    integer :: ir, k, nsteps
    real(dp) :: t_end, dt, err_l1, err_li

    st = status_ok()
    row%family = 'swe'
    row%test_case = 'Sadourny SWE RK4 temporal'
    row%n_res = 3
    row%res = [4, 8, 16]
    t_end = 0.04_dp

    call init_swe_wave(s4, st);  if (.not. status_is_ok(st)) return
    call init_swe_wave(s8, st);  if (.not. status_is_ok(st)) return
    call init_swe_wave(s16, st); if (.not. status_is_ok(st)) return
    call init_swe_wave(s32, st); if (.not. status_is_ok(st)) return

    do ir = 1, 4
      select case (ir)
      case (1); nsteps = 4
      case (2); nsteps = 8
      case (3); nsteps = 16
      case default; nsteps = 32
      end select
      dt = t_end / real(nsteps, dp)
      select case (ir)
      case (1); s4%dt = dt
      case (2); s8%dt = dt
      case (3); s16%dt = dt
      case default; s32%dt = dt
      end select
      do k = 1, nsteps
        select case (ir)
        case (1); call swe_step(s4)
        case (2); call swe_step(s8)
        case (3); call swe_step(s16)
        case default; call swe_step(s32)
        end select
      end do
    end do

    call diff_2d(s4%h, s32%h, 16, 16, err_l1, err_li)
    row%l1_err(1) = err_l1; row%linf_err(1) = err_li
    call diff_2d(s8%h, s32%h, 16, 16, err_l1, err_li)
    row%l1_err(2) = err_l1; row%linf_err(2) = err_li
    call diff_2d(s16%h, s32%h, 16, 16, err_l1, err_li)
    row%l1_err(3) = err_l1; row%linf_err(3) = err_li

    call swe_destroy(s4); call swe_destroy(s8)
    call swe_destroy(s16); call swe_destroy(s32)
    call finalize_row(row, 3.60_dp)
  end subroutine run_order_swe

  subroutine init_swe_wave(sim, st)
    type(swe_sim_t), intent(out) :: sim
    type(status_t), intent(out) :: st
    integer :: i, j
    real(dp) :: x, y, kk

    call swe_init(sim, 16, 16, 1.0_dp, 1.0_dp, 9.81_dp, 1.0_dp, 0.0_dp, 0.01_dp, st)
    if (.not. status_is_ok(st)) return
    kk = 2.0_dp * PI_DP / sim%lx
    do j = 1, 16
      y = (real(j, dp) - 0.5_dp) * sim%dx
      do i = 1, 16
        x = (real(i, dp) - 0.5_dp) * sim%dx
        sim%h(i, j) = 1.0_dp + 0.05_dp * sin(kk * x) * cos(kk * y)
        sim%u(i, j) = 0.02_dp * cos(kk * x)
        sim%v(i, j) = -0.02_dp * sin(kk * y)
      end do
    end do
  end subroutine init_swe_wave

  ! 3. Arakawa (1966) Jacobian spatial convergence.
  subroutine run_order_vorticity(row, st)
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    integer, parameter :: NS(3) = [16, 32, 64]
    integer :: ir, n, i, j
    real(dp) :: h, x, y, ex, d_val, l1, linf
    real(dp), allocatable :: psi(:, :), zeta(:, :), jac(:, :)

    st = status_ok()
    row%family = 'vorticity'
    row%test_case = 'Arakawa Jacobian 2nd order'
    row%n_res = 3
    row%res = NS
    do ir = 1, 3
      n = NS(ir)
      h = 2.0_dp * PI_DP / real(n, dp)
      allocate(psi(n, n), zeta(n, n), jac(n, n))
      do j = 1, n
        y = real(j - 1, dp) * h
        do i = 1, n
          x = real(i - 1, dp) * h
          psi(i, j)  = sin(x) * cos(y) + 0.5_dp * sin(2.0_dp * x + y)
          zeta(i, j) = cos(x + 2.0_dp * y)
        end do
      end do
      call arakawa_jacobian_dp(psi, zeta, n, n, h, jac)
      l1 = 0.0_dp; linf = 0.0_dp
      do j = 1, n
        y = real(j - 1, dp) * h
        do i = 1, n
          x = real(i - 1, dp) * h
          ex = (cos(x) * cos(y) + cos(2.0_dp * x + y)) * (-2.0_dp * sin(x + 2.0_dp * y)) - &
               (-sin(x) * sin(y) + 0.5_dp * cos(2.0_dp * x + y)) * (-sin(x + 2.0_dp * y))
          d_val = abs(jac(i, j) - ex)
          l1 = l1 + d_val
          if (d_val > linf) linf = d_val
        end do
      end do
      row%l1_err(ir) = l1 / real(n * n, dp)
      row%linf_err(ir) = linf
      deallocate(psi, zeta, jac)
    end do
    call finalize_row(row, 1.85_dp)
  end subroutine run_order_vorticity

  ! 4. RK2 Lagrangian particle drifters solid-body rotation (60, 120, 240 steps).
  subroutine run_order_particles(row, st)
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    type(particle_cloud_t) :: cloud
    integer, parameter :: NS(3) = [60, 120, 240]
    integer, parameter :: NG = 48
    real(dp) :: psi(NG, NG), h, xc, yc, x, y, dt_d, x0, y0, r0, err
    integer :: ir, i, j, s

    st = status_ok()
    row%family = 'particles'
    row%test_case = 'RK2 drifter 2*pi orbit'
    row%n_res = 3
    row%res = NS
    h = 1.0_dp / real(NG, dp)
    xc = 0.5_dp * real(NG + 1, dp) * h
    yc = 0.5_dp * real(NG + 1, dp) * h
    do j = 1, NG
      y = real(j, dp) * h
      do i = 1, NG
        x = real(i, dp) * h
        psi(i, j) = 0.5_dp * ((x - xc)**2 + (y - yc)**2)
      end do
    end do

    do ir = 1, 3
      call particles_init(cloud, 1, NG, NG, 7_i64, max_age=0)
      r0 = 0.22_dp * real(NG, dp)
      x0 = 0.5_dp * real(NG + 1, dp) + r0
      y0 = 0.5_dp * real(NG + 1, dp)
      cloud%x(1) = x0; cloud%y(1) = y0
      cloud%x_prev(1) = x0; cloud%y_prev(1) = y0
      dt_d = 2.0_dp * PI_DP / real(NS(ir), dp)
      do s = 1, NS(ir)
        call particles_step_psi(cloud, psi, NG, NG, h, dt_d, periodic=.false., respawn=.false.)
      end do
      err = hypot(cloud%x(1) - x0, cloud%y(1) - y0)
      row%l1_err(ir) = err
      row%linf_err(ir) = err
      call particles_destroy(cloud)
    end do
    call finalize_row(row, 1.85_dp)
  end subroutine run_order_particles

  ! 5 & 6. 2D Euler Shu (1998) isentropic vortex (MUSCL-HLLC & WENO5-Z).
  subroutine run_order_euler2d(recon_kind, fam_name, min_ord, row, st)
    integer, intent(in) :: recon_kind
    character(len=*), intent(in) :: fam_name
    real(dp), intent(in) :: min_ord
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    type(euler_sim_t) :: sim
    integer, parameter :: NS(3) = [16, 32, 64]
    integer :: ir, n, i, j
    real(dp) :: x, y, r_ex, u_ex, v_ex, p_ex, l1, linf, d_val

    st = status_ok()
    row%family = fam_name
    if (recon_kind == EULER_RECON_WENO5Z) then
      row%test_case = '2D Euler WENO5-Z Shu vortex'
    else
      row%test_case = '2D Euler MUSCL-HLLC Shu vortex'
    end if
    row%n_res = 3
    row%res = NS
    do ir = 1, 3
      n = NS(ir)
      call euler_init(sim, n, n, 10.0_dp, 10.0_dp, 1.4_dp, &
           EULER_BC_PERIODIC, EULER_BC_PERIODIC, st)
      if (.not. status_is_ok(st)) return
      if (recon_kind == EULER_RECON_WENO5Z) call euler_set_order(sim, 5)
      call euler_init_shu_vortex(sim, 5.0_dp)
      call euler_step(sim, 1.0_dp)
      l1 = 0.0_dp; linf = 0.0_dp
      do j = 1, n
        y = (real(j, dp) - 0.5_dp) * sim%dy
        do i = 1, n
          x = (real(i, dp) - 0.5_dp) * sim%dx
          call euler_shu_vortex_exact(x, y, sim%sim_time, sim%lx, sim%ly, sim%gamma, 5.0_dp, &
               r_ex, u_ex, v_ex, p_ex)
          d_val = abs(sim%rho(i, j) - r_ex)
          l1 = l1 + d_val
          if (d_val > linf) linf = d_val
        end do
      end do
      row%l1_err(ir) = l1 / real(n * n, dp)
      row%linf_err(ir) = linf
      call euler_destroy(sim)
    end do
    call finalize_row(row, min_ord)
  end subroutine run_order_euler2d

  ! 7. 3D Euler oblique small-amplitude entropy wave (issue #120).
  subroutine run_order_euler3d(row, st)
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    type(euler3d_sim_t) :: sim
    integer, parameter :: NS(3) = [8, 16, 32]
    real(dp), parameter :: AMP = 1.0e-4_dp, GAM = 1.4_dp
    integer :: ir, n, i, j, k
    real(dp) :: x, y, z, ph, r_ex, p0, inv_gm1, d_val, l1, linf

    st = status_ok()
    row%family = 'euler3d'
    row%test_case = '3D Euler oblique entropy wave'
    row%n_res = 3
    row%res = NS
    p0 = 1.0_dp / GAM
    inv_gm1 = 1.0_dp / (GAM - 1.0_dp)
    do ir = 1, 3
      n = NS(ir)
      call euler3d_init(sim, n, n, n, 1.0_dp, 1.0_dp, 1.0_dp, GAM, &
           EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, st)
      if (.not. status_is_ok(st)) return
      do k = 1, n
        z = (real(k, dp) - 0.5_dp) / real(n, dp)
        do j = 1, n
          y = (real(j, dp) - 0.5_dp) / real(n, dp)
          do i = 1, n
            x = (real(i, dp) - 0.5_dp) / real(n, dp)
            ph = 2.0_dp * PI_DP * (x + y + z)
            r_ex = 1.0_dp + AMP * sin(ph)
            sim%rho(i, j, k) = r_ex
            sim%mx(i, j, k)  = r_ex
            sim%my(i, j, k)  = r_ex
            sim%mz(i, j, k)  = r_ex
            sim%en(i, j, k)  = p0 * inv_gm1 + 1.5_dp * r_ex
          end do
        end do
      end do
      call euler3d_step(sim, 1.0_dp / 3.0_dp)
      l1 = 0.0_dp; linf = 0.0_dp
      do k = 1, n
        z = (real(k, dp) - 0.5_dp) / real(n, dp)
        do j = 1, n
          y = (real(j, dp) - 0.5_dp) / real(n, dp)
          do i = 1, n
            x = (real(i, dp) - 0.5_dp) / real(n, dp)
            ph = 2.0_dp * PI_DP * (x + y + z - 3.0_dp * sim%sim_time)
            r_ex = 1.0_dp + AMP * sin(ph)
            d_val = abs(sim%rho(i, j, k) - r_ex)
            l1 = l1 + d_val
            if (d_val > linf) linf = d_val
          end do
        end do
      end do
      row%l1_err(ir) = l1 / real(n * n * n, dp)
      row%linf_err(ir) = linf
      call euler3d_destroy(sim)
    end do
    call finalize_row(row, 1.00_dp, max_ratio_opt=0.50_dp)
  end subroutine run_order_euler3d

  ! 8. 2.5D Flux-CT MHD oblique circularly polarized Alfven wave.
  subroutine run_order_mhd2d(row, st)
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    type(mhd_sim_t) :: sim
    integer, parameter :: NS(3) = [16, 32, 64]
    integer :: ir, n, i, j
    real(dp) :: x, y, r_e, vx_e, vy_e, vz_e, p_e, bx_e, by_e, bz_e, d_val, l1, linf

    st = status_ok()
    row%family = 'mhd2d'
    row%test_case = '2.5D Flux-CT oblique Alfven'
    row%n_res = 3
    row%res = NS
    do ir = 1, 3
      n = NS(ir)
      call mhd_init(sim, n, n, sqrt(2.0_dp), sqrt(2.0_dp), &
           5.0_dp / 3.0_dp, MHD_BC_PERIODIC, MHD_BC_PERIODIC, st)
      if (.not. status_is_ok(st)) return
      call mhd_init_alfven(sim)
      call mhd_step(sim, 0.5_dp)
      l1 = 0.0_dp; linf = 0.0_dp
      do j = 1, n
        y = (real(j, dp) - 0.5_dp) * sim%dy
        do i = 1, n
          x = (real(i, dp) - 0.5_dp) * sim%dx
          call mhd_alfven_exact(x, y, sim%sim_time, r_e, vx_e, vy_e, vz_e, p_e, bx_e, by_e, bz_e)
          d_val = abs(sim%bz(i, j) - bz_e)
          l1 = l1 + d_val
          if (d_val > linf) linf = d_val
        end do
      end do
      row%l1_err(ir) = l1 / real(n * n, dp)
      row%linf_err(ir) = linf
      call mhd_destroy(sim)
    end do
    call finalize_row(row, 1.60_dp)
  end subroutine run_order_mhd2d

  ! 9. 3D Flux-CT MHD circularly polarized Alfven wave (along x).
  subroutine run_order_mhd3d(row, st)
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    type(mhd3d_t) :: sim
    integer, parameter :: NS(3) = [8, 16, 32]
    integer :: ir, n, i
    real(dp) :: t_tgt, dt, x, by_e, bz_e, vy_e, vz_e, d_val, l1, linf

    st = status_ok()
    row%family = 'mhd3d'
    row%test_case = '3D Flux-CT Alfven wave'
    row%n_res = 3
    row%res = NS
    t_tgt = 0.16_dp
    do ir = 1, 3
      n = NS(ir)
      call mhd3d_init(sim, n, 4, 4, 1.0_dp, 0.25_dp, 0.25_dp, 5.0_dp / 3.0_dp, st)
      if (.not. status_is_ok(st)) return
      call mhd3d_init_alfven(sim)
      do while (sim%sim_time < t_tgt - 1.0e-12_dp)
        dt = min(mhd3d_suggest_dt(sim, 0.35_dp), t_tgt - sim%sim_time)
        call mhd3d_step(sim, dt, .true.)
      end do
      l1 = 0.0_dp; linf = 0.0_dp
      do i = 1, n
        x = (real(i, dp) - 0.5_dp) * sim%dx
        call mhd3d_alfven_exact(x, sim%sim_time, sim%lx, by_e, bz_e, vy_e, vz_e)
        d_val = abs(0.5_dp * (sim%byf(i, 1, 2) + sim%byf(i, 2, 2)) - by_e)
        l1 = l1 + d_val
        if (d_val > linf) linf = d_val
      end do
      row%l1_err(ir) = l1 / real(n, dp)
      row%linf_err(ir) = linf
      call mhd3d_destroy(sim)
    end do
    call finalize_row(row, 0.90_dp)
  end subroutine run_order_mhd3d

  ! 10. 2D D2Q9 LBM Taylor-Green vortex viscous decay rate.
  subroutine run_order_lbm2d(row, st)
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    type(lbm_sim_t) :: sim
    integer, parameter :: NS(3) = [16, 32, 64]
    real(dp), parameter :: TAU = 0.80_dp, U0 = 0.02_dp
    integer :: ir, n, s, nsteps
    real(dp) :: nu, k2, ke0, ke1, ke_ex, rel_e

    st = status_ok()
    row%family = 'lbm2d'
    row%test_case = '2D D2Q9 LBM Taylor-Green'
    row%n_res = 3
    row%res = NS
    nu = (TAU - 0.5_dp) / 3.0_dp
    do ir = 1, 3
      n = NS(ir)
      call lbm_init(sim, n, n, TAU, LBM_BC_PERIODIC, st, thermal_on=.false.)
      if (.not. status_is_ok(st)) return
      call lbm_init_taylor_green(sim, U0)
      ke0 = lbm_kinetic_energy(sim)
      ! Fixed diffusive time t_diff = nu * k^2 * nsteps -> nsteps scales as n^2.
      nsteps = (n / 16) * (n / 16) * 20
      do s = 1, nsteps
        call lbm_step(sim)
      end do
      ke1 = lbm_kinetic_energy(sim)
      k2 = 2.0_dp * (2.0_dp * PI_DP / real(n, dp))**2
      ke_ex = ke0 * exp(-2.0_dp * nu * k2 * real(nsteps, dp))
      rel_e = abs(ke1 - ke_ex) / max(1.0e-30_dp, ke_ex)
      row%l1_err(ir) = rel_e
      row%linf_err(ir) = rel_e
      call lbm_destroy(sim)
    end do
    call finalize_row(row, 1.60_dp)
  end subroutine run_order_lbm2d

  ! 11. 1-layer spherical SWE Williamson-2 geostrophic balance (24 -> 48 nlat).
  subroutine run_order_sphere_swe(row, st)
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    type(sphere_swe_t) :: sim
    integer, parameter :: NLONS(2) = [48, 96]
    integer, parameter :: NLATS(2) = [24, 48]
    integer :: ir, i, j
    real(dp) :: u0, h0, h_ex, u_ex, v_ex, w_j, l1, wsum, linf, d_val

    st = status_ok()
    row%family = 'sphere_swe'
    row%test_case = 'Spherical SWE Williamson-2'
    row%n_res = 2
    row%res(1:2) = NLATS
    u0 = 2.0_dp * PI_DP * SPHERE_RADIUS_M / (12.0_dp * 86400.0_dp)
    h0 = 2.94e4_dp / SPHERE_GRAV
    do ir = 1, 2
      call sphere_swe_init(sim, NLONS(ir), NLATS(ir), st)
      if (.not. status_is_ok(st)) return
      call sphere_swe_init_williamson2(sim)
      call sphere_swe_step(sim, 21600.0_dp)
      l1 = 0.0_dp; wsum = 0.0_dp; linf = 0.0_dp
      do j = 1, sim%nlat
        w_j = sim%dmu_c(j)
        call sphere_swe_williamson2_exact(sim%lat_c(j), u0, h0, h_ex, u_ex, v_ex)
        do i = 1, sim%nlon
          d_val = abs(sim%h(i, j) - h_ex) / h_ex
          l1 = l1 + w_j * d_val
          wsum = wsum + w_j
          if (d_val > linf) linf = d_val
        end do
      end do
      row%l1_err(ir) = l1 / max(1.0e-30_dp, wsum)
      row%linf_err(ir) = linf
      call sphere_swe_destroy(sim)
    end do
    call finalize_row(row, 1.85_dp)
  end subroutine run_order_sphere_swe

  ! 12. Stommel (1948) steady analytical ocean gyre convergence.
  subroutine run_order_gyre(row, st)
    type(order_row_t), intent(out) :: row
    type(status_t), intent(out) :: st
    type(gyre_sim_t) :: sim
    integer, parameter :: NS(3) = [16, 32, 64]
    integer :: ir, n, s
    real(dp), allocatable :: psi_ref(:, :)
    real(dp) :: nrm_ref, err_l1, err_li

    st = status_ok()
    row%family = 'gyre'
    row%test_case = 'Stommel 1948 exact gyre'
    row%n_res = 3
    row%res = NS
    do ir = 1, 3
      n = NS(ir)
      call gyre_init(sim, n, n, PI_DP, 10.0_dp, 1.5_dp, 0.0_dp, 2.0_dp, 0.025_dp, st, &
           forcing_kind=GYRE_FORCING_STOMMEL, nonlinear=.false.)
      if (.not. status_is_ok(st)) return
      call gyre_init_stommel_oracle(sim)
      do s = 1, 240
        call gyre_step(sim)
      end do
      allocate(psi_ref(n, n))
      call gyre_stommel_exact_psi(sim, psi_ref)
      nrm_ref = max(1.0e-30_dp, maxval(abs(psi_ref)))
      call diff_2d(sim%psi, psi_ref, n, n, err_l1, err_li)
      row%l1_err(ir) = err_l1 / nrm_ref
      row%linf_err(ir) = err_li / nrm_ref
      deallocate(psi_ref)
      call gyre_destroy(sim)
    end do
    call finalize_row(row, 1.70_dp)
  end subroutine run_order_gyre

  pure subroutine diff_2d(a, b, nx, ny, l1, linf)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: a(nx, ny), b(nx, ny)
    real(dp), intent(out) :: l1, linf
    integer :: i, j
    real(dp) :: d

    l1 = 0.0_dp; linf = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        d = abs(a(i, j) - b(i, j))
        l1 = l1 + d
        if (d > linf) linf = d
      end do
    end do
    l1 = l1 / real(max(1, nx * ny), dp)
  end subroutine diff_2d

end module swirltran_order
