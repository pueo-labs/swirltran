!> Wave 43 solver: 2D Compressible Ideal/Resistive MHD with Constrained Transport (Kernel K22).
!>
!> Solves the conservative 2.5D compressible magnetohydrodynamic equations:
!>   d/dt [rho, rho*u, rho*v, rho*w, E, Bx, By, Bz]^T + d/dx F(U) + d/dy G(U) = 0
!> with ideal-gas closure p = (gamma - 1) * (E - 0.5*rho*|u|^2 - 0.5*|B|^2),
!> total pressure p_T = p + 0.5*|B|^2, and optional Ohmic resistivity eta.
!>
!> Numerics:
!>   - Staggered face-centered magnetic fields bx_f(nx+1, ny) and by_f(nx, ny+1)
!>     evolved via Evans-Hawley (1988) / Toth (2000) Flux-CT corner EMF Ez so
!>     discrete div_h(B) = 0 is preserved to machine precision (~1e-15).
!>   - 2nd-order primitive MUSCL reconstruction (generalized minmod limiter)
!>     with positivity fallback to 1st-order if rho <= 0 or p <= 0.
!>   - HLLE approximate MHD Riemann solver using fast magnetosonic wave speeds.
!>   - 2nd-order SSP-RK2 (Heun) time integration under strict 2D unsplit MHD CFL.
!>   - Energy-conserving Ohmic resistive Poynting flux E_res x B for reconnection.
!>   - Presets: Orszag-Tang (1979) vortex, Harris double current-sheet magnetic
!>     reconnection, Brio-Wu (1988) MHD shock tube, and Toth (2000) oblique
!>     circularly polarized Alfven wave (exact nonlinear oracle).
!>   - Preallocated zero-churn 24-bit RGB magnetoplasma + incandescent |Jz|
!>     current-sheet + magnetic-field LIC renderer.
module swirltran_mhd
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum_dp, bit_checksum_dp
  use swirltran_palette, only: palette_lut_t, DISPLAY_OLED, DISPLAY_CRT, &
       DISPLAY_VECTOR, DISPLAY_LCD
  implicit none
  private

  public :: MHD_BC_PERIODIC, MHD_BC_OUTFLOW
  public :: MHD_PRESET_ORSZAG, MHD_PRESET_RECONNECTION, MHD_PRESET_BRIOWU, MHD_PRESET_ALFVEN
  public :: MHD_VIEW_PLASMA, MHD_VIEW_CURRENT, MHD_VIEW_BMAG, MHD_VIEW_DENSITY
  public :: mhd_sim_t, mhd_diag_t
  public :: mhd_init, mhd_destroy
  public :: mhd_init_orszag_tang, mhd_init_reconnection, mhd_init_brio_wu, &
            mhd_init_alfven, mhd_init_preset
  public :: mhd_apply_solar_kp
  public :: mhd_step, mhd_step_cfl, mhd_pulse, mhd_stir
  public :: mhd_diagnostics, mhd_display_field, mhd_render_rgb, mhd_checksum
  public :: mhd_alfven_exact
  public :: mhd_preset_from_name, mhd_preset_name, mhd_view_name
  public :: mhd_bench_ldx, mhd_bench_init_sp, mhd_bench_step_sp, mhd_bench_step_pencil_sp

  integer, parameter :: MHD_BC_PERIODIC = 0
  integer, parameter :: MHD_BC_OUTFLOW  = 1

  integer, parameter :: MHD_PRESET_ORSZAG       = 1
  integer, parameter :: MHD_PRESET_RECONNECTION = 2
  integer, parameter :: MHD_PRESET_BRIOWU       = 3
  integer, parameter :: MHD_PRESET_ALFVEN       = 4

  integer, parameter :: MHD_VIEW_PLASMA  = 1
  integer, parameter :: MHD_VIEW_CURRENT = 2
  integer, parameter :: MHD_VIEW_BMAG    = 3
  integer, parameter :: MHD_VIEW_DENSITY = 4

  real(dp), parameter :: PI_DP       = 3.14159265358979323846_dp
  real(dp), parameter :: MHD_RHO_MIN = 1.0e-8_dp
  real(dp), parameter :: MHD_P_MIN   = 1.0e-8_dp
  integer,  parameter :: MHD_MAX_DIM = 2048

  type :: mhd_sim_t
    integer :: nx = 0
    integer :: ny = 0
    real(dp) :: lx = 1.0_dp
    real(dp) :: ly = 1.0_dp
    real(dp) :: dx = 0.01_dp
    real(dp) :: dy = 0.01_dp
    real(dp) :: gamma = 5.0_dp / 3.0_dp
    real(dp) :: eta = 0.0_dp
    real(dp) :: cfl = 0.40_dp
    real(dp) :: sim_time = 0.0_dp
    real(dp) :: lim_theta = 1.3_dp
    real(dp) :: solar_kp = -1.0_dp
    integer :: bc_x = MHD_BC_PERIODIC
    integer :: bc_y = MHD_BC_PERIODIC
    integer :: preset_kind = MHD_PRESET_ORSZAG
    integer :: view_mode = MHD_VIEW_PLASMA
    integer :: step_count = 0
    integer :: substeps_total = 0
    integer :: floor_repairs = 0
    ! Conserved cell-centered variables (rho, mx, my, mz, en, bx, by, bz).
    real(dp), allocatable :: rho(:, :), mx(:, :), my(:, :), mz(:, :)
    real(dp), allocatable :: en(:, :), bx(:, :), by(:, :), bz(:, :)
    ! Staggered face-centered magnetic fields: bx_f(nx+1, ny), by_f(nx, ny+1).
    real(dp), allocatable :: bx_f(:, :), by_f(:, :)
    ! Preallocated SSP-RK2 stage copies.
    real(dp), allocatable :: rho1(:, :), mx1(:, :), my1(:, :), mz1(:, :)
    real(dp), allocatable :: en1(:, :), bz1(:, :)
    real(dp), allocatable :: bxf1(:, :), byf1(:, :)
    ! Preallocated primitive + MUSCL slope workspaces.
    real(dp), allocatable :: wr(:, :), wu(:, :), wv(:, :), ww(:, :), wp(:, :)
    real(dp), allocatable :: wbx(:, :), wby(:, :), wbz(:, :)
    real(dp), allocatable :: sxr(:, :), sxu(:, :), sxv(:, :), sxw(:, :), sxp(:, :), sxby(:, :), sxbz(:, :)
    real(dp), allocatable :: syr(:, :), syu(:, :), syv(:, :), syw(:, :), syp(:, :), sybx(:, :), sybz(:, :)
    ! Preallocated cell flux-divergence RHS and face/corner EMFs.
    real(dp), allocatable :: fr(:, :), fmx(:, :), fmy(:, :), fmz(:, :), fen(:, :), fbz(:, :)
    real(dp), allocatable :: ez_x(:, :), ez_y(:, :), ez_c(:, :)
    ! Preallocated visualization cache (0 B/frame during rendering).
    real(dp), allocatable :: vis_jz(:, :), vis_bmag(:, :), vis_rho(:, :)
    real(dp), allocatable :: vis_bx(:, :), vis_by(:, :)
    real(dp) :: vis_jzmax = 1.0_dp
    real(dp) :: vis_bmax = 1.0_dp
    real(dp) :: vis_rhomin = 0.0_dp
    real(dp) :: vis_rhomax = 1.0_dp
  end type mhd_sim_t

  type :: mhd_diag_t
    real(dp) :: mass = 0.0_dp
    real(dp) :: mom_x = 0.0_dp
    real(dp) :: mom_y = 0.0_dp
    real(dp) :: energy = 0.0_dp
    real(dp) :: ke = 0.0_dp
    real(dp) :: mag_energy = 0.0_dp
    real(dp) :: int_energy = 0.0_dp
    real(dp) :: max_div_b = 0.0_dp
    real(dp) :: max_div_b_rel = 0.0_dp
    real(dp) :: max_jz = 0.0_dp
    real(dp) :: max_b = 0.0_dp
    real(dp) :: min_rho = 0.0_dp
    real(dp) :: max_rho = 0.0_dp
    real(dp) :: min_p = 0.0_dp
    real(dp) :: max_alfven_m = 0.0_dp
    integer :: floor_repairs = 0
  end type mhd_diag_t

contains

  pure subroutine reset_clock(sim)
    type(mhd_sim_t), intent(inout) :: sim
    sim%sim_time = 0.0_dp
    sim%step_count = 0
    sim%substeps_total = 0
    sim%floor_repairs = 0
  end subroutine reset_clock

  pure subroutine mhd_init(sim, nx, ny, lx, ly, gamma_in, bc_x, bc_y, st, eta)
    type(mhd_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny, bc_x, bc_y
    real(dp), intent(in) :: lx, ly, gamma_in
    type(status_t), intent(out) :: st
    real(dp), intent(in), optional :: eta

    st = status_ok()
    if (nx < 8 .or. ny < 4 .or. nx > MHD_MAX_DIM .or. ny > MHD_MAX_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'mhd_init: grid must be in [8..2048] x [4..2048]')
      return
    end if
    if (.not. ieee_is_finite(lx) .or. .not. ieee_is_finite(ly)) then
      st = status_fail(STAT_INVALID_ARG, 'mhd_init: domain lengths must be positive finite')
      return
    end if
    if (lx <= 0.0_dp .or. ly <= 0.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'mhd_init: domain lengths must be positive finite')
      return
    end if
    if (.not. ieee_is_finite(gamma_in)) then
      st = status_fail(STAT_INVALID_ARG, 'mhd_init: gamma must be in (1.01, 3.0]')
      return
    end if
    if (gamma_in <= 1.01_dp .or. gamma_in > 3.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'mhd_init: gamma must be in (1.01, 3.0]')
      return
    end if
    if (bc_x /= MHD_BC_PERIODIC .and. bc_x /= MHD_BC_OUTFLOW) then
      st = status_fail(STAT_INVALID_ARG, 'mhd_init: invalid bc_x code')
      return
    end if
    if (bc_y /= MHD_BC_PERIODIC .and. bc_y /= MHD_BC_OUTFLOW) then
      st = status_fail(STAT_INVALID_ARG, 'mhd_init: invalid bc_y code')
      return
    end if
    if (present(eta)) then
      if (.not. ieee_is_finite(eta)) then
        st = status_fail(STAT_INVALID_ARG, 'mhd_init: eta must be finite non-negative')
        return
      end if
      if (eta < 0.0_dp .or. eta > 0.25_dp) then
        st = status_fail(STAT_INVALID_ARG, 'mhd_init: eta must be in [0, 0.25]')
        return
      end if
      sim%eta = eta
    else
      sim%eta = 0.0_dp
    end if

    sim%nx = nx
    sim%ny = ny
    sim%lx = lx
    sim%ly = ly
    sim%dx = lx / real(nx, dp)
    sim%dy = ly / real(ny, dp)
    sim%gamma = gamma_in
    sim%bc_x = bc_x
    sim%bc_y = bc_y
    sim%cfl = 0.40_dp
    sim%lim_theta = 1.3_dp
    sim%view_mode = MHD_VIEW_PLASMA
    sim%solar_kp = -1.0_dp
    call reset_clock(sim)

    allocate(sim%rho(nx, ny), sim%mx(nx, ny), sim%my(nx, ny), sim%mz(nx, ny))
    allocate(sim%en(nx, ny), sim%bx(nx, ny), sim%by(nx, ny), sim%bz(nx, ny))
    allocate(sim%bx_f(nx + 1, ny), sim%by_f(nx, ny + 1))
    allocate(sim%rho1(nx, ny), sim%mx1(nx, ny), sim%my1(nx, ny), sim%mz1(nx, ny))
    allocate(sim%en1(nx, ny), sim%bz1(nx, ny))
    allocate(sim%bxf1(nx + 1, ny), sim%byf1(nx, ny + 1))

    allocate(sim%wr(nx, ny), sim%wu(nx, ny), sim%wv(nx, ny), sim%ww(nx, ny), sim%wp(nx, ny))
    allocate(sim%wbx(nx, ny), sim%wby(nx, ny), sim%wbz(nx, ny))
    allocate(sim%sxr(nx, ny), sim%sxu(nx, ny), sim%sxv(nx, ny), sim%sxw(nx, ny), &
             sim%sxp(nx, ny), sim%sxby(nx, ny), sim%sxbz(nx, ny))
    allocate(sim%syr(nx, ny), sim%syu(nx, ny), sim%syv(nx, ny), sim%syw(nx, ny), &
             sim%syp(nx, ny), sim%sybx(nx, ny), sim%sybz(nx, ny))
    allocate(sim%fr(nx, ny), sim%fmx(nx, ny), sim%fmy(nx, ny), sim%fmz(nx, ny), &
             sim%fen(nx, ny), sim%fbz(nx, ny))
    allocate(sim%ez_x(nx + 1, ny), sim%ez_y(nx, ny + 1), sim%ez_c(nx + 1, ny + 1))
    allocate(sim%vis_jz(nx, ny), sim%vis_bmag(nx, ny), sim%vis_rho(nx, ny))
    allocate(sim%vis_bx(nx, ny), sim%vis_by(nx, ny))

    sim%rho = 1.0_dp; sim%mx = 0.0_dp; sim%my = 0.0_dp; sim%mz = 0.0_dp
    sim%bx = 0.0_dp; sim%by = 0.0_dp; sim%bz = 0.0_dp
    sim%bx_f = 0.0_dp; sim%by_f = 0.0_dp
    sim%en = 1.0_dp / (sim%gamma - 1.0_dp)
    sim%rho1 = sim%rho; sim%mx1 = 0.0_dp; sim%my1 = 0.0_dp; sim%mz1 = 0.0_dp
    sim%en1 = sim%en; sim%bz1 = 0.0_dp; sim%bxf1 = 0.0_dp; sim%byf1 = 0.0_dp
    sim%ez_x = 0.0_dp; sim%ez_y = 0.0_dp; sim%ez_c = 0.0_dp
    call refresh_mhd_vis_cache(sim)
  end subroutine mhd_init

  pure subroutine mhd_destroy(sim)
    type(mhd_sim_t), intent(inout) :: sim
    if (allocated(sim%rho))      deallocate(sim%rho)
    if (allocated(sim%mx))       deallocate(sim%mx)
    if (allocated(sim%my))       deallocate(sim%my)
    if (allocated(sim%mz))       deallocate(sim%mz)
    if (allocated(sim%en))       deallocate(sim%en)
    if (allocated(sim%bx))       deallocate(sim%bx)
    if (allocated(sim%by))       deallocate(sim%by)
    if (allocated(sim%bz))       deallocate(sim%bz)
    if (allocated(sim%bx_f))     deallocate(sim%bx_f)
    if (allocated(sim%by_f))     deallocate(sim%by_f)
    if (allocated(sim%rho1))     deallocate(sim%rho1)
    if (allocated(sim%mx1))      deallocate(sim%mx1)
    if (allocated(sim%my1))      deallocate(sim%my1)
    if (allocated(sim%mz1))      deallocate(sim%mz1)
    if (allocated(sim%en1))      deallocate(sim%en1)
    if (allocated(sim%bz1))      deallocate(sim%bz1)
    if (allocated(sim%bxf1))     deallocate(sim%bxf1)
    if (allocated(sim%byf1))     deallocate(sim%byf1)
    if (allocated(sim%wr))       deallocate(sim%wr)
    if (allocated(sim%wu))       deallocate(sim%wu)
    if (allocated(sim%wv))       deallocate(sim%wv)
    if (allocated(sim%ww))       deallocate(sim%ww)
    if (allocated(sim%wp))       deallocate(sim%wp)
    if (allocated(sim%wbx))      deallocate(sim%wbx)
    if (allocated(sim%wby))      deallocate(sim%wby)
    if (allocated(sim%wbz))      deallocate(sim%wbz)
    if (allocated(sim%sxr))      deallocate(sim%sxr)
    if (allocated(sim%sxu))      deallocate(sim%sxu)
    if (allocated(sim%sxv))      deallocate(sim%sxv)
    if (allocated(sim%sxw))      deallocate(sim%sxw)
    if (allocated(sim%sxp))      deallocate(sim%sxp)
    if (allocated(sim%sxby))     deallocate(sim%sxby)
    if (allocated(sim%sxbz))     deallocate(sim%sxbz)
    if (allocated(sim%syr))      deallocate(sim%syr)
    if (allocated(sim%syu))      deallocate(sim%syu)
    if (allocated(sim%syv))      deallocate(sim%syv)
    if (allocated(sim%syw))      deallocate(sim%syw)
    if (allocated(sim%syp))      deallocate(sim%syp)
    if (allocated(sim%sybx))     deallocate(sim%sybx)
    if (allocated(sim%sybz))     deallocate(sim%sybz)
    if (allocated(sim%fr))       deallocate(sim%fr)
    if (allocated(sim%fmx))      deallocate(sim%fmx)
    if (allocated(sim%fmy))      deallocate(sim%fmy)
    if (allocated(sim%fmz))      deallocate(sim%fmz)
    if (allocated(sim%fen))      deallocate(sim%fen)
    if (allocated(sim%fbz))      deallocate(sim%fbz)
    if (allocated(sim%ez_x))     deallocate(sim%ez_x)
    if (allocated(sim%ez_y))     deallocate(sim%ez_y)
    if (allocated(sim%ez_c))     deallocate(sim%ez_c)
    if (allocated(sim%vis_jz))   deallocate(sim%vis_jz)
    if (allocated(sim%vis_bmag)) deallocate(sim%vis_bmag)
    if (allocated(sim%vis_rho))  deallocate(sim%vis_rho)
    if (allocated(sim%vis_bx))   deallocate(sim%vis_bx)
    if (allocated(sim%vis_by))   deallocate(sim%vis_by)
    sim%nx = 0; sim%ny = 0
  end subroutine mhd_destroy

  pure real(dp) function mhd_fast_speed(rho, p, bn, bt1, bt2, gam) result(cf)
    real(dp), intent(in) :: rho, p, bn, bt1, bt2, gam
    real(dp) :: inv_r, a2, va2, van2, sum2, disc
    inv_r = 1.0_dp / max(MHD_RHO_MIN, rho)
    a2 = gam * max(MHD_P_MIN, p) * inv_r
    va2 = (bn * bn + bt1 * bt1 + bt2 * bt2) * inv_r
    van2 = (bn * bn) * inv_r
    sum2 = a2 + va2
    disc = max(0.0_dp, sum2 * sum2 - 4.0_dp * a2 * van2)
    cf = sqrt(0.5_dp * (sum2 + sqrt(disc)))
  end function mhd_fast_speed

  !> Branch-free generalized minmod slope along one contiguous X row.
  pure subroutine mhd_slope_x_row_dp(q, sx, nx, th, bc_x)
    integer, intent(in) :: nx, bc_x
    real(dp), intent(in) :: q(nx), th
    real(dp), intent(out) :: sx(nx)
    integer :: i, im, ip
    real(dp) :: a, b, c, sa, sb, sc

    im = merge(nx, 1, bc_x == MHD_BC_PERIODIC)
    ip = min(nx, 2)
    a = th * (q(1) - q(im)); b = 0.5_dp * (q(ip) - q(im)); c = th * (q(ip) - q(1))
    sa = sign(0.5_dp, a); sb = sign(0.5_dp, b); sc = sign(0.5_dp, c)
    sx(1) = (sa + sb) * abs(sa + sc) * min(abs(a), min(abs(b), abs(c)))

    do i = 2, nx - 1
      a = th * (q(i) - q(i - 1))
      b = 0.5_dp * (q(i + 1) - q(i - 1))
      c = th * (q(i + 1) - q(i))
      sa = sign(0.5_dp, a); sb = sign(0.5_dp, b); sc = sign(0.5_dp, c)
      sx(i) = (sa + sb) * abs(sa + sc) * min(abs(a), min(abs(b), abs(c)))
    end do

    im = max(1, nx - 1)
    ip = merge(1, nx, bc_x == MHD_BC_PERIODIC)
    a = th * (q(nx) - q(im)); b = 0.5_dp * (q(ip) - q(im)); c = th * (q(ip) - q(nx))
    sa = sign(0.5_dp, a); sb = sign(0.5_dp, b); sc = sign(0.5_dp, c)
    sx(nx) = (sa + sb) * abs(sa + sc) * min(abs(a), min(abs(b), abs(c)))
  end subroutine mhd_slope_x_row_dp

  !> Branch-free generalized minmod Y-slope along one contiguous row.
  pure subroutine mhd_slope_y_row_dp(qm, qc, qp, sy, nx, th)
    integer, intent(in) :: nx
    real(dp), intent(in) :: qm(nx), qc(nx), qp(nx), th
    real(dp), intent(out) :: sy(nx)
    integer :: i
    real(dp) :: a, b, c, sa, sb, sc

    do i = 1, nx
      a = th * (qc(i) - qm(i))
      b = 0.5_dp * (qp(i) - qm(i))
      c = th * (qp(i) - qc(i))
      sa = sign(0.5_dp, a); sb = sign(0.5_dp, b); sc = sign(0.5_dp, c)
      sy(i) = (sa + sb) * abs(sa + sc) * min(abs(a), min(abs(b), abs(c)))
    end do
  end subroutine mhd_slope_y_row_dp

  !> 1D HLLE approximate Riemann solver for a single boundary face.
  pure subroutine hlle_mhd_1d(rL, unL, ut1L, ut2L, pL, bt1L, bt2L, &
                              rR, unR, ut1R, ut2R, pR, bt1R, bt2R, &
                              bn, gam, fr, fun, fut1, fut2, fen, fbt1, fbt2)
    real(dp), intent(in) :: rL, unL, ut1L, ut2L, pL, bt1L, bt2L
    real(dp), intent(in) :: rR, unR, ut1R, ut2R, pR, bt1R, bt2R
    real(dp), intent(in) :: bn, gam
    real(dp), intent(out) :: fr, fun, fut1, fut2, fen, fbt1, fbt2

    real(dp) :: inv_gm1, cfL, cfR, sL, sR, inv_ds
    real(dp) :: b2L, b2R, ptL, ptR, enL, enR, ubL, ubR
    real(dp) :: fl_r, fl_un, fl_ut1, fl_ut2, fl_e, fl_bt1, fl_bt2
    real(dp) :: fr_r, fr_un, fr_ut1, fr_ut2, fr_e, fr_bt1, fr_bt2
    real(dp) :: hs_r, hs_un, hs_ut1, hs_ut2, hs_e, hs_bt1, hs_bt2
    real(dp) :: wtL, wtR, wtS

    inv_gm1 = 1.0_dp / (gam - 1.0_dp)
    cfL = mhd_fast_speed(rL, pL, bn, bt1L, bt2L, gam)
    cfR = mhd_fast_speed(rR, pR, bn, bt1R, bt2R, gam)
    sL = min(unL - cfL, unR - cfR)
    sR = max(unL + cfL, unR + cfR)

    b2L = bn * bn + bt1L * bt1L + bt2L * bt2L
    b2R = bn * bn + bt1R * bt1R + bt2R * bt2R
    ptL = pL + 0.5_dp * b2L
    ptR = pR + 0.5_dp * b2R
    enL = pL * inv_gm1 + 0.5_dp * rL * (unL * unL + ut1L * ut1L + ut2L * ut2L) + 0.5_dp * b2L
    enR = pR * inv_gm1 + 0.5_dp * rR * (unR * unR + ut1R * ut1R + ut2R * ut2R) + 0.5_dp * b2R
    ubL = unL * bn + ut1L * bt1L + ut2L * bt2L
    ubR = unR * bn + ut1R * bt1R + ut2R * bt2R

    fl_r   = rL * unL
    fl_un  = fl_r * unL + ptL - bn * bn
    fl_ut1 = fl_r * ut1L - bn * bt1L
    fl_ut2 = fl_r * ut2L - bn * bt2L
    fl_e   = (enL + ptL) * unL - bn * ubL
    fl_bt1 = unL * bt1L - ut1L * bn
    fl_bt2 = unL * bt2L - ut2L * bn

    fr_r   = rR * unR
    fr_un  = fr_r * unR + ptR - bn * bn
    fr_ut1 = fr_r * ut1R - bn * bt1R
    fr_ut2 = fr_r * ut2R - bn * bt2R
    fr_e   = (enR + ptR) * unR - bn * ubR
    fr_bt1 = unR * bt1R - ut1R * bn
    fr_bt2 = unR * bt2R - ut2R * bn

    inv_ds = 1.0_dp / max(1.0e-12_dp, sR - sL)
    hs_r   = (sR * fl_r   - sL * fr_r   + sL * sR * (rR - rL))               * inv_ds
    hs_un  = (sR * fl_un  - sL * fr_un  + sL * sR * (fr_r - fl_r))           * inv_ds
    hs_ut1 = (sR * fl_ut1 - sL * fr_ut1 + sL * sR * (rR * ut1R - rL * ut1L)) * inv_ds
    hs_ut2 = (sR * fl_ut2 - sL * fr_ut2 + sL * sR * (rR * ut2R - rL * ut2L)) * inv_ds
    hs_e   = (sR * fl_e   - sL * fr_e   + sL * sR * (enR - enL))             * inv_ds
    hs_bt1 = (sR * fl_bt1 - sL * fr_bt1 + sL * sR * (bt1R - bt1L))           * inv_ds
    hs_bt2 = (sR * fl_bt2 - sL * fr_bt2 + sL * sR * (bt2R - bt2L))           * inv_ds

    wtL = 0.5_dp + sign(0.5_dp, sL + 0.0_dp)
    wtR = (1.0_dp - wtL) * (0.5_dp + sign(0.5_dp, -sR + 0.0_dp))
    wtS = 1.0_dp - wtL - wtR
    fr   = wtL * fl_r   + wtR * fr_r   + wtS * hs_r
    fun  = wtL * fl_un  + wtR * fr_un  + wtS * hs_un
    fut1 = wtL * fl_ut1 + wtR * fr_ut1 + wtS * hs_ut1
    fut2 = wtL * fl_ut2 + wtR * fr_ut2 + wtS * hs_ut2
    fen  = wtL * fl_e   + wtR * fr_e   + wtS * hs_e
    fbt1 = wtL * fl_bt1 + wtR * fr_bt1 + wtS * hs_bt1
    fbt2 = wtL * fl_bt2 + wtR * fr_bt2 + wtS * hs_bt2
  end subroutine hlle_mhd_1d

  !> Vectorized X-direction HLLE flux row (L1 tiled, branch-free, unit-stride).
  pure subroutine mhd_hlle_x_row_dp(nx, bc_x, gam, inv_gm1, inv_dx, &
       wr, wu, wv, ww, wp, wby, wbz, sxr, sxu, sxv, sxw, sxp, sxby, sxbz, &
       bxf, ezx, fr, fmx, fmy, fmz, fen, fbz)
    integer, intent(in) :: nx, bc_x
    real(dp), intent(in) :: gam, inv_gm1, inv_dx
    real(dp), intent(in) :: wr(nx), wu(nx), wv(nx), ww(nx), wp(nx), wby(nx), wbz(nx)
    real(dp), intent(in) :: sxr(nx), sxu(nx), sxv(nx), sxw(nx), sxp(nx), sxby(nx), sxbz(nx)
    real(dp), intent(in) :: bxf(nx + 1)
    real(dp), intent(out) :: ezx(nx + 1)
    real(dp), intent(out) :: fr(nx), fmx(nx), fmy(nx), fmz(nx), fen(nx), fbz(nx)

    integer, parameter :: TILE = 64
    real(dp) :: fx1(TILE), fx2(TILE), fx3(TILE), fx4(TILE), fx5(TILE), fx6(TILE)
    integer :: i, k, f_lo, f_hi, nf, il, ir
    real(dp) :: bn, rL_t, pL_t, rR_t, pR_t, okL, okR
    real(dp) :: rL, uL, vL, vzL, pL, byL, bzL, rR, uR, vR, vzR, pR, byR, bzR
    real(dp) :: inv_r, a2, b2, bn2, sum2, cfL, cfR, sL, sR, inv_ds
    real(dp) :: b2L, b2R, ptL, ptR, enL, enR, ubL, ubR
    real(dp) :: fl1, fl2, fl3, fl4, fl5, fl7, fl8
    real(dp) :: fr1, fr2, fr3, fr4, fr5, fr7, fr8
    real(dp) :: hs1, hs2, hs3, hs4, hs5, hs7, hs8
    real(dp) :: wtL, wtR, wtS, fb1, fb2, fb3, fb4, fb5, fb7, fb8

    fr = 0.0_dp; fmx = 0.0_dp; fmy = 0.0_dp; fmz = 0.0_dp; fen = 0.0_dp; fbz = 0.0_dp

    ! Left boundary face i = 1.
    il = merge(nx, 1, bc_x == MHD_BC_PERIODIC); ir = 1
    if (il == ir) then
      rL = wr(1); uL = wu(1); vL = wv(1); vzL = ww(1); pL = wp(1); byL = wby(1); bzL = wbz(1)
      rR = rL; uR = uL; vR = vL; vzR = vzL; pR = pL; byR = byL; bzR = bzL
    else
      rL_t = wr(il) + 0.5_dp * sxr(il); pL_t = wp(il) + 0.5_dp * sxp(il)
      okL = merge(1.0_dp, 0.0_dp, rL_t > MHD_RHO_MIN .and. pL_t > MHD_P_MIN)
      rL  = wr(il) + okL * 0.5_dp * sxr(il); uL = wu(il) + okL * 0.5_dp * sxu(il)
      vL  = wv(il) + okL * 0.5_dp * sxv(il); vzL = ww(il) + okL * 0.5_dp * sxw(il)
      pL  = wp(il) + okL * 0.5_dp * sxp(il); byL = wby(il) + okL * 0.5_dp * sxby(il)
      bzL = wbz(il) + okL * 0.5_dp * sxbz(il)
      rR_t = wr(ir) - 0.5_dp * sxr(ir); pR_t = wp(ir) - 0.5_dp * sxp(ir)
      okR = merge(1.0_dp, 0.0_dp, rR_t > MHD_RHO_MIN .and. pR_t > MHD_P_MIN)
      rR  = wr(ir) - okR * 0.5_dp * sxr(ir); uR = wu(ir) - okR * 0.5_dp * sxu(ir)
      vR  = wv(ir) - okR * 0.5_dp * sxv(ir); vzR = ww(ir) - okR * 0.5_dp * sxw(ir)
      pR  = wp(ir) - okR * 0.5_dp * sxp(ir); byR = wby(ir) - okR * 0.5_dp * sxby(ir)
      bzR = wbz(ir) - okR * 0.5_dp * sxbz(ir)
    end if
    call hlle_mhd_1d(rL, uL, vL, vzL, pL, byL, bzL, rR, uR, vR, vzR, pR, byR, bzR, &
                     bxf(1), gam, fb1, fb2, fb3, fb4, fb5, fb7, fb8)
    ezx(1) = -fb7
    fr(1) = fb1 * inv_dx; fmx(1) = fb2 * inv_dx; fmy(1) = fb3 * inv_dx
    fmz(1) = fb4 * inv_dx; fen(1) = fb5 * inv_dx; fbz(1) = fb8 * inv_dx

    ! Interior faces i = 2..nx in L1-resident tiles (100% branch-free unit-stride SIMD).
    do f_lo = 2, nx, TILE
      f_hi = min(nx, f_lo + TILE - 1)
      nf = f_hi - f_lo + 1
      do k = 1, nf
        i = f_lo + k - 1
        bn = bxf(i)
        rL_t = wr(i - 1) + 0.5_dp * sxr(i - 1)
        pL_t = wp(i - 1) + 0.5_dp * sxp(i - 1)
        okL = merge(1.0_dp, 0.0_dp, rL_t > MHD_RHO_MIN .and. pL_t > MHD_P_MIN)
        rL  = wr(i - 1)  + okL * 0.5_dp * sxr(i - 1)
        uL  = wu(i - 1)  + okL * 0.5_dp * sxu(i - 1)
        vL  = wv(i - 1)  + okL * 0.5_dp * sxv(i - 1)
        vzL = ww(i - 1)  + okL * 0.5_dp * sxw(i - 1)
        pL  = wp(i - 1)  + okL * 0.5_dp * sxp(i - 1)
        byL = wby(i - 1) + okL * 0.5_dp * sxby(i - 1)
        bzL = wbz(i - 1) + okL * 0.5_dp * sxbz(i - 1)

        rR_t = wr(i) - 0.5_dp * sxr(i)
        pR_t = wp(i) - 0.5_dp * sxp(i)
        okR = merge(1.0_dp, 0.0_dp, rR_t > MHD_RHO_MIN .and. pR_t > MHD_P_MIN)
        rR  = wr(i)  - okR * 0.5_dp * sxr(i)
        uR  = wu(i)  - okR * 0.5_dp * sxu(i)
        vR  = wv(i)  - okR * 0.5_dp * sxv(i)
        vzR = ww(i)  - okR * 0.5_dp * sxw(i)
        pR  = wp(i)  - okR * 0.5_dp * sxp(i)
        byR = wby(i) - okR * 0.5_dp * sxby(i)
        bzR = wbz(i) - okR * 0.5_dp * sxbz(i)

        inv_r = 1.0_dp / max(MHD_RHO_MIN, rL)
        b2L = bn * bn + byL * byL + bzL * bzL
        a2 = gam * max(MHD_P_MIN, pL) * inv_r
        b2 = b2L * inv_r; bn2 = (bn * bn) * inv_r; sum2 = a2 + b2
        cfL = sqrt(0.5_dp * (sum2 + sqrt(max(0.0_dp, sum2 * sum2 - 4.0_dp * a2 * bn2))))

        inv_r = 1.0_dp / max(MHD_RHO_MIN, rR)
        b2R = bn * bn + byR * byR + bzR * bzR
        a2 = gam * max(MHD_P_MIN, pR) * inv_r
        b2 = b2R * inv_r; bn2 = (bn * bn) * inv_r; sum2 = a2 + b2
        cfR = sqrt(0.5_dp * (sum2 + sqrt(max(0.0_dp, sum2 * sum2 - 4.0_dp * a2 * bn2))))

        sL = min(uL - cfL, uR - cfR)
        sR = max(uL + cfL, uR + cfR)

        ptL = pL + 0.5_dp * b2L
        enL = pL * inv_gm1 + 0.5_dp * rL * (uL * uL + vL * vL + vzL * vzL) + 0.5_dp * b2L
        ubL = uL * bn + vL * byL + vzL * bzL
        fl1 = rL * uL; fl2 = fl1 * uL + ptL - bn * bn
        fl3 = fl1 * vL - bn * byL; fl4 = fl1 * vzL - bn * bzL
        fl5 = (enL + ptL) * uL - bn * ubL
        fl7 = uL * byL - vL * bn; fl8 = uL * bzL - vzL * bn

        ptR = pR + 0.5_dp * b2R
        enR = pR * inv_gm1 + 0.5_dp * rR * (uR * uR + vR * vR + vzR * vzR) + 0.5_dp * b2R
        ubR = uR * bn + vR * byR + vzR * bzR
        fr1 = rR * uR; fr2 = fr1 * uR + ptR - bn * bn
        fr3 = fr1 * vR - bn * byR; fr4 = fr1 * vzR - bn * bzR
        fr5 = (enR + ptR) * uR - bn * ubR
        fr7 = uR * byR - vR * bn; fr8 = uR * bzR - vzR * bn

        inv_ds = 1.0_dp / max(1.0e-12_dp, sR - sL)
        hs1 = (sR * fl1 - sL * fr1 + sL * sR * (rR - rL))             * inv_ds
        hs2 = (sR * fl2 - sL * fr2 + sL * sR * (fr1 - fl1))           * inv_ds
        hs3 = (sR * fl3 - sL * fr3 + sL * sR * (rR * vR - rL * vL))   * inv_ds
        hs4 = (sR * fl4 - sL * fr4 + sL * sR * (rR * vzR - rL * vzL)) * inv_ds
        hs5 = (sR * fl5 - sL * fr5 + sL * sR * (enR - enL))           * inv_ds
        hs7 = (sR * fl7 - sL * fr7 + sL * sR * (byR - byL))           * inv_ds
        hs8 = (sR * fl8 - sL * fr8 + sL * sR * (bzR - bzL))           * inv_ds

        wtL = 0.5_dp + sign(0.5_dp, sL + 0.0_dp)
        wtR = (1.0_dp - wtL) * (0.5_dp + sign(0.5_dp, -sR + 0.0_dp))
        wtS = 1.0_dp - wtL - wtR
        fx1(k) = (wtL * fl1 + wtR * fr1 + wtS * hs1) * inv_dx
        fx2(k) = (wtL * fl2 + wtR * fr2 + wtS * hs2) * inv_dx
        fx3(k) = (wtL * fl3 + wtR * fr3 + wtS * hs3) * inv_dx
        fx4(k) = (wtL * fl4 + wtR * fr4 + wtS * hs4) * inv_dx
        fx5(k) = (wtL * fl5 + wtR * fr5 + wtS * hs5) * inv_dx
        ezx(i) = -(wtL * fl7 + wtR * fr7 + wtS * hs7)
        fx6(k) = (wtL * fl8 + wtR * fr8 + wtS * hs8) * inv_dx
      end do
      do k = 1, nf
        i = f_lo + k - 1
        fr(i - 1)  = fr(i - 1)  - fx1(k)
        fmx(i - 1) = fmx(i - 1) - fx2(k)
        fmy(i - 1) = fmy(i - 1) - fx3(k)
        fmz(i - 1) = fmz(i - 1) - fx4(k)
        fen(i - 1) = fen(i - 1) - fx5(k)
        fbz(i - 1) = fbz(i - 1) - fx6(k)
      end do
      do k = 1, nf
        i = f_lo + k - 1
        fr(i)  = fr(i)  + fx1(k)
        fmx(i) = fmx(i) + fx2(k)
        fmy(i) = fmy(i) + fx3(k)
        fmz(i) = fmz(i) + fx4(k)
        fen(i) = fen(i) + fx5(k)
        fbz(i) = fbz(i) + fx6(k)
      end do
    end do

    ! Right boundary face i = nx + 1.
    il = nx; ir = merge(1, nx, bc_x == MHD_BC_PERIODIC)
    if (il == ir) then
      rL = wr(nx); uL = wu(nx); vL = wv(nx); vzL = ww(nx); pL = wp(nx); byL = wby(nx); bzL = wbz(nx)
      rR = rL; uR = uL; vR = vL; vzR = vzL; pR = pL; byR = byL; bzR = bzL
    else
      rL_t = wr(il) + 0.5_dp * sxr(il); pL_t = wp(il) + 0.5_dp * sxp(il)
      okL = merge(1.0_dp, 0.0_dp, rL_t > MHD_RHO_MIN .and. pL_t > MHD_P_MIN)
      rL  = wr(il) + okL * 0.5_dp * sxr(il); uL = wu(il) + okL * 0.5_dp * sxu(il)
      vL  = wv(il) + okL * 0.5_dp * sxv(il); vzL = ww(il) + okL * 0.5_dp * sxw(il)
      pL  = wp(il) + okL * 0.5_dp * sxp(il); byL = wby(il) + okL * 0.5_dp * sxby(il)
      bzL = wbz(il) + okL * 0.5_dp * sxbz(il)
      rR_t = wr(ir) - 0.5_dp * sxr(ir); pR_t = wp(ir) - 0.5_dp * sxp(ir)
      okR = merge(1.0_dp, 0.0_dp, rR_t > MHD_RHO_MIN .and. pR_t > MHD_P_MIN)
      rR  = wr(ir) - okR * 0.5_dp * sxr(ir); uR = wu(ir) - okR * 0.5_dp * sxu(ir)
      vR  = wv(ir) - okR * 0.5_dp * sxv(ir); vzR = ww(ir) - okR * 0.5_dp * sxw(ir)
      pR  = wp(ir) - okR * 0.5_dp * sxp(ir); byR = wby(ir) - okR * 0.5_dp * sxby(ir)
      bzR = wbz(ir) - okR * 0.5_dp * sxbz(ir)
    end if
    call hlle_mhd_1d(rL, uL, vL, vzL, pL, byL, bzL, rR, uR, vR, vzR, pR, byR, bzR, &
                     bxf(nx + 1), gam, fb1, fb2, fb3, fb4, fb5, fb7, fb8)
    ezx(nx + 1) = -fb7
    fr(nx)  = fr(nx)  - fb1 * inv_dx
    fmx(nx) = fmx(nx) - fb2 * inv_dx
    fmy(nx) = fmy(nx) - fb3 * inv_dx
    fmz(nx) = fmz(nx) - fb4 * inv_dx
    fen(nx) = fen(nx) - fb5 * inv_dx
    fbz(nx) = fbz(nx) - fb8 * inv_dx
  end subroutine mhd_hlle_x_row_dp

  !> Vectorized Y-direction HLLE fluxes over a 32-column strip (branch-free unit-stride SIMD).
  pure subroutine mhd_hlle_y_strip_dp(nx, ny, i_lo, i_hi, bc_y, gam, inv_gm1, inv_dy, &
       wr, wu, wv, ww, wp, wbx, wbz, syr, syu, syv, syw, syp, sybx, sybz, &
       by_f, ez_y, fr, fmx, fmy, fmz, fen, fbz)
    integer, intent(in) :: nx, ny, i_lo, i_hi, bc_y
    real(dp), intent(in) :: gam, inv_gm1, inv_dy
    real(dp), intent(in) :: wr(nx, ny), wu(nx, ny), wv(nx, ny), ww(nx, ny)
    real(dp), intent(in) :: wp(nx, ny), wbx(nx, ny), wbz(nx, ny)
    real(dp), intent(in) :: syr(nx, ny), syu(nx, ny), syv(nx, ny), syw(nx, ny)
    real(dp), intent(in) :: syp(nx, ny), sybx(nx, ny), sybz(nx, ny)
    real(dp), intent(in) :: by_f(nx, ny + 1)
    real(dp), intent(inout) :: ez_y(nx, ny + 1)
    real(dp), intent(inout) :: fr(nx, ny), fmx(nx, ny), fmy(nx, ny)
    real(dp), intent(inout) :: fmz(nx, ny), fen(nx, ny), fbz(nx, ny)

    real(dp) :: fy1(32), fy2(32), fy3(32), fy4(32), fy5(32), fy6(32)
    integer :: j, jb, jt, i, k, n
    real(dp) :: s_rec, bn, rL_t, pL_t, rR_t, pR_t, okL, okR
    real(dp) :: rL, uL, vL, vzL, pL, bxL, bzL, rR, uR, vR, vzR, pR, bxR, bzR
    real(dp) :: inv_r, a2, b2, bn2, sum2, cfL, cfR, sL, sR, inv_ds
    real(dp) :: b2L, b2R, ptL, ptR, enL, enR, ubL, ubR
    real(dp) :: fl1, fl2, fl3, fl4, fl5, fl7, fl8
    real(dp) :: fr1, fr2, fr3, fr4, fr5, fr7, fr8
    real(dp) :: hs1, hs2, hs3, hs4, hs5, hs7, hs8
    real(dp) :: wtL, wtR, wtS

    n = i_hi - i_lo + 1
    do j = 1, ny + 1
      if (j == 1) then
        jb = merge(ny, 1, bc_y == MHD_BC_PERIODIC); jt = 1
      else if (j == ny + 1) then
        jb = ny; jt = merge(1, ny, bc_y == MHD_BC_PERIODIC)
      else
        jb = j - 1; jt = j
      end if
      s_rec = merge(0.0_dp, 0.5_dp, jb == jt)

      do k = 1, n
        i = i_lo + k - 1
        bn = by_f(i, j)
        rL_t = wr(i, jb) + s_rec * syr(i, jb)
        pL_t = wp(i, jb) + s_rec * syp(i, jb)
        okL = merge(s_rec, 0.0_dp, rL_t > MHD_RHO_MIN .and. pL_t > MHD_P_MIN)
        rL  = wr(i, jb)  + okL * syr(i, jb)
        uL  = wu(i, jb)  + okL * syu(i, jb)
        vL  = wv(i, jb)  + okL * syv(i, jb)
        vzL = ww(i, jb)  + okL * syw(i, jb)
        pL  = wp(i, jb)  + okL * syp(i, jb)
        bxL = wbx(i, jb) + okL * sybx(i, jb)
        bzL = wbz(i, jb) + okL * sybz(i, jb)

        rR_t = wr(i, jt) - s_rec * syr(i, jt)
        pR_t = wp(i, jt) - s_rec * syp(i, jt)
        okR = merge(s_rec, 0.0_dp, rR_t > MHD_RHO_MIN .and. pR_t > MHD_P_MIN)
        rR  = wr(i, jt)  - okR * syr(i, jt)
        uR  = wu(i, jt)  - okR * syu(i, jt)
        vR  = wv(i, jt)  - okR * syv(i, jt)
        vzR = ww(i, jt)  - okR * syw(i, jt)
        pR  = wp(i, jt)  - okR * syp(i, jt)
        bxR = wbx(i, jt) - okR * sybx(i, jt)
        bzR = wbz(i, jt) - okR * sybz(i, jt)

        inv_r = 1.0_dp / max(MHD_RHO_MIN, rL)
        b2L = bn * bn + bxL * bxL + bzL * bzL
        a2 = gam * max(MHD_P_MIN, pL) * inv_r
        b2 = b2L * inv_r; bn2 = (bn * bn) * inv_r; sum2 = a2 + b2
        cfL = sqrt(0.5_dp * (sum2 + sqrt(max(0.0_dp, sum2 * sum2 - 4.0_dp * a2 * bn2))))

        inv_r = 1.0_dp / max(MHD_RHO_MIN, rR)
        b2R = bn * bn + bxR * bxR + bzR * bzR
        a2 = gam * max(MHD_P_MIN, pR) * inv_r
        b2 = b2R * inv_r; bn2 = (bn * bn) * inv_r; sum2 = a2 + b2
        cfR = sqrt(0.5_dp * (sum2 + sqrt(max(0.0_dp, sum2 * sum2 - 4.0_dp * a2 * bn2))))

        sL = min(vL - cfL, vR - cfR)
        sR = max(vL + cfL, vR + cfR)

        ! Permute (n=y, t1=x, t2=z): G^(Bx) = v*Bx - u*By = +Ez.
        ptL = pL + 0.5_dp * b2L
        enL = pL * inv_gm1 + 0.5_dp * rL * (vL * vL + uL * uL + vzL * vzL) + 0.5_dp * b2L
        ubL = vL * bn + uL * bxL + vzL * bzL
        fl1 = rL * vL; fl2 = fl1 * vL + ptL - bn * bn
        fl3 = fl1 * uL - bn * bxL; fl4 = fl1 * vzL - bn * bzL
        fl5 = (enL + ptL) * vL - bn * ubL
        fl7 = vL * bxL - uL * bn; fl8 = vL * bzL - vzL * bn

        ptR = pR + 0.5_dp * b2R
        enR = pR * inv_gm1 + 0.5_dp * rR * (vR * vR + uR * uR + vzR * vzR) + 0.5_dp * b2R
        ubR = vR * bn + uR * bxR + vzR * bzR
        fr1 = rR * vR; fr2 = fr1 * vR + ptR - bn * bn
        fr3 = fr1 * uR - bn * bxR; fr4 = fr1 * vzR - bn * bzR
        fr5 = (enR + ptR) * vR - bn * ubR
        fr7 = vR * bxR - uR * bn; fr8 = vR * bzR - vzR * bn

        inv_ds = 1.0_dp / max(1.0e-12_dp, sR - sL)
        hs1 = (sR * fl1 - sL * fr1 + sL * sR * (rR - rL))             * inv_ds
        hs2 = (sR * fl2 - sL * fr2 + sL * sR * (fr1 - fl1))           * inv_ds
        hs3 = (sR * fl3 - sL * fr3 + sL * sR * (rR * uR - rL * uL))   * inv_ds
        hs4 = (sR * fl4 - sL * fr4 + sL * sR * (rR * vzR - rL * vzL)) * inv_ds
        hs5 = (sR * fl5 - sL * fr5 + sL * sR * (enR - enL))           * inv_ds
        hs7 = (sR * fl7 - sL * fr7 + sL * sR * (bxR - bxL))           * inv_ds
        hs8 = (sR * fl8 - sL * fr8 + sL * sR * (bzR - bzL))           * inv_ds

        wtL = 0.5_dp + sign(0.5_dp, sL + 0.0_dp)
        wtR = (1.0_dp - wtL) * (0.5_dp + sign(0.5_dp, -sR + 0.0_dp))
        wtS = 1.0_dp - wtL - wtR
        fy1(k) = (wtL * fl1 + wtR * fr1 + wtS * hs1) * inv_dy
        fy2(k) = (wtL * fl3 + wtR * fr3 + wtS * hs3) * inv_dy
        fy3(k) = (wtL * fl2 + wtR * fr2 + wtS * hs2) * inv_dy
        fy4(k) = (wtL * fl4 + wtR * fr4 + wtS * hs4) * inv_dy
        fy5(k) = (wtL * fl5 + wtR * fr5 + wtS * hs5) * inv_dy
        ez_y(i, j) = wtL * fl7 + wtR * fr7 + wtS * hs7
        fy6(k) = (wtL * fl8 + wtR * fr8 + wtS * hs8) * inv_dy
      end do

      if (j > 1) then
        do k = 1, n
          i = i_lo + k - 1
          fr(i, j - 1)  = fr(i, j - 1)  - fy1(k)
          fmx(i, j - 1) = fmx(i, j - 1) - fy2(k)
          fmy(i, j - 1) = fmy(i, j - 1) - fy3(k)
          fmz(i, j - 1) = fmz(i, j - 1) - fy4(k)
          fen(i, j - 1) = fen(i, j - 1) - fy5(k)
          fbz(i, j - 1) = fbz(i, j - 1) - fy6(k)
        end do
      end if
      if (j <= ny) then
        do k = 1, n
          i = i_lo + k - 1
          fr(i, j)  = fr(i, j)  + fy1(k)
          fmx(i, j) = fmx(i, j) + fy2(k)
          fmy(i, j) = fmy(i, j) + fy3(k)
          fmz(i, j) = fmz(i, j) + fy4(k)
          fen(i, j) = fen(i, j) + fy5(k)
          fbz(i, j) = fbz(i, j) + fy6(k)
        end do
      end if
    end do
  end subroutine mhd_hlle_y_strip_dp

  !> Synchronize cell-centered (bx, by) as exact averages of staggered faces (bx_f, by_f).
  pure subroutine sync_cell_b(sim)
    type(mhd_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j
    nx = sim%nx; ny = sim%ny
    do concurrent (j = 1:ny, i = 1:nx)
      sim%bx(i, j) = 0.5_dp * (sim%bx_f(i, j) + sim%bx_f(i + 1, j))
      sim%by(i, j) = 0.5_dp * (sim%by_f(i, j) + sim%by_f(i, j + 1))
    end do
  end subroutine sync_cell_b

  !> Recover cell primitive state with positivity floor repair.
  pure subroutine cons_to_prim_cell(rho_c, mx_c, my_c, mz_c, en_c, bx_c, by_c, bz_c, gam, &
       r, u, v, w, p, repaired)
    real(dp), intent(in) :: rho_c, mx_c, my_c, mz_c, en_c, bx_c, by_c, bz_c, gam
    real(dp), intent(out) :: r, u, v, w, p
    logical, intent(out) :: repaired
    real(dp) :: ke, me
    repaired = .false.
    r = rho_c
    if (r < MHD_RHO_MIN) then
      r = MHD_RHO_MIN
      repaired = .true.
    end if
    u = mx_c / r
    v = my_c / r
    w = mz_c / r
    ke = 0.5_dp * r * (u * u + v * v + w * w)
    me = 0.5_dp * (bx_c * bx_c + by_c * by_c + bz_c * bz_c)
    p = (gam - 1.0_dp) * (en_c - ke - me)
    if (p < MHD_P_MIN) then
      p = MHD_P_MIN
      repaired = .true.
    end if
  end subroutine cons_to_prim_cell

  !> Compute 2D finite-volume MHD cell RHS (fr..fbz) and Flux-CT corner EMF ez_c.
  pure subroutine mhd_rhs(sim)
    type(mhd_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j, im, ip, jm, jp, ib, nb, i_lo, i_hi
    integer :: ic, jc, il, ir, jb, jt
    real(dp) :: inv_dx, inv_dy, gam, gm1, inv_gm1, th, eta
    real(dp) :: r_c, u_c, v_c, w_c, ke, me, p_c
    real(dp) :: fl_e, fl_bt2, jz_c, jz_f, by_f_avg, bx_f_avg, ez_id

    nx = sim%nx; ny = sim%ny
    inv_dx = 1.0_dp / sim%dx
    inv_dy = 1.0_dp / sim%dy
    gam = sim%gamma
    gm1 = gam - 1.0_dp
    inv_gm1 = 1.0_dp / gm1
    th = sim%lim_theta
    eta = sim%eta

    ! 1. Recover cell primitives (unit-stride SIMD).
    do concurrent (j = 1:ny) local(i, r_c, u_c, v_c, w_c, ke, me, p_c)
      do i = 1, nx
        r_c = max(MHD_RHO_MIN, sim%rho(i, j))
        u_c = sim%mx(i, j) / r_c
        v_c = sim%my(i, j) / r_c
        w_c = sim%mz(i, j) / r_c
        ke = 0.5_dp * r_c * (u_c * u_c + v_c * v_c + w_c * w_c)
        me = 0.5_dp * (sim%bx(i, j) * sim%bx(i, j) + sim%by(i, j) * sim%by(i, j) + &
                       sim%bz(i, j) * sim%bz(i, j))
        p_c = max(MHD_P_MIN, gm1 * (sim%en(i, j) - ke - me))
        sim%wr(i, j)  = r_c
        sim%wu(i, j)  = u_c
        sim%wv(i, j)  = v_c
        sim%ww(i, j)  = w_c
        sim%wp(i, j)  = p_c
        sim%wbx(i, j) = sim%bx(i, j)
        sim%wby(i, j) = sim%by(i, j)
        sim%wbz(i, j) = sim%bz(i, j)
      end do
    end do

    ! 2. MUSCL limited slopes in x and y (branch-free unit-stride SIMD per row).
    do concurrent (j = 1:ny) local(jm, jp)
      if (sim%bc_y == MHD_BC_PERIODIC) then
        jm = merge(ny, j - 1, j == 1)
        jp = merge(1, j + 1, j == ny)
      else
        jm = max(1, j - 1)
        jp = min(ny, j + 1)
      end if
      call mhd_slope_x_row_dp(sim%wr(:, j),  sim%sxr(:, j),  nx, th, sim%bc_x)
      call mhd_slope_x_row_dp(sim%wu(:, j),  sim%sxu(:, j),  nx, th, sim%bc_x)
      call mhd_slope_x_row_dp(sim%wv(:, j),  sim%sxv(:, j),  nx, th, sim%bc_x)
      call mhd_slope_x_row_dp(sim%ww(:, j),  sim%sxw(:, j),  nx, th, sim%bc_x)
      call mhd_slope_x_row_dp(sim%wp(:, j),  sim%sxp(:, j),  nx, th, sim%bc_x)
      call mhd_slope_x_row_dp(sim%wby(:, j), sim%sxby(:, j), nx, th, sim%bc_x)
      call mhd_slope_x_row_dp(sim%wbz(:, j), sim%sxbz(:, j), nx, th, sim%bc_x)

      call mhd_slope_y_row_dp(sim%wr(:, jm),  sim%wr(:, j),  sim%wr(:, jp),  sim%syr(:, j),  nx, th)
      call mhd_slope_y_row_dp(sim%wu(:, jm),  sim%wu(:, j),  sim%wu(:, jp),  sim%syu(:, j),  nx, th)
      call mhd_slope_y_row_dp(sim%wv(:, jm),  sim%wv(:, j),  sim%wv(:, jp),  sim%syv(:, j),  nx, th)
      call mhd_slope_y_row_dp(sim%ww(:, jm),  sim%ww(:, j),  sim%ww(:, jp),  sim%syw(:, j),  nx, th)
      call mhd_slope_y_row_dp(sim%wp(:, jm),  sim%wp(:, j),  sim%wp(:, jp),  sim%syp(:, j),  nx, th)
      call mhd_slope_y_row_dp(sim%wbx(:, jm), sim%wbx(:, j), sim%wbx(:, jp), sim%sybx(:, j), nx, th)
      call mhd_slope_y_row_dp(sim%wbz(:, jm), sim%wbz(:, j), sim%wbz(:, jp), sim%sybz(:, j), nx, th)
    end do

    ! 3. X-direction HLLE fluxes and face EMF ez_x = -F^(By) (row-parallel SIMD).
    do concurrent (j = 1:ny)
      call mhd_hlle_x_row_dp(nx, sim%bc_x, gam, inv_gm1, inv_dx, &
           sim%wr(:, j), sim%wu(:, j), sim%wv(:, j), sim%ww(:, j), &
           sim%wp(:, j), sim%wby(:, j), sim%wbz(:, j), &
           sim%sxr(:, j), sim%sxu(:, j), sim%sxv(:, j), sim%sxw(:, j), &
           sim%sxp(:, j), sim%sxby(:, j), sim%sxbz(:, j), &
           sim%bx_f(:, j), sim%ez_x(:, j), sim%fr(:, j), sim%fmx(:, j), &
           sim%fmy(:, j), sim%fmz(:, j), sim%fen(:, j), sim%fbz(:, j))
    end do

    ! 4. Y-direction HLLE fluxes and face EMF ez_y = +G^(Bx) (32-col cache-tiled SIMD).
    nb = (nx + 31) / 32
    do concurrent (ib = 1:nb) local(i_lo, i_hi)
      i_lo = (ib - 1) * 32 + 1
      i_hi = min(nx, i_lo + 31)
      call mhd_hlle_y_strip_dp(nx, ny, i_lo, i_hi, sim%bc_y, gam, inv_gm1, inv_dy, &
           sim%wr, sim%wu, sim%wv, sim%ww, sim%wp, sim%wbx, sim%wbz, &
           sim%syr, sim%syu, sim%syv, sim%syw, sim%syp, sim%sybx, sim%sybz, &
           sim%by_f, sim%ez_y, sim%fr, sim%fmx, sim%fmy, sim%fmz, sim%fen, sim%fbz)
    end do

    ! 5. Flux-CT corner EMF ez_c(nx+1, ny+1) + optional Ohmic resistivity eta * Jz.
    do concurrent (jc = 1:ny + 1, ic = 1:nx + 1) local(il, ir, jb, jt, ez_id, jz_c)
      if (ic == 1) then
        il = merge(nx, 1, sim%bc_x == MHD_BC_PERIODIC)
        ir = 1
      else if (ic == nx + 1) then
        il = nx
        ir = merge(1, nx, sim%bc_x == MHD_BC_PERIODIC)
      else
        il = ic - 1
        ir = ic
      end if

      if (jc == 1) then
        jb = merge(ny, 1, sim%bc_y == MHD_BC_PERIODIC)
        jt = 1
      else if (jc == ny + 1) then
        jb = ny
        jt = merge(1, ny, sim%bc_y == MHD_BC_PERIODIC)
      else
        jb = jc - 1
        jt = jc
      end if

      ez_id = 0.25_dp * (sim%ez_x(ic, jb) + sim%ez_x(ic, jt) + &
                         sim%ez_y(il, jc) + sim%ez_y(ir, jc))
      if (eta > 0.0_dp) then
        jz_c = (sim%by_f(ir, jc) - sim%by_f(il, jc)) * inv_dx - &
               (sim%bx_f(ic, jt) - sim%bx_f(ic, jb)) * inv_dy
        sim%ez_c(ic, jc) = ez_id + eta * jz_c
      else
        sim%ez_c(ic, jc) = ez_id
      end if
    end do

    ! 6. Energy-conserving Ohmic Poynting flux E_res x B and Bz diffusion when eta > 0.
    if (eta > 0.0_dp) then
      do concurrent (j = 1:ny) local(i, il, ir, jm, jp, jz_f, by_f_avg, fl_e, fl_bt2)
        if (sim%bc_y == MHD_BC_PERIODIC) then
          jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
        else
          jm = max(1, j - 1); jp = min(ny, j + 1)
        end if
        do i = 1, nx + 1
          if (i == 1) then
            il = merge(nx, 1, sim%bc_x == MHD_BC_PERIODIC); ir = 1
          else if (i == nx + 1) then
            il = nx; ir = merge(1, nx, sim%bc_x == MHD_BC_PERIODIC)
          else
            il = i - 1; ir = i
          end if
          jz_f = 0.5_dp * ((sim%by_f(ir, j) - sim%by_f(il, j)) * inv_dx + &
                           (sim%by_f(ir, j + 1) - sim%by_f(il, j + 1)) * inv_dx) - &
                 0.5_dp * ((sim%bx_f(i, jp) - sim%bx_f(i, jm)) * inv_dy)
          by_f_avg = 0.5_dp * (sim%wby(il, j) + sim%wby(ir, j))
          fl_e   = -eta * jz_f * by_f_avg - eta * (sim%wbz(ir, j) - sim%wbz(il, j)) * inv_dx * &
                   0.5_dp * (sim%wbz(il, j) + sim%wbz(ir, j))
          fl_bt2 = -eta * (sim%wbz(ir, j) - sim%wbz(il, j)) * inv_dx
          if (i > 1) then
            sim%fen(i - 1, j) = sim%fen(i - 1, j) - fl_e   * inv_dx
            sim%fbz(i - 1, j) = sim%fbz(i - 1, j) - fl_bt2 * inv_dx
          end if
          if (i <= nx) then
            sim%fen(i, j) = sim%fen(i, j) + fl_e   * inv_dx
            sim%fbz(i, j) = sim%fbz(i, j) + fl_bt2 * inv_dx
          end if
        end do
      end do

      do concurrent (ib = 1:nb) local(i_lo, i_hi, i, j, im, ip, jb, jt, jz_f, bx_f_avg, fl_e, fl_bt2)
        i_lo = (ib - 1) * 32 + 1
        i_hi = min(nx, i_lo + 31)
        do j = 1, ny + 1
          if (j == 1) then
            jb = merge(ny, 1, sim%bc_y == MHD_BC_PERIODIC); jt = 1
          else if (j == ny + 1) then
            jb = ny; jt = merge(1, ny, sim%bc_y == MHD_BC_PERIODIC)
          else
            jb = j - 1; jt = j
          end if
          do i = i_lo, i_hi
            if (sim%bc_x == MHD_BC_PERIODIC) then
              im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
            else
              im = max(1, i - 1); ip = min(nx, i + 1)
            end if
            jz_f = 0.5_dp * ((sim%by_f(ip, j) - sim%by_f(im, j)) * inv_dx) - &
                   0.5_dp * ((sim%bx_f(i, jt) - sim%bx_f(i, jb)) * inv_dy + &
                             (sim%bx_f(i + 1, jt) - sim%bx_f(i + 1, jb)) * inv_dy)
            bx_f_avg = 0.5_dp * (sim%wbx(i, jb) + sim%wbx(i, jt))
            fl_e   = eta * jz_f * bx_f_avg - eta * (sim%wbz(i, jt) - sim%wbz(i, jb)) * inv_dy * &
                     0.5_dp * (sim%wbz(i, jb) + sim%wbz(i, jt))
            fl_bt2 = -eta * (sim%wbz(i, jt) - sim%wbz(i, jb)) * inv_dy
            if (j > 1) then
              sim%fen(i, j - 1) = sim%fen(i, j - 1) - fl_e   * inv_dy
              sim%fbz(i, j - 1) = sim%fbz(i, j - 1) - fl_bt2 * inv_dy
            end if
            if (j <= ny) then
              sim%fen(i, j) = sim%fen(i, j) + fl_e   * inv_dy
              sim%fbz(i, j) = sim%fbz(i, j) + fl_bt2 * inv_dy
            end if
          end do
        end do
      end do
    end if
  end subroutine mhd_rhs

  pure real(dp) function max_inv_dt(sim) result(smax)
    type(mhd_sim_t), intent(in) :: sim
    integer :: i, j
    real(dp) :: r, u, v, w, p, cfx, cfy, inv_dx, inv_dy, s, s_eta
    logical :: rep
    smax = 0.0_dp
    inv_dx = 1.0_dp / sim%dx
    inv_dy = 1.0_dp / sim%dy
    do j = 1, sim%ny
      do i = 1, sim%nx
        call cons_to_prim_cell(sim%rho(i, j), sim%mx(i, j), sim%my(i, j), sim%mz(i, j), &
             sim%en(i, j), sim%bx(i, j), sim%by(i, j), sim%bz(i, j), sim%gamma, &
             r, u, v, w, p, rep)
        cfx = mhd_fast_speed(r, p, sim%bx(i, j), sim%by(i, j), sim%bz(i, j), sim%gamma)
        cfy = mhd_fast_speed(r, p, sim%by(i, j), sim%bx(i, j), sim%bz(i, j), sim%gamma)
        s = (abs(u) + cfx) * inv_dx + (abs(v) + cfy) * inv_dy
        if (s > smax) smax = s
      end do
    end do
    if (sim%eta > 0.0_dp) then
      s_eta = 4.0_dp * sim%eta * (inv_dx * inv_dx + inv_dy * inv_dy)
      if (s_eta > smax) smax = s_eta
    end if
  end function max_inv_dt

  pure subroutine enforce_positivity(sim)
    type(mhd_sim_t), intent(inout) :: sim
    integer :: i, j, reps
    real(dp) :: r, ke, me, eint, emin, inv_gm1
    inv_gm1 = 1.0_dp / (sim%gamma - 1.0_dp)
    reps = 0
    do j = 1, sim%ny
      do i = 1, sim%nx
        r = sim%rho(i, j)
        if (r < MHD_RHO_MIN) then
          sim%rho(i, j) = MHD_RHO_MIN
          r = MHD_RHO_MIN
          reps = reps + 1
        end if
        ke = 0.5_dp * (sim%mx(i, j)**2 + sim%my(i, j)**2 + sim%mz(i, j)**2) / r
        me = 0.5_dp * (sim%bx(i, j)**2 + sim%by(i, j)**2 + sim%bz(i, j)**2)
        eint = sim%en(i, j) - ke - me
        emin = MHD_P_MIN * inv_gm1
        if (eint < emin) then
          sim%en(i, j) = ke + me + emin
          reps = reps + 1
        end if
      end do
    end do
    sim%floor_repairs = sim%floor_repairs + reps
  end subroutine enforce_positivity

  pure subroutine step_ssprk2(sim, dt)
    type(mhd_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: dt
    integer :: nx, ny, i, j
    real(dp) :: dt_dy, dt_dx

    nx = sim%nx; ny = sim%ny
    dt_dy = dt / sim%dy
    dt_dx = dt / sim%dx

    ! Save U^n and staggered faces b^n.
    do concurrent (j = 1:ny, i = 1:nx)
      sim%rho1(i, j) = sim%rho(i, j)
      sim%mx1(i, j)  = sim%mx(i, j)
      sim%my1(i, j)  = sim%my(i, j)
      sim%mz1(i, j)  = sim%mz(i, j)
      sim%en1(i, j)  = sim%en(i, j)
      sim%bz1(i, j)  = sim%bz(i, j)
    end do
    do concurrent (j = 1:ny, i = 1:nx + 1)
      sim%bxf1(i, j) = sim%bx_f(i, j)
    end do
    do concurrent (j = 1:ny + 1, i = 1:nx)
      sim%byf1(i, j) = sim%by_f(i, j)
    end do

    ! Stage 1: U^(1) = U^n + dt * L(U^n), b^(1) = b^n + dt * CT(Ez^n).
    call mhd_rhs(sim)
    do concurrent (j = 1:ny, i = 1:nx)
      sim%rho(i, j) = sim%rho1(i, j) + dt * sim%fr(i, j)
      sim%mx(i, j)  = sim%mx1(i, j)  + dt * sim%fmx(i, j)
      sim%my(i, j)  = sim%my1(i, j)  + dt * sim%fmy(i, j)
      sim%mz(i, j)  = sim%mz1(i, j)  + dt * sim%fmz(i, j)
      sim%en(i, j)  = sim%en1(i, j)  + dt * sim%fen(i, j)
      sim%bz(i, j)  = sim%bz1(i, j)  + dt * sim%fbz(i, j)
    end do
    do concurrent (j = 1:ny, i = 1:nx + 1)
      sim%bx_f(i, j) = sim%bxf1(i, j) - dt_dy * (sim%ez_c(i, j + 1) - sim%ez_c(i, j))
    end do
    do concurrent (j = 1:ny + 1, i = 1:nx)
      sim%by_f(i, j) = sim%byf1(i, j) + dt_dx * (sim%ez_c(i + 1, j) - sim%ez_c(i, j))
    end do
    call sync_cell_b(sim)
    call enforce_positivity(sim)

    ! Stage 2: U^(n+1) = 0.5*(U^n + U^(1) + dt * L(U^(1))).
    call mhd_rhs(sim)
    do concurrent (j = 1:ny, i = 1:nx)
      sim%rho(i, j) = 0.5_dp * (sim%rho1(i, j) + sim%rho(i, j) + dt * sim%fr(i, j))
      sim%mx(i, j)  = 0.5_dp * (sim%mx1(i, j)  + sim%mx(i, j)  + dt * sim%fmx(i, j))
      sim%my(i, j)  = 0.5_dp * (sim%my1(i, j)  + sim%my(i, j)  + dt * sim%fmy(i, j))
      sim%mz(i, j)  = 0.5_dp * (sim%mz1(i, j)  + sim%mz(i, j)  + dt * sim%fmz(i, j))
      sim%en(i, j)  = 0.5_dp * (sim%en1(i, j)  + sim%en(i, j)  + dt * sim%fen(i, j))
      sim%bz(i, j)  = 0.5_dp * (sim%bz1(i, j)  + sim%bz(i, j)  + dt * sim%fbz(i, j))
    end do
    do concurrent (j = 1:ny, i = 1:nx + 1)
      sim%bx_f(i, j) = 0.5_dp * (sim%bxf1(i, j) + sim%bx_f(i, j) - &
                                 dt_dy * (sim%ez_c(i, j + 1) - sim%ez_c(i, j)))
    end do
    do concurrent (j = 1:ny + 1, i = 1:nx)
      sim%by_f(i, j) = 0.5_dp * (sim%byf1(i, j) + sim%by_f(i, j) + &
                                 dt_dx * (sim%ez_c(i + 1, j) - sim%ez_c(i, j)))
    end do
    call sync_cell_b(sim)
    call enforce_positivity(sim)

    sim%sim_time = sim%sim_time + dt
    sim%substeps_total = sim%substeps_total + 1
  end subroutine step_ssprk2

  !> Advance one adaptive CFL SSP-RK2 substep.
  pure subroutine mhd_step_cfl(sim, dt_used, dt_max)
    type(mhd_sim_t), intent(inout) :: sim
    real(dp), intent(out) :: dt_used
    real(dp), intent(in), optional :: dt_max
    real(dp) :: smax, dt_cfl

    if (present(dt_max)) then
      if (.not. ieee_is_finite(dt_max)) then
        dt_used = 0.0_dp; return
      end if
      if (dt_max <= 0.0_dp) then
        dt_used = 0.0_dp; return
      end if
    end if
    smax = max_inv_dt(sim)
    if (smax > 1.0e-12_dp) then
      dt_cfl = sim%cfl / max(1.0e-12_dp, smax)
    else
      dt_cfl = sim%cfl * min(sim%dx, sim%dy)
    end if
    if (present(dt_max)) then
      dt_used = min(dt_cfl, dt_max)
    else
      dt_used = dt_cfl
    end if
    call step_ssprk2(sim, dt_used)
    sim%step_count = sim%step_count + 1
    call refresh_mhd_vis_cache(sim)
  end subroutine mhd_step_cfl

  !> Advance the MHD solver by exact physical interval dt_target via CFL substeps.
  pure subroutine mhd_step(sim, dt_target)
    type(mhd_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: dt_target
    integer, parameter :: MAX_SUBSTEPS = 128
    real(dp) :: rem, smax, dt_sub
    integer :: sub

    if (.not. ieee_is_finite(dt_target)) return
    if (dt_target <= 0.0_dp) return
    rem = dt_target
    do sub = 1, MAX_SUBSTEPS
      if (rem <= 1.0e-14_dp * dt_target) exit
      smax = max_inv_dt(sim)
      if (smax > 1.0e-12_dp) then
        dt_sub = min(rem, sim%cfl / max(1.0e-12_dp, smax))
      else
        dt_sub = rem
      end if
      call step_ssprk2(sim, dt_sub)
      rem = rem - dt_sub
    end do
    sim%step_count = sim%step_count + 1
    call refresh_mhd_vis_cache(sim)
  end subroutine mhd_step

  !> Preset 1: Orszag-Tang (1979) 2D MHD Vortex Turbulence ([0,1]^2, gamma=5/3).
  pure subroutine mhd_init_orszag_tang(sim)
    type(mhd_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j
    real(dp) :: b0, rho0, p0, x, y, u, v, inv_gm1, bx_c, by_c
    real(dp) :: az_b, az_t, az_l, az_r, xc, yc

    call reset_clock(sim)
    sim%preset_kind = MHD_PRESET_ORSZAG
    sim%bc_x = MHD_BC_PERIODIC
    sim%bc_y = MHD_BC_PERIODIC
    sim%gamma = 5.0_dp / 3.0_dp
    sim%eta = 0.0_dp
    sim%lx = 1.0_dp; sim%ly = 1.0_dp
    sim%dx = sim%lx / real(sim%nx, dp)
    sim%dy = sim%ly / real(sim%ny, dp)
    nx = sim%nx; ny = sim%ny
    b0 = 1.0_dp / sqrt(4.0_dp * PI_DP)
    rho0 = 25.0_dp / (36.0_dp * PI_DP)
    p0 = 5.0_dp / (12.0_dp * PI_DP)
    inv_gm1 = 1.0_dp / (sim%gamma - 1.0_dp)

    ! Initialize staggered faces from exact periodic corner vector potential Az.
    do concurrent (j = 1:ny, i = 1:nx + 1) local(xc, y, az_b, az_t)
      xc = real(i - 1, dp) * sim%dx
      y  = real(j - 1, dp) * sim%dy
      az_b = (b0 / (2.0_dp * PI_DP)) * (cos(2.0_dp * PI_DP * y) + 0.5_dp * cos(4.0_dp * PI_DP * xc))
      y  = real(j, dp) * sim%dy
      az_t = (b0 / (2.0_dp * PI_DP)) * (cos(2.0_dp * PI_DP * y) + 0.5_dp * cos(4.0_dp * PI_DP * xc))
      sim%bx_f(i, j) = (az_t - az_b) / sim%dy
    end do
    do concurrent (j = 1:ny + 1, i = 1:nx) local(yc, x, az_l, az_r)
      yc = real(j - 1, dp) * sim%dy
      x  = real(i - 1, dp) * sim%dx
      az_l = (b0 / (2.0_dp * PI_DP)) * (cos(2.0_dp * PI_DP * yc) + 0.5_dp * cos(4.0_dp * PI_DP * x))
      x  = real(i, dp) * sim%dx
      az_r = (b0 / (2.0_dp * PI_DP)) * (cos(2.0_dp * PI_DP * yc) + 0.5_dp * cos(4.0_dp * PI_DP * x))
      sim%by_f(i, j) = -(az_r - az_l) / sim%dx
    end do
    call sync_cell_b(sim)

    do concurrent (j = 1:ny, i = 1:nx) local(x, y, u, v, bx_c, by_c)
      x = (real(i, dp) - 0.5_dp) * sim%dx
      y = (real(j, dp) - 0.5_dp) * sim%dy
      u = -sin(2.0_dp * PI_DP * y)
      v =  sin(2.0_dp * PI_DP * x)
      bx_c = sim%bx(i, j)
      by_c = sim%by(i, j)
      sim%rho(i, j) = rho0
      sim%mx(i, j)  = rho0 * u
      sim%my(i, j)  = rho0 * v
      sim%mz(i, j)  = 0.0_dp
      sim%bz(i, j)  = 0.0_dp
      sim%en(i, j)  = p0 * inv_gm1 + 0.5_dp * rho0 * (u * u + v * v) + 0.5_dp * (bx_c * bx_c + by_c * by_c)
    end do
    call refresh_mhd_vis_cache(sim)
  end subroutine mhd_init_orszag_tang

  !> Exact periodic double Harris sheet vector potential Az(x, y).
  pure real(dp) function harris_az(x, y, lx, ly, b0, a, eps_p, c_lin) result(az)
    real(dp), intent(in) :: x, y, lx, ly, b0, a, eps_p, c_lin
    real(dp) :: d1, d2, lc1, lc2
    d1 = abs(y - 0.25_dp * ly) / a
    d2 = abs(y - 0.75_dp * ly) / a
    ! Numerically stable log(cosh(z)) = z + log(1 + exp(-2z)) - log(2) (no overflow!).
    lc1 = d1 + log(1.0_dp + exp(-2.0_dp * d1)) - log(2.0_dp)
    lc2 = d2 + log(1.0_dp + exp(-2.0_dp * d2)) - log(2.0_dp)
    az = b0 * (a * (lc1 - lc2) - c_lin * (y - 0.5_dp * ly)) + &
         eps_p * b0 * a * cos(2.0_dp * PI_DP * x / lx) * sin(2.0_dp * PI_DP * y / ly)
  end function harris_az

  !> Preset 2: Resistive Double Harris Current-Sheet Magnetic Reconnection.
  pure subroutine mhd_init_reconnection(sim, eta_in, b0_in, eps_in)
    type(mhd_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: eta_in, b0_in, eps_in
    integer :: nx, ny, i, j
    real(dp) :: b0, a, eps_p, p0, rho0, inv_gm1, c_lin
    real(dp) :: z1, z2, lc1, lc2, xc, yc, az_b, az_t, az_l, az_r, bx_c, by_c, p_c

    call reset_clock(sim)
    sim%preset_kind = MHD_PRESET_RECONNECTION
    sim%bc_x = MHD_BC_PERIODIC
    sim%bc_y = MHD_BC_PERIODIC
    sim%gamma = 5.0_dp / 3.0_dp
    sim%eta = 1.5e-3_dp
    if (present(eta_in)) then
      if (ieee_is_finite(eta_in)) sim%eta = max(0.0_dp, min(0.05_dp, eta_in))
    end if
    b0 = 1.0_dp
    if (present(b0_in)) then
      if (ieee_is_finite(b0_in)) b0 = max(0.25_dp, min(3.0_dp, b0_in))
    end if
    eps_p = 0.25_dp
    if (present(eps_in)) then
      if (ieee_is_finite(eps_in)) eps_p = max(0.0_dp, min(1.0_dp, eps_in))
    end if

    sim%lx = 2.0_dp
    sim%ly = 1.0_dp
    sim%dx = sim%lx / real(sim%nx, dp)
    sim%dy = sim%ly / real(sim%ny, dp)
    nx = sim%nx; ny = sim%ny
    a = 0.05_dp * sim%ly
    z1 = 0.25_dp * sim%ly / a
    z2 = 0.75_dp * sim%ly / a
    lc1 = z1 + log(1.0_dp + exp(-2.0_dp * z1)) - log(2.0_dp)
    lc2 = z2 + log(1.0_dp + exp(-2.0_dp * z2)) - log(2.0_dp)
    c_lin = 2.0_dp * (a / sim%ly) * (lc2 - lc1)

    do concurrent (j = 1:ny, i = 1:nx + 1) local(xc, az_b, az_t)
      xc = real(i - 1, dp) * sim%dx
      az_b = harris_az(xc, real(j - 1, dp) * sim%dy, sim%lx, sim%ly, b0, a, eps_p, c_lin)
      az_t = harris_az(xc, real(j, dp) * sim%dy, sim%lx, sim%ly, b0, a, eps_p, c_lin)
      sim%bx_f(i, j) = (az_t - az_b) / sim%dy
    end do
    do concurrent (j = 1:ny + 1, i = 1:nx) local(yc, az_l, az_r)
      yc = real(j - 1, dp) * sim%dy
      az_l = harris_az(real(i - 1, dp) * sim%dx, yc, sim%lx, sim%ly, b0, a, eps_p, c_lin)
      az_r = harris_az(real(i, dp) * sim%dx, yc, sim%lx, sim%ly, b0, a, eps_p, c_lin)
      sim%by_f(i, j) = -(az_r - az_l) / sim%dx
    end do
    call sync_cell_b(sim)

    p0 = 0.25_dp * b0 * b0
    rho0 = 1.0_dp
    inv_gm1 = 1.0_dp / (sim%gamma - 1.0_dp)
    do concurrent (j = 1:ny, i = 1:nx) local(bx_c, by_c, p_c)
      bx_c = sim%bx(i, j)
      by_c = sim%by(i, j)
      ! Harris total pressure balance p + 0.5*B^2 = const across the sheet.
      p_c = max(0.05_dp, p0 + 0.5_dp * max(0.0_dp, b0 * b0 - (bx_c * bx_c + by_c * by_c)))
      sim%rho(i, j) = rho0 * (0.35_dp + 0.65_dp * p_c / max(0.05_dp, p0 + 0.5_dp * b0 * b0))
      sim%mx(i, j)  = 0.0_dp
      sim%my(i, j)  = 0.0_dp
      sim%mz(i, j)  = 0.0_dp
      sim%bz(i, j)  = 0.0_dp
      sim%en(i, j)  = p_c * inv_gm1 + 0.5_dp * (bx_c * bx_c + by_c * by_c)
    end do
    call refresh_mhd_vis_cache(sim)
  end subroutine mhd_init_reconnection

  !> Modulate MHD magnetic reconnection drive from NOAA SWPC planetary Kp (0..9).
  pure subroutine mhd_apply_solar_kp(sim, kp)
    type(mhd_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: kp
    real(dp) :: k_cl, b0, eps_p, eta_v
    if (.not. ieee_is_finite(kp)) return
    k_cl = max(0.0_dp, min(9.0_dp, kp))
    sim%solar_kp = k_cl
    b0 = 0.85_dp + 0.14_dp * k_cl
    eps_p = 0.16_dp + 0.045_dp * k_cl
    eta_v = 1.0e-3_dp + 3.0e-4_dp * k_cl
    call mhd_init_reconnection(sim, eta_in=eta_v, b0_in=b0, eps_in=eps_p)
    sim%solar_kp = k_cl
  end subroutine mhd_apply_solar_kp

  !> Preset 3: Brio-Wu (1988) 1D MHD Coplanar Shock Tube (gamma=2.0, Bx=0.75).
  pure subroutine mhd_init_brio_wu(sim)
    type(mhd_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j
    real(dp) :: x, rho_c, p_c, bx_c, by_c, inv_gm1

    call reset_clock(sim)
    sim%preset_kind = MHD_PRESET_BRIOWU
    sim%bc_x = MHD_BC_OUTFLOW
    sim%bc_y = MHD_BC_PERIODIC
    sim%gamma = 2.0_dp
    sim%eta = 0.0_dp
    sim%lx = 1.0_dp
    sim%ly = max(0.25_dp, real(sim%ny, dp) / real(max(1, sim%nx), dp))
    sim%dx = sim%lx / real(sim%nx, dp)
    sim%dy = sim%ly / real(sim%ny, dp)
    nx = sim%nx; ny = sim%ny
    inv_gm1 = 1.0_dp / (sim%gamma - 1.0_dp)

    bx_c = 0.75_dp
    do concurrent (j = 1:ny, i = 1:nx + 1)
      sim%bx_f(i, j) = bx_c
    end do
    do concurrent (j = 1:ny + 1, i = 1:nx) local(x)
      x = (real(i, dp) - 0.5_dp) * sim%dx
      sim%by_f(i, j) = merge(1.0_dp, -1.0_dp, x < 0.5_dp)
    end do
    call sync_cell_b(sim)

    do concurrent (j = 1:ny, i = 1:nx) local(x, rho_c, p_c, by_c)
      x = (real(i, dp) - 0.5_dp) * sim%dx
      if (x < 0.5_dp) then
        rho_c = 1.0_dp; p_c = 1.0_dp; by_c = 1.0_dp
      else
        rho_c = 0.125_dp; p_c = 0.1_dp; by_c = -1.0_dp
      end if
      sim%rho(i, j) = rho_c
      sim%mx(i, j)  = 0.0_dp
      sim%my(i, j)  = 0.0_dp
      sim%mz(i, j)  = 0.0_dp
      sim%bz(i, j)  = 0.0_dp
      sim%en(i, j)  = p_c * inv_gm1 + 0.5_dp * (bx_c * bx_c + by_c * by_c)
    end do
    call refresh_mhd_vis_cache(sim)
  end subroutine mhd_init_brio_wu

  !> Exact analytical Toth (2000) oblique circularly polarized Alfven wave at (x, y, t).
  pure subroutine mhd_alfven_exact(x, y, t, rho, u, v, w, p, bx, by, bz)
    real(dp), intent(in) :: x, y, t
    real(dp), intent(out) :: rho, u, v, w, p, bx, by, bz
    real(dp), parameter :: SQRT2 = 1.4142135623730950488_dp
    real(dp), parameter :: INV_SQRT2 = 1.0_dp / SQRT2
    real(dp), parameter :: AMP = 0.1_dp
    real(dp) :: xi, phi, s_p, c_p

    xi = (x + y) * INV_SQRT2
    phi = 2.0_dp * PI_DP * (xi + t)
    s_p = AMP * sin(phi)
    c_p = AMP * cos(phi)
    rho = 1.0_dp
    p   = 0.1_dp
    u   = -s_p * INV_SQRT2
    v   =  s_p * INV_SQRT2
    w   =  c_p
    bx  = (1.0_dp - s_p) * INV_SQRT2
    by  = (1.0_dp + s_p) * INV_SQRT2
    bz  =  c_p
  end subroutine mhd_alfven_exact

  !> Preset 4: Toth (2000) Oblique Circularly Polarized Alfven Wave (45 deg, T=1.0).
  pure subroutine mhd_init_alfven(sim)
    type(mhd_sim_t), intent(inout) :: sim
    real(dp), parameter :: SQRT2 = 1.4142135623730950488_dp
    real(dp), parameter :: INV_SQRT2 = 1.0_dp / SQRT2
    real(dp), parameter :: AMP = 0.1_dp
    integer :: nx, ny, i, j
    real(dp) :: xc, yc, x, y, az_b, az_t, az_l, az_r
    real(dp) :: r_c, u_c, v_c, w_c, p_c, bx_c, by_c, bz_c, inv_gm1

    call reset_clock(sim)
    sim%preset_kind = MHD_PRESET_ALFVEN
    sim%bc_x = MHD_BC_PERIODIC
    sim%bc_y = MHD_BC_PERIODIC
    sim%gamma = 5.0_dp / 3.0_dp
    sim%eta = 0.0_dp
    sim%lx = SQRT2
    sim%ly = SQRT2
    sim%dx = sim%lx / real(sim%nx, dp)
    sim%dy = sim%ly / real(sim%ny, dp)
    nx = sim%nx; ny = sim%ny
    inv_gm1 = 1.0_dp / (sim%gamma - 1.0_dp)

    ! Exact divergence-free staggered initialization via Az = (AMP/(2*pi)) * cos(2*pi*(x+y)/sqrt(2)).
    do concurrent (j = 1:ny, i = 1:nx + 1) local(xc, az_b, az_t)
      xc = real(i - 1, dp) * sim%dx
      az_b = (AMP / (2.0_dp * PI_DP)) * cos(2.0_dp * PI_DP * (xc + real(j - 1, dp) * sim%dy) * INV_SQRT2)
      az_t = (AMP / (2.0_dp * PI_DP)) * cos(2.0_dp * PI_DP * (xc + real(j, dp) * sim%dy) * INV_SQRT2)
      sim%bx_f(i, j) = INV_SQRT2 + (az_t - az_b) / sim%dy
    end do
    do concurrent (j = 1:ny + 1, i = 1:nx) local(yc, az_l, az_r)
      yc = real(j - 1, dp) * sim%dy
      az_l = (AMP / (2.0_dp * PI_DP)) * cos(2.0_dp * PI_DP * (real(i - 1, dp) * sim%dx + yc) * INV_SQRT2)
      az_r = (AMP / (2.0_dp * PI_DP)) * cos(2.0_dp * PI_DP * (real(i, dp) * sim%dx + yc) * INV_SQRT2)
      sim%by_f(i, j) = INV_SQRT2 - (az_r - az_l) / sim%dx
    end do
    call sync_cell_b(sim)

    do concurrent (j = 1:ny, i = 1:nx) local(x, y, r_c, u_c, v_c, w_c, p_c, bx_c, by_c, bz_c)
      x = (real(i, dp) - 0.5_dp) * sim%dx
      y = (real(j, dp) - 0.5_dp) * sim%dy
      call mhd_alfven_exact(x, y, 0.0_dp, r_c, u_c, v_c, w_c, p_c, bx_c, by_c, bz_c)
      bx_c = sim%bx(i, j)
      by_c = sim%by(i, j)
      sim%rho(i, j) = r_c
      sim%mx(i, j)  = r_c * u_c
      sim%my(i, j)  = r_c * v_c
      sim%mz(i, j)  = r_c * w_c
      sim%bz(i, j)  = bz_c
      sim%en(i, j)  = p_c * inv_gm1 + 0.5_dp * r_c * (u_c * u_c + v_c * v_c + w_c * w_c) + &
                      0.5_dp * (bx_c * bx_c + by_c * by_c + bz_c * bz_c)
    end do
    call refresh_mhd_vis_cache(sim)
  end subroutine mhd_init_alfven

  pure subroutine mhd_init_preset(sim, preset_id)
    type(mhd_sim_t), intent(inout) :: sim
    integer, intent(in) :: preset_id
    select case (preset_id)
    case (MHD_PRESET_RECONNECTION)
      call mhd_init_reconnection(sim)
    case (MHD_PRESET_BRIOWU)
      call mhd_init_brio_wu(sim)
    case (MHD_PRESET_ALFVEN)
      call mhd_init_alfven(sim)
    case default
      call mhd_init_orszag_tang(sim)
    end select
  end subroutine mhd_init_preset

  !> Inject a divergence-free magnetic flux-rope + thermal flare at normalized (gx, gy).
  !> Perturbs staggered faces via curl(delta_Az) so div_h(B) remains < 1e-14.
  pure subroutine mhd_stir(sim, gx, gy, strength)
    type(mhd_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, strength
    integer :: nx, ny, i, j
    real(dp) :: cx, cy, sig, amp, str, xc, yc, dx_p, dy_p, r2, w, az_b, az_t, az_l, az_r
    real(dp) :: db2_old, db2_new, x, y

    if (.not. ieee_is_finite(gx) .or. .not. ieee_is_finite(gy) .or. .not. ieee_is_finite(strength)) return
    nx = sim%nx; ny = sim%ny
    if (nx <= 0 .or. ny <= 0) return

    str = max(-3.0_dp, min(3.0_dp, real(strength, dp)))
    cx = max(0.08_dp, min(0.92_dp, real(gx, dp))) * sim%lx
    cy = max(0.08_dp, min(0.92_dp, real(gy, dp))) * sim%ly
    sig = 0.085_dp * min(sim%lx, sim%ly)
    amp = 0.08_dp * sig * str

    do concurrent (j = 1:ny, i = 1:nx + 1) local(xc, dx_p, dy_p, az_b, az_t)
      xc = real(i - 1, dp) * sim%dx
      dx_p = xc - cx
      if (sim%bc_x == MHD_BC_PERIODIC) dx_p = dx_p - sim%lx * nint(dx_p / sim%lx)
      dy_p = real(j - 1, dp) * sim%dy - cy
      if (sim%bc_y == MHD_BC_PERIODIC) dy_p = dy_p - sim%ly * nint(dy_p / sim%ly)
      az_b = amp * exp(-(dx_p * dx_p + dy_p * dy_p) / (sig * sig))
      dy_p = real(j, dp) * sim%dy - cy
      if (sim%bc_y == MHD_BC_PERIODIC) dy_p = dy_p - sim%ly * nint(dy_p / sim%ly)
      az_t = amp * exp(-(dx_p * dx_p + dy_p * dy_p) / (sig * sig))
      sim%bx_f(i, j) = sim%bx_f(i, j) + (az_t - az_b) / sim%dy
    end do
    do concurrent (j = 1:ny + 1, i = 1:nx) local(yc, dx_p, dy_p, az_l, az_r)
      yc = real(j - 1, dp) * sim%dy
      dy_p = yc - cy
      if (sim%bc_y == MHD_BC_PERIODIC) dy_p = dy_p - sim%ly * nint(dy_p / sim%ly)
      dx_p = real(i - 1, dp) * sim%dx - cx
      if (sim%bc_x == MHD_BC_PERIODIC) dx_p = dx_p - sim%lx * nint(dx_p / sim%lx)
      az_l = amp * exp(-(dx_p * dx_p + dy_p * dy_p) / (sig * sig))
      dx_p = real(i, dp) * sim%dx - cx
      if (sim%bc_x == MHD_BC_PERIODIC) dx_p = dx_p - sim%lx * nint(dx_p / sim%lx)
      az_r = amp * exp(-(dx_p * dx_p + dy_p * dy_p) / (sig * sig))
      sim%by_f(i, j) = sim%by_f(i, j) - (az_r - az_l) / sim%dx
    end do

    do concurrent (j = 1:ny, i = 1:nx) local(x, y, dx_p, dy_p, r2, w, db2_old, db2_new)
      db2_old = 0.5_dp * (sim%bx(i, j)**2 + sim%by(i, j)**2)
      sim%bx(i, j) = 0.5_dp * (sim%bx_f(i, j) + sim%bx_f(i + 1, j))
      sim%by(i, j) = 0.5_dp * (sim%by_f(i, j) + sim%by_f(i, j + 1))
      db2_new = 0.5_dp * (sim%bx(i, j)**2 + sim%by(i, j)**2)
      x = (real(i, dp) - 0.5_dp) * sim%dx
      y = (real(j, dp) - 0.5_dp) * sim%dy
      dx_p = x - cx
      if (sim%bc_x == MHD_BC_PERIODIC) dx_p = dx_p - sim%lx * nint(dx_p / sim%lx)
      dy_p = y - cy
      if (sim%bc_y == MHD_BC_PERIODIC) dy_p = dy_p - sim%ly * nint(dy_p / sim%ly)
      r2 = (dx_p * dx_p + dy_p * dy_p) / (sig * sig)
      w = exp(-r2)
      ! Adjust total energy for new magnetic energy + mild plasma heating pulse.
      sim%en(i, j) = sim%en(i, j) + (db2_new - db2_old) + 0.12_dp * abs(str) * w
    end do
    call enforce_positivity(sim)
    call refresh_mhd_vis_cache(sim)
  end subroutine mhd_stir

  pure subroutine mhd_pulse(sim)
    type(mhd_sim_t), intent(inout) :: sim
    call mhd_stir(sim, 0.50_sp, 0.50_sp, 1.35_sp)
  end subroutine mhd_pulse

  !> Double-precision diagnostics including exact discrete max|div_h(B)|.
  pure subroutine mhd_diagnostics(sim, dg)
    type(mhd_sim_t), intent(in) :: sim
    type(mhd_diag_t), intent(out) :: dg
    integer :: nx, ny, i, j
    real(dp) :: row_r(MHD_MAX_DIM), row_mx(MHD_MAX_DIM), row_my(MHD_MAX_DIM)
    real(dp) :: row_en(MHD_MAX_DIM), row_ke(MHD_MAX_DIM), row_me(MHD_MAX_DIM), row_ie(MHD_MAX_DIM)
    real(dp) :: col_r(MHD_MAX_DIM), col_mx(MHD_MAX_DIM), col_my(MHD_MAX_DIM)
    real(dp) :: col_en(MHD_MAX_DIM), col_ke(MHD_MAX_DIM), col_me(MHD_MAX_DIM), col_ie(MHD_MAX_DIM)
    real(dp) :: cell_vol, inv_dx, inv_dy, r, u, v, w, p, ke_c, me_c, ie_c, div_b, bmag, va, am, jz_c
    logical :: rep

    nx = sim%nx; ny = sim%ny
    cell_vol = sim%dx * sim%dy
    inv_dx = 1.0_dp / sim%dx
    inv_dy = 1.0_dp / sim%dy

    dg%min_rho = huge(1.0_dp)
    dg%max_rho = 0.0_dp
    dg%min_p   = huge(1.0_dp)
    dg%max_div_b = 0.0_dp
    dg%max_jz    = 0.0_dp
    dg%max_b     = 0.0_dp
    dg%max_alfven_m = 0.0_dp
    dg%floor_repairs = sim%floor_repairs

    do j = 1, ny
      do i = 1, nx
        call cons_to_prim_cell(sim%rho(i, j), sim%mx(i, j), sim%my(i, j), sim%mz(i, j), &
             sim%en(i, j), sim%bx(i, j), sim%by(i, j), sim%bz(i, j), sim%gamma, &
             r, u, v, w, p, rep)
        ke_c = 0.5_dp * r * (u * u + v * v + w * w)
        me_c = 0.5_dp * (sim%bx(i, j)**2 + sim%by(i, j)**2 + sim%bz(i, j)**2)
        ie_c = p / (sim%gamma - 1.0_dp)
        row_r(i)  = sim%rho(i, j)
        row_mx(i) = sim%mx(i, j)
        row_my(i) = sim%my(i, j)
        row_en(i) = sim%en(i, j)
        row_ke(i) = ke_c
        row_me(i) = me_c
        row_ie(i) = ie_c

        div_b = abs((sim%bx_f(i + 1, j) - sim%bx_f(i, j)) * inv_dx + &
                    (sim%by_f(i, j + 1) - sim%by_f(i, j)) * inv_dy)
        if (div_b > dg%max_div_b) dg%max_div_b = div_b
        bmag = sqrt(sim%bx(i, j)**2 + sim%by(i, j)**2 + sim%bz(i, j)**2)
        if (bmag > dg%max_b) dg%max_b = bmag
        if (r < dg%min_rho) dg%min_rho = r
        if (r > dg%max_rho) dg%max_rho = r
        if (p < dg%min_p)   dg%min_p   = p
        va = bmag / sqrt(max(MHD_RHO_MIN, r))
        if (va > 1.0e-8_dp) then
          am = sqrt(u * u + v * v + w * w) / max(1.0e-8_dp, va)
          if (am > dg%max_alfven_m) dg%max_alfven_m = am
        end if
        jz_c = abs(sim%vis_jz(i, j))
        if (jz_c > dg%max_jz) dg%max_jz = jz_c
      end do
      col_r(j)  = pairwise_sum_dp(row_r,  1, nx)
      col_mx(j) = pairwise_sum_dp(row_mx, 1, nx)
      col_my(j) = pairwise_sum_dp(row_my, 1, nx)
      col_en(j) = pairwise_sum_dp(row_en, 1, nx)
      col_ke(j) = pairwise_sum_dp(row_ke, 1, nx)
      col_me(j) = pairwise_sum_dp(row_me, 1, nx)
      col_ie(j) = pairwise_sum_dp(row_ie, 1, nx)
    end do

    dg%mass       = pairwise_sum_dp(col_r,  1, ny) * cell_vol
    dg%mom_x      = pairwise_sum_dp(col_mx, 1, ny) * cell_vol
    dg%mom_y      = pairwise_sum_dp(col_my, 1, ny) * cell_vol
    dg%energy     = pairwise_sum_dp(col_en, 1, ny) * cell_vol
    dg%ke         = pairwise_sum_dp(col_ke, 1, ny) * cell_vol
    dg%mag_energy = pairwise_sum_dp(col_me, 1, ny) * cell_vol
    dg%int_energy = pairwise_sum_dp(col_ie, 1, ny) * cell_vol
    dg%max_div_b_rel = dg%max_div_b * min(sim%dx, sim%dy) / max(1.0e-12_dp, dg%max_b)
  end subroutine mhd_diagnostics

  !> Refresh preallocated current density |Jz|, |B|, and normalized rho cache.
  pure subroutine refresh_mhd_vis_cache(sim)
    type(mhd_sim_t), intent(inout) :: sim
    integer :: nx, ny, i, j, im, ip, jm, jp
    real(dp) :: inv_2dx, inv_2dy, dby_dx, dbx_dy, jz_v, bmag, r_v
    real(dp) :: jz_hi, b_hi, r_lo, r_hi

    nx = sim%nx; ny = sim%ny
    inv_2dx = 0.5_dp / sim%dx
    inv_2dy = 0.5_dp / sim%dy

    do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, dby_dx, dbx_dy, jz_v, bmag)
      if (sim%bc_x == MHD_BC_PERIODIC) then
        im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
      else
        im = max(1, i - 1); ip = min(nx, i + 1)
      end if
      if (sim%bc_y == MHD_BC_PERIODIC) then
        jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
      else
        jm = max(1, j - 1); jp = min(ny, j + 1)
      end if

      dby_dx = (sim%by(ip, j) - sim%by(im, j)) * inv_2dx
      dbx_dy = (sim%bx(i, jp) - sim%bx(i, jm)) * inv_2dy
      jz_v = dby_dx - dbx_dy
      bmag = sqrt(sim%bx(i, j)**2 + sim%by(i, j)**2 + sim%bz(i, j)**2)
      sim%vis_jz(i, j)   = jz_v
      sim%vis_bmag(i, j) = bmag
      sim%vis_rho(i, j)  = sim%rho(i, j)
      sim%vis_bx(i, j)   = sim%bx(i, j)
      sim%vis_by(i, j)   = sim%by(i, j)
    end do

    jz_hi = 1.0e-6_dp
    b_hi  = 1.0e-6_dp
    r_lo  = huge(1.0_dp)
    r_hi  = -huge(1.0_dp)
    do j = 1, ny
      do i = 1, nx
        jz_v = abs(sim%vis_jz(i, j))
        if (jz_v > jz_hi) jz_hi = jz_v
        if (sim%vis_bmag(i, j) > b_hi) b_hi = sim%vis_bmag(i, j)
        r_v = sim%vis_rho(i, j)
        if (r_v < r_lo) r_lo = r_v
        if (r_v > r_hi) r_hi = r_v
      end do
    end do
    sim%vis_jzmax  = jz_hi
    sim%vis_bmax   = b_hi
    sim%vis_rhomin = r_lo
    sim%vis_rhomax = max(r_lo + 1.0e-6_dp, r_hi)
  end subroutine refresh_mhd_vis_cache

  pure subroutine mhd_display_field(sim, out_f)
    type(mhd_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_f(sim%nx, sim%ny)
    integer :: nx, ny, i, j
    real(dp) :: jz_n, bm_n, rn, val, inv_dr

    nx = sim%nx; ny = sim%ny
    inv_dr = 1.0_dp / max(1.0e-6_dp, sim%vis_rhomax - sim%vis_rhomin)
    do concurrent (j = 1:ny, i = 1:nx) local(jz_n, bm_n, rn, val)
      jz_n = min(1.0_dp, log(1.0_dp + 12.0_dp * abs(sim%vis_jz(i, j)) / sim%vis_jzmax) / log(13.0_dp))
      bm_n = min(1.0_dp, sim%vis_bmag(i, j) / sim%vis_bmax)
      rn   = max(0.0_dp, min(1.0_dp, (sim%vis_rho(i, j) - sim%vis_rhomin) * inv_dr))
      select case (sim%view_mode)
      case (MHD_VIEW_CURRENT)
        val = jz_n
      case (MHD_VIEW_BMAG)
        val = bm_n
      case (MHD_VIEW_DENSITY)
        val = rn
      case default
        val = min(1.0_dp, 0.30_dp * rn + 0.32_dp * bm_n + 0.65_dp * jz_n)
      end select
      out_f(i, ny - j + 1) = real(max(0.0_dp, min(1.0_dp, val)), sp)
    end do
  end subroutine mhd_display_field

  !> Bilinear sample of a 2D cell array at continuous grid coordinates (fx, fy) in [1..nx] x [1..ny].
  pure real(dp) function sample_bilin_mhd(arr, nx, ny, fx, fy, bc_x, bc_y) result(v)
    integer, intent(in) :: nx, ny, bc_x, bc_y
    real(dp), intent(in) :: arr(nx, ny), fx, fy
    integer :: i0, i1, j0, j1
    real(dp) :: gx, gy, tx, ty

    if (bc_x == MHD_BC_PERIODIC) then
      gx = modulo(fx - 1.0_dp, real(nx, dp)) + 1.0_dp
      i0 = floor(gx)
      tx = gx - real(i0, dp)
      i0 = max(1, min(nx, i0))
      i1 = merge(1, i0 + 1, i0 == nx)
    else
      gx = max(1.0_dp, min(real(nx, dp), fx))
      i0 = min(nx - 1, max(1, floor(gx)))
      tx = gx - real(i0, dp)
      i1 = i0 + 1
    end if

    if (bc_y == MHD_BC_PERIODIC) then
      gy = modulo(fy - 1.0_dp, real(ny, dp)) + 1.0_dp
      j0 = floor(gy)
      ty = gy - real(j0, dp)
      j0 = max(1, min(ny, j0))
      j1 = merge(1, j0 + 1, j0 == ny)
    else
      gy = max(1.0_dp, min(real(ny, dp), fy))
      j0 = min(ny - 1, max(1, floor(gy)))
      ty = gy - real(j0, dp)
      j1 = j0 + 1
    end if

    v = (1.0_dp - ty) * ((1.0_dp - tx) * arr(i0, j0) + tx * arr(i1, j0)) + &
        ty            * ((1.0_dp - tx) * arr(i0, j1) + tx * arr(i1, j1))
  end function sample_bilin_mhd

  !> Stateless overflow-free 64-bit spatial white-noise hash in [0, 1] for magnetic-field LIC.
  pure real(dp) function mhd_noise2d(ix, iy) result(h)
    integer, intent(in) :: ix, iy
    integer(i64) :: k
    k = iand(int(ix, i64) * 37476139_i64 + int(iy, i64) * 66826526_i64 + 144269504_i64, 2147483647_i64)
    k = ieor(k, ishft(k, -13))
    k = iand(k, 2147483647_i64) * 1103515245_i64 + 12345_i64
    k = ieor(k, ishft(k, -16))
    h = real(iand(k, 65535_i64), dp) / 65535.0_dp
  end function mhd_noise2d

  !> Zero-churn 24-bit RGB magnetoplasma renderer with incandescent current sheets
  !> and embedded magnetic-field LIC streamlines (do concurrent).
  pure subroutine mhd_render_rgb(sim, plut, display_prof, rgb, w_px, h_px)
    type(mhd_sim_t), intent(in) :: sim
    type(palette_lut_t), intent(in) :: plut
    integer, intent(in) :: display_prof, w_px, h_px
    integer, intent(out) :: rgb(3, w_px, h_px)

    integer :: nx, ny, px, py, s_step, dir_s, bc_x, bc_y
    real(dp) :: fx, fy, jz_v, jz_n, bm_v, bm_n, rn, inv_dr
    real(dp) :: sx, sy, bx_s, by_s, b2_s, inv_bs, lic_acc, lic_w, lic_v, n_s
    real(dp) :: rr, gg, bb, lum, jz_glow, jz_core, cr, cg, cb
    real(dp) :: log_denom

    nx = sim%nx; ny = sim%ny
    bc_x = sim%bc_x; bc_y = sim%bc_y
    inv_dr = 1.0_dp / max(1.0e-6_dp, sim%vis_rhomax - sim%vis_rhomin)
    log_denom = log(13.0_dp)

    do py = 1, h_px
      do px = 1, w_px
      ! Row py=1 is top of image -> y = ny (matches standard Swirltran vertical convention).
      fx = 1.0_dp + (real(px, dp) - 0.5_dp) / real(max(1, w_px), dp) * real(nx - 1, dp)
      fy = real(ny, dp) - (real(py, dp) - 0.5_dp) / real(max(1, h_px), dp) * real(ny - 1, dp)

      jz_v = sample_bilin_mhd(sim%vis_jz,   nx, ny, fx, fy, bc_x, bc_y)
      bm_v = sample_bilin_mhd(sim%vis_bmag, nx, ny, fx, fy, bc_x, bc_y)
      rn   = max(0.0_dp, min(1.0_dp, &
                 (sample_bilin_mhd(sim%vis_rho, nx, ny, fx, fy, bc_x, bc_y) - sim%vis_rhomin) * inv_dr))
      jz_n = min(1.0_dp, log(1.0_dp + 12.0_dp * abs(jz_v) / sim%vis_jzmax) / log_denom)
      bm_n = max(0.0_dp, min(1.0_dp, bm_v / max(1.0e-12_dp, sim%vis_bmax)))

      ! Short symmetric 7-tap magnetic-field LIC along (Bx, By) for crisp field-line filaments.
      lic_acc = mhd_noise2d(nint(fx * 2.0_dp), nint(fy * 2.0_dp))
      lic_w   = 1.0_dp
      do dir_s = -1, 1, 2
        sx = fx; sy = fy
        do s_step = 1, 3
          bx_s = sample_bilin_mhd(sim%vis_bx, nx, ny, sx, sy, bc_x, bc_y)
          by_s = sample_bilin_mhd(sim%vis_by, nx, ny, sx, sy, bc_x, bc_y)
          b2_s = bx_s * bx_s + by_s * by_s
          if (b2_s < 1.0e-12_dp) exit
          inv_bs = 0.65_dp / sqrt(max(1.0e-12_dp, b2_s))
          sx = sx + real(dir_s, dp) * bx_s * inv_bs
          sy = sy + real(dir_s, dp) * by_s * inv_bs
          n_s = mhd_noise2d(nint(sx * 2.0_dp), nint(sy * 2.0_dp))
          lic_acc = lic_acc + (1.0_dp - 0.22_dp * real(s_step, dp)) * n_s
          lic_w   = lic_w   + (1.0_dp - 0.22_dp * real(s_step, dp))
        end do
      end do
      lic_v = (lic_acc / lic_w - 0.5_dp) * 2.0_dp

      select case (sim%view_mode)
      case (MHD_VIEW_CURRENT)
        ! Pure electric current density |Jz| (polarity-tinted violet vs amber-white).
        jz_glow = jz_n * jz_n
        jz_core = jz_glow * jz_n
        if (jz_v >= 0.0_dp) then
          rr = 14.0_dp + 241.0_dp * jz_n
          gg = 10.0_dp + 190.0_dp * jz_glow + 55.0_dp * jz_core
          bb = 24.0_dp + 65.0_dp  * jz_n    + 160.0_dp * jz_core
        else
          rr = 14.0_dp + 95.0_dp  * jz_n    + 145.0_dp * jz_core
          gg = 16.0_dp + 185.0_dp * jz_n    + 54.0_dp * jz_core
          bb = 30.0_dp + 225.0_dp * jz_n
        end if
      case (MHD_VIEW_BMAG)
        ! Magnetic field intensity |B| with B-LIC streamlines.
        rr = 10.0_dp + 55.0_dp * bm_n + 190.0_dp * bm_n * bm_n * bm_n
        gg = 18.0_dp + 170.0_dp * bm_n + 65.0_dp * bm_n * bm_n
        bb = 42.0_dp + 210.0_dp * sqrt(bm_n)
        rr = rr + 24.0_dp * lic_v * (0.3_dp + 0.7_dp * bm_n)
        gg = gg + 28.0_dp * lic_v * (0.3_dp + 0.7_dp * bm_n)
        bb = bb + 32.0_dp * lic_v * (0.3_dp + 0.7_dp * bm_n)
      case (MHD_VIEW_DENSITY)
        ! Plasma density rho with subtle shock current outline.
        rr = 12.0_dp + 175.0_dp * rn + 68.0_dp * rn * rn + 50.0_dp * jz_n * jz_n
        gg = 14.0_dp + 125.0_dp * rn + 100.0_dp * rn * rn + 40.0_dp * jz_n * jz_n
        bb = 32.0_dp + 185.0_dp * sqrt(rn) + 30.0_dp * jz_n
      case default
        ! Flagship Magnetoplasma: deep indigo-violet plasma density + cyan magnetic energy
        ! + incandescent gold-white |Jz| current sheets + magnetic-field LIC filaments.
        jz_glow = jz_n * jz_n
        jz_core = jz_glow * jz_glow
        rr = 11.0_dp + 58.0_dp * rn + 28.0_dp * bm_n * bm_n
        gg = 14.0_dp + 42.0_dp * rn + 128.0_dp * bm_n * (0.45_dp + 0.55_dp * rn)
        bb = 34.0_dp + 115.0_dp * rn + 110.0_dp * sqrt(bm_n)

        ! Subtle magnetic-field LIC modulation along (Bx, By).
        rr = rr + 16.0_dp * lic_v * (0.25_dp + 0.75_dp * bm_n)
        gg = gg + 22.0_dp * lic_v * (0.25_dp + 0.75_dp * bm_n)
        bb = bb + 26.0_dp * lic_v * (0.25_dp + 0.75_dp * bm_n)

        ! Incandescent current sheet overlay (amber-orange -> brilliant white core).
        rr = rr + 215.0_dp * jz_glow + 40.0_dp * jz_core
        gg = gg + 135.0_dp * jz_glow + 115.0_dp * jz_core
        bb = bb + 32.0_dp  * jz_glow + 195.0_dp * jz_core
      end select

      ! Apply gentle display profile optics (CRT phosphor bloom / Vector tint / LCD lift).
      select case (display_prof)
      case (DISPLAY_CRT)
        if (mod(py, 2) == 0) then
          rr = rr * 0.90_dp; gg = gg * 0.90_dp; bb = bb * 0.90_dp
        end if
      case (DISPLAY_VECTOR)
        lum = (0.299_dp * rr + 0.587_dp * gg + 0.114_dp * bb) / 255.0_dp
        cr = real(plut%rgb(1, 220), dp) / 255.0_dp
        cg = real(plut%rgb(2, 220), dp) / 255.0_dp
        cb = real(plut%rgb(3, 220), dp) / 255.0_dp
        rr = rr * 0.35_dp + 255.0_dp * lum * cr * 0.75_dp
        gg = gg * 0.35_dp + 255.0_dp * lum * cg * 0.75_dp
        bb = bb * 0.35_dp + 255.0_dp * lum * cb * 0.75_dp
      case (DISPLAY_LCD)
        rr = 8.0_dp + rr * 0.94_dp
        gg = 8.0_dp + gg * 0.94_dp
        bb = 10.0_dp + bb * 0.94_dp
      end select

      rgb(1, px, py) = max(0, min(255, nint(rr)))
      rgb(2, px, py) = max(0, min(255, nint(gg)))
      rgb(3, px, py) = max(0, min(255, nint(bb)))
      end do
    end do
  end subroutine mhd_render_rgb

  pure function mhd_checksum(sim) result(h)
    type(mhd_sim_t), intent(in) :: sim
    integer(i64) :: h, h1, h2, h3, h4
    h1 = bit_checksum_dp(sim%rho)
    h2 = bit_checksum_dp(sim%en)
    h3 = bit_checksum_dp(sim%bx_f)
    h4 = bit_checksum_dp(sim%by_f)
    h = iand(ieor(h1, ieor(ishft(h2, 1), ieor(ishft(h3, 2), ishft(h4, 3)))), 4294967295_i64)
  end function mhd_checksum

  pure function mhd_preset_from_name(tok) result(pid)
    character(len=*), intent(in) :: tok
    integer :: pid
    select case (trim(tok))
    case ('reconnection', 'harris', 'flare', 'solar-mhd', 'sheet')
      pid = MHD_PRESET_RECONNECTION
    case ('briowu', 'brio-wu', 'mhd-shock')
      pid = MHD_PRESET_BRIOWU
    case ('alfven', 'alfven-wave', 'wave')
      pid = MHD_PRESET_ALFVEN
    case default
      pid = MHD_PRESET_ORSZAG
    end select
  end function mhd_preset_from_name

  pure function mhd_preset_name(pid) result(name)
    integer, intent(in) :: pid
    character(len=24) :: name
    select case (pid)
    case (MHD_PRESET_RECONNECTION); name = 'Harris Reconnection'
    case (MHD_PRESET_BRIOWU);       name = 'Brio-Wu MHD Shock'
    case (MHD_PRESET_ALFVEN);       name = 'Alfven Wave'
    case default;                   name = 'Orszag-Tang MHD'
    end select
  end function mhd_preset_name

  pure function mhd_view_name(vid) result(name)
    integer, intent(in) :: vid
    character(len=12) :: name
    select case (vid)
    case (MHD_VIEW_CURRENT); name = 'current'
    case (MHD_VIEW_BMAG);    name = 'bmag'
    case (MHD_VIEW_DENSITY); name = 'density'
    case default;            name = 'plasma'
    end select
  end function mhd_view_name

  !> Odd multiple of 32 real32 floats (128 B cache line) >= nx for GPU/SIMD MHD bench SoA.
  pure integer function mhd_bench_ldx(nx) result(ldx)
    integer, intent(in) :: nx
    ldx = ((max(1, nx) + 31) / 32) * 32
    if (mod(ldx / 32, 2) == 0) ldx = ldx + 32
  end function mhd_bench_ldx

  !> Initialize smooth periodic 2D Orszag-Tang MHD vortex in flat real32 SoA + staggered B.
  pure subroutine mhd_bench_init_sp(u, bxf, byf, nx, ny, ldx, gam)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(in) :: gam
    real(sp), intent(out) :: u(ldx, 8, ny), bxf(ldx, ny), byf(ldx, ny)
    integer :: i, j, im, jm
    real(dp) :: x, y, b0, r0, p0, vx, vy, bxc, byc, inv_gm1, tpi

    tpi = 2.0_dp * PI_DP
    b0 = 1.0_dp / sqrt(4.0_dp * PI_DP)
    r0 = 25.0_dp / (36.0_dp * PI_DP)
    p0 = 5.0_dp / (12.0_dp * PI_DP)
    inv_gm1 = 1.0_dp / (real(gam, dp) - 1.0_dp)

    do concurrent (j = 1:ny, i = 1:ldx) local(x, y)
      if (i <= nx) then
        y = tpi * (real(j, dp) - 0.5_dp) / real(ny, dp)
        bxf(i, j) = real(-b0 * sin(y), sp)
        x = tpi * (real(i, dp) - 0.5_dp) / real(nx, dp)
        byf(i, j) = real(b0 * sin(2.0_dp * x), sp)
      else
        bxf(i, j) = 0.0_sp; byf(i, j) = 0.0_sp
      end if
    end do
    do concurrent (j = 1:ny, i = 1:ldx) local(im, jm, x, y, vx, vy, bxc, byc)
      if (i <= nx) then
        im = merge(nx, i - 1, i == 1)
        jm = merge(ny, j - 1, j == 1)
        x = tpi * (real(i, dp) - 0.5_dp) / real(nx, dp)
        y = tpi * (real(j, dp) - 0.5_dp) / real(ny, dp)
        vx = -sin(y); vy = sin(x)
        bxc = 0.5_dp * (real(bxf(im, j), dp) + real(bxf(i, j), dp))
        byc = 0.5_dp * (real(byf(i, jm), dp) + real(byf(i, j), dp))
        u(i, 1, j) = real(r0, sp)
        u(i, 2, j) = real(r0 * vx, sp)
        u(i, 3, j) = real(r0 * vy, sp)
        u(i, 4, j) = 0.0_sp
        u(i, 5, j) = real(p0 * inv_gm1 + 0.5_dp * r0 * (vx * vx + vy * vy) + 0.5_dp * (bxc * bxc + byc * byc), sp)
        u(i, 6, j) = real(bxc, sp)
        u(i, 7, j) = real(byc, sp)
        u(i, 8, j) = 0.0_sp
      else
        u(i, 1, j) = 1.0_sp; u(i, 2:4, j) = 0.0_sp
        u(i, 5, j) = real(inv_gm1, sp); u(i, 6:8, j) = 0.0_sp
      end if
    end do
  end subroutine mhd_bench_init_sp

  pure real(sp) function mhd_cf_sp(rho, p, bn, bt1, bt2, gam) result(cf)
    real(sp), intent(in) :: rho, p, bn, bt1, bt2, gam
    real(sp) :: inv_r, p_s, a2, b2, bn2, disc
    inv_r = 1.0_sp / max(1.0e-5_sp, rho)
    p_s = max(1.0e-5_sp, p)
    a2 = gam * p_s * inv_r
    b2 = (bn * bn + bt1 * bt1 + bt2 * bt2) * inv_r
    bn2 = (bn * bn) * inv_r
    disc = max(0.0_sp, (a2 + b2) * (a2 + b2) - 4.0_sp * a2 * bn2)
    cf = sqrt(max(1.0e-10_sp, 0.5_sp * (a2 + b2 + sqrt(disc))))
  end function mhd_cf_sp

  !> Single-precision HLLE 1D MHD Riemann flux + face electric field emf_out = -(vn*Bt - vt*Bn).
  pure subroutine hlle_mhd_flux_sp(rL, vnL, vtL, vzL, pL, bnL, btL, bzL, &
       rR, vnR, vtR, vzR, pR, bnR, btR, bzR, gam, f1, f2, f3, f4, f5, f6, f7, f8)
    real(sp), intent(in) :: rL, vnL, vtL, vzL, pL, bnL, btL, bzL
    real(sp), intent(in) :: rR, vnR, vtR, vzR, pR, bnR, btR, bzR, gam
    real(sp), intent(out) :: f1, f2, f3, f4, f5, f6, f7, f8
    real(sp) :: inv_gm1, cfL, cfR, sL, sR, inv_ds, bn
    real(sp) :: b2L, ptL, eL, vdbL, b2R, ptR, eR, vdbR
    real(sp) :: fl1, fl2, fl3, fl4, fl5, fl7, fl8, fr1, fr2, fr3, fr4, fr5, fr7, fr8

    inv_gm1 = 1.0_sp / (gam - 1.0_sp)
    bn = 0.5_sp * (bnL + bnR)
    cfL = mhd_cf_sp(rL, pL, bn, btL, bzL, gam)
    cfR = mhd_cf_sp(rR, pR, bn, btR, bzR, gam)
    sL = min(vnL - cfL, vnR - cfR)
    sR = max(vnL + cfL, vnR + cfR)

    b2L = bn * bn + btL * btL + bzL * bzL
    ptL = pL + 0.5_sp * b2L
    eL  = pL * inv_gm1 + 0.5_sp * rL * (vnL * vnL + vtL * vtL + vzL * vzL) + 0.5_sp * b2L
    vdbL = vnL * bn + vtL * btL + vzL * bzL
    fl1 = rL * vnL
    fl2 = rL * vnL * vnL + ptL - bn * bn
    fl3 = rL * vnL * vtL - bn * btL
    fl4 = rL * vnL * vzL - bn * bzL
    fl5 = (eL + ptL) * vnL - bn * vdbL
    fl7 = vnL * btL - vtL * bn
    fl8 = vnL * bzL - vzL * bn

    if (sL >= 0.0_sp) then
      f1 = fl1; f2 = fl2; f3 = fl3; f4 = fl4; f5 = fl5; f6 = 0.0_sp; f7 = fl7; f8 = fl8
      return
    end if

    b2R = bn * bn + btR * btR + bzR * bzR
    ptR = pR + 0.5_sp * b2R
    eR  = pR * inv_gm1 + 0.5_sp * rR * (vnR * vnR + vtR * vtR + vzR * vzR) + 0.5_sp * b2R
    vdbR = vnR * bn + vtR * btR + vzR * bzR
    fr1 = rR * vnR
    fr2 = rR * vnR * vnR + ptR - bn * bn
    fr3 = rR * vnR * vtR - bn * btR
    fr4 = rR * vnR * vzR - bn * bzR
    fr5 = (eR + ptR) * vnR - bn * vdbR
    fr7 = vnR * btR - vtR * bn
    fr8 = vnR * bzR - vzR * bn

    if (sR <= 0.0_sp) then
      f1 = fr1; f2 = fr2; f3 = fr3; f4 = fr4; f5 = fr5; f6 = 0.0_sp; f7 = fr7; f8 = fr8
      return
    end if

    inv_ds = 1.0_sp / max(1.0e-12_sp, sR - sL)
    f1 = (sR * fl1 - sL * fr1 + sL * sR * (rR - rL)) * inv_ds
    f2 = (sR * fl2 - sL * fr2 + sL * sR * (rR * vnR - rL * vnL)) * inv_ds
    f3 = (sR * fl3 - sL * fr3 + sL * sR * (rR * vtR - rL * vtL)) * inv_ds
    f4 = (sR * fl4 - sL * fr4 + sL * sR * (rR * vzR - rL * vzL)) * inv_ds
    f5 = (sR * fl5 - sL * fr5 + sL * sR * (eR - eL)) * inv_ds
    f6 = 0.0_sp
    f7 = (sR * fl7 - sL * fr7 + sL * sR * (btR - btL)) * inv_ds
    f8 = (sR * fl8 - sL * fr8 + sL * sR * (bzR - bzL)) * inv_ds
  end subroutine hlle_mhd_flux_sp

  pure subroutine mhd_bench_face_fluxes_sp(w, bxf, byf, fx, fy, nx, ny, ldx, i, j, gam)
    integer, intent(in) :: nx, ny, ldx, i, j
    real(sp), intent(in) :: w(ldx, 8, ny), bxf(ldx, ny), byf(ldx, ny), gam
    real(sp), intent(inout) :: fx(ldx, 8, ny), fy(ldx, 8, ny)
    integer :: ip, jp
    real(sp) :: f1, f2, f3, f4, f5, f6, f7, f8

    ip = merge(1, i + 1, i == nx)
    jp = merge(1, j + 1, j == ny)
    call hlle_mhd_flux_sp(w(i, 1, j), w(i, 2, j), w(i, 3, j), w(i, 4, j), w(i, 5, j), &
         bxf(i, j), w(i, 7, j), w(i, 8, j), &
         w(ip, 1, j), w(ip, 2, j), w(ip, 3, j), w(ip, 4, j), w(ip, 5, j), &
         bxf(i, j), w(ip, 7, j), w(ip, 8, j), gam, f1, f2, f3, f4, f5, f6, f7, f8)
    fx(i, 1, j) = f1; fx(i, 2, j) = f2; fx(i, 3, j) = f3; fx(i, 4, j) = f4
    fx(i, 5, j) = f5; fx(i, 6, j) = f6; fx(i, 7, j) = f7; fx(i, 8, j) = f8

    call hlle_mhd_flux_sp(w(i, 1, j), w(i, 3, j), w(i, 2, j), w(i, 4, j), w(i, 5, j), &
         byf(i, j), w(i, 6, j), w(i, 8, j), &
         w(i, 1, jp), w(i, 3, jp), w(i, 2, jp), w(i, 4, jp), w(i, 5, jp), &
         byf(i, j), w(i, 6, jp), w(i, 8, jp), gam, f1, f2, f3, f4, f5, f6, f7, f8)
    fy(i, 1, j) = f1; fy(i, 2, j) = f3; fy(i, 3, j) = f2; fy(i, 4, j) = f4
    fy(i, 5, j) = f5; fy(i, 6, j) = f7; fy(i, 7, j) = f6; fy(i, 8, j) = f8
  end subroutine mhd_bench_face_fluxes_sp

  !> Flat-array GPU/multi-core-offloadable 2.5D Flux-CT MHD step (SSP-RK2, div(B)=0).
  pure subroutine mhd_bench_step_sp(u, u1, w, fx, fy, bxf, byf, bxf1, byf1, ezc, &
       nx, ny, ldx, gam, dt_dx, use_dc)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(in) :: gam, dt_dx
    logical, intent(in) :: use_dc
    real(sp), intent(inout) :: u(ldx, 8, ny), u1(ldx, 8, ny), w(ldx, 8, ny)
    real(sp), intent(inout) :: fx(ldx, 8, ny), fy(ldx, 8, ny)
    real(sp), intent(inout) :: bxf(ldx, ny), byf(ldx, ny), bxf1(ldx, ny), byf1(ldx, ny), ezc(ldx, ny)
    real(sp), parameter :: RMIN = 1.0e-5_sp, PMIN = 1.0e-5_sp
    real(sp) :: gm1, inv_gm1, rc, vx, vy, vz, bx, by, bz, pc, ke, me, emin
    real(sp) :: d1, d2, d3, d4, d5, d8
    integer :: stg, i, j, im, ip, jm, jp

    gm1 = gam - 1.0_sp
    inv_gm1 = 1.0_sp / gm1

    do stg = 1, 2
      if (use_dc) then
        if (stg == 1) then
          do concurrent (j = 1:ny, i = 1:nx) local(rc, vx, vy, vz, bx, by, bz, pc)
            rc = max(RMIN, u(i, 1, j))
            vx = u(i, 2, j) / rc; vy = u(i, 3, j) / rc; vz = u(i, 4, j) / rc
            bx = u(i, 6, j); by = u(i, 7, j); bz = u(i, 8, j)
            pc = max(PMIN, gm1 * (u(i, 5, j) - 0.5_sp * rc * (vx * vx + vy * vy + vz * vz) - &
                                  0.5_sp * (bx * bx + by * by + bz * bz)))
            w(i, 1, j) = rc; w(i, 2, j) = vx; w(i, 3, j) = vy; w(i, 4, j) = vz
            w(i, 5, j) = pc; w(i, 6, j) = bx; w(i, 7, j) = by; w(i, 8, j) = bz
          end do
          do concurrent (j = 1:ny, i = 1:nx)
            call mhd_bench_face_fluxes_sp(w, bxf, byf, fx, fy, nx, ny, ldx, i, j, gam)
          end do
        else
          do concurrent (j = 1:ny, i = 1:nx) local(rc, vx, vy, vz, bx, by, bz, pc)
            rc = max(RMIN, u1(i, 1, j))
            vx = u1(i, 2, j) / rc; vy = u1(i, 3, j) / rc; vz = u1(i, 4, j) / rc
            bx = u1(i, 6, j); by = u1(i, 7, j); bz = u1(i, 8, j)
            pc = max(PMIN, gm1 * (u1(i, 5, j) - 0.5_sp * rc * (vx * vx + vy * vy + vz * vz) - &
                                  0.5_sp * (bx * bx + by * by + bz * bz)))
            w(i, 1, j) = rc; w(i, 2, j) = vx; w(i, 3, j) = vy; w(i, 4, j) = vz
            w(i, 5, j) = pc; w(i, 6, j) = bx; w(i, 7, j) = by; w(i, 8, j) = bz
          end do
          do concurrent (j = 1:ny, i = 1:nx)
            call mhd_bench_face_fluxes_sp(w, bxf1, byf1, fx, fy, nx, ny, ldx, i, j, gam)
          end do
        end if

        ! Flux-CT corner electric field Ez(i+1/2, j+1/2) = 0.25*(-Fx7_j - Fx7_jp + Fy6_i + Fy6_ip).
        do concurrent (j = 1:ny, i = 1:nx) local(ip, jp)
          ip = merge(1, i + 1, i == nx); jp = merge(1, j + 1, j == ny)
          ezc(i, j) = 0.25_sp * (-fx(i, 7, j) - fx(i, 7, jp) + fy(i, 6, j) + fy(ip, 6, j))
        end do

        if (stg == 1) then
          do concurrent (j = 1:ny, i = 1:nx) local(im, jm)
            im = merge(nx, i - 1, i == 1); jm = merge(ny, j - 1, j == 1)
            bxf1(i, j) = bxf(i, j) - dt_dx * (ezc(i, j) - ezc(i, jm))
            byf1(i, j) = byf(i, j) + dt_dx * (ezc(i, j) - ezc(im, j))
          end do
          do concurrent (j = 1:ny, i = 1:nx) local(im, jm, d1, d2, d3, d4, d5, d8, bx, by, bz, ke, me, emin)
            im = merge(nx, i - 1, i == 1); jm = merge(ny, j - 1, j == 1)
            d1 = max(RMIN, u(i, 1, j) - dt_dx * ((fx(i, 1, j) - fx(im, 1, j)) + (fy(i, 1, j) - fy(i, 1, jm))))
            d2 = u(i, 2, j) - dt_dx * ((fx(i, 2, j) - fx(im, 2, j)) + (fy(i, 2, j) - fy(i, 2, jm)))
            d3 = u(i, 3, j) - dt_dx * ((fx(i, 3, j) - fx(im, 3, j)) + (fy(i, 3, j) - fy(i, 3, jm)))
            d4 = u(i, 4, j) - dt_dx * ((fx(i, 4, j) - fx(im, 4, j)) + (fy(i, 4, j) - fy(i, 4, jm)))
            d5 = u(i, 5, j) - dt_dx * ((fx(i, 5, j) - fx(im, 5, j)) + (fy(i, 5, j) - fy(i, 5, jm)))
            d8 = u(i, 8, j) - dt_dx * ((fx(i, 8, j) - fx(im, 8, j)) + (fy(i, 8, j) - fy(i, 8, jm)))
            bx = 0.5_sp * (bxf1(im, j) + bxf1(i, j))
            by = 0.5_sp * (byf1(i, jm) + byf1(i, j))
            bz = d8
            ke = 0.5_sp * (d2 * d2 + d3 * d3 + d4 * d4) / d1
            me = 0.5_sp * (bx * bx + by * by + bz * bz)
            emin = ke + me + PMIN * inv_gm1
            u1(i, 1, j) = d1; u1(i, 2, j) = d2; u1(i, 3, j) = d3; u1(i, 4, j) = d4
            u1(i, 5, j) = max(emin, d5); u1(i, 6, j) = bx; u1(i, 7, j) = by; u1(i, 8, j) = bz
          end do
        else
          do concurrent (j = 1:ny, i = 1:nx) local(im, jm)
            im = merge(nx, i - 1, i == 1); jm = merge(ny, j - 1, j == 1)
            bxf(i, j) = 0.5_sp * (bxf(i, j) + bxf1(i, j) - dt_dx * (ezc(i, j) - ezc(i, jm)))
            byf(i, j) = 0.5_sp * (byf(i, j) + byf1(i, j) + dt_dx * (ezc(i, j) - ezc(im, j)))
          end do
          do concurrent (j = 1:ny, i = 1:nx) local(im, jm, d1, d2, d3, d4, d5, d8, bx, by, bz, ke, me, emin)
            im = merge(nx, i - 1, i == 1); jm = merge(ny, j - 1, j == 1)
            d1 = max(RMIN, 0.5_sp * (u(i, 1, j) + u1(i, 1, j) - &
                 dt_dx * ((fx(i, 1, j) - fx(im, 1, j)) + (fy(i, 1, j) - fy(i, 1, jm)))))
            d2 = 0.5_sp * (u(i, 2, j) + u1(i, 2, j) - &
                 dt_dx * ((fx(i, 2, j) - fx(im, 2, j)) + (fy(i, 2, j) - fy(i, 2, jm))))
            d3 = 0.5_sp * (u(i, 3, j) + u1(i, 3, j) - &
                 dt_dx * ((fx(i, 3, j) - fx(im, 3, j)) + (fy(i, 3, j) - fy(i, 3, jm))))
            d4 = 0.5_sp * (u(i, 4, j) + u1(i, 4, j) - &
                 dt_dx * ((fx(i, 4, j) - fx(im, 4, j)) + (fy(i, 4, j) - fy(i, 4, jm))))
            d5 = 0.5_sp * (u(i, 5, j) + u1(i, 5, j) - &
                 dt_dx * ((fx(i, 5, j) - fx(im, 5, j)) + (fy(i, 5, j) - fy(i, 5, jm))))
            d8 = 0.5_sp * (u(i, 8, j) + u1(i, 8, j) - &
                 dt_dx * ((fx(i, 8, j) - fx(im, 8, j)) + (fy(i, 8, j) - fy(i, 8, jm))))
            bx = 0.5_sp * (bxf(im, j) + bxf(i, j))
            by = 0.5_sp * (byf(i, jm) + byf(i, j))
            bz = d8
            ke = 0.5_sp * (d2 * d2 + d3 * d3 + d4 * d4) / d1
            me = 0.5_sp * (bx * bx + by * by + bz * bz)
            emin = ke + me + PMIN * inv_gm1
            u(i, 1, j) = d1; u(i, 2, j) = d2; u(i, 3, j) = d3; u(i, 4, j) = d4
            u(i, 5, j) = max(emin, d5); u(i, 6, j) = bx; u(i, 7, j) = by; u(i, 8, j) = bz
          end do
        end if
      else
        do j = 1, ny
          do i = 1, nx
            if (stg == 1) then
              rc = max(RMIN, u(i, 1, j))
              vx = u(i, 2, j) / rc; vy = u(i, 3, j) / rc; vz = u(i, 4, j) / rc
              bx = u(i, 6, j); by = u(i, 7, j); bz = u(i, 8, j)
              pc = max(PMIN, gm1 * (u(i, 5, j) - 0.5_sp * rc * (vx * vx + vy * vy + vz * vz) - &
                                    0.5_sp * (bx * bx + by * by + bz * bz)))
            else
              rc = max(RMIN, u1(i, 1, j))
              vx = u1(i, 2, j) / rc; vy = u1(i, 3, j) / rc; vz = u1(i, 4, j) / rc
              bx = u1(i, 6, j); by = u1(i, 7, j); bz = u1(i, 8, j)
              pc = max(PMIN, gm1 * (u1(i, 5, j) - 0.5_sp * rc * (vx * vx + vy * vy + vz * vz) - &
                                    0.5_sp * (bx * bx + by * by + bz * bz)))
            end if
            w(i, 1, j) = rc; w(i, 2, j) = vx; w(i, 3, j) = vy; w(i, 4, j) = vz
            w(i, 5, j) = pc; w(i, 6, j) = bx; w(i, 7, j) = by; w(i, 8, j) = bz
          end do
        end do
        do j = 1, ny
          do i = 1, nx
            if (stg == 1) then
              call mhd_bench_face_fluxes_sp(w, bxf, byf, fx, fy, nx, ny, ldx, i, j, gam)
            else
              call mhd_bench_face_fluxes_sp(w, bxf1, byf1, fx, fy, nx, ny, ldx, i, j, gam)
            end if
          end do
        end do
        do j = 1, ny
          jp = merge(1, j + 1, j == ny)
          do i = 1, nx
            ip = merge(1, i + 1, i == nx)
            ezc(i, j) = 0.25_sp * (-fx(i, 7, j) - fx(i, 7, jp) + fy(i, 6, j) + fy(ip, 6, j))
          end do
        end do
        if (stg == 1) then
          do j = 1, ny
            jm = merge(ny, j - 1, j == 1)
            do i = 1, nx
              im = merge(nx, i - 1, i == 1)
              bxf1(i, j) = bxf(i, j) - dt_dx * (ezc(i, j) - ezc(i, jm))
              byf1(i, j) = byf(i, j) + dt_dx * (ezc(i, j) - ezc(im, j))
            end do
          end do
          do j = 1, ny
            jm = merge(ny, j - 1, j == 1)
            do i = 1, nx
              im = merge(nx, i - 1, i == 1)
              d1 = max(RMIN, u(i, 1, j) - dt_dx * ((fx(i, 1, j) - fx(im, 1, j)) + (fy(i, 1, j) - fy(i, 1, jm))))
              d2 = u(i, 2, j) - dt_dx * ((fx(i, 2, j) - fx(im, 2, j)) + (fy(i, 2, j) - fy(i, 2, jm)))
              d3 = u(i, 3, j) - dt_dx * ((fx(i, 3, j) - fx(im, 3, j)) + (fy(i, 3, j) - fy(i, 3, jm)))
              d4 = u(i, 4, j) - dt_dx * ((fx(i, 4, j) - fx(im, 4, j)) + (fy(i, 4, j) - fy(i, 4, jm)))
              d5 = u(i, 5, j) - dt_dx * ((fx(i, 5, j) - fx(im, 5, j)) + (fy(i, 5, j) - fy(i, 5, jm)))
              d8 = u(i, 8, j) - dt_dx * ((fx(i, 8, j) - fx(im, 8, j)) + (fy(i, 8, j) - fy(i, 8, jm)))
              bx = 0.5_sp * (bxf1(im, j) + bxf1(i, j))
              by = 0.5_sp * (byf1(i, jm) + byf1(i, j))
              bz = d8
              ke = 0.5_sp * (d2 * d2 + d3 * d3 + d4 * d4) / d1
              me = 0.5_sp * (bx * bx + by * by + bz * bz)
              emin = ke + me + PMIN * inv_gm1
              u1(i, 1, j) = d1; u1(i, 2, j) = d2; u1(i, 3, j) = d3; u1(i, 4, j) = d4
              u1(i, 5, j) = max(emin, d5); u1(i, 6, j) = bx; u1(i, 7, j) = by; u1(i, 8, j) = bz
            end do
          end do
        else
          do j = 1, ny
            jm = merge(ny, j - 1, j == 1)
            do i = 1, nx
              im = merge(nx, i - 1, i == 1)
              bxf(i, j) = 0.5_sp * (bxf(i, j) + bxf1(i, j) - dt_dx * (ezc(i, j) - ezc(i, jm)))
              byf(i, j) = 0.5_sp * (byf(i, j) + byf1(i, j) + dt_dx * (ezc(i, j) - ezc(im, j)))
            end do
          end do
          do j = 1, ny
            jm = merge(ny, j - 1, j == 1)
            do i = 1, nx
              im = merge(nx, i - 1, i == 1)
              d1 = max(RMIN, 0.5_sp * (u(i, 1, j) + u1(i, 1, j) - &
                   dt_dx * ((fx(i, 1, j) - fx(im, 1, j)) + (fy(i, 1, j) - fy(i, 1, jm)))))
              d2 = 0.5_sp * (u(i, 2, j) + u1(i, 2, j) - &
                   dt_dx * ((fx(i, 2, j) - fx(im, 2, j)) + (fy(i, 2, j) - fy(i, 2, jm))))
              d3 = 0.5_sp * (u(i, 3, j) + u1(i, 3, j) - &
                   dt_dx * ((fx(i, 3, j) - fx(im, 3, j)) + (fy(i, 3, j) - fy(i, 3, jm))))
              d4 = 0.5_sp * (u(i, 4, j) + u1(i, 4, j) - &
                   dt_dx * ((fx(i, 4, j) - fx(im, 4, j)) + (fy(i, 4, j) - fy(i, 4, jm))))
              d5 = 0.5_sp * (u(i, 5, j) + u1(i, 5, j) - &
                   dt_dx * ((fx(i, 5, j) - fx(im, 5, j)) + (fy(i, 5, j) - fy(i, 5, jm))))
              d8 = 0.5_sp * (u(i, 8, j) + u1(i, 8, j) - &
                   dt_dx * ((fx(i, 8, j) - fx(im, 8, j)) + (fy(i, 8, j) - fy(i, 8, jm))))
              bx = 0.5_sp * (bxf(im, j) + bxf(i, j))
              by = 0.5_sp * (byf(i, jm) + byf(i, j))
              bz = d8
              ke = 0.5_sp * (d2 * d2 + d3 * d3 + d4 * d4) / d1
              me = 0.5_sp * (bx * bx + by * by + bz * bz)
              emin = ke + me + PMIN * inv_gm1
              u(i, 1, j) = d1; u(i, 2, j) = d2; u(i, 3, j) = d3; u(i, 4, j) = d4
              u(i, 5, j) = max(emin, d5); u(i, 6, j) = bx; u(i, 7, j) = by; u(i, 8, j) = bz
            end do
          end do
        end if
      end if
    end do
  end subroutine mhd_bench_step_sp

  !> Wave 66 (issue #119): Pencil-batched, branch-free 2.5D Flux-CT MHD HLLE step.
  !> Inlines mhd_cf_sp and 0/1-weighted HLLE along unit-stride i = 1:nx pencils
  !> so both GCC 16 and LLVM Flang 22 vectorize the face solves bit-identically.
  pure subroutine mhd_bench_step_pencil_sp(u, u1, w, fx, fy, bxf, byf, bxf1, byf1, ezc, &
       nx, ny, ldx, gam, dt_dx, use_dc)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(in) :: gam, dt_dx
    logical, intent(in) :: use_dc
    real(sp), intent(inout) :: u(ldx, 8, ny), u1(ldx, 8, ny), w(ldx, 8, ny)
    real(sp), intent(inout) :: fx(ldx, 8, ny), fy(ldx, 8, ny)
    real(sp), intent(inout) :: bxf(ldx, ny), byf(ldx, ny), bxf1(ldx, ny), byf1(ldx, ny), ezc(ldx, ny)
    real(sp), parameter :: RMIN = 1.0e-5_sp, PMIN = 1.0e-5_sp
    real(sp) :: gm1, inv_gm1, rc, vx, vy, vz, bx, by, bz, pc, ke, me, emin
    real(sp) :: rL(nx), vnL(nx), vtL(nx), vzL(nx), pL(nx), bnA(nx), btL(nx), bzL(nx)
    real(sp) :: rR(nx), vnR(nx), vtR(nx), vzR(nx), pR(nx), btR(nx), bzR(nx)
    real(sp) :: inv_r, p_s, a2, b2, bn2, disc, cfL, cfR, sL, sR, inv_ds, bn
    real(sp) :: b2L, ptL, eL, vdbL, b2R, ptR, eR, vdbR
    real(sp) :: fl1, fl2, fl3, fl4, fl5, fl7, fl8, fr1, fr2, fr3, fr4, fr5, fr7, fr8
    real(sp) :: fm1, fm2, fm3, fm4, fm5, fm7, fm8, wtL, wtR, wtM
    real(sp) :: d1, d2, d3, d4, d5, d8
    integer :: stg, i, j, im, ip, jm, jp

    gm1 = gam - 1.0_sp
    inv_gm1 = 1.0_sp / gm1

    do stg = 1, 2
      if (stg == 1) then
        do j = 1, ny
          do i = 1, nx
            rc = max(RMIN, u(i, 1, j))
            vx = u(i, 2, j) / rc; vy = u(i, 3, j) / rc; vz = u(i, 4, j) / rc
            bx = u(i, 6, j); by = u(i, 7, j); bz = u(i, 8, j)
            pc = max(PMIN, gm1 * (u(i, 5, j) - 0.5_sp * rc * (vx * vx + vy * vy + vz * vz) - &
                                  0.5_sp * (bx * bx + by * by + bz * bz)))
            w(i, 1, j) = rc; w(i, 2, j) = vx; w(i, 3, j) = vy; w(i, 4, j) = vz
            w(i, 5, j) = pc; w(i, 6, j) = bx; w(i, 7, j) = by; w(i, 8, j) = bz
          end do
        end do
      else
        do j = 1, ny
          do i = 1, nx
            rc = max(RMIN, u1(i, 1, j))
            vx = u1(i, 2, j) / rc; vy = u1(i, 3, j) / rc; vz = u1(i, 4, j) / rc
            bx = u1(i, 6, j); by = u1(i, 7, j); bz = u1(i, 8, j)
            pc = max(PMIN, gm1 * (u1(i, 5, j) - 0.5_sp * rc * (vx * vx + vy * vy + vz * vz) - &
                                  0.5_sp * (bx * bx + by * by + bz * bz)))
            w(i, 1, j) = rc; w(i, 2, j) = vx; w(i, 3, j) = vy; w(i, 4, j) = vz
            w(i, 5, j) = pc; w(i, 6, j) = bx; w(i, 7, j) = by; w(i, 8, j) = bz
          end do
        end do
      end if

      ! Unit-stride X and Y pencils with inline branch-free HLLE.
      do j = 1, ny
        jp = merge(1, j + 1, j == ny)
        ! X faces: (i | i+1)
        do i = 1, nx - 1
          rL(i) = w(i, 1, j); vnL(i) = w(i, 2, j); vtL(i) = w(i, 3, j); vzL(i) = w(i, 4, j)
          pL(i) = w(i, 5, j); btL(i) = w(i, 7, j); bzL(i) = w(i, 8, j)
          rR(i) = w(i + 1, 1, j); vnR(i) = w(i + 1, 2, j); vtR(i) = w(i + 1, 3, j); vzR(i) = w(i + 1, 4, j)
          pR(i) = w(i + 1, 5, j); btR(i) = w(i + 1, 7, j); bzR(i) = w(i + 1, 8, j)
        end do
        rL(nx) = w(nx, 1, j); vnL(nx) = w(nx, 2, j); vtL(nx) = w(nx, 3, j); vzL(nx) = w(nx, 4, j)
        pL(nx) = w(nx, 5, j); btL(nx) = w(nx, 7, j); bzL(nx) = w(nx, 8, j)
        rR(nx) = w(1, 1, j); vnR(nx) = w(1, 2, j); vtR(nx) = w(1, 3, j); vzR(nx) = w(1, 4, j)
        pR(nx) = w(1, 5, j); btR(nx) = w(1, 7, j); bzR(nx) = w(1, 8, j)
        if (stg == 1) then
          bnA(1:nx) = bxf(1:nx, j)
        else
          bnA(1:nx) = bxf1(1:nx, j)
        end if
        if (use_dc) then
          do concurrent (i = 1:nx) local(bn,inv_r,p_s,a2,b2,bn2,disc,cfL,cfR,sL,sR,inv_ds, &
               b2L,ptL,eL,vdbL,b2R,ptR,eR,vdbR,fl1,fl2,fl3,fl4,fl5,fl7,fl8, &
               fr1,fr2,fr3,fr4,fr5,fr7,fr8,fm1,fm2,fm3,fm4,fm5,fm7,fm8,wtL,wtR,wtM)
            bn = bnA(i)
            inv_r = 1.0_sp / max(RMIN, rL(i)); p_s = max(PMIN, pL(i))
            a2 = gam * p_s * inv_r; b2 = (bn * bn + btL(i) * btL(i) + bzL(i) * bzL(i)) * inv_r
            bn2 = (bn * bn) * inv_r
            disc = max(0.0_sp, (a2 + b2) * (a2 + b2) - 4.0_sp * a2 * bn2)
            cfL = sqrt(max(1.0e-10_sp, 0.5_sp * (a2 + b2 + sqrt(disc))))
            inv_r = 1.0_sp / max(RMIN, rR(i)); p_s = max(PMIN, pR(i))
            a2 = gam * p_s * inv_r; b2 = (bn * bn + btR(i) * btR(i) + bzR(i) * bzR(i)) * inv_r
            bn2 = (bn * bn) * inv_r
            disc = max(0.0_sp, (a2 + b2) * (a2 + b2) - 4.0_sp * a2 * bn2)
            cfR = sqrt(max(1.0e-10_sp, 0.5_sp * (a2 + b2 + sqrt(disc))))
            sL = min(vnL(i) - cfL, vnR(i) - cfR); sR = max(vnL(i) + cfL, vnR(i) + cfR)
            b2L = bn * bn + btL(i) * btL(i) + bzL(i) * bzL(i)
            ptL = pL(i) + 0.5_sp * b2L
            eL = pL(i) * inv_gm1 + 0.5_sp * rL(i) * (vnL(i)**2 + vtL(i)**2 + vzL(i)**2) + 0.5_sp * b2L
            vdbL = vnL(i) * bn + vtL(i) * btL(i) + vzL(i) * bzL(i)
            fl1 = rL(i) * vnL(i); fl2 = fl1 * vnL(i) + ptL - bn * bn
            fl3 = fl1 * vtL(i) - bn * btL(i); fl4 = fl1 * vzL(i) - bn * bzL(i)
            fl5 = (eL + ptL) * vnL(i) - bn * vdbL
            fl7 = vnL(i) * btL(i) - vtL(i) * bn; fl8 = vnL(i) * bzL(i) - vzL(i) * bn
            b2R = bn * bn + btR(i) * btR(i) + bzR(i) * bzR(i)
            ptR = pR(i) + 0.5_sp * b2R
            eR = pR(i) * inv_gm1 + 0.5_sp * rR(i) * (vnR(i)**2 + vtR(i)**2 + vzR(i)**2) + 0.5_sp * b2R
            vdbR = vnR(i) * bn + vtR(i) * btR(i) + vzR(i) * bzR(i)
            fr1 = rR(i) * vnR(i); fr2 = fr1 * vnR(i) + ptR - bn * bn
            fr3 = fr1 * vtR(i) - bn * btR(i); fr4 = fr1 * vzR(i) - bn * bzR(i)
            fr5 = (eR + ptR) * vnR(i) - bn * vdbR
            fr7 = vnR(i) * btR(i) - vtR(i) * bn; fr8 = vnR(i) * bzR(i) - vzR(i) * bn
            inv_ds = 1.0_sp / max(1.0e-12_sp, sR - sL)
            fm1 = (sR * fl1 - sL * fr1 + sL * sR * (rR(i) - rL(i))) * inv_ds
            fm2 = (sR * fl2 - sL * fr2 + sL * sR * (rR(i) * vnR(i) - rL(i) * vnL(i))) * inv_ds
            fm3 = (sR * fl3 - sL * fr3 + sL * sR * (rR(i) * vtR(i) - rL(i) * vtL(i))) * inv_ds
            fm4 = (sR * fl4 - sL * fr4 + sL * sR * (rR(i) * vzR(i) - rL(i) * vzL(i))) * inv_ds
            fm5 = (sR * fl5 - sL * fr5 + sL * sR * (eR - eL)) * inv_ds
            fm7 = (sR * fl7 - sL * fr7 + sL * sR * (btR(i) - btL(i))) * inv_ds
            fm8 = (sR * fl8 - sL * fr8 + sL * sR * (bzR(i) - bzL(i))) * inv_ds
            wtL = 0.5_sp + sign(0.5_sp, sL + 0.0_sp)
            wtR = (1.0_sp - wtL) * (0.5_sp + sign(0.5_sp, -sR + 0.0_sp))
            wtM = 1.0_sp - wtL - wtR
            fx(i, 1, j) = wtL * fl1 + wtR * fr1 + wtM * fm1
            fx(i, 2, j) = wtL * fl2 + wtR * fr2 + wtM * fm2
            fx(i, 3, j) = wtL * fl3 + wtR * fr3 + wtM * fm3
            fx(i, 4, j) = wtL * fl4 + wtR * fr4 + wtM * fm4
            fx(i, 5, j) = wtL * fl5 + wtR * fr5 + wtM * fm5
            fx(i, 6, j) = 0.0_sp
            fx(i, 7, j) = wtL * fl7 + wtR * fr7 + wtM * fm7
            fx(i, 8, j) = wtL * fl8 + wtR * fr8 + wtM * fm8
          end do
        else
          do i = 1, nx
            bn = bnA(i)
            inv_r = 1.0_sp / max(RMIN, rL(i)); p_s = max(PMIN, pL(i))
            a2 = gam * p_s * inv_r; b2 = (bn * bn + btL(i) * btL(i) + bzL(i) * bzL(i)) * inv_r
            bn2 = (bn * bn) * inv_r
            disc = max(0.0_sp, (a2 + b2) * (a2 + b2) - 4.0_sp * a2 * bn2)
            cfL = sqrt(max(1.0e-10_sp, 0.5_sp * (a2 + b2 + sqrt(disc))))
            inv_r = 1.0_sp / max(RMIN, rR(i)); p_s = max(PMIN, pR(i))
            a2 = gam * p_s * inv_r; b2 = (bn * bn + btR(i) * btR(i) + bzR(i) * bzR(i)) * inv_r
            bn2 = (bn * bn) * inv_r
            disc = max(0.0_sp, (a2 + b2) * (a2 + b2) - 4.0_sp * a2 * bn2)
            cfR = sqrt(max(1.0e-10_sp, 0.5_sp * (a2 + b2 + sqrt(disc))))
            sL = min(vnL(i) - cfL, vnR(i) - cfR); sR = max(vnL(i) + cfL, vnR(i) + cfR)
            b2L = bn * bn + btL(i) * btL(i) + bzL(i) * bzL(i)
            ptL = pL(i) + 0.5_sp * b2L
            eL = pL(i) * inv_gm1 + 0.5_sp * rL(i) * (vnL(i)**2 + vtL(i)**2 + vzL(i)**2) + 0.5_sp * b2L
            vdbL = vnL(i) * bn + vtL(i) * btL(i) + vzL(i) * bzL(i)
            fl1 = rL(i) * vnL(i); fl2 = fl1 * vnL(i) + ptL - bn * bn
            fl3 = fl1 * vtL(i) - bn * btL(i); fl4 = fl1 * vzL(i) - bn * bzL(i)
            fl5 = (eL + ptL) * vnL(i) - bn * vdbL
            fl7 = vnL(i) * btL(i) - vtL(i) * bn; fl8 = vnL(i) * bzL(i) - vzL(i) * bn
            b2R = bn * bn + btR(i) * btR(i) + bzR(i) * bzR(i)
            ptR = pR(i) + 0.5_sp * b2R
            eR = pR(i) * inv_gm1 + 0.5_sp * rR(i) * (vnR(i)**2 + vtR(i)**2 + vzR(i)**2) + 0.5_sp * b2R
            vdbR = vnR(i) * bn + vtR(i) * btR(i) + vzR(i) * bzR(i)
            fr1 = rR(i) * vnR(i); fr2 = fr1 * vnR(i) + ptR - bn * bn
            fr3 = fr1 * vtR(i) - bn * btR(i); fr4 = fr1 * vzR(i) - bn * bzR(i)
            fr5 = (eR + ptR) * vnR(i) - bn * vdbR
            fr7 = vnR(i) * btR(i) - vtR(i) * bn; fr8 = vnR(i) * bzR(i) - vzR(i) * bn
            inv_ds = 1.0_sp / max(1.0e-12_sp, sR - sL)
            fm1 = (sR * fl1 - sL * fr1 + sL * sR * (rR(i) - rL(i))) * inv_ds
            fm2 = (sR * fl2 - sL * fr2 + sL * sR * (rR(i) * vnR(i) - rL(i) * vnL(i))) * inv_ds
            fm3 = (sR * fl3 - sL * fr3 + sL * sR * (rR(i) * vtR(i) - rL(i) * vtL(i))) * inv_ds
            fm4 = (sR * fl4 - sL * fr4 + sL * sR * (rR(i) * vzR(i) - rL(i) * vzL(i))) * inv_ds
            fm5 = (sR * fl5 - sL * fr5 + sL * sR * (eR - eL)) * inv_ds
            fm7 = (sR * fl7 - sL * fr7 + sL * sR * (btR(i) - btL(i))) * inv_ds
            fm8 = (sR * fl8 - sL * fr8 + sL * sR * (bzR(i) - bzL(i))) * inv_ds
            wtL = 0.5_sp + sign(0.5_sp, sL + 0.0_sp)
            wtR = (1.0_sp - wtL) * (0.5_sp + sign(0.5_sp, -sR + 0.0_sp))
            wtM = 1.0_sp - wtL - wtR
            fx(i, 1, j) = wtL * fl1 + wtR * fr1 + wtM * fm1
            fx(i, 2, j) = wtL * fl2 + wtR * fr2 + wtM * fm2
            fx(i, 3, j) = wtL * fl3 + wtR * fr3 + wtM * fm3
            fx(i, 4, j) = wtL * fl4 + wtR * fr4 + wtM * fm4
            fx(i, 5, j) = wtL * fl5 + wtR * fr5 + wtM * fm5
            fx(i, 6, j) = 0.0_sp
            fx(i, 7, j) = wtL * fl7 + wtR * fr7 + wtM * fm7
            fx(i, 8, j) = wtL * fl8 + wtR * fr8 + wtM * fm8
          end do
        end if

        ! Y faces: (j | jp) along unit-stride i
        do i = 1, nx
          rL(i) = w(i, 1, j); vnL(i) = w(i, 3, j); vtL(i) = w(i, 2, j); vzL(i) = w(i, 4, j)
          pL(i) = w(i, 5, j); btL(i) = w(i, 6, j); bzL(i) = w(i, 8, j)
          rR(i) = w(i, 1, jp); vnR(i) = w(i, 3, jp); vtR(i) = w(i, 2, jp); vzR(i) = w(i, 4, jp)
          pR(i) = w(i, 5, jp); btR(i) = w(i, 6, jp); bzR(i) = w(i, 8, jp)
        end do
        if (stg == 1) then
          bnA(1:nx) = byf(1:nx, j)
        else
          bnA(1:nx) = byf1(1:nx, j)
        end if
        if (use_dc) then
          do concurrent (i = 1:nx) local(bn,inv_r,p_s,a2,b2,bn2,disc,cfL,cfR,sL,sR,inv_ds, &
               b2L,ptL,eL,vdbL,b2R,ptR,eR,vdbR,fl1,fl2,fl3,fl4,fl5,fl7,fl8, &
               fr1,fr2,fr3,fr4,fr5,fr7,fr8,fm1,fm2,fm3,fm4,fm5,fm7,fm8,wtL,wtR,wtM)
            bn = bnA(i)
            inv_r = 1.0_sp / max(RMIN, rL(i)); p_s = max(PMIN, pL(i))
            a2 = gam * p_s * inv_r; b2 = (bn * bn + btL(i) * btL(i) + bzL(i) * bzL(i)) * inv_r
            bn2 = (bn * bn) * inv_r
            disc = max(0.0_sp, (a2 + b2) * (a2 + b2) - 4.0_sp * a2 * bn2)
            cfL = sqrt(max(1.0e-10_sp, 0.5_sp * (a2 + b2 + sqrt(disc))))
            inv_r = 1.0_sp / max(RMIN, rR(i)); p_s = max(PMIN, pR(i))
            a2 = gam * p_s * inv_r; b2 = (bn * bn + btR(i) * btR(i) + bzR(i) * bzR(i)) * inv_r
            bn2 = (bn * bn) * inv_r
            disc = max(0.0_sp, (a2 + b2) * (a2 + b2) - 4.0_sp * a2 * bn2)
            cfR = sqrt(max(1.0e-10_sp, 0.5_sp * (a2 + b2 + sqrt(disc))))
            sL = min(vnL(i) - cfL, vnR(i) - cfR); sR = max(vnL(i) + cfL, vnR(i) + cfR)
            b2L = bn * bn + btL(i) * btL(i) + bzL(i) * bzL(i)
            ptL = pL(i) + 0.5_sp * b2L
            eL = pL(i) * inv_gm1 + 0.5_sp * rL(i) * (vnL(i)**2 + vtL(i)**2 + vzL(i)**2) + 0.5_sp * b2L
            vdbL = vnL(i) * bn + vtL(i) * btL(i) + vzL(i) * bzL(i)
            fl1 = rL(i) * vnL(i); fl2 = fl1 * vnL(i) + ptL - bn * bn
            fl3 = fl1 * vtL(i) - bn * btL(i); fl4 = fl1 * vzL(i) - bn * bzL(i)
            fl5 = (eL + ptL) * vnL(i) - bn * vdbL
            fl7 = vnL(i) * btL(i) - vtL(i) * bn; fl8 = vnL(i) * bzL(i) - vzL(i) * bn
            b2R = bn * bn + btR(i) * btR(i) + bzR(i) * bzR(i)
            ptR = pR(i) + 0.5_sp * b2R
            eR = pR(i) * inv_gm1 + 0.5_sp * rR(i) * (vnR(i)**2 + vtR(i)**2 + vzR(i)**2) + 0.5_sp * b2R
            vdbR = vnR(i) * bn + vtR(i) * btR(i) + vzR(i) * bzR(i)
            fr1 = rR(i) * vnR(i); fr2 = fr1 * vnR(i) + ptR - bn * bn
            fr3 = fr1 * vtR(i) - bn * btR(i); fr4 = fr1 * vzR(i) - bn * bzR(i)
            fr5 = (eR + ptR) * vnR(i) - bn * vdbR
            fr7 = vnR(i) * btR(i) - vtR(i) * bn; fr8 = vnR(i) * bzR(i) - vzR(i) * bn
            inv_ds = 1.0_sp / max(1.0e-12_sp, sR - sL)
            fm1 = (sR * fl1 - sL * fr1 + sL * sR * (rR(i) - rL(i))) * inv_ds
            fm2 = (sR * fl2 - sL * fr2 + sL * sR * (rR(i) * vnR(i) - rL(i) * vnL(i))) * inv_ds
            fm3 = (sR * fl3 - sL * fr3 + sL * sR * (rR(i) * vtR(i) - rL(i) * vtL(i))) * inv_ds
            fm4 = (sR * fl4 - sL * fr4 + sL * sR * (rR(i) * vzR(i) - rL(i) * vzL(i))) * inv_ds
            fm5 = (sR * fl5 - sL * fr5 + sL * sR * (eR - eL)) * inv_ds
            fm7 = (sR * fl7 - sL * fr7 + sL * sR * (btR(i) - btL(i))) * inv_ds
            fm8 = (sR * fl8 - sL * fr8 + sL * sR * (bzR(i) - bzL(i))) * inv_ds
            wtL = 0.5_sp + sign(0.5_sp, sL + 0.0_sp)
            wtR = (1.0_sp - wtL) * (0.5_sp + sign(0.5_sp, -sR + 0.0_sp))
            wtM = 1.0_sp - wtL - wtR
            fy(i, 1, j) = wtL * fl1 + wtR * fr1 + wtM * fm1
            fy(i, 3, j) = wtL * fl2 + wtR * fr2 + wtM * fm2
            fy(i, 2, j) = wtL * fl3 + wtR * fr3 + wtM * fm3
            fy(i, 4, j) = wtL * fl4 + wtR * fr4 + wtM * fm4
            fy(i, 5, j) = wtL * fl5 + wtR * fr5 + wtM * fm5
            fy(i, 6, j) = wtL * fl7 + wtR * fr7 + wtM * fm7
            fy(i, 7, j) = 0.0_sp
            fy(i, 8, j) = wtL * fl8 + wtR * fr8 + wtM * fm8
          end do
        else
          do i = 1, nx
            bn = bnA(i)
            inv_r = 1.0_sp / max(RMIN, rL(i)); p_s = max(PMIN, pL(i))
            a2 = gam * p_s * inv_r; b2 = (bn * bn + btL(i) * btL(i) + bzL(i) * bzL(i)) * inv_r
            bn2 = (bn * bn) * inv_r
            disc = max(0.0_sp, (a2 + b2) * (a2 + b2) - 4.0_sp * a2 * bn2)
            cfL = sqrt(max(1.0e-10_sp, 0.5_sp * (a2 + b2 + sqrt(disc))))
            inv_r = 1.0_sp / max(RMIN, rR(i)); p_s = max(PMIN, pR(i))
            a2 = gam * p_s * inv_r; b2 = (bn * bn + btR(i) * btR(i) + bzR(i) * bzR(i)) * inv_r
            bn2 = (bn * bn) * inv_r
            disc = max(0.0_sp, (a2 + b2) * (a2 + b2) - 4.0_sp * a2 * bn2)
            cfR = sqrt(max(1.0e-10_sp, 0.5_sp * (a2 + b2 + sqrt(disc))))
            sL = min(vnL(i) - cfL, vnR(i) - cfR); sR = max(vnL(i) + cfL, vnR(i) + cfR)
            b2L = bn * bn + btL(i) * btL(i) + bzL(i) * bzL(i)
            ptL = pL(i) + 0.5_sp * b2L
            eL = pL(i) * inv_gm1 + 0.5_sp * rL(i) * (vnL(i)**2 + vtL(i)**2 + vzL(i)**2) + 0.5_sp * b2L
            vdbL = vnL(i) * bn + vtL(i) * btL(i) + vzL(i) * bzL(i)
            fl1 = rL(i) * vnL(i); fl2 = fl1 * vnL(i) + ptL - bn * bn
            fl3 = fl1 * vtL(i) - bn * btL(i); fl4 = fl1 * vzL(i) - bn * bzL(i)
            fl5 = (eL + ptL) * vnL(i) - bn * vdbL
            fl7 = vnL(i) * btL(i) - vtL(i) * bn; fl8 = vnL(i) * bzL(i) - vzL(i) * bn
            b2R = bn * bn + btR(i) * btR(i) + bzR(i) * bzR(i)
            ptR = pR(i) + 0.5_sp * b2R
            eR = pR(i) * inv_gm1 + 0.5_sp * rR(i) * (vnR(i)**2 + vtR(i)**2 + vzR(i)**2) + 0.5_sp * b2R
            vdbR = vnR(i) * bn + vtR(i) * btR(i) + vzR(i) * bzR(i)
            fr1 = rR(i) * vnR(i); fr2 = fr1 * vnR(i) + ptR - bn * bn
            fr3 = fr1 * vtR(i) - bn * btR(i); fr4 = fr1 * vzR(i) - bn * bzR(i)
            fr5 = (eR + ptR) * vnR(i) - bn * vdbR
            fr7 = vnR(i) * btR(i) - vtR(i) * bn; fr8 = vnR(i) * bzR(i) - vzR(i) * bn
            inv_ds = 1.0_sp / max(1.0e-12_sp, sR - sL)
            fm1 = (sR * fl1 - sL * fr1 + sL * sR * (rR(i) - rL(i))) * inv_ds
            fm2 = (sR * fl2 - sL * fr2 + sL * sR * (rR(i) * vnR(i) - rL(i) * vnL(i))) * inv_ds
            fm3 = (sR * fl3 - sL * fr3 + sL * sR * (rR(i) * vtR(i) - rL(i) * vtL(i))) * inv_ds
            fm4 = (sR * fl4 - sL * fr4 + sL * sR * (rR(i) * vzR(i) - rL(i) * vzL(i))) * inv_ds
            fm5 = (sR * fl5 - sL * fr5 + sL * sR * (eR - eL)) * inv_ds
            fm7 = (sR * fl7 - sL * fr7 + sL * sR * (btR(i) - btL(i))) * inv_ds
            fm8 = (sR * fl8 - sL * fr8 + sL * sR * (bzR(i) - bzL(i))) * inv_ds
            wtL = 0.5_sp + sign(0.5_sp, sL + 0.0_sp)
            wtR = (1.0_sp - wtL) * (0.5_sp + sign(0.5_sp, -sR + 0.0_sp))
            wtM = 1.0_sp - wtL - wtR
            fy(i, 1, j) = wtL * fl1 + wtR * fr1 + wtM * fm1
            fy(i, 3, j) = wtL * fl2 + wtR * fr2 + wtM * fm2
            fy(i, 2, j) = wtL * fl3 + wtR * fr3 + wtM * fm3
            fy(i, 4, j) = wtL * fl4 + wtR * fr4 + wtM * fm4
            fy(i, 5, j) = wtL * fl5 + wtR * fr5 + wtM * fm5
            fy(i, 6, j) = wtL * fl7 + wtR * fr7 + wtM * fm7
            fy(i, 7, j) = 0.0_sp
            fy(i, 8, j) = wtL * fl8 + wtR * fr8 + wtM * fm8
          end do
        end if
      end do

      do j = 1, ny
        jp = merge(1, j + 1, j == ny)
        do i = 1, nx - 1
          ezc(i, j) = 0.25_sp * (-fx(i, 7, j) - fx(i, 7, jp) + fy(i, 6, j) + fy(i + 1, 6, j))
        end do
        ezc(nx, j) = 0.25_sp * (-fx(nx, 7, j) - fx(nx, 7, jp) + fy(nx, 6, j) + fy(1, 6, j))
      end do

      if (stg == 1) then
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1)
          bxf1(1, j) = bxf(1, j) - dt_dx * (ezc(1, j) - ezc(1, jm))
          byf1(1, j) = byf(1, j) + dt_dx * (ezc(1, j) - ezc(nx, j))
          do i = 2, nx
            bxf1(i, j) = bxf(i, j) - dt_dx * (ezc(i, j) - ezc(i, jm))
            byf1(i, j) = byf(i, j) + dt_dx * (ezc(i, j) - ezc(i - 1, j))
          end do
        end do
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1)
          do i = 1, nx
            im = merge(nx, i - 1, i == 1)
            d1 = max(RMIN, u(i, 1, j) - dt_dx * ((fx(i, 1, j) - fx(im, 1, j)) + (fy(i, 1, j) - fy(i, 1, jm))))
            d2 = u(i, 2, j) - dt_dx * ((fx(i, 2, j) - fx(im, 2, j)) + (fy(i, 2, j) - fy(i, 2, jm)))
            d3 = u(i, 3, j) - dt_dx * ((fx(i, 3, j) - fx(im, 3, j)) + (fy(i, 3, j) - fy(i, 3, jm)))
            d4 = u(i, 4, j) - dt_dx * ((fx(i, 4, j) - fx(im, 4, j)) + (fy(i, 4, j) - fy(i, 4, jm)))
            d5 = u(i, 5, j) - dt_dx * ((fx(i, 5, j) - fx(im, 5, j)) + (fy(i, 5, j) - fy(i, 5, jm)))
            d8 = u(i, 8, j) - dt_dx * ((fx(i, 8, j) - fx(im, 8, j)) + (fy(i, 8, j) - fy(i, 8, jm)))
            bx = 0.5_sp * (bxf1(im, j) + bxf1(i, j))
            by = 0.5_sp * (byf1(i, jm) + byf1(i, j))
            bz = d8
            ke = 0.5_sp * (d2 * d2 + d3 * d3 + d4 * d4) / d1
            me = 0.5_sp * (bx * bx + by * by + bz * bz)
            emin = ke + me + PMIN * inv_gm1
            u1(i, 1, j) = d1; u1(i, 2, j) = d2; u1(i, 3, j) = d3; u1(i, 4, j) = d4
            u1(i, 5, j) = max(emin, d5); u1(i, 6, j) = bx; u1(i, 7, j) = by; u1(i, 8, j) = bz
          end do
        end do
      else
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1)
          bxf(1, j) = 0.5_sp * (bxf(1, j) + bxf1(1, j) - dt_dx * (ezc(1, j) - ezc(1, jm)))
          byf(1, j) = 0.5_sp * (byf(1, j) + byf1(1, j) + dt_dx * (ezc(1, j) - ezc(nx, j)))
          do i = 2, nx
            bxf(i, j) = 0.5_sp * (bxf(i, j) + bxf1(i, j) - dt_dx * (ezc(i, j) - ezc(i, jm)))
            byf(i, j) = 0.5_sp * (byf(i, j) + byf1(i, j) + dt_dx * (ezc(i, j) - ezc(i - 1, j)))
          end do
        end do
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1)
          do i = 1, nx
            im = merge(nx, i - 1, i == 1)
            d1 = max(RMIN, 0.5_sp * (u(i, 1, j) + u1(i, 1, j) - &
                 dt_dx * ((fx(i, 1, j) - fx(im, 1, j)) + (fy(i, 1, j) - fy(i, 1, jm)))))
            d2 = 0.5_sp * (u(i, 2, j) + u1(i, 2, j) - &
                 dt_dx * ((fx(i, 2, j) - fx(im, 2, j)) + (fy(i, 2, j) - fy(i, 2, jm))))
            d3 = 0.5_sp * (u(i, 3, j) + u1(i, 3, j) - &
                 dt_dx * ((fx(i, 3, j) - fx(im, 3, j)) + (fy(i, 3, j) - fy(i, 3, jm))))
            d4 = 0.5_sp * (u(i, 4, j) + u1(i, 4, j) - &
                 dt_dx * ((fx(i, 4, j) - fx(im, 4, j)) + (fy(i, 4, j) - fy(i, 4, jm))))
            d5 = 0.5_sp * (u(i, 5, j) + u1(i, 5, j) - &
                 dt_dx * ((fx(i, 5, j) - fx(im, 5, j)) + (fy(i, 5, j) - fy(i, 5, jm))))
            d8 = 0.5_sp * (u(i, 8, j) + u1(i, 8, j) - &
                 dt_dx * ((fx(i, 8, j) - fx(im, 8, j)) + (fy(i, 8, j) - fy(i, 8, jm))))
            bx = 0.5_sp * (bxf(im, j) + bxf(i, j))
            by = 0.5_sp * (byf(i, jm) + byf(i, j))
            bz = d8
            ke = 0.5_sp * (d2 * d2 + d3 * d3 + d4 * d4) / d1
            me = 0.5_sp * (bx * bx + by * by + bz * bz)
            emin = ke + me + PMIN * inv_gm1
            u(i, 1, j) = d1; u(i, 2, j) = d2; u(i, 3, j) = d3; u(i, 4, j) = d4
            u(i, 5, j) = max(emin, d5); u(i, 6, j) = bx; u(i, 7, j) = by; u(i, 8, j) = bz
          end do
        end do
      end if
    end do
  end subroutine mhd_bench_step_pencil_sp

end module swirltran_mhd
