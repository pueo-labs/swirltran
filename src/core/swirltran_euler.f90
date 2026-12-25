!> Wave 40 solver: 2D Ideal-Gas Compressible Euler Shock-Capturing Gas Dynamics (Kernel K21d).
!>
!> Solves the conservative 2D compressible Euler equations:
!>   d/dt [rho, rho*u, rho*v, E]^T + d/dx F(U) + d/dy G(U) = 0
!> with ideal-gas closure p = (gamma - 1) * (E - 0.5*rho*(u^2 + v^2)).
!>
!> Numerics:
!>   - 2nd-order primitive MUSCL reconstruction (generalized minmod limiter)
!>     with Hu-Adams-Shu positivity fallback to 1st-order if rho <= 0 or p <= 0.
!>   - Toro (1994) HLLC approximate Riemann solver resolving shocks, rarefactions,
!>     and contact / shear discontinuities sharply.
!>   - 2nd-order SSP-RK2 (Heun) time integration under strict 2D unsplit CFL.
!>   - Rigid reflective solid-obstacle mask (exact mirror HLLC wall flux).
!>   - Optical Schlieren (exp(-k*|grad rho|/g_scale)), Density, Mach, and Pressure views,
!>     plus a direct 24-bit RGB wind-tunnel Schlieren/Mach renderer.
!>   - Built-in exact analytical oracles for 1D Sod (1978) shock tube and 2D Shu (1998)
!>     isentropic vortex advection.
module swirltran_euler
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum_dp, bit_checksum_dp
  use swirltran_palette, only: palette_lut_t, DISPLAY_OLED, DISPLAY_CRT, &
       DISPLAY_VECTOR, DISPLAY_LCD
  implicit none
  private

  public :: EULER_BC_OUTFLOW, EULER_BC_WALL, EULER_BC_PERIODIC, EULER_BC_SUPERSONIC_IN
  public :: EULER_PRESET_BOW_SHOCK, EULER_PRESET_SHOCK_BUBBLE, EULER_PRESET_RIEMANN_2D, &
            EULER_PRESET_SEDOV, EULER_PRESET_SOD, EULER_PRESET_SHU_OSHER
  public :: EULER_RECON_MUSCL, EULER_RECON_WENO5Z
  public :: EULER_VIEW_SCHLIEREN, EULER_VIEW_DENSITY, EULER_VIEW_MACH, EULER_VIEW_PRESSURE
  public :: euler_sim_t, euler_diag_t
  public :: euler_init, euler_destroy, euler_set_order
  public :: euler_init_bow_shock, euler_init_shock_bubble, euler_init_riemann_2d, &
            euler_init_sedov, euler_init_sod, euler_init_shu_vortex, euler_init_shu_osher, euler_init_preset
  public :: euler_step, euler_step_cfl, euler_pulse, euler_stir
  public :: euler_diagnostics, euler_display_field, euler_render_rgb, euler_checksum
  public :: euler_sod_exact, euler_shu_vortex_exact
  public :: euler_preset_from_name, euler_preset_name
  public :: euler_bench_ldx, euler_bench_init_sp, euler_bench_step_sp, &
            euler_bench_step_pencil_sp

  integer, parameter :: EULER_BC_OUTFLOW       = 0
  integer, parameter :: EULER_BC_WALL          = 1
  integer, parameter :: EULER_BC_PERIODIC      = 2
  integer, parameter :: EULER_BC_SUPERSONIC_IN = 3

  integer, parameter :: EULER_PRESET_BOW_SHOCK    = 1
  integer, parameter :: EULER_PRESET_SHOCK_BUBBLE = 2
  integer, parameter :: EULER_PRESET_RIEMANN_2D   = 3
  integer, parameter :: EULER_PRESET_SEDOV        = 4
  integer, parameter :: EULER_PRESET_SOD          = 5
  integer, parameter :: EULER_PRESET_SHU_OSHER    = 6

  integer, parameter :: EULER_RECON_MUSCL  = 1
  integer, parameter :: EULER_RECON_WENO5Z = 2

  integer, parameter :: EULER_VIEW_SCHLIEREN = 1
  integer, parameter :: EULER_VIEW_DENSITY   = 2
  integer, parameter :: EULER_VIEW_MACH      = 3
  integer, parameter :: EULER_VIEW_PRESSURE  = 4

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  real(dp), parameter :: EULER_RHO_MIN = 1.0e-8_dp
  real(dp), parameter :: EULER_P_MIN   = 1.0e-8_dp

  type :: euler_sim_t
    integer :: nx = 0
    integer :: ny = 0
    real(dp) :: lx = 2.0_dp
    real(dp) :: ly = 1.0_dp
    real(dp) :: dx = 0.01_dp
    real(dp) :: dy = 0.01_dp
    real(dp) :: gamma = 1.4_dp
    real(dp) :: cfl = 0.42_dp
    real(dp) :: sim_time = 0.0_dp
    integer :: bc_x = EULER_BC_OUTFLOW
    integer :: bc_y = EULER_BC_WALL
    integer :: preset_kind = EULER_PRESET_BOW_SHOCK
    integer :: recon_kind = EULER_RECON_MUSCL
    integer :: view_mode = EULER_VIEW_SCHLIEREN
    integer :: step_count = 0
    integer :: substeps_total = 0
    integer :: floor_repairs = 0
    real(dp) :: lim_theta = 1.3_dp
    ! Supersonic inflow boundary state (used when bc_x == EULER_BC_SUPERSONIC_IN).
    real(dp) :: in_rho = 1.4_dp
    real(dp) :: in_u   = 3.0_dp
    real(dp) :: in_v   = 0.0_dp
    real(dp) :: in_p   = 1.0_dp
    ! Optional analytic circular obstacle geometry for crisp sub-pixel RGB rendering.
    real(dp) :: obs_cx  = 0.0_dp
    real(dp) :: obs_cy  = 0.0_dp
    real(dp) :: obs_rad = 0.0_dp
    ! Solid obstacle mask: 1 = fluid cell, 0 = reflective rigid body.
    integer, allocatable :: mask(:, :)
    ! Conserved variables: rho, mx = rho*u, my = rho*v, E (total energy per unit vol).
    real(dp), allocatable :: rho(:, :), mx(:, :), my(:, :), en(:, :)
    ! Preallocated SSP-RK2 stage + primitive + slope + residual workspaces.
    real(dp), allocatable :: rho1(:, :), mx1(:, :), my1(:, :), en1(:, :)
    real(dp), allocatable :: wr(:, :), wu(:, :), wv(:, :), wp(:, :)
    real(dp), allocatable :: sxr(:, :), sxu(:, :), sxv(:, :), sxp(:, :)
    real(dp), allocatable :: syr(:, :), syu(:, :), syv(:, :), syp(:, :)
    real(dp), allocatable :: fr(:, :), fmx(:, :), fmy(:, :), fen(:, :)
    ! Preallocated visualization cache (refreshed on state updates; zero allocs per frame).
    real(dp), allocatable :: vis_g(:, :), vis_m(:, :), vis_p(:, :)
    real(dp) :: vis_gmax = 1.0e-12_dp
  end type euler_sim_t

  type :: euler_diag_t
    real(dp) :: mass = 0.0_dp
    real(dp) :: mom_x = 0.0_dp
    real(dp) :: mom_y = 0.0_dp
    real(dp) :: energy = 0.0_dp
    real(dp) :: min_rho = 0.0_dp
    real(dp) :: max_rho = 0.0_dp
    real(dp) :: min_p = 0.0_dp
    real(dp) :: max_p = 0.0_dp
    real(dp) :: max_mach = 0.0_dp
    integer :: floor_repairs = 0
  end type euler_diag_t

contains

  pure subroutine reset_clock(sim)
    type(euler_sim_t), intent(inout) :: sim
    sim%sim_time = 0.0_dp
    sim%step_count = 0
    sim%substeps_total = 0
    sim%floor_repairs = 0
    sim%obs_cx = 0.0_dp
    sim%obs_cy = 0.0_dp
    sim%obs_rad = 0.0_dp
  end subroutine reset_clock

  pure subroutine euler_init(sim, nx, ny, lx, ly, gamma_in, bc_x, bc_y, st)
    type(euler_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny, bc_x, bc_y
    real(dp), intent(in) :: lx, ly, gamma_in
    type(status_t), intent(out) :: st

    st = status_ok()
    if (nx < 8 .or. ny < 4 .or. nx > 2048 .or. ny > 2048) then
      st = status_fail(STAT_INVALID_ARG, 'euler_init: grid must be in [8..2048] x [4..2048]')
      return
    end if
    if (.not. ieee_is_finite(lx) .or. .not. ieee_is_finite(ly)) then
      st = status_fail(STAT_INVALID_ARG, 'euler_init: domain lengths must be positive finite')
      return
    end if
    if (lx <= 0.0_dp .or. ly <= 0.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'euler_init: domain lengths must be positive finite')
      return
    end if
    if (.not. ieee_is_finite(gamma_in)) then
      st = status_fail(STAT_INVALID_ARG, 'euler_init: gamma must be in (1.01, 3.0]')
      return
    end if
    if (gamma_in <= 1.01_dp .or. gamma_in > 3.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'euler_init: gamma must be in (1.01, 3.0]')
      return
    end if
    if (bc_x < EULER_BC_OUTFLOW .or. bc_x > EULER_BC_SUPERSONIC_IN .or. &
        bc_y < EULER_BC_OUTFLOW .or. bc_y > EULER_BC_PERIODIC) then
      st = status_fail(STAT_INVALID_ARG, 'euler_init: invalid boundary condition code')
      return
    end if

    sim%nx = nx; sim%ny = ny
    sim%lx = lx; sim%ly = ly
    sim%dx = lx / real(nx, dp)
    sim%dy = ly / real(ny, dp)
    sim%gamma = gamma_in
    sim%bc_x = bc_x
    sim%bc_y = bc_y

    allocate(sim%mask(nx, ny))
    allocate(sim%rho(nx, ny), sim%mx(nx, ny), sim%my(nx, ny), sim%en(nx, ny))
    allocate(sim%rho1(nx, ny), sim%mx1(nx, ny), sim%my1(nx, ny), sim%en1(nx, ny))
    allocate(sim%wr(nx, ny), sim%wu(nx, ny), sim%wv(nx, ny), sim%wp(nx, ny))
    allocate(sim%sxr(nx, ny), sim%sxu(nx, ny), sim%sxv(nx, ny), sim%sxp(nx, ny))
    allocate(sim%syr(nx, ny), sim%syu(nx, ny), sim%syv(nx, ny), sim%syp(nx, ny))
    allocate(sim%fr(nx, ny), sim%fmx(nx, ny), sim%fmy(nx, ny), sim%fen(nx, ny))
    allocate(sim%vis_g(nx, ny), sim%vis_m(nx, ny), sim%vis_p(nx, ny))

    sim%mask = 1
    sim%rho = 1.0_dp; sim%mx = 0.0_dp; sim%my = 0.0_dp
    sim%en = 1.0_dp / (sim%gamma - 1.0_dp)
    sim%rho1 = sim%rho; sim%mx1 = 0.0_dp; sim%my1 = 0.0_dp; sim%en1 = sim%en
    sim%wr = 1.0_dp; sim%wu = 0.0_dp; sim%wv = 0.0_dp; sim%wp = 1.0_dp
    sim%sxr = 0.0_dp; sim%sxu = 0.0_dp; sim%sxv = 0.0_dp; sim%sxp = 0.0_dp
    sim%syr = 0.0_dp; sim%syu = 0.0_dp; sim%syv = 0.0_dp; sim%syp = 0.0_dp
    sim%fr = 0.0_dp; sim%fmx = 0.0_dp; sim%fmy = 0.0_dp; sim%fen = 0.0_dp
    sim%vis_g = 0.0_dp; sim%vis_m = 0.0_dp; sim%vis_p = 1.0_dp
    sim%vis_gmax = 1.0e-12_dp
    call reset_clock(sim)
  end subroutine euler_init

  pure subroutine euler_destroy(sim)
    type(euler_sim_t), intent(inout) :: sim
    if (allocated(sim%mask)) deallocate(sim%mask)
    if (allocated(sim%rho))  deallocate(sim%rho, sim%mx, sim%my, sim%en)
    if (allocated(sim%rho1)) deallocate(sim%rho1, sim%mx1, sim%my1, sim%en1)
    if (allocated(sim%wr))   deallocate(sim%wr, sim%wu, sim%wv, sim%wp)
    if (allocated(sim%sxr))  deallocate(sim%sxr, sim%sxu, sim%sxv, sim%sxp)
    if (allocated(sim%syr))  deallocate(sim%syr, sim%syu, sim%syv, sim%syp)
    if (allocated(sim%fr))   deallocate(sim%fr, sim%fmx, sim%fmy, sim%fen)
    if (allocated(sim%vis_g)) deallocate(sim%vis_g, sim%vis_m, sim%vis_p)
    sim%vis_gmax = 1.0e-12_dp
    sim%nx = 0; sim%ny = 0
  end subroutine euler_destroy

  !> Select spatial/temporal accuracy order: 5 = WENO5-Z + SSP-RK3, otherwise 2 = MUSCL + SSP-RK2.
  pure subroutine euler_set_order(sim, order)
    type(euler_sim_t), intent(inout) :: sim
    integer, intent(in) :: order
    if (order >= 5) then
      sim%recon_kind = EULER_RECON_WENO5Z
    else
      sim%recon_kind = EULER_RECON_MUSCL
    end if
  end subroutine euler_set_order

  !> Borges-Carmona-Costa-Don (2008) 5th-order WENO-Z left-biased interface reconstruction.
  pure real(dp) function weno5z_plus(v0, v1, v2, v3, v4) result(vh)
    real(dp), intent(in) :: v0, v1, v2, v3, v4
    real(dp), parameter :: C13_12 = 13.0_dp / 12.0_dp
    real(dp), parameter :: EPS_Z  = 1.0e-40_dp
    real(dp) :: b0, b1, b2, tau5, a0, a1, a2, q0, q1, q2, inv_a

    b0 = C13_12 * (v0 - 2.0_dp * v1 + v2)**2 + 0.25_dp * (v0 - 4.0_dp * v1 + 3.0_dp * v2)**2
    b1 = C13_12 * (v1 - 2.0_dp * v2 + v3)**2 + 0.25_dp * (v1 - v3)**2
    b2 = C13_12 * (v2 - 2.0_dp * v3 + v4)**2 + 0.25_dp * (3.0_dp * v2 - 4.0_dp * v3 + v4)**2
    tau5 = abs(b0 - b2)
    a0 = 0.1_dp * (1.0_dp + (tau5 / (b0 + EPS_Z))**2)
    a1 = 0.6_dp * (1.0_dp + (tau5 / (b1 + EPS_Z))**2)
    a2 = 0.3_dp * (1.0_dp + (tau5 / (b2 + EPS_Z))**2)
    q0 = ( 2.0_dp * v0 - 7.0_dp * v1 + 11.0_dp * v2) / 6.0_dp
    q1 = (         -v1 + 5.0_dp * v2 +  2.0_dp * v3) / 6.0_dp
    q2 = ( 2.0_dp * v2 + 5.0_dp * v3 -           v4) / 6.0_dp
    inv_a = 1.0_dp / max(EPS_Z, a0 + a1 + a2)
    vh = (a0 * q0 + a1 * q1 + a2 * q2) * inv_a
  end function weno5z_plus

  pure subroutine fetch_ghost_x(sim, rho_i, mx_i, my_i, en_i, ir, j, r_o, mx_o, my_o, en_o, m_o)
    type(euler_sim_t), intent(in) :: sim
    real(dp), intent(in) :: rho_i(sim%nx, sim%ny), mx_i(sim%nx, sim%ny)
    real(dp), intent(in) :: my_i(sim%nx, sim%ny), en_i(sim%nx, sim%ny)
    integer, intent(in) :: ir, j
    real(dp), intent(out) :: r_o, mx_o, my_o, en_o
    integer, intent(out) :: m_o
    integer :: ic, nx

    nx = sim%nx
    if (ir >= 1 .and. ir <= nx) then
      r_o = rho_i(ir, j); mx_o = mx_i(ir, j); my_o = my_i(ir, j); en_o = en_i(ir, j)
      m_o = sim%mask(ir, j)
    else if (sim%bc_x == EULER_BC_PERIODIC) then
      ic = modulo(ir - 1, nx) + 1
      r_o = rho_i(ic, j); mx_o = mx_i(ic, j); my_o = my_i(ic, j); en_o = en_i(ic, j)
      m_o = sim%mask(ic, j)
    else if (ir < 1) then
      if (sim%bc_x == EULER_BC_SUPERSONIC_IN) then
        r_o = sim%in_rho; mx_o = sim%in_rho * sim%in_u; my_o = sim%in_rho * sim%in_v
        en_o = total_energy(sim%in_rho, sim%in_u, sim%in_v, sim%in_p, sim%gamma)
        m_o = 1
      else if (sim%bc_x == EULER_BC_WALL) then
        ic = max(1, min(nx, 1 - ir))
        r_o = rho_i(ic, j); mx_o = -mx_i(ic, j); my_o = my_i(ic, j); en_o = en_i(ic, j)
        m_o = sim%mask(ic, j)
      else
        r_o = rho_i(1, j); mx_o = mx_i(1, j); my_o = my_i(1, j); en_o = en_i(1, j)
        m_o = sim%mask(1, j)
      end if
    else
      if (sim%bc_x == EULER_BC_WALL) then
        ic = max(1, min(nx, 2 * nx + 1 - ir))
        r_o = rho_i(ic, j); mx_o = -mx_i(ic, j); my_o = my_i(ic, j); en_o = en_i(ic, j)
        m_o = sim%mask(ic, j)
      else
        r_o = rho_i(nx, j); mx_o = mx_i(nx, j); my_o = my_i(nx, j); en_o = en_i(nx, j)
        m_o = sim%mask(nx, j)
      end if
    end if
  end subroutine fetch_ghost_x

  pure subroutine fetch_ghost_y(sim, rho_i, mx_i, my_i, en_i, i, jr, r_o, mx_o, my_o, en_o, m_o)
    type(euler_sim_t), intent(in) :: sim
    real(dp), intent(in) :: rho_i(sim%nx, sim%ny), mx_i(sim%nx, sim%ny)
    real(dp), intent(in) :: my_i(sim%nx, sim%ny), en_i(sim%nx, sim%ny)
    integer, intent(in) :: i, jr
    real(dp), intent(out) :: r_o, mx_o, my_o, en_o
    integer, intent(out) :: m_o
    integer :: jc, ny

    ny = sim%ny
    if (jr >= 1 .and. jr <= ny) then
      r_o = rho_i(i, jr); mx_o = mx_i(i, jr); my_o = my_i(i, jr); en_o = en_i(i, jr)
      m_o = sim%mask(i, jr)
    else if (sim%bc_y == EULER_BC_PERIODIC) then
      jc = modulo(jr - 1, ny) + 1
      r_o = rho_i(i, jc); mx_o = mx_i(i, jc); my_o = my_i(i, jc); en_o = en_i(i, jc)
      m_o = sim%mask(i, jc)
    else if (jr < 1) then
      if (sim%bc_y == EULER_BC_WALL) then
        jc = max(1, min(ny, 1 - jr))
        r_o = rho_i(i, jc); mx_o = mx_i(i, jc); my_o = -my_i(i, jc); en_o = en_i(i, jc)
        m_o = sim%mask(i, jc)
      else
        r_o = rho_i(i, 1); mx_o = mx_i(i, 1); my_o = my_i(i, 1); en_o = en_i(i, 1)
        m_o = sim%mask(i, 1)
      end if
    else
      if (sim%bc_y == EULER_BC_WALL) then
        jc = max(1, min(ny, 2 * ny + 1 - jr))
        r_o = rho_i(i, jc); mx_o = mx_i(i, jc); my_o = -my_i(i, jc); en_o = en_i(i, jc)
        m_o = sim%mask(i, jc)
      else
        r_o = rho_i(i, ny); mx_o = mx_i(i, ny); my_o = my_i(i, ny); en_o = en_i(i, ny)
        m_o = sim%mask(i, ny)
      end if
    end if
  end subroutine fetch_ghost_y

  !> Strictly conservative 5th-order FD WENO5-Z RHS with global Lax-Friedrichs splitting
  !> and exact mirror HLLC fallback adjacent to solid mask cells.
  !> Precomputes split cell fluxes once per row/column (eliminating 6x redundant work).
  pure subroutine euler_rhs_weno5z(sim, rho_i, mx_i, my_i, en_i, fr_o, fmx_o, fmy_o, fen_o)
    type(euler_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: rho_i(sim%nx, sim%ny), mx_i(sim%nx, sim%ny)
    real(dp), intent(in) :: my_i(sim%nx, sim%ny), en_i(sim%nx, sim%ny)
    real(dp), intent(out) :: fr_o(sim%nx, sim%ny), fmx_o(sim%nx, sim%ny)
    real(dp), intent(out) :: fmy_o(sim%nx, sim%ny), fen_o(sim%nx, sim%ny)
    integer :: nx, ny, i, j, m, ms(6)
    real(dp) :: gam, gm1, inv_dx, inv_dy, ax, ay, r_c, u_c, v_c, p_c, cs_c
    real(dp) :: rs(6), mxs(6), mys(6), ens(6), fp(4, 6), fm(4, 6), fl(4)
    real(dp) :: rL, uL, vL, pL, rR, uR, vR, pR, fl_r, fl_mx, fl_my, fl_e
    real(dp), allocatable :: r_p(:), mx_p(:), my_p(:), en_p(:)
    real(dp), allocatable :: fp_p(:, :), fm_p(:, :), flx(:, :)
    logical :: row_all_fluid, col_all_fluid

    nx = sim%nx; ny = sim%ny
    gam = sim%gamma; gm1 = gam - 1.0_dp
    inv_dx = 1.0_dp / sim%dx; inv_dy = 1.0_dp / sim%dy

    ax = 1.0e-6_dp; ay = 1.0e-6_dp
    do j = 1, ny
      do i = 1, nx
        if (sim%mask(i, j) == 0) cycle
        r_c = max(EULER_RHO_MIN, rho_i(i, j))
        u_c = mx_i(i, j) / r_c; v_c = my_i(i, j) / r_c
        p_c = max(EULER_P_MIN, gm1 * (en_i(i, j) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
        cs_c = sqrt(gam * p_c / r_c)
        ax = max(ax, abs(u_c) + cs_c)
        ay = max(ay, abs(v_c) + cs_c)
      end do
    end do
    if (sim%bc_x == EULER_BC_SUPERSONIC_IN) then
      cs_c = sqrt(gam * sim%in_p / max(EULER_RHO_MIN, sim%in_rho))
      ax = max(ax, abs(sim%in_u) + cs_c)
    end if
    ax = 1.05_dp * ax; ay = 1.05_dp * ay

    do concurrent (j = 1:ny, i = 1:nx)
      fr_o(i, j) = 0.0_dp; fmx_o(i, j) = 0.0_dp; fmy_o(i, j) = 0.0_dp; fen_o(i, j) = 0.0_dp
    end do

    ! X-direction WENO5-Z faces i = 0..nx.
    allocate(r_p(-2:nx + 3), mx_p(-2:nx + 3), my_p(-2:nx + 3), en_p(-2:nx + 3))
    allocate(fp_p(-2:nx + 3, 4), fm_p(-2:nx + 3, 4), flx(0:nx, 4))
    do j = 1, ny
      row_all_fluid = all(sim%mask(1:nx, j) == 1)
      if (row_all_fluid) then
        do i = -2, nx + 3
          if (i >= 1 .and. i <= nx) then
            r_p(i) = rho_i(i, j); mx_p(i) = mx_i(i, j); my_p(i) = my_i(i, j); en_p(i) = en_i(i, j)
          else
            call fetch_ghost_x(sim, rho_i, mx_i, my_i, en_i, i, j, &
                 r_p(i), mx_p(i), my_p(i), en_p(i), m)
          end if
        end do
        do i = -2, nx + 3
          r_c = max(EULER_RHO_MIN, r_p(i))
          u_c = mx_p(i) / r_c; v_c = my_p(i) / r_c
          p_c = max(EULER_P_MIN, gm1 * (en_p(i) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
          fp_p(i, 1) = 0.5_dp * (mx_p(i) + ax * r_p(i))
          fp_p(i, 2) = 0.5_dp * (mx_p(i) * u_c + p_c + ax * mx_p(i))
          fp_p(i, 3) = 0.5_dp * (my_p(i) * u_c + ax * my_p(i))
          fp_p(i, 4) = 0.5_dp * ((en_p(i) + p_c) * u_c + ax * en_p(i))
          fm_p(i, 1) = 0.5_dp * (mx_p(i) - ax * r_p(i))
          fm_p(i, 2) = 0.5_dp * (mx_p(i) * u_c + p_c - ax * mx_p(i))
          fm_p(i, 3) = 0.5_dp * (my_p(i) * u_c - ax * my_p(i))
          fm_p(i, 4) = 0.5_dp * ((en_p(i) + p_c) * u_c - ax * en_p(i))
        end do
        do m = 1, 4
          do i = 0, nx
            flx(i, m) = weno5z_plus(fp_p(i - 2, m), fp_p(i - 1, m), fp_p(i, m), fp_p(i + 1, m), fp_p(i + 2, m)) + &
                        weno5z_plus(fm_p(i + 3, m), fm_p(i + 2, m), fm_p(i + 1, m), fm_p(i, m), fm_p(i - 1, m))
          end do
        end do
        do i = 1, nx
          fr_o(i, j)  = inv_dx * (flx(i - 1, 1) - flx(i, 1))
          fmx_o(i, j) = inv_dx * (flx(i - 1, 2) - flx(i, 2))
          fmy_o(i, j) = inv_dx * (flx(i - 1, 3) - flx(i, 3))
          fen_o(i, j) = inv_dx * (flx(i - 1, 4) - flx(i, 4))
        end do
      else
        do i = 0, nx
          do m = 1, 6
            call fetch_ghost_x(sim, rho_i, mx_i, my_i, en_i, i + m - 3, j, &
                 rs(m), mxs(m), mys(m), ens(m), ms(m))
          end do
          if (ms(3) == 0 .and. ms(4) == 0) cycle
          if (all(ms == 1)) then
            do m = 1, 6
              r_c = max(EULER_RHO_MIN, rs(m))
              u_c = mxs(m) / r_c; v_c = mys(m) / r_c
              p_c = max(EULER_P_MIN, gm1 * (ens(m) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
              fp(1, m) = 0.5_dp * (mxs(m) + ax * rs(m))
              fp(2, m) = 0.5_dp * (mxs(m) * u_c + p_c + ax * mxs(m))
              fp(3, m) = 0.5_dp * (mys(m) * u_c + ax * mys(m))
              fp(4, m) = 0.5_dp * ((ens(m) + p_c) * u_c + ax * ens(m))
              fm(1, m) = 0.5_dp * (mxs(m) - ax * rs(m))
              fm(2, m) = 0.5_dp * (mxs(m) * u_c + p_c - ax * mxs(m))
              fm(3, m) = 0.5_dp * (mys(m) * u_c - ax * mys(m))
              fm(4, m) = 0.5_dp * ((ens(m) + p_c) * u_c - ax * ens(m))
            end do
            do m = 1, 4
              fl(m) = weno5z_plus(fp(m, 1), fp(m, 2), fp(m, 3), fp(m, 4), fp(m, 5)) + &
                      weno5z_plus(fm(m, 6), fm(m, 5), fm(m, 4), fm(m, 3), fm(m, 2))
            end do
            fl_r = fl(1); fl_mx = fl(2); fl_my = fl(3); fl_e = fl(4)
          else if (ms(3) == 1 .and. ms(4) == 1) then
            rL = max(EULER_RHO_MIN, rs(3)); uL = mxs(3) / rL; vL = mys(3) / rL
            pL = max(EULER_P_MIN, gm1 * (ens(3) - 0.5_dp * rL * (uL * uL + vL * vL)))
            rR = max(EULER_RHO_MIN, rs(4)); uR = mxs(4) / rR; vR = mys(4) / rR
            pR = max(EULER_P_MIN, gm1 * (ens(4) - 0.5_dp * rR * (uR * uR + vR * vR)))
            call hllc_flux_1d(rL, uL, vL, pL, rR, uR, vR, pR, gam, fl_r, fl_mx, fl_my, fl_e)
          else if (ms(3) == 1) then
            rL = max(EULER_RHO_MIN, rs(3)); uL = mxs(3) / rL; vL = mys(3) / rL
            pL = max(EULER_P_MIN, gm1 * (ens(3) - 0.5_dp * rL * (uL * uL + vL * vL)))
            call hllc_flux_1d(rL, uL, vL, pL, rL, -uL, vL, pL, gam, fl_r, fl_mx, fl_my, fl_e)
          else
            rR = max(EULER_RHO_MIN, rs(4)); uR = mxs(4) / rR; vR = mys(4) / rR
            pR = max(EULER_P_MIN, gm1 * (ens(4) - 0.5_dp * rR * (uR * uR + vR * vR)))
            call hllc_flux_1d(rR, -uR, vR, pR, rR, uR, vR, pR, gam, fl_r, fl_mx, fl_my, fl_e)
          end if
          if (i >= 1 .and. ms(3) == 1) then
            fr_o(i, j)  = fr_o(i, j)  - inv_dx * fl_r
            fmx_o(i, j) = fmx_o(i, j) - inv_dx * fl_mx
            fmy_o(i, j) = fmy_o(i, j) - inv_dx * fl_my
            fen_o(i, j) = fen_o(i, j) - inv_dx * fl_e
          end if
          if (i + 1 <= nx .and. ms(4) == 1) then
            fr_o(i + 1, j)  = fr_o(i + 1, j)  + inv_dx * fl_r
            fmx_o(i + 1, j) = fmx_o(i + 1, j) + inv_dx * fl_mx
            fmy_o(i + 1, j) = fmy_o(i + 1, j) + inv_dx * fl_my
            fen_o(i + 1, j) = fen_o(i + 1, j) + inv_dx * fl_e
          end if
        end do
      end if
    end do
    deallocate(r_p, mx_p, my_p, en_p, fp_p, fm_p, flx)

    ! Y-direction WENO5-Z faces j = 0..ny.
    allocate(r_p(-2:ny + 3), mx_p(-2:ny + 3), my_p(-2:ny + 3), en_p(-2:ny + 3))
    allocate(fp_p(-2:ny + 3, 4), fm_p(-2:ny + 3, 4), flx(0:ny, 4))
    do i = 1, nx
      col_all_fluid = all(sim%mask(i, 1:ny) == 1)
      if (col_all_fluid) then
        do j = -2, ny + 3
          if (j >= 1 .and. j <= ny) then
            r_p(j) = rho_i(i, j); mx_p(j) = mx_i(i, j); my_p(j) = my_i(i, j); en_p(j) = en_i(i, j)
          else
            call fetch_ghost_y(sim, rho_i, mx_i, my_i, en_i, i, j, &
                 r_p(j), mx_p(j), my_p(j), en_p(j), m)
          end if
        end do
        do j = -2, ny + 3
          r_c = max(EULER_RHO_MIN, r_p(j))
          u_c = mx_p(j) / r_c; v_c = my_p(j) / r_c
          p_c = max(EULER_P_MIN, gm1 * (en_p(j) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
          fp_p(j, 1) = 0.5_dp * (my_p(j) + ay * r_p(j))
          fp_p(j, 2) = 0.5_dp * (mx_p(j) * v_c + ay * mx_p(j))
          fp_p(j, 3) = 0.5_dp * (my_p(j) * v_c + p_c + ay * my_p(j))
          fp_p(j, 4) = 0.5_dp * ((en_p(j) + p_c) * v_c + ay * en_p(j))
          fm_p(j, 1) = 0.5_dp * (my_p(j) - ay * r_p(j))
          fm_p(j, 2) = 0.5_dp * (mx_p(j) * v_c - ay * mx_p(j))
          fm_p(j, 3) = 0.5_dp * (my_p(j) * v_c + p_c - ay * my_p(j))
          fm_p(j, 4) = 0.5_dp * ((en_p(j) + p_c) * v_c - ay * en_p(j))
        end do
        do m = 1, 4
          do j = 0, ny
            flx(j, m) = weno5z_plus(fp_p(j - 2, m), fp_p(j - 1, m), fp_p(j, m), fp_p(j + 1, m), fp_p(j + 2, m)) + &
                        weno5z_plus(fm_p(j + 3, m), fm_p(j + 2, m), fm_p(j + 1, m), fm_p(j, m), fm_p(j - 1, m))
          end do
        end do
        do j = 1, ny
          fr_o(i, j)  = fr_o(i, j)  + inv_dy * (flx(j - 1, 1) - flx(j, 1))
          fmx_o(i, j) = fmx_o(i, j) + inv_dy * (flx(j - 1, 2) - flx(j, 2))
          fmy_o(i, j) = fmy_o(i, j) + inv_dy * (flx(j - 1, 3) - flx(j, 3))
          fen_o(i, j) = fen_o(i, j) + inv_dy * (flx(j - 1, 4) - flx(j, 4))
        end do
      else
        do j = 0, ny
          do m = 1, 6
            call fetch_ghost_y(sim, rho_i, mx_i, my_i, en_i, i, j + m - 3, &
                 rs(m), mxs(m), mys(m), ens(m), ms(m))
          end do
          if (ms(3) == 0 .and. ms(4) == 0) cycle
          if (all(ms == 1)) then
            do m = 1, 6
              r_c = max(EULER_RHO_MIN, rs(m))
              u_c = mxs(m) / r_c; v_c = mys(m) / r_c
              p_c = max(EULER_P_MIN, gm1 * (ens(m) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
              fp(1, m) = 0.5_dp * (mys(m) + ay * rs(m))
              fp(2, m) = 0.5_dp * (mxs(m) * v_c + ay * mxs(m))
              fp(3, m) = 0.5_dp * (mys(m) * v_c + p_c + ay * mys(m))
              fp(4, m) = 0.5_dp * ((ens(m) + p_c) * v_c + ay * ens(m))
              fm(1, m) = 0.5_dp * (mys(m) - ay * rs(m))
              fm(2, m) = 0.5_dp * (mxs(m) * v_c - ay * mxs(m))
              fm(3, m) = 0.5_dp * (mys(m) * v_c + p_c - ay * mys(m))
              fm(4, m) = 0.5_dp * ((ens(m) + p_c) * v_c - ay * ens(m))
            end do
            do m = 1, 4
              fl(m) = weno5z_plus(fp(m, 1), fp(m, 2), fp(m, 3), fp(m, 4), fp(m, 5)) + &
                      weno5z_plus(fm(m, 6), fm(m, 5), fm(m, 4), fm(m, 3), fm(m, 2))
            end do
            fl_r = fl(1); fl_mx = fl(2); fl_my = fl(3); fl_e = fl(4)
          else if (ms(3) == 1 .and. ms(4) == 1) then
            rL = max(EULER_RHO_MIN, rs(3)); uL = mxs(3) / rL; vL = mys(3) / rL
            pL = max(EULER_P_MIN, gm1 * (ens(3) - 0.5_dp * rL * (uL * uL + vL * vL)))
            rR = max(EULER_RHO_MIN, rs(4)); uR = mxs(4) / rR; vR = mys(4) / rR
            pR = max(EULER_P_MIN, gm1 * (ens(4) - 0.5_dp * rR * (uR * uR + vR * vR)))
            call hllc_flux_1d(rL, vL, uL, pL, rR, vR, uR, pR, gam, fl_r, fl_my, fl_mx, fl_e)
          else if (ms(3) == 1) then
            rL = max(EULER_RHO_MIN, rs(3)); uL = mxs(3) / rL; vL = mys(3) / rL
            pL = max(EULER_P_MIN, gm1 * (ens(3) - 0.5_dp * rL * (uL * uL + vL * vL)))
            call hllc_flux_1d(rL, vL, uL, pL, rL, -vL, uL, pL, gam, fl_r, fl_my, fl_mx, fl_e)
          else
            rR = max(EULER_RHO_MIN, rs(4)); uR = mxs(4) / rR; vR = mys(4) / rR
            pR = max(EULER_P_MIN, gm1 * (ens(4) - 0.5_dp * rR * (uR * uR + vR * vR)))
            call hllc_flux_1d(rR, -vR, uR, pR, rR, vR, uR, pR, gam, fl_r, fl_my, fl_mx, fl_e)
          end if
          if (j >= 1 .and. ms(3) == 1) then
            fr_o(i, j)  = fr_o(i, j)  - inv_dy * fl_r
            fmx_o(i, j) = fmx_o(i, j) - inv_dy * fl_mx
            fmy_o(i, j) = fmy_o(i, j) - inv_dy * fl_my
            fen_o(i, j) = fen_o(i, j) - inv_dy * fl_e
          end if
          if (j + 1 <= ny .and. ms(4) == 1) then
            fr_o(i, j + 1)  = fr_o(i, j + 1)  + inv_dy * fl_r
            fmx_o(i, j + 1) = fmx_o(i, j + 1) + inv_dy * fl_mx
            fmy_o(i, j + 1) = fmy_o(i, j + 1) + inv_dy * fl_my
            fen_o(i, j + 1) = fen_o(i, j + 1) + inv_dy * fl_e
          end if
        end do
      end if
    end do
    deallocate(r_p, mx_p, my_p, en_p, fp_p, fm_p, flx)
  end subroutine euler_rhs_weno5z

  pure real(dp) function minmod3(a, b, c) result(m)
    real(dp), intent(in) :: a, b, c
    if (a > 0.0_dp .and. b > 0.0_dp .and. c > 0.0_dp) then
      m = min(a, min(b, c))
    else if (a < 0.0_dp .and. b < 0.0_dp .and. c < 0.0_dp) then
      m = max(a, max(b, c))
    else
      m = 0.0_dp
    end if
  end function minmod3

  pure real(dp) function total_energy(rho, u, v, p, gam) result(e)
    real(dp), intent(in) :: rho, u, v, p, gam
    e = p / (gam - 1.0_dp) + 0.5_dp * rho * (u * u + v * v)
  end function total_energy

  !> Toro (1994) 1D HLLC Riemann flux in normal/tangential coordinates (un, ut).
  pure subroutine hllc_flux_1d(rL, unL, utL, pL, rR, unR, utR, pR, gam, &
       fr_o, fmn_o, fmt_o, fe_o)
    real(dp), intent(in) :: rL, unL, utL, pL, rR, unR, utR, pR, gam
    real(dp), intent(out) :: fr_o, fmn_o, fmt_o, fe_o
    real(dp) :: cL, cR, eL, eR, p_pvrs, p_st, qL, qR, sL, sR, sM, den
    real(dp) :: fac, u_r, u_mn, u_mt, u_e, f0_r, f0_mn, f0_mt, f0_e
    real(dp) :: rL_s, rR_s, pL_s, pR_s, dL, dR, den_s

    rL_s = max(1.0e-12_dp, rL); rR_s = max(1.0e-12_dp, rR)
    pL_s = max(1.0e-12_dp, pL); pR_s = max(1.0e-12_dp, pR)
    cL = sqrt(gam * pL_s / rL_s)
    cR = sqrt(gam * pR_s / rR_s)
    eL = pL_s / (gam - 1.0_dp) + 0.5_dp * rL_s * (unL * unL + utL * utL)
    eR = pR_s / (gam - 1.0_dp) + 0.5_dp * rR_s * (unR * unR + utR * utR)

    ! Pressure-based wave speed estimates (Toro Ch. 10.5.2).
    p_pvrs = 0.5_dp * (pL_s + pR_s) - 0.125_dp * (unR - unL) * (rL_s + rR_s) * (cL + cR)
    p_st = max(0.0_dp, p_pvrs)
    if (p_st <= pL_s) then
      qL = 1.0_dp
    else
      qL = sqrt(max(1.0_dp, 1.0_dp + (gam + 1.0_dp) / (2.0_dp * gam) * (p_st / pL_s - 1.0_dp)))
    end if
    if (p_st <= pR_s) then
      qR = 1.0_dp
    else
      qR = sqrt(max(1.0_dp, 1.0_dp + (gam + 1.0_dp) / (2.0_dp * gam) * (p_st / pR_s - 1.0_dp)))
    end if

    sL = min(unL - cL * qL, unR - cR)
    sR = max(unR + cR * qR, unL + cL)

    if (0.0_dp <= sL) then
      fr_o  = rL_s * unL
      fmn_o = rL_s * unL * unL + pL_s
      fmt_o = rL_s * unL * utL
      fe_o  = unL * (eL + pL_s)
      return
    end if
    if (0.0_dp >= sR) then
      fr_o  = rR_s * unR
      fmn_o = rR_s * unR * unR + pR_s
      fmt_o = rR_s * unR * utR
      fe_o  = unR * (eR + pR_s)
      return
    end if

    dL  = min(-1.0e-12_dp, sL - unL)
    dR  = max(1.0e-12_dp, sR - unR)
    den = rL_s * dL - rR_s * dR
    den_s = sign(max(abs(den), 1.0e-14_dp), den)
    if (abs(den) < 1.0e-14_dp) then
      sM = 0.5_dp * (unL + unR)
    else
      sM = (pR_s - pL_s + rL_s * unL * dL - rR_s * unR * dR) / den_s
    end if

    if (0.0_dp <= sM) then
      f0_r  = rL_s * unL
      f0_mn = rL_s * unL * unL + pL_s
      f0_mt = rL_s * unL * utL
      f0_e  = unL * (eL + pL_s)
      fac   = rL_s * dL / sign(max(abs(sL - sM), 1.0e-14_dp), sL - sM)
      u_r   = fac
      u_mn  = fac * sM
      u_mt  = fac * utL
      u_e   = fac * (eL / rL_s + (sM - unL) * (sM + pL_s / (rL_s * dL)))
      fr_o  = f0_r  + sL * (u_r  - rL_s)
      fmn_o = f0_mn + sL * (u_mn - rL_s * unL)
      fmt_o = f0_mt + sL * (u_mt - rL_s * utL)
      fe_o  = f0_e  + sL * (u_e  - eL)
    else
      f0_r  = rR_s * unR
      f0_mn = rR_s * unR * unR + pR_s
      f0_mt = rR_s * unR * utR
      f0_e  = unR * (eR + pR_s)
      fac   = rR_s * dR / sign(max(abs(sR - sM), 1.0e-14_dp), sR - sM)
      u_r   = fac
      u_mn  = fac * sM
      u_mt  = fac * utR
      u_e   = fac * (eR / rR_s + (sM - unR) * (sM + pR_s / (rR_s * dR)))
      fr_o  = f0_r  + sR * (u_r  - rR_s)
      fmn_o = f0_mn + sR * (u_mn - rR_s * unR)
      fmt_o = f0_mt + sR * (u_mt - rR_s * utR)
      fe_o  = f0_e  + sR * (u_e  - eR)
    end if
  end subroutine hllc_flux_1d

  !> Compute finite-volume semi-discrete RHS L(U) via MUSCL-HLLC with solid obstacle walls.
  pure subroutine euler_rhs(sim, rho_i, mx_i, my_i, en_i, fr_o, fmx_o, fmy_o, fen_o)
    type(euler_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: rho_i(sim%nx, sim%ny), mx_i(sim%nx, sim%ny)
    real(dp), intent(in) :: my_i(sim%nx, sim%ny), en_i(sim%nx, sim%ny)
    real(dp), intent(out) :: fr_o(sim%nx, sim%ny), fmx_o(sim%nx, sim%ny)
    real(dp), intent(out) :: fmy_o(sim%nx, sim%ny), fen_o(sim%nx, sim%ny)
    integer, parameter :: YTILE = 32
    integer :: nx, ny, i, j, im, ip, jm, jp, nb, ib, i0, i1
    real(dp) :: gam, gm1, inv_gm1, th, inv_dx, inv_dy, r_c, u_c, v_c, p_c
    real(dp) :: rL, uL, vL, pL, rR, uR, vR, pR, fl_r, fl_mx, fl_my, fl_e
    real(dp) :: okL, bL, okR, bR, rLs, rRs, pLs, pRs, cL, cR, sL, sR
    real(dp) :: ddL, ddR, denom, denom_s, w_den, sM, wtL, wtR, wtM, wL_s, wR_s
    real(dp) :: rK, uK, vK, pK, dK, sK, sK_raw, inv_rK, eK, fk1, fk2, fk3, fk4, sK_m, cSK, eSK
    logical :: row_fluid, pair_fluid

    nx = sim%nx; ny = sim%ny
    gam = sim%gamma; gm1 = gam - 1.0_dp; inv_gm1 = 1.0_dp / gm1
    th = sim%lim_theta
    inv_dx = 1.0_dp / sim%dx
    inv_dy = 1.0_dp / sim%dy

    ! 1. Recover primitive variables (rho, u, v, p).
    do concurrent (j = 1:ny, i = 1:nx) local(r_c, u_c, v_c, p_c)
      r_c = max(EULER_RHO_MIN, rho_i(i, j))
      u_c = mx_i(i, j) / r_c
      v_c = my_i(i, j) / r_c
      p_c = max(EULER_P_MIN, gm1 * (en_i(i, j) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
      sim%wr(i, j) = r_c; sim%wu(i, j) = u_c; sim%wv(i, j) = v_c; sim%wp(i, j) = p_c
      fr_o(i, j) = 0.0_dp; fmx_o(i, j) = 0.0_dp; fmy_o(i, j) = 0.0_dp; fen_o(i, j) = 0.0_dp
    end do

    ! 2. Compute limited MUSCL primitive slopes (zero adjacent to solid obstacles).
    do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp)
      if (sim%mask(i, j) == 0) then
        sim%sxr(i, j) = 0.0_dp; sim%sxu(i, j) = 0.0_dp; sim%sxv(i, j) = 0.0_dp; sim%sxp(i, j) = 0.0_dp
        sim%syr(i, j) = 0.0_dp; sim%syu(i, j) = 0.0_dp; sim%syv(i, j) = 0.0_dp; sim%syp(i, j) = 0.0_dp
      else
        if (sim%bc_y == EULER_BC_PERIODIC) then
          jm = merge(ny, j - 1, j == 1)
          jp = merge(1,  j + 1, j == ny)
        else
          jm = max(1, j - 1)
          jp = min(ny, j + 1)
        end if
        if (sim%bc_x == EULER_BC_PERIODIC) then
          im = merge(nx, i - 1, i == 1)
          ip = merge(1,  i + 1, i == nx)
        else
          im = max(1, i - 1)
          ip = min(nx, i + 1)
        end if
        if ((sim%bc_x /= EULER_BC_PERIODIC .and. (i == 1 .or. i == nx)) .or. &
            sim%mask(im, j) == 0 .or. sim%mask(ip, j) == 0) then
          sim%sxr(i, j) = 0.0_dp; sim%sxu(i, j) = 0.0_dp; sim%sxv(i, j) = 0.0_dp; sim%sxp(i, j) = 0.0_dp
        else
          sim%sxr(i, j) = minmod3(th * (sim%wr(i, j) - sim%wr(im, j)), &
               0.5_dp * (sim%wr(ip, j) - sim%wr(im, j)), th * (sim%wr(ip, j) - sim%wr(i, j)))
          sim%sxu(i, j) = minmod3(th * (sim%wu(i, j) - sim%wu(im, j)), &
               0.5_dp * (sim%wu(ip, j) - sim%wu(im, j)), th * (sim%wu(ip, j) - sim%wu(i, j)))
          sim%sxv(i, j) = minmod3(th * (sim%wv(i, j) - sim%wv(im, j)), &
               0.5_dp * (sim%wv(ip, j) - sim%wv(im, j)), th * (sim%wv(ip, j) - sim%wv(i, j)))
          sim%sxp(i, j) = minmod3(th * (sim%wp(i, j) - sim%wp(im, j)), &
               0.5_dp * (sim%wp(ip, j) - sim%wp(im, j)), th * (sim%wp(ip, j) - sim%wp(i, j)))
        end if

        if ((sim%bc_y /= EULER_BC_PERIODIC .and. (j == 1 .or. j == ny)) .or. &
            sim%mask(i, jm) == 0 .or. sim%mask(i, jp) == 0) then
          sim%syr(i, j) = 0.0_dp; sim%syu(i, j) = 0.0_dp; sim%syv(i, j) = 0.0_dp; sim%syp(i, j) = 0.0_dp
        else
          sim%syr(i, j) = minmod3(th * (sim%wr(i, j) - sim%wr(i, jm)), &
               0.5_dp * (sim%wr(i, jp) - sim%wr(i, jm)), th * (sim%wr(i, jp) - sim%wr(i, j)))
          sim%syu(i, j) = minmod3(th * (sim%wu(i, j) - sim%wu(i, jm)), &
               0.5_dp * (sim%wu(i, jp) - sim%wu(i, jm)), th * (sim%wu(i, jp) - sim%wu(i, j)))
          sim%syv(i, j) = minmod3(th * (sim%wv(i, j) - sim%wv(i, jm)), &
               0.5_dp * (sim%wv(i, jp) - sim%wv(i, jm)), th * (sim%wv(i, jp) - sim%wv(i, j)))
          sim%syp(i, j) = minmod3(th * (sim%wp(i, j) - sim%wp(i, jm)), &
               0.5_dp * (sim%wp(i, jp) - sim%wp(i, jm)), th * (sim%wp(i, jp) - sim%wp(i, j)))
        end if
      end if
    end do

    ! 3. X-direction HLLC interface fluxes (independent rows j = 1..ny).
    do concurrent (j = 1:ny) local(i, rL, uL, vL, pL, rR, uR, vR, pR, fl_r, fl_mx, fl_my, fl_e, &
         row_fluid, okL, bL, okR, bR, rLs, rRs, pLs, pRs, cL, cR, sL, sR, ddL, ddR, denom, &
         denom_s, w_den, sM, wtL, wtR, wtM, wL_s, wR_s, rK, uK, vK, pK, dK, sK, sK_raw, &
         inv_rK, eK, fk1, fk2, fk3, fk4, sK_m, cSK, eSK)
      ! Domain X boundary face(s), handling periodic + obstacle masks symmetrically.
      if (sim%bc_x == EULER_BC_PERIODIC) then
        if (sim%mask(nx, j) == 1 .and. sim%mask(1, j) == 1) then
          rL = sim%wr(nx, j) + 0.5_dp * sim%sxr(nx, j)
          uL = sim%wu(nx, j) + 0.5_dp * sim%sxu(nx, j)
          vL = sim%wv(nx, j) + 0.5_dp * sim%sxv(nx, j)
          pL = sim%wp(nx, j) + 0.5_dp * sim%sxp(nx, j)
          if (rL <= EULER_RHO_MIN .or. pL <= EULER_P_MIN) then
            rL = sim%wr(nx, j); uL = sim%wu(nx, j); vL = sim%wv(nx, j); pL = sim%wp(nx, j)
          end if
          rR = sim%wr(1, j) - 0.5_dp * sim%sxr(1, j)
          uR = sim%wu(1, j) - 0.5_dp * sim%sxu(1, j)
          vR = sim%wv(1, j) - 0.5_dp * sim%sxv(1, j)
          pR = sim%wp(1, j) - 0.5_dp * sim%sxp(1, j)
          if (rR <= EULER_RHO_MIN .or. pR <= EULER_P_MIN) then
            rR = sim%wr(1, j); uR = sim%wu(1, j); vR = sim%wv(1, j); pR = sim%wp(1, j)
          end if
          call hllc_flux_1d(rL, uL, vL, pL, rR, uR, vR, pR, gam, fl_r, fl_mx, fl_my, fl_e)
          fr_o(1, j)   = fr_o(1, j)   + inv_dx * fl_r
          fmx_o(1, j)  = fmx_o(1, j)  + inv_dx * fl_mx
          fmy_o(1, j)  = fmy_o(1, j)  + inv_dx * fl_my
          fen_o(1, j)  = fen_o(1, j)  + inv_dx * fl_e
          fr_o(nx, j)  = fr_o(nx, j)  - inv_dx * fl_r
          fmx_o(nx, j) = fmx_o(nx, j) - inv_dx * fl_mx
          fmy_o(nx, j) = fmy_o(nx, j) - inv_dx * fl_my
          fen_o(nx, j) = fen_o(nx, j) - inv_dx * fl_e
        else if (sim%mask(1, j) == 1) then
          rR = sim%wr(1, j); uR = sim%wu(1, j); vR = sim%wv(1, j); pR = sim%wp(1, j)
          call hllc_flux_1d(rR, -uR, vR, pR, rR, uR, vR, pR, gam, fl_r, fl_mx, fl_my, fl_e)
          fr_o(1, j)  = fr_o(1, j)  + inv_dx * fl_r
          fmx_o(1, j) = fmx_o(1, j) + inv_dx * fl_mx
          fmy_o(1, j) = fmy_o(1, j) + inv_dx * fl_my
          fen_o(1, j) = fen_o(1, j) + inv_dx * fl_e
        else if (sim%mask(nx, j) == 1) then
          rL = sim%wr(nx, j); uL = sim%wu(nx, j); vL = sim%wv(nx, j); pL = sim%wp(nx, j)
          call hllc_flux_1d(rL, uL, vL, pL, rL, -uL, vL, pL, gam, fl_r, fl_mx, fl_my, fl_e)
          fr_o(nx, j)  = fr_o(nx, j)  - inv_dx * fl_r
          fmx_o(nx, j) = fmx_o(nx, j) - inv_dx * fl_mx
          fmy_o(nx, j) = fmy_o(nx, j) - inv_dx * fl_my
          fen_o(nx, j) = fen_o(nx, j) - inv_dx * fl_e
        end if
      else if (sim%mask(1, j) == 1) then
        rR = sim%wr(1, j) - 0.5_dp * sim%sxr(1, j)
        uR = sim%wu(1, j) - 0.5_dp * sim%sxu(1, j)
        vR = sim%wv(1, j) - 0.5_dp * sim%sxv(1, j)
        pR = sim%wp(1, j) - 0.5_dp * sim%sxp(1, j)
        if (rR <= EULER_RHO_MIN .or. pR <= EULER_P_MIN) then
          rR = sim%wr(1, j); uR = sim%wu(1, j); vR = sim%wv(1, j); pR = sim%wp(1, j)
        end if
        if (sim%bc_x == EULER_BC_WALL) then
          rL = rR; uL = -uR; vL = vR; pL = pR
        else if (sim%bc_x == EULER_BC_SUPERSONIC_IN) then
          rL = sim%in_rho; uL = sim%in_u; vL = sim%in_v; pL = sim%in_p
        else
          rL = rR; uL = uR; vL = vR; pL = pR
        end if
        call hllc_flux_1d(rL, uL, vL, pL, rR, uR, vR, pR, gam, fl_r, fl_mx, fl_my, fl_e)
        fr_o(1, j)  = fr_o(1, j)  + inv_dx * fl_r
        fmx_o(1, j) = fmx_o(1, j) + inv_dx * fl_mx
        fmy_o(1, j) = fmy_o(1, j) + inv_dx * fl_my
        fen_o(1, j) = fen_o(1, j) + inv_dx * fl_e
      end if

      ! Interior X-faces between cell i and i + 1 (fast branch-free SIMD path on fluid rows).
      row_fluid = all(sim%mask(1:nx, j) == 1)
      if (row_fluid) then
        do i = 1, nx - 1
          rL = sim%wr(i, j) + 0.5_dp * sim%sxr(i, j)
          pL = sim%wp(i, j) + 0.5_dp * sim%sxp(i, j)
          okL = (0.5_dp - sign(0.5_dp, EULER_RHO_MIN - rL + 0.0_dp)) * &
                (0.5_dp - sign(0.5_dp, EULER_P_MIN   - pL + 0.0_dp))
          bL = 1.0_dp - okL
          rL = okL * rL + bL * sim%wr(i, j)
          uL = okL * (sim%wu(i, j) + 0.5_dp * sim%sxu(i, j)) + bL * sim%wu(i, j)
          vL = okL * (sim%wv(i, j) + 0.5_dp * sim%sxv(i, j)) + bL * sim%wv(i, j)
          pL = okL * pL + bL * sim%wp(i, j)

          rR = sim%wr(i + 1, j) - 0.5_dp * sim%sxr(i + 1, j)
          pR = sim%wp(i + 1, j) - 0.5_dp * sim%sxp(i + 1, j)
          okR = (0.5_dp - sign(0.5_dp, EULER_RHO_MIN - rR + 0.0_dp)) * &
                (0.5_dp - sign(0.5_dp, EULER_P_MIN   - pR + 0.0_dp))
          bR = 1.0_dp - okR
          rR = okR * rR + bR * sim%wr(i + 1, j)
          uR = okR * (sim%wu(i + 1, j) - 0.5_dp * sim%sxu(i + 1, j)) + bR * sim%wu(i + 1, j)
          vR = okR * (sim%wv(i + 1, j) - 0.5_dp * sim%sxv(i + 1, j)) + bR * sim%wv(i + 1, j)
          pR = okR * pR + bR * sim%wp(i + 1, j)

          rLs = max(EULER_RHO_MIN, rL); rRs = max(EULER_RHO_MIN, rR)
          pLs = max(EULER_P_MIN, pL);   pRs = max(EULER_P_MIN, pR)
          cL = sqrt(gam * pLs / rLs); cR = sqrt(gam * pRs / rRs)
          sL = min(uL - cL, uR - cR); sR = max(uL + cL, uR + cR)
          ddL = min(-1.0e-12_dp, sL - uL); ddR = max(1.0e-12_dp, sR - uR)
          denom = rLs * ddL - rRs * ddR
          denom_s = sign(max(1.0e-15_dp, abs(denom)), denom)
          w_den = 0.5_dp - sign(0.5_dp, 1.0e-15_dp - abs(denom) + 0.0_dp)
          sM = w_den * ((pRs - pLs + rLs * uL * ddL - rRs * uR * ddR) / denom_s) + &
               (1.0_dp - w_den) * (0.5_dp * (uL + uR))
          wtL = 0.5_dp + sign(0.5_dp, sL + 0.0_dp)
          wtR = (1.0_dp - wtL) * (0.5_dp + sign(0.5_dp, -sR + 0.0_dp))
          wtM = 0.5_dp + sign(0.5_dp, sM + 0.0_dp)
          wL_s = wtL + (1.0_dp - wtL - wtR) * wtM; wR_s = 1.0_dp - wL_s
          rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL + wR_s * uR
          vK = wL_s * vL  + wR_s * vR;  pK = wL_s * pLs + wR_s * pRs
          dK = wL_s * ddL + wR_s * ddR; sK_raw = wL_s * sL + wR_s * sR
          sK = wL_s * min(0.0_dp, sL) + wR_s * max(0.0_dp, sR)
          inv_rK = 1.0_dp / rK
          eK = pK * inv_gm1 + 0.5_dp * rK * (uK * uK + vK * vK)
          fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = (eK + pK) * uK
          sK_m = sign(max(1.0e-15_dp, abs(sK_raw - sM)), sK_raw - sM)
          cSK = rK * dK / sK_m
          eSK = eK * inv_rK + (sM - uK) * (sM + pK * inv_rK / dK)
          fl_r  = fk1 + sK * (cSK - rK)
          fl_mx = fk2 + sK * (cSK * sM - fk1)
          fl_my = fk3 + sK * (cSK * vK - rK * vK)
          fl_e  = fk4 + sK * (cSK * eSK - eK)

          fr_o(i, j)      = fr_o(i, j)      - inv_dx * fl_r
          fmx_o(i, j)     = fmx_o(i, j)     - inv_dx * fl_mx
          fmy_o(i, j)     = fmy_o(i, j)     - inv_dx * fl_my
          fen_o(i, j)     = fen_o(i, j)     - inv_dx * fl_e
          fr_o(i + 1, j)  = fr_o(i + 1, j)  + inv_dx * fl_r
          fmx_o(i + 1, j) = fmx_o(i + 1, j) + inv_dx * fl_mx
          fmy_o(i + 1, j) = fmy_o(i + 1, j) + inv_dx * fl_my
          fen_o(i + 1, j) = fen_o(i + 1, j) + inv_dx * fl_e
        end do
      else
        do i = 1, nx - 1
          if (sim%mask(i, j) == 0 .and. sim%mask(i + 1, j) == 0) cycle
          if (sim%mask(i, j) == 1 .and. sim%mask(i + 1, j) == 1) then
            rL = sim%wr(i, j) + 0.5_dp * sim%sxr(i, j)
            uL = sim%wu(i, j) + 0.5_dp * sim%sxu(i, j)
            vL = sim%wv(i, j) + 0.5_dp * sim%sxv(i, j)
            pL = sim%wp(i, j) + 0.5_dp * sim%sxp(i, j)
            if (rL <= EULER_RHO_MIN .or. pL <= EULER_P_MIN) then
              rL = sim%wr(i, j); uL = sim%wu(i, j); vL = sim%wv(i, j); pL = sim%wp(i, j)
            end if
            rR = sim%wr(i + 1, j) - 0.5_dp * sim%sxr(i + 1, j)
            uR = sim%wu(i + 1, j) - 0.5_dp * sim%sxu(i + 1, j)
            vR = sim%wv(i + 1, j) - 0.5_dp * sim%sxv(i + 1, j)
            pR = sim%wp(i + 1, j) - 0.5_dp * sim%sxp(i + 1, j)
            if (rR <= EULER_RHO_MIN .or. pR <= EULER_P_MIN) then
              rR = sim%wr(i + 1, j); uR = sim%wu(i + 1, j); vR = sim%wv(i + 1, j); pR = sim%wp(i + 1, j)
            end if
            call hllc_flux_1d(rL, uL, vL, pL, rR, uR, vR, pR, gam, fl_r, fl_mx, fl_my, fl_e)
            fr_o(i, j)      = fr_o(i, j)      - inv_dx * fl_r
            fmx_o(i, j)     = fmx_o(i, j)     - inv_dx * fl_mx
            fmy_o(i, j)     = fmy_o(i, j)     - inv_dx * fl_my
            fen_o(i, j)     = fen_o(i, j)     - inv_dx * fl_e
            fr_o(i + 1, j)  = fr_o(i + 1, j)  + inv_dx * fl_r
            fmx_o(i + 1, j) = fmx_o(i + 1, j) + inv_dx * fl_mx
            fmy_o(i + 1, j) = fmy_o(i + 1, j) + inv_dx * fl_my
            fen_o(i + 1, j) = fen_o(i + 1, j) + inv_dx * fl_e
          else if (sim%mask(i, j) == 1) then
            rL = sim%wr(i, j); uL = sim%wu(i, j); vL = sim%wv(i, j); pL = sim%wp(i, j)
            call hllc_flux_1d(rL, uL, vL, pL, rL, -uL, vL, pL, gam, fl_r, fl_mx, fl_my, fl_e)
            fr_o(i, j)  = fr_o(i, j)  - inv_dx * fl_r
            fmx_o(i, j) = fmx_o(i, j) - inv_dx * fl_mx
            fmy_o(i, j) = fmy_o(i, j) - inv_dx * fl_my
            fen_o(i, j) = fen_o(i, j) - inv_dx * fl_e
          else
            rR = sim%wr(i + 1, j); uR = sim%wu(i + 1, j); vR = sim%wv(i + 1, j); pR = sim%wp(i + 1, j)
            call hllc_flux_1d(rR, -uR, vR, pR, rR, uR, vR, pR, gam, fl_r, fl_mx, fl_my, fl_e)
            fr_o(i + 1, j)  = fr_o(i + 1, j)  + inv_dx * fl_r
            fmx_o(i + 1, j) = fmx_o(i + 1, j) + inv_dx * fl_mx
            fmy_o(i + 1, j) = fmy_o(i + 1, j) + inv_dx * fl_my
            fen_o(i + 1, j) = fen_o(i + 1, j) + inv_dx * fl_e
          end if
        end do
      end if

      ! Right domain boundary face (non-periodic; periodic already applied above).
      if (sim%bc_x /= EULER_BC_PERIODIC .and. sim%mask(nx, j) == 1) then
        rL = sim%wr(nx, j) + 0.5_dp * sim%sxr(nx, j)
        uL = sim%wu(nx, j) + 0.5_dp * sim%sxu(nx, j)
        vL = sim%wv(nx, j) + 0.5_dp * sim%sxv(nx, j)
        pL = sim%wp(nx, j) + 0.5_dp * sim%sxp(nx, j)
        if (rL <= EULER_RHO_MIN .or. pL <= EULER_P_MIN) then
          rL = sim%wr(nx, j); uL = sim%wu(nx, j); vL = sim%wv(nx, j); pL = sim%wp(nx, j)
        end if
        if (sim%bc_x == EULER_BC_WALL) then
          rR = rL; uR = -uL; vR = vL; pR = pL
        else
          rR = rL; uR = uL; vR = vL; pR = pL
        end if
        call hllc_flux_1d(rL, uL, vL, pL, rR, uR, vR, pR, gam, fl_r, fl_mx, fl_my, fl_e)
        fr_o(nx, j)  = fr_o(nx, j)  - inv_dx * fl_r
        fmx_o(nx, j) = fmx_o(nx, j) - inv_dx * fl_mx
        fmy_o(nx, j) = fmy_o(nx, j) - inv_dx * fl_my
        fen_o(nx, j) = fen_o(nx, j) - inv_dx * fl_e
      end if
    end do

    ! 4. Y-direction HLLC interface fluxes (cache-tiled 32-column slabs for unit-stride memory).
    nb = (nx + YTILE - 1) / YTILE
    do concurrent (ib = 1:nb) &
         local(i0, i1, i, j, rL, uL, vL, pL, rR, uR, vR, pR, fl_r, fl_mx, fl_my, fl_e, &
         pair_fluid, okL, bL, okR, bR, rLs, rRs, pLs, pRs, cL, cR, sL, sR, ddL, ddR, denom, &
         denom_s, w_den, sM, wtL, wtR, wtM, wL_s, wR_s, rK, uK, vK, pK, dK, sK, sK_raw, &
         inv_rK, eK, fk1, fk2, fk3, fk4, sK_m, cSK, eSK)
      i0 = (ib - 1) * YTILE + 1
      i1 = min(nx, i0 + YTILE - 1)

      ! Bottom / periodic Y domain boundary face.
      do i = i0, i1
        if (sim%bc_y == EULER_BC_PERIODIC) then
          if (sim%mask(i, ny) == 1 .and. sim%mask(i, 1) == 1) then
            rL = sim%wr(i, ny) + 0.5_dp * sim%syr(i, ny)
            uL = sim%wu(i, ny) + 0.5_dp * sim%syu(i, ny)
            vL = sim%wv(i, ny) + 0.5_dp * sim%syv(i, ny)
            pL = sim%wp(i, ny) + 0.5_dp * sim%syp(i, ny)
            if (rL <= EULER_RHO_MIN .or. pL <= EULER_P_MIN) then
              rL = sim%wr(i, ny); uL = sim%wu(i, ny); vL = sim%wv(i, ny); pL = sim%wp(i, ny)
            end if
            rR = sim%wr(i, 1) - 0.5_dp * sim%syr(i, 1)
            uR = sim%wu(i, 1) - 0.5_dp * sim%syu(i, 1)
            vR = sim%wv(i, 1) - 0.5_dp * sim%syv(i, 1)
            pR = sim%wp(i, 1) - 0.5_dp * sim%syp(i, 1)
            if (rR <= EULER_RHO_MIN .or. pR <= EULER_P_MIN) then
              rR = sim%wr(i, 1); uR = sim%wu(i, 1); vR = sim%wv(i, 1); pR = sim%wp(i, 1)
            end if
            call hllc_flux_1d(rL, vL, uL, pL, rR, vR, uR, pR, gam, fl_r, fl_my, fl_mx, fl_e)
            fr_o(i, 1)   = fr_o(i, 1)   + inv_dy * fl_r
            fmx_o(i, 1)  = fmx_o(i, 1)  + inv_dy * fl_mx
            fmy_o(i, 1)  = fmy_o(i, 1)  + inv_dy * fl_my
            fen_o(i, 1)  = fen_o(i, 1)  + inv_dy * fl_e
            fr_o(i, ny)  = fr_o(i, ny)  - inv_dy * fl_r
            fmx_o(i, ny) = fmx_o(i, ny) - inv_dy * fl_mx
            fmy_o(i, ny) = fmy_o(i, ny) - inv_dy * fl_my
            fen_o(i, ny) = fen_o(i, ny) - inv_dy * fl_e
          else if (sim%mask(i, 1) == 1) then
            rR = sim%wr(i, 1); uR = sim%wu(i, 1); vR = sim%wv(i, 1); pR = sim%wp(i, 1)
            call hllc_flux_1d(rR, -vR, uR, pR, rR, vR, uR, pR, gam, fl_r, fl_my, fl_mx, fl_e)
            fr_o(i, 1)  = fr_o(i, 1)  + inv_dy * fl_r
            fmx_o(i, 1) = fmx_o(i, 1) + inv_dy * fl_mx
            fmy_o(i, 1) = fmy_o(i, 1) + inv_dy * fl_my
            fen_o(i, 1) = fen_o(i, 1) + inv_dy * fl_e
          else if (sim%mask(i, ny) == 1) then
            rL = sim%wr(i, ny); uL = sim%wu(i, ny); vL = sim%wv(i, ny); pL = sim%wp(i, ny)
            call hllc_flux_1d(rL, vL, uL, pL, rL, -vL, uL, pL, gam, fl_r, fl_my, fl_mx, fl_e)
            fr_o(i, ny)  = fr_o(i, ny)  - inv_dy * fl_r
            fmx_o(i, ny) = fmx_o(i, ny) - inv_dy * fl_mx
            fmy_o(i, ny) = fmy_o(i, ny) - inv_dy * fl_my
            fen_o(i, ny) = fen_o(i, ny) - inv_dy * fl_e
          end if
        else if (sim%mask(i, 1) == 1) then
          rR = sim%wr(i, 1) - 0.5_dp * sim%syr(i, 1)
          uR = sim%wu(i, 1) - 0.5_dp * sim%syu(i, 1)
          vR = sim%wv(i, 1) - 0.5_dp * sim%syv(i, 1)
          pR = sim%wp(i, 1) - 0.5_dp * sim%syp(i, 1)
          if (rR <= EULER_RHO_MIN .or. pR <= EULER_P_MIN) then
            rR = sim%wr(i, 1); uR = sim%wu(i, 1); vR = sim%wv(i, 1); pR = sim%wp(i, 1)
          end if
          if (sim%bc_y == EULER_BC_WALL) then
            rL = rR; uL = uR; vL = -vR; pL = pR
          else
            rL = rR; uL = uR; vL = vR; pL = pR
          end if
          call hllc_flux_1d(rL, vL, uL, pL, rR, vR, uR, pR, gam, fl_r, fl_my, fl_mx, fl_e)
          fr_o(i, 1)  = fr_o(i, 1)  + inv_dy * fl_r
          fmx_o(i, 1) = fmx_o(i, 1) + inv_dy * fl_mx
          fmy_o(i, 1) = fmy_o(i, 1) + inv_dy * fl_my
          fen_o(i, 1) = fen_o(i, 1) + inv_dy * fl_e
        end if
      end do

      ! Interior Y-faces between row j and j + 1 (unit-stride SIMD fast path on fluid pairs).
      do j = 1, ny - 1
        pair_fluid = all(sim%mask(i0:i1, j) == 1) .and. all(sim%mask(i0:i1, j + 1) == 1)
        if (pair_fluid) then
          do i = i0, i1
            rL = sim%wr(i, j) + 0.5_dp * sim%syr(i, j)
            pL = sim%wp(i, j) + 0.5_dp * sim%syp(i, j)
            okL = (0.5_dp - sign(0.5_dp, EULER_RHO_MIN - rL + 0.0_dp)) * &
                  (0.5_dp - sign(0.5_dp, EULER_P_MIN   - pL + 0.0_dp))
            bL = 1.0_dp - okL
            rL = okL * rL + bL * sim%wr(i, j)
            uL = okL * (sim%wu(i, j) + 0.5_dp * sim%syu(i, j)) + bL * sim%wu(i, j)
            vL = okL * (sim%wv(i, j) + 0.5_dp * sim%syv(i, j)) + bL * sim%wv(i, j)
            pL = okL * pL + bL * sim%wp(i, j)

            rR = sim%wr(i, j + 1) - 0.5_dp * sim%syr(i, j + 1)
            pR = sim%wp(i, j + 1) - 0.5_dp * sim%syp(i, j + 1)
            okR = (0.5_dp - sign(0.5_dp, EULER_RHO_MIN - rR + 0.0_dp)) * &
                  (0.5_dp - sign(0.5_dp, EULER_P_MIN   - pR + 0.0_dp))
            bR = 1.0_dp - okR
            rR = okR * rR + bR * sim%wr(i, j + 1)
            uR = okR * (sim%wu(i, j + 1) - 0.5_dp * sim%syu(i, j + 1)) + bR * sim%wu(i, j + 1)
            vR = okR * (sim%wv(i, j + 1) - 0.5_dp * sim%syv(i, j + 1)) + bR * sim%wv(i, j + 1)
            pR = okR * pR + bR * sim%wp(i, j + 1)

            rLs = max(EULER_RHO_MIN, rL); rRs = max(EULER_RHO_MIN, rR)
            pLs = max(EULER_P_MIN, pL);   pRs = max(EULER_P_MIN, pR)
            cL = sqrt(gam * pLs / rLs); cR = sqrt(gam * pRs / rRs)
            sL = min(vL - cL, vR - cR); sR = max(vL + cL, vR + cR)
            ddL = min(-1.0e-12_dp, sL - vL); ddR = max(1.0e-12_dp, sR - vR)
            denom = rLs * ddL - rRs * ddR
            denom_s = sign(max(1.0e-15_dp, abs(denom)), denom)
            w_den = 0.5_dp - sign(0.5_dp, 1.0e-15_dp - abs(denom) + 0.0_dp)
            sM = w_den * ((pRs - pLs + rLs * vL * ddL - rRs * vR * ddR) / denom_s) + &
                 (1.0_dp - w_den) * (0.5_dp * (vL + vR))
            wtL = 0.5_dp + sign(0.5_dp, sL + 0.0_dp)
            wtR = (1.0_dp - wtL) * (0.5_dp + sign(0.5_dp, -sR + 0.0_dp))
            wtM = 0.5_dp + sign(0.5_dp, sM + 0.0_dp)
            wL_s = wtL + (1.0_dp - wtL - wtR) * wtM; wR_s = 1.0_dp - wL_s
            rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL + wR_s * uR
            vK = wL_s * vL  + wR_s * vR;  pK = wL_s * pLs + wR_s * pRs
            dK = wL_s * ddL + wR_s * ddR; sK_raw = wL_s * sL + wR_s * sR
            sK = wL_s * min(0.0_dp, sL) + wR_s * max(0.0_dp, sR)
            inv_rK = 1.0_dp / rK
            eK = pK * inv_gm1 + 0.5_dp * rK * (vK * vK + uK * uK)
            fk1 = rK * vK; fk3 = fk1 * vK + pK; fk2 = fk1 * uK; fk4 = (eK + pK) * vK
            sK_m = sign(max(1.0e-15_dp, abs(sK_raw - sM)), sK_raw - sM)
            cSK = rK * dK / sK_m
            eSK = eK * inv_rK + (sM - vK) * (sM + pK * inv_rK / dK)
            fl_r  = fk1 + sK * (cSK - rK)
            fl_mx = fk2 + sK * (cSK * uK - rK * uK)
            fl_my = fk3 + sK * (cSK * sM - fk1)
            fl_e  = fk4 + sK * (cSK * eSK - eK)

            fr_o(i, j)      = fr_o(i, j)      - inv_dy * fl_r
            fmx_o(i, j)     = fmx_o(i, j)     - inv_dy * fl_mx
            fmy_o(i, j)     = fmy_o(i, j)     - inv_dy * fl_my
            fen_o(i, j)     = fen_o(i, j)     - inv_dy * fl_e
            fr_o(i, j + 1)  = fr_o(i, j + 1)  + inv_dy * fl_r
            fmx_o(i, j + 1) = fmx_o(i, j + 1) + inv_dy * fl_mx
            fmy_o(i, j + 1) = fmy_o(i, j + 1) + inv_dy * fl_my
            fen_o(i, j + 1) = fen_o(i, j + 1) + inv_dy * fl_e
          end do
        else
          do i = i0, i1
            if (sim%mask(i, j) == 0 .and. sim%mask(i, j + 1) == 0) cycle
            if (sim%mask(i, j) == 1 .and. sim%mask(i, j + 1) == 1) then
              rL = sim%wr(i, j) + 0.5_dp * sim%syr(i, j)
              uL = sim%wu(i, j) + 0.5_dp * sim%syu(i, j)
              vL = sim%wv(i, j) + 0.5_dp * sim%syv(i, j)
              pL = sim%wp(i, j) + 0.5_dp * sim%syp(i, j)
              if (rL <= EULER_RHO_MIN .or. pL <= EULER_P_MIN) then
                rL = sim%wr(i, j); uL = sim%wu(i, j); vL = sim%wv(i, j); pL = sim%wp(i, j)
              end if
              rR = sim%wr(i, j + 1) - 0.5_dp * sim%syr(i, j + 1)
              uR = sim%wu(i, j + 1) - 0.5_dp * sim%syu(i, j + 1)
              vR = sim%wv(i, j + 1) - 0.5_dp * sim%syv(i, j + 1)
              pR = sim%wp(i, j + 1) - 0.5_dp * sim%syp(i, j + 1)
              if (rR <= EULER_RHO_MIN .or. pR <= EULER_P_MIN) then
                rR = sim%wr(i, j + 1); uR = sim%wu(i, j + 1); vR = sim%wv(i, j + 1); pR = sim%wp(i, j + 1)
              end if
              call hllc_flux_1d(rL, vL, uL, pL, rR, vR, uR, pR, gam, fl_r, fl_my, fl_mx, fl_e)
              fr_o(i, j)      = fr_o(i, j)      - inv_dy * fl_r
              fmx_o(i, j)     = fmx_o(i, j)     - inv_dy * fl_mx
              fmy_o(i, j)     = fmy_o(i, j)     - inv_dy * fl_my
              fen_o(i, j)     = fen_o(i, j)     - inv_dy * fl_e
              fr_o(i, j + 1)  = fr_o(i, j + 1)  + inv_dy * fl_r
              fmx_o(i, j + 1) = fmx_o(i, j + 1) + inv_dy * fl_mx
              fmy_o(i, j + 1) = fmy_o(i, j + 1) + inv_dy * fl_my
              fen_o(i, j + 1) = fen_o(i, j + 1) + inv_dy * fl_e
            else if (sim%mask(i, j) == 1) then
              rL = sim%wr(i, j); uL = sim%wu(i, j); vL = sim%wv(i, j); pL = sim%wp(i, j)
              call hllc_flux_1d(rL, vL, uL, pL, rL, -vL, uL, pL, gam, fl_r, fl_my, fl_mx, fl_e)
              fr_o(i, j)  = fr_o(i, j)  - inv_dy * fl_r
              fmx_o(i, j) = fmx_o(i, j) - inv_dy * fl_mx
              fmy_o(i, j) = fmy_o(i, j) - inv_dy * fl_my
              fen_o(i, j) = fen_o(i, j) - inv_dy * fl_e
            else
              rR = sim%wr(i, j + 1); uR = sim%wu(i, j + 1); vR = sim%wv(i, j + 1); pR = sim%wp(i, j + 1)
              call hllc_flux_1d(rR, -vR, uR, pR, rR, vR, uR, pR, gam, fl_r, fl_my, fl_mx, fl_e)
              fr_o(i, j + 1)  = fr_o(i, j + 1)  + inv_dy * fl_r
              fmx_o(i, j + 1) = fmx_o(i, j + 1) + inv_dy * fl_mx
              fmy_o(i, j + 1) = fmy_o(i, j + 1) + inv_dy * fl_my
              fen_o(i, j + 1) = fen_o(i, j + 1) + inv_dy * fl_e
            end if
          end do
        end if
      end do

      ! Top domain boundary face (non-periodic).
      if (sim%bc_y /= EULER_BC_PERIODIC) then
        do i = i0, i1
          if (sim%mask(i, ny) == 1) then
            rL = sim%wr(i, ny) + 0.5_dp * sim%syr(i, ny)
            uL = sim%wu(i, ny) + 0.5_dp * sim%syu(i, ny)
            vL = sim%wv(i, ny) + 0.5_dp * sim%syv(i, ny)
            pL = sim%wp(i, ny) + 0.5_dp * sim%syp(i, ny)
            if (rL <= EULER_RHO_MIN .or. pL <= EULER_P_MIN) then
              rL = sim%wr(i, ny); uL = sim%wu(i, ny); vL = sim%wv(i, ny); pL = sim%wp(i, ny)
            end if
            if (sim%bc_y == EULER_BC_WALL) then
              rR = rL; uR = uL; vR = -vL; pR = pL
            else
              rR = rL; uR = uL; vR = vL; pR = pL
            end if
            call hllc_flux_1d(rL, vL, uL, pL, rR, vR, uR, pR, gam, fl_r, fl_my, fl_mx, fl_e)
            fr_o(i, ny)  = fr_o(i, ny)  - inv_dy * fl_r
            fmx_o(i, ny) = fmx_o(i, ny) - inv_dy * fl_mx
            fmy_o(i, ny) = fmy_o(i, ny) - inv_dy * fl_my
            fen_o(i, ny) = fen_o(i, ny) - inv_dy * fl_e
          end if
        end do
      end if
    end do
  end subroutine euler_rhs

  pure real(dp) function max_inv_dt(sim) result(smax)
    type(euler_sim_t), intent(in) :: sim
    integer :: i, j
    real(dp) :: r_c, u_c, v_c, p_c, c_s, rate, gm1, inv_dx, inv_dy

    gm1 = sim%gamma - 1.0_dp
    inv_dx = 1.0_dp / sim%dx
    inv_dy = 1.0_dp / sim%dy
    smax = 0.0_dp
    do j = 1, sim%ny
      do i = 1, sim%nx
        if (sim%mask(i, j) == 0) cycle
        r_c = max(EULER_RHO_MIN, sim%rho(i, j))
        u_c = sim%mx(i, j) / r_c
        v_c = sim%my(i, j) / r_c
        p_c = max(EULER_P_MIN, gm1 * (sim%en(i, j) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
        c_s = sqrt(sim%gamma * p_c / r_c)
        rate = (abs(u_c) + c_s) * inv_dx + (abs(v_c) + c_s) * inv_dy
        if (rate > smax) smax = rate
      end do
    end do
  end function max_inv_dt

  pure subroutine enforce_positivity(sim, rho_a, mx_a, my_a, en_a)
    type(euler_sim_t), intent(inout) :: sim
    real(dp), intent(inout) :: rho_a(sim%nx, sim%ny), mx_a(sim%nx, sim%ny)
    real(dp), intent(inout) :: my_a(sim%nx, sim%ny), en_a(sim%nx, sim%ny)
    integer :: i, j
    real(dp) :: r_c, u_c, v_c, ke, e_min, gm1

    gm1 = sim%gamma - 1.0_dp
    do j = 1, sim%ny
      do i = 1, sim%nx
        if (sim%mask(i, j) == 0) cycle
        if (rho_a(i, j) < EULER_RHO_MIN) then
          rho_a(i, j) = EULER_RHO_MIN
          mx_a(i, j) = 0.0_dp
          my_a(i, j) = 0.0_dp
          sim%floor_repairs = sim%floor_repairs + 1
        end if
        r_c = rho_a(i, j)
        u_c = mx_a(i, j) / r_c
        v_c = my_a(i, j) / r_c
        ke = 0.5_dp * r_c * (u_c * u_c + v_c * v_c)
        e_min = ke + EULER_P_MIN / gm1
        if (en_a(i, j) < e_min) then
          en_a(i, j) = e_min
          sim%floor_repairs = sim%floor_repairs + 1
        end if
      end do
    end do
  end subroutine enforce_positivity

  !> Refresh preallocated Schlieren gradient, Mach, and pressure caches.
  pure subroutine refresh_euler_vis_cache(sim)
    type(euler_sim_t), intent(inout) :: sim
    integer :: i, j, im, ip, jm_c, jp_c, nx, ny
    real(dp) :: drdx, drdy, gmag, r_c, u_c, v_c, p_c, c_s, gm1

    nx = sim%nx; ny = sim%ny
    gm1 = sim%gamma - 1.0_dp
    do concurrent (j = 1:ny, i = 1:nx) &
         local(im, ip, jm_c, jp_c, drdx, drdy, gmag, r_c, u_c, v_c, p_c, c_s)
      if (sim%mask(i, j) == 0) then
        sim%vis_g(i, j) = 0.0_dp
        sim%vis_m(i, j) = 0.0_dp
        sim%vis_p(i, j) = 1.0_dp
      else
        im = max(1, i - 1); ip = min(nx, i + 1)
        jm_c = max(1, j - 1); jp_c = min(ny, j + 1)
        if (sim%mask(im, j) == 0) im = i
        if (sim%mask(ip, j) == 0) ip = i
        if (sim%mask(i, jm_c) == 0) jm_c = j
        if (sim%mask(i, jp_c) == 0) jp_c = j
        drdx = (sim%rho(ip, j) - sim%rho(im, j)) / max(sim%dx, real(ip - im, dp) * sim%dx)
        drdy = (sim%rho(i, jp_c) - sim%rho(i, jm_c)) / max(sim%dy, real(jp_c - jm_c, dp) * sim%dy)
        gmag = sqrt(drdx * drdx + drdy * drdy)
        sim%vis_g(i, j) = gmag
        r_c = max(EULER_RHO_MIN, sim%rho(i, j))
        u_c = sim%mx(i, j) / r_c
        v_c = sim%my(i, j) / r_c
        p_c = max(EULER_P_MIN, gm1 * (sim%en(i, j) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
        c_s = sqrt(sim%gamma * p_c / r_c)
        sim%vis_m(i, j) = sqrt(u_c * u_c + v_c * v_c) / max(1.0e-12_dp, c_s)
        sim%vis_p(i, j) = p_c
      end if
    end do
    sim%vis_gmax = max(1.0e-12_dp, maxval(sim%vis_g))
  end subroutine refresh_euler_vis_cache

  pure subroutine step_ssprk2(sim, dt)
    type(euler_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: dt
    integer :: i, j

    call euler_rhs(sim, sim%rho, sim%mx, sim%my, sim%en, sim%fr, sim%fmx, sim%fmy, sim%fen)
    do concurrent (j = 1:sim%ny, i = 1:sim%nx)
      if (sim%mask(i, j) == 0) then
        sim%rho1(i, j) = sim%rho(i, j); sim%mx1(i, j) = 0.0_dp
        sim%my1(i, j) = 0.0_dp; sim%en1(i, j) = sim%en(i, j)
      else
        sim%rho1(i, j) = sim%rho(i, j) + dt * sim%fr(i, j)
        sim%mx1(i, j)  = sim%mx(i, j)  + dt * sim%fmx(i, j)
        sim%my1(i, j)  = sim%my(i, j)  + dt * sim%fmy(i, j)
        sim%en1(i, j)  = sim%en(i, j)  + dt * sim%fen(i, j)
      end if
    end do
    call enforce_positivity(sim, sim%rho1, sim%mx1, sim%my1, sim%en1)

    call euler_rhs(sim, sim%rho1, sim%mx1, sim%my1, sim%en1, sim%fr, sim%fmx, sim%fmy, sim%fen)
    do concurrent (j = 1:sim%ny, i = 1:sim%nx)
      if (sim%mask(i, j) /= 0) then
        sim%rho(i, j) = 0.5_dp * (sim%rho(i, j) + sim%rho1(i, j) + dt * sim%fr(i, j))
        sim%mx(i, j)  = 0.5_dp * (sim%mx(i, j)  + sim%mx1(i, j)  + dt * sim%fmx(i, j))
        sim%my(i, j)  = 0.5_dp * (sim%my(i, j)  + sim%my1(i, j)  + dt * sim%fmy(i, j))
        sim%en(i, j)  = 0.5_dp * (sim%en(i, j)  + sim%en1(i, j)  + dt * sim%fen(i, j))
      end if
    end do
    call enforce_positivity(sim, sim%rho, sim%mx, sim%my, sim%en)

    sim%sim_time = sim%sim_time + dt
    sim%substeps_total = sim%substeps_total + 1
  end subroutine step_ssprk2

  !> 3-stage Gottlieb-Shu SSP-RK3 time integration for 5th-order WENO5-Z (zero extra arrays).
  pure subroutine step_ssprk3(sim, dt)
    type(euler_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: dt
    real(dp), parameter :: ONE_THIRD = 1.0_dp / 3.0_dp
    real(dp), parameter :: TWO_THIRD = 2.0_dp / 3.0_dp
    integer :: i, j

    ! Stage 1: u1 = u + dt * L(u)
    call euler_rhs_weno5z(sim, sim%rho, sim%mx, sim%my, sim%en, sim%fr, sim%fmx, sim%fmy, sim%fen)
    do concurrent (j = 1:sim%ny, i = 1:sim%nx)
      if (sim%mask(i, j) == 0) then
        sim%rho1(i, j) = sim%rho(i, j); sim%mx1(i, j) = 0.0_dp
        sim%my1(i, j) = 0.0_dp; sim%en1(i, j) = sim%en(i, j)
      else
        sim%rho1(i, j) = sim%rho(i, j) + dt * sim%fr(i, j)
        sim%mx1(i, j)  = sim%mx(i, j)  + dt * sim%fmx(i, j)
        sim%my1(i, j)  = sim%my(i, j)  + dt * sim%fmy(i, j)
        sim%en1(i, j)  = sim%en(i, j)  + dt * sim%fen(i, j)
      end if
    end do
    call enforce_positivity(sim, sim%rho1, sim%mx1, sim%my1, sim%en1)

    ! Stage 2: u2 = 0.75 * u + 0.25 * (u1 + dt * L(u1)) stored in u1
    call euler_rhs_weno5z(sim, sim%rho1, sim%mx1, sim%my1, sim%en1, sim%fr, sim%fmx, sim%fmy, sim%fen)
    do concurrent (j = 1:sim%ny, i = 1:sim%nx)
      if (sim%mask(i, j) /= 0) then
        sim%rho1(i, j) = 0.75_dp * sim%rho(i, j) + 0.25_dp * (sim%rho1(i, j) + dt * sim%fr(i, j))
        sim%mx1(i, j)  = 0.75_dp * sim%mx(i, j)  + 0.25_dp * (sim%mx1(i, j)  + dt * sim%fmx(i, j))
        sim%my1(i, j)  = 0.75_dp * sim%my(i, j)  + 0.25_dp * (sim%my1(i, j)  + dt * sim%fmy(i, j))
        sim%en1(i, j)  = 0.75_dp * sim%en(i, j)  + 0.25_dp * (sim%en1(i, j)  + dt * sim%fen(i, j))
      end if
    end do
    call enforce_positivity(sim, sim%rho1, sim%mx1, sim%my1, sim%en1)

    ! Stage 3: u^{n+1} = (1/3) * u + (2/3) * (u2 + dt * L(u2))
    call euler_rhs_weno5z(sim, sim%rho1, sim%mx1, sim%my1, sim%en1, sim%fr, sim%fmx, sim%fmy, sim%fen)
    do concurrent (j = 1:sim%ny, i = 1:sim%nx)
      if (sim%mask(i, j) /= 0) then
        sim%rho(i, j) = ONE_THIRD * sim%rho(i, j) + TWO_THIRD * (sim%rho1(i, j) + dt * sim%fr(i, j))
        sim%mx(i, j)  = ONE_THIRD * sim%mx(i, j)  + TWO_THIRD * (sim%mx1(i, j)  + dt * sim%fmx(i, j))
        sim%my(i, j)  = ONE_THIRD * sim%my(i, j)  + TWO_THIRD * (sim%my1(i, j)  + dt * sim%fmy(i, j))
        sim%en(i, j)  = ONE_THIRD * sim%en(i, j)  + TWO_THIRD * (sim%en1(i, j)  + dt * sim%fen(i, j))
      end if
    end do
    call enforce_positivity(sim, sim%rho, sim%mx, sim%my, sim%en)

    sim%sim_time = sim%sim_time + dt
    sim%substeps_total = sim%substeps_total + 1
  end subroutine step_ssprk3

  !> Advance one adaptive CFL substep (SSP-RK2 MUSCL or SSP-RK3 WENO5-Z).
  pure subroutine euler_step_cfl(sim, dt_used, dt_max)
    type(euler_sim_t), intent(inout) :: sim
    real(dp), intent(out) :: dt_used
    real(dp), intent(in), optional :: dt_max
    real(dp) :: smax, dt_cfl

    if (present(dt_max)) then
      if (.not. ieee_is_finite(dt_max)) then
        dt_used = 0.0_dp
        return
      end if
      if (dt_max <= 0.0_dp) then
        dt_used = 0.0_dp
        return
      end if
    end if
    smax = max_inv_dt(sim)
    if (smax > 1.0e-12_dp) then
      dt_cfl = sim%cfl / smax
    else
      dt_cfl = sim%cfl * min(sim%dx, sim%dy)
    end if
    if (present(dt_max)) then
      dt_used = min(dt_cfl, dt_max)
    else
      dt_used = dt_cfl
    end if
    if (sim%recon_kind == EULER_RECON_WENO5Z) then
      call step_ssprk3(sim, dt_used)
    else
      call step_ssprk2(sim, dt_used)
    end if
    sim%step_count = sim%step_count + 1
    call refresh_euler_vis_cache(sim)
  end subroutine euler_step_cfl

  !> Advance the Euler solver by exact physical interval dt_target via CFL substeps.
  pure subroutine euler_step(sim, dt_target)
    type(euler_sim_t), intent(inout) :: sim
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
        dt_sub = min(rem, sim%cfl / smax)
      else
        dt_sub = rem
      end if
      if (sim%recon_kind == EULER_RECON_WENO5Z) then
        call step_ssprk3(sim, dt_sub)
      else
        call step_ssprk2(sim, dt_sub)
      end if
      rem = rem - dt_sub
    end do
    sim%step_count = sim%step_count + 1
    call refresh_euler_vis_cache(sim)
  end subroutine euler_step

  !> Preset 1: Mach-3 Supersonic Flow Past a Rigid Cylinder (Detached Bow Shock).
  pure subroutine euler_init_bow_shock(sim, mach_inf)
    type(euler_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: mach_inf
    real(dp) :: m_inf, rho0, p0, c0, u0, cx, cy, rad, x, y, r2
    integer :: i, j

    call reset_clock(sim)
    sim%preset_kind = EULER_PRESET_BOW_SHOCK
    sim%bc_x = EULER_BC_SUPERSONIC_IN
    sim%bc_y = EULER_BC_WALL
    m_inf = 3.0_dp
    if (present(mach_inf)) m_inf = max(1.2_dp, min(8.0_dp, mach_inf))

    rho0 = sim%gamma
    p0 = 1.0_dp
    c0 = sqrt(sim%gamma * p0 / rho0)
    u0 = m_inf * c0
    sim%in_rho = rho0; sim%in_u = u0; sim%in_v = 0.0_dp; sim%in_p = p0

    cx = 0.34_dp * sim%lx
    cy = 0.50_dp * sim%ly
    rad = 0.14_dp * sim%ly
    sim%obs_cx = cx; sim%obs_cy = cy; sim%obs_rad = rad

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dy
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        r2 = (x - cx)**2 + (y - cy)**2
        if (r2 <= rad * rad) then
          sim%mask(i, j) = 0
          sim%rho(i, j) = rho0
          sim%mx(i, j) = 0.0_dp
          sim%my(i, j) = 0.0_dp
          sim%en(i, j) = total_energy(rho0, 0.0_dp, 0.0_dp, p0, sim%gamma)
        else
          sim%mask(i, j) = 1
          sim%rho(i, j) = rho0
          sim%mx(i, j) = rho0 * u0
          sim%my(i, j) = 0.0_dp
          sim%en(i, j) = total_energy(rho0, u0, 0.0_dp, p0, sim%gamma)
        end if
      end do
    end do
    call refresh_euler_vis_cache(sim)
  end subroutine euler_init_bow_shock

  !> Preset 2: Planar Mach-2.2 Shock Impacting a Dense Gas Bubble (Richtmyer-Meshkov).
  pure subroutine euler_init_shock_bubble(sim, mach_s)
    type(euler_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: mach_s
    real(dp) :: ms, g, r1, p1, c1, r2, p2, u2, x_sh, bx, by, brad, x, y, d2, rr, uu, pp
    integer :: i, j

    call reset_clock(sim)
    sim%preset_kind = EULER_PRESET_SHOCK_BUBBLE
    sim%bc_x = EULER_BC_SUPERSONIC_IN
    sim%bc_y = EULER_BC_WALL
    ms = 2.2_dp
    if (present(mach_s)) ms = max(1.2_dp, min(6.0_dp, mach_s))

    g = sim%gamma
    r1 = 1.0_dp; p1 = 1.0_dp; c1 = sqrt(g * p1 / r1)
    ! Exact Rankine-Hugoniot post-shock state moving right at speed ms*c1 into quiescent gas.
    r2 = r1 * ((g + 1.0_dp) * ms * ms) / ((g - 1.0_dp) * ms * ms + 2.0_dp)
    p2 = p1 * (1.0_dp + (2.0_dp * g / (g + 1.0_dp)) * (ms * ms - 1.0_dp))
    u2 = (2.0_dp * c1 / (g + 1.0_dp)) * (ms - 1.0_dp / ms)
    sim%in_rho = r2; sim%in_u = u2; sim%in_v = 0.0_dp; sim%in_p = p2

    x_sh = 0.18_dp * sim%lx
    bx = 0.42_dp * sim%lx
    by = 0.50_dp * sim%ly
    brad = 0.22_dp * sim%ly
    sim%mask = 1

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dy
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        if (x < x_sh) then
          rr = r2; uu = u2; pp = p2
        else
          d2 = ((x - bx)**2 + (y - by)**2) / (brad * brad)
          if (d2 < 1.0_dp) then
            ! Heavy SF6/R22 bubble (smooth 1-cell transition avoids grid staircasing).
            rr = r1 + 2.2_dp * (0.5_dp + 0.5_dp * tanh(6.0_dp * (1.0_dp - sqrt(d2))))
          else
            rr = r1
          end if
          uu = 0.0_dp; pp = p1
        end if
        sim%rho(i, j) = rr
        sim%mx(i, j) = rr * uu
        sim%my(i, j) = 0.0_dp
        sim%en(i, j) = total_energy(rr, uu, 0.0_dp, pp, g)
      end do
    end do
    call refresh_euler_vis_cache(sim)
  end subroutine euler_init_shock_bubble

  !> Preset 3: Lax & Liu (1998) 2D Four-Quadrant Riemann Problem (Configuration 3).
  pure subroutine euler_init_riemann_2d(sim)
    type(euler_sim_t), intent(inout) :: sim
    real(dp) :: x, y, x0, y0, rr, uu, vv, pp
    integer :: i, j

    call reset_clock(sim)
    sim%preset_kind = EULER_PRESET_RIEMANN_2D
    sim%bc_x = EULER_BC_OUTFLOW
    sim%bc_y = EULER_BC_OUTFLOW
    sim%mask = 1
    x0 = 0.62_dp * sim%lx
    y0 = 0.62_dp * sim%ly

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dy
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        if (x >= x0 .and. y >= y0) then
          rr = 1.5_dp;      uu = 0.0_dp;    vv = 0.0_dp;    pp = 1.5_dp
        else if (x < x0 .and. y >= y0) then
          rr = 0.5323_dp;   uu = 1.206_dp;  vv = 0.0_dp;    pp = 0.3_dp
        else if (x < x0 .and. y < y0) then
          rr = 0.138_dp;    uu = 1.206_dp;  vv = 1.206_dp;  pp = 0.029_dp
        else
          rr = 0.5323_dp;   uu = 0.0_dp;    vv = 1.206_dp;  pp = 0.3_dp
        end if
        sim%rho(i, j) = rr
        sim%mx(i, j) = rr * uu
        sim%my(i, j) = rr * vv
        sim%en(i, j) = total_energy(rr, uu, vv, pp, sim%gamma)
      end do
    end do
    call refresh_euler_vis_cache(sim)
  end subroutine euler_init_riemann_2d

  !> Preset 4: 2D Cylindrical Sedov-Taylor Point Blast Wave.
  pure subroutine euler_init_sedov(sim, e_blast)
    type(euler_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: e_blast
    real(dp) :: e0, cx, cy, sig, x, y, r2, w_sum, p_bg, p_c, w_ij
    integer :: i, j

    call reset_clock(sim)
    sim%preset_kind = EULER_PRESET_SEDOV
    sim%bc_x = EULER_BC_WALL
    sim%bc_y = EULER_BC_WALL
    sim%mask = 1
    e0 = 1.0_dp
    if (present(e_blast)) e0 = max(0.05_dp, e_blast)
    p_bg = 1.0e-4_dp
    cx = 0.5_dp * sim%lx
    cy = 0.5_dp * sim%ly
    sig = 1.6_dp * max(sim%dx, sim%dy)

    w_sum = 0.0_dp
    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dy
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        r2 = (x - cx)**2 + (y - cy)**2
        w_sum = w_sum + exp(-r2 / (sig * sig))
      end do
    end do
    w_sum = max(1.0e-30_dp, w_sum * sim%dx * sim%dy)

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dy
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        r2 = (x - cx)**2 + (y - cy)**2
        w_ij = exp(-r2 / (sig * sig)) / w_sum
        p_c = p_bg + (sim%gamma - 1.0_dp) * e0 * w_ij
        sim%rho(i, j) = 1.0_dp
        sim%mx(i, j) = 0.0_dp
        sim%my(i, j) = 0.0_dp
        sim%en(i, j) = total_energy(1.0_dp, 0.0_dp, 0.0_dp, p_c, sim%gamma)
      end do
    end do
    call refresh_euler_vis_cache(sim)
  end subroutine euler_init_sedov

  !> Preset 5: Exact 1D Sod (1978) Shock Tube along x (uniform in y).
  pure subroutine euler_init_sod(sim)
    type(euler_sim_t), intent(inout) :: sim
    real(dp) :: x, x0, rr, pp
    integer :: i, j

    call reset_clock(sim)
    sim%preset_kind = EULER_PRESET_SOD
    sim%bc_x = EULER_BC_WALL
    sim%bc_y = EULER_BC_WALL
    sim%mask = 1
    x0 = 0.5_dp * sim%lx

    do j = 1, sim%ny
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        if (x < x0) then
          rr = 1.0_dp; pp = 1.0_dp
        else
          rr = 0.125_dp; pp = 0.1_dp
        end if
        sim%rho(i, j) = rr
        sim%mx(i, j) = 0.0_dp
        sim%my(i, j) = 0.0_dp
        sim%en(i, j) = total_energy(rr, 0.0_dp, 0.0_dp, pp, sim%gamma)
      end do
    end do
    call refresh_euler_vis_cache(sim)
  end subroutine euler_init_sod

  !> Preset 6: Shu-Osher (1989) Mach-3 Shock-Entropy Wave Interaction along x in [-5, 5].
  pure subroutine euler_init_shu_osher(sim)
    type(euler_sim_t), intent(inout) :: sim
    real(dp) :: x_phys, rr, uu, pp
    integer :: i, j

    call reset_clock(sim)
    sim%preset_kind = EULER_PRESET_SHU_OSHER
    sim%bc_x = EULER_BC_OUTFLOW
    sim%bc_y = EULER_BC_PERIODIC
    sim%mask = 1
    do j = 1, sim%ny
      do i = 1, sim%nx
        x_phys = -5.0_dp + 10.0_dp * (real(i, dp) - 0.5_dp) / real(sim%nx, dp)
        if (x_phys < -4.0_dp) then
          rr = 3.857143_dp
          uu = 2.629369_dp
          pp = 10.333333_dp
        else
          rr = 1.0_dp + 0.2_dp * sin(5.0_dp * x_phys)
          uu = 0.0_dp
          pp = 1.0_dp
        end if
        sim%rho(i, j) = rr
        sim%mx(i, j) = rr * uu
        sim%my(i, j) = 0.0_dp
        sim%en(i, j) = total_energy(rr, uu, 0.0_dp, pp, sim%gamma)
      end do
    end do
    call refresh_euler_vis_cache(sim)
  end subroutine euler_init_shu_osher

  !> Analytical Verification Oracle: 2D Shu (1998) Isentropic Vortex on periodic [0, Lx] x [0, Ly].
  pure subroutine euler_init_shu_vortex(sim, beta_in)
    type(euler_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: beta_in
    real(dp) :: beta, x, y, rr, uu, vv, pp
    integer :: i, j

    call reset_clock(sim)
    sim%bc_x = EULER_BC_PERIODIC
    sim%bc_y = EULER_BC_PERIODIC
    sim%mask = 1
    beta = 5.0_dp
    if (present(beta_in)) beta = beta_in

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dy
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        call euler_shu_vortex_exact(x, y, 0.0_dp, sim%lx, sim%ly, sim%gamma, beta, rr, uu, vv, pp)
        sim%rho(i, j) = rr
        sim%mx(i, j) = rr * uu
        sim%my(i, j) = rr * vv
        sim%en(i, j) = total_energy(rr, uu, vv, pp, sim%gamma)
      end do
    end do
    call refresh_euler_vis_cache(sim)
  end subroutine euler_init_shu_vortex

  !> Exact analytical solution for 2D Shu (1998) periodic isentropic vortex advected at (1, 1).
  pure subroutine euler_shu_vortex_exact(x, y, t, lx, ly, gam, beta, rho, u, v, p)
    real(dp), intent(in) :: x, y, t, lx, ly, gam, beta
    real(dp), intent(out) :: rho, u, v, p
    real(dp) :: xc, yc, dx_p, dy_p, r2, exp_f, du, dv, dt_temp

    xc = modulo(0.5_dp * lx + 1.0_dp * t, lx)
    yc = modulo(0.5_dp * ly + 1.0_dp * t, ly)
    dx_p = x - xc
    if (dx_p >  0.5_dp * lx) dx_p = dx_p - lx
    if (dx_p < -0.5_dp * lx) dx_p = dx_p + lx
    dy_p = y - yc
    if (dy_p >  0.5_dp * ly) dy_p = dy_p - ly
    if (dy_p < -0.5_dp * ly) dy_p = dy_p + ly

    r2 = dx_p * dx_p + dy_p * dy_p
    exp_f = exp(0.5_dp * (1.0_dp - r2))
    du = -(beta / (2.0_dp * PI_DP)) * exp_f * dy_p
    dv =  (beta / (2.0_dp * PI_DP)) * exp_f * dx_p
    dt_temp = -((gam - 1.0_dp) * beta * beta) / (8.0_dp * gam * PI_DP * PI_DP) * exp(1.0_dp - r2)

    u = 1.0_dp + du
    v = 1.0_dp + dv
    rho = (1.0_dp + dt_temp)**(1.0_dp / (gam - 1.0_dp))
    p = rho**gam
  end subroutine euler_shu_vortex_exact

  !> Exact analytical nonlinear Riemann solution for 1D Sod (1978) shock tube at (x, t).
  !> Solves f_L(p*) + f_R(p*) + (u_R - u_L) = 0 via Newton-Raphson to machine precision.
  pure subroutine euler_sod_exact(x, t, x0, gam, rho_ex, u_ex, p_ex)
    real(dp), intent(in) :: x, t, x0, gam
    real(dp), intent(out) :: rho_ex, u_ex, p_ex
    real(dp), parameter :: RL = 1.0_dp, UL = 0.0_dp, PL = 1.0_dp
    real(dp), parameter :: RR = 0.125_dp, UR = 0.0_dp, PR = 0.1_dp
    real(dp) :: cL, cR, g1, g2, g3, g4, g5, g6, g7, aR, bR
    real(dp) :: p_st, u_st, fL, dfL, fR, dfR, dp_step, xi, s_sh, c_st, r_stL, r_stR, shL, stL
    integer :: it

    if (t <= 1.0e-15_dp) then
      if (x < x0) then
        rho_ex = RL; u_ex = UL; p_ex = PL
      else
        rho_ex = RR; u_ex = UR; p_ex = PR
      end if
      return
    end if

    cL = sqrt(gam * PL / RL)
    cR = sqrt(gam * PR / RR)
    g1 = (gam - 1.0_dp) / (2.0_dp * gam)
    g2 = (gam + 1.0_dp) / (2.0_dp * gam)
    g3 = 2.0_dp * gam / (gam - 1.0_dp)
    g4 = 2.0_dp / (gam - 1.0_dp)
    g5 = 2.0_dp / (gam + 1.0_dp)
    g6 = (gam - 1.0_dp) / (gam + 1.0_dp)
    g7 = (gam - 1.0_dp) / 2.0_dp

    aR = g5 / RR
    bR = g6 * PR
    p_st = 0.3_dp
    do it = 1, 30
      ! Left wave is a rarefaction (p* < pL); right wave is a shock (p* > pR).
      fL  = g4 * cL * ((p_st / PL)**g1 - 1.0_dp)
      dfL = (1.0_dp / (RL * cL)) * (p_st / PL)**(-g2)
      fR  = (p_st - PR) * sqrt(aR / (p_st + bR))
      dfR = sqrt(aR / (p_st + bR)) * (1.0_dp - 0.5_dp * (p_st - PR) / (p_st + bR))
      dp_step = (fL + fR + (UR - UL)) / (dfL + dfR)
      p_st = max(1.0e-10_dp, p_st - dp_step)
      if (abs(dp_step) < 1.0e-14_dp * p_st) exit
    end do

    u_st = 0.5_dp * (UL + UR) + 0.5_dp * (fR - fL)
    r_stL = RL * (p_st / PL)**(1.0_dp / gam)
    r_stR = RR * ((p_st / PR + g6) / (g6 * (p_st / PR) + 1.0_dp))
    c_st = cL * (p_st / PL)**g1
    shL = UL - cL
    stL = u_st - c_st
    s_sh = UR + cR * sqrt(g2 * (p_st / PR) + g1)

    xi = (x - x0) / t
    if (xi <= shL) then
      rho_ex = RL; u_ex = UL; p_ex = PL
    else if (xi <= stL) then
      u_ex = g5 * (cL + g7 * UL + xi)
      rho_ex = RL * max(1.0e-12_dp, g5 + (g6 / cL) * (UL - xi))**g4
      p_ex = PL * max(1.0e-12_dp, g5 + (g6 / cL) * (UL - xi))**g3
    else if (xi <= u_st) then
      rho_ex = r_stL; u_ex = u_st; p_ex = p_st
    else if (xi <= s_sh) then
      rho_ex = r_stR; u_ex = u_st; p_ex = p_st
    else
      rho_ex = RR; u_ex = UR; p_ex = PR
    end if
  end subroutine euler_sod_exact

  pure subroutine euler_init_preset(sim, preset_id)
    type(euler_sim_t), intent(inout) :: sim
    integer, intent(in) :: preset_id
    select case (preset_id)
    case (EULER_PRESET_SHOCK_BUBBLE)
      call euler_init_shock_bubble(sim)
    case (EULER_PRESET_RIEMANN_2D)
      call euler_init_riemann_2d(sim)
    case (EULER_PRESET_SEDOV)
      call euler_init_sedov(sim)
    case (EULER_PRESET_SOD)
      call euler_init_sod(sim)
    case (EULER_PRESET_SHU_OSHER)
      call euler_init_shu_osher(sim)
    case default
      call euler_init_bow_shock(sim)
    end select
  end subroutine euler_init_preset

  pure integer function euler_preset_from_name(name) result(pid)
    character(len=*), intent(in) :: name
    character(len=32) :: low
    integer :: i, ic

    low = ''
    do i = 1, min(len_trim(name), len(low))
      ic = iachar(name(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else
        low(i:i) = name(i:i)
      end if
    end do
    select case (trim(low))
    case ('bubble', 'shock-bubble', 'rm', 'richtmyer-meshkov')
      pid = EULER_PRESET_SHOCK_BUBBLE
    case ('riemann', 'quad', '2d-riemann', 'lax-liu')
      pid = EULER_PRESET_RIEMANN_2D
    case ('blast', 'sedov', 'sedov-taylor', 'explosion')
      pid = EULER_PRESET_SEDOV
    case ('sod', 'tube', 'shock-tube')
      pid = EULER_PRESET_SOD
    case ('shuosher', 'shu-osher', 'shock-entropy')
      pid = EULER_PRESET_SHU_OSHER
    case default
      pid = EULER_PRESET_BOW_SHOCK
    end select
  end function euler_preset_from_name

  pure function euler_preset_name(pid) result(label)
    integer, intent(in) :: pid
    character(len=24) :: label
    select case (pid)
    case (EULER_PRESET_SHOCK_BUBBLE); label = 'Shock-Bubble RM (M=2.2)'
    case (EULER_PRESET_RIEMANN_2D);   label = '2D 4-Quadrant Riemann'
    case (EULER_PRESET_SEDOV);        label = 'Sedov-Taylor Blast Wave'
    case (EULER_PRESET_SOD);          label = 'Sod 1D Shock Tube'
    case (EULER_PRESET_SHU_OSHER);    label = 'Shu-Osher Shock-Entropy'
    case default;                     label = 'Mach-3 Cylinder Bow'
    end select
  end function euler_preset_name

  !> Interactive 'v' key pulse: trigger a centered blast or re-launch shock wave.
  pure subroutine euler_pulse(sim)
    type(euler_sim_t), intent(inout) :: sim
    call euler_stir(sim, 0.25_sp, 0.50_sp, 1.0_sp)
  end subroutine euler_pulse

  !> Interactive click/tap: inject a localized high-pressure blast wave at (gx, gy) in [0, 1].
  pure subroutine euler_stir(sim, gx, gy, strength)
    type(euler_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, strength
    real(dp) :: cx, cy, x, y, r2, s2, dp_add, gm1
    integer :: i, j

    cx = max(0.05_dp, min(0.95_dp, real(gx, dp))) * sim%lx
    cy = (1.0_dp - max(0.05_dp, min(0.95_dp, real(gy, dp)))) * sim%ly
    s2 = (0.055_dp * min(sim%lx, sim%ly))**2
    gm1 = sim%gamma - 1.0_dp

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dy
      do i = 1, sim%nx
        if (sim%mask(i, j) == 0) cycle
        x = (real(i, dp) - 0.5_dp) * sim%dx
        r2 = (x - cx)**2 + (y - cy)**2
        if (r2 < 9.0_dp * s2) then
          dp_add = 4.0_dp * max(0.2_dp, abs(real(strength, dp))) * exp(-r2 / s2)
          sim%en(i, j) = sim%en(i, j) + dp_add / gm1
        end if
      end do
    end do
    call refresh_euler_vis_cache(sim)
  end subroutine euler_stir

  !> Exact double-precision pairwise conservation & extrema diagnostics (zero heap churn).
  pure subroutine euler_diagnostics(sim, diag)
    type(euler_sim_t), intent(in) :: sim
    type(euler_diag_t), intent(out) :: diag
    integer :: i, j
    real(dp) :: area, r_c, u_c, v_c, p_c, c_s, mach, gm1
    real(dp) :: row_r(sim%nx), row_mx(sim%nx), row_my(sim%nx), row_en(sim%nx)
    real(dp) :: col_r(sim%ny), col_mx(sim%ny), col_my(sim%ny), col_en(sim%ny)

    area = sim%dx * sim%dy
    gm1 = sim%gamma - 1.0_dp

    diag%min_rho =  1.0e30_dp
    diag%max_rho = -1.0e30_dp
    diag%min_p   =  1.0e30_dp
    diag%max_p   = -1.0e30_dp
    diag%max_mach = 0.0_dp
    diag%floor_repairs = sim%floor_repairs

    do j = 1, sim%ny
      do i = 1, sim%nx
        if (sim%mask(i, j) == 0) then
          row_r(i) = 0.0_dp; row_mx(i) = 0.0_dp; row_my(i) = 0.0_dp; row_en(i) = 0.0_dp
        else
          r_c = sim%rho(i, j)
          u_c = sim%mx(i, j) / max(EULER_RHO_MIN, r_c)
          v_c = sim%my(i, j) / max(EULER_RHO_MIN, r_c)
          p_c = max(EULER_P_MIN, gm1 * (sim%en(i, j) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
          c_s = sqrt(sim%gamma * p_c / max(EULER_RHO_MIN, r_c))
          mach = sqrt(u_c * u_c + v_c * v_c) / max(1.0e-12_dp, c_s)
          if (r_c < diag%min_rho) diag%min_rho = r_c
          if (r_c > diag%max_rho) diag%max_rho = r_c
          if (p_c < diag%min_p)   diag%min_p   = p_c
          if (p_c > diag%max_p)   diag%max_p   = p_c
          if (mach > diag%max_mach) diag%max_mach = mach
          row_r(i)  = r_c
          row_mx(i) = sim%mx(i, j)
          row_my(i) = sim%my(i, j)
          row_en(i) = sim%en(i, j)
        end if
      end do
      col_r(j)  = pairwise_sum_dp(row_r,  1, sim%nx)
      col_mx(j) = pairwise_sum_dp(row_mx, 1, sim%nx)
      col_my(j) = pairwise_sum_dp(row_my, 1, sim%nx)
      col_en(j) = pairwise_sum_dp(row_en, 1, sim%nx)
    end do

    diag%mass   = pairwise_sum_dp(col_r,  1, sim%ny) * area
    diag%mom_x  = pairwise_sum_dp(col_mx, 1, sim%ny) * area
    diag%mom_y  = pairwise_sum_dp(col_my, 1, sim%ny) * area
    diag%energy = pairwise_sum_dp(col_en, 1, sim%ny) * area
  end subroutine euler_diagnostics

  !> Render 2D compressible flow into [0, 1] scalar (Schlieren, Density, Mach, or Pressure).
  !> Top row (out_f(:, 1)) corresponds to physical y = Ly (j = ny). Zero heap allocation.
  pure subroutine euler_display_field(sim, out_f)
    type(euler_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_f(sim%nx, sim%ny)
    integer :: i, j, im, ip, jm_c, jp_c, nx, ny
    real(dp) :: drdx, drdy, gmag, gmax, r_c, u_c, v_c, p_c, c_s, mach, gm1
    real(dp) :: vmin, vmax, span, val

    nx = sim%nx; ny = sim%ny
    gm1 = sim%gamma - 1.0_dp

    if (sim%view_mode == EULER_VIEW_SCHLIEREN) then
      gmax = 1.0e-12_dp
      do j = 1, ny
        do i = 1, nx
          if (sim%mask(i, j) == 0) cycle
          im = max(1, i - 1); ip = min(nx, i + 1)
          jm_c = max(1, j - 1); jp_c = min(ny, j + 1)
          if (sim%mask(im, j) == 0) im = i
          if (sim%mask(ip, j) == 0) ip = i
          if (sim%mask(i, jm_c) == 0) jm_c = j
          if (sim%mask(i, jp_c) == 0) jp_c = j
          drdx = (sim%rho(ip, j) - sim%rho(im, j)) / max(sim%dx, real(ip - im, dp) * sim%dx)
          drdy = (sim%rho(i, jp_c) - sim%rho(i, jm_c)) / max(sim%dy, real(jp_c - jm_c, dp) * sim%dy)
          gmag = sqrt(drdx * drdx + drdy * drdy)
          if (gmag > gmax) gmax = gmag
        end do
      end do
      do concurrent (j = 1:ny, i = 1:nx) &
           local(im, ip, jm_c, jp_c, drdx, drdy, gmag, val)
        if (sim%mask(i, j) == 0) then
          val = 0.06_dp
        else
          im = max(1, i - 1); ip = min(nx, i + 1)
          jm_c = max(1, j - 1); jp_c = min(ny, j + 1)
          if (sim%mask(im, j) == 0) im = i
          if (sim%mask(ip, j) == 0) ip = i
          if (sim%mask(i, jm_c) == 0) jm_c = j
          if (sim%mask(i, jp_c) == 0) jp_c = j
          drdx = (sim%rho(ip, j) - sim%rho(im, j)) / max(sim%dx, real(ip - im, dp) * sim%dx)
          drdy = (sim%rho(i, jp_c) - sim%rho(i, jm_c)) / max(sim%dy, real(jp_c - jm_c, dp) * sim%dy)
          gmag = sqrt(drdx * drdx + drdy * drdy)
          val = 1.0_dp - exp(-5.5_dp * gmag / gmax)
          val = max(0.0_dp, min(1.0_dp, 0.04_dp + 0.96_dp * (val**0.82_dp)))
        end if
        out_f(i, ny - j + 1) = real(val, sp)
      end do
    else
      vmin =  1.0e30_dp
      vmax = -1.0e30_dp
      do j = 1, ny
        do i = 1, nx
          if (sim%mask(i, j) == 0) cycle
          r_c = max(EULER_RHO_MIN, sim%rho(i, j))
          u_c = sim%mx(i, j) / r_c
          v_c = sim%my(i, j) / r_c
          p_c = max(EULER_P_MIN, gm1 * (sim%en(i, j) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
          if (sim%view_mode == EULER_VIEW_DENSITY) then
            val = r_c
          else if (sim%view_mode == EULER_VIEW_MACH) then
            c_s = sqrt(sim%gamma * p_c / r_c)
            mach = sqrt(u_c * u_c + v_c * v_c) / max(1.0e-12_dp, c_s)
            val = mach
          else
            val = log10(max(1.0e-4_dp, p_c))
          end if
          if (val < vmin) vmin = val
          if (val > vmax) vmax = val
        end do
      end do
      span = max(1.0e-6_dp, vmax - vmin)
      do concurrent (j = 1:ny, i = 1:nx) local(r_c, u_c, v_c, p_c, c_s, mach, val)
        if (sim%mask(i, j) == 0) then
          val = 0.05_dp
        else
          r_c = max(EULER_RHO_MIN, sim%rho(i, j))
          u_c = sim%mx(i, j) / r_c
          v_c = sim%my(i, j) / r_c
          p_c = max(EULER_P_MIN, gm1 * (sim%en(i, j) - 0.5_dp * r_c * (u_c * u_c + v_c * v_c)))
          if (sim%view_mode == EULER_VIEW_DENSITY) then
            val = r_c
          else if (sim%view_mode == EULER_VIEW_MACH) then
            c_s = sqrt(sim%gamma * p_c / r_c)
            mach = sqrt(u_c * u_c + v_c * v_c) / max(1.0e-12_dp, c_s)
            val = mach
          else
            val = log10(max(1.0e-4_dp, p_c))
          end if
          val = max(0.0_dp, min(1.0_dp, (val - vmin) / span))
        end if
        out_f(i, ny - j + 1) = real(val, sp)
      end do
    end if
  end subroutine euler_display_field

  !> Direct 24-bit RGB wind-tunnel optical Schlieren + Mach colorization renderer.
  !> Uses preallocated gradient/Mach/pressure caches for zero per-frame heap allocation.
  pure subroutine euler_render_rgb(sim, lut, disp_prof, rgb, w_px, h_px)
    type(euler_sim_t), intent(in) :: sim
    type(palette_lut_t), intent(in) :: lut
    integer, intent(in) :: disp_prof, w_px, h_px
    integer, intent(out) :: rgb(3, w_px, h_px)
    integer :: px, py, i, j, im, ip, jm, jp, i0, i1, j0, j1, idx, nx, ny
    real(dp) :: fx, fy, gx, gy, wx, wy, gmax, sch
    real(dp) :: mach
    real(dp) :: cr, cg, cb, m_norm, shade, scan_m, g_b, r_b, m_b, p_b
    real(dp) :: w00, w10, w01, w11, wsum
    real(dp) :: x_phys, y_phys, d_cyl, px_sz, cyl_aa, rim_w, nx_c, ny_c, nz_c, spec_c
    real(dp) :: cr_cyl, cg_cyl, cb_cyl
    logical :: is_edge, has_cyl

    nx = sim%nx; ny = sim%ny
    has_cyl = (sim%obs_rad > 1.0e-6_dp)
    px_sz = max(sim%lx / real(max(1, w_px), dp), sim%ly / real(max(1, h_px), dp))
    gmax = max(1.0e-12_dp, sim%vis_gmax)

    do concurrent (py = 1:h_px, px = 1:w_px) &
         local(fy, gy, j, j0, j1, wy, jm, jp, scan_m, fx, gx, i, i0, i1, wx, im, ip, &
               is_edge, shade, cr, cg, cb, w00, w10, w01, w11, wsum, g_b, r_b, m_b, p_b, &
               mach, sch, m_norm, idx, x_phys, y_phys, d_cyl, cyl_aa, nx_c, ny_c, nz_c, &
               spec_c, rim_w, cr_cyl, cg_cyl, cb_cyl)
      fy = 1.0_dp - (real(py, dp) - 0.5_dp) / real(max(1, h_px), dp)
      gy = max(1.0_dp, min(real(ny, dp), fy * real(ny, dp) + 0.5_dp))
      j = max(1, min(ny, nint(gy)))
      j0 = max(1, min(ny, int(gy))); j1 = min(ny, j0 + 1); wy = gy - real(j0, dp)
      jm = max(1, j - 1); jp = min(ny, j + 1)
      scan_m = 1.0_dp
      if (disp_prof == DISPLAY_CRT .and. mod(py, 2) == 0) scan_m = 0.85_dp
      if (disp_prof == DISPLAY_VECTOR) scan_m = 1.12_dp

      fx = (real(px, dp) - 0.5_dp) / real(max(1, w_px), dp)
      gx = max(1.0_dp, min(real(nx, dp), fx * real(nx, dp) + 0.5_dp))
      i = max(1, min(nx, nint(gx)))
      i0 = max(1, min(nx, int(gx))); i1 = min(nx, i0 + 1); wx = gx - real(i0, dp)
      im = max(1, i - 1); ip = min(nx, i + 1)

      if ((.not. has_cyl) .and. sim%mask(i, j) == 0) then
        ! Generic solid cell mask fallback.
        is_edge = (sim%mask(im, j) == 1 .or. sim%mask(ip, j) == 1 .or. &
                   sim%mask(i, jm) == 1 .or. sim%mask(i, jp) == 1)
        shade = 0.55_dp + 0.45_dp * max(0.0_dp, 1.0_dp - 1.6_dp * abs(fy - 0.54_dp))
        if (is_edge) then
          cr = 185.0_dp; cg = 205.0_dp; cb = 225.0_dp
        else
          cr = 38.0_dp * shade; cg = 44.0_dp * shade; cb = 54.0_dp * shade
        end if
      else
        ! Mask-aware bilinear interpolation across fluid neighbors (never bleeds solid cells).
        w00 = (1.0_dp - wx) * (1.0_dp - wy) * real(sim%mask(i0, j0), dp)
        w10 = wx            * (1.0_dp - wy) * real(sim%mask(i1, j0), dp)
        w01 = (1.0_dp - wx) * wy            * real(sim%mask(i0, j1), dp)
        w11 = wx            * wy            * real(sim%mask(i1, j1), dp)
        wsum = w00 + w10 + w01 + w11
        if (wsum > 1.0e-6_dp) then
          g_b = (w00*sim%vis_g(i0,j0) + w10*sim%vis_g(i1,j0) + w01*sim%vis_g(i0,j1) + w11*sim%vis_g(i1,j1)) / max(1.0e-6_dp, wsum)
          r_b = (w00*sim%rho(i0,j0)   + w10*sim%rho(i1,j0)   + w01*sim%rho(i0,j1)   + w11*sim%rho(i1,j1))   / max(1.0e-6_dp, wsum)
          m_b = (w00*sim%vis_m(i0,j0) + w10*sim%vis_m(i1,j0) + w01*sim%vis_m(i0,j1) + w11*sim%vis_m(i1,j1)) / max(1.0e-6_dp, wsum)
          p_b = (w00*sim%vis_p(i0,j0) + w10*sim%vis_p(i1,j0) + w01*sim%vis_p(i0,j1) + w11*sim%vis_p(i1,j1)) / max(1.0e-6_dp, wsum)
        else
          g_b = sim%vis_g(i, j); r_b = sim%rho(i, j); m_b = sim%vis_m(i, j); p_b = sim%vis_p(i, j)
        end if
        mach = m_b
        sch = (1.0_dp - exp(-5.8_dp * g_b / gmax))**0.78_dp
        m_norm = max(0.0_dp, min(1.0_dp, mach / 3.5_dp))

        if (sim%view_mode == EULER_VIEW_SCHLIEREN) then
          ! Deep slate-indigo supersonic Mach backdrop + incandescent amber/white Schlieren shocks.
          idx = max(1, min(255, nint(min(1.0_dp, 0.10_dp + 0.90_dp * sch) * 255.0_dp)))
          cr = 6.0_dp  + 22.0_dp * m_norm + 0.92_dp * sch * real(lut%rgb(1, idx), dp)
          cg = 10.0_dp + 28.0_dp * (1.0_dp - abs(m_norm - 0.35_dp)) + 0.92_dp * sch * real(lut%rgb(2, idx), dp)
          cb = 20.0_dp + 44.0_dp * (1.0_dp - 0.5_dp * m_norm) + 0.85_dp * sch * real(lut%rgb(3, idx), dp)
          if (sch > 0.72_dp) then
            cr = cr + 70.0_dp * (sch - 0.72_dp) / 0.28_dp
            cg = cg + 60.0_dp * (sch - 0.72_dp) / 0.28_dp
            cb = cb + 45.0_dp * (sch - 0.72_dp) / 0.28_dp
          end if
        else
          if (sim%view_mode == EULER_VIEW_MACH) then
            idx = max(1, min(255, nint(m_norm * 255.0_dp)))
          else if (sim%view_mode == EULER_VIEW_DENSITY) then
            idx = max(1, min(255, nint(max(0.0_dp, min(1.0_dp, (r_b - 0.1_dp) / 4.5_dp)) * 255.0_dp)))
          else
            idx = max(1, min(255, nint(max(0.0_dp, min(1.0_dp, (log10(max(1.0e-3_dp, p_b)) + 1.2_dp) / 2.6_dp)) * 255.0_dp)))
          end if
          cr = real(lut%rgb(1, idx), dp) * (0.78_dp + 0.32_dp * sch)
          cg = real(lut%rgb(2, idx), dp) * (0.78_dp + 0.32_dp * sch)
          cb = real(lut%rgb(3, idx), dp) * (0.78_dp + 0.32_dp * sch)
        end if
        if (disp_prof == DISPLAY_LCD) then
          cr = cr + 8.0_dp; cg = cg + 10.0_dp; cb = cb + 14.0_dp
        end if

        ! Sub-pixel anti-aliased brushed-titanium wind-tunnel cylinder model.
        if (has_cyl) then
          x_phys = fx * sim%lx
          y_phys = fy * sim%ly
          d_cyl = sqrt((x_phys - sim%obs_cx)**2 + (y_phys - sim%obs_cy)**2)
          cyl_aa = max(0.0_dp, min(1.0_dp, (sim%obs_rad - d_cyl) / (1.35_dp * px_sz) + 0.5_dp))
          if (cyl_aa > 0.0_dp) then
            nx_c = (x_phys - sim%obs_cx) / max(1.0e-6_dp, sim%obs_rad)
            ny_c = (y_phys - sim%obs_cy) / max(1.0e-6_dp, sim%obs_rad)
            nz_c = sqrt(max(0.0_dp, 1.0_dp - min(1.0_dp, nx_c * nx_c + ny_c * ny_c)))
            shade = 0.28_dp + 0.62_dp * max(0.0_dp, -0.50_dp * nx_c + 0.55_dp * ny_c + 0.67_dp * nz_c)
            spec_c = max(0.0_dp, -0.35_dp * nx_c + 0.45_dp * ny_c + 0.82_dp * nz_c)**14
            rim_w = exp(-((d_cyl - (sim%obs_rad - 1.1_dp * px_sz)) / (1.4_dp * px_sz))**2)
            cr_cyl = 34.0_dp * shade + 75.0_dp * spec_c + 150.0_dp * rim_w
            cg_cyl = 40.0_dp * shade + 82.0_dp * spec_c + 165.0_dp * rim_w
            cb_cyl = 52.0_dp * shade + 95.0_dp * spec_c + 185.0_dp * rim_w
            cr = (1.0_dp - cyl_aa) * cr + cyl_aa * cr_cyl
            cg = (1.0_dp - cyl_aa) * cg + cyl_aa * cg_cyl
            cb = (1.0_dp - cyl_aa) * cb + cyl_aa * cb_cyl
          end if
        end if
      end if

      rgb(1, px, py) = max(0, min(255, nint(cr * scan_m)))
      rgb(2, px, py) = max(0, min(255, nint(cg * scan_m)))
      rgb(3, px, py) = max(0, min(255, nint(cb * scan_m)))
    end do
  end subroutine euler_render_rgb

  !> Deterministic 32-bit raw IEEE bit checksum of conserved state (rho, mx, my, E).
  pure integer(i64) function euler_checksum(sim) result(crc)
    type(euler_sim_t), intent(in) :: sim
    integer(i64) :: c1, c2, c3, c4
    c1 = bit_checksum_dp(sim%rho)
    c2 = bit_checksum_dp(sim%mx)
    c3 = bit_checksum_dp(sim%my)
    c4 = bit_checksum_dp(sim%en)
    crc = iand(ieor(c1, ieor(ishft(c2, 1), ieor(ishft(c3, 2), ishft(c4, 3)))), 4294967295_i64)
  end function euler_checksum

  !> Odd multiple of 32 real32 floats (128 B cache line) >= nx for GPU/SIMD Euler bench SoA.
  pure integer function euler_bench_ldx(nx) result(ldx)
    integer, intent(in) :: nx
    ldx = ((max(1, nx) + 31) / 32) * 32
    if (mod(ldx / 32, 2) == 0) ldx = ldx + 32
  end function euler_bench_ldx

  !> Initialize smooth periodic 2D Shu (1998) isentropic vortex in flat real32 SoA u(ldx, 1:4, ny).
  pure subroutine euler_bench_init_sp(u, nx, ny, ldx, gam)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(in) :: gam
    real(sp), intent(out) :: u(ldx, 4, ny)
    integer :: i, j
    real(dp) :: x, y, dx_v, dy_v, r2, du, dv, dt_v, rho_v, p_v, u_v, v_v, inv_gm1, g_dp
    real(dp), parameter :: BETA_V = 5.0_dp

    g_dp = real(gam, dp)
    inv_gm1 = 1.0_dp / (g_dp - 1.0_dp)
    do concurrent (j = 1:ny, i = 1:ldx) local(x, y, dx_v, dy_v, r2, du, dv, dt_v, rho_v, p_v, u_v, v_v)
      if (i <= nx) then
        x = 10.0_dp * (real(i, dp) - 0.5_dp) / real(nx, dp)
        y = 10.0_dp * (real(j, dp) - 0.5_dp) / real(ny, dp)
        dx_v = x - 5.0_dp
        dy_v = y - 5.0_dp
        r2 = dx_v * dx_v + dy_v * dy_v
        du = -(BETA_V / (2.0_dp * PI_DP)) * exp(0.5_dp * (1.0_dp - r2)) * dy_v
        dv =  (BETA_V / (2.0_dp * PI_DP)) * exp(0.5_dp * (1.0_dp - r2)) * dx_v
        dt_v = -((g_dp - 1.0_dp) * BETA_V * BETA_V / (8.0_dp * g_dp * PI_DP * PI_DP)) * exp(1.0_dp - r2)
        rho_v = max(0.1_dp, (1.0_dp + dt_v)**inv_gm1)
        p_v   = rho_v**g_dp
        u_v   = 1.0_dp + du
        v_v   = 1.0_dp + dv
        u(i, 1, j) = real(rho_v, sp)
        u(i, 2, j) = real(rho_v * u_v, sp)
        u(i, 3, j) = real(rho_v * v_v, sp)
        u(i, 4, j) = real(p_v * inv_gm1 + 0.5_dp * rho_v * (u_v * u_v + v_v * v_v), sp)
      else
        u(i, 1, j) = 1.0_sp; u(i, 2, j) = 0.0_sp; u(i, 3, j) = 0.0_sp
        u(i, 4, j) = real(inv_gm1, sp)
      end if
    end do
  end subroutine euler_bench_init_sp

  pure real(sp) function minmod3_sp(a, b, c) result(m)
    real(sp), intent(in) :: a, b, c
    if (a > 0.0_sp .and. b > 0.0_sp .and. c > 0.0_sp) then
      m = min(a, min(b, c))
    else if (a < 0.0_sp .and. b < 0.0_sp .and. c < 0.0_sp) then
      m = max(a, max(b, c))
    else
      m = 0.0_sp
    end if
  end function minmod3_sp

  !> Single-precision Toro (1994) HLLC 1D Euler flux for flat-array GPU/CPU benchmark kernel.
  pure subroutine hllc_flux_sp(rL, unL, utL, pL, rR, unR, utR, pR, gam, f1, f2, f3, f4)
    real(sp), intent(in) :: rL, unL, utL, pL, rR, unR, utR, pR, gam
    real(sp), intent(out) :: f1, f2, f3, f4
    real(sp) :: inv_gm1, cL, cR, sL, sR, denom, denom_s, sM
    real(sp) :: rL_s, rR_s, pL_s, pR_s, dL, dR, sL_m, sR_m
    real(sp) :: eL, eR, fl1, fl2, fl3, fl4, fr1, fr2, fr3, fr4, coeff, e_s

    inv_gm1 = 1.0_sp / (gam - 1.0_sp)
    rL_s = max(1.0e-6_sp, rL); rR_s = max(1.0e-6_sp, rR)
    pL_s = max(1.0e-6_sp, pL); pR_s = max(1.0e-6_sp, pR)
    cL = sqrt(gam * pL_s / rL_s)
    cR = sqrt(gam * pR_s / rR_s)
    sL = min(unL - cL, unR - cR)
    sR = max(unL + cL, unR + cR)

    eL  = pL_s * inv_gm1 + 0.5_sp * rL_s * (unL * unL + utL * utL)
    fl1 = rL_s * unL
    fl2 = rL_s * unL * unL + pL_s
    fl3 = rL_s * unL * utL
    fl4 = (eL + pL_s) * unL
    if (sL >= 0.0_sp) then
      f1 = fl1; f2 = fl2; f3 = fl3; f4 = fl4; return
    end if

    eR  = pR_s * inv_gm1 + 0.5_sp * rR_s * (unR * unR + utR * utR)
    fr1 = rR_s * unR
    fr2 = rR_s * unR * unR + pR_s
    fr3 = rR_s * unR * utR
    fr4 = (eR + pR_s) * unR
    if (sR <= 0.0_sp) then
      f1 = fr1; f2 = fr2; f3 = fr3; f4 = fr4; return
    end if

    dL = min(-1.0e-6_sp, sL - unL)
    dR = max(1.0e-6_sp, sR - unR)
    denom = rL_s * dL - rR_s * dR
    denom_s = sign(max(1.0e-12_sp, abs(denom)), denom)
    if (abs(denom) > 1.0e-12_sp) then
      sM = (pR_s - pL_s + rL_s * unL * dL - rR_s * unR * dR) / denom_s
    else
      sM = 0.5_sp * (unL + unR)
    end if

    if (sM >= 0.0_sp) then
      sL_m = sign(max(1.0e-12_sp, abs(sL - sM)), sL - sM)
      coeff = rL_s * dL / sL_m
      e_s = eL / rL_s + (sM - unL) * (sM + pL_s / (rL_s * dL))
      f1 = fl1 + sL * (coeff - rL_s)
      f2 = fl2 + sL * (coeff * sM - rL_s * unL)
      f3 = fl3 + sL * (coeff * utL - rL_s * utL)
      f4 = fl4 + sL * (coeff * e_s - eL)
    else
      sR_m = sign(max(1.0e-12_sp, abs(sR - sM)), sR - sM)
      coeff = rR_s * dR / sR_m
      e_s = eR / rR_s + (sM - unR) * (sM + pR_s / (rR_s * dR))
      f1 = fr1 + sR * (coeff - rR_s)
      f2 = fr2 + sR * (coeff * sM - rR_s * unR)
      f3 = fr3 + sR * (coeff * utR - rR_s * utR)
      f4 = fr4 + sR * (coeff * e_s - eR)
    end if
  end subroutine hllc_flux_sp

  pure subroutine euler_bench_cell_stage_sp(u_cur, w, sx, sy, u_out, nx, ny, ldx, &
       i, j, gam, dt_dx, stage2)
    integer, intent(in) :: nx, ny, ldx
    integer, value, intent(in) :: i, j
    real(sp), intent(in) :: u_cur(ldx, 4, ny)
    real(sp), intent(in) :: w(ldx, 4, ny), sx(ldx, 4, ny), sy(ldx, 4, ny)
    real(sp), intent(inout) :: u_out(ldx, 4, ny)
    real(sp), intent(in) :: gam, dt_dx
    logical, intent(in) :: stage2
    integer :: im, ip, jm, jp
    real(sp) :: rL, uL, vL, pL, rR, uR, vR, pR
    real(sp) :: fl1, fl2, fl3, fl4, fr1, fr2, fr3, fr4
    real(sp) :: gb1, gb2, gb3, gb4, gt1, gt2, gt3, gt4
    real(sp) :: d1, d2, d3, d4
    real(sp), parameter :: RMIN = 1.0e-6_sp, PMIN = 1.0e-6_sp

    ! Explicit periodic bounds also preserve interior updates on NVFortran GPU builds.
    im = i - 1; ip = i + 1
    if (i == 1) im = nx
    if (i == nx) ip = 1
    jm = j - 1; jp = j + 1
    if (j == 1) jm = ny
    if (j == ny) jp = 1

    ! Left X face (im | i).
    rL = w(im, 1, j) + 0.5_sp * sx(im, 1, j); uL = w(im, 2, j) + 0.5_sp * sx(im, 2, j)
    vL = w(im, 3, j) + 0.5_sp * sx(im, 3, j); pL = w(im, 4, j) + 0.5_sp * sx(im, 4, j)
    if (rL <= RMIN .or. pL <= PMIN) then
      rL = w(im, 1, j); uL = w(im, 2, j); vL = w(im, 3, j); pL = w(im, 4, j)
    end if
    rR = w(i, 1, j) - 0.5_sp * sx(i, 1, j); uR = w(i, 2, j) - 0.5_sp * sx(i, 2, j)
    vR = w(i, 3, j) - 0.5_sp * sx(i, 3, j); pR = w(i, 4, j) - 0.5_sp * sx(i, 4, j)
    if (rR <= RMIN .or. pR <= PMIN) then
      rR = w(i, 1, j); uR = w(i, 2, j); vR = w(i, 3, j); pR = w(i, 4, j)
    end if
    call hllc_flux_sp(rL, uL, vL, pL, rR, uR, vR, pR, gam, fl1, fl2, fl3, fl4)

    ! Right X face (i | ip).
    rL = w(i, 1, j) + 0.5_sp * sx(i, 1, j); uL = w(i, 2, j) + 0.5_sp * sx(i, 2, j)
    vL = w(i, 3, j) + 0.5_sp * sx(i, 3, j); pL = w(i, 4, j) + 0.5_sp * sx(i, 4, j)
    if (rL <= RMIN .or. pL <= PMIN) then
      rL = w(i, 1, j); uL = w(i, 2, j); vL = w(i, 3, j); pL = w(i, 4, j)
    end if
    rR = w(ip, 1, j) - 0.5_sp * sx(ip, 1, j); uR = w(ip, 2, j) - 0.5_sp * sx(ip, 2, j)
    vR = w(ip, 3, j) - 0.5_sp * sx(ip, 3, j); pR = w(ip, 4, j) - 0.5_sp * sx(ip, 4, j)
    if (rR <= RMIN .or. pR <= PMIN) then
      rR = w(ip, 1, j); uR = w(ip, 2, j); vR = w(ip, 3, j); pR = w(ip, 4, j)
    end if
    call hllc_flux_sp(rL, uL, vL, pL, rR, uR, vR, pR, gam, fr1, fr2, fr3, fr4)

    ! Bottom Y face (jm | j).
    rL = w(i, 1, jm) + 0.5_sp * sy(i, 1, jm); uL = w(i, 2, jm) + 0.5_sp * sy(i, 2, jm)
    vL = w(i, 3, jm) + 0.5_sp * sy(i, 3, jm); pL = w(i, 4, jm) + 0.5_sp * sy(i, 4, jm)
    if (rL <= RMIN .or. pL <= PMIN) then
      rL = w(i, 1, jm); uL = w(i, 2, jm); vL = w(i, 3, jm); pL = w(i, 4, jm)
    end if
    rR = w(i, 1, j) - 0.5_sp * sy(i, 1, j); uR = w(i, 2, j) - 0.5_sp * sy(i, 2, j)
    vR = w(i, 3, j) - 0.5_sp * sy(i, 3, j); pR = w(i, 4, j) - 0.5_sp * sy(i, 4, j)
    if (rR <= RMIN .or. pR <= PMIN) then
      rR = w(i, 1, j); uR = w(i, 2, j); vR = w(i, 3, j); pR = w(i, 4, j)
    end if
    call hllc_flux_sp(rL, vL, uL, pL, rR, vR, uR, pR, gam, gb1, gb3, gb2, gb4)

    ! Top Y face (j | jp).
    rL = w(i, 1, j) + 0.5_sp * sy(i, 1, j); uL = w(i, 2, j) + 0.5_sp * sy(i, 2, j)
    vL = w(i, 3, j) + 0.5_sp * sy(i, 3, j); pL = w(i, 4, j) + 0.5_sp * sy(i, 4, j)
    if (rL <= RMIN .or. pL <= PMIN) then
      rL = w(i, 1, j); uL = w(i, 2, j); vL = w(i, 3, j); pL = w(i, 4, j)
    end if
    rR = w(i, 1, jp) - 0.5_sp * sy(i, 1, jp); uR = w(i, 2, jp) - 0.5_sp * sy(i, 2, jp)
    vR = w(i, 3, jp) - 0.5_sp * sy(i, 3, jp); pR = w(i, 4, jp) - 0.5_sp * sy(i, 4, jp)
    if (rR <= RMIN .or. pR <= PMIN) then
      rR = w(i, 1, jp); uR = w(i, 2, jp); vR = w(i, 3, jp); pR = w(i, 4, jp)
    end if
    call hllc_flux_sp(rL, vL, uL, pL, rR, vR, uR, pR, gam, gt1, gt3, gt2, gt4)

    d1 = dt_dx * ((fl1 - fr1) + (gb1 - gt1))
    d2 = dt_dx * ((fl2 - fr2) + (gb2 - gt2))
    d3 = dt_dx * ((fl3 - fr3) + (gb3 - gt3))
    d4 = dt_dx * ((fl4 - fr4) + (gb4 - gt4))

    call apply_euler_stage(u_cur, u_out, nx, ny, ldx, i, j, gam, stage2, d1, d2, d3, d4)
  end subroutine euler_bench_cell_stage_sp

  ! Both benchmark variants use this exact SSP-RK2 and positivity update.
  pure subroutine apply_euler_stage(u_cur, u_out, nx, ny, ldx, i, j, gam, stage2, d1, d2, d3, d4)
    integer, intent(in) :: nx, ny, ldx, i, j
    real(sp), intent(in) :: u_cur(ldx, 4, ny), gam, d1, d2, d3, d4
    real(sp), intent(inout) :: u_out(ldx, 4, ny)
    logical, intent(in) :: stage2
    real(sp) :: rc, uc, vc, pc, ke, emin, inv_gm1
    real(sp), parameter :: RMIN = 1.0e-6_sp, PMIN = 1.0e-6_sp

    if (stage2) then
      rc = 0.5_sp * (u_out(i, 1, j) + u_cur(i, 1, j) + d1)
      uc = 0.5_sp * (u_out(i, 2, j) + u_cur(i, 2, j) + d2)
      vc = 0.5_sp * (u_out(i, 3, j) + u_cur(i, 3, j) + d3)
      pc = 0.5_sp * (u_out(i, 4, j) + u_cur(i, 4, j) + d4)
    else
      rc = u_cur(i, 1, j) + d1
      uc = u_cur(i, 2, j) + d2
      vc = u_cur(i, 3, j) + d3
      pc = u_cur(i, 4, j) + d4
    end if
    if (rc < RMIN) rc = RMIN
    inv_gm1 = 1.0_sp / (gam - 1.0_sp)
    ke = 0.5_sp * (uc * uc + vc * vc) / rc
    emin = PMIN * inv_gm1
    if (pc - ke < emin) pc = ke + emin
    u_out(i, 1, j) = rc; u_out(i, 2, j) = uc; u_out(i, 3, j) = vc; u_out(i, 4, j) = pc
  end subroutine apply_euler_stage

  ! Store one HLLC solve per periodic face. Only the second pass updates
  ! cells, in the same directional order as the cell-based reference.
  pure subroutine euler_face_stage(u_cur, w, sx, sy, u_out, flux, nx, ny, ldx, gam, dt_dx, stage2)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(in) :: u_cur(ldx, 4, ny), w(ldx, 4, ny), gam, dt_dx
    real(sp), intent(in) :: sx(ldx, 4, ny), sy(ldx, 4, ny)
    real(sp), intent(inout) :: u_out(ldx, 4, ny)
    real(sp), intent(out) :: flux(ldx, 4, ny, 2)
    logical, intent(in) :: stage2
    integer :: i, j, m, im, ip, jm, jp
    real(sp) :: left(4), right(4), delta(4)
    real(sp), parameter :: rmin = 1.0e-6_sp, pmin = 1.0e-6_sp

    do concurrent (j = 1:ny, i = 1:nx) local(ip,jp,m,left,right)
      ! Positive X face. Use the same first-order fallback as the cell kernel.
      ip = merge(1, i+1, i == nx)
      do m = 1, 4
        left(m)  = w(i,m,j) + 0.5_sp*sx(i,m,j)
        right(m) = w(ip,m,j) - 0.5_sp*sx(ip,m,j)
      end do
      if (left(1) <= rmin .or. left(4) <= pmin) left = w(i,:,j)
      if (right(1) <= rmin .or. right(4) <= pmin) right = w(ip,:,j)
      call hllc_flux_sp(left(1),left(2),left(3),left(4), &
           right(1),right(2),right(3),right(4),gam, &
           flux(i,1,j,1),flux(i,2,j,1),flux(i,3,j,1),flux(i,4,j,1))
      ! Positive Y face. Use the same first-order fallback as the cell kernel.
      jp = merge(1, j+1, j == ny)
      do m = 1, 4
        left(m)  = w(i,m,j) + 0.5_sp*sy(i,m,j)
        right(m) = w(i,m,jp) - 0.5_sp*sy(i,m,jp)
      end do
      if (left(1) <= rmin .or. left(4) <= pmin) left = w(i,:,j)
      if (right(1) <= rmin .or. right(4) <= pmin) right = w(i,:,jp)
      call hllc_flux_sp(left(1),left(3),left(2),left(4), &
           right(1),right(3),right(2),right(4),gam, &
           flux(i,1,j,2),flux(i,3,j,2),flux(i,2,j,2),flux(i,4,j,2))
    end do
    do concurrent (j = 1:ny, i = 1:nx) local(im,jm,m,delta)
      im = merge(nx, i-1, i == 1)
      jm = merge(ny, j-1, j == 1)
      do m = 1, 4
        delta(m) = dt_dx * ((flux(im,m,j,1) - flux(i,m,j,1)) + &
             (flux(i,m,jm,2) - flux(i,m,j,2)))
      end do
      call apply_euler_stage(u_cur, u_out, nx, ny, ldx, i, j, gam, stage2, &
           delta(1), delta(2), delta(3), delta(4))
    end do
  end subroutine euler_face_stage

  !> Wave 44 Flat-Array GPU-Offloadable SSP-RK2 MUSCL-HLLC 2D Compressible Euler benchmark step.
  !> Zero derived-type accesses inside do concurrent -> native AMD ROCm / NVIDIA GPU offload.
  !> Modeled DRAM traffic: 336 B/cell per full SSP-RK2 step (real32).
  pure subroutine euler_bench_step_sp(u, u1, w, sx, sy, nx, ny, ldx, gam, dt_dx, use_dc, flux)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(inout) :: u(ldx, 4, ny)
    real(sp), intent(inout) :: u1(ldx, 4, ny), w(ldx, 4, ny), sx(ldx, 4, ny), sy(ldx, 4, ny)
    real(sp), intent(in) :: gam, dt_dx
    logical, intent(in) :: use_dc
    ! A caller-owned flux workspace selects the shared-face DC variant.
    ! The explicit reference (use_dc=false) always uses the cell kernel.
    real(sp), intent(inout), optional :: flux(ldx, 4, ny, 2)
    integer :: i, j, k, im, ip, jm, jp, stg
    real(sp) :: gm1, rc, uc, vc, pc
    real(sp), parameter :: TH = 1.3_sp, RMIN = 1.0e-6_sp, PMIN = 1.0e-6_sp

    gm1 = gam - 1.0_sp
    do stg = 1, 2
      if (use_dc) then
        if (stg == 1) then
          do concurrent (j = 1:ny, i = 1:nx) local(rc, uc, vc, pc)
            rc = max(RMIN, u(i, 1, j))
            uc = u(i, 2, j) / rc; vc = u(i, 3, j) / rc
            pc = max(PMIN, gm1 * (u(i, 4, j) - 0.5_sp * rc * (uc * uc + vc * vc)))
            w(i, 1, j) = rc; w(i, 2, j) = uc; w(i, 3, j) = vc; w(i, 4, j) = pc
          end do
        else
          do concurrent (j = 1:ny, i = 1:nx) local(rc, uc, vc, pc)
            rc = max(RMIN, u1(i, 1, j))
            uc = u1(i, 2, j) / rc; vc = u1(i, 3, j) / rc
            pc = max(PMIN, gm1 * (u1(i, 4, j) - 0.5_sp * rc * (uc * uc + vc * vc)))
            w(i, 1, j) = rc; w(i, 2, j) = uc; w(i, 3, j) = vc; w(i, 4, j) = pc
          end do
        end if
        do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, k)
          im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
          jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
          do k = 1, 4
            sx(i, k, j) = minmod3_sp(TH * (w(i, k, j) - w(im, k, j)), &
                                     0.5_sp * (w(ip, k, j) - w(im, k, j)), &
                                     TH * (w(ip, k, j) - w(i, k, j)))
            sy(i, k, j) = minmod3_sp(TH * (w(i, k, j) - w(i, k, jm)), &
                                     0.5_sp * (w(i, k, jp) - w(i, k, jm)), &
                                     TH * (w(i, k, jp) - w(i, k, j)))
          end do
        end do
        if (present(flux)) then
          if (stg == 1) then
            call euler_face_stage(u, w, sx, sy, u1, flux, nx, ny, ldx, gam, dt_dx, .false.)
          else
            call euler_face_stage(u1, w, sx, sy, u, flux, nx, ny, ldx, gam, dt_dx, .true.)
          end if
        else if (stg == 1) then
          do concurrent (j = 1:ny, i = 1:nx)
            call euler_bench_cell_stage_sp(u, w, sx, sy, u1, nx, ny, ldx, i, j, gam, dt_dx, .false.)
          end do
        else
          do concurrent (j = 1:ny, i = 1:nx)
            call euler_bench_cell_stage_sp(u1, w, sx, sy, u, nx, ny, ldx, i, j, gam, dt_dx, .true.)
          end do
        end if
      else
        do j = 1, ny
          do i = 1, nx
            if (stg == 1) then
              rc = max(RMIN, u(i, 1, j))
              uc = u(i, 2, j) / rc; vc = u(i, 3, j) / rc
              pc = max(PMIN, gm1 * (u(i, 4, j) - 0.5_sp * rc * (uc * uc + vc * vc)))
            else
              rc = max(RMIN, u1(i, 1, j))
              uc = u1(i, 2, j) / rc; vc = u1(i, 3, j) / rc
              pc = max(PMIN, gm1 * (u1(i, 4, j) - 0.5_sp * rc * (uc * uc + vc * vc)))
            end if
            w(i, 1, j) = rc; w(i, 2, j) = uc; w(i, 3, j) = vc; w(i, 4, j) = pc
          end do
        end do
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
          do i = 1, nx
            im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
            do k = 1, 4
              sx(i, k, j) = minmod3_sp(TH * (w(i, k, j) - w(im, k, j)), &
                                       0.5_sp * (w(ip, k, j) - w(im, k, j)), &
                                       TH * (w(ip, k, j) - w(i, k, j)))
              sy(i, k, j) = minmod3_sp(TH * (w(i, k, j) - w(i, k, jm)), &
                                       0.5_sp * (w(i, k, jp) - w(i, k, jm)), &
                                       TH * (w(i, k, jp) - w(i, k, j)))
            end do
          end do
        end do
        do j = 1, ny
          do i = 1, nx
            if (stg == 1) then
              call euler_bench_cell_stage_sp(u, w, sx, sy, u1, nx, ny, ldx, i, j, gam, dt_dx, .false.)
            else
              call euler_bench_cell_stage_sp(u1, w, sx, sy, u, nx, ny, ldx, i, j, gam, dt_dx, .true.)
            end if
          end do
        end do
      end if
    end do
  end subroutine euler_bench_step_sp

  !> Wave 66 (issue #119): Pencil-batched, branch-free 2D Euler HLLC stage.
  pure subroutine euler_pencil_stage_sp(u_cur, w, sx, sy, u_out, du, nx, ny, ldx, gam, dt_dx, stage2, use_dc)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(in) :: u_cur(ldx, 4, ny), w(ldx, 4, ny), sx(ldx, 4, ny), sy(ldx, 4, ny)
    real(sp), intent(inout) :: u_out(ldx, 4, ny)
    real(sp), intent(out) :: du(ldx, 4, ny)
    real(sp), intent(in) :: gam, dt_dx
    logical, intent(in) :: stage2, use_dc

    real(sp), parameter :: RMIN = 1.0e-6_sp, PMIN = 1.0e-6_sp
    real(sp) :: inv_gm1, emin
    real(sp) :: rL(nx), uL(nx), vL(nx), pL(nx), rR(nx), uR(nx), vR(nx), pR(nx)
    real(sp) :: f1(nx), f2(nx), f3(nx), f4(nx), p1(nx), p2(nx), p3(nx), p4(nx)
    real(sp) :: rl_r, ul_r, vl_r, pl_r, rr_r, ur_r, vr_r, pr_r
    real(sp) :: okL, bL, okR, bR, rLs, rRs, pLs, pRs, cL, cR, sL, sR
    real(sp) :: dL, dR, denom, denom_s, w_den, sM
    real(sp) :: wtL, wtR, wtM, wL_s, wR_s
    real(sp) :: rK, uK, vK, pK, dK, sK, sK_raw, eK, fk1, fk2, fk3, fk4, sK_m, cSK, eSK
    real(sp) :: dd1, dd2, dd3, dd4, rc, uc, vc, ec, ke
    integer :: i, j, jl, jp

    inv_gm1 = 1.0_sp / (gam - 1.0_sp)
    emin = PMIN * inv_gm1

    ! Pass 1: X-faces along unit-stride i.
    do j = 1, ny
      do i = 1, nx - 1
        rl_r = w(i, 1, j) + 0.5_sp * sx(i, 1, j); ul_r = w(i, 2, j) + 0.5_sp * sx(i, 2, j)
        vl_r = w(i, 3, j) + 0.5_sp * sx(i, 3, j); pl_r = w(i, 4, j) + 0.5_sp * sx(i, 4, j)
        okL = (0.5_sp - sign(0.5_sp, RMIN - rl_r + 0.0_sp)) * &
              (0.5_sp - sign(0.5_sp, PMIN - pl_r + 0.0_sp))
        bL = 1.0_sp - okL
        rL(i) = okL * rl_r + bL * w(i, 1, j); uL(i) = okL * ul_r + bL * w(i, 2, j)
        vL(i) = okL * vl_r + bL * w(i, 3, j); pL(i) = okL * pl_r + bL * w(i, 4, j)

        rr_r = w(i + 1, 1, j) - 0.5_sp * sx(i + 1, 1, j); ur_r = w(i + 1, 2, j) - 0.5_sp * sx(i + 1, 2, j)
        vr_r = w(i + 1, 3, j) - 0.5_sp * sx(i + 1, 3, j); pr_r = w(i + 1, 4, j) - 0.5_sp * sx(i + 1, 4, j)
        okR = (0.5_sp - sign(0.5_sp, RMIN - rr_r + 0.0_sp)) * &
              (0.5_sp - sign(0.5_sp, PMIN - pr_r + 0.0_sp))
        bR = 1.0_sp - okR
        rR(i) = okR * rr_r + bR * w(i + 1, 1, j); uR(i) = okR * ur_r + bR * w(i + 1, 2, j)
        vR(i) = okR * vr_r + bR * w(i + 1, 3, j); pR(i) = okR * pr_r + bR * w(i + 1, 4, j)
      end do
      rl_r = w(nx, 1, j) + 0.5_sp * sx(nx, 1, j); ul_r = w(nx, 2, j) + 0.5_sp * sx(nx, 2, j)
      vl_r = w(nx, 3, j) + 0.5_sp * sx(nx, 3, j); pl_r = w(nx, 4, j) + 0.5_sp * sx(nx, 4, j)
      okL = (0.5_sp - sign(0.5_sp, RMIN - rl_r + 0.0_sp)) * (0.5_sp - sign(0.5_sp, PMIN - pl_r + 0.0_sp))
      bL = 1.0_sp - okL
      rL(nx) = okL * rl_r + bL * w(nx, 1, j); uL(nx) = okL * ul_r + bL * w(nx, 2, j)
      vL(nx) = okL * vl_r + bL * w(nx, 3, j); pL(nx) = okL * pl_r + bL * w(nx, 4, j)
      rr_r = w(1, 1, j) - 0.5_sp * sx(1, 1, j); ur_r = w(1, 2, j) - 0.5_sp * sx(1, 2, j)
      vr_r = w(1, 3, j) - 0.5_sp * sx(1, 3, j); pr_r = w(1, 4, j) - 0.5_sp * sx(1, 4, j)
      okR = (0.5_sp - sign(0.5_sp, RMIN - rr_r + 0.0_sp)) * (0.5_sp - sign(0.5_sp, PMIN - pr_r + 0.0_sp))
      bR = 1.0_sp - okR
      rR(nx) = okR * rr_r + bR * w(1, 1, j); uR(nx) = okR * ur_r + bR * w(1, 2, j)
      vR(nx) = okR * vr_r + bR * w(1, 3, j); pR(nx) = okR * pr_r + bR * w(1, 4, j)

      if (use_dc) then
        do concurrent (i = 1:nx) local(rLs,rRs,pLs,pRs,cL,cR,sL,sR,dL,dR,denom,denom_s,w_den,sM, &
             wtL,wtR,wtM,wL_s,wR_s,rK,uK,vK,pK,dK,sK,sK_raw,eK,fk1,fk2,fk3,fk4,sK_m,cSK,eSK)
          rLs = max(RMIN, rL(i)); rRs = max(RMIN, rR(i))
          pLs = max(PMIN, pL(i)); pRs = max(PMIN, pR(i))
          cL = sqrt(gam * pLs / rLs); cR = sqrt(gam * pRs / rRs)
          sL = min(uL(i) - cL, uR(i) - cR); sR = max(uL(i) + cL, uR(i) + cR)
          dL = min(-RMIN, sL - uL(i)); dR = max(RMIN, sR - uR(i))
          denom = rLs * dL - rRs * dR
          denom_s = sign(max(1.0e-12_sp, abs(denom)), denom)
          w_den = 0.5_sp - sign(0.5_sp, 1.0e-12_sp - abs(denom) + 0.0_sp)
          sM = w_den * ((pRs - pLs + rLs * uL(i) * dL - rRs * uR(i) * dR) / denom_s) + &
               (1.0_sp - w_den) * (0.5_sp * (uL(i) + uR(i)))
          wtL = 0.5_sp + sign(0.5_sp, sL + 0.0_sp)
          wtR = (1.0_sp - wtL) * (0.5_sp + sign(0.5_sp, -sR + 0.0_sp))
          wtM = 0.5_sp + sign(0.5_sp, sM + 0.0_sp)
          wL_s = wtL + (1.0_sp - wtL - wtR) * wtM; wR_s = 1.0_sp - wL_s
          rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL(i) + wR_s * uR(i)
          vK = wL_s * vL(i) + wR_s * vR(i); pK = wL_s * pLs + wR_s * pRs
          dK = wL_s * dL + wR_s * dR; sK_raw = wL_s * sL + wR_s * sR
          sK = wL_s * min(0.0_sp, sL) + wR_s * max(0.0_sp, sR)
          eK = pK * inv_gm1 + 0.5_sp * rK * (uK * uK + vK * vK)
          fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = (eK + pK) * uK
          sK_m = sign(max(1.0e-12_sp, abs(sK_raw - sM)), sK_raw - sM)
          cSK = rK * dK / sK_m
          eSK = eK / rK + (sM - uK) * (sM + pK / (rK * dK))
          f1(i) = fk1 + sK * (cSK - rK)
          f2(i) = fk2 + sK * (cSK * sM - rK * uK)
          f3(i) = fk3 + sK * (cSK * vK - rK * vK)
          f4(i) = fk4 + sK * (cSK * eSK - eK)
        end do
      else
        do i = 1, nx
          rLs = max(RMIN, rL(i)); rRs = max(RMIN, rR(i))
          pLs = max(PMIN, pL(i)); pRs = max(PMIN, pR(i))
          cL = sqrt(gam * pLs / rLs); cR = sqrt(gam * pRs / rRs)
          sL = min(uL(i) - cL, uR(i) - cR); sR = max(uL(i) + cL, uR(i) + cR)
          dL = min(-RMIN, sL - uL(i)); dR = max(RMIN, sR - uR(i))
          denom = rLs * dL - rRs * dR
          denom_s = sign(max(1.0e-12_sp, abs(denom)), denom)
          w_den = 0.5_sp - sign(0.5_sp, 1.0e-12_sp - abs(denom) + 0.0_sp)
          sM = w_den * ((pRs - pLs + rLs * uL(i) * dL - rRs * uR(i) * dR) / denom_s) + &
               (1.0_sp - w_den) * (0.5_sp * (uL(i) + uR(i)))
          wtL = 0.5_sp + sign(0.5_sp, sL + 0.0_sp)
          wtR = (1.0_sp - wtL) * (0.5_sp + sign(0.5_sp, -sR + 0.0_sp))
          wtM = 0.5_sp + sign(0.5_sp, sM + 0.0_sp)
          wL_s = wtL + (1.0_sp - wtL - wtR) * wtM; wR_s = 1.0_sp - wL_s
          rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL(i) + wR_s * uR(i)
          vK = wL_s * vL(i) + wR_s * vR(i); pK = wL_s * pLs + wR_s * pRs
          dK = wL_s * dL + wR_s * dR; sK_raw = wL_s * sL + wR_s * sR
          sK = wL_s * min(0.0_sp, sL) + wR_s * max(0.0_sp, sR)
          eK = pK * inv_gm1 + 0.5_sp * rK * (uK * uK + vK * vK)
          fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = (eK + pK) * uK
          sK_m = sign(max(1.0e-12_sp, abs(sK_raw - sM)), sK_raw - sM)
          cSK = rK * dK / sK_m
          eSK = eK / rK + (sM - uK) * (sM + pK / (rK * dK))
          f1(i) = fk1 + sK * (cSK - rK)
          f2(i) = fk2 + sK * (cSK * sM - rK * uK)
          f3(i) = fk3 + sK * (cSK * vK - rK * vK)
          f4(i) = fk4 + sK * (cSK * eSK - eK)
        end do
      end if
      du(1, 1, j) = f1(nx) - f1(1); du(1, 2, j) = f2(nx) - f2(1)
      du(1, 3, j) = f3(nx) - f3(1); du(1, 4, j) = f4(nx) - f4(1)
      do i = 2, nx
        du(i, 1, j) = f1(i - 1) - f1(i); du(i, 2, j) = f2(i - 1) - f2(i)
        du(i, 3, j) = f3(i - 1) - f3(i); du(i, 4, j) = f4(i - 1) - f4(i)
      end do
    end do

    ! Pass 2: Y-faces along unit-stride i + fused SSP-RK2 update.
    do j = 0, ny
      jl = merge(ny, j, j == 0)
      jp = merge(1, j + 1, j == 0 .or. j == ny)
      do i = 1, nx
        rl_r = w(i, 1, jl) + 0.5_sp * sy(i, 1, jl); ul_r = w(i, 3, jl) + 0.5_sp * sy(i, 3, jl)
        vl_r = w(i, 2, jl) + 0.5_sp * sy(i, 2, jl); pl_r = w(i, 4, jl) + 0.5_sp * sy(i, 4, jl)
        okL = (0.5_sp - sign(0.5_sp, RMIN - rl_r + 0.0_sp)) * &
              (0.5_sp - sign(0.5_sp, PMIN - pl_r + 0.0_sp))
        bL = 1.0_sp - okL
        rL(i) = okL * rl_r + bL * w(i, 1, jl); uL(i) = okL * ul_r + bL * w(i, 3, jl)
        vL(i) = okL * vl_r + bL * w(i, 2, jl); pL(i) = okL * pl_r + bL * w(i, 4, jl)

        rr_r = w(i, 1, jp) - 0.5_sp * sy(i, 1, jp); ur_r = w(i, 3, jp) - 0.5_sp * sy(i, 3, jp)
        vr_r = w(i, 2, jp) - 0.5_sp * sy(i, 2, jp); pr_r = w(i, 4, jp) - 0.5_sp * sy(i, 4, jp)
        okR = (0.5_sp - sign(0.5_sp, RMIN - rr_r + 0.0_sp)) * &
              (0.5_sp - sign(0.5_sp, PMIN - pr_r + 0.0_sp))
        bR = 1.0_sp - okR
        rR(i) = okR * rr_r + bR * w(i, 1, jp); uR(i) = okR * ur_r + bR * w(i, 3, jp)
        vR(i) = okR * vr_r + bR * w(i, 2, jp); pR(i) = okR * pr_r + bR * w(i, 4, jp)
      end do
      if (use_dc) then
        do concurrent (i = 1:nx) local(rLs,rRs,pLs,pRs,cL,cR,sL,sR,dL,dR,denom,denom_s,w_den,sM, &
             wtL,wtR,wtM,wL_s,wR_s,rK,uK,vK,pK,dK,sK,sK_raw,eK,fk1,fk2,fk3,fk4,sK_m,cSK,eSK)
          rLs = max(RMIN, rL(i)); rRs = max(RMIN, rR(i))
          pLs = max(PMIN, pL(i)); pRs = max(PMIN, pR(i))
          cL = sqrt(gam * pLs / rLs); cR = sqrt(gam * pRs / rRs)
          sL = min(uL(i) - cL, uR(i) - cR); sR = max(uL(i) + cL, uR(i) + cR)
          dL = min(-RMIN, sL - uL(i)); dR = max(RMIN, sR - uR(i))
          denom = rLs * dL - rRs * dR
          denom_s = sign(max(1.0e-12_sp, abs(denom)), denom)
          w_den = 0.5_sp - sign(0.5_sp, 1.0e-12_sp - abs(denom) + 0.0_sp)
          sM = w_den * ((pRs - pLs + rLs * uL(i) * dL - rRs * uR(i) * dR) / denom_s) + &
               (1.0_sp - w_den) * (0.5_sp * (uL(i) + uR(i)))
          wtL = 0.5_sp + sign(0.5_sp, sL + 0.0_sp)
          wtR = (1.0_sp - wtL) * (0.5_sp + sign(0.5_sp, -sR + 0.0_sp))
          wtM = 0.5_sp + sign(0.5_sp, sM + 0.0_sp)
          wL_s = wtL + (1.0_sp - wtL - wtR) * wtM; wR_s = 1.0_sp - wL_s
          rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL(i) + wR_s * uR(i)
          vK = wL_s * vL(i) + wR_s * vR(i); pK = wL_s * pLs + wR_s * pRs
          dK = wL_s * dL + wR_s * dR; sK_raw = wL_s * sL + wR_s * sR
          sK = wL_s * min(0.0_sp, sL) + wR_s * max(0.0_sp, sR)
          eK = pK * inv_gm1 + 0.5_sp * rK * (uK * uK + vK * vK)
          fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = (eK + pK) * uK
          sK_m = sign(max(1.0e-12_sp, abs(sK_raw - sM)), sK_raw - sM)
          cSK = rK * dK / sK_m
          eSK = eK / rK + (sM - uK) * (sM + pK / (rK * dK))
          f1(i) = fk1 + sK * (cSK - rK)
          f3(i) = fk2 + sK * (cSK * sM - rK * uK)
          f2(i) = fk3 + sK * (cSK * vK - rK * vK)
          f4(i) = fk4 + sK * (cSK * eSK - eK)
        end do
      else
        do i = 1, nx
          rLs = max(RMIN, rL(i)); rRs = max(RMIN, rR(i))
          pLs = max(PMIN, pL(i)); pRs = max(PMIN, pR(i))
          cL = sqrt(gam * pLs / rLs); cR = sqrt(gam * pRs / rRs)
          sL = min(uL(i) - cL, uR(i) - cR); sR = max(uL(i) + cL, uR(i) + cR)
          dL = min(-RMIN, sL - uL(i)); dR = max(RMIN, sR - uR(i))
          denom = rLs * dL - rRs * dR
          denom_s = sign(max(1.0e-12_sp, abs(denom)), denom)
          w_den = 0.5_sp - sign(0.5_sp, 1.0e-12_sp - abs(denom) + 0.0_sp)
          sM = w_den * ((pRs - pLs + rLs * uL(i) * dL - rRs * uR(i) * dR) / denom_s) + &
               (1.0_sp - w_den) * (0.5_sp * (uL(i) + uR(i)))
          wtL = 0.5_sp + sign(0.5_sp, sL + 0.0_sp)
          wtR = (1.0_sp - wtL) * (0.5_sp + sign(0.5_sp, -sR + 0.0_sp))
          wtM = 0.5_sp + sign(0.5_sp, sM + 0.0_sp)
          wL_s = wtL + (1.0_sp - wtL - wtR) * wtM; wR_s = 1.0_sp - wL_s
          rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL(i) + wR_s * uR(i)
          vK = wL_s * vL(i) + wR_s * vR(i); pK = wL_s * pLs + wR_s * pRs
          dK = wL_s * dL + wR_s * dR; sK_raw = wL_s * sL + wR_s * sR
          sK = wL_s * min(0.0_sp, sL) + wR_s * max(0.0_sp, sR)
          eK = pK * inv_gm1 + 0.5_sp * rK * (uK * uK + vK * vK)
          fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = (eK + pK) * uK
          sK_m = sign(max(1.0e-12_sp, abs(sK_raw - sM)), sK_raw - sM)
          cSK = rK * dK / sK_m
          eSK = eK / rK + (sM - uK) * (sM + pK / (rK * dK))
          f1(i) = fk1 + sK * (cSK - rK)
          f3(i) = fk2 + sK * (cSK * sM - rK * uK)
          f2(i) = fk3 + sK * (cSK * vK - rK * vK)
          f4(i) = fk4 + sK * (cSK * eSK - eK)
        end do
      end if
      if (j > 0) then
        if (stage2) then
          do i = 1, nx
            dd1 = dt_dx * (du(i, 1, j) + (p1(i) - f1(i)))
            dd2 = dt_dx * (du(i, 2, j) + (p2(i) - f2(i)))
            dd3 = dt_dx * (du(i, 3, j) + (p3(i) - f3(i)))
            dd4 = dt_dx * (du(i, 4, j) + (p4(i) - f4(i)))
            rc = max(RMIN, 0.5_sp * (u_out(i, 1, j) + u_cur(i, 1, j) + dd1))
            uc = 0.5_sp * (u_out(i, 2, j) + u_cur(i, 2, j) + dd2)
            vc = 0.5_sp * (u_out(i, 3, j) + u_cur(i, 3, j) + dd3)
            ec = 0.5_sp * (u_out(i, 4, j) + u_cur(i, 4, j) + dd4)
            ke = 0.5_sp * (uc * uc + vc * vc) / rc
            u_out(i, 1, j) = rc; u_out(i, 2, j) = uc
            u_out(i, 3, j) = vc; u_out(i, 4, j) = max(ec, ke + emin)
          end do
        else
          do i = 1, nx
            dd1 = dt_dx * (du(i, 1, j) + (p1(i) - f1(i)))
            dd2 = dt_dx * (du(i, 2, j) + (p2(i) - f2(i)))
            dd3 = dt_dx * (du(i, 3, j) + (p3(i) - f3(i)))
            dd4 = dt_dx * (du(i, 4, j) + (p4(i) - f4(i)))
            rc = max(RMIN, u_cur(i, 1, j) + dd1)
            uc = u_cur(i, 2, j) + dd2
            vc = u_cur(i, 3, j) + dd3
            ec = u_cur(i, 4, j) + dd4
            ke = 0.5_sp * (uc * uc + vc * vc) / rc
            u_out(i, 1, j) = rc; u_out(i, 2, j) = uc
            u_out(i, 3, j) = vc; u_out(i, 4, j) = max(ec, ke + emin)
          end do
        end if
      end if
      p1 = f1; p2 = f2; p3 = f3; p4 = f4
    end do
  end subroutine euler_pencil_stage_sp

  !> Wave 66 (issue #119): Full SSP-RK2 pencil-batched SIMD 2D Euler step.
  pure subroutine euler_bench_step_pencil_sp(u, u1, w, sx, sy, du, nx, ny, ldx, gam, dt_dx, use_dc)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(inout) :: u(ldx, 4, ny), u1(ldx, 4, ny)
    real(sp), intent(inout) :: w(ldx, 4, ny), sx(ldx, 4, ny), sy(ldx, 4, ny), du(ldx, 4, ny)
    real(sp), intent(in) :: gam, dt_dx
    logical, intent(in) :: use_dc
    real(sp), parameter :: TH = 1.3_sp, RMIN = 1.0e-6_sp, PMIN = 1.0e-6_sp
    real(sp) :: gm1, rc, uc, vc, pc, a, b, c
    integer :: stg, i, j, k, jm, jp

    gm1 = gam - 1.0_sp
    do stg = 1, 2
      if (stg == 1) then
        do j = 1, ny
          do i = 1, nx
            rc = max(RMIN, u(i, 1, j))
            uc = u(i, 2, j) / rc; vc = u(i, 3, j) / rc
            pc = max(PMIN, gm1 * (u(i, 4, j) - 0.5_sp * rc * (uc * uc + vc * vc)))
            w(i, 1, j) = rc; w(i, 2, j) = uc; w(i, 3, j) = vc; w(i, 4, j) = pc
          end do
        end do
      else
        do j = 1, ny
          do i = 1, nx
            rc = max(RMIN, u1(i, 1, j))
            uc = u1(i, 2, j) / rc; vc = u1(i, 3, j) / rc
            pc = max(PMIN, gm1 * (u1(i, 4, j) - 0.5_sp * rc * (uc * uc + vc * vc)))
            w(i, 1, j) = rc; w(i, 2, j) = uc; w(i, 3, j) = vc; w(i, 4, j) = pc
          end do
        end do
      end if
      do j = 1, ny
        jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
        do k = 1, 4
          a = TH * (w(1, k, j) - w(nx, k, j))
          b = 0.5_sp * (w(2, k, j) - w(nx, k, j))
          c = TH * (w(2, k, j) - w(1, k, j))
          sx(1, k, j) = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) + &
                        max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
          do i = 2, nx - 1
            a = TH * (w(i, k, j) - w(i - 1, k, j))
            b = 0.5_sp * (w(i + 1, k, j) - w(i - 1, k, j))
            c = TH * (w(i + 1, k, j) - w(i, k, j))
            sx(i, k, j) = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) + &
                          max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
          end do
          a = TH * (w(nx, k, j) - w(nx - 1, k, j))
          b = 0.5_sp * (w(1, k, j) - w(nx - 1, k, j))
          c = TH * (w(1, k, j) - w(nx, k, j))
          sx(nx, k, j) = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) + &
                         max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
          do i = 1, nx
            a = TH * (w(i, k, j) - w(i, k, jm))
            b = 0.5_sp * (w(i, k, jp) - w(i, k, jm))
            c = TH * (w(i, k, jp) - w(i, k, j))
            sy(i, k, j) = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) + &
                          max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
          end do
        end do
      end do
      if (stg == 1) then
        call euler_pencil_stage_sp(u, w, sx, sy, u1, du, nx, ny, ldx, gam, dt_dx, .false., use_dc)
      else
        call euler_pencil_stage_sp(u1, w, sx, sy, u, du, nx, ny, ldx, gam, dt_dx, .true., use_dc)
      end if
    end do
  end subroutine euler_bench_step_pencil_sp

end module swirltran_euler
