!> Wave 52 solver: True 3D Ideal-Gas Compressible Euler Finite-Volume Solver (Kernel K24).
!>
!> Solves the conservative 3D compressible Euler equations:
!>   d/dt [rho, rho*u, rho*v, rho*w, E]^T + d/dx F(U) + d/dy G(U) + d/dz H(U) = 0
!> with ideal-gas closure p = (gamma - 1) * (E - 0.5*rho*(u^2 + v^2 + w^2)).
!>
!> Numerics:
!>   - 2nd-order primitive MUSCL reconstruction (generalized minmod limiter)
!>     in X, Y, Z with Hu-Adams-Shu positivity fallback to 1st-order if rho <= 0 or p <= 0.
!>   - Exact 3D Toro (1994) HLLC approximate Riemann solver resolving shocks,
!>     rarefactions, and both transverse contact/shear discontinuities cleanly.
!>   - 2nd-order SSP-RK2 (Heun) time integration under strict 3D unsplit CFL.
!>   - Direct volumetric 3D Optical Schlieren / Density / Mach raymarcher with
!>     interactive 3D orbit, cutaway slicing, and OKLab phosphor palettes.
!>   - Flat odd-128B padded real32 3D GPU-offloadable benchmark kernel
!>     (euler3d_bench_step_sp) with bit-exact do concurrent vs loop parity.
module swirltran_euler3d
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum_dp, bit_checksum_dp
  use swirltran_palette, only: palette_lut_t, DISPLAY_OLED, DISPLAY_CRT, &
       DISPLAY_VECTOR, DISPLAY_LCD
  implicit none
  private

  public :: EULER3D_MAX_DIM
  public :: EULER3D_BC_PERIODIC, EULER3D_BC_OUTFLOW, EULER3D_BC_WALL
  public :: EULER3D_PRESET_BLAST, EULER3D_PRESET_IMPLOSION, &
            EULER3D_PRESET_SOD_X, EULER3D_PRESET_SOD_Y, EULER3D_PRESET_SOD_Z, &
            EULER3D_PRESET_VORTEX
  public :: EULER3D_VIEW_SCHLIEREN, EULER3D_VIEW_DENSITY, EULER3D_VIEW_MACH
  public :: euler3d_sim_t, euler3d_diag_t
  public :: euler3d_init, euler3d_destroy
  public :: euler3d_init_blast, euler3d_init_implosion, euler3d_init_sod, &
            euler3d_init_vortex, euler3d_init_preset
  public :: euler3d_preset_from_name, euler3d_preset_name
  public :: euler3d_step_cfl, euler3d_step, euler3d_pulse
  public :: euler3d_orbit, euler3d_zoom, euler3d_set_cutaway, euler3d_set_view
  public :: euler3d_diagnostics, euler3d_checksum
  public :: euler3d_render_scalar, euler3d_render_rgb
  public :: euler3d_bench_ldx, euler3d_bench_init_sp, euler3d_bench_step_sp, &
            euler3d_bench_step_pencil_sp

  integer, parameter :: EULER3D_MAX_DIM = 128

  integer, parameter :: EULER3D_BC_PERIODIC = 0
  integer, parameter :: EULER3D_BC_OUTFLOW  = 1
  integer, parameter :: EULER3D_BC_WALL     = 2

  integer, parameter :: EULER3D_PRESET_BLAST     = 1
  integer, parameter :: EULER3D_PRESET_IMPLOSION = 2
  integer, parameter :: EULER3D_PRESET_SOD_X     = 3
  integer, parameter :: EULER3D_PRESET_SOD_Y     = 4
  integer, parameter :: EULER3D_PRESET_SOD_Z     = 5
  integer, parameter :: EULER3D_PRESET_VORTEX    = 6

  integer, parameter :: EULER3D_VIEW_SCHLIEREN = 1
  integer, parameter :: EULER3D_VIEW_DENSITY   = 2
  integer, parameter :: EULER3D_VIEW_MACH      = 3

  real(dp), parameter :: PI_DP     = 3.14159265358979323846_dp
  real(sp), parameter :: PI_SP     = 3.14159265358979323846_sp
  real(dp), parameter :: RHO_MIN_D = 1.0e-8_dp
  real(dp), parameter :: P_MIN_D   = 1.0e-8_dp

  type :: euler3d_sim_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: nz = 0
    real(dp) :: lx = 1.0_dp
    real(dp) :: ly = 1.0_dp
    real(dp) :: lz = 1.0_dp
    real(dp) :: dx = 0.025_dp
    real(dp) :: dy = 0.025_dp
    real(dp) :: dz = 0.025_dp
    real(dp) :: gamma = 1.4_dp
    real(dp) :: cfl = 0.36_dp
    real(dp) :: lim_theta = 1.3_dp
    real(dp) :: sim_time = 0.0_dp
    integer :: bc_x = EULER3D_BC_OUTFLOW
    integer :: bc_y = EULER3D_BC_OUTFLOW
    integer :: bc_z = EULER3D_BC_OUTFLOW
    integer :: preset_kind = EULER3D_PRESET_BLAST
    integer :: view_mode = EULER3D_VIEW_SCHLIEREN
    integer :: step_count = 0
    integer :: floor_repairs = 0

    ! Interactive 3D camera & cutaway controls (mirrors fluid3d_sim_t).
    real(sp) :: cam_yaw   = 0.68_sp
    real(sp) :: cam_pitch = 0.34_sp
    real(sp) :: cam_dist  = 2.85_sp
    logical :: auto_orbit = .true.
    logical :: show_box   = .true.
    integer :: cut_axis   = 0
    real(sp) :: cut_pos   = 0.0_sp

    ! Conserved 3D state: rho, mx=rho*u, my=rho*v, mz=rho*w, en=E.
    real(dp), allocatable :: rho(:, :, :), mx(:, :, :), my(:, :, :), mz(:, :, :), en(:, :, :)
    ! Preallocated SSP-RK2, primitive, slope, and RHS workspaces (zero heap churn).
    real(dp), allocatable :: rho1(:, :, :), mx1(:, :, :), my1(:, :, :), mz1(:, :, :), en1(:, :, :)
    real(dp), allocatable :: wr(:, :, :), wu(:, :, :), wv(:, :, :), ww(:, :, :), wp(:, :, :)
    real(dp), allocatable :: sxr(:, :, :), sxu(:, :, :), sxv(:, :, :), sxw(:, :, :), sxp(:, :, :)
    real(dp), allocatable :: syr(:, :, :), syu(:, :, :), syv(:, :, :), syw(:, :, :), syp(:, :, :)
    real(dp), allocatable :: szr(:, :, :), szu(:, :, :), szv(:, :, :), szw(:, :, :), szp(:, :, :)
    real(dp), allocatable :: fr(:, :, :), fmx(:, :, :), fmy(:, :, :), fmz(:, :, :), fen(:, :, :)
    ! Volumetric emission & thermal-tint cache for raymarching and VTK export.
    real(sp), allocatable :: vis(:, :, :), vis_tint(:, :, :)
  end type euler3d_sim_t

  type :: euler3d_diag_t
    real(dp) :: mass = 0.0_dp
    real(dp) :: mom_x = 0.0_dp
    real(dp) :: mom_y = 0.0_dp
    real(dp) :: mom_z = 0.0_dp
    real(dp) :: energy = 0.0_dp
    real(dp) :: min_rho = 0.0_dp
    real(dp) :: max_rho = 0.0_dp
    real(dp) :: min_p = 0.0_dp
    real(dp) :: max_p = 0.0_dp
    real(dp) :: max_mach = 0.0_dp
    real(dp) :: shock_radius = 0.0_dp
    integer :: floor_repairs = 0
  end type euler3d_diag_t

contains

  pure integer function euler3d_preset_from_name(name) result(pid)
    character(len=*), intent(in) :: name
    character(len=32) :: s
    integer :: k, ic

    s = ''
    do k = 1, min(len(s), len_trim(name))
      ic = iachar(name(k:k))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        s(k:k) = achar(ic + 32)
      else
        s(k:k) = name(k:k)
      end if
    end do
    select case (trim(s))
    case ('blast', 'blast3d', 'sedov', 'sedov3d', 'euler3d', 'shock3d')
      pid = EULER3D_PRESET_BLAST
    case ('implosion', 'implosion3d', 'bubble', 'bubble3d', 'shockbubble3d', 'sphere')
      pid = EULER3D_PRESET_IMPLOSION
    case ('sod', 'sod3d', 'sodx', 'sod_x')
      pid = EULER3D_PRESET_SOD_X
    case ('sody', 'sod_y')
      pid = EULER3D_PRESET_SOD_Y
    case ('sodz', 'sod_z')
      pid = EULER3D_PRESET_SOD_Z
    case ('vortex', 'vortex3d', 'vortex3d_comp', 'shu3d')
      pid = EULER3D_PRESET_VORTEX
    case default
      pid = EULER3D_PRESET_BLAST
    end select
  end function euler3d_preset_from_name

  pure function euler3d_preset_name(pid) result(lbl)
    integer, intent(in) :: pid
    character(len=28) :: lbl
    select case (pid)
    case (EULER3D_PRESET_BLAST)
      lbl = '3D Sedov-Taylor Blast'
    case (EULER3D_PRESET_IMPLOSION)
      lbl = '3D Mach-2.4 Shock-Sphere'
    case (EULER3D_PRESET_SOD_X)
      lbl = '3D Sod Shock Tube (X)'
    case (EULER3D_PRESET_SOD_Y)
      lbl = '3D Sod Shock Tube (Y)'
    case (EULER3D_PRESET_SOD_Z)
      lbl = '3D Sod Shock Tube (Z)'
    case (EULER3D_PRESET_VORTEX)
      lbl = '3D Isentropic Vortex Tube'
    case default
      lbl = '3D Compressible Euler'
    end select
  end function euler3d_preset_name

  subroutine euler3d_init(sim, nx, ny, nz, lx, ly, lz, gamma, bc_x, bc_y, bc_z, st)
    type(euler3d_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny, nz, bc_x, bc_y, bc_z
    real(dp), intent(in) :: lx, ly, lz, gamma
    type(status_t), intent(out) :: st

    st = status_ok()
    if (nx < 4 .or. ny < 4 .or. nz < 4 .or. &
        nx > EULER3D_MAX_DIM .or. ny > EULER3D_MAX_DIM .or. nz > EULER3D_MAX_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'euler3d_init: grid must be in [4..128]^3')
      return
    end if
    if (.not. ieee_is_finite(lx) .or. .not. ieee_is_finite(ly) .or. .not. ieee_is_finite(lz)) then
      st = status_fail(STAT_INVALID_ARG, 'euler3d_init: domain lengths must be positive and finite')
      return
    end if
    if (lx <= 0.0_dp .or. ly <= 0.0_dp .or. lz <= 0.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'euler3d_init: domain lengths must be positive and finite')
      return
    end if
    if (.not. ieee_is_finite(gamma)) then
      st = status_fail(STAT_INVALID_ARG, 'euler3d_init: gamma must be in (1.05, 3.0]')
      return
    end if
    if (gamma <= 1.05_dp .or. gamma > 3.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'euler3d_init: gamma must be in (1.05, 3.0]')
      return
    end if

    sim%nx = nx; sim%ny = ny; sim%nz = nz
    sim%lx = lx; sim%ly = ly; sim%lz = lz
    sim%dx = lx / real(nx, dp)
    sim%dy = ly / real(ny, dp)
    sim%dz = lz / real(nz, dp)
    sim%gamma = gamma
    sim%bc_x = bc_x; sim%bc_y = bc_y; sim%bc_z = bc_z

    allocate(sim%rho(nx, ny, nz), sim%mx(nx, ny, nz), sim%my(nx, ny, nz), &
             sim%mz(nx, ny, nz), sim%en(nx, ny, nz))
    allocate(sim%rho1(nx, ny, nz), sim%mx1(nx, ny, nz), sim%my1(nx, ny, nz), &
             sim%mz1(nx, ny, nz), sim%en1(nx, ny, nz))
    allocate(sim%wr(nx, ny, nz), sim%wu(nx, ny, nz), sim%wv(nx, ny, nz), &
             sim%ww(nx, ny, nz), sim%wp(nx, ny, nz))
    allocate(sim%sxr(nx, ny, nz), sim%sxu(nx, ny, nz), sim%sxv(nx, ny, nz), &
             sim%sxw(nx, ny, nz), sim%sxp(nx, ny, nz))
    allocate(sim%syr(nx, ny, nz), sim%syu(nx, ny, nz), sim%syv(nx, ny, nz), &
             sim%syw(nx, ny, nz), sim%syp(nx, ny, nz))
    allocate(sim%szr(nx, ny, nz), sim%szu(nx, ny, nz), sim%szv(nx, ny, nz), &
             sim%szw(nx, ny, nz), sim%szp(nx, ny, nz))
    allocate(sim%fr(nx, ny, nz), sim%fmx(nx, ny, nz), sim%fmy(nx, ny, nz), &
             sim%fmz(nx, ny, nz), sim%fen(nx, ny, nz))
    allocate(sim%vis(nx, ny, nz), sim%vis_tint(nx, ny, nz))

    sim%rho = 1.0_dp
    sim%mx = 0.0_dp; sim%my = 0.0_dp; sim%mz = 0.0_dp
    sim%en = 1.0_dp / (gamma - 1.0_dp)
    sim%vis = 0.0_sp; sim%vis_tint = 0.0_sp
    sim%sim_time = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
  end subroutine euler3d_init

  subroutine euler3d_destroy(sim)
    type(euler3d_sim_t), intent(inout) :: sim
    if (allocated(sim%rho)) deallocate(sim%rho, sim%mx, sim%my, sim%mz, sim%en)
    if (allocated(sim%rho1)) deallocate(sim%rho1, sim%mx1, sim%my1, sim%mz1, sim%en1)
    if (allocated(sim%wr)) deallocate(sim%wr, sim%wu, sim%wv, sim%ww, sim%wp)
    if (allocated(sim%sxr)) deallocate(sim%sxr, sim%sxu, sim%sxv, sim%sxw, sim%sxp)
    if (allocated(sim%syr)) deallocate(sim%syr, sim%syu, sim%syv, sim%syw, sim%syp)
    if (allocated(sim%szr)) deallocate(sim%szr, sim%szu, sim%szv, sim%szw, sim%szp)
    if (allocated(sim%fr)) deallocate(sim%fr, sim%fmx, sim%fmy, sim%fmz, sim%fen)
    if (allocated(sim%vis)) deallocate(sim%vis, sim%vis_tint)
    sim%nx = 0; sim%ny = 0; sim%nz = 0
  end subroutine euler3d_destroy

  !> Initialize 3D Spherical Sedov-Taylor Point Blast (E0 = 1.0, rho0 = 1.0, p0 = 1e-3).
  !> Launches a symmetric spherical supersonic shock shell with R(t) ~ t^(2/5).
  pure subroutine euler3d_init_blast(sim, e_blast_in)
    type(euler3d_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: e_blast_in
    integer :: i, j, k, nx, ny, nz
    real(dp) :: e_tot, r0, r2, x, y, z, w_sum, p_amb, e_dep, gm1, dvol

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    if (nx < 4 .or. ny < 4 .or. nz < 4) return
    e_tot = 1.0_dp
    if (present(e_blast_in)) e_tot = max(0.05_dp, e_blast_in)
    gm1 = sim%gamma - 1.0_dp
    dvol = sim%dx * sim%dy * sim%dz
    p_amb = 1.0e-3_dp
    r0 = max(2.1_dp * max(sim%dx, max(sim%dy, sim%dz)), 0.065_dp * min(sim%lx, min(sim%ly, sim%lz)))

    sim%preset_kind = EULER3D_PRESET_BLAST
    sim%bc_x = EULER3D_BC_OUTFLOW
    sim%bc_y = EULER3D_BC_OUTFLOW
    sim%bc_z = EULER3D_BC_OUTFLOW
    sim%sim_time = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%cam_yaw = 0.68_sp
    sim%cam_pitch = 0.42_sp
    sim%cam_dist = 2.68_sp

    w_sum = 0.0_dp
    do k = 1, nz
      z = (real(k, dp) - 0.5_dp) * sim%dz - 0.5_dp * sim%lz
      do j = 1, ny
        y = (real(j, dp) - 0.5_dp) * sim%dy - 0.5_dp * sim%ly
        do i = 1, nx
          x = (real(i, dp) - 0.5_dp) * sim%dx - 0.5_dp * sim%lx
          r2 = (x * x + y * y + z * z) / (r0 * r0)
          if (r2 < 25.0_dp) w_sum = w_sum + exp(-r2) * dvol
        end do
      end do
    end do
    w_sum = max(1.0e-30_dp, w_sum)

    do k = 1, nz
      z = (real(k, dp) - 0.5_dp) * sim%dz - 0.5_dp * sim%lz
      do j = 1, ny
        y = (real(j, dp) - 0.5_dp) * sim%dy - 0.5_dp * sim%ly
        do i = 1, nx
          x = (real(i, dp) - 0.5_dp) * sim%dx - 0.5_dp * sim%lx
          r2 = (x * x + y * y + z * z) / (r0 * r0)
          e_dep = 0.0_dp
          if (r2 < 25.0_dp) e_dep = (e_tot / w_sum) * exp(-r2)
          sim%rho(i, j, k) = 1.0_dp
          sim%mx(i, j, k) = 0.0_dp
          sim%my(i, j, k) = 0.0_dp
          sim%mz(i, j, k) = 0.0_dp
          sim%en(i, j, k) = p_amb / gm1 + e_dep
        end do
      end do
    end do
    call euler3d_update_vis(sim)
  end subroutine euler3d_init_blast

  !> Initialize 3D Mach-2.4 planar shock colliding with a dense 3D spherical bubble.
  !> Generates refracted shock focusing and a 3D baroclinic vortex ring.
  pure subroutine euler3d_init_implosion(sim, mach_in)
    type(euler3d_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: mach_in
    integer :: i, j, k, nx, ny, nz
    real(dp) :: ms, gm1, gp1, c0, r1, p1, u1, x, y, z, r_bub, dist, f_s, rc, uc, pc

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    if (nx < 4 .or. ny < 4 .or. nz < 4) return
    ms = 2.4_dp
    if (present(mach_in)) ms = max(1.2_dp, min(6.0_dp, mach_in))
    gm1 = sim%gamma - 1.0_dp
    gp1 = sim%gamma + 1.0_dp
    c0 = sqrt(sim%gamma)
    r1 = (gp1 * ms * ms) / (gm1 * ms * ms + 2.0_dp)
    p1 = 1.0_dp + (2.0_dp * sim%gamma / gp1) * (ms * ms - 1.0_dp)
    u1 = (2.0_dp / gp1) * (ms - 1.0_dp / ms) * c0

    sim%preset_kind = EULER3D_PRESET_IMPLOSION
    sim%bc_x = EULER3D_BC_OUTFLOW
    sim%bc_y = EULER3D_BC_WALL
    sim%bc_z = EULER3D_BC_WALL
    sim%sim_time = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%cam_yaw = 0.62_sp
    sim%cam_pitch = 0.34_sp
    sim%cam_dist = 2.68_sp

    r_bub = 0.21_dp * min(sim%lx, min(sim%ly, sim%lz))
    do k = 1, nz
      z = (real(k, dp) - 0.5_dp) * sim%dz
      do j = 1, ny
        y = (real(j, dp) - 0.5_dp) * sim%dy
        do i = 1, nx
          x = (real(i, dp) - 0.5_dp) * sim%dx
          if (x < 0.22_dp * sim%lx) then
            rc = r1; uc = u1; pc = p1
          else
            dist = sqrt((x - 0.50_dp * sim%lx)**2 + (y - 0.50_dp * sim%ly)**2 + (z - 0.50_dp * sim%lz)**2)
            f_s = 0.5_dp * (1.0_dp - tanh((dist - r_bub) / max(1.2_dp * sim%dx, 0.02_dp * sim%lx)))
            rc = 1.0_dp + 2.4_dp * f_s
            uc = 0.0_dp
            pc = 1.0_dp
          end if
          sim%rho(i, j, k) = rc
          sim%mx(i, j, k)  = rc * uc
          sim%my(i, j, k)  = 0.0_dp
          sim%mz(i, j, k)  = 0.0_dp
          sim%en(i, j, k)  = pc / gm1 + 0.5_dp * rc * uc * uc
        end do
      end do
    end do
    call euler3d_update_vis(sim)
  end subroutine euler3d_init_implosion

  !> Initialize 3D planar Sod (1978) shock tube along axis 1 (X), 2 (Y), or 3 (Z).
  pure subroutine euler3d_init_sod(sim, axis)
    type(euler3d_sim_t), intent(inout) :: sim
    integer, intent(in) :: axis
    integer :: i, j, k, ax
    real(dp) :: coord, rc, pc, gm1

    ax = max(1, min(3, axis))
    gm1 = sim%gamma - 1.0_dp
    if (ax == 1) then
      sim%preset_kind = EULER3D_PRESET_SOD_X
      sim%bc_x = EULER3D_BC_OUTFLOW; sim%bc_y = EULER3D_BC_PERIODIC; sim%bc_z = EULER3D_BC_PERIODIC
    else if (ax == 2) then
      sim%preset_kind = EULER3D_PRESET_SOD_Y
      sim%bc_x = EULER3D_BC_PERIODIC; sim%bc_y = EULER3D_BC_OUTFLOW; sim%bc_z = EULER3D_BC_PERIODIC
    else
      sim%preset_kind = EULER3D_PRESET_SOD_Z
      sim%bc_x = EULER3D_BC_PERIODIC; sim%bc_y = EULER3D_BC_PERIODIC; sim%bc_z = EULER3D_BC_OUTFLOW
    end if
    sim%sim_time = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0

    do k = 1, sim%nz
      do j = 1, sim%ny
        do i = 1, sim%nx
          if (ax == 1) then
            coord = (real(i, dp) - 0.5_dp) / real(sim%nx, dp)
          else if (ax == 2) then
            coord = (real(j, dp) - 0.5_dp) / real(sim%ny, dp)
          else
            coord = (real(k, dp) - 0.5_dp) / real(sim%nz, dp)
          end if
          if (coord < 0.5_dp) then
            rc = 1.0_dp; pc = 1.0_dp
          else
            rc = 0.125_dp; pc = 0.1_dp
          end if
          sim%rho(i, j, k) = rc
          sim%mx(i, j, k) = 0.0_dp; sim%my(i, j, k) = 0.0_dp; sim%mz(i, j, k) = 0.0_dp
          sim%en(i, j, k) = pc / gm1
        end do
      end do
    end do
    call euler3d_update_vis(sim)
  end subroutine euler3d_init_sod

  !> Initialize periodic 3D Shu (1998) isentropic compressible vortex tube (uniform along Z).
  pure subroutine euler3d_init_vortex(sim)
    type(euler3d_sim_t), intent(inout) :: sim
    integer :: i, j, k
    real(dp) :: gm1, beta, x, y, r2, fac, du, dv, dt_v, rc, uc, vc, wc, pc

    gm1 = sim%gamma - 1.0_dp
    beta = 5.0_dp
    sim%preset_kind = EULER3D_PRESET_VORTEX
    sim%bc_x = EULER3D_BC_PERIODIC
    sim%bc_y = EULER3D_BC_PERIODIC
    sim%bc_z = EULER3D_BC_PERIODIC
    sim%sim_time = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0

    do k = 1, sim%nz
      do j = 1, sim%ny
        y = ((real(j, dp) - 0.5_dp) * sim%dy - 0.5_dp * sim%ly) * (10.0_dp / sim%ly)
        do i = 1, sim%nx
          x = ((real(i, dp) - 0.5_dp) * sim%dx - 0.5_dp * sim%lx) * (10.0_dp / sim%lx)
          r2 = x * x + y * y
          fac = exp(0.5_dp * (1.0_dp - r2))
          du = -(beta / (2.0_dp * PI_DP)) * fac * y
          dv =  (beta / (2.0_dp * PI_DP)) * fac * x
          dt_v = -(gm1 * beta * beta) / (8.0_dp * sim%gamma * PI_DP * PI_DP) * exp(1.0_dp - r2)
          rc = (1.0_dp + dt_v)**(1.0_dp / gm1)
          pc = rc**sim%gamma
          uc = 1.0_dp + du
          vc = 1.0_dp + dv
          wc = 0.5_dp
          sim%rho(i, j, k) = rc
          sim%mx(i, j, k)  = rc * uc
          sim%my(i, j, k)  = rc * vc
          sim%mz(i, j, k)  = rc * wc
          sim%en(i, j, k)  = pc / gm1 + 0.5_dp * rc * (uc * uc + vc * vc + wc * wc)
        end do
      end do
    end do
    call euler3d_update_vis(sim)
  end subroutine euler3d_init_vortex

  pure subroutine euler3d_init_preset(sim, pid)
    type(euler3d_sim_t), intent(inout) :: sim
    integer, intent(in) :: pid
    select case (pid)
    case (EULER3D_PRESET_IMPLOSION)
      call euler3d_init_implosion(sim)
    case (EULER3D_PRESET_SOD_X)
      call euler3d_init_sod(sim, 1)
    case (EULER3D_PRESET_SOD_Y)
      call euler3d_init_sod(sim, 2)
    case (EULER3D_PRESET_SOD_Z)
      call euler3d_init_sod(sim, 3)
    case (EULER3D_PRESET_VORTEX)
      call euler3d_init_vortex(sim)
    case default
      call euler3d_init_blast(sim)
    end select
  end subroutine euler3d_init_preset

  !> Inject an energetic off-center secondary blast pulse interactively ('p' key).
  pure subroutine euler3d_pulse(sim)
    type(euler3d_sim_t), intent(inout) :: sim
    integer :: i, j, k
    real(dp) :: x, y, z, cx, cy, cz, r0, r2, gm1

    if (sim%nx < 4 .or. sim%ny < 4 .or. sim%nz < 4) return
    gm1 = sim%gamma - 1.0_dp
    cx = 0.5_dp * sim%lx + 0.16_dp * sim%lx * cos(real(sim%step_count, dp) * 0.7_dp)
    cy = 0.5_dp * sim%ly + 0.16_dp * sim%ly * sin(real(sim%step_count, dp) * 0.7_dp)
    cz = 0.5_dp * sim%lz
    r0 = max(2.0_dp * sim%dx, 0.08_dp * sim%lx)
    do k = 1, sim%nz
      z = (real(k, dp) - 0.5_dp) * sim%dz - cz
      do j = 1, sim%ny
        y = (real(j, dp) - 0.5_dp) * sim%dy - cy
        do i = 1, sim%nx
          x = (real(i, dp) - 0.5_dp) * sim%dx - cx
          r2 = (x * x + y * y + z * z) / (r0 * r0)
          if (r2 < 16.0_dp) then
            sim%en(i, j, k) = sim%en(i, j, k) + (45.0_dp / gm1) * exp(-r2)
          end if
        end do
      end do
    end do
    call euler3d_update_vis(sim)
  end subroutine euler3d_pulse

  !> Exact 3D Toro (1994) HLLC approximate Riemann solver (double precision).
  pure subroutine hllc3d_flux_dp(rL, unL, ut1L, ut2L, pL, rR, unR, ut1R, ut2R, pR, gam, &
       fr, fmn, fmt1, fmt2, fe)
    real(dp), intent(in) :: rL, unL, ut1L, ut2L, pL, rR, unR, ut1R, ut2R, pR, gam
    real(dp), intent(out) :: fr, fmn, fmt1, fmt2, fe
    real(dp) :: inv_gm1, cL, cR, sL, sR, denom, denom_s, sM
    real(dp) :: rL_s, rR_s, pL_s, pR_s, dL, dR, sL_m, sR_m
    real(dp) :: eL, eR, fl1, fl2, fl3, fl4, fl5, fr1, fr2, fr3, fr4, fr5, coeff, e_s

    inv_gm1 = 1.0_dp / (gam - 1.0_dp)
    rL_s = max(1.0e-12_dp, rL); rR_s = max(1.0e-12_dp, rR)
    pL_s = max(1.0e-12_dp, pL); pR_s = max(1.0e-12_dp, pR)
    cL = sqrt(gam * pL_s / rL_s)
    cR = sqrt(gam * pR_s / rR_s)
    sL = min(unL - cL, unR - cR)
    sR = max(unL + cL, unR + cR)

    eL  = pL_s * inv_gm1 + 0.5_dp * rL_s * (unL * unL + ut1L * ut1L + ut2L * ut2L)
    fl1 = rL_s * unL
    fl2 = rL_s * unL * unL + pL_s
    fl3 = rL_s * unL * ut1L
    fl4 = rL_s * unL * ut2L
    fl5 = (eL + pL_s) * unL
    if (sL >= 0.0_dp) then
      fr = fl1; fmn = fl2; fmt1 = fl3; fmt2 = fl4; fe = fl5; return
    end if

    eR  = pR_s * inv_gm1 + 0.5_dp * rR_s * (unR * unR + ut1R * ut1R + ut2R * ut2R)
    fr1 = rR_s * unR
    fr2 = rR_s * unR * unR + pR_s
    fr3 = rR_s * unR * ut1R
    fr4 = rR_s * unR * ut2R
    fr5 = (eR + pR_s) * unR
    if (sR <= 0.0_dp) then
      fr = fr1; fmn = fr2; fmt1 = fr3; fmt2 = fr4; fe = fr5; return
    end if

    dL = min(-1.0e-12_dp, sL - unL)
    dR = max(1.0e-12_dp, sR - unR)
    denom = rL_s * dL - rR_s * dR
    denom_s = sign(max(1.0e-15_dp, abs(denom)), denom)
    if (abs(denom) > 1.0e-15_dp) then
      sM = (pR_s - pL_s + rL_s * unL * dL - rR_s * unR * dR) / denom_s
    else
      sM = 0.5_dp * (unL + unR)
    end if

    if (sM >= 0.0_dp) then
      sL_m = sign(max(1.0e-15_dp, abs(sL - sM)), sL - sM)
      coeff = rL_s * dL / sL_m
      e_s = eL / rL_s + (sM - unL) * (sM + pL_s / (rL_s * dL))
      fr   = fl1 + sL * (coeff - rL_s)
      fmn  = fl2 + sL * (coeff * sM - rL_s * unL)
      fmt1 = fl3 + sL * (coeff * ut1L - rL_s * ut1L)
      fmt2 = fl4 + sL * (coeff * ut2L - rL_s * ut2L)
      fe   = fl5 + sL * (coeff * e_s - eL)
    else
      sR_m = sign(max(1.0e-15_dp, abs(sR - sM)), sR - sM)
      coeff = rR_s * dR / sR_m
      e_s = eR / rR_s + (sM - unR) * (sM + pR_s / (rR_s * dR))
      fr   = fr1 + sR * (coeff - rR_s)
      fmn  = fr2 + sR * (coeff * sM - rR_s * unR)
      fmt1 = fr3 + sR * (coeff * ut1R - rR_s * ut1R)
      fmt2 = fr4 + sR * (coeff * ut2R - rR_s * ut2R)
      fe   = fr5 + sR * (coeff * e_s - eR)
    end if
  end subroutine hllc3d_flux_dp

  !> Branch-free 0/1-weighted real64 MUSCL slopes on one k-plane (SIMD-vectorized).
  pure subroutine euler3d_slopes_plane_dp(density, wu, wv, ww, wp, &
       sxr, sxu, sxv, sxw, sxp, syr, syu, syv, syw, syp, szr, szu, szv, szw, szp, &
       nx, ny, nz, k, bc_x, bc_y, bc_z, th)
    integer, intent(in) :: nx, ny, nz, k, bc_x, bc_y, bc_z
    real(dp), intent(in) :: th
    real(dp), intent(in) :: density(nx, ny, nz), wu(nx, ny, nz), wv(nx, ny, nz)
    real(dp), intent(in) :: ww(nx, ny, nz), wp(nx, ny, nz)
    real(dp), intent(inout) :: sxr(nx, ny, nz), sxu(nx, ny, nz), sxv(nx, ny, nz)
    real(dp), intent(inout) :: sxw(nx, ny, nz), sxp(nx, ny, nz)
    real(dp), intent(inout) :: syr(nx, ny, nz), syu(nx, ny, nz), syv(nx, ny, nz)
    real(dp), intent(inout) :: syw(nx, ny, nz), syp(nx, ny, nz)
    real(dp), intent(inout) :: szr(nx, ny, nz), szu(nx, ny, nz), szv(nx, ny, nz)
    real(dp), intent(inout) :: szw(nx, ny, nz), szp(nx, ny, nz)
    integer :: i, j, im, ip, jm, jp, km, kp
    real(dp) :: a, b, c, sa, sb, sc

    if (bc_z == EULER3D_BC_PERIODIC) then
      km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
    else
      km = max(1, k - 1); kp = min(nz, k + 1)
    end if
    do j = 1, ny
      if (bc_y == EULER3D_BC_PERIODIC) then
        jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
      else
        jm = max(1, j - 1); jp = min(ny, j + 1)
      end if
      ! Interior i = 2..nx-1: contiguous unit-stride SIMD vectorization
      do i = 2, nx - 1
        a = th * (density(i, j, k) - density(i - 1, j, k))
        b = 0.5_dp * (density(i + 1, j, k) - density(i - 1, j, k))
        c = th * (density(i + 1, j, k) - density(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        sxr(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (wu(i, j, k) - wu(i - 1, j, k))
        b = 0.5_dp * (wu(i + 1, j, k) - wu(i - 1, j, k))
        c = th * (wu(i + 1, j, k) - wu(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        sxu(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (wv(i, j, k) - wv(i - 1, j, k))
        b = 0.5_dp * (wv(i + 1, j, k) - wv(i - 1, j, k))
        c = th * (wv(i + 1, j, k) - wv(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        sxv(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (ww(i, j, k) - ww(i - 1, j, k))
        b = 0.5_dp * (ww(i + 1, j, k) - ww(i - 1, j, k))
        c = th * (ww(i + 1, j, k) - ww(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        sxw(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (wp(i, j, k) - wp(i - 1, j, k))
        b = 0.5_dp * (wp(i + 1, j, k) - wp(i - 1, j, k))
        c = th * (wp(i + 1, j, k) - wp(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        sxp(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))
      end do
      ! X-slope endpoints i = 1 and i = nx
      do i = 1, nx, max(1, nx - 1)
        if (bc_x == EULER3D_BC_PERIODIC) then
          im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
        else
          im = max(1, i - 1); ip = min(nx, i + 1)
        end if
        a = th * (density(i, j, k) - density(im, j, k))
        b = 0.5_dp * (density(ip, j, k) - density(im, j, k))
        c = th * (density(ip, j, k) - density(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        sxr(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))
        a = th * (wu(i, j, k) - wu(im, j, k))
        b = 0.5_dp * (wu(ip, j, k) - wu(im, j, k))
        c = th * (wu(ip, j, k) - wu(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        sxu(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))
        a = th * (wv(i, j, k) - wv(im, j, k))
        b = 0.5_dp * (wv(ip, j, k) - wv(im, j, k))
        c = th * (wv(ip, j, k) - wv(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        sxv(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))
        a = th * (ww(i, j, k) - ww(im, j, k))
        b = 0.5_dp * (ww(ip, j, k) - ww(im, j, k))
        c = th * (ww(ip, j, k) - ww(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        sxw(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))
        a = th * (wp(i, j, k) - wp(im, j, k))
        b = 0.5_dp * (wp(ip, j, k) - wp(im, j, k))
        c = th * (wp(ip, j, k) - wp(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        sxp(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))
      end do

      ! Y and Z slopes along full unit-stride i = 1..nx
      do i = 1, nx
        a = th * (density(i, j, k) - density(i, jm, k))
        b = 0.5_dp * (density(i, jp, k) - density(i, jm, k))
        c = th * (density(i, jp, k) - density(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        syr(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (wu(i, j, k) - wu(i, jm, k))
        b = 0.5_dp * (wu(i, jp, k) - wu(i, jm, k))
        c = th * (wu(i, jp, k) - wu(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        syu(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (wv(i, j, k) - wv(i, jm, k))
        b = 0.5_dp * (wv(i, jp, k) - wv(i, jm, k))
        c = th * (wv(i, jp, k) - wv(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        syv(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (ww(i, j, k) - ww(i, jm, k))
        b = 0.5_dp * (ww(i, jp, k) - ww(i, jm, k))
        c = th * (ww(i, jp, k) - ww(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        syw(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (wp(i, j, k) - wp(i, jm, k))
        b = 0.5_dp * (wp(i, jp, k) - wp(i, jm, k))
        c = th * (wp(i, jp, k) - wp(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        syp(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (density(i, j, k) - density(i, j, km))
        b = 0.5_dp * (density(i, j, kp) - density(i, j, km))
        c = th * (density(i, j, kp) - density(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        szr(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (wu(i, j, k) - wu(i, j, km))
        b = 0.5_dp * (wu(i, j, kp) - wu(i, j, km))
        c = th * (wu(i, j, kp) - wu(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        szu(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (wv(i, j, k) - wv(i, j, km))
        b = 0.5_dp * (wv(i, j, kp) - wv(i, j, km))
        c = th * (wv(i, j, kp) - wv(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        szv(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (ww(i, j, k) - ww(i, j, km))
        b = 0.5_dp * (ww(i, j, kp) - ww(i, j, km))
        c = th * (ww(i, j, kp) - ww(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        szw(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))

        a = th * (wp(i, j, k) - wp(i, j, km))
        b = 0.5_dp * (wp(i, j, kp) - wp(i, j, km))
        c = th * (wp(i, j, kp) - wp(i, j, k))
        sa = sign(1.0_dp, a + 0.0_dp); sb = sign(1.0_dp, b + 0.0_dp); sc = sign(1.0_dp, c + 0.0_dp)
        szp(i, j, k) = 0.25_dp * (sa + sb) * (sa + sc) * sa * min(abs(a), min(abs(b), abs(c)))
      end do
    end do
  end subroutine euler3d_slopes_plane_dp

  !> Branch-free 0/1-weighted real64 X-sweep on one k-plane (thread-private stack pencils).
  pure subroutine euler3d_x_plane_dp(density, wu, wv, ww, wp, sxr, sxu, sxv, sxw, sxp, &
       dr, dmx, dmy, dmz, den, nx, ny, nz, k, bc_x, gamma, inv_gm1, inv_dx)
    integer, intent(in) :: nx, ny, nz, k, bc_x
    real(dp), intent(in) :: gamma, inv_gm1, inv_dx
    real(dp), intent(in) :: density(nx, ny, nz), wu(nx, ny, nz), wv(nx, ny, nz)
    real(dp), intent(in) :: ww(nx, ny, nz), wp(nx, ny, nz)
    real(dp), intent(in) :: sxr(nx, ny, nz), sxu(nx, ny, nz), sxv(nx, ny, nz)
    real(dp), intent(in) :: sxw(nx, ny, nz), sxp(nx, ny, nz)
    real(dp), intent(inout) :: dr(nx, ny, nz), dmx(nx, ny, nz), dmy(nx, ny, nz)
    real(dp), intent(inout) :: dmz(nx, ny, nz), den(nx, ny, nz)
    real(dp) :: fx1(0:nx), fx2(0:nx), fx3(0:nx), fx4(0:nx), fx5(0:nx)
    real(dp) :: rL, uL, vL, wL, pL, rR, uR, vR, wR, pR, okL, bL, okR, bR
    real(dp) :: rLs, rRs, pLs, pRs, cL, cR, sL, sR
    real(dp) :: ddL, ddR, denom, denom_s, w_den, sM
    real(dp) :: wtL, wtR, wtM, wL_s, wR_s
    real(dp) :: rK, uK, vK, wK, pK, dK, sK, sK_raw, inv_rK, eK
    real(dp) :: fk1, fk2, fk3, fk4, fk5, sK_m, cSK, eSK
    integer :: i, j

    do j = 1, ny
      do i = 1, nx - 1
        rL = density(i, j, k) + 0.5_dp * sxr(i, j, k)
        pL = wp(i, j, k) + 0.5_dp * sxp(i, j, k)
        okL = (0.5_dp - sign(0.5_dp, RHO_MIN_D - rL + 0.0_dp)) * &
              (0.5_dp - sign(0.5_dp, P_MIN_D   - pL + 0.0_dp))
        bL = 1.0_dp - okL
        rL = okL * rL + bL * density(i, j, k)
        uL = okL * (wu(i, j, k) + 0.5_dp * sxu(i, j, k)) + bL * wu(i, j, k)
        vL = okL * (wv(i, j, k) + 0.5_dp * sxv(i, j, k)) + bL * wv(i, j, k)
        wL = okL * (ww(i, j, k) + 0.5_dp * sxw(i, j, k)) + bL * ww(i, j, k)
        pL = okL * pL + bL * wp(i, j, k)

        rR = density(i + 1, j, k) - 0.5_dp * sxr(i + 1, j, k)
        pR = wp(i + 1, j, k) - 0.5_dp * sxp(i + 1, j, k)
        okR = (0.5_dp - sign(0.5_dp, RHO_MIN_D - rR + 0.0_dp)) * &
              (0.5_dp - sign(0.5_dp, P_MIN_D   - pR + 0.0_dp))
        bR = 1.0_dp - okR
        rR = okR * rR + bR * density(i + 1, j, k)
        uR = okR * (wu(i + 1, j, k) - 0.5_dp * sxu(i + 1, j, k)) + bR * wu(i + 1, j, k)
        vR = okR * (wv(i + 1, j, k) - 0.5_dp * sxv(i + 1, j, k)) + bR * wv(i + 1, j, k)
        wR = okR * (ww(i + 1, j, k) - 0.5_dp * sxw(i + 1, j, k)) + bR * ww(i + 1, j, k)
        pR = okR * pR + bR * wp(i + 1, j, k)

        rLs = max(1.0e-12_dp, rL); rRs = max(1.0e-12_dp, rR)
        pLs = max(1.0e-12_dp, pL); pRs = max(1.0e-12_dp, pR)
        cL = sqrt(gamma * pLs / rLs); cR = sqrt(gamma * pRs / rRs)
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
        wL_s = wtL + (1.0_dp - wtL - wtR) * wtM
        wR_s = 1.0_dp - wL_s
        rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL + wR_s * uR
        vK = wL_s * vL  + wR_s * vR;  wK = wL_s * wL + wR_s * wR
        pK = wL_s * pLs + wR_s * pRs; dK = wL_s * ddL + wR_s * ddR
        sK_raw = wL_s * sL + wR_s * sR
        sK = wL_s * min(0.0_dp, sL) + wR_s * max(0.0_dp, sR)
        inv_rK = 1.0_dp / rK
        eK = pK * inv_gm1 + 0.5_dp * rK * (uK * uK + vK * vK + wK * wK)
        fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = fk1 * wK; fk5 = (eK + pK) * uK
        sK_m = sign(max(1.0e-15_dp, abs(sK_raw - sM)), sK_raw - sM)
        cSK = rK * dK / sK_m
        eSK = eK * inv_rK + (sM - uK) * (sM + pK * inv_rK / dK)
        fx1(i) = fk1 + sK * (cSK - rK)
        fx2(i) = fk2 + sK * (cSK * sM - fk1)
        fx3(i) = fk3 + sK * (cSK * vK - rK * vK)
        fx4(i) = fk4 + sK * (cSK * wK - rK * wK)
        fx5(i) = fk5 + sK * (cSK * eSK - eK)
      end do

      if (bc_x == EULER3D_BC_PERIODIC) then
        rL = density(nx, j, k) + 0.5_dp * sxr(nx, j, k)
        uL = wu(nx, j, k) + 0.5_dp * sxu(nx, j, k); vL = wv(nx, j, k) + 0.5_dp * sxv(nx, j, k)
        wL = ww(nx, j, k) + 0.5_dp * sxw(nx, j, k); pL = wp(nx, j, k) + 0.5_dp * sxp(nx, j, k)
        if (rL <= RHO_MIN_D .or. pL <= P_MIN_D) then
          rL = density(nx, j, k); uL = wu(nx, j, k); vL = wv(nx, j, k)
          wL = ww(nx, j, k); pL = wp(nx, j, k)
        end if
        rR = density(1, j, k) - 0.5_dp * sxr(1, j, k)
        uR = wu(1, j, k) - 0.5_dp * sxu(1, j, k); vR = wv(1, j, k) - 0.5_dp * sxv(1, j, k)
        wR = ww(1, j, k) - 0.5_dp * sxw(1, j, k); pR = wp(1, j, k) - 0.5_dp * sxp(1, j, k)
        if (rR <= RHO_MIN_D .or. pR <= P_MIN_D) then
          rR = density(1, j, k); uR = wu(1, j, k); vR = wv(1, j, k)
          wR = ww(1, j, k); pR = wp(1, j, k)
        end if
        call hllc3d_flux_dp(rL, uL, vL, wL, pL, rR, uR, vR, wR, pR, gamma, &
             fx1(nx), fx2(nx), fx3(nx), fx4(nx), fx5(nx))
        fx1(0) = fx1(nx); fx2(0) = fx2(nx); fx3(0) = fx3(nx); fx4(0) = fx4(nx); fx5(0) = fx5(nx)
      else
        rR = density(1, j, k); uR = wu(1, j, k); vR = wv(1, j, k); wR = ww(1, j, k); pR = wp(1, j, k)
        rL = rR; vL = vR; wL = wR; pL = pR; uL = merge(-uR, uR, bc_x == EULER3D_BC_WALL)
        call hllc3d_flux_dp(rL, uL, vL, wL, pL, rR, uR, vR, wR, pR, gamma, &
             fx1(0), fx2(0), fx3(0), fx4(0), fx5(0))
        rL = density(nx, j, k); uL = wu(nx, j, k); vL = wv(nx, j, k); wL = ww(nx, j, k); pL = wp(nx, j, k)
        rR = rL; vR = vL; wR = wL; pR = pL; uR = merge(-uL, uL, bc_x == EULER3D_BC_WALL)
        call hllc3d_flux_dp(rL, uL, vL, wL, pL, rR, uR, vR, wR, pR, gamma, &
             fx1(nx), fx2(nx), fx3(nx), fx4(nx), fx5(nx))
      end if

      do i = 1, nx
        dr(i, j, k)  = inv_dx * (fx1(i - 1) - fx1(i))
        dmx(i, j, k) = inv_dx * (fx2(i - 1) - fx2(i))
        dmy(i, j, k) = inv_dx * (fx3(i - 1) - fx3(i))
        dmz(i, j, k) = inv_dx * (fx4(i - 1) - fx4(i))
        den(i, j, k) = inv_dx * (fx5(i - 1) - fx5(i))
      end do
    end do
  end subroutine euler3d_x_plane_dp

  !> Branch-free 0/1-weighted real64 Y-sweep on one k-plane.
  pure subroutine euler3d_y_plane_dp(density, wu, wv, ww, wp, syr, syu, syv, syw, syp, &
       dr, dmx, dmy, dmz, den, nx, ny, nz, k, bc_y, gamma, inv_gm1, inv_dy)
    integer, intent(in) :: nx, ny, nz, k, bc_y
    real(dp), intent(in) :: gamma, inv_gm1, inv_dy
    real(dp), intent(in) :: density(nx, ny, nz), wu(nx, ny, nz), wv(nx, ny, nz)
    real(dp), intent(in) :: ww(nx, ny, nz), wp(nx, ny, nz)
    real(dp), intent(in) :: syr(nx, ny, nz), syu(nx, ny, nz), syv(nx, ny, nz)
    real(dp), intent(in) :: syw(nx, ny, nz), syp(nx, ny, nz)
    real(dp), intent(inout) :: dr(nx, ny, nz), dmx(nx, ny, nz), dmy(nx, ny, nz)
    real(dp), intent(inout) :: dmz(nx, ny, nz), den(nx, ny, nz)
    real(dp) :: rL, uL, vL, wL, pL, rR, uR, vR, wR, pR, okL, bL, okR, bR
    real(dp) :: rLs, rRs, pLs, pRs, cL, cR, sL, sR
    real(dp) :: ddL, ddR, denom, denom_s, w_den, sM
    real(dp) :: wtL, wtR, wtM, wL_s, wR_s
    real(dp) :: rK, uK, vK, wK, pK, dK, sK, sK_raw, inv_rK, eK
    real(dp) :: fk1, fk2, fk3, fk4, fk5, sK_m, cSK, eSK, f1, f2, f3, f4, f5
    integer :: i, j

    if (bc_y /= EULER3D_BC_PERIODIC) then
      do i = 1, nx
        rR = density(i, 1, k); uR = wu(i, 1, k); vR = wv(i, 1, k); wR = ww(i, 1, k); pR = wp(i, 1, k)
        rL = rR; uL = uR; wL = wR; pL = pR; vL = merge(-vR, vR, bc_y == EULER3D_BC_WALL)
        call hllc3d_flux_dp(rL, vL, uL, wL, pL, rR, vR, uR, wR, pR, gamma, f1, f3, f2, f4, f5)
        dr(i, 1, k)  = dr(i, 1, k)  + inv_dy * f1
        dmx(i, 1, k) = dmx(i, 1, k) + inv_dy * f2
        dmy(i, 1, k) = dmy(i, 1, k) + inv_dy * f3
        dmz(i, 1, k) = dmz(i, 1, k) + inv_dy * f4
        den(i, 1, k) = den(i, 1, k) + inv_dy * f5
      end do
    end if
    do j = 1, ny - 1
      do i = 1, nx
        rL = density(i, j, k) + 0.5_dp * syr(i, j, k)
        pL = wp(i, j, k) + 0.5_dp * syp(i, j, k)
        okL = (0.5_dp - sign(0.5_dp, RHO_MIN_D - rL + 0.0_dp)) * &
              (0.5_dp - sign(0.5_dp, P_MIN_D   - pL + 0.0_dp))
        bL = 1.0_dp - okL
        rL = okL * rL + bL * density(i, j, k)
        uL = okL * (wu(i, j, k) + 0.5_dp * syu(i, j, k)) + bL * wu(i, j, k)
        vL = okL * (wv(i, j, k) + 0.5_dp * syv(i, j, k)) + bL * wv(i, j, k)
        wL = okL * (ww(i, j, k) + 0.5_dp * syw(i, j, k)) + bL * ww(i, j, k)
        pL = okL * pL + bL * wp(i, j, k)

        rR = density(i, j + 1, k) - 0.5_dp * syr(i, j + 1, k)
        pR = wp(i, j + 1, k) - 0.5_dp * syp(i, j + 1, k)
        okR = (0.5_dp - sign(0.5_dp, RHO_MIN_D - rR + 0.0_dp)) * &
              (0.5_dp - sign(0.5_dp, P_MIN_D   - pR + 0.0_dp))
        bR = 1.0_dp - okR
        rR = okR * rR + bR * density(i, j + 1, k)
        uR = okR * (wu(i, j + 1, k) - 0.5_dp * syu(i, j + 1, k)) + bR * wu(i, j + 1, k)
        vR = okR * (wv(i, j + 1, k) - 0.5_dp * syv(i, j + 1, k)) + bR * wv(i, j + 1, k)
        wR = okR * (ww(i, j + 1, k) - 0.5_dp * syw(i, j + 1, k)) + bR * ww(i, j + 1, k)
        pR = okR * pR + bR * wp(i, j + 1, k)

        rLs = max(1.0e-12_dp, rL); rRs = max(1.0e-12_dp, rR)
        pLs = max(1.0e-12_dp, pL); pRs = max(1.0e-12_dp, pR)
        cL = sqrt(gamma * pLs / rLs); cR = sqrt(gamma * pRs / rRs)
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
        wL_s = wtL + (1.0_dp - wtL - wtR) * wtM
        wR_s = 1.0_dp - wL_s
        rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL + wR_s * uR
        vK = wL_s * vL  + wR_s * vR;  wK = wL_s * wL + wR_s * wR
        pK = wL_s * pLs + wR_s * pRs; dK = wL_s * ddL + wR_s * ddR
        sK_raw = wL_s * sL + wR_s * sR
        sK = wL_s * min(0.0_dp, sL) + wR_s * max(0.0_dp, sR)
        inv_rK = 1.0_dp / rK
        eK = pK * inv_gm1 + 0.5_dp * rK * (vK * vK + uK * uK + wK * wK)
        fk1 = rK * vK; fk3 = fk1 * vK + pK; fk2 = fk1 * uK; fk4 = fk1 * wK; fk5 = (eK + pK) * vK
        sK_m = sign(max(1.0e-15_dp, abs(sK_raw - sM)), sK_raw - sM)
        cSK = rK * dK / sK_m
        eSK = eK * inv_rK + (sM - vK) * (sM + pK * inv_rK / dK)
        f1 = fk1 + sK * (cSK - rK)
        f2 = fk2 + sK * (cSK * uK - rK * uK)
        f3 = fk3 + sK * (cSK * sM - fk1)
        f4 = fk4 + sK * (cSK * wK - rK * wK)
        f5 = fk5 + sK * (cSK * eSK - eK)

        dr(i, j, k)      = dr(i, j, k)      - inv_dy * f1
        dmx(i, j, k)     = dmx(i, j, k)     - inv_dy * f2
        dmy(i, j, k)     = dmy(i, j, k)     - inv_dy * f3
        dmz(i, j, k)     = dmz(i, j, k)     - inv_dy * f4
        den(i, j, k)     = den(i, j, k)     - inv_dy * f5
        dr(i, j + 1, k)  = dr(i, j + 1, k)  + inv_dy * f1
        dmx(i, j + 1, k) = dmx(i, j + 1, k) + inv_dy * f2
        dmy(i, j + 1, k) = dmy(i, j + 1, k) + inv_dy * f3
        dmz(i, j + 1, k) = dmz(i, j + 1, k) + inv_dy * f4
        den(i, j + 1, k) = den(i, j + 1, k) + inv_dy * f5
      end do
    end do
    do i = 1, nx
      if (bc_y == EULER3D_BC_PERIODIC) then
        rL = density(i, ny, k) + 0.5_dp * syr(i, ny, k)
        uL = wu(i, ny, k) + 0.5_dp * syu(i, ny, k); vL = wv(i, ny, k) + 0.5_dp * syv(i, ny, k)
        wL = ww(i, ny, k) + 0.5_dp * syw(i, ny, k); pL = wp(i, ny, k) + 0.5_dp * syp(i, ny, k)
        if (rL <= RHO_MIN_D .or. pL <= P_MIN_D) then
          rL = density(i, ny, k); uL = wu(i, ny, k); vL = wv(i, ny, k)
          wL = ww(i, ny, k); pL = wp(i, ny, k)
        end if
        rR = density(i, 1, k) - 0.5_dp * syr(i, 1, k)
        uR = wu(i, 1, k) - 0.5_dp * syu(i, 1, k); vR = wv(i, 1, k) - 0.5_dp * syv(i, 1, k)
        wR = ww(i, 1, k) - 0.5_dp * syw(i, 1, k); pR = wp(i, 1, k) - 0.5_dp * syp(i, 1, k)
        if (rR <= RHO_MIN_D .or. pR <= P_MIN_D) then
          rR = density(i, 1, k); uR = wu(i, 1, k); vR = wv(i, 1, k)
          wR = ww(i, 1, k); pR = wp(i, 1, k)
        end if
      else
        rL = density(i, ny, k); uL = wu(i, ny, k); vL = wv(i, ny, k); wL = ww(i, ny, k); pL = wp(i, ny, k)
        rR = rL; uR = uL; wR = wL; pR = pL; vR = merge(-vL, vL, bc_y == EULER3D_BC_WALL)
      end if
      call hllc3d_flux_dp(rL, vL, uL, wL, pL, rR, vR, uR, wR, pR, gamma, f1, f3, f2, f4, f5)
      dr(i, ny, k)  = dr(i, ny, k)  - inv_dy * f1
      dmx(i, ny, k) = dmx(i, ny, k) - inv_dy * f2
      dmy(i, ny, k) = dmy(i, ny, k) - inv_dy * f3
      dmz(i, ny, k) = dmz(i, ny, k) - inv_dy * f4
      den(i, ny, k) = den(i, ny, k) - inv_dy * f5
      if (bc_y == EULER3D_BC_PERIODIC) then
        dr(i, 1, k)  = dr(i, 1, k)  + inv_dy * f1
        dmx(i, 1, k) = dmx(i, 1, k) + inv_dy * f2
        dmy(i, 1, k) = dmy(i, 1, k) + inv_dy * f3
        dmz(i, 1, k) = dmz(i, 1, k) + inv_dy * f4
        den(i, 1, k) = den(i, 1, k) + inv_dy * f5
      end if
    end do
  end subroutine euler3d_y_plane_dp

  !> Branch-free 0/1-weighted real64 Z-sweep on one j-row (preserves ascending k order).
  pure subroutine euler3d_z_row_dp(density, wu, wv, ww, wp, szr, szu, szv, szw, szp, &
       dr, dmx, dmy, dmz, den, nx, ny, nz, j, bc_z, gamma, inv_gm1, inv_dz)
    integer, intent(in) :: nx, ny, nz, j, bc_z
    real(dp), intent(in) :: gamma, inv_gm1, inv_dz
    real(dp), intent(in) :: density(nx, ny, nz), wu(nx, ny, nz), wv(nx, ny, nz)
    real(dp), intent(in) :: ww(nx, ny, nz), wp(nx, ny, nz)
    real(dp), intent(in) :: szr(nx, ny, nz), szu(nx, ny, nz), szv(nx, ny, nz)
    real(dp), intent(in) :: szw(nx, ny, nz), szp(nx, ny, nz)
    real(dp), intent(inout) :: dr(nx, ny, nz), dmx(nx, ny, nz), dmy(nx, ny, nz)
    real(dp), intent(inout) :: dmz(nx, ny, nz), den(nx, ny, nz)
    real(dp) :: rL, uL, vL, wL, pL, rR, uR, vR, wR, pR, okL, bL, okR, bR
    real(dp) :: rLs, rRs, pLs, pRs, cL, cR, sL, sR
    real(dp) :: ddL, ddR, denom, denom_s, w_den, sM
    real(dp) :: wtL, wtR, wtM, wL_s, wR_s
    real(dp) :: rK, uK, vK, wK, pK, dK, sK, sK_raw, inv_rK, eK
    real(dp) :: fk1, fk2, fk3, fk4, fk5, sK_m, cSK, eSK, f1, f2, f3, f4, f5
    integer :: i, k

    if (bc_z /= EULER3D_BC_PERIODIC) then
      do i = 1, nx
        rR = density(i, j, 1); uR = wu(i, j, 1); vR = wv(i, j, 1); wR = ww(i, j, 1); pR = wp(i, j, 1)
        rL = rR; uL = uR; vL = vR; pL = pR; wL = merge(-wR, wR, bc_z == EULER3D_BC_WALL)
        call hllc3d_flux_dp(rL, wL, uL, vL, pL, rR, wR, uR, vR, pR, gamma, f1, f4, f2, f3, f5)
        dr(i, j, 1)  = dr(i, j, 1)  + inv_dz * f1
        dmx(i, j, 1) = dmx(i, j, 1) + inv_dz * f2
        dmy(i, j, 1) = dmy(i, j, 1) + inv_dz * f3
        dmz(i, j, 1) = dmz(i, j, 1) + inv_dz * f4
        den(i, j, 1) = den(i, j, 1) + inv_dz * f5
      end do
    end if
    do k = 1, nz - 1
      do i = 1, nx
        rL = density(i, j, k) + 0.5_dp * szr(i, j, k)
        pL = wp(i, j, k) + 0.5_dp * szp(i, j, k)
        okL = (0.5_dp - sign(0.5_dp, RHO_MIN_D - rL + 0.0_dp)) * &
              (0.5_dp - sign(0.5_dp, P_MIN_D   - pL + 0.0_dp))
        bL = 1.0_dp - okL
        rL = okL * rL + bL * density(i, j, k)
        uL = okL * (wu(i, j, k) + 0.5_dp * szu(i, j, k)) + bL * wu(i, j, k)
        vL = okL * (wv(i, j, k) + 0.5_dp * szv(i, j, k)) + bL * wv(i, j, k)
        wL = okL * (ww(i, j, k) + 0.5_dp * szw(i, j, k)) + bL * ww(i, j, k)
        pL = okL * pL + bL * wp(i, j, k)

        rR = density(i, j, k + 1) - 0.5_dp * szr(i, j, k + 1)
        pR = wp(i, j, k + 1) - 0.5_dp * szp(i, j, k + 1)
        okR = (0.5_dp - sign(0.5_dp, RHO_MIN_D - rR + 0.0_dp)) * &
              (0.5_dp - sign(0.5_dp, P_MIN_D   - pR + 0.0_dp))
        bR = 1.0_dp - okR
        rR = okR * rR + bR * density(i, j, k + 1)
        uR = okR * (wu(i, j, k + 1) - 0.5_dp * szu(i, j, k + 1)) + bR * wu(i, j, k + 1)
        vR = okR * (wv(i, j, k + 1) - 0.5_dp * szv(i, j, k + 1)) + bR * wv(i, j, k + 1)
        wR = okR * (ww(i, j, k + 1) - 0.5_dp * szw(i, j, k + 1)) + bR * ww(i, j, k + 1)
        pR = okR * pR + bR * wp(i, j, k + 1)

        rLs = max(1.0e-12_dp, rL); rRs = max(1.0e-12_dp, rR)
        pLs = max(1.0e-12_dp, pL); pRs = max(1.0e-12_dp, pR)
        cL = sqrt(gamma * pLs / rLs); cR = sqrt(gamma * pRs / rRs)
        sL = min(wL - cL, wR - cR); sR = max(wL + cL, wR + cR)
        ddL = min(-1.0e-12_dp, sL - wL); ddR = max(1.0e-12_dp, sR - wR)
        denom = rLs * ddL - rRs * ddR
        denom_s = sign(max(1.0e-15_dp, abs(denom)), denom)
        w_den = 0.5_dp - sign(0.5_dp, 1.0e-15_dp - abs(denom) + 0.0_dp)
        sM = w_den * ((pRs - pLs + rLs * wL * ddL - rRs * wR * ddR) / denom_s) + &
             (1.0_dp - w_den) * (0.5_dp * (wL + wR))
        wtL = 0.5_dp + sign(0.5_dp, sL + 0.0_dp)
        wtR = (1.0_dp - wtL) * (0.5_dp + sign(0.5_dp, -sR + 0.0_dp))
        wtM = 0.5_dp + sign(0.5_dp, sM + 0.0_dp)
        wL_s = wtL + (1.0_dp - wtL - wtR) * wtM
        wR_s = 1.0_dp - wL_s
        rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL + wR_s * uR
        vK = wL_s * vL  + wR_s * vR;  wK = wL_s * wL + wR_s * wR
        pK = wL_s * pLs + wR_s * pRs; dK = wL_s * ddL + wR_s * ddR
        sK_raw = wL_s * sL + wR_s * sR
        sK = wL_s * min(0.0_dp, sL) + wR_s * max(0.0_dp, sR)
        inv_rK = 1.0_dp / rK
        eK = pK * inv_gm1 + 0.5_dp * rK * (wK * wK + uK * uK + vK * vK)
        fk1 = rK * wK; fk4 = fk1 * wK + pK; fk2 = fk1 * uK; fk3 = fk1 * vK; fk5 = (eK + pK) * wK
        sK_m = sign(max(1.0e-15_dp, abs(sK_raw - sM)), sK_raw - sM)
        cSK = rK * dK / sK_m
        eSK = eK * inv_rK + (sM - wK) * (sM + pK * inv_rK / dK)
        f1 = fk1 + sK * (cSK - rK)
        f2 = fk2 + sK * (cSK * uK - rK * uK)
        f3 = fk3 + sK * (cSK * vK - rK * vK)
        f4 = fk4 + sK * (cSK * sM - fk1)
        f5 = fk5 + sK * (cSK * eSK - eK)

        dr(i, j, k)      = dr(i, j, k)      - inv_dz * f1
        dmx(i, j, k)     = dmx(i, j, k)     - inv_dz * f2
        dmy(i, j, k)     = dmy(i, j, k)     - inv_dz * f3
        dmz(i, j, k)     = dmz(i, j, k)     - inv_dz * f4
        den(i, j, k)     = den(i, j, k)     - inv_dz * f5
        dr(i, j, k + 1)  = dr(i, j, k + 1)  + inv_dz * f1
        dmx(i, j, k + 1) = dmx(i, j, k + 1) + inv_dz * f2
        dmy(i, j, k + 1) = dmy(i, j, k + 1) + inv_dz * f3
        dmz(i, j, k + 1) = dmz(i, j, k + 1) + inv_dz * f4
        den(i, j, k + 1) = den(i, j, k + 1) + inv_dz * f5
      end do
    end do
    do i = 1, nx
      if (bc_z == EULER3D_BC_PERIODIC) then
        rL = density(i, j, nz) + 0.5_dp * szr(i, j, nz)
        uL = wu(i, j, nz) + 0.5_dp * szu(i, j, nz); vL = wv(i, j, nz) + 0.5_dp * szv(i, j, nz)
        wL = ww(i, j, nz) + 0.5_dp * szw(i, j, nz); pL = wp(i, j, nz) + 0.5_dp * szp(i, j, nz)
        if (rL <= RHO_MIN_D .or. pL <= P_MIN_D) then
          rL = density(i, j, nz); uL = wu(i, j, nz); vL = wv(i, j, nz)
          wL = ww(i, j, nz); pL = wp(i, j, nz)
        end if
        rR = density(i, j, 1) - 0.5_dp * szr(i, j, 1)
        uR = wu(i, j, 1) - 0.5_dp * szu(i, j, 1); vR = wv(i, j, 1) - 0.5_dp * szv(i, j, 1)
        wR = ww(i, j, 1) - 0.5_dp * szw(i, j, 1); pR = wp(i, j, 1) - 0.5_dp * szp(i, j, 1)
        if (rR <= RHO_MIN_D .or. pR <= P_MIN_D) then
          rR = density(i, j, 1); uR = wu(i, j, 1); vR = wv(i, j, 1)
          wR = ww(i, j, 1); pR = wp(i, j, 1)
        end if
      else
        rL = density(i, j, nz); uL = wu(i, j, nz); vL = wv(i, j, nz); wL = ww(i, j, nz); pL = wp(i, j, nz)
        rR = rL; uR = uL; vR = vL; pR = pL; wR = merge(-wL, wL, bc_z == EULER3D_BC_WALL)
      end if
      call hllc3d_flux_dp(rL, wL, uL, vL, pL, rR, wR, uR, vR, pR, gamma, f1, f4, f2, f3, f5)
      dr(i, j, nz)  = dr(i, j, nz)  - inv_dz * f1
      dmx(i, j, nz) = dmx(i, j, nz) - inv_dz * f2
      dmy(i, j, nz) = dmy(i, j, nz) - inv_dz * f3
      dmz(i, j, nz) = dmz(i, j, nz) - inv_dz * f4
      den(i, j, nz) = den(i, j, nz) - inv_dz * f5
      if (bc_z == EULER3D_BC_PERIODIC) then
        dr(i, j, 1)  = dr(i, j, 1)  + inv_dz * f1
        dmx(i, j, 1) = dmx(i, j, 1) + inv_dz * f2
        dmy(i, j, 1) = dmy(i, j, 1) + inv_dz * f3
        dmz(i, j, 1) = dmz(i, j, 1) + inv_dz * f4
        den(i, j, 1) = den(i, j, 1) + inv_dz * f5
      end if
    end do
  end subroutine euler3d_z_row_dp

  !> Evaluate 3D finite-volume MUSCL-HLLC divergence RHS (zero heap allocations).
  !> Uses unit-stride branch-free 0/1-weighted interior pencils so GCC 16 and
  !> LLVM Flang 22 auto-vectorize the real64 interactive solver while preserving
  !> exact conservation, octahedral symmetry, and serial-vs-host bit-identity.
  pure subroutine euler3d_rhs(sim, rho_a, mx_a, my_a, mz_a, en_a, dr, dmx, dmy, dmz, den)
    type(euler3d_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: rho_a(sim%nx, sim%ny, sim%nz), mx_a(sim%nx, sim%ny, sim%nz)
    real(dp), intent(in) :: my_a(sim%nx, sim%ny, sim%nz), mz_a(sim%nx, sim%ny, sim%nz)
    real(dp), intent(in) :: en_a(sim%nx, sim%ny, sim%nz)
    real(dp), intent(out) :: dr(sim%nx, sim%ny, sim%nz), dmx(sim%nx, sim%ny, sim%nz)
    real(dp), intent(out) :: dmy(sim%nx, sim%ny, sim%nz), dmz(sim%nx, sim%ny, sim%nz)
    real(dp), intent(out) :: den(sim%nx, sim%ny, sim%nz)
    integer :: i, j, k, nx, ny, nz
    real(dp) :: gm1, inv_gm1, th, rc, uc, vc, wc, pc, inv_dx, inv_dy, inv_dz

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    gm1 = sim%gamma - 1.0_dp
    inv_gm1 = 1.0_dp / gm1
    th = sim%lim_theta
    inv_dx = 1.0_dp / sim%dx
    inv_dy = 1.0_dp / sim%dy
    inv_dz = 1.0_dp / sim%dz

    associate (density => sim%wr, wu => sim%wu, wv => sim%wv, ww => sim%ww, &
         wp => sim%wp, bc_z => sim%bc_z, bc_y => sim%bc_y, bc_x => sim%bc_x, &
         sxr => sim%sxr, sxu => sim%sxu, sxv => sim%sxv, sxw => sim%sxw, &
         sxp => sim%sxp, syr => sim%syr, syu => sim%syu, syv => sim%syv, &
         syw => sim%syw, syp => sim%syp, szr => sim%szr, szu => sim%szu, &
         szv => sim%szv, szw => sim%szw, szp => sim%szp, gamma => sim%gamma)
    do concurrent (k = 1:nz) local(i,j,rc,uc,vc,wc,pc)
      do j = 1, ny
        do i = 1, nx
          rc = max(RHO_MIN_D, rho_a(i, j, k))
          uc = mx_a(i, j, k) / rc
          vc = my_a(i, j, k) / rc
          wc = mz_a(i, j, k) / rc
          pc = max(P_MIN_D, gm1 * (en_a(i, j, k) - 0.5_dp * rc * (uc * uc + vc * vc + wc * wc)))
          density(i, j, k) = rc; wu(i, j, k) = uc; wv(i, j, k) = vc
          ww(i, j, k) = wc; wp(i, j, k) = pc
        end do
      end do
    end do

    do concurrent (k = 1:nz)
      call euler3d_slopes_plane_dp(density, wu, wv, ww, wp, &
           sxr, sxu, sxv, sxw, sxp, syr, syu, syv, syw, syp, szr, szu, szv, szw, szp, &
           nx, ny, nz, k, bc_x, bc_y, bc_z, th)
    end do

    do concurrent (k = 1:nz)
      call euler3d_x_plane_dp(density, wu, wv, ww, wp, sxr, sxu, sxv, sxw, sxp, &
           dr, dmx, dmy, dmz, den, nx, ny, nz, k, bc_x, gamma, inv_gm1, inv_dx)
    end do

    do concurrent (k = 1:nz)
      call euler3d_y_plane_dp(density, wu, wv, ww, wp, syr, syu, syv, syw, syp, &
           dr, dmx, dmy, dmz, den, nx, ny, nz, k, bc_y, gamma, inv_gm1, inv_dy)
    end do

    do concurrent (j = 1:ny)
      call euler3d_z_row_dp(density, wu, wv, ww, wp, szr, szu, szv, szw, szp, &
           dr, dmx, dmy, dmz, den, nx, ny, nz, j, bc_z, gamma, inv_gm1, inv_dz)
    end do
    end associate
  end subroutine euler3d_rhs

  pure subroutine enforce_positivity_3d(sim, r_a, mx_a, my_a, mz_a, en_a)
    type(euler3d_sim_t), intent(inout) :: sim
    real(dp), intent(inout) :: r_a(sim%nx, sim%ny, sim%nz), mx_a(sim%nx, sim%ny, sim%nz)
    real(dp), intent(inout) :: my_a(sim%nx, sim%ny, sim%nz), mz_a(sim%nx, sim%ny, sim%nz)
    real(dp), intent(inout) :: en_a(sim%nx, sim%ny, sim%nz)
    integer :: i, j, k
    real(dp) :: gm1, rc, uc, vc, wc, ke, emin
    integer :: repairs(EULER3D_MAX_DIM), count_k, nx, ny, nz

    gm1 = sim%gamma - 1.0_dp
    nx = sim%nx; ny = sim%ny; nz = sim%nz
    do concurrent (k = 1:nz) local(i,j,count_k,rc,uc,vc,wc,ke,emin)
      count_k = 0
      do j = 1, ny
        do i = 1, nx
          if (r_a(i, j, k) < RHO_MIN_D) then
            r_a(i, j, k) = RHO_MIN_D
            count_k = count_k + 1
          end if
          rc = r_a(i, j, k)
          uc = mx_a(i, j, k) / rc
          vc = my_a(i, j, k) / rc
          wc = mz_a(i, j, k) / rc
          ke = 0.5_dp * rc * (uc * uc + vc * vc + wc * wc)
          emin = ke + P_MIN_D / gm1
          if (en_a(i, j, k) < emin) then
            en_a(i, j, k) = emin
            count_k = count_k + 1
          end if
        end do
      end do
      repairs(k) = count_k
    end do
    sim%floor_repairs = sim%floor_repairs + sum(repairs(1:nz))
  end subroutine enforce_positivity_3d

  pure real(dp) function max_inv_dt_3d(sim) result(smax)
    type(euler3d_sim_t), intent(in) :: sim
    integer :: i, j, k
    real(dp) :: gm1, rc, uc, vc, wc, pc, cs, s_c

    gm1 = sim%gamma - 1.0_dp
    smax = 0.0_dp
    do k = 1, sim%nz
      do j = 1, sim%ny
        do i = 1, sim%nx
          rc = max(RHO_MIN_D, sim%rho(i, j, k))
          uc = sim%mx(i, j, k) / rc
          vc = sim%my(i, j, k) / rc
          wc = sim%mz(i, j, k) / rc
          pc = max(P_MIN_D, gm1 * (sim%en(i, j, k) - 0.5_dp * rc * (uc * uc + vc * vc + wc * wc)))
          cs = sqrt(sim%gamma * pc / rc)
          s_c = (abs(uc) + cs) / sim%dx + (abs(vc) + cs) / sim%dy + (abs(wc) + cs) / sim%dz
          if (s_c > smax) smax = s_c
        end do
      end do
    end do
  end function max_inv_dt_3d

  pure subroutine step_ssprk2_3d(sim, dt)
    type(euler3d_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: dt

    call euler3d_rhs(sim, sim%rho, sim%mx, sim%my, sim%mz, sim%en, &
         sim%fr, sim%fmx, sim%fmy, sim%fmz, sim%fen)
    sim%rho1 = sim%rho + dt * sim%fr
    sim%mx1  = sim%mx  + dt * sim%fmx
    sim%my1  = sim%my  + dt * sim%fmy
    sim%mz1  = sim%mz  + dt * sim%fmz
    sim%en1  = sim%en  + dt * sim%fen
    call enforce_positivity_3d(sim, sim%rho1, sim%mx1, sim%my1, sim%mz1, sim%en1)

    call euler3d_rhs(sim, sim%rho1, sim%mx1, sim%my1, sim%mz1, sim%en1, &
         sim%fr, sim%fmx, sim%fmy, sim%fmz, sim%fen)
    sim%rho = 0.5_dp * (sim%rho + sim%rho1 + dt * sim%fr)
    sim%mx  = 0.5_dp * (sim%mx  + sim%mx1  + dt * sim%fmx)
    sim%my  = 0.5_dp * (sim%my  + sim%my1  + dt * sim%fmy)
    sim%mz  = 0.5_dp * (sim%mz  + sim%mz1  + dt * sim%fmz)
    sim%en  = 0.5_dp * (sim%en  + sim%en1  + dt * sim%fen)
    call enforce_positivity_3d(sim, sim%rho, sim%mx, sim%my, sim%mz, sim%en)

    sim%sim_time = sim%sim_time + dt
    sim%step_count = sim%step_count + 1
  end subroutine step_ssprk2_3d

  !> Refresh volumetric emission (vis) and thermal-Mach tint (vis_tint) in [0, 1].
  pure subroutine euler3d_update_vis(sim)
    type(euler3d_sim_t), intent(inout) :: sim
    integer :: i, j, k, nx, ny, nz, im, ip, jm, jp, km, kp
    real(dp) :: gm1, drdx, drdy, drdz, gmag, gmax, rmin, rmax, mmax
    real(dp) :: rc, uc, vc, wc, pc, cs, mach, val, t_val

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    if (nx < 2 .or. ny < 2 .or. nz < 2) return
    gm1 = sim%gamma - 1.0_dp
    gmax = 1.0e-12_dp
    rmin = minval(sim%rho); rmax = max(rmin + 1.0e-6_dp, maxval(sim%rho))
    mmax = 0.5_dp

    do k = 1, nz
      km = max(1, k - 1); kp = min(nz, k + 1)
      do j = 1, ny
        jm = max(1, j - 1); jp = min(ny, j + 1)
        do i = 1, nx
          im = max(1, i - 1); ip = min(nx, i + 1)
          drdx = (sim%rho(ip, j, k) - sim%rho(im, j, k)) / max(sim%dx, real(ip - im, dp) * sim%dx)
          drdy = (sim%rho(i, jp, k) - sim%rho(i, jm, k)) / max(sim%dy, real(jp - jm, dp) * sim%dy)
          drdz = (sim%rho(i, j, kp) - sim%rho(i, j, km)) / max(sim%dz, real(kp - km, dp) * sim%dz)
          gmag = sqrt(drdx * drdx + drdy * drdy + drdz * drdz)
          sim%wr(i, j, k) = gmag
          if (gmag > gmax) gmax = gmag

          rc = max(RHO_MIN_D, sim%rho(i, j, k))
          uc = sim%mx(i, j, k) / rc; vc = sim%my(i, j, k) / rc; wc = sim%mz(i, j, k) / rc
          pc = max(P_MIN_D, gm1 * (sim%en(i, j, k) - 0.5_dp * rc * (uc * uc + vc * vc + wc * wc)))
          cs = sqrt(sim%gamma * pc / rc)
          mach = sqrt(uc * uc + vc * vc + wc * wc) / max(1.0e-12_dp, cs)
          sim%wp(i, j, k) = mach
          sim%wu(i, j, k) = pc
          if (mach > mmax) mmax = mach
        end do
      end do
    end do

    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          if (sim%view_mode == EULER3D_VIEW_DENSITY) then
            val = (sim%rho(i, j, k) - rmin) / (rmax - rmin)
          else if (sim%view_mode == EULER3D_VIEW_MACH) then
            val = min(1.0_dp, sim%wp(i, j, k) / max(1.0_dp, mmax))
          else
            ! Pure 3D Optical Schlieren shell (zero background fog in uniform supersonic zones).
            val = 1.0_dp - exp(-4.5_dp * sim%wr(i, j, k) / gmax)
            val = max(0.0_dp, (val - 0.10_dp) / 0.90_dp)
          end if
          t_val = min(1.0_dp, 0.60_dp * (sim%wp(i, j, k) / max(1.0_dp, mmax)) + &
                              0.40_dp * min(1.0_dp, log(1.0_dp + sim%wu(i, j, k)) / 4.0_dp))
          sim%vis(i, j, k) = real(max(0.0_dp, min(1.0_dp, val)), sp)
          sim%vis_tint(i, j, k) = real(max(0.0_dp, min(1.0_dp, t_val)), sp)
        end do
      end do
    end do
  end subroutine euler3d_update_vis

  !> Advance one adaptive 3D CFL substep.
  pure subroutine euler3d_step_cfl(sim, dt_used, dt_max)
    type(euler3d_sim_t), intent(inout) :: sim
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
    smax = max_inv_dt_3d(sim)
    if (smax > 1.0e-12_dp) then
      dt_cfl = sim%cfl / max(1.0e-12_dp, smax)
    else
      dt_cfl = sim%cfl * min(sim%dx, min(sim%dy, sim%dz))
    end if
    dt_used = dt_cfl
    if (present(dt_max)) dt_used = min(dt_cfl, dt_max)
    call step_ssprk2_3d(sim, dt_used)
    if (sim%auto_orbit) sim%cam_yaw = modulo(sim%cam_yaw + 0.018_sp, 2.0_sp * PI_SP)
    call euler3d_update_vis(sim)
  end subroutine euler3d_step_cfl

  !> Advance the 3D Euler solver by exact physical interval dt_target via CFL substeps.
  pure subroutine euler3d_step(sim, dt_target)
    type(euler3d_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: dt_target
    integer, parameter :: MAX_SUB = 256
    real(dp) :: rem, smax, dt_sub
    integer :: sub

    if (.not. ieee_is_finite(dt_target)) return
    if (dt_target <= 0.0_dp) return
    rem = dt_target
    do sub = 1, MAX_SUB
      if (rem <= 1.0e-12_dp) exit
      smax = max_inv_dt_3d(sim)
      if (smax > 1.0e-12_dp) then
        dt_sub = min(rem, sim%cfl / max(1.0e-12_dp, smax))
      else
        dt_sub = rem
      end if
      call step_ssprk2_3d(sim, dt_sub)
      rem = rem - dt_sub
    end do
    if (sim%auto_orbit) sim%cam_yaw = modulo(sim%cam_yaw + 0.022_sp, 2.0_sp * PI_SP)
    call euler3d_update_vis(sim)
  end subroutine euler3d_step

  pure subroutine euler3d_orbit(sim, dyaw, dpitch)
    type(euler3d_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: dyaw, dpitch
    sim%cam_yaw = modulo(sim%cam_yaw + dyaw, 2.0_sp * PI_SP)
    sim%cam_pitch = max(-1.35_sp, min(1.35_sp, sim%cam_pitch + dpitch))
  end subroutine euler3d_orbit

  pure subroutine euler3d_zoom(sim, factor)
    type(euler3d_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: factor
    if (ieee_is_finite(factor)) then
      if (factor > 0.0_sp) then
        sim%cam_dist = max(1.85_sp, min(5.50_sp, sim%cam_dist * factor))
      end if
    end if
  end subroutine euler3d_zoom

  pure subroutine euler3d_set_cutaway(sim, axis, pos)
    type(euler3d_sim_t), intent(inout) :: sim
    integer, intent(in) :: axis
    real(sp), intent(in), optional :: pos
    sim%cut_axis = max(0, min(3, axis))
    if (present(pos)) then
      if (ieee_is_finite(pos)) sim%cut_pos = max(-0.85_sp, min(0.85_sp, pos))
    end if
  end subroutine euler3d_set_cutaway

  pure subroutine euler3d_set_view(sim, vmode)
    type(euler3d_sim_t), intent(inout) :: sim
    integer, intent(in) :: vmode
    if (vmode >= EULER3D_VIEW_SCHLIEREN .and. vmode <= EULER3D_VIEW_MACH) then
      sim%view_mode = vmode
      if (allocated(sim%vis)) call euler3d_update_vis(sim)
    end if
  end subroutine euler3d_set_view

  !> Exact double-precision pairwise diagnostics + spherical shock-shell radius.
  subroutine euler3d_diagnostics(sim, dg)
    type(euler3d_sim_t), intent(in) :: sim
    type(euler3d_diag_t), intent(out) :: dg
    integer :: i, j, k, nx, ny, nz
    real(dp) :: gm1, dvol, rc, uc, vc, wc, pc, cs, mach, x, y, z, rad, w_r, rw_sum, w_sum
    real(dp) :: row_m(EULER3D_MAX_DIM), row_px(EULER3D_MAX_DIM), row_py(EULER3D_MAX_DIM)
    real(dp) :: row_pz(EULER3D_MAX_DIM), row_e(EULER3D_MAX_DIM)
    real(dp) :: col_m(EULER3D_MAX_DIM), col_px(EULER3D_MAX_DIM), col_py(EULER3D_MAX_DIM)
    real(dp) :: col_pz(EULER3D_MAX_DIM), col_e(EULER3D_MAX_DIM)
    real(dp) :: sl_m(EULER3D_MAX_DIM), sl_px(EULER3D_MAX_DIM), sl_py(EULER3D_MAX_DIM)
    real(dp) :: sl_pz(EULER3D_MAX_DIM), sl_e(EULER3D_MAX_DIM)

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    gm1 = sim%gamma - 1.0_dp
    dvol = sim%dx * sim%dy * sim%dz
    dg = euler3d_diag_t()
    dg%min_rho = 1.0e30_dp; dg%max_rho = -1.0e30_dp
    dg%min_p = 1.0e30_dp; dg%max_p = -1.0e30_dp
    dg%floor_repairs = sim%floor_repairs
    rw_sum = 0.0_dp; w_sum = 0.0_dp

    do k = 1, nz
      z = (real(k, dp) - 0.5_dp) * sim%dz - 0.5_dp * sim%lz
      do j = 1, ny
        y = (real(j, dp) - 0.5_dp) * sim%dy - 0.5_dp * sim%ly
        do i = 1, nx
          x = (real(i, dp) - 0.5_dp) * sim%dx - 0.5_dp * sim%lx
          rc = sim%rho(i, j, k)
          uc = sim%mx(i, j, k) / max(RHO_MIN_D, rc)
          vc = sim%my(i, j, k) / max(RHO_MIN_D, rc)
          wc = sim%mz(i, j, k) / max(RHO_MIN_D, rc)
          pc = gm1 * (sim%en(i, j, k) - 0.5_dp * rc * (uc * uc + vc * vc + wc * wc))
          cs = sqrt(sim%gamma * max(P_MIN_D, pc) / max(RHO_MIN_D, rc))
          mach = sqrt(uc * uc + vc * vc + wc * wc) / max(1.0e-12_dp, cs)
          if (rc < dg%min_rho) dg%min_rho = rc
          if (rc > dg%max_rho) dg%max_rho = rc
          if (pc < dg%min_p) dg%min_p = pc
          if (pc > dg%max_p) dg%max_p = pc
          if (mach > dg%max_mach) dg%max_mach = mach
          if (rc > 1.25_dp) then
            rad = sqrt(x * x + y * y + z * z)
            w_r = (rc - 1.0_dp)**4
            rw_sum = rw_sum + rad * w_r
            w_sum = w_sum + w_r
          end if
          row_m(i)  = rc * dvol
          row_px(i) = sim%mx(i, j, k) * dvol
          row_py(i) = sim%my(i, j, k) * dvol
          row_pz(i) = sim%mz(i, j, k) * dvol
          row_e(i)  = sim%en(i, j, k) * dvol
        end do
        col_m(j)  = pairwise_sum_dp(row_m, 1, nx)
        col_px(j) = pairwise_sum_dp(row_px, 1, nx)
        col_py(j) = pairwise_sum_dp(row_py, 1, nx)
        col_pz(j) = pairwise_sum_dp(row_pz, 1, nx)
        col_e(j)  = pairwise_sum_dp(row_e, 1, nx)
      end do
      sl_m(k)  = pairwise_sum_dp(col_m, 1, ny)
      sl_px(k) = pairwise_sum_dp(col_px, 1, ny)
      sl_py(k) = pairwise_sum_dp(col_py, 1, ny)
      sl_pz(k) = pairwise_sum_dp(col_pz, 1, ny)
      sl_e(k)  = pairwise_sum_dp(col_e, 1, ny)
    end do

    dg%mass   = pairwise_sum_dp(sl_m, 1, nz)
    dg%mom_x  = pairwise_sum_dp(sl_px, 1, nz)
    dg%mom_y  = pairwise_sum_dp(sl_py, 1, nz)
    dg%mom_z  = pairwise_sum_dp(sl_pz, 1, nz)
    dg%energy = pairwise_sum_dp(sl_e, 1, nz)
    if (w_sum > 1.0e-12_dp) dg%shock_radius = rw_sum / max(1.0e-12_dp, w_sum)
  end subroutine euler3d_diagnostics

  pure integer(i64) function euler3d_checksum(sim) result(ck)
    type(euler3d_sim_t), intent(in) :: sim
    integer :: k
    ck = 0_i64
    if (.not. allocated(sim%rho)) return
    do k = 1, sim%nz
      ck = bit_checksum_dp(sim%rho(:, :, k), ck)
    end do
  end function euler3d_checksum

  !---------------------------------------------------------------------------
  ! Volumetric 3D Schlieren / Mach Raymarcher (plain host loops for GPU safety)
  !---------------------------------------------------------------------------

  pure subroutine ray_box_e3d(ro, rd, t_near, t_far, hit)
    real(sp), intent(in) :: ro(3), rd(3)
    real(sp), intent(out) :: t_near, t_far
    logical, intent(out) :: hit
    real(sp) :: inv_d, rd_safe, t1, t2, tmin, tmax
    integer :: a

    t_near = -1.0e30_sp; t_far = 1.0e30_sp; hit = .false.
    do a = 1, 3
      if (abs(rd(a)) < 1.0e-7_sp) then
        if (ro(a) < -1.0_sp .or. ro(a) > 1.0_sp) return
      else
        rd_safe = merge(rd(a), 1.0_sp, abs(rd(a)) >= 1.0e-7_sp)
        inv_d = 1.0_sp / rd_safe
        t1 = (-1.0_sp - ro(a)) * inv_d
        t2 = (1.0_sp - ro(a)) * inv_d
        tmin = min(t1, t2); tmax = max(t1, t2)
        if (tmin > t_near) t_near = tmin
        if (tmax < t_far) t_far = tmax
        if (t_near > t_far) return
      end if
    end do
    hit = (t_far > max(0.0_sp, t_near))
  end subroutine ray_box_e3d

  pure subroutine clip_cutaway_e3d(ro, rd, cut_axis, cut_pos, t_near, t_far, hit, hit_cut)
    real(sp), intent(in) :: ro(3), rd(3), cut_pos
    integer, intent(in) :: cut_axis
    real(sp), intent(inout) :: t_near, t_far
    logical, intent(inout) :: hit
    logical, intent(out) :: hit_cut
    real(sp) :: r_o, r_d, rd_safe, t_cut

    hit_cut = .false.
    if (.not. hit .or. cut_axis < 1 .or. cut_axis > 3) return
    r_o = ro(cut_axis); r_d = rd(cut_axis)
    if (abs(r_d) < 1.0e-7_sp) then
      if (r_o > cut_pos) hit = .false.
      return
    end if
    rd_safe = merge(r_d, 1.0_sp, abs(r_d) >= 1.0e-7_sp)
    t_cut = (cut_pos - r_o) / rd_safe
    if (r_d < 0.0_sp) then
      if (t_cut > t_near) then
        t_near = t_cut; hit_cut = .true.
      end if
    else
      if (t_cut < t_far) t_far = t_cut
    end if
    if (t_near >= t_far) then
      hit = .false.; hit_cut = .false.
    end if
  end subroutine clip_cutaway_e3d

  pure subroutine sample_e3d_trilin(v1, v2, nx, ny, nz, p, o1, o2)
    integer, intent(in) :: nx, ny, nz
    real(sp), intent(in) :: v1(nx, ny, nz), v2(nx, ny, nz), p(3)
    real(sp), intent(out) :: o1, o2
    real(sp) :: gx, gy, gz, fx, fy, fz, mx, my, mz
    real(sp) :: w000, w100, w010, w110, w001, w101, w011, w111
    integer :: i0, j0, k0, i1, j1, k1

    gx = max(1.0_sp, min(real(nx, sp), 0.5_sp * (p(1) + 1.0_sp) * real(nx - 1, sp) + 1.0_sp))
    gy = max(1.0_sp, min(real(ny, sp), 0.5_sp * (p(2) + 1.0_sp) * real(ny - 1, sp) + 1.0_sp))
    gz = max(1.0_sp, min(real(nz, sp), 0.5_sp * (p(3) + 1.0_sp) * real(nz - 1, sp) + 1.0_sp))
    i0 = min(nx - 1, max(1, int(gx))); i1 = i0 + 1
    j0 = min(ny - 1, max(1, int(gy))); j1 = j0 + 1
    k0 = min(nz - 1, max(1, int(gz))); k1 = k0 + 1
    fx = gx - real(i0, sp); mx = 1.0_sp - fx
    fy = gy - real(j0, sp); my = 1.0_sp - fy
    fz = gz - real(k0, sp); mz = 1.0_sp - fz
    w000 = mx * my * mz; w100 = fx * my * mz; w010 = mx * fy * mz; w110 = fx * fy * mz
    w001 = mx * my * fz; w101 = fx * my * fz; w011 = mx * fy * fz; w111 = fx * fy * fz
    o1 = w000 * v1(i0, j0, k0) + w100 * v1(i1, j0, k0) + w010 * v1(i0, j1, k0) + w110 * v1(i1, j1, k0) + &
         w001 * v1(i0, j0, k1) + w101 * v1(i1, j0, k1) + w011 * v1(i0, j1, k1) + w111 * v1(i1, j1, k1)
    o2 = w000 * v2(i0, j0, k0) + w100 * v2(i1, j0, k0) + w010 * v2(i0, j1, k0) + w110 * v2(i1, j1, k0) + &
         w001 * v2(i0, j0, k1) + w101 * v2(i1, j0, k1) + w011 * v2(i0, j1, k1) + w111 * v2(i1, j1, k1)
  end subroutine sample_e3d_trilin

  pure subroutine cam_basis_e3d(yaw, pitch, dist, cam_pos, fwd, right, up)
    real(sp), intent(in) :: yaw, pitch, dist
    real(sp), intent(out) :: cam_pos(3), fwd(3), right(3), up(3)
    real(sp) :: cy, sy, cp, sp_v, rlen

    cy = cos(yaw); sy = sin(yaw)
    cp = cos(pitch); sp_v = sin(pitch)
    cam_pos = [dist * cp * cy, dist * cp * sy, dist * sp_v]
    fwd = [-cp * cy, -cp * sy, -sp_v]
    right = [fwd(2), -fwd(1), 0.0_sp]
    rlen = sqrt(right(1) * right(1) + right(2) * right(2))
    if (rlen > 1.0e-6_sp) then
      right = right / max(1.0e-6_sp, rlen)
    else
      right = [1.0_sp, 0.0_sp, 0.0_sp]
    end if
    up = [right(2) * fwd(3) - right(3) * fwd(2), &
          right(3) * fwd(1) - right(1) * fwd(3), &
          right(1) * fwd(2) - right(2) * fwd(1)]
  end subroutine cam_basis_e3d

  pure real(sp) function box_edge_e3d(p) result(eg)
    real(sp), intent(in) :: p(3)
    integer :: nf
    nf = 0
    if (abs(p(1)) > 0.976_sp) nf = nf + 1
    if (abs(p(2)) > 0.976_sp) nf = nf + 1
    if (abs(p(3)) > 0.976_sp) nf = nf + 1
    eg = merge(0.18_sp, 0.0_sp, nf >= 2)
  end function box_edge_e3d

  pure subroutine euler3d_render_scalar(sim, out_f, out_w, out_h)
    type(euler3d_sim_t), intent(in) :: sim
    integer, intent(in) :: out_w, out_h
    real(sp), intent(out) :: out_f(out_w, out_h)
    integer, parameter :: N_STEPS = 44
    real(sp) :: cam_pos(3), fwd(3), right(3), up(3), aspect, fov_s
    real(sp) :: u_ndc, v_ndc, rd(3), rlen, t_near, t_far, t0, ds, jitter, t
    real(sp) :: p(3), dens, tint, alpha, acc, trans, edge_v
    logical :: hit, hit_cut
    integer :: px, py, nx, ny, nz, stp

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    if (nx <= 0 .or. ny <= 0 .or. nz <= 0) then
      out_f = 0.0_sp; return
    end if
    call cam_basis_e3d(sim%cam_yaw, sim%cam_pitch, sim%cam_dist, cam_pos, fwd, right, up)
    aspect = real(out_w, sp) / real(max(1, out_h), sp)
    fov_s = 0.62_sp

    do py = 1, out_h
      do px = 1, out_w
        u_ndc = (2.0_sp * (real(px, sp) - 0.5_sp) / real(out_w, sp) - 1.0_sp) * aspect * fov_s
        v_ndc = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(out_h, sp)) * fov_s
        rd = fwd + u_ndc * right + v_ndc * up
        rlen = sqrt(rd(1) * rd(1) + rd(2) * rd(2) + rd(3) * rd(3))
        rd = rd / max(1.0e-7_sp, rlen)

        call ray_box_e3d(cam_pos, rd, t_near, t_far, hit)
        if (hit .and. sim%cut_axis >= 1 .and. sim%cut_axis <= 3) then
          call clip_cutaway_e3d(cam_pos, rd, sim%cut_axis, sim%cut_pos, t_near, t_far, hit, hit_cut)
        else
          hit_cut = .false.
        end if
        if (.not. hit) then
          out_f(px, py) = 0.0_sp
        else
          t0 = max(0.0_sp, t_near)
          ds = (t_far - t0) / real(N_STEPS, sp)
          jitter = real(modulo(px * 37 + py * 17, 16), sp) / 16.0_sp
          acc = 0.0_sp; trans = 1.0_sp; edge_v = 0.0_sp
          if (sim%show_box) then
            edge_v = max(box_edge_e3d(cam_pos + t0 * rd), box_edge_e3d(cam_pos + t_far * rd) * 0.55_sp)
          end if
          if (hit_cut) then
            call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, cam_pos + (t0 + 0.002_sp) * rd, dens, tint)
            if (dens > 0.04_sp) then
              acc = acc + 0.60_sp * dens
              trans = trans * (1.0_sp - 0.40_sp * dens)
            end if
          end if
          do stp = 0, N_STEPS - 1
            if (trans < 0.03_sp) exit
            t = t0 + (real(stp, sp) + jitter) * ds
            if (t >= t_far) exit
            p = cam_pos + t * rd
            call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, p, dens, tint)
            if (dens > 0.05_sp) then
              alpha = 1.0_sp - exp(-3.4_sp * dens * ds)
              acc = acc + trans * alpha * (0.55_sp + 0.55_sp * dens + 0.25_sp * tint)
              trans = trans * (1.0_sp - alpha)
            end if
          end do
          out_f(px, py) = max(0.0_sp, min(1.0_sp, acc + trans * edge_v))
        end if
      end do
    end do
  end subroutine euler3d_render_scalar

  !> Direct 24-bit RGB 3D Optical Schlieren + hot-core shock-shell raymarcher.
  pure subroutine euler3d_render_rgb(sim, lut, display_profile, rgb, out_w, out_h)
    type(euler3d_sim_t), intent(in) :: sim
    type(palette_lut_t), intent(in) :: lut
    integer, intent(in) :: display_profile, out_w, out_h
    integer, intent(out) :: rgb(3, out_w, out_h)
    integer, parameter :: N_STEPS = 48
    real(sp), parameter :: LDIR(3) = [0.5145_sp, 0.5145_sp, 0.6860_sp]
    real(sp) :: cam_pos(3), fwd(3), right(3), up(3), aspect, fov_s
    real(sp) :: u_ndc, v_ndc, rd(3), rlen, t_near, t_far, t0, ds, jitter, t
    real(sp) :: p(3), p_lit(3), dens, tint, d_lit, t_lit, shade, alpha, trans, edge_v
    real(sp) :: acc_r, acc_g, acc_b, er, eg, eb, lum, w_hi
    real(sp) :: eps_g, dxp, dxm, dyp, dym, dzp, dzm, t_dum, nrm(3), gmag, hdir(3), hlen
    real(sp) :: ndotl, ndoth, spec, fres, surf_w
    integer :: px, py, nx, ny, nz, idx, r_i, g_i, b_i, stp
    logical :: hit, hit_cut

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    if (nx <= 0 .or. ny <= 0 .or. nz <= 0) then
      rgb = 0; return
    end if
    call cam_basis_e3d(sim%cam_yaw, sim%cam_pitch, sim%cam_dist, cam_pos, fwd, right, up)
    aspect = real(out_w, sp) / real(max(1, out_h), sp)
    fov_s = 0.62_sp

    do py = 1, out_h
      do px = 1, out_w
        u_ndc = (2.0_sp * (real(px, sp) - 0.5_sp) / real(out_w, sp) - 1.0_sp) * aspect * fov_s
        v_ndc = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(out_h, sp)) * fov_s
        rd = fwd + u_ndc * right + v_ndc * up
        rlen = sqrt(rd(1) * rd(1) + rd(2) * rd(2) + rd(3) * rd(3))
        rd = rd / max(1.0e-7_sp, rlen)

        call ray_box_e3d(cam_pos, rd, t_near, t_far, hit)
        if (hit .and. sim%cut_axis >= 1 .and. sim%cut_axis <= 3) then
          call clip_cutaway_e3d(cam_pos, rd, sim%cut_axis, sim%cut_pos, t_near, t_far, hit, hit_cut)
        else
          hit_cut = .false.
        end if

        if (.not. hit) then
          rgb(1, px, py) = 3; rgb(2, px, py) = 5; rgb(3, px, py) = 10
        else
          t0 = max(0.0_sp, t_near)
          ds = (t_far - t0) / real(N_STEPS, sp)
          jitter = real(modulo(px * 37 + py * 17, 16), sp) / 16.0_sp
          acc_r = 0.0_sp; acc_g = 0.0_sp; acc_b = 0.0_sp; trans = 1.0_sp
          edge_v = 0.0_sp
          if (sim%show_box) then
            edge_v = max(box_edge_e3d(cam_pos + t0 * rd), box_edge_e3d(cam_pos + t_far * rd) * 0.55_sp)
          end if

          if (hit_cut) then
            call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, cam_pos + (t0 + 0.002_sp) * rd, dens, tint)
            if (dens > 0.03_sp) then
              idx = max(0, min(255, nint(max(0.0_sp, min(1.0_sp, 0.30_sp + 0.70_sp * dens)) * 255.0_sp)))
              acc_r = acc_r + 0.65_sp * dens * (real(lut%rgb(1, idx), sp) / 255.0_sp)
              acc_g = acc_g + 0.65_sp * dens * (real(lut%rgb(2, idx), sp) / 255.0_sp)
              acc_b = acc_b + 0.65_sp * dens * (real(lut%rgb(3, idx), sp) / 255.0_sp)
              trans = trans * (1.0_sp - 0.38_sp * dens)
            end if
          end if

          do stp = 0, N_STEPS - 1
            if (trans < 0.025_sp) exit
            t = t0 + (real(stp, sp) + jitter) * ds
            if (t >= t_far) exit
            p = cam_pos + t * rd
            call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, p, dens, tint)
            if (dens > 0.055_sp) then
              p_lit = p + 0.14_sp * LDIR
              if (maxval(abs(p_lit)) <= 1.0_sp) then
                call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, p_lit, d_lit, t_lit)
              else
                d_lit = 0.0_sp
              end if
              shade = 0.40_sp + 0.74_sp * exp(-2.2_sp * d_lit)
              spec = 0.0_sp; fres = 0.0_sp
              if (dens > 0.085_sp) then
                eps_g = 2.0_sp / real(max(nx, max(ny, nz)), sp)
                call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, [min(1.0_sp, p(1) + eps_g), p(2), p(3)], dxp, t_dum)
                call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, [max(-1.0_sp, p(1) - eps_g), p(2), p(3)], dxm, t_dum)
                call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, [p(1), min(1.0_sp, p(2) + eps_g), p(3)], dyp, t_dum)
                call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, [p(1), max(-1.0_sp, p(2) - eps_g), p(3)], dym, t_dum)
                call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, [p(1), p(2), min(1.0_sp, p(3) + eps_g)], dzp, t_dum)
                call sample_e3d_trilin(sim%vis, sim%vis_tint, nx, ny, nz, [p(1), p(2), max(-1.0_sp, p(3) - eps_g)], dzm, t_dum)
                nrm = [dxm - dxp, dym - dyp, dzm - dzp]
                gmag = sqrt(nrm(1) * nrm(1) + nrm(2) * nrm(2) + nrm(3) * nrm(3))
                if (gmag > 0.025_sp) then
                  nrm = nrm / gmag
                  surf_w = min(1.0_sp, (gmag - 0.025_sp) / 0.22_sp)
                  ndotl = max(0.0_sp, nrm(1) * LDIR(1) + nrm(2) * LDIR(2) + nrm(3) * LDIR(3))
                  shade = shade * (1.0_sp - 0.34_sp * surf_w + 0.62_sp * surf_w * ndotl)
                  hdir = LDIR - rd
                  hlen = sqrt(max(1.0e-7_sp, hdir(1) * hdir(1) + hdir(2) * hdir(2) + hdir(3) * hdir(3)))
                  ndoth = max(0.0_sp, (nrm(1) * hdir(1) + nrm(2) * hdir(2) + nrm(3) * hdir(3)) / hlen)
                  spec = surf_w * 0.38_sp * (ndoth ** 20)
                  fres = surf_w * 0.30_sp * ((1.0_sp - min(1.0_sp, abs(nrm(1) * rd(1) + nrm(2) * rd(2) + nrm(3) * rd(3)))) ** 3)
                end if
              end if
              alpha = 1.0_sp - exp(-3.5_sp * dens * ds)
              idx = max(0, min(255, nint(max(0.0_sp, min(1.0_sp, 0.18_sp + 0.82_sp * max(dens, tint))) * 255.0_sp)))
              er = real(lut%rgb(1, idx), sp) / 255.0_sp
              eg = real(lut%rgb(2, idx), sp) / 255.0_sp
              eb = real(lut%rgb(3, idx), sp) / 255.0_sp
              ! Incandescent shock-shell highlight where gradient & Mach peak together + Phong/Fresnel.
              w_hi = max(0.0_sp, (dens * tint - 0.20_sp) * 0.90_sp)
              er = min(1.0_sp, er * shade + w_hi * 0.65_sp + spec * 0.95_sp + fres * 0.45_sp)
              eg = min(1.0_sp, eg * shade + w_hi * 0.55_sp + spec * 0.88_sp + fres * 0.32_sp)
              eb = min(1.0_sp, eb * shade + w_hi * 0.45_sp + spec * 0.72_sp + fres * 0.52_sp)
              acc_r = acc_r + trans * alpha * er * 1.45_sp
              acc_g = acc_g + trans * alpha * eg * 1.45_sp
              acc_b = acc_b + trans * alpha * eb * 1.45_sp
              trans = trans * (1.0_sp - alpha)
            end if
          end do

          acc_r = acc_r + trans * (0.012_sp + edge_v * 0.45_sp)
          acc_g = acc_g + trans * (0.020_sp + edge_v * 0.65_sp)
          acc_b = acc_b + trans * (0.039_sp + edge_v * 0.90_sp)
          r_i = max(0, min(255, nint(acc_r * 255.0_sp)))
          g_i = max(0, min(255, nint(acc_g * 255.0_sp)))
          b_i = max(0, min(255, nint(acc_b * 255.0_sp)))
          if (display_profile == DISPLAY_CRT) then
            if (mod(py, 2) == 0) then
              r_i = nint(0.84_sp * real(r_i, sp))
              g_i = nint(0.84_sp * real(g_i, sp))
              b_i = nint(0.84_sp * real(b_i, sp))
            end if
          else if (display_profile == DISPLAY_VECTOR) then
            lum = max(real(r_i, sp), max(real(g_i, sp), real(b_i, sp))) / 255.0_sp
            r_i = max(0, min(255, nint(real(r_i, sp) * (0.45_sp + 0.75_sp * lum))))
            g_i = max(0, min(255, nint(real(g_i, sp) * (0.45_sp + 0.75_sp * lum))))
            b_i = max(0, min(255, nint(real(b_i, sp) * (0.45_sp + 0.75_sp * lum))))
          else if (display_profile == DISPLAY_LCD) then
            r_i = min(255, nint(255.0_sp * (0.85_sp * (real(r_i, sp) / 255.0_sp)**0.82_sp + &
                  0.15_sp * (real(r_i, sp) / 255.0_sp))))
            g_i = min(255, nint(255.0_sp * (0.85_sp * (real(g_i, sp) / 255.0_sp)**0.82_sp + &
                  0.15_sp * (real(g_i, sp) / 255.0_sp))))
            b_i = min(255, nint(255.0_sp * (0.85_sp * (real(b_i, sp) / 255.0_sp)**0.82_sp + &
                  0.15_sp * (real(b_i, sp) / 255.0_sp))))
          else if (display_profile == DISPLAY_OLED) then
            if (r_i < 4 .and. g_i < 6 .and. b_i < 11) then
              r_i = 0; g_i = 0; b_i = 0
            end if
          end if
          rgb(1, px, py) = r_i; rgb(2, px, py) = g_i; rgb(3, px, py) = b_i
        end if
      end do
    end do
  end subroutine euler3d_render_rgb

  !===========================================================================
  ! Wave 52: 7th GPU-Offloadable PDE Archetype - Flat 3D Compressible Euler
  !===========================================================================

  !> Odd-multiple-of-128B padded leading dimension for real32 3D SoA arrays u(ldx, 5, ny, nz).
  pure integer function euler3d_bench_ldx(nx) result(ldx)
    integer, intent(in) :: nx
    integer :: blocks
    blocks = (max(1, nx) + 31) / 32
    if (mod(blocks, 2) == 0) blocks = blocks + 1
    ldx = blocks * 32
  end function euler3d_bench_ldx

  !> Initialize periodic 3D compressible Sedov-Taylor / shear-wave benchmark state.
  pure subroutine euler3d_bench_init_sp(u, nx, ny, nz, ldx, gam)
    integer, intent(in) :: nx, ny, nz, ldx
    real(sp), intent(out) :: u(ldx, 5, ny, nz)
    real(sp), intent(in) :: gam
    integer :: i, j, k
    real(sp) :: inv_gm1, x, y, z, r2, rc, uc, vc, wc, pc

    inv_gm1 = 1.0_sp / (gam - 1.0_sp)
    u = 0.0_sp
    if (ldx > nx) then
      u(nx + 1:ldx, 1, :, :) = 1.0_sp
      u(nx + 1:ldx, 5, :, :) = inv_gm1
    end if
    do k = 1, nz
      z = (real(k, sp) - 0.5_sp) / real(nz, sp) - 0.5_sp
      do j = 1, ny
        y = (real(j, sp) - 0.5_sp) / real(ny, sp) - 0.5_sp
        do i = 1, nx
          x = (real(i, sp) - 0.5_sp) / real(nx, sp) - 0.5_sp
          r2 = x * x + y * y + z * z
          rc = 1.0_sp + 0.6_sp * exp(-36.0_sp * r2)
          uc = 0.35_sp * sin(2.0_sp * PI_SP * y) * cos(2.0_sp * PI_SP * z)
          vc = -0.35_sp * sin(2.0_sp * PI_SP * x) * cos(2.0_sp * PI_SP * z)
          wc = 0.25_sp * sin(2.0_sp * PI_SP * x) * sin(2.0_sp * PI_SP * y)
          pc = 1.0_sp + 4.0_sp * exp(-42.0_sp * r2)
          u(i, 1, j, k) = rc
          u(i, 2, j, k) = rc * uc
          u(i, 3, j, k) = rc * vc
          u(i, 4, j, k) = rc * wc
          u(i, 5, j, k) = pc * inv_gm1 + 0.5_sp * rc * (uc * uc + vc * vc + wc * wc)
        end do
      end do
    end do
  end subroutine euler3d_bench_init_sp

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

  pure subroutine hllc3d_flux_sp(rL, unL, ut1L, ut2L, pL, rR, unR, ut1R, ut2R, pR, gam, &
       f1, f2, f3, f4, f5)
    real(sp), intent(in) :: rL, unL, ut1L, ut2L, pL, rR, unR, ut1R, ut2R, pR, gam
    real(sp), intent(out) :: f1, f2, f3, f4, f5
    real(sp) :: inv_gm1, cL, cR, sL, sR, denom, denom_s, sM
    real(sp) :: rL_s, rR_s, pL_s, pR_s, dL, dR, sL_m, sR_m
    real(sp) :: eL, eR, fl1, fl2, fl3, fl4, fl5, fr1, fr2, fr3, fr4, fr5, coeff, e_s

    inv_gm1 = 1.0_sp / (gam - 1.0_sp)
    rL_s = max(1.0e-6_sp, rL); rR_s = max(1.0e-6_sp, rR)
    pL_s = max(1.0e-6_sp, pL); pR_s = max(1.0e-6_sp, pR)
    cL = sqrt(gam * pL_s / rL_s)
    cR = sqrt(gam * pR_s / rR_s)
    sL = min(unL - cL, unR - cR)
    sR = max(unL + cL, unR + cR)

    eL  = pL_s * inv_gm1 + 0.5_sp * rL_s * (unL * unL + ut1L * ut1L + ut2L * ut2L)
    fl1 = rL_s * unL
    fl2 = rL_s * unL * unL + pL_s
    fl3 = rL_s * unL * ut1L
    fl4 = rL_s * unL * ut2L
    fl5 = (eL + pL_s) * unL
    if (sL >= 0.0_sp) then
      f1 = fl1; f2 = fl2; f3 = fl3; f4 = fl4; f5 = fl5; return
    end if

    eR  = pR_s * inv_gm1 + 0.5_sp * rR_s * (unR * unR + ut1R * ut1R + ut2R * ut2R)
    fr1 = rR_s * unR
    fr2 = rR_s * unR * unR + pR_s
    fr3 = rR_s * unR * ut1R
    fr4 = rR_s * unR * ut2R
    fr5 = (eR + pR_s) * unR
    if (sR <= 0.0_sp) then
      f1 = fr1; f2 = fr2; f3 = fr3; f4 = fr4; f5 = fr5; return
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
      f3 = fl3 + sL * (coeff * ut1L - rL_s * ut1L)
      f4 = fl4 + sL * (coeff * ut2L - rL_s * ut2L)
      f5 = fl5 + sL * (coeff * e_s - eL)
    else
      sR_m = sign(max(1.0e-12_sp, abs(sR - sM)), sR - sM)
      coeff = rR_s * dR / sR_m
      e_s = eR / rR_s + (sM - unR) * (sM + pR_s / (rR_s * dR))
      f1 = fr1 + sR * (coeff - rR_s)
      f2 = fr2 + sR * (coeff * sM - rR_s * unR)
      f3 = fr3 + sR * (coeff * ut1R - rR_s * ut1R)
      f4 = fr4 + sR * (coeff * ut2R - rR_s * ut2R)
      f5 = fr5 + sR * (coeff * e_s - eR)
    end if
  end subroutine hllc3d_flux_sp

  pure subroutine euler3d_bench_cell_stage_sp(u_cur, w, sx, sy, sz, u_out, nx, ny, nz, ldx, &
       i, j, k, gam, dt_dx, stage2)
    integer, intent(in) :: nx, ny, nz, ldx
    integer, value, intent(in) :: i, j, k
    real(sp), intent(in) :: u_cur(ldx, 5, ny, nz)
    real(sp), intent(in) :: w(ldx, 5, ny, nz), sx(ldx, 5, ny, nz), sy(ldx, 5, ny, nz), sz(ldx, 5, ny, nz)
    real(sp), intent(inout) :: u_out(ldx, 5, ny, nz)
    real(sp), intent(in) :: gam, dt_dx
    logical, intent(in) :: stage2
    integer :: im, ip, jm, jp, km, kp
    real(sp) :: rL, uL, vL, wL, pL, rR, uR, vR, wR, pR
    real(sp) :: fl1, fl2, fl3, fl4, fl5, fr1, fr2, fr3, fr4, fr5
    real(sp) :: gb1, gb2, gb3, gb4, gb5, gt1, gt2, gt3, gt4, gt5
    real(sp) :: hb1, hb2, hb3, hb4, hb5, ht1, ht2, ht3, ht4, ht5
    real(sp) :: d1, d2, d3, d4, d5
    real(sp), parameter :: RMIN = 1.0e-6_sp, PMIN = 1.0e-6_sp

    ! Explicit periodic bounds also preserve interior updates on NVFortran GPU builds.
    im = i - 1; ip = i + 1
    if (i == 1) im = nx
    if (i == nx) ip = 1
    jm = j - 1; jp = j + 1
    if (j == 1) jm = ny
    if (j == ny) jp = 1
    km = k - 1; kp = k + 1
    if (k == 1) km = nz
    if (k == nz) kp = 1

    ! X-left face (im | i)
    rL = w(im, 1, j, k) + 0.5_sp * sx(im, 1, j, k); uL = w(im, 2, j, k) + 0.5_sp * sx(im, 2, j, k)
    vL = w(im, 3, j, k) + 0.5_sp * sx(im, 3, j, k); wL = w(im, 4, j, k) + 0.5_sp * sx(im, 4, j, k)
    pL = w(im, 5, j, k) + 0.5_sp * sx(im, 5, j, k)
    if (rL <= RMIN .or. pL <= PMIN) then
      rL = w(im, 1, j, k); uL = w(im, 2, j, k); vL = w(im, 3, j, k); wL = w(im, 4, j, k); pL = w(im, 5, j, k)
    end if
    rR = w(i, 1, j, k) - 0.5_sp * sx(i, 1, j, k); uR = w(i, 2, j, k) - 0.5_sp * sx(i, 2, j, k)
    vR = w(i, 3, j, k) - 0.5_sp * sx(i, 3, j, k); wR = w(i, 4, j, k) - 0.5_sp * sx(i, 4, j, k)
    pR = w(i, 5, j, k) - 0.5_sp * sx(i, 5, j, k)
    if (rR <= RMIN .or. pR <= PMIN) then
      rR = w(i, 1, j, k); uR = w(i, 2, j, k); vR = w(i, 3, j, k); wR = w(i, 4, j, k); pR = w(i, 5, j, k)
    end if
    call hllc3d_flux_sp(rL, uL, vL, wL, pL, rR, uR, vR, wR, pR, gam, fl1, fl2, fl3, fl4, fl5)

    ! X-right face (i | ip)
    rL = w(i, 1, j, k) + 0.5_sp * sx(i, 1, j, k); uL = w(i, 2, j, k) + 0.5_sp * sx(i, 2, j, k)
    vL = w(i, 3, j, k) + 0.5_sp * sx(i, 3, j, k); wL = w(i, 4, j, k) + 0.5_sp * sx(i, 4, j, k)
    pL = w(i, 5, j, k) + 0.5_sp * sx(i, 5, j, k)
    if (rL <= RMIN .or. pL <= PMIN) then
      rL = w(i, 1, j, k); uL = w(i, 2, j, k); vL = w(i, 3, j, k); wL = w(i, 4, j, k); pL = w(i, 5, j, k)
    end if
    rR = w(ip, 1, j, k) - 0.5_sp * sx(ip, 1, j, k); uR = w(ip, 2, j, k) - 0.5_sp * sx(ip, 2, j, k)
    vR = w(ip, 3, j, k) - 0.5_sp * sx(ip, 3, j, k); wR = w(ip, 4, j, k) - 0.5_sp * sx(ip, 4, j, k)
    pR = w(ip, 5, j, k) - 0.5_sp * sx(ip, 5, j, k)
    if (rR <= RMIN .or. pR <= PMIN) then
      rR = w(ip, 1, j, k); uR = w(ip, 2, j, k); vR = w(ip, 3, j, k); wR = w(ip, 4, j, k); pR = w(ip, 5, j, k)
    end if
    call hllc3d_flux_sp(rL, uL, vL, wL, pL, rR, uR, vR, wR, pR, gam, fr1, fr2, fr3, fr4, fr5)

    ! Y-bottom face (jm | j)
    rL = w(i, 1, jm, k) + 0.5_sp * sy(i, 1, jm, k); uL = w(i, 2, jm, k) + 0.5_sp * sy(i, 2, jm, k)
    vL = w(i, 3, jm, k) + 0.5_sp * sy(i, 3, jm, k); wL = w(i, 4, jm, k) + 0.5_sp * sy(i, 4, jm, k)
    pL = w(i, 5, jm, k) + 0.5_sp * sy(i, 5, jm, k)
    if (rL <= RMIN .or. pL <= PMIN) then
      rL = w(i, 1, jm, k); uL = w(i, 2, jm, k); vL = w(i, 3, jm, k); wL = w(i, 4, jm, k); pL = w(i, 5, jm, k)
    end if
    rR = w(i, 1, j, k) - 0.5_sp * sy(i, 1, j, k); uR = w(i, 2, j, k) - 0.5_sp * sy(i, 2, j, k)
    vR = w(i, 3, j, k) - 0.5_sp * sy(i, 3, j, k); wR = w(i, 4, j, k) - 0.5_sp * sy(i, 4, j, k)
    pR = w(i, 5, j, k) - 0.5_sp * sy(i, 5, j, k)
    if (rR <= RMIN .or. pR <= PMIN) then
      rR = w(i, 1, j, k); uR = w(i, 2, j, k); vR = w(i, 3, j, k); wR = w(i, 4, j, k); pR = w(i, 5, j, k)
    end if
    call hllc3d_flux_sp(rL, vL, uL, wL, pL, rR, vR, uR, wR, pR, gam, gb1, gb3, gb2, gb4, gb5)

    ! Y-top face (j | jp)
    rL = w(i, 1, j, k) + 0.5_sp * sy(i, 1, j, k); uL = w(i, 2, j, k) + 0.5_sp * sy(i, 2, j, k)
    vL = w(i, 3, j, k) + 0.5_sp * sy(i, 3, j, k); wL = w(i, 4, j, k) + 0.5_sp * sy(i, 4, j, k)
    pL = w(i, 5, j, k) + 0.5_sp * sy(i, 5, j, k)
    if (rL <= RMIN .or. pL <= PMIN) then
      rL = w(i, 1, j, k); uL = w(i, 2, j, k); vL = w(i, 3, j, k); wL = w(i, 4, j, k); pL = w(i, 5, j, k)
    end if
    rR = w(i, 1, jp, k) - 0.5_sp * sy(i, 1, jp, k); uR = w(i, 2, jp, k) - 0.5_sp * sy(i, 2, jp, k)
    vR = w(i, 3, jp, k) - 0.5_sp * sy(i, 3, jp, k); wR = w(i, 4, jp, k) - 0.5_sp * sy(i, 4, jp, k)
    pR = w(i, 5, jp, k) - 0.5_sp * sy(i, 5, jp, k)
    if (rR <= RMIN .or. pR <= PMIN) then
      rR = w(i, 1, jp, k); uR = w(i, 2, jp, k); vR = w(i, 3, jp, k); wR = w(i, 4, jp, k); pR = w(i, 5, jp, k)
    end if
    call hllc3d_flux_sp(rL, vL, uL, wL, pL, rR, vR, uR, wR, pR, gam, gt1, gt3, gt2, gt4, gt5)

    ! Z-back face (km | k)
    rL = w(i, 1, j, km) + 0.5_sp * sz(i, 1, j, km); uL = w(i, 2, j, km) + 0.5_sp * sz(i, 2, j, km)
    vL = w(i, 3, j, km) + 0.5_sp * sz(i, 3, j, km); wL = w(i, 4, j, km) + 0.5_sp * sz(i, 4, j, km)
    pL = w(i, 5, j, km) + 0.5_sp * sz(i, 5, j, km)
    if (rL <= RMIN .or. pL <= PMIN) then
      rL = w(i, 1, j, km); uL = w(i, 2, j, km); vL = w(i, 3, j, km); wL = w(i, 4, j, km); pL = w(i, 5, j, km)
    end if
    rR = w(i, 1, j, k) - 0.5_sp * sz(i, 1, j, k); uR = w(i, 2, j, k) - 0.5_sp * sz(i, 2, j, k)
    vR = w(i, 3, j, k) - 0.5_sp * sz(i, 3, j, k); wR = w(i, 4, j, k) - 0.5_sp * sz(i, 4, j, k)
    pR = w(i, 5, j, k) - 0.5_sp * sz(i, 5, j, k)
    if (rR <= RMIN .or. pR <= PMIN) then
      rR = w(i, 1, j, k); uR = w(i, 2, j, k); vR = w(i, 3, j, k); wR = w(i, 4, j, k); pR = w(i, 5, j, k)
    end if
    call hllc3d_flux_sp(rL, wL, uL, vL, pL, rR, wR, uR, vR, pR, gam, hb1, hb4, hb2, hb3, hb5)

    ! Z-front face (k | kp)
    rL = w(i, 1, j, k) + 0.5_sp * sz(i, 1, j, k); uL = w(i, 2, j, k) + 0.5_sp * sz(i, 2, j, k)
    vL = w(i, 3, j, k) + 0.5_sp * sz(i, 3, j, k); wL = w(i, 4, j, k) + 0.5_sp * sz(i, 4, j, k)
    pL = w(i, 5, j, k) + 0.5_sp * sz(i, 5, j, k)
    if (rL <= RMIN .or. pL <= PMIN) then
      rL = w(i, 1, j, k); uL = w(i, 2, j, k); vL = w(i, 3, j, k); wL = w(i, 4, j, k); pL = w(i, 5, j, k)
    end if
    rR = w(i, 1, j, kp) - 0.5_sp * sz(i, 1, j, kp); uR = w(i, 2, j, kp) - 0.5_sp * sz(i, 2, j, kp)
    vR = w(i, 3, j, kp) - 0.5_sp * sz(i, 3, j, kp); wR = w(i, 4, j, kp) - 0.5_sp * sz(i, 4, j, kp)
    pR = w(i, 5, j, kp) - 0.5_sp * sz(i, 5, j, kp)
    if (rR <= RMIN .or. pR <= PMIN) then
      rR = w(i, 1, j, kp); uR = w(i, 2, j, kp); vR = w(i, 3, j, kp); wR = w(i, 4, j, kp); pR = w(i, 5, j, kp)
    end if
    call hllc3d_flux_sp(rL, wL, uL, vL, pL, rR, wR, uR, vR, pR, gam, ht1, ht4, ht2, ht3, ht5)

    d1 = dt_dx * ((fl1 - fr1) + (gb1 - gt1) + (hb1 - ht1))
    d2 = dt_dx * ((fl2 - fr2) + (gb2 - gt2) + (hb2 - ht2))
    d3 = dt_dx * ((fl3 - fr3) + (gb3 - gt3) + (hb3 - ht3))
    d4 = dt_dx * ((fl4 - fr4) + (gb4 - gt4) + (hb4 - ht4))
    d5 = dt_dx * ((fl5 - fr5) + (gb5 - gt5) + (hb5 - ht5))

    call apply_euler3d_stage(u_cur, u_out, nx, ny, nz, ldx, i, j, k, gam, stage2, d1, d2, d3, d4, d5)
  end subroutine euler3d_bench_cell_stage_sp

  ! Both benchmark variants use this exact SSP-RK2 and positivity update.
  pure subroutine apply_euler3d_stage(u_cur, u_out, nx, ny, nz, ldx, i, j, k, gam, stage2, d1, d2, d3, d4, d5)
    integer, intent(in) :: nx, ny, nz, ldx, i, j, k
    real(sp), intent(in) :: u_cur(ldx, 5, ny, nz), gam, d1, d2, d3, d4, d5
    real(sp), intent(inout) :: u_out(ldx, 5, ny, nz)
    logical, intent(in) :: stage2
    real(sp) :: rc, mxc, myc, mzc, enc, ke, emin, inv_gm1
    real(sp), parameter :: RMIN = 1.0e-6_sp, PMIN = 1.0e-6_sp

    if (stage2) then
      rc  = 0.5_sp * (u_out(i, 1, j, k) + u_cur(i, 1, j, k) + d1)
      mxc = 0.5_sp * (u_out(i, 2, j, k) + u_cur(i, 2, j, k) + d2)
      myc = 0.5_sp * (u_out(i, 3, j, k) + u_cur(i, 3, j, k) + d3)
      mzc = 0.5_sp * (u_out(i, 4, j, k) + u_cur(i, 4, j, k) + d4)
      enc = 0.5_sp * (u_out(i, 5, j, k) + u_cur(i, 5, j, k) + d5)
    else
      rc  = u_cur(i, 1, j, k) + d1
      mxc = u_cur(i, 2, j, k) + d2
      myc = u_cur(i, 3, j, k) + d3
      mzc = u_cur(i, 4, j, k) + d4
      enc = u_cur(i, 5, j, k) + d5
    end if
    if (rc < RMIN) rc = RMIN
    inv_gm1 = 1.0_sp / (gam - 1.0_sp)
    ke = 0.5_sp * (mxc * mxc + myc * myc + mzc * mzc) / rc
    emin = PMIN * inv_gm1
    if (enc - ke < emin) enc = ke + emin
    u_out(i, 1, j, k) = rc; u_out(i, 2, j, k) = mxc; u_out(i, 3, j, k) = myc
    u_out(i, 4, j, k) = mzc; u_out(i, 5, j, k) = enc
  end subroutine apply_euler3d_stage

  ! Store one HLLC solve per periodic face. Only the second pass updates
  ! cells, in the same directional order as the cell-based reference.
  pure subroutine euler3d_face_stage(u_cur, w, sx, sy, sz, u_out, flux, nx, ny, nz, ldx, gam, dt_dx, stage2)
    integer, intent(in) :: nx, ny, nz, ldx
    real(sp), intent(in) :: u_cur(ldx, 5, ny, nz), w(ldx, 5, ny, nz), gam, dt_dx
    real(sp), intent(in) :: sx(ldx, 5, ny, nz), sy(ldx, 5, ny, nz), sz(ldx, 5, ny, nz)
    real(sp), intent(inout) :: u_out(ldx, 5, ny, nz)
    real(sp), intent(out) :: flux(ldx, 5, ny, nz, 3)
    logical, intent(in) :: stage2
    integer :: i, j, k, m, im, ip, jm, jp, km, kp
    real(sp) :: left(5), right(5), delta(5)
    real(sp), parameter :: rmin = 1.0e-6_sp, pmin = 1.0e-6_sp

    do concurrent (k = 1:nz, j = 1:ny, i = 1:nx) local(ip,jp,kp,m,left,right)
      ! Positive X face. Use the same first-order fallback as the cell kernel.
      ip = merge(1, i+1, i == nx)
      do m = 1, 5
        left(m)  = w(i,m,j,k) + 0.5_sp*sx(i,m,j,k)
        right(m) = w(ip,m,j,k) - 0.5_sp*sx(ip,m,j,k)
      end do
      if (left(1) <= rmin .or. left(5) <= pmin) left = w(i,:,j,k)
      if (right(1) <= rmin .or. right(5) <= pmin) right = w(ip,:,j,k)
      call hllc3d_flux_sp(left(1),left(2),left(3),left(4),left(5), &
           right(1),right(2),right(3),right(4),right(5),gam, &
           flux(i,1,j,k,1),flux(i,2,j,k,1),flux(i,3,j,k,1),flux(i,4,j,k,1),flux(i,5,j,k,1))
      ! Positive Y face. Use the same first-order fallback as the cell kernel.
      jp = merge(1, j+1, j == ny)
      do m = 1, 5
        left(m)  = w(i,m,j,k) + 0.5_sp*sy(i,m,j,k)
        right(m) = w(i,m,jp,k) - 0.5_sp*sy(i,m,jp,k)
      end do
      if (left(1) <= rmin .or. left(5) <= pmin) left = w(i,:,j,k)
      if (right(1) <= rmin .or. right(5) <= pmin) right = w(i,:,jp,k)
      call hllc3d_flux_sp(left(1),left(3),left(2),left(4),left(5), &
           right(1),right(3),right(2),right(4),right(5),gam, &
           flux(i,1,j,k,2),flux(i,3,j,k,2),flux(i,2,j,k,2),flux(i,4,j,k,2),flux(i,5,j,k,2))
      ! Positive Z face. Use the same first-order fallback as the cell kernel.
      kp = merge(1, k+1, k == nz)
      do m = 1, 5
        left(m)  = w(i,m,j,k) + 0.5_sp*sz(i,m,j,k)
        right(m) = w(i,m,j,kp) - 0.5_sp*sz(i,m,j,kp)
      end do
      if (left(1) <= rmin .or. left(5) <= pmin) left = w(i,:,j,k)
      if (right(1) <= rmin .or. right(5) <= pmin) right = w(i,:,j,kp)
      call hllc3d_flux_sp(left(1),left(4),left(2),left(3),left(5), &
           right(1),right(4),right(2),right(3),right(5),gam, &
           flux(i,1,j,k,3),flux(i,4,j,k,3),flux(i,2,j,k,3),flux(i,3,j,k,3),flux(i,5,j,k,3))
    end do
    do concurrent (k = 1:nz, j = 1:ny, i = 1:nx) local(im,jm,km,m,delta)
      im = merge(nx, i-1, i == 1)
      jm = merge(ny, j-1, j == 1)
      km = merge(nz, k-1, k == 1)
      do m = 1, 5
        delta(m) = dt_dx * ((flux(im,m,j,k,1) - flux(i,m,j,k,1)) + &
             (flux(i,m,jm,k,2) - flux(i,m,j,k,2)) + &
             (flux(i,m,j,km,3) - flux(i,m,j,k,3)))
      end do
      call apply_euler3d_stage(u_cur, u_out, nx, ny, nz, ldx, i, j, k, gam, stage2, &
           delta(1), delta(2), delta(3), delta(4), delta(5))
    end do
  end subroutine euler3d_face_stage

  !> Wave 52 Flat-Array GPU-Offloadable SSP-RK2 MUSCL-HLLC 3D Compressible Euler benchmark step.
  !> Zero derived-type accesses inside do concurrent -> native AMD ROCm / NVIDIA GPU offload.
  !> Modeled DRAM traffic: 500 B/cell per full SSP-RK2 step (real32); AI = 2.56 FLOP/B.
  pure subroutine euler3d_bench_step_sp(u, u1, w, sx, sy, sz, nx, ny, nz, ldx, gam, dt_dx, use_dc, flux)
    integer, intent(in) :: nx, ny, nz, ldx
    real(sp), intent(inout) :: u(ldx, 5, ny, nz)
    real(sp), intent(inout) :: u1(ldx, 5, ny, nz), w(ldx, 5, ny, nz)
    real(sp), intent(inout) :: sx(ldx, 5, ny, nz), sy(ldx, 5, ny, nz), sz(ldx, 5, ny, nz)
    real(sp), intent(in) :: gam, dt_dx
    logical, intent(in) :: use_dc
    ! A caller-owned flux workspace selects the shared-face DC variant.
    ! The explicit reference (use_dc=false) always uses the cell kernel.
    real(sp), intent(inout), optional :: flux(ldx, 5, ny, nz, 3)
    integer :: i, j, k, m, im, ip, jm, jp, km, kp, stg
    real(sp) :: gm1, rc, uc, vc, wc, pc
    real(sp), parameter :: TH = 1.3_sp, RMIN = 1.0e-6_sp, PMIN = 1.0e-6_sp

    gm1 = gam - 1.0_sp
    do stg = 1, 2
      if (use_dc) then
        if (stg == 1) then
          do concurrent (k = 1:nz, j = 1:ny, i = 1:nx) local(rc, uc, vc, wc, pc)
            rc = max(RMIN, u(i, 1, j, k))
            uc = u(i, 2, j, k) / rc; vc = u(i, 3, j, k) / rc; wc = u(i, 4, j, k) / rc
            pc = max(PMIN, gm1 * (u(i, 5, j, k) - 0.5_sp * rc * (uc * uc + vc * vc + wc * wc)))
            w(i, 1, j, k) = rc; w(i, 2, j, k) = uc; w(i, 3, j, k) = vc
            w(i, 4, j, k) = wc; w(i, 5, j, k) = pc
          end do
        else
          do concurrent (k = 1:nz, j = 1:ny, i = 1:nx) local(rc, uc, vc, wc, pc)
            rc = max(RMIN, u1(i, 1, j, k))
            uc = u1(i, 2, j, k) / rc; vc = u1(i, 3, j, k) / rc; wc = u1(i, 4, j, k) / rc
            pc = max(PMIN, gm1 * (u1(i, 5, j, k) - 0.5_sp * rc * (uc * uc + vc * vc + wc * wc)))
            w(i, 1, j, k) = rc; w(i, 2, j, k) = uc; w(i, 3, j, k) = vc
            w(i, 4, j, k) = wc; w(i, 5, j, k) = pc
          end do
        end if
        do concurrent (k = 1:nz, j = 1:ny, i = 1:nx) local(im, ip, jm, jp, km, kp, m)
          im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
          jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
          km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
          do m = 1, 5
            sx(i, m, j, k) = minmod3_sp(TH * (w(i, m, j, k) - w(im, m, j, k)), &
                 0.5_sp * (w(ip, m, j, k) - w(im, m, j, k)), TH * (w(ip, m, j, k) - w(i, m, j, k)))
            sy(i, m, j, k) = minmod3_sp(TH * (w(i, m, j, k) - w(i, m, jm, k)), &
                 0.5_sp * (w(i, m, jp, k) - w(i, m, jm, k)), TH * (w(i, m, jp, k) - w(i, m, j, k)))
            sz(i, m, j, k) = minmod3_sp(TH * (w(i, m, j, k) - w(i, m, j, km)), &
                 0.5_sp * (w(i, m, j, kp) - w(i, m, j, km)), TH * (w(i, m, j, kp) - w(i, m, j, k)))
          end do
        end do
        if (present(flux)) then
          if (stg == 1) then
            call euler3d_face_stage(u, w, sx, sy, sz, u1, flux, nx, ny, nz, ldx, gam, dt_dx, .false.)
          else
            call euler3d_face_stage(u1, w, sx, sy, sz, u, flux, nx, ny, nz, ldx, gam, dt_dx, .true.)
          end if
        else if (stg == 1) then
          do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
            call euler3d_bench_cell_stage_sp(u, w, sx, sy, sz, u1, nx, ny, nz, ldx, i, j, k, gam, dt_dx, .false.)
          end do
        else
          do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
            call euler3d_bench_cell_stage_sp(u1, w, sx, sy, sz, u, nx, ny, nz, ldx, i, j, k, gam, dt_dx, .true.)
          end do
        end if
      else
        do k = 1, nz
          do j = 1, ny
            do i = 1, nx
              if (stg == 1) then
                rc = max(RMIN, u(i, 1, j, k))
                uc = u(i, 2, j, k) / rc; vc = u(i, 3, j, k) / rc; wc = u(i, 4, j, k) / rc
                pc = max(PMIN, gm1 * (u(i, 5, j, k) - 0.5_sp * rc * (uc * uc + vc * vc + wc * wc)))
              else
                rc = max(RMIN, u1(i, 1, j, k))
                uc = u1(i, 2, j, k) / rc; vc = u1(i, 3, j, k) / rc; wc = u1(i, 4, j, k) / rc
                pc = max(PMIN, gm1 * (u1(i, 5, j, k) - 0.5_sp * rc * (uc * uc + vc * vc + wc * wc)))
              end if
              w(i, 1, j, k) = rc; w(i, 2, j, k) = uc; w(i, 3, j, k) = vc
              w(i, 4, j, k) = wc; w(i, 5, j, k) = pc
            end do
          end do
        end do
        do k = 1, nz
          km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
          do j = 1, ny
            jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
            do i = 1, nx
              im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
              do m = 1, 5
                sx(i, m, j, k) = minmod3_sp(TH * (w(i, m, j, k) - w(im, m, j, k)), &
                     0.5_sp * (w(ip, m, j, k) - w(im, m, j, k)), TH * (w(ip, m, j, k) - w(i, m, j, k)))
                sy(i, m, j, k) = minmod3_sp(TH * (w(i, m, j, k) - w(i, m, jm, k)), &
                     0.5_sp * (w(i, m, jp, k) - w(i, m, jm, k)), TH * (w(i, m, jp, k) - w(i, m, j, k)))
                sz(i, m, j, k) = minmod3_sp(TH * (w(i, m, j, k) - w(i, m, j, km)), &
                     0.5_sp * (w(i, m, j, kp) - w(i, m, j, km)), TH * (w(i, m, j, kp) - w(i, m, j, k)))
              end do
            end do
          end do
        end do
        do k = 1, nz
          do j = 1, ny
            do i = 1, nx
              if (stg == 1) then
                call euler3d_bench_cell_stage_sp(u, w, sx, sy, sz, u1, nx, ny, nz, ldx, i, j, k, gam, dt_dx, .false.)
              else
                call euler3d_bench_cell_stage_sp(u1, w, sx, sy, sz, u, nx, ny, nz, ldx, i, j, k, gam, dt_dx, .true.)
              end if
            end do
          end do
        end do
      end if
    end do
  end subroutine euler3d_bench_step_sp

  !> Wave 66 (issue #119): Pencil-batched, branch-free 3D Euler HLLC stage.
  !> Computes X, Y, and Z face fluxes along unit-stride i = 1:nx pencils using
  !> an inline 0/1-weighted HLLC body that both GCC 16 and LLVM Flang 22
  !> vectorize at default -O3, with zero 3D flux array in DRAM (L1-resident
  !> streaming row buffers) and bit-exact parity against euler3d_bench_step_sp.
  pure subroutine euler3d_pencil_stage_sp(u_cur, w, sx, sy, sz, u_out, du, &
       nx, ny, nz, ldx, gam, dt_dx, stage2, use_dc)
    integer, intent(in) :: nx, ny, nz, ldx
    real(sp), intent(in) :: u_cur(ldx, 5, ny, nz), w(ldx, 5, ny, nz)
    real(sp), intent(in) :: sx(ldx, 5, ny, nz), sy(ldx, 5, ny, nz), sz(ldx, 5, ny, nz)
    real(sp), intent(inout) :: u_out(ldx, 5, ny, nz)
    real(sp), intent(out) :: du(ldx, 5, ny, nz)
    real(sp), intent(in) :: gam, dt_dx
    logical, intent(in) :: stage2, use_dc

    real(sp), parameter :: RMIN = 1.0e-6_sp, PMIN = 1.0e-6_sp
    real(sp) :: inv_gm1, emin
    real(sp) :: rL(nx), uL(nx), vL(nx), wL(nx), pL(nx)
    real(sp) :: rR(nx), uR(nx), vR(nx), wR(nx), pR(nx)
    real(sp) :: f1(nx), f2(nx), f3(nx), f4(nx), f5(nx)
    real(sp) :: p1(nx), p2(nx), p3(nx), p4(nx), p5(nx)
    real(sp) :: rl_r, ul_r, vl_r, wl_r, pl_r, rr_r, ur_r, vr_r, wr_r, pr_r
    real(sp) :: okL, bL, okR, bR, rLs, rRs, pLs, pRs, cL, cR, sL, sR
    real(sp) :: dL, dR, denom, denom_s, w_den, sM
    real(sp) :: wtL, wtR, wtM, wL_s, wR_s
    real(sp) :: rK, uK, vK, wK, pK, dK, sK, sK_raw, eK
    real(sp) :: fk1, fk2, fk3, fk4, fk5, sK_m, cSK, eSK
    real(sp) :: dd1, dd2, dd3, dd4, dd5, rc, mxc, myc, mzc, enc, ke
    integer :: i, j, k, jp, kp, jl, kl

    inv_gm1 = 1.0_sp / (gam - 1.0_sp)
    emin = PMIN * inv_gm1

    ! Pass 1: X-faces along unit-stride i.
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx - 1
          rl_r = w(i, 1, j, k) + 0.5_sp * sx(i, 1, j, k)
          ul_r = w(i, 2, j, k) + 0.5_sp * sx(i, 2, j, k)
          vl_r = w(i, 3, j, k) + 0.5_sp * sx(i, 3, j, k)
          wl_r = w(i, 4, j, k) + 0.5_sp * sx(i, 4, j, k)
          pl_r = w(i, 5, j, k) + 0.5_sp * sx(i, 5, j, k)
          okL = (0.5_sp - sign(0.5_sp, RMIN - rl_r + 0.0_sp)) * &
                (0.5_sp - sign(0.5_sp, PMIN - pl_r + 0.0_sp))
          bL = 1.0_sp - okL
          rL(i) = okL * rl_r + bL * w(i, 1, j, k)
          uL(i) = okL * ul_r + bL * w(i, 2, j, k)
          vL(i) = okL * vl_r + bL * w(i, 3, j, k)
          wL(i) = okL * wl_r + bL * w(i, 4, j, k)
          pL(i) = okL * pl_r + bL * w(i, 5, j, k)

          rr_r = w(i + 1, 1, j, k) - 0.5_sp * sx(i + 1, 1, j, k)
          ur_r = w(i + 1, 2, j, k) - 0.5_sp * sx(i + 1, 2, j, k)
          vr_r = w(i + 1, 3, j, k) - 0.5_sp * sx(i + 1, 3, j, k)
          wr_r = w(i + 1, 4, j, k) - 0.5_sp * sx(i + 1, 4, j, k)
          pr_r = w(i + 1, 5, j, k) - 0.5_sp * sx(i + 1, 5, j, k)
          okR = (0.5_sp - sign(0.5_sp, RMIN - rr_r + 0.0_sp)) * &
                (0.5_sp - sign(0.5_sp, PMIN - pr_r + 0.0_sp))
          bR = 1.0_sp - okR
          rR(i) = okR * rr_r + bR * w(i + 1, 1, j, k)
          uR(i) = okR * ur_r + bR * w(i + 1, 2, j, k)
          vR(i) = okR * vr_r + bR * w(i + 1, 3, j, k)
          wR(i) = okR * wr_r + bR * w(i + 1, 4, j, k)
          pR(i) = okR * pr_r + bR * w(i + 1, 5, j, k)
        end do
        rl_r = w(nx, 1, j, k) + 0.5_sp * sx(nx, 1, j, k)
        ul_r = w(nx, 2, j, k) + 0.5_sp * sx(nx, 2, j, k)
        vl_r = w(nx, 3, j, k) + 0.5_sp * sx(nx, 3, j, k)
        wl_r = w(nx, 4, j, k) + 0.5_sp * sx(nx, 4, j, k)
        pl_r = w(nx, 5, j, k) + 0.5_sp * sx(nx, 5, j, k)
        okL = (0.5_sp - sign(0.5_sp, RMIN - rl_r + 0.0_sp)) * &
              (0.5_sp - sign(0.5_sp, PMIN - pl_r + 0.0_sp))
        bL = 1.0_sp - okL
        rL(nx) = okL * rl_r + bL * w(nx, 1, j, k)
        uL(nx) = okL * ul_r + bL * w(nx, 2, j, k)
        vL(nx) = okL * vl_r + bL * w(nx, 3, j, k)
        wL(nx) = okL * wl_r + bL * w(nx, 4, j, k)
        pL(nx) = okL * pl_r + bL * w(nx, 5, j, k)
        rr_r = w(1, 1, j, k) - 0.5_sp * sx(1, 1, j, k)
        ur_r = w(1, 2, j, k) - 0.5_sp * sx(1, 2, j, k)
        vr_r = w(1, 3, j, k) - 0.5_sp * sx(1, 3, j, k)
        wr_r = w(1, 4, j, k) - 0.5_sp * sx(1, 4, j, k)
        pr_r = w(1, 5, j, k) - 0.5_sp * sx(1, 5, j, k)
        okR = (0.5_sp - sign(0.5_sp, RMIN - rr_r + 0.0_sp)) * &
              (0.5_sp - sign(0.5_sp, PMIN - pr_r + 0.0_sp))
        bR = 1.0_sp - okR
        rR(nx) = okR * rr_r + bR * w(1, 1, j, k)
        uR(nx) = okR * ur_r + bR * w(1, 2, j, k)
        vR(nx) = okR * vr_r + bR * w(1, 3, j, k)
        wR(nx) = okR * wr_r + bR * w(1, 4, j, k)
        pR(nx) = okR * pr_r + bR * w(1, 5, j, k)

        if (use_dc) then
          do concurrent (i = 1:nx) local(rLs,rRs,pLs,pRs,cL,cR,sL,sR,dL,dR,denom,denom_s,w_den,sM, &
               wtL,wtR,wtM,wL_s,wR_s,rK,uK,vK,wK,pK,dK,sK,sK_raw,eK,fk1,fk2,fk3,fk4,fk5,sK_m,cSK,eSK)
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
            wL_s = wtL + (1.0_sp - wtL - wtR) * wtM
            wR_s = 1.0_sp - wL_s
            rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL(i) + wR_s * uR(i)
            vK = wL_s * vL(i) + wR_s * vR(i); wK = wL_s * wL(i) + wR_s * wR(i)
            pK = wL_s * pLs + wR_s * pRs; dK = wL_s * dL + wR_s * dR
            sK_raw = wL_s * sL + wR_s * sR
            sK = wL_s * min(0.0_sp, sL) + wR_s * max(0.0_sp, sR)
            eK = pK * inv_gm1 + 0.5_sp * rK * (uK * uK + vK * vK + wK * wK)
            fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = fk1 * wK; fk5 = (eK + pK) * uK
            sK_m = sign(max(1.0e-12_sp, abs(sK_raw - sM)), sK_raw - sM)
            cSK = rK * dK / sK_m
            eSK = eK / rK + (sM - uK) * (sM + pK / (rK * dK))
            f1(i) = fk1 + sK * (cSK - rK)
            f2(i) = fk2 + sK * (cSK * sM - rK * uK)
            f3(i) = fk3 + sK * (cSK * vK - rK * vK)
            f4(i) = fk4 + sK * (cSK * wK - rK * wK)
            f5(i) = fk5 + sK * (cSK * eSK - eK)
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
            wL_s = wtL + (1.0_sp - wtL - wtR) * wtM
            wR_s = 1.0_sp - wL_s
            rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL(i) + wR_s * uR(i)
            vK = wL_s * vL(i) + wR_s * vR(i); wK = wL_s * wL(i) + wR_s * wR(i)
            pK = wL_s * pLs + wR_s * pRs; dK = wL_s * dL + wR_s * dR
            sK_raw = wL_s * sL + wR_s * sR
            sK = wL_s * min(0.0_sp, sL) + wR_s * max(0.0_sp, sR)
            eK = pK * inv_gm1 + 0.5_sp * rK * (uK * uK + vK * vK + wK * wK)
            fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = fk1 * wK; fk5 = (eK + pK) * uK
            sK_m = sign(max(1.0e-12_sp, abs(sK_raw - sM)), sK_raw - sM)
            cSK = rK * dK / sK_m
            eSK = eK / rK + (sM - uK) * (sM + pK / (rK * dK))
            f1(i) = fk1 + sK * (cSK - rK)
            f2(i) = fk2 + sK * (cSK * sM - rK * uK)
            f3(i) = fk3 + sK * (cSK * vK - rK * vK)
            f4(i) = fk4 + sK * (cSK * wK - rK * wK)
            f5(i) = fk5 + sK * (cSK * eSK - eK)
          end do
        end if
        du(1, 1, j, k) = f1(nx) - f1(1)
        du(1, 2, j, k) = f2(nx) - f2(1)
        du(1, 3, j, k) = f3(nx) - f3(1)
        du(1, 4, j, k) = f4(nx) - f4(1)
        du(1, 5, j, k) = f5(nx) - f5(1)
        do i = 2, nx
          du(i, 1, j, k) = f1(i - 1) - f1(i)
          du(i, 2, j, k) = f2(i - 1) - f2(i)
          du(i, 3, j, k) = f3(i - 1) - f3(i)
          du(i, 4, j, k) = f4(i - 1) - f4(i)
          du(i, 5, j, k) = f5(i - 1) - f5(i)
        end do
      end do
    end do

    ! Pass 2: Y-faces along unit-stride i (streaming previous Y-face row in L1).
    do k = 1, nz
      do j = 0, ny
        jl = merge(ny, j, j == 0)
        jp = merge(1, j + 1, j == 0 .or. j == ny)
        do i = 1, nx
          rl_r = w(i, 1, jl, k) + 0.5_sp * sy(i, 1, jl, k)
          ul_r = w(i, 3, jl, k) + 0.5_sp * sy(i, 3, jl, k)
          vl_r = w(i, 2, jl, k) + 0.5_sp * sy(i, 2, jl, k)
          wl_r = w(i, 4, jl, k) + 0.5_sp * sy(i, 4, jl, k)
          pl_r = w(i, 5, jl, k) + 0.5_sp * sy(i, 5, jl, k)
          okL = (0.5_sp - sign(0.5_sp, RMIN - rl_r + 0.0_sp)) * &
                (0.5_sp - sign(0.5_sp, PMIN - pl_r + 0.0_sp))
          bL = 1.0_sp - okL
          rL(i) = okL * rl_r + bL * w(i, 1, jl, k)
          uL(i) = okL * ul_r + bL * w(i, 3, jl, k)
          vL(i) = okL * vl_r + bL * w(i, 2, jl, k)
          wL(i) = okL * wl_r + bL * w(i, 4, jl, k)
          pL(i) = okL * pl_r + bL * w(i, 5, jl, k)
          rr_r = w(i, 1, jp, k) - 0.5_sp * sy(i, 1, jp, k)
          ur_r = w(i, 3, jp, k) - 0.5_sp * sy(i, 3, jp, k)
          vr_r = w(i, 2, jp, k) - 0.5_sp * sy(i, 2, jp, k)
          wr_r = w(i, 4, jp, k) - 0.5_sp * sy(i, 4, jp, k)
          pr_r = w(i, 5, jp, k) - 0.5_sp * sy(i, 5, jp, k)
          okR = (0.5_sp - sign(0.5_sp, RMIN - rr_r + 0.0_sp)) * &
                (0.5_sp - sign(0.5_sp, PMIN - pr_r + 0.0_sp))
          bR = 1.0_sp - okR
          rR(i) = okR * rr_r + bR * w(i, 1, jp, k)
          uR(i) = okR * ur_r + bR * w(i, 3, jp, k)
          vR(i) = okR * vr_r + bR * w(i, 2, jp, k)
          wR(i) = okR * wr_r + bR * w(i, 4, jp, k)
          pR(i) = okR * pr_r + bR * w(i, 5, jp, k)
        end do
        if (use_dc) then
          do concurrent (i = 1:nx) local(rLs,rRs,pLs,pRs,cL,cR,sL,sR,dL,dR,denom,denom_s,w_den,sM, &
               wtL,wtR,wtM,wL_s,wR_s,rK,uK,vK,wK,pK,dK,sK,sK_raw,eK,fk1,fk2,fk3,fk4,fk5,sK_m,cSK,eSK)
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
            wL_s = wtL + (1.0_sp - wtL - wtR) * wtM
            wR_s = 1.0_sp - wL_s
            rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL(i) + wR_s * uR(i)
            vK = wL_s * vL(i) + wR_s * vR(i); wK = wL_s * wL(i) + wR_s * wR(i)
            pK = wL_s * pLs + wR_s * pRs; dK = wL_s * dL + wR_s * dR
            sK_raw = wL_s * sL + wR_s * sR
            sK = wL_s * min(0.0_sp, sL) + wR_s * max(0.0_sp, sR)
            eK = pK * inv_gm1 + 0.5_sp * rK * (uK * uK + vK * vK + wK * wK)
            fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = fk1 * wK; fk5 = (eK + pK) * uK
            sK_m = sign(max(1.0e-12_sp, abs(sK_raw - sM)), sK_raw - sM)
            cSK = rK * dK / sK_m
            eSK = eK / rK + (sM - uK) * (sM + pK / (rK * dK))
            f1(i) = fk1 + sK * (cSK - rK)
            f3(i) = fk2 + sK * (cSK * sM - rK * uK)
            f2(i) = fk3 + sK * (cSK * vK - rK * vK)
            f4(i) = fk4 + sK * (cSK * wK - rK * wK)
            f5(i) = fk5 + sK * (cSK * eSK - eK)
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
            wL_s = wtL + (1.0_sp - wtL - wtR) * wtM
            wR_s = 1.0_sp - wL_s
            rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL(i) + wR_s * uR(i)
            vK = wL_s * vL(i) + wR_s * vR(i); wK = wL_s * wL(i) + wR_s * wR(i)
            pK = wL_s * pLs + wR_s * pRs; dK = wL_s * dL + wR_s * dR
            sK_raw = wL_s * sL + wR_s * sR
            sK = wL_s * min(0.0_sp, sL) + wR_s * max(0.0_sp, sR)
            eK = pK * inv_gm1 + 0.5_sp * rK * (uK * uK + vK * vK + wK * wK)
            fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = fk1 * wK; fk5 = (eK + pK) * uK
            sK_m = sign(max(1.0e-12_sp, abs(sK_raw - sM)), sK_raw - sM)
            cSK = rK * dK / sK_m
            eSK = eK / rK + (sM - uK) * (sM + pK / (rK * dK))
            f1(i) = fk1 + sK * (cSK - rK)
            f3(i) = fk2 + sK * (cSK * sM - rK * uK)
            f2(i) = fk3 + sK * (cSK * vK - rK * vK)
            f4(i) = fk4 + sK * (cSK * wK - rK * wK)
            f5(i) = fk5 + sK * (cSK * eSK - eK)
          end do
        end if
        if (j > 0) then
          do i = 1, nx
            du(i, 1, j, k) = du(i, 1, j, k) + (p1(i) - f1(i))
            du(i, 2, j, k) = du(i, 2, j, k) + (p2(i) - f2(i))
            du(i, 3, j, k) = du(i, 3, j, k) + (p3(i) - f3(i))
            du(i, 4, j, k) = du(i, 4, j, k) + (p4(i) - f4(i))
            du(i, 5, j, k) = du(i, 5, j, k) + (p5(i) - f5(i))
          end do
        end if
        p1 = f1; p2 = f2; p3 = f3; p4 = f4; p5 = f5
      end do
    end do

    ! Pass 3: Z-faces along unit-stride i + fused branch-free SSP-RK2 update.
    do j = 1, ny
      do k = 0, nz
        kl = merge(nz, k, k == 0)
        kp = merge(1, k + 1, k == 0 .or. k == nz)
        do i = 1, nx
          rl_r = w(i, 1, j, kl) + 0.5_sp * sz(i, 1, j, kl)
          ul_r = w(i, 4, j, kl) + 0.5_sp * sz(i, 4, j, kl)
          vl_r = w(i, 2, j, kl) + 0.5_sp * sz(i, 2, j, kl)
          wl_r = w(i, 3, j, kl) + 0.5_sp * sz(i, 3, j, kl)
          pl_r = w(i, 5, j, kl) + 0.5_sp * sz(i, 5, j, kl)
          okL = (0.5_sp - sign(0.5_sp, RMIN - rl_r + 0.0_sp)) * &
                (0.5_sp - sign(0.5_sp, PMIN - pl_r + 0.0_sp))
          bL = 1.0_sp - okL
          rL(i) = okL * rl_r + bL * w(i, 1, j, kl)
          uL(i) = okL * ul_r + bL * w(i, 4, j, kl)
          vL(i) = okL * vl_r + bL * w(i, 2, j, kl)
          wL(i) = okL * wl_r + bL * w(i, 3, j, kl)
          pL(i) = okL * pl_r + bL * w(i, 5, j, kl)
          rr_r = w(i, 1, j, kp) - 0.5_sp * sz(i, 1, j, kp)
          ur_r = w(i, 4, j, kp) - 0.5_sp * sz(i, 4, j, kp)
          vr_r = w(i, 2, j, kp) - 0.5_sp * sz(i, 2, j, kp)
          wr_r = w(i, 3, j, kp) - 0.5_sp * sz(i, 3, j, kp)
          pr_r = w(i, 5, j, kp) - 0.5_sp * sz(i, 5, j, kp)
          okR = (0.5_sp - sign(0.5_sp, RMIN - rr_r + 0.0_sp)) * &
                (0.5_sp - sign(0.5_sp, PMIN - pr_r + 0.0_sp))
          bR = 1.0_sp - okR
          rR(i) = okR * rr_r + bR * w(i, 1, j, kp)
          uR(i) = okR * ur_r + bR * w(i, 4, j, kp)
          vR(i) = okR * vr_r + bR * w(i, 2, j, kp)
          wR(i) = okR * wr_r + bR * w(i, 3, j, kp)
          pR(i) = okR * pr_r + bR * w(i, 5, j, kp)
        end do
        if (use_dc) then
          do concurrent (i = 1:nx) local(rLs,rRs,pLs,pRs,cL,cR,sL,sR,dL,dR,denom,denom_s,w_den,sM, &
               wtL,wtR,wtM,wL_s,wR_s,rK,uK,vK,wK,pK,dK,sK,sK_raw,eK,fk1,fk2,fk3,fk4,fk5,sK_m,cSK,eSK)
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
            wL_s = wtL + (1.0_sp - wtL - wtR) * wtM
            wR_s = 1.0_sp - wL_s
            rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL(i) + wR_s * uR(i)
            vK = wL_s * vL(i) + wR_s * vR(i); wK = wL_s * wL(i) + wR_s * wR(i)
            pK = wL_s * pLs + wR_s * pRs; dK = wL_s * dL + wR_s * dR
            sK_raw = wL_s * sL + wR_s * sR
            sK = wL_s * min(0.0_sp, sL) + wR_s * max(0.0_sp, sR)
            eK = pK * inv_gm1 + 0.5_sp * rK * (uK * uK + vK * vK + wK * wK)
            fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = fk1 * wK; fk5 = (eK + pK) * uK
            sK_m = sign(max(1.0e-12_sp, abs(sK_raw - sM)), sK_raw - sM)
            cSK = rK * dK / sK_m
            eSK = eK / rK + (sM - uK) * (sM + pK / (rK * dK))
            f1(i) = fk1 + sK * (cSK - rK)
            f4(i) = fk2 + sK * (cSK * sM - rK * uK)
            f2(i) = fk3 + sK * (cSK * vK - rK * vK)
            f3(i) = fk4 + sK * (cSK * wK - rK * wK)
            f5(i) = fk5 + sK * (cSK * eSK - eK)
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
            wL_s = wtL + (1.0_sp - wtL - wtR) * wtM
            wR_s = 1.0_sp - wL_s
            rK = wL_s * rLs + wR_s * rRs; uK = wL_s * uL(i) + wR_s * uR(i)
            vK = wL_s * vL(i) + wR_s * vR(i); wK = wL_s * wL(i) + wR_s * wR(i)
            pK = wL_s * pLs + wR_s * pRs; dK = wL_s * dL + wR_s * dR
            sK_raw = wL_s * sL + wR_s * sR
            sK = wL_s * min(0.0_sp, sL) + wR_s * max(0.0_sp, sR)
            eK = pK * inv_gm1 + 0.5_sp * rK * (uK * uK + vK * vK + wK * wK)
            fk1 = rK * uK; fk2 = fk1 * uK + pK; fk3 = fk1 * vK; fk4 = fk1 * wK; fk5 = (eK + pK) * uK
            sK_m = sign(max(1.0e-12_sp, abs(sK_raw - sM)), sK_raw - sM)
            cSK = rK * dK / sK_m
            eSK = eK / rK + (sM - uK) * (sM + pK / (rK * dK))
            f1(i) = fk1 + sK * (cSK - rK)
            f4(i) = fk2 + sK * (cSK * sM - rK * uK)
            f2(i) = fk3 + sK * (cSK * vK - rK * vK)
            f3(i) = fk4 + sK * (cSK * wK - rK * wK)
            f5(i) = fk5 + sK * (cSK * eSK - eK)
          end do
        end if
        if (k > 0) then
          if (stage2) then
            do i = 1, nx
              dd1 = dt_dx * (du(i, 1, j, k) + (p1(i) - f1(i)))
              dd2 = dt_dx * (du(i, 2, j, k) + (p2(i) - f2(i)))
              dd3 = dt_dx * (du(i, 3, j, k) + (p3(i) - f3(i)))
              dd4 = dt_dx * (du(i, 4, j, k) + (p4(i) - f4(i)))
              dd5 = dt_dx * (du(i, 5, j, k) + (p5(i) - f5(i)))
              rc  = max(RMIN, 0.5_sp * (u_out(i, 1, j, k) + u_cur(i, 1, j, k) + dd1))
              mxc = 0.5_sp * (u_out(i, 2, j, k) + u_cur(i, 2, j, k) + dd2)
              myc = 0.5_sp * (u_out(i, 3, j, k) + u_cur(i, 3, j, k) + dd3)
              mzc = 0.5_sp * (u_out(i, 4, j, k) + u_cur(i, 4, j, k) + dd4)
              enc = 0.5_sp * (u_out(i, 5, j, k) + u_cur(i, 5, j, k) + dd5)
              ke  = 0.5_sp * (mxc * mxc + myc * myc + mzc * mzc) / rc
              enc = max(enc, ke + emin)
              u_out(i, 1, j, k) = rc; u_out(i, 2, j, k) = mxc; u_out(i, 3, j, k) = myc
              u_out(i, 4, j, k) = mzc; u_out(i, 5, j, k) = enc
            end do
          else
            do i = 1, nx
              dd1 = dt_dx * (du(i, 1, j, k) + (p1(i) - f1(i)))
              dd2 = dt_dx * (du(i, 2, j, k) + (p2(i) - f2(i)))
              dd3 = dt_dx * (du(i, 3, j, k) + (p3(i) - f3(i)))
              dd4 = dt_dx * (du(i, 4, j, k) + (p4(i) - f4(i)))
              dd5 = dt_dx * (du(i, 5, j, k) + (p5(i) - f5(i)))
              rc  = max(RMIN, u_cur(i, 1, j, k) + dd1)
              mxc = u_cur(i, 2, j, k) + dd2
              myc = u_cur(i, 3, j, k) + dd3
              mzc = u_cur(i, 4, j, k) + dd4
              enc = u_cur(i, 5, j, k) + dd5
              ke  = 0.5_sp * (mxc * mxc + myc * myc + mzc * mzc) / rc
              enc = max(enc, ke + emin)
              u_out(i, 1, j, k) = rc; u_out(i, 2, j, k) = mxc; u_out(i, 3, j, k) = myc
              u_out(i, 4, j, k) = mzc; u_out(i, 5, j, k) = enc
            end do
          end if
        end if
        p1 = f1; p2 = f2; p3 = f3; p4 = f4; p5 = f5
      end do
    end do
  end subroutine euler3d_pencil_stage_sp

  !> Wave 66 (issue #119): Full SSP-RK2 pencil-batched SIMD 3D Euler step.
  pure subroutine euler3d_bench_step_pencil_sp(u, u1, w, sx, sy, sz, du, &
       nx, ny, nz, ldx, gam, dt_dx, use_dc)
    integer, intent(in) :: nx, ny, nz, ldx
    real(sp), intent(inout) :: u(ldx, 5, ny, nz), u1(ldx, 5, ny, nz)
    real(sp), intent(inout) :: w(ldx, 5, ny, nz), sx(ldx, 5, ny, nz)
    real(sp), intent(inout) :: sy(ldx, 5, ny, nz), sz(ldx, 5, ny, nz), du(ldx, 5, ny, nz)
    real(sp), intent(in) :: gam, dt_dx
    logical, intent(in) :: use_dc
    real(sp), parameter :: TH = 1.3_sp, RMIN = 1.0e-6_sp, PMIN = 1.0e-6_sp
    real(sp) :: gm1, rc, uc, vc, wc, pc, a, b, c
    integer :: stg, i, j, k, m, jm, jp, km, kp

    gm1 = gam - 1.0_sp
    do stg = 1, 2
      if (stg == 1) then
        do k = 1, nz
          do j = 1, ny
            do i = 1, nx
              rc = max(RMIN, u(i, 1, j, k))
              uc = u(i, 2, j, k) / rc; vc = u(i, 3, j, k) / rc; wc = u(i, 4, j, k) / rc
              pc = max(PMIN, gm1 * (u(i, 5, j, k) - 0.5_sp * rc * (uc * uc + vc * vc + wc * wc)))
              w(i, 1, j, k) = rc; w(i, 2, j, k) = uc; w(i, 3, j, k) = vc
              w(i, 4, j, k) = wc; w(i, 5, j, k) = pc
            end do
          end do
        end do
      else
        do k = 1, nz
          do j = 1, ny
            do i = 1, nx
              rc = max(RMIN, u1(i, 1, j, k))
              uc = u1(i, 2, j, k) / rc; vc = u1(i, 3, j, k) / rc; wc = u1(i, 4, j, k) / rc
              pc = max(PMIN, gm1 * (u1(i, 5, j, k) - 0.5_sp * rc * (uc * uc + vc * vc + wc * wc)))
              w(i, 1, j, k) = rc; w(i, 2, j, k) = uc; w(i, 3, j, k) = vc
              w(i, 4, j, k) = wc; w(i, 5, j, k) = pc
            end do
          end do
        end do
      end if
      do k = 1, nz
        km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
          do m = 1, 5
            a = TH * (w(1, m, j, k) - w(nx, m, j, k))
            b = 0.5_sp * (w(2, m, j, k) - w(nx, m, j, k))
            c = TH * (w(2, m, j, k) - w(1, m, j, k))
            sx(1, m, j, k) = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) + &
                             max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
            do i = 2, nx - 1
              a = TH * (w(i, m, j, k) - w(i - 1, m, j, k))
              b = 0.5_sp * (w(i + 1, m, j, k) - w(i - 1, m, j, k))
              c = TH * (w(i + 1, m, j, k) - w(i, m, j, k))
              sx(i, m, j, k) = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) + &
                               max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
            end do
            a = TH * (w(nx, m, j, k) - w(nx - 1, m, j, k))
            b = 0.5_sp * (w(1, m, j, k) - w(nx - 1, m, j, k))
            c = TH * (w(1, m, j, k) - w(nx, m, j, k))
            sx(nx, m, j, k) = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) + &
                              max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
            do i = 1, nx
              a = TH * (w(i, m, j, k) - w(i, m, jm, k))
              b = 0.5_sp * (w(i, m, jp, k) - w(i, m, jm, k))
              c = TH * (w(i, m, jp, k) - w(i, m, j, k))
              sy(i, m, j, k) = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) + &
                               max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
              a = TH * (w(i, m, j, k) - w(i, m, j, km))
              b = 0.5_sp * (w(i, m, j, kp) - w(i, m, j, km))
              c = TH * (w(i, m, j, kp) - w(i, m, j, k))
              sz(i, m, j, k) = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) + &
                               max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
            end do
          end do
        end do
      end do
      if (stg == 1) then
        call euler3d_pencil_stage_sp(u, w, sx, sy, sz, u1, du, nx, ny, nz, ldx, gam, dt_dx, .false., use_dc)
      else
        call euler3d_pencil_stage_sp(u1, w, sx, sy, sz, u, du, nx, ny, nz, ldx, gam, dt_dx, .true., use_dc)
      end if
    end do
  end subroutine euler3d_bench_step_pencil_sp

end module swirltran_euler3d
