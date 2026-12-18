!> Wave 34 pure standard Fortran 2018 3D D3Q19 Lattice Boltzmann fluid solver
!> and volumetric Beer-Lambert raymarcher.
!>
!> Terminal-free, zero external libraries, zero C interop, zero OpenMP directives.
!>   - Pull-fused SoA D3Q19 BGK fluid lattice f(nx, ny, nz, 0:18) with Guo (2002)
!>     second-order body forcing, periodic boundaries, and halfway bounce-back
!>     y-channel walls.
!>   - Semi-Lagrangian trilinear 3D passive dye advection + 3D vorticity magnitude
!>     (|curl u|) volumetric emission field.
!>   - Pure-Fortran Kay-Kajiya ray-box intersection and front-to-back Beer-Lambert
!>     volumetric raymarcher with directional self-shadowing and wireframe cube.
!>   - Verified against D3Q19 equilibrium moments, 3D mass/momentum conservation,
!>     analytic 3D shear-wave viscosity decay nu = (tau - 0.5) / 3, and 3D plane
!>     Poiseuille flow in test/check_3d.f90.
module swirltran_3d
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum_dp, bit_checksum_sp
  use swirltran_palette, only: palette_lut_t, DISPLAY_OLED, DISPLAY_CRT, &
       DISPLAY_VECTOR, DISPLAY_LCD
  implicit none
  private

  public :: FLUID3D_BC_PERIODIC, FLUID3D_BC_CHANNEL_Y
  public :: FLUID3D_PRESET_VORTEX_RINGS, FLUID3D_PRESET_PLUME, &
            FLUID3D_PRESET_SHEAR_WAVE, FLUID3D_PRESET_POISEUILLE, &
            FLUID3D_PRESET_TAYLOR_GREEN
  public :: FLUID3D_VIEW_EMISSION, FLUID3D_VIEW_QCRIT
  public :: FLUID3D_MAX_DIM, FLUID3D_MAX_CELLS
  public :: CX19, CY19, CZ19, W19, OPP19
  public :: fluid3d_sim_t, fluid3d_diag_t
  public :: fluid3d_init, fluid3d_destroy
  public :: fluid3d_init_vortex_rings, fluid3d_init_plume, fluid3d_init_taylor_green
  public :: fluid3d_init_shear_wave, fluid3d_init_poiseuille
  public :: fluid3d_step, fluid3d_pulse, fluid3d_orbit, fluid3d_zoom, fluid3d_set_cutaway
  public :: fluid3d_set_les, fluid3d_set_view
  public :: fluid3d_diagnostics, fluid3d_checksum
  public :: fluid3d_ray_box, fluid3d_render_scalar, fluid3d_render_rgb
  public :: FLUID3D_MAX_LIFT
  public :: lbm3d_eq_single, lbm3d_bench_step_sp
  public :: lbm3d_opt_ldx, lbm3d_opt_ldy, lbm3d_bench_step_opt_sp
  public :: lbm3d_bench_step_aa_sp

  integer, parameter :: FLUID3D_BC_PERIODIC  = 1
  integer, parameter :: FLUID3D_BC_CHANNEL_Y = 2

  integer, parameter :: FLUID3D_PRESET_VORTEX_RINGS = 1
  integer, parameter :: FLUID3D_PRESET_PLUME        = 2
  integer, parameter :: FLUID3D_PRESET_SHEAR_WAVE   = 3
  integer, parameter :: FLUID3D_PRESET_POISEUILLE   = 4
  integer, parameter :: FLUID3D_PRESET_TAYLOR_GREEN = 5

  integer, parameter :: FLUID3D_VIEW_EMISSION = 1
  integer, parameter :: FLUID3D_VIEW_QCRIT    = 2
  real(sp), parameter :: FLUID3D_MAX_LIFT = 0.60_sp

  integer, parameter :: FLUID3D_MAX_DIM   = 256
  integer, parameter :: FLUID3D_MAX_CELLS = 4194304  ! 160^3 / 128^3 x 2

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  real(sp), parameter :: PI_SP = 3.14159265358979323846_sp

  ! D3Q19 discrete velocity set (0 = rest, 1..6 = faces, 7..18 = edges).
  integer, parameter :: CX19(0:18) = [ &
        0,  1, -1,  0,  0,  0,  0,  1, -1,  1, -1,  1, -1,  1, -1,  0,  0,  0,  0 ]
  integer, parameter :: CY19(0:18) = [ &
        0,  0,  0,  1, -1,  0,  0,  1, -1, -1,  1,  0,  0,  0,  0,  1, -1,  1, -1 ]
  integer, parameter :: CZ19(0:18) = [ &
        0,  0,  0,  0,  0,  1, -1,  0,  0,  0,  0,  1, -1, -1,  1,  1, -1, -1,  1 ]
  integer, parameter :: OPP19(0:18) = [ &
        0,  2,  1,  4,  3,  6,  5,  8,  7, 10,  9, 12, 11, 14, 13, 16, 15, 18, 17 ]

  real(dp), parameter :: W0_DP = 1.0_dp / 3.0_dp
  real(dp), parameter :: W1_DP = 1.0_dp / 18.0_dp
  real(dp), parameter :: W2_DP = 1.0_dp / 36.0_dp
  real(dp), parameter :: W19(0:18) = [ &
        W0_DP, &
        W1_DP, W1_DP, W1_DP, W1_DP, W1_DP, W1_DP, &
        W2_DP, W2_DP, W2_DP, W2_DP, W2_DP, W2_DP, &
        W2_DP, W2_DP, W2_DP, W2_DP, W2_DP, W2_DP ]

  real(sp), parameter :: W0_SP = 1.0_sp / 3.0_sp
  real(sp), parameter :: W1_SP = 1.0_sp / 18.0_sp
  real(sp), parameter :: W2_SP = 1.0_sp / 36.0_sp

  type :: fluid3d_sim_t
    integer :: nx = 0, ny = 0, nz = 0
    integer :: bc_kind = FLUID3D_BC_PERIODIC
    integer :: preset_kind = FLUID3D_PRESET_VORTEX_RINGS
    integer :: step_count = 0
    real(dp) :: tau = 0.62_dp
    logical :: use_les = .false.
    real(dp) :: smag_cs = 0.14_dp
    integer :: view_mode = FLUID3D_VIEW_EMISSION
    real(dp) :: body_fx = 0.0_dp
    real(dp) :: g_buoy = 0.0_dp
    logical :: advect_dye = .true.
    logical :: auto_orbit = .true.
    logical :: show_box = .true.
    real(sp) :: cam_yaw = 0.62_sp
    real(sp) :: cam_pitch = 0.34_sp
    real(sp) :: cam_dist = 3.35_sp
    integer :: cut_axis = 0
    real(sp) :: cut_pos = 0.0_sp
    real(dp), allocatable :: f(:, :, :, :)
    real(dp), allocatable :: fn(:, :, :, :)
    real(dp), allocatable :: rho(:, :, :)
    real(dp), allocatable :: ux(:, :, :)
    real(dp), allocatable :: uy(:, :, :)
    real(dp), allocatable :: uz(:, :, :)
    real(sp), allocatable :: dye(:, :, :)
    real(sp), allocatable :: dye_tmp(:, :, :)
    real(sp), allocatable :: dye2(:, :, :)
    real(sp), allocatable :: dye2_tmp(:, :, :)
    real(sp), allocatable :: vis(:, :, :)
  end type fluid3d_sim_t

  type :: fluid3d_diag_t
    real(dp) :: mass = 0.0_dp
    real(dp) :: px = 0.0_dp
    real(dp) :: py = 0.0_dp
    real(dp) :: pz = 0.0_dp
    real(dp) :: ke = 0.0_dp
    real(dp) :: enstrophy = 0.0_dp
    real(dp) :: max_u = 0.0_dp
    real(dp) :: dye_mass = 0.0_dp
  end type fluid3d_diag_t

contains

  !> Single-cell D3Q19 equilibrium distribution f_eq(0:18).
  pure subroutine lbm3d_eq_single(rho, ux, uy, uz, feq)
    real(dp), intent(in) :: rho, ux, uy, uz
    real(dp), intent(out) :: feq(0:18)
    real(dp) :: u2, cu
    integer :: q

    u2 = 1.5_dp * (ux * ux + uy * uy + uz * uz)
    do q = 0, 18
      cu = real(CX19(q), dp) * ux + real(CY19(q), dp) * uy + real(CZ19(q), dp) * uz
      feq(q) = W19(q) * rho * (1.0_dp + 3.0_dp * cu + 4.5_dp * cu * cu - u2)
    end do
  end subroutine lbm3d_eq_single

  !> Allocate and initialize a 3D D3Q19 fluid lattice.
  subroutine fluid3d_init(sim, nx, ny, nz, tau, bc_kind, st)
    type(fluid3d_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny, nz, bc_kind
    real(dp), intent(in) :: tau
    type(status_t), intent(out) :: st
    integer(i64) :: ncells
    integer :: i, j, k, q

    st = status_ok()
    if (nx < 8 .or. ny < 8 .or. nz < 8 .or. &
        nx > FLUID3D_MAX_DIM .or. ny > FLUID3D_MAX_DIM .or. nz > FLUID3D_MAX_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'fluid3d_init: grid dimensions must be in [8, 256]')
      return
    end if
    ncells = int(nx, i64) * int(ny, i64) * int(nz, i64)
    if (ncells > int(FLUID3D_MAX_CELLS, i64)) then
      st = status_fail(STAT_INVALID_ARG, 'fluid3d_init: total 3D cells exceed safety ceiling')
      return
    end if
    if (.not. ieee_is_finite(tau)) then
      st = status_fail(STAT_INVALID_ARG, 'fluid3d_init: tau must be finite in (0.5005, 5.0]')
      return
    end if
    if (tau <= 0.5005_dp .or. tau > 5.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'fluid3d_init: tau must be finite in (0.5005, 5.0]')
      return
    end if
    if (bc_kind /= FLUID3D_BC_PERIODIC .and. bc_kind /= FLUID3D_BC_CHANNEL_Y) then
      st = status_fail(STAT_INVALID_ARG, 'fluid3d_init: unknown boundary condition')
      return
    end if

    sim%nx = nx
    sim%ny = ny
    sim%nz = nz
    sim%tau = tau
    sim%bc_kind = bc_kind
    sim%preset_kind = FLUID3D_PRESET_VORTEX_RINGS
    sim%step_count = 0
    sim%body_fx = 0.0_dp
    sim%g_buoy = 0.0_dp
    sim%advect_dye = .true.
    sim%auto_orbit = .true.
    sim%show_box = .true.
    sim%cam_yaw = 0.62_sp
    sim%cam_pitch = 0.34_sp
    sim%cam_dist = 3.35_sp
    sim%cut_axis = 0
    sim%cut_pos = 0.0_sp

    allocate(sim%f(nx, ny, nz, 0:18), sim%fn(nx, ny, nz, 0:18))
    allocate(sim%rho(nx, ny, nz), sim%ux(nx, ny, nz), sim%uy(nx, ny, nz), sim%uz(nx, ny, nz))
    allocate(sim%dye(nx, ny, nz), sim%dye_tmp(nx, ny, nz), sim%dye2(nx, ny, nz), &
         sim%dye2_tmp(nx, ny, nz), sim%vis(nx, ny, nz))

    do k = 1, nz; do j = 1, ny; do i = 1, nx
      sim%rho(i, j, k) = 1.0_dp
      sim%ux(i, j, k) = 0.0_dp
      sim%uy(i, j, k) = 0.0_dp
      sim%uz(i, j, k) = 0.0_dp
      sim%dye(i, j, k) = 0.0_sp
      sim%dye_tmp(i, j, k) = 0.0_sp
      sim%dye2(i, j, k) = 0.0_sp
      sim%dye2_tmp(i, j, k) = 0.0_sp
      sim%vis(i, j, k) = 0.0_sp
    end do; end do; end do
    do q = 0, 18
      do k = 1, nz; do j = 1, ny; do i = 1, nx
        sim%f(i, j, k, q) = W19(q)
        sim%fn(i, j, k, q) = W19(q)
      end do; end do; end do
    end do
  end subroutine fluid3d_init

  !> Release all allocated 3D arrays cleanly.
  subroutine fluid3d_destroy(sim)
    type(fluid3d_sim_t), intent(inout) :: sim
    if (allocated(sim%f))       deallocate(sim%f)
    if (allocated(sim%fn))      deallocate(sim%fn)
    if (allocated(sim%rho))     deallocate(sim%rho)
    if (allocated(sim%ux))      deallocate(sim%ux)
    if (allocated(sim%uy))      deallocate(sim%uy)
    if (allocated(sim%uz))      deallocate(sim%uz)
    if (allocated(sim%dye))      deallocate(sim%dye)
    if (allocated(sim%dye_tmp))  deallocate(sim%dye_tmp)
    if (allocated(sim%dye2))     deallocate(sim%dye2)
    if (allocated(sim%dye2_tmp)) deallocate(sim%dye2_tmp)
    if (allocated(sim%vis))      deallocate(sim%vis)
    sim%nx = 0; sim%ny = 0; sim%nz = 0
    sim%step_count = 0
  end subroutine fluid3d_destroy

  !> Seed colliding 3D glowing vortex rings with helical azimuthal reconnection mode.
  subroutine fluid3d_init_vortex_rings(sim, seed)
    type(fluid3d_sim_t), intent(inout) :: sim
    integer(i64), intent(in), optional :: seed
    integer :: nx, ny, nz, i, j, k
    real(dp) :: x, y, z, r_maj, r_core, phase_s
    real(dp) :: dx1, dy1, dz1, rc1, theta1, dtor1, w1, u_sw1
    real(dp) :: dx2, dy2, dz2, rc2, theta2, dtor2, w2, u_sw2
    real(dp) :: ux, uy, uz, feq(0:18)

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    sim%preset_kind = FLUID3D_PRESET_VORTEX_RINGS
    sim%bc_kind = FLUID3D_BC_PERIODIC
    sim%body_fx = 0.0_dp
    sim%g_buoy = 0.0_dp
    sim%advect_dye = .true.
    sim%step_count = 0

    phase_s = 0.0_dp
    if (present(seed)) phase_s = real(modulo(seed, 360_i64), dp) * PI_DP / 180.0_dp

    r_maj = 0.54_dp
    r_core = 0.16_dp

    do k = 1, nz; do j = 1, ny; do i = 1, nx
      x = 2.0_dp * (real(i, dp) - 0.5_dp) / real(nx, dp) - 1.0_dp
      y = 2.0_dp * (real(j, dp) - 0.5_dp) / real(ny, dp) - 1.0_dp
      z = 2.0_dp * (real(k, dp) - 0.5_dp) / real(nz, dp) - 1.0_dp

      ! Ring 1 at z = -0.34 moving +z (with gentle azimuthal waviness for 3D reconnection).
      dx1 = x - 0.04_dp
      dy1 = y
      rc1 = sqrt(dx1 * dx1 + dy1 * dy1)
      theta1 = atan2(dy1, dx1)
      dz1 = z + 0.34_dp + 0.035_dp * cos(3.0_dp * theta1 + phase_s)
      dtor1 = (rc1 - r_maj)**2 + dz1 * dz1
      w1 = exp(-dtor1 / (r_core * r_core))

      ! Ring 2 at z = +0.34 moving -z (tilted by 0.22 rad to trigger asymmetric 3D leapfrog).
      block
        real(dp) :: ca, sa, ux2, uy2_l, uz2_l
        ca = cos(0.22_dp); sa = sin(0.22_dp)
        dx2 = x + 0.04_dp
        dy2 = y * ca - (z - 0.34_dp) * sa
        dz2 = y * sa + (z - 0.34_dp) * ca
        rc2 = sqrt(dx2 * dx2 + dy2 * dy2)
        theta2 = atan2(dy2, dx2)
        dz2 = dz2 + 0.035_dp * sin(3.0_dp * theta2 + phase_s)
        dtor2 = (rc2 - r_maj)**2 + dz2 * dz2
        w2 = exp(-dtor2 / (r_core * r_core))

        ! Toroidal swirl + forward jet impulse (kept cleanly in Ma < 0.16 LBM regime).
        u_sw1 = 0.095_dp * w1
        u_sw2 = 0.095_dp * w2
        ux = 0.0_dp
        uy = 0.0_dp
        uz = 0.0_dp
        if (rc1 > 1.0e-6_dp) then
          ux = ux + u_sw1 * (dz1 / r_core) * (dx1 / rc1) - 0.032_dp * w1 * (dy1 / rc1)
          uy = uy + u_sw1 * (dz1 / r_core) * (dy1 / rc1) + 0.032_dp * w1 * (dx1 / rc1)
        end if
        uz = uz + 0.092_dp * exp(-((rc1 / (r_maj + 0.06_dp))**2) - (dz1 / (1.4_dp * r_core))**2) * &
                  (1.0_dp - 0.65_dp * (rc1 / (r_maj + 0.14_dp))**2)

        ux2 = 0.0_dp; uy2_l = 0.0_dp
        if (rc2 > 1.0e-6_dp) then
          ux2   = -u_sw2 * (dz2 / r_core) * (dx2 / rc2) + 0.032_dp * w2 * (dy2 / rc2)
          uy2_l = -u_sw2 * (dz2 / r_core) * (dy2 / rc2) - 0.032_dp * w2 * (dx2 / rc2)
        end if
        uz2_l = -0.092_dp * exp(-((rc2 / (r_maj + 0.06_dp))**2) - (dz2 / (1.4_dp * r_core))**2) * &
                (1.0_dp - 0.65_dp * (rc2 / (r_maj + 0.14_dp))**2)
        ! Inverse-rotate Ring 2 local velocity back into world (x, y, z) coordinates.
        ux = ux + ux2
        uy = uy + (uy2_l * ca + uz2_l * sa)
        uz = uz + (-uy2_l * sa + uz2_l * ca)
      end block

      ux = max(-0.11_dp, min(0.11_dp, ux))
      uy = max(-0.11_dp, min(0.11_dp, uy))
      uz = max(-0.11_dp, min(0.11_dp, uz))

      sim%rho(i, j, k) = 1.0_dp
      sim%ux(i, j, k) = ux
      sim%uy(i, j, k) = uy
      sim%uz(i, j, k) = uz
      sim%dye(i, j, k)  = real(min(1.0_dp, 1.05_dp * w1), sp)
      sim%dye2(i, j, k) = real(min(1.0_dp, 1.05_dp * w2), sp)
      call lbm3d_eq_single(1.0_dp, ux, uy, uz, feq)
      sim%f(i, j, k, :) = feq
      sim%fn(i, j, k, :) = feq
    end do; end do; end do
    call fluid3d_update_vis(sim)
  end subroutine fluid3d_init_vortex_rings

  !> Seed a rising buoyant 3D thermal smoke plume inside the cube.
  subroutine fluid3d_init_plume(sim, seed)
    type(fluid3d_sim_t), intent(inout) :: sim
    integer(i64), intent(in), optional :: seed
    integer :: nx, ny, nz, i, j, k
    real(dp) :: x, y, z, r2, puff, ph, uz, feq(0:18)

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    sim%preset_kind = FLUID3D_PRESET_PLUME
    sim%bc_kind = FLUID3D_BC_PERIODIC
    sim%body_fx = 0.0_dp
    sim%g_buoy = 0.0018_dp
    sim%advect_dye = .true.
    sim%step_count = 0

    ph = 0.0_dp
    if (present(seed)) ph = real(modulo(seed, 360_i64), dp) * PI_DP / 180.0_dp

    do k = 1, nz; do j = 1, ny; do i = 1, nx
      x = 2.0_dp * (real(i, dp) - 0.5_dp) / real(nx, dp) - 1.0_dp
      y = 2.0_dp * (real(j, dp) - 0.5_dp) / real(ny, dp) - 1.0_dp
      z = 2.0_dp * (real(k, dp) - 0.5_dp) / real(nz, dp) - 1.0_dp
      r2 = (x - 0.03_dp * cos(ph))**2 + (y - 0.03_dp * sin(ph))**2
      puff = exp(-(r2 / 0.075_dp + (z + 0.58_dp)**2 / 0.065_dp))
      uz = 0.055_dp * puff
      sim%rho(i, j, k) = 1.0_dp
      sim%ux(i, j, k) = 0.008_dp * puff * sin(3.0_dp * y + ph)
      sim%uy(i, j, k) = 0.008_dp * puff * cos(3.0_dp * x - ph)
      sim%uz(i, j, k) = uz
      sim%dye(i, j, k)  = real(puff, sp)
      sim%dye2(i, j, k) = 0.0_sp
      call lbm3d_eq_single(1.0_dp, sim%ux(i, j, k), sim%uy(i, j, k), uz, feq)
      sim%f(i, j, k, :) = feq
      sim%fn(i, j, k, :) = feq
    end do; end do; end do
    call fluid3d_update_vis(sim)
  end subroutine fluid3d_init_plume

  !> Seed Brachet et al. (1983) 3D Taylor-Green Vortex Breakdown on periodic [0, 2*pi]^3.
  !> Exhibits genuine 3D vortex stretching (enstrophy growth) impossible in 2D flows.
  subroutine fluid3d_init_taylor_green(sim, u0_in)
    type(fluid3d_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: u0_in
    integer :: nx, ny, nz, i, j, k
    real(dp) :: u0, x, y, z, rho, ux, uy, uz, feq(0:18)

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    sim%preset_kind = FLUID3D_PRESET_TAYLOR_GREEN
    sim%bc_kind = FLUID3D_BC_PERIODIC
    sim%body_fx = 0.0_dp
    sim%g_buoy = 0.0_dp
    sim%advect_dye = .false.
    sim%step_count = 0

    u0 = 0.085_dp
    if (present(u0_in)) u0 = max(0.01_dp, min(0.11_dp, abs(u0_in)))

    do k = 1, nz
      z = 2.0_dp * PI_DP * (real(k, dp) - 0.5_dp) / real(nz, dp)
      do j = 1, ny
        y = 2.0_dp * PI_DP * (real(j, dp) - 0.5_dp) / real(ny, dp)
        do i = 1, nx
          x = 2.0_dp * PI_DP * (real(i, dp) - 0.5_dp) / real(nx, dp)
          ux  =  u0 * sin(x) * cos(y) * cos(z)
          uy  = -u0 * cos(x) * sin(y) * cos(z)
          uz  =  0.0_dp
          rho = 1.0_dp + (3.0_dp / 16.0_dp) * u0 * u0 * (cos(2.0_dp * x) + cos(2.0_dp * y)) * &
                (cos(2.0_dp * z) + 2.0_dp)
          sim%rho(i, j, k) = rho
          sim%ux(i, j, k) = ux
          sim%uy(i, j, k) = uy
          sim%uz(i, j, k) = uz
          sim%dye(i, j, k)  = 0.0_sp
          sim%dye2(i, j, k) = 0.0_sp
          call lbm3d_eq_single(rho, ux, uy, uz, feq)
          sim%f(i, j, k, :) = feq
          sim%fn(i, j, k, :) = feq
        end do
      end do
    end do
    call fluid3d_update_vis(sim)
  end subroutine fluid3d_init_taylor_green

  !> Initialize exact 3D decaying shear wave u_x(y, z, 0) = u0 * cos(ky*y) * cos(kz*z)
  !> for analytical viscosity verification nu = (tau - 0.5) / 3.
  subroutine fluid3d_init_shear_wave(sim, u0)
    type(fluid3d_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: u0
    integer :: nx, ny, nz, i, j, k
    real(dp) :: ky, kz, y, z, ux, feq(0:18)

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    sim%preset_kind = FLUID3D_PRESET_SHEAR_WAVE
    sim%bc_kind = FLUID3D_BC_PERIODIC
    sim%body_fx = 0.0_dp
    sim%g_buoy = 0.0_dp
    sim%advect_dye = .false.
    sim%step_count = 0

    ky = 2.0_dp * PI_DP / real(ny, dp)
    kz = 2.0_dp * PI_DP / real(nz, dp)
    do k = 1, nz; do j = 1, ny; do i = 1, nx
      y = real(j - 1, dp) + 0.5_dp
      z = real(k - 1, dp) + 0.5_dp
      ux = u0 * cos(ky * y) * cos(kz * z)
      sim%rho(i, j, k) = 1.0_dp
      sim%ux(i, j, k) = ux
      sim%uy(i, j, k) = 0.0_dp
      sim%uz(i, j, k) = 0.0_dp
      sim%dye(i, j, k) = 0.0_sp
      sim%dye2(i, j, k) = 0.0_sp
      call lbm3d_eq_single(1.0_dp, ux, 0.0_dp, 0.0_dp, feq)
      sim%f(i, j, k, :) = feq
      sim%fn(i, j, k, :) = feq
    end do; end do; end do
    call fluid3d_update_vis(sim)
  end subroutine fluid3d_init_shear_wave

  !> Initialize 3D plane-Poiseuille channel flow driven by constant body force fx
  !> between halfway bounce-back walls at y = 0 and y = ny (periodic in x and z).
  subroutine fluid3d_init_poiseuille(sim, body_fx)
    type(fluid3d_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: body_fx
    integer :: nx, ny, nz, i, j, k
    real(dp) :: feq(0:18)

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    sim%preset_kind = FLUID3D_PRESET_POISEUILLE
    sim%bc_kind = FLUID3D_BC_CHANNEL_Y
    sim%body_fx = body_fx
    sim%g_buoy = 0.0_dp
    sim%advect_dye = .false.
    sim%step_count = 0

    call lbm3d_eq_single(1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, feq)
    do k = 1, nz; do j = 1, ny; do i = 1, nx
      sim%rho(i, j, k) = 1.0_dp
      sim%ux(i, j, k) = 0.0_dp
      sim%uy(i, j, k) = 0.0_dp
      sim%uz(i, j, k) = 0.0_dp
      sim%dye(i, j, k) = 0.0_sp
      sim%dye2(i, j, k) = 0.0_sp
      sim%f(i, j, k, :) = feq
      sim%fn(i, j, k, :) = feq
    end do; end do; end do
    call fluid3d_update_vis(sim)
  end subroutine fluid3d_init_poiseuille

  !> Advance the 3D D3Q19 lattice + optional 3D passive dye by one timestep.
  subroutine fluid3d_step(sim)
    type(fluid3d_sim_t), intent(inout) :: sim
    integer :: nx, ny, nz, i, j, k, im, ip, jm, jp, km, kp
    real(dp) :: inv_tau, om1, g_fac, fx, fz, rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca
    real(dp) :: inv_t_loc, om1_loc, g_fac_loc, tau0, cs2_18, tau_eff
    real(dp) :: pxx, pyy, pzz, pxy, pxz, pyz, q_pi
    real(dp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18
    real(dp) :: dye_mean, dye_sum, g1, g2, fx3, fz3
    real(dp), allocatable :: f_swap(:, :, :, :)
    logical :: is_chan, has_f, do_les

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    if (nx <= 0 .or. ny <= 0 .or. nz <= 0) return

    tau0 = sim%tau
    inv_tau = 1.0_dp / tau0
    om1 = 1.0_dp - inv_tau
    g_fac = 1.0_dp - 0.5_dp * inv_tau
    do_les = sim%use_les .and. (sim%smag_cs > 0.0_dp)
    cs2_18 = 18.0_dp * sim%smag_cs * sim%smag_cs
    is_chan = (sim%bc_kind == FLUID3D_BC_CHANNEL_Y)
    has_f = (abs(sim%body_fx) > 0.0_dp .or. abs(sim%g_buoy) > 0.0_dp)

    ! Enforce exact zero-net-force Boussinesq buoyancy in periodic cubes so mean(uz) never runs away.
    dye_mean = 0.0_dp
    if (abs(sim%g_buoy) > 0.0_dp) then
      dye_sum = 0.0_dp
      do k = 1, nz; do j = 1, ny; do i = 1, nx
        dye_sum = dye_sum + real(sim%dye(i, j, k), dp)
      end do; end do; end do
      dye_mean = dye_sum / real(max(1, nx * ny * nz), dp)
    end if

    do concurrent (k = 1:nz, j = 1:ny) local( &
         km, kp, jm, jp, i, im, ip, fx, fz, rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca, &
         inv_t_loc, om1_loc, g_fac_loc, tau_eff, pxx, pyy, pzz, pxy, pxz, pyz, q_pi, &
         g1, g2, fx3, fz3, &
         f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18)
      km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
      jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
      do i = 1, nx
        im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
        f0 = sim%f(i,  j, k,  0)
        f1 = sim%f(im, j, k,  1); f2 = sim%f(ip, j, k,  2)
        f5 = sim%f(i,  j, km, 5); f6 = sim%f(i,  j, kp, 6)
        f11 = sim%f(im, j, km, 11); f12 = sim%f(ip, j, kp, 12)
        f13 = sim%f(im, j, kp, 13); f14 = sim%f(ip, j, km, 14)

        if (is_chan .and. j == 1) then
          f3  = sim%f(i, j, k,  4); f7  = sim%f(i, j, k,  8)
          f10 = sim%f(i, j, k,  9); f15 = sim%f(i, j, k, 16)
          f17 = sim%f(i, j, k, 18)
        else
          f3  = sim%f(i,  jm, k,  3); f7  = sim%f(im, jm, k,  7)
          f10 = sim%f(ip, jm, k, 10); f15 = sim%f(i,  jm, km, 15)
          f17 = sim%f(i,  jm, kp, 17)
        end if
        if (is_chan .and. j == ny) then
          f4  = sim%f(i, j, k,  3); f8  = sim%f(i, j, k,  7)
          f9  = sim%f(i, j, k, 10); f16 = sim%f(i, j, k, 15)
          f18 = sim%f(i, j, k, 17)
        else
          f4  = sim%f(i,  jp, k,  4); f8  = sim%f(ip, jp, k,  8)
          f9  = sim%f(im, jp, k,  9); f16 = sim%f(i,  jp, kp, 16)
          f18 = sim%f(i,  jp, km, 18)
        end if

        rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
              f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
        if (rho < 0.2_dp) rho = 0.2_dp
        irho = 1.0_dp / rho

        fx = sim%body_fx
        fz = 0.0_dp
        if (abs(sim%g_buoy) > 0.0_dp) then
          fz = sim%g_buoy * (real(sim%dye(i, j, k), dp) - dye_mean)
        end if

        ux = ((f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) + 0.5_dp * fx) * irho
        uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
        uz = ((f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) + 0.5_dp * fz) * irho

        sim%rho(i, j, k) = rho
        sim%ux(i, j, k) = ux
        sim%uy(i, j, k) = uy
        sim%uz(i, j, k) = uz

        u2 = 1.0_dp - 1.5_dp * (ux * ux + uy * uy + uz * uz)
        if (do_les) then
          ! Exact local algebraic Smagorinsky LES from non-equilibrium stress Pi^(1) (zero neighbor reads).
          pxx = (f1 + f2 + f7 + f8 + f9 + f10 + f11 + f12 + f13 + f14) - rho * (W0_DP + ux * ux)
          pyy = (f3 + f4 + f7 + f8 + f9 + f10 + f15 + f16 + f17 + f18) - rho * (W0_DP + uy * uy)
          pzz = (f5 + f6 + f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18) - rho * (W0_DP + uz * uz)
          pxy = (f7 + f8 - f9 - f10) - rho * ux * uy
          pxz = (f11 + f12 - f13 - f14) - rho * ux * uz
          pyz = (f15 + f16 - f17 - f18) - rho * uy * uz
          q_pi = sqrt(max(0.0_dp, 2.0_dp * (pxx * pxx + pyy * pyy + pzz * pzz + &
                                            2.0_dp * (pxy * pxy + pxz * pxz + pyz * pyz))))
          tau_eff = 0.5_dp * (tau0 + sqrt(tau0 * tau0 + cs2_18 * q_pi * irho))
          inv_t_loc = 1.0_dp / tau_eff
          om1_loc = 1.0_dp - inv_t_loc
          g_fac_loc = 1.0_dp - 0.5_dp * inv_t_loc
        else
          inv_t_loc = inv_tau
          om1_loc = om1
          g_fac_loc = g_fac
        end if
        b0 = inv_t_loc * W0_DP * rho
        b1 = inv_t_loc * W1_DP * rho
        b2 = inv_t_loc * W2_DP * rho

        if (.not. has_f) then
          sim%fn(i, j, k, 0) = om1_loc * f0 + b0 * u2
          c3 = 3.0_dp * ux; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 1) = om1_loc * f1 + b1 * (ca + c3); sim%fn(i, j, k, 2) = om1_loc * f2 + b1 * (ca - c3)
          c3 = 3.0_dp * uy; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 3) = om1_loc * f3 + b1 * (ca + c3); sim%fn(i, j, k, 4) = om1_loc * f4 + b1 * (ca - c3)
          c3 = 3.0_dp * uz; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 5) = om1_loc * f5 + b1 * (ca + c3); sim%fn(i, j, k, 6) = om1_loc * f6 + b1 * (ca - c3)
          c = ux + uy; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 7) = om1_loc * f7 + b2 * (ca + c3); sim%fn(i, j, k, 8) = om1_loc * f8 + b2 * (ca - c3)
          c = ux - uy; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 9) = om1_loc * f9 + b2 * (ca + c3); sim%fn(i, j, k, 10) = om1_loc * f10 + b2 * (ca - c3)
          c = ux + uz; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 11) = om1_loc * f11 + b2 * (ca + c3); sim%fn(i, j, k, 12) = om1_loc * f12 + b2 * (ca - c3)
          c = ux - uz; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 13) = om1_loc * f13 + b2 * (ca + c3); sim%fn(i, j, k, 14) = om1_loc * f14 + b2 * (ca - c3)
          c = uy + uz; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 15) = om1_loc * f15 + b2 * (ca + c3); sim%fn(i, j, k, 16) = om1_loc * f16 + b2 * (ca - c3)
          c = uy - uz; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 17) = om1_loc * f17 + b2 * (ca + c3); sim%fn(i, j, k, 18) = om1_loc * f18 + b2 * (ca - c3)
        else
          g1 = g_fac_loc * W1_DP; g2 = g_fac_loc * W2_DP
          fx3 = -3.0_dp * ux * fx; fz3 = -3.0_dp * uz * fz
          sim%fn(i, j, k, 0) = om1_loc * f0 + b0 * u2 + g_fac_loc * W0_DP * (fx3 + fz3)
          c3 = 3.0_dp * ux; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 1) = om1_loc * f1 + b1 * (ca + c3) + g1 * ((3.0_dp + 6.0_dp * ux) * fx + fz3)
          sim%fn(i, j, k, 2) = om1_loc * f2 + b1 * (ca - c3) + g1 * ((-3.0_dp + 6.0_dp * ux) * fx + fz3)
          c3 = 3.0_dp * uy; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 3) = om1_loc * f3 + b1 * (ca + c3) + g1 * (fx3 + fz3)
          sim%fn(i, j, k, 4) = om1_loc * f4 + b1 * (ca - c3) + g1 * (fx3 + fz3)
          c3 = 3.0_dp * uz; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 5) = om1_loc * f5 + b1 * (ca + c3) + g1 * (fx3 + (3.0_dp + 6.0_dp * uz) * fz)
          sim%fn(i, j, k, 6) = om1_loc * f6 + b1 * (ca - c3) + g1 * (fx3 + (-3.0_dp + 6.0_dp * uz) * fz)
          c = ux + uy; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 7) = om1_loc * f7 + b2 * (ca + c3) + g2 * ((3.0_dp * (1.0_dp - ux) + 9.0_dp * c) * fx + fz3)
          sim%fn(i, j, k, 8) = om1_loc * f8 + b2 * (ca - c3) + g2 * ((3.0_dp * (-1.0_dp - ux) + 9.0_dp * c) * fx + fz3)
          c = ux - uy; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 9)  = om1_loc * f9  + b2 * (ca + c3) + g2 * ((3.0_dp * (1.0_dp - ux) + 9.0_dp * c) * fx + fz3)
          sim%fn(i, j, k, 10) = om1_loc * f10 + b2 * (ca - c3) + g2 * ((3.0_dp * (-1.0_dp - ux) + 9.0_dp * c) * fx + fz3)
          c = ux + uz; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 11) = om1_loc * f11 + b2 * (ca + c3) + g2 * ((3.0_dp * (1.0_dp - ux) + 9.0_dp * c) * fx + &
                                                                   (3.0_dp * (1.0_dp - uz) + 9.0_dp * c) * fz)
          sim%fn(i, j, k, 12) = om1_loc * f12 + b2 * (ca - c3) + g2 * ((3.0_dp * (-1.0_dp - ux) + 9.0_dp * c) * fx + &
                                                                   (3.0_dp * (-1.0_dp - uz) + 9.0_dp * c) * fz)
          c = ux - uz; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 13) = om1_loc * f13 + b2 * (ca + c3) + g2 * ((3.0_dp * (1.0_dp - ux) + 9.0_dp * c) * fx + &
                                                                   (3.0_dp * (-1.0_dp - uz) - 9.0_dp * c) * fz)
          sim%fn(i, j, k, 14) = om1_loc * f14 + b2 * (ca - c3) + g2 * ((3.0_dp * (-1.0_dp - ux) + 9.0_dp * c) * fx + &
                                                                   (3.0_dp * (1.0_dp - uz) - 9.0_dp * c) * fz)
          c = uy + uz; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 15) = om1_loc * f15 + b2 * (ca + c3) + g2 * (fx3 + (3.0_dp * (1.0_dp - uz) + 9.0_dp * c) * fz)
          sim%fn(i, j, k, 16) = om1_loc * f16 + b2 * (ca - c3) + g2 * (fx3 + (3.0_dp * (-1.0_dp - uz) + 9.0_dp * c) * fz)
          c = uy - uz; c3 = 3.0_dp * c; ca = u2 + 0.5_dp * c3 * c3
          sim%fn(i, j, k, 17) = om1_loc * f17 + b2 * (ca + c3) + g2 * (fx3 + (3.0_dp * (-1.0_dp - uz) - 9.0_dp * c) * fz)
          sim%fn(i, j, k, 18) = om1_loc * f18 + b2 * (ca - c3) + g2 * (fx3 + (3.0_dp * (1.0_dp - uz) - 9.0_dp * c) * fz)
        end if
      end do
    end do

    ! Zero-copy descriptor swap f <-> fn.
    call move_alloc(sim%f, f_swap)
    call move_alloc(sim%fn, sim%f)
    call move_alloc(f_swap, sim%fn)

    if (sim%advect_dye) then
      call advect_dye_3d(sim)
    end if
    sim%step_count = sim%step_count + 1

    if (sim%auto_orbit) then
      sim%cam_yaw = modulo(sim%cam_yaw + 0.014_sp, 2.0_sp * PI_SP)
    end if
    call fluid3d_update_vis(sim)
  end subroutine fluid3d_step

  !> Semi-Lagrangian 3D trilinear dye advection + optional plume emitter.
  pure subroutine advect_dye_3d(sim)
    type(fluid3d_sim_t), intent(inout) :: sim
    integer :: nx, ny, nz, i, j, k, i0, j0, k0, i1, j1, k1
    real(sp) :: xb, yb, zb, fx, fy, fz, c00, c10, c01, c11, c0, c1, val
    real(sp) :: x, y, z, r2, nozzle, damp

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    damp = merge(0.996_sp, 0.9992_sp, sim%preset_kind == FLUID3D_PRESET_PLUME)

    do concurrent (k = 1:nz, j = 1:ny) local( &
         i, xb, yb, zb, i0, j0, k0, i1, j1, k1, fx, fy, fz, &
         c00, c10, c01, c11, c0, c1, val, x, y, z, r2, nozzle)
      do i = 1, nx
        xb = real(i, sp) - real(sim%ux(i, j, k), sp)
        yb = real(j, sp) - real(sim%uy(i, j, k), sp)
        zb = real(k, sp) - real(sim%uz(i, j, k), sp)

        xb = modulo(xb - 1.0_sp, real(nx, sp)) + 1.0_sp
        if (sim%bc_kind == FLUID3D_BC_CHANNEL_Y) then
          yb = max(1.0_sp, min(real(ny, sp), yb))
        else
          yb = modulo(yb - 1.0_sp, real(ny, sp)) + 1.0_sp
        end if
        zb = modulo(zb - 1.0_sp, real(nz, sp)) + 1.0_sp

        i0 = min(nx, max(1, int(floor(xb))))
        j0 = min(ny, max(1, int(floor(yb))))
        k0 = min(nz, max(1, int(floor(zb))))
        i1 = merge(1, i0 + 1, i0 == nx)
        if (sim%bc_kind == FLUID3D_BC_CHANNEL_Y) then
          j1 = min(ny, j0 + 1)
        else
          j1 = merge(1, j0 + 1, j0 == ny)
        end if
        k1 = merge(1, k0 + 1, k0 == nz)

        fx = xb - real(i0, sp)
        fy = yb - real(j0, sp)
        fz = zb - real(k0, sp)

        c00 = sim%dye(i0, j0, k0) * (1.0_sp - fx) + sim%dye(i1, j0, k0) * fx
        c10 = sim%dye(i0, j1, k0) * (1.0_sp - fx) + sim%dye(i1, j1, k0) * fx
        c01 = sim%dye(i0, j0, k1) * (1.0_sp - fx) + sim%dye(i1, j0, k1) * fx
        c11 = sim%dye(i0, j1, k1) * (1.0_sp - fx) + sim%dye(i1, j1, k1) * fx
        c0 = c00 * (1.0_sp - fy) + c10 * fy
        c1 = c01 * (1.0_sp - fy) + c11 * fy
        val = (c0 * (1.0_sp - fz) + c1 * fz) * damp

        if (sim%preset_kind == FLUID3D_PRESET_PLUME) then
          x = 2.0_sp * (real(i, sp) - 0.5_sp) / real(nx, sp) - 1.0_sp
          y = 2.0_sp * (real(j, sp) - 0.5_sp) / real(ny, sp) - 1.0_sp
          z = 2.0_sp * (real(k, sp) - 0.5_sp) / real(nz, sp) - 1.0_sp
          if (z < -0.62_sp) then
            r2 = x * x + y * y
            nozzle = exp(-(r2 / 0.055_sp + (z + 0.78_sp)**2 / 0.025_sp))
            val = max(val, nozzle)
          else if (z > 0.80_sp) then
            val = val * 0.88_sp
          end if
        end if
        sim%dye_tmp(i, j, k) = max(0.0_sp, min(1.0_sp, val))

        if (sim%preset_kind == FLUID3D_PRESET_VORTEX_RINGS) then
          c00 = sim%dye2(i0, j0, k0) * (1.0_sp - fx) + sim%dye2(i1, j0, k0) * fx
          c10 = sim%dye2(i0, j1, k0) * (1.0_sp - fx) + sim%dye2(i1, j1, k0) * fx
          c01 = sim%dye2(i0, j0, k1) * (1.0_sp - fx) + sim%dye2(i1, j0, k1) * fx
          c11 = sim%dye2(i0, j1, k1) * (1.0_sp - fx) + sim%dye2(i1, j1, k1) * fx
          c0 = c00 * (1.0_sp - fy) + c10 * fy
          c1 = c01 * (1.0_sp - fy) + c11 * fy
          sim%dye2_tmp(i, j, k) = max(0.0_sp, min(1.0_sp, (c0 * (1.0_sp - fz) + c1 * fz) * damp))
        end if
      end do
    end do

    do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
      sim%dye(i, j, k) = sim%dye_tmp(i, j, k)
      if (sim%preset_kind == FLUID3D_PRESET_VORTEX_RINGS) sim%dye2(i, j, k) = sim%dye2_tmp(i, j, k)
    end do
  end subroutine advect_dye_3d

  !> Recompute volumetric visual scalar vis(nx, ny, nz) blending dye, |curl u|, or Q-criterion.
  pure subroutine fluid3d_update_vis(sim)
    type(fluid3d_sim_t), intent(inout) :: sim
    integer :: nx, ny, nz, i, j, k, im, ip, jm, jp, km, kp
    real(sp) :: wx, wy, wz, wmag, d
    real(sp) :: ux_x, ux_y, ux_z, uy_x, uy_y, uy_z, uz_x, uz_y, uz_z
    real(sp) :: sxy, sxz, syz, s2, om2, qcrit

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    do concurrent (k = 1:nz, j = 1:ny) local(km, kp, jm, jp, i, im, ip, wx, wy, wz, wmag, d, &
         ux_x, ux_y, ux_z, uy_x, uy_y, uy_z, uz_x, uz_y, uz_z, sxy, sxz, syz, s2, om2, qcrit)
      km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
      if (sim%bc_kind == FLUID3D_BC_CHANNEL_Y) then
        jm = max(1, j - 1); jp = min(ny, j + 1)
      else
        jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
      end if
      do i = 1, nx
        im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
        ux_x = 0.5_sp * real(sim%ux(ip, j, k) - sim%ux(im, j, k), sp)
        ux_y = 0.5_sp * real(sim%ux(i, jp, k) - sim%ux(i, jm, k), sp)
        ux_z = 0.5_sp * real(sim%ux(i, j, kp) - sim%ux(i, j, km), sp)
        uy_x = 0.5_sp * real(sim%uy(ip, j, k) - sim%uy(im, j, k), sp)
        uy_y = 0.5_sp * real(sim%uy(i, jp, k) - sim%uy(i, jm, k), sp)
        uy_z = 0.5_sp * real(sim%uy(i, j, kp) - sim%uy(i, j, km), sp)
        uz_x = 0.5_sp * real(sim%uz(ip, j, k) - sim%uz(im, j, k), sp)
        uz_y = 0.5_sp * real(sim%uz(i, jp, k) - sim%uz(i, jm, k), sp)
        uz_z = 0.5_sp * real(sim%uz(i, j, kp) - sim%uz(i, j, km), sp)
        wx = uz_y - uy_z
        wy = ux_z - uz_x
        wz = uy_x - ux_y
        wmag = sqrt(wx * wx + wy * wy + wz * wz)
        if (sim%view_mode == FLUID3D_VIEW_QCRIT) then
          ! Positive rotation excess Q = 0.5*(||Omega||^2 - ||S||^2) in the current frame.
          sxy = 0.5_sp * (ux_y + uy_x)
          sxz = 0.5_sp * (ux_z + uz_x)
          syz = 0.5_sp * (uy_z + uz_y)
          s2 = ux_x * ux_x + uy_y * uy_y + uz_z * uz_z + 2.0_sp * (sxy * sxy + sxz * sxz + syz * syz)
          om2 = 0.5_sp * (wx * wx + wy * wy + wz * wz)
          qcrit = max(0.0_sp, 0.5_sp * (om2 - s2))
          sim%vis(i, j, k) = min(1.0_sp, sqrt(qcrit) * 38.0_sp)
        else if (sim%preset_kind == FLUID3D_PRESET_VORTEX_RINGS) then
          d = max(sim%dye(i, j, k), sim%dye2(i, j, k))
          sim%vis(i, j, k) = max(0.0_sp, min(1.0_sp, 0.85_sp * d + 0.70_sp * min(1.0_sp, wmag * 14.0_sp)))
        else if (sim%preset_kind == FLUID3D_PRESET_TAYLOR_GREEN) then
          ! Dual-channel 3D vortex stretching: |w_z| golden columns + |w_xy| electric cyan ribs.
          sim%dye(i, j, k)  = min(1.0_sp, abs(wz) * 28.0_sp)
          sim%dye2(i, j, k) = min(1.0_sp, sqrt(wx * wx + wy * wy) * 32.0_sp)
          sim%vis(i, j, k)  = max(0.0_sp, min(1.0_sp, (wmag * 26.0_sp - 0.16_sp) * 1.18_sp))
        else
          d = sim%dye(i, j, k)
          sim%dye2(i, j, k) = min(1.0_sp, wmag * 16.0_sp)
          sim%vis(i, j, k) = max(0.0_sp, min(1.0_sp, 0.85_sp * d + 0.70_sp * min(1.0_sp, wmag * 14.0_sp)))
        end if
      end do
    end do
  end subroutine fluid3d_update_vis

  !> Inject a fresh glowing 3D swirl puff / vortex impulse at the center.
  subroutine fluid3d_pulse(sim)
    type(fluid3d_sim_t), intent(inout) :: sim
    integer :: nx, ny, nz, i, j, k
    real(dp) :: x, y, z, r2, w, ux, uy, uz, feq(0:18), rho

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    if (nx <= 0) return

    do k = 1, nz; do j = 1, ny; do i = 1, nx
      x = 2.0_dp * (real(i, dp) - 0.5_dp) / real(nx, dp) - 1.0_dp
      y = 2.0_dp * (real(j, dp) - 0.5_dp) / real(ny, dp) - 1.0_dp
      z = 2.0_dp * (real(k, dp) - 0.5_dp) / real(nz, dp) - 1.0_dp
      r2 = x * x + y * y + (z + 0.25_dp)**2
      w = exp(-r2 / 0.08_dp)
      if (w > 0.02_dp) then
        rho = sim%rho(i, j, k)
        ux = max(-0.11_dp, min(0.11_dp, sim%ux(i, j, k) - 0.06_dp * y * w))
        uy = max(-0.11_dp, min(0.11_dp, sim%uy(i, j, k) + 0.06_dp * x * w))
        uz = max(-0.11_dp, min(0.11_dp, sim%uz(i, j, k) + 0.06_dp * w))
        sim%ux(i, j, k) = ux
        sim%uy(i, j, k) = uy
        sim%uz(i, j, k) = uz
        sim%dye(i, j, k) = min(1.0_sp, sim%dye(i, j, k) + real(0.85_dp * w, sp))
        call lbm3d_eq_single(rho, ux, uy, uz, feq)
        sim%f(i, j, k, :) = feq
      end if
    end do; end do; end do
    call fluid3d_update_vis(sim)
  end subroutine fluid3d_pulse

  !> Increment interactive 3D camera orbit angles safely.
  pure subroutine fluid3d_orbit(sim, dyaw, dpitch)
    type(fluid3d_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: dyaw, dpitch

    sim%cam_yaw = modulo(sim%cam_yaw + dyaw, 2.0_sp * PI_SP)
    sim%cam_pitch = max(-1.35_sp, min(1.35_sp, sim%cam_pitch + dpitch))
  end subroutine fluid3d_orbit

  !> Scale 3D camera distance safely within [1.95, 5.50].
  pure subroutine fluid3d_zoom(sim, factor)
    type(fluid3d_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: factor
    if (ieee_is_finite(factor) .and. factor > 0.0_sp) then
      sim%cam_dist = max(1.95_sp, min(5.50_sp, sim%cam_dist * factor))
    end if
  end subroutine fluid3d_zoom

  !> Set interactive 3D cutaway slice axis (0=off, 1=X, 2=Y, 3=Z) and position in [-0.85, 0.85].
  pure subroutine fluid3d_set_cutaway(sim, axis, pos)
    type(fluid3d_sim_t), intent(inout) :: sim
    integer, intent(in) :: axis
    real(sp), intent(in), optional :: pos
    sim%cut_axis = max(0, min(3, axis))
    if (present(pos)) then
      if (ieee_is_finite(pos)) sim%cut_pos = max(-0.85_sp, min(0.85_sp, pos))
    end if
  end subroutine fluid3d_set_cutaway

  !> Enable/disable local algebraic Smagorinsky LES subgrid eddy-viscosity model.
  pure subroutine fluid3d_set_les(sim, enabled, cs)
    type(fluid3d_sim_t), intent(inout) :: sim
    logical, intent(in) :: enabled
    real(dp), intent(in), optional :: cs
    sim%use_les = enabled
    if (present(cs)) then
      if (ieee_is_finite(cs)) sim%smag_cs = max(0.0_dp, min(0.40_dp, cs))
    end if
  end subroutine fluid3d_set_les

  !> Switch volumetric view mode (FLUID3D_VIEW_EMISSION or FLUID3D_VIEW_QCRIT).
  pure subroutine fluid3d_set_view(sim, view_mode)
    type(fluid3d_sim_t), intent(inout) :: sim
    integer, intent(in) :: view_mode
    if (view_mode == FLUID3D_VIEW_QCRIT) then
      sim%view_mode = FLUID3D_VIEW_QCRIT
    else
      sim%view_mode = FLUID3D_VIEW_EMISSION
    end if
    if (allocated(sim%vis)) call fluid3d_update_vis(sim)
  end subroutine fluid3d_set_view

  !> Exact double-precision pairwise diagnostics for mass, momentum, KE, and 3D enstrophy.
  subroutine fluid3d_diagnostics(sim, dg)
    type(fluid3d_sim_t), intent(in) :: sim
    type(fluid3d_diag_t), intent(out) :: dg
    integer :: nx, ny, nz, i, j, k, im, ip, jm, jp, km, kp
    real(dp) :: r_sl(FLUID3D_MAX_DIM), px_sl(FLUID3D_MAX_DIM), py_sl(FLUID3D_MAX_DIM)
    real(dp) :: pz_sl(FLUID3D_MAX_DIM), ke_sl(FLUID3D_MAX_DIM), d_sl(FLUID3D_MAX_DIM), en_sl(FLUID3D_MAX_DIM)
    real(dp) :: row_r(FLUID3D_MAX_DIM), row_px(FLUID3D_MAX_DIM), row_py(FLUID3D_MAX_DIM)
    real(dp) :: row_pz(FLUID3D_MAX_DIM), row_ke(FLUID3D_MAX_DIM), row_d(FLUID3D_MAX_DIM), row_en(FLUID3D_MAX_DIM)
    real(dp) :: col_r(FLUID3D_MAX_DIM), col_px(FLUID3D_MAX_DIM), col_py(FLUID3D_MAX_DIM)
    real(dp) :: col_pz(FLUID3D_MAX_DIM), col_ke(FLUID3D_MAX_DIM), col_d(FLUID3D_MAX_DIM), col_en(FLUID3D_MAX_DIM)
    real(dp) :: u2, umax, wx, wy, wz

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    umax = 0.0_dp
    do k = 1, nz
      km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
      do j = 1, ny
        if (sim%bc_kind == FLUID3D_BC_CHANNEL_Y) then
          jm = max(1, j - 1); jp = min(ny, j + 1)
        else
          jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
        end if
        do i = 1, nx
          im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
          u2 = sim%ux(i, j, k)**2 + sim%uy(i, j, k)**2 + sim%uz(i, j, k)**2
          if (u2 > umax) umax = u2
          wx = 0.5_dp * ((sim%uz(i, jp, k) - sim%uz(i, jm, k)) - (sim%uy(i, j, kp) - sim%uy(i, j, km)))
          wy = 0.5_dp * ((sim%ux(i, j, kp) - sim%ux(i, j, km)) - (sim%uz(ip, j, k) - sim%uz(im, j, k)))
          wz = 0.5_dp * ((sim%uy(ip, j, k) - sim%uy(im, j, k)) - (sim%ux(i, jp, k) - sim%ux(i, jm, k)))
          row_r(i) = sim%rho(i, j, k)
          row_px(i) = sim%rho(i, j, k) * sim%ux(i, j, k)
          row_py(i) = sim%rho(i, j, k) * sim%uy(i, j, k)
          row_pz(i) = sim%rho(i, j, k) * sim%uz(i, j, k)
          row_ke(i) = 0.5_dp * sim%rho(i, j, k) * u2
          row_en(i) = 0.5_dp * (wx * wx + wy * wy + wz * wz)
          row_d(i) = real(sim%dye(i, j, k), dp)
        end do
        col_r(j) = pairwise_sum_dp(row_r, 1, nx)
        col_px(j) = pairwise_sum_dp(row_px, 1, nx)
        col_py(j) = pairwise_sum_dp(row_py, 1, nx)
        col_pz(j) = pairwise_sum_dp(row_pz, 1, nx)
        col_ke(j) = pairwise_sum_dp(row_ke, 1, nx)
        col_en(j) = pairwise_sum_dp(row_en, 1, nx)
        col_d(j) = pairwise_sum_dp(row_d, 1, nx)
      end do
      r_sl(k) = pairwise_sum_dp(col_r, 1, ny)
      px_sl(k) = pairwise_sum_dp(col_px, 1, ny)
      py_sl(k) = pairwise_sum_dp(col_py, 1, ny)
      pz_sl(k) = pairwise_sum_dp(col_pz, 1, ny)
      ke_sl(k) = pairwise_sum_dp(col_ke, 1, ny)
      en_sl(k) = pairwise_sum_dp(col_en, 1, ny)
      d_sl(k) = pairwise_sum_dp(col_d, 1, ny)
    end do

    dg%mass = pairwise_sum_dp(r_sl, 1, nz)
    dg%px = pairwise_sum_dp(px_sl, 1, nz)
    dg%py = pairwise_sum_dp(py_sl, 1, nz)
    dg%pz = pairwise_sum_dp(pz_sl, 1, nz)
    dg%ke = pairwise_sum_dp(ke_sl, 1, nz)
    dg%enstrophy = pairwise_sum_dp(en_sl, 1, nz)
    dg%max_u = sqrt(umax)
    dg%dye_mass = pairwise_sum_dp(d_sl, 1, nz)
  end subroutine fluid3d_diagnostics

  !> Deterministic FNV-1a checksum over the 3D volumetric visual field.
  pure integer(i64) function fluid3d_checksum(sim) result(ck)
    type(fluid3d_sim_t), intent(in) :: sim
    integer :: k

    ck = 0_i64
    if (.not. allocated(sim%vis)) return
    do k = 1, sim%nz
      ck = bit_checksum_sp(sim%vis(:, :, k), ck)
    end do
  end function fluid3d_checksum

  !> Kay-Kajiya exact slab intersection of ray ro + t*rd with cube [-1, 1]^3.
  pure subroutine fluid3d_ray_box(ro, rd, t_near, t_far, hit)
    real(sp), intent(in) :: ro(3), rd(3)
    real(sp), intent(out) :: t_near, t_far
    logical, intent(out) :: hit
    real(sp) :: inv_d, rd_safe, t1, t2, tmin, tmax
    integer :: a

    t_near = -1.0e30_sp
    t_far = 1.0e30_sp
    hit = .false.
    do a = 1, 3
      if (abs(rd(a)) < 1.0e-7_sp) then
        if (ro(a) < -1.0_sp .or. ro(a) > 1.0_sp) return
      else
        rd_safe = merge(rd(a), 1.0_sp, abs(rd(a)) >= 1.0e-7_sp)
        inv_d = 1.0_sp / rd_safe
        t1 = (-1.0_sp - ro(a)) * inv_d
        t2 = (1.0_sp - ro(a)) * inv_d
        tmin = min(t1, t2)
        tmax = max(t1, t2)
        if (tmin > t_near) t_near = tmin
        if (tmax < t_far) t_far = tmax
        if (t_near > t_far) return
      end if
    end do
    hit = (t_far > max(0.0_sp, t_near))
  end subroutine fluid3d_ray_box

  !> Trilinear sample of 3D volume vis(nx, ny, nz) at normalized cube coordinate p in [-1, 1]^3.
  pure real(sp) function sample_vol_trilin(vis, nx, ny, nz, p) result(val)
    integer, intent(in) :: nx, ny, nz
    real(sp), intent(in) :: vis(nx, ny, nz), p(3)
    real(sp) :: gx, gy, gz, fx, fy, fz, c00, c10, c01, c11, c0, c1
    integer :: i0, j0, k0, i1, j1, k1

    gx = max(1.0_sp, min(real(nx, sp), 0.5_sp * (p(1) + 1.0_sp) * real(nx - 1, sp) + 1.0_sp))
    gy = max(1.0_sp, min(real(ny, sp), 0.5_sp * (p(2) + 1.0_sp) * real(ny - 1, sp) + 1.0_sp))
    gz = max(1.0_sp, min(real(nz, sp), 0.5_sp * (p(3) + 1.0_sp) * real(nz - 1, sp) + 1.0_sp))

    i0 = min(nx - 1, max(1, int(gx))); i1 = i0 + 1
    j0 = min(ny - 1, max(1, int(gy))); j1 = j0 + 1
    k0 = min(nz - 1, max(1, int(gz))); k1 = k0 + 1

    fx = gx - real(i0, sp)
    fy = gy - real(j0, sp)
    fz = gz - real(k0, sp)

    c00 = vis(i0, j0, k0) * (1.0_sp - fx) + vis(i1, j0, k0) * fx
    c10 = vis(i0, j1, k0) * (1.0_sp - fx) + vis(i1, j1, k0) * fx
    c01 = vis(i0, j0, k1) * (1.0_sp - fx) + vis(i1, j0, k1) * fx
    c11 = vis(i0, j1, k1) * (1.0_sp - fx) + vis(i1, j1, k1) * fx
    c0 = c00 * (1.0_sp - fy) + c10 * fy
    c1 = c01 * (1.0_sp - fy) + c11 * fy
    val = c0 * (1.0_sp - fz) + c1 * fz
  end function sample_vol_trilin

  !> Fused trilinear sample of 3 co-registered 3D volumes (computes indices & weights once).
  pure subroutine sample_vol3_trilin(v1, v2, v3, nx, ny, nz, p, o1, o2, o3)
    integer, intent(in) :: nx, ny, nz
    real(sp), intent(in) :: v1(nx, ny, nz), v2(nx, ny, nz), v3(nx, ny, nz), p(3)
    real(sp), intent(out) :: o1, o2, o3
    real(sp) :: gx, gy, gz, fx, fy, fz, mx, my, mz, w000, w100, w010, w110, w001, w101, w011, w111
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
    o3 = w000 * v3(i0, j0, k0) + w100 * v3(i1, j0, k0) + w010 * v3(i0, j1, k0) + w110 * v3(i1, j1, k0) + &
         w001 * v3(i0, j0, k1) + w101 * v3(i1, j0, k1) + w011 * v3(i0, j1, k1) + w111 * v3(i1, j1, k1)
  end subroutine sample_vol3_trilin

  !> Clip ray segment [t_near, t_far] to half-space p(cut_axis) <= cut_pos when cutaway active.
  pure subroutine clip_ray_cutaway(ro, rd, cut_axis, cut_pos, t_near, t_far, hit, hit_cut)
    real(sp), intent(in) :: ro(3), rd(3), cut_pos
    integer, intent(in) :: cut_axis
    real(sp), intent(inout) :: t_near, t_far
    logical, intent(inout) :: hit
    logical, intent(out) :: hit_cut
    real(sp) :: r_o, r_d, rd_safe, t_cut

    hit_cut = .false.
    if (.not. hit) return
    if (cut_axis < 1 .or. cut_axis > 3) return
    r_o = ro(cut_axis)
    r_d = rd(cut_axis)
    if (abs(r_d) < 1.0e-7_sp) then
      if (r_o > cut_pos) hit = .false.
      return
    end if
    rd_safe = merge(r_d, 1.0_sp, abs(r_d) >= 1.0e-7_sp)
    t_cut = (cut_pos - r_o) / rd_safe
    if (r_d < 0.0_sp) then
      ! Ray enters valid half-space p <= cut_pos at t >= t_cut.
      if (t_cut > t_near) then
        t_near = t_cut
        hit_cut = .true.
      end if
    else
      ! Ray exits valid half-space p <= cut_pos at t <= t_cut.
      if (t_cut < t_far) t_far = t_cut
    end if
    if (t_near >= t_far) then
      hit = .false.
      hit_cut = .false.
    end if
  end subroutine clip_ray_cutaway

  !> Subtle glowing wireframe distance check on cube [-1, 1]^3 boundary.
  pure real(sp) function cube_edge_glow(p) result(eg)
    real(sp), intent(in) :: p(3)
    real(sp) :: ax, ay, az
    integer :: near_faces

    ax = abs(p(1)); ay = abs(p(2)); az = abs(p(3))
    near_faces = 0
    if (ax > 0.976_sp) near_faces = near_faces + 1
    if (ay > 0.976_sp) near_faces = near_faces + 1
    if (az > 0.976_sp) near_faces = near_faces + 1
    if (near_faces >= 2) then
      eg = 0.17_sp
    else
      eg = 0.0_sp
    end if
  end function cube_edge_glow

  !> Build the camera frame. An optional vertical eye translation pins every
  !> point on the plane through the cube center normal to the original view.
  pure subroutine camera_basis(yaw, pitch, dist, cam_pos, fwd, right, up, eye_lift)
    real(sp), intent(in) :: yaw, pitch, dist
    real(sp), intent(out) :: cam_pos(3), fwd(3), right(3), up(3)
    real(sp), intent(in), optional :: eye_lift
    real(sp) :: cy, sy, cp, sp_v, rlen, lift

    cy = cos(yaw); sy = sin(yaw)
    cp = cos(pitch); sp_v = sin(pitch)

    cam_pos = [dist * cp * cy, dist * cp * sy, dist * sp_v]
    fwd = [-cp * cy, -cp * sy, -sp_v]
    ! World up = (0, 0, 1); right = normalize(fwd x world_up).
    right = [fwd(2), -fwd(1), 0.0_sp]
    rlen = sqrt(right(1) * right(1) + right(2) * right(2))
    if (rlen > 1.0e-6_sp) then
      right = right / max(1.0e-6_sp, rlen)
    else
      right = [1.0_sp, 0.0_sp, 0.0_sp]
    end if
    ! up = right x fwd.
    up = [right(2) * fwd(3) - right(3) * fwd(2), &
          right(3) * fwd(1) - right(1) * fwd(3), &
          right(1) * fwd(2) - right(2) * fwd(1)]

    if (.not. present(eye_lift)) return
    if (.not. ieee_is_finite(eye_lift)) return
    if (abs(eye_lift) <= 0.0_sp .or. dist <= 1.0e-6_sp) return
    lift = max(-FLUID3D_MAX_LIFT, min(FLUID3D_MAX_LIFT, eye_lift))
    cam_pos = cam_pos + lift * up
    ! Keep right and up fixed. Normalize only after adding each pixel's offsets.
    fwd = fwd - (lift / dist) * up
  end subroutine camera_basis

  !> Raymarch the 3D fluid volume into a normalized scalar image [0, 1] (y=1 at top).
  !> Used by Studio Act XIV, APNG/GIF export, and any OKLab theme/optics pipeline.
  pure subroutine fluid3d_render_scalar(sim, out_f, out_w, out_h, eye_lift)
    type(fluid3d_sim_t), intent(in) :: sim
    real(sp), intent(in), optional :: eye_lift
    integer, intent(in) :: out_w, out_h
    real(sp), intent(out) :: out_f(out_w, out_h)
    integer, parameter :: N_STEPS = 44
    real(sp), parameter :: LIGHT_DIR(3) = [0.5145_sp, 0.5145_sp, 0.6860_sp]
    real(sp) :: cam_pos(3), fwd(3), right(3), up(3), aspect, fov_s
    real(sp) :: u_ndc, v_ndc, rd(3), rlen, t_near, t_far, t0, ds, jitter, t
    real(sp) :: p(3), p_lit(3), dens, dens_lit, shade, alpha, acc, trans, edge_v
    logical :: hit, hit_cut
    integer :: px, py, nx, ny, nz
    real(sp) :: t_end, step_sz

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    if (nx <= 0 .or. ny <= 0 .or. nz <= 0) then
      out_f = 0.0_sp
      return
    end if

    call camera_basis(sim%cam_yaw, sim%cam_pitch, sim%cam_dist, cam_pos, fwd, right, up, eye_lift)
    aspect = real(out_w, sp) / real(max(1, out_h), sp)
    fov_s = 0.62_sp

    do py = 1, out_h
      do px = 1, out_w
      u_ndc = (2.0_sp * (real(px, sp) - 0.5_sp) / real(out_w, sp) - 1.0_sp) * aspect * fov_s
      v_ndc = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(out_h, sp)) * fov_s
      rd = fwd + u_ndc * right + v_ndc * up
      rlen = sqrt(rd(1) * rd(1) + rd(2) * rd(2) + rd(3) * rd(3))
      rd = rd / max(1.0e-7_sp, rlen)

      call fluid3d_ray_box(cam_pos, rd, t_near, t_far, hit)
      if (hit .and. sim%cut_axis >= 1 .and. sim%cut_axis <= 3) then
        call clip_ray_cutaway(cam_pos, rd, sim%cut_axis, sim%cut_pos, t_near, t_far, hit, hit_cut)
      else
        hit_cut = .false.
      end if
      if (.not. hit) then
        out_f(px, py) = 0.0_sp
      else
        t0 = max(0.0_sp, t_near)
        t_end = t_far
        ds = (t_end - t0) / real(N_STEPS, sp)
        jitter = real(modulo(px * 37 + py * 17, 16), sp) / 16.0_sp

        acc = 0.0_sp
        trans = 1.0_sp
        edge_v = 0.0_sp
        if (sim%show_box) then
          edge_v = max(cube_edge_glow(cam_pos + t0 * rd), cube_edge_glow(cam_pos + t_end * rd) * 0.55_sp)
        end if

        if (hit_cut) then
          dens = sample_vol_trilin(sim%vis, nx, ny, nz, cam_pos + (t0 + 0.002_sp) * rd)
          if (dens > 0.05_sp) then
            acc = acc + 0.55_sp * dens
            trans = trans * (1.0_sp - 0.35_sp * dens)
          end if
        end if

        t = t0 + jitter * ds
        if (ds > 1.0e-5_sp) then
        do while (t < t_end .and. trans >= 0.025_sp)
          p = cam_pos + t * rd
          dens = sample_vol_trilin(sim%vis, nx, ny, nz, p)
          if (dens > 0.055_sp) then
            p_lit = p + 0.14_sp * LIGHT_DIR
            if (maxval(abs(p_lit)) <= 1.0_sp) then
              dens_lit = sample_vol_trilin(sim%vis, nx, ny, nz, p_lit)
            else
              dens_lit = 0.0_sp
            end if
            shade = 0.62_sp + 0.72_sp * max(0.0_sp, min(1.0_sp, 0.58_sp + (dens - dens_lit) * 1.8_sp))
            alpha = 1.0_sp - exp(-5.2_sp * dens * (0.30_sp + 0.70_sp * dens) * ds)
            acc = acc + trans * alpha * (0.45_sp + 1.55_sp * dens) * shade
            trans = trans * (1.0_sp - alpha)
            step_sz = ds
          else
            step_sz = merge(2.0_sp * ds, ds, dens < 0.025_sp)
          end if
          t = t + step_sz
        end do
        end if

        acc = acc + trans * edge_v
        out_f(px, py) = max(0.0_sp, min(1.0_sp, acc / (0.38_sp + 0.62_sp * acc)))
      end if
      end do
    end do
  end subroutine fluid3d_render_scalar

  !> Raymarch v2: parallel do concurrent + fused 3-volume trilinear + 4-tap tetrahedral
  !> Blinn-Phong normals + adaptive empty-space stepping + interactive cutaway slice plane.
  pure subroutine fluid3d_render_rgb(sim, lut, disp_prof, rgb, out_w, out_h, eye_lift)
    type(fluid3d_sim_t), intent(in) :: sim
    real(sp), intent(in), optional :: eye_lift
    type(palette_lut_t), intent(in) :: lut
    integer, intent(in) :: disp_prof, out_w, out_h
    integer, intent(out) :: rgb(3, out_w, out_h)
    integer, parameter :: N_STEPS = 60
    real(sp), parameter :: LIGHT_DIR(3) = [0.5145_sp, 0.5145_sp, 0.6860_sp]
    real(sp) :: cam_pos(3), fwd(3), right(3), up(3), aspect, fov_s
    real(sp) :: u_ndc, v_ndc, rd(3), rlen, t_near, t_far, t0, t_end, ds, jitter, t, eps_g, step_sz
    real(sp) :: p(3), p_lit(3), dens, dens_lit, c1, c2, shade, alpha, trans, edge_v
    real(sp) :: t1_v, t2_v, t3_v, t4_v, gx_d, gy_d, gz_d, gnrm, nx_d, ny_d, nz_d, hx, hy, hz, hlen, spec, rim
    real(sp) :: w_ch1, w_ch2, w_sum, er_c, eg_c, eb_c, depth_c, acc_r, acc_g, acc_b, scan_m, gain
    logical :: hit, hit_cut, prev_empty
    integer :: px, py, nx, ny, nz, idx, er, eg, eb

    nx = sim%nx; ny = sim%ny; nz = sim%nz
    if (nx <= 0 .or. ny <= 0 .or. nz <= 0) then
      rgb = 0
      return
    end if

    call camera_basis(sim%cam_yaw, sim%cam_pitch, sim%cam_dist, cam_pos, fwd, right, up, eye_lift)
    aspect = real(out_w, sp) / real(max(1, out_h), sp)
    fov_s = 0.62_sp
    eps_g = 1.65_sp / real(max(8, min(nx, min(ny, nz))), sp)
    er = (lut%rgb(1, 140) + 90) / 2
    eg = (lut%rgb(2, 140) + 125) / 2
    eb = (lut%rgb(3, 140) + 165) / 2

    do py = 1, out_h
      do px = 1, out_w
      u_ndc = (2.0_sp * (real(px, sp) - 0.5_sp) / real(out_w, sp) - 1.0_sp) * aspect * fov_s
      v_ndc = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(out_h, sp)) * fov_s
      rd = fwd + u_ndc * right + v_ndc * up
      rlen = sqrt(rd(1) * rd(1) + rd(2) * rd(2) + rd(3) * rd(3))
      rd = rd / max(1.0e-7_sp, rlen)

      call fluid3d_ray_box(cam_pos, rd, t_near, t_far, hit)
      if (hit .and. sim%cut_axis >= 1 .and. sim%cut_axis <= 3) then
        call clip_ray_cutaway(cam_pos, rd, sim%cut_axis, sim%cut_pos, t_near, t_far, hit, hit_cut)
      else
        hit_cut = .false.
      end if
      if (.not. hit) then
        if (disp_prof == DISPLAY_LCD) then
          rgb(:, px, py) = [8, 10, 14]
        else
          rgb(:, px, py) = 0
        end if
      else
        t0 = max(0.0_sp, t_near)
        t_end = t_far
        ds = (t_end - t0) / real(N_STEPS, sp)
        jitter = real(modulo(px * 37 + py * 17, 16), sp) / 16.0_sp

        acc_r = 0.0_sp; acc_g = 0.0_sp; acc_b = 0.0_sp
        trans = 1.0_sp
        edge_v = 0.0_sp
        if (sim%show_box) then
          edge_v = max(cube_edge_glow(cam_pos + t0 * rd), cube_edge_glow(cam_pos + t_end * rd) * 0.48_sp)
        end if

        ! Crisp luminous cutaway cross-section plane when slicing through active fluid.
        if (hit_cut) then
          p = cam_pos + (t0 + 0.002_sp) * rd
          call sample_vol3_trilin(sim%vis, sim%dye, sim%dye2, nx, ny, nz, p, dens, c1, c2)
          if (dens > 0.05_sp) then
            w_sum = c1 + c2
            if (w_sum > 0.04_sp) then
              w_ch1 = c1 / w_sum; w_ch2 = c2 / w_sum
              er_c = w_ch1 * 255.0_sp + w_ch2 * (72.0_sp + 145.0_sp * dens)
              eg_c = w_ch1 * (175.0_sp + 72.0_sp * dens) + w_ch2 * (215.0_sp + 38.0_sp * dens)
              eb_c = w_ch1 * ( 64.0_sp + 125.0_sp * dens) + w_ch2 * 255.0_sp
            else
              idx = max(1, min(255, nint(min(1.0_sp, dens * 1.25_sp) * 255.0_sp)))
              er_c = real(lut%rgb(1, idx), sp)
              eg_c = real(lut%rgb(2, idx), sp)
              eb_c = real(lut%rgb(3, idx), sp)
            end if
            alpha = min(0.72_sp, 0.24_sp + 0.65_sp * dens)
            acc_r = acc_r + alpha * (er_c * 1.15_sp + 24.0_sp)
            acc_g = acc_g + alpha * (eg_c * 1.15_sp + 24.0_sp)
            acc_b = acc_b + alpha * (eb_c * 1.15_sp + 28.0_sp)
            trans = trans * (1.0_sp - 0.55_sp * alpha)
          else
            ! Subtle frosted slice-plane rim outline.
            acc_r = acc_r + 14.0_sp; acc_g = acc_g + 22.0_sp; acc_b = acc_b + 30.0_sp
          end if
        end if

        t = t0 + jitter * ds
        prev_empty = .true.
        if (ds > 1.0e-5_sp) then
        do while (t < t_end .and. trans >= 0.020_sp)
          p = cam_pos + t * rd
          dens = sample_vol_trilin(sim%vis, nx, ny, nz, p)
          if (dens > 0.055_sp) then
            if (prev_empty .and. t > t0 + ds) then
              ! Step back half-stride on surface entry after empty-space jump for zero banding.
              t = t - ds
              p = cam_pos + t * rd
              call sample_vol3_trilin(sim%vis, sim%dye, sim%dye2, nx, ny, nz, p, dens, c1, c2)
              prev_empty = .false.
              if (dens <= 0.055_sp) then
                t = t + ds
                cycle
              end if
            else
              call sample_vol3_trilin(sim%vis, sim%dye, sim%dye2, nx, ny, nz, p, dens, c1, c2)
              prev_empty = .false.
            end if

            p_lit = p + 0.14_sp * LIGHT_DIR
            if (maxval(abs(p_lit)) <= 1.0_sp) then
              dens_lit = sample_vol_trilin(sim%vis, nx, ny, nz, p_lit)
            else
              dens_lit = 0.0_sp
            end if

            ! 4-tap Tetrahedral 3D density-gradient normal (33% fewer lookups than 6-tap central diff).
            t1_v = sample_vol_trilin(sim%vis, nx, ny, nz, [p(1) + eps_g, p(2) - eps_g, p(3) - eps_g])
            t2_v = sample_vol_trilin(sim%vis, nx, ny, nz, [p(1) - eps_g, p(2) - eps_g, p(3) + eps_g])
            t3_v = sample_vol_trilin(sim%vis, nx, ny, nz, [p(1) - eps_g, p(2) + eps_g, p(3) - eps_g])
            t4_v = sample_vol_trilin(sim%vis, nx, ny, nz, [p(1) + eps_g, p(2) + eps_g, p(3) + eps_g])
            gx_d =  t1_v - t2_v - t3_v + t4_v
            gy_d = -t1_v - t2_v + t3_v + t4_v
            gz_d = -t1_v + t2_v - t3_v + t4_v
            gnrm = sqrt(gx_d * gx_d + gy_d * gy_d + gz_d * gz_d)
            spec = 0.0_sp; rim = 0.0_sp
            if (gnrm > 1.0e-3_sp) then
              nx_d = -gx_d / gnrm; ny_d = -gy_d / gnrm; nz_d = -gz_d / gnrm
              hx = LIGHT_DIR(1) - rd(1); hy = LIGHT_DIR(2) - rd(2); hz = LIGHT_DIR(3) - rd(3)
              hlen = max(1.0e-6_sp, sqrt(hx * hx + hy * hy + hz * hz))
              spec = max(0.0_sp, (nx_d * hx + ny_d * hy + nz_d * hz) / hlen)**16
              rim = (1.0_sp - abs(nx_d * rd(1) + ny_d * rd(2) + nz_d * rd(3)))**2
            end if

            shade = 0.56_sp + 0.72_sp * max(0.0_sp, min(1.0_sp, 0.56_sp + (dens - dens_lit) * 1.9_sp))
            depth_c = 0.78_sp + 0.22_sp * max(0.0_sp, 1.0_sp - (t - t0) / max(0.1_sp, t_end - t0))

            w_sum = c1 + c2
            if (w_sum > 0.04_sp) then
              w_ch1 = c1 / w_sum
              w_ch2 = c2 / w_sum
              er_c = w_ch1 * (255.0_sp) + w_ch2 * (52.0_sp + 140.0_sp * dens)
              eg_c = w_ch1 * (155.0_sp + 82.0_sp * dens) + w_ch2 * (198.0_sp + 48.0_sp * dens)
              eb_c = w_ch1 * ( 42.0_sp + 120.0_sp * dens * dens) + w_ch2 * (255.0_sp)
            else
              idx = max(1, min(255, nint(min(1.0_sp, dens * 1.25_sp) * 255.0_sp)))
              er_c = real(lut%rgb(1, idx), sp)
              eg_c = real(lut%rgb(2, idx), sp)
              eb_c = real(lut%rgb(3, idx), sp)
            end if

            if (sim%view_mode == FLUID3D_VIEW_QCRIT) then
              ! Glossy Blinn-Phong shading of a thresholded volume.
              er_c = 70.0_sp + 175.0_sp * dens
              eg_c = 175.0_sp + 70.0_sp * dens
              eb_c = 255.0_sp - 45.0_sp * dens
              alpha = 1.0_sp - exp(-9.5_sp * max(0.0_sp, dens - 0.08_sp) * ds)
              gain = trans * alpha * (0.45_sp + 0.95_sp * shade) * depth_c * 1.55_sp
              acc_r = acc_r + gain * (er_c + 180.0_sp * spec + 48.0_sp * rim)
              acc_g = acc_g + gain * (eg_c + 180.0_sp * spec + 58.0_sp * rim)
              acc_b = acc_b + gain * (eb_c + 190.0_sp * spec + 72.0_sp * rim)
              trans = trans * (1.0_sp - alpha)
            else
              alpha = 1.0_sp - exp(-5.4_sp * dens * (0.28_sp + 0.72_sp * dens) * ds)
              gain = trans * alpha * shade * depth_c * 1.68_sp
              acc_r = acc_r + gain * (er_c + 125.0_sp * spec + 28.0_sp * rim)
              acc_g = acc_g + gain * (eg_c + 125.0_sp * spec + 36.0_sp * rim)
              acc_b = acc_b + gain * (eb_c + 135.0_sp * spec + 48.0_sp * rim)
              trans = trans * (1.0_sp - alpha)
            end if
            step_sz = ds
          else
            prev_empty = (dens < 0.025_sp)
            step_sz = merge(2.0_sp * ds, ds, prev_empty)
          end if
          t = t + step_sz
        end do
        end if

        if (edge_v > 0.0_sp) then
          acc_r = acc_r + trans * edge_v * real(er, sp)
          acc_g = acc_g + trans * edge_v * real(eg, sp)
          acc_b = acc_b + trans * edge_v * real(eb, sp)
        end if

        scan_m = 1.0_sp
        if (disp_prof == DISPLAY_CRT .and. mod(py, 2) == 0) scan_m = 0.84_sp
        if (disp_prof == DISPLAY_VECTOR) scan_m = 1.15_sp
        if (disp_prof == DISPLAY_LCD) then
          acc_r = acc_r + 8.0_sp * trans
          acc_g = acc_g + 10.0_sp * trans
          acc_b = acc_b + 14.0_sp * trans
        end if

        acc_r = 255.0_sp * (acc_r / (255.0_sp + 0.28_sp * max(0.0_sp, acc_r - 190.0_sp)))
        acc_g = 255.0_sp * (acc_g / (255.0_sp + 0.28_sp * max(0.0_sp, acc_g - 190.0_sp)))
        acc_b = 255.0_sp * (acc_b / (255.0_sp + 0.28_sp * max(0.0_sp, acc_b - 190.0_sp)))

        rgb(1, px, py) = max(0, min(255, nint(acc_r * scan_m)))
        rgb(2, px, py) = max(0, min(255, nint(acc_g * scan_m)))
        rgb(3, px, py) = max(0, min(255, nint(acc_b * scan_m)))
      end if
      end do
    end do
  end subroutine fluid3d_render_rgb

  !> High-throughput peeled-interior 3D D3Q19 BGK step (real32) designed for
  !> multi-core SIMD and GPU do concurrent offload (zero modulo in interior).
  pure subroutine lbm3d_bench_step_sp(f, fn, nx, ny, nz, inv_tau)
    integer, intent(in) :: nx, ny, nz
    real(sp), intent(in) :: f(nx, ny, nz, 0:18), inv_tau
    real(sp), intent(out) :: fn(nx, ny, nz, 0:18)
    real(sp) :: om1, rho, irho, ux, uy, uz, u2, b0, b1, b2, c
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18
    integer :: i, j, k

    om1 = 1.0_sp - inv_tau

    ! Branch-free 3D interior (zero periodic modulo/conditionals).
    do concurrent (k = 2:nz - 1, j = 2:ny - 1, i = 2:nx - 1) local( &
         f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, &
         rho, irho, ux, uy, uz, u2, b0, b1, b2, c)
      f0  = f(i,     j,     k,     0)
      f1  = f(i - 1, j,     k,     1);  f2  = f(i + 1, j,     k,     2)
      f3  = f(i,     j - 1, k,     3);  f4  = f(i,     j + 1, k,     4)
      f5  = f(i,     j,     k - 1, 5);  f6  = f(i,     j,     k + 1, 6)
      f7  = f(i - 1, j - 1, k,     7);  f8  = f(i + 1, j + 1, k,     8)
      f9  = f(i - 1, j + 1, k,     9);  f10 = f(i + 1, j - 1, k,    10)
      f11 = f(i - 1, j,     k - 1,11);  f12 = f(i + 1, j,     k + 1,12)
      f13 = f(i - 1, j,     k + 1,13);  f14 = f(i + 1, j,     k - 1,14)
      f15 = f(i,     j - 1, k - 1,15);  f16 = f(i,     j + 1, k + 1,16)
      f17 = f(i,     j - 1, k + 1,17);  f18 = f(i,     j + 1, k - 1,18)

      rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
            f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
      irho = 1.0_sp / rho
      ux = (f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) * irho
      uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
      uz = (f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) * irho

      u2 = 1.0_sp - 1.5_sp * (ux * ux + uy * uy + uz * uz)
      b0 = inv_tau * W0_SP * rho
      b1 = inv_tau * W1_SP * rho
      b2 = inv_tau * W2_SP * rho

      fn(i, j, k,  0) = om1 * f0  + b0 * u2
      fn(i, j, k,  1) = om1 * f1  + b1 * (u2 + 3.0_sp * ux + 4.5_sp * ux * ux)
      fn(i, j, k,  2) = om1 * f2  + b1 * (u2 - 3.0_sp * ux + 4.5_sp * ux * ux)
      fn(i, j, k,  3) = om1 * f3  + b1 * (u2 + 3.0_sp * uy + 4.5_sp * uy * uy)
      fn(i, j, k,  4) = om1 * f4  + b1 * (u2 - 3.0_sp * uy + 4.5_sp * uy * uy)
      fn(i, j, k,  5) = om1 * f5  + b1 * (u2 + 3.0_sp * uz + 4.5_sp * uz * uz)
      fn(i, j, k,  6) = om1 * f6  + b1 * (u2 - 3.0_sp * uz + 4.5_sp * uz * uz)

      c = ux + uy
      fn(i, j, k,  7) = om1 * f7  + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
      fn(i, j, k,  8) = om1 * f8  + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
      c = ux - uy
      fn(i, j, k,  9) = om1 * f9  + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
      fn(i, j, k, 10) = om1 * f10 + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
      c = ux + uz
      fn(i, j, k, 11) = om1 * f11 + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
      fn(i, j, k, 12) = om1 * f12 + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
      c = ux - uz
      fn(i, j, k, 13) = om1 * f13 + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
      fn(i, j, k, 14) = om1 * f14 + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
      c = uy + uz
      fn(i, j, k, 15) = om1 * f15 + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
      fn(i, j, k, 16) = om1 * f16 + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
      c = uy - uz
      fn(i, j, k, 17) = om1 * f17 + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
      fn(i, j, k, 18) = om1 * f18 + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
    end do

    ! 6 disjoint periodic boundary faces (zero branch divergence, 20x fewer threads).
    do concurrent (k = 1:nz, j = 1:ny)
      call lbm3d_cell_sp(f, fn, nx, ny, nz, 1,  j, k, inv_tau, om1)
      call lbm3d_cell_sp(f, fn, nx, ny, nz, nx, j, k, inv_tau, om1)
    end do
    do concurrent (k = 1:nz, i = 2:nx - 1)
      call lbm3d_cell_sp(f, fn, nx, ny, nz, i, 1,  k, inv_tau, om1)
      call lbm3d_cell_sp(f, fn, nx, ny, nz, i, ny, k, inv_tau, om1)
    end do
    do concurrent (j = 2:ny - 1, i = 2:nx - 1)
      call lbm3d_cell_sp(f, fn, nx, ny, nz, i, j, 1,  inv_tau, om1)
      call lbm3d_cell_sp(f, fn, nx, ny, nz, i, j, nz, inv_tau, om1)
    end do
  end subroutine lbm3d_bench_step_sp

  pure subroutine lbm3d_cell_sp(f, fn, nx, ny, nz, i, j, k, inv_tau, om1)
    integer, intent(in) :: nx, ny, nz, i, j, k
    real(sp), intent(in) :: f(nx, ny, nz, 0:18), inv_tau, om1
    real(sp), intent(inout) :: fn(nx, ny, nz, 0:18)
    integer :: im, ip, jm, jp, km, kp
    real(sp) :: rho, irho, ux, uy, uz, u2, b0, b1, b2, c
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18

    im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
    jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
    km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)

    f0  = f(i,  j,  k,  0)
    f1  = f(im, j,  k,  1);  f2  = f(ip, j,  k,  2)
    f3  = f(i,  jm, k,  3);  f4  = f(i,  jp, k,  4)
    f5  = f(i,  j,  km, 5);  f6  = f(i,  j,  kp, 6)
    f7  = f(im, jm, k,  7);  f8  = f(ip, jp, k,  8)
    f9  = f(im, jp, k,  9);  f10 = f(ip, jm, k, 10)
    f11 = f(im, j,  km,11);  f12 = f(ip, j,  kp,12)
    f13 = f(im, j,  kp,13);  f14 = f(ip, j,  km,14)
    f15 = f(i,  jm, km,15);  f16 = f(i,  jp, kp,16)
    f17 = f(i,  jm, kp,17);  f18 = f(i,  jp, km,18)

    rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
          f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
    irho = 1.0_sp / rho
    ux = (f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) * irho
    uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
    uz = (f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) * irho

    u2 = 1.0_sp - 1.5_sp * (ux * ux + uy * uy + uz * uz)
    b0 = inv_tau * W0_SP * rho
    b1 = inv_tau * W1_SP * rho
    b2 = inv_tau * W2_SP * rho

    fn(i, j, k,  0) = om1 * f0  + b0 * u2
    fn(i, j, k,  1) = om1 * f1  + b1 * (u2 + 3.0_sp * ux + 4.5_sp * ux * ux)
    fn(i, j, k,  2) = om1 * f2  + b1 * (u2 - 3.0_sp * ux + 4.5_sp * ux * ux)
    fn(i, j, k,  3) = om1 * f3  + b1 * (u2 + 3.0_sp * uy + 4.5_sp * uy * uy)
    fn(i, j, k,  4) = om1 * f4  + b1 * (u2 - 3.0_sp * uy + 4.5_sp * uy * uy)
    fn(i, j, k,  5) = om1 * f5  + b1 * (u2 + 3.0_sp * uz + 4.5_sp * uz * uz)
    fn(i, j, k,  6) = om1 * f6  + b1 * (u2 - 3.0_sp * uz + 4.5_sp * uz * uz)

    c = ux + uy
    fn(i, j, k,  7) = om1 * f7  + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
    fn(i, j, k,  8) = om1 * f8  + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
    c = ux - uy
    fn(i, j, k,  9) = om1 * f9  + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
    fn(i, j, k, 10) = om1 * f10 + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
    c = ux + uz
    fn(i, j, k, 11) = om1 * f11 + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
    fn(i, j, k, 12) = om1 * f12 + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
    c = ux - uz
    fn(i, j, k, 13) = om1 * f13 + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
    fn(i, j, k, 14) = om1 * f14 + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
    c = uy + uz
    fn(i, j, k, 15) = om1 * f15 + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
    fn(i, j, k, 16) = om1 * f16 + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
    c = uy - uz
    fn(i, j, k, 17) = om1 * f17 + b2 * (u2 + 3.0_sp * c + 4.5_sp * c * c)
    fn(i, j, k, 18) = om1 * f18 + b2 * (u2 - 3.0_sp * c + 4.5_sp * c * c)
  end subroutine lbm3d_cell_sp

  !> Odd multiple of 32 real32 floats (128 B cache line) >= nx for zero cache aliasing.
  pure integer function lbm3d_opt_ldx(nx) result(ldx)
    integer, intent(in) :: nx
    ldx = ((max(1, nx) + 31) / 32) * 32
    if (mod(ldx / 32, 2) == 0) ldx = ldx + 32
  end function lbm3d_opt_ldx

  !> Odd row count >= ny so z-plane stride 19 * ldx * ldy is an odd multiple of 128 B.
  pure integer function lbm3d_opt_ldy(ny) result(ldy)
    integer, intent(in) :: ny
    ldy = max(1, ny)
    if (mod(ldy, 2) == 0) ldy = ldy + 1
  end function lbm3d_opt_ldy

  !> Wave 39 Roofline-tuned 3D D3Q19 LBM step on Row-Bundled Doubly-Padded SoA
  !> f(ldx, 0:18, ldy, nz): eliminates 64 KiB / 8 MiB power-of-2 aliasing at 64^3/128^3,
  !> cuts GPU TLB pressure 19x, uses a single 128B-aligned GPU kernel (zero 3 boundary
  !> launches), and restores 16-wide AVX-512 SIMD on CPU via 1D outer do concurrent (k=1:nz).
  pure subroutine lbm3d_bench_step_opt_sp(f, fn, nx, ny, nz, ldx, ldy, inv_tau, is_gpu)
    integer, intent(in) :: nx, ny, nz, ldx, ldy
    real(sp), intent(in) :: f(ldx, 0:18, ldy, nz), inv_tau
    real(sp), intent(out) :: fn(ldx, 0:18, ldy, nz)
    logical, intent(in) :: is_gpu
    real(sp) :: om1, rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18
    integer :: i, j, k, im, ip, jm, jp, km, kp

    om1 = 1.0_sp - inv_tau

    if (is_gpu) then
      do concurrent (k = 1:nz, j = 1:ny, i = 1:nx) local( &
           im, ip, jm, jp, km, kp, &
           f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, &
           rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca)
        im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
        jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
        km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)

        f0  = f(i,   0, j,  k)
        f1  = f(im,  1, j,  k);  f2  = f(ip,  2, j,  k)
        f3  = f(i,   3, jm, k);  f4  = f(i,   4, jp, k)
        f5  = f(i,   5, j,  km); f6  = f(i,   6, j,  kp)
        f7  = f(im,  7, jm, k);  f8  = f(ip,  8, jp, k)
        f9  = f(im,  9, jp, k);  f10 = f(ip, 10, jm, k)
        f11 = f(im, 11, j,  km); f12 = f(ip, 12, j,  kp)
        f13 = f(im, 13, j,  kp); f14 = f(ip, 14, j,  km)
        f15 = f(i,  15, jm, km); f16 = f(i,  16, jp, kp)
        f17 = f(i,  17, jm, kp); f18 = f(i,  18, jp, km)

        rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
              f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
        irho = 1.0_sp / rho
        ux = (f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) * irho
        uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
        uz = (f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) * irho

        u2 = 1.0_sp - 1.5_sp * (ux * ux + uy * uy + uz * uz)
        b0 = inv_tau * W0_SP * rho
        b1 = inv_tau * W1_SP * rho
        b2 = inv_tau * W2_SP * rho

        fn(i, 0, j, k) = om1 * f0 + b0 * u2

        c3 = 3.0_sp * ux; ca = u2 + 0.5_sp * c3 * c3
        fn(i, 1, j, k) = om1 * f1 + b1 * (ca + c3)
        fn(i, 2, j, k) = om1 * f2 + b1 * (ca - c3)

        c3 = 3.0_sp * uy; ca = u2 + 0.5_sp * c3 * c3
        fn(i, 3, j, k) = om1 * f3 + b1 * (ca + c3)
        fn(i, 4, j, k) = om1 * f4 + b1 * (ca - c3)

        c3 = 3.0_sp * uz; ca = u2 + 0.5_sp * c3 * c3
        fn(i, 5, j, k) = om1 * f5 + b1 * (ca + c3)
        fn(i, 6, j, k) = om1 * f6 + b1 * (ca - c3)

        c = ux + uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        fn(i, 7, j, k) = om1 * f7 + b2 * (ca + c3)
        fn(i, 8, j, k) = om1 * f8 + b2 * (ca - c3)

        c = ux - uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        fn(i,  9, j, k) = om1 * f9  + b2 * (ca + c3)
        fn(i, 10, j, k) = om1 * f10 + b2 * (ca - c3)

        c = ux + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        fn(i, 11, j, k) = om1 * f11 + b2 * (ca + c3)
        fn(i, 12, j, k) = om1 * f12 + b2 * (ca - c3)

        c = ux - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        fn(i, 13, j, k) = om1 * f13 + b2 * (ca + c3)
        fn(i, 14, j, k) = om1 * f14 + b2 * (ca - c3)

        c = uy + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        fn(i, 15, j, k) = om1 * f15 + b2 * (ca + c3)
        fn(i, 16, j, k) = om1 * f16 + b2 * (ca - c3)

        c = uy - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        fn(i, 17, j, k) = om1 * f17 + b2 * (ca + c3)
        fn(i, 18, j, k) = om1 * f18 + b2 * (ca - c3)
      end do
    else
      do concurrent (k = 1:nz) local( &
           km, kp, j, jm, jp, i, &
           f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, &
           rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca)
        km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
          call lbm3d_opt_cell_sp(f, fn, ldx, ldy, nz, 1, j, k, nx, min(nx, 2), jm, jp, km, kp, inv_tau, om1)
          do i = 2, nx - 1
            f0  = f(i,      0, j,  k)
            f1  = f(i - 1,  1, j,  k);  f2  = f(i + 1,  2, j,  k)
            f3  = f(i,      3, jm, k);  f4  = f(i,      4, jp, k)
            f5  = f(i,      5, j,  km); f6  = f(i,      6, j,  kp)
            f7  = f(i - 1,  7, jm, k);  f8  = f(i + 1,  8, jp, k)
            f9  = f(i - 1,  9, jp, k);  f10 = f(i + 1, 10, jm, k)
            f11 = f(i - 1, 11, j,  km); f12 = f(i + 1, 12, j,  kp)
            f13 = f(i - 1, 13, j,  kp); f14 = f(i + 1, 14, j,  km)
            f15 = f(i,     15, jm, km); f16 = f(i,     16, jp, kp)
            f17 = f(i,     17, jm, kp); f18 = f(i,     18, jp, km)

            rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
                  f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
            irho = 1.0_sp / rho
            ux = (f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) * irho
            uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
            uz = (f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) * irho

            u2 = 1.0_sp - 1.5_sp * (ux * ux + uy * uy + uz * uz)
            b0 = inv_tau * W0_SP * rho
            b1 = inv_tau * W1_SP * rho
            b2 = inv_tau * W2_SP * rho

            fn(i, 0, j, k) = om1 * f0 + b0 * u2
            c3 = 3.0_sp * ux; ca = u2 + 0.5_sp * c3 * c3
            fn(i, 1, j, k) = om1 * f1 + b1 * (ca + c3)
            fn(i, 2, j, k) = om1 * f2 + b1 * (ca - c3)
            c3 = 3.0_sp * uy; ca = u2 + 0.5_sp * c3 * c3
            fn(i, 3, j, k) = om1 * f3 + b1 * (ca + c3)
            fn(i, 4, j, k) = om1 * f4 + b1 * (ca - c3)
            c3 = 3.0_sp * uz; ca = u2 + 0.5_sp * c3 * c3
            fn(i, 5, j, k) = om1 * f5 + b1 * (ca + c3)
            fn(i, 6, j, k) = om1 * f6 + b1 * (ca - c3)
            c = ux + uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            fn(i, 7, j, k) = om1 * f7 + b2 * (ca + c3)
            fn(i, 8, j, k) = om1 * f8 + b2 * (ca - c3)
            c = ux - uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            fn(i,  9, j, k) = om1 * f9  + b2 * (ca + c3)
            fn(i, 10, j, k) = om1 * f10 + b2 * (ca - c3)
            c = ux + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            fn(i, 11, j, k) = om1 * f11 + b2 * (ca + c3)
            fn(i, 12, j, k) = om1 * f12 + b2 * (ca - c3)
            c = ux - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            fn(i, 13, j, k) = om1 * f13 + b2 * (ca + c3)
            fn(i, 14, j, k) = om1 * f14 + b2 * (ca - c3)
            c = uy + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            fn(i, 15, j, k) = om1 * f15 + b2 * (ca + c3)
            fn(i, 16, j, k) = om1 * f16 + b2 * (ca - c3)
            c = uy - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            fn(i, 17, j, k) = om1 * f17 + b2 * (ca + c3)
            fn(i, 18, j, k) = om1 * f18 + b2 * (ca - c3)
          end do
          if (nx > 1) then
            call lbm3d_opt_cell_sp(f, fn, ldx, ldy, nz, nx, j, k, nx - 1, 1, jm, jp, km, kp, inv_tau, om1)
          end if
        end do
      end do
    end if
  end subroutine lbm3d_bench_step_opt_sp

  pure subroutine lbm3d_opt_cell_sp(f, fn, ldx, ldy, nz, i, j, k, im, ip, jm, jp, km, kp, inv_tau, om1)
    integer, intent(in) :: ldx, ldy, nz, i, j, k, im, ip, jm, jp, km, kp
    real(sp), intent(in) :: f(ldx, 0:18, ldy, nz), inv_tau, om1
    real(sp), intent(inout) :: fn(ldx, 0:18, ldy, nz)
    real(sp) :: rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18

    f0  = f(i,   0, j,  k)
    f1  = f(im,  1, j,  k);  f2  = f(ip,  2, j,  k)
    f3  = f(i,   3, jm, k);  f4  = f(i,   4, jp, k)
    f5  = f(i,   5, j,  km); f6  = f(i,   6, j,  kp)
    f7  = f(im,  7, jm, k);  f8  = f(ip,  8, jp, k)
    f9  = f(im,  9, jp, k);  f10 = f(ip, 10, jm, k)
    f11 = f(im, 11, j,  km); f12 = f(ip, 12, j,  kp)
    f13 = f(im, 13, j,  kp); f14 = f(ip, 14, j,  km)
    f15 = f(i,  15, jm, km); f16 = f(i,  16, jp, kp)
    f17 = f(i,  17, jm, kp); f18 = f(i,  18, jp, km)

    rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
          f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
    irho = 1.0_sp / rho
    ux = (f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) * irho
    uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
    uz = (f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) * irho

    u2 = 1.0_sp - 1.5_sp * (ux * ux + uy * uy + uz * uz)
    b0 = inv_tau * W0_SP * rho
    b1 = inv_tau * W1_SP * rho
    b2 = inv_tau * W2_SP * rho

    fn(i, 0, j, k) = om1 * f0 + b0 * u2
    c3 = 3.0_sp * ux; ca = u2 + 0.5_sp * c3 * c3
    fn(i, 1, j, k) = om1 * f1 + b1 * (ca + c3); fn(i, 2, j, k) = om1 * f2 + b1 * (ca - c3)
    c3 = 3.0_sp * uy; ca = u2 + 0.5_sp * c3 * c3
    fn(i, 3, j, k) = om1 * f3 + b1 * (ca + c3); fn(i, 4, j, k) = om1 * f4 + b1 * (ca - c3)
    c3 = 3.0_sp * uz; ca = u2 + 0.5_sp * c3 * c3
    fn(i, 5, j, k) = om1 * f5 + b1 * (ca + c3); fn(i, 6, j, k) = om1 * f6 + b1 * (ca - c3)
    c = ux + uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    fn(i, 7, j, k) = om1 * f7 + b2 * (ca + c3); fn(i, 8, j, k) = om1 * f8 + b2 * (ca - c3)
    c = ux - uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    fn(i, 9, j, k) = om1 * f9 + b2 * (ca + c3); fn(i, 10, j, k) = om1 * f10 + b2 * (ca - c3)
    c = ux + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    fn(i, 11, j, k) = om1 * f11 + b2 * (ca + c3); fn(i, 12, j, k) = om1 * f12 + b2 * (ca - c3)
    c = ux - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    fn(i, 13, j, k) = om1 * f13 + b2 * (ca + c3); fn(i, 14, j, k) = om1 * f14 + b2 * (ca - c3)
    c = uy + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    fn(i, 15, j, k) = om1 * f15 + b2 * (ca + c3); fn(i, 16, j, k) = om1 * f16 + b2 * (ca - c3)
    c = uy - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    fn(i, 17, j, k) = om1 * f17 + b2 * (ca + c3); fn(i, 18, j, k) = om1 * f18 + b2 * (ca - c3)
  end subroutine lbm3d_opt_cell_sp

  !> Wave 44 1-Array Bit-Exact AA-Pattern 3D D3Q19 LBM step on Row-Bundled Doubly-Padded SoA
  !> f(ldx, 0:18, ldy, nz). Cuts memory 2x, eliminates x86 RFO write-allocate, and makes
  !> Even steps 100% local zero-neighbor in-place. Bit-exact (0.00E+00) vs 2-array opt kernel.
  pure subroutine lbm3d_bench_step_aa_sp(f, nx, ny, nz, ldx, ldy, inv_tau, step_odd, is_gpu)
    integer, intent(in) :: nx, ny, nz, ldx, ldy
    real(sp), intent(inout) :: f(ldx, 0:18, ldy, nz)
    real(sp), intent(in) :: inv_tau
    logical, intent(in) :: step_odd, is_gpu
    real(sp) :: om1, rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18
    integer :: i, j, k, im, ip, jm, jp, km, kp

    om1 = 1.0_sp - inv_tau

    if (.not. step_odd) then
      ! AA-Even: 100% local zero-neighbor in-place read-OPP / write-dir.
      if (is_gpu) then
        do concurrent (k = 1:nz, j = 1:ny, i = 1:nx) local( &
             f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, &
             rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca)
          f0  = f(i,  0, j, k)
          f1  = f(i,  2, j, k);  f2  = f(i,  1, j, k)
          f3  = f(i,  4, j, k);  f4  = f(i,  3, j, k)
          f5  = f(i,  6, j, k);  f6  = f(i,  5, j, k)
          f7  = f(i,  8, j, k);  f8  = f(i,  7, j, k)
          f9  = f(i, 10, j, k);  f10 = f(i,  9, j, k)
          f11 = f(i, 12, j, k);  f12 = f(i, 11, j, k)
          f13 = f(i, 14, j, k);  f14 = f(i, 13, j, k)
          f15 = f(i, 16, j, k);  f16 = f(i, 15, j, k)
          f17 = f(i, 18, j, k);  f18 = f(i, 17, j, k)

          rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
                f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
          irho = 1.0_sp / rho
          ux = (f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) * irho
          uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
          uz = (f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) * irho

          u2 = 1.0_sp - 1.5_sp * (ux * ux + uy * uy + uz * uz)
          b0 = inv_tau * W0_SP * rho
          b1 = inv_tau * W1_SP * rho
          b2 = inv_tau * W2_SP * rho

          f(i, 0, j, k) = om1 * f0 + b0 * u2
          c3 = 3.0_sp * ux; ca = u2 + 0.5_sp * c3 * c3
          f(i, 1, j, k) = om1 * f1 + b1 * (ca + c3); f(i, 2, j, k) = om1 * f2 + b1 * (ca - c3)
          c3 = 3.0_sp * uy; ca = u2 + 0.5_sp * c3 * c3
          f(i, 3, j, k) = om1 * f3 + b1 * (ca + c3); f(i, 4, j, k) = om1 * f4 + b1 * (ca - c3)
          c3 = 3.0_sp * uz; ca = u2 + 0.5_sp * c3 * c3
          f(i, 5, j, k) = om1 * f5 + b1 * (ca + c3); f(i, 6, j, k) = om1 * f6 + b1 * (ca - c3)
          c = ux + uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
          f(i, 7, j, k) = om1 * f7 + b2 * (ca + c3); f(i, 8, j, k) = om1 * f8 + b2 * (ca - c3)
          c = ux - uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
          f(i, 9, j, k) = om1 * f9 + b2 * (ca + c3); f(i, 10, j, k) = om1 * f10 + b2 * (ca - c3)
          c = ux + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
          f(i, 11, j, k) = om1 * f11 + b2 * (ca + c3); f(i, 12, j, k) = om1 * f12 + b2 * (ca - c3)
          c = ux - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
          f(i, 13, j, k) = om1 * f13 + b2 * (ca + c3); f(i, 14, j, k) = om1 * f14 + b2 * (ca - c3)
          c = uy + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
          f(i, 15, j, k) = om1 * f15 + b2 * (ca + c3); f(i, 16, j, k) = om1 * f16 + b2 * (ca - c3)
          c = uy - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
          f(i, 17, j, k) = om1 * f17 + b2 * (ca + c3); f(i, 18, j, k) = om1 * f18 + b2 * (ca - c3)
        end do
      else
        do concurrent (k = 1:nz) local( &
             j, i, f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, &
             rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca)
          do j = 1, ny
            do i = 1, nx
              f0  = f(i,  0, j, k)
              f1  = f(i,  2, j, k);  f2  = f(i,  1, j, k)
              f3  = f(i,  4, j, k);  f4  = f(i,  3, j, k)
              f5  = f(i,  6, j, k);  f6  = f(i,  5, j, k)
              f7  = f(i,  8, j, k);  f8  = f(i,  7, j, k)
              f9  = f(i, 10, j, k);  f10 = f(i,  9, j, k)
              f11 = f(i, 12, j, k);  f12 = f(i, 11, j, k)
              f13 = f(i, 14, j, k);  f14 = f(i, 13, j, k)
              f15 = f(i, 16, j, k);  f16 = f(i, 15, j, k)
              f17 = f(i, 18, j, k);  f18 = f(i, 17, j, k)

              rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
                    f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
              irho = 1.0_sp / rho
              ux = (f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) * irho
              uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
              uz = (f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) * irho

              u2 = 1.0_sp - 1.5_sp * (ux * ux + uy * uy + uz * uz)
              b0 = inv_tau * W0_SP * rho
              b1 = inv_tau * W1_SP * rho
              b2 = inv_tau * W2_SP * rho

              f(i, 0, j, k) = om1 * f0 + b0 * u2
              c3 = 3.0_sp * ux; ca = u2 + 0.5_sp * c3 * c3
              f(i, 1, j, k) = om1 * f1 + b1 * (ca + c3); f(i, 2, j, k) = om1 * f2 + b1 * (ca - c3)
              c3 = 3.0_sp * uy; ca = u2 + 0.5_sp * c3 * c3
              f(i, 3, j, k) = om1 * f3 + b1 * (ca + c3); f(i, 4, j, k) = om1 * f4 + b1 * (ca - c3)
              c3 = 3.0_sp * uz; ca = u2 + 0.5_sp * c3 * c3
              f(i, 5, j, k) = om1 * f5 + b1 * (ca + c3); f(i, 6, j, k) = om1 * f6 + b1 * (ca - c3)
              c = ux + uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
              f(i, 7, j, k) = om1 * f7 + b2 * (ca + c3); f(i, 8, j, k) = om1 * f8 + b2 * (ca - c3)
              c = ux - uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
              f(i, 9, j, k) = om1 * f9 + b2 * (ca + c3); f(i, 10, j, k) = om1 * f10 + b2 * (ca - c3)
              c = ux + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
              f(i, 11, j, k) = om1 * f11 + b2 * (ca + c3); f(i, 12, j, k) = om1 * f12 + b2 * (ca - c3)
              c = ux - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
              f(i, 13, j, k) = om1 * f13 + b2 * (ca + c3); f(i, 14, j, k) = om1 * f14 + b2 * (ca - c3)
              c = uy + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
              f(i, 15, j, k) = om1 * f15 + b2 * (ca + c3); f(i, 16, j, k) = om1 * f16 + b2 * (ca - c3)
              c = uy - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
              f(i, 17, j, k) = om1 * f17 + b2 * (ca + c3); f(i, 18, j, k) = om1 * f18 + b2 * (ca - c3)
            end do
          end do
        end do
      end if
      return
    end if

    ! AA-Odd: pull-collide-push in-place with OPP direction swap (race-free bijection).
    if (is_gpu) then
      do concurrent (k = 1:nz, j = 1:ny, i = 1:nx) local( &
           im, ip, jm, jp, km, kp, &
           f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, &
           rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca)
        im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
        jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
        km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)

        f0  = f(i,   0, j,  k)
        f1  = f(im,  1, j,  k);  f2  = f(ip,  2, j,  k)
        f3  = f(i,   3, jm, k);  f4  = f(i,   4, jp, k)
        f5  = f(i,   5, j,  km); f6  = f(i,   6, j,  kp)
        f7  = f(im,  7, jm, k);  f8  = f(ip,  8, jp, k)
        f9  = f(im,  9, jp, k);  f10 = f(ip, 10, jm, k)
        f11 = f(im, 11, j,  km); f12 = f(ip, 12, j,  kp)
        f13 = f(im, 13, j,  kp); f14 = f(ip, 14, j,  km)
        f15 = f(i,  15, jm, km); f16 = f(i,  16, jp, kp)
        f17 = f(i,  17, jm, kp); f18 = f(i,  18, jp, km)

        rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
              f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
        irho = 1.0_sp / rho
        ux = (f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) * irho
        uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
        uz = (f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) * irho

        u2 = 1.0_sp - 1.5_sp * (ux * ux + uy * uy + uz * uz)
        b0 = inv_tau * W0_SP * rho
        b1 = inv_tau * W1_SP * rho
        b2 = inv_tau * W2_SP * rho

        f(i,   0, j,  k)  = om1 * f0  + b0 * u2
        c3 = 3.0_sp * ux; ca = u2 + 0.5_sp * c3 * c3
        f(ip,  2, j,  k)  = om1 * f1  + b1 * (ca + c3); f(im,  1, j,  k)  = om1 * f2  + b1 * (ca - c3)
        c3 = 3.0_sp * uy; ca = u2 + 0.5_sp * c3 * c3
        f(i,   4, jp, k)  = om1 * f3  + b1 * (ca + c3); f(i,   3, jm, k)  = om1 * f4  + b1 * (ca - c3)
        c3 = 3.0_sp * uz; ca = u2 + 0.5_sp * c3 * c3
        f(i,   6, j,  kp) = om1 * f5  + b1 * (ca + c3); f(i,   5, j,  km) = om1 * f6  + b1 * (ca - c3)
        c = ux + uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        f(ip,  8, jp, k)  = om1 * f7  + b2 * (ca + c3); f(im,  7, jm, k)  = om1 * f8  + b2 * (ca - c3)
        c = ux - uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        f(ip, 10, jm, k)  = om1 * f9  + b2 * (ca + c3); f(im,  9, jp, k)  = om1 * f10 + b2 * (ca - c3)
        c = ux + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        f(ip, 12, j,  kp) = om1 * f11 + b2 * (ca + c3); f(im, 11, j,  km) = om1 * f12 + b2 * (ca - c3)
        c = ux - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        f(ip, 14, j,  km) = om1 * f13 + b2 * (ca + c3); f(im, 13, j,  kp) = om1 * f14 + b2 * (ca - c3)
        c = uy + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        f(i,  16, jp, kp) = om1 * f15 + b2 * (ca + c3); f(i,  15, jm, km) = om1 * f16 + b2 * (ca - c3)
        c = uy - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
        f(i,  18, jp, km) = om1 * f17 + b2 * (ca + c3); f(i,  17, jm, kp) = om1 * f18 + b2 * (ca - c3)
      end do
    else
      do concurrent (k = 1:nz) local( &
           km, kp, j, jm, jp, i, &
           f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18, &
           rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca)
        km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
          call lbm3d_aa_odd_cell_sp(f, ldx, ldy, nz, 1, j, k, nx, min(nx, 2), jm, jp, km, kp, inv_tau, om1)
          do i = 2, nx - 1
            f0  = f(i,      0, j,  k)
            f1  = f(i - 1,  1, j,  k);  f2  = f(i + 1,  2, j,  k)
            f3  = f(i,      3, jm, k);  f4  = f(i,      4, jp, k)
            f5  = f(i,      5, j,  km); f6  = f(i,      6, j,  kp)
            f7  = f(i - 1,  7, jm, k);  f8  = f(i + 1,  8, jp, k)
            f9  = f(i - 1,  9, jp, k);  f10 = f(i + 1, 10, jm, k)
            f11 = f(i - 1, 11, j,  km); f12 = f(i + 1, 12, j,  kp)
            f13 = f(i - 1, 13, j,  kp); f14 = f(i + 1, 14, j,  km)
            f15 = f(i,     15, jm, km); f16 = f(i,     16, jp, kp)
            f17 = f(i,     17, jm, kp); f18 = f(i,     18, jp, km)

            rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
                  f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
            irho = 1.0_sp / rho
            ux = (f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) * irho
            uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
            uz = (f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) * irho

            u2 = 1.0_sp - 1.5_sp * (ux * ux + uy * uy + uz * uz)
            b0 = inv_tau * W0_SP * rho
            b1 = inv_tau * W1_SP * rho
            b2 = inv_tau * W2_SP * rho

            f(i,      0, j,  k)  = om1 * f0  + b0 * u2
            c3 = 3.0_sp * ux; ca = u2 + 0.5_sp * c3 * c3
            f(i + 1,  2, j,  k)  = om1 * f1  + b1 * (ca + c3); f(i - 1,  1, j,  k)  = om1 * f2  + b1 * (ca - c3)
            c3 = 3.0_sp * uy; ca = u2 + 0.5_sp * c3 * c3
            f(i,      4, jp, k)  = om1 * f3  + b1 * (ca + c3); f(i,      3, jm, k)  = om1 * f4  + b1 * (ca - c3)
            c3 = 3.0_sp * uz; ca = u2 + 0.5_sp * c3 * c3
            f(i,      6, j,  kp) = om1 * f5  + b1 * (ca + c3); f(i,      5, j,  km) = om1 * f6  + b1 * (ca - c3)
            c = ux + uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            f(i + 1,  8, jp, k)  = om1 * f7  + b2 * (ca + c3); f(i - 1,  7, jm, k)  = om1 * f8  + b2 * (ca - c3)
            c = ux - uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            f(i + 1, 10, jm, k)  = om1 * f9  + b2 * (ca + c3); f(i - 1,  9, jp, k)  = om1 * f10 + b2 * (ca - c3)
            c = ux + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            f(i + 1, 12, j,  kp) = om1 * f11 + b2 * (ca + c3); f(i - 1, 11, j,  km) = om1 * f12 + b2 * (ca - c3)
            c = ux - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            f(i + 1, 14, j,  km) = om1 * f13 + b2 * (ca + c3); f(i - 1, 13, j,  kp) = om1 * f14 + b2 * (ca - c3)
            c = uy + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            f(i,     16, jp, kp) = om1 * f15 + b2 * (ca + c3); f(i,     15, jm, km) = om1 * f16 + b2 * (ca - c3)
            c = uy - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
            f(i,     18, jp, km) = om1 * f17 + b2 * (ca + c3); f(i,     17, jm, kp) = om1 * f18 + b2 * (ca - c3)
          end do
          if (nx > 1) then
            call lbm3d_aa_odd_cell_sp(f, ldx, ldy, nz, nx, j, k, nx - 1, 1, jm, jp, km, kp, inv_tau, om1)
          end if
        end do
      end do
    end if
  end subroutine lbm3d_bench_step_aa_sp

  pure subroutine lbm3d_aa_odd_cell_sp(f, ldx, ldy, nz, i, j, k, im, ip, jm, jp, km, kp, inv_tau, om1)
    integer, intent(in) :: ldx, ldy, nz, i, j, k, im, ip, jm, jp, km, kp
    real(sp), intent(inout) :: f(ldx, 0:18, ldy, nz)
    real(sp), intent(in) :: inv_tau, om1
    real(sp) :: rho, irho, ux, uy, uz, u2, b0, b1, b2, c, c3, ca
    real(sp) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, f9, f10, f11, f12, f13, f14, f15, f16, f17, f18

    f0  = f(i,   0, j,  k)
    f1  = f(im,  1, j,  k);  f2  = f(ip,  2, j,  k)
    f3  = f(i,   3, jm, k);  f4  = f(i,   4, jp, k)
    f5  = f(i,   5, j,  km); f6  = f(i,   6, j,  kp)
    f7  = f(im,  7, jm, k);  f8  = f(ip,  8, jp, k)
    f9  = f(im,  9, jp, k);  f10 = f(ip, 10, jm, k)
    f11 = f(im, 11, j,  km); f12 = f(ip, 12, j,  kp)
    f13 = f(im, 13, j,  kp); f14 = f(ip, 14, j,  km)
    f15 = f(i,  15, jm, km); f16 = f(i,  16, jp, kp)
    f17 = f(i,  17, jm, kp); f18 = f(i,  18, jp, km)

    rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8 + f9 + f10 + &
          f11 + f12 + f13 + f14 + f15 + f16 + f17 + f18
    irho = 1.0_sp / rho
    ux = (f1 - f2 + f7 - f8 + f9 - f10 + f11 - f12 + f13 - f14) * irho
    uy = (f3 - f4 + f7 - f8 - f9 + f10 + f15 - f16 + f17 - f18) * irho
    uz = (f5 - f6 + f11 - f12 - f13 + f14 + f15 - f16 - f17 + f18) * irho

    u2 = 1.0_sp - 1.5_sp * (ux * ux + uy * uy + uz * uz)
    b0 = inv_tau * W0_SP * rho
    b1 = inv_tau * W1_SP * rho
    b2 = inv_tau * W2_SP * rho

    f(i,   0, j,  k)  = om1 * f0  + b0 * u2
    c3 = 3.0_sp * ux; ca = u2 + 0.5_sp * c3 * c3
    f(ip,  2, j,  k)  = om1 * f1  + b1 * (ca + c3); f(im,  1, j,  k)  = om1 * f2  + b1 * (ca - c3)
    c3 = 3.0_sp * uy; ca = u2 + 0.5_sp * c3 * c3
    f(i,   4, jp, k)  = om1 * f3  + b1 * (ca + c3); f(i,   3, jm, k)  = om1 * f4  + b1 * (ca - c3)
    c3 = 3.0_sp * uz; ca = u2 + 0.5_sp * c3 * c3
    f(i,   6, j,  kp) = om1 * f5  + b1 * (ca + c3); f(i,   5, j,  km) = om1 * f6  + b1 * (ca - c3)
    c = ux + uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    f(ip,  8, jp, k)  = om1 * f7  + b2 * (ca + c3); f(im,  7, jm, k)  = om1 * f8  + b2 * (ca - c3)
    c = ux - uy; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    f(ip, 10, jm, k)  = om1 * f9  + b2 * (ca + c3); f(im,  9, jp, k)  = om1 * f10 + b2 * (ca - c3)
    c = ux + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    f(ip, 12, j,  kp) = om1 * f11 + b2 * (ca + c3); f(im, 11, j,  km) = om1 * f12 + b2 * (ca - c3)
    c = ux - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    f(ip, 14, j,  km) = om1 * f13 + b2 * (ca + c3); f(im, 13, j,  kp) = om1 * f14 + b2 * (ca - c3)
    c = uy + uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    f(i,  16, jp, kp) = om1 * f15 + b2 * (ca + c3); f(i,  15, jm, km) = om1 * f16 + b2 * (ca - c3)
    c = uy - uz; c3 = 3.0_sp * c; ca = u2 + 0.5_sp * c3 * c3
    f(i,  18, jp, km) = om1 * f17 + b2 * (ca + c3); f(i,  17, jm, kp) = om1 * f18 + b2 * (ca - c3)
  end subroutine lbm3d_aa_odd_cell_sp

end module swirltran_3d
