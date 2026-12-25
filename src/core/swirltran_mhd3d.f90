!> Wave 58 solver: 3D compressible ideal/resistive MHD with constrained transport.
!>
!> Eight conserved cell variables (rho, mx, my, mz, energy, Bx, By, Bz) plus
!> staggered face magnetic fields and Balsara-Spicer edge EMFs. After every CT
!> update all three cell-centered B components are replaced by face averages.
!> Godunov HLLE fluxes update only the hydrodynamic conserved fields.
!> Periodic Evans-Hawley / Toth Flux-CT keeps div_h(B)_rel at roundoff.
!> Edge EMFs reduce to the verified 2.5D Ez formula when z-derivatives vanish.
!>
!> Alfven oracle: Toth (2000) circularly polarized amplitudes reduced to
!> propagation along x (B0 = 1, rho = 1, amp = 0.1, va = 1).
module swirltran_mhd3d
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: dp
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  implicit none
  private

  public :: mhd3d_t, mhd3d_diag_t
  public :: mhd3d_init, mhd3d_destroy, mhd3d_set_uniform
  public :: mhd3d_init_alfven, mhd3d_init_brio, mhd3d_init_blast, mhd3d_init_fluxrope
  public :: mhd3d_step, mhd3d_suggest_dt, mhd3d_diagnostics, mhd3d_alfven_exact, &
       mhd3d_render, mhd3d_render_rgb

  integer, parameter :: NMIN = 4
  integer, parameter :: NMAX = 48
  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  real(dp), parameter :: RHO_MIN = 1.0e-8_dp
  real(dp), parameter :: P_MIN = 1.0e-8_dp
  real(dp), parameter :: GAM_LO = 1.05_dp
  real(dp), parameter :: GAM_HI = 3.0_dp

  type :: mhd3d_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: nz = 0
    real(dp) :: lx = 1.0_dp
    real(dp) :: ly = 1.0_dp
    real(dp) :: lz = 1.0_dp
    real(dp) :: dx = 1.0_dp
    real(dp) :: dy = 1.0_dp
    real(dp) :: dz = 1.0_dp
    real(dp) :: gamma = 5.0_dp / 3.0_dp
    real(dp) :: eta = 0.0_dp
    real(dp) :: lim_theta = 1.2_dp
    real(dp) :: sim_time = 0.0_dp
    integer :: step_count = 0
    integer :: floor_repairs = 0
    real(dp), allocatable :: u(:, :, :, :)
    real(dp), allocatable :: u1(:, :, :, :)
    real(dp), allocatable :: u0(:, :, :, :)
    real(dp), allocatable :: bxf(:, :, :), byf(:, :, :), bzf(:, :, :)
    real(dp), allocatable :: bxf1(:, :, :), byf1(:, :, :), bzf1(:, :, :)
    real(dp), allocatable :: bxf0(:, :, :), byf0(:, :, :), bzf0(:, :, :)
    real(dp), allocatable :: fx(:, :, :, :), fy(:, :, :, :), fz(:, :, :, :)
    real(dp), allocatable :: ex(:, :, :), ey(:, :, :), ez(:, :, :)
    real(dp), allocatable :: prim(:, :, :, :)
    real(dp), allocatable :: jx(:, :, :), jy(:, :, :), jz(:, :, :)
    integer, allocatable :: repairs(:, :, :)
  end type mhd3d_t

  type :: mhd3d_diag_t
    real(dp) :: mass = 0.0_dp
    real(dp) :: kinetic = 0.0_dp
    real(dp) :: magnetic = 0.0_dp
    real(dp) :: total_energy = 0.0_dp
    real(dp) :: min_rho = 0.0_dp
    real(dp) :: min_p = 0.0_dp
    real(dp) :: max_speed = 0.0_dp
    real(dp) :: max_abs_j = 0.0_dp
    real(dp) :: max_div_b_rel = 0.0_dp
    integer :: floor_repairs = 0
  end type mhd3d_diag_t

contains

  pure subroutine reset_clock(sim)
    type(mhd3d_t), intent(inout) :: sim
    sim%sim_time = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
  end subroutine reset_clock

  pure function grid_ready(sim) result(ok)
    type(mhd3d_t), intent(in) :: sim
    logical :: ok
    ok = allocated(sim%u)
  end function grid_ready

  pure subroutine mhd3d_init(sim, nx, ny, nz, lx, ly, lz, gamma, st)
    type(mhd3d_t), intent(out) :: sim
    integer, intent(in) :: nx, ny, nz
    real(dp), intent(in) :: lx, ly, lz, gamma
    type(status_t), intent(out) :: st
    integer :: ast

    st = status_ok()
    if (nx < NMIN .or. ny < NMIN .or. nz < NMIN .or. nx > NMAX .or. ny > NMAX .or. nz > NMAX) then
      st = status_fail(STAT_INVALID_ARG, 'mhd3d_init: grid must be in [4..48]^3')
      return
    end if
    if (.not. ieee_is_finite(lx) .or. .not. ieee_is_finite(ly) .or. .not. ieee_is_finite(lz)) then
      st = status_fail(STAT_INVALID_ARG, 'mhd3d_init: domain lengths must be positive finite')
      return
    end if
    if (lx <= 0.0_dp .or. ly <= 0.0_dp .or. lz <= 0.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'mhd3d_init: domain lengths must be positive finite')
      return
    end if
    if (.not. ieee_is_finite(gamma) .or. gamma <= GAM_LO .or. gamma >= GAM_HI) then
      st = status_fail(STAT_INVALID_ARG, 'mhd3d_init: gamma must be in (1.05, 3)')
      return
    end if

    sim%nx = nx
    sim%ny = ny
    sim%nz = nz
    sim%lx = lx
    sim%ly = ly
    sim%lz = lz
    sim%dx = lx / real(nx, dp)
    sim%dy = ly / real(ny, dp)
    sim%dz = lz / real(nz, dp)
    sim%gamma = gamma
    sim%eta = 0.0_dp
    call reset_clock(sim)

    ast = 0
    allocate(sim%u(8, nx, ny, nz), sim%u1(8, nx, ny, nz), sim%u0(8, nx, ny, nz), stat=ast)
    if (ast == 0) allocate(sim%bxf(nx, ny, nz), sim%byf(nx, ny, nz), sim%bzf(nx, ny, nz), &
         sim%bxf1(nx, ny, nz), sim%byf1(nx, ny, nz), sim%bzf1(nx, ny, nz), &
         sim%bxf0(nx, ny, nz), sim%byf0(nx, ny, nz), sim%bzf0(nx, ny, nz), stat=ast)
    if (ast == 0) allocate(sim%fx(nx, ny, nz, 8), sim%fy(nx, ny, nz, 8), sim%fz(nx, ny, nz, 8), stat=ast)
    if (ast == 0) allocate(sim%ex(nx, ny, nz), sim%ey(nx, ny, nz), sim%ez(nx, ny, nz), stat=ast)
    if (ast == 0) allocate(sim%prim(nx, ny, nz, 8), stat=ast)
    if (ast == 0) allocate(sim%jx(nx, ny, nz), sim%jy(nx, ny, nz), sim%jz(nx, ny, nz), stat=ast)
    if (ast == 0) allocate(sim%repairs(nx, ny, nz), stat=ast)
    if (ast /= 0) then
      call mhd3d_destroy(sim)
      st = status_fail(STAT_INVALID_ARG, 'mhd3d_init: allocation failed')
      return
    end if

    sim%u = 0.0_dp
    sim%u(1, :, :, :) = 1.0_dp
    sim%u(5, :, :, :) = 1.0_dp / (gamma - 1.0_dp)
    sim%u1 = sim%u
    sim%u0 = sim%u
    sim%bxf = 0.0_dp
    sim%byf = 0.0_dp
    sim%bzf = 0.0_dp
    sim%bxf1 = 0.0_dp
    sim%byf1 = 0.0_dp
    sim%bzf1 = 0.0_dp
    sim%bxf0 = 0.0_dp
    sim%byf0 = 0.0_dp
    sim%bzf0 = 0.0_dp
    sim%fx = 0.0_dp
    sim%fy = 0.0_dp
    sim%fz = 0.0_dp
    sim%ex = 0.0_dp
    sim%ey = 0.0_dp
    sim%ez = 0.0_dp
    sim%prim = 0.0_dp
    sim%jx = 0.0_dp
    sim%jy = 0.0_dp
    sim%jz = 0.0_dp
    sim%repairs = 0
  end subroutine mhd3d_init

  pure subroutine mhd3d_destroy(sim)
    type(mhd3d_t), intent(inout) :: sim
    if (allocated(sim%u)) deallocate(sim%u)
    if (allocated(sim%u1)) deallocate(sim%u1)
    if (allocated(sim%u0)) deallocate(sim%u0)
    if (allocated(sim%bxf)) deallocate(sim%bxf)
    if (allocated(sim%byf)) deallocate(sim%byf)
    if (allocated(sim%bzf)) deallocate(sim%bzf)
    if (allocated(sim%bxf1)) deallocate(sim%bxf1)
    if (allocated(sim%byf1)) deallocate(sim%byf1)
    if (allocated(sim%bzf1)) deallocate(sim%bzf1)
    if (allocated(sim%bxf0)) deallocate(sim%bxf0)
    if (allocated(sim%byf0)) deallocate(sim%byf0)
    if (allocated(sim%bzf0)) deallocate(sim%bzf0)
    if (allocated(sim%fx)) deallocate(sim%fx)
    if (allocated(sim%fy)) deallocate(sim%fy)
    if (allocated(sim%fz)) deallocate(sim%fz)
    if (allocated(sim%ex)) deallocate(sim%ex)
    if (allocated(sim%ey)) deallocate(sim%ey)
    if (allocated(sim%ez)) deallocate(sim%ez)
    if (allocated(sim%prim)) deallocate(sim%prim)
    if (allocated(sim%jx)) deallocate(sim%jx)
    if (allocated(sim%jy)) deallocate(sim%jy)
    if (allocated(sim%jz)) deallocate(sim%jz)
    if (allocated(sim%repairs)) deallocate(sim%repairs)
    sim%nx = 0
    sim%ny = 0
    sim%nz = 0
  end subroutine mhd3d_destroy

  pure subroutine put_cons(sim, i, j, k, rho, vx, vy, vz, p, bx, by, bz)
    type(mhd3d_t), intent(inout) :: sim
    integer, intent(in) :: i, j, k
    real(dp), intent(in) :: rho, vx, vy, vz, p, bx, by, bz
    real(dp) :: ke, me
    ke = 0.5_dp * rho * (vx * vx + vy * vy + vz * vz)
    me = 0.5_dp * (bx * bx + by * by + bz * bz)
    sim%u(1, i, j, k) = rho
    sim%u(2, i, j, k) = rho * vx
    sim%u(3, i, j, k) = rho * vy
    sim%u(4, i, j, k) = rho * vz
    sim%u(5, i, j, k) = p / (sim%gamma - 1.0_dp) + ke + me
    sim%u(6, i, j, k) = bx
    sim%u(7, i, j, k) = by
    sim%u(8, i, j, k) = bz
  end subroutine put_cons

  pure subroutine mhd3d_set_uniform(sim, rho, p, vx, vy, vz, bx, by, bz)
    type(mhd3d_t), intent(inout) :: sim
    real(dp), intent(in) :: rho, p, vx, vy, vz, bx, by, bz
    integer :: i, j, k
    if (.not. grid_ready(sim)) return
    call reset_clock(sim)
    sim%bxf = bx
    sim%byf = by
    sim%bzf = bz
    do k = 1, sim%nz
      do j = 1, sim%ny
        do i = 1, sim%nx
          call put_cons(sim, i, j, k, rho, vx, vy, vz, p, bx, by, bz)
        end do
      end do
    end do
  end subroutine mhd3d_set_uniform

  !> Toth (2000) circularly polarized amplitudes reduced to propagation along x.
  !> B0 = 1, rho = 1, amp = 0.1, va = 1. by and bz are the transverse field;
  !> vy = -by and vz = -bz. No extra digits beyond the stated amplitudes.
  pure subroutine mhd3d_alfven_exact(x, t, lx, by, bz, vy, vz)
    real(dp), intent(in) :: x, t, lx
    real(dp), intent(out) :: by, bz, vy, vz
    real(dp) :: k, phase, va
    if (.not. ieee_is_finite(x) .or. .not. ieee_is_finite(t) .or. .not. ieee_is_finite(lx) .or. lx <= 0.0_dp) then
      by = 0.0_dp
      bz = 0.0_dp
      vy = 0.0_dp
      vz = 0.0_dp
      return
    end if
    va = 1.0_dp
    k = 2.0_dp * PI_DP / lx
    phase = k * (x - va * t)
    by = 0.1_dp * cos(phase)
    bz = 0.1_dp * sin(phase)
    vy = -by
    vz = -bz
  end subroutine mhd3d_alfven_exact

  pure subroutine mhd3d_init_alfven(sim)
    type(mhd3d_t), intent(inout) :: sim
    integer :: i, j, k
    real(dp) :: x, by, bz, vy, vz
    if (.not. grid_ready(sim)) return
    if (sim%lx <= 0.0_dp) sim%lx = 1.0_dp
    if (sim%ly <= 0.0_dp) sim%ly = 1.0_dp
    if (sim%lz <= 0.0_dp) sim%lz = 1.0_dp
    sim%dx = sim%lx / real(sim%nx, dp)
    sim%dy = sim%ly / real(sim%ny, dp)
    sim%dz = sim%lz / real(sim%nz, dp)
    sim%gamma = 5.0_dp / 3.0_dp
    sim%eta = 0.0_dp
    call reset_clock(sim)
    do k = 1, sim%nz
      do j = 1, sim%ny
        do i = 1, sim%nx
          x = (real(i, dp) - 0.5_dp) * sim%dx
          call mhd3d_alfven_exact(x, 0.0_dp, sim%lx, by, bz, vy, vz)
          ! byf/bzf sampled at the cell-center x. No y or z variation, so both
          ! y-faces of a cell match and the initial staggered divergence is 0.
          sim%bxf(i, j, k) = 1.0_dp
          sim%byf(i, j, k) = by
          sim%bzf(i, j, k) = bz
          call put_cons(sim, i, j, k, 1.0_dp, 0.0_dp, vy, vz, 0.1_dp, 1.0_dp, by, bz)
        end do
      end do
    end do
  end subroutine mhd3d_init_alfven

  !> Classic Brio-Wu left/right states on a periodic domain (two interfaces).
  !> This is not a published 1D profile match: x is periodic, so the right state
  !> meets the left state again at the domain boundary. gamma = 2, Bx = 0.75.
  pure subroutine mhd3d_init_brio(sim)
    type(mhd3d_t), intent(inout) :: sim
    integer :: i, j, k, nh
    real(dp) :: rho, p, by
    if (.not. grid_ready(sim)) return
    sim%gamma = 2.0_dp
    sim%eta = 0.0_dp
    call reset_clock(sim)
    nh = sim%nx / 2
    do k = 1, sim%nz
      do j = 1, sim%ny
        do i = 1, sim%nx
          if (i <= nh) then
            rho = 1.0_dp
            p = 1.0_dp
            by = 1.0_dp
          else
            rho = 0.125_dp
            p = 0.1_dp
            by = -1.0_dp
          end if
          sim%bxf(i, j, k) = 0.75_dp
          sim%byf(i, j, k) = by
          sim%bzf(i, j, k) = 0.0_dp
          call put_cons(sim, i, j, k, rho, 0.0_dp, 0.0_dp, 0.0_dp, p, 0.75_dp, by, 0.0_dp)
        end do
      end do
    end do
  end subroutine mhd3d_init_brio

  pure subroutine mhd3d_init_blast(sim)
    type(mhd3d_t), intent(inout) :: sim
    integer :: i, j, k
    real(dp) :: xc, yc, zc, r2, rad, p, cx, cy, cz
    if (.not. grid_ready(sim)) return
    sim%gamma = 5.0_dp / 3.0_dp
    sim%eta = 0.0_dp
    call reset_clock(sim)
    rad = 0.15_dp * sim%lx
    cx = 0.5_dp * sim%lx
    cy = 0.5_dp * sim%ly
    cz = 0.5_dp * sim%lz
    sim%bxf = 0.1_dp
    sim%byf = 0.0_dp
    sim%bzf = 0.0_dp
    do k = 1, sim%nz
      do j = 1, sim%ny
        do i = 1, sim%nx
          xc = (real(i, dp) - 0.5_dp) * sim%dx
          yc = (real(j, dp) - 0.5_dp) * sim%dy
          zc = (real(k, dp) - 0.5_dp) * sim%dz
          r2 = (xc - cx) * (xc - cx) + (yc - cy) * (yc - cy) + (zc - cz) * (zc - cz)
          if (r2 < rad * rad) then
            p = 10.0_dp
          else
            p = 0.1_dp
          end if
          call put_cons(sim, i, j, k, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, p, 0.1_dp, 0.0_dp, 0.0_dp)
        end do
      end do
    end do
  end subroutine mhd3d_init_blast

  !> Corner vector potential of a periodic flux rope. Face fields are the
  !> discrete curl of Az plus a z-invariant Bz, so the staggered divergence
  !> is identically zero. A0 = sig keeps the in-plane |B| peak O(1); Bz0 = 1.
  pure function fluxrope_az(i, j, dx, dy, lx, ly, a0, sig) result(az)
    integer, intent(in) :: i, j
    real(dp), intent(in) :: dx, dy, lx, ly, a0, sig
    real(dp) :: az
    real(dp) :: rx, ry
    rx = real(i, dp) * dx - 0.5_dp * lx
    ry = real(j, dp) * dy - 0.5_dp * ly
    rx = rx - lx * real(nint(rx / lx), dp)
    ry = ry - ly * real(nint(ry / ly), dp)
    az = a0 * exp(-(rx * rx + ry * ry) / (sig * sig))
  end function fluxrope_az

  pure subroutine mhd3d_init_fluxrope(sim, eta)
    type(mhd3d_t), intent(inout) :: sim
    real(dp), intent(in), optional :: eta
    integer :: i, j, k, im, jm
    real(dp) :: sig, a0, az_ij, az_im, az_jm, xc, yc, rx, ry, bz, bx, by
    if (.not. grid_ready(sim)) return
    sim%gamma = 5.0_dp / 3.0_dp
    sim%eta = 0.0_dp
    if (present(eta)) then
      if (ieee_is_finite(eta) .and. eta >= 0.0_dp) sim%eta = eta
    end if
    call reset_clock(sim)
    sig = 0.15_dp * sim%lx
    a0 = sig
    do j = 1, sim%ny
      jm = merge(sim%ny, j - 1, j == 1)
      do i = 1, sim%nx
        im = merge(sim%nx, i - 1, i == 1)
        az_ij = fluxrope_az(i, j, sim%dx, sim%dy, sim%lx, sim%ly, a0, sig)
        az_jm = fluxrope_az(i, jm, sim%dx, sim%dy, sim%lx, sim%ly, a0, sig)
        az_im = fluxrope_az(im, j, sim%dx, sim%dy, sim%lx, sim%ly, a0, sig)
        do k = 1, sim%nz
          sim%bxf(i, j, k) = (az_ij - az_jm) / sim%dy
          sim%byf(i, j, k) = -(az_ij - az_im) / sim%dx
        end do
      end do
    end do
    do k = 1, sim%nz
      do j = 1, sim%ny
        do i = 1, sim%nx
          xc = (real(i, dp) - 0.5_dp) * sim%dx
          yc = (real(j, dp) - 0.5_dp) * sim%dy
          rx = xc - 0.5_dp * sim%lx
          ry = yc - 0.5_dp * sim%ly
          rx = rx - sim%lx * real(nint(rx / sim%lx), dp)
          ry = ry - sim%ly * real(nint(ry / sim%ly), dp)
          bz = exp(-(rx * rx + ry * ry) / (sig * sig))
          sim%bzf(i, j, k) = bz
        end do
      end do
    end do
    do k = 1, sim%nz
      do j = 1, sim%ny
        jm = merge(sim%ny, j - 1, j == 1)
        do i = 1, sim%nx
          im = merge(sim%nx, i - 1, i == 1)
          bx = 0.5_dp * (sim%bxf(im, j, k) + sim%bxf(i, j, k))
          by = 0.5_dp * (sim%byf(i, jm, k) + sim%byf(i, j, k))
          bz = sim%bzf(i, j, k)
          call put_cons(sim, i, j, k, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, bx, by, bz)
        end do
      end do
    end do
  end subroutine mhd3d_init_fluxrope

  !> Unit-stride SoA primitives: prim(nx, ny, nz, 1:8) = (rho, vx, vy, vz, p, bx, by, bz).
  pure subroutine map_prim(u, bxf, byf, bzf, prim, nx, ny, nz, gam, use_dc)
    integer, intent(in) :: nx, ny, nz
    real(dp), intent(in) :: u(8, nx, ny, nz), bxf(nx, ny, nz), byf(nx, ny, nz), bzf(nx, ny, nz), gam
    real(dp), intent(inout) :: prim(nx, ny, nz, 8)
    logical, intent(in) :: use_dc
    integer :: i, j, k, im, jm, km
    real(dp) :: gm1, rho, vx, vy, vz, bx, by, bz, ke, me, p

    gm1 = gam - 1.0_dp
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny) local(i, im, jm, km, rho, vx, vy, vz, bx, by, bz, ke, me, p)
        jm = merge(ny, j - 1, j == 1)
        km = merge(nz, k - 1, k == 1)
        do i = 1, nx
          im = merge(nx, i - 1, i == 1)
          bx = 0.5_dp * (bxf(im, j, k) + bxf(i, j, k))
          by = 0.5_dp * (byf(i, jm, k) + byf(i, j, k))
          bz = 0.5_dp * (bzf(i, j, km) + bzf(i, j, k))
          rho = max(RHO_MIN, u(1, i, j, k))
          vx = u(2, i, j, k) / rho
          vy = u(3, i, j, k) / rho
          vz = u(4, i, j, k) / rho
          ke = 0.5_dp * rho * (vx * vx + vy * vy + vz * vz)
          me = 0.5_dp * (bx * bx + by * by + bz * bz)
          p = max(P_MIN, gm1 * (u(5, i, j, k) - ke - me))
          prim(i, j, k, 1) = rho; prim(i, j, k, 2) = vx; prim(i, j, k, 3) = vy; prim(i, j, k, 4) = vz
          prim(i, j, k, 5) = p;   prim(i, j, k, 6) = bx; prim(i, j, k, 7) = by; prim(i, j, k, 8) = bz
        end do
      end do
    else
      do k = 1, nz
        km = merge(nz, k - 1, k == 1)
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1)
          do i = 1, nx
            im = merge(nx, i - 1, i == 1)
            bx = 0.5_dp * (bxf(im, j, k) + bxf(i, j, k))
            by = 0.5_dp * (byf(i, jm, k) + byf(i, j, k))
            bz = 0.5_dp * (bzf(i, j, km) + bzf(i, j, k))
            rho = max(RHO_MIN, u(1, i, j, k))
            vx = u(2, i, j, k) / rho
            vy = u(3, i, j, k) / rho
            vz = u(4, i, j, k) / rho
            ke = 0.5_dp * rho * (vx * vx + vy * vy + vz * vz)
            me = 0.5_dp * (bx * bx + by * by + bz * bz)
            p = max(P_MIN, gm1 * (u(5, i, j, k) - ke - me))
            prim(i, j, k, 1) = rho; prim(i, j, k, 2) = vx; prim(i, j, k, 3) = vy; prim(i, j, k, 4) = vz
            prim(i, j, k, 5) = p;   prim(i, j, k, 6) = bx; prim(i, j, k, 7) = by; prim(i, j, k, 8) = bz
          end do
        end do
      end do
    end if
  end subroutine map_prim

  !> Branch-free 0/1-weighted unit-stride HLLE flux on one 1D pencil (X, Y, or Z).
  pure subroutine hlle_pencil_dp(rL, vnL, vtL, v3L, pL, bn, btL, b3L, &
       rR, vnR, vtR, v3R, pR, btR, b3R, n, gam, inv_gm1, f1, f2, f3, f4, f5, f7, f8)
    integer, intent(in) :: n
    real(dp), intent(in) :: gam, inv_gm1
    real(dp), intent(in) :: rL(n), vnL(n), vtL(n), v3L(n), pL(n), bn(n), btL(n), b3L(n)
    real(dp), intent(in) :: rR(n), vnR(n), vtR(n), v3R(n), pR(n), btR(n), b3R(n)
    real(dp), intent(out) :: f1(n), f2(n), f3(n), f4(n), f5(n), f7(n), f8(n)
    integer :: i
    real(dp) :: inv_rL, a2L, b2L_v, bn2L, cfL, inv_rR, a2R, b2R_v, bn2R, cfR
    real(dp) :: sL, sR, inv_ds, wtL, wtR, wtS
    real(dp) :: b2L, ptL, eL, vdbL, b2R, ptR, eR, vdbR
    real(dp) :: fl1, fl2, fl3, fl4, fl5, fl7, fl8
    real(dp) :: fr1, fr2, fr3, fr4, fr5, fr7, fr8
    real(dp) :: hs1, hs2, hs3, hs4, hs5, hs7, hs8

    do i = 1, n
      inv_rL = 1.0_dp / max(RHO_MIN, rL(i))
      a2L = gam * max(P_MIN, pL(i)) * inv_rL
      b2L = bn(i) * bn(i) + btL(i) * btL(i) + b3L(i) * b3L(i)
      b2L_v = b2L * inv_rL; bn2L = bn(i) * bn(i) * inv_rL
      cfL = sqrt(max(1.0e-10_dp, 0.5_dp * (a2L + b2L_v + &
            sqrt(max(0.0_dp, (a2L + b2L_v) * (a2L + b2L_v) - 4.0_dp * a2L * bn2L)))))

      inv_rR = 1.0_dp / max(RHO_MIN, rR(i))
      a2R = gam * max(P_MIN, pR(i)) * inv_rR
      b2R = bn(i) * bn(i) + btR(i) * btR(i) + b3R(i) * b3R(i)
      b2R_v = b2R * inv_rR; bn2R = bn(i) * bn(i) * inv_rR
      cfR = sqrt(max(1.0e-10_dp, 0.5_dp * (a2R + b2R_v + &
            sqrt(max(0.0_dp, (a2R + b2R_v) * (a2R + b2R_v) - 4.0_dp * a2R * bn2R)))))

      sL = min(vnL(i) - cfL, vnR(i) - cfR)
      sR = max(vnL(i) + cfL, vnR(i) + cfR)

      ptL = pL(i) + 0.5_dp * b2L
      eL = pL(i) * inv_gm1 + 0.5_dp * rL(i) * (vnL(i)*vnL(i) + vtL(i)*vtL(i) + v3L(i)*v3L(i)) + 0.5_dp * b2L
      vdbL = vnL(i) * bn(i) + vtL(i) * btL(i) + v3L(i) * b3L(i)
      fl1 = rL(i) * vnL(i)
      fl2 = fl1 * vnL(i) + ptL - bn(i) * bn(i)
      fl3 = fl1 * vtL(i) - bn(i) * btL(i)
      fl4 = fl1 * v3L(i) - bn(i) * b3L(i)
      fl5 = (eL + ptL) * vnL(i) - bn(i) * vdbL
      fl7 = vnL(i) * btL(i) - vtL(i) * bn(i)
      fl8 = vnL(i) * b3L(i) - v3L(i) * bn(i)

      ptR = pR(i) + 0.5_dp * b2R
      eR = pR(i) * inv_gm1 + 0.5_dp * rR(i) * (vnR(i)*vnR(i) + vtR(i)*vtR(i) + v3R(i)*v3R(i)) + 0.5_dp * b2R
      vdbR = vnR(i) * bn(i) + vtR(i) * btR(i) + v3R(i) * b3R(i)
      fr1 = rR(i) * vnR(i)
      fr2 = fr1 * vnR(i) + ptR - bn(i) * bn(i)
      fr3 = fr1 * vtR(i) - bn(i) * btR(i)
      fr4 = fr1 * v3R(i) - bn(i) * b3R(i)
      fr5 = (eR + ptR) * vnR(i) - bn(i) * vdbR
      fr7 = vnR(i) * btR(i) - vtR(i) * bn(i)
      fr8 = vnR(i) * b3R(i) - v3R(i) * bn(i)

      inv_ds = 1.0_dp / max(1.0e-12_dp, sR - sL)
      hs1 = (sR * fl1 - sL * fr1 + sL * sR * (rR(i) - rL(i))) * inv_ds
      hs2 = (sR * fl2 - sL * fr2 + sL * sR * (fr1 - fl1)) * inv_ds
      hs3 = (sR * fl3 - sL * fr3 + sL * sR * (rR(i) * vtR(i) - rL(i) * vtL(i))) * inv_ds
      hs4 = (sR * fl4 - sL * fr4 + sL * sR * (rR(i) * v3R(i) - rL(i) * v3L(i))) * inv_ds
      hs5 = (sR * fl5 - sL * fr5 + sL * sR * (eR - eL)) * inv_ds
      hs7 = (sR * fl7 - sL * fr7 + sL * sR * (btR(i) - btL(i))) * inv_ds
      hs8 = (sR * fl8 - sL * fr8 + sL * sR * (b3R(i) - b3L(i))) * inv_ds

      wtL = 0.5_dp + sign(0.5_dp, sL + 0.0_dp)
      wtR = (1.0_dp - wtL) * (0.5_dp + sign(0.5_dp, -sR + 0.0_dp))
      wtS = 1.0_dp - wtL - wtR
      f1(i) = wtL * fl1 + wtR * fr1 + wtS * hs1
      f2(i) = wtL * fl2 + wtR * fr2 + wtS * hs2
      f3(i) = wtL * fl3 + wtR * fr3 + wtS * hs3
      f4(i) = wtL * fl4 + wtR * fr4 + wtS * hs4
      f5(i) = wtL * fl5 + wtR * fr5 + wtS * hs5
      f7(i) = wtL * fl7 + wtR * fr7 + wtS * hs7
      f8(i) = wtL * fl8 + wtR * fr8 + wtS * hs8
    end do
  end subroutine hlle_pencil_dp

  !> Compute branch-free generalized minmod half-slope 0.5*s for one unit-stride pencil.
  pure subroutine slope_half_pencil_dp(n, th, qm, qc, qp, hs)
    integer, intent(in) :: n
    real(dp), intent(in) :: th, qm(n), qc(n), qp(n)
    real(dp), intent(out) :: hs(n)
    integer :: i
    real(dp) :: a, b, c, sa, sb, sc

    if (th <= 0.0_dp) then
      hs = 0.0_dp
      return
    end if
    do i = 1, n
      a = th * (qc(i) - qm(i))
      b = 0.5_dp * (qp(i) - qm(i))
      c = th * (qp(i) - qc(i))
      sa = sign(0.5_dp, a); sb = sign(0.5_dp, b); sc = sign(0.5_dp, c)
      hs(i) = 0.5_dp * (sa + sb) * abs(sa + sc) * min(abs(a), min(abs(b), abs(c)))
    end do
  end subroutine slope_half_pencil_dp

  pure subroutine flux_x_row(prim, bxf, fx, nx, ny, nz, j, k, gam, inv_gm1, th)
    integer, intent(in) :: nx, ny, nz, j, k
    real(dp), intent(in) :: prim(nx, ny, nz, 8), bxf(nx, ny, nz), gam, inv_gm1, th
    real(dp), intent(inout) :: fx(nx, ny, nz, 8)
    real(dp) :: w(0:nx + 1, 7), s(1:nx + 1, 7)
    real(dp) :: rL(nx), vxL(nx), vyL(nx), vzL(nx), pL(nx), byL(nx), bzL(nx)
    real(dp) :: rR(nx), vxR(nx), vyR(nx), vzR(nx), pR(nx), byR(nx), bzR(nx)
    integer :: i, m
    real(dp) :: okL, okR

    do i = 1, nx
      w(i, 1) = prim(i, j, k, 1); w(i, 2) = prim(i, j, k, 2); w(i, 3) = prim(i, j, k, 3)
      w(i, 4) = prim(i, j, k, 4); w(i, 5) = prim(i, j, k, 5); w(i, 6) = prim(i, j, k, 7)
      w(i, 7) = prim(i, j, k, 8)
    end do
    w(0, :) = w(nx, :)
    w(nx + 1, :) = w(1, :)

    ! Compute each cell's limited half-slope ONCE (halves minmod work vs per-face).
    do m = 1, 7
      call slope_half_pencil_dp(nx, th, w(0:nx-1, m), w(1:nx, m), w(2:nx+1, m), s(1:nx, m))
    end do
    s(nx + 1, :) = s(1, :)

    do i = 1, nx
      okL = merge(1.0_dp, 0.0_dp, (w(i, 1) + s(i, 1)) > RHO_MIN .and. (w(i, 5) + s(i, 5)) > P_MIN)
      rL(i)  = w(i, 1) + okL * s(i, 1); vxL(i) = w(i, 2) + okL * s(i, 2)
      vyL(i) = w(i, 3) + okL * s(i, 3); vzL(i) = w(i, 4) + okL * s(i, 4)
      pL(i)  = w(i, 5) + okL * s(i, 5); byL(i) = w(i, 6) + okL * s(i, 6); bzL(i) = w(i, 7) + okL * s(i, 7)

      okR = merge(1.0_dp, 0.0_dp, (w(i + 1, 1) - s(i + 1, 1)) > RHO_MIN .and. &
                                  (w(i + 1, 5) - s(i + 1, 5)) > P_MIN)
      rR(i)  = w(i + 1, 1) - okR * s(i + 1, 1); vxR(i) = w(i + 1, 2) - okR * s(i + 1, 2)
      vyR(i) = w(i + 1, 3) - okR * s(i + 1, 3); vzR(i) = w(i + 1, 4) - okR * s(i + 1, 4)
      pR(i)  = w(i + 1, 5) - okR * s(i + 1, 5); byR(i) = w(i + 1, 6) - okR * s(i + 1, 6)
      bzR(i) = w(i + 1, 7) - okR * s(i + 1, 7)
    end do

    call hlle_pencil_dp(rL, vxL, vyL, vzL, pL, bxf(:, j, k), byL, bzL, &
         rR, vxR, vyR, vzR, pR, byR, bzR, nx, gam, inv_gm1, &
         fx(:, j, k, 1), fx(:, j, k, 2), fx(:, j, k, 3), fx(:, j, k, 4), &
         fx(:, j, k, 5), fx(:, j, k, 7), fx(:, j, k, 8))
    fx(:, j, k, 6) = 0.0_dp
  end subroutine flux_x_row

  !> Rolling 2-row L1 slope buffer across one z-plane (computes each cell's Y-slope ONCE).
  pure subroutine flux_y_plane(prim, byf, fy, nx, ny, nz, k, gam, inv_gm1, th)
    integer, intent(in) :: nx, ny, nz, k
    real(dp), intent(in) :: prim(nx, ny, nz, 8), byf(nx, ny, nz), gam, inv_gm1, th
    real(dp), intent(inout) :: fy(nx, ny, nz, 8)
    real(dp) :: s1(nx, 7), sc(nx, 7), sn(nx, 7)
    real(dp) :: rL(nx), vnL(nx), vtL(nx), v3L(nx), pL(nx), btL(nx), b3L(nx)
    real(dp) :: rR(nx), vnR(nx), vtR(nx), v3R(nx), pR(nx), btR(nx), b3R(nx)
    integer, parameter :: MAP(7) = [1, 3, 2, 4, 5, 6, 8]
    integer :: i, j, jp, jpp, m, idx
    real(dp) :: okL, okR

    do m = 1, 7
      idx = MAP(m)
      call slope_half_pencil_dp(nx, th, prim(:, ny, k, idx), prim(:, 1, k, idx), prim(:, 2, k, idx), s1(:, m))
    end do
    sc = s1
    do j = 1, ny
      jp = merge(1, j + 1, j == ny)
      if (jp == 1) then
        sn = s1
      else
        jpp = merge(1, jp + 1, jp == ny)
        do m = 1, 7
          idx = MAP(m)
          call slope_half_pencil_dp(nx, th, prim(:, j, k, idx), prim(:, jp, k, idx), prim(:, jpp, k, idx), sn(:, m))
        end do
      end if
      do i = 1, nx
        okL = merge(1.0_dp, 0.0_dp, (prim(i, j, k, 1) + sc(i, 1)) > RHO_MIN .and. &
                                    (prim(i, j, k, 5) + sc(i, 5)) > P_MIN)
        rL(i)  = prim(i, j, k, 1) + okL * sc(i, 1); vnL(i) = prim(i, j, k, 3) + okL * sc(i, 2)
        vtL(i) = prim(i, j, k, 2) + okL * sc(i, 3); v3L(i) = prim(i, j, k, 4) + okL * sc(i, 4)
        pL(i)  = prim(i, j, k, 5) + okL * sc(i, 5); btL(i) = prim(i, j, k, 6) + okL * sc(i, 6)
        b3L(i) = prim(i, j, k, 8) + okL * sc(i, 7)

        okR = merge(1.0_dp, 0.0_dp, (prim(i, jp, k, 1) - sn(i, 1)) > RHO_MIN .and. &
                                    (prim(i, jp, k, 5) - sn(i, 5)) > P_MIN)
        rR(i)  = prim(i, jp, k, 1) - okR * sn(i, 1); vnR(i) = prim(i, jp, k, 3) - okR * sn(i, 2)
        vtR(i) = prim(i, jp, k, 2) - okR * sn(i, 3); v3R(i) = prim(i, jp, k, 4) - okR * sn(i, 4)
        pR(i)  = prim(i, jp, k, 5) - okR * sn(i, 5); btR(i) = prim(i, jp, k, 6) - okR * sn(i, 6)
        b3R(i) = prim(i, jp, k, 8) - okR * sn(i, 7)
      end do
      call hlle_pencil_dp(rL, vnL, vtL, v3L, pL, byf(:, j, k), btL, b3L, &
           rR, vnR, vtR, v3R, pR, btR, b3R, nx, gam, inv_gm1, &
           fy(:, j, k, 1), fy(:, j, k, 3), fy(:, j, k, 2), fy(:, j, k, 4), &
           fy(:, j, k, 5), fy(:, j, k, 6), fy(:, j, k, 8))
      fy(:, j, k, 7) = 0.0_dp
      sc = sn
    end do
  end subroutine flux_y_plane

  !> Rolling 2-row L1 slope buffer along z for row j (computes each cell's Z-slope ONCE).
  pure subroutine flux_z_slab(prim, bzf, fz, nx, ny, nz, j, gam, inv_gm1, th)
    integer, intent(in) :: nx, ny, nz, j
    real(dp), intent(in) :: prim(nx, ny, nz, 8), bzf(nx, ny, nz), gam, inv_gm1, th
    real(dp), intent(inout) :: fz(nx, ny, nz, 8)
    real(dp) :: s1(nx, 7), sc(nx, 7), sn(nx, 7)
    real(dp) :: rL(nx), vnL(nx), vtL(nx), v3L(nx), pL(nx), btL(nx), b3L(nx)
    real(dp) :: rR(nx), vnR(nx), vtR(nx), v3R(nx), pR(nx), btR(nx), b3R(nx)
    integer, parameter :: MAP(7) = [1, 4, 2, 3, 5, 6, 7]
    integer :: i, k, kp, kpp, m, idx
    real(dp) :: okL, okR

    do m = 1, 7
      idx = MAP(m)
      call slope_half_pencil_dp(nx, th, prim(:, j, nz, idx), prim(:, j, 1, idx), prim(:, j, 2, idx), s1(:, m))
    end do
    sc = s1
    do k = 1, nz
      kp = merge(1, k + 1, k == nz)
      if (kp == 1) then
        sn = s1
      else
        kpp = merge(1, kp + 1, kp == nz)
        do m = 1, 7
          idx = MAP(m)
          call slope_half_pencil_dp(nx, th, prim(:, j, k, idx), prim(:, j, kp, idx), prim(:, j, kpp, idx), sn(:, m))
        end do
      end if
      do i = 1, nx
        okL = merge(1.0_dp, 0.0_dp, (prim(i, j, k, 1) + sc(i, 1)) > RHO_MIN .and. &
                                    (prim(i, j, k, 5) + sc(i, 5)) > P_MIN)
        rL(i)  = prim(i, j, k, 1) + okL * sc(i, 1); vnL(i) = prim(i, j, k, 4) + okL * sc(i, 2)
        vtL(i) = prim(i, j, k, 2) + okL * sc(i, 3); v3L(i) = prim(i, j, k, 3) + okL * sc(i, 4)
        pL(i)  = prim(i, j, k, 5) + okL * sc(i, 5); btL(i) = prim(i, j, k, 6) + okL * sc(i, 6)
        b3L(i) = prim(i, j, k, 7) + okL * sc(i, 7)

        okR = merge(1.0_dp, 0.0_dp, (prim(i, j, kp, 1) - sn(i, 1)) > RHO_MIN .and. &
                                    (prim(i, j, kp, 5) - sn(i, 5)) > P_MIN)
        rR(i)  = prim(i, j, kp, 1) - okR * sn(i, 1); vnR(i) = prim(i, j, kp, 4) - okR * sn(i, 2)
        vtR(i) = prim(i, j, kp, 2) - okR * sn(i, 3); v3R(i) = prim(i, j, kp, 3) - okR * sn(i, 4)
        pR(i)  = prim(i, j, kp, 5) - okR * sn(i, 5); btR(i) = prim(i, j, kp, 6) - okR * sn(i, 6)
        b3R(i) = prim(i, j, kp, 7) - okR * sn(i, 7)
      end do
      call hlle_pencil_dp(rL, vnL, vtL, v3L, pL, bzf(:, j, k), btL, b3L, &
           rR, vnR, vtR, v3R, pR, btR, b3R, nx, gam, inv_gm1, &
           fz(:, j, k, 1), fz(:, j, k, 4), fz(:, j, k, 2), fz(:, j, k, 3), &
           fz(:, j, k, 5), fz(:, j, k, 6), fz(:, j, k, 7))
      fz(:, j, k, 8) = 0.0_dp
      sc = sn
    end do
  end subroutine flux_z_slab

  pure subroutine map_flux(prim, bxf, byf, bzf, fx, fy, fz, nx, ny, nz, gam, th, use_dc)
    integer, intent(in) :: nx, ny, nz
    real(dp), intent(in) :: prim(nx, ny, nz, 8), bxf(nx, ny, nz), byf(nx, ny, nz), bzf(nx, ny, nz), gam, th
    real(dp), intent(inout) :: fx(nx, ny, nz, 8), fy(nx, ny, nz, 8), fz(nx, ny, nz, 8)
    logical, intent(in) :: use_dc
    integer :: j, k
    real(dp) :: inv_gm1

    inv_gm1 = 1.0_dp / (gam - 1.0_dp)
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny)
        call flux_x_row(prim, bxf, fx, nx, ny, nz, j, k, gam, inv_gm1, th)
      end do
      do concurrent (k = 1:nz)
        call flux_y_plane(prim, byf, fy, nx, ny, nz, k, gam, inv_gm1, th)
      end do
      do concurrent (j = 1:ny)
        call flux_z_slab(prim, bzf, fz, nx, ny, nz, j, gam, inv_gm1, th)
      end do
    else
      do k = 1, nz
        do j = 1, ny
          call flux_x_row(prim, bxf, fx, nx, ny, nz, j, k, gam, inv_gm1, th)
        end do
        call flux_y_plane(prim, byf, fy, nx, ny, nz, k, gam, inv_gm1, th)
      end do
      do j = 1, ny
        call flux_z_slab(prim, bzf, fz, nx, ny, nz, j, gam, inv_gm1, th)
      end do
    end if
  end subroutine map_flux

  pure subroutine map_current(prim, jx, jy, jz, nx, ny, nz, dx, dy, dz, use_dc)
    integer, intent(in) :: nx, ny, nz
    real(dp), intent(in) :: prim(nx, ny, nz, 8), dx, dy, dz
    real(dp), intent(inout) :: jx(nx, ny, nz), jy(nx, ny, nz), jz(nx, ny, nz)
    logical, intent(in) :: use_dc
    integer :: i, j, k, jm, jp, km, kp
    real(dp) :: inv2dx, inv2dy, inv2dz

    inv2dx = 0.5_dp / dx; inv2dy = 0.5_dp / dy; inv2dz = 0.5_dp / dz
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny) local(i, jm, jp, km, kp)
        jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
        km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
        jx(1, j, k) = (prim(1, jp, k, 8) - prim(1, jm, k, 8)) * inv2dy - &
                      (prim(1, j, kp, 7) - prim(1, j, km, 7)) * inv2dz
        jy(1, j, k) = (prim(1, j, kp, 6) - prim(1, j, km, 6)) * inv2dz - &
                      (prim(2, j, k, 8) - prim(nx, j, k, 8)) * inv2dx
        jz(1, j, k) = (prim(2, j, k, 7) - prim(nx, j, k, 7)) * inv2dx - &
                      (prim(1, jp, k, 6) - prim(1, jm, k, 6)) * inv2dy
        do i = 2, nx - 1
          jx(i, j, k) = (prim(i, jp, k, 8) - prim(i, jm, k, 8)) * inv2dy - &
                        (prim(i, j, kp, 7) - prim(i, j, km, 7)) * inv2dz
          jy(i, j, k) = (prim(i, j, kp, 6) - prim(i, j, km, 6)) * inv2dz - &
                        (prim(i + 1, j, k, 8) - prim(i - 1, j, k, 8)) * inv2dx
          jz(i, j, k) = (prim(i + 1, j, k, 7) - prim(i - 1, j, k, 7)) * inv2dx - &
                        (prim(i, jp, k, 6) - prim(i, jm, k, 6)) * inv2dy
        end do
        jx(nx, j, k) = (prim(nx, jp, k, 8) - prim(nx, jm, k, 8)) * inv2dy - &
                       (prim(nx, j, kp, 7) - prim(nx, j, km, 7)) * inv2dz
        jy(nx, j, k) = (prim(nx, j, kp, 6) - prim(nx, j, km, 6)) * inv2dz - &
                       (prim(1, j, k, 8) - prim(nx - 1, j, k, 8)) * inv2dx
        jz(nx, j, k) = (prim(1, j, k, 7) - prim(nx - 1, j, k, 7)) * inv2dx - &
                       (prim(nx, jp, k, 6) - prim(nx, jm, k, 6)) * inv2dy
      end do
    else
      do k = 1, nz
        km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
          jx(1, j, k) = (prim(1, jp, k, 8) - prim(1, jm, k, 8)) * inv2dy - &
                        (prim(1, j, kp, 7) - prim(1, j, km, 7)) * inv2dz
          jy(1, j, k) = (prim(1, j, kp, 6) - prim(1, j, km, 6)) * inv2dz - &
                        (prim(2, j, k, 8) - prim(nx, j, k, 8)) * inv2dx
          jz(1, j, k) = (prim(2, j, k, 7) - prim(nx, j, k, 7)) * inv2dx - &
                        (prim(1, jp, k, 6) - prim(1, jm, k, 6)) * inv2dy
          do i = 2, nx - 1
            jx(i, j, k) = (prim(i, jp, k, 8) - prim(i, jm, k, 8)) * inv2dy - &
                          (prim(i, j, kp, 7) - prim(i, j, km, 7)) * inv2dz
            jy(i, j, k) = (prim(i, j, kp, 6) - prim(i, j, km, 6)) * inv2dz - &
                          (prim(i + 1, j, k, 8) - prim(i - 1, j, k, 8)) * inv2dx
            jz(i, j, k) = (prim(i + 1, j, k, 7) - prim(i - 1, j, k, 7)) * inv2dx - &
                          (prim(i, jp, k, 6) - prim(i, jm, k, 6)) * inv2dy
          end do
          jx(nx, j, k) = (prim(nx, jp, k, 8) - prim(nx, jm, k, 8)) * inv2dy - &
                         (prim(nx, j, kp, 7) - prim(nx, j, km, 7)) * inv2dz
          jy(nx, j, k) = (prim(nx, j, kp, 6) - prim(nx, j, km, 6)) * inv2dz - &
                         (prim(1, j, k, 8) - prim(nx - 1, j, k, 8)) * inv2dx
          jz(nx, j, k) = (prim(1, j, k, 7) - prim(nx - 1, j, k, 7)) * inv2dx - &
                         (prim(nx, jp, k, 6) - prim(nx, jm, k, 6)) * inv2dy
        end do
      end do
    end if
  end subroutine map_current

  pure subroutine map_emf(fx, fy, fz, jx, jy, jz, ex, ey, ez, nx, ny, nz, eta, use_dc)
    integer, intent(in) :: nx, ny, nz
    real(dp), intent(in) :: fx(nx, ny, nz, 8), fy(nx, ny, nz, 8), fz(nx, ny, nz, 8)
    real(dp), intent(in) :: jx(nx, ny, nz), jy(nx, ny, nz), jz(nx, ny, nz), eta
    real(dp), intent(inout) :: ex(nx, ny, nz), ey(nx, ny, nz), ez(nx, ny, nz)
    logical, intent(in) :: use_dc
    integer :: i, j, k, jp, kp
    real(dp) :: q_eta
    logical :: has_eta

    has_eta = (eta > 0.0_dp)
    q_eta = 0.25_dp * eta
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny) local(i, jp, kp)
        jp = merge(1, j + 1, j == ny); kp = merge(1, k + 1, k == nz)
        do i = 1, nx - 1
          ez(i, j, k) = 0.25_dp * (-fx(i, j, k, 7) - fx(i, jp, k, 7) + fy(i, j, k, 6) + fy(i + 1, j, k, 6))
          ey(i, j, k) = 0.25_dp * (fx(i, j, k, 8) + fx(i, j, kp, 8) - fz(i, j, k, 6) - fz(i + 1, j, k, 6))
          ex(i, j, k) = 0.25_dp * (-fy(i, j, k, 8) - fy(i, j, kp, 8) + fz(i, j, k, 7) + fz(i, jp, k, 7))
        end do
        ez(nx, j, k) = 0.25_dp * (-fx(nx, j, k, 7) - fx(nx, jp, k, 7) + fy(nx, j, k, 6) + fy(1, j, k, 6))
        ey(nx, j, k) = 0.25_dp * (fx(nx, j, k, 8) + fx(nx, j, kp, 8) - fz(nx, j, k, 6) - fz(1, j, k, 6))
        ex(nx, j, k) = 0.25_dp * (-fy(nx, j, k, 8) - fy(nx, j, kp, 8) + fz(nx, j, k, 7) + fz(nx, jp, k, 7))
        if (has_eta) then
          do i = 1, nx - 1
            ex(i, j, k) = ex(i, j, k) + q_eta * (jx(i, j, k) + jx(i, jp, k) + jx(i, j, kp) + jx(i, jp, kp))
            ey(i, j, k) = ey(i, j, k) + q_eta * (jy(i, j, k) + jy(i + 1, j, k) + jy(i, j, kp) + jy(i + 1, j, kp))
            ez(i, j, k) = ez(i, j, k) + q_eta * (jz(i, j, k) + jz(i + 1, j, k) + jz(i, jp, k) + jz(i + 1, jp, k))
          end do
          ex(nx, j, k) = ex(nx, j, k) + q_eta * (jx(nx, j, k) + jx(nx, jp, k) + jx(nx, j, kp) + jx(nx, jp, kp))
          ey(nx, j, k) = ey(nx, j, k) + q_eta * (jy(nx, j, k) + jy(1, j, k) + jy(nx, j, kp) + jy(1, j, kp))
          ez(nx, j, k) = ez(nx, j, k) + q_eta * (jz(nx, j, k) + jz(1, j, k) + jz(nx, jp, k) + jz(1, jp, k))
        end if
      end do
    else
      do k = 1, nz
        kp = merge(1, k + 1, k == nz)
        do j = 1, ny
          jp = merge(1, j + 1, j == ny)
          do i = 1, nx - 1
            ez(i, j, k) = 0.25_dp * (-fx(i, j, k, 7) - fx(i, jp, k, 7) + fy(i, j, k, 6) + fy(i + 1, j, k, 6))
            ey(i, j, k) = 0.25_dp * (fx(i, j, k, 8) + fx(i, j, kp, 8) - fz(i, j, k, 6) - fz(i + 1, j, k, 6))
            ex(i, j, k) = 0.25_dp * (-fy(i, j, k, 8) - fy(i, j, kp, 8) + fz(i, j, k, 7) + fz(i, jp, k, 7))
          end do
          ez(nx, j, k) = 0.25_dp * (-fx(nx, j, k, 7) - fx(nx, jp, k, 7) + fy(nx, j, k, 6) + fy(1, j, k, 6))
          ey(nx, j, k) = 0.25_dp * (fx(nx, j, k, 8) + fx(nx, j, kp, 8) - fz(nx, j, k, 6) - fz(1, j, k, 6))
          ex(nx, j, k) = 0.25_dp * (-fy(nx, j, k, 8) - fy(nx, j, kp, 8) + fz(nx, j, k, 7) + fz(nx, jp, k, 7))
          if (has_eta) then
            do i = 1, nx - 1
              ex(i, j, k) = ex(i, j, k) + q_eta * (jx(i, j, k) + jx(i, jp, k) + jx(i, j, kp) + jx(i, jp, kp))
              ey(i, j, k) = ey(i, j, k) + q_eta * (jy(i, j, k) + jy(i + 1, j, k) + jy(i, j, kp) + jy(i + 1, j, kp))
              ez(i, j, k) = ez(i, j, k) + q_eta * (jz(i, j, k) + jz(i + 1, j, k) + jz(i, jp, k) + jz(i + 1, jp, k))
            end do
            ex(nx, j, k) = ex(nx, j, k) + q_eta * (jx(nx, j, k) + jx(nx, jp, k) + jx(nx, j, kp) + jx(nx, jp, kp))
            ey(nx, j, k) = ey(nx, j, k) + q_eta * (jy(nx, j, k) + jy(1, j, k) + jy(nx, j, kp) + jy(1, j, kp))
            ez(nx, j, k) = ez(nx, j, k) + q_eta * (jz(nx, j, k) + jz(1, j, k) + jz(nx, jp, k) + jz(1, jp, k))
          end if
        end do
      end do
    end if
  end subroutine map_emf

  pure subroutine map_face(bx_out, by_out, bz_out, bx_a, by_a, bz_a, bx_b, by_b, bz_b, &
       ex, ey, ez, nx, ny, nz, dt, dx, dy, dz, stage2, use_dc)
    integer, intent(in) :: nx, ny, nz
    real(dp), intent(inout) :: bx_out(nx, ny, nz), by_out(nx, ny, nz), bz_out(nx, ny, nz)
    real(dp), intent(in) :: bx_a(nx, ny, nz), by_a(nx, ny, nz), bz_a(nx, ny, nz)
    real(dp), intent(in) :: bx_b(nx, ny, nz), by_b(nx, ny, nz), bz_b(nx, ny, nz)
    real(dp), intent(in) :: ex(nx, ny, nz), ey(nx, ny, nz), ez(nx, ny, nz)
    real(dp), intent(in) :: dt, dx, dy, dz
    logical, intent(in) :: stage2, use_dc
    integer :: i, j, k, jm, km
    real(dp) :: inv_dx, inv_dy, inv_dz, lbx, lby, lbz

    inv_dx = 1.0_dp / dx; inv_dy = 1.0_dp / dy; inv_dz = 1.0_dp / dz
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny) local(i, jm, km, lbx, lby, lbz)
        jm = merge(ny, j - 1, j == 1); km = merge(nz, k - 1, k == 1)
        lbx = -(ez(1, j, k) - ez(1, jm, k)) * inv_dy + (ey(1, j, k) - ey(1, j, km)) * inv_dz
        lby =  (ez(1, j, k) - ez(nx, j, k)) * inv_dx - (ex(1, j, k) - ex(1, j, km)) * inv_dz
        lbz =  (ex(1, j, k) - ex(1, jm, k)) * inv_dy - (ey(1, j, k) - ey(nx, j, k)) * inv_dx
        if (stage2) then
          bx_out(1, j, k) = 0.5_dp * (bx_a(1, j, k) + bx_b(1, j, k) + dt * lbx)
          by_out(1, j, k) = 0.5_dp * (by_a(1, j, k) + by_b(1, j, k) + dt * lby)
          bz_out(1, j, k) = 0.5_dp * (bz_a(1, j, k) + bz_b(1, j, k) + dt * lbz)
          do i = 2, nx
            lbx = -(ez(i, j, k) - ez(i, jm, k)) * inv_dy + (ey(i, j, k) - ey(i, j, km)) * inv_dz
            lby =  (ez(i, j, k) - ez(i - 1, j, k)) * inv_dx - (ex(i, j, k) - ex(i, j, km)) * inv_dz
            lbz =  (ex(i, j, k) - ex(i, jm, k)) * inv_dy - (ey(i, j, k) - ey(i - 1, j, k)) * inv_dx
            bx_out(i, j, k) = 0.5_dp * (bx_a(i, j, k) + bx_b(i, j, k) + dt * lbx)
            by_out(i, j, k) = 0.5_dp * (by_a(i, j, k) + by_b(i, j, k) + dt * lby)
            bz_out(i, j, k) = 0.5_dp * (bz_a(i, j, k) + bz_b(i, j, k) + dt * lbz)
          end do
        else
          bx_out(1, j, k) = bx_a(1, j, k) + dt * lbx
          by_out(1, j, k) = by_a(1, j, k) + dt * lby
          bz_out(1, j, k) = bz_a(1, j, k) + dt * lbz
          do i = 2, nx
            lbx = -(ez(i, j, k) - ez(i, jm, k)) * inv_dy + (ey(i, j, k) - ey(i, j, km)) * inv_dz
            lby =  (ez(i, j, k) - ez(i - 1, j, k)) * inv_dx - (ex(i, j, k) - ex(i, j, km)) * inv_dz
            lbz =  (ex(i, j, k) - ex(i, jm, k)) * inv_dy - (ey(i, j, k) - ey(i - 1, j, k)) * inv_dx
            bx_out(i, j, k) = bx_a(i, j, k) + dt * lbx
            by_out(i, j, k) = by_a(i, j, k) + dt * lby
            bz_out(i, j, k) = bz_a(i, j, k) + dt * lbz
          end do
        end if
      end do
    else
      do k = 1, nz
        km = merge(nz, k - 1, k == 1)
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1)
          lbx = -(ez(1, j, k) - ez(1, jm, k)) * inv_dy + (ey(1, j, k) - ey(1, j, km)) * inv_dz
          lby =  (ez(1, j, k) - ez(nx, j, k)) * inv_dx - (ex(1, j, k) - ex(1, j, km)) * inv_dz
          lbz =  (ex(1, j, k) - ex(1, jm, k)) * inv_dy - (ey(1, j, k) - ey(nx, j, k)) * inv_dx
          if (stage2) then
            bx_out(1, j, k) = 0.5_dp * (bx_a(1, j, k) + bx_b(1, j, k) + dt * lbx)
            by_out(1, j, k) = 0.5_dp * (by_a(1, j, k) + by_b(1, j, k) + dt * lby)
            bz_out(1, j, k) = 0.5_dp * (bz_a(1, j, k) + bz_b(1, j, k) + dt * lbz)
            do i = 2, nx
              lbx = -(ez(i, j, k) - ez(i, jm, k)) * inv_dy + (ey(i, j, k) - ey(i, j, km)) * inv_dz
              lby =  (ez(i, j, k) - ez(i - 1, j, k)) * inv_dx - (ex(i, j, k) - ex(i, j, km)) * inv_dz
              lbz =  (ex(i, j, k) - ex(i, jm, k)) * inv_dy - (ey(i, j, k) - ey(i - 1, j, k)) * inv_dx
              bx_out(i, j, k) = 0.5_dp * (bx_a(i, j, k) + bx_b(i, j, k) + dt * lbx)
              by_out(i, j, k) = 0.5_dp * (by_a(i, j, k) + by_b(i, j, k) + dt * lby)
              bz_out(i, j, k) = 0.5_dp * (bz_a(i, j, k) + bz_b(i, j, k) + dt * lbz)
            end do
          else
            bx_out(1, j, k) = bx_a(1, j, k) + dt * lbx
            by_out(1, j, k) = by_a(1, j, k) + dt * lby
            bz_out(1, j, k) = bz_a(1, j, k) + dt * lbz
            do i = 2, nx
              lbx = -(ez(i, j, k) - ez(i, jm, k)) * inv_dy + (ey(i, j, k) - ey(i, j, km)) * inv_dz
              lby =  (ez(i, j, k) - ez(i - 1, j, k)) * inv_dx - (ex(i, j, k) - ex(i, j, km)) * inv_dz
              lbz =  (ex(i, j, k) - ex(i, jm, k)) * inv_dy - (ey(i, j, k) - ey(i - 1, j, k)) * inv_dx
              bx_out(i, j, k) = bx_a(i, j, k) + dt * lbx
              by_out(i, j, k) = by_a(i, j, k) + dt * lby
              bz_out(i, j, k) = bz_a(i, j, k) + dt * lbz
            end do
          end if
        end do
      end do
    end if
  end subroutine map_face

  pure subroutine map_hydro(u_a, u_b, u_out, fx, fy, fz, bxf, byf, bzf, jx, jy, jz, &
       repairs, nx, ny, nz, gam, dt, dx, dy, dz, eta, stage2, use_dc)
    integer, intent(in) :: nx, ny, nz
    real(dp), intent(in) :: u_a(8, nx, ny, nz), u_b(8, nx, ny, nz)
    real(dp), intent(inout) :: u_out(8, nx, ny, nz)
    real(dp), intent(in) :: fx(nx, ny, nz, 8), fy(nx, ny, nz, 8), fz(nx, ny, nz, 8)
    real(dp), intent(in) :: bxf(nx, ny, nz), byf(nx, ny, nz), bzf(nx, ny, nz)
    real(dp), intent(in) :: jx(nx, ny, nz), jy(nx, ny, nz), jz(nx, ny, nz)
    integer, intent(inout) :: repairs(nx, ny, nz)
    real(dp), intent(in) :: gam, dt, dx, dy, dz, eta
    logical, intent(in) :: stage2, use_dc
    integer :: i, j, k, im, jm, km, nrep
    real(dp) :: inv_dx, inv_dy, inv_dz, p_emin, divf, d1, d2, d3, d4, d5, heat
    real(dp) :: bx, by, bz, ke, me, emin

    inv_dx = 1.0_dp / dx; inv_dy = 1.0_dp / dy; inv_dz = 1.0_dp / dz
    p_emin = P_MIN / (gam - 1.0_dp)
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny) &
           local(i, im, jm, km, nrep, divf, d1, d2, d3, d4, d5, heat, bx, by, bz, ke, me, emin)
        jm = merge(ny, j - 1, j == 1); km = merge(nz, k - 1, k == 1)
        do i = 1, nx
          im = merge(nx, i - 1, i == 1)
          divf = (fx(i,j,k,1) - fx(im,j,k,1)) * inv_dx + (fy(i,j,k,1) - fy(i,jm,k,1)) * inv_dy + &
                 (fz(i,j,k,1) - fz(i,j,km,1)) * inv_dz
          d1 = merge(0.5_dp * (u_a(1,i,j,k) + u_b(1,i,j,k) - dt * divf), u_a(1,i,j,k) - dt * divf, stage2)
          divf = (fx(i,j,k,2) - fx(im,j,k,2)) * inv_dx + (fy(i,j,k,2) - fy(i,jm,k,2)) * inv_dy + &
                 (fz(i,j,k,2) - fz(i,j,km,2)) * inv_dz
          d2 = merge(0.5_dp * (u_a(2,i,j,k) + u_b(2,i,j,k) - dt * divf), u_a(2,i,j,k) - dt * divf, stage2)
          divf = (fx(i,j,k,3) - fx(im,j,k,3)) * inv_dx + (fy(i,j,k,3) - fy(i,jm,k,3)) * inv_dy + &
                 (fz(i,j,k,3) - fz(i,j,km,3)) * inv_dz
          d3 = merge(0.5_dp * (u_a(3,i,j,k) + u_b(3,i,j,k) - dt * divf), u_a(3,i,j,k) - dt * divf, stage2)
          divf = (fx(i,j,k,4) - fx(im,j,k,4)) * inv_dx + (fy(i,j,k,4) - fy(i,jm,k,4)) * inv_dy + &
                 (fz(i,j,k,4) - fz(i,j,km,4)) * inv_dz
          d4 = merge(0.5_dp * (u_a(4,i,j,k) + u_b(4,i,j,k) - dt * divf), u_a(4,i,j,k) - dt * divf, stage2)
          divf = (fx(i,j,k,5) - fx(im,j,k,5)) * inv_dx + (fy(i,j,k,5) - fy(i,jm,k,5)) * inv_dy + &
                 (fz(i,j,k,5) - fz(i,j,km,5)) * inv_dz
          d5 = merge(0.5_dp * (u_a(5,i,j,k) + u_b(5,i,j,k) - dt * divf), u_a(5,i,j,k) - dt * divf, stage2)
          if (eta > 0.0_dp) then
            heat = eta * (jx(i,j,k)*jx(i,j,k) + jy(i,j,k)*jy(i,j,k) + jz(i,j,k)*jz(i,j,k)) * dt
            d5 = d5 + merge(0.5_dp * heat, heat, stage2)
          end if
          bx = 0.5_dp * (bxf(im, j, k) + bxf(i, j, k))
          by = 0.5_dp * (byf(i, jm, k) + byf(i, j, k))
          bz = 0.5_dp * (bzf(i, j, km) + bzf(i, j, k))
          nrep = 0
          if (d1 < RHO_MIN) then
            d1 = RHO_MIN; nrep = 1
          end if
          ke = 0.5_dp * (d2 * d2 + d3 * d3 + d4 * d4) / d1
          me = 0.5_dp * (bx * bx + by * by + bz * bz)
          emin = ke + me + p_emin
          if (d5 < emin) then
            d5 = emin; nrep = nrep + 1
          end if
          u_out(1,i,j,k) = d1; u_out(2,i,j,k) = d2; u_out(3,i,j,k) = d3; u_out(4,i,j,k) = d4
          u_out(5,i,j,k) = d5; u_out(6,i,j,k) = bx; u_out(7,i,j,k) = by; u_out(8,i,j,k) = bz
          repairs(i, j, k) = nrep
        end do
      end do
    else
      do k = 1, nz
        km = merge(nz, k - 1, k == 1)
        do j = 1, ny
          jm = merge(ny, j - 1, j == 1)
          do i = 1, nx
            im = merge(nx, i - 1, i == 1)
            divf = (fx(i,j,k,1) - fx(im,j,k,1)) * inv_dx + (fy(i,j,k,1) - fy(i,jm,k,1)) * inv_dy + &
                   (fz(i,j,k,1) - fz(i,j,km,1)) * inv_dz
            d1 = merge(0.5_dp * (u_a(1,i,j,k) + u_b(1,i,j,k) - dt * divf), u_a(1,i,j,k) - dt * divf, stage2)
            divf = (fx(i,j,k,2) - fx(im,j,k,2)) * inv_dx + (fy(i,j,k,2) - fy(i,jm,k,2)) * inv_dy + &
                   (fz(i,j,k,2) - fz(i,j,km,2)) * inv_dz
            d2 = merge(0.5_dp * (u_a(2,i,j,k) + u_b(2,i,j,k) - dt * divf), u_a(2,i,j,k) - dt * divf, stage2)
            divf = (fx(i,j,k,3) - fx(im,j,k,3)) * inv_dx + (fy(i,j,k,3) - fy(i,jm,k,3)) * inv_dy + &
                   (fz(i,j,k,3) - fz(i,j,km,3)) * inv_dz
            d3 = merge(0.5_dp * (u_a(3,i,j,k) + u_b(3,i,j,k) - dt * divf), u_a(3,i,j,k) - dt * divf, stage2)
            divf = (fx(i,j,k,4) - fx(im,j,k,4)) * inv_dx + (fy(i,j,k,4) - fy(i,jm,k,4)) * inv_dy + &
                   (fz(i,j,k,4) - fz(i,j,km,4)) * inv_dz
            d4 = merge(0.5_dp * (u_a(4,i,j,k) + u_b(4,i,j,k) - dt * divf), u_a(4,i,j,k) - dt * divf, stage2)
            divf = (fx(i,j,k,5) - fx(im,j,k,5)) * inv_dx + (fy(i,j,k,5) - fy(i,jm,k,5)) * inv_dy + &
                   (fz(i,j,k,5) - fz(i,j,km,5)) * inv_dz
            d5 = merge(0.5_dp * (u_a(5,i,j,k) + u_b(5,i,j,k) - dt * divf), u_a(5,i,j,k) - dt * divf, stage2)
            if (eta > 0.0_dp) then
              heat = eta * (jx(i,j,k)*jx(i,j,k) + jy(i,j,k)*jy(i,j,k) + jz(i,j,k)*jz(i,j,k)) * dt
              d5 = d5 + merge(0.5_dp * heat, heat, stage2)
            end if
            bx = 0.5_dp * (bxf(im, j, k) + bxf(i, j, k))
            by = 0.5_dp * (byf(i, jm, k) + byf(i, j, k))
            bz = 0.5_dp * (bzf(i, j, km) + bzf(i, j, k))
            nrep = 0
            if (d1 < RHO_MIN) then
              d1 = RHO_MIN; nrep = 1
            end if
            ke = 0.5_dp * (d2 * d2 + d3 * d3 + d4 * d4) / d1
            me = 0.5_dp * (bx * bx + by * by + bz * bz)
            emin = ke + me + p_emin
            if (d5 < emin) then
              d5 = emin; nrep = nrep + 1
            end if
            u_out(1,i,j,k) = d1; u_out(2,i,j,k) = d2; u_out(3,i,j,k) = d3; u_out(4,i,j,k) = d4
            u_out(5,i,j,k) = d5; u_out(6,i,j,k) = bx; u_out(7,i,j,k) = by; u_out(8,i,j,k) = bz
            repairs(i, j, k) = nrep
          end do
        end do
      end do
    end if
  end subroutine map_hydro

  pure subroutine add_repairs(sim)
    type(mhd3d_t), intent(inout) :: sim
    integer :: i, j, k, nsum
    nsum = 0
    do k = 1, sim%nz
      do j = 1, sim%ny
        do i = 1, sim%nx
          nsum = nsum + sim%repairs(i, j, k)
        end do
      end do
    end do
    sim%floor_repairs = sim%floor_repairs + nsum
  end subroutine add_repairs

  pure subroutine apply_stage(sim, dt, use_dc, stage2)
    type(mhd3d_t), intent(inout) :: sim
    real(dp), intent(in) :: dt
    logical, intent(in) :: use_dc, stage2
    integer :: nx, ny, nz
    real(dp) :: gam, eta, dx, dy, dz
    nx = sim%nx
    ny = sim%ny
    nz = sim%nz
    gam = sim%gamma
    eta = sim%eta
    dx = sim%dx
    dy = sim%dy
    dz = sim%dz
    if (stage2) then
      call map_prim(sim%u1, sim%bxf1, sim%byf1, sim%bzf1, sim%prim, nx, ny, nz, gam, use_dc)
      call map_flux(sim%prim, sim%bxf1, sim%byf1, sim%bzf1, sim%fx, sim%fy, sim%fz, &
           nx, ny, nz, gam, sim%lim_theta, use_dc)
    else
      call map_prim(sim%u0, sim%bxf0, sim%byf0, sim%bzf0, sim%prim, nx, ny, nz, gam, use_dc)
      call map_flux(sim%prim, sim%bxf0, sim%byf0, sim%bzf0, sim%fx, sim%fy, sim%fz, &
           nx, ny, nz, gam, sim%lim_theta, use_dc)
    end if
    if (eta > 0.0_dp) then
      call map_current(sim%prim, sim%jx, sim%jy, sim%jz, nx, ny, nz, dx, dy, dz, use_dc)
    end if
    call map_emf(sim%fx, sim%fy, sim%fz, sim%jx, sim%jy, sim%jz, sim%ex, sim%ey, sim%ez, &
         nx, ny, nz, eta, use_dc)
    if (stage2) then
      call map_face(sim%bxf, sim%byf, sim%bzf, sim%bxf0, sim%byf0, sim%bzf0, sim%bxf1, sim%byf1, sim%bzf1, &
           sim%ex, sim%ey, sim%ez, nx, ny, nz, dt, dx, dy, dz, .true., use_dc)
      call map_hydro(sim%u0, sim%u1, sim%u, sim%fx, sim%fy, sim%fz, sim%bxf, sim%byf, sim%bzf, &
           sim%jx, sim%jy, sim%jz, sim%repairs, nx, ny, nz, gam, dt, dx, dy, dz, eta, .true., use_dc)
    else
      call map_face(sim%bxf1, sim%byf1, sim%bzf1, sim%bxf0, sim%byf0, sim%bzf0, &
           sim%bxf0, sim%byf0, sim%bzf0, sim%ex, sim%ey, sim%ez, nx, ny, nz, dt, dx, dy, dz, .false., use_dc)
      call map_hydro(sim%u0, sim%u0, sim%u1, sim%fx, sim%fy, sim%fz, sim%bxf1, sim%byf1, sim%bzf1, &
           sim%jx, sim%jy, sim%jz, sim%repairs, nx, ny, nz, gam, dt, dx, dy, dz, eta, .false., use_dc)
    end if
    call add_repairs(sim)
  end subroutine apply_stage

  subroutine mhd3d_step(sim, dt, use_dc)
    type(mhd3d_t), intent(inout) :: sim
    real(dp), intent(in) :: dt
    logical, intent(in) :: use_dc
    if (.not. grid_ready(sim)) return
    if (.not. ieee_is_finite(dt)) return
    if (dt <= 0.0_dp) return
    sim%u0 = sim%u
    sim%bxf0 = sim%bxf
    sim%byf0 = sim%byf
    sim%bzf0 = sim%bzf
    call apply_stage(sim, dt, use_dc, .false.)
    call apply_stage(sim, dt, use_dc, .true.)
    sim%sim_time = sim%sim_time + dt
    sim%step_count = sim%step_count + 1
  end subroutine mhd3d_step

  pure function mhd3d_suggest_dt(sim, cfl) result(dt)
    type(mhd3d_t), intent(in) :: sim
    real(dp), intent(in) :: cfl
    real(dp) :: dt
    integer :: i, j, k, im, jm, km
    real(dp) :: rho, vx, vy, vz, p, bx, by, bz, ke, me, a2, b2, spd, smax
    dt = 0.0_dp
    if (.not. grid_ready(sim)) return
    if (.not. ieee_is_finite(cfl) .or. cfl <= 0.0_dp) return
    smax = 0.0_dp
    do k = 1, sim%nz
      do j = 1, sim%ny
        jm = merge(sim%ny, j - 1, j == 1)
        do i = 1, sim%nx
          im = merge(sim%nx, i - 1, i == 1)
          km = merge(sim%nz, k - 1, k == 1)
          bx = 0.5_dp * (sim%bxf(im, j, k) + sim%bxf(i, j, k))
          by = 0.5_dp * (sim%byf(i, jm, k) + sim%byf(i, j, k))
          bz = 0.5_dp * (sim%bzf(i, j, km) + sim%bzf(i, j, k))
          rho = sim%u(1, i, j, k)
          if (rho < RHO_MIN) rho = RHO_MIN
          vx = sim%u(2, i, j, k) / rho
          vy = sim%u(3, i, j, k) / rho
          vz = sim%u(4, i, j, k) / rho
          ke = 0.5_dp * rho * (vx * vx + vy * vy + vz * vz)
          me = 0.5_dp * (bx * bx + by * by + bz * bz)
          p = (sim%gamma - 1.0_dp) * (sim%u(5, i, j, k) - ke - me)
          if (p < P_MIN) p = P_MIN
          a2 = sim%gamma * p / rho
          b2 = (bx * bx + by * by + bz * bz) / rho
          spd = sqrt(vx * vx + vy * vy + vz * vz) + sqrt(a2 + b2)
          if (spd > smax) smax = spd
        end do
      end do
    end do
    dt = cfl * min(sim%dx, sim%dy, sim%dz) / max(smax, 1.0e-8_dp)
  end function mhd3d_suggest_dt

  pure subroutine cell_face_b(bxf, byf, bzf, nx, ny, nz, i, j, k, bx, by, bz)
    real(dp), intent(in) :: bxf(:, :, :), byf(:, :, :), bzf(:, :, :)
    integer, intent(in) :: nx, ny, nz, i, j, k
    real(dp), intent(out) :: bx, by, bz
    integer :: im, jm, km
    im = merge(nx, i - 1, i == 1)
    jm = merge(ny, j - 1, j == 1)
    km = merge(nz, k - 1, k == 1)
    bx = 0.5_dp * (bxf(im, j, k) + bxf(i, j, k))
    by = 0.5_dp * (byf(i, jm, k) + byf(i, j, k))
    bz = 0.5_dp * (bzf(i, j, km) + bzf(i, j, k))
  end subroutine cell_face_b

  pure subroutine mhd3d_diagnostics(sim, dg)
    type(mhd3d_t), intent(in) :: sim
    type(mhd3d_diag_t), intent(out) :: dg
    integer :: i, j, k, im, ip, jm, jp, km, kp
    real(dp) :: vol, rho, vx, vy, vz, p, bx, by, bz, ke, me, bmag
    real(dp) :: jxv, jyv, jzv, jab, divb, dmax, bmax, spd
    real(dp) :: bx_p, by_p, bz_p, bx_m, by_m, bz_m
    dg%mass = 0.0_dp
    dg%kinetic = 0.0_dp
    dg%magnetic = 0.0_dp
    dg%total_energy = 0.0_dp
    dg%min_rho = 0.0_dp
    dg%min_p = 0.0_dp
    dg%max_speed = 0.0_dp
    dg%max_abs_j = 0.0_dp
    dg%max_div_b_rel = 0.0_dp
    dg%floor_repairs = 0
    if (.not. grid_ready(sim)) return
    vol = sim%dx * sim%dy * sim%dz
    dmax = 0.0_dp
    bmax = 0.0_dp
    dg%min_rho = huge(1.0_dp)
    dg%min_p = huge(1.0_dp)
    do k = 1, sim%nz
      km = merge(sim%nz, k - 1, k == 1)
      kp = merge(1, k + 1, k == sim%nz)
      do j = 1, sim%ny
        jm = merge(sim%ny, j - 1, j == 1)
        jp = merge(1, j + 1, j == sim%ny)
        do i = 1, sim%nx
          im = merge(sim%nx, i - 1, i == 1)
          ip = merge(1, i + 1, i == sim%nx)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, i, j, k, bx, by, bz)
          rho = sim%u(1, i, j, k)
          if (rho < dg%min_rho) dg%min_rho = rho
          if (rho < RHO_MIN) rho = RHO_MIN
          vx = sim%u(2, i, j, k) / rho
          vy = sim%u(3, i, j, k) / rho
          vz = sim%u(4, i, j, k) / rho
          ke = 0.5_dp * rho * (vx * vx + vy * vy + vz * vz)
          me = 0.5_dp * (bx * bx + by * by + bz * bz)
          p = (sim%gamma - 1.0_dp) * (sim%u(5, i, j, k) - ke - me)
          if (p < P_MIN) p = P_MIN
          if (p < dg%min_p) dg%min_p = p
          spd = sqrt(vx * vx + vy * vy + vz * vz)
          if (spd > dg%max_speed) dg%max_speed = spd
          bmag = sqrt(bx * bx + by * by + bz * bz)
          if (bmag > bmax) bmax = bmag
          dg%mass = dg%mass + sim%u(1, i, j, k) * vol
          dg%kinetic = dg%kinetic + ke * vol
          dg%magnetic = dg%magnetic + me * vol
          dg%total_energy = dg%total_energy + sim%u(5, i, j, k) * vol
          divb = (sim%bxf(i, j, k) - sim%bxf(im, j, k)) / sim%dx &
               + (sim%byf(i, j, k) - sim%byf(i, jm, k)) / sim%dy &
               + (sim%bzf(i, j, k) - sim%bzf(i, j, km)) / sim%dz
          if (abs(divb) > dmax) dmax = abs(divb)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, ip, j, k, bx_p, by_p, bz_p)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, im, j, k, bx_m, by_m, bz_m)
          jyv = (bz_p - bz_m) / (2.0_dp * sim%dx)
          jzv = (by_p - by_m) / (2.0_dp * sim%dx)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, i, jp, k, bx_p, by_p, bz_p)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, i, jm, k, bx_m, by_m, bz_m)
          jxv = (bz_p - bz_m) / (2.0_dp * sim%dy)
          jzv = jzv - (bx_p - bx_m) / (2.0_dp * sim%dy)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, i, j, kp, bx_p, by_p, bz_p)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, i, j, km, bx_m, by_m, bz_m)
          jxv = jxv - (by_p - by_m) / (2.0_dp * sim%dz)
          jyv = jyv + (bx_p - bx_m) / (2.0_dp * sim%dz)
          jab = sqrt(jxv * jxv + jyv * jyv + jzv * jzv)
          if (jab > dg%max_abs_j) dg%max_abs_j = jab
        end do
      end do
    end do
    dg%max_div_b_rel = dmax * min(sim%dx, sim%dy, sim%dz) / max(1.0e-12_dp, bmax)
    dg%floor_repairs = sim%floor_repairs
  end subroutine mhd3d_diagnostics

  !> Column integral of |B| (or |J| if which_j) onto a green phosphor image.
  !> rgb(1) = 0, rgb(2) = value, rgb(3) = value/5, value in 0..255.
  pure subroutine mhd3d_render(sim, rgb, which_j)
    type(mhd3d_t), intent(in) :: sim
    integer, intent(out) :: rgb(:, :, :)
    logical, intent(in), optional :: which_j
    real(dp) :: col(sim%nx, sim%ny)
    integer :: i, j, k, im, ip, jm, jp, km, kp, gval
    real(dp) :: acc, bx, by, bz, jab, vmax
    real(dp) :: bx_p, by_p, bz_p, bx_m, by_m, bz_m, jxv, jyv, jzv
    logical :: use_j
    rgb = 0
    if (.not. grid_ready(sim)) return
    if (sim%nx < 1 .or. sim%ny < 1) return
    if (size(rgb, 1) < 3 .or. size(rgb, 2) /= sim%nx .or. size(rgb, 3) /= sim%ny) return
    use_j = .false.
    if (present(which_j)) use_j = which_j
    do j = 1, sim%ny
      do i = 1, sim%nx
        acc = 0.0_dp
        do k = 1, sim%nz
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, i, j, k, bx, by, bz)
          if (use_j) then
            im = merge(sim%nx, i - 1, i == 1)
            ip = merge(1, i + 1, i == sim%nx)
            jm = merge(sim%ny, j - 1, j == 1)
            jp = merge(1, j + 1, j == sim%ny)
            km = merge(sim%nz, k - 1, k == 1)
            kp = merge(1, k + 1, k == sim%nz)
            call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, ip, j, k, bx_p, by_p, bz_p)
            call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, im, j, k, bx_m, by_m, bz_m)
            jyv = (bz_p - bz_m) / (2.0_dp * sim%dx)
            jzv = (by_p - by_m) / (2.0_dp * sim%dx)
            call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, i, jp, k, bx_p, by_p, bz_p)
            call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, i, jm, k, bx_m, by_m, bz_m)
            jxv = (bz_p - bz_m) / (2.0_dp * sim%dy)
            jzv = jzv - (bx_p - bx_m) / (2.0_dp * sim%dy)
            call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, i, j, kp, bx_p, by_p, bz_p)
            call cell_face_b(sim%bxf, sim%byf, sim%bzf, sim%nx, sim%ny, sim%nz, i, j, km, bx_m, by_m, bz_m)
            jxv = jxv - (by_p - by_m) / (2.0_dp * sim%dz)
            jyv = jyv + (bx_p - bx_m) / (2.0_dp * sim%dz)
            jab = sqrt(jxv * jxv + jyv * jyv + jzv * jzv)
            acc = acc + jab
          else
            acc = acc + sqrt(bx * bx + by * by + bz * bz)
          end if
        end do
        col(i, j) = acc
      end do
    end do
    vmax = 0.0_dp
    do j = 1, sim%ny
      do i = 1, sim%nx
        if (col(i, j) > vmax) vmax = col(i, j)
      end do
    end do
    do j = 1, sim%ny
      do i = 1, sim%nx
        if (vmax > 0.0_dp) then
          gval = nint(255.0_dp * col(i, j) / vmax)
        else
          gval = 0
        end if
        if (gval < 0) gval = 0
        if (gval > 255) gval = 255
        rgb(1, i, j) = 0
        rgb(2, i, j) = gval
        rgb(3, i, j) = gval / 5
      end do
    end do
  end subroutine mhd3d_render

  !> 3D Beer-Lambert volumetric raymarcher of magnetic compression |B| (sapphire-cyan)
  !> and incandescent current density |J| (amber-gold-white) with optional octant cutaway.
  subroutine mhd3d_render_rgb(sim, rgb, w, h, yaw_deg, pitch_deg, zoom_in, cutaway_in)
    type(mhd3d_t), intent(in) :: sim
    integer, intent(in) :: w, h
    integer, intent(out) :: rgb(3, w, h)
    real(dp), intent(in), optional :: yaw_deg, pitch_deg, zoom_in
    logical, intent(in), optional :: cutaway_in

    real(dp), allocatable :: vol_b(:, :, :), vol_j(:, :, :)
    integer :: nx, ny, nz, i, j, k, im, ip, jm, jp, km, kp, px, py, s, nstep
    real(dp) :: yaw, pitch, zoom, cy, sy, cp, sp_a, asp, fov, bmin, bmax, bspan, jmax
    real(dp) :: bx, by, bz, bx_p, by_p, bz_p, bx_m, by_m, bz_m, jxv, jyv, jzv
    real(dp) :: cam(3), fwd(3), rgt(3), upv(3), rd(3), rlen, u_ndc, v_ndc
    real(dp) :: tmin, tmax, t0, t1, inv_d, t_cur, dt_s, p_x, p_y, p_z, jitter
    real(dp) :: fx, fy, fz, vb, vj, tr, acc_r, acc_g, acc_b, alpha, em_r, em_g, em_b
    real(dp) :: bg_r, bg_g, bg_b, edge_v, d_e, d_cut, cut_boost, shade, v_lit, g_t
    real(dp) :: lp_x, lp_y, lp_z, p_e(3), b_hi
    real(dp) :: gx_n, gy_n, gz_n, gmag, nx_v, ny_v, nz_v, ndotl, ndoth, fres, spec, surf_w
    real(dp) :: ldir(3), hdir(3), hlen
    integer :: ix, iy, iz, ix1, iy1, iz1, n_near, ixm, ixp, iym, iyp, izm, izp
    logical :: cutaway, in_cut, prev_cut

    rgb = 0
    if (.not. grid_ready(sim) .or. w < 2 .or. h < 2) return
    nx = sim%nx; ny = sim%ny; nz = sim%nz

    yaw = 36.0_dp * PI_DP / 180.0_dp
    if (present(yaw_deg)) yaw = yaw_deg * PI_DP / 180.0_dp
    pitch = 24.0_dp * PI_DP / 180.0_dp
    if (present(pitch_deg)) pitch = pitch_deg * PI_DP / 180.0_dp
    zoom = 1.98_dp
    if (present(zoom_in)) zoom = max(1.15_dp, min(4.0_dp, zoom_in))
    cutaway = .true.
    if (present(cutaway_in)) cutaway = cutaway_in

    allocate(vol_b(nx, ny, nz), vol_j(nx, ny, nz))
    bmin = huge(1.0_dp); bmax = 1.0e-12_dp; jmax = 1.0e-12_dp
    do k = 1, nz
      km = merge(nz, k - 1, k == 1); kp = merge(1, k + 1, k == nz)
      do j = 1, ny
        jm = merge(ny, j - 1, j == 1); jp = merge(1, j + 1, j == ny)
        do i = 1, nx
          im = merge(nx, i - 1, i == 1); ip = merge(1, i + 1, i == nx)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, nx, ny, nz, i, j, k, bx, by, bz)
          vol_b(i, j, k) = sqrt(bx * bx + by * by + bz * bz)
          if (vol_b(i, j, k) < bmin) bmin = vol_b(i, j, k)
          if (vol_b(i, j, k) > bmax) bmax = vol_b(i, j, k)

          call cell_face_b(sim%bxf, sim%byf, sim%bzf, nx, ny, nz, ip, j, k, bx_p, by_p, bz_p)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, nx, ny, nz, im, j, k, bx_m, by_m, bz_m)
          jyv = (bz_p - bz_m) / (2.0_dp * sim%dx)
          jzv = (by_p - by_m) / (2.0_dp * sim%dx)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, nx, ny, nz, i, jp, k, bx_p, by_p, bz_p)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, nx, ny, nz, i, jm, k, bx_m, by_m, bz_m)
          jxv = (bz_p - bz_m) / (2.0_dp * sim%dy)
          jzv = jzv - (bx_p - bx_m) / (2.0_dp * sim%dy)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, nx, ny, nz, i, j, kp, bx_p, by_p, bz_p)
          call cell_face_b(sim%bxf, sim%byf, sim%bzf, nx, ny, nz, i, j, km, bx_m, by_m, bz_m)
          jxv = jxv - (by_p - by_m) / (2.0_dp * sim%dz)
          jyv = jyv + (bx_p - bx_m) / (2.0_dp * sim%dz)
          vol_j(i, j, k) = sqrt(jxv * jxv + jyv * jyv + jzv * jzv)
          if (vol_j(i, j, k) > jmax) jmax = vol_j(i, j, k)
        end do
      end do
    end do
    ! Normalize |B| relative to ambient corner level so uniform guide fields stay transparent.
    b_hi = 0.25_dp * (vol_b(1, 1, 1) + vol_b(nx, 1, 1) + vol_b(1, ny, 1) + vol_b(1, 1, nz))
    bspan = max(1.0e-12_dp, bmax - min(bmin, b_hi))
    vol_b = max(0.0_dp, min(1.0_dp, abs(vol_b - b_hi) / bspan))
    vol_j = max(0.0_dp, min(1.0_dp, vol_j / jmax))

    cy = cos(yaw); sy = sin(yaw)
    cp = cos(pitch); sp_a = sin(pitch)
    cam = [zoom * cp * cy, zoom * cp * sy, zoom * sp_a]
    fwd = -cam / sqrt(sum(cam * cam))
    rgt = [-sy, cy, 0.0_dp]
    upv = [fwd(2) * rgt(3) - fwd(3) * rgt(2), &
           fwd(3) * rgt(1) - fwd(1) * rgt(3), &
           fwd(1) * rgt(2) - fwd(2) * rgt(1)]
    asp = real(w, dp) / real(h, dp)
    fov = 0.52_dp
    nstep = 88
    ldir = [0.5145_dp, 0.4116_dp, 0.7524_dp]

    do concurrent (py = 1:h) &
         local(px, g_t, v_ndc, bg_r, bg_g, bg_b, u_ndc, rd, rlen, tmin, tmax, s, inv_d, t0, t1, d_e, &
               acc_r, acc_g, acc_b, tr, edge_v, p_e, n_near, dt_s, jitter, prev_cut, t_cur, p_x, p_y, p_z, &
               in_cut, d_cut, fx, fy, fz, ix, iy, iz, ix1, iy1, iz1, ixm, ixp, iym, iyp, izm, izp, &
               vb, vj, lp_x, lp_y, lp_z, v_lit, gx_n, gy_n, gz_n, gmag, nx_v, ny_v, nz_v, &
               hdir, hlen, ndotl, ndoth, fres, spec, surf_w, shade, cut_boost, alpha, em_r, em_g, em_b)
      g_t = 1.0_dp - real(py - 1, dp) / real(max(1, h - 1), dp)
      v_ndc = (1.0_dp - 2.0_dp * (real(py, dp) - 0.5_dp) / real(h, dp)) * fov
      ! Deep obsidian cosmic backdrop matching Swirltran dark studio theme.
      bg_r = 0.014_dp + 0.012_dp * g_t
      bg_g = 0.022_dp + 0.018_dp * g_t
      bg_b = 0.044_dp + 0.032_dp * g_t
      do px = 1, w
        u_ndc = (2.0_dp * (real(px, dp) - 0.5_dp) / real(w, dp) - 1.0_dp) * asp * fov
        rd = fwd + u_ndc * rgt + v_ndc * upv
        rlen = sqrt(max(1.0e-12_dp, sum(rd * rd)))
        rd = rd / rlen

        ! Fast bounding-sphere reject (r^2 = 0.78 > 0.75 covers [-0.5, 0.5]^3) skips ~55% of sky rays.
        d_e = cam(1) * rd(1) + cam(2) * rd(2) + cam(3) * rd(3)
        if (d_e * d_e < sum(cam * cam) - 0.78_dp) then
          rgb(1, px, py) = max(0, min(255, nint(255.0_dp * bg_r / (0.85_dp + 0.75_dp * bg_r))))
          rgb(2, px, py) = max(0, min(255, nint(255.0_dp * bg_g / (0.85_dp + 0.75_dp * bg_g))))
          rgb(3, px, py) = max(0, min(255, nint(255.0_dp * bg_b / (0.85_dp + 0.75_dp * bg_b))))
          cycle
        end if

        ! Slab ray-box intersection against [-0.5, 0.5]^3.
        tmin = 0.0_dp; tmax = 1.0e6_dp
        do s = 1, 3
          if (abs(rd(s)) < 1.0e-9_dp) then
            if (cam(s) < -0.5_dp .or. cam(s) > 0.5_dp) tmax = -1.0_dp
          else
            inv_d = 1.0_dp / rd(s)
            t0 = (-0.5_dp - cam(s)) * inv_d
            t1 = ( 0.5_dp - cam(s)) * inv_d
            if (t0 > t1) then
              d_e = t0; t0 = t1; t1 = d_e
            end if
            if (t0 > tmin) tmin = t0
            if (t1 < tmax) tmax = t1
          end if
        end do

        acc_r = 0.0_dp; acc_g = 0.0_dp; acc_b = 0.0_dp; tr = 1.0_dp
        edge_v = 0.0_dp
        if (tmax > tmin + 1.0e-5_dp) then
          ! Crisp thin wireframe edges evaluated cleanly at front and back box hits.
          p_e = cam + tmin * rd + 0.5_dp
          n_near = merge(1, 0, min(p_e(1), 1.0_dp - p_e(1)) < 0.0055_dp) + &
                   merge(1, 0, min(p_e(2), 1.0_dp - p_e(2)) < 0.0055_dp) + &
                   merge(1, 0, min(p_e(3), 1.0_dp - p_e(3)) < 0.0055_dp)
          if (n_near >= 2) edge_v = 0.45_dp
          p_e = cam + tmax * rd + 0.5_dp
          n_near = merge(1, 0, min(p_e(1), 1.0_dp - p_e(1)) < 0.0055_dp) + &
                   merge(1, 0, min(p_e(2), 1.0_dp - p_e(2)) < 0.0055_dp) + &
                   merge(1, 0, min(p_e(3), 1.0_dp - p_e(3)) < 0.0055_dp)
          if (n_near >= 2) edge_v = max(edge_v, 0.22_dp)

          dt_s = (tmax - tmin) / real(nstep, dp)
          jitter = 0.5_dp
          prev_cut = .false.
          do s = 0, nstep - 1
            if (tr < 0.02_dp) exit
            t_cur = tmin + (real(s, dp) + jitter) * dt_s
            p_x = cam(1) + t_cur * rd(1) + 0.5_dp
            p_y = cam(2) + t_cur * rd(2) + 0.5_dp
            p_z = cam(3) + t_cur * rd(3) + 0.5_dp
            in_cut = (cutaway .and. p_x > 0.50_dp .and. p_y > 0.50_dp .and. p_z > 0.50_dp)
            if (in_cut) then
              prev_cut = .true.
              cycle
            end if
            d_cut = merge(1.0_dp, 0.0_dp, prev_cut)
            prev_cut = .false.

            fx = max(0.0_dp, min(real(nx - 1, dp), p_x * real(nx - 1, dp)))
            fy = max(0.0_dp, min(real(ny - 1, dp), p_y * real(ny - 1, dp)))
            fz = max(0.0_dp, min(real(nz - 1, dp), p_z * real(nz - 1, dp)))
            ix = min(nx - 1, int(fx) + 1); ix1 = ix + 1; fx = fx - real(ix - 1, dp)
            iy = min(ny - 1, int(fy) + 1); iy1 = iy + 1; fy = fy - real(iy - 1, dp)
            iz = min(nz - 1, int(fz) + 1); iz1 = iz + 1; fz = fz - real(iz - 1, dp)

            vb = (1.0_dp - fx) * ((1.0_dp - fy) * ((1.0_dp - fz) * vol_b(ix, iy, iz) + fz * vol_b(ix, iy, iz1)) + &
                                  fy * ((1.0_dp - fz) * vol_b(ix, iy1, iz) + fz * vol_b(ix, iy1, iz1))) + &
                 fx * ((1.0_dp - fy) * ((1.0_dp - fz) * vol_b(ix1, iy, iz) + fz * vol_b(ix1, iy, iz1)) + &
                       fy * ((1.0_dp - fz) * vol_b(ix1, iy1, iz) + fz * vol_b(ix1, iy1, iz1)))
            vj = (1.0_dp - fx) * ((1.0_dp - fy) * ((1.0_dp - fz) * vol_j(ix, iy, iz) + fz * vol_j(ix, iy, iz1)) + &
                                  fy * ((1.0_dp - fz) * vol_j(ix, iy1, iz) + fz * vol_j(ix, iy1, iz1))) + &
                 fx * ((1.0_dp - fy) * ((1.0_dp - fz) * vol_j(ix1, iy, iz) + fz * vol_j(ix1, iy, iz1)) + &
                       fy * ((1.0_dp - fz) * vol_j(ix1, iy1, iz) + fz * vol_j(ix1, iy1, iz1)))

            if (vb < 0.06_dp .and. vj < 0.08_dp .and. d_cut < 0.5_dp) cycle

            ! Single-tap directional self-shadowing + 3D gradient-normal Blinn-Phong & Fresnel rim.
            lp_x = max(0.0_dp, min(1.0_dp, p_x + 0.07_dp))
            lp_y = max(0.0_dp, min(1.0_dp, p_y + 0.05_dp))
            lp_z = max(0.0_dp, min(1.0_dp, p_z + 0.10_dp))
            v_lit = vol_b(min(nx, max(1, nint(lp_x * real(nx - 1, dp)) + 1)), &
                          min(ny, max(1, nint(lp_y * real(ny - 1, dp)) + 1)), &
                          min(nz, max(1, nint(lp_z * real(nz - 1, dp)) + 1)))
            shade = 0.46_dp + 0.68_dp * exp(-2.0_dp * v_lit)
            spec = 0.0_dp; fres = 0.0_dp
            if (vb >= 0.09_dp .or. vj >= 0.12_dp) then
              ixm = max(1, ix - 1); ixp = min(nx, ix + 1)
              iym = max(1, iy - 1); iyp = min(ny, iy + 1)
              izm = max(1, iz - 1); izp = min(nz, iz + 1)
              gx_n = (0.65_dp * vol_b(ixp, iy, iz) + 0.85_dp * vol_j(ixp, iy, iz)) - &
                     (0.65_dp * vol_b(ixm, iy, iz) + 0.85_dp * vol_j(ixm, iy, iz))
              gy_n = (0.65_dp * vol_b(ix, iyp, iz) + 0.85_dp * vol_j(ix, iyp, iz)) - &
                     (0.65_dp * vol_b(ix, iym, iz) + 0.85_dp * vol_j(ix, iym, iz))
              gz_n = (0.65_dp * vol_b(ix, iy, izp) + 0.85_dp * vol_j(ix, iy, izp)) - &
                     (0.65_dp * vol_b(ix, iy, izm) + 0.85_dp * vol_j(ix, iy, izm))
              gmag = sqrt(gx_n * gx_n + gy_n * gy_n + gz_n * gz_n)
              if (gmag > 0.025_dp) then
                nx_v = -gx_n / gmag; ny_v = -gy_n / gmag; nz_v = -gz_n / gmag
                surf_w = min(1.0_dp, (gmag - 0.025_dp) / 0.22_dp)
                ndotl = max(0.0_dp, nx_v * ldir(1) + ny_v * ldir(2) + nz_v * ldir(3))
                shade = shade * (1.0_dp - 0.34_dp * surf_w + 0.62_dp * surf_w * ndotl)
                hdir = ldir - rd
                hlen = sqrt(max(1.0e-12_dp, sum(hdir * hdir)))
                ndoth = max(0.0_dp, (nx_v * hdir(1) + ny_v * hdir(2) + nz_v * hdir(3)) / hlen)
                spec = surf_w * 0.42_dp * (ndoth ** 24)
                fres = surf_w * 0.36_dp * ((1.0_dp - min(1.0_dp, abs(nx_v * rd(1) + ny_v * rd(2) + nz_v * rd(3)))) ** 3)
              end if
            end if

            ! Cutaway cross-section face reveals crisp interior magnetic & current structure.
            cut_boost = d_cut * (0.45_dp * vb + 0.85_dp * vj)
            alpha = 1.0_dp - exp(-(4.2_dp * vb * vb + 10.5_dp * vj * vj * vj) * dt_s - 0.55_dp * cut_boost)
            ! Saturated cobalt-cyan magnetic envelope + molten solar-amber/white current sheets.
            em_r = (0.04_dp * vb + 1.95_dp * vj * vj + 0.60_dp * vj * vj * vj) * shade + &
                   0.70_dp * d_cut * vj + spec * 0.95_dp + fres * 0.16_dp
            em_g = (0.56_dp * vb + 0.92_dp * vj * vj + 0.45_dp * vj * vj * vj) * shade + &
                   0.45_dp * d_cut * (vb + vj) + spec * 0.92_dp + fres * 0.58_dp
            em_b = (1.35_dp * vb + 0.12_dp * vj * vj + 0.35_dp * vj * vj * vj) * shade + &
                   0.65_dp * d_cut * vb + spec * 1.00_dp + fres * 0.98_dp
            acc_r = acc_r + tr * alpha * em_r
            acc_g = acc_g + tr * alpha * em_g
            acc_b = acc_b + tr * alpha * em_b
            tr = tr * (1.0_dp - alpha)
          end do
        end if

        acc_r = acc_r + tr * (bg_r + edge_v * 0.22_dp)
        acc_g = acc_g + tr * (bg_g + edge_v * 0.48_dp)
        acc_b = acc_b + tr * (bg_b + edge_v * 0.78_dp)
        ! Smooth filmic highlight compression preserving deep blacks.
        acc_r = acc_r / (0.85_dp + 0.75_dp * acc_r)
        acc_g = acc_g / (0.85_dp + 0.75_dp * acc_g)
        acc_b = acc_b / (0.85_dp + 0.75_dp * acc_b)
        rgb(1, px, py) = max(0, min(255, nint(255.0_dp * max(0.0_dp, min(1.0_dp, acc_r)))))
        rgb(2, px, py) = max(0, min(255, nint(255.0_dp * max(0.0_dp, min(1.0_dp, acc_g)))))
        rgb(3, px, py) = max(0, min(255, nint(255.0_dp * max(0.0_dp, min(1.0_dp, acc_b)))))
      end do
    end do
    deallocate(vol_b, vol_j)
  end subroutine mhd3d_render_rgb

end module swirltran_mhd3d
