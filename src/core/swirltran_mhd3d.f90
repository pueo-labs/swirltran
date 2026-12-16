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
  public :: mhd3d_step, mhd3d_suggest_dt, mhd3d_diagnostics, mhd3d_alfven_exact, mhd3d_render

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
    if (ast == 0) allocate(sim%fx(8, nx, ny, nz), sim%fy(8, nx, ny, nz), sim%fz(8, nx, ny, nz), stat=ast)
    if (ast == 0) allocate(sim%ex(nx, ny, nz), sim%ey(nx, ny, nz), sim%ez(nx, ny, nz), stat=ast)
    if (ast == 0) allocate(sim%prim(8, nx, ny, nz), stat=ast)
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

  !> Fast magnetosonic speed. Same formula as hlle_mhd_flux_sp, in real64.
  !> The 1e-8 floor matches the positivity floor (the sp bench used 1e-5).
  pure function mhd3d_cf(rho, p, bn, bt, b3, gam) result(cf)
    real(dp), intent(in) :: rho, p, bn, bt, b3, gam
    real(dp) :: cf
    real(dp) :: inv_r, a2, b2, bn2, disc
    inv_r = 1.0_dp / max(RHO_MIN, rho)
    a2 = gam * max(P_MIN, p) * inv_r
    b2 = (bn * bn + bt * bt + b3 * b3) * inv_r
    bn2 = (bn * bn) * inv_r
    disc = max(0.0_dp, (a2 + b2) * (a2 + b2) - 4.0_dp * a2 * bn2)
    cf = sqrt(max(1.0e-10_dp, 0.5_dp * (a2 + b2 + sqrt(disc))))
  end function mhd3d_cf

  !> HLLE 1D MHD flux. f6 (normal B) is identically 0; CT evolves the normal field.
  pure subroutine hlle_mhd_flux_dp(rL, vnL, vtL, v3L, pL, bnL, btL, b3L, &
       rR, vnR, vtR, v3R, pR, bnR, btR, b3R, gam, f1, f2, f3, f4, f5, f6, f7, f8)
    real(dp), intent(in) :: rL, vnL, vtL, v3L, pL, bnL, btL, b3L
    real(dp), intent(in) :: rR, vnR, vtR, v3R, pR, bnR, btR, b3R, gam
    real(dp), intent(out) :: f1, f2, f3, f4, f5, f6, f7, f8
    real(dp) :: inv_gm1, cfL, cfR, sL, sR, inv_ds, bn
    real(dp) :: b2L, ptL, eL, vdbL, b2R, ptR, eR, vdbR
    real(dp) :: fl1, fl2, fl3, fl4, fl5, fl7, fl8
    real(dp) :: fr1, fr2, fr3, fr4, fr5, fr7, fr8

    inv_gm1 = 1.0_dp / (gam - 1.0_dp)
    bn = 0.5_dp * (bnL + bnR)
    cfL = mhd3d_cf(rL, pL, bn, btL, b3L, gam)
    cfR = mhd3d_cf(rR, pR, bn, btR, b3R, gam)
    sL = min(vnL - cfL, vnR - cfR)
    sR = max(vnL + cfL, vnR + cfR)

    b2L = bn * bn + btL * btL + b3L * b3L
    ptL = pL + 0.5_dp * b2L
    eL = pL * inv_gm1 + 0.5_dp * rL * (vnL * vnL + vtL * vtL + v3L * v3L) + 0.5_dp * b2L
    vdbL = vnL * bn + vtL * btL + v3L * b3L
    fl1 = rL * vnL
    fl2 = rL * vnL * vnL + ptL - bn * bn
    fl3 = rL * vnL * vtL - bn * btL
    fl4 = rL * vnL * v3L - bn * b3L
    fl5 = (eL + ptL) * vnL - bn * vdbL
    fl7 = vnL * btL - vtL * bn
    fl8 = vnL * b3L - v3L * bn

    if (sL >= 0.0_dp) then
      f1 = fl1
      f2 = fl2
      f3 = fl3
      f4 = fl4
      f5 = fl5
      f6 = 0.0_dp
      f7 = fl7
      f8 = fl8
      return
    end if

    b2R = bn * bn + btR * btR + b3R * b3R
    ptR = pR + 0.5_dp * b2R
    eR = pR * inv_gm1 + 0.5_dp * rR * (vnR * vnR + vtR * vtR + v3R * v3R) + 0.5_dp * b2R
    vdbR = vnR * bn + vtR * btR + v3R * b3R
    fr1 = rR * vnR
    fr2 = rR * vnR * vnR + ptR - bn * bn
    fr3 = rR * vnR * vtR - bn * btR
    fr4 = rR * vnR * v3R - bn * b3R
    fr5 = (eR + ptR) * vnR - bn * vdbR
    fr7 = vnR * btR - vtR * bn
    fr8 = vnR * b3R - v3R * bn

    if (sR <= 0.0_dp) then
      f1 = fr1
      f2 = fr2
      f3 = fr3
      f4 = fr4
      f5 = fr5
      f6 = 0.0_dp
      f7 = fr7
      f8 = fr8
      return
    end if

    inv_ds = 1.0_dp / max(1.0e-12_dp, sR - sL)
    f1 = (sR * fl1 - sL * fr1 + sL * sR * (rR - rL)) * inv_ds
    f2 = (sR * fl2 - sL * fr2 + sL * sR * (rR * vnR - rL * vnL)) * inv_ds
    f3 = (sR * fl3 - sL * fr3 + sL * sR * (rR * vtR - rL * vtL)) * inv_ds
    f4 = (sR * fl4 - sL * fr4 + sL * sR * (rR * v3R - rL * v3L)) * inv_ds
    f5 = (sR * fl5 - sL * fr5 + sL * sR * (eR - eL)) * inv_ds
    f6 = 0.0_dp
    f7 = (sR * fl7 - sL * fr7 + sL * sR * (btR - btL)) * inv_ds
    f8 = (sR * fl8 - sL * fr8 + sL * sR * (b3R - b3L)) * inv_ds
  end subroutine hlle_mhd_flux_dp

  pure subroutine prim_cell(u, bxf, byf, bzf, nx, ny, nz, i, j, k, gam, prim)
    real(dp), intent(in) :: u(:, :, :, :)
    real(dp), intent(in) :: bxf(:, :, :), byf(:, :, :), bzf(:, :, :)
    integer, intent(in) :: nx, ny, nz, i, j, k
    real(dp), intent(in) :: gam
    real(dp), intent(inout) :: prim(:, :, :, :)
    integer :: im, jm, km
    real(dp) :: rho, vx, vy, vz, bx, by, bz, ke, me, p
    im = merge(nx, i - 1, i == 1)
    jm = merge(ny, j - 1, j == 1)
    km = merge(nz, k - 1, k == 1)
    bx = 0.5_dp * (bxf(im, j, k) + bxf(i, j, k))
    by = 0.5_dp * (byf(i, jm, k) + byf(i, j, k))
    bz = 0.5_dp * (bzf(i, j, km) + bzf(i, j, k))
    rho = u(1, i, j, k)
    if (rho < RHO_MIN) rho = RHO_MIN
    vx = u(2, i, j, k) / rho
    vy = u(3, i, j, k) / rho
    vz = u(4, i, j, k) / rho
    ke = 0.5_dp * rho * (vx * vx + vy * vy + vz * vz)
    me = 0.5_dp * (bx * bx + by * by + bz * bz)
    p = (gam - 1.0_dp) * (u(5, i, j, k) - ke - me)
    if (p < P_MIN) p = P_MIN
    prim(1, i, j, k) = rho
    prim(2, i, j, k) = vx
    prim(3, i, j, k) = vy
    prim(4, i, j, k) = vz
    prim(5, i, j, k) = p
    prim(6, i, j, k) = bx
    prim(7, i, j, k) = by
    prim(8, i, j, k) = bz
  end subroutine prim_cell

  pure subroutine flux_x_cell(prim, bxf, nx, i, j, k, gam, fx)
    real(dp), intent(in) :: prim(:, :, :, :), bxf(:, :, :), gam
    integer, intent(in) :: nx, i, j, k
    real(dp), intent(inout) :: fx(:, :, :, :)
    integer :: ip
    real(dp) :: f1, f2, f3, f4, f5, f6, f7, f8
    ip = merge(1, i + 1, i == nx)
    call hlle_mhd_flux_dp(prim(1, i, j, k), prim(2, i, j, k), prim(3, i, j, k), prim(4, i, j, k), &
         prim(5, i, j, k), bxf(i, j, k), prim(7, i, j, k), prim(8, i, j, k), &
         prim(1, ip, j, k), prim(2, ip, j, k), prim(3, ip, j, k), prim(4, ip, j, k), &
         prim(5, ip, j, k), bxf(i, j, k), prim(7, ip, j, k), prim(8, ip, j, k), &
         gam, f1, f2, f3, f4, f5, f6, f7, f8)
    fx(1, i, j, k) = f1
    fx(2, i, j, k) = f2
    fx(3, i, j, k) = f3
    fx(4, i, j, k) = f4
    fx(5, i, j, k) = f5
    fx(6, i, j, k) = f6
    fx(7, i, j, k) = f7
    fx(8, i, j, k) = f8
  end subroutine flux_x_cell

  pure subroutine flux_y_cell(prim, byf, ny, i, j, k, gam, fy)
    real(dp), intent(in) :: prim(:, :, :, :), byf(:, :, :), gam
    integer, intent(in) :: ny, i, j, k
    real(dp), intent(inout) :: fy(:, :, :, :)
    integer :: jp
    real(dp) :: f1, f2, f3, f4, f5, f6, f7, f8
    jp = merge(1, j + 1, j == ny)
    ! Normal is +y: vn = vy, vt = vx, v3 = vz, bn = byf, bt = Bx, b3 = Bz.
    call hlle_mhd_flux_dp(prim(1, i, j, k), prim(3, i, j, k), prim(2, i, j, k), prim(4, i, j, k), &
         prim(5, i, j, k), byf(i, j, k), prim(6, i, j, k), prim(8, i, j, k), &
         prim(1, i, jp, k), prim(3, i, jp, k), prim(2, i, jp, k), prim(4, i, jp, k), &
         prim(5, i, jp, k), byf(i, j, k), prim(6, i, jp, k), prim(8, i, jp, k), &
         gam, f1, f2, f3, f4, f5, f6, f7, f8)
    fy(1, i, j, k) = f1
    fy(2, i, j, k) = f3
    fy(3, i, j, k) = f2
    fy(4, i, j, k) = f4
    fy(5, i, j, k) = f5
    fy(6, i, j, k) = f7
    fy(7, i, j, k) = f6
    fy(8, i, j, k) = f8
  end subroutine flux_y_cell

  pure subroutine flux_z_cell(prim, bzf, nz, i, j, k, gam, fz)
    real(dp), intent(in) :: prim(:, :, :, :), bzf(:, :, :), gam
    integer, intent(in) :: nz, i, j, k
    real(dp), intent(inout) :: fz(:, :, :, :)
    integer :: kp
    real(dp) :: f1, f2, f3, f4, f5, f6, f7, f8
    kp = merge(1, k + 1, k == nz)
    ! Normal is +z: vn = vz, vt = vx, v3 = vy, bn = bzf, bt = Bx, b3 = By.
    call hlle_mhd_flux_dp(prim(1, i, j, k), prim(4, i, j, k), prim(2, i, j, k), prim(3, i, j, k), &
         prim(5, i, j, k), bzf(i, j, k), prim(6, i, j, k), prim(7, i, j, k), &
         prim(1, i, j, kp), prim(4, i, j, kp), prim(2, i, j, kp), prim(3, i, j, kp), &
         prim(5, i, j, kp), bzf(i, j, k), prim(6, i, j, kp), prim(7, i, j, kp), &
         gam, f1, f2, f3, f4, f5, f6, f7, f8)
    fz(1, i, j, k) = f1
    fz(2, i, j, k) = f3
    fz(3, i, j, k) = f4
    fz(4, i, j, k) = f2
    fz(5, i, j, k) = f5
    fz(6, i, j, k) = f7
    fz(7, i, j, k) = f8
    fz(8, i, j, k) = 0.0_dp
  end subroutine flux_z_cell

  pure subroutine current_cell(prim, nx, ny, nz, i, j, k, dx, dy, dz, jx, jy, jz)
    real(dp), intent(in) :: prim(:, :, :, :), dx, dy, dz
    integer, intent(in) :: nx, ny, nz, i, j, k
    real(dp), intent(inout) :: jx(:, :, :), jy(:, :, :), jz(:, :, :)
    integer :: im, ip, jm, jp, km, kp
    im = merge(nx, i - 1, i == 1)
    ip = merge(1, i + 1, i == nx)
    jm = merge(ny, j - 1, j == 1)
    jp = merge(1, j + 1, j == ny)
    km = merge(nz, k - 1, k == 1)
    kp = merge(1, k + 1, k == nz)
    jx(i, j, k) = (prim(8, i, jp, k) - prim(8, i, jm, k)) / (2.0_dp * dy) &
         - (prim(7, i, j, kp) - prim(7, i, j, km)) / (2.0_dp * dz)
    jy(i, j, k) = (prim(6, i, j, kp) - prim(6, i, j, km)) / (2.0_dp * dz) &
         - (prim(8, ip, j, k) - prim(8, im, j, k)) / (2.0_dp * dx)
    jz(i, j, k) = (prim(7, ip, j, k) - prim(7, im, j, k)) / (2.0_dp * dx) &
         - (prim(6, i, jp, k) - prim(6, i, jm, k)) / (2.0_dp * dy)
  end subroutine current_cell

  !> Balsara-Spicer edge EMF. The same edge value is reused by both adjacent faces.
  !> Resistive addition is eta * J_edge (the sign that dissipates magnetic energy).
  pure subroutine emf_cell(fx, fy, fz, jx, jy, jz, nx, ny, nz, i, j, k, eta, ex, ey, ez)
    real(dp), intent(in) :: fx(:, :, :, :), fy(:, :, :, :), fz(:, :, :, :)
    real(dp), intent(in) :: jx(:, :, :), jy(:, :, :), jz(:, :, :), eta
    integer, intent(in) :: nx, ny, nz, i, j, k
    real(dp), intent(inout) :: ex(:, :, :), ey(:, :, :), ez(:, :, :)
    integer :: ip, jp, kp
    real(dp) :: jxe, jye, jze
    ip = merge(1, i + 1, i == nx)
    jp = merge(1, j + 1, j == ny)
    kp = merge(1, k + 1, k == nz)
    ez(i, j, k) = 0.25_dp * (-fx(7, i, j, k) - fx(7, i, jp, k) + fy(6, i, j, k) + fy(6, ip, j, k))
    ey(i, j, k) = 0.25_dp * (fx(8, i, j, k) + fx(8, i, j, kp) - fz(6, i, j, k) - fz(6, ip, j, k))
    ex(i, j, k) = 0.25_dp * (-fy(8, i, j, k) - fy(8, i, j, kp) + fz(7, i, j, k) + fz(7, i, jp, k))
    if (eta > 0.0_dp) then
      jxe = 0.25_dp * (jx(i, j, k) + jx(i, jp, k) + jx(i, j, kp) + jx(i, jp, kp))
      jye = 0.25_dp * (jy(i, j, k) + jy(ip, j, k) + jy(i, j, kp) + jy(ip, j, kp))
      jze = 0.25_dp * (jz(i, j, k) + jz(ip, j, k) + jz(i, jp, k) + jz(ip, jp, k))
      ex(i, j, k) = ex(i, j, k) + eta * jxe
      ey(i, j, k) = ey(i, j, k) + eta * jye
      ez(i, j, k) = ez(i, j, k) + eta * jze
    end if
  end subroutine emf_cell

  pure subroutine face_cell(bx_out, by_out, bz_out, bx_a, by_a, bz_a, bx_b, by_b, bz_b, &
       ex, ey, ez, nx, ny, nz, i, j, k, dt, dx, dy, dz, stage2)
    real(dp), intent(inout) :: bx_out(:, :, :), by_out(:, :, :), bz_out(:, :, :)
    real(dp), intent(in) :: bx_a(:, :, :), by_a(:, :, :), bz_a(:, :, :)
    real(dp), intent(in) :: bx_b(:, :, :), by_b(:, :, :), bz_b(:, :, :)
    real(dp), intent(in) :: ex(:, :, :), ey(:, :, :), ez(:, :, :)
    integer, intent(in) :: nx, ny, nz, i, j, k
    real(dp), intent(in) :: dt, dx, dy, dz
    logical, intent(in) :: stage2
    integer :: im, jm, km
    real(dp) :: lbx, lby, lbz
    im = merge(nx, i - 1, i == 1)
    jm = merge(ny, j - 1, j == 1)
    km = merge(nz, k - 1, k == 1)
    lbx = -(ez(i, j, k) - ez(i, jm, k)) / dy + (ey(i, j, k) - ey(i, j, km)) / dz
    lby = (ez(i, j, k) - ez(im, j, k)) / dx - (ex(i, j, k) - ex(i, j, km)) / dz
    lbz = (ex(i, j, k) - ex(i, jm, k)) / dy - (ey(i, j, k) - ey(im, j, k)) / dx
    if (stage2) then
      bx_out(i, j, k) = 0.5_dp * (bx_a(i, j, k) + bx_b(i, j, k) + dt * lbx)
      by_out(i, j, k) = 0.5_dp * (by_a(i, j, k) + by_b(i, j, k) + dt * lby)
      bz_out(i, j, k) = 0.5_dp * (bz_a(i, j, k) + bz_b(i, j, k) + dt * lbz)
    else
      bx_out(i, j, k) = bx_a(i, j, k) + dt * lbx
      by_out(i, j, k) = by_a(i, j, k) + dt * lby
      bz_out(i, j, k) = bz_a(i, j, k) + dt * lbz
    end if
  end subroutine face_cell

  pure subroutine hydro_cell(u_a, u_b, fx, fy, fz, bxf, byf, bzf, jx, jy, jz, &
       nx, ny, nz, i, j, k, gam, dt, dx, dy, dz, eta, stage2, u_out, repairs)
    real(dp), intent(in) :: u_a(:, :, :, :), u_b(:, :, :, :)
    real(dp), intent(in) :: fx(:, :, :, :), fy(:, :, :, :), fz(:, :, :, :)
    real(dp), intent(in) :: bxf(:, :, :), byf(:, :, :), bzf(:, :, :)
    real(dp), intent(in) :: jx(:, :, :), jy(:, :, :), jz(:, :, :)
    integer, intent(in) :: nx, ny, nz, i, j, k
    real(dp), intent(in) :: gam, dt, dx, dy, dz, eta
    logical, intent(in) :: stage2
    real(dp), intent(inout) :: u_out(:, :, :, :)
    integer, intent(inout) :: repairs(:, :, :)
    integer :: im, jm, km, s, nrep
    real(dp) :: divf, d1, d2, d3, d4, d5, heat
    real(dp) :: bx, by, bz, ke, me, emin
    real(dp) :: ua(5), ub(5)
    im = merge(nx, i - 1, i == 1)
    jm = merge(ny, j - 1, j == 1)
    km = merge(nz, k - 1, k == 1)
    do s = 1, 5
      ua(s) = u_a(s, i, j, k)
      ub(s) = u_b(s, i, j, k)
    end do
    divf = (fx(1, i, j, k) - fx(1, im, j, k)) / dx + (fy(1, i, j, k) - fy(1, i, jm, k)) / dy &
         + (fz(1, i, j, k) - fz(1, i, j, km)) / dz
    if (stage2) then
      d1 = 0.5_dp * (ua(1) + ub(1) - dt * divf)
    else
      d1 = ua(1) - dt * divf
    end if
    divf = (fx(2, i, j, k) - fx(2, im, j, k)) / dx + (fy(2, i, j, k) - fy(2, i, jm, k)) / dy &
         + (fz(2, i, j, k) - fz(2, i, j, km)) / dz
    if (stage2) then
      d2 = 0.5_dp * (ua(2) + ub(2) - dt * divf)
    else
      d2 = ua(2) - dt * divf
    end if
    divf = (fx(3, i, j, k) - fx(3, im, j, k)) / dx + (fy(3, i, j, k) - fy(3, i, jm, k)) / dy &
         + (fz(3, i, j, k) - fz(3, i, j, km)) / dz
    if (stage2) then
      d3 = 0.5_dp * (ua(3) + ub(3) - dt * divf)
    else
      d3 = ua(3) - dt * divf
    end if
    divf = (fx(4, i, j, k) - fx(4, im, j, k)) / dx + (fy(4, i, j, k) - fy(4, i, jm, k)) / dy &
         + (fz(4, i, j, k) - fz(4, i, j, km)) / dz
    if (stage2) then
      d4 = 0.5_dp * (ua(4) + ub(4) - dt * divf)
    else
      d4 = ua(4) - dt * divf
    end if
    divf = (fx(5, i, j, k) - fx(5, im, j, k)) / dx + (fy(5, i, j, k) - fy(5, i, jm, k)) / dy &
         + (fz(5, i, j, k) - fz(5, i, j, km)) / dz
    if (stage2) then
      d5 = 0.5_dp * (ua(5) + ub(5) - dt * divf)
    else
      d5 = ua(5) - dt * divf
    end if
    if (eta > 0.0_dp) then
      heat = eta * (jx(i, j, k) * jx(i, j, k) + jy(i, j, k) * jy(i, j, k) + jz(i, j, k) * jz(i, j, k)) * dt
      if (stage2) then
        d5 = d5 + 0.5_dp * heat
      else
        d5 = d5 + heat
      end if
    end if
    bx = 0.5_dp * (bxf(im, j, k) + bxf(i, j, k))
    by = 0.5_dp * (byf(i, jm, k) + byf(i, j, k))
    bz = 0.5_dp * (bzf(i, j, km) + bzf(i, j, k))
    nrep = 0
    if (d1 < RHO_MIN) then
      d1 = RHO_MIN
      nrep = 1
    end if
    ke = 0.5_dp * (d2 * d2 + d3 * d3 + d4 * d4) / d1
    me = 0.5_dp * (bx * bx + by * by + bz * bz)
    emin = ke + me + P_MIN / (gam - 1.0_dp)
    if (d5 < emin) then
      d5 = emin
      nrep = nrep + 1
    end if
    u_out(1, i, j, k) = d1
    u_out(2, i, j, k) = d2
    u_out(3, i, j, k) = d3
    u_out(4, i, j, k) = d4
    u_out(5, i, j, k) = d5
    u_out(6, i, j, k) = bx
    u_out(7, i, j, k) = by
    u_out(8, i, j, k) = bz
    repairs(i, j, k) = nrep
  end subroutine hydro_cell

  pure subroutine map_prim(u, bxf, byf, bzf, prim, nx, ny, nz, gam, use_dc)
    real(dp), intent(in) :: u(:, :, :, :), bxf(:, :, :), byf(:, :, :), bzf(:, :, :), gam
    real(dp), intent(inout) :: prim(:, :, :, :)
    integer, intent(in) :: nx, ny, nz
    logical, intent(in) :: use_dc
    integer :: i, j, k
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
        call prim_cell(u, bxf, byf, bzf, nx, ny, nz, i, j, k, gam, prim)
      end do
    else
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            call prim_cell(u, bxf, byf, bzf, nx, ny, nz, i, j, k, gam, prim)
          end do
        end do
      end do
    end if
  end subroutine map_prim

  pure subroutine map_flux(prim, bxf, byf, bzf, fx, fy, fz, nx, ny, nz, gam, use_dc)
    real(dp), intent(in) :: prim(:, :, :, :), bxf(:, :, :), byf(:, :, :), bzf(:, :, :), gam
    real(dp), intent(inout) :: fx(:, :, :, :), fy(:, :, :, :), fz(:, :, :, :)
    integer, intent(in) :: nx, ny, nz
    logical, intent(in) :: use_dc
    integer :: i, j, k
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
        call flux_x_cell(prim, bxf, nx, i, j, k, gam, fx)
      end do
      do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
        call flux_y_cell(prim, byf, ny, i, j, k, gam, fy)
      end do
      do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
        call flux_z_cell(prim, bzf, nz, i, j, k, gam, fz)
      end do
    else
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            call flux_x_cell(prim, bxf, nx, i, j, k, gam, fx)
          end do
        end do
      end do
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            call flux_y_cell(prim, byf, ny, i, j, k, gam, fy)
          end do
        end do
      end do
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            call flux_z_cell(prim, bzf, nz, i, j, k, gam, fz)
          end do
        end do
      end do
    end if
  end subroutine map_flux

  pure subroutine map_current(prim, jx, jy, jz, nx, ny, nz, dx, dy, dz, use_dc)
    real(dp), intent(in) :: prim(:, :, :, :), dx, dy, dz
    real(dp), intent(inout) :: jx(:, :, :), jy(:, :, :), jz(:, :, :)
    integer, intent(in) :: nx, ny, nz
    logical, intent(in) :: use_dc
    integer :: i, j, k
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
        call current_cell(prim, nx, ny, nz, i, j, k, dx, dy, dz, jx, jy, jz)
      end do
    else
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            call current_cell(prim, nx, ny, nz, i, j, k, dx, dy, dz, jx, jy, jz)
          end do
        end do
      end do
    end if
  end subroutine map_current

  pure subroutine map_emf(fx, fy, fz, jx, jy, jz, ex, ey, ez, nx, ny, nz, eta, use_dc)
    real(dp), intent(in) :: fx(:, :, :, :), fy(:, :, :, :), fz(:, :, :, :)
    real(dp), intent(in) :: jx(:, :, :), jy(:, :, :), jz(:, :, :), eta
    real(dp), intent(inout) :: ex(:, :, :), ey(:, :, :), ez(:, :, :)
    integer, intent(in) :: nx, ny, nz
    logical, intent(in) :: use_dc
    integer :: i, j, k
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
        call emf_cell(fx, fy, fz, jx, jy, jz, nx, ny, nz, i, j, k, eta, ex, ey, ez)
      end do
    else
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            call emf_cell(fx, fy, fz, jx, jy, jz, nx, ny, nz, i, j, k, eta, ex, ey, ez)
          end do
        end do
      end do
    end if
  end subroutine map_emf

  pure subroutine map_face(bx_out, by_out, bz_out, bx_a, by_a, bz_a, bx_b, by_b, bz_b, &
       ex, ey, ez, nx, ny, nz, dt, dx, dy, dz, stage2, use_dc)
    real(dp), intent(inout) :: bx_out(:, :, :), by_out(:, :, :), bz_out(:, :, :)
    real(dp), intent(in) :: bx_a(:, :, :), by_a(:, :, :), bz_a(:, :, :)
    real(dp), intent(in) :: bx_b(:, :, :), by_b(:, :, :), bz_b(:, :, :)
    real(dp), intent(in) :: ex(:, :, :), ey(:, :, :), ez(:, :, :)
    integer, intent(in) :: nx, ny, nz
    real(dp), intent(in) :: dt, dx, dy, dz
    logical, intent(in) :: stage2, use_dc
    integer :: i, j, k
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
        call face_cell(bx_out, by_out, bz_out, bx_a, by_a, bz_a, bx_b, by_b, bz_b, &
             ex, ey, ez, nx, ny, nz, i, j, k, dt, dx, dy, dz, stage2)
      end do
    else
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            call face_cell(bx_out, by_out, bz_out, bx_a, by_a, bz_a, bx_b, by_b, bz_b, &
                 ex, ey, ez, nx, ny, nz, i, j, k, dt, dx, dy, dz, stage2)
          end do
        end do
      end do
    end if
  end subroutine map_face

  pure subroutine map_hydro(u_a, u_b, u_out, fx, fy, fz, bxf, byf, bzf, jx, jy, jz, &
       repairs, nx, ny, nz, gam, dt, dx, dy, dz, eta, stage2, use_dc)
    real(dp), intent(in) :: u_a(:, :, :, :), u_b(:, :, :, :)
    real(dp), intent(inout) :: u_out(:, :, :, :)
    real(dp), intent(in) :: fx(:, :, :, :), fy(:, :, :, :), fz(:, :, :, :)
    real(dp), intent(in) :: bxf(:, :, :), byf(:, :, :), bzf(:, :, :)
    real(dp), intent(in) :: jx(:, :, :), jy(:, :, :), jz(:, :, :)
    integer, intent(inout) :: repairs(:, :, :)
    integer, intent(in) :: nx, ny, nz
    real(dp), intent(in) :: gam, dt, dx, dy, dz, eta
    logical, intent(in) :: stage2, use_dc
    integer :: i, j, k
    if (use_dc) then
      do concurrent (k = 1:nz, j = 1:ny, i = 1:nx)
        call hydro_cell(u_a, u_b, fx, fy, fz, bxf, byf, bzf, jx, jy, jz, &
             nx, ny, nz, i, j, k, gam, dt, dx, dy, dz, eta, stage2, u_out, repairs)
      end do
    else
      do k = 1, nz
        do j = 1, ny
          do i = 1, nx
            call hydro_cell(u_a, u_b, fx, fy, fz, bxf, byf, bzf, jx, jy, jz, &
                 nx, ny, nz, i, j, k, gam, dt, dx, dy, dz, eta, stage2, u_out, repairs)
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
      call map_flux(sim%prim, sim%bxf1, sim%byf1, sim%bzf1, sim%fx, sim%fy, sim%fz, nx, ny, nz, gam, use_dc)
    else
      call map_prim(sim%u0, sim%bxf0, sim%byf0, sim%bzf0, sim%prim, nx, ny, nz, gam, use_dc)
      call map_flux(sim%prim, sim%bxf0, sim%byf0, sim%bzf0, sim%fx, sim%fy, sim%fz, nx, ny, nz, gam, use_dc)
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

end module swirltran_mhd3d
