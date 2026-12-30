!> Shared bounded directional sky-and-water light field for ambient nature worlds (#141).
!>
!> Pure standard Fortran 2018, zero external libraries, zero heap allocations.
!> Provides one L1-resident azimuth x elevation directional radiance table with
!> quadratic horizon spacing (y = u^2), periodic +/-pi wrap, zenith-safe lookup,
!> directional horizon lookup, and cosine-weighted upper-hemisphere diffuse
!> irradiance integration (disk-free and star-free to prevent double-counting).
module swirltran_light_field
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  implicit none
  private

  public :: LF_MAX_AZ, LF_MAX_EL
  public :: light_field_t
  public :: light_field_reset, light_field_dir
  public :: light_field_sample, light_field_sample_horizon
  public :: light_field_integrate_fill, light_field_is_valid

  integer, parameter :: LF_MAX_AZ = 64
  integer, parameter :: LF_MAX_EL = 16

  real(sp), parameter :: PI_SP     = 3.1415926535897932_sp
  real(sp), parameter :: TWO_PI_SP = 6.2831853071795865_sp

  !> Stack-allocated (~12.1 KiB) bounded directional environment and primary source state.
  !> Contains no history, heap storage, or camera-dependent fields.
  type :: light_field_t
    integer :: n_az = 0
    integer :: n_el = 0
    logical :: coupled = .false.
    real(sp) :: sx = 0.0_sp, sy = 1.0_sp, sz = 0.0_sp
    real(sp) :: sun_rgb(3) = 0.0_sp
    real(sp) :: sun_trans = 1.0_sp
    real(sp) :: hz_rgb(3) = 0.0_sp
    real(sp) :: fill(3) = 0.0_sp
    real(sp) :: env_rgb(3, LF_MAX_AZ, LF_MAX_EL) = 0.0_sp
  end type light_field_t

contains

  !> Initialize all fields deterministically so no slot is ever uninitialized.
  pure subroutine light_field_reset(lf, n_az, n_el, coupled)
    type(light_field_t), intent(out) :: lf
    integer, intent(in) :: n_az, n_el
    logical, intent(in) :: coupled

    lf%n_az = max(4, min(LF_MAX_AZ, n_az))
    lf%n_el = max(2, min(LF_MAX_EL, n_el))
    lf%coupled = coupled
    lf%sx = 0.0_sp
    lf%sy = 1.0_sp
    lf%sz = 0.0_sp
    lf%sun_rgb = 0.0_sp
    lf%sun_trans = 1.0_sp
    lf%hz_rgb = 0.0_sp
    lf%fill = 0.0_sp
    lf%env_rgb = 0.0_sp
  end subroutine light_field_reset

  !> Map LUT grid node (i, j) to a unit upper-hemisphere direction (dx, dy, dz).
  !> Quadratic elevation mapping y = u^2 concentrates angular resolution near the horizon.
  pure subroutine light_field_dir(i, j, n_az, n_el, dx, dy, dz)
    integer, intent(in) :: i, j, n_az, n_el
    real(sp), intent(out) :: dx, dy, dz
    real(sp) :: u_el, cos_el, az_i
    integer :: naz, nel

    naz = max(4, min(LF_MAX_AZ, n_az))
    nel = max(2, min(LF_MAX_EL, n_el))
    u_el = real(max(0, min(nel - 1, j - 1)), sp) / real(nel - 1, sp)
    dy = u_el * u_el
    cos_el = sqrt(max(0.0_sp, 1.0_sp - dy * dy))
    az_i = -PI_SP + TWO_PI_SP * real(modulo(i - 1, naz), sp) / real(naz, sp)
    dx = cos_el * sin(az_i)
    dz = cos_el * cos(az_i)
  end subroutine light_field_dir

  !> Periodic bilinear lookup into the bounded disk-free directional environment LUT.
  pure subroutine light_field_sample(lf, dx, dy, dz, sr, sg, sb)
    type(light_field_t), intent(in) :: lf
    real(sp), intent(in) :: dx, dy, dz
    real(sp), intent(out) :: sr, sg, sb
    real(sp) :: az, u_az, v_el, fa, fe, c00, c01, c10, c11, y_cl
    integer :: i0, i1, j0, j1, naz, nel

    if ((.not. lf%coupled) .or. lf%n_az < 2 .or. lf%n_el < 2) then
      sr = lf%fill(1)
      sg = lf%fill(2)
      sb = lf%fill(3)
      return
    end if

    naz = min(LF_MAX_AZ, lf%n_az)
    nel = min(LF_MAX_EL, lf%n_el)

    az = 0.0_sp
    if (abs(dx) + abs(dz) > 1.0e-12_sp) az = atan2(dx, dz)
    u_az = modulo((az + PI_SP) / TWO_PI_SP, 1.0_sp) * real(naz, sp)
    i0 = modulo(floor(u_az), naz) + 1
    i1 = mod(i0, naz) + 1
    fa = max(0.0_sp, min(1.0_sp, u_az - real(floor(u_az), sp)))

    y_cl = max(0.0_sp, min(1.0_sp, dy))
    v_el = sqrt(y_cl) * real(nel - 1, sp)
    j0 = max(1, min(nel - 1, floor(v_el) + 1))
    j1 = j0 + 1
    fe = max(0.0_sp, min(1.0_sp, v_el - real(j0 - 1, sp)))

    c00 = lf%env_rgb(1, i0, j0) + (lf%env_rgb(1, i1, j0) - lf%env_rgb(1, i0, j0)) * fa
    c01 = lf%env_rgb(1, i0, j1) + (lf%env_rgb(1, i1, j1) - lf%env_rgb(1, i0, j1)) * fa
    sr = c00 + (c01 - c00) * fe

    c10 = lf%env_rgb(2, i0, j0) + (lf%env_rgb(2, i1, j0) - lf%env_rgb(2, i0, j0)) * fa
    c11 = lf%env_rgb(2, i0, j1) + (lf%env_rgb(2, i1, j1) - lf%env_rgb(2, i0, j1)) * fa
    sg = c10 + (c11 - c10) * fe

    c00 = lf%env_rgb(3, i0, j0) + (lf%env_rgb(3, i1, j0) - lf%env_rgb(3, i0, j0)) * fa
    c01 = lf%env_rgb(3, i0, j1) + (lf%env_rgb(3, i1, j1) - lf%env_rgb(3, i0, j1)) * fa
    sb = c00 + (c01 - c00) * fe
  end subroutine light_field_sample

  !> Exact periodic linear lookup along the horizon ring (y = 0, j = 1).
  pure subroutine light_field_sample_horizon(lf, dx, dz, sr, sg, sb)
    type(light_field_t), intent(in) :: lf
    real(sp), intent(in) :: dx, dz
    real(sp), intent(out) :: sr, sg, sb
    real(sp) :: az, u_az, fa
    integer :: i0, i1, naz

    if ((.not. lf%coupled) .or. lf%n_az < 2 .or. lf%n_el < 1) then
      sr = lf%hz_rgb(1)
      sg = lf%hz_rgb(2)
      sb = lf%hz_rgb(3)
      return
    end if

    naz = min(LF_MAX_AZ, lf%n_az)
    az = 0.0_sp
    if (abs(dx) + abs(dz) > 1.0e-12_sp) az = atan2(dx, dz)
    u_az = modulo((az + PI_SP) / TWO_PI_SP, 1.0_sp) * real(naz, sp)
    i0 = modulo(floor(u_az), naz) + 1
    i1 = mod(i0, naz) + 1
    fa = max(0.0_sp, min(1.0_sp, u_az - real(floor(u_az), sp)))

    sr = lf%env_rgb(1, i0, 1) + (lf%env_rgb(1, i1, 1) - lf%env_rgb(1, i0, 1)) * fa
    sg = lf%env_rgb(2, i0, 1) + (lf%env_rgb(2, i1, 1) - lf%env_rgb(2, i0, 1)) * fa
    sb = lf%env_rgb(3, i0, 1) + (lf%env_rgb(3, i1, 1) - lf%env_rgb(3, i0, 1)) * fa
  end subroutine light_field_sample_horizon

  !> Cosine-weighted upper-hemisphere diffuse sky irradiance (normalized E / pi).
  !> Integrate the same bilinear reconstruction as light_field_sample.
  !> The periodic azimuth integral is the ring mean. With y = u^2 the
  !> normalized vertical measure is 4 u^3 du. Integrating each linear
  !> basis function against it gives integer weights scaled by 5*n^4.
  pure subroutine light_field_integrate_fill(lf, fill_out)
    type(light_field_t), intent(in) :: lf
    real(sp), intent(out) :: fill_out(3)
    real(dp) :: ring(3), acc(3)
    integer :: i, k, naz, n, weight

    fill_out = 0.0_sp
    if ((.not. lf%coupled) .or. lf%n_az < 2 .or. lf%n_el < 2) return

    naz = min(LF_MAX_AZ, lf%n_az)
    n = min(LF_MAX_EL, lf%n_el) - 1
    acc = 0.0_dp
    do k = 0, n
      if (k == 0) then
        weight = 1
      else if (k == n) then
        weight = 10*n*n*(n-1) + 5*n - 1
      else
        weight = 10*k*(2*k*k + 1)
      end if
      ring = 0.0_dp
      do i = 1, naz
        ring = ring + real(lf%env_rgb(:, i, k+1), dp)
      end do
      acc = acc + weight * ring
    end do
    fill_out = real(acc / (5.0_dp * n**4 * naz), sp)
  end subroutine light_field_integrate_fill

  !> Verify that a populated light field is finite, non-negative, and has unit source vector.
  pure logical function light_field_is_valid(lf) result(ok)
    type(light_field_t), intent(in) :: lf
    real(sp) :: sn2
    integer :: i, j

    ok = .false.
    if (lf%n_az < 4 .or. lf%n_az > LF_MAX_AZ) return
    if (lf%n_el < 2 .or. lf%n_el > LF_MAX_EL) return
    if (.not. (ieee_is_finite(lf%sx) .and. ieee_is_finite(lf%sy) .and. ieee_is_finite(lf%sz))) return
    sn2 = lf%sx * lf%sx + lf%sy * lf%sy + lf%sz * lf%sz
    if (abs(sn2 - 1.0_sp) > 1.0e-3_sp) return
    if (.not. ieee_is_finite(lf%sun_trans)) return
    if (lf%sun_trans < 0.0_sp .or. lf%sun_trans > 1.0_sp) return
    if (.not. all(ieee_is_finite(lf%sun_rgb))) return
    if (minval(lf%sun_rgb) < 0.0_sp) return
    if (.not. all(ieee_is_finite(lf%hz_rgb))) return
    if (minval(lf%hz_rgb) < 0.0_sp) return
    if (.not. all(ieee_is_finite(lf%fill))) return
    if (minval(lf%fill) < 0.0_sp) return
    if (lf%coupled) then
      do j = 1, lf%n_el
        do i = 1, lf%n_az
          if (.not. all(ieee_is_finite(lf%env_rgb(:, i, j)))) return
          if (minval(lf%env_rgb(:, i, j)) < 0.0_sp) return
        end do
      end do
    end if
    ok = .true.
  end function light_field_is_valid

end module swirltran_light_field
