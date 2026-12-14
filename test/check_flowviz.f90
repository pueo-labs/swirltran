!> Wave 30 verification tests for pure-Fortran layered flow visualization
!> (animated LIC streamlines, anti-aliased contours, 2.5D heightfield shading, and RGB raster).
program check_flowviz
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: THEME_THERMAL, palette_lut_t, palette_init
  use swirltran_flowviz, only: flowviz_scalar_to_rgb, flowviz_lic, &
       flowviz_blend_lic_rgb, flowviz_overlay_contours, flowviz_shade_heightfield
  implicit none

  integer, parameter :: NX = 40, NY = 32
  integer :: failures, i, j
  real(sp) :: u(NX, NY), v(NX, NY), scalar(NX, NY), lic0(NX, NY), lic1(NX, NY)
  real(sp) :: dx_corr, dy_corr, x, y
  integer :: rgb(3, NX, NY), rgb_base(3, NX, NY)
  type(palette_lut_t) :: lut
  type(status_t) :: st

  failures = 0
  call palette_init(lut, THEME_THERMAL, st)
  call expect(status_is_ok(st), 'palette_init thermal ok')

  ! Uniform horizontal shear u = 1, v = 0 must produce LIC streaks strongly correlated along x vs y.
  u = 1.0_sp
  v = 0.0_sp
  call flowviz_lic(u, v, NX, NY, 0.0_sp, lic0, periodic=.true., half_len=6)
  call flowviz_lic(u, v, NX, NY, 0.35_sp, lic1, periodic=.true., half_len=6)
  call expect(all(ieee_is_finite(lic0)) .and. minval(lic0) >= 0.0_sp .and. maxval(lic0) <= 1.0_sp, &
       'LIC output is finite and bounded in [0, 1]')
  dx_corr = sum(abs(lic0(2:NX, :) - lic0(1:NX - 1, :))) / real((NX - 1) * NY, sp)
  dy_corr = sum(abs(lic0(:, 2:NY) - lic0(:, 1:NY - 1))) / real(NX * (NY - 1), sp)
  call expect(dx_corr < 0.55_sp * dy_corr, &
       'horizontal LIC aligns streaks strongly along x (mean |d/dx| << |d/dy|)')
  call expect(maxval(abs(lic1 - lic0)) > 0.05_sp, &
       'advancing LIC phase animates streamline texture')

  ! Smooth Gaussian dome for scalar-to-RGB, LIC blending, contours, and 2.5D shading.
  do j = 1, NY
    y = (real(j, sp) - 0.5_sp * real(NY, sp)) / 8.0_sp
    do i = 1, NX
      x = (real(i, sp) - 0.5_sp * real(NX, sp)) / 8.0_sp
      scalar(i, j) = exp(-(x * x + y * y))
    end do
  end do

  call flowviz_scalar_to_rgb(scalar, NX, NY, lut, rgb_base, dither=.true.)
  call expect(minval(rgb_base) >= 0 .and. maxval(rgb_base) <= 255 .and. &
       maxval(rgb_base) > 200, 'flowviz_scalar_to_rgb produces bounded vivid OKLab RGB')
  call flowviz_scalar_to_rgb(scalar, NX, NY, lut, rgb, dither=.false.)
  call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255, 'undithered scalar_to_rgb bounded')

  rgb = rgb_base
  call flowviz_blend_lic_rgb(rgb, lic0, NX, NY, 0.6_sp)
  call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255 .and. any(rgb /= rgb_base), &
       'flowviz_blend_lic_rgb modulates RGB cleanly without overflow')

  rgb = rgb_base
  call flowviz_overlay_contours(rgb, scalar, NX, NY, 6, [255, 255, 255], 0.8_sp)
  call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255 .and. &
       count(rgb(1, :, :) > rgb_base(1, :, :) + 15) > 20, &
       'flowviz_overlay_contours draws crisp anti-aliased isolines')

  ! Sunlit northwest slope (i < center) should be brighter than shadowed southeast slope.
  rgb = 120
  call flowviz_shade_heightfield(rgb, scalar, NX, NY, 10.0_sp, 225.0_sp, 40.0_sp, 0.35_sp)
  call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255 .and. &
       rgb(1, NX / 2 - 4, NY / 2 - 4) > rgb(1, NX / 2 + 4, NY / 2 + 4), &
       'flowviz_shade_heightfield illuminates sun-facing slope brighter than leeward slope')

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_flowviz: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_flowviz: all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_flowviz
