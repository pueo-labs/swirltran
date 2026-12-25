!> Wave 30 verification tests for pure-Fortran layered flow visualization
!> (animated LIC streamlines, anti-aliased contours, 2.5D heightfield shading, and RGB raster).
program check_flowviz
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: THEME_THERMAL, DISPLAY_OLED, palette_lut_t, palette_init
  use swirltran_flowviz, only: flowviz_scalar_to_rgb, flowviz_apply_bloom_aces, &
       flowviz_apply_trail, flowviz_lic, &
       flowviz_blend_lic_rgb, flowviz_overlay_contours, flowviz_shade_heightfield
  use swirltran_png, only: png_overlay_vibe_plaque
  use swirltran_grayscott, only: gs_sim_t, gs_init, gs_destroy, gs_step, gs_render_rgb
  use swirltran_blackhole, only: bh_sim_t, bh_init, bh_step, bh_render_rgb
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

  ! Wave 92: HDR optical bloom + ACES, phosphor trail, frosted vibe plaque, Gray-Scott & Black Hole.
  block
    integer, allocatable :: img(:, :, :), tr(:, :, :)
    type(gs_sim_t) :: gs
    type(bh_sim_t) :: bh
    allocate(img(3, 192, 120), tr(3, 192, 120))
    img = 0
    img(:, 92:100, 56:64) = 255
    call flowviz_apply_bloom_aces(img, 192, 120, threshold=0.50_sp, strength=0.65_sp, vignette=0.10_sp)
    call expect(minval(img) >= 0 .and. maxval(img) <= 255 .and. img(1, 86, 60) > 5, &
         'flowviz_apply_bloom_aces scatters soft optical glow around bright sources')
    tr = img; img = 0
    call flowviz_apply_trail(img, tr, 192, 120, 0.75_sp)
    call expect(img(1, 96, 60) > 40 .and. maxval(img) <= 255, &
         'flowviz_apply_trail preserves decaying luminous phosphor ribbons')
    call png_overlay_vibe_plaque(img, 192, 120, 'XXVI. Black Hole', 'GR Null Geodesics', 0.85_sp)
    call expect(minval(img) >= 0 .and. maxval(img) <= 255 .and. maxval(img(:, 10:150, 70:115)) > 30, &
         'png_overlay_vibe_plaque composites frosted-glass museum card cleanly')

    call gs_init(gs, 64, 48, 2026_i64, st)
    call expect(status_is_ok(st), 'gs_init succeeds')
    call gs_step(gs, 25)
    call gs_render_rgb(gs, DISPLAY_OLED, img, 192, 120)
    call expect(minval(img) >= 0 .and. maxval(img) <= 255 .and. maxval(img) > 80, &
         'Gray-Scott morphogenesis produces vivid bounded bioluminescent coral RGB')
    call gs_destroy(gs)

    call bh_init(bh, 2026_i64)
    call bh_step(bh)
    call bh_render_rgb(bh, DISPLAY_OLED, img, 192, 120)
    call expect(minval(img) >= 0 .and. maxval(img) <= 255 .and. &
         sum(img(:, 96, 60)) < 20 .and. maxval(img) > 150, &
         'Schwarzschild black hole renders dark event horizon shadow and bright Doppler disk')

    ! Out-of-range RGB clamping in bloom/ACES prevents negative ACES pole NaNs.
    img = -50
    img(:, 40:60, 40:60) = 400
    call flowviz_apply_bloom_aces(img, 192, 120, threshold=0.50_sp, strength=0.60_sp, vignette=0.14_sp)
    call expect(minval(img) >= 0 .and. maxval(img) <= 255, &
         'flowviz_apply_bloom_aces clamps negative/overshoot RGB safely without NaN')
    deallocate(img, tr)
  end block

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
