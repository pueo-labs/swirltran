!> Suite #53: Issue #136 Ground-Level Cloud Watching (`swirltran_sky`) contract:
!>   - Fixed (seed, sim_time, view) yields bit-exact identical RGB frames whether
!>     reached via normal 1x playback or accelerated 10x time-lapse playback.
!>   - Camera pan (yaw/pitch) never advances sim_time.
!>   - Finite, bounded [0..255] RGB and [0..1] scalar fields across all 3 cloud
!>     families, all 5 times of day (dawn/morning/noon/golden/dusk), and views.
!>   - Recognizable bright sky vs dark coastal foreground contrast and continuous
!>     cloud drift over time without flicker or NaN.
program check_sky
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_palette, only: DISPLAY_OLED
  use swirltran_sky, only: SKY_CLOUD_HUMILIS, SKY_CLOUD_CUMULUS_CIRRUS, SKY_CLOUD_STRATOCUMULUS, &
       SKY_NUM_CLOUD_TYPES, SKY_TOD_DAWN, SKY_TOD_MORNING, SKY_TOD_NOON, SKY_TOD_GOLDEN, &
       SKY_TOD_DUSK, SKY_NUM_TODS, sky_sim_t, sky_init, sky_step, sky_pan, &
       sky_set_time_of_day, sky_cycle_time_of_day, sky_cycle_cloud_type, &
       sky_cloud_type_name, sky_tod_name, sky_render_scalar, sky_render_rgb
  implicit none

  type(sky_sim_t) :: s1, s2
  integer, allocatable :: rgb1(:, :, :), rgb2(:, :, :)
  real(sp), allocatable :: fld(:, :)
  integer :: failures, k, ct, td, diff_sum, top_lum, bot_lum
  integer, parameter :: W = 160, H = 96

  failures = 0
  allocate(rgb1(3, W, H), rgb2(3, W, H), fld(W, H))

  ! 1. Exact playback determinism: 10 steps at 1x speed (dt=1.0s) MUST match
  !    1 step at 10x speed (dt=1.0s) bit-for-bit at identical sim_time_s = 10.0s.
  call sky_init(s1, 2026_i64, cloud_type=SKY_CLOUD_HUMILIS, tod=SKY_TOD_MORNING)
  call sky_init(s2, 2026_i64, cloud_type=SKY_CLOUD_HUMILIS, tod=SKY_TOD_MORNING)
  s1%playback_speed = 1.0_sp
  do k = 1, 10
    call sky_step(s1, 1.0_dp)
  end do
  s2%playback_speed = 10.0_sp
  call sky_step(s2, 1.0_dp)
  call expect(abs(s1%sim_time_s - s2%sim_time_s) < 1.0e-12_dp, &
       '1x and 10x playback reach identical sim_time_s')
  call sky_render_rgb(s1, DISPLAY_OLED, rgb1, W, H, max_steps=24)
  call sky_render_rgb(s2, DISPLAY_OLED, rgb2, W, H, max_steps=24)
  call expect(all(rgb1 == rgb2), &
       'normal 1x and accelerated 10x playback match bit-for-bit at equal sim_time')

  ! 2. Camera motion alone must NEVER advance sim_time_s, and panning changes view.
  call sky_pan(s2, 0.35_sp, 0.08_sp)
  call expect(abs(s2%sim_time_s - s1%sim_time_s) < 1.0e-12_dp, &
       'camera pan never advances sim_time_s')
  call sky_render_rgb(s2, DISPLAY_OLED, rgb2, W, H, max_steps=24)
  call expect(any(rgb1 /= rgb2), 'camera pan changes rendered view')

  ! 3. Continuous drift over time changes cloud positions smoothly (non-static sky).
  call sky_step(s1, 40.0_dp)
  call sky_render_rgb(s1, DISPLAY_OLED, rgb2, W, H, max_steps=24)
  diff_sum = sum(abs(rgb2(:, :, 1:(3*H)/4) - rgb1(:, :, 1:(3*H)/4)))
  call expect(diff_sum > 20000, 'clouds visibly drift and evolve over 40s simulated time')

  ! 4. Sky vs coastal horizon contrast: upper sky is bright blue/white, lower bluff is darker.
  top_lum = sum(rgb1(:, :, 1:H/3)) / (3 * W * (H / 3))
  bot_lum = sum(rgb1(:, :, H - 6:H)) / (3 * W * 7)
  call expect(top_lum > bot_lum + 30 .and. top_lum > 80, &
       'coastal sky is distinctly brighter than grounded lower bluff horizon')

  ! 5. All 3 cloud families and all 5 times of day remain finite and bounded [0..255].
  do ct = 1, SKY_NUM_CLOUD_TYPES
    call expect(len_trim(sky_cloud_type_name(ct)) > 0, 'cloud family has non-empty label')
    do td = 1, SKY_NUM_TODS
      call expect(len_trim(sky_tod_name(td)) > 0, 'time-of-day preset has non-empty label')
      call sky_init(s1, 77_i64, cloud_type=ct, tod=td)
      call sky_step(s1, 12.0_dp)
      call sky_render_rgb(s1, DISPLAY_OLED, rgb1, 64, 40, max_steps=20)
      call expect(minval(rgb1(:, 1:64, 1:40)) >= 0 .and. maxval(rgb1(:, 1:64, 1:40)) <= 255 .and. &
           maxval(rgb1(:, 1:64, 1:40)) > 60, 'sky RGB bounded and luminous across all families/ToDs')
    end do
  end do

  ! 6. Golden hour is warmer (higher R/B ratio) than Midday sky, and cycling wraps cleanly.
  call sky_init(s1, 2026_i64, cloud_type=SKY_CLOUD_HUMILIS, tod=SKY_TOD_NOON)
  call sky_render_rgb(s1, DISPLAY_OLED, rgb1, 64, 40, max_steps=20)
  call sky_set_time_of_day(s1, SKY_TOD_GOLDEN)
  call sky_render_rgb(s1, DISPLAY_OLED, rgb2, 64, 40, max_steps=20)
  call expect(real(sum(rgb2(1, 1:64, 1:25)), dp) * real(sum(rgb1(3, 1:64, 1:25)), dp) > &
              real(sum(rgb1(1, 1:64, 1:25)), dp) * real(sum(rgb2(3, 1:64, 1:25)), dp), &
       'Golden Hour sky has warmer R/B chromaticity than Midday')

  call sky_cycle_time_of_day(s1)
  call expect(s1%tod_preset == SKY_TOD_DUSK, 'sky_cycle_time_of_day advances Golden -> Dusk')
  call sky_cycle_cloud_type(s1)
  call expect(s1%cloud_type == SKY_CLOUD_CUMULUS_CIRRUS, 'sky_cycle_cloud_type advances Humilis -> Cumulus & Cirrus')

  ! 7. Scalar fallback path for Braille/plain terminals is finite and bounded in [0, 1].
  call sky_render_scalar(s1, fld, W, H, max_steps=18)
  call expect(all(ieee_is_finite(fld)) .and. minval(fld) >= 0.0_sp .and. maxval(fld) <= 1.0_sp, &
       'sky_render_scalar produces finite [0, 1] field')

  deallocate(rgb1, rgb2, fld)

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_sky: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_sky: all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_sky
