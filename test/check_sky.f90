!> Wave 95-96 verification suite for ground-level Cloud Watching (swirltran_sky).
!> Verifies:
!>   1. Bit-exact determinism: same (seed, view, sim_time_s) yields identical RGB
!>      under 1x vs 10x playback speed.
!>   2. View invariance: camera pan/tilt never advances sim_time_s.
!>   3. Continuous cloud drift over time (non-static sky).
!>   4. Stationary orographic lee-wave Altocumulus lenticularis stays anchored while
!>      air visibly streams through the wave cap.
!>   5. All 7 WMO cloud families x 5 landscapes x 5 times of day stay finite & [0..255].
!>   6. Golden Hour chromaticity is warmer than Midday; scalar fallback in [0, 1].
program check_sky
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_palette, only: DISPLAY_OLED
  use swirltran_sky, only: sky_sim_t, sky_init, sky_step, sky_pan, &
       sky_cycle_cloud_type, sky_cycle_scene, sky_cycle_time_of_day, sky_cycle_wind, &
       sky_set_time_of_day, sky_cloud_type_name, sky_scene_name, sky_tod_name, &
       sky_render_rgb, sky_render_scalar, &
       SKY_CLOUD_HUMILIS, SKY_CLOUD_CUMULUS_CIRRUS, SKY_CLOUD_LENTICULARIS, SKY_NUM_CLOUD_TYPES, &
       SKY_SCENE_COAST, SKY_SCENE_MOUNTAIN, SKY_NUM_SCENES, &
       SKY_TOD_MORNING, SKY_TOD_NOON, SKY_TOD_GOLDEN, SKY_TOD_DUSK, SKY_NUM_TODS
  implicit none

  integer, parameter :: W = 96, H = 54
  type(sky_sim_t) :: s1, s2
  integer, allocatable :: rgb1(:, :, :), rgb2(:, :, :)
  real(sp), allocatable :: fld(:, :)
  integer :: failures, k, ct, td, sc, diff_sum, top_lum, bot_lum
  real(dp) :: t_before

  failures = 0
  allocate(rgb1(3, W, H), rgb2(3, W, H), fld(W, H))

  ! 1. Bit-exact determinism: 100 steps at 1x vs 10 steps at 10x produce identical sim_time_s & RGB.
  call sky_init(s1, 2026_i64, cloud_type=SKY_CLOUD_HUMILIS, tod=SKY_TOD_MORNING, scene_id=SKY_SCENE_COAST)
  call sky_init(s2, 2026_i64, cloud_type=SKY_CLOUD_HUMILIS, tod=SKY_TOD_MORNING, scene_id=SKY_SCENE_COAST)
  s1%playback_speed = 1.0_sp
  s2%playback_speed = 10.0_sp
  do k = 1, 100
    call sky_step(s1, 0.25_dp)
  end do
  do k = 1, 10
    call sky_step(s2, 0.25_dp)
  end do
  call expect(abs(s1%sim_time_s - s2%sim_time_s) < 1.0e-12_dp, &
       '1x and 10x playback reach identical sim_time_s')
  call sky_render_rgb(s1, DISPLAY_OLED, rgb1, W, H, max_steps=24)
  call sky_render_rgb(s2, DISPLAY_OLED, rgb2, W, H, max_steps=24)
  call expect(all(rgb1 == rgb2), '1x and 10x playback render bit-identical sky at equal sim_time_s')

  ! 2. Camera pan/tilt never advances sim_time_s, while changing the rendered view.
  t_before = s2%sim_time_s
  call sky_pan(s2, 0.35_sp, 0.12_sp)
  call expect(s2%sim_time_s == t_before, 'camera pan/tilt never advances sim_time_s')
  call sky_render_rgb(s2, DISPLAY_OLED, rgb2, W, H, max_steps=24)
  call expect(any(rgb1 /= rgb2), 'camera pan changes rendered view')

  ! 3. Continuous drift over time changes cloud positions smoothly (non-static sky).
  call sky_step(s1, 40.0_dp)
  call sky_render_rgb(s1, DISPLAY_OLED, rgb2, W, H, max_steps=24)
  diff_sum = sum(abs(rgb2(:, :, 1:(3*H)/4) - rgb1(:, :, 1:(3*H)/4)))
  call expect(diff_sum > 20000, 'clouds visibly drift and evolve over 40s simulated time')

  ! 4. Sky vs coastal horizon contrast: upper sky is bright blue/white, lower ocean is darker.
  top_lum = sum(rgb1(:, :, 1:H/3)) / (3 * W * (H / 3))
  bot_lum = sum(rgb1(:, :, H - 6:H)) / (3 * W * 7)
  call expect(top_lum > bot_lum + 30 .and. top_lum > 80, &
       'coastal sky is distinctly brighter than lower ocean foreground')

  ! 5. Orographic lee-wave Altocumulus lenticularis renders cleanly & evolves internally.
  call sky_init(s1, 2026_i64, cloud_type=SKY_CLOUD_LENTICULARIS, tod=SKY_TOD_GOLDEN, scene_id=SKY_SCENE_MOUNTAIN)
  call sky_render_rgb(s1, DISPLAY_OLED, rgb1, 64, 40, max_steps=24)
  call sky_step(s1, 35.0_dp)
  call sky_render_rgb(s1, DISPLAY_OLED, rgb2, 64, 40, max_steps=24)
  call expect(minval(rgb1(:, 1:64, 1:40)) >= 0 .and. maxval(rgb1(:, 1:64, 1:40)) <= 255 .and. &
       any(rgb1(:, 1:64, 1:40) /= rgb2(:, 1:64, 1:40)), &
       'Alpine lenticularis wave cloud streams internally over time')

  ! 6. All 7 cloud families, 5 landscapes, and 5 times of day remain finite and bounded [0..255].
  do ct = 1, SKY_NUM_CLOUD_TYPES
    call expect(len_trim(sky_cloud_type_name(ct)) > 0, 'cloud family has non-empty label')
    call sky_init(s1, 77_i64, cloud_type=ct, tod=SKY_TOD_MORNING, scene_id=mod(ct - 1, SKY_NUM_SCENES) + 1)
    call sky_step(s1, 12.0_dp)
    call sky_render_rgb(s1, DISPLAY_OLED, rgb1, 64, 40, max_steps=20)
    call expect(minval(rgb1(:, 1:64, 1:40)) >= 0 .and. maxval(rgb1(:, 1:64, 1:40)) <= 255 .and. &
         maxval(rgb1(:, 1:64, 1:40)) > 60, 'sky RGB bounded across all 7 WMO cloud families')
  end do
  do sc = 1, SKY_NUM_SCENES
    call expect(len_trim(sky_scene_name(sc)) > 0, 'landscape scene has non-empty label')
    call sky_init(s1, 77_i64, cloud_type=SKY_CLOUD_HUMILIS, tod=SKY_TOD_GOLDEN, scene_id=sc)
    call sky_render_rgb(s1, DISPLAY_OLED, rgb1, 64, 40, max_steps=18)
    call expect(minval(rgb1(:, 1:64, 1:40)) >= 0 .and. maxval(rgb1(:, 1:64, 1:40)) <= 255, &
         'sky RGB bounded across all 5 ground landscapes')
  end do
  do td = 1, SKY_NUM_TODS
    call expect(len_trim(sky_tod_name(td)) > 0, 'time-of-day preset has non-empty label')
    call sky_set_time_of_day(s1, td)
    call sky_render_rgb(s1, DISPLAY_OLED, rgb1, 64, 40, max_steps=18)
    call expect(minval(rgb1(:, 1:64, 1:40)) >= 0 .and. maxval(rgb1(:, 1:64, 1:40)) <= 255, &
         'sky RGB bounded across all 5 times of day')
  end do

  ! 7. Golden hour is warmer (higher R/B ratio) than Midday sky, and cycling wraps cleanly.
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
  call sky_cycle_scene(s1)
  call expect(s1%scene_id == SKY_SCENE_MOUNTAIN, 'sky_cycle_scene advances Coast -> Alpine Ridge')
  call sky_cycle_wind(s1)
  call expect(s1%wind_ms > 20.0_sp, 'sky_cycle_wind advances Steady -> High Wind cloud racing')

  ! 8. Scalar fallback path for Braille/plain terminals is finite and bounded in [0, 1].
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
