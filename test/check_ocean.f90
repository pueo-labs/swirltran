!> Wave 96 verification suite (#55) for Open-Ocean Dispersive Swell (swirltran_ocean).
!> Verifies bit-exact playback determinism, zero sim_time_s advance on pan,
!> animated deep-water dispersive wave motion, golden vs moonrise chromaticity,
!> bounded RGB across all 3 sea states x 4 lighting moods, and [0, 1] scalar fallback.
program check_ocean
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_palette, only: DISPLAY_OLED
  use swirltran_ocean, only: ocean_sim_t, ocean_init, ocean_step, ocean_pan, &
       ocean_cycle_sea, ocean_cycle_light, ocean_sea_name, ocean_light_name, &
       ocean_render_rgb, ocean_render_scalar, ocean_sample_sky, &
       OCEAN_SEA_CALM, OCEAN_SEA_SWELL, OCEAN_SEA_STORM, OCEAN_NUM_SEAS, &
       OCEAN_LIGHT_GOLDEN, OCEAN_LIGHT_MOON, OCEAN_NUM_LIGHTS
  implicit none

  integer, parameter :: W = 96, H = 54
  type(ocean_sim_t) :: s1, s2
  integer, allocatable :: rgb1(:, :, :), rgb2(:, :, :)
  real(sp), allocatable :: fld(:, :)
  integer :: failures, k, ss, lt
  real(dp) :: t_before

  failures = 0
  allocate(rgb1(3, W, H), rgb2(3, W, H), fld(W, H))

  ! 1. Bit-exact playback determinism (1x vs 10x at equal sim_time_s).
  call ocean_init(s1, 2026_i64, sea_state=OCEAN_SEA_SWELL, light_id=OCEAN_LIGHT_GOLDEN)
  call ocean_init(s2, 2026_i64, sea_state=OCEAN_SEA_SWELL, light_id=OCEAN_LIGHT_GOLDEN)
  s1%playback_speed = 1.0_sp
  s2%playback_speed = 10.0_sp
  do k = 1, 50
    call ocean_step(s1, 0.1_dp)
  end do
  do k = 1, 5
    call ocean_step(s2, 0.1_dp)
  end do
  call expect(abs(s1%sim_time_s - s2%sim_time_s) < 1.0e-12_dp, &
       '1x and 10x ocean playback reach identical sim_time_s')
  call ocean_render_rgb(s1, DISPLAY_OLED, rgb1, W, H, max_steps=28)
  call ocean_render_rgb(s2, DISPLAY_OLED, rgb2, W, H, max_steps=28)
  call expect(all(rgb1 == rgb2), '1x and 10x ocean playback produce bit-identical RGB')

  ! 2. Camera pan/tilt never advances sim_time_s.
  t_before = s2%sim_time_s
  call ocean_pan(s2, 0.28_sp, 0.08_sp)
  call expect(transfer(s2%sim_time_s, 0_i64) == transfer(t_before, 0_i64), 'ocean_pan never advances sim_time_s')
  call ocean_render_rgb(s2, DISPLAY_OLED, rgb2, W, H, max_steps=28)
  call expect(any(rgb1 /= rgb2), 'ocean_pan changes rendered view')

  ! 3. Dispersive swells visibly propagate over time across the ocean surface.
  call ocean_step(s1, 2.5_dp)
  call ocean_render_rgb(s1, DISPLAY_OLED, rgb2, W, H, max_steps=28)
  call expect(sum(abs(rgb2(:, :, H/2:H) - rgb1(:, :, H/2:H))) > 12000, &
       'dispersive ocean swells visibly roll across lower half of frame')

  ! 4. All 3 sea states x 4 lighting moods remain finite and bounded [0..255].
  do ss = 1, OCEAN_NUM_SEAS
    call expect(len_trim(ocean_sea_name(ss)) > 0, 'sea state has non-empty label')
    do lt = 1, OCEAN_NUM_LIGHTS
      call expect(len_trim(ocean_light_name(lt)) > 0, 'lighting mood has non-empty label')
      call ocean_init(s1, 77_i64, sea_state=ss, light_id=lt)
      call ocean_step(s1, 1.5_dp)
      call ocean_render_rgb(s1, DISPLAY_OLED, rgb1, 64, 40, max_steps=24)
      call expect(minval(rgb1(:, 1:64, 1:40)) >= 0 .and. maxval(rgb1(:, 1:64, 1:40)) <= 255 .and. &
           maxval(rgb1(:, 1:64, 1:40)) > 40, 'ocean RGB bounded and luminous across all presets')
    end do
  end do

  ! 5. Golden Sunset has warmer R/B chromaticity than Silver Moonrise; cycling wraps cleanly.
  call ocean_init(s1, 2026_i64, sea_state=OCEAN_SEA_SWELL, light_id=OCEAN_LIGHT_GOLDEN)
  call ocean_render_rgb(s1, DISPLAY_OLED, rgb1, 64, 40, max_steps=24)
  call ocean_cycle_light(s1)
  call expect(s1%light_id == OCEAN_LIGHT_MOON, 'ocean_cycle_light advances Golden -> Moonrise')
  call ocean_render_rgb(s1, DISPLAY_OLED, rgb2, 64, 40, max_steps=24)
  call expect(real(sum(rgb1(1, 1:64, 1:40)), dp) * real(sum(rgb2(3, 1:64, 1:40)), dp) > &
              real(sum(rgb2(1, 1:64, 1:40)), dp) * real(sum(rgb1(3, 1:64, 1:40)), dp), &
       'Golden Sunset ocean has warmer R/B chromaticity than Silver Moonrise')

  call ocean_cycle_sea(s1)
  call expect(s1%sea_state == OCEAN_SEA_STORM, 'ocean_cycle_sea advances Swell -> Storm')

  ! 6. Scalar fallback is finite in [0, 1].
  call ocean_render_scalar(s1, fld, W, H, max_steps=24)
  call expect(all(ieee_is_finite(fld)) .and. minval(fld) >= 0.0_sp .and. maxval(fld) <= 1.0_sp, &
       'ocean_render_scalar produces finite [0, 1] field')

  call check_marine_light()

  deallocate(rgb1, rgb2, fld)

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_ocean: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_ocean: all passed'

contains

  subroutine check_marine_light()
    type(ocean_sim_t) :: sim
    real(sp), parameter :: deg = acos(-1.0_sp) / 180.0_sp
    real(sp), parameter :: az = -16.0_sp * deg, el = 6.2_sp * deg
    real(sp) :: sun(3), sky(3), reflected(3), direct, clear, horizon(1, 1), sea(1, 1)
    real(sp) :: previous, change, off_axis(3)
    integer :: i, mood, sea_id
    integer, allocatable :: base(:, :, :), lit(:, :, :)

    call ocean_init(sim, 2026_i64, OCEAN_SEA_CALM, OCEAN_LIGHT_GOLDEN)
    sun = [cos(el) * sin(az), sin(el), cos(el) * cos(az)]
    call ocean_sample_sky(sim, sun, sky, reflected, clear)
    sim%sim_time_s = 289.0_dp
    call ocean_sample_sky(sim, sun, sky, reflected, direct)
    call expect(clear > 0.92_sp .and. direct > 0.40_sp .and. direct < 0.50_sp, &
         'marine cloud crossing dims the source without removing the entire sky')
    call expect(maxval(abs(sky - reflected - 7.5_sp * direct * [2.25_sp, 0.94_sp, 0.30_sp])) < 0.0001_sp, &
         'sky contains one attenuated sun disk and the reflected environment contains none')
    off_axis = [0.0_sp, 0.6_sp, 0.8_sp]
    call ocean_sample_sky(sim, off_axis, sky, reflected, previous)
    call expect(maxval(abs(sky - reflected)) < 1.0e-6_sp .and. abs(previous - direct) < 1.0e-6_sp, &
         'off-axis sky and reflected radiance coincide with one world-space source')
    change = 0.0_sp
    do i = 1, 150
      sim%sim_time_s = 289.0_dp + real(i, dp) / 10.0_dp
      call ocean_sample_sky(sim, sun, sky, reflected, direct)
      change = max(change, abs(direct - previous))
      previous = direct
    end do
    call expect(change < 0.001_sp .and. change > 0.000001_sp, 'smooth 15-second cloud transmission sequence')

    ! 24 and 25 select the same twelve march intervals. Geometry is unchanged.
    allocate(base(3, 160, 90), lit(3, 160, 90))
    do sea_id = OCEAN_SEA_CALM, OCEAN_SEA_STORM
      call ocean_init(sim, 2026_i64, sea_id, OCEAN_LIGHT_GOLDEN)
      sim%sim_time_s = 289.0_dp
      call ocean_render_rgb(sim, DISPLAY_OLED, base, 160, 90, 24)
      call ocean_render_rgb(sim, DISPLAY_OLED, lit, 160, 90, 25)
      call expect(sum(base(:, 30:75, 51:73) - lit(:, 30:75, 51:73)) > 20000, &
           'occluded sun dims water in the glitter path across all sea states')
      call ocean_pan(sim, 0.27_sp, -0.11_sp)
      call ocean_render_rgb(sim, DISPLAY_OLED, base, 160, 90, 25)
      sim%cam_yaw = 0.0_sp; sim%cam_pitch = -0.06_sp
      call ocean_render_rgb(sim, DISPLAY_OLED, base, 160, 90, 25)
      call expect(all(lit == base), 'skipping presentations or panning away cannot change the light field')
    end do
    do mood = 1, OCEAN_NUM_LIGHTS
      call ocean_init(sim, 2026_i64, OCEAN_SEA_CALM, mood)
      call ocean_sample_sky(sim, [0.0_sp, 1.0_sp, 0.0_sp], sky, reflected, direct)
      call expect(all(ieee_is_finite(sky)) .and. all(ieee_is_finite(reflected)), 'zenith has finite radiance')
      sim%cam_yaw = az
      sim%cam_pitch = 0.0_sp
      call ocean_render_scalar(sim, horizon, 1, 1, 36)
      sim%cam_pitch = -1.0e-6_sp
      call ocean_render_scalar(sim, sea, 1, 1, 36)
      call expect(abs(horizon(1, 1) - sea(1, 1)) < 1.0e-5_sp, 'grazing water meets directional horizon radiance')
    end do
  end subroutine check_marine_light

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_ocean
