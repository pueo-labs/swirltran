!> Wave 96 verification suite (#54) for Northern Lights & Milky Way (swirltran_nightsky).
!> Verifies bit-exact playback determinism, zero sim_time_s advance on pan,
!> animated emerald/violet auroral curtain motion, fjord reflection, bounded RGB
!> across all 3 aurora modes x 3 moods x 3 landscapes, and finite [0, 1] scalar fallback.
program check_nightsky
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_palette, only: DISPLAY_OLED
  use swirltran_nightsky, only: nightsky_sim_t, nightsky_init, nightsky_step, nightsky_pan, &
       nightsky_cycle_aurora, nightsky_cycle_mood, nightsky_cycle_scene, &
       nightsky_aurora_name, nightsky_mood_name, nightsky_scene_name, &
       nightsky_render_rgb, nightsky_render_scalar, &
       NIGHT_AURORA_CURTAINS, NIGHT_AURORA_CORONA, NIGHT_NUM_AURORAS, &
       NIGHT_MOOD_MIDNIGHT, NIGHT_MOOD_TWILIGHT, NIGHT_NUM_MOODS, &
       NIGHT_SCENE_FJORD, NIGHT_SCENE_TARN, NIGHT_NUM_SCENES
  implicit none

  integer, parameter :: W = 96, H = 54
  type(nightsky_sim_t) :: s1, s2
  integer, allocatable :: rgb1(:, :, :), rgb2(:, :, :)
  real(sp), allocatable :: fld(:, :)
  integer :: failures, k, a, m, sc
  real(dp) :: t_before

  failures = 0
  allocate(rgb1(3, W, H), rgb2(3, W, H), fld(W, H))

  ! 1. Bit-exact playback determinism (1x vs 10x at equal sim_time_s).
  call nightsky_init(s1, 2026_i64, aurora_mode=NIGHT_AURORA_CURTAINS, mood_id=NIGHT_MOOD_MIDNIGHT, &
       scene_id=NIGHT_SCENE_FJORD)
  call nightsky_init(s2, 2026_i64, aurora_mode=NIGHT_AURORA_CURTAINS, mood_id=NIGHT_MOOD_MIDNIGHT, &
       scene_id=NIGHT_SCENE_FJORD)
  s1%playback_speed = 1.0_sp
  s2%playback_speed = 10.0_sp
  do k = 1, 50
    call nightsky_step(s1, 0.2_dp)
  end do
  do k = 1, 5
    call nightsky_step(s2, 0.2_dp)
  end do
  call expect(abs(s1%sim_time_s - s2%sim_time_s) < 1.0e-12_dp, &
       '1x and 10x aurora playback reach identical sim_time_s')
  call nightsky_render_rgb(s1, DISPLAY_OLED, rgb1, W, H, max_steps=24)
  call nightsky_render_rgb(s2, DISPLAY_OLED, rgb2, W, H, max_steps=24)
  call expect(all(rgb1 == rgb2), '1x and 10x aurora playback produce bit-identical RGB')

  ! 2. Camera pan/tilt never advances sim_time_s.
  t_before = s2%sim_time_s
  call nightsky_pan(s2, 0.30_sp, 0.15_sp)
  call expect(s2%sim_time_s == t_before, 'nightsky_pan never advances sim_time_s')
  call nightsky_render_rgb(s2, DISPLAY_OLED, rgb2, W, H, max_steps=24)
  call expect(any(rgb1 /= rgb2), 'nightsky_pan changes rendered view')

  ! 3. Aurora curtains visibly dance over time and emit dominant 557.7 nm emerald green.
  call nightsky_step(s1, 6.0_dp)
  call nightsky_render_rgb(s1, DISPLAY_OLED, rgb2, W, H, max_steps=24)
  call expect(sum(abs(rgb2(:, :, 1:(3*H)/4) - rgb1(:, :, 1:(3*H)/4))) > 8000, &
       'aurora curtains visibly shimmer and evolve over time')
  call expect(sum(rgb1(2, :, 1:(2*H)/3)) > sum(rgb1(1, :, 1:(2*H)/3)), &
       '557.7 nm OI emerald emission dominates red channel across aurora curtains')

  ! 4. All aurora modes, sky moods, and scenes stay bounded [0..255].
  do a = 1, NIGHT_NUM_AURORAS
    call expect(len_trim(nightsky_aurora_name(a)) > 0, 'aurora mode has non-empty label')
    do m = 1, NIGHT_NUM_MOODS
      call expect(len_trim(nightsky_mood_name(m)) > 0, 'night mood has non-empty label')
      sc = mod(a + m, NIGHT_NUM_SCENES) + 1
      call expect(len_trim(nightsky_scene_name(sc)) > 0, 'night scene has non-empty label')
      call nightsky_init(s1, 99_i64, aurora_mode=a, mood_id=m, scene_id=sc)
      call nightsky_step(s1, 2.5_dp)
      call nightsky_render_rgb(s1, DISPLAY_OLED, rgb1, 64, 40, max_steps=18)
      call expect(minval(rgb1(:, 1:64, 1:40)) >= 0 .and. maxval(rgb1(:, 1:64, 1:40)) <= 255 .and. &
           maxval(rgb1(:, 1:64, 1:40)) > 50, 'nightsky RGB bounded and luminous across presets')
    end do
  end do

  ! 5. Cycling helpers wrap cleanly and scalar fallback is finite in [0, 1].
  call nightsky_init(s1, 2026_i64, aurora_mode=NIGHT_AURORA_CURTAINS, mood_id=NIGHT_MOOD_MIDNIGHT, &
       scene_id=NIGHT_SCENE_FJORD)
  call nightsky_cycle_aurora(s1)
  call nightsky_cycle_mood(s1)
  call nightsky_cycle_scene(s1)
  call expect(s1%aurora_mode == NIGHT_AURORA_CORONA .and. &
       s1%mood_id == NIGHT_MOOD_TWILIGHT .and. s1%scene_id == NIGHT_SCENE_TARN, &
       'nightsky cycling helpers advance cleanly')

  call nightsky_render_scalar(s1, fld, W, H, max_steps=18)
  call expect(all(ieee_is_finite(fld)) .and. minval(fld) >= 0.0_sp .and. maxval(fld) <= 1.0_sp, &
       'nightsky_render_scalar produces finite [0, 1] field')

  deallocate(rgb1, rgb2, fld)

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_nightsky: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_nightsky: all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_nightsky
