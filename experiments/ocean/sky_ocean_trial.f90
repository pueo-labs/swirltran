!> Paired fixed-clock CPU cost and coherence trial for #141:
!> (1) Compares Open Ocean standalone (built-in 64x16 marine cloud LUT) vs Open Ocean
!>     driven by Cloud Watching's 48x12 volumetric directional cache (ext_light) at
!>     identical sun direction, seed, and simulation clock.
!> (2) Measures Northern Lights (swirltran_nightsky) frame cost before/after the shared
!>     directional aurora+moonlight LUT (24 steps uncoupled water march vs 28/36 steps LUT).
program sky_ocean_trial
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_palette, only: DISPLAY_OLED
  use swirltran_light_field, only: light_field_t
  use swirltran_sky, only: sky_sim_t, sky_init, sky_build_light_field, &
       SKY_CLOUD_HUMILIS, SKY_TOD_GOLDEN, SKY_TOD_NOON, SKY_TOD_DUSK, SKY_SCENE_COAST
  use swirltran_ocean, only: ocean_sim_t, ocean_init, ocean_render_rgb, ocean_render_scalar, &
       OCEAN_SEA_CALM, OCEAN_LIGHT_GOLDEN, OCEAN_LIGHT_NOON, OCEAN_LIGHT_DUSK
  use swirltran_nightsky, only: nightsky_sim_t, nightsky_init, nightsky_render_rgb, &
       NIGHT_AURORA_CURTAINS, NIGHT_MOOD_MOONLIT, NIGHT_SCENE_FJORD
  implicit none

  integer, parameter :: W = 160, H = 90, NFRAMES = 40
  integer, parameter :: TODS(3)  = [SKY_TOD_GOLDEN, SKY_TOD_NOON, SKY_TOD_DUSK]
  integer, parameter :: OLTS(3)  = [OCEAN_LIGHT_GOLDEN, OCEAN_LIGHT_NOON, OCEAN_LIGHT_DUSK]
  real(sp), parameter :: EL_D(3) = [6.2_sp, 36.0_sp, 2.5_sp]
  real(sp), parameter :: AZ_D(3) = [-16.0_sp, -20.0_sp, -18.0_sp]
  character(len=12), parameter :: NAMES(3) = ['Golden      ', 'Noon        ', 'Dusk        ']

  type(sky_sim_t) :: sky_s
  type(ocean_sim_t) :: oc_s
  type(nightsky_sim_t) :: ns_s
  type(light_field_t) :: sky_lf
  integer, allocatable :: rgb_a(:, :, :), rgb_b(:, :, :)
  real(sp) :: hz_s(1, 1), sea_s(1, 1), max_hz_err
  real(dp) :: t_oc(NFRAMES), t_lf(NFRAMES), t_coup(NFRAMES), t_tot(NFRAMES), t_ns(NFRAMES)
  real(dp) :: dt_ms, diff_mean
  integer(i64) :: t0, t1, t2, rate
  integer :: sc, f, p95_idx, nst, ti
  integer, parameter :: NS_STEPS(3) = [24, 28, 36]
  real(sp), parameter :: DEG2RAD = acos(-1.0_sp) / 180.0_sp

  call system_clock(count_rate=rate)
  if (rate <= 0_i64) error stop 'system clock unavailable'
  p95_idx = max(1, min(NFRAMES, int(ceiling(0.95_dp * real(NFRAMES, dp)))))

  allocate(rgb_a(3, W, H), rgb_b(3, W, H))

  write(*, '(a)') '# Paired sky -> ocean light field comparison (160x90 RGB, 36 steps, matched sun & clock)'
  write(*, '(a)') 'scene,ocean_mean_ms,ocean_p95_ms,sky_lf_mean_ms,' // &
       'ocean_ext_mean_ms,combined_mean_ms,combined_p95_ms,mean_rgb_diff,hz_err'

  do sc = 1, 3
    call sky_init(sky_s, 2026_i64, SKY_CLOUD_HUMILIS, TODS(sc), SKY_SCENE_COAST)
    ! Align sky sun direction identically to Open Ocean's preset sun direction.
    sky_s%sun_elev_deg = EL_D(sc)
    sky_s%sun_az_deg   = AZ_D(sc)
    call ocean_init(oc_s, 2026_i64, OCEAN_SEA_CALM, OLTS(sc))

    ! Warmup frame (excluded from timing).
    sky_s%sim_time_s = 282.0_dp
    oc_s%sim_time_s  = 282.0_dp
    call sky_build_light_field(sky_s, sky_lf, max_steps=36)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_a, W, H, max_steps=36)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_b, W, H, max_steps=36, ext_light=sky_lf)

    diff_mean = 0.0_dp
    do f = 1, NFRAMES
      sky_s%sim_time_s = 282.0_dp + real(f - 1, dp) * 0.2_dp
      oc_s%sim_time_s  = sky_s%sim_time_s

      call system_clock(t0)
      call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_a, W, H, max_steps=36)
      call system_clock(t1)
      dt_ms = 1000.0_dp * real(t1 - t0, dp) / real(rate, dp)
      call insert_sorted(t_oc, f, dt_ms)

      call system_clock(t0)
      call sky_build_light_field(sky_s, sky_lf, max_steps=36)
      call system_clock(t1)
      call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_b, W, H, max_steps=36, ext_light=sky_lf)
      call system_clock(t2)

      call insert_sorted(t_lf,   f, 1000.0_dp * real(t1 - t0, dp) / real(rate, dp))
      call insert_sorted(t_coup, f, 1000.0_dp * real(t2 - t1, dp) / real(rate, dp))
      call insert_sorted(t_tot,  f, 1000.0_dp * real(t2 - t0, dp) / real(rate, dp))

      diff_mean = diff_mean + real(sum(abs(rgb_b(:, :, H/2 + 1:H) - rgb_a(:, :, H/2 + 1:H))), dp) / &
                              real(3 * W * (H / 2), dp)
    end do
    diff_mean = diff_mean / real(NFRAMES, dp)

    ! Measure grazing horizon seam at matched sun azimuth.
    oc_s%cam_yaw = AZ_D(sc) * DEG2RAD
    oc_s%cam_pitch = 0.0_sp
    call ocean_render_scalar(oc_s, hz_s, 1, 1, max_steps=36, ext_light=sky_lf)
    oc_s%cam_pitch = -1.0e-6_sp
    call ocean_render_scalar(oc_s, sea_s, 1, 1, max_steps=36, ext_light=sky_lf)
    max_hz_err = abs(hz_s(1, 1) - sea_s(1, 1))

    write(*, '(a,a,f0.3,a,f0.3,a,f0.3,a,f0.3,a,f0.3,a,f0.3,a,f0.2,a,es9.2)') &
         trim(NAMES(sc)), ',', &
         sum(t_oc) / NFRAMES, ',', t_oc(p95_idx), ',', &
         sum(t_lf) / NFRAMES, ',', &
         sum(t_coup) / NFRAMES, ',', &
         sum(t_tot) / NFRAMES, ',', t_tot(p95_idx), ',', &
         diff_mean, ',', max_hz_err
  end do

  write(*, '(a)') '# Nightsky fjord reflection timing (160x90 RGB, 40 frames, Moonlit Fjord, Dancing Curtains)'
  write(*, '(a)') 'steps,mode,mean_ms,p95_ms'
  do ti = 1, 3
    nst = NS_STEPS(ti)
    call nightsky_init(ns_s, 2026_i64, NIGHT_AURORA_CURTAINS, NIGHT_MOOD_MOONLIT, NIGHT_SCENE_FJORD)
    ns_s%cam_pitch = 0.08_sp
    ns_s%sim_time_s = 1.0_dp
    call nightsky_render_rgb(ns_s, DISPLAY_OLED, rgb_a, W, H, max_steps=nst)
    do f = 1, NFRAMES
      ns_s%sim_time_s = 1.0_dp + real(f - 1, dp) * 0.25_dp
      call system_clock(t0)
      call nightsky_render_rgb(ns_s, DISPLAY_OLED, rgb_a, W, H, max_steps=nst)
      call system_clock(t1)
      dt_ms = 1000.0_dp * real(t1 - t0, dp) / real(rate, dp)
      call insert_sorted(t_ns, f, dt_ms)
    end do
    if (nst <= 24) then
      write(*, '(i0,a,f0.3,a,f0.3)') nst, ',uncoupled_water_march,', sum(t_ns) / NFRAMES, ',', t_ns(p95_idx)
    else
      write(*, '(i0,a,f0.3,a,f0.3)') nst, ',coupled_aurora_lut,', sum(t_ns) / NFRAMES, ',', t_ns(p95_idx)
    end if
  end do

  deallocate(rgb_a, rgb_b)

contains

  pure subroutine insert_sorted(arr, n, val)
    real(dp), intent(inout) :: arr(:)
    integer, intent(in) :: n
    real(dp), intent(in) :: val
    integer :: i, j

    j = n
    do while (j > 1)
      i = j - 1
      if (arr(i) <= val) exit
      arr(j) = arr(i)
      j = i
    end do
    arr(j) = val
  end subroutine insert_sorted

end program sky_ocean_trial
