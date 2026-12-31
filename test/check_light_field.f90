!> Verification suite for the shared directional sky-and-water light field (#141).
!> Covers mathematical invariants of swirltran_light_field, cross-world sky -> ocean
!> coupled lighting coherence, planted negative controls, and nightsky aurora+moonlight
!> light-field coupling across balanced+ and low-quality tiers.
program check_light_field
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_palette, only: DISPLAY_OLED
  use swirltran_light_field, only: LF_MAX_EL, light_field_t, &
       light_field_reset, light_field_dir, light_field_sample, &
       light_field_sample_horizon, light_field_integrate_fill, light_field_is_valid
  use swirltran_sky, only: sky_sim_t, sky_init, sky_pan, sky_step, &
       sky_render_rgb, sky_build_light_field, sky_sample_light_field, &
       SKY_CLOUD_HUMILIS, SKY_CLOUD_STRATOCUMULUS, &
       SKY_TOD_NOON, SKY_TOD_GOLDEN, SKY_TOD_DUSK, &
       SKY_SCENE_COAST, SKY_SCENE_MOUNTAIN, SKY_SCENE_TROPICAL, SKY_SCENE_DESERT
  use swirltran_ocean, only: ocean_sim_t, ocean_init, ocean_step, &
       ocean_render_rgb, ocean_render_scalar, ocean_build_light_field, &
       OCEAN_SEA_CALM, OCEAN_SEA_SWELL, OCEAN_SEA_STORM, &
       OCEAN_LIGHT_GOLDEN, OCEAN_LIGHT_NOON, OCEAN_LIGHT_DUSK
  use swirltran_nightsky, only: nightsky_sim_t, nightsky_init, nightsky_pan, nightsky_step, &
       nightsky_render_rgb, nightsky_build_light_field, nightsky_sample_light_field, &
       NIGHT_AURORA_ARC, NIGHT_AURORA_CURTAINS, NIGHT_AURORA_CORONA, &
       NIGHT_MOOD_MIDNIGHT, NIGHT_MOOD_MOONLIT, &
       NIGHT_SCENE_FJORD, NIGHT_SCENE_RIDGE
  implicit none

  integer :: failures

  failures = 0

  call test_light_field_math()
  call test_diffuse_reconstruction()
  call test_sky_ocean_coupling()
  call test_negative_controls()
  call test_nightsky_coupling()
  call test_horizon_silhouette_coherence()

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_light_field: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_light_field: all passed'

contains

  ! Independent reference for E/pi. Sample physical rays halfway between
  ! azimuth nodes. Three Gauss points per band integrate the quartic in u.
  pure function sampled_fill(lf) result(fill)
    type(light_field_t), intent(in) :: lf
    real(dp) :: fill(3)
    real(dp), parameter :: nodes(3) = [-sqrt(0.6_dp), 0.0_dp, sqrt(0.6_dp)]
    real(dp), parameter :: weights(3) = [5.0_dp, 8.0_dp, 5.0_dp] / 9.0_dp
    real(dp) :: half_step, u, azimuth, radius
    real(sp) :: rgb(3)
    integer :: i, j, q

    fill = 0.0_dp
    half_step = 0.5_dp / (lf%n_el - 1)
    do j = 1, lf%n_el - 1
      do q = 1, 3
        u = (2*j - 1 + nodes(q)) * half_step
        radius = sqrt(1.0_dp - u**4)
        do i = 1, lf%n_az
          azimuth = acos(-1.0_dp) * ((2*i - 1.0_dp)/lf%n_az - 1.0_dp)
          call light_field_sample(lf, real(radius*sin(azimuth), sp), real(u*u, sp), &
               real(radius*cos(azimuth), sp), rgb(1), rgb(2), rgb(3))
          fill = fill + weights(q) * u**3 * real(rgb, dp)
        end do
      end do
    end do
    fill = fill * (4.0_dp * half_step / lf%n_az)
  end function sampled_fill

  subroutine test_diffuse_reconstruction()
    type(light_field_t) :: lf
    type(sky_sim_t) :: sky
    type(ocean_sim_t) :: ocean
    type(nightsky_sim_t) :: night
    real(sp) :: fill(3), u
    real(dp) :: errors(3)
    integer :: n, j

    ! Linear ramps in the sampler's coordinate u = sqrt(y). Even the
    ! smallest supported table must include the first band above y=0.
    do n = 2, LF_MAX_EL
      call light_field_reset(lf, 7, n, .true.)
      do j = 1, n
        u = real(j-1, sp) / real(n-1, sp)
        lf%env_rgb(1, 1:7, j) = u
        lf%env_rgb(2, 1:7, j) = 1.0_sp - u
      end do
      lf%env_rgb(3, 1, 1) = 1.0_sp
      call light_field_integrate_fill(lf, fill)
      call expect(maxval(abs(fill(1:2) - [0.8_sp, 0.2_sp])) < 2.0e-7_sp, &
           'linear sky ramps integrate to their exact cosine-weighted means')
      call expect(abs(35.0_dp * (n-1)**4 * real(fill(3), dp) - 1.0_dp) < 2.0e-7_dp, &
           'one luminous horizon node contributes through both adjacent azimuth sectors')
    end do

    call sky_init(sky, 2026_i64, SKY_CLOUD_HUMILIS, SKY_TOD_GOLDEN, SKY_SCENE_COAST)
    sky%sim_time_s = 289.0_dp
    call sky_build_light_field(sky, lf, max_steps=36)
    errors(1) = maxval(abs(real(lf%fill, dp) - sampled_fill(lf)))
    call ocean_init(ocean, 2026_i64, OCEAN_SEA_CALM, OCEAN_LIGHT_GOLDEN)
    ocean%sim_time_s = sky%sim_time_s
    call ocean_build_light_field(ocean, lf, max_steps=36)
    errors(2) = maxval(abs(real(lf%fill, dp) - (0.72_dp*real(lf%hz_rgb, dp) + 0.28_dp*sampled_fill(lf))))
    call nightsky_init(night, 2026_i64, NIGHT_AURORA_CURTAINS, NIGHT_MOOD_MOONLIT, NIGHT_SCENE_FJORD)
    night%sim_time_s = 4.0_dp
    call nightsky_build_light_field(night, lf, max_steps=32)
    errors(3) = maxval(abs(real(lf%fill, dp) - sampled_fill(lf)))
    write(*, '(a,3es12.4)') 'Diffuse fill max channel error (sky, ocean, fjord) ', errors
    call expect(all(errors < 1.0e-6_dp), 'ambient fill agrees with independently integrated directional samples')
  end subroutine test_diffuse_reconstruction

  subroutine test_light_field_math()
    type(light_field_t) :: lf, bad
    real(sp) :: dx, dy, dz, r, g, b, r2, g2, b2, fill(3)
    integer :: i, j

    ! 1. Constant radiance field integrates to exact constant fill.
    call light_field_reset(lf, 64, 16, .true.)
    lf%env_rgb(1, 1:64, 1:16) = 0.25_sp
    lf%env_rgb(2, 1:64, 1:16) = 0.50_sp
    lf%env_rgb(3, 1:64, 1:16) = 0.75_sp
    call light_field_integrate_fill(lf, fill)
    lf%fill = fill
    call expect(maxval(abs(fill - [0.25_sp, 0.50_sp, 0.75_sp])) < 1.0e-5_sp, &
         'constant radiance field integrates to exact cosine-weighted diffuse fill')
    call expect(light_field_is_valid(lf), 'constant light field passes validity check')

    ! 2. Linear-in-y radiance L(y) = y integrates to exact (int y^2 dy)/(int y dy) = 2/3.
    do j = 1, 16
      do i = 1, 64
        call light_field_dir(i, j, 64, 16, dx, dy, dz)
        lf%env_rgb(1, i, j) = dy
        lf%env_rgb(2, i, j) = 0.5_sp * dy
        lf%env_rgb(3, i, j) = 0.25_sp * dy
      end do
    end do
    call light_field_integrate_fill(lf, fill)
    call expect(abs(fill(1) - 2.0_sp / 3.0_sp) < 0.008_sp .and. &
         abs(fill(2) - 1.0_sp / 3.0_sp) < 0.005_sp, &
         'cosine-weighted quadrature matches analytic 2/3 integral for L(y)=y')

    ! 3. Exact grid-node recovery, horizon ring identity, +/-pi wrap, and zenith safety.
    do j = 1, 16
      do i = 1, 64
        call light_field_dir(i, j, 64, 16, dx, dy, dz)
        lf%env_rgb(1, i, j) = 0.20_sp + 0.15_sp * dx + 0.30_sp * dy
        lf%env_rgb(2, i, j) = 0.30_sp + 0.10_sp * dz + 0.20_sp * dy
        lf%env_rgb(3, i, j) = 0.40_sp + 0.05_sp * dx + 0.10_sp * dy
      end do
    end do
    call light_field_dir(17, 6, 64, 16, dx, dy, dz)
    call light_field_sample(lf, dx, dy, dz, r, g, b)
    call expect(abs(r - lf%env_rgb(1, 17, 6)) < 1.0e-5_sp .and. &
         abs(g - lf%env_rgb(2, 17, 6)) < 1.0e-5_sp .and. &
         abs(b - lf%env_rgb(3, 17, 6)) < 1.0e-5_sp, &
         'light_field_sample recovers exact LUT grid node radiance')

    call light_field_sample(lf, 0.42_sp, 0.0_sp, sqrt(1.0_sp - 0.42_sp**2), r, g, b)
    call light_field_sample_horizon(lf, 0.42_sp, sqrt(1.0_sp - 0.42_sp**2), r2, g2, b2)
    call expect(abs(r - r2) < 1.0e-6_sp .and. abs(g - g2) < 1.0e-6_sp .and. abs(b - b2) < 1.0e-6_sp, &
         'light_field_sample_horizon matches y=0 lookup identically')

    call light_field_sample(lf,  1.0e-5_sp, 0.25_sp, -sqrt(1.0_sp - 0.25_sp**2), r, g, b)
    call light_field_sample(lf, -1.0e-5_sp, 0.25_sp, -sqrt(1.0_sp - 0.25_sp**2), r2, g2, b2)
    call expect(max(abs(r - r2), abs(g - g2), abs(b - b2)) < 1.0e-4_sp, &
         'light_field_sample wraps continuously across +/-pi azimuth seam')

    call light_field_sample(lf, 0.0_sp, 1.0_sp, 0.0_sp, r, g, b)
    call expect(ieee_is_finite(r) .and. ieee_is_finite(g) .and. ieee_is_finite(b), &
         'light_field_sample is finite at exact zenith pole')

    ! 4. Validity gate rejects NaN, negative radiance, and non-unit source vectors.
    bad = lf
    bad%sx = 2.0_sp; bad%sy = 0.0_sp; bad%sz = 0.0_sp
    call expect(.not. light_field_is_valid(bad), 'validity check rejects non-unit source direction')
    bad = lf
    bad%env_rgb(1, 3, 4) = -0.01_sp
    call expect(.not. light_field_is_valid(bad), 'validity check rejects negative LUT radiance')
    bad = lf
    bad%sun_trans = 1.25_sp
    call expect(.not. light_field_is_valid(bad), 'validity check rejects sun_trans > 1')
    bad = lf
    bad%fill(2) = ieee_value(0.0_sp, ieee_quiet_nan)
    call expect(.not. light_field_is_valid(bad), 'validity check rejects NaN diffuse fill')
  end subroutine test_light_field_math

  subroutine test_sky_ocean_coupling()
    type(sky_sim_t) :: sky_s, sky_pan_s
    type(ocean_sim_t) :: oc_s, oc_jump
    type(light_field_t) :: sky_lf, sky_lf_pan, oc_lf
    real(sp), parameter :: deg = acos(-1.0_sp) / 180.0_sp
    real(sp) :: hz_s(1, 1), sea_s(1, 1), sun(3), vis(3), refl(3), env_v(3), fill(3), tr_s
    real(sp) :: tr_min, tr_max, t_clear, t_cloud, lum_sun, lum_opp
    integer, allocatable :: rgb_a(:, :, :), rgb_b(:, :, :)
    integer :: td, i, lum_clear, lum_cloud
    integer, parameter :: tods(3) = [SKY_TOD_GOLDEN, SKY_TOD_NOON, SKY_TOD_DUSK]
    integer, parameter :: olts(3) = [OCEAN_LIGHT_GOLDEN, OCEAN_LIGHT_NOON, OCEAN_LIGHT_DUSK]

    allocate(rgb_a(3, 96, 54), rgb_b(3, 96, 54))

    ! 1. Exact grazing horizon continuity across Golden, Noon, and Dusk when ocean consumes sky_lf.
    do i = 1, 3
      td = tods(i)
      call sky_init(sky_s, 2026_i64, SKY_CLOUD_HUMILIS, td, SKY_SCENE_COAST)
      sky_s%sim_time_s = 12.0_dp
      call sky_build_light_field(sky_s, sky_lf, max_steps=36)
      call expect(light_field_is_valid(sky_lf) .and. sky_lf%coupled, &
           'sky_build_light_field exports a valid coupled light field')

      call ocean_init(oc_s, 2026_i64, OCEAN_SEA_CALM, olts(i))
      oc_s%sim_time_s = 12.0_dp
      oc_s%cam_yaw = sky_s%sun_az_deg * deg
      oc_s%cam_pitch = 0.0_sp
      call ocean_render_scalar(oc_s, hz_s, 1, 1, max_steps=36, ext_light=sky_lf)
      oc_s%cam_pitch = -1.0e-6_sp
      call ocean_render_scalar(oc_s, sea_s, 1, 1, max_steps=36, ext_light=sky_lf)
      call expect(abs(hz_s(1, 1) - sea_s(1, 1)) < 1.0e-5_sp, &
           'sky-coupled ocean grazing water meets directional horizon radiance seamlessly')

      oc_s%cam_pitch = -0.06_sp
      call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=36, ext_light=sky_lf)
      call expect(minval(rgb_a) >= 0 .and. maxval(rgb_a) <= 255 .and. maxval(rgb_a) > 40, &
           'sky-coupled ocean RGB stays bounded and luminous')
    end do

    ! 2. Exported ocean_build_light_field is also valid and matches standalone invariants.
    call ocean_init(oc_s, 2026_i64, OCEAN_SEA_SWELL, OCEAN_LIGHT_GOLDEN)
    oc_s%sim_time_s = 289.0_dp
    call ocean_build_light_field(oc_s, oc_lf, max_steps=36)
    call expect(light_field_is_valid(oc_lf) .and. oc_lf%coupled .and. &
         oc_lf%sun_trans > 0.40_sp .and. oc_lf%sun_trans < 0.50_sp, &
         'ocean_build_light_field exports valid coupled light field with cloud transmission')

    ! 3. Calm-water spatial reflection alignment under sky_lf (sun side brighter than opposite).
    call sky_init(sky_s, 2026_i64, SKY_CLOUD_HUMILIS, SKY_TOD_GOLDEN, SKY_SCENE_COAST)
    sky_s%sim_time_s = 4.0_dp
    call sky_build_light_field(sky_s, sky_lf, max_steps=36)
    call ocean_init(oc_s, 2026_i64, OCEAN_SEA_CALM, OCEAN_LIGHT_GOLDEN)
    oc_s%sim_time_s = 4.0_dp
    oc_s%cam_yaw = sky_s%sun_az_deg * deg
    oc_s%cam_pitch = -0.06_sp
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=36, ext_light=sky_lf)
    oc_s%cam_yaw = sky_s%sun_az_deg * deg + acos(-1.0_sp)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_b, 96, 54, max_steps=36, ext_light=sky_lf)
    lum_sun = real(sum(rgb_a(:, 28:68, 30:50)), sp)
    lum_opp = real(sum(rgb_b(:, 28:68, 30:50)), sp)
    call expect(lum_sun > lum_opp * 1.25_sp, &
         'sky-coupled calm ocean reflects brighter sun-side hemisphere than opposite sky')

    ! 4. View invariance & stepped-vs-jumped determinism across both worlds.
    sky_pan_s = sky_s
    call sky_pan(sky_pan_s, 1.15_sp, 0.30_sp)
    call sky_build_light_field(sky_pan_s, sky_lf_pan, max_steps=36)
    oc_s%cam_yaw = sky_s%sun_az_deg * deg
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=36, ext_light=sky_lf)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_b, 96, 54, max_steps=36, ext_light=sky_lf_pan)
    call expect(all(rgb_a == rgb_b), &
         'panning Cloud Watching camera never alters coupled Open Ocean pixels')

    call ocean_init(oc_s, 2026_i64, OCEAN_SEA_SWELL, OCEAN_LIGHT_NOON)
    call ocean_init(oc_jump, 2026_i64, OCEAN_SEA_SWELL, OCEAN_LIGHT_NOON)
    do i = 1, 20
      call ocean_step(oc_s, 0.2_dp)
    end do
    oc_jump%sim_time_s = 4.0_dp
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=36, ext_light=sky_lf)
    call ocean_render_rgb(oc_jump, DISPLAY_OLED, rgb_b, 96, 54, max_steps=36, ext_light=sky_lf)
    call expect(all(rgb_a == rgb_b), &
         'sky-coupled ocean is bit-identical for stepped vs skipped clock')

    ! 5. Volumetric cloud crossing in sky coherently dims coupled ocean water glitter.
    call sky_init(sky_s, 2026_i64, SKY_CLOUD_STRATOCUMULUS, SKY_TOD_GOLDEN, SKY_SCENE_COAST)
    sun = [cos(sky_s%sun_elev_deg * deg) * sin(sky_s%sun_az_deg * deg), &
           sin(sky_s%sun_elev_deg * deg), &
           cos(sky_s%sun_elev_deg * deg) * cos(sky_s%sun_az_deg * deg)]
    tr_min = 1.0_sp; tr_max = 0.0_sp
    t_clear = 0.0_sp; t_cloud = 0.0_sp
    do i = 0, 30
      sky_s%sim_time_s = real(i * 15, dp)
      call sky_sample_light_field(sky_s, sun, vis, refl, env_v, tr_s, fill, max_steps=30)
      if (tr_s < tr_min) then
        tr_min = tr_s; t_cloud = real(sky_s%sim_time_s, sp)
      end if
      if (tr_s > tr_max) then
        tr_max = tr_s; t_clear = real(sky_s%sim_time_s, sp)
      end if
    end do
    call expect(tr_max > tr_min + 0.15_sp, 'stratocumulus sweep spans clear and occluded sun')

    call ocean_init(oc_s, 2026_i64, OCEAN_SEA_CALM, OCEAN_LIGHT_GOLDEN)
    oc_s%cam_yaw = sky_s%sun_az_deg * deg
    oc_s%cam_pitch = -0.06_sp
    oc_s%sim_time_s = 10.0_dp
    sky_s%sim_time_s = real(t_clear, dp)
    call sky_build_light_field(sky_s, sky_lf, max_steps=36)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=36, ext_light=sky_lf)
    sky_s%sim_time_s = real(t_cloud, dp)
    call sky_build_light_field(sky_s, sky_lf, max_steps=36)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_b, 96, 54, max_steps=36, ext_light=sky_lf)
    lum_clear = sum(rgb_a(:, 30:66, 28:50))
    lum_cloud = sum(rgb_b(:, 30:66, 28:50))
    call expect(lum_clear > lum_cloud + 2000, &
         'volumetric cloud crossing in sky coherently dims coupled ocean glitter path')

    deallocate(rgb_a, rgb_b)
  end subroutine test_sky_ocean_coupling

  subroutine test_negative_controls()
    type(sky_sim_t) :: sky_s
    type(ocean_sim_t) :: oc_s
    type(light_field_t) :: good_lf, bad_lf
    real(sp), parameter :: deg = acos(-1.0_sp) / 180.0_sp
    real(sp) :: bad_fill(3), tr_min, t_cloud, sun(3), vis(3), refl(3), env_v(3), fill(3), tr_s
    real(sp) :: sr, sg, sb, sr_g, sg_g, sb_g
    integer, allocatable :: rgb_good(:, :, :), rgb_bad(:, :, :)
    integer :: i, lum_good, lum_bad

    allocate(rgb_good(3, 96, 54), rgb_bad(3, 96, 54))

    call sky_init(sky_s, 2026_i64, SKY_CLOUD_STRATOCUMULUS, SKY_TOD_GOLDEN, SKY_SCENE_COAST)
    sun = [cos(sky_s%sun_elev_deg * deg) * sin(sky_s%sun_az_deg * deg), &
           sin(sky_s%sun_elev_deg * deg), &
           cos(sky_s%sun_elev_deg * deg) * cos(sky_s%sun_az_deg * deg)]
    tr_min = 1.0_sp; t_cloud = 0.0_sp
    do i = 0, 30
      sky_s%sim_time_s = real(i * 15, dp)
      call sky_sample_light_field(sky_s, sun, vis, refl, env_v, tr_s, fill, max_steps=30)
      if (tr_s < tr_min) then
        tr_min = tr_s; t_cloud = real(sky_s%sim_time_s, sp)
      end if
    end do
    sky_s%sim_time_s = real(t_cloud, dp)
    call sky_build_light_field(sky_s, good_lf, max_steps=36)

    call ocean_init(oc_s, 2026_i64, OCEAN_SEA_CALM, OCEAN_LIGHT_GOLDEN)
    oc_s%sim_time_s = 10.0_dp
    oc_s%cam_yaw = sky_s%sun_az_deg * deg
    oc_s%cam_pitch = -0.06_sp

    ! Negative control 1: flipped/mismatched sun direction collapses sun-side glitter path.
    bad_lf = good_lf
    bad_lf%sun_trans = 1.0_sp
    good_lf%sun_trans = 1.0_sp
    bad_lf%sx = -good_lf%sx
    bad_lf%sz = -good_lf%sz
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_good, 96, 54, max_steps=36, ext_light=good_lf)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_bad, 96, 54, max_steps=36, ext_light=bad_lf)
    lum_good = sum(rgb_good(:, 34:62, 28:50))
    lum_bad  = sum(rgb_bad(:, 34:62, 28:50))
    call expect(lum_good > lum_bad + 10000, &
         'negative control: mismatched sun direction measurably breaks sun-glitter alignment')

    ! Negative control 2: injecting a solar disk into the LUT violates the disk-free fill bound.
    call sky_build_light_field(sky_s, good_lf, max_steps=36)
    call light_field_sample(good_lf, good_lf%sx, good_lf%sy, good_lf%sz, sr_g, sg_g, sb_g)
    bad_lf = good_lf
    bad_lf%env_rgb(1, 1:bad_lf%n_az, 4:7) = bad_lf%env_rgb(1, 1:bad_lf%n_az, 4:7) + 6.5_sp * good_lf%sun_rgb(1)
    bad_lf%env_rgb(2, 1:bad_lf%n_az, 4:7) = bad_lf%env_rgb(2, 1:bad_lf%n_az, 4:7) + 6.5_sp * good_lf%sun_rgb(2)
    bad_lf%env_rgb(3, 1:bad_lf%n_az, 4:7) = bad_lf%env_rgb(3, 1:bad_lf%n_az, 4:7) + 6.5_sp * good_lf%sun_rgb(3)
    call light_field_integrate_fill(bad_lf, bad_fill)
    call light_field_sample(bad_lf, good_lf%sx, good_lf%sy, good_lf%sz, sr, sg, sb)
    call expect(bad_fill(1) > good_lf%fill(1) + 0.5_sp .and. sr > sr_g + 4.0_sp, &
         'negative control: double-counted solar disk inflates LUT fill and sun-axis radiance')

    ! Negative control 3: forcing sun_trans = 1 during cloud occlusion creates false bright glitter.
    bad_lf = good_lf
    bad_lf%sun_trans = 1.0_sp
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_good, 96, 54, max_steps=36, ext_light=good_lf)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_bad, 96, 54, max_steps=36, ext_light=bad_lf)
    lum_good = sum(rgb_good(:, 34:62, 28:50))
    lum_bad  = sum(rgb_bad(:, 34:62, 28:50))
    call expect(good_lf%sun_trans < 0.70_sp .and. lum_bad > lum_good + 3000, &
         'negative control: uncoupled sun_trans=1 diverges from cloud-occluded glitter')

    ! Negative control 4: low-quality tier (max_steps <= 24) ignores external light fields completely.
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_good, 96, 54, max_steps=24)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_bad, 96, 54, max_steps=24, ext_light=good_lf)
    call expect(all(rgb_good == rgb_bad), &
         'low-quality ocean tier (24 steps) bypasses external light field bit-identically')

    ! Negative control 5. A red horizon fading linearly to black in u
    ! gives 1/5 red fill, even with no direct sun. The old endpoint
    ! quadrature discarded this band. Only foam should respond to it.
    call ocean_init(oc_s, 2026_i64, OCEAN_SEA_STORM, OCEAN_LIGHT_GOLDEN)
    oc_s%sim_time_s = 289.0_dp
    oc_s%cam_pitch = 0.0_sp
    call light_field_reset(good_lf, 4, 2, .true.)
    good_lf%env_rgb(1, 1:4, 1) = 1.0_sp
    call light_field_integrate_fill(good_lf, fill)
    good_lf%fill = fill
    bad_lf = good_lf
    bad_lf%fill = 0.0_sp
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_good, 96, 54, max_steps=36, ext_light=good_lf)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_bad, 96, 54, max_steps=36, ext_light=bad_lf)
    call expect(all(rgb_good(:, :, 1:27) == rgb_bad(:, :, 1:27)) .and. &
         all(rgb_good(2:3, :, :) == rgb_bad(2:3, :, :)), 'red foam fill leaves sky and other channels unchanged')
    call expect(all(rgb_good(1, :, :) >= rgb_bad(1, :, :)) .and. any(rgb_good(1, :, 28:) > rgb_bad(1, :, 28:)), &
         'discarding the horizon band removes reflected red light from foam')

    deallocate(rgb_good, rgb_bad)
  end subroutine test_negative_controls

  subroutine test_nightsky_coupling()
    type(nightsky_sim_t) :: ns, ns_pan, ns_fast
    type(light_field_t) :: lf, lf_arc, lf_cor
    real(sp) :: vis(3), refl(3), env_a(3), env_b(3), fill_a(3), fill_b(3)
    real(sp) :: dir_a(3), dir_b(3), moon_dir(3)
    integer, allocatable :: rgb_a(:, :, :), rgb_b(:, :, :)
    integer :: a, m, k, lum_arc, lum_cor

    allocate(rgb_a(3, 96, 54), rgb_b(3, 96, 54))

    ! 1. Valid coupled light field across all aurora modes and night moods.
    do a = 1, 3
      do m = 1, 3
        call nightsky_init(ns, 2026_i64, aurora_mode=a, mood_id=m, scene_id=NIGHT_SCENE_FJORD)
        ns%sim_time_s = 6.0_dp
        call nightsky_build_light_field(ns, lf, max_steps=32)
        call expect(light_field_is_valid(lf) .and. lf%coupled, &
             'nightsky_build_light_field exports valid coupled aurora light field')
      end do
    end do

    ! 2. Moon disk appears once in visible sky and is omitted from reflected/LUT environment.
    call nightsky_init(ns, 2026_i64, NIGHT_AURORA_CURTAINS, NIGHT_MOOD_MOONLIT, NIGHT_SCENE_FJORD)
    ns%sim_time_s = 4.0_dp
    call nightsky_build_light_field(ns, lf, max_steps=32)
    moon_dir = [lf%sx, lf%sy, lf%sz]
    call nightsky_sample_light_field(ns, moon_dir, vis, refl, env_a, fill_a, max_steps=32)
    call expect(maxval(abs((vis - refl) - 4.5_sp * [0.88_sp, 0.94_sp, 1.05_sp])) < 1.0e-3_sp, &
         'moonlit nightsky contains one moon disk in visible sky and zero in reflected environment')

    ! 3. Azimuth wrap continuity across +/-pi and zenith pole finiteness.
    dir_a = [ 1.0e-5_sp, 0.25_sp, -sqrt(1.0_sp - 0.25_sp**2)]
    dir_b = [-1.0e-5_sp, 0.25_sp, -sqrt(1.0_sp - 0.25_sp**2)]
    call nightsky_sample_light_field(ns, dir_a, vis, refl, env_a, fill_a, max_steps=32)
    call nightsky_sample_light_field(ns, dir_b, vis, refl, env_b, fill_b, max_steps=32)
    call expect(maxval(abs(env_a - env_b)) < 1.0e-4_sp, &
         'nightsky directional LUT wraps seamlessly across +/-pi azimuth')
    call nightsky_sample_light_field(ns, [0.0_sp, 1.0_sp, 0.0_sp], vis, refl, env_a, fill_a, max_steps=32)
    call expect(all(ieee_is_finite(vis)) .and. all(ieee_is_finite(env_a)) .and. minval(fill_a) >= 0.0_sp, &
         'nightsky zenith sample and auroral fill are finite and non-negative')

    ! 4. View invariance and emerald 557.7 nm auroral dominance in hemispheric fill.
    call nightsky_init(ns, 2026_i64, NIGHT_AURORA_CURTAINS, NIGHT_MOOD_MIDNIGHT, NIGHT_SCENE_FJORD)
    ns%sim_time_s = 5.0_dp
    ns_pan = ns
    call nightsky_pan(ns_pan, 0.85_sp, 0.25_sp)
    call nightsky_sample_light_field(ns, [0.0_sp, 0.4_sp, sqrt(0.84_sp)], vis, refl, env_a, fill_a, max_steps=32)
    call nightsky_sample_light_field(ns_pan, [0.0_sp, 0.4_sp, sqrt(0.84_sp)], vis, refl, env_b, fill_b, max_steps=32)
    call expect(maxval(abs(env_a - env_b)) < 1.0e-6_sp .and. maxval(abs(fill_a - fill_b)) < 1.0e-6_sp, &
         'nightsky light field is strictly invariant to camera pan and tilt')
    call expect(fill_a(2) > fill_a(1) * 1.4_sp, &
         '557.7 nm emerald aurora dominates hemispheric diffuse fill')

    ! 5. Stronger G4 Substorm Corona brightens coupled boreal ridge valley floor vs Quiet Arc.
    call nightsky_init(ns, 2026_i64, NIGHT_AURORA_ARC, NIGHT_MOOD_MIDNIGHT, NIGHT_SCENE_RIDGE)
    ns%sim_time_s = 4.0_dp
    ns%cam_pitch = 0.0_sp
    call nightsky_build_light_field(ns, lf_arc, max_steps=32)
    call nightsky_render_rgb(ns, DISPLAY_OLED, rgb_a, 96, 54, max_steps=32)
    ns%aurora_mode = NIGHT_AURORA_CORONA
    call nightsky_build_light_field(ns, lf_cor, max_steps=32)
    call nightsky_render_rgb(ns, DISPLAY_OLED, rgb_b, 96, 54, max_steps=32)
    lum_arc = sum(rgb_a(:, :, 30:54))
    lum_cor = sum(rgb_b(:, :, 30:54))
    call expect(sum(lf_cor%fill) > sum(lf_arc%fill) .and. lum_cor > lum_arc, &
         'stronger G4 substorm aurora coherently brightens coupled valley floor illumination')

    ! 6. Bit-exact playback determinism on coupled balanced+ tier (1x vs 10x).
    call nightsky_init(ns, 2026_i64, NIGHT_AURORA_CURTAINS, NIGHT_MOOD_MOONLIT, NIGHT_SCENE_FJORD)
    call nightsky_init(ns_fast, 2026_i64, NIGHT_AURORA_CURTAINS, NIGHT_MOOD_MOONLIT, NIGHT_SCENE_FJORD)
    ns%playback_speed = 1.0_sp
    ns_fast%playback_speed = 10.0_sp
    do k = 1, 20
      call nightsky_step(ns, 0.25_dp)
    end do
    do k = 1, 2
      call nightsky_step(ns_fast, 0.25_dp)
    end do
    call nightsky_render_rgb(ns, DISPLAY_OLED, rgb_a, 96, 54, max_steps=32)
    call nightsky_render_rgb(ns_fast, DISPLAY_OLED, rgb_b, 96, 54, max_steps=32)
    call expect(all(rgb_a == rgb_b), &
         'coupled nightsky light field is bit-identical for 1x vs 10x playback')

    ! 7. Low-quality tier (max_steps <= 24) bypasses LUT cleanly.
    call nightsky_build_light_field(ns, lf, max_steps=24)
    call expect(.not. lf%coupled, 'low-quality nightsky tier (24 steps) bypasses directional LUT')

    deallocate(rgb_a, rgb_b)
  end subroutine test_nightsky_coupling

  subroutine test_horizon_silhouette_coherence()
    type(sky_sim_t) :: sky_s, sky_coast
    type(ocean_sim_t) :: oc_s
    type(nightsky_sim_t) :: ns_s
    type(light_field_t) :: asym_lf, occ_lf
    real(sp), parameter :: deg = acos(-1.0_sp) / 180.0_sp
    real(sp) :: sun(3), vis(3), refl(3), env_v(3), fill(3), tr_s
    real(sp) :: tr_min, tr_max, t_clear, t_cloud, dx_i, y_el, dz_i
    real(sp) :: hz_s(1, 1), sea_s(1, 1)
    integer, allocatable :: rgb_a(:, :, :), rgb_b(:, :, :)
    integer :: i, lum_a, lum_b, lum_mid, lum_side

    allocate(rgb_a(3, 96, 54), rgb_b(3, 96, 54))

    ! 1. Alpine snow-capped peaks dim coherently when a drifting cloud crosses the sun
    !    on coupled balanced+ tiers (36 steps), while low quality (24 steps) stays uncoupled.
    call sky_init(sky_s, 2026_i64, SKY_CLOUD_STRATOCUMULUS, SKY_TOD_GOLDEN, SKY_SCENE_MOUNTAIN)
    sun = [cos(sky_s%sun_elev_deg * deg) * sin(sky_s%sun_az_deg * deg), &
           sin(sky_s%sun_elev_deg * deg), &
           cos(sky_s%sun_elev_deg * deg) * cos(sky_s%sun_az_deg * deg)]
    tr_min = 1.0_sp; tr_max = 0.0_sp
    t_clear = 0.0_sp; t_cloud = 0.0_sp
    do i = 0, 30
      sky_s%sim_time_s = real(i * 15, dp)
      call sky_sample_light_field(sky_s, sun, vis, refl, env_v, tr_s, fill, max_steps=30)
      if (tr_s < tr_min) then
        tr_min = tr_s; t_cloud = real(sky_s%sim_time_s, sp)
      end if
      if (tr_s > tr_max) then
        tr_max = tr_s; t_clear = real(sky_s%sim_time_s, sp)
      end if
    end do
    call expect(tr_max > tr_min + 0.15_sp, 'alpine stratocumulus sweep spans clear and occluded sun')

    sky_s%cam_yaw = 0.0_sp
    sky_s%cam_pitch = 0.06_sp
    sky_s%sim_time_s = real(t_clear, dp)
    call sky_render_rgb(sky_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=36)
    sky_s%sim_time_s = real(t_cloud, dp)
    call sky_render_rgb(sky_s, DISPLAY_OLED, rgb_b, 96, 54, max_steps=36)
    lum_a = sum(rgb_a(:, 24:72, 22:31))
    lum_b = sum(rgb_b(:, 24:72, 22:31))
    call expect(lum_a > lum_b + 500, &
         'alpine snow-capped ridge dims coherently when volumetric cloud occludes sun')

    ! 2. Desert red-rock mesas dim coherently under cloud occlusion on coupled tiers.
    call sky_init(sky_s, 2026_i64, SKY_CLOUD_STRATOCUMULUS, SKY_TOD_GOLDEN, SKY_SCENE_DESERT)
    sky_s%cam_yaw = 0.0_sp
    sky_s%cam_pitch = 0.02_sp
    sky_s%sim_time_s = real(t_clear, dp)
    call sky_render_rgb(sky_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=36)
    sky_s%sim_time_s = real(t_cloud, dp)
    call sky_render_rgb(sky_s, DISPLAY_OLED, rgb_b, 96, 54, max_steps=36)
    lum_a = sum(rgb_a(:, 16:80, 24:29))
    lum_b = sum(rgb_b(:, 16:80, 24:29))
    call expect(lum_a > lum_b + 400, &
         'desert red-rock mesas dim coherently under volumetric cloud crossing')

    ! 3. Alpine tarn water reflects the darker mountain peak silhouette instead of
    !    letting unoccluded bright sky shine through the reflected peak.
    call sky_init(sky_s, 2026_i64, SKY_CLOUD_HUMILIS, SKY_TOD_NOON, SKY_SCENE_MOUNTAIN)
    call sky_init(sky_coast, 2026_i64, SKY_CLOUD_HUMILIS, SKY_TOD_NOON, SKY_SCENE_COAST)
    sky_s%sim_time_s = 10.0_dp;     sky_s%cam_yaw = -0.14_sp;     sky_s%cam_pitch = -0.04_sp
    sky_coast%sim_time_s = 10.0_dp; sky_coast%cam_yaw = -0.14_sp; sky_coast%cam_pitch = -0.04_sp
    call sky_render_rgb(sky_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=36)
    call sky_render_rgb(sky_coast, DISPLAY_OLED, rgb_b, 96, 54, max_steps=36)
    lum_a = sum(rgb_a(:, 30:66, 26:36))
    lum_b = sum(rgb_b(:, 30:66, 26:36))
    call expect(lum_b > lum_a + 1500, &
         'alpine tarn water reflects mountain silhouette rather than bright sky behind peaks')

    ! 4. Tropical Lagoon retains positive turquoise diffuse fill under cloud occlusion.
    call sky_init(sky_s, 2026_i64, SKY_CLOUD_STRATOCUMULUS, SKY_TOD_NOON, SKY_SCENE_TROPICAL)
    sky_s%sim_time_s = real(t_cloud, dp)
    sky_s%cam_yaw = 0.0_sp
    sky_s%cam_pitch = -0.18_sp
    call sky_render_rgb(sky_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=36)
    call expect(sum(rgb_a(2, 24:72, 34:52)) > sum(rgb_a(1, 24:72, 34:52)) .and. &
         sum(rgb_a(3, 24:72, 34:52)) > sum(rgb_a(1, 24:72, 34:52)) .and. &
         minval(rgb_a) >= 0 .and. maxval(rgb_a) <= 255, &
         'tropical lagoon retains turquoise indirect sky fill under cloud occlusion')

    ! 5. Ocean directional mid-distance aerial perspective tracks an asymmetric ext_light
    !    horizon ring inside t_hit < 180 m, dims when sun_trans = 0, and hits exact horizon.
    call light_field_reset(asym_lf, 16, 4, .true.)
    call light_field_reset(occ_lf, 16, 4, .true.)
    asym_lf%sun_trans = 1.0_sp
    asym_lf%sun_rgb = 0.0_sp
    asym_lf%hz_rgb = 0.0_sp
    asym_lf%fill = 0.0_sp
    occ_lf = asym_lf
    do i = 1, 16
      call light_field_dir(i, 1, 16, 4, dx_i, y_el, dz_i)
      if (dz_i > 0.0_sp) then
        asym_lf%env_rgb(1, i, 1) = 1.0_sp
      else if (dz_i < 0.0_sp) then
        occ_lf%env_rgb(1, i, 1) = 1.0_sp
      end if
    end do
    call ocean_init(oc_s, 2026_i64, OCEAN_SEA_CALM, OCEAN_LIGHT_GOLDEN)
    oc_s%sim_time_s = 12.0_dp
    oc_s%cam_pitch = -0.10_sp
    oc_s%cam_yaw = 0.0_sp
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=36, ext_light=asym_lf)
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_b, 96, 54, max_steps=36, ext_light=occ_lf)
    call expect(sum(rgb_a(1, 24:72, 26:48)) > sum(rgb_b(1, 24:72, 26:48)) + 2000 .and. &
         all(rgb_a(2:3, :, :) == rgb_b(2:3, :, :)), &
         'ocean mid-distance aerial perspective tracks directional horizon azimuth with exact G/B invariance')

    ! Negative control: occluding sun_trans = 0 suppresses near-field directional solar haze
    ! while leaving green/blue channels bit-identical and preserving exact grazing horizon.
    occ_lf = asym_lf
    occ_lf%sun_trans = 0.0_sp
    call ocean_render_rgb(oc_s, DISPLAY_OLED, rgb_b, 96, 54, max_steps=36, ext_light=occ_lf)
    call expect(sum(rgb_a(1, 24:72, 26:48)) > sum(rgb_b(1, 24:72, 26:48)) + 2000 .and. &
         all(rgb_a(2:3, :, :) == rgb_b(2:3, :, :)), &
         'negative control: occluded sun_trans=0 suppresses mid-distance red haze without touching G/B')
    oc_s%cam_pitch = 0.0_sp
    call ocean_render_scalar(oc_s, hz_s, 1, 1, max_steps=36, ext_light=occ_lf)
    oc_s%cam_pitch = -1.0e-6_sp
    call ocean_render_scalar(oc_s, sea_s, 1, 1, max_steps=36, ext_light=occ_lf)
    call expect(abs(hz_s(1, 1) - sea_s(1, 1)) < 1.0e-5_sp, &
         'occluded directional ocean haze still meets exact grazing horizon seamlessly')

    ! 6. Nightsky coupled fjord water reflects rippled twin Lofoten peaks (dark flanks
    !    framing brighter central aurora reflection, and live ripple motion across water).
    call nightsky_init(ns_s, 2026_i64, NIGHT_AURORA_CURTAINS, NIGHT_MOOD_MOONLIT, NIGHT_SCENE_FJORD)
    ns_s%cam_yaw = 0.0_sp
    ns_s%cam_pitch = -0.04_sp
    ns_s%sim_time_s = 4.0_dp
    call nightsky_render_rgb(ns_s, DISPLAY_OLED, rgb_a, 96, 54, max_steps=32)
    ns_s%sim_time_s = 5.2_dp
    call nightsky_render_rgb(ns_s, DISPLAY_OLED, rgb_b, 96, 54, max_steps=32)
    lum_mid  = sum(rgb_a(:, 40:56, 28:46))
    lum_side = sum(rgb_a(:,  4:20, 28:46))
    call expect(lum_mid > lum_side + 300, &
         'fjord water reflects dark flanking peaks around brighter central aurora channel')
    call expect(sum(abs(rgb_b(:, 4:24, 24:44) - rgb_a(:, 4:24, 24:44))) > 200, &
         'coupled fjord peak reflections ripple organically over time instead of static cutoff')

    deallocate(rgb_a, rgb_b)
  end subroutine test_horizon_silhouette_coherence

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_light_field
