!> Pure-Fortran 2018 ground-level Northern Lights & Milky Way Night Sky (Wave 96).
!>
!> IMPORTANT SCIENTIFIC DISCLOSURE:
!> This scene renders synthetic procedural volumetric aurora curtains, starfields,
!> and mirror-fjord water reflections for quiet ambient observation. It is NOT a
!> magnetospheric MHD forecast (use `swirltran mhd` / `mhdblast3d` or
!> `swirltran earth --solar` for MHD and space-weather modes).
!>
!> Architecture (100% pure standard Fortran 2018, zero external libraries):
!> - Curved thermospheric aurora shell (105..285 km above R_EARTH = 6371 km)
!>   with volumetric field-aligned curtains, authentic 557.7 nm OI emerald lower
!>   edge, cyan mid-curtain, and 630.0 nm OI / 427.8 nm N2+ crimson-violet upper rays.
!> - 3 geomagnetic activity levels (Quiet Arc, Dancing Curtains, G4 Substorm Corona),
!>   3 sky moods (Midnight Clear, Astronomical Twilight, Moonlit Fjord), and
!>   3 landscapes (Sub-Arctic Fjord, Alpine Tarn, Boreal Pine Ridge).
!> - Physically reflected aurora curtains and stars on gently rippled fjord water.
!> - Closed-form deterministic evaluation strictly at (seed, view, sim_time_s).
module swirltran_nightsky
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_light_field, only: light_field_t, light_field_reset, light_field_dir, &
       light_field_sample, light_field_sample_horizon, light_field_integrate_fill
  use swirltran_palette, only: DISPLAY_OLED, DISPLAY_CRT, DISPLAY_LCD, DISPLAY_VECTOR, ign_dither
  implicit none
  private

  public :: nightsky_sim_t
  public :: NIGHT_AURORA_ARC, NIGHT_AURORA_CURTAINS, NIGHT_AURORA_CORONA, NIGHT_NUM_AURORAS
  public :: NIGHT_MOOD_MIDNIGHT, NIGHT_MOOD_TWILIGHT, NIGHT_MOOD_MOONLIT, NIGHT_NUM_MOODS
  public :: NIGHT_SCENE_FJORD, NIGHT_SCENE_TARN, NIGHT_SCENE_RIDGE, NIGHT_NUM_SCENES
  public :: nightsky_init, nightsky_step, nightsky_pan
  public :: nightsky_cycle_aurora, nightsky_cycle_mood, nightsky_cycle_scene
  public :: nightsky_aurora_name, nightsky_mood_name, nightsky_scene_name
  public :: nightsky_render_rgb, nightsky_render_scalar
  public :: nightsky_build_light_field, nightsky_sample_light_field

  integer, parameter :: NIGHT_AURORA_ARC      = 1
  integer, parameter :: NIGHT_AURORA_CURTAINS = 2
  integer, parameter :: NIGHT_AURORA_CORONA   = 3
  integer, parameter :: NIGHT_NUM_AURORAS     = 3

  integer, parameter :: NIGHT_MOOD_MIDNIGHT = 1
  integer, parameter :: NIGHT_MOOD_TWILIGHT = 2
  integer, parameter :: NIGHT_MOOD_MOONLIT  = 3
  integer, parameter :: NIGHT_NUM_MOODS     = 3

  integer, parameter :: NIGHT_SCENE_FJORD = 1
  integer, parameter :: NIGHT_SCENE_TARN  = 2
  integer, parameter :: NIGHT_SCENE_RIDGE = 3
  integer, parameter :: NIGHT_NUM_SCENES  = 3

  real(sp), parameter :: PI_SP     = 3.1415926535897932_sp
  real(sp), parameter :: TWO_PI_SP = 6.2831853071795865_sp
  real(sp), parameter :: R_EARTH   = 6371.0_sp  ! km

  integer, parameter :: NIGHT_ENV_AZ = 48
  integer, parameter :: NIGHT_ENV_EL = 12

  !> 6 non-collinear analytic dispersive gravity-capillary ripple components for fjord water.
  real(sp), parameter :: NIGHT_RIP_KX(6) = [  0.165_sp, -0.214_sp,  0.347_sp, -0.302_sp,  0.518_sp, -0.471_sp ]
  real(sp), parameter :: NIGHT_RIP_KZ(6) = [  0.241_sp,  0.193_sp,  0.289_sp,  0.398_sp,  0.431_sp,  0.562_sp ]
  real(sp), parameter :: NIGHT_RIP_OM(6) = [  1.692_sp,  1.681_sp,  2.104_sp,  2.215_sp,  2.567_sp,  2.681_sp ]
  real(sp), parameter :: NIGHT_RIP_AM(6) = [  0.32_sp,   0.27_sp,   0.20_sp,   0.16_sp,   0.11_sp,   0.08_sp ]
  real(sp), parameter :: NIGHT_RIP_UX(6) = [  0.5649_sp, -0.7425_sp,  0.7685_sp, -0.6045_sp,  0.7687_sp, -0.6423_sp ]
  real(sp), parameter :: NIGHT_RIP_UZ(6) = [  0.8252_sp,  0.6698_sp,  0.6399_sp,  0.7966_sp,  0.6396_sp,  0.7664_sp ]

  !> Exact unit lunar direction vector in Moonlit Fjord mood.
  real(sp), parameter :: MOON_NORM = sqrt(0.56_sp**2 + 0.34_sp**2 + 0.755_sp**2)
  real(sp), parameter :: MOON_DX   = 0.56_sp  / MOON_NORM
  real(sp), parameter :: MOON_DY   = 0.34_sp  / MOON_NORM
  real(sp), parameter :: MOON_DZ   = 0.755_sp / MOON_NORM

  type :: nightsky_sim_t
    integer(i64) :: seed = 2026_i64
    integer :: step_count = 0
    integer :: aurora_mode = NIGHT_AURORA_CURTAINS
    integer :: mood_id = NIGHT_MOOD_MIDNIGHT
    integer :: scene_id = NIGHT_SCENE_FJORD
    real(dp) :: sim_time_s = 0.0_dp
    real(sp) :: playback_speed = 1.0_sp
    real(sp) :: cam_yaw = 0.0_sp
    real(sp) :: cam_pitch = 0.30_sp
    real(sp) :: seed_ph = 0.0_sp
  end type nightsky_sim_t

contains

  pure function nightsky_aurora_name(mid) result(lbl)
    integer, intent(in) :: mid
    character(len=24) :: lbl
    select case (mid)
    case (NIGHT_AURORA_ARC);      lbl = 'Quiet Auroral Arc'
    case (NIGHT_AURORA_CURTAINS); lbl = 'Dancing Curtains'
    case (NIGHT_AURORA_CORONA);   lbl = 'G4 Substorm Corona'
    case default;                 lbl = 'Dancing Curtains'
    end select
  end function nightsky_aurora_name

  pure function nightsky_mood_name(mid) result(lbl)
    integer, intent(in) :: mid
    character(len=22) :: lbl
    select case (mid)
    case (NIGHT_MOOD_MIDNIGHT); lbl = 'Midnight Clear'
    case (NIGHT_MOOD_TWILIGHT); lbl = 'Astronomical Twilight'
    case (NIGHT_MOOD_MOONLIT);  lbl = 'Moonlit Fjord'
    case default;               lbl = 'Midnight Clear'
    end select
  end function nightsky_mood_name

  pure function nightsky_scene_name(sid) result(lbl)
    integer, intent(in) :: sid
    character(len=20) :: lbl
    select case (sid)
    case (NIGHT_SCENE_FJORD); lbl = 'Sub-Arctic Fjord'
    case (NIGHT_SCENE_TARN);  lbl = 'Alpine Glacial Tarn'
    case (NIGHT_SCENE_RIDGE); lbl = 'Boreal Pine Ridge'
    case default;             lbl = 'Sub-Arctic Fjord'
    end select
  end function nightsky_scene_name

  pure subroutine nightsky_init(sim, seed, aurora_mode, mood_id, scene_id)
    type(nightsky_sim_t), intent(inout) :: sim
    integer(i64), intent(in) :: seed
    integer, intent(in), optional :: aurora_mode, mood_id, scene_id
    integer(i64) :: sm

    sim%seed = seed
    sm = modulo(iand(seed, 1073741823_i64) * 2654435761_i64 + 31_i64, 1000003_i64)
    sim%seed_ph = real(mod(sm, 6283_i64), sp) * 0.001_sp
    sim%step_count = 0
    sim%sim_time_s = 0.0_dp
    sim%playback_speed = 1.0_sp
    sim%cam_yaw = 0.0_sp
    sim%cam_pitch = 0.30_sp
    sim%aurora_mode = NIGHT_AURORA_CURTAINS
    sim%mood_id = NIGHT_MOOD_MIDNIGHT
    sim%scene_id = NIGHT_SCENE_FJORD
    if (present(aurora_mode)) sim%aurora_mode = max(1, min(NIGHT_NUM_AURORAS, aurora_mode))
    if (present(mood_id))     sim%mood_id     = max(1, min(NIGHT_NUM_MOODS, mood_id))
    if (present(scene_id))    sim%scene_id    = max(1, min(NIGHT_NUM_SCENES, scene_id))
  end subroutine nightsky_init

  pure subroutine nightsky_step(sim, dt_s)
    type(nightsky_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: dt_s
    real(dp) :: h
    h = 0.16_dp
    if (present(dt_s)) then
      if (ieee_is_finite(dt_s)) h = max(0.0_dp, min(3600.0_dp, dt_s))
    end if
    sim%step_count = sim%step_count + 1
    sim%sim_time_s = sim%sim_time_s + h * real(max(0.0_sp, min(64.0_sp, sim%playback_speed)), dp)
  end subroutine nightsky_step

  pure subroutine nightsky_pan(sim, dyaw, dpitch)
    type(nightsky_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: dyaw, dpitch
    if (ieee_is_finite(dyaw)) sim%cam_yaw = modulo(sim%cam_yaw + dyaw + PI_SP, TWO_PI_SP) - PI_SP
    if (ieee_is_finite(dpitch)) sim%cam_pitch = max(-0.02_sp, min(1.38_sp, sim%cam_pitch + dpitch))
  end subroutine nightsky_pan

  pure subroutine nightsky_cycle_aurora(sim)
    type(nightsky_sim_t), intent(inout) :: sim
    sim%aurora_mode = mod(sim%aurora_mode, NIGHT_NUM_AURORAS) + 1
  end subroutine nightsky_cycle_aurora

  pure subroutine nightsky_cycle_mood(sim)
    type(nightsky_sim_t), intent(inout) :: sim
    sim%mood_id = mod(sim%mood_id, NIGHT_NUM_MOODS) + 1
  end subroutine nightsky_cycle_mood

  pure subroutine nightsky_cycle_scene(sim)
    type(nightsky_sim_t), intent(inout) :: sim
    sim%scene_id = mod(sim%scene_id, NIGHT_NUM_SCENES) + 1
  end subroutine nightsky_cycle_scene

  !> Overflow-proof (-ftrapv safe) integer hash in [0, 1).
  pure real(sp) function hash2_s(ix, iz, salt) result(v)
    integer, intent(in) :: ix, iz, salt
    integer(i64) :: n, mx, mz, ms
    mx = iand(int(ix, i64), 1073741823_i64)
    mz = iand(int(iz, i64), 1073741823_i64)
    ms = iand(int(salt, i64), 1073741823_i64)
    n = iand(mx * 374761393_i64, 2147483647_i64)
    n = ieor(n, iand(mz * 668265263_i64, 2147483647_i64))
    n = ieor(n, iand(ms * 951274213_i64, 2147483647_i64))
    n = ieor(n, shiftr(n, 13))
    n = iand(n * 1274126177_i64, 2147483647_i64)
    n = ieor(n, shiftr(n, 16))
    v = real(iand(n, 16777215_i64), sp) / 16777216.0_sp
  end function hash2_s

  pure real(sp) function noise2_n(x, z, salt) result(v)
    real(sp), intent(in) :: x, z
    integer, intent(in) :: salt
    integer :: ix, iz
    real(sp) :: fx, fz, ux, uz, c00, c10, c01, c11, x0, x1
    ix = floor(x); iz = floor(z)
    fx = x - real(ix, sp); fz = z - real(iz, sp)
    ux = fx * fx * fx * (fx * (fx * 6.0_sp - 15.0_sp) + 10.0_sp)
    uz = fz * fz * fz * (fz * (fz * 6.0_sp - 15.0_sp) + 10.0_sp)
    c00 = hash2_s(ix,     iz,     salt); c10 = hash2_s(ix + 1, iz,     salt)
    c01 = hash2_s(ix,     iz + 1, salt); c11 = hash2_s(ix + 1, iz + 1, salt)
    x0 = c00 + (c10 - c00) * ux
    x1 = c01 + (c11 - c01) * ux
    v  = x0 + (x1 - x0) * uz
  end function noise2_n

  pure real(sp) function fbm2_n(x, z, octaves, salt) result(acc)
    real(sp), intent(in) :: x, z
    integer, intent(in) :: octaves, salt
    real(sp) :: px, pz, nx, nz, amp, norm
    integer :: k
    px = x; pz = z; amp = 0.5_sp; acc = 0.0_sp; norm = 0.0_sp
    do k = 1, octaves
      acc = acc + amp * noise2_n(px, pz, salt + k * 41)
      norm = norm + amp
      nx = 1.62_sp * px - 1.19_sp * pz + 13.7_sp
      nz = 1.19_sp * px + 1.62_sp * pz + 29.3_sp
      px = nx; pz = nz
      amp = amp * 0.5_sp
    end do
    acc = acc / max(1.0e-5_sp, norm)
  end function fbm2_n

  pure real(sp) function smoothstep_n(e0, e1, x) result(t)
    real(sp), intent(in) :: e0, e1, x
    real(sp) :: u
    u = max(0.0_sp, min(1.0_sp, (x - e0) / max(1.0e-5_sp, e1 - e0)))
    t = u * u * (3.0_sp - 2.0_sp * u)
  end function smoothstep_n

  pure real(sp) function shell_km(dy, h_km) result(d)
    real(sp), intent(in) :: dy, h_km
    real(sp) :: b, c
    b = R_EARTH * dy
    c = h_km * (2.0_sp * R_EARTH + h_km)
    d = -b + sqrt(max(0.0_sp, b * b + c))
  end function shell_km

  !> Evaluate night sky backdrop (deep twilight gradient, Milky Way band, moon, and Planck stars).
  pure subroutine eval_night_backdrop(sim, dx, dy, dz, is_refl, cr, cg, cb)
    type(nightsky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: dx, dy, dz
    logical, intent(in) :: is_refl
    real(sp), intent(out) :: cr, cg, cb
    real(sp) :: y_cl, zen, t_s, az, el, u_s, v_s, gx, gz, gal_band, gal_dust, gal_i
    real(sp) :: gx_i, gz_i, fx, fz, jx, jz, d2, st_p, st_b, st_c, twk
    real(sp) :: mx, my, mz, cos_m, moon_halo, moon_disk
    integer :: ix, iz, k

    y_cl = max(0.0_sp, dy)
    zen = y_cl ** 0.55_sp
    t_s = real(sim%sim_time_s, sp)

    select case (sim%mood_id)
    case (NIGHT_MOOD_TWILIGHT)
      ! Deep astronomical twilight: cobalt-indigo zenith, subtle rose-blue northern horizon glow.
      cr = 0.058_sp * (1.0_sp - zen)**2.2_sp + 0.008_sp * zen
      cg = 0.075_sp * (1.0_sp - zen)**1.8_sp + 0.018_sp * zen
      cb = 0.165_sp * (1.0_sp - zen)**1.4_sp + 0.055_sp * zen
    case (NIGHT_MOOD_MOONLIT)
      ! Crisp silver-blue moonlit arctic sky.
      cr = 0.032_sp * (1.0_sp - zen) + 0.010_sp * zen
      cg = 0.062_sp * (1.0_sp - zen) + 0.024_sp * zen
      cb = 0.118_sp * (1.0_sp - zen) + 0.058_sp * zen
      mx = MOON_DX; my = MOON_DY; mz = MOON_DZ
      cos_m = max(-1.0_sp, min(1.0_sp, dx * mx + dy * my + dz * mz))
      moon_halo = 0.18_sp * max(0.0_sp, cos_m)**24 + 0.045_sp * max(0.0_sp, cos_m)**6
      moon_disk = smoothstep_n(0.99982_sp, 0.99993_sp, cos_m) * 4.5_sp
      if (is_refl) moon_disk = 0.0_sp
      cr = cr + (moon_halo + moon_disk) * 0.88_sp
      cg = cg + (moon_halo + moon_disk) * 0.94_sp
      cb = cb + (moon_halo + moon_disk) * 1.05_sp
    case default
      ! Midnight clear arctic dark sky: ultra-deep sapphire zenith, faint airglow horizon.
      cr = 0.014_sp * (1.0_sp - zen)**2 + 0.003_sp * zen
      cg = 0.030_sp * (1.0_sp - zen)**2 + 0.007_sp * zen
      cb = 0.056_sp * (1.0_sp - zen)**1.6_sp + 0.019_sp * zen
    end select

    ! Subtle diagonal Milky Way galactic dust band & dark central rift across high sky.
    az = 0.0_sp
    if (abs(dx) + abs(dz) > 1.0e-12_sp) az = atan2(dx, dz)
    el = asin(max(-1.0_sp, min(1.0_sp, dy)))
    gal_band = exp(-((az * 0.56_sp - el * 0.82_sp + 0.22_sp) / 0.19_sp)**2) * smoothstep_n(0.06_sp, 0.30_sp, dy)
    if (gal_band > 0.02_sp) then
      gx = az * 5.8_sp + el * 4.2_sp
      gz = el * 5.8_sp - az * 4.2_sp
      gal_dust = fbm2_n(gx, gz, 3, 211)
      ! Dark central galactic dust rift makes the Milky Way look like a real photo.
      gal_i = gal_band * smoothstep_n(0.36_sp, 0.80_sp, gal_dust) * &
              (1.0_sp - 0.58_sp * exp(-((az * 0.56_sp - el * 0.82_sp + 0.22_sp) / 0.042_sp)**2)) * &
              merge(0.028_sp, 0.062_sp, sim%mood_id == NIGHT_MOOD_MOONLIT)
      cr = cr + gal_i * 0.72_sp
      cg = cg + gal_i * 0.84_sp
      cb = cb + gal_i * 1.15_sp
    end if

    ! Crisp pinpoint multi-layer Planck blackbody starfield (1-2 px jewels, never fuzzy blobs!).
    if ((.not. is_refl) .and. dy > 0.02_sp) then
      u_s = az / (PI_SP * 0.5_sp)
      v_s = el / (PI_SP * 0.5_sp)
      do k = 1, 2
        gx_i = u_s * real(135 * k, sp) + 17.0_sp * real(k, sp)
        gz_i = v_s * real(135 * k, sp) + 31.0_sp * real(k, sp)
        ix = floor(gx_i); iz = floor(gz_i)
        fx = gx_i - real(ix, sp); fz = gz_i - real(iz, sp)
        st_p = hash2_s(ix, iz, 503 + k * 97)
        if (st_p > merge(0.962_sp, 0.940_sp, k == 1)) then
          jx = 0.24_sp + 0.52_sp * hash2_s(ix, iz, 601 + k * 31)
          jz = 0.24_sp + 0.52_sp * hash2_s(ix, iz, 709 + k * 31)
          d2 = (fx - jx)**2 + (fz - jz)**2
          ! Pinpoint PSF: tight bright core for razor-sharp astronomical jewels.
          st_b = exp(-d2 * merge(175.0_sp, 220.0_sp, k == 1))
          if (st_b > 0.015_sp) then
            twk = 0.82_sp + 0.18_sp * sin(t_s * (1.8_sp + 2.4_sp * st_p) + st_p * 50.0_sp)
            ! Power-law stellar magnitude distribution: few dazzling bright stars, many delicate faint ones.
            st_b = st_b * twk * smoothstep_n(0.02_sp, 0.14_sp, dy) * &
                   merge(0.35_sp + 2.1_sp * ((st_p - 0.962_sp) / 0.038_sp)**2, &
                         0.22_sp + 0.75_sp * ((st_p - 0.940_sp) / 0.060_sp)**2, k == 1)
            st_c = hash2_s(ix, iz, 829 + k * 19)
            if (st_c < 0.30_sp) then
              ! Hot blue-white O/B star
              cr = cr + st_b * 0.72_sp; cg = cg + st_b * 0.88_sp; cb = cb + st_b * 1.18_sp
            else if (st_c < 0.75_sp) then
              ! Pure ivory A/F/G star
              cr = cr + st_b * 1.00_sp; cg = cg + st_b * 0.97_sp; cb = cb + st_b * 0.92_sp
            else
              ! Warm amber K/M giant
              cr = cr + st_b * 1.18_sp; cg = cg + st_b * 0.80_sp; cb = cb + st_b * 0.52_sp
            end if
          end if
        end if
      end do
    end if
  end subroutine eval_night_backdrop

  !> March volumetric Aurora Borealis curtains through thermospheric shell [105..285 km].
  pure subroutine march_aurora_curtains(sim, dx, dy, dz, nsteps, px, py, ar, ag, ab)
    type(nightsky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: dx, dy, dz
    integer, intent(in) :: nsteps, px, py
    real(sp), intent(out) :: ar, ag, ab
    real(sp) :: t0, t1, dt, t_cur, t_s, wx, wz, h_km, h_n
    real(sp) :: fold1, fold2, ribbon1, ribbon2, ribbon3, rays, dens, v_prof
    real(sp) :: cr_e, cg_e, cb_e, dist_f, gain, w_phase, sub_wave, w_arc
    integer :: step, ns

    ar = 0.0_sp; ag = 0.0_sp; ab = 0.0_sp
    if (dy <= 0.015_sp) return

    t0 = shell_km(dy, 105.0_sp)
    t1 = min(t0 + 460.0_sp, shell_km(dy, 275.0_sp))
    if (t0 > 1350.0_sp .or. t1 <= t0 + 5.0_sp) return

    ns = max(18, min(48, nsteps))
    dt = (t1 - t0) / real(ns, sp)
    t_cur = t0 + 0.5_sp * (ign_dither(px, py) + 0.5_sp) * dt
    t_s = real(sim%sim_time_s, sp) + sim%seed_ph * 4.0_sp
    gain = merge(0.95_sp, merge(1.38_sp, 1.52_sp, sim%aurora_mode == NIGHT_AURORA_CURTAINS), &
                 sim%aurora_mode == NIGHT_AURORA_ARC)

    do step = 1, ns
      wx = dx * t_cur
      wz = dz * t_cur
      h_km = sqrt((R_EARTH + dy * t_cur)**2 + wx * wx + wz * wz) - R_EARTH
      h_n = (h_km - 105.0_sp) / 170.0_sp
      if (h_n > 0.0_sp .and. h_n < 1.0_sp) then
        ! Sinuous geomagnetic curtain folds (tight crisp S-ribbons leaving dark starry sky visible!).
        w_phase = wx * 0.0072_sp + t_s * 0.15_sp
        fold1 = 88.0_sp * sin(w_phase) + 42.0_sp * sin(wx * 0.0165_sp - t_s * 0.24_sp + 1.1_sp) + &
                48.0_sp * (noise2_n(wx * 0.0045_sp + t_s * 0.045_sp, wz * 0.0032_sp, 313) - 0.5_sp)
        ! Crisp thin primary sweeping ribbon (~14 km half-width, dramatic folding!).
        ribbon1 = exp(-((wz - 330.0_sp - fold1) / 14.5_sp)**2)

        ribbon2 = 0.0_sp
        ribbon3 = 0.0_sp
        if (sim%aurora_mode >= NIGHT_AURORA_CURTAINS) then
          fold2 = 105.0_sp * sin(wx * 0.0056_sp - t_s * 0.17_sp + 2.3_sp) + &
                  46.0_sp * cos(wx * 0.0138_sp + t_s * 0.27_sp)
          ribbon2 = 0.92_sp * exp(-((wz - 520.0_sp - fold2) / 17.5_sp)**2)
        end if
        if (sim%aurora_mode == NIGHT_AURORA_CORONA) then
          ! G4 substorm adds dramatic overhead folded ribbon + luminous magenta-violet flares.
          sub_wave = 0.65_sp + 0.35_sp * sin(t_s * 0.62_sp + wx * 0.011_sp)
          ribbon3 = 0.95_sp * sub_wave * exp(-((wz - 175.0_sp - 0.72_sp * fold1) / 14.0_sp)**2)
        end if

        dens = max(ribbon1, ribbon2, ribbon3)
        if (dens > 0.018_sp) then
          ! Crisp vertical magnetic field-aligned ray striations (signature aurora organ-pipe pillars!).
          w_arc = wx + 0.32_sp * wz
          rays = 0.22_sp + 0.78_sp * ( &
                 0.45_sp * (0.5_sp + 0.5_sp * sin(w_arc * 0.088_sp + t_s * 0.55_sp)) + &
                 0.35_sp * (0.5_sp + 0.5_sp * sin(w_arc * 0.205_sp - t_s * 0.82_sp + 1.7_sp)) + &
                 0.20_sp * noise2_n(wx * 0.055_sp + t_s * 0.22_sp, wz * 0.042_sp - t_s * 0.14_sp, 409) )
          rays = rays ** 1.35_sp
          ! Razor-bright lower 110 km emission border fading gracefully up into slender crimson rays.
          v_prof = smoothstep_n(0.0_sp, 0.055_sp, h_n) * ( &
                   0.62_sp * exp(-max(0.0_sp, h_n - 0.055_sp) * 6.8_sp) + &
                   0.52_sp * exp(-max(0.0_sp, h_n - 0.055_sp) * 2.1_sp) )
          ! Authentic atomic emission lines:
          !   105-115 km: intense 557.7 nm OI electric emerald (plus hint of 427.8 nm N2+ violet rim on G4)
          !   140-190 km: luminous cyan-teal transition
          !   200-275 km: gossamer 630.0 nm OI crimson-magenta upper crown
          cr_e = 0.04_sp * (1.0_sp - h_n) + 1.05_sp * smoothstep_n(0.28_sp, 0.76_sp, h_n) + &
                 merge(0.45_sp, 0.08_sp, sim%aurora_mode == NIGHT_AURORA_CORONA) * &
                 exp(-((h_n - 0.04_sp) / 0.04_sp)**2)
          cg_e = 1.62_sp * (1.0_sp - smoothstep_n(0.32_sp, 0.78_sp, h_n)) + 0.08_sp * h_n
          cb_e = 0.52_sp * smoothstep_n(0.08_sp, 0.42_sp, h_n) + 0.82_sp * smoothstep_n(0.40_sp, 0.86_sp, h_n)

          dist_f = exp(-t_cur * 0.00048_sp) * gain * dens * rays * v_prof * (dt / 85.0_sp)
          ar = ar + cr_e * dist_f
          ag = ag + cg_e * dist_f
          ab = ab + cb_e * dist_f
        end if
      end if
      t_cur = t_cur + dt
    end do
  end subroutine march_aurora_curtains

  !> Precompute once-per-frame bounded disk-free/star-free directional aurora + sky LUT
  !> and cosine-weighted hemispheric diffuse fill (bypassed on low quality max_steps <= 24).
  pure subroutine nightsky_build_light_field(sim, lf, max_steps)
    type(nightsky_sim_t), intent(in) :: sim
    type(light_field_t), intent(out) :: lf
    integer, intent(in), optional :: max_steps
    real(sp) :: dx_i, y_el, dz_i, sr, sg, sb, ar, ag, ab, diffuse(3)
    integer :: i, j, nsteps, n_env

    nsteps = 28
    if (present(max_steps)) nsteps = max(14, min(40, max_steps))
    call light_field_reset(lf, NIGHT_ENV_AZ, NIGHT_ENV_EL, nsteps > 24)
    lf%sx = MOON_DX
    lf%sy = MOON_DY
    lf%sz = MOON_DZ
    if (sim%mood_id == NIGHT_MOOD_MOONLIT) then
      lf%sun_rgb = [0.88_sp, 0.94_sp, 1.05_sp]
    else
      lf%sun_rgb = 0.0_sp
    end if
    lf%sun_trans = 1.0_sp
    call eval_night_backdrop(sim, 0.0_sp, 0.0_sp, 1.0_sp, .true., sr, sg, sb)
    lf%hz_rgb = [sr, sg, sb]
    if (.not. lf%coupled) then
      lf%fill = lf%hz_rgb
      return
    end if

    n_env = max(14, min(20, nsteps / 2))
    do concurrent (j = 1:NIGHT_ENV_EL, i = 1:NIGHT_ENV_AZ) local(dx_i, y_el, dz_i, sr, sg, sb, ar, ag, ab)
      call light_field_dir(i, j, NIGHT_ENV_AZ, NIGHT_ENV_EL, dx_i, y_el, dz_i)
      call eval_night_backdrop(sim, dx_i, y_el, dz_i, .true., sr, sg, sb)
      call march_aurora_curtains(sim, dx_i, y_el, dz_i, n_env, 0, 0, ar, ag, ab)
      lf%env_rgb(1, i, j) = sr + ar
      lf%env_rgb(2, i, j) = sg + ag
      lf%env_rgb(3, i, j) = sb + ab
    end do

    call light_field_integrate_fill(lf, diffuse)
    lf%fill = diffuse
  end subroutine nightsky_build_light_field

  !> Query the shared directional night-sky and aurora light field in linear RGB before tone mapping.
  pure subroutine nightsky_sample_light_field(sim, direction, visible, reflected, env_rgb, fill, max_steps)
    type(nightsky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: direction(3)
    real(sp), intent(out) :: visible(3), reflected(3), env_rgb(3), fill(3)
    integer, intent(in), optional :: max_steps
    type(light_field_t) :: lf
    real(sp) :: inv_d, dx, dy, dz, ar, ag, ab
    integer :: nsteps

    nsteps = 28
    if (present(max_steps)) nsteps = max(25, min(40, max_steps))
    call nightsky_build_light_field(sim, lf, nsteps)

    inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(direction(1)**2 + direction(2)**2 + direction(3)**2))
    dx = direction(1) * inv_d
    dy = max(0.0_sp, direction(2) * inv_d)
    dz = direction(3) * inv_d

    call eval_night_backdrop(sim, dx, dy, dz, .false., visible(1), visible(2), visible(3))
    call eval_night_backdrop(sim, dx, dy, dz, .true., reflected(1), reflected(2), reflected(3))
    call march_aurora_curtains(sim, dx, dy, dz, nsteps, 0, 0, ar, ag, ab)
    visible = visible + [ar, ag, ab]
    reflected = reflected + [ar, ag, ab]
    call light_field_sample(lf, dx, dy, dz, env_rgb(1), env_rgb(2), env_rgb(3))
    fill = lf%fill
  end subroutine nightsky_sample_light_field

  !> Evaluate far/near mountain and shoreline angular ridge heights for a given azimuth.
  pure subroutine eval_night_ridge_heights(scene_id, az, far_h, near_h)
    integer, intent(in) :: scene_id
    real(sp), intent(in) :: az
    real(sp), intent(out) :: far_h, near_h
    real(sp) :: ridge_f

    if (scene_id == NIGHT_SCENE_RIDGE) then
      far_h  = 0.025_sp + 0.075_sp * (1.0_sp - abs(2.0_sp * fbm2_n(az * 3.5_sp + 2.2_sp, 1.5_sp, 3, 719) - 1.0_sp))
      near_h = 0.016_sp + 0.042_sp * fbm2_n(az * 18.0_sp + 5.1_sp, 3.3_sp, 2, 733)
    else if (scene_id == NIGHT_SCENE_TARN) then
      ridge_f = 1.0_sp - abs(2.0_sp * fbm2_n(az * 3.6_sp + 4.4_sp, 2.1_sp, 4, 757) - 1.0_sp)
      far_h  = 0.020_sp + 0.145_sp * (ridge_f ** 1.45_sp)
      near_h = 0.010_sp + 0.036_sp * fbm2_n(az * 7.2_sp + 1.9_sp, 2.8_sp, 3, 769)
    else
      ! Dramatic Lofoten / Norwegian fjord twin jagged peaks framing an open reflective central fjord!
      ridge_f = 1.0_sp - abs(2.0_sp * fbm2_n(az * 3.4_sp + 1.7_sp, 2.4_sp, 4, 787) - 1.0_sp)
      far_h  = 0.012_sp + 0.165_sp * (ridge_f ** 1.45_sp) * &
               smoothstep_n(0.10_sp, 0.58_sp, abs(sin(az * 1.15_sp + 0.06_sp)))
      near_h = 0.004_sp + 0.072_sp * fbm2_n(az * 5.6_sp + 8.3_sp, 4.1_sp, 3, 797) * &
               smoothstep_n(0.28_sp, 0.78_sp, abs(sin(az * 1.08_sp - 0.16_sp)))
    end if
  end subroutine eval_night_ridge_heights

  !> Trace one ground-level night-sky ray (stars, Milky Way, volumetric aurora, fjord reflection).
  pure subroutine trace_night_ray(sim, lf, dx, dy, dz, nsteps, px, py, cr_out, cg_out, cb_out)
    type(nightsky_sim_t), intent(in) :: sim
    type(light_field_t), intent(in) :: lf
    real(sp), intent(in) :: dx, dy, dz
    integer, intent(in) :: nsteps, px, py
    real(sp), intent(out) :: cr_out, cg_out, cb_out
    real(sp) :: az, az_r, far_h, near_h, w_far, w_near, sea_d, rx, rz, w1, w2, w_nx, w_nz, ry
    real(sp) :: ar, ag, ab, fres, fog_w, snow_w, moon_g, refl_r, refl_g, refl_b, sil_occ
    real(sp) :: dhdx, dhdz, amp_r, t_s, r_ph, r_c, nx, ny, nz, inv_n, ndotv
    real(sp) :: rdx, rdy, rdz, cos_m, spec_m, hz_r, hz_g, hz_b
    integer :: m

    az = 0.0_sp
    if (abs(dx) + abs(dz) > 1.0e-12_sp) az = atan2(dx, dz)
    moon_g = merge(1.65_sp, 1.0_sp, sim%mood_id == NIGHT_MOOD_MOONLIT)

    if (dy <= 0.0_sp) then
      if (sim%scene_id == NIGHT_SCENE_RIDGE) then
        ! Dark boreal conifer valley floor softly lit by live aurora/moonlight diffuse fill.
        sea_d = 35.0_sp / max(0.004_sp, -dy)
        w1 = fbm2_n(dx * sea_d * 0.04_sp, dz * sea_d * 0.04_sp, 2, 809)
        if (lf%coupled) then
          cr_out = (0.004_sp + 0.006_sp * w1) * moon_g + (0.055_sp + 0.040_sp * w1) * lf%fill(1)
          cg_out = (0.010_sp + 0.014_sp * w1) * moon_g + (0.085_sp + 0.055_sp * w1) * lf%fill(2)
          cb_out = (0.008_sp + 0.010_sp * w1) * moon_g + (0.065_sp + 0.045_sp * w1) * lf%fill(3)
        else
          cr_out = (0.005_sp + 0.007_sp * w1) * moon_g
          cg_out = (0.016_sp + 0.020_sp * w1) * moon_g
          cb_out = (0.011_sp + 0.014_sp * w1) * moon_g
        end if
        return
      end if

      ! Mirror-still fjord / glacial tarn water reflecting the live dancing aurora & snow peaks.
      sea_d = 34.0_sp / max(0.003_sp, -dy)
      rx = dx * sea_d; rz = dz * sea_d
      if (lf%coupled) then
        ! Balanced+ path: analytic 6-component dispersive fjord ripples, normalized reflected
        ! ray sampling the shared disk-free aurora+sky LUT (zero per-pixel water raymarch),
        ! rippled snow-lit peak silhouettes, single-source moon glitter, and auroral fill.
        t_s = real(sim%sim_time_s, sp)
        amp_r = merge(0.016_sp, 0.024_sp, sim%scene_id == NIGHT_SCENE_TARN) / &
                (1.0_sp + sea_d * 0.0024_sp + (sea_d * 0.0014_sp)**2)
        dhdx = 0.0_sp
        dhdz = 0.0_sp
        do m = 1, 6
          r_ph = NIGHT_RIP_KX(m) * rx + NIGHT_RIP_KZ(m) * rz - NIGHT_RIP_OM(m) * t_s + &
                 sim%seed_ph * (0.41_sp * real(m, sp))
          r_c = amp_r * NIGHT_RIP_AM(m) * cos(r_ph)
          dhdx = dhdx + r_c * NIGHT_RIP_UX(m)
          dhdz = dhdz + r_c * NIGHT_RIP_UZ(m)
        end do
        inv_n = 1.0_sp / sqrt(dhdx * dhdx + 1.0_sp + dhdz * dhdz)
        nx = -dhdx * inv_n; ny = inv_n; nz = -dhdz * inv_n

        ndotv = max(0.02_sp, -(dx * nx + dy * ny + dz * nz))
        rdx = dx + 2.0_sp * ndotv * nx
        rdy = max(0.006_sp, dy + 2.0_sp * ndotv * ny)
        rdz = dz + 2.0_sp * ndotv * nz
        inv_n = 1.0_sp / max(1.0e-6_sp, sqrt(rdx * rdx + rdy * rdy + rdz * rdz))
        rdx = rdx * inv_n; rdy = rdy * inv_n; rdz = rdz * inv_n

        call light_field_sample(lf, rdx, rdy, rdz, refl_r, refl_g, refl_b)
        sil_occ = 0.0_sp
        if (rdy < 0.19_sp) then
          az_r = 0.0_sp
          if (abs(rdx) + abs(rdz) > 1.0e-12_sp) az_r = atan2(rdx, rdz)
          call eval_night_ridge_heights(sim%scene_id, az_r, far_h, near_h)
          w_far = 1.0_sp - smoothstep_n(far_h - 0.0018_sp, far_h + 0.0024_sp, rdy)
          if (w_far > 0.001_sp) then
            snow_w = smoothstep_n(far_h * 0.56_sp, far_h * 0.92_sp, rdy) * smoothstep_n(0.050_sp, 0.100_sp, far_h)
            refl_r = refl_r + w_far * ((0.006_sp + 0.018_sp * snow_w) * moon_g + &
                     (0.035_sp + 0.22_sp * snow_w) * lf%fill(1) - refl_r)
            refl_g = refl_g + w_far * ((0.012_sp + 0.045_sp * snow_w) * moon_g + &
                     (0.045_sp + 0.26_sp * snow_w) * lf%fill(2) - refl_g)
            refl_b = refl_b + w_far * ((0.018_sp + 0.045_sp * snow_w) * moon_g + &
                     (0.045_sp + 0.24_sp * snow_w) * lf%fill(3) - refl_b)
          end if
          w_near = 1.0_sp - smoothstep_n(near_h - 0.0014_sp, near_h + 0.0020_sp, rdy)
          if (w_near > 0.001_sp) then
            refl_r = refl_r + w_near * (0.003_sp * moon_g + 0.024_sp * lf%fill(1) - refl_r)
            refl_g = refl_g + w_near * (0.007_sp * moon_g + 0.032_sp * lf%fill(2) - refl_g)
            refl_b = refl_b + w_near * (0.010_sp * moon_g + 0.030_sp * lf%fill(3) - refl_b)
          end if
          sil_occ = max(0.0_sp, min(1.0_sp, max(w_far, w_near)))
        end if

        fres = 0.28_sp + 0.68_sp * (1.0_sp - min(1.0_sp, ndotv * 1.40_sp))**4
        cos_m = max(0.0_sp, min(1.0_sp, rdx * lf%sx + rdy * lf%sy + rdz * lf%sz))
        spec_m = lf%sun_trans * (1.0_sp - sil_occ) * &
                 ((cos_m ** 180) * 3.2_sp * exp(-sea_d * 0.00012_sp) + &
                  (cos_m ** 32)  * 0.16_sp * exp(-sea_d * 0.00008_sp))
        cr_out = (1.0_sp - fres) * (0.003_sp + 0.050_sp * lf%fill(1)) + &
                 fres * refl_r * 0.90_sp + spec_m * lf%sun_rgb(1)
        cg_out = (1.0_sp - fres) * (0.008_sp + 0.068_sp * lf%fill(2)) + &
                 fres * refl_g * 0.94_sp + spec_m * lf%sun_rgb(2)
        cb_out = (1.0_sp - fres) * (0.013_sp + 0.064_sp * lf%fill(3)) + &
                 fres * refl_b * 0.92_sp + spec_m * lf%sun_rgb(3)

        inv_n = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dz * dz))
        call light_field_sample_horizon(lf, dx * inv_n, dz * inv_n, hz_r, hz_g, hz_b)
        fog_w = exp(-max(0.0_sp, -dy) * 42.0_sp) * 0.36_sp
        cr_out = cr_out + fog_w * (hz_r * 0.45_sp + 0.06_sp * lf%fill(1) - cr_out)
        cg_out = cg_out + fog_w * (hz_g * 0.45_sp + 0.08_sp * lf%fill(2) - cg_out)
        cb_out = cb_out + fog_w * (hz_b * 0.48_sp + 0.08_sp * lf%fill(3) - cb_out)
        return
      end if

      call eval_night_ridge_heights(sim%scene_id, az, far_h, near_h)
      w1 = noise2_n(rx * 0.095_sp + real(sim%sim_time_s, sp) * 0.26_sp, &
                    rz * 0.220_sp - real(sim%sim_time_s, sp) * 0.18_sp, 853) - 0.5_sp
      w2 = noise2_n(rx * 0.24_sp - real(sim%sim_time_s, sp) * 0.32_sp, &
                    rz * 0.48_sp + real(sim%sim_time_s, sp) * 0.22_sp, 877) - 0.5_sp
      w_nx = (w1 * 0.026_sp + w2 * 0.012_sp) / (1.0_sp + sea_d * 0.0012_sp)
      w_nz = (w1 * 0.044_sp - w2 * 0.018_sp) / (1.0_sp + sea_d * 0.0012_sp)
      ! Gently scale reflected elevation so high aurora curtains mirror right down the fjord!
      ry = max(0.022_sp, -dy * 1.45_sp + w_nz * 0.42_sp)

      ! Check if reflected ray hits the mountain silhouette (dark fjord peak reflection in water!).
      if (-dy < far_h * 0.92_sp) then
        cr_out = 0.005_sp * moon_g; cg_out = 0.012_sp * moon_g; cb_out = 0.018_sp * moon_g
      else
        call eval_night_backdrop(sim, dx + w_nx, ry, dz + w_nz, .true., refl_r, refl_g, refl_b)
        call march_aurora_curtains(sim, dx + w_nx, ry, dz + w_nz, max(14, nsteps / 2), px, py, ar, ag, ab)
        fres = 0.34_sp + 0.62_sp * (1.0_sp - min(1.0_sp, -dy * 3.0_sp))**3
        cr_out = (1.0_sp - fres) * 0.004_sp + fres * (refl_r + ar * 0.88_sp)
        cg_out = (1.0_sp - fres) * 0.011_sp + fres * (refl_g + ag * 0.92_sp)
        cb_out = (1.0_sp - fres) * 0.018_sp + fres * (refl_b + ab * 0.90_sp)
      end if
      fog_w = exp(-max(0.0_sp, -dy) * 44.0_sp)
      cr_out = cr_out + fog_w * (0.010_sp * moon_g - cr_out) * 0.42_sp
      cg_out = cg_out + fog_w * (0.024_sp * moon_g - cg_out) * 0.42_sp
      cb_out = cb_out + fog_w * (0.040_sp * moon_g - cb_out) * 0.42_sp
      return
    end if

    call eval_night_backdrop(sim, dx, dy, dz, .false., cr_out, cg_out, cb_out)
    call march_aurora_curtains(sim, dx, dy, dz, nsteps, px, py, ar, ag, ab)
    cr_out = cr_out + ar
    cg_out = cg_out + ag
    cb_out = cb_out + ab

    ! Dramatic jagged alpine/fjord silhouette with subtle aurora/moonlit snow facets.
    if (dy <= 0.19_sp) then
      call eval_night_ridge_heights(sim%scene_id, az, far_h, near_h)
      w_far = 1.0_sp - smoothstep_n(far_h - 0.0012_sp, far_h + 0.0018_sp, dy)
      if (w_far > 0.001_sp) then
        snow_w = smoothstep_n(far_h * 0.56_sp, far_h * 0.92_sp, dy) * smoothstep_n(0.050_sp, 0.100_sp, far_h)
        if (lf%coupled) then
          cr_out = cr_out + w_far * ((0.006_sp + 0.018_sp * snow_w) * moon_g + &
                   (0.035_sp + 0.22_sp * snow_w) * lf%fill(1) - cr_out)
          cg_out = cg_out + w_far * ((0.012_sp + 0.045_sp * snow_w) * moon_g + &
                   (0.045_sp + 0.26_sp * snow_w) * lf%fill(2) - cg_out)
          cb_out = cb_out + w_far * ((0.018_sp + 0.045_sp * snow_w) * moon_g + &
                   (0.045_sp + 0.24_sp * snow_w) * lf%fill(3) - cb_out)
        else
          cr_out = cr_out + w_far * ((0.007_sp + 0.022_sp * snow_w) * moon_g - cr_out)
          cg_out = cg_out + w_far * ((0.016_sp + 0.068_sp * snow_w) * moon_g - cg_out)
          cb_out = cb_out + w_far * ((0.024_sp + 0.062_sp * snow_w) * moon_g - cb_out)
        end if
      end if
      w_near = 1.0_sp - smoothstep_n(near_h - 0.0010_sp, near_h + 0.0015_sp, dy)
      if (w_near > 0.001_sp) then
        if (lf%coupled) then
          cr_out = cr_out + w_near * (0.003_sp * moon_g + 0.024_sp * lf%fill(1) - cr_out)
          cg_out = cg_out + w_near * (0.007_sp * moon_g + 0.032_sp * lf%fill(2) - cg_out)
          cb_out = cb_out + w_near * (0.010_sp * moon_g + 0.030_sp * lf%fill(3) - cb_out)
        else
          cr_out = cr_out + w_near * (0.004_sp * moon_g - cr_out)
          cg_out = cg_out + w_near * (0.009_sp * moon_g - cg_out)
          cb_out = cb_out + w_near * (0.012_sp * moon_g - cb_out)
        end if
      end if
    end if
  end subroutine trace_night_ray

  pure subroutine nightsky_render_scalar(sim, field, w_px, h_px, max_steps)
    type(nightsky_sim_t), intent(in) :: sim
    integer, intent(in) :: w_px, h_px
    real(sp), intent(out) :: field(w_px, h_px)
    integer, intent(in), optional :: max_steps
    type(light_field_t) :: lf
    integer :: px, py, nsteps
    real(sp) :: asp, cy, sy, cp, sp_p, fx, fy, fz, rx, ry, rz, ux, uy, uz
    real(sp) :: ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, lum

    if (w_px < 1 .or. h_px < 1) return
    nsteps = 24
    if (present(max_steps)) nsteps = max(14, min(40, max_steps))
    call nightsky_build_light_field(sim, lf, nsteps)
    asp = real(w_px, sp) / real(max(1, h_px), sp)

    cy = cos(sim%cam_yaw);   sy = sin(sim%cam_yaw)
    cp = cos(sim%cam_pitch); sp_p = sin(sim%cam_pitch)
    fx = cp * sy;  fy = sp_p;  fz = cp * cy
    rx = cy;       ry = 0.0_sp; rz = -sy
    ux = -sp_p * sy; uy = cp;  uz = -sp_p * cy

    do concurrent (py = 1:h_px, px = 1:w_px) local(ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, lum)
      ndx = (2.0_sp * (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp) - 1.0_sp) * 0.54_sp * asp
      ndy = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)) * 0.54_sp
      dx = fx + ndx * rx + ndy * ux
      dy = fy + ndx * ry + ndy * uy
      dz = fz + ndx * rz + ndy * uz
      inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dy * dy + dz * dz))
      call trace_night_ray(sim, lf, dx * inv_d, dy * inv_d, dz * inv_d, nsteps, px, py, cr, cg, cb)
      lum = 0.2126_sp * cr + 0.7152_sp * cg + 0.0722_sp * cb
      field(px, py) = max(0.0_sp, min(1.0_sp, lum / (0.60_sp + lum)))
    end do
  end subroutine nightsky_render_scalar

  pure subroutine nightsky_render_rgb(sim, disp_prof, rgb, w_px, h_px, max_steps)
    type(nightsky_sim_t), intent(in) :: sim
    integer, intent(in) :: disp_prof, w_px, h_px
    integer, intent(out) :: rgb(3, w_px, h_px)
    integer, intent(in), optional :: max_steps
    type(light_field_t) :: lf
    integer :: px, py, nsteps
    real(sp) :: asp, cy, sy, cp, sp_p, fx, fy, fz, rx, ry, rz, ux, uy, uz
    real(sp) :: ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, mr, mg, mb, scan_m

    if (w_px < 1 .or. h_px < 1) return
    nsteps = 28
    if (present(max_steps)) nsteps = max(14, min(40, max_steps))
    call nightsky_build_light_field(sim, lf, nsteps)
    asp = real(w_px, sp) / real(max(1, h_px), sp)

    cy = cos(sim%cam_yaw);   sy = sin(sim%cam_yaw)
    cp = cos(sim%cam_pitch); sp_p = sin(sim%cam_pitch)
    fx = cp * sy;  fy = sp_p;  fz = cp * cy
    rx = cy;       ry = 0.0_sp; rz = -sy
    ux = -sp_p * sy; uy = cp;  uz = -sp_p * cy

    do concurrent (py = 1:h_px, px = 1:w_px) local(ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, mr, mg, mb, scan_m)
      ndx = (2.0_sp * (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp) - 1.0_sp) * 0.54_sp * asp
      ndy = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)) * 0.54_sp
      dx = fx + ndx * rx + ndy * ux
      dy = fy + ndx * ry + ndy * uy
      dz = fz + ndx * rz + ndy * uz
      inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dy * dy + dz * dz))
      call trace_night_ray(sim, lf, dx * inv_d, dy * inv_d, dz * inv_d, nsteps, px, py, cr, cg, cb)
      cr = max(0.0_sp, cr); cg = max(0.0_sp, cg); cb = max(0.0_sp, cb)
      mr = (cr * (2.51_sp * cr + 0.03_sp)) / (cr * (2.43_sp * cr + 0.59_sp) + 0.14_sp)
      mg = (cg * (2.51_sp * cg + 0.03_sp)) / (cg * (2.43_sp * cg + 0.59_sp) + 0.14_sp)
      mb = (cb * (2.51_sp * cb + 0.03_sp)) / (cb * (2.43_sp * cb + 0.59_sp) + 0.14_sp)
      mr = max(0.0_sp, min(1.0_sp, mr)) ** 0.4545_sp
      mg = max(0.0_sp, min(1.0_sp, mg)) ** 0.4545_sp
      mb = max(0.0_sp, min(1.0_sp, mb)) ** 0.4545_sp
      scan_m = 1.0_sp
      if (disp_prof == DISPLAY_CRT .and. mod(py, 2) == 0) scan_m = 0.88_sp
      if (disp_prof == DISPLAY_VECTOR) scan_m = 1.10_sp
      if (disp_prof == DISPLAY_LCD) then
        mr = min(1.0_sp, mr + 0.015_sp)
        mg = min(1.0_sp, mg + 0.015_sp)
        mb = min(1.0_sp, mb + 0.015_sp)
      end if
      rgb(1, px, py) = max(0, min(255, nint(mr * 255.0_sp * scan_m)))
      rgb(2, px, py) = max(0, min(255, nint(mg * 255.0_sp * scan_m)))
      rgb(3, px, py) = max(0, min(255, nint(mb * 255.0_sp * scan_m)))
    end do
  end subroutine nightsky_render_rgb

end module swirltran_nightsky
