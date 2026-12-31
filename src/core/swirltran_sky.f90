!> Pure-Fortran 2018 ground-level ambient Cloud Watching sky engine (Waves 95-96).
!>
!> IMPORTANT SCIENTIFIC DISCLOSURE:
!> This scene renders synthetic procedural volumetric clouds and atmospheric
!> scattering optics for quiet ambient sky observation. It is NOT a cloud
!> microphysics solver or weather forecast (use `swirltran --demo clouds` for
!> the 2D Boussinesq moist convection solver).
!>
!> Architecture (100% pure standard Fortran 2018, zero external libraries):
!> - One-time deterministic 3D tileable Perlin-Worley cauliflower LUT bake
!>   (32^3 base shape + 32^3 high-frequency billow erosion, ~256 KB, L2-resident),
!>   keyed strictly by `seed` so 1x vs 10x playback is bit-for-bit identical at
!>   equal `sim_time_s`, and camera pan/tilt never advances `sim_time_s`.
!> - 7 WMO-inspired cloud families: Cumulus humilis, Cumulus & Cirrus, Coastal
!>   Stratocumulus, stationary orographic lee-wave Altocumulus lenticularis
!>   (air flows through a stationary wave envelope), Altocumulus undulatus
!>   (mackerel sky), Cirrus uncinus, and towering Cumulonimbus incus with anvil.
!> - 5 ground-level horizons (~16% bottom scale): Pacific Coast, Alpine Ridge,
!>   Green Meadow, Tropical Lagoon, and Open Desert, with drifting cloud shadows.
module swirltran_sky
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_light_field, only: light_field_t, light_field_reset, light_field_dir, &
       light_field_sample, light_field_sample_horizon, light_field_integrate_fill
  use swirltran_palette, only: DISPLAY_OLED, DISPLAY_CRT, DISPLAY_LCD, DISPLAY_VECTOR, ign_dither
  implicit none
  private

  public :: sky_sim_t
  public :: SKY_CLOUD_HUMILIS, SKY_CLOUD_CUMULUS_CIRRUS, SKY_CLOUD_STRATOCUMULUS, &
            SKY_CLOUD_LENTICULARIS, SKY_CLOUD_MACKEREL, SKY_CLOUD_CIRRUS, &
            SKY_CLOUD_CUMULONIMBUS, SKY_NUM_CLOUD_TYPES
  public :: SKY_SCENE_COAST, SKY_SCENE_MOUNTAIN, SKY_SCENE_MEADOW, &
            SKY_SCENE_TROPICAL, SKY_SCENE_DESERT, SKY_NUM_SCENES
  public :: SKY_TOD_DAWN, SKY_TOD_MORNING, SKY_TOD_NOON, SKY_TOD_GOLDEN, SKY_TOD_DUSK, SKY_NUM_TODS
  public :: sky_init, sky_step, sky_pan, sky_cycle_cloud_type, sky_cycle_time_of_day
  public :: sky_cycle_scene, sky_cycle_wind, sky_set_time_of_day
  public :: sky_cloud_type_name, sky_scene_name, sky_tod_name
  public :: sky_render_rgb, sky_render_scalar, sky_build_light_field, sky_sample_light_field

  integer, parameter :: SKY_CLOUD_HUMILIS        = 1
  integer, parameter :: SKY_CLOUD_CUMULUS_CIRRUS = 2
  integer, parameter :: SKY_CLOUD_STRATOCUMULUS  = 3
  integer, parameter :: SKY_CLOUD_LENTICULARIS   = 4
  integer, parameter :: SKY_CLOUD_MACKEREL       = 5
  integer, parameter :: SKY_CLOUD_CIRRUS         = 6
  integer, parameter :: SKY_CLOUD_CUMULONIMBUS   = 7
  integer, parameter :: SKY_NUM_CLOUD_TYPES      = 7

  integer, parameter :: SKY_SCENE_COAST    = 1
  integer, parameter :: SKY_SCENE_MOUNTAIN = 2
  integer, parameter :: SKY_SCENE_MEADOW   = 3
  integer, parameter :: SKY_SCENE_TROPICAL = 4
  integer, parameter :: SKY_SCENE_DESERT   = 5
  integer, parameter :: SKY_NUM_SCENES     = 5

  integer, parameter :: SKY_TOD_DAWN    = 1
  integer, parameter :: SKY_TOD_MORNING = 2
  integer, parameter :: SKY_TOD_NOON    = 3
  integer, parameter :: SKY_TOD_GOLDEN  = 4
  integer, parameter :: SKY_TOD_DUSK    = 5
  integer, parameter :: SKY_NUM_TODS    = 5

  integer, parameter :: LUT_N = 32
  integer, parameter :: SKY_ENV_AZ = 48
  integer, parameter :: SKY_ENV_EL = 12

  real(sp), parameter :: PI_SP     = 3.1415926535897932_sp
  real(sp), parameter :: TWO_PI_SP = 6.2831853071795865_sp
  real(sp), parameter :: DEG2RAD   = PI_SP / 180.0_sp
  real(sp), parameter :: R_EARTH   = 6371000.0_sp

  !> 6 non-collinear analytic dispersive gravity-capillary ripple components for water surfaces.
  real(sp), parameter :: SKY_RIP_KX(6) = [  0.142_sp, -0.187_sp,  0.311_sp, -0.274_sp,  0.483_sp, -0.439_sp ]
  real(sp), parameter :: SKY_RIP_KZ(6) = [  0.213_sp,  0.169_sp,  0.258_sp,  0.361_sp,  0.392_sp,  0.527_sp ]
  real(sp), parameter :: SKY_RIP_OM(6) = [  1.585_sp,  1.572_sp,  1.992_sp,  2.110_sp,  2.470_sp,  2.594_sp ]
  real(sp), parameter :: SKY_RIP_AM(6) = [  0.34_sp,   0.29_sp,   0.21_sp,   0.17_sp,   0.11_sp,   0.09_sp ]
  real(sp), parameter :: SKY_RIP_UX(6) = [  0.5547_sp, -0.7418_sp,  0.7695_sp, -0.6046_sp,  0.7764_sp, -0.6401_sp ]
  real(sp), parameter :: SKY_RIP_UZ(6) = [  0.8321_sp,  0.6706_sp,  0.6386_sp,  0.7965_sp,  0.6302_sp,  0.7683_sp ]

  type :: sky_sim_t
    integer(i64) :: seed = 2026_i64
    integer(i64) :: lut_seed = -1_i64
    integer :: step_count = 0
    integer :: cloud_type = SKY_CLOUD_HUMILIS
    integer :: scene_id = SKY_SCENE_COAST
    integer :: tod_preset = SKY_TOD_MORNING
    integer :: wind_preset = 2
    real(dp) :: sim_time_s = 0.0_dp
    real(sp) :: playback_speed = 1.0_sp
    real(sp) :: wind_ms = 11.5_sp
    real(sp) :: cam_yaw = 0.0_sp
    real(sp) :: cam_pitch = 0.29_sp
    real(sp) :: sun_elev_deg = 36.0_sp
    real(sp) :: sun_az_deg = -56.0_sp
    real(sp) :: seed_ox = 0.0_sp
    real(sp) :: seed_oz = 0.0_sp
    logical  :: lut_ready = .false.
    real(sp), allocatable :: base_lut(:, :, :)
    real(sp), allocatable :: detail_lut(:, :, :)
  end type sky_sim_t

contains

  pure function sky_cloud_type_name(kind_id) result(lbl)
    integer, intent(in) :: kind_id
    character(len=28) :: lbl
    select case (kind_id)
    case (SKY_CLOUD_HUMILIS);        lbl = 'Cumulus humilis'
    case (SKY_CLOUD_CUMULUS_CIRRUS); lbl = 'Cumulus & Cirrus'
    case (SKY_CLOUD_STRATOCUMULUS);  lbl = 'Coastal Stratocumulus'
    case (SKY_CLOUD_LENTICULARIS);   lbl = 'Altocumulus lenticularis'
    case (SKY_CLOUD_MACKEREL);       lbl = 'Altocumulus mackerel'
    case (SKY_CLOUD_CIRRUS);         lbl = 'Cirrus uncinus'
    case (SKY_CLOUD_CUMULONIMBUS);   lbl = 'Cumulonimbus incus'
    case default;                    lbl = 'Cumulus humilis'
    end select
  end function sky_cloud_type_name

  pure function sky_scene_name(sid) result(lbl)
    integer, intent(in) :: sid
    character(len=20) :: lbl
    select case (sid)
    case (SKY_SCENE_COAST);    lbl = 'Pacific Coast'
    case (SKY_SCENE_MOUNTAIN); lbl = 'Alpine Ridge'
    case (SKY_SCENE_MEADOW);   lbl = 'Green Meadow'
    case (SKY_SCENE_TROPICAL); lbl = 'Tropical Lagoon'
    case (SKY_SCENE_DESERT);   lbl = 'Open Desert'
    case default;              lbl = 'Pacific Coast'
    end select
  end function sky_scene_name

  pure function sky_tod_name(tod_id) result(lbl)
    integer, intent(in) :: tod_id
    character(len=16) :: lbl
    select case (tod_id)
    case (SKY_TOD_DAWN);    lbl = 'Dawn'
    case (SKY_TOD_MORNING); lbl = 'Late Morning'
    case (SKY_TOD_NOON);    lbl = 'Midday'
    case (SKY_TOD_GOLDEN);  lbl = 'Golden Hour'
    case (SKY_TOD_DUSK);    lbl = 'Twilight Dusk'
    case default;           lbl = 'Late Morning'
    end select
  end function sky_tod_name

  pure subroutine sky_set_time_of_day(sim, tod_id)
    type(sky_sim_t), intent(inout) :: sim
    integer, intent(in) :: tod_id
    integer :: t
    t = max(1, min(SKY_NUM_TODS, tod_id))
    sim%tod_preset = t
    select case (t)
    case (SKY_TOD_DAWN)
      sim%sun_elev_deg = 8.5_sp;  sim%sun_az_deg = -46.0_sp
    case (SKY_TOD_MORNING)
      sim%sun_elev_deg = 36.0_sp; sim%sun_az_deg = -56.0_sp
    case (SKY_TOD_NOON)
      sim%sun_elev_deg = 58.0_sp; sim%sun_az_deg = -28.0_sp
    case (SKY_TOD_GOLDEN)
      sim%sun_elev_deg = 6.5_sp;  sim%sun_az_deg = -36.0_sp
    case (SKY_TOD_DUSK)
      sim%sun_elev_deg = 1.8_sp;  sim%sun_az_deg = -32.0_sp
    end select
  end subroutine sky_set_time_of_day

  pure subroutine sky_cycle_cloud_type(sim)
    type(sky_sim_t), intent(inout) :: sim
    sim%cloud_type = mod(sim%cloud_type, SKY_NUM_CLOUD_TYPES) + 1
  end subroutine sky_cycle_cloud_type

  pure subroutine sky_cycle_scene(sim)
    type(sky_sim_t), intent(inout) :: sim
    sim%scene_id = mod(sim%scene_id, SKY_NUM_SCENES) + 1
  end subroutine sky_cycle_scene

  pure subroutine sky_cycle_time_of_day(sim)
    type(sky_sim_t), intent(inout) :: sim
    call sky_set_time_of_day(sim, mod(sim%tod_preset, SKY_NUM_TODS) + 1)
  end subroutine sky_cycle_time_of_day

  pure subroutine sky_cycle_wind(sim)
    type(sky_sim_t), intent(inout) :: sim
    sim%wind_preset = mod(sim%wind_preset, 3) + 1
    select case (sim%wind_preset)
    case (1); sim%wind_ms = 6.0_sp
    case (2); sim%wind_ms = 11.5_sp
    case default; sim%wind_ms = 24.0_sp
    end select
  end subroutine sky_cycle_wind

  !> Overflow-proof (-ftrapv safe) 3D integer hash in [0, 1) with salt.
  pure real(sp) function hash3_s(ix, iy, iz, salt) result(v)
    integer, intent(in) :: ix, iy, iz, salt
    integer(i64) :: n, mx, my, mz, ms
    mx = iand(int(ix, i64), 1073741823_i64)
    my = iand(int(iy, i64), 1073741823_i64)
    mz = iand(int(iz, i64), 1073741823_i64)
    ms = iand(int(salt, i64), 1073741823_i64)
    n = iand(mx * 374761393_i64, 2147483647_i64)
    n = ieor(n, iand(my * 668265263_i64, 2147483647_i64))
    n = ieor(n, iand(mz * 951274213_i64, 2147483647_i64))
    n = ieor(n, iand(ms * 159733467_i64, 2147483647_i64))
    n = ieor(n, shiftr(n, 13))
    n = iand(n * 1274126177_i64, 2147483647_i64)
    n = ieor(n, shiftr(n, 16))
    v = real(iand(n, 16777215_i64), sp) / 16777216.0_sp
  end function hash3_s

  !> Seamless tileable 3D inverted Worley cellular billow at integer period P.
  pure real(sp) function worley3_tile(ux, uy, uz, period, salt) result(w)
    real(sp), intent(in) :: ux, uy, uz
    integer, intent(in) :: period, salt
    real(sp) :: px, py, pz, fx, fy, fz, jx, jy, jz, dx, dy, dz, d2, min_d2
    integer :: cx, cy, cz, ox, oy, oz, nx, ny, nz

    px = ux * real(period, sp)
    py = uy * real(period, sp)
    pz = uz * real(period, sp)
    cx = floor(px); cy = floor(py); cz = floor(pz)
    fx = px - real(cx, sp); fy = py - real(cy, sp); fz = pz - real(cz, sp)

    min_d2 = 4.0_sp
    do oz = -1, 1
      nz = modulo(cz + oz, period)
      do oy = -1, 1
        ny = modulo(cy + oy, period)
        do ox = -1, 1
          nx = modulo(cx + ox, period)
          jx = 0.08_sp + 0.84_sp * hash3_s(nx, ny, nz, salt)
          jy = 0.08_sp + 0.84_sp * hash3_s(nx, ny, nz, salt + 101)
          jz = 0.08_sp + 0.84_sp * hash3_s(nx, ny, nz, salt + 211)
          dx = real(ox, sp) + jx - fx
          dy = real(oy, sp) + jy - fy
          dz = real(oz, sp) + jz - fz
          d2 = dx * dx + dy * dy + dz * dz
          if (d2 < min_d2) min_d2 = d2
        end do
      end do
    end do
    w = max(0.0_sp, 1.0_sp - min(1.0_sp, sqrt(min_d2)))
    w = w * w * (2.0_sp - w)
  end function worley3_tile

  !> Seamless tileable 3D quintic value noise at integer period P.
  pure real(sp) function value3_tile(ux, uy, uz, period, salt) result(v)
    real(sp), intent(in) :: ux, uy, uz
    integer, intent(in) :: period, salt
    integer :: ix0, iy0, iz0, ix1, iy1, iz1
    real(sp) :: px, py, pz, fx, fy, fz, tx, ty, tz
    real(sp) :: c000, c100, c010, c110, c001, c101, c011, c111
    real(sp) :: x00, x10, x01, x11, y0, y1

    px = ux * real(period, sp); py = uy * real(period, sp); pz = uz * real(period, sp)
    ix0 = modulo(floor(px), period); ix1 = modulo(ix0 + 1, period)
    iy0 = modulo(floor(py), period); iy1 = modulo(iy0 + 1, period)
    iz0 = modulo(floor(pz), period); iz1 = modulo(iz0 + 1, period)
    fx = px - real(floor(px), sp)
    fy = py - real(floor(py), sp)
    fz = pz - real(floor(pz), sp)
    tx = fx * fx * fx * (fx * (fx * 6.0_sp - 15.0_sp) + 10.0_sp)
    ty = fy * fy * fy * (fy * (fy * 6.0_sp - 15.0_sp) + 10.0_sp)
    tz = fz * fz * fz * (fz * (fz * 6.0_sp - 15.0_sp) + 10.0_sp)

    c000 = hash3_s(ix0, iy0, iz0, salt); c100 = hash3_s(ix1, iy0, iz0, salt)
    c010 = hash3_s(ix0, iy1, iz0, salt); c110 = hash3_s(ix1, iy1, iz0, salt)
    c001 = hash3_s(ix0, iy0, iz1, salt); c101 = hash3_s(ix1, iy0, iz1, salt)
    c011 = hash3_s(ix0, iy1, iz1, salt); c111 = hash3_s(ix1, iy1, iz1, salt)

    x00 = c000 + (c100 - c000) * tx; x10 = c010 + (c110 - c010) * tx
    x01 = c001 + (c101 - c001) * tx; x11 = c011 + (c111 - c011) * tx
    y0  = x00 + (x10 - x00) * ty;    y1  = x01 + (x11 - x01) * ty
    v   = y0 + (y1 - y0) * tz
  end function value3_tile

  !> Bake deterministic 3D Perlin-Worley base and high-frequency billow erosion LUTs.
  pure subroutine bake_cloud_luts(sim)
    type(sky_sim_t), intent(inout) :: sim
    integer :: ix, iy, iz, salt
    real(sp) :: ux, uy, uz, p1, p2, w1, w2, w3, w4, fbm_w, pw

    if (sim%lut_ready .and. sim%lut_seed == sim%seed .and. &
        allocated(sim%base_lut) .and. allocated(sim%detail_lut)) return

    if (.not. allocated(sim%base_lut)) allocate(sim%base_lut(0:LUT_N-1, 0:LUT_N-1, 0:LUT_N-1))
    if (.not. allocated(sim%detail_lut)) allocate(sim%detail_lut(0:LUT_N-1, 0:LUT_N-1, 0:LUT_N-1))
    salt = int(modulo(iand(sim%seed, 1073741823_i64), 99991_i64))

    do concurrent (iz = 0:LUT_N-1, iy = 0:LUT_N-1, ix = 0:LUT_N-1) &
         local(ux, uy, uz, p1, p2, w1, w2, w3, w4, fbm_w, pw)
      ux = (real(ix, sp) + 0.5_sp) / real(LUT_N, sp)
      uy = (real(iy, sp) + 0.5_sp) / real(LUT_N, sp)
      uz = (real(iz, sp) + 0.5_sp) / real(LUT_N, sp)

      p1 = value3_tile(ux, uy, uz, 4, salt + 17)
      p2 = value3_tile(ux, uy, uz, 8, salt + 43)
      w1 = worley3_tile(ux, uy, uz, 4, salt + 71)
      w2 = worley3_tile(ux, uy, uz, 8, salt + 131)
      w3 = worley3_tile(ux, uy, uz, 12, salt + 197)
      fbm_w = 0.58_sp * w1 + 0.28_sp * w2 + 0.14_sp * w3
      pw = 0.36_sp * (0.65_sp * p1 + 0.35_sp * p2) + 0.64_sp * fbm_w
      sim%base_lut(ix, iy, iz) = max(0.0_sp, min(1.0_sp, (pw - 0.16_sp) / 0.78_sp))

      w2 = worley3_tile(ux, uy, uz, 6, salt + 313)
      w3 = worley3_tile(ux, uy, uz, 12, salt + 419)
      w4 = worley3_tile(ux, uy, uz, 16, salt + 521)
      sim%detail_lut(ix, iy, iz) = max(0.0_sp, min(1.0_sp, &
           0.55_sp * w2 + 0.30_sp * w3 + 0.15_sp * w4))
    end do
    sim%lut_seed = sim%seed
    sim%lut_ready = .true.
  end subroutine bake_cloud_luts

  !> Fast wrap-around trilinear lookup into a 32^3 periodic LUT.
  pure real(sp) function sample_lut3(lut, x, y, z) result(v)
    real(sp), intent(in) :: lut(0:LUT_N-1, 0:LUT_N-1, 0:LUT_N-1)
    real(sp), intent(in) :: x, y, z
    real(sp) :: sx, sy, sz, fx, fy, fz
    integer :: x0, y0, z0, x1, y1, z1
    real(sp) :: c00, c10, c01, c11, c0, c1

    sx = modulo(x, 1.0_sp) * real(LUT_N, sp)
    sy = modulo(y, 1.0_sp) * real(LUT_N, sp)
    sz = modulo(z, 1.0_sp) * real(LUT_N, sp)
    x0 = modulo(floor(sx), LUT_N); x1 = iand(x0 + 1, LUT_N - 1)
    y0 = modulo(floor(sy), LUT_N); y1 = iand(y0 + 1, LUT_N - 1)
    z0 = modulo(floor(sz), LUT_N); z1 = iand(z0 + 1, LUT_N - 1)
    fx = sx - real(floor(sx), sp)
    fy = sy - real(floor(sy), sp)
    fz = sz - real(floor(sz), sp)

    c00 = lut(x0, y0, z0) + (lut(x1, y0, z0) - lut(x0, y0, z0)) * fx
    c10 = lut(x0, y1, z0) + (lut(x1, y1, z0) - lut(x0, y1, z0)) * fx
    c01 = lut(x0, y0, z1) + (lut(x1, y0, z1) - lut(x0, y0, z1)) * fx
    c11 = lut(x0, y1, z1) + (lut(x1, y1, z1) - lut(x0, y1, z1)) * fx
    c0  = c00 + (c10 - c00) * fy
    c1  = c01 + (c11 - c01) * fy
    v   = c0 + (c1 - c0) * fz
  end function sample_lut3

  !> Initialize deterministic ground-level Cloud Watching scene.
  pure subroutine sky_init(sim, seed, cloud_type, tod, scene_id)
    type(sky_sim_t), intent(inout) :: sim
    integer(i64), intent(in) :: seed
    integer, intent(in), optional :: cloud_type, tod, scene_id
    integer(i64) :: s_mix

    sim%seed = seed
    s_mix = modulo(iand(seed, 1073741823_i64) * 2654435761_i64 + 17_i64, 1000003_i64)
    sim%seed_ox = real(mod(s_mix, 4099_i64), sp) * 73.17_sp
    sim%seed_oz = real(mod(s_mix / 13_i64, 4099_i64), sp) * 91.53_sp
    sim%step_count = 0
    sim%sim_time_s = 0.0_dp
    sim%playback_speed = 1.0_sp
    sim%wind_preset = 2
    sim%wind_ms = 11.5_sp
    sim%cam_yaw = 0.0_sp
    sim%cam_pitch = 0.29_sp
    if (present(cloud_type)) then
      sim%cloud_type = max(1, min(SKY_NUM_CLOUD_TYPES, cloud_type))
    else
      sim%cloud_type = SKY_CLOUD_HUMILIS
    end if
    if (present(scene_id)) then
      sim%scene_id = max(1, min(SKY_NUM_SCENES, scene_id))
    else
      sim%scene_id = SKY_SCENE_COAST
    end if
    if (present(tod)) then
      call sky_set_time_of_day(sim, tod)
    else
      call sky_set_time_of_day(sim, SKY_TOD_MORNING)
    end if
    call bake_cloud_luts(sim)
  end subroutine sky_init

  !> Advance simulated clock strictly via sim_time_s so 1x and 10x match bit-for-bit.
  pure subroutine sky_step(sim, dt_s)
    type(sky_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: dt_s
    real(dp) :: h

    h = 0.28_dp
    if (present(dt_s)) then
      if (ieee_is_finite(dt_s)) h = max(0.0_dp, min(3600.0_dp, dt_s))
    end if
    sim%step_count = sim%step_count + 1
    sim%sim_time_s = sim%sim_time_s + h * real(max(0.0_sp, min(64.0_sp, sim%playback_speed)), dp)
  end subroutine sky_step

  !> Adjust camera viewing direction without ever advancing sim_time_s.
  pure subroutine sky_pan(sim, dyaw, dpitch)
    type(sky_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: dyaw, dpitch
    if (ieee_is_finite(dyaw)) sim%cam_yaw = modulo(sim%cam_yaw + dyaw + PI_SP, TWO_PI_SP) - PI_SP
    if (ieee_is_finite(dpitch)) sim%cam_pitch = max(-0.02_sp, min(1.22_sp, sim%cam_pitch + dpitch))
  end subroutine sky_pan

  !> Non-repeating smooth C2 quintic 2D value noise in [0, 1].
  pure real(sp) function noise2_sp(x, z, salt) result(v)
    real(sp), intent(in) :: x, z
    integer, intent(in) :: salt
    integer :: ix, iz
    real(sp) :: fx, fz, ux, uz, c00, c10, c01, c11, x0, x1

    ix = floor(x); iz = floor(z)
    fx = x - real(ix, sp); fz = z - real(iz, sp)
    ux = fx * fx * fx * (fx * (fx * 6.0_sp - 15.0_sp) + 10.0_sp)
    uz = fz * fz * fz * (fz * (fz * 6.0_sp - 15.0_sp) + 10.0_sp)
    c00 = hash3_s(ix,     0, iz,     salt)
    c10 = hash3_s(ix + 1, 0, iz,     salt)
    c01 = hash3_s(ix,     0, iz + 1, salt)
    c11 = hash3_s(ix + 1, 0, iz + 1, salt)
    x0 = c00 + (c10 - c00) * ux
    x1 = c01 + (c11 - c01) * ux
    v  = x0 + (x1 - x0) * uz
  end function noise2_sp

  !> Non-repeating rotated 2D FBM with irrational angle to eliminate axis alignment.
  pure real(sp) function fbm2_rot(x, z, octaves, salt) result(acc)
    real(sp), intent(in) :: x, z
    integer, intent(in) :: octaves, salt
    real(sp) :: px, pz, nx, nz, amp, norm
    integer :: k

    px = x; pz = z; amp = 0.5_sp; acc = 0.0_sp; norm = 0.0_sp
    do k = 1, octaves
      acc = acc + amp * noise2_sp(px, pz, salt + k * 37)
      norm = norm + amp
      nx = 1.61_sp * px - 1.21_sp * pz + 17.3_sp
      nz = 1.21_sp * px + 1.61_sp * pz + 31.7_sp
      px = nx; pz = nz
      amp = amp * 0.5_sp
    end do
    acc = acc / max(1.0e-5_sp, norm)
  end function fbm2_rot

  pure real(sp) function smoothstep_sp(e0, e1, x) result(t)
    real(sp), intent(in) :: e0, e1, x
    real(sp) :: u
    u = max(0.0_sp, min(1.0_sp, (x - e0) / max(1.0e-5_sp, e1 - e0)))
    t = u * u * (3.0_sp - 2.0_sp * u)
  end function smoothstep_sp

  pure real(sp) function hg_phase(cos_t, g) result(p)
    real(sp), intent(in) :: cos_t, g
    real(sp) :: g2, denom
    g2 = g * g
    denom = max(0.03_sp, 1.0_sp + g2 - 2.0_sp * g * cos_t)
    p = (1.0_sp - g2) / (4.0_sp * PI_SP * denom * sqrt(denom))
  end function hg_phase

  !> Ray-sphere exit distance from ground observer (0, R_EARTH, 0) to shell R_EARTH + h_m.
  pure real(sp) function shell_dist(dy, h_m) result(dist)
    real(sp), intent(in) :: dy, h_m
    real(sp) :: b, c
    b = R_EARTH * dy
    c = h_m * (2.0_sp * R_EARTH + h_m)
    dist = -b + sqrt(max(0.0_sp, b * b + c))
  end function shell_dist

  !> Cheap 2D cloud shadow transmission [0.42, 1.0] projected onto sea/land surface.
  pure real(sp) function ground_cloud_shadow(sim, gx, gz, sx, sy, sz) result(sh)
    type(sky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: gx, gz, sx, sy, sz
    real(sp) :: h_ref, t_s, px, pz, cov_r
    if (sim%cloud_type == SKY_CLOUD_CIRRUS .or. sim%cloud_type == SKY_CLOUD_LENTICULARIS) then
      sh = 1.0_sp
      return
    end if
    h_ref = 1550.0_sp / max(0.18_sp, sy)
    t_s = real(sim%sim_time_s, sp)
    px = gx + sx * h_ref - sim%wind_ms * t_s + sim%seed_ox * 23.0_sp + 1450.0_sp
    pz = gz + sz * h_ref - sim%wind_ms * 0.22_sp * t_s + sim%seed_oz * 23.0_sp - 2100.0_sp
    cov_r = fbm2_rot(px * 0.00021_sp, pz * 0.00021_sp, 2, 307)
    sh = 1.0_sp - 0.46_sp * smoothstep_sp(0.47_sp, 0.72_sp, cov_r)
  end function ground_cloud_shadow

  !> Evaluate volumetric cloud extinction coefficient (1/m) at world position (wx, wy_alt, wz).
  !> Pure function of (sim%seed, sim%cloud_type, sim%sim_time_s, wx, wy_alt, wz).
  pure subroutine sample_cloud_density(sim, wx, wy_alt, wz, h_base, h_top, detail_on, near_on, rho, cov_out)
    type(sky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: wx, wy_alt, wz, h_base, h_top
    logical, intent(in) :: detail_on, near_on
    real(sp), intent(out) :: rho, cov_out
    real(sp) :: h_norm, t_s, shear_u, shear_v, ax, az, cov_raw, cov, top_h
    real(sp) :: base_fade, top_fade, h_prof, base_v, det1, det2, warp_x, warp_z, rise_y
    real(sp) :: shaped, edge_erode, dx_c, dz_c, r2, disc1, disc2, disc3, flow_v
    real(sp) :: wave_r, wave_c, anvil_r, col_r, rad_d, core_env

    rho = 0.0_sp
    cov_out = 0.0_sp
    h_norm = (wy_alt - h_base) / max(100.0_sp, h_top - h_base)
    if (h_norm <= 0.0_sp .or. h_norm >= 1.0_sp) return
    t_s = real(sim%sim_time_s, sp)

    ! Special WMO Genus 4: Stationary Orographic Lee-Wave Altocumulus lenticularis!
    ! The stacked laminar almond caps stay anchored over the mountain peak while air streams through.
    if (sim%cloud_type == SKY_CLOUD_LENTICULARIS) then
      ! Primary standing wave cap (hovering majestically over left-center alpine peak).
      dx_c = (wx + 1800.0_sp) / 4800.0_sp
      dz_c = (wz - 14500.0_sp) / 2100.0_sp
      r2 = dx_c * dx_c + dz_c * dz_c
      ! Three tapered laminar almond layers with gentle downwind tilt.
      disc1 = exp(-r2 * 1.35_sp) * exp(-((h_norm - 0.25_sp) / 0.11_sp)**2)
      disc2 = exp(-(dx_c * 1.28_sp - 0.10_sp)**2 * 1.50_sp - (dz_c * 1.25_sp)**2 * 1.50_sp) * &
              exp(-((h_norm - 0.51_sp) / 0.10_sp)**2)
      disc3 = exp(-(dx_c * 1.65_sp - 0.20_sp)**2 * 1.75_sp - (dz_c * 1.60_sp)**2 * 1.75_sp) * &
              exp(-((h_norm - 0.74_sp) / 0.09_sp)**2)
      ! Secondary downwind harmonic lee wave saucer (right) + wispy lee-wave tail.
      dx_c = (wx - 6800.0_sp) / 3600.0_sp
      dz_c = (wz - 18500.0_sp) / 1800.0_sp
      r2 = dx_c * dx_c + dz_c * dz_c
      cov = max(disc1, 0.90_sp * disc2, 0.76_sp * disc3, &
                0.86_sp * exp(-r2 * 1.45_sp) * exp(-((h_norm - 0.44_sp) / 0.11_sp)**2))
      cov_out = cov
      if (cov <= 0.03_sp) return
      ! Smooth laminar aerodynamic streamline filaments visibly flowing THROUGH the stationary wave cap.
      ax = wx - sim%wind_ms * 1.85_sp * t_s
      az = wz - sim%wind_ms * 0.22_sp * t_s
      flow_v = sample_lut3(sim%base_lut, ax * 0.00014_sp, wy_alt * 0.00062_sp, az * 0.00048_sp)
      shaped = cov * (0.72_sp + 0.36_sp * flow_v) - 0.12_sp
      if (shaped <= 0.0_sp) return
      rho = min(1.0_sp, shaped * 1.75_sp) * 0.0068_sp
      return
    end if

    ! Special WMO Genus 7: Towering Cumulonimbus incus (distant supercell + flat stratospheric anvil).
    if (sim%cloud_type == SKY_CLOUD_CUMULONIMBUS) then
      ! Place distant supercell 31 km downrange so full base -> cauliflower turret -> anvil + blue sky above fits in frame!
      dx_c = wx - 1400.0_sp - sim%wind_ms * 0.28_sp * t_s
      dz_c = wz - 31000.0_sp - sim%wind_ms * 0.08_sp * t_s
      ! Upper-level jet stream shears the glaciated anvil gracefully downwind (right).
      dx_c = dx_c - 7200.0_sp * max(0.0_sp, h_norm - 0.56_sp)**1.15_sp
      ! Slightly elliptical in Z so anvil spreads dramatically left-to-right without hanging over camera.
      rad_d = sqrt(dx_c * dx_c + (dz_c * 1.65_sp)**2)
      col_r   = 4600.0_sp * (1.10_sp - 0.34_sp * smoothstep_sp(0.10_sp, 0.54_sp, h_norm))
      anvil_r = 12200.0_sp * smoothstep_sp(0.55_sp, 0.80_sp, h_norm) * &
                (1.0_sp - 0.30_sp * smoothstep_sp(0.86_sp, 1.0_sp, h_norm))
      core_env = max(1.0_sp - smoothstep_sp(col_r * 0.25_sp, col_r * 1.25_sp, rad_d), &
                     0.94_sp * (1.0_sp - smoothstep_sp(max(600.0_sp, anvil_r * 0.28_sp), &
                                                       max(1200.0_sp, anvil_r * 1.22_sp), rad_d)) * &
                     smoothstep_sp(0.54_sp, 0.72_sp, h_norm))
      base_fade = smoothstep_sp(0.0_sp, 0.06_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.84_sp, 0.99_sp, h_norm)
      cov = core_env * base_fade * top_fade
      ! Flanking fair-weather cumulus humilis below 2.4 km gives atmospheric depth & scale.
      if (h_norm < 0.20_sp) then
        ax = wx - sim%wind_ms * t_s + sim%seed_ox * 23.0_sp + 1450.0_sp
        az = wz - sim%wind_ms * 0.22_sp * t_s + sim%seed_oz * 23.0_sp - 2100.0_sp
        cov_raw = fbm2_rot(ax * 0.00021_sp, az * 0.00021_sp, 2, 307)
        cov = max(cov, 0.72_sp * smoothstep_sp(0.52_sp, 0.76_sp, cov_raw) * &
                  smoothstep_sp(0.0_sp, 0.035_sp, h_norm) * (1.0_sp - smoothstep_sp(0.09_sp, 0.20_sp, h_norm)))
      end if
      cov_out = cov
      if (cov <= 0.015_sp) return
      rise_y = wy_alt * 0.00020_sp - t_s * 0.0018_sp
      base_v = sample_lut3(sim%base_lut, &
           (wx - sim%wind_ms * 0.35_sp * t_s) * 0.00018_sp, rise_y, wz * 0.00018_sp)
      shaped = cov * (0.50_sp + 0.74_sp * base_v) - 0.12_sp
      if (shaped <= 0.0_sp) return
      if (detail_on) then
        det1 = sample_lut3(sim%detail_lut, &
             wx * 0.00060_sp, rise_y * 2.5_sp, wz * 0.00060_sp)
        shaped = shaped - (0.10_sp + 0.16_sp * (1.0_sp - smoothstep_sp(0.62_sp, 0.86_sp, h_norm))) * &
                 (1.0_sp - det1) * (1.0_sp - smoothstep_sp(0.02_sp, 0.55_sp, shaped))
      end if
      if (shaped <= 0.0_sp) return
      ! Smooth density taper (softer optical depth in silky glaciated anvil top -> luminous white!).
      rho = min(1.0_sp, shaped * 1.75_sp) * (0.0072_sp - 0.0028_sp * smoothstep_sp(0.58_sp, 0.82_sp, h_norm))
      return
    end if

    ! Height-dependent wind shear tilts upper cloud turrets gently downwind.
    shear_u = sim%wind_ms * (1.0_sp + 0.34_sp * h_norm)
    shear_v = sim%wind_ms * (0.22_sp + 0.14_sp * h_norm)
    ax = wx - shear_u * t_s + sim%seed_ox * 23.0_sp + 1450.0_sp
    az = wz - shear_v * t_s + sim%seed_oz * 23.0_sp - 2100.0_sp

    ! Special WMO Genus 5: Altocumulus undulatus (organic dappled Mackerel Sky wavelets).
    if (sim%cloud_type == SKY_CLOUD_MACKEREL) then
      warp_x = 3200.0_sp * (fbm2_rot(ax * 0.00018_sp, az * 0.00018_sp, 2, 743) - 0.5_sp)
      warp_z = 3200.0_sp * (fbm2_rot(ax * 0.00018_sp + 5.7_sp, az * 0.00018_sp + 2.3_sp, 2, 757) - 0.5_sp)
      wave_r = 0.5_sp + 0.5_sp * sin(((ax + warp_x) * 0.72_sp + (az + warp_z) * 0.69_sp) * 0.0029_sp)
      wave_c = 0.5_sp + 0.5_sp * sin((-(ax - warp_z * 0.7_sp) * 0.65_sp + (az + warp_x * 0.7_sp) * 0.76_sp) * 0.0036_sp)
      cov_raw = fbm2_rot(ax * 0.00015_sp, az * 0.00015_sp, 3, 751)
      cov = smoothstep_sp(0.36_sp, 0.74_sp, cov_raw) * &
            smoothstep_sp(0.28_sp, 0.84_sp, 0.54_sp * wave_r + 0.46_sp * wave_c)
      base_fade = smoothstep_sp(0.0_sp, 0.24_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.42_sp, 0.92_sp, h_norm)
      h_prof = base_fade * top_fade
      cov_out = cov
      if (cov <= 0.02_sp .or. h_prof <= 0.02_sp) return
      base_v = sample_lut3(sim%base_lut, ax * 0.00052_sp, wy_alt * 0.00052_sp - t_s * 0.0007_sp, az * 0.00052_sp)
      shaped = cov * h_prof * (0.42_sp + 0.76_sp * base_v) - 0.12_sp
      if (shaped <= 0.0_sp) return
      rho = min(1.0_sp, shaped * 1.95_sp) * 0.0058_sp
      return
    end if

    ! Standard low/mid cumulus & stratocumulus families.
    if (sim%cloud_type == SKY_CLOUD_STRATOCUMULUS) then
      cov_raw = fbm2_rot(ax * 0.00018_sp + t_s * 0.00012_sp, az * 0.00025_sp, 3, 701)
      cov = smoothstep_sp(0.39_sp, 0.68_sp, cov_raw)
      top_h = 0.45_sp + 0.45_sp * cov
      base_fade = smoothstep_sp(0.0_sp, 0.13_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.32_sp * top_h, top_h, h_norm)
      h_prof = base_fade * top_fade
    else if (sim%cloud_type == SKY_CLOUD_CUMULUS_CIRRUS) then
      cov_raw = fbm2_rot(ax * 0.00019_sp, az * 0.00019_sp, 3, 503)
      cov = smoothstep_sp(0.45_sp, 0.72_sp, cov_raw)
      top_h = 0.34_sp + 0.64_sp * cov
      base_fade = smoothstep_sp(0.0_sp, 0.065_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.26_sp * top_h, top_h, h_norm)
      h_prof = base_fade * top_fade
    else if (sim%cloud_type == SKY_CLOUD_CIRRUS) then
      ! Pure Cirrus uncinus mode suppresses low cumulus so high ice streaks dominate the sky.
      return
    else
      ! Default: WMO Cumulus humilis - flat condensation base + modest cauliflower puffs (~38% cover).
      cov_raw = fbm2_rot(ax * 0.00021_sp, az * 0.00021_sp, 3, 307)
      cov = smoothstep_sp(0.455_sp, 0.72_sp, cov_raw)
      top_h = 0.32_sp + 0.56_sp * cov
      base_fade = smoothstep_sp(0.0_sp, 0.065_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.28_sp * top_h, top_h, h_norm)
      h_prof = base_fade * top_fade
    end if

    cov_out = cov
    if (cov <= 0.01_sp .or. h_prof <= 0.01_sp) return

    warp_x = 0.14_sp * (noise2_sp(ax * 0.00015_sp + 4.1_sp, az * 0.00015_sp, 811) - 0.5_sp)
    warp_z = 0.14_sp * (noise2_sp(ax * 0.00015_sp, az * 0.00015_sp + 9.7_sp, 823) - 0.5_sp)
    rise_y = wy_alt * 0.00034_sp - t_s * 0.00115_sp

    base_v = sample_lut3(sim%base_lut, &
         ax * 0.000285_sp + warp_x, rise_y, az * 0.000285_sp + warp_z)

    shaped = base_v * h_prof - (1.0_sp - cov) * (0.36_sp + 0.24_sp * h_norm)
    if (shaped <= 0.0_sp) return

    if (detail_on) then
      det1 = sample_lut3(sim%detail_lut, &
           ax * 0.00095_sp - t_s * 0.00042_sp, rise_y * 2.5_sp, az * 0.00095_sp + t_s * 0.00031_sp)
      det2 = sample_lut3(sim%detail_lut, &
           ax * 0.00215_sp + 0.37_sp, rise_y * 5.2_sp - t_s * 0.0009_sp, az * 0.00215_sp + 0.71_sp)
      if (near_on) then
        ! Extra near-field billow crispness for clouds sailing directly overhead (< 4.8 km).
        det2 = 0.55_sp * det2 + 0.45_sp * sample_lut3(sim%detail_lut, &
               ax * 0.0042_sp + 0.19_sp, rise_y * 8.4_sp, az * 0.0042_sp + 0.63_sp)
      end if
      edge_erode = (0.16_sp + 0.34_sp * h_norm) * (1.0_sp - (0.64_sp * det1 + 0.36_sp * det2))
      shaped = shaped - edge_erode * (1.0_sp - smoothstep_sp(0.02_sp, 0.52_sp, shaped))
    end if

    if (shaped <= 0.0_sp) return
    rho = min(1.0_sp, shaped * 2.35_sp)
    rho = rho * merge(0.0068_sp, 0.0098_sp, sim%cloud_type == SKY_CLOUD_STRATOCUMULUS)
  end subroutine sample_cloud_density

  !> Fast shadow-ray cloud density reusing locally smooth macro coverage `cov` (L2-cached LUT only).
  pure real(sp) function sample_cloud_shadow_density(sim, wx, wy_alt, wz, h_base, h_top, cov) result(rho)
    type(sky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: wx, wy_alt, wz, h_base, h_top, cov
    real(sp) :: h_norm, t_s, shear_u, shear_v, ax, az, top_h, base_fade, top_fade, h_prof
    real(sp) :: rise_y, base_v, shaped, dummy_cov

    rho = 0.0_sp
    if (sim%cloud_type == SKY_CLOUD_LENTICULARIS .or. sim%cloud_type == SKY_CLOUD_CUMULONIMBUS) then
      call sample_cloud_density(sim, wx, wy_alt, wz, h_base, h_top, .false., .false., rho, dummy_cov)
      return
    end if
    h_norm = (wy_alt - h_base) / max(100.0_sp, h_top - h_base)
    if (h_norm <= 0.0_sp .or. h_norm >= 1.0_sp .or. cov <= 0.01_sp) return

    if (sim%cloud_type == SKY_CLOUD_STRATOCUMULUS) then
      top_h = 0.45_sp + 0.45_sp * cov
      base_fade = smoothstep_sp(0.0_sp, 0.13_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.32_sp * top_h, top_h, h_norm)
    else if (sim%cloud_type == SKY_CLOUD_MACKEREL) then
      base_fade = smoothstep_sp(0.0_sp, 0.22_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.45_sp, 0.92_sp, h_norm)
    else if (sim%cloud_type == SKY_CLOUD_CUMULUS_CIRRUS) then
      top_h = 0.34_sp + 0.64_sp * cov
      base_fade = smoothstep_sp(0.0_sp, 0.065_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.26_sp * top_h, top_h, h_norm)
    else
      top_h = 0.32_sp + 0.56_sp * cov
      base_fade = smoothstep_sp(0.0_sp, 0.065_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.28_sp * top_h, top_h, h_norm)
    end if
    h_prof = base_fade * top_fade
    if (h_prof <= 0.01_sp) return

    t_s = real(sim%sim_time_s, sp)
    shear_u = sim%wind_ms * (1.0_sp + 0.34_sp * h_norm)
    shear_v = sim%wind_ms * (0.22_sp + 0.14_sp * h_norm)
    ax = wx - shear_u * t_s + sim%seed_ox * 23.0_sp + 1450.0_sp
    az = wz - shear_v * t_s + sim%seed_oz * 23.0_sp - 2100.0_sp
    rise_y = wy_alt * 0.00034_sp - t_s * 0.00115_sp

    base_v = sample_lut3(sim%base_lut, ax * 0.000285_sp, rise_y, az * 0.000285_sp)
    shaped = base_v * h_prof - (1.0_sp - cov) * (0.36_sp + 0.24_sp * h_norm)
    if (shaped <= 0.0_sp) return
    rho = min(1.0_sp, shaped * 2.35_sp) * merge(0.0068_sp, 0.0098_sp, sim%cloud_type == SKY_CLOUD_STRATOCUMULUS)
  end function sample_cloud_shadow_density

  !> Evaluate physical Rayleigh + Mie sky dome linear radiance for ray direction (dx, dy, dz).
  pure subroutine eval_sky_dome(dx, dy, dz, sx, sy, sz, tod, scene_id, include_disk, &
       sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b)
    real(sp), intent(in) :: dx, dy, dz, sx, sy, sz
    integer, intent(in) :: tod, scene_id
    logical, intent(in) :: include_disk
    real(sp), intent(out) :: sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b
    real(sp), intent(out) :: amb_r, amb_g, amb_b
    real(sp) :: y_cl, zen, mid_t, cos_t, sun_y, mie_halo, sun_disk, warm_w
    real(sp) :: zen_r, zen_g, zen_b, mid_r, mid_g, mid_b

    y_cl = max(0.0_sp, dy)
    zen  = y_cl ** 0.58_sp
    mid_t = smoothstep_sp(0.0_sp, 0.28_sp, y_cl)
    cos_t = max(-1.0_sp, min(1.0_sp, dx * sx + dy * sy + dz * sz))
    sun_y = max(0.01_sp, sy)

    select case (tod)
    case (SKY_TOD_DAWN)
      zen_r = 0.038_sp; zen_g = 0.105_sp; zen_b = 0.300_sp
      mid_r = 0.220_sp; mid_g = 0.290_sp; mid_b = 0.470_sp
      hz_r  = 0.860_sp; hz_g  = 0.530_sp; hz_b  = 0.380_sp
      sun_r = 1.650_sp; sun_g = 0.960_sp; sun_b = 0.540_sp
      amb_r = 0.260_sp; amb_g = 0.250_sp; amb_b = 0.360_sp
    case (SKY_TOD_NOON)
      zen_r = 0.016_sp; zen_g = 0.105_sp; zen_b = 0.430_sp
      mid_r = 0.095_sp; mid_g = 0.295_sp; mid_b = 0.650_sp
      hz_r  = 0.420_sp; hz_g  = 0.630_sp; hz_b  = 0.840_sp
      sun_r = 1.720_sp; sun_g = 1.660_sp; sun_b = 1.540_sp
      amb_r = 0.220_sp; amb_g = 0.340_sp; amb_b = 0.560_sp
    case (SKY_TOD_GOLDEN)
      zen_r = 0.030_sp; zen_g = 0.092_sp; zen_b = 0.280_sp
      mid_r = 0.210_sp; mid_g = 0.265_sp; mid_b = 0.410_sp
      hz_r  = 0.980_sp; hz_g  = 0.520_sp; hz_b  = 0.230_sp
      sun_r = 1.850_sp; sun_g = 0.920_sp; sun_b = 0.360_sp
      amb_r = 0.290_sp; amb_g = 0.240_sp; amb_b = 0.310_sp
    case (SKY_TOD_DUSK)
      zen_r = 0.016_sp; zen_g = 0.032_sp; zen_b = 0.135_sp
      mid_r = 0.145_sp; mid_g = 0.115_sp; mid_b = 0.255_sp
      hz_r  = 0.720_sp; hz_g  = 0.275_sp; hz_b  = 0.250_sp
      sun_r = 1.480_sp; sun_g = 0.520_sp; sun_b = 0.260_sp
      amb_r = 0.165_sp; amb_g = 0.125_sp; amb_b = 0.245_sp
    case default
      zen_r = 0.022_sp; zen_g = 0.125_sp; zen_b = 0.440_sp
      mid_r = 0.115_sp; mid_g = 0.320_sp; mid_b = 0.660_sp
      hz_r  = 0.450_sp; hz_g  = 0.650_sp; hz_b  = 0.840_sp
      sun_r = 1.750_sp; sun_g = 1.620_sp; sun_b = 1.380_sp
      amb_r = 0.235_sp; amb_g = 0.345_sp; amb_b = 0.540_sp
    end select

    ! Subtle biome atmospheric tint (crisper alpine cobalt, warmer desert dust haze).
    if (scene_id == SKY_SCENE_DESERT) then
      hz_r = min(1.15_sp, hz_r * 1.12_sp); hz_g = hz_g * 0.98_sp; hz_b = hz_b * 0.84_sp
    else if (scene_id == SKY_SCENE_MOUNTAIN) then
      zen_b = min(0.55_sp, zen_b * 1.10_sp)
    else if (scene_id == SKY_SCENE_TROPICAL) then
      mid_g = min(0.45_sp, mid_g * 1.08_sp); hz_g = min(0.85_sp, hz_g * 1.06_sp)
    end if

    sr = hz_r + (mid_r - hz_r) * mid_t
    sg = hz_g + (mid_g - hz_g) * mid_t
    sb = hz_b + (mid_b - hz_b) * mid_t
    sr = sr + (zen_r - sr) * zen
    sg = sg + (zen_g - sg) * zen
    sb = sb + (zen_b - sb) * zen

    warm_w = max(0.0_sp, cos_t)**3 * exp(-y_cl * 5.0_sp) * (1.0_sp - 0.50_sp * sun_y)
    sr = sr + warm_w * 0.42_sp * sun_r
    sg = sg + warm_w * 0.24_sp * sun_g
    sb = sb + warm_w * 0.07_sp * sun_b

    mie_halo = 0.055_sp * hg_phase(cos_t, 0.80_sp) + 0.016_sp * hg_phase(cos_t, 0.42_sp)
    sun_disk = smoothstep_sp(0.99992_sp, 0.999985_sp, cos_t) * 6.5_sp
    if ((.not. include_disk) .or. dy <= 0.0_sp) sun_disk = 0.0_sp
    sr = max(0.0_sp, sr + (mie_halo + sun_disk) * sun_r)
    sg = max(0.0_sp, sg + (mie_halo + sun_disk) * sun_g)
    sb = max(0.0_sp, sb + (mie_halo + sun_disk) * sun_b)
  end subroutine eval_sky_dome

  !> Render lower ground/water surface (dy <= 0) for each of the 5 landscapes with cloud shadows.
  pure subroutine eval_ground_surface(sim, light, dx, dy, dz, sx, sy, sz, &
       sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b, &
       cr_out, cg_out, cb_out)
    type(sky_sim_t), intent(in) :: sim
    type(light_field_t), intent(in) :: light
    real(sp), intent(in) :: dx, dy, dz, sx, sy, sz
    real(sp), intent(in) :: sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b
    real(sp), intent(out) :: cr_out, cg_out, cb_out
    real(sp) :: sea_d, rx, rz, w1, w2, w_nx, w_nz, ry, fres, cos_t, spec_s, fog_w, sh
    real(sp) :: refl_r, refl_g, refl_b, tex1, tex2, shallow_t, shade_l
    real(sp) :: dhdx, dhdz, amp_r, t_s, r_ph, r_c, nx, ny, nz, inv_n, ndotv
    real(sp) :: rdx, rdy, rdz, sun_eff, fill_r, fill_g, fill_b, az_r, sil_occ
    real(sp) :: d_hz_r, d_hz_g, d_hz_b, d_sr, d_sg, d_sb, d_ar, d_ag, d_ab, d_hr, d_hg, d_hb
    integer :: m

    sea_d = 42.0_sp / max(0.0025_sp, -dy)
    rx = dx * sea_d; rz = dz * sea_d
    sh = ground_cloud_shadow(sim, rx, rz, sx, sy, sz)
    if (light%coupled) then
      sun_eff = light%sun_trans * (0.45_sp + 0.55_sp * sh)
      fill_r = 0.68_sp * amb_r + 0.32_sp * light%fill(1)
      fill_g = 0.68_sp * amb_g + 0.32_sp * light%fill(2)
      fill_b = 0.68_sp * amb_b + 0.32_sp * light%fill(3)
      inv_n = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dz * dz))
      call eval_sky_dome(dx * inv_n, 0.0_sp, dz * inv_n, sx, sy, sz, sim%tod_preset, sim%scene_id, &
           .false., d_hz_r, d_hz_g, d_hz_b, d_sr, d_sg, d_sb, d_hr, d_hg, d_hb, d_ar, d_ag, d_ab)
    else
      sun_eff = sh
      fill_r = amb_r; fill_g = amb_g; fill_b = amb_b
      d_hz_r = hz_r; d_hz_g = hz_g; d_hz_b = hz_b
    end if

    if (sim%scene_id == SKY_SCENE_MEADOW) then
      ! Rolling sun-dappled Pacific Northwest green meadow with moving cloud shadows.
      tex1 = fbm2_rot(rx * 0.012_sp, rz * 0.012_sp, 3, 401)
      tex2 = noise2_sp(rx * 0.085_sp + real(sim%sim_time_s, sp) * 0.06_sp, rz * 0.085_sp, 419)
      shade_l = (0.34_sp + 0.66_sp * sun_eff * max(0.15_sp, sy)) * (0.76_sp + 0.36_sp * tex1 + 0.12_sp * tex2)
      cr_out = (0.048_sp + 0.036_sp * tex1) * sun_r * shade_l + 0.025_sp * fill_r
      cg_out = (0.095_sp + 0.055_sp * tex1) * sun_g * shade_l + 0.045_sp * fill_g
      cb_out = (0.032_sp + 0.016_sp * tex1) * sun_b * shade_l + 0.024_sp * fill_b
      if (light%coupled) then
        fog_w = 1.0_sp - exp(-sea_d * 0.00028_sp)
        if (-dy < 0.004_sp) fog_w = fog_w + (1.0_sp - fog_w) * (1.0_sp - smoothstep_sp(0.0_sp, 0.004_sp, -dy))
        cr_out = cr_out + fog_w * (d_hz_r - cr_out)
        cg_out = cg_out + fog_w * (d_hz_g - cg_out)
        cb_out = cb_out + fog_w * (d_hz_b - cb_out)
      else
        fog_w = exp(-max(0.0_sp, -dy) * 34.0_sp)
        cr_out = cr_out + fog_w * (hz_r * 0.78_sp - cr_out) * 0.72_sp
        cg_out = cg_out + fog_w * (hz_g * 0.80_sp - cg_out) * 0.72_sp
        cb_out = cb_out + fog_w * (hz_b * 0.84_sp - cb_out) * 0.72_sp
      end if
      return
    else if (sim%scene_id == SKY_SCENE_DESERT) then
      ! High-desert ochre/terracotta sandstone floor with wind-rippled dunes & cloud shadows.
      tex1 = fbm2_rot(rx * 0.009_sp, rz * 0.016_sp, 3, 431)
      tex2 = 0.5_sp + 0.5_sp * sin(rx * 0.09_sp + rz * 0.04_sp + 2.0_sp * tex1)
      shade_l = (0.38_sp + 0.62_sp * sun_eff * max(0.15_sp, sy)) * (0.78_sp + 0.28_sp * tex1 + 0.10_sp * tex2)
      cr_out = (0.210_sp + 0.065_sp * tex1) * sun_r * shade_l + 0.055_sp * fill_r
      cg_out = (0.125_sp + 0.042_sp * tex1) * sun_g * shade_l + 0.038_sp * fill_g
      cb_out = (0.072_sp + 0.022_sp * tex1) * sun_b * shade_l + 0.026_sp * fill_b
      if (light%coupled) then
        fog_w = 1.0_sp - exp(-sea_d * 0.00026_sp)
        if (-dy < 0.004_sp) fog_w = fog_w + (1.0_sp - fog_w) * (1.0_sp - smoothstep_sp(0.0_sp, 0.004_sp, -dy))
        cr_out = cr_out + fog_w * (d_hz_r - cr_out)
        cg_out = cg_out + fog_w * (d_hz_g - cg_out)
        cb_out = cb_out + fog_w * (d_hz_b - cb_out)
      else
        fog_w = exp(-max(0.0_sp, -dy) * 32.0_sp)
        cr_out = cr_out + fog_w * (hz_r * 0.84_sp - cr_out) * 0.74_sp
        cg_out = cg_out + fog_w * (hz_g * 0.82_sp - cg_out) * 0.74_sp
        cb_out = cb_out + fog_w * (hz_b * 0.80_sp - cb_out) * 0.74_sp
      end if
      return
    end if

    ! Water surfaces: Pacific Coast, Alpine Tarn Lake, or Tropical Lagoon.
    if (light%coupled) then
      ! Balanced+ path: low-amplitude analytic multiscale dispersive ripple normals,
      ! true unit reflection vector sampling the shared volumetric sky LUT (disk-free),
      ! reflected horizon silhouettes, and coherent sun-crossing attenuation on direct glitter.
      t_s = real(sim%sim_time_s, sp)
      if (sim%scene_id == SKY_SCENE_MOUNTAIN) then
        amp_r = 0.018_sp
      else
        amp_r = 0.048_sp
      end if
      amp_r = amp_r / (1.0_sp + sea_d * 0.0022_sp + (sea_d * 0.0014_sp)**2)
      dhdx = 0.0_sp
      dhdz = 0.0_sp
      do m = 1, 6
        r_ph = SKY_RIP_KX(m) * rx + SKY_RIP_KZ(m) * rz - SKY_RIP_OM(m) * t_s + &
               (sim%seed_ox * 0.001_sp) * real(m, sp)
        r_c = amp_r * SKY_RIP_AM(m) * cos(r_ph)
        dhdx = dhdx + r_c * SKY_RIP_UX(m)
        dhdz = dhdz + r_c * SKY_RIP_UZ(m)
      end do
      inv_n = 1.0_sp / sqrt(dhdx * dhdx + 1.0_sp + dhdz * dhdz)
      nx = -dhdx * inv_n; ny = inv_n; nz = -dhdz * inv_n

      ndotv = max(0.02_sp, -(dx * nx + dy * ny + dz * nz))
      rdx = dx + 2.0_sp * ndotv * nx
      rdy = max(0.004_sp, dy + 2.0_sp * ndotv * ny)
      rdz = dz + 2.0_sp * ndotv * nz
      inv_n = 1.0_sp / max(1.0e-6_sp, sqrt(rdx * rdx + rdy * rdy + rdz * rdz))
      rdx = rdx * inv_n; rdy = rdy * inv_n; rdz = rdz * inv_n

      call light_field_sample(light, rdx, rdy, rdz, refl_r, refl_g, refl_b)
      sil_occ = 0.0_sp
      if (rdy < 0.22_sp) then
        az_r = 0.0_sp
        if (abs(rdx) + abs(rdz) > 1.0e-12_sp) az_r = atan2(rdx, rdz)
        call overlay_horizon_silhouette(sim, az_r, rdy, &
             sun_r * light%sun_trans, sun_g * light%sun_trans, sun_b * light%sun_trans, &
             d_hz_r, d_hz_g, d_hz_b, fill_r, fill_g, fill_b, refl_r, refl_g, refl_b, occ_out=sil_occ)
      end if
      fres = 0.025_sp + 0.88_sp * (1.0_sp - min(1.0_sp, ndotv * 1.40_sp))**5
      cos_t = max(0.0_sp, min(1.0_sp, rdx * sx + rdy * sy + rdz * sz))
      spec_s = sun_eff * (1.0_sp - sil_occ) * ((cos_t ** 140) * 3.6_sp * exp(-sea_d * 0.00010_sp) + &
                          (cos_t ** 28) * 0.20_sp * exp(-sea_d * 0.00006_sp))

      if (sim%scene_id == SKY_SCENE_TROPICAL) then
        shallow_t = smoothstep_sp(0.02_sp, 0.18_sp, -dy)
        cr_out = (1.0_sp - fres) * (0.010_sp + 0.045_sp * shallow_t) * (0.72_sp * sun_eff + 0.28_sp * fill_r) + &
                 fres * refl_r * 0.86_sp + spec_s * sun_r
        cg_out = (1.0_sp - fres) * (0.048_sp + 0.210_sp * shallow_t) * (0.72_sp * sun_eff + 0.28_sp * fill_g) + &
                 fres * refl_g * 0.88_sp + spec_s * sun_g
        cb_out = (1.0_sp - fres) * (0.088_sp + 0.185_sp * shallow_t) * (0.72_sp * sun_eff + 0.28_sp * fill_b) + &
                 fres * refl_b * 0.92_sp + spec_s * sun_b
      else if (sim%scene_id == SKY_SCENE_MOUNTAIN) then
        cr_out = (1.0_sp - fres) * (0.006_sp + 0.014_sp * fill_r) + fres * refl_r * 0.84_sp + spec_s * 0.60_sp * sun_r
        cg_out = (1.0_sp - fres) * (0.022_sp + 0.032_sp * fill_g) + fres * refl_g * 0.86_sp + spec_s * 0.60_sp * sun_g
        cb_out = (1.0_sp - fres) * (0.032_sp + 0.046_sp * fill_b) + fres * refl_b * 0.90_sp + spec_s * 0.60_sp * sun_b
      else
        cr_out = (1.0_sp - fres) * (0.005_sp + 0.018_sp * fill_r) * (0.55_sp + 0.45_sp * sun_eff) + &
                 fres * refl_r * 0.84_sp + spec_s * sun_r
        cg_out = (1.0_sp - fres) * (0.022_sp + 0.036_sp * fill_g) * (0.55_sp + 0.45_sp * sun_eff) + &
                 fres * refl_g * 0.86_sp + spec_s * sun_g
        cb_out = (1.0_sp - fres) * (0.042_sp + 0.056_sp * fill_b) * (0.55_sp + 0.45_sp * sun_eff) + &
                 fres * refl_b * 0.90_sp + spec_s * sun_b
      end if

      ! Depth-consistent exponential aerial perspective into exact directional horizon radiance.
      fog_w = 1.0_sp - exp(-sea_d * 0.00018_sp)
      if (-dy < 0.003_sp) fog_w = fog_w + (1.0_sp - fog_w) * (1.0_sp - smoothstep_sp(0.0_sp, 0.003_sp, -dy))
      cr_out = cr_out + fog_w * (d_hz_r - cr_out)
      cg_out = cg_out + fog_w * (d_hz_g - cg_out)
      cb_out = cb_out + fog_w * (d_hz_b - cb_out)
      return
    end if

    w1 = noise2_sp(rx * 0.055_sp + real(sim%sim_time_s, sp) * 0.42_sp, &
                   rz * 0.095_sp - real(sim%sim_time_s, sp) * 0.28_sp, 953) - 0.5_sp
    w2 = noise2_sp(rx * 0.18_sp - real(sim%sim_time_s, sp) * 0.55_sp, &
                   rz * 0.26_sp + real(sim%sim_time_s, sp) * 0.36_sp, 967) - 0.5_sp
    if (sim%scene_id == SKY_SCENE_MOUNTAIN) then
      w_nx = (w1 * 0.038_sp + w2 * 0.018_sp) / (1.0_sp + sea_d * 0.0008_sp)
      w_nz = (w1 * 0.050_sp - w2 * 0.022_sp) / (1.0_sp + sea_d * 0.0008_sp)
    else
      w_nx = (w1 * 0.09_sp + w2 * 0.045_sp) / (1.0_sp + sea_d * 0.0008_sp)
      w_nz = (w1 * 0.12_sp - w2 * 0.055_sp) / (1.0_sp + sea_d * 0.0008_sp)
    end if
    ry = max(0.012_sp, -dy + abs(w_nx) * 0.45_sp + w_nz * 0.35_sp)
    fres = 0.04_sp + 0.86_sp * (1.0_sp - min(1.0_sp, -dy * 4.4_sp))**5

    cos_t = max(0.0_sp, (dx + w_nx) * sx + ry * sy + (dz + w_nz) * sz)
    spec_s = sh * ((cos_t ** 72) * 2.1_sp * exp(-sea_d * 0.00012_sp) + &
                   (cos_t ** 18) * 0.14_sp * exp(-sea_d * 0.00008_sp))

    refl_r = ((hz_r * 0.52_sp + amb_r * 0.48_sp) * 0.72_sp + sr * 0.18_sp) * (0.68_sp + 0.32_sp * sh)
    refl_g = ((hz_g * 0.52_sp + amb_g * 0.48_sp) * 0.75_sp + sg * 0.18_sp) * (0.68_sp + 0.32_sp * sh)
    refl_b = ((hz_b * 0.52_sp + amb_b * 0.48_sp) * 0.80_sp + sb * 0.18_sp) * (0.72_sp + 0.28_sp * sh)

    if (sim%scene_id == SKY_SCENE_TROPICAL) then
      ! Luminous shallow turquoise coral lagoon transitioning to deep tropical sapphire offshore.
      shallow_t = smoothstep_sp(0.02_sp, 0.18_sp, -dy)
      cr_out = (1.0_sp - fres) * (0.010_sp + 0.045_sp * shallow_t) * sh + fres * refl_r + spec_s * sun_r
      cg_out = (1.0_sp - fres) * (0.048_sp + 0.210_sp * shallow_t) * sh + fres * refl_g + spec_s * sun_g
      cb_out = (1.0_sp - fres) * (0.088_sp + 0.185_sp * shallow_t) * sh + fres * refl_b + spec_s * sun_b
    else if (sim%scene_id == SKY_SCENE_MOUNTAIN) then
      ! Quiet deep glacier-teal alpine valley lake.
      cr_out = (1.0_sp - fres) * (0.008_sp + 0.016_sp * amb_r) + fres * refl_r * 0.90_sp + spec_s * 0.65_sp * sun_r
      cg_out = (1.0_sp - fres) * (0.026_sp + 0.038_sp * amb_g) + fres * refl_g * 0.92_sp + spec_s * 0.65_sp * sun_g
      cb_out = (1.0_sp - fres) * (0.036_sp + 0.052_sp * amb_b) + fres * refl_b * 0.95_sp + spec_s * 0.65_sp * sun_b
    else
      ! Pacific Coast deep marine teal-navy ocean.
      cr_out = (1.0_sp - fres) * (0.007_sp + 0.020_sp * amb_r) * sh + fres * refl_r + spec_s * sun_r
      cg_out = (1.0_sp - fres) * (0.026_sp + 0.040_sp * amb_g) * sh + fres * refl_g + spec_s * sun_g
      cb_out = (1.0_sp - fres) * (0.048_sp + 0.062_sp * amb_b) * sh + fres * refl_b + spec_s * sun_b
    end if

    fog_w = exp(-max(0.0_sp, -dy) * 44.0_sp)
    cr_out = cr_out + fog_w * (hz_r * 0.84_sp - cr_out) * 0.68_sp
    cg_out = cg_out + fog_w * (hz_g * 0.86_sp - cg_out) * 0.68_sp
    cb_out = cb_out + fog_w * (hz_b * 0.88_sp - cb_out) * 0.68_sp
  end subroutine eval_ground_surface

  !> Overlay softly anti-aliased horizon silhouettes (headlands, alpine peaks, trees, mesas).
  pure subroutine overlay_horizon_silhouette(sim, az, dy, sun_r, sun_g, sun_b, &
       hz_r, hz_g, hz_b, amb_r, amb_g, amb_b, cr_out, cg_out, cb_out, occ_out)
    type(sky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: az, dy, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b
    real(sp), intent(inout) :: cr_out, cg_out, cb_out
    real(sp), intent(out), optional :: occ_out
    real(sp) :: far_h, near_h, w_far, w_near, tr_r, tr_g, tr_b, snow_w, mesa_s

    if (present(occ_out)) occ_out = 0.0_sp
    if (dy > 0.22_sp) return
    w_far = 0.0_sp
    w_near = 0.0_sp

    select case (sim%scene_id)
    case (SKY_SCENE_MOUNTAIN)
      ! Dramatic snow-capped Cascade/Alpine range (ridged peaks up to ~0.15 rad) + conifer shoreline.
      mesa_s = 1.0_sp - abs(2.0_sp * fbm2_rot(az * 3.4_sp + 1.6_sp, 1.8_sp, 4, 911) - 1.0_sp)
      far_h  = 0.022_sp + 0.125_sp * (mesa_s ** 1.55_sp) * &
               (0.45_sp + 0.55_sp * exp(-((az + 0.14_sp) / 0.58_sp)**2)) + &
               0.062_sp * exp(-((az - 0.38_sp) / 0.22_sp)**2) * mesa_s
      near_h = 0.012_sp + 0.042_sp * (1.0_sp - abs(2.0_sp * fbm2_rot(az * 6.5_sp + 6.3_sp, 3.7_sp, 3, 929) - 1.0_sp)) * &
               smoothstep_sp(0.14_sp, 0.72_sp, abs(sin(az * 1.35_sp + 0.12_sp)))
      w_far = 1.0_sp - smoothstep_sp(far_h - 0.0014_sp, far_h + 0.0022_sp, dy)
      if (w_far > 0.001_sp) then
        snow_w = smoothstep_sp(far_h * 0.54_sp, far_h * 0.88_sp, dy) * smoothstep_sp(0.052_sp, 0.095_sp, far_h)
        tr_r = (0.08_sp * amb_r + 0.30_sp * hz_r) * (1.0_sp - snow_w) + snow_w * (0.68_sp * sun_r + 0.28_sp * hz_r)
        tr_g = (0.11_sp * amb_g + 0.33_sp * hz_g) * (1.0_sp - snow_w) + snow_w * (0.68_sp * sun_g + 0.30_sp * hz_g)
        tr_b = (0.18_sp * amb_b + 0.42_sp * hz_b) * (1.0_sp - snow_w) + snow_w * (0.72_sp * sun_b + 0.34_sp * hz_b)
        cr_out = cr_out + w_far * (tr_r - cr_out)
        cg_out = cg_out + w_far * (tr_g - cg_out)
        cb_out = cb_out + w_far * (tr_b - cb_out)
      end if
      w_near = 1.0_sp - smoothstep_sp(near_h - 0.0012_sp, near_h + 0.0018_sp, dy)
      if (w_near > 0.001_sp) then
        tr_r = 0.022_sp * (0.4_sp + 0.4_sp * sun_r) + 0.11_sp * hz_r
        tr_g = 0.042_sp * (0.4_sp + 0.4_sp * sun_g) + 0.13_sp * hz_g
        tr_b = 0.038_sp * (0.4_sp + 0.4_sp * sun_b) + 0.16_sp * hz_b
        cr_out = cr_out + w_near * (tr_r - cr_out)
        cg_out = cg_out + w_near * (tr_g - cg_out)
        cb_out = cb_out + w_near * (tr_b - cb_out)
      end if

    case (SKY_SCENE_MEADOW)
      ! Soft blue-mist hills + subtle evergreen treeline along horizon.
      far_h  = 0.012_sp + 0.032_sp * fbm2_rot(az * 2.5_sp + 3.2_sp, 1.4_sp, 3, 937)
      near_h = 0.006_sp + 0.018_sp * fbm2_rot(az * 14.0_sp + 8.1_sp, 2.7_sp, 2, 947)
      w_far = 1.0_sp - smoothstep_sp(far_h - 0.0015_sp, far_h + 0.0024_sp, dy)
      if (w_far > 0.001_sp) then
        cr_out = cr_out + w_far * ((0.10_sp * amb_r + 0.44_sp * hz_r) - cr_out)
        cg_out = cg_out + w_far * ((0.16_sp * amb_g + 0.48_sp * hz_g) - cg_out)
        cb_out = cb_out + w_far * ((0.20_sp * amb_b + 0.54_sp * hz_b) - cb_out)
      end if
      w_near = 1.0_sp - smoothstep_sp(near_h - 0.0012_sp, near_h + 0.0018_sp, dy)
      if (w_near > 0.001_sp) then
        cr_out = cr_out + w_near * ((0.028_sp + 0.10_sp * hz_r) - cr_out)
        cg_out = cg_out + w_near * ((0.058_sp + 0.12_sp * hz_g) - cg_out)
        cb_out = cb_out + w_near * ((0.036_sp + 0.12_sp * hz_b) - cb_out)
      end if

    case (SKY_SCENE_TROPICAL)
      ! Subtle distant volcanic island silhouette on far-right horizon; wide-open turquoise sea.
      far_h = 0.002_sp + 0.044_sp * exp(-((az - 0.48_sp) / 0.24_sp)**2) * &
              (0.65_sp + 0.35_sp * fbm2_rot(az * 5.2_sp, 1.9_sp, 3, 971))
      w_far = 1.0_sp - smoothstep_sp(far_h - 0.0012_sp, far_h + 0.0022_sp, dy)
      if (w_far > 0.001_sp) then
        cr_out = cr_out + w_far * ((0.08_sp * amb_r + 0.46_sp * hz_r) - cr_out)
        cg_out = cg_out + w_far * ((0.14_sp * amb_g + 0.50_sp * hz_g) - cg_out)
        cb_out = cb_out + w_far * ((0.20_sp * amb_b + 0.56_sp * hz_b) - cb_out)
      end if

    case (SKY_SCENE_DESERT)
      ! Layered flat-topped red-rock sandstone mesas & desert buttes.
      mesa_s = fbm2_rot(az * 3.1_sp + 4.4_sp, 2.2_sp, 3, 983)
      far_h  = 0.008_sp + 0.048_sp * smoothstep_sp(0.42_sp, 0.56_sp, mesa_s) * &
               (0.70_sp + 0.30_sp * smoothstep_sp(0.56_sp, 0.72_sp, mesa_s))
      w_far = 1.0_sp - smoothstep_sp(far_h - 0.0012_sp, far_h + 0.0020_sp, dy)
      if (w_far > 0.001_sp) then
        tr_r = 0.18_sp * (0.45_sp + 0.55_sp * sun_r) + 0.34_sp * hz_r
        tr_g = 0.095_sp * (0.45_sp + 0.55_sp * sun_g) + 0.30_sp * hz_g
        tr_b = 0.072_sp * (0.45_sp + 0.55_sp * sun_b) + 0.32_sp * hz_b
        cr_out = cr_out + w_far * (tr_r - cr_out)
        cg_out = cg_out + w_far * (tr_g - cg_out)
        cb_out = cb_out + w_far * (tr_b - cb_out)
      end if

    case default  ! Pacific Coast layered misty headlands on left/right, open ocean center.
      far_h = 0.005_sp + 0.036_sp * fbm2_rot(az * 2.6_sp + 1.4_sp, 2.3_sp, 3, 907) * &
              smoothstep_sp(0.18_sp, 0.72_sp, abs(sin(az * 1.15_sp + 0.12_sp)))
      near_h = 0.002_sp + 0.032_sp * fbm2_rot(az * 4.4_sp + 7.2_sp, 5.1_sp, 3, 941) * &
               smoothstep_sp(0.32_sp, 0.84_sp, sin(az * 1.35_sp - 0.65_sp))
      w_far = 1.0_sp - smoothstep_sp(far_h - 0.0014_sp, far_h + 0.0024_sp, dy)
      if (w_far > 0.001_sp) then
        cr_out = cr_out + w_far * ((0.12_sp * amb_r + 0.46_sp * hz_r) - cr_out)
        cg_out = cg_out + w_far * ((0.16_sp * amb_g + 0.49_sp * hz_g) - cg_out)
        cb_out = cb_out + w_far * ((0.24_sp * amb_b + 0.55_sp * hz_b) - cb_out)
      end if
      w_near = 1.0_sp - smoothstep_sp(near_h - 0.0014_sp, near_h + 0.0020_sp, dy)
      if (w_near > 0.001_sp) then
        tr_r = 0.032_sp * (0.4_sp + 0.5_sp * sun_r) + 0.14_sp * hz_r
        tr_g = 0.052_sp * (0.4_sp + 0.5_sp * sun_g) + 0.16_sp * hz_g
        tr_b = 0.058_sp * (0.4_sp + 0.5_sp * sun_b) + 0.20_sp * hz_b
        cr_out = cr_out + w_near * (tr_r - cr_out)
        cg_out = cg_out + w_near * (tr_g - cg_out)
        cb_out = cb_out + w_near * (tr_b - cb_out)
      end if
    end select
    if (present(occ_out)) occ_out = max(0.0_sp, min(1.0_sp, max(w_far, w_near)))
  end subroutine overlay_horizon_silhouette

  !> Evaluate upper-hemisphere sky dome + high cirrus + volumetric clouds and optical transmission.
  pure subroutine trace_sky_dome_clouds(sim, dx, dy, dz, sx, sy, sz, nsteps, px, py, &
       include_disk, use_jitter, amb_fill, use_fill, use_dir_haze, cr_out, cg_out, cb_out, trans_out, &
       sun_r_out, sun_g_out, sun_b_out, hz_r_out, hz_g_out, hz_b_out, amb_r_out, amb_g_out, amb_b_out)
    type(sky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: dx, dy, dz, sx, sy, sz, amb_fill(3)
    integer, intent(in) :: nsteps, px, py
    logical, intent(in) :: include_disk, use_jitter, use_fill, use_dir_haze
    real(sp), intent(out) :: cr_out, cg_out, cb_out, trans_out
    real(sp), intent(out) :: sun_r_out, sun_g_out, sun_b_out
    real(sp), intent(out) :: hz_r_out, hz_g_out, hz_b_out
    real(sp), intent(out) :: amb_r_out, amb_g_out, amb_b_out
    real(sp) :: sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b
    real(sp) :: h_base, h_top, t0, t1, dt, dt_base, t_cur, jitter, dist_mid
    real(sp) :: wx, wy_alt, wz, rho, cov_loc, trans, scat_r, scat_g, scat_b
    real(sp) :: cos_t, phase_v, tau_sun, s_dist, s_wx, s_wy, s_wz, s_rho
    real(sp) :: ms_light, powder, h_norm, amb_w, lit_r, lit_g, lit_b, alpha_s, haze_f
    real(sp) :: cir_d, cir_x, cir_z, cir_v, cir_v2, cir_t, cir_a, t_max_span
    real(sp) :: inv_h, dh_r, dh_g, dh_b, t1_r, t1_g, t1_b, t2_r, t2_g, t2_b, t3_r, t3_g, t3_b
    integer :: step, s_k, n_sh
    logical :: detail_on

    call eval_sky_dome(dx, dy, dz, sx, sy, sz, sim%tod_preset, sim%scene_id, include_disk, &
         sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b)
    if (use_fill) then
      amb_r = 0.72_sp * amb_r + 0.28_sp * amb_fill(1)
      amb_g = 0.72_sp * amb_g + 0.28_sp * amb_fill(2)
      amb_b = 0.72_sp * amb_b + 0.28_sp * amb_fill(3)
    end if
    sun_r_out = sun_r; sun_g_out = sun_g; sun_b_out = sun_b
    hz_r_out  = hz_r;  hz_g_out  = hz_g;  hz_b_out  = hz_b
    amb_r_out = amb_r; amb_g_out = amb_g; amb_b_out = amb_b

    ! Cloud altitude shell in meters based on WMO genus.
    t_max_span = 28000.0_sp
    select case (sim%cloud_type)
    case (SKY_CLOUD_CUMULUS_CIRRUS)
      h_base = 1450.0_sp; h_top = 3450.0_sp
    case (SKY_CLOUD_STRATOCUMULUS)
      h_base = 1250.0_sp; h_top = 2300.0_sp
    case (SKY_CLOUD_LENTICULARIS)
      h_base = 3800.0_sp; h_top = 6400.0_sp
    case (SKY_CLOUD_MACKEREL)
      h_base = 3300.0_sp; h_top = 4400.0_sp
    case (SKY_CLOUD_CIRRUS)
      h_base = 8200.0_sp; h_top = 8200.0_sp  ! Handled directly by high ice-crystal cirrus layer
    case (SKY_CLOUD_CUMULONIMBUS)
      h_base = 1350.0_sp; h_top = 10400.0_sp; t_max_span = 36000.0_sp
    case default
      h_base = 1450.0_sp; h_top = 2700.0_sp
    end select

    ! High-altitude Cirrus ice filaments at 9.4 km (enhanced in Cirrus uncinus & Cumulus & Cirrus).
    cir_a = 0.0_sp
    if (dy > 0.04_sp) then
      cir_d = min(135000.0_sp, shell_dist(dy, 9400.0_sp))
      cir_t = real(sim%sim_time_s, sp)
      cir_x = dx * cir_d - sim%wind_ms * 2.2_sp * cir_t + sim%seed_ox * 40.0_sp
      cir_z = dz * cir_d - sim%wind_ms * 0.6_sp * cir_t + sim%seed_oz * 40.0_sp
      cir_v = fbm2_rot(cir_x * 0.000048_sp, &
              cir_z * 0.00022_sp + 0.55_sp * sin(cir_x * 0.000028_sp), 3, 613)
      if (sim%cloud_type == SKY_CLOUD_CIRRUS) then
        ! Multi-layered Cirrus uncinus (mare's-tail curved hooks + silky fibrous bands).
        cir_v2 = fbm2_rot(cir_x * 0.000092_sp + 1.4_sp * sin(cir_z * 0.00006_sp), &
                          cir_z * 0.00038_sp - 0.7_sp * cos(cir_x * 0.00005_sp), 3, 631)
        cir_a = (0.65_sp * smoothstep_sp(0.45_sp, 0.78_sp, cir_v) + &
                 0.45_sp * smoothstep_sp(0.49_sp, 0.80_sp, cir_v2)) * &
                smoothstep_sp(0.04_sp, 0.16_sp, dy) * 0.82_sp
      else if (sim%cloud_type == SKY_CLOUD_CUMULUS_CIRRUS) then
        cir_a = smoothstep_sp(0.54_sp, 0.80_sp, cir_v) * smoothstep_sp(0.04_sp, 0.20_sp, dy) * 0.52_sp
      else if (sim%cloud_type == SKY_CLOUD_HUMILIS .or. sim%cloud_type == SKY_CLOUD_LENTICULARIS) then
        cir_a = smoothstep_sp(0.54_sp, 0.80_sp, cir_v) * smoothstep_sp(0.04_sp, 0.20_sp, dy) * 0.16_sp
      else
        cir_a = smoothstep_sp(0.54_sp, 0.80_sp, cir_v) * smoothstep_sp(0.04_sp, 0.20_sp, dy) * 0.08_sp
      end if
      if (cir_a > 0.004_sp) then
        cir_a = min(0.88_sp, cir_a)
        sr = sr * (1.0_sp - cir_a) + cir_a * (0.72_sp * sun_r + 0.30_sp * hz_r)
        sg = sg * (1.0_sp - cir_a) + cir_a * (0.72_sp * sun_g + 0.30_sp * hz_g)
        sb = sb * (1.0_sp - cir_a) + cir_a * (0.72_sp * sun_b + 0.30_sp * hz_b)
      else
        cir_a = 0.0_sp
      end if
    end if

    ! Volumetric cloud march through curved planetary shell [h_base, h_top].
    t0 = shell_dist(dy, h_base)
    t1 = min(t0 + t_max_span, shell_dist(dy, h_top))
    trans = 1.0_sp
    scat_r = 0.0_sp; scat_g = 0.0_sp; scat_b = 0.0_sp
    dist_mid = t0

    if (h_top > h_base + 50.0_sp .and. t0 < 48000.0_sp .and. t1 > t0 + 15.0_sp .and. dy > 0.012_sp) then
      dt_base = (t1 - t0) / real(max(12, nsteps), sp)
      if (use_jitter) then
        jitter = 0.45_sp * (ign_dither(px, py) + 0.5_sp)
      else
        jitter = 0.45_sp
      end if
      t_cur = t0 + jitter * dt_base
      cos_t = max(-1.0_sp, min(1.0_sp, dx * sx + dy * sy + dz * sz))
      phase_v = (0.72_sp * hg_phase(cos_t, 0.68_sp) + 0.28_sp * hg_phase(cos_t, -0.25_sp)) * 4.0_sp * PI_SP
      phase_v = max(0.36_sp, min(2.40_sp, 0.58_sp + 0.48_sp * phase_v))

      detail_on = (nsteps >= 24)
      n_sh = merge(5, 3, nsteps >= 36)

      do step = 1, nsteps
        dt = dt_base * (0.68_sp + 0.64_sp * real(step - 1, sp) / real(max(1, nsteps - 1), sp))
        wx = dx * t_cur
        wz = dz * t_cur
        wy_alt = sqrt((R_EARTH + dy * t_cur)**2 + wx * wx + wz * wz) - R_EARTH
        if (wy_alt >= h_base .and. wy_alt <= h_top) then
          call sample_cloud_density(sim, wx, wy_alt, wz, h_base, h_top, detail_on, &
               t_cur < 4800.0_sp, rho, cov_loc)
          if (cov_loc <= 0.01_sp) then
            t_cur = t_cur + dt * 1.65_sp
            if (t_cur > t1) exit
            cycle
          end if
          if (rho > 1.0e-5_sp) then
            tau_sun = 0.0_sp
            s_dist = 48.0_sp
            do s_k = 1, n_sh
              s_wx = wx + sx * s_dist
              s_wz = wz + sz * s_dist
              s_wy = wy_alt + sy * s_dist
              if (s_wy < h_top) then
                s_rho = sample_cloud_shadow_density(sim, s_wx, s_wy, s_wz, h_base, h_top, cov_loc)
                tau_sun = tau_sun + s_rho * s_dist * 0.68_sp
              end if
              s_dist = s_dist * 2.02_sp
            end do

            ms_light = 0.58_sp * exp(-tau_sun * 1.40_sp) + &
                       0.30_sp * exp(-tau_sun * 0.34_sp) + &
                       0.12_sp * exp(-tau_sun * 0.08_sp)
            powder = 0.68_sp + 0.44_sp * (1.0_sp - exp(-rho * min(dt, 140.0_sp) * 2.2_sp))
            h_norm = max(0.0_sp, min(1.0_sp, (wy_alt - h_base) / max(100.0_sp, h_top - h_base)))

            amb_w = 0.24_sp + 0.64_sp * h_norm**0.80_sp
            lit_r = sun_r * ms_light * phase_v * powder * (0.46_sp + 0.62_sp * h_norm**0.42_sp) + &
                    amb_r * amb_w * (0.76_sp + 0.34_sp * exp(-tau_sun * 0.4_sp))
            lit_g = sun_g * ms_light * phase_v * powder * (0.46_sp + 0.62_sp * h_norm**0.42_sp) + &
                    amb_g * amb_w * (0.76_sp + 0.34_sp * exp(-tau_sun * 0.4_sp))
            lit_b = sun_b * ms_light * phase_v * powder * (0.46_sp + 0.62_sp * h_norm**0.42_sp) + &
                    amb_b * amb_w * (0.82_sp + 0.28_sp * exp(-tau_sun * 0.4_sp))

            alpha_s = 1.0_sp - exp(-rho * min(dt, 165.0_sp))
            scat_r = scat_r + trans * lit_r * alpha_s
            scat_g = scat_g + trans * lit_g * alpha_s
            scat_b = scat_b + trans * lit_b * alpha_s
            trans = trans * (1.0_sp - alpha_s)
            if (trans < 0.015_sp) exit
          end if
        end if
        t_cur = t_cur + dt
        if (t_cur > t1) exit
      end do
      dist_mid = 0.5_sp * (t0 + min(t1, t_cur))
    end if

    haze_f = 1.0_sp - exp(-dist_mid * 0.000032_sp)
    if (use_dir_haze .and. trans < 0.999_sp) then
      inv_h = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dz * dz))
      call eval_sky_dome(dx * inv_h, 0.0_sp, dz * inv_h, sx, sy, sz, sim%tod_preset, sim%scene_id, &
           .false., dh_r, dh_g, dh_b, t1_r, t1_g, t1_b, t2_r, t2_g, t2_b, t3_r, t3_g, t3_b)
    else
      dh_r = hz_r; dh_g = hz_g; dh_b = hz_b
    end if
    cr_out = (scat_r + trans * sr) * (1.0_sp - haze_f * (1.0_sp - trans)) + &
             dh_r * (haze_f * (1.0_sp - trans))
    cg_out = (scat_g + trans * sg) * (1.0_sp - haze_f * (1.0_sp - trans)) + &
             dh_g * (haze_f * (1.0_sp - trans))
    cb_out = (scat_b + trans * sb) * (1.0_sp - haze_f * (1.0_sp - trans)) + &
             dh_b * (haze_f * (1.0_sp - trans))
    trans_out = trans * (1.0_sp - cir_a) * (1.0_sp - haze_f * (1.0_sp - trans))
  end subroutine trace_sky_dome_clouds

  !> Precompute once-per-frame bounded volumetric sky environment map, sun optical transmission,
  !> and cosine-weighted hemispheric diffuse fill (bypassed on low quality nsteps <= 24).
  pure subroutine build_sky_light_field(sim, sx, sy, sz, nsteps, light)
    type(sky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: sx, sy, sz
    integer, intent(in) :: nsteps
    type(light_field_t), intent(out) :: light
    real(sp) :: y_el, dx_i, dz_i, zero_fill(3), diffuse(3)
    real(sp) :: sr, sg, sb, tr_dummy, d_sr, d_sg, d_sb, d_hr, d_hg, d_hb, d_ar, d_ag, d_ab
    integer :: i, j, n_env

    call light_field_reset(light, SKY_ENV_AZ, SKY_ENV_EL, nsteps > 24)
    light%sx = sx
    light%sy = sy
    light%sz = sz

    call eval_sky_dome(sx, max(0.0_sp, sy), sz, sx, sy, sz, sim%tod_preset, sim%scene_id, .false., &
         sr, sg, sb, d_sr, d_sg, d_sb, d_hr, d_hg, d_hb, d_ar, d_ag, d_ab)
    light%sun_rgb = [d_sr, d_sg, d_sb]
    light%hz_rgb  = [d_hr, d_hg, d_hb]
    if (.not. light%coupled) then
      light%fill = [d_ar, d_ag, d_ab]
      return
    end if

    zero_fill = 0.0_sp
    ! Exact deterministic cloud optical transmission along the direct sun ray.
    call trace_sky_dome_clouds(sim, sx, sy, sz, sx, sy, sz, nsteps, 0, 0, &
         .false., .false., zero_fill, .false., .true., sr, sg, sb, light%sun_trans, &
         d_sr, d_sg, d_sb, d_hr, d_hg, d_hb, d_ar, d_ag, d_ab)

    ! Precompute 48x12 disk-free directional sky radiance LUT (quadratic horizon spacing).
    n_env = max(12, min(20, nsteps / 2))
    do concurrent (j = 1:SKY_ENV_EL, i = 1:SKY_ENV_AZ) &
         local(y_el, dx_i, dz_i, sr, sg, sb, tr_dummy, &
               d_sr, d_sg, d_sb, d_hr, d_hg, d_hb, d_ar, d_ag, d_ab)
      call light_field_dir(i, j, SKY_ENV_AZ, SKY_ENV_EL, dx_i, y_el, dz_i)
      call trace_sky_dome_clouds(sim, dx_i, y_el, dz_i, sx, sy, sz, n_env, 0, 0, &
           .false., .false., zero_fill, .false., .true., sr, sg, sb, tr_dummy, &
           d_sr, d_sg, d_sb, d_hr, d_hg, d_hb, d_ar, d_ag, d_ab)
      light%env_rgb(1, i, j) = sr
      light%env_rgb(2, i, j) = sg
      light%env_rgb(3, i, j) = sb
    end do

    ! Cosine-weighted upper-hemisphere diffuse sky irradiance (disk-free, zero double-counting).
    call light_field_integrate_fill(light, diffuse)
    light%fill = diffuse
  end subroutine build_sky_light_field

  !> Build and export the shared bounded directional volumetric sky light field for reuse
  !> across ambient worlds (e.g. driving Open Ocean waves from Cloud Watching's sky cache).
  pure subroutine sky_build_light_field(sim, light, max_steps)
    type(sky_sim_t), intent(in) :: sim
    type(light_field_t), intent(out) :: light
    integer, intent(in), optional :: max_steps
    real(sp) :: se, ce, sa, ca, sx, sy, sz
    integer :: nsteps

    nsteps = 36
    if (present(max_steps)) nsteps = max(16, min(64, max_steps))
    if (.not. sim%lut_ready) then
      call light_field_reset(light, SKY_ENV_AZ, SKY_ENV_EL, .false.)
      return
    end if
    se = sin(sim%sun_elev_deg * DEG2RAD); ce = cos(sim%sun_elev_deg * DEG2RAD)
    sa = sin(sim%sun_az_deg * DEG2RAD);   ca = cos(sim%sun_az_deg * DEG2RAD)
    sx = ce * sa; sy = se; sz = ce * ca
    call build_sky_light_field(sim, sx, sy, sz, nsteps, light)
  end subroutine sky_build_light_field

  !> Query the shared directional volumetric sky light field in linear RGB before tone mapping.
  pure subroutine sky_sample_light_field(sim, direction, visible, reflected, env_rgb, sun_trans, fill, max_steps)
    type(sky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: direction(3)
    real(sp), intent(out) :: visible(3), reflected(3), env_rgb(3), sun_trans, fill(3)
    integer, intent(in), optional :: max_steps
    type(light_field_t) :: light
    real(sp) :: se, ce, sa, ca, sx, sy, sz, inv_d, dx, dy, dz, tr_dummy
    real(sp) :: d_sr, d_sg, d_sb, d_hr, d_hg, d_hb, d_ar, d_ag, d_ab
    integer :: nsteps

    visible = 0.0_sp; reflected = 0.0_sp; env_rgb = 0.0_sp
    sun_trans = 1.0_sp; fill = 0.0_sp
    if (.not. sim%lut_ready) return

    nsteps = 36
    if (present(max_steps)) nsteps = max(25, min(64, max_steps))
    se = sin(sim%sun_elev_deg * DEG2RAD); ce = cos(sim%sun_elev_deg * DEG2RAD)
    sa = sin(sim%sun_az_deg * DEG2RAD);   ca = cos(sim%sun_az_deg * DEG2RAD)
    sx = ce * sa; sy = se; sz = ce * ca

    call build_sky_light_field(sim, sx, sy, sz, nsteps, light)
    inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(direction(1)**2 + direction(2)**2 + direction(3)**2))
    dx = direction(1) * inv_d
    dy = max(0.0_sp, direction(2) * inv_d)
    dz = direction(3) * inv_d

    call trace_sky_dome_clouds(sim, dx, dy, dz, sx, sy, sz, nsteps, 0, 0, &
         .true., .false., light%fill, .true., .true., visible(1), visible(2), visible(3), tr_dummy, &
         d_sr, d_sg, d_sb, d_hr, d_hg, d_hb, d_ar, d_ag, d_ab)
    call trace_sky_dome_clouds(sim, dx, dy, dz, sx, sy, sz, nsteps, 0, 0, &
         .false., .false., light%fill, .true., .true., reflected(1), reflected(2), reflected(3), tr_dummy, &
         d_sr, d_sg, d_sb, d_hr, d_hg, d_hb, d_ar, d_ag, d_ab)
    call light_field_sample(light, dx, dy, dz, env_rgb(1), env_rgb(2), env_rgb(3))
    sun_trans = light%sun_trans
    fill = light%fill
  end subroutine sky_sample_light_field

  !> Trace one ground-level sky ray (sky dome + volumetric clouds + cirrus + horizon landscape).
  pure subroutine trace_sky_ray(sim, light, dx, dy, dz, sx, sy, sz, nsteps, px, py, cr_out, cg_out, cb_out)
    type(sky_sim_t), intent(in) :: sim
    type(light_field_t), intent(in) :: light
    real(sp), intent(in) :: dx, dy, dz, sx, sy, sz
    integer, intent(in) :: nsteps, px, py
    real(sp), intent(out) :: cr_out, cg_out, cb_out
    real(sp) :: sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b
    real(sp) :: az, tr_dummy, inv_n, d_hz_r, d_hz_g, d_hz_b

    az = 0.0_sp
    if (abs(dx) + abs(dz) > 1.0e-12_sp) az = atan2(dx, dz)

    if (dy <= 0.0_sp) then
      call eval_sky_dome(dx, dy, dz, sx, sy, sz, sim%tod_preset, sim%scene_id, .false., &
           sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b)
      call eval_ground_surface(sim, light, dx, dy, dz, sx, sy, sz, &
           sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b, &
           cr_out, cg_out, cb_out)
      return
    end if

    call trace_sky_dome_clouds(sim, dx, dy, dz, sx, sy, sz, nsteps, px, py, &
         .true., .true., light%fill, light%coupled, light%coupled, cr_out, cg_out, cb_out, tr_dummy, &
         sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b)

    if (dy <= 0.22_sp) then
      if (light%coupled) then
        inv_n = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dz * dz))
        call light_field_sample_horizon(light, dx * inv_n, dz * inv_n, d_hz_r, d_hz_g, d_hz_b)
        call overlay_horizon_silhouette(sim, az, dy, &
             sun_r * light%sun_trans, sun_g * light%sun_trans, sun_b * light%sun_trans, &
             d_hz_r, d_hz_g, d_hz_b, amb_r, amb_g, amb_b, cr_out, cg_out, cb_out)
      else
        call overlay_horizon_silhouette(sim, az, dy, sun_r, sun_g, sun_b, &
             hz_r, hz_g, hz_b, amb_r, amb_g, amb_b, cr_out, cg_out, cb_out)
      end if
    end if
  end subroutine trace_sky_ray

  pure subroutine sky_render_scalar(sim, field, w_px, h_px, max_steps)
    type(sky_sim_t), intent(in) :: sim
    integer, intent(in) :: w_px, h_px
    real(sp), intent(out) :: field(w_px, h_px)
    integer, intent(in), optional :: max_steps
    type(light_field_t) :: light
    integer :: px, py, nsteps
    real(sp) :: asp, cy, sy, cp, sp_p, fx, fy, fz, rx, ry, rz, ux, uy, uz
    real(sp) :: se, ce, sa, ca, sun_x, sun_y, sun_z, ndx, ndy, dx, dy, dz, inv_d
    real(sp) :: cr, cg, cb, lum

    if (w_px < 1 .or. h_px < 1 .or. (.not. sim%lut_ready)) return
    nsteps = 32
    if (present(max_steps)) nsteps = max(14, min(64, max_steps))
    asp = real(w_px, sp) / real(max(1, h_px), sp)

    cy = cos(sim%cam_yaw);   sy = sin(sim%cam_yaw)
    cp = cos(sim%cam_pitch); sp_p = sin(sim%cam_pitch)
    fx = cp * sy;  fy = sp_p;  fz = cp * cy
    rx = cy;       ry = 0.0_sp; rz = -sy
    ux = -sp_p * sy; uy = cp;  uz = -sp_p * cy

    se = sin(sim%sun_elev_deg * DEG2RAD); ce = cos(sim%sun_elev_deg * DEG2RAD)
    sa = sin(sim%sun_az_deg * DEG2RAD);   ca = cos(sim%sun_az_deg * DEG2RAD)
    sun_x = ce * sa; sun_y = se; sun_z = ce * ca
    call build_sky_light_field(sim, sun_x, sun_y, sun_z, nsteps, light)

    do concurrent (py = 1:h_px, px = 1:w_px) local(ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, lum)
      ndx = (2.0_sp * (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp) - 1.0_sp) * 0.52_sp * asp
      ndy = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)) * 0.52_sp
      dx = fx + ndx * rx + ndy * ux
      dy = fy + ndx * ry + ndy * uy
      dz = fz + ndx * rz + ndy * uz
      inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dy * dy + dz * dz))
      call trace_sky_ray(sim, light, dx * inv_d, dy * inv_d, dz * inv_d, sun_x, sun_y, sun_z, &
           nsteps, px, py, cr, cg, cb)
      lum = 0.2126_sp * cr + 0.7152_sp * cg + 0.0722_sp * cb
      field(px, py) = max(0.0_sp, min(1.0_sp, lum / (0.85_sp + lum)))
    end do
  end subroutine sky_render_scalar

  pure subroutine sky_render_rgb(sim, disp_prof, rgb, w_px, h_px, max_steps)
    type(sky_sim_t), intent(in) :: sim
    integer, intent(in) :: disp_prof, w_px, h_px
    integer, intent(out) :: rgb(3, w_px, h_px)
    integer, intent(in), optional :: max_steps
    type(light_field_t) :: light
    integer :: px, py, nsteps
    real(sp) :: asp, cy, sy, cp, sp_p, fx, fy, fz, rx, ry, rz, ux, uy, uz
    real(sp) :: se, ce, sa, ca, sun_x, sun_y, sun_z, ndx, ndy, dx, dy, dz, inv_d
    real(sp) :: cr, cg, cb, mr, mg, mb, scan_m

    if (w_px < 1 .or. h_px < 1 .or. (.not. sim%lut_ready)) return
    nsteps = 52
    if (present(max_steps)) nsteps = max(16, min(64, max_steps))
    asp = real(w_px, sp) / real(max(1, h_px), sp)

    cy = cos(sim%cam_yaw);   sy = sin(sim%cam_yaw)
    cp = cos(sim%cam_pitch); sp_p = sin(sim%cam_pitch)
    fx = cp * sy;  fy = sp_p;  fz = cp * cy
    rx = cy;       ry = 0.0_sp; rz = -sy
    ux = -sp_p * sy; uy = cp;  uz = -sp_p * cy

    se = sin(sim%sun_elev_deg * DEG2RAD); ce = cos(sim%sun_elev_deg * DEG2RAD)
    sa = sin(sim%sun_az_deg * DEG2RAD);   ca = cos(sim%sun_az_deg * DEG2RAD)
    sun_x = ce * sa; sun_y = se; sun_z = ce * ca
    call build_sky_light_field(sim, sun_x, sun_y, sun_z, nsteps, light)

    do concurrent (py = 1:h_px, px = 1:w_px) local(ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, mr, mg, mb, scan_m)
      ndx = (2.0_sp * (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp) - 1.0_sp) * 0.52_sp * asp
      ndy = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)) * 0.52_sp
      dx = fx + ndx * rx + ndy * ux
      dy = fy + ndx * ry + ndy * uy
      dz = fz + ndx * rz + ndy * uz
      inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dy * dy + dz * dz))
      call trace_sky_ray(sim, light, dx * inv_d, dy * inv_d, dz * inv_d, sun_x, sun_y, sun_z, &
           nsteps, px, py, cr, cg, cb)
      cr = max(0.0_sp, cr)
      cg = max(0.0_sp, cg)
      cb = max(0.0_sp, cb)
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
  end subroutine sky_render_rgb

end module swirltran_sky
