!> Pure-Fortran 2018 ground-level ambient Cloud Watching sky engine (Wave 95).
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
!> - Curved planetary cloud shell (R_EARTH = 6371 km) with non-repeating rotated
!>   2D macro weather coverage, distinct flat LCL condensation bases, sunlit
!>   cauliflower contours, height-dependent wind shear, and slow buoyant rise.
!> - Deep physical Rayleigh + Henyey-Greenstein Mie sky dome across 5 times of
!>   day (Dawn, Morning, Midday, Golden Hour, Dusk), 3-octave Wrenninge multiple
!>   scattering, Beer-Powder edge sculpting, and high-altitude Cirrus wisps.
!> - Low Pacific coastal horizon (~15% bottom scale): Fresnel-reflective ocean
!>   swells with solar glitter and soft misty layered headland silhouettes.
module swirltran_sky
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_palette, only: DISPLAY_OLED, DISPLAY_CRT, DISPLAY_LCD, DISPLAY_VECTOR, ign_dither
  implicit none
  private

  public :: sky_sim_t
  public :: SKY_CLOUD_HUMILIS, SKY_CLOUD_CUMULUS_CIRRUS, SKY_CLOUD_STRATOCUMULUS, SKY_NUM_CLOUD_TYPES
  public :: SKY_TOD_DAWN, SKY_TOD_MORNING, SKY_TOD_NOON, SKY_TOD_GOLDEN, SKY_TOD_DUSK, SKY_NUM_TODS
  public :: sky_init, sky_step, sky_pan, sky_cycle_cloud_type, sky_cycle_time_of_day
  public :: sky_set_time_of_day, sky_cloud_type_name, sky_tod_name
  public :: sky_render_rgb, sky_render_scalar

  integer, parameter :: SKY_CLOUD_HUMILIS        = 1
  integer, parameter :: SKY_CLOUD_CUMULUS_CIRRUS = 2
  integer, parameter :: SKY_CLOUD_STRATOCUMULUS  = 3
  integer, parameter :: SKY_NUM_CLOUD_TYPES      = 3

  integer, parameter :: SKY_TOD_DAWN    = 1
  integer, parameter :: SKY_TOD_MORNING = 2
  integer, parameter :: SKY_TOD_NOON    = 3
  integer, parameter :: SKY_TOD_GOLDEN  = 4
  integer, parameter :: SKY_TOD_DUSK    = 5
  integer, parameter :: SKY_NUM_TODS    = 5

  integer, parameter :: LUT_N = 32

  real(sp), parameter :: PI_SP     = 3.1415926535897932_sp
  real(sp), parameter :: TWO_PI_SP = 6.2831853071795865_sp
  real(sp), parameter :: DEG2RAD   = PI_SP / 180.0_sp
  real(sp), parameter :: R_EARTH   = 6371000.0_sp

  type :: sky_sim_t
    integer(i64) :: seed = 2026_i64
    integer(i64) :: lut_seed = -1_i64
    integer :: step_count = 0
    integer :: cloud_type = SKY_CLOUD_HUMILIS
    integer :: tod_preset = SKY_TOD_MORNING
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
    case (SKY_CLOUD_HUMILIS)
      lbl = 'Cumulus humilis'
    case (SKY_CLOUD_CUMULUS_CIRRUS)
      lbl = 'Cumulus & Cirrus'
    case (SKY_CLOUD_STRATOCUMULUS)
      lbl = 'Coastal Stratocumulus'
    case default
      lbl = 'Cumulus humilis'
    end select
  end function sky_cloud_type_name

  pure function sky_tod_name(tod_id) result(lbl)
    integer, intent(in) :: tod_id
    character(len=16) :: lbl
    select case (tod_id)
    case (SKY_TOD_DAWN)
      lbl = 'Dawn'
    case (SKY_TOD_MORNING)
      lbl = 'Late Morning'
    case (SKY_TOD_NOON)
      lbl = 'Midday'
    case (SKY_TOD_GOLDEN)
      lbl = 'Golden Hour'
    case (SKY_TOD_DUSK)
      lbl = 'Twilight Dusk'
    case default
      lbl = 'Late Morning'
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
      sim%sun_elev_deg = 8.5_sp
      sim%sun_az_deg   = -46.0_sp
    case (SKY_TOD_MORNING)
      sim%sun_elev_deg = 36.0_sp
      sim%sun_az_deg   = -56.0_sp
    case (SKY_TOD_NOON)
      sim%sun_elev_deg = 58.0_sp
      sim%sun_az_deg   = -28.0_sp
    case (SKY_TOD_GOLDEN)
      sim%sun_elev_deg = 6.5_sp
      sim%sun_az_deg   = -36.0_sp
    case (SKY_TOD_DUSK)
      sim%sun_elev_deg = 1.8_sp
      sim%sun_az_deg   = -32.0_sp
    end select
  end subroutine sky_set_time_of_day

  pure subroutine sky_cycle_cloud_type(sim)
    type(sky_sim_t), intent(inout) :: sim
    sim%cloud_type = mod(sim%cloud_type, SKY_NUM_CLOUD_TYPES) + 1
  end subroutine sky_cycle_cloud_type

  pure subroutine sky_cycle_time_of_day(sim)
    type(sky_sim_t), intent(inout) :: sim
    call sky_set_time_of_day(sim, mod(sim%tod_preset, SKY_NUM_TODS) + 1)
  end subroutine sky_cycle_time_of_day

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
    ! Inverted Worley: plump rounded cauliflower spheres at cell centers, crisp creases between.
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

      ! Base LUT: Nubis-style Perlin-Worley cauliflower domes (periods 4, 8, 12).
      p1 = value3_tile(ux, uy, uz, 4, salt + 17)
      p2 = value3_tile(ux, uy, uz, 8, salt + 43)
      w1 = worley3_tile(ux, uy, uz, 4, salt + 71)
      w2 = worley3_tile(ux, uy, uz, 8, salt + 131)
      w3 = worley3_tile(ux, uy, uz, 12, salt + 197)
      fbm_w = 0.58_sp * w1 + 0.28_sp * w2 + 0.14_sp * w3
      pw = 0.36_sp * (0.65_sp * p1 + 0.35_sp * p2) + 0.64_sp * fbm_w
      sim%base_lut(ix, iy, iz) = max(0.0_sp, min(1.0_sp, (pw - 0.16_sp) / 0.78_sp))

      ! Detail LUT: high-frequency cauliflower floret erosion (periods 6, 12, 16).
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

  !> Initialize deterministic ground-level coastal Cloud Watching scene.
  pure subroutine sky_init(sim, seed, cloud_type, tod)
    type(sky_sim_t), intent(inout) :: sim
    integer(i64), intent(in) :: seed
    integer, intent(in), optional :: cloud_type, tod
    integer(i64) :: s_mix

    sim%seed = seed
    s_mix = modulo(iand(seed, 1073741823_i64) * 2654435761_i64 + 17_i64, 1000003_i64)
    sim%seed_ox = real(mod(s_mix, 4099_i64), sp) * 73.17_sp
    sim%seed_oz = real(mod(s_mix / 13_i64, 4099_i64), sp) * 91.53_sp
    sim%step_count = 0
    sim%sim_time_s = 0.0_dp
    sim%playback_speed = 1.0_sp
    sim%wind_ms = 11.5_sp
    sim%cam_yaw = 0.0_sp
    sim%cam_pitch = 0.29_sp
    if (present(cloud_type)) then
      sim%cloud_type = max(1, min(SKY_NUM_CLOUD_TYPES, cloud_type))
    else
      sim%cloud_type = SKY_CLOUD_HUMILIS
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
    sim%sim_time_s = sim%sim_time_s + h * real(max(0.0_sp, min(60.0_sp, sim%playback_speed)), dp)
  end subroutine sky_step

  !> Adjust camera viewing direction without ever advancing sim_time_s.
  pure subroutine sky_pan(sim, dyaw, dpitch)
    type(sky_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: dyaw, dpitch
    if (ieee_is_finite(dyaw)) sim%cam_yaw = modulo(sim%cam_yaw + dyaw + PI_SP, TWO_PI_SP) - PI_SP
    if (ieee_is_finite(dpitch)) sim%cam_pitch = max(-0.02_sp, min(1.22_sp, sim%cam_pitch + dpitch))
  end subroutine sky_pan

  !> Non-repeating smooth C2 quintic 2D value noise in [0, 1] (used for infinite weather & ridges).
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

  !> Evaluate volumetric cloud extinction coefficient (1/m) at world position (wx, wy_alt, wz).
  !> Pure function of (sim%seed, sim%cloud_type, sim%sim_time_s, wx, wy_alt, wz).
  pure subroutine sample_cloud_density(sim, wx, wy_alt, wz, h_base, h_top, detail_on, rho, cov_out)
    type(sky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: wx, wy_alt, wz, h_base, h_top
    logical, intent(in) :: detail_on
    real(sp), intent(out) :: rho, cov_out
    real(sp) :: h_norm, t_s, shear_u, shear_v, ax, az, cov_raw, cov, top_h
    real(sp) :: base_fade, top_fade, h_prof, base_v, det1, det2, warp_x, warp_z, rise_y
    real(sp) :: shaped, edge_erode

    rho = 0.0_sp
    cov_out = 0.0_sp
    h_norm = (wy_alt - h_base) / max(100.0_sp, h_top - h_base)
    if (h_norm <= 0.0_sp .or. h_norm >= 1.0_sp) return

    t_s = real(sim%sim_time_s, sp)
    ! Height-dependent wind shear tilts upper cumulus domes gently downwind.
    shear_u = sim%wind_ms * (1.0_sp + 0.34_sp * h_norm)
    shear_v = sim%wind_ms * (0.22_sp + 0.14_sp * h_norm)
    ax = wx - shear_u * t_s + sim%seed_ox * 23.0_sp + 1450.0_sp
    az = wz - shear_v * t_s + sim%seed_oz * 23.0_sp - 2100.0_sp

    ! Non-repeating infinite 2D weather coverage map with distinct fair-weather sky openings.
    if (sim%cloud_type == SKY_CLOUD_STRATOCUMULUS) then
      cov_raw = fbm2_rot(ax * 0.00018_sp + t_s * 0.00012_sp, az * 0.00025_sp, 3, 701)
      ! Broken rolling coastal stratocumulus deck with bright sky breaks (~56% coverage).
      cov = smoothstep_sp(0.39_sp, 0.68_sp, cov_raw)
      top_h = 0.45_sp + 0.45_sp * cov
      base_fade = smoothstep_sp(0.0_sp, 0.13_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.32_sp * top_h, top_h, h_norm)
      h_prof = base_fade * top_fade
    else if (sim%cloud_type == SKY_CLOUD_CUMULUS_CIRRUS) then
      cov_raw = fbm2_rot(ax * 0.00019_sp, az * 0.00019_sp, 3, 503)
      ! Sculpted Cumulus mediocris turrets with ample blue sky (~40% coverage).
      cov = smoothstep_sp(0.45_sp, 0.72_sp, cov_raw)
      top_h = 0.34_sp + 0.64_sp * cov
      base_fade = smoothstep_sp(0.0_sp, 0.065_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.26_sp * top_h, top_h, h_norm)
      h_prof = base_fade * top_fade
    else
      ! Default: WMO Cumulus humilis - flat condensation base + modest cauliflower puffs (~38% cover).
      cov_raw = fbm2_rot(ax * 0.00021_sp, az * 0.00021_sp, 3, 307)
      cov = smoothstep_sp(0.455_sp, 0.72_sp, cov_raw)
      top_h = 0.32_sp + 0.56_sp * cov
      ! Sharp flat LCL bottom (0..0.065) + softly domed crown gives unmistakable humilis profile.
      base_fade = smoothstep_sp(0.0_sp, 0.065_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.28_sp * top_h, top_h, h_norm)
      h_prof = base_fade * top_fade
    end if

    cov_out = cov
    if (cov <= 0.01_sp .or. h_prof <= 0.01_sp) return

    ! Domain-warp + slow internal vertical buoyant boil prevents static sliding-texture artifacts.
    warp_x = 0.14_sp * (noise2_sp(ax * 0.00015_sp + 4.1_sp, az * 0.00015_sp, 811) - 0.5_sp)
    warp_z = 0.14_sp * (noise2_sp(ax * 0.00015_sp, az * 0.00015_sp + 9.7_sp, 823) - 0.5_sp)
    rise_y = wy_alt * 0.00034_sp - t_s * 0.00115_sp

    base_v = sample_lut3(sim%base_lut, &
         ax * 0.000285_sp + warp_x, rise_y, az * 0.000285_sp + warp_z)

    ! Nubis coverage remap: flat broad base near LCL, sculpted rounded domes higher up.
    shaped = base_v * h_prof - (1.0_sp - cov) * (0.36_sp + 0.24_sp * h_norm)
    if (shaped <= 0.0_sp) return

    ! Multi-scale 3D Worley cauliflower floret erosion carves crisp billowing cumulus edges.
    if (detail_on) then
      det1 = sample_lut3(sim%detail_lut, &
           ax * 0.00095_sp - t_s * 0.00042_sp, rise_y * 2.5_sp, az * 0.00095_sp + t_s * 0.00031_sp)
      det2 = sample_lut3(sim%detail_lut, &
           ax * 0.00215_sp + 0.37_sp, rise_y * 5.2_sp - t_s * 0.0009_sp, az * 0.00215_sp + 0.71_sp)
      ! Preserve flat LCL base near bottom; sculpt rich cauliflower florets along upper contours.
      edge_erode = (0.16_sp + 0.34_sp * h_norm) * (1.0_sp - (0.64_sp * det1 + 0.36_sp * det2))
      shaped = shaped - edge_erode * (1.0_sp - smoothstep_sp(0.02_sp, 0.52_sp, shaped))
    end if

    if (shaped <= 0.0_sp) return

    rho = min(1.0_sp, shaped * 2.35_sp)
    if (sim%cloud_type == SKY_CLOUD_STRATOCUMULUS) then
      rho = rho * 0.0068_sp
    else
      rho = rho * 0.0098_sp
    end if
  end subroutine sample_cloud_density

  !> Ultra-fast shadow-ray cloud density reusing the locally smooth macro coverage `cov`.
  !> Zero 2D FBM or warp hash evaluations: single L2-cached 3D base_lut lookup (~6x faster).
  pure real(sp) function sample_cloud_shadow_density(sim, wx, wy_alt, wz, h_base, h_top, cov) result(rho)
    type(sky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: wx, wy_alt, wz, h_base, h_top, cov
    real(sp) :: h_norm, t_s, shear_u, shear_v, ax, az, top_h, base_fade, top_fade, h_prof
    real(sp) :: rise_y, base_v, shaped

    rho = 0.0_sp
    h_norm = (wy_alt - h_base) / max(100.0_sp, h_top - h_base)
    if (h_norm <= 0.0_sp .or. h_norm >= 1.0_sp .or. cov <= 0.01_sp) return

    if (sim%cloud_type == SKY_CLOUD_STRATOCUMULUS) then
      top_h = 0.45_sp + 0.45_sp * cov
      base_fade = smoothstep_sp(0.0_sp, 0.13_sp, h_norm)
      top_fade  = 1.0_sp - smoothstep_sp(0.32_sp * top_h, top_h, h_norm)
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
  pure subroutine eval_sky_dome(dx, dy, dz, sx, sy, sz, tod, &
       sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b)
    real(sp), intent(in) :: dx, dy, dz, sx, sy, sz
    integer, intent(in) :: tod
    real(sp), intent(out) :: sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b
    real(sp), intent(out) :: amb_r, amb_g, amb_b
    real(sp) :: y_cl, zen, mid_t, cos_t, sun_y, mie_halo, sun_disk, warm_w
    real(sp) :: zen_r, zen_g, zen_b, mid_r, mid_g, mid_b

    y_cl = max(0.0_sp, dy)
    zen  = y_cl ** 0.58_sp
    mid_t = smoothstep_sp(0.0_sp, 0.28_sp, y_cl)
    cos_t = max(-1.0_sp, min(1.0_sp, dx * sx + dy * sy + dz * sz))
    sun_y = max(0.01_sp, sy)

    ! Rich natural sky dome linear radiance calibrated so bright white cumulus pop cleanly.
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
    case default  ! Late morning Pacific coastal sky: deep crisp azure zenith, luminous misty horizon.
      zen_r = 0.022_sp; zen_g = 0.125_sp; zen_b = 0.440_sp
      mid_r = 0.115_sp; mid_g = 0.320_sp; mid_b = 0.660_sp
      hz_r  = 0.450_sp; hz_g  = 0.650_sp; hz_b  = 0.840_sp
      sun_r = 1.750_sp; sun_g = 1.620_sp; sun_b = 1.380_sp
      amb_r = 0.235_sp; amb_g = 0.345_sp; amb_b = 0.540_sp
    end select

    ! Three-stop horizon -> mid-sky -> zenith Rayleigh gradient.
    sr = hz_r + (mid_r - hz_r) * mid_t
    sg = hz_g + (mid_g - hz_g) * mid_t
    sb = hz_b + (mid_b - hz_b) * mid_t
    sr = sr + (zen_r - sr) * zen
    sg = sg + (zen_g - sg) * zen
    sb = sb + (zen_b - sb) * zen

    ! Directional warm horizon forward-scatter glow near the sun azimuth.
    warm_w = max(0.0_sp, cos_t)**3 * exp(-y_cl * 5.0_sp) * (1.0_sp - 0.50_sp * sun_y)
    sr = sr + warm_w * 0.42_sp * sun_r
    sg = sg + warm_w * 0.24_sp * sun_g
    sb = sb + warm_w * 0.07_sp * sun_b

    ! Subtle realistic Mie aureole + realistic 0.53-degree solar disk (not oversized).
    mie_halo = 0.055_sp * hg_phase(cos_t, 0.80_sp) + 0.016_sp * hg_phase(cos_t, 0.42_sp)
    sun_disk = smoothstep_sp(0.99992_sp, 0.999985_sp, cos_t) * 6.5_sp
    if (dy <= 0.0_sp) sun_disk = 0.0_sp
    sr = max(0.0_sp, sr + (mie_halo + sun_disk) * sun_r)
    sg = max(0.0_sp, sg + (mie_halo + sun_disk) * sun_g)
    sb = max(0.0_sp, sb + (mie_halo + sun_disk) * sun_b)
  end subroutine eval_sky_dome

  !> Trace one ground-level sky ray (deep sky + Perlin-Worley cumulus + cirrus + coastal horizon).
  pure subroutine trace_sky_ray(sim, dx, dy, dz, sx, sy, sz, nsteps, px, py, cr_out, cg_out, cb_out)
    type(sky_sim_t), intent(in) :: sim
    real(sp), intent(in) :: dx, dy, dz, sx, sy, sz
    integer, intent(in) :: nsteps, px, py
    real(sp), intent(out) :: cr_out, cg_out, cb_out
    real(sp) :: sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b
    real(sp) :: h_base, h_top, t0, t1, dt, dt_base, t_cur, jitter, dist_mid
    real(sp) :: wx, wy_alt, wz, rho, cov_loc, trans, scat_r, scat_g, scat_b
    real(sp) :: cos_t, phase_v, tau_sun, s_dist, s_wx, s_wy, s_wz, s_rho
    real(sp) :: ms_light, powder, h_norm, amb_w, lit_r, lit_g, lit_b, alpha_s, haze_f
    real(sp) :: cir_d, cir_x, cir_z, cir_v, cir_t, cir_a
    real(sp) :: az, far_h, cape_h, sea_d, rx, rz, w1, w2, w_nx, w_nz, ry
    real(sp) :: fres, spec_s, fog_w, land_w, cape_w, tr_r, tr_g, tr_b, refl_r, refl_g, refl_b
    integer :: step, s_k, n_sh
    logical :: detail_on

    az = atan2(dx, dz)
    ! Subtle layered Pacific coastal headlands on left/right horizon (~3.5-4.5% height; open sea center).
    far_h = 0.005_sp + 0.036_sp * fbm2_rot(az * 2.6_sp + 1.4_sp, 2.3_sp, 3, 907) * &
            smoothstep_sp(0.18_sp, 0.72_sp, abs(sin(az * 1.15_sp + 0.12_sp)))
    cape_h = 0.002_sp + 0.032_sp * fbm2_rot(az * 4.4_sp + 7.2_sp, 5.1_sp, 3, 941) * &
             smoothstep_sp(0.32_sp, 0.84_sp, sin(az * 1.35_sp - 0.65_sp))

    if (dy <= 0.0_sp) then
      ! Calm reflective Pacific ocean seen from a quiet 42 m coastal overlook.
      call eval_sky_dome(dx, dy, dz, sx, sy, sz, sim%tod_preset, &
           sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b)
      sea_d = 42.0_sp / max(0.0025_sp, -dy)
      rx = dx * sea_d; rz = dz * sea_d
      ! Multi-scale animated ocean swells foreshortened naturally with distance.
      w1 = noise2_sp(rx * 0.055_sp + real(sim%sim_time_s, sp) * 0.42_sp, &
                     rz * 0.095_sp - real(sim%sim_time_s, sp) * 0.28_sp, 953) - 0.5_sp
      w2 = noise2_sp(rx * 0.18_sp - real(sim%sim_time_s, sp) * 0.55_sp, &
                     rz * 0.26_sp + real(sim%sim_time_s, sp) * 0.36_sp, 967) - 0.5_sp
      w_nx = (w1 * 0.09_sp + w2 * 0.045_sp) / (1.0_sp + sea_d * 0.0008_sp)
      w_nz = (w1 * 0.12_sp - w2 * 0.055_sp) / (1.0_sp + sea_d * 0.0008_sp)
      ry = max(0.012_sp, -dy + abs(w_nx) * 0.45_sp + w_nz * 0.35_sp)
      ! Realistic grazing Fresnel: deep marine Pacific blue in foreground, luminous horizon sheen.
      fres = 0.04_sp + 0.86_sp * (1.0_sp - min(1.0_sp, -dy * 4.4_sp))**5

      ! Soft sparkling solar glitter path across rolling ocean waves.
      cos_t = max(0.0_sp, (dx + w_nx) * sx + ry * sy + (dz + w_nz) * sz)
      spec_s = (cos_t ** 72) * 2.1_sp * exp(-sea_d * 0.00012_sp) + &
               (cos_t ** 18) * 0.14_sp * exp(-sea_d * 0.00008_sp)

      ! Deep coastal Pacific teal-navy water body + Fresnel sky reflection.
      refl_r = (hz_r * 0.52_sp + amb_r * 0.48_sp) * 0.72_sp + sr * 0.18_sp
      refl_g = (hz_g * 0.52_sp + amb_g * 0.48_sp) * 0.75_sp + sg * 0.18_sp
      refl_b = (hz_b * 0.52_sp + amb_b * 0.48_sp) * 0.80_sp + sb * 0.18_sp
      cr_out = (1.0_sp - fres) * (0.007_sp + 0.020_sp * amb_r) + fres * refl_r + spec_s * sun_r
      cg_out = (1.0_sp - fres) * (0.026_sp + 0.040_sp * amb_g) + fres * refl_g + spec_s * sun_g
      cb_out = (1.0_sp - fres) * (0.048_sp + 0.062_sp * amb_b) + fres * refl_b + spec_s * sun_b

      ! Gentle marine horizon mist welds sea smoothly to sky with zero harsh seam.
      fog_w = exp(-max(0.0_sp, -dy) * 44.0_sp)
      cr_out = cr_out + fog_w * (hz_r * 0.84_sp - cr_out) * 0.68_sp
      cg_out = cg_out + fog_w * (hz_g * 0.86_sp - cg_out) * 0.68_sp
      cb_out = cb_out + fog_w * (hz_b * 0.88_sp - cb_out) * 0.68_sp
      return
    end if

    call eval_sky_dome(dx, dy, dz, sx, sy, sz, sim%tod_preset, &
         sr, sg, sb, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b, amb_r, amb_g, amb_b)

    ! Cloud shell altitude in meters based on WMO genus.
    select case (sim%cloud_type)
    case (SKY_CLOUD_CUMULUS_CIRRUS)
      h_base = 1450.0_sp; h_top = 3450.0_sp
    case (SKY_CLOUD_STRATOCUMULUS)
      h_base = 1250.0_sp; h_top = 2300.0_sp
    case default
      ! WMO Cumulus humilis: classic coastal LCL ~1.45 km, fair-weather cauliflower depth ~1.25 km.
      h_base = 1450.0_sp; h_top = 2700.0_sp
    end select

    ! High-altitude Cirrus ice filaments at 9.4 km for upper-troposphere scale & parallax.
    if (dy > 0.04_sp) then
      cir_d = min(135000.0_sp, shell_dist(dy, 9400.0_sp))
      cir_t = real(sim%sim_time_s, sp)
      cir_x = dx * cir_d - sim%wind_ms * 2.2_sp * cir_t + sim%seed_ox * 40.0_sp
      cir_z = dz * cir_d - sim%wind_ms * 0.6_sp * cir_t + sim%seed_oz * 40.0_sp
      cir_v = fbm2_rot(cir_x * 0.000048_sp, &
              cir_z * 0.00022_sp + 0.55_sp * sin(cir_x * 0.000028_sp), 3, 613)
      cir_a = smoothstep_sp(0.54_sp, 0.80_sp, cir_v) * smoothstep_sp(0.04_sp, 0.20_sp, dy)
      if (sim%cloud_type == SKY_CLOUD_CUMULUS_CIRRUS) then
        cir_a = cir_a * 0.52_sp
      else if (sim%cloud_type == SKY_CLOUD_HUMILIS) then
        cir_a = cir_a * 0.16_sp
      else
        cir_a = cir_a * 0.08_sp
      end if
      if (cir_a > 0.004_sp) then
        sr = sr * (1.0_sp - cir_a) + cir_a * (0.68_sp * sun_r + 0.30_sp * hz_r)
        sg = sg * (1.0_sp - cir_a) + cir_a * (0.68_sp * sun_g + 0.30_sp * hz_g)
        sb = sb * (1.0_sp - cir_a) + cir_a * (0.68_sp * sun_b + 0.30_sp * hz_b)
      end if
    end if

    ! Volumetric cumulus march through curved planetary shell [h_base, h_top].
    t0 = shell_dist(dy, h_base)
    t1 = min(t0 + 28000.0_sp, shell_dist(dy, h_top))
    trans = 1.0_sp
    scat_r = 0.0_sp; scat_g = 0.0_sp; scat_b = 0.0_sp
    dist_mid = t0

    if (t0 < 48000.0_sp .and. t1 > t0 + 15.0_sp .and. dy > 0.012_sp) then
      dt_base = (t1 - t0) / real(max(12, nsteps), sp)
      jitter = 0.45_sp * (ign_dither(px, py) + 0.5_sp)
      t_cur = t0 + jitter * dt_base
      cos_t = max(-1.0_sp, min(1.0_sp, dx * sx + dy * sy + dz * sz))
      ! Dual-lobe Henyey-Greenstein phase: luminous silver linings + soft isotropic scatter.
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
          call sample_cloud_density(sim, wx, wy_alt, wz, h_base, h_top, detail_on, rho, cov_loc)
          if (cov_loc <= 0.01_sp) then
            ! Empty-space acceleration skips clear-sky pockets cleanly without quality loss.
            t_cur = t_cur + dt * 1.65_sp
            if (t_cur > t1) exit
            cycle
          end if
          if (rho > 1.0e-5_sp) then
            ! Smooth C1 sun-shadow march reusing local macro coverage (L2-cached LUT only).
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

            ! 3-octave Wrenninge multiple scattering + Nubis Beer-Powder contour sculpting.
            ms_light = 0.58_sp * exp(-tau_sun * 1.40_sp) + &
                       0.30_sp * exp(-tau_sun * 0.34_sp) + &
                       0.12_sp * exp(-tau_sun * 0.08_sp)
            powder = 0.68_sp + 0.44_sp * (1.0_sp - exp(-rho * min(dt, 140.0_sp) * 2.2_sp))
            h_norm = max(0.0_sp, min(1.0_sp, (wy_alt - h_base) / max(100.0_sp, h_top - h_base)))

            ! Luminous sunlit cauliflower crowns contrasting against cool shadowed flat LCL bases.
            amb_w = 0.24_sp + 0.64_sp * h_norm**0.80_sp
            lit_r = sun_r * ms_light * phase_v * powder * (0.46_sp + 0.62_sp * h_norm**0.42_sp) + &
                    amb_r * amb_w * (0.76_sp + 0.34_sp * exp(-tau_sun * 0.4_sp))
            lit_g = sun_g * ms_light * phase_v * powder * (0.46_sp + 0.62_sp * h_norm**0.42_sp) + &
                    amb_g * amb_w * (0.76_sp + 0.34_sp * exp(-tau_sun * 0.4_sp))
            lit_b = sun_b * ms_light * phase_v * powder * (0.46_sp + 0.62_sp * h_norm**0.42_sp) + &
                    amb_b * amb_w * (0.82_sp + 0.28_sp * exp(-tau_sun * 0.4_sp))

            ! Cap per-step optical thickness at grazing angles to eliminate jitter stipple.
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

    ! Aerial perspective blends distant horizon clouds softly into marine horizon haze.
    haze_f = 1.0_sp - exp(-dist_mid * 0.000032_sp)
    cr_out = (scat_r + trans * sr) * (1.0_sp - haze_f * (1.0_sp - trans)) + &
             hz_r * (haze_f * (1.0_sp - trans))
    cg_out = (scat_g + trans * sg) * (1.0_sp - haze_f * (1.0_sp - trans)) + &
             hz_g * (haze_f * (1.0_sp - trans))
    cb_out = (scat_b + trans * sb) * (1.0_sp - haze_f * (1.0_sp - trans)) + &
             hz_b * (haze_f * (1.0_sp - trans))

    ! Softly anti-aliased distant coastal mountain ridge & foreground Pacific cape (~3.5-4.5% height).
    land_w = 1.0_sp - smoothstep_sp(far_h - 0.0014_sp, far_h + 0.0024_sp, dy)
    if (land_w > 0.001_sp) then
      tr_r = 0.12_sp * amb_r + 0.46_sp * hz_r
      tr_g = 0.16_sp * amb_g + 0.49_sp * hz_g
      tr_b = 0.24_sp * amb_b + 0.55_sp * hz_b
      cr_out = cr_out + land_w * (tr_r - cr_out)
      cg_out = cg_out + land_w * (tr_g - cg_out)
      cb_out = cb_out + land_w * (tr_b - cb_out)
    end if
    cape_w = 1.0_sp - smoothstep_sp(cape_h - 0.0014_sp, cape_h + 0.0020_sp, dy)
    if (cape_w > 0.001_sp) then
      tr_r = 0.032_sp * (0.4_sp + 0.5_sp * sun_r) + 0.14_sp * hz_r
      tr_g = 0.052_sp * (0.4_sp + 0.5_sp * sun_g) + 0.16_sp * hz_g
      tr_b = 0.058_sp * (0.4_sp + 0.5_sp * sun_b) + 0.20_sp * hz_b
      cr_out = cr_out + cape_w * (tr_r - cr_out)
      cg_out = cg_out + cape_w * (tr_g - cg_out)
      cb_out = cb_out + cape_w * (tr_b - cb_out)
    end if
  end subroutine trace_sky_ray

  pure subroutine sky_render_scalar(sim, field, w_px, h_px, max_steps)
    type(sky_sim_t), intent(in) :: sim
    integer, intent(in) :: w_px, h_px
    real(sp), intent(out) :: field(w_px, h_px)
    integer, intent(in), optional :: max_steps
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

    do concurrent (py = 1:h_px, px = 1:w_px) local(ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, lum)
      ndx = (2.0_sp * (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp) - 1.0_sp) * 0.52_sp * asp
      ndy = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)) * 0.52_sp
      dx = fx + ndx * rx + ndy * ux
      dy = fy + ndx * ry + ndy * uy
      dz = fz + ndx * rz + ndy * uz
      inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dy * dy + dz * dz))
      call trace_sky_ray(sim, dx * inv_d, dy * inv_d, dz * inv_d, sun_x, sun_y, sun_z, &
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

    do concurrent (py = 1:h_px, px = 1:w_px) local(ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, mr, mg, mb, scan_m)
      ndx = (2.0_sp * (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp) - 1.0_sp) * 0.52_sp * asp
      ndy = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)) * 0.52_sp
      dx = fx + ndx * rx + ndy * ux
      dy = fy + ndx * ry + ndy * uy
      dz = fz + ndx * rz + ndy * uz
      inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dy * dy + dz * dz))
      call trace_sky_ray(sim, dx * inv_d, dy * inv_d, dz * inv_d, sun_x, sun_y, sun_z, &
           nsteps, px, py, cr, cg, cb)
      ! ACES filmic tone map + sRGB gamma 1/2.2 preserves crisp white highlights & rich blue sky.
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
