!> Pure-Fortran 2018 ground-level Open-Ocean Dispersive Wave & Horizon Scene (Wave 96).
!>
!> IMPORTANT SCIENTIFIC DISCLOSURE:
!> This scene renders synthetic procedural directional deep-water gravity waves
!> (omega^2 = g * k dispersion), Fresnel sky reflection, subsurface crest scattering,
!> and sea-foam lace for quiet ambient observation. It is NOT a coastal surf or
!> tsunami solver (use `swirltran runup` for the Audusse 2004 shallow-water solver).
!>
!> Architecture (100% pure standard Fortran 2018, zero external libraries):
!> - 8-component directional deep-water gravity wave spectrum with analytical
!>   steepened wave crests and exact analytical surface normals (zero flicker).
!> - Ray-heightfield marching + 3-step binary root refinement for crisp 3D swells.
!> - Schlick Fresnel sky reflection, backlit emerald-turquoise subsurface wave
!>   crest translucency, sun/moon glitter path, and steep-crest sea-foam lace.
!> - 3 sea states (Glassy Calm, Trade-Wind Swells, North Pacific Storm) and
!>   4 lighting moods (Golden Sunset, Silver Moonrise, Trade-Wind Noon, Blue-Hour Dusk).
!> - Closed-form deterministic evaluation strictly at (seed, view, sim_time_s).
module swirltran_ocean
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_light_field, only: light_field_t, light_field_reset, light_field_dir, &
       light_field_sample, light_field_sample_horizon, light_field_integrate_fill
  use swirltran_palette, only: DISPLAY_OLED, DISPLAY_CRT, DISPLAY_LCD, DISPLAY_VECTOR
  implicit none
  private

  public :: ocean_sim_t
  public :: OCEAN_SEA_CALM, OCEAN_SEA_SWELL, OCEAN_SEA_STORM, OCEAN_NUM_SEAS
  public :: OCEAN_LIGHT_GOLDEN, OCEAN_LIGHT_MOON, OCEAN_LIGHT_NOON, OCEAN_LIGHT_DUSK, OCEAN_NUM_LIGHTS
  public :: ocean_init, ocean_step, ocean_pan
  public :: ocean_cycle_sea, ocean_cycle_light
  public :: ocean_sea_name, ocean_light_name
  public :: ocean_render_rgb, ocean_render_scalar, ocean_build_light_field, ocean_sample_sky, ocean_sample_env

  integer, parameter :: OCEAN_SEA_CALM  = 1
  integer, parameter :: OCEAN_SEA_SWELL = 2
  integer, parameter :: OCEAN_SEA_STORM = 3
  integer, parameter :: OCEAN_NUM_SEAS  = 3

  integer, parameter :: OCEAN_LIGHT_GOLDEN = 1
  integer, parameter :: OCEAN_LIGHT_MOON   = 2
  integer, parameter :: OCEAN_LIGHT_NOON   = 3
  integer, parameter :: OCEAN_LIGHT_DUSK   = 4
  integer, parameter :: OCEAN_NUM_LIGHTS   = 4

  real(sp), parameter :: PI_SP     = 3.1415926535897932_sp
  real(sp), parameter :: TWO_PI_SP = 6.2831853071795865_sp
  real(sp), parameter :: DEG2RAD   = PI_SP / 180.0_sp

  !> 8 directional deep-water wave trains (wavevector kx, kz, wavenumber k, omega=sqrt(g*k), amp).
  real(sp), parameter :: W_KX(8) = [ 0.052_sp, -0.041_sp,  0.095_sp, -0.078_sp, &
                                     0.165_sp, -0.140_sp,  0.295_sp, -0.245_sp ]
  real(sp), parameter :: W_KZ(8) = [ 0.088_sp,  0.112_sp,  0.155_sp,  0.190_sp, &
                                     0.240_sp,  0.310_sp,  0.410_sp,  0.520_sp ]
  real(sp), parameter :: W_OM(8) = [ 1.001_sp,  1.084_sp,  1.336_sp,  1.420_sp, &
                                     1.691_sp,  1.828_sp,  2.226_sp,  2.376_sp ]
  real(sp), parameter :: W_AM(8) = [ 0.560_sp,  0.410_sp,  0.265_sp,  0.195_sp, &
                                     0.115_sp,  0.085_sp,  0.048_sp,  0.032_sp ]

  integer, parameter :: OCEAN_ENV_AZ = 64
  integer, parameter :: OCEAN_ENV_EL = 16

  !> 6 non-collinear analytic gravity-capillary ripple components (irrational angle ratios,
  !> exact dispersion omega^2 = g*k + (sigma/rho)*k^3, zero cyclic tiling or screen noise).
  real(sp), parameter :: RIP_KX(6) = [  1.18_sp, -1.59_sp,  2.47_sp, -2.23_sp,  3.81_sp, -3.44_sp ]
  real(sp), parameter :: RIP_KZ(6) = [  1.73_sp,  1.37_sp,  2.11_sp,  2.93_sp,  3.17_sp,  4.29_sp ]
  real(sp), parameter :: RIP_OM(6) = [  4.54_sp,  4.54_sp,  5.65_sp,  6.01_sp,  6.97_sp,  7.34_sp ]
  real(sp), parameter :: RIP_AM(6) = [  0.42_sp,  0.36_sp,  0.28_sp,  0.22_sp,  0.16_sp,  0.12_sp ]
  real(sp), parameter :: RIP_UX(6) = [  0.56348_sp, -0.75757_sp,  0.76034_sp, -0.60563_sp,  0.76872_sp, -0.62558_sp ]
  real(sp), parameter :: RIP_UZ(6) = [  0.82613_sp,  0.65275_sp,  0.64952_sp,  0.79574_sp,  0.63959_sp,  0.78016_sp ]

  ! Frame-local linear radiance and bounded L1-resident directional environment map.
  ! No history, heap storage or view-dependent state.
  type :: ocean_light_t
    integer :: light_id
    real(sp) :: t_s, sx, sy, sz, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b
    real(sp) :: zen_r, zen_g, zen_b, mid_r, mid_g, mid_b
    real(sp) :: transmission, fill(3)
    logical :: coupled, use_ext
    type(light_field_t) :: lf
  end type ocean_light_t

  type :: ocean_sim_t
    integer(i64) :: seed = 2026_i64
    integer :: step_count = 0
    integer :: sea_state = OCEAN_SEA_SWELL
    integer :: light_id = OCEAN_LIGHT_GOLDEN
    real(dp) :: sim_time_s = 0.0_dp
    real(sp) :: playback_speed = 1.0_sp
    real(sp) :: cam_yaw = 0.0_sp
    real(sp) :: cam_pitch = -0.06_sp
    real(sp) :: seed_ph = 0.0_sp
  end type ocean_sim_t

contains

  pure function ocean_sea_name(sid) result(lbl)
    integer, intent(in) :: sid
    character(len=22) :: lbl
    select case (sid)
    case (OCEAN_SEA_CALM);  lbl = 'Glassy Calm'
    case (OCEAN_SEA_SWELL); lbl = 'Trade-Wind Swells'
    case (OCEAN_SEA_STORM); lbl = 'North Pacific Storm'
    case default;           lbl = 'Trade-Wind Swells'
    end select
  end function ocean_sea_name

  pure function ocean_light_name(lid) result(lbl)
    integer, intent(in) :: lid
    character(len=20) :: lbl
    select case (lid)
    case (OCEAN_LIGHT_GOLDEN); lbl = 'Golden Sunset'
    case (OCEAN_LIGHT_MOON);   lbl = 'Silver Moonrise'
    case (OCEAN_LIGHT_NOON);   lbl = 'Trade-Wind Noon'
    case (OCEAN_LIGHT_DUSK);   lbl = 'Blue-Hour Dusk'
    case default;              lbl = 'Golden Sunset'
    end select
  end function ocean_light_name

  pure subroutine ocean_init(sim, seed, sea_state, light_id)
    type(ocean_sim_t), intent(inout) :: sim
    integer(i64), intent(in) :: seed
    integer, intent(in), optional :: sea_state, light_id
    integer(i64) :: sm

    sim%seed = seed
    sm = modulo(iand(seed, 1073741823_i64) * 2654435761_i64 + 53_i64, 1000003_i64)
    sim%seed_ph = real(mod(sm, 6283_i64), sp) * 0.001_sp
    sim%step_count = 0
    sim%sim_time_s = 0.0_dp
    sim%playback_speed = 1.0_sp
    sim%cam_yaw = 0.0_sp
    sim%cam_pitch = -0.06_sp
    sim%sea_state = OCEAN_SEA_SWELL
    sim%light_id = OCEAN_LIGHT_GOLDEN
    if (present(sea_state)) sim%sea_state = max(1, min(OCEAN_NUM_SEAS, sea_state))
    if (present(light_id))  sim%light_id  = max(1, min(OCEAN_NUM_LIGHTS, light_id))
  end subroutine ocean_init

  pure subroutine ocean_step(sim, dt_s)
    type(ocean_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: dt_s
    real(dp) :: h
    h = 0.08_dp
    if (present(dt_s)) then
      if (ieee_is_finite(dt_s)) h = max(0.0_dp, min(3600.0_dp, dt_s))
    end if
    sim%step_count = sim%step_count + 1
    sim%sim_time_s = sim%sim_time_s + h * real(max(0.0_sp, min(64.0_sp, sim%playback_speed)), dp)
  end subroutine ocean_step

  pure subroutine ocean_pan(sim, dyaw, dpitch)
    type(ocean_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: dyaw, dpitch
    if (ieee_is_finite(dyaw)) sim%cam_yaw = modulo(sim%cam_yaw + dyaw + PI_SP, TWO_PI_SP) - PI_SP
    if (ieee_is_finite(dpitch)) sim%cam_pitch = max(-0.42_sp, min(0.55_sp, sim%cam_pitch + dpitch))
  end subroutine ocean_pan

  pure subroutine ocean_cycle_sea(sim)
    type(ocean_sim_t), intent(inout) :: sim
    sim%sea_state = mod(sim%sea_state, OCEAN_NUM_SEAS) + 1
  end subroutine ocean_cycle_sea

  pure subroutine ocean_cycle_light(sim)
    type(ocean_sim_t), intent(inout) :: sim
    sim%light_id = mod(sim%light_id, OCEAN_NUM_LIGHTS) + 1
  end subroutine ocean_cycle_light

  pure real(sp) function smoothstep_o(e0, e1, x) result(t)
    real(sp), intent(in) :: e0, e1, x
    real(sp) :: u
    u = max(0.0_sp, min(1.0_sp, (x - e0) / max(1.0e-5_sp, e1 - e0)))
    t = u * u * (3.0_sp - 2.0_sp * u)
  end function smoothstep_o

  pure real(sp) function hash2_o(ix, iz, salt) result(v)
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
  end function hash2_o

  pure real(sp) function noise2_o(x, z, salt) result(v)
    real(sp), intent(in) :: x, z
    integer, intent(in) :: salt
    integer :: ix, iz
    real(sp) :: fx, fz, ux, uz, c00, c10, c01, c11, x0, x1
    ix = floor(x); iz = floor(z)
    fx = x - real(ix, sp); fz = z - real(iz, sp)
    ux = fx * fx * fx * (fx * (fx * 6.0_sp - 15.0_sp) + 10.0_sp)
    uz = fz * fz * fz * (fz * (fz * 6.0_sp - 15.0_sp) + 10.0_sp)
    c00 = hash2_o(ix,     iz,     salt); c10 = hash2_o(ix + 1, iz,     salt)
    c01 = hash2_o(ix,     iz + 1, salt); c11 = hash2_o(ix + 1, iz + 1, salt)
    x0 = c00 + (c10 - c00) * ux
    x1 = c01 + (c11 - c01) * ux
    v  = x0 + (x1 - x0) * uz
  end function noise2_o

  pure real(sp) function fbm2_o(x, z, octaves, salt) result(acc)
    real(sp), intent(in) :: x, z
    integer, intent(in) :: octaves, salt
    real(sp) :: px, pz, nx, nz, amp, norm
    integer :: k
    px = x; pz = z; amp = 0.5_sp; acc = 0.0_sp; norm = 0.0_sp
    do k = 1, octaves
      acc = acc + amp * noise2_o(px, pz, salt + k * 43)
      norm = norm + amp
      nx = 1.63_sp * px - 1.17_sp * pz + 19.4_sp
      nz = 1.17_sp * px + 1.63_sp * pz + 37.1_sp
      px = nx; pz = nz
      amp = amp * 0.5_sp
    end do
    acc = acc / max(1.0e-5_sp, norm)
  end function fbm2_o

  !> Evaluate steepened trochoidal-like wave surface height h(x, z, t) and analytical gradients.
  pure subroutine eval_wave_height(x, z, t_s, seed_ph, amp_s, n_oct, h_out, dhdx, dhdz, crest_out)
    real(sp), intent(in) :: x, z, t_s, seed_ph, amp_s
    integer, intent(in) :: n_oct
    real(sp), intent(out) :: h_out, dhdx, dhdz, crest_out
    real(sp) :: ph, s, c, base_u, d_base, a_k
    integer :: k

    h_out = 0.0_sp; dhdx = 0.0_sp; dhdz = 0.0_sp; crest_out = 0.0_sp
    do k = 1, n_oct
      ph = W_KX(k) * x + W_KZ(k) * z - W_OM(k) * t_s + seed_ph * real(k, sp)
      s = sin(ph)
      c = cos(ph)
      ! Steepened wave crest: ((1 + sin)/2)^1.55 sharpens crests & broadens troughs like Gerstner swells.
      base_u = 0.5_sp * (1.0_sp + s)
      a_k = amp_s * W_AM(k)
      h_out = h_out + a_k * (2.0_sp * (base_u * sqrt(max(1.0e-5_sp, base_u))) - 1.0_sp)
      d_base = a_k * 1.5_sp * sqrt(max(1.0e-5_sp, base_u)) * c
      dhdx = dhdx + d_base * W_KX(k)
      dhdz = dhdz + d_base * W_KZ(k)
      if (k <= 4) crest_out = crest_out + a_k * max(0.0_sp, s)
    end do
  end subroutine eval_wave_height

  !> One sample of the same advected cloud field for sky, reflection and source.
  pure real(sp) function marine_opacity(light, dx, y_cl, dz) result(cl_a)
    type(ocean_light_t), intent(in) :: light
    real(sp), intent(in) :: dx, y_cl, dz
    real(sp) :: cl_d, cl_x, cl_z, cl_v

    cl_a = 0.0_sp
    if (y_cl > 0.025_sp) then
      cl_d = min(42000.0_sp, 2200.0_sp / max(0.035_sp, y_cl))
      cl_x = dx * cl_d - 14.0_sp * light%t_s
      cl_z = dz * cl_d - 4.0_sp * light%t_s
      cl_v = fbm2_o(cl_x * 0.00022_sp, cl_z * 0.00038_sp, 3, 211)
      cl_a = smoothstep_o(0.52_sp, 0.78_sp, cl_v) * smoothstep_o(0.025_sp, 0.14_sp, y_cl) * &
             merge(0.38_sp, 0.68_sp, light%light_id == OCEAN_LIGHT_MOON)
      if (.not. light%coupled .and. cl_a <= 0.005_sp) cl_a = 0.0_sp
    end if
  end function marine_opacity

  pure subroutine frame_light(sim, nsteps, light, ext_light)
    type(ocean_sim_t), intent(in) :: sim
    integer, intent(in) :: nsteps
    type(ocean_light_t), intent(out) :: light
    type(light_field_t), intent(in), optional :: ext_light
    real(sp) :: el_deg, az_deg, ce, se, y_el, dx_i, dz_i
    real(sp) :: sr, sg, sb, acc(3)
    integer :: i, j

    light%light_id = sim%light_id
    light%t_s = real(sim%sim_time_s, sp)
    light%coupled = nsteps > 24
    light%use_ext = .false.

    if (present(ext_light)) then
      if (light%coupled .and. ext_light%coupled) then
        light%use_ext = .true.
        light%lf = ext_light
        light%sx = ext_light%sx; light%sy = ext_light%sy; light%sz = ext_light%sz
        light%sun_r = ext_light%sun_rgb(1); light%sun_g = ext_light%sun_rgb(2); light%sun_b = ext_light%sun_rgb(3)
        light%hz_r  = ext_light%hz_rgb(1);  light%hz_g  = ext_light%hz_rgb(2);  light%hz_b  = ext_light%hz_rgb(3)
        light%zen_r = 0.0_sp; light%zen_g = 0.0_sp; light%zen_b = 0.0_sp
        light%mid_r = 0.0_sp; light%mid_g = 0.0_sp; light%mid_b = 0.0_sp
        light%transmission = max(0.0_sp, min(1.0_sp, ext_light%sun_trans))
        light%fill = ext_light%fill
        return
      end if
    end if

    select case (light%light_id)
    case (OCEAN_LIGHT_MOON)
      el_deg = 12.5_sp; az_deg = -14.0_sp
      light%zen_r = 0.005_sp; light%zen_g = 0.012_sp; light%zen_b = 0.044_sp
      light%mid_r = 0.016_sp; light%mid_g = 0.036_sp; light%mid_b = 0.095_sp
      light%hz_r  = 0.052_sp; light%hz_g  = 0.096_sp; light%hz_b  = 0.185_sp
      light%sun_r = 0.900_sp; light%sun_g = 0.980_sp; light%sun_b = 1.220_sp
    case (OCEAN_LIGHT_NOON)
      el_deg = 36.0_sp; az_deg = -20.0_sp
      light%zen_r = 0.014_sp; light%zen_g = 0.108_sp; light%zen_b = 0.440_sp
      light%mid_r = 0.088_sp; light%mid_g = 0.280_sp; light%mid_b = 0.640_sp
      light%hz_r  = 0.420_sp; light%hz_g  = 0.650_sp; light%hz_b  = 0.860_sp
      light%sun_r = 1.850_sp; light%sun_g = 1.760_sp; light%sun_b = 1.580_sp
    case (OCEAN_LIGHT_DUSK)
      el_deg = 2.5_sp;  az_deg = -18.0_sp
      light%zen_r = 0.012_sp; light%zen_g = 0.026_sp; light%zen_b = 0.135_sp
      light%mid_r = 0.160_sp; light%mid_g = 0.115_sp; light%mid_b = 0.260_sp
      light%hz_r  = 0.820_sp; light%hz_g  = 0.290_sp; light%hz_b  = 0.240_sp
      light%sun_r = 1.620_sp; light%sun_g = 0.560_sp; light%sun_b = 0.260_sp
    case default  ! Dramatic Golden Sunset over open Pacific (deep twilight indigo zenith -> burnt amber horizon)
      el_deg = 6.2_sp;  az_deg = -16.0_sp
      light%zen_r = 0.018_sp; light%zen_g = 0.056_sp; light%zen_b = 0.225_sp
      light%mid_r = 0.195_sp; light%mid_g = 0.190_sp; light%mid_b = 0.340_sp
      light%hz_r  = 1.080_sp; light%hz_g  = 0.440_sp; light%hz_b  = 0.160_sp
      light%sun_r = 2.250_sp; light%sun_g = 0.940_sp; light%sun_b = 0.300_sp
    end select

    se = sin(el_deg * DEG2RAD); ce = cos(el_deg * DEG2RAD)
    light%sx = ce * sin(az_deg * DEG2RAD); light%sy = se; light%sz = ce * cos(az_deg * DEG2RAD)

    call light_field_reset(light%lf, OCEAN_ENV_AZ, OCEAN_ENV_EL, light%coupled)
    light%lf%sx = light%sx; light%lf%sy = light%sy; light%lf%sz = light%sz
    light%lf%sun_rgb = [light%sun_r, light%sun_g, light%sun_b]
    light%lf%hz_rgb  = [light%hz_r,  light%hz_g,  light%hz_b]
    light%transmission = 1.0_sp
    light%fill = [light%hz_r, light%hz_g, light%hz_b]
    light%lf%sun_trans = light%transmission
    light%lf%fill = light%fill
    if (.not. light%coupled) return

    light%transmission = 1.0_sp - marine_opacity(light, light%sx, light%sy, light%sz)
    light%lf%sun_trans = light%transmission

    ! Precompute bounded 64x16 disk-free directional sky radiance LUT once per frame.
    ! Elevation mapping y = u^2 concentrates angular resolution near the horizon.
    do concurrent (j = 1:OCEAN_ENV_EL, i = 1:OCEAN_ENV_AZ) local(y_el, dx_i, dz_i, sr, sg, sb)
      call light_field_dir(i, j, OCEAN_ENV_AZ, OCEAN_ENV_EL, dx_i, y_el, dz_i)
      call eval_ocean_sky(light, dx_i, y_el, dz_i, .true., sr, sg, sb)
      light%lf%env_rgb(1, i, j) = sr
      light%lf%env_rgb(2, i, j) = sg
      light%lf%env_rgb(3, i, j) = sb
    end do

    ! Cosine-weighted upper-hemisphere diffuse sky irradiance (disk-free, zero double-counting).
    call light_field_integrate_fill(light%lf, acc)
    light%fill = 0.72_sp * [light%hz_r, light%hz_g, light%hz_b] + 0.28_sp * acc
    light%lf%fill = light%fill
  end subroutine frame_light

  !> Build and export Open Ocean's own bounded directional light field.
  pure subroutine ocean_build_light_field(sim, lf, max_steps)
    type(ocean_sim_t), intent(in) :: sim
    type(light_field_t), intent(out) :: lf
    integer, intent(in), optional :: max_steps
    type(ocean_light_t) :: light
    integer :: nsteps

    nsteps = 32
    if (present(max_steps)) nsteps = max(16, min(48, max_steps))
    call frame_light(sim, nsteps, light)
    lf = light%lf
  end subroutine ocean_build_light_field

  !> Sample an upper-hemisphere unit direction in linear RGB, before tone mapping.
  !> The reflected environment omits the disk and stars. The last output is
  !> the fraction of direct sun or moon light reaching the water.
  pure subroutine ocean_sample_sky(sim, direction, visible, reflected, transmission)
    type(ocean_sim_t), intent(in) :: sim
    real(sp), intent(in) :: direction(3)
    real(sp), intent(out) :: visible(3), reflected(3), transmission
    type(ocean_light_t) :: light

    call frame_light(sim, 32, light)
    call eval_ocean_sky(light, direction(1), direction(2), direction(3), .false., visible(1), visible(2), visible(3))
    call eval_ocean_sky(light, direction(1), direction(2), direction(3), .true., reflected(1), reflected(2), reflected(3))
    transmission = light%transmission
  end subroutine ocean_sample_sky

  !> Sample the precomputed directional environment map and hemispheric diffuse fill.
  pure subroutine ocean_sample_env(sim, direction, env_rgb, fill, transmission)
    type(ocean_sim_t), intent(in) :: sim
    real(sp), intent(in) :: direction(3)
    real(sp), intent(out) :: env_rgb(3), fill(3), transmission
    type(ocean_light_t) :: light
    real(sp) :: inv_d, dx, dy, dz

    call frame_light(sim, 32, light)
    inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(direction(1)**2 + direction(2)**2 + direction(3)**2))
    dx = direction(1) * inv_d
    dy = direction(2) * inv_d
    dz = direction(3) * inv_d
    call light_field_sample(light%lf, dx, dy, dz, env_rgb(1), env_rgb(2), env_rgb(3))
    fill = light%fill
    transmission = light%transmission
  end subroutine ocean_sample_env

  !> Analytic clear-sky Rayleigh/Mie dome, horizon glow, and optional disk/stars (no cloud fbm).
  pure subroutine eval_ocean_clear_sky(light, dx, dy, dz, is_refl, sr, sg, sb)
    type(ocean_light_t), intent(in) :: light
    real(sp), intent(in) :: dx, dy, dz
    logical, intent(in) :: is_refl
    real(sp), intent(out) :: sr, sg, sb
    real(sp) :: y_cl, zen, mid_t, cos_t, halo, disk
    real(sp) :: az, el, u_s, v_s, gx_i, gz_i, fx, fz, jx, jz, st_p, st_b
    integer :: ix, iz

    y_cl = max(0.0_sp, dy)
    mid_t = smoothstep_o(0.0_sp, 0.22_sp, y_cl)
    zen = y_cl ** 0.54_sp
    cos_t = max(-1.0_sp, min(1.0_sp, dx * light%sx + dy * light%sy + dz * light%sz))

    sr = light%hz_r + (light%mid_r - light%hz_r) * mid_t
    sg = light%hz_g + (light%mid_g - light%hz_g) * mid_t
    sb = light%hz_b + (light%mid_b - light%hz_b) * mid_t
    sr = sr + (light%zen_r - sr) * zen
    sg = sg + (light%zen_g - sg) * zen
    sb = sb + (light%zen_b - sb) * zen

    ! Warm directional horizon afterglow concentrated around sun/moon azimuth.
    sr = sr + max(0.0_sp, cos_t)**4 * exp(-y_cl * 5.2_sp) * 0.48_sp * light%sun_r
    sg = sg + max(0.0_sp, cos_t)**4 * exp(-y_cl * 5.2_sp) * 0.24_sp * light%sun_g
    sb = sb + max(0.0_sp, cos_t)**4 * exp(-y_cl * 5.2_sp) * 0.07_sp * light%sun_b

    halo = 0.16_sp * max(0.0_sp, cos_t)**22 + 0.032_sp * max(0.0_sp, cos_t)**5
    disk = smoothstep_o(0.99982_sp, 0.99994_sp, cos_t) * merge(4.6_sp, 7.5_sp, light%light_id == OCEAN_LIGHT_MOON)
    if (is_refl) disk = 0.0_sp
    sr = max(0.0_sp, sr + (halo + disk) * light%sun_r)
    sg = max(0.0_sp, sg + (halo + disk) * light%sun_g)
    sb = max(0.0_sp, sb + (halo + disk) * light%sun_b)

    ! Pinpoint stars in Silver Moonrise sky.
    if ((.not. is_refl) .and. light%light_id == OCEAN_LIGHT_MOON .and. y_cl > 0.06_sp) then
      az = 0.0_sp
      if (abs(dx) + abs(dz) > 0.0_sp) az = atan2(dx, dz)
      el = asin(max(-1.0_sp, min(1.0_sp, y_cl)))
      u_s = az / (PI_SP * 0.5_sp); v_s = el / (PI_SP * 0.5_sp)
      gx_i = u_s * 140.0_sp + 19.0_sp; gz_i = v_s * 140.0_sp + 37.0_sp
      ix = floor(gx_i); iz = floor(gz_i)
      fx = gx_i - real(ix, sp); fz = gz_i - real(iz, sp)
      st_p = hash2_o(ix, iz, 617)
      if (st_p > 0.968_sp) then
        jx = 0.25_sp + 0.50_sp * hash2_o(ix, iz, 641)
        jz = 0.25_sp + 0.50_sp * hash2_o(ix, iz, 653)
        st_b = exp(-((fx - jx)**2 + (fz - jz)**2) * 190.0_sp) * smoothstep_o(0.06_sp, 0.20_sp, y_cl) * 0.85_sp
        sr = sr + st_b * 0.88_sp; sg = sg + st_b * 0.94_sp; sb = sb + st_b * 1.12_sp
      end if
    end if
  end subroutine eval_ocean_clear_sky

  pure subroutine eval_ocean_sky(light, dx, dy, dz, is_refl, sr, sg, sb)
    type(ocean_light_t), intent(in) :: light
    real(sp), intent(in) :: dx, dy, dz
    logical, intent(in) :: is_refl
    real(sp), intent(out) :: sr, sg, sb
    real(sp) :: y_cl, cl_a

    call eval_ocean_clear_sky(light, dx, dy, dz, is_refl, sr, sg, sb)
    y_cl = max(0.0_sp, dy)
    cl_a = marine_opacity(light, dx, y_cl, dz)
    if (cl_a > 0.0_sp) then
      sr = sr * (1.0_sp - cl_a) + cl_a * (0.44_sp * light%sun_r + 0.42_sp * light%hz_r)
      sg = sg * (1.0_sp - cl_a) + cl_a * (0.40_sp * light%sun_g + 0.40_sp * light%hz_g)
      sb = sb * (1.0_sp - cl_a) + cl_a * (0.44_sp * light%sun_b + 0.46_sp * light%hz_b)
    end if
  end subroutine eval_ocean_sky

  !> Trace one ground-level ocean ray (sky dome OR raymarched 3D dispersive wave surface).
  pure subroutine trace_ocean_ray(sim, light, dx, dy, dz, nsteps, cr_out, cg_out, cb_out)
    type(ocean_sim_t), intent(in) :: sim
    real(sp), intent(in) :: dx, dy, dz
    integer, intent(in) :: nsteps
    real(sp), intent(out) :: cr_out, cg_out, cb_out
    type(ocean_light_t), intent(in) :: light
    real(sp) :: sr, sg, sb, sx, sy, sz, sun_r, sun_g, sun_b, hz_r, hz_g, hz_b
    real(sp) :: t_s, cam_y, amp_s, amp_d, t_lo, t_hi, t_mid, t_hit, dt, px, py_r, pz
    real(sp) :: h_w, dhdx, dhdz, crest_v, nx, ny, nz, inv_n, cap_s, ph1, ph2, ph3, ph4
    real(sp) :: rdx, rdy, rdz, ndotv, fres, spec_s, sss_w, foam_w, foam_n, foam_web, fog_w
    real(sp) :: refl_r, refl_g, refl_b, deep_r, deep_g, deep_b, sss_r, sss_g, sss_b
    real(sp) :: wx_f, wz_f, alignment, r_ph, r_c, haze_m, dir_w, haze_r, haze_g, haze_b
    integer :: step, b, ns, n_oct, m
    logical :: hit

    t_s = real(sim%sim_time_s, sp)
    if (dy >= 0.0_sp) then
      if (light%use_ext) then
        call light_field_sample(light%lf, dx, dy, dz, cr_out, cg_out, cb_out)
        if (dy > 0.0_sp) then
          alignment = max(-1.0_sp, min(1.0_sp, dx * light%sx + dy * light%sy + dz * light%sz))
          spec_s = smoothstep_o(0.99992_sp, 0.999985_sp, alignment) * 6.5_sp * light%transmission
          cr_out = cr_out + spec_s * light%sun_r
          cg_out = cg_out + spec_s * light%sun_g
          cb_out = cb_out + spec_s * light%sun_b
        end if
      else
        call eval_ocean_sky(light, dx, dy, dz, .false., cr_out, cg_out, cb_out)
      end if
      return
    end if

    cam_y = 6.2_sp
    select case (sim%sea_state)
    case (OCEAN_SEA_CALM);  amp_s = 0.34_sp
    case (OCEAN_SEA_STORM); amp_s = 1.52_sp
    case default;           amp_s = 0.94_sp
    end select

    ! Fast ray-heightfield march with distance-damped waves -> 100% seamless horizon (zero gaps!).
    hit = .false.
    t_lo = max(1.0_sp, (cam_y - 2.2_sp * amp_s) / max(0.002_sp, -dy))
    t_hi = min(320.0_sp, (cam_y + 2.2_sp * amp_s) / max(0.002_sp, -dy))
    ns = max(12, min(22, nsteps / 2))
    if (t_hi > t_lo + 0.5_sp .and. t_lo < 300.0_sp) then
      dt = (t_hi - t_lo) / real(ns, sp)
      t_mid = t_lo
      do step = 1, ns
        amp_d = amp_s * exp(-max(0.0_sp, t_mid - 140.0_sp) * 0.012_sp)
        px = dx * t_mid; py_r = cam_y + dy * t_mid; pz = dz * t_mid
        call eval_wave_height(px, pz, t_s, sim%seed_ph, amp_d, 5, h_w, dhdx, dhdz, crest_v)
        if (py_r <= h_w) then
          ! 3-step binary refinement for razor-crisp wave crest silhouettes.
          t_hi = t_mid
          t_lo = max(1.0_sp, t_mid - dt)
          do b = 1, 3
            t_mid = 0.5_sp * (t_lo + t_hi)
            amp_d = amp_s * exp(-max(0.0_sp, t_mid - 140.0_sp) * 0.012_sp)
            call eval_wave_height(dx * t_mid, dz * t_mid, t_s, sim%seed_ph, amp_d, 5, h_w, dhdx, dhdz, crest_v)
            if (cam_y + dy * t_mid <= h_w) then
              t_hi = t_mid
            else
              t_lo = t_mid
            end if
          end do
          t_hit = 0.5_sp * (t_lo + t_hi)
          hit = .true.
          exit
        end if
        t_mid = t_mid + dt
      end do
    end if
    if (.not. hit) then
      ! Analytical grazing intersection with distant sea plane y = 0 (seamless all the way to dy = 0!).
      t_hit = min(1800.0_sp, cam_y / max(0.0005_sp, -dy))
    end if

    px = dx * t_hit; pz = dz * t_hit
    amp_d = amp_s * exp(-max(0.0_sp, t_hit - 140.0_sp) * 0.010_sp)
    n_oct = merge(8, 5, t_hit < 120.0_sp)
    call eval_wave_height(px, pz, t_s, sim%seed_ph, amp_d, n_oct, h_w, dhdx, dhdz, crest_v)

    ! Crisp analytical multi-directional capillary wave facets (sparkling liquid glass specular!).
    if (light%coupled) then
      ! Balanced+ path: low-amplitude 6-component dispersive gravity-capillary analytic normals
      ! with distance envelope so distant ripples fade cleanly with zero flicker or tiling.
      cap_s = (0.048_sp + 0.044_sp * amp_s) / (1.0_sp + t_hit * 0.018_sp + (t_hit * 0.008_sp)**2)
      do m = 1, 6
        r_ph = RIP_KX(m) * px + RIP_KZ(m) * pz - RIP_OM(m) * t_s + sim%seed_ph * (0.37_sp * real(m, sp))
        r_c = cap_s * RIP_AM(m) * cos(r_ph)
        dhdx = dhdx + r_c * RIP_UX(m)
        dhdz = dhdz + r_c * RIP_UZ(m)
      end do
    else
      cap_s = (0.042_sp + 0.038_sp * amp_s) / (1.0_sp + t_hit * 0.022_sp)
      ph1 =  1.25_sp * px + 1.85_sp * pz - 3.6_sp * t_s
      ph2 = -1.65_sp * px + 1.45_sp * pz - 4.1_sp * t_s
      ph3 =  2.75_sp * px + 2.30_sp * pz - 5.2_sp * t_s
      ph4 = -2.40_sp * px + 3.10_sp * pz - 5.9_sp * t_s
      dhdx = dhdx + cap_s * (0.42_sp * cos(ph1) - 0.36_sp * cos(ph2) + 0.24_sp * cos(ph3) - 0.18_sp * cos(ph4))
      dhdz = dhdz + cap_s * (0.58_sp * cos(ph1) + 0.34_sp * cos(ph2) + 0.22_sp * cos(ph3) + 0.24_sp * cos(ph4))
    end if

    inv_n = 1.0_sp / max(1.0e-5_sp, sqrt(dhdx * dhdx + 1.0_sp + dhdz * dhdz))
    nx = -dhdx * inv_n; ny = inv_n; nz = -dhdz * inv_n

    ! Reflected sky ray.
    ndotv = max(0.02_sp, -(dx * nx + dy * ny + dz * nz))
    rdx = dx + 2.0_sp * ndotv * nx
    rdy = max(0.012_sp, dy + 2.0_sp * ndotv * ny)
    rdz = dz + 2.0_sp * ndotv * nz
    if (light%coupled) then
      ! Grazing clamps above can move a reflected ray off the unit sphere.
      inv_n = 1.0_sp / sqrt(rdx * rdx + rdy * rdy + rdz * rdz)
      rdx = rdx * inv_n; rdy = rdy * inv_n; rdz = rdz * inv_n
      call light_field_sample(light%lf, rdx, rdy, rdz, refl_r, refl_g, refl_b)
    else
      call eval_ocean_sky(light, rdx, rdy, rdz, .true., refl_r, refl_g, refl_b)
    end if
    sx = light%sx; sy = light%sy; sz = light%sz
    sun_r = light%sun_r * light%transmission
    sun_g = light%sun_g * light%transmission
    sun_b = light%sun_b * light%transmission
    hz_r = light%hz_r; hz_g = light%hz_g; hz_b = light%hz_b

    ! Schlick Fresnel reflection + dazzling glittering solar/lunar specular facets.
    fres = 0.025_sp + 0.945_sp * (1.0_sp - min(1.0_sp, ndotv))**5
    alignment = max(0.0_sp, rdx * sx + rdy * sy + rdz * sz)
    if (light%coupled) alignment = min(1.0_sp, alignment)
    spec_s = (alignment ** 220) * 6.5_sp + (alignment ** 36) * 0.32_sp

    ! Deep rich Prussian-navy Pacific water troughs + backlit emerald-turquoise crest translucency (SSS).
    if (sim%light_id == OCEAN_LIGHT_MOON) then
      deep_r = 0.002_sp; deep_g = 0.010_sp; deep_b = 0.028_sp
    else if (sim%light_id == OCEAN_LIGHT_NOON) then
      deep_r = 0.005_sp; deep_g = 0.044_sp; deep_b = 0.098_sp
    else
      deep_r = 0.004_sp; deep_g = 0.024_sp; deep_b = 0.056_sp
    end if

    sss_w = smoothstep_o(0.08_sp, 0.85_sp, h_w / max(0.32_sp, amp_s)) * &
            max(0.0_sp, (dx * sx + dz * sz) * 0.55_sp + 0.45_sp)**2 * (1.0_sp - fres) * &
            merge(0.24_sp, 0.85_sp, sim%light_id == OCEAN_LIGHT_MOON)
    sss_r = 0.014_sp * sun_r; sss_g = 0.28_sp * sun_g; sss_b = 0.24_sp * sun_b

    cr_out = (1.0_sp - fres) * deep_r + sss_w * sss_r + fres * refl_r * 0.86_sp + spec_s * sun_r
    cg_out = (1.0_sp - fres) * deep_g + sss_w * sss_g + fres * refl_g * 0.88_sp + spec_s * sun_g
    cb_out = (1.0_sp - fres) * deep_b + sss_w * sss_b + fres * refl_b * 0.92_sp + spec_s * sun_b

    ! Delicate organic domain-warped sea-foam lace along steep breaking wave crests (zero blockiness!).
    if (sim%sea_state >= OCEAN_SEA_SWELL .and. t_hit < 260.0_sp) then
      wx_f = px * 0.36_sp + 1.4_sp * noise2_o(px * 0.18_sp - t_s * 0.15_sp, pz * 0.18_sp, 419)
      wz_f = pz * 0.52_sp + 1.4_sp * noise2_o(px * 0.18_sp + 4.3_sp, pz * 0.18_sp + t_s * 0.12_sp, 421)
      foam_n = fbm2_o(wx_f - t_s * 0.22_sp, wz_f, 4, 433)
      ! Web-like lace veins + wind-streaked spume along steep elevated crests.
      foam_web = smoothstep_o(0.46_sp, 0.78_sp, foam_n) * &
                 (0.55_sp + 0.45_sp * (1.0_sp - abs(2.0_sp * fbm2_o(wx_f * 2.4_sp, wz_f * 2.4_sp, 2, 461) - 1.0_sp)))
      foam_w = smoothstep_o(merge(0.76_sp, 1.02_sp, sim%sea_state == OCEAN_SEA_STORM), &
                            merge(1.52_sp, 1.65_sp, sim%sea_state == OCEAN_SEA_STORM), &
                            crest_v + sqrt(dhdx * dhdx + dhdz * dhdz) * 1.10_sp) * &
               foam_web * exp(-t_hit * 0.0068_sp)
      if (foam_w > 0.01_sp) then
        foam_w = min(0.82_sp, foam_w)
        cr_out = cr_out * (1.0_sp - foam_w) + foam_w * (0.42_sp * sun_r + 0.46_sp * light%fill(1))
        cg_out = cg_out * (1.0_sp - foam_w) + foam_w * (0.42_sp * sun_g + 0.46_sp * light%fill(2))
        cb_out = cb_out * (1.0_sp - foam_w) + foam_w * (0.46_sp * sun_b + 0.50_sp * light%fill(3))
      end if
    end if

    ! Seamless marine atmospheric perspective into exact horizon sky radiance.
    fog_w = 1.0_sp - exp(-t_hit * 0.0036_sp)
    if (light%coupled) then
      ! Balanced+ path: transmission-coupled directional marine aerial perspective that
      ! suppresses false near-field solar haze under cloud occlusion and converges
      ! smoothly to the exact directional horizon radiance (sr, sg, sb) toward grazing angles.
      inv_n = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dz * dz))
      if (light%use_ext) then
        call light_field_sample_horizon(light%lf, dx * inv_n, dz * inv_n, sr, sg, sb)
      else
        call eval_ocean_clear_sky(light, dx * inv_n, 0.0_sp, dz * inv_n, .true., sr, sg, sb)
      end if
      haze_m = 0.0_sp
      if (t_hit > 180.0_sp) then
        haze_m = smoothstep_o(180.0_sp, 1200.0_sp, t_hit)
        fog_w = fog_w + (1.0_sp - fog_w) * haze_m
      end if
      dir_w = 0.35_sp * light%transmission * light%transmission
      dir_w = dir_w + (1.0_sp - dir_w) * haze_m
      haze_r = (hz_r * 0.92_sp) * (1.0_sp - dir_w) + sr * dir_w
      haze_g = (hz_g * 0.92_sp) * (1.0_sp - dir_w) + sg * dir_w
      haze_b = (hz_b * 0.94_sp) * (1.0_sp - dir_w) + sb * dir_w
      cr_out = cr_out + fog_w * (haze_r - cr_out)
      cg_out = cg_out + fog_w * (haze_g - cg_out)
      cb_out = cb_out + fog_w * (haze_b - cb_out)
    else
      cr_out = cr_out + fog_w * (hz_r * 0.92_sp - cr_out)
      cg_out = cg_out + fog_w * (hz_g * 0.92_sp - cg_out)
      cb_out = cb_out + fog_w * (hz_b * 0.94_sp - cb_out)
    end if
  end subroutine trace_ocean_ray

  pure subroutine ocean_render_scalar(sim, field, w_px, h_px, max_steps, ext_light)
    type(ocean_sim_t), intent(in) :: sim
    integer, intent(in) :: w_px, h_px
    real(sp), intent(out) :: field(w_px, h_px)
    integer, intent(in), optional :: max_steps
    type(light_field_t), intent(in), optional :: ext_light
    type(ocean_light_t) :: light
    integer :: px, py, nsteps
    real(sp) :: asp, cy, sy, cp, sp_p, fx, fy, fz, rx, ry, rz, ux, uy, uz
    real(sp) :: ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, lum

    if (w_px < 1 .or. h_px < 1) return
    nsteps = 28
    if (present(max_steps)) nsteps = max(16, min(48, max_steps))
    call frame_light(sim, nsteps, light, ext_light)
    asp = real(w_px, sp) / real(max(1, h_px), sp)

    cy = cos(sim%cam_yaw);   sy = sin(sim%cam_yaw)
    cp = cos(sim%cam_pitch); sp_p = sin(sim%cam_pitch)
    fx = cp * sy;  fy = sp_p;  fz = cp * cy
    rx = cy;       ry = 0.0_sp; rz = -sy
    ux = -sp_p * sy; uy = cp;  uz = -sp_p * cy

    do concurrent (py = 1:h_px, px = 1:w_px) local(ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, lum)
      ndx = (2.0_sp * (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp) - 1.0_sp) * 0.50_sp * asp
      ndy = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)) * 0.50_sp
      dx = fx + ndx * rx + ndy * ux
      dy = fy + ndx * ry + ndy * uy
      dz = fz + ndx * rz + ndy * uz
      inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dy * dy + dz * dz))
      call trace_ocean_ray(sim, light, dx * inv_d, dy * inv_d, dz * inv_d, nsteps, cr, cg, cb)
      lum = 0.2126_sp * cr + 0.7152_sp * cg + 0.0722_sp * cb
      field(px, py) = max(0.0_sp, min(1.0_sp, lum / (0.85_sp + lum)))
    end do
  end subroutine ocean_render_scalar

  pure subroutine ocean_render_rgb(sim, disp_prof, rgb, w_px, h_px, max_steps, ext_light)
    type(ocean_sim_t), intent(in) :: sim
    integer, intent(in) :: disp_prof, w_px, h_px
    integer, intent(out) :: rgb(3, w_px, h_px)
    integer, intent(in), optional :: max_steps
    type(light_field_t), intent(in), optional :: ext_light
    type(ocean_light_t) :: light
    integer :: px, py, nsteps
    real(sp) :: asp, cy, sy, cp, sp_p, fx, fy, fz, rx, ry, rz, ux, uy, uz
    real(sp) :: ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, mr, mg, mb, scan_m

    if (w_px < 1 .or. h_px < 1) return
    nsteps = 32
    if (present(max_steps)) nsteps = max(16, min(48, max_steps))
    call frame_light(sim, nsteps, light, ext_light)
    asp = real(w_px, sp) / real(max(1, h_px), sp)

    cy = cos(sim%cam_yaw);   sy = sin(sim%cam_yaw)
    cp = cos(sim%cam_pitch); sp_p = sin(sim%cam_pitch)
    fx = cp * sy;  fy = sp_p;  fz = cp * cy
    rx = cy;       ry = 0.0_sp; rz = -sy
    ux = -sp_p * sy; uy = cp;  uz = -sp_p * cy

    do concurrent (py = 1:h_px, px = 1:w_px) local(ndx, ndy, dx, dy, dz, inv_d, cr, cg, cb, mr, mg, mb, scan_m)
      ndx = (2.0_sp * (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp) - 1.0_sp) * 0.50_sp * asp
      ndy = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)) * 0.50_sp
      dx = fx + ndx * rx + ndy * ux
      dy = fy + ndx * ry + ndy * uy
      dz = fz + ndx * rz + ndy * uz
      inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(dx * dx + dy * dy + dz * dz))
      call trace_ocean_ray(sim, light, dx * inv_d, dy * inv_d, dz * inv_d, nsteps, cr, cg, cb)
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
  end subroutine ocean_render_rgb

end module swirltran_ocean
