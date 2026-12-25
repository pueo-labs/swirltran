!> Global atmospheric weather viewer and spherical Rossby-Haurwitz engine.
!>
!> Terminal-free pure standard Fortran 2018 core module implementing:
!>   - Exact spherical Coriolis parameter f(phi) = 2 * Omega * sin(phi)
!>   - Exact Williamson et al. (1992) Test Case 6 Rossby-Haurwitz (1940)
!>     planetary jet stream on the sphere (analytically non-divergent)
!>   - Hemispheric-signed synoptic cyclones (counter-clockwise in NH,
!>     clockwise in SH), equatorial ITCZ, advected cloud/moisture field,
!>     global temperature, relative vorticity, and spherical wind drifters
!>   - Built-in pure-Fortran world continental landmask and coastline outline
!>   - Optional attachment of external global equirectangular datasets
!>     (ERA5 / WeatherBench 2 / NOAA GFS / Open-Meteo .npy/.csv/SWRLPK01)
!>   - Dual-projection RGB renderer: 3D Orthographic Spinning Earth Globe
!>     (with atmospheric Rayleigh limb glow, solar terminator, coastlines,
!>     and graticule) and 2D Equirectangular World Map.
module swirltran_earth
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_palette, only: palette_lut_t, LUT_SIZE, DISPLAY_OLED, DISPLAY_CRT, &
       DISPLAY_VECTOR, DISPLAY_LCD
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform64
  use swirltran_scene_display, only: scene_is_nodata
  use swirltran_scenario, only: is_safe_file_path, example_path
  use swirltran_hurdat, only: hurdat_storm_t, holland_b_param, holland_profile, &
       haversine_km, hurdat_saffir_simpson
  use swirltran_sphere_swe, only: sphere_swe_t, sphere_swe2_t, SPHERE_PRESET_REAL_ATMO, &
       SPHERE_PRESET_BAROCLINIC, sphere_swe_init, sphere_swe_destroy, sphere_swe_init_preset, &
       sphere_swe_init_from_latlon, sphere_swe_preset_from_name, &
       sphere_swe_preset_name, sphere_swe_step, sphere_swe_export_earth, &
       sphere_swe2_init, sphere_swe2_destroy, sphere_swe2_init_baroclinic, &
       sphere_swe2_init_from_two_levels, sphere_swe2_step, sphere_swe2_export_earth
  implicit none
  private

  public :: EARTH_RADIUS_M, EARTH_OMEGA
  public :: EARTH_PROJ_GLOBE, EARTH_PROJ_MAP
  public :: EARTH_LAYER_WIND, EARTH_LAYER_CLOUDS, EARTH_LAYER_TEMP, &
            EARTH_LAYER_VORT, EARTH_LAYER_DATA
  public :: EARTH_NUM_LAYERS
  public :: EARTH_DIS_NONE, EARTH_DIS_HURRICANE, EARTH_DIS_METEOR, &
            EARTH_DIS_VOLCANO, EARTH_DIS_POLAR, EARTH_DIS_SOLAR, &
            EARTH_DIS_TSUNAMI, EARTH_NUM_DISASTERS, MAX_DISASTERS, MAX_GEO_EVENTS
  public :: earth_sim_t, earth_event_t, earth_probe_t
  public :: earth_coriolis_f, earth_rh_phase_speed, earth_rh_wind, earth_rh_vorticity
  public :: earth_is_land_deg, earth_elevation_m, earth_surface_rgb, &
            earth_layer_name, earth_proj_name
  public :: earth_disaster_name, earth_disaster_from_name
  public :: earth_trigger_disaster, earth_clear_disasters
  public :: earth_init, earth_destroy, earth_step, earth_attach_grid, earth_attach_atmosphere
  public :: earth_attach_atmosphere_series, earth_attach_upper_air, earth_set_atmo_pos
  public :: earth_read_events_nml, earth_attach_events, earth_events_subtitle
  public :: earth_step_barotropic, earth_enable_prognostic, earth_prognostic_subtitle
  public :: earth_attach_hurdat, earth_set_hurdat_pos, earth_hurdat_subtitle
  public :: earth_screen_to_latlon, earth_probe_point, earth_format_probe
  public :: earth_solar_from_utc, earth_parse_utc, earth_set_utc, earth_set_camera
  public :: earth_render_rgb, earth_render_scalar

  real(dp), parameter :: PI_DP          = 3.14159265358979323846_dp
  real(dp), parameter :: DEG2RAD        = PI_DP / 180.0_dp
  real(dp), parameter :: RAD2DEG        = 180.0_dp / PI_DP
  real(dp), parameter :: EARTH_RADIUS_M = 6.37122e6_dp
  real(dp), parameter :: EARTH_OMEGA    = 7.2921159e-5_dp

  ! Precomputed BT.1886-inspired LCD shadow-lift LUT: nint(255*(0.85*(i/255)^0.82 + 0.15*(i/255))).
  integer, parameter :: LCD_LUT(0:255) = [ &
      0,   2,   4,   6,   8,   9,  11,  12,  14,  15,  17,  18,  19,  21,  22,  23, &
     25,  26,  27,  29,  30,  31,  32,  34,  35,  36,  37,  38,  40,  41,  42,  43, &
     44,  45,  47,  48,  49,  50,  51,  52,  53,  55,  56,  57,  58,  59,  60,  61, &
     62,  63,  64,  66,  67,  68,  69,  70,  71,  72,  73,  74,  75,  76,  77,  78, &
     79,  80,  81,  82,  84,  85,  86,  87,  88,  89,  90,  91,  92,  93,  94,  95, &
     96,  97,  98,  99, 100, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, &
    112, 113, 114, 115, 116, 117, 118, 119, 119, 120, 121, 122, 123, 124, 125, 126, &
    127, 128, 129, 130, 131, 132, 133, 134, 135, 136, 137, 138, 139, 140, 140, 141, &
    142, 143, 144, 145, 146, 147, 148, 149, 150, 151, 152, 153, 154, 154, 155, 156, &
    157, 158, 159, 160, 161, 162, 163, 164, 165, 166, 166, 167, 168, 169, 170, 171, &
    172, 173, 174, 175, 176, 176, 177, 178, 179, 180, 181, 182, 183, 184, 185, 185, &
    186, 187, 188, 189, 190, 191, 192, 193, 193, 194, 195, 196, 197, 198, 199, 200, &
    201, 201, 202, 203, 204, 205, 206, 207, 208, 208, 209, 210, 211, 212, 213, 214, &
    215, 215, 216, 217, 218, 219, 220, 221, 222, 222, 223, 224, 225, 226, 227, 228, &
    228, 229, 230, 231, 232, 233, 234, 235, 235, 236, 237, 238, 239, 240, 241, 241, &
    242, 243, 244, 245, 246, 247, 247, 248, 249, 250, 251, 252, 252, 253, 254, 255 ]

  ! Williamson et al. (1992) Test Case 6 Rossby-Haurwitz canonical parameters.
  integer,  parameter :: RH_WAVE_R      = 4
  real(dp), parameter :: RH_OMEGA_Z     = 7.848e-6_dp
  real(dp), parameter :: RH_K           = 7.848e-6_dp

  integer, parameter :: EARTH_PROJ_GLOBE   = 1
  integer, parameter :: EARTH_PROJ_MAP     = 2

  integer, parameter :: EARTH_LAYER_WIND   = 1
  integer, parameter :: EARTH_LAYER_CLOUDS = 2
  integer, parameter :: EARTH_LAYER_TEMP   = 3
  integer, parameter :: EARTH_LAYER_VORT   = 4
  integer, parameter :: EARTH_LAYER_DATA   = 5
  integer, parameter :: EARTH_NUM_LAYERS   = 4

  integer, parameter :: EARTH_DIS_NONE      = 0
  integer, parameter :: EARTH_DIS_HURRICANE = 1
  integer, parameter :: EARTH_DIS_METEOR    = 2
  integer, parameter :: EARTH_DIS_VOLCANO   = 3
  integer, parameter :: EARTH_DIS_POLAR     = 4
  integer, parameter :: EARTH_DIS_SOLAR     = 5
  integer, parameter :: EARTH_DIS_TSUNAMI   = 6
  integer, parameter :: EARTH_NUM_DISASTERS = 6
  integer, parameter :: MAX_DISASTERS       = 6
  integer, parameter :: MAX_GEO_EVENTS      = 32

  integer, parameter :: N_STORMS      = 6
  integer, parameter :: N_DRIFTERS    = 960
  integer, parameter :: DRIFTER_TRAIL = 5

  type :: earth_probe_t
    logical :: valid = .false.
    real(dp) :: lon_deg = 0.0_dp
    real(dp) :: lat_deg = 0.0_dp
    logical :: on_land = .false.
    real(dp) :: elev_m = 0.0_dp
    real(dp) :: u_ms = 0.0_dp
    real(dp) :: v_ms = 0.0_dp
    real(dp) :: speed_ms = 0.0_dp
    real(dp) :: temp_c = 0.0_dp
    real(dp) :: cloud_frac = 0.0_dp
    real(dp) :: vort_s = 0.0_dp
  end type earth_probe_t

  type :: earth_event_t
    character(len=16) :: kind  = 'quake'
    real(dp)          :: lon_deg = 0.0_dp
    real(dp)          :: lat_deg = 0.0_dp
    real(dp)          :: mag     = 5.0_dp
    character(len=48) :: label   = ''
    character(len=24) :: utc     = ''
  end type earth_event_t

  type :: disaster_t
    integer  :: kind      = EARTH_DIS_NONE
    real(dp) :: lon_deg   = 0.0_dp
    real(dp) :: lat_deg   = 0.0_dp
    real(dp) :: age_hours = 0.0_dp
    real(dp) :: strength  = 1.0_dp
  end type disaster_t

  type :: storm_t
    real(dp) :: lon_deg   = 0.0_dp
    real(dp) :: lat_deg   = 0.0_dp
    real(dp) :: rad_deg   = 10.0_dp
    real(dp) :: vmax_ms   = 32.0_dp
    real(dp) :: drift_dps = 0.0_dp   ! deg lon per sim-hour
    real(dp) :: polarity  = 1.0_dp   ! +1 cyclone, -1 anticyclone
  end type storm_t

  type :: earth_sim_t
    integer :: nlon = 0
    integer :: nlat = 0
    integer :: step_count = 0
    real(dp) :: sim_hours = 0.0_dp
    real(dp) :: dt_hours = 0.35_dp
    real(dp) :: cam_lon_deg = -40.0_dp
    real(dp) :: cam_lat_deg = 22.0_dp
    real(dp) :: cam_zoom = 1.0_dp
    real(dp) :: sun_lon_deg = -75.0_dp
    real(dp) :: sun_lat_deg = 23.4_dp
    logical :: use_utc_sun = .false.
    character(len=24) :: utc_label = ''
    logical :: show_lic = .false.
    logical :: has_probe = .false.
    real(dp) :: probe_lon_deg = 0.0_dp
    real(dp) :: probe_lat_deg = 0.0_dp
    logical :: auto_spin = .true.
    logical :: show_drifters = .true.
    logical :: show_grid = .true.
    integer :: proj = EARTH_PROJ_GLOBE
    integer :: layer = EARTH_LAYER_WIND
    logical :: has_ext_data = .false.
    logical :: has_real_atmo = .false.
    logical :: has_upper_air = .false.
    integer :: ua_nx = 0, ua_ny = 0
    real(sp), allocatable :: ua_u250(:, :), ua_v250(:, :), ua_u850(:, :), ua_v850(:, :)
    logical :: use_prog_swe = .false.
    logical :: use_prog_swe2 = .false.
    real(dp) :: prog_dt_s = 7200.0_dp
    character(len=28) :: prog_label = ''
    type(sphere_swe_t) :: prog_swe
    type(sphere_swe2_t) :: prog_swe2
    real(sp) :: atmo_vmax_ms = 56.0_sp
    ! Multi-frame animated global atmosphere series (Wave 36, e.g. 24h Open-Meteo loop).
    integer :: atmo_nt = 0
    real(dp) :: atmo_pos = 1.0_dp
    real(dp) :: atmo_step_rate = 0.25_dp
    character(len=32) :: atmo_cur_utc = ''
    real(sp), allocatable :: atmo_u(:, :, :), atmo_v(:, :, :), atmo_c(:, :, :), atmo_t(:, :, :)
    character(len=32), allocatable :: atmo_times(:)
    ! Geolocated real-world hazard events (USGS quakes / NASA EONET, Wave 36).
    logical :: has_events = .false.
    integer :: n_events = 0
    type(earth_event_t) :: events(MAX_GEO_EVENTS)
    character(len=96) :: events_source = ''
    character(len=32) :: events_utc = ''
    logical :: has_hurdat = .false.
    character(len=16) :: hd_id = ''
    character(len=32) :: hd_name = ''
    integer :: hd_npts = 0
    real(dp) :: hd_pos = 1.0_dp
    real(dp) :: hd_step_rate = 0.50_dp
    real(dp), allocatable :: hd_lon(:), hd_lat(:), hd_vmax_kt(:), hd_pmin(:)
    real(dp), allocatable :: hd_rmw_km(:), hd_r34_km(:)
    integer, allocatable :: hd_ymd(:), hd_hhmm(:)
    real(dp) :: hd_cur_lon = 0.0_dp, hd_cur_lat = 0.0_dp
    real(dp) :: hd_cur_vmax_kt = 0.0_dp, hd_cur_pmin = 1013.0_dp
    real(dp) :: hd_cur_rmw_km = 40.0_dp, hd_cur_r34_km = 200.0_dp
    character(len=8) :: hd_cur_cat = 'TS'
    character(len=20) :: hd_cur_utc = ''
    character(len=128) :: ext_label = ''
    integer :: ext_missing = 0, ext_nx = 0, ext_ny = 0
    logical, allocatable :: ext_covered(:, :)
    real(sp) :: ext_min = 0.0_sp
    real(sp) :: ext_max = 1.0_sp

    ! Global equirectangular grids: i=1..nlon (-180..+180), j=1..nlat (+90..-90, top=North).
    logical, allocatable :: land(:, :)
    logical, allocatable :: coast(:, :)
    real(sp), allocatable :: elev_m(:, :)
    real(sp), allocatable :: dh_e(:, :)
    real(sp), allocatable :: dh_n(:, :)
    integer, allocatable :: surf_rgb(:, :, :)
    real(sp), allocatable :: u_ms(:, :)
    real(sp), allocatable :: v_ms(:, :)
    real(sp), allocatable :: speed_ms(:, :)
    real(sp), allocatable :: clouds(:, :)
    real(sp), allocatable :: clouds_tmp(:, :)
    real(sp), allocatable :: temp_c(:, :)
    real(sp), allocatable :: vort(:, :)
    real(sp), allocatable :: ext_field(:, :)

    type(storm_t) :: storms(N_STORMS)
    type(disaster_t) :: disasters(MAX_DISASTERS)
    integer :: n_disasters = 0
    character(len=96) :: alert_msg = ''
    integer :: alert_frames = 0
    real(dp) :: d_lon(N_DRIFTERS) = 0.0_dp
    real(dp) :: d_lat(N_DRIFTERS) = 0.0_dp
    real(dp) :: d_plon(N_DRIFTERS) = 0.0_dp
    real(dp) :: d_plat(N_DRIFTERS) = 0.0_dp
    real(dp) :: d_tlon(DRIFTER_TRAIL, N_DRIFTERS) = 0.0_dp
    real(dp) :: d_tlat(DRIFTER_TRAIL, N_DRIFTERS) = 0.0_dp
    real(sp) :: d_spd(N_DRIFTERS) = 0.0_sp
    integer :: d_age(N_DRIFTERS) = 0
    integer :: d_max(N_DRIFTERS) = 40
    ! Cached HiDPI screen-space terrain (avoids recomputing elevation on fixed map / paused globe).
    logical :: hc_valid = .false.
    integer :: hc_w = 0, hc_h = 0, hc_proj = 0
    real(dp) :: hc_lon = 0.0_dp, hc_lat = 0.0_dp, hc_zoom = 0.0_dp, hc_pasp = 0.0_dp
    logical, allocatable :: hc_land(:, :)
    real(sp), allocatable :: hc_elev(:, :)
    type(rng_t) :: rng
  end type earth_sim_t

contains

  !> Exact spherical Coriolis parameter f(lat) = 2 * Omega * sin(lat) [s^-1].
  pure real(dp) function earth_coriolis_f(lat_rad) result(f)
    real(dp), intent(in) :: lat_rad
    f = 2.0_dp * EARTH_OMEGA * sin(lat_rad)
  end function earth_coriolis_f

  !> Exact Haurwitz (1940) / Williamson (1992) spherical Rossby wave angular velocity [rad/s].
  pure real(dp) function earth_rh_phase_speed(wave_r, omega_z) result(nu_p)
    integer, intent(in) :: wave_r
    real(dp), intent(in) :: omega_z
    nu_p = (real(wave_r * (3 + wave_r), dp) * omega_z - 2.0_dp * EARTH_OMEGA) / &
           real((1 + wave_r) * (2 + wave_r), dp)
  end function earth_rh_phase_speed

  !> Exact analytical non-divergent Rossby-Haurwitz wind (u, v) [m/s] on the sphere.
  pure subroutine earth_rh_wind(lon_rad, lat_rad, t_sec, u_ms, v_ms)
    real(dp), intent(in) :: lon_rad, lat_rad, t_sec
    real(dp), intent(out) :: u_ms, v_ms
    real(dp) :: cphi, sphi, c_rm1, phase, nu_p

    cphi = cos(lat_rad)
    sphi = sin(lat_rad)
    nu_p = earth_rh_phase_speed(RH_WAVE_R, RH_OMEGA_Z)
    phase = real(RH_WAVE_R, dp) * (lon_rad - nu_p * t_sec)
    c_rm1 = cphi**(RH_WAVE_R - 1)

    u_ms = EARTH_RADIUS_M * RH_OMEGA_Z * cphi + &
           EARTH_RADIUS_M * RH_K * c_rm1 * &
           (real(RH_WAVE_R, dp) * sphi * sphi - cphi * cphi) * cos(phase)
    v_ms = -EARTH_RADIUS_M * RH_K * real(RH_WAVE_R, dp) * c_rm1 * sphi * sin(phase)
  end subroutine earth_rh_wind

  !> Exact analytical relative vorticity zeta = lap_S(psi) [s^-1] of the Rossby-Haurwitz wave.
  pure real(dp) function earth_rh_vorticity(lon_rad, lat_rad, t_sec) result(zeta)
    real(dp), intent(in) :: lon_rad, lat_rad, t_sec
    real(dp) :: cphi, sphi, phase, nu_p

    cphi = cos(lat_rad)
    sphi = sin(lat_rad)
    nu_p = earth_rh_phase_speed(RH_WAVE_R, RH_OMEGA_Z)
    phase = real(RH_WAVE_R, dp) * (lon_rad - nu_p * t_sec)
    zeta = 2.0_dp * RH_OMEGA_Z * sphi - &
           RH_K * sphi * (cphi**RH_WAVE_R) * real(RH_WAVE_R * RH_WAVE_R + 3 * RH_WAVE_R + 2, dp) * &
           cos(phase)
  end function earth_rh_vorticity

  pure function earth_layer_name(layer) result(name)
    integer, intent(in) :: layer
    character(len=16) :: name
    select case (layer)
    case (EARTH_LAYER_WIND)
      name = 'Wind Jets'
    case (EARTH_LAYER_CLOUDS)
      name = 'IR Clouds'
    case (EARTH_LAYER_TEMP)
      name = 'Temp 2m'
    case (EARTH_LAYER_VORT)
      name = 'Vorticity'
    case (EARTH_LAYER_DATA)
      name = 'Dataset'
    case default
      name = 'Wind Jets'
    end select
  end function earth_layer_name

  pure function earth_proj_name(proj) result(name)
    integer, intent(in) :: proj
    character(len=12) :: name
    if (proj == EARTH_PROJ_MAP) then
      name = 'World Map'
    else
      name = '3D Globe'
    end if
  end function earth_proj_name

  pure function earth_disaster_name(kind) result(name)
    integer, intent(in) :: kind
    character(len=24) :: name
    select case (kind)
    case (EARTH_DIS_HURRICANE)
      name = 'Cat-5 Hypercane'
    case (EARTH_DIS_METEOR)
      name = 'Asteroid Impact'
    case (EARTH_DIS_VOLCANO)
      name = 'Supervolcano Eruption'
    case (EARTH_DIS_POLAR)
      name = 'Polar Vortex Collapse'
    case (EARTH_DIS_SOLAR)
      name = 'Carrington Solar Storm'
    case (EARTH_DIS_TSUNAMI)
      name = 'Mega-Tsunami Ring'
    case default
      name = 'Calm Climate'
    end select
  end function earth_disaster_name

  pure integer function earth_disaster_from_name(raw) result(kind)
    character(len=*), intent(in) :: raw
    character(len=24) :: low
    integer :: i, ic
    low = ''
    do i = 1, min(len_trim(raw), len(low))
      ic = iachar(raw(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else
        low(i:i) = raw(i:i)
      end if
    end do
    select case (trim(low))
    case ('hurricane', 'hypercane', 'cyclone', 'cat5', '1')
      kind = EARTH_DIS_HURRICANE
    case ('meteor', 'asteroid', 'bolide', 'impact', '2')
      kind = EARTH_DIS_METEOR
    case ('volcano', 'supervolcano', 'eruption', 'caldera', '3')
      kind = EARTH_DIS_VOLCANO
    case ('polar', 'polar-vortex', 'vortex', 'freeze', '4')
      kind = EARTH_DIS_POLAR
    case ('solar', 'aurora', 'carrington', 'cme', 'solar-storm', '5')
      kind = EARTH_DIS_SOLAR
    case ('tsunami', 'mega-tsunami', 'quake', '6')
      kind = EARTH_DIS_TSUNAMI
    case default
      kind = EARTH_DIS_NONE
    end select
  end function earth_disaster_from_name

  !> Trigger a SimCity-style planetary disaster at (lon_deg, lat_deg).
  subroutine earth_trigger_disaster(sim, kind, lon_deg, lat_deg)
    type(earth_sim_t), intent(inout) :: sim
    integer, intent(in) :: kind
    real(dp), intent(in) :: lon_deg, lat_deg
    integer :: slot, k
    real(dp) :: dlon, dlat

    if (kind < 1 .or. kind > EARTH_NUM_DISASTERS) return
    dlon = wrap_lon(lon_deg)
    dlat = max(-80.0_dp, min(80.0_dp, lat_deg))
    ! Avoid exact equator for Hypercane so hemispheric Coriolis spin is well-defined.
    if (kind == EARTH_DIS_HURRICANE .and. abs(dlat) < 12.0_dp) then
      dlat = merge(18.0_dp, -18.0_dp, dlat >= 0.0_dp)
    end if

    if (sim%n_disasters < MAX_DISASTERS) then
      sim%n_disasters = sim%n_disasters + 1
      slot = sim%n_disasters
    else
      do k = 1, MAX_DISASTERS - 1
        sim%disasters(k) = sim%disasters(k + 1)
      end do
      slot = MAX_DISASTERS
    end if

    sim%disasters(slot) = disaster_t(kind=kind, lon_deg=dlon, lat_deg=dlat, &
                                     age_hours=0.0_dp, strength=1.0_dp)
    write(sim%alert_msg, '(a,a,a,f5.1,a,f6.1,a)') 'DISASTER ALERT: ', &
         trim(earth_disaster_name(kind)), ' (lat=', dlat, ' lon=', dlon, ')'
    sim%alert_frames = 140
    call earth_recompute_atmosphere(sim, init_clouds=.false.)
  end subroutine earth_trigger_disaster

  !> Clear all active planetary disasters and restore calm baseline climate.
  subroutine earth_clear_disasters(sim)
    type(earth_sim_t), intent(inout) :: sim
    integer :: k
    do k = 1, MAX_DISASTERS
      sim%disasters(k) = disaster_t()
    end do
    sim%n_disasters = 0
    sim%alert_msg = 'DISASTERS CLEARED: baseline Rossby-Haurwitz climate restored'
    sim%alert_frames = 90
    call earth_recompute_atmosphere(sim, init_clouds=.false.)
  end subroutine earth_clear_disasters

  !> Built-in pure-Fortran world continental landmask (lon in [-180,180], lat in [-90,90])
  !> with smooth 3D spherical fractal coastline detail (zero dateline seam).
  pure logical function earth_is_land_deg(lon_in, lat_in) result(is_land)
    real(dp), intent(in) :: lon_in, lat_in
    real(dp) :: lon, lat, ex, ey, ez, clat, w_lon, w_lat, amp

    is_land = .false.
    lat = lat_in
    if (lat < -90.0_dp .or. lat > 90.0_dp) return
    lon = modulo(lon_in + 180.0_dp, 360.0_dp) - 180.0_dp

    ! Organic 3D spherical domain warp so continental coastlines look natural, never polygonal.
    clat = cos(lat * DEG2RAD)
    ex = clat * cos(lon * DEG2RAD)
    ey = clat * sin(lon * DEG2RAD)
    ez = sin(lat * DEG2RAD)
    amp = 0.92_dp * (1.0_dp - smoothstep_dp(74.0_dp, 90.0_dp, abs(lat)))
    ! Keep narrow island chains crisp (UK, Japan, NZ, Cuba, Madagascar, Iceland).
    if ((lon >= -12.0_dp .and. lon <= 4.0_dp .and. lat >= 49.0_dp .and. lat <= 60.0_dp) .or. &
        (lon >= 127.0_dp .and. lon <= 148.0_dp .and. lat >= 30.0_dp .and. lat <= 46.5_dp) .or. &
        (lon >= 165.0_dp .and. lon <= 180.0_dp .and. lat >= -48.0_dp .and. lat <= -33.0_dp) .or. &
        (lon >= -86.0_dp .and. lon <= -68.0_dp .and. lat >= 17.0_dp .and. lat <= 24.5_dp) .or. &
        (lon >= 42.0_dp .and. lon <= 52.0_dp .and. lat >= -27.0_dp .and. lat <= -11.0_dp)) then
      amp = 0.30_dp
    end if
    w_lon = amp * (2.0_dp * fbm3_dp(ex * 7.5_dp + 3.1_dp, ey * 7.5_dp - 1.7_dp, ez * 7.5_dp + 0.9_dp, 3) - 1.0_dp)
    w_lat = amp * (2.0_dp * fbm3_dp(ex * 7.5_dp - 2.3_dp, ey * 7.5_dp + 4.2_dp, ez * 7.5_dp - 1.4_dp, 3) - 1.0_dp)
    is_land = raw_land_deg(wrap_lon(lon + w_lon), max(-89.9_dp, min(89.9_dp, lat + w_lat)))
  end function earth_is_land_deg

  !> Higher-fidelity world continental & island landmask before fractal coastal detail.
  pure logical function raw_land_deg(lon_in, lat_in) result(is_land)
    real(dp), intent(in) :: lon_in, lat_in
    real(dp) :: lon, lat

    is_land = .false.
    lat = lat_in
    if (lat < -90.0_dp .or. lat > 90.0_dp) return
    lon = modulo(lon_in + 180.0_dp, 360.0_dp) - 180.0_dp

    ! Antarctica (smooth sculpted polar continent + Antarctic Peninsula, no stepped blocks).
    if (lat <= -63.0_dp) then
      block
        real(dp) :: ant_edge
        ant_edge = -70.5_dp + 3.8_dp * cos((lon - 85.0_dp) * DEG2RAD) - &
                   4.2_dp * safe_exp_dp(-((wrap_lon(lon + 170.0_dp)) / 22.0_dp)**2) - &
                   3.5_dp * safe_exp_dp(-((wrap_lon(lon + 42.0_dp)) / 18.0_dp)**2) + &
                   7.2_dp * safe_exp_dp(-((wrap_lon(lon + 61.0_dp)) / 6.0_dp)**2)
        if (lat <= ant_edge) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! North America (Alaska, Hudson Bay, East Coast, Florida, Gulf Coast, Texas, Yucatan, Central America, Pacific).
    if (lon >= -168.0_dp .and. lon <= -52.0_dp .and. lat >= 7.0_dp .and. lat <= 73.0_dp) then
      block
        real(dp), parameter :: na_x(52) = [ &
             -166.0_dp, -158.0_dp, -141.0_dp, -124.0_dp, -102.0_dp,  -95.0_dp, &
              -94.0_dp,  -87.0_dp,  -79.0_dp,  -78.0_dp,  -66.0_dp,  -55.0_dp, &
              -59.0_dp,  -65.0_dp,  -69.5_dp,  -70.2_dp,  -73.8_dp,  -75.5_dp, &
              -78.5_dp,  -81.1_dp,  -80.2_dp,  -80.4_dp,  -81.2_dp,  -82.6_dp, &
              -82.8_dp,  -84.5_dp,  -87.5_dp,  -89.1_dp,  -90.8_dp,  -94.2_dp, &
              -96.8_dp,  -97.2_dp,  -97.6_dp,  -96.2_dp,  -93.0_dp,  -90.6_dp, &
              -89.8_dp,  -87.0_dp,  -87.6_dp,  -88.3_dp,  -83.6_dp,  -77.6_dp, &
              -85.0_dp,  -93.0_dp, -100.5_dp, -105.5_dp, -110.5_dp, -114.2_dp, &
             -117.2_dp, -124.4_dp, -134.0_dp, -151.0_dp ]
        real(dp), parameter :: na_y(52) = [ &
               60.0_dp,   71.0_dp,   69.5_dp,   70.0_dp,   68.5_dp,   63.5_dp, &
               58.5_dp,   55.0_dp,   52.5_dp,   62.0_dp,   60.0_dp,   52.0_dp, &
               45.5_dp,   44.5_dp,   43.0_dp,   41.6_dp,   40.6_dp,   35.5_dp, &
               33.6_dp,   31.0_dp,   27.4_dp,   25.2_dp,   25.3_dp,   27.7_dp, &
               29.4_dp,   29.9_dp,   30.3_dp,   29.1_dp,   29.2_dp,   29.6_dp, &
               28.2_dp,   26.0_dp,   22.0_dp,   19.2_dp,   18.3_dp,   19.6_dp, &
               21.3_dp,   21.5_dp,   19.0_dp,   16.0_dp,   14.8_dp,    8.2_dp, &
               10.6_dp,   15.0_dp,   16.8_dp,   20.4_dp,   26.8_dp,   31.2_dp, &
               32.6_dp,   48.3_dp,   57.5_dp,   60.5_dp ]
        if (pip_lonlat(lon, lat, na_x, na_y)) then
          is_land = .true.
          return
        end if
      end block
      ! Baja California peninsula.
      if (lon >= -117.0_dp .and. lon <= -109.2_dp .and. lat >= 22.8_dp .and. lat <= 32.5_dp) then
        if (abs((lon + 112.8_dp) + 0.62_dp * (lat - 27.6_dp)) < 1.35_dp) then
          is_land = .true.; return
        end if
      end if
      ! Baffin & Canadian Arctic Archipelago.
      if (lon >= -116.0_dp .and. lon <= -62.0_dp .and. lat >= 63.0_dp .and. lat <= 79.0_dp) then
        block
          real(dp), parameter :: bf_x(7) = [-83.0_dp, -73.0_dp, -62.5_dp, -65.5_dp, -72.0_dp, -79.0_dp, -85.0_dp]
          real(dp), parameter :: bf_y(7) = [ 73.5_dp,  73.0_dp,  66.5_dp,  62.8_dp,  64.5_dp,  68.0_dp,  71.5_dp]
          if (pip_lonlat(lon, lat, bf_x, bf_y)) then
            is_land = .true.; return
          end if
        end block
      end if
    end if

    ! Greenland.
    if (lon >= -74.0_dp .and. lon <= -11.0_dp .and. lat >= 59.0_dp .and. lat <= 84.0_dp) then
      block
        real(dp), parameter :: gl_x(11) = [ &
             -52.0_dp, -62.0_dp, -70.0_dp, -54.0_dp, -30.0_dp, -13.0_dp, &
             -19.0_dp, -24.0_dp, -36.0_dp, -44.0_dp, -50.0_dp ]
        real(dp), parameter :: gl_y(11) = [ &
              64.0_dp,  72.0_dp,  77.0_dp,  82.5_dp,  83.2_dp,  78.5_dp, &
              73.0_dp,  68.5_dp,  65.5_dp,  59.8_dp,  61.5_dp ]
        if (pip_lonlat(lon, lat, gl_x, gl_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! South America.
    if (lon >= -82.5_dp .and. lon <= -34.0_dp .and. lat >= -56.0_dp .and. lat <= 13.0_dp) then
      block
        real(dp), parameter :: sa_x(20) = [ &
             -78.0_dp, -75.0_dp, -71.0_dp, -62.0_dp, -51.0_dp, -45.0_dp, -34.6_dp, -36.5_dp, &
             -39.0_dp, -41.2_dp, -48.0_dp, -53.5_dp, -58.0_dp, -65.0_dp, -67.5_dp, -73.5_dp, &
             -74.0_dp, -71.5_dp, -81.3_dp, -80.2_dp ]
        real(dp), parameter :: sa_y(20) = [ &
               8.8_dp,  11.0_dp,  12.2_dp,  10.2_dp,   1.8_dp,  -2.2_dp,  -6.2_dp, -10.5_dp, &
             -15.5_dp, -22.5_dp, -26.5_dp, -33.5_dp, -38.5_dp, -46.0_dp, -55.0_dp, -52.5_dp, &
             -40.5_dp, -18.2_dp,  -4.8_dp,   2.2_dp ]
        if (pip_lonlat(lon, lat, sa_x, sa_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! Europe (Iberia, France, Low Countries, Scandinavia w/ Baltic indentation, Italy boot, Greece/Balkans).
    if (lon >= -10.0_dp .and. lon <= 45.0_dp .and. lat >= 35.0_dp .and. lat <= 72.0_dp) then
      block
        real(dp), parameter :: eu_x(27) = [ &
              -9.4_dp,  -9.0_dp,  -1.8_dp,  -4.5_dp,   2.5_dp,   8.5_dp,  10.5_dp,  19.0_dp, &
              21.0_dp,  13.5_dp,   5.2_dp,  11.5_dp,  28.0_dp,  44.0_dp,  44.0_dp,  38.5_dp, &
              29.0_dp,  26.0_dp,  23.5_dp,  20.0_dp,  16.5_dp,  18.0_dp,  15.5_dp,  12.0_dp, &
               9.0_dp,   3.5_dp,  -5.6_dp ]
        real(dp), parameter :: eu_y(27) = [ &
              37.0_dp,  43.4_dp,  43.4_dp,  48.2_dp,  50.8_dp,  54.2_dp,  57.5_dp,  54.8_dp, &
              60.0_dp,  55.5_dp,  60.0_dp,  68.5_dp,  71.2_dp,  67.0_dp,  46.0_dp,  45.2_dp, &
              41.2_dp,  40.8_dp,  36.8_dp,  39.8_dp,  43.5_dp,  40.2_dp,  38.2_dp,  44.0_dp, &
              44.4_dp,  42.4_dp,  36.0_dp ]
        if (pip_lonlat(lon, lat, eu_x, eu_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! Great Britain, Ireland, and Iceland.
    if (lon >= -10.8_dp .and. lon <= 2.2_dp .and. lat >= 49.8_dp .and. lat <= 59.0_dp) then
      block
        real(dp), parameter :: gb_x(8) = [-5.8_dp, -5.2_dp, -2.0_dp, 1.9_dp, 1.5_dp, -1.2_dp, -4.8_dp, -5.8_dp]
        real(dp), parameter :: gb_y(8) = [50.1_dp, 58.6_dp, 57.7_dp, 52.6_dp, 50.9_dp, 50.5_dp, 51.6_dp, 50.1_dp]
        real(dp), parameter :: ir_x(6) = [-10.3_dp, -8.2_dp, -5.8_dp, -6.2_dp, -9.8_dp, -10.3_dp]
        real(dp), parameter :: ir_y(6) = [ 52.0_dp, 55.2_dp, 54.6_dp, 52.1_dp, 51.5_dp,  52.0_dp]
        if (pip_lonlat(lon, lat, gb_x, gb_y) .or. pip_lonlat(lon, lat, ir_x, ir_y)) then
          is_land = .true.
          return
        end if
      end block
    end if
    if (lon >= -24.8_dp .and. lon <= -13.2_dp .and. lat >= 63.2_dp .and. lat <= 66.7_dp) then
      block
        real(dp), parameter :: ic_x(6) = [-24.0_dp, -21.5_dp, -15.0_dp, -13.5_dp, -18.5_dp, -23.0_dp]
        real(dp), parameter :: ic_y(6) = [ 64.2_dp,  66.3_dp,  66.3_dp,  64.8_dp,  63.4_dp,  63.9_dp]
        if (pip_lonlat(lon, lat, ic_x, ic_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! Africa (clean Red Sea separation from Arabia, Horn of Africa, Gulf of Guinea, Cape).
    if (lon >= -18.0_dp .and. lon <= 52.0_dp .and. lat >= -35.5_dp .and. lat <= 37.5_dp) then
      block
        real(dp), parameter :: af_x(25) = [ &
              -6.0_dp,   3.0_dp,  10.5_dp,  11.5_dp,  19.5_dp,  25.0_dp,  32.6_dp,  34.5_dp, &
              37.5_dp,  42.8_dp,  51.4_dp,  45.0_dp,  40.5_dp,  40.0_dp,  35.5_dp,  32.5_dp, &
              28.0_dp,  19.5_dp,  15.0_dp,  12.0_dp,   9.2_dp,   2.5_dp,  -8.0_dp, -17.4_dp, -12.5_dp ]
        real(dp), parameter :: af_y(25) = [ &
              35.8_dp,  36.8_dp,  37.2_dp,  33.2_dp,  30.6_dp,  32.0_dp,  31.4_dp,  27.5_dp, &
              21.0_dp,  12.5_dp,  11.8_dp,   3.0_dp,  -3.0_dp, -15.0_dp, -24.0_dp, -27.5_dp, &
             -33.2_dp, -34.8_dp, -26.5_dp, -16.0_dp,  -1.0_dp,   6.2_dp,   4.8_dp,  14.8_dp,  27.5_dp ]
        if (pip_lonlat(lon, lat, af_x, af_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! Madagascar.
    if (lon >= 43.0_dp .and. lon <= 50.5_dp .and. lat >= -25.8_dp .and. lat <= -12.0_dp) then
      if (abs((lon - 46.8_dp) - 0.25_dp * (lat + 19.0_dp)) < 2.4_dp) then
        is_land = .true.
        return
      end if
    end if

    ! Asia (Arabia w/ Red Sea & Persian Gulf, Anatolia, India, Indochina/Malay, China, Korea, Siberia, Kamchatka).
    if (lon >= 26.0_dp .and. lon <= 179.5_dp .and. lat >= 1.0_dp .and. lat <= 78.0_dp) then
      block
        real(dp), parameter :: as_x(36) = [ &
              44.0_dp,  60.0_dp,  75.0_dp, 105.0_dp, 138.0_dp, 178.0_dp, 166.0_dp, 161.5_dp, &
             156.5_dp, 141.0_dp, 135.5_dp, 129.0_dp, 127.0_dp, 124.5_dp, 120.5_dp, 122.0_dp, &
             114.5_dp, 109.2_dp, 105.0_dp, 103.5_dp, 100.0_dp,  98.2_dp,  90.5_dp,  80.5_dp, &
              77.2_dp,  72.5_dp,  67.0_dp,  57.0_dp,  50.0_dp,  56.5_dp,  59.5_dp,  44.5_dp, &
              35.0_dp,  35.5_dp,  26.8_dp,  40.0_dp ]
        real(dp), parameter :: as_y(36) = [ &
              67.0_dp,  70.0_dp,  73.5_dp,  77.5_dp,  72.5_dp,  66.0_dp,  60.0_dp,  55.0_dp, &
              51.0_dp,  54.0_dp,  44.0_dp,  35.2_dp,  34.8_dp,  39.5_dp,  39.0_dp,  31.2_dp, &
              22.2_dp,  12.0_dp,   9.0_dp,   1.5_dp,  12.8_dp,  16.2_dp,  22.2_dp,  13.2_dp, &
               8.1_dp,  20.5_dp,  24.8_dp,  25.5_dp,  29.5_dp,  25.8_dp,  22.2_dp,  12.8_dp, &
              28.2_dp,  36.8_dp,  39.5_dp,  46.0_dp ]
        if (pip_lonlat(lon, lat, as_x, as_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! Sri Lanka + Taiwan (organic teardrop ellipses, zero rectangles).
    if (((lon - 80.7_dp) / 1.1_dp)**2 + ((lat - 7.8_dp) / 1.9_dp)**2 <= 1.0_dp) then
      is_land = .true.; return
    end if
    if (((lon - 121.0_dp) / 1.0_dp)**2 + ((lat - 23.6_dp) / 1.8_dp)**2 <= 1.0_dp) then
      is_land = .true.; return
    end if

    ! Japan archipelago.
    if (lon >= 129.0_dp .and. lon <= 146.0_dp .and. lat >= 31.0_dp .and. lat <= 45.5_dp) then
      if (abs((lon - 138.6_dp) - 0.72_dp * (lat - 36.2_dp)) < 2.6_dp) then
        is_land = .true.
        return
      end if
    end if

    ! Maritime Continent: Sumatra, Java, Borneo, Sulawesi, Papua New Guinea, Philippines (curved polygons).
    if (lon >= 95.0_dp .and. lon <= 106.0_dp .and. lat >= -6.0_dp .and. lat <= 5.5_dp) then
      if (abs((lon - 101.0_dp) + 0.85_dp * lat) < 2.1_dp) then
        is_land = .true.; return
      end if
    end if
    if (lon >= 105.5_dp .and. lon <= 115.0_dp .and. lat >= -9.0_dp .and. lat <= -5.8_dp) then
      if (abs((lat + 7.2_dp) + 0.16_dp * (lon - 110.0_dp)) < 1.15_dp) then
        is_land = .true.; return
      end if
    end if
    if (lon >= 108.5_dp .and. lon <= 119.2_dp .and. lat >= -4.0_dp .and. lat <= 7.2_dp) then
      block
        real(dp), parameter :: bo_x(8) = [109.2_dp, 111.5_dp, 116.8_dp, 118.8_dp, 117.5_dp, 116.0_dp, 111.8_dp, 109.5_dp]
        real(dp), parameter :: bo_y(8) = [  1.8_dp,   3.5_dp,   6.8_dp,   5.2_dp,   1.0_dp,  -3.2_dp,  -3.5_dp,  -1.2_dp]
        if (pip_lonlat(lon, lat, bo_x, bo_y)) then
          is_land = .true.; return
        end if
      end block
    end if
    if (lon >= 118.5_dp .and. lon <= 125.0_dp .and. lat >= -5.5_dp .and. lat <= 1.8_dp) then
      if (((lon - 120.8_dp) / 1.6_dp)**2 + ((lat + 1.8_dp) / 3.2_dp)**2 <= 1.0_dp) then
        is_land = .true.; return
      end if
    end if
    if (lon >= 131.0_dp .and. lon <= 150.5_dp .and. lat >= -10.5_dp .and. lat <= -0.8_dp) then
      if (abs((lat + 5.0_dp) + 0.30_dp * (lon - 140.0_dp)) < 2.8_dp) then
        is_land = .true.; return
      end if
    end if
    if (lon >= 119.5_dp .and. lon <= 126.5_dp .and. lat >= 6.0_dp .and. lat <= 18.5_dp) then
      if (((lon - 122.2_dp) / 1.9_dp)**2 + ((lat - 13.0_dp) / 5.4_dp)**2 <= 1.0_dp) then
        is_land = .true.; return
      end if
    end if

    ! Australia + Tasmania.
    if (lon >= 112.0_dp .and. lon <= 154.5_dp .and. lat >= -43.8_dp .and. lat <= -10.5_dp) then
      block
        real(dp), parameter :: au_x(16) = [ &
             114.0_dp, 122.0_dp, 130.5_dp, 136.0_dp, 137.0_dp, 141.0_dp, 142.8_dp, 146.5_dp, &
             153.8_dp, 152.2_dp, 150.2_dp, 141.0_dp, 135.5_dp, 128.0_dp, 115.0_dp, 113.0_dp ]
        real(dp), parameter :: au_y(16) = [ &
             -22.0_dp, -17.0_dp, -12.0_dp, -12.2_dp, -15.8_dp, -16.5_dp, -11.0_dp, -18.5_dp, &
             -27.5_dp, -34.2_dp, -37.8_dp, -38.4_dp, -33.5_dp, -31.8_dp, -34.4_dp, -26.0_dp ]
        if (pip_lonlat(lon, lat, au_x, au_y)) then
          is_land = .true.
          return
        end if
      end block
      if (((lon - 146.6_dp) / 1.8_dp)**2 + ((lat + 42.1_dp) / 1.4_dp)**2 <= 1.0_dp) then
        is_land = .true.; return
      end if
    end if

    ! New Zealand.
    if (lon >= 166.5_dp .and. lon <= 178.5_dp .and. lat >= -47.0_dp .and. lat <= -34.5_dp) then
      if (abs((lon - 172.5_dp) - 0.72_dp * (lat + 41.0_dp)) < 1.8_dp) then
        is_land = .true.
        return
      end if
    end if

    ! Cuba, Hispaniola, Jamaica, Puerto Rico, and Bahamas.
    if (lon >= -85.2_dp .and. lon <= -74.0_dp .and. lat >= 19.6_dp .and. lat <= 23.4_dp) then
      block
        real(dp), parameter :: cu_x(6) = [-84.9_dp, -81.0_dp, -76.5_dp, -74.2_dp, -77.8_dp, -83.2_dp]
        real(dp), parameter :: cu_y(6) = [ 21.8_dp,  23.2_dp,  21.4_dp,  20.1_dp,  19.9_dp,  21.4_dp]
        if (pip_lonlat(lon, lat, cu_x, cu_y)) then
          is_land = .true.
          return
        end if
      end block
    end if
    if (((lon + 77.3_dp) / 1.15_dp)**2 + ((lat - 18.15_dp) / 0.45_dp)**2 <= 1.0_dp) then
      is_land = .true.; return
    end if
    if (((lon + 66.4_dp) / 0.85_dp)**2 + ((lat - 18.2_dp) / 0.35_dp)**2 <= 1.0_dp) then
      is_land = .true.; return
    end if
    if (((lon + 77.9_dp) / 0.65_dp)**2 + ((lat - 24.4_dp) / 0.90_dp)**2 <= 1.0_dp) then
      is_land = .true.; return
    end if
    if (((lon + 71.4_dp) / 2.6_dp)**2 + ((lat - 18.9_dp) / 1.1_dp)**2 <= 1.0_dp) then
      is_land = .true.; return
    end if
  end function raw_land_deg

  !> Global elevation model [meters]: >0 on land (major mountain belts + plateaus + hills),
  !> <0 in ocean (continental shelves & deep basins). 100% pure deterministic Fortran 2018.
  pure real(dp) function earth_elevation_m(lon_in, lat_in, is_land_opt, shelf_in) result(elev)
    real(dp), intent(in) :: lon_in, lat_in
    logical, intent(in), optional :: is_land_opt
    real(dp), intent(in), optional :: shelf_in
    real(dp) :: lon, lat, ex, ey, ez, clat, f_base, f_ridge, m, shelf
    logical :: is_land

    lon = wrap_lon(lon_in)
    lat = max(-90.0_dp, min(90.0_dp, lat_in))
    if (present(is_land_opt)) then
      is_land = is_land_opt
    else
      is_land = earth_is_land_deg(lon, lat)
    end if

    clat = cos(lat * DEG2RAD)
    ex = clat * cos(lon * DEG2RAD)
    ey = clat * sin(lon * DEG2RAD)
    ez = sin(lat * DEG2RAD)
    f_base  = fbm3_dp(ex * 5.2_dp + 1.1_dp, ey * 5.2_dp - 2.4_dp, ez * 5.2_dp + 0.7_dp, 3)

    if (.not. is_land) then
      ! Smooth 8-direction + 2-ring coastal shelf distance (or precomputed grid shelf_in).
      if (present(shelf_in)) then
        shelf = shelf_in
      else
        shelf = 0.0_dp
        block
          real(dp), parameter :: dx1(8) = [1.4_dp, -1.4_dp, 0.0_dp, 0.0_dp, 1.0_dp, -1.0_dp, 1.0_dp, -1.0_dp]
          real(dp), parameter :: dy1(8) = [0.0_dp,  0.0_dp, 1.4_dp, -1.4_dp, 1.0_dp, 1.0_dp, -1.0_dp, -1.0_dp]
          real(dp), parameter :: dx2(8) = [3.8_dp, -3.8_dp, 0.0_dp, 0.0_dp, 2.7_dp, -2.7_dp, 2.7_dp, -2.7_dp]
          real(dp), parameter :: dy2(8) = [0.0_dp,  0.0_dp, 3.6_dp, -3.6_dp, 2.5_dp, 2.5_dp, -2.5_dp, -2.5_dp]
          integer :: k_s, h1, h2
          h1 = 0; h2 = 0
          do k_s = 1, 8
            if (raw_land_deg(wrap_lon(lon + dx1(k_s)), max(-89.5_dp, min(89.5_dp, lat + dy1(k_s))))) h1 = h1 + 1
            if (raw_land_deg(wrap_lon(lon + dx2(k_s)), max(-89.5_dp, min(89.5_dp, lat + dy2(k_s))))) h2 = h2 + 1
          end do
          shelf = min(1.0_dp, 0.14_dp * real(h1, dp) + 0.06_dp * real(h2, dp))
        end block
      end if
      ! Shallow tropical/epicontinental seas: Caribbean, Sunda/SE Asia, North Sea, Med, Persian Gulf.
      shelf = max(shelf, 0.52_dp * safe_exp_dp(-(((lon + 78.0_dp) / 11.0_dp)**2 + ((lat - 21.0_dp) / 6.0_dp)**2)))
      shelf = max(shelf, 0.56_dp * safe_exp_dp(-(((lon - 109.0_dp) / 14.0_dp)**2 + ((lat - 1.0_dp) / 9.0_dp)**2)))
      shelf = max(shelf, 0.44_dp * safe_exp_dp(-(((lon - 3.0_dp) / 6.0_dp)**2 + ((lat - 56.0_dp) / 4.5_dp)**2)))
      shelf = max(shelf, 0.36_dp * safe_exp_dp(-(((lon - 16.0_dp) / 16.0_dp)**2 + ((lat - 35.5_dp) / 4.5_dp)**2)))
      shelf = max(shelf, 0.58_dp * safe_exp_dp(-(((lon - 51.0_dp) / 5.0_dp)**2 + ((lat - 26.5_dp) / 3.5_dp)**2)))
      shelf = max(shelf, 0.48_dp * safe_exp_dp(-(((lon - 148.0_dp) / 6.0_dp)**2 + ((lat + 18.0_dp) / 6.0_dp)**2)))
      f_ridge = ridged3_dp(ex * 12.5_dp + 1.7_dp, ey * 12.5_dp - 2.3_dp, ez * 12.5_dp + 0.5_dp, 2)
      elev = -4600.0_dp * (1.0_dp - 0.86_dp * shelf) + 900.0_dp * (f_base - 0.5_dp)
      ! Mid-ocean spreading ridges (Mid-Atlantic, East Pacific Rise, Indian Ocean ridges).
      m = 0.0_dp
      if (lon >= -52.0_dp .and. lon <= 5.0_dp) then
        m = max(m, ridge_m(lon, lat, -22.0_dp,  64.0_dp, -30.0_dp,  38.0_dp, 3.6_dp, 1550.0_dp))
        m = max(m, ridge_m(lon, lat, -30.0_dp,  38.0_dp, -42.0_dp,  12.0_dp, 3.8_dp, 1500.0_dp))
        m = max(m, ridge_m(lon, lat, -42.0_dp,  12.0_dp, -14.0_dp,  -8.0_dp, 3.6_dp, 1450.0_dp))
        m = max(m, ridge_m(lon, lat, -14.0_dp,  -8.0_dp, -12.0_dp, -52.0_dp, 3.8_dp, 1500.0_dp))
      end if
      if (lon >= -155.0_dp .and. lon <= -85.0_dp .and. lat <= 24.0_dp) then
        m = max(m, ridge_m(lon, lat, -108.0_dp,  18.0_dp, -112.0_dp, -24.0_dp, 4.2_dp, 1350.0_dp))
        m = max(m, ridge_m(lon, lat, -112.0_dp, -24.0_dp, -145.0_dp, -56.0_dp, 4.5_dp, 1300.0_dp))
      end if
      if (lon >= 20.0_dp .and. lon <= 145.0_dp .and. lat <= 12.0_dp) then
        m = max(m, ridge_m(lon, lat,  58.0_dp,  10.0_dp,  68.0_dp, -25.0_dp, 4.0_dp, 1250.0_dp))
        m = max(m, ridge_m(lon, lat,  68.0_dp, -25.0_dp, 138.0_dp, -50.0_dp, 4.2_dp, 1200.0_dp))
      end if
      elev = elev + m * (0.52_dp + 0.65_dp * f_ridge) * (1.0_dp - shelf)
      ! Deep abyssal subduction trenches (Mariana, Tonga-Kermadec, Peru-Chile, Aleutian).
      m = 0.0_dp
      if (lon >= 134.0_dp .and. lon <= 156.0_dp .and. lat >= 6.0_dp .and. lat <= 38.0_dp) then
        m = max(m, ridge_m(lon, lat, 143.0_dp, 11.5_dp, 146.5_dp, 24.5_dp, 2.2_dp, 3200.0_dp))
        m = max(m, ridge_m(lon, lat, 143.0_dp, 26.0_dp, 144.5_dp, 37.0_dp, 2.2_dp, 2600.0_dp))
      end if
      if (abs(wrap_lon(lon + 175.0_dp)) < 12.0_dp .and. lat >= -38.0_dp .and. lat <= -12.0_dp) then
        m = max(m, ridge_m(wrap_lon(lon + 180.0_dp), lat, 5.5_dp, -16.0_dp, 2.5_dp, -35.0_dp, 2.2_dp, 3000.0_dp))
      end if
      if (lon >= -84.0_dp .and. lon <= -66.0_dp .and. lat >= -42.0_dp .and. lat <= -2.0_dp) then
        m = max(m, ridge_m(lon, lat, -81.0_dp, -6.0_dp, -72.0_dp, -36.0_dp, 2.0_dp, 2500.0_dp))
      end if
      if (lon >= -179.0_dp .and. lon <= -130.0_dp .and. lat >= 44.0_dp .and. lat <= 58.0_dp) then
        m = max(m, ridge_m(lon, lat, -174.0_dp, 51.0_dp, -148.0_dp, 55.0_dp, 2.4_dp, 2400.0_dp))
      end if
      elev = elev - m * (1.0_dp - shelf)
      elev = min(-25.0_dp, elev)
      return
    end if

    f_ridge = ridged3_dp(ex * 11.0_dp - 0.8_dp, ey * 11.0_dp + 1.9_dp, ez * 11.0_dp + 3.2_dp, 3)

    ! Base continental interior topography (plains, basins, shields).
    m = 120.0_dp + 480.0_dp * f_base + 220.0_dp * f_ridge

    ! North America: Alaska Range, Canadian/US Rockies, Sierra/Cascades, Sierra Madre, Appalachians.
    if (lon < -50.0_dp .and. lat > 5.0_dp) then
      m = max(m, ridge_m(lon, lat, -154.0_dp, 62.5_dp, -138.0_dp, 60.5_dp, 3.6_dp, 4200.0_dp) * (0.55_dp + 0.60_dp * f_ridge))
      m = max(m, ridge_m(lon, lat, -130.0_dp, 58.0_dp, -114.0_dp, 49.0_dp, 4.2_dp, 3800.0_dp) * (0.55_dp + 0.60_dp * f_ridge))
      m = max(m, ridge_m(lon, lat, -114.0_dp, 49.0_dp, -106.0_dp, 35.0_dp, 5.4_dp, 4300.0_dp) * (0.58_dp + 0.58_dp * f_ridge))
      m = max(m, ridge_m(lon, lat, -122.0_dp, 48.0_dp, -118.0_dp, 36.0_dp, 2.4_dp, 3600.0_dp) * (0.55_dp + 0.60_dp * f_ridge))
      m = max(m, ridge_m(lon, lat, -108.0_dp, 31.0_dp,  -97.0_dp, 18.0_dp, 3.5_dp, 3500.0_dp) * (0.55_dp + 0.55_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  -84.0_dp, 34.5_dp,  -71.0_dp, 44.5_dp, 2.8_dp, 1850.0_dp) * (0.60_dp + 0.50_dp * f_ridge))
    end if

    ! South America: Andes Cordillera (Colombia -> Altiplano -> Patagonia) + Brazilian Highlands.
    if (lon >= -84.0_dp .and. lon <= -34.0_dp .and. lat <= 14.0_dp) then
      m = max(m, ridge_m(lon, lat, -76.0_dp,   7.5_dp, -77.5_dp,  -5.0_dp, 3.0_dp, 5100.0_dp) * (0.58_dp + 0.58_dp * f_ridge))
      m = max(m, ridge_m(lon, lat, -77.5_dp,  -5.0_dp, -68.5_dp, -21.0_dp, 4.0_dp, 6400.0_dp) * (0.62_dp + 0.55_dp * f_ridge))
      m = max(m, ridge_m(lon, lat, -68.5_dp, -21.0_dp, -72.0_dp, -52.0_dp, 3.2_dp, 5400.0_dp) * (0.58_dp + 0.58_dp * f_ridge))
      m = max(m, ridge_m(lon, lat, -48.0_dp, -12.0_dp, -43.0_dp, -22.0_dp, 4.5_dp, 1650.0_dp) * (0.60_dp + 0.45_dp * f_base))
    end if

    ! Europe: Alps, Pyrenees, Carpathians, Scandinavian Mts, Caucasus.
    if (lon >= -12.0_dp .and. lon <= 54.0_dp .and. lat >= 34.0_dp .and. lat <= 72.0_dp) then
      m = max(m, ridge_m(lon, lat,   5.5_dp, 45.2_dp,  15.5_dp, 47.0_dp, 2.6_dp, 4200.0_dp) * (0.55_dp + 0.62_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  -2.5_dp, 43.0_dp,   3.0_dp, 42.4_dp, 1.8_dp, 3000.0_dp) * (0.55_dp + 0.55_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  18.5_dp, 49.0_dp,  25.5_dp, 45.5_dp, 2.4_dp, 2400.0_dp) * (0.55_dp + 0.55_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,   7.0_dp, 60.5_dp,  18.0_dp, 68.5_dp, 3.0_dp, 2300.0_dp) * (0.55_dp + 0.55_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  39.0_dp, 43.5_dp,  48.0_dp, 41.0_dp, 2.4_dp, 4800.0_dp) * (0.55_dp + 0.62_dp * f_ridge))
    end if

    ! Africa: Atlas Mountains, Ethiopian Highlands, East African Rift, Drakensberg.
    if (lon >= -18.0_dp .and. lon <= 52.0_dp .and. lat >= -36.0_dp .and. lat <= 38.0_dp) then
      m = max(m, ridge_m(lon, lat,  -8.0_dp, 31.0_dp,   8.0_dp, 35.5_dp, 2.5_dp, 3500.0_dp) * (0.55_dp + 0.55_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  36.0_dp, 14.0_dp,  40.5_dp,  6.0_dp, 4.2_dp, 3900.0_dp) * (0.62_dp + 0.52_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  35.5_dp,  3.0_dp,  34.0_dp,-12.0_dp, 3.5_dp, 3200.0_dp) * (0.55_dp + 0.55_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  29.5_dp,-25.0_dp,  27.0_dp,-32.0_dp, 2.8_dp, 2800.0_dp) * (0.55_dp + 0.50_dp * f_ridge))
    end if

    ! Asia: Himalayas, Tibetan Plateau, Karakoram, Tian Shan, Zagros, Iranian Plateau, Urals, Altai.
    if (lon >= 26.0_dp .and. lon <= 165.0_dp .and. lat >= 10.0_dp .and. lat <= 75.0_dp) then
      ! Broad Tibetan Plateau + organically jagged Himalayan/Karakoram/Tian Shan chains.
      m = max(m, 4400.0_dp * safe_exp_dp(-(((lon - 88.0_dp) / 14.0_dp)**2 + ((lat - 33.5_dp) / 6.2_dp)**2)) * &
                 (0.60_dp + 0.55_dp * f_base) * (0.72_dp + 0.42_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  74.0_dp, 35.5_dp,  82.0_dp, 29.8_dp, 3.8_dp, 7800.0_dp) * (0.52_dp + 0.62_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  82.0_dp, 29.8_dp,  95.5_dp, 27.8_dp, 4.0_dp, 8400.0_dp) * (0.55_dp + 0.62_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  70.0_dp, 38.5_dp,  89.0_dp, 43.0_dp, 4.0_dp, 5400.0_dp) * (0.35_dp + 0.82_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  85.0_dp, 49.0_dp, 102.0_dp, 45.0_dp, 4.4_dp, 3700.0_dp) * (0.35_dp + 0.78_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  45.0_dp, 36.5_dp,  57.0_dp, 28.0_dp, 4.4_dp, 3600.0_dp) * (0.38_dp + 0.76_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  30.0_dp, 38.5_dp,  44.0_dp, 39.5_dp, 4.0_dp, 2800.0_dp) * (0.38_dp + 0.72_dp * f_ridge))
      m = max(m, ridge_m(lon, lat,  59.5_dp, 52.0_dp,  61.5_dp, 67.5_dp, 3.0_dp, 1750.0_dp) * (0.40_dp + 0.68_dp * f_ridge))
    end if

    ! Oceania & Polar Ice Domes: Great Dividing Range, NZ Southern Alps, Greenland & Antarctic Domes.
    if (lon >= 140.0_dp .and. lat < -12.0_dp) then
      m = max(m, ridge_m(lon, lat, 146.0_dp, -18.0_dp, 148.5_dp, -37.0_dp, 2.8_dp, 2000.0_dp) * (0.55_dp + 0.50_dp * f_ridge))
      m = max(m, ridge_m(lon, lat, 168.0_dp, -45.5_dp, 173.5_dp, -41.5_dp, 1.8_dp, 3400.0_dp) * (0.55_dp + 0.60_dp * f_ridge))
    end if
    if (lon >= -68.0_dp .and. lon <= -14.0_dp .and. lat >= 60.0_dp) then
      m = max(m, 2900.0_dp * safe_exp_dp(-(((lon + 41.0_dp) / 14.0_dp)**2 + ((lat - 72.5_dp) / 8.5_dp)**2)))
    end if
    if (lat <= -65.0_dp) then
      m = max(m, 3400.0_dp * smoothstep_dp(66.0_dp, 79.0_dp, -lat) * (0.85_dp + 0.25_dp * f_base))
    end if

    elev = max(10.0_dp, m)
  end function earth_elevation_m

  !> Natural-color Blue Marble surface albedo RGB (0..255) for (lon, lat):
  !> lush forest greens, savanna olive, desert ochre/brown, mountain granite & snow caps,
  !> polar ice sheets, and deep-to-shallow sapphire/turquoise ocean.
  pure subroutine earth_surface_rgb(lon_in, lat_in, is_land, elev_m, surf_rgb)
    real(dp), intent(in) :: lon_in, lat_in, elev_m
    logical, intent(in) :: is_land
    integer, intent(out) :: surf_rgb(3)
    real(dp) :: lon, lat, alat, ex, ey, ez, clat, n1, n2
    real(dp) :: arid, lush, boreal, tundra, ice_f, mtn_f, rock_f, snow_f, snowline_m
    real(dp) :: r, g, b, tr, tg, tb, shelf_t, deep_t, sea_ice

    lon = wrap_lon(lon_in)
    lat = max(-90.0_dp, min(90.0_dp, lat_in))
    alat = abs(lat)
    clat = cos(lat * DEG2RAD)
    ex = clat * cos(lon * DEG2RAD)
    ey = clat * sin(lon * DEG2RAD)
    ez = sin(lat * DEG2RAD)
    n1 = fbm3_dp(ex * 6.0_dp + 2.7_dp, ey * 6.0_dp - 1.3_dp, ez * 6.0_dp + 4.1_dp, 3)
    n2 = fbm3_dp(ex * 14.0_dp - 3.5_dp, ey * 14.0_dp + 2.1_dp, ez * 14.0_dp - 0.8_dp, 2)

    if (.not. is_land) then
      ! Rich Blue Marble ocean: abyssal trenches -> deep sapphire basins -> mid-ocean ridges -> turquoise shelves.
      shelf_t = smoothstep_dp(-2200.0_dp, -140.0_dp, elev_m)
      deep_t  = smoothstep_dp(-5600.0_dp, -2000.0_dp, elev_m)
      r = 10.0_dp + 12.0_dp * deep_t + 20.0_dp * shelf_t + 5.0_dp * (n1 - 0.5_dp)
      g = 40.0_dp + 32.0_dp * deep_t + 48.0_dp * shelf_t + 9.0_dp * (n1 - 0.5_dp)
      b = 98.0_dp + 48.0_dp * deep_t + 32.0_dp * shelf_t + 14.0_dp * (n1 - 0.5_dp)
      ! Subtle sea-ice pack edge near extreme poles.
      sea_ice = smoothstep_dp(76.0_dp, 85.0_dp, alat + 3.0_dp * (n1 - 0.5_dp))
      r = r * (1.0_dp - 0.72_dp * sea_ice) + 196.0_dp * (0.72_dp * sea_ice)
      g = g * (1.0_dp - 0.72_dp * sea_ice) + 216.0_dp * (0.72_dp * sea_ice)
      b = b * (1.0_dp - 0.72_dp * sea_ice) + 234.0_dp * (0.72_dp * sea_ice)
      surf_rgb = [max(0, min(255, nint(r))), max(0, min(255, nint(g))), max(0, min(255, nint(b)))]
      return
    end if

    ! Major global desert & semi-arid basins (golden sand, warm brown ochre, terracotta).
    arid = 0.0_dp
    ! Sahara & Sahel.
    arid = max(arid, 1.05_dp * safe_exp_dp(-(((lon - 10.0_dp) / 26.0_dp)**2 + ((lat - 23.0_dp) / 8.5_dp)**2)))
    ! Arabian, Syrian, and Iranian deserts.
    arid = max(arid, 1.02_dp * safe_exp_dp(-(((lon - 47.0_dp) / 14.0_dp)**2 + ((lat - 23.5_dp) / 9.5_dp)**2)))
    ! Central Asia, Taklamakan, and Gobi deserts.
    arid = max(arid, 0.92_dp * safe_exp_dp(-(((lon - 84.0_dp) / 24.0_dp)**2 + ((lat - 41.5_dp) / 6.5_dp)**2)))
    ! Australian Outback.
    arid = max(arid, 0.96_dp * safe_exp_dp(-(((lon - 131.0_dp) / 15.0_dp)**2 + ((lat + 24.5_dp) / 7.0_dp)**2)))
    ! US Southwest / Sonora / Great Basin.
    arid = max(arid, 0.86_dp * safe_exp_dp(-(((lon + 111.0_dp) / 9.5_dp)**2 + ((lat - 33.5_dp) / 7.5_dp)**2)))
    ! Atacama & Patagonian steppe.
    arid = max(arid, 0.80_dp * safe_exp_dp(-(((lon + 69.0_dp) / 4.8_dp)**2 + ((lat + 32.0_dp) / 13.0_dp)**2)))
    ! Kalahari / Namib & Horn of Africa.
    arid = max(arid, 0.82_dp * safe_exp_dp(-(((lon - 19.5_dp) / 7.0_dp)**2 + ((lat + 24.0_dp) / 6.5_dp)**2)))
    arid = max(arid, 0.74_dp * safe_exp_dp(-(((lon - 45.5_dp) / 6.5_dp)**2 + ((lat - 7.5_dp) / 5.5_dp)**2)))
    arid = max(0.0_dp, min(1.0_dp, arid + 0.24_dp * (n1 - 0.5_dp) + 0.10_dp * (n2 - 0.5_dp)))

    ! Lush tropical & temperate vegetation belts (Amazon, Congo, SE Asia, East US, Europe, East Asia).
    lush = 0.0_dp
    lush = max(lush, 0.98_dp * safe_exp_dp(-(((lon + 60.0_dp) / 16.0_dp)**2 + ((lat + 4.0_dp) / 11.5_dp)**2)))
    lush = max(lush, 0.94_dp * safe_exp_dp(-(((lon - 20.0_dp) / 14.0_dp)**2 + ((lat - 0.5_dp) / 8.0_dp)**2)))
    lush = max(lush, 0.95_dp * safe_exp_dp(-(((lon - 114.0_dp) / 24.0_dp)**2 + ((lat - 3.0_dp) / 14.0_dp)**2)))
    lush = max(lush, 0.78_dp * safe_exp_dp(-(((lon + 85.0_dp) / 16.0_dp)**2 + ((lat - 38.0_dp) / 11.0_dp)**2)))
    lush = max(lush, 0.76_dp * safe_exp_dp(-(((lon - 12.0_dp) / 20.0_dp)**2 + ((lat - 49.0_dp) / 8.5_dp)**2)))
    lush = max(lush, 0.74_dp * safe_exp_dp(-(((lon - 116.0_dp) / 18.0_dp)**2 + ((lat - 31.0_dp) / 11.0_dp)**2)))
    lush = max(0.0_dp, min(1.0_dp, lush * (1.0_dp - 0.85_dp * arid)))

    ! Base temperate green / meadow + tropical jungle emerald blend.
    r = 68.0_dp - 36.0_dp * lush + 26.0_dp * (n1 - 0.5_dp) + 12.0_dp * (n2 - 0.5_dp)
    g = 122.0_dp - 22.0_dp * lush + 22.0_dp * (n1 - 0.5_dp) + 14.0_dp * (n2 - 0.5_dp)
    b = 56.0_dp - 16.0_dp * lush + 10.0_dp * (n1 - 0.5_dp)

    ! Boreal pine forest (52..66 deg) & Arctic tundra (>65 deg).
    boreal = smoothstep_dp(49.0_dp, 59.0_dp, alat) * (1.0_dp - smoothstep_dp(63.0_dp, 71.0_dp, alat)) * &
             (1.0_dp - 0.7_dp * arid)
    tundra = smoothstep_dp(62.0_dp, 71.0_dp, alat)
    r = r * (1.0_dp - 0.65_dp * boreal) + 42.0_dp * (0.65_dp * boreal)
    g = g * (1.0_dp - 0.65_dp * boreal) + 84.0_dp * (0.65_dp * boreal)
    b = b * (1.0_dp - 0.65_dp * boreal) + 52.0_dp * (0.65_dp * boreal)
    r = r * (1.0_dp - 0.60_dp * tundra) + 114.0_dp * (0.60_dp * tundra)
    g = g * (1.0_dp - 0.60_dp * tundra) + 116.0_dp * (0.60_dp * tundra)
    b = b * (1.0_dp - 0.60_dp * tundra) + 88.0_dp * (0.60_dp * tundra)

    ! Blend into savanna ochre -> warm desert sand / red-brown Outback earth.
    if (arid > 0.02_dp) then
      ! Australia & US SW lean warmer terracotta-brown; Sahara/Arabia golden sand.
      if ((lon > 110.0_dp .and. lat < -10.0_dp) .or. (lon < -95.0_dp .and. lat > 20.0_dp)) then
        tr = 178.0_dp + 24.0_dp * (n2 - 0.5_dp)
        tg = 118.0_dp + 20.0_dp * (n2 - 0.5_dp)
        tb = 74.0_dp  + 14.0_dp * (n2 - 0.5_dp)
      else
        tr = 196.0_dp + 24.0_dp * (n2 - 0.5_dp)
        tg = 164.0_dp + 20.0_dp * (n2 - 0.5_dp)
        tb = 114.0_dp + 16.0_dp * (n2 - 0.5_dp)
      end if
      r = r * (1.0_dp - arid) + tr * arid
      g = g * (1.0_dp - arid) + tg * arid
      b = b * (1.0_dp - arid) + tb * arid
    end if

    ! Mountain elevation bands: organic brown foothills -> rocky sierra -> jagged snow-capped crests!
    mtn_f  = smoothstep_dp(750.0_dp, 2100.0_dp, elev_m)
    rock_f = smoothstep_dp(2100.0_dp, 4200.0_dp, elev_m)
    snowline_m = max(2100.0_dp, 5450.0_dp - 42.0_dp * alat + 750.0_dp * (n1 - 0.5_dp) - 550.0_dp * n2)
    snow_f = smoothstep_dp(snowline_m - 350.0_dp, snowline_m + 650.0_dp, elev_m)

    ! Foothills warm mountain brown / sienna.
    r = r * (1.0_dp - 0.72_dp * mtn_f) + (128.0_dp + 24.0_dp * (n2 - 0.5_dp)) * (0.72_dp * mtn_f)
    g = g * (1.0_dp - 0.72_dp * mtn_f) + (102.0_dp + 18.0_dp * (n2 - 0.5_dp)) * (0.72_dp * mtn_f)
    b = b * (1.0_dp - 0.72_dp * mtn_f) + (72.0_dp  + 14.0_dp * (n2 - 0.5_dp)) * (0.72_dp * mtn_f)
    ! High alpine granite brown-gray & Tibetan plateau warm ochre-stone.
    r = r * (1.0_dp - 0.68_dp * rock_f) + (152.0_dp + 22.0_dp * (n2 - 0.5_dp)) * (0.68_dp * rock_f)
    g = g * (1.0_dp - 0.68_dp * rock_f) + (134.0_dp + 18.0_dp * (n2 - 0.5_dp)) * (0.68_dp * rock_f)
    b = b * (1.0_dp - 0.68_dp * rock_f) + (112.0_dp + 16.0_dp * (n2 - 0.5_dp)) * (0.68_dp * rock_f)

    ! Polar ice sheets (Antarctica, full Greenland ice dome, extreme Arctic) + alpine snow crests.
    ice_f = smoothstep_dp(63.5_dp, 68.5_dp, -lat)
    if (lon >= -72.0_dp .and. lon <= -11.0_dp .and. lat >= 60.0_dp) then
      ice_f = max(ice_f, 0.92_dp * smoothstep_dp(60.5_dp, 64.5_dp, lat) * (0.78_dp + 0.22_dp * n1))
    end if
    ice_f = max(ice_f, smoothstep_dp(74.0_dp, 81.0_dp, alat))
    snow_f = max(snow_f, ice_f)

    r = r * (1.0_dp - snow_f) + 232.0_dp * snow_f
    g = g * (1.0_dp - snow_f) + 239.0_dp * snow_f
    b = b * (1.0_dp - snow_f) + 248.0_dp * snow_f

    surf_rgb = [max(0, min(255, nint(r))), max(0, min(255, nint(g))), max(0, min(255, nint(b)))]
  end subroutine earth_surface_rgb

  !> Underflow-safe Gaussian exponential (returns 0 without raising IEEE_UNDERFLOW).
  pure real(dp) function safe_exp_dp(x) result(y)
    real(dp), intent(in) :: x
    if (x <= -700.0_dp) then
      y = 0.0_dp
    else
      y = exp(max(-700.0_dp, x))
    end if
  end function safe_exp_dp

  !> Smooth distance ridge elevation [m] along a great-circle-like lon/lat segment.
  pure real(dp) function ridge_m(lon, lat, x1, y1, x2, y2, w_deg, peak_m) result(h)
    real(dp), intent(in) :: lon, lat, x1, y1, x2, y2, w_deg, peak_m
    real(dp) :: dx, dy, px, py, c_lat, denom, t, d2

    c_lat = max(0.25_dp, cos(0.5_dp * (y1 + y2) * DEG2RAD))
    dx = (x2 - x1) * c_lat
    dy = y2 - y1
    px = (lon - x1) * c_lat
    py = lat - y1
    denom = max(1.0e-9_dp, dx * dx + dy * dy)
    t = max(0.0_dp, min(1.0_dp, (px * dx + py * dy) / denom))
    d2 = (px - t * dx)**2 + (py - t * dy)**2
    h = peak_m * safe_exp_dp(-d2 / max(0.1_dp, w_deg * w_deg))
  end function ridge_m

  !> Deterministic 3D spherical fractal Brownian motion in [0, 1] (zero seam, zero pole pinch).
  pure real(dp) function fbm3_dp(x, y, z, octaves) result(val)
    real(dp), intent(in) :: x, y, z
    integer, intent(in) :: octaves
    real(dp) :: amp, freq, norm
    integer :: k

    val = 0.0_dp
    amp = 0.5_dp
    freq = 1.0_dp
    norm = 0.0_dp
    do k = 1, octaves
      val = val + amp * vnoise3_dp(x * freq, y * freq, z * freq)
      norm = norm + amp
      amp = amp * 0.5_dp
      freq = freq * 2.03_dp
    end do
    val = val / max(1.0e-9_dp, norm)
  end function fbm3_dp

  !> Deterministic 3D ridged multifractal in [0, 1] for sharp alpine mountain spines.
  pure real(dp) function ridged3_dp(x, y, z, octaves) result(val)
    real(dp), intent(in) :: x, y, z
    integer, intent(in) :: octaves
    real(dp) :: amp, freq, norm, r
    integer :: k

    val = 0.0_dp
    amp = 0.55_dp
    freq = 1.0_dp
    norm = 0.0_dp
    do k = 1, octaves
      r = 1.0_dp - abs(2.0_dp * vnoise3_dp(x * freq, y * freq, z * freq) - 1.0_dp)
      val = val + amp * r * r
      norm = norm + amp
      amp = amp * 0.48_dp
      freq = freq * 2.07_dp
    end do
    val = val / max(1.0e-9_dp, norm)
  end function ridged3_dp

  !> Smooth trilinear 3D value noise in [0, 1] using pure integer hashing.
  pure real(dp) function vnoise3_dp(x, y, z) result(v)
    real(dp), intent(in) :: x, y, z
    integer :: ix, iy, iz
    real(dp) :: fx, fy, fz, ux, uy, uz
    real(dp) :: c000, c100, c010, c110, c001, c101, c011, c111
    real(dp) :: x00, x10, x01, x11, y0, y1

    ix = floor(x); iy = floor(y); iz = floor(z)
    fx = x - real(ix, dp); fy = y - real(iy, dp); fz = z - real(iz, dp)
    ux = fx * fx * (3.0_dp - 2.0_dp * fx)
    uy = fy * fy * (3.0_dp - 2.0_dp * fy)
    uz = fz * fz * (3.0_dp - 2.0_dp * fz)

    c000 = hash3_dp(ix,     iy,     iz)
    c100 = hash3_dp(ix + 1, iy,     iz)
    c010 = hash3_dp(ix,     iy + 1, iz)
    c110 = hash3_dp(ix + 1, iy + 1, iz)
    c001 = hash3_dp(ix,     iy,     iz + 1)
    c101 = hash3_dp(ix + 1, iy,     iz + 1)
    c011 = hash3_dp(ix,     iy + 1, iz + 1)
    c111 = hash3_dp(ix + 1, iy + 1, iz + 1)

    x00 = c000 + (c100 - c000) * ux
    x10 = c010 + (c110 - c010) * ux
    x01 = c001 + (c101 - c001) * ux
    x11 = c011 + (c111 - c011) * ux
    y0  = x00 + (x10 - x00) * uy
    y1  = x01 + (x11 - x01) * uy
    v   = y0 + (y1 - y0) * uz
  end function vnoise3_dp

  pure real(dp) function hash3_dp(ix, iy, iz) result(h)
    integer, intent(in) :: ix, iy, iz
    integer(i64) :: k

    ! Overflow-safe under -ftrapv: mask inputs to 20 bits before linear mixing.
    k = iand(int(ix, i64) + 1048576_i64, 1048575_i64) * 1597334677_i64 + &
        iand(int(iy, i64) + 1048576_i64, 1048575_i64) * 3812015801_i64 + &
        iand(int(iz, i64) + 1048576_i64, 1048575_i64) * 2798796415_i64
    k = ieor(iand(k, 2147483647_i64), ishft(iand(k, 2147483647_i64), -13))
    k = iand(k, 268435455_i64) * 2654435761_i64
    k = ieor(k, ishft(k, -16))
    h = real(iand(k, 65535_i64), dp) / 65535.0_dp
  end function hash3_dp

  !> Initialize global weather viewer and precompute world land/coast masks.
  subroutine earth_init(sim, nlon, nlat, seed, st)
    type(earth_sim_t), intent(out) :: sim
    integer, intent(in) :: nlon, nlat
    integer(i64), intent(in) :: seed
    type(status_t), intent(out) :: st
    integer :: i, j, im, ip, jm, jp, k, h1, h2
    integer :: di1, dj1, di1d, dj1d, di2, dj2, di2d, dj2d
    integer :: i_p1, i_m1, j_p1, j_m1, i_p1d, i_m1d, j_p1d, j_m1d
    integer :: i_p2, i_m2, j_p2, j_m2, i_p2d, i_m2d, j_p2d, j_m2d
    real(dp) :: lon_d, lat_d, u1, u2, shelf_v

    st = status_ok()
    if (nlon < 32 .or. nlat < 16 .or. nlon > 4096 .or. nlat > 2048) then
      st = status_fail(STAT_INVALID_ARG, 'earth_init: nlon in 32..4096, nlat in 16..2048')
      return
    end if

    sim%nlon = nlon
    sim%nlat = nlat
    sim%step_count = 0
    sim%sim_hours = 0.0_dp
    sim%dt_hours = 0.35_dp
    sim%cam_lon_deg = -44.0_dp
    sim%cam_lat_deg = 20.0_dp
    sim%sun_lon_deg = -58.0_dp
    sim%sun_lat_deg = 23.4_dp
    sim%use_utc_sun = .false.
    sim%utc_label = ''
    sim%show_lic = .false.
    sim%hc_valid = .false.
    sim%auto_spin = .true.
    sim%show_drifters = .true.
    sim%show_grid = .true.
    sim%proj = EARTH_PROJ_GLOBE
    sim%layer = EARTH_LAYER_WIND
    sim%has_ext_data = .false.
    sim%ext_label = ''
    sim%n_disasters = 0
    sim%alert_msg = ''
    sim%alert_frames = 0
    do k = 1, MAX_DISASTERS
      sim%disasters(k) = disaster_t()
    end do

    allocate(sim%land(nlon, nlat), sim%coast(nlon, nlat))
    allocate(sim%elev_m(nlon, nlat), sim%dh_e(nlon, nlat), sim%dh_n(nlon, nlat))
    allocate(sim%surf_rgb(3, nlon, nlat))
    allocate(sim%u_ms(nlon, nlat), sim%v_ms(nlon, nlat), sim%speed_ms(nlon, nlat))
    allocate(sim%clouds(nlon, nlat), sim%clouds_tmp(nlon, nlat))
    allocate(sim%temp_c(nlon, nlat), sim%vort(nlon, nlat))

    ! Build world continental landmask first, then fast grid-cached coastal shelf, elevation & biomes.
    do concurrent (j = 1:nlat, i = 1:nlon) local(lat_d, lon_d)
      lat_d = 90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(nlat, dp)
      lon_d = -180.0_dp + (real(i, dp) - 0.5_dp) * 360.0_dp / real(nlon, dp)
      sim%land(i, j) = earth_is_land_deg(lon_d, lat_d)
    end do

    di1  = max(1, nint(1.4_dp * real(nlon, dp) / 360.0_dp))
    dj1  = max(1, nint(1.4_dp * real(nlat, dp) / 180.0_dp))
    di1d = max(1, nint(1.0_dp * real(nlon, dp) / 360.0_dp))
    dj1d = max(1, nint(1.0_dp * real(nlat, dp) / 180.0_dp))
    di2  = max(2, nint(3.8_dp * real(nlon, dp) / 360.0_dp))
    dj2  = max(2, nint(3.6_dp * real(nlat, dp) / 180.0_dp))
    di2d = max(2, nint(2.7_dp * real(nlon, dp) / 360.0_dp))
    dj2d = max(2, nint(2.5_dp * real(nlat, dp) / 180.0_dp))

    do concurrent (j = 1:nlat, i = 1:nlon) &
         local(lat_d, lon_d, u1, shelf_v, h1, h2, &
               i_p1, i_m1, j_p1, j_m1, i_p1d, i_m1d, j_p1d, j_m1d, &
               i_p2, i_m2, j_p2, j_m2, i_p2d, i_m2d, j_p2d, j_m2d)
      lat_d = 90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(nlat, dp)
      lon_d = -180.0_dp + (real(i, dp) - 0.5_dp) * 360.0_dp / real(nlon, dp)
      if (sim%land(i, j)) then
        u1 = earth_elevation_m(lon_d, lat_d, .true.)
      else
        i_p1  = modulo(i + di1  - 1, nlon) + 1; i_m1  = modulo(i - di1  - 1, nlon) + 1
        j_p1  = min(nlat, j + dj1);             j_m1  = max(1, j - dj1)
        i_p1d = modulo(i + di1d - 1, nlon) + 1; i_m1d = modulo(i - di1d - 1, nlon) + 1
        j_p1d = min(nlat, j + dj1d);            j_m1d = max(1, j - dj1d)
        i_p2  = modulo(i + di2  - 1, nlon) + 1; i_m2  = modulo(i - di2  - 1, nlon) + 1
        j_p2  = min(nlat, j + dj2);             j_m2  = max(1, j - dj2)
        i_p2d = modulo(i + di2d - 1, nlon) + 1; i_m2d = modulo(i - di2d - 1, nlon) + 1
        j_p2d = min(nlat, j + dj2d);            j_m2d = max(1, j - dj2d)
        h1 = merge(1, 0, sim%land(i_p1, j))    + merge(1, 0, sim%land(i_m1, j)) + &
             merge(1, 0, sim%land(i, j_p1))    + merge(1, 0, sim%land(i, j_m1)) + &
             merge(1, 0, sim%land(i_p1d, j_p1d)) + merge(1, 0, sim%land(i_m1d, j_p1d)) + &
             merge(1, 0, sim%land(i_p1d, j_m1d)) + merge(1, 0, sim%land(i_m1d, j_m1d))
        h2 = merge(1, 0, sim%land(i_p2, j))    + merge(1, 0, sim%land(i_m2, j)) + &
             merge(1, 0, sim%land(i, j_p2))    + merge(1, 0, sim%land(i, j_m2)) + &
             merge(1, 0, sim%land(i_p2d, j_p2d)) + merge(1, 0, sim%land(i_m2d, j_p2d)) + &
             merge(1, 0, sim%land(i_p2d, j_m2d)) + merge(1, 0, sim%land(i_m2d, j_m2d))
        shelf_v = min(1.0_dp, 0.14_dp * real(h1, dp) + 0.06_dp * real(h2, dp))
        u1 = earth_elevation_m(lon_d, lat_d, .false., shelf_in=shelf_v)
      end if
      sim%elev_m(i, j) = real(u1, sp)
      call earth_surface_rgb(lon_d, lat_d, sim%land(i, j), u1, sim%surf_rgb(:, i, j))
    end do

    sim%coast = .false.
    sim%dh_e = 0.0_sp
    sim%dh_n = 0.0_sp
    do concurrent (j = 1:nlat, i = 1:nlon) local(jm, jp, im, ip)
      jm = max(1, j - 1)
      jp = min(nlat, j + 1)
      im = merge(nlon, i - 1, i == 1)
      ip = merge(1, i + 1, i == nlon)
      if (sim%land(i, j)) then
        if ((.not. sim%land(im, j)) .or. (.not. sim%land(ip, j)) .or. &
            (.not. sim%land(i, jm)) .or. (.not. sim%land(i, jp))) then
          sim%coast(i, j) = .true.
        end if
        sim%dh_e(i, j) = (max(0.0_sp, sim%elev_m(ip, j)) - max(0.0_sp, sim%elev_m(im, j))) * 0.5_sp
        sim%dh_n(i, j) = (max(0.0_sp, sim%elev_m(i, jm)) - max(0.0_sp, sim%elev_m(i, jp))) * 0.5_sp
      else
        sim%dh_e(i, j) = (min(0.0_sp, sim%elev_m(ip, j)) - min(0.0_sp, sim%elev_m(im, j))) * 0.5_sp
        sim%dh_n(i, j) = (min(0.0_sp, sim%elev_m(i, jm)) - min(0.0_sp, sim%elev_m(i, jp))) * 0.5_sp
      end if
    end do

    ! Seed 6 realistic hemispheric-signed synoptic cyclones & tropical systems.
    sim%storms(1) = storm_t(lon_deg=-56.0_dp,  lat_deg=24.0_dp,  rad_deg=8.5_dp,  &
                            vmax_ms=42.0_dp, drift_dps=-0.22_dp, polarity=1.0_dp)
    sim%storms(2) = storm_t(lon_deg=134.0_dp,  lat_deg=21.0_dp,  rad_deg=9.0_dp,  &
                            vmax_ms=46.0_dp, drift_dps=-0.20_dp, polarity=1.0_dp)
    sim%storms(3) = storm_t(lon_deg=-162.0_dp, lat_deg=49.0_dp,  rad_deg=14.0_dp, &
                            vmax_ms=30.0_dp, drift_dps=0.35_dp,  polarity=1.0_dp)
    sim%storms(4) = storm_t(lon_deg=-26.0_dp,  lat_deg=54.0_dp,  rad_deg=13.5_dp, &
                            vmax_ms=32.0_dp, drift_dps=0.38_dp,  polarity=1.0_dp)
    sim%storms(5) = storm_t(lon_deg=48.0_dp,   lat_deg=-49.0_dp, rad_deg=14.0_dp, &
                            vmax_ms=36.0_dp, drift_dps=0.45_dp,  polarity=1.0_dp)
    sim%storms(6) = storm_t(lon_deg=-118.0_dp, lat_deg=-46.0_dp, rad_deg=13.0_dp, &
                            vmax_ms=34.0_dp, drift_dps=0.42_dp,  polarity=1.0_dp)

    call rng_seed(sim%rng, seed)
    do k = 1, N_DRIFTERS
      call rng_uniform64(sim%rng, u1)
      call rng_uniform64(sim%rng, u2)
      sim%d_lon(k) = -180.0_dp + 360.0_dp * u1
      sim%d_lat(k) = asin(max(-0.96_dp, min(0.96_dp, 2.0_dp * u2 - 1.0_dp))) * RAD2DEG
      sim%d_plon(k) = sim%d_lon(k)
      sim%d_plat(k) = sim%d_lat(k)
      sim%d_tlon(:, k) = sim%d_lon(k)
      sim%d_tlat(:, k) = sim%d_lat(k)
      sim%d_spd(k) = 15.0_sp
      call rng_uniform64(sim%rng, u1)
      sim%d_max(k) = 24 + int(u1 * 32.0_dp)
      sim%d_age(k) = mod(k * 7, sim%d_max(k))
    end do

    call earth_recompute_atmosphere(sim, init_clouds=.true.)
  end subroutine earth_init

  subroutine earth_destroy(sim)
    type(earth_sim_t), intent(inout) :: sim
    if (allocated(sim%land)) deallocate(sim%land)
    if (allocated(sim%coast)) deallocate(sim%coast)
    if (allocated(sim%elev_m)) deallocate(sim%elev_m)
    if (allocated(sim%dh_e)) deallocate(sim%dh_e)
    if (allocated(sim%dh_n)) deallocate(sim%dh_n)
    if (allocated(sim%surf_rgb)) deallocate(sim%surf_rgb)
    if (allocated(sim%u_ms)) deallocate(sim%u_ms)
    if (allocated(sim%v_ms)) deallocate(sim%v_ms)
    if (allocated(sim%speed_ms)) deallocate(sim%speed_ms)
    if (allocated(sim%clouds)) deallocate(sim%clouds)
    if (allocated(sim%clouds_tmp)) deallocate(sim%clouds_tmp)
    if (allocated(sim%temp_c)) deallocate(sim%temp_c)
    if (allocated(sim%vort)) deallocate(sim%vort)
    if (allocated(sim%ext_field)) deallocate(sim%ext_field)
    if (allocated(sim%ext_covered)) deallocate(sim%ext_covered)
    if (allocated(sim%hd_lon)) deallocate(sim%hd_lon)
    if (allocated(sim%hd_lat)) deallocate(sim%hd_lat)
    if (allocated(sim%hd_vmax_kt)) deallocate(sim%hd_vmax_kt)
    if (allocated(sim%hd_pmin)) deallocate(sim%hd_pmin)
    if (allocated(sim%hd_rmw_km)) deallocate(sim%hd_rmw_km)
    if (allocated(sim%hd_r34_km)) deallocate(sim%hd_r34_km)
    if (allocated(sim%hd_ymd)) deallocate(sim%hd_ymd)
    if (allocated(sim%hd_hhmm)) deallocate(sim%hd_hhmm)
    if (allocated(sim%atmo_u)) deallocate(sim%atmo_u)
    if (allocated(sim%atmo_v)) deallocate(sim%atmo_v)
    if (allocated(sim%atmo_c)) deallocate(sim%atmo_c)
    if (allocated(sim%atmo_t)) deallocate(sim%atmo_t)
    if (allocated(sim%atmo_times)) deallocate(sim%atmo_times)
    if (allocated(sim%hc_land)) deallocate(sim%hc_land)
    if (allocated(sim%hc_elev)) deallocate(sim%hc_elev)
    sim%hc_valid = .false.
    sim%nlon = 0
    sim%nlat = 0
    sim%has_ext_data = .false.
    sim%has_real_atmo = .false.
    sim%atmo_nt = 0
    sim%has_events = .false.
    sim%n_events = 0
    sim%has_hurdat = .false.
    sim%hd_npts = 0
    if (allocated(sim%ua_u250)) deallocate(sim%ua_u250)
    if (allocated(sim%ua_v250)) deallocate(sim%ua_v250)
    if (allocated(sim%ua_u850)) deallocate(sim%ua_u850)
    if (allocated(sim%ua_v850)) deallocate(sim%ua_v850)
    sim%has_upper_air = .false.
    sim%ua_nx = 0; sim%ua_ny = 0
    call sphere_swe_destroy(sim%prog_swe)
    call sphere_swe2_destroy(sim%prog_swe2)
    sim%use_prog_swe = .false.
    sim%use_prog_swe2 = .false.
    sim%prog_label = ''
  end subroutine earth_destroy

  !> Attach any external equirectangular global 2D dataset onto the Earth viewer.
  !> Supports optional NODATA sentinel and south-to-north row flipping (for .asc/.npy/.csv/SWRLPK01).
  subroutine earth_attach_grid(sim, grid, label, st, nodata, south_to_north)
    type(earth_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: grid(:, :)
    character(len=*), intent(in) :: label
    type(status_t), intent(out) :: st
    real(sp), intent(in), optional :: nodata
    logical, intent(in), optional :: south_to_north
    integer :: gx, gy, i, j, ix0, ix1, iy0, iy1, n_ok, nearest_x, nearest_y
    real(dp) :: fx, fy, tx, ty, v00, v10, v01, v11, val, vmin, vmax, inv, wsum, vsum, w00, w10, w01, w11
    logical :: flip_ns, has_nd, ok00, ok10, ok01, ok11
    real(sp) :: nd_val

    st = status_ok()
    gx = size(grid, 1)
    gy = size(grid, 2)
    if (gx < 2 .or. gy < 2 .or. sim%nlon < 2 .or. sim%nlat < 2 .or. &
        size(grid, kind=i64) > int(huge(n_ok), i64)) then
      st = status_fail(STAT_INVALID_ARG, 'earth_attach_grid: invalid dimensions')
      return
    end if
    flip_ns = .false.
    if (present(south_to_north)) flip_ns = south_to_north
    has_nd = present(nodata)
    nd_val = -9999.0_sp
    if (has_nd) nd_val = nodata

    vmin = huge(1.0_dp)
    vmax = -huge(1.0_dp)
    n_ok = 0
    do j = 1, gy
      do i = 1, gx
        if (is_valid_cell(grid(i, j), has_nd, nd_val)) then
          vmin = min(vmin, real(grid(i, j), dp))
          vmax = max(vmax, real(grid(i, j), dp))
          n_ok = n_ok + 1
        end if
      end do
    end do
    if (n_ok == 0) then
      st = status_fail(STAT_INVALID_ARG, 'earth_attach_grid: no covered cells')
      return
    end if
    inv = 0.0_dp
    if (vmax > vmin) inv = 1.0_dp / (vmax - vmin)

    if (allocated(sim%ext_field)) deallocate(sim%ext_field)
    if (allocated(sim%ext_covered)) deallocate(sim%ext_covered)
    allocate(sim%ext_field(sim%nlon, sim%nlat))

    allocate(sim%ext_covered(sim%nlon, sim%nlat))
    sim%ext_nx = gx
    sim%ext_ny = gy
    sim%ext_missing = gx * gy - n_ok
    ! Geographic cell centers. Longitude wraps and latitude clamps at the polar rows.
    do j = 1, sim%nlat
      fy = 0.5_dp + (j - 0.5_dp) * gy / sim%nlat
      if (flip_ns) fy = gy + 1.0_dp - fy
      fy = max(1.0_dp, min(real(gy, dp), fy))
      iy0 = floor(fy)
      iy1 = min(gy, iy0 + 1)
      nearest_y = nint(fy)
      ty = fy - iy0
      do i = 1, sim%nlon
        fx = 0.5_dp + (i - 0.5_dp) * gx / sim%nlon
        ix0 = modulo(floor(fx) - 1, gx) + 1
        ix1 = modulo(ix0, gx) + 1
        nearest_x = modulo(nint(fx) - 1, gx) + 1
        tx = fx - floor(fx)
        sim%ext_covered(i, j) = is_valid_cell(grid(nearest_x, nearest_y), has_nd, nd_val)
        ok00 = is_valid_cell(grid(ix0, iy0), has_nd, nd_val)
        ok10 = is_valid_cell(grid(ix1, iy0), has_nd, nd_val)
        ok01 = is_valid_cell(grid(ix0, iy1), has_nd, nd_val)
        ok11 = is_valid_cell(grid(ix1, iy1), has_nd, nd_val)
        w00 = merge((1.0_dp - tx) * (1.0_dp - ty), 0.0_dp, ok00)
        w10 = merge(tx            * (1.0_dp - ty), 0.0_dp, ok10)
        w01 = merge((1.0_dp - tx) * ty,            0.0_dp, ok01)
        w11 = merge(tx            * ty,            0.0_dp, ok11)
        wsum = w00 + w10 + w01 + w11
        if (wsum > 1.0e-9_dp) then
          v00 = 0.0_dp; if (ok00) v00 = real(grid(ix0, iy0), dp)
          v10 = 0.0_dp; if (ok10) v10 = real(grid(ix1, iy0), dp)
          v01 = 0.0_dp; if (ok01) v01 = real(grid(ix0, iy1), dp)
          v11 = 0.0_dp; if (ok11) v11 = real(grid(ix1, iy1), dp)
          vsum = w00 * v00 + w10 * v10 + w01 * v01 + w11 * v11
          val = vsum / max(1.0e-9_dp, wsum)
          if (vmax > vmin) then
            sim%ext_field(i, j) = real(max(0.0_dp, min(1.0_dp, (val - vmin) * inv)), sp)
          else
            sim%ext_field(i, j) = 0.5_sp
          end if
        else
          sim%ext_field(i, j) = 0.0_sp
        end if
      end do
    end do

    sim%has_ext_data = .true.
    sim%ext_min = real(vmin, sp)
    sim%ext_max = real(vmax, sp)
    sim%ext_label = trim(label)
    sim%layer = EARTH_LAYER_DATA
  end subroutine earth_attach_grid

  !> Attach a real multi-field global weather snapshot (u_ms, v_ms, cloud fraction 0..1, temp C)
  !> onto Earth so real global winds, clouds, temperature, and vorticity drive the Blue Marble globe.
  subroutine earth_attach_atmosphere(sim, u_in, v_in, cl_in, t_in, label, st, nodata, south_to_north)
    type(earth_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: u_in(:, :), v_in(:, :), cl_in(:, :), t_in(:, :)
    character(len=*), intent(in) :: label
    type(status_t), intent(out) :: st
    real(sp), intent(in), optional :: nodata
    logical, intent(in), optional :: south_to_north
    integer :: gx, gy, i, j, im, ip, jm, jp
    real(dp) :: fx, fy, dlon_m, dlat_m, cphi, lat_r, u_v, v_v, c_v, t_v, max_cl, cl_scale
    logical :: flip_ns, has_nd
    real(sp) :: nd_val

    st = status_ok()
    gx = size(u_in, 1); gy = size(u_in, 2)
    if (gx < 2 .or. gy < 2 .or. size(v_in, 1) /= gx .or. size(v_in, 2) /= gy .or. &
        size(cl_in, 1) /= gx .or. size(cl_in, 2) /= gy .or. &
        size(t_in, 1) /= gx .or. size(t_in, 2) /= gy .or. sim%nlon < 2 .or. sim%nlat < 2) then
      st = status_fail(STAT_INVALID_ARG, 'earth_attach_atmosphere: mismatched or invalid grid dimensions')
      return
    end if
    flip_ns = .false.
    if (present(south_to_north)) flip_ns = south_to_north
    has_nd = present(nodata)
    nd_val = -9999.0_sp
    if (has_nd) nd_val = nodata

    ! Detect global cloud unit scale ([0..1] vs [0..100%]) once so 0.5%..1.5% clear-sky
    ! values in percent datasets are never left unscaled as 50%..100% opaque clouds.
    max_cl = 0.0_dp
    do j = 1, gy
      do i = 1, gx
        if (ieee_is_finite(cl_in(i, j))) then
          if ((.not. has_nd) .or. abs(cl_in(i, j) - nd_val) > 1.0e-3_sp) then
            if (real(cl_in(i, j), dp) > max_cl) max_cl = real(cl_in(i, j), dp)
          end if
        end if
      end do
    end do
    cl_scale = merge(0.01_dp, 1.0_dp, max_cl > 1.5_dp)

    do j = 1, sim%nlat
      fy = 0.5_dp + (real(j, dp) - 0.5_dp) * real(gy, dp) / real(sim%nlat, dp)
      if (flip_ns) fy = real(gy, dp) + 1.0_dp - fy
      fy = max(1.0_dp, min(real(gy, dp), fy))
      do i = 1, sim%nlon
        fx = 0.5_dp + (real(i, dp) - 0.5_dp) * real(gx, dp) / real(sim%nlon, dp)
        u_v = sample_clean_dp(u_in, gx, gy, fx, fy, has_nd, nd_val, 0.0_dp)
        v_v = sample_clean_dp(v_in, gx, gy, fx, fy, has_nd, nd_val, 0.0_dp)
        c_v = sample_clean_dp(cl_in, gx, gy, fx, fy, has_nd, nd_val, 0.0_dp) * cl_scale
        t_v = sample_clean_dp(t_in, gx, gy, fx, fy, has_nd, nd_val, 12.0_dp)
        sim%u_ms(i, j)     = real(u_v, sp)
        sim%v_ms(i, j)     = real(v_v, sp)
        sim%speed_ms(i, j) = real(sqrt(u_v * u_v + v_v * v_v), sp)
        sim%clouds(i, j)   = real(max(0.0_dp, min(1.0_dp, c_v)), sp)
        sim%temp_c(i, j)   = real(t_v, sp)
      end do
    end do

    ! Compute spherical relative vorticity zeta = (dv/dlon - d(u cos phi)/dlat) / (R cos phi).
    dlat_m = EARTH_RADIUS_M * (PI_DP / real(sim%nlat, dp))
    do j = 1, sim%nlat
      lat_r = (90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)) * DEG2RAD
      cphi = max(0.18_dp, cos(lat_r))
      dlon_m = EARTH_RADIUS_M * cphi * (2.0_dp * PI_DP / real(sim%nlon, dp))
      jm = max(1, j - 1); jp = min(sim%nlat, j + 1)
      block
        real(dp) :: cphi_m, cphi_p, dy_m
        cphi_m = cos((90.0_dp - (real(jm, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)) * DEG2RAD)
        cphi_p = cos((90.0_dp - (real(jp, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)) * DEG2RAD)
        dy_m = real(max(1, jp - jm), dp) * dlat_m * cphi
        do i = 1, sim%nlon
          im = merge(sim%nlon, i - 1, i == 1)
          ip = merge(1, i + 1, i == sim%nlon)
          sim%vort(i, j) = real( &
               (real(sim%v_ms(ip, j), dp) - real(sim%v_ms(im, j), dp)) / (2.0_dp * dlon_m) - &
               (real(sim%u_ms(i, jm), dp) * cphi_m - real(sim%u_ms(i, jp), dp) * cphi_p) / dy_m, sp)
        end do
      end block
    end do

    sim%has_real_atmo = .true.
    sim%atmo_nt = 1
    sim%has_ext_data = .false.
    sim%has_hurdat = .false.
    sim%atmo_vmax_ms = max(18.0_sp, maxval(sim%speed_ms))
    sim%ext_label = trim(label)
    sim%layer = EARTH_LAYER_WIND
  end subroutine earth_attach_atmosphere

  !> Recompute spherical relative vorticity zeta from current (sim%u_ms, sim%v_ms).
  pure subroutine recompute_vort_from_wind(sim)
    type(earth_sim_t), intent(inout) :: sim
    integer :: i, j, im, ip, jm, jp
    real(dp) :: dlat_m, dlon_m, lat_r, cphi, cphi_m, cphi_p, dy_m

    dlat_m = EARTH_RADIUS_M * (PI_DP / real(sim%nlat, dp))
    do concurrent (j = 1:sim%nlat, i = 1:sim%nlon) &
         local(lat_r, cphi, dlon_m, jm, jp, cphi_m, cphi_p, dy_m, im, ip)
      lat_r = (90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)) * DEG2RAD
      cphi = max(0.18_dp, cos(lat_r))
      dlon_m = EARTH_RADIUS_M * cphi * (2.0_dp * PI_DP / real(sim%nlon, dp))
      jm = max(1, j - 1); jp = min(sim%nlat, j + 1)
      cphi_m = cos((90.0_dp - (real(jm, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)) * DEG2RAD)
      cphi_p = cos((90.0_dp - (real(jp, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)) * DEG2RAD)
      dy_m = real(max(1, jp - jm), dp) * dlat_m * cphi
      im = merge(sim%nlon, i - 1, i == 1)
      ip = merge(1, i + 1, i == sim%nlon)
      sim%vort(i, j) = real( &
           (real(sim%v_ms(ip, j), dp) - real(sim%v_ms(im, j), dp)) / (2.0_dp * dlon_m) - &
           (real(sim%u_ms(i, jm), dp) * cphi_m - real(sim%u_ms(i, jp), dp) * cphi_p) / dy_m, sp)
    end do
  end subroutine recompute_vort_from_wind

  !> Attach a multi-frame animated global atmosphere series (u_ms, v_ms, clouds, temp_c)
  !> with nt >= 2 frames for smooth time-interpolated playback (e.g. 24h Open-Meteo loop).
  subroutine earth_attach_atmosphere_series(sim, u_in, v_in, cl_in, t_in, times_in, label, st, &
       nodata, south_to_north, step_rate)
    type(earth_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: u_in(:, :, :), v_in(:, :, :), cl_in(:, :, :), t_in(:, :, :)
    character(len=*), intent(in) :: times_in(:)
    character(len=*), intent(in) :: label
    type(status_t), intent(out) :: st
    real(sp), intent(in), optional :: nodata
    logical, intent(in), optional :: south_to_north
    real(dp), intent(in), optional :: step_rate
    integer :: gx, gy, nt, i, j, f
    real(dp) :: fx, fy, u_v, v_v, c_v, t_v, max_cl, cl_scale, vmax_all
    logical :: flip_ns, has_nd
    real(sp) :: nd_val

    st = status_ok()
    gx = size(u_in, 1); gy = size(u_in, 2); nt = size(u_in, 3)
    if (gx < 2 .or. gy < 2 .or. nt < 1 .or. &
        size(v_in, 1) /= gx .or. size(v_in, 2) /= gy .or. size(v_in, 3) /= nt .or. &
        size(cl_in, 1) /= gx .or. size(cl_in, 2) /= gy .or. size(cl_in, 3) /= nt .or. &
        size(t_in, 1) /= gx .or. size(t_in, 2) /= gy .or. size(t_in, 3) /= nt .or. &
        sim%nlon < 2 .or. sim%nlat < 2) then
      st = status_fail(STAT_INVALID_ARG, 'earth_attach_atmosphere_series: invalid dimensions')
      return
    end if
    if (nt == 1) then
      call earth_attach_atmosphere(sim, u_in(:, :, 1), v_in(:, :, 1), cl_in(:, :, 1), t_in(:, :, 1), &
           label, st, nodata=nodata, south_to_north=south_to_north)
      if (status_is_ok(st) .and. size(times_in) >= 1) sim%atmo_cur_utc = trim(times_in(1))
      return
    end if

    flip_ns = .false.
    if (present(south_to_north)) flip_ns = south_to_north
    has_nd = present(nodata)
    nd_val = -9999.0_sp
    if (has_nd) nd_val = nodata

    if (allocated(sim%atmo_u)) deallocate(sim%atmo_u)
    if (allocated(sim%atmo_v)) deallocate(sim%atmo_v)
    if (allocated(sim%atmo_c)) deallocate(sim%atmo_c)
    if (allocated(sim%atmo_t)) deallocate(sim%atmo_t)
    if (allocated(sim%atmo_times)) deallocate(sim%atmo_times)
    allocate(sim%atmo_u(sim%nlon, sim%nlat, nt), sim%atmo_v(sim%nlon, sim%nlat, nt))
    allocate(sim%atmo_c(sim%nlon, sim%nlat, nt), sim%atmo_t(sim%nlon, sim%nlat, nt))
    allocate(sim%atmo_times(nt))

    max_cl = 0.0_dp
    do f = 1, nt
      do j = 1, gy
        do i = 1, gx
          if (ieee_is_finite(cl_in(i, j, f))) then
            if ((.not. has_nd) .or. abs(cl_in(i, j, f) - nd_val) > 1.0e-3_sp) then
              if (real(cl_in(i, j, f), dp) > max_cl) max_cl = real(cl_in(i, j, f), dp)
            end if
          end if
        end do
      end do
    end do
    cl_scale = merge(0.01_dp, 1.0_dp, max_cl > 1.5_dp)

    vmax_all = 18.0_dp
    do f = 1, nt
      if (f <= size(times_in)) then
        sim%atmo_times(f) = trim(times_in(f))
      else
        write(sim%atmo_times(f), '(a,i0)') 'FRAME-', f
      end if
      do j = 1, sim%nlat
        fy = 0.5_dp + (real(j, dp) - 0.5_dp) * real(gy, dp) / real(sim%nlat, dp)
        if (flip_ns) fy = real(gy, dp) + 1.0_dp - fy
        fy = max(1.0_dp, min(real(gy, dp), fy))
        do i = 1, sim%nlon
          fx = 0.5_dp + (real(i, dp) - 0.5_dp) * real(gx, dp) / real(sim%nlon, dp)
          u_v = sample_clean_dp(u_in(:, :, f), gx, gy, fx, fy, has_nd, nd_val, 0.0_dp)
          v_v = sample_clean_dp(v_in(:, :, f), gx, gy, fx, fy, has_nd, nd_val, 0.0_dp)
          c_v = sample_clean_dp(cl_in(:, :, f), gx, gy, fx, fy, has_nd, nd_val, 0.0_dp) * cl_scale
          t_v = sample_clean_dp(t_in(:, :, f), gx, gy, fx, fy, has_nd, nd_val, 12.0_dp)
          sim%atmo_u(i, j, f) = real(u_v, sp)
          sim%atmo_v(i, j, f) = real(v_v, sp)
          sim%atmo_c(i, j, f) = real(max(0.0_dp, min(1.0_dp, c_v)), sp)
          sim%atmo_t(i, j, f) = real(t_v, sp)
          vmax_all = max(vmax_all, sqrt(u_v * u_v + v_v * v_v))
        end do
      end do
    end do

    sim%has_real_atmo = .true.
    sim%atmo_nt = nt
    sim%atmo_pos = 1.0_dp
    sim%atmo_step_rate = 0.25_dp
    if (present(step_rate)) sim%atmo_step_rate = max(0.02_dp, min(2.0_dp, step_rate))
    sim%has_ext_data = .false.
    sim%has_hurdat = .false.
    sim%atmo_vmax_ms = real(vmax_all, sp)
    sim%ext_label = trim(label)
    sim%layer = EARTH_LAYER_WIND
    call earth_set_atmo_pos(sim, 1.0_dp)
  end subroutine earth_attach_atmosphere_series

  !> Set continuous frame position pos in [1, atmo_nt] with smooth linear time interpolation.
  pure subroutine earth_set_atmo_pos(sim, pos)
    type(earth_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: pos
    integer :: k0, k1, i, j
    real(sp) :: a, b, u_v, v_v

    if (sim%atmo_nt < 2 .or. (.not. allocated(sim%atmo_u))) return
    sim%atmo_pos = max(1.0_dp, min(real(sim%atmo_nt, dp), pos))
    k0 = max(1, min(sim%atmo_nt, int(sim%atmo_pos)))
    k1 = min(sim%atmo_nt, k0 + 1)
    a = real(sim%atmo_pos - real(k0, dp), sp)
    b = 1.0_sp - a
    do concurrent (j = 1:sim%nlat, i = 1:sim%nlon) local(u_v, v_v)
      u_v = b * sim%atmo_u(i, j, k0) + a * sim%atmo_u(i, j, k1)
      v_v = b * sim%atmo_v(i, j, k0) + a * sim%atmo_v(i, j, k1)
      sim%u_ms(i, j)     = u_v
      sim%v_ms(i, j)     = v_v
      sim%speed_ms(i, j) = sqrt(u_v * u_v + v_v * v_v)
      sim%clouds(i, j)   = b * sim%atmo_c(i, j, k0) + a * sim%atmo_c(i, j, k1)
      sim%temp_c(i, j)   = b * sim%atmo_t(i, j, k0) + a * sim%atmo_t(i, j, k1)
    end do
    call recompute_vort_from_wind(sim)
    sim%atmo_cur_utc = sim%atmo_times(min(sim%atmo_nt, nint(sim%atmo_pos)))
  end subroutine earth_set_atmo_pos

  !> Attach a real NOAA NHC HURDAT2 tropical cyclone best track onto the 3D Earth
  !> viewer using the exact Holland (1980) gradient-wind profile and real wind radii.
  subroutine earth_attach_hurdat(sim, storm, st, start_idx, step_rate)
    type(earth_sim_t), intent(inout) :: sim
    type(hurdat_storm_t), intent(in) :: storm
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: start_idx
    real(dp), intent(in), optional :: step_rate
    integer :: k, n, cnt, q, best_i
    real(dp) :: r34_sum, r64_sum, r64_km, r34_km, rmw_km, p_val, v_val
    integer :: c64

    st = status_ok()
    n = storm%npts
    if (n < 2 .or. (.not. allocated(storm%pts)) .or. sim%nlon < 2 .or. sim%nlat < 2) then
      st = status_fail(STAT_INVALID_ARG, 'earth_attach_hurdat: invalid storm or uninitialized earth sim')
      return
    end if

    if (allocated(sim%hd_lon)) deallocate(sim%hd_lon)
    if (allocated(sim%hd_lat)) deallocate(sim%hd_lat)
    if (allocated(sim%hd_vmax_kt)) deallocate(sim%hd_vmax_kt)
    if (allocated(sim%hd_pmin)) deallocate(sim%hd_pmin)
    if (allocated(sim%hd_rmw_km)) deallocate(sim%hd_rmw_km)
    if (allocated(sim%hd_r34_km)) deallocate(sim%hd_r34_km)
    if (allocated(sim%hd_ymd)) deallocate(sim%hd_ymd)
    if (allocated(sim%hd_hhmm)) deallocate(sim%hd_hhmm)

    allocate(sim%hd_lon(n), sim%hd_lat(n), sim%hd_vmax_kt(n), sim%hd_pmin(n))
    allocate(sim%hd_rmw_km(n), sim%hd_r34_km(n), sim%hd_ymd(n), sim%hd_hhmm(n))

    best_i = 1
    do k = 1, n
      sim%hd_lon(k) = storm%pts(k)%lon
      sim%hd_lat(k) = storm%pts(k)%lat
      v_val = real(max(15, storm%pts(k)%vmax_kt), dp)
      sim%hd_vmax_kt(k) = v_val
      if (storm%pts(k)%pmin_hpa > 800 .and. storm%pts(k)%pmin_hpa < 1030) then
        p_val = real(storm%pts(k)%pmin_hpa, dp)
      else
        ! Knaff-Zehr fallback only when HURDAT2 omits central pressure.
        p_val = max(870.0_dp, 1013.25_dp - 0.0046_dp * v_val * v_val)
      end if
      sim%hd_pmin(k) = p_val
      sim%hd_ymd(k)  = storm%pts(k)%yyyymmdd
      sim%hd_hhmm(k) = storm%pts(k)%hhmm

      cnt = 0; r34_sum = 0.0_dp
      c64 = 0; r64_sum = 0.0_dp
      do q = 1, 4
        if (storm%pts(k)%r34_nm(q) > 0) then
          cnt = cnt + 1; r34_sum = r34_sum + real(storm%pts(k)%r34_nm(q), dp)
        end if
        if (storm%pts(k)%r64_nm(q) > 0) then
          c64 = c64 + 1; r64_sum = r64_sum + real(storm%pts(k)%r64_nm(q), dp)
        end if
      end do
      if (cnt > 0) then
        r34_km = (r34_sum / real(cnt, dp)) * 1.852_dp
      else
        r34_km = max(90.0_dp, min(320.0_dp, 1.9_dp * v_val))
      end if
      if (storm%pts(k)%rmw_nm > 0) then
        rmw_km = real(storm%pts(k)%rmw_nm, dp) * 1.852_dp
      else if (c64 > 0) then
        r64_km = (r64_sum / real(c64, dp)) * 1.852_dp
        rmw_km = max(22.0_dp, min(62.0_dp, 0.34_dp * r64_km))
      else
        rmw_km = max(22.0_dp, min(68.0_dp, 58.0_dp - 0.22_dp * v_val))
      end if
      sim%hd_r34_km(k) = max(85.0_dp, r34_km)
      sim%hd_rmw_km(k) = rmw_km
      if (sim%hd_vmax_kt(k) > sim%hd_vmax_kt(best_i)) best_i = k
    end do

    sim%has_hurdat    = .true.
    sim%has_real_atmo = .false.
    sim%has_ext_data  = .false.
    sim%n_disasters   = 0
    sim%hd_id        = trim(storm%storm_id)
    ! Title-case the NOAA storm name cleanly (e.g. 'KATRINA' -> 'Katrina').
    sim%hd_name = trim(adjustl(storm%name))
    block
      integer :: ic, ci
      do ci = 2, len_trim(sim%hd_name)
        ic = iachar(sim%hd_name(ci:ci))
        if (ic >= iachar('A') .and. ic <= iachar('Z')) sim%hd_name(ci:ci) = achar(ic + 32)
      end do
    end block
    sim%hd_npts      = n
    sim%hd_step_rate = 0.50_dp
    if (present(step_rate)) sim%hd_step_rate = max(0.0_dp, min(2.0_dp, step_rate))
    sim%auto_spin    = .false.
    sim%cam_lon_deg  = sim%hd_lon(best_i)
    sim%cam_lat_deg  = sim%hd_lat(best_i)
    sim%sun_lon_deg  = wrap_lon(sim%hd_lon(best_i) + 12.0_dp)
    sim%layer        = EARTH_LAYER_WIND

    if (present(start_idx)) then
      call earth_set_hurdat_pos(sim, real(max(1, min(n, start_idx)), dp))
    else
      call earth_set_hurdat_pos(sim, real(best_i, dp))
    end if
  end subroutine earth_attach_hurdat

  !> Position the attached real NOAA HURDAT2 storm at continuous track index pos (1..hd_npts)
  !> and reconstruct the Holland (1980) gradient-wind + cloud field on the sphere.
  subroutine earth_set_hurdat_pos(sim, pos)
    type(earth_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: pos
    integer :: i0, i1, i, j, ymd, hh, yr, mo, dy, hr, mn
    real(dp) :: frac, lon_c, lat_c, vm_kt, vm_ms, pm, rmw_km, r34_km, b_par, sig
    real(dp) :: lon_d, lat_d, dist_km, vg, pr, dlon, dlat, ang, infl, u_tot, v_tot, spiral, cl_h

    if (.not. sim%has_hurdat .or. sim%hd_npts < 2) return
    sim%hd_pos = max(1.0_dp, min(real(sim%hd_npts, dp), pos))
    i0 = max(1, min(sim%hd_npts - 1, int(floor(sim%hd_pos))))
    i1 = min(sim%hd_npts, i0 + 1)
    frac = max(0.0_dp, min(1.0_dp, sim%hd_pos - real(i0, dp)))

    lon_c  = wrap_lon(sim%hd_lon(i0) + frac * wrap_lon(sim%hd_lon(i1) - sim%hd_lon(i0)))
    lat_c  = sim%hd_lat(i0)     + frac * (sim%hd_lat(i1)     - sim%hd_lat(i0))
    vm_kt  = sim%hd_vmax_kt(i0) + frac * (sim%hd_vmax_kt(i1) - sim%hd_vmax_kt(i0))
    pm     = sim%hd_pmin(i0)    + frac * (sim%hd_pmin(i1)    - sim%hd_pmin(i0))
    rmw_km = sim%hd_rmw_km(i0)  + frac * (sim%hd_rmw_km(i1)  - sim%hd_rmw_km(i0))
    r34_km = sim%hd_r34_km(i0)  + frac * (sim%hd_r34_km(i1)  - sim%hd_r34_km(i0))

    sim%hd_cur_lon     = lon_c
    sim%hd_cur_lat     = lat_c
    sim%hd_cur_vmax_kt = vm_kt
    sim%hd_cur_pmin    = pm
    sim%hd_cur_rmw_km  = rmw_km
    sim%hd_cur_r34_km  = r34_km
    sim%hd_cur_cat     = hurdat_saffir_simpson(nint(vm_kt))

    ymd = sim%hd_ymd(nint(sim%hd_pos))
    hh  = sim%hd_hhmm(nint(sim%hd_pos))
    yr  = ymd / 10000
    mo  = mod(ymd / 100, 100)
    dy  = mod(ymd, 100)
    hr  = hh / 100
    mn  = mod(hh, 100)
    write(sim%hd_cur_utc, '(i4.4,a,i2.2,a,i2.2,1x,i2.2,a,i2.2,a)') &
         yr, '-', mo, '-', dy, hr, ':', mn, 'Z'

    vm_ms = vm_kt * 0.5144444444444445_dp
    b_par = holland_b_param(vm_kt, pm)
    sig   = merge(1.0_dp, -1.0_dp, lat_c >= 0.0_dp)

    ! Start from calm subtropical/synoptic background unless real atmosphere is attached.
    if (.not. sim%has_real_atmo) then
      do j = 1, sim%nlat
        lat_d = 90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)
        do i = 1, sim%nlon
          lon_d = -180.0_dp + (real(i, dp) - 0.5_dp) * 360.0_dp / real(sim%nlon, dp)
          sim%u_ms(i, j) = real(-8.5_dp * exp(-((abs(lat_d) - 15.0_dp) / 11.0_dp)**2) + &
                                18.0_dp * exp(-((abs(lat_d) - 46.0_dp) / 10.0_dp)**2), sp)
          sim%v_ms(i, j) = 0.0_sp
          sim%clouds(i, j) = real(0.20_dp * exp(-((lat_d - 6.0_dp) / 7.0_dp)**2), sp)
          sim%temp_c(i, j) = real(28.5_dp - 58.0_dp * (sin(lat_d * DEG2RAD)**2), sp)
          sim%vort(i, j) = 0.0_sp
        end do
      end do
    end if

    ! Superpose exact Holland (1980) gradient-wind profile on the sphere with
    ! full cylindrical vorticity zeta = dV/dr + V/r and smooth background blending.
    block
      real(dp) :: max_r_km, lat_cut, bg_w, r_blend, dr_km, vg_m, vg_p, pr_tmp, dvg_dr
      max_r_km = max(1400.0_dp, 3.8_dp * r34_km)
      lat_cut = max(22.0_dp, max_r_km / 111.0_dp + 1.0_dp)
      r_blend = max(220.0_dp, 1.4_dp * r34_km)
      do j = 1, sim%nlat
        lat_d = 90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)
        if (abs(lat_d - lat_c) > lat_cut) then
          do i = 1, sim%nlon
            sim%speed_ms(i, j) = real(sqrt(real(sim%u_ms(i, j), dp)**2 + real(sim%v_ms(i, j), dp)**2), sp)
          end do
          cycle
        end if
        do i = 1, sim%nlon
          lon_d = -180.0_dp + (real(i, dp) - 0.5_dp) * 360.0_dp / real(sim%nlon, dp)
          dist_km = haversine_km(lat_c, lon_c, lat_d, lon_d)
          if (dist_km < max_r_km) then
            call holland_profile(dist_km, rmw_km, pm, b_par, lat_c, vg, pr)
            dr_km = max(0.5_dp, 0.02_dp * dist_km)
            call holland_profile(max(0.1_dp, dist_km - dr_km), rmw_km, pm, b_par, lat_c, vg_m, pr_tmp)
            call holland_profile(dist_km + dr_km, rmw_km, pm, b_par, lat_c, vg_p, pr_tmp)
            dvg_dr = (vg_p - vg_m) / (max(0.2_dp, (dist_km + dr_km) - max(0.1_dp, dist_km - dr_km)) * 1000.0_dp)
            dlon = wrap_lon(lon_d - lon_c) * max(0.25_dp, cos(lat_c * DEG2RAD))
            dlat = lat_d - lat_c
            if (abs(dlon) + abs(dlat) > 1.0e-12_dp) then
              ang = atan2(dlat, dlon)
            else
              ang = 0.0_dp
            end if
            ! Tangential flow (CCW in NH, CW in SH) + 18-deg boundary-layer spiral inflow.
            infl = ang + sig * (0.5_dp * PI_DP + 0.30_dp)
            bg_w = 1.0_dp - 0.65_dp * safe_exp_dp(-(dist_km / max(1.0e-3_dp, r_blend))**2)
            u_tot = real(sim%u_ms(i, j), dp) * bg_w + vg * cos(infl)
            v_tot = real(sim%v_ms(i, j), dp) * bg_w + vg * sin(infl)
            sim%u_ms(i, j) = real(u_tot, sp)
            sim%v_ms(i, j) = real(v_tot, sp)
            sim%vort(i, j) = real(sig * (dvg_dr + vg / max(18000.0_dp, dist_km * 1000.0_dp)), sp)
            spiral = 0.62_dp + 0.38_dp * cos(2.0_dp * ang - sig * log(max(1.0_dp, dist_km / max(15.0_dp, rmw_km))) * 3.2_dp)
            if (vg > 1.0e-6_dp) then
              cl_h = min(1.0_dp, (vg / max(24.0_dp, vm_ms * 0.65_dp))**0.72_dp * spiral * &
                         smoothstep_dp(0.35_dp * rmw_km, 0.95_dp * rmw_km, dist_km))
            else
              cl_h = 0.0_dp
            end if
            sim%clouds(i, j) = real(max(real(sim%clouds(i, j), dp), cl_h), sp)
          end if
          sim%speed_ms(i, j) = real(sqrt(real(sim%u_ms(i, j), dp)**2 + real(sim%v_ms(i, j), dp)**2), sp)
        end do
      end do
    end block
  end subroutine earth_set_hurdat_pos

  !> Build an accurate, self-documenting HUD subtitle for an attached NOAA HURDAT2 storm.
  pure subroutine earth_hurdat_subtitle(sim, sub_out)
    type(earth_sim_t), intent(in) :: sim
    character(len=*), intent(out) :: sub_out
    integer :: v_kt, v_ms, p_hpa

    v_kt  = nint(sim%hd_cur_vmax_kt)
    v_ms  = nint(sim%hd_cur_vmax_kt * 0.5144444444444445_dp)
    p_hpa = nint(sim%hd_cur_pmin)
    write(sub_out, '(a,a,a,i0,a,i0,a,i0,a,a)') &
         'NOAA NHC HURDAT2 ~ ', trim(sim%hd_cur_cat), ' ~ ', v_kt, ' kt (', v_ms, &
         ' m/s) ~ ', p_hpa, ' hPa ~ ', trim(sim%hd_cur_utc)
  end subroutine earth_hurdat_subtitle

  pure real(dp) function sample_clean_dp(arr, nx, ny, fx, fy, has_nd, nd_val, fallback) result(val)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: arr(nx, ny), nd_val
    real(dp), intent(in) :: fx, fy, fallback
    logical, intent(in) :: has_nd
    integer :: ix0, ix1, iy0, iy1
    real(dp) :: tx, ty, w00, w10, w01, w11, wsum, vsum
    logical :: ok00, ok10, ok01, ok11

    ix0 = modulo(floor(fx) - 1, nx) + 1
    ix1 = modulo(ix0, nx) + 1
    tx  = fx - floor(fx)
    iy0 = max(1, min(ny, floor(fy)))
    iy1 = min(ny, iy0 + 1)
    ty  = max(0.0_dp, min(1.0_dp, fy - real(iy0, dp)))
    ok00 = is_valid_cell(arr(ix0, iy0), has_nd, nd_val)
    ok10 = is_valid_cell(arr(ix1, iy0), has_nd, nd_val)
    ok01 = is_valid_cell(arr(ix0, iy1), has_nd, nd_val)
    ok11 = is_valid_cell(arr(ix1, iy1), has_nd, nd_val)
    w00 = merge((1.0_dp - tx) * (1.0_dp - ty), 0.0_dp, ok00)
    w10 = merge(tx            * (1.0_dp - ty), 0.0_dp, ok10)
    w01 = merge((1.0_dp - tx) * ty,            0.0_dp, ok01)
    w11 = merge(tx            * ty,            0.0_dp, ok11)
    wsum = w00 + w10 + w01 + w11
    if (wsum > 1.0e-9_dp) then
      vsum = 0.0_dp
      if (ok00) vsum = vsum + w00 * real(arr(ix0, iy0), dp)
      if (ok10) vsum = vsum + w10 * real(arr(ix1, iy0), dp)
      if (ok01) vsum = vsum + w01 * real(arr(ix0, iy1), dp)
      if (ok11) vsum = vsum + w11 * real(arr(ix1, iy1), dp)
      val = vsum / max(1.0e-9_dp, wsum)
    else
      val = fallback
    end if
  end function sample_clean_dp

  pure logical function is_valid_cell(v, has_nd, nd_val) result(ok)
    real(sp), intent(in) :: v, nd_val
    logical, intent(in) :: has_nd
    ok = ieee_is_finite(v)
    if (ok .and. has_nd) ok = .not. scene_is_nodata(v, nd_val)
  end function is_valid_cell

  !> Advance global Rossby-Haurwitz wave, synoptic cyclones, cloud advection,
  !> spherical wind drifters, and optional globe rotation by one step.
  subroutine earth_step(sim)
    type(earth_sim_t), intent(inout) :: sim
    integer :: k, i, j
    real(dp) :: dt_sec, dlon_deg, dlat_deg, u_m, v_m, u_b, v_b, cphi
    real(dp) :: src_i, src_j, u1, u2
    real(sp) :: cl_adv, cl_eq
    real(sp), allocatable :: cl_swap(:, :)

    sim%step_count = sim%step_count + 1
    sim%sim_hours = sim%sim_hours + sim%dt_hours
    dt_sec = sim%dt_hours * 3600.0_dp

    ! Advance synoptic cyclones along their steering tracks (wrap lon seamlessly).
    do k = 1, N_STORMS
      sim%storms(k)%lon_deg = wrap_lon(sim%storms(k)%lon_deg + &
                                       sim%storms(k)%drift_dps * sim%dt_hours)
    end do

    ! Advance active SimCity-style planetary disasters (shockwaves, storms, plumes).
    if (sim%alert_frames > 0) sim%alert_frames = sim%alert_frames - 1
    do k = 1, sim%n_disasters
      sim%disasters(k)%age_hours = sim%disasters(k)%age_hours + sim%dt_hours
      if (sim%disasters(k)%kind == EARTH_DIS_HURRICANE) then
        sim%disasters(k)%lon_deg = wrap_lon(sim%disasters(k)%lon_deg - &
             0.32_dp * sim%dt_hours * merge(1.0_dp, -1.0_dp, abs(sim%disasters(k)%lat_deg) < 30.0_dp))
      end if
    end do

    ! Slowly advance solar longitude and optional camera spin.
    if (sim%has_hurdat) then
      sim%hd_pos = sim%hd_pos + sim%hd_step_rate
      if (sim%hd_pos > real(sim%hd_npts, dp) + 1.5_dp) sim%hd_pos = 1.0_dp
      call earth_set_hurdat_pos(sim, min(real(sim%hd_npts, dp), sim%hd_pos))
      ! Smoothly follow the real storm track while keeping the sunlit hemisphere framed.
      sim%cam_lon_deg = wrap_lon(sim%cam_lon_deg + 0.14_dp * wrap_lon(sim%hd_cur_lon - sim%cam_lon_deg))
      sim%cam_lat_deg = sim%cam_lat_deg + 0.14_dp * (sim%hd_cur_lat - sim%cam_lat_deg)
    else
      if (.not. sim%use_utc_sun) then
        sim%sun_lon_deg = wrap_lon(sim%sun_lon_deg - 0.6_dp)
      end if
      if (sim%auto_spin .and. sim%proj == EARTH_PROJ_GLOBE) then
        sim%cam_lon_deg = wrap_lon(sim%cam_lon_deg + 1.15_dp)
      end if
    end if

    if (sim%use_prog_swe) then
      if (sim%use_prog_swe2) then
        call sphere_swe2_step(sim%prog_swe2, sim%prog_dt_s)
        call sync_prog_swe_to_earth(sim)
        ! Blend semi-Lagrangian cloud advection with baroclinic frontal/cyclone cloud bands.
        do concurrent (j = 1:sim%nlat, i = 1:sim%nlon) &
             local(cphi, dlon_deg, dlat_deg, src_i, src_j, cl_adv, cl_eq)
          cphi = max(0.18_dp, cos((90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / &
                     real(sim%nlat, dp)) * DEG2RAD))
          dlon_deg = (real(sim%u_ms(i, j), dp) * sim%prog_dt_s) / &
                     (EARTH_RADIUS_M * cphi) * RAD2DEG
          dlat_deg = (real(sim%v_ms(i, j), dp) * sim%prog_dt_s) / EARTH_RADIUS_M * RAD2DEG
          src_i = real(i, dp) - dlon_deg * real(sim%nlon, dp) / 360.0_dp
          src_j = real(j, dp) + dlat_deg * real(sim%nlat, dp) / 180.0_dp
          cl_adv = sample_global_sp(sim%clouds, sim%nlon, sim%nlat, src_i, src_j)
          cl_eq  = sim%clouds_tmp(i, j)
          sim%clouds_tmp(i, j) = max(0.0_sp, min(1.0_sp, 0.65_sp * cl_adv + 0.35_sp * cl_eq))
        end do
        call move_alloc(sim%clouds, cl_swap)
        call move_alloc(sim%clouds_tmp, sim%clouds)
        call move_alloc(cl_swap, sim%clouds_tmp)
      else
        call sphere_swe_step(sim%prog_swe, sim%prog_dt_s)
        call sync_prog_swe_to_earth(sim)
        ! Semi-Lagrangian spherical cloud advection driven by true prognostic SWE winds
        ! plus cyclonic vorticity moisture convergence so cyclones form comma-cloud bands.
        do concurrent (j = 1:sim%nlat, i = 1:sim%nlon) &
             local(cphi, dlon_deg, dlat_deg, src_i, src_j, cl_adv, cl_eq)
          cphi = max(0.18_dp, cos((90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / &
                     real(sim%nlat, dp)) * DEG2RAD))
          dlon_deg = (real(sim%u_ms(i, j), dp) * sim%prog_dt_s) / &
                     (EARTH_RADIUS_M * cphi) * RAD2DEG
          dlat_deg = (real(sim%v_ms(i, j), dp) * sim%prog_dt_s) / EARTH_RADIUS_M * RAD2DEG
          src_i = real(i, dp) - dlon_deg * real(sim%nlon, dp) / 360.0_dp
          src_j = real(j, dp) + dlat_deg * real(sim%nlat, dp) / 180.0_dp
          cl_adv = sample_global_sp(sim%clouds, sim%nlon, sim%nlat, src_i, src_j)
          cl_eq  = min(1.0_sp, 0.14_sp + 0.80_sp * min(1.0_sp, abs(sim%vort(i, j)) / 7.5e-5_sp))
          sim%clouds_tmp(i, j) = max(0.0_sp, min(1.0_sp, 0.86_sp * cl_adv + 0.14_sp * cl_eq))
        end do
        call move_alloc(sim%clouds, cl_swap)
        call move_alloc(sim%clouds_tmp, sim%clouds)
        call move_alloc(cl_swap, sim%clouds_tmp)
      end if
    else if ((.not. sim%has_real_atmo) .and. (.not. sim%has_hurdat)) then
      call earth_recompute_atmosphere(sim, init_clouds=.false.)

      ! Semi-Lagrangian spherical cloud advection + ITCZ/cyclone condensation relaxation.
      do concurrent (j = 1:sim%nlat, i = 1:sim%nlon) &
           local(cphi, dlon_deg, dlat_deg, src_i, src_j, cl_adv, cl_eq)
        cphi = max(0.18_dp, cos((90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / &
                   real(sim%nlat, dp)) * DEG2RAD))
        dlon_deg = (real(sim%u_ms(i, j), dp) * dt_sec * 3.0_dp) / &
                   (EARTH_RADIUS_M * cphi) * RAD2DEG
        dlat_deg = (real(sim%v_ms(i, j), dp) * dt_sec * 3.0_dp) / EARTH_RADIUS_M * RAD2DEG
        src_i = real(i, dp) - dlon_deg * real(sim%nlon, dp) / 360.0_dp
        src_j = real(j, dp) + dlat_deg * real(sim%nlat, dp) / 180.0_dp
        cl_adv = sample_global_sp(sim%clouds, sim%nlon, sim%nlat, src_i, src_j)
        cl_eq  = equilibrium_cloud_cell(sim, i, j)
        sim%clouds_tmp(i, j) = max(0.0_sp, min(1.0_sp, 0.88_sp * cl_adv + 0.12_sp * cl_eq))
      end do
      call move_alloc(sim%clouds, cl_swap)
      call move_alloc(sim%clouds_tmp, sim%clouds)
      call move_alloc(cl_swap, sim%clouds_tmp)
    else if (sim%has_real_atmo .and. sim%atmo_nt > 1) then
      sim%atmo_pos = sim%atmo_pos + sim%atmo_step_rate
      if (sim%atmo_pos > real(sim%atmo_nt, dp)) then
        sim%atmo_pos = 1.0_dp + modulo(sim%atmo_pos - 1.0_dp, real(sim%atmo_nt - 1, dp))
      end if
      call earth_set_atmo_pos(sim, sim%atmo_pos)
    end if

    ! Advance spherical wind-stream drifters with RK2 on the sphere.
    block
      real(dp) :: v_boost
      v_boost = 3.2_dp
      if (sim%has_real_atmo) then
        v_boost = max(3.2_dp, min(9.5_dp, 160.0_dp / max(18.0_dp, real(sim%atmo_vmax_ms, dp))))
      end if
      do k = 1, N_DRIFTERS
        sim%d_plon(k) = sim%d_lon(k)
        sim%d_plat(k) = sim%d_lat(k)
        sim%d_tlon(2:DRIFTER_TRAIL, k) = sim%d_tlon(1:DRIFTER_TRAIL - 1, k)
        sim%d_tlat(2:DRIFTER_TRAIL, k) = sim%d_tlat(1:DRIFTER_TRAIL - 1, k)
        call sample_wind_deg(sim, sim%d_lon(k), sim%d_lat(k), u_m, v_m)
        cphi = max(0.18_dp, cos(sim%d_lat(k) * DEG2RAD))
        dlon_deg = (u_m * dt_sec * v_boost) / (EARTH_RADIUS_M * cphi) * RAD2DEG
        dlat_deg = (v_m * dt_sec * v_boost) / EARTH_RADIUS_M * RAD2DEG
        call sample_wind_deg(sim, wrap_lon(sim%d_lon(k) + 0.5_dp * dlon_deg), &
                             max(-84.0_dp, min(84.0_dp, sim%d_lat(k) + 0.5_dp * dlat_deg)), u_b, v_b)
        cphi = max(0.18_dp, cos(max(-84.0_dp, min(84.0_dp, sim%d_lat(k) + 0.5_dp * dlat_deg)) * DEG2RAD))
        sim%d_lon(k) = wrap_lon(sim%d_lon(k) + (u_b * dt_sec * v_boost) / (EARTH_RADIUS_M * cphi) * RAD2DEG)
        sim%d_lat(k) = max(-84.0_dp, min(84.0_dp, &
                       sim%d_lat(k) + (v_b * dt_sec * v_boost) / EARTH_RADIUS_M * RAD2DEG))
        sim%d_tlon(1, k) = sim%d_lon(k)
        sim%d_tlat(1, k) = sim%d_lat(k)
        sim%d_spd(k) = real(hypot(u_b, v_b), sp)
        sim%d_age(k) = sim%d_age(k) + 1
        if (sim%d_age(k) >= sim%d_max(k) .or. abs(sim%d_lat(k)) > 82.0_dp) then
          call rng_uniform64(sim%rng, u1)
          call rng_uniform64(sim%rng, u2)
          sim%d_lon(k) = -180.0_dp + 360.0_dp * u1
          sim%d_lat(k) = asin(max(-0.95_dp, min(0.95_dp, 2.0_dp * u2 - 1.0_dp))) * RAD2DEG
          sim%d_plon(k) = sim%d_lon(k)
          sim%d_plat(k) = sim%d_lat(k)
          sim%d_tlon(:, k) = sim%d_lon(k)
          sim%d_tlat(:, k) = sim%d_lat(k)
          sim%d_spd(k) = 12.0_sp
          sim%d_age(k) = 0
        end if
      end do
    end block
  end subroutine earth_step

  !> Render the 3D Spinning Earth Globe or 2D Equirectangular World Map into an
  !> RGB byte image rgb(3, out_w, out_h) in [0, 255].
  subroutine earth_render_rgb(sim, lut, disp_profile, rgb, out_w, out_h, pixel_aspect)
    type(earth_sim_t), intent(inout) :: sim
    type(palette_lut_t), intent(in) :: lut
    integer, intent(in) :: disp_profile, out_w, out_h
    integer, intent(out) :: rgb(3, out_w, out_h)
    real(dp), intent(in), optional :: pixel_aspect
    real(dp) :: pasp, cx, cy, rad, inv_rad, xn, yn, r2, z, rho, cov, aa_rim, zoom_v
    real(dp) :: phi0, lam0, sp0, cp0, cl0, sl0, lat_r, lon_r, lat_d, lon_d, clat, slat, denom_l
    real(dp) :: fi, fj, limb, sun_dot, sun_day, twi, shade, wf, gl_val, scan_f, sun_lon_r, sun_lat_r
    real(dp) :: sun_ux, sun_uy, sun_uz, inv_clat, hd_cphi, hd_ux, hd_uy, hd_uz, shelf_v
    real(dp) :: view_ux, view_uy, view_uz, half_ux, half_uy, half_uz, h_norm, ndoth
    real(dp) :: ux_l, uy_l, ex_l, ey_l, ez_l, den_l, sd_l, sday_l, twi_l, w_day
    real(dp) :: sh_lon_s, sh_lat_s, sh_di, sh_dj, city_n, city_f, city_w, night_k, city_pop, lic_v
    real(dp) :: map_lon0, map_lat1, map_lon_sp, map_lat_sp, dlon_m
    real(dp) :: ex, ey, ez, dis_ux(MAX_DISASTERS), dis_uy(MAX_DISASTERS), dis_uz(MAX_DISASTERS)
    integer :: px, py, ii, jj, kidx, base_rgb(3), w_rgb(3), acc_rgb(3), out_c(3), sp_c(3), k, seg
    integer :: x0, y0, x1, y1, s, nsteps, dx, dy, max_jump2, dr_rad, ox, oy, rcol(3)
    integer :: r1_x, r1_y, r1d_x, r1d_y, r2_x, r2_y, r2d_x, r2d_y, h1, h2
    integer :: p_p1, p_m1, q_p1, q_m1, p_p1d, p_m1d, q_p1d, q_m1d
    integer :: p_p2, p_m2, q_p2, q_m2, p_p2d, p_m2d, q_p2d, q_m2d
    real(dp) :: sx, sy, c_lon, c_lat, s_lon, s_lat, vx, vy, vz, d_vis, x_p, y_p, d_r2, seg_w
    real(dp) :: elev_v, gx_h, gy_h, hill_s, cl_v, cl_sh, cl_a, jet_a, sun_e, sun_n, glint
    logical :: on_land, on_coast, on_grid, hi_res, draw_globe, map_wraps, cache_hit
    integer :: star_h, st_x, st_y, st_cls, cam_sx, cam_sy

    pasp = 1.0_dp
    if (present(pixel_aspect)) pasp = max(0.3_dp, min(3.0_dp, pixel_aspect))
    zoom_v = max(0.6_dp, min(3.5_dp, sim%cam_zoom))
    hi_res = (out_w > sim%nlon .or. zoom_v > 1.20_dp)
    acc_rgb = lut%rgb(:, 220)
    sun_lon_r = sim%sun_lon_deg * DEG2RAD
    sun_lat_r = max(-23.5_dp, min(23.5_dp, sim%sun_lat_deg)) * DEG2RAD
    sun_ux = cos(sun_lat_r) * cos(sun_lon_r)
    sun_uy = cos(sun_lat_r) * sin(sun_lon_r)
    sun_uz = sin(sun_lat_r)
    sh_lon_s = 0.95_dp * real(sim%nlon, dp) / 180.0_dp
    sh_lat_s = 0.95_dp * real(sim%nlat, dp) / 90.0_dp
    cam_sx = nint(sim%cam_lon_deg * 2.0_dp)
    cam_sy = nint(sim%cam_lat_deg * 2.0_dp)

    ! Precompute 3D unit vector and cos(lat) for active HURDAT2 cyclone once per frame.
    hd_cphi = 1.0_dp; hd_ux = 1.0_dp; hd_uy = 0.0_dp; hd_uz = 0.0_dp
    if (sim%has_hurdat) then
      c_lat = sim%hd_cur_lat * DEG2RAD
      c_lon = sim%hd_cur_lon * DEG2RAD
      hd_cphi = max(0.25_dp, cos(c_lat))
      hd_ux = cos(c_lat) * cos(c_lon)
      hd_uy = cos(c_lat) * sin(c_lon)
      hd_uz = sin(c_lat)
    end if

    ! Precompute 3D unit vectors for active disasters (replaces 4 trig calls/pixel/disaster).
    do k = 1, sim%n_disasters
      c_lat = sim%disasters(k)%lat_deg * DEG2RAD
      c_lon = sim%disasters(k)%lon_deg * DEG2RAD
      dis_ux(k) = cos(c_lat) * cos(c_lon)
      dis_uy(k) = cos(c_lat) * sin(c_lon)
      dis_uz(k) = sin(c_lat)
    end do

    if (sim%proj == EARTH_PROJ_GLOBE) then
      cx = 0.5_dp * real(out_w + 1, dp)
      cy = 0.5_dp * real(out_h + 1, dp)
      rad = 0.455_dp * zoom_v * min(real(out_w, dp) * pasp, real(out_h, dp))
      inv_rad = 1.0_dp / max(1.0_dp, rad)
      lam0 = sim%cam_lon_deg * DEG2RAD
      phi0 = sim%cam_lat_deg * DEG2RAD
      sp0 = sin(phi0)
      cp0 = cos(phi0)
      cl0 = cos(lam0)
      sl0 = sin(lam0)
      view_ux = cp0 * cl0
      view_uy = cp0 * sl0
      view_uz = sp0
      half_ux = sun_ux + view_ux
      half_uy = sun_uy + view_uy
      half_uz = sun_uz + view_uz
      h_norm = sqrt(half_ux * half_ux + half_uy * half_uy + half_uz * half_uz)
      if (h_norm > 1.0e-9_dp) then
        half_ux = half_ux / h_norm
        half_uy = half_uy / h_norm
        half_uz = half_uz / h_norm
      else
        half_ux = view_ux; half_uy = view_uy; half_uz = view_uz
      end if
      aa_rim = (1.0_dp + 1.5_dp * inv_rad)**2

      ! 2-pass parallel HiDPI landmask & shelf-cached elevation (reused when viewport unchanged).
      if (hi_res) then
        cache_hit = sim%hc_valid .and. sim%hc_proj == EARTH_PROJ_GLOBE .and. &
             sim%hc_w == out_w .and. sim%hc_h == out_h .and. &
             abs(sim%hc_lon - sim%cam_lon_deg) < 1.0e-6_dp .and. &
             abs(sim%hc_lat - sim%cam_lat_deg) < 1.0e-6_dp .and. &
             abs(sim%hc_zoom - zoom_v) < 1.0e-6_dp .and. &
             abs(sim%hc_pasp - pasp) < 1.0e-6_dp
        if (.not. cache_hit) then
          if (allocated(sim%hc_land)) then
            if (size(sim%hc_land, 1) /= out_w .or. size(sim%hc_land, 2) /= out_h) then
              deallocate(sim%hc_land, sim%hc_elev)
            end if
          end if
          if (.not. allocated(sim%hc_land)) allocate(sim%hc_land(out_w, out_h), sim%hc_elev(out_w, out_h))
          do concurrent (py = 1:out_h, px = 1:out_w) &
               local(yn, xn, r2, z, lat_r, denom_l, lon_r, lon_d, lat_d)
            yn = (cy - real(py, dp)) * inv_rad
            xn = (real(px, dp) - cx) * pasp * inv_rad
            r2 = xn * xn + yn * yn
            if (r2 > aa_rim) then
              sim%hc_land(px, py) = .false.
            else
              z = sqrt(max(0.0_dp, 1.0_dp - min(1.0_dp, r2)))
              lat_r = asin(max(-1.0_dp, min(1.0_dp, z * sp0 + yn * cp0)))
              denom_l = z * cp0 - yn * sp0
              if (abs(xn) + abs(denom_l) > 1.0e-12_dp) then
                lon_r = lam0 + atan2(xn, denom_l)
              else
                lon_r = lam0
              end if
              lon_d = wrap_lon(lon_r * RAD2DEG)
              lat_d = lat_r * RAD2DEG
              sim%hc_land(px, py) = earth_is_land_deg(lon_d, lat_d)
            end if
          end do

          r1_x  = max(1, nint(1.4_dp * DEG2RAD * rad / pasp))
          r1_y  = max(1, nint(1.4_dp * DEG2RAD * rad))
          r1d_x = max(1, nint(1.0_dp * DEG2RAD * rad / pasp))
          r1d_y = max(1, nint(1.0_dp * DEG2RAD * rad))
          r2_x  = max(2, nint(3.8_dp * DEG2RAD * rad / pasp))
          r2_y  = max(2, nint(3.6_dp * DEG2RAD * rad))
          r2d_x = max(2, nint(2.7_dp * DEG2RAD * rad / pasp))
          r2d_y = max(2, nint(2.5_dp * DEG2RAD * rad))

          do concurrent (py = 1:out_h, px = 1:out_w) &
               local(yn, xn, r2, z, lat_r, denom_l, lon_r, lon_d, lat_d, shelf_v, h1, h2, &
                     p_p1, p_m1, q_p1, q_m1, p_p1d, p_m1d, q_p1d, q_m1d, &
                     p_p2, p_m2, q_p2, q_m2, p_p2d, p_m2d, q_p2d, q_m2d)
            yn = (cy - real(py, dp)) * inv_rad
            xn = (real(px, dp) - cx) * pasp * inv_rad
            r2 = xn * xn + yn * yn
            if (r2 > aa_rim) then
              sim%hc_elev(px, py) = -3000.0_sp
            else
              z = sqrt(max(0.0_dp, 1.0_dp - min(1.0_dp, r2)))
              lat_r = asin(max(-1.0_dp, min(1.0_dp, z * sp0 + yn * cp0)))
              denom_l = z * cp0 - yn * sp0
              if (abs(xn) + abs(denom_l) > 1.0e-12_dp) then
                lon_r = lam0 + atan2(xn, denom_l)
              else
                lon_r = lam0
              end if
              lon_d = wrap_lon(lon_r * RAD2DEG)
              lat_d = lat_r * RAD2DEG
              if (sim%hc_land(px, py)) then
                sim%hc_elev(px, py) = real(earth_elevation_m(lon_d, lat_d, .true.), sp)
              else
                p_p1  = min(out_w, px + r1_x);  p_m1  = max(1, px - r1_x)
                q_p1  = min(out_h, py + r1_y);  q_m1  = max(1, py - r1_y)
                p_p1d = min(out_w, px + r1d_x); p_m1d = max(1, px - r1d_x)
                q_p1d = min(out_h, py + r1d_y); q_m1d = max(1, py - r1d_y)
                p_p2  = min(out_w, px + r2_x);  p_m2  = max(1, px - r2_x)
                q_p2  = min(out_h, py + r2_y);  q_m2  = max(1, py - r2_y)
                p_p2d = min(out_w, px + r2d_x); p_m2d = max(1, px - r2d_x)
                q_p2d = min(out_h, py + r2d_y); q_m2d = max(1, py - r2d_y)
                h1 = merge(1, 0, sim%hc_land(p_p1, py))    + merge(1, 0, sim%hc_land(p_m1, py)) + &
                     merge(1, 0, sim%hc_land(px, q_p1))    + merge(1, 0, sim%hc_land(px, q_m1)) + &
                     merge(1, 0, sim%hc_land(p_p1d, q_p1d)) + merge(1, 0, sim%hc_land(p_m1d, q_p1d)) + &
                     merge(1, 0, sim%hc_land(p_p1d, q_m1d)) + merge(1, 0, sim%hc_land(p_m1d, q_m1d))
                h2 = merge(1, 0, sim%hc_land(p_p2, py))    + merge(1, 0, sim%hc_land(p_m2, py)) + &
                     merge(1, 0, sim%hc_land(px, q_p2))    + merge(1, 0, sim%hc_land(px, q_m2)) + &
                     merge(1, 0, sim%hc_land(p_p2d, q_p2d)) + merge(1, 0, sim%hc_land(p_m2d, q_p2d)) + &
                     merge(1, 0, sim%hc_land(p_p2d, q_m2d)) + merge(1, 0, sim%hc_land(p_m2d, q_m2d))
                shelf_v = min(1.0_dp, 0.14_dp * real(h1, dp) + 0.06_dp * real(h2, dp))
                sim%hc_elev(px, py) = real(earth_elevation_m(lon_d, lat_d, .false., shelf_in=shelf_v), sp)
              end if
            end if
          end do
          sim%hc_valid = .true.; sim%hc_proj = EARTH_PROJ_GLOBE
          sim%hc_w = out_w; sim%hc_h = out_h
          sim%hc_lon = sim%cam_lon_deg; sim%hc_lat = sim%cam_lat_deg
          sim%hc_zoom = zoom_v; sim%hc_pasp = pasp
        end if
      end if

      do concurrent (py = 1:out_h, px = 1:out_w) &
           local(yn, xn, r2, scan_f, rho, limb, sp_c, star_h, st_x, st_y, st_cls, &
                 ux_l, uy_l, ex_l, ey_l, ez_l, den_l, sd_l, sday_l, twi_l, w_day, &
                 cov, draw_globe, z, lat_r, denom_l, lon_r, lat_d, lon_d, clat, inv_clat, &
                 ex, ey, ez, fi, fj, ii, jj, on_land, on_coast, on_grid, elev_v, base_rgb, &
                 gx_h, gy_h, wf, kidx, w_rgb, sun_dot, sun_day, twi, sun_e, sun_n, &
                 hill_s, shade, out_c, cl_v, cl_sh, cl_a, gl_val, jet_a, glint, ndoth, &
                 sh_di, sh_dj, city_n, city_f, city_w, night_k, city_pop, lic_v)
        yn = (cy - real(py, dp)) * inv_rad
        scan_f = 1.0_dp
        if (disp_profile == DISPLAY_CRT .and. mod(py, 2) == 0) scan_f = 0.86_dp
        xn = (real(px, dp) - cx) * pasp * inv_rad
        r2 = xn * xn + yn * yn
        draw_globe = .true.
        cov = 1.0_dp
        sp_c = 0

        ! Compute outer space / sun-weighted Rayleigh halo + amber twilight cusps for exterior & AA rim.
        if (r2 >= 1.0_dp) then
          rho = sqrt(r2)
          if (r2 < 1.24_dp) then
            ux_l = xn / max(1.0e-9_dp, rho)
            uy_l = yn / max(1.0e-9_dp, rho)
            ez_l = uy_l * cp0
            den_l = -uy_l * sp0
            ex_l = den_l * cl0 - ux_l * sl0
            ey_l = den_l * sl0 + ux_l * cl0
            sd_l = ex_l * sun_ux + ey_l * sun_uy + ez_l * sun_uz
            sday_l = smoothstep_dp(-0.22_dp, 0.28_dp, sd_l)
            twi_l = exp(-((sd_l + 0.02_dp) / 0.18_dp)**2)
            w_day = 0.08_dp + 0.92_dp * sday_l
            limb = exp(-((rho - 1.0_dp) / 0.044_dp)**2)
            sp_c(1) = int(min(255.0_dp, limb * ((0.14_dp * real(acc_rgb(1), dp) + 26.0_dp) * w_day + 92.0_dp * twi_l)))
            sp_c(2) = int(min(255.0_dp, limb * ((0.26_dp * real(acc_rgb(2), dp) + 74.0_dp) * w_day + 40.0_dp * twi_l)))
            sp_c(3) = int(min(255.0_dp, limb * ((0.42_dp * real(acc_rgb(3), dp) + 148.0_dp) * w_day + 10.0_dp * twi_l)))
          else
            st_x = px + cam_sx
            st_y = py + cam_sy
            star_h = int(mod(abs(int(st_x, i64) * 73856093_i64 + &
                         int(st_y, i64) * 19349663_i64 + &
                         int(st_x, i64) * int(st_y, i64) * 83492791_i64), 997_i64))
            if (star_h < 4) then
              st_cls = int(mod(abs(int(st_x, i64) * 2971_i64 + int(st_y, i64) * 4127_i64), 3_i64))
              if (st_cls == 0) then
                sp_c = [36 + star_h * 15, 48 + star_h * 18, 68 + star_h * 22]
              else if (st_cls == 1) then
                sp_c = [44 + star_h * 19, 46 + star_h * 19, 50 + star_h * 20]
              else
                sp_c = [56 + star_h * 20, 46 + star_h * 16, 30 + star_h * 11]
              end if
            else
              sp_c = 0
            end if
          end if
          if (r2 >= aa_rim) then
            rgb(:, px, py) = sp_c
            draw_globe = .false.
          else
            cov = max(0.0_dp, min(1.0_dp, (1.0_dp - rho) * rad + 0.5_dp))
            if (cov <= 0.005_dp) then
              rgb(:, px, py) = sp_c
              draw_globe = .false.
            end if
          end if
        else
          rho = sqrt(r2)
          cov = max(0.0_dp, min(1.0_dp, (1.0_dp - rho) * rad + 0.5_dp))
          if (cov < 0.995_dp) then
            ux_l = xn / max(1.0e-9_dp, rho)
            uy_l = yn / max(1.0e-9_dp, rho)
            ez_l = uy_l * cp0
            den_l = -uy_l * sp0
            ex_l = den_l * cl0 - ux_l * sl0
            ey_l = den_l * sl0 + ux_l * cl0
            sd_l = ex_l * sun_ux + ey_l * sun_uy + ez_l * sun_uz
            sday_l = smoothstep_dp(-0.22_dp, 0.28_dp, sd_l)
            twi_l = exp(-((sd_l + 0.02_dp) / 0.18_dp)**2)
            w_day = 0.08_dp + 0.92_dp * sday_l
            sp_c(1) = int(min(255.0_dp, (0.14_dp * real(acc_rgb(1), dp) + 26.0_dp) * w_day + 92.0_dp * twi_l))
            sp_c(2) = int(min(255.0_dp, (0.26_dp * real(acc_rgb(2), dp) + 74.0_dp) * w_day + 40.0_dp * twi_l))
            sp_c(3) = int(min(255.0_dp, (0.42_dp * real(acc_rgb(3), dp) + 148.0_dp) * w_day + 10.0_dp * twi_l))
          end if
        end if

        if (draw_globe) then
          ! Linear 3D orthographic rotation to unit sphere (eliminates 6 trig calls/pixel).
          z = sqrt(max(0.0_dp, 1.0_dp - min(1.0_dp, r2)))
          ez = max(-1.0_dp, min(1.0_dp, z * sp0 + yn * cp0))
          denom_l = z * cp0 - yn * sp0
          ex = denom_l * cl0 - xn * sl0
          ey = denom_l * sl0 + xn * cl0
          clat = sqrt(max(0.0_dp, 1.0_dp - ez * ez))
          lat_r = asin(ez)
          if (abs(xn) + abs(denom_l) > 1.0e-12_dp) then
            lon_r = lam0 + atan2(xn, denom_l)
          else
            lon_r = lam0
          end if
          lat_d = lat_r * RAD2DEG
          lon_d = wrap_lon(lon_r * RAD2DEG)

          fi = (lon_d + 180.0_dp) / 360.0_dp * real(sim%nlon, dp) + 0.5_dp
          fj = (90.0_dp - lat_d) / 180.0_dp * real(sim%nlat, dp) + 0.5_dp
          ii = modulo(nint(fi) - 1, sim%nlon) + 1
          jj = max(1, min(sim%nlat, nint(fj)))

          if (hi_res) then
            on_land = sim%hc_land(px, py)
            on_coast = on_land .and. ( &
                 (.not. sim%hc_land(max(1, px - 1), py)) .or. (.not. sim%hc_land(min(out_w, px + 1), py)) .or. &
                 (.not. sim%hc_land(px, max(1, py - 1))) .or. (.not. sim%hc_land(px, min(out_h, py + 1))) )
            elev_v = real(sim%hc_elev(px, py), dp)
            call earth_surface_rgb(lon_d, lat_d, on_land, elev_v, base_rgb)
            if (on_land) then
              gx_h = real(max(0.0_sp, sim%hc_elev(min(out_w, px + 1), py)) - &
                          max(0.0_sp, sim%hc_elev(max(1, px - 1), py)), dp)
              gy_h = real(max(0.0_sp, sim%hc_elev(px, max(1, py - 1))) - &
                          max(0.0_sp, sim%hc_elev(px, min(out_h, py + 1))), dp)
            else
              gx_h = real(min(0.0_sp, sim%hc_elev(min(out_w, px + 1), py)) - &
                          min(0.0_sp, sim%hc_elev(max(1, px - 1), py)), dp)
              gy_h = real(min(0.0_sp, sim%hc_elev(px, max(1, py - 1))) - &
                          min(0.0_sp, sim%hc_elev(px, min(out_h, py + 1))), dp)
            end if
          else
            on_land  = sim%land(ii, jj)
            on_coast = sim%coast(ii, jj)
            elev_v   = real(sim%elev_m(ii, jj), dp)
            base_rgb = sim%surf_rgb(:, ii, jj)
            gx_h = real(sim%dh_e(ii, jj), dp)
            gy_h = real(sim%dh_n(ii, jj), dp)
          end if
          on_grid  = .false.
          if (sim%show_grid) then
            if (abs(modulo(lat_d + 90.0_dp + 1.0_dp, 30.0_dp) - 1.0_dp) < 0.55_dp .or. &
                (abs(lat_d) <= 75.0_dp .and. &
                 abs(modulo(lon_d + 180.0_dp + 1.0_dp, 30.0_dp) - 1.0_dp) < 0.55_dp / max(0.25_dp, clat))) then
              on_grid = .true.
            end if
          end if

          wf = sample_active_layer(sim, fi, fj)
          kidx = max(0, min(LUT_SIZE - 1, nint(wf * real(LUT_SIZE - 1, dp))))
          w_rgb = lut%rgb(:, kidx)

          ! Day/night terminator (23.4 deg axial tilt) + tangent solar vector for hillshade & cloud shadows.
          sun_dot = ex * sun_ux + ey * sun_uy + ez * sun_uz
          sun_day = smoothstep_dp(-0.20_dp, 0.28_dp, sun_dot)
          twi     = exp(-((sun_dot + 0.02_dp) / 0.16_dp)**2)
          if (clat > 1.0e-9_dp) then
            inv_clat = 1.0_dp / clat
            sun_e = -(ey * sun_ux - ex * sun_uy) * inv_clat
            sun_n = -ez * (ex * sun_ux + ey * sun_uy) * inv_clat + clat * sun_uz
          else
            sun_e = 0.0_dp
            sun_n = 0.0_dp
          end if
          hill_s  = 1.0_dp
          if (on_land) then
            hill_s = max(0.62_dp, min(1.34_dp, 1.0_dp - (gx_h * sun_e + gy_h * sun_n) * 0.00048_dp))
          else
            hill_s = 1.0_dp - (gx_h * sun_e + gy_h * sun_n) * 0.00010_dp * &
                     smoothstep_dp(-2400.0_dp, -3600.0_dp, elev_v)
            hill_s = max(0.90_dp, min(1.12_dp, hill_s))
          end if
          shade = (0.24_dp + 0.88_dp * sun_day) * (0.78_dp + 0.24_dp * sqrt(max(0.0_dp, z))) * hill_s

          ! Natural Blue Marble Earth base + Blinn-Phong ocean sun glint BEFORE cloud occlusion.
          out_c(1) = min(255, nint(real(base_rgb(1), dp) * shade + 18.0_dp * twi * (0.4_dp + 0.6_dp * z)))
          out_c(2) = min(255, nint(real(base_rgb(2), dp) * shade +  8.0_dp * twi * (0.4_dp + 0.6_dp * z)))
          out_c(3) = min(255, nint(real(base_rgb(3), dp) * shade +  4.0_dp * (1.0_dp - sun_day)))

          if (sim%layer /= EARTH_LAYER_DATA .and. (.not. on_land) .and. sun_dot > 0.05_dp .and. z > 0.12_dp) then
            ndoth = max(0.0_dp, ex * half_ux + ey * half_uy + ez * half_uz)
            glint = (ndoth**44) * smoothstep_dp(0.05_dp, 0.30_dp, sun_dot)
            if (glint > 1.0e-4_dp) then
              out_c(1) = min(255, out_c(1) + nint(112.0_dp * glint))
              out_c(2) = min(255, out_c(2) + nint(118.0_dp * glint))
              out_c(3) = min(255, out_c(3) + nint(124.0_dp * glint))
            end if
          end if

          sh_di =  sun_e / max(0.30_dp, clat) * sh_lon_s
          sh_dj = -sun_n * sh_lat_s
          cl_a = 0.0_dp

          if (sim%layer == EARTH_LAYER_WIND) then
            ! Translucent atmospheric clouds + solar-projected drop shadow + luminous jet-stream ribbons.
            cl_v  = real(sample_global_sp(sim%clouds, sim%nlon, sim%nlat, fi, fj), dp)
            cl_sh = real(sample_global_sp(sim%clouds, sim%nlon, sim%nlat, fi + sh_di, fj + sh_dj), dp)
            if (sim%has_real_atmo .and. cl_v > 0.08_dp) then
              ! Fine-scale cloud-top wisp detail strictly modulated by real Open-Meteo cloud cover.
              cl_v = max(0.0_dp, min(1.0_dp, cl_v * (0.72_dp + 0.56_dp * &
                     fbm3_dp(ex * 16.0_dp + 2.3_dp, ey * 16.0_dp - 1.1_dp, ez * 16.0_dp + 0.9_dp, 3))))
            end if
            if (cl_sh > 0.22_dp) then
              out_c = nint(real(out_c, dp) * (1.0_dp - 0.18_dp * (cl_sh - 0.22_dp) * sun_day))
            end if
            cl_a = min(0.72_dp, 0.70_dp * smoothstep_dp(0.16_dp, 0.86_dp, cl_v))
            if (cl_a > 0.01_dp) then
              gl_val = (0.30_dp + 0.72_dp * sun_day) * (0.85_dp + 0.15_dp * sqrt(max(0.0_dp, z)))
              out_c(1) = min(255, nint(out_c(1) * (1.0_dp - cl_a) + (242.0_dp * gl_val + 26.0_dp * twi) * cl_a))
              out_c(2) = min(255, nint(out_c(2) * (1.0_dp - cl_a) + (246.0_dp * gl_val + 14.0_dp * twi) * cl_a))
              out_c(3) = min(255, nint(out_c(3) * (1.0_dp - cl_a) + (252.0_dp * gl_val) * cl_a))
            end if
            jet_a = 0.28_dp * smoothstep_dp(0.46_dp, 0.94_dp, wf)
            if (jet_a > 0.01_dp) then
              ! Luminous ice-cyan / pale-gold high-altitude jet streaks (never muddies blue ocean).
              out_c(1) = min(255, nint(out_c(1) + (195.0_dp + 0.20_dp * w_rgb(1)) * (0.45_dp + 0.55_dp * sun_day) * jet_a))
              out_c(2) = min(255, nint(out_c(2) + (215.0_dp + 0.15_dp * w_rgb(2)) * (0.45_dp + 0.55_dp * sun_day) * jet_a))
              out_c(3) = min(255, nint(out_c(3) + (235.0_dp + 0.10_dp * w_rgb(3)) * (0.45_dp + 0.55_dp * sun_day) * jet_a))
            end if
          else if (sim%layer == EARTH_LAYER_CLOUDS) then
            ! NASA Visible Earth cloud deck over sunlit Blue Marble topography.
            cl_sh = real(sample_global_sp(sim%clouds, sim%nlon, sim%nlat, fi + 1.1_dp * sh_di, fj + 1.1_dp * sh_dj), dp)
            if (cl_sh > 0.18_dp) then
              out_c = nint(real(out_c, dp) * (1.0_dp - 0.24_dp * (cl_sh - 0.18_dp) * sun_day))
            end if
            cl_a = min(0.92_dp, 0.92_dp * smoothstep_dp(0.10_dp, 0.85_dp, wf))
            gl_val = (0.28_dp + 0.74_dp * sun_day) * (0.85_dp + 0.15_dp * sqrt(max(0.0_dp, z)))
            out_c(1) = min(255, nint(out_c(1) * (1.0_dp - cl_a) + (244.0_dp * gl_val + 28.0_dp * twi) * cl_a))
            out_c(2) = min(255, nint(out_c(2) * (1.0_dp - cl_a) + (248.0_dp * gl_val + 14.0_dp * twi) * cl_a))
            out_c(3) = min(255, nint(out_c(3) * (1.0_dp - cl_a) + (254.0_dp * gl_val) * cl_a))
          else if (sim%layer == EARTH_LAYER_TEMP .or. sim%layer == EARTH_LAYER_VORT) then
            ! Semi-transparent scientific layer keeping oceans and mountain relief legible underneath.
            gl_val = 0.54_dp
            out_c(1) = min(255, nint(out_c(1) * (1.0_dp - gl_val) + w_rgb(1) * shade * gl_val))
            out_c(2) = min(255, nint(out_c(2) * (1.0_dp - gl_val) + w_rgb(2) * shade * gl_val))
            out_c(3) = min(255, nint(out_c(3) * (1.0_dp - gl_val) + w_rgb(3) * shade * gl_val))
          end if

          ! Optional spherical cos(lat)-aware wind LIC texture overlay (--lic / live 'f').
          if (sim%show_lic .and. sim%layer /= EARTH_LAYER_DATA) then
            lic_v = earth_wind_lic(sim, lon_d, lat_d)
            if (lic_v > 0.01_dp) then
              out_c(1) = min(255, out_c(1) + nint(lic_v * (68.0_dp + 44.0_dp * wf)))
              out_c(2) = min(255, out_c(2) + nint(lic_v * (98.0_dp + 38.0_dp * wf)))
              out_c(3) = min(255, out_c(3) + nint(lic_v * (112.0_dp + 24.0_dp * wf)))
            end if
          end if

          ! Realistic population-corridor nightside city lights occluded by clouds.
          if (sim%layer /= EARTH_LAYER_DATA .and. on_land .and. sun_day < 0.26_dp .and. &
              abs(lat_d) < 62.0_dp .and. elev_v < 1100.0_dp) then
            city_pop = earth_city_density(lon_d, lat_d)
            if (city_pop > 0.04_dp) then
              city_n = fbm3_dp(ex * 30.0_dp + 3.1_dp, ey * 30.0_dp - 1.7_dp, ez * 30.0_dp + 0.8_dp, 3)
              city_f = fbm3_dp(ex * 96.0_dp - 0.5_dp, ey * 96.0_dp + 2.4_dp, ez * 96.0_dp - 1.9_dp, 2)
              night_k = (1.0_dp - sun_day / 0.26_dp) * (1.0_dp - cl_a)**2
              city_w = min(1.0_dp, city_pop * (0.35_dp + 1.15_dp * smoothstep_dp(0.36_dp, 0.78_dp, city_n)) * &
                       (0.45_dp + 0.85_dp * smoothstep_dp(0.42_dp, 0.82_dp, city_f))) * &
                       (1.0_dp - 0.50_dp * smoothstep_dp(250.0_dp, 1100.0_dp, elev_v)) * night_k
              if (city_w > 0.01_dp) then
                out_c(1) = min(255, out_c(1) + nint(215.0_dp * city_w))
                out_c(2) = min(255, out_c(2) + nint(156.0_dp * city_w))
                out_c(3) = min(255, out_c(3) + nint( 62.0_dp * city_w))
              end if
            end if
          end if

          ! Faint ocean-only graticule (never clutters continents; no wireframe coastline outline!).
          if (sim%show_lic .and. sim%layer /= EARTH_LAYER_DATA) then
          lic_v = earth_wind_lic(sim, lon_d, lat_d)
          if (lic_v > 0.01_dp) then
            out_c(1) = min(255, out_c(1) + nint(lic_v * (68.0_dp + 44.0_dp * wf)))
            out_c(2) = min(255, out_c(2) + nint(lic_v * (98.0_dp + 38.0_dp * wf)))
            out_c(3) = min(255, out_c(3) + nint(lic_v * (112.0_dp + 24.0_dp * wf)))
          end if
        end if

        if (on_grid .and. (.not. on_land)) out_c = min(255, out_c + [6, 10, 16])

          ! Day-weighted sapphire Rayleigh rim + subtle warm amber-coral twilight horizon.
          limb = (1.0_dp - z) * (1.0_dp - z) * (1.0_dp - z)
          out_c(1) = min(255, out_c(1) + nint(limb * (34.0_dp * (0.14_dp + 0.86_dp * sun_day) + 46.0_dp * twi)))
          out_c(2) = min(255, out_c(2) + nint(limb * (96.0_dp * (0.14_dp + 0.86_dp * sun_day) + 20.0_dp * twi)))
          out_c(3) = min(255, out_c(3) + nint(limb * (186.0_dp * (0.14_dp + 0.86_dp * sun_day))))

          if (sim%layer == EARTH_LAYER_DATA .and. sim%has_ext_data) then
            call dataset_pixel(w_rgb, sim%ext_covered(ii, jj), on_coast, on_grid, px, py, out_c)
          else if (sim%has_hurdat) then
            call apply_hurdat_visuals(sim, lon_d, lat_d, ex, ey, ez, &
                 hd_cphi, hd_ux, hd_uy, hd_uz, sun_day, z, out_c)
          else if (sim%n_disasters > 0) then
            call apply_disaster_visuals(sim, lon_d, lat_d, ex, ey, ez, dis_ux, dis_uy, dis_uz, &
                 on_land, on_coast, sun_day, out_c)
          end if

          if (disp_profile == DISPLAY_LCD) then
            ! BT.1886-inspired lifted shadow toe via O(1) precomputed LUT.
            out_c(1) = LCD_LUT(max(0, min(255, out_c(1))))
            out_c(2) = LCD_LUT(max(0, min(255, out_c(2))))
            out_c(3) = LCD_LUT(max(0, min(255, out_c(3))))
          else if (disp_profile == DISPLAY_VECTOR) then
            ! Tektronix green phosphor filament accent on coastlines, graticule, and limb.
            if (on_coast .or. on_grid .or. limb > 0.35_dp) then
              out_c(1) = min(255, nint(real(out_c(1), dp) * 0.55_dp + 30.0_dp))
              out_c(2) = min(255, nint(real(out_c(2), dp) * 1.18_dp + 55.0_dp))
              out_c(3) = min(255, nint(real(out_c(3), dp) * 0.72_dp + 20.0_dp))
            else
              out_c(1) = nint(real(out_c(1), dp) * 0.45_dp)
              out_c(2) = nint(real(out_c(2), dp) * 0.80_dp)
              out_c(3) = nint(real(out_c(3), dp) * 0.55_dp)
            end if
          else if (disp_profile == DISPLAY_CRT) then
            ! Subtle radial electron-deflection vignette + faceplate phosphor floor.
            out_c = min(255, nint((4.0_dp + 0.985_dp * real(out_c, dp)) * &
                 max(0.78_dp, 1.0_dp - 0.14_dp * (r2 / max(1.0_dp, 1.15_dp)))))
          end if

          if (cov < 0.995_dp) then
            out_c = nint(cov * real(out_c, dp) + (1.0_dp - cov) * real(sp_c, dp))
          end if
          rgb(:, px, py) = max(0, min(255, nint(real(out_c, dp) * scan_f)))
        end if
      end do

      ! Project Saffir-Simpson color-coded NOAA HURDAT2 Best Track curve onto globe.
      if (sim%has_hurdat .and. sim%layer /= EARTH_LAYER_DATA) then
        call render_hurdat_track_globe(sim, rgb, out_w, out_h, cx, cy, rad, inv_rad, pasp, lam0, sp0, cp0)
      end if
      if (sim%has_events .and. sim%n_events > 0) then
        call render_events_globe(sim, rgb, out_w, out_h, cx, cy, rad, inv_rad, pasp, lam0, sp0, cp0)
      end if

      ! Project 960 curved 5-point wind-speed-colored ribbons onto front hemisphere.
      if (sim%show_drifters .and. sim%layer /= EARTH_LAYER_DATA) then
        max_jump2 = max(900, int((0.18_dp * rad)**2))
        dr_rad = merge(1, 0, out_h >= 900)
        do k = 1, N_DRIFTERS
          call earth_ribbon_rgb(real(sim%d_spd(k), dp), rcol)
          do seg = 1, DRIFTER_TRAIL - 1
            c_lat = sim%d_tlat(seg, k) * DEG2RAD
            c_lon = sim%d_tlon(seg, k) * DEG2RAD - lam0
            d_vis = sp0 * sin(c_lat) + cp0 * cos(c_lat) * cos(c_lon)
            if (d_vis <= 0.06_dp) cycle
            s_lat = sim%d_tlat(seg + 1, k) * DEG2RAD
            s_lon = sim%d_tlon(seg + 1, k) * DEG2RAD - lam0
            if (sp0 * sin(s_lat) + cp0 * cos(s_lat) * cos(s_lon) <= 0.04_dp) cycle
            x_p = cos(c_lat) * sin(c_lon)
            y_p = cp0 * sin(c_lat) - sp0 * cos(c_lat) * cos(c_lon)
            vx  = cos(s_lat) * sin(s_lon)
            vy  = cp0 * sin(s_lat) - sp0 * cos(s_lat) * cos(s_lon)
            x1 = nint(cx + x_p * rad / pasp)
            y1 = nint(cy - y_p * rad)
            x0 = nint(cx + vx  * rad / pasp)
            y0 = nint(cy - vy  * rad)
            dx = x1 - x0
            dy = y1 - y0
            if (dx * dx + dy * dy > max_jump2) cycle
            if (dx == 0 .and. dy == 0 .and. seg > 1) cycle
            seg_w = real(DRIFTER_TRAIL - seg, dp) / real(DRIFTER_TRAIL - 1, dp)
            nsteps = max(1, max(abs(dx), abs(dy)))
            do s = 0, nsteps
              px = x0 + (dx * s) / nsteps
              py = y0 + (dy * s) / nsteps
              d_r2 = ((real(px, dp) - cx) * pasp * inv_rad)**2 + ((cy - real(py, dp)) * inv_rad)**2
              if (d_r2 > 0.995_dp) cycle
              vz = (0.30_dp + 0.70_dp * seg_w) * (0.65_dp + 0.35_dp * real(s, dp) / real(nsteps, dp))
              do oy = -dr_rad, dr_rad
                do ox = -dr_rad, dr_rad
                  if (px + ox >= 1 .and. px + ox <= out_w .and. py + oy >= 1 .and. py + oy <= out_h) then
                    gl_val = merge(0.68_dp * vz, 0.22_dp * vz, ox == 0 .and. oy == 0)
                    rgb(1, px + ox, py + oy) = min(255, nint((1.0_dp - gl_val) * rgb(1, px + ox, py + oy) + gl_val * rcol(1)))
                    rgb(2, px + ox, py + oy) = min(255, nint((1.0_dp - gl_val) * rgb(2, px + ox, py + oy) + gl_val * rcol(2)))
                    rgb(3, px + ox, py + oy) = min(255, nint((1.0_dp - gl_val) * rgb(3, px + ox, py + oy) + gl_val * rcol(3)))
                  end if
                end do
              end do
            end do
          end do
        end do
      end if

      ! Optional click-to-inspect glowing crosshair reticle on globe.
      if (sim%has_probe) then
        c_lat = sim%probe_lat_deg * DEG2RAD
        c_lon = sim%probe_lon_deg * DEG2RAD - lam0
        d_vis = sp0 * sin(c_lat) + cp0 * cos(c_lat) * cos(c_lon)
        if (d_vis > 0.02_dp) then
          x_p = cos(c_lat) * sin(c_lon)
          y_p = cp0 * sin(c_lat) - sp0 * cos(c_lat) * cos(c_lon)
          call draw_probe_reticle(rgb, out_w, out_h, nint(cx + x_p * rad / pasp), nint(cy - y_p * rad))
        end if
      end if

    else
      ! 2D Equirectangular World Map (full globe at zoom=1, centered regional window when zoomed).
      call map_view_bounds(sim, map_lon0, map_lat1, map_lon_sp, map_lat_sp)
      map_wraps = (map_lon_sp >= 359.5_dp)
      if (hi_res) then
        cache_hit = sim%hc_valid .and. sim%hc_proj == EARTH_PROJ_MAP .and. &
             sim%hc_w == out_w .and. sim%hc_h == out_h .and. &
             abs(sim%hc_lon - map_lon0) < 1.0e-6_dp .and. &
             abs(sim%hc_lat - map_lat1) < 1.0e-6_dp .and. &
             abs(sim%hc_zoom - zoom_v) < 1.0e-6_dp
        if (.not. cache_hit) then
          if (allocated(sim%hc_land)) then
            if (size(sim%hc_land, 1) /= out_w .or. size(sim%hc_land, 2) /= out_h) then
              deallocate(sim%hc_land, sim%hc_elev)
            end if
          end if
          if (.not. allocated(sim%hc_land)) allocate(sim%hc_land(out_w, out_h), sim%hc_elev(out_w, out_h))
          do concurrent (py = 1:out_h, px = 1:out_w) local(lat_d, lon_d)
            lat_d = map_lat1 - (real(py, dp) - 0.5_dp) * map_lat_sp / real(out_h, dp)
            lon_d = wrap_lon(map_lon0 + (real(px, dp) - 0.5_dp) * map_lon_sp / real(out_w, dp))
            sim%hc_land(px, py) = earth_is_land_deg(lon_d, lat_d)
          end do

          r1_x  = max(1, nint(1.4_dp * real(out_w, dp) / map_lon_sp))
          r1_y  = max(1, nint(1.4_dp * real(out_h, dp) / map_lat_sp))
          r1d_x = max(1, nint(1.0_dp * real(out_w, dp) / map_lon_sp))
          r1d_y = max(1, nint(1.0_dp * real(out_h, dp) / map_lat_sp))
          r2_x  = max(2, nint(3.8_dp * real(out_w, dp) / map_lon_sp))
          r2_y  = max(2, nint(3.6_dp * real(out_h, dp) / map_lat_sp))
          r2d_x = max(2, nint(2.7_dp * real(out_w, dp) / map_lon_sp))
          r2d_y = max(2, nint(2.5_dp * real(out_h, dp) / map_lat_sp))

          do concurrent (py = 1:out_h, px = 1:out_w) &
               local(lat_d, lon_d, shelf_v, h1, h2, &
                     p_p1, p_m1, q_p1, q_m1, p_p1d, p_m1d, q_p1d, q_m1d, &
                     p_p2, p_m2, q_p2, q_m2, p_p2d, p_m2d, q_p2d, q_m2d)
            lat_d = map_lat1 - (real(py, dp) - 0.5_dp) * map_lat_sp / real(out_h, dp)
            lon_d = wrap_lon(map_lon0 + (real(px, dp) - 0.5_dp) * map_lon_sp / real(out_w, dp))
            if (sim%hc_land(px, py)) then
              sim%hc_elev(px, py) = real(earth_elevation_m(lon_d, lat_d, .true.), sp)
            else
              if (map_wraps) then
                p_p1  = modulo(px + r1_x  - 1, out_w) + 1; p_m1  = modulo(px - r1_x  - 1, out_w) + 1
                p_p1d = modulo(px + r1d_x - 1, out_w) + 1; p_m1d = modulo(px - r1d_x - 1, out_w) + 1
                p_p2  = modulo(px + r2_x  - 1, out_w) + 1; p_m2  = modulo(px - r2_x  - 1, out_w) + 1
                p_p2d = modulo(px + r2d_x - 1, out_w) + 1; p_m2d = modulo(px - r2d_x - 1, out_w) + 1
              else
                p_p1  = min(out_w, px + r1_x);  p_m1  = max(1, px - r1_x)
                p_p1d = min(out_w, px + r1d_x); p_m1d = max(1, px - r1d_x)
                p_p2  = min(out_w, px + r2_x);  p_m2  = max(1, px - r2_x)
                p_p2d = min(out_w, px + r2d_x); p_m2d = max(1, px - r2d_x)
              end if
              q_p1  = min(out_h, py + r1_y);  q_m1  = max(1, py - r1_y)
              q_p1d = min(out_h, py + r1d_y); q_m1d = max(1, py - r1d_y)
              q_p2  = min(out_h, py + r2_y);  q_m2  = max(1, py - r2_y)
              q_p2d = min(out_h, py + r2d_y); q_m2d = max(1, py - r2d_y)
              h1 = merge(1, 0, sim%hc_land(p_p1, py))    + merge(1, 0, sim%hc_land(p_m1, py)) + &
                   merge(1, 0, sim%hc_land(px, q_p1))    + merge(1, 0, sim%hc_land(px, q_m1)) + &
                   merge(1, 0, sim%hc_land(p_p1d, q_p1d)) + merge(1, 0, sim%hc_land(p_m1d, q_p1d)) + &
                   merge(1, 0, sim%hc_land(p_p1d, q_m1d)) + merge(1, 0, sim%hc_land(p_m1d, q_m1d))
              h2 = merge(1, 0, sim%hc_land(p_p2, py))    + merge(1, 0, sim%hc_land(p_m2, py)) + &
                   merge(1, 0, sim%hc_land(px, q_p2))    + merge(1, 0, sim%hc_land(px, q_m2)) + &
                   merge(1, 0, sim%hc_land(p_p2d, q_p2d)) + merge(1, 0, sim%hc_land(p_m2d, q_p2d)) + &
                   merge(1, 0, sim%hc_land(p_p2d, q_m2d)) + merge(1, 0, sim%hc_land(p_m2d, q_m2d))
              shelf_v = min(1.0_dp, 0.14_dp * real(h1, dp) + 0.06_dp * real(h2, dp))
              sim%hc_elev(px, py) = real(earth_elevation_m(lon_d, lat_d, .false., shelf_in=shelf_v), sp)
            end if
          end do
          sim%hc_valid = .true.; sim%hc_proj = EARTH_PROJ_MAP
          sim%hc_w = out_w; sim%hc_h = out_h
          sim%hc_lon = map_lon0; sim%hc_lat = map_lat1
          sim%hc_zoom = zoom_v; sim%hc_pasp = pasp
        end if
      end if

      do concurrent (py = 1:out_h, px = 1:out_w) &
           local(lat_d, lat_r, clat, slat, inv_clat, fj, jj, scan_f, lon_d, lon_r, ex, ey, ez, &
                 fi, ii, p_m1, p_p1, on_land, on_coast, on_grid, elev_v, base_rgb, gx_h, gy_h, &
                 wf, kidx, w_rgb, sun_dot, sun_day, twi, sun_e, sun_n, sh_di, sh_dj, &
                 hill_s, shade, out_c, cl_v, cl_sh, cl_a, gl_val, jet_a, lic_v)
        lat_d = map_lat1 - (real(py, dp) - 0.5_dp) * map_lat_sp / real(out_h, dp)
        lat_r = lat_d * DEG2RAD
        clat = cos(lat_r)
        slat = sin(lat_r)
        fj = (90.0_dp - lat_d) / 180.0_dp * real(sim%nlat, dp) + 0.5_dp
        jj = max(1, min(sim%nlat, nint(fj)))
        scan_f = 1.0_dp
        if (disp_profile == DISPLAY_CRT .and. mod(py, 2) == 0) scan_f = 0.86_dp
        lon_d = wrap_lon(map_lon0 + (real(px, dp) - 0.5_dp) * map_lon_sp / real(out_w, dp))
        lon_r = lon_d * DEG2RAD
        ex = clat * cos(lon_r); ey = clat * sin(lon_r); ez = slat
        fi = (lon_d + 180.0_dp) / 360.0_dp * real(sim%nlon, dp) + 0.5_dp
        ii = modulo(nint(fi) - 1, sim%nlon) + 1

        if (hi_res) then
          if (map_wraps) then
            p_m1 = merge(out_w, px - 1, px == 1)
            p_p1 = merge(1, px + 1, px == out_w)
          else
            p_m1 = max(1, px - 1)
            p_p1 = min(out_w, px + 1)
          end if
          on_land = sim%hc_land(px, py)
          on_coast = on_land .and. ( &
               (.not. sim%hc_land(p_m1, py)) .or. &
               (.not. sim%hc_land(p_p1, py)) .or. &
               (.not. sim%hc_land(px, max(1, py - 1))) .or. &
               (.not. sim%hc_land(px, min(out_h, py + 1))) )
          elev_v = real(sim%hc_elev(px, py), dp)
          call earth_surface_rgb(lon_d, lat_d, on_land, elev_v, base_rgb)
          if (on_land) then
            gx_h = real(max(0.0_sp, sim%hc_elev(p_p1, py)) - &
                        max(0.0_sp, sim%hc_elev(p_m1, py)), dp)
            gy_h = real(max(0.0_sp, sim%hc_elev(px, max(1, py - 1))) - &
                        max(0.0_sp, sim%hc_elev(px, min(out_h, py + 1))), dp)
          else
            gx_h = real(min(0.0_sp, sim%hc_elev(p_p1, py)) - &
                        min(0.0_sp, sim%hc_elev(p_m1, py)), dp)
            gy_h = real(min(0.0_sp, sim%hc_elev(px, max(1, py - 1))) - &
                        min(0.0_sp, sim%hc_elev(px, min(out_h, py + 1))), dp)
          end if
        else
          on_land  = sim%land(ii, jj)
          on_coast = sim%coast(ii, jj)
          base_rgb = sim%surf_rgb(:, ii, jj)
          gx_h = real(sim%dh_e(ii, jj), dp)
          gy_h = real(sim%dh_n(ii, jj), dp)
        end if
        on_grid  = .false.
        if (sim%show_grid) then
          if (abs(modulo(lat_d + 90.0_dp + 1.0_dp, 30.0_dp) - 1.0_dp) < 0.55_dp .or. &
              (abs(lat_d) <= 75.0_dp .and. abs(modulo(lon_d + 180.0_dp + 1.0_dp, 30.0_dp) - 1.0_dp) < 0.55_dp)) then
            on_grid = .true.
          end if
        end if

        wf = sample_active_layer(sim, fi, fj)
        kidx = max(0, min(LUT_SIZE - 1, nint(wf * real(LUT_SIZE - 1, dp))))
        w_rgb = lut%rgb(:, kidx)

        sun_dot = ex * sun_ux + ey * sun_uy + ez * sun_uz
        sun_day = smoothstep_dp(-0.20_dp, 0.28_dp, sun_dot)
        twi     = exp(-((sun_dot + 0.02_dp) / 0.16_dp)**2)
        if (clat > 1.0e-9_dp) then
          inv_clat = 1.0_dp / clat
          sun_e = -(ey * sun_ux - ex * sun_uy) * inv_clat
          sun_n = -ez * (ex * sun_ux + ey * sun_uy) * inv_clat + clat * sun_uz
        else
          sun_e = 0.0_dp
          sun_n = 0.0_dp
        end if
        hill_s  = 1.0_dp
        if (on_land) then
          hill_s = max(0.66_dp, min(1.30_dp, 1.0_dp - (gx_h * 0.72_dp - gy_h * 0.68_dp) * 0.00042_dp))
        else
          hill_s = 1.0_dp - (gx_h * 0.72_dp - gy_h * 0.68_dp) * 0.00010_dp * &
                   smoothstep_dp(-2400.0_dp, -3600.0_dp, elev_v)
          hill_s = max(0.90_dp, min(1.12_dp, hill_s))
        end if
        shade = (0.58_dp + 0.48_dp * sun_day) * hill_s

        out_c(1) = min(255, nint(real(base_rgb(1), dp) * shade + 12.0_dp * twi))
        out_c(2) = min(255, nint(real(base_rgb(2), dp) * shade +  5.0_dp * twi))
        out_c(3) = min(255, nint(real(base_rgb(3), dp) * shade))

        sh_di =  sun_e / max(0.30_dp, clat) * sh_lon_s
        sh_dj = -sun_n * sh_lat_s

        if (sim%layer == EARTH_LAYER_WIND) then
          cl_v  = real(sample_global_sp(sim%clouds, sim%nlon, sim%nlat, fi, fj), dp)
          cl_sh = real(sample_global_sp(sim%clouds, sim%nlon, sim%nlat, fi + sh_di, fj + sh_dj), dp)
          if (cl_sh > 0.22_dp) then
            out_c = nint(real(out_c, dp) * (1.0_dp - 0.16_dp * (cl_sh - 0.22_dp) * sun_day))
          end if
          cl_a  = min(0.60_dp, 0.58_dp * smoothstep_dp(0.20_dp, 0.88_dp, cl_v))
          if (cl_a > 0.01_dp) then
            gl_val = 0.62_dp + 0.38_dp * sun_day
            out_c(1) = min(255, nint(out_c(1) * (1.0_dp - cl_a) + 242.0_dp * gl_val * cl_a))
            out_c(2) = min(255, nint(out_c(2) * (1.0_dp - cl_a) + 246.0_dp * gl_val * cl_a))
            out_c(3) = min(255, nint(out_c(3) * (1.0_dp - cl_a) + 252.0_dp * gl_val * cl_a))
          end if
          jet_a = 0.26_dp * smoothstep_dp(0.46_dp, 0.94_dp, wf)
          if (jet_a > 0.01_dp) then
            out_c(1) = min(255, nint(out_c(1) + 210.0_dp * (0.60_dp + 0.40_dp * sun_day) * jet_a))
            out_c(2) = min(255, nint(out_c(2) + 225.0_dp * (0.60_dp + 0.40_dp * sun_day) * jet_a))
            out_c(3) = min(255, nint(out_c(3) + 242.0_dp * (0.60_dp + 0.40_dp * sun_day) * jet_a))
          end if
        else if (sim%layer == EARTH_LAYER_CLOUDS) then
          cl_sh = real(sample_global_sp(sim%clouds, sim%nlon, sim%nlat, fi + 1.1_dp * sh_di, fj + 1.1_dp * sh_dj), dp)
          if (cl_sh > 0.18_dp) then
            out_c = nint(real(out_c, dp) * (1.0_dp - 0.22_dp * (cl_sh - 0.18_dp) * sun_day))
          end if
          cl_a = min(0.90_dp, 0.90_dp * smoothstep_dp(0.10_dp, 0.85_dp, wf))
          gl_val = 0.60_dp + 0.40_dp * sun_day
          out_c(1) = min(255, nint(out_c(1) * (1.0_dp - cl_a) + 244.0_dp * gl_val * cl_a))
          out_c(2) = min(255, nint(out_c(2) * (1.0_dp - cl_a) + 248.0_dp * gl_val * cl_a))
          out_c(3) = min(255, nint(out_c(3) * (1.0_dp - cl_a) + 254.0_dp * gl_val * cl_a))
        else if (sim%layer == EARTH_LAYER_TEMP .or. sim%layer == EARTH_LAYER_VORT) then
          gl_val = 0.54_dp
          out_c(1) = min(255, nint(out_c(1) * (1.0_dp - gl_val) + w_rgb(1) * shade * gl_val))
          out_c(2) = min(255, nint(out_c(2) * (1.0_dp - gl_val) + w_rgb(2) * shade * gl_val))
          out_c(3) = min(255, nint(out_c(3) * (1.0_dp - gl_val) + w_rgb(3) * shade * gl_val))
        end if

        if (sim%show_lic .and. sim%layer /= EARTH_LAYER_DATA) then
          lic_v = earth_wind_lic(sim, lon_d, lat_d)
          if (lic_v > 0.01_dp) then
            out_c(1) = min(255, out_c(1) + nint(lic_v * (68.0_dp + 44.0_dp * wf)))
            out_c(2) = min(255, out_c(2) + nint(lic_v * (98.0_dp + 38.0_dp * wf)))
            out_c(3) = min(255, out_c(3) + nint(lic_v * (112.0_dp + 24.0_dp * wf)))
          end if
        end if

        if (on_grid .and. (.not. on_land)) out_c = min(255, out_c + [6, 10, 16])
        if (sim%layer == EARTH_LAYER_DATA .and. sim%has_ext_data) then
          call dataset_pixel(w_rgb, sim%ext_covered(ii, jj), on_coast, on_grid, px, py, out_c)
        else if (sim%has_hurdat) then
          call apply_hurdat_visuals(sim, lon_d, lat_d, ex, ey, ez, &
               hd_cphi, hd_ux, hd_uy, hd_uz, sun_day, 1.0_dp, out_c)
        else if (sim%n_disasters > 0) then
          call apply_disaster_visuals(sim, lon_d, lat_d, ex, ey, ez, dis_ux, dis_uy, dis_uz, &
               on_land, on_coast, sun_day, out_c)
        end if
        if (disp_profile == DISPLAY_LCD) then
          ! BT.1886-inspired lifted shadow toe via O(1) precomputed LUT.
          out_c(1) = LCD_LUT(max(0, min(255, out_c(1))))
          out_c(2) = LCD_LUT(max(0, min(255, out_c(2))))
          out_c(3) = LCD_LUT(max(0, min(255, out_c(3))))
        else if (disp_profile == DISPLAY_VECTOR) then
          ! Tektronix green phosphor filament accent on coastlines and graticule.
          if (on_coast .or. on_grid) then
            out_c(1) = min(255, nint(real(out_c(1), dp) * 0.55_dp + 30.0_dp))
            out_c(2) = min(255, nint(real(out_c(2), dp) * 1.18_dp + 55.0_dp))
            out_c(3) = min(255, nint(real(out_c(3), dp) * 0.72_dp + 20.0_dp))
          else
            out_c(1) = nint(real(out_c(1), dp) * 0.45_dp)
            out_c(2) = nint(real(out_c(2), dp) * 0.80_dp)
            out_c(3) = nint(real(out_c(3), dp) * 0.55_dp)
          end if
        else if (disp_profile == DISPLAY_CRT) then
          ! Subtle radial electron-deflection vignette + faceplate phosphor floor.
          out_c = min(255, nint((4.0_dp + 0.985_dp * real(out_c, dp)) * &
               max(0.78_dp, 1.0_dp - 0.10_dp * ( &
               (2.0_dp * real(px - 1, dp) / real(max(1, out_w - 1), dp) - 1.0_dp)**2 + &
               (2.0_dp * real(py - 1, dp) / real(max(1, out_h - 1), dp) - 1.0_dp)**2))))
        end if
        rgb(:, px, py) = max(0, min(255, nint(real(out_c, dp) * scan_f)))
      end do

      if (sim%has_hurdat .and. sim%layer /= EARTH_LAYER_DATA) then
        call render_hurdat_track_map(sim, rgb, out_w, out_h)
      end if
      if (sim%has_events .and. sim%n_events > 0) then
        call render_events_map(sim, rgb, out_w, out_h)
      end if

      if (sim%show_drifters .and. sim%layer /= EARTH_LAYER_DATA) then
        do k = 1, N_DRIFTERS
          call earth_ribbon_rgb(real(sim%d_spd(k), dp), rcol)
          do seg = 1, DRIFTER_TRAIL - 1
            dlon_m = modulo(sim%d_tlon(seg, k) - map_lon0, 360.0_dp)
            if (dlon_m > map_lon_sp .or. sim%d_tlat(seg, k) > map_lat1 .or. &
                sim%d_tlat(seg, k) < map_lat1 - map_lat_sp) cycle
            sx = dlon_m / map_lon_sp * real(out_w, dp)
            sy = (map_lat1 - sim%d_tlat(seg, k)) / map_lat_sp * real(out_h, dp)
            x1 = max(1, min(out_w, nint(sx)))
            y1 = max(1, min(out_h, nint(sy)))
            x0 = max(1, min(out_w, nint(modulo(sim%d_tlon(seg + 1, k) - map_lon0, 360.0_dp) / map_lon_sp * real(out_w, dp))))
            y0 = max(1, min(out_h, nint((map_lat1 - sim%d_tlat(seg + 1, k)) / map_lat_sp * real(out_h, dp))))
            dx = x1 - x0
            dy = y1 - y0
            if (abs(dx) > out_w / 4) cycle
            if (dx == 0 .and. dy == 0 .and. seg > 1) cycle
            seg_w = real(DRIFTER_TRAIL - seg, dp) / real(DRIFTER_TRAIL - 1, dp)
            nsteps = max(1, max(abs(dx), abs(dy)))
            do s = 0, nsteps
              px = x0 + (dx * s) / nsteps
              py = y0 + (dy * s) / nsteps
              if (px >= 1 .and. px <= out_w .and. py >= 1 .and. py <= out_h) then
                gl_val = 0.68_dp * (0.30_dp + 0.70_dp * seg_w) * (0.65_dp + 0.35_dp * real(s, dp) / real(nsteps, dp))
                rgb(1, px, py) = min(255, nint((1.0_dp - gl_val) * rgb(1, px, py) + gl_val * rcol(1)))
                rgb(2, px, py) = min(255, nint((1.0_dp - gl_val) * rgb(2, px, py) + gl_val * rcol(2)))
                rgb(3, px, py) = min(255, nint((1.0_dp - gl_val) * rgb(3, px, py) + gl_val * rcol(3)))
              end if
            end do
          end do
        end do
      end if

      if (sim%has_probe) then
        dlon_m = modulo(sim%probe_lon_deg - map_lon0, 360.0_dp)
        if (dlon_m <= map_lon_sp .and. sim%probe_lat_deg <= map_lat1 .and. &
            sim%probe_lat_deg >= map_lat1 - map_lat_sp) then
          x1 = max(1, min(out_w, nint(dlon_m / map_lon_sp * real(out_w, dp) + 0.5_dp)))
          y1 = max(1, min(out_h, nint((map_lat1 - sim%probe_lat_deg) / map_lat_sp * real(out_h, dp) + 0.5_dp)))
          call draw_probe_reticle(rgb, out_w, out_h, x1, y1)
        end if
      end if
    end if
  end subroutine earth_render_rgb

  !> Compute active 2D map viewport bounds (full world at zoom<=1.01, centered regional crop when zoomed).
  pure subroutine map_view_bounds(sim, lon_min, lat_max, lon_span, lat_span)
    type(earth_sim_t), intent(in) :: sim
    real(dp), intent(out) :: lon_min, lat_max, lon_span, lat_span
    real(dp) :: zv, lat_c

    zv = max(0.6_dp, min(3.5_dp, sim%cam_zoom))
    if (zv <= 1.01_dp) then
      lon_span = 360.0_dp
      lat_span = 180.0_dp
      lon_min  = -180.0_dp
      lat_max  = 90.0_dp
    else
      lon_span = 360.0_dp / zv
      lat_span = 180.0_dp / zv
      lat_c = max(-90.0_dp + 0.5_dp * lat_span, min(90.0_dp - 0.5_dp * lat_span, sim%cam_lat_deg))
      lon_min = sim%cam_lon_deg - 0.5_dp * lon_span
      lat_max = lat_c + 0.5_dp * lat_span
    end if
  end subroutine map_view_bounds

  !> Invert a screen pixel (px, py) in [1..out_w, 1..out_h] back to geographic (lon_deg, lat_deg).
  !> Matches earth_render_rgb exact orthographic globe / zoomed equirectangular map geometry.
  pure subroutine earth_screen_to_latlon(sim, px, py, out_w, out_h, lon_deg, lat_deg, hit, pixel_aspect)
    type(earth_sim_t), intent(in) :: sim
    integer, intent(in) :: px, py, out_w, out_h
    real(dp), intent(out) :: lon_deg, lat_deg
    logical, intent(out) :: hit
    real(dp), intent(in), optional :: pixel_aspect
    real(dp) :: pasp, zv, cx, cy, rad, xn, yn, r2, z, lam0, phi0, sp0, cp0, denom_l
    real(dp) :: lon0, lat1, lon_sp, lat_sp

    lon_deg = 0.0_dp; lat_deg = 0.0_dp; hit = .false.
    if (out_w < 2 .or. out_h < 2 .or. px < 1 .or. px > out_w .or. py < 1 .or. py > out_h) return
    pasp = 1.0_dp
    if (present(pixel_aspect)) pasp = max(0.3_dp, min(3.0_dp, pixel_aspect))
    zv = max(0.6_dp, min(3.5_dp, sim%cam_zoom))

    if (sim%proj == EARTH_PROJ_GLOBE) then
      cx = 0.5_dp * real(out_w + 1, dp)
      cy = 0.5_dp * real(out_h + 1, dp)
      rad = 0.455_dp * zv * min(real(out_w, dp) * pasp, real(out_h, dp))
      xn = (real(px, dp) - cx) * pasp / max(1.0_dp, rad)
      yn = (cy - real(py, dp)) / max(1.0_dp, rad)
      r2 = xn * xn + yn * yn
      if (r2 > 1.0_dp) return
      z = sqrt(max(0.0_dp, 1.0_dp - r2))
      lam0 = sim%cam_lon_deg * DEG2RAD
      phi0 = sim%cam_lat_deg * DEG2RAD
      sp0 = sin(phi0); cp0 = cos(phi0)
      lat_deg = asin(max(-1.0_dp, min(1.0_dp, z * sp0 + yn * cp0))) * RAD2DEG
      denom_l = z * cp0 - yn * sp0
      if (abs(xn) + abs(denom_l) > 1.0e-12_dp) then
        lon_deg = wrap_lon((lam0 + atan2(xn, denom_l)) * RAD2DEG)
      else
        lon_deg = wrap_lon(sim%cam_lon_deg)
      end if
      hit = .true.
    else
      call map_view_bounds(sim, lon0, lat1, lon_sp, lat_sp)
      lat_deg = max(-90.0_dp, min(90.0_dp, lat1 - (real(py, dp) - 0.5_dp) * lat_sp / real(out_h, dp)))
      lon_deg = wrap_lon(lon0 + (real(px, dp) - 0.5_dp) * lon_sp / real(out_w, dp))
      hit = .true.
    end if
  end subroutine earth_screen_to_latlon

  !> Sample bilinear atmospheric and topographic telemetry at any geographic (lon_deg, lat_deg).
  pure subroutine earth_probe_point(sim, lon_deg, lat_deg, pr)
    type(earth_sim_t), intent(in) :: sim
    real(dp), intent(in) :: lon_deg, lat_deg
    type(earth_probe_t), intent(out) :: pr
    real(dp) :: lon_w, lat_c, fi, fj

    pr%valid = .false.
    if (sim%nlon < 4 .or. sim%nlat < 4) return
    lon_w = wrap_lon(lon_deg)
    lat_c = max(-90.0_dp, min(90.0_dp, lat_deg))
    fi = (lon_w + 180.0_dp) / 360.0_dp * real(sim%nlon, dp) + 0.5_dp
    fj = (90.0_dp - lat_c) / 180.0_dp * real(sim%nlat, dp) + 0.5_dp
    pr%valid = .true.
    pr%lon_deg = lon_w
    pr%lat_deg = lat_c
    pr%on_land = earth_is_land_deg(lon_w, lat_c)
    pr%elev_m  = earth_elevation_m(lon_w, lat_c, pr%on_land)
    pr%u_ms    = real(sample_global_sp(sim%u_ms, sim%nlon, sim%nlat, fi, fj), dp)
    pr%v_ms    = real(sample_global_sp(sim%v_ms, sim%nlon, sim%nlat, fi, fj), dp)
    pr%speed_ms = hypot(pr%u_ms, pr%v_ms)
    pr%temp_c  = real(sample_global_sp(sim%temp_c, sim%nlon, sim%nlat, fi, fj), dp)
    pr%cloud_frac = max(0.0_dp, min(1.0_dp, real(sample_global_sp(sim%clouds, sim%nlon, sim%nlat, fi, fj), dp)))
    pr%vort_s  = real(sample_global_sp(sim%vort, sim%nlon, sim%nlat, fi, fj), dp)
  end subroutine earth_probe_point

  !> Format an earth_probe_t into a compact single-line telemetry banner for the Earth HUD.
  pure function earth_format_probe(pr) result(s)
    type(earth_probe_t), intent(in) :: pr
    character(len=128) :: s
    character(len=1) :: ns, ew
    character(len=5) :: surf

    s = ''
    if (.not. pr%valid) return
    ns = merge('N', 'S', pr%lat_deg >= 0.0_dp)
    ew = merge('E', 'W', pr%lon_deg >= 0.0_dp)
    surf = merge('LAND ', 'OCEAN', pr%on_land)
    write(s, '(a,f5.1,a,1x,f6.1,a,1x,a,1x,i5,a,f5.1,a,f5.1,a,i3,a)') &
         'PROBE ', abs(pr%lat_deg), ns, abs(pr%lon_deg), ew, trim(surf), &
         nint(pr%elev_m), 'm  W=', pr%speed_ms, 'm/s  T=', pr%temp_c, 'C  Cld=', &
         nint(100.0_dp * pr%cloud_frac), '%'
  end function earth_format_probe

  !> Draw a crisp glowing amber-white open crosshair reticle at (cx, cy).
  pure subroutine draw_probe_reticle(rgb, out_w, out_h, cx_px, cy_px)
    integer, intent(in) :: out_w, out_h, cx_px, cy_px
    integer, intent(inout) :: rgb(3, out_w, out_h)
    integer :: d, px, py, arm

    arm = merge(7, 4, out_h >= 360)
    do d = -arm, arm
      if (abs(d) < 2) cycle
      px = cx_px + d
      if (px >= 1 .and. px <= out_w .and. cy_px >= 1 .and. cy_px <= out_h) then
        if (cy_px > 1) rgb(:, px, cy_px - 1) = rgb(:, px, cy_px - 1) / 3
        if (cy_px < out_h) rgb(:, px, cy_px + 1) = rgb(:, px, cy_px + 1) / 3
        rgb(:, px, cy_px) = [255, 224, 128]
      end if
      py = cy_px + d
      if (cx_px >= 1 .and. cx_px <= out_w .and. py >= 1 .and. py <= out_h) then
        if (cx_px > 1) rgb(:, cx_px - 1, py) = rgb(:, cx_px - 1, py) / 3
        if (cx_px < out_w) rgb(:, cx_px + 1, py) = rgb(:, cx_px + 1, py) / 3
        rgb(:, cx_px, py) = [255, 224, 128]
      end if
    end do
  end subroutine draw_probe_reticle

  !> Preserve the LUT scale independently of simulated illumination, land and clouds.
  pure subroutine dataset_pixel(color, covered, coast, grid, x, y, pixel)
    integer, intent(in) :: color(3), x, y
    logical, intent(in) :: covered, coast, grid
    integer, intent(out) :: pixel(3)

    pixel = color
    if (.not. covered) then
      pixel = merge([112, 125, 145], [37, 45, 60], modulo(x + y, 8) < 2)
    else if (coast) then
      pixel = (color + [205, 224, 247]) / 2
    else if (grid) then
      pixel = (7 * color + [150, 171, 202]) / 8
    end if
  end subroutine dataset_pixel

  !> Render scalar [0, 1] field for headless / plain-text accessibility summaries.
  subroutine earth_render_scalar(sim, field, out_w, out_h)
    type(earth_sim_t), intent(in) :: sim
    integer, intent(in) :: out_w, out_h
    real(sp), intent(out) :: field(out_w, out_h)
    integer :: px, py
    real(dp) :: fi, fj, lat_d, lon_d

    do py = 1, out_h
      lat_d = 90.0_dp - (real(py, dp) - 0.5_dp) * 180.0_dp / real(out_h, dp)
      fj = (90.0_dp - lat_d) / 180.0_dp * real(sim%nlat, dp) + 0.5_dp
      do px = 1, out_w
        lon_d = -180.0_dp + (real(px, dp) - 0.5_dp) * 360.0_dp / real(out_w, dp)
        fi = (lon_d + 180.0_dp) / 360.0_dp * real(sim%nlon, dp) + 0.5_dp
        field(px, py) = real(sample_active_layer(sim, fi, fj), sp)
      end do
    end do
  end subroutine earth_render_scalar

  !--- Internal atmospheric and geometric helpers -----------------------------

  subroutine earth_recompute_atmosphere(sim, init_clouds)
    type(earth_sim_t), intent(inout) :: sim
    logical, intent(in) :: init_clouds
    integer :: i, j, k
    real(dp) :: lon_d, lat_d, lon_r, lat_r, t_sec, u_rh, v_rh, z_rh
    real(dp) :: u_tot, v_tot, z_tot, trade_u, dlon, dlat, r2, s2, sig, env, vt
    real(dp) :: t_eq, land_b, jet_amp, t_anom, g_dist, r_wave, blast
    logical :: has_polar

    t_sec = sim%sim_hours * 3600.0_dp
    has_polar = .false.
    do k = 1, sim%n_disasters
      if (sim%disasters(k)%kind == EARTH_DIS_POLAR) has_polar = .true.
    end do
    jet_amp = merge(0.95_dp, 0.58_dp, has_polar)

    do concurrent (j = 1:sim%nlat, i = 1:sim%nlon) &
         local(lat_d, lat_r, trade_u, lon_d, lon_r, u_rh, v_rh, z_rh, &
               u_tot, v_tot, z_tot, k, dlon, dlat, r2, s2, sig, env, vt, &
               t_anom, g_dist, r_wave, blast, land_b, t_eq)
      lat_d = 90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)
      lat_r = lat_d * DEG2RAD
      ! Easterly tropical trade winds peaking around +/-14 deg latitude.
      trade_u = -11.5_dp * safe_exp_dp(-((abs(lat_d) - 13.0_dp) / 11.0_dp)**2)
      lon_d = -180.0_dp + (real(i, dp) - 0.5_dp) * 360.0_dp / real(sim%nlon, dp)
      lon_r = lon_d * DEG2RAD

      call earth_rh_wind(lon_r, lat_r, t_sec, u_rh, v_rh)
      z_rh = earth_rh_vorticity(lon_r, lat_r, t_sec)

      ! Blend Rossby-Haurwitz jet + trade winds (amplified during Polar Vortex Collapse).
      u_tot = jet_amp * u_rh + trade_u
      v_tot = jet_amp * v_rh
      z_tot = jet_amp * z_rh

      ! Superpose 6 hemispheric-signed synoptic cyclones (NH CCW, SH CW).
      do k = 1, N_STORMS
        dlon = wrap_lon(lon_d - sim%storms(k)%lon_deg) * max(0.25_dp, cos(sim%storms(k)%lat_deg * DEG2RAD))
        dlat = lat_d - sim%storms(k)%lat_deg
        r2 = dlon * dlon + dlat * dlat
        s2 = sim%storms(k)%rad_deg * sim%storms(k)%rad_deg
        if (r2 < 12.0_dp * s2) then
          sig = merge(1.0_dp, -1.0_dp, sim%storms(k)%lat_deg >= 0.0_dp) * sim%storms(k)%polarity
          env = safe_exp_dp(-r2 / max(1.0e-6_dp, 2.0_dp * s2))
          vt = sim%storms(k)%vmax_ms * sig * env / max(0.35_dp, sim%storms(k)%rad_deg)
          u_tot = u_tot - vt * dlat
          v_tot = v_tot + vt * dlon
          z_tot = z_tot + sig * (2.0_dp - r2 / s2) * env * 1.4e-4_dp
        end if
      end do

      ! Superpose active planetary disasters onto wind, vorticity, and temperature.
      t_anom = 0.0_dp
      do k = 1, sim%n_disasters
        select case (sim%disasters(k)%kind)
        case (EARTH_DIS_HURRICANE)
          dlon = wrap_lon(lon_d - sim%disasters(k)%lon_deg) * &
                 max(0.25_dp, cos(sim%disasters(k)%lat_deg * DEG2RAD))
          dlat = lat_d - sim%disasters(k)%lat_deg
          r2 = dlon * dlon + dlat * dlat
          s2 = 12.5_dp * 12.5_dp
          if (r2 < 14.0_dp * s2) then
            sig = merge(1.0_dp, -1.0_dp, sim%disasters(k)%lat_deg >= 0.0_dp)
            env = exp(-r2 / (2.0_dp * s2))
            vt = 95.0_dp * sig * env / 12.5_dp
            u_tot = u_tot - vt * dlat
            v_tot = v_tot + vt * dlon
            z_tot = z_tot + sig * (2.0_dp - r2 / s2) * env * 3.4e-4_dp
          end if
        case (EARTH_DIS_METEOR)
          g_dist = sphere_dist_deg(lon_d, lat_d, sim%disasters(k)%lon_deg, sim%disasters(k)%lat_deg)
          ! Expanding spherical Lamb acoustic-gravity shockwave (~10 deg/hour = 310 m/s).
          r_wave = modulo(sim%disasters(k)%age_hours * 10.0_dp, 360.0_dp)
          if (r_wave > 180.0_dp) r_wave = 360.0_dp - r_wave
          blast = 42.0_dp * exp(-((g_dist - r_wave) / 4.5_dp)**2) * &
                  exp(-sim%disasters(k)%age_hours * 0.015_dp)
          if (blast > 0.5_dp) then
            dlon = wrap_lon(lon_d - sim%disasters(k)%lon_deg)
            dlat = lat_d - sim%disasters(k)%lat_deg
            env = sqrt(max(1.0e-4_dp, dlon * dlon + dlat * dlat))
            u_tot = u_tot + blast * (dlon / env)
            v_tot = v_tot + blast * (dlat / env)
          end if
          t_anom = t_anom + 48.0_dp * exp(-(g_dist / 13.0_dp)**2) * &
                   exp(-sim%disasters(k)%age_hours * 0.02_dp)
        case (EARTH_DIS_VOLCANO)
          dlon = wrap_lon(lon_d - sim%disasters(k)%lon_deg)
          dlat = lat_d - sim%disasters(k)%lat_deg
          ! Downwind volcanic winter cooling plume + caldera heat core.
          if (dlon >= -8.0_dp .and. dlon <= min(160.0_dp, 18.0_dp + sim%disasters(k)%age_hours * 5.0_dp)) then
            t_anom = t_anom - 18.0_dp * exp(-(dlat / 11.0_dp)**2) * exp(-max(0.0_dp, dlon) / 80.0_dp)
          end if
        case (EARTH_DIS_POLAR)
          ! Sudden Stratospheric Warming Arctic outbreak plunging into mid-latitudes.
          if (abs(lat_d) > 28.0_dp) then
            t_anom = t_anom - 32.0_dp * exp(-((abs(lat_d) - 52.0_dp) / 18.0_dp)**2) * &
                     max(0.0_dp, cos(4.0_dp * lon_r - sim%sim_hours * 0.08_dp))
          end if
        end select
      end do

      sim%u_ms(i, j)     = real(u_tot, sp)
      sim%v_ms(i, j)     = real(v_tot, sp)
      sim%speed_ms(i, j) = real(sqrt(u_tot * u_tot + v_tot * v_tot), sp)
      sim%vort(i, j)     = real(z_tot, sp)

      ! Realistic 2m global temperature [C] with Rossby warm/cold sectors & disasters.
      land_b = merge(4.5_dp * cos(lat_r * 2.0_dp), 0.0_dp, sim%land(i, j))
      t_eq = 29.0_dp - 62.0_dp * (sin(lat_r)**2) + land_b + t_anom + &
             7.5_dp * (v_tot / 35.0_dp) * merge(1.0_dp, -1.0_dp, lat_d >= 0.0_dp)
      sim%temp_c(i, j) = real(t_eq, sp)

      if (init_clouds) then
        sim%clouds(i, j) = equilibrium_cloud_cell(sim, i, j)
      end if
    end do
  end subroutine earth_recompute_atmosphere

  pure real(sp) function equilibrium_cloud_cell(sim, i, j) result(cl)
    type(earth_sim_t), intent(in) :: sim
    integer, intent(in) :: i, j
    real(dp) :: lon_d, lat_d, itcz, jet_c, st_c, dlon, dlat, r2, s2, ang, spiral
    integer :: k

    lon_d = -180.0_dp + (real(i, dp) - 0.5_dp) * 360.0_dp / real(sim%nlon, dp)
    lat_d = 90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)

    ! Equatorial ITCZ convective cloud belt + wave modulation.
    itcz = 0.58_dp * safe_exp_dp(-((lat_d - 4.0_dp * sin(lon_d * DEG2RAD * 2.0_dp)) / 7.5_dp)**2) * &
           (0.65_dp + 0.35_dp * sin(lon_d * DEG2RAD * 6.0_dp + sim%sim_hours * 0.12_dp))

    ! Mid-latitude baroclinic frontal cloud bands along jet streaks.
    jet_c = 0.42_dp * max(0.0_dp, min(1.0_dp, (real(sim%speed_ms(i, j), dp) - 20.0_dp) / 30.0_dp)) * &
            (0.55_dp + 0.45_dp * sin(lat_d * DEG2RAD * 5.0_dp + lon_d * DEG2RAD * 4.0_dp))

    ! Spiral cloud shields around each active cyclone (with clear calm eye!).
    st_c = 0.0_dp
    do k = 1, N_STORMS
      dlon = wrap_lon(lon_d - sim%storms(k)%lon_deg) * max(0.25_dp, cos(sim%storms(k)%lat_deg * DEG2RAD))
      dlat = lat_d - sim%storms(k)%lat_deg
      r2 = dlon * dlon + dlat * dlat
      s2 = sim%storms(k)%rad_deg * sim%storms(k)%rad_deg
      if (r2 > 1.0e-8_dp .and. r2 < 9.0_dp * s2) then
        ang = atan2(dlat, dlon)
        spiral = 0.55_dp + 0.45_dp * cos(2.0_dp * ang + &
                 merge(-1.0_dp, 1.0_dp, sim%storms(k)%lat_deg >= 0.0_dp) * &
                 sqrt(r2) / max(1.0_dp, sim%storms(k)%rad_deg) * 3.8_dp)
        st_c = max(st_c, 0.95_dp * spiral * safe_exp_dp(-r2 / max(1.0e-6_dp, 1.8_dp * s2)) * &
                   smoothstep_dp(0.08_dp * s2, 0.35_dp * s2, r2))
      end if
    end do

    cl = real(max(0.0_dp, min(1.0_dp, max(itcz + 0.65_dp * jet_c, st_c))), sp)
  end function equilibrium_cloud_cell

  pure real(dp) function sample_active_layer(sim, fi, fj) result(val)
    type(earth_sim_t), intent(in) :: sim
    real(dp), intent(in) :: fi, fj
    real(sp) :: raw

    select case (sim%layer)
    case (EARTH_LAYER_CLOUDS)
      val = real(sample_global_sp(sim%clouds, sim%nlon, sim%nlat, fi, fj), dp)
    case (EARTH_LAYER_TEMP)
      raw = sample_global_sp(sim%temp_c, sim%nlon, sim%nlat, fi, fj)
      val = max(0.0_dp, min(1.0_dp, (real(raw, dp) + 35.0_dp) / 70.0_dp))
    case (EARTH_LAYER_VORT)
      raw = sample_global_sp(sim%vort, sim%nlon, sim%nlat, fi, fj)
      val = max(0.0_dp, min(1.0_dp, 0.5_dp + real(raw, dp) / 2.2e-4_dp))
    case (EARTH_LAYER_DATA)
      if (sim%has_ext_data .and. allocated(sim%ext_field)) then
        val = real(sample_global_sp(sim%ext_field, sim%nlon, sim%nlat, fi, fj), dp)
      else
        raw = sample_global_sp(sim%speed_ms, sim%nlon, sim%nlat, fi, fj)
        val = max(0.0_dp, min(1.0_dp, real(raw, dp) / 56.0_dp))
      end if
    case default
      raw = sample_global_sp(sim%speed_ms, sim%nlon, sim%nlat, fi, fj)
      if (sim%has_real_atmo) then
        val = max(0.0_dp, min(1.0_dp, real(raw, dp) / max(22.0_dp, real(sim%atmo_vmax_ms, dp))))
      else
        val = max(0.0_dp, min(1.0_dp, real(raw, dp) / 56.0_dp))
      end if
    end select
  end function sample_active_layer

  pure subroutine sample_wind_deg(sim, lon_d, lat_d, u_m, v_m)
    type(earth_sim_t), intent(in) :: sim
    real(dp), intent(in) :: lon_d, lat_d
    real(dp), intent(out) :: u_m, v_m
    real(dp) :: fi, fj

    fi = (wrap_lon(lon_d) + 180.0_dp) / 360.0_dp * real(sim%nlon, dp) + 0.5_dp
    fj = (90.0_dp - max(-89.5_dp, min(89.5_dp, lat_d))) / 180.0_dp * real(sim%nlat, dp) + 0.5_dp
    u_m = real(sample_global_sp(sim%u_ms, sim%nlon, sim%nlat, fi, fj), dp)
    v_m = real(sample_global_sp(sim%v_ms, sim%nlon, sim%nlat, fi, fj), dp)
  end subroutine sample_wind_deg

  pure real(sp) function sample_global_sp(arr, nx, ny, fi, fj) result(v)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: arr(nx, ny)
    real(dp), intent(in) :: fi, fj
    integer :: i0, i1, j0, j1
    real(dp) :: f_wrap, tx, ty

    f_wrap = modulo(fi - 1.0_dp, real(nx, dp)) + 1.0_dp
    i0 = max(1, min(nx, int(floor(f_wrap))))
    i1 = merge(1, i0 + 1, i0 == nx)
    tx = max(0.0_dp, min(1.0_dp, f_wrap - real(i0, dp)))

    j0 = max(1, min(ny, int(floor(max(1.0_dp, min(real(ny, dp), fj))))))
    j1 = min(ny, j0 + 1)
    ty = max(0.0_dp, min(1.0_dp, max(1.0_dp, min(real(ny, dp), fj)) - real(j0, dp)))

    v = real((1.0_dp - ty) * ((1.0_dp - tx) * real(arr(i0, j0), dp) + tx * real(arr(i1, j0), dp)) + &
             ty * ((1.0_dp - tx) * real(arr(i0, j1), dp) + tx * real(arr(i1, j1), dp)), sp)
  end function sample_global_sp

  pure real(dp) function wrap_lon(lon) result(w)
    real(dp), intent(in) :: lon
    w = modulo(lon + 180.0_dp, 360.0_dp) - 180.0_dp
  end function wrap_lon

  pure real(dp) function sphere_dist_deg(lon1, lat1, lon2, lat2) result(deg)
    real(dp), intent(in) :: lon1, lat1, lon2, lat2
    real(dp) :: p1, p2, dl, cs
    p1 = lat1 * DEG2RAD
    p2 = lat2 * DEG2RAD
    dl = (lon1 - lon2) * DEG2RAD
    cs = max(-1.0_dp, min(1.0_dp, sin(p1) * sin(p2) + cos(p1) * cos(p2) * cos(dl)))
    deg = acos(cs) * RAD2DEG
  end function sphere_dist_deg

  !> Composite luminous SimCity-style planetary disaster effects using fast 3D dot products
  !> (Lamb shockwaves, fireball, volcanic ash ribbon, night-enhanced Carrington aurora,
  !> ocean tsunami wave train + coastal foam, smoothstep Hypercane eyewall, and Polar Vortex).
  pure subroutine apply_disaster_visuals(sim, lon_d, lat_d, ex, ey, ez, &
       dis_ux, dis_uy, dis_uz, on_land, on_coast, sun_day, out_c)
    type(earth_sim_t), intent(in) :: sim
    real(dp), intent(in) :: lon_d, lat_d, ex, ey, ez, sun_day
    real(dp), intent(in) :: dis_ux(MAX_DISASTERS), dis_uy(MAX_DISASTERS), dis_uz(MAX_DISASTERS)
    logical, intent(in) :: on_land, on_coast
    integer, intent(inout) :: out_c(3)
    integer :: k
    real(dp) :: gd, rw, ring, core, ash, dlon, dlat, mag_lat, aur, sh, tsu, eye, eye_dark, ang, band

    do k = 1, sim%n_disasters
      select case (sim%disasters(k)%kind)
      case (EARTH_DIS_HURRICANE)
        gd = acos(max(-1.0_dp, min(1.0_dp, ex * dis_ux(k) + ey * dis_uy(k) + ez * dis_uz(k)))) * RAD2DEG
        if (gd < 19.0_dp) then
          ! Smoothstep dark clear eye + blazing eyewall + hemispheric logarithmic spiral rainbands.
          eye = exp(-((gd - 3.0_dp) / 2.4_dp)**2)
          dlon = wrap_lon(lon_d - sim%disasters(k)%lon_deg)
          dlat = lat_d - sim%disasters(k)%lat_deg
          band = 0.0_dp
          if (gd > 2.2_dp .and. (abs(dlon) + abs(dlat) > 1.0e-6_dp)) then
            ang = atan2(dlat, dlon)
            band = 0.42_dp * exp(-gd / 11.0_dp) * max(0.0_dp, cos(3.0_dp * ang + &
                   merge(-1.0_dp, 1.0_dp, sim%disasters(k)%lat_deg >= 0.0_dp) * log(gd) * 4.5_dp))
          end if
          eye_dark = 0.34_dp + 0.66_dp * smoothstep_dp(1.0_dp, 2.3_dp, gd)
          out_c = nint(real(out_c, dp) * eye_dark)
          out_c(1) = min(255, out_c(1) + nint((eye * 128.0_dp + band * 90.0_dp)))
          out_c(2) = min(255, out_c(2) + nint((eye *  92.0_dp + band * 75.0_dp)))
          out_c(3) = min(255, out_c(3) + nint((eye * 148.0_dp + band * 95.0_dp)))
        end if

      case (EARTH_DIS_METEOR)
        gd = acos(max(-1.0_dp, min(1.0_dp, ex * dis_ux(k) + ey * dis_uy(k) + ez * dis_uz(k)))) * RAD2DEG
        rw = modulo(sim%disasters(k)%age_hours * 10.0_dp, 360.0_dp)
        if (rw > 180.0_dp) rw = 360.0_dp - rw
        ring = exp(-((gd - rw) / 2.2_dp)**2) * exp(-sim%disasters(k)%age_hours * 0.012_dp)
        core = exp(-(gd / 6.5_dp)**2) * exp(-sim%disasters(k)%age_hours * 0.035_dp)
        out_c(1) = min(255, out_c(1) + nint(ring * 230.0_dp + core * 255.0_dp))
        out_c(2) = min(255, out_c(2) + nint(ring * 190.0_dp + core * 135.0_dp))
        out_c(3) = min(255, out_c(3) + nint(ring * 110.0_dp + core *  45.0_dp))

      case (EARTH_DIS_VOLCANO)
        gd = acos(max(-1.0_dp, min(1.0_dp, ex * dis_ux(k) + ey * dis_uy(k) + ez * dis_uz(k)))) * RAD2DEG
        rw = modulo(sim%disasters(k)%age_hours * 8.5_dp, 360.0_dp)
        if (rw > 180.0_dp) rw = 360.0_dp - rw
        ring = 0.65_dp * exp(-((gd - rw) / 2.4_dp)**2) * exp(-sim%disasters(k)%age_hours * 0.02_dp)
        core = exp(-(gd / 4.0_dp)**2) * (0.45_dp + 0.55_dp * exp(-sim%disasters(k)%age_hours * 0.015_dp))
        dlon = wrap_lon(lon_d - sim%disasters(k)%lon_deg)
        if (abs(sim%disasters(k)%lat_deg) < 24.0_dp) dlon = -dlon
        dlat = lat_d - sim%disasters(k)%lat_deg - 4.0_dp * sin(dlon * DEG2RAD * 4.0_dp)
        ash = 0.0_dp
        if (dlon >= -4.0_dp .and. dlon <= min(155.0_dp, 12.0_dp + sim%disasters(k)%age_hours * 5.5_dp)) then
          ash = 0.72_dp * exp(-(dlat / 7.5_dp)**2) * exp(-max(0.0_dp, dlon) / 90.0_dp)
        end if
        if (ash > 0.05_dp) then
          out_c(1) = nint(out_c(1) * (1.0_dp - 0.62_dp * ash) + 46.0_dp * ash)
          out_c(2) = nint(out_c(2) * (1.0_dp - 0.65_dp * ash) + 34.0_dp * ash)
          out_c(3) = nint(out_c(3) * (1.0_dp - 0.60_dp * ash) + 38.0_dp * ash)
        end if
        out_c(1) = min(255, out_c(1) + nint(core * 255.0_dp + ring * 180.0_dp))
        out_c(2) = min(255, out_c(2) + nint(core *  72.0_dp + ring * 120.0_dp))
        out_c(3) = min(255, out_c(3) + nint(core *  18.0_dp + ring *  80.0_dp))

      case (EARTH_DIS_POLAR)
        if (abs(lat_d) > 32.0_dp) then
          sh = exp(-((abs(lat_d) - 56.0_dp) / 16.0_dp)**2) * &
               max(0.0_dp, cos(4.0_dp * lon_d * DEG2RAD - sim%sim_hours * 0.08_dp))
          out_c(1) = min(255, out_c(1) + nint(sh *  55.0_dp))
          out_c(2) = min(255, out_c(2) + nint(sh * 135.0_dp))
          out_c(3) = min(255, out_c(3) + nint(sh * 210.0_dp))
        end if

      case (EARTH_DIS_SOLAR)
        ! Carrington X45 geomagnetic auroral ovals: brighter on nightside, emerald -> violet poleward.
        mag_lat = abs(lat_d + 8.0_dp * cos((lon_d + 72.0_dp) * DEG2RAD))
        sh = 0.55_dp + 0.45_dp * sin(lon_d * DEG2RAD * 9.0_dp + sim%sim_hours * 1.6_dp) * &
             cos(lon_d * DEG2RAD * 5.0_dp - sim%sim_hours * 0.9_dp)
        aur = exp(-((mag_lat - 54.0_dp) / 12.0_dp)**2) * sh * (1.12_dp - 0.35_dp * sun_day)
        if (aur > 0.02_dp) then
          band = smoothstep_dp(52.0_dp, 68.0_dp, mag_lat)
          out_c(1) = min(255, out_c(1) + nint(aur * (45.0_dp + 145.0_dp * band)))
          out_c(2) = min(255, out_c(2) + nint(aur * (245.0_dp - 85.0_dp * band)))
          out_c(3) = min(255, out_c(3) + nint(aur * (165.0_dp + 75.0_dp * band)))
        end if

      case (EARTH_DIS_TSUNAMI)
        ! Deep-ocean gravity wave train stopped at land, with glowing white-cyan coastal foam.
        if ((.not. on_land) .or. on_coast) then
          gd = acos(max(-1.0_dp, min(1.0_dp, ex * dis_ux(k) + ey * dis_uy(k) + ez * dis_uz(k)))) * RAD2DEG
          rw = min(176.0_dp, sim%disasters(k)%age_hours * 6.8_dp)
          tsu = exp(-((gd - rw) / 5.5_dp)**2) * &
                (0.55_dp + 0.45_dp * cos((gd - rw) * 1.9_dp)) * &
                exp(-sim%disasters(k)%age_hours * 0.014_dp)
          if (tsu > 0.03_dp) then
            if (on_coast) then
              out_c(1) = min(255, out_c(1) + nint(tsu * 190.0_dp))
              out_c(2) = min(255, out_c(2) + nint(tsu * 245.0_dp))
              out_c(3) = min(255, out_c(3) + nint(tsu * 255.0_dp))
            else
              out_c(1) = min(255, out_c(1) + nint(tsu *  60.0_dp))
              out_c(2) = min(255, out_c(2) + nint(tsu * 210.0_dp))
              out_c(3) = min(255, out_c(3) + nint(tsu * 255.0_dp))
            end if
          end if
        end if
      end select
    end do
  end subroutine apply_disaster_visuals

  !> Official Saffir-Simpson category color palette (RGB 0..255) for real NOAA tracks.
  pure subroutine saffir_simpson_rgb(vmax_kt, rgb)
    real(dp), intent(in) :: vmax_kt
    integer, intent(out) :: rgb(3)

    if (vmax_kt >= 137.0_dp) then
      rgb = [255,  64, 162]  ! Cat 5: luminous magenta-crimson
    else if (vmax_kt >= 113.0_dp) then
      rgb = [248,  78,  66]  ! Cat 4: coral red
    else if (vmax_kt >= 96.0_dp) then
      rgb = [252, 134,  54]  ! Cat 3: bright orange
    else if (vmax_kt >= 83.0_dp) then
      rgb = [250, 190,  74]  ! Cat 2: warm amber
    else if (vmax_kt >= 64.0_dp) then
      rgb = [244, 234, 136]  ! Cat 1: pale gold
    else if (vmax_kt >= 34.0_dp) then
      rgb = [ 88, 214, 246]  ! TS: sky cyan
    else
      rgb = [130, 178, 214]  ! TD/EX: cool slate-blue
    end if
  end subroutine saffir_simpson_rgb

  !> Full-resolution satellite-style rendering of a single real NOAA HURDAT2 cyclone
  !> (clear eye, bright convective eyewall, logarithmic spiral rainbands sized to real
  !> RMW & R34 radii, plus subtle Saffir-Simpson eyewall wind-core tint).
  pure subroutine apply_hurdat_visuals(sim, lon_d, lat_d, ex, ey, ez, &
       hd_cphi, hd_ux, hd_uy, hd_uz, sun_day, z_view, out_c)
    type(earth_sim_t), intent(in) :: sim
    real(dp), intent(in) :: lon_d, lat_d, ex, ey, ez, hd_cphi, hd_ux, hd_uy, hd_uz, sun_day, z_view
    integer, intent(inout) :: out_c(3)
    real(dp) :: dlon, dlat, r_km, rmw, r34, ang, sig, r_norm, spiral1, spiral2, rb_u
    real(dp) :: tex, eye_clear, eyewall, cdo, bands, cl_tot, cl_a, lit, wind_ring, intensity
    integer :: cat_c(3)

    dlon = wrap_lon(lon_d - sim%hd_cur_lon) * hd_cphi
    dlat = lat_d - sim%hd_cur_lat
    if (abs(dlon) > 12.0_dp .or. abs(dlat) > 12.0_dp) return

    r_km = 6371.0_dp * acos(max(-1.0_dp, min(1.0_dp, ex * hd_ux + ey * hd_uy + ez * hd_uz)))
    rmw  = max(24.0_dp, sim%hd_cur_rmw_km)
    r34  = max(140.0_dp, sim%hd_cur_r34_km)
    if (r_km > max(950.0_dp, 3.0_dp * r34)) return

    intensity = max(0.25_dp, min(1.0_dp, (sim%hd_cur_vmax_kt - 20.0_dp) / 135.0_dp))
    sig = merge(1.0_dp, -1.0_dp, sim%hd_cur_lat >= 0.0_dp)
    if (abs(dlon) + abs(dlat) > 1.0e-12_dp) then
      ang = atan2(dlat, dlon)
    else
      ang = 0.0_dp
    end if
    r_norm = r_km / rmw

    ! Fine spherical cumulus texture + rotating logarithmic spiral rainbands.
    tex = fbm3_dp(ex * 42.0_dp + 1.3_dp, ey * 42.0_dp - 0.7_dp, ez * 42.0_dp + 2.1_dp, 3)
    spiral1 = 0.50_dp + 0.50_dp * cos(2.0_dp * ang - sig * log(max(0.8_dp, r_norm)) * 3.1_dp - sim%sim_hours * 0.45_dp)
    spiral2 = 0.50_dp + 0.50_dp * cos(3.0_dp * ang - sig * log(max(0.8_dp, r_norm)) * 4.4_dp - sim%sim_hours * 0.62_dp)

    ! Clear calm dark pinhole eye only when hurricane reaches Cat 1+ (>= 64 kt).
    if (sim%hd_cur_vmax_kt >= 64.0_dp) then
      eye_clear = smoothstep_dp(0.45_dp * rmw, 1.05_dp * rmw, r_km)
    else
      eye_clear = 0.55_dp + 0.45_dp * smoothstep_dp(0.30_dp * rmw, 1.20_dp * rmw, r_km)
    end if

    ! Dense central dense overcast (CDO) + bright eyewall + outer feeder bands scaled to real R34
    ! (matches GOES satellite extent where Katrina's cloud canopy filled the Gulf of Mexico).
    eyewall = exp(-((r_km - 1.35_dp * rmw) / max(42.0_dp, 1.15_dp * rmw))**2) * (0.82_dp + 0.28_dp * tex)
    cdo     = exp(-(r_km / (1.15_dp * r34))**2) * (0.64_dp + 0.36_dp * spiral1) * (0.76_dp + 0.34_dp * tex)
    rb_u    = max(1.0e-6_dp, r_km / (2.35_dp * r34))
    bands   = exp(-rb_u * sqrt(rb_u)) * (0.52_dp * spiral1 + 0.48_dp * spiral2) * &
              (0.42_dp + 0.72_dp * tex) * smoothstep_dp(1.0_dp * rmw, 2.5_dp * rmw, r_km)

    cl_tot = max(eyewall * (0.82_dp + 0.30_dp * intensity), max(cdo * (0.75_dp + 0.30_dp * intensity), 0.84_dp * bands))
    cl_tot = max(0.0_dp, min(1.0_dp, cl_tot * eye_clear))

    ! Smoothly darken ocean under dense cloud shield before compositing bright sunlit cloud tops.
    out_c = nint(real(out_c, dp) * (1.0_dp - 0.24_dp * smoothstep_dp(0.06_dp, 0.24_dp, cl_tot) * cl_tot * sun_day))

    cl_a = min(0.96_dp, 0.96_dp * smoothstep_dp(0.08_dp, 0.80_dp, cl_tot))
    if (cl_a > 0.01_dp) then
      lit = (0.36_dp + 0.66_dp * sun_day) * (0.88_dp + 0.12_dp * sqrt(max(0.0_dp, z_view)))
      out_c(1) = min(255, nint(out_c(1) * (1.0_dp - cl_a) + 246.0_dp * lit * cl_a))
      out_c(2) = min(255, nint(out_c(2) * (1.0_dp - cl_a) + 250.0_dp * lit * cl_a))
      out_c(3) = min(255, nint(out_c(3) * (1.0_dp - cl_a) + 255.0_dp * lit * cl_a))
    end if

    ! Subtle Saffir-Simpson wind-core accent ring right on the eyewall in Wind layer.
    if (sim%layer == EARTH_LAYER_WIND) then
      wind_ring = exp(-((r_km - 1.25_dp * rmw) / max(32.0_dp, 0.70_dp * rmw))**2) * intensity * 0.46_dp
      if (wind_ring > 0.02_dp) then
        call saffir_simpson_rgb(sim%hd_cur_vmax_kt, cat_c)
        out_c(1) = min(255, nint(out_c(1) * (1.0_dp - wind_ring) + real(cat_c(1), dp) * wind_ring))
        out_c(2) = min(255, nint(out_c(2) * (1.0_dp - wind_ring) + real(cat_c(2), dp) * wind_ring))
        out_c(3) = min(255, nint(out_c(3) * (1.0_dp - wind_ring) + real(cat_c(3), dp) * wind_ring))
      end if
    end if
  end subroutine apply_hurdat_visuals

  !> Draw the real NOAA HURDAT2 Best Track curve and 6-hourly fixes on the 3D globe.
  subroutine render_hurdat_track_globe(sim, rgb, out_w, out_h, cx, cy, rad, inv_rad, pasp, lam0, sp0, cp0)
    type(earth_sim_t), intent(in) :: sim
    integer, intent(in) :: out_w, out_h
    integer, intent(inout) :: rgb(3, out_w, out_h)
    real(dp), intent(in) :: cx, cy, rad, inv_rad, pasp, lam0, sp0, cp0
    integer :: k, last_k, x0, y0, x1, y1, s, nsteps, px, py, ox, oy, tr_r, col(3)
    real(dp) :: lat0, lon0, lat1, lon1, dvis0, dvis1, xp0, yp0, xp1, yp1, dr2, a_blend

    last_k = max(1, min(sim%hd_npts, int(floor(sim%hd_pos))))
    tr_r = merge(2, 1, out_h >= 600)

    ! Draw solid track segments from point 1 up to current interpolated storm position.
    do k = 1, last_k
      lat0 = sim%hd_lat(k) * DEG2RAD
      lon0 = sim%hd_lon(k) * DEG2RAD - lam0
      if (k < last_k) then
        lat1 = sim%hd_lat(k + 1) * DEG2RAD
        lon1 = sim%hd_lon(k + 1) * DEG2RAD - lam0
      else
        lat1 = sim%hd_cur_lat * DEG2RAD
        lon1 = sim%hd_cur_lon * DEG2RAD - lam0
      end if
      dvis0 = sp0 * sin(lat0) + cp0 * cos(lat0) * cos(lon0)
      dvis1 = sp0 * sin(lat1) + cp0 * cos(lat1) * cos(lon1)
      if (dvis0 <= 0.04_dp .or. dvis1 <= 0.04_dp) cycle

      xp0 = cos(lat0) * sin(lon0)
      yp0 = cp0 * sin(lat0) - sp0 * cos(lat0) * cos(lon0)
      xp1 = cos(lat1) * sin(lon1)
      yp1 = cp0 * sin(lat1) - sp0 * cos(lat1) * cos(lon1)
      x0 = nint(cx + xp0 * rad / pasp); y0 = nint(cy - yp0 * rad)
      x1 = nint(cx + xp1 * rad / pasp); y1 = nint(cy - yp1 * rad)

      call saffir_simpson_rgb(sim%hd_vmax_kt(k), col)
      nsteps = max(1, max(abs(x1 - x0), abs(y1 - y0)))
      do s = 0, nsteps
        px = x0 + ((x1 - x0) * s) / nsteps
        py = y0 + ((y1 - y0) * s) / nsteps
        dr2 = ((real(px, dp) - cx) * pasp * inv_rad)**2 + ((cy - real(py, dp)) * inv_rad)**2
        if (dr2 > 0.992_dp) cycle
        do oy = -tr_r, tr_r
          do ox = -tr_r, tr_r
            if (ox * ox + oy * oy > tr_r * tr_r + 1) cycle
            if (px + ox >= 1 .and. px + ox <= out_w .and. py + oy >= 1 .and. py + oy <= out_h) then
              a_blend = merge(0.92_dp, 0.42_dp, ox == 0 .and. oy == 0)
              rgb(:, px + ox, py + oy) = min(255, nint((1.0_dp - a_blend) * rgb(:, px + ox, py + oy) + &
                   a_blend * real(col, dp)))
            end if
          end do
        end do
      end do
    end do

    ! Draw crisp 6-hourly NOAA fix dots along the observed track (leave the current eye unobstructed).
    do k = 1, last_k - 1
      lat0 = sim%hd_lat(k) * DEG2RAD
      lon0 = sim%hd_lon(k) * DEG2RAD - lam0
      dvis0 = sp0 * sin(lat0) + cp0 * cos(lat0) * cos(lon0)
      if (dvis0 <= 0.05_dp) cycle
      xp0 = cos(lat0) * sin(lon0)
      yp0 = cp0 * sin(lat0) - sp0 * cos(lat0) * cos(lon0)
      px = nint(cx + xp0 * rad / pasp); py = nint(cy - yp0 * rad)
      call saffir_simpson_rgb(sim%hd_vmax_kt(k), col)
      do oy = -tr_r, tr_r
        do ox = -tr_r, tr_r
          if (ox * ox + oy * oy > tr_r * tr_r) cycle
          if (px + ox >= 1 .and. px + ox <= out_w .and. py + oy >= 1 .and. py + oy <= out_h) then
            if (ox == 0 .and. oy == 0) then
              rgb(:, px + ox, py + oy) = min(255, nint(0.35_dp * real(col, dp) + 0.65_dp * 255.0_dp))
            else
              rgb(:, px + ox, py + oy) = min(255, nint(0.30_dp * rgb(:, px + ox, py + oy) + 0.70_dp * real(col, dp)))
            end if
          end if
        end do
      end do
    end do
  end subroutine render_hurdat_track_globe

  !> Draw the real NOAA HURDAT2 Best Track curve on the 2D equirectangular world map.
  subroutine render_hurdat_track_map(sim, rgb, out_w, out_h)
    type(earth_sim_t), intent(in) :: sim
    integer, intent(in) :: out_w, out_h
    integer, intent(inout) :: rgb(3, out_w, out_h)
    integer :: k, last_k, x0, y0, x1, y1, s, nsteps, px, py, ox, oy, col(3)
    real(dp) :: lon0, lat1, lon_sp, lat_sp, dlon0, dlon1

    call map_view_bounds(sim, lon0, lat1, lon_sp, lat_sp)
    last_k = max(1, min(sim%hd_npts, int(floor(sim%hd_pos))))
    do k = 1, last_k
      dlon0 = modulo(sim%hd_lon(k) - lon0, 360.0_dp)
      if (dlon0 > lon_sp .or. sim%hd_lat(k) > lat1 .or. sim%hd_lat(k) < lat1 - lat_sp) cycle
      x0 = max(1, min(out_w, nint(dlon0 / lon_sp * real(out_w, dp))))
      y0 = max(1, min(out_h, nint((lat1 - sim%hd_lat(k)) / lat_sp * real(out_h, dp))))
      if (k < last_k) then
        dlon1 = modulo(sim%hd_lon(k + 1) - lon0, 360.0_dp)
        if (dlon1 > lon_sp) cycle
        x1 = max(1, min(out_w, nint(dlon1 / lon_sp * real(out_w, dp))))
        y1 = max(1, min(out_h, nint((lat1 - sim%hd_lat(k + 1)) / lat_sp * real(out_h, dp))))
      else
        dlon1 = modulo(sim%hd_cur_lon - lon0, 360.0_dp)
        if (dlon1 > lon_sp) cycle
        x1 = max(1, min(out_w, nint(dlon1 / lon_sp * real(out_w, dp))))
        y1 = max(1, min(out_h, nint((lat1 - sim%hd_cur_lat) / lat_sp * real(out_h, dp))))
      end if
      if (abs(x1 - x0) > out_w / 4) cycle
      call saffir_simpson_rgb(sim%hd_vmax_kt(k), col)
      nsteps = max(1, max(abs(x1 - x0), abs(y1 - y0)))
      do s = 0, nsteps
        px = x0 + ((x1 - x0) * s) / nsteps
        py = y0 + ((y1 - y0) * s) / nsteps
        do oy = -1, 1
          do ox = -1, 1
            if (px + ox >= 1 .and. px + ox <= out_w .and. py + oy >= 1 .and. py + oy <= out_h) then
              rgb(:, px + ox, py + oy) = min(255, nint(0.20_dp * rgb(:, px + ox, py + oy) + 0.80_dp * real(col, dp)))
            end if
          end do
        end do
      end do
    end do
  end subroutine render_hurdat_track_map

  pure real(dp) function smoothstep_dp(e0, e1, x) result(s)
    real(dp), intent(in) :: e0, e1, x
    real(dp) :: t
    t = max(0.0_dp, min(1.0_dp, (x - e0) / max(1.0e-12_dp, e1 - e0)))
    s = t * t * (3.0_dp - 2.0_dp * t)
  end function smoothstep_dp

  pure logical function pip_lonlat(px, py, vx, vy) result(inside)
    real(dp), intent(in) :: px, py
    real(dp), intent(in) :: vx(:), vy(:)
    integer :: n, i, j
    real(dp) :: xi, yi, xj, yj, dy, xint

    inside = .false.
    n = size(vx)
    j = n
    do i = 1, n
      xi = vx(i); yi = vy(i)
      xj = vx(j); yj = vy(j)
      if ((yi > py) .neqv. (yj > py)) then
        dy = yj - yi
        xint = (xj - xi) * (py - yi) / merge(dy, 1.0_dp, abs(dy) > 1.0e-12_dp) + xi
        if (px < xint) inside = .not. inside
      end if
      j = i
    end do
  end function pip_lonlat

  pure subroutine sanitize_ev_str(src, dst)
    character(len=*), intent(in) :: src
    character(len=*), intent(out) :: dst
    integer :: i, n, ic
    dst = ''
    n = min(len_trim(src), len(dst))
    do i = 1, n
      ic = iachar(src(i:i))
      if (ic >= 32 .and. ic <= 126) then
        dst(i:i) = src(i:i)
      else
        dst(i:i) = '?'
      end if
    end do
  end subroutine sanitize_ev_str

  !> Read a versioned pure-Fortran &earth_events namelist (USGS quakes / NASA EONET).
  subroutine earth_read_events_nml(path, events, n_ev, src_desc, retrieved_utc, st, examples)
    character(len=*), intent(in) :: path
    type(earth_event_t), intent(out) :: events(MAX_GEO_EVENTS)
    integer, intent(out) :: n_ev
    character(len=*), intent(out) :: src_desc, retrieved_utc
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: examples

    integer :: format_version, n_events, u, ios, k
    character(len=96) :: source_desc
    character(len=32) :: r_utc
    character(len=16) :: ev_kind(MAX_GEO_EVENTS)
    real(dp) :: ev_lon(MAX_GEO_EVENTS), ev_lat(MAX_GEO_EVENTS), ev_mag(MAX_GEO_EVENTS)
    character(len=48) :: ev_label(MAX_GEO_EVENTS)
    character(len=24) :: ev_utc(MAX_GEO_EVENTS)
    character(len=:), allocatable :: resolved

    namelist /earth_events/ format_version, source_desc, retrieved_utc, n_events, &
         ev_kind, ev_lon, ev_lat, ev_mag, ev_label, ev_utc

    st = status_ok()
    n_ev = 0
    src_desc = ''
    retrieved_utc = ''
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'earth_read_events_nml: unsafe file path')
      return
    end if
    resolved = example_path(path, examples)

    format_version = 0
    source_desc = ''
    r_utc = ''
    n_events = 0
    ev_kind = 'quake'
    ev_lon = 0.0_dp
    ev_lat = 0.0_dp
    ev_mag = 5.0_dp
    ev_label = ''
    ev_utc = ''

    open(newunit=u, file=resolved, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_INVALID_ARG, 'earth_read_events_nml: cannot open ' // trim(path))
      return
    end if
    read(u, nml=earth_events, iostat=ios)
    close(u)
    if (ios /= 0) then
      st = status_fail(STAT_INVALID_ARG, 'earth_read_events_nml: invalid &earth_events namelist')
      return
    end if
    if (format_version /= 1) then
      st = status_fail(STAT_INVALID_ARG, 'earth_read_events_nml: format_version must be 1')
      return
    end if
    if (n_events < 1 .or. n_events > MAX_GEO_EVENTS) then
      st = status_fail(STAT_INVALID_ARG, 'earth_read_events_nml: n_events must be in 1..32')
      return
    end if

    r_utc = trim(retrieved_utc)
    call sanitize_ev_str(source_desc, src_desc)
    call sanitize_ev_str(r_utc, retrieved_utc)
    do k = 1, n_events
      if (.not. ieee_is_finite(ev_lon(k)) .or. .not. ieee_is_finite(ev_lat(k)) .or. &
          .not. ieee_is_finite(ev_mag(k))) then
        st = status_fail(STAT_INVALID_ARG, 'earth_read_events_nml: non-finite coordinates or magnitude')
        return
      end if
      if (ev_lon(k) < -180.0_dp .or. ev_lon(k) > 180.0_dp .or. &
          ev_lat(k) < -90.0_dp .or. ev_lat(k) > 90.0_dp .or. &
          ev_mag(k) < 0.0_dp .or. ev_mag(k) > 12.0_dp) then
        st = status_fail(STAT_INVALID_ARG, 'earth_read_events_nml: coordinate or magnitude out of bounds')
        return
      end if
      call sanitize_ev_str(ev_kind(k), events(k)%kind)
      events(k)%lon_deg = ev_lon(k)
      events(k)%lat_deg = ev_lat(k)
      events(k)%mag = ev_mag(k)
      call sanitize_ev_str(ev_label(k), events(k)%label)
      call sanitize_ev_str(ev_utc(k), events(k)%utc)
    end do
    n_ev = n_events
  end subroutine earth_read_events_nml

  !> Attach validated real-world hazard events onto the Earth globe/map viewer.
  pure subroutine earth_attach_events(sim, events, n_ev, src_desc, retrieved_utc)
    type(earth_sim_t), intent(inout) :: sim
    type(earth_event_t), intent(in) :: events(:)
    integer, intent(in) :: n_ev
    character(len=*), intent(in) :: src_desc, retrieved_utc
    integer :: k, n_use, best_k
    real(dp) :: best_mag

    n_use = max(0, min(MAX_GEO_EVENTS, min(n_ev, size(events))))
    sim%n_events = n_use
    sim%has_events = (n_use > 0)
    sim%events_source = trim(src_desc)
    sim%events_utc = trim(retrieved_utc)
    best_k = 1
    best_mag = -1.0_dp
    do k = 1, n_use
      sim%events(k) = events(k)
      if (events(k)%mag > best_mag) then
        best_mag = events(k)%mag
        best_k = k
      end if
    end do
    if (n_use > 0 .and. (.not. sim%has_hurdat)) then
      sim%cam_lon_deg = sim%events(best_k)%lon_deg
      sim%cam_lat_deg = max(-55.0_dp, min(55.0_dp, sim%events(best_k)%lat_deg))
    end if
  end subroutine earth_attach_events

  !> Concise honest provenance subtitle for active real-world hazard overlay.
  pure function earth_events_subtitle(sim) result(sub)
    type(earth_sim_t), intent(in) :: sim
    character(len=128) :: sub
    if (.not. sim%has_events .or. sim%n_events <= 0) then
      sub = ''
      return
    end if
    write(sub, '(a,i0,a,a,a,a)') 'EVENTS(', sim%n_events, '): ', trim(sim%events_source), &
         ' ', trim(sim%events_utc)
  end function earth_events_subtitle

  pure subroutine event_kind_rgb(kind, col)
    character(len=*), intent(in) :: kind
    integer, intent(out) :: col(3)
    select case (trim(adjustl(kind)))
    case ('quake', 'earthquake')
      col = [255, 72, 54]     ! seismic crimson-red
    case ('volcano')
      col = [255, 148, 32]    ! volcanic magma amber-orange
    case ('storm', 'cyclone')
      col = [72, 224, 255]    ! severe-storm electric cyan
    case ('wildfire', 'fire')
      col = [255, 206, 48]    ! wildfire bright gold
    case default
      col = [168, 255, 196]   ! sea/lake ice or flood mint
    end select
  end subroutine event_kind_rgb

  pure subroutine draw_event_beacon(rgb, out_w, out_h, cx_px, cy_px, col, r_core, r_ring)
    integer, intent(in) :: out_w, out_h, cx_px, cy_px, col(3), r_core, r_ring
    integer, intent(inout) :: rgb(3, out_w, out_h)
    integer :: ox, oy, px, py, d2, rc2, rr_lo, rr_hi
    real(dp) :: a

    rc2 = r_core * r_core
    rr_lo = max(1, (r_ring - 1) * (r_ring - 1))
    rr_hi = (r_ring + 1) * (r_ring + 1)
    do oy = -r_ring - 1, r_ring + 1
      py = cy_px + oy
      if (py < 1 .or. py > out_h) cycle
      do ox = -r_ring - 1, r_ring + 1
        px = cx_px + ox
        if (px < 1 .or. px > out_w) cycle
        d2 = ox * ox + oy * oy
        if (d2 <= rc2) then
          a = merge(0.95_dp, 0.78_dp, d2 <= max(1, rc2 / 2))
          rgb(1, px, py) = min(255, nint((1.0_dp - a) * rgb(1, px, py) + a * min(255, col(1) + 45)))
          rgb(2, px, py) = min(255, nint((1.0_dp - a) * rgb(2, px, py) + a * min(255, col(2) + 45)))
          rgb(3, px, py) = min(255, nint((1.0_dp - a) * rgb(3, px, py) + a * min(255, col(3) + 45)))
        else if (d2 >= rr_lo .and. d2 <= rr_hi) then
          a = 0.72_dp
          rgb(1, px, py) = min(255, nint((1.0_dp - a) * rgb(1, px, py) + a * col(1)))
          rgb(2, px, py) = min(255, nint((1.0_dp - a) * rgb(2, px, py) + a * col(2)))
          rgb(3, px, py) = min(255, nint((1.0_dp - a) * rgb(3, px, py) + a * col(3)))
        end if
      end do
    end do
  end subroutine draw_event_beacon

  pure subroutine render_events_globe(sim, rgb, out_w, out_h, cx, cy, rad, inv_rad, pasp, lam0, sp0, cp0)
    type(earth_sim_t), intent(in) :: sim
    integer, intent(in) :: out_w, out_h
    integer, intent(inout) :: rgb(3, out_w, out_h)
    real(dp), intent(in) :: cx, cy, rad, inv_rad, pasp, lam0, sp0, cp0
    integer :: k, px, py, col(3), r_core, r_ring
    real(dp) :: lat_r, lon_r, vis, xp, yp, d_r2, pulse, sc

    sc = max(1.0_dp, rad / 180.0_dp)
    do k = 1, sim%n_events
      lat_r = sim%events(k)%lat_deg * DEG2RAD
      lon_r = sim%events(k)%lon_deg * DEG2RAD - lam0
      vis = sp0 * sin(lat_r) + cp0 * cos(lat_r) * cos(lon_r)
      if (vis <= 0.04_dp) cycle
      xp = cos(lat_r) * sin(lon_r)
      yp = cp0 * sin(lat_r) - sp0 * cos(lat_r) * cos(lon_r)
      px = nint(cx + xp * rad / pasp)
      py = nint(cy - yp * rad)
      d_r2 = ((real(px, dp) - cx) * pasp * inv_rad)**2 + ((cy - real(py, dp)) * inv_rad)**2
      if (d_r2 > 0.99_dp) cycle
      call event_kind_rgb(sim%events(k)%kind, col)
      pulse = 0.5_dp + 0.5_dp * sin(0.35_dp * real(sim%step_count, dp) + 0.9_dp * real(k, dp))
      r_core = max(1, nint(sc * (1.2_dp + 0.35_dp * max(0.0_dp, sim%events(k)%mag - 4.0_dp))))
      r_ring = max(r_core + 2, nint(sc * (3.5_dp + 3.0_dp * pulse + 0.8_dp * max(0.0_dp, sim%events(k)%mag - 4.5_dp))))
      call draw_event_beacon(rgb, out_w, out_h, px, py, col, r_core, r_ring)
    end do
  end subroutine render_events_globe

  pure subroutine render_events_map(sim, rgb, out_w, out_h)
    type(earth_sim_t), intent(in) :: sim
    integer, intent(in) :: out_w, out_h
    integer, intent(inout) :: rgb(3, out_w, out_h)
    integer :: k, px, py, col(3), r_core, r_ring
    real(dp) :: pulse, sc, lon0, lat1, lon_sp, lat_sp, dlon_e

    call map_view_bounds(sim, lon0, lat1, lon_sp, lat_sp)
    sc = max(1.0_dp, real(out_h, dp) / 360.0_dp)
    do k = 1, sim%n_events
      dlon_e = modulo(sim%events(k)%lon_deg - lon0, 360.0_dp)
      if (dlon_e > lon_sp .or. sim%events(k)%lat_deg > lat1 .or. &
          sim%events(k)%lat_deg < lat1 - lat_sp) cycle
      px = max(1, min(out_w, nint(dlon_e / lon_sp * real(out_w, dp))))
      py = max(1, min(out_h, nint((lat1 - sim%events(k)%lat_deg) / lat_sp * real(out_h, dp))))
      call event_kind_rgb(sim%events(k)%kind, col)
      pulse = 0.5_dp + 0.5_dp * sin(0.35_dp * real(sim%step_count, dp) + 0.9_dp * real(k, dp))
      r_core = max(1, nint(sc * (1.2_dp + 0.35_dp * max(0.0_dp, sim%events(k)%mag - 4.0_dp))))
      r_ring = max(r_core + 2, nint(sc * (3.5_dp + 3.0_dp * pulse + 0.8_dp * max(0.0_dp, sim%events(k)%mag - 4.5_dp))))
      call draw_event_beacon(rgb, out_w, out_h, px, py, col, r_core, r_ring)
    end do
  end subroutine render_events_map

  !> Resample prognostic 96x48 spherical C-grid SWE (1-layer or 2-layer baroclinic)
  !> state onto the Earth viewer grid.
  pure subroutine sync_prog_swe_to_earth(sim)
    type(earth_sim_t), intent(inout) :: sim
    real(sp), allocatable :: su(:, :), sv(:, :), sz(:, :), sh(:, :), sta(:, :), scl(:, :)
    integer :: i, j, snx, sny
    real(dp) :: fx, fy, lat_r, t_clim

    if (sim%use_prog_swe2) then
      snx = sim%prog_swe2%nlon; sny = sim%prog_swe2%nlat
      if (snx < 4 .or. sny < 4) return
      allocate(su(snx, sny), sv(snx, sny), sz(snx, sny), sta(snx, sny), scl(snx, sny))
      call sphere_swe2_export_earth(sim%prog_swe2, su, sv, sz, sta, scl)

      do j = 1, sim%nlat
        fy = (real(j, dp) - 0.5_dp) * real(sny, dp) / real(sim%nlat, dp) + 0.5_dp
        lat_r = (90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)) * DEG2RAD
        t_clim = 28.0_dp * cos(lat_r)**1.2_dp - 16.0_dp * sin(lat_r)**2
        do i = 1, sim%nlon
          fx = (real(i, dp) - 0.5_dp) * real(snx, dp) / real(sim%nlon, dp) + 0.5_dp
          sim%u_ms(i, j) = sample_global_sp(su, snx, sny, fx, fy)
          sim%v_ms(i, j) = sample_global_sp(sv, snx, sny, fx, fy)
          sim%vort(i, j) = sample_global_sp(sz, snx, sny, fx, fy)
          sim%speed_ms(i, j) = hypot(sim%u_ms(i, j), sim%v_ms(i, j))
          sim%temp_c(i, j) = real(t_clim - 0.0055_dp * max(0.0_dp, real(sim%elev_m(i, j), dp)), sp) + &
                             sample_global_sp(sta, snx, sny, fx, fy)
          sim%clouds_tmp(i, j) = max(0.0_sp, min(1.0_sp, sample_global_sp(scl, snx, sny, fx, fy)))
        end do
      end do
      sim%atmo_vmax_ms = max(24.0_sp, maxval(sim%speed_ms))
      deallocate(su, sv, sz, sta, scl)
      return
    end if

    snx = sim%prog_swe%nlon; sny = sim%prog_swe%nlat
    if (snx < 4 .or. sny < 4) return
    allocate(su(snx, sny), sv(snx, sny), sz(snx, sny), sh(snx, sny))
    call sphere_swe_export_earth(sim%prog_swe, su, sv, sz, sh)

    do j = 1, sim%nlat
      fy = (real(j, dp) - 0.5_dp) * real(sny, dp) / real(sim%nlat, dp) + 0.5_dp
      do i = 1, sim%nlon
        fx = (real(i, dp) - 0.5_dp) * real(snx, dp) / real(sim%nlon, dp) + 0.5_dp
        sim%u_ms(i, j) = sample_global_sp(su, snx, sny, fx, fy)
        sim%v_ms(i, j) = sample_global_sp(sv, snx, sny, fx, fy)
        sim%vort(i, j) = sample_global_sp(sz, snx, sny, fx, fy)
        sim%speed_ms(i, j) = hypot(sim%u_ms(i, j), sim%v_ms(i, j))
      end do
    end do
    sim%atmo_vmax_ms = max(24.0_sp, maxval(sim%speed_ms))
    deallocate(su, sv, sz, sh)
  end subroutine sync_prog_swe_to_earth

  !> Attach observed/analyzed 250 hPa and 850 hPa global winds to initialize the
  !> 2-layer prognostic baroclinic SWE model directly from real upper-air data.
  subroutine earth_attach_upper_air(sim, u250, v250, u850, v850, st, south_to_north)
    type(earth_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: u250(:, :), v250(:, :), u850(:, :), v850(:, :)
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: south_to_north
    integer :: nx, ny, j, js
    logical :: flip_y

    st = status_ok()
    nx = size(u250, 1); ny = size(u250, 2)
    if (nx < 8 .or. ny < 4 .or. size(v250, 1) /= nx .or. size(v250, 2) /= ny .or. &
        size(u850, 1) /= nx .or. size(u850, 2) /= ny .or. &
        size(v850, 1) /= nx .or. size(v850, 2) /= ny) then
      st = status_fail(STAT_INVALID_ARG, 'earth_attach_upper_air: mismatched or undersized wind grids')
      return
    end if
    flip_y = .false.
    if (present(south_to_north)) flip_y = south_to_north

    if (allocated(sim%ua_u250)) deallocate(sim%ua_u250)
    if (allocated(sim%ua_v250)) deallocate(sim%ua_v250)
    if (allocated(sim%ua_u850)) deallocate(sim%ua_u850)
    if (allocated(sim%ua_v850)) deallocate(sim%ua_v850)
    allocate(sim%ua_u250(nx, ny), sim%ua_v250(nx, ny), sim%ua_u850(nx, ny), sim%ua_v850(nx, ny))
    do j = 1, ny
      js = merge(ny - j + 1, j, flip_y)
      sim%ua_u250(:, j) = u250(:, js)
      sim%ua_v250(:, j) = v250(:, js)
      sim%ua_u850(:, j) = u850(:, js)
      sim%ua_v850(:, j) = v850(:, js)
    end do
    sim%ua_nx = nx; sim%ua_ny = ny
    sim%has_upper_air = .true.
  end subroutine earth_attach_upper_air

  !> Enable the prognostic spherical shallow-water dynamical core (1-layer or 2-layer baroclinic)
  !> on the globe.
  subroutine earth_enable_prognostic(sim, mode_name, st, pre_days)
    type(earth_sim_t), intent(inout) :: sim
    character(len=*), intent(in) :: mode_name
    type(status_t), intent(out) :: st
    real(dp), intent(in), optional :: pre_days
    integer :: pid, d
    real(dp) :: spin_d

    st = status_ok()
    call sphere_swe_destroy(sim%prog_swe)
    call sphere_swe2_destroy(sim%prog_swe2)
    sim%use_prog_swe = .false.
    sim%use_prog_swe2 = .false.

    pid = sphere_swe_preset_from_name(trim(mode_name))
    if (pid == SPHERE_PRESET_BAROCLINIC) then
      call sphere_swe2_init(sim%prog_swe2, 96, 48, st)
      if (.not. status_is_ok(st)) return
      if (sim%has_upper_air) then
        call sphere_swe2_init_from_two_levels(sim%prog_swe2, sim%ua_u250, sim%ua_v250, &
             sim%ua_u850, sim%ua_v850, sim%ua_nx, sim%ua_ny)
        sim%prog_label = 'Real 250/850 hPa Baroclinic'
      else
        call sphere_swe2_init_baroclinic(sim%prog_swe2)
        sim%prog_label = sphere_swe_preset_name(SPHERE_PRESET_BAROCLINIC)
      end if
      sim%use_prog_swe = .true.
      sim%use_prog_swe2 = .true.
      sim%prog_dt_s = 7200.0_dp
      if (present(pre_days)) then
        spin_d = max(0.0_dp, min(18.0_dp, pre_days))
        do d = 1, int(spin_d)
          call sphere_swe2_step(sim%prog_swe2, 86400.0_dp)
        end do
        if (spin_d - real(int(spin_d), dp) > 1.0e-6_dp) then
          call sphere_swe2_step(sim%prog_swe2, (spin_d - real(int(spin_d), dp)) * 86400.0_dp)
        end if
      end if
      call sync_prog_swe_to_earth(sim)
      sim%clouds = sim%clouds_tmp
      return
    end if

    call sphere_swe_init(sim%prog_swe, 96, 48, st)
    if (.not. status_is_ok(st)) return

    if (pid == SPHERE_PRESET_REAL_ATMO .or. &
        (sim%has_real_atmo .and. len_trim(mode_name) == 0)) then
      call sphere_swe_init_from_latlon(sim%prog_swe, sim%u_ms, sim%v_ms, &
           sim%nlon, sim%nlat, north_to_south=.true., elev_in=sim%elev_m)
    else
      call sphere_swe_init_preset(sim%prog_swe, pid)
    end if
    sim%use_prog_swe = .true.
    sim%prog_label = sphere_swe_preset_name(sim%prog_swe%preset_kind)
    sim%prog_dt_s = 7200.0_dp
    if (present(pre_days)) then
      spin_d = max(0.0_dp, min(10.0_dp, pre_days))
      do d = 1, int(spin_d)
        call sphere_swe_step(sim%prog_swe, 86400.0_dp)
      end do
      if (spin_d - real(int(spin_d), dp) > 1.0e-6_dp) then
        call sphere_swe_step(sim%prog_swe, (spin_d - real(int(spin_d), dp)) * 86400.0_dp)
      end if
    end if
    call sync_prog_swe_to_earth(sim)
    sim%clouds = min(1.0_sp, 0.14_sp + 0.80_sp * min(1.0_sp, abs(sim%vort) / 7.5e-5_sp))
  end subroutine earth_enable_prognostic

  !> Human-readable prognostic SWE status badge for Earth HUD & headless logs.
  pure function earth_prognostic_subtitle(sim) result(line)
    type(earth_sim_t), intent(in) :: sim
    character(len=96) :: line
    real(dp) :: hrs
    if (sim%use_prog_swe2) then
      hrs = sim%prog_swe2%sim_time_s / 3600.0_dp
      write(line, '(a,a,a,f6.1,a,f5.1,a)') '2L-SWE ', trim(sim%prog_label), &
           ' T+', hrs, 'h  maxV=', maxval(sim%speed_ms), 'm/s'
    else
      hrs = sim%prog_swe%sim_time_s / 3600.0_dp
      write(line, '(a,a,a,f6.1,a,f5.1,a)') 'SWE ', trim(sim%prog_label), &
           ' T+', hrs, 'h  maxV=', maxval(sim%speed_ms), 'm/s'
    end if
  end function earth_prognostic_subtitle

  !> Prognostic 4th-order RK4 spherical barotropic absolute-vorticity transport step:
  !>   d(zeta)/dt + (u / (a cos phi)) d(zeta)/dlam + (v / a) d(zeta + 2*Omega*sin phi)/dphi = 0
  !> on a latitude-longitude sphere (i=1..nlon periodic, j=1..nlat north-to-south).
  !> RK4 includes the imaginary axis up to |z| <= 2*sqrt(2), avoiding RK2 centered-advection growth.
  pure subroutine earth_step_barotropic(zeta, u_ms, v_ms, nlon, nlat, dt_sec)
    integer, intent(in) :: nlon, nlat
    real(dp), intent(inout) :: zeta(nlon, nlat)
    real(dp), intent(in) :: u_ms(nlon, nlat), v_ms(nlon, nlat), dt_sec
    real(dp), allocatable :: k1(:, :), k2(:, :), k3(:, :), k4(:, :), ztmp(:, :)

    if (nlon < 4 .or. nlat < 4) return
    if (.not. ieee_is_finite(dt_sec)) return
    if (dt_sec <= 0.0_dp) return
    allocate(k1(nlon, nlat), k2(nlon, nlat), k3(nlon, nlat), k4(nlon, nlat), ztmp(nlon, nlat))
    call barotropic_sphere_rhs(zeta, u_ms, v_ms, nlon, nlat, k1)
    ztmp = zeta + 0.5_dp * dt_sec * k1
    call barotropic_sphere_rhs(ztmp, u_ms, v_ms, nlon, nlat, k2)
    ztmp = zeta + 0.5_dp * dt_sec * k2
    call barotropic_sphere_rhs(ztmp, u_ms, v_ms, nlon, nlat, k3)
    ztmp = zeta + dt_sec * k3
    call barotropic_sphere_rhs(ztmp, u_ms, v_ms, nlon, nlat, k4)
    zeta = zeta + (dt_sec / 6.0_dp) * (k1 + 2.0_dp * k2 + 2.0_dp * k3 + k4)
    deallocate(k1, k2, k3, k4, ztmp)
  end subroutine earth_step_barotropic

  pure subroutine barotropic_sphere_rhs(zeta, u_ms, v_ms, nlon, nlat, dzdt)
    integer, intent(in) :: nlon, nlat
    real(dp), intent(in) :: zeta(nlon, nlat), u_ms(nlon, nlat), v_ms(nlon, nlat)
    real(dp), intent(out) :: dzdt(nlon, nlat)
    integer :: i, j, im, ip
    real(dp) :: dlam, dphi, lat_r, cphi, beta_s, dz_dlam, dz_dphi

    dlam = 2.0_dp * PI_DP / real(nlon, dp)
    dphi = PI_DP / real(nlat, dp)
    dzdt = 0.0_dp
    do j = 2, nlat - 1
      lat_r = (90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(nlat, dp)) * DEG2RAD
      cphi = max(0.08_dp, cos(lat_r))
      beta_s = 2.0_dp * EARTH_OMEGA * cphi / EARTH_RADIUS_M
      do i = 1, nlon
        im = merge(nlon, i - 1, i == 1)
        ip = merge(1, i + 1, i == nlon)
        dz_dlam = (zeta(ip, j) - zeta(im, j)) / (2.0_dp * dlam)
        ! Note j increases southward: d/dphi = -(zeta(i, j+1) - zeta(i, j-1)) / (2*dphi).
        dz_dphi = (zeta(i, j - 1) - zeta(i, j + 1)) / (2.0_dp * dphi)
        dzdt(i, j) = -(u_ms(i, j) / (EARTH_RADIUS_M * cphi)) * dz_dlam &
                     -(v_ms(i, j) / EARTH_RADIUS_M) * dz_dphi - beta_s * v_ms(i, j)
      end do
    end do
  end subroutine barotropic_sphere_rhs

  !> Spencer (1971) astronomical sub-solar longitude & declination [degrees] from UTC timestamp.
  !> Accurate to < 0.01 deg for declination and < 0.25 deg for sub-solar longitude (Equation of Time).
  pure subroutine earth_solar_from_utc(year, month, day, hour, minute, second, subsolar_lon, subsolar_lat)
    integer, intent(in) :: year, month, day, hour, minute, second
    real(dp), intent(out) :: subsolar_lon, subsolar_lat
    integer, parameter :: MDAYS(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    integer :: m, doy, m_cl, d_cl
    logical :: is_leap
    real(dp) :: utc_hr, gamma, decl_rad, eot_min

    is_leap = (mod(year, 4) == 0 .and. (mod(year, 100) /= 0 .or. mod(year, 400) == 0))
    m_cl = max(1, min(12, month))
    d_cl = max(1, min(31, day))
    doy = d_cl
    do m = 1, m_cl - 1
      doy = doy + MDAYS(m)
      if (m == 2 .and. is_leap) doy = doy + 1
    end do
    utc_hr = real(max(0, min(23, hour)), dp) + real(max(0, min(59, minute)), dp) / 60.0_dp + &
             real(max(0, min(59, second)), dp) / 3600.0_dp
    gamma = (2.0_dp * PI_DP / merge(366.0_dp, 365.0_dp, is_leap)) * (real(doy - 1, dp) + (utc_hr - 12.0_dp) / 24.0_dp)
    decl_rad = 0.006918_dp - 0.399912_dp * cos(gamma) + 0.070257_dp * sin(gamma) &
               - 0.006758_dp * cos(2.0_dp * gamma) + 0.000907_dp * sin(2.0_dp * gamma) &
               - 0.002697_dp * cos(3.0_dp * gamma) + 0.00148_dp * sin(3.0_dp * gamma)
    eot_min = 229.18_dp * (0.000075_dp + 0.001868_dp * cos(gamma) - 0.032077_dp * sin(gamma) &
              - 0.014615_dp * cos(2.0_dp * gamma) - 0.040849_dp * sin(2.0_dp * gamma))
    subsolar_lat = max(-23.45_dp, min(23.45_dp, decl_rad * RAD2DEG))
    subsolar_lon = wrap_lon(180.0_dp - 15.0_dp * (utc_hr + eot_min / 60.0_dp))
  end subroutine earth_solar_from_utc

  !> Parse ISO-8601 UTC timestamp (`YYYY-MM-DDTHH:MM:SSZ`, `YYYY-MM-DDTHH:MMZ`, or `YYYY-MM-DD`).
  pure subroutine earth_parse_utc(iso_str, year, month, day, hour, minute, second, ok)
    character(len=*), intent(in) :: iso_str
    integer, intent(out) :: year, month, day, hour, minute, second
    logical, intent(out) :: ok
    character(len=32) :: s
    integer :: n, ios

    year = 2026; month = 6; day = 21; hour = 12; minute = 0; second = 0
    ok = .false.
    s = adjustl(iso_str)
    n = len_trim(s)
    if (n < 10) return
    if (s(5:5) /= '-' .or. s(8:8) /= '-') return
    read(s(1:4), *, iostat=ios) year; if (ios /= 0) return
    read(s(6:7), *, iostat=ios) month; if (ios /= 0) return
    read(s(9:10), *, iostat=ios) day; if (ios /= 0) return
    if (year < 1900 .or. year > 2200 .or. month < 1 .or. month > 12 .or. day < 1 .or. day > 31) return
    if (n >= 16) then
      if (s(11:11) /= 'T' .and. s(11:11) /= 't' .and. s(11:11) /= ' ') return
      if (s(14:14) /= ':') return
      read(s(12:13), *, iostat=ios) hour; if (ios /= 0) return
      read(s(15:16), *, iostat=ios) minute; if (ios /= 0) return
      if (n >= 19 .and. s(17:17) == ':') then
        read(s(18:19), *, iostat=ios) second; if (ios /= 0) return
      end if
      if (hour < 0 .or. hour > 23 .or. minute < 0 .or. minute > 59 .or. second < 0 .or. second > 59) return
    else if (n == 10) then
      hour = 12; minute = 0; second = 0
    else
      return
    end if
    ok = .true.
  end subroutine earth_parse_utc

  !> Pin Earth solar terminator to exact UTC astronomical sub-solar position.
  subroutine earth_set_utc(sim, iso_str, st)
    type(earth_sim_t), intent(inout) :: sim
    character(len=*), intent(in) :: iso_str
    type(status_t), intent(out) :: st
    integer :: yr, mo, dy, hr, mn, sc
    logical :: ok

    call earth_parse_utc(iso_str, yr, mo, dy, hr, mn, sc, ok)
    if (.not. ok) then
      st = status_fail(STAT_INVALID_ARG, 'earth: invalid --utc timestamp (expected YYYY-MM-DDTHH:MM:SSZ)')
      return
    end if
    call earth_solar_from_utc(yr, mo, dy, hr, mn, sc, sim%sun_lon_deg, sim%sun_lat_deg)
    sim%use_utc_sun = .true.
    write(sim%utc_label, '(i4.4,a,i2.2,a,i2.2,a,i2.2,a,i2.2,a)') &
         yr, '-', mo, '-', dy, 'T', hr, ':', mn, 'Z'
    st = status_ok()
  end subroutine earth_set_utc

  !> Set and safely clamp Earth camera longitude, latitude, and zoom factor.
  pure subroutine earth_set_camera(sim, lon_deg, lat_deg, zoom_factor)
    type(earth_sim_t), intent(inout) :: sim
    real(dp), intent(in), optional :: lon_deg, lat_deg, zoom_factor

    if (present(lon_deg)) then
      if (ieee_is_finite(lon_deg)) sim%cam_lon_deg = wrap_lon(lon_deg)
    end if
    if (present(lat_deg)) then
      if (ieee_is_finite(lat_deg)) sim%cam_lat_deg = max(-89.5_dp, min(89.5_dp, lat_deg))
    end if
    if (present(zoom_factor)) then
      if (ieee_is_finite(zoom_factor)) sim%cam_zoom = max(0.6_dp, min(3.5_dp, zoom_factor))
    end if
  end subroutine earth_set_camera

  !> Geographically realistic global human population-corridor night-light density in [0, 1].
  pure real(dp) function earth_city_density(lon, lat) result(d)
    real(dp), intent(in) :: lon, lat

    d = 0.08_dp * exp(-((lat - 28.0_dp) / 30.0_dp)**2)
    ! US Northeast Corridor, Midwest/Great Lakes, West Coast, Gulf/Florida, Mexico City.
    if (lon >= -130.0_dp .and. lon <= -60.0_dp .and. lat >= 14.0_dp .and. lat <= 52.0_dp) then
      d = max(d, 0.96_dp * exp(-(((lon + 75.5_dp) / 5.5_dp)**2 + ((lat - 40.5_dp) / 3.8_dp)**2)))
      d = max(d, 0.78_dp * exp(-(((lon + 86.0_dp) / 8.0_dp)**2 + ((lat - 41.0_dp) / 4.5_dp)**2)))
      d = max(d, 0.86_dp * exp(-(((lon + 120.5_dp) / 3.5_dp)**2 + ((lat - 37.5_dp) / 6.8_dp)**2)))
      d = max(d, 0.72_dp * exp(-(((lon + 95.0_dp) / 7.5_dp)**2 + ((lat - 29.5_dp) / 4.2_dp)**2)))
      d = max(d, 0.76_dp * exp(-(((lon + 81.5_dp) / 3.5_dp)**2 + ((lat - 27.5_dp) / 3.8_dp)**2)))
      d = max(d, 0.84_dp * exp(-(((lon + 99.1_dp) / 3.5_dp)**2 + ((lat - 19.4_dp) / 2.6_dp)**2)))
    end if
    ! Western & Central Europe, Italy/Po Valley, Iberia, UK, Moscow.
    if (lon >= -11.0_dp .and. lon <= 48.0_dp .and. lat >= 35.0_dp .and. lat <= 62.0_dp) then
      d = max(d, 0.96_dp * exp(-(((lon - 4.5_dp) / 7.5_dp)**2 + ((lat - 50.5_dp) / 4.2_dp)**2)))
      d = max(d, 0.86_dp * exp(-(((lon - 12.0_dp) / 5.5_dp)**2 + ((lat - 44.5_dp) / 3.8_dp)**2)))
      d = max(d, 0.72_dp * exp(-(((lon + 3.5_dp) / 5.0_dp)**2 + ((lat - 40.2_dp) / 3.2_dp)**2)))
      d = max(d, 0.76_dp * exp(-(((lon - 21.0_dp) / 7.0_dp)**2 + ((lat - 50.5_dp) / 4.5_dp)**2)))
      d = max(d, 0.84_dp * exp(-(((lon - 37.6_dp) / 4.8_dp)**2 + ((lat - 55.7_dp) / 3.2_dp)**2)))
    end if
    ! Nile Delta & River Valley (Cairo -> Aswan), Levant, Persian Gulf, Lagos, Johannesburg.
    if (lon >= -8.0_dp .and. lon <= 60.0_dp .and. lat >= -32.0_dp .and. lat <= 36.0_dp) then
      d = max(d, 0.96_dp * exp(-(((lon - 31.3_dp) / 2.2_dp)**2 + ((lat - 30.2_dp) / 2.2_dp)**2)))
      d = max(d, 0.82_dp * ridge_m(lon, lat, 31.2_dp, 30.0_dp, 32.8_dp, 24.0_dp, 1.3_dp, 1.0_dp))
      d = max(d, 0.74_dp * exp(-(((lon - 51.5_dp) / 6.0_dp)**2 + ((lat - 25.5_dp) / 3.2_dp)**2)))
      d = max(d, 0.72_dp * exp(-(((lon - 3.5_dp) / 4.0_dp)**2 + ((lat - 6.8_dp) / 2.8_dp)**2)))
      d = max(d, 0.76_dp * exp(-(((lon - 28.0_dp) / 3.5_dp)**2 + ((lat + 26.2_dp) / 2.8_dp)**2)))
    end if
    ! India (Indo-Gangetic Plain, Mumbai, Bengaluru), East China, Korea, Japan, Java.
    if (lon >= 68.0_dp .and. lon <= 146.0_dp .and. lat >= -10.0_dp .and. lat <= 45.0_dp) then
      d = max(d, 0.94_dp * exp(-(((lon - 79.0_dp) / 7.5_dp)**2 + ((lat - 26.5_dp) / 4.5_dp)**2)))
      d = max(d, 0.84_dp * exp(-(((lon - 75.5_dp) / 5.0_dp)**2 + ((lat - 16.5_dp) / 5.5_dp)**2)))
      d = max(d, 0.96_dp * exp(-(((lon - 118.5_dp) / 6.5_dp)**2 + ((lat - 33.5_dp) / 6.5_dp)**2)))
      d = max(d, 0.90_dp * exp(-(((lon - 113.5_dp) / 4.5_dp)**2 + ((lat - 23.0_dp) / 3.5_dp)**2)))
      d = max(d, 0.95_dp * exp(-(((lon - 137.5_dp) / 4.2_dp)**2 + ((lat - 35.8_dp) / 3.2_dp)**2)))
      d = max(d, 0.86_dp * exp(-(((lon - 127.5_dp) / 2.5_dp)**2 + ((lat - 36.8_dp) / 2.4_dp)**2)))
      d = max(d, 0.82_dp * exp(-(((lon - 110.0_dp) / 4.5_dp)**2 + ((lat + 7.2_dp) / 1.8_dp)**2)))
    end if
    ! South America (Sao Paulo/Rio, Buenos Aires) & Australia (Sydney/Melbourne).
    if (lon >= -68.0_dp .and. lon <= -38.0_dp .and. lat >= -40.0_dp .and. lat <= -14.0_dp) then
      d = max(d, 0.88_dp * exp(-(((lon + 45.5_dp) / 4.5_dp)**2 + ((lat + 23.2_dp) / 3.4_dp)**2)))
      d = max(d, 0.82_dp * exp(-(((lon + 58.4_dp) / 3.5_dp)**2 + ((lat + 34.6_dp) / 2.6_dp)**2)))
    end if
    if (lon >= 140.0_dp .and. lon <= 155.0_dp .and. lat >= -40.0_dp .and. lat <= -25.0_dp) then
      d = max(d, 0.78_dp * exp(-(((lon - 149.5_dp) / 4.0_dp)**2 + ((lat + 35.5_dp) / 3.6_dp)**2)))
    end if
  end function earth_city_density

  !> Spherical cos(lat)-aware Line Integral Convolution (LIC) wind texture sample in [0, 1].
  pure real(dp) function earth_wind_lic(sim, lon_in, lat_in) result(val)
    type(earth_sim_t), intent(in) :: sim
    real(dp), intent(in) :: lon_in, lat_in
    real(dp) :: lon_p, lat_p, u_v, v_v, spd, cl, acc, wsum, w, ex, ey, ez, ds_deg, ph
    integer :: dir, stp

    acc = 0.0_dp; wsum = 0.0_dp
    ds_deg = 0.72_dp
    ph = real(sim%step_count, dp) * 0.22_dp
    do dir = -1, 1, 2
      lon_p = lon_in; lat_p = lat_in
      do stp = 0, 5
        if (dir == 1 .and. stp == 0) cycle
        cl = cos(lat_p * DEG2RAD)
        ex = cl * cos(lon_p * DEG2RAD)
        ey = cl * sin(lon_p * DEG2RAD)
        ez = sin(lat_p * DEG2RAD)
        w = 1.0_dp - real(stp, dp) / 6.0_dp
        acc = acc + w * vnoise3_dp(ex * 54.0_dp + ph * 0.15_dp, ey * 54.0_dp - ph * 0.10_dp, ez * 54.0_dp)
        wsum = wsum + w
        call sample_wind_deg(sim, lon_p, lat_p, u_v, v_v)
        spd = hypot(u_v, v_v)
        if (spd < 0.5_dp) exit
        lon_p = wrap_lon(lon_p + real(dir, dp) * ds_deg * (u_v / max(0.5_dp, spd)) / max(0.22_dp, cl))
        lat_p = max(-86.0_dp, min(86.0_dp, lat_p + real(dir, dp) * ds_deg * (v_v / max(0.5_dp, spd))))
      end do
    end do
    val = max(0.0_dp, min(1.0_dp, (acc / max(1.0e-6_dp, wsum) - 0.44_dp) * 2.2_dp))
  end function earth_wind_lic

  !> Wind-speed color ramp for curved spherical drifter ribbons (seafoam -> ice-cyan -> gold-white).
  pure subroutine earth_ribbon_rgb(spd_ms, rgb)
    real(dp), intent(in) :: spd_ms
    integer, intent(out) :: rgb(3)
    real(dp) :: t

    t = max(0.0_dp, min(1.0_dp, (spd_ms - 8.0_dp) / 48.0_dp))
    if (t < 0.5_dp) then
      t = t * 2.0_dp
      rgb(1) = nint(156.0_dp + 38.0_dp * t)
      rgb(2) = nint(238.0_dp + 12.0_dp * t)
      rgb(3) = nint(228.0_dp + 27.0_dp * t)
    else
      t = (t - 0.5_dp) * 2.0_dp
      rgb(1) = nint(194.0_dp + 61.0_dp * t)
      rgb(2) = nint(250.0_dp -  6.0_dp * t)
      rgb(3) = nint(255.0_dp - 65.0_dp * t)
    end if
  end subroutine earth_ribbon_rgb

end module swirltran_earth
