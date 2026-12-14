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
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_palette, only: palette_lut_t, LUT_SIZE, DISPLAY_OLED, DISPLAY_CRT, &
       DISPLAY_VECTOR, DISPLAY_LCD
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform64
  use swirltran_scene_display, only: scene_is_nodata
  implicit none
  private

  public :: EARTH_RADIUS_M, EARTH_OMEGA
  public :: EARTH_PROJ_GLOBE, EARTH_PROJ_MAP
  public :: EARTH_LAYER_WIND, EARTH_LAYER_CLOUDS, EARTH_LAYER_TEMP, &
            EARTH_LAYER_VORT, EARTH_LAYER_DATA
  public :: EARTH_NUM_LAYERS
  public :: EARTH_DIS_NONE, EARTH_DIS_HURRICANE, EARTH_DIS_METEOR, &
            EARTH_DIS_VOLCANO, EARTH_DIS_POLAR, EARTH_DIS_SOLAR, &
            EARTH_DIS_TSUNAMI, EARTH_NUM_DISASTERS, MAX_DISASTERS
  public :: earth_sim_t
  public :: earth_coriolis_f, earth_rh_phase_speed, earth_rh_wind, earth_rh_vorticity
  public :: earth_is_land_deg, earth_layer_name, earth_proj_name
  public :: earth_disaster_name, earth_disaster_from_name
  public :: earth_trigger_disaster, earth_clear_disasters
  public :: earth_init, earth_destroy, earth_step, earth_attach_grid
  public :: earth_render_rgb, earth_render_scalar

  real(dp), parameter :: PI_DP          = 3.14159265358979323846_dp
  real(dp), parameter :: DEG2RAD        = PI_DP / 180.0_dp
  real(dp), parameter :: RAD2DEG        = 180.0_dp / PI_DP
  real(dp), parameter :: EARTH_RADIUS_M = 6.37122e6_dp
  real(dp), parameter :: EARTH_OMEGA    = 7.2921159e-5_dp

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

  integer, parameter :: N_STORMS   = 6
  integer, parameter :: N_DRIFTERS = 560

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
    real(dp) :: sun_lon_deg = -75.0_dp
    logical :: auto_spin = .true.
    logical :: show_drifters = .true.
    logical :: show_grid = .true.
    integer :: proj = EARTH_PROJ_GLOBE
    integer :: layer = EARTH_LAYER_WIND
    logical :: has_ext_data = .false.
    character(len=128) :: ext_label = ''
    integer :: ext_missing = 0, ext_nx = 0, ext_ny = 0
    logical, allocatable :: ext_covered(:, :)
    real(sp) :: ext_min = 0.0_sp
    real(sp) :: ext_max = 1.0_sp

    ! Global equirectangular grids: i=1..nlon (-180..+180), j=1..nlat (+90..-90, top=North).
    logical, allocatable :: land(:, :)
    logical, allocatable :: coast(:, :)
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
    integer :: d_age(N_DRIFTERS) = 0
    integer :: d_max(N_DRIFTERS) = 40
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

  !> Built-in pure-Fortran world continental landmask (lon in [-180,180], lat in [-90,90]).
  pure logical function earth_is_land_deg(lon_in, lat_in) result(is_land)
    real(dp), intent(in) :: lon_in, lat_in
    real(dp) :: lon, lat

    is_land = .false.
    lat = lat_in
    if (lat < -90.0_dp .or. lat > 90.0_dp) return
    lon = modulo(lon_in + 180.0_dp, 360.0_dp) - 180.0_dp

    ! Antarctica + Antarctic Peninsula.
    if (lat <= -71.0_dp) then
      is_land = .true.
      return
    end if
    if (lat <= -64.0_dp .and. lon >= -66.0_dp .and. lon <= -54.0_dp) then
      is_land = .true.
      return
    end if
    if (lat <= -67.0_dp .and. lon >= 45.0_dp .and. lon <= 145.0_dp) then
      is_land = .true.
      return
    end if

    ! North America (Alaska, Canada, US, Mexico, Central America).
    if (lon >= -168.0_dp .and. lon <= -52.0_dp .and. lat >= 7.0_dp .and. lat <= 73.0_dp) then
      block
        real(dp), parameter :: na_x(26) = [ &
             -166.0_dp, -156.0_dp, -140.0_dp, -124.0_dp, -96.0_dp, -92.0_dp, &
             -82.0_dp,  -78.0_dp,  -64.0_dp,  -54.0_dp,  -60.0_dp, -67.0_dp, &
             -74.0_dp,  -81.0_dp,  -80.0_dp,  -83.0_dp,  -90.0_dp, -97.0_dp, &
             -96.0_dp,  -87.0_dp,  -78.0_dp,  -84.0_dp, -105.0_dp,-116.0_dp, &
             -124.0_dp, -150.0_dp ]
        real(dp), parameter :: na_y(26) = [ &
              60.0_dp,   71.0_dp,   69.0_dp,   70.0_dp,   68.0_dp,  60.0_dp, &
              53.0_dp,   62.0_dp,   60.0_dp,   52.0_dp,   46.0_dp,  44.0_dp, &
              40.0_dp,   31.0_dp,   25.0_dp,   29.0_dp,   29.0_dp,  26.0_dp, &
              19.0_dp,   15.0_dp,    8.0_dp,   10.0_dp,   19.0_dp,  32.0_dp, &
              48.0_dp,   60.0_dp ]
        if (pip_lonlat(lon, lat, na_x, na_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! Greenland.
    if (lon >= -74.0_dp .and. lon <= -11.0_dp .and. lat >= 59.0_dp .and. lat <= 84.0_dp) then
      block
        real(dp), parameter :: gl_x(9) = [ &
             -52.0_dp, -68.0_dp, -55.0_dp, -30.0_dp, -14.0_dp, -21.0_dp, -35.0_dp, -44.0_dp, -49.0_dp ]
        real(dp), parameter :: gl_y(9) = [ &
              64.0_dp,  76.0_dp,  82.0_dp,  83.0_dp,  78.0_dp,  70.0_dp,  66.0_dp,  60.0_dp,  61.0_dp ]
        if (pip_lonlat(lon, lat, gl_x, gl_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! South America.
    if (lon >= -82.0_dp .and. lon <= -34.0_dp .and. lat >= -56.0_dp .and. lat <= 13.0_dp) then
      block
        real(dp), parameter :: sa_x(16) = [ &
             -78.0_dp, -72.0_dp, -62.0_dp, -50.0_dp, -35.0_dp, -38.5_dp, -41.5_dp, -49.0_dp, &
             -57.5_dp, -65.0_dp, -67.0_dp, -73.0_dp, -73.0_dp, -71.0_dp, -81.0_dp, -80.0_dp ]
        real(dp), parameter :: sa_y(16) = [ &
               9.0_dp,  12.0_dp,  10.0_dp,   1.0_dp,  -6.0_dp, -15.0_dp, -22.5_dp, -28.0_dp, &
             -38.0_dp, -45.0_dp, -55.0_dp, -52.0_dp, -40.0_dp, -18.0_dp,  -5.0_dp,   2.0_dp ]
        if (pip_lonlat(lon, lat, sa_x, sa_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! Europe (mainland including Scandinavia, Iberia, Italy, Balkans).
    if (lon >= -10.0_dp .and. lon <= 45.0_dp .and. lat >= 35.0_dp .and. lat <= 72.0_dp) then
      block
        real(dp), parameter :: eu_x(21) = [ &
              -9.0_dp,  -9.0_dp,  -2.0_dp,   2.0_dp,   9.0_dp,   5.0_dp,  12.0_dp,  28.0_dp, &
              44.0_dp,  44.0_dp,  38.0_dp,  28.0_dp,  23.0_dp,  19.0_dp,  16.0_dp,  13.0_dp, &
              10.0_dp,   5.0_dp,   3.0_dp,  -5.0_dp,  -9.0_dp ]
        real(dp), parameter :: eu_y(21) = [ &
              37.0_dp,  43.0_dp,  43.0_dp,  49.0_dp,  54.0_dp,  60.0_dp,  68.0_dp,  71.0_dp, &
              67.0_dp,  46.0_dp,  45.0_dp,  41.0_dp,  37.0_dp,  40.0_dp,  39.0_dp,  44.0_dp, &
              44.0_dp,  43.0_dp,  41.0_dp,  36.0_dp,  37.0_dp ]
        if (pip_lonlat(lon, lat, eu_x, eu_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! UK & Ireland + Iceland.
    if (lon >= -10.5_dp .and. lon <= 2.0_dp .and. lat >= 50.0_dp .and. lat <= 59.0_dp) then
      block
        real(dp), parameter :: uk_x(7) = [-6.0_dp, -5.0_dp, -1.5_dp, 1.8_dp, 1.2_dp, -5.5_dp, -9.5_dp]
        real(dp), parameter :: uk_y(7) = [50.2_dp, 58.6_dp, 57.5_dp, 52.5_dp, 51.0_dp, 50.2_dp, 53.0_dp]
        if (pip_lonlat(lon, lat, uk_x, uk_y)) then
          is_land = .true.
          return
        end if
      end block
    end if
    ! Iceland (diamond polygon).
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

    ! Africa.
    if (lon >= -18.0_dp .and. lon <= 52.0_dp .and. lat >= -35.5_dp .and. lat <= 37.5_dp) then
      block
        real(dp), parameter :: af_x(21) = [ &
              -6.0_dp,  10.0_dp,  12.0_dp,  25.0_dp,  33.0_dp,  39.0_dp,  43.0_dp,  51.0_dp, &
              41.0_dp,  40.0_dp,  33.0_dp,  28.0_dp,  19.0_dp,  15.0_dp,  12.0_dp,   9.0_dp, &
               2.0_dp,  -8.0_dp, -17.0_dp, -16.0_dp, -10.0_dp ]
        real(dp), parameter :: af_y(21) = [ &
              36.0_dp,  37.0_dp,  33.0_dp,  32.0_dp,  31.0_dp,  20.0_dp,  12.0_dp,  11.0_dp, &
              -2.0_dp, -15.0_dp, -26.0_dp, -33.0_dp, -35.0_dp, -26.0_dp, -16.0_dp,  -1.0_dp, &
               6.0_dp,   5.0_dp,  15.0_dp,  21.0_dp,  31.0_dp ]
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

    ! Asia (Arabia, Anatolia, India, SE Asia, China, Korea, Siberia, Kamchatka).
    if (lon >= 26.0_dp .and. lon <= 179.0_dp .and. lat >= 1.0_dp .and. lat <= 78.0_dp) then
      block
        real(dp), parameter :: as_x(30) = [ &
              44.0_dp,  60.0_dp,  75.0_dp, 105.0_dp, 138.0_dp, 175.0_dp, 165.0_dp, 162.0_dp, &
             156.0_dp, 141.0_dp, 136.0_dp, 129.0_dp, 126.0_dp, 121.0_dp, 122.0_dp, 114.0_dp, &
             109.0_dp, 104.0_dp, 100.0_dp,  98.0_dp,  90.0_dp,  80.0_dp,  77.0_dp,  68.0_dp, &
              57.0_dp,  59.0_dp,  44.0_dp,  35.0_dp,  27.0_dp,  40.0_dp ]
        real(dp), parameter :: as_y(30) = [ &
              67.0_dp,  70.0_dp,  73.0_dp,  77.0_dp,  72.0_dp,  66.0_dp,  60.0_dp,  55.0_dp, &
              51.0_dp,  54.0_dp,  44.0_dp,  35.0_dp,  38.0_dp,  39.0_dp,  31.0_dp,  22.0_dp, &
              12.0_dp,   2.0_dp,  13.0_dp,  16.0_dp,  22.0_dp,  13.0_dp,   8.0_dp,  24.0_dp, &
              25.0_dp,  22.0_dp,  13.0_dp,  28.0_dp,  39.0_dp,  46.0_dp ]
        if (pip_lonlat(lon, lat, as_x, as_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! Japan archipelago.
    if (lon >= 129.0_dp .and. lon <= 146.0_dp .and. lat >= 31.0_dp .and. lat <= 45.5_dp) then
      if (abs((lon - 138.6_dp) - 0.72_dp * (lat - 36.2_dp)) < 2.6_dp) then
        is_land = .true.
        return
      end if
    end if

    ! Maritime Continent: Sumatra, Borneo, Papua New Guinea, Philippines.
    if (lon >= 95.0_dp .and. lon <= 106.0_dp .and. lat >= -6.0_dp .and. lat <= 5.5_dp) then
      if (abs((lon - 101.0_dp) + 0.85_dp * lat) < 2.2_dp) then
        is_land = .true.; return
      end if
    end if
    if (lon >= 109.0_dp .and. lon <= 119.0_dp .and. lat >= -3.5_dp .and. lat <= 6.5_dp) then
      is_land = .true.; return
    end if
    if (lon >= 131.0_dp .and. lon <= 150.0_dp .and. lat >= -10.0_dp .and. lat <= -1.0_dp) then
      if (abs((lat + 5.0_dp) + 0.30_dp * (lon - 140.0_dp)) < 3.0_dp) then
        is_land = .true.; return
      end if
    end if
    if (lon >= 119.5_dp .and. lon <= 126.5_dp .and. lat >= 6.0_dp .and. lat <= 18.5_dp) then
      if (abs(lon - 122.5_dp) < 2.2_dp) then
        is_land = .true.; return
      end if
    end if

    ! Australia.
    if (lon >= 112.0_dp .and. lon <= 154.5_dp .and. lat >= -40.0_dp .and. lat <= -10.5_dp) then
      block
        real(dp), parameter :: au_x(12) = [ &
             114.0_dp, 122.0_dp, 131.0_dp, 136.0_dp, 142.0_dp, 146.0_dp, &
             153.5_dp, 150.0_dp, 141.0_dp, 131.0_dp, 115.0_dp, 113.0_dp ]
        real(dp), parameter :: au_y(12) = [ &
             -22.0_dp, -17.0_dp, -12.0_dp, -15.0_dp, -11.0_dp, -18.0_dp, &
             -28.0_dp, -37.5_dp, -38.0_dp, -32.0_dp, -34.0_dp, -26.0_dp ]
        if (pip_lonlat(lon, lat, au_x, au_y)) then
          is_land = .true.
          return
        end if
      end block
    end if

    ! New Zealand.
    if (lon >= 166.5_dp .and. lon <= 178.5_dp .and. lat >= -47.0_dp .and. lat <= -34.5_dp) then
      if (abs((lon - 172.5_dp) - 0.72_dp * (lat + 41.0_dp)) < 1.8_dp) then
        is_land = .true.
        return
      end if
    end if

    ! Cuba (curved crescent polygon).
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
  end function earth_is_land_deg

  !> Initialize global weather viewer and precompute world land/coast masks.
  subroutine earth_init(sim, nlon, nlat, seed, st)
    type(earth_sim_t), intent(out) :: sim
    integer, intent(in) :: nlon, nlat
    integer(i64), intent(in) :: seed
    type(status_t), intent(out) :: st
    integer :: i, j, im, ip, jm, jp, k
    real(dp) :: lon_d, lat_d, u1, u2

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
    sim%cam_lon_deg = -38.0_dp
    sim%cam_lat_deg = 22.0_dp
    sim%sun_lon_deg = -60.0_dp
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
    allocate(sim%u_ms(nlon, nlat), sim%v_ms(nlon, nlat), sim%speed_ms(nlon, nlat))
    allocate(sim%clouds(nlon, nlat), sim%clouds_tmp(nlon, nlat))
    allocate(sim%temp_c(nlon, nlat), sim%vort(nlon, nlat))

    ! Build world continental landmask and 1-cell coastline outline.
    do j = 1, nlat
      lat_d = 90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(nlat, dp)
      do i = 1, nlon
        lon_d = -180.0_dp + (real(i, dp) - 0.5_dp) * 360.0_dp / real(nlon, dp)
        sim%land(i, j) = earth_is_land_deg(lon_d, lat_d)
      end do
    end do

    sim%coast = .false.
    do j = 1, nlat
      jm = max(1, j - 1)
      jp = min(nlat, j + 1)
      do i = 1, nlon
        im = merge(nlon, i - 1, i == 1)
        ip = merge(1, i + 1, i == nlon)
        if (sim%land(i, j)) then
          if ((.not. sim%land(im, j)) .or. (.not. sim%land(ip, j)) .or. &
              (.not. sim%land(i, jm)) .or. (.not. sim%land(i, jp))) then
            sim%coast(i, j) = .true.
          end if
        end if
      end do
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
    if (allocated(sim%u_ms)) deallocate(sim%u_ms)
    if (allocated(sim%v_ms)) deallocate(sim%v_ms)
    if (allocated(sim%speed_ms)) deallocate(sim%speed_ms)
    if (allocated(sim%clouds)) deallocate(sim%clouds)
    if (allocated(sim%clouds_tmp)) deallocate(sim%clouds_tmp)
    if (allocated(sim%temp_c)) deallocate(sim%temp_c)
    if (allocated(sim%vort)) deallocate(sim%vort)
    if (allocated(sim%ext_field)) deallocate(sim%ext_field)
    if (allocated(sim%ext_covered)) deallocate(sim%ext_covered)
    sim%nlon = 0
    sim%nlat = 0
    sim%has_ext_data = .false.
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
          v00 = merge(real(grid(ix0, iy0), dp), 0.0_dp, ok00)
          v10 = merge(real(grid(ix1, iy0), dp), 0.0_dp, ok10)
          v01 = merge(real(grid(ix0, iy1), dp), 0.0_dp, ok01)
          v11 = merge(real(grid(ix1, iy1), dp), 0.0_dp, ok11)
          vsum = w00 * v00 + w10 * v10 + w01 * v01 + w11 * v11
          val = vsum / wsum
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
    sim%sun_lon_deg = wrap_lon(sim%sun_lon_deg - 0.6_dp)
    if (sim%auto_spin .and. sim%proj == EARTH_PROJ_GLOBE) then
      sim%cam_lon_deg = wrap_lon(sim%cam_lon_deg + 1.15_dp)
    end if

    call earth_recompute_atmosphere(sim, init_clouds=.false.)

    ! Semi-Lagrangian spherical cloud advection + ITCZ/cyclone condensation relaxation.
    do j = 1, sim%nlat
      cphi = max(0.18_dp, cos((90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / &
                 real(sim%nlat, dp)) * DEG2RAD))
      do i = 1, sim%nlon
        dlon_deg = (real(sim%u_ms(i, j), dp) * dt_sec * 3.0_dp) / &
                   (EARTH_RADIUS_M * cphi) * RAD2DEG
        dlat_deg = (real(sim%v_ms(i, j), dp) * dt_sec * 3.0_dp) / EARTH_RADIUS_M * RAD2DEG
        src_i = real(i, dp) - dlon_deg * real(sim%nlon, dp) / 360.0_dp
        src_j = real(j, dp) + dlat_deg * real(sim%nlat, dp) / 180.0_dp
        cl_adv = sample_global_sp(sim%clouds, sim%nlon, sim%nlat, src_i, src_j)
        cl_eq  = equilibrium_cloud_cell(sim, i, j)
        sim%clouds_tmp(i, j) = max(0.0_sp, min(1.0_sp, 0.88_sp * cl_adv + 0.12_sp * cl_eq))
      end do
    end do
    sim%clouds = sim%clouds_tmp

    ! Advance spherical wind-stream drifters with RK2 on the sphere.
    do k = 1, N_DRIFTERS
      sim%d_plon(k) = sim%d_lon(k)
      sim%d_plat(k) = sim%d_lat(k)
      call sample_wind_deg(sim, sim%d_lon(k), sim%d_lat(k), u_m, v_m)
      cphi = max(0.18_dp, cos(sim%d_lat(k) * DEG2RAD))
      dlon_deg = (u_m * dt_sec * 3.2_dp) / (EARTH_RADIUS_M * cphi) * RAD2DEG
      dlat_deg = (v_m * dt_sec * 3.2_dp) / EARTH_RADIUS_M * RAD2DEG
      call sample_wind_deg(sim, wrap_lon(sim%d_lon(k) + 0.5_dp * dlon_deg), &
                           max(-84.0_dp, min(84.0_dp, sim%d_lat(k) + 0.5_dp * dlat_deg)), u_b, v_b)
      cphi = max(0.18_dp, cos(max(-84.0_dp, min(84.0_dp, sim%d_lat(k) + 0.5_dp * dlat_deg)) * DEG2RAD))
      sim%d_lon(k) = wrap_lon(sim%d_lon(k) + (u_b * dt_sec * 3.2_dp) / (EARTH_RADIUS_M * cphi) * RAD2DEG)
      sim%d_lat(k) = max(-84.0_dp, min(84.0_dp, &
                     sim%d_lat(k) + (v_b * dt_sec * 3.2_dp) / EARTH_RADIUS_M * RAD2DEG))
      sim%d_age(k) = sim%d_age(k) + 1
      if (sim%d_age(k) >= sim%d_max(k) .or. abs(sim%d_lat(k)) > 82.0_dp) then
        call rng_uniform64(sim%rng, u1)
        call rng_uniform64(sim%rng, u2)
        sim%d_lon(k) = -180.0_dp + 360.0_dp * u1
        sim%d_lat(k) = asin(max(-0.95_dp, min(0.95_dp, 2.0_dp * u2 - 1.0_dp))) * RAD2DEG
        sim%d_plon(k) = sim%d_lon(k)
        sim%d_plat(k) = sim%d_lat(k)
        sim%d_age(k) = 0
      end if
    end do
  end subroutine earth_step

  !> Render the 3D Spinning Earth Globe or 2D Equirectangular World Map into an
  !> RGB byte image rgb(3, out_w, out_h) in [0, 255].
  subroutine earth_render_rgb(sim, lut, disp_profile, rgb, out_w, out_h, pixel_aspect)
    type(earth_sim_t), intent(in) :: sim
    type(palette_lut_t), intent(in) :: lut
    integer, intent(in) :: disp_profile, out_w, out_h
    integer, intent(out) :: rgb(3, out_w, out_h)
    real(dp), intent(in), optional :: pixel_aspect
    real(dp) :: pasp, cx, cy, rad, inv_rad, xn, yn, r2, z, rho, cov, aa_rim
    real(dp) :: phi0, lam0, sp0, cp0, lat_r, lon_r, lat_d, lon_d, clat, slat, denom_l
    real(dp) :: fi, fj, limb, sun_dot, sun_day, twi, shade, wf, gl_val, scan_f, sun_lon_r
    real(dp) :: ex, ey, ez, dis_ux(MAX_DISASTERS), dis_uy(MAX_DISASTERS), dis_uz(MAX_DISASTERS)
    integer :: px, py, ii, jj, kidx, base_rgb(3), w_rgb(3), acc_rgb(3), out_c(3), sp_c(3), k
    integer :: x0, y0, x1, y1, s, nsteps, dx, dy, max_jump2, dr_rad, ox, oy
    real(dp) :: sx, sy, c_lon, c_lat, s_lon, s_lat, vx, vy, vz, d_vis, x_p, y_p, d_r2, ice_f
    logical :: on_land, on_coast, on_grid, hi_res
    logical, allocatable :: h_land(:, :)
    integer :: star_h

    pasp = 1.0_dp
    if (present(pixel_aspect)) pasp = max(0.3_dp, min(3.0_dp, pixel_aspect))
    hi_res = (out_w > sim%nlon)
    acc_rgb = lut%rgb(:, 220)
    sun_lon_r = sim%sun_lon_deg * DEG2RAD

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
      rad = 0.455_dp * min(real(out_w, dp) * pasp, real(out_h, dp))
      inv_rad = 1.0_dp / max(1.0_dp, rad)
      lam0 = sim%cam_lon_deg * DEG2RAD
      phi0 = sim%cam_lat_deg * DEG2RAD
      sp0 = sin(phi0)
      cp0 = cos(phi0)
      aa_rim = (1.0_dp + 1.5_dp * inv_rad)**2

      ! Single-pass HiDPI landmask (1 PIP/pixel instead of 5 -> 5x faster & uniform 1px shore!).
      if (hi_res) then
        allocate(h_land(out_w, out_h))
        h_land = .false.
        do py = 1, out_h
          yn = (cy - real(py, dp)) * inv_rad
          do px = 1, out_w
            xn = (real(px, dp) - cx) * pasp * inv_rad
            r2 = xn * xn + yn * yn
            if (r2 > aa_rim) cycle
            z = sqrt(max(0.0_dp, 1.0_dp - min(1.0_dp, r2)))
            lat_r = asin(max(-1.0_dp, min(1.0_dp, z * sp0 + yn * cp0)))
            denom_l = z * cp0 - yn * sp0
            if (abs(xn) + abs(denom_l) > 1.0e-12_dp) then
              lon_r = lam0 + atan2(xn, denom_l)
            else
              lon_r = lam0
            end if
            h_land(px, py) = earth_is_land_deg(wrap_lon(lon_r * RAD2DEG), lat_r * RAD2DEG)
          end do
        end do
      end if

      do py = 1, out_h
        yn = (cy - real(py, dp)) * inv_rad
        scan_f = 1.0_dp
        if (disp_profile == DISPLAY_CRT .and. mod(py, 2) == 0) scan_f = 0.86_dp
        do px = 1, out_w
          xn = (real(px, dp) - cx) * pasp * inv_rad
          r2 = xn * xn + yn * yn

          ! Compute outer space / sapphire Rayleigh halo for exterior & AA limb blend.
          if (r2 >= 1.0_dp) then
            rho = sqrt(r2)
            if (r2 < 1.24_dp) then
              limb = exp(-((rho - 1.0_dp) / 0.044_dp)**2)
              sp_c(1) = int(min(255.0_dp, limb * (0.14_dp * real(acc_rgb(1), dp) + 26.0_dp)))
              sp_c(2) = int(min(255.0_dp, limb * (0.26_dp * real(acc_rgb(2), dp) + 74.0_dp)))
              sp_c(3) = int(min(255.0_dp, limb * (0.42_dp * real(acc_rgb(3), dp) + 148.0_dp)))
            else
              star_h = int(mod(abs(int(px, i64) * 73856093_i64 + &
                           int(py, i64) * 19349663_i64 + &
                           int(px, i64) * int(py, i64) * 83492791_i64), 997_i64))
              if (star_h < 3) then
                sp_c = 32 + star_h * 22
              else
                sp_c = 0
              end if
            end if
            if (r2 >= aa_rim) then
              rgb(:, px, py) = sp_c
              cycle
            end if
            cov = max(0.0_dp, min(1.0_dp, (1.0_dp - rho) * rad + 0.5_dp))
            if (cov <= 0.005_dp) then
              rgb(:, px, py) = sp_c
              cycle
            end if
          else
            rho = sqrt(r2)
            cov = max(0.0_dp, min(1.0_dp, (1.0_dp - rho) * rad + 0.5_dp))
            if (cov < 0.995_dp) then
              sp_c(1) = int(min(255.0_dp, 0.14_dp * real(acc_rgb(1), dp) + 26.0_dp))
              sp_c(2) = int(min(255.0_dp, 0.26_dp * real(acc_rgb(2), dp) + 74.0_dp))
              sp_c(3) = int(min(255.0_dp, 0.42_dp * real(acc_rgb(3), dp) + 148.0_dp))
            else
              sp_c = 0
            end if
          end if

          z = sqrt(max(0.0_dp, 1.0_dp - min(1.0_dp, r2)))
          lat_r = asin(max(-1.0_dp, min(1.0_dp, z * sp0 + yn * cp0)))
          denom_l = z * cp0 - yn * sp0
          if (abs(xn) + abs(denom_l) > 1.0e-12_dp) then
            lon_r = lam0 + atan2(xn, denom_l)
          else
            lon_r = lam0
          end if
          lat_d = lat_r * RAD2DEG
          lon_d = wrap_lon(lon_r * RAD2DEG)
          clat = cos(lat_r)
          slat = sin(lat_r)
          ex = clat * cos(lon_r); ey = clat * sin(lon_r); ez = slat

          fi = (lon_d + 180.0_dp) / 360.0_dp * real(sim%nlon, dp) + 0.5_dp
          fj = (90.0_dp - lat_d) / 180.0_dp * real(sim%nlat, dp) + 0.5_dp
          ii = modulo(nint(fi) - 1, sim%nlon) + 1
          jj = max(1, min(sim%nlat, nint(fj)))

          if (hi_res) then
            on_land = h_land(px, py)
            on_coast = on_land .and. ( &
                 (.not. h_land(max(1, px - 1), py)) .or. (.not. h_land(min(out_w, px + 1), py)) .or. &
                 (.not. h_land(px, max(1, py - 1))) .or. (.not. h_land(px, min(out_h, py + 1))) )
          else
            on_land  = sim%land(ii, jj)
            on_coast = sim%coast(ii, jj)
          end if
          on_grid  = .false.
          if (sim%show_grid) then
            if (abs(modulo(lat_d + 90.0_dp + 1.0_dp, 30.0_dp) - 1.0_dp) < 0.72_dp .or. &
                abs(modulo(lon_d + 180.0_dp + 1.0_dp, 30.0_dp) - 1.0_dp) < 0.72_dp / max(0.25_dp, clat)) then
              on_grid = .true.
            end if
          end if

          wf = sample_active_layer(sim, fi, fj)
          kidx = max(0, min(LUT_SIZE - 1, nint(wf * real(LUT_SIZE - 1, dp))))
          w_rgb = lut%rgb(:, kidx)

          ! Day/night terminator with 23.4 deg seasonal tilt + twilight + ocean sun glint + city lights.
          sun_dot = clat * cos(lon_r - sun_lon_r) * 0.9178_dp + slat * 0.3971_dp
          sun_day = smoothstep_dp(-0.22_dp, 0.30_dp, sun_dot)
          twi     = exp(-((sun_dot + 0.02_dp) / 0.16_dp)**2)
          shade   = (0.58_dp + 0.42_dp * sun_day) * (0.72_dp + 0.28_dp * sqrt(max(0.0_dp, z)))

          if (on_land) then
            ice_f = smoothstep_dp(68.0_dp, 78.0_dp, abs(lat_d))
            base_rgb(1) = nint(26.0_dp + 54.0_dp * ice_f)
            base_rgb(2) = nint(33.0_dp + 58.0_dp * ice_f)
            base_rgb(3) = nint(40.0_dp + 64.0_dp * ice_f)
          else
            base_rgb = [5, 11, 20]
          end if

          gl_val = min(0.92_dp, 0.22_dp + 0.78_dp * sqrt(max(0.0_dp, wf)))
          if (sim%layer == EARTH_LAYER_CLOUDS) gl_val = min(0.95_dp, 0.90_dp * wf)
          if (sim%layer == EARTH_LAYER_TEMP .or. sim%layer == EARTH_LAYER_DATA) gl_val = 0.76_dp

          out_c(1) = nint((base_rgb(1) * (1.0_dp - gl_val) + w_rgb(1) * gl_val) * shade)
          out_c(2) = nint((base_rgb(2) * (1.0_dp - gl_val) + w_rgb(2) * gl_val) * shade)
          out_c(3) = nint((base_rgb(3) * (1.0_dp - gl_val) + w_rgb(3) * gl_val) * shade)

          ! Subtle semi-transparent cloud wisps + ocean sun glint + warm nightside city glow
          ! on synthetic layers only (excluded when displaying imported EARTH_LAYER_DATA).
          if (sim%layer /= EARTH_LAYER_DATA) then
            if ((.not. on_land) .and. sun_dot > 0.35_dp .and. z > 0.25_dp) then
              ! Specular solar reflection over sunlit open ocean.
              out_c(1) = min(255, out_c(1) + nint(36.0_dp * (sun_dot * z)**6))
              out_c(2) = min(255, out_c(2) + nint(44.0_dp * (sun_dot * z)**6))
              out_c(3) = min(255, out_c(3) + nint(54.0_dp * (sun_dot * z)**6))
            else if (on_land .and. sun_day < 0.28_dp .and. abs(lat_d) < 58.0_dp) then
              ! Warm amber nightside urban-corridor glow along temperate land.
              if (mod(abs(nint(lon_d * 3.0_dp) * 37 + nint(lat_d * 3.0_dp) * 73), 19) == 0) then
                out_c(1) = min(255, out_c(1) + nint(62.0_dp * (1.0_dp - sun_day)))
                out_c(2) = min(255, out_c(2) + nint(44.0_dp * (1.0_dp - sun_day)))
                out_c(3) = min(255, out_c(3) + nint(16.0_dp * (1.0_dp - sun_day)))
              end if
            end if
          end if

          if (on_grid .and. .not. on_coast) out_c = min(255, out_c + [11, 15, 21])
          if (on_coast) then
            out_c(1) = min(255, nint(0.55_dp * out_c(1) + 0.45_dp * (acc_rgb(1) + 55)))
            out_c(2) = min(255, nint(0.55_dp * out_c(2) + 0.45_dp * (acc_rgb(2) + 55)))
            out_c(3) = min(255, nint(0.55_dp * out_c(3) + 0.45_dp * (acc_rgb(3) + 55)))
          end if

          ! Day-weighted sapphire Rayleigh rim + subtle warm amber-coral twilight horizon.
          limb = (1.0_dp - z) * (1.0_dp - z) * (1.0_dp - z)
          out_c(1) = min(255, out_c(1) + nint(limb * ((0.14_dp * acc_rgb(1) + 22.0_dp) * (0.35_dp + 0.65_dp * sun_day) + &
                     34.0_dp * twi)))
          out_c(2) = min(255, out_c(2) + nint(limb * ((0.28_dp * acc_rgb(2) + 74.0_dp) * (0.35_dp + 0.65_dp * sun_day) + &
                     16.0_dp * twi)))
          out_c(3) = min(255, out_c(3) + nint(limb * ((0.44_dp * acc_rgb(3) + 150.0_dp) * (0.35_dp + 0.65_dp * sun_day))))

          if (sim%layer == EARTH_LAYER_DATA .and. sim%has_ext_data) then
            call dataset_pixel(w_rgb, sim%ext_covered(ii, jj), on_coast, on_grid, px, py, out_c)
          else if (sim%n_disasters > 0) then
            call apply_disaster_visuals(sim, lon_d, lat_d, ex, ey, ez, dis_ux, dis_uy, dis_uz, &
                 on_land, on_coast, sun_day, out_c)
          end if

          if (disp_profile == DISPLAY_LCD) then
            ! BT.1886-inspired lifted shadow toe for daylight matte IPS panels.
            out_c(1) = min(255, nint(255.0_dp * (0.85_dp * (real(out_c(1), dp) / 255.0_dp)**0.82_dp + &
                 0.15_dp * (real(out_c(1), dp) / 255.0_dp))))
            out_c(2) = min(255, nint(255.0_dp * (0.85_dp * (real(out_c(2), dp) / 255.0_dp)**0.82_dp + &
                 0.15_dp * (real(out_c(2), dp) / 255.0_dp))))
            out_c(3) = min(255, nint(255.0_dp * (0.85_dp * (real(out_c(3), dp) / 255.0_dp)**0.82_dp + &
                 0.15_dp * (real(out_c(3), dp) / 255.0_dp))))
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
        end do
      end do
      if (allocated(h_land)) deallocate(h_land)

      ! Project luminous resolution-scaled wind-stream drifters onto front hemisphere.
      if (sim%show_drifters .and. sim%layer /= EARTH_LAYER_DATA) then
        max_jump2 = max(900, int((0.18_dp * rad)**2))
        dr_rad = merge(1, 0, out_h >= 900)
        do k = 1, N_DRIFTERS
          c_lat = sim%d_lat(k) * DEG2RAD
          c_lon = sim%d_lon(k) * DEG2RAD - lam0
          d_vis = sp0 * sin(c_lat) + cp0 * cos(c_lat) * cos(c_lon)
          if (d_vis <= 0.06_dp) cycle
          x_p = cos(c_lat) * sin(c_lon)
          y_p = cp0 * sin(c_lat) - sp0 * cos(c_lat) * cos(c_lon)
          x1 = nint(cx + x_p * rad / pasp)
          y1 = nint(cy - y_p * rad)

          s_lat = sim%d_plat(k) * DEG2RAD
          s_lon = sim%d_plon(k) * DEG2RAD - lam0
          vx = cos(s_lat) * sin(s_lon)
          vy = cp0 * sin(s_lat) - sp0 * cos(s_lat) * cos(s_lon)
          x0 = nint(cx + (x_p - 2.6_dp * (x_p - vx)) * rad / pasp)
          y0 = nint(cy - (y_p - 2.6_dp * (y_p - vy)) * rad)

          dx = x1 - x0
          dy = y1 - y0
          if (dx * dx + dy * dy > max_jump2) then
            x0 = x1; y0 = y1; dx = 0; dy = 0
          end if
          nsteps = max(1, max(abs(dx), abs(dy)))
          do s = 0, nsteps
            px = x0 + (dx * s) / nsteps
            py = y0 + (dy * s) / nsteps
            d_r2 = ((real(px, dp) - cx) * pasp * inv_rad)**2 + ((cy - real(py, dp)) * inv_rad)**2
            if (d_r2 > 0.995_dp) cycle
            vz = 0.42_dp + 0.58_dp * real(s, dp) / real(nsteps, dp)
            do oy = -dr_rad, dr_rad
              do ox = -dr_rad, dr_rad
                if (px + ox >= 1 .and. px + ox <= out_w .and. py + oy >= 1 .and. py + oy <= out_h) then
                  gl_val = merge(0.65_dp, 0.24_dp, ox == 0 .and. oy == 0)
                  rgb(1, px + ox, py + oy) = min(255, nint((1.0_dp - gl_val) * rgb(1, px + ox, py + oy) + gl_val * vz * 255.0_dp))
                  rgb(2, px + ox, py + oy) = min(255, nint((1.0_dp - gl_val) * rgb(2, px + ox, py + oy) + gl_val * vz * 252.0_dp))
                  rgb(3, px + ox, py + oy) = min(255, nint((1.0_dp - gl_val) * rgb(3, px + ox, py + oy) + gl_val * vz * 238.0_dp))
                end if
              end do
            end do
          end do
        end do
      end if

    else
      ! 2D Equirectangular World Map (-180..+180 lon, +90..-90 lat).
      if (hi_res) then
        allocate(h_land(out_w, out_h))
        do py = 1, out_h
          lat_d = 90.0_dp - (real(py, dp) - 0.5_dp) * 180.0_dp / real(out_h, dp)
          do px = 1, out_w
            lon_d = -180.0_dp + (real(px, dp) - 0.5_dp) * 360.0_dp / real(out_w, dp)
            h_land(px, py) = earth_is_land_deg(lon_d, lat_d)
          end do
        end do
      end if

      do py = 1, out_h
        lat_d = 90.0_dp - (real(py, dp) - 0.5_dp) * 180.0_dp / real(out_h, dp)
        lat_r = lat_d * DEG2RAD
        clat = cos(lat_r)
        slat = sin(lat_r)
        fj = (90.0_dp - lat_d) / 180.0_dp * real(sim%nlat, dp) + 0.5_dp
        jj = max(1, min(sim%nlat, nint(fj)))
        scan_f = 1.0_dp
        if (disp_profile == DISPLAY_CRT .and. mod(py, 2) == 0) scan_f = 0.86_dp
        do px = 1, out_w
          lon_d = -180.0_dp + (real(px, dp) - 0.5_dp) * 360.0_dp / real(out_w, dp)
          lon_r = lon_d * DEG2RAD
          ex = clat * cos(lon_r); ey = clat * sin(lon_r); ez = slat
          fi = (lon_d + 180.0_dp) / 360.0_dp * real(sim%nlon, dp) + 0.5_dp
          ii = modulo(nint(fi) - 1, sim%nlon) + 1

          if (hi_res) then
            on_land = h_land(px, py)
            on_coast = on_land .and. ( &
                 (.not. h_land(merge(out_w, px - 1, px == 1), py)) .or. &
                 (.not. h_land(merge(1, px + 1, px == out_w), py)) .or. &
                 (.not. h_land(px, max(1, py - 1))) .or. &
                 (.not. h_land(px, min(out_h, py + 1))) )
          else
            on_land  = sim%land(ii, jj)
            on_coast = sim%coast(ii, jj)
          end if
          on_grid  = .false.
          if (sim%show_grid) then
            if (abs(modulo(lat_d + 90.0_dp + 1.0_dp, 30.0_dp) - 1.0_dp) < 0.7_dp .or. &
                abs(modulo(lon_d + 180.0_dp + 1.0_dp, 30.0_dp) - 1.0_dp) < 0.7_dp) then
              on_grid = .true.
            end if
          end if

          wf = sample_active_layer(sim, fi, fj)
          kidx = max(0, min(LUT_SIZE - 1, nint(wf * real(LUT_SIZE - 1, dp))))
          w_rgb = lut%rgb(:, kidx)

          sun_dot = clat * cos(lon_r - sun_lon_r)
          sun_day = smoothstep_dp(-0.20_dp, 0.25_dp, sun_dot)
          shade = 0.74_dp + 0.26_dp * sun_day

          if (on_land) then
            ice_f = smoothstep_dp(68.0_dp, 78.0_dp, abs(lat_d))
            base_rgb(1) = nint(25.0_dp + 54.0_dp * ice_f)
            base_rgb(2) = nint(32.0_dp + 58.0_dp * ice_f)
            base_rgb(3) = nint(39.0_dp + 64.0_dp * ice_f)
          else
            base_rgb = [5, 10, 18]
          end if

          gl_val = min(0.92_dp, 0.24_dp + 0.76_dp * sqrt(max(0.0_dp, wf)))
          if (sim%layer == EARTH_LAYER_CLOUDS) gl_val = min(0.95_dp, 0.90_dp * wf)
          if (sim%layer == EARTH_LAYER_TEMP .or. sim%layer == EARTH_LAYER_DATA) gl_val = 0.76_dp

          out_c(1) = nint((base_rgb(1) * (1.0_dp - gl_val) + w_rgb(1) * gl_val) * shade)
          out_c(2) = nint((base_rgb(2) * (1.0_dp - gl_val) + w_rgb(2) * gl_val) * shade)
          out_c(3) = nint((base_rgb(3) * (1.0_dp - gl_val) + w_rgb(3) * gl_val) * shade)

          if (on_grid .and. .not. on_coast) out_c = min(255, out_c + [10, 14, 20])
          if (on_coast) then
            out_c(1) = min(255, nint(0.55_dp * out_c(1) + 0.45_dp * (acc_rgb(1) + 55)))
            out_c(2) = min(255, nint(0.55_dp * out_c(2) + 0.45_dp * (acc_rgb(2) + 55)))
            out_c(3) = min(255, nint(0.55_dp * out_c(3) + 0.45_dp * (acc_rgb(3) + 55)))
          end if
          if (sim%layer == EARTH_LAYER_DATA .and. sim%has_ext_data) then
            call dataset_pixel(w_rgb, sim%ext_covered(ii, jj), on_coast, on_grid, px, py, out_c)
          else if (sim%n_disasters > 0) then
            call apply_disaster_visuals(sim, lon_d, lat_d, ex, ey, ez, dis_ux, dis_uy, dis_uz, &
                 on_land, on_coast, sun_day, out_c)
          end if
          if (disp_profile == DISPLAY_LCD) then
            ! BT.1886-inspired lifted shadow toe for daylight matte IPS panels.
            out_c(1) = min(255, nint(255.0_dp * (0.85_dp * (real(out_c(1), dp) / 255.0_dp)**0.82_dp + &
                 0.15_dp * (real(out_c(1), dp) / 255.0_dp))))
            out_c(2) = min(255, nint(255.0_dp * (0.85_dp * (real(out_c(2), dp) / 255.0_dp)**0.82_dp + &
                 0.15_dp * (real(out_c(2), dp) / 255.0_dp))))
            out_c(3) = min(255, nint(255.0_dp * (0.85_dp * (real(out_c(3), dp) / 255.0_dp)**0.82_dp + &
                 0.15_dp * (real(out_c(3), dp) / 255.0_dp))))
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
      end do
      if (allocated(h_land)) deallocate(h_land)

      if (sim%show_drifters .and. sim%layer /= EARTH_LAYER_DATA) then
        do k = 1, N_DRIFTERS
          sx = (sim%d_lon(k) + 180.0_dp) / 360.0_dp * real(out_w, dp)
          sy = (90.0_dp - sim%d_lat(k)) / 180.0_dp * real(out_h, dp)
          x1 = max(1, min(out_w, nint(sx)))
          y1 = max(1, min(out_h, nint(sy)))
          x0 = max(1, min(out_w, nint((sim%d_plon(k) + 180.0_dp) / 360.0_dp * real(out_w, dp))))
          y0 = max(1, min(out_h, nint((90.0_dp - sim%d_plat(k)) / 180.0_dp * real(out_h, dp))))
          dx = x1 - x0
          dy = y1 - y0
          if (abs(dx) > out_w / 4) then
            x0 = x1; y0 = y1; dx = 0; dy = 0
          end if
          nsteps = max(1, max(abs(dx), abs(dy)))
          do s = 0, nsteps
            px = x0 + (dx * s) / nsteps
            py = y0 + (dy * s) / nsteps
            if (px >= 1 .and. px <= out_w .and. py >= 1 .and. py <= out_h) then
              rgb(1, px, py) = min(255, nint(0.35_dp * rgb(1, px, py) + 0.65_dp * 255.0_dp))
              rgb(2, px, py) = min(255, nint(0.35_dp * rgb(2, px, py) + 0.65_dp * 250.0_dp))
              rgb(3, px, py) = min(255, nint(0.35_dp * rgb(3, px, py) + 0.65_dp * 235.0_dp))
            end if
          end do
        end do
      end if
    end if
  end subroutine earth_render_rgb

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

    do j = 1, sim%nlat
      lat_d = 90.0_dp - (real(j, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)
      lat_r = lat_d * DEG2RAD
      ! Easterly tropical trade winds peaking around +/-14 deg latitude.
      trade_u = -11.5_dp * exp(-((abs(lat_d) - 13.0_dp) / 11.0_dp)**2)
      do i = 1, sim%nlon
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
            env = exp(-r2 / (2.0_dp * s2))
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
    itcz = 0.58_dp * exp(-((lat_d - 4.0_dp * sin(lon_d * DEG2RAD * 2.0_dp)) / 7.5_dp)**2) * &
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
        st_c = max(st_c, 0.95_dp * spiral * exp(-r2 / (1.8_dp * s2)) * &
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
      val = max(0.0_dp, min(1.0_dp, real(raw, dp) / 56.0_dp))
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
    real(dp) :: xi, yi, xj, yj, xint

    inside = .false.
    n = size(vx)
    j = n
    do i = 1, n
      xi = vx(i); yi = vy(i)
      xj = vx(j); yj = vy(j)
      if ((yi > py) .neqv. (yj > py)) then
        xint = (xj - xi) * (py - yi) / (yj - yi) + xi
        if (px < xint) inside = .not. inside
      end if
      j = i
    end do
  end function pip_lonlat

end module swirltran_earth
