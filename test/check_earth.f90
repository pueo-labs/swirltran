!> Verification oracle for the 100% pure-Fortran Global Weather Earth Viewer
!> (src/core/swirltran_earth.f90):
!>   1. Exact spherical Coriolis parameter antisymmetry f(-phi) = -f(phi).
!>   2. Exact Williamson et al. (1992) Test Case 6 Rossby-Haurwitz (1940)
!>      non-divergence div_S(u, v) = 0 and relative vorticity zeta = lap_S(psi).
!>   3. Opposite-hemisphere cyclone rotation sign (NH CCW > 0 vs SH CW < 0).
!>   4. Built-in pure-Fortran world continental landmask accuracy on major
!>      cities and oceans.
!>   5. 3D Orthographic Globe + 2D Equirectangular Map RGB rendering, external
!>      dataset draping, and finite multi-step spherical evolution.
program check_earth
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: palette_lut_t, palette_init, THEME_THERMAL, DISPLAY_OLED
  use swirltran_earth, only: EARTH_RADIUS_M, EARTH_OMEGA, EARTH_PROJ_GLOBE, &
       EARTH_PROJ_MAP, EARTH_PROJ_EQUAL_EARTH, EARTH_LAYER_WIND, EARTH_LAYER_CLOUDS, &
       EARTH_LAYER_TEMP, EARTH_LAYER_VORT, EARTH_LAYER_PV, EARTH_LAYER_DATA, EARTH_DIS_HURRICANE, &
       EARTH_DIS_METEOR, EARTH_DIS_VOLCANO, EARTH_DIS_POLAR, EARTH_DIS_SOLAR, &
       EARTH_DIS_TSUNAMI, &
       earth_sim_t, earth_probe_t, earth_disaster_from_name, earth_trigger_disaster, &
       earth_clear_disasters, &
       earth_coriolis_f, earth_rh_phase_speed, earth_rh_wind, earth_rh_vorticity, &
       earth_is_land_deg, earth_land_frac_deg, earth_elevation_m, earth_surface_rgb, &
       earth_equal_earth_fwd, earth_equal_earth_inv, &
       earth_init, earth_destroy, earth_step, &
       earth_attach_grid, earth_attach_atmosphere, earth_attach_atmosphere_series, &
       earth_set_atmo_pos, earth_read_events_nml, earth_attach_events, &
       earth_events_subtitle, earth_step_barotropic, earth_enable_prognostic, &
       earth_prognostic_subtitle, MAX_GEO_EVENTS, earth_event_t, &
       earth_attach_hurdat, earth_set_hurdat_pos, earth_hurdat_subtitle, &
       earth_screen_to_latlon, earth_probe_point, earth_format_probe, &
       earth_solar_from_utc, earth_parse_utc, earth_set_utc, earth_set_camera, &
       earth_render_rgb, earth_render_scalar
  use swirltran_hurdat, only: hurdat_archive_t, hurdat_storm_t, hurdat_read_file, &
       hurdat_find_storm, hurdat_destroy
  implicit none

  real(dp), parameter :: PI_DP   = 3.14159265358979323846_dp
  real(dp), parameter :: DEG2RAD = PI_DP / 180.0_dp
  integer :: failures, i, j, k, nz_px, non_zero_map
  real(dp) :: f_n, f_s, f_eq, f_pole, nu_p, lon0, lat0, eps, t0
  real(dp) :: u_p, v_p, u_m, v_m, u_ln, v_ln, u_ls, v_ls
  real(dp) :: div_num, vort_num, vort_exact, cphi, u_scale, div_rel, vort_rel
  type(earth_sim_t) :: sim
  type(palette_lut_t) :: lut
  type(status_t) :: st
  integer, allocatable :: rgb(:, :, :)
  real(sp), allocatable :: sc(:, :), ext_g(:, :)
  real(sp) :: v_nh, v_sh, base_max_w, base_max_t, base_min_t
  integer :: i_nh, j_nh, i_sh, j_sh

  failures = 0

  ! 1. Exact Coriolis parameter f(phi) = 2 * Omega * sin(phi).
  f_eq   = earth_coriolis_f(0.0_dp)
  f_pole = earth_coriolis_f(0.5_dp * PI_DP)
  f_n    = earth_coriolis_f(47.6_dp * DEG2RAD)
  f_s    = earth_coriolis_f(-47.6_dp * DEG2RAD)
  call expect(abs(f_eq) < 1.0e-18_dp, 'Coriolis f(0) == 0')
  call expect(abs(f_pole - 2.0_dp * EARTH_OMEGA) < 1.0e-16_dp, 'Coriolis f(90N) == 2*Omega')
  call expect(abs(f_n + f_s) < 1.0e-16_dp .and. f_n > 0.0_dp .and. f_s < 0.0_dp, &
       'Coriolis f(-lat) == -f(lat) exact antisymmetry')

  ! 2. Williamson et al. (1992) Test Case 6 Rossby-Haurwitz (1940) spherical wind:
  !    verify exact non-divergence div_S(u,v) = 0 and exact vorticity zeta = lap_S(psi).
  nu_p = earth_rh_phase_speed(4, 7.848e-6_dp)
  call expect(nu_p > 0.0_dp .and. nu_p < 5.0e-6_dp, 'Rossby-Haurwitz R=4 prograde phase speed')

  lon0 = 0.73_dp
  lat0 = 0.58_dp
  t0   = 43200.0_dp
  eps  = 1.0e-5_dp
  cphi = cos(lat0)
  call earth_rh_wind(lon0 + eps, lat0, t0, u_p, v_p)
  call earth_rh_wind(lon0 - eps, lat0, t0, u_m, v_m)
  call earth_rh_wind(lon0, lat0 + eps, t0, u_ln, v_ln)
  call earth_rh_wind(lon0, lat0 - eps, t0, u_ls, v_ls)

  div_num = ((u_p - u_m) / (2.0_dp * eps) + &
             (v_ln * cos(lat0 + eps) - v_ls * cos(lat0 - eps)) / (2.0_dp * eps)) / &
            (EARTH_RADIUS_M * cphi)
  vort_num = ((v_p - v_m) / (2.0_dp * eps) - &
              (u_ln * cos(lat0 + eps) - u_ls * cos(lat0 - eps)) / (2.0_dp * eps)) / &
             (EARTH_RADIUS_M * cphi)
  vort_exact = earth_rh_vorticity(lon0, lat0, t0)
  u_scale = max(1.0_dp, abs(u_p) + abs(v_p)) / EARTH_RADIUS_M
  div_rel = abs(div_num) / u_scale
  vort_rel = abs(vort_num - vort_exact) / max(1.0e-12_dp, abs(vort_exact))
  call expect(div_rel < 1.0e-7_dp, 'Rossby-Haurwitz spherical divergence == 0')
  call expect(vort_rel < 1.0e-6_dp, 'Rossby-Haurwitz spherical vorticity matches lap_S(psi)')

  call test_absolute_vorticity_transport()

  ! 3. Built-in pure-Fortran world continental landmask check.
  call expect(earth_is_land_deg(-122.3_dp, 47.6_dp), 'Seattle (-122.3, 47.6) is land')
  call expect(earth_is_land_deg(-74.0_dp, 40.7_dp),  'New York (-74.0, 40.7) is land')
  call expect(earth_is_land_deg(-0.1_dp, 51.5_dp),   'London (-0.1, 51.5) is land')
  call expect(earth_is_land_deg(139.7_dp, 35.7_dp),  'Tokyo (139.7, 35.7) is land')
  call expect(earth_is_land_deg(151.2_dp, -33.9_dp), 'Sydney (151.2, -33.9) is land')
  call expect(earth_is_land_deg(-43.5_dp, -22.8_dp), 'Rio (-43.5, -22.8) is land')
  call expect(earth_is_land_deg(31.2_dp, 30.0_dp),   'Cairo (31.2, 30.0) is land')
  call expect(earth_is_land_deg(0.0_dp, -80.0_dp),   'Antarctica (0.0, -80.0) is land')
  call expect(earth_is_land_deg(47.0_dp, -19.0_dp) .and. earth_is_land_deg(12.5_dp, 41.9_dp) .and. &
              earth_is_land_deg(170.5_dp, -44.0_dp) .and. earth_is_land_deg(-19.0_dp, 65.0_dp), &
       'Natural Earth 1:50m resolves Madagascar, Italy, New Zealand, and Iceland')
  call expect((.not. earth_is_land_deg(-87.0_dp, 47.7_dp)) .and. &
              (.not. earth_is_land_deg(51.0_dp, 42.0_dp)) .and. &
              (.not. earth_is_land_deg(33.0_dp, -1.0_dp)), &
       'Natural Earth 1:50m lakes carve Lake Superior, Caspian Sea, and Lake Victoria as water')
  call expect(.not. earth_is_land_deg(-150.0_dp, 0.0_dp), 'Mid-Pacific is ocean')
  call expect(.not. earth_is_land_deg(-35.0_dp, 25.0_dp), 'Mid-Atlantic is ocean')
  call expect(.not. earth_is_land_deg(75.0_dp, -20.0_dp), 'Mid-Indian Ocean is ocean')

  ! 3b. Real SRTM15+ V2.7 elevation (mountains & bathymetry) and surface biomes.
  block
    real(dp) :: el_him, el_and, el_pac, el_amz, el_sah, el_ant
    integer :: c_pac(3), c_amz(3), c_sah(3), c_ant(3)
    el_him = earth_elevation_m(86.9_dp, 28.0_dp, .true.)
    el_and = earth_elevation_m(-68.5_dp, -20.0_dp, .true.)
    el_pac = earth_elevation_m(-150.0_dp, 0.0_dp, .false.)
    el_amz = earth_elevation_m(-60.0_dp, -3.0_dp, .true.)
    el_sah = earth_elevation_m(12.0_dp, 23.0_dp, .true.)
    el_ant = earth_elevation_m(0.0_dp, -82.0_dp, .true.)
    call expect(el_him > 4000.0_dp, 'Himalayas elevation > 4000 m')
    call expect(el_and > 2500.0_dp, 'Andes Altiplano (-68.5, -20.0) elevation > 2500 m')
    call expect(el_pac < -500.0_dp, 'Mid-Pacific ocean depth < -500 m')
    call earth_surface_rgb(-150.0_dp, 0.0_dp, .false., el_pac, c_pac)
    call earth_surface_rgb(-60.0_dp, -3.0_dp, .true., el_amz, c_amz)
    call earth_surface_rgb(12.0_dp, 23.0_dp, .true., el_sah, c_sah)
    call earth_surface_rgb(0.0_dp, -82.0_dp, .true., el_ant, c_ant)
    call expect(c_pac(3) > c_pac(2) .and. c_pac(3) > c_pac(1), 'Mid-Pacific ocean renders blue')
    call expect(c_amz(2) > c_amz(1) .and. c_amz(2) > c_amz(3), 'Amazon basin renders green forest')
    call expect(c_sah(1) > c_sah(3) + 25, 'Sahara renders warm desert ochre/brown')
    call expect(c_ant(1) > 200 .and. c_ant(2) > 200 .and. c_ant(3) > 210, 'Antarctica renders polar ice')
  end block

  ! 4. Initialize global weather simulation and check hemispheric cyclone polarity.
  call earth_init(sim, 180, 90, 2026_i64, st)
  call expect(status_is_ok(st), 'earth_init 180x90 ok')
  ! Storm 1 is NH Hurricane (-56, +24); Storm 5 is SH Southern Ocean Cyclone (+48, -49).
  i_nh = nint((-56.0_dp + 180.0_dp) / 360.0_dp * 180.0_dp)
  j_nh = nint((90.0_dp - 24.0_dp) / 180.0_dp * 90.0_dp)
  i_sh = nint((48.0_dp + 180.0_dp) / 360.0_dp * 180.0_dp)
  j_sh = nint((90.0_dp - (-49.0_dp)) / 180.0_dp * 90.0_dp)
  v_nh = sim%vort(i_nh, j_nh)
  v_sh = sim%vort(i_sh, j_sh)
  call expect(v_nh > 0.0_sp .and. v_sh < 0.0_sp, &
       'NH cyclone has positive CCW vorticity and SH cyclone has negative CW vorticity')

  do k = 1, 12
    call earth_step(sim)
  end do
  call expect(all(ieee_is_finite(sim%speed_ms)) .and. all(ieee_is_finite(sim%clouds)) .and. &
              all(ieee_is_finite(sim%temp_c)) .and. all(ieee_is_finite(sim%vort)), &
       'all global weather layers stay finite after 12 steps')

  ! 5. Render 3D Globe, 2D World Map, and external ERA5-style dataset drape.
  call palette_init(lut, THEME_THERMAL, st)
  call expect(status_is_ok(st), 'palette_init thermal ok')
  allocate(rgb(3, 120, 64), sc(120, 64))

  sim%proj = EARTH_PROJ_GLOBE
  sim%layer = EARTH_LAYER_WIND
  call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
  nz_px = count(rgb(1, :, :) + rgb(2, :, :) + rgb(3, :, :) > 0)
  call expect(nz_px > 1500 .and. nz_px < 120 * 64, '3D globe renders lit Earth disk in dark space')

  sim%proj = EARTH_PROJ_MAP
  sim%layer = EARTH_LAYER_CLOUDS
  call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
  non_zero_map = count(rgb(1, :, :) + rgb(2, :, :) + rgb(3, :, :) > 0)
  call expect(non_zero_map > 7000, '2D world map fills full viewport cleanly')

  ! Regression check: HiDPI 2D World Map (out_w > sim%nlon) exercises hi_res coastlines.
  block
    integer, allocatable :: hi_rgb(:, :, :)
    allocate(hi_rgb(3, 280, 140))
    call earth_render_rgb(sim, lut, DISPLAY_OLED, hi_rgb, 280, 140, 1.0_dp)
    call expect(maxval(hi_rgb) > 80 .and. minval(hi_rgb) >= 0, &
         'HiDPI 2D world map (out_w > nlon) renders cleanly with initialized lat_r')
    deallocate(hi_rgb)
  end block

  sim%layer = EARTH_LAYER_TEMP
  call earth_render_scalar(sim, sc, 120, 64)
  call expect(minval(sc) >= 0.0_sp .and. maxval(sc) <= 1.0_sp, 'scalar temp field in [0, 1]')

  allocate(ext_g(64, 32))
  do j = 1, 32
    do i = 1, 64
      ext_g(i, j) = real(j, sp)
    end do
  end do
  ext_g(1, 1) = -9999.0_sp
  call earth_attach_grid(sim, ext_g, 'ERA5 synthetic 500hPa', st, &
       nodata=-9999.0_sp, south_to_north=.true.)
  call expect(status_is_ok(st) .and. sim%has_ext_data .and. sim%layer == EARTH_LAYER_DATA, &
       'external global grid attaches cleanly onto Earth viewer')
  call expect(sim%ext_min >= 0.5_sp .and. sim%ext_field(32, 1) > sim%ext_field(32, sim%nlat), &
       'earth_attach_grid skips NODATA and flips south-to-north rows north-up')
  sim%proj = EARTH_PROJ_GLOBE
  call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
  call expect(maxval(rgb) > 80, 'attached external dataset renders cleanly on 3D globe')

  block
    real(sp) :: stripes(4, 2)
    integer :: before(3, 120, 64)
    real(dp) :: dx
    ! Four cell centers, periodic west/east seam. No meridional variation.
    stripes(1:2, :) = 0.0_sp
    stripes(3:4, :) = 1.0_sp
    call earth_attach_grid(sim, stripes, 'periodic stripes', st)
    dx = 2.0_dp / sim%nlon
    call expect(abs(sim%ext_field(1, 1) - (0.5_dp - dx)) < 1e-6_dp .and. &
         abs(sim%ext_field(sim%nlon, sim%nlat) - (0.5_dp + dx)) < 1e-6_dp, 'periodic cell center seam')
    stripes(4, 1) = -9999.0_sp
    call earth_attach_grid(sim, stripes, 'partial coverage', st, nodata=-9999.0_sp, south_to_north=.true.)
    call expect(sim%ext_missing == 1 .and. sim%ext_covered(1, 1) .and. &
         .not. sim%ext_covered(sim%nlon, sim%nlat), 'valid zero and missing south-east corner remain distinct')
    sim%proj = EARTH_PROJ_MAP
    call earth_render_rgb(sim, lut, DISPLAY_OLED, before, 120, 64, 1.0_dp)
    call expect(all(before(:, 120, 64) == [112, 125, 145]), 'gap hatch survives coastal and grid overlays')
    call earth_trigger_disaster(sim, EARTH_DIS_METEOR, -40.0_dp, 20.0_dp)
    sim%show_drifters = .false.
    call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
    call expect(all(rgb == before), 'imported cells exclude synthetic disasters and wind trails')
    call earth_clear_disasters(sim)
    sim%show_drifters = .true.
    sim%proj = EARTH_PROJ_GLOBE
    stripes = -9999.0_sp
    call earth_attach_grid(sim, stripes, 'empty', st, nodata=-9999.0_sp)
    call expect(.not. status_is_ok(st) .and. sim%ext_missing == 1, 'reject empty grid and preserve prior attachment')
    stripes(1, 1) = nearest(-9999.0_sp, 1.0_sp)
    call earth_attach_grid(sim, stripes, 'adjacent value', st, nodata=-9999.0_sp)
    call expect(status_is_ok(st) .and. sim%ext_missing == 7, 'nearest real32 to a missing code is valid')
    stripes = -5.0_sp
    call earth_attach_grid(sim, stripes, 'constant', st)
    call expect(abs(sim%ext_min + 5.0_sp) < 1e-6_sp .and. all(abs(sim%ext_field - 0.5_sp) < 1e-6_sp), &
         'uniform field retains physical value at neutral level')
  end block

  ! 6. SimCity-style planetary disasters physics & rendering checks.
  sim%layer = EARTH_LAYER_WIND
  base_max_w = maxval(sim%speed_ms)
  base_max_t = maxval(sim%temp_c)
  base_min_t = minval(sim%temp_c)
  call expect(earth_disaster_from_name('meteor') == EARTH_DIS_METEOR, 'disaster parser meteor')
  call expect(earth_disaster_from_name('solar') == EARTH_DIS_SOLAR, 'disaster parser solar')

  call earth_trigger_disaster(sim, EARTH_DIS_HURRICANE, -50.0_dp, 22.0_dp)
  call expect(maxval(sim%speed_ms) > base_max_w + 10.0_sp, 'Cat-5 Hypercane boosts peak winds')

  call earth_trigger_disaster(sim, EARTH_DIS_METEOR, -40.0_dp, 20.0_dp)
  call expect(maxval(sim%temp_c) > base_max_t + 20.0_sp, 'Asteroid Impact creates thermal dome')

  call earth_trigger_disaster(sim, EARTH_DIS_VOLCANO, -20.0_dp, 50.0_dp)
  call earth_trigger_disaster(sim, EARTH_DIS_POLAR, 0.0_dp, 60.0_dp)
  call expect(minval(sim%temp_c) < base_min_t - 5.0_sp, 'Polar Vortex Collapse deepens Arctic cold')
  call earth_trigger_disaster(sim, EARTH_DIS_SOLAR, -40.0_dp, 60.0_dp)
  call earth_trigger_disaster(sim, EARTH_DIS_TSUNAMI, -30.0_dp, 0.0_dp)
  do k = 1, 8
    call earth_step(sim)
  end do
  call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
  call expect(all(ieee_is_finite(sim%speed_ms)) .and. all(ieee_is_finite(sim%temp_c)) .and. &
              maxval(rgb) > 180, 'all 6 simultaneous disasters stay finite and render brightly')
  call earth_clear_disasters(sim)
  call expect(sim%n_disasters == 0, 'earth_clear_disasters resets active disaster count')

  ! 7. Live multi-field global atmosphere attachment (u_ms, v_ms, clouds, temp_c).
  block
    real(sp) :: au(36, 18), av(36, 18), ac(36, 18), at(36, 18), bad_u(2, 2)
    integer :: ai, aj
    do aj = 1, 18
      do ai = 1, 36
        au(ai, aj) = 14.0_sp * cos(real(aj - 9, sp) * 0.18_sp)
        av(ai, aj) = 3.5_sp * sin(real(ai, sp) * 0.25_sp)
        ac(ai, aj) = 0.25_sp + 0.5_sp * real(mod(ai + aj, 2), sp)
        at(ai, aj) = 28.0_sp - 2.5_sp * abs(real(aj, sp) - 9.5_sp)
      end do
    end do
    au(1, 1) = -9999.0_sp
    call earth_attach_atmosphere(sim, au, av, ac, at, 'Live Open-Meteo Test', st, &
         nodata=-9999.0_sp, south_to_north=.true.)
    call expect(status_is_ok(st) .and. sim%has_real_atmo, &
         'earth_attach_atmosphere attaches 4-field live global weather cleanly')
    call earth_step(sim)
    call expect(sim%has_real_atmo .and. all(ieee_is_finite(sim%speed_ms)) .and. &
                all(ieee_is_finite(sim%clouds)) .and. all(ieee_is_finite(sim%temp_c)), &
         'earth_step preserves real atmosphere and finite fields')
    sim%proj = EARTH_PROJ_GLOBE
    sim%layer = EARTH_LAYER_WIND
    call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
    call expect(maxval(rgb) > 100, 'real atmosphere renders on 3D Blue Marble globe')
    sim%proj = EARTH_PROJ_MAP
    sim%layer = EARTH_LAYER_CLOUDS
    call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
    call expect(maxval(rgb) > 100, 'real atmosphere renders on 2D Blue Marble world map')
    bad_u = 1.0_sp
    call earth_attach_atmosphere(sim, bad_u, av, ac, at, 'Mismatched', st)
    call expect(.not. status_is_ok(st), 'earth_attach_atmosphere rejects mismatched array shapes')

    ! Wave 38 regression: global % cloud scale detection must scale 1.0% -> 0.01 (not 1.0!).
    ac = 1.0_sp
    ac(1, 1) = 80.0_sp
    call earth_attach_atmosphere(sim, au, av, ac, at, 'Percent Clouds Test', st, &
         nodata=-9999.0_sp, south_to_north=.true.)
    call expect(status_is_ok(st) .and. minval(sim%clouds) < 0.05_sp .and. maxval(sim%clouds) > 0.5_sp, &
         'earth_attach_atmosphere applies global percent cloud scaling without clamping 1% to 100%')

    ! Spherical vorticity metric check: solid-body zonal rotation u = U0*cos(phi), v = 0
    ! has exact spherical vorticity zeta = -(1/(R*cos phi)) d(u*cos phi)/dphi = +2*U0*sin(phi)/R.
    block
      real(sp) :: su(72, 36), sv(72, 36), sc2(72, 36), st2(72, 36)
      real(dp) :: phi_j, zeta_exact, zeta_meas
      integer :: j45
      do aj = 1, 36
        ! south_to_north = .true.: aj=1 is south pole (-87.5 deg), aj=36 is north pole (+87.5 deg).
        phi_j = (-90.0_dp + (real(aj, dp) - 0.5_dp) * 180.0_dp / 36.0_dp) * DEG2RAD
        do ai = 1, 72
          su(ai, aj) = real(20.0_dp * cos(phi_j), sp)
          sv(ai, aj) = 0.0_sp
          sc2(ai, aj) = 0.1_sp
          st2(ai, aj) = 15.0_sp
        end do
      end do
      call earth_attach_atmosphere(sim, su, sv, sc2, st2, 'Solid-Body Rotation', st, &
           south_to_north=.true.)
      call expect(status_is_ok(st), 'earth_attach_atmosphere accepts solid-body wind field')
      j45 = nint((90.0_dp - 45.0_dp) / 180.0_dp * real(sim%nlat, dp))
      phi_j = (90.0_dp - (real(j45, dp) - 0.5_dp) * 180.0_dp / real(sim%nlat, dp)) * DEG2RAD
      zeta_exact = 2.0_dp * 20.0_dp * sin(phi_j) / EARTH_RADIUS_M
      zeta_meas = real(sim%vort(sim%nlon / 2, j45), dp)
      call expect(abs(zeta_meas - zeta_exact) / abs(zeta_exact) < 0.05_dp, &
           'earth_attach_atmosphere spherical vorticity includes -u*tan(phi)/R metric term')
    end block
  end block

  ! 8. Real NOAA NHC HURDAT2 historical storm (Hurricane Katrina AL122005) on Blue Marble Earth.
  block
    type(hurdat_archive_t) :: harc
    integer :: h_idx
    character(len=160) :: sub_s
    call hurdat_read_file('scenarios/hurdat2_legends.txt', harc, st)
    call expect(status_is_ok(st), 'hurdat_read_file loads bundled NOAA HURDAT2 archive')
    if (status_is_ok(st)) then
      h_idx = hurdat_find_storm(harc, 'KATRINA')
      call expect(h_idx > 0, 'hurdat_find_storm locates Hurricane Katrina (AL122005)')
      if (h_idx > 0) then
        call earth_attach_hurdat(sim, harc%storms(h_idx), st, step_rate=0.5_dp)
        call expect(status_is_ok(st) .and. sim%has_hurdat .and. &
             nint(sim%hd_cur_vmax_kt) == 150 .and. nint(sim%hd_cur_pmin) == 902, &
             'earth_attach_hurdat initializes Katrina at exact NOAA Cat 5 peak (150 kt, 902 hPa)')
        call earth_hurdat_subtitle(sim, sub_s)
        call expect(index(sub_s, '150 kt') > 0 .and. index(sub_s, '902 hPa') > 0, &
             'earth_hurdat_subtitle formats accurate NOAA provenance')
        sim%proj = EARTH_PROJ_GLOBE
        sim%layer = EARTH_LAYER_WIND
        call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
        call expect(maxval(rgb) > 150, 'NOAA Katrina renders cleanly on 3D Blue Marble globe')
        call earth_step(sim)
        sim%proj = EARTH_PROJ_MAP
        call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
        call expect(maxval(rgb) > 150 .and. all(ieee_is_finite(sim%speed_ms)), &
             'NOAA Katrina advances and renders cleanly on 2D Blue Marble world map')
        call earth_set_hurdat_pos(sim, 1.0_dp)
        call expect(abs(sim%hd_pos - 1.0_dp) < 1.0e-9_dp, 'earth_set_hurdat_pos seeks track cleanly')
        block
          real(sp) :: peak_w1, peak_w2
          peak_w1 = maxval(sim%speed_ms)
          call earth_set_hurdat_pos(sim, 1.0_dp)
          peak_w2 = maxval(sim%speed_ms)
          call expect(abs(peak_w2 - peak_w1) < 1.0e-4_sp, &
               'repeated earth_set_hurdat_pos is idempotent (no wind stacking)')
        end block
      end if
      call hurdat_destroy(harc)
    end if
  end block

  ! 8b. Dateline-crossing HURDAT2 track interpolation stays near +/-180 deg (never jumps to 0).
  block
    type(hurdat_storm_t) :: dl_storm
    dl_storm%storm_id = 'WP992026'
    dl_storm%name = 'DATELINE'
    dl_storm%npts = 2
    allocate(dl_storm%pts(2))
    dl_storm%pts(1)%yyyymmdd = 20260901; dl_storm%pts(1)%hhmm = 0
    dl_storm%pts(1)%status = 'HU'; dl_storm%pts(1)%lat = 20.0_dp; dl_storm%pts(1)%lon = 178.0_dp
    dl_storm%pts(1)%vmax_kt = 110; dl_storm%pts(1)%pmin_hpa = 945
    dl_storm%pts(2)%yyyymmdd = 20260901; dl_storm%pts(2)%hhmm = 600
    dl_storm%pts(2)%status = 'HU'; dl_storm%pts(2)%lat = 21.0_dp; dl_storm%pts(2)%lon = -178.0_dp
    dl_storm%pts(2)%vmax_kt = 120; dl_storm%pts(2)%pmin_hpa = 940
    call earth_attach_hurdat(sim, dl_storm, st)
    call expect(status_is_ok(st), 'earth_attach_hurdat attaches dateline-crossing storm')
    if (status_is_ok(st)) then
      call earth_set_hurdat_pos(sim, 1.5_dp)
      call expect(abs(sim%hd_cur_lon) > 179.0_dp, &
           'HURDAT2 dateline interpolation wraps across +/-180 deg instead of crossing 0 deg')
    end if
    deallocate(dl_storm%pts)
  end block

  ! 9. Wave 36: multi-frame animated atmosphere series (24h loop), real hazard events
  !    namelist (--events), and prognostic spherical barotropic vorticity transport.
  block
    real(sp) :: au3(24, 12, 3), av3(24, 12, 3), ac3(24, 12, 3), at3(24, 12, 3)
    character(len=32) :: t3(3)
    type(earth_event_t) :: evs(MAX_GEO_EVENTS)
    character(len=96) :: ev_src
    character(len=32) :: ev_utc
    character(len=128) :: ev_sub
    integer :: n_ev, f_i, ai, aj
    real(sp) :: t_frame1, t_mid, t_frame2

    do f_i = 1, 3
      write(t3(f_i), '(a,i2.2,a)') '2026-12-14T', 11 + f_i, ':00:00Z'
      do aj = 1, 12
        do ai = 1, 24
          au3(ai, aj, f_i) = real(8.0 + 4.0 * f_i, sp)
          av3(ai, aj, f_i) = real(2.0 * f_i, sp)
          ac3(ai, aj, f_i) = real(0.20 * f_i, sp)
          at3(ai, aj, f_i) = real(10.0 + 5.0 * f_i, sp)
        end do
      end do
    end do
    call earth_attach_atmosphere_series(sim, au3, av3, ac3, at3, t3, 'Open-Meteo 3h Loop', st, &
         south_to_north=.true., step_rate=0.5_dp)
    call expect(status_is_ok(st) .and. sim%atmo_nt == 3 .and. trim(sim%atmo_cur_utc) == trim(t3(1)), &
         'earth_attach_atmosphere_series loads 3-frame animated atmosphere')
    t_frame1 = sim%temp_c(sim%nlon / 2, sim%nlat / 2)
    call earth_set_atmo_pos(sim, 1.5_dp)
    t_mid = sim%temp_c(sim%nlon / 2, sim%nlat / 2)
    call earth_set_atmo_pos(sim, 2.0_dp)
    t_frame2 = sim%temp_c(sim%nlon / 2, sim%nlat / 2)
    call expect(abs(t_mid - 0.5_sp * (t_frame1 + t_frame2)) < 1.0e-3_sp, &
         'earth_set_atmo_pos smoothly linearly interpolates temperature between frames')
    call earth_step(sim)
    call earth_step(sim)
    call earth_step(sim)
    call expect(sim%atmo_pos >= 1.0_dp .and. sim%atmo_pos <= 3.0_dp, &
         'earth_step smoothly loops animated multi-frame atmosphere')

    ! Bundled global hazard events namelist & overlay rendering (Globe + Map).
    call earth_read_events_nml('scenarios/global_events_sample.nml', evs, n_ev, ev_src, ev_utc, st)
    call expect(status_is_ok(st) .and. n_ev == 8, 'earth_read_events_nml loads 8 bundled events')
    call earth_attach_events(sim, evs, n_ev, ev_src, ev_utc)
    ev_sub = earth_events_subtitle(sim)
    call expect(sim%has_events .and. index(ev_sub, 'EVENTS(8)') > 0, &
         'earth_attach_events and subtitle report exact event provenance')
    sim%proj = EARTH_PROJ_GLOBE
    call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
    call expect(maxval(rgb) > 200, 'real hazard beacons render brightly on 3D Globe')
    sim%proj = EARTH_PROJ_MAP
    call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
    call expect(maxval(rgb) > 200, 'real hazard beacons render brightly on 2D Map')

    ! Path traversal rejection in earth_read_events_nml.
    call earth_read_events_nml('../evil_events.nml', evs, n_ev, ev_src, ev_utc, st)
    call expect(.not. status_is_ok(st), 'earth_read_events_nml rejects path traversal')
  end block

  ! 9b. Prognostic RK2 spherical barotropic vorticity transport convergence (64x32 vs 128x64).
  block
    real(dp) :: err_c, err_f
    call check_barotropic_step_grid(64, 32, err_c)
    call check_barotropic_step_grid(128, 64, err_f)
    write(output_unit, '(a,es10.3,a,es10.3,a,f4.2)') &
         '[Prognostic Spherical Barotropic] relL2(64x32)=', err_c, &
         ' relL2(128x64)=', err_f, ' ratio=', err_c / max(1.0e-15_dp, err_f)
    call expect(err_f < 5.0e-3_dp .and. err_f < 0.30_dp * err_c, &
         'earth_step_barotropic converges at 2nd order against exact Rossby-Haurwitz wave')
  end block

  ! 10. Wave 41: smooth zoom, screen-to-latlon inversion, click-to-inspect probe,
  !     and sun-weighted exterior Rayleigh limb (dayside brighter than nightside).
  block
    type(earth_probe_t) :: pr
    real(dp) :: plon, plat
    character(len=128) :: ps
    logical :: phit
    integer :: r_day, r_night, limb_rgb(3, 160, 160)

    sim%proj = EARTH_PROJ_GLOBE
    sim%layer = EARTH_LAYER_WIND
    sim%cam_lon_deg = -40.0_dp
    sim%cam_lat_deg = 20.0_dp
    sim%cam_zoom = 1.0_dp
    call earth_screen_to_latlon(sim, 80, 80, 160, 160, plon, plat, phit, 1.0_dp)
    call expect(phit .and. abs(plon - sim%cam_lon_deg) < 2.0_dp .and. abs(plat - sim%cam_lat_deg) < 2.0_dp, &
         'earth_screen_to_latlon inverts globe center back to camera (lon, lat)')
    call earth_screen_to_latlon(sim, 1, 1, 160, 160, plon, plat, phit, 1.0_dp)
    call expect(.not. phit, 'earth_screen_to_latlon reports clean miss in outer space')

    call earth_probe_point(sim, -40.0_dp, 20.0_dp, pr)
    ps = earth_format_probe(pr)
    call expect(pr%valid .and. ieee_is_finite(pr%speed_ms) .and. ieee_is_finite(pr%temp_c) .and. &
                index(ps, 'PROBE ') == 1, 'earth_probe_point and earth_format_probe return valid telemetry')

    ! Sun at +90 deg east of camera: right exterior limb is sunlit, left exterior limb is nightside.
    sim%cam_lon_deg = 0.0_dp
    sim%cam_lat_deg = 0.0_dp
    sim%sun_lon_deg = 90.0_dp
    sim%cam_zoom = 1.0_dp
    sim%has_probe = .true.
    sim%probe_lon_deg = 0.0_dp
    sim%probe_lat_deg = 0.0_dp
    call earth_render_rgb(sim, lut, DISPLAY_OLED, limb_rgb, 160, 160, 1.0_dp)
    ! Globe radius = 0.455 * 160 = 72.8 px around cx=80.5 -> exterior limb at px=156 (day) vs px=5 (night).
    r_day   = sum(limb_rgb(:, 156, 80))
    r_night = sum(limb_rgb(:,   5, 80))
    call expect(r_day > r_night + 40, 'dayside exterior Rayleigh limb is much brighter than nightside limb')

    ! Prograde West-to-East Earth globe auto-spin through a space-fixed solar terminator.
    sim%proj = EARTH_PROJ_GLOBE
    sim%cam_lon_deg = -75.0_dp
    sim%sun_lon_deg = -30.0_dp
    sim%auto_spin = .true.
    sim%use_utc_sun = .false.
    call earth_step(sim)
    call expect(sim%cam_lon_deg < -75.0_dp .and. sim%cam_lon_deg > -76.0_dp .and. &
         abs((sim%sun_lon_deg - sim%cam_lon_deg) - 45.0_dp) < 1.0e-9_dp, &
         'earth auto_spin rotates prograde West-to-East through a stationary solar terminator')

    ! Zoomed 2D Map round-trip and probe reticle rendering.
    sim%proj = EARTH_PROJ_MAP
    sim%cam_zoom = 2.0_dp
    sim%cam_lon_deg = -75.0_dp
    sim%cam_lat_deg = 30.0_dp
    call earth_screen_to_latlon(sim, 80, 80, 160, 160, plon, plat, phit, 1.0_dp)
    call expect(phit .and. abs(plon + 75.0_dp) < 2.0_dp .and. abs(plat - 30.0_dp) < 2.0_dp, &
         'zoomed 2D Map earth_screen_to_latlon maps viewport center to camera (lon, lat)')
    sim%probe_lon_deg = plon
    sim%probe_lat_deg = plat
    call earth_render_rgb(sim, lut, DISPLAY_OLED, limb_rgb, 160, 160, 1.0_dp)
    call expect(minval(limb_rgb) >= 0 .and. maxval(limb_rgb) <= 255 .and. maxval(limb_rgb) > 120, &
         'zoomed 2D Map with active probe reticle renders cleanly')
    sim%has_probe = .false.
    sim%cam_zoom = 1.0_dp
  end block

  ! 11. Wave 42 regression: solar cloud drop shadow projects AWAY from the sun (west when sun is east).
  block
    integer :: sh_rgb(3, 180, 90), ci, cj, px_w, px_e, py_eq, lum_w, lum_e
    sim%proj = EARTH_PROJ_MAP
    sim%layer = EARTH_LAYER_CLOUDS
    sim%cam_zoom = 1.0_dp
    sim%show_grid = .false.
    sim%show_drifters = .false.
    sim%has_hurdat = .false.
    sim%has_ext_data = .false.
    sim%has_events = .false.
    sim%sun_lon_deg = 45.0_dp    ! Sun is East of lon=0 over the Atlantic ocean (lon=0, lat=0)
    sim%clouds = 0.0_sp
    ! Place a dense localized cloud deck at lon=0 deg (Atlantic ocean), lat=0 deg.
    ci = sim%nlon / 2
    cj = sim%nlat / 2
    sim%clouds(max(1, ci - 1):min(sim%nlon, ci + 1), max(1, cj - 1):min(sim%nlat, cj + 1)) = 1.0_sp
    call earth_render_rgb(sim, lut, DISPLAY_OLED, sh_rgb, 180, 90, 1.0_dp)
    ! Just west of cloud (lon ~ -4 deg -> px=88) should be darkened by cloud shadow vs east (px=93).
    py_eq = 45
    px_w = 88
    px_e = 93
    lum_w = sum(sh_rgb(:, px_w, py_eq))
    lum_e = sum(sh_rgb(:, px_e, py_eq))
    call expect(lum_w < lum_e, 'cloud drop shadow falls away from east sun (west darker than east)')
  end block

  ! 12. Wave 45: Spencer (1971) UTC solar position, camera clamp, bathymetry, wind LIC & HiDPI cache.
  block
    real(dp) :: slon, slat, e_mar, e_atl_ridge, e_atl_basin
    integer :: lic_rgb(3, 140, 70), base_rgb_m(3, 140, 70), hi_a(3, 300, 150), hi_b(3, 300, 150)
    integer :: yr, mo, dy, hr, mn, sc_i
    logical :: ok_u

    call earth_solar_from_utc(2026, 6, 21, 12, 0, 0, slon, slat)
    call expect(abs(slat - 23.4_dp) < 0.3_dp .and. abs(slon) < 2.0_dp, &
         'UTC June solstice 12:00Z gives +23.4 deg declination and ~0 deg solar noon')
    call earth_solar_from_utc(2026, 12, 21, 12, 0, 0, slon, slat)
    call expect(abs(slat + 23.4_dp) < 0.3_dp .and. abs(slon) < 2.0_dp, &
         'UTC Dec solstice 12:00Z gives -23.4 deg declination and ~0 deg solar noon')
    call earth_solar_from_utc(2026, 3, 20, 18, 0, 0, slon, slat)
    call expect(abs(slat) < 1.5_dp .and. abs(slon + 90.0_dp) < 3.0_dp, &
         'UTC March equinox 18:00Z gives ~0 deg declination and ~-90 deg sub-solar lon')

    call earth_parse_utc('2026-06-21T15:30:00Z', yr, mo, dy, hr, mn, sc_i, ok_u)
    call expect(ok_u .and. yr == 2026 .and. mo == 6 .and. dy == 21 .and. hr == 15 .and. mn == 30, &
         'earth_parse_utc parses ISO-8601 timestamp')
    call earth_set_utc(sim, '2026-06-21T15:30:00Z', st)
    call expect(status_is_ok(st) .and. sim%use_utc_sun .and. abs(sim%sun_lat_deg - 23.4_dp) < 0.3_dp, &
         'earth_set_utc pins solar position from valid UTC')
    call earth_set_utc(sim, 'not-a-timestamp', st)
    call expect(.not. status_is_ok(st), 'earth_set_utc rejects malformed UTC timestamp')

    call earth_set_camera(sim, lon_deg=200.0_dp, lat_deg=95.0_dp, zoom_factor=9.0_dp)
    call expect(abs(sim%cam_lon_deg + 160.0_dp) < 1.0e-9_dp .and. &
                abs(sim%cam_lat_deg - 89.5_dp) < 1.0e-9_dp .and. &
                abs(sim%cam_zoom - 3.5_dp) < 1.0e-9_dp, &
         'earth_set_camera wraps lon and clamps lat/zoom safely')
    call earth_set_camera(sim, lon_deg=-40.0_dp, lat_deg=20.0_dp, zoom_factor=1.0_dp)

    e_mar = earth_elevation_m(142.2_dp, 11.4_dp, .false., shelf_in=0.0_dp)
    e_atl_ridge = earth_elevation_m(-30.0_dp, 38.0_dp, .false., shelf_in=0.0_dp)
    e_atl_basin = earth_elevation_m(-50.0_dp, 28.0_dp, .false., shelf_in=0.0_dp)
    call expect(e_mar < -6000.0_dp .and. e_atl_ridge > e_atl_basin + 500.0_dp, &
         'ocean bathymetry models Mariana Trench (< -6000 m) and Mid-Atlantic Ridge relief')

    ! 12b. Wave 87: Savric (2018) Equal Earth round-trip, equal-area Jacobian, contours, and probe.
    block
      real(dp) :: x0, y0, xp, yp, xq, yq, lo_r, la_r, jac0, jac_k, lat_t, eps_j, plon_e, plat_e
      integer :: eq_rgb(3, 240, 120), kt
      logical :: ok_e, hit_e
      real(dp), parameter :: TEST_LATS(4) = [0.0_dp, 30.0_dp, 60.0_dp, 80.0_dp]

      eps_j = 1.0e-4_dp
      jac0 = 0.0_dp
      do kt = 1, 4
        lat_t = TEST_LATS(kt)
        call earth_equal_earth_fwd(25.0_dp, lat_t, 0.0_dp, x0, y0)
        call earth_equal_earth_inv(x0, y0, 0.0_dp, lo_r, la_r, ok_e)
        call expect(ok_e .and. abs(lo_r - 25.0_dp) < 1.0e-10_dp .and. abs(la_r - lat_t) < 1.0e-10_dp, &
             'Equal Earth forward/inverse round-trip accurate to < 1e-10 deg')
        call earth_equal_earth_fwd(25.0_dp + eps_j, lat_t, 0.0_dp, xp, yp)
        call earth_equal_earth_fwd(25.0_dp, lat_t + eps_j, 0.0_dp, xq, yq)
        jac_k = abs(((xp - x0) * (yq - y0) - (yp - y0) * (xq - x0)) / &
                (eps_j * eps_j * DEG2RAD * DEG2RAD * cos(lat_t * DEG2RAD)))
        if (kt == 1) then
          jac0 = jac_k
        else
          call expect(abs(jac_k - jac0) / max(1.0e-12_dp, jac0) < 1.0e-5_dp, &
               'Equal Earth Jacobian preserves exact spherical surface area across latitudes')
        end if
      end do
      call expect(earth_land_frac_deg(18.0_dp, 8.0_dp) > 0.99_dp .and. &
                  earth_land_frac_deg(-150.0_dp, 0.0_dp) < 0.01_dp, &
           'earth_land_frac_deg returns 1.0 inland and 0.0 mid-ocean')

      sim%proj = EARTH_PROJ_EQUAL_EARTH
      sim%show_contours = .true.
      call earth_render_rgb(sim, lut, DISPLAY_OLED, eq_rgb, 240, 120, 1.0_dp)
      call earth_screen_to_latlon(sim, 120, 60, 240, 120, plon_e, plat_e, hit_e, 1.0_dp)
      call expect(hit_e .and. abs(plon_e) < 3.0_dp .and. abs(plat_e) < 3.0_dp .and. maxval(eq_rgb) > 120, &
           'Equal Earth projection renders cleanly with synoptic isobars and exact probe inverse')
      sim%show_contours = .false.
      sim%proj = EARTH_PROJ_GLOBE
    end block

    sim%proj = EARTH_PROJ_GLOBE
    sim%layer = EARTH_LAYER_WIND
    sim%show_drifters = .true.
    sim%show_lic = .false.
    call earth_render_rgb(sim, lut, DISPLAY_OLED, base_rgb_m, 140, 70, 1.0_dp)
    sim%show_lic = .true.
    call earth_render_rgb(sim, lut, DISPLAY_OLED, lic_rgb, 140, 70, 1.0_dp)
    call expect(any(lic_rgb /= base_rgb_m) .and. minval(lic_rgb) >= 0 .and. maxval(lic_rgb) <= 255, &
         'spherical wind LIC modifies Earth Globe RGB cleanly within [0, 255]')
    sim%proj = EARTH_PROJ_MAP
    call earth_render_rgb(sim, lut, DISPLAY_OLED, hi_a, 300, 150, 1.0_dp)
    call earth_render_rgb(sim, lut, DISPLAY_OLED, hi_b, 300, 150, 1.0_dp)
    call expect(sim%hc_valid .and. all(hi_a == hi_b), &
         'cached HiDPI map terrain produces identical RGB on repeat frame')
    sim%show_lic = .false.
  end block

  ! 11. Wave 48: Prognostic spherical shallow-water dynamical core inside Earth viewer.
  block
    character(len=96) :: psub
    call earth_enable_prognostic(sim, 'galewsky', st, pre_days=1.0_dp)
    call expect(status_is_ok(st) .and. sim%use_prog_swe, &
         'earth_enable_prognostic initializes Galewsky barotropic jet cleanly')
    call earth_step(sim)
    call earth_step(sim)
    psub = earth_prognostic_subtitle(sim)
    sim%proj = EARTH_PROJ_GLOBE
    sim%layer = EARTH_LAYER_VORT
    call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
    call expect(index(psub, 'Galewsky') > 0 .and. all(ieee_is_finite(sim%vort)) .and. &
                maxval(sim%speed_ms) > 40.0_sp .and. maxval(rgb) > 100, &
         'prognostic SWE advances and renders cleanly on 3D Blue Marble globe')
    call earth_enable_prognostic(sim, 'baroclinic', st, pre_days=1.0_dp)
    call expect(status_is_ok(st) .and. sim%use_prog_swe .and. sim%use_prog_swe2, &
         'earth_enable_prognostic initializes 2-layer baroclinic cyclogenesis cleanly')
    call earth_step(sim)
    call earth_step(sim)
    psub = earth_prognostic_subtitle(sim)
    sim%proj = EARTH_PROJ_GLOBE
    sim%layer = EARTH_LAYER_TEMP
    call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
    call expect(index(psub, '2L-SWE') > 0 .and. all(ieee_is_finite(sim%temp_c)) .and. &
                all(ieee_is_finite(sim%clouds)) .and. maxval(rgb) > 100, &
         '2-layer baroclinic prognostic SWE advances and renders frontal temp on globe')
    sim%layer = EARTH_LAYER_PV
    call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64, 1.0_dp)
    call expect(all(ieee_is_finite(sim%pv)) .and. maxval(sim%pv) > 2.0_sp .and. &
                minval(sim%pv) < -2.0_sp .and. maxval(rgb) > 100, &
         'Wave 88 Ertel PV layer renders finite signed NH/SH potential vorticity on globe')
    call expect(allocated(sim%albedo_rgb) .and. allocated(sim%night_lum) .and. &
                maxval(sim%albedo_rgb) > 200 .and. maxval(sim%night_lum) > 0.8_sp, &
         'Wave 88 NASA Blue Marble albedo & VIIRS Black Marble night lights decode cleanly')
    call earth_enable_prognostic(sim, 'open-meteo', st)
    call earth_step(sim)
    call expect(status_is_ok(st) .and. all(ieee_is_finite(sim%speed_ms)), &
         'prognostic SWE initializes from attached Earth atmosphere cleanly')
  end block

  deallocate(rgb, sc, ext_g)
  call earth_destroy(sim)

  write(output_unit, '(a,es9.2,a,es9.2,a,es9.2,a,es9.2)') &
       '[Earth Rossby-Haurwitz] div_rel=', div_rel, ' vort_rel=', vort_rel, &
       ' NH_vort=', v_nh, ' SH_vort=', v_sh
  if (failures > 0) then
    write(output_unit, '(a,i0,a)') 'check_earth: ', failures, ' failed'
    error stop 1
  end if
  write(output_unit, '(a)') 'check_earth: all passed'

contains

  !> Inviscid barotropic vorticity equation on the sphere. Use only sampled
  !> fields, never the production phase-speed expression, to form the budget.
  subroutine test_absolute_vorticity_transport()
    real(dp) :: h, dt, lon, lat, time, u, v, tendency, advect, dlon, dlat
    real(dp) :: residual(3), wrong, p
    integer :: level, ix, iy, it

    residual = 0.0_dp
    wrong = 0.0_dp
    do level = 1, 3
      h = 0.01_dp / 2**(level - 1)
      dt = h / EARTH_OMEGA
      do it = 0, 2
        time = 43200.0_dp * it
        do iy = -4, 4
          lat = 20.0_dp * iy * DEG2RAD
          do ix = 0, 15
            lon = -PI_DP + ix * PI_DP / 8
            call earth_rh_wind(lon, lat, time, u, v)
            tendency = (earth_rh_vorticity(lon, lat, time + dt) - earth_rh_vorticity(lon, lat, time - dt)) / (2*dt)
            dlon = (earth_rh_vorticity(lon+h, lat, time) - earth_rh_vorticity(lon-h, lat, time)) / (2*h)
            dlat = (earth_rh_vorticity(lon, lat+h, time) - earth_rh_vorticity(lon, lat-h, time)) / (2*h) &
                 + 2*EARTH_OMEGA*cos(lat)
            advect = (u * dlon / cos(lat) + v * dlat) / EARTH_RADIUS_M
            residual(level) = max(residual(level), abs(tendency + advect))
            ! Reversing the wave's propagation reverses its instantaneous time derivative.
            if (level == 3) wrong = max(wrong, abs(advect - tendency))
          end do
        end do
      end do
    end do
    do level = 2, 3
      p = log(residual(level-1) / residual(level)) / log(2.0_dp)
      call expect(abs(p - 2.0_dp) < 0.05_dp, 'absolute vorticity residual converges at second order')
    end do
    write(output_unit, '(a,3es11.3,a,es11.3)') 'Barotropic residuals (1/s^2) ', residual, ' reversed ', wrong
    call expect(residual(3) < 1.0e-13_dp .and. wrong > 1000*residual(3), 'propagation direction and budget')
  end subroutine test_absolute_vorticity_transport


  subroutine check_barotropic_step_grid(nl, nt, rel_err)
    integer, intent(in) :: nl, nt
    real(dp), intent(out) :: rel_err
    real(dp), allocatable :: z(:, :), u(:, :), v(:, :)
    real(dp) :: lon_r, lat_r, dt_s, t_cur, z_ex, num2, den2
    integer :: ii, jj, stp

    allocate(z(nl, nt), u(nl, nt), v(nl, nt))
    do jj = 1, nt
      lat_r = (90.0_dp - (real(jj, dp) - 0.5_dp) * 180.0_dp / real(nt, dp)) * DEG2RAD
      do ii = 1, nl
        lon_r = (-180.0_dp + (real(ii, dp) - 0.5_dp) * 360.0_dp / real(nl, dp)) * DEG2RAD
        z(ii, jj) = earth_rh_vorticity(lon_r, lat_r, 0.0_dp)
      end do
    end do

    dt_s = 600.0_dp
    do stp = 1, 6
      t_cur = real(stp - 1, dp) * dt_s + 0.5_dp * dt_s
      do jj = 1, nt
        lat_r = (90.0_dp - (real(jj, dp) - 0.5_dp) * 180.0_dp / real(nt, dp)) * DEG2RAD
        do ii = 1, nl
          lon_r = (-180.0_dp + (real(ii, dp) - 0.5_dp) * 360.0_dp / real(nl, dp)) * DEG2RAD
          call earth_rh_wind(lon_r, lat_r, t_cur, u(ii, jj), v(ii, jj))
        end do
      end do
      call earth_step_barotropic(z, u, v, nl, nt, dt_s)
    end do

    t_cur = 6.0_dp * dt_s
    num2 = 0.0_dp; den2 = 0.0_dp
    do jj = 1, nt
      lat_r = (90.0_dp - (real(jj, dp) - 0.5_dp) * 180.0_dp / real(nt, dp)) * DEG2RAD
      if (abs(lat_r) > 60.0_dp * DEG2RAD) cycle
      do ii = 1, nl
        lon_r = (-180.0_dp + (real(ii, dp) - 0.5_dp) * 360.0_dp / real(nl, dp)) * DEG2RAD
        z_ex = earth_rh_vorticity(lon_r, lat_r, t_cur)
        num2 = num2 + (z(ii, jj) - z_ex)**2
        den2 = den2 + z_ex**2
      end do
    end do
    rel_err = sqrt(num2 / max(1.0e-30_dp, den2))
    deallocate(z, u, v)
  end subroutine check_barotropic_step_grid

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(output_unit, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_earth
