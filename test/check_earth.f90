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
       EARTH_PROJ_MAP, EARTH_LAYER_WIND, EARTH_LAYER_CLOUDS, EARTH_LAYER_TEMP, &
       EARTH_LAYER_VORT, EARTH_LAYER_DATA, EARTH_DIS_HURRICANE, EARTH_DIS_METEOR, &
       EARTH_DIS_VOLCANO, EARTH_DIS_POLAR, EARTH_DIS_SOLAR, EARTH_DIS_TSUNAMI, &
       earth_sim_t, earth_disaster_from_name, earth_trigger_disaster, &
       earth_clear_disasters, &
       earth_coriolis_f, earth_rh_phase_speed, earth_rh_wind, earth_rh_vorticity, &
       earth_is_land_deg, earth_init, earth_destroy, earth_step, &
       earth_attach_grid, earth_render_rgb, earth_render_scalar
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

  ! 3. Built-in pure-Fortran world continental landmask check.
  call expect(earth_is_land_deg(-122.3_dp, 47.6_dp), 'Seattle (-122.3, 47.6) is land')
  call expect(earth_is_land_deg(-74.0_dp, 40.7_dp),  'New York (-74.0, 40.7) is land')
  call expect(earth_is_land_deg(-0.1_dp, 51.5_dp),   'London (-0.1, 51.5) is land')
  call expect(earth_is_land_deg(139.7_dp, 35.7_dp),  'Tokyo (139.7, 35.7) is land')
  call expect(earth_is_land_deg(151.2_dp, -33.9_dp), 'Sydney (151.2, -33.9) is land')
  call expect(earth_is_land_deg(-43.2_dp, -22.9_dp), 'Rio (-43.2, -22.9) is land')
  call expect(earth_is_land_deg(31.2_dp, 30.0_dp),   'Cairo (31.2, 30.0) is land')
  call expect(earth_is_land_deg(0.0_dp, -80.0_dp),   'Antarctica (0.0, -80.0) is land')
  call expect(.not. earth_is_land_deg(-150.0_dp, 0.0_dp), 'Mid-Pacific is ocean')
  call expect(.not. earth_is_land_deg(-35.0_dp, 25.0_dp), 'Mid-Atlantic is ocean')
  call expect(.not. earth_is_land_deg(75.0_dp, -20.0_dp), 'Mid-Indian Ocean is ocean')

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

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(output_unit, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_earth
