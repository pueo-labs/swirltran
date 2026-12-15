!> Wave 35 verification suite for swirltran_shoreline (Audusse 2004 Hydrostatic
!> Reconstruction wetting/drying shallow-water and coastal tsunami run-up solver).
!>
!> Verifies:
!>   1. Emerging dry island + coastal beach exact lake-at-rest (< 1e-14) in 2D
!>      (both wall and periodic BCs, 1st- and 2nd-order MUSCL).
!>   2. Ritter (1892) wet-dry dam break exact analytical solution + mesh convergence
!>      + zero-floor exact mass conservation (< 1e-13).
!>   3. Thacker (1981) 2D parabolic bowl exact oscillating planar shoreline oracle.
!>   4. Real Cascadia bathymetry (scenarios/cascadia_trench.asc) coastal inundation,
!>      Manning bed friction energy dissipation, interactive controls, invalid args,
!>      and bit-exact determinism.
program check_shoreline
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_ingest, only: asc_grid_t, asc_read_grid, asc_to_bathymetry, asc_destroy
  use swirltran_palette, only: DISPLAY_OLED, DISPLAY_CRT, DISPLAY_VECTOR, DISPLAY_LCD
  use swirltran_shoreline, only: SHORE_BC_WALL, SHORE_BC_PERIODIC, SHORE_H_DRY, &
       shore_sim_t, shore_diag_t, shore_init, shore_destroy, &
       shore_init_island_rest, shore_init_dam_break, shore_init_thacker, &
       shore_init_coastal_preset, shore_init_terrain, &
       shore_thacker_exact, shore_ritter_exact, &
       shore_step, shore_step_cfl, shore_inject_wave, shore_stir, &
       shore_diagnostics, shore_display_field, shore_render_rgb, shore_checksum
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures

  failures = 0
  call test_emerging_island_lake_at_rest()
  call test_ritter_dry_dam_break()
  call test_thacker_parabolic_shoreline()
  call test_cascadia_coastal_runup_and_friction()
  call test_coastal_preset_determinism_and_guards()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_shoreline: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_shoreline: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_emerging_island_lake_at_rest()
    type(shore_sim_t) :: sim
    type(shore_diag_t) :: d0, d1
    type(status_t) :: st
    integer :: s, i, j, dry0
    real(dp) :: max_eta_err, max_mom, eta0, dt_used

    eta0 = 1.0_dp
    ! Test 2nd-order well-balanced wall basin with dry emerging central island + right beach.
    call shore_init(sim, 32, 24, 6.0_dp, 9.81_dp, 0.0_dp, SHORE_BC_WALL, SHORE_BC_WALL, st, &
         second_order=.true.)
    call expect(status_is_ok(st), 'shore_init island rest (wall, 2nd order)')
    call shore_init_island_rest(sim, eta0)
    call shore_diagnostics(sim, d0)
    dry0 = d0%dry_cells
    call expect(d0%wet_cells > 0 .and. d0%dry_cells > 20, 'island rest has both wet and dry cells')

    do s = 1, 60
      call shore_step_cfl(sim, dt_used, dt_max=0.05_dp)
    end do
    call shore_diagnostics(sim, d1)

    max_eta_err = 0.0_dp
    max_mom = 0.0_dp
    do j = 1, sim%ny
      do i = 1, sim%nx
        if (sim%h(i, j) > SHORE_H_DRY) then
          max_eta_err = max(max_eta_err, abs((sim%h(i, j) + sim%z(i, j)) - eta0))
        end if
        max_mom = max(max_mom, abs(sim%hu(i, j)), abs(sim%hv(i, j)))
      end do
    end do

    write(output_unit, '(a,es10.3,a,es10.3,a,es10.3,a,i0)') &
         '[Shoreline Lake-at-Rest 32x24] max|d_eta|=', max_eta_err, &
         ' max|hu,hv|=', max_mom, ' dM/M=', abs(d1%mass - d0%mass) / d0%mass, &
         ' dry=', d1%dry_cells
    call expect(max_eta_err < 1.0e-13_dp, 'emerging island lake-at-rest eta preserved < 1e-13')
    call expect(max_mom < 1.0e-13_dp, 'emerging island lake-at-rest velocity zero < 1e-13')
    call expect(d1%dry_cells == dry0 .and. d1%floor_repairs == 0, 'dry island stays dry with 0 repairs')
    call expect(abs(d1%mass - d0%mass) / d0%mass < 1.0e-14_dp, 'island lake-at-rest exact mass')
    call shore_destroy(sim)

    ! Also check periodic BCs + 1st-order mode.
    call shore_init(sim, 24, 24, 6.0_dp, 9.81_dp, 0.0_dp, SHORE_BC_PERIODIC, SHORE_BC_PERIODIC, st, &
         second_order=.false.)
    call expect(status_is_ok(st), 'shore_init periodic 1st order')
    call shore_init_island_rest(sim, eta0)
    do s = 1, 20
      call shore_step(sim, 0.04_dp)
    end do
    call shore_diagnostics(sim, d1)
    call expect(d1%max_speed < 1.0e-13_dp .and. d1%floor_repairs == 0, 'periodic 1st-order lake-at-rest')
    call shore_destroy(sim)
  end subroutine test_emerging_island_lake_at_rest

  subroutine test_ritter_dry_dam_break()
    real(dp) :: err_64, err_128, rel_m64, rel_m128

    call run_ritter_grid(64, err_64, rel_m64)
    call run_ritter_grid(128, err_128, rel_m128)
    write(output_unit, '(a,es10.3,a,es10.3,a,es10.3)') &
         '[Ritter Wet-Dry Dam Break] L1(64)=', err_64, ' L1(128)=', err_128, &
         ' dM/M(128)=', rel_m128
    call expect(rel_m64 < 1.0e-13_dp .and. rel_m128 < 1.0e-13_dp, 'Ritter exact mass conservation')
    call expect(err_128 < 0.035_dp, 'Ritter 128-cell L1 error vs analytical < 0.035')
    call expect(err_128 < 0.65_dp * err_64, 'Ritter L1 error shrinks cleanly under refinement')
  end subroutine test_ritter_dry_dam_break

  subroutine run_ritter_grid(nx, l1_err, rel_dm)
    integer, intent(in) :: nx
    real(dp), intent(out) :: l1_err, rel_dm
    type(shore_sim_t) :: sim
    type(shore_diag_t) :: d0, d1
    type(status_t) :: st
    integer :: i, s
    real(dp) :: ly, x, h_ex, sum_err, sum_ref, t_end, x_dam, h_left

    ! Domain Lx = 10.0, dam at x = 4.0, h_left = 1.0, g = 9.81 -> c0 = 3.132,
    ! wet front moves at 2*c0 = 6.264; at t = 0.6 s front is at x = 7.76 < 10.0!
    h_left = 1.0_dp
    x_dam = 4.0_dp
    t_end = 0.6_dp
    ly = 10.0_dp * (8.0_dp / real(nx, dp))
    call shore_init(sim, nx, 8, ly, 9.81_dp, 0.0_dp, SHORE_BC_WALL, SHORE_BC_PERIODIC, st)
    call expect(status_is_ok(st), 'shore_init Ritter')
    call shore_init_dam_break(sim, h_left, x_dam)
    call shore_diagnostics(sim, d0)

    do s = 1, 12
      call shore_step(sim, t_end / 12.0_dp)
    end do
    call shore_diagnostics(sim, d1)
    call expect(d1%min_h >= 0.0_dp .and. d1%floor_repairs == 0, 'Ritter strictly non-negative h (0 repairs)')
    rel_dm = abs(d1%mass - d0%mass) / d0%mass

    sum_err = 0.0_dp
    sum_ref = 0.0_dp
    do i = 1, nx
      x = (real(i, dp) - 0.5_dp) * sim%dx
      h_ex = shore_ritter_exact(x, sim%sim_time, x_dam, h_left, sim%g)
      sum_err = sum_err + abs(sim%h(i, 4) - h_ex)
      sum_ref = sum_ref + h_ex
    end do
    l1_err = sum_err / max(1.0e-12_dp, sum_ref)
    call shore_destroy(sim)
  end subroutine run_ritter_grid

  subroutine test_thacker_parabolic_shoreline()
    type(shore_sim_t) :: sim
    type(shore_diag_t) :: d0, d1
    type(status_t) :: st
    real(dp), allocatable :: h_ex(:, :), u_ex(:, :), v_ex(:, :)
    real(dp) :: h0, a_rad, eta_amp, omega, period, t_half, err2, ref2, rel_l2
    integer :: s, wet_min, wet_max

    ! Thacker (1981) 2D parabolic bowl on [0, 4] x [0, 4], a = 1.0, h0 = 0.5, eta_amp = 0.25.
    h0 = 0.5_dp
    a_rad = 1.0_dp
    eta_amp = 0.25_dp
    call shore_init(sim, 48, 48, 4.0_dp, 9.81_dp, 0.0_dp, SHORE_BC_WALL, SHORE_BC_WALL, st)
    call expect(status_is_ok(st), 'shore_init Thacker 2D parabolic bowl')
    call shore_init_thacker(sim, h0, a_rad, eta_amp)
    call shore_diagnostics(sim, d0)

    omega = sqrt(2.0_dp * sim%g * h0) / a_rad
    period = 2.0_dp * PI_DP / omega
    t_half = 0.5_dp * period

    wet_min = d0%wet_cells
    wet_max = d0%wet_cells
    do s = 1, 20
      call shore_step(sim, t_half / 20.0_dp)
      call shore_diagnostics(sim, d1)
      wet_min = min(wet_min, d1%wet_cells)
      wet_max = max(wet_max, d1%wet_cells)
    end do

    allocate(h_ex(48, 48), u_ex(48, 48), v_ex(48, 48))
    call shore_thacker_exact(sim, sim%sim_time, h0, a_rad, eta_amp, h_ex, u_ex, v_ex)
    err2 = sqrt(sum((sim%h - h_ex)**2))
    ref2 = sqrt(sum(h_ex**2))
    rel_l2 = err2 / max(1.0e-12_dp, ref2)

    write(output_unit, '(a,es10.3,a,es10.3,a,i0,a,i0)') &
         '[Thacker 1981 48x48 T/2] relL2=', rel_l2, &
         ' dM/M=', abs(d1%mass - d0%mass) / d0%mass, &
         ' wet=[', wet_min, '..', wet_max
    call expect(d1%min_h >= 0.0_dp .and. d1%floor_repairs == 0, 'Thacker strictly h>=0 with 0 repairs')
    call expect(abs(d1%mass - d0%mass) / d0%mass < 1.0e-13_dp, 'Thacker exact mass conservation')
    call expect(rel_l2 < 0.08_dp, 'Thacker 2D oscillating planar shoreline matches analytical relL2 < 0.08')
    deallocate(h_ex, u_ex, v_ex)
    call shore_destroy(sim)
  end subroutine test_thacker_parabolic_shoreline

  subroutine test_cascadia_coastal_runup_and_friction()
    type(asc_grid_t) :: ag
    type(shore_sim_t) :: sim_inv, sim_fric
    type(shore_diag_t) :: d0, d1, df
    type(status_t) :: st
    real(dp), allocatable :: b_dp(:, :)
    real(sp), allocatable :: elev_sp(:, :)
    integer :: s, max_flooded

    call asc_read_grid('scenarios/cascadia_trench.asc', ag, st)
    call expect(status_is_ok(st), 'read scenarios/cascadia_trench.asc')
    allocate(b_dp(48, 32), elev_sp(48, 32))
    call asc_to_bathymetry(ag, 48, 32, 1.0_dp, b_dp)
    elev_sp = real(b_dp, sp)
    call asc_destroy(ag)

    call shore_init(sim_inv, 48, 32, 10.0_dp, 9.81_dp, 0.0_dp, SHORE_BC_WALL, SHORE_BC_WALL, st)
    call expect(status_is_ok(st), 'shore_init Cascadia inviscid')
    call shore_init_terrain(sim_inv, elev_sp, wave_amp=0.38_dp)
    call shore_diagnostics(sim_inv, d0)
    call expect(d0%dry_cells > 50 .and. d0%wet_cells > 50, 'Cascadia has both ocean and dry coastline')

    call shore_init(sim_fric, 48, 32, 10.0_dp, 9.81_dp, 0.04_dp, SHORE_BC_WALL, SHORE_BC_WALL, st)
    call expect(status_is_ok(st), 'shore_init Cascadia Manning friction')
    call shore_init_terrain(sim_fric, elev_sp, wave_amp=0.38_dp)

    max_flooded = 0
    do s = 1, 55
      call shore_step(sim_inv, 0.06_dp)
      call shore_step(sim_fric, 0.06_dp)
      call shore_diagnostics(sim_inv, d1)
      max_flooded = max(max_flooded, d1%inundated_cells)
    end do
    call shore_diagnostics(sim_inv, d1)
    call shore_diagnostics(sim_fric, df)

    write(output_unit, '(a,i0,a,f6.4,a,es10.3,a,es10.3,a,es10.3)') &
         '[Cascadia Run-Up 48x32] peak_flooded=', max_flooded, &
         ' max_runup_z=', sim_inv%max_runup_ever, &
         ' dM/M=', abs(d1%mass - d0%mass) / d0%mass, &
         ' KE_inv=', d1%ke, ' KE_fric=', df%ke
    call expect(max_flooded > 15 .and. sim_inv%max_runup_ever > 0.02_dp, &
         'Cascadia tsunami actively inundates dry coastal land')
    call expect(abs(d1%mass - d0%mass) / d0%mass < 1.0e-13_dp, 'Cascadia exact mass conservation')
    call expect(d1%min_h >= 0.0_dp .and. d1%floor_repairs == 0, 'Cascadia 0 floor repairs')
    call expect(df%ke < d1%ke .and. df%min_h >= 0.0_dp, 'Manning bed friction dissipates KE cleanly')

    deallocate(b_dp, elev_sp)
    call shore_destroy(sim_inv)
    call shore_destroy(sim_fric)
  end subroutine test_cascadia_coastal_runup_and_friction

  subroutine test_coastal_preset_determinism_and_guards()
    type(shore_sim_t) :: s1, s2, bad
    type(shore_diag_t) :: d1, d2
    type(status_t) :: st
    real(sp), allocatable :: disp(:, :)
    integer :: step_i
    integer(i64) :: ck1, ck2

    ! Invalid argument guards.
    call shore_init(bad, 4, 16, 10.0_dp, 9.81_dp, 0.0_dp, SHORE_BC_WALL, SHORE_BC_WALL, st)
    call expect(.not. status_is_ok(st), 'reject nx < 8')
    call shore_init(bad, 16, 16, -1.0_dp, 9.81_dp, 0.0_dp, SHORE_BC_WALL, SHORE_BC_WALL, st)
    call expect(.not. status_is_ok(st), 'reject ly <= 0')
    call shore_init(bad, 16, 16, 10.0_dp, 9.81_dp, -0.1_dp, SHORE_BC_WALL, SHORE_BC_WALL, st)
    call expect(.not. status_is_ok(st), 'reject negative manning_n')
    call shore_init(bad, 16, 16, 10.0_dp, 9.81_dp, 0.0_dp, 99, SHORE_BC_WALL, st)
    call expect(.not. status_is_ok(st), 'reject invalid bc_x')

    ! Bit-exact determinism + interactive wave/stir + display field range.
    call shore_init(s1, 40, 24, 10.0_dp, 9.81_dp, 0.015_dp, SHORE_BC_WALL, SHORE_BC_WALL, st)
    call shore_init(s2, 40, 24, 10.0_dp, 9.81_dp, 0.015_dp, SHORE_BC_WALL, SHORE_BC_WALL, st)
    call shore_init_coastal_preset(s1)
    call shore_init_coastal_preset(s2)

    do step_i = 1, 20
      call shore_step(s1, 0.05_dp)
      call shore_step(s2, 0.05_dp)
    end do
    ck1 = shore_checksum(s1)
    ck2 = shore_checksum(s2)
    call expect(ck1 == ck2 .and. ck1 /= 0_i64, 'coastal preset bit-exact deterministic')

    call shore_diagnostics(s1, d1)
    call shore_inject_wave(s1)
    call shore_stir(s1, 0.35_sp, 0.50_sp, 1.0_sp)
    call shore_step(s1, 0.05_dp)
    call shore_diagnostics(s1, d2)
    call expect(d2%mass > d1%mass .and. d2%min_h >= 0.0_dp, 'wave inject & stir add water cleanly')

    allocate(disp(40, 24))
    call shore_display_field(s1, disp)
    call expect(all(ieee_is_finite(disp)), 'display field finite')
    call expect(minval(disp) >= 0.0_sp .and. maxval(disp) <= 1.0_sp, 'display field in [0, 1]')
    call expect(maxval(disp) - minval(disp) > 0.3_sp, 'display field has strong ocean/land contrast')

    ! Wave 41: persistent wet-sand high-water mark and multi-material RGB renderer.
    block
      integer, allocatable :: rgb(:, :, :)
      allocate(rgb(3, 80, 48))
      call expect(maxval(s1%max_h_land) > 0.0_dp, 'wet-sand high-water mark records coastal run-up')
      call shore_render_rgb(s1, DISPLAY_OLED, rgb, 80, 48)
      call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255 .and. maxval(rgb) > 150, &
           'shore_render_rgb OLED produces bounded high-contrast coastal RGB')
      call expect(any(rgb(3, :, :) > rgb(1, :, :) + 35) .and. any(rgb(2, :, :) > rgb(3, :, :) + 10), &
           'shore_render_rgb separates blue ocean from green/tan hillshaded terrain')
      call shore_render_rgb(s1, DISPLAY_CRT, rgb, 80, 48)
      call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255, 'shore_render_rgb CRT bounded')
      call shore_render_rgb(s1, DISPLAY_VECTOR, rgb, 80, 48)
      call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255, 'shore_render_rgb Vector bounded')
      call shore_render_rgb(s1, DISPLAY_LCD, rgb, 80, 48)
      call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255, 'shore_render_rgb LCD bounded')
      deallocate(rgb)
    end block

    ! Wave 38 regression: North-up display orientation + nodata & preserve_sea_level DEM guard.
    block
      real(sp) :: dem(16, 12), d_out(16, 12)
      type(shore_sim_t) :: sd
      integer :: ii, jj
      do jj = 1, 12
        do ii = 1, 16
          ! Physical j=ny (North) is dry land (+40 m), j=1 (South) is deep ocean (-100 m).
          if (jj >= 8) then
            dem(ii, jj) = 40.0_sp
          else
            dem(ii, jj) = -100.0_sp
          end if
        end do
      end do
      dem(2, 10) = -9999.0_sp
      call shore_init(sd, 16, 12, 10.0_dp, 9.81_dp, 0.0_dp, SHORE_BC_WALL, SHORE_BC_WALL, st)
      call shore_init_terrain(sd, dem, wave_amp=0.0_dp, nodata=-9999.0_sp, preserve_sea_level=.true.)
      call expect(sd%h(8, 12) <= 1.0e-12_dp .and. sd%z(8, 12) > 0.3_dp .and. sd%h(8, 1) > 0.5_dp, &
           'preserve_sea_level keeps z>0 dry at North (j=ny) and z<0 wet at South (j=1)')
      call expect(sd%z(2, 10) < 0.0_dp .and. abs(sd%z(2, 10) + 1.10_dp) < 1.0e-6_dp, &
           'nodata cell falls back to emin without corrupting elevation scale')
      call shore_display_field(sd, d_out)
      ! Renderer places display row 1 at top (North, dim dry land) and row ny at bottom (South, brighter ocean).
      call expect(d_out(8, 1) < d_out(8, 12), 'shore_display_field maps physical North (j=ny) to top row 1')
      call shore_destroy(sd)
    end block

    deallocate(disp)
    call shore_destroy(s1)
    call shore_destroy(s2)
  end subroutine test_coastal_preset_determinism_and_guards

  subroutine expect(cond, msg)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    if (.not. cond) then
      failures = failures + 1
      write(output_unit, '(a,a)') 'FAIL: ', msg
    end if
  end subroutine expect

end program check_shoreline
