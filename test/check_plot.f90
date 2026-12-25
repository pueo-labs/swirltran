!> Wave 55 verification suite for the pure-Fortran scientific plotting library
!> (swirltran_plot + swirl_save_figure_png in swirltran_viz).
program check_plot
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: THEME_THERMAL, THEME_AMBER, DISPLAY_OLED
  use swirltran_png, only: verify_png_file
  use swirltran_scene_display, only: scene_prov_t, scene_prov_init_default
  use swirltran_analysis, only: pod_result_t, compute_snapshot_pod, pod_destroy
  use swirltran_plot, only: plot_field_figure_png, plot_spectrum_png, plot_line_png, &
       plot_pod_png, plot_verify_skill_png
  use swirltran_viz, only: swirl_save_figure_png
  implicit none

  real(sp), parameter :: NODATA = -9999.0_sp
  integer :: failures, i, j, t, vw, vh, vfr
  real(sp) :: fld(24, 16), stack(16, 12, 6), prof(32)
  real(dp) :: fld_dp(20, 14), e_k(16)
  real(dp) :: v_acc(6), v_rmse(6), v_bias(6)
  type(scene_prov_t) :: prov
  type(pod_result_t) :: pod
  type(status_t) :: st

  failures = 0
  call scene_prov_init_default(prov)
  prov%has_bbox = .true.
  prov%lon_min = -130.0_dp; prov%lon_max = -110.0_dp
  prov%lat_min = 35.0_dp;   prov%lat_max = 50.0_dp

  do j = 1, 16
    do i = 1, 24
      fld(i, j) = sin(real(i, sp) * 0.35_sp) * cos(real(j, sp) * 0.40_sp) * 12.5_sp
    end do
  end do
  fld(2, 2) = NODATA

  ! 1. Publication 2D field figure PNG (field + colorbar + transects + histogram + stats).
  call plot_field_figure_png('build_test_plot_fig.png', fld, 24, 16, NODATA, &
       -12.5_dp, 12.5_dp, .false., THEME_THERMAL, DISPLAY_OLED, 12, 8, &
       'Synthetic Wind Anomaly', 'u_ms', 'm/s', st, prov_opt=prov)
  call expect(status_is_ok(st), 'plot_field_figure_png writes linear figure')
  call verify_png_file('build_test_plot_fig.png', vw, vh, vfr, st)
  call expect(status_is_ok(st) .and. vw == 1080 .and. vh == 680, &
       'plot_field_figure_png verified 1080x680 CRC-valid PNG')
  call remove_file('build_test_plot_fig.png')

  ! 1a. Wave 88 Lambert Conformal Conic (HRRR-style CONUS) automatic Natural Earth coastlines.
  block
    type(scene_prov_t) :: prov_lcc
    call scene_prov_init_default(prov_lcc)
    prov_lcc%has_bbox = .true.
    prov_lcc%lon_min = -123.0_dp; prov_lcc%lon_max = -66.0_dp
    prov_lcc%lat_min = 21.0_dp;   prov_lcc%lat_max = 49.0_dp
    prov_lcc%has_lcc = .true.
    prov_lcc%lcc_latin1 = 38.5_dp; prov_lcc%lcc_latin2 = 38.5_dp
    prov_lcc%lcc_lov = -97.5_dp
    prov_lcc%lcc_la1 = 21.138_dp;  prov_lcc%lcc_lo1 = -122.719_dp
    prov_lcc%lcc_dx_m = 225000.0_dp; prov_lcc%lcc_dy_m = 200000.0_dp
    prov_lcc%lcc_scan_mode = 64
    call plot_field_figure_png('build_test_plot_lcc.png', fld, 24, 16, NODATA, &
         -12.5_dp, 12.5_dp, .false., THEME_THERMAL, DISPLAY_OLED, 12, 8, &
         'HRRR Lambert Conformal Coastlines', 'REFC', 'dBZ', st, prov_opt=prov_lcc)
    call expect(status_is_ok(st), 'plot_field_figure_png writes LCC coastline figure')
    call verify_png_file('build_test_plot_lcc.png', vw, vh, vfr, st)
    call expect(status_is_ok(st) .and. vw == 1080 .and. vh == 680, &
         'LCC coastline figure verified 1080x680 CRC-valid PNG')
    call remove_file('build_test_plot_lcc.png')
  end block

  ! 1b. Symlog figure + constant field guard.
  call plot_field_figure_png('build_test_plot_symlog.png', fld, 24, 16, NODATA, &
       -12.5_dp, 12.5_dp, .true., THEME_AMBER, DISPLAY_OLED, 2, 2, &
       'Symlog NODATA Probe', 'vorticity', '1/s', st)
  call expect(status_is_ok(st), 'plot_field_figure_png handles symlog + NODATA probe')
  call verify_png_file('build_test_plot_symlog.png', vw, vh, vfr, st)
  call expect(status_is_ok(st) .and. vw == 1080 .and. vh == 680, 'symlog figure CRC-valid')
  call remove_file('build_test_plot_symlog.png')

  ! 2. Log-log isotropic energy spectrum PNG with -5/3 and -3 slope guides.
  do i = 1, 16
    e_k(i) = 10.0_dp * real(i, dp)**(-1.6666667_dp)
  end do
  call plot_spectrum_png('build_test_plot_spec.png', 'kinetic_energy', e_k, 16, -1.667_dp, st)
  call expect(status_is_ok(st), 'plot_spectrum_png writes log-log spectrum')
  call verify_png_file('build_test_plot_spec.png', vw, vh, vfr, st)
  call expect(status_is_ok(st) .and. vw == 960 .and. vh == 600, 'spectrum PNG verified 960x600')
  call remove_file('build_test_plot_spec.png')

  ! 3. 1D transect / time-series line plot PNG with NODATA gap.
  do i = 1, 32
    prof(i) = 15.0_sp + 4.0_sp * sin(real(i, sp) * 0.45_sp)
  end do
  prof(14) = NODATA; prof(15) = NODATA
  call plot_line_png('build_test_plot_line.png', 'Temperature Transect y=8', prof, 32, NODATA, &
       st, x_label_opt='X CELL', y_label_opt='C')
  call expect(status_is_ok(st), 'plot_line_png writes 1D transect with NODATA gap')
  call verify_png_file('build_test_plot_line.png', vw, vh, vfr, st)
  call expect(status_is_ok(st) .and. vw == 960 .and. vh == 540, 'line plot PNG verified 960x540')
  call remove_file('build_test_plot_line.png')

  ! 4. POD / EOF scree + 2x2 leading spatial EOF figure PNG.
  do t = 1, 6
    do j = 1, 12
      do i = 1, 16
        stack(i, j, t) = cos(real(t, sp) * 0.7_sp) * sin(real(i, sp) * 0.4_sp) + &
                         0.4_sp * sin(real(t, sp) * 1.1_sp) * cos(real(j, sp) * 0.5_sp)
      end do
    end do
  end do
  call compute_snapshot_pod(stack, 16, 12, 6, NODATA, 4, pod, st)
  call expect(status_is_ok(st), 'compute_snapshot_pod builds 4 modes for plot_pod_png')
  if (status_is_ok(st)) then
    call plot_pod_png('build_test_plot_pod.png', 'psi_anomaly', pod, 16, 12, st)
    call expect(status_is_ok(st), 'plot_pod_png writes scree + 2x2 EOF figure')
    call verify_png_file('build_test_plot_pod.png', vw, vh, vfr, st)
    call expect(status_is_ok(st) .and. vw == 1120 .and. vh == 680, 'POD figure PNG verified 1120x680')
    call remove_file('build_test_plot_pod.png')
    call pod_destroy(pod)
  end if

  ! 5. High-level swirltran_viz 1-line swirl_save_figure_png (sp + dp).
  do j = 1, 14
    do i = 1, 20
      fld_dp(i, j) = real(i - 10, dp)**2 - real(j - 7, dp)**2
    end do
  end do
  call swirl_save_figure_png('build_test_viz_fig_sp.png', fld, st, title='SP Figure', units='m/s', theme='ice')
  call expect(status_is_ok(st), 'swirl_save_figure_png (sp) succeeds')
  call verify_png_file('build_test_viz_fig_sp.png', vw, vh, vfr, st)
  call expect(status_is_ok(st) .and. vw == 1080 .and. vh == 680, 'swirl_save_figure_png (sp) CRC-valid')
  call remove_file('build_test_viz_fig_sp.png')

  call swirl_save_figure_png('build_test_viz_fig_dp.png', fld_dp, st, title='DP Saddle', units='Pa', theme='anomaly')
  call expect(status_is_ok(st), 'swirl_save_figure_png (dp) succeeds')
  call verify_png_file('build_test_viz_fig_dp.png', vw, vh, vfr, st)
  call expect(status_is_ok(st) .and. vw == 1080 .and. vh == 680, 'swirl_save_figure_png (dp) CRC-valid')
  call remove_file('build_test_viz_fig_dp.png')

  ! 6. NWP multi-lead forecast verification scorecard PNG (ACC + RMSE/Bias).
  v_acc  = [0.99_dp, 0.94_dp, 0.85_dp, 0.72_dp, 0.58_dp, 0.44_dp]
  v_rmse = [0.60_dp, 1.35_dp, 2.20_dp, 3.10_dp, 4.05_dp, 4.90_dp]
  v_bias = [0.05_dp, -0.12_dp, -0.25_dp, 0.18_dp, 0.35_dp, -0.40_dp]
  call plot_verify_skill_png('build_test_verify_skill.png', 'TMP_2m (GFS vs IFS)', 'K', &
       v_acc, v_rmse, v_bias, 6, st)
  call expect(status_is_ok(st), 'plot_verify_skill_png writes dual-panel skill scorecard')
  call verify_png_file('build_test_verify_skill.png', vw, vh, vfr, st)
  call expect(status_is_ok(st) .and. vw == 1040 .and. vh == 580, 'verify skill PNG verified 1040x580')
  call remove_file('build_test_verify_skill.png')
  call plot_verify_skill_png('../evil_verify.png', 'bad', 'K', v_acc, v_rmse, v_bias, 6, st)
  call expect(.not. status_is_ok(st), 'plot_verify_skill_png rejects .. traversal')

  ! 7. Reject path traversal & invalid sizes cleanly.
  call plot_spectrum_png('../evil_spec.png', 'bad', e_k, 16, -1.0_dp, st)
  call expect(.not. status_is_ok(st), 'plot_spectrum_png rejects .. traversal')
  call plot_line_png('build_test_plot_bad.png', 'bad', prof(1:1), 1, NODATA, st)
  call expect(.not. status_is_ok(st), 'plot_line_png rejects n < 2')

  if (failures == 0) then
    write(output_unit, '(a)') 'check_plot: all passed'
  else
    write(error_unit, '(a,i0)') 'check_plot: FAILED count=', failures
    error stop 1
  end if

contains

  subroutine expect(cond, msg)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    if (.not. cond) then
      write(error_unit, '(a,a)') 'FAIL: ', msg
      failures = failures + 1
    end if
  end subroutine expect

  subroutine remove_file(path)
    character(len=*), intent(in) :: path
    integer :: u, ios
    open(newunit=u, file=path, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
  end subroutine remove_file

end program check_plot
