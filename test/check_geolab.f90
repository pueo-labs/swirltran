!> Wave 56 oracles: regrid, climate operators, scores, ensemble, doctor,
!> FMA parity, the roofline card, the two-level wind fixture, and one
!> two-level shallow-water hour.
program check_geolab
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_png, only: verify_png_file
  use swirltran_scene, only: scene_pack_t, scene_read, scene_destroy, SWIRLTRAN_VERSION
  use swirltran_geolab, only: geolab_regrid_bilinear, geolab_regrid_conservative, &
       geolab_zonal_mean, geolab_ols_trend, geolab_verify_scores, geolab_ensemble, &
       doctor_report_t, doctor_fill
  use swirltran_bench, only: fma_apply
  use swirltran_plot, only: write_roofline_card_png
  use swirltran_sphere_swe, only: sphere_swe2_t, sphere_swe2_pv_t, &
       sphere_swe2_init, sphere_swe2_destroy, sphere_swe2_init_from_two_levels, &
       sphere_swe2_pv_lorenz, sphere_swe2_step
  implicit none

  real(sp), parameter :: NODATA = -9999.0_sp
  real(dp), parameter :: PI = 3.141592653589793_dp
  integer :: failures, i, j, t, u, ios, vw, vh, vfr
  real(sp) :: src(4, 3), dst(6, 5), wide(4097, 1), tiny(1, 1)
  real(sp) :: zonal_f(8, 4), series(2, 2, 4), members(2, 2, 3)
  real(sp) :: mean(2, 2), spread(2, 2), forecast(4, 3), truth(4, 3)
  real(dp) :: zout(4), slope(2, 2), r2(2, 2), acc, rmse, bias
  real(dp) :: x(8), y(8), y_loop(8), ai(2), gflops(2)
  character(len=12) :: names(2)
  type(doctor_report_t) :: rep
  type(scene_pack_t) :: sc
  type(sphere_swe2_t) :: sim
  type(sphere_swe2_pv_t) :: pv
  type(status_t) :: st
  real(sp) :: u250(8, 6), v250(8, 6), u850(8, 6), v850(8, 6)

  failures = 0
  src = 3.0_sp
  call geolab_regrid_bilinear(src, 4, 3, dst, 6, 5, NODATA, st)
  call expect(status_is_ok(st), 'bilinear regrid of a constant accepts 4x3 to 6x5')
  call expect(maxval(abs(real(dst, dp) - 3.0_dp)) < 1.0e-12_dp, &
       'bilinear regrid leaves a constant unchanged')
  dst = 0.0_sp
  call geolab_regrid_conservative(src, 4, 3, dst, 6, 5, NODATA, st)
  call expect(status_is_ok(st), 'conservative regrid of a constant accepts 4x3 to 6x5')
  call expect(maxval(abs(real(dst, dp) - 3.0_dp)) < 1.0e-12_dp, &
       'conservative regrid leaves a constant unchanged')

  wide = 1.0_sp
  tiny = 0.0_sp
  call geolab_regrid_bilinear(wide, 4097, 1, tiny, 1, 1, NODATA, st)
  call expect(.not. status_is_ok(st), 'bilinear regrid rejects a side above 4096')
  call geolab_regrid_conservative(wide, 4097, 1, tiny, 1, 1, NODATA, st)
  call expect(.not. status_is_ok(st), 'conservative regrid rejects a side above 4096')

  do j = 1, 4
    do i = 1, 8
      zonal_f(i, j) = real(cos(2.0_dp * PI * (real(i, dp) - 0.5_dp) / 8.0_dp), sp)
    end do
  end do
  call geolab_zonal_mean(zonal_f, 8, 4, NODATA, zout, st)
  call expect(status_is_ok(st), 'zonal mean accepts a full wave of cos(lon)')
  call expect(maxval(abs(zout)) < 1.0e-5_dp, 'zonal mean of cos(lon) is near zero')

  forecast = 4.0_sp
  truth = 4.0_sp
  call geolab_verify_scores(forecast, truth, 4, 3, NODATA, acc, rmse, bias, st)
  call expect(status_is_ok(st) .and. abs(acc - 1.0_dp) < 1.0e-12_dp .and. &
       abs(rmse) < 1.0e-12_dp .and. abs(bias) < 1.0e-12_dp, &
       'identical constants score ACC 1, RMSE 0, bias 0')
  do j = 1, 3
    do i = 1, 4
      truth(i, j) = real(i, sp) - 2.5_sp
      forecast(i, j) = -truth(i, j)
    end do
  end do
  call geolab_verify_scores(forecast, truth, 4, 3, NODATA, acc, rmse, bias, st)
  call expect(status_is_ok(st) .and. abs(acc + 1.0_dp) < 1.0e-6_dp .and. rmse > 0.0_dp, &
       'anti-correlated zero-mean fields score ACC -1')

  series(:, :, 1) = 2.0_sp
  series(:, :, 2) = 5.0_sp
  series(:, :, 3) = 8.0_sp
  series(:, :, 4) = 11.0_sp
  call geolab_ols_trend(series, 2, 2, 4, NODATA, slope, r2, st)
  call expect(status_is_ok(st), 'OLS trend accepts y = 2 + 3 t')
  call expect(maxval(abs(slope - 3.0_dp)) < 1.0e-8_dp .and. maxval(abs(r2 - 1.0_dp)) < 1.0e-8_dp, &
       'OLS recovers slope 3 and R^2 1')

  members(:, :, 1) = 1.0_sp
  members(:, :, 2) = 2.0_sp
  members(:, :, 3) = 3.0_sp
  call geolab_ensemble(members, 2, 2, 3, NODATA, mean, spread, st)
  call expect(status_is_ok(st), 'ensemble accepts members 1, 2, 3')
  call expect(maxval(abs(real(mean, dp) - 2.0_dp)) < 1.0e-5_dp, 'ensemble mean is 2')
  call expect(maxval(abs(real(spread, dp) - sqrt(2.0_dp / 3.0_dp))) < 1.0e-5_dp, &
       'ensemble spread is the population RMS')
  members(1, 1, 2) = NODATA
  call geolab_ensemble(members, 2, 2, 3, NODATA, mean, spread, st)
  call expect(abs(real(mean(1, 1), dp) - real(NODATA, dp)) < 1.0e-3_dp .and. &
       abs(real(spread(1, 1), dp) - real(NODATA, dp)) < 1.0e-3_dp, &
       'a missing member stores nodata in the mean and the spread')
  call expect(abs(real(mean(2, 2), dp) - 2.0_dp) < 1.0e-5_dp, &
       'cells with every member finite keep the ensemble mean')

  call doctor_fill(rep)
  call expect(trim(rep%version) == trim(SWIRLTRAN_VERSION), 'doctor version matches the library')
  call expect(rep%sp_bits == 32 .and. rep%dp_bits == 64 .and. rep%arithmetic_ok, &
       'doctor reports 32-bit real, 64-bit real, and finite arithmetic')

  do i = 1, 8
    x(i) = real(i, dp)
  end do
  call fma_apply(1.5_dp, x, -0.25_dp, y, 8)
  do i = 1, 8
    y_loop(i) = 1.5_dp * x(i) - 0.25_dp
  end do
  call expect(maxval(abs(y - y_loop)) == 0.0_dp, 'fma_apply matches a serial a*x+b loop')

  names(1) = 'mac'
  names(2) = 'fma'
  ai = [0.68_dp, 0.125_dp]
  gflops = [1.5_dp, 4.0_dp]
  open(newunit=u, file='build_test_roofline_overlay.jsonl', status='replace', action='write', iostat=ios)
  call expect(ios == 0, 'roofline overlay fixture opens')
  if (ios == 0) then
    write(u, '(a)') '{"name":"halo","ai":1.5,"gflops":12.0}'
    close(u)
  end if
  call write_roofline_card_png('build_test_roofline.png', 12.5_dp, names, ai, gflops, 2, &
       '../evil.jsonl', st)
  call expect(.not. status_is_ok(st), 'roofline card rejects an overlay path with ..')
  call write_roofline_card_png('build_test_roofline.png', 12.5_dp, names, ai, gflops, 2, &
       'build_test_roofline_overlay.jsonl', st, peak_gflops_opt=64.0_dp, peak_f64_opt=32.0_dp)
  call expect(status_is_ok(st), 'roofline card writes with compute roof and local overlay')
  call verify_png_file('build_test_roofline.png', vw, vh, vfr, st)
  call expect(status_is_ok(st) .and. vw == 960 .and. vh == 560, &
       'roofline card is a 960x560 CRC-valid PNG')
  call remove_file('build_test_roofline.png')
  call remove_file('build_test_roofline_overlay.jsonl')

  call scene_read(sc, 'scenarios/global_baroclinic_sample', st)
  call expect(status_is_ok(st), 'baroclinic sample pack reads')
  if (status_is_ok(st)) then
    call expect(sc%nx == 8 .and. sc%ny == 6 .and. sc%nt == 1 .and. sc%nfields == 4, &
         'baroclinic sample is 8x6 with four wind fields')
    call expect(abs(real(sc%data(1, 1, 1, 1), dp) - 20.0_dp) < 1.0e-5_dp, &
         'baroclinic field 1 stores u250 = 20')
    call expect(trim(sc%field_names(1)) == 'u250_ms' .and. trim(sc%field_names(2)) == 'v250_ms' .and. &
         trim(sc%field_names(3)) == 'u850_ms' .and. trim(sc%field_names(4)) == 'v850_ms', &
         'baroclinic field names are u250_ms, v250_ms, u850_ms, v850_ms')
  end if
  call scene_destroy(sc)

  u250 = 20.0_sp
  v250 = 2.0_sp
  u850 = 5.0_sp
  v850 = -1.0_sp
  call sphere_swe2_init(sim, 32, 16, st)
  call expect(status_is_ok(st), 'two-level shallow water allocates 32x16')
  if (status_is_ok(st)) then
    call sphere_swe2_init_from_two_levels(sim, u250, v250, u850, v850, 8, 6)
    call expect(all(ieee_is_finite(sim%h)) .and. minval(sim%h) >= 1000.0_dp .and. &
         maxval(sim%h) <= 9000.0_dp, 'both layer heights stay in 1000..9000')
    call expect(sum(sim%u(:, :, 1)) / real(size(sim%u(:, :, 1)), dp) > &
         sum(sim%u(:, :, 2)) / real(size(sim%u(:, :, 2)), dp), &
         'mean upper-layer wind exceeds the lower layer when u250 is 20 and u850 is 5')
    call sphere_swe2_pv_lorenz(sim, pv)
    call expect(ieee_is_finite(pv%pv_rms1) .and. ieee_is_finite(pv%pv_rms2) .and. &
         pv%pv_rms1 >= 0.0_dp .and. pv%pv_rms2 >= 0.0_dp, 'layer PV RMS values are finite')
    call expect(ieee_is_finite(pv%lorenz_index) .and. pv%lorenz_index >= 0.0_dp .and. &
         pv%lorenz_index <= 1.0_dp, 'Lorenz index is the EKE/(EKE+APE) ratio in [0,1]')
    write(output_unit, '(a,es12.4,a,es12.4,a,f8.5)') &
         '  two-level pv_rms1=', pv%pv_rms1, ' pv_rms2=', pv%pv_rms2, ' lorenz=', pv%lorenz_index
    call sphere_swe2_step(sim, 3600.0_dp)
    call expect(all(ieee_is_finite(sim%h)) .and. all(ieee_is_finite(sim%u)) .and. &
         all(ieee_is_finite(sim%v)), 'two-level state stays finite after one hour')
    call sphere_swe2_destroy(sim)
  end if

  if (failures == 0) then
    write(output_unit, '(a)') 'check_geolab: all passed'
  else
    write(error_unit, '(a,i0)') 'check_geolab: FAILED count=', failures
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
    integer :: uu, ios_rm
    open(newunit=uu, file=path, status='old', iostat=ios_rm)
    if (ios_rm == 0) close(uu, status='delete')
  end subroutine remove_file

end program check_geolab
