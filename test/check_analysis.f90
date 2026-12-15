!> Wave 31 verification suite for field statistics, field-to-field diffing,
!> 3-panel diff PNG export, 1D slices, and 2D radial power spectra (swirltran_analysis).
program check_analysis
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_png, only: verify_png_file
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy
  use swirltran_scene_display, only: scene_prov_t, scene_prov_init_default
  use swirltran_analysis, only: CMP_COMPARABLE, CMP_INDEX_SPACE_ONLY, &
       CMP_INCOMPATIBLE, CMP_INDEX_SPACE_OVERRIDE, &
       field_stats_t, field_diff_t, data_input_meta_t, data_compare_eval_t, &
       compute_field_stats, write_field_stats, write_field_stats_csv_row, &
       compute_field_diff, write_field_diff, write_field_diff_csv_row, &
       write_diff_png, compute_radial_spectrum, write_radial_spectrum, &
       write_slice_1d, write_probe_table, write_hovmoller, write_hovmoller_png, &
       is_iso_utc_timestamp, build_input_meta, evaluate_compare_contract, &
       write_stats_contract_json, write_diff_contract_json
  implicit none

  real(dp), parameter :: TWO_PI_DP = 6.2831853071795864769252867665590_dp
  integer :: failures

  failures = 0
  call test_stats_and_json()
  call test_diff_and_png()
  call test_radial_spectrum_and_slice()
  call test_data_lab_contract()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_analysis: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_analysis: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_stats_and_json()
    character(len=*), parameter :: TMP_OUT = 'build_test_analysis_stats.txt'
    real(sp) :: f(10, 10)
    type(field_stats_t) :: s
    integer :: i, j, u, ios

    do j = 1, 10
      do i = 1, 10
        f(i, j) = real((j - 1) * 10 + i, sp)
      end do
    end do
    f(10, 10) = -9999.0_sp  ! 1 nodata -> remaining 1..99, mean=50, median=50

    call compute_field_stats(f, 10, 10, -9999.0_sp, s)
    call expect(s%n_valid == 99 .and. s%n_nodata == 1, 'stats counts valid and nodata cells exactly')
    call expect(abs(s%vmin - 1.0_dp) < 1.0e-6_dp .and. abs(s%vmax - 99.0_dp) < 1.0e-6_dp, &
         'stats min and max exact')
    call expect(abs(s%mean - 50.0_dp) < 1.0e-6_dp .and. abs(s%p50 - 50.0_dp) < 1.0e-6_dp, &
         'stats mean and median exact on 1..99')
    call expect(sum(s%hist) == 99, '10-bin histogram totals n_valid')

    open(newunit=u, file=TMP_OUT, status='replace', action='write', iostat=ios)
    call write_field_stats(u, 'test_field', s, .false.)
    call write_field_stats(u, 'test_field', s, .true.)
    close(u, status='delete')
  end subroutine test_stats_and_json

  subroutine test_diff_and_png()
    character(len=*), parameter :: PNG_FILE = 'build_test_diff_3panel.png'
    character(len=*), parameter :: TMP_OUT  = 'build_test_diff_out.txt'
    real(sp) :: a(20, 12), b(20, 12)
    type(field_diff_t) :: d0, d1
    type(status_t) :: st
    integer :: i, j, vw, vh, vf, u, ios

    do j = 1, 12
      do i = 1, 20
        a(i, j) = sin(real(i, sp) * 0.3_sp) * cos(real(j, sp) * 0.4_sp)
      end do
    end do
    b = a
    call compute_field_diff(a, b, 20, 12, -9999.0_sp, d0)
    call expect(d0%bit_exact .and. d0%rel_l2 == 0.0_dp .and. abs(d0%corr_r - 1.0_dp) < 1.0e-12_dp, &
         'identical fields yield bit_exact=.true., rel_l2=0, corr_r=1')

    b = a - 0.5_sp
    b(7, 5) = a(7, 5) - 3.25_sp
    b(1, 1) = -9999.0_sp
    call compute_field_diff(a, b, 20, 12, -9999.0_sp, d1)
    call expect((.not. d1%bit_exact) .and. d1%mask_mismatch == 1, 'mask mismatch counted')
    call expect(d1%max_ix == 7 .and. d1%max_iy == 5 .and. abs(d1%linf - 3.25_dp) < 1.0e-5_dp, &
         'exact Linf location (7,5) and amplitude 3.25 detected')

    open(newunit=u, file=TMP_OUT, status='replace', action='write', iostat=ios)
    call write_field_diff(u, 'A', 'B', d1, .false.)
    call write_field_diff(u, 'A', 'B', d1, .true.)
    close(u, status='delete')

    call write_diff_png(PNG_FILE, a, b, 20, 12, -9999.0_sp, st)
    call expect(status_is_ok(st), 'write_diff_png succeeds')
    if (status_is_ok(st)) then
      call verify_png_file(PNG_FILE, vw, vh, vf, st)
      call expect(status_is_ok(st) .and. vf == 1 .and. vw > 60 .and. vh > 20, &
           '3-panel diff PNG passes CRC-32 verifier')
    end if
    open(newunit=u, file=PNG_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
  end subroutine test_diff_and_png

  subroutine test_radial_spectrum_and_slice()
    character(len=*), parameter :: TMP_OUT = 'build_test_spec_out.txt'
    real(sp) :: f(32, 32)
    real(dp), allocatable :: e_k(:)
    real(dp) :: slope
    type(status_t) :: st
    integer :: i, j, nb, u, ios

    do j = 1, 32
      do i = 1, 32
        f(i, j) = real(cos(TWO_PI_DP * 4.0_dp * real(i - 1, dp) / 32.0_dp), sp)
      end do
    end do
    call compute_radial_spectrum(f, 32, 32, -9999.0_sp, e_k, nb, slope, st)
    call expect(status_is_ok(st) .and. nb == 16, 'compute_radial_spectrum returns 16 bins for 32x32')
    if (status_is_ok(st)) then
      call expect(e_k(4) > 0.999_dp * sum(e_k), 'pure k=4 wave concentrates >99.9% energy at shell k=4')
      open(newunit=u, file=TMP_OUT, status='replace', action='write', iostat=ios)
      call write_radial_spectrum(u, 'cos4', e_k, nb, slope, .false., .false.)
      call write_radial_spectrum(u, 'cos4', e_k, nb, slope, .true.,  .false.)
      call write_radial_spectrum(u, 'cos4', e_k, nb, slope, .false., .true.)
      call write_slice_1d(u, 'y=1', f(:, 1), 32, .false., .false.)
      call write_slice_1d(u, 'y=1', f(:, 1), 32, .true.,  .false.)
      call write_slice_1d(u, 'y=1', f(:, 1), 32, .false., .true.)
      close(u, status='delete')
      deallocate(e_k)
    end if

    ! Wave 42 Data Lab v2 checks: Hann-windowed spectrum, CSV stats/diff rows,
    ! timestamped/NODATA-safe slices, multi-field probe table, and Hovmoller PNG.
    block
      character(len=*), parameter :: HOV_PNG = 'build_test_hovmoller.png'
      real(sp) :: pmat(2, 4), hov(8, 4), s_nd(4)
      character(len=16) :: fnames(2)
      character(len=24) :: times(4)
      type(field_stats_t) :: st1
      type(field_diff_t) :: df1
      integer :: pw, ph, pfr
      real(dp), allocatable :: eh(:)
      real(dp) :: sl_h

      call compute_radial_spectrum(f, 32, 32, -9999.0_sp, eh, nb, sl_h, st, use_hann=.true.)
      call expect(status_is_ok(st) .and. nb == 16 .and. eh(4) > 0.5_dp * sum(eh), &
           'Hann-windowed radial spectrum peaks cleanly at shell k=4')
      if (allocated(eh)) deallocate(eh)

      call compute_field_stats(f, 32, 32, -9999.0_sp, st1)
      call compute_field_diff(f, f, 32, 32, -9999.0_sp, df1)
      fnames = ['u_ms            ', 'v_ms            ']
      times  = ['2026-12-15T00:00:00Z    ', '2026-12-15T01:00:00Z    ', &
                '2026-12-15T02:00:00Z    ', '2026-12-15T03:00:00Z    ']
      pmat = reshape([1.0_sp, -2.0_sp, -9999.0_sp, 3.0_sp, 2.5_sp, 0.5_sp, 4.0_sp, -1.0_sp], [2, 4])
      s_nd = [1.0_sp, -9999.0_sp, 2.5_sp, 4.0_sp]
      do j = 1, 4
        do i = 1, 8
          hov(i, j) = real(i + 2 * j, sp)
        end do
      end do
      hov(4, 2) = -9999.0_sp

      open(newunit=u, file=TMP_OUT, status='replace', action='write', iostat=ios)
      call write_field_stats_csv_row(u, 1, times(1), st1, .true.)
      call write_field_diff_csv_row(u, 1, df1, .true.)
      call write_slice_1d(u, 'probe', s_nd, 4, .true.,  .false., nodata=-9999.0_sp, times=times)
      call write_slice_1d(u, 'probe', s_nd, 4, .false., .true.,  nodata=-9999.0_sp, times=times)
      call write_probe_table(u, 'p', pmat, 4, 2, fnames, -9999.0_sp, times, .true.,  .false.)
      call write_probe_table(u, 'p', pmat, 4, 2, fnames, -9999.0_sp, times, .false., .true.)
      call write_hovmoller(u, 'y=4', hov, 8, 4, -9999.0_sp, times, .true.,  .false.)
      call write_hovmoller(u, 'y=4', hov, 8, 4, -9999.0_sp, times, .false., .true.)
      close(u, status='delete')

      call write_hovmoller_png(HOV_PNG, hov, 8, 4, -9999.0_sp, st)
      call expect(status_is_ok(st), 'write_hovmoller_png writes PNG ok')
      call verify_png_file(HOV_PNG, pw, ph, pfr, st)
      call expect(status_is_ok(st) .and. pw > 16 .and. ph > 16 .and. pfr == 1, &
           'Hovmoller PNG passes strict CRC-32 verification')
      open(newunit=u, file=HOV_PNG, status='old', iostat=ios)
      if (ios == 0) close(u, status='delete')
    end block
  end subroutine test_radial_spectrum_and_slice

  subroutine test_data_lab_contract()
    type(scene_pack_t) :: sca, scb
    type(scene_prov_t) :: pa, pb
    type(data_input_meta_t) :: ma, mb
    type(data_compare_eval_t) :: ev
    type(field_stats_t) :: fs
    type(field_diff_t) :: df
    type(status_t) :: st
    character(len=2048) :: line
    integer :: u, ios

    call expect(is_iso_utc_timestamp('2026-12-14T12:00:00Z'), 'ISO UTC timestamp accepted')
    call expect(.not. is_iso_utc_timestamp('FRAME-0001'), 'synthetic frame tag rejected as UTC')
    call expect(.not. is_iso_utc_timestamp('LOCAL-ASC'), 'LOCAL-ASC rejected as UTC')
    call expect(.not. is_iso_utc_timestamp(''), 'empty string rejected as UTC')

    call scene_init(sca, 8, 6, 1, 1, st)
    call expect(status_is_ok(st), 'contract test scene A init')
    call scene_init(scb, 8, 6, 1, 1, st)
    call expect(status_is_ok(st), 'contract test scene B init')
    sca%scene_kind = 'model'; sca%field_names(1) = 'wind_speed'; sca%field_units(1) = 'm/s'
    sca%crs_desc = 'EPSG:4326'; sca%data(:, :, 1, 1) = 10.0_sp
    scb%scene_kind = 'observed'; scb%field_names(1) = 'wind_speed'; scb%field_units(1) = 'm/s'
    scb%crs_desc = 'EPSG:4326'; scb%data(:, :, 1, 1) = 10.1_sp

    call scene_prov_init_default(pa); call scene_prov_init_default(pb)
    pa%loaded = .true.; pa%has_bbox = .true.; pa%lon_min = -130.0_dp; pa%lon_max = -122.0_dp
    pa%lat_min = 44.0_dp; pa%lat_max = 50.0_dp; pa%n_times = 1; pa%valid_utc(1) = '2026-12-14T12:00:00Z'
    pb = pa

    ! 1. Matched control -> comparable
    call build_input_meta('a', 'swrlpk01', '', 1, 1, 1, sca, pa, ma)
    call build_input_meta('b', 'swrlpk01', '', 1, 1, 1, scb, pb, mb)
    call evaluate_compare_contract(ma, mb, .false., ev)
    call expect(ev%status == CMP_COMPARABLE .and. trim(ev%comparability) == 'comparable' .and. &
         ev%n_mismatches == 0 .and. ev%n_unknown == 0, 'matched metadata evaluates comparable')
    call expect(trim(ma%prov_kind) == 'modeled' .and. trim(mb%prov_kind) == 'observed', &
         'SWRLPK01 provenance kinds mapped honestly')

    ! 2. Mismatched units -> refused (incompatible)
    scb%field_units(1) = 'km/h'
    call build_input_meta('b', 'swrlpk01', '', 1, 1, 1, scb, pb, mb)
    call evaluate_compare_contract(ma, mb, .false., ev)
    call expect(ev%status == CMP_INCOMPATIBLE .and. ev%units_mismatch, 'mismatched units refused')
    call evaluate_compare_contract(ma, mb, .true., ev)
    call expect(ev%status == CMP_INDEX_SPACE_OVERRIDE .and. ev%units_mismatch, &
         'index-space override allows diff while recording units mismatch')
    scb%field_units(1) = 'm/s'

    ! 3. Mismatched valid_utc -> refused (incompatible)
    pb%valid_utc(1) = '2026-12-14T18:00:00Z'
    call build_input_meta('b', 'swrlpk01', '', 1, 1, 1, scb, pb, mb)
    call evaluate_compare_contract(ma, mb, .false., ev)
    call expect(ev%status == CMP_INCOMPATIBLE .and. ev%time_mismatch, 'mismatched valid_utc refused')
    pb%valid_utc(1) = '2026-12-14T12:00:00Z'

    ! 4. Mismatched bbox -> refused (incompatible)
    pb%lon_min = -125.0_dp
    call build_input_meta('b', 'swrlpk01', '', 1, 1, 1, scb, pb, mb)
    call evaluate_compare_contract(ma, mb, .false., ev)
    call expect(ev%status == CMP_INCOMPATIBLE .and. ev%bbox_mismatch, 'mismatched bbox refused')
    pb%lon_min = -130.0_dp

    ! 5. Unknown metadata (CSV / standalone NetCDF) -> index_space_only, NOT incompatible, unknown provenance
    pb%has_bbox = .false.; pb%valid_utc(1) = 'LOCAL-CSV-IMPORT'
    call build_input_meta('unknown.csv', 'csv', '', 1, 1, 1, scb, pb, mb)
    call expect((.not. mb%has_units) .and. (.not. mb%has_valid_utc) .and. trim(mb%prov_kind) == 'unknown', &
         'CSV input does not infer units, UTC time, or provenance')
    call evaluate_compare_contract(ma, mb, .false., ev)
    call expect(ev%status == CMP_INDEX_SPACE_ONLY .and. trim(ev%caveat) == 'index-space comparison only' .and. &
         ev%units_unknown .and. ev%coords_unknown .and. ev%time_unknown .and. ev%prov_unknown, &
         'unknown metadata yields index_space_only distinct from disagreement')

    ! 6. Receipt JSON writers produce valid single-line JSON with separate compute_ok and artifact.produced
    call compute_field_stats(sca%data(:, :, 1, 1), 8, 6, sca%nodata_value, fs)
    call compute_field_diff(sca%data(:, :, 1, 1), scb%data(:, :, 1, 1), 8, 6, sca%nodata_value, df)
    open(newunit=u, status='scratch', form='formatted', action='readwrite')
    call write_stats_contract_json(u, ma, fs, 'json')
    call write_diff_contract_json(u, ma, mb, ev, df, 'json', .true., .true., 0.05_dp, &
         .true., .false., 'artifact_write_failed', .true., 'out.png', .false., 'exists', 'use --force')
    rewind(u)
    read(u, '(a)', iostat=ios) line
    call expect(ios == 0 .and. index(line, '"schema":"swirltran.data.v1"') > 0 .and. &
         index(line, '"command":"stats"') > 0, 'stats contract JSON header valid')
    read(u, '(a)', iostat=ios) line
    call expect(ios == 0 .and. index(line, '"compute_ok":true') > 0 .and. &
         index(line, '"produced":false') > 0 .and. index(line, '"scientific_pass":false') > 0, &
         'diff contract JSON separates compute_ok from artifact.produced')
    close(u)

    call scene_destroy(sca); call scene_destroy(scb)
  end subroutine test_data_lab_contract

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_analysis
