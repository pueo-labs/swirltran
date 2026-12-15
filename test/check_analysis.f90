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
       helmholtz_2d_t, pod_result_t, find_query_t, find_result_t, &
       DERIVE_NONE, DERIVE_GRAD, DERIVE_LAPLACIAN, DERIVE_ANOMALY, &
       DERIVE_SPEED, DERIVE_VORTICITY, DERIVE_DIVERGENCE, DERIVE_KE, &
       derive_kind_from_name, derive_kind_label, derive_kind_units, compute_derived_field, &
       compute_field_find, write_find_results, compute_robust_bounds, format_scope_line, &
       compute_field_stats, write_field_stats, write_field_stats_csv_row, &
       compute_field_diff, write_field_diff, write_field_diff_csv_row, &
       write_diff_png, compute_radial_spectrum, write_radial_spectrum, &
       compute_helmholtz_2d, write_helmholtz_2d, &
       compute_snapshot_pod, pod_destroy, write_pod_result, write_pod_mode_png, &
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
  call test_helmholtz_and_pod()
  call test_derive_find_and_scope()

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

  subroutine test_helmholtz_and_pod()
    integer, parameter :: NX = 32, NY = 24, NT = 12
    real(sp) :: u(NX, NY), v(NX, NY), frames(NX, NY, NT)
    real(dp) :: ur(NX, NY), vr(NX, NY), ud(NX, NY), vd(NX, NY)
    real(dp) :: ur_ex(NX, NY), vr_ex(NX, NY), ud_ex(NX, NY), vd_ex(NX, NY)
    real(dp) :: x, y, err_r, err_d, norm_r, norm_d, dot12, n1, n2, c1, c2
    type(helmholtz_2d_t) :: hh
    type(pod_result_t) :: pod
    type(status_t) :: st
    integer :: i, j, t, pw, ph, pfr, u_io, ios
    character(len=*), parameter :: EOF_PNG = 'build_test_eof1.png'

    ! 1. Exact analytical Helmholtz-Hodge:
    !    psi = sin(2*pi*x)*cos(2*pi*y) -> u_rot = dpsi/dy, v_rot = -dpsi/dx
    !    phi = 0.5*cos(4*pi*x)*sin(2*pi*y) -> u_div = dphi/dx, v_div = dphi/dy
    !    plus constant mean flow (1.5, -0.5).
    do j = 1, NY
      y = real(j - 1, dp) / real(NY, dp)
      do i = 1, NX
        x = real(i - 1, dp) / real(NX, dp)
        ur_ex(i, j) = -TWO_PI_DP * sin(TWO_PI_DP * x) * sin(TWO_PI_DP * y)
        vr_ex(i, j) = -TWO_PI_DP * cos(TWO_PI_DP * x) * cos(TWO_PI_DP * y)
        ud_ex(i, j) = -2.0_dp * TWO_PI_DP * 0.5_dp * sin(2.0_dp * TWO_PI_DP * x) * sin(TWO_PI_DP * y)
        vd_ex(i, j) =  TWO_PI_DP * 0.5_dp * cos(2.0_dp * TWO_PI_DP * x) * cos(TWO_PI_DP * y)
        u(i, j) = real(1.5_dp + ur_ex(i, j) + ud_ex(i, j), sp)
        v(i, j) = real(-0.5_dp + vr_ex(i, j) + vd_ex(i, j), sp)
      end do
    end do

    call compute_helmholtz_2d(u, v, NX, NY, -9999.0_sp, hh, st, &
         dx_in=1.0_dp / real(NX, dp), dy_in=1.0_dp / real(NY, dp), &
         u_rot_out=ur, v_rot_out=vr, u_div_out=ud, v_div_out=vd)
    call expect(status_is_ok(st), 'compute_helmholtz_2d succeeds')
    err_r = sqrt(sum((ur - ur_ex)**2 + (vr - vr_ex)**2))
    norm_r = sqrt(sum(ur_ex**2 + vr_ex**2))
    err_d = sqrt(sum((ud - ud_ex)**2 + (vd - vd_ex)**2))
    norm_d = sqrt(sum(ud_ex**2 + vd_ex**2))
    write(output_unit, '(a,es9.2,a,es9.2,a,es9.2,a,f6.3)') &
         '[Helmholtz-Hodge 32x24] rel_rot=', err_r / norm_r, ' rel_div=', err_d / norm_d, &
         ' ortho=', hh%ortho_err, ' rot_frac=', hh%rot_frac
    ! Inputs are real(sp) (~1e-7 rounding), so recovery is exact to real(sp) precision (< 1e-6).
    call expect(err_r / norm_r < 1.0e-6_dp .and. err_d / norm_d < 1.0e-6_dp, &
         'Helmholtz-Hodge recovers exact analytical u_rot and u_div to single-precision accuracy')
    call expect(hh%ortho_err < 1.0e-13_dp .and. abs(hh%ke_mean - 1.25_dp) < 1.0e-6_dp .and. &
         abs(hh%rot_frac + hh%div_frac - 1.0_dp) < 1.0e-12_dp, &
         'Helmholtz-Hodge preserves orthogonality (<1e-13), mean KE, and Parseval energy sum')

    open(newunit=u_io, status='scratch', form='formatted', action='readwrite')
    call write_helmholtz_2d(u_io, 'analytic_hh', hh, .false., .false.)
    call write_helmholtz_2d(u_io, 'analytic_hh', hh, .true., .false.)
    call write_helmholtz_2d(u_io, 'analytic_hh', hh, .false., .true.)
    close(u_io)

    ! 2. Exact rank-2 Snapshot POD / EOF oracle:
    !    Two orthogonal spatial modes with distinct orthogonal time series (amplitude 3.0 and 1.0 -> 9:1 energy).
    do t = 1, NT
      c1 = 3.0_dp * cos(TWO_PI_DP * real(t - 1, dp) / real(NT, dp))
      c2 = 1.0_dp * sin(2.0_dp * TWO_PI_DP * real(t - 1, dp) / real(NT, dp))
      do j = 1, NY
        y = real(j - 1, dp) / real(NY, dp)
        do i = 1, NX
          x = real(i - 1, dp) / real(NX, dp)
          frames(i, j, t) = real(5.0_dp + c1 * cos(TWO_PI_DP * x) + c2 * sin(TWO_PI_DP * y), sp)
        end do
      end do
    end do

    call compute_snapshot_pod(frames, NX, NY, NT, -9999.0_sp, 4, pod, st)
    call expect(status_is_ok(st), 'compute_snapshot_pod succeeds')
    n1 = sum(pod%modes(:, :, 1)**2)
    n2 = sum(pod%modes(:, :, 2)**2)
    dot12 = abs(sum(pod%modes(:, :, 1) * pod%modes(:, :, 2)))
    write(output_unit, '(a,f6.4,a,f6.4,a,f7.5,a,es9.2)') &
         '[Snapshot POD 32x24x12] E1=', pod%energy_frac(1), ' E2=', pod%energy_frac(2), &
         ' cum2=', pod%cum_frac(2), ' |<EOF1,EOF2>|=', dot12
    call expect(abs(pod%energy_frac(1) - 0.9_dp) < 1.0e-5_dp .and. &
         abs(pod%energy_frac(2) - 0.1_dp) < 1.0e-5_dp .and. &
         abs(pod%cum_frac(2) - 1.0_dp) < 1.0e-6_dp, &
         'Snapshot POD recovers exact 90%/10% rank-2 modal variance split')
    call expect(abs(n1 - 1.0_dp) < 1.0e-6_dp .and. abs(n2 - 1.0_dp) < 1.0e-6_dp .and. &
         dot12 < 1.0e-6_dp, 'Snapshot POD spatial EOFs are orthonormal')

    open(newunit=u_io, status='scratch', form='formatted', action='readwrite')
    call write_pod_result(u_io, 'rank2_pod', pod, .false., .false.)
    call write_pod_result(u_io, 'rank2_pod', pod, .true., .false.)
    call write_pod_result(u_io, 'rank2_pod', pod, .false., .true.)
    close(u_io)

    call write_pod_mode_png(EOF_PNG, pod%modes(:, :, 1), NX, NY, st)
    call expect(status_is_ok(st), 'write_pod_mode_png succeeds')
    call verify_png_file(EOF_PNG, pw, ph, pfr, st)
    call expect(status_is_ok(st) .and. pw > 16 .and. ph > 16 .and. pfr == 1, &
         'POD mode PNG passes strict CRC-32 verification')
    open(newunit=u_io, file=EOF_PNG, status='old', iostat=ios)
    if (ios == 0) close(u_io, status='delete')
    call pod_destroy(pod)
  end subroutine test_helmholtz_and_pod

  subroutine test_derive_find_and_scope()
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(find_query_t) :: q
    type(find_result_t) :: res
    type(status_t) :: st
    real(sp) :: out2d(16, 12)
    real(dp) :: vlo, vhi
    integer :: i, j, nv, u_io
    character(len=160) :: sc_line

    ! Exact analytical linear/quadratic vector field:
    !   u(x,y) = 3*x - 2*y   => du/dx = 3, du/dy = -2
    !   v(x,y) = 4*x + 5*y   => dv/dx = 4, dv/dy = 5
    !   vorticity = dv/dx - du/dy = 6.0 exactly everywhere
    !   divergence = du/dx + dv/dy = 8.0 exactly everywhere
    !   phi(x,y) = x^2 + y^2 => laplacian = 4.0 exactly in interior
    call scene_init(sc, 16, 12, 2, 3, st)
    call expect(status_is_ok(st), 'scene_init derive/find grid')
    sc%dx_m = 1.0_sp; sc%dy_m = 1.0_sp; sc%nodata_value = -9999.0_sp
    sc%field_names(1) = 'u_ms'; sc%field_units(1) = 'm/s'
    sc%field_names(2) = 'v_ms'; sc%field_units(2) = 'm/s'
    sc%field_names(3) = 'phi';  sc%field_units(3) = 'K'
    do j = 1, 12
      do i = 1, 16
        sc%data(i, j, 1, 1) = real(3 * i - 2 * j, sp)
        sc%data(i, j, 2, 1) = real(4 * i + 5 * j, sp)
        sc%data(i, j, 3, 1) = real(i * i + j * j, sp)
        sc%data(i, j, 1, 2) = real(3 * i - 2 * j, sp)
        sc%data(i, j, 2, 2) = real(4 * i + 5 * j, sp)
        sc%data(i, j, 3, 2) = real(i * i + j * j + 100, sp)
      end do
    end do

    call expect(derive_kind_from_name('vorticity') == DERIVE_VORTICITY .and. &
                derive_kind_from_name('speed') == DERIVE_SPEED .and. &
                derive_kind_from_name('grad') == DERIVE_GRAD .and. &
                derive_kind_from_name('bogus') == -1 .and. &
                len_trim(derive_kind_label(DERIVE_KE)) > 0 .and. &
                trim(derive_kind_units(DERIVE_VORTICITY, 'm/s')) == '1/s', &
         'derived quantity parser, labels, and units work')

    call compute_derived_field(sc, 1, 1, DERIVE_VORTICITY, 1, 2, out2d, st)
    call expect(status_is_ok(st) .and. maxval(abs(out2d(2:15, 2:11) - 6.0_sp)) < 1.0e-5_sp, &
         'derived vorticity recovers exact analytical curl = 6.0')

    call compute_derived_field(sc, 1, 1, DERIVE_DIVERGENCE, 1, 2, out2d, st)
    call expect(status_is_ok(st) .and. maxval(abs(out2d(2:15, 2:11) - 8.0_sp)) < 1.0e-5_sp, &
         'derived divergence recovers exact analytical div = 8.0')

    call compute_derived_field(sc, 1, 3, DERIVE_LAPLACIAN, 1, 2, out2d, st)
    call expect(status_is_ok(st) .and. maxval(abs(out2d(2:15, 2:11) - 4.0_sp)) < 1.0e-4_sp, &
         'derived Laplacian recovers exact analytical lap(x^2+y^2) = 4.0')

    call compute_derived_field(sc, 1, 3, DERIVE_GRAD, 1, 2, out2d, st)
    call expect(status_is_ok(st) .and. abs(out2d(8, 6) - hypot(16.0_sp, 12.0_sp)) < 1.0e-4_sp, &
         'derived gradient recovers exact |grad(x^2+y^2)| = 20.0 at (8,6)')

    call compute_derived_field(sc, 1, 1, DERIVE_SPEED, 1, 2, out2d, st)
    call expect(status_is_ok(st) .and. abs(out2d(4, 3) - hypot(6.0_sp, 31.0_sp)) < 1.0e-4_sp, &
         'derived speed recovers exact |u|')

    call compute_derived_field(sc, 1, 1, DERIVE_KE, 1, 2, out2d, st)
    call expect(status_is_ok(st) .and. abs(out2d(4, 3) - 0.5_sp * (36.0_sp + 961.0_sp)) < 1.0e-2_sp, &
         'derived KE recovers exact 0.5*|u|^2')

    call compute_derived_field(sc, 1, 3, DERIVE_ANOMALY, 1, 2, out2d, st)
    call expect(status_is_ok(st) .and. abs(sum(real(out2d, dp))) < 1.0e-3_dp, &
         'derived anomaly has zero spatial mean')

    ! Regional georeferenced find query with --gt, --bbox, --all-frames, and --top.
    call scene_prov_init_default(prov)
    prov%loaded = .true.; prov%has_bbox = .true.
    prov%lon_min = -180.0_dp; prov%lon_max = 180.0_dp
    prov%lat_min = -90.0_dp;  prov%lat_max = 90.0_dp
    prov%n_times = 2
    prov%valid_utc(1) = '2026-12-15T00:00:00Z'
    prov%valid_utc(2) = '2026-12-15T01:00:00Z'

    q = find_query_t()
    q%has_gt = .true.; q%gt_val = 400.0_dp
    q%has_bbox = .true.; q%lat_min = 0.0_dp; q%lat_max = 90.0_dp
    q%lon_min = 0.0_dp; q%lon_max = 180.0_dp
    q%all_frames = .true.; q%top_k = 5; q%derive_kind = DERIVE_NONE
    call compute_field_find(sc, prov, 1, 3, 1, 2, q, res, st)
    call expect(status_is_ok(st) .and. res%n_hits == 5 .and. res%hits(1)%frame == 2 .and. &
                res%hits(1)%ix == 16 .and. res%hits(1)%iy == 12 .and. &
                abs(res%hits(1)%val - 500.0_dp) < 1.0e-4_dp, &
         'find locates exact top regional hotspot across multiple frames')

    open(newunit=u_io, status='scratch', form='formatted', action='readwrite')
    call write_find_results(u_io, 'phi', 'K', q, res, .false., .false.)
    call write_find_results(u_io, 'phi', 'K', q, res, .true., .false.)
    call write_find_results(u_io, 'phi', 'K', q, res, .false., .true.)
    close(u_io)

    ! Robust percentile contrast bounds & Scientific Scope line.
    sc%data(1, 1, 3, 1) = 99999.0_sp
    call compute_robust_bounds(sc%data(:, :, 3, 1), 16, 12, sc%nodata_value, 0.02_dp, 0.98_dp, vlo, vhi, nv)
    call expect(nv == 192 .and. vhi < 500.0_dp .and. vlo > 0.0_dp, &
         'compute_robust_bounds clips single extreme outlier cleanly')

    sc_line = format_scope_line(sc%data(:, :, 3, 2), 16, 12, 6, sc%nodata_value)
    call expect(index(sc_line, 'SCOPE y=6 [') > 0 .and. index(sc_line, 'hist[') > 0, &
         'format_scope_line builds ASCII transect sparkline and histogram')

    call scene_destroy(sc)
  end subroutine test_derive_find_and_scope

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_analysis
