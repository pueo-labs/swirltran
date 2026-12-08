!> Wave 22 verification tests for NOAA SWPC Space Weather & Auroral Oval analyzer.
!>
!> Verifies:
!>   1. Exact NOAA G-Scale storm classification thresholds (G0..G5) and labels.
!>   2. Starkov / Feldstein equatorward auroral oval latitude formula (Kp = 0, 5, 9).
!>   3. Real verbatim NOAA SWPC DGD.txt (scenarios/swpc_geomag_sample.txt, 30 days
!>      including real packed partial-day '-1' line 2026-12-08 and G1 storm 2026-11-19).
!>   4. Synthetic G5 extreme geomagnetic storm (Kp = 9.00, Ap = 250 -> aurora 46.3 deg)
!>      with CRLF line endings.
!>   5. Security rejection of malformed/ESC-injected/out-of-range dates and Kp tokens.
program check_space
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_space, only: space_stats_t, noaa_g_scale, noaa_g_label, &
       aurora_equatorward_lat, space_analyze_file, space_write_report
  implicit none

  integer :: failures, u
  type(space_stats_t) :: ss
  type(status_t) :: st
  character(len=128) :: tmp_g5, tmp_bad, tmp_rep
  character(len=1) :: cr

  failures = 0
  cr = achar(13)

  ! 1. Exact NOAA G-Scale thresholds and labels.
  call expect(noaa_g_scale(0.0_dp) == 0 .and. noaa_g_scale(4.67_dp) == 0, &
       'Kp < 5.0 classifies as G0 Quiet/Unsettled')
  call expect(noaa_g_scale(5.00_dp) == 1 .and. noaa_g_scale(5.67_dp) == 1, &
       '5.0 <= Kp < 6.0 classifies as G1 Minor')
  call expect(noaa_g_scale(6.00_dp) == 2 .and. noaa_g_scale(7.00_dp) == 3, &
       'Kp 6 -> G2 Moderate, Kp 7 -> G3 Strong')
  call expect(noaa_g_scale(8.67_dp) == 4 .and. noaa_g_scale(9.00_dp) == 5, &
       'Kp 8.67 -> G4 Severe, Kp 9.00 -> G5 Extreme')
  call expect(index(noaa_g_label(1), 'G1 Minor') > 0 .and. &
       index(noaa_g_label(5), 'G5 Extreme') > 0, 'NOAA G-scale labels match')

  ! 2. Starkov / Feldstein auroral oval equatorward boundary.
  call expect(abs(aurora_equatorward_lat(0.0_dp) - 67.0_dp) < 1.0e-12_dp, &
       'Quiet Kp=0 aurora boundary at 67.0 deg')
  call expect(abs(aurora_equatorward_lat(5.0_dp) - 55.5_dp) < 1.0e-12_dp, &
       'G1 Kp=5 aurora boundary at 55.5 deg')
  call expect(abs(aurora_equatorward_lat(9.0_dp) - 46.3_dp) < 1.0e-12_dp, &
       'G5 Kp=9 aurora boundary at 46.3 deg (mid-latitude aurora)')

  ! 3. Real verbatim NOAA SWPC DGD.txt sample (30 days, incl. partial day 2026-12-08).
  call space_analyze_file('scenarios/swpc_geomag_sample.txt', ss, st)
  call expect(status_is_ok(st), 'real NOAA SWPC DGD.txt parses cleanly')
  call expect(ss%n_days == 30, 'parsed all 30 days including packed partial-day row')
  call expect(ss%n_ap == 30 .and. ss%n_kp == 233, &
       'parsed 30 planetary Ap and 233 valid 3-hour Kp slots (ignoring 7 -1.00 slots)')
  call expect(trim(ss%earliest_date) == '2026-11-09' .and. &
       trim(ss%latest_date) == '2026-12-08', 'date window spans 2026-11-09 .. 2026-12-08')
  call expect(abs(ss%peak_kp - 5.00_dp) < 1.0e-9_dp .and. &
       trim(ss%peak_kp_date) == '2026-11-19', 'detected real 2026-11-19 G1 Kp=5.00 storm')
  call expect(ss%peak_ap == 22 .and. trim(ss%peak_ap_date) == '2026-11-28', &
       'detected peak planetary Ap=22 on 2026-11-28')
  call expect(ss%noaa_g_max == 1 .and. ss%n_active_3h == 3 .and. &
       ss%n_storm_3h == 1 .and. ss%n_storm_days == 1, &
       'active/storm interval and storm-day counts exact')
  call expect(abs(ss%min_aurora_lat_deg - 55.5_dp) < 1.0e-9_dp, &
       'sample G1 storm auroral equatorward boundary = 55.5 deg')

  ! Verify report writes cleanly.
  tmp_rep = 'swirltran_check_space_report.tmp'
  open(newunit=u, file=trim(tmp_rep), status='replace', action='write')
  call space_write_report(u, 'scenarios/swpc_geomag_sample.txt', ss)
  close(u)
  open(newunit=u, file=trim(tmp_rep), status='old')
  close(u, status='delete')

  ! 4. Synthetic G5 extreme geomagnetic storm with CRLF endings.
  tmp_g5 = 'swirltran_check_space_g5.tmp'
  open(newunit=u, file=trim(tmp_g5), status='replace', action='write')
  write(u, '(a)') ':Product: Daily Geomagnetic Data          DGD.txt' // cr
  write(u, '(a)') '# Synthetic G5 storm (2024-05-11 Gannon-class)' // cr
  write(u, '(a)') '2024 05 11  150 6 7 8 9 9 8 7 6  220 7 8 9 9 9 9 8 7  250  ' // &
       '8.00 8.67 9.00 9.00 8.67 8.00 7.33 6.67' // cr
  close(u)
  call space_analyze_file(trim(tmp_g5), ss, st)
  call expect(status_is_ok(st) .and. ss%noaa_g_max == 5 .and. ss%peak_ap == 250 .and. &
       abs(ss%min_aurora_lat_deg - 46.3_dp) < 1.0e-9_dp .and. ss%n_storm_3h == 8, &
       'synthetic CRLF G5 extreme storm parses to Kp=9.00, Ap=250, aurora=46.3 deg')
  open(newunit=u, file=trim(tmp_g5), status='old')
  close(u, status='delete')

  ! 5. Malformed / hostile input rejection (invalid calendar date & list-directed slash).
  tmp_bad = 'swirltran_check_space_bad.tmp'
  open(newunit=u, file=trim(tmp_bad), status='replace', action='write')
  write(u, '(a)') '2026 02 30   4  1 1 1 1 1 1 1 1   4  1 1 1 1 1 1 1 1   4  ' // &
       '1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00'
  close(u)
  call space_analyze_file(trim(tmp_bad), ss, st)
  call expect(.not. status_is_ok(st), 'invalid calendar date 2026-02-30 rejected')

  open(newunit=u, file=trim(tmp_bad), status='replace', action='write')
  write(u, '(a)') '2026 11 19   4  1 1 1 1 1 1 1 1   4  1 1 1 1 1 1 1 1   4  ' // &
       '1.00 / 1.00 1.00 1.00 1.00 1.00 1.00'
  close(u)
  call space_analyze_file(trim(tmp_bad), ss, st)
  call expect(.not. status_is_ok(st), 'list-directed slash injection in Kp rejected')

  open(newunit=u, file=trim(tmp_bad), status='replace', action='write')
  write(u, '(a)') '2026 11 19   4  ' // achar(27) // '[31m 1 1 1 1 1 1 1   4  1 1 1 1 1 1 1 1   4  ' // &
       '1.00 1.00 1.00 1.00 1.00 1.00 1.00 1.00'
  close(u)
  call space_analyze_file(trim(tmp_bad), ss, st)
  call expect(.not. status_is_ok(st), 'ESC control injection in middle DGD column rejected')

  open(newunit=u, file=trim(tmp_bad), status='replace', action='write')
  write(u, '(a)') '2026 11 19   4  1 1 1 1 1 1 1 1   4  1 1 1 1 1 1 1 1   4  ' // &
       '9.50 1.00 1.00 1.00 1.00 1.00 1.00 1.00'
  close(u)
  call space_analyze_file(trim(tmp_bad), ss, st)
  call expect(.not. status_is_ok(st), 'out-of-range Kp > 9.0 rejected')

  open(newunit=u, file=trim(tmp_bad), status='replace', action='write')
  write(u, '(a)') repeat('#', 600)
  close(u)
  call space_analyze_file(trim(tmp_bad), ss, st)
  call expect(.not. status_is_ok(st), 'overlong > 512 char line rejected cleanly')

  open(newunit=u, file=trim(tmp_bad), status='old')
  close(u, status='delete')

  if (failures == 0) then
    write(output_unit, '(a)') 'check_space: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_space: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_space
