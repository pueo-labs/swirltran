!> Wave 20 verification suite for pure-Fortran NOAA NDBC Ocean Buoy telemetry
!> parser and deep-water wave-power physics oracle.
program check_buoy
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_buoy, only: buoy_stats_t, wave_power_kwm, deep_wavelength_m, &
       beaufort_scale, buoy_analyze_file
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures

  failures = 0
  call test_wave_power_oracle()
  call test_noaa_ndbc_46041_sample()
  call test_buoy_malformed_rejection()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_buoy: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_buoy: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_wave_power_oracle()
    real(dp) :: p_calc, p_ref, l0_calc, l0_ref

    ! Exact deep-water wave energy flux for Hs = 2.0 m, Tp = 10.0 s (Te = 9.0 s):
    p_calc = wave_power_kwm(2.0_dp, 10.0_dp)
    p_ref = (1025.0_dp * 9.80665_dp**2 / (64.0_dp * PI_DP * 1000.0_dp)) * 4.0_dp * 9.0_dp
    l0_calc = deep_wavelength_m(10.0_dp)
    l0_ref = 9.80665_dp * 100.0_dp / (2.0_dp * PI_DP)

    call expect(abs(p_calc - p_ref) < 1.0e-12_dp, &
         'deep-water wave power flux matches exact (rho*g^2/64pi)*Hs^2*(0.9*Tp)')
    call expect(abs(l0_calc - l0_ref) < 1.0e-12_dp, &
         'deep-water linear dispersion wavelength matches g*T^2/(2*pi)')
    call expect(beaufort_scale(10.0_dp) == 5 .and. beaufort_scale(33.0_dp) == 12, &
         'WMO Beaufort scale classifies Force 5 and Force 12 accurately')
  end subroutine test_wave_power_oracle

  subroutine test_noaa_ndbc_46041_sample()
    type(buoy_stats_t) :: bs
    type(status_t) :: st

    call buoy_analyze_file('scenarios/ndbc_46041_sample.txt', bs, st)
    call expect(status_is_ok(st), 'buoy_analyze_file parses verbatim NOAA NDBC 46041 telemetry')
    if (.not. status_is_ok(st)) return

    write(output_unit, '(a,i0,a,f5.2,a,f5.1,a,f6.2,a)') &
         '[NDBC 46041] n_obs=', bs%n_obs, '  max_Hs=', bs%max_hs_m, &
         ' m  max_Tp=', bs%max_dpd_s, ' s  peak_power=', bs%max_power_kwm, ' kW/m'

    call expect(bs%n_obs == 48, 'NDBC 46041 sample contains 48 real observations')
    call expect(bs%n_wvht > 10 .and. bs%max_hs_m >= 3.5_dp, &
         'NDBC 46041 parses valid Hs across intermittent MM missing slots')
    call expect(bs%n_power > 5 .and. bs%max_power_kwm > 30.0_dp, &
         'NDBC 46041 computes positive Pacific winter swell wave power (> 30 kW/m)')
    call expect(bs%n_pres > 10 .and. bs%min_pres_hpa > 950.0_dp .and. bs%min_pres_hpa < 1050.0_dp, &
         'NDBC 46041 parses realistic barometric pressure')
  end subroutine test_noaa_ndbc_46041_sample

  subroutine test_buoy_malformed_rejection()
    character(len=*), parameter :: BAD_FILE = 'build_test_bad_buoy.txt'
    type(buoy_stats_t) :: bs
    type(status_t) :: st
    integer :: u, ios

    open(newunit=u, file=BAD_FILE, status='replace', action='write', iostat=ios)
    if (ios == 0) then
      write(u, '(a)') '#YY MM DD hh mm WDIR WSPD GST WVHT DPD APD MWD PRES ATMP WTMP DEWP VIS PTDY TIDE'
      write(u, '(a)') '2026 12 08 00 00 200 10/2 12.0 3.5 14 7.5 282 1024.0 12.0 12.5 MM MM MM MM'
      close(u)
    end if
    call buoy_analyze_file(BAD_FILE, bs, st)
    call expect(.not. status_is_ok(st), 'buoy_analyze_file rejects slash exploit token in WSPD')

    ! Reject oversized/escape-injected timestamp columns (prevents internal-write overflow & ESC injection).
    open(newunit=u, file=BAD_FILE, status='replace', action='write', iostat=ios)
    if (ios == 0) then
      write(u, '(a)') '2026 ' // achar(27) // '[31m 08 00 00 200 10.0 12.0 3.5 14 7.5 282 1024.0 12.0 12.5'
      close(u)
    end if
    call buoy_analyze_file(BAD_FILE, bs, st)
    call expect(.not. status_is_ok(st), 'buoy_analyze_file rejects ESC-injected month token')

    ! Parse CRLF lines and chronological annual ordering accurately.
    open(newunit=u, file=BAD_FILE, status='replace', action='write', iostat=ios)
    if (ios == 0) then
      write(u, '(a)') '#YY MM DD hh mm WDIR WSPD GST WVHT DPD APD MWD PRES ATMP WTMP' // achar(13)
      write(u, '(a)') '2026 01 01 00 00 200 10.0 12.0 2.0 10.0 7.0 280 1012.0 10.0 11.5' // achar(13)
      write(u, '(a)') '2026 01 02 00 00 210 11.0 13.0 2.5 11.0 7.5 285 1010.0 10.5 12.0' // achar(13)
      close(u)
    end if
    call buoy_analyze_file(BAD_FILE, bs, st)
    call expect(status_is_ok(st) .and. trim(bs%earliest_utc) == '2026-01-01T00:00Z' .and. &
                trim(bs%latest_utc) == '2026-01-02T00:00Z', &
         'buoy_analyze_file handles CRLF and chronological earliest/latest timestamps')

    open(newunit=u, file=BAD_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
  end subroutine test_buoy_malformed_rejection

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_buoy
