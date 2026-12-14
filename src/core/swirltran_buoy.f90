!> Wave 20 pure-Fortran NOAA NDBC Ocean Buoy telemetry & deep-water wave-power analyzer.
!>
!> 100% standard Fortran 2018, terminal-free, zero external libraries, zero network.
!> Parses official plain-text NOAA NDBC Standard Meteorological Data files
!> (https://www.ndbc.noaa.gov/data/realtime2/<STATION>.txt), handling 'MM' missing
!> tokens per column, and computes:
!>   - Deep-water irregular wave energy flux: P = (rho_w * g^2 / (64*pi)) * Hs^2 * Te [kW/m]
!>     with JONSWAP energy period Te = 0.90 * Tp (dominant wave period DPD)
!>   - Deep-water linear dispersion wavelength L0 = g * Tp^2 / (2*pi) and steepness Hs / L0
!>   - Peak/mean Hs, Tp, wind/gust (m/s & kt), minimum sea-level pressure, sea-surface temp,
!>     and Beaufort force classification.
module swirltran_buoy
  use, intrinsic :: iso_fortran_env, only: iostat_end, iostat_eor
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: dp
  use swirltran_status, only: status_t, status_ok, status_fail, &
       STAT_INVALID_ARG, STAT_IO_ERROR, STAT_FORMAT_ERROR
  use swirltran_scenario, only: is_safe_file_path, example_path
  use swirltran_scene_display, only: scene_sanitize_ascii
  implicit none
  private

  public :: BUOY_MAX_OBS
  public :: buoy_stats_t
  public :: wave_power_kwm, deep_wavelength_m, beaufort_scale
  public :: buoy_analyze_file, buoy_write_report

  integer, parameter :: BUOY_MAX_OBS = 100000
  integer, parameter :: BUOY_MAX_LINES = 1000000
  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  real(dp), parameter :: RHO_SEA = 1025.0_dp
  real(dp), parameter :: G_ACCEL = 9.80665_dp
  real(dp), parameter :: MS_TO_KT = 1.9438444924406048_dp

  type :: buoy_stats_t
    integer :: n_obs = 0
    integer :: n_wvht = 0
    integer :: n_power = 0
    integer :: n_wind = 0
    integer :: n_pres = 0
    integer :: n_wtmp = 0
    character(len=24) :: latest_utc = ''
    character(len=24) :: earliest_utc = ''
    real(dp) :: max_hs_m = 0.0_dp
    real(dp) :: mean_hs_m = 0.0_dp
    real(dp) :: max_dpd_s = 0.0_dp
    real(dp) :: max_steepness = 0.0_dp
    real(dp) :: max_power_kwm = 0.0_dp
    real(dp) :: mean_power_kwm = 0.0_dp
    real(dp) :: max_wspd_ms = 0.0_dp
    real(dp) :: max_gst_ms = 0.0_dp
    real(dp) :: min_pres_hpa = 0.0_dp
    real(dp) :: mean_wtmp_c = 0.0_dp
    integer :: beaufort_max = 0
  end type buoy_stats_t

contains

  !> Deep-water irregular wave energy flux (kW per meter of wave crest):
  !>   P = (rho_w * g^2 / (64 * pi)) * Hs^2 * Te, with Te = 0.90 * Tp.
  pure function wave_power_kwm(hs_m, tp_s) result(p_kwm)
    real(dp), intent(in) :: hs_m, tp_s
    real(dp) :: p_kwm, te_s, coeff

    if (.not. ieee_is_finite(hs_m) .or. .not. ieee_is_finite(tp_s)) then
      p_kwm = 0.0_dp
      return
    end if
    if (hs_m <= 0.0_dp .or. tp_s <= 0.0_dp) then
      p_kwm = 0.0_dp
      return
    end if
    te_s = 0.90_dp * tp_s
    coeff = (RHO_SEA * G_ACCEL * G_ACCEL) / (64.0_dp * PI_DP * 1000.0_dp)
    p_kwm = coeff * hs_m * hs_m * te_s
  end function wave_power_kwm

  !> Deep-water linear gravity-wave wavelength L0 = g * T^2 / (2 * pi) [m].
  pure function deep_wavelength_m(tp_s) result(l0_m)
    real(dp), intent(in) :: tp_s
    real(dp) :: l0_m
    if (.not. ieee_is_finite(tp_s)) then
      l0_m = 0.0_dp
    else if (tp_s <= 0.0_dp) then
      l0_m = 0.0_dp
    else
      l0_m = G_ACCEL * tp_s * tp_s / (2.0_dp * PI_DP)
    end if
  end function deep_wavelength_m

  !> WMO Beaufort wind force number (0..12) from 10-m sustained wind speed [m/s].
  pure function beaufort_scale(wspd_ms) result(bf)
    real(dp), intent(in) :: wspd_ms
    integer :: bf
    if (.not. ieee_is_finite(wspd_ms)) then
      bf = 0
    else if (wspd_ms < 0.3_dp) then
      bf = 0
    else if (wspd_ms < 1.6_dp) then
      bf = 1
    else if (wspd_ms < 3.4_dp) then
      bf = 2
    else if (wspd_ms < 5.5_dp) then
      bf = 3
    else if (wspd_ms < 8.0_dp) then
      bf = 4
    else if (wspd_ms < 10.8_dp) then
      bf = 5
    else if (wspd_ms < 13.9_dp) then
      bf = 6
    else if (wspd_ms < 17.2_dp) then
      bf = 7
    else if (wspd_ms < 20.8_dp) then
      bf = 8
    else if (wspd_ms < 24.5_dp) then
      bf = 9
    else if (wspd_ms < 28.5_dp) then
      bf = 10
    else if (wspd_ms < 32.7_dp) then
      bf = 11
    else
      bf = 12
    end if
  end function beaufort_scale

  pure subroutine strip_cr_buoy(line)
    character(len=*), intent(inout) :: line
    integer :: i
    do i = 1, len(line)
      if (iachar(line(i:i)) == 13) line(i:i) = ' '
    end do
  end subroutine strip_cr_buoy

  pure subroutine parse_strict_pos_int(tok, val, ok)
    character(len=*), intent(in) :: tok
    integer, intent(out) :: val
    logical, intent(out) :: ok
    integer :: n, i, d, acc

    val = 0; ok = .false.
    n = len_trim(tok)
    if (n < 1 .or. n > 4) return
    acc = 0
    do i = 1, n
      d = iachar(tok(i:i)) - iachar('0')
      if (d < 0 .or. d > 9) return
      acc = acc * 10 + d
    end do
    val = acc
    ok = .true.
  end subroutine parse_strict_pos_int

  pure function buoy_days_in_month(yr, mo) result(dim)
    integer, intent(in) :: yr, mo
    integer :: dim
    logical :: is_leap
    select case (mo)
    case (1, 3, 5, 7, 8, 10, 12); dim = 31
    case (4, 6, 9, 11);           dim = 30
    case (2)
      is_leap = (mod(yr, 4) == 0 .and. (mod(yr, 100) /= 0 .or. mod(yr, 400) == 0))
      dim = merge(29, 28, is_leap)
    case default;                 dim = 0
    end select
  end function buoy_days_in_month

  !> Split whitespace-separated tokens safely without list-directed I/O.
  pure subroutine split_ws_tokens(line, max_t, toks, nt)
    character(len=*), intent(in) :: line
    integer, intent(in) :: max_t
    character(len=*), intent(out) :: toks(max_t)
    integer, intent(out) :: nt
    integer :: n, p, p0

    toks = ''
    nt = 0
    n = len_trim(line)
    p = 1
    do while (p <= n)
      do while (p <= n)
        if (line(p:p) /= ' ' .and. iachar(line(p:p)) /= 9) exit
        p = p + 1
      end do
      if (p > n) exit
      p0 = p
      do while (p <= n)
        if (line(p:p) == ' ' .or. iachar(line(p:p)) == 9) exit
        p = p + 1
      end do
      if (nt < max_t) then
        nt = nt + 1
        toks(nt) = line(p0:p - 1)
      end if
    end do
  end subroutine split_ws_tokens

  !> Strict numeric token parser for NDBC columns:
  !> returns is_missing=.true. for 'MM', ok=.true. for valid finite float,
  !> ok=.false. for malformed tokens (including '/', '*', or non-numeric garbage).
  subroutine parse_ndbc_val(tok, val, is_missing, ok)
    character(len=*), intent(in) :: tok
    real(dp), intent(out) :: val
    logical, intent(out) :: is_missing, ok
    integer :: n, i, ios, ndot
    character(len=1) :: ch
    logical :: has_digit

    val = 0.0_dp; is_missing = .false.; ok = .false.
    n = len_trim(tok)
    if (n == 0) return
    if (tok(1:n) == 'MM' .or. tok(1:n) == 'mm') then
      is_missing = .true.; ok = .true.; return
    end if
    if (n > 20) return
    has_digit = .false.; ndot = 0
    do i = 1, n
      ch = tok(i:i)
      if (ch >= '0' .and. ch <= '9') then
        has_digit = .true.
      else if (ch == '.') then
        ndot = ndot + 1
        if (ndot > 1) return
      else if ((ch == '+' .or. ch == '-') .and. i == 1) then
        continue
      else
        return
      end if
    end do
    if (.not. has_digit) return
    read(tok(1:n), *, iostat=ios) val
    if (ios /= 0) then
      val = 0.0_dp; return
    end if
    if (.not. ieee_is_finite(val)) then
      val = 0.0_dp; return
    end if
    ok = .true.
  end subroutine parse_ndbc_val

  !> Analyze an official NOAA NDBC Standard Meteorological Data file.
  subroutine buoy_analyze_file(path, bs, st, examples)
    character(len=*), intent(in), optional :: examples
    character(len=*), intent(in) :: path
    character(len=:), allocatable :: resolved
    type(buoy_stats_t), intent(out) :: bs
    type(status_t), intent(out) :: st

    integer :: u, ios, nt, yr, mo, dy, hr, mn, n_lines
    character(len=513) :: line
    character(len=24) :: toks(24)
    real(dp) :: wspd, gst, hs, dpd, pres, wtmp, p_kwm, l0, steep
    real(dp) :: sum_hs, sum_pow, sum_wtmp
    logical :: miss, ok, miss_hs, miss_dpd, ok_y, ok_m, ok_d, ok_h, ok_mn
    character(len=24) :: utc_str

    st = status_ok()
    bs%n_obs = 0; bs%n_wvht = 0; bs%n_power = 0
    bs%n_wind = 0; bs%n_pres = 0; bs%n_wtmp = 0
    bs%latest_utc = ''; bs%earliest_utc = ''
    bs%max_hs_m = 0.0_dp; bs%mean_hs_m = 0.0_dp; bs%max_dpd_s = 0.0_dp
    bs%max_steepness = 0.0_dp; bs%max_power_kwm = 0.0_dp; bs%mean_power_kwm = 0.0_dp
    bs%max_wspd_ms = 0.0_dp; bs%max_gst_ms = 0.0_dp; bs%min_pres_hpa = 0.0_dp
    bs%mean_wtmp_c = 0.0_dp; bs%beaufort_max = 0

    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'buoy_analyze_file: unsafe or empty path')
      return
    end if

    resolved = example_path(path, examples)
    open(newunit=u, file=resolved, status='old', action='read', form='formatted', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'buoy_analyze_file: cannot open NDBC buoy file')
      return
    end if

    sum_hs = 0.0_dp; sum_pow = 0.0_dp; sum_wtmp = 0.0_dp
    n_lines = 0
    do
      line = ''
      read(u, '(a)', advance='no', iostat=ios) line
      if (ios == iostat_end .and. len_trim(line) == 0) exit
      if (ios == 0) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: line exceeds 512 chars'); return
      end if
      if (ios /= iostat_eor .and. ios /= iostat_end) then
        close(u); st = status_fail(STAT_IO_ERROR, 'buoy_analyze_file: read error'); return
      end if
      n_lines = n_lines + 1
      if (n_lines > BUOY_MAX_LINES) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: exceeds max line limit'); return
      end if
      call strip_cr_buoy(line)
      if (len_trim(line) == 0) then
        if (ios == iostat_end) exit
        cycle
      end if
      line = adjustl(line)
      if (line(1:1) == '#') then
        if (ios == iostat_end) exit
        cycle
      end if

      call split_ws_tokens(line, 24, toks, nt)
      if (nt < 15) then
        close(u)
        st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: NDBC row has fewer than 15 columns')
        return
      end if
      if (bs%n_obs >= BUOY_MAX_OBS) then
        close(u)
        st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: exceeds BUOY_MAX_OBS')
        return
      end if

      ! Validate YYYY MM DD hh mm columns strictly as calendar integers (no overflow or ESC injection).
      call parse_strict_pos_int(toks(1), yr, ok_y)
      call parse_strict_pos_int(toks(2), mo, ok_m)
      call parse_strict_pos_int(toks(3), dy, ok_d)
      call parse_strict_pos_int(toks(4), hr, ok_h)
      call parse_strict_pos_int(toks(5), mn, ok_mn)
      if (.not. (ok_y .and. ok_m .and. ok_d .and. ok_h .and. ok_mn)) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: invalid timestamp token'); return
      end if
      if (yr < 1900 .or. yr > 2200 .or. mo < 1 .or. mo > 12 .or. &
          dy < 1 .or. dy > buoy_days_in_month(yr, mo) .or. hr > 23 .or. mn > 59) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: out-of-range timestamp'); return
      end if
      write(utc_str, '(i4.4,a,i2.2,a,i2.2,a,i2.2,a,i2.2,a)') &
           yr, '-', mo, '-', dy, 'T', hr, ':', mn, 'Z'
      bs%n_obs = bs%n_obs + 1
      if (bs%n_obs == 1) then
        bs%earliest_utc = utc_str
        bs%latest_utc = utc_str
      else
        if (utc_str < bs%earliest_utc) bs%earliest_utc = utc_str
        if (utc_str > bs%latest_utc) bs%latest_utc = utc_str
      end if

      ! Col 7: WSPD (m/s), Col 8: GST (m/s)
      call parse_ndbc_val(toks(7), wspd, miss, ok)
      if (.not. ok) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: invalid WSPD token'); return
      end if
      if (.not. miss .and. wspd >= 0.0_dp .and. wspd < 120.0_dp) then
        bs%n_wind = bs%n_wind + 1
        if (wspd > bs%max_wspd_ms) bs%max_wspd_ms = wspd
      end if
      call parse_ndbc_val(toks(8), gst, miss, ok)
      if (.not. ok) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: invalid GST token'); return
      end if
      if (.not. miss .and. gst >= 0.0_dp .and. gst < 140.0_dp) then
        if (gst > bs%max_gst_ms) bs%max_gst_ms = gst
      end if

      ! Col 9: WVHT (m), Col 10: DPD (s)
      call parse_ndbc_val(toks(9), hs, miss_hs, ok)
      if (.not. ok) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: invalid WVHT token'); return
      end if
      call parse_ndbc_val(toks(10), dpd, miss_dpd, ok)
      if (.not. ok) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: invalid DPD token'); return
      end if
      if (.not. miss_hs .and. hs >= 0.0_dp .and. hs < 40.0_dp) then
        bs%n_wvht = bs%n_wvht + 1
        sum_hs = sum_hs + hs
        if (hs > bs%max_hs_m) bs%max_hs_m = hs
        if (.not. miss_dpd .and. dpd > 0.5_dp .and. dpd < 40.0_dp) then
          if (dpd > bs%max_dpd_s) bs%max_dpd_s = dpd
          p_kwm = wave_power_kwm(hs, dpd)
          bs%n_power = bs%n_power + 1
          sum_pow = sum_pow + p_kwm
          if (p_kwm > bs%max_power_kwm) bs%max_power_kwm = p_kwm
          l0 = deep_wavelength_m(dpd)
          if (l0 > 0.0_dp) then
            steep = hs / l0
            if (steep > bs%max_steepness) bs%max_steepness = steep
          end if
        end if
      end if

      ! Col 13: PRES (hPa), Col 15: WTMP (degC)
      call parse_ndbc_val(toks(13), pres, miss, ok)
      if (.not. ok) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: invalid PRES token'); return
      end if
      if (.not. miss .and. pres > 850.0_dp .and. pres < 1080.0_dp) then
        bs%n_pres = bs%n_pres + 1
        if (bs%n_pres == 1 .or. pres < bs%min_pres_hpa) bs%min_pres_hpa = pres
      end if

      call parse_ndbc_val(toks(15), wtmp, miss, ok)
      if (.not. ok) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: invalid WTMP token'); return
      end if
      if (.not. miss .and. wtmp > -5.0_dp .and. wtmp < 45.0_dp) then
        bs%n_wtmp = bs%n_wtmp + 1
        sum_wtmp = sum_wtmp + wtmp
      end if
      if (ios == iostat_end) exit
    end do
    close(u)

    if (bs%n_obs == 0) then
      st = status_fail(STAT_FORMAT_ERROR, 'buoy_analyze_file: no observation rows found')
      return
    end if
    if (bs%n_wvht > 0) bs%mean_hs_m = sum_hs / real(bs%n_wvht, dp)
    if (bs%n_power > 0) bs%mean_power_kwm = sum_pow / real(bs%n_power, dp)
    if (bs%n_wtmp > 0) bs%mean_wtmp_c = sum_wtmp / real(bs%n_wtmp, dp)
    bs%beaufort_max = beaufort_scale(bs%max_wspd_ms)
  end subroutine buoy_analyze_file

  !> Print an 80-column oceanographic wave-power & meteorology report.
  subroutine buoy_write_report(unit_no, path, bs)
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: path
    type(buoy_stats_t), intent(in) :: bs

    write(unit_no, '(a)') '=============================================================================='
    write(unit_no, '(a,a)') '  SWIRLTRAN NOAA NDBC OCEAN BUOY REPORT: ', trim(scene_sanitize_ascii(path))
    write(unit_no, '(a)') '=============================================================================='
    write(unit_no, '(a,i0,a,a,a,a)') '  observations: ', bs%n_obs, &
         '  window=', trim(scene_sanitize_ascii(bs%earliest_utc)), ' .. ', &
         trim(scene_sanitize_ascii(bs%latest_utc))
    write(unit_no, '(a,f5.2,a,f5.2,a,f5.1,a,f6.4,a,i0,a)') &
         '  sea_state:    max_Hs=', bs%max_hs_m, ' m  mean_Hs=', bs%mean_hs_m, &
         ' m  max_Tp=', bs%max_dpd_s, ' s  max_Hs/L0=', bs%max_steepness, &
         ' (n=', bs%n_wvht, ')'
    write(unit_no, '(a,f10.2,a,f10.2,a,i0,a)') &
         '  wave_power:   peak=', bs%max_power_kwm, ' kW/m  mean=', bs%mean_power_kwm, &
         ' kW/m  [P = (rho*g^2/64pi)*Hs^2*(0.9*Tp), n=', bs%n_power, ']'
    write(unit_no, '(a,f5.1,a,f5.1,a,f5.1,a,i0)') &
         '  wind:         peak=', bs%max_wspd_ms, ' m/s (', bs%max_wspd_ms * MS_TO_KT, &
         ' kt)  gust=', bs%max_gst_ms, ' m/s  Beaufort=', bs%beaufort_max
    if (bs%n_pres > 0 .and. bs%n_wtmp > 0) then
      write(unit_no, '(a,f7.1,a,f5.1,a)') &
           '  ocean_atmo:   min_PRES=', bs%min_pres_hpa, ' hPa  mean_SST=', bs%mean_wtmp_c, ' C'
    else if (bs%n_pres > 0) then
      write(unit_no, '(a,f7.1,a)') '  ocean_atmo:   min_PRES=', bs%min_pres_hpa, ' hPa'
    else if (bs%n_wtmp > 0) then
      write(unit_no, '(a,f5.1,a)') '  ocean_atmo:   mean_SST=', bs%mean_wtmp_c, ' C'
    end if
    write(unit_no, '(a)') '=============================================================================='
  end subroutine buoy_write_report

end module swirltran_buoy
