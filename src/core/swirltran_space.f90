!> Wave 22 pure-Fortran NOAA SWPC Space Weather & Auroral Oval analyzer.
!>
!> 100% standard Fortran 2018, terminal-free, zero external libraries, zero network.
!> Parses official plain-text NOAA Space Weather Prediction Center (SWPC)
!> Daily Geomagnetic Data files (https://services.swpc.noaa.gov/text/daily-geomagnetic-indices.txt,
!> product DGD.txt), including partial-day rows with packed Fortran (8i2) negative
!> missing entries in the mid/high-latitude columns and -1 / -1.00 missing planetary slots.
!>
!> Computes:
!>   - NOAA G-Scale Geomagnetic Storm classification (G0 Quiet through G5 Extreme)
!>   - Starkov / Feldstein linear equatorward auroral oval geomagnetic latitude:
!>       Lambda_eq(Kp) = max(35.0, 67.0 - 2.3 * Kp) [deg]
!>   - Peak & mean planetary Kp and Ap, active (Kp >= 4) and storm (Kp >= 5)
!>     3-hour interval counts, storm day count, and peak storm dates.
module swirltran_space
  use, intrinsic :: iso_fortran_env, only: iostat_end, iostat_eor
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: dp
  use swirltran_status, only: status_t, status_ok, status_fail, &
       STAT_INVALID_ARG, STAT_IO_ERROR, STAT_FORMAT_ERROR
  use swirltran_scenario, only: is_safe_file_path, example_path
  use swirltran_scene_display, only: scene_sanitize_ascii
  implicit none
  private

  public :: SPACE_MAX_DAYS
  public :: space_stats_t
  public :: noaa_g_scale, noaa_g_label, aurora_equatorward_lat
  public :: space_analyze_file, space_write_report

  integer, parameter :: SPACE_MAX_DAYS = 100000
  integer, parameter :: SPACE_MAX_LINES = 1000000
  integer, parameter :: SPACE_MAX_TOKS = 40

  type :: space_stats_t
    integer :: n_days = 0
    integer :: n_ap = 0
    integer :: n_kp = 0
    integer :: n_active_3h = 0
    integer :: n_storm_3h = 0
    integer :: n_storm_days = 0
    integer :: noaa_g_max = 0
    integer :: peak_ap = 0
    real(dp) :: mean_ap = 0.0_dp
    real(dp) :: peak_kp = 0.0_dp
    real(dp) :: mean_kp = 0.0_dp
    real(dp) :: min_aurora_lat_deg = 67.0_dp
    character(len=16) :: earliest_date = ''
    character(len=16) :: latest_date = ''
    character(len=16) :: peak_kp_date = ''
    character(len=16) :: peak_ap_date = ''
  end type space_stats_t

contains

  !> Official NOAA Space Weather G-Scale geomagnetic storm level (0..5) from Kp.
  pure function noaa_g_scale(kp) result(g)
    real(dp), intent(in) :: kp
    integer :: g

    if (.not. ieee_is_finite(kp)) then
      g = 0
    else if (kp < 5.0_dp) then
      g = 0
    else if (kp < 6.0_dp) then
      g = 1
    else if (kp < 7.0_dp) then
      g = 2
    else if (kp < 8.0_dp) then
      g = 3
    else if (kp < 9.0_dp) then
      g = 4
    else
      g = 5
    end if
  end function noaa_g_scale

  !> Human-readable NOAA G-Scale storm classification label.
  pure function noaa_g_label(g_level) result(lbl)
    integer, intent(in) :: g_level
    character(len=20) :: lbl

    select case (g_level)
    case (1);       lbl = 'G1 Minor'
    case (2);       lbl = 'G2 Moderate'
    case (3);       lbl = 'G3 Strong'
    case (4);       lbl = 'G4 Severe'
    case (5);       lbl = 'G5 Extreme'
    case default;   lbl = 'G0 Quiet/Unsettled'
    end select
  end function noaa_g_label

  !> Equatorward auroral oval geomagnetic latitude [deg] from planetary Kp
  !> (Feldstein-Starkov linear relation: 67.0 - 2.3 * Kp for Kp in [0, 9]).
  pure function aurora_equatorward_lat(kp) result(lat_deg)
    real(dp), intent(in) :: kp
    real(dp) :: lat_deg, k_clamp

    if (.not. ieee_is_finite(kp)) then
      lat_deg = 67.0_dp
      return
    end if
    k_clamp = max(0.0_dp, min(9.0_dp, kp))
    lat_deg = 67.0_dp - 2.3_dp * k_clamp
  end function aurora_equatorward_lat

  pure subroutine strip_cr_space(line)
    character(len=*), intent(inout) :: line
    integer :: i
    do i = 1, len(line)
      if (iachar(line(i:i)) == 13) line(i:i) = ' '
    end do
  end subroutine strip_cr_space

  pure subroutine parse_strict_uint(tok, max_digits, val, ok)
    character(len=*), intent(in) :: tok
    integer, intent(in) :: max_digits
    integer, intent(out) :: val
    logical, intent(out) :: ok
    integer :: n, i, d, acc

    val = 0; ok = .false.
    n = len_trim(tok)
    if (n < 1 .or. n > max_digits) return
    acc = 0
    do i = 1, n
      d = iachar(tok(i:i)) - iachar('0')
      if (d < 0 .or. d > 9) return
      acc = acc * 10 + d
    end do
    val = acc
    ok = .true.
  end subroutine parse_strict_uint

  pure subroutine parse_strict_int(tok, val, ok)
    character(len=*), intent(in) :: tok
    integer, intent(out) :: val
    logical, intent(out) :: ok
    integer :: n, i, i0, sgn, d, acc

    val = 0; ok = .false.
    n = len_trim(tok)
    if (n < 1 .or. n > 6) return
    sgn = 1; i0 = 1
    if (tok(1:1) == '-') then
      sgn = -1; i0 = 2
    else if (tok(1:1) == '+') then
      i0 = 2
    end if
    if (i0 > n) return
    acc = 0
    do i = i0, n
      d = iachar(tok(i:i)) - iachar('0')
      if (d < 0 .or. d > 9) return
      acc = acc * 10 + d
    end do
    val = sgn * acc
    ok = .true.
  end subroutine parse_strict_int

  subroutine parse_strict_real(tok, val, ok)
    character(len=*), intent(in) :: tok
    real(dp), intent(out) :: val
    logical, intent(out) :: ok
    integer :: n, i, ios, ndot
    character(len=1) :: ch
    logical :: has_digit

    val = 0.0_dp; ok = .false.
    n = len_trim(tok)
    if (n < 1 .or. n > 16) return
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
  end subroutine parse_strict_real

  pure function space_days_in_month(yr, mo) result(n_days)
    integer, intent(in) :: yr, mo
    integer :: n_days
    logical :: is_leap
    select case (mo)
    case (1, 3, 5, 7, 8, 10, 12); n_days = 31
    case (4, 6, 9, 11);           n_days = 30
    case (2)
      is_leap = (mod(yr, 4) == 0 .and. (mod(yr, 100) /= 0 .or. mod(yr, 400) == 0))
      n_days = merge(29, 28, is_leap)
    case default;                 n_days = 0
    end select
  end function space_days_in_month

  !> Verify middle mid/high-latitude DGD columns contain only safe numeric/packed chars.
  pure function is_safe_dgd_mid_tok(tok) result(ok)
    character(len=*), intent(in) :: tok
    logical :: ok
    integer :: n, i
    character(len=1) :: ch

    ok = .false.
    n = len_trim(tok)
    if (n < 1 .or. n > 24) return
    do i = 1, n
      ch = tok(i:i)
      if ((ch < '0' .or. ch > '9') .and. ch /= '-' .and. ch /= '+' .and. ch /= '.') return
    end do
    ok = .true.
  end function is_safe_dgd_mid_tok

  pure subroutine split_ws_space(line, max_t, toks, nt, overflow)
    character(len=*), intent(in) :: line
    integer, intent(in) :: max_t
    character(len=*), intent(out) :: toks(max_t)
    integer, intent(out) :: nt
    logical, intent(out) :: overflow
    integer :: n, p, p0

    toks = ''
    nt = 0
    overflow = .false.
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
      else
        overflow = .true.
        return
      end if
    end do
  end subroutine split_ws_space

  !> Analyze an official NOAA SWPC Daily Geomagnetic Data (DGD.txt) file.
  subroutine space_analyze_file(path, ss, st, examples)
    character(len=*), intent(in), optional :: examples
    character(len=*), intent(in) :: path
    character(len=:), allocatable :: resolved
    type(space_stats_t), intent(out) :: ss
    type(status_t), intent(out) :: st

    integer :: u, ios, nt, yr, mo, dy, ap_val, k, first_char, n_lines
    character(len=513) :: line
    character(len=24) :: toks(SPACE_MAX_TOKS)
    character(len=16) :: date_str
    real(dp) :: kp_val, sum_kp, sum_ap
    logical :: overflow, ok_y, ok_m, ok_d, ok_ap, ok_kp, day_storm

    st = status_ok()
    ss%n_days = 0; ss%n_ap = 0; ss%n_kp = 0
    ss%n_active_3h = 0; ss%n_storm_3h = 0; ss%n_storm_days = 0
    ss%noaa_g_max = 0; ss%peak_ap = 0
    ss%mean_ap = 0.0_dp; ss%peak_kp = 0.0_dp; ss%mean_kp = 0.0_dp
    ss%min_aurora_lat_deg = 67.0_dp
    ss%earliest_date = ''; ss%latest_date = ''
    ss%peak_kp_date = ''; ss%peak_ap_date = ''

    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'space_analyze_file: unsafe or empty path')
      return
    end if

    resolved = example_path(path, examples)
    open(newunit=u, file=resolved, status='old', action='read', form='formatted', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'space_analyze_file: cannot open SWPC geomagnetic file')
      return
    end if

    sum_kp = 0.0_dp
    sum_ap = 0.0_dp
    n_lines = 0
    do
      line = ''
      read(u, '(a)', advance='no', iostat=ios) line
      if (ios == iostat_end .and. len_trim(line) == 0) exit
      if (ios == 0) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: line exceeds 512 chars'); return
      end if
      if (ios /= iostat_eor .and. ios /= iostat_end) then
        close(u); st = status_fail(STAT_IO_ERROR, 'space_analyze_file: read error'); return
      end if
      n_lines = n_lines + 1
      if (n_lines > SPACE_MAX_LINES) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: file exceeds max line limit'); return
      end if
      call strip_cr_space(line)
      if (len_trim(line) == 0) then
        if (ios == iostat_end) exit
        cycle
      end if
      first_char = verify(line, ' ' // achar(9))
      if (first_char == 0) then
        if (ios == iostat_end) exit
        cycle
      end if
      if (line(first_char:first_char) == '#' .or. line(first_char:first_char) == ':') then
        if (ios == iostat_end) exit
        cycle
      end if

      call split_ws_space(line, SPACE_MAX_TOKS, toks, nt, overflow)
      if (overflow .or. nt < 14) then
        close(u)
        st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: malformed SWPC DGD row')
        return
      end if
      do k = 4, nt - 9
        if (.not. is_safe_dgd_mid_tok(toks(k))) then
          close(u)
          st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: invalid mid/high-lat column token')
          return
        end if
      end do
      if (ss%n_days >= SPACE_MAX_DAYS) then
        close(u)
        st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: exceeds SPACE_MAX_DAYS')
        return
      end if

      call parse_strict_uint(toks(1), 4, yr, ok_y)
      call parse_strict_uint(toks(2), 2, mo, ok_m)
      call parse_strict_uint(toks(3), 2, dy, ok_d)
      if (.not. (ok_y .and. ok_m .and. ok_d)) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: invalid date token'); return
      end if
      if (yr < 1932 .or. yr > 2200 .or. mo < 1 .or. mo > 12 .or. &
          dy < 1 .or. dy > space_days_in_month(yr, mo)) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: out-of-range date'); return
      end if
      write(date_str, '(i4.4,a,i2.2,a,i2.2)') yr, '-', mo, '-', dy

      ! Planetary columns are always the trailing 9 whitespace-separated tokens:
      !   toks(nt-8) = Planetary Ap, toks(nt-7 .. nt) = 8 three-hourly planetary Kp values.
      ! Reading from the right cleanly tolerates NOAA's packed (8i2) partial-day '-1' strings
      ! in the Fredericksburg and College columns (e.g. '0-1-1-1-1-1-1-1').
      call parse_strict_int(toks(nt - 8), ap_val, ok_ap)
      if (.not. ok_ap .or. ap_val < -1 .or. ap_val > 400) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: invalid planetary Ap'); return
      end if

      ss%n_days = ss%n_days + 1
      if (ss%n_days == 1) then
        ss%earliest_date = date_str
        ss%latest_date = date_str
      else
        if (date_str < ss%earliest_date) ss%earliest_date = date_str
        if (date_str > ss%latest_date) ss%latest_date = date_str
      end if

      if (ap_val >= 0) then
        ss%n_ap = ss%n_ap + 1
        sum_ap = sum_ap + real(ap_val, dp)
        if (ss%n_ap == 1 .or. ap_val > ss%peak_ap) then
          ss%peak_ap = ap_val
          ss%peak_ap_date = date_str
        end if
      end if

      day_storm = .false.
      do k = nt - 7, nt
        call parse_strict_real(toks(k), kp_val, ok_kp)
        if (.not. ok_kp) then
          close(u); st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: invalid planetary Kp'); return
        end if
        if (kp_val < -0.5_dp) then
          if (abs(kp_val + 1.0_dp) > 1.0e-6_dp) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: out-of-range negative Kp'); return
          end if
          cycle
        end if
        if (kp_val < 0.0_dp .or. kp_val > 9.01_dp) then
          close(u); st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: Kp outside [0, 9]'); return
        end if
        kp_val = min(9.0_dp, kp_val)
        ss%n_kp = ss%n_kp + 1
        sum_kp = sum_kp + kp_val
        if (kp_val >= 4.0_dp) ss%n_active_3h = ss%n_active_3h + 1
        if (kp_val >= 5.0_dp) then
          ss%n_storm_3h = ss%n_storm_3h + 1
          day_storm = .true.
        end if
        if (ss%n_kp == 1 .or. kp_val > ss%peak_kp) then
          ss%peak_kp = kp_val
          ss%peak_kp_date = date_str
        end if
      end do
      if (day_storm) ss%n_storm_days = ss%n_storm_days + 1
      if (ios == iostat_end) exit
    end do
    close(u)

    if (ss%n_days == 0 .or. ss%n_kp == 0) then
      st = status_fail(STAT_FORMAT_ERROR, 'space_analyze_file: no valid geomagnetic observations found')
      return
    end if
    if (ss%n_ap > 0) ss%mean_ap = sum_ap / real(ss%n_ap, dp)
    ss%mean_kp = sum_kp / real(ss%n_kp, dp)
    ss%noaa_g_max = noaa_g_scale(ss%peak_kp)
    ss%min_aurora_lat_deg = aurora_equatorward_lat(ss%peak_kp)
  end subroutine space_analyze_file

  !> Print an 80-column NOAA SWPC geomagnetic storm & auroral oval report.
  subroutine space_write_report(unit_no, path, ss)
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: path
    type(space_stats_t), intent(in) :: ss
    character(len=20) :: glbl

    glbl = noaa_g_label(ss%noaa_g_max)
    write(unit_no, '(a)') '=============================================================================='
    write(unit_no, '(a,a)') '  SWIRLTRAN NOAA SWPC SPACE WEATHER REPORT: ', trim(scene_sanitize_ascii(path))
    write(unit_no, '(a)') '=============================================================================='
    write(unit_no, '(a,i0,a,a,a,a)') '  days:         ', ss%n_days, &
         '  window=', trim(scene_sanitize_ascii(ss%earliest_date)), ' .. ', &
         trim(scene_sanitize_ascii(ss%latest_date))
    write(unit_no, '(a,f4.2,a,a,a,f4.2,a,i0,a)') &
         '  planetary_Kp: peak=', ss%peak_kp, ' (', trim(scene_sanitize_ascii(ss%peak_kp_date)), &
         ')  mean=', ss%mean_kp, '  (n_3h=', ss%n_kp, ')'
    write(unit_no, '(a,i0,a,a,a,f5.1,a,i0,a)') &
         '  planetary_Ap: peak=', ss%peak_ap, ' (', trim(scene_sanitize_ascii(ss%peak_ap_date)), &
         ')  mean=', ss%mean_ap, '  (n_days=', ss%n_ap, ')'
    write(unit_no, '(a,a,a,i0,a,i0,a,i0,a)') &
         '  storm_scale:  ', trim(glbl), '  active_3h(Kp>=4)=', ss%n_active_3h, &
         '  storm_3h(Kp>=5)=', ss%n_storm_3h, '  storm_days=', ss%n_storm_days, ''
    write(unit_no, '(a,f5.1,a)') &
         '  aurora_oval:  equatorward_boundary=', ss%min_aurora_lat_deg, &
         ' deg geomag lat  [67.0 - 2.3*Kp]'
    write(unit_no, '(a)') '=============================================================================='
  end subroutine space_write_report

end module swirltran_space
