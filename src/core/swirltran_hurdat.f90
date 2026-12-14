!> Wave 20 pure-Fortran NOAA NHC HURDAT2 tropical cyclone archive engine &
!> Holland (1980) analytical gradient-wind vortex reconstructor.
!>
!> 100% standard Fortran 2018, terminal-free, zero external libraries, zero network.
!>   - hurdat_read_file: strict character-validated parser for official NOAA NHC
!>     HURDAT2 Atlantic and NE/NC Pacific plain-ASCII CSV archives (20 or 21 cols).
!>   - hurdat_analyze_storm: computes Bell et al. (2000) Accumulated Cyclone Energy
!>     (ACE, 10^-4 kt^2), Saffir-Simpson wind scale, Kaplan-DeMaria (2003) 24-hour
!>     Rapid Intensification (dV/24h >= 30 kt), Haversine great-circle track km,
!>     and peak translational speed.
!>   - holland_profile: exact Holland (1980) gradient-wind V_g(r) and pressure p(r)
!>     with B calibrated from (V_max, delta_p) and Coriolis term f*r/2.
!>   - hurdat_export_scene_pack: synthesizes a moving 2D Holland vortex (wind_kt +
!>     mslp_hpa) directly into a versioned SWRLPK01 scene pack + provenance.nml.
module swirltran_hurdat
  use, intrinsic :: iso_fortran_env, only: iostat_end, iostat_eor
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG, STAT_IO_ERROR, STAT_FORMAT_ERROR
  use swirltran_scenario, only: is_safe_file_path, example_path
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, &
       scene_write, is_safe_scene_dir
  use swirltran_scene_display, only: PROV_MAX_FRAMES, scene_prov_t, &
       scene_prov_init_default, scene_write_provenance, scene_sanitize_ascii
  use swirltran_sha256, only: sha256_file
  implicit none
  private

  public :: HURDAT_MAX_STORMS, HURDAT_MAX_POINTS
  public :: hurdat_point_t, hurdat_storm_t, hurdat_archive_t, hurdat_stats_t
  public :: hurdat_read_file, hurdat_destroy, hurdat_find_storm
  public :: hurdat_analyze_storm, hurdat_saffir_simpson, haversine_km
  public :: holland_b_param, holland_profile, hurdat_synthesize_frame
  public :: hurdat_overlay_track
  public :: hurdat_export_scene_pack, hurdat_write_catalog, hurdat_write_report

  integer, parameter :: HURDAT_MAX_STORMS = 4096
  integer, parameter :: HURDAT_MAX_POINTS = 512
  integer, parameter :: HURDAT_MAX_LINES  = 2000000
  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  real(dp), parameter :: DEG2RAD = PI_DP / 180.0_dp
  real(dp), parameter :: EARTH_RADIUS_KM = 6371.0088_dp
  real(dp), parameter :: OMEGA_EARTH = 7.2921150e-5_dp
  real(dp), parameter :: KT_TO_MS = 0.5144444444444445_dp
  real(dp), parameter :: NM_TO_KM = 1.852_dp
  real(dp), parameter :: RHO_AIR = 1.15_dp
  real(dp), parameter :: P_AMBIENT_HPA = 1013.25_dp

  type :: hurdat_point_t
    integer :: yyyymmdd = 0
    integer :: hhmm = 0
    integer(i64) :: epoch_min = 0_i64
    character(len=2) :: rec_id = ''
    character(len=2) :: status = ''
    real(dp) :: lat = 0.0_dp
    real(dp) :: lon = 0.0_dp
    integer :: vmax_kt = -999
    integer :: pmin_hpa = -999
    integer :: r34_nm(4) = -999
    integer :: r50_nm(4) = -999
    integer :: r64_nm(4) = -999
    integer :: rmw_nm = -999
  end type hurdat_point_t

  type :: hurdat_storm_t
    character(len=16) :: storm_id = ''
    character(len=32) :: name = ''
    integer :: npts = 0
    type(hurdat_point_t), allocatable :: pts(:)
  end type hurdat_storm_t

  type :: hurdat_archive_t
    integer :: nstorms = 0
    type(hurdat_storm_t), allocatable :: storms(:)
  end type hurdat_archive_t

  type :: hurdat_stats_t
    integer :: npts = 0
    integer :: n_synoptic_ace = 0
    integer :: n_landfalls = 0
    integer :: peak_wind_kt = 0
    integer :: peak_wind_idx = 1
    integer :: min_pres_hpa = -999
    integer :: min_pres_idx = 1
    integer :: max_dv24_kt = 0
    integer :: max_dv24_idx = 1
    logical :: rapid_intensification = .false.
    real(dp) :: ace = 0.0_dp
    real(dp) :: track_km = 0.0_dp
    real(dp) :: max_trans_kt = 0.0_dp
    real(dp) :: lat_min = 0.0_dp
    real(dp) :: lat_max = 0.0_dp
    real(dp) :: lon_min = 0.0_dp
    real(dp) :: lon_max = 0.0_dp
    character(len=8) :: category = 'TD'
  end type hurdat_stats_t

contains

  pure subroutine to_upper_ascii(s)
    character(len=*), intent(inout) :: s
    integer :: i, ic
    do i = 1, len(s)
      ic = iachar(s(i:i))
      if (ic >= iachar('a') .and. ic <= iachar('z')) s(i:i) = achar(ic - 32)
    end do
  end subroutine to_upper_ascii

  pure subroutine strip_cr(line)
    character(len=*), intent(inout) :: line
    integer :: i
    do i = 1, len(line)
      if (iachar(line(i:i)) == 13) line(i:i) = ' '
    end do
  end subroutine strip_cr

  pure function days_in_month(yr, mo) result(dim)
    integer, intent(in) :: yr, mo
    integer :: dim
    logical :: is_leap

    select case (mo)
    case (1, 3, 5, 7, 8, 10, 12)
      dim = 31
    case (4, 6, 9, 11)
      dim = 30
    case (2)
      is_leap = (mod(yr, 4) == 0 .and. (mod(yr, 100) /= 0 .or. mod(yr, 400) == 0))
      dim = merge(29, 28, is_leap)
    case default
      dim = 0
    end select
  end function days_in_month

  pure function is_valid_ymd_hm(yyyymmdd, hhmm) result(ok)
    integer, intent(in) :: yyyymmdd, hhmm
    logical :: ok
    integer :: yr, mo, dy, hr, mn, dim

    yr = yyyymmdd / 10000
    mo = mod(yyyymmdd / 100, 100)
    dy = mod(yyyymmdd, 100)
    hr = hhmm / 100
    mn = mod(hhmm, 100)
    ok = .false.
    if (yr < 1800 .or. yr > 2200) return
    if (mo < 1 .or. mo > 12) return
    dim = days_in_month(yr, mo)
    if (dy < 1 .or. dy > dim) return
    if (hr < 0 .or. hr > 23 .or. mn < 0 .or. mn > 59) return
    ok = .true.
  end function is_valid_ymd_hm

  pure function wrap_dlon(dlon) result(w)
    real(dp), intent(in) :: dlon
    real(dp) :: w
    w = dlon
    if (w > 180.0_dp) w = w - 360.0_dp
    if (w < -180.0_dp) w = w + 360.0_dp
  end function wrap_dlon

  !> Strict ASCII integer parser (rejects '/', '*', trailing junk, overflow).
  pure subroutine parse_strict_int(tok, val, ok)
    character(len=*), intent(in) :: tok
    integer, intent(out) :: val
    logical, intent(out) :: ok
    integer :: i, i1, i2, d, sgn
    integer(i64) :: acc

    val = 0; ok = .false.
    i1 = 1
    do while (i1 <= len(tok))
      if (tok(i1:i1) /= ' ' .and. iachar(tok(i1:i1)) /= 9) exit
      i1 = i1 + 1
    end do
    i2 = len_trim(tok)
    if (i1 > i2) return
    sgn = 1
    if (tok(i1:i1) == '-') then
      sgn = -1; i1 = i1 + 1
    else if (tok(i1:i1) == '+') then
      i1 = i1 + 1
    end if
    if (i1 > i2 .or. i2 - i1 + 1 > 9) return
    acc = 0_i64
    do i = i1, i2
      d = iachar(tok(i:i)) - iachar('0')
      if (d < 0 .or. d > 9) return
      acc = acc * 10_i64 + int(d, i64)
    end do
    val = int(int(sgn, i64) * acc)
    ok = .true.
  end subroutine parse_strict_int

  !> Parse HURDAT2 hemisphere-suffixed coordinate (e.g. '26.3N', '88.6W').
  subroutine parse_hurdat_coord(tok, is_lat, deg, ok)
    character(len=*), intent(in) :: tok
    logical, intent(in) :: is_lat
    real(dp), intent(out) :: deg
    logical, intent(out) :: ok
    character(len=32) :: s
    character(len=1) :: hemi, ch
    integer :: n, i, ios, ndot
    real(dp) :: mag, lim
    logical :: has_digit

    deg = 0.0_dp; ok = .false.
    s = adjustl(tok)
    n = len_trim(s)
    if (n < 2 .or. n > 16) return
    hemi = s(n:n)
    if (is_lat) then
      if (hemi /= 'N' .and. hemi /= 'S' .and. hemi /= 'n' .and. hemi /= 's') return
      lim = 90.0_dp
    else
      if (hemi /= 'E' .and. hemi /= 'W' .and. hemi /= 'e' .and. hemi /= 'w') return
      lim = 360.0_dp
    end if
    ndot = 0; has_digit = .false.
    do i = 1, n - 1
      ch = s(i:i)
      if (ch == '.') then
        ndot = ndot + 1
        if (ndot > 1) return
      else if (ch >= '0' .and. ch <= '9') then
        has_digit = .true.
      else
        return
      end if
    end do
    if (.not. has_digit) return
    read(s(1:n - 1), *, iostat=ios) mag
    if (ios /= 0) return
    if (.not. ieee_is_finite(mag)) return
    if (mag < 0.0_dp .or. mag > lim) return
    if (hemi == 'S' .or. hemi == 's' .or. hemi == 'W' .or. hemi == 'w') then
      deg = -mag
    else
      deg = mag
    end if
    ! Normalize longitudes into [-180, 180] when crossing dateline.
    if (.not. is_lat) then
      if (deg < -180.0_dp) deg = deg + 360.0_dp
      if (deg > 180.0_dp) deg = deg - 360.0_dp
    end if
    ok = .true.
  end subroutine parse_hurdat_coord

  !> Split a CSV line into trimmed fields without list-directed I/O.
  pure subroutine split_csv_line(line, max_f, fields, nf)
    character(len=*), intent(in) :: line
    integer, intent(in) :: max_f
    character(len=*), intent(out) :: fields(max_f)
    integer, intent(out) :: nf
    integer :: n, p, p0, idx

    fields = ''
    nf = 0
    n = len_trim(line)
    if (n == 0) return
    p0 = 1
    do p = 1, n + 1
      if (p > n) then
        idx = n
      else if (line(p:p) == ',') then
        idx = p - 1
      else
        cycle
      end if
      if (nf < max_f) then
        nf = nf + 1
        if (idx >= p0) fields(nf) = trim(adjustl(line(p0:idx)))
      end if
      p0 = p + 1
    end do
  end subroutine split_csv_line

  !> Exact proleptic Gregorian calendar -> minutes since epoch (Howard Hinnant algorithm).
  pure function ymd_hm_to_epoch_min(yyyymmdd, hhmm) result(emin)
    integer, intent(in) :: yyyymmdd, hhmm
    integer(i64) :: emin
    integer :: yr, mo, dy, hr, mn
    integer(i64) :: y, m, era, yoe, doy, doe, days

    yr = yyyymmdd / 10000
    mo = mod(yyyymmdd / 100, 100)
    dy = mod(yyyymmdd, 100)
    hr = hhmm / 100
    mn = mod(hhmm, 100)

    y = int(yr, i64)
    m = int(mo, i64)
    if (m <= 2_i64) y = y - 1_i64
    if (y >= 0_i64) then
      era = y / 400_i64
    else
      era = (y - 399_i64) / 400_i64
    end if
    yoe = y - era * 400_i64
    if (m > 2_i64) then
      doy = (153_i64 * (m - 3_i64) + 2_i64) / 5_i64 + int(dy, i64) - 1_i64
    else
      doy = (153_i64 * (m + 9_i64) + 2_i64) / 5_i64 + int(dy, i64) - 1_i64
    end if
    doe = yoe * 365_i64 + yoe / 4_i64 - yoe / 100_i64 + doy
    days = era * 146097_i64 + doe - 719468_i64
    emin = days * 1440_i64 + int(hr, i64) * 60_i64 + int(mn, i64)
  end function ymd_hm_to_epoch_min

  !> Great-circle distance on WGS-84 mean sphere (km) via numerically stable Haversine.
  pure function haversine_km(lat1, lon1, lat2, lon2) result(dist_km)
    real(dp), intent(in) :: lat1, lon1, lat2, lon2
    real(dp) :: dist_km
    real(dp) :: p1, p2, dp_rad, dl_rad, a, c

    p1 = lat1 * DEG2RAD
    p2 = lat2 * DEG2RAD
    dp_rad = (lat2 - lat1) * DEG2RAD
    dl_rad = (lon2 - lon1) * DEG2RAD
    a = sin(0.5_dp * dp_rad)**2 + cos(p1) * cos(p2) * sin(0.5_dp * dl_rad)**2
    a = max(0.0_dp, min(1.0_dp, a))
    c = 2.0_dp * atan2(sqrt(a), sqrt(max(0.0_dp, 1.0_dp - a)))
    dist_km = EARTH_RADIUS_KM * c
  end function haversine_km

  !> Saffir-Simpson Hurricane Wind Scale classification from 1-min sustained kt.
  pure function hurdat_saffir_simpson(vmax_kt) result(cat)
    integer, intent(in) :: vmax_kt
    character(len=8) :: cat
    if (vmax_kt < 34) then
      cat = 'TD'
    else if (vmax_kt < 64) then
      cat = 'TS'
    else if (vmax_kt < 83) then
      cat = 'Cat 1'
    else if (vmax_kt < 96) then
      cat = 'Cat 2'
    else if (vmax_kt < 113) then
      cat = 'Cat 3'
    else if (vmax_kt < 137) then
      cat = 'Cat 4'
    else
      cat = 'Cat 5'
    end if
  end function hurdat_saffir_simpson

  !> Calibrate Holland (1980) shape parameter B from cyclostrophic balance at R_max:
  !>   V_c^2 = (B * delta_p) / (rho_a * e)  =>  B = rho_a * e * V_max^2 / delta_p.
  !> Clamped to physically observed tropical cyclone range [1.0, 2.5].
  pure function holland_b_param(vmax_kt, pmin_hpa, p_env_in) result(b_val)
    real(dp), intent(in) :: vmax_kt, pmin_hpa
    real(dp), intent(in), optional :: p_env_in
    real(dp) :: b_val, p_env, dp_pa, vmax_ms
    real(dp), parameter :: E_DP = 2.71828182845904523536_dp

    p_env = P_AMBIENT_HPA
    if (present(p_env_in)) p_env = p_env_in
    dp_pa = max(100.0_dp, (p_env - pmin_hpa) * 100.0_dp)
    vmax_ms = max(1.0_dp, vmax_kt * KT_TO_MS)
    b_val = RHO_AIR * E_DP * vmax_ms * vmax_ms / dp_pa
    b_val = max(1.0_dp, min(2.5_dp, b_val))
  end function holland_b_param

  !> Exact Holland (1980) gradient-wind speed V_g(r) [m/s] and sea-level pressure
  !> p(r) [hPa] at radial distance r_km from the eye center.
  pure subroutine holland_profile(r_km, rmw_km, pmin_hpa, b_param, lat_deg, v_ms, p_hpa, p_env_in)
    real(dp), intent(in) :: r_km, rmw_km, pmin_hpa, b_param, lat_deg
    real(dp), intent(out) :: v_ms, p_hpa
    real(dp), intent(in), optional :: p_env_in
    real(dp) :: r_m, rmw_m, p_env, dp_pa, ratio_b, exp_term, f_cor, half_fr, rad_term, denom

    p_env = P_AMBIENT_HPA
    if (present(p_env_in)) p_env = p_env_in
    dp_pa = max(0.0_dp, (p_env - pmin_hpa) * 100.0_dp)
    if (r_km <= 1.0e-6_dp .or. rmw_km <= 1.0e-6_dp .or. b_param <= 0.0_dp .or. dp_pa <= 0.0_dp) then
      v_ms = 0.0_dp
      p_hpa = pmin_hpa
      return
    end if
    r_m = r_km * 1000.0_dp
    rmw_m = rmw_km * 1000.0_dp
    ratio_b = (rmw_m / r_m)**b_param
    if (ratio_b > 700.0_dp) then
      exp_term = 0.0_dp
    else
      exp_term = exp(-ratio_b)
    end if
    p_hpa = pmin_hpa + (dp_pa * 0.01_dp) * exp_term
    f_cor = abs(2.0_dp * OMEGA_EARTH * sin(lat_deg * DEG2RAD))
    half_fr = 0.5_dp * f_cor * r_m
    rad_term = (b_param / RHO_AIR) * ratio_b * dp_pa * exp_term
    ! Rationalized form rad_term / (sqrt(rad_term + half_fr^2) + half_fr) avoids cancellation at large r.
    denom = sqrt(max(0.0_dp, rad_term + half_fr * half_fr)) + half_fr
    if (denom > 0.0_dp) then
      v_ms = max(0.0_dp, rad_term / denom)
    else
      v_ms = 0.0_dp
    end if
  end subroutine holland_profile

  subroutine hurdat_destroy(arch)
    type(hurdat_archive_t), intent(inout) :: arch
    integer :: s
    if (allocated(arch%storms)) then
      do s = 1, size(arch%storms)
        if (allocated(arch%storms(s)%pts)) deallocate(arch%storms(s)%pts)
      end do
      deallocate(arch%storms)
    end if
    arch%nstorms = 0
  end subroutine hurdat_destroy

  !> Read an official NOAA NHC HURDAT2 plain-ASCII CSV file (Atlantic or Pacific).
  subroutine hurdat_read_file(path, arch, st, examples)
    character(len=*), intent(in), optional :: examples
    character(len=*), intent(in) :: path
    character(len=:), allocatable :: resolved
    type(hurdat_archive_t), intent(out) :: arch
    type(status_t), intent(out) :: st

    integer :: u, ios, n_count, i, k, nf, npts, cap, n_lines
    character(len=513) :: line
    character(len=32) :: flds(24)
    logical :: ok, ok_lat, ok_lon
    type(hurdat_storm_t), allocatable :: tmp(:)

    st = status_ok()
    arch%nstorms = 0
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'hurdat_read_file: unsafe or empty path')
      return
    end if

    resolved = example_path(path, examples)
    open(newunit=u, file=resolved, status='old', action='read', form='formatted', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'hurdat_read_file: cannot open HURDAT2 file')
      return
    end if

    cap = 16
    allocate(arch%storms(cap))
    n_count = 0
    n_lines = 0

    do
      if (n_lines >= HURDAT_MAX_LINES) then
        close(u); call hurdat_destroy(arch)
        st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: file exceeds maximum line cap')
        return
      end if
      line = ''
      read(u, '(a)', advance='no', iostat=ios) line
      if (ios == 0) then
        close(u); call hurdat_destroy(arch)
        st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: overlong line exceeds 512 chars')
        return
      else if (ios == iostat_end .and. len_trim(line) == 0) then
        exit
      else if (ios /= iostat_eor .and. ios /= iostat_end) then
        close(u); call hurdat_destroy(arch)
        st = status_fail(STAT_IO_ERROR, 'hurdat_read_file: read error on header line')
        return
      end if
      n_lines = n_lines + 1
      call strip_cr(line)
      if (len_trim(line) == 0) cycle

      call split_csv_line(line, 24, flds, nf)
      if (nf < 3) then
        close(u); call hurdat_destroy(arch)
        st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: malformed storm header')
        return
      end if
      call parse_strict_int(flds(3), npts, ok)
      if (.not. ok .or. npts < 1 .or. npts > HURDAT_MAX_POINTS) then
        close(u); call hurdat_destroy(arch)
        st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: invalid storm entry count')
        return
      end if
      if (n_count >= HURDAT_MAX_STORMS) then
        close(u); call hurdat_destroy(arch)
        st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: storm count exceeds safety cap')
        return
      end if

      if (n_count >= cap) then
        allocate(tmp(min(HURDAT_MAX_STORMS, 2 * cap)))
        do i = 1, n_count
          tmp(i)%storm_id = arch%storms(i)%storm_id
          tmp(i)%name = arch%storms(i)%name
          tmp(i)%npts = arch%storms(i)%npts
          call move_alloc(arch%storms(i)%pts, tmp(i)%pts)
        end do
        call move_alloc(tmp, arch%storms)
        cap = size(arch%storms)
      end if

      n_count = n_count + 1
      arch%storms(n_count)%storm_id = scene_sanitize_ascii(trim(flds(1)))
      arch%storms(n_count)%name = scene_sanitize_ascii(trim(flds(2)))
      arch%storms(n_count)%npts = npts
      allocate(arch%storms(n_count)%pts(npts))

      do i = 1, npts
        if (n_lines >= HURDAT_MAX_LINES) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: file exceeds maximum line cap')
          return
        end if
        line = ''
        read(u, '(a)', advance='no', iostat=ios) line
        if (ios == 0) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: overlong data row exceeds 512 chars')
          return
        else if (ios == iostat_end .and. len_trim(line) == 0) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: unexpected EOF inside storm track')
          return
        else if (ios /= iostat_eor .and. ios /= iostat_end) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_IO_ERROR, 'hurdat_read_file: read error on data row')
          return
        end if
        n_lines = n_lines + 1
        call strip_cr(line)
        call split_csv_line(line, 24, flds, nf)
        if (nf < 20) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: data row has fewer than 20 columns')
          return
        end if

        call parse_strict_int(flds(1), arch%storms(n_count)%pts(i)%yyyymmdd, ok)
        if (.not. ok) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: invalid YYYYMMDD date')
          return
        end if
        call parse_strict_int(flds(2), arch%storms(n_count)%pts(i)%hhmm, ok)
        if (.not. ok) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: invalid HHMM time')
          return
        end if
        if (.not. is_valid_ymd_hm(arch%storms(n_count)%pts(i)%yyyymmdd, &
                                  arch%storms(n_count)%pts(i)%hhmm)) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: invalid calendar date or UTC time')
          return
        end if
        arch%storms(n_count)%pts(i)%epoch_min = ymd_hm_to_epoch_min( &
             arch%storms(n_count)%pts(i)%yyyymmdd, arch%storms(n_count)%pts(i)%hhmm)
        arch%storms(n_count)%pts(i)%rec_id = scene_sanitize_ascii(flds(3)(1:2))
        arch%storms(n_count)%pts(i)%status = scene_sanitize_ascii(flds(4)(1:2))

        call parse_hurdat_coord(flds(5), .true., arch%storms(n_count)%pts(i)%lat, ok_lat)
        call parse_hurdat_coord(flds(6), .false., arch%storms(n_count)%pts(i)%lon, ok_lon)
        if (.not. ok_lat .or. .not. ok_lon) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: invalid lat/lon token')
          return
        end if

        call parse_strict_int(flds(7), arch%storms(n_count)%pts(i)%vmax_kt, ok)
        if (.not. ok) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: invalid vmax_kt')
          return
        end if
        if (arch%storms(n_count)%pts(i)%vmax_kt /= -999 .and. &
            arch%storms(n_count)%pts(i)%vmax_kt /= -99 .and. &
            (arch%storms(n_count)%pts(i)%vmax_kt < 0 .or. &
             arch%storms(n_count)%pts(i)%vmax_kt > 300)) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: vmax_kt out of physical range')
          return
        end if
        call parse_strict_int(flds(8), arch%storms(n_count)%pts(i)%pmin_hpa, ok)
        if (.not. ok) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: invalid pmin_hpa')
          return
        end if
        if (arch%storms(n_count)%pts(i)%pmin_hpa /= -999 .and. &
            (arch%storms(n_count)%pts(i)%pmin_hpa < 700 .or. &
             arch%storms(n_count)%pts(i)%pmin_hpa > 1100)) then
          close(u); call hurdat_destroy(arch)
          st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: pmin_hpa out of physical range')
          return
        end if

        do k = 1, 4
          call parse_strict_int(flds(8 + k), arch%storms(n_count)%pts(i)%r34_nm(k), ok)
          if (.not. ok) arch%storms(n_count)%pts(i)%r34_nm(k) = -999
          call parse_strict_int(flds(12 + k), arch%storms(n_count)%pts(i)%r50_nm(k), ok)
          if (.not. ok) arch%storms(n_count)%pts(i)%r50_nm(k) = -999
          call parse_strict_int(flds(16 + k), arch%storms(n_count)%pts(i)%r64_nm(k), ok)
          if (.not. ok) arch%storms(n_count)%pts(i)%r64_nm(k) = -999
        end do
        if (nf >= 21 .and. len_trim(flds(21)) > 0) then
          call parse_strict_int(flds(21), arch%storms(n_count)%pts(i)%rmw_nm, ok)
          if (.not. ok) arch%storms(n_count)%pts(i)%rmw_nm = -999
        else
          arch%storms(n_count)%pts(i)%rmw_nm = -999
        end if
      end do
    end do

    close(u)
    if (n_count == 0) then
      call hurdat_destroy(arch)
      st = status_fail(STAT_FORMAT_ERROR, 'hurdat_read_file: no storm records found')
      return
    end if
    arch%nstorms = n_count
  end subroutine hurdat_read_file

  !> Find storm index by exact ATCF ID (e.g. 'AL122005') or case-insensitive name ('KATRINA').
  !> Returns 0 if not found.
  pure function hurdat_find_storm(arch, query) result(idx)
    type(hurdat_archive_t), intent(in) :: arch
    character(len=*), intent(in) :: query
    integer :: idx, s
    character(len=32) :: q, sid, sname

    idx = 0
    q = adjustl(query)
    call to_upper_ascii(q)
    if (len_trim(q) == 0) return

    do s = 1, arch%nstorms
      sid = adjustl(arch%storms(s)%storm_id)
      call to_upper_ascii(sid)
      if (trim(sid) == trim(q)) then
        idx = s; return
      end if
    end do
    ! Match last occurrence by name (most recent storm when names repeat across decades).
    do s = arch%nstorms, 1, -1
      sname = adjustl(arch%storms(s)%name)
      call to_upper_ascii(sname)
      if (trim(sname) == trim(q)) then
        idx = s; return
      end if
    end do
  end function hurdat_find_storm

  !> Compute official meteorological summary metrics for a HURDAT2 storm track.
  pure subroutine hurdat_analyze_storm(storm, st_out)
    type(hurdat_storm_t), intent(in) :: storm
    type(hurdat_stats_t), intent(out) :: st_out
    integer :: i, j, hh, dv
    integer(i64) :: dmin
    real(dp) :: dkm, dt_hr, spd_kt, v2
    logical :: is_syn, is_trop

    st_out%npts = storm%npts
    st_out%n_synoptic_ace = 0
    st_out%n_landfalls = 0
    st_out%peak_wind_kt = 0
    st_out%peak_wind_idx = 1
    st_out%min_pres_hpa = -999
    st_out%min_pres_idx = 1
    st_out%max_dv24_kt = 0
    st_out%max_dv24_idx = 1
    st_out%rapid_intensification = .false.
    st_out%ace = 0.0_dp
    st_out%track_km = 0.0_dp
    st_out%max_trans_kt = 0.0_dp
    st_out%category = 'TD'
    if (storm%npts < 1) return

    st_out%lat_min = storm%pts(1)%lat
    st_out%lat_max = storm%pts(1)%lat
    st_out%lon_min = storm%pts(1)%lon
    st_out%lon_max = storm%pts(1)%lon

    do i = 1, storm%npts
      st_out%lat_min = min(st_out%lat_min, storm%pts(i)%lat)
      st_out%lat_max = max(st_out%lat_max, storm%pts(i)%lat)
      st_out%lon_min = min(st_out%lon_min, storm%pts(i)%lon)
      st_out%lon_max = max(st_out%lon_max, storm%pts(i)%lon)

      if (trim(storm%pts(i)%rec_id) == 'L') st_out%n_landfalls = st_out%n_landfalls + 1

      if (storm%pts(i)%vmax_kt > st_out%peak_wind_kt) then
        st_out%peak_wind_kt = storm%pts(i)%vmax_kt
        st_out%peak_wind_idx = i
      end if
      if (storm%pts(i)%pmin_hpa > 700 .and. storm%pts(i)%pmin_hpa < 1050) then
        if (st_out%min_pres_hpa < 0 .or. storm%pts(i)%pmin_hpa < st_out%min_pres_hpa) then
          st_out%min_pres_hpa = storm%pts(i)%pmin_hpa
          st_out%min_pres_idx = i
        end if
      end if

      ! Bell et al. (2000) ACE: synoptic 00/06/12/18Z, tropical/subtropical TS/HU/SS, >= 34 kt.
      hh = storm%pts(i)%hhmm
      is_syn = (hh == 0 .or. hh == 600 .or. hh == 1200 .or. hh == 1800)
      is_trop = (storm%pts(i)%status == 'TS' .or. storm%pts(i)%status == 'HU' .or. &
                 storm%pts(i)%status == 'SS')
      if (is_syn .and. is_trop .and. storm%pts(i)%vmax_kt >= 34) then
        v2 = real(storm%pts(i)%vmax_kt, dp)**2
        st_out%ace = st_out%ace + 1.0e-4_dp * v2
        st_out%n_synoptic_ace = st_out%n_synoptic_ace + 1
      end if

      if (i > 1) then
        dkm = haversine_km(storm%pts(i - 1)%lat, storm%pts(i - 1)%lon, &
                           storm%pts(i)%lat, storm%pts(i)%lon)
        st_out%track_km = st_out%track_km + dkm
        dmin = storm%pts(i)%epoch_min - storm%pts(i - 1)%epoch_min
        if (dmin > 0_i64) then
          dt_hr = real(dmin, dp) / 60.0_dp
          spd_kt = (dkm / NM_TO_KM) / dt_hr
          if (spd_kt > st_out%max_trans_kt) st_out%max_trans_kt = spd_kt
        end if
      end if

      ! Kaplan-DeMaria (2003) 24-hour tropical Rapid Intensification (1440 min, tropical fixes only).
      if ((is_trop .or. storm%pts(i)%status == 'TD' .or. storm%pts(i)%status == 'SD') .and. &
          storm%pts(i)%vmax_kt > 0) then
        do j = 1, i - 1
          dmin = storm%pts(i)%epoch_min - storm%pts(j)%epoch_min
          if (dmin == 1440_i64 .and. storm%pts(j)%vmax_kt > 0 .and. &
              (storm%pts(j)%status == 'TD' .or. storm%pts(j)%status == 'TS' .or. &
               storm%pts(j)%status == 'HU' .or. storm%pts(j)%status == 'SD' .or. &
               storm%pts(j)%status == 'SS')) then
            dv = storm%pts(i)%vmax_kt - storm%pts(j)%vmax_kt
            if (dv > st_out%max_dv24_kt) then
              st_out%max_dv24_kt = dv
              st_out%max_dv24_idx = i
            end if
          end if
        end do
      end if
    end do

    st_out%rapid_intensification = (st_out%max_dv24_kt >= 30)
    st_out%category = hurdat_saffir_simpson(st_out%peak_wind_kt)
  end subroutine hurdat_analyze_storm

  !> Estimate effective radius of maximum wind (km) for a HURDAT2 track point,
  !> using reported RMW if available or a climatological Willoughby-Rahn fallback.
  pure function estimate_rmw_km(pt) result(rmw_km)
    type(hurdat_point_t), intent(in) :: pt
    real(dp) :: rmw_km, vmax_ms, r64_mean
    integer :: k, n64

    if (pt%rmw_nm > 4 .and. pt%rmw_nm < 150) then
      rmw_km = real(pt%rmw_nm, dp) * NM_TO_KM
      return
    end if
    ! Climatological Willoughby & Rahn (2004): RMW = 46.4 * exp(-0.0155*Vmax + 0.0169*|lat|)
    vmax_ms = real(max(15, pt%vmax_kt), dp) * KT_TO_MS
    rmw_km = 46.4_dp * exp(-0.0155_dp * vmax_ms + 0.0169_dp * abs(pt%lat))
    ! Gently nudge upward if outer 64-kt wind radii indicate an unusually broad storm (e.g. Katrina).
    r64_mean = 0.0_dp; n64 = 0
    do k = 1, 4
      if (pt%r64_nm(k) > 0) then
        r64_mean = r64_mean + real(pt%r64_nm(k), dp) * NM_TO_KM
        n64 = n64 + 1
      end if
    end do
    if (n64 > 0) then
      r64_mean = r64_mean / real(n64, dp)
      rmw_km = max(rmw_km, min(85.0_dp, 0.35_dp * r64_mean))
    end if
    rmw_km = max(14.0_dp, min(95.0_dp, rmw_km))
  end function estimate_rmw_km

  !> Synthesize 2D Holland (1980) gradient-wind (kt) and sea-level pressure (hPa)
  !> fields for storm track point idx over geographic bbox [lon_min,lon_max]x[lat_min,lat_max].
  pure subroutine hurdat_synthesize_frame(storm, idx, nx, ny, lon_min, lon_max, &
       lat_min, lat_max, wind_kt, mslp_hpa)
    type(hurdat_storm_t), intent(in) :: storm
    integer, intent(in) :: idx, nx, ny
    real(dp), intent(in) :: lon_min, lon_max, lat_min, lat_max
    real(sp), intent(out) :: wind_kt(nx, ny), mslp_hpa(nx, ny)
    integer :: i, j, i_prev, i_next
    real(dp) :: lat0, lon0, vmax, pmin, p_env, dp_kraft, rmw_km, b_val
    real(dp) :: lat_c, lon_c, r_km, v_ms, p_hpa, v_kt
    real(dp) :: ut_ms, vt_ms, dt_s, dx_m, dy_m, hemi_sgn, rx_m, ry_m, r_m, tx, ty, asym

    lat0 = storm%pts(idx)%lat
    lon0 = storm%pts(idx)%lon
    vmax = real(max(15, storm%pts(idx)%vmax_kt), dp)
    ! Kraft (1961) / Dvorak wind-pressure relation: dp_hpa = (vmax_kt / 14.3)^2.
    dp_kraft = max(2.0_dp, (vmax / 14.3_dp)**2)
    if (storm%pts(idx)%pmin_hpa > 700 .and. storm%pts(idx)%pmin_hpa < 1060) then
      pmin = real(storm%pts(idx)%pmin_hpa, dp)
    else
      pmin = max(870.0_dp, P_AMBIENT_HPA - dp_kraft)
    end if
    ! Keep ambient environmental pressure above pmin when embedded in a high-pressure ridge
    ! (e.g. Hurricane Andrew 1992-08-20 with 40-45 kt winds at 1014-1015 hPa), while preserving
    ! standard 1013.25 hPa ambient sea-level pressure for ordinary low-pressure cyclones.
    if (pmin >= P_AMBIENT_HPA - 2.0_dp) then
      p_env = pmin + dp_kraft
    else
      p_env = P_AMBIENT_HPA
    end if
    rmw_km = estimate_rmw_km(storm%pts(idx))
    b_val = holland_b_param(vmax, pmin, p_env_in=p_env)

    ! Estimate storm translation vector (m/s) with dateline-safe wrapped longitude delta.
    i_prev = max(1, idx - 1)
    i_next = min(storm%npts, idx + 1)
    dt_s = real(max(1_i64, storm%pts(i_next)%epoch_min - storm%pts(i_prev)%epoch_min), dp) * 60.0_dp
    dy_m = (storm%pts(i_next)%lat - storm%pts(i_prev)%lat) * 111195.0_dp
    dx_m = wrap_dlon(storm%pts(i_next)%lon - storm%pts(i_prev)%lon) * 111195.0_dp * cos(lat0 * DEG2RAD)
    ut_ms = max(-25.0_dp, min(25.0_dp, dx_m / dt_s))
    vt_ms = max(-25.0_dp, min(25.0_dp, dy_m / dt_s))
    hemi_sgn = merge(1.0_dp, -1.0_dp, lat0 >= 0.0_dp)

    do j = 1, ny
      lat_c = lat_min + (real(j, dp) - 0.5_dp) / real(ny, dp) * (lat_max - lat_min)
      do i = 1, nx
        lon_c = lon_min + (real(i, dp) - 0.5_dp) / real(nx, dp) * (lon_max - lon_min)
        r_km = haversine_km(lat0, lon0, lat_c, lon_c)
        call holland_profile(r_km, rmw_km, pmin, b_val, lat0, v_ms, p_hpa, p_env_in=p_env)
        ! Add translational steering asymmetry decaying smoothly away from the eyewall.
        if (r_km > 1.0_dp) then
          rx_m = wrap_dlon(lon_c - lon0) * 111195.0_dp * cos(lat0 * DEG2RAD)
          ry_m = (lat_c - lat0) * 111195.0_dp
          r_m = max(1.0_dp, hypot(rx_m, ry_m))
          ! Tangential unit vector: CCW in NH (+1), CW in SH (-1).
          tx = -hemi_sgn * ry_m / r_m
          ty =  hemi_sgn * rx_m / r_m
          asym = 0.5_dp * (ut_ms * tx + vt_ms * ty) * exp(-max(0.0_dp, r_km - rmw_km) / (4.0_dp * rmw_km))
          v_ms = max(0.0_dp, v_ms + asym)
        end if
        v_kt = v_ms / KT_TO_MS
        wind_kt(i, j) = real(v_kt, sp)
        mslp_hpa(i, j) = real(p_hpa, sp)
      end do
    end do
  end subroutine hurdat_synthesize_frame

  !> Overlay a subtle phosphor radar breadcrumb trail for historical track fixes 1..upto_idx
  !> onto a display buffer disp(nx, ny) oriented top-down (j=1 north, j=ny south).
  pure subroutine hurdat_overlay_track(storm, upto_idx, nx, ny, lon_min, lon_max, &
       lat_min, lat_max, disp)
    type(hurdat_storm_t), intent(in) :: storm
    integer, intent(in) :: upto_idx, nx, ny
    real(dp), intent(in) :: lon_min, lon_max, lat_min, lat_max
    real(sp), intent(inout) :: disp(nx, ny)
    integer :: k, ix, iy, dx, dy, nmax, s, ns, ix0, iy0, ix1, iy1, px, py, lim_n
    real(dp) :: inv_dlon, inv_dlat, fx, fy, frac, f0x, f0y, f1x, f1y
    real(sp) :: glow

    if (storm%npts < 1 .or. upto_idx < 1 .or. nx < 2 .or. ny < 2) return
    if (.not. allocated(storm%pts)) return
    if (.not. (ieee_is_finite(lon_min) .and. ieee_is_finite(lon_max) .and. &
               ieee_is_finite(lat_min) .and. ieee_is_finite(lat_max))) return
    if (lon_max - lon_min <= 1.0e-12_dp .or. lat_max - lat_min <= 1.0e-12_dp) return
    inv_dlon = 1.0_dp / (lon_max - lon_min)
    inv_dlat = 1.0_dp / (lat_max - lat_min)
    nmax = min(storm%npts, upto_idx)
    lim_n = 2 * (nx + ny)

    ! Draw subtle dotted radar track line between consecutive historical fixes.
    do k = 1, nmax - 1
      f0x = max(-10.0_dp, min(real(nx + 10, dp), &
           (storm%pts(k)%lon - lon_min) * inv_dlon * real(nx - 1, dp) + 1.0_dp))
      f0y = max(-10.0_dp, min(real(ny + 10, dp), &
           real(ny, dp) - (storm%pts(k)%lat - lat_min) * inv_dlat * real(ny - 1, dp)))
      f1x = max(-10.0_dp, min(real(nx + 10, dp), &
           (storm%pts(k + 1)%lon - lon_min) * inv_dlon * real(nx - 1, dp) + 1.0_dp))
      f1y = max(-10.0_dp, min(real(ny + 10, dp), &
           real(ny, dp) - (storm%pts(k + 1)%lat - lat_min) * inv_dlat * real(ny - 1, dp)))
      ix0 = nint(f0x); iy0 = nint(f0y)
      ix1 = nint(f1x); iy1 = nint(f1y)
      ns = max(2, min(lim_n, max(abs(ix1 - ix0), abs(iy1 - iy0))))
      glow = real(0.24_dp + 0.30_dp * real(k, dp) / real(max(1, nmax), dp), sp)
      do s = 0, ns
        frac = real(s, dp) / real(ns, dp)
        px = nint(real(ix0, dp) + frac * real(ix1 - ix0, dp))
        py = nint(real(iy0, dp) + frac * real(iy1 - iy0, dp))
        if (px >= 1 .and. px <= nx .and. py >= 1 .and. py <= ny) then
          disp(px, py) = max(disp(px, py), glow)
        end if
      end do
    end do

    ! Mark each 6-hourly historical fix with a crisp pinpoint bead.
    do k = 1, nmax
      fx = (storm%pts(k)%lon - lon_min) * inv_dlon * real(nx - 1, dp)
      fy = (storm%pts(k)%lat - lat_min) * inv_dlat * real(ny - 1, dp)
      if (fx < -2.0_dp .or. fx > real(nx + 2, dp) .or. &
          fy < -2.0_dp .or. fy > real(ny + 2, dp)) cycle
      ix = nint(fx) + 1
      iy = ny - nint(fy)
      glow = real(0.45_dp + 0.45_dp * real(k, dp) / real(max(1, nmax), dp), sp)
      do dy = -1, 1
        do dx = -1, 1
          if (abs(dx) + abs(dy) <= 1) then
            px = ix + dx; py = iy + dy
            if (px >= 1 .and. px <= nx .and. py >= 1 .and. py <= ny) then
              if (dx == 0 .and. dy == 0) then
                disp(px, py) = max(disp(px, py), min(0.95_sp, glow))
              else
                disp(px, py) = max(disp(px, py), 0.55_sp * glow)
              end if
            end if
          end if
        end do
      end do
    end do
  end subroutine hurdat_overlay_track

  !> Compile a selected HURDAT2 storm into a versioned SWRLPK01 scene pack +
  !> provenance.nml sidecar (fields: wind_kt [kt] and mslp_hpa [hPa]).
  subroutine hurdat_export_scene_pack(storm, out_dir, nx, ny, src_path, st, examples)
    character(len=*), intent(in), optional :: examples
    type(hurdat_storm_t), intent(in) :: storm
    character(len=*), intent(in) :: out_dir, src_path
    integer, intent(in) :: nx, ny
    type(status_t), intent(out) :: st

    type(hurdat_stats_t) :: hst
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: shst
    character(len=64) :: src_sha
    real(dp) :: lat_min, lat_max, lon_min, lon_max, margin_deg, lat_mid
    integer :: f, nt, yr, mo, dy, hr, mn

    st = status_ok()
    if (.not. is_safe_scene_dir(out_dir)) then
      st = status_fail(STAT_INVALID_ARG, 'hurdat_export_scene_pack: unsafe output directory')
      return
    end if
    nt = min(storm%npts, PROV_MAX_FRAMES)
    if (nt < 1 .or. nx < 16 .or. ny < 16) then
      st = status_fail(STAT_INVALID_ARG, 'hurdat_export_scene_pack: invalid dimensions or empty storm')
      return
    end if

    call hurdat_analyze_storm(storm, hst)
    margin_deg = 4.5_dp
    lat_min = max(-89.0_dp, hst%lat_min - margin_deg)
    lat_max = min( 89.0_dp, hst%lat_max + margin_deg)
    lon_min = max(-179.5_dp, hst%lon_min - margin_deg)
    lon_max = min( 179.5_dp, hst%lon_max + margin_deg)
    if (lat_max - lat_min < 2.0_dp) then
      lat_min = max(-89.0_dp, lat_min - 1.5_dp)
      lat_max = min( 89.0_dp, lat_max + 1.5_dp)
    end if
    if (lon_max - lon_min < 2.0_dp) then
      lon_min = max(-179.5_dp, lon_min - 1.5_dp)
      lon_max = min( 179.5_dp, lon_max + 1.5_dp)
    end if

    call scene_init(sc, nx, ny, nt, 2, st)
    if (.not. status_is_ok(st)) return

    lat_mid = 0.5_dp * (lat_min + lat_max)
    sc%scene_kind = 'model'
    sc%scene_id = 'hurdat2_' // trim(storm%storm_id)
    sc%title = 'NOAA HURDAT2 ' // trim(storm%name) // ' (' // trim(storm%storm_id) // &
               ') Holland 1980 Gradient Wind'
    sc%dx_m = (lon_max - lon_min) * 111195.0_dp * cos(lat_mid * DEG2RAD) / real(nx, dp)
    sc%dy_m = (lat_max - lat_min) * 111195.0_dp / real(ny, dp)
    sc%dt_s = 21600.0_dp
    sc%crs_desc = 'EPSG:4326-WGS84'
    sc%field_names(1) = 'wind_kt'
    sc%field_units(1) = 'kt'
    sc%field_names(2) = 'mslp_hpa'
    sc%field_units(2) = 'hPa'
    sc%source_desc = 'NOAA NHC HURDAT2 best track + Holland (1980) parametric vortex'

    do f = 1, nt
      call hurdat_synthesize_frame(storm, f, nx, ny, lon_min, lon_max, &
           lat_min, lat_max, sc%data(:, :, 1, f), sc%data(:, :, 2, f))
    end do

    call scene_write(sc, trim(out_dir), st)
    if (.not. status_is_ok(st)) then
      call scene_destroy(sc); return
    end if

    call scene_prov_init_default(prov)
    prov%product_id = 'HURDAT2_HOLLAND1980'
    prov%archive_object = scene_sanitize_ascii(src_path)
    src_sha = repeat('0', 64)
    if (len_trim(src_path) > 0) then
      call sha256_file(trim(src_path), src_sha, shst, examples)
      if (.not. status_is_ok(shst)) src_sha = repeat('0', 64)
    end if
    prov%archive_sha256 = src_sha
    prov%source_url = 'https://www.nhc.noaa.gov/data/hurdat/'
    prov%redistribution = 'US Government NOAA/NHC Public Domain (HURDAT2)'
    prov%source_geometry = 'NOAA NHC 6-hourly best-track + Holland (1980) gradient wind'
    prov%has_explicit_scale = .true.
    prov%scale_min = 0.0_sp
    prov%scale_max = real(max(100, hst%peak_wind_kt), sp)
    prov%scale_units = 'kt'
    prov%no_echo_threshold = 15.0_sp
    prov%has_bbox = .true.
    prov%lat_min = lat_min
    prov%lat_max = lat_max
    prov%lon_min = lon_min
    prov%lon_max = lon_max
    prov%n_times = nt
    do f = 1, nt
      yr = storm%pts(f)%yyyymmdd / 10000
      mo = mod(storm%pts(f)%yyyymmdd / 100, 100)
      dy = mod(storm%pts(f)%yyyymmdd, 100)
      hr = storm%pts(f)%hhmm / 100
      mn = mod(storm%pts(f)%hhmm, 100)
      write(prov%valid_utc(f), '(i4.4,a,i2.2,a,i2.2,a,i2.2,a,i2.2,a)') &
           yr, '-', mo, '-', dy, 'T', hr, ':', mn, ':00Z'
    end do

    call scene_write_provenance(prov, trim(out_dir), st)
    call scene_destroy(sc)
  end subroutine hurdat_export_scene_pack

  !> Write an 80-column catalog table of all storms in a HURDAT2 archive.
  subroutine hurdat_write_catalog(unit_no, arch)
    integer, intent(in) :: unit_no
    type(hurdat_archive_t), intent(in) :: arch
    type(hurdat_stats_t) :: hs
    integer :: s
    character(len=3) :: ri_tag

    write(unit_no, '(a)') '=============================================================================='
    write(unit_no, '(a,i0,a)') '  SWIRLTRAN NOAA HURDAT2 ARCHIVE CATALOG (', arch%nstorms, ' storms)'
    write(unit_no, '(a)') '=============================================================================='
    write(unit_no, '(a)') '  ID        NAME          PTS  CAT    VMAX   PMIN    ACE   dV24  RI  TRACK_KM'
    write(unit_no, '(a)') '  --------  ------------  ---  -----  ----  -----  -----  -----  --  --------'
    do s = 1, arch%nstorms
      call hurdat_analyze_storm(arch%storms(s), hs)
      ri_tag = merge('YES', 'no ', hs%rapid_intensification)
      write(unit_no, '(2x,a8,2x,a12,2x,i3,2x,a5,2x,i4,2x,i5,2x,f5.2,2x,i5,2x,a3,2x,f8.1)') &
           scene_sanitize_ascii(arch%storms(s)%storm_id(1:8)), &
           scene_sanitize_ascii(arch%storms(s)%name(1:12)), hs%npts, &
           hs%category(1:5), hs%peak_wind_kt, hs%min_pres_hpa, hs%ace, &
           hs%max_dv24_kt, ri_tag, hs%track_km
    end do
    write(unit_no, '(a)') '=============================================================================='
  end subroutine hurdat_write_catalog

  !> Write a detailed 80-column meteorological report for one HURDAT2 storm.
  subroutine hurdat_write_report(unit_no, storm)
    integer, intent(in) :: unit_no
    type(hurdat_storm_t), intent(in) :: storm
    type(hurdat_stats_t) :: hs
    real(dp) :: rmw_km, b_val, v_eye, p_eye, vmax_p, pmin_p, p_env_p, dp_k
    integer :: ip

    if (storm%npts < 1 .or. (.not. allocated(storm%pts))) then
      write(unit_no, '(a)') '  SWIRLTRAN HURDAT2 STORM REPORT: (empty storm track)'
      return
    end if
    call hurdat_analyze_storm(storm, hs)
    ip = max(1, min(storm%npts, hs%peak_wind_idx))
    rmw_km = estimate_rmw_km(storm%pts(ip))
    vmax_p = real(max(15, hs%peak_wind_kt), dp)
    dp_k = max(2.0_dp, (vmax_p / 14.3_dp)**2)
    if (storm%pts(ip)%pmin_hpa > 700 .and. storm%pts(ip)%pmin_hpa < 1060) then
      pmin_p = real(storm%pts(ip)%pmin_hpa, dp)
    else if (hs%min_pres_hpa > 700 .and. hs%min_pres_hpa < 1060) then
      pmin_p = real(hs%min_pres_hpa, dp)
    else
      pmin_p = max(870.0_dp, P_AMBIENT_HPA - dp_k)
    end if
    if (pmin_p >= P_AMBIENT_HPA - 2.0_dp) then
      p_env_p = pmin_p + dp_k
    else
      p_env_p = P_AMBIENT_HPA
    end if
    b_val = holland_b_param(vmax_p, pmin_p, p_env_in=p_env_p)
    call holland_profile(rmw_km, rmw_km, pmin_p, b_val, storm%pts(ip)%lat, &
         v_eye, p_eye, p_env_in=p_env_p)

    write(unit_no, '(a)') '=============================================================================='
    write(unit_no, '(a,a,a,a,a)') '  SWIRLTRAN HURDAT2 STORM REPORT: ', &
         trim(scene_sanitize_ascii(storm%name)), ' (', &
         trim(scene_sanitize_ascii(storm%storm_id)), ')'
    write(unit_no, '(a)') '=============================================================================='
    write(unit_no, '(a,a,a,i0,a,f5.1,a,i0,a)') &
         '  category:     ', trim(hs%category), '  peak_wind=', hs%peak_wind_kt, ' kt (', &
         real(hs%peak_wind_kt, dp) * KT_TO_MS, ' m/s)  min_pres=', hs%min_pres_hpa, ' hPa'
    write(unit_no, '(a,i8,a,i4.4,a,f6.2,a,f7.2,a)') &
         '  peak_time:    ', storm%pts(ip)%yyyymmdd, ' ', storm%pts(ip)%hhmm, 'Z  center=(', &
         storm%pts(ip)%lat, 'N, ', storm%pts(ip)%lon, 'E)'
    write(unit_no, '(a,f6.2,a,i0,a,i0,a,l1,a)') &
         '  ACE:          ', hs%ace, ' (10^4 kt^2, ', hs%n_synoptic_ace, &
         ' synoptic fixes)  max_dV24=+', hs%max_dv24_kt, ' kt (RI=', &
         hs%rapid_intensification, ')'
    write(unit_no, '(a,f8.1,a,f5.1,a,i0,a,i0)') &
         '  track_len:    ', hs%track_km, ' km  max_translation=', hs%max_trans_kt, &
         ' kt  landfalls=', hs%n_landfalls, '  fixes=', hs%npts
    write(unit_no, '(a,f5.1,a,f4.2,a,f5.1,a,f6.1,a)') &
         '  Holland 1980: R_max=', rmw_km, ' km  B=', b_val, &
         '  V_g(R_max)=', v_eye / KT_TO_MS, ' kt  p(R_max)=', p_eye, ' hPa'
    write(unit_no, '(a)') '=============================================================================='
  end subroutine hurdat_write_report

end module swirltran_hurdat
