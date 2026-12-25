!> Wave 68 pure-Fortran 2018 GRIB2 reader (Issue #121).
!>
!> Zero ecCodes, zero libaec, zero zlib, zero Python, zero C interop, terminal-free src/core/:
!>   - Multi-message GRIB Edition 2 section walker (Sections 0..8) with offset indexing.
!>   - Grid Definition Template 3.0 (regular latitude-longitude, scanning mode flags).
!>   - Product Definition Templates 4.0 / 4.1 / 4.8 / 4.11 metadata and WMO parameter table.
!>   - Data Representation Templates 5.0 (simple), 5.2 (complex), 5.3 (complex + spatial
!>     differencing order 1 & 2, NOAA GFS), and 5.42 (CCSDS 121.0-B-3 / AEC, ECMWF IFS/AIFS).
!>   - Section 6 bitmaps (inline 0, reuse 254, none 255) mapped to scene_pack_t NODATA.
module swirltran_grib2
  use, intrinsic :: iso_fortran_env, only: int32, int64, real32, real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG, STAT_IO_ERROR
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, &
       scene_compute_checksum, SCENE_MAX_DIM, SCENE_MAX_FRAMES, SCENE_MAX_FIELDS
  use swirltran_scene_display, only: scene_prov_t, scene_prov_init_default
  use swirltran_scenario, only: is_safe_file_path
  use swirltran_sha256, only: sha256_file
  implicit none
  private

  public :: grib2_read_to_scene_pack, grib2_write_info, grib2_write_info_json
  public :: grib2_is_grib2_file, grib2_decode_ccsds_raw

  real(sp), parameter :: GRIB2_NODATA = -9999.0_sp
  integer(i64), parameter :: GRIB2_MAX_ELEMS = 64000000_i64
  integer(i64), parameter :: GRIB2_MAX_SEC_BYTES = 134217728_i64
  integer, parameter :: GRIB2_MAX_MSGS = 2048

  ! CCSDS / libaec option flags (GRIB2 Template 5.42 octet 22)
  integer, parameter :: CCSDS_DATA_SIGNED     = 1
  integer, parameter :: CCSDS_DATA_3BYTE      = 2
  integer, parameter :: CCSDS_DATA_MSB        = 4
  integer, parameter :: CCSDS_DATA_PREPROCESS = 8
  integer, parameter :: CCSDS_RESTRICTED      = 16
  integer, parameter :: CCSDS_PAD_RSI         = 32
  integer, parameter :: CCSDS_NOT_ENFORCE     = 64

  type :: bit_reader_t
    integer :: nbytes = 0
    integer(i64) :: bit_pos = 0_i64
    integer(i64) :: total_bits = 0_i64
  end type bit_reader_t

  type :: grib2_msg_t
    integer(i64) :: msg_offset = 0_i64
    integer(i64) :: msg_len = 0_i64
    integer :: discipline = 0
    integer :: center_id = 0
    integer :: subcenter_id = 0
    integer :: data_type = 255
    integer :: year = 0, month = 0, day = 0, hour = 0, minute = 0, second = 0
    integer :: gdt = -1
    integer :: ni = 0, nj = 0
    integer(i64) :: npts = 0_i64
    real(dp) :: la1 = 0.0_dp, lo1 = 0.0_dp, la2 = 0.0_dp, lo2 = 0.0_dp
    real(dp) :: lad = 0.0_dp, lov = 0.0_dp, latin1 = 0.0_dp, latin2 = 0.0_dp
    real(dp) :: dx_m = 0.0_dp, dy_m = 0.0_dp
    integer :: proj_flag = 0
    integer :: scan_mode = 0
    integer :: pdt = -1
    integer :: param_cat = 0, param_num = 0
    integer :: time_unit = 1, fcst_time = 0
    integer :: level_type = 0
    real(dp) :: level_val = 0.0_dp
    character(len=32) :: short_name = ''
    character(len=24) :: units = ''
    character(len=32) :: level_label = ''
    character(len=24) :: center_name = ''
    character(len=32) :: ref_utc = ''
    integer :: drt = -1
    integer(i64) :: n_coded = 0_i64
    real(sp) :: ref_val = 0.0_sp
    integer :: bin_scale = 0
    integer :: dec_scale = 0
    integer :: nbits = 0
    integer :: orig_type = 0
    ! Template 5.2 / 5.3 fields
    integer :: group_split = 0
    integer :: miss_mgmt = 0
    real(sp) :: miss_pri_f = 0.0_sp
    real(sp) :: miss_sec_f = 0.0_sp
    integer(i64) :: miss_pri_i = 0_i64
    integer(i64) :: miss_sec_i = 0_i64
    integer :: ngroups = 0
    integer :: ref_gw = 0, nbits_gw = 0
    integer :: ref_gl = 0, inc_gl = 0, last_gl = 0, nbits_gl = 0
    integer :: sd_order = 0, sd_octets = 0
    ! Template 5.42 (CCSDS) fields
    integer :: ccsds_flags = 0
    integer :: ccsds_block = 0
    integer :: ccsds_rsi = 0
    ! Section 6 & 7 locations (1-based byte offsets in file)
    integer :: bitmap_ind = 255
    integer(i64) :: sec6_pos = 0_i64
    integer(i64) :: sec6_len = 0_i64
    integer(i64) :: sec7_pos = 0_i64
    integer(i64) :: sec7_len = 0_i64
  end type grib2_msg_t

contains

  !> Fast magic-byte probe: returns .true. if file starts with 'GRIB' and edition == 2.
  logical function grib2_is_grib2_file(path) result(ok)
    character(len=*), intent(in) :: path
    integer :: u, ios
    character(len=1) :: hdr(8)
    ok = .false.
    if (.not. is_safe_file_path(trim(path))) return
    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         status='old', action='read', iostat=ios)
    if (ios /= 0) return
    read(u, iostat=ios) hdr
    close(u, iostat=ios)
    if (ios /= 0) return
    if (hdr(1) == 'G' .and. hdr(2) == 'R' .and. hdr(3) == 'I' .and. hdr(4) == 'B') then
      if (iachar(hdr(8)) == 2) ok = .true.
    end if
  end function grib2_is_grib2_file

  ! ---- Low-level big-endian decoders on byte buffer ----

  pure integer function b_u8(buf, idx) result(v)
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: idx
    v = iachar(buf(idx))
  end function b_u8

  pure integer function b_u16(buf, idx) result(v)
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: idx
    v = iachar(buf(idx)) * 256 + iachar(buf(idx + 1))
  end function b_u16

  pure integer function b_sm16(buf, idx) result(v)
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: idx
    integer :: raw
    raw = b_u16(buf, idx)
    if (raw >= 32768) then
      v = -(raw - 32768)
    else
      v = raw
    end if
  end function b_sm16

  pure integer(i64) function b_u32(buf, idx) result(v)
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: idx
    v = ior(ior(shiftl(int(iachar(buf(idx)), i64), 24), &
                shiftl(int(iachar(buf(idx + 1)), i64), 16)), &
            ior(shiftl(int(iachar(buf(idx + 2)), i64), 8), &
                int(iachar(buf(idx + 3)), i64)))
  end function b_u32

  pure integer(i64) function b_sm32(buf, idx) result(v)
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: idx
    integer(i64) :: raw, mag
    raw = b_u32(buf, idx)
    mag = iand(raw, 2147483647_i64)
    if (btest(raw, 31)) then
      v = -mag
    else
      v = mag
    end if
  end function b_sm32

  pure integer(i64) function b_u64(buf, idx) result(v)
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: idx
    integer(i64) :: hi, lo
    hi = b_u32(buf, idx)
    lo = b_u32(buf, idx + 4)
    if (btest(hi, 31)) then
      v = -1_i64
    else
      v = ior(shiftl(hi, 32), lo)
    end if
  end function b_u64

  pure real(sp) function b_ieee32(buf, idx) result(val)
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: idx
    integer(int32) :: bits
    integer(i64) :: u32
    u32 = b_u32(buf, idx)
    if (u32 >= 2147483648_i64) then
      bits = int(u32 - 4294967296_i64, int32)
    else
      bits = int(u32, int32)
    end if
    val = transfer(bits, 0.0_sp)
  end function b_ieee32

  ! ---- Bit-stream reader over Section 7 byte buffer ----

  pure subroutine br_init(br, nbytes)
    type(bit_reader_t), intent(out) :: br
    integer, intent(in) :: nbytes
    br%nbytes = max(0, nbytes)
    br%bit_pos = 0_i64
    br%total_bits = int(max(0, nbytes), i64) * 8_i64
  end subroutine br_init

  pure subroutine br_align_byte(br)
    type(bit_reader_t), intent(inout) :: br
    integer(i64) :: rem
    rem = mod(br%bit_pos, 8_i64)
    if (rem /= 0_i64) br%bit_pos = br%bit_pos + (8_i64 - rem)
  end subroutine br_align_byte

  pure subroutine br_read_bits(br, buf, nbits, val, ok)
    type(bit_reader_t), intent(inout) :: br
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: nbits
    integer(i64), intent(out) :: val
    logical, intent(out) :: ok
    integer :: rem, byte_idx, bit_off, take, bval, mask

    val = 0_i64
    if (nbits == 0) then
      ok = .true.; return
    end if
    if (nbits < 0 .or. nbits > 32) then
      ok = .false.; return
    end if
    if (br%bit_pos + int(nbits, i64) > br%total_bits) then
      ok = .false.; return
    end if
    rem = nbits
    do while (rem > 0)
      byte_idx = int(br%bit_pos / 8_i64) + 1
      bit_off = int(mod(br%bit_pos, 8_i64))
      take = min(rem, 8 - bit_off)
      bval = iachar(buf(byte_idx))
      mask = ishft(1, take) - 1
      val = ior(shiftl(val, take), int(iand(ishft(bval, -(8 - bit_off - take)), mask), i64))
      br%bit_pos = br%bit_pos + int(take, i64)
      rem = rem - take
    end do
    ok = .true.
  end subroutine br_read_bits

  !> Read one CCSDS Fundamental Sequence (unary: count of 0-bits before a 1-bit).
  !> Enforces max_zeros bound to prevent malicious overlong FS streams.
  pure subroutine br_read_fs(br, buf, max_zeros, val, ok)
    type(bit_reader_t), intent(inout) :: br
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: max_zeros
    integer(i64), intent(out) :: val
    logical, intent(out) :: ok
    integer :: byte_idx, bit_off, bval
    integer(i64) :: z

    val = 0_i64
    z = 0_i64
    do
      if (br%bit_pos >= br%total_bits) then
        ok = .false.; return
      end if
      byte_idx = int(br%bit_pos / 8_i64) + 1
      bit_off = int(mod(br%bit_pos, 8_i64))
      bval = iachar(buf(byte_idx))
      br%bit_pos = br%bit_pos + 1_i64
      if (btest(bval, 7 - bit_off)) then
        val = z
        ok = .true.
        return
      end if
      z = z + 1_i64
      if (z > int(max_zeros, i64)) then
        ok = .false.; return
      end if
    end do
  end subroutine br_read_fs

  ! ---- WMO Center / Parameter / Level lookup helpers ----

  pure subroutine lookup_center_name(cid, name)
    integer, intent(in) :: cid
    character(len=*), intent(out) :: name
    select case (cid)
    case (7);   name = 'NCEP/NOAA'
    case (34);  name = 'JMA'
    case (54);  name = 'CMC'
    case (74);  name = 'UKMO'
    case (78);  name = 'DWD'
    case (85);  name = 'Meteo-France'
    case (98);  name = 'ECMWF'
    case default
      write(name, '(a,i0)') 'center-', cid
    end select
  end subroutine lookup_center_name

  pure subroutine lookup_param_info(disc, cat, num, short_name, units)
    integer, intent(in) :: disc, cat, num
    character(len=*), intent(out) :: short_name, units
    short_name = ''
    units = '1'
    if (disc == 0) then
      select case (cat)
      case (0) ! Temperature
        select case (num)
        case (0);  short_name = 'TMP';   units = 'K'
        case (2);  short_name = 'POT';   units = 'K'
        case (6);  short_name = 'DPT';   units = 'K'
        case (17); short_name = 'SKT';   units = 'K'
        end select
      case (1) ! Moisture
        select case (num)
        case (0);  short_name = 'SPFH';  units = 'kg/kg'
        case (1);  short_name = 'RH';    units = '%'
        case (3);  short_name = 'PWAT';  units = 'kg/m^2'
        case (7);  short_name = 'PRATE'; units = 'kg/m^2/s'
        case (8);  short_name = 'APCP';  units = 'kg/m^2'
        case (11); short_name = 'SNOD';  units = 'm'
        case (19); short_name = 'PTYPE'; units = 'code'
        case (52); short_name = 'TP';    units = 'kg/m^2'
        case (192); short_name = 'CRAIN'; units = 'code'
        case (193); short_name = 'TP';    units = 'm'
        end select
      case (2) ! Momentum
        select case (num)
        case (2);  short_name = 'UGRD';  units = 'm/s'
        case (3);  short_name = 'VGRD';  units = 'm/s'
        case (8);  short_name = 'VVEL';  units = 'Pa/s'
        case (10); short_name = 'ABSV';  units = '1/s'
        case (22); short_name = 'GUST';  units = 'm/s'
        case (38); short_name = 'EWSS';  units = 'N/m^2*s'
        case (39); short_name = 'NSSS';  units = 'N/m^2*s'
        case (62); short_name = 'EWSS';  units = 'N/m^2*s'
        end select
      case (3) ! Mass
        select case (num)
        case (0);  short_name = 'PRES';  units = 'Pa'
        case (1);  short_name = 'PRMSL'; units = 'Pa'
        case (4);  short_name = 'GP';    units = 'm^2/s^2'
        case (5);  short_name = 'HGT';   units = 'gpm'
        case (192); short_name = 'MSLET'; units = 'Pa'
        end select
      case (6) ! Cloud
        select case (num)
        case (1);  short_name = 'TCDC';  units = '%'
        end select
      case (7) ! Stability
        select case (num)
        case (6);  short_name = 'CAPE';  units = 'J/kg'
        case (7);  short_name = 'CIN';   units = 'J/kg'
        end select
      case (16) ! Forecast Radar Imagery (NCEP / HRRR)
        select case (num)
        case (195); short_name = 'REFD'; units = 'dBZ'
        case (196); short_name = 'REFC'; units = 'dBZ'
        end select
      end select
    else if (disc == 2) then
      if (cat == 0 .and. num == 0) then
        short_name = 'LSM'; units = '1'
      else if (cat == 0 .and. num == 2) then
        short_name = 'TSOIL'; units = 'K'
      end if
    else if (disc == 10) then
      if (cat == 0 .and. num == 3) then
        short_name = 'SWH'; units = 'm'
      else if (cat == 3 .and. num == 0) then
        short_name = 'SST'; units = 'K'
      end if
    end if
    if (len_trim(short_name) == 0) then
      write(short_name, '(a,i0,a,i0,a,i0)') 'd', disc, '_c', cat, '_n', num
    end if
  end subroutine lookup_param_info

  pure subroutine format_level_label(ltype, lval, label)
    integer, intent(in) :: ltype
    real(dp), intent(in) :: lval
    character(len=*), intent(out) :: label
    select case (ltype)
    case (1);   label = 'sfc'
    case (100)
      write(label, '(i0,a)') nint(lval * 0.01_dp), 'hPa'
    case (101); label = 'msl'
    case (103)
      write(label, '(i0,a)') nint(lval), 'm'
    case (10);  label = 'col'
    case (200); label = 'atm'
    case default
      write(label, '(a,i0)') 'lev', ltype
    end select
  end subroutine format_level_label

  pure integer function days_in_month_greg(y, m) result(d)
    integer, intent(in) :: y, m
    logical :: leap
    select case (m)
    case (1, 3, 5, 7, 8, 10, 12); d = 31
    case (4, 6, 9, 11);           d = 30
    case (2)
      leap = (mod(y, 4) == 0 .and. (mod(y, 100) /= 0 .or. mod(y, 400) == 0))
      d = merge(29, 28, leap)
    case default
      d = 30
    end select
  end function days_in_month_greg

  !> Compute ISO-8601 valid UTC string from Section 1 reference time + Section 4 forecast step.
  pure subroutine format_valid_utc(yr0, mo0, dy0, hr0, mi0, sc0, tunit, fstep, out_utc)
    integer, intent(in) :: yr0, mo0, dy0, hr0, mi0, sc0, tunit, fstep
    character(len=*), intent(out) :: out_utc
    integer(i64) :: add_sec, tot_sec, d_add
    integer :: y, mo, dy, hr, mi, sc, dim_m

    add_sec = 0_i64
    if (fstep > 0) then
      select case (tunit)
      case (0);  add_sec = int(fstep, i64) * 60_i64       ! minutes
      case (1);  add_sec = int(fstep, i64) * 3600_i64     ! hours
      case (2);  add_sec = int(fstep, i64) * 86400_i64    ! days
      case (10); add_sec = int(fstep, i64) * 10800_i64    ! 3 hours
      case (11); add_sec = int(fstep, i64) * 21600_i64    ! 6 hours
      case (12); add_sec = int(fstep, i64) * 43200_i64    ! 12 hours
      case (13); add_sec = int(fstep, i64)                ! seconds
      case default; add_sec = 0_i64
      end select
    end if
    y = min(9999, max(1, yr0)); mo = min(12, max(1, mo0)); dy = min(31, max(1, dy0))
    hr = min(23, max(0, hr0)); mi = min(59, max(0, mi0)); sc = min(59, max(0, sc0))
    if (add_sec > 0_i64 .and. add_sec < 315360000_i64) then
      tot_sec = int(hr, i64) * 3600_i64 + int(mi, i64) * 60_i64 + int(sc, i64) + add_sec
      d_add = tot_sec / 86400_i64
      tot_sec = mod(tot_sec, 86400_i64)
      hr = int(tot_sec / 3600_i64)
      mi = int(mod(tot_sec, 3600_i64) / 60_i64)
      sc = int(mod(tot_sec, 60_i64))
      do while (d_add > 0_i64 .and. y < 9999)
        dim_m = days_in_month_greg(y, mo)
        if (dy + int(d_add) <= dim_m) then
          dy = dy + int(d_add)
          d_add = 0_i64
        else
          d_add = d_add - int(dim_m - dy + 1, i64)
          dy = 1
          mo = mo + 1
          if (mo > 12) then
            mo = 1; y = y + 1
          end if
        end if
      end do
    end if
    write(out_utc, '(i4.4,a,i2.2,a,i2.2,a,i2.2,a,i2.2,a,i2.2,a)') &
         y, '-', mo, '-', dy, 'T', hr, ':', mi, ':', sc, 'Z'
  end subroutine format_valid_utc

  pure logical function is_global_0_360_grid(m) result(roll)
    type(grib2_msg_t), intent(in) :: m
    real(dp) :: di
    roll = .false.
    if (m%gdt /= 0 .or. m%ni < 4 .or. mod(m%ni, 2) /= 0) return
    if (btest(m%scan_mode, 7)) return
    if (abs(m%lo1) < 1.0e-3_dp .and. m%lo2 > 180.0_dp .and. m%lo2 <= 360.0_dp) then
      di = (m%lo2 - m%lo1) / real(m%ni - 1, dp)
      if (m%lo2 + di >= 359.0_dp) roll = .true.
    end if
  end function is_global_0_360_grid

  !> Spherical Snyder (1987) Lambert Conformal Conic (GDT 3.30) bounding box from
  !> corners and edge midpoints. Guards degenerate angles and returns ok=.false. if invalid.
  pure subroutine lambert_bbox_deg(m, lat_lo, lat_hi, lon_lo, lon_hi, ok)
    type(grib2_msg_t), intent(in) :: m
    real(dp), intent(out) :: lat_lo, lat_hi, lon_lo, lon_hi
    logical, intent(out) :: ok
    real(dp), parameter :: PI = 3.14159265358979323846_dp
    real(dp), parameter :: D2R = PI / 180.0_dp, R2D = 180.0_dp / PI
    real(dp), parameter :: R_EARTH = 6371229.0_dp
    real(dp) :: l1, l2, la1_r, lo1_r, lov_r, n_c, f_c, rho1, dlon1, x0, y0
    real(dp) :: sgn_i, sgn_j, x, y, rho, lat_p, lon_p, t1, t2, term
    real(dp) :: ix_s(8), iy_s(8)
    integer :: k

    ok = .false.
    lat_lo = 90.0_dp; lat_hi = -90.0_dp
    lon_lo = 180.0_dp; lon_hi = -180.0_dp
    if (m%gdt /= 30 .or. m%ni < 2 .or. m%nj < 2) return
    if (m%dx_m <= 0.0_dp .or. m%dy_m <= 0.0_dp) return
    if (abs(m%latin1) > 89.5_dp .or. abs(m%latin2) > 89.5_dp .or. abs(m%la1) > 89.5_dp) return

    l1 = m%latin1 * D2R; l2 = m%latin2 * D2R
    la1_r = m%la1 * D2R; lo1_r = m%lo1 * D2R; lov_r = m%lov * D2R
    if (abs(l1 - l2) < 1.0e-7_dp) then
      n_c = sin(l1)
    else
      t1 = tan(0.25_dp * PI + 0.5_dp * l1)
      t2 = tan(0.25_dp * PI + 0.5_dp * l2)
      if (t1 <= 0.0_dp .or. t2 <= 0.0_dp) return
      if (abs(log(t2 / t1)) < 1.0e-9_dp) return
      n_c = log(cos(l1) / cos(l2)) / log(t2 / t1)
    end if
    if (abs(n_c) < 1.0e-6_dp) return
    t1 = tan(0.25_dp * PI + 0.5_dp * l1)
    t2 = tan(0.25_dp * PI + 0.5_dp * la1_r)
    if (t1 <= 0.0_dp .or. t2 <= 0.0_dp) return
    f_c = cos(l1) * (t1 ** n_c) / n_c
    rho1 = R_EARTH * f_c / (t2 ** n_c)
    dlon1 = modulo((lo1_r - lov_r) + PI, 2.0_dp * PI) - PI
    x0 = rho1 * sin(n_c * dlon1)
    y0 = -rho1 * cos(n_c * dlon1)

    sgn_i = merge(-1.0_dp, 1.0_dp, btest(m%scan_mode, 7))
    sgn_j = merge(1.0_dp, -1.0_dp, btest(m%scan_mode, 6))
    ix_s = [0.0_dp, real(m%ni - 1, dp), 0.0_dp, real(m%ni - 1, dp), &
            0.5_dp * real(m%ni - 1, dp), 0.5_dp * real(m%ni - 1, dp), 0.0_dp, real(m%ni - 1, dp)]
    iy_s = [0.0_dp, 0.0_dp, real(m%nj - 1, dp), real(m%nj - 1, dp), &
            0.0_dp, real(m%nj - 1, dp), 0.5_dp * real(m%nj - 1, dp), 0.5_dp * real(m%nj - 1, dp)]

    do k = 1, 8
      x = x0 + sgn_i * ix_s(k) * m%dx_m
      y = y0 + sgn_j * iy_s(k) * m%dy_m
      rho = sqrt(x * x + y * y)
      if (n_c < 0.0_dp) rho = -rho
      if (abs(rho) < 1.0e-3_dp) return
      term = (R_EARTH * f_c) / rho
      if (term <= 0.0_dp) return
      lat_p = (2.0_dp * atan(term ** (1.0_dp / n_c)) - 0.5_dp * PI) * R2D
      if (n_c > 0.0_dp) then
        lon_p = (lov_r + atan2(x, -y) / n_c) * R2D
      else
        lon_p = (lov_r + atan2(-x, y) / n_c) * R2D
      end if
      lon_p = modulo(lon_p + 180.0_dp, 360.0_dp) - 180.0_dp
      if (.not. ieee_is_finite(lat_p) .or. .not. ieee_is_finite(lon_p)) return
      if (lat_p < lat_lo) lat_lo = lat_p
      if (lat_p > lat_hi) lat_hi = lat_p
      if (lon_p < lon_lo) lon_lo = lon_p
      if (lon_p > lon_hi) lon_hi = lon_p
    end do
    ok = (lat_hi > lat_lo .and. lon_hi > lon_lo)
  end subroutine lambert_bbox_deg

  pure function to_upper_ascii(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: i, ic
    out = s
    do i = 1, len(s)
      ic = iachar(s(i:i))
      if (ic >= iachar('a') .and. ic <= iachar('z')) out(i:i) = achar(ic - 32)
    end do
  end function to_upper_ascii

  pure function grib2_json_escape(s) result(out)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: out, tmp
    integer :: i, n, ic, m
    n = len_trim(s)
    allocate(character(len=max(1, 2 * n)) :: tmp)
    m = 0
    do i = 1, n
      ic = iachar(s(i:i))
      if (s(i:i) == '"' .or. s(i:i) == '\') then
        tmp(m + 1:m + 1) = '\'; tmp(m + 2:m + 2) = s(i:i); m = m + 2
      else if (ic >= 32 .and. ic <= 126) then
        m = m + 1; tmp(m:m) = s(i:i)
      else
        m = m + 1; tmp(m:m) = ' '
      end if
    end do
    if (m > 0) then; out = tmp(1:m); else; out = ''; end if
  end function grib2_json_escape

  ! ---- GRIB2 multi-message scanner (headers + offsets only, O(1) memory per message) ----

  subroutine grib2_scan_messages(path, msgs, nmsgs, st)
    character(len=*), intent(in) :: path
    type(grib2_msg_t), allocatable, intent(out) :: msgs(:)
    integer, intent(out) :: nmsgs
    type(status_t), intent(out) :: st
    type(grib2_msg_t), allocatable :: tmp(:)
    type(grib2_msg_t) :: cur
    integer :: u, ios, cios, sec_num, edition
    integer(i64) :: fsize, pos, msg_end, sec_len, sec_start, next_pos
    integer(i64) :: basic_ang, sub_div, lscaled, u32_a, u32_b, u32_c
    integer :: lscale
    real(dp) :: ang_scale
    character(len=1) :: s0(16), shdr(5), s8(4)
    character(len=1), allocatable :: sbuf(:)
    logical :: has_s1, has_s3, has_s4, has_s5, has_s6, has_s7, found_end

    nmsgs = 0
    st = status_ok()
    if (.not. is_safe_file_path(trim(path))) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: unsafe file path'); return
    end if

    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'grib2_read: cannot open file: ' // trim(path)); return
    end if
    inquire(unit=u, size=fsize, iostat=ios)
    if (ios /= 0 .or. fsize < 20_i64) then
      close(u, iostat=cios)
      st = status_fail(STAT_IO_ERROR, 'grib2_read: file too small to contain a GRIB2 message'); return
    end if

    allocate(tmp(GRIB2_MAX_MSGS))
    pos = 1_i64
    do while (pos + 15_i64 <= fsize)
      read(u, pos=pos, iostat=ios) s0
      if (ios /= 0) then
        close(u, iostat=cios)
        st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Section 0 header'); return
      end if
      if (s0(1) /= 'G' .or. s0(2) /= 'R' .or. s0(3) /= 'I' .or. s0(4) /= 'B') then
        if (nmsgs > 0) exit
        close(u, iostat=cios)
        st = status_fail(STAT_INVALID_ARG, 'grib2_read: missing GRIB magic header'); return
      end if
      edition = b_u8(s0, 8)
      if (edition /= 2) then
        close(u, iostat=cios)
        st = status_fail(STAT_INVALID_ARG, 'grib2_read: unsupported GRIB edition (expected GRIB2)'); return
      end if

      cur = grib2_msg_t()
      cur%msg_offset = pos
      cur%discipline = b_u8(s0, 7)
      cur%msg_len = b_u64(s0, 9)
      if (cur%msg_len < 20_i64 .or. cur%msg_len > fsize - pos + 1_i64 .or. &
          cur%msg_len > GRIB2_MAX_SEC_BYTES * 4_i64) then
        close(u, iostat=cios)
        st = status_fail(STAT_IO_ERROR, 'grib2_read: invalid or truncated Section 0 message length'); return
      end if
      msg_end = pos + cur%msg_len - 1_i64

      has_s1 = .false.; has_s3 = .false.; has_s4 = .false.
      has_s5 = .false.; has_s6 = .false.; has_s7 = .false.; found_end = .false.

      sec_start = pos + 16_i64
      do while (sec_start <= msg_end)
        if (sec_start + 3_i64 > msg_end) then
          close(u, iostat=cios)
          st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated section header before Section 8'); return
        end if
        read(u, pos=sec_start, iostat=ios) s8
        if (ios /= 0) then
          close(u, iostat=cios)
          st = status_fail(STAT_IO_ERROR, 'grib2_read: unexpected EOF while scanning sections'); return
        end if
        if (s8(1) == '7' .and. s8(2) == '7' .and. s8(3) == '7' .and. s8(4) == '7') then
          found_end = .true.
          exit
        end if
        if (sec_start + 4_i64 > msg_end) then
          close(u, iostat=cios)
          st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated 5-byte section header'); return
        end if
        read(u, pos=sec_start, iostat=ios) shdr
        if (ios /= 0) then
          close(u, iostat=cios)
          st = status_fail(STAT_IO_ERROR, 'grib2_read: failed reading section header'); return
        end if
        sec_len = b_u32(shdr, 1)
        sec_num = b_u8(shdr, 5)
        if (sec_len < 5_i64 .or. sec_len > GRIB2_MAX_SEC_BYTES .or. &
            sec_start + sec_len - 1_i64 > msg_end) then
          close(u, iostat=cios)
          st = status_fail(STAT_IO_ERROR, 'grib2_read: invalid or out-of-bounds section length'); return
        end if
        next_pos = sec_start + sec_len

        select case (sec_num)
        case (1)
          if (sec_len < 21_i64) then
            close(u, iostat=cios)
            st = status_fail(STAT_IO_ERROR, 'grib2_read: Section 1 shorter than 21 bytes'); return
          end if
          if (allocated(sbuf)) deallocate(sbuf)
          allocate(sbuf(int(sec_len)))
          read(u, pos=sec_start, iostat=ios) sbuf
          if (ios /= 0) then
            close(u, iostat=cios)
            st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Section 1'); return
          end if
          cur%center_id = b_u16(sbuf, 6)
          cur%subcenter_id = b_u16(sbuf, 8)
          cur%year   = min(9999, max(0, b_u16(sbuf, 13)))
          cur%month  = min(99, max(0, b_u8(sbuf, 15)))
          cur%day    = min(99, max(0, b_u8(sbuf, 16)))
          cur%hour   = min(99, max(0, b_u8(sbuf, 17)))
          cur%minute = min(99, max(0, b_u8(sbuf, 18)))
          cur%second = min(99, max(0, b_u8(sbuf, 19)))
          cur%data_type = b_u8(sbuf, 21)
          call lookup_center_name(cur%center_id, cur%center_name)
          write(cur%ref_utc, '(i4.4,a,i2.2,a,i2.2,a,i2.2,a,i2.2,a,i2.2,a)') &
               cur%year, '-', cur%month, '-', cur%day, 'T', &
               cur%hour, ':', cur%minute, ':', cur%second, 'Z'
          has_s1 = .true.

        case (2)
          ! Local use section: skip

        case (3)
          if (sec_len < 14_i64) then
            close(u, iostat=cios)
            st = status_fail(STAT_IO_ERROR, 'grib2_read: Section 3 shorter than 14 bytes'); return
          end if
          if (allocated(sbuf)) deallocate(sbuf)
          allocate(sbuf(int(sec_len)))
          read(u, pos=sec_start, iostat=ios) sbuf
          if (ios /= 0) then
            close(u, iostat=cios)
            st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Section 3'); return
          end if
          cur%npts = b_u32(sbuf, 7)
          cur%gdt = b_u16(sbuf, 13)
          if (cur%gdt == 0) then
            if (sec_len < 72_i64) then
              close(u, iostat=cios)
              st = status_fail(STAT_IO_ERROR, 'grib2_read: Template 3.0 shorter than 72 bytes'); return
            end if
            u32_a = b_u32(sbuf, 31)
            u32_b = b_u32(sbuf, 35)
            if (u32_a < 1_i64 .or. u32_b < 1_i64 .or. &
                u32_a > int(SCENE_MAX_DIM, i64) .or. u32_b > int(SCENE_MAX_DIM, i64)) then
              close(u, iostat=cios)
              st = status_fail(STAT_INVALID_ARG, 'grib2_read: grid dimensions out of range'); return
            end if
            cur%ni = int(u32_a)
            cur%nj = int(u32_b)
            basic_ang = b_u32(sbuf, 39)
            sub_div   = b_u32(sbuf, 43)
            if (basic_ang > 0_i64 .and. sub_div > 0_i64 .and. sub_div /= 4294967295_i64) then
              ang_scale = real(basic_ang, dp) / real(sub_div, dp)
            else
              ang_scale = 1.0e-6_dp
            end if
            cur%la1 = real(b_sm32(sbuf, 47), dp) * ang_scale
            cur%lo1 = real(b_sm32(sbuf, 51), dp) * ang_scale
            cur%la2 = real(b_sm32(sbuf, 56), dp) * ang_scale
            cur%lo2 = real(b_sm32(sbuf, 60), dp) * ang_scale
            cur%scan_mode = b_u8(sbuf, 72)
          else if (cur%gdt == 30) then
            ! Grid Definition Template 3.30: Lambert Conformal (NOAA HRRR / NAM / RAP)
            if (sec_len < 81_i64) then
              close(u, iostat=cios)
              st = status_fail(STAT_IO_ERROR, 'grib2_read: Template 3.30 shorter than 81 bytes'); return
            end if
            u32_a = b_u32(sbuf, 31)
            u32_b = b_u32(sbuf, 35)
            if (u32_a < 1_i64 .or. u32_b < 1_i64 .or. &
                u32_a > int(SCENE_MAX_DIM, i64) .or. u32_b > int(SCENE_MAX_DIM, i64)) then
              close(u, iostat=cios)
              st = status_fail(STAT_INVALID_ARG, 'grib2_read: Lambert grid dimensions out of range'); return
            end if
            cur%ni = int(u32_a)
            cur%nj = int(u32_b)
            cur%la1 = real(b_sm32(sbuf, 39), dp) * 1.0e-6_dp
            cur%lo1 = real(b_sm32(sbuf, 43), dp) * 1.0e-6_dp
            cur%lad = real(b_sm32(sbuf, 48), dp) * 1.0e-6_dp
            cur%lov = real(b_sm32(sbuf, 52), dp) * 1.0e-6_dp
            cur%dx_m = real(b_u32(sbuf, 56), dp) * 1.0e-3_dp
            cur%dy_m = real(b_u32(sbuf, 60), dp) * 1.0e-3_dp
            cur%proj_flag = b_u8(sbuf, 64)
            cur%scan_mode = b_u8(sbuf, 65)
            cur%latin1 = real(b_sm32(sbuf, 66), dp) * 1.0e-6_dp
            cur%latin2 = real(b_sm32(sbuf, 70), dp) * 1.0e-6_dp
          end if
          has_s3 = .true.

        case (4)
          if (sec_len < 28_i64) then
            close(u, iostat=cios)
            st = status_fail(STAT_IO_ERROR, 'grib2_read: Section 4 shorter than 28 bytes'); return
          end if
          if (allocated(sbuf)) deallocate(sbuf)
          allocate(sbuf(int(sec_len)))
          read(u, pos=sec_start, iostat=ios) sbuf
          if (ios /= 0) then
            close(u, iostat=cios)
            st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Section 4'); return
          end if
          cur%pdt = b_u16(sbuf, 8)
          cur%param_cat = b_u8(sbuf, 10)
          cur%param_num = b_u8(sbuf, 11)
          cur%time_unit = b_u8(sbuf, 18)
          cur%fcst_time = int(b_sm32(sbuf, 19))
          cur%level_type = b_u8(sbuf, 23)
          lscale = b_u8(sbuf, 24)
          if (lscale == 255) then
            lscale = 0
          else if (lscale >= 128) then
            lscale = -(lscale - 128)
          end if
          lscaled = b_u32(sbuf, 25)
          if (lscaled == 4294967295_i64) then
            cur%level_val = 0.0_dp
          else
            lscaled = b_sm32(sbuf, 25)
            if (abs(lscale) <= 12) then
              cur%level_val = real(lscaled, dp) * (10.0_dp ** (-lscale))
            else
              cur%level_val = 0.0_dp
            end if
          end if
          call lookup_param_info(cur%discipline, cur%param_cat, cur%param_num, &
               cur%short_name, cur%units)
          call format_level_label(cur%level_type, cur%level_val, cur%level_label)
          has_s4 = .true.

        case (5)
          if (sec_len < 21_i64) then
            close(u, iostat=cios)
            st = status_fail(STAT_IO_ERROR, 'grib2_read: Section 5 shorter than 21 bytes'); return
          end if
          if (allocated(sbuf)) deallocate(sbuf)
          allocate(sbuf(int(sec_len)))
          read(u, pos=sec_start, iostat=ios) sbuf
          if (ios /= 0) then
            close(u, iostat=cios)
            st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Section 5'); return
          end if
          cur%n_coded   = b_u32(sbuf, 6)
          cur%drt       = b_u16(sbuf, 10)
          cur%ref_val   = b_ieee32(sbuf, 12)
          cur%bin_scale = b_sm16(sbuf, 16)
          cur%dec_scale = b_sm16(sbuf, 18)
          cur%nbits     = b_u8(sbuf, 20)
          cur%orig_type = b_u8(sbuf, 21)
          if (cur%drt == 2 .or. cur%drt == 3) then
            if (sec_len < 47_i64) then
              close(u, iostat=cios)
              st = status_fail(STAT_IO_ERROR, 'grib2_read: Template 5.2/5.3 shorter than 47 bytes'); return
            end if
            cur%group_split = b_u8(sbuf, 22)
            cur%miss_mgmt   = b_u8(sbuf, 23)
            cur%miss_pri_f  = b_ieee32(sbuf, 24)
            cur%miss_sec_f  = b_ieee32(sbuf, 28)
            cur%miss_pri_i  = b_u32(sbuf, 24)
            cur%miss_sec_i  = b_u32(sbuf, 28)
            u32_a = b_u32(sbuf, 32)
            u32_b = b_u32(sbuf, 38)
            u32_c = b_u32(sbuf, 43)
            if (u32_a > GRIB2_MAX_ELEMS .or. u32_b > GRIB2_MAX_ELEMS .or. u32_c > GRIB2_MAX_ELEMS) then
              close(u, iostat=cios)
              st = status_fail(STAT_INVALID_ARG, 'grib2_read: Template 5.2/5.3 group descriptor out of range'); return
            end if
            cur%ngroups     = int(u32_a)
            cur%ref_gw      = b_u8(sbuf, 36)
            cur%nbits_gw    = b_u8(sbuf, 37)
            cur%ref_gl      = int(u32_b)
            cur%inc_gl      = b_u8(sbuf, 42)
            cur%last_gl     = int(u32_c)
            cur%nbits_gl    = b_u8(sbuf, 47)
            if (cur%drt == 3) then
              if (sec_len < 49_i64) then
                close(u, iostat=cios)
                st = status_fail(STAT_IO_ERROR, 'grib2_read: Template 5.3 shorter than 49 bytes'); return
              end if
              cur%sd_order  = b_u8(sbuf, 48)
              cur%sd_octets = b_u8(sbuf, 49)
            end if
          else if (cur%drt == 42) then
            if (sec_len < 25_i64) then
              close(u, iostat=cios)
              st = status_fail(STAT_IO_ERROR, 'grib2_read: Template 5.42 shorter than 25 bytes'); return
            end if
            cur%ccsds_flags = b_u8(sbuf, 22)
            cur%ccsds_block = b_u8(sbuf, 23)
            cur%ccsds_rsi   = b_u16(sbuf, 24)
          end if
          has_s5 = .true.

        case (6)
          if (sec_len < 6_i64) then
            close(u, iostat=cios)
            st = status_fail(STAT_IO_ERROR, 'grib2_read: Section 6 shorter than 6 bytes'); return
          end if
          if (allocated(sbuf)) deallocate(sbuf)
          allocate(sbuf(6))
          read(u, pos=sec_start, iostat=ios) sbuf
          if (ios /= 0) then
            close(u, iostat=cios)
            st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Section 6'); return
          end if
          cur%bitmap_ind = b_u8(sbuf, 6)
          cur%sec6_pos = sec_start + 6_i64
          cur%sec6_len = sec_len - 6_i64
          has_s6 = .true.

        case (7)
          cur%sec7_pos = sec_start + 5_i64
          cur%sec7_len = sec_len - 5_i64
          has_s7 = .true.

        case default
          close(u, iostat=cios)
          st = status_fail(STAT_IO_ERROR, 'grib2_read: unexpected section number'); return
        end select

        sec_start = next_pos
      end do

      if (.not. (found_end .and. has_s1 .and. has_s3 .and. has_s4 .and. has_s5 .and. has_s6 .and. has_s7)) then
        close(u, iostat=cios)
        st = status_fail(STAT_IO_ERROR, 'grib2_read: incomplete GRIB2 message (missing required sections or 7777)'); return
      end if

      if (nmsgs < GRIB2_MAX_MSGS) then
        nmsgs = nmsgs + 1
        tmp(nmsgs) = cur
      end if
      pos = pos + cur%msg_len
    end do
    close(u, iostat=cios)

    if (nmsgs == 0) then
      st = status_fail(STAT_IO_ERROR, 'grib2_read: no valid GRIB2 messages found'); return
    end if
    allocate(msgs(nmsgs))
    msgs = tmp(1:nmsgs)
  end subroutine grib2_scan_messages

  ! ---- Template 5.0 (Simple Packing) ----

  subroutine decode_t50(payload, nbytes, m, vals, st)
    character(len=1), intent(in) :: payload(:)
    integer, intent(in) :: nbytes
    type(grib2_msg_t), intent(in) :: m
    real(sp), intent(out) :: vals(:)
    type(status_t), intent(out) :: st
    type(bit_reader_t) :: br
    integer(i64) :: i, raw
    real(dp) :: ref_d, bfac, dfac, v
    logical :: ok

    st = status_ok()
    if (m%nbits < 0 .or. m%nbits > 32) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: invalid Template 5.0 bit width'); return
    end if
    if (abs(m%bin_scale) > 120 .or. abs(m%dec_scale) > 35) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: out-of-range scale factor'); return
    end if
    if (.not. ieee_is_finite(m%ref_val)) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: non-finite reference value'); return
    end if
    ref_d = real(m%ref_val, dp)
    bfac = 2.0_dp ** m%bin_scale
    dfac = 10.0_dp ** (-m%dec_scale)

    if (m%nbits == 0) then
      v = ref_d * dfac
      if (.not. ieee_is_finite(v) .or. abs(v) > real(huge(1.0_sp), dp)) then
        vals(1:m%n_coded) = GRIB2_NODATA
      else
        vals(1:m%n_coded) = real(v, sp)
      end if
      return
    end if
    call br_init(br, nbytes)
    do i = 1_i64, m%n_coded
      call br_read_bits(br, payload, m%nbits, raw, ok)
      if (.not. ok) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Template 5.0 bitstream'); return
      end if
      v = (ref_d + real(raw, dp) * bfac) * dfac
      if (.not. ieee_is_finite(v) .or. abs(v) > real(huge(1.0_sp), dp)) then
        vals(i) = GRIB2_NODATA
      else
        vals(i) = real(v, sp)
      end if
    end do
  end subroutine decode_t50

  ! ---- Template 5.2 / 5.3 (Complex Packing & Spatial Differencing) ----

  subroutine decode_t52_t53(payload, nbytes, m, vals, is_miss, st)
    character(len=1), intent(in) :: payload(:)
    integer, intent(in) :: nbytes
    type(grib2_msg_t), intent(in) :: m
    real(sp), intent(out) :: vals(:)
    logical, intent(out) :: is_miss(:)
    type(status_t), intent(out) :: st
    type(bit_reader_t) :: br
    integer(i64), allocatable :: gref(:), ivals(:)
    integer, allocatable :: gwid(:), glen(:)
    integer(i64) :: h1, h2, hmin, raw, mask_pri, mask_sec, tot_len, idx, k
    integer(i64) :: prev1, prev2, cur_v, gw64, gl64
    integer :: g, ng, sd_bits, n_nonmiss
    real(dp) :: ref_d, bfac, dfac, v
    logical :: ok, miss_flag

    st = status_ok()
    is_miss = .false.
    if (m%nbits < 0 .or. m%nbits > 32 .or. m%nbits_gw < 0 .or. m%nbits_gw > 32 .or. &
        m%nbits_gl < 0 .or. m%nbits_gl > 32) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: invalid Template 5.2/5.3 bit width'); return
    end if
    if (abs(m%bin_scale) > 120 .or. abs(m%dec_scale) > 35) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: out-of-range scale factor'); return
    end if
    if (.not. ieee_is_finite(m%ref_val)) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: non-finite reference value'); return
    end if
    ref_d = real(m%ref_val, dp)
    bfac = 2.0_dp ** m%bin_scale
    dfac = 10.0_dp ** (-m%dec_scale)

    ng = m%ngroups
    if (ng == 0) then
      if (m%n_coded == 0_i64) return
      v = ref_d * dfac
      vals(1:m%n_coded) = merge(real(v, sp), GRIB2_NODATA, &
           ieee_is_finite(v) .and. abs(v) <= real(huge(1.0_sp), dp))
      return
    end if
    if (ng < 0 .or. int(ng, i64) > m%n_coded) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: invalid group count in Template 5.2/5.3'); return
    end if

    call br_init(br, nbytes)
    h1 = 0_i64; h2 = 0_i64; hmin = 0_i64
    if (m%drt == 3 .and. m%sd_order > 0) then
      if (m%sd_order > 2 .or. m%sd_octets < 1 .or. m%sd_octets > 4) then
        st = status_fail(STAT_INVALID_ARG, 'grib2_read: unsupported spatial differencing order/octets'); return
      end if
      sd_bits = 8 * m%sd_octets
      call br_read_bits(br, payload, sd_bits, h1, ok)
      if (.not. ok) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Template 5.3 descriptor h1'); return
      end if
      if (m%sd_order == 2) then
        call br_read_bits(br, payload, sd_bits, h2, ok)
        if (.not. ok) then
          st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Template 5.3 descriptor h2'); return
        end if
      end if
      call br_read_bits(br, payload, sd_bits, raw, ok)
      if (.not. ok) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Template 5.3 descriptor hmin'); return
      end if
      ! Sign-magnitude MSB for overall minimum hmin
      if (btest(raw, sd_bits - 1)) then
        hmin = -ibclr(raw, sd_bits - 1)
      else
        hmin = raw
      end if
    end if

    allocate(gref(ng), gwid(ng), glen(ng), ivals(m%n_coded))

    ! 1. Group reference values (ng * nbits bits, then byte-aligned)
    do g = 1, ng
      call br_read_bits(br, payload, m%nbits, gref(g), ok)
      if (.not. ok) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated group references'); return
      end if
    end do
    call br_align_byte(br)

    ! 2. Group widths (ng * nbits_gw bits + ref_gw, then byte-aligned)
    do g = 1, ng
      call br_read_bits(br, payload, m%nbits_gw, raw, ok)
      if (.not. ok) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated group widths'); return
      end if
      gw64 = int(m%ref_gw, i64) + raw
      if (gw64 < 0_i64 .or. gw64 > 32_i64) then
        st = status_fail(STAT_INVALID_ARG, 'grib2_read: decoded group width exceeds 32 bits'); return
      end if
      gwid(g) = int(gw64)
    end do
    call br_align_byte(br)

    ! 3. Group lengths (ng * nbits_gl bits, last overridden by last_gl, then byte-aligned)
    tot_len = 0_i64
    do g = 1, ng
      call br_read_bits(br, payload, m%nbits_gl, raw, ok)
      if (.not. ok) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated group lengths'); return
      end if
      if (g < ng) then
        gl64 = int(m%ref_gl, i64) + raw * int(m%inc_gl, i64)
      else
        gl64 = int(m%last_gl, i64)
      end if
      if (gl64 < 0_i64 .or. gl64 > m%n_coded) then
        st = status_fail(STAT_INVALID_ARG, 'grib2_read: decoded group length out of range'); return
      end if
      glen(g) = int(gl64)
      tot_len = tot_len + gl64
      if (tot_len > m%n_coded) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: sum of group lengths exceeds n_coded'); return
      end if
    end do
    call br_align_byte(br)
    if (tot_len /= m%n_coded) then
      st = status_fail(STAT_IO_ERROR, 'grib2_read: sum of group lengths does not match n_coded'); return
    end if

    ! 4. Unpack group values
    idx = 0_i64
    do g = 1, ng
      if (gwid(g) == 0) then
        miss_flag = .false.
        if (m%miss_mgmt >= 1 .and. m%nbits > 0) then
          mask_pri = shiftl(1_i64, m%nbits) - 1_i64
          mask_sec = mask_pri - 1_i64
          if (gref(g) == mask_pri .or. (m%miss_mgmt == 2 .and. gref(g) == mask_sec)) miss_flag = .true.
        end if
        do k = 1_i64, int(glen(g), i64)
          idx = idx + 1_i64
          ivals(idx) = gref(g)
          is_miss(idx) = miss_flag
        end do
      else
        mask_pri = shiftl(1_i64, gwid(g)) - 1_i64
        mask_sec = mask_pri - 1_i64
        do k = 1_i64, int(glen(g), i64)
          call br_read_bits(br, payload, gwid(g), raw, ok)
          if (.not. ok) then
            st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated packed group data'); return
          end if
          idx = idx + 1_i64
          if (m%miss_mgmt >= 1 .and. raw == mask_pri) then
            is_miss(idx) = .true.; ivals(idx) = 0_i64
          else if (m%miss_mgmt == 2 .and. raw == mask_sec) then
            is_miss(idx) = .true.; ivals(idx) = 0_i64
          else
            ivals(idx) = gref(g) + raw
          end if
        end do
      end if
    end do

    ! 5. Undo spatial differencing (Template 5.3) over non-missing samples
    if (m%drt == 3 .and. m%sd_order == 1) then
      n_nonmiss = 0
      prev1 = 0_i64
      do idx = 1_i64, m%n_coded
        if (is_miss(idx)) cycle
        n_nonmiss = n_nonmiss + 1
        if (n_nonmiss == 1) then
          ivals(idx) = h1
          prev1 = h1
        else
          cur_v = prev1 + ivals(idx) + hmin
          ivals(idx) = cur_v
          prev1 = cur_v
        end if
      end do
    else if (m%drt == 3 .and. m%sd_order == 2) then
      n_nonmiss = 0
      prev1 = 0_i64; prev2 = 0_i64
      do idx = 1_i64, m%n_coded
        if (is_miss(idx)) cycle
        n_nonmiss = n_nonmiss + 1
        if (n_nonmiss == 1) then
          ivals(idx) = h1
          prev2 = h1
        else if (n_nonmiss == 2) then
          ivals(idx) = h2
          prev1 = h2
        else
          if (abs(prev1) > 1000000000000000_i64 .or. abs(prev2) > 1000000000000000_i64) then
            st = status_fail(STAT_IO_ERROR, 'grib2_read: spatial differencing overflow'); return
          end if
          cur_v = ivals(idx) + hmin + 2_i64 * prev1 - prev2
          ivals(idx) = cur_v
          prev2 = prev1
          prev1 = cur_v
        end if
      end do
    end if

    ! 6. Apply GRIB2 scaling Y = (R + X * 2^E) * 10^(-D)
    do idx = 1_i64, m%n_coded
      if (is_miss(idx)) then
        vals(idx) = GRIB2_NODATA
      else
        v = (ref_d + real(ivals(idx), dp) * bfac) * dfac
        if (.not. ieee_is_finite(v) .or. abs(v) > real(huge(1.0_sp), dp)) then
          vals(idx) = GRIB2_NODATA
        else
          vals(idx) = real(v, sp)
        end if
      end if
    end do
  end subroutine decode_t52_t53

  ! ---- Template 5.42 (CCSDS 121.0-B-3 / Adaptive Entropy Coding) ----

  pure subroutine ccsds_unmap_delta(x_prev, delta, xmin, xmax, x_out)
    integer(i64), intent(in) :: x_prev, delta, xmin, xmax
    integer(i64), intent(out) :: x_out
    integer(i64) :: theta, diff

    theta = min(x_prev - xmin, xmax - x_prev)
    if (delta <= 2_i64 * theta) then
      if (iand(delta, 1_i64) == 0_i64) then
        diff = shiftr(delta, 1)
      else
        diff = -shiftr(delta + 1_i64, 1)
      end if
    else
      if (theta == x_prev - xmin) then
        diff = delta - theta
      else
        diff = theta - delta
      end if
    end if
    x_out = x_prev + diff
  end subroutine ccsds_unmap_delta

  pure subroutine ccsds_invert_pair(gamma, d0, d1, ok)
    integer(i64), intent(in) :: gamma
    integer(i64), intent(out) :: d0, d1
    logical, intent(out) :: ok
    integer(i64) :: ms, t
    real(dp) :: r

    if (gamma < 0_i64 .or. gamma > 2000000000_i64) then
      d0 = 0_i64; d1 = 0_i64; ok = .false.; return
    end if
    r = sqrt(8.0_dp * real(gamma, dp) + 1.0_dp)
    ms = int(floor(0.5_dp * (r - 1.0_dp)), i64)
    if (ms < 0_i64) ms = 0_i64
    do while ((ms + 1_i64) * (ms + 2_i64) / 2_i64 <= gamma)
      ms = ms + 1_i64
    end do
    do while (ms * (ms + 1_i64) / 2_i64 > gamma)
      ms = ms - 1_i64
    end do
    t = ms * (ms + 1_i64) / 2_i64
    d1 = gamma - t
    d0 = ms - d1
    ok = .true.
  end subroutine ccsds_invert_pair

  !> Pure-Fortran CCSDS 121.0-B-3 (libaec-compatible) raw integer sample decoder.
  subroutine grib2_decode_ccsds_raw(payload, nbytes, n_coded, nbits, block_size, rsi, flags, &
                                    out_vals, st)
    character(len=1), intent(in) :: payload(:)
    integer, intent(in) :: nbytes, nbits, block_size, rsi, flags
    integer(i64), intent(in) :: n_coded
    integer(i64), intent(out) :: out_vals(:)
    type(status_t), intent(out) :: st
    type(bit_reader_t) :: br
    logical :: is_signed, has_pre, is_restricted, pad_rsi, not_enforce
    logical :: is_ref, ok
    integer :: id_len, id_uncomp, max_fs_zeros
    integer :: b_in_rsi, b_in_seg, seg_rem, rsi_rem, z_blocks, zb, k_split, n_rem_s, j, m
    integer(i64) :: n_blocks, b_idx, out_idx, id_val, ext_bit, fs_val, raw_v
    integer(i64) :: ref_val, x_prev, x_next, xmin, xmax, d0, d1, sign_bit, sign_ext
    integer(i64), allocatable :: blk_d(:), blk_q(:)

    st = status_ok()
    if (n_coded == 0_i64) return
    if (nbits < 1 .or. nbits > 32) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_ccsds: invalid bits_per_sample'); return
    end if
    is_signed     = (iand(flags, CCSDS_DATA_SIGNED) /= 0)
    has_pre       = (iand(flags, CCSDS_DATA_PREPROCESS) /= 0)
    is_restricted = (iand(flags, CCSDS_RESTRICTED) /= 0)
    pad_rsi       = (iand(flags, CCSDS_PAD_RSI) /= 0)
    not_enforce   = (iand(flags, CCSDS_NOT_ENFORCE) /= 0)

    if (block_size < 2 .or. block_size > 128 .or. mod(block_size, 2) /= 0) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_ccsds: invalid block_size'); return
    end if
    if (.not. not_enforce) then
      if (block_size /= 8 .and. block_size /= 16 .and. block_size /= 32 .and. block_size /= 64) then
        st = status_fail(STAT_INVALID_ARG, 'grib2_ccsds: non-standard block_size (expected 8, 16, 32, or 64)'); return
      end if
    end if
    if (rsi < 1 .or. rsi > 65535) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_ccsds: invalid RSI'); return
    end if

    ! Code option ID bit length (CCSDS 121.0-B-3 Tables 4-1 & 4-2)
    if (is_restricted .and. nbits <= 4) then
      if (nbits <= 2) then
        id_len = 1
      else
        id_len = 2
      end if
    else if (nbits <= 8) then
      id_len = 3
    else if (nbits <= 16) then
      id_len = 4
    else
      id_len = 5
    end if
    id_uncomp = ishft(1, id_len) - 1

    if (is_signed) then
      xmin = -shiftl(1_i64, nbits - 1)
      xmax =  shiftl(1_i64, nbits - 1) - 1_i64
      sign_bit = shiftl(1_i64, nbits - 1)
      sign_ext = shiftl(1_i64, nbits)
    else
      xmin = 0_i64
      xmax = shiftl(1_i64, nbits) - 1_i64
      sign_bit = 0_i64
      sign_ext = 0_i64
    end if

    ! Bound FS zero-run length tightly against malicious streams (CVE-2026-120457 class)
    max_fs_zeros = max(128, min(65536, nbytes * 8))

    call br_init(br, nbytes)
    allocate(blk_d(block_size), blk_q(block_size))
    n_blocks = (n_coded + int(block_size, i64) - 1_i64) / int(block_size, i64)
    b_idx = 0_i64
    out_idx = 0_i64
    x_prev = 0_i64

    do while (b_idx < n_blocks)
      b_in_rsi = int(mod(b_idx, int(rsi, i64)))
      if (pad_rsi .and. b_idx > 0_i64 .and. b_in_rsi == 0) then
        call br_align_byte(br)
      end if
      is_ref = (has_pre .and. b_in_rsi == 0)

      call br_read_bits(br, payload, id_len, id_val, ok)
      if (.not. ok) then
        st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated block option ID'); return
      end if

      if (id_val == 0_i64) then
        ! Low-entropy option: read 1 extension bit (0 = zero-block, 1 = second-extension)
        call br_read_bits(br, payload, 1, ext_bit, ok)
        if (.not. ok) then
          st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated low-entropy extension bit'); return
        end if

        if (is_ref) then
          call br_read_bits(br, payload, nbits, ref_val, ok)
          if (.not. ok) then
            st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated reference sample'); return
          end if
          if (is_signed .and. ref_val >= sign_bit) ref_val = ref_val - sign_ext
          x_prev = ref_val
        end if

        if (ext_bit == 0_i64) then
          ! Zero-block option
          call br_read_fs(br, payload, 64, fs_val, ok)
          if (.not. ok) then
            st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: invalid or overlong zero-block FS'); return
          end if
          b_in_seg = mod(b_in_rsi, 64)
          seg_rem = 64 - b_in_seg
          rsi_rem = rsi - b_in_rsi
          if (fs_val == 4_i64) then
            ! ROS: Remainder of Segment (capped by end of RSI and remaining blocks)
            z_blocks = min(seg_rem, rsi_rem)
          else if (fs_val < 4_i64) then
            z_blocks = int(fs_val) + 1
          else
            z_blocks = int(fs_val)
          end if
          if (z_blocks < 1 .or. z_blocks > min(seg_rem, rsi_rem)) then
            st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: zero-block run exceeds segment or RSI'); return
          end if
          if (b_idx + int(z_blocks, i64) > n_blocks) then
            z_blocks = int(n_blocks - b_idx)
          end if
          do zb = 1, z_blocks
            do j = 1, block_size
              out_idx = out_idx + 1_i64
              if (out_idx <= n_coded) then
                if (has_pre) then
                  out_vals(out_idx) = x_prev
                else
                  out_vals(out_idx) = 0_i64
                end if
              end if
            end do
          end do
          b_idx = b_idx + int(z_blocks, i64)
          cycle
        else
          ! Second-extension option
          if (is_ref) then
            blk_d(1) = 0_i64
            ! First pair encodes (0, delta_1); remaining pairs encode (delta_2, delta_3), ...
            call br_read_fs(br, payload, max_fs_zeros, fs_val, ok)
            if (.not. ok) then
              st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated or overlong SE FS'); return
            end if
            call ccsds_invert_pair(fs_val, d0, d1, ok)
            if (.not. ok) then
              st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: invalid SE pair'); return
            end if
            blk_d(2) = d1
            do m = 2, block_size / 2
              call br_read_fs(br, payload, max_fs_zeros, fs_val, ok)
              if (.not. ok) then
                st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated or overlong SE FS'); return
              end if
              call ccsds_invert_pair(fs_val, d0, d1, ok)
              if (.not. ok) then
                st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: invalid SE pair'); return
              end if
              blk_d(2 * m - 1) = d0
              blk_d(2 * m)     = d1
            end do
          else
            do m = 1, block_size / 2
              call br_read_fs(br, payload, max_fs_zeros, fs_val, ok)
              if (.not. ok) then
                st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated or overlong SE FS'); return
              end if
              call ccsds_invert_pair(fs_val, d0, d1, ok)
              if (.not. ok) then
                st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: invalid SE pair'); return
              end if
              blk_d(2 * m - 1) = d0
              blk_d(2 * m)     = d1
            end do
          end if
        end if

      else if (int(id_val) == id_uncomp) then
        ! No-compression option: raw nbits samples (note: when has_pre, sample 1 of ref block
        ! is raw reference, and all other samples are preprocessed deltas!)
        if (is_ref) then
          call br_read_bits(br, payload, nbits, ref_val, ok)
          if (.not. ok) then
            st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated uncompressed ref sample'); return
          end if
          if (is_signed .and. ref_val >= sign_bit) ref_val = ref_val - sign_ext
          x_prev = ref_val
          blk_d(1) = 0_i64
          do j = 2, block_size
            call br_read_bits(br, payload, nbits, blk_d(j), ok)
            if (.not. ok) then
              st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated uncompressed block'); return
            end if
          end do
        else
          do j = 1, block_size
            call br_read_bits(br, payload, nbits, blk_d(j), ok)
            if (.not. ok) then
              st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated uncompressed block'); return
            end if
          end do
        end if

      else
        ! Split-sample option: k = id_val - 1
        k_split = int(id_val) - 1
        if (k_split >= nbits) then
          st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: split parameter k >= bits_per_sample'); return
        end if
        if (is_ref) then
          call br_read_bits(br, payload, nbits, ref_val, ok)
          if (.not. ok) then
            st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated split-sample ref sample'); return
          end if
          if (is_signed .and. ref_val >= sign_bit) ref_val = ref_val - sign_ext
          x_prev = ref_val
          blk_d(1) = 0_i64
          n_rem_s = block_size - 1
          do j = 1, n_rem_s
            call br_read_fs(br, payload, max_fs_zeros, blk_q(j), ok)
            if (.not. ok) then
              st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated split-sample FS'); return
            end if
          end do
          if (k_split > 0) then
            do j = 1, n_rem_s
              call br_read_bits(br, payload, k_split, raw_v, ok)
              if (.not. ok) then
                st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated split-sample LSBs'); return
              end if
              blk_d(j + 1) = ior(shiftl(blk_q(j), k_split), raw_v)
            end do
          else
            do j = 1, n_rem_s
              blk_d(j + 1) = blk_q(j)
            end do
          end if
        else
          do j = 1, block_size
            call br_read_fs(br, payload, max_fs_zeros, blk_q(j), ok)
            if (.not. ok) then
              st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated split-sample FS'); return
            end if
          end do
          if (k_split > 0) then
            do j = 1, block_size
              call br_read_bits(br, payload, k_split, raw_v, ok)
              if (.not. ok) then
                st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: truncated split-sample LSBs'); return
              end if
              blk_d(j) = ior(shiftl(blk_q(j), k_split), raw_v)
            end do
          else
            do j = 1, block_size
              blk_d(j) = blk_q(j)
            end do
          end if
        end if
      end if

      ! Emit block samples (un-preprocessing if enabled)
      do j = 1, block_size
        out_idx = out_idx + 1_i64
        if (out_idx > n_coded) exit
        if (has_pre) then
          if (is_ref .and. j == 1) then
            out_vals(out_idx) = x_prev
          else
            if (blk_d(j) < 0_i64 .or. blk_d(j) > (xmax - xmin)) then
              st = status_fail(STAT_IO_ERROR, 'grib2_ccsds: decoded delta exceeds sample range'); return
            end if
            call ccsds_unmap_delta(x_prev, blk_d(j), xmin, xmax, x_next)
            x_prev = x_next
            out_vals(out_idx) = x_prev
          end if
        else
          if (is_signed .and. blk_d(j) >= sign_bit) then
            out_vals(out_idx) = blk_d(j) - sign_ext
          else
            out_vals(out_idx) = blk_d(j)
          end if
        end if
      end do
      b_idx = b_idx + 1_i64
    end do
  end subroutine grib2_decode_ccsds_raw

  subroutine decode_t542(payload, nbytes, m, vals, st)
    character(len=1), intent(in) :: payload(:)
    integer, intent(in) :: nbytes
    type(grib2_msg_t), intent(in) :: m
    real(sp), intent(out) :: vals(:)
    type(status_t), intent(out) :: st
    integer(i64), allocatable :: ivals(:)
    integer(i64) :: i
    real(dp) :: ref_d, bfac, dfac, v

    st = status_ok()
    if (m%nbits < 0 .or. m%nbits > 32) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: invalid Template 5.42 bit width'); return
    end if
    if (abs(m%bin_scale) > 120 .or. abs(m%dec_scale) > 35) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: out-of-range scale factor'); return
    end if
    if (.not. ieee_is_finite(m%ref_val)) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: non-finite reference value'); return
    end if
    ref_d = real(m%ref_val, dp)
    bfac = 2.0_dp ** m%bin_scale
    dfac = 10.0_dp ** (-m%dec_scale)

    if (m%nbits == 0) then
      v = ref_d * dfac
      if (.not. ieee_is_finite(v) .or. abs(v) > real(huge(1.0_sp), dp)) then
        vals(1:m%n_coded) = GRIB2_NODATA
      else
        vals(1:m%n_coded) = real(v, sp)
      end if
      return
    end if

    allocate(ivals(m%n_coded))
    call grib2_decode_ccsds_raw(payload, nbytes, m%n_coded, m%nbits, &
         m%ccsds_block, m%ccsds_rsi, m%ccsds_flags, ivals, st)
    if (.not. status_is_ok(st)) return

    do i = 1_i64, m%n_coded
      v = (ref_d + real(ivals(i), dp) * bfac) * dfac
      if (.not. ieee_is_finite(v) .or. abs(v) > real(huge(1.0_sp), dp)) then
        vals(i) = GRIB2_NODATA
      else
        vals(i) = real(v, sp)
      end if
    end do
  end subroutine decode_t542

  ! ---- Unpack a single message into a 2D (nx, ny) south-to-north grid ----

  subroutine decode_message_grid(u, msgs, idx_msg, grid, st)
    integer, intent(in) :: u, idx_msg
    type(grib2_msg_t), intent(in) :: msgs(:)
    real(sp), intent(out) :: grid(:, :)
    type(status_t), intent(out) :: st
    type(grib2_msg_t) :: m
    character(len=1), allocatable :: payload(:), bmap(:)
    real(sp), allocatable :: coded(:)
    logical, allocatable :: is_miss(:)
    integer :: ios, ni, nj, b_src, bval, i_scan, j_scan, i_dest, j_dest, lon_shift
    integer(i64) :: npts, k, c_idx, b_need, b_idx
    logical :: scan_neg_i, scan_pos_j, scan_col_major, scan_alt_row, has_bmap, flip_y, roll_lon

    st = status_ok()
    m = msgs(idx_msg)
    if (m%gdt /= 0 .and. m%gdt /= 30) then
      st = status_fail(STAT_INVALID_ARG, &
           'grib2_read: unsupported Grid Definition Template (supported: 3.0, 3.30)'); return
    end if
    ni = m%ni; nj = m%nj
    if (ni < 1 .or. nj < 1 .or. ni > SCENE_MAX_DIM .or. nj > SCENE_MAX_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: grid dimensions exceed SCENE_MAX_DIM'); return
    end if
    npts = int(ni, i64) * int(nj, i64)
    if (npts > GRIB2_MAX_ELEMS .or. npts /= m%npts) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: grid point count mismatch or exceeds limit'); return
    end if
    if (m%n_coded < 0_i64 .or. m%n_coded > npts) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: n_coded exceeds grid point count'); return
    end if

    ! Resolve Section 6 bitmap if present
    has_bmap = .false.
    if (m%bitmap_ind == 0) then
      b_src = idx_msg
      has_bmap = .true.
    else if (m%bitmap_ind == 254) then
      b_src = 0
      do k = int(idx_msg - 1, i64), 1_i64, -1_i64
        if (msgs(int(k))%bitmap_ind == 0) then
          b_src = int(k); exit
        end if
      end do
      if (b_src == 0) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: bitmap reuse (254) with no prior inline bitmap'); return
      end if
      has_bmap = .true.
    else if (m%bitmap_ind /= 255) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: unsupported Section 6 bitmap indicator'); return
    end if

    if (has_bmap) then
      b_need = (npts + 7_i64) / 8_i64
      if (msgs(b_src)%sec6_len < b_need) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: truncated Section 6 bitmap'); return
      end if
      allocate(bmap(int(b_need)))
      read(u, pos=msgs(b_src)%sec6_pos, iostat=ios) bmap
      if (ios /= 0) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: failed reading Section 6 bitmap'); return
      end if
    else
      if (m%n_coded /= npts) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: n_coded != npts without Section 6 bitmap'); return
      end if
    end if

    ! Read Section 7 packed payload
    if (m%sec7_len > GRIB2_MAX_SEC_BYTES) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: Section 7 payload exceeds maximum allowed size'); return
    end if
    allocate(payload(max(1, int(m%sec7_len))))
    if (m%sec7_len > 0_i64) then
      read(u, pos=m%sec7_pos, iostat=ios) payload(1:int(m%sec7_len))
      if (ios /= 0) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: failed reading Section 7 payload'); return
      end if
    end if

    allocate(coded(max(1_i64, m%n_coded)), is_miss(max(1_i64, m%n_coded)))
    is_miss = .false.

    select case (m%drt)
    case (0)
      call decode_t50(payload, int(m%sec7_len), m, coded, st)
    case (2, 3)
      call decode_t52_t53(payload, int(m%sec7_len), m, coded, is_miss, st)
    case (42)
      call decode_t542(payload, int(m%sec7_len), m, coded, st)
    case default
      st = status_fail(STAT_INVALID_ARG, &
           'grib2_read: unsupported Data Representation Template (supported: 5.0, 5.2, 5.3, 5.42)')
    end select
    if (.not. status_is_ok(st)) return

    ! Scanning mode flags (WMO Flag Table 3.4)
    scan_neg_i     = btest(m%scan_mode, 7)
    scan_pos_j     = btest(m%scan_mode, 6)
    scan_col_major = btest(m%scan_mode, 5)
    scan_alt_row   = btest(m%scan_mode, 4)
    ! scene_pack_t stores j=1 south, j=ny north, and global grids in [-180, +180)
    if (m%gdt == 0) then
      flip_y = (.not. scan_pos_j) .or. (m%la1 > m%la2)
    else
      flip_y = (.not. scan_pos_j)
    end if
    roll_lon = is_global_0_360_grid(m)
    lon_shift = merge(ni / 2, 0, roll_lon)

    grid = GRIB2_NODATA
    c_idx = 0_i64
    do k = 0_i64, npts - 1_i64
      if (scan_col_major) then
        i_scan = int(k / int(nj, i64)) + 1
        j_scan = int(mod(k, int(nj, i64))) + 1
        if (scan_alt_row .and. mod(i_scan, 2) == 0) j_scan = nj - j_scan + 1
      else
        j_scan = int(k / int(ni, i64)) + 1
        i_scan = int(mod(k, int(ni, i64))) + 1
        if (scan_alt_row .and. mod(j_scan, 2) == 0) i_scan = ni - i_scan + 1
      end if
      i_dest = merge(ni - i_scan + 1, i_scan, scan_neg_i)
      if (roll_lon) i_dest = mod(i_dest - 1 + lon_shift, ni) + 1
      j_dest = merge(nj - j_scan + 1, j_scan, flip_y)

      if (has_bmap) then
        b_idx = k / 8_i64 + 1_i64
        bval = iachar(bmap(int(b_idx)))
        if (.not. btest(bval, 7 - int(mod(k, 8_i64)))) then
          grid(i_dest, j_dest) = GRIB2_NODATA
          cycle
        end if
      end if

      c_idx = c_idx + 1_i64
      if (c_idx > m%n_coded) then
        st = status_fail(STAT_IO_ERROR, 'grib2_read: bitmap active points exceed n_coded'); return
      end if
      if (is_miss(c_idx) .or. (.not. ieee_is_finite(coded(c_idx)))) then
        grid(i_dest, j_dest) = GRIB2_NODATA
      else
        grid(i_dest, j_dest) = coded(c_idx)
      end if
    end do
  end subroutine decode_message_grid

  ! ---- Public Reader: GRIB2 -> scene_pack_t + scene_prov_t ----

  subroutine grib2_read_to_scene_pack(path, spk, prov, st, var_name, msg_index)
    character(len=*), intent(in) :: path
    type(scene_pack_t), intent(out) :: spk
    type(scene_prov_t), intent(out) :: prov
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: var_name
    integer, intent(in), optional :: msg_index
    type(grib2_msg_t), allocatable :: msgs(:)
    integer, allocatable :: sel_idx(:)
    integer :: nmsgs, n_sel, nt_sel, nf_sel, i, u, ios, cios, req_idx, nx, ny, gdt0, f_idx, t_idx, step_h
    character(len=64) :: req_var, cand_full, cand_short, first_key, cur_key
    character(len=64) :: sha_hex
    real(dp) :: lat_lo, lat_hi, lon_lo, lon_hi
    logical :: stack_time, lcc_ok

    call scene_prov_init_default(prov)
    call grib2_scan_messages(path, msgs, nmsgs, st)
    if (.not. status_is_ok(st)) return

    req_var = ''
    if (present(var_name)) req_var = to_upper_ascii(trim(var_name))
    req_idx = 0
    if (present(msg_index)) req_idx = msg_index

    allocate(sel_idx(min(nmsgs, max(SCENE_MAX_FIELDS, SCENE_MAX_FRAMES))))
    n_sel = 0
    stack_time = .false.
    gdt0 = -1

    if (req_idx > 0) then
      if (req_idx > nmsgs) then
        st = status_fail(STAT_INVALID_ARG, 'grib2_read: requested message index exceeds message count'); return
      end if
      if (msgs(req_idx)%gdt /= 0 .and. msgs(req_idx)%gdt /= 30) then
        st = status_fail(STAT_INVALID_ARG, 'grib2_read: unsupported Grid Definition Template (supported: 3.0, 3.30)'); return
      end if
      n_sel = 1
      sel_idx(1) = req_idx
    else if (len_trim(req_var) > 0) then
      ! Collect all matching messages on the first matched supported grid (multi-step forecast -> nt frames)
      nx = 0; ny = 0
      do i = 1, nmsgs
        if (msgs(i)%gdt /= 0 .and. msgs(i)%gdt /= 30) cycle
        cand_short = to_upper_ascii(trim(msgs(i)%short_name))
        cand_full  = to_upper_ascii(trim(msgs(i)%short_name) // '_' // trim(msgs(i)%level_label))
        if (trim(cand_short) == trim(req_var) .or. trim(cand_full) == trim(req_var)) then
          if (n_sel == 0) then
            gdt0 = msgs(i)%gdt; nx = msgs(i)%ni; ny = msgs(i)%nj
            n_sel = 1
            sel_idx(1) = i
          else if (msgs(i)%gdt == gdt0 .and. msgs(i)%ni == nx .and. msgs(i)%nj == ny .and. &
                   n_sel < SCENE_MAX_FRAMES) then
            n_sel = n_sel + 1
            sel_idx(n_sel) = i
          end if
        end if
      end do
      if (n_sel == 0) then
        st = status_fail(STAT_INVALID_ARG, 'grib2_read: variable not found in GRIB2 file: ' // trim(var_name)); return
      end if
      if (n_sel > 1) stack_time = .true.
    else
      ! Default: find first supported grid (Template 3.0 lat-lon or 3.30 Lambert Conformal).
      nx = 0; ny = 0; first_key = ''
      do i = 1, nmsgs
        if (msgs(i)%gdt == 0 .or. msgs(i)%gdt == 30) then
          gdt0 = msgs(i)%gdt; nx = msgs(i)%ni; ny = msgs(i)%nj
          first_key = to_upper_ascii(trim(msgs(i)%short_name) // '_' // trim(msgs(i)%level_label))
          exit
        end if
      end do
      if (gdt0 < 0) then
        st = status_fail(STAT_INVALID_ARG, 'grib2_read: no supported grid messages found (Template 3.0 or 3.30)'); return
      end if
      stack_time = .true.
      do i = 1, nmsgs
        if (msgs(i)%gdt == gdt0 .and. msgs(i)%ni == nx .and. msgs(i)%nj == ny) then
          cur_key = to_upper_ascii(trim(msgs(i)%short_name) // '_' // trim(msgs(i)%level_label))
          if (trim(cur_key) /= trim(first_key)) stack_time = .false.
        end if
      end do
      do i = 1, nmsgs
        if (msgs(i)%gdt == gdt0 .and. msgs(i)%ni == nx .and. msgs(i)%nj == ny) then
          if (n_sel < merge(SCENE_MAX_FRAMES, SCENE_MAX_FIELDS, stack_time)) then
            n_sel = n_sel + 1
            sel_idx(n_sel) = i
          end if
        end if
      end do
      if (n_sel <= 1) stack_time = .false.
    end if

    nx = msgs(sel_idx(1))%ni
    ny = msgs(sel_idx(1))%nj
    if (nx < 1 .or. ny < 1 .or. nx > SCENE_MAX_DIM .or. ny > SCENE_MAX_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'grib2_read: grid dimensions exceed SCENE_MAX_DIM'); return
    end if

    if (stack_time) then
      nt_sel = n_sel; nf_sel = 1
    else
      nt_sel = 1; nf_sel = n_sel
    end if

    call scene_init(spk, nx, ny, nt_sel, nf_sel, st)
    if (.not. status_is_ok(st)) return

    ! WMO Code Table 1.4 (Section 1 octet 21: Type of Processed Data)
    ! 0-5, 8 = analysis/forecast/ensemble; 10-11 = ML forecast/analysis (e.g. ECMWF AIFS).
    select case (msgs(sel_idx(1))%data_type)
    case (0, 1, 2, 3, 4, 5, 8, 10, 11)
      spk%scene_kind = 'modeled'
    case (6, 7)
      spk%scene_kind = 'observed'
    case default
      spk%scene_kind = 'unknown'
    end select
    spk%scene_id = trim(msgs(sel_idx(1))%short_name)
    spk%title = 'GRIB2 ' // trim(msgs(sel_idx(1))%center_name) // ' ' // trim(msgs(sel_idx(1))%short_name)
    spk%nodata_value = GRIB2_NODATA
    write(spk%source_desc, '(a,a,a,i0,a,i0,a,a)') 'GRIB2 ', trim(msgs(sel_idx(1))%center_name), &
         ' T5.', msgs(sel_idx(1))%drt, ' (', msgs(sel_idx(1))%nbits, 'b): ', trim(path)

    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         status='old', action='read', iostat=ios)
    if (ios /= 0) then
      call scene_destroy(spk)
      st = status_fail(STAT_IO_ERROR, 'grib2_read: cannot reopen file for payload decode'); return
    end if

    if (stack_time) then
      spk%field_names(1) = trim(msgs(sel_idx(1))%short_name)
      spk%field_units(1) = trim(msgs(sel_idx(1))%units)
      do t_idx = 1, nt_sel
        i = sel_idx(t_idx)
        call decode_message_grid(u, msgs, i, spk%data(:, :, 1, t_idx), st)
        if (.not. status_is_ok(st)) then
          close(u, iostat=cios)
          call scene_destroy(spk)
          return
        end if
      end do
    else
      do f_idx = 1, nf_sel
        i = sel_idx(f_idx)
        if (nf_sel == 1) then
          spk%field_names(f_idx) = trim(msgs(i)%short_name)
        else
          spk%field_names(f_idx) = trim(msgs(i)%short_name) // '_' // trim(msgs(i)%level_label)
        end if
        spk%field_units(f_idx) = trim(msgs(i)%units)
        call decode_message_grid(u, msgs, i, spk%data(:, :, f_idx, 1), st)
        if (.not. status_is_ok(st)) then
          close(u, iostat=cios)
          call scene_destroy(spk)
          return
        end if
      end do
    end if
    close(u, iostat=cios)

    ! Geographic bounding box and CRS metadata
    if (msgs(sel_idx(1))%gdt == 30) then
      spk%crs_desc = 'lambert-conformal'
      call lambert_bbox_deg(msgs(sel_idx(1)), lat_lo, lat_hi, lon_lo, lon_hi, lcc_ok)
      if (lcc_ok .and. lon_lo >= -180.0_dp .and. lon_hi <= 180.0_dp .and. &
          lat_lo >= -90.0_dp .and. lat_hi <= 90.0_dp) then
        prov%has_bbox = .true.
        prov%lon_min = lon_lo; prov%lon_max = lon_hi
        prov%lat_min = lat_lo; prov%lat_max = lat_hi
        prov%has_lcc = .true.
        prov%lcc_latin1 = msgs(sel_idx(1))%latin1
        prov%lcc_latin2 = msgs(sel_idx(1))%latin2
        prov%lcc_lov    = msgs(sel_idx(1))%lov
        prov%lcc_la1    = msgs(sel_idx(1))%la1
        prov%lcc_lo1    = msgs(sel_idx(1))%lo1
        prov%lcc_dx_m   = msgs(sel_idx(1))%dx_m
        prov%lcc_dy_m   = msgs(sel_idx(1))%dy_m
        prov%lcc_scan_mode = msgs(sel_idx(1))%scan_mode
      end if
    else
      lat_lo = min(msgs(sel_idx(1))%la1, msgs(sel_idx(1))%la2)
      lat_hi = max(msgs(sel_idx(1))%la1, msgs(sel_idx(1))%la2)
      lon_lo = msgs(sel_idx(1))%lo1
      lon_hi = msgs(sel_idx(1))%lo2
      if (.not. btest(msgs(sel_idx(1))%scan_mode, 7)) then
        ! +i scan: handle antimeridian wrap (e.g. ECMWF Lo1=180.0, Lo2=179.75 -> [-180, 179.75])
        if (lon_lo > lon_hi) lon_lo = lon_lo - 360.0_dp
      else
        if (lon_lo < lon_hi) lon_hi = lon_hi - 360.0_dp
        lon_lo = min(msgs(sel_idx(1))%lo1, lon_hi)
        lon_hi = max(msgs(sel_idx(1))%lo1, lon_hi)
      end if
      if (lon_lo > lon_hi) then
        block
          real(dp) :: t_lon
          t_lon = lon_lo; lon_lo = lon_hi; lon_hi = t_lon
        end block
      end if
      if (is_global_0_360_grid(msgs(sel_idx(1)))) then
        lon_lo = lon_lo - 180.0_dp
        lon_hi = lon_hi - 180.0_dp
      end if
      if (lon_lo >= -180.0_dp .and. lon_hi <= 180.0_dp .and. lon_hi > lon_lo .and. &
          lat_lo >= -90.0_dp .and. lat_hi <= 90.0_dp .and. lat_hi > lat_lo) then
        prov%has_bbox = .true.
        prov%lon_min = lon_lo; prov%lon_max = lon_hi
        prov%lat_min = lat_lo; prov%lat_max = lat_hi
        spk%crs_desc = 'wgs84-latlon'
      end if
    end if

    spk%payload_checksum = scene_compute_checksum(spk)
    call sha256_file(trim(path), sha_hex, st)
    if (.not. status_is_ok(st)) then
      st = status_ok(); sha_hex = repeat('0', 64)
    end if
    prov%loaded = .true.
    step_h = msgs(sel_idx(1))%fcst_time
    write(prov%product_id, '(a,a,a,a,i0)') trim(msgs(sel_idx(1))%center_name), ' ', &
         trim(msgs(sel_idx(1))%short_name), ' +', step_h
    prov%archive_object = trim(path)
    prov%archive_sha256 = sha_hex
    prov%n_times = nt_sel
    do t_idx = 1, nt_sel
      i = sel_idx(t_idx)
      call format_valid_utc(msgs(i)%year, msgs(i)%month, msgs(i)%day, &
           msgs(i)%hour, msgs(i)%minute, msgs(i)%second, &
           msgs(i)%time_unit, msgs(i)%fcst_time, prov%valid_utc(t_idx))
    end do
  end subroutine grib2_read_to_scene_pack

  ! ---- GRIB2 Inventory Writers (Text & JSON) ----

  subroutine grib2_write_info(unit, path, st)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: path
    type(status_t), intent(out) :: st
    type(grib2_msg_t), allocatable :: msgs(:)
    integer :: nmsgs, i

    call grib2_scan_messages(path, msgs, nmsgs, st)
    if (.not. status_is_ok(st)) return

    write(unit, '(a,i0)') 'GRIB2 messages: ', nmsgs
    do i = 1, nmsgs
      write(unit, '(a,i3,a,a,a,a,a,a,a,i0,a,i0,a,i0,a,i0,a,a,a,a,a,i0,a,i0)') &
           '  #', i, '  ', trim(msgs(i)%short_name), ' [', trim(msgs(i)%units), '] ', &
           trim(msgs(i)%level_label), '  grid=', msgs(i)%ni, 'x', msgs(i)%nj, &
           '  T5.', msgs(i)%drt, ' (', msgs(i)%nbits, 'b)  ', trim(msgs(i)%center_name), &
           ' ', trim(msgs(i)%ref_utc), ' +', msgs(i)%fcst_time, '  bytes=', msgs(i)%msg_len
    end do
  end subroutine grib2_write_info

  subroutine grib2_write_info_json(unit, path, st)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: path
    type(status_t), intent(out) :: st
    type(grib2_msg_t), allocatable :: msgs(:)
    integer :: nmsgs, i

    call grib2_scan_messages(path, msgs, nmsgs, st)
    if (.not. status_is_ok(st)) return

    write(unit, '(a,i0,a)', advance='no') '{"format":"grib2","message_count":', nmsgs, ',"messages":['
    do i = 1, nmsgs
      write(unit, '(a,i0,a,a,a,a,a,a,a,a,a,a,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)', advance='no') &
           '{"index":', i, &
           ',"name":"', grib2_json_escape(msgs(i)%short_name), &
           '","units":"', grib2_json_escape(msgs(i)%units), &
           '","level":"', grib2_json_escape(msgs(i)%level_label), &
           '","center":"', grib2_json_escape(msgs(i)%center_name), &
           '","ref_utc":"', grib2_json_escape(msgs(i)%ref_utc), &
           '","step":', msgs(i)%fcst_time, &
           ',"nx":', msgs(i)%ni, &
           ',"ny":', msgs(i)%nj, &
           ',"gdt":', msgs(i)%gdt, &
           ',"drt":', msgs(i)%drt, &
           ',"nbits":', msgs(i)%nbits, &
           ',"bitmap":', msgs(i)%bitmap_ind, &
           ',"bytes":', msgs(i)%msg_len, '}'
      if (i < nmsgs) write(unit, '(a)', advance='no') ','
    end do
    write(unit, '(a)', advance='no') ']}'
  end subroutine grib2_write_info_json

end module swirltran_grib2
