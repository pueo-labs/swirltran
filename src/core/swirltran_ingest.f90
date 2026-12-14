!> Wave 16 pure-Fortran real-data ingest (ESRI ASCII Grid .asc) and
!> quantitative radar/storm meteorological analytics for SWRLPK01 scene packs.
!>
!> 100% standard Fortran 2018, terminal-free, zero external libraries, zero network.
!>   - asc_read_grid: parses standard GIS/USGS/NOAA/ETOPO ESRI ASCII Grids (.asc)
!>     with exact NODATA preservation and geographic bounding-box extraction.
!>   - asc_import_to_scene_pack: compiles a local .asc grid directly into a
!>     versioned SWRLPK01 scene pack + provenance.nml sidecar for --replay/--query.
!>   - marshall_palmer_mmhr / analyze_scene_pack / write_radar_analysis:
!>     computes Marshall-Palmer rain rate (Z = 200 R^1.6), valid echo coverage,
!>     95th-percentile reflectivity, storm-core centroid (lat, lon), and
!>     lowland-vs-mountain orographic reflectivity split on archived packs.
module swirltran_ingest
  use, intrinsic :: iso_fortran_env, only: iostat_end, iostat_eor
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i32, i64
  use swirltran_sha256, only: sha256_file
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG, STAT_IO_ERROR, STAT_FORMAT_ERROR
  use swirltran_scenario, only: is_safe_file_path, example_path
  use swirltran_scene, only: scene_pack_t, SCENE_MAX_DIM, SCENE_MAX_FIELDS, scene_init, &
       scene_destroy, scene_write, is_safe_scene_dir, SCENE_MAX_FRAMES, scene_compute_checksum
  use swirltran_scene_display, only: scene_prov_t, scene_prov_init_default, &
       scene_write_provenance, scene_is_nodata, scene_kind_badge, &
       scene_sanitize_ascii
  implicit none
  private

  public :: asc_grid_t, radar_stats_t
  public :: asc_read_grid, asc_destroy, asc_import_to_scene_pack
  public :: npy_read_to_scene_pack, npy_import_to_scene_pack
  public :: csv_read_to_scene_pack, csv_import_to_scene_pack
  public :: asc_resample_bilinear, asc_to_bathymetry, asc_to_obstacle_mask
  public :: marshall_palmer_mmhr, analyze_scene_pack, write_radar_analysis

  type :: asc_grid_t
    integer :: ncols = 0
    integer :: nrows = 0
    real(dp) :: xll = 0.0_dp
    real(dp) :: yll = 0.0_dp
    real(dp) :: cellsize = 1.0_dp
    logical :: is_center = .false.
    logical :: x_is_center = .false.
    logical :: y_is_center = .false.
    real(sp) :: nodata = -9999.0_sp
    real(sp), allocatable :: vals(:, :)   ! (ncols, nrows), j=1 south .. j=nrows north
  end type asc_grid_t

  type :: radar_stats_t
    integer :: frame_idx = 1
    integer :: field_idx = 1
    integer :: n_total = 0
    integer :: n_valid = 0
    integer :: n_nodata = 0
    integer :: n_echo = 0
    real(dp) :: echo_frac = 0.0_dp
    real(dp) :: nodata_frac = 0.0_dp
    real(dp) :: min_valid = 0.0_dp
    real(dp) :: max_valid = 0.0_dp
    real(dp) :: mean_echo = 0.0_dp
    real(dp) :: p95_valid = 0.0_dp
    real(dp) :: mean_rain_mmhr = 0.0_dp
    real(dp) :: max_rain_mmhr = 0.0_dp
    real(dp) :: centroid_ix = 0.0_dp
    real(dp) :: centroid_iy = 0.0_dp
    logical :: has_latlon = .false.
    real(dp) :: centroid_lat = 0.0_dp
    real(dp) :: centroid_lon = 0.0_dp
    logical :: has_orography = .false.
    integer :: n_lowland_echo = 0
    integer :: n_mountain_echo = 0
    real(dp) :: mean_lowland_dbz = 0.0_dp
    real(dp) :: mean_mountain_dbz = 0.0_dp
  end type radar_stats_t

contains

  !> Standard Marshall-Palmer (1948) Z-R relation: Z = 200 * R^1.6 -> R (mm/hr).
  pure function marshall_palmer_mmhr(dbz) result(r_mmhr)
    real(dp), intent(in) :: dbz
    real(dp) :: r_mmhr, z_lin

    if (.not. ieee_is_finite(dbz)) then
      r_mmhr = 0.0_dp
      return
    end if
    if (dbz <= -10.0_dp) then
      r_mmhr = 0.0_dp
      return
    end if
    z_lin = 10.0_dp**(min(80.0_dp, dbz) / 10.0_dp)
    r_mmhr = (z_lin / 200.0_dp)**(1.0_dp / 1.6_dp)
  end function marshall_palmer_mmhr

  pure subroutine to_lower_ascii(s)
    character(len=*), intent(inout) :: s
    integer :: i, ic
    do i = 1, len(s)
      ic = iachar(s(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) s(i:i) = achar(ic + 32)
    end do
  end subroutine to_lower_ascii

  pure subroutine parse_strict_int(tok, val, ok)
    character(len=*), intent(in) :: tok
    integer, intent(out) :: val
    logical, intent(out) :: ok
    integer :: i, i1, i2, ios
    character(len=1) :: ch

    val = 0; ok = .false.
    i1 = 1
    do while (i1 <= len(tok))
      if (tok(i1:i1) /= ' ' .and. iachar(tok(i1:i1)) /= 9) exit
      i1 = i1 + 1
    end do
    i2 = len_trim(tok)
    if (i1 > i2 .or. i2 - i1 + 1 > 12) return
    do i = i1, i2
      ch = tok(i:i)
      if (i == i1 .and. (ch == '+' .or. ch == '-')) then
        if (i1 == i2) return
      else if (ch < '0' .or. ch > '9') then
        return
      end if
    end do
    read(tok(i1:i2), *, iostat=ios) val
    if (ios == 0) ok = .true.
  end subroutine parse_strict_int

  pure subroutine parse_strict_dp(tok, val, ok)
    character(len=*), intent(in) :: tok
    real(dp), intent(out) :: val
    logical, intent(out) :: ok
    integer :: i, i1, i2, ios
    character(len=1) :: ch
    logical :: has_digit

    val = 0.0_dp; ok = .false.
    i1 = 1
    do while (i1 <= len(tok))
      if (tok(i1:i1) /= ' ' .and. iachar(tok(i1:i1)) /= 9) exit
      i1 = i1 + 1
    end do
    i2 = len_trim(tok)
    if (i1 > i2 .or. i2 - i1 + 1 > 40) return
    has_digit = .false.
    do i = i1, i2
      ch = tok(i:i)
      if (ch >= '0' .and. ch <= '9') then
        has_digit = .true.
      else if (ch /= '+' .and. ch /= '-' .and. ch /= '.' .and. &
               ch /= 'e' .and. ch /= 'E' .and. ch /= 'd' .and. ch /= 'D') then
        return
      end if
    end do
    if (.not. has_digit) return
    read(tok(i1:i2), *, iostat=ios) val
    if (ios /= 0) then
      val = 0.0_dp; return
    end if
    if (.not. ieee_is_finite(val)) then
      val = 0.0_dp; return
    end if
    ok = .true.
  end subroutine parse_strict_dp

  pure subroutine next_ws_token(line, pos, tok, found)
    character(len=*), intent(in) :: line
    integer, intent(inout) :: pos
    character(len=*), intent(out) :: tok
    logical, intent(out) :: found
    integer :: n, i0, i1

    tok = ''; found = .false.
    n = len_trim(line)
    do while (pos <= n)
      if (line(pos:pos) /= ' ' .and. iachar(line(pos:pos)) /= 9 .and. &
          iachar(line(pos:pos)) /= 13) exit
      pos = pos + 1
    end do
    if (pos > n) return
    i0 = pos
    do while (pos <= n)
      if (line(pos:pos) == ' ' .or. iachar(line(pos:pos)) == 9 .or. &
          iachar(line(pos:pos)) == 13) exit
      pos = pos + 1
    end do
    i1 = min(pos - 1, i0 + len(tok) - 1)
    tok = line(i0:i1)
    found = .true.
  end subroutine next_ws_token

  !> Read a standard ESRI ASCII Grid (.asc) file into asc_grid_t (south-to-north).
  !> Uses strict token parsing to reject Fortran list-directed '/' or '*' exploits.
  subroutine asc_read_grid(path, grid, st, examples)
    character(len=*), intent(in), optional :: examples
    character(len=*), intent(in) :: path
    character(len=:), allocatable :: resolved
    type(asc_grid_t), intent(out) :: grid
    type(status_t), intent(out) :: st
    integer, parameter :: MAX_HDR_SCAN = 64
    integer :: u, ios, i, j, j_south, hdr_lines, lines_read, lpos, got_n
    character(len=16384) :: line
    character(len=32) :: key
    character(len=64) :: val_s, tok
    real(dp) :: vdp
    logical :: has_nc, has_nr, has_x, has_y, has_cs, has_nd
    logical :: ok_num, f1, f2, have_pending

    st = status_ok()
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'asc_read_grid: unsafe file path')
      return
    end if

    resolved = example_path(path, examples)
    open(newunit=u, file=resolved, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'asc_read_grid: cannot open ' // trim(path))
      return
    end if

    has_nc = .false.; has_nr = .false.; has_x = .false.
    has_y = .false.; has_cs = .false.; has_nd = .false.
    have_pending = .false.
    grid%nodata = -9999.0_sp
    grid%is_center = .false.
    grid%x_is_center = .false.
    grid%y_is_center = .false.

    hdr_lines = 0
    lines_read = 0
    do while (hdr_lines < 6 .and. lines_read < MAX_HDR_SCAN)
      line = ''
      read(u, '(a)', advance='no', iostat=ios) line
      if (ios == 0) then
        close(u)
        st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: overlong line exceeds 16384 chars')
        return
      else if (ios == iostat_end .and. len_trim(line) == 0) then
        close(u)
        st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: unexpected EOF in header')
        return
      else if (ios /= iostat_eor .and. ios /= iostat_end) then
        close(u)
        st = status_fail(STAT_IO_ERROR, 'asc_read_grid: I/O error reading header')
        return
      end if
      lines_read = lines_read + 1
      lpos = 1
      call next_ws_token(line, lpos, key, f1)
      if (.not. f1) cycle
      call to_lower_ascii(key)
      select case (trim(key))
      case ('ncols', 'nrows', 'xllcorner', 'xllcenter', 'yllcorner', 'yllcenter', &
            'cellsize', 'nodata_value')
        call next_ws_token(line, lpos, val_s, f2)
        if (.not. f2) then
          close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: missing header value'); return
        end if
        select case (trim(key))
        case ('ncols')
          if (has_nc) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: duplicate ncols'); return
          end if
          call parse_strict_int(val_s, grid%ncols, ok_num)
          if (.not. ok_num) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: bad ncols'); return
          end if
          has_nc = .true.; hdr_lines = hdr_lines + 1
        case ('nrows')
          if (has_nr) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: duplicate nrows'); return
          end if
          call parse_strict_int(val_s, grid%nrows, ok_num)
          if (.not. ok_num) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: bad nrows'); return
          end if
          has_nr = .true.; hdr_lines = hdr_lines + 1
        case ('xllcorner', 'xllcenter')
          if (has_x) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: duplicate xll'); return
          end if
          call parse_strict_dp(val_s, grid%xll, ok_num)
          if (.not. ok_num) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: bad xll'); return
          end if
          if (trim(key) == 'xllcenter') grid%x_is_center = .true.
          grid%is_center = (grid%x_is_center .or. grid%y_is_center)
          has_x = .true.; hdr_lines = hdr_lines + 1
        case ('yllcorner', 'yllcenter')
          if (has_y) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: duplicate yll'); return
          end if
          call parse_strict_dp(val_s, grid%yll, ok_num)
          if (.not. ok_num) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: bad yll'); return
          end if
          if (trim(key) == 'yllcenter') grid%y_is_center = .true.
          grid%is_center = (grid%x_is_center .or. grid%y_is_center)
          has_y = .true.; hdr_lines = hdr_lines + 1
        case ('cellsize')
          if (has_cs) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: duplicate cellsize'); return
          end if
          call parse_strict_dp(val_s, grid%cellsize, ok_num)
          if (.not. ok_num) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: bad cellsize'); return
          end if
          has_cs = .true.; hdr_lines = hdr_lines + 1
        case ('nodata_value')
          if (has_nd) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: duplicate nodata_value'); return
          end if
          call parse_strict_dp(val_s, vdp, ok_num)
          if (.not. ok_num) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: bad nodata_value'); return
          end if
          if (abs(vdp) > real(huge(1.0_sp), dp)) then
            close(u); st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: nodata_value out of sp range'); return
          end if
          grid%nodata = real(vdp, sp)
          has_nd = .true.; hdr_lines = hdr_lines + 1
        end select
      case default
        ! Optional nodata_value omitted -> keep current line as pending first raster line.
        if (has_nc .and. has_nr .and. has_x .and. has_y .and. has_cs) then
          have_pending = .true.
          exit
        end if
        close(u)
        st = status_fail(STAT_FORMAT_ERROR, &
             'asc_read_grid: unknown header key ' // scene_sanitize_ascii(key))
        return
      end select
    end do

    if (.not. (has_nc .and. has_nr .and. has_x .and. has_y .and. has_cs)) then
      close(u)
      st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: incomplete ESRI ASCII header')
      return
    end if
    if (grid%ncols < 2 .or. grid%nrows < 2 .or. &
        grid%ncols > SCENE_MAX_DIM .or. grid%nrows > SCENE_MAX_DIM) then
      close(u)
      st = status_fail(STAT_INVALID_ARG, 'asc_read_grid: ncols/nrows out of 2..4096')
      return
    end if
    if (grid%cellsize <= 0.0_dp .or. grid%cellsize > 1.0e12_dp) then
      close(u)
      st = status_fail(STAT_INVALID_ARG, 'asc_read_grid: cellsize must be in (0, 1e12]')
      return
    end if

    allocate(grid%vals(grid%ncols, grid%nrows))
    lpos = 1
    if (.not. have_pending) line = ''
    do j = 1, grid%nrows
      j_south = grid%nrows - j + 1
      got_n = 0
      do while (got_n < grid%ncols)
        call next_ws_token(line, lpos, tok, f1)
        if (.not. f1) then
          line = ''
          read(u, '(a)', advance='no', iostat=ios) line
          if (ios == 0) then
            close(u); deallocate(grid%vals)
            st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: raster line exceeds 16384-char limit')
            return
          end if
          if (ios /= iostat_eor .and. (ios /= iostat_end .or. len_trim(line) == 0)) then
            close(u); deallocate(grid%vals)
            st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: truncated raster data')
            return
          end if
          lpos = 1
          cycle
        end if
        call parse_strict_dp(tok, vdp, ok_num)
        if (.not. ok_num) then
          close(u); deallocate(grid%vals)
          st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: non-numeric raster token')
          return
        end if
        if (abs(vdp) > real(huge(1.0_sp), dp)) then
          close(u); deallocate(grid%vals)
          st = status_fail(STAT_FORMAT_ERROR, 'asc_read_grid: raster value overflows real32')
          return
        end if
        got_n = got_n + 1
        grid%vals(got_n, j_south) = real(vdp, sp)
      end do
    end do

    close(u)
  end subroutine asc_read_grid

  subroutine asc_destroy(grid)
    type(asc_grid_t), intent(inout) :: grid
    if (allocated(grid%vals)) deallocate(grid%vals)
    grid%ncols = 0; grid%nrows = 0
  end subroutine asc_destroy

  !> Compile a local ESRI ASCII Grid (.asc) directly into a SWRLPK01 scene pack
  !> plus provenance.nml sidecar (100% pure Fortran, zero external tools).
  subroutine asc_import_to_scene_pack(asc_path, out_dir, field_name, field_units, &
       pack_checksum, st, examples)
    character(len=*), intent(in), optional :: examples
    character(len=*), intent(in) :: asc_path, out_dir, field_name, field_units
    character(len=8), intent(out) :: pack_checksum
    type(status_t), intent(out) :: st
    type(asc_grid_t) :: ag
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    real(sp) :: vmin, vmax
    real(dp) :: half_cs, c_lon_min, c_lon_max, c_lat_min, c_lat_max
    integer :: i, j, n_valid
    logical :: first_v

    pack_checksum = '00000000'
    if (.not. is_safe_scene_dir(out_dir)) then
      st = status_fail(STAT_INVALID_ARG, 'asc_import_to_scene_pack: unsafe output directory')
      return
    end if
    call asc_read_grid(asc_path, ag, st, examples)
    if (.not. status_is_ok(st)) return

    call scene_init(sc, ag%ncols, ag%nrows, 1, 1, st)
    if (.not. status_is_ok(st)) then
      call asc_destroy(ag); return
    end if

    sc%scene_kind = 'model'
    sc%scene_id = 'esri_asc_import'
    sc%title = 'ESRI ASCII Grid import: ' // scene_sanitize_ascii(asc_path)
    sc%source_desc = 'Local ESRI ASCII Grid (.asc) imported by swirltran'
    sc%dx_m = ag%cellsize
    sc%dy_m = ag%cellsize
    sc%nodata_value = ag%nodata
    sc%field_names(1) = trim(field_name)
    sc%field_units(1) = trim(field_units)
    sc%data(:, :, 1, 1) = ag%vals

    vmin = 0.0_sp; vmax = 1.0_sp; first_v = .true.; n_valid = 0
    do j = 1, ag%nrows
      do i = 1, ag%ncols
        if (.not. scene_is_nodata(ag%vals(i, j), ag%nodata)) then
          n_valid = n_valid + 1
          if (first_v) then
            vmin = ag%vals(i, j); vmax = ag%vals(i, j); first_v = .false.
          else
            if (ag%vals(i, j) < vmin) vmin = ag%vals(i, j)
            if (ag%vals(i, j) > vmax) vmax = ag%vals(i, j)
          end if
        end if
      end do
    end do
    if (n_valid == 0 .or. vmax <= vmin) then
      vmin = 0.0_sp; vmax = 1.0_sp
    end if

    call scene_prov_init_default(prov)
    call sha256_file(asc_path, prov%archive_sha256, st, examples)
    if (status_is_ok(st)) call scene_write(sc, trim(out_dir), st)
    if (.not. status_is_ok(st)) then
      call scene_destroy(sc); call asc_destroy(ag); return
    end if
    pack_checksum = sc%payload_checksum

    prov%product_id = 'ESRI_ASCII_GRID_LOCAL'
    prov%archive_object = scene_sanitize_ascii(asc_path)
    prov%redistribution = 'Local user-supplied ESRI ASCII Grid'
    prov%has_explicit_scale = .true.
    prov%scale_min = vmin
    prov%scale_max = vmax
    prov%scale_units = trim(field_units)
    if (ag%cellsize <= 10.0_dp .and. abs(ag%xll) <= 185.0_dp .and. abs(ag%yll) <= 95.0_dp) then
      half_cs = merge(0.5_dp * ag%cellsize, 0.0_dp, ag%x_is_center)
      c_lon_min = ag%xll - half_cs
      c_lon_max = c_lon_min + real(ag%ncols, dp) * ag%cellsize
      half_cs = merge(0.5_dp * ag%cellsize, 0.0_dp, ag%y_is_center)
      c_lat_min = ag%yll - half_cs
      c_lat_max = c_lat_min + real(ag%nrows, dp) * ag%cellsize
      if (c_lon_min >= -180.0_dp .and. c_lon_max <= 180.0_dp .and. &
          c_lat_min >= -90.0_dp .and. c_lat_max <= 90.0_dp) then
        prov%has_bbox = .true.
        prov%lon_min = c_lon_min
        prov%lon_max = c_lon_max
        prov%lat_min = c_lat_min
        prov%lat_max = c_lat_max
      end if
    end if
    prov%n_times = 1
    prov%valid_utc(1) = 'LOCAL-ASC-IMPORT'
    call scene_write_provenance(prov, trim(out_dir), st)

    call scene_destroy(sc)
    call asc_destroy(ag)
  end subroutine asc_import_to_scene_pack

  !> Quantitative pure-Fortran meteorological & orographic analysis on an offline scene pack.
  subroutine analyze_scene_pack(sc, prov, frame_idx, field_idx, stats)
    type(scene_pack_t), intent(in) :: sc
    type(scene_prov_t), intent(in) :: prov
    integer, intent(in) :: frame_idx, field_idx
    type(radar_stats_t), intent(out) :: stats
    integer :: i, j, f, fld, terr_fld, n_v, idx95
    real(dp) :: val, echo_thr, sum_echo, w, sw, wx, wy, r_mm, sum_r, max_r
    real(dp) :: elev, sum_low, sum_mtn
    real(dp), allocatable :: valid_vals(:)
    character(len=32) :: fn_l
    logical :: is_dbz

    f = max(1, min(sc%nt, frame_idx))
    fld = max(1, min(sc%nfields, field_idx))
    stats%frame_idx = f
    stats%field_idx = fld
    stats%n_total = sc%nx * sc%ny

    fn_l = trim(sc%field_units(fld))
    call to_lower_ascii(fn_l)
    is_dbz = (index(fn_l, 'dbz') > 0)
    if (fld == 1 .and. prov%loaded .and. prov%no_echo_threshold > -1.0e20_sp) then
      echo_thr = real(prov%no_echo_threshold, dp)
    else if (is_dbz) then
      echo_thr = -10.0_dp
    else
      echo_thr = -huge(1.0_dp)
    end if

    ! Locate optional terrain / elevation companion field for orographic split.
    terr_fld = 0
    do i = 1, sc%nfields
      if (i == fld) cycle
      fn_l = trim(sc%field_names(i))
      call to_lower_ascii(fn_l)
      if (index(fn_l, 'terrain') > 0 .or. index(fn_l, 'elev') > 0 .or. &
          index(fn_l, 'dem') > 0) then
        terr_fld = i
        exit
      end if
    end do

    allocate(valid_vals(stats%n_total))
    n_v = 0
    sum_echo = 0.0_dp; sw = 0.0_dp; wx = 0.0_dp; wy = 0.0_dp
    sum_r = 0.0_dp; max_r = 0.0_dp
    sum_low = 0.0_dp; sum_mtn = 0.0_dp

    do j = 1, sc%ny
      do i = 1, sc%nx
        if (scene_is_nodata(sc%data(i, j, fld, f), sc%nodata_value)) then
          stats%n_nodata = stats%n_nodata + 1
          cycle
        end if
        val = real(sc%data(i, j, fld, f), dp)
        n_v = n_v + 1
        valid_vals(n_v) = val
        if (n_v == 1) then
          stats%min_valid = val; stats%max_valid = val
        else
          if (val < stats%min_valid) stats%min_valid = val
          if (val > stats%max_valid) stats%max_valid = val
        end if

        if (val > echo_thr) then
          stats%n_echo = stats%n_echo + 1
          sum_echo = sum_echo + val
          if (echo_thr > -1.0e20_dp) then
            w = max(1.0e-3_dp, val - echo_thr)
            sw = sw + w
            wx = wx + w * real(i, dp)
            wy = wy + w * real(j, dp)
          end if

          if (is_dbz) then
            r_mm = marshall_palmer_mmhr(val)
            sum_r = sum_r + r_mm
            if (r_mm > max_r) max_r = r_mm
          end if

          if (terr_fld > 0) then
            if (.not. scene_is_nodata(sc%data(i, j, terr_fld, f), sc%nodata_value)) then
              elev = real(sc%data(i, j, terr_fld, f), dp)
              if (elev >= 250.0_dp) then
                stats%n_mountain_echo = stats%n_mountain_echo + 1
                sum_mtn = sum_mtn + val
              else
                stats%n_lowland_echo = stats%n_lowland_echo + 1
                sum_low = sum_low + val
              end if
            end if
          end if
        end if
      end do
    end do

    if (n_v > 0 .and. echo_thr <= -1.0e20_dp) then
      ! Weight non-dBZ generic fields relative to stats%min_valid to avoid ULP cancellation.
      do j = 1, sc%ny
        do i = 1, sc%nx
          if (scene_is_nodata(sc%data(i, j, fld, f), sc%nodata_value)) cycle
          val = real(sc%data(i, j, fld, f), dp)
          w = max(1.0e-3_dp, val - stats%min_valid)
          sw = sw + w
          wx = wx + w * real(i, dp)
          wy = wy + w * real(j, dp)
        end do
      end do
    end if

    stats%n_valid = n_v
    if (stats%n_total > 0) then
      stats%nodata_frac = real(stats%n_nodata, dp) / real(stats%n_total, dp)
    end if
    if (n_v > 0) then
      stats%echo_frac = real(stats%n_echo, dp) / real(n_v, dp)
      call sort_dp(valid_vals, 1, n_v)
      idx95 = max(1, min(n_v, ceiling(0.95_dp * real(n_v, dp))))
      stats%p95_valid = valid_vals(idx95)
    end if
    if (stats%n_echo > 0) then
      stats%mean_echo = sum_echo / real(stats%n_echo, dp)
      stats%mean_rain_mmhr = sum_r / real(stats%n_echo, dp)
      stats%max_rain_mmhr = max_r
    end if
    if (sw > 0.0_dp) then
      stats%centroid_ix = wx / sw
      stats%centroid_iy = wy / sw
      if (prov%loaded .and. prov%has_bbox) then
        stats%has_latlon = .true.
        stats%centroid_lon = prov%lon_min + ((stats%centroid_ix - 0.5_dp) / real(sc%nx, dp)) * &
             (prov%lon_max - prov%lon_min)
        stats%centroid_lat = prov%lat_min + ((stats%centroid_iy - 0.5_dp) / real(sc%ny, dp)) * &
             (prov%lat_max - prov%lat_min)
      end if
    end if
    if (terr_fld > 0 .and. (stats%n_lowland_echo > 0 .or. stats%n_mountain_echo > 0)) then
      stats%has_orography = .true.
      if (stats%n_lowland_echo > 0) stats%mean_lowland_dbz = sum_low / real(stats%n_lowland_echo, dp)
      if (stats%n_mountain_echo > 0) stats%mean_mountain_dbz = sum_mtn / real(stats%n_mountain_echo, dp)
    end if
    deallocate(valid_vals)
  end subroutine analyze_scene_pack

  !> Emit a 1957-style 80-column quantitative meteorological report for an offline pack.
  subroutine write_radar_analysis(unit_no, sc, prov, s)
    integer, intent(in) :: unit_no
    type(scene_pack_t), intent(in) :: sc
    type(scene_prov_t), intent(in) :: prov
    type(radar_stats_t), intent(in) :: s

    write(unit_no, '(a)') '========================================================================'
    write(unit_no, '(a)') 'SWIRLTRAN QUANTITATIVE SCENE-PACK ANALYSIS'
    write(unit_no, '(a)') '------------------------------------------------------------------------'
    write(unit_no, '(a,a,a,a,a,i0,a,i0,a,i0,a,i0)') &
         'pack: [', scene_kind_badge(sc%scene_kind), '] ', scene_sanitize_ascii(sc%scene_id), &
         '  grid=', sc%nx, 'x', sc%ny, '  frame=', s%frame_idx, '/', sc%nt
    write(unit_no, '(a,a,a,a,a,a)') &
         'field: ', scene_sanitize_ascii(sc%field_names(s%field_idx)), &
         ' (', scene_sanitize_ascii(sc%field_units(s%field_idx)), &
         ')  checksum=0x', scene_sanitize_ascii(sc%payload_checksum)
    if (prov%loaded .and. s%frame_idx >= 1 .and. &
        s%frame_idx <= min(prov%n_times, size(prov%valid_utc))) then
      write(unit_no, '(a,a,a,a)') 'valid_utc: ', scene_sanitize_ascii(prov%valid_utc(s%frame_idx)), &
           '  product: ', scene_sanitize_ascii(prov%product_id)
    end if
    write(unit_no, '(a,i0,a,i0,a,f5.1,a,i0,a,f5.1,a)') &
         'cells: valid=', s%n_valid, '  echo=', s%n_echo, ' (', 100.0_dp * s%echo_frac, &
         '%)  no_cov=', s%n_nodata, ' (', 100.0_dp * s%nodata_frac, '%)'
    write(unit_no, '(a,f10.2,a,f10.2,a,f10.2,a,f10.2)') &
         'range: min=', s%min_valid, '  p95=', s%p95_valid, &
         '  max=', s%max_valid, '  mean_echo=', s%mean_echo
    if (s%max_rain_mmhr > 0.0_dp) then
      write(unit_no, '(a,f9.3,a,f9.2,a)') &
           'Marshall-Palmer (Z=200 R^1.6): mean_echo=', s%mean_rain_mmhr, &
           ' mm/hr   peak=', s%max_rain_mmhr, ' mm/hr'
    end if
    if (s%has_latlon) then
      write(unit_no, '(a,f7.2,a,f7.2,a,f8.4,a,f9.4,a)') &
           'echo centroid: cell=(', s%centroid_ix, ',', s%centroid_iy, &
           ')  pos=(', s%centroid_lat, 'N, ', s%centroid_lon, 'E)'
    else if (s%n_echo > 0) then
      write(unit_no, '(a,f7.2,a,f7.2,a)') &
           'echo centroid: cell=(', s%centroid_ix, ',', s%centroid_iy, ')'
    end if
    if (s%has_orography) then
      write(unit_no, '(a,f6.2,a,i0,a,f6.2,a,i0,a)') &
           'orography split: lowland(<250m)=', s%mean_lowland_dbz, ' (n=', s%n_lowland_echo, &
           ')  mountain(>=250m)=', s%mean_mountain_dbz, ' (n=', s%n_mountain_echo, ')'
    end if
    write(unit_no, '(a)') '========================================================================'
  end subroutine write_radar_analysis

  !> Iterative in-place heapsort: guaranteed O(N log N) time and O(1) stack depth.
  pure subroutine sort_dp(a, lo, hi)
    real(dp), intent(inout) :: a(:)
    integer, intent(in) :: lo, hi
    integer :: n, start, root, child, swap_idx, end_idx
    real(dp) :: tmp

    n = hi - lo + 1
    if (n <= 1) return
    do start = n / 2, 1, -1
      root = start
      do while (2 * root <= n)
        child = 2 * root
        swap_idx = root
        if (a(lo + swap_idx - 1) < a(lo + child - 1)) swap_idx = child
        if (child + 1 <= n) then
          if (a(lo + swap_idx - 1) < a(lo + child)) swap_idx = child + 1
        end if
        if (swap_idx == root) exit
        tmp = a(lo + root - 1)
        a(lo + root - 1) = a(lo + swap_idx - 1)
        a(lo + swap_idx - 1) = tmp
        root = swap_idx
      end do
    end do
    do end_idx = n, 2, -1
      tmp = a(lo)
      a(lo) = a(lo + end_idx - 1)
      a(lo + end_idx - 1) = tmp
      root = 1
      do while (2 * root <= end_idx - 1)
        child = 2 * root
        swap_idx = root
        if (a(lo + swap_idx - 1) < a(lo + child - 1)) swap_idx = child
        if (child + 1 <= end_idx - 1) then
          if (a(lo + swap_idx - 1) < a(lo + child)) swap_idx = child + 1
        end if
        if (swap_idx == root) exit
        tmp = a(lo + root - 1)
        a(lo + root - 1) = a(lo + swap_idx - 1)
        a(lo + swap_idx - 1) = tmp
        root = swap_idx
      end do
    end do
  end subroutine sort_dp

  !> Bilinearly resample an ESRI ASCII Grid onto target grid (nx, ny) in dp,
  !> preserving south-to-north row ordering (j=1 south .. j=ny north) and
  !> substituting valid neighbors for any NODATA corners.
  pure subroutine asc_resample_bilinear(ag, nx, ny, out_vals, valid_min, valid_max)
    type(asc_grid_t), intent(in) :: ag
    integer, intent(in) :: nx, ny
    real(dp), intent(out) :: out_vals(nx, ny)
    real(dp), intent(out) :: valid_min, valid_max
    integer :: i, j, i0, i1, j0, j1, nval
    real(dp) :: u, v, fx, fy, v00, v10, v01, v11, wsum, acc, w00, w10, w01, w11
    real(dp) :: vmin, vmax
    logical :: first_v, ok00, ok10, ok01, ok11

    vmin = 0.0_dp; vmax = 1.0_dp; first_v = .true.; nval = 0
    do j = 1, ag%nrows
      do i = 1, ag%ncols
        if (.not. scene_is_nodata(ag%vals(i, j), ag%nodata)) then
          nval = nval + 1
          if (first_v) then
            vmin = real(ag%vals(i, j), dp); vmax = vmin; first_v = .false.
          else
            vmin = min(vmin, real(ag%vals(i, j), dp))
            vmax = max(vmax, real(ag%vals(i, j), dp))
          end if
        end if
      end do
    end do
    valid_min = vmin
    valid_max = vmax
    if (nval == 0) then
      out_vals = 0.0_dp
      return
    end if

    do j = 1, ny
      if (ny > 1) then
        v = 1.0_dp + real(j - 1, dp) * real(ag%nrows - 1, dp) / real(ny - 1, dp)
      else
        v = 1.0_dp
      end if
      j0 = max(1, min(ag%nrows - 1, int(floor(v))))
      j1 = min(ag%nrows, j0 + 1)
      fy = max(0.0_dp, min(1.0_dp, v - real(j0, dp)))
      do i = 1, nx
        if (nx > 1) then
          u = 1.0_dp + real(i - 1, dp) * real(ag%ncols - 1, dp) / real(nx - 1, dp)
        else
          u = 1.0_dp
        end if
        i0 = max(1, min(ag%ncols - 1, int(floor(u))))
        i1 = min(ag%ncols, i0 + 1)
        fx = max(0.0_dp, min(1.0_dp, u - real(i0, dp)))

        ok00 = .not. scene_is_nodata(ag%vals(i0, j0), ag%nodata)
        ok10 = .not. scene_is_nodata(ag%vals(i1, j0), ag%nodata)
        ok01 = .not. scene_is_nodata(ag%vals(i0, j1), ag%nodata)
        ok11 = .not. scene_is_nodata(ag%vals(i1, j1), ag%nodata)
        v00 = real(ag%vals(i0, j0), dp)
        v10 = real(ag%vals(i1, j0), dp)
        v01 = real(ag%vals(i0, j1), dp)
        v11 = real(ag%vals(i1, j1), dp)

        w00 = (1.0_dp - fx) * (1.0_dp - fy)
        w10 = fx * (1.0_dp - fy)
        w01 = (1.0_dp - fx) * fy
        w11 = fx * fy
        wsum = 0.0_dp; acc = 0.0_dp
        if (ok00) then; wsum = wsum + w00; acc = acc + w00 * v00; end if
        if (ok10) then; wsum = wsum + w10; acc = acc + w10 * v10; end if
        if (ok01) then; wsum = wsum + w01; acc = acc + w01 * v01; end if
        if (ok11) then; wsum = wsum + w11; acc = acc + w11 * v11; end if
        if (wsum > 1.0e-12_dp) then
          out_vals(i, j) = acc / wsum
        else
          out_vals(i, j) = vmin
        end if
      end do
    end do
  end subroutine asc_resample_bilinear

  !> Convert an imported ESRI .asc elevation/bathymetry raster into a well-balanced
  !> shallow-water bottom topography field b(nx, ny) in [0, 0.72 * h0].
  pure subroutine asc_to_bathymetry(ag, nx, ny, h0, b_out)
    type(asc_grid_t), intent(in) :: ag
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: h0
    real(dp), intent(out) :: b_out(nx, ny)
    real(dp) :: vmin, vmax, span, norm_v
    integer :: i, j

    call asc_resample_bilinear(ag, nx, ny, b_out, vmin, vmax)
    span = vmax - vmin
    if (span <= 1.0e-12_dp) then
      b_out = 0.0_dp
      return
    end if
    do j = 1, ny
      do i = 1, nx
        norm_v = max(0.0_dp, min(1.0_dp, (b_out(i, j) - vmin) / span))
        b_out(i, j) = 0.72_dp * h0 * norm_v
      end do
    end do
  end subroutine asc_to_bathymetry

  !> Convert an imported ESRI .asc elevation raster into a staggered MAC solid
  !> obstacle mask (0 = solid terrain above frac_thresh, 1 = fluid), keeping a
  !> safe margin around the domain boundary and bottom smoke jet emitter.
  pure subroutine asc_to_obstacle_mask(ag, nx, ny, frac_thresh, mask_out)
    type(asc_grid_t), intent(in) :: ag
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: frac_thresh
    integer, intent(out) :: mask_out(nx, ny)
    real(dp), allocatable :: elev(:, :)
    real(dp) :: vmin, vmax, span, norm_v, thresh
    integer :: i, j, j_top, margin_x, margin_bot

    allocate(elev(nx, ny))
    call asc_resample_bilinear(ag, nx, ny, elev, vmin, vmax)
    mask_out = 1
    span = vmax - vmin
    if (span <= 1.0e-12_dp) then
      deallocate(elev)
      return
    end if
    thresh = max(0.05_dp, min(0.95_dp, frac_thresh))
    margin_x = max(2, nx / 16)
    margin_bot = max(4, ny / 6)

    do j = 1, ny
      ! MAC smoke uses top-down display row index j_top = 1 (north) .. ny (south).
      j_top = ny - j + 1
      if (j_top < 3 .or. j_top > ny - margin_bot) cycle
      do i = 1 + margin_x, nx - margin_x
        norm_v = (elev(i, j) - vmin) / span
        if (norm_v >= thresh) mask_out(i, j_top) = 0
      end do
    end do
    deallocate(elev)
  end subroutine asc_to_obstacle_mask

  !> Accept the three scalar-array metadata keys in any order. Consume
  !> the entire dictionary so absent or duplicate keys cannot change layout.
  subroutine parse_npy_header(hdr, dims, ndim, is_fortran, is_f64, st)
    character(len=*), intent(in) :: hdr
    integer, intent(out) :: dims(4), ndim
    logical, intent(out) :: is_fortran, is_f64
    type(status_t), intent(out) :: st
    integer :: pos, first
    logical :: seen_dtype, seen_order, seen_shape, ok
    character(len=:), allocatable :: key, dtype

    st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: invalid dtype, order or shape dictionary')
    dims = 1; ndim = 0
    is_fortran = .false.; is_f64 = .false.
    seen_dtype = .false.; seen_order = .false.; seen_shape = .false.
    pos = 1
    if (hdr(len(hdr):) /= achar(10)) return
    if (.not. consume('{')) return
    do
      key = quoted_word()
      if (.not. consume(':')) return
      select case (key)
      case ('descr')
        if (seen_dtype) return
        dtype = quoted_word()
        select case (dtype)
        case ('<f4', '=f4', 'f4')
          is_f64 = .false.
        case ('<f8', '=f8', 'f8')
          is_f64 = .true.
        case default
          st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: expected little-endian float32 or float64')
          return
        end select
        seen_dtype = .true.
      case ('fortran_order')
        if (seen_order) return
        is_fortran = consume('True')
        if (.not. is_fortran) then
          if (.not. consume('False')) return
        end if
        seen_order = .true.
      case ('shape')
        if (seen_shape) return
        if (.not. consume('(')) return
        do
          if (consume(')')) exit
          if (ndim == size(dims)) return
          first = pos
          do while (pos < len(hdr))
            if (hdr(pos:pos) < '0' .or. hdr(pos:pos) > '9') exit
            pos = pos + 1
          end do
          if (pos == first) return
          ndim = ndim + 1
          call parse_strict_int(hdr(first:pos-1), dims(ndim), ok)
          if (.not. ok .or. dims(ndim) < 1) return
          if (consume(')')) exit
          if (.not. consume(',')) return
        end do
        if (ndim < 2) return
        seen_shape = .true.
      case default
        return
      end select
      if (consume('}')) exit
      if (.not. consume(',')) return
      if (consume('}')) exit
    end do
    if (.not. (seen_dtype .and. seen_order .and. seen_shape)) return
    if (len_trim(hdr(pos:len(hdr)-1)) /= 0) return
    st = status_ok()

  contains
    subroutine skip_spaces()
      do while (pos < len(hdr))
        if (hdr(pos:pos) /= ' ' .and. hdr(pos:pos) /= achar(9)) exit
        pos = pos + 1
      end do
    end subroutine skip_spaces

    logical function consume(word)
      character(len=*), intent(in) :: word
      call skip_spaces()
      consume = .false.
      if (pos + len(word) > len(hdr)) return
      consume = hdr(pos:pos + len(word) - 1) == word
      if (consume) pos = pos + len(word)
    end function consume

    function quoted_word() result(word)
      character(len=:), allocatable :: word
      character :: quote
      integer :: n
      call skip_spaces()
      word = ''
      quote = hdr(pos:pos)
      if (quote /= "'" .and. quote /= '"') return
      pos = pos + 1
      n = index(hdr(pos:), quote) - 1
      if (n < 1) return
      if (index(hdr(pos:pos+n-1), ' ') > 0) return
      word = hdr(pos:pos+n-1)
      pos = pos + n + 1
    end function quoted_word
  end subroutine parse_npy_header

  !> Read a NumPy .npy v1.0/v2.0/v3.0 tensor (2D/3D/4D, little-endian float32 or float64)
  !> directly into a swirltran scene_pack_t + provenance sidecar (100% pure Fortran 2018).
  !> Supports C-order and Fortran-order tensors from Hugging Face, PyTorch, JAX, and SciPy.
  subroutine npy_read_to_scene_pack(path, field_name, field_units, sc, prov, st)
    character(len=*), intent(in) :: path, field_name, field_units
    type(scene_pack_t), intent(out) :: sc
    type(scene_prov_t), intent(out) :: prov
    type(status_t), intent(out) :: st
    integer :: u, ios, maj, minv, hdr_len, ndim, dims(4), i, j, c, t, nx, ny, nf, nt
    integer, parameter :: BLOCK_LEN = 4096
    integer :: n, k, offset, rem_idx
    integer(i64) :: n_elems, file_len, data_pos
    character(len=1) :: magic(6), ver(2), hl2(2), hl4(4)
    character(len=1), allocatable :: hdr_bytes(:)
    character(len=:), allocatable :: hdr
    logical :: is_fortran, is_f64, first_v
    integer(i32) :: raw32(BLOCK_LEN)
    integer(i64) :: raw64(BLOCK_LEN)
    real(sp) :: v_sp, vmin, vmax
    real(dp) :: v_dp

    st = status_ok()
    call scene_prov_init_default(prov)
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'npy_read_to_scene_pack: unsafe file path')
      return
    end if

    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'npy_read_to_scene_pack: cannot open ' // trim(path))
      return
    end if

    read(u, iostat=ios) magic, ver
    if (ios /= 0) then
      close(u); st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: incomplete NumPy signature'); return
    end if
    if (iachar(magic(1)) /= 147 .or. magic(2) /= 'N' .or. &
        magic(3) /= 'U' .or. magic(4) /= 'M' .or. magic(5) /= 'P' .or. magic(6) /= 'Y') then
      close(u)
      st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: invalid NumPy .npy magic')
      return
    end if

    maj = iachar(ver(1))
    minv = iachar(ver(2))
    if (minv /= 0) then
      close(u); st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: unsupported .npy minor version'); return
    end if
    if (maj == 1) then
      read(u, iostat=ios) hl2
      if (ios /= 0) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: truncated v1 header'); return
      end if
      hdr_len = iachar(hl2(1)) + 256 * iachar(hl2(2))
    else if (maj == 2 .or. maj == 3) then
      read(u, iostat=ios) hl4
      if (ios /= 0) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: truncated v2/v3 header'); return
      end if
      if (iachar(hl4(3)) /= 0 .or. iachar(hl4(4)) /= 0) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: invalid .npy header length'); return
      end if
      hdr_len = iachar(hl4(1)) + 256 * iachar(hl4(2))
    else
      close(u)
      st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: unsupported .npy version')
      return
    end if
    if (hdr_len < 16 .or. hdr_len > 65535) then
      close(u)
      st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: invalid .npy header length')
      return
    end if

    allocate(hdr_bytes(hdr_len))
    read(u, iostat=ios) hdr_bytes
    if (ios /= 0) then
      close(u); deallocate(hdr_bytes)
      st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: truncated .npy header dict')
      return
    end if
    allocate(character(len=hdr_len) :: hdr)
    do i = 1, hdr_len
      hdr(i:i) = hdr_bytes(i)
    end do
    deallocate(hdr_bytes)

    call parse_npy_header(hdr, dims, ndim, is_fortran, is_f64, st)
    if (.not. status_is_ok(st)) then
      close(u); return
    end if

    if (ndim == 2) then
      nt = 1; nf = 1; ny = dims(1); nx = dims(2)
    else if (ndim == 3) then
      nt = dims(1); nf = 1; ny = dims(2); nx = dims(3)
    else if (ndim == 4) then
      nt = dims(1); nf = dims(2); ny = dims(3); nx = dims(4)
    else
      close(u)
      st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: need 2D, 3D, or 4D tensor')
      return
    end if

    if (nx < 2 .or. ny < 2 .or. nx > SCENE_MAX_DIM .or. ny > SCENE_MAX_DIM .or. &
        nf < 1 .or. nf > SCENE_MAX_FIELDS .or. nt < 1 .or. nt > SCENE_MAX_FRAMES) then
      close(u)
      st = status_fail(STAT_INVALID_ARG, 'npy_read_to_scene_pack: tensor dimensions exceed safety bounds')
      return
    end if

    ! Validate the exact extent before allocating even the destination array.
    n_elems = int(nx, i64) * ny * nf * nt
    inquire(unit=u, size=file_len, pos=data_pos, iostat=ios)
    if (ios /= 0) then
      close(u); st = status_fail(STAT_IO_ERROR, 'npy_read_to_scene_pack: cannot check file length'); return
    end if
    if (file_len - (data_pos - 1_i64) /= n_elems * merge(8_i64, 4_i64, is_f64)) then
      close(u); st = status_fail(STAT_FORMAT_ERROR, 'npy_read_to_scene_pack: payload length mismatch'); return
    end if
    call scene_init(sc, nx, ny, nt, nf, st)
    if (.not. status_is_ok(st)) then
      close(u)
      return
    end if

    ! scene_init caps the product at 64 million. Stream blocks in file order
    ! instead of holding a second complete tensor alongside the scene.
    vmin = 0.0_sp; vmax = 1.0_sp; first_v = .true.
    do offset = 0, int(n_elems) - 1, BLOCK_LEN
      n = min(BLOCK_LEN, int(n_elems) - offset)
      if (is_f64) then
        read(u, iostat=ios) raw64(:n)
      else
        read(u, iostat=ios) raw32(:n)
      end if
      if (ios /= 0) then
        close(u); call scene_destroy(sc)
        st = status_fail(STAT_IO_ERROR, 'npy_read_to_scene_pack: incomplete payload read')
        return
      end if
      do k = 1, n
        ! Missing dimensions in (t, channel, y, x) have extent one.
        rem_idx = offset + k - 1
        if (is_fortran) then
          t = mod(rem_idx, nt) + 1; rem_idx = rem_idx / nt
          c = mod(rem_idx, nf) + 1; rem_idx = rem_idx / nf
          j = ny - mod(rem_idx, ny)
          i = rem_idx / ny + 1
        else
          i = mod(rem_idx, nx) + 1; rem_idx = rem_idx / nx
          j = ny - mod(rem_idx, ny); rem_idx = rem_idx / ny
          c = mod(rem_idx, nf) + 1
          t = rem_idx / nf + 1
        end if
        ! Inspect IEEE exponent bits before any floating-point operation,
        ! including comparisons on signaling NaNs in debug builds.
        sc%data(i, j, c, t) = sc%nodata_value
        if (is_f64) then
          if (ibits(raw64(k), 52, 11) == 2047_i64) cycle
          v_dp = transfer(raw64(k), 0.0_dp)
          if (abs(v_dp) > real(huge(1.0_sp), dp)) cycle
          v_sp = real(v_dp, sp)
        else
          if (ibits(raw32(k), 23, 8) == 255_i32) cycle
          v_sp = transfer(raw32(k), 0.0_sp)
        end if
        sc%data(i, j, c, t) = v_sp
        if (c /= 1 .or. scene_is_nodata(v_sp, sc%nodata_value)) cycle
        if (first_v) then
          vmin = v_sp; vmax = v_sp; first_v = .false.
        else
          vmin = min(vmin, v_sp); vmax = max(vmax, v_sp)
        end if
      end do
    end do
    close(u)

    if (first_v .or. vmax <= vmin) then
      vmin = 0.0_sp; vmax = 1.0_sp
    end if

    sc%scene_kind = 'model'
    sc%scene_id = 'npy_tensor_import'
    sc%title = 'NumPy .npy tensor: ' // scene_sanitize_ascii(path)
    sc%source_desc = 'Local NumPy .npy tensor'
    do c = 1, nf
      if (c == 1) then
        sc%field_names(c) = trim(field_name)
      else
        write(sc%field_names(c), '(a,a,i0)') field_name(:min(len_trim(field_name), len(sc%field_names(c))-2)), '_', c
      end if
      sc%field_units(c) = trim(field_units)
    end do

    prov%loaded = .true.
    prov%product_id = 'NUMPY_NPY_LOCAL'
    prov%archive_object = scene_sanitize_ascii(path)
    sc%payload_checksum = scene_compute_checksum(sc)
    call sha256_file(path, prov%archive_sha256, st)
    if (.not. status_is_ok(st)) then
      call scene_destroy(sc); return
    end if
    prov%redistribution = 'Local user-supplied NumPy .npy scientific tensor'
    prov%has_explicit_scale = .true.
    prov%scale_min = vmin
    prov%scale_max = vmax
    prov%scale_units = trim(field_units)
    prov%n_times = min(nt, size(prov%valid_utc))
    do t = 1, prov%n_times
      write(prov%valid_utc(t), '(a,i4.4)') 'NPY-FRAME-', t
    end do
  end subroutine npy_read_to_scene_pack

  !> Compile a local NumPy .npy tensor directly into a versioned SWRLPK01 scene pack.
  subroutine npy_import_to_scene_pack(npy_path, out_dir, field_name, field_units, &
       pack_checksum, st)
    character(len=*), intent(in) :: npy_path, out_dir, field_name, field_units
    character(len=8), intent(out) :: pack_checksum
    type(status_t), intent(out) :: st
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov

    pack_checksum = '00000000'
    if (.not. is_safe_scene_dir(out_dir)) then
      st = status_fail(STAT_INVALID_ARG, 'npy_import_to_scene_pack: unsafe output directory')
      return
    end if
    call npy_read_to_scene_pack(npy_path, field_name, field_units, sc, prov, st)
    if (.not. status_is_ok(st)) return

    call scene_write(sc, trim(out_dir), st)
    if (.not. status_is_ok(st)) then
      call scene_destroy(sc)
      return
    end if
    pack_checksum = sc%payload_checksum
    call scene_write_provenance(prov, trim(out_dir), st)
    call scene_destroy(sc)
  end subroutine npy_import_to_scene_pack

  pure subroutine next_csv_cell(line, pos, sep, tok, found, trailing_empty)
    character(len=*), intent(in) :: line
    character(len=1), intent(in) :: sep
    integer, intent(inout) :: pos
    character(len=*), intent(out) :: tok
    logical, intent(out) :: found
    logical, intent(inout) :: trailing_empty
    integer :: n, i0, i1, k

    tok = ''; found = .false.
    n = len_trim(line)
    do while (n > 0)
      if (iachar(line(n:n)) /= 13 .and. line(n:n) /= ' ') exit
      n = n - 1
    end do
    if (pos > n) then
      if (trailing_empty) then
        trailing_empty = .false.
        found = .true.
      end if
      return
    end if
    i0 = pos
    do while (pos <= n)
      if (line(pos:pos) == sep) exit
      pos = pos + 1
    end do
    i1 = pos - 1
    if (pos <= n) then
      pos = pos + 1
      trailing_empty = (pos > n)
    else
      trailing_empty = .false.
    end if
    ! Trim leading/trailing spaces, tabs, and CR.
    do while (i0 <= i1)
      if (line(i0:i0) /= ' ' .and. iachar(line(i0:i0)) /= 9 .and. iachar(line(i0:i0)) /= 13) exit
      i0 = i0 + 1
    end do
    do while (i1 >= i0)
      if (line(i1:i1) /= ' ' .and. iachar(line(i1:i1)) /= 9 .and. iachar(line(i1:i1)) /= 13) exit
      i1 = i1 - 1
    end do
    if (i0 <= i1) then
      k = min(i1, i0 + len(tok) - 1)
      tok = line(i0:k)
    end if
    found = .true.
  end subroutine next_csv_cell

  pure function is_missing_token(tok) result(is_miss)
    character(len=*), intent(in) :: tok
    logical :: is_miss
    character(len=len(tok)) :: low
    low = trim(tok)
    call to_lower_ascii(low)
    is_miss = (len_trim(low) == 0 .or. trim(low) == 'nan' .or. trim(low) == 'na' .or. &
               trim(low) == 'null' .or. trim(low) == 'mm' .or. trim(low) == 'nodata')
  end function is_missing_token

  !> Read a universal 2D gridded CSV/TSV matrix (home sensors, R, Excel, Python) into
  !> a swirltran scene_pack_t + provenance sidecar in 100% pure Fortran 2018.
  subroutine csv_read_to_scene_pack(path, field_name, field_units, sc, prov, st)
    character(len=*), intent(in) :: path, field_name, field_units
    type(scene_pack_t), intent(out) :: sc
    type(scene_prov_t), intent(out) :: prov
    type(status_t), intent(out) :: st
    integer :: u, ios, nrows, ncols, row_cols, j, i, pos, n_valid
    character(len=16384) :: line
    character(len=64) :: tok
    character(len=1) :: sep
    logical :: found, ok_num, has_sep, first_v, is_hdr, has_header, trail_empty, p2_hdr_done, has_number
    real(dp) :: vdp
    real(sp) :: vsp, vmin, vmax

    st = status_ok()
    call scene_prov_init_default(prov)
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'csv_read_to_scene_pack: unsafe file path')
      return
    end if

    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'csv_read_to_scene_pack: cannot open ' // trim(path))
      return
    end if

    ! Pass 1: detect delimiter, skip # comments and optional text header, count rows & cols.
    sep = ','
    has_sep = .false.
    has_header = .false.
    nrows = 0
    ncols = 0
    do
      line = ''
      read(u, '(a)', advance='no', iostat=ios) line
      if (ios == 0) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'csv_read_to_scene_pack: line exceeds 16384 chars'); return
      else if (ios == iostat_end .and. len_trim(line) == 0) then
        exit
      else if (ios /= iostat_eor .and. ios /= iostat_end) then
        close(u); st = status_fail(STAT_IO_ERROR, 'csv_read_to_scene_pack: read error'); return
      end if
      pos = 1
      do while (pos <= len_trim(line))
        if (line(pos:pos) /= ' ' .and. iachar(line(pos:pos)) /= 9 .and. iachar(line(pos:pos)) /= 13) exit
        pos = pos + 1
      end do
      if (pos > len_trim(line)) cycle
      if (line(pos:pos) == '#') cycle

      if (.not. has_sep) then
        if (index(line, ',') > 0) then
          sep = ','
        else if (index(line, achar(9)) > 0) then
          sep = achar(9)
        else if (index(line, ';') > 0) then
          sep = ';'
        else
          sep = ' '
        end if
        has_sep = .true.
      end if

      ! Count cells and check if first non-comment line is a non-numeric column header.
      row_cols = 0
      is_hdr = .false.
      has_number = .false.
      trail_empty = .false.
      pos = 1
      do
        if (sep == ' ') then
          call next_ws_token(line, pos, tok, found)
        else
          call next_csv_cell(line, pos, sep, tok, found, trail_empty)
        end if
        if (.not. found) exit
        row_cols = row_cols + 1
        if (nrows == 0 .and. (.not. has_header) .and. (.not. is_missing_token(tok))) then
          call parse_strict_dp(tok, vdp, ok_num)
          if (.not. ok_num) is_hdr = .true.
          if (ok_num) has_number = .true.
        end if
      end do
      if (nrows == 0 .and. (.not. has_header) .and. is_hdr) then
        if (has_number) then
          close(u); st = status_fail(STAT_FORMAT_ERROR, 'csv_read_to_scene_pack: mixed numeric and text first row'); return
        end if
        has_header = .true.
        cycle
      end if
      if (row_cols < 2 .or. row_cols > SCENE_MAX_DIM) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'csv_read_to_scene_pack: invalid column count'); return
      end if
      if (ncols == 0) then
        ncols = row_cols
      else if (row_cols /= ncols) then
        close(u); st = status_fail(STAT_FORMAT_ERROR, 'csv_read_to_scene_pack: ragged CSV row width'); return
      end if
      nrows = nrows + 1
      if (nrows > SCENE_MAX_DIM) then
        close(u); st = status_fail(STAT_INVALID_ARG, 'csv_read_to_scene_pack: row count exceeds 4096'); return
      end if
    end do

    if (nrows < 2 .or. ncols < 2) then
      close(u)
      st = status_fail(STAT_FORMAT_ERROR, 'csv_read_to_scene_pack: need at least 2x2 numeric grid')
      return
    end if

    call scene_init(sc, ncols, nrows, 1, 1, st)
    if (.not. status_is_ok(st)) then
      close(u); return
    end if

    ! Pass 2: parse exact values into south-to-north scene grid.
    rewind(u, iostat=ios)
    if (ios /= 0) then
      close(u); call scene_destroy(sc)
      st = status_fail(STAT_IO_ERROR, 'csv_read_to_scene_pack: cannot rewind grid'); return
    end if
    j = 0
    p2_hdr_done = (.not. has_header)
    vmin = 0.0_sp; vmax = 1.0_sp; first_v = .true.; n_valid = 0
    do
      line = ''
      read(u, '(a)', advance='no', iostat=ios) line
      if (ios == iostat_end .and. len_trim(line) == 0) exit
      if (ios /= iostat_eor .and. ios /= iostat_end) then
        close(u); call scene_destroy(sc)
        st = status_fail(STAT_IO_ERROR, 'csv_read_to_scene_pack: cannot reread grid'); return
      end if
      pos = 1
      do while (pos <= len_trim(line))
        if (line(pos:pos) /= ' ' .and. iachar(line(pos:pos)) /= 9 .and. iachar(line(pos:pos)) /= 13) exit
        pos = pos + 1
      end do
      if (pos > len_trim(line)) cycle
      if (line(pos:pos) == '#') cycle

      ! Skip the exact header row detected in Pass 1.
      if (.not. p2_hdr_done) then
        p2_hdr_done = .true.
        cycle
      end if

      j = j + 1
      if (j > nrows) exit
      pos = 1
      trail_empty = .false.
      do i = 1, ncols + 1
        if (sep == ' ') then
          call next_ws_token(line, pos, tok, found)
        else
          call next_csv_cell(line, pos, sep, tok, found, trail_empty)
        end if
        if (found .neqv. (i <= ncols)) then
          close(u); call scene_destroy(sc)
          st = status_fail(STAT_FORMAT_ERROR, 'csv_read_to_scene_pack: column count changed during read'); return
        end if
        if (.not. found) exit
        if (is_missing_token(tok)) then
          sc%data(i, nrows - j + 1, 1, 1) = sc%nodata_value
        else
          call parse_strict_dp(tok, vdp, ok_num)
          if (.not. ok_num .or. abs(vdp) > real(huge(1.0_sp), dp)) then
            close(u); call scene_destroy(sc)
            st = status_fail(STAT_FORMAT_ERROR, 'csv_read_to_scene_pack: non-numeric cell in CSV')
            return
          end if
          vsp = real(vdp, sp)
          sc%data(i, nrows - j + 1, 1, 1) = vsp
          if (scene_is_nodata(vsp, sc%nodata_value)) cycle
          n_valid = n_valid + 1
          if (first_v) then
            vmin = vsp; vmax = vsp; first_v = .false.
          else
            vmin = min(vmin, vsp); vmax = max(vmax, vsp)
          end if
        end if
      end do
    end do
    close(u)

    if (j /= nrows) then
      call scene_destroy(sc)
      st = status_fail(STAT_FORMAT_ERROR, 'csv_read_to_scene_pack: row count changed during read'); return
    end if
    if (n_valid == 0 .or. vmax <= vmin) then
      vmin = 0.0_sp; vmax = 1.0_sp
    end if

    sc%scene_kind = 'model'
    sc%scene_id = 'csv_grid_import'
    sc%title = 'Gridded CSV import: ' // scene_sanitize_ascii(path)
    sc%source_desc = 'Local gridded CSV/TSV matrix'
    sc%field_names(1) = trim(field_name)
    sc%field_units(1) = trim(field_units)

    prov%loaded = .true.
    prov%product_id = 'CSV_GRID_LOCAL'
    prov%archive_object = scene_sanitize_ascii(path)
    sc%payload_checksum = scene_compute_checksum(sc)
    call sha256_file(path, prov%archive_sha256, st)
    if (.not. status_is_ok(st)) then
      call scene_destroy(sc); return
    end if
    prov%redistribution = 'Local user-supplied CSV/TSV grid'
    prov%has_explicit_scale = .true.
    prov%scale_min = vmin
    prov%scale_max = vmax
    prov%scale_units = trim(field_units)
    prov%n_times = 1
    prov%valid_utc(1) = 'LOCAL-CSV-IMPORT'
  end subroutine csv_read_to_scene_pack

  !> Compile a local gridded CSV/TSV file directly into a versioned SWRLPK01 scene pack.
  subroutine csv_import_to_scene_pack(csv_path, out_dir, field_name, field_units, &
       pack_checksum, st)
    character(len=*), intent(in) :: csv_path, out_dir, field_name, field_units
    character(len=8), intent(out) :: pack_checksum
    type(status_t), intent(out) :: st
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov

    pack_checksum = '00000000'
    if (.not. is_safe_scene_dir(out_dir)) then
      st = status_fail(STAT_INVALID_ARG, 'csv_import_to_scene_pack: unsafe output directory')
      return
    end if
    call csv_read_to_scene_pack(csv_path, field_name, field_units, sc, prov, st)
    if (.not. status_is_ok(st)) return

    call scene_write(sc, trim(out_dir), st)
    if (.not. status_is_ok(st)) then
      call scene_destroy(sc)
      return
    end if
    pack_checksum = sc%payload_checksum
    call scene_write_provenance(prov, trim(out_dir), st)
    call scene_destroy(sc)
  end subroutine csv_import_to_scene_pack

end module swirltran_ingest
