!> Field-specific fixed-scale display mapping, no-coverage/gap handling,
!> sidecar provenance I/O, and raw cell query for offline scene packs (issue #36).
!>
!> 100% standard Fortran 2018, terminal-free, zero network, zero external deps.
!> Preserves backward compatibility with format v1 packs while reading and
!> strictly validating an explicit optional provenance.nml sidecar (required
!> when scene_kind is 'archive', 'observed', or 'model').
module swirltran_scene_display
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, &
       STAT_INVALID_ARG, STAT_IO_ERROR, STAT_FORMAT_ERROR
  use swirltran_scene, only: scene_pack_t, SCENE_MAX_FIELDS, SCENE_MAX_FRAMES, is_safe_scene_dir, scene_has_control
  implicit none
  private

  public :: PROV_FORMAT_VERSION, PROV_MAX_FRAMES
  public :: CELL_VALID_ECHO, CELL_VALID_NO_ECHO, CELL_NO_COVERAGE, CELL_DATA_GAP
  public :: scene_prov_t, scene_scale_t, scene_frame_stats_t, scene_cell_query_t
  public :: scene_kind_badge, scene_kind_requires_provenance
  public :: scene_prov_init_default, scene_read_provenance, scene_write_provenance
  public :: scene_resolve_scale, scene_is_nodata, scene_frame_is_unavailable
  public :: scene_map_frame, scene_query_cell, scene_latlon_to_ij
  public :: scene_format_hud, scene_format_plain_line, scene_cell_status_name
  public :: scene_sanitize_ascii, is_valid_sha256_hex

  integer, parameter :: PROV_FORMAT_VERSION = 1
  integer, parameter :: PROV_MAX_FRAMES     = SCENE_MAX_FRAMES

  integer, parameter :: CELL_VALID_ECHO    = 1
  integer, parameter :: CELL_VALID_NO_ECHO = 2
  integer, parameter :: CELL_NO_COVERAGE   = 3
  integer, parameter :: CELL_DATA_GAP      = 4

  type :: scene_prov_t
    logical :: loaded = .false.
    integer :: provenance_version = PROV_FORMAT_VERSION
    character(len=64) :: product_id = ''
    character(len=128) :: archive_object = ''
    character(len=64) :: archive_sha256 = ''
    character(len=160) :: source_url = ''
    character(len=96) :: redistribution = ''
    character(len=128) :: source_geometry = ''
    character(len=128) :: crop_reprojection = ''
    character(len=128) :: missingness_policy = ''
    character(len=128) :: terrain_source = ''
    character(len=64) :: terrain_sha256 = ''
    real(sp) :: scale_min = 0.0_sp
    real(sp) :: scale_max = 1.0_sp
    logical :: has_explicit_scale = .false.
    character(len=16) :: scale_units = '1'
    real(sp) :: no_echo_threshold = -1.0e30_sp
    logical :: has_bbox = .false.
    real(dp) :: lon_min = 0.0_dp
    real(dp) :: lon_max = 0.0_dp
    real(dp) :: lat_min = 0.0_dp
    real(dp) :: lat_max = 0.0_dp
    logical :: has_lcc = .false.
    real(dp) :: lcc_latin1 = 0.0_dp
    real(dp) :: lcc_latin2 = 0.0_dp
    real(dp) :: lcc_lov = 0.0_dp
    real(dp) :: lcc_la1 = 0.0_dp
    real(dp) :: lcc_lo1 = 0.0_dp
    real(dp) :: lcc_dx_m = 0.0_dp
    real(dp) :: lcc_dy_m = 0.0_dp
    integer :: lcc_scan_mode = 0
    integer :: n_times = 0
    character(len=32) :: valid_utc(PROV_MAX_FRAMES) = ''
  end type scene_prov_t

  type :: scene_scale_t
    real(sp) :: vmin = 0.0_sp
    real(sp) :: vmax = 1.0_sp
    real(sp) :: no_echo_thresh = -1.0e30_sp
    logical :: has_no_echo_thresh = .false.
    character(len=16) :: units = '1'
    character(len=32) :: field_name = ''
  end type scene_scale_t

  type :: scene_frame_stats_t
    integer :: n_total = 0
    integer :: n_echo = 0
    integer :: n_no_echo = 0
    integer :: n_nodata = 0
    real(sp) :: valid_min = 0.0_sp
    real(sp) :: valid_max = 0.0_sp
    logical :: has_valid = .false.
    logical :: is_gap = .false.
    character(len=32) :: valid_utc = 'UNAVAILABLE'
  end type scene_frame_stats_t

  type :: scene_cell_query_t
    integer :: ix = 0
    integer :: iy = 0
    integer :: frame_idx = 0
    integer :: primary_status = CELL_NO_COVERAGE
    integer :: nfields = 0
    real(sp) :: values(SCENE_MAX_FIELDS) = 0.0_sp
    logical :: is_nodata(SCENE_MAX_FIELDS) = .false.
    logical :: has_latlon = .false.
    real(dp) :: lat = 0.0_dp
    real(dp) :: lon = 0.0_dp
    character(len=32) :: valid_utc = 'UNAVAILABLE'
  end type scene_cell_query_t

contains

  pure function to_lower_ascii(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: i, ic

    out = s
    do i = 1, len(s)
      ic = iachar(s(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        out(i:i) = achar(ic + 32)
      end if
    end do
  end function to_lower_ascii

  !> Replace non-printable / control / ESC / C1 bytes with '?' to prevent terminal injection.
  pure function scene_sanitize_ascii(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len_trim(s)) :: out
    integer :: i, n, ic

    n = len_trim(s)
    do i = 1, n
      ic = iachar(s(i:i))
      if (ic >= 32 .and. ic <= 126) then
        out(i:i) = s(i:i)
      else
        out(i:i) = '?'
      end if
    end do
  end function scene_sanitize_ascii

  !> Verify a 64-character lowercase/uppercase hexadecimal SHA-256 digest string.
  pure logical function is_valid_sha256_hex(s)
    character(len=*), intent(in) :: s
    integer :: i, n, ic

    n = len_trim(s)
    is_valid_sha256_hex = .false.
    if (n /= 64) return
    do i = 1, 64
      ic = iachar(s(i:i))
      if (.not. ((ic >= iachar('0') .and. ic <= iachar('9')) .or. &
                 (ic >= iachar('a') .and. ic <= iachar('f')) .or. &
                 (ic >= iachar('A') .and. ic <= iachar('F')))) return
    end do
    is_valid_sha256_hex = .true.
  end function is_valid_sha256_hex

  !> Escape single quotes and strip control chars for safe Fortran namelist output.
  pure function nml_quote_str(s) result(out)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: out
    integer :: i, n, ic

    n = len_trim(s)
    out = "'"
    do i = 1, n
      ic = iachar(s(i:i))
      if (ic < 32 .or. ic == 127) cycle
      if (s(i:i) == "'") then
        out = out // "''"
      else
        out = out // s(i:i)
      end if
    end do
    out = out // "'"
  end function nml_quote_str

  !> Unmistakable display badge separating observed, modeled, and synthetic packs.
  pure function scene_kind_badge(scene_kind) result(badge)
    character(len=*), intent(in) :: scene_kind
    character(len=:), allocatable :: badge
    character(len=32) :: k

    k = adjustl(to_lower_ascii(trim(scene_kind)))
    select case (trim(k))
    case ('archive', 'observed')
      badge = 'OBSERVED ARCHIVE'
    case ('model', 'modeled')
      badge = 'MODELED FIELD'
    case ('truth')
      badge = 'SYNTHETIC TRUTH'
    case default
      badge = 'SYNTHETIC SCHEMATIC; NO ARCHIVED DATA'
    end select
  end function scene_kind_badge

  pure function scene_kind_requires_provenance(scene_kind) result(req)
    character(len=*), intent(in) :: scene_kind
    logical :: req
    character(len=32) :: k

    k = adjustl(to_lower_ascii(trim(scene_kind)))
    req = (trim(k) == 'archive' .or. trim(k) == 'observed' .or. &
           trim(k) == 'model' .or. trim(k) == 'modeled')
  end function scene_kind_requires_provenance

  pure function scene_cell_status_name(code) result(name)
    integer, intent(in) :: code
    character(len=:), allocatable :: name

    select case (code)
    case (CELL_VALID_ECHO);    name = 'VALID_ECHO'
    case (CELL_VALID_NO_ECHO); name = 'VALID_NO_ECHO'
    case (CELL_NO_COVERAGE);   name = 'NO_COVERAGE'
    case default;              name = 'DATA_GAP'
    end select
  end function scene_cell_status_name

  pure subroutine scene_prov_init_default(prov)
    type(scene_prov_t), intent(out) :: prov

    prov%loaded = .false.
    prov%provenance_version = PROV_FORMAT_VERSION
    prov%product_id = ''
    prov%archive_object = ''
    prov%archive_sha256 = ''
    prov%source_url = ''
    prov%redistribution = ''
    prov%source_geometry = ''
    prov%crop_reprojection = ''
    prov%missingness_policy = ''
    prov%terrain_source = ''
    prov%terrain_sha256 = ''
    prov%scale_min = 0.0_sp
    prov%scale_max = 1.0_sp
    prov%has_explicit_scale = .false.
    prov%scale_units = '1'
    prov%no_echo_threshold = -1.0e30_sp
    prov%has_bbox = .false.
    prov%lon_min = 0.0_dp
    prov%lon_max = 0.0_dp
    prov%lat_min = 0.0_dp
    prov%lat_max = 0.0_dp
    prov%has_lcc = .false.
    prov%lcc_latin1 = 0.0_dp
    prov%lcc_latin2 = 0.0_dp
    prov%lcc_lov = 0.0_dp
    prov%lcc_la1 = 0.0_dp
    prov%lcc_lo1 = 0.0_dp
    prov%lcc_dx_m = 0.0_dp
    prov%lcc_dy_m = 0.0_dp
    prov%lcc_scan_mode = 0
    prov%n_times = 0
    prov%valid_utc = ''
  end subroutine scene_prov_init_default

  !> Write documented provenance.nml sidecar into dir_path.
  subroutine scene_write_provenance(prov, dir_path, st)
    type(scene_prov_t), intent(in) :: prov
    character(len=*), intent(in) :: dir_path
    type(status_t), intent(out) :: st
    character(len=256) :: ppath
    integer :: u, ios, k, nt

    st = status_ok()
    if (.not. is_safe_scene_dir(dir_path)) then
      st = status_fail(STAT_INVALID_ARG, 'scene_write_provenance: unsafe directory path')
      return
    end if
    if (scene_has_control(prov%product_id // prov%archive_object // prov%archive_sha256 // prov%source_url // &
          prov%redistribution // prov%source_geometry // prov%crop_reprojection // prov%missingness_policy // &
          prov%terrain_source // prov%terrain_sha256 // prov%scale_units) .or. any(scene_has_control(prov%valid_utc))) then
      st = status_fail(STAT_INVALID_ARG, 'scene_write_provenance: control character in metadata')
      return
    end if
    if (prov%has_explicit_scale) then
      if (.not. ieee_is_finite(prov%scale_min) .or. .not. ieee_is_finite(prov%scale_max)) then
        st = status_fail(STAT_INVALID_ARG, 'scene_write_provenance: non-finite scale_min/scale_max')
        return
      end if
      if (prov%scale_max <= prov%scale_min) then
        st = status_fail(STAT_INVALID_ARG, 'scene_write_provenance: invalid scale_min/scale_max')
        return
      end if
    end if
    if (prov%has_bbox) then
      if (.not. ieee_is_finite(prov%lon_min) .or. .not. ieee_is_finite(prov%lon_max) .or. &
          .not. ieee_is_finite(prov%lat_min) .or. .not. ieee_is_finite(prov%lat_max)) then
        st = status_fail(STAT_INVALID_ARG, 'scene_write_provenance: non-finite lon/lat bbox')
        return
      end if
      if (prov%lon_max <= prov%lon_min .or. prov%lat_max <= prov%lat_min .or. &
          prov%lon_min < -180.0_dp .or. prov%lon_max > 180.0_dp .or. &
          prov%lat_min < -90.0_dp .or. prov%lat_max > 90.0_dp) then
        st = status_fail(STAT_INVALID_ARG, 'scene_write_provenance: invalid lon/lat bbox')
        return
      end if
    end if

    ppath = trim(dir_path) // '/provenance.nml'
    open(newunit=u, file=trim(ppath), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_write_provenance: cannot open ' // trim(ppath))
      return
    end if

    write(u, '(a)', iostat=ios) '! swirltran scene pack provenance sidecar (version 1)'
    if (ios == 0) write(u, '(a)', iostat=ios) '&archive_provenance'
    if (ios == 0) write(u, '(a,i0)', iostat=ios) '  provenance_version = ', PROV_FORMAT_VERSION
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  product_id         = ', nml_quote_str(prov%product_id)
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  archive_object     = ', nml_quote_str(prov%archive_object)
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  archive_sha256     = ', nml_quote_str(prov%archive_sha256)
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  source_url         = ', nml_quote_str(prov%source_url)
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  redistribution     = ', nml_quote_str(prov%redistribution)
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  source_geometry    = ', nml_quote_str(prov%source_geometry)
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  crop_reprojection  = ', nml_quote_str(prov%crop_reprojection)
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  missingness_policy = ', nml_quote_str(prov%missingness_policy)
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  terrain_source     = ', nml_quote_str(prov%terrain_source)
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  terrain_sha256     = ', nml_quote_str(prov%terrain_sha256)
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  has_explicit_scale = .', &
         trim(merge('true. ', 'false.', prov%has_explicit_scale))
    if (ios == 0) write(u, '(a,es16.8)', iostat=ios) '  scale_min          = ', prov%scale_min
    if (ios == 0) write(u, '(a,es16.8)', iostat=ios) '  scale_max          = ', prov%scale_max
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  scale_units        = ', nml_quote_str(prov%scale_units)
    if (ios == 0) write(u, '(a,es16.8)', iostat=ios) '  no_echo_threshold  = ', prov%no_echo_threshold
    if (ios == 0) write(u, '(a,a)', iostat=ios)  '  has_bbox           = .', &
         trim(merge('true. ', 'false.', prov%has_bbox))
    if (ios == 0) write(u, '(a,es20.12)', iostat=ios) '  lon_min            = ', prov%lon_min
    if (ios == 0) write(u, '(a,es20.12)', iostat=ios) '  lon_max            = ', prov%lon_max
    if (ios == 0) write(u, '(a,es20.12)', iostat=ios) '  lat_min            = ', prov%lat_min
    if (ios == 0) write(u, '(a,es20.12)', iostat=ios) '  lat_max            = ', prov%lat_max
    if (ios == 0) write(u, '(a)', iostat=ios) '/'

    nt = max(0, min(PROV_MAX_FRAMES, prov%n_times))
    if (ios == 0) write(u, '(a)', iostat=ios) '&frame_times'
    if (ios == 0) write(u, '(a,i0)', iostat=ios) '  n_times = ', nt
    do k = 1, nt
      if (ios == 0) write(u, '(a,i0,a,a)', iostat=ios) '  valid_utc(', k, ') = ', nml_quote_str(prov%valid_utc(k))
    end do
    if (ios == 0) write(u, '(a)', iostat=ios) '/'
    close(u, iostat=k)
    if (ios /= 0 .or. k /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_write_provenance: error writing provenance.nml')
    end if
  end subroutine scene_write_provenance

  !> Read and strictly validate optional provenance.nml sidecar.
  !> Fails if scene_kind requires provenance and the sidecar is absent or incomplete.
  subroutine scene_read_provenance(sc, dir_path, prov, st)
    type(scene_pack_t), intent(in) :: sc
    character(len=*), intent(in) :: dir_path
    type(scene_prov_t), intent(out) :: prov
    type(status_t), intent(out) :: st
    character(len=256) :: ppath
    logical :: exists
    integer :: u, ios

    integer :: provenance_version, n_times
    character(len=64) :: product_id, archive_sha256, terrain_sha256
    character(len=128) :: archive_object, source_geometry, crop_reprojection
    character(len=128) :: missingness_policy, terrain_source
    character(len=160) :: source_url
    character(len=96) :: redistribution
    character(len=16) :: scale_units
    character(len=32) :: valid_utc(PROV_MAX_FRAMES)
    real(sp) :: scale_min, scale_max, no_echo_threshold
    real(dp) :: lon_min, lon_max, lat_min, lat_max
    logical :: has_explicit_scale, has_bbox

    namelist /archive_provenance/ provenance_version, product_id, archive_object, &
         archive_sha256, source_url, redistribution, source_geometry, &
         crop_reprojection, missingness_policy, terrain_source, terrain_sha256, &
         has_explicit_scale, scale_min, scale_max, scale_units, no_echo_threshold, &
         has_bbox, lon_min, lon_max, lat_min, lat_max
    namelist /frame_times/ n_times, valid_utc

    st = status_ok()
    call scene_prov_init_default(prov)
    if (.not. is_safe_scene_dir(dir_path)) then
      st = status_fail(STAT_INVALID_ARG, 'scene_read_provenance: unsafe directory path')
      return
    end if

    ppath = trim(dir_path) // '/provenance.nml'
    inquire(file=trim(ppath), exist=exists)
    if (.not. exists) then
      if (scene_kind_requires_provenance(sc%scene_kind)) then
        st = status_fail(STAT_FORMAT_ERROR, &
             'scene_read_provenance: archive/model scene pack requires provenance.nml')
      end if
      return
    end if

    provenance_version = 0
    product_id = ''; archive_object = ''; archive_sha256 = ''
    source_url = ''; redistribution = ''; source_geometry = ''
    crop_reprojection = ''; missingness_policy = ''
    terrain_source = ''; terrain_sha256 = ''
    has_explicit_scale = .false.; scale_min = 0.0_sp; scale_max = 1.0_sp
    scale_units = '1'; no_echo_threshold = -1.0e30_sp
    has_bbox = .false.; lon_min = 0.0_dp; lon_max = 0.0_dp
    lat_min = 0.0_dp; lat_max = 0.0_dp
    n_times = 0; valid_utc = ''

    open(newunit=u, file=trim(ppath), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_read_provenance: cannot open ' // trim(ppath))
      return
    end if
    read(u, nml=archive_provenance, iostat=ios)
    if (ios == 0) read(u, nml=frame_times, iostat=ios)
    close(u)
    if (ios /= 0) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read_provenance: invalid namelist in provenance.nml')
      return
    end if

    if (scene_has_control(product_id // archive_object // archive_sha256 // source_url // redistribution // &
          source_geometry // crop_reprojection // missingness_policy // terrain_source // terrain_sha256 // scale_units) &
          .or. any(scene_has_control(valid_utc))) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read_provenance: control character in metadata')
      return
    end if
    if (provenance_version /= PROV_FORMAT_VERSION) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read_provenance: unsupported provenance_version')
      return
    end if
    if (.not. ieee_is_finite(no_echo_threshold)) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read_provenance: non-finite no_echo_threshold')
      return
    end if
    if (has_explicit_scale) then
      if (.not. ieee_is_finite(scale_min) .or. .not. ieee_is_finite(scale_max)) then
        st = status_fail(STAT_FORMAT_ERROR, 'scene_read_provenance: non-finite scale bounds')
        return
      end if
      if (scale_max <= scale_min) then
        st = status_fail(STAT_FORMAT_ERROR, 'scene_read_provenance: invalid scale_min/scale_max')
        return
      end if
    end if
    if (has_bbox) then
      if (.not. ieee_is_finite(lon_min) .or. .not. ieee_is_finite(lon_max) .or. &
          .not. ieee_is_finite(lat_min) .or. .not. ieee_is_finite(lat_max)) then
        st = status_fail(STAT_FORMAT_ERROR, 'scene_read_provenance: non-finite lon/lat bbox')
        return
      end if
      if (lon_max <= lon_min .or. lat_max <= lat_min .or. &
          lon_min < -180.0_dp .or. lon_max > 180.0_dp .or. &
          lat_min < -90.0_dp .or. lat_max > 90.0_dp) then
        st = status_fail(STAT_FORMAT_ERROR, 'scene_read_provenance: invalid lon/lat bbox')
        return
      end if
    end if
    if (n_times < 0 .or. n_times > PROV_MAX_FRAMES) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read_provenance: n_times out of bounds')
      return
    end if
    if (scene_kind_requires_provenance(sc%scene_kind)) then
      if (len_trim(product_id) == 0 .or. len_trim(archive_object) == 0 .or. &
          (.not. is_valid_sha256_hex(archive_sha256)) .or. n_times < sc%nt) then
        st = status_fail(STAT_FORMAT_ERROR, &
             'scene_read_provenance: archive/model pack missing product_id, object, 64-hex sha256, or frame_times')
        return
      end if
    end if

    prov%loaded = .true.
    prov%provenance_version = provenance_version
    prov%product_id = product_id
    prov%archive_object = archive_object
    prov%archive_sha256 = archive_sha256
    prov%source_url = source_url
    prov%redistribution = redistribution
    prov%source_geometry = source_geometry
    prov%crop_reprojection = crop_reprojection
    prov%missingness_policy = missingness_policy
    prov%terrain_source = terrain_source
    prov%terrain_sha256 = terrain_sha256
    prov%has_explicit_scale = has_explicit_scale
    prov%scale_min = scale_min
    prov%scale_max = scale_max
    prov%scale_units = scale_units
    prov%no_echo_threshold = no_echo_threshold
    prov%has_bbox = has_bbox
    prov%lon_min = lon_min
    prov%lon_max = lon_max
    prov%lat_min = lat_min
    prov%lat_max = lat_max
    prov%n_times = n_times
    prov%valid_utc = valid_utc
  end subroutine scene_read_provenance

  !> Determine fixed physical display scale for field_idx (never per-frame min/max).
  pure function scene_resolve_scale(sc, prov, field_idx) result(scl)
    type(scene_pack_t), intent(in) :: sc
    type(scene_prov_t), intent(in) :: prov
    integer, intent(in) :: field_idx
    type(scene_scale_t) :: scl
    character(len=32) :: fname, funit

    scl%vmin = 0.0_sp
    scl%vmax = 1.0_sp
    scl%no_echo_thresh = -1.0e30_sp
    scl%has_no_echo_thresh = .false.
    scl%units = '1'
    scl%field_name = ''
    if (field_idx < 1 .or. field_idx > sc%nfields) return

    scl%field_name = sc%field_names(field_idx)
    scl%units = sc%field_units(field_idx)
    if (field_idx == 1 .and. prov%loaded .and. prov%has_explicit_scale) then
      scl%vmin = prov%scale_min
      scl%vmax = prov%scale_max
      if (len_trim(prov%scale_units) > 0) scl%units = prov%scale_units
      if (prov%no_echo_threshold > -1.0e20_sp) then
        scl%no_echo_thresh = prov%no_echo_threshold
        scl%has_no_echo_thresh = .true.
      end if
      return
    end if

    fname = adjustl(to_lower_ascii(trim(sc%field_names(field_idx))))
    funit = adjustl(to_lower_ascii(trim(sc%field_units(field_idx))))
    if (trim(funit) == 'dbz' .or. index(trim(fname), 'dbz') > 0 .or. &
        index(trim(fname), 'refl') > 0 .or. trim(fname) == 'n0q') then
      ! Standard fixed NWS/NOAA radar reflectivity scale: -10 to +65 dBZ.
      scl%vmin = -10.0_sp
      scl%vmax = 65.0_sp
      scl%no_echo_thresh = -10.0_sp
      scl%has_no_echo_thresh = .true.
      scl%units = 'dBZ'
    else if (trim(funit) == 'm/s' .or. trim(fname) == 'u' .or. trim(fname) == 'v') then
      scl%vmin = -30.0_sp
      scl%vmax = 30.0_sp
      scl%units = 'm/s'
    else if (trim(funit) == 'm' .or. index(trim(fname), 'terrain') > 0 .or. &
             index(trim(fname), 'elev') > 0) then
      scl%vmin = 0.0_sp
      scl%vmax = 3500.0_sp
      scl%units = 'm'
    else
      scl%vmin = 0.0_sp
      scl%vmax = 1.0_sp
    end if
  end function scene_resolve_scale

  pure logical function scene_is_nodata(val, nodata_sentinel)
    real(sp), intent(in) :: val, nodata_sentinel

    if (.not. ieee_is_finite(val)) then
      scene_is_nodata = .true.
      return
    end if
    if (.not. ieee_is_finite(nodata_sentinel)) then
      scene_is_nodata = .false.
      return
    end if
    ! A stored real32 sentinel is a code, not a measurement with uncertainty.
    ! Convert before subtraction to avoid overflow at the ends of the range.
    scene_is_nodata = abs(real(val, dp) - real(nodata_sentinel, dp)) <= 0.0_dp
  end function scene_is_nodata

  pure logical function scene_frame_is_unavailable(prov, frame_idx)
    type(scene_prov_t), intent(in) :: prov
    integer, intent(in) :: frame_idx
    character(len=32) :: ts

    scene_frame_is_unavailable = .false.
    if (.not. prov%loaded) return
    if (frame_idx < 1 .or. frame_idx > prov%n_times) return
    ts = adjustl(to_lower_ascii(trim(prov%valid_utc(frame_idx))))
    if (len_trim(ts) == 0 .or. trim(ts) == 'unavailable' .or. &
        trim(ts) == 'missing' .or. trim(ts) == 'none') then
      scene_frame_is_unavailable = .true.
    end if
  end function scene_frame_is_unavailable

  !> Map a physical field slab to [0, 1] display brightness and explicit no-coverage mask.
  !> Guarantees:
  !>   1. Fixed physical scale (shared dBZ -> identical display level across frames).
  !>   2. Uniform nonzero frame maps to its true fixed-scale level (never collapses to 0).
  !>   3. NoData sentinel is never fed into normalization or valid_min/valid_max.
  !>   4. Valid clear-air no-echo (<= no_echo_thresh) maps to 0.0 with nodata_mask=.false.,
  !>      while genuine no-coverage cells set nodata_mask=.true.
  !>   5. Unavailable timestamp / gap frames clear the entire display to no-coverage.
  pure subroutine scene_map_frame(sc, prov, frame_idx, field_idx, disp, nodata_mask, stats)
    type(scene_pack_t), intent(in) :: sc
    type(scene_prov_t), intent(in) :: prov
    integer, intent(in) :: frame_idx, field_idx
    real(sp), intent(out) :: disp(sc%nx, sc%ny)
    logical, intent(out) :: nodata_mask(sc%nx, sc%ny)
    type(scene_frame_stats_t), intent(out) :: stats
    type(scene_scale_t) :: scl
    integer :: i, j, j_disp
    real(sp) :: val
    real(dp) :: span, norm

    scl = scene_resolve_scale(sc, prov, field_idx)
    span = max(1.0e-6_dp, real(scl%vmax, dp) - real(scl%vmin, dp))

    stats%n_total = sc%nx * sc%ny
    stats%n_echo = 0
    stats%n_no_echo = 0
    stats%n_nodata = 0
    stats%valid_min = 0.0_sp
    stats%valid_max = 0.0_sp
    stats%has_valid = .false.
    stats%is_gap = .false.
    stats%valid_utc = 'UNAVAILABLE'
    if (prov%loaded .and. frame_idx >= 1 .and. frame_idx <= prov%n_times) then
      if (len_trim(prov%valid_utc(frame_idx)) > 0) then
        stats%valid_utc = trim(prov%valid_utc(frame_idx))
      end if
    else if (.not. scene_kind_requires_provenance(sc%scene_kind)) then
      stats%valid_utc = 'SYNTHETIC-T'
    end if

    if (frame_idx < 1 .or. frame_idx > sc%nt .or. &
        field_idx < 1 .or. field_idx > sc%nfields .or. &
        scene_frame_is_unavailable(prov, frame_idx)) then
      disp = 0.0_sp
      nodata_mask = .true.
      stats%n_nodata = stats%n_total
      stats%is_gap = .true.
      stats%valid_utc = 'UNAVAILABLE'
      return
    end if

    do j = 1, sc%ny
      j_disp = sc%ny - j + 1
      do i = 1, sc%nx
        val = sc%data(i, j, field_idx, frame_idx)
        if (scene_is_nodata(val, sc%nodata_value)) then
          disp(i, j_disp) = 0.0_sp
          nodata_mask(i, j_disp) = .true.
          stats%n_nodata = stats%n_nodata + 1
        else
          nodata_mask(i, j_disp) = .false.
          if (.not. stats%has_valid) then
            stats%valid_min = val
            stats%valid_max = val
            stats%has_valid = .true.
          else
            if (val < stats%valid_min) stats%valid_min = val
            if (val > stats%valid_max) stats%valid_max = val
          end if
          if (scl%has_no_echo_thresh .and. val <= scl%no_echo_thresh) then
            disp(i, j_disp) = 0.0_sp
            stats%n_no_echo = stats%n_no_echo + 1
          else
            norm = max(0.0_dp, min(1.0_dp, (real(val, dp) - real(scl%vmin, dp)) / span))
            if (scl%has_no_echo_thresh) then
              ! Keep valid echoes cleanly above dark clear-air no-echo (0.0).
              disp(i, j_disp) = 0.06_sp + 0.94_sp * real(norm, sp)
            else
              disp(i, j_disp) = real(norm, sp)
            end if
            stats%n_echo = stats%n_echo + 1
          end if
        end if
      end do
    end do

    if (stats%n_nodata == stats%n_total) then
      stats%is_gap = .true.
    end if
  end subroutine scene_map_frame

  !> Map geographic (lat, lon) to cell indices (ix, iy) using provenance bbox.
  pure subroutine scene_latlon_to_ij(sc, prov, lat, lon, ix, iy, st)
    type(scene_pack_t), intent(in) :: sc
    type(scene_prov_t), intent(in) :: prov
    real(dp), intent(in) :: lat, lon
    integer, intent(out) :: ix, iy
    type(status_t), intent(out) :: st
    real(dp) :: fx, fy

    st = status_ok()
    ix = 0; iy = 0
    if (.not. prov%loaded .or. .not. prov%has_bbox) then
      st = status_fail(STAT_INVALID_ARG, 'scene_latlon_to_ij: pack has no provenance lon/lat bbox')
      return
    end if
    if (.not. ieee_is_finite(lat) .or. .not. ieee_is_finite(lon)) then
      st = status_fail(STAT_INVALID_ARG, 'scene_latlon_to_ij: non-finite lat/lon coordinates')
      return
    end if
    if (lon < prov%lon_min .or. lon > prov%lon_max .or. &
        lat < prov%lat_min .or. lat > prov%lat_max) then
      st = status_fail(STAT_INVALID_ARG, 'scene_latlon_to_ij: coordinates outside pack bounding box')
      return
    end if
    fx = (lon - prov%lon_min) / (prov%lon_max - prov%lon_min) * real(sc%nx, dp)
    fy = (lat - prov%lat_min) / (prov%lat_max - prov%lat_min) * real(sc%ny, dp)
    ix = max(1, min(sc%nx, floor(fx) + 1))
    iy = max(1, min(sc%ny, floor(fy) + 1))
  end subroutine scene_latlon_to_ij

  !> Read exact raw physical values and coverage classification at cell (ix, iy).
  pure subroutine scene_query_cell(sc, prov, frame_idx, ix, iy, q, st)
    type(scene_pack_t), intent(in) :: sc
    type(scene_prov_t), intent(in) :: prov
    integer, intent(in) :: frame_idx, ix, iy
    type(scene_cell_query_t), intent(out) :: q
    type(status_t), intent(out) :: st
    type(scene_scale_t) :: scl
    integer :: f
    real(sp) :: v

    st = status_ok()
    q%ix = ix; q%iy = iy; q%frame_idx = frame_idx
    q%nfields = sc%nfields
    q%values = 0.0_sp
    q%is_nodata = .false.
    q%has_latlon = .false.
    q%lat = 0.0_dp; q%lon = 0.0_dp
    q%valid_utc = 'UNAVAILABLE'
    q%primary_status = CELL_NO_COVERAGE

    if (ix < 1 .or. ix > sc%nx .or. iy < 1 .or. iy > sc%ny .or. &
        frame_idx < 1 .or. frame_idx > sc%nt) then
      st = status_fail(STAT_INVALID_ARG, 'scene_query_cell: cell or frame index out of bounds')
      return
    end if

    if (prov%loaded .and. prov%has_bbox) then
      q%has_latlon = .true.
      q%lon = prov%lon_min + (real(ix, dp) - 0.5_dp) / real(sc%nx, dp) * (prov%lon_max - prov%lon_min)
      q%lat = prov%lat_min + (real(iy, dp) - 0.5_dp) / real(sc%ny, dp) * (prov%lat_max - prov%lat_min)
    end if

    if (prov%loaded .and. frame_idx >= 1 .and. &
        frame_idx <= min(prov%n_times, PROV_MAX_FRAMES)) then
      if (len_trim(prov%valid_utc(frame_idx)) > 0) then
        q%valid_utc = trim(prov%valid_utc(frame_idx))
      end if
    else if (.not. scene_kind_requires_provenance(sc%scene_kind)) then
      q%valid_utc = 'SYNTHETIC-T'
    end if

    if (scene_frame_is_unavailable(prov, frame_idx)) then
      q%primary_status = CELL_DATA_GAP
      q%is_nodata(1:sc%nfields) = .true.
      q%values(1:sc%nfields) = sc%nodata_value
      return
    end if

    do f = 1, sc%nfields
      v = sc%data(ix, iy, f, frame_idx)
      q%values(f) = v
      q%is_nodata(f) = scene_is_nodata(v, sc%nodata_value)
    end do

    scl = scene_resolve_scale(sc, prov, 1)
    if (q%is_nodata(1)) then
      q%primary_status = CELL_NO_COVERAGE
    else if (scl%has_no_echo_thresh .and. q%values(1) <= scl%no_echo_thresh) then
      q%primary_status = CELL_VALID_NO_ECHO
    else
      q%primary_status = CELL_VALID_ECHO
    end if
  end subroutine scene_query_cell

  !> Build honest single-line terminal caption with kind, UTC, fixed scale, no-cov legend, and source.
  pure function scene_format_hud(sc, prov, frame_idx, field_idx, stats) result(line)
    type(scene_pack_t), intent(in) :: sc
    type(scene_prov_t), intent(in) :: prov
    integer, intent(in) :: frame_idx, field_idx
    type(scene_frame_stats_t), intent(in) :: stats
    character(len=240) :: line
    type(scene_scale_t) :: scl
    character(len=64) :: src_tag, scale_str
    character(len=16) :: smin, smax

    scl = scene_resolve_scale(sc, prov, field_idx)
    if (prov%loaded .and. len_trim(prov%product_id) > 0) then
      src_tag = scene_sanitize_ascii(prov%product_id)
    else
      src_tag = scene_sanitize_ascii(sc%scene_id)
    end if
    write(smin, '(es10.2)') scl%vmin
    write(smax, '(es10.2)') scl%vmax
    if (abs(scl%vmin) < 1000.0_sp .and. abs(scl%vmax) < 1000.0_sp) then
      write(smin, '(f8.1)') scl%vmin
      write(smax, '(f8.1)') scl%vmax
    end if
    scale_str = trim(adjustl(smin)) // '..' // trim(adjustl(smax)) // ' ' // &
         scene_sanitize_ascii(scl%units)
    if (stats%is_gap) then
      write(line, '(a,a,a,a,a,a,a,i0,a,i0)') &
           ' [', scene_kind_badge(sc%scene_kind), '] ', trim(src_tag), &
           ' UTC=', scene_sanitize_ascii(stats%valid_utc), ' [DATA GAP] /=NO-COV ', &
           frame_idx, '/', sc%nt
    else
      write(line, '(a,a,a,a,a,a,a,a,a,i0,a,i0)') &
           ' [', scene_kind_badge(sc%scene_kind), '] ', trim(src_tag), &
           ' UTC=', scene_sanitize_ascii(stats%valid_utc), ' scale=', trim(adjustl(scale_str)), &
           ' /=NO-COV ', frame_idx, '/', sc%nt
    end if
  end function scene_format_hud

  !> Build equivalent sanitized plain/headless diagnostic readout line (zero ESC bytes).
  pure function scene_format_plain_line(sc, prov, frame_idx, field_idx, stats) result(line)
    type(scene_pack_t), intent(in) :: sc
    type(scene_prov_t), intent(in) :: prov
    integer, intent(in) :: frame_idx, field_idx
    type(scene_frame_stats_t), intent(in) :: stats
    character(len=320) :: line
    type(scene_scale_t) :: scl
    character(len=64) :: src_tag
    character(len=16) :: smin, smax, vmin_s, vmax_s

    scl = scene_resolve_scale(sc, prov, field_idx)
    if (prov%loaded .and. len_trim(prov%product_id) > 0) then
      src_tag = scene_sanitize_ascii(prov%product_id)
    else
      src_tag = scene_sanitize_ascii(sc%scene_id)
    end if
    if (stats%is_gap) then
      write(line, '(a,a,a,i0,a,i0,a,a,a,a,a,i0,a)') &
           '[', scene_kind_badge(sc%scene_kind), '] frame=', frame_idx, '/', sc%nt, &
           ' source=', trim(src_tag), ' valid_utc=', scene_sanitize_ascii(stats%valid_utc), &
           ' DATA_GAP no_coverage=', stats%n_nodata, ' (legend: / = no coverage)'
    else
      if (abs(scl%vmin) < 1000.0_sp .and. abs(scl%vmax) < 1000.0_sp) then
        write(smin, '(f8.1)') scl%vmin; write(smax, '(f8.1)') scl%vmax
      else
        write(smin, '(es10.2)') scl%vmin; write(smax, '(es10.2)') scl%vmax
      end if
      if (abs(stats%valid_min) < 10000.0_sp .and. abs(stats%valid_max) < 10000.0_sp) then
        write(vmin_s, '(f9.2)') stats%valid_min; write(vmax_s, '(f9.2)') stats%valid_max
      else
        write(vmin_s, '(es11.3)') stats%valid_min; write(vmax_s, '(es11.3)') stats%valid_max
      end if
      write(line, '(a,a,a,i0,a,i0,a,a,a,a,a,a,a,a,a,a,a,i0,a,i0,a,i0,a,a,a,a)') &
           '[', scene_kind_badge(sc%scene_kind), '] frame=', frame_idx, '/', sc%nt, &
           ' source=', trim(src_tag), ' valid_utc=', scene_sanitize_ascii(stats%valid_utc), &
           ' scale=', trim(adjustl(smin)), '..', trim(adjustl(smax)), ' ', &
           scene_sanitize_ascii(scl%units), &
           ' echo=', stats%n_echo, ' no_echo=', stats%n_no_echo, &
           ' no_cov=', stats%n_nodata, ' valid_range=', trim(adjustl(vmin_s)), '..', trim(adjustl(vmax_s))
    end if
  end function scene_format_plain_line

end module swirltran_scene_display
