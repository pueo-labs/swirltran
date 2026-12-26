!> Versioned offline scene-pack reader, writer, and validator (docs/scene-pack.md).
!>
!> Format v1:
!>   <dir>/scene.nml  : standard Fortran 2018 namelist manifest
!>   <dir>/fields.bin : unformatted stream binary with 40-byte header
!>                      ('SWRLPK01', version=1, endian=0x01020304, nx, ny, nt,
!>                       nfields, elem_bytes, reserved=0) + column-major slabs.
!>
!> Zero libraries, zero network. Validates magic, format version, endianness,
!> exact byte length, payload bit checksum, path safety, and finiteness.
module swirltran_scene
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i32, i64
  use swirltran_status, only: status_t, status_ok, status_fail, &
       STAT_INVALID_ARG, STAT_IO_ERROR, STAT_FORMAT_ERROR
  use swirltran_reduce, only: bit_checksum_sp
  implicit none
  private

  public :: SCENE_FORMAT_VERSION, SCENE_MAX_FIELDS, SCENE_MAX_DIM
  public :: scene_pack_t
  public :: scene_init, scene_destroy, scene_write, scene_read
  public :: scene_compute_checksum, is_safe_scene_dir, is_safe_creation_path
  public :: scene_has_control

  character(len=*), parameter, public :: SWIRLTRAN_VERSION = '2.4.3'
  integer(i32), parameter :: SCENE_FORMAT_VERSION = 1_i32
  integer(i32), parameter :: ENDIAN_TAG = 16909060_i32  ! 0x01020304
  character(len=8), parameter :: SCENE_MAGIC = 'SWRLPK01'
  integer, parameter :: SCENE_MAX_FIELDS = 8
  integer, parameter :: SCENE_MAX_DIM = 4096
  integer, parameter, public :: SCENE_MAX_FRAMES = 1000
  integer(i64), parameter :: SCENE_MAX_ELEMS = 64000000_i64  ! 256 MB cap
  integer(i64), parameter :: HEADER_BYTES = 40_i64

  type :: scene_pack_t
    integer :: format_version = 1
    character(len=16) :: scene_kind = 'truth'
    character(len=64) :: scene_id = ''
    character(len=128) :: title = ''
    character(len=32) :: generator_rev = 'swirltran-' // SWIRLTRAN_VERSION
    integer :: seed = 42
    integer :: nx = 0
    integer :: ny = 0
    integer :: nt = 0
    integer :: nfields = 0
    real(dp) :: dx_m = 1.0_dp
    real(dp) :: dy_m = 1.0_dp
    real(dp) :: dt_s = 0.05_dp
    real(sp) :: nodata_value = -9999.0_sp
    character(len=64) :: crs_desc = 'cartesian-local'
    character(len=32) :: wind_convention = 'u_east_v_north'
    character(len=32) :: field_names(SCENE_MAX_FIELDS) = ''
    character(len=16) :: field_units(SCENE_MAX_FIELDS) = ''
    character(len=128) :: source_desc = ''
    character(len=16) :: payload_checksum = '00000000'
    real(sp), allocatable :: data(:, :, :, :)  ! (nx, ny, nfields, nt)
  end type scene_pack_t

contains

  !> Reject empty paths, control chars, backslashes, or directory traversal ("..").
  !> A single Windows drive prefix "X:/" is allowed. Any other colon is not.
  pure function is_safe_scene_dir(dir_path) result(ok)
    character(len=*), intent(in) :: dir_path
    logical :: ok
    integer :: n, i, ic

    n = len_trim(dir_path)
    ok = (n > 0 .and. n <= 200 .and. index(dir_path(1:n), '..') == 0 .and. &
          index(dir_path(1:n), '\') == 0 .and. colon_is_drive_or_absent(dir_path(1:n)) .and. &
          index(dir_path(1:n), '//') == 0)
    if (.not. ok) return
    do i = 1, n
      ic = iachar(dir_path(i:i))
      if (ic < 32 .or. (ic >= 127 .and. ic <= 159)) then
        ok = .false.
        return
      end if
    end do
  end function is_safe_scene_dir

  !> Only this narrower subset may cross the shell boundary for directory creation.
  !> Existing packs use Fortran file I/O and keep the wider path rules above.
  pure logical function is_safe_creation_path(path) result(ok)
    character(len=*), intent(in) :: path
    character(len=*), parameter :: allowed = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789 /._-:'

    ok = is_safe_scene_dir(path)
    if (.not. ok) return
    ok = verify(trim(path), allowed) == 0 .and. path(1:1) /= '-' .and. path(1:1) /= ' '
  end function is_safe_creation_path

  !> Never let embedded ASCII controls reach a terminal or split a manifest record.
  elemental logical function scene_has_control(text) result(found)
    character(len=*), intent(in) :: text
    integer :: i, code

    found = .true.
    do i = 1, len_trim(text)
      code = iachar(text(i:i))
      if (code < 32 .or. code == 127) return
    end do
    found = .false.
  end function scene_has_control

  !> A colon is allowed only as a Windows drive prefix "X:/".
  pure function colon_is_drive_or_absent(path) result(ok)
    character(len=*), intent(in) :: path
    logical :: ok
    integer :: n, ic, colon_at

    n = len(path)
    colon_at = index(path, ':')
    if (colon_at == 0) then
      ok = .true.
      return
    end if
    ok = .false.
    if (n < 3 .or. colon_at /= 2) return
    if (path(3:3) /= '/') return
    if (index(path(3:), ':') > 0) return
    ic = iachar(path(1:1))
    ok = (ic >= iachar('A') .and. ic <= iachar('Z')) .or. &
         (ic >= iachar('a') .and. ic <= iachar('z'))
  end function colon_is_drive_or_absent

  !> Escape single quotes and strip control chars for safe Fortran namelist strings.
  pure function nml_quote(s) result(out)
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
  end function nml_quote

  subroutine scene_init(sc, nx, ny, nt, nfields, st)
    type(scene_pack_t), intent(out) :: sc
    integer, intent(in) :: nx, ny, nt, nfields
    type(status_t), intent(out) :: st
    integer(i64) :: total_elems
    integer :: alloc_stat

    st = status_ok()
    if (nx < 1 .or. ny < 1 .or. nt < 1 .or. nfields < 1 .or. &
        nx > SCENE_MAX_DIM .or. ny > SCENE_MAX_DIM .or. &
        nt > SCENE_MAX_FRAMES .or. nfields > SCENE_MAX_FIELDS) then
      st = status_fail(STAT_INVALID_ARG, 'scene_init: invalid grid/time/field dimensions')
      return
    end if
    total_elems = int(nx, i64) * int(ny, i64) * int(nt, i64) * int(nfields, i64)
    if (total_elems > SCENE_MAX_ELEMS) then
      st = status_fail(STAT_INVALID_ARG, 'scene_init: total payload exceeds 256 MB safety cap')
      return
    end if
    sc%nx = nx
    sc%ny = ny
    sc%nt = nt
    sc%nfields = nfields
    allocate(sc%data(nx, ny, nfields, nt), stat=alloc_stat)
    if (alloc_stat /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_init: insufficient memory for scene data')
      return
    end if
    sc%data = 0.0_sp
  end subroutine scene_init

  subroutine scene_destroy(sc)
    type(scene_pack_t), intent(inout) :: sc
    if (allocated(sc%data)) deallocate(sc%data)
    sc%nx = 0; sc%ny = 0; sc%nt = 0; sc%nfields = 0
  end subroutine scene_destroy

  !> Compute 8-hex-digit deterministic bit checksum over all slabs.
  pure function scene_compute_checksum(sc) result(hex_str)
    type(scene_pack_t), intent(in) :: sc
    character(len=8) :: hex_str
    integer(i64) :: h
    integer :: t, f

    h = 2166136261_i64
    do t = 1, sc%nt
      do f = 1, sc%nfields
        h = bit_checksum_sp(sc%data(:, :, f, t), h)
      end do
    end do
    write(hex_str, '(z8.8)') h
  end function scene_compute_checksum

  !> Write scene.nml and fields.bin into an existing directory dir_path.
  subroutine scene_write(sc, dir_path, st)
    type(scene_pack_t), intent(inout) :: sc
    character(len=*), intent(in) :: dir_path
    type(status_t), intent(out) :: st
    character(len=256) :: nml_path, bin_path
    integer :: u, ios, cios, i, j, f, t
    integer(i32) :: hdr(8)

    st = status_ok()
    if (.not. is_safe_scene_dir(dir_path)) then
      st = status_fail(STAT_INVALID_ARG, 'scene_write: unsafe scene directory path')
      return
    end if
    if (.not. allocated(sc%data)) then
      st = status_fail(STAT_INVALID_ARG, 'scene_write: scene data not allocated')
      return
    end if
    if (scene_has_control(sc%scene_kind // sc%scene_id // sc%title // sc%generator_rev // sc%crs_desc // &
          sc%wind_convention // sc%source_desc) .or. any(scene_has_control(sc%field_names)) .or. &
          any(scene_has_control(sc%field_units))) then
      st = status_fail(STAT_INVALID_ARG, 'scene_write: control character in metadata')
      return
    end if

    if (.not. ieee_is_finite(sc%dx_m) .or. .not. ieee_is_finite(sc%dy_m) .or. &
        .not. ieee_is_finite(sc%dt_s) .or. .not. ieee_is_finite(sc%nodata_value)) then
      st = status_fail(STAT_INVALID_ARG, 'scene_write: non-finite grid spacing or time step')
      return
    end if
    if (sc%dx_m <= 0.0_dp .or. sc%dy_m <= 0.0_dp .or. sc%dt_s <= 0.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'scene_write: invalid grid spacing or time step')
      return
    end if

    ! Reject NaN/Inf before writing.
    do t = 1, sc%nt
      do f = 1, sc%nfields
        do j = 1, sc%ny
          do i = 1, sc%nx
            if (.not. ieee_is_finite(sc%data(i, j, f, t))) then
              st = status_fail(STAT_FORMAT_ERROR, 'scene_write: non-finite value in payload')
              return
            end if
          end do
        end do
      end do
    end do

    sc%payload_checksum = scene_compute_checksum(sc)
    nml_path = trim(dir_path) // '/scene.nml'
    bin_path = trim(dir_path) // '/fields.bin'

    ! Write standard Fortran namelist manifest.
    open(newunit=u, file=trim(nml_path), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_write: cannot open ' // trim(nml_path))
      return
    end if
    write(u, '(a)', iostat=ios) '! swirltran scene pack manifest (format v1)'
    if (ios == 0) write(u, '(a)', iostat=ios) '&scene_meta'
    if (ios == 0) write(u, '(a,i0)', iostat=ios)   '  format_version = ', sc%format_version
    if (ios == 0) write(u, '(a,a)', iostat=ios)    '  scene_kind     = ', nml_quote(sc%scene_kind)
    if (ios == 0) write(u, '(a,a)', iostat=ios)    '  scene_id       = ', nml_quote(sc%scene_id)
    if (ios == 0) write(u, '(a,a)', iostat=ios)    '  title          = ', nml_quote(sc%title)
    if (ios == 0) write(u, '(a,a)', iostat=ios)    '  generator_rev  = ', nml_quote(sc%generator_rev)
    if (ios == 0) write(u, '(a,i0)', iostat=ios)   '  seed           = ', sc%seed
    if (ios == 0) write(u, '(a)', iostat=ios) '/'
    if (ios == 0) write(u, '(a)', iostat=ios) '&grid_spec'
    if (ios == 0) write(u, '(a,i0)', iostat=ios)    '  nx             = ', sc%nx
    if (ios == 0) write(u, '(a,i0)', iostat=ios)    '  ny             = ', sc%ny
    if (ios == 0) write(u, '(a,i0)', iostat=ios)    '  nt             = ', sc%nt
    if (ios == 0) write(u, '(a,i0)', iostat=ios)    '  nfields        = ', sc%nfields
    if (ios == 0) write(u, '(a,es20.12)', iostat=ios) '  dx_m           = ', sc%dx_m
    if (ios == 0) write(u, '(a,es20.12)', iostat=ios) '  dy_m           = ', sc%dy_m
    if (ios == 0) write(u, '(a,es20.12)', iostat=ios) '  dt_s           = ', sc%dt_s
    if (ios == 0) write(u, '(a,es16.8)', iostat=ios)  '  nodata_value   = ', sc%nodata_value
    if (ios == 0) write(u, '(a,a)', iostat=ios)     '  crs_desc       = ', nml_quote(sc%crs_desc)
    if (ios == 0) write(u, '(a,a)', iostat=ios)     '  wind_convention = ', nml_quote(sc%wind_convention)
    if (ios == 0) write(u, '(a)', iostat=ios) '/'
    if (ios == 0) write(u, '(a)', iostat=ios) '&fields_spec'
    do f = 1, sc%nfields
      if (ios == 0) write(u, '(a,i0,a,a)', iostat=ios) '  field_names(', f, ') = ', nml_quote(sc%field_names(f))
      if (ios == 0) write(u, '(a,i0,a,a)', iostat=ios) '  field_units(', f, ') = ', nml_quote(sc%field_units(f))
    end do
    if (ios == 0) write(u, '(a)', iostat=ios) '/'
    if (ios == 0) write(u, '(a)', iostat=ios) '&provenance'
    if (ios == 0) write(u, '(a,a)', iostat=ios) '  source_desc      = ', nml_quote(sc%source_desc)
    if (ios == 0) write(u, '(a,a)', iostat=ios) '  payload_checksum = ', nml_quote(sc%payload_checksum)
    if (ios == 0) write(u, '(a)', iostat=ios) '/'
    close(u, iostat=cios)
    if (ios /= 0 .or. cios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_write: error writing scene.nml')
      return
    end if

    ! Write unformatted stream binary payload with 40-byte header.
    open(newunit=u, file=trim(bin_path), access='stream', form='unformatted', &
         action='write', status='replace', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_write: cannot open ' // trim(bin_path))
      return
    end if
    hdr(1) = SCENE_FORMAT_VERSION
    hdr(2) = ENDIAN_TAG
    hdr(3) = int(sc%nx, i32)
    hdr(4) = int(sc%ny, i32)
    hdr(5) = int(sc%nt, i32)
    hdr(6) = int(sc%nfields, i32)
    hdr(7) = 4_i32
    hdr(8) = 0_i32
    write(u, iostat=ios) SCENE_MAGIC
    if (ios == 0) write(u, iostat=ios) hdr
    if (ios == 0) write(u, iostat=ios) sc%data
    close(u, iostat=cios)
    if (ios /= 0 .or. cios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_write: error writing fields.bin')
    end if
  end subroutine scene_write

  !> Read and strictly validate a version 1 scene pack from dir_path.
  subroutine scene_read(sc, dir_path, st)
    type(scene_pack_t), intent(out) :: sc
    character(len=*), intent(in) :: dir_path
    type(status_t), intent(out) :: st
    character(len=256) :: nml_path, bin_path
    character(len=8) :: magic, got_ck
    integer(i32) :: hdr(8)
    integer(i64) :: fsize, expected_size
    integer :: u, ios, i, j, f, t

    integer :: format_version, seed, nx, ny, nt, nfields
    character(len=16) :: scene_kind, payload_checksum
    character(len=64) :: scene_id, crs_desc
    character(len=128) :: title, source_desc
    character(len=32) :: generator_rev, wind_convention
    character(len=32) :: field_names(SCENE_MAX_FIELDS)
    character(len=16) :: field_units(SCENE_MAX_FIELDS)
    real(dp) :: dx_m, dy_m, dt_s
    real(sp) :: nodata_value

    namelist /scene_meta/ format_version, scene_kind, scene_id, title, generator_rev, seed
    namelist /grid_spec/ nx, ny, nt, nfields, dx_m, dy_m, dt_s, nodata_value, &
         crs_desc, wind_convention
    namelist /fields_spec/ field_names, field_units
    namelist /provenance/ source_desc, payload_checksum

    st = status_ok()
    if (.not. is_safe_scene_dir(dir_path)) then
      st = status_fail(STAT_INVALID_ARG, 'scene_read: unsafe scene directory path')
      return
    end if

    format_version = 0; seed = 0; nx = 0; ny = 0; nt = 0; nfields = 0
    scene_kind = ''; scene_id = ''; title = ''; generator_rev = ''
    crs_desc = ''; wind_convention = ''; source_desc = ''; payload_checksum = ''
    field_names = ''; field_units = ''
    dx_m = 1.0_dp; dy_m = 1.0_dp; dt_s = 0.05_dp; nodata_value = -9999.0_sp

    nml_path = trim(dir_path) // '/scene.nml'
    bin_path = trim(dir_path) // '/fields.bin'

    open(newunit=u, file=trim(nml_path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_read: cannot open ' // trim(nml_path))
      return
    end if
    read(u, nml=scene_meta, iostat=ios)
    if (ios == 0) read(u, nml=grid_spec, iostat=ios)
    if (ios == 0) read(u, nml=fields_spec, iostat=ios)
    if (ios == 0) read(u, nml=provenance, iostat=ios)
    close(u)
    if (ios /= 0) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: invalid namelist in scene.nml')
      return
    end if

    if (scene_has_control(scene_kind // scene_id // title // generator_rev // crs_desc // wind_convention // &
          source_desc // payload_checksum) .or. any(scene_has_control(field_names)) .or. &
          any(scene_has_control(field_units))) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: control character in metadata')
      return
    end if
    if (format_version /= int(SCENE_FORMAT_VERSION)) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: unsupported format_version in scene.nml')
      return
    end if
    if (.not. ieee_is_finite(dx_m) .or. .not. ieee_is_finite(dy_m) .or. &
        .not. ieee_is_finite(dt_s) .or. .not. ieee_is_finite(nodata_value)) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: non-finite spacing or dt in scene.nml')
      return
    end if
    if (dx_m <= 0.0_dp .or. dy_m <= 0.0_dp .or. dt_s <= 0.0_dp) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: invalid spacing or dt in scene.nml')
      return
    end if
    if (nx < 1 .or. ny < 1 .or. nt < 1 .or. nfields < 1 .or. &
        nx > SCENE_MAX_DIM .or. ny > SCENE_MAX_DIM .or. &
        nt > SCENE_MAX_FRAMES .or. nfields > SCENE_MAX_FIELDS) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: dimensions out of bounds in scene.nml')
      return
    end if
    if (int(nx, i64) * int(ny, i64) * int(nt, i64) * int(nfields, i64) > SCENE_MAX_ELEMS) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: payload exceeds 256 MB safety cap')
      return
    end if

    ! Verify binary byte length BEFORE allocating payload memory (anti-OOM guard).
    inquire(file=trim(bin_path), size=fsize, iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_read: cannot stat ' // trim(bin_path))
      return
    end if
    expected_size = HEADER_BYTES + 4_i64 * int(nx, i64) * int(ny, i64) * &
         int(nt, i64) * int(nfields, i64)
    if (fsize /= expected_size) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: fields.bin byte length mismatch')
      return
    end if

    call scene_init(sc, nx, ny, nt, nfields, st)
    if (st%code /= 0) return

    sc%format_version = format_version
    sc%scene_kind = scene_kind
    sc%scene_id = scene_id
    sc%title = title
    sc%generator_rev = generator_rev
    sc%seed = seed
    sc%dx_m = dx_m; sc%dy_m = dy_m; sc%dt_s = dt_s
    sc%nodata_value = nodata_value
    sc%crs_desc = crs_desc
    sc%wind_convention = wind_convention
    sc%field_names = field_names
    sc%field_units = field_units
    sc%source_desc = source_desc
    sc%payload_checksum = payload_checksum

    open(newunit=u, file=trim(bin_path), access='stream', form='unformatted', &
         action='read', status='old', iostat=ios)
    if (ios /= 0) then
      call scene_destroy(sc)
      st = status_fail(STAT_IO_ERROR, 'scene_read: cannot open ' // trim(bin_path))
      return
    end if
    read(u, iostat=ios) magic
    if (ios == 0) read(u, iostat=ios) hdr
    if (ios /= 0) then
      close(u)
      call scene_destroy(sc)
      st = status_fail(STAT_IO_ERROR, 'scene_read: truncated binary header')
      return
    end if

    if (magic /= SCENE_MAGIC) then
      close(u); call scene_destroy(sc)
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: bad binary magic')
      return
    end if
    if (hdr(1) /= SCENE_FORMAT_VERSION) then
      close(u); call scene_destroy(sc)
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: binary version mismatch')
      return
    end if
    if (hdr(2) /= ENDIAN_TAG) then
      close(u); call scene_destroy(sc)
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: binary endianness mismatch')
      return
    end if
    if (hdr(3) /= int(nx, i32) .or. hdr(4) /= int(ny, i32) .or. &
        hdr(5) /= int(nt, i32) .or. hdr(6) /= int(nfields, i32) .or. &
        hdr(7) /= 4_i32 .or. hdr(8) /= 0_i32) then
      close(u); call scene_destroy(sc)
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: binary header dims or reserved field invalid')
      return
    end if

    read(u, iostat=ios) sc%data
    close(u)
    if (ios /= 0) then
      call scene_destroy(sc)
      st = status_fail(STAT_IO_ERROR, 'scene_read: failed reading field payload')
      return
    end if

    ! Reject non-finite values in loaded payload.
    do t = 1, nt
      do f = 1, nfields
        do j = 1, ny
          do i = 1, nx
            if (.not. ieee_is_finite(sc%data(i, j, f, t))) then
              call scene_destroy(sc)
              st = status_fail(STAT_FORMAT_ERROR, 'scene_read: NaN/Inf in payload')
              return
            end if
          end do
        end do
      end do
    end do

    got_ck = scene_compute_checksum(sc)
    if (trim(got_ck) /= trim(sc%payload_checksum)) then
      call scene_destroy(sc)
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: payload checksum mismatch')
    end if
  end subroutine scene_read

end module swirltran_scene
