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
  public :: scene_compute_checksum, is_safe_scene_dir

  integer(i32), parameter :: SCENE_FORMAT_VERSION = 1_i32
  integer(i32), parameter :: ENDIAN_TAG = 16909060_i32  ! 0x01020304
  character(len=8), parameter :: SCENE_MAGIC = 'SWRLPK01'
  integer, parameter :: SCENE_MAX_FIELDS = 8
  integer, parameter :: SCENE_MAX_DIM = 1024
  integer(i64), parameter :: HEADER_BYTES = 40_i64

  type :: scene_pack_t
    integer :: format_version = 1
    character(len=16) :: scene_kind = 'truth'
    character(len=64) :: scene_id = ''
    character(len=128) :: title = ''
    character(len=32) :: generator_rev = 'swirltran-0.2.0'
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

  !> Reject empty paths or directory traversal ("..").
  pure function is_safe_scene_dir(dir_path) result(ok)
    character(len=*), intent(in) :: dir_path
    logical :: ok
    integer :: n

    n = len_trim(dir_path)
    ok = (n > 0 .and. n <= 200 .and. index(dir_path(1:n), '..') == 0)
  end function is_safe_scene_dir

  subroutine scene_init(sc, nx, ny, nt, nfields, st)
    type(scene_pack_t), intent(out) :: sc
    integer, intent(in) :: nx, ny, nt, nfields
    type(status_t), intent(out) :: st

    st = status_ok()
    if (nx < 1 .or. ny < 1 .or. nt < 1 .or. nfields < 1 .or. &
        nx > SCENE_MAX_DIM .or. ny > SCENE_MAX_DIM .or. &
        nt > 1000 .or. nfields > SCENE_MAX_FIELDS) then
      st = status_fail(STAT_INVALID_ARG, 'scene_init: invalid grid/time/field dimensions')
      return
    end if
    sc%nx = nx
    sc%ny = ny
    sc%nt = nt
    sc%nfields = nfields
    allocate(sc%data(nx, ny, nfields, nt))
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
    integer :: u, ios, i, j, f, t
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
    write(u, '(a)') '! swirltran scene pack manifest (format v1)'
    write(u, '(a)') '&scene_meta'
    write(u, '(a,i0)')   '  format_version = ', sc%format_version
    write(u, '(a,a,a)')  "  scene_kind     = '", trim(sc%scene_kind), "'"
    write(u, '(a,a,a)')  "  scene_id       = '", trim(sc%scene_id), "'"
    write(u, '(a,a,a)')  "  title          = '", trim(sc%title), "'"
    write(u, '(a,a,a)')  "  generator_rev  = '", trim(sc%generator_rev), "'"
    write(u, '(a,i0)')   '  seed           = ', sc%seed
    write(u, '(a)') '/'
    write(u, '(a)') '&grid_spec'
    write(u, '(a,i0)')    '  nx             = ', sc%nx
    write(u, '(a,i0)')    '  ny             = ', sc%ny
    write(u, '(a,i0)')    '  nt             = ', sc%nt
    write(u, '(a,i0)')    '  nfields        = ', sc%nfields
    write(u, '(a,es20.12)') '  dx_m           = ', sc%dx_m
    write(u, '(a,es20.12)') '  dy_m           = ', sc%dy_m
    write(u, '(a,es20.12)') '  dt_s           = ', sc%dt_s
    write(u, '(a,es16.8)')  '  nodata_value   = ', sc%nodata_value
    write(u, '(a,a,a)')   "  crs_desc       = '", trim(sc%crs_desc), "'"
    write(u, '(a,a,a)')   "  wind_convention = '", trim(sc%wind_convention), "'"
    write(u, '(a)') '/'
    write(u, '(a)') '&fields_spec'
    do f = 1, sc%nfields
      write(u, '(a,i0,a,a,a)') '  field_names(', f, ") = '", trim(sc%field_names(f)), "'"
      write(u, '(a,i0,a,a,a)') '  field_units(', f, ") = '", trim(sc%field_units(f)), "'"
    end do
    write(u, '(a)') '/'
    write(u, '(a)') '&provenance'
    write(u, '(a,a,a)') "  source_desc      = '", trim(sc%source_desc), "'"
    write(u, '(a,a,a)') "  payload_checksum = '", trim(sc%payload_checksum), "'"
    write(u, '(a)') '/'
    close(u, iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scene_write: error closing scene.nml')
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
    close(u, iostat=ios)
    if (ios /= 0) then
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

    if (format_version /= int(SCENE_FORMAT_VERSION)) then
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: unsupported format_version in scene.nml')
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

    inquire(file=trim(bin_path), size=fsize, iostat=ios)
    if (ios /= 0) then
      call scene_destroy(sc)
      st = status_fail(STAT_IO_ERROR, 'scene_read: cannot stat ' // trim(bin_path))
      return
    end if
    expected_size = HEADER_BYTES + 4_i64 * int(nx, i64) * int(ny, i64) * &
         int(nt, i64) * int(nfields, i64)
    if (fsize /= expected_size) then
      call scene_destroy(sc)
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: fields.bin byte length mismatch')
      return
    end if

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
        hdr(5) /= int(nt, i32) .or. hdr(6) /= int(nfields, i32) .or. hdr(7) /= 4_i32) then
      close(u); call scene_destroy(sc)
      st = status_fail(STAT_FORMAT_ERROR, 'scene_read: binary header dims disagree with manifest')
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
