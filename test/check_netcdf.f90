!> Wave 31 verification suite for pure-Fortran scientific format interop:
!> NetCDF-3 (CDF-1/2/5), Legacy VTK, raw binary streams, and .npy/.csv/.asc export.
program check_netcdf
  use, intrinsic :: iso_fortran_env, only: output_unit, int32, real32, real64
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy
  use swirltran_scene_display, only: scene_prov_t, scene_is_nodata
  use swirltran_ingest, only: asc_grid_t, asc_read_grid, asc_destroy, &
       npy_read_to_scene_pack, csv_read_to_scene_pack
  use swirltran_netcdf, only: nc3_read_to_scene_pack, nc3_write_scene_pack, &
       nc3_write_info, nc3_write_info_json, &
       vtk_read_to_scene_pack, vtk_write_scene_pack, vtk_write_volume_3d, &
       raw_read_to_scene_pack, fseq_read_to_scene_pack, &
       npy_write_scene_pack, csv_write_scene_pack, asc_write_scene_pack
  implicit none

  integer :: failures

  failures = 0
  call test_netcdf3_cdf1_roundtrip()
  call test_netcdf3_cf18_and_4d()
  call test_netcdf3_regressions()
  call test_vtk_roundtrip()
  call test_raw_binary_streams()
  call test_npy_csv_asc_exports()
  call test_vtk_3d_volume_roundtrip()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_netcdf: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_netcdf: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_netcdf3_cdf1_roundtrip()
    character(len=*), parameter :: NC_FILE = 'build_test_nc3_rt.nc'
    type(scene_pack_t) :: src, dst, dst2
    type(scene_prov_t) :: prov
    type(status_t) :: st
    integer :: i, j, t, u, ios
    real(sp) :: max_err

    call scene_init(src, 12, 8, 3, 2, st)
    call expect(status_is_ok(st), 'scene_init for NetCDF-3 round-trip')
    src%title = 'Test NC3 Pack'
    src%field_names(1) = 'temperature'
    src%field_units(1) = 'K'
    src%field_names(2) = 'vorticity'
    src%field_units(2) = '1/s'
    do t = 1, 3
      do j = 1, 8
        do i = 1, 12
          src%data(i, j, 1, t) = 280.0_sp + real(i, sp) * 0.5_sp + real(j, sp) * 0.25_sp + real(t, sp)
          src%data(i, j, 2, t) = -1.0_sp + real(i - j, sp) * 0.1_sp * real(t, sp)
        end do
      end do
    end do
    ! Insert a _FillValue nodata cell to verify nodata preservation.
    src%data(4, 5, 1, 2) = src%nodata_value

    call nc3_write_scene_pack(NC_FILE, src, st)
    call expect(status_is_ok(st), 'nc3_write_scene_pack writes CDF-1 cleanly')

    call nc3_read_to_scene_pack(NC_FILE, dst, prov, st)
    call expect(status_is_ok(st), 'nc3_read_to_scene_pack reads default first variable')
    if (status_is_ok(st)) then
      call expect(dst%nx == 12 .and. dst%ny == 8 .and. dst%nt == 3, 'NC3 dimensions preserved')
      call expect(trim(dst%field_names(1)) == 'temperature' .and. trim(dst%field_units(1)) == 'K', &
           'NC3 variable name and units attribute preserved')
      call expect(scene_is_nodata(dst%data(4, 5, 1, 2), dst%nodata_value), &
           'NC3 _FillValue cell preserved as nodata')
      dst%data(4, 5, 1, 2) = src%data(4, 5, 1, 2)
      max_err = maxval(abs(dst%data(:, :, 1, :) - src%data(:, :, 1, :)))
      call expect(max_err <= 0.0_sp, 'NC3 float32 big-endian payload round-trips bit-exact')
      call scene_destroy(dst)
    end if

    call nc3_read_to_scene_pack(NC_FILE, dst2, prov, st, var_name='vorticity')
    call expect(status_is_ok(st), 'nc3_read_to_scene_pack selects second variable by name')
    if (status_is_ok(st)) then
      call expect(trim(dst2%field_names(1)) == 'vorticity' .and. trim(dst2%field_units(1)) == '1/s', &
           'second NC3 variable metadata matches')
      max_err = maxval(abs(dst2%data(:, :, 1, :) - src%data(:, :, 2, :)))
      call expect(max_err <= 0.0_sp, 'second NC3 variable payload matches bit-exact')
      call scene_destroy(dst2)
    end if

    call scene_destroy(src)
    open(newunit=u, file=NC_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
  end subroutine test_netcdf3_cdf1_roundtrip

  !> Wave 38 CF-1.8 NetCDF-3 test: packed NC_SHORT with scale_factor + add_offset +
  !> int16 _FillValue, 4D (time, lev, lat, lon) vertical level slicing, ascending lat
  !> auto-orientation (no flip), unused huge dim, and nc3_write_info schema output.
  subroutine test_netcdf3_cf18_and_4d()
    character(len=*), parameter :: NC_CF = 'build_test_nc3_cf18_4d.nc'
    type(scene_pack_t) :: dst
    type(scene_prov_t) :: prov
    type(status_t) :: st
    integer :: u, ios, i, j, l
    integer(i64) :: pos_lat_off, pos_var_off, p_lat_begin, p_var_begin
    integer :: raw16

    ! Build a spec-compliant CDF-1 file:
    !   dims: time=1, lev=2, lat=2, lon=3, station=99999 (unused large dim!)
    !   var 1: float32 lat(lat) = [-30.0, +30.0] (ascending S->N -> auto flip_y=.false.)
    !   var 2: int16 sst(time, lev, lat, lon) with _FillValue=-32767 (int16),
    !          scale_factor=0.01 (float32), add_offset=273.15 (float32), units='K'
    open(newunit=u, file=NC_CF, access='stream', form='unformatted', action='write', status='replace', iostat=ios)
    write(u) 'CDF', achar(1)
    call put_be32(u, 0)         ! numrecs = 0
    call put_be32(u, 10)        ! NC_DIMENSION
    call put_be32(u, 5)         ! ndims = 5
    call put_nc_str(u, 'time');    call put_be32(u, 1)
    call put_nc_str(u, 'lev');     call put_be32(u, 2)
    call put_nc_str(u, 'lat');     call put_be32(u, 2)
    call put_nc_str(u, 'lon');     call put_be32(u, 3)
    call put_nc_str(u, 'station'); call put_be32(u, 99999)
    call put_be32(u, 0); call put_be32(u, 0) ! global attrs absent

    call put_be32(u, 11)        ! NC_VARIABLE
    call put_be32(u, 2)         ! nvars = 2
    ! Var 1: lat(lat)
    call put_nc_str(u, 'lat')
    call put_be32(u, 1); call put_be32(u, 2) ! dimid=2 (lat)
    call put_be32(u, 0); call put_be32(u, 0) ! var attrs absent
    call put_be32(u, 5)                      ! NC_FLOAT
    call put_be32(u, 8)                      ! vsize = 2*4 = 8
    inquire(unit=u, pos=pos_lat_off)
    call put_be32(u, 0)                      ! placeholder begin

    ! Var 2: sst(time, lev, lat, lon)
    call put_nc_str(u, 'sst')
    call put_be32(u, 4); call put_be32(u, 0); call put_be32(u, 1); call put_be32(u, 2); call put_be32(u, 3)
    call put_be32(u, 12); call put_be32(u, 4) ! 4 CF-1.8 attributes
    call put_nc_str(u, '_FillValue'); call put_be32(u, 3); call put_be32(u, 1)
    call put_be16(u, -32767); write(u) achar(0), achar(0)
    call put_nc_str(u, 'scale_factor'); call put_be32(u, 5); call put_be32(u, 1); call put_be_f32(u, 0.01_sp)
    call put_nc_str(u, 'add_offset');   call put_be32(u, 5); call put_be32(u, 1); call put_be_f32(u, 273.15_sp)
    call put_nc_str(u, 'units');        call put_be32(u, 2); call put_be32(u, 1); write(u) 'K', achar(0), achar(0), achar(0)
    call put_be32(u, 3)                      ! NC_SHORT
    call put_be32(u, 24)                     ! vsize = 1*2*2*3*2 = 24
    inquire(unit=u, pos=pos_var_off)
    call put_be32(u, 0)                      ! placeholder begin

    inquire(unit=u, pos=p_lat_begin)
    call put_be_f32(u, -30.0_sp)
    call put_be_f32(u,  30.0_sp)
    inquire(unit=u, pos=p_var_begin)
    ! Level 1: raw = 1000*(j-1) + 100*i (except (2,1) = -32767 fill)
    ! Level 2: raw = 2000 + 1000*(j-1) + 100*i
    do l = 1, 2
      do j = 1, 2
        do i = 1, 3
          if (l == 1 .and. j == 1 .and. i == 2) then
            raw16 = -32767
          else
            raw16 = (l - 1) * 2000 + (j - 1) * 1000 + i * 100
          end if
          call put_be16(u, raw16)
        end do
      end do
    end do
    ! Patch exact 0-based begin offsets.
    write(u, pos=pos_lat_off) achar(int(iand(ishft(p_lat_begin - 1_i64, -24), 255_i64))), &
                              achar(int(iand(ishft(p_lat_begin - 1_i64, -16), 255_i64))), &
                              achar(int(iand(ishft(p_lat_begin - 1_i64,  -8), 255_i64))), &
                              achar(int(iand(p_lat_begin - 1_i64, 255_i64)))
    write(u, pos=pos_var_off) achar(int(iand(ishft(p_var_begin - 1_i64, -24), 255_i64))), &
                              achar(int(iand(ishft(p_var_begin - 1_i64, -16), 255_i64))), &
                              achar(int(iand(ishft(p_var_begin - 1_i64,  -8), 255_i64))), &
                              achar(int(iand(p_var_begin - 1_i64, 255_i64)))
    close(u)

    ! Read Level 1: ascending lat => j=1 stays at j=1! (1,1) = 100*0.01+273.15 = 274.15; (2,1) = nodata!
    call nc3_read_to_scene_pack(NC_CF, dst, prov, st, var_name='sst', level_idx=1)
    call expect(status_is_ok(st), 'CF-1.8 4D packed NC_SHORT level 1 read ok')
    if (status_is_ok(st)) then
      call expect(dst%nx == 3 .and. dst%ny == 2 .and. dst%nt == 1, 'CF-1.8 4D slice dims 3x2x1')
      call expect(abs(dst%data(1, 1, 1, 1) - 274.15_sp) < 1.0e-3_sp, 'CF-1.8 scale+offset + ascending lat exact at (1,1)')
      call expect(abs(dst%data(3, 2, 1, 1) - 286.15_sp) < 1.0e-3_sp, 'CF-1.8 scale+offset + ascending lat exact at (3,2)')
      call expect(scene_is_nodata(dst%data(2, 1, 1, 1), dst%nodata_value), 'CF-1.8 int16 _FillValue masked before scaling')
      call scene_destroy(dst)
    end if

    ! Read Level 2: (1,1) = 2100*0.01+273.15 = 294.15.
    call nc3_read_to_scene_pack(NC_CF, dst, prov, st, var_name='sst', level_idx=2)
    call expect(status_is_ok(st), 'CF-1.8 4D packed NC_SHORT level 2 read ok')
    if (status_is_ok(st)) then
      call expect(abs(dst%data(1, 1, 1, 1) - 294.15_sp) < 1.0e-3_sp, 'CF-1.8 level 2 offset exact at (1,1)')
      call scene_destroy(dst)
    end if

    ! Reject out-of-range level 3 cleanly.
    call nc3_read_to_scene_pack(NC_CF, dst, prov, st, var_name='sst', level_idx=3)
    call expect(.not. status_is_ok(st), 'CF-1.8 4D rejects out-of-range --level 3')

    ! Wave 55: 4D vertical-cube auto-stack (nt=1, nlev=2 -> nt=2 frames for 3D volumetric explore).
    call nc3_read_to_scene_pack(NC_CF, dst, prov, st, var_name='sst', load_all_levels=.true.)
    call expect(status_is_ok(st) .and. dst%nx == 3 .and. dst%ny == 2 .and. dst%nt == 2, &
         'CF-1.8 4D load_all_levels stacks vertical levels into 3D volume (nt=2)')
    if (status_is_ok(st)) then
      call expect(abs(dst%data(3, 2, 1, 1) - 286.15_sp) < 1.0e-3_sp .and. &
           abs(dst%data(1, 1, 1, 2) - 294.15_sp) < 1.0e-3_sp, &
           'CF-1.8 4D stacked vertical levels match exact level 1 and level 2 values')
      call scene_destroy(dst)
    end if

    ! Verify ncdump-style schema inspector and JSON inventory run cleanly.
    call nc3_write_info(output_unit, NC_CF, st)
    call expect(status_is_ok(st), 'nc3_write_info inspects CF-1.8 file cleanly')
    block
      integer :: ju, jios
      character(len=1024) :: jline
      open(newunit=ju, status='scratch', form='formatted', action='readwrite')
      call nc3_write_info_json(ju, NC_CF, st)
      write(ju, '(a)') ''
      call expect(status_is_ok(st), 'nc3_write_info_json inspects CF-1.8 file cleanly')
      rewind(ju)
      read(ju, '(a)', iostat=jios) jline
      close(ju)
      call expect(jios == 0 .and. index(jline, '"cdf_version":1') > 0 .and. &
           index(jline, '"name":"sst"') > 0 .and. index(jline, '"units":"K"') > 0, &
           'nc3_write_info_json emits CDF version, variable name, and units')
    end block

    open(newunit=u, file=NC_CF, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
  end subroutine test_netcdf3_cf18_and_4d

  subroutine put_nc_str(u, s)
    integer, intent(in) :: u
    character(len=*), intent(in) :: s
    integer :: n, pad, k
    n = len(s)
    pad = mod(4 - mod(n, 4), 4)
    call put_be32(u, n)
    write(u) s
    do k = 1, pad
      write(u) achar(0)
    end do
  end subroutine put_nc_str

  subroutine put_be16(u, val)
    integer, intent(in) :: u, val
    integer :: v
    v = modulo(val, 65536)
    write(u) achar(v / 256), achar(mod(v, 256))
  end subroutine put_be16

  subroutine put_be_f32(u, val)
    integer, intent(in) :: u
    real(sp), intent(in) :: val
    integer(int32) :: bits
    bits = transfer(val, 0_int32)
    call put_be32(u, int(bits))
  end subroutine put_be_f32

  subroutine test_netcdf3_regressions()
    character(len=*), parameter :: NC_BYTE_FILE = 'build_test_nc3_byte.nc'
    character(len=*), parameter :: NC_TRUNC_FILE = 'build_test_nc3_trunc.nc'
    type(scene_pack_t) :: src, dst
    type(scene_prov_t) :: prov
    type(status_t) :: st
    integer :: u, ios
    integer :: vals(6)

    ! 1. Unsafe path traversal and backslash rejection across NetCDF and VTK I/O.
    call scene_init(src, 4, 4, 1, 1, st)
    call nc3_write_scene_pack('../evil_nc3.nc', src, st)
    call expect(.not. status_is_ok(st), 'nc3_write_scene_pack rejects .. traversal')
    call nc3_read_to_scene_pack('../evil_nc3.nc', dst, prov, st)
    call expect(.not. status_is_ok(st), 'nc3_read_to_scene_pack rejects .. traversal')
    call vtk_write_scene_pack('bad\path.vtk', src, st)
    call expect(.not. status_is_ok(st), 'vtk_write_scene_pack rejects backslash path')
    call vtk_read_to_scene_pack('bad\path.vtk', dst, prov, st)
    call expect(.not. status_is_ok(st), 'vtk_read_to_scene_pack rejects backslash path')
    call scene_destroy(src)

    ! 2. Minimal valid CDF-1 file with a 2x3 signed NC_BYTE (type=1) variable:
    !    values [-128, -42, -1, 0, 1, 127] padded to 8 bytes.
    ! Header size: magic(4)+numrecs(4)+dimlist(8 + 2*12 = 32)+gatt(8)+
    !              varlist(8 + name(8)+ndims(4)+dimids(8)+vatt(8)+type(4)+vsize(4)+begin(4) = 48) = 96 bytes.
    open(newunit=u, file=NC_BYTE_FILE, access='stream', form='unformatted', &
         action='write', status='replace', iostat=ios)
    write(u) 'CDF', achar(1)
    call put_be32(u, 0)         ! numrecs = 0
    call put_be32(u, 10)        ! NC_DIMENSION
    call put_be32(u, 2)         ! ndims = 2
    call put_be32(u, 1); write(u) 'y', achar(0), achar(0), achar(0); call put_be32(u, 2)
    call put_be32(u, 1); write(u) 'x', achar(0), achar(0), achar(0); call put_be32(u, 3)
    call put_be32(u, 0); call put_be32(u, 0)  ! global attrs = ABSENT
    call put_be32(u, 11)        ! NC_VARIABLE
    call put_be32(u, 1)         ! nvars = 1
    call put_be32(u, 1); write(u) 'b', achar(0), achar(0), achar(0)
    call put_be32(u, 2); call put_be32(u, 0); call put_be32(u, 1)
    call put_be32(u, 0); call put_be32(u, 0)  ! var attrs = ABSENT
    call put_be32(u, 1)         ! NC_BYTE = 1
    call put_be32(u, 8)         ! vsize = 8 (padded)
    call put_be32(u, 96)        ! begin offset = 96
    ! Row 0 (north -> y=2): -128, -42, -1 ; Row 1 (south -> y=1): 0, 1, 127
    vals = [-128, -42, -1, 0, 1, 127]
    write(u) achar(modulo(vals(1), 256)), achar(modulo(vals(2), 256)), achar(modulo(vals(3), 256)), &
             achar(modulo(vals(4), 256)), achar(modulo(vals(5), 256)), achar(modulo(vals(6), 256)), &
             achar(0), achar(0)
    close(u)

    call nc3_read_to_scene_pack(NC_BYTE_FILE, dst, prov, st)
    call expect(status_is_ok(st), 'nc3_read_to_scene_pack reads signed NC_BYTE variable')
    if (status_is_ok(st)) then
      call expect(dst%nx == 3 .and. dst%ny == 2, 'NC_BYTE dims 3x2')
      call expect(abs(dst%data(1, 2, 1, 1) + 128.0_sp) < 1.0e-5_sp .and. &
                  abs(dst%data(2, 2, 1, 1) + 42.0_sp) < 1.0e-5_sp .and. &
                  abs(dst%data(3, 2, 1, 1) + 1.0_sp) < 1.0e-5_sp .and. &
                  abs(dst%data(3, 1, 1, 1) - 127.0_sp) < 1.0e-5_sp, &
                  'NC_BYTE signed negative values decoded accurately (-128..-1, 127)')
      call scene_destroy(dst)
    end if
    open(newunit=u, file=NC_BYTE_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')

    ! 3. Truncated corrupt attribute table rejected cleanly without OOB read.
    open(newunit=u, file=NC_TRUNC_FILE, access='stream', form='unformatted', &
         action='write', status='replace', iostat=ios)
    write(u) 'CDF', achar(1)
    call put_be32(u, 0)
    call put_be32(u, 0); call put_be32(u, 0)  ! dims absent
    call put_be32(u, 12); call put_be32(u, 1) ! 1 global attr
    call put_be32(u, 4); write(u) 'note'
    call put_be32(u, 2); call put_be32(u, 50000) ! claims 50,000 chars but EOF follows!
    close(u)
    call nc3_read_to_scene_pack(NC_TRUNC_FILE, dst, prov, st)
    call expect(.not. status_is_ok(st), 'nc3_read_to_scene_pack rejects truncated attribute payload')
    open(newunit=u, file=NC_TRUNC_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')

    ! 4. Wave 42 regressions: bad CDF version rejected by nc3_write_info; co-gridded multi-field
    !    NetCDF-3 auto-load; multi-SCALARS VTK round-trip; VTK slash '/' token rejected cleanly.
    block
      character(len=*), parameter :: NC_BADVER = 'build_test_nc3_badver.nc'
      character(len=*), parameter :: NC_MULTI  = 'build_test_nc3_multi.nc'
      character(len=*), parameter :: VTK_MULTI = 'build_test_vtk_multi.vtk'
      character(len=*), parameter :: VTK_SLASH = 'build_test_vtk_slash.vtk'
      type(scene_pack_t) :: ms, md
      integer :: ii, jj

      open(newunit=u, file=NC_BADVER, access='stream', form='unformatted', action='write', status='replace')
      write(u) 'CDF', achar(9)
      call put_be32(u, 0)
      close(u)
      call nc3_write_info(output_unit, NC_BADVER, st)
      call expect(.not. status_is_ok(st), 'nc3_write_info rejects unsupported CDF version 9')
      open(newunit=u, file=NC_BADVER, status='old', iostat=ios); if (ios == 0) close(u, status='delete')

      call scene_init(ms, 6, 4, 2, 2, st)
      ms%field_names(1) = 'u'; ms%field_units(1) = 'm/s'
      ms%field_names(2) = 'v'; ms%field_units(2) = 'm/s'
      do jj = 1, 4
        do ii = 1, 6
          ms%data(ii, jj, 1, 1) = real(ii, sp)
          ms%data(ii, jj, 2, 1) = real(-jj, sp)
          ms%data(ii, jj, 1, 2) = real(ii + 10, sp)
          ms%data(ii, jj, 2, 2) = real(-jj - 10, sp)
        end do
      end do
      call nc3_write_scene_pack(NC_MULTI, ms, st)
      call expect(status_is_ok(st), 'nc3_write_scene_pack writes co-gridded (u, v)')
      call nc3_read_to_scene_pack(NC_MULTI, md, prov, st)
      call expect(status_is_ok(st) .and. md%nfields == 2 .and. &
                  trim(md%field_names(1)) == 'u' .and. trim(md%field_names(2)) == 'v', &
                  'nc3_read_to_scene_pack loads all co-gridded vector fields (u, v)')
      if (status_is_ok(st)) then
        call expect(maxval(abs(md%data - ms%data)) < 1.0e-5_sp, 'co-gridded (u, v) NetCDF-3 data exact')
        call scene_destroy(md)
      end if
      open(newunit=u, file=NC_MULTI, status='old', iostat=ios); if (ios == 0) close(u, status='delete')

      call vtk_write_scene_pack(VTK_MULTI, ms, st, frame_idx=1)
      call expect(status_is_ok(st), 'vtk_write_scene_pack writes 2-field SCALARS')
      call vtk_read_to_scene_pack(VTK_MULTI, md, prov, st)
      call expect(status_is_ok(st) .and. md%nfields == 2 .and. &
                  trim(md%field_names(1)) == 'u' .and. trim(md%field_names(2)) == 'v', &
                  'vtk_read_to_scene_pack recovers multiple SCALARS blocks')
      if (status_is_ok(st)) then
        call expect(maxval(abs(md%data(:, :, :, 1) - ms%data(:, :, :, 1))) < 1.0e-5_sp, &
             'multi-SCALARS VTK round-trip exact')
        call scene_destroy(md)
      end if
      open(newunit=u, file=VTK_MULTI, status='old', iostat=ios); if (ios == 0) close(u, status='delete')
      call scene_destroy(ms)

      open(newunit=u, file=VTK_SLASH, status='replace', action='write')
      write(u, '(a)') '# vtk DataFile Version 3.0'
      write(u, '(a)') 'Slash Test'
      write(u, '(a)') 'ASCII'
      write(u, '(a)') 'DATASET STRUCTURED_POINTS'
      write(u, '(a)') 'DIMENSIONS 2 2 1'
      write(u, '(a)') 'POINT_DATA 4'
      write(u, '(a)') 'SCALARS f float 1'
      write(u, '(a)') 'LOOKUP_TABLE default'
      write(u, '(a)') '1.0 / 3.0 4.0'
      close(u)
      call vtk_read_to_scene_pack(VTK_SLASH, md, prov, st)
      call expect(.not. status_is_ok(st), 'vtk_read_to_scene_pack rejects list-directed slash token')
      open(newunit=u, file=VTK_SLASH, status='old', iostat=ios); if (ios == 0) close(u, status='delete')
    end block
  end subroutine test_netcdf3_regressions

  subroutine put_be32(u, val)
    integer, intent(in) :: u, val
    integer :: b0, b1, b2, b3
    b0 = iand(ishft(val, -24), 255)
    b1 = iand(ishft(val, -16), 255)
    b2 = iand(ishft(val, -8), 255)
    b3 = iand(val, 255)
    write(u) achar(b0), achar(b1), achar(b2), achar(b3)
  end subroutine put_be32

  subroutine test_vtk_roundtrip()
    character(len=*), parameter :: VTK_FILE = 'build_test_grid.vtk'
    type(scene_pack_t) :: src, dst
    type(scene_prov_t) :: prov
    type(status_t) :: st
    integer :: i, j, u, ios

    call scene_init(src, 10, 6, 1, 1, st)
    src%title = 'VTK Test'
    src%field_names(1) = 'pressure'
    do j = 1, 6
      do i = 1, 10
        src%data(i, j, 1, 1) = real(i * 10 + j, sp) * 0.25_sp
      end do
    end do
    call vtk_write_scene_pack(VTK_FILE, src, st)
    call expect(status_is_ok(st), 'vtk_write_scene_pack succeeds')
    call vtk_read_to_scene_pack(VTK_FILE, dst, prov, st)
    call expect(status_is_ok(st), 'vtk_read_to_scene_pack succeeds')
    if (status_is_ok(st)) then
      call expect(dst%nx == 10 .and. dst%ny == 6 .and. trim(dst%field_names(1)) == 'pressure', &
           'VTK dims and scalar name preserved')
      call expect(maxval(abs(dst%data(:, :, 1, 1) - src%data(:, :, 1, 1))) < 1.0e-5_sp, &
           'VTK scalar values preserved')
      call scene_destroy(dst)
    end if
    call scene_destroy(src)
    ! Reject BINARY VTK cleanly.
    open(newunit=u, file=VTK_FILE, status='replace', action='write', iostat=ios)
    write(u, '(a)') '# vtk DataFile Version 3.0'
    write(u, '(a)') 'binary test'
    write(u, '(a)') 'BINARY'
    write(u, '(a)') 'DATASET STRUCTURED_POINTS'
    write(u, '(a)') 'DIMENSIONS 4 4 1'
    write(u, '(a)') 'POINT_DATA 16'
    write(u, '(a)') 'SCALARS p float 1'
    write(u, '(a)') 'LOOKUP_TABLE default'
    close(u)
    call vtk_read_to_scene_pack(VTK_FILE, dst, prov, st)
    call expect(.not. status_is_ok(st), 'vtk_read_to_scene_pack rejects BINARY VTK cleanly')
    open(newunit=u, file=VTK_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
  end subroutine test_vtk_roundtrip

  subroutine test_raw_binary_streams()
    character(len=*), parameter :: RAW_F32 = 'build_test_raw_f32.bin'
    character(len=*), parameter :: RAW_U8  = 'build_test_raw_u8.bin'
    type(scene_pack_t) :: spk
    type(scene_prov_t) :: prov
    type(status_t) :: st
    integer :: u, ios, i, j, t
    real(real32) :: v32
    character(len=1) :: hdr(8)

    ! Write 8-byte dummy header + 6x4 Fortran-order little-endian f32 stream.
    hdr = achar(65)
    open(newunit=u, file=RAW_F32, access='stream', form='unformatted', action='write', status='replace', iostat=ios)
    write(u) hdr
    do j = 1, 4
      do i = 1, 6
        v32 = real(i + 10 * j, real32)
        write(u) v32
      end do
    end do
    close(u)
    call raw_read_to_scene_pack(RAW_F32, 6, 4, 1, 'f32', .true., .false., 8_i64, spk, prov, st)
    call expect(status_is_ok(st), 'raw_read_to_scene_pack reads f32 with skip_bytes=8')
    if (status_is_ok(st)) then
      call expect(abs(spk%data(3, 2, 1, 1) - 23.0_sp) < 1.0e-5_sp, 'raw f32 value matches at (3,2)')
      call scene_destroy(spk)
    end if

    ! Write 2 frames of 4x4 u8 C-order stream.
    open(newunit=u, file=RAW_U8, access='stream', form='unformatted', action='write', status='replace', iostat=ios)
    do t = 1, 2
      do j = 1, 4
        do i = 1, 4
          write(u) achar(t * 50 + j * 10 + i)
        end do
      end do
    end do
    close(u)
    call raw_read_to_scene_pack(RAW_U8, 4, 4, 2, 'u8', .false., .false., 0_i64, spk, prov, st)
    call expect(status_is_ok(st) .and. spk%nt == 2, 'raw_read_to_scene_pack reads 2-frame u8 stream')
    if (status_is_ok(st)) then
      ! C-order j=1 (north) maps to y=ny=4.
      call expect(abs(spk%data(2, 4, 1, 2) - 112.0_sp) < 1.0e-5_sp, 'raw u8 C-order top-row mapping exact')
      call scene_destroy(spk)
    end if

    open(newunit=u, file=RAW_F32, status='old', iostat=ios); if (ios == 0) close(u, status='delete')
    open(newunit=u, file=RAW_U8, status='old', iostat=ios); if (ios == 0) close(u, status='delete')

    ! Wave 47: Standard Fortran unformatted sequential binary (4-byte record markers per frame).
    block
      character(len=*), parameter :: FSEQ_F32 = 'build_test_fseq.bin'
      real(real32) :: fr(6, 4)
      integer :: ii, jj, tt
      open(newunit=u, file=FSEQ_F32, form='unformatted', access='sequential', action='write', status='replace', iostat=ios)
      do tt = 1, 3
        do jj = 1, 4
          do ii = 1, 6
            fr(ii, jj) = real(tt * 100 + jj * 10 + ii, real32)
          end do
        end do
        write(u) fr
      end do
      close(u)
      call fseq_read_to_scene_pack(FSEQ_F32, 6, 4, 0, 'f32', .false., spk, prov, st)
      call expect(status_is_ok(st) .and. spk%nx == 6 .and. spk%ny == 4 .and. spk%nt == 3, &
           'fseq_read_to_scene_pack reads 3-frame Fortran sequential unformatted f32 file')
      if (status_is_ok(st)) then
        call expect(abs(spk%data(5, 3, 1, 2) - 235.0_sp) < 1.0e-5_sp, &
             'fseq_read_to_scene_pack recovers exact column-major (i,j,t) values')
        call scene_destroy(spk)
      end if
      ! Wrong shape must be rejected cleanly via record-marker mismatch.
      call fseq_read_to_scene_pack(FSEQ_F32, 5, 4, 0, 'f32', .false., spk, prov, st)
      call expect(.not. status_is_ok(st), 'fseq_read_to_scene_pack rejects mismatched record markers')
      open(newunit=u, file=FSEQ_F32, status='old', iostat=ios); if (ios == 0) close(u, status='delete')
    end block
  end subroutine test_raw_binary_streams

  subroutine test_npy_csv_asc_exports()
    character(len=*), parameter :: F_NPY = 'build_test_exp.npy'
    character(len=*), parameter :: F_CSV = 'build_test_exp.csv'
    character(len=*), parameter :: F_ASC = 'build_test_exp.asc'
    type(scene_pack_t) :: src, r_npy, r_csv
    type(scene_prov_t) :: prov
    type(asc_grid_t) :: ag
    type(status_t) :: st
    integer :: i, j, u, ios

    call scene_init(src, 8, 6, 1, 1, st)
    do j = 1, 6
      do i = 1, 8
        src%data(i, j, 1, 1) = real(i * 2 + j * 3, sp)
      end do
    end do

    call npy_write_scene_pack(F_NPY, src, st)
    call expect(status_is_ok(st), 'npy_write_scene_pack ok')
    call npy_read_to_scene_pack(F_NPY, 'f', '1', r_npy, prov, st)
    call expect(status_is_ok(st) .and. maxval(abs(r_npy%data(:, :, 1, 1) - src%data(:, :, 1, 1))) < 1.0e-5_sp, &
         'npy export -> npy_read round-trip exact')
    if (status_is_ok(st)) call scene_destroy(r_npy)

    call csv_write_scene_pack(F_CSV, src, st)
    call expect(status_is_ok(st), 'csv_write_scene_pack ok')
    call csv_read_to_scene_pack(F_CSV, 'f', '1', r_csv, prov, st)
    call expect(status_is_ok(st) .and. maxval(abs(r_csv%data(:, :, 1, 1) - src%data(:, :, 1, 1))) < 1.0e-4_sp, &
         'csv export -> csv_read round-trip exact')
    if (status_is_ok(st)) call scene_destroy(r_csv)

    call asc_write_scene_pack(F_ASC, src, st)
    call expect(status_is_ok(st), 'asc_write_scene_pack ok')
    call asc_read_grid(F_ASC, ag, st)
    call expect(status_is_ok(st) .and. ag%ncols == 8 .and. ag%nrows == 6, 'asc export -> asc_read round-trip ok')
    if (status_is_ok(st)) call asc_destroy(ag)

    call scene_destroy(src)
    open(newunit=u, file=F_NPY, status='old', iostat=ios); if (ios == 0) close(u, status='delete')
    open(newunit=u, file=F_CSV, status='old', iostat=ios); if (ios == 0) close(u, status='delete')
    open(newunit=u, file=F_ASC, status='old', iostat=ios); if (ios == 0) close(u, status='delete')
  end subroutine test_npy_csv_asc_exports

  subroutine test_vtk_3d_volume_roundtrip()
    character(len=*), parameter :: F_V3D = 'build_test_vol3d.vtk'
    real(sp) :: vis(8, 6, 5)
    real(dp) :: ux(8, 6, 5), uy(8, 6, 5), uz(8, 6, 5)
    type(scene_pack_t) :: spk_all, spk_one
    type(scene_prov_t) :: prov
    type(status_t) :: st
    integer :: i, j, k, u, ios

    do k = 1, 5
      do j = 1, 6
        do i = 1, 8
          vis(i, j, k) = real(k * 100 + j * 10 + i, sp) * 0.001_sp
          ux(i, j, k)  = real(i - 4, dp) * 0.25_dp
          uy(i, j, k)  = real(j - 3, dp) * 0.50_dp
          uz(i, j, k)  = real(k - 2, dp) * 0.75_dp
        end do
      end do
    end do

    call vtk_write_volume_3d(F_V3D, vis, ux, uy, uz, 8, 6, 5, st)
    call expect(status_is_ok(st), 'vtk_write_volume_3d writes 8x6x5 VTK volume ok')

    call vtk_read_to_scene_pack(F_V3D, spk_all, prov, st)
    call expect(status_is_ok(st) .and. spk_all%nx == 8 .and. spk_all%ny == 6 .and. &
                spk_all%nt == 5 .and. spk_all%nfields == 4, &
         'vtk_read_to_scene_pack loads full 3D volume (nt=5 Z-slices, 4 fields: vis + velocity_x/y/z)')
    if (status_is_ok(st)) then
      call expect(trim(spk_all%field_names(1)) == 'vis' .and. &
                  trim(spk_all%field_names(2)) == 'velocity_x' .and. &
                  trim(spk_all%field_names(4)) == 'velocity_z', &
           '3D VTK reader exposes vis and velocity_x/y/z field names')
      call expect(abs(spk_all%data(5, 4, 1, 3) - vis(5, 4, 3)) < 1.0e-5_sp .and. &
                  abs(spk_all%data(7, 2, 2, 4) - real(ux(7, 2, 4), sp)) < 1.0e-4_sp .and. &
                  abs(spk_all%data(3, 5, 4, 5) - real(uz(3, 5, 5), sp)) < 1.0e-4_sp .and. &
                  trim(prov%valid_utc(5)) == 'VTK-ZSLICE-0005', &
           '3D VTK multi-slice scalar and vector values match exact source across Z-slices')
      call scene_destroy(spk_all)
    end if

    call vtk_read_to_scene_pack(F_V3D, spk_one, prov, st, level_idx=3)
    call expect(status_is_ok(st) .and. spk_one%nt == 1 .and. spk_one%nfields == 4 .and. &
                abs(spk_one%data(6, 3, 1, 1) - vis(6, 3, 3)) < 1.0e-5_sp, &
         'vtk_read_to_scene_pack level_idx=3 extracts exact single Z-slice')
    if (status_is_ok(st)) call scene_destroy(spk_one)

    open(newunit=u, file=F_V3D, status='old', iostat=ios); if (ios == 0) close(u, status='delete')

    ! Wave 54 safety regressions: non-STRUCTURED_POINTS, huge gz cap, multi-comp SCALARS rejected.
    block
      character(len=*), parameter :: F_BAD = 'build_test_vtk_bad_w54.vtk'
      open(newunit=u, file=F_BAD, status='replace', action='write')
      write(u, '(a)') '# vtk DataFile Version 3.0'
      write(u, '(a)') 'Bad Dataset'
      write(u, '(a)') 'ASCII'
      write(u, '(a)') 'DATASET RECTILINEAR_GRID'
      write(u, '(a)') 'DIMENSIONS 2 2 1'
      write(u, '(a)') 'POINT_DATA 4'
      write(u, '(a)') 'SCALARS s float 1'
      write(u, '(a)') 'LOOKUP_TABLE default'
      write(u, '(a)') '1 2 3 4'
      close(u)
      call vtk_read_to_scene_pack(F_BAD, spk_one, prov, st)
      call expect(.not. status_is_ok(st), 'vtk_read rejects non-STRUCTURED_POINTS dataset')

      open(newunit=u, file=F_BAD, status='replace', action='write')
      write(u, '(a)') '# vtk DataFile Version 3.0'
      write(u, '(a)') 'Huge Z'
      write(u, '(a)') 'ASCII'
      write(u, '(a)') 'DATASET STRUCTURED_POINTS'
      write(u, '(a)') 'DIMENSIONS 4 4 100000000'
      write(u, '(a)') 'POINT_DATA 16'
      write(u, '(a)') 'SCALARS s float 1'
      write(u, '(a)') 'LOOKUP_TABLE default'
      write(u, '(a)') '1 2 3 4'
      close(u)
      call vtk_read_to_scene_pack(F_BAD, spk_one, prov, st)
      call expect(.not. status_is_ok(st), 'vtk_read rejects out-of-bounds gz > SCENE_MAX_DIM')

      open(newunit=u, file=F_BAD, status='replace', action='write')
      write(u, '(a)') '# vtk DataFile Version 3.0'
      write(u, '(a)') 'MultiComp'
      write(u, '(a)') 'ASCII'
      write(u, '(a)') 'DATASET STRUCTURED_POINTS'
      write(u, '(a)') 'DIMENSIONS 2 2 1'
      write(u, '(a)') 'POINT_DATA 4'
      write(u, '(a)') 'SCALARS rgb float 3'
      write(u, '(a)') 'LOOKUP_TABLE default'
      write(u, '(a)') '1 2 3 4 5 6 7 8 9 10 11 12'
      close(u)
      call vtk_read_to_scene_pack(F_BAD, spk_one, prov, st)
      call expect(.not. status_is_ok(st), 'vtk_read rejects multi-component SCALARS (numComp > 1)')
      open(newunit=u, file=F_BAD, status='old', iostat=ios); if (ios == 0) close(u, status='delete')
    end block
  end subroutine test_vtk_3d_volume_roundtrip

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_netcdf
