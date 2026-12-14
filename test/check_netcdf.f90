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
       vtk_read_to_scene_pack, vtk_write_scene_pack, raw_read_to_scene_pack, &
       npy_write_scene_pack, csv_write_scene_pack, asc_write_scene_pack
  implicit none

  integer :: failures

  failures = 0
  call test_netcdf3_cdf1_roundtrip()
  call test_netcdf3_regressions()
  call test_vtk_roundtrip()
  call test_raw_binary_streams()
  call test_npy_csv_asc_exports()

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
      call expect(max_err == 0.0_sp, 'NC3 float32 big-endian payload round-trips bit-exact')
      call scene_destroy(dst)
    end if

    call nc3_read_to_scene_pack(NC_FILE, dst2, prov, st, var_name='vorticity')
    call expect(status_is_ok(st), 'nc3_read_to_scene_pack selects second variable by name')
    if (status_is_ok(st)) then
      call expect(trim(dst2%field_names(1)) == 'vorticity' .and. trim(dst2%field_units(1)) == '1/s', &
           'second NC3 variable metadata matches')
      max_err = maxval(abs(dst2%data(:, :, 1, :) - src%data(:, :, 2, :)))
      call expect(max_err == 0.0_sp, 'second NC3 variable payload matches bit-exact')
      call scene_destroy(dst2)
    end if

    call scene_destroy(src)
    open(newunit=u, file=NC_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
  end subroutine test_netcdf3_cdf1_roundtrip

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

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_netcdf
