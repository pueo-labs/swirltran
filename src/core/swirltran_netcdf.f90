!> Wave 31 pure-Fortran 2018 scientific binary/text format interoperability.
!>
!> Zero libnetcdf, zero zlib, zero Python, zero C interop, terminal-free src/core/:
!>   - NetCDF-3 Classic (CDF-1), 64-bit Offset (CDF-2), and 64-bit Data (CDF-5)
!>     reader and CDF-1 writer via big-endian XDR Fortran stream I/O.
!>   - Legacy VTK Structured Points (.vtk) reader and writer (ParaView/VisIt).
!>   - Raw binary stream reader (f32/f64/i32/u8, C/Fortran order, little/big endian).
!>   - Bidirectional NumPy .npy (v1.0) and gridded .csv exporters from scene_pack_t.
module swirltran_netcdf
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

  public :: nc3_read_to_scene_pack, nc3_write_scene_pack, nc3_write_info, nc3_write_info_json
  public :: vtk_read_to_scene_pack, vtk_write_scene_pack, vtk_write_volume_3d
  public :: raw_read_to_scene_pack, fseq_read_to_scene_pack
  public :: npy_write_scene_pack, csv_write_scene_pack, asc_write_scene_pack

  real(sp), parameter :: NC_NODATA = -9999.0_sp
  integer(i64), parameter :: NC_MAX_ELEMS = 64000000_i64
  integer(i64), parameter :: NC_MAX_ATTR_BYTES = 67108864_i64

  integer, parameter :: NC_BYTE   = 1
  integer, parameter :: NC_CHAR   = 2
  integer, parameter :: NC_SHORT  = 3
  integer, parameter :: NC_INT    = 4
  integer, parameter :: NC_FLOAT  = 5
  integer, parameter :: NC_DOUBLE = 6
  integer, parameter :: NC_UBYTE  = 7
  integer, parameter :: NC_USHORT = 8
  integer, parameter :: NC_UINT   = 9
  integer, parameter :: NC_INT64  = 10
  integer, parameter :: NC_UINT64 = 11

  integer, parameter :: NC_DIMENSION = 10
  integer, parameter :: NC_VARIABLE  = 11
  integer, parameter :: NC_ATTRIBUTE = 12
  integer, parameter :: MAX_NC_DIMS  = 128
  integer, parameter :: MAX_NC_VARS  = 128

contains

  !> Read 4-byte big-endian unsigned/signed integer from stream unit.
  subroutine read_be32(u, val, ios)
    integer, intent(in) :: u
    integer(i64), intent(out) :: val
    integer, intent(out) :: ios
    character(len=1) :: b(4)
    read(u, iostat=ios) b
    if (ios /= 0) then; val = 0_i64; return; end if
    val = ior(ior(shiftl(int(iachar(b(1)), i64), 24), shiftl(int(iachar(b(2)), i64), 16)), &
              ior(shiftl(int(iachar(b(3)), i64), 8), int(iachar(b(4)), i64)))
  end subroutine read_be32

  !> Read 8-byte big-endian integer from stream unit.
  subroutine read_be64(u, val, ios)
    integer, intent(in) :: u
    integer(i64), intent(out) :: val
    integer, intent(out) :: ios
    integer(i64) :: hi, lo
    call read_be32(u, hi, ios)
    if (ios /= 0) then; val = 0_i64; return; end if
    call read_be32(u, lo, ios)
    if (ios /= 0) then; val = 0_i64; return; end if
    val = ior(shiftl(hi, 32), lo)
  end subroutine read_be64

  subroutine read_nc_len(u, cdf_ver, val, ios)
    integer, intent(in) :: u, cdf_ver
    integer(i64), intent(out) :: val
    integer, intent(out) :: ios
    if (cdf_ver == 5) then
      call read_be64(u, val, ios)
    else
      call read_be32(u, val, ios)
    end if
  end subroutine read_nc_len

  subroutine write_be32(u, val, ios)
    integer, intent(in) :: u
    integer(i64), intent(in) :: val
    integer, intent(out) :: ios
    character(len=1) :: b(4)
    b(1) = achar(int(iand(shiftr(val, 24), 255_i64)))
    b(2) = achar(int(iand(shiftr(val, 16), 255_i64)))
    b(3) = achar(int(iand(shiftr(val, 8), 255_i64)))
    b(4) = achar(int(iand(val, 255_i64)))
    write(u, iostat=ios) b
  end subroutine write_be32

  subroutine write_nc_string(u, s, ios)
    integer, intent(in) :: u
    character(len=*), intent(in) :: s
    integer, intent(out) :: ios
    integer :: n, pad, k
    n = len_trim(s)
    call write_be32(u, int(n, i64), ios)
    if (ios /= 0) return
    if (n > 0) write(u, iostat=ios) s(1:n)
    pad = mod(4 - mod(n, 4), 4)
    do k = 1, pad
      if (ios == 0) write(u, iostat=ios) achar(0)
    end do
  end subroutine write_nc_string

  subroutine read_nc_string(u, cdf_ver, s, ios)
    integer, intent(in) :: u, cdf_ver
    character(len=*), intent(out) :: s
    integer, intent(out) :: ios
    integer(i64) :: n64, k
    integer :: n, pad
    character(len=1) :: ch

    s = ''
    call read_nc_len(u, cdf_ver, n64, ios)
    if (ios /= 0 .or. n64 < 0_i64 .or. n64 > 65536_i64) then
      ios = 1; return
    end if
    n = int(n64)
    do k = 1, n
      read(u, iostat=ios) ch
      if (ios /= 0) return
      if (k <= len(s)) s(k:k) = ch
    end do
    pad = mod(4 - mod(n, 4), 4)
    do k = 1, pad
      read(u, iostat=ios) ch
      if (ios /= 0) return
    end do
  end subroutine read_nc_string

  pure integer function nc_type_bytes(nct) result(nb)
    integer, intent(in) :: nct
    select case (nct)
    case (NC_BYTE, NC_CHAR, NC_UBYTE);   nb = 1
    case (NC_SHORT, NC_USHORT);          nb = 2
    case (NC_INT, NC_FLOAT, NC_UINT);    nb = 4
    case (NC_DOUBLE, NC_INT64, NC_UINT64); nb = 8
    case default;                         nb = 0
    end select
  end function nc_type_bytes

  subroutine skip_bytes(u, nbytes, ios)
    integer, intent(in) :: u
    integer(i64), intent(in) :: nbytes
    integer, intent(out) :: ios
    integer(i64) :: k
    character(len=1) :: ch
    ios = 0
    do k = 1_i64, nbytes
      read(u, iostat=ios) ch
      if (ios /= 0) return
    end do
  end subroutine skip_bytes

  !> Decode big-endian 4-byte IEEE float safely (detecting NaN/Inf via exponent bits).
  pure subroutine decode_be_f32(b, val, is_valid)
    character(len=1), intent(in) :: b(4)
    real(sp), intent(out) :: val
    logical, intent(out) :: is_valid
    integer(int32) :: bits
    integer(i64) :: u32
    integer :: exp_bits

    u32 = ior(ior(shiftl(int(iachar(b(1)), i64), 24), shiftl(int(iachar(b(2)), i64), 16)), &
              ior(shiftl(int(iachar(b(3)), i64), 8), int(iachar(b(4)), i64)))
    exp_bits = int(iand(shiftr(u32, 23), 255_i64))
    if (exp_bits == 255) then
      val = NC_NODATA; is_valid = .false.; return
    end if
    if (u32 >= 2147483648_i64) then
      bits = int(u32 - 4294967296_i64, kind=int32)
    else
      bits = int(u32, kind=int32)
    end if
    val = transfer(bits, 0.0_real32)
    is_valid = ieee_is_finite(val)
    if (.not. is_valid) val = NC_NODATA
  end subroutine decode_be_f32

  !> Decode big-endian 8-byte IEEE double safely into real(sp).
  pure subroutine decode_be_f64(b, val, is_valid)
    character(len=1), intent(in) :: b(8)
    real(sp), intent(out) :: val
    logical, intent(out) :: is_valid
    integer(int64) :: bits
    real(dp) :: dval
    integer :: exp_bits, k

    bits = 0_int64
    do k = 1, 8
      bits = ior(shiftl(bits, 8), int(iachar(b(k)), kind=int64))
    end do
    exp_bits = int(iand(shiftr(bits, 52), 2047_int64))
    if (exp_bits == 2047) then
      val = NC_NODATA; is_valid = .false.; return
    end if
    dval = transfer(bits, 0.0_real64)
    if (.not. ieee_is_finite(dval)) then
      val = NC_NODATA; is_valid = .false.; return
    end if
    if (abs(dval) > real(huge(1.0_sp), dp)) then
      val = NC_NODATA; is_valid = .false.; return
    end if
    val = real(dval, sp)
    is_valid = ieee_is_finite(val)
    if (.not. is_valid) val = NC_NODATA
  end subroutine decode_be_f64

  !> Encode native real(sp) as big-endian 4-byte IEEE float.
  pure subroutine encode_be_f32(val, b)
    real(sp), intent(in) :: val
    character(len=1), intent(out) :: b(4)
    integer(int32) :: bits
    integer(i64) :: u32
    bits = transfer(val, 0_int32)
    u32 = iand(int(bits, i64), 4294967295_i64)
    b(1) = achar(int(iand(shiftr(u32, 24), 255_i64)))
    b(2) = achar(int(iand(shiftr(u32, 16), 255_i64)))
    b(3) = achar(int(iand(shiftr(u32, 8), 255_i64)))
    b(4) = achar(int(iand(u32, 255_i64)))
  end subroutine encode_be_f32

  !> Encode native real(sp) as little-endian 4-byte IEEE float (portable across host endianness).
  pure subroutine encode_le_f32(val, b)
    real(sp), intent(in) :: val
    character(len=1), intent(out) :: b(4)
    character(len=1) :: be(4)
    call encode_be_f32(val, be)
    b = [be(4), be(3), be(2), be(1)]
  end subroutine encode_le_f32

  !> Decode a single big-endian NetCDF-3 numeric scalar into real(dp) at current stream position.
  subroutine read_nc_scalar_dp(u, ntype, val_dp, ok, ios, pos_opt)
    integer, intent(in) :: u, ntype
    real(dp), intent(out) :: val_dp
    logical, intent(out) :: ok
    integer, intent(out) :: ios
    integer(i64), intent(in), optional :: pos_opt
    character(len=1) :: b1, b2(2), b4(4), b8(8)
    real(sp) :: f32
    integer :: i8, i16
    integer(i64) :: iv
    integer(int64) :: i64v

    val_dp = 0.0_dp; ok = .false.; ios = 0
    select case (ntype)
    case (NC_FLOAT)
      if (present(pos_opt)) then; read(u, pos=pos_opt, iostat=ios) b4; else; read(u, iostat=ios) b4; end if
      if (ios /= 0) return
      call decode_be_f32(b4, f32, ok)
      if (ok) val_dp = real(f32, dp)
    case (NC_DOUBLE)
      if (present(pos_opt)) then; read(u, pos=pos_opt, iostat=ios) b8; else; read(u, iostat=ios) b8; end if
      if (ios /= 0) return
      block
        integer(int64) :: bits
        real(real64) :: dv
        integer :: k, exp_bits
        bits = 0_int64
        do k = 1, 8
          bits = ior(shiftl(bits, 8), int(iachar(b8(k)), int64))
        end do
        exp_bits = int(iand(shiftr(bits, 52), 2047_int64))
        if (exp_bits == 2047) return
        dv = transfer(bits, 0.0_real64)
        if (ieee_is_finite(dv)) then
          val_dp = real(dv, dp); ok = .true.
        end if
      end block
    case (NC_INT)
      if (present(pos_opt)) then; read(u, pos=pos_opt, iostat=ios) b4; else; read(u, iostat=ios) b4; end if
      if (ios /= 0) return
      iv = ior(ior(shiftl(int(iachar(b4(1)), i64), 24), shiftl(int(iachar(b4(2)), i64), 16)), &
               ior(shiftl(int(iachar(b4(3)), i64), 8), int(iachar(b4(4)), i64)))
      if (iv >= 2147483648_i64) iv = iv - 4294967296_i64
      val_dp = real(iv, dp); ok = .true.
    case (NC_UINT)
      if (present(pos_opt)) then; read(u, pos=pos_opt, iostat=ios) b4; else; read(u, iostat=ios) b4; end if
      if (ios /= 0) return
      iv = ior(ior(shiftl(int(iachar(b4(1)), i64), 24), shiftl(int(iachar(b4(2)), i64), 16)), &
               ior(shiftl(int(iachar(b4(3)), i64), 8), int(iachar(b4(4)), i64)))
      val_dp = real(iv, dp); ok = .true.
    case (NC_SHORT)
      if (present(pos_opt)) then; read(u, pos=pos_opt, iostat=ios) b2; else; read(u, iostat=ios) b2; end if
      if (ios /= 0) return
      i16 = iachar(b2(1)) * 256 + iachar(b2(2))
      if (i16 >= 32768) i16 = i16 - 65536
      val_dp = real(i16, dp); ok = .true.
    case (NC_USHORT)
      if (present(pos_opt)) then; read(u, pos=pos_opt, iostat=ios) b2; else; read(u, iostat=ios) b2; end if
      if (ios /= 0) return
      i16 = iachar(b2(1)) * 256 + iachar(b2(2))
      val_dp = real(i16, dp); ok = .true.
    case (NC_BYTE)
      if (present(pos_opt)) then; read(u, pos=pos_opt, iostat=ios) b1; else; read(u, iostat=ios) b1; end if
      if (ios /= 0) return
      i8 = iachar(b1)
      if (i8 >= 128) i8 = i8 - 256
      val_dp = real(i8, dp); ok = .true.
    case (NC_UBYTE)
      if (present(pos_opt)) then; read(u, pos=pos_opt, iostat=ios) b1; else; read(u, iostat=ios) b1; end if
      if (ios /= 0) return
      val_dp = real(iachar(b1), dp); ok = .true.
    case (NC_INT64)
      if (present(pos_opt)) then; read(u, pos=pos_opt, iostat=ios) b8; else; read(u, iostat=ios) b8; end if
      if (ios /= 0) return
      i64v = 0_int64
      block
        integer :: k
        do k = 1, 8
          i64v = ior(shiftl(i64v, 8), int(iachar(b8(k)), int64))
        end do
      end block
      val_dp = real(i64v, dp); ok = .true.
    case (NC_UINT64)
      if (present(pos_opt)) then; read(u, pos=pos_opt, iostat=ios) b8; else; read(u, iostat=ios) b8; end if
      if (ios /= 0) return
      block
        integer(i64) :: hi32, lo32
        hi32 = ior(ior(shiftl(int(iachar(b8(1)), i64), 24), shiftl(int(iachar(b8(2)), i64), 16)), &
                   ior(shiftl(int(iachar(b8(3)), i64), 8), int(iachar(b8(4)), i64)))
        lo32 = ior(ior(shiftl(int(iachar(b8(5)), i64), 24), shiftl(int(iachar(b8(6)), i64), 16)), &
                   ior(shiftl(int(iachar(b8(7)), i64), 8), int(iachar(b8(8)), i64)))
        val_dp = real(hi32, dp) * 4294967296.0_dp + real(lo32, dp)
        ok = .true.
      end block
    case default
      ios = 1
    end select
  end subroutine read_nc_scalar_dp

  pure function nc_type_name(ntype) result(nm)
    integer, intent(in) :: ntype
    character(len=8) :: nm
    select case (ntype)
    case (NC_BYTE);   nm = 'int8'
    case (NC_CHAR);   nm = 'char'
    case (NC_SHORT);  nm = 'int16'
    case (NC_INT);    nm = 'int32'
    case (NC_FLOAT);  nm = 'float32'
    case (NC_DOUBLE); nm = 'float64'
    case (NC_UBYTE);  nm = 'uint8'
    case (NC_USHORT); nm = 'uint16'
    case (NC_UINT);   nm = 'uint32'
    case (NC_INT64);  nm = 'int64'
    case (NC_UINT64); nm = 'uint64'
    case default;     nm = 'unknown'
    end select
  end function nc_type_name

  !> Read a NetCDF attribute list capturing CF-1.8 _FillValue/missing_value (any numeric type),
  !> scale_factor, add_offset, units, and long_name.
  subroutine read_nc_att_list(u, cdf_ver, has_fill, fill_val_dp, has_scale, scale_fac, &
       has_offset, add_off, units_out, ios)
    integer, intent(in) :: u, cdf_ver
    logical, intent(out) :: has_fill, has_scale, has_offset
    real(dp), intent(out) :: fill_val_dp, scale_fac, add_off
    character(len=*), intent(out) :: units_out
    integer, intent(out) :: ios
    integer(i64) :: tag, natt, ntype, nelems, elem_b, nbytes, pad, k, j
    character(len=64) :: aname
    character(len=1) :: ch
    real(dp) :: sval
    logical :: ok_f

    has_fill = .false.; fill_val_dp = real(NC_NODATA, dp)
    has_scale = .false.; scale_fac = 1.0_dp
    has_offset = .false.; add_off = 0.0_dp
    units_out = ''
    call read_be32(u, tag, ios)
    if (ios /= 0) return
    call read_nc_len(u, cdf_ver, natt, ios)
    if (ios /= 0) return
    if (tag == 0_i64 .and. natt == 0_i64) return
    if (tag /= int(NC_ATTRIBUTE, i64) .or. natt < 0_i64 .or. natt > 4096_i64) then
      ios = 1; return
    end if
    do k = 1_i64, natt
      call read_nc_string(u, cdf_ver, aname, ios)
      if (ios /= 0) return
      call read_be32(u, ntype, ios)
      if (ios /= 0) return
      call read_nc_len(u, cdf_ver, nelems, ios)
      if (ios /= 0 .or. nelems < 0_i64) then; ios = 1; return; end if
      elem_b = int(nc_type_bytes(int(ntype)), i64)
      if (elem_b <= 0_i64 .or. nelems > NC_MAX_ATTR_BYTES / elem_b) then
        ios = 1; return
      end if
      nbytes = nelems * elem_b
      pad = mod(4_i64 - mod(nbytes, 4_i64), 4_i64)
      if ((trim(aname) == '_FillValue' .or. trim(aname) == 'missing_value') .and. &
          nelems == 1_i64 .and. int(ntype) /= NC_CHAR) then
        call read_nc_scalar_dp(u, int(ntype), sval, ok_f, ios)
        if (ios /= 0) return
        if (ok_f) then; fill_val_dp = sval; has_fill = .true.; end if
        call skip_bytes(u, pad, ios)
        if (ios /= 0) return
        cycle
      else if (trim(aname) == 'scale_factor' .and. nelems == 1_i64 .and. int(ntype) /= NC_CHAR) then
        call read_nc_scalar_dp(u, int(ntype), sval, ok_f, ios)
        if (ios /= 0) return
        if (ok_f) then; scale_fac = sval; has_scale = .true.; end if
        call skip_bytes(u, pad, ios)
        if (ios /= 0) return
        cycle
      else if (trim(aname) == 'add_offset' .and. nelems == 1_i64 .and. int(ntype) /= NC_CHAR) then
        call read_nc_scalar_dp(u, int(ntype), sval, ok_f, ios)
        if (ios /= 0) return
        if (ok_f) then; add_off = sval; has_offset = .true.; end if
        call skip_bytes(u, pad, ios)
        if (ios /= 0) return
        cycle
      else if (trim(aname) == 'units' .and. int(ntype) == NC_CHAR .and. nelems > 0_i64 .and. nelems <= 64_i64) then
        units_out = ''
        do j = 1_i64, nelems
          read(u, iostat=ios) ch
          if (ios /= 0) return
          if (int(j) <= len(units_out) .and. iachar(ch) >= 32 .and. iachar(ch) <= 126) then
            units_out(int(j):int(j)) = ch
          end if
        end do
        call skip_bytes(u, pad, ios)
        if (ios /= 0) return
        cycle
      end if
      call skip_bytes(u, nbytes + pad, ios)
      if (ios /= 0) return
    end do
  end subroutine read_nc_att_list

  !> Read a 2D (y, x), 3D (t, y, x), or 4D (t, level, y, x) CF-1.8 variable from a
  !> NetCDF-3 (CDF-1/2/5) file into scene_pack_t with scale_factor/add_offset unpacking,
  !> typed _FillValue masking, and automatic 1D lat coordinate orientation detection.
  subroutine nc3_read_to_scene_pack(path, spk, prov, st, var_name, level_idx, load_all_levels)
    character(len=*), intent(in) :: path
    type(scene_pack_t), intent(out) :: spk
    type(scene_prov_t), intent(out) :: prov
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: var_name
    integer, intent(in), optional :: level_idx
    logical, intent(in), optional :: load_all_levels
    integer :: u, ios, cios, cdf_ver, ndims, nvars, k, d, sel_v, nx, ny, nt, nlev, req_lev, nt_raw
    integer :: v_ndims(MAX_NC_VARS), v_dims(8, MAX_NC_VARS), v_type(MAX_NC_VARS)
    integer :: t_idx, j, i, j_dest, y_dim_id, x_dim_id, lat_v, lon_v, n_sel, f_idx, vid
    integer :: sel_vars(SCENE_MAX_FIELDS)
    integer(i64) :: numrecs, tag, cnt, dlen, dim_len(MAX_NC_DIMS), n_rec_steps, max_off
    integer(i64) :: v_vsize(MAX_NC_VARS), v_begin(MAX_NC_VARS), rec_stride, elem_pos, iv, plane_b
    logical :: v_is_rec(MAX_NC_VARS), v_has_fill(MAX_NC_VARS), v_has_scale(MAX_NC_VARS), v_has_off(MAX_NC_VARS)
    logical :: dummy_hf, dummy_hs, dummy_ho, ok_v, need_seek, flip_y, ok_l1, ok_l2, explicit_var, same_grid
    logical :: stack_levels
    real(dp) :: v_fill(MAX_NC_VARS), v_scale(MAX_NC_VARS), v_off(MAX_NC_VARS)
    real(dp) :: dummy_fv, dummy_sc, dummy_of, raw_dp, unpacked_dp
    real(dp) :: lat_first, lat_last, lon_first, lon_last, lat_lo, lat_hi, lon_lo, lon_hi
    real(sp) :: fval
    character(len=64) :: dim_names(MAX_NC_DIMS), v_names(MAX_NC_VARS), v_units(MAX_NC_VARS), dummy_u
    character(len=4) :: magic
    character(len=64) :: sha_hex

    st = status_ok()
    call scene_prov_init_default(prov)
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'nc3_read: invalid or unsafe file path'); return
    end if
    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         action='read', status='old', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'nc3_read: cannot open ' // trim(path)); return
    end if

    read(u, iostat=ios) magic
    if (ios /= 0 .or. magic(1:3) /= 'CDF') then
      close(u, iostat=cios)
      st = status_fail(STAT_INVALID_ARG, 'nc3_read: file is not NetCDF-3 classic/64-bit (CDF1/2/5)')
      return
    end if
    cdf_ver = iachar(magic(4:4))
    if (cdf_ver /= 1 .and. cdf_ver /= 2 .and. cdf_ver /= 5) then
      close(u, iostat=cios)
      st = status_fail(STAT_INVALID_ARG, 'nc3_read: unsupported NetCDF CDF version')
      return
    end if

    call read_nc_len(u, cdf_ver, numrecs, ios)
    if (ios /= 0 .or. numrecs < 0_i64) then
      close(u, iostat=cios); st = status_fail(STAT_IO_ERROR, 'nc3_read: truncated header'); return
    end if

    ! Dimensions (allow arbitrary unused dimension sizes; validate selected variable bounds later).
    ndims = 0
    call read_be32(u, tag, ios)
    if (ios == 0) call read_nc_len(u, cdf_ver, cnt, ios)
    if (ios /= 0) then; close(u, iostat=cios); st = status_fail(STAT_IO_ERROR, 'nc3_read: bad dim header'); return; end if
    if (tag == int(NC_DIMENSION, i64)) then
      if (cnt < 0_i64 .or. cnt > int(MAX_NC_DIMS, i64)) then
        close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: invalid dimension count'); return
      end if
      ndims = int(cnt)
      do k = 1, ndims
        call read_nc_string(u, cdf_ver, dim_names(k), ios)
        if (ios == 0) call read_nc_len(u, cdf_ver, dlen, ios)
        if (ios /= 0 .or. dlen < 0_i64) then
          close(u, iostat=cios); st = status_fail(STAT_IO_ERROR, 'nc3_read: bad dim entry'); return
        end if
        dim_len(k) = dlen
      end do
    end if

    ! Global attributes.
    call read_nc_att_list(u, cdf_ver, dummy_hf, dummy_fv, dummy_hs, dummy_sc, dummy_ho, dummy_of, dummy_u, ios)
    if (ios /= 0) then; close(u, iostat=cios); st = status_fail(STAT_IO_ERROR, 'nc3_read: bad global attributes'); return; end if

    ! Variables.
    nvars = 0
    call read_be32(u, tag, ios)
    if (ios == 0) call read_nc_len(u, cdf_ver, cnt, ios)
    if (ios /= 0) then; close(u, iostat=cios); st = status_fail(STAT_IO_ERROR, 'nc3_read: bad var header'); return; end if
    rec_stride = 0_i64
    if (tag == int(NC_VARIABLE, i64)) then
      if (cnt < 0_i64 .or. cnt > int(MAX_NC_VARS, i64)) then
        close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: invalid variable count'); return
      end if
      nvars = int(cnt)
      do k = 1, nvars
        call read_nc_string(u, cdf_ver, v_names(k), ios)
        if (ios == 0) call read_nc_len(u, cdf_ver, dlen, ios)
        if (ios /= 0 .or. dlen < 0_i64 .or. dlen > 8_i64) then
          close(u, iostat=cios); st = status_fail(STAT_IO_ERROR, 'nc3_read: bad variable rank'); return
        end if
        v_ndims(k) = int(dlen)
        v_dims(:, k) = 0
        do d = 1, v_ndims(k)
          call read_be32(u, iv, ios)
          if (ios /= 0 .or. iv < 0_i64 .or. iv >= int(ndims, i64)) then
            close(u, iostat=cios); st = status_fail(STAT_IO_ERROR, 'nc3_read: bad dim id'); return
          end if
          v_dims(d, k) = int(iv) + 1
        end do
        call read_nc_att_list(u, cdf_ver, v_has_fill(k), v_fill(k), v_has_scale(k), v_scale(k), &
             v_has_off(k), v_off(k), v_units(k), ios)
        if (ios /= 0) then; close(u, iostat=cios); st = status_fail(STAT_IO_ERROR, 'nc3_read: bad var attrs'); return; end if
        call read_be32(u, iv, ios); v_type(k) = int(iv)
        if (ios == 0) call read_nc_len(u, cdf_ver, v_vsize(k), ios)
        if (ios == 0) then
          if (cdf_ver == 1) then
            call read_be32(u, v_begin(k), ios)
          else
            call read_be64(u, v_begin(k), ios)
          end if
        end if
        if (ios /= 0 .or. v_vsize(k) < 0_i64 .or. v_begin(k) < 0_i64) then
          close(u, iostat=cios); st = status_fail(STAT_IO_ERROR, 'nc3_read: bad var offset'); return
        end if
        v_is_rec(k) = .false.
        if (v_ndims(k) >= 1) then
          if (v_dims(1, k) >= 1 .and. v_dims(1, k) <= ndims) then
            v_is_rec(k) = (dim_len(v_dims(1, k)) == 0_i64)
          end if
        end if
        if (v_is_rec(k)) then
          if (v_vsize(k) > huge(1_i64) - rec_stride) then
            close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: record stride overflow'); return
          end if
          rec_stride = rec_stride + v_vsize(k)
        end if
      end do
    end if

    ! Select requested variable or first 2D/3D/4D numeric grid variable (plus co-gridded peers).
    explicit_var = .false.
    if (present(var_name)) explicit_var = (len_trim(var_name) > 0)
    sel_v = 0
    do k = 1, nvars
      if (v_ndims(k) < 2 .or. v_ndims(k) > 4) cycle
      if (v_type(k) == NC_CHAR .or. nc_type_bytes(v_type(k)) <= 0 .or. v_type(k) == NC_UINT64) cycle
      if (explicit_var) then
        if (trim(v_names(k)) == trim(var_name)) then; sel_v = k; exit; end if
        cycle
      end if
      sel_v = k
      exit
    end do

    if (sel_v == 0) then
      close(u, iostat=cios)
      st = status_fail(STAT_INVALID_ARG, 'nc3_read: no supported 2D/3D/4D numeric variable found')
      return
    end if

    n_sel = 1
    sel_vars(1) = sel_v
    if (.not. explicit_var) then
      do k = sel_v + 1, nvars
        if (n_sel >= SCENE_MAX_FIELDS) exit
        if (v_ndims(k) /= v_ndims(sel_v)) cycle
        if (v_type(k) == NC_CHAR .or. nc_type_bytes(v_type(k)) <= 0 .or. v_type(k) == NC_UINT64) cycle
        same_grid = .true.
        do d = 1, v_ndims(sel_v)
          if (v_dims(d, k) /= v_dims(d, sel_v)) then; same_grid = .false.; exit; end if
        end do
        if (same_grid) then
          n_sel = n_sel + 1
          sel_vars(n_sel) = k
        end if
      end do
    end if

    nlev = 1; req_lev = 1; stack_levels = .false.; nt_raw = 1
    if (present(level_idx)) req_lev = level_idx
    if (v_ndims(sel_v) == 2) then
      nt = 1
      if (v_is_rec(sel_v)) then
        if (numrecs > int(SCENE_MAX_DIM, i64)) then
          close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: record dim exceeds max'); return
        end if
        ny = int(numrecs)
      else
        if (dim_len(v_dims(1, sel_v)) > int(SCENE_MAX_DIM, i64)) then
          close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: ny exceeds max'); return
        end if
        ny = int(dim_len(v_dims(1, sel_v)))
      end if
      if (dim_len(v_dims(2, sel_v)) > int(SCENE_MAX_DIM, i64)) then
        close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: nx exceeds max'); return
      end if
      nx = int(dim_len(v_dims(2, sel_v)))
      y_dim_id = v_dims(1, sel_v)
      x_dim_id = v_dims(2, sel_v)
    else if (v_ndims(sel_v) == 3) then
      if (v_is_rec(sel_v)) then
        if (numrecs > int(SCENE_MAX_FRAMES, i64)) then
          close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: record count exceeds max frames'); return
        end if
        nt = int(numrecs)
      else
        if (dim_len(v_dims(1, sel_v)) > int(SCENE_MAX_FRAMES, i64)) then
          close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: nt exceeds max frames'); return
        end if
        nt = int(dim_len(v_dims(1, sel_v)))
      end if
      if (dim_len(v_dims(2, sel_v)) > int(SCENE_MAX_DIM, i64) .or. &
          dim_len(v_dims(3, sel_v)) > int(SCENE_MAX_DIM, i64)) then
        close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: 3D grid exceeds max dim'); return
      end if
      ny = int(dim_len(v_dims(2, sel_v)))
      nx = int(dim_len(v_dims(3, sel_v)))
      y_dim_id = v_dims(2, sel_v)
      x_dim_id = v_dims(3, sel_v)
    else
      ! 4D atmospheric/oceanic variable (time, level, lat/y, lon/x): slice requested vertical level.
      if (v_is_rec(sel_v)) then
        if (numrecs > int(SCENE_MAX_FRAMES, i64)) then
          close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: 4D record count exceeds max frames'); return
        end if
        nt = int(numrecs)
      else
        if (dim_len(v_dims(1, sel_v)) > int(SCENE_MAX_FRAMES, i64)) then
          close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: 4D nt exceeds max frames'); return
        end if
        nt = int(dim_len(v_dims(1, sel_v)))
      end if
      if (dim_len(v_dims(2, sel_v)) < 1_i64 .or. dim_len(v_dims(2, sel_v)) > 4096_i64 .or. &
          dim_len(v_dims(3, sel_v)) > int(SCENE_MAX_DIM, i64) .or. &
          dim_len(v_dims(4, sel_v)) > int(SCENE_MAX_DIM, i64)) then
        close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_read: 4D variable shape out of bounds'); return
      end if
      nlev = int(dim_len(v_dims(2, sel_v)))
      ny = int(dim_len(v_dims(3, sel_v)))
      nx = int(dim_len(v_dims(4, sel_v)))
      y_dim_id = v_dims(3, sel_v)
      x_dim_id = v_dims(4, sel_v)
      nt_raw = nt
      if (present(load_all_levels)) then
        stack_levels = load_all_levels .and. (nlev > 1)
      else if (nt_raw == 1 .and. nlev > 1 .and. (.not. present(level_idx))) then
        stack_levels = .true.
      end if
      if (stack_levels) then
        if (nlev > SCENE_MAX_FRAMES) then
          close(u, iostat=cios)
          st = status_fail(STAT_INVALID_ARG, 'nc3_read: 4D level count exceeds max frames')
          return
        end if
        nt = nlev
      else if (req_lev < 1 .or. req_lev > nlev) then
        close(u, iostat=cios)
        st = status_fail(STAT_INVALID_ARG, 'nc3_read: --level out of range for 4D variable')
        return
      end if
    end if
    if (nx < 2 .or. ny < 2 .or. nt < 1 .or. nx > SCENE_MAX_DIM .or. ny > SCENE_MAX_DIM .or. &
        nt > SCENE_MAX_FRAMES .or. int(nx, i64) * int(ny, i64) * int(nt, i64) * int(n_sel, i64) > NC_MAX_ELEMS) then
      close(u, iostat=cios)
      st = status_fail(STAT_INVALID_ARG, 'nc3_read: variable shape exceeds scene pack bounds')
      return
    end if
    if (v_is_rec(sel_v) .and. rec_stride <= 0_i64) then
      close(u, iostat=cios)
      st = status_fail(STAT_INVALID_ARG, 'nc3_read: invalid record stride')
      return
    end if

    ! Guard 64-bit byte-offset arithmetic against overflow before seeking.
    if (stack_levels) then
      n_rec_steps = 0_i64
    else
      n_rec_steps = merge(int(ny - 1, i64), int(nt - 1, i64), v_ndims(sel_v) == 2)
    end if
    do f_idx = 1, n_sel
      vid = sel_vars(f_idx)
      plane_b = int(nx, i64) * int(ny, i64) * int(nc_type_bytes(v_type(vid)), i64)
      if (v_is_rec(vid)) then
        if (n_rec_steps > 0_i64) then
          if (rec_stride > (huge(1_i64) - v_begin(vid) - 1_i64) / n_rec_steps) then
            close(u, iostat=cios)
            st = status_fail(STAT_INVALID_ARG, 'nc3_read: record offset overflow')
            return
          end if
          max_off = v_begin(vid) + n_rec_steps * rec_stride
        else
          max_off = v_begin(vid)
        end if
        if (v_ndims(vid) == 4) then
          if (int(merge(nlev, req_lev, stack_levels) - 1, i64) * plane_b > huge(1_i64) - max_off - 1_i64) then
            close(u, iostat=cios)
            st = status_fail(STAT_INVALID_ARG, 'nc3_read: 4D level offset overflow')
            return
          end if
        end if
      else
        if (int(merge(1, nt, stack_levels), i64) * int(nlev, i64) > &
            (huge(1_i64) - v_begin(vid) - 1_i64) / max(1_i64, plane_b)) then
          close(u, iostat=cios)
          st = status_fail(STAT_INVALID_ARG, 'nc3_read: variable byte offset overflow')
          return
        end if
      end if
    end do

    ! Auto-detect 1D latitude/longitude coordinate orientation and geographic bounding box.
    flip_y = .true.
    lat_v = 0; lon_v = 0
    lat_lo = 0.0_dp; lat_hi = 0.0_dp; lon_lo = 0.0_dp; lon_hi = 0.0_dp
    do k = 1, nvars
      if (v_ndims(k) /= 1 .or. v_is_rec(k)) cycle
      if (lat_v == 0 .and. v_dims(1, k) == y_dim_id) then
        if (trim(v_names(k)) == trim(dim_names(y_dim_id)) .or. &
            trim(v_names(k)) == 'lat' .or. trim(v_names(k)) == 'latitude' .or. &
            trim(v_names(k)) == 'LAT' .or. trim(v_names(k)) == 'LATITUDE') then
          lat_v = k
        end if
      end if
      if (lon_v == 0 .and. v_dims(1, k) == x_dim_id) then
        if (trim(v_names(k)) == trim(dim_names(x_dim_id)) .or. &
            trim(v_names(k)) == 'lon' .or. trim(v_names(k)) == 'longitude' .or. &
            trim(v_names(k)) == 'LON' .or. trim(v_names(k)) == 'LONGITUDE') then
          lon_v = k
        end if
      end if
    end do
    ok_l1 = .false.; ok_l2 = .false.
    if (lat_v > 0) then
      if (v_type(lat_v) /= NC_CHAR .and. nc_type_bytes(v_type(lat_v)) > 0) then
        call read_nc_scalar_dp(u, v_type(lat_v), lat_first, ok_l1, ios, pos_opt=v_begin(lat_v) + 1_i64)
        if (ios == 0 .and. ok_l1) then
          call read_nc_scalar_dp(u, v_type(lat_v), lat_last, ok_l2, ios, &
               pos_opt=v_begin(lat_v) + int(ny - 1, i64) * int(nc_type_bytes(v_type(lat_v)), i64) + 1_i64)
          if (ios == 0 .and. ok_l2) then
            if (lat_first < lat_last) flip_y = .false.
            lat_lo = min(lat_first, lat_last)
            lat_hi = max(lat_first, lat_last)
          end if
        end if
        ios = 0
      end if
    end if
    if (lon_v > 0 .and. ok_l1 .and. ok_l2) then
      if (v_type(lon_v) /= NC_CHAR .and. nc_type_bytes(v_type(lon_v)) > 0) then
        block
          logical :: ok_x1, ok_x2
          call read_nc_scalar_dp(u, v_type(lon_v), lon_first, ok_x1, ios, pos_opt=v_begin(lon_v) + 1_i64)
          if (ios == 0 .and. ok_x1) then
            call read_nc_scalar_dp(u, v_type(lon_v), lon_last, ok_x2, ios, &
                 pos_opt=v_begin(lon_v) + int(nx - 1, i64) * int(nc_type_bytes(v_type(lon_v)), i64) + 1_i64)
            if (ios == 0 .and. ok_x2) then
              lon_lo = min(lon_first, lon_last)
              lon_hi = max(lon_first, lon_last)
              if (lon_lo >= 0.0_dp .and. lon_hi > 180.0_dp .and. lon_hi <= 360.0_dp) then
                lon_lo = lon_lo - 180.0_dp
                lon_hi = lon_hi - 180.0_dp
              end if
              if (lon_lo >= -180.0_dp .and. lon_hi <= 180.0_dp .and. lon_hi > lon_lo .and. &
                  lat_lo >= -90.0_dp .and. lat_hi <= 90.0_dp .and. lat_hi > lat_lo) then
                prov%has_bbox = .true.
                prov%lon_min = lon_lo; prov%lon_max = lon_hi
                prov%lat_min = lat_lo; prov%lat_max = lat_hi
              end if
            end if
          end if
          ios = 0
        end block
      end if
    end if

    call scene_init(spk, nx, ny, nt, n_sel, st)
    if (.not. status_is_ok(st)) then; close(u, iostat=cios); return; end if
    spk%scene_kind = 'model'
    spk%scene_id = trim(v_names(sel_v))
    spk%title = 'NetCDF-3 ' // trim(v_names(sel_v))
    do f_idx = 1, n_sel
      vid = sel_vars(f_idx)
      spk%field_names(f_idx) = trim(v_names(vid))
      if (len_trim(v_units(vid)) > 0) then
        spk%field_units(f_idx) = trim(v_units(vid))
      else
        spk%field_units(f_idx) = '1'
      end if
    end do
    spk%nodata_value = NC_NODATA
    if (v_ndims(sel_v) == 4 .and. stack_levels) then
      write(spk%source_desc, '(a,a,a,a,a,i0,a,a)') 'NetCDF-3 4D cube (', trim(v_names(sel_v)), &
           ', ', trim(dim_names(v_dims(2, sel_v))), '=1..', nlev, '): ', trim(path)
    else if (v_ndims(sel_v) == 4) then
      write(spk%source_desc, '(a,a,a,a,a,i0,a,i0,a,a)') 'NetCDF-3 4D (', trim(v_names(sel_v)), &
           ', ', trim(dim_names(v_dims(2, sel_v))), '=', req_lev, '/', nlev, '): ', trim(path)
    else if (v_ndims(sel_v) == 3 .and. v_dims(1, sel_v) >= 1 .and. v_dims(2, sel_v) >= 1 .and. &
        v_dims(3, sel_v) >= 1) then
      spk%source_desc = 'NetCDF-3 (' // trim(dim_names(v_dims(1, sel_v))) // ',' // &
           trim(dim_names(v_dims(2, sel_v))) // ',' // trim(dim_names(v_dims(3, sel_v))) // '): ' // trim(path)
    else if (v_ndims(sel_v) == 2 .and. v_dims(1, sel_v) >= 1 .and. v_dims(2, sel_v) >= 1) then
      spk%source_desc = 'NetCDF-3 (' // trim(dim_names(v_dims(1, sel_v))) // ',' // &
           trim(dim_names(v_dims(2, sel_v))) // '): ' // trim(path)
    else
      spk%source_desc = 'NetCDF-3: ' // trim(path)
    end if

    do f_idx = 1, n_sel
      vid = sel_vars(f_idx)
      plane_b = int(nx, i64) * int(ny, i64) * int(nc_type_bytes(v_type(vid)), i64)
      do t_idx = 1, nt
        if (stack_levels) then
          elem_pos = v_begin(vid) + int(t_idx - 1, i64) * plane_b + 1_i64
        else if (v_is_rec(vid) .and. v_ndims(vid) == 4) then
          elem_pos = v_begin(vid) + int(t_idx - 1, i64) * rec_stride + int(req_lev - 1, i64) * plane_b + 1_i64
        else if (v_is_rec(vid) .and. v_ndims(vid) == 3) then
          elem_pos = v_begin(vid) + int(t_idx - 1, i64) * rec_stride + 1_i64
        else if (.not. v_is_rec(vid) .and. v_ndims(vid) == 4) then
          elem_pos = v_begin(vid) + (int(t_idx - 1, i64) * int(nlev, i64) + int(req_lev - 1, i64)) * plane_b + 1_i64
        else if (.not. v_is_rec(vid)) then
          elem_pos = v_begin(vid) + int(t_idx - 1, i64) * plane_b + 1_i64
        end if
        do j = 1, ny
          j_dest = merge(ny - j + 1, j, flip_y)
          if (v_is_rec(vid) .and. v_ndims(vid) == 2) then
            elem_pos = v_begin(vid) + int(j - 1, i64) * rec_stride + 1_i64
          end if
          do i = 1, nx
            need_seek = (i == 1 .and. (j == 1 .or. (v_is_rec(vid) .and. v_ndims(vid) == 2)))
            if (need_seek) then
              call read_nc_scalar_dp(u, v_type(vid), raw_dp, ok_v, ios, pos_opt=elem_pos)
            else
              call read_nc_scalar_dp(u, v_type(vid), raw_dp, ok_v, ios)
            end if
            if (ios /= 0) then
              close(u, iostat=cios); call scene_destroy(spk)
              st = status_fail(STAT_IO_ERROR, 'nc3_read: truncated variable payload'); return
            end if
            if (ok_v .and. v_has_fill(vid)) then
              if (abs(raw_dp - v_fill(vid)) <= max(1.0e-5_dp, 1.0e-5_dp * abs(v_fill(vid)))) ok_v = .false.
            end if
            if (ok_v) then
              unpacked_dp = raw_dp
              if (v_has_scale(vid)) unpacked_dp = unpacked_dp * v_scale(vid)
              if (v_has_off(vid))   unpacked_dp = unpacked_dp + v_off(vid)
              if (ieee_is_finite(unpacked_dp)) then
                if (abs(unpacked_dp) <= real(huge(1.0_sp), dp)) then
                  fval = real(unpacked_dp, sp)
                else
                  ok_v = .false.; fval = NC_NODATA
                end if
              else
                ok_v = .false.; fval = NC_NODATA
              end if
            else
              fval = NC_NODATA
            end if
            spk%data(i, j_dest, f_idx, t_idx) = merge(fval, NC_NODATA, ok_v)
          end do
        end do
      end do
    end do
    close(u, iostat=cios)

    spk%payload_checksum = scene_compute_checksum(spk)
    call sha256_file(trim(path), sha_hex, st)
    if (.not. status_is_ok(st)) then
      st = status_ok(); sha_hex = repeat('0', 64)
    end if
    prov%loaded = .true.
    prov%product_id = trim(v_names(sel_v))
    prov%archive_object = trim(path)
    prov%archive_sha256 = sha_hex
    prov%n_times = nt
    do t_idx = 1, nt
      write(prov%valid_utc(t_idx), '(a,i4.4)') 'NC3-FRAME-', t_idx
    end do
  end subroutine nc3_read_to_scene_pack

  !> Write an ncdump -h style schema inventory of all dimensions and variables in a NetCDF-3 file.
  pure function nc_json_escape(s) result(out)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: out
    character(len=:), allocatable :: tmp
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
  end function nc_json_escape

  subroutine nc3_inspect_header(path, cdf_ver, numrecs, ndims, dim_names, dim_len, &
       nvars, v_names, v_ndims, v_dims, v_type, v_units, v_hf, v_fv, v_hs, v_sc, v_ho, v_of, st)
    character(len=*), intent(in) :: path
    integer, intent(out) :: cdf_ver, ndims, nvars
    integer(i64), intent(out) :: numrecs, dim_len(MAX_NC_DIMS)
    character(len=64), intent(out) :: dim_names(MAX_NC_DIMS), v_names(MAX_NC_VARS), v_units(MAX_NC_VARS)
    integer, intent(out) :: v_ndims(MAX_NC_VARS), v_dims(8, MAX_NC_VARS), v_type(MAX_NC_VARS)
    logical, intent(out) :: v_hf(MAX_NC_VARS), v_hs(MAX_NC_VARS), v_ho(MAX_NC_VARS)
    real(dp), intent(out) :: v_fv(MAX_NC_VARS), v_sc(MAX_NC_VARS), v_of(MAX_NC_VARS)
    type(status_t), intent(out) :: st
    integer :: u, ios, cios, k, d
    integer(i64) :: tag, cnt, dlen, iv, dummy_sz, dummy_bg
    logical :: d1, d2, d3
    real(dp) :: f1, f2, f3
    character(len=64) :: du
    character(len=4) :: magic

    st = status_ok()
    cdf_ver = 0; numrecs = 0_i64; ndims = 0; nvars = 0
    dim_names = ''; dim_len = 0_i64; v_names = ''; v_units = ''
    v_ndims = 0; v_dims = 0; v_type = 0
    v_hf = .false.; v_hs = .false.; v_ho = .false.
    v_fv = 0.0_dp; v_sc = 1.0_dp; v_of = 0.0_dp
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'nc3_write_info: unsafe path'); return
    end if
    open(newunit=u, file=trim(path), access='stream', form='unformatted', action='read', status='old', iostat=ios)
    if (ios /= 0) then; st = status_fail(STAT_IO_ERROR, 'nc3_write_info: cannot open file'); return; end if
    read(u, iostat=ios) magic
    if (ios /= 0 .or. magic(1:3) /= 'CDF') then
      close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_write_info: not NetCDF-3'); return
    end if
    cdf_ver = iachar(magic(4:4))
    if (cdf_ver /= 1 .and. cdf_ver /= 2 .and. cdf_ver /= 5) then
      close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_write_info: unsupported CDF version'); return
    end if
    call read_nc_len(u, cdf_ver, numrecs, ios)
    if (ios /= 0 .or. numrecs < 0_i64) then
      close(u, iostat=cios); st = status_fail(STAT_IO_ERROR, 'nc3_write_info: bad record count'); return
    end if
    if (ios == 0) call read_be32(u, tag, ios)
    if (ios == 0) call read_nc_len(u, cdf_ver, cnt, ios)
    if (ios == 0 .and. tag == int(NC_DIMENSION, i64)) then
      if (cnt < 0_i64 .or. cnt > int(MAX_NC_DIMS, i64)) then
        close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_write_info: invalid dim count'); return
      end if
      ndims = int(cnt)
      do k = 1, ndims
        call read_nc_string(u, cdf_ver, dim_names(k), ios)
        if (ios == 0) call read_nc_len(u, cdf_ver, dim_len(k), ios)
        if (ios /= 0) exit
      end do
    end if
    if (ios == 0) call read_nc_att_list(u, cdf_ver, d1, f1, d2, f2, d3, f3, du, ios)
    if (ios == 0) call read_be32(u, tag, ios)
    if (ios == 0) call read_nc_len(u, cdf_ver, cnt, ios)
    if (ios == 0 .and. tag == int(NC_VARIABLE, i64)) then
      if (cnt < 0_i64 .or. cnt > int(MAX_NC_VARS, i64)) then
        close(u, iostat=cios); st = status_fail(STAT_INVALID_ARG, 'nc3_write_info: invalid var count'); return
      end if
      nvars = int(cnt)
      do k = 1, nvars
        call read_nc_string(u, cdf_ver, v_names(k), ios)
        if (ios == 0) call read_nc_len(u, cdf_ver, dlen, ios)
        if (ios /= 0 .or. dlen < 0_i64 .or. dlen > 8_i64) then; ios = 1; exit; end if
        v_ndims(k) = int(dlen)
        do d = 1, v_ndims(k)
          call read_be32(u, iv, ios); v_dims(d, k) = int(iv) + 1
        end do
        if (ios == 0) call read_nc_att_list(u, cdf_ver, v_hf(k), v_fv(k), v_hs(k), v_sc(k), v_ho(k), v_of(k), v_units(k), ios)
        if (ios == 0) then; call read_be32(u, iv, ios); v_type(k) = int(iv); end if
        if (ios == 0) call read_nc_len(u, cdf_ver, dummy_sz, ios)
        if (ios == 0) then
          if (cdf_ver == 1) then; call read_be32(u, dummy_bg, ios); else; call read_be64(u, dummy_bg, ios); end if
        end if
        if (ios /= 0) exit
      end do
    end if
    close(u, iostat=cios)
    if (ios /= 0) then; st = status_fail(STAT_IO_ERROR, 'nc3_write_info: header parse error'); return; end if
  end subroutine nc3_inspect_header

  subroutine nc3_write_info(unit_no, path, st)
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: path
    type(status_t), intent(out) :: st
    integer :: cdf_ver, ndims, nvars, k, d
    integer :: v_ndims(MAX_NC_VARS), v_dims(8, MAX_NC_VARS), v_type(MAX_NC_VARS)
    integer(i64) :: numrecs, dim_len(MAX_NC_DIMS)
    logical :: v_hf(MAX_NC_VARS), v_hs(MAX_NC_VARS), v_ho(MAX_NC_VARS)
    real(dp) :: v_fv(MAX_NC_VARS), v_sc(MAX_NC_VARS), v_of(MAX_NC_VARS)
    character(len=64) :: dim_names(MAX_NC_DIMS), v_names(MAX_NC_VARS), v_units(MAX_NC_VARS)

    call nc3_inspect_header(path, cdf_ver, numrecs, ndims, dim_names, dim_len, &
         nvars, v_names, v_ndims, v_dims, v_type, v_units, v_hf, v_fv, v_hs, v_sc, v_ho, v_of, st)
    if (.not. status_is_ok(st)) return

    write(unit_no, '(a,i0,a,i0,a,i0,a,i0)') 'NetCDF-3 CDF-', cdf_ver, '  dims=', ndims, &
         '  vars=', nvars, '  unlimited_records=', numrecs
    do k = 1, ndims
      if (dim_len(k) == 0_i64) then
        write(unit_no, '(a,a,a,i0,a)') '  dim  ', trim(dim_names(k)), ' = UNLIMITED (', numrecs, ')'
      else
        write(unit_no, '(a,a,a,i0)') '  dim  ', trim(dim_names(k)), ' = ', dim_len(k)
      end if
    end do
    do k = 1, nvars
      write(unit_no, '(a,a8,1x,a,a)', advance='no') '  var  ', nc_type_name(v_type(k)), trim(v_names(k)), '('
      do d = 1, v_ndims(k)
        if (v_dims(d, k) >= 1 .and. v_dims(d, k) <= ndims) then
          write(unit_no, '(a)', advance='no') trim(dim_names(v_dims(d, k)))
        else
          write(unit_no, '(a)', advance='no') '?'
        end if
        if (d < v_ndims(k)) write(unit_no, '(a)', advance='no') ','
      end do
      write(unit_no, '(a)', advance='no') ')'
      if (len_trim(v_units(k)) > 0) write(unit_no, '(a,a,a)', advance='no') ' [', trim(v_units(k)), ']'
      if (v_hs(k) .or. v_ho(k)) write(unit_no, '(a,es9.2,a,es9.2)', advance='no') &
           ' scale=', v_sc(k), ' offset=', v_of(k)
      if (v_hf(k)) write(unit_no, '(a,es10.3)', advance='no') ' fill=', v_fv(k)
      write(unit_no, '(a)') ''
    end do
  end subroutine nc3_write_info

  !> Write NetCDF-3 header inventory as a compact JSON object fragment (no trailing newline).
  subroutine nc3_write_info_json(unit_no, path, st)
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: path
    type(status_t), intent(out) :: st
    integer :: cdf_ver, ndims, nvars, k, d
    integer :: v_ndims(MAX_NC_VARS), v_dims(8, MAX_NC_VARS), v_type(MAX_NC_VARS)
    integer(i64) :: numrecs, dim_len(MAX_NC_DIMS)
    logical :: v_hf(MAX_NC_VARS), v_hs(MAX_NC_VARS), v_ho(MAX_NC_VARS)
    real(dp) :: v_fv(MAX_NC_VARS), v_sc(MAX_NC_VARS), v_of(MAX_NC_VARS)
    character(len=64) :: dim_names(MAX_NC_DIMS), v_names(MAX_NC_VARS), v_units(MAX_NC_VARS)

    call nc3_inspect_header(path, cdf_ver, numrecs, ndims, dim_names, dim_len, &
         nvars, v_names, v_ndims, v_dims, v_type, v_units, v_hf, v_fv, v_hs, v_sc, v_ho, v_of, st)
    if (.not. status_is_ok(st)) return

    write(unit_no, '(a,i0,a,i0,a)', advance='no') '{"cdf_version":', cdf_ver, &
         ',"unlimited_records":', numrecs, ',"dims":['
    do k = 1, ndims
      if (dim_len(k) == 0_i64) then
        write(unit_no, '(a,a,a,i0,a)', advance='no') '{"name":"', nc_json_escape(dim_names(k)), &
             '","size":', numrecs, ',"unlimited":true}'
      else
        write(unit_no, '(a,a,a,i0,a)', advance='no') '{"name":"', nc_json_escape(dim_names(k)), &
             '","size":', dim_len(k), ',"unlimited":false}'
      end if
      if (k < ndims) write(unit_no, '(a)', advance='no') ','
    end do
    write(unit_no, '(a)', advance='no') '],"vars":['
    do k = 1, nvars
      write(unit_no, '(a,a,a,a,a)', advance='no') '{"name":"', nc_json_escape(v_names(k)), &
           '","type":"', trim(adjustl(nc_type_name(v_type(k)))), '","dims":['
      do d = 1, v_ndims(k)
        if (v_dims(d, k) >= 1 .and. v_dims(d, k) <= ndims) then
          write(unit_no, '(a,a,a)', advance='no') '"', nc_json_escape(dim_names(v_dims(d, k))), '"'
        else
          write(unit_no, '(a)', advance='no') '"?"'
        end if
        if (d < v_ndims(k)) write(unit_no, '(a)', advance='no') ','
      end do
      write(unit_no, '(a,a,a)', advance='no') '],"units":"', nc_json_escape(v_units(k)), '"}'
      if (k < nvars) write(unit_no, '(a)', advance='no') ','
    end do
    write(unit_no, '(a)', advance='no') ']}'
  end subroutine nc3_write_info_json

  !> Write a spec-compliant NetCDF-3 Classic (CDF-1) file from a scene_pack_t.
  subroutine nc3_write_scene_pack(path, spk, st)
    character(len=*), intent(in) :: path
    type(scene_pack_t), intent(in) :: spk
    type(status_t), intent(out) :: st
    integer :: u, ios, cios, f, t, j, i, j_src, n_f
    integer(i64) :: header_sz, vsize_f, cur_off, name_pad, unit_pad
    character(len=1) :: b4(4)
    character(len=32) :: vname, vunit

    st = status_ok()
    if ((.not. is_safe_file_path(path)) .or. (.not. allocated(spk%data)) .or. &
        spk%nx < 1 .or. spk%ny < 1 .or. spk%nt < 1 .or. spk%nfields < 1) then
      st = status_fail(STAT_INVALID_ARG, 'nc3_write: invalid scene pack or path'); return
    end if
    n_f = spk%nfields
    vsize_f = int(spk%nt, i64) * int(spk%ny, i64) * int(spk%nx, i64) * 4_i64

    ! Precompute exact CDF-1 header byte size so variable offsets are exact on pass 1.
    ! magic(4)+numrecs(4) + dim_tag(8) + 3 dims('time':12,'y':12,'x':12)=36 + gatt(8) + var_tag(8)
    header_sz = 4_i64 + 4_i64 + 8_i64 + 12_i64 + 12_i64 + 12_i64 + 8_i64 + 8_i64
    do f = 1, n_f
      if (len_trim(spk%field_names(f)) > 0) then; vname = trim(spk%field_names(f)); else; vname = 'field'; end if
      if (len_trim(spk%field_units(f)) > 0) then; vunit = trim(spk%field_units(f)); else; vunit = '1'; end if
      name_pad = int(((len_trim(vname) + 3) / 4) * 4, i64)
      unit_pad = int(((len_trim(vunit) + 3) / 4) * 4, i64)
      ! name(4+pad) + ndims(4) + 3*dimid(12) + vatt_hdr(8)
      ! + att1('units': 4+8 + type(4)+nelems(4)+unit_pad)
      ! + att2('_FillValue': 4+12 + type(4)+nelems(4)+4)
      ! + nctype(4) + vsize(4) + begin(4)
      header_sz = header_sz + (4_i64 + name_pad) + 4_i64 + 12_i64 + 8_i64 + &
           (12_i64 + 8_i64 + unit_pad) + (16_i64 + 8_i64 + 4_i64) + 12_i64
    end do
    if (vsize_f > 2147483647_i64 .or. header_sz > 2147483647_i64 .or. &
        int(n_f, i64) * vsize_f > 2147483647_i64 - header_sz) then
      st = status_fail(STAT_INVALID_ARG, 'nc3_write: payload exceeds CDF-1 2 GiB offset limit')
      return
    end if

    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         action='write', status='replace', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'nc3_write: cannot open ' // trim(path)); return
    end if

    write(u, iostat=ios) 'CDF', achar(1)
    if (ios == 0) call write_be32(u, 0_i64, ios)                     ! numrecs = 0 (fixed dims)
    if (ios == 0) call write_be32(u, int(NC_DIMENSION, i64), ios)
    if (ios == 0) call write_be32(u, 3_i64, ios)
    if (ios == 0) call write_nc_string(u, 'time', ios)
    if (ios == 0) call write_be32(u, int(spk%nt, i64), ios)
    if (ios == 0) call write_nc_string(u, 'y', ios)
    if (ios == 0) call write_be32(u, int(spk%ny, i64), ios)
    if (ios == 0) call write_nc_string(u, 'x', ios)
    if (ios == 0) call write_be32(u, int(spk%nx, i64), ios)
    ! Empty global attributes.
    if (ios == 0) call write_be32(u, 0_i64, ios)
    if (ios == 0) call write_be32(u, 0_i64, ios)
    ! Variables.
    if (ios == 0) call write_be32(u, int(NC_VARIABLE, i64), ios)
    if (ios == 0) call write_be32(u, int(n_f, i64), ios)

    cur_off = header_sz
    do f = 1, n_f
      if (ios /= 0) exit
      if (len_trim(spk%field_names(f)) > 0) then; vname = trim(spk%field_names(f)); else; vname = 'field'; end if
      if (len_trim(spk%field_units(f)) > 0) then; vunit = trim(spk%field_units(f)); else; vunit = '1'; end if
      call write_nc_string(u, trim(vname), ios)
      if (ios == 0) call write_be32(u, 3_i64, ios)
      if (ios == 0) call write_be32(u, 0_i64, ios)
      if (ios == 0) call write_be32(u, 1_i64, ios)
      if (ios == 0) call write_be32(u, 2_i64, ios)
      ! Variable attributes: units + _FillValue.
      if (ios == 0) call write_be32(u, int(NC_ATTRIBUTE, i64), ios)
      if (ios == 0) call write_be32(u, 2_i64, ios)
      if (ios == 0) call write_nc_string(u, 'units', ios)
      if (ios == 0) call write_be32(u, int(NC_CHAR, i64), ios)
      if (ios == 0) call write_nc_string(u, trim(vunit), ios)
      if (ios == 0) call write_nc_string(u, '_FillValue', ios)
      if (ios == 0) call write_be32(u, int(NC_FLOAT, i64), ios)
      if (ios == 0) call write_be32(u, 1_i64, ios)
      call encode_be_f32(spk%nodata_value, b4)
      if (ios == 0) write(u, iostat=ios) b4
      if (ios == 0) call write_be32(u, int(NC_FLOAT, i64), ios)
      if (ios == 0) call write_be32(u, vsize_f, ios)
      if (ios == 0) call write_be32(u, cur_off, ios)
      cur_off = cur_off + vsize_f
    end do

    ! Variable data payloads (row 1 = northern/top row to match CF/NumPy conventions).
    do f = 1, n_f
      if (ios /= 0) exit
      do t = 1, spk%nt
        if (ios /= 0) exit
        do j = 1, spk%ny
          j_src = spk%ny - j + 1
          do i = 1, spk%nx
            call encode_be_f32(spk%data(i, j_src, f, t), b4)
            write(u, iostat=ios) b4
            if (ios /= 0) exit
          end do
          if (ios /= 0) exit
        end do
      end do
    end do

    close(u, iostat=cios)
    if (ios /= 0 .or. cios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'nc3_write: I/O error writing ' // trim(path))
    end if
  end subroutine nc3_write_scene_pack

  !> Write a Legacy ASCII VTK Structured Points (.vtk) file for ParaView/VisIt.
  subroutine vtk_write_scene_pack(path, spk, st, frame_idx)
    character(len=*), intent(in) :: path
    type(scene_pack_t), intent(in) :: spk
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: frame_idx
    integer :: u, ios, cios, t, f, i, j
    character(len=32) :: vname

    st = status_ok()
    if ((.not. is_safe_file_path(path)) .or. (.not. allocated(spk%data)) .or. &
        spk%nx < 1 .or. spk%ny < 1 .or. spk%nt < 1 .or. spk%nfields < 1) then
      st = status_fail(STAT_INVALID_ARG, 'vtk_write: invalid scene pack or path'); return
    end if
    t = 1
    if (present(frame_idx)) t = max(1, min(spk%nt, frame_idx))
    open(newunit=u, file=trim(path), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'vtk_write: cannot open ' // trim(path)); return
    end if
    write(u, '(a)', iostat=ios) '# vtk DataFile Version 3.0'
    write(u, '(a)', iostat=ios) trim(spk%title)
    write(u, '(a)', iostat=ios) 'ASCII'
    write(u, '(a)', iostat=ios) 'DATASET STRUCTURED_POINTS'
    write(u, '(a,i0,1x,i0,a)', iostat=ios) 'DIMENSIONS ', spk%nx, spk%ny, ' 1'
    write(u, '(a)', iostat=ios) 'ORIGIN 0.0 0.0 0.0'
    write(u, '(a,es14.6,1x,es14.6,a)', iostat=ios) 'SPACING ', spk%dx_m, spk%dy_m, ' 1.0'
    write(u, '(a,i0)', iostat=ios) 'POINT_DATA ', spk%nx * spk%ny
    do f = 1, spk%nfields
      if (len_trim(spk%field_names(f)) > 0) then; vname = trim(spk%field_names(f)); else; vname = 'field'; end if
      write(u, '(a,a,a)', iostat=ios) 'SCALARS ', trim(vname), ' float 1'
      write(u, '(a)', iostat=ios) 'LOOKUP_TABLE default'
      do j = 1, spk%ny
        do i = 1, spk%nx
          write(u, '(es15.7)', iostat=ios) spk%data(i, j, f, t)
          if (ios /= 0) exit
        end do
        if (ios /= 0) exit
      end do
      if (ios /= 0) exit
    end do
    close(u, iostat=cios)
    if (ios /= 0 .or. cios /= 0) st = status_fail(STAT_IO_ERROR, 'vtk_write: I/O error')
  end subroutine vtk_write_scene_pack

  !> Strict token-based numeric reader for ASCII VTK payloads (never leaves v uninitialized on '/').
  subroutine vtk_next_real(u, buf, pos, blen, val, ok_v, ios)
    integer, intent(in) :: u
    character(len=1024), intent(inout) :: buf
    integer, intent(inout) :: pos, blen
    real(sp), intent(out) :: val
    logical, intent(out) :: ok_v
    integer, intent(out) :: ios
    integer :: t0, t1, tios
    character(len=64) :: tok, low
    integer :: c, ic

    val = NC_NODATA; ok_v = .false.; ios = 0
    do
      do while (pos <= blen)
        if (buf(pos:pos) /= ' ' .and. buf(pos:pos) /= achar(9) .and. buf(pos:pos) /= achar(13)) exit
        pos = pos + 1
      end do
      if (pos <= blen) exit
      read(u, '(a)', iostat=ios) buf
      if (ios /= 0) return
      blen = len_trim(buf)
      pos = 1
    end do
    t0 = pos
    do while (pos <= blen)
      if (buf(pos:pos) == ' ' .or. buf(pos:pos) == achar(9) .or. buf(pos:pos) == achar(13)) exit
      pos = pos + 1
    end do
    t1 = pos - 1
    if (t1 - t0 + 1 > len(tok)) then
      ios = 1; return
    end if
    tok = buf(t0:t1)
    if (index(tok, '/') > 0 .or. index(tok, ',') > 0) then
      ios = 1; return
    end if
    low = ''
    do c = 1, min(len_trim(tok), 16)
      ic = iachar(tok(c:c))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(c:c) = achar(ic + 32)
      else
        low(c:c) = tok(c:c)
      end if
    end do
    if (trim(low) == 'nan' .or. trim(low) == '+nan' .or. trim(low) == '-nan' .or. &
        trim(low) == 'inf' .or. trim(low) == '+inf' .or. trim(low) == '-inf' .or. &
        trim(low) == 'infinity' .or. trim(low) == '-infinity') then
      val = NC_NODATA; ok_v = .false.; ios = 0; return
    end if
    val = 0.0_sp
    read(tok, *, iostat=tios) val
    if (tios /= 0) then
      ios = 1; val = NC_NODATA; return
    end if
    ok_v = ieee_is_finite(val)
    if (.not. ok_v) val = NC_NODATA
  end subroutine vtk_next_real

  !> Read a Legacy ASCII VTK Structured Points (.vtk) file into scene_pack_t.
  !> Supports POINT_DATA and CELL_DATA, multiple SCALARS and VECTORS blocks,
  !> full 3D multi-slice Z-volume loading (when level_idx is omitted or <= 0),
  !> and explicit single-slice selection (when level_idx >= 1).
  subroutine vtk_read_to_scene_pack(path, spk, prov, st, level_idx)
    character(len=*), intent(in) :: path
    type(scene_pack_t), intent(out) :: spk
    type(scene_prov_t), intent(out) :: prov
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: level_idx
    integer :: u, ios, cios, nx, ny, nz, gx, gy, gz, req_lev, i, j, k, f, b, idx
    integer :: n_sc, n_blk, nt_load, n_utc, pos, blen, b_kind(SCENE_MAX_FIELDS), b_f0(SCENE_MAX_FIELDS)
    integer :: n_vec_c, ios_nc
    character(len=256) :: line, kw
    character(len=1024) :: buf
    character(len=32) :: snames(SCENE_MAX_FIELDS), bname, sc_tok1, sc_tok2
    character(len=64) :: sha_hex
    real(sp) :: v, vx, vy, vz
    real(dp) :: spx, spy, spz
    logical :: found_dims, is_cell_data, first_is_cell, have_first_blk, bad_dataset, bad_nvec
    logical :: ok_v, ok_x, ok_y, ok_z, have_spacing, all_z, b_cell(SCENE_MAX_FIELDS)

    st = status_ok()
    call scene_prov_init_default(prov)
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'vtk_read: invalid or unsafe file path'); return
    end if
    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'vtk_read: cannot open ' // trim(path)); return
    end if

    ! Pass 1: inspect header geometry, POINT_DATA/CELL_DATA, and count SCALARS & VECTORS blocks.
    nx = 0; ny = 0; nz = 1
    spx = 1.0_dp; spy = 1.0_dp; spz = 1.0_dp
    found_dims = .false.; is_cell_data = .false.; first_is_cell = .false.
    have_first_blk = .false.; bad_dataset = .false.; bad_nvec = .false.; have_spacing = .false.
    n_sc = 0; n_blk = 0; snames = 'vtk_field'; b_kind = 0; b_f0 = 0; b_cell = .false.
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      kw = adjustl(line)
      if (trim(kw) == 'BINARY') then
        close(u, iostat=cios)
        st = status_fail(STAT_INVALID_ARG, 'vtk_read: BINARY VTK files are not supported (use ASCII STRUCTURED_POINTS)')
        return
      else if (index(kw, 'DATASET ') == 1) then
        if (trim(adjustl(kw(9:))) /= 'STRUCTURED_POINTS') bad_dataset = .true.
      else if (index(kw, 'DIMENSIONS ') == 1) then
        read(kw(12:), *, iostat=ios) nx, ny, nz
        if (ios == 0) found_dims = .true.
      else if (index(kw, 'SPACING ') == 1) then
        read(kw(9:), *, iostat=ios) spx, spy, spz
        if (ios == 0) then
          if (ieee_is_finite(spx) .and. ieee_is_finite(spy)) then
            if (spx > 0.0_dp .and. spy > 0.0_dp) have_spacing = .true.
          end if
        end if
      else if (index(kw, 'CELL_DATA ') == 1) then
        is_cell_data = .true.
      else if (index(kw, 'POINT_DATA ') == 1) then
        is_cell_data = .false.
      else if (index(kw, 'SCALARS ') == 1) then
        if (.not. have_first_blk) then
          first_is_cell = is_cell_data
          have_first_blk = .true.
        end if
        if (is_cell_data .eqv. first_is_cell) then
          sc_tok1 = ''; sc_tok2 = ''; n_vec_c = 1
          read(kw(9:), *, iostat=ios_nc) sc_tok1, sc_tok2, n_vec_c
          if (ios_nc == 0 .and. n_vec_c > 1) bad_nvec = .true.
          if (n_sc < SCENE_MAX_FIELDS .and. n_blk < SCENE_MAX_FIELDS) then
            n_sc = n_sc + 1
            n_blk = n_blk + 1
            b_kind(n_blk) = 1
            b_f0(n_blk) = n_sc
            b_cell(n_blk) = is_cell_data
            idx = index(kw(9:), ' ')
            if (idx > 1) then
              snames(n_sc) = kw(9:min(8 + idx - 1, 8 + 32))
            else
              snames(n_sc) = trim(kw(9:min(len_trim(kw), 8 + 32)))
            end if
          end if
        end if
      else if (index(kw, 'VECTORS ') == 1) then
        if (.not. have_first_blk) then
          first_is_cell = is_cell_data
          have_first_blk = .true.
        end if
        if (is_cell_data .eqv. first_is_cell) then
          if (n_sc + 3 <= SCENE_MAX_FIELDS .and. n_blk < SCENE_MAX_FIELDS) then
            n_blk = n_blk + 1
            b_kind(n_blk) = 2
            b_f0(n_blk) = n_sc + 1
            b_cell(n_blk) = is_cell_data
            idx = index(kw(9:), ' ')
            if (idx > 1) then
              bname = kw(9:min(8 + idx - 1, 8 + 28))
            else
              bname = trim(kw(9:min(len_trim(kw), 8 + 28)))
            end if
            if (len_trim(bname) == 0) bname = 'vec'
            snames(n_sc + 1) = trim(bname) // '_x'
            snames(n_sc + 2) = trim(bname) // '_y'
            snames(n_sc + 3) = trim(bname) // '_z'
            n_sc = n_sc + 3
          end if
        end if
      end if
    end do

    if (bad_dataset) then
      close(u, iostat=cios)
      st = status_fail(STAT_INVALID_ARG, 'vtk_read: only DATASET STRUCTURED_POINTS is supported')
      return
    end if
    if (bad_nvec) then
      close(u, iostat=cios)
      st = status_fail(STAT_INVALID_ARG, 'vtk_read: multi-component SCALARS (numComp > 1) not supported (use VECTORS)')
      return
    end if

    if (first_is_cell) then
      gx = nx - 1; gy = ny - 1; gz = max(1, nz - 1)
    else
      gx = nx; gy = ny; gz = nz
    end if
    all_z = .true.
    req_lev = 1
    if (present(level_idx)) then
      if (level_idx >= 1) then
        all_z = .false.
        req_lev = level_idx
      end if
    end if
    if (.not. found_dims .or. n_sc < 1 .or. gx < 2 .or. gy < 2 .or. gz < 1 .or. &
        gx > SCENE_MAX_DIM .or. gy > SCENE_MAX_DIM .or. gz > SCENE_MAX_DIM .or. &
        ((.not. all_z) .and. (req_lev < 1 .or. req_lev > gz))) then
      close(u, iostat=cios)
      st = status_fail(STAT_INVALID_ARG, 'vtk_read: invalid or unsupported VTK STRUCTURED_POINTS header')
      return
    end if

    nt_load = merge(min(gz, SCENE_MAX_FRAMES), 1, all_z)
    call scene_init(spk, gx, gy, nt_load, n_sc, st)
    if (.not. status_is_ok(st)) then; close(u, iostat=cios); return; end if
    spk%scene_kind = 'model'
    spk%scene_id = trim(snames(1))
    if (nt_load > 1) then
      spk%title = 'VTK 3D ' // trim(snames(1))
    else
      spk%title = 'VTK ' // trim(snames(1))
    end if
    do f = 1, n_sc
      spk%field_names(f) = trim(snames(f))
      spk%field_units(f) = '1'
    end do
    if (have_spacing) then
      spk%dx_m = spx; spk%dy_m = spy
    end if
    spk%nodata_value = NC_NODATA
    spk%source_desc = 'VTK: ' // trim(path)

    ! Pass 2: read each SCALARS or VECTORS block matching first_is_cell via token parser.
    rewind(u, iostat=ios)
    if (ios /= 0) then
      close(u, iostat=cios); call scene_destroy(spk)
      st = status_fail(STAT_IO_ERROR, 'vtk_read: rewind failed'); return
    end if
    is_cell_data = .false.
    do b = 1, n_blk
      f = b_f0(b)
      if (b_kind(b) == 1) then
        block
          logical :: saw_sc, saw_lt
          saw_sc = .false.; saw_lt = .false.
          do
            read(u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            kw = adjustl(line)
            if (index(kw, 'CELL_DATA ') == 1) is_cell_data = .true.
            if (index(kw, 'POINT_DATA ') == 1) is_cell_data = .false.
            if (index(kw, 'SCALARS ') == 1 .and. (is_cell_data .eqv. b_cell(b))) saw_sc = .true.
            if (saw_sc .and. index(kw, 'LOOKUP_TABLE') == 1) then
              saw_lt = .true.; exit
            end if
          end do
          if (.not. saw_lt) then
            close(u, iostat=cios); call scene_destroy(spk)
            st = status_fail(STAT_IO_ERROR, 'vtk_read: missing LOOKUP_TABLE for SCALARS block'); return
          end if
        end block
        buf = ''; pos = 1; blen = 0
        do k = 1, gz
          do j = 1, gy
            do i = 1, gx
              call vtk_next_real(u, buf, pos, blen, v, ok_v, ios)
              if (ios /= 0) then
                close(u, iostat=cios); call scene_destroy(spk)
                st = status_fail(STAT_IO_ERROR, 'vtk_read: truncated or invalid scalar payload'); return
              end if
              if (all_z) then
                if (k <= nt_load) spk%data(i, j, f, k) = merge(v, NC_NODATA, ok_v)
              else if (k == req_lev) then
                spk%data(i, j, f, 1) = merge(v, NC_NODATA, ok_v)
              end if
            end do
          end do
        end do
      else
        block
          logical :: saw_vec
          saw_vec = .false.
          do
            read(u, '(a)', iostat=ios) line
            if (ios /= 0) exit
            kw = adjustl(line)
            if (index(kw, 'CELL_DATA ') == 1) is_cell_data = .true.
            if (index(kw, 'POINT_DATA ') == 1) is_cell_data = .false.
            if (index(kw, 'VECTORS ') == 1 .and. (is_cell_data .eqv. b_cell(b))) then
              saw_vec = .true.; exit
            end if
          end do
          if (.not. saw_vec) then
            close(u, iostat=cios); call scene_destroy(spk)
            st = status_fail(STAT_IO_ERROR, 'vtk_read: missing VECTORS header'); return
          end if
        end block
        buf = ''; pos = 1; blen = 0
        do k = 1, gz
          do j = 1, gy
            do i = 1, gx
              call vtk_next_real(u, buf, pos, blen, vx, ok_x, ios)
              if (ios == 0) call vtk_next_real(u, buf, pos, blen, vy, ok_y, ios)
              if (ios == 0) call vtk_next_real(u, buf, pos, blen, vz, ok_z, ios)
              if (ios /= 0) then
                close(u, iostat=cios); call scene_destroy(spk)
                st = status_fail(STAT_IO_ERROR, 'vtk_read: truncated or invalid vector payload'); return
              end if
              if (all_z) then
                if (k <= nt_load) then
                  spk%data(i, j, f,     k) = merge(vx, NC_NODATA, ok_x)
                  spk%data(i, j, f + 1, k) = merge(vy, NC_NODATA, ok_y)
                  spk%data(i, j, f + 2, k) = merge(vz, NC_NODATA, ok_z)
                end if
              else if (k == req_lev) then
                spk%data(i, j, f,     1) = merge(vx, NC_NODATA, ok_x)
                spk%data(i, j, f + 1, 1) = merge(vy, NC_NODATA, ok_y)
                spk%data(i, j, f + 2, 1) = merge(vz, NC_NODATA, ok_z)
              end if
            end do
          end do
        end do
      end if
    end do
    close(u, iostat=cios)
    spk%payload_checksum = scene_compute_checksum(spk)
    call sha256_file(trim(path), sha_hex, st)
    if (.not. status_is_ok(st)) then; st = status_ok(); sha_hex = repeat('0', 64); end if
    prov%loaded = .true.
    prov%product_id = trim(snames(1))
    prov%archive_object = trim(path)
    prov%archive_sha256 = sha_hex
    n_utc = min(nt_load, size(prov%valid_utc))
    prov%n_times = n_utc
    if (nt_load > 1) then
      do k = 1, n_utc
        write(prov%valid_utc(k), '(a,i4.4)') 'VTK-ZSLICE-', k
      end do
    else
      prov%valid_utc(1) = 'VTK-FRAME-0001'
    end if
  end subroutine vtk_read_to_scene_pack

  !> Read raw binary stream data (f32/f64/i32/u8, C/F order, le/be endian) into scene_pack_t.
  subroutine raw_read_to_scene_pack(path, nx, ny, nt, dtype, f_order, big_endian, skip_b, spk, prov, st)
    character(len=*), intent(in) :: path, dtype
    integer, intent(in) :: nx, ny, nt
    logical, intent(in) :: f_order, big_endian
    integer(i64), intent(in) :: skip_b
    type(scene_pack_t), intent(out) :: spk
    type(scene_prov_t), intent(out) :: prov
    type(status_t), intent(out) :: st
    integer :: u, ios, cios, t, i, j, elem_b
    integer(i64) :: fsize, need_b
    character(len=64) :: sha_hex
    real(sp) :: fval
    logical :: ok_v

    st = status_ok()
    call scene_prov_init_default(prov)
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'raw_read: invalid or unsafe file path'); return
    end if
    if (nx < 2 .or. ny < 2 .or. nt < 1 .or. nx > SCENE_MAX_DIM .or. ny > SCENE_MAX_DIM .or. &
        nt > SCENE_MAX_FRAMES .or. skip_b < 0_i64 .or. &
        int(nx, i64) * int(ny, i64) * int(nt, i64) > NC_MAX_ELEMS) then
      st = status_fail(STAT_INVALID_ARG, 'raw_read: invalid shape or skip offset'); return
    end if
    select case (trim(dtype))
    case ('f32', 'float32', 'sp'); elem_b = 4
    case ('f64', 'float64', 'dp'); elem_b = 8
    case ('i32', 'int32');         elem_b = 4
    case ('u8', 'uint8');          elem_b = 1
    case default
      st = status_fail(STAT_INVALID_ARG, 'raw_read: dtype must be f32, f64, i32, or u8'); return
    end select

    inquire(file=trim(path), size=fsize, iostat=ios)
    need_b = int(nx, i64) * int(ny, i64) * int(nt, i64) * int(elem_b, i64)
    if (ios /= 0 .or. fsize < skip_b .or. fsize - skip_b < need_b) then
      st = status_fail(STAT_IO_ERROR, 'raw_read: file missing or smaller than requested shape'); return
    end if
    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         action='read', status='old', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'raw_read: cannot open ' // trim(path)); return
    end if
    if (skip_b > 0_i64) then
      block
        character(len=1) :: dummy_b
        read(u, pos=skip_b, iostat=ios) dummy_b
      end block
      if (ios /= 0) then
        close(u, iostat=cios)
        st = status_fail(STAT_IO_ERROR, 'raw_read: failed to seek past skip offset'); return
      end if
    end if

    call scene_init(spk, nx, ny, nt, 1, st)
    if (.not. status_is_ok(st)) then; close(u, iostat=cios); return; end if
    spk%scene_kind = 'model'
    spk%scene_id = 'raw_binary'
    spk%title = 'Raw ' // trim(dtype) // ' stream'
    spk%field_names(1) = 'raw_field'
    spk%field_units(1) = '1'
    spk%nodata_value = NC_NODATA
    spk%source_desc = 'Raw binary: ' // trim(path)

    do t = 1, nt
      do j = 1, ny
        do i = 1, nx
          call read_one_raw(u, trim(dtype), big_endian, fval, ok_v, ios)
          if (ios /= 0) then
            close(u, iostat=cios); call scene_destroy(spk)
            st = status_fail(STAT_IO_ERROR, 'raw_read: unexpected EOF'); return
          end if
          if (f_order) then
            spk%data(i, j, 1, t) = merge(fval, NC_NODATA, ok_v)
          else
            spk%data(i, ny - j + 1, 1, t) = merge(fval, NC_NODATA, ok_v)
          end if
        end do
      end do
    end do
    close(u, iostat=cios)
    spk%payload_checksum = scene_compute_checksum(spk)
    call sha256_file(trim(path), sha_hex, st)
    if (.not. status_is_ok(st)) then; st = status_ok(); sha_hex = repeat('0', 64); end if
    prov%loaded = .true.; prov%product_id = 'raw_binary'
    prov%archive_object = trim(path); prov%archive_sha256 = sha_hex
    prov%n_times = nt
    do t = 1, nt
      write(prov%valid_utc(t), '(a,i4.4)') 'RAW-FRAME-', t
    end do
  end subroutine raw_read_to_scene_pack

  subroutine read_one_raw(u, dtype, big_endian, val, ok_v, ios)
    integer, intent(in) :: u
    character(len=*), intent(in) :: dtype
    logical, intent(in) :: big_endian
    real(sp), intent(out) :: val
    logical, intent(out) :: ok_v
    integer, intent(out) :: ios
    character(len=1) :: b1, b4(4), b8(8), be4(4), be8(8)
    integer(i64) :: iv

    val = NC_NODATA; ok_v = .false.
    select case (dtype)
    case ('f32', 'float32', 'sp')
      read(u, iostat=ios) b4
      if (ios /= 0) return
      if (big_endian) then
        be4 = b4
      else
        be4 = [b4(4), b4(3), b4(2), b4(1)]
      end if
      call decode_be_f32(be4, val, ok_v)
    case ('f64', 'float64', 'dp')
      read(u, iostat=ios) b8
      if (ios /= 0) return
      if (big_endian) then
        be8 = b8
      else
        be8 = [b8(8), b8(7), b8(6), b8(5), b8(4), b8(3), b8(2), b8(1)]
      end if
      call decode_be_f64(be8, val, ok_v)
    case ('i32', 'int32')
      read(u, iostat=ios) b4
      if (ios /= 0) return
      if (big_endian) then
        be4 = b4
      else
        be4 = [b4(4), b4(3), b4(2), b4(1)]
      end if
      iv = ior(ior(shiftl(int(iachar(be4(1)), i64), 24), shiftl(int(iachar(be4(2)), i64), 16)), &
               ior(shiftl(int(iachar(be4(3)), i64), 8), int(iachar(be4(4)), i64)))
      if (iv >= 2147483648_i64) iv = iv - 4294967296_i64
      val = real(iv, sp); ok_v = .true.
    case default
      read(u, iostat=ios) b1
      if (ios /= 0) return
      val = real(iachar(b1), sp); ok_v = .true.
    end select
  end subroutine read_one_raw

  !> Export a scene_pack_t to a standard little-endian NumPy v1.0 .npy file.
  subroutine npy_write_scene_pack(path, spk, st)
    character(len=*), intent(in) :: path
    type(scene_pack_t), intent(in) :: spk
    type(status_t), intent(out) :: st
    integer :: u, ios, cios, hlen, pad, t, f, j, i, j_src
    character(len=256) :: hdr
    character(len=1) :: hlen_le(2), le4(4)

    st = status_ok()
    if ((.not. is_safe_file_path(path)) .or. (.not. allocated(spk%data)) .or. &
        spk%nx < 1 .or. spk%ny < 1 .or. spk%nt < 1 .or. spk%nfields < 1) then
      st = status_fail(STAT_INVALID_ARG, 'npy_write: invalid scene pack or path'); return
    end if
    if (spk%nt == 1 .and. spk%nfields == 1) then
      write(hdr, '(a,i0,a,i0,a)') "{'descr': '<f4', 'fortran_order': False, 'shape': (", &
           spk%ny, ', ', spk%nx, '), }'
    else if (spk%nfields == 1) then
      write(hdr, '(a,i0,a,i0,a,i0,a)') "{'descr': '<f4', 'fortran_order': False, 'shape': (", &
           spk%nt, ', ', spk%ny, ', ', spk%nx, '), }'
    else
      write(hdr, '(a,i0,a,i0,a,i0,a,i0,a)') "{'descr': '<f4', 'fortran_order': False, 'shape': (", &
           spk%nt, ', ', spk%nfields, ', ', spk%ny, ', ', spk%nx, '), }'
    end if
    hlen = len_trim(hdr) + 1
    pad = mod(64 - mod(10 + hlen, 64), 64)
    hlen = hlen + pad
    hlen_le(1) = achar(mod(hlen, 256))
    hlen_le(2) = achar(hlen / 256)

    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         action='write', status='replace', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'npy_write: cannot open ' // trim(path)); return
    end if
    write(u, iostat=ios) achar(147), 'NUMPY', achar(1), achar(0), hlen_le, &
         trim(hdr), repeat(' ', pad), achar(10)
    do t = 1, spk%nt
      do f = 1, spk%nfields
        do j = 1, spk%ny
          j_src = spk%ny - j + 1
          do i = 1, spk%nx
            call encode_le_f32(spk%data(i, j_src, f, t), le4)
            write(u, iostat=ios) le4
            if (ios /= 0) exit
          end do
          if (ios /= 0) exit
        end do
        if (ios /= 0) exit
      end do
      if (ios /= 0) exit
    end do
    close(u, iostat=cios)
    if (ios /= 0 .or. cios /= 0) st = status_fail(STAT_IO_ERROR, 'npy_write: I/O error')
  end subroutine npy_write_scene_pack

  !> Export one frame/field of a scene_pack_t to a gridded CSV file (north row first).
  subroutine csv_write_scene_pack(path, spk, st, frame_idx, field_idx)
    character(len=*), intent(in) :: path
    type(scene_pack_t), intent(in) :: spk
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: frame_idx, field_idx
    integer :: u, ios, cios, t, f, i, j, j_src
    character(len=24) :: tok

    st = status_ok()
    if ((.not. is_safe_file_path(path)) .or. (.not. allocated(spk%data)) .or. &
        spk%nx < 1 .or. spk%ny < 1 .or. spk%nt < 1 .or. spk%nfields < 1) then
      st = status_fail(STAT_INVALID_ARG, 'csv_write: invalid scene pack or path'); return
    end if
    t = 1; f = 1
    if (present(frame_idx)) t = max(1, min(spk%nt, frame_idx))
    if (present(field_idx)) f = max(1, min(spk%nfields, field_idx))
    open(newunit=u, file=trim(path), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'csv_write: cannot open ' // trim(path)); return
    end if
    do j = 1, spk%ny
      j_src = spk%ny - j + 1
      do i = 1, spk%nx
        write(tok, '(es14.6)') spk%data(i, j_src, f, t)
        if (i < spk%nx) then
          write(u, '(a,a)', advance='no', iostat=ios) trim(adjustl(tok)), ','
        else
          write(u, '(a)', iostat=ios) trim(adjustl(tok))
        end if
        if (ios /= 0) exit
      end do
      if (ios /= 0) exit
    end do
    close(u, iostat=cios)
    if (ios /= 0 .or. cios /= 0) st = status_fail(STAT_IO_ERROR, 'csv_write: I/O error')
  end subroutine csv_write_scene_pack

  !> Export one frame/field of a scene_pack_t to an ESRI ASCII Grid (.asc) file.
  subroutine asc_write_scene_pack(path, spk, st, frame_idx, field_idx)
    character(len=*), intent(in) :: path
    type(scene_pack_t), intent(in) :: spk
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: frame_idx, field_idx
    integer :: u, ios, cios, t, f, i, j, j_src
    character(len=24) :: tok

    st = status_ok()
    if ((.not. is_safe_file_path(path)) .or. (.not. allocated(spk%data)) .or. &
        spk%nx < 1 .or. spk%ny < 1 .or. spk%nt < 1 .or. spk%nfields < 1) then
      st = status_fail(STAT_INVALID_ARG, 'asc_write: invalid scene pack or path'); return
    end if
    t = 1; f = 1
    if (present(frame_idx)) t = max(1, min(spk%nt, frame_idx))
    if (present(field_idx)) f = max(1, min(spk%nfields, field_idx))
    open(newunit=u, file=trim(path), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'asc_write: cannot open ' // trim(path)); return
    end if
    write(u, '(a,i0)', iostat=ios) 'ncols ', spk%nx
    write(u, '(a,i0)', iostat=ios) 'nrows ', spk%ny
    write(u, '(a)', iostat=ios) 'xllcorner 0.0'
    write(u, '(a)', iostat=ios) 'yllcorner 0.0'
    write(u, '(a,es14.6)', iostat=ios) 'cellsize ', spk%dx_m
    write(u, '(a,es14.6)', iostat=ios) 'NODATA_value ', spk%nodata_value
    do j = 1, spk%ny
      j_src = spk%ny - j + 1
      do i = 1, spk%nx
        write(tok, '(es14.6)') spk%data(i, j_src, f, t)
        if (i < spk%nx) then
          write(u, '(a,1x)', advance='no', iostat=ios) trim(adjustl(tok))
        else
          write(u, '(a)', iostat=ios) trim(adjustl(tok))
        end if
        if (ios /= 0) exit
      end do
      if (ios /= 0) exit
    end do
    close(u, iostat=cios)
    if (ios /= 0 .or. cios /= 0) st = status_fail(STAT_IO_ERROR, 'asc_write: I/O error')
  end subroutine asc_write_scene_pack

  !> Write a 3D ParaView-compatible Legacy VTK STRUCTURED_POINTS volume (scalar + velocity vectors).
  subroutine vtk_write_volume_3d(path, vis, ux, uy, uz, nx, ny, nz, st)
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny, nz
    real(sp), intent(in) :: vis(nx, ny, nz)
    real(dp), intent(in) :: ux(nx, ny, nz), uy(nx, ny, nz), uz(nx, ny, nz)
    type(status_t), intent(out) :: st
    integer :: u, ios, cios, i, j, k

    st = status_ok()
    if ((.not. is_safe_file_path(path)) .or. nx < 2 .or. ny < 2 .or. nz < 2) then
      st = status_fail(STAT_INVALID_ARG, 'vtk_write_volume_3d: invalid dimensions or path'); return
    end if
    open(newunit=u, file=trim(path), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'vtk_write_volume_3d: cannot open ' // trim(path)); return
    end if
    write(u, '(a)', iostat=ios) '# vtk DataFile Version 3.0'
    write(u, '(a)', iostat=ios) 'swirltran 3D fluid volume (pure Fortran 2018)'
    write(u, '(a)', iostat=ios) 'ASCII'
    write(u, '(a)', iostat=ios) 'DATASET STRUCTURED_POINTS'
    write(u, '(a,i0,1x,i0,1x,i0)', iostat=ios) 'DIMENSIONS ', nx, ny, nz
    write(u, '(a)', iostat=ios) 'ORIGIN 0.0 0.0 0.0'
    write(u, '(a)', iostat=ios) 'SPACING 1.0 1.0 1.0'
    write(u, '(a,i0)', iostat=ios) 'POINT_DATA ', int(nx, i64) * int(ny, i64) * int(nz, i64)
    write(u, '(a)', iostat=ios) 'SCALARS vis float 1'
    write(u, '(a)', iostat=ios) 'LOOKUP_TABLE default'
    do k = 1, nz
      do j = 1, ny
        do i = 1, nx
          write(u, '(es14.6)', iostat=ios) vis(i, j, k)
          if (ios /= 0) exit
        end do
        if (ios /= 0) exit
      end do
      if (ios /= 0) exit
    end do
    if (ios == 0) write(u, '(a)', iostat=ios) 'VECTORS velocity float'
    do k = 1, nz
      if (ios /= 0) exit
      do j = 1, ny
        do i = 1, nx
          write(u, '(es13.5,1x,es13.5,1x,es13.5)', iostat=ios) &
               real(ux(i, j, k), sp), real(uy(i, j, k), sp), real(uz(i, j, k), sp)
          if (ios /= 0) exit
        end do
        if (ios /= 0) exit
      end do
    end do
    close(u, iostat=cios)
    if (ios /= 0 .or. cios /= 0) st = status_fail(STAT_IO_ERROR, 'vtk_write_volume_3d: I/O error')
  end subroutine vtk_write_volume_3d

  !> Read standard Fortran unformatted sequential binary records (4-byte markers per 2D frame).
  subroutine fseq_read_to_scene_pack(path, nx, ny, nt_max, dtype_s, big_endian, spk, prov, st)
    character(len=*), intent(in) :: path, dtype_s
    integer, intent(in) :: nx, ny, nt_max
    logical, intent(in) :: big_endian
    type(scene_pack_t), intent(out) :: spk
    type(scene_prov_t), intent(out) :: prov
    type(status_t), intent(out) :: st
    integer :: u, ios, cios, elem_b, nt, t, i, j
    integer(i64) :: fsz, rec_b, expected_b, lead_m, trail_m
    character(len=1) :: b4(4), b8(8), be4(4), be8(8)
    real(sp) :: fval
    logical :: ok_f

    st = status_ok()
    call scene_prov_init_default(prov)
    if ((.not. is_safe_file_path(path)) .or. nx < 2 .or. ny < 2 .or. &
        nx > SCENE_MAX_DIM .or. ny > SCENE_MAX_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'fseq_read: invalid path or grid shape'); return
    end if
    select case (trim(dtype_s))
    case ('f32', 'float32', 'sp')
      elem_b = 4
    case ('f64', 'float64', 'dp')
      elem_b = 8
    case default
      st = status_fail(STAT_INVALID_ARG, 'fseq_read: --dtype must be f32/sp or f64/dp'); return
    end select

    expected_b = int(nx, i64) * int(ny, i64) * int(elem_b, i64)
    rec_b = expected_b + 8_i64
    open(newunit=u, file=trim(path), access='stream', form='unformatted', action='read', status='old', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'fseq_read: cannot open ' // trim(path)); return
    end if
    inquire(unit=u, size=fsz)
    if (fsz < rec_b) then
      close(u, iostat=cios)
      st = status_fail(STAT_INVALID_ARG, 'fseq_read: file smaller than one Fortran sequential record'); return
    end if
    nt = int(min(int(SCENE_MAX_FRAMES, i64), fsz / rec_b))
    if (nt_max > 0) nt = min(nt, nt_max)
    if (nt < 1 .or. int(nx, i64) * int(ny, i64) * int(nt, i64) > NC_MAX_ELEMS) then
      close(u, iostat=cios)
      st = status_fail(STAT_INVALID_ARG, 'fseq_read: frame count or element cap exceeded'); return
    end if

    call scene_init(spk, nx, ny, nt, 1, st)
    if (.not. status_is_ok(st)) then; close(u, iostat=cios); return; end if
    spk%scene_kind = 'model'
    spk%scene_id = 'fortran_seq'
    spk%title = 'Fortran Unformatted Sequential: ' // trim(path)
    spk%source_desc = 'Local Fortran unformatted sequential binary'
    spk%field_names(1) = 'fseq_field'
    spk%field_units(1) = '1'
    spk%nodata_value = NC_NODATA

    do t = 1, nt
      read(u, iostat=ios) b4
      if (ios /= 0) exit
      if (big_endian) then
        lead_m = ior(ior(shiftl(int(iachar(b4(1)), i64), 24), shiftl(int(iachar(b4(2)), i64), 16)), &
                     ior(shiftl(int(iachar(b4(3)), i64), 8), int(iachar(b4(4)), i64)))
      else
        lead_m = ior(ior(shiftl(int(iachar(b4(4)), i64), 24), shiftl(int(iachar(b4(3)), i64), 16)), &
                     ior(shiftl(int(iachar(b4(2)), i64), 8), int(iachar(b4(1)), i64)))
      end if
      if (lead_m /= expected_b) then
        ios = 1; exit
      end if
      do j = 1, ny
        do i = 1, nx
          if (elem_b == 4) then
            read(u, iostat=ios) b4
            if (ios /= 0) exit
            if (big_endian) then
              be4 = b4
            else
              be4 = [b4(4), b4(3), b4(2), b4(1)]
            end if
            call decode_be_f32(be4, fval, ok_f)
            spk%data(i, j, 1, t) = merge(fval, NC_NODATA, ok_f)
          else
            read(u, iostat=ios) b8
            if (ios /= 0) exit
            if (big_endian) then
              be8 = b8
            else
              be8 = [b8(8), b8(7), b8(6), b8(5), b8(4), b8(3), b8(2), b8(1)]
            end if
            call decode_be_f64(be8, fval, ok_f)
            spk%data(i, j, 1, t) = merge(fval, NC_NODATA, ok_f)
          end if
        end do
        if (ios /= 0) exit
      end do
      if (ios /= 0) exit
      read(u, iostat=ios) b4
      if (ios /= 0) exit
      if (big_endian) then
        trail_m = ior(ior(shiftl(int(iachar(b4(1)), i64), 24), shiftl(int(iachar(b4(2)), i64), 16)), &
                      ior(shiftl(int(iachar(b4(3)), i64), 8), int(iachar(b4(4)), i64)))
      else
        trail_m = ior(ior(shiftl(int(iachar(b4(4)), i64), 24), shiftl(int(iachar(b4(3)), i64), 16)), &
                      ior(shiftl(int(iachar(b4(2)), i64), 8), int(iachar(b4(1)), i64)))
      end if
      if (trail_m /= lead_m) then
        ios = 1; exit
      end if
    end do
    close(u, iostat=cios)
    if (ios /= 0) then
      call scene_destroy(spk)
      st = status_fail(STAT_INVALID_ARG, 'fseq_read: invalid or mismatched 4-byte Fortran record markers')
      return
    end if
    spk%payload_checksum = scene_compute_checksum(spk)
    call sha256_file(trim(path), prov%archive_sha256, st)
    if (.not. status_is_ok(st)) then; call scene_destroy(spk); return; end if
    prov%loaded = .true.
    prov%product_id = 'FORTRAN_SEQ_UNFORMATTED'
    prov%archive_object = trim(path)
    prov%n_times = nt
    do t = 1, nt
      write(prov%valid_utc(t), '(a,i4.4)') 'FSEQ-FRAME-', t
    end do
  end subroutine fseq_read_to_scene_pack

end module swirltran_netcdf
