!> Zero-dependency PNG screenshot writer in 100% standard Fortran 2018.
!>
!> Encodes spec-compliant 8-bit RGB truecolor PNG files using hand-written
!> IEEE 802.3 CRC-32, RFC 1950 Adler-32, and RFC 1951 uncompressed deflate
!> stored blocks written via Fortran 2008 unformatted stream I/O. No zlib,
!> no libpng, no C interop.
module swirltran_png
  use swirltran_kinds, only: sp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG, STAT_IO_ERROR
  use swirltran_palette, only: palette_lut_t, palette_init, quantize_level, &
       NUM_THEMES, LUT_SIZE
  implicit none
  private

  public :: MAX_PNG_DIM
  public :: crc32_bytes, adler32_bytes
  public :: write_rgb_png, write_field_png, write_palette_sheet_png, is_safe_png_path

  integer, parameter :: MAX_PNG_DIM = 4096
  integer(i64), parameter :: M32 = 4294967295_i64       ! 0xffffffff
  integer(i64), parameter :: CRC_POLY = 3988292384_i64  ! 0xedb88320
  integer(i64), parameter :: ADLER_MOD = 65521_i64
  integer, parameter :: MAX_STORED_BLOCK = 65535

contains

  !> Compute IEEE 802.3 CRC-32 over raw byte buffer using int64 (no overflow).
  pure function crc32_bytes(bytes, n) result(crc)
    integer, intent(in) :: n
    character(len=1), intent(in) :: bytes(n)
    integer(i64) :: crc, c
    integer :: i, bit

    crc = M32
    do i = 1, n
      c = ieor(crc, int(iachar(bytes(i)), i64))
      do bit = 1, 8
        if (iand(c, 1_i64) /= 0_i64) then
          c = ieor(shiftr(c, 1), CRC_POLY)
        else
          c = shiftr(c, 1)
        end if
      end do
      crc = iand(c, M32)
    end do
    crc = ieor(crc, M32)
  end function crc32_bytes

  !> Compute RFC 1950 Adler-32 checksum over raw byte buffer.
  pure function adler32_bytes(bytes, n) result(adler)
    integer, intent(in) :: n
    character(len=1), intent(in) :: bytes(n)
    integer(i64) :: adler, s1, s2
    integer :: i

    s1 = 1_i64
    s2 = 0_i64
    do i = 1, n
      s1 = mod(s1 + int(iachar(bytes(i)), i64), ADLER_MOD)
      s2 = mod(s2 + s1, ADLER_MOD)
    end do
    adler = ior(shiftl(s2, 16), s1)
  end function adler32_bytes

  !> Reject empty, overly long, control-char, backslash, or ".." PNG paths.
  pure function is_safe_png_path(path) result(ok)
    character(len=*), intent(in) :: path
    logical :: ok
    integer :: n, i, ic

    n = len_trim(path)
    ok = (n > 0 .and. n <= 240 .and. index(path(1:n), '..') == 0 .and. &
          index(path(1:n), '\') == 0)
    if (.not. ok) return
    do i = 1, n
      ic = iachar(path(i:i))
      if (ic < 32 .or. ic == 127) then
        ok = .false.
        return
      end if
    end do
  end function is_safe_png_path

  !> Write an 8-bit RGB truecolor PNG from rgb(3, width, height) in 0..255.
  !> Row y=1 is the top row of the image.
  subroutine write_rgb_png(path, rgb, width, height, st)
    character(len=*), intent(in) :: path
    integer, intent(in) :: width, height
    integer, intent(in) :: rgb(3, width, height)
    type(status_t), intent(out) :: st
    integer :: u, ios, cios, y, x, nblocks, b, b_start, b_len, raw_len, z_len, pos
    integer(i64) :: raw_len64, z_len64, adler
    character(len=1), allocatable :: raw(:), zbuf(:)
    character(len=1) :: sig(8), ihdr(13), empty_buf(1)
    integer :: nlen_val, bfinal

    st = status_ok()
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'write_rgb_png: unsafe or empty output path')
      return
    end if
    if (width < 1 .or. height < 1 .or. width > MAX_PNG_DIM .or. height > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'write_rgb_png: dimensions out of 1..4096')
      return
    end if

    raw_len64 = int(height, i64) * (1_i64 + 3_i64 * int(width, i64))
    raw_len = int(raw_len64)
    allocate(raw(raw_len))

    ! Build uncompressed filtered scanlines (filter type 0 = None per row).
    pos = 0
    do y = 1, height
      pos = pos + 1
      raw(pos) = achar(0)
      do x = 1, width
        raw(pos + 1) = achar(max(0, min(255, rgb(1, x, y))))
        raw(pos + 2) = achar(max(0, min(255, rgb(2, x, y))))
        raw(pos + 3) = achar(max(0, min(255, rgb(3, x, y))))
        pos = pos + 3
      end do
    end do

    ! Wrap in RFC 1950 zlib stream + RFC 1951 stored deflate blocks.
    nblocks = (raw_len + MAX_STORED_BLOCK - 1) / MAX_STORED_BLOCK
    z_len64 = 2_i64 + int(nblocks, i64) * 5_i64 + raw_len64 + 4_i64
    z_len = int(z_len64)
    allocate(zbuf(z_len))

    zbuf(1) = achar(120)  ! CMF: deflate, 32K window (0x78)
    zbuf(2) = achar(1)    ! FLG: check bits for 0x7801 (divisible by 31)
    pos = 2
    b_start = 1
    do b = 1, nblocks
      b_len = min(MAX_STORED_BLOCK, raw_len - b_start + 1)
      if (b == nblocks) then
        bfinal = 1
      else
        bfinal = 0
      end if
      nlen_val = int(ieor(int(b_len, i64), 65535_i64))
      zbuf(pos + 1) = achar(bfinal)
      zbuf(pos + 2) = achar(mod(b_len, 256))
      zbuf(pos + 3) = achar(b_len / 256)
      zbuf(pos + 4) = achar(mod(nlen_val, 256))
      zbuf(pos + 5) = achar(nlen_val / 256)
      pos = pos + 5
      zbuf(pos + 1:pos + b_len) = raw(b_start:b_start + b_len - 1)
      pos = pos + b_len
      b_start = b_start + b_len
    end do

    adler = adler32_bytes(raw, raw_len)
    call put_be32(zbuf(pos + 1:pos + 4), adler)

    ! Write PNG file via Fortran 2008 stream I/O.
    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         action='write', status='replace', iostat=ios)
    if (ios /= 0) then
      deallocate(raw, zbuf)
      st = status_fail(STAT_IO_ERROR, 'write_rgb_png: failed to open ' // trim(path))
      return
    end if

    sig = [achar(137), achar(80), achar(78), achar(71), &
           achar(13), achar(10), achar(26), achar(10)]
    write(u, iostat=ios) sig

    call put_be32(ihdr(1:4), int(width, i64))
    call put_be32(ihdr(5:8), int(height, i64))
    ihdr(9)  = achar(8)  ! bit depth = 8
    ihdr(10) = achar(2)  ! color type = 2 (truecolor RGB)
    ihdr(11) = achar(0)  ! compression = deflate
    ihdr(12) = achar(0)  ! filter = adaptive
    ihdr(13) = achar(0)  ! interlace = none
    if (ios == 0) call write_chunk(u, 'IHDR', ihdr, 13, ios)
    if (ios == 0) call write_chunk(u, 'IDAT', zbuf, z_len, ios)
    empty_buf(1) = achar(0)
    if (ios == 0) call write_chunk(u, 'IEND', empty_buf, 0, ios)

    close(u, iostat=cios)
    deallocate(raw, zbuf)
    if (ios /= 0 .or. cios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'write_rgb_png: I/O error writing ' // trim(path))
    end if
  end subroutine write_rgb_png

  !> Render a normalized (nx, ny) scalar field with OKLab palette, crisp pixel
  !> scaling, subtle CRT phosphor scanline modulation, and dark faceplate bezel.
  subroutine write_field_png(path, field, nx, ny, theme_id, scale, st)
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny, theme_id, scale
    real(sp), intent(in) :: field(nx, ny)
    type(status_t), intent(out) :: st
    type(palette_lut_t) :: lut
    integer, allocatable :: img(:, :, :)
    integer :: pad, sc, img_w, img_h, i, j, sx, sy, px, py, k
    integer :: bg_col(3), frame_col(3), c(3)
    real(sp) :: scan_gain

    st = status_ok()
    if (nx < 1 .or. ny < 1 .or. nx > MAX_PNG_DIM .or. ny > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'write_field_png: invalid nx or ny')
      return
    end if
    sc = max(1, min(8, scale))
    pad = 10
    if (int(nx, i64) * int(sc, i64) + 2_i64 * int(pad, i64) > int(MAX_PNG_DIM, i64) .or. &
        int(ny, i64) * int(sc, i64) + 2_i64 * int(pad, i64) > int(MAX_PNG_DIM, i64)) then
      st = status_fail(STAT_INVALID_ARG, 'write_field_png: scaled image exceeds MAX_PNG_DIM')
      return
    end if
    img_w = nx * sc + 2 * pad
    img_h = ny * sc + 2 * pad

    call palette_init(lut, theme_id, st)
    if (.not. status_is_ok(st)) return

    allocate(img(3, img_w, img_h))
    ! Deep tinted CRT bezel background + subtle luminous hairline border.
    bg_col = max(0, lut%rgb(:, 0) / 2)
    frame_col = lut%rgb(:, 56)

    do py = 1, img_h
      do px = 1, img_w
        img(:, px, py) = bg_col
      end do
    end do

    ! Draw 1-pixel phosphor bezel border around the active screen area.
    do px = pad, img_w - pad + 1
      img(:, px, pad) = frame_col
      img(:, px, img_h - pad + 1) = frame_col
    end do
    do py = pad, img_h - pad + 1
      img(:, pad, py) = frame_col
      img(:, img_w - pad + 1, py) = frame_col
    end do

    ! Map field pixels through OKLab LUT with gentle CRT scanline shading.
    do j = 1, ny
      do i = 1, nx
        k = quantize_level(field(i, j))
        c = lut%rgb(:, k)
        do sy = 1, sc
          if (sc >= 3 .and. sy == sc) then
            scan_gain = 0.91_sp
          else
            scan_gain = 1.0_sp
          end if
          py = pad + (j - 1) * sc + sy
          do sx = 1, sc
            px = pad + (i - 1) * sc + sx
            img(:, px, py) = max(0, min(255, nint(real(c, sp) * scan_gain)))
          end do
        end do
      end do
    end do

    call write_rgb_png(path, img, img_w, img_h, st)
    deallocate(img)
  end subroutine write_field_png

  !> Render all OKLab phosphor themes as luminous horizontal bars in one PNG.
  subroutine write_palette_sheet_png(path, st)
    character(len=*), intent(in) :: path
    type(status_t), intent(out) :: st
    integer, parameter :: BAR_W = 512, BAR_H = 26, GAP = 10, PAD = 14
    integer :: img_w, img_h, tid, y0, px, py, k
    integer, allocatable :: img(:, :, :)
    type(palette_lut_t) :: lut

    st = status_ok()
    img_w = BAR_W + 2 * PAD
    img_h = NUM_THEMES * BAR_H + (NUM_THEMES - 1) * GAP + 2 * PAD
    allocate(img(3, img_w, img_h))

    ! Warm charcoal CRT faceplate background.
    img(1, :, :) = 11
    img(2, :, :) = 12
    img(3, :, :) = 11

    do tid = 1, NUM_THEMES
      call palette_init(lut, tid, st)
      if (.not. status_is_ok(st)) then
        deallocate(img)
        return
      end if
      y0 = PAD + (tid - 1) * (BAR_H + GAP)
      do py = y0, y0 + BAR_H - 1
        do px = 1, BAR_W
          k = min(LUT_SIZE - 1, ((px - 1) * (LUT_SIZE - 1)) / (BAR_W - 1))
          img(:, PAD + px, py) = lut%rgb(:, k)
        end do
      end do
      ! Crisp subtle 1-pixel frame around each ramp bar.
      do px = PAD, PAD + BAR_W + 1
        img(:, px, y0 - 1) = [36, 38, 36]
        img(:, px, y0 + BAR_H) = [36, 38, 36]
      end do
      do py = y0 - 1, y0 + BAR_H
        img(:, PAD, py) = [36, 38, 36]
        img(:, PAD + BAR_W + 1, py) = [36, 38, 36]
      end do
    end do

    call write_rgb_png(path, img, img_w, img_h, st)
    deallocate(img)
  end subroutine write_palette_sheet_png

  pure subroutine put_be32(dst, val)
    character(len=1), intent(out) :: dst(4)
    integer(i64), intent(in) :: val

    dst(1) = achar(int(iand(shiftr(val, 24), 255_i64)))
    dst(2) = achar(int(iand(shiftr(val, 16), 255_i64)))
    dst(3) = achar(int(iand(shiftr(val,  8), 255_i64)))
    dst(4) = achar(int(iand(val,             255_i64)))
  end subroutine put_be32

  subroutine write_chunk(u, ctype, payload, plen, ios)
    integer, intent(in) :: u, plen
    character(len=4), intent(in) :: ctype
    character(len=1), intent(in) :: payload(:)
    integer, intent(inout) :: ios
    character(len=1) :: len_b(4), crc_b(4)
    character(len=1), allocatable :: crc_in(:)
    integer(i64) :: crc
    integer :: i

    call put_be32(len_b, int(plen, i64))
    allocate(crc_in(4 + plen))
    do i = 1, 4
      crc_in(i) = ctype(i:i)
    end do
    if (plen > 0) then
      crc_in(5:4 + plen) = payload(1:plen)
    end if
    crc = crc32_bytes(crc_in, 4 + plen)
    call put_be32(crc_b, crc)

    write(u, iostat=ios) len_b
    if (ios == 0) write(u, iostat=ios) crc_in
    if (ios == 0) write(u, iostat=ios) crc_b
    deallocate(crc_in)
  end subroutine write_chunk

end module swirltran_png
