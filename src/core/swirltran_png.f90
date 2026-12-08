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
       NUM_THEMES, LUT_SIZE, DISPLAY_OLED, DISPLAY_CRT, NUM_DISPLAY_PROFILES, &
       display_apply_optics
  implicit none
  private

  public :: MAX_PNG_DIM, apng_writer_t
  public :: crc32_bytes, adler32_bytes
  public :: write_rgb_png, write_field_png, write_palette_sheet_png, is_safe_png_path
  public :: apng_begin, apng_add_field_frame, apng_finish, verify_png_file

  integer, parameter :: MAX_PNG_DIM = 4096
  integer(i64), parameter :: M32 = 4294967295_i64       ! 0xffffffff
  integer(i64), parameter :: CRC_POLY = 3988292384_i64  ! 0xedb88320
  integer(i64), parameter :: ADLER_MOD = 65521_i64
  integer, parameter :: MAX_STORED_BLOCK = 65535

  type :: apng_writer_t
    logical :: active = .false.
    integer :: unit_no = -1
    integer :: nx = 0
    integer :: ny = 0
    integer :: scale = 2
    integer :: img_w = 0
    integer :: img_h = 0
    integer :: fps = 20
    integer :: frame_count = 0
    integer :: seq_num = 0
    integer(i64) :: actl_pos = 0_i64
    character(len=256) :: path = ''
  end type apng_writer_t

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
          index(path(1:n), '\') == 0 .and. index(path(1:n), ':') == 0 .and. &
          index(path(1:n), '//') == 0)
    if (.not. ok) return
    do i = 1, n
      ic = iachar(path(i:i))
      if (ic < 32 .or. (ic >= 127 .and. ic <= 159)) then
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

  !> Render a normalized (nx, ny) scalar field with OKLab palette, optional
  !> display optics profile (OLED/CRT/Vector/LCD), crisp pixel scaling, and dark bezel.
  subroutine write_field_png(path, field, nx, ny, theme_id, scale, st, display_profile)
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny, theme_id, scale
    real(sp), intent(in) :: field(nx, ny)
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: display_profile
    integer, allocatable :: img(:, :, :)
    integer :: pad, sc, img_w, img_h, dprof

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
    dprof = DISPLAY_OLED
    if (present(display_profile)) then
      if (display_profile >= 1 .and. display_profile <= NUM_DISPLAY_PROFILES) then
        dprof = display_profile
      end if
    end if
    img_w = nx * sc + 2 * pad
    img_h = ny * sc + 2 * pad
    allocate(img(3, img_w, img_h))
    call render_field_rgb(field, nx, ny, theme_id, sc, pad, img, st, display_profile=dprof)
    if (status_is_ok(st)) call write_rgb_png(path, img, img_w, img_h, st)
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

  !> Build RGB frame image for a scalar field (shared by PNG and APNG writers).
  subroutine render_field_rgb(field, nx, ny, theme_id, sc, pad, img, st, display_profile)
    integer, intent(in) :: nx, ny, theme_id, sc, pad
    real(sp), intent(in) :: field(nx, ny)
    integer, intent(out) :: img(3, nx * sc + 2 * pad, ny * sc + 2 * pad)
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: display_profile
    type(palette_lut_t) :: lut
    real(sp), allocatable :: opt_f(:, :), opt_t(:, :)
    integer :: img_w, img_h, i, j, sx, sy, px, py, k, dprof
    integer :: bg_col(3), frame_col(3), c(3)
    real(sp) :: scan_gain

    img_w = nx * sc + 2 * pad
    img_h = ny * sc + 2 * pad
    call palette_init(lut, theme_id, st)
    if (.not. status_is_ok(st)) return

    dprof = DISPLAY_OLED
    if (present(display_profile)) then
      if (display_profile >= 1 .and. display_profile <= NUM_DISPLAY_PROFILES) then
        dprof = display_profile
      end if
    end if
    if (dprof /= DISPLAY_OLED) then
      allocate(opt_f(nx, ny), opt_t(nx, ny))
      call display_apply_optics(dprof, lut%is_diverging, nx, ny, field, opt_f, opt_t)
    end if

    bg_col = max(0, lut%rgb(:, 0) / 2)
    frame_col = lut%rgb(:, 56)
    do py = 1, img_h
      do px = 1, img_w
        img(:, px, py) = bg_col
      end do
    end do
    do px = pad, img_w - pad + 1
      img(:, px, pad) = frame_col
      img(:, px, img_h - pad + 1) = frame_col
    end do
    do py = pad, img_h - pad + 1
      img(:, pad, py) = frame_col
      img(:, img_w - pad + 1, py) = frame_col
    end do
    do j = 1, ny
      do i = 1, nx
        if (dprof /= DISPLAY_OLED) then
          k = quantize_level(opt_f(i, j))
        else
          k = quantize_level(field(i, j))
        end if
        c = lut%rgb(:, k)
        do sy = 1, sc
          if (dprof == DISPLAY_CRT .and. sc >= 3 .and. sy == sc) then
            scan_gain = 0.94_sp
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
    if (allocated(opt_f)) deallocate(opt_f)
    if (allocated(opt_t)) deallocate(opt_t)
  end subroutine render_field_rgb

  !> Encode an RGB image into RFC 1950 zlib + RFC 1951 stored deflate stream.
  subroutine encode_rgb_zlib(rgb, width, height, zbuf, z_len)
    integer, intent(in) :: width, height
    integer, intent(in) :: rgb(3, width, height)
    character(len=1), allocatable, intent(out) :: zbuf(:)
    integer, intent(out) :: z_len
    integer :: y, x, nblocks, b, b_start, b_len, raw_len, pos, nlen_val, bfinal
    integer(i64) :: raw_len64, z_len64, adler
    character(len=1), allocatable :: raw(:)

    raw_len64 = int(height, i64) * (1_i64 + 3_i64 * int(width, i64))
    raw_len = int(raw_len64)
    allocate(raw(raw_len))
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

    nblocks = (raw_len + MAX_STORED_BLOCK - 1) / MAX_STORED_BLOCK
    z_len64 = 2_i64 + int(nblocks, i64) * 5_i64 + raw_len64 + 4_i64
    z_len = int(z_len64)
    allocate(zbuf(z_len))
    zbuf(1) = achar(120)
    zbuf(2) = achar(1)
    pos = 2
    b_start = 1
    do b = 1, nblocks
      b_len = min(MAX_STORED_BLOCK, raw_len - b_start + 1)
      bfinal = merge(1, 0, b == nblocks)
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
    deallocate(raw)
  end subroutine encode_rgb_zlib

  !> Start streaming a zero-dependency Animated PNG (APNG) file.
  subroutine apng_begin(aw, path, nx, ny, scale, fps, st)
    type(apng_writer_t), intent(inout) :: aw
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny, scale, fps
    type(status_t), intent(out) :: st
    integer, parameter :: PAD = 8
    integer :: sc, img_w, img_h, ios, cios
    character(len=1) :: sig(8), ihdr(13), actl(8)

    if (aw%active) then
      close(aw%unit_no, iostat=cios)
      aw%active = .false.
    end if
    aw%unit_no = -1; aw%nx = 0; aw%ny = 0; aw%scale = 2
    aw%img_w = 0; aw%img_h = 0; aw%fps = 20
    aw%frame_count = 0; aw%seq_num = 0; aw%actl_pos = 0_i64
    aw%path = ''
    st = status_ok()
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'apng_begin: unsafe or empty output path')
      return
    end if
    if (nx < 1 .or. ny < 1 .or. nx > MAX_PNG_DIM .or. ny > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'apng_begin: invalid nx or ny')
      return
    end if
    sc = max(1, min(4, scale))
    img_w = nx * sc + 2 * PAD
    img_h = ny * sc + 2 * PAD
    if (img_w > MAX_PNG_DIM .or. img_h > MAX_PNG_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'apng_begin: image exceeds MAX_PNG_DIM')
      return
    end if

    open(newunit=aw%unit_no, file=trim(path), access='stream', form='unformatted', &
         action='readwrite', status='replace', iostat=ios)
    if (ios /= 0) then
      aw%unit_no = -1
      st = status_fail(STAT_IO_ERROR, 'apng_begin: cannot open ' // trim(path))
      return
    end if

    sig = [achar(137), achar(80), achar(78), achar(71), &
           achar(13), achar(10), achar(26), achar(10)]
    write(aw%unit_no, iostat=ios) sig

    call put_be32(ihdr(1:4), int(img_w, i64))
    call put_be32(ihdr(5:8), int(img_h, i64))
    ihdr(9)  = achar(8)
    ihdr(10) = achar(2)
    ihdr(11) = achar(0)
    ihdr(12) = achar(0)
    ihdr(13) = achar(0)
    if (ios == 0) call write_chunk(aw%unit_no, 'IHDR', ihdr, 13, ios)

    ! Record acTL stream offset (1-based: 8 sig + 25 IHDR = 33 -> pos 34) and write placeholder.
    inquire(unit=aw%unit_no, pos=aw%actl_pos)
    call put_be32(actl(1:4), 0_i64)  ! num_frames patched in apng_finish
    call put_be32(actl(5:8), 0_i64)  ! num_plays = 0 (infinite loop)
    if (ios == 0) call write_chunk(aw%unit_no, 'acTL', actl, 8, ios)

    if (ios /= 0) then
      close(aw%unit_no, iostat=ios)
      aw%unit_no = -1
      st = status_fail(STAT_IO_ERROR, 'apng_begin: header write error')
      return
    end if

    aw%active = .true.
    aw%nx = nx; aw%ny = ny; aw%scale = sc
    aw%img_w = img_w; aw%img_h = img_h
    aw%fps = max(1, min(60, fps))
    aw%frame_count = 0
    aw%seq_num = 0
    aw%path = trim(path)
  end subroutine apng_begin

  !> Append one rendered scalar field frame to an open APNG stream.
  subroutine apng_add_field_frame(aw, field, theme_id, st, display_profile)
    type(apng_writer_t), intent(inout) :: aw
    real(sp), intent(in) :: field(aw%nx, aw%ny)
    integer, intent(in) :: theme_id
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: display_profile
    integer, parameter :: PAD = 8
    integer, allocatable :: img(:, :, :)
    character(len=1), allocatable :: zbuf(:), fdat(:)
    character(len=1) :: fctl(26)
    integer :: z_len, ios, dprof

    st = status_ok()
    if (.not. aw%active) then
      st = status_fail(STAT_INVALID_ARG, 'apng_add_field_frame: writer not active')
      return
    end if
    dprof = DISPLAY_OLED
    if (present(display_profile)) dprof = display_profile

    allocate(img(3, aw%img_w, aw%img_h))
    call render_field_rgb(field, aw%nx, aw%ny, theme_id, aw%scale, PAD, img, st, &
         display_profile=dprof)
    if (.not. status_is_ok(st)) then
      deallocate(img)
      return
    end if
    call encode_rgb_zlib(img, aw%img_w, aw%img_h, zbuf, z_len)
    deallocate(img)

    ! Write fcTL chunk (26 bytes).
    call put_be32(fctl(1:4),   int(aw%seq_num, i64))
    call put_be32(fctl(5:8),   int(aw%img_w, i64))
    call put_be32(fctl(9:12),  int(aw%img_h, i64))
    call put_be32(fctl(13:16), 0_i64)
    call put_be32(fctl(17:20), 0_i64)
    call put_be16(fctl(21:22), 1)
    call put_be16(fctl(23:24), aw%fps)
    fctl(25) = achar(0)  ! dispose_op = NONE
    fctl(26) = achar(0)  ! blend_op = SOURCE
    aw%seq_num = aw%seq_num + 1

    ios = 0
    call write_chunk(aw%unit_no, 'fcTL', fctl, 26, ios)
    if (ios == 0) then
      if (aw%frame_count == 0) then
        call write_chunk(aw%unit_no, 'IDAT', zbuf, z_len, ios)
      else
        allocate(fdat(4 + z_len))
        call put_be32(fdat(1:4), int(aw%seq_num, i64))
        fdat(5:4 + z_len) = zbuf(1:z_len)
        aw%seq_num = aw%seq_num + 1
        call write_chunk(aw%unit_no, 'fdAT', fdat, 4 + z_len, ios)
        deallocate(fdat)
      end if
    end if
    deallocate(zbuf)

    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'apng_add_field_frame: write error')
      return
    end if
    aw%frame_count = aw%frame_count + 1
  end subroutine apng_add_field_frame

  !> Finalize APNG: write IEND, patch acTL frame count + CRC-32, and close stream.
  subroutine apng_finish(aw, st)
    type(apng_writer_t), intent(inout) :: aw
    type(status_t), intent(out) :: st
    character(len=1) :: empty_buf(1), actl(8), len_b(4), crc_b(4), crc_in(12)
    integer(i64) :: crc
    integer :: ios, cios, i

    st = status_ok()
    if (.not. aw%active) return

    if (aw%frame_count < 1) then
      close(aw%unit_no, status='delete', iostat=cios)
      aw%unit_no = -1
      aw%active = .false.
      st = status_fail(STAT_INVALID_ARG, 'apng_finish: zero frames recorded')
      return
    end if

    ios = 0
    empty_buf(1) = achar(0)
    call write_chunk(aw%unit_no, 'IEND', empty_buf, 0, ios)

    ! Patch acTL at saved stream offset with final frame_count and exact CRC-32.
    if (ios == 0) then
      call put_be32(len_b, 8_i64)
      call put_be32(actl(1:4), int(aw%frame_count, i64))
      call put_be32(actl(5:8), 0_i64)
      crc_in(1) = 'a'; crc_in(2) = 'c'; crc_in(3) = 'T'; crc_in(4) = 'L'
      do i = 1, 8
        crc_in(4 + i) = actl(i)
      end do
      crc = crc32_bytes(crc_in, 12)
      call put_be32(crc_b, crc)
      write(aw%unit_no, pos=aw%actl_pos, iostat=ios) len_b
      if (ios == 0) write(aw%unit_no, iostat=ios) crc_in
      if (ios == 0) write(aw%unit_no, iostat=ios) crc_b
    end if

    close(aw%unit_no, iostat=cios)
    aw%unit_no = -1
    aw%active = .false.
    if (ios /= 0 .or. cios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'apng_finish: I/O error finalizing ' // trim(aw%path))
    end if
  end subroutine apng_finish

  !> Pure-Fortran PNG / APNG verifier: checks 8-byte signature, every chunk's
  !> IEEE 802.3 CRC-32, IHDR dimensions, optional acTL/fcTL sequence, and IEND.
  subroutine verify_png_file(path, width, height, n_frames, st)
    character(len=*), intent(in) :: path
    integer, intent(out) :: width, height, n_frames
    type(status_t), intent(out) :: st
    integer(i64), parameter :: MAX_VERIFY_BYTES = 268435456_i64
    integer(i64), parameter :: MAX_PNG_DIM = 16384_i64
    integer :: u, ios
    integer(i64) :: fsize, pos, clen, actl_frames, fctl_count, expected_seq
    integer(i64) :: crc_got, crc_exp, seq_got, w64, h64
    character(len=1), allocatable :: raw(:)
    character(len=4) :: ctype
    logical :: saw_ihdr, saw_idat, saw_iend

    st = status_ok()
    width = 0; height = 0; n_frames = 1
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'verify_png_file: unsafe path')
      return
    end if
    fsize = -1_i64
    inquire(file=trim(path), size=fsize, iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'verify_png_file: cannot inquire file')
      return
    end if
    if (fsize < 33_i64 .or. fsize > MAX_VERIFY_BYTES) then
      st = status_fail(STAT_IO_ERROR, 'verify_png_file: truncated or oversized PNG file')
      return
    end if
    allocate(raw(fsize))
    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         action='read', status='old', iostat=ios)
    if (ios /= 0) then
      deallocate(raw)
      st = status_fail(STAT_IO_ERROR, 'verify_png_file: cannot open file')
      return
    end if
    read(u, iostat=ios) raw
    close(u)
    if (ios /= 0) then
      deallocate(raw)
      st = status_fail(STAT_IO_ERROR, 'verify_png_file: read failure')
      return
    end if

    if (iachar(raw(1)) /= 137 .or. raw(2) /= 'P' .or. raw(3) /= 'N' .or. raw(4) /= 'G' .or. &
        iachar(raw(5)) /= 13  .or. iachar(raw(6)) /= 10 .or. iachar(raw(7)) /= 26 .or. &
        iachar(raw(8)) /= 10) then
      deallocate(raw)
      st = status_fail(STAT_INVALID_ARG, 'verify_png_file: invalid PNG signature')
      return
    end if

    saw_ihdr = .false.; saw_idat = .false.; saw_iend = .false.
    actl_frames = -1_i64; fctl_count = 0_i64; expected_seq = 0_i64
    pos = 9_i64
    do while (pos + 11_i64 <= fsize)
      clen = get_be32(raw(pos:pos + 3_i64))
      if (clen < 0_i64 .or. clen > fsize - pos - 11_i64) then
        deallocate(raw)
        st = status_fail(STAT_INVALID_ARG, 'verify_png_file: truncated chunk')
        return
      end if
      ctype = raw(pos + 4_i64) // raw(pos + 5_i64) // raw(pos + 6_i64) // raw(pos + 7_i64)
      crc_exp = crc32_bytes(raw(pos + 4_i64:pos + 7_i64 + clen), int(4_i64 + clen))
      crc_got = get_be32(raw(pos + 8_i64 + clen:pos + 11_i64 + clen))
      if (crc_got /= crc_exp) then
        deallocate(raw)
        st = status_fail(STAT_INVALID_ARG, 'verify_png_file: CRC-32 mismatch on ' // safe_chunk_tag(ctype))
        return
      end if

      if (.not. saw_ihdr .and. ctype /= 'IHDR') then
        deallocate(raw); st = status_fail(STAT_INVALID_ARG, 'verify_png_file: IHDR must be first chunk'); return
      end if
      if (ctype == 'IHDR') then
        if (saw_ihdr .or. clen /= 13_i64) then
          deallocate(raw); st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad or duplicate IHDR'); return
        end if
        w64 = get_be32(raw(pos + 8_i64:pos + 11_i64))
        h64 = get_be32(raw(pos + 12_i64:pos + 15_i64))
        if (w64 < 1_i64 .or. w64 > MAX_PNG_DIM .or. h64 < 1_i64 .or. h64 > MAX_PNG_DIM) then
          deallocate(raw); st = status_fail(STAT_INVALID_ARG, 'verify_png_file: invalid IHDR dims'); return
        end if
        width  = int(w64)
        height = int(h64)
        saw_ihdr = .true.
      else if (ctype == 'acTL') then
        if (clen /= 8_i64 .or. actl_frames >= 0_i64 .or. saw_idat) then
          deallocate(raw); st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad acTL placement/len'); return
        end if
        actl_frames = get_be32(raw(pos + 8_i64:pos + 11_i64))
      else if (ctype == 'fcTL') then
        if (clen /= 26_i64 .or. actl_frames < 0_i64) then
          deallocate(raw); st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad fcTL'); return
        end if
        seq_got = get_be32(raw(pos + 8_i64:pos + 11_i64))
        if (seq_got /= expected_seq) then
          deallocate(raw); st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad fcTL seq'); return
        end if
        expected_seq = expected_seq + 1_i64
        fctl_count = fctl_count + 1_i64
      else if (ctype == 'fdAT') then
        if (clen < 5_i64 .or. actl_frames < 0_i64 .or. .not. saw_idat) then
          deallocate(raw); st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad fdAT placement/len'); return
        end if
        seq_got = get_be32(raw(pos + 8_i64:pos + 11_i64))
        if (seq_got /= expected_seq) then
          deallocate(raw); st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad fdAT seq'); return
        end if
        expected_seq = expected_seq + 1_i64
      else if (ctype == 'IDAT') then
        saw_idat = .true.
      else if (ctype == 'IEND') then
        if (clen /= 0_i64 .or. pos + 11_i64 /= fsize) then
          deallocate(raw); st = status_fail(STAT_INVALID_ARG, 'verify_png_file: bad IEND len or trailing bytes'); return
        end if
        saw_iend = .true.
        exit
      end if
      pos = pos + 12_i64 + clen
    end do
    deallocate(raw)

    if (.not. (saw_ihdr .and. saw_idat .and. saw_iend)) then
      st = status_fail(STAT_INVALID_ARG, 'verify_png_file: missing required IHDR/IDAT/IEND')
      return
    end if
    if (actl_frames >= 0_i64) then
      if (actl_frames /= fctl_count .or. actl_frames < 1_i64 .or. actl_frames > 1000000_i64) then
        st = status_fail(STAT_INVALID_ARG, 'verify_png_file: acTL/fcTL frame count mismatch')
        return
      end if
      n_frames = int(actl_frames)
    else
      n_frames = 1
    end if
  end subroutine verify_png_file

  pure function safe_chunk_tag(tag) result(out)
    character(len=4), intent(in) :: tag
    character(len=4) :: out
    integer :: i, ic
    do i = 1, 4
      ic = iachar(tag(i:i))
      if (ic >= 32 .and. ic <= 126) then
        out(i:i) = tag(i:i)
      else
        out(i:i) = '?'
      end if
    end do
  end function safe_chunk_tag

  pure subroutine put_be16(dst, val)
    character(len=1), intent(out) :: dst(2)
    integer, intent(in) :: val
    dst(1) = achar(iand(shiftr(val, 8), 255))
    dst(2) = achar(iand(val, 255))
  end subroutine put_be16

  pure function get_be32(src) result(val)
    character(len=1), intent(in) :: src(4)
    integer(i64) :: val
    val = ior(ior(shiftl(int(iachar(src(1)), i64), 24), &
                  shiftl(int(iachar(src(2)), i64), 16)), &
              ior(shiftl(int(iachar(src(3)), i64),  8), &
                  int(iachar(src(4)), i64)))
  end function get_be32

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
