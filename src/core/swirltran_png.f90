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
  public :: write_rgb_png, write_field_png, write_palette_sheet_png, write_studio_tui_png
  public :: is_safe_png_path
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

  !> Render a 100% pure-Fortran showcase PNG of the 2026+ swirltran Studio UI:
  !> live OKLab fluid canvas + translucent rounded-corner Command Palette modal
  !> + phosphor-styled bottom Studio Status Bar.
  subroutine write_studio_tui_png(path, field, nx, ny, theme_id, st)
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny, theme_id
    real(sp), intent(in) :: field(nx, ny)
    type(status_t), intent(out) :: st
    integer, parameter :: SC = 4, PAD = 8, BAR_H = 26
    type(palette_lut_t) :: lut
    integer, allocatable :: fld_rgb(:, :, :), img(:, :, :)
    integer :: fw, fh, img_w, img_h, x, y, k
    integer :: cx0, cy0, cw, ch, ry, pill_y
    integer :: acc(3), mid(3), dim_c(3), bg_glass(3), bg_bar(3), txt_c(3), dark_fg(3), div_c(3)
    character(len=34) :: s_names(8)
    character(len=20) :: s_tags(8)

    st = status_ok()
    if (nx < 16 .or. ny < 16) then
      st = status_fail(STAT_INVALID_ARG, 'write_studio_tui_png: grid too small')
      return
    end if
    call palette_init(lut, theme_id, st)
    if (.not. status_is_ok(st)) return

    fw = nx * SC + 2 * PAD
    fh = ny * SC + 2 * PAD
    img_w = fw
    img_h = fh + BAR_H
    allocate(fld_rgb(3, fw, fh), img(3, img_w, img_h))
    call render_field_rgb(field, nx, ny, theme_id, SC, PAD, fld_rgb, st, DISPLAY_OLED)
    if (.not. status_is_ok(st)) then
      deallocate(fld_rgb, img)
      return
    end if

    acc      = lut%rgb(:, 228)
    mid      = lut%rgb(:, 145)
    dim_c    = [130, 138, 152]
    bg_glass = [11, 13, 19]
    bg_bar   = [13, 15, 22]
    txt_c    = [230, 234, 242]
    dark_fg  = [10, 12, 16]
    div_c    = [46, 52, 64]

    img(:, :, 1:fh) = fld_rgb
    do y = fh + 1, img_h
      do x = 1, img_w
        img(:, x, y) = bg_bar
      end do
    end do
    ! Crisp top hairline on bottom Studio Status Bar.
    do x = 1, img_w
      img(:, x, fh + 1) = div_c
    end do

    ! Centered translucent rounded-corner Floating Command Palette over live fluid.
    cw = min(432, img_w - 40)
    ch = min(258, fh - 40)
    cx0 = (img_w - cw) / 2
    cy0 = (fh - ch) / 2

    ! Soft drop shadow + 87% obsidian translucent glass fill + 1px phosphor border.
    call draw_rounded_box(img, img_w, img_h, cx0 + 4, cy0 + 5, cw, ch, 8, [0, 0, 0], 0.45_sp, .false.)
    call draw_rounded_box(img, img_w, img_h, cx0, cy0, cw, ch, 8, bg_glass, 0.88_sp, .false.)
    call draw_rounded_box(img, img_w, img_h, cx0, cy0, cw, ch, 8, mid, 1.0_sp, .true.)

    ! Header row: phosphor dot + SWIRLTRAN STUDIO 1.0 + ESC badge.
    call fill_circle_rgb(img, img_w, img_h, cx0 + 18, cy0 + 16, 4, acc)
    call draw_text_5x7(img, img_w, img_h, cx0 + 28, cy0 + 12, 'SWIRLTRAN STUDIO 1.0', acc, 1)
    call draw_rounded_box(img, img_w, img_h, cx0 + cw - 44, cy0 + 9, 32, 14, 3, [28, 32, 42], 1.0_sp, .false.)
    call draw_text_5x7(img, img_w, img_h, cx0 + cw - 37, cy0 + 12, 'ESC', dim_c, 1)

    ! Tab strip: active [1 SCENES] pill + inactive [2 LOOK & OPTICS] + [3 CONTROLS].
    pill_y = cy0 + 30
    call draw_rounded_box(img, img_w, img_h, cx0 + 14, pill_y, 72, 16, 4, acc, 1.0_sp, .false.)
    call draw_text_5x7(img, img_w, img_h, cx0 + 23, pill_y + 4, '1 SCENES', dark_fg, 1)
    call draw_text_5x7(img, img_w, img_h, cx0 + 98, pill_y + 4, '2 LOOK & OPTICS', dim_c, 1)
    call draw_text_5x7(img, img_w, img_h, cx0 + 206, pill_y + 4, '3 CONTROLS', dim_c, 1)

    ! Horizontal divider beneath tabs.
    do x = cx0 + 2, cx0 + cw - 3
      img(:, x, cy0 + 52) = div_c
    end do

    ! 8 curated scenes with active glowing selection bar on X. JUPITER ZONAL JETS.
    s_names(1) = 'II.  KELVIN-HELMHOLTZ BILLOWS'
    s_tags(1)  = 'SHEAR / THERMAL'
    s_names(2) = 'IV.  RAYLEIGH-TAYLOR PLUMES'
    s_tags(2)  = 'INSTAB / P31'
    s_names(3) = 'VI.  FUJIWHARA CYCLONE MERGER'
    s_tags(3)  = 'VORTEX / P31'
    s_names(4) = 'VII. VON KARMAN VORTEX STREET'
    s_tags(4)  = 'WAKE / AMBER'
    s_names(5) = 'IX.  GULF STREAM DOUBLE-GYRE'
    s_tags(5)  = 'OCEAN / THERMAL'
    s_names(6) = 'X.   JUPITER ZONAL JETS & GRS'
    s_tags(6)  = 'PLANET / AMBER'
    s_names(7) = 'XI.  ROTATING SHALLOW WATER'
    s_tags(7)  = 'WAVES / ICE'
    s_names(8) = 'XII. LATTICE BOLTZMANN D2Q9'
    s_tags(8)  = 'KINETIC / P39'

    do k = 1, 8
      ry = cy0 + 60 + (k - 1) * 20
      if (k == 6) then
        call draw_rounded_box(img, img_w, img_h, cx0 + 10, ry - 3, cw - 20, 17, 4, acc, 1.0_sp, .false.)
        call draw_text_5x7(img, img_w, img_h, cx0 + 17, ry + 1, '>', dark_fg, 1)
        call draw_text_5x7(img, img_w, img_h, cx0 + 27, ry + 1, trim(s_names(k)), dark_fg, 1)
        call draw_text_5x7(img, img_w, img_h, cx0 + cw - 114, ry + 1, trim(s_tags(k)), dark_fg, 1)
      else
        call draw_text_5x7(img, img_w, img_h, cx0 + 27, ry + 1, trim(s_names(k)), txt_c, 1)
        call draw_text_5x7(img, img_w, img_h, cx0 + cw - 114, ry + 1, trim(s_tags(k)), dim_c, 1)
      end if
    end do

    ! Modal footer divider + key hints.
    do x = cx0 + 2, cx0 + cw - 3
      img(:, x, cy0 + ch - 26) = div_c
    end do
    call draw_text_5x7(img, img_w, img_h, cx0 + 16, cy0 + ch - 17, &
         'UP/DN SELECT  ENTER APPLY  TAB SWITCH', dim_c, 1)
    call draw_text_5x7(img, img_w, img_h, cx0 + cw - 106, cy0 + ch - 17, &
         'CLICK/ESC CLOSE', mid, 1)

    ! Bottom Studio Status Bar chrome.
    call fill_circle_rgb(img, img_w, img_h, 14, fh + 13, 4, acc)
    call draw_text_5x7(img, img_w, img_h, 24, fh + 10, 'X. JUPITER ZONAL JETS', acc, 1)
    call draw_text_5x7(img, img_w, img_h, 158, fh + 10, '|', div_c, 1)
    call draw_text_5x7(img, img_w, img_h, 168, fh + 10, 'AMBER / OLED / DRIFT', mid, 1)
    call draw_text_5x7(img, img_w, img_h, 296, fh + 10, '|', div_c, 1)
    ! Live progress gauge.
    do x = 308, 344
      img(:, x, fh + 13) = acc
      img(:, x, fh + 14) = acc
    end do
    do x = 345, 370
      img(:, x, fh + 13) = div_c
      img(:, x, fh + 14) = div_c
    end do
    call draw_text_5x7(img, img_w, img_h, img_w - 262, fh + 10, &
         'TAB MENU  <-/-> SCENE  SPACE PAUSE  ? HELP', dim_c, 1)

    call write_rgb_png(path, img, img_w, img_h, st)
    deallocate(fld_rgb, img)
  end subroutine write_studio_tui_png

  pure subroutine blend_pixel(img, w, h, x, y, col, alpha)
    integer, intent(in) :: w, h, x, y, col(3)
    integer, intent(inout) :: img(3, w, h)
    real(sp), intent(in) :: alpha
    real(sp) :: inv_a
    if (x < 1 .or. x > w .or. y < 1 .or. y > h) return
    if (alpha >= 0.999_sp) then
      img(:, x, y) = max(0, min(255, col))
    else
      inv_a = 1.0_sp - alpha
      img(:, x, y) = max(0, min(255, nint(alpha * real(col, sp) + inv_a * real(img(:, x, y), sp))))
    end if
  end subroutine blend_pixel

  pure subroutine fill_circle_rgb(img, w, h, cx, cy, rad, col)
    integer, intent(in) :: w, h, cx, cy, rad, col(3)
    integer, intent(inout) :: img(3, w, h)
    integer :: dx, dy
    do dy = -rad, rad
      do dx = -rad, rad
        if (dx * dx + dy * dy <= rad * rad) then
          call blend_pixel(img, w, h, cx + dx, cy + dy, col, 1.0_sp)
        end if
      end do
    end do
  end subroutine fill_circle_rgb

  pure subroutine draw_rounded_box(img, w, h, x0, y0, bw, bh, rad, col, alpha, border_only)
    integer, intent(in) :: w, h, x0, y0, bw, bh, rad, col(3)
    integer, intent(inout) :: img(3, w, h)
    real(sp), intent(in) :: alpha
    logical, intent(in) :: border_only
    integer :: x, y, rx, ry, cx, cy, d2, r2, rin2
    logical :: inside, on_edge

    r2 = rad * rad
    rin2 = max(0, (rad - 1) * (rad - 1))
    do y = y0, y0 + bh - 1
      ry = y - y0
      do x = x0, x0 + bw - 1
        rx = x - x0
        inside = .true.
        on_edge = (rx == 0 .or. rx == bw - 1 .or. ry == 0 .or. ry == bh - 1)
        if (rx < rad .and. ry < rad) then
          cx = rad; cy = rad
          d2 = (rx - cx) * (rx - cx) + (ry - cy) * (ry - cy)
          inside = (d2 <= r2)
          on_edge = inside .and. (d2 >= rin2)
        else if (rx >= bw - rad .and. ry < rad) then
          cx = bw - 1 - rad; cy = rad
          d2 = (rx - cx) * (rx - cx) + (ry - cy) * (ry - cy)
          inside = (d2 <= r2)
          on_edge = inside .and. (d2 >= rin2)
        else if (rx < rad .and. ry >= bh - rad) then
          cx = rad; cy = bh - 1 - rad
          d2 = (rx - cx) * (rx - cx) + (ry - cy) * (ry - cy)
          inside = (d2 <= r2)
          on_edge = inside .and. (d2 >= rin2)
        else if (rx >= bw - rad .and. ry >= bh - rad) then
          cx = bw - 1 - rad; cy = bh - 1 - rad
          d2 = (rx - cx) * (rx - cx) + (ry - cy) * (ry - cy)
          inside = (d2 <= r2)
          on_edge = inside .and. (d2 >= rin2)
        end if
        if (border_only) then
          if (on_edge) call blend_pixel(img, w, h, x, y, col, alpha)
        else if (inside) then
          call blend_pixel(img, w, h, x, y, col, alpha)
        end if
      end do
    end do
  end subroutine draw_rounded_box

  pure subroutine draw_text_5x7(img, w, h, x0, y0, txt, col, scale)
    integer, intent(in) :: w, h, x0, y0, col(3), scale
    integer, intent(inout) :: img(3, w, h)
    character(len=*), intent(in) :: txt
    integer :: i, r, c, sx, sy, bits(7), gx, gy, sc
    character(len=1) :: ch

    sc = max(1, scale)
    do i = 1, len(txt)
      ch = txt(i:i)
      bits = glyph_5x7(ch)
      gx = x0 + (i - 1) * 6 * sc
      do r = 1, 7
        do c = 0, 4
          if (btest(bits(r), 4 - c)) then
            do sy = 0, sc - 1
              gy = y0 + (r - 1) * sc + sy
              do sx = 0, sc - 1
                call blend_pixel(img, w, h, gx + c * sc + sx, gy, col, 1.0_sp)
              end do
            end do
          end if
        end do
      end do
    end do
  end subroutine draw_text_5x7

  !> Crisp 5x7 uppercase/digit/symbol pixel bitmap (5-bit rows, MSB = leftmost pixel).
  pure function glyph_5x7(ch_in) result(rows)
    character(len=1), intent(in) :: ch_in
    integer :: rows(7), ic
    character(len=1) :: ch

    ic = iachar(ch_in)
    if (ic >= iachar('a') .and. ic <= iachar('z')) then
      ch = achar(ic - 32)
    else
      ch = ch_in
    end if

    select case (ch)
    case ('A'); rows = [14, 17, 17, 31, 17, 17, 17]
    case ('B'); rows = [30, 17, 17, 30, 17, 17, 30]
    case ('C'); rows = [14, 17, 16, 16, 16, 17, 14]
    case ('D'); rows = [28, 18, 17, 17, 17, 18, 28]
    case ('E'); rows = [31, 16, 16, 30, 16, 16, 31]
    case ('F'); rows = [31, 16, 16, 30, 16, 16, 16]
    case ('G'); rows = [14, 17, 16, 23, 17, 17, 15]
    case ('H'); rows = [17, 17, 17, 31, 17, 17, 17]
    case ('I'); rows = [14,  4,  4,  4,  4,  4, 14]
    case ('J'); rows = [ 7,  2,  2,  2, 18, 18, 12]
    case ('K'); rows = [17, 18, 20, 24, 20, 18, 17]
    case ('L'); rows = [16, 16, 16, 16, 16, 16, 31]
    case ('M'); rows = [17, 27, 21, 21, 17, 17, 17]
    case ('N'); rows = [17, 25, 21, 19, 17, 17, 17]
    case ('O'); rows = [14, 17, 17, 17, 17, 17, 14]
    case ('P'); rows = [30, 17, 17, 30, 16, 16, 16]
    case ('Q'); rows = [14, 17, 17, 17, 21, 18, 13]
    case ('R'); rows = [30, 17, 17, 30, 20, 18, 17]
    case ('S'); rows = [15, 16, 16, 14,  1,  1, 30]
    case ('T'); rows = [31,  4,  4,  4,  4,  4,  4]
    case ('U'); rows = [17, 17, 17, 17, 17, 17, 14]
    case ('V'); rows = [17, 17, 17, 17, 10, 10,  4]
    case ('W'); rows = [17, 17, 17, 21, 21, 27, 17]
    case ('X'); rows = [17, 17, 10,  4, 10, 17, 17]
    case ('Y'); rows = [17, 17, 10,  4,  4,  4,  4]
    case ('Z'); rows = [31,  1,  2,  4,  8, 16, 31]
    case ('0'); rows = [14, 17, 19, 21, 25, 17, 14]
    case ('1'); rows = [ 4, 12,  4,  4,  4,  4, 14]
    case ('2'); rows = [14, 17,  1,  2,  4,  8, 31]
    case ('3'); rows = [30,  1,  1, 14,  1,  1, 30]
    case ('4'); rows = [ 2,  6, 10, 18, 31,  2,  2]
    case ('5'); rows = [31, 16, 30,  1,  1, 17, 14]
    case ('6'); rows = [14, 16, 30, 17, 17, 17, 14]
    case ('7'); rows = [31,  1,  2,  4,  8,  8,  8]
    case ('8'); rows = [14, 17, 17, 14, 17, 17, 14]
    case ('9'); rows = [14, 17, 17, 15,  1,  2, 12]
    case ('.'); rows = [ 0,  0,  0,  0,  0, 12, 12]
    case (','); rows = [ 0,  0,  0,  0,  4,  4,  8]
    case (':'); rows = [ 0,  4,  4,  0,  4,  4,  0]
    case ('-'); rows = [ 0,  0,  0, 31,  0,  0,  0]
    case ('/'); rows = [ 1,  2,  2,  4,  8,  8, 16]
    case ('|'); rows = [ 4,  4,  4,  4,  4,  4,  4]
    case ('&'); rows = [12, 18, 20,  8, 21, 18, 13]
    case ('?'); rows = [14, 17,  1,  6,  4,  0,  4]
    case ('<'); rows = [ 2,  4,  8, 16,  8,  4,  2]
    case ('>'); rows = [ 8,  4,  2,  1,  2,  4,  8]
    case ('+'); rows = [ 0,  4,  4, 31,  4,  4,  0]
    case default; rows = [0, 0, 0, 0, 0, 0, 0]
    end select
  end function glyph_5x7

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
