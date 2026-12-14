!> Wave 30 pure-Fortran 2018 inline terminal graphics & high-density glyph backends.
!>
!> Zero C libraries, zero external tools: encodes real pixel buffers directly into:
!>   - GFX_KITTY   : Kitty Graphics Protocol (chunked Base64 compressed PNG f=100,i=1,q=2)
!>   - GFX_SIXEL   : DEC Sixel graphics (232-color palette + 6-row RLE !count bands)
!>   - GFX_SEXTANT : Unicode 13 Legacy Computing Sextants (2x3 = 6 subpixels/cell)
!>   - GFX_BRAILLE : Unicode Braille vector/oscilloscope filaments (2x4 = 8 dots/cell)
!>   - GFX_HALF    : Standard Unicode half-block U+2580 (default handled by swirltran_render)
module swirltran_gfx
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG
  use swirltran_palette, only: palette_lut_t, LUT_SIZE, bayer4_dither, rgb_to_256_xterm
  use swirltran_png, only: encode_rgb_png_bytes
  use swirltran_ansi, only: MODE_PLAIN, MODE_256, MODE_TRUE, &
       sync_start, sync_end, reset_seq, cursor_home
  implicit none
  private

  public :: GFX_HALF, GFX_SEXTANT, GFX_BRAILLE, GFX_SIXEL, GFX_KITTY, NUM_GFX_PROTOCOLS
  public :: gfx_protocol_from_name, gfx_protocol_name, gfx_detect_protocol
  public :: gfx_base64_encode
  public :: gfx_build_kitty_png, gfx_build_sixel
  public :: gfx_build_sextant_frame, gfx_build_braille_frame
  public :: gfx_write_bytes

  integer, parameter :: GFX_HALF          = 1
  integer, parameter :: GFX_SEXTANT       = 2
  integer, parameter :: GFX_BRAILLE       = 3
  integer, parameter :: GFX_SIXEL         = 4
  integer, parameter :: GFX_KITTY         = 5
  integer, parameter :: NUM_GFX_PROTOCOLS = 5

  character(len=1), parameter :: ESC = achar(27)
  character(len=64), parameter :: B64_TAB = &
       'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/'

contains

  pure function gfx_protocol_name(proto) result(name)
    integer, intent(in) :: proto
    character(len=12) :: name
    select case (proto)
    case (GFX_HALF);    name = 'half'
    case (GFX_SEXTANT); name = 'sextant'
    case (GFX_BRAILLE); name = 'braille'
    case (GFX_SIXEL);   name = 'sixel'
    case (GFX_KITTY);   name = 'kitty'
    case default;       name = 'half'
    end select
  end function gfx_protocol_name

  pure subroutine gfx_protocol_from_name(name, proto, st)
    character(len=*), intent(in) :: name
    integer, intent(out) :: proto
    type(status_t), intent(out) :: st
    character(len=24) :: low
    integer :: i, ic

    low = ''
    do i = 1, min(len_trim(name), len(low))
      ic = iachar(name(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else if (ic >= 32 .and. ic <= 126) then
        low(i:i) = name(i:i)
      else
        low(i:i) = '?'
      end if
    end do

    st = status_ok()
    select case (trim(low))
    case ('half', 'blocks', 'default')
      proto = GFX_HALF
    case ('sextant', 'sextants', '2x3')
      proto = GFX_SEXTANT
    case ('braille', 'dots', '2x4', 'scope')
      proto = GFX_BRAILLE
    case ('sixel', 'dec')
      proto = GFX_SIXEL
    case ('kitty', 'ghostty', 'pixel', 'pixels')
      proto = GFX_KITTY
    case default
      proto = GFX_HALF
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown --gfx protocol: ' // trim(low) // &
           ' (valid: auto, half, sextant, braille, sixel, kitty)')
    end select
  end subroutine gfx_protocol_from_name

  !> Detect best supported inline graphics protocol from terminal environment variables.
  function gfx_detect_protocol() result(proto)
    integer :: proto
    character(len=128) :: val
    integer :: n

    proto = GFX_HALF
    call get_environment_variable('NO_COLOR', val, length=n)
    if (n > 0) return

    call get_environment_variable('KITTY_WINDOW_ID', val, length=n)
    if (n > 0) then; proto = GFX_KITTY; return; end if
    call get_environment_variable('GHOSTTY_RESOURCES_DIR', val, length=n)
    if (n > 0) then; proto = GFX_KITTY; return; end if
    call get_environment_variable('WEZTERM_PANE', val, length=n)
    if (n > 0) then; proto = GFX_KITTY; return; end if

    call get_environment_variable('WT_SESSION', val, length=n)
    if (n > 0) then; proto = GFX_SIXEL; return; end if
    call get_environment_variable('FOOT_PID', val, length=n)
    if (n > 0) then; proto = GFX_SIXEL; return; end if
    call get_environment_variable('ITERM_SESSION_ID', val, length=n)
    if (n > 0) then; proto = GFX_SIXEL; return; end if
  end function gfx_detect_protocol

  !> Pure-Fortran RFC 4648 Base64 encoder.
  pure subroutine gfx_base64_encode(src, n, dst, out_len)
    integer, intent(in) :: n
    character(len=1), intent(in) :: src(n)
    character(len=:), allocatable, intent(out) :: dst
    integer, intent(out) :: out_len
    integer :: i, p, b0, b1, b2, rem

    if (n <= 0) then
      out_len = 0
      allocate(character(len=0) :: dst)
      return
    end if
    out_len = ((n + 2) / 3) * 4
    allocate(character(len=out_len) :: dst)
    p = 0
    i = 1
    do while (i <= n)
      rem = n - i + 1
      b0 = iachar(src(i))
      if (rem >= 3) then
        b1 = iachar(src(i + 1))
        b2 = iachar(src(i + 2))
        dst(p + 1:p + 1) = B64_TAB(shiftr(b0, 2) + 1:shiftr(b0, 2) + 1)
        dst(p + 2:p + 2) = B64_TAB(ior(shiftl(iand(b0, 3), 4), shiftr(b1, 4)) + 1 : &
                                   ior(shiftl(iand(b0, 3), 4), shiftr(b1, 4)) + 1)
        dst(p + 3:p + 3) = B64_TAB(ior(shiftl(iand(b1, 15), 2), shiftr(b2, 6)) + 1 : &
                                   ior(shiftl(iand(b1, 15), 2), shiftr(b2, 6)) + 1)
        dst(p + 4:p + 4) = B64_TAB(iand(b2, 63) + 1:iand(b2, 63) + 1)
        i = i + 3
      else if (rem == 2) then
        b1 = iachar(src(i + 1))
        dst(p + 1:p + 1) = B64_TAB(shiftr(b0, 2) + 1:shiftr(b0, 2) + 1)
        dst(p + 2:p + 2) = B64_TAB(ior(shiftl(iand(b0, 3), 4), shiftr(b1, 4)) + 1 : &
                                   ior(shiftl(iand(b0, 3), 4), shiftr(b1, 4)) + 1)
        dst(p + 3:p + 3) = B64_TAB(shiftl(iand(b1, 15), 2) + 1:shiftl(iand(b1, 15), 2) + 1)
        dst(p + 4:p + 4) = '='
        i = i + 2
      else
        dst(p + 1:p + 1) = B64_TAB(shiftr(b0, 2) + 1:shiftr(b0, 2) + 1)
        dst(p + 2:p + 2) = B64_TAB(shiftl(iand(b0, 3), 4) + 1:shiftl(iand(b0, 3), 4) + 1)
        dst(p + 3:p + 3) = '='
        dst(p + 4:p + 4) = '='
        i = i + 1
      end if
      p = p + 4
    end do
  end subroutine gfx_base64_encode

  !> Build a Kitty Graphics Protocol frame (compressed PNG f=100, replace image i=1, quiet q=2).
  subroutine gfx_build_kitty_png(rgb, w, h, buf, out_len, st, use_sync)
    integer, intent(in) :: w, h
    integer, intent(in) :: rgb(3, w, h)
    character(len=:), allocatable, intent(out) :: buf
    integer, intent(out) :: out_len
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: use_sync
    character(len=1), allocatable :: png_b(:)
    character(len=:), allocatable :: b64
    integer :: png_n, b64_n, nchunks, cap, pos, off, clen, m_flag
    integer, parameter :: CHUNK_SZ = 4096
    logical :: do_sync

    do_sync = .true.
    if (present(use_sync)) do_sync = use_sync
    out_len = 0
    call encode_rgb_png_bytes(rgb, w, h, png_b, png_n, st)
    if (.not. status_is_ok(st)) then
      allocate(character(len=0) :: buf)
      return
    end if
    call gfx_base64_encode(png_b, png_n, b64, b64_n)
    deallocate(png_b)

    nchunks = max(1, (b64_n + CHUNK_SZ - 1) / CHUNK_SZ)
    cap = b64_n + nchunks * 48 + 64
    allocate(character(len=cap) :: buf)
    pos = 0
    if (do_sync) call put_s(buf, pos, sync_start())
    call put_s(buf, pos, cursor_home())

    off = 1
    do while (off <= b64_n)
      clen = min(CHUNK_SZ, b64_n - off + 1)
      m_flag = merge(1, 0, off + clen <= b64_n)
      if (off == 1) then
        call put_s(buf, pos, ESC // '_Ga=T,f=100,i=1,p=1,q=2,m=')
      else
        call put_s(buf, pos, ESC // '_Gm=')
      end if
      call put_s(buf, pos, merge('1;', '0;', m_flag == 1))
      call put_s(buf, pos, b64(off:off + clen - 1))
      call put_s(buf, pos, ESC // '\')
      off = off + clen
    end do

    if (do_sync) call put_s(buf, pos, sync_end())
    out_len = pos
    deallocate(b64)
  end subroutine gfx_build_kitty_png

  !> Build a DEC Sixel graphics frame (216-color 6x6x6 RGB cube + 16 greys, Bayer dither + RLE).
  subroutine gfx_build_sixel(rgb, w, h, buf, out_len, st, use_sync)
    integer, intent(in) :: w, h
    integer, intent(in) :: rgb(3, w, h)
    character(len=:), allocatable, intent(out) :: buf
    integer, intent(out) :: out_len
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: use_sync
    integer, parameter :: N_COL = 232
    integer, allocatable :: qidx(:, :)
    logical :: used(0:N_COL - 1), band_used(0:N_COL - 1)
    integer :: x, y, by, dy, yy, r, g, b, ir, ig, ib, idx, c, mask, prev_m, run_len
    integer :: cap, pos, rv, gv, bv, d_off, lum
    logical :: do_sync, first_col

    st = status_ok()
    out_len = 0
    if (w < 1 .or. h < 1 .or. w > 4096 .or. h > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'gfx_build_sixel: invalid dimensions')
      allocate(character(len=0) :: buf)
      return
    end if
    do_sync = .true.
    if (present(use_sync)) do_sync = use_sync

    allocate(qidx(w, h))
    used = .false.
    do y = 1, h
      do x = 1, w
        d_off = nint(bayer4_dither(x, y) * 32.0_sp)
        r = max(0, min(255, rgb(1, x, y) + d_off))
        g = max(0, min(255, rgb(2, x, y) + d_off))
        b = max(0, min(255, rgb(3, x, y) + d_off))
        if (abs(r - g) <= 10 .and. abs(g - b) <= 10 .and. abs(r - b) <= 10) then
          lum = (r + g + b) / 3
          idx = 216 + max(0, min(15, (lum * 15 + 127) / 255))
        else
          ir = max(0, min(5, (r * 5 + 127) / 255))
          ig = max(0, min(5, (g * 5 + 127) / 255))
          ib = max(0, min(5, (b * 5 + 127) / 255))
          idx = 36 * ir + 6 * ig + ib
        end if
        qidx(x, y) = idx
        used(idx) = .true.
      end do
    end do

    ! Worst-case buffer estimate: palette header + active colors per band.
    cap = 64 + N_COL * 20 + ((h + 5) / 6) * (w * 3 + N_COL * 8) + 64
    allocate(character(len=cap) :: buf)
    pos = 0
    if (do_sync) call put_s(buf, pos, sync_start())
    call put_s(buf, pos, cursor_home())
    call put_s(buf, pos, ESC // 'P0;1;0q"1;1;')
    call put_u(buf, pos, w); call put_s(buf, pos, ';'); call put_u(buf, pos, h)

    ! Define only used color registers (RGB 0..100%).
    do c = 0, N_COL - 1
      if (.not. used(c)) cycle
      if (c < 216) then
        ir = c / 36
        ig = mod(c / 6, 6)
        ib = mod(c, 6)
        rv = ir * 20; gv = ig * 20; bv = ib * 20
      else
        rv = ((c - 216) * 100 + 7) / 15
        gv = rv; bv = rv
      end if
      call put_s(buf, pos, '#'); call put_u(buf, pos, c)
      call put_s(buf, pos, ';2;'); call put_u(buf, pos, rv)
      call put_s(buf, pos, ';'); call put_u(buf, pos, gv)
      call put_s(buf, pos, ';'); call put_u(buf, pos, bv)
    end do

    ! Emit 6-row Sixel bands with !count RLE compression.
    do by = 1, h, 6
      band_used = .false.
      do dy = 0, 5
        yy = by + dy
        if (yy > h) exit
        do x = 1, w
          band_used(qidx(x, yy)) = .true.
        end do
      end do
      first_col = .true.
      do c = 0, N_COL - 1
        if (.not. band_used(c)) cycle
        if (.not. first_col) call put_s(buf, pos, '$')
        first_col = .false.
        call put_s(buf, pos, '#'); call put_u(buf, pos, c)
        prev_m = -1; run_len = 0
        do x = 1, w
          mask = 0
          do dy = 0, 5
            yy = by + dy
            if (yy <= h) then
              if (qidx(x, yy) == c) mask = ior(mask, shiftl(1, dy))
            end if
          end do
          if (mask == prev_m) then
            run_len = run_len + 1
          else
            if (run_len > 0) call emit_sixel_run(buf, pos, prev_m, run_len)
            prev_m = mask; run_len = 1
          end if
        end do
        if (run_len > 0 .and. prev_m /= 0) call emit_sixel_run(buf, pos, prev_m, run_len)
      end do
      if (by + 6 <= h) call put_s(buf, pos, '-')
    end do

    call put_s(buf, pos, ESC // '\')
    if (do_sync) call put_s(buf, pos, sync_end())
    out_len = pos
    deallocate(qidx)
  end subroutine gfx_build_sixel

  !> Build a Unicode 13 Sextant (2x3 = 6 subpixels/cell) frame from RGB(3, w, h).
  !> Optimal 2-color luminance partition per 2x3 cell doubles horizontal and adds 1.5x vertical detail.
  subroutine gfx_build_sextant_frame(rgb, w, h, mode, buf, out_len, st, use_sync)
    integer, intent(in) :: w, h, mode
    integer, intent(in) :: rgb(3, w, h)
    character(len=:), allocatable, intent(out) :: buf
    integer, intent(out) :: out_len
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: use_sync
    integer :: ncols, nrows, col, row, x0, y0, sx, sy, bit_i, mask
    integer :: px(3, 6), fg(3), bg(3), cur_fg(3), cur_bg(3), n_hi, n_lo
    integer :: lum(6), l_min, l_max, thresh, cap, pos, fg256, bg256, cur_fg256, cur_bg256
    logical :: do_sync
    character(len=4) :: glyph
    integer :: glen

    st = status_ok()
    out_len = 0
    if (w < 2 .or. h < 3 .or. w > 4096 .or. h > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'gfx_build_sextant_frame: requires w >= 2 and h >= 3')
      allocate(character(len=0) :: buf)
      return
    end if
    do_sync = .true.
    if (present(use_sync)) do_sync = use_sync
    ncols = w / 2
    nrows = h / 3
    cap = 64 + nrows * (ncols * 44 + 16) + 64
    allocate(character(len=cap) :: buf)
    pos = 0
    if (mode /= MODE_PLAIN) then
      if (do_sync) call put_s(buf, pos, sync_start())
      call put_s(buf, pos, cursor_home())
    end if

    cur_fg = -1; cur_bg = -1
    cur_fg256 = -1; cur_bg256 = -1
    do row = 1, nrows
      y0 = (row - 1) * 3 + 1
      do col = 1, ncols
        x0 = (col - 1) * 2 + 1
        bit_i = 0; l_min = 999999; l_max = -1
        do sy = 0, 2
          do sx = 0, 1
            bit_i = bit_i + 1
            px(:, bit_i) = max(0, min(255, rgb(:, x0 + sx, y0 + sy)))
            lum(bit_i) = 54 * px(1, bit_i) + 183 * px(2, bit_i) + 19 * px(3, bit_i)
            if (lum(bit_i) < l_min) l_min = lum(bit_i)
            if (lum(bit_i) > l_max) l_max = lum(bit_i)
          end do
        end do
        thresh = (l_min + l_max + 1) / 2
        fg = 0; bg = 0; n_hi = 0; n_lo = 0; mask = 0
        do bit_i = 1, 6
          if (lum(bit_i) >= thresh .and. l_max > l_min) then
            mask = ior(mask, shiftl(1, bit_i - 1))
            fg = fg + px(:, bit_i)
            n_hi = n_hi + 1
          else
            bg = bg + px(:, bit_i)
            n_lo = n_lo + 1
          end if
        end do
        if (n_hi > 0) fg = fg / n_hi
        if (n_lo > 0) bg = bg / n_lo
        if (n_hi == 0) fg = bg
        if (n_lo == 0) bg = fg

        if (mode == MODE_PLAIN) then
          call put_s(buf, pos, merge('#', ' ', (l_min + l_max) > 32768))
        else
          call sextant_utf8(mask, glyph, glen)
          if (mask == 63) then
            bg = fg; glyph(1:1) = ' '; glen = 1
          else if (mask == 0) then
            glyph(1:1) = ' '; glen = 1
          end if
          if (mode == MODE_256) then
            fg256 = rgb_to_256_xterm(fg); bg256 = rgb_to_256_xterm(bg)
            if (fg256 /= cur_fg256 .or. bg256 /= cur_bg256) then
              call put_s(buf, pos, ESC // '[38;5;'); call put_u(buf, pos, fg256)
              call put_s(buf, pos, ';48;5;'); call put_u(buf, pos, bg256); call put_s(buf, pos, 'm')
              cur_fg256 = fg256; cur_bg256 = bg256
            end if
          else
            if (any(fg /= cur_fg) .or. any(bg /= cur_bg)) then
              call put_s(buf, pos, ESC // '[38;2;')
              call put_u(buf, pos, fg(1)); call put_s(buf, pos, ';')
              call put_u(buf, pos, fg(2)); call put_s(buf, pos, ';')
              call put_u(buf, pos, fg(3)); call put_s(buf, pos, ';48;2;')
              call put_u(buf, pos, bg(1)); call put_s(buf, pos, ';')
              call put_u(buf, pos, bg(2)); call put_s(buf, pos, ';')
              call put_u(buf, pos, bg(3)); call put_s(buf, pos, 'm')
              cur_fg = fg; cur_bg = bg
            end if
          end if
          call put_s(buf, pos, glyph(1:glen))
        end if
      end do
      if (mode /= MODE_PLAIN) then
        call put_s(buf, pos, reset_seq(mode))
        cur_fg = -1; cur_bg = -1; cur_fg256 = -1; cur_bg256 = -1
      end if
      if (row < nrows) call put_s(buf, pos, achar(10))
    end do
    if (mode /= MODE_PLAIN .and. do_sync) call put_s(buf, pos, sync_end())
    out_len = pos
  end subroutine gfx_build_sextant_frame

  !> Build a Unicode Braille (2x4 = 8 dots/cell) high-resolution oscilloscope/filament frame.
  subroutine gfx_build_braille_frame(field, w, h, lut, mode, buf, out_len, st, threshold, use_sync)
    integer, intent(in) :: w, h, mode
    real(sp), intent(in) :: field(w, h)
    type(palette_lut_t), intent(in) :: lut
    character(len=:), allocatable, intent(out) :: buf
    integer, intent(out) :: out_len
    type(status_t), intent(out) :: st
    real(sp), intent(in), optional :: threshold
    logical, intent(in), optional :: use_sync
    integer, parameter :: DOT_BITS(0:1, 0:3) = reshape([1, 8, 2, 16, 4, 32, 64, 128], [2, 4])
    integer :: ncols, nrows, col, row, x0, y0, sx, sy, mask, k_peak, cp, cap, pos
    integer :: cur_fg(3), fg(3), fg256, cur_fg256
    real(sp) :: thr, v, vmax
    character(len=3) :: br_u8
    logical :: do_sync

    st = status_ok()
    out_len = 0
    if (w < 2 .or. h < 4 .or. w > 4096 .or. h > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'gfx_build_braille_frame: requires w >= 2 and h >= 4')
      allocate(character(len=0) :: buf)
      return
    end if
    thr = 0.22_sp
    if (present(threshold)) then
      if (ieee_is_finite(threshold)) thr = max(0.02_sp, min(0.95_sp, threshold))
    end if
    do_sync = .true.
    if (present(use_sync)) do_sync = use_sync

    ncols = w / 2
    nrows = h / 4
    cap = 64 + nrows * (ncols * 28 + 16) + 64
    allocate(character(len=cap) :: buf)
    pos = 0
    if (mode /= MODE_PLAIN) then
      if (do_sync) call put_s(buf, pos, sync_start())
      call put_s(buf, pos, cursor_home())
      call put_s(buf, pos, ESC // '[48;2;0;0;0m')
    end if
    cur_fg = -1; cur_fg256 = -1

    do row = 1, nrows
      y0 = (row - 1) * 4 + 1
      do col = 1, ncols
        x0 = (col - 1) * 2 + 1
        mask = 0; vmax = 0.0_sp
        do sy = 0, 3
          do sx = 0, 1
            v = 0.0_sp
            if (ieee_is_finite(field(x0 + sx, y0 + sy))) v = max(0.0_sp, min(1.0_sp, field(x0 + sx, y0 + sy)))
            if (v > vmax) vmax = v
            if (v >= thr) mask = ior(mask, DOT_BITS(sx, sy))
          end do
        end do
        if (mode == MODE_PLAIN) then
          call put_s(buf, pos, merge('*', ' ', mask /= 0))
        else if (mask == 0) then
          call put_s(buf, pos, ' ')
        else
          k_peak = max(0, min(LUT_SIZE - 1, nint(vmax * real(LUT_SIZE - 1, sp))))
          fg = lut%rgb(:, k_peak)
          if (mode == MODE_256) then
            fg256 = lut%idx256(k_peak)
            if (fg256 /= cur_fg256) then
              call put_s(buf, pos, ESC // '[38;5;'); call put_u(buf, pos, fg256); call put_s(buf, pos, 'm')
              cur_fg256 = fg256
            end if
          else
            if (any(fg /= cur_fg)) then
              call put_s(buf, pos, ESC // '[38;2;')
              call put_u(buf, pos, fg(1)); call put_s(buf, pos, ';')
              call put_u(buf, pos, fg(2)); call put_s(buf, pos, ';')
              call put_u(buf, pos, fg(3)); call put_s(buf, pos, 'm')
              cur_fg = fg
            end if
          end if
          cp = 10240 + mask  ! U+2800 + mask
          br_u8(1:1) = achar(224 + shiftr(cp, 12))
          br_u8(2:2) = achar(128 + iand(shiftr(cp, 6), 63))
          br_u8(3:3) = achar(128 + iand(cp, 63))
          call put_s(buf, pos, br_u8)
        end if
      end do
      if (row < nrows) call put_s(buf, pos, achar(10))
    end do
    if (mode /= MODE_PLAIN) then
      call put_s(buf, pos, reset_seq(mode))
      if (do_sync) call put_s(buf, pos, sync_end())
    end if
    out_len = pos
  end subroutine gfx_build_braille_frame

  !> Write an assembled graphics byte stream in one un-split write + flush.
  subroutine gfx_write_bytes(buf, n, unit_no, st)
    character(len=*), intent(in) :: buf
    integer, intent(in) :: n, unit_no
    type(status_t), intent(out) :: st
    integer :: ios
    st = status_ok()
    if (n <= 0) return
    write(unit_no, '(a)', advance='no', iostat=ios) buf(1:n)
    if (ios == 0) flush(unit_no, iostat=ios)
    if (ios /= 0) st = status_fail(STAT_INVALID_ARG, 'gfx_write_bytes: output write failed')
  end subroutine gfx_write_bytes

  !> Map 6-bit mask (0..63) to exact Unicode 13 Sextant UTF-8 glyph.
  pure subroutine sextant_utf8(mask, glyph, glen)
    integer, intent(in) :: mask
    character(len=4), intent(out) :: glyph
    integer, intent(out) :: glen
    integer :: idx, cp

    glyph = '    '
    if (mask <= 0 .or. mask >= 63) then
      glyph(1:1) = ' '; glen = 1
    else if (mask == 21) then
      ! U+258C LEFT HALF BLOCK (E2 96 8C)
      glyph(1:1) = achar(226); glyph(2:2) = achar(150); glyph(3:3) = achar(140); glen = 3
    else if (mask == 42) then
      ! U+2590 RIGHT HALF BLOCK (E2 96 90)
      glyph(1:1) = achar(226); glyph(2:2) = achar(150); glyph(3:3) = achar(144); glen = 3
    else
      idx = mask - 1
      if (mask > 21) idx = idx - 1
      if (mask > 42) idx = idx - 1
      cp = 129792 + idx  ! U+1FB00 + idx
      glyph(1:1) = achar(240 + shiftr(cp, 18))
      glyph(2:2) = achar(128 + iand(shiftr(cp, 12), 63))
      glyph(3:3) = achar(128 + iand(shiftr(cp, 6), 63))
      glyph(4:4) = achar(128 + iand(cp, 63))
      glen = 4
    end if
  end subroutine sextant_utf8

  pure subroutine emit_sixel_run(buf, pos, mask, rlen)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    integer, intent(in) :: mask, rlen
    character(len=1) :: ch
    integer :: k
    ch = achar(63 + mask)
    if (rlen >= 4) then
      call put_s(buf, pos, '!'); call put_u(buf, pos, rlen); call put_s(buf, pos, ch)
    else
      do k = 1, rlen
        call put_s(buf, pos, ch)
      end do
    end if
  end subroutine emit_sixel_run

  pure subroutine put_s(buf, pos, s)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    character(len=*), intent(in) :: s
    integer :: n
    n = len(s)
    if (n <= 0 .or. pos + n > len(buf)) return
    buf(pos + 1:pos + n) = s
    pos = pos + n
  end subroutine put_s

  pure subroutine put_u(buf, pos, val)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    integer, intent(in) :: val
    character(len=12) :: d
    integer :: v, n, k
    v = max(0, val)
    if (v == 0) then; call put_s(buf, pos, '0'); return; end if
    n = 0
    do while (v > 0)
      n = n + 1; d(n:n) = achar(iachar('0') + mod(v, 10)); v = v / 10
    end do
    do k = n, 1, -1
      call put_s(buf, pos, d(k:k))
    end do
  end subroutine put_u

end module swirltran_gfx
