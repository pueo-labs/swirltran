!> Wave 30 pure-Fortran 2018 inline terminal graphics & high-density glyph backends.
!>
!> Zero C libraries, zero external tools: encodes real pixel buffers directly into:
!>   - GFX_KITTY   : Kitty Graphics Protocol (chunked Base64 compressed PNG f=100,i=1,q=2)
!>   - GFX_SIXEL   : DEC Sixel graphics (232-color palette + 6-row RLE !count bands)
!>   - GFX_SEXTANT : Unicode 13 Legacy Computing Sextants (2x3 = 6 subpixels/cell)
!>   - GFX_BRAILLE : Unicode Braille vector/oscilloscope filaments (2x4 = 8 dots/cell)
!>   - GFX_HALF    : Standard Unicode half-block U+2580 (default handled by swirltran_render)
module swirltran_gfx
  use, intrinsic :: iso_fortran_env, only: int8
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG
  use swirltran_palette, only: palette_lut_t, LUT_SIZE, bayer4_dither, rgb_to_256_xterm
  use swirltran_png, only: encode_rgb_png_bytes
  use swirltran_ansi, only: MODE_PLAIN, MODE_256, MODE_TRUE, &
       sync_start, sync_end, reset_seq, cursor_home, bg_seq
  implicit none
  private

  public :: GFX_AUTO, GFX_HALF, GFX_SEXTANT, GFX_BRAILLE, GFX_SIXEL, GFX_KITTY, NUM_GFX_PROTOCOLS
  public :: gfx_protocol_from_name, gfx_protocol_name, gfx_detect_protocol, gfx_detect_from_env
  public :: gfx_base64_encode
  public :: gfx_build_kitty_png, gfx_build_kitty_anim_ctrl
  public :: gfx_build_sixel, gfx_build_sixel_palette_init
  public :: gfx_build_sextant_frame, gfx_build_braille_frame
  public :: gfx_write_bytes

  integer, parameter :: GFX_AUTO          = 0
  integer, parameter :: GFX_HALF          = 1
  integer, parameter :: GFX_SEXTANT       = 2
  integer, parameter :: GFX_BRAILLE       = 3
  integer, parameter :: GFX_SIXEL         = 4
  integer, parameter :: GFX_KITTY         = 5
  integer, parameter :: NUM_GFX_PROTOCOLS = 5

  character(len=1), parameter :: ESC = achar(27)
  character(len=64), parameter :: B64_TAB = &
       'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/'

  character(len=3), parameter :: U8_STR(0:255) = [ &
    '0  ', '1  ', '2  ', '3  ', '4  ', '5  ', '6  ', '7  ', '8  ', '9  ', '10 ', '11 ', '12 ', '13 ', '14 ', '15 ', &
    '16 ', '17 ', '18 ', '19 ', '20 ', '21 ', '22 ', '23 ', '24 ', '25 ', '26 ', '27 ', '28 ', '29 ', '30 ', '31 ', &
    '32 ', '33 ', '34 ', '35 ', '36 ', '37 ', '38 ', '39 ', '40 ', '41 ', '42 ', '43 ', '44 ', '45 ', '46 ', '47 ', &
    '48 ', '49 ', '50 ', '51 ', '52 ', '53 ', '54 ', '55 ', '56 ', '57 ', '58 ', '59 ', '60 ', '61 ', '62 ', '63 ', &
    '64 ', '65 ', '66 ', '67 ', '68 ', '69 ', '70 ', '71 ', '72 ', '73 ', '74 ', '75 ', '76 ', '77 ', '78 ', '79 ', &
    '80 ', '81 ', '82 ', '83 ', '84 ', '85 ', '86 ', '87 ', '88 ', '89 ', '90 ', '91 ', '92 ', '93 ', '94 ', '95 ', &
    '96 ', '97 ', '98 ', '99 ', '100', '101', '102', '103', '104', '105', '106', '107', '108', '109', '110', '111', &
    '112', '113', '114', '115', '116', '117', '118', '119', '120', '121', '122', '123', '124', '125', '126', '127', &
    '128', '129', '130', '131', '132', '133', '134', '135', '136', '137', '138', '139', '140', '141', '142', '143', &
    '144', '145', '146', '147', '148', '149', '150', '151', '152', '153', '154', '155', '156', '157', '158', '159', &
    '160', '161', '162', '163', '164', '165', '166', '167', '168', '169', '170', '171', '172', '173', '174', '175', &
    '176', '177', '178', '179', '180', '181', '182', '183', '184', '185', '186', '187', '188', '189', '190', '191', &
    '192', '193', '194', '195', '196', '197', '198', '199', '200', '201', '202', '203', '204', '205', '206', '207', &
    '208', '209', '210', '211', '212', '213', '214', '215', '216', '217', '218', '219', '220', '221', '222', '223', &
    '224', '225', '226', '227', '228', '229', '230', '231', '232', '233', '234', '235', '236', '237', '238', '239', &
    '240', '241', '242', '243', '244', '245', '246', '247', '248', '249', '250', '251', '252', '253', '254', '255' ]
  integer, parameter :: U8_LEN(0:255) = [ &
      1,   1,   1,   1,   1,   1,   1,   1,   1,   1,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3 ]
  integer, parameter :: SEXT_LEN(0:63) = [ &
      1,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4, &
      4,   4,   4,   4,   4,   3,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4, &
      4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   3,   4,   4,   4,   4,   4, &
      4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   4,   1 ]
  character(len=4), parameter :: SEXT_GLYPH(0:63) = [ &
    '    ', achar(240)//achar(159)//achar(172)//achar(128), &
    achar(240)//achar(159)//achar(172)//achar(129), achar(240)//achar(159)//achar(172)//achar(130), &
    achar(240)//achar(159)//achar(172)//achar(131), achar(240)//achar(159)//achar(172)//achar(132), &
    achar(240)//achar(159)//achar(172)//achar(133), achar(240)//achar(159)//achar(172)//achar(134), &
    achar(240)//achar(159)//achar(172)//achar(135), achar(240)//achar(159)//achar(172)//achar(136), &
    achar(240)//achar(159)//achar(172)//achar(137), achar(240)//achar(159)//achar(172)//achar(138), &
    achar(240)//achar(159)//achar(172)//achar(139), achar(240)//achar(159)//achar(172)//achar(140), &
    achar(240)//achar(159)//achar(172)//achar(141), achar(240)//achar(159)//achar(172)//achar(142), &
    achar(240)//achar(159)//achar(172)//achar(143), achar(240)//achar(159)//achar(172)//achar(144), &
    achar(240)//achar(159)//achar(172)//achar(145), achar(240)//achar(159)//achar(172)//achar(146), &
    achar(240)//achar(159)//achar(172)//achar(147), achar(226)//achar(150)//achar(140)//' ', &
    achar(240)//achar(159)//achar(172)//achar(148), achar(240)//achar(159)//achar(172)//achar(149), &
    achar(240)//achar(159)//achar(172)//achar(150), achar(240)//achar(159)//achar(172)//achar(151), &
    achar(240)//achar(159)//achar(172)//achar(152), achar(240)//achar(159)//achar(172)//achar(153), &
    achar(240)//achar(159)//achar(172)//achar(154), achar(240)//achar(159)//achar(172)//achar(155), &
    achar(240)//achar(159)//achar(172)//achar(156), achar(240)//achar(159)//achar(172)//achar(157), &
    achar(240)//achar(159)//achar(172)//achar(158), achar(240)//achar(159)//achar(172)//achar(159), &
    achar(240)//achar(159)//achar(172)//achar(160), achar(240)//achar(159)//achar(172)//achar(161), &
    achar(240)//achar(159)//achar(172)//achar(162), achar(240)//achar(159)//achar(172)//achar(163), &
    achar(240)//achar(159)//achar(172)//achar(164), achar(240)//achar(159)//achar(172)//achar(165), &
    achar(240)//achar(159)//achar(172)//achar(166), achar(240)//achar(159)//achar(172)//achar(167), &
    achar(226)//achar(150)//achar(144)//' ', achar(240)//achar(159)//achar(172)//achar(168), &
    achar(240)//achar(159)//achar(172)//achar(169), achar(240)//achar(159)//achar(172)//achar(170), &
    achar(240)//achar(159)//achar(172)//achar(171), achar(240)//achar(159)//achar(172)//achar(172), &
    achar(240)//achar(159)//achar(172)//achar(173), achar(240)//achar(159)//achar(172)//achar(174), &
    achar(240)//achar(159)//achar(172)//achar(175), achar(240)//achar(159)//achar(172)//achar(176), &
    achar(240)//achar(159)//achar(172)//achar(177), achar(240)//achar(159)//achar(172)//achar(178), &
    achar(240)//achar(159)//achar(172)//achar(179), achar(240)//achar(159)//achar(172)//achar(180), &
    achar(240)//achar(159)//achar(172)//achar(181), achar(240)//achar(159)//achar(172)//achar(182), &
    achar(240)//achar(159)//achar(172)//achar(183), achar(240)//achar(159)//achar(172)//achar(184), &
    achar(240)//achar(159)//achar(172)//achar(185), achar(240)//achar(159)//achar(172)//achar(186), &
    achar(240)//achar(159)//achar(172)//achar(187), '    ' ]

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

  !> Pure terminal protocol classifier from environment strings (unit-testable).
  pure function gfx_detect_from_env(no_color, kitty_id, ghostty_dir, wezterm_pane, &
       wt_sess, foot_pid, iterm_id, term_val, term_prog) result(proto)
    character(len=*), intent(in) :: no_color, kitty_id, ghostty_dir, wezterm_pane
    character(len=*), intent(in) :: wt_sess, foot_pid, iterm_id, term_val, term_prog
    integer :: proto
    character(len=64) :: tlow, plow
    integer :: i, ic

    proto = GFX_HALF
    if (len_trim(no_color) > 0) return

    if (len_trim(kitty_id) > 0 .or. len_trim(ghostty_dir) > 0 .or. len_trim(wezterm_pane) > 0) then
      proto = GFX_KITTY; return
    end if

    plow = ''
    do i = 1, min(len_trim(term_prog), len(plow))
      ic = iachar(term_prog(i:i))
      plow(i:i) = merge(achar(ic + 32), term_prog(i:i), ic >= iachar('A') .and. ic <= iachar('Z'))
    end do
    select case (trim(plow))
    case ('ghostty', 'wezterm', 'kitty')
      proto = GFX_KITTY; return
    case ('iterm.app', 'mintty', 'contour', 'rio', 'blackbox')
      proto = GFX_SIXEL; return
    end select

    tlow = ''
    do i = 1, min(len_trim(term_val), len(tlow))
      ic = iachar(term_val(i:i))
      tlow(i:i) = merge(achar(ic + 32), term_val(i:i), ic >= iachar('A') .and. ic <= iachar('Z'))
    end do
    if (index(trim(tlow), 'kitty') > 0 .or. index(trim(tlow), 'ghostty') > 0 .or. &
        index(trim(tlow), 'wezterm') > 0) then
      proto = GFX_KITTY; return
    end if
    if (len_trim(tlow) >= 4) then
      if (tlow(1:4) == 'foot') then
        proto = GFX_SIXEL; return
      end if
    end if
    if (index(trim(tlow), 'mlterm') > 0 .or. index(trim(tlow), 'yaft') > 0 .or. &
        index(trim(tlow), 'contour') > 0) then
      proto = GFX_SIXEL; return
    end if

    if (len_trim(wt_sess) > 0 .or. len_trim(foot_pid) > 0 .or. len_trim(iterm_id) > 0) then
      proto = GFX_SIXEL; return
    end if
  end function gfx_detect_from_env

  !> Detect best supported inline graphics protocol from terminal environment variables.
  function gfx_detect_protocol() result(proto)
    integer :: proto
    character(len=128) :: v_nc, v_kit, v_gho, v_wez, v_wt, v_ft, v_it, v_term, v_prog
    integer :: n

    v_nc = ''; v_kit = ''; v_gho = ''; v_wez = ''
    v_wt = ''; v_ft = ''; v_it = ''; v_term = ''; v_prog = ''
    call get_environment_variable('NO_COLOR', v_nc, length=n)
    call get_environment_variable('KITTY_WINDOW_ID', v_kit, length=n)
    call get_environment_variable('GHOSTTY_RESOURCES_DIR', v_gho, length=n)
    call get_environment_variable('WEZTERM_PANE', v_wez, length=n)
    call get_environment_variable('WT_SESSION', v_wt, length=n)
    call get_environment_variable('FOOT_PID', v_ft, length=n)
    call get_environment_variable('ITERM_SESSION_ID', v_it, length=n)
    call get_environment_variable('TERM', v_term, length=n)
    call get_environment_variable('TERM_PROGRAM', v_prog, length=n)

    proto = gfx_detect_from_env(trim(v_nc), trim(v_kit), trim(v_gho), trim(v_wez), &
         trim(v_wt), trim(v_ft), trim(v_it), trim(v_term), trim(v_prog))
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

  !> Build a Kitty Graphics Protocol frame (compressed PNG f=100, quiet q=2).
  !> For frame_no <= 1 (default), emits universal transmit+display a=T,i=<id>,p=1
  !> (with optional terminal cell scaling c=<disp_cols>,r=<disp_rows>).
  !> For frame_no > 1, emits native Kitty animation root-frame replacement a=f,r=1,X=1,i=<id>
  !> to update the GPU image texture in-place with zero re-placement flicker.
  subroutine gfx_build_kitty_png(rgb, w, h, buf, out_len, st, use_sync, frame_no, image_id, &
       disp_cols, disp_rows)
    integer, intent(in) :: w, h
    integer, intent(in) :: rgb(3, w, h)
    character(len=:), allocatable, intent(out) :: buf
    integer, intent(out) :: out_len
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: use_sync
    integer, intent(in), optional :: frame_no, image_id, disp_cols, disp_rows
    character(len=1), allocatable :: png_b(:)
    character(len=:), allocatable :: b64
    integer :: png_n, b64_n, nchunks, cap, pos, off, clen, m_flag, fno, img_id, dc, dr
    integer, parameter :: CHUNK_SZ = 4096
    logical :: do_sync

    do_sync = .true.
    if (present(use_sync)) do_sync = use_sync
    fno = 1
    if (present(frame_no)) fno = max(1, frame_no)
    img_id = 1
    if (present(image_id)) img_id = max(1, image_id)
    dc = 0; dr = 0
    if (present(disp_cols)) dc = max(0, disp_cols)
    if (present(disp_rows)) dr = max(0, disp_rows)
    out_len = 0
    if (w < 1 .or. h < 1 .or. w > 4096 .or. h > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'gfx_build_kitty_png: invalid dimensions')
      allocate(character(len=0) :: buf)
      return
    end if
    call encode_rgb_png_bytes(rgb, w, h, png_b, png_n, st)
    if (.not. status_is_ok(st)) then
      allocate(character(len=0) :: buf)
      return
    end if
    call gfx_base64_encode(png_b, png_n, b64, b64_n)
    deallocate(png_b)

    nchunks = max(1, (b64_n + CHUNK_SZ - 1) / CHUNK_SZ)
    cap = b64_n + nchunks * 64 + 96
    allocate(character(len=cap) :: buf)
    pos = 0
    if (do_sync) call put_s(buf, pos, sync_start())
    if (fno <= 1) call put_s(buf, pos, cursor_home())

    off = 1
    do while (off <= b64_n)
      clen = min(CHUNK_SZ, b64_n - off + 1)
      m_flag = merge(1, 0, off + clen <= b64_n)
      if (off == 1) then
        if (fno <= 1) then
          call put_s(buf, pos, ESC // '_Ga=T,f=100,i=')
          call put_u(buf, pos, img_id)
          call put_s(buf, pos, ',p=1')
          if (dc > 0 .and. dr > 0) then
            call put_s(buf, pos, ',c=')
            call put_u(buf, pos, dc)
            call put_s(buf, pos, ',r=')
            call put_u(buf, pos, dr)
          end if
          call put_s(buf, pos, ',q=2,m=')
        else
          call put_s(buf, pos, ESC // '_Ga=f,r=1,X=1,f=100,i=')
          call put_u(buf, pos, img_id)
          call put_s(buf, pos, ',q=2,m=')
        end if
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

  !> Build a Kitty Graphics Protocol animation control command (a=a).
  !> anim_state: 1=stop, 2=loading, 3=run (default 3).
  pure subroutine gfx_build_kitty_anim_ctrl(image_id, frame_idx, gap_ms, buf, out_len, anim_state)
    integer, intent(in) :: image_id, frame_idx, gap_ms
    character(len=:), allocatable, intent(out) :: buf
    integer, intent(out) :: out_len
    integer, intent(in), optional :: anim_state
    integer :: pos, st_code, img_id, f_idx, z_ms

    st_code = 3
    if (present(anim_state)) st_code = max(1, min(3, anim_state))
    img_id = max(1, image_id)
    f_idx = max(1, frame_idx)
    z_ms = max(0, gap_ms)

    allocate(character(len=96) :: buf)
    pos = 0
    call put_s(buf, pos, ESC // '_Ga=a,i=')
    call put_u(buf, pos, img_id)
    call put_s(buf, pos, ',s=')
    call put_u(buf, pos, st_code)
    call put_s(buf, pos, ',r=')
    call put_u(buf, pos, f_idx)
    if (z_ms > 0) then
      call put_s(buf, pos, ',z=')
      call put_u(buf, pos, z_ms)
    end if
    call put_s(buf, pos, ',q=2;' // ESC // '\')
    out_len = pos
  end subroutine gfx_build_kitty_anim_ctrl

  !> Prime a terminal's shared Sixel color registers (CSI ? 1070 l + fixed 232-color palette)
  !> so subsequent gfx_build_sixel(..., emit_palette=.false.) frames skip the palette header.
  pure subroutine gfx_build_sixel_palette_init(buf, out_len)
    character(len=:), allocatable, intent(out) :: buf
    integer, intent(out) :: out_len
    integer, parameter :: N_COL = 232
    integer :: c, ir, ig, ib, rv, gv, bv, pos

    allocate(character(len=64 + N_COL * 24) :: buf)
    pos = 0
    ! Disable private Sixel color registers so registers 0..231 persist across DCS frames.
    call put_s(buf, pos, ESC // '[?1070l')
    call put_s(buf, pos, ESC // 'P0;1;0q')
    do c = 0, N_COL - 1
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
    call put_s(buf, pos, ESC // '\')
    out_len = pos
  end subroutine gfx_build_sixel_palette_init

  !> Build a DEC Sixel graphics frame with RLE band compression.
  !> When emit_palette=.true. (default), builds a per-frame adaptive centroid palette
  !> (default 128 colors, tunable 16..232 via max_colors) from a 4-bit RGB histogram.
  !> When emit_palette=.false., reuses persistent 0..231 registers primed by gfx_build_sixel_palette_init.
  subroutine gfx_build_sixel(rgb, w, h, buf, out_len, st, use_sync, emit_palette, max_colors)
    integer, intent(in) :: w, h
    integer, intent(in) :: rgb(3, w, h)
    character(len=:), allocatable, intent(out) :: buf
    integer, intent(out) :: out_len
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: use_sync, emit_palette
    integer, intent(in), optional :: max_colors
    integer, parameter :: N_COL = 232, N_BINS = 4096
    integer, allocatable :: qidx(:, :)
    integer(int8), allocatable :: band_masks(:, :)
    integer(i64) :: bin_cnt(0:N_BINS - 1), bin_sr(0:N_BINS - 1), bin_sg(0:N_BINS - 1), bin_sb(0:N_BINS - 1)
    integer(i64) :: act_score(N_BINS), best_score, sc, cap64
    integer :: act_r(N_BINS), act_g(N_BINS), act_b(N_BINS)
    integer :: bin_reg(0:N_BINS - 1), active_bins(N_BINS), pal_rgb(3, 0:N_COL - 1)
    integer :: reg_map(0:N_COL - 1), col_slot(0:N_COL - 1), active_cols(N_COL)
    integer :: slot_xmin(N_COL), slot_xmax(N_COL)
    logical :: picked(0:N_BINS - 1)
    integer :: x, y, by, dy, yy, r, g, b, ir, ig, ib, idx, c, n_reg, mask, prev_m, run_len
    integer :: cap, pos, rv, gv, bv, d_off, lum, n_active, slot, bit_m, step_h, xs, xe, n_adapt
    integer :: b_idx, n_nonempty, k, best_k, best_b, dr, dg, db, d2, best_d2
    logical :: do_sync, do_pal

    st = status_ok()
    out_len = 0
    if (w < 1 .or. h < 1 .or. w > 4096 .or. h > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'gfx_build_sixel: invalid dimensions')
      allocate(character(len=0) :: buf)
      return
    end if
    do_sync = .true.
    if (present(use_sync)) do_sync = use_sync
    do_pal = .true.
    if (present(emit_palette)) do_pal = emit_palette
    n_adapt = 128
    if (present(max_colors)) n_adapt = max(16, min(N_COL, max_colors))

    allocate(qidx(w, h), band_masks(w, N_COL))

    if (do_pal) then
      ! Fast 4-bit RGB histogram (subsampled on HD/4K frames) -> exact 64-bit centroid palette.
      step_h = max(1, min(4, nint(sqrt(real(int(w, i64) * int(h, i64), sp) / 160000.0_sp))))
      bin_cnt = 0_i64; bin_sr = 0_i64; bin_sg = 0_i64; bin_sb = 0_i64
      do y = 1, h, step_h
        do x = 1, w, step_h
          r = max(0, min(255, rgb(1, x, y)))
          g = max(0, min(255, rgb(2, x, y)))
          b = max(0, min(255, rgb(3, x, y)))
          b_idx = ior(ior(shiftl(shiftr(r, 4), 8), shiftl(shiftr(g, 4), 4)), shiftr(b, 4))
          bin_cnt(b_idx) = bin_cnt(b_idx) + 1_i64
          bin_sr(b_idx) = bin_sr(b_idx) + int(r, i64)
          bin_sg(b_idx) = bin_sg(b_idx) + int(g, i64)
          bin_sb(b_idx) = bin_sb(b_idx) + int(b, i64)
        end do
      end do

      n_nonempty = 0
      do b_idx = 0, N_BINS - 1
        if (bin_cnt(b_idx) > 0_i64) then
          n_nonempty = n_nonempty + 1
          active_bins(n_nonempty) = b_idx
          act_r(n_nonempty) = int(bin_sr(b_idx) / bin_cnt(b_idx))
          act_g(n_nonempty) = int(bin_sg(b_idx) / bin_cnt(b_idx))
          act_b(n_nonempty) = int(bin_sb(b_idx) / bin_cnt(b_idx))
          act_score(n_nonempty) = bin_cnt(b_idx) + &
               16_i64 * int(max(act_r(n_nonempty), max(act_g(n_nonempty), act_b(n_nonempty))), i64)
        end if
      end do

      pal_rgb = 0
      bin_reg = -1
      picked = .false.
      ! Slot 0 is always pure black for crisp OLED obsidian space/backgrounds.
      pal_rgb(:, 0) = 0
      n_reg = 1
      if (bin_cnt(0) > 0_i64) then
        bin_reg(0) = 0
        picked(0) = .true.
      end if

      if (n_nonempty <= n_adapt) then
        do k = 1, n_nonempty
          b_idx = active_bins(k)
          if (picked(b_idx)) cycle
          if (n_reg >= n_adapt) exit
          pal_rgb(1, n_reg) = act_r(k)
          pal_rgb(2, n_reg) = act_g(k)
          pal_rgb(3, n_reg) = act_b(k)
          bin_reg(b_idx) = n_reg
          picked(b_idx) = .true.
          n_reg = n_reg + 1
        end do
      else
        ! Select up to n_adapt-1 bins balancing population and bright highlights (zero inner divisions).
        do while (n_reg < n_adapt)
          best_score = -1_i64
          best_k = -1
          do k = 1, n_nonempty
            b_idx = active_bins(k)
            if (picked(b_idx)) cycle
            sc = act_score(k)
            if (sc > best_score) then
              best_score = sc
              best_k = k
            end if
          end do
          if (best_k < 0) exit
          best_b = active_bins(best_k)
          pal_rgb(1, n_reg) = act_r(best_k)
          pal_rgb(2, n_reg) = act_g(best_k)
          pal_rgb(3, n_reg) = act_b(best_k)
          bin_reg(best_b) = n_reg
          picked(best_b) = .true.
          n_reg = n_reg + 1
        end do
      end if

      ! Parallel nearest-centroid map for all 4096 4-bit bins (handles step_h > 1 & Bayer micro-dither).
      do concurrent (b_idx = 0:N_BINS - 1) local(r, g, b, best_d2, best_k, c, dr, dg, db, d2)
        if (bin_reg(b_idx) < 0) then
          if (bin_cnt(b_idx) > 0_i64) then
            r = int(bin_sr(b_idx) / bin_cnt(b_idx))
            g = int(bin_sg(b_idx) / bin_cnt(b_idx))
            b = int(bin_sb(b_idx) / bin_cnt(b_idx))
          else
            r = shiftr(b_idx, 8) * 16 + 8
            g = iand(shiftr(b_idx, 4), 15) * 16 + 8
            b = iand(b_idx, 15) * 16 + 8
          end if
          best_d2 = huge(1)
          best_k = 0
          do c = 0, n_reg - 1
            dr = r - pal_rgb(1, c); dg = g - pal_rgb(2, c); db = b - pal_rgb(3, c)
            d2 = 2 * dr * dr + 4 * dg * dg + 3 * db * db
            if (d2 < best_d2) then
              best_d2 = d2; best_k = c
            end if
          end do
          bin_reg(b_idx) = best_k
        end if
      end do

      ! Quantize every pixel in O(1) with zero checkerboard dither so Sixel horizontal RLE
      ! (!count) compresses smooth gradients 3x-5x tighter with zero shimmer or PTY stutter.
      do concurrent (y = 1:h, x = 1:w) local(r, g, b, b_idx)
        r = max(0, min(255, rgb(1, x, y)))
        g = max(0, min(255, rgb(2, x, y)))
        b = max(0, min(255, rgb(3, x, y)))
        b_idx = ior(ior(shiftl(shiftr(r, 4), 8), shiftl(shiftr(g, 4), 4)), shiftr(b, 4))
        qidx(x, y) = bin_reg(b_idx)
      end do
    else
      do concurrent (y = 1:h, x = 1:w) local(d_off, r, g, b, lum, ir, ig, ib, idx)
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
      end do
    end if

    ! Worst-case buffer estimate in 64-bit arithmetic + guaranteed 64-byte trailer reserve.
    cap64 = 64_i64 + int(merge(N_COL * 24, 0, do_pal), i64) + &
            int((h + 5) / 6, i64) * (int(w, i64) * 7_i64 + int(N_COL, i64) * 8_i64) + 128_i64
    cap = int(min(cap64, 67108864_i64))
    allocate(character(len=cap) :: buf)
    pos = 0
    if (do_sync) call put_s(buf, pos, sync_start())
    call put_s(buf, pos, cursor_home())
    ! P2=0 (opaque background) guarantees every pixel in W x H overwrites previous frames cleanly.
    call put_s(buf, pos, ESC // 'P0;0;0q"1;1;')
    call put_u(buf, pos, w); call put_s(buf, pos, ';'); call put_u(buf, pos, h)

    if (do_pal) then
      reg_map = 0
      do c = 0, n_reg - 1
        reg_map(c) = c
        rv = (pal_rgb(1, c) * 100 + 127) / 255
        gv = (pal_rgb(2, c) * 100 + 127) / 255
        bv = (pal_rgb(3, c) * 100 + 127) / 255
        call put_s(buf, pos, '#'); call put_u(buf, pos, c)
        call put_s(buf, pos, ';2;'); call put_u(buf, pos, rv)
        call put_s(buf, pos, ';'); call put_u(buf, pos, gv)
        call put_s(buf, pos, ';'); call put_u(buf, pos, bv)
      end do
    else
      do c = 0, N_COL - 1
        reg_map(c) = c
      end do
    end if

    ! Emit 6-row Sixel bands via bounded-span [xmin..xmax] mask accumulation + !count RLE.
    col_slot = 0
    band_masks = 0_int8
    do by = 1, h, 6
      if (pos > cap - 64) exit
      n_active = 0
      do dy = 0, 5
        yy = by + dy
        if (yy > h) exit
        bit_m = shiftl(1, dy)
        do x = 1, w
          c = qidx(x, yy)
          slot = col_slot(c)
          if (slot == 0) then
            n_active = n_active + 1
            slot = n_active
            col_slot(c) = slot
            active_cols(slot) = c
            slot_xmin(slot) = x
            slot_xmax(slot) = x
          else
            if (x < slot_xmin(slot)) slot_xmin(slot) = x
            if (x > slot_xmax(slot)) slot_xmax(slot) = x
          end if
          band_masks(x, slot) = ior(band_masks(x, slot), int(bit_m, int8))
        end do
      end do

      do slot = 1, n_active
        c = active_cols(slot)
        xs = slot_xmin(slot); xe = slot_xmax(slot)
        if (pos <= cap - 64 - (xe - xs + 16)) then
          if (slot > 1) call put_s(buf, pos, '$')
          call put_s(buf, pos, '#'); call put_u(buf, pos, reg_map(c))
          if (xs > 1) call emit_sixel_run(buf, pos, 0, xs - 1)
          prev_m = -1; run_len = 0
          do x = xs, xe
            mask = int(band_masks(x, slot))
            if (mask == prev_m) then
              run_len = run_len + 1
            else
              if (run_len > 0) call emit_sixel_run(buf, pos, prev_m, run_len)
              prev_m = mask; run_len = 1
            end if
          end do
          if (run_len > 0 .and. prev_m /= 0) call emit_sixel_run(buf, pos, prev_m, run_len)
        end if
        band_masks(xs:xe, slot) = 0_int8
        col_slot(c) = 0
      end do
      if (by + 6 <= h .and. pos <= cap - 64) call put_s(buf, pos, '-')
    end do

    call put_s(buf, pos, ESC // '\')
    if (do_sync) call put_s(buf, pos, sync_end())
    out_len = pos
    deallocate(qidx, band_masks)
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
    logical :: do_sync, fg_diff, bg_diff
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
          glyph = SEXT_GLYPH(mask)
          glen  = SEXT_LEN(mask)
          if (mask == 63) bg = fg
          if (mask == 0 .or. mask == 63) then
            ! Solid cell: emit 1-byte space with background only.
            if (mode == MODE_256) then
              bg256 = rgb_to_256_xterm(bg)
              if (bg256 /= cur_bg256) then
                call put_s(buf, pos, ESC // '[48;5;'); call put_u(buf, pos, bg256)
                call put_s(buf, pos, 'm')
                cur_bg256 = bg256
              end if
            else
              if (bg(1) /= cur_bg(1) .or. bg(2) /= cur_bg(2) .or. bg(3) /= cur_bg(3)) then
                call put_s(buf, pos, ESC // '[48;2;')
                call put_u(buf, pos, bg(1)); call put_s(buf, pos, ';')
                call put_u(buf, pos, bg(2)); call put_s(buf, pos, ';')
                call put_u(buf, pos, bg(3)); call put_s(buf, pos, 'm')
                cur_bg = bg
              end if
            end if
            call put_s(buf, pos, ' ')
          else
            if (mode == MODE_256) then
              fg256 = rgb_to_256_xterm(fg); bg256 = rgb_to_256_xterm(bg)
              fg_diff = (fg256 /= cur_fg256); bg_diff = (bg256 /= cur_bg256)
              if (fg_diff .and. bg_diff) then
                call put_s(buf, pos, ESC // '[38;5;'); call put_u(buf, pos, fg256)
                call put_s(buf, pos, ';48;5;'); call put_u(buf, pos, bg256); call put_s(buf, pos, 'm')
                cur_fg256 = fg256; cur_bg256 = bg256
              else if (fg_diff) then
                call put_s(buf, pos, ESC // '[38;5;'); call put_u(buf, pos, fg256); call put_s(buf, pos, 'm')
                cur_fg256 = fg256
              else if (bg_diff) then
                call put_s(buf, pos, ESC // '[48;5;'); call put_u(buf, pos, bg256); call put_s(buf, pos, 'm')
                cur_bg256 = bg256
              end if
            else
              fg_diff = (fg(1) /= cur_fg(1) .or. fg(2) /= cur_fg(2) .or. fg(3) /= cur_fg(3))
              bg_diff = (bg(1) /= cur_bg(1) .or. bg(2) /= cur_bg(2) .or. bg(3) /= cur_bg(3))
              if (fg_diff .and. bg_diff) then
                call put_s(buf, pos, ESC // '[38;2;')
                call put_u(buf, pos, fg(1)); call put_s(buf, pos, ';')
                call put_u(buf, pos, fg(2)); call put_s(buf, pos, ';')
                call put_u(buf, pos, fg(3)); call put_s(buf, pos, ';48;2;')
                call put_u(buf, pos, bg(1)); call put_s(buf, pos, ';')
                call put_u(buf, pos, bg(2)); call put_s(buf, pos, ';')
                call put_u(buf, pos, bg(3)); call put_s(buf, pos, 'm')
                cur_fg = fg; cur_bg = bg
              else if (fg_diff) then
                call put_s(buf, pos, ESC // '[38;2;')
                call put_u(buf, pos, fg(1)); call put_s(buf, pos, ';')
                call put_u(buf, pos, fg(2)); call put_s(buf, pos, ';')
                call put_u(buf, pos, fg(3)); call put_s(buf, pos, 'm')
                cur_fg = fg
              else if (bg_diff) then
                call put_s(buf, pos, ESC // '[48;2;')
                call put_u(buf, pos, bg(1)); call put_s(buf, pos, ';')
                call put_u(buf, pos, bg(2)); call put_s(buf, pos, ';')
                call put_u(buf, pos, bg(3)); call put_s(buf, pos, 'm')
                cur_bg = bg
              end if
            end if
            call put_s(buf, pos, glyph(1:glen))
          end if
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
      call put_s(buf, pos, bg_seq(mode, [0, 0, 0]))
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
    if (v <= 255) then
      n = U8_LEN(v)
      if (pos + n <= len(buf)) then
        buf(pos + 1:pos + n) = U8_STR(v)(1:n)
        pos = pos + n
      end if
      return
    end if
    n = 0
    do while (v > 0)
      n = n + 1; d(n:n) = achar(iachar('0') + mod(v, 10)); v = v / 10
    end do
    do k = n, 1, -1
      call put_s(buf, pos, d(k:k))
    end do
  end subroutine put_u

end module swirltran_gfx
