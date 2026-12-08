!> ANSI escape sequences, color-mode detection, and precomputed SGR tables.
!>
!> Pure standard Fortran 2018: no C interop, no external libraries. Delegates
!> perceptual phosphor math and xterm 256-color mapping to swirltran_palette.
!> See docs/architecture.md and docs/math/display.md.
module swirltran_ansi
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp
  use swirltran_palette, only: THEME_GREEN, THEME_AMBER, LUT_SIZE, &
       palette_lut_t, palette_init, rgb_to_256_xterm
  use swirltran_status, only: status_t
  implicit none
  private

  public :: MODE_PLAIN, MODE_256, MODE_TRUE
  public :: PHOSPHOR_GREEN, PHOSPHOR_AMBER
  public :: HALF_BLOCK, ansi_lut_t
  public :: detect_color_mode, phosphor_rgb, rgb_to_256
  public :: fg_seq, bg_seq, fg_bg_seq, reset_seq, density_char
  public :: alt_screen_on, alt_screen_off, cursor_hide, cursor_show
  public :: sync_start, sync_end, cursor_home, cursor_move_seq
  public :: verify_half_block_bytes, ansi_lut_init

  integer, parameter :: MODE_PLAIN     = 0
  integer, parameter :: MODE_256       = 1
  integer, parameter :: MODE_TRUE      = 2
  integer, parameter :: PHOSPHOR_GREEN = 1
  integer, parameter :: PHOSPHOR_AMBER = 2

  character(len=1), parameter :: ESC = achar(27)
  ! UTF-8 upper half block U+2580 (E2 96 80): foreground = top, background = bottom.
  character(len=3), parameter :: HALF_BLOCK = achar(226) // achar(150) // achar(128)
  character(len=*), parameter :: DENSITY_RAMP = ' .:-=+*#%@'

  type :: ansi_lut_t
    integer :: mode = MODE_PLAIN
    character(len=16) :: fg_params(0:LUT_SIZE - 1) = ''
    integer           :: fg_plen(0:LUT_SIZE - 1)   = 0
    character(len=16) :: bg_params(0:LUT_SIZE - 1) = ''
    integer           :: bg_plen(0:LUT_SIZE - 1)   = 0
    character(len=20) :: fg_full(0:LUT_SIZE - 1)   = ''
    integer           :: fg_flen(0:LUT_SIZE - 1)   = 0
    character(len=20) :: bg_full(0:LUT_SIZE - 1)   = ''
    integer           :: bg_flen(0:LUT_SIZE - 1)   = 0
    character(len=1)  :: plain_ch(0:LUT_SIZE - 1)  = ' '
  end type ansi_lut_t

contains

  !> Verify processor encodes HALF_BLOCK as exact UTF-8 bytes E2 96 80.
  pure function verify_half_block_bytes() result(ok)
    logical :: ok
    ok = (len(HALF_BLOCK) == 3) .and. &
         (iachar(HALF_BLOCK(1:1)) == 226) .and. &
         (iachar(HALF_BLOCK(2:2)) == 150) .and. &
         (iachar(HALF_BLOCK(3:3)) == 128)
  end function verify_half_block_bytes

  !> Pick color mode from environment: NO_COLOR or TERM=dumb wins as plain,
  !> then COLORTERM (truecolor / 24bit, case-insensitive), WT_SESSION,
  !> TERM containing -direct, known truecolor TERM_PROGRAM, then 256color.
  function detect_color_mode() result(mode)
    integer :: mode
    character(len=64) :: val, low
    integer :: n, stat, k, ic

    mode = MODE_PLAIN

    call get_environment_variable('NO_COLOR', val, length=n, status=stat)
    if ((stat == 0 .or. stat == -1) .and. n > 0) return

    call get_environment_variable('TERM', val, length=n, status=stat)
    if (stat == 0 .and. n > 0) then
      if (trim(val(1:min(n, len(val)))) == 'dumb') return
    end if

    call get_environment_variable('COLORTERM', val, length=n, status=stat)
    if (stat == 0 .and. n > 0) then
      low = ''
      do k = 1, min(n, len(low))
        ic = iachar(val(k:k))
        if (ic >= iachar('A') .and. ic <= iachar('Z')) then
          low(k:k) = achar(ic + 32)
        else
          low(k:k) = val(k:k)
        end if
      end do
      if (trim(low) == 'truecolor' .or. trim(low) == '24bit') then
        mode = MODE_TRUE
        return
      end if
    end if

    ! Windows Terminal natively supports 24-bit RGB truecolor via WT_SESSION.
    call get_environment_variable('WT_SESSION', val, length=n, status=stat)
    if ((stat == 0 .or. stat == -1) .and. n > 0) then
      mode = MODE_TRUE
      return
    end if

    ! Well-known modern GPU/OLED terminal emulators supporting 24-bit RGB.
    call get_environment_variable('TERM_PROGRAM', val, length=n, status=stat)
    if (stat == 0 .and. n > 0) then
      if (trim(val(1:min(n, len(val)))) == 'WezTerm' .or. &
          trim(val(1:min(n, len(val)))) == 'iTerm.app' .or. &
          trim(val(1:min(n, len(val)))) == 'ghostty' .or. &
          trim(val(1:min(n, len(val)))) == 'vscode') then
        mode = MODE_TRUE
        return
      end if
    end if

    call get_environment_variable('TERM', val, length=n, status=stat)
    if (stat == 0 .and. n > 0) then
      if (index(val(1:min(n, len(val))), '-direct') > 0) then
        mode = MODE_TRUE
      else if (index(val(1:min(n, len(val))), '256color') > 0) then
        mode = MODE_256
      end if
    end if
  end function detect_color_mode

  !> Map a brightness level in [0, 1] to an RGB triple using the OKLab LUT
  !> for green or amber phosphor defaults.
  pure function phosphor_rgb(phosphor, level) result(rgb)
    integer, intent(in) :: phosphor
    real(sp), intent(in) :: level
    integer :: rgb(3)
    type(palette_lut_t) :: lut
    type(status_t) :: st
    integer :: k, tid
    real(sp) :: t

    if (phosphor == PHOSPHOR_GREEN) then
      tid = THEME_GREEN
    else
      tid = THEME_AMBER
    end if
    call palette_init(lut, tid, st)
    if (ieee_is_finite(level)) then
      t = max(0.0_sp, min(1.0_sp, level))
    else
      t = 0.0_sp
    end if
    k = max(0, min(LUT_SIZE - 1, nint(t * real(LUT_SIZE - 1, sp))))
    rgb = lut%rgb(:, k)
  end function phosphor_rgb

  !> Nearest xterm 256-color cube index (16..231) using actual cube levels.
  pure function rgb_to_256(rgb) result(idx)
    integer, intent(in) :: rgb(3)
    integer :: idx
    idx = rgb_to_256_xterm(rgb)
  end function rgb_to_256

  !> Foreground color sequence for the given mode ('' in plain mode).
  pure function fg_seq(mode, rgb) result(s)
    integer, intent(in) :: mode, rgb(3)
    character(len=:), allocatable :: s
    s = color_seq(mode, rgb, 38)
  end function fg_seq

  !> Background color sequence for the given mode ('' in plain mode).
  pure function bg_seq(mode, rgb) result(s)
    integer, intent(in) :: mode, rgb(3)
    character(len=:), allocatable :: s
    s = color_seq(mode, rgb, 48)
  end function bg_seq

  !> Combined foreground + background SGR sequence (at most 36 bytes in 24-bit).
  pure function fg_bg_seq(mode, fg_rgb, bg_rgb) result(s)
    integer, intent(in) :: mode, fg_rgb(3), bg_rgb(3)
    character(len=:), allocatable :: s
    character(len=40) :: buf

    select case (mode)
    case (MODE_TRUE)
      write(buf, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0)') &
           '38;2;', max(0, min(255, fg_rgb(1))), ';', max(0, min(255, fg_rgb(2))), ';', &
           max(0, min(255, fg_rgb(3))), ';48;2;', max(0, min(255, bg_rgb(1))), ';', &
           max(0, min(255, bg_rgb(2))), ';', max(0, min(255, bg_rgb(3)))
      s = ESC // '[' // trim(buf) // 'm'
    case (MODE_256)
      write(buf, '(a,i0,a,i0)') &
           '38;5;', rgb_to_256_xterm(fg_rgb), ';48;5;', rgb_to_256_xterm(bg_rgb)
      s = ESC // '[' // trim(buf) // 'm'
    case default
      s = ''
    end select
  end function fg_bg_seq

  !> SGR reset ('' in plain mode).
  pure function reset_seq(mode) result(s)
    integer, intent(in) :: mode
    character(len=:), allocatable :: s
    if (mode == MODE_PLAIN) then
      s = ''
    else
      s = ESC // '[0m'
    end if
  end function reset_seq

  !> One character of a 10-step ASCII density ramp for level in [0, 1] (NaN-safe).
  pure function density_char(level) result(ch)
    real(sp), intent(in) :: level
    character(len=1) :: ch
    integer :: i

    if (.not. ieee_is_finite(level)) then
      ch = DENSITY_RAMP(1:1)
      return
    end if
    i = 1 + int(max(0.0_sp, min(1.0_sp, level)) * real(len(DENSITY_RAMP) - 1, sp) + 0.5_sp)
    i = max(1, min(len(DENSITY_RAMP), i))
    ch = DENSITY_RAMP(i:i)
  end function density_char

  pure function alt_screen_on() result(s)
    character(len=8) :: s
    s = ESC // '[?1049h'
  end function alt_screen_on

  pure function alt_screen_off() result(s)
    character(len=8) :: s
    s = ESC // '[?1049l'
  end function alt_screen_off

  pure function cursor_hide() result(s)
    character(len=6) :: s
    s = ESC // '[?25l'
  end function cursor_hide

  pure function cursor_show() result(s)
    character(len=6) :: s
    s = ESC // '[?25h'
  end function cursor_show

  pure function sync_start() result(s)
    character(len=8) :: s
    s = ESC // '[?2026h'
  end function sync_start

  pure function sync_end() result(s)
    character(len=8) :: s
    s = ESC // '[?2026l'
  end function sync_end

  pure function cursor_home() result(s)
    character(len=3) :: s
    s = ESC // '[H'
  end function cursor_home

  !> Minimal 1-based cursor-position sequence ESC[row;colH.
  pure function cursor_move_seq(row, col) result(s)
    integer, intent(in) :: row, col
    character(len=:), allocatable :: s
    character(len=24) :: buf

    if (row == 1 .and. col == 1) then
      s = ESC // '[H'
    else
      write(buf, '(i0,a,i0)') row, ';', col
      s = ESC // '[' // trim(buf) // 'H'
    end if
  end function cursor_move_seq

  !> Precompute all 256 SGR parameter strings and full sequences once per theme.
  pure subroutine ansi_lut_init(alut, plut, mode)
    type(ansi_lut_t), intent(out) :: alut
    type(palette_lut_t), intent(in) :: plut
    integer, intent(in) :: mode
    character(len=32) :: pbuf
    integer :: k, rgb(3), idx
    real(sp) :: lvl

    alut%mode = mode
    do k = 0, LUT_SIZE - 1
      lvl = real(k, sp) / real(LUT_SIZE - 1, sp)
      alut%plain_ch(k) = density_char(lvl)
      rgb = plut%rgb(:, k)
      idx = plut%idx256(k)

      select case (mode)
      case (MODE_TRUE)
        write(pbuf, '(a,i0,a,i0,a,i0)') '38;2;', rgb(1), ';', rgb(2), ';', rgb(3)
        alut%fg_params(k) = trim(pbuf)
        alut%fg_plen(k) = len_trim(pbuf)
        alut%fg_full(k) = ESC // '[' // trim(pbuf) // 'm'
        alut%fg_flen(k) = alut%fg_plen(k) + 3

        write(pbuf, '(a,i0,a,i0,a,i0)') '48;2;', rgb(1), ';', rgb(2), ';', rgb(3)
        alut%bg_params(k) = trim(pbuf)
        alut%bg_plen(k) = len_trim(pbuf)
        alut%bg_full(k) = ESC // '[' // trim(pbuf) // 'm'
        alut%bg_flen(k) = alut%bg_plen(k) + 3

      case (MODE_256)
        write(pbuf, '(a,i0)') '38;5;', idx
        alut%fg_params(k) = trim(pbuf)
        alut%fg_plen(k) = len_trim(pbuf)
        alut%fg_full(k) = ESC // '[' // trim(pbuf) // 'm'
        alut%fg_flen(k) = alut%fg_plen(k) + 3

        write(pbuf, '(a,i0)') '48;5;', idx
        alut%bg_params(k) = trim(pbuf)
        alut%bg_plen(k) = len_trim(pbuf)
        alut%bg_full(k) = ESC // '[' // trim(pbuf) // 'm'
        alut%bg_flen(k) = alut%bg_plen(k) + 3

      case default
        alut%fg_params(k) = ''
        alut%fg_plen(k) = 0
        alut%fg_full(k) = ''
        alut%fg_flen(k) = 0
        alut%bg_params(k) = ''
        alut%bg_plen(k) = 0
        alut%bg_full(k) = ''
        alut%bg_flen(k) = 0
      end select
    end do
  end subroutine ansi_lut_init

  pure function color_seq(mode, rgb, base) result(s)
    integer, intent(in) :: mode, rgb(3), base
    character(len=:), allocatable :: s
    character(len=32) :: buf
    integer :: c(3), b_c

    c = max(0, min(255, rgb))
    b_c = max(0, min(107, base))
    select case (mode)
    case (MODE_TRUE)
      write(buf, '(i0,a,i0,a,i0,a,i0)') b_c, ';2;', c(1), ';', c(2), ';', c(3)
      s = ESC // '[' // trim(buf) // 'm'
    case (MODE_256)
      write(buf, '(i0,a,i0)') b_c, ';5;', rgb_to_256_xterm(c)
      s = ESC // '[' // trim(buf) // 'm'
    case default
      s = ''
    end select
  end function color_seq

end module swirltran_ansi
