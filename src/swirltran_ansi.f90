!> ANSI escape sequences and the phosphor palette.
!>
!> Everything here is plain Fortran: no C interop, no libraries. Default colors
!> are warm, luminous phosphor green (P1-style) and amber, with room for
!> brighter classic and modern themes.
module swirltran_ansi
  use, intrinsic :: iso_fortran_env, only: int32
  implicit none
  private

  public :: MODE_PLAIN, MODE_256, MODE_TRUE
  public :: PHOSPHOR_GREEN, PHOSPHOR_AMBER
  public :: detect_color_mode, phosphor_rgb, rgb_to_256
  public :: fg_seq, bg_seq, reset_seq, density_char

  integer, parameter :: MODE_PLAIN = 0, MODE_256 = 1, MODE_TRUE = 2
  integer, parameter :: PHOSPHOR_GREEN = 1, PHOSPHOR_AMBER = 2

  character(len=*), parameter :: density_ramp = ' .:-=+*#%@'

contains

  !> Pick a color mode from the environment. NO_COLOR wins, then COLORTERM,
  !> then TERM. Standard Fortran has no isatty, so this never looks at the
  !> output device; callers can still force a mode.
  function detect_color_mode() result(mode)
    integer :: mode
    character(len=64) :: val
    integer :: n, stat

    mode = MODE_PLAIN

    call get_environment_variable('NO_COLOR', val, length=n, status=stat)
    if (stat == 0 .and. n > 0) return

    call get_environment_variable('COLORTERM', val, length=n, status=stat)
    if (stat == 0 .and. n > 0) then
      if (trim(val) == 'truecolor' .or. trim(val) == '24bit') then
        mode = MODE_TRUE
        return
      end if
    end if

    call get_environment_variable('TERM', val, length=n, status=stat)
    if (stat == 0 .and. n > 0) then
      if (index(val(1:min(n, len(val))), '256color') > 0) mode = MODE_256
    end if
  end function detect_color_mode

  !> Map a brightness level in [0,1] to an RGB triple (0..255) on one of two
  !> phosphor ramps. Three stops per ramp: near-black tint, body color, hot
  !> highlight. Linear between stops.
  pure function phosphor_rgb(phosphor, level) result(rgb)
    integer, intent(in) :: phosphor
    real, intent(in) :: level
    integer :: rgb(3)
    real, parameter :: green(3, 3) = reshape( &
         [ 5.0,  14.0,   7.0, &
          60.0, 170.0,  85.0, &
         185.0, 235.0, 165.0], [3, 3])
    real, parameter :: amber(3, 3) = reshape( &
         [14.0,   8.0,   3.0, &
         200.0, 115.0,  20.0, &
         255.0, 200.0, 110.0], [3, 3])
    real :: t, c(3)

    t = max(0.0, min(1.0, level))
    if (phosphor == PHOSPHOR_GREEN) then
      if (t < 0.6) then
        c = green(:, 1) + (green(:, 2) - green(:, 1)) * (t / 0.6)
      else
        c = green(:, 2) + (green(:, 3) - green(:, 2)) * ((t - 0.6) / 0.4)
      end if
    else
      if (t < 0.6) then
        c = amber(:, 1) + (amber(:, 2) - amber(:, 1)) * (t / 0.6)
      else
        c = amber(:, 2) + (amber(:, 3) - amber(:, 2)) * ((t - 0.6) / 0.4)
      end if
    end if
    rgb = nint(c)
  end function phosphor_rgb

  !> Nearest xterm 256-color cube index (16..231) for an RGB triple.
  pure function rgb_to_256(rgb) result(idx)
    integer, intent(in) :: rgb(3)
    integer :: idx
    integer :: q(3)

    q = nint(real(max(0, min(255, rgb))) / 255.0 * 5.0)
    idx = 16 + 36 * q(1) + 6 * q(2) + q(3)
  end function rgb_to_256

  !> Foreground color sequence for the given mode ('' in plain mode).
  function fg_seq(mode, rgb) result(s)
    integer, intent(in) :: mode, rgb(3)
    character(len=:), allocatable :: s
    s = color_seq(mode, rgb, 38)
  end function fg_seq

  !> Background color sequence for the given mode ('' in plain mode).
  function bg_seq(mode, rgb) result(s)
    integer, intent(in) :: mode, rgb(3)
    character(len=:), allocatable :: s
    s = color_seq(mode, rgb, 48)
  end function bg_seq

  !> SGR reset ('' in plain mode).
  function reset_seq(mode) result(s)
    integer, intent(in) :: mode
    character(len=:), allocatable :: s
    if (mode == MODE_PLAIN) then
      s = ''
    else
      s = achar(27) // '[0m'
    end if
  end function reset_seq

  !> One character of a 10-step density ramp for a level in [0,1]. Used when
  !> colors are off, so the picture still reads.
  pure function density_char(level) result(ch)
    real, intent(in) :: level
    character(len=1) :: ch
    integer :: i

    i = 1 + int(max(0.0, min(1.0, level)) * real(len(density_ramp) - 1) + 0.5)
    ch = density_ramp(i:i)
  end function density_char

  function color_seq(mode, rgb, base) result(s)
    integer, intent(in) :: mode, rgb(3), base
    character(len=:), allocatable :: s
    character(len=32) :: buf

    select case (mode)
    case (MODE_TRUE)
      write(buf, '(i0,a,i0,a,i0,a,i0)') base, ';2;', rgb(1), ';', rgb(2), ';', rgb(3)
      s = achar(27) // '[' // trim(buf) // 'm'
    case (MODE_256)
      write(buf, '(i0,a,i0)') base, ';5;', rgb_to_256(rgb)
      s = achar(27) // '[' // trim(buf) // 'm'
    case default
      s = ''
    end select
  end function color_seq

end module swirltran_ansi
