!> Isolated terminal lifecycle and POSIX stty controller (issue #4).
!>
!> This is the sole module in swirltran allowed to invoke stty through
!> standard Fortran 2008 execute_command_line. Saves exact prior tty state via
!> stty -g before raw mode and restores that exact saved state plus cursor,
!> colours, and alternate screen on normal and handled-error exits.
!>
!> Security contract:
!>   - TMPDIR is strictly allowlisted ([A-Za-z0-9_./-], no "..") before shell use.
!>   - Temp file uses randomized suffix + umask 077 + POSIX noclobber (set -C).
!>   - Saved stty -g string is strictly allowlisted ([0-9a-fA-F:=-]) before restore.
module swirltran_tty
  use swirltran_kinds, only: i64
  use swirltran_rng, only: rng_t, rng_seed, rng_next_u32
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_IO_ERROR
  use swirltran_ansi, only: MODE_PLAIN, alt_screen_on, alt_screen_off, &
       cursor_hide, cursor_show, reset_seq
  implicit none
  private

  public :: tty_state_t
  public :: tty_query_env_size, tty_enter_display, tty_enter_raw
  public :: tty_poll_byte, tty_restore
  public :: is_safe_path_dir, is_valid_stty_g

  type :: tty_state_t
    logical :: alt_screen = .false.
    logical :: cursor_hidden = .false.
    logical :: raw_active = .false.
    logical :: has_saved_stty = .false.
    integer :: tty_unit = -1
    integer :: color_mode = MODE_PLAIN
    character(len=512) :: saved_stty = ''
  end type tty_state_t

contains

  !> Allowlist validator for a temp directory path passed to POSIX sh.
  pure function is_safe_path_dir(path) result(ok)
    character(len=*), intent(in) :: path
    logical :: ok
    integer :: i, n, ic
    character(len=1) :: ch

    n = len_trim(path)
    ok = .false.
    if (n <= 0 .or. n > 180) return
    if (path(1:1) /= '/') return
    if (index(path(1:n), '..') > 0) return

    do i = 1, n
      ch = path(i:i)
      ic = iachar(ch)
      if (.not. ( &
           (ic >= iachar('a') .and. ic <= iachar('z')) .or. &
           (ic >= iachar('A') .and. ic <= iachar('Z')) .or. &
           (ic >= iachar('0') .and. ic <= iachar('9')) .or. &
           ch == '/' .or. ch == '_' .or. ch == '.' .or. ch == '-')) return
    end do
    ok = .true.
  end function is_safe_path_dir

  !> Allowlist validator for stty -g output (Linux colon-hex and BSD gfmt1).
  pure function is_valid_stty_g(s) result(ok)
    character(len=*), intent(in) :: s
    logical :: ok
    integer :: i, n, ic
    character(len=1) :: ch

    n = len_trim(s)
    ok = .false.
    if (n < 5 .or. n > 500) return
    if (s(1:1) == '-') return
    if (index(s(1:n), ':') == 0) return

    do i = 1, n
      ch = s(i:i)
      ic = iachar(ch)
      if (.not. ( &
           (ic >= iachar('0') .and. ic <= iachar('9')) .or. &
           (ic >= iachar('a') .and. ic <= iachar('z')) .or. &
           (ic >= iachar('A') .and. ic <= iachar('Z')) .or. &
           ch == ':' .or. ch == '=' .or. ch == '-')) return
    end do
    ok = .true.
  end function is_valid_stty_g

  !> Strict positive ASCII integer parser (rejects list-directed '/' bypass).
  pure subroutine parse_pos_int(s, val, ok)
    character(len=*), intent(in) :: s
    integer, intent(out) :: val
    logical, intent(out) :: ok
    integer :: i, i1, i2, d

    val = 0; ok = .false.
    i1 = 1
    do
      if (i1 > len(s)) exit
      if (s(i1:i1) /= ' ') exit
      i1 = i1 + 1
    end do
    i2 = len_trim(s)
    if (i1 > i2 .or. i2 - i1 + 1 > 9) return
    do i = i1, i2
      d = iachar(s(i:i)) - iachar('0')
      if (d < 0 .or. d > 9) return
      val = val * 10 + d
    end do
    ok = (val > 0)
  end subroutine parse_pos_int

  !> Read terminal columns and lines from COLUMNS / LINES environment variables.
  subroutine tty_query_env_size(cols, rows, found)
    integer, intent(out) :: cols, rows
    logical, intent(out) :: found
    character(len=32) :: sval
    integer :: n, stat, c, r
    logical :: ok_c, ok_r

    cols = 0
    rows = 0
    found = .false.

    call get_environment_variable('COLUMNS', sval, length=n, status=stat)
    if (stat /= 0 .or. n <= 0 .or. n > len(sval)) return
    call parse_pos_int(sval(1:n), c, ok_c)
    if (.not. ok_c .or. c > 2048) return

    call get_environment_variable('LINES', sval, length=n, status=stat)
    if (stat /= 0 .or. n <= 0 .or. n > len(sval)) return
    call parse_pos_int(sval(1:n), r, ok_r)
    if (.not. ok_r .or. r > 2048) return

    cols = c
    rows = r
    found = .true.
  end subroutine tty_query_env_size

  !> Enter alternate screen and hide cursor for finite or interactive rendering.
  subroutine tty_enter_display(tty, unit_no, color_mode, use_alt)
    type(tty_state_t), intent(inout) :: tty
    integer, intent(in) :: unit_no, color_mode
    logical, intent(in) :: use_alt
    integer :: ios

    tty%color_mode = color_mode
    if (color_mode == MODE_PLAIN) return

    if (use_alt) then
      write(unit_no, '(a)', advance='no', iostat=ios) alt_screen_on()
      if (ios == 0) tty%alt_screen = .true.
    end if
    write(unit_no, '(a)', advance='no', iostat=ios) cursor_hide()
    if (ios == 0) tty%cursor_hidden = .true.
    flush(unit_no, iostat=ios)
  end subroutine tty_enter_display

  !> Save exact tty settings via stty -g and enable raw non-blocking polling.
  !> Safe no-op with STAT_IO_ERROR if no POSIX /dev/tty is attached.
  subroutine tty_enter_raw(tty, st)
    type(tty_state_t), intent(inout) :: tty
    type(status_t), intent(out) :: st
    character(len=256) :: tmpdir, save_path
    character(len=512) :: cmd
    character(len=32) :: rand_tag
    integer :: n, env_st, ex_st, cmd_st, u, ios
    integer(i64) :: clk, r1, r2
    type(rng_t) :: g
    logical :: fexist

    st = status_ok()
    call get_environment_variable('TMPDIR', tmpdir, length=n, status=env_st)
    if (env_st /= 0 .or. n <= 0) then
      tmpdir = '/tmp'
    else
      tmpdir = tmpdir(1:min(n, 180))
      if (.not. is_safe_path_dir(trim(tmpdir))) tmpdir = '/tmp'
    end if

    call system_clock(clk)
    call rng_seed(g, clk)
    call rng_next_u32(g, r1)
    call rng_next_u32(g, r2)
    write(rand_tag, '(z8.8,a,z8.8)') r1, '_', r2
    save_path = trim(tmpdir) // '/swirltran_tty_' // trim(rand_tag) // '.tmp'

    cmd = "umask 077 && set -C && stty -g < /dev/tty > '" // &
         trim(save_path) // "' 2>/dev/null"
    call execute_command_line(trim(cmd), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    if (cmd_st /= 0 .or. ex_st /= 0) then
      inquire(file=trim(save_path), exist=fexist)
      if (fexist) then
        open(newunit=u, file=trim(save_path), status='old', iostat=ios)
        if (ios == 0) close(u, status='delete', iostat=ios)
      end if
      st = status_fail(STAT_IO_ERROR, 'No POSIX tty available for stty -g')
      return
    end if

    open(newunit=u, file=trim(save_path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'Failed to read saved stty -g state')
      return
    end if
    read(u, '(a)', iostat=ios) tty%saved_stty
    close(u, status='delete', iostat=ios)
    if (.not. is_valid_stty_g(tty%saved_stty)) then
      tty%saved_stty = ''
      st = status_fail(STAT_IO_ERROR, 'Saved stty -g state failed allowlist validation')
      return
    end if
    tty%has_saved_stty = .true.

    call execute_command_line('stty raw -echo min 0 time 0 < /dev/tty 2>/dev/null', &
         wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    if (cmd_st /= 0 .or. ex_st /= 0) then
      call restore_saved_stty(tty)
      st = status_fail(STAT_IO_ERROR, 'Failed to set raw mode via stty')
      return
    end if
    tty%raw_active = .true.

    open(newunit=tty%tty_unit, file='/dev/tty', access='stream', &
         form='unformatted', action='read', status='old', iostat=ios)
    if (ios /= 0) then
      tty%tty_unit = -1
      call restore_saved_stty(tty)
      st = status_fail(STAT_IO_ERROR, 'Failed to open /dev/tty for stream read')
    end if
  end subroutine tty_enter_raw

  !> Poll one byte from /dev/tty in non-blocking raw mode.
  subroutine tty_poll_byte(tty, byte_val, got_byte)
    type(tty_state_t), intent(in) :: tty
    integer, intent(out) :: byte_val
    logical, intent(out) :: got_byte
    character(len=1) :: ch
    integer :: ios

    byte_val = -1
    got_byte = .false.
    if (.not. tty%raw_active .or. tty%tty_unit < 0) return

    read(tty%tty_unit, iostat=ios) ch
    if (ios == 0) then
      byte_val = iachar(ch)
      got_byte = .true.
    end if
  end subroutine tty_poll_byte

  !> Restore exact saved stty -g state, close /dev/tty, reset SGR, show cursor,
  !> and leave alternate screen. Safe to call multiple times.
  subroutine tty_restore(tty, unit_no)
    type(tty_state_t), intent(inout) :: tty
    integer, intent(in) :: unit_no
    integer :: ios

    if (tty%tty_unit >= 0) then
      close(tty%tty_unit, iostat=ios)
      tty%tty_unit = -1
    end if
    if (tty%raw_active .or. tty%has_saved_stty) then
      call restore_saved_stty(tty)
    end if

    if (tty%color_mode /= MODE_PLAIN) then
      write(unit_no, '(a)', advance='no', iostat=ios) reset_seq(tty%color_mode)
    end if
    if (tty%cursor_hidden) then
      write(unit_no, '(a)', advance='no', iostat=ios) cursor_show()
      tty%cursor_hidden = .false.
    end if
    if (tty%alt_screen) then
      write(unit_no, '(a)', advance='no', iostat=ios) alt_screen_off()
      tty%alt_screen = .false.
    end if
    flush(unit_no, iostat=ios)
  end subroutine tty_restore

  subroutine restore_saved_stty(tty)
    type(tty_state_t), intent(inout) :: tty
    character(len=600) :: cmd
    integer :: ex_st, cmd_st

    if (tty%has_saved_stty .and. is_valid_stty_g(tty%saved_stty)) then
      cmd = "stty '" // trim(tty%saved_stty) // "' < /dev/tty 2>/dev/null"
      call execute_command_line(trim(cmd), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
    tty%raw_active = .false.
    tty%has_saved_stty = .false.
    tty%saved_stty = ''
  end subroutine restore_saved_stty

end module swirltran_tty
