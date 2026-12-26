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

  public :: EV_NONE, EV_KEY, EV_MOUSE, EV_RESIZE
  public :: KEY_TAB, KEY_ENTER, KEY_ESC, KEY_SPACE, KEY_BACKSPACE
  public :: KEY_UP, KEY_DOWN, KEY_RIGHT, KEY_LEFT, KEY_HOME, KEY_END, KEY_PGUP, KEY_PGDN
  public :: tty_state_t, tty_event_t
  public :: tty_query_env_size, tty_query_size, tty_query_pixel_size, tty_request_pixel_size
  public :: tty_probe_graphics, tty_is_ssh
  public :: tty_enter_display, tty_enter_raw
  public :: tty_set_vtime, tty_enable_mouse, tty_disable_mouse
  public :: tty_poll_byte, tty_poll_event, tty_restore
  public :: is_safe_path_dir, is_valid_stty_g, parse_sgr_mouse_seq, parse_ansi_key_seq
  public :: parse_xtwinops_pixels, parse_gfx_probe_reply
  public :: tty_sound_start, tty_sound_stop

  integer, parameter :: EV_NONE   = 0
  integer, parameter :: EV_KEY    = 1
  integer, parameter :: EV_MOUSE  = 2
  integer, parameter :: EV_RESIZE = 3

  integer, parameter :: KEY_TAB       = 9
  integer, parameter :: KEY_ENTER     = 13
  integer, parameter :: KEY_ESC       = 27
  integer, parameter :: KEY_SPACE     = 32
  integer, parameter :: KEY_BACKSPACE = 127
  integer, parameter :: KEY_UP        = 1001
  integer, parameter :: KEY_DOWN      = 1002
  integer, parameter :: KEY_RIGHT     = 1003
  integer, parameter :: KEY_LEFT      = 1004
  integer, parameter :: KEY_HOME      = 1005
  integer, parameter :: KEY_END       = 1006
  integer, parameter :: KEY_PGUP      = 1007
  integer, parameter :: KEY_PGDN      = 1008

  type :: tty_event_t
    integer :: kind = EV_NONE
    integer :: key_code = 0
    integer :: mouse_btn = 0
    integer :: mouse_col = 0
    integer :: mouse_row = 0
    logical :: mouse_press = .false.
  end type tty_event_t

  type :: tty_state_t
    logical :: alt_screen = .false.
    logical :: cursor_hidden = .false.
    logical :: raw_active = .false.
    logical :: tty_open = .false.
    logical :: mouse_enabled = .false.
    logical :: has_saved_stty = .false.
    integer :: tty_unit = -1
    integer :: vtime_tenths = 0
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

  !> Query real terminal dimensions: checks COLUMNS/LINES env first, then
  !> falls back to POSIX `stty size < /dev/tty` via hardened temp capture.
  !> Safe no-op (found = .false.) on Windows, pipes, or headless runs.
  subroutine tty_query_size(cols, rows, found)
    integer, intent(out) :: cols, rows
    logical, intent(out) :: found
    character(len=256) :: tmpdir, size_path
    character(len=512) :: cmd
    character(len=64) :: line
    character(len=32) :: os_val, rand_tag
    integer :: os_len, n, env_st, ex_st, cmd_st, u, ios, sp_pos, r, c
    integer(i64) :: clk, r1, r2
    type(rng_t) :: g
    logical :: ok_r, ok_c

    call tty_query_env_size(cols, rows, found)
    if (found) return

    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    if (os_len > 0 .and. index(os_val, 'Windows') > 0) return

    call get_environment_variable('TMPDIR', tmpdir, length=n, status=env_st)
    if (env_st /= 0 .or. n <= 0 .or. n > 180) then
      tmpdir = '/tmp'
    else
      tmpdir = tmpdir(1:n)
      if (.not. is_safe_path_dir(trim(tmpdir))) tmpdir = '/tmp'
    end if

    call system_clock(clk)
    call rng_seed(g, ieor(clk, int(z'5A3C9617', i64)))
    call rng_next_u32(g, r1)
    call rng_next_u32(g, r2)
    write(rand_tag, '(z8.8,a,z8.8)') r1, '_', r2
    size_path = trim(tmpdir) // '/swirltran_sz_' // trim(rand_tag) // '.tmp'

    cmd = "umask 077 && set -C && s=$(stty size 2>/dev/null < /dev/tty) && printf '%s\n' ""$s"" > '" // &
         trim(size_path) // "' 2>/dev/null"
    call execute_command_line(trim(cmd), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    if (cmd_st /= 0 .or. ex_st /= 0) return

    open(newunit=u, file=trim(size_path), status='old', action='read', iostat=ios)
    if (ios /= 0) return
    line = ''
    read(u, '(a)', iostat=ios) line
    close(u, status='delete', iostat=ex_st)
    if (ios /= 0) return

    line = adjustl(line)
    sp_pos = index(trim(line), ' ')
    if (sp_pos <= 1) return
    call parse_pos_int(line(1:sp_pos - 1), r, ok_r)
    call parse_pos_int(line(sp_pos + 1:), c, ok_c)
    if (.not. (ok_r .and. ok_c)) return
    if (r < 4 .or. r > 2048 .or. c < 8 .or. c > 2048) return

    cols = c
    rows = r
    found = .true.
  end subroutine tty_query_size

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
    character(len=32) :: os_val
    integer :: os_len

    st = status_ok()
    if (tty%raw_active) return
    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    if (os_len > 0 .and. index(os_val, 'Windows') > 0) then
      st = status_fail(STAT_IO_ERROR, 'Interactive POSIX tty unavailable on native Windows')
      return
    end if
    call get_environment_variable('TMPDIR', tmpdir, length=n, status=env_st)
    if (env_st /= 0 .or. n <= 0 .or. n > 180) then
      tmpdir = '/tmp'
    else
      tmpdir = tmpdir(1:n)
      if (.not. is_safe_path_dir(trim(tmpdir))) tmpdir = '/tmp'
    end if

    call system_clock(clk)
    call rng_seed(g, clk)
    call rng_next_u32(g, r1)
    call rng_next_u32(g, r2)
    write(rand_tag, '(z8.8,a,z8.8)') r1, '_', r2
    save_path = trim(tmpdir) // '/swirltran_tty_' // trim(rand_tag) // '.tmp'

    ! Capture stty -g in memory first so noclobber (set -C) never creates or deletes
    ! a pre-existing file if stty fails or if save_path already exists.
    cmd = "umask 077 && set -C && s=$(stty -g 2>/dev/null < /dev/tty) && printf '%s\n' ""$s"" > '" // &
         trim(save_path) // "' 2>/dev/null"
    call execute_command_line(trim(cmd), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    if (cmd_st /= 0 .or. ex_st /= 0) then
      st = status_fail(STAT_IO_ERROR, 'No POSIX tty available for stty -g')
      return
    end if

    open(newunit=u, file=trim(save_path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'Failed to read saved stty -g state')
      return
    end if
    tty%saved_stty = ''
    read(u, '(a)', iostat=ios) tty%saved_stty
    close(u, status='delete', iostat=ex_st)
    if (ios /= 0 .or. .not. is_valid_stty_g(tty%saved_stty)) then
      tty%saved_stty = ''
      st = status_fail(STAT_IO_ERROR, 'Saved stty -g state failed allowlist validation')
      return
    end if
    tty%has_saved_stty = .true.

    call execute_command_line('stty raw -echo min 0 time 0 2>/dev/null < /dev/tty', &
         wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    if (cmd_st /= 0 .or. ex_st /= 0) then
      call restore_saved_stty(tty)
      st = status_fail(STAT_IO_ERROR, 'Failed to set raw mode via stty')
      return
    end if
    tty%raw_active = .true.
    tty%vtime_tenths = 0

    open(newunit=tty%tty_unit, file='/dev/tty', access='stream', &
         form='unformatted', action='read', status='old', iostat=ios)
    if (ios /= 0) then
      tty%tty_unit = -1
      tty%tty_open = .false.
      call restore_saved_stty(tty)
      st = status_fail(STAT_IO_ERROR, 'Failed to open /dev/tty for stream read')
    else
      tty%tty_open = .true.
    end if
  end subroutine tty_enter_raw

  !> Set POSIX stty VTIME read timeout in tenths of a second (0=non-blocking, 1..5=kernel idle wait).
  !> Wakes immediately on keypress with ~0% CPU burn while paused or in --eco mode (100% pure Fortran).
  subroutine tty_set_vtime(tty, tenths)
    type(tty_state_t), intent(inout) :: tty
    integer, intent(in) :: tenths
    integer :: clamped, ex_st, cmd_st
    character(len=64) :: cmd

    if (.not. tty%raw_active) return
    clamped = max(0, min(5, tenths))
    if (clamped == tty%vtime_tenths) return
    write(cmd, '(a,i0,a)') 'stty raw -echo min 0 time ', clamped, ' 2>/dev/null < /dev/tty'
    call execute_command_line(trim(cmd), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    if (cmd_st == 0 .and. ex_st == 0) tty%vtime_tenths = clamped
  end subroutine tty_set_vtime

  !> Enable SGR 1006 button-drag mouse tracking (zero C, pure ANSI CSI).
  subroutine tty_enable_mouse(tty, unit_no)
    type(tty_state_t), intent(inout) :: tty
    integer, intent(in) :: unit_no
    integer :: ios
    character(len=1), parameter :: ESC = achar(27)

    if (tty%color_mode == MODE_PLAIN .or. (.not. tty%raw_active)) return
    write(unit_no, '(a)', advance='no', iostat=ios) ESC // '[?1002h' // ESC // '[?1006h'
    if (ios == 0) tty%mouse_enabled = .true.
    flush(unit_no, iostat=ios)
  end subroutine tty_enable_mouse

  !> Disable SGR 1006 mouse tracking cleanly.
  subroutine tty_disable_mouse(tty, unit_no)
    type(tty_state_t), intent(inout) :: tty
    integer, intent(in) :: unit_no
    integer :: ios
    character(len=1), parameter :: ESC = achar(27)

    if (.not. tty%mouse_enabled) return
    write(unit_no, '(a)', advance='no', iostat=ios) ESC // '[?1006l' // ESC // '[?1002l'
    tty%mouse_enabled = .false.
    flush(unit_no, iostat=ios)
  end subroutine tty_disable_mouse

  !> Parse SGR 1006 mouse sequence "ESC[<btn;col;rowM" (press/drag) or "...m" (release).
  pure subroutine parse_sgr_mouse_seq(seq, nlen, ev)
    character(len=*), intent(in) :: seq
    integer, intent(in) :: nlen
    type(tty_event_t), intent(out) :: ev
    integer :: i, field_idx, acc, d, vals(3)
    character(len=1) :: ch, fin
    logical :: has_digit

    ev = tty_event_t()
    if (nlen < 9 .or. nlen > 32 .or. nlen > len(seq)) return
    if (iachar(seq(1:1)) /= 27 .or. seq(2:2) /= '[' .or. seq(3:3) /= '<') return
    fin = seq(nlen:nlen)
    if (fin /= 'M' .and. fin /= 'm') return

    vals = -1
    field_idx = 1
    acc = 0
    has_digit = .false.
    do i = 4, nlen - 1
      ch = seq(i:i)
      if (ch == ';') then
        if (field_idx >= 3 .or. (.not. has_digit)) return
        vals(field_idx) = acc
        field_idx = field_idx + 1
        acc = 0
        has_digit = .false.
      else
        d = iachar(ch) - iachar('0')
        if (d < 0 .or. d > 9) return
        if (acc > 10000) return
        acc = acc * 10 + d
        has_digit = .true.
      end if
    end do
    if (field_idx /= 3 .or. (.not. has_digit)) return
    vals(3) = acc
    if (vals(1) < 0 .or. vals(1) > 255) return
    if (vals(2) < 1 .or. vals(2) > 4096) return
    if (vals(3) < 1 .or. vals(3) > 4096) return

    ev%kind = EV_MOUSE
    ev%mouse_btn = vals(1)
    ev%mouse_col = vals(2)
    ev%mouse_row = vals(3)
    ev%mouse_press = (fin == 'M')
  end subroutine parse_sgr_mouse_seq

  !> Decode standard ANSI CSI / SS3 navigation keys (arrows, Home/End, PgUp/PgDn).
  pure subroutine parse_ansi_key_seq(seq, nlen, ev)
    character(len=*), intent(in) :: seq
    integer, intent(in) :: nlen
    type(tty_event_t), intent(out) :: ev
    character(len=1) :: c2, fin

    ev = tty_event_t()
    if (nlen < 3 .or. nlen > 16 .or. nlen > len(seq)) return
    if (iachar(seq(1:1)) /= 27) return
    c2 = seq(2:2)
    if (c2 /= '[' .and. c2 /= 'O') return
    fin = seq(nlen:nlen)

    if (nlen == 3) then
      select case (fin)
      case ('A'); ev%kind = EV_KEY; ev%key_code = KEY_UP
      case ('B'); ev%kind = EV_KEY; ev%key_code = KEY_DOWN
      case ('C'); ev%kind = EV_KEY; ev%key_code = KEY_RIGHT
      case ('D'); ev%kind = EV_KEY; ev%key_code = KEY_LEFT
      case ('H'); ev%kind = EV_KEY; ev%key_code = KEY_HOME
      case ('F'); ev%kind = EV_KEY; ev%key_code = KEY_END
      end select
      return
    end if

    if (c2 == '[' .and. fin == '~' .and. nlen == 4) then
      select case (seq(3:3))
      case ('1', '7'); ev%kind = EV_KEY; ev%key_code = KEY_HOME
      case ('4', '8'); ev%kind = EV_KEY; ev%key_code = KEY_END
      case ('5');      ev%kind = EV_KEY; ev%key_code = KEY_PGUP
      case ('6');      ev%kind = EV_KEY; ev%key_code = KEY_PGDN
      end select
      return
    end if

    ! Modified CSI arrows such as ESC[1;5C / ESC[1;2A keep directional navigation usable.
    if (c2 == '[' .and. nlen >= 5 .and. seq(3:4) == '1;') then
      select case (fin)
      case ('A'); ev%kind = EV_KEY; ev%key_code = KEY_UP
      case ('B'); ev%kind = EV_KEY; ev%key_code = KEY_DOWN
      case ('C'); ev%kind = EV_KEY; ev%key_code = KEY_RIGHT
      case ('D'); ev%kind = EV_KEY; ev%key_code = KEY_LEFT
      case ('H'); ev%kind = EV_KEY; ev%key_code = KEY_HOME
      case ('F'); ev%kind = EV_KEY; ev%key_code = KEY_END
      end select
    end if
  end subroutine parse_ansi_key_seq

  !> Poll one keyboard, SGR 1006 mouse, or async XTWINOPS pixel-resize event.
  subroutine tty_poll_event(tty, ev)
    type(tty_state_t), intent(in) :: tty
    type(tty_event_t), intent(out) :: ev
    integer :: b, nbuf, k, rw, rh
    logical :: got, ok_r
    character(len=32) :: buf

    ev = tty_event_t()
    call tty_poll_byte(tty, b, got)
    if (.not. got) return

    if (b /= 27) then
      ev%kind = EV_KEY
      if (b == 10) then
        ev%key_code = KEY_ENTER
      else
        ev%key_code = b
      end if
      return
    end if

    ! Start of an escape sequence; drain remaining non-blocking bytes (up to 31).
    buf = ''
    buf(1:1) = achar(27)
    nbuf = 1
    do k = 2, 32
      call tty_poll_byte(tty, b, got)
      if (.not. got) exit
      nbuf = k
      buf(k:k) = achar(b)
      if (k >= 3 .and. ((b >= iachar('A') .and. b <= iachar('Z')) .or. &
                        (b >= iachar('a') .and. b <= iachar('z')) .or. &
                        b == iachar('~'))) exit
    end do

    if (nbuf == 1) then
      ev%kind = EV_KEY
      ev%key_code = KEY_ESC
      return
    end if
    if (nbuf >= 9 .and. buf(2:2) == '[' .and. buf(3:3) == '<') then
      call parse_sgr_mouse_seq(buf, nbuf, ev)
    else if (nbuf >= 9 .and. buf(2:4) == '[4;' .and. buf(nbuf:nbuf) == 't') then
      call parse_xtwinops_pixels(buf, nbuf, rw, rh, ok_r)
      if (ok_r) then
        ev%kind = EV_RESIZE
        ev%mouse_col = rw
        ev%mouse_row = rh
      end if
    else
      call parse_ansi_key_seq(buf, nbuf, ev)
    end if
  end subroutine tty_poll_event

  !> Send non-blocking XTWINOPS `CSI 14 t` pixel-size probe (reply parsed asynchronously
  !> as EV_RESIZE by tty_poll_event, with zero stty fork and zero dropped keypresses).
  subroutine tty_request_pixel_size(tty, out_u)
    type(tty_state_t), intent(in) :: tty
    integer, intent(in) :: out_u
    integer :: ios
    if ((.not. tty%raw_active) .or. (.not. tty%tty_open)) return
    write(out_u, '(a)', advance='no', iostat=ios) achar(27) // '[14t'
    flush(out_u, iostat=ios)
  end subroutine tty_request_pixel_size

  !> Parse XTWINOPS pixel-size reply `ESC [ 4 ; <height_px> ; <width_px> t`.
  pure subroutine parse_xtwinops_pixels(buf, nbuf, px_w, px_h, ok)
    character(len=*), intent(in) :: buf
    integer, intent(in) :: nbuf
    integer, intent(out) :: px_w, px_h
    logical, intent(out) :: ok
    integer :: p_esc, p1, p2, p_t, h_v, w_v
    logical :: ok_h, ok_w

    px_w = 0; px_h = 0; ok = .false.
    if (nbuf < 9) return
    p_esc = index(buf(1:nbuf), achar(27) // '[4;')
    if (p_esc <= 0) return
    p1 = p_esc + 3
    p2 = index(buf(p1 + 1:nbuf), ';')
    if (p2 <= 0) return
    p2 = p1 + p2
    p_t = index(buf(p2 + 1:nbuf), 't')
    if (p_t <= 0) return
    p_t = p2 + p_t
    if (p2 <= p1 + 1 .or. p_t <= p2 + 1) return

    call parse_pos_int(buf(p1 + 1:p2 - 1), h_v, ok_h)
    call parse_pos_int(buf(p2 + 1:p_t - 1), w_v, ok_w)
    if (ok_h .and. ok_w .and. w_v >= 64 .and. w_v <= 7680 .and. &
        h_v >= 64 .and. h_v <= 4320) then
      px_w = w_v
      px_h = h_v
      ok = .true.
    end if
  end subroutine parse_xtwinops_pixels

  !> Query real terminal text-area size in physical pixels via XTWINOPS `CSI 14 t`.
  !> Requires raw mode (`tty%raw_active .and. tty%tty_open`). Returns in ~1 ms on
  !> foot, kitty, ghostty, wezterm, iTerm2, and xterm, or falls back after 100 ms.
  subroutine tty_query_pixel_size(tty, out_u, px_w, px_h, found)
    type(tty_state_t), intent(inout) :: tty
    integer, intent(in) :: out_u
    integer, intent(out) :: px_w, px_h
    logical, intent(out) :: found
    character(len=48) :: buf
    integer :: ios, nbuf, b, prev_vt, k
    logical :: got

    px_w = 0; px_h = 0; found = .false.
    if ((.not. tty%raw_active) .or. (.not. tty%tty_open)) return

    ! Drain any pending stale input bytes before issuing the query.
    do k = 1, 64
      call tty_poll_byte(tty, b, got)
      if (.not. got) exit
    end do

    prev_vt = tty%vtime_tenths
    call tty_set_vtime(tty, 1)
    write(out_u, '(a)', advance='no', iostat=ios) achar(27) // '[14t'
    flush(out_u, iostat=ios)

    buf = ''
    nbuf = 0
    do k = 1, len(buf)
      call tty_poll_byte(tty, b, got)
      if (.not. got) exit
      nbuf = nbuf + 1
      buf(nbuf:nbuf) = achar(b)
      if (b == iachar('t') .and. index(buf(1:nbuf), achar(27) // '[4;') > 0) exit
    end do
    call tty_set_vtime(tty, prev_vt)
    if (nbuf >= 9) call parse_xtwinops_pixels(buf, nbuf, px_w, px_h, found)
  end subroutine tty_query_pixel_size

  !> Parse combined Kitty Graphics Query + VT100 Primary Device Attributes (DA1) reply.
  !> Kitty/Ghostty/WezTerm answer `ESC_Gi=31;OK ESC\`; Sixel terminals (foot, iTerm2,
  !> Windows Terminal, mlterm, xterm-vt340) include attribute `4` in `ESC[?Ps;...c`.
  pure subroutine parse_gfx_probe_reply(buf, nbuf, has_kitty, has_sixel)
    character(len=*), intent(in) :: buf
    integer, intent(in) :: nbuf
    logical, intent(out) :: has_kitty, has_sixel
    integer :: p_da, p_c, i, val
    logical :: in_num

    has_kitty = .false.
    has_sixel = .false.
    if (nbuf <= 0) return

    if (index(buf(1:nbuf), achar(27) // '_Gi=31;OK') > 0) then
      has_kitty = .true.
      return
    end if

    p_da = index(buf(1:nbuf), achar(27) // '[?')
    if (p_da <= 0) return
    p_c = index(buf(p_da + 3:nbuf), 'c')
    if (p_c <= 0) return
    p_c = p_da + 2 + p_c

    val = 0
    in_num = .false.
    do i = p_da + 3, p_c
      if (buf(i:i) >= '0' .and. buf(i:i) <= '9') then
        if (val < 1000000) val = val * 10 + (iachar(buf(i:i)) - iachar('0'))
        in_num = .true.
      else
        if (in_num .and. val == 4) then
          has_sixel = .true.
          return
        end if
        val = 0
        in_num = .false.
      end if
    end do
  end subroutine parse_gfx_probe_reply

  !> Detect whether the current process is attached to an SSH remote session.
  logical function tty_is_ssh() result(remote)
    character(len=16) :: v
    integer :: n1, n2, n3

    v = ''; n1 = 0; n2 = 0; n3 = 0
    call get_environment_variable('SSH_CONNECTION', v, length=n1)
    call get_environment_variable('SSH_CLIENT', v, length=n2)
    call get_environment_variable('SSH_TTY', v, length=n3)
    remote = (n1 > 0 .or. n2 > 0 .or. n3 > 0)
  end function tty_is_ssh

  !> Probe live terminal for Kitty Graphics or DEC Sixel support regardless of $TERM.
  !> Sends a 1x1 Kitty query followed by VT100 DA1 (`ESC[c`): both supporting and
  !> non-supporting terminals reply to DA1 in ~1 ms, avoiding unnecessary timeouts.
  subroutine tty_probe_graphics(tty, out_u, has_kitty, has_sixel)
    type(tty_state_t), intent(inout) :: tty
    integer, intent(in) :: out_u
    logical, intent(out) :: has_kitty, has_sixel
    character(len=128) :: buf
    character(len=1), parameter :: ESC = achar(27)
    integer :: ios, nbuf, b, prev_vt, k
    logical :: got

    has_kitty = .false.
    has_sixel = .false.
    if ((.not. tty%raw_active) .or. (.not. tty%tty_open)) return

    do k = 1, 64
      call tty_poll_byte(tty, b, got)
      if (.not. got) exit
    end do

    prev_vt = tty%vtime_tenths
    call tty_set_vtime(tty, 1)
    write(out_u, '(a)', advance='no', iostat=ios) &
         ESC // '_Gi=31,s=1,v=1,a=q,t=d,f=24;AAAA' // ESC // '\' // ESC // '[c'
    flush(out_u, iostat=ios)

    buf = ''
    nbuf = 0
    do k = 1, len(buf)
      call tty_poll_byte(tty, b, got)
      if (.not. got) exit
      nbuf = nbuf + 1
      buf(nbuf:nbuf) = achar(b)
      if (b == iachar('c') .and. index(buf(1:nbuf), ESC // '[?') > 0) exit
    end do
    call tty_set_vtime(tty, prev_vt)
    if (nbuf > 0) call parse_gfx_probe_reply(buf, nbuf, has_kitty, has_sixel)
  end subroutine tty_probe_graphics

  !> Poll one byte from /dev/tty in non-blocking raw mode.
  subroutine tty_poll_byte(tty, byte_val, got_byte)
    type(tty_state_t), intent(in) :: tty
    integer, intent(out) :: byte_val
    logical, intent(out) :: got_byte
    character(len=1) :: ch
    integer :: ios

    byte_val = -1
    got_byte = .false.
    if (.not. tty%raw_active .or. (.not. tty%tty_open)) return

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

    call tty_disable_mouse(tty, unit_no)
    if (tty%tty_open) then
      close(tty%tty_unit, iostat=ios)
      tty%tty_unit = -1
      tty%tty_open = .false.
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
      cmd = "stty '" // trim(tty%saved_stty) // "' 2>/dev/null < /dev/tty"
      call execute_command_line(trim(cmd), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
    tty%raw_active = .false.
    tty%has_saved_stty = .false.
    tty%saved_stty = ''
  end subroutine restore_saved_stty

  pure logical function is_safe_audio_token(s) result(ok)
    character(len=*), intent(in) :: s
    integer :: i, n, ic
    ok = .false.
    n = len_trim(s)
    if (n <= 0 .or. n > 240) return
    if (index(s(1:n), '..') > 0) return
    do i = 1, n
      ic = iachar(s(i:i))
      if (.not. ((ic >= iachar('A') .and. ic <= iachar('Z')) .or. &
                 (ic >= iachar('a') .and. ic <= iachar('z')) .or. &
                 (ic >= iachar('0') .and. ic <= iachar('9')) .or. &
                 s(i:i) == '/' .or. s(i:i) == '_' .or. s(i:i) == '-' .or. s(i:i) == '.')) return
    end do
    ok = .true.
  end function is_safe_audio_token

  !> Start background looping playback of a pure-Fortran synthesized WAV file
  !> via native OS audio tools (pw-play/paplay/aplay on Linux, afplay on macOS).
  subroutine tty_sound_start(wav_path, pid_path)
    character(len=*), intent(in) :: wav_path, pid_path
    character(len=900) :: cmd
    character(len=32) :: os_val
    integer :: os_len, cmd_st

    if (.not. (is_safe_audio_token(wav_path) .and. is_safe_audio_token(pid_path))) return
    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    if (os_len > 0 .and. index(os_val, 'Windows') > 0) return

    call tty_sound_stop(pid_path, '')
    ! Write both the background loop PID and the direct player child PID ($c) to pid_path
    ! so tty_sound_stop terminates both instantaneously without depending on shell trap timing.
    cmd = "sh -c ""p=''; for b in pw-play paplay aplay afplay; do command -v \$b >/dev/null 2>&1 && " // &
          "{ p=\$b; break; }; done; [ -n \""\$p\"" ] || exit 0; " // &
          "while [ -f " // trim(wav_path) // " ]; do " // &
          "\$p " // trim(wav_path) // " >/dev/null 2>&1 & c=\$!; " // &
          "printf '%s\n%s\n' \$\$ \$c > " // trim(pid_path) // "; " // &
          "wait \$c || break; done"" >/dev/null 2>&1 & echo $! > " // trim(pid_path)
    call execute_command_line(trim(cmd), wait=.true., cmdstat=cmd_st)
  end subroutine tty_sound_start

  !> Stop active background ambient audio cleanly and remove temporary PID/WAV files.
  subroutine tty_sound_stop(pid_path, wav_path)
    character(len=*), intent(in) :: pid_path, wav_path
    character(len=32) :: pid_str, os_val
    character(len=256) :: cmd
    integer :: u, ios, pid_v, os_len, ex_st, cmd_st, k
    integer :: pids(4), npids
    logical :: ex

    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    if (os_len > 0 .and. index(os_val, 'Windows') > 0) return

    if (len_trim(wav_path) > 0 .and. is_safe_audio_token(wav_path)) then
      inquire(file=trim(wav_path), exist=ex)
      if (ex) then
        open(newunit=u, file=trim(wav_path), status='old', iostat=ios)
        if (ios == 0) close(u, status='delete', iostat=ios)
      end if
    end if
    if (is_safe_audio_token(pid_path)) then
      inquire(file=trim(pid_path), exist=ex)
      if (ex) then
        npids = 0
        open(newunit=u, file=trim(pid_path), status='old', action='read', iostat=ios)
        if (ios == 0) then
          do k = 1, 4
            pid_str = ''
            read(u, '(a)', iostat=ios) pid_str
            if (ios /= 0) exit
            read(pid_str, *, iostat=ios) pid_v
            if (ios == 0 .and. pid_v > 1 .and. pid_v < 4194304) then
              npids = npids + 1
              pids(npids) = pid_v
            end if
          end do
          close(u, status='delete', iostat=ios)
          do k = 1, npids
            write(cmd, '(a,i0,a)') 'kill -TERM ', pids(k), ' 2>/dev/null'
            call execute_command_line(trim(cmd), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
          end do
        end if
      end if
    end if
  end subroutine tty_sound_stop

end module swirltran_tty
