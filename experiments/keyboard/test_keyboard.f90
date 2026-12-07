!> Wave 1 keyboard and terminal-size experiment (issue #4).
!>
!> Pure standard Fortran 2018 (builds with -std=f2018 -pedantic -Wall -Wextra,
!> zero C bindings). Run interactively in a real POSIX terminal or under a PTY
!> harness to test:
!>   1. Exact stty -g save and restore
!>   2. Non-blocking /dev/tty stream read: no-key -> key ('q') -> Ctrl-C (byte 3)
!>   3. Escape-code size query (CSI 18 t) and COLUMNS / LINES fallback
!>
!> Build: gfortran -std=f2018 -pedantic -Wall -Wextra test_keyboard.f90 -o test_keyboard
program test_keyboard
  use, intrinsic :: iso_fortran_env, only: output_unit, input_unit, int64, &
       compiler_version
  implicit none

  character(len=512) :: saved_stty, cmd
  character(len=256) :: save_path
  character(len=32) :: rtag
  character(len=64) :: reply, env_cols, env_rows
  character(len=1) :: ch
  integer :: u, tty_u, ios, ex_st, cmd_st, n_c, n_r, st_c, st_r
  integer :: polls_empty, got_key, got_ctrlc, rlen
  integer(int64) :: c_rate, c0, c_now
  logical :: has_saved, raw_on, fmt_recovered

  saved_stty = ''
  has_saved = .false.
  raw_on = .false.
  tty_u = -1
  call system_clock(c0)
  write(rtag, '(z16.16)') c0
  save_path = '/tmp/swirltran_kbd_' // trim(rtag) // '.tmp'

  write(output_unit, '(a,a)') 'compiler: ', compiler_version()

  ! Check COLUMNS / LINES environment fallback.
  call get_environment_variable('COLUMNS', env_cols, length=n_c, status=st_c)
  call get_environment_variable('LINES', env_rows, length=n_r, status=st_r)
  if (st_c == 0 .and. st_r == 0 .and. n_c > 0 .and. n_r > 0) then
    write(output_unit, '(a,a,a,a)') 'env_size: ', trim(env_cols), 'x', trim(env_rows)
  else
    write(output_unit, '(a)') 'env_size: unset (will use fixed default)'
  end if

  ! Save exact tty state via stty -g with umask 077 and noclobber.
  cmd = "umask 077 && set -C && stty -g < /dev/tty > '" // trim(save_path) // "' 2>/dev/null"
  call execute_command_line(trim(cmd), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
  if (cmd_st /= 0 .or. ex_st /= 0) then
    write(output_unit, '(a)') 'stty_save: NO_TTY (run inside a real terminal or PTY)'
    stop
  end if

  open(newunit=u, file=trim(save_path), status='old', action='read', iostat=ios)
  if (ios == 0) then
    read(u, '(a)', iostat=ios) saved_stty
    close(u, status='delete', iostat=ios)
    has_saved = (len_trim(saved_stty) > 0)
  end if
  if (.not. has_saved) then
    write(output_unit, '(a)') 'stty_save: FAIL'
    error stop 1
  end if

  ! Enter raw mode with non-blocking min 0 time 0.
  call execute_command_line('stty raw -echo min 0 time 0 < /dev/tty 2>/dev/null', &
       wait=.true., exitstat=ex_st, cmdstat=cmd_st)
  if (cmd_st /= 0 .or. ex_st /= 0) then
    call restore_tty()
    write(output_unit, '(a)') 'stty_raw: FAIL'
    error stop 1
  end if
  raw_on = .true.

  ! Test 1: formatted non-blocking read on input_unit.
  read(input_unit, '(a)', advance='no', iostat=ios) ch
  read(input_unit, '(a)', advance='no', iostat=ios) ch
  fmt_recovered = (ios == 0 .or. ios == -1)

  ! Test 2: stream read on /dev/tty (poll for up to 2.0 seconds).
  open(newunit=tty_u, file='/dev/tty', access='stream', form='unformatted', &
       action='read', status='old', iostat=ios)
  if (ios /= 0) then
    call restore_tty()
    write(output_unit, '(a)') 'stream_open: FAIL'
    error stop 1
  end if

  ! Send CSI 18 t size query (terminal may reply ESC[8;rows;colst).
  write(output_unit, '(a)', advance='no') achar(27) // '[18t'
  flush(output_unit)

  polls_empty = 0
  got_key = -1
  got_ctrlc = -1
  reply = ''
  rlen = 0
  call system_clock(count_rate=c_rate)
  call system_clock(c0)

  do
    read(tty_u, iostat=ios) ch
    if (ios == 0) then
      if (iachar(ch) == 3) then
        got_ctrlc = 3
        exit
      else if (iachar(ch) == 113) then
        got_key = 113
      else if (rlen < len(reply)) then
        rlen = rlen + 1
        reply(rlen:rlen) = ch
      end if
    else
      polls_empty = polls_empty + 1
    end if
    call system_clock(c_now)
    if (real(c_now - c0) / real(c_rate) >= 2.0) exit
  end do

  call restore_tty()

  write(output_unit, '(a,l1)') 'formatted_route_recovered: ', fmt_recovered
  write(output_unit, '(a,i0)') 'stream_empty_polls: ', polls_empty
  write(output_unit, '(a,i0)') 'stream_got_q_byte: ', got_key
  write(output_unit, '(a,i0)') 'stream_got_ctrlc_byte: ', got_ctrlc
  write(output_unit, '(a,i0)') 'csi18t_reply_bytes: ', rlen

contains

  subroutine restore_tty()
    integer :: r_ios, r_ex, r_cmd
    character(len=600) :: rcmd

    if (tty_u >= 0) then
      close(tty_u, iostat=r_ios)
      tty_u = -1
    end if
    if (has_saved .and. (raw_on .or. len_trim(saved_stty) > 0)) then
      rcmd = "stty '" // trim(saved_stty) // "' < /dev/tty 2>/dev/null"
      call execute_command_line(trim(rcmd), wait=.true., exitstat=r_ex, cmdstat=r_cmd)
      raw_on = .false.
    end if
  end subroutine restore_tty

end program test_keyboard
