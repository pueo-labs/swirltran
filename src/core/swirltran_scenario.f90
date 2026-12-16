!> Wave 7 standard Fortran 2018 namelist scenario loader and recorded input
!> replay log (ROADMAP Wave 7).
!>
!> - Scenario files use plain-text standard namelist `&swirltran_scenario ... /`
!>   with `#` or `!` comment lines and mandatory `format_version = 1`.
!> - Recorded input logs use plain-text `SWIRLTRAN_INPUT_V1` header followed by
!>   `frame key_code` records so interactive sessions reproduce bit-for-bit.
module swirltran_scenario
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, &
       STAT_INVALID_ARG, STAT_IO_ERROR, STAT_FORMAT_ERROR
  implicit none
  private

  public :: SCENARIO_FORMAT_VERSION, MAX_INPUT_EVENTS
  public :: scenario_cfg_t, input_event_t, input_log_t
  public :: scenario_defaults, scenario_read_nml, is_safe_file_path, example_path, example_dir
  public :: input_log_clear, input_log_append, input_log_read, input_log_write
  public :: input_log_poll_frame

  integer, parameter :: SCENARIO_FORMAT_VERSION = 1
  integer, parameter :: MAX_INPUT_EVENTS = 4096

  type :: scenario_cfg_t
    integer :: format_version = SCENARIO_FORMAT_VERSION
    character(len=32) :: mode = 'smoke'
    character(len=32) :: theme = 'amber'
    character(len=32) :: display = 'oled'
    character(len=32) :: advection = 'maccormack'
    character(len=32) :: pressure = 'dct'
    integer :: nx = 160
    integer :: ny = 96
    integer :: fps = 30
    integer :: frames = 120
    integer :: hysteresis = 4
    integer :: seed = 42
    real(dp) :: ra = 1.2e5_dp
    real(dp) :: pr = 0.7_dp
    real(dp) :: re = 100.0_dp
    real(dp) :: beta = 2.0_dp
    real(dp) :: ri = 0.04_dp
    real(dp) :: atwood = 0.25_dp
    real(sp) :: afterglow_ms = 0.0_sp
  end type scenario_cfg_t

  type :: input_event_t
    integer :: frame = 0
    integer :: key_code = 0
  end type input_event_t

  type :: input_log_t
    integer :: count = 0
    integer :: cursor = 1
    type(input_event_t) :: events(MAX_INPUT_EVENTS)
  end type input_log_t

contains

  pure function is_safe_file_path(path) result(ok)
    character(len=*), intent(in) :: path
    logical :: ok
    integer :: n, i, ic

    n = len_trim(path)
    ok = (n > 0 .and. n <= 220 .and. index(path(1:n), '..') == 0 .and. &
          index(path(1:n), '\') == 0 .and. colon_is_drive_or_absent(path(1:n)) .and. &
          index(path(1:n), '//') == 0)
    if (.not. ok) return
    do i = 1, n
      ic = iachar(path(i:i))
      if (ic < 32 .or. (ic >= 127 .and. ic <= 159)) then
        ok = .false.; return
      end if
    end do
  end function is_safe_file_path

  !> A colon is allowed only as a Windows drive prefix "X:/".
  pure function colon_is_drive_or_absent(path) result(ok)
    character(len=*), intent(in) :: path
    logical :: ok
    integer :: n, ic, colon_at

    n = len(path)
    colon_at = index(path, ':')
    if (colon_at == 0) then
      ok = .true.
      return
    end if
    ok = .false.
    if (n < 3 .or. colon_at /= 2) return
    if (path(3:3) /= '/') return
    if (index(path(3:), ':') > 0) return
    ic = iachar(path(1:1))
    ok = (ic >= iachar('A') .and. ic <= iachar('Z')) .or. &
         (ic >= iachar('a') .and. ic <= iachar('z'))
  end function colon_is_drive_or_absent

  !> Resolve only missing, validated examples for read-only access. The
  !> working directory wins, and output paths are never redirected.
  function example_path(path, examples) result(resolved)
    character(len=*), intent(in) :: path
    character(len=*), intent(in), optional :: examples
    character(len=:), allocatable :: resolved
    logical :: exists

    resolved = trim(path)
    if (.not.present(examples)) return
    if (len_trim(examples) == 0) return
    if (index(path, 'scenarios/') /= 1 .or. len_trim(path) <= 10) return
    if (.not.is_safe_file_path(path) .or. index(path(11:), '/') /= 0) return
    inquire(file=resolved, exist=exists)
    if (.not.exists) resolved = trim(examples) // '/' // resolved
  end function example_path

  !> Resolve a bundled scene-pack directory under scenarios/<name>/ when missing in CWD.
  function example_dir(path, examples) result(resolved)
    character(len=*), intent(in) :: path
    character(len=*), intent(in), optional :: examples
    character(len=:), allocatable :: resolved
    logical :: exists

    resolved = trim(path)
    if (.not. present(examples)) return
    if (len_trim(examples) == 0) return
    if (index(path, 'scenarios/') /= 1 .or. len_trim(path) <= 10) return
    if (.not. is_safe_file_path(path) .or. index(path(11:), '/') /= 0) return
    inquire(file=resolved // '/scene.nml', exist=exists)
    if (.not. exists) then
      inquire(file=trim(examples) // '/' // resolved // '/scene.nml', exist=exists)
      if (exists) resolved = trim(examples) // '/' // resolved
    end if
  end function example_dir

  pure function sanitize_nml_token(s) result(out)
    character(len=*), intent(in) :: s
    character(len=32) :: out
    character(len=32) :: tmp
    integer :: i, ic

    tmp = adjustl(s)
    out = ''
    do i = 1, min(len_trim(tmp), len(out))
      ic = iachar(tmp(i:i))
      if (ic >= 32 .and. ic <= 126) then
        out(i:i) = tmp(i:i)
      else
        out(i:i) = '?'
      end if
    end do
  end function sanitize_nml_token

  pure subroutine scenario_defaults(cfg)
    type(scenario_cfg_t), intent(out) :: cfg
    cfg%format_version = SCENARIO_FORMAT_VERSION
    cfg%mode = 'smoke'
    cfg%theme = 'amber'
    cfg%display = 'oled'
    cfg%advection = 'maccormack'
    cfg%pressure = 'dct'
    cfg%nx = 160; cfg%ny = 96; cfg%fps = 30; cfg%frames = 120
    cfg%hysteresis = 4; cfg%seed = 42
    cfg%ra = 1.2e5_dp; cfg%pr = 0.7_dp; cfg%re = 100.0_dp; cfg%beta = 2.0_dp
    cfg%ri = 0.04_dp; cfg%atwood = 0.25_dp
    cfg%afterglow_ms = 0.0_sp
  end subroutine scenario_defaults

  !> Read and validate a versioned Fortran namelist scenario file.
  subroutine scenario_read_nml(path, cfg, st, examples)
    character(len=*), intent(in), optional :: examples
    character(len=*), intent(in) :: path
    character(len=:), allocatable :: resolved
    type(scenario_cfg_t), intent(out) :: cfg
    type(status_t), intent(out) :: st
    integer :: u, ios
    integer :: format_version, nx, ny, fps, frames, hysteresis, seed
    character(len=32) :: mode, theme, display, advection, pressure
    real(dp) :: ra, pr, re, beta, ri, atwood
    real(sp) :: afterglow_ms

    namelist /swirltran_scenario/ format_version, mode, theme, display, advection, pressure, &
         nx, ny, fps, frames, hysteresis, seed, ra, pr, re, beta, ri, atwood, afterglow_ms

    st = status_ok()
    call scenario_defaults(cfg)
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'scenario_read_nml: unsafe file path')
      return
    end if

    format_version = -1
    mode = cfg%mode; theme = cfg%theme; display = cfg%display
    advection = cfg%advection; pressure = cfg%pressure
    nx = cfg%nx; ny = cfg%ny; fps = cfg%fps; frames = cfg%frames
    hysteresis = cfg%hysteresis; seed = cfg%seed
    ra = cfg%ra; pr = cfg%pr; re = cfg%re; beta = cfg%beta
    ri = cfg%ri; atwood = cfg%atwood
    afterglow_ms = cfg%afterglow_ms

    resolved = example_path(path, examples)
    open(newunit=u, file=resolved, status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'scenario_read_nml: cannot open ' // trim(path))
      return
    end if
    read(u, nml=swirltran_scenario, iostat=ios)
    close(u)
    if (ios /= 0) then
      st = status_fail(STAT_FORMAT_ERROR, 'scenario_read_nml: invalid &swirltran_scenario namelist')
      return
    end if

    if (format_version /= SCENARIO_FORMAT_VERSION) then
      st = status_fail(STAT_FORMAT_ERROR, 'scenario_read_nml: unsupported or missing format_version (expected 1)')
      return
    end if
    if (nx < 8 .or. nx > 4096 .or. ny < 8 .or. ny > 4096 .or. mod(ny, 2) /= 0) then
      st = status_fail(STAT_INVALID_ARG, 'scenario_read_nml: invalid nx/ny (even ny in 8..4096 required)')
      return
    end if
    if (fps < 1 .or. fps > 240 .or. frames < 1 .or. frames > 100000) then
      st = status_fail(STAT_INVALID_ARG, 'scenario_read_nml: fps/frames out of range')
      return
    end if
    if (.not. ieee_is_finite(ra) .or. .not. ieee_is_finite(pr) .or. &
        .not. ieee_is_finite(re) .or. .not. ieee_is_finite(beta) .or. &
        .not. ieee_is_finite(ri) .or. .not. ieee_is_finite(atwood) .or. &
        .not. ieee_is_finite(afterglow_ms)) then
      st = status_fail(STAT_INVALID_ARG, 'scenario_read_nml: non-finite physics parameter')
      return
    end if
    if (ra < 1.0e-2_dp .or. ra > 1.0e9_dp .or. &
        pr < 1.0e-3_dp .or. pr > 1.0e4_dp .or. &
        re <= 0.1_dp .or. re > 1.0e5_dp .or. &
        abs(beta) > 1.0e4_dp .or. ri < 0.0_dp .or. ri > 10.0_dp .or. &
        atwood <= 0.0_dp .or. atwood > 1.0_dp .or. &
        afterglow_ms < 0.0_sp .or. afterglow_ms > 60000.0_sp) then
      st = status_fail(STAT_INVALID_ARG, 'scenario_read_nml: physics parameters out of range')
      return
    end if

    cfg%format_version = format_version
    cfg%mode = sanitize_nml_token(mode)
    cfg%theme = sanitize_nml_token(theme)
    cfg%display = sanitize_nml_token(display)
    cfg%advection = sanitize_nml_token(advection)
    cfg%pressure = sanitize_nml_token(pressure)
    cfg%nx = nx; cfg%ny = ny; cfg%fps = fps; cfg%frames = frames
    cfg%hysteresis = max(0, min(64, hysteresis))
    cfg%seed = seed
    cfg%ra = ra; cfg%pr = pr; cfg%re = re; cfg%beta = beta
    cfg%ri = ri; cfg%atwood = atwood
    cfg%afterglow_ms = max(0.0_sp, min(60000.0_sp, afterglow_ms))
  end subroutine scenario_read_nml

  pure subroutine input_log_clear(log)
    type(input_log_t), intent(out) :: log
    log%count = 0
    log%cursor = 1
  end subroutine input_log_clear

  pure subroutine input_log_append(log, frame, key_code, ok)
    type(input_log_t), intent(inout) :: log
    integer, intent(in) :: frame, key_code
    logical, intent(out) :: ok

    ok = .false.
    if (log%count >= MAX_INPUT_EVENTS) return
    if (frame < 0 .or. key_code < 1 .or. key_code > 126) return
    log%count = log%count + 1
    log%events(log%count)%frame = frame
    log%events(log%count)%key_code = key_code
    ok = .true.
  end subroutine input_log_append

  !> Write recorded interactive input events in plain-text SWIRLTRAN_INPUT_V1 format.
  subroutine input_log_write(path, log, st)
    character(len=*), intent(in) :: path
    type(input_log_t), intent(in) :: log
    type(status_t), intent(out) :: st
    integer :: u, ios, k

    st = status_ok()
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'input_log_write: unsafe path')
      return
    end if
    open(newunit=u, file=trim(path), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'input_log_write: cannot open ' // trim(path))
      return
    end if
    write(u, '(a)', iostat=ios) 'SWIRLTRAN_INPUT_V1'
    write(u, '(a)', iostat=ios) '# frame  key_ascii'
    do k = 1, log%count
      write(u, '(i0,1x,i0)', iostat=ios) log%events(k)%frame, log%events(k)%key_code
      if (ios /= 0) exit
    end do
    close(u)
    if (ios /= 0) st = status_fail(STAT_IO_ERROR, 'input_log_write: write failed')
  end subroutine input_log_write

  !> Read recorded interactive input events from SWIRLTRAN_INPUT_V1 file.
  subroutine input_log_read(path, log, st)
    character(len=*), intent(in) :: path
    type(input_log_t), intent(out) :: log
    type(status_t), intent(out) :: st
    integer, parameter :: MAX_LOG_LINES = 100000
    integer :: u, ios, fr, kc, nlines
    character(len=128) :: line
    logical :: ok, saw_hdr, ok_pair

    st = status_ok()
    call input_log_clear(log)
    if (.not. is_safe_file_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'input_log_read: unsafe path')
      return
    end if
    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'input_log_read: cannot open ' // trim(path))
      return
    end if

    saw_hdr = .false.
    nlines = 0
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      nlines = nlines + 1
      if (nlines > MAX_LOG_LINES) then
        close(u)
        st = status_fail(STAT_FORMAT_ERROR, 'input_log_read: file exceeds maximum line cap')
        return
      end if
      line = adjustl(line)
      if (len_trim(line) == 0) cycle
      if (line(1:1) == '#' .or. line(1:1) == '!') cycle
      if (.not. saw_hdr) then
        if (trim(line) /= 'SWIRLTRAN_INPUT_V1') then
          close(u)
          st = status_fail(STAT_FORMAT_ERROR, 'input_log_read: missing SWIRLTRAN_INPUT_V1 header')
          return
        end if
        saw_hdr = .true.
        cycle
      end if
      call parse_two_nonneg_ints(trim(line), fr, kc, ok_pair)
      if (.not. ok_pair) then
        close(u)
        st = status_fail(STAT_FORMAT_ERROR, 'input_log_read: malformed event line')
        return
      end if
      call input_log_append(log, fr, kc, ok)
      if (.not. ok) then
        close(u)
        st = status_fail(STAT_FORMAT_ERROR, 'input_log_read: invalid frame/key or event cap exceeded')
        return
      end if
    end do
    close(u)
    if (.not. saw_hdr) then
      st = status_fail(STAT_FORMAT_ERROR, 'input_log_read: empty input file')
    end if
    log%cursor = 1
  end subroutine input_log_read

  !> Strict parser for two whitespace-separated non-negative integers (rejects '/').
  pure subroutine parse_two_nonneg_ints(s, a, b, ok)
    character(len=*), intent(in) :: s
    integer, intent(out) :: a, b
    logical, intent(out) :: ok
    integer :: i, n, d, nd1, nd2

    a = 0; b = 0; ok = .false.
    n = len_trim(s)
    i = 1
    do
      if (i > n) exit
      if (s(i:i) /= ' ' .and. iachar(s(i:i)) /= 9) exit
      i = i + 1
    end do
    nd1 = 0
    do
      if (i > n) exit
      d = iachar(s(i:i)) - iachar('0')
      if (d < 0 .or. d > 9) exit
      nd1 = nd1 + 1
      if (nd1 > 9) return
      a = a * 10 + d
      i = i + 1
    end do
    if (nd1 == 0 .or. i > n) return
    if (s(i:i) /= ' ' .and. iachar(s(i:i)) /= 9) return
    do
      if (i > n) exit
      if (s(i:i) /= ' ' .and. iachar(s(i:i)) /= 9) exit
      i = i + 1
    end do
    nd2 = 0
    do
      if (i > n) exit
      d = iachar(s(i:i)) - iachar('0')
      if (d < 0 .or. d > 9) exit
      nd2 = nd2 + 1
      if (nd2 > 9) return
      b = b * 10 + d
      i = i + 1
    end do
    if (nd2 == 0 .or. i <= n) return
    ok = .true.
  end subroutine parse_two_nonneg_ints

  !> Pop the next recorded event scheduled at or before `frame`.
  pure subroutine input_log_poll_frame(log, frame, key_code, found)
    type(input_log_t), intent(inout) :: log
    integer, intent(in) :: frame
    integer, intent(out) :: key_code
    logical, intent(out) :: found

    found = .false.
    key_code = 0
    if (log%cursor <= log%count) then
      if (log%events(log%cursor)%frame <= frame) then
        key_code = log%events(log%cursor)%key_code
        log%cursor = log%cursor + 1
        found = .true.
      end if
    end if
  end subroutine input_log_poll_frame

end module swirltran_scenario
