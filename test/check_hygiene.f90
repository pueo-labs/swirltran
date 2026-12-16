!> Pure-Fortran source-hygiene gate (issue #6).
!>
!> Verifies the language rule across src/, app/, test/, and fpm.toml:
!> zero C bindings, zero OpenMP directives or runtime imports, and zero
!> external BLAS / cuTENSOR substitutions outside the single optional extras
!> module. Includes self-tests proving forbidden tokens are rejected.
program check_hygiene
  use swirltran_extras, only: extras_enabled
  implicit none

  integer :: failures, scanned, u, ios, ex_st, cmd_st, os_len
  character(len=256) :: fpath, tmp_list, tok_bind, tok_omp, tok_iso
  character(len=32) :: os_val, null_dev
  logical :: has_violation, is_win

  failures = 0
  scanned = 0

  ! Assemble forbidden tokens dynamically so this file stays clean itself.
  tok_iso  = 'iso_c' // '_binding'
  tok_bind = 'bind' // '(c)'
  tok_omp  = '!$' // 'omp simd'

  ! Self-tests: checker must reject forbidden tokens and accept clean lines.
  call expect(line_violates('  use, intrinsic :: ' // trim(tok_iso), .false.), &
       'self-test rejects C binding module')
  call expect(line_violates('  subroutine foo() ' // trim(tok_bind), .false.), &
       'self-test rejects C bind attribute')
  call expect(line_violates('  ' // trim(tok_omp), .false.), &
       'self-test rejects OpenMP simd directive')
  call expect(line_violates('  use omp' // '_lib', .false.), &
       'self-test rejects OpenMP runtime module import')
  call expect(line_violates('flags = "-f' // 'openmp"', .false.), &
       'self-test rejects OpenMP compile flag in manifest')
  call expect(line_violates('flags = "-fexternal' // '-blas64"', .false.), &
       'self-test rejects external BLAS substitution')
  call expect(line_violates('  use cutensor' // 'ex', .false.), &
       'self-test rejects cuTENSOR module substitution')
  call expect(.not. line_violates('  do concurrent (i = 1:n)', .false.), &
       'self-test accepts standard do concurrent')
  call expect(.not. line_violates('  use, intrinsic :: iso_fortran_env', .false.), &
       'self-test accepts iso_fortran_env')
  call expect(.not. line_violates('  use, intrinsic :: ' // trim(tok_iso), .true.), &
       'self-test allows C binding only inside designated extras module')
  call expect(core_seam_violates('  use swirltran_ansi, only: MODE_TRUE'), &
       'self-test rejects src/core import of swirltran_ansi')
  call expect(core_seam_violates('  use swirltran_tty, only: tty_state_t'), &
       'self-test rejects src/core import of swirltran_tty')
  call expect(core_seam_violates('  call execute_command_line("ls")'), &
       'self-test rejects execute_command_line in src/core')
  call expect(core_seam_violates('  error stop 1'), &
       'self-test rejects error stop in src/core')
  call expect(.not. core_seam_violates('  ! comment mentioning error stop or swirltran_tty'), &
       'self-test ignores comments in src/core seam check')

  ! Verify default build leaves optional extras disabled.
  call expect(.not. extras_enabled(), 'default build has extras disabled')

  ! Enumerate source files via git ls-files (portable across Linux, macOS, Windows),
  ! falling back to POSIX find if not in a git worktree.
  os_val = ''
  call get_environment_variable('OS', os_val, length=os_len)
  is_win = (os_len > 0 .and. index(os_val, 'Windows') > 0)
  if (is_win) then
    null_dev = 'NUL'
  else
    null_dev = '/dev/null'
  end if
  tmp_list = 'swirltran_hygiene_files.tmp'
  call execute_command_line( &
       'git ls-files src app test example fpm.toml > ' // trim(tmp_list) // ' 2>' // trim(null_dev), &
       wait=.true., exitstat=ex_st, cmdstat=cmd_st)
  if ((cmd_st /= 0 .or. ex_st /= 0) .and. (.not. is_win)) then
    call execute_command_line( &
         'find src app test example -type f > ' // trim(tmp_list) // ' 2>/dev/null', &
         wait=.true., exitstat=ex_st, cmdstat=cmd_st)
  end if

  open(newunit=u, file=trim(tmp_list), status='old', action='read', iostat=ios)
  if (ios /= 0) then
    write(*, '(a)') 'FAIL: could not open enumerated source list'
    error stop 1
  end if

  do
    read(u, '(a)', iostat=ios) fpath
    if (ios /= 0) exit
    if (len_trim(fpath) == 0) cycle
    call scan_file(trim(fpath), has_violation)
    scanned = scanned + 1
    call expect(.not. has_violation, 'hygiene clean: ' // trim(fpath))
  end do
  close(u, status='delete', iostat=ios)

  call expect(scanned >= 10, 'scanned at least 10 project files')

  if (failures > 0) then
    write(*, '(a,i0,a,i0,a)') 'check_hygiene: ', failures, ' failed (scanned ', scanned, ' files)'
    error stop 1
  end if
  write(*, '(a,i0,a)') 'check_hygiene: all passed (scanned ', scanned, ' files)'

contains

  subroutine scan_file(path, violated)
    character(len=*), intent(in) :: path
    logical, intent(out) :: violated
    integer :: fu, lios, lineno
    character(len=512) :: line
    logical :: is_extras, is_core, is_term, is_src_non_tty

    violated = .false.
    is_extras = (index(path, 'src/extras/swirltran_extras') > 0) .or. &
                (index(path, 'src\extras\swirltran_extras') > 0)
    is_core = (index(path, 'src/core/') > 0) .or. (index(path, 'src\core\') > 0)
    is_term = (index(path, 'src/term/') > 0) .or. (index(path, 'src\term\') > 0)
    is_src_non_tty = ((index(path, 'src/') == 1) .or. (index(path, 'src\') == 1)) .and. &
                     (index(path, 'swirltran_tty') == 0)

    open(newunit=fu, file=path, status='old', action='read', iostat=lios)
    if (lios /= 0) then
      write(*, '(a,a)') 'FAIL: could not open file ', path
      violated = .true.
      return
    end if
    lineno = 0
    do
      read(fu, '(a)', iostat=lios) line
      if (lios /= 0) exit
      lineno = lineno + 1
      if (line_violates(line, is_extras)) then
        write(*, '(a,a,a,i0,a,a)') 'HYGIENE VIOLATION in ', path, ':', lineno, ' -> ', trim(line)
        violated = .true.
      end if
      if (is_core) then
        if (core_seam_violates(line)) then
          write(*, '(a,a,a,i0,a,a)') 'CORE SEAM VIOLATION in ', path, ':', lineno, ' -> ', trim(line)
          violated = .true.
        end if
      end if
      if (is_term) then
        if (term_stop_violates(line)) then
          write(*, '(a,a,a,i0,a,a)') 'TERM STOP VIOLATION in ', path, ':', lineno, ' -> ', trim(line)
          violated = .true.
        end if
      end if
      if (is_src_non_tty) then
        if (non_tty_exec_violates(line)) then
          write(*, '(a,a,a,i0,a,a)') 'TTY SEAM VIOLATION in ', path, ':', lineno, ' -> ', trim(line)
          violated = .true.
        end if
      end if
    end do
    close(fu)
  end subroutine scan_file

  !> Strip trailing Fortran comment (outside quotes) and lowercase.
  pure function code_only_lower(line) result(code)
    character(len=*), intent(in) :: line
    character(len=len(line)) :: code
    integer :: i, bang
    logical :: in_sq, in_dq

    in_sq = .false.; in_dq = .false.; bang = 0
    do i = 1, len(line)
      if (line(i:i) == "'" .and. (.not. in_dq)) then
        in_sq = .not. in_sq
      else if (line(i:i) == '"' .and. (.not. in_sq)) then
        in_dq = .not. in_dq
      else if (line(i:i) == '!' .and. (.not. in_sq) .and. (.not. in_dq)) then
        bang = i
        exit
      end if
    end do
    if (bang > 0) then
      code = ''
      if (bang > 1) code(1:bang - 1) = to_lower(line(1:bang - 1))
    else
      code = to_lower(line)
    end if
  end function code_only_lower

  !> Enforce AGENTS.md seam: src/core/ never imports src/term/ or src/extras/,
  !> never calls execute_command_line, and never calls stop / error stop.
  pure function core_seam_violates(line) result(bad)
    character(len=*), intent(in) :: line
    logical :: bad
    character(len=len(line)) :: c, trimmed

    c = code_only_lower(line)
    trimmed = adjustl(c)
    bad = .false.
    if (index(c, 'swirltran_ansi') > 0 .or. index(c, 'swirltran_render') > 0 .or. &
        index(c, 'swirltran_plain') > 0 .or. index(c, 'swirltran_tty') > 0 .or. &
        index(c, 'swirltran_tui') > 0 .or. index(c, 'swirltran_gfx') > 0 .or. &
        index(c, 'swirltran_live') > 0 .or. index(c, 'swirltran_extras') > 0) bad = .true.
    if (index(c, 'execute_command_line') > 0) bad = .true.
    if (index(c, 'get_environment_variable') > 0) bad = .true.
    if (index(c, 'achar(27)') > 0) bad = .true.
    if (index(c, 'error stop') > 0) bad = .true.
    if (len_trim(trimmed) == 4 .and. trimmed(1:4) == 'stop') bad = .true.
    if (len_trim(trimmed) >= 5 .and. trimmed(1:5) == 'stop ') bad = .true.
  end function core_seam_violates

  !> Library modules in src/term/ must return status_t rather than calling stop.
  pure function term_stop_violates(line) result(bad)
    character(len=*), intent(in) :: line
    logical :: bad
    character(len=len(line)) :: c, trimmed

    c = code_only_lower(line)
    trimmed = adjustl(c)
    bad = .false.
    if (index(c, 'error stop') > 0) bad = .true.
    if (len_trim(trimmed) == 4 .and. trimmed(1:4) == 'stop') bad = .true.
    if (len_trim(trimmed) >= 5 .and. trimmed(1:5) == 'stop ') bad = .true.
  end function term_stop_violates

  !> Only src/term/swirltran_tty.f90 inside src/ may call execute_command_line.
  pure function non_tty_exec_violates(line) result(bad)
    character(len=*), intent(in) :: line
    logical :: bad
    character(len=len(line)) :: c
    c = code_only_lower(line)
    bad = (index(c, 'execute_command_line') > 0)
  end function non_tty_exec_violates

  pure function to_lower(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: i, ic

    do i = 1, len(s)
      ic = iachar(s(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        out(i:i) = achar(ic + 32)
      else
        out(i:i) = s(i:i)
      end if
    end do
  end function to_lower

  pure function line_violates(line, is_extras_file) result(bad)
    character(len=*), intent(in) :: line
    logical, intent(in) :: is_extras_file
    logical :: bad
    character(len=len(line)) :: low
    character(len=16) :: f1, f2, f3, f4, f5, f6, f7

    low = to_lower(line)

    f1 = 'iso_c' // '_binding'
    f2 = 'bind' // '(c'
    f3 = '!$' // 'omp'
    f4 = 'omp' // '_'
    f5 = '-f' // 'openmp'
    f6 = '-fexternal' // '-blas'
    f7 = 'cutensor' // 'ex'

    bad = .false.
    if (index(low, trim(f3)) > 0) bad = .true.
    if (index(low, trim(f4)) > 0) bad = .true.
    if (index(low, trim(f5)) > 0) bad = .true.
    if (index(low, trim(f6)) > 0) bad = .true.
    if (index(low, trim(f7)) > 0) bad = .true.

    if (.not. is_extras_file) then
      if (index(low, trim(f1)) > 0) bad = .true.
      if (index(low, trim(f2)) > 0) bad = .true.
    end if
  end function line_violates

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_hygiene
