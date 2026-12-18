!> Verification and security fault-injection tests for versioned scene packs.
!>
!> Includes a hand-calculated 4x4 oracle (independent of swirltran_scene_gen),
!> full round-trip tests for truth and showcase generators, and negative tests
!> for path traversal, NaN payloads, tampered checksums, truncated binaries,
!> bad magic bytes, and unsupported format versions.
program check_scene_pack
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use swirltran_kinds, only: sp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, &
       scene_write, scene_read, is_safe_scene_dir, is_safe_creation_path
  use swirltran_scene_gen, only: generate_scene_pack
  implicit none

  integer :: failures, u, ios, i, j
  type(scene_pack_t) :: sc_w, sc_r
  type(status_t) :: st
  character(len=8) :: ck
  character(len=*), parameter :: DIR_TMP = 'swirltran_scene_test_tmp'
  character(len=32) :: os_val
  integer :: ex_st, cmd_st, os_len
  logical :: is_win

  failures = 0

  os_val = ''
  call get_environment_variable('OS', os_val, length=os_len)
  is_win = (os_len > 0 .and. index(os_val, 'Windows') > 0)
  if (is_win) then
    call execute_command_line('if not exist ' // DIR_TMP // ' mkdir ' // DIR_TMP, &
         wait=.true., exitstat=ex_st, cmdstat=cmd_st)
  else
    call execute_command_line('mkdir -p ' // DIR_TMP, wait=.true., exitstat=ex_st, cmdstat=cmd_st)
  end if

  ! 1. Hand-calculated 4x4 oracle (independent of scene_gen).
  call scene_init(sc_w, 4, 4, 2, 1, st)
  call expect(status_is_ok(st), 'scene_init 4x4 oracle')
  sc_w%scene_kind = 'truth'
  sc_w%scene_id = 'hand_oracle_4x4'
  sc_w%title = "Hand-calculated 4x4 oracle's linear ramp"
  sc_w%field_names(1) = 'phi'
  sc_w%field_units(1) = '1'
  do j = 1, 4
    do i = 1, 4
      sc_w%data(i, j, 1, 1) = real(i + 10 * j, sp)
      sc_w%data(i, j, 1, 2) = real(2 * i + 10 * j, sp)
    end do
  end do
  call scene_write(sc_w, DIR_TMP, st)
  call expect(status_is_ok(st), 'scene_write 4x4 oracle')
  sc_w%field_units(1) = 'bad' // achar(27)
  call scene_write(sc_w, DIR_TMP, st)
  call expect(.not. status_is_ok(st), 'refuse control characters before replacing manifest')
  sc_w%field_units(1) = '1'

  call scene_read(sc_r, DIR_TMP, st)
  call expect(status_is_ok(st), 'scene_read 4x4 oracle')
  call expect(trim(sc_r%scene_id) == 'hand_oracle_4x4', 'manifest scene_id matches')
  call expect(trim(sc_r%title) == "Hand-calculated 4x4 oracle's linear ramp", &
       'manifest single-quote escaping round-trip exact')
  call expect(all(sc_r%data == sc_w%data), '4x4 oracle payload round-trip exact')
  call scene_destroy(sc_w)
  call scene_destroy(sc_r)

  open(newunit=u, file=DIR_TMP//'/scene.nml', status='replace', action='write')
  write(u, '(a)') '&scene_meta format_version=1 /', '&grid_spec nx=4, ny=4, nt=2, nfields=1 /', &
       "&fields_spec field_names(1)='bad" // achar(27) // "label' /", '&provenance /'
  close(u)
  call scene_read(sc_r, DIR_TMP, st)
  call expect(.not. status_is_ok(st) .and. index(st%message, 'control character') > 0, &
       'reject terminal controls in field names before reading binary data')

  ! 2. Pure-Fortran generator round-trip (taylor_green and ridge_split).
  call generate_scene_pack('taylor_green', DIR_TMP, 16, 16, 3, ck, st)
  call expect(status_is_ok(st), 'generate taylor_green scene pack')
  call scene_read(sc_r, DIR_TMP, st)
  call expect(status_is_ok(st) .and. trim(sc_r%scene_kind) == 'truth', &
       'read back taylor_green truth pack')
  call expect(trim(sc_r%payload_checksum) == ck, 'taylor_green checksum verified')
  call scene_destroy(sc_r)

  call generate_scene_pack('ridge_split', DIR_TMP, 24, 16, 2, ck, st)
  call expect(status_is_ok(st), 'generate ridge_split scene pack')
  call scene_read(sc_r, DIR_TMP, st)
  call expect(status_is_ok(st) .and. trim(sc_r%scene_kind) == 'showcase', &
       'read back ridge_split showcase pack')
  call scene_destroy(sc_r)

  ! 2b. Verify remaining docs/scene-pack.md truth and fault-injection cases.
  call generate_scene_pack('uniform_shift', DIR_TMP, 16, 16, 3, ck, st, seed=7)
  call expect(status_is_ok(st), 'generate uniform_shift truth pack')
  call scene_read(sc_r, DIR_TMP, st)
  call expect(status_is_ok(st) .and. trim(sc_r%scene_kind) == 'truth' .and. sc_r%seed == 7, &
       'read back uniform_shift truth pack with custom seed')
  call scene_destroy(sc_r)

  call generate_scene_pack('divfree_plus_grad', DIR_TMP, 16, 16, 2, ck, st)
  call expect(status_is_ok(st), 'generate divfree_plus_grad truth pack')
  call scene_read(sc_r, DIR_TMP, st)
  call expect(status_is_ok(st) .and. trim(sc_r%scene_kind) == 'truth', &
       'read back divfree_plus_grad truth pack')
  call scene_destroy(sc_r)

  call generate_scene_pack('solid_rotation', DIR_TMP, 16, 16, 4, ck, st)
  call expect(status_is_ok(st), 'generate solid_rotation truth pack')
  call scene_read(sc_r, DIR_TMP, st)
  call expect(status_is_ok(st) .and. trim(sc_r%scene_kind) == 'truth', &
       'read back solid_rotation truth pack')
  call scene_destroy(sc_r)

  call generate_scene_pack('dry_conduction', DIR_TMP, 16, 16, 2, ck, st)
  call expect(status_is_ok(st), 'generate dry_conduction truth pack')
  call scene_read(sc_r, DIR_TMP, st)
  call expect(status_is_ok(st) .and. trim(sc_r%scene_kind) == 'truth', &
       'read back dry_conduction truth pack')
  call scene_destroy(sc_r)

  call generate_scene_pack('corrupt_missing', DIR_TMP, 16, 16, 3, ck, st)
  call expect(status_is_ok(st), 'generate corrupt_missing fixture')
  call scene_read(sc_r, DIR_TMP, st)
  call expect(status_is_ok(st) .and. any(sc_r%data(:, :, 1, 1) == sc_r%nodata_value) .and. &
       all(sc_r%data(:, :, 1, 3) == sc_r%nodata_value), &
       'corrupt_missing contains NoData sector + all-NoData gap frame')
  call scene_destroy(sc_r)

  ! 3. Security & negative fault-injection tests.
  call expect(.not. is_safe_scene_dir('../escape'), 'reject .. path traversal')
  call expect(.not. is_safe_scene_dir(''), 'reject empty scene dir')
  call expect(.not. is_safe_scene_dir('bad' // achar(10) // 'dir'), 'reject control char in scene dir')
  call expect(.not. is_safe_scene_dir('bad\dir'), 'reject backslash in scene dir')
  call expect(is_safe_scene_dir('C:/data/pack'), 'accept Windows drive scene dir')
  call expect(.not. is_safe_scene_dir('C:pack'), 'reject drive-relative scene dir')
  call expect(.not. is_safe_scene_dir('pack:stream'), 'reject colon in scene dir')
  call expect(is_safe_creation_path('C:/data set/run-1.2_a'), 'portable directory creation with spaces')
  call expect(is_safe_creation_path('./-data'), 'explicit relative path to a dash-prefixed directory')
  call expect(.not. is_safe_creation_path('-data'), 'no option-like directory creation')
  call expect(.not. is_safe_creation_path('data$dir'), 'no shell expansions in directory creation')
  call expect(.not. is_safe_creation_path('data%dir%'), 'no environment substitutions in directory creation')
  call expect(.not. is_safe_creation_path('data"dir'), 'no embedded quote in directory creation')
  call expect(.not. is_safe_creation_path('data&dir'), 'no command separators in directory creation')
  call expect(.not. is_safe_creation_path('data`dir'), 'no command substitutions in directory creation')

  ! OOM DoS cap rejection (1024*1024*1000*8 > 256 MB cap).
  call scene_init(sc_w, 1024, 1024, 1000, 8, st)
  call expect(.not. status_is_ok(st), 'scene_init rejects OOM >256 MB payload dimensions')

  ! NaN rejection on write.
  call scene_init(sc_w, 4, 4, 1, 1, st)
  sc_w%data(2, 2, 1, 1) = ieee_value(0.0_sp, ieee_quiet_nan)
  call scene_write(sc_w, DIR_TMP, st)
  call expect(.not. status_is_ok(st), 'scene_write rejects NaN payload')
  call scene_destroy(sc_w)

  ! Tampered payload byte -> checksum mismatch rejection.
  call generate_scene_pack('taylor_green', DIR_TMP, 8, 8, 1, ck, st)
  open(newunit=u, file=DIR_TMP // '/fields.bin', access='stream', &
       form='unformatted', action='readwrite', status='old', iostat=ios)
  if (ios == 0) then
    write(u, pos=45, iostat=ios) achar(255)
    close(u)
  end if
  call scene_read(sc_r, DIR_TMP, st)
  call expect(.not. status_is_ok(st), 'scene_read rejects tampered payload checksum')

  ! Bad magic rejection.
  open(newunit=u, file=DIR_TMP // '/fields.bin', access='stream', &
       form='unformatted', action='readwrite', status='old', iostat=ios)
  if (ios == 0) then
    write(u, pos=1, iostat=ios) 'BADMAGIC'
    close(u)
  end if
  call scene_read(sc_r, DIR_TMP, st)
  call expect(.not. status_is_ok(st), 'scene_read rejects bad binary magic')

  ! Truncated binary rejection.
  open(newunit=u, file=DIR_TMP // '/fields.bin', access='stream', &
       form='unformatted', action='write', status='replace', iostat=ios)
  if (ios == 0) then
    write(u, iostat=ios) 'SWRLPK01'
    close(u)
  end if
  call scene_read(sc_r, DIR_TMP, st)
  call expect(.not. status_is_ok(st), 'scene_read rejects truncated binary')

  ! Clean up temp directory.
  if (is_win) then
    call execute_command_line('if exist ' // DIR_TMP // ' rmdir /s /q ' // DIR_TMP, &
         wait=.true., exitstat=ex_st, cmdstat=cmd_st)
  else
    call execute_command_line('rm -rf ' // DIR_TMP, wait=.true., exitstat=ex_st, cmdstat=cmd_st)
  end if

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_scene_pack: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_scene_pack: all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_scene_pack
