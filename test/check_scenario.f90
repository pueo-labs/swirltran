!> Wave 7 namelist scenario loader, recorded input replay, and Puget Sound
!> offline scene-pack round-trip verification (ROADMAP Wave 7, issue #12).
program check_scenario
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_scenario, only: scenario_cfg_t, input_log_t, &
       scenario_read_nml, input_log_clear, input_log_append, &
       input_log_write, input_log_read, input_log_poll_frame
  use swirltran_grid, only: BC_WALL
  use swirltran_smoke, only: smoke_sim_t, smoke_init, smoke_destroy, &
       smoke_init_plume, smoke_step, smoke_checksum
  use swirltran_advect, only: ADV_MACCORMACK
  use swirltran_pressure, only: PRES_EXACT_DCT
  use swirltran_scene, only: scene_pack_t, scene_read, scene_destroy
  use swirltran_scene_gen, only: generate_scene_pack
  implicit none

  integer :: failures

  failures = 0
  call test_shipped_namelists()
  call test_namelist_rejections()
  call test_recorded_input_replay()
  call test_puget_sound_offline_pack()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_scenario: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_scenario: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_shipped_namelists()
    type(scenario_cfg_t) :: cfg
    type(status_t) :: st

    call scenario_read_nml('scenarios/smoke.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'smoke', 'read scenarios/smoke.nml')
    call scenario_read_nml('scenarios/thermal.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'thermal', 'read scenarios/thermal.nml')
    call scenario_read_nml('scenarios/karman.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'karman', 'read scenarios/karman.nml')
    call scenario_read_nml('scenarios/cyclone.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'cyclone', 'read scenarios/cyclone.nml')
    call scenario_read_nml('scenarios/kh.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'kh', 'read scenarios/kh.nml')
    call scenario_read_nml('scenarios/rt.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'rt' .and. &
         abs(cfg%atwood - 0.25_dp) < 1.0e-12_dp, 'read scenarios/rt.nml')
    call scenario_read_nml('scenarios/fujiwhara.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'fujiwhara', 'read scenarios/fujiwhara.nml')
    call scenario_read_nml('scenarios/gyre.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'gyre', 'read scenarios/gyre.nml')
    call scenario_read_nml('scenarios/jupiter.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'jupiter', 'read scenarios/jupiter.nml')
    call scenario_read_nml('scenarios/shallow_water.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'shallow-water', 'read scenarios/shallow_water.nml')
    call scenario_read_nml('scenarios/tsunami.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'tsunami', 'read scenarios/tsunami.nml')
    call scenario_read_nml('scenarios/lava.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'lava' .and. &
         trim(cfg%theme) == 'thermal', 'read scenarios/lava.nml')
    call scenario_read_nml('scenarios/vortex3d.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'vortex3d' .and. &
         trim(cfg%theme) == 'ice', 'read scenarios/vortex3d.nml')
    call scenario_read_nml('scenarios/runup.nml', cfg, st)
    call expect(status_is_ok(st) .and. trim(cfg%mode) == 'runup' .and. &
         trim(cfg%theme) == 'ice', 'read scenarios/runup.nml')
  end subroutine test_shipped_namelists

  subroutine test_namelist_rejections()
    type(scenario_cfg_t) :: cfg
    type(status_t) :: st
    integer :: u

    call scenario_read_nml('../evil.nml', cfg, st)
    call expect(.not. status_is_ok(st), 'reject path traversal in scenario_read_nml')

    open(newunit=u, file='build_bad_ver.nml', status='replace', action='write')
    write(u, '(a)') '&swirltran_scenario format_version=99, mode=''smoke'' /'
    close(u)
    call scenario_read_nml('build_bad_ver.nml', cfg, st)
    call expect(.not. status_is_ok(st), 'reject unsupported format_version=99')
    open(newunit=u, file='build_bad_ver.nml', status='old')
    close(u, status='delete')
  end subroutine test_namelist_rejections

  subroutine test_recorded_input_replay()
    type(input_log_t) :: log1, log2
    type(status_t) :: st
    logical :: ok, got
    integer :: kc
    integer(i64) :: ck1, ck2

    call input_log_clear(log1)
    call input_log_append(log1, 5, iachar('p'), ok); call expect(ok, 'append pause')
    call input_log_append(log1, 8, iachar('.'), ok); call expect(ok, 'append single-step')
    call input_log_append(log1, 10, iachar('p'), ok); call expect(ok, 'append unpause')
    call input_log_append(log1, 12, iachar('+'), ok); call expect(ok, 'append pulse')
    call input_log_append(log1, 18, iachar('q'), ok); call expect(ok, 'append quit')

    call input_log_write('build_replay_test.log', log1, st)
    call expect(status_is_ok(st), 'input_log_write succeeds')
    call input_log_read('build_replay_test.log', log2, st)
    call expect(status_is_ok(st) .and. log2%count == 5, 'input_log_read round-trips 5 events')

    ck1 = run_replayed_smoke_session(log1)
    ck2 = run_replayed_smoke_session(log2)
    call expect(ck1 == ck2 .and. ck1 /= 0_i64, &
         'replayed input file reproduces interactive session bit-for-bit')

    ! Clean temp file.
    call input_log_poll_frame(log2, 999, kc, got)
    block
      integer :: u
      open(newunit=u, file='build_replay_test.log', status='old')
      close(u, status='delete')
    end block
  end subroutine test_recorded_input_replay

  integer(i64) function run_replayed_smoke_session(log_in)
    type(input_log_t), intent(in) :: log_in
    type(input_log_t) :: log
    type(smoke_sim_t) :: sim
    type(status_t) :: st
    integer :: f, kc, mid_x
    logical :: paused, do_step, found

    log = log_in
    log%cursor = 1
    call smoke_init(sim, 32, 24, 1.0_sp / 24.0_sp, 0.025_sp, BC_WALL, &
         ADV_MACCORMACK, PRES_EXACT_DCT, st, seed=42_i64)
    call smoke_init_plume(sim, 42_i64)
    paused = .false.
    mid_x = 16
    do f = 1, 25
      do_step = .not. paused
      call input_log_poll_frame(log, f, kc, found)
      if (found) then
        if (kc == iachar('p')) then
          paused = .not. paused
          do_step = .not. paused
        else if (kc == iachar('.')) then
          do_step = .true.
        else if (kc == iachar('+')) then
          sim%grid%dye(mid_x - 2:mid_x + 2, 2:5) = 1.0_sp
        else if (kc == iachar('q')) then
          exit
        end if
      end if
      if (do_step) call smoke_step(sim)
    end do
    run_replayed_smoke_session = smoke_checksum(sim)
    call smoke_destroy(sim)
  end function run_replayed_smoke_session

  subroutine test_puget_sound_offline_pack()
    type(scene_pack_t) :: sc
    type(status_t) :: st
    character(len=8) :: ck
    character(len=32) :: os_val
    integer :: ex_st, cmd_st, os_len
    logical :: is_win

    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    is_win = (os_len > 0 .and. index(os_val, 'Windows') > 0)
    if (is_win) then
      call execute_command_line('if not exist build_pscz_pack mkdir build_pscz_pack', &
           wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    else
      call execute_command_line('mkdir -p build_pscz_pack', wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
    call generate_scene_pack('puget_sound_pscz', 'build_pscz_pack', 48, 32, 6, ck, st)
    call expect(status_is_ok(st), 'generate_scene_pack puget_sound_pscz succeeds')
    call scene_read(sc, 'build_pscz_pack', st)
    call expect(status_is_ok(st), 'scene_read puget_sound_pscz verifies header + checksum')
    call expect(trim(sc%scene_kind) == 'showcase' .and. sc%nfields == 4 .and. sc%nt == 6 .and. &
         index(sc%source_desc, 'Synthetic schematic; no archived data') > 0, &
         'puget_sound_pscz metadata explicitly marks synthetic schematic')
    call scene_destroy(sc)
    if (is_win) then
      call execute_command_line('if exist build_pscz_pack rmdir /s /q build_pscz_pack', &
           wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    else
      call execute_command_line('rm -rf build_pscz_pack', wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
  end subroutine test_puget_sound_offline_pack

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_scenario
