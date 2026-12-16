!> Security and robustness checks for Wave 1 modules.
!>
!> Verifies shell-injection allowlists in swirltran_tty, NaN/Inf resilience in
!> swirltran_palette, oversized-grid rejection in swirltran_render, and HUD
!> terminal-escape sanitization.
program check_security
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, &
       ieee_positive_inf, ieee_negative_inf
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: THEME_AMBER, quantize_level, tonemap_optical, &
       apply_persistence
  use swirltran_ansi, only: MODE_TRUE, density_char
  use swirltran_render, only: renderer_t, renderer_init, renderer_destroy, &
       renderer_build_frame, renderer_frame_slice, MAX_RENDER_W
  use swirltran_tty, only: EV_NONE, EV_MOUSE, tty_event_t, &
       is_safe_path_dir, is_valid_stty_g, parse_sgr_mouse_seq
  use swirltran_png, only: is_safe_png_path
  use swirltran_scene_display, only: scene_sanitize_ascii, is_valid_sha256_hex
  use swirltran_scenario, only: is_safe_file_path, scenario_cfg_t, input_log_t, &
       scenario_read_nml, input_log_read
  use swirltran_convect, only: convect_sim_t, convect_init
  use swirltran_moist, only: moist_sim_t, moist_init
  use swirltran_advect, only: ADV_MACCORMACK
  implicit none

  integer :: failures, u, ios
  real(sp) :: nan_v, pinf_v, ninf_v, f_small(4, 4)
  type(renderer_t) :: r
  type(status_t) :: st
  type(scenario_cfg_t) :: scfg
  type(input_log_t) :: ilog
  type(convect_sim_t) :: csim
  type(moist_sim_t) :: msim
  type(tty_event_t) :: mev
  character(len=:), allocatable :: frame_s, san_s
  character(len=32) :: evil_hud, mseq
  character(len=1) :: dch

  failures = 0

  ! 1. Path allowlist for TMPDIR (CWE-78 / CWE-22).
  call expect(is_safe_path_dir('/tmp'), 'accept /tmp')
  call expect(is_safe_path_dir('/var/tmp/user_1-dir'), 'accept clean subdir')
  call expect(.not. is_safe_path_dir('relative/tmp'), 'reject relative path')
  call expect(.not. is_safe_path_dir('/tmp/../etc'), 'reject path traversal')
  call expect(.not. is_safe_path_dir('/tmp/$(id)'), 'reject command substitution')
  call expect(.not. is_safe_path_dir('/tmp/;rm -rf /'), 'reject semicolon')
  call expect(.not. is_safe_path_dir('/tmp/a b'), 'reject spaces')
  call expect(.not. is_safe_path_dir('/tmp/"quoted"'), 'reject quotes')

  ! 2. Saved stty -g allowlist (Linux colon-hex and macOS/BSD gfmt1).
  call expect(is_valid_stty_g('500:5:bf:8a3b:3:1c:7f:15:4:0:1:0:11:13:1a:0:12:f:17:16:0'), &
       'accept Linux stty -g')
  call expect(is_valid_stty_g('gfmt1:cflag=4b00:iflag=6b02:ispeed=38400:ospeed=38400'), &
       'accept BSD/macOS stty -g')
  call expect(.not. is_valid_stty_g(''), 'reject empty stty -g')
  call expect(.not. is_valid_stty_g('500:5; id'), 'reject semicolon injection')
  call expect(.not. is_valid_stty_g('500:5$(whoami)'), 'reject subshell injection')
  call expect(.not. is_valid_stty_g("500:5' || id"), 'reject single-quote injection')
  call expect(.not. is_valid_stty_g('500:5`id`'), 'reject backtick injection')
  call expect(.not. is_valid_stty_g('-raw:500:5'), 'reject leading dash option injection in stty -g')

  ! 3. NaN / Inf safety in palette quantization, tone map, and persistence.
  nan_v  = ieee_value(0.0_sp, ieee_quiet_nan)
  pinf_v = ieee_value(0.0_sp, ieee_positive_inf)
  ninf_v = ieee_value(0.0_sp, ieee_negative_inf)
  call expect(quantize_level(nan_v) == 0, 'quantize NaN -> 0')
  call expect(quantize_level(pinf_v) == 0, 'quantize +Inf -> 0')
  call expect(quantize_level(ninf_v) == 0, 'quantize -Inf -> 0')
  call expect(tonemap_optical(nan_v, 2.0_sp) == 0.0_sp, 'tonemap NaN -> 0')
  call expect(apply_persistence(nan_v, 0.5_sp, 0.8_sp) == 0.5_sp, 'persistence NaN prev safe')
  call expect(apply_persistence(0.5_sp, nan_v, 0.8_sp) == 0.4_sp, 'persistence NaN curr safe')

  ! 4. Oversized or odd grid rejection in renderer_init (prevents int32 overflow / OOM).
  call renderer_init(r, MAX_RENDER_W + 1, 16, MODE_TRUE, THEME_AMBER, st)
  call expect(.not. status_is_ok(st), 'reject width > MAX_RENDER_W')
  call renderer_init(r, 16, 15, MODE_TRUE, THEME_AMBER, st)
  call expect(.not. status_is_ok(st), 'reject odd height')

  ! 5. HUD control-character / escape-injection sanitization.
  call renderer_init(r, 4, 4, MODE_TRUE, THEME_AMBER, st, use_sync=.false.)
  f_small = 0.25_sp
  evil_hud = 'A' // achar(27) // 'B' // achar(7)
  call renderer_build_frame(r, f_small, evil_hud)
  frame_s = renderer_frame_slice(r)
  call expect(index(frame_s, 'A B ') > 0, 'HUD strips ESC and BEL control bytes')
  call expect(index(frame_s, achar(7)) == 0, 'frame contains zero BEL bytes')
  call renderer_destroy(r)

  ! 6. Wave 12 security regressions: untrusted scene text, PNG path, SHA-256 hex,
  !    list-directed '/' bypass, NaN namelists, density_char(NaN), and ny=0 div-by-zero.
  san_s = scene_sanitize_ascii('ok' // achar(27) // ']52;c;evil' // achar(7) // achar(155))
  call expect(index(san_s, achar(27)) == 0 .and. index(san_s, achar(7)) == 0 .and. &
       index(san_s, achar(155)) == 0, 'scene_sanitize_ascii strips ESC, BEL, and C1 CSI')
  call expect(is_safe_png_path('docs/media/out.png'), 'accept safe PNG path')
  call expect(is_safe_png_path('C:/out/fig.png'), 'accept Windows drive PNG path')
  call expect(.not. is_safe_png_path('../escape.png'), 'reject traversal PNG path')
  call expect(.not. is_safe_png_path('bad' // achar(10) // '.png'), 'reject control char PNG path')
  call expect(.not. is_safe_png_path('C:out.png'), 'reject drive-relative PNG path')
  call expect(.not. is_safe_png_path('out.png:stream'), 'reject NTFS stream colon in PNG path')
  call expect(.not. is_safe_png_path('http://x/a.png'), 'reject URL colon in PNG path')
  call expect(is_safe_file_path('D:/data/field.nc'), 'accept Windows drive input path')
  call expect(.not. is_safe_file_path('D:field.nc'), 'reject drive-relative input path')
  call expect(.not. is_safe_file_path('field.nc:stream'), 'reject colon outside a drive prefix')
  call expect(is_valid_sha256_hex('f67a4a75204c729032a937cef410550f310a41e037c1f312efd09b0e8d2f105f'), &
       'accept valid 64-hex SHA-256')
  call expect(.not. is_valid_sha256_hex('deadbeef'), 'reject short SHA-256')
  call expect(.not. is_valid_sha256_hex('zzzz' // repeat('0', 60)), 'reject non-hex SHA-256')

  dch = density_char(nan_v)
  call expect(dch == ' ', 'density_char(NaN) safely returns space')

  ! Reject list-directed '/' bypass in SWIRLTRAN_INPUT_V1 log.
  open(newunit=u, file='build_sec_slash.log', status='replace', action='write', iostat=ios)
  write(u, '(a)') 'SWIRLTRAN_INPUT_V1'
  write(u, '(a)') '10 /'
  close(u)
  call input_log_read('build_sec_slash.log', ilog, st)
  call expect(.not. status_is_ok(st), 'input_log_read rejects list-directed / bypass')
  open(newunit=u, file='build_sec_slash.log', status='old', iostat=ios)
  if (ios == 0) close(u, status='delete')

  ! Reject NaN in scenario namelist.
  open(newunit=u, file='build_sec_nan.nml', status='replace', action='write', iostat=ios)
  write(u, '(a)') '&swirltran_scenario format_version=1, ra=NaN /'
  close(u)
  call scenario_read_nml('build_sec_nan.nml', scfg, st)
  call expect(.not. status_is_ok(st), 'scenario_read_nml rejects NaN physics parameter')
  open(newunit=u, file='build_sec_nan.nml', status='old', iostat=ios)
  if (ios == 0) close(u, status='delete')

  ! Reject ny=0 before division in convect_init and moist_init.
  call convect_init(csim, 16, 0, 1.0e4_dp, 0.7_dp, 0.01_sp, ADV_MACCORMACK, st)
  call expect(.not. status_is_ok(st), 'convect_init rejects ny=0 without SIGFPE')
  call moist_init(msim, 16, 0, 4000.0_sp, 1.0_sp, ADV_MACCORMACK, st)
  call expect(.not. status_is_ok(st), 'moist_init rejects ny=0 without SIGFPE')

  ! 7. Wave 15 SGR 1006 mouse sequence parser (valid + malformed/overflow).
  mseq = achar(27) // '[<32;45;18M'
  call parse_sgr_mouse_seq(mseq, len_trim(mseq), mev)
  call expect(mev%kind == EV_MOUSE .and. mev%mouse_btn == 32 .and. &
       mev%mouse_col == 45 .and. mev%mouse_row == 18 .and. mev%mouse_press, &
       'parse_sgr_mouse_seq decodes left-drag press event')
  mseq = achar(27) // '[<0;12;9m'
  call parse_sgr_mouse_seq(mseq, len_trim(mseq), mev)
  call expect(mev%kind == EV_MOUSE .and. mev%mouse_col == 12 .and. &
       mev%mouse_row == 9 .and. (.not. mev%mouse_press), &
       'parse_sgr_mouse_seq decodes button release event')
  mseq = achar(27) // '[<0;99999;1M'
  call parse_sgr_mouse_seq(mseq, len_trim(mseq), mev)
  call expect(mev%kind == EV_NONE, 'parse_sgr_mouse_seq rejects out-of-range coordinate')
  mseq = achar(27) // '[<0;12;badM'
  call parse_sgr_mouse_seq(mseq, len_trim(mseq), mev)
  call expect(mev%kind == EV_NONE, 'parse_sgr_mouse_seq rejects non-numeric payload')
  mseq = achar(27) // '[<;1;1M'
  call parse_sgr_mouse_seq(mseq, len_trim(mseq), mev)
  call expect(mev%kind == EV_NONE, 'parse_sgr_mouse_seq rejects empty button field')

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_security: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_security: all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_security
