!> Security and robustness checks for Wave 1 modules.
!>
!> Verifies shell-injection allowlists in swirltran_tty, NaN/Inf resilience in
!> swirltran_palette, oversized-grid rejection in swirltran_render, and HUD
!> terminal-escape sanitization.
program check_security
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, &
       ieee_positive_inf, ieee_negative_inf
  use swirltran_kinds, only: sp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: THEME_AMBER, quantize_level, tonemap_optical, &
       apply_persistence
  use swirltran_ansi, only: MODE_TRUE
  use swirltran_render, only: renderer_t, renderer_init, renderer_destroy, &
       renderer_build_frame, renderer_frame_slice, MAX_RENDER_W
  use swirltran_tty, only: is_safe_path_dir, is_valid_stty_g
  implicit none

  integer :: failures
  real(sp) :: nan_v, pinf_v, ninf_v, f_small(4, 4)
  type(renderer_t) :: r
  type(status_t) :: st
  character(len=:), allocatable :: frame_s
  character(len=32) :: evil_hud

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
