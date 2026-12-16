!> Wave 23 unit and security checks for 2026+ TUI studio, Command Palette,
!> modern terminal detection, and ANSI arrow/navigation key parsing.
program check_tui
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: THEME_AMBER, THEME_ANOMALY, DISPLAY_OLED, &
       palette_lut_t, palette_init
  use swirltran_modes, only: ART_NUM_ACTS, ART_CAPTION_OFF, ART_CAPTION_PLACARD, &
       ART_CAPTION_CONTROLS, art_find_act_by_slug
  use swirltran_ansi, only: MODE_PLAIN, MODE_256, MODE_TRUE, BOX_TL, BOX_BR, &
       detect_color_mode_from_env
  use swirltran_tty, only: EV_NONE, EV_KEY, KEY_UP, KEY_DOWN, KEY_RIGHT, KEY_LEFT, &
       KEY_HOME, KEY_END, KEY_PGUP, KEY_PGDN, KEY_TAB, KEY_ENTER, KEY_ESC, &
       tty_event_t, parse_ansi_key_seq
  use swirltran_tui, only: TUI_TAB_SCENES, TUI_TAB_LOOK, TUI_TAB_HELP, &
       TUI_ACT_NONE, TUI_ACT_CLOSE, TUI_ACT_SCENE, TUI_ACT_THEME, TUI_ACT_DISPLAY, &
       TUI_ACT_TOGGLE_PART, TUI_ACT_TOGGLE_CYCLE, TUI_ACT_TOGGLE_PAUSE, &
       TUI_ACT_NEXT_SCENE, TUI_ACT_OPEN_MENU, TUI_ACT_OPEN_HELP, &
       tui_palette_state_t, tui_sanitize_ascii, tui_palette_open, tui_palette_close, &
        tui_palette_handle_key, tui_palette_hit_test, tui_status_hit_test, &
        tui_build_status_bar, tui_build_palette_overlay, tui_write_help, &
        tui_suggest_command, tui_build_colorbar, tui_build_sparkline
  implicit none

  integer :: failures, cm, act_out, val_out, hu, ios
  type(status_t) :: st
  type(palette_lut_t) :: plut, plut_div
  type(tty_event_t) :: ev
  type(tui_palette_state_t) :: ps
  character(len=:), allocatable :: s_bar, s_mod, cbar_s, spark_s
  real(sp) :: sp_vals(8)
  character(len=16) :: kseq
  character(len=256) :: hline
  logical :: saw_esc, saw_topic, saw_all_flag

  failures = 0

  ! 1. Modern 2026+ terminal truecolor detection (NO_COLOR & dumb always win).
  cm = detect_color_mode_from_env(.true., 'xterm-kitty', 'truecolor', 'WezTerm', .true.)
  call expect(cm == MODE_PLAIN, 'NO_COLOR always forces MODE_PLAIN')
  cm = detect_color_mode_from_env(.false., 'dumb', 'truecolor', 'ghostty', .true.)
  call expect(cm == MODE_PLAIN, 'TERM=dumb always forces MODE_PLAIN')
  cm = detect_color_mode_from_env(.false., 'xterm-kitty', '', '', .false.)
  call expect(cm == MODE_TRUE, 'TERM=xterm-kitty auto-enables truecolor')
  cm = detect_color_mode_from_env(.false., 'xterm-ghostty', '', '', .false.)
  call expect(cm == MODE_TRUE, 'TERM=xterm-ghostty auto-enables truecolor')
  cm = detect_color_mode_from_env(.false., 'alacritty', '', '', .false.)
  call expect(cm == MODE_TRUE, 'TERM=alacritty auto-enables truecolor')
  cm = detect_color_mode_from_env(.false., 'xterm-256color', '', 'WarpTerminal', .false.)
  call expect(cm == MODE_TRUE, 'TERM_PROGRAM=WarpTerminal auto-enables truecolor')
  cm = detect_color_mode_from_env(.false., 'xterm-256color', '', 'zed', .false.)
  call expect(cm == MODE_TRUE, 'TERM_PROGRAM=zed auto-enables truecolor')
  cm = detect_color_mode_from_env(.false., 'xterm-256color', '', '', .true.)
  call expect(cm == MODE_TRUE, 'env truecolor hint (WT_SESSION/KITTY/VTE) enables truecolor')
  cm = detect_color_mode_from_env(.false., 'xterm-256color', '', '', .false.)
  call expect(cm == MODE_256, 'plain xterm-256color falls back to MODE_256')
  cm = detect_color_mode_from_env(.false., '', '', '', .false.)
  call expect(cm == MODE_PLAIN, 'empty CI env stays MODE_PLAIN')

  ! 2. ANSI CSI and SS3 arrow/navigation key sequence parser.
  kseq = achar(27) // '[A'
  call parse_ansi_key_seq(kseq, 3, ev)
  call expect(ev%kind == EV_KEY .and. ev%key_code == KEY_UP, 'CSI [A -> KEY_UP')
  kseq = achar(27) // '[B'
  call parse_ansi_key_seq(kseq, 3, ev)
  call expect(ev%kind == EV_KEY .and. ev%key_code == KEY_DOWN, 'CSI [B -> KEY_DOWN')
  kseq = achar(27) // '[C'
  call parse_ansi_key_seq(kseq, 3, ev)
  call expect(ev%kind == EV_KEY .and. ev%key_code == KEY_RIGHT, 'CSI [C -> KEY_RIGHT')
  kseq = achar(27) // '[D'
  call parse_ansi_key_seq(kseq, 3, ev)
  call expect(ev%kind == EV_KEY .and. ev%key_code == KEY_LEFT, 'CSI [D -> KEY_LEFT')
  kseq = achar(27) // 'OA'
  call parse_ansi_key_seq(kseq, 3, ev)
  call expect(ev%kind == EV_KEY .and. ev%key_code == KEY_UP, 'SS3 OA -> KEY_UP')
  kseq = achar(27) // '[H'
  call parse_ansi_key_seq(kseq, 3, ev)
  call expect(ev%kind == EV_KEY .and. ev%key_code == KEY_HOME, 'CSI [H -> KEY_HOME')
  kseq = achar(27) // '[F'
  call parse_ansi_key_seq(kseq, 3, ev)
  call expect(ev%kind == EV_KEY .and. ev%key_code == KEY_END, 'CSI [F -> KEY_END')
  kseq = achar(27) // '[5~'
  call parse_ansi_key_seq(kseq, 4, ev)
  call expect(ev%kind == EV_KEY .and. ev%key_code == KEY_PGUP, 'CSI [5~ -> KEY_PGUP')
  kseq = achar(27) // '[6~'
  call parse_ansi_key_seq(kseq, 4, ev)
  call expect(ev%kind == EV_KEY .and. ev%key_code == KEY_PGDN, 'CSI [6~ -> KEY_PGDN')
  kseq = achar(27) // '[1;5C'
  call parse_ansi_key_seq(kseq, 6, ev)
  call expect(ev%kind == EV_KEY .and. ev%key_code == KEY_RIGHT, 'modified CSI [1;5C -> KEY_RIGHT')
  kseq = achar(27) // '[99Z'
  call parse_ansi_key_seq(kseq, 5, ev)
  call expect(ev%kind == EV_NONE, 'unknown CSI sequence cleanly returns EV_NONE')

  ! 3. Scene slug lookup covers canonical names and aliases.
  call expect(art_find_act_by_slug('jupiter') == 10, 'slug jupiter -> act 10')
  call expect(art_find_act_by_slug('GYRE') == 9, 'slug GYRE (case-insensitive) -> act 9')
  call expect(art_find_act_by_slug('rayleigh-taylor') == 4, 'alias rayleigh-taylor -> act 4')
  call expect(art_find_act_by_slug('swe') == 11, 'alias swe -> act 11')
  call expect(art_find_act_by_slug('nonexistent') == 0, 'unknown slug returns 0')

  ! 4. Command Palette keyboard state machine (tabs, wrap, selection, Enter, Esc).
  call tui_palette_open(ps, TUI_TAB_SCENES, 10, .true.)
  call expect(ps%open .and. ps%tab == TUI_TAB_SCENES .and. ps%sel_scene == 10, &
       'palette opens on Scenes tab at current scene')
  call tui_palette_handle_key(ps, KEY_DOWN, .true., act_out, val_out)
  call expect(ps%sel_scene == 11 .and. act_out == TUI_ACT_NONE, 'KEY_DOWN advances scene selection')
  call tui_palette_handle_key(ps, KEY_ENTER, .true., act_out, val_out)
  call expect((.not. ps%open) .and. act_out == TUI_ACT_SCENE .and. val_out == 11, &
       'KEY_ENTER selects scene 11 and closes palette')

  call tui_palette_open(ps, TUI_TAB_SCENES, 1, .true.)
  call tui_palette_handle_key(ps, KEY_TAB, .true., act_out, val_out)
  call expect(ps%tab == TUI_TAB_LOOK, 'KEY_TAB cycles Scenes -> Look & Optics')
  call tui_palette_handle_key(ps, KEY_DOWN, .true., act_out, val_out)
  call tui_palette_handle_key(ps, KEY_ENTER, .true., act_out, val_out)
  call expect(act_out == TUI_ACT_DISPLAY .and. val_out == 2, 'Look item 2 selects CRT optics')
  call tui_palette_handle_key(ps, KEY_END, .true., act_out, val_out)
  call tui_palette_handle_key(ps, KEY_ENTER, .true., act_out, val_out)
  call expect(act_out == TUI_ACT_TOGGLE_CYCLE, 'Look last item toggles gallery auto-cycle')
  call tui_palette_handle_key(ps, KEY_UP, .true., act_out, val_out)
  call tui_palette_handle_key(ps, KEY_ENTER, .true., act_out, val_out)
  call expect(act_out == TUI_ACT_TOGGLE_PART, 'Look item 12 toggles Lagrangian drifters')
  call tui_palette_handle_key(ps, KEY_ESC, .true., act_out, val_out)
  call expect((.not. ps%open) .and. act_out == TUI_ACT_CLOSE, 'KEY_ESC closes palette cleanly')

  ! 5. Mouse hit-testing on modal (outside click closes, tab click switches, item click activates)
  !    and on bottom status bar.
  call tui_palette_open(ps, TUI_TAB_SCENES, 1, .true.)
  call tui_palette_hit_test(ps, 1, 1, 120, 40, .true., act_out, val_out)
  call expect((.not. ps%open) .and. act_out == TUI_ACT_CLOSE, 'click outside modal closes it')

  call tui_palette_open(ps, TUI_TAB_SCENES, 1, .true.)
  ! For 120x40: box_w=66, box_h=20 -> x0=28, y0=11; tab strip at y0+1=12, Look tab rel_c ~ 20 -> col=47.
  call tui_palette_hit_test(ps, 47, 12, 120, 40, .true., act_out, val_out)
  call expect(ps%open .and. ps%tab == TUI_TAB_LOOK, 'click on Look tab switches modal tab')

  call tui_status_hit_test(5, 120, .true., act_out)
  call expect(act_out == TUI_ACT_OPEN_MENU, 'status bar left click opens Command Palette')
  call tui_status_hit_test(118, 120, .true., act_out)
  call expect(act_out == TUI_ACT_OPEN_HELP, 'status bar right click opens Help tab')
  call tui_status_hit_test(105, 120, .true., act_out)
  call expect(act_out == TUI_ACT_TOGGLE_PAUSE, 'status bar Pause click toggles pause')
  call tui_status_hit_test(95, 120, .true., act_out)
  call expect(act_out == TUI_ACT_NEXT_SCENE, 'status bar Scene click advances scene')
  call tui_status_hit_test(95, 120, .false., act_out)
  call expect(act_out == TUI_ACT_THEME, 'standalone status bar click cycles theme')

  ! 6. Status bar & Command Palette rendering: rounded box, zero ESC in plain,
  !    and CWE-150 control-byte sanitization in titles/toasts.
  call palette_init(plut, THEME_AMBER, st)
  call expect(status_is_ok(st), 'palette_init amber ok')
  call palette_init(plut_div, THEME_ANOMALY, st)
  call expect(status_is_ok(st), 'palette_init anomaly ok')

  s_bar = tui_build_status_bar(MODE_PLAIN, plut, 49, 120, 'X. Jupiter', 'k_beta', &
       'amber', 'oled', 0.5_sp, .true., .true., .false., .true., ART_CAPTION_CONTROLS, '')
  call expect(len(s_bar) == 0, 'MODE_PLAIN status bar emits zero bytes and zero ESC')

  s_bar = tui_build_status_bar(MODE_TRUE, plut, 49, 120, 'Evil' // achar(27) // 'Title', &
       'eq', 'amber', 'oled', 0.45_sp, .true., .true., .false., .true., ART_CAPTION_CONTROLS, &
       'ok' // achar(7) // 'toast')
  call expect(index(s_bar, achar(7)) == 0, 'status bar strips BEL from toast')
  call expect(index(s_bar, 'ok toast') > 0, 'status bar renders sanitized toast')

  s_bar = tui_build_status_bar(MODE_TRUE, plut_div, 49, 120, 'VIII. Rossby', &
       'dq/dt + J(psi,q) = 0', 'anomaly', 'oled', 0.3_sp, .true., .true., .false., &
       .false., ART_CAPTION_PLACARD, '')
  call expect(index(s_bar, 'dq/dt + J(psi,q) = 0') > 0, 'placard mode displays physics equation')

  s_bar = tui_build_status_bar(MODE_TRUE, plut, 49, 120, 'X. Jupiter', 'eq', &
       'amber', 'oled', 0.5_sp, .true., .true., .false., .false., ART_CAPTION_OFF, '')
  call expect(index(s_bar, achar(27) // '[K') > 0, 'Zen off mode clears bottom strip cleanly')

  call tui_palette_open(ps, TUI_TAB_SCENES, 10, .true.)
  s_mod = tui_build_palette_overlay(ps, MODE_PLAIN, plut, 120, 40, 10, THEME_AMBER, &
       DISPLAY_OLED, .true., .true., .true.)
  call expect(len(s_mod) == 0, 'MODE_PLAIN palette overlay emits zero bytes')

  s_mod = tui_build_palette_overlay(ps, MODE_TRUE, plut, 120, 40, 10, THEME_AMBER, &
       DISPLAY_OLED, .true., .true., .true.)
  call expect(index(s_mod, BOX_TL) > 0 .and. index(s_mod, BOX_BR) > 0 .and. &
       index(s_mod, 'swirltran studio') > 0 .and. index(s_mod, 'Jupiter') > 0, &
       'truecolor Command Palette renders rounded border, title, and Jupiter scene')

  call tui_palette_close(ps)
  call expect(.not. ps%open, 'tui_palette_close clears open flag')
  call expect(tui_sanitize_ascii('a' // achar(27) // 'b' // achar(127)) == 'a b ', &
       'tui_sanitize_ascii strips ESC and DEL')

  ! 7. Pure-Fortran Levenshtein command/scene typo suggestions.
  call expect(trim(tui_suggest_command('jupter')) == 'jupiter', 'typo jupter -> jupiter')
  call expect(trim(tui_suggest_command('swirlmrk')) == 'swirlmark', 'typo swirlmrk -> swirlmark')
  call expect(trim(tui_suggest_command('qaud')) == 'quad', 'typo qaud -> quad')
  call expect(trim(tui_suggest_command('GYR')) == 'gyre', 'case-insensitive typo GYR -> gyre')
  call expect(len_trim(tui_suggest_command('zzzzzz')) == 0, 'unrelated token gives empty suggestion')

  ! 8. Accessible topic help: MODE_PLAIN emits zero ESC bytes and covers all guides.
  open(newunit=hu, status='scratch', action='readwrite', iostat=ios)
  call expect(ios == 0, 'scratch unit opened for MODE_PLAIN help verification')
  if (ios == 0) then
    call tui_write_help(hu, MODE_PLAIN, '1.1.1')
    call tui_write_help(hu, MODE_PLAIN, '1.1.1', 'scenes')
    call tui_write_help(hu, MODE_PLAIN, '1.1.1', 'studio')
    call tui_write_help(hu, MODE_PLAIN, '1.1.1', 'optics')
    call tui_write_help(hu, MODE_PLAIN, '1.1.1', 'bench')
    call tui_write_help(hu, MODE_PLAIN, '1.1.1', 'data')
    call tui_write_help(hu, MODE_PLAIN, '1.1.1', 'all')
    rewind(hu)
    saw_esc = .false.
    saw_topic = .false.
    saw_all_flag = .false.
    do
      read(hu, '(a)', iostat=ios) hline
      if (ios /= 0) exit
      if (index(hline, achar(27)) > 0) saw_esc = .true.
      if (index(hline, 'swirltran help studio') > 0) saw_topic = .true.
      if (index(hline, '--afterglow') > 0) saw_all_flag = .true.
    end do
    close(hu)
    call expect(.not. saw_esc, 'MODE_PLAIN tui_write_help emits zero ESC bytes across all topics')
    call expect(saw_topic, 'default tui_write_help lists topic help guides')
    call expect(saw_all_flag, 'topic all tui_write_help includes complete CLI reference')
  end if

  ! Verify truecolor help includes ANSI styling sequences cleanly.
  open(newunit=hu, status='scratch', action='readwrite', iostat=ios)
  if (ios == 0) then
    call tui_write_help(hu, MODE_TRUE, '1.1.1', 'studio')
    rewind(hu)
    saw_esc = .false.
    saw_topic = .false.
    do
      read(hu, '(a)', iostat=ios) hline
      if (ios /= 0) exit
      if (index(hline, achar(27)) > 0) saw_esc = .true.
      if (index(hline, 'Auto-Hide') > 0) saw_topic = .true.
    end do
    close(hu)
    call expect(saw_esc .and. saw_topic, 'MODE_TRUE studio help emits styled Auto-Hide HUD docs')
  end if

  ! Wave 30: inline colorbar and sparkline widgets (truecolor + zero-ESC plain).
  cbar_s = tui_build_colorbar(MODE_TRUE, plut, 16, -10.0_sp, 65.0_sp, 'dBZ')
  call expect(index(cbar_s, achar(27)) > 0 .and. index(cbar_s, 'dBZ') > 0, &
       'MODE_TRUE colorbar renders OKLab ramp with units')
  cbar_s = tui_build_colorbar(MODE_PLAIN, plut, 16, 0.0_sp, 1.0_sp, 'm/s')
  call expect(index(cbar_s, achar(27)) == 0 .and. index(cbar_s, 'm/s') > 0, &
       'MODE_PLAIN colorbar emits zero ESC bytes')
  sp_vals = [0.1_sp, 0.2_sp, 0.5_sp, 0.9_sp, 0.7_sp, 0.4_sp, 0.8_sp, 1.0_sp]
  spark_s = tui_build_sparkline(sp_vals, 8, MODE_TRUE, [240, 180, 60])
  call expect(index(spark_s, achar(27)) > 0 .and. len(spark_s) > 24, &
       'MODE_TRUE sparkline emits Unicode vertical block bars')
  spark_s = tui_build_sparkline(sp_vals, 8, MODE_PLAIN, [240, 180, 60])
  call expect(index(spark_s, achar(27)) == 0 .and. len(spark_s) == 8, &
       'MODE_PLAIN sparkline emits 8-char zero-ESC ASCII bars')

  ! Wave 54: updated typo suggestions include Wave 51-52 commands.
  call expect(trim(tui_suggest_command('blst3d')) == 'blast3d', &
       'tui_suggest_command suggests blast3d for blst3d')
  call expect(trim(tui_suggest_command('baroclnic')) == 'baroclinic', &
       'tui_suggest_command suggests baroclinic for baroclnic')
  call expect(trim(tui_suggest_command('eulr3d')) == 'euler3d', &
       'tui_suggest_command suggests euler3d for eulr3d')

  if (failures > 0) then
    write(output_unit, '(a,i0,a)') 'check_tui: ', failures, ' failed'
    error stop 1
  end if
  write(output_unit, '(a)') 'check_tui: all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(output_unit, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_tui
