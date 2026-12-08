!> 2026+ modern TUI studio chrome, floating Command Palette, and CLI cards.
!>
!> Pure standard Fortran 2018: zero external libraries, zero C interop, zero
!> OpenMP, zero stop/error stop, zero execute_command_line. Composes cleanly on
!> top of swirltran_render using DEC 2026 synchronized frames and OKLab phosphor
!> accents, and degrades cleanly to zero-ESC plain ASCII in MODE_PLAIN.
module swirltran_tui
  use swirltran_kinds, only: sp
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_IO_ERROR
  use swirltran_palette, only: palette_lut_t, palette_init, palette_theme_name, &
       LUT_SIZE, NUM_THEMES, NUM_DISPLAY_PROFILES, &
       THEME_AMBER, THEME_P31, THEME_THERMAL, THEME_ICE
  use swirltran_modes, only: ART_NUM_ACTS, ART_CAPTION_OFF, ART_CAPTION_PLACARD, &
       ART_CAPTION_CONTROLS, art_act_t, art_get_act
  use swirltran_ansi, only: MODE_PLAIN, MODE_256, MODE_TRUE, &
       BOX_TL, BOX_TR, BOX_BL, BOX_BR, BOX_H, BOX_V, BOX_ML, BOX_MR, &
       BAR_FULL, BAR_TIP, GLYPH_DOT, GLYPH_RING, GLYPH_ARROW, GLYPH_DIAMOND, GLYPH_MIDDOT, &
       fg_seq, bg_seq, fg_bg_seq, reset_seq, bold_seq, dim_seq, clear_eol_seq, &
       sync_start, sync_end, cursor_move_seq, density_char
  use swirltran_tty, only: KEY_TAB, KEY_ENTER, KEY_ESC, KEY_SPACE, &
       KEY_UP, KEY_DOWN, KEY_RIGHT, KEY_LEFT, KEY_HOME, KEY_END
  use swirltran_render, only: renderer_t, renderer_frame_slice
  implicit none
  private

  public :: TUI_TAB_SCENES, TUI_TAB_LOOK, TUI_TAB_HELP
  public :: TUI_ACT_NONE, TUI_ACT_CLOSE, TUI_ACT_SCENE, TUI_ACT_THEME, &
            TUI_ACT_DISPLAY, TUI_ACT_TOGGLE_PART, TUI_ACT_TOGGLE_CYCLE, &
            TUI_ACT_TOGGLE_PAUSE, TUI_ACT_NEXT_SCENE, TUI_ACT_PREV_SCENE, &
            TUI_ACT_OPEN_MENU, TUI_ACT_OPEN_HELP, TUI_ACT_SNAP, TUI_ACT_PULSE, &
            TUI_ACT_CYCLE_HUD, TUI_ACT_QUIT
  public :: tui_palette_state_t
  public :: tui_sanitize_ascii, tui_palette_open, tui_palette_close
  public :: tui_palette_handle_key, tui_palette_hit_test, tui_status_hit_test
  public :: tui_build_status_bar, tui_build_palette_overlay
  public :: tui_write_frame_with_chrome
  public :: tui_write_welcome, tui_write_catalog, tui_write_help

  integer, parameter :: TUI_TAB_SCENES = 1
  integer, parameter :: TUI_TAB_LOOK   = 2
  integer, parameter :: TUI_TAB_HELP   = 3

  integer, parameter :: TUI_ACT_NONE         = 0
  integer, parameter :: TUI_ACT_CLOSE        = 1
  integer, parameter :: TUI_ACT_SCENE        = 2
  integer, parameter :: TUI_ACT_THEME        = 3
  integer, parameter :: TUI_ACT_DISPLAY      = 4
  integer, parameter :: TUI_ACT_TOGGLE_PART  = 5
  integer, parameter :: TUI_ACT_TOGGLE_CYCLE = 6
  integer, parameter :: TUI_ACT_TOGGLE_PAUSE = 7
  integer, parameter :: TUI_ACT_NEXT_SCENE   = 8
  integer, parameter :: TUI_ACT_PREV_SCENE   = 9
  integer, parameter :: TUI_ACT_OPEN_MENU    = 10
  integer, parameter :: TUI_ACT_OPEN_HELP    = 11
  integer, parameter :: TUI_ACT_SNAP         = 12
  integer, parameter :: TUI_ACT_PULSE        = 13
  integer, parameter :: TUI_ACT_CYCLE_HUD    = 14
  integer, parameter :: TUI_ACT_QUIT         = 15

  integer, parameter :: LOOK_ITEM_COUNT = 13

  type :: tui_palette_state_t
    logical :: open = .false.
    integer :: tab = TUI_TAB_SCENES
    integer :: sel_scene = 1
    integer :: sel_look = 1
  end type tui_palette_state_t

contains

  !> Strip any control bytes (C0/C1/DEL) to printable ASCII 32..126 (CWE-150).
  pure function tui_sanitize_ascii(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: i, ic
    do i = 1, len(s)
      ic = iachar(s(i:i))
      if (ic >= 32 .and. ic <= 126) then
        out(i:i) = s(i:i)
      else
        out(i:i) = ' '
      end if
    end do
  end function tui_sanitize_ascii

  !> Open the floating Command Palette on the chosen tab and current selection.
  pure subroutine tui_palette_open(ps, tab_id, cur_scene, allow_scenes)
    type(tui_palette_state_t), intent(inout) :: ps
    integer, intent(in) :: tab_id, cur_scene
    logical, intent(in) :: allow_scenes

    ps%open = .true.
    if (allow_scenes) then
      ps%tab = max(TUI_TAB_SCENES, min(TUI_TAB_HELP, tab_id))
    else
      if (tab_id == TUI_TAB_HELP) then
        ps%tab = TUI_TAB_HELP
      else
        ps%tab = TUI_TAB_LOOK
      end if
    end if
    if (cur_scene >= 1 .and. cur_scene <= ART_NUM_ACTS) then
      ps%sel_scene = cur_scene
    end if
  end subroutine tui_palette_open

  !> Close the floating Command Palette cleanly.
  pure subroutine tui_palette_close(ps)
    type(tui_palette_state_t), intent(inout) :: ps
    ps%open = .false.
  end subroutine tui_palette_close

  !> Handle keyboard navigation while the Command Palette is open.
  pure subroutine tui_palette_handle_key(ps, key_code, allow_scenes, act_out, val_out)
    type(tui_palette_state_t), intent(inout) :: ps
    integer, intent(in) :: key_code
    logical, intent(in) :: allow_scenes
    integer, intent(out) :: act_out, val_out
    integer :: low_k, min_tab, n_items

    act_out = TUI_ACT_NONE
    val_out = 0
    if (.not. ps%open) return

    low_k = key_code
    if (low_k >= iachar('A') .and. low_k <= iachar('Z')) low_k = low_k + 32
    min_tab = merge(TUI_TAB_SCENES, TUI_TAB_LOOK, allow_scenes)

    if (key_code == KEY_ESC .or. low_k == iachar('q') .or. key_code == 3 .or. &
        low_k == iachar('/')) then
      ps%open = .false.
      act_out = TUI_ACT_CLOSE
      return
    end if

    if (low_k == iachar('?')) then
      if (ps%tab == TUI_TAB_HELP) then
        ps%open = .false.
        act_out = TUI_ACT_CLOSE
      else
        ps%tab = TUI_TAB_HELP
      end if
      return
    end if

    if (key_code == KEY_TAB .or. key_code == KEY_RIGHT .or. low_k == iachar('l')) then
      if (ps%tab >= TUI_TAB_HELP) then
        ps%tab = min_tab
      else
        ps%tab = ps%tab + 1
      end if
      return
    end if

    if (key_code == KEY_LEFT .or. low_k == iachar('h')) then
      if (ps%tab <= min_tab) then
        ps%tab = TUI_TAB_HELP
      else
        ps%tab = ps%tab - 1
      end if
      return
    end if

    if (low_k == iachar('1') .and. allow_scenes) then
      ps%tab = TUI_TAB_SCENES; return
    else if (low_k == iachar('2')) then
      ps%tab = TUI_TAB_LOOK; return
    else if (low_k == iachar('3')) then
      ps%tab = TUI_TAB_HELP; return
    end if

    n_items = merge(ART_NUM_ACTS, LOOK_ITEM_COUNT, ps%tab == TUI_TAB_SCENES)

    if (ps%tab == TUI_TAB_SCENES) then
      if (key_code == KEY_UP .or. low_k == iachar('k')) then
        ps%sel_scene = merge(ART_NUM_ACTS, ps%sel_scene - 1, ps%sel_scene <= 1)
      else if (key_code == KEY_DOWN .or. low_k == iachar('j')) then
        ps%sel_scene = merge(1, ps%sel_scene + 1, ps%sel_scene >= ART_NUM_ACTS)
      else if (key_code == KEY_HOME) then
        ps%sel_scene = 1
      else if (key_code == KEY_END) then
        ps%sel_scene = ART_NUM_ACTS
      else if (key_code == KEY_ENTER .or. key_code == KEY_SPACE) then
        act_out = TUI_ACT_SCENE
        val_out = ps%sel_scene
        ps%open = .false.
      end if
    else if (ps%tab == TUI_TAB_LOOK) then
      if (key_code == KEY_UP .or. low_k == iachar('k')) then
        ps%sel_look = merge(n_items, ps%sel_look - 1, ps%sel_look <= 1)
      else if (key_code == KEY_DOWN .or. low_k == iachar('j')) then
        ps%sel_look = merge(1, ps%sel_look + 1, ps%sel_look >= n_items)
      else if (key_code == KEY_HOME) then
        ps%sel_look = 1
      else if (key_code == KEY_END) then
        ps%sel_look = n_items
      else if (key_code == KEY_ENTER .or. key_code == KEY_SPACE) then
        call activate_look_item(ps%sel_look, act_out, val_out)
      end if
    else
      if (key_code == KEY_ENTER .or. key_code == KEY_SPACE) then
        ps%open = .false.
        act_out = TUI_ACT_CLOSE
      end if
    end if
  end subroutine tui_palette_handle_key

  pure subroutine activate_look_item(idx, act_out, val_out)
    integer, intent(in) :: idx
    integer, intent(out) :: act_out, val_out

    act_out = TUI_ACT_NONE
    val_out = 0
    if (idx >= 1 .and. idx <= NUM_DISPLAY_PROFILES) then
      act_out = TUI_ACT_DISPLAY
      val_out = idx
    else if (idx >= 5 .and. idx <= 4 + NUM_THEMES) then
      act_out = TUI_ACT_THEME
      val_out = idx - 4
    else if (idx == 12) then
      act_out = TUI_ACT_TOGGLE_PART
    else if (idx == 13) then
      act_out = TUI_ACT_TOGGLE_CYCLE
    end if
  end subroutine activate_look_item

  !> Compute centered modal rectangle (1-based terminal cell coordinates).
  pure subroutine modal_geometry(canvas_w, canvas_rows, x0, y0, card_w, card_h)
    integer, intent(in) :: canvas_w, canvas_rows
    integer, intent(out) :: x0, y0, card_w, card_h

    card_w = min(66, max(44, canvas_w - 6))
    if (card_w > canvas_w) card_w = canvas_w
    card_h = min(20, max(12, canvas_rows - 2))
    if (card_h > canvas_rows) card_h = canvas_rows
    x0 = max(1, (canvas_w - card_w) / 2 + 1)
    y0 = max(1, (canvas_rows - card_h) / 2 + 1)
  end subroutine modal_geometry

  !> Hit-test a mouse click inside or outside the floating Command Palette.
  pure subroutine tui_palette_hit_test(ps, col, row, canvas_w, canvas_rows, &
       allow_scenes, act_out, val_out)
    type(tui_palette_state_t), intent(inout) :: ps
    integer, intent(in) :: col, row, canvas_w, canvas_rows
    logical, intent(in) :: allow_scenes
    integer, intent(out) :: act_out, val_out
    integer :: x0, y0, card_w, card_h, rel_c, rel_r, item_idx, max_vis, start_idx

    act_out = TUI_ACT_NONE
    val_out = 0
    if (.not. ps%open) return

    call modal_geometry(canvas_w, canvas_rows, x0, y0, card_w, card_h)
    if (col < x0 .or. col >= x0 + card_w .or. row < y0 .or. row >= y0 + card_h) then
      ps%open = .false.
      act_out = TUI_ACT_CLOSE
      return
    end if

    rel_c = col - x0 + 1
    rel_r = row - y0 + 1

    ! Tab strip sits on row 2 inside the box.
    if (rel_r == 2) then
      if (allow_scenes) then
        if (rel_c >= 3 .and. rel_c <= 14) then
          ps%tab = TUI_TAB_SCENES
        else if (rel_c >= 15 .and. rel_c <= 34) then
          ps%tab = TUI_TAB_LOOK
        else if (rel_c >= 35 .and. rel_c <= card_w - 2) then
          ps%tab = TUI_TAB_HELP
        end if
      else
        if (rel_c >= 3 .and. rel_c <= 22) then
          ps%tab = TUI_TAB_LOOK
        else if (rel_c >= 23 .and. rel_c <= card_w - 2) then
          ps%tab = TUI_TAB_HELP
        end if
      end if
      return
    end if

    ! List items start at rel_r = 4 up to card_h - 3.
    max_vis = max(1, card_h - 6)
    if (rel_r >= 4 .and. rel_r < 4 + max_vis) then
      if (ps%tab == TUI_TAB_SCENES) then
        start_idx = 1
        if (ps%sel_scene > max_vis) start_idx = min(ART_NUM_ACTS - max_vis + 1, ps%sel_scene - max_vis + 1)
        item_idx = max(1, start_idx) + (rel_r - 4)
        if (item_idx >= 1 .and. item_idx <= ART_NUM_ACTS) then
          ps%sel_scene = item_idx
          act_out = TUI_ACT_SCENE
          val_out = item_idx
          ps%open = .false.
        end if
      else if (ps%tab == TUI_TAB_LOOK) then
        start_idx = 1
        if (ps%sel_look > max_vis) start_idx = min(LOOK_ITEM_COUNT - max_vis + 1, ps%sel_look - max_vis + 1)
        item_idx = max(1, start_idx) + (rel_r - 4)
        if (item_idx >= 1 .and. item_idx <= LOOK_ITEM_COUNT) then
          ps%sel_look = item_idx
          call activate_look_item(item_idx, act_out, val_out)
        end if
      end if
    end if
  end subroutine tui_palette_hit_test

  !> Hit-test a click on the bottom status bar for quick mouse actions.
  pure subroutine tui_status_hit_test(col, canvas_w, is_gallery, act_out)
    integer, intent(in) :: col, canvas_w
    logical, intent(in) :: is_gallery
    integer, intent(out) :: act_out
    integer :: r_start

    act_out = TUI_ACT_NONE
    if (canvas_w < 30 .or. col < 1 .or. col > canvas_w) return

    ! Right-side hint cluster: [Tab Menu] [Next/Theme] [Pause] [? Help]
    r_start = max(1, canvas_w - 42)
    if (col >= canvas_w - 8) then
      act_out = TUI_ACT_OPEN_HELP
    else if (col >= canvas_w - 20) then
      act_out = TUI_ACT_TOGGLE_PAUSE
    else if (col >= canvas_w - 31) then
      if (is_gallery) then
        act_out = TUI_ACT_NEXT_SCENE
      else
        act_out = TUI_ACT_THEME
      end if
    else if (col >= r_start) then
      act_out = TUI_ACT_OPEN_MENU
    else if (col <= 26) then
      act_out = TUI_ACT_OPEN_MENU
    end if
  end subroutine tui_status_hit_test

  !> Build the sleek 2026+ bottom status bar (1 terminal row at row_no).
  !> Emits empty string in MODE_PLAIN so plain mode stays strictly zero-ESC.
  pure function tui_build_status_bar(color_mode, plut, row_no, width, title, &
       equation, theme_name, display_name, progress, is_gallery, auto_cycle, &
       paused, drifters_on, caption_mode, toast) result(s)
    integer, intent(in) :: color_mode, row_no, width, caption_mode
    type(palette_lut_t), intent(in) :: plut
    character(len=*), intent(in) :: title, equation, theme_name, display_name, toast
    real(sp), intent(in) :: progress
    logical, intent(in) :: is_gallery, auto_cycle, paused, drifters_on
    character(len=:), allocatable :: s
    character(len=64) :: c_title, c_eq, c_toast, badge
    character(len=48) :: hints_txt
    integer :: acc(3), mid(3), dim_c(3), bg_bar(3), pill_fg(3), text_c(3)
    integer :: used, rem, prog_w, k, fill_n, pad_n
    logical :: has_toast

    if (color_mode == MODE_PLAIN .or. width < 12) then
      s = ''
      return
    end if

    c_title = trim(tui_sanitize_ascii(title))
    c_eq    = trim(tui_sanitize_ascii(equation))
    c_toast = trim(tui_sanitize_ascii(toast))
    has_toast = (len_trim(c_toast) > 0)

    ! Zen / pure full-bleed mode: clear strip cleanly unless paused or showing toast.
    if (caption_mode == ART_CAPTION_OFF .and. (.not. paused) .and. (.not. has_toast)) then
      s = cursor_move_seq(row_no, 1) // reset_seq(color_mode) // clear_eol_seq(color_mode)
      return
    end if

    call palette_ui_colors(plut, acc, mid, dim_c, bg_bar, pill_fg, text_c)

    ! Build compact theme/optics badge in uppercase.
    badge = trim(ascii_upper(theme_name)) // ' ' // GLYPH_MIDDOT // ' ' // trim(ascii_upper(display_name))
    if (drifters_on .and. width >= 96) badge = trim(badge) // ' ' // GLYPH_MIDDOT // ' DRIFT'
    if (paused) badge = trim(badge) // ' ' // GLYPH_MIDDOT // ' PAUSED'
    if (is_gallery .and. (.not. auto_cycle) .and. (.not. paused) .and. width >= 100) then
      badge = trim(badge) // ' ' // GLYPH_MIDDOT // ' LOCK'
    end if

    s = cursor_move_seq(row_no, 1) // fg_bg_seq(color_mode, text_c, bg_bar) // ' '
    used = 1

    ! Leading phosphor indicator + scene title.
    if (paused) then
      s = s // fg_seq(color_mode, dim_c) // GLYPH_RING // ' '
    else
      s = s // fg_seq(color_mode, acc) // GLYPH_DOT // ' '
    end if
    used = used + 2

    if (len_trim(c_title) > max(12, width / 3)) then
      s = s // bold_seq(color_mode) // fg_seq(color_mode, acc) // &
          c_title(1:max(12, width / 3)) // reset_seq(color_mode) // &
          fg_bg_seq(color_mode, text_c, bg_bar)
      used = used + max(12, width / 3)
    else
      s = s // bold_seq(color_mode) // fg_seq(color_mode, acc) // &
          trim(c_title) // reset_seq(color_mode) // &
          fg_bg_seq(color_mode, text_c, bg_bar)
      used = used + len_trim(c_title)
    end if

    ! Transient toast pill takes priority on the bar.
    if (has_toast) then
      s = s // '  ' // fg_bg_seq(color_mode, pill_fg, acc) // ' ' // GLYPH_DIAMOND // ' ' // &
          trim(c_toast) // ' ' // fg_bg_seq(color_mode, text_c, bg_bar) // clear_eol_seq(color_mode) // &
          reset_seq(color_mode)
      return
    end if

    ! Equation placard mode: show physics equation + badge.
    if (caption_mode == ART_CAPTION_PLACARD .and. len_trim(c_eq) > 0 .and. width >= 72) then
      rem = width - used - len_trim(badge) - 8
      if (rem >= 16) then
        s = s // ' ' // fg_seq(color_mode, dim_c) // BOX_V // ' ' // &
            fg_seq(color_mode, text_c) // c_eq(1:min(len_trim(c_eq), rem))
        used = used + 3 + min(len_trim(c_eq), rem)
      end if
      if (used + 5 + len_trim(badge) < width) then
        s = s // ' ' // fg_seq(color_mode, dim_c) // BOX_V // ' ' // &
            fg_seq(color_mode, mid) // trim(badge)
      end if
      s = s // clear_eol_seq(color_mode) // reset_seq(color_mode)
      return
    end if

    ! Modern 2026+ studio strip: badge + live progress bar + crisp right-aligned hints.
    if (used + 4 + visible_badge_len(theme_name, display_name, drifters_on, paused, &
        is_gallery, auto_cycle, width) < width - 22) then
      s = s // ' ' // fg_seq(color_mode, dim_c) // BOX_V // ' ' // &
          fg_seq(color_mode, mid) // trim(badge)
      used = used + 3 + visible_badge_len(theme_name, display_name, drifters_on, paused, &
          is_gallery, auto_cycle, width)
    end if

    ! Sleek minimal progress indicator in auto-cycling gallery mode.
    prog_w = 8
    if (is_gallery .and. auto_cycle .and. width >= 106 .and. used + prog_w + 46 < width) then
      fill_n = max(0, min(prog_w, nint(max(0.0_sp, min(1.0_sp, progress)) * real(prog_w, sp))))
      s = s // ' ' // fg_seq(color_mode, dim_c) // BOX_V // ' '
      do k = 1, prog_w
        if (k < fill_n) then
          s = s // fg_seq(color_mode, acc) // BAR_FULL
        else if (k == fill_n .and. fill_n > 0) then
          s = s // fg_seq(color_mode, acc) // BAR_TIP
        else
          s = s // fg_seq(color_mode, dim_c) // BOX_H
        end if
      end do
      used = used + 3 + prog_w
    end if

    if (width >= 102) then
      if (is_gallery) then
        hints_txt = 'Tab Menu  <-/-> Scene  Space Pause  ? Help'
      else
        hints_txt = 'Tab Menu  t Theme  d Optics  Space Pause  ? Help'
      end if
    else if (width >= 68) then
      hints_txt = 'Tab Menu  Space Pause  ? Help'
    else
      hints_txt = 'Tab Menu  ? Help'
    end if

    pad_n = width - used - len_trim(hints_txt) - 1
    if (pad_n >= 2) then
      s = s // repeat(' ', pad_n) // fg_seq(color_mode, dim_c) // trim(hints_txt)
    end if
    s = s // clear_eol_seq(color_mode) // reset_seq(color_mode)
  end function tui_build_status_bar

  !> Build the centered rounded-box 2026+ floating Command Palette ANSI overlay.
  pure function tui_build_palette_overlay(ps, color_mode, plut, canvas_w, canvas_rows, &
       cur_scene, cur_tid, cur_disp, drifters_on, auto_cycle, allow_scenes) result(s)
    type(tui_palette_state_t), intent(in) :: ps
    integer, intent(in) :: color_mode, canvas_w, canvas_rows, cur_scene, cur_tid, cur_disp
    type(palette_lut_t), intent(in) :: plut
    logical, intent(in) :: drifters_on, auto_cycle, allow_scenes
    character(len=:), allocatable :: s
    integer :: x0, y0, card_w, card_h, inner_w, r_idx, max_vis, start_idx, idx
    integer :: acc(3), mid(3), dim_c(3), bg_card(3), pill_fg(3), text_c(3)
    character(len=80) :: row_txt, tag_txt
    type(art_act_t) :: act
    logical :: is_sel, is_act

    if ((.not. ps%open) .or. color_mode == MODE_PLAIN .or. canvas_w < 44 .or. canvas_rows < 12) then
      s = ''
      return
    end if

    call modal_geometry(canvas_w, canvas_rows, x0, y0, card_w, card_h)
    inner_w = card_w - 2
    call palette_ui_colors(plut, acc, mid, dim_c, bg_card, pill_fg, text_c)

    ! Row 1: rounded top border with title pill (exact inner_w = 25 + dash_n).
    s = cursor_move_seq(y0, x0) // fg_bg_seq(color_mode, mid, bg_card) // BOX_TL // BOX_H // &
        ' ' // bold_seq(color_mode) // fg_seq(color_mode, acc) // 'swirltran studio' // &
        reset_seq(color_mode) // fg_bg_seq(color_mode, mid, bg_card) // ' ' // &
        repeat(BOX_H, max(1, inner_w - 25)) // ' Esc ' // BOX_H // BOX_TR

    ! Row 2: Tab strip (exact inner_w: 44 + pad when allow_scenes, 32 + pad otherwise).
    s = s // cursor_move_seq(y0 + 1, x0) // fg_bg_seq(color_mode, mid, bg_card) // BOX_V // ' '
    if (allow_scenes) then
      s = s // format_tab_pill(color_mode, '1 Scenes', ps%tab == TUI_TAB_SCENES, &
               acc, dim_c, bg_card, pill_fg) // '  '
    end if
    s = s // format_tab_pill(color_mode, '2 Look & Optics', ps%tab == TUI_TAB_LOOK, &
             acc, dim_c, bg_card, pill_fg) // '  ' // &
        format_tab_pill(color_mode, '3 Controls', ps%tab == TUI_TAB_HELP, &
             acc, dim_c, bg_card, pill_fg)
    if (allow_scenes) then
      s = s // fg_bg_seq(color_mode, text_c, bg_card) // repeat(' ', max(0, inner_w - 44))
    else
      s = s // fg_bg_seq(color_mode, text_c, bg_card) // repeat(' ', max(0, inner_w - 32))
    end if
    s = s // fg_seq(color_mode, mid) // BOX_V

    ! Row 3: horizontal divider.
    s = s // cursor_move_seq(y0 + 2, x0) // fg_bg_seq(color_mode, mid, bg_card) // &
        BOX_ML // repeat(BOX_H, inner_w) // BOX_MR

    ! Body rows.
    max_vis = max(1, card_h - 6)
    if (ps%tab == TUI_TAB_SCENES) then
      start_idx = 1
      if (ps%sel_scene > max_vis) start_idx = min(ART_NUM_ACTS - max_vis + 1, ps%sel_scene - max_vis + 1)
      start_idx = max(1, start_idx)
      do r_idx = 1, max_vis
        idx = start_idx + r_idx - 1
        s = s // cursor_move_seq(y0 + 2 + r_idx, x0) // fg_bg_seq(color_mode, mid, bg_card) // BOX_V
        if (idx <= ART_NUM_ACTS) then
          act = art_get_act(idx)
          is_sel = (idx == ps%sel_scene)
          is_act = (idx == cur_scene)
          write(tag_txt, '(a,a,a)') trim(act%category), ' / ', trim(palette_theme_name(act%theme_id))
          row_txt = fit_two_col(trim(act%label), trim(tag_txt), inner_w - 4)
          if (is_sel) then
            s = s // fg_bg_seq(color_mode, pill_fg, acc) // ' ' // GLYPH_ARROW // ' ' // &
                row_txt(1:inner_w - 4) // ' ' // fg_bg_seq(color_mode, mid, bg_card)
          else if (is_act) then
            s = s // fg_bg_seq(color_mode, acc, bg_card) // ' ' // GLYPH_DOT // ' ' // &
                row_txt(1:inner_w - 4) // ' '
          else
            s = s // fg_bg_seq(color_mode, text_c, bg_card) // '   ' // &
                row_txt(1:inner_w - 4) // ' '
          end if
        else
          s = s // fg_bg_seq(color_mode, text_c, bg_card) // repeat(' ', inner_w)
        end if
        s = s // fg_seq(color_mode, mid) // BOX_V
      end do
    else if (ps%tab == TUI_TAB_LOOK) then
      start_idx = 1
      if (ps%sel_look > max_vis) start_idx = min(LOOK_ITEM_COUNT - max_vis + 1, ps%sel_look - max_vis + 1)
      start_idx = max(1, start_idx)
      do r_idx = 1, max_vis
        idx = start_idx + r_idx - 1
        s = s // cursor_move_seq(y0 + 2 + r_idx, x0) // fg_bg_seq(color_mode, mid, bg_card) // BOX_V
        if (idx <= LOOK_ITEM_COUNT) then
          call look_item_text(idx, cur_tid, cur_disp, drifters_on, auto_cycle, allow_scenes, &
               row_txt, tag_txt, is_act)
          is_sel = (idx == ps%sel_look)
          row_txt = fit_two_col(trim(row_txt), trim(tag_txt), inner_w - 4)
          if (is_sel) then
            s = s // fg_bg_seq(color_mode, pill_fg, acc) // ' ' // GLYPH_ARROW // ' ' // &
                row_txt(1:inner_w - 4) // ' ' // fg_bg_seq(color_mode, mid, bg_card)
          else if (is_act) then
            s = s // fg_bg_seq(color_mode, acc, bg_card) // ' ' // GLYPH_DOT // ' ' // &
                row_txt(1:inner_w - 4) // ' '
          else
            s = s // fg_bg_seq(color_mode, text_c, bg_card) // '   ' // &
                row_txt(1:inner_w - 4) // ' '
          end if
        else
          s = s // fg_bg_seq(color_mode, text_c, bg_card) // repeat(' ', inner_w)
        end if
        s = s // fg_seq(color_mode, mid) // BOX_V
      end do
    else
      do r_idx = 1, max_vis
        s = s // cursor_move_seq(y0 + 2 + r_idx, x0) // fg_bg_seq(color_mode, mid, bg_card) // BOX_V
        call help_row_text(r_idx, row_txt, tag_txt)
        if (len_trim(row_txt) > 0) then
          row_txt = fit_two_col(trim(row_txt), trim(tag_txt), inner_w - 4)
          s = s // fg_bg_seq(color_mode, text_c, bg_card) // '  ' // row_txt(1:inner_w - 4) // '  '
        else
          s = s // fg_bg_seq(color_mode, text_c, bg_card) // repeat(' ', inner_w)
        end if
        s = s // fg_seq(color_mode, mid) // BOX_V
      end do
    end if

    ! Footer divider + navigation hint row + bottom border (strictly within y0..y0+card_h-1).
    s = s // cursor_move_seq(y0 + card_h - 3, x0) // fg_bg_seq(color_mode, mid, bg_card) // &
        BOX_ML // repeat(BOX_H, inner_w) // BOX_MR
    row_txt = fit_two_col('Up/Down Select   Enter Apply   Tab Switch', 'Click or Esc Close', inner_w - 2)
    s = s // cursor_move_seq(y0 + card_h - 2, x0) // fg_bg_seq(color_mode, mid, bg_card) // BOX_V // &
        ' ' // fg_seq(color_mode, dim_c) // row_txt(1:inner_w - 2) // ' ' // &
        fg_seq(color_mode, mid) // BOX_V
    s = s // cursor_move_seq(y0 + card_h - 1, x0) // fg_bg_seq(color_mode, mid, bg_card) // &
        BOX_BL // repeat(BOX_H, inner_w) // BOX_BR // reset_seq(color_mode)
  end function tui_build_palette_overlay

  !> Write a renderer frame plus optional styled status bar and floating modal
  !> in a single atomic DEC 2026 synchronized output burst (zero flicker).
  subroutine tui_write_frame_with_chrome(r, unit_no, status_ansi, modal_ansi, st)
    type(renderer_t), intent(in) :: r
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: status_ansi, modal_ansi
    type(status_t), intent(out) :: st
    character(len=:), allocatable :: frame_s, packet
    character(len=8) :: se
    integer :: ios, nf, nse

    st = status_ok()
    frame_s = renderer_frame_slice(r)
    nf = len(frame_s)
    if (nf == 0 .and. len(status_ansi) == 0 .and. len(modal_ansi) == 0) return

    se = sync_end()
    nse = len(se)
    if (r%mode /= MODE_PLAIN .and. (len(status_ansi) > 0 .or. len(modal_ansi) > 0)) then
      if (r%use_sync .and. nf >= nse) then
        if (frame_s(nf - nse + 1:nf) == se) then
          ! Splice TUI chrome inside the existing DEC 2026 synchronized frame.
          packet = frame_s(1:nf - nse) // status_ansi // modal_ansi // se
        else
          packet = sync_start() // frame_s // status_ansi // modal_ansi // se
        end if
      else if (r%use_sync) then
        packet = sync_start() // frame_s // status_ansi // modal_ansi // se
      else
        packet = frame_s // status_ansi // modal_ansi
      end if
    else
      packet = frame_s
    end if

    write(unit_no, '(a)', advance='no', iostat=ios) packet
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'Failed writing frame and TUI chrome to output unit')
      return
    end if
    flush(unit_no, iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'Failed flushing output unit after TUI frame write')
    end if
  end subroutine tui_write_frame_with_chrome

  !> Render the 2026+ modern CLI Welcome Dashboard (zero-ESC ASCII in MODE_PLAIN).
  subroutine tui_write_welcome(unit_no, color_mode, version_str)
    integer, intent(in) :: unit_no, color_mode
    character(len=*), intent(in) :: version_str
    type(palette_lut_t) :: lut_a
    type(status_t) :: lst
    integer :: acc(3), mid(3), dim_c(3), bg_c(3), pfg(3), txt(3)
    character(len=64) :: cap_str
    integer, parameter :: W = 74

    select case (color_mode)
    case (MODE_TRUE)
      cap_str = '24-bit OKLab truecolor  (OLED true [0,0,0] black)'
    case (MODE_256)
      cap_str = 'xterm 256-color         (OKLab cube + grey ramp)'
    case default
      cap_str = 'plain mode              (zero-ESC screen-reader safe)'
    end select

    if (color_mode == MODE_PLAIN) then
      write(unit_no, '(a)') ''
      write(unit_no, '(a,a,a)') '  swirltran ', trim(version_str), &
           ' - 100% Fortran 2018 fluid & weather simulator'
      write(unit_no, '(a)') '  > be me | simulating weather since 1957 | zero dependencies'
      write(unit_no, '(a)') ''
      call write_welcome_swatch(unit_no, THEME_AMBER, color_mode, 44)
      call write_welcome_swatch(unit_no, THEME_P31, color_mode, 44)
      call write_welcome_swatch(unit_no, THEME_THERMAL, color_mode, 44)
      call write_welcome_swatch(unit_no, THEME_ICE, color_mode, 44)
      write(unit_no, '(a)') ''
      write(unit_no, '(a,a)') '  display: ', trim(cap_str)
      write(unit_no, '(a)') '  quick launch:'
      write(unit_no, '(a)') '    swirltran play                  12-scene interactive studio (Tab menu)'
      write(unit_no, '(a)') '    swirltran jupiter               Jupiter Great Red Spot + drifters'
      write(unit_no, '(a)') '    swirltran crysis                "Can It Run Swirltran?" Retro -> 4K bench'
      write(unit_no, '(a)') '    swirltran open <file|dir>       Open .npy, .csv, .asc, NOAA, or scene pack'
      write(unit_no, '(a)') '    swirltran jupiter --4k out.png  Export silky 4K UHD pure-Fortran wallpaper'
      write(unit_no, '(a)') '    swirltran list  /  --help       Browse all 12 solvers & datasets'
      write(unit_no, '(a)') ''
      return
    end if

    call palette_init(lut_a, THEME_AMBER, lst)
    call palette_ui_colors(lut_a, acc, mid, dim_c, bg_c, pfg, txt)

    write(unit_no, '(a)') ''
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_TL // BOX_H // ' ' // &
         bold_seq(color_mode) // fg_seq(color_mode, acc) // 'swirltran ' // trim(version_str) // &
         reset_seq(color_mode) // fg_seq(color_mode, mid) // ' ' // &
         repeat(BOX_H, max(1, W - 33 - len_trim(version_str))) // ' 100% Fortran 2018 ' // &
         BOX_H // BOX_TR // reset_seq(color_mode)
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_V // '  ' // &
         fg_seq(color_mode, txt) // 'Luminous OLED/CRT fluid & geophysical physics in your terminal' // &
         repeat(' ', max(1, W - 64)) // fg_seq(color_mode, mid) // BOX_V // reset_seq(color_mode)
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_V // '  ' // &
         fg_seq(color_mode, dim_c) // '33 verified Fortran oracles ' // GLYPH_MIDDOT // &
         ' zero C ' // GLYPH_MIDDOT // ' zero OpenMP ' // GLYPH_MIDDOT // ' zero deps' // &
         repeat(' ', max(1, W - 64)) // fg_seq(color_mode, mid) // BOX_V // reset_seq(color_mode)
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_ML // repeat(BOX_H, W) // &
         BOX_MR // reset_seq(color_mode)

    call write_boxed_swatch(unit_no, THEME_AMBER, color_mode, W, mid, txt)
    call write_boxed_swatch(unit_no, THEME_P31, color_mode, W, mid, txt)
    call write_boxed_swatch(unit_no, THEME_THERMAL, color_mode, W, mid, txt)
    call write_boxed_swatch(unit_no, THEME_ICE, color_mode, W, mid, txt)

    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_ML // repeat(BOX_H, W) // &
         BOX_MR // reset_seq(color_mode)
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_V // '  ' // &
         fg_seq(color_mode, acc) // GLYPH_DOT // ' ' // fg_seq(color_mode, txt) // &
         trim(cap_str) // repeat(' ', max(1, W - 4 - len_trim(cap_str))) // &
         fg_seq(color_mode, mid) // BOX_V // reset_seq(color_mode)
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_ML // repeat(BOX_H, W) // &
         BOX_MR // reset_seq(color_mode)
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran play', 'Interactive 12-scene studio (Tab menu)')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran quad', '4-PDE live multi-palette Command Wall')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran crysis', '"Can It Run Swirltran?" Retro -> 4K bench')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran open <path>', 'Auto-open .npy, .csv, .asc, NOAA, packs')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran jupiter --4k out.png', 'Export silky 4K UHD Fortran wallpaper')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran hurdat2', 'NOAA Hurricane Patricia / Katrina lab')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran list', 'Browse all 12 solvers & datasets')
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_BL // repeat(BOX_H, W) // &
         BOX_BR // reset_seq(color_mode)
    write(unit_no, '(a)') ''
  end subroutine tui_write_welcome

  !> Render the modern catalog (`swirltran list` / `--list`).
  subroutine tui_write_catalog(unit_no, color_mode, version_str)
    integer, intent(in) :: unit_no, color_mode
    character(len=*), intent(in) :: version_str
    type(palette_lut_t) :: lut_a
    type(status_t) :: lst
    type(art_act_t) :: act
    integer :: k, acc(3), mid(3), dim_c(3), bg_c(3), pfg(3), txt(3)
    character(len=20) :: slug_pad, cat_pad

    call palette_init(lut_a, THEME_AMBER, lst)
    call palette_ui_colors(lut_a, acc, mid, dim_c, bg_c, pfg, txt)

    write(unit_no, '(a)') ''
    if (color_mode == MODE_PLAIN) then
      write(unit_no, '(a,a,a)') 'swirltran ', trim(version_str), ' catalog (100% standard Fortran 2018)'
    else
      write(unit_no, '(a)') '  ' // bold_seq(color_mode) // fg_seq(color_mode, acc) // &
           'swirltran ' // trim(version_str) // ' catalog' // reset_seq(color_mode) // &
           fg_seq(color_mode, dim_c) // '  (100% standard Fortran 2018, zero deps)' // reset_seq(color_mode)
    end if
    write(unit_no, '(a)') ''
    write(unit_no, '(a)') '  Interactive Studio & Live Solvers (run: swirltran <scene>):'
    do k = 1, ART_NUM_ACTS
      act = art_get_act(k)
      slug_pad = trim(act%slug)
      cat_pad  = trim(act%category)
      if (color_mode == MODE_PLAIN) then
        write(unit_no, '(a,a15,a,a12,a,a)') '    ', slug_pad(1:15), ' ', cat_pad(1:12), ' ', trim(act%label)
      else
        write(unit_no, '(a)') '    ' // fg_seq(color_mode, acc) // slug_pad(1:15) // &
             fg_seq(color_mode, dim_c) // ' ' // cat_pad(1:12) // ' ' // &
             fg_seq(color_mode, txt) // trim(act%label) // reset_seq(color_mode)
      end if
    end do
    write(unit_no, '(a)') '    tsunami         Waves        Variable-bathymetry tsunami shoaling (--terrain .asc)'
    write(unit_no, '(a)') ''
    write(unit_no, '(a)') '  Studio:   play | studio | gallery | --art   (Tab menu, arrows, Space pause, ? help, q quit)'
    write(unit_no, '(a)') '  Themes:   amber | green | p31 | p39 | thermal | ice | anomaly  (--theme NAME, live: t)'
    write(unit_no, '(a)') '  Optics:   oled | crt | vector | lcd                            (--display PROFILE, live: d)'
    write(unit_no, '(a)') '  Scales:   retro | small | medium | large | ultra | 720p | 1080p | 1440p | 4k | auto'
    write(unit_no, '(a)') '  Data Lab: swirltran open <file|dir>  (auto-detects .npy, .csv, .asc, SWRLPK01, NOAA)'
    write(unit_no, '(a)') '  Adapters: python tools/swirltran_fetch.py list  (Hugging Face The Well, PDEBench, ERA5)'
    write(unit_no, '(a)') '  Terrains: scenarios/{cascade_ridge,cascadia_trench,mars_valles_marineris}.asc (--terrain)'
    write(unit_no, '(a)') '  Bench:    swirltran crysis (Retro -> 4K ladder) | swirltran bench | --bench-all'
    write(unit_no, '(a)') '  Export:   --4k out.png | --cinema --screenshot hd.png | --record-apng anim.png'
    write(unit_no, '(a)') ''
  end subroutine tui_write_catalog

  !> Render the clean, scannable 2026+ `--help` output.
  subroutine tui_write_help(unit_no, color_mode, version_str)
    integer, intent(in) :: unit_no, color_mode
    character(len=*), intent(in) :: version_str
    type(palette_lut_t) :: lut_a
    type(status_t) :: lst
    integer :: acc(3), mid(3), dim_c(3), bg_c(3), pfg(3), txt(3)

    call palette_init(lut_a, THEME_AMBER, lst)
    call palette_ui_colors(lut_a, acc, mid, dim_c, bg_c, pfg, txt)

    if (color_mode == MODE_PLAIN) then
      write(unit_no, '(a,a,a)') 'swirltran ', trim(version_str), &
           ' - fluid & weather simulator and data lab in 100% Fortran 2018'
    else
      write(unit_no, '(a)') bold_seq(color_mode) // fg_seq(color_mode, acc) // &
           'swirltran ' // trim(version_str) // reset_seq(color_mode) // &
           ' - fluid & weather simulator and data lab in 100% Fortran 2018'
    end if
    write(unit_no, '(a)') 'Usage: swirltran [command|scene] [options]   (or: fpm run --profile release -- ...)'
    write(unit_no, '(a)') ''
    call write_section_hdr(unit_no, color_mode, acc, 'Quick Commands (Zero-Flag Start):')
    write(unit_no, '(a)') '  (no args)               Show modern OKLab phosphor dashboard'
    write(unit_no, '(a)') '  play | studio | --art   Launch 12-scene interactive phosphor studio (Tab = Command Palette)'
    write(unit_no, '(a)') '  quad | showcase         Simultaneous 4-PDE Quad-Physics Command Wall (4 live OKLab palettes)'
    write(unit_no, '(a)') '  <scene>                 Jump straight into: jupiter, gyre, rt, kh, smoke, clouds, thermal,'
    write(unit_no, '(a)') '                          karman, cyclone, fujiwhara, shallow-water, tsunami, lbm'
    write(unit_no, '(a)') '  crysis | bench          "Can It Run Swirltran?" Retro -> 4K ladder or custom benchmark'
    write(unit_no, '(a)') '  open <file|dir>         Auto-open .npy, .csv, .asc, SWRLPK01 pack, HURDAT2, buoy, or solar'
    write(unit_no, '(a)') '  import <file> --out D   Compile .npy, .csv, or .asc directly into verified SWRLPK01 pack'
    write(unit_no, '(a)') '  hurdat2 | buoy | solar  Analyze bundled NOAA hurricane, buoy, or space-weather archives'
    write(unit_no, '(a)') '  list | themes           Browse all 12 solvers, datasets, or OKLab phosphor ramps'
    write(unit_no, '(a)') ''
    call write_section_hdr(unit_no, color_mode, acc, 'Studio & Display Options:')
    write(unit_no, '(a)') '  --theme NAME            amber, green, p31, p39, thermal, ice, anomaly (live key: t)'
    write(unit_no, '(a)') '  --display PROFILE       oled (true black), crt (halation+scanlines), vector, lcd (live: d)'
    write(unit_no, '(a)') '  --scale S               retro | small | medium | large | ultra | 720p | 1080p | 1440p | 4k | auto'
    write(unit_no, '(a)') '  --size WxH / --fps N    Explicit pixel grid (even H, up to 4096x4096) and FPS (30)'
    write(unit_no, '(a)') '  --4k PATH.png / --cinema  Smooth bilinear HiDPI / 4K UHD pure-Fortran PNG wallpaper export'
    write(unit_no, '(a)') '  --particles             Enable RK2 Lagrangian fluorescent drifters (live key: o)'
    write(unit_no, '(a)') '  --menu / --lock         Open Command Palette on launch / stay on active scene in studio'
    write(unit_no, '(a)') '  --act-sec S             Base dwell seconds per act in gallery auto-cycle (default 14)'
    write(unit_no, '(a)') '  --hud / --no-hud        Show (default on live TTY) or hide bottom studio status bar'
    write(unit_no, '(a)') '  --color MODE            auto | truecolor | 256 | plain   (--plain = zero-ESC screen-reader)'
    write(unit_no, '(a)') '  --afterglow MS          Phosphor persistence time constant in ms (rate-independent)'
    write(unit_no, '(a)') '  --hysteresis K / --decay L  LUT flicker threshold 0..64 (default 4) / raw decay 0..0.99'
    write(unit_no, '(a)') '  --no-sync / --no-alt    Disable DEC 2026 synchronized output or alternate screen'
    write(unit_no, '(a)') ''
    call write_section_hdr(unit_no, color_mode, acc, 'Physics Solvers & Parameters (100% Backward-Compatible Flags):')
    write(unit_no, '(a)') '  --demo smoke|clouds|lbm|noise     --preset thermal|karman|cyclone|kh|rt|fujiwhara|gyre|...'
    write(unit_no, '(a)') '  --scenario FILE.nml     Load versioned &swirltran_scenario namelist file'
    write(unit_no, '(a)') '  --ra R / --pr P         Rayleigh & Prandtl numbers (thermal, lbm)'
    write(unit_no, '(a)') '  --re R / --beta B       Reynolds (karman) & beta-plane gradient (cyclone, gyre, jupiter)'
    write(unit_no, '(a)') '  --ri R / --atwood A     Richardson (kh) & Atwood number (rt, default 0.25)'
    write(unit_no, '(a)') '  --advection A           bilinear or maccormack (default maccormack)'
    write(unit_no, '(a)') '  --pressure P            dct, loop, sor, fft, or mg (default dct)'
    write(unit_no, '(a)') '  --seconds S / --frames N  Bound duration (default: continuous on live color TTY)'
    write(unit_no, '(a)') '  --interactive           Force live POSIX keys & SGR 1006 mouse tracking'
    write(unit_no, '(a)') '  --record-input / --replay-input FILE  Record or deterministically replay input logs'
    write(unit_no, '(a)') '  --screenshot PATH.png   Write zero-dependency pure-Fortran PNG of final frame'
    write(unit_no, '(a)') '  --record-apng PATH.png  Stream zero-dep APNG (smoke, rt, gyre, jupiter, --hurdat2, --art)'
    write(unit_no, '(a)') ''
    call write_section_hdr(unit_no, color_mode, acc, 'Public Geophysical & Space-Weather Data (Offline, Zero Network):')
    write(unit_no, '(a)') '  --hurdat2 FILE.txt      NOAA HURDAT2 cyclone engine (--storm ID|NAME, --out, --record-apng)'
    write(unit_no, '(a)') '  --buoy FILE.txt         NOAA NDBC ocean buoy wave-power & sea-state analyzer (kW/m)'
    write(unit_no, '(a)') '  --solar FILE.txt        NOAA SWPC geomagnetic indices (Kp/Ap, G0-G5 storm scale, aurora)'
    write(unit_no, '(a)') '  --terrain FILE.asc      Load real ESRI ASCII Grid (.asc) into tsunami or smoke'
    write(unit_no, '(a)') '  --import-asc / --import-npy / --import-csv FILE --out DIR  Compile local data to SWRLPK01'
    write(unit_no, '(a)') '  --replay DIR|FILE       Replay SWRLPK01 pack, .npy, .csv, or .asc (--query / --query-latlon)'
    write(unit_no, '(a)') '  --analyze-pack DIR      Quantitative Marshall-Palmer radar/orography report'
    write(unit_no, '(a)') '  --gen-scene CASE --out DIR  Generate synthetic SWRLPK01 pack'
    write(unit_no, '(a)') ''
    call write_section_hdr(unit_no, color_mode, acc, 'Benchmarks & Verification:')
    write(unit_no, '(a)') '  crysis / --can-it-run   6-tier Retro -> 4K MAC + LBM ladder (--max-tier N, --screenshot card.png)'
    write(unit_no, '(a)') '  --bench / --bench-sweep / --bench-all  MAC & LBM multi-variant benchmark (--solver)'
    write(unit_no, '(a)') '  --steps N / --reps N / --jsonl PATH    Benchmark steps, reps >= 5, and JSONL export'
    write(unit_no, '(a)') '  --headless / --stats    Zero-ESC 1957 run summary or frame-time & byte-budget telemetry'
    write(unit_no, '(a)') '  --sha256 FILE / --verify-png FILE.png  Pure-Fortran FIPS 180-4 SHA-256 & PNG CRC verifier'
    write(unit_no, '(a)') '  --list / --palette-test / --capture-readme / --version / --mode swirl|white'
  end subroutine tui_write_help

  !--- Internal helpers -------------------------------------------------------

  pure subroutine palette_ui_colors(plut, acc, mid, dim_c, bg_card, pill_fg, text_c)
    type(palette_lut_t), intent(in) :: plut
    integer, intent(out) :: acc(3), mid(3), dim_c(3), bg_card(3), pill_fg(3), text_c(3)

    if (plut%is_diverging) then
      acc   = plut%rgb(:, 225)
      mid   = plut%rgb(:, 185)
      dim_c = [128, 138, 152]
    else
      acc   = plut%rgb(:, 225)
      mid   = plut%rgb(:, 138)
      dim_c = plut%rgb(:, 84)
      if (sum(dim_c) < 120) dim_c = [110, 118, 128]
    end if
    bg_card = [11, 13, 18]
    pill_fg = [10, 12, 16]
    text_c  = [228, 232, 240]
  end subroutine palette_ui_colors

  pure function format_tab_pill(color_mode, label, active, acc, dim_c, bg_card, pill_fg) result(out)
    integer, intent(in) :: color_mode, acc(3), dim_c(3), bg_card(3), pill_fg(3)
    character(len=*), intent(in) :: label
    logical, intent(in) :: active
    character(len=:), allocatable :: out

    if (active) then
      out = fg_bg_seq(color_mode, pill_fg, acc) // ' ' // trim(label) // ' ' // &
            fg_bg_seq(color_mode, dim_c, bg_card)
    else
      out = fg_bg_seq(color_mode, dim_c, bg_card) // ' ' // trim(label) // ' '
    end if
  end function format_tab_pill

  pure subroutine look_item_text(idx, cur_tid, cur_disp, drifters_on, auto_cycle, allow_scenes, &
       left_txt, right_txt, is_active)
    integer, intent(in) :: idx, cur_tid, cur_disp
    logical, intent(in) :: drifters_on, auto_cycle, allow_scenes
    character(len=*), intent(out) :: left_txt, right_txt
    logical, intent(out) :: is_active
    character(len=20) :: tname

    left_txt = ''; right_txt = ''; is_active = .false.
    select case (idx)
    case (1)
      left_txt = 'Optics: OLED';   right_txt = 'true [0,0,0] pixel-off black'
      is_active = (cur_disp == 1)
    case (2)
      left_txt = 'Optics: CRT';    right_txt = 'beam halation + scanlines'
      is_active = (cur_disp == 2)
    case (3)
      left_txt = 'Optics: Vector'; right_txt = 'Tektronix storage filaments'
      is_active = (cur_disp == 3)
    case (4)
      left_txt = 'Optics: LCD';    right_txt = 'BT.1886 daylight shadow lift'
      is_active = (cur_disp == 4)
    case (5:11)
      tname = trim(palette_theme_name(idx - 4))
      left_txt = 'Theme:  ' // trim(tname)
      select case (idx - 4)
      case (1); right_txt = 'P3 amber phosphor (240 ms)'
      case (2); right_txt = 'P1 classic green (220 ms)'
      case (3); right_txt = 'P31 fast scope green (130 ms)'
      case (4); right_txt = 'P39 long radar green (550 ms)'
      case (5); right_txt = 'OKLab thermal multi-hue'
      case (6); right_txt = 'OKLab optical ice / clouds'
      case default; right_txt = 'OKLab diverging anomaly'
      end select
      is_active = (cur_tid == idx - 4)
    case (12)
      left_txt = 'Lagrangian Drifters'
      right_txt = merge('[ON]  RK2 tracers', '[OFF] RK2 tracers', drifters_on)
      is_active = drifters_on
    case (13)
      if (allow_scenes) then
        left_txt = 'Gallery Auto-Cycle'
        right_txt = merge('[ON]  adaptive acts  ', '[OFF] locked on scene', auto_cycle)
        is_active = auto_cycle
      else
        left_txt = 'Gallery Auto-Cycle'
        right_txt = 'available in swirltran play'
        is_active = .false.
      end if
    end select
  end subroutine look_item_text

  pure subroutine help_row_text(r_idx, left_txt, right_txt)
    integer, intent(in) :: r_idx
    character(len=*), intent(out) :: left_txt, right_txt

    left_txt = ''; right_txt = ''
    select case (r_idx)
    case (1); left_txt = 'Tab  or  /';         right_txt = 'Open / close Command Palette'
    case (2); left_txt = 'Left / Right / n';   right_txt = 'Previous / next physics scene'
    case (3); left_txt = 'Space  or  p';       right_txt = 'Pause / resume  (. single-step)'
    case (4); left_txt = 't  /  d';            right_txt = 'Cycle OKLab theme / display optics'
    case (5); left_txt = 'o  /  m';            right_txt = 'Toggle RK2 drifters / field view'
    case (6); left_txt = 'v  /  r';            right_txt = 'Inject vortex pulse / reset scene'
    case (7); left_txt = '[  /  ]  /  a';      right_txt = 'Slower / faster FPS / lock gallery'
    case (8); left_txt = 's';                  right_txt = 'Save WYSIWYG pure-Fortran PNG snap'
    case (9); left_txt = 'h  /  ?';            right_txt = 'Cycle status bar (Studio/Eq/Zen) / Help'
    case (10); left_txt = 'Mouse Left-Drag';   right_txt = 'Stir fluid or spin vortices live'
    case (11); left_txt = 'Mouse Right-Drag';  right_txt = 'Paint solid walls (smoke) / counter-spin'
    case (12); left_txt = 'q  /  Ctrl-C';      right_txt = 'Cleanly restore terminal and quit'
    end select
  end subroutine help_row_text

  pure function fit_two_col(left_s, right_s, width) result(out)
    character(len=*), intent(in) :: left_s, right_s
    integer, intent(in) :: width
    character(len=80) :: out
    integer :: w, nl, nr, gap

    out = ''
    w = max(1, min(len(out), width))
    nl = len_trim(left_s)
    nr = len_trim(right_s)
    if (nl + nr + 2 <= w) then
      gap = w - nl - nr
      out(1:w) = left_s(1:nl) // repeat(' ', gap) // right_s(1:nr)
    else if (nl <= w) then
      out(1:nl) = left_s(1:nl)
    else
      out(1:w) = left_s(1:w)
    end if
  end function fit_two_col

  pure function ascii_upper(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: i, ic
    do i = 1, len(s)
      ic = iachar(s(i:i))
      if (ic >= iachar('a') .and. ic <= iachar('z')) then
        out(i:i) = achar(ic - 32)
      else
        out(i:i) = s(i:i)
      end if
    end do
  end function ascii_upper

  pure function visible_badge_len(theme_name, display_name, drifters_on, paused, &
       is_gallery, auto_cycle, width) result(n)
    character(len=*), intent(in) :: theme_name, display_name
    logical, intent(in) :: drifters_on, paused, is_gallery, auto_cycle
    integer, intent(in) :: width
    integer :: n
    n = len_trim(theme_name) + 3 + len_trim(display_name)
    if (drifters_on .and. width >= 96) n = n + 8
    if (paused) n = n + 9
    if (is_gallery .and. (.not. auto_cycle) .and. (.not. paused) .and. width >= 100) n = n + 7
  end function visible_badge_len

  subroutine write_section_hdr(unit_no, color_mode, acc, title)
    integer, intent(in) :: unit_no, color_mode, acc(3)
    character(len=*), intent(in) :: title
    if (color_mode == MODE_PLAIN) then
      write(unit_no, '(a)') trim(title)
    else
      write(unit_no, '(a)') bold_seq(color_mode) // fg_seq(color_mode, acc) // &
           trim(title) // reset_seq(color_mode)
    end if
  end subroutine write_section_hdr

  subroutine write_welcome_swatch(unit_no, tid, color_mode, cells)
    integer, intent(in) :: unit_no, tid, color_mode, cells
    type(palette_lut_t) :: lut
    type(status_t) :: lst
    character(len=:), allocatable :: line
    integer :: i, k
    real(sp) :: lvl

    call palette_init(lut, tid, lst)
    if (.not. status_is_ok(lst)) return
    line = '  ' // lut%name(1:8) // ' '
    do i = 1, cells
      lvl = real(i - 1, sp) / real(max(1, cells - 1), sp)
      k = max(0, min(LUT_SIZE - 1, nint(lvl * real(LUT_SIZE - 1, sp))))
      if (color_mode == MODE_PLAIN) then
        line = line // density_char(lvl)
      else
        line = line // bg_seq(color_mode, lut%rgb(:, k)) // ' ' // reset_seq(color_mode)
      end if
    end do
    write(unit_no, '(a)') line
  end subroutine write_welcome_swatch

  subroutine write_boxed_swatch(unit_no, tid, color_mode, box_w, mid, txt)
    integer, intent(in) :: unit_no, tid, color_mode, box_w, mid(3), txt(3)
    type(palette_lut_t) :: lut
    type(status_t) :: lst
    character(len=:), allocatable :: line
    integer :: i, k, cells, pad
    real(sp) :: lvl

    call palette_init(lut, tid, lst)
    if (.not. status_is_ok(lst)) return
    cells = max(16, box_w - 14)
    line = '  ' // fg_seq(color_mode, mid) // BOX_V // '  ' // &
         fg_seq(color_mode, txt) // lut%name(1:8) // ' '
    do i = 1, cells
      lvl = real(i - 1, sp) / real(max(1, cells - 1), sp)
      k = max(0, min(LUT_SIZE - 1, nint(lvl * real(LUT_SIZE - 1, sp))))
      line = line // bg_seq(color_mode, lut%rgb(:, k)) // ' '
    end do
    pad = max(1, box_w - 11 - cells)
    line = line // reset_seq(color_mode) // repeat(' ', pad) // &
         fg_seq(color_mode, mid) // BOX_V // reset_seq(color_mode)
    write(unit_no, '(a)') line
  end subroutine write_boxed_swatch

  subroutine write_cmd_row(unit_no, color_mode, box_w, mid, acc, dim_c, cmd_s, desc_s)
    integer, intent(in) :: unit_no, color_mode, box_w, mid(3), acc(3), dim_c(3)
    character(len=*), intent(in) :: cmd_s, desc_s
    character(len=32) :: cpad
    integer :: rem, dn

    cpad = trim(cmd_s)
    rem = max(1, box_w - 35)
    dn = min(len_trim(desc_s), rem)
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_V // '  ' // &
         fg_seq(color_mode, acc) // cpad(1:31) // ' ' // &
         fg_seq(color_mode, dim_c) // desc_s(1:dn) // repeat(' ', max(1, box_w - 34 - dn)) // &
         fg_seq(color_mode, mid) // BOX_V // reset_seq(color_mode)
  end subroutine write_cmd_row

end module swirltran_tui
