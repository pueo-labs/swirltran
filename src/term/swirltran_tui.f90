!> 2026+ modern TUI studio chrome, floating Command Palette, and CLI cards.
!>
!> Pure standard Fortran 2018: zero external libraries, zero C interop, zero
!> OpenMP, zero stop/error stop, zero execute_command_line. Composes cleanly on
!> top of swirltran_render using DEC 2026 synchronized frames and OKLab phosphor
!> accents, and degrades cleanly to zero-ESC plain ASCII in MODE_PLAIN.
module swirltran_tui
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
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
  public :: tui_write_welcome, tui_write_catalog, tui_write_help, tui_suggest_command
  public :: tui_build_colorbar, tui_build_sparkline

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

    if (len_trim(c_title) > max(4, min(width - 4, max(12, width / 3)))) then
      rem = max(4, min(width - 4, max(12, width / 3)))
      s = s // bold_seq(color_mode) // fg_seq(color_mode, acc) // &
          c_title(1:rem) // reset_seq(color_mode) // &
          fg_bg_seq(color_mode, text_c, bg_bar)
      used = used + rem
    else
      s = s // bold_seq(color_mode) // fg_seq(color_mode, acc) // &
          trim(c_title) // reset_seq(color_mode) // &
          fg_bg_seq(color_mode, text_c, bg_bar)
      used = used + len_trim(c_title)
    end if

    ! Transient toast pill takes priority on the bar (clipped to prevent wrapping).
    if (has_toast) then
      rem = width - used - 6
      if (rem >= 4) then
        s = s // '  ' // fg_bg_seq(color_mode, pill_fg, acc) // ' ' // GLYPH_DIAMOND // ' ' // &
            c_toast(1:min(len_trim(c_toast), rem)) // ' ' // fg_bg_seq(color_mode, text_c, bg_bar) // &
            clear_eol_seq(color_mode) // reset_seq(color_mode)
      else
        s = s // clear_eol_seq(color_mode) // reset_seq(color_mode)
      end if
      return
    end if

    ! Equation placard mode: show physics equation + badge.
    if (caption_mode == ART_CAPTION_PLACARD .and. len_trim(c_eq) > 0 .and. width >= 72) then
      rem = width - used - visible_badge_len(theme_name, display_name, drifters_on, paused, &
           is_gallery, auto_cycle, width) - 8
      if (rem >= 16) then
        s = s // ' ' // fg_seq(color_mode, dim_c) // BOX_V // ' ' // &
            fg_seq(color_mode, text_c) // c_eq(1:min(len_trim(c_eq), rem))
        used = used + 3 + min(len_trim(c_eq), rem)
      end if
      if (used + 5 + visible_badge_len(theme_name, display_name, drifters_on, paused, &
          is_gallery, auto_cycle, width) < width) then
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

    if ((.not. ps%open) .or. color_mode == MODE_PLAIN .or. canvas_w < 46 .or. canvas_rows < 12) then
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
    character(len=8) :: se
    integer :: ios, nf, nse, body_len
    logical :: has_chrome, spliced

    st = status_ok()
    nf = r%buf_len
    if (nf == 0 .and. len(status_ansi) == 0 .and. len(modal_ansi) == 0) return

    se = sync_end()
    nse = len(se)
    has_chrome = (r%mode /= MODE_PLAIN .and. (len(status_ansi) > 0 .or. len(modal_ansi) > 0))
    ios = 0

    ! Stream directly from r%buf without allocating a second copy of the frame.
    if (has_chrome) then
      spliced = .false.
      if (r%use_sync .and. nf >= nse) then
        if (r%buf(nf - nse + 1:nf) == se) spliced = .true.
      end if
      if (spliced) then
        body_len = nf - nse
        if (body_len > 0) write(unit_no, '(a)', advance='no', iostat=ios) r%buf(1:body_len)
        if (ios == 0 .and. len(status_ansi) > 0) write(unit_no, '(a)', advance='no', iostat=ios) status_ansi
        if (ios == 0 .and. len(modal_ansi) > 0)  write(unit_no, '(a)', advance='no', iostat=ios) modal_ansi
        if (ios == 0) write(unit_no, '(a)', advance='no', iostat=ios) se
      else if (r%use_sync) then
        write(unit_no, '(a)', advance='no', iostat=ios) sync_start()
        if (ios == 0 .and. nf > 0) write(unit_no, '(a)', advance='no', iostat=ios) r%buf(1:nf)
        if (ios == 0 .and. len(status_ansi) > 0) write(unit_no, '(a)', advance='no', iostat=ios) status_ansi
        if (ios == 0 .and. len(modal_ansi) > 0)  write(unit_no, '(a)', advance='no', iostat=ios) modal_ansi
        if (ios == 0) write(unit_no, '(a)', advance='no', iostat=ios) se
      else
        if (nf > 0) write(unit_no, '(a)', advance='no', iostat=ios) r%buf(1:nf)
        if (ios == 0 .and. len(status_ansi) > 0) write(unit_no, '(a)', advance='no', iostat=ios) status_ansi
        if (ios == 0 .and. len(modal_ansi) > 0)  write(unit_no, '(a)', advance='no', iostat=ios) modal_ansi
      end if
    else if (nf > 0) then
      write(unit_no, '(a)', advance='no', iostat=ios) r%buf(1:nf)
    end if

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
           ' - fluid, weather, and geophysical simulation studio'
      write(unit_no, '(a)') ''
      call write_welcome_swatch(unit_no, THEME_AMBER, color_mode, 44)
      call write_welcome_swatch(unit_no, THEME_P31, color_mode, 44)
      call write_welcome_swatch(unit_no, THEME_THERMAL, color_mode, 44)
      call write_welcome_swatch(unit_no, THEME_ICE, color_mode, 44)
      write(unit_no, '(a)') ''
      write(unit_no, '(a,a)') '  display: ', trim(cap_str)
      write(unit_no, '(a)') '  quick launch:'
      write(unit_no, '(a)') '    swirltran play                  Interactive fluid studio (auto-hide HUD, Tab)'
      write(unit_no, '(a)') '    swirltran earth                 3D Blue Marble Earth & --prognostic baroclinic/galewsky'
      write(unit_no, '(a)') '    swirltran 3d                    3D D3Q19 vortex rings + Smagorinsky LES / Q-criterion'
      write(unit_no, '(a)') '    swirltran euler3d / blast3d     3D compressible Euler Sedov blast + volumetric Schlieren'
      write(unit_no, '(a)') '    swirltran euler                 Mach-3 compressible Euler shock + Optical Schlieren'
      write(unit_no, '(a)') '    swirltran mhd                   2.5D compressible MHD plasma + Constrained Transport'
      write(unit_no, '(a)') '    swirltran quad                  4 live PDEs at once in 24-bit Flagship Command Wall'
      write(unit_no, '(a)') '    swirltran swirlmark             Retro -> 4K CPU & GPU fluid benchmark (7 archetypes)'
      write(unit_no, '(a)') '    swirltran explore <file|dir>    Interactive BYOD Data Explorer (.nc, .vtk, .npy, .csv)'
      write(unit_no, '(a)') '    swirltran help [topic]          Focused guides: scenes, studio, optics, bench, data'
      write(unit_no, '(a)') ''
      return
    end if

    call palette_init(lut_a, THEME_AMBER, lst)
    call palette_ui_colors(lut_a, acc, mid, dim_c, bg_c, pfg, txt)

    write(unit_no, '(a)') ''
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_TL // BOX_H // ' ' // &
         bold_seq(color_mode) // fg_seq(color_mode, acc) // 'swirltran ' // trim(version_str) // &
         reset_seq(color_mode) // fg_seq(color_mode, mid) // ' ' // &
         repeat(BOX_H, max(1, W - 33 - len_trim(version_str))) // ' Simulation Studio ' // &
         BOX_H // BOX_TR // reset_seq(color_mode)
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_V // '  ' // &
         fg_seq(color_mode, txt) // 'Real-time fluid dynamics, global atmosphere, and scientific data lab' // &
         repeat(' ', max(1, W - 70)) // fg_seq(color_mode, mid) // BOX_V // reset_seq(color_mode)
    write(unit_no, '(a)') '  ' // fg_seq(color_mode, mid) // BOX_V // '  ' // &
         fg_seq(color_mode, dim_c) // 'OKLab optics ' // GLYPH_MIDDOT // &
         ' Kitty/Sixel/Sextant ' // GLYPH_MIDDOT // ' NetCDF/VTK ' // GLYPH_MIDDOT // ' offline core' // &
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
         'swirltran play', 'Interactive fluid studio (Tab menu)')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran earth', '3D Blue Marble Earth & Baroclinic SWE')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran 3d / blast3d', '3D D3Q19 LES & 3D Euler Sedov Blast')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran euler / mhd', 'Mach-3 Euler Schlieren & Flux-CT MHD')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran quad', '4-PDE live Flagship Command Wall')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran swirlmark', 'Retro -> 4K CPU & GPU benchmark')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran explore <path>', 'BYOD Explorer (.nc, 3D .vtk, .npy, .csv)')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran jupiter --4k out.png', 'Export 4K UHD cinema fluid wallpaper')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran hurdat2', 'NOAA Hurricane Patricia / Katrina lab')
    call write_cmd_row(unit_no, color_mode, W, mid, acc, dim_c, &
         'swirltran list / help [topic]', 'Catalog & guides (scenes/studio/data)')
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
      write(unit_no, '(a,a,a)') 'swirltran ', trim(version_str), ' catalog'
    else
      write(unit_no, '(a)') '  ' // bold_seq(color_mode) // fg_seq(color_mode, acc) // &
           'swirltran ' // trim(version_str) // ' catalog' // reset_seq(color_mode) // &
           fg_seq(color_mode, dim_c) // '  (offline physics & data studio)' // reset_seq(color_mode)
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
    write(unit_no, '(a)') '    earth           Planetary    3D Blue Marble Earth, NOAA tracks & --prognostic baroclinic'
    write(unit_no, '(a)') '    euler3d/blast3d Compressible 3D Euler HLLC (Sedov blast, shock-sphere, implosion3d)'
    write(unit_no, '(a)') '    mhd3d/mhdblast3d 3D MHD      2nd-order MUSCL-CT 3D MHD (fluxrope3d, mhdblast3d, divB=0)'
    write(unit_no, '(a)') '    quad            Showcase     4 live PDEs at once (Flagship RGB / Classic wall)'
    write(unit_no, '(a)') '    tsunami         Waves        Variable-bathymetry tsunami shoaling (--terrain .asc)'
    write(unit_no, '(a)') '    runup           Shoreline    Audusse 2004 wetting/drying coastal run-up (--terrain .asc)'
    write(unit_no, '(a)') ''
    write(unit_no, '(a)') '  Studio:   play | studio | gallery | --art   (Tab menu, arrows, Space pause, ? help, q quit)'
    write(unit_no, '(a)') '  Ambient:  vibe [mood] | screensaver         (zen 26-world shop screensaver: all|earth|cosmos|calm)'
    write(unit_no, '(a)') '  Themes:   amber | green | p31 | p39 | thermal | ice | anomaly  (--theme NAME, live: t)'
    write(unit_no, '(a)') '  Optics:   oled | crt | vector | lcd                            (--display PROFILE, live: d)'
    write(unit_no, '(a)') '  Scales:   tiny | retro | small | medium | large | ultra | 720p | 1080p | 1440p | 4k | auto'
    write(unit_no, '(a)') '  Data Lab: explore | find | info | stats | diff (--contract v1) | slice | spectrum | helmholtz | pod'
    write(unit_no, '(a)') '  Ingest:   swirltran open <path>  (.nc, 2D/3D .vtk, .npy, .csv, .asc, --fortran-seq, --raw, SWRLPK01)'
    write(unit_no, '(a)') '  Adapters: python tools/swirltran_fetch.py list  (Open-Meteo, HF The Well, PDEBench, ERA5, USGS/EONET)'
    write(unit_no, '(a)') '  Terrains: scenarios/{cascade_ridge,cascadia_trench,mars_valles_marineris}.asc (--terrain)'
    write(unit_no, '(a)') '  Bench:    swirlmark | bench mac|lbm|3d|euler|euler3d|mhd|fft | bash tools/swirlmark.sh'
    write(unit_no, '(a)') '  Export:   --4k out.png | --cinema --screenshot hd.png | --record-apng anim.png | --record-gif anim.gif'
    write(unit_no, '(a)') ''
  end subroutine tui_write_catalog

  !> Render accessible, scannable 2026+ `--help` / `swirltran help [topic]` output.
  !> Default fits comfortably in one screen; topics (`scenes`, `studio`, `keys`,
  !> `optics`, `bench`, `data`, `all`) provide focused recipes. Zero-ESC safe in MODE_PLAIN.
  subroutine tui_write_help(unit_no, color_mode, version_str, topic)
    integer, intent(in) :: unit_no, color_mode
    character(len=*), intent(in) :: version_str
    character(len=*), intent(in), optional :: topic
    type(palette_lut_t) :: lut_a
    type(status_t) :: lst
    integer :: acc(3), mid(3), dim_c(3), bg_c(3), pfg(3), txt(3), i, ic
    character(len=24) :: tlow

    call palette_init(lut_a, THEME_AMBER, lst)
    call palette_ui_colors(lut_a, acc, mid, dim_c, bg_c, pfg, txt)

    tlow = ''
    if (present(topic)) then
      do i = 1, min(len_trim(topic), len(tlow))
        ic = iachar(topic(i:i))
        if (ic >= iachar('A') .and. ic <= iachar('Z')) then
          tlow(i:i) = achar(ic + 32)
        else
          tlow(i:i) = topic(i:i)
        end if
      end do
    end if

    if (color_mode == MODE_PLAIN) then
      write(unit_no, '(a,a,a)') 'swirltran ', trim(version_str), &
           ' - fluid, weather, and geophysical simulation studio'
    else
      write(unit_no, '(a)') bold_seq(color_mode) // fg_seq(color_mode, acc) // &
           'swirltran ' // trim(version_str) // reset_seq(color_mode) // &
           ' - fluid, weather, and geophysical simulation studio'
    end if
    write(unit_no, '(a)') 'Usage: swirltran [command|scene] [options]'
    write(unit_no, '(a)') ''

    select case (trim(tlow))
    case ('scenes')
      call write_section_hdr(unit_no, color_mode, acc, 'Live Physics Scenes (run: swirltran <scene>):')
      write(unit_no, '(a)') '  play / studio           26-scene interactive gallery (auto-hiding HUD, Tab menu)'
      write(unit_no, '(a)') '  vibe [mood] / screensaver  Full-bleed zen 26-world screensaver (--mood all|earth|cosmos|calm)'
      write(unit_no, '(a)') '  earth / weather / globe 3D Blue Marble Earth, real weather, & --prognostic SWE'
      write(unit_no, '(a)') '  3d / vortex3d / tg3d    3D D3Q19 fluid + Smagorinsky --les / --qcrit / --export-vtk'
      write(unit_no, '(a)') '  euler3d / blast3d       3D compressible Euler HLLC (Sedov blast, shock-sphere, --export-vtk)'
      write(unit_no, '(a)') '  mhd3d / mhdblast3d      3D MUSCL-CT MHD div(B)=0 (fluxrope3d, mhdblast3d, --export-vtk)'
      write(unit_no, '(a)') '  euler / shock / shuosher 2D compressible Euler (--order 2 MUSCL | --order 5 WENO5-Z)'
      write(unit_no, '(a)') '  mhd / reconnection      2D compressible MHD + CT div(B)=0 (Orszag-Tang, Harris, Brio-Wu, Alfven)'
      write(unit_no, '(a)') '  lava                    Thermal two-phase Cahn-Hilliard Lava Lamp convection'
      write(unit_no, '(a)') '  quad                    4 live PDEs at once (--quad-mode flagship|3d|classic)'
      write(unit_no, '(a)') '  jupiter                 Jupiter Great Red Spot and Rhines zonal jets + drifters'
      write(unit_no, '(a)') '  gyre                    Gulf Stream Stommel double-gyre + drifters'
      write(unit_no, '(a)') '  rt / kh                 Rayleigh-Taylor plumes / Kelvin-Helmholtz shear billows'
      write(unit_no, '(a)') '  smoke / clouds / lbm    MAC smoke plume / moist cumulus / SIMD Lattice Boltzmann'
      write(unit_no, '(a)') '  thermal / karman        Rayleigh-Benard convection / von Karman vortex street'
      write(unit_no, '(a)') '  cyclone / fujiwhara     Rossby beta-plane cyclone / twin-cyclone merger'
      write(unit_no, '(a)') '  shallow-water / tsunami Rotating shallow water / terrain tsunami (--terrain .asc)'
      write(unit_no, '(a)') '  runup / shoreline       Wetting/drying coastal tsunami run-up (Audusse 2004, --terrain .asc)'
      write(unit_no, '(a)') ''
      call write_section_hdr(unit_no, color_mode, acc, 'Examples:')
      write(unit_no, '(a)') '  swirltran quad'
      write(unit_no, '(a)') '  swirltran earth --storm KATRINA Real NOAA HURDAT2 Hurricane Katrina (2005) on globe'
      write(unit_no, '(a)') '  swirltran earth scenarios/global_weather_sample  Real Open-Meteo global atmosphere'
      write(unit_no, '(a)') '  swirltran jupiter --4k jupiter_4k.png'
      write(unit_no, '(a)') '  swirltran tsunami --terrain scenarios/cascadia_trench.asc'
      return

    case ('studio', 'keys', 'controls')
      call write_section_hdr(unit_no, color_mode, acc, 'Live Controls & Auto-Hiding Cinema HUD:')
      write(unit_no, '(a)') '  By default, the bottom status bar appears for 4 seconds on launch or input,'
      write(unit_no, '(a)') '  then fades cleanly away into pure borderless OLED fluid art.'
      write(unit_no, '(a)') ''
      write(unit_no, '(a)') '  Tab  or  /              Open/close floating Command Palette (Scenes/Look/Keys)'
      write(unit_no, '(a)') '  h                       Cycle HUD: Auto-Hide (4s) -> Pinned -> Placard -> Zen'
      write(unit_no, '(a)') '  Left / Right  or  n     Switch to previous / next physics scene'
      write(unit_no, '(a)') '  t  /  d                 Cycle 7 OKLab palettes / 4 display optics profiles'
      write(unit_no, '(a)') '  o  /  l  /  c  /  e     Toggle RK2 drifters / flow LIC / contours / 2.5D relief'
      write(unit_no, '(a)') '  v  /  m  /  r           Inject pulse / cycle view mode / reset scene'
      write(unit_no, '(a)') '  Studio 3d (Act XIV)     f hold/orbit, i/k lift/lower viewpoint, z center, drag to orbit'
      write(unit_no, '(a)') '  Space  /  .  /  [ ]     Pause / single-step / adjust live speed (10..60 fps)'
      write(unit_no, '(a)') '  s  /  ?  /  q           Save PNG snapshot / Controls help / clean quit'
      write(unit_no, '(a)') '  Mouse Left-Drag         Stir fluid or spin vortices live; click HUD buttons'
      write(unit_no, '(a)') ''
      write(unit_no, '(a)') &
           '  Earth Viewer: p (Globe/Map) l (Layer) w (Prognostic SWE/Baroclinic) 1-6 (Disasters)'
      write(unit_no, '(a)') &
           '  Standalone 3D  Arrows/Drag (orbit) =/- (zoom) x (cutaway) [/] (slice) b (box) m (view)'
      write(unit_no, '(a)') &
           '  Explore Lab:  v (2D/3D) w (figure) f (field) g (derive) ,/. (frame) t/d (look) s (snap)'
      write(unit_no, '(a)') &
           '                2D: arrows/click probe, x/y extrema, p clip, L log, k scope, c contours'
      write(unit_no, '(a)') &
           '                3D: arrows/drag orbit, +/- zoom, c cut, [/] slice, b box, a auto-orbit'
      write(unit_no, '(a)') '  Flags: --hud (pin HUD) | --no-hud (always hidden) | --plain or NO_COLOR=1'
      return

    case ('optics', 'themes', '4k')
      call write_section_hdr(unit_no, color_mode, acc, 'OKLab Palettes, 4K OLED Optics & Cinema Export:')
      write(unit_no, '(a)') '  --theme NAME            amber, green, p31, p39, thermal, ice, anomaly'
      write(unit_no, '(a)') '  --display PROFILE       oled (true [0,0,0] black), crt (halation+scanlines),'
      write(unit_no, '(a)') '                          vector (Tektronix storage scope), lcd (daylight toe)'
      write(unit_no, '(a)') '  --scale S               tiny | retro | small | medium | large | ultra |'
      write(unit_no, '(a)') '                          720p | 1080p | 1440p | 4k | auto (fits terminal)'
      write(unit_no, '(a)') '  --gfx PROTO             auto | half | sextant | braille | sixel | kitty'
      write(unit_no, '(a)') '  --quality MODE          auto | low (potato/SSH) | medium | high | ultra (4K/HPC, key: u)'
      write(unit_no, '(a)') '  --lic/--contours/--shade Live animated flow LIC / iso-contours / 2.5D shaded relief'
      write(unit_no, '(a)') '  --eco / --quant-step N  Low-CPU eco pacing / SSH bandwidth quantization (1..32)'
      write(unit_no, '(a)') '  --dither / --no-dither  Ordered Bayer dithering for 256-color/Sixel output'
      write(unit_no, '(a)') '  --4k PATH.png           Export smooth bicubic 3840x2160 4K UHD wallpaper PNG'
      write(unit_no, '(a)') '  --cinema --screenshot F Export smooth bicubic 1080p cinema PNG'
      write(unit_no, '(a)') '  --record-apng PATH.png  Record compressed APNG (scenes, play, noise, hurdat2)'
      write(unit_no, '(a)') '  --record-gif PATH.gif   Record delta-cropped GIF89a (scenes, play, noise, hurdat2)'
      write(unit_no, '(a)') '  --verify-png PATH.png   Check structure and chunk CRCs without decoding pixels'
      write(unit_no, '(a)') '  --color MODE            auto | truecolor | 256 | plain (zero-ESC accessible)'
      return

    case ('bench', 'swirlmark', 'ladder')
      call write_section_hdr(unit_no, color_mode, acc, 'SwirlMark and 7-archetype Roofline benchmarks:')
      write(unit_no, '(a)') '  swirltran swirlmark               6-tier Retro (160x96) -> 4K UHD (3840x2160) ladder'
      write(unit_no, '(a)') '  swirltran swirlmark --max-tier 4  Run up to 1080p FHD (1=Retro..6=4K)'
      write(unit_no, '(a)') '  swirltran swirlmark --compare-cpu Compare target throughput against 1T CPU baseline'
      write(unit_no, '(a)') '  swirltran swirlmark --screenshot F Export Benchmark Scorecard PNG'
      write(unit_no, '(a)') '  swirltran swirlmark --jsonl F      Export machine-readable JSONL rows'
      write(unit_no, '(a)') '  bash tools/swirlmark.sh           Run 7-archetype CPU 1T + Multi-Core + GPU rig suite'
      write(unit_no, '(a)') '  swirltran bench 3d|euler|euler3d|mhd|fft   3D LBM, 2D/3D Euler, MHD, 5-smooth FFT'
      write(unit_no, '(a)') '  swirltran bench euler-faces|euler3d-faces   Store each face flux once (extra memory)'
      write(unit_no, '(a)') '  swirltran bench euler-pencil|euler3d-pencil|mhd-pencil   Vectorized pencil SIMD kernels'
      write(unit_no, '(a)') '  swirltran bench --scale 4k        Single-grid MAC/LBM multi-variant benchmark'
      write(unit_no, '(a)') '  swirltran bench all               Full MAC + LBM sweep across 3 reference grids'
      write(unit_no, '(a)') '  swirltran bench archetypes [--screenshot F]   Model scorecard and roofline card'
      write(unit_no, '(a)') '  swirltran bench mhd3d             3D Flux-CT MHD, median/range MCUPS and div B'
      write(unit_no, '(a)') '  swirltran swirlmark --all         Same scorecard; the 6-tier ladder stays default'
      write(unit_no, '(a)') '  swirltran verify order [FAM|all] [--json]     Observed convergence order across 18 solvers'
      write(unit_no, '(a)') '  swirltran doctor [--json]         Version, kind sizes, arithmetic, compiler'
      write(unit_no, '(a)') '  Options: --solver mac|lbm|both|3d|euler|euler3d|euler-faces|euler3d-faces|'
      write(unit_no, '(a)') '                    euler-pencil|euler3d-pencil|mhd|mhd-pencil|fft|archetypes|mhd3d'
      write(unit_no, '(a)') '           --steps N  --reps N  --size WxH  --overlay FILE  --jsonl FILE'
      return

    case ('data', 'open', 'datasets')
      call write_section_hdr(unit_no, color_mode, acc, 'Offline Data Lab (Inspect -> Compare -> Show, Local Files Only):')
      write(unit_no, '(a)') '  swirltran info "<path>" [--contract v1]     Inspect shape, fields, units, NetCDF inventory'
      write(unit_no, '(a)') '  swirltran stats "<path>" [--contract v1] [--all-frames]  Summary stats (JSON/JSONL/CSV)'
      write(unit_no, '(a)') '  swirltran diff "<A>" "<B>" --contract v1 [--tol R] [--index-space]'
      write(unit_no, '(a)') '                                              Scientific comparability gate + numeric diff'
      write(unit_no, '(a)') '  swirltran diff "<A>" "<B>" --contract v1 --screenshot "out.png" [--force]'
      write(unit_no, '(a)') '  swirltran diff "<A>" "<B>" --regrid [bilinear|conservative]'
      write(unit_no, '(a)') '                                              Resample B onto A, then numeric diff'
      write(unit_no, '(a)') '  swirltran regrid <pack> --out DIR --shape WxH [--method bilinear|conservative]'
      write(unit_no, '(a)') '  swirltran clim <pack> zonal|meridional|anomaly|trend'
      write(unit_no, '(a)') '  swirltran verify order [FAM|all] [--json]     Observed convergence order (18 solver families)'
      write(unit_no, '(a)') '  swirltran verify <A> <B> [--all-frames] [--figure PNG] [--regrid] [--json]'
      write(unit_no, '(a)') '  swirltran ensemble <m1> <m2> ... --out DIR   Mean and spread (2 to 8 packs)'
      write(unit_no, '(a)') '  swirltran doctor [--json]                    Host and arithmetic check'
      write(unit_no, '(a)') '  swirltran --verify-png "out.png"            Verify PNG CRC-32 integrity separately'
      write(unit_no, '(a)') '  Contract exits: 0=ok 1=read 2=usage 3=metadata mismatch 4=tol miss 5=write err'
      write(unit_no, '(a)') ''
      write(unit_no, '(a)') '  swirltran explore <path> [--3d] [--figure PNG] [--scope] [--contours] [--derived MODE]'
      write(unit_no, '(a)') '  swirltran find <path> [--gt V|--lt V|--between A,B] [--top K] [--bbox LAT0,LAT1,LON0,LON1]'
      write(unit_no, '(a)') '  swirltran open <file|dir>         Open .grib2, .nc (NetCDF-3), .vtk, .npy, .csv, .asc,'
      write(unit_no, '(a)') '                                    --raw binary, SWRLPK01 packs, or NOAA archives'
      write(unit_no, '(a)') '  swirltran slice <path>            1D transect, --probe I,J|--probe-latlon LAT,LON,'
      write(unit_no, '(a)') '                                    --all-fields, or Hovmoller (--all-frames --screenshot)'
      write(unit_no, '(a)') '  swirltran spectrum <path> [--window hann]  2D radial power spectrum E(k) (5-smooth FFT)'
      write(unit_no, '(a)') '  swirltran helmholtz <path> [--u-field 1 --v-field 2]  2D Helmholtz-Hodge split'
      write(unit_no, '(a)') '  swirltran pod <path> [--modes 5] [--screenshot eof1.png]  Sirovich POD/EOF modes'
      write(unit_no, '(a)') '  swirltran open <file> --lic [--u-field U --v-field V]  Vector streamline LIC overlay'
      write(unit_no, '(a)') '  swirltran export <path> --format npy|csv|asc|vtk|nc --out FILE [--contract v1] [--force]'
      write(unit_no, '(a)') '  swirltran import <file> --out DIR Compile .grib2, .nc, .vtk, .npy, .csv, or .asc to SWRLPK01'
      write(unit_no, '(a)') '  swirltran hurdat2 [--storm NAME]  NOAA hurricane ACE, RI, Holland 1980 tracks'
      write(unit_no, '(a)') '  swirltran buoy  /  solar          NOAA NDBC wave power / SWPC aurora indices'
      write(unit_no, '(a)') '  --var NAME --level N --field F --frame N        Select NetCDF var/level or pack field/frame'
      write(unit_no, '(a)') '  --vmin V --vmax V --log --watch   Lock scale, log10 transform, or live file watch'
      write(unit_no, '(a)') '  --raw / --fortran-seq --shape WxH --dtype f32|f64 [--order c|f] [--endian le|be]'
      write(unit_no, '(a)') '  --query IX,IY / --query-latlon    Inspect exact cell values and provenance'
      write(unit_no, '(a)') '  --analyze-pack DIR                Marshall-Palmer rain rate and orography split'
      write(unit_no, '(a)') ''
      call write_section_hdr(unit_no, color_mode, acc, 'Live Weather & Dataset Discovery Hub (tools/swirltran_fetch.py):')
      write(unit_no, '(a)') '  python tools/swirltran_fetch.py search "Seattle"   Search places, HF datasets, buoys'
      write(unit_no, '(a)') '  python tools/swirltran_fetch.py latest --out data/latest  Latest global/regional weather'
      write(unit_no, '(a)') '  python tools/swirltran_fetch.py scan scenarios     Inventory local scientific files'
      write(unit_no, '(a)') '  python tools/swirltran_fetch.py list               Browse all zero-API-key adapters'
      return

    case ('all', 'full')
      call write_section_hdr(unit_no, color_mode, acc, 'Quick Commands (Zero-Flag Start):')
      write(unit_no, '(a)') '  (no args)               Show modern OKLab phosphor dashboard'
      write(unit_no, '(a)') '  play | studio | --art   29-scene interactive studio (auto-hide HUD, Tab menu)'
      write(unit_no, '(a)') '  vibe [mood] | screensaver  Zen 29-world ambient screensaver (--mood all|earth|cosmos|calm, g=mood)'
      write(unit_no, '(a)') '  sky | cloudwatch        Cloud watching (m=7 clouds, l=5 scenes, v=time, w=wind, x=music)'
      write(unit_no, '(a)') '  nightsky | fjord        Northern Lights & Milky Way night sky (m=aurora, l=scene, v=mood, x=music)'
      write(unit_no, '(a)') '  ocean | swell           Open-ocean dispersive swells & backlit crests (m=sea, v=light, x=music)'
      write(unit_no, '(a)') '  soundtrack [mood]       Export pure-Fortran stereo ambient WAV (--out file.wav --seconds 20)'
      write(unit_no, '(a)') '  quad | showcase         4-PDE Command Wall (--quad-mode flagship|3d|classic)'
      write(unit_no, '(a)') &
           '  <scene>                 earth, jupiter, 3d, euler3d/blast3d, lava, euler, mhd, gyre, rt, kh,'
      write(unit_no, '(a)') &
           '                          smoke, clouds, thermal, karman, cyclone, fujiwhara, tsunami, runup, lbm'
      write(unit_no, '(a)') '  swirlmark | bench       Retro -> 4K ladder, or bench all for the MAC + LBM sweep'
      write(unit_no, '(a)') '  bench archetypes        Scorecard and roofline (swirlmark --all is the same card)'
      write(unit_no, '(a)') '  bench mhd3d             3D Flux-CT timing, small grid, div B reported'
      write(unit_no, '(a)') '  explore | find          Interactive BYOD Data Explorer & in-dataset hotspot search'
      write(unit_no, '(a)') '  open <file|dir>         Auto-open .grib2, .nc, .vtk, .npy, .csv, .asc, --raw, SWRLPK01, NOAA'
      write(unit_no, '(a)') '  info | stats | diff     Quantitative metadata, summary stats, and field diffing'
      write(unit_no, '(a)') '  doctor | regrid | clim  Host check, remap, and zonal or trend profiles'
      write(unit_no, '(a)') '  verify | ensemble       Forecast scores, observed order (verify order), or ensemble pack'
      write(unit_no, '(a)') '  slice | spectrum        1D spatial/temporal slices and 2D radial FFT spectrum E(k)'
      write(unit_no, '(a)') '  helmholtz | pod         2D Helmholtz-Hodge decomposition and Sirovich Snapshot POD'
      write(unit_no, '(a)') '  export | import         Bidirectional .nc, .vtk, .npy, .csv, .asc, and SWRLPK01 I/O'
      write(unit_no, '(a)') '  hurdat2 | buoy | solar  Analyze bundled NOAA hurricane, buoy, or space weather'
      write(unit_no, '(a)') '  list | themes | help    Browse catalog, inspect OKLab ramps, or topic help'
      write(unit_no, '(a)') ''
      call write_section_hdr(unit_no, color_mode, acc, 'Studio, Display & Accessibility Options:')
      write(unit_no, '(a)') '  --theme NAME            amber, green, p31, p39, thermal, ice, anomaly (key: t)'
      write(unit_no, '(a)') '  --display PROFILE       oled, crt, vector, lcd (key: d)'
      write(unit_no, '(a)') '  --gfx PROTO             auto, half, sextant, braille, sixel, kitty'
      write(unit_no, '(a)') '  --quality MODE          auto, low (potato/SSH), medium, high, ultra (4K/HPC, key: u)'
      write(unit_no, '(a)') '  --lic/--contours/--shade Live animated LIC streamlines, contours, or 2.5D relief'
      write(unit_no, '(a)') '  --eco / --quant-step N / --dither / --no-dither'
      write(unit_no, '(a)') '  --scale S               tiny|retro|small|medium|large|ultra|720p|1080p|1440p|4k|auto'
      write(unit_no, '(a)') '  --size WxH / --fps N    Explicit pixel grid (even H, up to 4096x4096) & FPS'
      write(unit_no, '(a)') '  --4k PATH / --cinema    Smooth bicubic 4K UHD (3840x2160) or 1080p PNG export'
      write(unit_no, '(a)') '  --particles / --menu / --lock / --act-sec S / --seed N'
      write(unit_no, '(a)') '  --hud / --no-hud        Pin HUD always-on or hide completely (default: auto-hide)'
      write(unit_no, '(a)') '  --color MODE / --plain  auto|truecolor|256|plain (NO_COLOR=1 = zero-ESC safe)'
      write(unit_no, '(a)') '  --afterglow MS / --hysteresis K / --decay L / --no-sync / --no-alt'
      write(unit_no, '(a)') ''
      call write_section_hdr(unit_no, color_mode, acc, 'Physics, Data & Verification Flags:')
      write(unit_no, '(a)') '  --demo / --preset / --scenario FILE.nml / --terrain FILE.asc'
      write(unit_no, '(a)') '  --ra R --pr P --re R --beta B --ri R --atwood A --advection A --pressure P'
      write(unit_no, '(a)') '  --les / --qcrit / --export-vtk F / --order 2|5|c|f / --modes N / --fortran-seq'
      write(unit_no, '(a)') '  --prognostic galewsky|baroclinic|williamson2|williamson5|williamson6|open-meteo'
      write(unit_no, '(a)') '  --derived raw|grad|laplacian|anomaly|speed|vorticity|divergence|ke / --scope'
      write(unit_no, '(a)') '  --gt V / --lt V / --between LO,HI / --top K / --bottom K / --bbox LAT0,LAT1,LON0,LON1'
      write(unit_no, '(a)') '  --seconds S --frames N --interactive --record-input F --replay-input F'
      write(unit_no, '(a)') '  --screenshot PATH.png --record-apng PATH.png --record-gif PATH.gif --verify-png F --sha256 F'
      write(unit_no, '(a)') '  --json / --csv / --contract v1 / --index-space / --force / --all-frames / --all-fields'
      write(unit_no, '(a)') '  --method bilinear|conservative / --regrid / --overlay FILE / --all'
      write(unit_no, '(a)') '  --window hann|none / --var NAME / --level N / --all-levels / --3d / --figure PATH.png'
      write(unit_no, '(a)') '  --slice-x I / --slice-y J / --probe I,J / --probe-latlon LAT,LON / --u-field U / --v-field V'
      write(unit_no, '(a)') '  --tol R / --format FMT / --vmin V / --vmax V / --log / --watch'
      write(unit_no, '(a)') '  --raw --shape WxH --dtype f32|f64|i32|u8 --order c|f --endian le|be --skip-bytes N'
      write(unit_no, '(a)') '  --hurdat2 F [--storm S] --buoy F --solar F --import-asc/npy/csv F --out D'
      write(unit_no, '(a)') '  --replay DIR|F [--query IX,IY | --query-latlon LAT,LON] --analyze-pack DIR'
      write(unit_no, '(a)') '  --frame N --field F     One-based replay start or query/analysis selection'
      write(unit_no, '(a)') '  --gen-scene CASE --out DIR  --bench / --bench-sweep / --bench-all --jsonl F'
      write(unit_no, '(a)') '  --swirlmark [--max-tier 1..6] [--compare-cpu] --steps N --reps N --headless --stats --version'
      return

    case default
      ! Breathable, 1-screen accessible quickstart grouped by human intent.
      call write_section_hdr(unit_no, color_mode, acc, 'Watch Live (Auto-Hiding Cinema HUD):')
      write(unit_no, '(a)') '  swirltran play                  26-scene OLED/CRT studio (Tab = menu, h = HUD)'
      write(unit_no, '(a)') '  swirltran vibe [earth|cosmos|calm]  Zen 26-world screensaver (HDR bloom, cross-dissolves)'
      write(unit_no, '(a)') '  swirltran earth                 3D spinning Global Weather Viewer (+/- zoom, click=probe)'
      write(unit_no, '(a)') '  swirltran 3d / blast3d          3D D3Q19 vortex/LES & 3D Euler Sedov blast raymarcher'
      write(unit_no, '(a)') '  swirltran quad                  4 live PDEs simultaneously in 24-bit Flagship Command Wall'
      write(unit_no, '(a)') '  swirltran euler / mhd           Mach-3 Euler Schlieren & 2.5D Flux-CT MHD plasma'
      write(unit_no, '(a)') '  swirltran jupiter               Jump straight to Jupiter, lava, gyre, rt, kh, lbm...'
      write(unit_no, '(a)') ''
      call write_section_hdr(unit_no, color_mode, acc, 'Benchmark & Export 4K:')
      write(unit_no, '(a)') '  swirltran swirlmark             Retro -> 4K UHD CPU/GPU ladder'
      write(unit_no, '(a)') '  swirltran jupiter --4k out.png  Export 3840x2160 4K PNG'
      write(unit_no, '(a)') ''
      call write_section_hdr(unit_no, color_mode, acc, 'Open Any Scientific or Home Dataset (Zero Network):')
      write(unit_no, '(a)') '  swirltran explore <file|dir>    Interactive 2D/3D BYOD Data Explorer (--3d, --figure)'
      write(unit_no, '(a)') '  swirltran find <file|dir>       Search hotspots, thresholds, and regional bboxes'
      write(unit_no, '(a)') '  swirltran open <file|dir>       Auto-open .nc, .vtk, .npy, .csv, .asc, SWRLPK01, NOAA'
      write(unit_no, '(a)') '  swirltran hurdat2 / buoy / solar  Analyze bundled NOAA public archives'
      write(unit_no, '(a)') ''
      call write_section_hdr(unit_no, color_mode, acc, 'Key Controls & Accessibility:')
      write(unit_no, '(a)') '  Live keys:  Tab (menu)  h (auto-hide/pin/zen HUD)  t (theme)  d (optics)'
      write(unit_no, '(a)') '              Left/Right (scene)  Space (pause)  s (snap)  ? (help)  q (quit)'
      write(unit_no, '(a)') '  Accessible: set NO_COLOR=1 or --plain for zero-ESC screen-reader prose.'
      write(unit_no, '(a)') ''
      call write_section_hdr(unit_no, color_mode, acc, 'Topic Help (Focused Guides):')
      write(unit_no, '(a)') '  swirltran help scenes           All 18 verified physics scenes'
      write(unit_no, '(a)') '  swirltran help studio           Auto-hiding HUD, keyboard, and mouse controls'
      write(unit_no, '(a)') '  swirltran help optics           7 OKLab palettes, OLED/CRT optics, and 4K PNG'
      write(unit_no, '(a)') '  swirltran help bench            SwirlMark ladder and JSONL'
      write(unit_no, '(a)') &
           '  swirltran help data             NetCDF/3D VTK/NPY/CSV lab, explore, find, helmholtz, pod, --contract v1'
      write(unit_no, '(a)') '  swirltran help all              Complete CLI flag reference (or --help-all)'
    end select
  end subroutine tui_write_help

  !> Suggest closest valid swirltran command/scene for a typo (Levenshtein <= 2).
  pure function tui_suggest_command(raw_tok) result(best_cmd)
    character(len=*), intent(in) :: raw_tok
    character(len=20) :: best_cmd
    integer, parameter :: N_CMDS = 79
    character(len=16), parameter :: CMDS(N_CMDS) = [ &
         'play            ', 'earth           ', 'weather         ', 'globe           ', &
         'baroclinic      ', '3d              ', 'vortex3d        ', 'plume3d         ', &
         'tg3d            ', 'euler3d         ', 'blast3d         ', 'sedov3d         ', &
         'bubble3d        ', 'implosion3d     ', 'shock3d         ', 'sod3d           ', &
         'mhd3d           ', 'fluxrope3d      ', 'mhdblast3d      ', &
         'lava            ', 'euler           ', 'shock           ', 'schlieren       ', &
         'bubble          ', 'blast           ', 'riemann         ', 'sod             ', &
         'shuosher        ', 'mhd             ', 'plasma          ', 'orszag          ', &
         'reconnection    ', 'briowu          ', 'alfven          ', 'quad            ', &
         'showcase        ', 'gallery         ', 'studio          ', 'noise           ', &
         'jupiter         ', 'gyre            ', 'rt              ', 'kh              ', &
         'smoke           ', 'clouds          ', 'thermal         ', 'karman          ', &
         'cyclone         ', 'fujiwhara       ', 'shallow-water   ', 'tsunami         ', &
         'runup           ', 'shoreline       ', 'lbm             ', 'swirlmark       ', &
         'bench           ', 'open            ', 'import          ', 'explore         ', &
         'find            ', 'info            ', 'stats           ', 'diff            ', &
         'slice           ', 'spectrum        ', 'helmholtz       ', 'pod             ', &
         'export          ', 'hurdat2         ', 'buoy            ', 'solar           ', &
         'doctor          ', 'regrid          ', 'clim            ', 'verify          ', &
         'ensemble        ', 'list            ', 'themes          ', 'help            ' ]
    character(len=32) :: low
    integer :: i, ic, k, d, best_d

    best_cmd = ''
    low = ''
    do i = 1, min(len_trim(raw_tok), len(low))
      ic = iachar(raw_tok(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else
        low(i:i) = raw_tok(i:i)
      end if
    end do
    if (len_trim(low) < 2) return

    best_d = 3
    do k = 1, N_CMDS
      d = edit_distance_ascii(trim(low), trim(CMDS(k)))
      if (d < best_d) then
        best_d = d
        best_cmd = trim(CMDS(k))
      end if
    end do
    if (best_d > 2) best_cmd = ''
  end function tui_suggest_command

  pure function edit_distance_ascii(a, b) result(dist)
    character(len=*), intent(in) :: a, b
    integer :: dist, la, lb, i, j, cost
    integer :: prev(0:32), cur(0:32)

    la = min(32, len(a))
    lb = min(32, len(b))
    do j = 0, lb
      prev(j) = j
    end do
    do i = 1, la
      cur(0) = i
      do j = 1, lb
        cost = merge(0, 1, a(i:i) == b(j:j))
        cur(j) = min(prev(j) + 1, min(cur(j - 1) + 1, prev(j - 1) + cost))
      end do
      prev(0:lb) = cur(0:lb)
    end do
    dist = prev(lb)
  end function edit_distance_ascii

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
    case (5); left_txt = 'o  /  l  /  c / e';  right_txt = 'Toggle drifters / flow LIC / contours / relief'
    case (6); left_txt = 'v  /  m  /  r';      right_txt = 'Inject pulse / cycle view mode / reset scene'
    case (7); left_txt = '[  /  ]  /  a';      right_txt = 'Slower / faster FPS / lock gallery'
    case (8); left_txt = 's';                  right_txt = 'Save WYSIWYG PNG snapshot'
    case (9); left_txt = 'h  /  ?';            right_txt = 'HUD (Auto-Hide/Pin/Placard/Zen) / Help'
    case (10); left_txt = 'Mouse Left-Drag';   right_txt = 'Stir fluid or spin vortices live'
    case (11); left_txt = 'Mouse Right-Drag';  right_txt = 'Paint solid walls (smoke) / counter-spin'
    case (12); left_txt = 'q  /  Ctrl-C';      right_txt = 'Cleanly restore terminal and quit'
    case (13); left_txt = '3d  f / i k / z';   right_txt = 'Hold orbit / lift or lower / center'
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

  !> Build a compact inline OKLab colorbar legend widget (zero-ESC safe in MODE_PLAIN).
  pure function tui_build_colorbar(color_mode, lut, width, vmin, vmax, units) result(bar)
    integer, intent(in) :: color_mode, width
    type(palette_lut_t), intent(in) :: lut
    real(sp), intent(in) :: vmin, vmax
    character(len=*), intent(in) :: units
    character(len=:), allocatable :: bar
    character(len=24) :: s_lo, s_hi
    integer :: cells, i, k
    real(sp) :: lvl

    write(s_lo, '(g10.3)') vmin
    write(s_hi, '(g10.3)') vmax
    cells = max(8, min(48, width))
    if (color_mode == MODE_PLAIN) then
      bar = trim(adjustl(s_lo)) // ' ['
      do i = 1, cells
        lvl = real(i - 1, sp) / real(max(1, cells - 1), sp)
        bar = bar // density_char(lvl)
      end do
      bar = bar // '] ' // trim(adjustl(s_hi))
      if (len_trim(units) > 0) bar = bar // ' ' // tui_sanitize_ascii(units)
      return
    end if

    bar = fg_seq(color_mode, lut%rgb(:, 210)) // trim(adjustl(s_lo)) // ' '
    do i = 1, cells
      lvl = real(i - 1, sp) / real(max(1, cells - 1), sp)
      k = max(0, min(LUT_SIZE - 1, nint(lvl * real(LUT_SIZE - 1, sp))))
      bar = bar // bg_seq(color_mode, lut%rgb(:, k)) // ' '
    end do
    bar = bar // reset_seq(color_mode) // ' ' // fg_seq(color_mode, lut%rgb(:, 230)) // &
         trim(adjustl(s_hi))
    if (len_trim(units) > 0) bar = bar // ' ' // tui_sanitize_ascii(units)
    bar = bar // reset_seq(color_mode)
  end function tui_build_colorbar

  !> Build a single-row 8-level vertical block sparkline (zero-ESC ASCII in MODE_PLAIN).
  pure function tui_build_sparkline(vals, n, color_mode, rgb_col) result(spark)
    integer, intent(in) :: n, color_mode, rgb_col(3)
    real(sp), intent(in) :: vals(n)
    character(len=:), allocatable :: spark
    real(sp) :: lo, hi, span, t
    integer :: i, lvl, cp
    logical :: has_fin
    character(len=3) :: u8
    character(len=8), parameter :: ASCII_SPARK = ' .:-=+*#'

    if (n <= 0) then
      spark = ''
      return
    end if
    has_fin = .false.; lo = 0.0_sp; hi = 0.0_sp
    do i = 1, n
      if (ieee_is_finite(vals(i))) then
        if (.not. has_fin) then
          lo = vals(i); hi = vals(i); has_fin = .true.
        else
          if (vals(i) < lo) lo = vals(i)
          if (vals(i) > hi) hi = vals(i)
        end if
      end if
    end do
    if ((.not. has_fin) .or. (0.5_sp * hi - 0.5_sp * lo > 0.45_sp * huge(1.0_sp))) then
      span = 0.0_sp
    else
      span = hi - lo
    end if
    if (color_mode == MODE_PLAIN) then
      spark = ''
      do i = 1, n
        if (ieee_is_finite(vals(i)) .and. span > 1.0e-12_sp) then
          t = max(0.0_sp, min(1.0_sp, (vals(i) - lo) / span))
        else
          t = 0.5_sp
        end if
        lvl = max(1, min(8, 1 + nint(t * 7.0_sp)))
        spark = spark // ASCII_SPARK(lvl:lvl)
      end do
      return
    end if

    spark = fg_seq(color_mode, rgb_col)
    do i = 1, n
      if (ieee_is_finite(vals(i)) .and. span > 1.0e-12_sp) then
        t = max(0.0_sp, min(1.0_sp, (vals(i) - lo) / span))
      else
        t = 0.5_sp
      end if
      lvl = max(0, min(7, nint(t * 7.0_sp)))
      cp = 9601 + lvl  ! U+2581..U+2588 lower one-eighth..full block
      u8(1:1) = achar(224 + shiftr(cp, 12))
      u8(2:2) = achar(128 + iand(shiftr(cp, 6), 63))
      u8(3:3) = achar(128 + iand(cp, 63))
      spark = spark // u8
    end do
    spark = spark // reset_seq(color_mode)
  end function tui_build_sparkline

end module swirltran_tui
