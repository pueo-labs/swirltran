!> Wave 21 live terminal visualization facade for external Fortran 2018 projects.
!>
!> Lives in src/term/ to preserve the strict src/core/ terminal-free seam.
!> Auto-detects COLORTERM=truecolor, xterm-256, or zero-ESC plain mode (NO_COLOR=1
!> or non-interactive HPC batch logs), so adding 3 lines to any Fortran solver loop
!> gives live SSH phosphor monitoring without ever breaking Slurm batch runs:
!>
!>   call swirl_live_open(view, nx, ny, st, theme='p39')
!>   do step = 1, 200
!>     call swirl_live_draw(view, field_dp, st, hud='step=...')
!>   end do
!>   call swirl_live_close(view)
module swirltran_live
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG
  use swirltran_palette, only: THEME_AMBER, THEME_ANOMALY, DISPLAY_OLED, &
       palette_theme_from_name, display_profile_from_name
  use swirltran_viz, only: swirl_normalize
  use swirltran_ansi, only: MODE_PLAIN, detect_color_mode
  use swirltran_render, only: renderer_t, renderer_init, renderer_destroy, &
       renderer_build_frame, renderer_write_frame
  use swirltran_plain, only: plain_write_sentence
  use swirltran_tty, only: tty_state_t, tty_enter_display, tty_restore
  implicit none
  private

  public :: swirl_live_t
  public :: swirl_live_open, swirl_live_draw, swirl_live_close

  type :: swirl_live_t
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    integer :: nx = 0
    integer :: ny = 0
    integer :: disp_nx = 0
    integer :: disp_ny = 0
    logical :: resample = .false.
    integer :: color_mode = MODE_PLAIN
    integer :: theme_id = THEME_AMBER
    integer :: out_unit = output_unit
    integer :: frame_idx = 0
    logical :: has_range = .false.
    real(dp) :: vmin = 0.0_dp
    real(dp) :: vmax = 1.0_dp
    logical :: flip_y = .true.
    logical :: active = .false.
    real(sp), allocatable :: scratch(:, :)
    real(sp), allocatable :: disp_scratch(:, :)
  end type swirl_live_t

  interface swirl_live_draw
    module procedure swirl_live_draw_sp
    module procedure swirl_live_draw_dp
  end interface swirl_live_draw

contains

  !> Open a live terminal display session (auto-detecting truecolor/256/plain).
  !> Pass fit_terminal=.true. to automatically bilinear-resample arbitrary or odd-height
  !> grids into an even half-block viewport fitting max_cols x max_rows (default 80x24).
  subroutine swirl_live_open(view, nx, ny, st, theme, force_plain, use_alt, &
       use_sync, out_unit, vmin, vmax, flip_y, display, afterglow_ms, &
       fit_terminal, max_cols, max_rows)
    type(swirl_live_t), intent(inout) :: view
    integer, intent(in) :: nx, ny
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: theme, display
    logical, intent(in), optional :: force_plain, use_alt, use_sync
    integer, intent(in), optional :: out_unit, max_cols, max_rows
    real(dp), intent(in), optional :: vmin, vmax
    logical, intent(in), optional :: flip_y, fit_terminal
    real(sp), intent(in), optional :: afterglow_ms
    integer :: tid, cmode, uout, dprof, lim_w, lim_h, dnx, dny
    real(sp) :: decay_lam
    real(dp) :: sc
    logical :: alt_on, sync_on, do_fit

    if (view%active) call swirl_live_close(view)
    view%active = .false.
    view%frame_idx = 0
    view%nx = nx; view%ny = ny
    do_fit = .false.
    if (present(fit_terminal)) do_fit = fit_terminal
    if (nx < 2 .or. ny < 2 .or. ((.not. do_fit) .and. mod(ny, 2) /= 0)) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_live_open: nx>=2 and even ny>=2 required (or set fit_terminal=.true.)')
      return
    end if
    if (do_fit) then
      lim_w = 80; lim_h = 44
      if (present(max_cols)) lim_w = max(8, min(400, max_cols))
      if (present(max_rows)) lim_h = max(4, min(200, (max_rows - 2) * 2))
      sc = min(1.0_dp, min(real(lim_w, dp) / real(nx, dp), real(lim_h, dp) / real(ny, dp)))
      dnx = max(2, nint(real(nx, dp) * sc))
      dny = max(2, 2 * max(1, nint(real(ny, dp) * sc * 0.5_dp)))
      view%disp_nx = dnx
      view%disp_ny = dny
      view%resample = (dnx /= nx .or. dny /= ny)
    else
      view%disp_nx = nx
      view%disp_ny = ny
      view%resample = .false.
    end if
    tid = THEME_AMBER
    if (present(theme)) then
      call palette_theme_from_name(theme, tid, st)
      if (.not. status_is_ok(st)) return
    end if
    dprof = DISPLAY_OLED
    if (present(display)) then
      call display_profile_from_name(display, dprof, st)
      if (.not. status_is_ok(st)) return
    end if
    decay_lam = 0.0_sp
    if (present(afterglow_ms)) then
      if (.not. ieee_is_finite(afterglow_ms)) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_live_open: afterglow_ms must be finite'); return
      end if
      if (afterglow_ms < 0.0_sp .or. afterglow_ms > 60000.0_sp) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_live_open: afterglow_ms out of [0, 60000]'); return
      end if
      if (afterglow_ms > 0.0_sp) decay_lam = min(0.99_sp, exp(-1000.0_sp / (30.0_sp * afterglow_ms)))
    end if
    cmode = detect_color_mode()
    if (present(force_plain)) then
      if (force_plain) cmode = MODE_PLAIN
    end if
    alt_on = .true.
    if (present(use_alt)) alt_on = use_alt
    sync_on = .true.
    if (present(use_sync)) sync_on = use_sync
    uout = output_unit
    if (present(out_unit)) uout = out_unit

    view%theme_id = tid
    view%color_mode = cmode
    view%out_unit = uout
    if (present(vmin) .neqv. present(vmax)) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_live_open: vmin and vmax must be passed together'); return
    end if
    view%has_range = (present(vmin) .and. present(vmax))
    if (view%has_range) then
      if (.not. (ieee_is_finite(vmin) .and. ieee_is_finite(vmax))) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_live_open: vmin/vmax must be finite'); return
      end if
      if (vmax <= vmin) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_live_open: vmax must exceed vmin'); return
      end if
      view%vmin = vmin; view%vmax = vmax
    end if
    view%flip_y = .true.
    if (present(flip_y)) view%flip_y = flip_y

    call renderer_init(view%r, view%disp_nx, view%disp_ny, cmode, tid, st, &
         use_sync=sync_on, hysteresis=4, decay_lambda=decay_lam, quant_step=3, &
         display_profile=dprof)
    if (.not. status_is_ok(st)) return
    view%color_mode = view%r%mode
    allocate(view%scratch(nx, ny))
    if (view%resample) allocate(view%disp_scratch(view%disp_nx, view%disp_ny))
    if (view%color_mode /= MODE_PLAIN) then
      call tty_enter_display(view%tty, uout, view%color_mode, alt_on)
    end if
    view%active = .true.
  end subroutine swirl_live_open

  pure subroutine resample_bilinear_sp(src, snx, sny, dst, dnx, dny)
    integer, intent(in) :: snx, sny, dnx, dny
    real(sp), intent(in) :: src(snx, sny)
    real(sp), intent(out) :: dst(dnx, dny)
    integer :: i, j, x0, x1, y0, y1
    real(dp) :: fx, fy, wx, wy, v00, v10, v01, v11

    do j = 1, dny
      fy = real(j - 1, dp) * real(sny - 1, dp) / real(max(1, dny - 1), dp) + 1.0_dp
      y0 = max(1, min(sny, int(fy))); y1 = min(sny, y0 + 1)
      wy = fy - real(y0, dp)
      do i = 1, dnx
        fx = real(i - 1, dp) * real(snx - 1, dp) / real(max(1, dnx - 1), dp) + 1.0_dp
        x0 = max(1, min(snx, int(fx))); x1 = min(snx, x0 + 1)
        wx = fx - real(x0, dp)
        v00 = real(src(x0, y0), dp); v10 = real(src(x1, y0), dp)
        v01 = real(src(x0, y1), dp); v11 = real(src(x1, y1), dp)
        dst(i, j) = real((1.0_dp - wy) * ((1.0_dp - wx) * v00 + wx * v10) + &
                         wy * ((1.0_dp - wx) * v01 + wx * v11), sp)
      end do
    end do
  end subroutine resample_bilinear_sp

  !> Draw one 2D real32 field frame to the terminal (or plain text if MODE_PLAIN).
  subroutine swirl_live_draw_sp(view, field, st, hud)
    type(swirl_live_t), intent(inout) :: view
    real(sp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: hud
    character(len=160) :: hud_line

    if (.not. view%active) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_live_draw: view not open'); return
    end if
    if (size(field, 1) /= view%nx .or. size(field, 2) /= view%ny) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_live_draw: array shape mismatch'); return
    end if
    if (view%has_range) then
      call swirl_normalize(field, view%scratch, &
           vmin=real(max(-real(huge(1.0_sp), dp), min(real(huge(1.0_sp), dp), view%vmin)), sp), &
           vmax=real(max(-real(huge(1.0_sp), dp), min(real(huge(1.0_sp), dp), view%vmax)), sp), &
           signed_mode=(view%theme_id == THEME_ANOMALY), flip_y=view%flip_y)
    else
      call swirl_normalize(field, view%scratch, signed_mode=(view%theme_id == THEME_ANOMALY), &
           flip_y=view%flip_y)
    end if
    view%frame_idx = view%frame_idx + 1
    if (view%resample) then
      call resample_bilinear_sp(view%scratch, view%nx, view%ny, &
           view%disp_scratch, view%disp_nx, view%disp_ny)
    end if
    if (view%color_mode == MODE_PLAIN) then
      if (present(hud)) then
        call plain_write_sentence(view%out_unit, view%frame_idx, view%scratch, &
             view%nx, view%ny, label=trim(hud), diverging=(view%theme_id == THEME_ANOMALY))
      else
        call plain_write_sentence(view%out_unit, view%frame_idx, view%scratch, &
             view%nx, view%ny, diverging=(view%theme_id == THEME_ANOMALY))
      end if
      st = status_ok()
    else
      hud_line = ''
      if (present(hud)) hud_line = trim(hud)
      if (view%resample) then
        call renderer_build_frame(view%r, view%disp_scratch, hud_line, st)
      else
        call renderer_build_frame(view%r, view%scratch, hud_line, st)
      end if
      if (status_is_ok(st)) call renderer_write_frame(view%r, view%out_unit, st)
    end if
  end subroutine swirl_live_draw_sp

  !> Draw one 2D real64 field frame to the terminal (or plain text if MODE_PLAIN).
  subroutine swirl_live_draw_dp(view, field, st, hud)
    type(swirl_live_t), intent(inout) :: view
    real(dp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: hud
    character(len=160) :: hud_line

    if (.not. view%active) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_live_draw: view not open'); return
    end if
    if (size(field, 1) /= view%nx .or. size(field, 2) /= view%ny) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_live_draw: array shape mismatch'); return
    end if
    if (view%has_range) then
      call swirl_normalize(field, view%scratch, vmin=view%vmin, vmax=view%vmax, &
           signed_mode=(view%theme_id == THEME_ANOMALY), flip_y=view%flip_y)
    else
      call swirl_normalize(field, view%scratch, signed_mode=(view%theme_id == THEME_ANOMALY), &
           flip_y=view%flip_y)
    end if
    view%frame_idx = view%frame_idx + 1
    if (view%resample) then
      call resample_bilinear_sp(view%scratch, view%nx, view%ny, &
           view%disp_scratch, view%disp_nx, view%disp_ny)
    end if
    if (view%color_mode == MODE_PLAIN) then
      if (present(hud)) then
        call plain_write_sentence(view%out_unit, view%frame_idx, view%scratch, &
             view%nx, view%ny, label=trim(hud), diverging=(view%theme_id == THEME_ANOMALY))
      else
        call plain_write_sentence(view%out_unit, view%frame_idx, view%scratch, &
             view%nx, view%ny, diverging=(view%theme_id == THEME_ANOMALY))
      end if
      st = status_ok()
    else
      hud_line = ''
      if (present(hud)) hud_line = trim(hud)
      if (view%resample) then
        call renderer_build_frame(view%r, view%disp_scratch, hud_line, st)
      else
        call renderer_build_frame(view%r, view%scratch, hud_line, st)
      end if
      if (status_is_ok(st)) call renderer_write_frame(view%r, view%out_unit, st)
    end if
  end subroutine swirl_live_draw_dp

  !> Restore terminal state and release buffers cleanly.
  subroutine swirl_live_close(view)
    type(swirl_live_t), intent(inout) :: view
    if (.not. view%active) return
    if (view%color_mode /= MODE_PLAIN) then
      call tty_restore(view%tty, view%out_unit)
    end if
    call renderer_destroy(view%r)
    if (allocated(view%scratch)) deallocate(view%scratch)
    if (allocated(view%disp_scratch)) deallocate(view%disp_scratch)
    view%active = .false.
  end subroutine swirl_live_close

end module swirltran_live
