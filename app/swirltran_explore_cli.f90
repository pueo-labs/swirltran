!> Wave 49: Interactive BYOD Scientific Data Explorer (`swirltran explore <path>`).
!>
!> Pure standard Fortran 2018. Opens any local dataset (.nc, .vtk, .npy, .csv, .asc,
!> --raw, --fortran-seq, or SWRLPK01 scene pack) with:
!>   - Live crosshair probe (arrow keys or mouse click/drag) showing (ix, iy),
!>     georeferenced (lat, lon), value, units, and co-located fields
!>   - Live field cycling (f/F), frame scrubbing (,/. Space), and derived physics
!>     quantities (g: raw, |grad|, laplacian, anomaly, |u| speed, vorticity, divergence, KE)
!>   - Instant global max/min hotspot jump (x/y), robust 2nd-98th percentile contrast
!>     clip (p), log10 scaling (L), live Scientific Scope transect+histogram (k),
!>     7 OKLab palettes (t), 4 display optics (d), and instant PNG snapshot (s).
module swirltran_explore_cli
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_is_ok
  use swirltran_palette, only: NUM_THEMES, NUM_DISPLAY_PROFILES, THEME_THERMAL, THEME_ANOMALY, &
       DISPLAY_OLED, DISPLAY_CRT, DISPLAY_VECTOR, DISPLAY_LCD, &
       palette_lut_t, palette_init, palette_theme_name, display_profile_name
  use swirltran_png, only: write_rgb_png
  use swirltran_scene, only: scene_pack_t, scene_destroy
  use swirltran_scene_display, only: scene_prov_t, scene_is_nodata, scene_kind_badge, &
       scene_sanitize_ascii
  use swirltran_analysis, only: DERIVE_NONE, DERIVE_GRAD, DERIVE_LAPLACIAN, DERIVE_ANOMALY, &
       DERIVE_SPEED, DERIVE_VORTICITY, DERIVE_DIVERGENCE, DERIVE_KE, &
       field_stats_t, compute_field_stats, compute_derived_field, compute_robust_bounds, &
       derive_kind_label, derive_kind_units, format_scope_line
  use swirltran_ansi, only: MODE_PLAIN
  use swirltran_render, only: renderer_t, renderer_init, renderer_destroy, &
       renderer_set_display, renderer_build_rgb_frame, renderer_write_frame
  use swirltran_tty, only: EV_KEY, EV_MOUSE, KEY_ESC, KEY_SPACE, &
       KEY_UP, KEY_DOWN, KEY_LEFT, KEY_RIGHT, &
       tty_state_t, tty_event_t, tty_query_size, tty_enter_display, tty_enter_raw, &
       tty_enable_mouse, tty_poll_event, tty_restore
  use swirltran_data_cli, only: data_cli_cfg_t, load_any_grid_to_pack, &
       check_scene_selection, detect_pack_vector_pair
  implicit none
  private

  public :: run_explore_cli

contains

  subroutine run_explore_cli(path, q_frame, field_idx, color_mode, tid_in, disp_in, &
       target_fps, max_frames, sync_on, skip_alt, is_headless, live_keys, &
       hyst, quant_step, dither_on, dither_set, log_init, scope_init, &
       has_vmin, vmin_in, has_vmax, vmax_in, cap_path, cfg)
    character(len=*), intent(in) :: path, cap_path
    integer, intent(in) :: q_frame, field_idx, color_mode, tid_in, disp_in
    integer, intent(in) :: target_fps, max_frames, hyst, quant_step
    logical, intent(in) :: sync_on, skip_alt, is_headless, live_keys
    logical, intent(in) :: dither_on, dither_set, log_init, scope_init, has_vmin, has_vmax
    real(dp), intent(in) :: vmin_in, vmax_in
    type(data_cli_cfg_t), intent(in) :: cfg

    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(field_stats_t) :: fs
    type(palette_lut_t) :: lut
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(tty_event_t) :: ev
    type(status_t) :: rst, tty_st
    real(sp), allocatable :: work(:, :)
    integer, allocatable :: rgb(:, :, :), shot_rgb(:, :, :)
    integer :: cur_f, cur_fld, cur_dk, uv_u, uv_v, cur_tid, user_tid, cur_disp
    integer :: cx, cy, max_ix, max_iy, min_ix, min_iy, scale_f, vw, vh, iter, n_lim
    integer :: shot_s, shot_w, shot_h, kc, nv_b, ev_i, term_c, term_r, snap_seq, toast_ttl
    real(dp) :: vlo, vhi, max_v, min_v, c_val, lat_c, lon_c, target_dt_s
    integer(i64) :: c_rate, c_target, c_now, dt_ticks
    logical :: has_vec, clip_on, log_on, scope_on, paused, quit_now, need_recompute
    logical :: sz_ok, snap_ex
    character(len=220) :: footer
    character(len=160) :: scope_s
    character(len=96) :: toast_s
    character(len=40) :: snap_path
    character(len=24) :: units_s, val_s
    character(len=32) :: utc_s

    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call check_scene_selection(sc, q_frame, field_idx, path)
    call detect_pack_vector_pair(sc, cfg%u_field, cfg%v_field, uv_u, uv_v)
    has_vec = (uv_u >= 1 .and. uv_u <= sc%nfields .and. uv_v >= 1 .and. uv_v <= sc%nfields)

    cur_f = q_frame
    cur_fld = field_idx
    cur_dk = cfg%derive_kind
    user_tid = tid_in
    cur_tid = user_tid
    if (cur_dk == DERIVE_ANOMALY .or. cur_dk == DERIVE_VORTICITY .or. &
        cur_dk == DERIVE_DIVERGENCE .or. cur_dk == DERIVE_LAPLACIAN) then
      cur_tid = THEME_ANOMALY
    end if
    cur_disp = disp_in
    clip_on = .false.
    log_on = log_init
    scope_on = scope_init
    paused = (sc%nt == 1)
    quit_now = .false.
    need_recompute = .true.
    snap_seq = 0; toast_ttl = 0; toast_s = ''

    allocate(work(sc%nx, sc%ny))
    call compute_derived_field(sc, cur_f, cur_fld, cur_dk, uv_u, uv_v, work, rst)
    if (.not. status_is_ok(rst)) then
      deallocate(work); call scene_destroy(sc)
      write(error_unit, '(a)') trim(rst%message); stop 2, quiet=.true.
    end if
    call locate_extrema(work, sc%nx, sc%ny, sc%nodata_value, min_ix, min_iy, min_v, max_ix, max_iy, max_v)
    cx = max_ix; cy = max_iy

    term_c = 160; term_r = 46
    if ((.not. is_headless) .and. color_mode /= MODE_PLAIN) then
      call tty_query_size(term_c, term_r, sz_ok)
      if (.not. sz_ok) then
        term_c = 120; term_r = 36
      end if
      term_c = max(40, min(320, term_c))
      term_r = max(14, min(120, term_r))
    end if
    scale_f = max(1, min(4, min(term_c / max(1, sc%nx), (2 * (term_r - 2)) / max(1, sc%ny))))
    vw = min(term_c, sc%nx * scale_f)
    vh = min(2 * (term_r - 2), sc%ny * scale_f)
    vw = max(2, vw)
    vh = max(2, vh)
    if (mod(vh, 2) /= 0) vh = vh - 1
    if (vh < 2) vh = 2
    allocate(rgb(3, vw, vh))
    call palette_init(lut, cur_tid, rst)

    if ((.not. is_headless) .and. color_mode /= MODE_PLAIN) then
      call renderer_init(r, vw, vh, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, quant_step=quant_step, &
           display_profile=cur_disp, dither=merge(dither_on, color_mode == 2, dither_set))
      if (.not. status_is_ok(rst)) then
        deallocate(work, rgb); call scene_destroy(sc)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
      if (live_keys) then
        call tty_enter_raw(tty, tty_st)
        if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(max(1, target_fps), dp)
    dt_ticks = max(1_i64, nint(target_dt_s * real(c_rate, dp), i64))
    call system_clock(c_target)

    n_lim = merge(max_frames, 1, max_frames > 0)
    if ((.not. is_headless) .and. color_mode /= MODE_PLAIN .and. max_frames <= 0 .and. &
        len_trim(cap_path) == 0 .and. live_keys) then
      n_lim = 0  ! Interactive explorer stays open until q / Esc / Ctrl-C.
    end if

    iter = 0
    do while (.not. quit_now)
      iter = iter + 1
      if (need_recompute) then
        call compute_derived_field(sc, cur_f, cur_fld, cur_dk, uv_u, uv_v, work, rst)
        if (.not. status_is_ok(rst)) then
          cur_dk = DERIVE_NONE
          call compute_derived_field(sc, cur_f, cur_fld, cur_dk, uv_u, uv_v, work, rst)
        end if
        call locate_extrema(work, sc%nx, sc%ny, sc%nodata_value, min_ix, min_iy, min_v, max_ix, max_iy, max_v)
        call compute_field_stats(work, sc%nx, sc%ny, sc%nodata_value, fs)
        if (clip_on) then
          call compute_robust_bounds(work, sc%nx, sc%ny, sc%nodata_value, 0.02_dp, 0.98_dp, vlo, vhi, nv_b)
        else
          vlo = merge(vmin_in, fs%vmin, has_vmin)
          vhi = merge(vmax_in, fs%vmax, has_vmax)
        end if
        need_recompute = .false.
      end if

      units_s = derive_kind_units(cur_dk, trim(sc%field_units(cur_fld)))
      if (prov%loaded .and. cur_f <= prov%n_times) then
        utc_s = trim(prov%valid_utc(cur_f))
      else
        write(utc_s, '(a,i0)') 'FRAME-', cur_f
      end if

      if ((.not. is_headless) .and. color_mode /= MODE_PLAIN) then
        call render_explore_rgb(work, sc%nx, sc%ny, sc%nodata_value, vlo, vhi, log_on, &
             lut, cur_disp, cx, cy, rgb, vw, vh)
        if (toast_ttl > 0) then
          footer = ' ' // trim(toast_s)
          toast_ttl = toast_ttl - 1
        else if (scope_on) then
          scope_s = format_scope_line(work, sc%nx, sc%ny, cy, sc%nodata_value)
          footer = ' ' // trim(scope_s) // '  [k:probe]'
        else
          if (scene_is_nodata(work(cx, cy), sc%nodata_value)) then
            val_s = 'NODATA'
          else
            c_val = real(work(cx, cy), dp)
            write(val_s, '(es10.3)') c_val
            val_s = adjustl(val_s)
          end if
          if (prov%has_bbox) then
            lon_c = prov%lon_min + (real(cx, dp) - 0.5_dp) / real(sc%nx, dp) * (prov%lon_max - prov%lon_min)
            lat_c = prov%lat_min + (real(cy, dp) - 0.5_dp) / real(sc%ny, dp) * (prov%lat_max - prov%lat_min)
            write(footer, '(a,a,a,a,a,i0,a,i0,a,i0,a,i0,a,f6.1,a,f7.1,a,a,1x,a,a)') &
                 ' ', trim(sc%field_names(cur_fld)), '[', trim(derive_kind_label(cur_dk)), &
                 '] f=', cur_f, '/', sc%nt, ' (', cx, ',', cy, ' ', lat_c, 'N,', lon_c, 'E)=', &
                 trim(val_s), trim(units_s), &
                 '  f:Fld g:Der ,/.:Frm x/y:Ext p:Clip L:Log k:Scp t:Pal d:Opt s:Snap q:Quit'
          else
            write(footer, '(a,a,a,a,a,i0,a,i0,a,i0,a,i0,a,a,1x,a,a)') &
                 ' ', trim(sc%field_names(cur_fld)), '[', trim(derive_kind_label(cur_dk)), &
                 '] f=', cur_f, '/', sc%nt, ' (', cx, ',', cy, ')=', trim(val_s), trim(units_s), &
                 '  f:Fld g:Der ,/.:Frm x/y:Ext p:Clip L:Log k:Scp t:Pal d:Opt s:Snap q:Quit'
          end if
        end if
        call renderer_build_rgb_frame(r, rgb, trim(footer), rst)
        if (status_is_ok(rst)) call renderer_write_frame(r, output_unit, rst)
        if (.not. status_is_ok(rst)) exit

        if (live_keys .and. tty%raw_active) then
          do ev_i = 1, 16
            call tty_poll_event(tty, ev)
            if (ev%kind == EV_KEY) then
              kc = ev%key_code
              if (kc == iachar('q') .or. kc == iachar('Q') .or. kc == 3 .or. kc == KEY_ESC) then
                quit_now = .true.; exit
              else if (kc == KEY_LEFT) then
                cx = max(1, cx - 1)
              else if (kc == KEY_RIGHT) then
                cx = min(sc%nx, cx + 1)
              else if (kc == KEY_UP) then
                cy = min(sc%ny, cy + 1)
              else if (kc == KEY_DOWN) then
                cy = max(1, cy - 1)
              else if (kc == iachar('f')) then
                cur_fld = mod(cur_fld, sc%nfields) + 1; need_recompute = .true.
              else if (kc == iachar('F')) then
                cur_fld = merge(sc%nfields, cur_fld - 1, cur_fld == 1); need_recompute = .true.
              else if (kc == iachar('g') .or. kc == iachar('G')) then
                cur_dk = next_derive_mode(cur_dk, has_vec)
                if (cur_dk == DERIVE_ANOMALY .or. cur_dk == DERIVE_VORTICITY .or. &
                    cur_dk == DERIVE_DIVERGENCE .or. cur_dk == DERIVE_LAPLACIAN) then
                  cur_tid = THEME_ANOMALY
                else
                  cur_tid = user_tid
                end if
                call palette_init(lut, cur_tid, rst)
                need_recompute = .true.
              else if (kc == iachar(',') .or. kc == iachar('[')) then
                cur_f = merge(sc%nt, cur_f - 1, cur_f == 1); paused = .true.; need_recompute = .true.
              else if (kc == iachar('.') .or. kc == iachar(']')) then
                cur_f = mod(cur_f, sc%nt) + 1; paused = .true.; need_recompute = .true.
              else if (kc == KEY_SPACE) then
                paused = .not. paused
              else if (kc == iachar('x') .or. kc == iachar('X')) then
                cx = max_ix; cy = max_iy
              else if (kc == iachar('y') .or. kc == iachar('Y')) then
                cx = min_ix; cy = min_iy
              else if (kc == iachar('p') .or. kc == iachar('P')) then
                clip_on = .not. clip_on; need_recompute = .true.
              else if (kc == iachar('l') .or. kc == iachar('L')) then
                log_on = .not. log_on
              else if (kc == iachar('k') .or. kc == iachar('K')) then
                scope_on = .not. scope_on
              else if (kc == iachar('t') .or. kc == iachar('T')) then
                cur_tid = mod(cur_tid, NUM_THEMES) + 1
                user_tid = cur_tid
                call palette_init(lut, cur_tid, rst)
                toast_s = 'theme: ' // trim(palette_theme_name(cur_tid))
                toast_ttl = 18
              else if (kc == iachar('d') .or. kc == iachar('D')) then
                cur_disp = mod(cur_disp, NUM_DISPLAY_PROFILES) + 1
                call renderer_set_display(r, cur_disp)
                toast_s = 'optics: ' // trim(display_profile_name(cur_disp))
                toast_ttl = 18
              else if (kc == iachar('s') .or. kc == iachar('S')) then
                do
                  snap_seq = snap_seq + 1
                  write(snap_path, '(a,i4.4,a)') 'explore_snap_', snap_seq, '.png'
                  inquire(file=trim(snap_path), exist=snap_ex)
                  if ((.not. snap_ex) .or. snap_seq >= 9999) exit
                end do
                call save_explore_png(trim(snap_path), work, sc%nx, sc%ny, sc%nodata_value, &
                     vlo, vhi, log_on, lut, cur_disp, cx, cy, trim(sc%title), rst)
                if (status_is_ok(rst)) then
                  toast_s = 'saved: ' // trim(snap_path)
                else
                  toast_s = 'snapshot failed: ' // trim(rst%message)
                end if
                toast_ttl = 24
              end if
            else if (ev%kind == EV_MOUSE .and. ev%mouse_press) then
              if (ev%mouse_row >= 1 .and. ev%mouse_row <= vh / 2 .and. &
                  ev%mouse_col >= 1 .and. ev%mouse_col <= vw) then
                cx = max(1, min(sc%nx, 1 + ((ev%mouse_col - 1) * sc%nx) / max(1, vw)))
                cy = max(1, min(sc%ny, sc%ny - ((2 * ev%mouse_row - 2) * sc%ny) / max(1, vh)))
              end if
            else
              exit
            end if
          end do
        end if

        if ((.not. paused) .and. sc%nt > 1) then
          cur_f = mod(cur_f, sc%nt) + 1
          need_recompute = .true.
        end if
        c_target = c_target + dt_ticks
        call system_clock(c_now)
        if (c_now < c_target) then
          do
            call system_clock(c_now)
            if (c_now >= c_target) exit
          end do
        else
          c_target = c_now
        end if
      end if

      if (n_lim > 0 .and. iter >= n_lim) exit
      if (is_headless .or. color_mode == MODE_PLAIN .or. (.not. tty%raw_active)) exit
    end do

    if ((.not. is_headless) .and. color_mode /= MODE_PLAIN) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if

    if (len_trim(cap_path) > 0) then
      shot_s = max(1, min(16, 640 / max(1, max(sc%nx, sc%ny))))
      shot_w = min(1600, sc%nx * shot_s)
      shot_h = min(1600, sc%ny * shot_s)
      allocate(shot_rgb(3, shot_w, shot_h))
      call render_explore_rgb(work, sc%nx, sc%ny, sc%nodata_value, vlo, vhi, log_on, &
           lut, cur_disp, cx, cy, shot_rgb, shot_w, shot_h)
      call write_rgb_png(trim(cap_path), shot_rgb, shot_w, shot_h, rst, &
           description='swirltran BYOD Data Explorer: ' // trim(sc%field_names(cur_fld)) // &
                       ' [' // trim(derive_kind_label(cur_dk)) // ']')
      deallocate(shot_rgb)
      if (.not. status_is_ok(rst)) then
        deallocate(work, rgb); call scene_destroy(sc)
        write(error_unit, '(a)') trim(rst%message); stop 5, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved explorer PNG: ', trim(cap_path)
    end if

    if (is_headless .or. color_mode == MODE_PLAIN) then
      scope_s = format_scope_line(work, sc%nx, sc%ny, cy, sc%nodata_value)
      write(output_unit, '(a)') repeat('=', 76)
      write(output_unit, '(a,a,a,a)') 'SWIRLTRAN EXPLORE [', scene_kind_badge(sc%scene_kind), '] ', &
           scene_sanitize_ascii(sc%title)
      write(output_unit, '(a)') repeat('-', 76)
      write(output_unit, '(a,a,a,a,a,a,a,i0,a,i0,a,i0,a,i0,a,a)') &
           'field    : ', trim(sc%field_names(cur_fld)), ' [', trim(derive_kind_label(cur_dk)), &
           '] (', trim(units_s), ')  grid=', sc%nx, 'x', sc%ny, '  frame=', cur_f, '/', sc%nt, &
           '  utc=', trim(utc_s)
      write(output_unit, '(a,es11.3,a,es11.3,a,es11.3,a,es11.3,a,es11.3)') &
           'stats    : min=', fs%vmin, ' p50=', fs%p50, ' mean=', fs%mean, &
           ' p95=', fs%p95, ' max=', fs%vmax
      if (prov%has_bbox) then
        lon_c = prov%lon_min + (real(max_ix, dp) - 0.5_dp) / real(sc%nx, dp) * (prov%lon_max - prov%lon_min)
        lat_c = prov%lat_min + (real(max_iy, dp) - 0.5_dp) / real(sc%ny, dp) * (prov%lat_max - prov%lat_min)
        write(output_unit, '(a,i0,a,i0,a,f6.2,a,f7.2,a,es12.4,1x,a)') &
             'max spot : (', max_ix, ',', max_iy, ')  (', lat_c, 'N, ', lon_c, 'E)  val=', max_v, trim(units_s)
        lon_c = prov%lon_min + (real(min_ix, dp) - 0.5_dp) / real(sc%nx, dp) * (prov%lon_max - prov%lon_min)
        lat_c = prov%lat_min + (real(min_iy, dp) - 0.5_dp) / real(sc%ny, dp) * (prov%lat_max - prov%lat_min)
        write(output_unit, '(a,i0,a,i0,a,f6.2,a,f7.2,a,es12.4,1x,a)') &
             'min spot : (', min_ix, ',', min_iy, ')  (', lat_c, 'N, ', lon_c, 'E)  val=', min_v, trim(units_s)
      else
        write(output_unit, '(a,i0,a,i0,a,es12.4,1x,a)') &
             'max spot : (', max_ix, ',', max_iy, ')  val=', max_v, trim(units_s)
        write(output_unit, '(a,i0,a,i0,a,es12.4,1x,a)') &
             'min spot : (', min_ix, ',', min_iy, ')  val=', min_v, trim(units_s)
      end if
      write(output_unit, '(a)') trim(scope_s)
      write(output_unit, '(a)') repeat('=', 76)
    end if

    deallocate(work, rgb)
    call scene_destroy(sc)
  end subroutine run_explore_cli

  pure integer function next_derive_mode(cur, has_vec) result(nxt)
    integer, intent(in) :: cur
    logical, intent(in) :: has_vec
    select case (cur)
    case (DERIVE_NONE);       nxt = DERIVE_GRAD
    case (DERIVE_GRAD);       nxt = DERIVE_LAPLACIAN
    case (DERIVE_LAPLACIAN);  nxt = DERIVE_ANOMALY
    case (DERIVE_ANOMALY);    nxt = merge(DERIVE_SPEED, DERIVE_NONE, has_vec)
    case (DERIVE_SPEED);      nxt = DERIVE_VORTICITY
    case (DERIVE_VORTICITY);  nxt = DERIVE_DIVERGENCE
    case (DERIVE_DIVERGENCE); nxt = DERIVE_KE
    case default;             nxt = DERIVE_NONE
    end select
  end function next_derive_mode

  pure subroutine locate_extrema(fld, nx, ny, nodata, min_ix, min_iy, min_v, max_ix, max_iy, max_v)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: fld(nx, ny), nodata
    integer, intent(out) :: min_ix, min_iy, max_ix, max_iy
    real(dp), intent(out) :: min_v, max_v
    integer :: i, j
    real(dp) :: v
    logical :: found

    min_ix = 1; min_iy = 1; max_ix = 1; max_iy = 1
    min_v = 0.0_dp; max_v = 0.0_dp; found = .false.
    do j = 1, ny
      do i = 1, nx
        if (scene_is_nodata(fld(i, j), nodata)) cycle
        v = real(fld(i, j), dp)
        if (.not. found) then
          min_v = v; max_v = v; min_ix = i; min_iy = j; max_ix = i; max_iy = j; found = .true.
        else
          if (v < min_v) then; min_v = v; min_ix = i; min_iy = j; end if
          if (v > max_v) then; max_v = v; max_ix = i; max_iy = j; end if
        end if
      end do
    end do
  end subroutine locate_extrema

  pure subroutine render_explore_rgb(fld, nx, ny, nodata, vlo, vhi, log_on, lut, disp_prof, &
       cx, cy, rgb, vw, vh)
    integer, intent(in) :: nx, ny, disp_prof, cx, cy, vw, vh
    real(sp), intent(in) :: fld(nx, ny), nodata
    real(dp), intent(in) :: vlo, vhi
    logical, intent(in) :: log_on
    type(palette_lut_t), intent(in) :: lut
    integer, intent(out) :: rgb(3, vw, vh)
    integer :: i, j, px, py, k, cpx, cpy, d, r_c, g_c, b_c
    real(dp) :: lo_s, hi_s, span, v, vn, s_ref, a_lo, a_hi
    logical :: use_symlog

    use_symlog = log_on .and. (vlo < 0.0_dp .and. vhi > 0.0_dp)
    if (use_symlog) then
      s_ref = max(1.0e-12_dp, 0.01_dp * max(abs(vlo), abs(vhi)))
      lo_s = -log10(1.0_dp + abs(vlo) / s_ref)
      hi_s =  log10(1.0_dp + abs(vhi) / s_ref)
    else if (log_on) then
      a_lo = log10(max(1.0e-12_dp, abs(vlo) + 1.0e-12_dp))
      a_hi = log10(max(1.0e-12_dp, abs(vhi) + 1.0e-12_dp))
      lo_s = min(a_lo, a_hi)
      hi_s = max(a_lo, a_hi)
      s_ref = 1.0_dp
    else
      lo_s = vlo; hi_s = vhi; s_ref = 1.0_dp
    end if
    span = max(1.0e-12_dp, hi_s - lo_s)

    do py = 1, vh
      j = max(1, min(ny, ny - ((py - 1) * ny) / max(1, vh)))
      do px = 1, vw
        i = max(1, min(nx, 1 + ((px - 1) * nx) / max(1, vw)))
        if (scene_is_nodata(fld(i, j), nodata)) then
          if (mod(px + py, 4) == 0) then
            r_c = 86; g_c = 92; b_c = 102
          else
            r_c = 26; g_c = 30; b_c = 36
          end if
        else
          v = real(fld(i, j), dp)
          if (use_symlog) then
            v = sign(1.0_dp, v) * log10(1.0_dp + abs(v) / s_ref)
          else if (log_on) then
            v = log10(max(1.0e-12_dp, abs(v) + 1.0e-12_dp))
          end if
          vn = max(0.0_dp, min(1.0_dp, (v - lo_s) / span))
          k = max(0, min(255, nint(vn * 255.0_dp)))
          r_c = lut%rgb(1, k); g_c = lut%rgb(2, k); b_c = lut%rgb(3, k)
        end if
        select case (disp_prof)
        case (DISPLAY_CRT)
          if (mod(py, 2) == 0) then
            r_c = nint(0.86_dp * real(r_c, dp))
            g_c = nint(0.88_dp * real(g_c, dp))
            b_c = nint(0.86_dp * real(b_c, dp))
          end if
        case (DISPLAY_VECTOR)
          r_c = min(255, nint(1.08_dp * real(r_c, dp)))
          g_c = min(255, nint(1.10_dp * real(g_c, dp)))
          b_c = min(255, nint(1.08_dp * real(b_c, dp)))
        case (DISPLAY_LCD)
          r_c = min(255, nint(0.90_dp * real(r_c, dp) + 16.0_dp))
          g_c = min(255, nint(0.90_dp * real(g_c, dp) + 18.0_dp))
          b_c = min(255, nint(0.90_dp * real(b_c, dp) + 20.0_dp))
        case default
          continue
        end select
        rgb(1, px, py) = r_c; rgb(2, px, py) = g_c; rgb(3, px, py) = b_c
      end do
    end do

    ! Crisp glowing crosshair reticle centered on probed cell (cx, cy).
    cpx = max(1, min(vw, 1 + nint((real(cx, dp) - 0.5_dp) / real(max(1, nx), dp) * real(vw - 1, dp))))
    cpy = max(1, min(vh, 1 + nint((real(ny - cy, dp) + 0.5_dp) / real(max(1, ny), dp) * real(vh - 1, dp))))
    do d = -max(3, vw / max(1, nx) + 2), max(3, vw / max(1, nx) + 2)
      if (abs(d) < 2) cycle
      if (cpx + d >= 1 .and. cpx + d <= vw) rgb(:, cpx + d, cpy) = [255, 245, 210]
      if (cpy + d >= 1 .and. cpy + d <= vh) rgb(:, cpx, cpy + d) = [255, 245, 210]
    end do
  end subroutine render_explore_rgb

  subroutine save_explore_png(out_path, fld, nx, ny, nodata, vlo, vhi, log_on, lut, disp_prof, &
       cx, cy, title, st)
    character(len=*), intent(in) :: out_path, title
    integer, intent(in) :: nx, ny, disp_prof, cx, cy
    real(sp), intent(in) :: fld(nx, ny), nodata
    real(dp), intent(in) :: vlo, vhi
    logical, intent(in) :: log_on
    type(palette_lut_t), intent(in) :: lut
    type(status_t), intent(out) :: st
    integer :: s, w, h
    integer, allocatable :: img(:, :, :)

    s = max(1, min(16, 640 / max(1, max(nx, ny))))
    w = min(1600, nx * s); h = min(1600, ny * s)
    allocate(img(3, w, h))
    call render_explore_rgb(fld, nx, ny, nodata, vlo, vhi, log_on, lut, disp_prof, cx, cy, img, w, h)
    call write_rgb_png(out_path, img, w, h, st, description='swirltran explorer: ' // trim(title))
    deallocate(img)
  end subroutine save_explore_png

end module swirltran_explore_cli
