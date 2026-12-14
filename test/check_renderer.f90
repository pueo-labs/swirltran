!> Unit and byte-budget oracles for swirltran_render and swirltran_plain (K3, #5).
!>
!> Verifies LUT SGR fidelity, half-block top=fg / bottom=bg packing, worst-case
!> 39 bytes/cell budget, constant-frame run-length elision, unchanged-frame
!> silence, diffed-frame equivalence on a virtual reference canvas across motion,
!> theme switch, and invalidation, hysteresis suppression, and zero-ESC plain mode.
program check_renderer
  use swirltran_kinds, only: sp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_rng, only: counter_noise_f32, swirl_demo_field
  use swirltran_palette, only: THEME_AMBER, THEME_GREEN, THEME_P31, THEME_ANOMALY, &
       DISPLAY_CRT, LUT_SIZE, palette_lut_t, palette_init
  use swirltran_ansi, only: MODE_PLAIN, MODE_TRUE, MODE_256, HALF_BLOCK, ansi_lut_t, &
       ansi_lut_init, fg_seq, bg_seq, sync_start, sync_end, reset_seq
  use swirltran_render, only: renderer_t, canvas_t, renderer_init, &
       renderer_destroy, renderer_set_theme, renderer_set_display, &
       renderer_set_dither, renderer_adapt_bandwidth, renderer_invalidate, &
       renderer_build_frame, renderer_build_rgb_frame, renderer_frame_bytes, &
       renderer_frame_slice, canvas_init, canvas_destroy, canvas_apply_frame
  use swirltran_plain, only: plain_field_sentence
  implicit none

  integer :: failures, k, i, j, step
  type(palette_lut_t) :: plut
  type(ansi_lut_t) :: alut
  type(renderer_t) :: r_diff, r_full, r_tiny
  type(canvas_t) :: c_diff, c_full, c_tiny
  type(status_t) :: st
  character(len=:), allocatable :: frame_s
  character(len=160) :: sentence
  real(sp) :: f_tiny(4, 4), f_motion(24, 16), f_const(16, 12), f_swirl(160, 96)
  integer :: rgb_a(3, 8, 6), rgb_b(3, 8, 6)
  logical :: skip_next
  integer :: expected_top(3), expected_bot(3), n_bytes, max_cell_bytes
  integer(i64) :: sum_bytes
  integer :: mean_steady_bytes

  failures = 0

  ! 1. Precomputed ANSI LUT matches fg_seq / bg_seq for all 256 levels.
  call palette_init(plut, THEME_AMBER, st)
  call expect(status_is_ok(st), 'palette_init amber')
  call ansi_lut_init(alut, plut, MODE_TRUE)
  do k = 0, LUT_SIZE - 1
    call expect(alut%fg_full(k)(1:alut%fg_flen(k)) == fg_seq(MODE_TRUE, plut%rgb(:, k)), &
         'truecolor LUT fg matches fg_seq')
    call expect(alut%bg_full(k)(1:alut%bg_flen(k)) == bg_seq(MODE_TRUE, plut%rgb(:, k)), &
         'truecolor LUT bg matches bg_seq')
  end do
  call ansi_lut_init(alut, plut, MODE_256)
  do k = 0, LUT_SIZE - 1
    call expect(alut%fg_full(k)(1:alut%fg_flen(k)) == fg_seq(MODE_256, plut%rgb(:, k)), &
         '256-color LUT fg matches fg_seq')
    call expect(alut%bg_full(k)(1:alut%bg_flen(k)) == bg_seq(MODE_256, plut%rgb(:, k)), &
         '256-color LUT bg matches bg_seq')
  end do

  ! 2. Half-block top=fg, bottom=bg verification on a 4x4 grid (4 cols x 2 rows).
  f_tiny = 0.0_sp
  f_tiny(1, 1) = 1.0_sp  ! top pixel of cell (col=1, row=1) -> LUT 255
  f_tiny(1, 2) = 0.0_sp  ! bottom pixel of cell (col=1, row=1) -> LUT 0
  call renderer_init(r_tiny, 4, 4, MODE_TRUE, THEME_AMBER, st, use_sync=.false.)
  call expect(status_is_ok(st), 'renderer_init tiny')
  call renderer_build_frame(r_tiny, f_tiny)
  call canvas_init(c_tiny, 4, 2)
  call canvas_apply_frame(c_tiny, renderer_frame_slice(r_tiny))
  expected_top = plut%rgb(:, 255)
  expected_bot = plut%rgb(:, 0)
  call expect(all(c_tiny%fg(:, 1, 1) == expected_top), 'half-block top pixel is foreground')
  call expect(all(c_tiny%bg(:, 1, 1) == expected_bot), 'half-block bottom pixel is background')
  call canvas_destroy(c_tiny)
  call renderer_destroy(r_tiny)

  ! 3. Constant frame elision and unchanged-frame silence.
  f_const = 0.5_sp
  call renderer_init(r_tiny, 16, 12, MODE_TRUE, THEME_GREEN, st, use_sync=.true.)
  call renderer_build_frame(r_tiny, f_const)
  call expect(r_tiny%last_sgr_emitted <= r_tiny%nrows, &
       'constant frame emits at most 1 SGR per row')
  call expect(r_tiny%last_sgr_emitted == 1, 'constant frame emits exactly 1 SGR total')

  ! Second identical frame emits only sync_start + sync_end.
  call renderer_build_frame(r_tiny, f_const)
  frame_s = renderer_frame_slice(r_tiny)
  call expect(r_tiny%last_changed_cells == 0, 'unchanged frame has 0 changed cells')
  call expect(frame_s == sync_start() // sync_end(), &
       'unchanged frame emits only sync wrapper')
  call renderer_destroy(r_tiny)

  ! 4. Worst-case cell byte bound: combined SGR + 3-byte half block <= 39 B/cell.
  call renderer_init(r_tiny, 16, 12, MODE_TRUE, THEME_AMBER, st, use_sync=.false.)
  do j = 1, 12
    do i = 1, 16
      f_const(i, j) = counter_noise_f32(77_i64, i, j, 1)
    end do
  end do
  call renderer_build_frame(r_tiny, f_const)
  n_bytes = renderer_frame_bytes(r_tiny)
  ! Upper bound: 39 bytes/cell + row cursor moves (<= 8 B * nrows) + 4 B reset.
  max_cell_bytes = 39 * (16 * 6) + 8 * 6 + len(reset_seq(MODE_TRUE))
  call expect(n_bytes <= max_cell_bytes, 'worst-case frame within 39 B/cell + row moves')
  call renderer_destroy(r_tiny)

  ! 5. Diffed frame equals full repaint across motion, theme switch, invalidation.
  call renderer_init(r_diff, 24, 16, MODE_TRUE, THEME_AMBER, st, use_sync=.true., hysteresis=0)
  call renderer_init(r_full, 24, 16, MODE_TRUE, THEME_AMBER, st, use_sync=.true., hysteresis=0)
  call canvas_init(c_diff, 24, 8)
  call canvas_init(c_full, 24, 8)

  do step = 1, 10
    if (step == 5) then
      call renderer_set_theme(r_diff, THEME_P31, st)
      call renderer_set_theme(r_full, THEME_P31, st)
    else if (step == 8) then
      call renderer_invalidate(r_diff)
    end if
    call swirl_demo_field(f_motion, 24, 16, step * 3, 42_i64)
    call renderer_build_frame(r_diff, f_motion)
    call renderer_invalidate(r_full)
    call renderer_build_frame(r_full, f_motion)

    call canvas_apply_frame(c_diff, renderer_frame_slice(r_diff))
    call canvas_apply_frame(c_full, renderer_frame_slice(r_full))
    call expect(all(c_diff%fg == c_full%fg) .and. all(c_diff%bg == c_full%bg), &
         'diffed canvas matches full repaint cell for cell')
  end do

  call canvas_destroy(c_diff)
  call canvas_destroy(c_full)
  call renderer_destroy(r_diff)
  call renderer_destroy(r_full)

  ! 6. Hysteresis suppresses tiny sub-threshold jitter.
  call renderer_init(r_tiny, 8, 8, MODE_TRUE, THEME_AMBER, st, use_sync=.false., hysteresis=3)
  f_tiny = 0.5_sp
  call renderer_build_frame(r_tiny, reshape([(0.5_sp, i = 1, 64)], [8, 8]))
  call renderer_build_frame(r_tiny, reshape([(0.5_sp + 2.0_sp / 255.0_sp, i = 1, 64)], [8, 8]))
  call expect(r_tiny%last_changed_cells == 0, 'hysteresis suppresses <= 3 LUT jitter')
  call renderer_build_frame(r_tiny, reshape([(0.5_sp + 10.0_sp / 255.0_sp, i = 1, 64)], [8, 8]))
  call expect(r_tiny%last_changed_cells == 32, 'hysteresis passes > 3 LUT change')
  call renderer_destroy(r_tiny)

  ! 6b. Hysteresis K < quant_step matches K = 0 on snapped levels (pinned semantics, #19).
  call renderer_init(r_diff, 24, 16, MODE_TRUE, THEME_AMBER, st, use_sync=.true., &
       hysteresis=0, quant_step=3)
  call renderer_init(r_full, 24, 16, MODE_TRUE, THEME_AMBER, st, use_sync=.true., &
       hysteresis=2, quant_step=3)
  do step = 1, 10
    call swirl_demo_field(f_motion, 24, 16, step, 42_i64)
    call renderer_build_frame(r_diff, f_motion)
    call renderer_build_frame(r_full, f_motion)
    call expect(renderer_frame_slice(r_diff) == renderer_frame_slice(r_full), &
         'hysteresis K = quant_step - 1 matches K = 0')
  end do
  call renderer_destroy(r_diff)
  call renderer_destroy(r_full)

  ! 7. Steady-state byte budget: warm up 30 frames, measure mean over frames 31..60
  !    at the app default settings (hysteresis=4, quant_step=3, #28).
  call renderer_init(r_diff, 160, 96, MODE_TRUE, THEME_AMBER, st, use_sync=.true., &
       hysteresis=4, quant_step=3)
  sum_bytes = 0_i64
  do step = 1, 60
    call swirl_demo_field(f_swirl, 160, 96, step, 42_i64)
    call renderer_build_frame(r_diff, f_swirl, st=st)
    call expect(status_is_ok(st) .and. (.not. r_diff%overflowed), 'no frame buffer overflow')
    if (step > 30) sum_bytes = sum_bytes + int(renderer_frame_bytes(r_diff), i64)
  end do
  mean_steady_bytes = int(sum_bytes / 30_i64)
  n_bytes = mean_steady_bytes
  call expect(mean_steady_bytes < 60000, &
       '160x96 steady-state (frames 31..60, K=4, s=3) mean under 60 KB')
  call renderer_destroy(r_diff)

  ! 8. Plain screen-reader mode: zero ESC bytes in both plain_field_sentence and
  !    renderer_build_frame(MODE_PLAIN) (#27).
  call swirl_demo_field(f_motion, 24, 16, 10, 42_i64)
  call plain_field_sentence(10, f_motion, 24, 16, sentence)
  call expect(index(sentence, achar(27)) == 0, 'plain sentence emits zero ESC bytes')
  call expect(index(sentence, HALF_BLOCK) == 0, 'plain sentence emits no half-block graphics')
  call expect(sentence(1:5) == 'Step ', 'plain sentence uses fixed template')

  call renderer_init(r_tiny, 24, 16, MODE_PLAIN, THEME_AMBER, st, use_sync=.true.)
  call renderer_build_frame(r_tiny, f_motion, 'HUD status', st)
  frame_s = renderer_frame_slice(r_tiny)
  call expect(status_is_ok(st) .and. index(frame_s, achar(27)) == 0, &
       'renderer MODE_PLAIN frame 1 emits zero ESC bytes')
  call swirl_demo_field(f_motion, 24, 16, 11, 42_i64)
  call renderer_build_frame(r_tiny, f_motion, 'HUD status', st)
  frame_s = renderer_frame_slice(r_tiny)
  call expect(status_is_ok(st) .and. index(frame_s, achar(27)) == 0, &
       'renderer MODE_PLAIN frame 2 emits zero ESC bytes')
  call renderer_destroy(r_tiny)

  ! 9. Renderer buffer overflow reports error instead of silently truncating (#27).
  call renderer_init(r_tiny, 8, 8, MODE_TRUE, THEME_AMBER, st, use_sync=.false.)
  deallocate(r_tiny%buf)
  allocate(character(len=16) :: r_tiny%buf)
  r_tiny%buf_cap = 16
  call renderer_build_frame(r_tiny, reshape([(0.5_sp, i = 1, 64)], [8, 8]), st=st)
  call expect(r_tiny%overflowed .and. (.not. status_is_ok(st)), &
       'tiny buffer triggers explicit overflow status')
  call expect(.not. r_tiny%has_prev, 'overflow does not corrupt diff state')
  call renderer_destroy(r_tiny)

  ! 10. Switching to/from diverging THEME_ANOMALY resets persistence cleanly (no flash)
  !     and invalid theme_id leaves renderer state intact.
  call renderer_init(r_tiny, 8, 8, MODE_TRUE, THEME_AMBER, st, use_sync=.false., decay_lambda=0.85_sp)
  call renderer_build_frame(r_tiny, reshape([(0.0_sp, i = 1, 64)], [8, 8]), st=st)
  call renderer_set_theme(r_tiny, THEME_ANOMALY, st)
  call expect(status_is_ok(st) .and. all(abs(r_tiny%persist - 0.5_sp) < 1.0e-6_sp), &
       'switching sequential -> diverging resets persist to neutral 0.5')
  call renderer_set_theme(r_tiny, THEME_AMBER, st)
  call expect(status_is_ok(st) .and. all(abs(r_tiny%persist) < 1.0e-6_sp), &
       'switching diverging -> sequential resets persist to black 0.0')
  call renderer_set_theme(r_tiny, 999, st)
  call expect((.not. status_is_ok(st)) .and. r_tiny%plut%theme_id == THEME_AMBER, &
       'invalid theme_id fails without corrupting renderer palette')
  call renderer_destroy(r_tiny)

  ! 11. Wave 29: diffed RGB renderer, 256/plain RGB paths, adaptive bandwidth, lazy optics & dither.
  do j = 1, 6
    do i = 1, 8
      rgb_a(:, i, j) = [i * 28, j * 36, (i + j) * 16]
      rgb_b(:, i, j) = rgb_a(:, i, j)
    end do
  end do
  rgb_b(:, 4, 3) = [240, 120, 40]
  call renderer_init(r_diff, 8, 6, MODE_TRUE, THEME_AMBER, st, use_sync=.true., hysteresis=0, quant_step=1)
  call renderer_init(r_full, 8, 6, MODE_TRUE, THEME_AMBER, st, use_sync=.true., hysteresis=0, quant_step=1)
  call canvas_init(c_diff, 8, 3); call canvas_init(c_full, 8, 3)
  call renderer_build_rgb_frame(r_diff, rgb_a, 'RGB HUD', st)
  call expect(status_is_ok(st), 'RGB diff frame 1 ok')
  call canvas_apply_frame(c_diff, renderer_frame_slice(r_diff))
  call renderer_build_rgb_frame(r_diff, rgb_b, '', st)
  call expect(status_is_ok(st) .and. r_diff%last_changed_cells == 1, 'RGB diff updates only 1 changed cell')
  call canvas_apply_frame(c_diff, renderer_frame_slice(r_diff))
  call renderer_build_rgb_frame(r_full, rgb_b, '', st)
  call canvas_apply_frame(c_full, renderer_frame_slice(r_full))
  call expect(all(c_diff%fg == c_full%fg) .and. all(c_diff%bg == c_full%bg), &
       'RGB diffed canvas matches full RGB repaint cell for cell')
  call canvas_destroy(c_diff); call canvas_destroy(c_full)
  call renderer_destroy(r_diff); call renderer_destroy(r_full)

  call renderer_init(r_tiny, 8, 6, MODE_256, THEME_AMBER, st, use_sync=.false.)
  call renderer_set_dither(r_tiny, .true.)
  call renderer_set_display(r_tiny, DISPLAY_CRT)
  call expect(allocated(r_tiny%opt_in), 'lazy optics buffers allocated on switch to CRT')
  call renderer_build_rgb_frame(r_tiny, rgb_a, '256 HUD', st)
  call expect(status_is_ok(st) .and. renderer_frame_bytes(r_tiny) > 0, 'MODE_256 RGB frame ok')
  do step = 1, 6
    call renderer_adapt_bandwidth(r_tiny, 60.0_sp, 33.3_sp, skip_next)
  end do
  call expect(r_tiny%bw_level == 3 .and. skip_next .and. r_tiny%quant_step >= 12, &
       'bandwidth governor throttles quant_step and skips frames on slow link')
  do step = 1, 12
    call renderer_adapt_bandwidth(r_tiny, 1.0_sp, 33.3_sp, skip_next)
  end do
  call expect(r_tiny%bw_level == 0 .and. (.not. skip_next), &
       'bandwidth governor recovers full fidelity on fast link')
  call renderer_destroy(r_tiny)

  call renderer_init(r_tiny, 8, 6, MODE_PLAIN, THEME_AMBER, st, use_sync=.true.)
  call renderer_build_rgb_frame(r_tiny, rgb_a, 'PLAIN RGB', st)
  frame_s = renderer_frame_slice(r_tiny)
  call expect(status_is_ok(st) .and. index(frame_s, achar(27)) == 0, &
       'MODE_PLAIN RGB emits zero ESC bytes')
  call renderer_destroy(r_tiny)

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_renderer: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a,i0,a)') 'check_renderer: all passed (160x96 steady mean=', n_bytes, ' B)'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_renderer
