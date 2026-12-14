!> Preallocated half-block frame-buffer renderer (Kernel K3, issue #5).
!>
!> Packs an (nx, ny) scalar field into (nx, ny/2) Unicode upper half-block
!> cells (U+2580, foreground = top pixel, background = bottom pixel), using a
!> single preallocated worst-case output buffer, precomputed 256-level SGR
!> lookup tables, run-length colour elision, frame diffing with cursor jumps,
!> flicker hysteresis, optional phosphor persistence, and DEC mode 2026
!> synchronized output. See docs/math/display.md section 3.
module swirltran_render
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG, STAT_IO_ERROR
  use swirltran_palette, only: palette_lut_t, palette_init, quantize_level, &
       apply_persistence, apply_persistence_diverging, &
       DISPLAY_OLED, NUM_DISPLAY_PROFILES, display_apply_optics, &
       bayer4_dither, rgb_to_256_xterm
  use swirltran_ansi, only: MODE_PLAIN, MODE_256, MODE_TRUE, HALF_BLOCK, &
       ansi_lut_t, ansi_lut_init, verify_half_block_bytes, sync_start, &
       sync_end, reset_seq, density_char, fg_seq, bg_seq
  implicit none
  private

  public :: MAX_RENDER_W, MAX_RENDER_H
  public :: renderer_t, canvas_t
  public :: renderer_init, renderer_destroy, renderer_set_theme, renderer_set_decay
  public :: renderer_set_display, renderer_set_dither, renderer_adapt_bandwidth
  public :: renderer_invalidate, renderer_clear_persist, renderer_attenuate_persist
  public :: renderer_build_frame, renderer_build_rgb_frame, renderer_write_frame
  public :: renderer_frame_bytes, renderer_frame_slice
  public :: canvas_init, canvas_destroy, canvas_apply_frame

  character(len=1), parameter :: ESC = achar(27)
  integer, parameter :: MAX_CELL_BYTES = 39  ! 36 SGR + 3 UTF-8 U+2580
  integer, parameter :: MAX_RENDER_W   = 4096
  integer, parameter :: MAX_RENDER_H   = 4096
  integer, parameter :: Q_NODATA       = -2
  character(len=*), parameter :: SGR_NODATA_TRUE = ESC // '[38;2;124;130;140;48;2;34;38;44m'
  character(len=*), parameter :: SGR_NODATA_256  = ESC // '[38;5;244;48;5;236m'

  character(len=3), parameter :: U8_STR(0:255) = [ &
    '0  ', '1  ', '2  ', '3  ', '4  ', '5  ', '6  ', '7  ', '8  ', '9  ', '10 ', '11 ', '12 ', '13 ', '14 ', '15 ', &
    '16 ', '17 ', '18 ', '19 ', '20 ', '21 ', '22 ', '23 ', '24 ', '25 ', '26 ', '27 ', '28 ', '29 ', '30 ', '31 ', &
    '32 ', '33 ', '34 ', '35 ', '36 ', '37 ', '38 ', '39 ', '40 ', '41 ', '42 ', '43 ', '44 ', '45 ', '46 ', '47 ', &
    '48 ', '49 ', '50 ', '51 ', '52 ', '53 ', '54 ', '55 ', '56 ', '57 ', '58 ', '59 ', '60 ', '61 ', '62 ', '63 ', &
    '64 ', '65 ', '66 ', '67 ', '68 ', '69 ', '70 ', '71 ', '72 ', '73 ', '74 ', '75 ', '76 ', '77 ', '78 ', '79 ', &
    '80 ', '81 ', '82 ', '83 ', '84 ', '85 ', '86 ', '87 ', '88 ', '89 ', '90 ', '91 ', '92 ', '93 ', '94 ', '95 ', &
    '96 ', '97 ', '98 ', '99 ', '100', '101', '102', '103', '104', '105', '106', '107', '108', '109', '110', '111', &
    '112', '113', '114', '115', '116', '117', '118', '119', '120', '121', '122', '123', '124', '125', '126', '127', &
    '128', '129', '130', '131', '132', '133', '134', '135', '136', '137', '138', '139', '140', '141', '142', '143', &
    '144', '145', '146', '147', '148', '149', '150', '151', '152', '153', '154', '155', '156', '157', '158', '159', &
    '160', '161', '162', '163', '164', '165', '166', '167', '168', '169', '170', '171', '172', '173', '174', '175', &
    '176', '177', '178', '179', '180', '181', '182', '183', '184', '185', '186', '187', '188', '189', '190', '191', &
    '192', '193', '194', '195', '196', '197', '198', '199', '200', '201', '202', '203', '204', '205', '206', '207', &
    '208', '209', '210', '211', '212', '213', '214', '215', '216', '217', '218', '219', '220', '221', '222', '223', &
    '224', '225', '226', '227', '228', '229', '230', '231', '232', '233', '234', '235', '236', '237', '238', '239', &
    '240', '241', '242', '243', '244', '245', '246', '247', '248', '249', '250', '251', '252', '253', '254', '255' ]
  integer, parameter :: U8_LEN(0:255) = [ &
      1,   1,   1,   1,   1,   1,   1,   1,   1,   1,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2,   2, &
      2,   2,   2,   2,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3, &
      3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3,   3 ]

  type :: renderer_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: nrows = 0
    integer :: mode = MODE_PLAIN
    logical :: use_sync = .true.
    integer :: hysteresis = 0
    integer :: quant_step = 1
    integer :: base_hysteresis = 0
    integer :: base_quant_step = 1
    integer :: bw_level = 0
    real(sp) :: ema_write_ms = 0.0_sp
    logical :: dither = .false.
    real(sp) :: decay_lambda = 0.0_sp
    integer :: display_profile = DISPLAY_OLED
    logical :: has_prev = .false.
    logical :: has_prev_rgb = .false.
    logical :: had_hud = .false.
    logical :: half_block_ok = .false.
    type(palette_lut_t) :: plut
    type(ansi_lut_t) :: alut
    integer, allocatable :: prev_q(:, :)
    integer, allocatable :: curr_q(:, :)
    integer, allocatable :: prev_rgb(:, :, :)
    integer, allocatable :: curr_rgb(:, :, :)
    real(sp), allocatable :: persist(:, :)
    real(sp), allocatable :: opt_in(:, :)
    real(sp), allocatable :: opt_field(:, :)
    real(sp), allocatable :: opt_tmp(:, :)
    character(len=:), allocatable :: buf
    integer :: buf_cap = 0
    integer :: buf_len = 0
    logical :: overflowed = .false.
    integer :: last_changed_cells = 0
    integer :: last_sgr_emitted = 0
  end type renderer_t

  !> Virtual reference canvas for proving diffed frames match full repaints.
  type :: canvas_t
    integer :: nx = 0
    integer :: nrows = 0
    integer, allocatable :: fg(:, :, :)  ! (3, nx, nrows)
    integer, allocatable :: bg(:, :, :)  ! (3, nx, nrows)
    character(len=1), allocatable :: ch(:, :)
  end type canvas_t

contains

  !> Allocate frame buffer and state arrays once for an (nx, ny) pixel field.
  subroutine renderer_init(r, nx, ny, mode, theme_id, st, use_sync, &
       hysteresis, decay_lambda, quant_step, display_profile, dither)
    type(renderer_t), intent(out) :: r
    integer, intent(in) :: nx, ny, mode, theme_id
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: use_sync, dither
    integer, intent(in), optional :: hysteresis, quant_step, display_profile
    real(sp), intent(in), optional :: decay_lambda
    integer(i64) :: cap64
    integer :: cap, per_cell

    st = status_ok()
    if (nx < 1 .or. ny < 2 .or. mod(ny, 2) /= 0 .or. &
        nx > MAX_RENDER_W .or. ny > MAX_RENDER_H) then
      st = status_fail(STAT_INVALID_ARG, &
           'renderer_init requires 1 <= nx <= 4096 and even 2 <= ny <= 4096')
      return
    end if

    call palette_init(r%plut, theme_id, st)
    if (.not. status_is_ok(st)) return

    r%nx = nx
    r%ny = ny
    r%nrows = ny / 2
    r%half_block_ok = verify_half_block_bytes()
    if (mode /= MODE_PLAIN .and. .not. r%half_block_ok) then
      r%mode = MODE_PLAIN
    else
      r%mode = mode
    end if

    r%use_sync = .true.
    if (present(use_sync)) r%use_sync = use_sync
    r%hysteresis = 0
    if (present(hysteresis)) r%hysteresis = max(0, hysteresis)
    r%quant_step = 1
    if (present(quant_step)) r%quant_step = max(1, min(32, quant_step))
    r%base_hysteresis = r%hysteresis
    r%base_quant_step = r%quant_step
    r%bw_level = 0
    r%ema_write_ms = 0.0_sp
    r%dither = (r%mode == MODE_256)
    if (present(dither)) r%dither = dither
    r%decay_lambda = 0.0_sp
    if (present(decay_lambda)) then
      if (ieee_is_finite(decay_lambda)) then
        r%decay_lambda = max(0.0_sp, min(0.99_sp, decay_lambda))
      end if
    end if
    r%display_profile = DISPLAY_OLED
    if (present(display_profile)) then
      if (display_profile >= 1 .and. display_profile <= NUM_DISPLAY_PROFILES) then
        r%display_profile = display_profile
      end if
    end if

    call ansi_lut_init(r%alut, r%plut, r%mode)

    allocate(r%prev_q(nx, ny), r%curr_q(nx, ny), r%persist(nx, ny))
    r%prev_q = -1
    r%curr_q = 0
    if (r%plut%is_diverging) then
      r%persist = 0.5_sp
    else
      r%persist = 0.0_sp
    end if
    ! Allocate optics scratch lazily only when non-OLED optics are active.
    if (r%display_profile /= DISPLAY_OLED) then
      allocate(r%opt_in(nx, ny), r%opt_field(nx, ny), r%opt_tmp(nx, ny))
      r%opt_in = 0.0_sp
      r%opt_field = 0.0_sp
      r%opt_tmp = 0.0_sp
    end if
    r%has_prev = .false.
    r%has_prev_rgb = .false.

    ! Size output buffer proportionally to active color mode (saves ~50x RAM in plain mode).
    if (r%mode == MODE_PLAIN) then
      cap64 = int(r%nrows, i64) * int(nx + 2, i64) + int(nx, i64) + 128_i64
    else
      per_cell = merge(28, MAX_CELL_BYTES + 12, r%mode == MODE_256)
      cap64 = 64_i64 + int(r%nrows, i64) * (16_i64 + int(nx, i64) * int(per_cell, i64)) &
           + int(nx, i64) + 256_i64
    end if
    cap = int(cap64)
    allocate(character(len=cap) :: r%buf)
    r%buf_cap = cap
    r%buf_len = 0
    r%overflowed = .false.
    r%last_changed_cells = 0
    r%last_sgr_emitted = 0
  end subroutine renderer_init

  !> Release preallocated renderer buffers.
  subroutine renderer_destroy(r)
    type(renderer_t), intent(inout) :: r
    if (allocated(r%prev_q)) deallocate(r%prev_q)
    if (allocated(r%curr_q)) deallocate(r%curr_q)
    if (allocated(r%prev_rgb)) deallocate(r%prev_rgb)
    if (allocated(r%curr_rgb)) deallocate(r%curr_rgb)
    if (allocated(r%persist)) deallocate(r%persist)
    if (allocated(r%opt_in)) deallocate(r%opt_in)
    if (allocated(r%opt_field)) deallocate(r%opt_field)
    if (allocated(r%opt_tmp)) deallocate(r%opt_tmp)
    if (allocated(r%buf)) deallocate(r%buf)
    r%nx = 0; r%ny = 0; r%nrows = 0
    r%buf_cap = 0; r%buf_len = 0
    r%has_prev = .false.
    r%has_prev_rgb = .false.
    r%had_hud = .false.
  end subroutine renderer_destroy

  !> Switch palette theme safely; resets persistence across sequential/diverging switch.
  pure subroutine renderer_set_theme(r, theme_id, st)
    type(renderer_t), intent(inout) :: r
    integer, intent(in) :: theme_id
    type(status_t), intent(out) :: st
    type(palette_lut_t) :: new_plut
    logical :: was_diverging

    call palette_init(new_plut, theme_id, st)
    if (.not. status_is_ok(st)) return
    was_diverging = r%plut%is_diverging
    r%plut = new_plut
    call ansi_lut_init(r%alut, r%plut, r%mode)
    if (was_diverging .neqv. r%plut%is_diverging) then
      call renderer_clear_persist(r)
    else
      call renderer_invalidate(r)
    end if
  end subroutine renderer_set_theme

  !> Update phosphor afterglow decay factor in [0, 0.99] dynamically (e.g. per CRT tube).
  pure subroutine renderer_set_decay(r, decay_lambda)
    type(renderer_t), intent(inout) :: r
    real(sp), intent(in) :: decay_lambda
    if (ieee_is_finite(decay_lambda)) then
      r%decay_lambda = max(0.0_sp, min(0.99_sp, decay_lambda))
    else
      r%decay_lambda = 0.0_sp
    end if
  end subroutine renderer_set_decay

  !> Switch display optics profile (DISPLAY_OLED/CRT/VECTOR/LCD) dynamically.
  pure subroutine renderer_set_display(r, display_profile)
    type(renderer_t), intent(inout) :: r
    integer, intent(in) :: display_profile
    if (display_profile >= 1 .and. display_profile <= NUM_DISPLAY_PROFILES) then
      r%display_profile = display_profile
    else
      r%display_profile = DISPLAY_OLED
    end if
    if (r%display_profile /= DISPLAY_OLED .and. r%nx > 0 .and. r%ny > 0) then
      if (.not. allocated(r%opt_in)) then
        allocate(r%opt_in(r%nx, r%ny), r%opt_field(r%nx, r%ny), r%opt_tmp(r%nx, r%ny))
        r%opt_in = 0.0_sp; r%opt_field = 0.0_sp; r%opt_tmp = 0.0_sp
      end if
    end if
    call renderer_invalidate(r)
  end subroutine renderer_set_display

  !> Enable or disable ordered Bayer dithering dynamically.
  pure subroutine renderer_set_dither(r, enabled)
    type(renderer_t), intent(inout) :: r
    logical, intent(in) :: enabled
    r%dither = enabled
    call renderer_invalidate(r)
  end subroutine renderer_set_dither

  !> Closed-loop adaptive bandwidth governor for slow SSH / serial links.
  !> Smoothly widens quant_step and hysteresis when terminal writes approach the
  !> frame budget, and recovers full fidelity once link latency drops.
  pure subroutine renderer_adapt_bandwidth(r, write_ms, target_ms, skip_next)
    type(renderer_t), intent(inout) :: r
    real(sp), intent(in) :: write_ms, target_ms
    logical, intent(out) :: skip_next
    real(sp) :: budget

    skip_next = .false.
    if (.not. ieee_is_finite(write_ms) .or. .not. ieee_is_finite(target_ms)) return
    budget = max(5.0_sp, target_ms)
    if (r%ema_write_ms <= 0.0_sp) then
      r%ema_write_ms = max(0.0_sp, write_ms)
    else
      r%ema_write_ms = 0.70_sp * r%ema_write_ms + 0.30_sp * max(0.0_sp, write_ms)
    end if

    if (r%ema_write_ms > 0.75_sp * budget) then
      r%bw_level = min(3, r%bw_level + 1)
    else if (r%ema_write_ms < 0.28_sp * budget .and. r%bw_level > 0) then
      r%bw_level = r%bw_level - 1
    end if

    select case (r%bw_level)
    case (0)
      r%quant_step = r%base_quant_step
      r%hysteresis = r%base_hysteresis
    case (1)
      r%quant_step = min(16, max(r%base_quant_step * 2, 6))
      r%hysteresis = max(r%base_hysteresis + 3, 6)
    case (2)
      r%quant_step = min(24, max(r%base_quant_step * 3, 10))
      r%hysteresis = max(r%base_hysteresis + 8, 12)
    case default
      r%quant_step = min(32, max(r%base_quant_step * 4, 16))
      r%hysteresis = max(r%base_hysteresis + 12, 16)
      skip_next = .true.
    end select
  end subroutine renderer_adapt_bandwidth

  !> Mark previous frame invalid so the next frame performs a full repaint.
  pure subroutine renderer_invalidate(r)
    type(renderer_t), intent(inout) :: r
    r%has_prev = .false.
    r%has_prev_rgb = .false.
    if (allocated(r%prev_q)) r%prev_q = -1
    if (allocated(r%prev_rgb)) r%prev_rgb = -1
  end subroutine renderer_invalidate

  !> Reset phosphor afterglow buffer and invalidate diff state between exhibit acts.
  pure subroutine renderer_clear_persist(r)
    type(renderer_t), intent(inout) :: r
    if (allocated(r%persist)) then
      if (r%plut%is_diverging) then
        r%persist = 0.5_sp
      else
        r%persist = 0.0_sp
      end if
    end if
    call renderer_invalidate(r)
  end subroutine renderer_clear_persist

  !> Gently cool phosphor persistence toward dark/neutral during smoothstep tail breaths.
  pure subroutine renderer_attenuate_persist(r, factor)
    type(renderer_t), intent(inout) :: r
    real(sp), intent(in) :: factor
    real(sp) :: f_c
    if (.not. allocated(r%persist)) return
    f_c = 0.0_sp
    if (ieee_is_finite(factor)) f_c = max(0.0_sp, min(1.0_sp, factor))
    if (r%plut%is_diverging) then
      r%persist = 0.5_sp + f_c * (r%persist - 0.5_sp)
    else
      r%persist = f_c * r%persist
    end if
  end subroutine renderer_attenuate_persist

  !> Assemble the next frame into the preallocated buffer (zero heap allocations).
  !> In MODE_PLAIN emits pure ASCII rows separated by newlines with zero ESC bytes (#27).
  !> Sets r%overflowed (and optional st) if output exceeds r%buf capacity without
  !> advancing diff state.
  pure subroutine renderer_build_frame(r, field, hud_line, st, mask_nodata)
    type(renderer_t), intent(inout) :: r
    real(sp), intent(in) :: field(r%nx, r%ny)
    character(len=*), intent(in), optional :: hud_line
    type(status_t), intent(out), optional :: st
    logical, intent(in), optional :: mask_nodata(r%nx, r%ny)
    integer :: i, j, row, col, jt, jb, raw_q, fg, bg
    integer :: cur_row, cur_col, cur_fg, cur_bg, pos, hlen
    integer :: changed, sgr_cnt
    integer, allocatable :: swap_q(:, :)
    logical :: cell_changed, emitted_color, use_hud, ovf, has_mask, is_nd
    real(sp) :: val

    if (present(st)) st = status_ok()
    r%overflowed = .false.
    ovf = .false.
    has_mask = present(mask_nodata)

    ! Step 1: optional persistence + display optics + quantize + flicker hysteresis.
    if (r%display_profile == DISPLAY_OLED) then
      do j = 1, r%ny
        do i = 1, r%nx
          is_nd = .false.
          if (has_mask) is_nd = mask_nodata(i, j)
          if (is_nd) then
            r%curr_q(i, j) = Q_NODATA
            r%persist(i, j) = merge(0.5_sp, 0.0_sp, r%plut%is_diverging)
            cycle
          end if
          if (r%decay_lambda > 0.0_sp) then
            if (r%plut%is_diverging) then
              val = apply_persistence_diverging(r%persist(i, j), field(i, j), r%decay_lambda)
            else
              val = apply_persistence(r%persist(i, j), field(i, j), r%decay_lambda)
            end if
            r%persist(i, j) = val
          else
            val = field(i, j)
          end if
          if (r%dither) then
            val = val + bayer4_dither(i, j) * real(max(1, r%quant_step), sp) / 255.0_sp
          end if
          raw_q = quantize_level(val)
          if (r%quant_step > 1) then
            raw_q = min(255, ((raw_q + r%quant_step / 2) / r%quant_step) * r%quant_step)
          end if
          if (r%has_prev .and. r%hysteresis > 0 .and. r%prev_q(i, j) >= 0) then
            if (abs(raw_q - r%prev_q(i, j)) <= r%hysteresis) then
              r%curr_q(i, j) = r%prev_q(i, j)
            else
              r%curr_q(i, j) = raw_q
            end if
          else
            r%curr_q(i, j) = raw_q
          end if
        end do
      end do
    else
      do j = 1, r%ny
        do i = 1, r%nx
          is_nd = .false.
          if (has_mask) is_nd = mask_nodata(i, j)
          if (is_nd) then
            r%persist(i, j) = merge(0.5_sp, 0.0_sp, r%plut%is_diverging)
            r%opt_in(i, j) = r%persist(i, j)
          else if (r%decay_lambda > 0.0_sp) then
            if (r%plut%is_diverging) then
              val = apply_persistence_diverging(r%persist(i, j), field(i, j), r%decay_lambda)
            else
              val = apply_persistence(r%persist(i, j), field(i, j), r%decay_lambda)
            end if
            r%persist(i, j) = val
            r%opt_in(i, j) = val
          else
            r%opt_in(i, j) = field(i, j)
          end if
        end do
      end do
      call display_apply_optics(r%display_profile, r%plut%is_diverging, &
           r%nx, r%ny, r%opt_in, r%opt_field, r%opt_tmp)
      do j = 1, r%ny
        do i = 1, r%nx
          is_nd = .false.
          if (has_mask) is_nd = mask_nodata(i, j)
          if (is_nd) then
            r%curr_q(i, j) = Q_NODATA
            cycle
          end if
          val = r%opt_field(i, j)
          if (r%dither) then
            val = val + bayer4_dither(i, j) * real(max(1, r%quant_step), sp) / 255.0_sp
          end if
          raw_q = quantize_level(val)
          if (r%quant_step > 1) then
            raw_q = min(255, ((raw_q + r%quant_step / 2) / r%quant_step) * r%quant_step)
          end if
          if (r%has_prev .and. r%hysteresis > 0 .and. r%prev_q(i, j) >= 0) then
            if (abs(raw_q - r%prev_q(i, j)) <= r%hysteresis) then
              r%curr_q(i, j) = r%prev_q(i, j)
            else
              r%curr_q(i, j) = raw_q
            end if
          else
            r%curr_q(i, j) = raw_q
          end if
        end do
      end do
    end if

    pos = 0
    changed = 0
    sgr_cnt = 0
    emitted_color = .false.
    cur_row = -1
    cur_col = -1
    cur_fg = -1
    cur_bg = -1

    ! MODE_PLAIN: emit zero ANSI escapes (plain ASCII rows + newline, #27).
    if (r%mode == MODE_PLAIN) then
      do row = 1, r%nrows
        jt = 2 * row - 1
        jb = 2 * row
        do col = 1, r%nx
          fg = r%curr_q(col, jt)
          bg = r%curr_q(col, jb)
          if ((.not. r%has_prev) .or. (fg /= r%prev_q(col, jt)) .or. &
              (bg /= r%prev_q(col, jb))) changed = changed + 1
          if (fg == Q_NODATA .or. bg == Q_NODATA) then
            call append_char(r%buf, pos, '/', ovf)
          else
            call append_char(r%buf, pos, r%alut%plain_ch((fg + bg) / 2), ovf)
          end if
        end do
        call append_char(r%buf, pos, achar(10), ovf)
      end do
      if (present(hud_line)) then
        hlen = len_trim(hud_line)
        if (hlen > 0) then
          call append_sanitized_ascii(r%buf, pos, hud_line(1:min(hlen, r%nx)), ovf)
          call append_char(r%buf, pos, achar(10), ovf)
        end if
      end if
      r%buf_len = pos
      r%overflowed = ovf
      r%last_changed_cells = changed
      r%last_sgr_emitted = 0
      if (ovf) then
        if (present(st)) st = status_fail(STAT_IO_ERROR, 'renderer frame buffer overflow')
      else
        call move_alloc(r%prev_q, swap_q)
        call move_alloc(r%curr_q, r%prev_q)
        call move_alloc(swap_q, r%curr_q)
        r%has_prev = .true.
      end if
      return
    end if

    if (r%use_sync) then
      call append_str(r%buf, pos, sync_start(), ovf)
    end if

    ! Step 2: diff against previous frame with cost-aware cursor jumps.
    do row = 1, r%nrows
      jt = 2 * row - 1
      jb = 2 * row
      do col = 1, r%nx
        fg = r%curr_q(col, jt)
        bg = r%curr_q(col, jb)
        cell_changed = (.not. r%has_prev) .or. &
             (fg /= r%prev_q(col, jt)) .or. (bg /= r%prev_q(col, jb))
        ! Cost-aware skip: if cursor is already here and a 1-cell unchanged gap
        ! matches the active SGR and is followed by a changed cell, emitting the
        ! 3-byte half block is cheaper than a 7..9-byte cursor jump.
        if (.not. cell_changed) then
          if (cur_row == row .and. cur_col == col .and. col < r%nx .and. &
              fg >= 0 .and. bg >= 0) then
            if (r%curr_q(col + 1, jt) /= r%prev_q(col + 1, jt) .or. &
                r%curr_q(col + 1, jb) /= r%prev_q(col + 1, jb)) then
              if (fg == bg .and. bg == cur_bg) then
                call append_char(r%buf, pos, ' ', ovf)
                cur_col = cur_col + 1
              else if (fg == cur_fg .and. bg == cur_bg) then
                call append_str(r%buf, pos, HALF_BLOCK, ovf)
                cur_col = cur_col + 1
              end if
            end if
          end if
          cycle
        end if

        changed = changed + 1
        if (cur_row /= row .or. cur_col /= col) then
          call append_cursor_move(r%buf, pos, row, col, ovf)
          cur_row = row
          cur_col = col
        end if

        if (fg == Q_NODATA .or. bg == Q_NODATA) then
          ! Distinct neutral slate-grey hatch for no-coverage cells (never confused with clear air).
          if (cur_fg /= Q_NODATA .or. cur_bg /= Q_NODATA) then
            if (r%mode == MODE_TRUE) then
              call append_str(r%buf, pos, SGR_NODATA_TRUE, ovf)
            else
              call append_str(r%buf, pos, SGR_NODATA_256, ovf)
            end if
            cur_fg = Q_NODATA
            cur_bg = Q_NODATA
            sgr_cnt = sgr_cnt + 1
            emitted_color = .true.
          end if
          call append_char(r%buf, pos, '/', ovf)
        else if (fg == bg) then
          ! Solid cell: emit 1-byte space with background only (saves fg SGR + 2 UTF-8 bytes).
          if (bg /= cur_bg) then
            call append_str(r%buf, pos, r%alut%bg_full(bg)(1:r%alut%bg_flen(bg)), ovf)
            cur_bg = bg
            sgr_cnt = sgr_cnt + 1
            emitted_color = .true.
          end if
          call append_char(r%buf, pos, ' ', ovf)
        else
          if (fg /= cur_fg .and. bg /= cur_bg) then
            call append_str(r%buf, pos, ESC // '[', ovf)
            call append_str(r%buf, pos, r%alut%fg_params(fg)(1:r%alut%fg_plen(fg)), ovf)
            call append_char(r%buf, pos, ';', ovf)
            call append_str(r%buf, pos, r%alut%bg_params(bg)(1:r%alut%bg_plen(bg)), ovf)
            call append_char(r%buf, pos, 'm', ovf)
            cur_fg = fg
            cur_bg = bg
            sgr_cnt = sgr_cnt + 1
            emitted_color = .true.
          else if (fg /= cur_fg) then
            call append_str(r%buf, pos, r%alut%fg_full(fg)(1:r%alut%fg_flen(fg)), ovf)
            cur_fg = fg
            sgr_cnt = sgr_cnt + 1
            emitted_color = .true.
          else if (bg /= cur_bg) then
            call append_str(r%buf, pos, r%alut%bg_full(bg)(1:r%alut%bg_flen(bg)), ovf)
            cur_bg = bg
            sgr_cnt = sgr_cnt + 1
            emitted_color = .true.
          end if
          call append_str(r%buf, pos, HALF_BLOCK, ovf)
        end if

        cur_col = cur_col + 1
      end do
    end do

    ! Step 3: phosphor-etched bottom instrument strip (and clean clear-on-hide).
    use_hud = .false.
    hlen = 0
    if (present(hud_line)) then
      hlen = len_trim(hud_line)
      use_hud = (hlen > 0)
    end if
    if (use_hud) then
      call append_cursor_move(r%buf, pos, r%nrows + 1, 1, ovf)
      fg = merge(210, 148, r%plut%is_diverging)
      bg = merge(127, 0, r%plut%is_diverging)
      call append_str(r%buf, pos, ESC // '[', ovf)
      call append_str(r%buf, pos, r%alut%fg_params(fg)(1:r%alut%fg_plen(fg)), ovf)
      call append_char(r%buf, pos, ';', ovf)
      call append_str(r%buf, pos, r%alut%bg_params(bg)(1:r%alut%bg_plen(bg)), ovf)
      call append_char(r%buf, pos, 'm', ovf)
      emitted_color = .true.
      call append_sanitized_ascii(r%buf, pos, hud_line(1:min(hlen, r%nx)), ovf)
      call append_str(r%buf, pos, ESC // '[K', ovf)
      r%had_hud = .true.
    else if (r%had_hud) then
      if (emitted_color) then
        call append_str(r%buf, pos, reset_seq(r%mode), ovf)
        emitted_color = .false.
      end if
      call append_cursor_move(r%buf, pos, r%nrows + 1, 1, ovf)
      call append_str(r%buf, pos, ESC // '[K', ovf)
      r%had_hud = .false.
    end if

    if (emitted_color) then
      call append_str(r%buf, pos, reset_seq(r%mode), ovf)
    end if

    if (r%use_sync) then
      call append_str(r%buf, pos, sync_end(), ovf)
    end if

    r%buf_len = pos
    r%overflowed = ovf
    r%last_changed_cells = changed
    r%last_sgr_emitted = sgr_cnt
    if (ovf) then
      if (present(st)) st = status_fail(STAT_IO_ERROR, 'renderer frame buffer overflow')
    else
      call move_alloc(r%prev_q, swap_q)
      call move_alloc(r%curr_q, r%prev_q)
      call move_alloc(swap_q, r%curr_q)
      r%has_prev = .true.
    end if
  end subroutine renderer_build_frame

  !> Assemble a diffed, zero-allocation half-block frame from an arbitrary 24-bit
  !> RGB image rgb(3, nx, ny) (e.g. 3D Earth, Quad Wall, multi-layer LIC/contours).
  pure subroutine renderer_build_rgb_frame(r, rgb, hud_line, st)
    type(renderer_t), intent(inout) :: r
    integer, intent(in) :: rgb(3, r%nx, r%ny)
    character(len=*), intent(in), optional :: hud_line
    type(status_t), intent(out), optional :: st
    integer :: i, j, c, row, col, jt, jb, qstep, hyst, d_off, v
    integer :: fg(3), bg(3), cur_fg(3), cur_bg(3), cur_row, cur_col, pos, hlen
    integer :: changed, sgr_cnt, fg256, bg256, cur_fg256, cur_bg256
    integer, allocatable :: swap_rgb(:, :, :)
    logical :: cell_changed, emitted_color, use_hud, ovf, same_fg, same_bg, is_solid
    real(sp) :: lum

    if (present(st)) st = status_ok()
    r%overflowed = .false.
    ovf = .false.

    if (.not. allocated(r%prev_rgb)) then
      allocate(r%prev_rgb(3, r%nx, r%ny), r%curr_rgb(3, r%nx, r%ny))
      r%prev_rgb = -1
      r%curr_rgb = 0
      r%has_prev_rgb = .false.
    end if

    qstep = max(1, r%quant_step)
    hyst = max(0, r%hysteresis)
    do j = 1, r%ny
      do i = 1, r%nx
        d_off = 0
        if (r%dither) d_off = nint(bayer4_dither(i, j) * real(max(2, qstep * 2), sp))
        do c = 1, 3
          v = max(0, min(255, rgb(c, i, j) + d_off))
          if (qstep > 1) v = min(255, ((v + qstep / 2) / qstep) * qstep)
          if (r%has_prev_rgb .and. hyst > 0 .and. r%prev_rgb(c, i, j) >= 0) then
            if (abs(v - r%prev_rgb(c, i, j)) <= hyst) then
              r%curr_rgb(c, i, j) = r%prev_rgb(c, i, j)
            else
              r%curr_rgb(c, i, j) = v
            end if
          else
            r%curr_rgb(c, i, j) = v
          end if
        end do
      end do
    end do

    pos = 0
    changed = 0
    sgr_cnt = 0
    emitted_color = .false.
    cur_row = -1; cur_col = -1
    cur_fg = -1; cur_bg = -1
    cur_fg256 = -1; cur_bg256 = -1

    if (r%mode == MODE_PLAIN) then
      do row = 1, r%nrows
        jt = 2 * row - 1; jb = 2 * row
        do col = 1, r%nx
          if ((.not. r%has_prev_rgb) .or. &
              any(r%curr_rgb(:, col, jt) /= r%prev_rgb(:, col, jt)) .or. &
              any(r%curr_rgb(:, col, jb) /= r%prev_rgb(:, col, jb))) changed = changed + 1
          lum = (0.2126_sp * real(r%curr_rgb(1, col, jt) + r%curr_rgb(1, col, jb), sp) + &
                 0.7152_sp * real(r%curr_rgb(2, col, jt) + r%curr_rgb(2, col, jb), sp) + &
                 0.0722_sp * real(r%curr_rgb(3, col, jt) + r%curr_rgb(3, col, jb), sp)) / 510.0_sp
          call append_char(r%buf, pos, density_char(lum), ovf)
        end do
        call append_char(r%buf, pos, achar(10), ovf)
      end do
      if (present(hud_line)) then
        hlen = len_trim(hud_line)
        if (hlen > 0) then
          call append_sanitized_ascii(r%buf, pos, hud_line(1:min(hlen, r%nx)), ovf)
          call append_char(r%buf, pos, achar(10), ovf)
        end if
      end if
      r%buf_len = pos; r%overflowed = ovf
      r%last_changed_cells = changed; r%last_sgr_emitted = 0
      if (ovf) then
        if (present(st)) st = status_fail(STAT_IO_ERROR, 'renderer RGB frame buffer overflow')
      else
        call move_alloc(r%prev_rgb, swap_rgb)
        call move_alloc(r%curr_rgb, r%prev_rgb)
        call move_alloc(swap_rgb, r%curr_rgb)
        r%has_prev_rgb = .true.
      end if
      return
    end if

    if (r%use_sync) call append_str(r%buf, pos, sync_start(), ovf)

    do row = 1, r%nrows
      jt = 2 * row - 1; jb = 2 * row
      do col = 1, r%nx
        fg = r%curr_rgb(:, col, jt)
        bg = r%curr_rgb(:, col, jb)
        cell_changed = (.not. r%has_prev_rgb) .or. &
             any(fg /= r%prev_rgb(:, col, jt)) .or. any(bg /= r%prev_rgb(:, col, jb))
        ! Cost-aware 1-cell gap elision: bridge single unchanged cells matching active SGR.
        if (.not. cell_changed) then
          if (cur_row == row .and. cur_col == col .and. col < r%nx) then
            if (any(r%curr_rgb(:, col + 1, jt) /= r%prev_rgb(:, col + 1, jt)) .or. &
                any(r%curr_rgb(:, col + 1, jb) /= r%prev_rgb(:, col + 1, jb))) then
              if (r%mode == MODE_256) then
                fg256 = rgb_to_256_xterm(fg); bg256 = rgb_to_256_xterm(bg)
                if (fg256 == bg256 .and. bg256 == cur_bg256) then
                  call append_char(r%buf, pos, ' ', ovf)
                  cur_col = cur_col + 1
                else if (fg256 == cur_fg256 .and. bg256 == cur_bg256) then
                  call append_str(r%buf, pos, HALF_BLOCK, ovf)
                  cur_col = cur_col + 1
                end if
              else
                if (all(fg == bg) .and. all(bg == cur_bg)) then
                  call append_char(r%buf, pos, ' ', ovf)
                  cur_col = cur_col + 1
                else if (all(fg == cur_fg) .and. all(bg == cur_bg)) then
                  call append_str(r%buf, pos, HALF_BLOCK, ovf)
                  cur_col = cur_col + 1
                end if
              end if
            end if
          end if
          cycle
        end if

        changed = changed + 1
        if (cur_row /= row .or. cur_col /= col) then
          call append_cursor_move(r%buf, pos, row, col, ovf)
          cur_row = row; cur_col = col
        end if

        if (r%mode == MODE_256) then
          fg256 = rgb_to_256_xterm(fg)
          bg256 = rgb_to_256_xterm(bg)
          is_solid = (fg256 == bg256)
          if (is_solid) then
            if (bg256 /= cur_bg256) then
              call append_str(r%buf, pos, ESC // '[48;5;', ovf)
              call append_uint(r%buf, pos, bg256, ovf)
              call append_char(r%buf, pos, 'm', ovf)
              cur_bg256 = bg256; sgr_cnt = sgr_cnt + 1; emitted_color = .true.
            end if
            call append_char(r%buf, pos, ' ', ovf)
          else
            if (fg256 /= cur_fg256 .and. bg256 /= cur_bg256) then
              call append_str(r%buf, pos, ESC // '[38;5;', ovf)
              call append_uint(r%buf, pos, fg256, ovf)
              call append_str(r%buf, pos, ';48;5;', ovf)
              call append_uint(r%buf, pos, bg256, ovf)
              call append_char(r%buf, pos, 'm', ovf)
              cur_fg256 = fg256; cur_bg256 = bg256; sgr_cnt = sgr_cnt + 1; emitted_color = .true.
            else if (fg256 /= cur_fg256) then
              call append_str(r%buf, pos, ESC // '[38;5;', ovf)
              call append_uint(r%buf, pos, fg256, ovf)
              call append_char(r%buf, pos, 'm', ovf)
              cur_fg256 = fg256; sgr_cnt = sgr_cnt + 1; emitted_color = .true.
            else if (bg256 /= cur_bg256) then
              call append_str(r%buf, pos, ESC // '[48;5;', ovf)
              call append_uint(r%buf, pos, bg256, ovf)
              call append_char(r%buf, pos, 'm', ovf)
              cur_bg256 = bg256; sgr_cnt = sgr_cnt + 1; emitted_color = .true.
            end if
            call append_str(r%buf, pos, HALF_BLOCK, ovf)
          end if
        else
          is_solid = (fg(1) == bg(1) .and. fg(2) == bg(2) .and. fg(3) == bg(3))
          same_fg = (fg(1) == cur_fg(1) .and. fg(2) == cur_fg(2) .and. fg(3) == cur_fg(3))
          same_bg = (bg(1) == cur_bg(1) .and. bg(2) == cur_bg(2) .and. bg(3) == cur_bg(3))
          if (is_solid) then
            if (.not. same_bg) then
              call append_rgb_sgr(r%buf, pos, 48, bg, ovf)
              cur_bg = bg; sgr_cnt = sgr_cnt + 1; emitted_color = .true.
            end if
            call append_char(r%buf, pos, ' ', ovf)
          else
            if ((.not. same_fg) .and. (.not. same_bg)) then
              call append_rgb_fg_bg_sgr(r%buf, pos, fg, bg, ovf)
              cur_fg = fg; cur_bg = bg; sgr_cnt = sgr_cnt + 1; emitted_color = .true.
            else if (.not. same_fg) then
              call append_rgb_sgr(r%buf, pos, 38, fg, ovf)
              cur_fg = fg; sgr_cnt = sgr_cnt + 1; emitted_color = .true.
            else if (.not. same_bg) then
              call append_rgb_sgr(r%buf, pos, 48, bg, ovf)
              cur_bg = bg; sgr_cnt = sgr_cnt + 1; emitted_color = .true.
            end if
            call append_str(r%buf, pos, HALF_BLOCK, ovf)
          end if
        end if
        cur_col = cur_col + 1
      end do
    end do

    use_hud = .false.; hlen = 0
    if (present(hud_line)) then
      hlen = len_trim(hud_line); use_hud = (hlen > 0)
    end if
    if (use_hud) then
      call append_cursor_move(r%buf, pos, r%nrows + 1, 1, ovf)
      call append_str(r%buf, pos, fg_seq(r%mode, [210, 224, 238]) // bg_seq(r%mode, [10, 12, 18]), ovf)
      emitted_color = .true.
      call append_sanitized_ascii(r%buf, pos, hud_line(1:min(hlen, r%nx)), ovf)
      call append_str(r%buf, pos, ESC // '[K', ovf)
      r%had_hud = .true.
    else if (r%had_hud) then
      if (emitted_color) then
        call append_str(r%buf, pos, reset_seq(r%mode), ovf)
        emitted_color = .false.
      end if
      call append_cursor_move(r%buf, pos, r%nrows + 1, 1, ovf)
      call append_str(r%buf, pos, ESC // '[K', ovf)
      r%had_hud = .false.
    end if

    if (emitted_color) call append_str(r%buf, pos, reset_seq(r%mode), ovf)
    if (r%use_sync) call append_str(r%buf, pos, sync_end(), ovf)

    r%buf_len = pos; r%overflowed = ovf
    r%last_changed_cells = changed; r%last_sgr_emitted = sgr_cnt
    if (ovf) then
      if (present(st)) st = status_fail(STAT_IO_ERROR, 'renderer RGB frame buffer overflow')
    else
      call move_alloc(r%prev_rgb, swap_rgb)
      call move_alloc(r%curr_rgb, r%prev_rgb)
      call move_alloc(swap_rgb, r%curr_rgb)
      r%has_prev_rgb = .true.
    end if
  end subroutine renderer_build_rgb_frame

  pure subroutine append_rgb_sgr(buf, pos, code, rgb, ovf)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    integer, intent(in) :: code, rgb(3)
    logical, intent(inout) :: ovf
    call append_str(buf, pos, ESC // '[', ovf)
    call append_uint(buf, pos, code, ovf)
    call append_str(buf, pos, ';2;', ovf)
    call append_uint(buf, pos, rgb(1), ovf)
    call append_char(buf, pos, ';', ovf)
    call append_uint(buf, pos, rgb(2), ovf)
    call append_char(buf, pos, ';', ovf)
    call append_uint(buf, pos, rgb(3), ovf)
    call append_char(buf, pos, 'm', ovf)
  end subroutine append_rgb_sgr

  pure subroutine append_rgb_fg_bg_sgr(buf, pos, fg, bg, ovf)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    integer, intent(in) :: fg(3), bg(3)
    logical, intent(inout) :: ovf
    call append_str(buf, pos, ESC // '[38;2;', ovf)
    call append_uint(buf, pos, fg(1), ovf)
    call append_char(buf, pos, ';', ovf)
    call append_uint(buf, pos, fg(2), ovf)
    call append_char(buf, pos, ';', ovf)
    call append_uint(buf, pos, fg(3), ovf)
    call append_str(buf, pos, ';48;2;', ovf)
    call append_uint(buf, pos, bg(1), ovf)
    call append_char(buf, pos, ';', ovf)
    call append_uint(buf, pos, bg(2), ovf)
    call append_char(buf, pos, ';', ovf)
    call append_uint(buf, pos, bg(3), ovf)
    call append_char(buf, pos, 'm', ovf)
  end subroutine append_rgb_fg_bg_sgr

  !> Write the assembled frame to unit in one un-split write + flush.
  subroutine renderer_write_frame(r, unit_no, st)
    type(renderer_t), intent(in) :: r
    integer, intent(in) :: unit_no
    type(status_t), intent(out) :: st
    integer :: ios

    st = status_ok()
    if (r%buf_len <= 0) return
    write(unit_no, '(a)', advance='no', iostat=ios) r%buf(1:r%buf_len)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'Failed writing frame buffer to output unit')
      return
    end if
    flush(unit_no, iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'Failed flushing output unit after frame write')
    end if
  end subroutine renderer_write_frame

  pure function renderer_frame_bytes(r) result(nbytes)
    type(renderer_t), intent(in) :: r
    integer :: nbytes
    nbytes = r%buf_len
  end function renderer_frame_bytes

  pure function renderer_frame_slice(r) result(s)
    type(renderer_t), intent(in) :: r
    character(len=:), allocatable :: s
    if (r%buf_len > 0) then
      s = r%buf(1:r%buf_len)
    else
      s = ''
    end if
  end function renderer_frame_slice

  !> Initialize virtual RGB reference canvas for diff verification tests.
  subroutine canvas_init(c, nx, nrows)
    type(canvas_t), intent(out) :: c
    integer, intent(in) :: nx, nrows
    c%nx = nx
    c%nrows = nrows
    allocate(c%fg(3, nx, nrows), c%bg(3, nx, nrows), c%ch(nx, nrows))
    c%fg = -1
    c%bg = -1
    c%ch = ' '
  end subroutine canvas_init

  subroutine canvas_destroy(c)
    type(canvas_t), intent(inout) :: c
    if (allocated(c%fg)) deallocate(c%fg)
    if (allocated(c%bg)) deallocate(c%bg)
    if (allocated(c%ch)) deallocate(c%ch)
    c%nx = 0; c%nrows = 0
  end subroutine canvas_destroy

  !> Apply an emitted truecolor/plain ANSI byte stream onto a virtual canvas.
  pure subroutine canvas_apply_frame(c, bytes)
    type(canvas_t), intent(inout) :: c
    character(len=*), intent(in) :: bytes
    integer :: p, n, q, row, col, cur_fg(3), cur_bg(3)
    integer :: params(16), nparams, idx
    character(len=1) :: final_ch

    n = len(bytes)
    p = 1
    row = 1
    col = 1
    cur_fg = [0, 0, 0]
    cur_bg = [0, 0, 0]

    do while (p <= n)
      if (bytes(p:p) == ESC .and. p + 1 <= n) then
        if (bytes(p + 1:p + 1) == '[') then
          q = p + 2
          do while (q <= n)
            if (iachar(bytes(q:q)) >= 64 .and. iachar(bytes(q:q)) <= 126) exit
            q = q + 1
          end do
          if (q > n) exit
          final_ch = bytes(q:q)
          if (final_ch == 'H') then
            call parse_csi_ints(bytes(p + 2:q - 1), params, nparams)
            if (nparams == 0) then
              row = 1; col = 1
            else if (nparams >= 2) then
              row = params(1); col = params(2)
            end if
          else if (final_ch == 'm') then
            call parse_csi_ints(bytes(p + 2:q - 1), params, nparams)
            idx = 1
            do while (idx <= nparams)
              if (params(idx) == 0) then
                cur_fg = [0, 0, 0]; cur_bg = [0, 0, 0]
                idx = idx + 1
              else if (params(idx) == 38 .and. idx + 4 <= nparams) then
                if (params(idx + 1) == 2) then
                  cur_fg = [params(idx + 2), params(idx + 3), params(idx + 4)]
                  idx = idx + 5
                else
                  idx = idx + 1
                end if
              else if (params(idx) == 48 .and. idx + 4 <= nparams) then
                if (params(idx + 1) == 2) then
                  cur_bg = [params(idx + 2), params(idx + 3), params(idx + 4)]
                  idx = idx + 5
                else
                  idx = idx + 1
                end if
              else
                idx = idx + 1
              end if
            end do
          end if
          p = q + 1
          cycle
        end if
      end if

      ! Check for 3-byte UTF-8 half block U+2580.
      if (p + 2 <= n) then
        if (bytes(p:p + 2) == HALF_BLOCK) then
          if (row >= 1 .and. row <= c%nrows .and. col >= 1 .and. col <= c%nx) then
            c%fg(:, col, row) = cur_fg
            c%bg(:, col, row) = cur_bg
            c%ch(col, row) = '#'
          end if
          col = col + 1
          p = p + 3
          cycle
        end if
      end if

      ! Plain single-byte printable character (space fills both halves with cur_bg;
      ! '/' no-coverage hatch records distinct cur_fg and cur_bg).
      if (row >= 1 .and. row <= c%nrows .and. col >= 1 .and. col <= c%nx) then
        if (bytes(p:p) == ' ') then
          c%fg(:, col, row) = cur_bg
          c%bg(:, col, row) = cur_bg
        else
          c%fg(:, col, row) = cur_fg
          c%bg(:, col, row) = cur_bg
        end if
        c%ch(col, row) = bytes(p:p)
      end if
      col = col + 1
      p = p + 1
    end do
  end subroutine canvas_apply_frame

  pure subroutine parse_csi_ints(s, vals, count)
    character(len=*), intent(in) :: s
    integer, intent(out) :: vals(16), count
    integer :: i, acc, ic
    logical :: in_num

    vals = 0
    count = 0
    acc = 0
    in_num = .false.
    do i = 1, len(s)
      ic = iachar(s(i:i))
      if (ic >= iachar('0') .and. ic <= iachar('9')) then
        if (acc < 10000000) acc = acc * 10 + (ic - iachar('0'))
        in_num = .true.
      else if (s(i:i) == ';') then
        if (count < 16) then
          count = count + 1
          vals(count) = acc
        end if
        acc = 0
        in_num = .false.
      end if
    end do
    if (in_num .and. count < 16) then
      count = count + 1
      vals(count) = acc
    end if
  end subroutine parse_csi_ints

  pure subroutine append_str(buf, pos, str, ovf)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    character(len=*), intent(in) :: str
    logical, intent(inout) :: ovf
    integer :: n

    n = len(str)
    if (n <= 0) return
    if (pos + n > len(buf)) then
      ovf = .true.
      return
    end if
    buf(pos + 1:pos + n) = str
    pos = pos + n
  end subroutine append_str

  pure subroutine append_char(buf, pos, ch, ovf)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    character(len=1), intent(in) :: ch
    logical, intent(inout) :: ovf

    if (pos + 1 > len(buf)) then
      ovf = .true.
      return
    end if
    pos = pos + 1
    buf(pos:pos) = ch
  end subroutine append_char

  pure subroutine append_uint(buf, pos, val, ovf)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    integer, intent(in) :: val
    logical, intent(inout) :: ovf
    character(len=12) :: digits
    integer :: v, n, k

    v = max(0, val)
    if (v <= 255) then
      n = U8_LEN(v)
      if (pos + n > len(buf)) then
        ovf = .true.
        return
      end if
      buf(pos + 1:pos + n) = U8_STR(v)(1:n)
      pos = pos + n
      return
    end if
    n = 0
    do while (v > 0)
      n = n + 1
      digits(n:n) = achar(iachar('0') + mod(v, 10))
      v = v / 10
    end do
    do k = n, 1, -1
      call append_char(buf, pos, digits(k:k), ovf)
    end do
  end subroutine append_uint

  pure subroutine append_sanitized_ascii(buf, pos, str, ovf)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    character(len=*), intent(in) :: str
    logical, intent(inout) :: ovf
    integer :: i, ic

    do i = 1, len(str)
      ic = iachar(str(i:i))
      if (ic >= 32 .and. ic <= 126) then
        call append_char(buf, pos, str(i:i), ovf)
      else
        call append_char(buf, pos, ' ', ovf)
      end if
    end do
  end subroutine append_sanitized_ascii

  pure subroutine append_cursor_move(buf, pos, row, col, ovf)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    integer, intent(in) :: row, col
    logical, intent(inout) :: ovf

    call append_str(buf, pos, ESC // '[', ovf)
    if (row /= 1 .or. col /= 1) then
      call append_uint(buf, pos, row, ovf)
      call append_char(buf, pos, ';', ovf)
      call append_uint(buf, pos, col, ovf)
    end if
    call append_char(buf, pos, 'H', ovf)
  end subroutine append_cursor_move

end module swirltran_render
