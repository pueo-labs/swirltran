!> Wave 21 high-level embedding API for external Fortran 2018 projects.
!>
!> 100% standard Fortran 2018, terminal-free, zero external libraries, zero network.
!> Drop swirltran into any fpm.toml to save publication-quality OKLab-colored PNGs
!> or stream looping Animated PNGs directly from real32 or real64 2D arrays:
!>
!>   call swirl_save_png('temp.png', field_dp, st, theme='thermal')
!>
!>   call swirl_movie_open(mov, 'anim.png', nx, ny, st, theme='amber', fps=12)
!>   do step = 1, 60
!>     call swirl_movie_frame(mov, field_dp, st)
!>   end do
!>   call swirl_movie_close(mov, st)
module swirltran_viz
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG
  use swirltran_palette, only: THEME_AMBER, THEME_ANOMALY, DISPLAY_OLED, &
       palette_theme_from_name, display_profile_from_name
  use swirltran_png, only: apng_writer_t, write_field_png, apng_begin, &
       apng_add_field_frame, apng_finish
  use swirltran_gif, only: gif_writer_t, gif_begin, gif_add_field_frame, gif_finish
  use swirltran_analysis, only: write_diff_png
  use swirltran_plot, only: plot_field_figure_png
  implicit none
  private

  real(sp), parameter :: VIZ_NODATA = -9999.0_sp

  public :: swirl_movie_t, swirl_gif_t
  public :: swirl_normalize, swirl_save_png, swirl_save_diff_png, swirl_save_figure_png
  public :: swirl_movie_open, swirl_movie_frame, swirl_movie_close
  public :: swirl_gif_open, swirl_gif_frame, swirl_gif_close

  type :: swirl_movie_t
    type(apng_writer_t) :: writer
    integer :: nx = 0
    integer :: ny = 0
    integer :: theme_id = THEME_AMBER
    integer :: display_profile = DISPLAY_OLED
    logical :: has_range = .false.
    real(dp) :: vmin = 0.0_dp
    real(dp) :: vmax = 1.0_dp
    logical :: flip_y = .true.
    logical :: active = .false.
    real(sp), allocatable :: scratch(:, :)
  end type swirl_movie_t

  type :: swirl_gif_t
    type(gif_writer_t) :: writer
    integer :: nx = 0
    integer :: ny = 0
    integer :: theme_id = THEME_AMBER
    integer :: display_profile = DISPLAY_OLED
    logical :: has_range = .false.
    real(dp) :: vmin = 0.0_dp
    real(dp) :: vmax = 1.0_dp
    logical :: flip_y = .true.
    logical :: active = .false.
    real(sp), allocatable :: scratch(:, :)
  end type swirl_gif_t

  interface swirl_normalize
    module procedure swirl_normalize_sp
    module procedure swirl_normalize_dp
  end interface swirl_normalize

  interface swirl_save_png
    module procedure swirl_save_png_sp
    module procedure swirl_save_png_dp
  end interface swirl_save_png

  interface swirl_save_diff_png
    module procedure swirl_save_diff_png_sp
    module procedure swirl_save_diff_png_dp
  end interface swirl_save_diff_png

  interface swirl_save_figure_png
    module procedure swirl_save_figure_png_sp
    module procedure swirl_save_figure_png_dp
  end interface swirl_save_figure_png

  interface swirl_movie_frame
    module procedure swirl_movie_frame_sp
    module procedure swirl_movie_frame_dp
  end interface swirl_movie_frame

  interface swirl_gif_frame
    module procedure swirl_gif_frame_sp
    module procedure swirl_gif_frame_dp
  end interface swirl_gif_frame

contains

  !> Normalize any 2D real32 array to [0, 1] for OKLab rendering.
  !> Non-finite entries map safely to 0.0 (or 0.5 when signed_mode=.true.).
  !> Pass explicit vmin and vmax to lock a fixed physical color scale across frames.
  pure subroutine swirl_normalize_sp(field, norm, vmin, vmax, signed_mode, flip_y)
    real(sp), intent(in) :: field(:, :)
    real(sp), intent(out) :: norm(:, :)
    real(sp), intent(in), optional :: vmin, vmax
    logical, intent(in), optional :: signed_mode, flip_y
    integer :: nx, ny, i, j, jd
    real(dp) :: lo, hi, inv_span, v, neutral
    logical :: has_any, is_signed, do_flip

    nx = size(field, 1); ny = size(field, 2)
    is_signed = .false.
    if (present(signed_mode)) is_signed = signed_mode
    do_flip = .false.
    if (present(flip_y)) do_flip = flip_y
    neutral = merge(0.5_dp, 0.0_dp, is_signed)

    if (present(vmin) .and. present(vmax)) then
      lo = real(vmin, dp); hi = real(vmax, dp)
      has_any = (ieee_is_finite(lo) .and. ieee_is_finite(hi))
    else
      lo = 0.0_dp; hi = 0.0_dp; has_any = .false.
      do j = 1, ny
        do i = 1, nx
          if (ieee_is_finite(field(i, j))) then
            v = real(field(i, j), dp)
            if (.not. has_any) then
              lo = v; hi = v; has_any = .true.
            else
              if (v < lo) lo = v
              if (v > hi) hi = v
            end if
          end if
        end do
      end do
      if (has_any) then
        if (0.5_dp * hi - 0.5_dp * lo > 0.45_dp * huge(1.0_dp)) then
          norm = real(neutral, sp)
          return
        end if
        if (hi <= lo .or. (hi - lo) <= tiny(1.0_dp) * 1.0e6_dp) then
          norm = real(neutral, sp)
          return
        end if
        if (is_signed) then
          hi = max(abs(lo), abs(hi))
          lo = -hi
        end if
      end if
    end if

    if (.not. has_any) then
      norm = real(neutral, sp)
      return
    end if
    if (0.5_dp * hi - 0.5_dp * lo > 0.45_dp * huge(1.0_dp)) then
      norm = real(neutral, sp)
      return
    end if
    if (hi <= lo .or. (hi - lo) <= tiny(1.0_dp) * 1.0e6_dp) then
      norm = real(neutral, sp)
      return
    end if

    norm = real(neutral, sp)
    inv_span = 1.0_dp / (hi - lo)
    do j = 1, min(ny, size(norm, 2))
      jd = merge(ny - j + 1, j, do_flip)
      if (jd < 1 .or. jd > size(norm, 2)) cycle
      do i = 1, min(nx, size(norm, 1))
        if (ieee_is_finite(field(i, j))) then
          v = max(lo, min(hi, real(field(i, j), dp)))
          norm(i, jd) = real(max(0.0_dp, min(1.0_dp, (v - lo) * inv_span)), sp)
        else
          norm(i, jd) = real(neutral, sp)
        end if
      end do
    end do
  end subroutine swirl_normalize_sp

  !> Normalize any 2D real64 array to [0, 1] for OKLab rendering.
  pure subroutine swirl_normalize_dp(field, norm, vmin, vmax, signed_mode, flip_y)
    real(dp), intent(in) :: field(:, :)
    real(sp), intent(out) :: norm(:, :)
    real(dp), intent(in), optional :: vmin, vmax
    logical, intent(in), optional :: signed_mode, flip_y
    integer :: nx, ny, i, j, jd
    real(dp) :: lo, hi, inv_span, v, neutral
    logical :: has_any, is_signed, do_flip

    nx = size(field, 1); ny = size(field, 2)
    is_signed = .false.
    if (present(signed_mode)) is_signed = signed_mode
    do_flip = .false.
    if (present(flip_y)) do_flip = flip_y
    neutral = merge(0.5_dp, 0.0_dp, is_signed)

    if (present(vmin) .and. present(vmax)) then
      lo = vmin; hi = vmax
      has_any = (ieee_is_finite(lo) .and. ieee_is_finite(hi))
    else
      lo = 0.0_dp; hi = 0.0_dp; has_any = .false.
      do j = 1, ny
        do i = 1, nx
          if (ieee_is_finite(field(i, j))) then
            v = field(i, j)
            if (.not. has_any) then
              lo = v; hi = v; has_any = .true.
            else
              if (v < lo) lo = v
              if (v > hi) hi = v
            end if
          end if
        end do
      end do
      if (has_any) then
        if (0.5_dp * hi - 0.5_dp * lo > 0.45_dp * huge(1.0_dp)) then
          norm = real(neutral, sp)
          return
        end if
        if (hi <= lo .or. (hi - lo) <= tiny(1.0_dp) * 1.0e6_dp) then
          norm = real(neutral, sp)
          return
        end if
        if (is_signed) then
          hi = max(abs(lo), abs(hi))
          lo = -hi
        end if
      end if
    end if

    if (.not. has_any) then
      norm = real(neutral, sp)
      return
    end if
    if (0.5_dp * hi - 0.5_dp * lo > 0.45_dp * huge(1.0_dp)) then
      norm = real(neutral, sp)
      return
    end if
    if (hi <= lo .or. (hi - lo) <= tiny(1.0_dp) * 1.0e6_dp) then
      norm = real(neutral, sp)
      return
    end if

    norm = real(neutral, sp)
    inv_span = 1.0_dp / (hi - lo)
    do j = 1, min(ny, size(norm, 2))
      jd = merge(ny - j + 1, j, do_flip)
      if (jd < 1 .or. jd > size(norm, 2)) cycle
      do i = 1, min(nx, size(norm, 1))
        if (ieee_is_finite(field(i, j))) then
          v = max(lo, min(hi, field(i, j)))
          norm(i, jd) = real(max(0.0_dp, min(1.0_dp, (v - lo) * inv_span)), sp)
        else
          norm(i, jd) = real(neutral, sp)
        end if
      end do
    end do
  end subroutine swirl_normalize_dp

  !> 1-line OKLab PNG export directly from a 2D real32 Fortran array.
  subroutine swirl_save_png_sp(path, field, st, theme, scale, vmin, vmax, flip_y, display)
    character(len=*), intent(in) :: path
    real(sp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: theme, display
    integer, intent(in), optional :: scale
    real(sp), intent(in), optional :: vmin, vmax
    logical, intent(in), optional :: flip_y
    real(sp), allocatable :: norm(:, :)
    integer :: nx, ny, tid, sc, dprof
    logical :: do_flip

    nx = size(field, 1); ny = size(field, 2)
    if (nx < 1 .or. ny < 1) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_save_png: empty 2D array'); return
    end if
    if (present(vmin) .neqv. present(vmax)) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_save_png: vmin and vmax must be passed together'); return
    end if
    if (present(vmin) .and. present(vmax)) then
      if (.not. (ieee_is_finite(vmin) .and. ieee_is_finite(vmax))) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_save_png: vmin/vmax must be finite'); return
      end if
      if (vmax <= vmin) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_save_png: vmax must exceed vmin'); return
      end if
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
    sc = 3
    if (present(scale)) sc = max(1, min(8, scale))
    do_flip = .true.
    if (present(flip_y)) do_flip = flip_y

    allocate(norm(nx, ny))
    if (present(vmin) .and. present(vmax)) then
      call swirl_normalize_sp(field, norm, vmin=vmin, vmax=vmax, &
           signed_mode=(tid == THEME_ANOMALY), flip_y=do_flip)
    else
      call swirl_normalize_sp(field, norm, signed_mode=(tid == THEME_ANOMALY), flip_y=do_flip)
    end if
    call write_field_png(trim(path), norm, nx, ny, tid, sc, st, display_profile=dprof)
    deallocate(norm)
  end subroutine swirl_save_png_sp

  !> 1-line OKLab PNG export directly from a 2D real64 Fortran array.
  subroutine swirl_save_png_dp(path, field, st, theme, scale, vmin, vmax, flip_y, display)
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: theme, display
    integer, intent(in), optional :: scale
    real(dp), intent(in), optional :: vmin, vmax
    logical, intent(in), optional :: flip_y
    real(sp), allocatable :: norm(:, :)
    integer :: nx, ny, tid, sc, dprof
    logical :: do_flip

    nx = size(field, 1); ny = size(field, 2)
    if (nx < 1 .or. ny < 1) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_save_png: empty 2D array'); return
    end if
    if (present(vmin) .neqv. present(vmax)) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_save_png: vmin and vmax must be passed together'); return
    end if
    if (present(vmin) .and. present(vmax)) then
      if (.not. (ieee_is_finite(vmin) .and. ieee_is_finite(vmax))) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_save_png: vmin/vmax must be finite'); return
      end if
      if (vmax <= vmin) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_save_png: vmax must exceed vmin'); return
      end if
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
    sc = 3
    if (present(scale)) sc = max(1, min(8, scale))
    do_flip = .true.
    if (present(flip_y)) do_flip = flip_y

    allocate(norm(nx, ny))
    if (present(vmin) .and. present(vmax)) then
      call swirl_normalize_dp(field, norm, vmin=vmin, vmax=vmax, &
           signed_mode=(tid == THEME_ANOMALY), flip_y=do_flip)
    else
      call swirl_normalize_dp(field, norm, signed_mode=(tid == THEME_ANOMALY), flip_y=do_flip)
    end if
    call write_field_png(trim(path), norm, nx, ny, tid, sc, st, display_profile=dprof)
    deallocate(norm)
  end subroutine swirl_save_png_dp

  !> Open a streaming zero-dependency Animated PNG (APNG) recorder for a Fortran time loop.
  subroutine swirl_movie_open(mov, path, nx, ny, st, theme, scale, fps, vmin, vmax, flip_y, display)
    type(swirl_movie_t), intent(inout) :: mov
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: theme, display
    integer, intent(in), optional :: scale, fps
    real(dp), intent(in), optional :: vmin, vmax
    logical, intent(in), optional :: flip_y
    type(status_t) :: close_st
    integer :: tid, sc, rate, dprof

    if (mov%active) call swirl_movie_close(mov, close_st)
    mov%active = .false.
    mov%nx = nx; mov%ny = ny
    if (nx < 1 .or. ny < 1) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_movie_open: invalid dimensions'); return
    end if
    if (present(vmin) .neqv. present(vmax)) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_movie_open: vmin and vmax must be passed together'); return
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
    sc = 2
    if (present(scale)) sc = max(1, min(4, scale))
    rate = 12
    if (present(fps)) rate = max(1, min(60, fps))

    mov%theme_id = tid
    mov%display_profile = dprof
    mov%has_range = (present(vmin) .and. present(vmax))
    if (mov%has_range) then
      if (.not. (ieee_is_finite(vmin) .and. ieee_is_finite(vmax))) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_movie_open: vmin/vmax must be finite'); return
      end if
      if (vmax <= vmin) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_movie_open: vmax must exceed vmin'); return
      end if
      mov%vmin = vmin; mov%vmax = vmax
    end if
    mov%flip_y = .true.
    if (present(flip_y)) mov%flip_y = flip_y

    call apng_begin(mov%writer, trim(path), nx, ny, sc, rate, st)
    if (.not. status_is_ok(st)) return
    allocate(mov%scratch(nx, ny))
    mov%active = .true.
  end subroutine swirl_movie_open

  !> Append one 2D real32 frame to an open APNG movie.
  subroutine swirl_movie_frame_sp(mov, field, st)
    type(swirl_movie_t), intent(inout) :: mov
    real(sp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st

    if (.not. mov%active) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_movie_frame: movie not open'); return
    end if
    if (size(field, 1) /= mov%nx .or. size(field, 2) /= mov%ny) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_movie_frame: array shape mismatch'); return
    end if
    if (mov%has_range) then
      call swirl_normalize_sp(field, mov%scratch, &
           vmin=real(max(-real(huge(1.0_sp), dp), min(real(huge(1.0_sp), dp), mov%vmin)), sp), &
           vmax=real(max(-real(huge(1.0_sp), dp), min(real(huge(1.0_sp), dp), mov%vmax)), sp), &
           signed_mode=(mov%theme_id == THEME_ANOMALY), flip_y=mov%flip_y)
    else
      call swirl_normalize_sp(field, mov%scratch, signed_mode=(mov%theme_id == THEME_ANOMALY), &
           flip_y=mov%flip_y)
    end if
    call apng_add_field_frame(mov%writer, mov%scratch, mov%theme_id, st, &
         display_profile=mov%display_profile)
  end subroutine swirl_movie_frame_sp

  !> Append one 2D real64 frame to an open APNG movie.
  subroutine swirl_movie_frame_dp(mov, field, st)
    type(swirl_movie_t), intent(inout) :: mov
    real(dp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st

    if (.not. mov%active) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_movie_frame: movie not open'); return
    end if
    if (size(field, 1) /= mov%nx .or. size(field, 2) /= mov%ny) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_movie_frame: array shape mismatch'); return
    end if
    if (mov%has_range) then
      call swirl_normalize_dp(field, mov%scratch, vmin=mov%vmin, vmax=mov%vmax, &
           signed_mode=(mov%theme_id == THEME_ANOMALY), flip_y=mov%flip_y)
    else
      call swirl_normalize_dp(field, mov%scratch, signed_mode=(mov%theme_id == THEME_ANOMALY), &
           flip_y=mov%flip_y)
    end if
    call apng_add_field_frame(mov%writer, mov%scratch, mov%theme_id, st, &
         display_profile=mov%display_profile)
  end subroutine swirl_movie_frame_dp

  !> Finalize and patch acTL frame count on an open APNG movie.
  subroutine swirl_movie_close(mov, st)
    type(swirl_movie_t), intent(inout) :: mov
    type(status_t), intent(out) :: st

    if (.not. mov%active) then
      st = status_ok()
      if (allocated(mov%scratch)) deallocate(mov%scratch)
      return
    end if
    call apng_finish(mov%writer, st)
    if (allocated(mov%scratch)) deallocate(mov%scratch)
    mov%active = .false.
  end subroutine swirl_movie_close

  !> Open a streaming pure-Fortran delta-compressed GIF89a recorder.
  subroutine swirl_gif_open(gif, path, nx, ny, st, theme, scale, fps, vmin, vmax, flip_y, display)
    type(swirl_gif_t), intent(inout) :: gif
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: theme, display
    integer, intent(in), optional :: scale, fps
    real(dp), intent(in), optional :: vmin, vmax
    logical, intent(in), optional :: flip_y
    type(status_t) :: close_st
    integer :: tid, sc, rate, dprof

    if (gif%active) call swirl_gif_close(gif, close_st)
    gif%active = .false.; gif%nx = nx; gif%ny = ny
    if (nx < 1 .or. ny < 1) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_gif_open: invalid dimensions'); return
    end if
    if (present(vmin) .neqv. present(vmax)) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_gif_open: vmin and vmax must be passed together'); return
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
    sc = 2
    if (present(scale)) sc = max(1, min(4, scale))
    rate = 12
    if (present(fps)) rate = max(1, min(50, fps))
    gif%theme_id = tid; gif%display_profile = dprof
    gif%has_range = (present(vmin) .and. present(vmax))
    if (gif%has_range) then
      if (.not. (ieee_is_finite(vmin) .and. ieee_is_finite(vmax)) .or. vmax <= vmin) then
        st = status_fail(STAT_INVALID_ARG, 'swirl_gif_open: invalid vmin/vmax'); return
      end if
      gif%vmin = vmin; gif%vmax = vmax
    end if
    gif%flip_y = .true.
    if (present(flip_y)) gif%flip_y = flip_y
    call gif_begin(gif%writer, trim(path), nx, ny, sc, rate, tid, st)
    if (.not. status_is_ok(st)) return
    allocate(gif%scratch(nx, ny))
    gif%active = .true.
  end subroutine swirl_gif_open

  subroutine swirl_gif_frame_sp(gif, field, st)
    type(swirl_gif_t), intent(inout) :: gif
    real(sp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st
    if (.not. gif%active) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_gif_frame: gif not open'); return
    end if
    if (size(field, 1) /= gif%nx .or. size(field, 2) /= gif%ny) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_gif_frame: array shape mismatch'); return
    end if
    if (gif%has_range) then
      call swirl_normalize_sp(field, gif%scratch, &
           vmin=real(max(-real(huge(1.0_sp), dp), min(real(huge(1.0_sp), dp), gif%vmin)), sp), &
           vmax=real(max(-real(huge(1.0_sp), dp), min(real(huge(1.0_sp), dp), gif%vmax)), sp), &
           signed_mode=(gif%theme_id == THEME_ANOMALY), flip_y=gif%flip_y)
    else
      call swirl_normalize_sp(field, gif%scratch, signed_mode=(gif%theme_id == THEME_ANOMALY), &
           flip_y=gif%flip_y)
    end if
    call gif_add_field_frame(gif%writer, gif%scratch, st, display_profile=gif%display_profile)
  end subroutine swirl_gif_frame_sp

  subroutine swirl_gif_frame_dp(gif, field, st)
    type(swirl_gif_t), intent(inout) :: gif
    real(dp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st
    if (.not. gif%active) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_gif_frame: gif not open'); return
    end if
    if (size(field, 1) /= gif%nx .or. size(field, 2) /= gif%ny) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_gif_frame: array shape mismatch'); return
    end if
    if (gif%has_range) then
      call swirl_normalize_dp(field, gif%scratch, vmin=gif%vmin, vmax=gif%vmax, &
           signed_mode=(gif%theme_id == THEME_ANOMALY), flip_y=gif%flip_y)
    else
      call swirl_normalize_dp(field, gif%scratch, signed_mode=(gif%theme_id == THEME_ANOMALY), &
           flip_y=gif%flip_y)
    end if
    call gif_add_field_frame(gif%writer, gif%scratch, st, display_profile=gif%display_profile)
  end subroutine swirl_gif_frame_dp

  subroutine swirl_gif_close(gif, st)
    type(swirl_gif_t), intent(inout) :: gif
    type(status_t), intent(out) :: st
    if (.not. gif%active) then
      st = status_ok()
      if (allocated(gif%scratch)) deallocate(gif%scratch)
      return
    end if
    call gif_finish(gif%writer, st)
    if (allocated(gif%scratch)) deallocate(gif%scratch)
    gif%active = .false.
  end subroutine swirl_gif_close

  !> 1-line 3-panel [A | B | A-B] diverging comparison PNG from two real32 arrays.
  subroutine swirl_save_diff_png_sp(path, field_a, field_b, st)
    character(len=*), intent(in) :: path
    real(sp), intent(in) :: field_a(:, :), field_b(:, :)
    type(status_t), intent(out) :: st
    integer :: nx, ny
    nx = size(field_a, 1); ny = size(field_a, 2)
    if (nx < 1 .or. ny < 1 .or. size(field_b, 1) /= nx .or. size(field_b, 2) /= ny) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_save_diff_png: arrays must be non-empty and same shape')
      return
    end if
    call write_diff_png(trim(path), field_a, field_b, nx, ny, VIZ_NODATA, st)
  end subroutine swirl_save_diff_png_sp

  !> 1-line 3-panel [A | B | A-B] diverging comparison PNG from two real64 arrays.
  subroutine swirl_save_diff_png_dp(path, field_a, field_b, st)
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: field_a(:, :), field_b(:, :)
    type(status_t), intent(out) :: st
    real(sp), allocatable :: a_sp(:, :), b_sp(:, :)
    integer :: nx, ny, i, j

    nx = size(field_a, 1); ny = size(field_a, 2)
    if (nx < 1 .or. ny < 1 .or. size(field_b, 1) /= nx .or. size(field_b, 2) /= ny) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_save_diff_png: arrays must be non-empty and same shape')
      return
    end if
    allocate(a_sp(nx, ny), b_sp(nx, ny))
    do j = 1, ny
      do i = 1, nx
        a_sp(i, j) = VIZ_NODATA
        if (ieee_is_finite(field_a(i, j))) then
          if (abs(field_a(i, j)) <= real(huge(1.0_sp), dp)) a_sp(i, j) = real(field_a(i, j), sp)
        end if
        b_sp(i, j) = VIZ_NODATA
        if (ieee_is_finite(field_b(i, j))) then
          if (abs(field_b(i, j)) <= real(huge(1.0_sp), dp)) b_sp(i, j) = real(field_b(i, j), sp)
        end if
      end do
    end do
    call write_diff_png(trim(path), a_sp, b_sp, nx, ny, VIZ_NODATA, st)
    deallocate(a_sp, b_sp)
  end subroutine swirl_save_diff_png_dp

  !> 1-line publication-grade scientific figure PNG (2D field + colorbar + transects + histogram).
  subroutine swirl_save_figure_png_sp(path, field, st, title, units, theme, display, &
       log_scale, cx, cy, vmin, vmax)
    character(len=*), intent(in) :: path
    real(sp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: title, units, theme, display
    logical, intent(in), optional :: log_scale
    integer, intent(in), optional :: cx, cy
    real(sp), intent(in), optional :: vmin, vmax
    integer :: nx, ny, tid, dprof, px, py
    real(dp) :: lo, hi
    logical :: do_log
    character(len=96) :: ttl
    character(len=24) :: unt

    nx = size(field, 1); ny = size(field, 2)
    if (nx < 2 .or. ny < 2) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_save_figure_png: array must be at least 2x2'); return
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
    ttl = '2D Scientific Field'
    if (present(title)) ttl = trim(title)
    unt = '1'
    if (present(units)) unt = trim(units)
    do_log = .false.
    if (present(log_scale)) do_log = log_scale
    px = max(1, nx / 2); py = max(1, ny / 2)
    if (present(cx)) px = max(1, min(nx, cx))
    if (present(cy)) py = max(1, min(ny, cy))
    lo = 0.0_dp; hi = -1.0_dp
    if (present(vmin) .and. present(vmax)) then
      lo = real(vmin, dp); hi = real(vmax, dp)
    end if
    call plot_field_figure_png(trim(path), field, nx, ny, VIZ_NODATA, lo, hi, do_log, &
         tid, dprof, px, py, trim(ttl), trim(ttl), trim(unt), st)
  end subroutine swirl_save_figure_png_sp

  !> 1-line publication-grade scientific figure PNG from a 2D real64 array.
  subroutine swirl_save_figure_png_dp(path, field, st, title, units, theme, display, &
       log_scale, cx, cy, vmin, vmax)
    character(len=*), intent(in) :: path
    real(dp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: title, units, theme, display
    logical, intent(in), optional :: log_scale
    integer, intent(in), optional :: cx, cy
    real(dp), intent(in), optional :: vmin, vmax
    real(sp), allocatable :: f_sp(:, :)
    integer :: nx, ny, i, j, tid, dprof, px, py
    real(dp) :: lo, hi
    logical :: do_log
    character(len=96) :: ttl
    character(len=24) :: unt

    nx = size(field, 1); ny = size(field, 2)
    if (nx < 2 .or. ny < 2) then
      st = status_fail(STAT_INVALID_ARG, 'swirl_save_figure_png: array must be at least 2x2'); return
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
    ttl = '2D Scientific Field'
    if (present(title)) ttl = trim(title)
    unt = '1'
    if (present(units)) unt = trim(units)
    do_log = .false.
    if (present(log_scale)) do_log = log_scale
    px = max(1, nx / 2); py = max(1, ny / 2)
    if (present(cx)) px = max(1, min(nx, cx))
    if (present(cy)) py = max(1, min(ny, cy))
    lo = 0.0_dp; hi = -1.0_dp
    if (present(vmin) .and. present(vmax)) then
      lo = vmin; hi = vmax
    end if
    allocate(f_sp(nx, ny))
    do j = 1, ny
      do i = 1, nx
        f_sp(i, j) = VIZ_NODATA
        if (ieee_is_finite(field(i, j))) then
          if (abs(field(i, j)) <= real(huge(1.0_sp), dp)) f_sp(i, j) = real(field(i, j), sp)
        end if
      end do
    end do
    call plot_field_figure_png(trim(path), f_sp, nx, ny, VIZ_NODATA, lo, hi, do_log, &
         tid, dprof, px, py, trim(ttl), trim(ttl), trim(unt), st)
    deallocate(f_sp)
  end subroutine swirl_save_figure_png_dp

end module swirltran_viz
