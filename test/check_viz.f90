!> Wave 21 verification suite for high-level Fortran embedding API
!> (swirltran_viz: swirl_normalize, swirl_save_png, swirl_movie_open/frame/close;
!>  swirltran_live: swirl_live_open/draw/close in zero-ESC plain mode).
program check_viz
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_png, only: verify_png_file
  use swirltran_viz, only: swirl_movie_t, swirl_gif_t, swirl_normalize, swirl_save_png, &
       swirl_save_diff_png, swirl_movie_open, swirl_movie_frame, swirl_movie_close, &
       swirl_gif_open, swirl_gif_frame, swirl_gif_close
  use swirltran_live, only: swirl_live_t, swirl_live_open, swirl_live_draw, &
       swirl_live_close
  implicit none

  integer :: failures

  failures = 0
  call test_normalize_real32_and_real64()
  call test_save_png_and_movie_apng()
  call test_live_plain_mode_zero_esc()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_viz: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_viz: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_normalize_real32_and_real64()
    real(sp) :: a_sp(8, 6), n_sp(8, 6)
    real(dp) :: a_dp(8, 6)
    integer :: i, j

    do j = 1, 6
      do i = 1, 8
        a_sp(i, j) = real(i - 1, sp) / 7.0_sp * 6.0_sp + real(j - 1, sp) / 5.0_sp * 4.0_sp - 5.0_sp
        a_dp(i, j) = real(a_sp(i, j), dp)
      end do
    end do

    call swirl_normalize(a_sp, n_sp)
    call expect(abs(minval(n_sp)) < 1.0e-6_sp .and. abs(maxval(n_sp) - 1.0_sp) < 1.0e-6_sp, &
         'swirl_normalize(sp) maps arbitrary span cleanly to [0, 1]')

    ! a_dp(1,1) = -5 -> 0.25 (mapped to row 6 after flip_y), a_dp(8,6) = +5 -> 0.75 (row 1).
    call swirl_normalize(a_dp, n_sp, vmin=-10.0_dp, vmax=10.0_dp, flip_y=.true.)
    call expect(abs(n_sp(1, 6) - 0.25_sp) < 1.0e-6_sp .and. abs(n_sp(8, 1) - 0.75_sp) < 1.0e-6_sp .and. &
                abs(n_sp(1, 1) - 0.45_sp) < 1.0e-6_sp, &
         'swirl_normalize(dp) locks fixed [vmin, vmax] scale and flips y-axis cleanly')

    ! Constant field maps safely without divide-by-zero (0.5 in signed anomaly mode).
    a_dp = 42.0_dp
    call swirl_normalize(a_dp, n_sp, signed_mode=.true.)
    call expect(all(abs(n_sp - 0.5_sp) < 1.0e-6_sp), &
         'swirl_normalize maps constant array to neutral 0.5 in signed mode')
  end subroutine test_normalize_real32_and_real64

  subroutine test_save_png_and_movie_apng()
    character(len=*), parameter :: PNG_FILE = 'build_test_viz_snap.png'
    character(len=*), parameter :: APNG_FILE = 'build_test_viz_mov.png'
    character(len=*), parameter :: GIF_FILE = 'build_test_viz_mov.gif'
    character(len=*), parameter :: DIFF_FILE = 'build_test_viz_diff.png'
    real(dp) :: field_dp(24, 16)
    real(sp) :: field_sp(24, 16)
    type(swirl_movie_t) :: mov
    type(swirl_gif_t) :: gif
    type(status_t) :: st
    integer :: i, j, f, vw, vh, vframes, u, ios, gsize

    do j = 1, 16
      do i = 1, 24
        field_dp(i, j) = sin(real(i, dp) * 0.3_dp) * cos(real(j, dp) * 0.3_dp)
        field_sp(i, j) = real(field_dp(i, j), sp)
      end do
    end do

    call swirl_save_png(PNG_FILE, field_dp, st, theme='thermal', scale=2, &
         vmin=-1.0_dp, vmax=1.0_dp, display='crt')
    call expect(status_is_ok(st), 'swirl_save_png(dp, display=crt) writes OKLab PNG cleanly')
    if (status_is_ok(st)) then
      call verify_png_file(PNG_FILE, vw, vh, vframes, st)
      ! write_field_png adds 10-pixel CRT bezel padding per side: (24*2+20)x(16*2+20) = 68x52.
      call expect(status_is_ok(st) .and. vw == 68 .and. vh == 52 .and. vframes == 1, &
           'swirl_save_png output passes pure-Fortran PNG CRC-32 verifier')
    end if
    call swirl_save_png(PNG_FILE, field_dp, st, theme='thermal', display='bogus')
    call expect(.not. status_is_ok(st), 'swirl_save_png rejects unknown display optics profile')
    call swirl_save_png(PNG_FILE, field_dp, st, theme='thermal', vmin=0.0_dp)
    call expect(.not. status_is_ok(st), 'swirl_save_png rejects unpaired vmin without vmax')

    call swirl_movie_open(mov, APNG_FILE, 24, 16, st, theme='amber', scale=1, fps=10, &
         vmin=-1.0_dp, vmax=1.0_dp, display='vector')
    call expect(status_is_ok(st), 'swirl_movie_open initializes APNG stream')
    if (status_is_ok(st)) then
      do f = 1, 4
        if (mod(f, 2) == 1) then
          call swirl_movie_frame(mov, field_dp * real(f, dp) * 0.25_dp, st)
        else
          call swirl_movie_frame(mov, field_sp * real(f, sp) * 0.25_sp, st)
        end if
        call expect(status_is_ok(st), 'swirl_movie_frame appends sp/dp frame cleanly')
      end do
      call swirl_movie_close(mov, st)
      call expect(status_is_ok(st), 'swirl_movie_close finalizes APNG stream')
      call verify_png_file(APNG_FILE, vw, vh, vframes, st)
      ! apng_begin adds 8-pixel CRT bezel padding per side: (24*1+16)x(16*1+16) = 40x32.
      call expect(status_is_ok(st) .and. vw == 40 .and. vh == 32 .and. vframes == 4, &
           'swirl_movie APNG passes pure-Fortran 4-frame CRC-32 & fcTL verifier')
    end if

    call swirl_gif_open(gif, GIF_FILE, 24, 16, st, theme='thermal', scale=1, fps=10, &
         vmin=-1.0_dp, vmax=1.0_dp, display='crt')
    call expect(status_is_ok(st), 'swirl_gif_open initializes delta GIF stream')
    if (status_is_ok(st)) then
      call swirl_gif_frame(gif, field_dp, st)
      call expect(status_is_ok(st), 'swirl_gif_frame(dp) ok')
      call swirl_gif_frame(gif, field_sp * 0.5_sp, st)
      call expect(status_is_ok(st), 'swirl_gif_frame(sp) ok')
      call swirl_gif_close(gif, st)
      inquire(file=GIF_FILE, size=gsize, iostat=ios)
      call expect(status_is_ok(st) .and. ios == 0 .and. gsize > 800, &
           'swirl_gif_close writes valid streaming GIF')
    end if

    call swirl_save_diff_png(DIFF_FILE, field_dp, field_dp * 0.5_dp, st)
    call expect(status_is_ok(st), 'swirl_save_diff_png(dp) writes 3-panel comparison PNG')
    if (status_is_ok(st)) then
      call verify_png_file(DIFF_FILE, vw, vh, vframes, st)
      call expect(status_is_ok(st) .and. vframes == 1 .and. vw > 72, &
           'swirl_save_diff_png passes CRC-32 verifier')
    end if

    open(newunit=u, file=PNG_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
    open(newunit=u, file=APNG_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
    open(newunit=u, file=GIF_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
    open(newunit=u, file=DIFF_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
  end subroutine test_save_png_and_movie_apng

  subroutine test_live_plain_mode_zero_esc()
    character(len=*), parameter :: PLAIN_FILE = 'build_test_live_plain.txt'
    type(swirl_live_t) :: view
    type(status_t) :: st
    real(dp) :: field_dp(16, 8)
    character(len=256) :: line
    integer :: u, ios, nlines
    logical :: has_esc

    field_dp = 0.0_dp
    field_dp(6:10, 3:6) = 2.5_dp

    open(newunit=u, file=PLAIN_FILE, status='replace', action='write', iostat=ios)
    call expect(ios == 0, 'opened scratch file for swirl_live plain test')
    if (ios /= 0) return

    call swirl_live_open(view, 16, 8, st, theme='p39', force_plain=.true., &
         out_unit=u, display='crt', afterglow_ms=200.0_sp)
    call expect(status_is_ok(st), 'swirl_live_open succeeds in plain mode with optics/afterglow')
    if (status_is_ok(st)) then
      call swirl_live_draw(view, field_dp, st, hud='heat_dipole')
      call expect(status_is_ok(st), 'swirl_live_draw(dp) writes plain summary frame')
      call swirl_live_close(view)
    end if
    ! Wave 31: fit_terminal=.true. handles arbitrary odd-height grids cleanly.
    block
      real(sp) :: odd_sp(25, 17)
      odd_sp = 0.5_sp
      call swirl_live_open(view, 25, 17, st, theme='amber', force_plain=.true., &
           out_unit=u, fit_terminal=.true., max_cols=20, max_rows=8)
      call expect(status_is_ok(st) .and. view%resample .and. mod(view%disp_ny, 2) == 0, &
           'swirl_live_open(fit_terminal=.true.) resamples odd 25x17 grid to even viewport')
      if (status_is_ok(st)) then
        call swirl_live_draw(view, odd_sp, st, hud='odd_grid')
        call expect(status_is_ok(st), 'swirl_live_draw(sp) succeeds with fit_terminal resampling')
        call swirl_live_close(view)
      end if
    end block
    close(u)

    has_esc = .false.; nlines = 0
    open(newunit=u, file=PLAIN_FILE, status='old', action='read', iostat=ios)
    if (ios == 0) then
      do
        read(u, '(a)', iostat=ios) line
        if (ios /= 0) exit
        nlines = nlines + 1
        if (index(line, achar(27)) > 0) has_esc = .true.
      end do
      close(u, status='delete')
    end if
    call expect(nlines >= 1 .and. (.not. has_esc), &
         'swirl_live plain mode emits readable output with strictly zero ESC bytes')
  end subroutine test_live_plain_mode_zero_esc

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_viz
