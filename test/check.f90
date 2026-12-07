!> Unit checks for the ANSI module (Wave 0 compatibility + Wave 1 updates).
program check
  use swirltran_kinds, only: sp
  use swirltran_ansi, only: MODE_PLAIN, MODE_256, MODE_TRUE, &
       PHOSPHOR_GREEN, PHOSPHOR_AMBER, phosphor_rgb, rgb_to_256, &
       fg_seq, bg_seq, fg_bg_seq, reset_seq, density_char, &
       verify_half_block_bytes, sync_start, sync_end, alt_screen_on, &
       alt_screen_off, cursor_hide, cursor_show
  implicit none

  integer :: failures, lo(3), hi(3), idx, p
  real(sp) :: t

  failures = 0

  do p = PHOSPHOR_GREEN, PHOSPHOR_AMBER
    lo = phosphor_rgb(p, 0.0_sp)
    hi = phosphor_rgb(p, 1.0_sp)
    call expect(sum(lo) < 60, 'ramp starts dark')
    call expect(sum(hi) > 500, 'ramp ends bright')
    do idx = 0, 99
      t = real(idx, sp) / 100.0_sp
      call expect(sum(phosphor_rgb(p, t)) <= sum(phosphor_rgb(p, t + 0.01_sp)), &
           'ramp brightness is monotone')
    end do
  end do

  ! Out-of-range levels clamp cleanly.
  call expect(all(phosphor_rgb(PHOSPHOR_GREEN, -1.0_sp) == &
       phosphor_rgb(PHOSPHOR_GREEN, 0.0_sp)), 'clamp low')
  call expect(all(phosphor_rgb(PHOSPHOR_AMBER, 2.0_sp) == &
       phosphor_rgb(PHOSPHOR_AMBER, 1.0_sp)), 'clamp high')

  ! Corrected xterm 256-color mapping including grey ramp 232..255 (#23).
  call expect(rgb_to_256([0, 0, 0]) == 16, '256 black corner')
  call expect(rgb_to_256([255, 255, 255]) == 231, '256 white corner')
  call expect(rgb_to_256([38, 38, 38]) == 235, '256 dark grey 38 maps to grey ramp 235')
  call expect(rgb_to_256([48, 48, 48]) == 236, '256 grey 48 maps to exact grey ramp 236')

  ! Exact escape strings.
  call expect(fg_seq(MODE_TRUE, [1, 2, 3]) == achar(27) // '[38;2;1;2;3m', 'truecolor fg')
  call expect(bg_seq(MODE_TRUE, [1, 2, 3]) == achar(27) // '[48;2;1;2;3m', 'truecolor bg')
  call expect(fg_bg_seq(MODE_TRUE, [1, 2, 3], [4, 5, 6]) == &
       achar(27) // '[38;2;1;2;3;48;2;4;5;6m', 'truecolor combined fg+bg')
  call expect(bg_seq(MODE_256, [0, 0, 0]) == achar(27) // '[48;5;16m', '256 bg')
  call expect(reset_seq(MODE_TRUE) == achar(27) // '[0m', 'reset')
  call expect(len(fg_seq(MODE_PLAIN, [9, 9, 9])) == 0, 'plain fg is empty')
  call expect(len(reset_seq(MODE_PLAIN)) == 0, 'plain reset is empty')

  ! Terminal lifecycle and synchronized output sequences.
  call expect(verify_half_block_bytes(), 'UTF-8 half-block is E2 96 80')
  call expect(sync_start() == achar(27) // '[?2026h', 'sync start')
  call expect(sync_end() == achar(27) // '[?2026l', 'sync end')
  call expect(alt_screen_on() == achar(27) // '[?1049h', 'alt screen on')
  call expect(alt_screen_off() == achar(27) // '[?1049l', 'alt screen off')
  call expect(cursor_hide() == achar(27) // '[?25l', 'cursor hide')
  call expect(cursor_show() == achar(27) // '[?25h', 'cursor show')

  ! Density ramp ends.
  call expect(density_char(0.0_sp) == ' ', 'density low')
  call expect(density_char(1.0_sp) == '@', 'density high')

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check (ansi): ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check (ansi): all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check
