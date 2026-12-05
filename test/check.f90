!> Unit checks for the ANSI and palette module. Exit status is the verdict.
program check
  use swirltran_ansi
  implicit none

  integer :: failures
  integer :: lo(3), hi(3), idx, p
  real :: t

  failures = 0

  ! Ramps start dark and end bright, and brightness never goes backwards.
  do p = PHOSPHOR_GREEN, PHOSPHOR_AMBER
    lo = phosphor_rgb(p, 0.0)
    hi = phosphor_rgb(p, 1.0)
    call expect(sum(lo) < 60, 'ramp starts dark')
    call expect(sum(hi) > 400, 'ramp ends bright')
    ! monotone brightness
    do idx = 0, 99
      t = real(idx) / 100.0
      call expect(sum(phosphor_rgb(p, t)) <= sum(phosphor_rgb(p, t + 0.01)), 'ramp is monotone')
    end do
  end do

  ! Out-of-range levels clamp.
  call expect(all(phosphor_rgb(PHOSPHOR_GREEN, -1.0) == phosphor_rgb(PHOSPHOR_GREEN, 0.0)), 'clamp low')
  call expect(all(phosphor_rgb(PHOSPHOR_AMBER, 2.0) == phosphor_rgb(PHOSPHOR_AMBER, 1.0)), 'clamp high')

  ! 256-color cube bounds.
  call expect(rgb_to_256([0, 0, 0]) == 16, '256 black corner')
  call expect(rgb_to_256([255, 255, 255]) == 231, '256 white corner')

  ! Exact escape strings.
  call expect(fg_seq(MODE_TRUE, [1, 2, 3]) == achar(27) // '[38;2;1;2;3m', 'truecolor fg')
  call expect(bg_seq(MODE_TRUE, [1, 2, 3]) == achar(27) // '[48;2;1;2;3m', 'truecolor bg')
  call expect(bg_seq(MODE_256, [0, 0, 0]) == achar(27) // '[48;5;16m', '256 bg')
  call expect(reset_seq(MODE_TRUE) == achar(27) // '[0m', 'reset')
  call expect(len(fg_seq(MODE_PLAIN, [9, 9, 9])) == 0, 'plain fg is empty')
  call expect(len(reset_seq(MODE_PLAIN)) == 0, 'plain reset is empty')

  ! Density ramp ends.
  call expect(density_char(0.0) == ' ', 'density low')
  call expect(density_char(1.0) == '@', 'density high')

  if (failures > 0) then
    write(*, '(a,i0,a)') 'swirltran checks: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'swirltran checks: all passed'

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
