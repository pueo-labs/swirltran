!> swirltran test pattern: proves the build and shows the phosphor ramps.
program swirltran_main
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_ansi
  implicit none

  integer, parameter :: cells = 40
  integer :: mode

  mode = detect_color_mode()

  write(output_unit, '(a)') ''
  write(output_unit, '(a)') '  swirltran 0.0.1  -  early idea, test pattern only'
  write(output_unit, '(a)') '  > be me'
  write(output_unit, '(a)') '  > simulating weather since 1957'
  write(output_unit, '(a)') ''
  call ramp_row('green', PHOSPHOR_GREEN)
  call ramp_row('amber', PHOSPHOR_AMBER)
  write(output_unit, '(a)') ''
  select case (mode)
  case (MODE_TRUE)
    write(output_unit, '(a)') '  color: 24-bit'
  case (MODE_256)
    write(output_unit, '(a)') '  color: 256'
  case default
    write(output_unit, '(a)') '  color: off (plain density ramp; set COLORTERM=truecolor to light it up)'
  end select
  write(output_unit, '(a)') ''

contains

  subroutine ramp_row(label, phosphor)
    character(len=*), intent(in) :: label
    integer, intent(in) :: phosphor
    character(len=:), allocatable :: line
    integer :: i
    real :: level

    line = '  ' // label // '  '
    do i = 1, cells
      level = real(i - 1) / real(cells - 1)
      if (mode == MODE_PLAIN) then
        line = line // density_char(level)
      else
        line = line // bg_seq(mode, phosphor_rgb(phosphor, level)) // ' ' // reset_seq(mode)
      end if
    end do
    write(output_unit, '(a)') line
  end subroutine ramp_row

end program swirltran_main
