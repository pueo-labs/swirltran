!> Plain, screen-reader-friendly append-only text reporter (issue #5).
!>
!> Emits zero ANSI escape codes, zero cursor addressing, and zero braille-dot
!> graphics. Produces short, rule-based sentences from fixed templates over
!> field diagnostics.
module swirltran_plain
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  implicit none
  private

  public :: plain_field_sentence, plain_write_sentence

contains

  !> Build one append-only diagnostic sentence from fixed rule-based templates.
  pure subroutine plain_field_sentence(step, field, nx, ny, line, label)
    integer, intent(in) :: step, nx, ny
    real(sp), intent(in) :: field(nx, ny)
    character(len=*), intent(out) :: line
    character(len=*), intent(in), optional :: label
    character(len=160) :: buf
    character(len=32) :: tag
    real(dp) :: mean_v, max_v, active_pct, m_clamped, p_clamped, vf
    integer :: i, j, ios
    integer(i64) :: active_cnt, ntot

    tag = 'field'
    if (present(label)) then
      if (len_trim(label) > 0) tag = adjustl(label)
    end if
    mean_v = 0.0_dp
    max_v = 0.0_dp
    active_cnt = 0_i64
    ntot = 0_i64
    do j = 1, ny
      do i = 1, nx
        if (ieee_is_finite(field(i, j))) then
          vf = real(field(i, j), dp)
          ntot = ntot + 1_i64
          mean_v = mean_v + vf
          if (vf > max_v) max_v = vf
          if (vf > 0.25_dp) active_cnt = active_cnt + 1_i64
        end if
      end do
    end do
    if (ntot > 0_i64) then
      mean_v = mean_v / real(ntot, dp)
      active_pct = 100.0_dp * real(active_cnt, dp) / real(ntot, dp)
    else
      active_pct = 0.0_dp
    end if
    m_clamped = max(-99.99_dp, min(999.99_dp, mean_v))
    p_clamped = max(-99.99_dp, min(999.99_dp, max_v))

    buf = ''
    if (max_v < 0.20_dp) then
      write(buf, '(a,i0,a,a,a,f6.2,a,f6.2,a)', iostat=ios) &
           'Step ', step, ': ', trim(tag), ' calm, mean ', m_clamped, ', peak ', p_clamped, '.'
    else if (max_v < 0.70_dp) then
      write(buf, '(a,i0,a,a,a,i0,a,f6.2,a,f6.2,a)', iostat=ios) &
           'Step ', step, ': ', trim(tag), ' moderate across ', nint(active_pct), &
           '% of grid, mean ', m_clamped, ', peak ', p_clamped, '.'
    else
      write(buf, '(a,i0,a,a,a,f6.2,a,i0,a,f6.2,a)', iostat=ios) &
           'Step ', step, ': strong ', trim(tag), ' peak ', p_clamped, ', active across ', &
           nint(active_pct), '% of grid, mean ', m_clamped, '.'
    end if
    line = buf
  end subroutine plain_field_sentence

  !> Write one append-only plain sentence to unit_no.
  subroutine plain_write_sentence(unit_no, step, field, nx, ny, label)
    integer, intent(in) :: unit_no, step, nx, ny
    real(sp), intent(in) :: field(nx, ny)
    character(len=*), intent(in), optional :: label
    character(len=160) :: line
    integer :: ios

    call plain_field_sentence(step, field, nx, ny, line, label)
    write(unit_no, '(a)', iostat=ios) trim(line)
    if (ios == 0) flush(unit_no, iostat=ios)
  end subroutine plain_write_sentence

end module swirltran_plain
