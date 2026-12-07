!> Plain, screen-reader-friendly append-only text reporter (issue #5).
!>
!> Emits zero ANSI escape codes, zero cursor addressing, and zero braille-dot
!> graphics. Produces short, rule-based sentences from fixed templates over
!> field diagnostics.
module swirltran_plain
  use swirltran_kinds, only: sp, dp
  implicit none
  private

  public :: plain_field_sentence, plain_write_sentence

contains

  !> Build one append-only diagnostic sentence from fixed rule-based templates.
  pure subroutine plain_field_sentence(step, field, nx, ny, line)
    integer, intent(in) :: step, nx, ny
    real(sp), intent(in) :: field(nx, ny)
    character(len=*), intent(out) :: line
    real(dp) :: mean_v, max_v, active_pct, m_clamped, p_clamped
    integer :: i, j, active_cnt, ntot

    mean_v = 0.0_dp
    max_v = 0.0_dp
    active_cnt = 0
    ntot = nx * ny
    do j = 1, ny
      do i = 1, nx
        mean_v = mean_v + real(field(i, j), dp)
        if (real(field(i, j), dp) > max_v) max_v = real(field(i, j), dp)
        if (field(i, j) > 0.25_sp) active_cnt = active_cnt + 1
      end do
    end do
    if (ntot > 0) then
      mean_v = mean_v / real(ntot, dp)
      active_pct = 100.0_dp * real(active_cnt, dp) / real(ntot, dp)
    else
      active_pct = 0.0_dp
    end if
    m_clamped = max(-99.99_dp, min(999.99_dp, mean_v))
    p_clamped = max(-99.99_dp, min(999.99_dp, max_v))

    line = ''
    if (max_v < 0.20_dp) then
      write(line, '(a,i0,a,f6.2,a,f6.2,a)') &
           'Step ', step, ': field calm, mean ', m_clamped, ', peak ', p_clamped, '.'
    else if (max_v < 0.70_dp) then
      write(line, '(a,i0,a,i0,a,f6.2,a,f6.2,a)') &
           'Step ', step, ': moderate activity across ', nint(active_pct), &
           '% of grid, mean ', m_clamped, ', peak ', p_clamped, '.'
    else
      write(line, '(a,i0,a,f6.2,a,i0,a,f6.2,a)') &
           'Step ', step, ': strong plume peak ', p_clamped, ', active across ', &
           nint(active_pct), '% of grid, mean ', m_clamped, '.'
    end if
  end subroutine plain_field_sentence

  !> Write one append-only plain sentence to unit_no.
  subroutine plain_write_sentence(unit_no, step, field, nx, ny)
    integer, intent(in) :: unit_no, step, nx, ny
    real(sp), intent(in) :: field(nx, ny)
    character(len=160) :: line

    call plain_field_sentence(step, field, nx, ny, line)
    write(unit_no, '(a)') trim(line)
    flush(unit_no)
  end subroutine plain_write_sentence

end module swirltran_plain
