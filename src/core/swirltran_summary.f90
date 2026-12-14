!> 1957-heritage plain-text 80-column run summary (docs/heritage.md).
!>
!> Prints scenario, grid, step count, compiler metadata, divergence, dye
!> drift, kinetic energy, enstrophy, raw-bit checksum, timing, and PASS/FAIL
!> verdict with zero ANSI escape codes.
module swirltran_summary
  use, intrinsic :: iso_fortran_env, only: compiler_version, compiler_options
  use swirltran_kinds, only: dp, i64
  use swirltran_analysis, only: json_escape_ascii
  implicit none
  private

  public :: run_summary_t, write_run_summary

  type :: run_summary_t
    character(len=64) :: scenario = 'smoke'
    character(len=32) :: advection = 'maccormack'
    character(len=32) :: pressure = 'exact_dct'
    integer :: nx = 0
    integer :: ny = 0
    integer :: steps = 0
    real(dp) :: max_div_sf = 0.0_dp
    real(dp) :: dye_drift_signed = 0.0_dp
    real(dp) :: dye_drift_max = 0.0_dp
    real(dp) :: ke = 0.0_dp
    real(dp) :: enstrophy = 0.0_dp
    real(dp) :: nu_phys = 0.0_dp
    real(dp) :: nu_num = 0.0_dp
    integer(i64) :: checksum = 0_i64
    real(dp) :: wall_ms = 0.0_dp
    logical :: passed = .true.
  end type run_summary_t

contains

  !> Emit a clean 80-column plain-text run summary (or strict JSON when as_json=.true.).
  subroutine write_run_summary(unit_no, s, as_json)
    integer, intent(in) :: unit_no
    type(run_summary_t), intent(in) :: s
    logical, intent(in), optional :: as_json
    character(len=16) :: hex_ck
    real(dp) :: ms_per_step
    logical :: want_json

    write(hex_ck, '(z8.8)') s%checksum
    if (s%steps > 0) then
      ms_per_step = s%wall_ms / real(s%steps, dp)
    else
      ms_per_step = 0.0_dp
    end if
    want_json = .false.
    if (present(as_json)) want_json = as_json
    if (want_json) then
      write(unit_no, '(a,a,a,i0,a,i0,a,i0,a,a,a,a,a,es14.6,a,es14.6,a,es14.6,a,' // &
           'es14.6,a,es14.6,a,a,a,f12.3,a,a,a)') &
           '{"scenario":"', json_escape_ascii(s%scenario), '","nx":', s%nx, ',"ny":', s%ny, &
           ',"steps":', s%steps, ',"advection":"', json_escape_ascii(s%advection), &
           '","pressure":"', json_escape_ascii(s%pressure), '","div_sf":', s%max_div_sf, &
           ',"dye_drift_signed":', s%dye_drift_signed, ',"dye_drift_max":', s%dye_drift_max, &
           ',"ke":', s%ke, ',"enstrophy":', s%enstrophy, ',"checksum":"0x', trim(hex_ck), &
           '","wall_ms":', s%wall_ms, ',"passed":', merge('true ', 'false', s%passed), '}'
      return
    end if

    write(unit_no, '(a)') '========================================================================'
    write(unit_no, '(a)') 'SWIRLTRAN RUN SUMMARY'
    write(unit_no, '(a)') '------------------------------------------------------------------------'
    write(unit_no, '(a,a,a,i0,a,i0,a,i0)') &
         'scenario:  ', trim(s%scenario), '   grid: ', s%nx, 'x', s%ny, &
         '   steps: ', s%steps
    write(unit_no, '(a,a,a,a)') &
         'advection: ', trim(s%advection), '   pressure: ', trim(s%pressure)
    write(unit_no, '(a,es10.3,a,es10.3,a,es10.3)') &
         'div_sf:    ', s%max_div_sf, '   dye_drift(signed/max): ', &
         s%dye_drift_signed, ' / ', s%dye_drift_max
    write(unit_no, '(a,es10.3,a,es10.3)') &
         'ke:        ', s%ke, '   enstrophy: ', s%enstrophy
    write(unit_no, '(a,es10.3,a,es10.3)') &
         'nu_phys:   ', s%nu_phys, '   nu_num:    ', s%nu_num
    write(unit_no, '(a,a,a,f10.2,a,f9.3,a)') &
         'checksum:  0x', trim(hex_ck), '   wall: ', s%wall_ms, &
         ' ms (', ms_per_step, ' ms/step)'
    write(unit_no, '(a,a)') 'compiler:  ', compiler_version()
    write(unit_no, '(a,a)') 'options:   ', compiler_options()
    if (s%passed) then
      write(unit_no, '(a)') 'verdict:   PASS'
    else
      write(unit_no, '(a)') 'verdict:   FAIL'
    end if
    write(unit_no, '(a)') '========================================================================'
  end subroutine write_run_summary

end module swirltran_summary
