!> Suite #50: Multi-solver observed-order convergence table and perturbation
!> noise-floor receipt verification (issue #120).
program check_order
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use swirltran_kinds, only: dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_order, only: ORDER_NUM_FAMILIES, order_row_t, order_family_name, &
       order_run_family, order_run_all, noise_floor_check_dp
  implicit none

  type(order_row_t) :: rows(ORDER_NUM_FAMILIES), bad_row
  type(status_t) :: st
  integer :: failures, n_out, k
  real(dp) :: ref_v(8), pert_v(8), ok_cand(8), bad_cand(8), sp_v, cd_v
  logical :: nf_ok

  failures = 0

  ! 1. Reject unknown family name cleanly.
  call order_run_family('nonexistent_solver', bad_row, st)
  call expect(.not. status_is_ok(st), 'order_run_family rejects unknown solver family')

  ! 2. Run all 12 registered solver families and assert every convergence gate passes.
  call order_run_all(rows, n_out, st)
  call expect(status_is_ok(st) .and. n_out == ORDER_NUM_FAMILIES, &
       'order_run_all executes all 12 registered solver families')
  do k = 1, n_out
    write(output_unit, '(a,a14,a,f6.3,a,f5.2,a,es9.2,a,a)') &
         '[order] ', rows(k)%family, ' ratio=', rows(k)%ratio_last, &
         ' p=', rows(k)%obs_order, ' fine_L1=', rows(k)%l1_err(rows(k)%n_res), &
         ' ', merge('PASS', 'FAIL', rows(k)%passed)
    call expect(rows(k)%passed, 'observed order passes for family: ' // trim(rows(k)%family))
    call expect(trim(order_family_name(k)) == trim(rows(k)%family), &
         'order_family_name matches row family: ' // trim(rows(k)%family))
  end do

  ! 3. SpeedyWeather-style noise-floor receipt positive & negative controls.
  do k = 1, 8
    ref_v(k)    = 1.0_dp + 0.1_dp * real(k, dp)
    pert_v(k)   = ref_v(k) + 1.0e-7_dp * real((-1)**k, dp)
    ok_cand(k)  = ref_v(k) + 0.5e-7_dp * real((-1)**(k + 1), dp)
    bad_cand(k) = ref_v(k) + 1.0e-5_dp
  end do
  call noise_floor_check_dp(ref_v, pert_v, ok_cand, 8, sp_v, cd_v, nf_ok)
  call expect(nf_ok .and. cd_v <= sp_v, 'noise_floor_check_dp passes candidate inside perturbation spread')
  call noise_floor_check_dp(ref_v, pert_v, bad_cand, 8, sp_v, cd_v, nf_ok)
  call expect((.not. nf_ok) .and. cd_v > 2.0_dp * sp_v, &
       'noise_floor_check_dp rejects candidate exceeding perturbation spread')
  call noise_floor_check_dp(ref_v, ref_v, ref_v, 8, sp_v, cd_v, nf_ok)
  call expect(nf_ok .and. cd_v == 0.0_dp, 'noise_floor_check_dp accepts bitwise-exact candidate')

  if (failures > 0) then
    write(error_unit, '(a,i0,a)') 'check_order: ', failures, ' failed'
    error stop 1
  end if
  write(output_unit, '(a,i0,a)') 'check_order: all passed (', n_out, ' families verified)'

contains

  subroutine expect(cond, msg)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    if (.not. cond) then
      failures = failures + 1
      write(error_unit, '(a,a)') 'FAIL: ', msg
    end if
  end subroutine expect

end program check_order
