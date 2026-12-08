!> Wave 19 verification suite for wind-driven ocean double-gyre & western boundary
!> current solver (Stommel 1948 analytical exact solution + westward intensification
!> + beta-sign reversal + nonlinear double-gyre determinism).
program check_gyre
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_reduce, only: pairwise_sum2d_dp
  use swirltran_gyre, only: gyre_sim_t, gyre_diag_t, GYRE_FORCING_STOMMEL, &
       GYRE_FORCING_DOUBLE, gyre_init, gyre_destroy, gyre_step, &
       gyre_init_stommel_oracle, gyre_init_double_gyre, gyre_stommel_exact_psi, &
       gyre_diagnostics, gyre_checksum
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures

  failures = 0
  call test_stommel_1948_exact_solution()
  call test_beta_sign_reversal()
  call test_double_gyre_determinism()
  call test_double_gyre_production_stability()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_gyre: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_gyre: ', failures, ' failed'
    error stop 1
  end if

contains

  !> Verify steady linear single-gyre convergence against Stommel's (1948)
  !> closed-form analytical solution for western boundary intensification.
  subroutine test_stommel_1948_exact_solution()
    type(gyre_sim_t) :: sim
    type(gyre_diag_t) :: dg
    type(status_t) :: st
    real(dp), allocatable :: psi_ref(:, :)
    real(dp) :: err_l2, nrm_ref, rel_l2
    integer :: step

    ! beta = 10, r = 1.5 -> Stommel boundary layer delta_S = r/beta = 0.15 (~5% of Lx=pi),
    ! well-resolved on 48x48 (h = 0.064) with dramatic western intensification (> 4x).
    call gyre_init(sim, 48, 48, PI_DP, 10.0_dp, 1.5_dp, 0.0_dp, 2.0_dp, 0.025_dp, st, &
         forcing_kind=GYRE_FORCING_STOMMEL, nonlinear=.false.)
    call expect(status_is_ok(st), 'gyre_init succeeds for Stommel 1948 oracle')
    if (.not. status_is_ok(st)) return

    call gyre_init_stommel_oracle(sim)
    do step = 1, 320
      call gyre_step(sim)
    end do

    allocate(psi_ref(48, 48))
    call gyre_stommel_exact_psi(sim, psi_ref)
    err_l2 = sqrt(pairwise_sum2d_dp((sim%psi - psi_ref)**2))
    nrm_ref = max(1.0e-30_dp, sqrt(pairwise_sum2d_dp(psi_ref**2)))
    rel_l2 = err_l2 / nrm_ref

    call gyre_diagnostics(sim, dg)
    write(output_unit, '(a,es10.3,a,f6.2,a,f6.3,a,f6.3)') &
         '[Stommel 1948 48x48] rel_L2=', rel_l2, &
         '  west/east_v=', dg%west_east_ratio, &
         '  v_west=', dg%max_v_west, '  v_east=', dg%max_v_east

    call expect(rel_l2 <= 2.5e-2_dp, 'linear Stommel steady state matches 1948 analytical psi <= 2.5% L2')
    call expect(dg%west_east_ratio >= 4.0_dp, 'Stommel beta > 0 drives strong western boundary intensification (>= 4x)')

    deallocate(psi_ref)
    call gyre_destroy(sim)
  end subroutine test_stommel_1948_exact_solution

  !> Flipping beta -> -beta must mirror the boundary current cleanly to the eastern coast.
  subroutine test_beta_sign_reversal()
    type(gyre_sim_t) :: sim
    type(gyre_diag_t) :: dg
    type(status_t) :: st
    integer :: step

    call gyre_init(sim, 32, 32, PI_DP, -10.0_dp, 1.5_dp, 0.0_dp, 2.0_dp, 0.025_dp, st, &
         forcing_kind=GYRE_FORCING_STOMMEL, nonlinear=.false.)
    call expect(status_is_ok(st), 'gyre_init succeeds for negative-beta reversal check')
    if (.not. status_is_ok(st)) return
    call gyre_init_stommel_oracle(sim)
    do step = 1, 240
      call gyre_step(sim)
    end do
    call gyre_diagnostics(sim, dg)
    write(output_unit, '(a,f6.3,a,f6.3,a,f6.3)') &
         '[Stommel beta < 0] v_west=', dg%max_v_west, '  v_east=', dg%max_v_east, &
         '  west/east=', dg%west_east_ratio
    call expect(dg%max_v_east > 3.5_dp * dg%max_v_west, &
         'negative beta flips boundary current cleanly to the eastern coast')
    call gyre_destroy(sim)
  end subroutine test_beta_sign_reversal

  !> Nonlinear double-gyre Gulf Stream spin-up is bit-exact and western-intensified.
  subroutine test_double_gyre_determinism()
    type(gyre_sim_t) :: a, b
    type(gyre_diag_t) :: dg
    type(status_t) :: st
    integer(i64) :: ca, cb
    integer :: step

    call gyre_init(a, 48, 32, PI_DP, 16.0_dp, 0.30_dp, 2.5e-3_dp, 6.0_dp, 0.01_dp, st, &
         forcing_kind=GYRE_FORCING_DOUBLE, nonlinear=.true.)
    call gyre_init(b, 48, 32, PI_DP, 16.0_dp, 0.30_dp, 2.5e-3_dp, 6.0_dp, 0.01_dp, st, &
         forcing_kind=GYRE_FORCING_DOUBLE, nonlinear=.true.)
    call expect(status_is_ok(st), 'gyre_init succeeds for nonlinear double-gyre')
    call gyre_init_double_gyre(a)
    call gyre_init_double_gyre(b)
    do step = 1, 60
      call gyre_step(a)
      call gyre_step(b)
    end do
    ca = gyre_checksum(a)
    cb = gyre_checksum(b)
    call gyre_diagnostics(a, dg)
    call expect(ca == cb, 'nonlinear double-gyre checksum is bit-exact across runs')
    call expect(dg%ke > 0.01_dp .and. dg%west_east_ratio > 1.5_dp, &
         'nonlinear double-gyre spins up energetic western boundary jet')
    call gyre_destroy(a)
    call gyre_destroy(b)
  end subroutine test_double_gyre_determinism

  !> Production meandering Gulf Stream double-gyre parameters remain finite and
  !> western-intensified across sustained nonlinear spin-up.
  subroutine test_double_gyre_production_stability()
    type(gyre_sim_t) :: sim
    type(gyre_diag_t) :: dg
    type(status_t) :: st
    integer :: step

    call gyre_init(sim, 96, 64, PI_DP, 18.0_dp, 0.18_dp, 2.0e-3_dp, 11.0_dp, 0.004_dp, st, &
         forcing_kind=GYRE_FORCING_DOUBLE, nonlinear=.true.)
    call expect(status_is_ok(st), 'gyre_init succeeds for production nonlinear double-gyre')
    if (.not. status_is_ok(st)) return
    call gyre_init_double_gyre(sim)
    do step = 1, 260
      call gyre_step(sim)
    end do
    call gyre_diagnostics(sim, dg)
    call expect(all(ieee_is_finite(sim%zeta)) .and. all(ieee_is_finite(sim%psi)), &
         'production double-gyre remains strictly finite over 260 nonlinear steps')
    call expect(dg%ke > 0.05_dp .and. dg%ke < 500.0_dp .and. dg%west_east_ratio > 2.0_dp, &
         'production double-gyre sustains bounded energetic western boundary jet')
    call gyre_destroy(sim)
  end subroutine test_double_gyre_production_stability

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_gyre
