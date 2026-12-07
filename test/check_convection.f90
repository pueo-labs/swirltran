!> Wave 4 dry convection validation suite (issues #12 & #26).
!>
!> Verifies:
!>   1. Pure conduction equilibrium T = 1 - z (zero motion, Nu = 1.0000).
!>   2. Exact discrete MAC onset Ra_c^h arithmetic table (issue #26) and
!>      nonlinear solver growth/decay rate vs discrete linear theory + bisection.
!>   3. Supercritical Shraiman-Siggia Nusselt budgets (Nu_wall, Nu_flux, Nu_diss)
!>      agreeing tightly and tightening on grid refinement.
!>   4. --preset thermal showcase determinism and divergence gate.
program check_convection
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_advect, only: ADV_MACCORMACK
  use swirltran_convect, only: convect_sim_t, convect_diag_t, convect_init, &
       convect_destroy, convect_init_eigenmode, convect_init_thermal_preset, &
       convect_step, convect_diagnostics, convect_checksum, &
       discrete_mac_rac, discrete_mac_sigma
  implicit none

  integer :: failures

  failures = 0

  call test_conduction_equilibrium()
  call test_discrete_onset_oracle()
  call test_shraiman_siggia_budgets()
  call test_shear_dissipation_oracle()
  call test_thermal_preset_determinism()

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_convection: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_convection: all passed'

contains

  subroutine test_conduction_equilibrium()
    type(convect_sim_t) :: sim
    type(convect_diag_t) :: d
    type(status_t) :: st
    integer :: step

    call convect_init(sim, 32, 20, 500.0_dp, 0.7_dp, 0.01_sp, ADV_MACCORMACK, st)
    call expect(status_is_ok(st), 'convect_init conduction')
    do step = 1, 20
      call convect_step(sim)
    end do
    d = convect_diagnostics(sim)
    call expect(d%max_w == 0.0_dp, 'pure conduction stays motionless')
    call expect(abs(d%nu_wall - 1.0_dp) <= 1.0e-5_dp .and. &
                abs(d%nu_flux - 1.0_dp) <= 1.0e-5_dp .and. &
                abs(d%nu_diss - 1.0_dp) <= 1.0e-5_dp, &
                'pure conduction gives Nu_wall = Nu_flux = Nu_diss = 1.0')
    call expect(abs(d%mean_temp - 0.5_dp) <= 1.0e-5_dp, 'pure conduction mean T = 0.5')
    call convect_destroy(sim)
  end subroutine test_conduction_equilibrium

  subroutine test_discrete_onset_oracle()
    real(dp), parameter :: W_BOX = 5.0_dp / 3.0_dp, PR = 0.7_dp
    real(dp) :: rac24, rac48, rac96, sig_sub, sig_sup, sig_th_sub, sig_th_sup
    real(dp) :: ra_lo, ra_hi, ra_mid, sig_mid, rel_bisect
    integer :: iter

    ! 1. Verify exact discrete MAC Ra_c^h values match issue #26 arithmetic table.
    rac24 = discrete_mac_rac(24, W_BOX, 1)
    rac48 = discrete_mac_rac(48, W_BOX, 1)
    rac96 = discrete_mac_rac(96, W_BOX, 1)
    call expect(abs(rac24 - 681.4804_dp) < 1.0e-3_dp, 'Ra_c^h(ny=24) == 681.4804')
    call expect(abs(rac48 - 680.8452_dp) < 1.0e-3_dp, 'Ra_c^h(ny=48) == 680.8452')
    call expect(abs(rac96 - 680.6869_dp) < 1.0e-3_dp, 'Ra_c^h(ny=96) == 680.6869')

    ! 2. Nonlinear MAC solver growth rate at 0.9*Ra_c^h (decays) and 1.1*Ra_c^h (grows).
    sig_th_sub = discrete_mac_sigma(0.9_dp * rac24, PR, 24, W_BOX, 1)
    sig_th_sup = discrete_mac_sigma(1.1_dp * rac24, PR, 24, W_BOX, 1)
    sig_sub = measure_growth_rate(40, 24, 0.9_dp * rac24, PR)
    sig_sup = measure_growth_rate(40, 24, 1.1_dp * rac24, PR)

    write(output_unit, '(a,f8.4,a,f8.4,a,f8.4,a,f8.4)') &
         '[onset 40x24] sub: got=', sig_sub, ' th=', sig_th_sub, &
         ' | sup: got=', sig_sup, ' th=', sig_th_sup
    call expect(sig_sub < 0.0_dp, 'perturbation decays below Ra_c^h')
    call expect(sig_sup > 0.0_dp, 'perturbation grows above Ra_c^h')
    call expect(abs(sig_sub - sig_th_sub) / abs(sig_th_sub) <= 0.05_dp, &
         'subcritical growth rate matches discrete MAC theory within 5%')
    call expect(abs(sig_sup - sig_th_sup) / abs(sig_th_sup) <= 0.05_dp, &
         'supercritical growth rate matches discrete MAC theory within 5%')

    ! 3. Bisect Ra for sigma = 0 against exact discrete Ra_c^h (issue #26).
    ra_lo = 0.96_dp * rac24
    ra_hi = 1.04_dp * rac24
    do iter = 1, 9
      ra_mid = 0.5_dp * (ra_lo + ra_hi)
      sig_mid = measure_growth_rate(40, 24, ra_mid, PR)
      if (sig_mid < 0.0_dp) then
        ra_lo = ra_mid
      else
        ra_hi = ra_mid
      end if
    end do
    ra_mid = 0.5_dp * (ra_lo + ra_hi)
    rel_bisect = abs(ra_mid - rac24) / rac24
    write(output_unit, '(a,f9.4,a,f9.4,a,es9.2)') &
         '[onset bisect 40x24] Ra_bisect=', ra_mid, ' Ra_c^h=', rac24, &
         ' rel_err=', rel_bisect
    call expect(rel_bisect <= 0.005_dp, 'bisected onset matches exact Ra_c^h within 0.5%')
  end subroutine test_discrete_onset_oracle

  function measure_growth_rate(nx, ny, ra, pr) result(sig_diff)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: ra, pr
    real(dp) :: sig_diff, w1, w2, dt_ff, t_span
    type(convect_sim_t) :: sim
    type(convect_diag_t) :: d
    type(status_t) :: st
    integer :: step

    dt_ff = 0.02_dp
    call convect_init(sim, nx, ny, ra, pr, real(dt_ff, sp), ADV_MACCORMACK, st)
    call convect_init_eigenmode(sim, 1.0e-5_dp, 1)
    ! Short transient settle, then measure log(max|w|) growth over 60 steps.
    do step = 1, 20
      call convect_step(sim)
    end do
    d = convect_diagnostics(sim)
    w1 = max(d%max_w, 1.0e-30_dp)
    do step = 1, 60
      call convect_step(sim)
    end do
    d = convect_diagnostics(sim)
    w2 = max(d%max_w, 1.0e-30_dp)
    t_span = 60.0_dp * dt_ff
    ! Convert free-fall growth rate back to diffusive units kappa/d^2.
    sig_diff = (log(w2 / w1) / t_span) * sqrt(ra * pr)
    call convect_destroy(sim)
  end function measure_growth_rate

  subroutine test_shraiman_siggia_budgets()
    type(convect_sim_t) :: sim
    type(convect_diag_t) :: d_coarse, d_fine
    type(status_t) :: st
    integer :: step
    real(dp), parameter :: RA_NL = 4000.0_dp, PR_NL = 0.7_dp

    ! Coarse grid 30x18 (18 free-fall times to steady nonlinear convection)
    call convect_init(sim, 30, 18, RA_NL, PR_NL, 0.03_sp, ADV_MACCORMACK, st)
    call convect_init_eigenmode(sim, 0.15_dp, 1)
    do step = 1, 600
      call convect_step(sim)
    end do
    d_coarse = convect_diagnostics(sim)
    call convect_destroy(sim)

    ! Refined grid 50x30 (18 free-fall times)
    call convect_init(sim, 50, 30, RA_NL, PR_NL, 0.025_sp, ADV_MACCORMACK, st)
    call convect_init_eigenmode(sim, 0.15_dp, 1)
    do step = 1, 720
      call convect_step(sim)
    end do
    d_fine = convect_diagnostics(sim)
    call convect_destroy(sim)

    write(output_unit, '(a,3f7.3,a,f6.3)') &
         '[budget 30x18 Ra=4000] Nu(wall,flux,diss)=', &
         d_coarse%nu_wall, d_coarse%nu_flux, d_coarse%nu_diss, ' spread=', d_coarse%nu_spread
    write(output_unit, '(a,3f7.3,a,f6.3)') &
         '[budget 50x30 Ra=4000] Nu(wall,flux,diss)=', &
         d_fine%nu_wall, d_fine%nu_flux, d_fine%nu_diss, ' spread=', d_fine%nu_spread

    call expect(d_fine%nu_wall > 1.5_dp .and. d_fine%nu_flux > 1.5_dp, &
         'supercritical Ra=4000 develops strong convective Nusselt > 1.5')
    call expect(d_fine%nu_spread / d_fine%nu_wall <= 0.10_dp, &
         'three Nusselt estimates agree within 10% at 50x30')
    call expect(d_fine%nu_spread < d_coarse%nu_spread, &
         'Nusselt budget spread shrinks under grid refinement')
    call expect(d_fine%div_sf <= 1.0e-5_dp, 'nonlinear convection div_sf <= 1e-5')
  end subroutine test_shraiman_siggia_budgets

  !> Wave 12 exact analytical shear viscous dissipation oracle:
  !> linear Couette profile u(z) = z, v = 0 -> du/dz = 1 -> eps_u = nu * 1.0.
  subroutine test_shear_dissipation_oracle()
    type(convect_sim_t) :: sim
    type(convect_diag_t) :: d
    type(status_t) :: st
    integer :: i, j, nx, ny
    real(sp) :: z_c, expected_eps

    nx = 16; ny = 16
    call convect_init(sim, nx, ny, 4000.0_dp, 0.7_dp, 0.01_sp, ADV_MACCORMACK, st)
    call expect(status_is_ok(st), 'init shear dissipation oracle')
    sim%grid%v = 0.0_sp
    do j = 1, ny
      z_c = (real(j, sp) - 0.5_sp) / real(ny, sp)
      do i = 0, nx
        sim%grid%u(i, j) = z_c
      end do
    end do
    d = convect_diagnostics(sim)
    expected_eps = sim%nu
    call expect(abs(d%eps_u - real(expected_eps, dp)) / max(1.0e-12_dp, real(expected_eps, dp)) < 1.0e-5_dp, &
         'linear shear u=z matches exact viscous dissipation eps_u = nu (regression for 4x bug)')
    call convect_destroy(sim)
  end subroutine test_shear_dissipation_oracle

  subroutine test_thermal_preset_determinism()
    type(convect_sim_t) :: s1, s2
    type(convect_diag_t) :: d
    type(status_t) :: st
    integer :: step

    call convect_init(s1, 48, 32, 8.0e4_dp, 0.7_dp, 0.02_sp, ADV_MACCORMACK, st, seed=42_i64)
    call convect_init(s2, 48, 32, 8.0e4_dp, 0.7_dp, 0.02_sp, ADV_MACCORMACK, st, seed=42_i64)
    call convect_init_thermal_preset(s1, 42_i64)
    call convect_init_thermal_preset(s2, 42_i64)
    do step = 1, 25
      call convect_step(s1)
      call convect_step(s2)
    end do
    d = convect_diagnostics(s1)
    call expect(convect_checksum(s1) == convect_checksum(s2), &
         'thermal preset is bitwise deterministic')
    call expect(d%div_sf <= 1.0e-5_dp, 'thermal preset div_sf <= 1e-5')
    call convect_destroy(s1)
    call convect_destroy(s2)
  end subroutine test_thermal_preset_determinism

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_convection
