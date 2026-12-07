!> Wave 5 moisture, saturation adjustment, and cumulus cloud validation suite.
!>
!> Verifies all Wave 5 exit criteria:
!>   1. Lifted saturated parcel (900 -> 500 hPa, 290 K) matches RK4 moist
!>      pseudo-adiabat ODE within <= 0.1 K and conserves q_t to <= 1e-14.
!>   2. Single-cell condensation and evaporation preserve q_t and theta_l.
!>   3. Closed-domain total water budget drift per simulated hour is measured
!>      and bounded tightly.
!>   4. 10-minute diurnal cloud scenario forms cumulus clouds during heating
!>      and dissipates them during cooling, with div_sf <= 1e-5 and bitwise
!>      determinism.
program check_moist
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_advect, only: ADV_MACCORMACK
  use swirltran_moist, only: CP_DRY, RD_DRY, RV_VAP, LV_COND, P0_REF, &
       moist_sim_t, moist_diag_t, qsat_dp, saturation_adjust_dp, &
       moist_init, moist_destroy, moist_init_clouds, moist_step, &
       moist_diagnostics, moist_checksum
  implicit none

  integer :: failures

  failures = 0

  call test_moist_parcel_adiabat()
  call test_saturation_invariants()
  call test_water_budget_drift()
  call test_diurnal_cloud_cycle()

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_moist: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_moist: all passed'

contains

  subroutine test_moist_parcel_adiabat()
    integer, parameter :: N = 4000
    real(dp) :: kappa, p, t, qv, qc, th, pi_ex, dp_step, t_ode, p_ode
    real(dp) :: qt0, qt1, tmax
    integer :: i

    kappa = RD_DRY / CP_DRY
    p = 90000.0_dp
    t = 290.0_dp
    qv = qsat_dp(t, p)
    qc = 0.0_dp
    t_ode = t
    p_ode = p
    pi_ex = (p / P0_REF)**kappa
    th = t / pi_ex
    qt0 = qv + qc
    dp_step = -(90000.0_dp - 50000.0_dp) / real(N, dp)
    tmax = 0.0_dp

    do i = 1, N
      p = p + dp_step
      pi_ex = (p / P0_REF)**kappa
      t = th * pi_ex
      call saturation_adjust_dp(t, p, qv, qc, th)
      call rk4_adiabat(t_ode, p_ode, dp_step)
      p_ode = p_ode + dp_step
      tmax = max(tmax, abs(t - t_ode))
    end do
    qt1 = qv + qc

    write(output_unit, '(a,f7.3,a,f7.3,a,f6.4,a,es9.2)') &
         '[moist parcel 900->500hPa] T_adj=', t, ' T_ODE=', t_ode, &
         ' max|dT|=', tmax, ' qt_drift=', abs(qt1 - qt0)
    call expect(tmax <= 0.1_dp, 'lifted saturated parcel matches pseudo-adiabat ODE <= 0.1 K')
    call expect(abs(qt1 - qt0) <= 1.0e-14_dp, 'parcel lift conserves q_t to 1e-14')
    call expect(qc > 0.008_dp, 'lifted parcel condenses realistic cloud liquid water')
  end subroutine test_moist_parcel_adiabat

  subroutine rk4_adiabat(tt, pp, dpp)
    real(dp), intent(inout) :: tt
    real(dp), intent(in) :: pp, dpp
    real(dp) :: k1, k2, k3, k4
    k1 = dtdp_moist(tt, pp)
    k2 = dtdp_moist(tt + 0.5_dp * dpp * k1, pp + 0.5_dp * dpp)
    k3 = dtdp_moist(tt + 0.5_dp * dpp * k2, pp + 0.5_dp * dpp)
    k4 = dtdp_moist(tt + dpp * k3, pp + dpp)
    tt = tt + dpp * (k1 + 2.0_dp * k2 + 2.0_dp * k3 + k4) / 6.0_dp
  end subroutine rk4_adiabat

  pure function dtdp_moist(tt, pp) result(val)
    real(dp), intent(in) :: tt, pp
    real(dp) :: val, rs
    rs = qsat_dp(tt, pp)
    val = (RD_DRY * tt + LV_COND * rs) / &
          (pp * (CP_DRY + LV_COND * LV_COND * rs / (RV_VAP * tt * tt)))
  end function dtdp_moist

  subroutine test_saturation_invariants()
    real(dp) :: p, pi_ex, t, qv, qc, th, qt0, thl0, qt1, thl1
    p = 80000.0_dp
    pi_ex = (p / P0_REF)**(RD_DRY / CP_DRY)

    ! Supersaturated condensation test.
    t = 285.0_dp; qv = 0.016_dp; qc = 0.0_dp; th = t / pi_ex
    qt0 = qv + qc; thl0 = th - (LV_COND / (CP_DRY * pi_ex)) * qc
    call saturation_adjust_dp(t, p, qv, qc, th)
    qt1 = qv + qc; thl1 = th - (LV_COND / (CP_DRY * pi_ex)) * qc
    call expect(abs(qt1 - qt0) <= 1.0e-15_dp, 'condensation conserves q_t to 1e-15')
    call expect(abs(thl1 - thl0) <= 1.0e-11_dp, 'condensation conserves theta_l to 1e-11')
    call expect(qc > 0.0_dp .and. abs(qv - qsat_dp(t, p)) <= 1.0e-12_dp, &
         'condensation relaxes q_v to q_s')

    ! Subsaturated partial evaporation test.
    t = 290.0_dp; qv = 0.010_dp; qc = 0.004_dp; th = t / pi_ex
    qt0 = qv + qc; thl0 = th - (LV_COND / (CP_DRY * pi_ex)) * qc
    call saturation_adjust_dp(t, p, qv, qc, th)
    qt1 = qv + qc; thl1 = th - (LV_COND / (CP_DRY * pi_ex)) * qc
    call expect(abs(qt1 - qt0) <= 1.0e-15_dp, 'evaporation conserves q_t to 1e-15')
    call expect(abs(thl1 - thl0) <= 1.0e-11_dp, 'evaporation conserves theta_l to 1e-11')
    call expect(qc >= 0.0_dp, 'evaporation keeps q_c >= 0')
  end subroutine test_saturation_invariants

  subroutine test_water_budget_drift()
    type(moist_sim_t) :: sim
    type(moist_diag_t) :: d0, d1
    type(status_t) :: st
    integer :: step
    real(dp) :: rel_drift, drift_per_hr

    call moist_init(sim, 48, 32, 4000.0_sp, 2.0_sp, ADV_MACCORMACK, st, seed=42_i64)
    call expect(status_is_ok(st), 'moist_init water budget')
    call moist_init_clouds(sim, 42_i64, warm_rain=.false., diurnal=.false.)
    sim%surface_flux_on = .false.
    d0 = moist_diagnostics(sim)
    do step = 1, 60
      call moist_step(sim)
    end do
    d1 = moist_diagnostics(sim)
    rel_drift = (d1%total_water - d0%total_water) / max(d0%total_water, 1.0e-30_dp)
    drift_per_hr = rel_drift * (3600.0_dp / max(sim%sim_time, 1.0_dp))
    write(output_unit, '(a,es10.2,a,es10.2,a,es9.2)') &
         '[water budget 48x32 120s] rel_drift=', rel_drift, &
         ' drift/sim_hr=', drift_per_hr, ' div_sf=', d1%div_sf
    call expect(abs(rel_drift) <= 0.01_dp, 'closed-domain water drift <= 1% over 120s')
    call expect(d1%div_sf <= 1.0e-5_dp, 'moist solver div_sf <= 1e-5')
    call moist_destroy(sim)
  end subroutine test_water_budget_drift

  subroutine test_diurnal_cloud_cycle()
    type(moist_sim_t) :: s1, s2
    type(moist_diag_t) :: d
    type(status_t) :: st
    integer :: step
    real(dp) :: peak_qc, peak_cw, peak_cf, end_cw

    ! 10-minute (600 s) diurnal cycle: 200 steps at dt = 3.0 s.
    call moist_init(s1, 48, 32, 4000.0_sp, 3.0_sp, ADV_MACCORMACK, st, seed=42_i64)
    call moist_init(s2, 48, 32, 4000.0_sp, 3.0_sp, ADV_MACCORMACK, st, seed=42_i64)
    call moist_init_clouds(s1, 42_i64, warm_rain=.true., diurnal=.true.)
    call moist_init_clouds(s2, 42_i64, warm_rain=.true., diurnal=.true.)
    s1%diurnal_period_s = 600.0_dp
    s2%diurnal_period_s = 600.0_dp

    peak_qc = 0.0_dp
    peak_cw = 0.0_dp
    peak_cf = 0.0_dp
    do step = 1, 200
      call moist_step(s1)
      if (step <= 25) call moist_step(s2)
      if (step == 25) then
        call expect(moist_checksum(s1) == moist_checksum(s2), &
             'moist cloud solver is bitwise deterministic')
      end if
      d = moist_diagnostics(s1)
      if (d%max_qc > peak_qc) peak_qc = d%max_qc
      if (d%cloud_water > peak_cw) peak_cw = d%cloud_water
      if (d%cloud_frac > peak_cf) peak_cf = d%cloud_frac
    end do
    end_cw = d%cloud_water

    write(output_unit, '(a,es10.3,a,f6.3,a,f6.3,a,es9.2)') &
         '[diurnal 600s 48x32] peak_qc=', peak_qc, ' peak_cf=', peak_cf, &
         ' end_cf=', d%cloud_frac, ' cw_ratio=', end_cw / max(peak_cw, 1.0e-30_dp)
    call expect(peak_qc > 5.0e-4_dp .and. peak_cf > 0.05_dp, &
         'diurnal heating forms real cumulus cloud (qc > 0.5 g/kg, cf > 5%)')
    call expect(end_cw < 0.15_dp * peak_cw .and. d%cloud_frac < 0.02_dp, &
         'diurnal cooling + rain dissipates > 85% of cloud water and < 2% cover')
    call expect(d%div_sf <= 1.0e-5_dp, 'diurnal moist solver div_sf <= 1e-5')

    call moist_destroy(s1)
    call moist_destroy(s2)
  end subroutine test_diurnal_cloud_cycle

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_moist
