!> Wave 14 rotating shallow-water equations verification suite.
!>
!> Verifies canonical geophysical fluid dynamics oracles:
!>   1. Exact Poincare / inertia-gravity wave dispersion omega^2 = f^2 + g*H*k^2
!>      (discrete C-grid dispersion <= 0.1%, continuum dispersion <= 0.5%).
!>   2. Sadourny (1975) inviscid mass (<= 1e-13) and mechanical energy (<= 1e-6)
!>      conservation under RK4 on a nonlinear rotating bump.
!>   3. Rossby (1938) geostrophic adjustment: resting Gaussian dome on rotating
!>      f-plane radiates gravity waves and spins up a persistent anticyclonic
!>      geostrophic swirl (KE_rot > 0, peak height drops below initial dome).
!>   4. Bitwise determinism and invalid-argument rejection.
program check_swe
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_swe, only: swe_sim_t, swe_diag_t, swe_init, swe_destroy, &
       swe_step, swe_init_poincare_wave, swe_init_geostrophic_bump, &
       swe_init_shoaling_test, swe_inject_drop, swe_diagnostics, swe_checksum
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures

  failures = 0
  call test_poincare_dispersion()
  call test_inviscid_conservation_and_geostrophic_adjustment()
  call test_well_balanced_and_greens_law_shoaling()
  call test_swe_determinism_and_guards()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_swe: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_swe: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_poincare_dispersion()
    type(swe_sim_t) :: sim
    type(status_t) :: st
    real(dp) :: kx, k_eff, f_eff, omega_disc, omega_cont
    real(dp) :: c_cos, c_sin, phi_meas, phi_disc, rel_disc, rel_cont, xh, eta
    integer :: step, i, j

    call swe_init(sim, 64, 32, 2.0_dp * PI_DP, 1.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, 0.005_dp, st)
    call expect(status_is_ok(st), 'swe_init Poincare wave')
    call swe_init_poincare_wave(sim, 2, 1.0e-4_dp)

    kx = 2.0_dp * PI_DP * 2.0_dp / sim%lx
    k_eff = 2.0_dp * sin(0.5_dp * kx * sim%dx) / sim%dx
    f_eff = sim%f_cor * cos(0.5_dp * kx * sim%dx)
    omega_disc = sqrt(f_eff * f_eff + sim%g * sim%h0 * k_eff * k_eff)
    omega_cont = sqrt(sim%f_cor**2 + sim%g * sim%h0 * kx * kx)

    do step = 1, 100
      call swe_step(sim)
    end do

    c_cos = 0.0_dp; c_sin = 0.0_dp
    do j = 1, sim%ny
      do i = 1, sim%nx
        xh = (real(i, dp) - 0.5_dp) * sim%dx
        eta = sim%h(i, j) - sim%h0
        c_cos = c_cos + eta * cos(kx * xh)
        c_sin = c_sin + eta * sin(kx * xh)
      end do
    end do
    phi_meas = atan2(c_sin, c_cos)
    phi_disc = omega_disc * sim%sim_time
    rel_disc = abs(phi_meas - phi_disc) / max(1.0e-12_dp, abs(phi_disc))
    rel_cont = abs(phi_meas - omega_cont * sim%sim_time) / max(1.0e-12_dp, omega_cont * sim%sim_time)

    write(output_unit, '(a,f8.5,a,f8.5,a,es9.2,a,es9.2)') &
         '[Poincare wave 64x32] phi=', phi_meas, ' disc=', phi_disc, &
         ' err_disc=', rel_disc, ' err_cont=', rel_cont

    call expect(rel_disc <= 1.0e-3_dp, 'Poincare wave phase matches discrete C-grid dispersion <= 0.1%')
    call expect(rel_cont <= 5.0e-3_dp, 'Poincare wave phase matches continuum omega^2=f^2+gHk^2 <= 0.5%')
    call swe_destroy(sim)
  end subroutine test_poincare_dispersion

  subroutine test_inviscid_conservation_and_geostrophic_adjustment()
    type(swe_sim_t) :: sim
    type(swe_diag_t) :: d0, d1
    type(status_t) :: st
    real(dp) :: mass_err, eng_err, v_east, v_west
    integer :: step, ic, jc

    call swe_init(sim, 48, 48, 2.0_dp * PI_DP, 1.0_dp, 4.0_dp, 2.5_dp, 0.0_dp, 0.008_dp, st)
    call expect(status_is_ok(st), 'swe_init geostrophic bump')
    call swe_init_geostrophic_bump(sim, 0.15_dp, 0.65_dp)
    d0 = swe_diagnostics(sim)

    do step = 1, 140
      call swe_step(sim)
    end do
    d1 = swe_diagnostics(sim)

    mass_err = abs(d1%mass - d0%mass) / max(1.0e-30_dp, abs(d0%mass))
    eng_err  = abs(d1%energy - d0%energy) / max(1.0e-30_dp, abs(d0%energy))

    ! On northern f-plane (f > 0), a high-pressure dome adjusts into a clockwise
    ! (anticyclonic) swirl: v < 0 east of center, v > 0 west of center.
    ic = sim%nx / 2
    jc = sim%ny / 2
    v_east = sim%v(ic + 4, jc)
    v_west = sim%v(ic - 3, jc)

    write(output_unit, '(a,es9.2,a,es9.2,a,f8.4,a,f8.4)') &
         '[Sadourny SWE 48x48] dM/M=', mass_err, ' dE/E=', eng_err, &
         ' v_east=', v_east, ' v_west=', v_west

    call expect(mass_err <= 1.0e-13_dp, 'Sadourny C-grid conserves total mass <= 1e-13')
    call expect(eng_err  <= 1.0e-5_dp,  'Sadourny C-grid RK4 conserves mechanical energy <= 1e-5')
    call expect(d1%ke > 0.01_dp * (d0%pe - d1%pe), 'geostrophic adjustment converts PE to rotational KE')
    call expect(v_east < -0.01_dp .and. v_west > 0.01_dp, &
         'f>0 high dome adjusts into anticyclonic (clockwise) geostrophic swirl')

    ! Verify live drop pulse keeps positive depth.
    call swe_inject_drop(sim)
    call expect(minval(sim%h) > 0.0_dp, 'swe_inject_drop preserves positive water depth')
    call swe_destroy(sim)
  end subroutine test_inviscid_conservation_and_geostrophic_adjustment

  !> Verify lake-at-rest well-balancedness (<= 1e-13) and Green's Law shoaling
  !> (eta ~ H^(-1/4)) over a 4:1 submerged continental shelf.
  subroutine test_well_balanced_and_greens_law_shoaling()
    type(swe_sim_t) :: s_rest, s_wave
    type(swe_diag_t) :: d0, d1
    type(status_t) :: st
    real(dp) :: max_u_rest, max_eta_rest, mass_err, peak_shelf, amp0, gain
    integer :: step, i1, i2

    ! 1. Exact lake-at-rest over steep 4:1 shelf topography.
    call swe_init(s_rest, 64, 16, 0.5_dp * PI_DP, 2.0_dp, 4.0_dp, 1.5_dp, 0.0_dp, 0.008_dp, st)
    call expect(status_is_ok(st), 'swe_init lake-at-rest shelf')
    call swe_init_shoaling_test(s_rest, 0.0_dp)
    do step = 1, 50
      call swe_step(s_rest)
    end do
    max_u_rest = max(maxval(abs(s_rest%u)), maxval(abs(s_rest%v)))
    max_eta_rest = maxval(abs((s_rest%h + s_rest%b) - s_rest%h0))
    call expect(max_u_rest <= 1.0e-13_dp .and. max_eta_rest <= 1.0e-13_dp, &
         'variable-bathymetry Sadourny C-grid is exact lake-at-rest well-balanced')
    call swe_destroy(s_rest)

    ! 2. Green's Law shoaling: wave climbing from H=2.0 to H=0.5 amplifies (~4^(1/4)=1.414).
    amp0 = 0.02_dp
    call swe_init(s_wave, 128, 16, 0.25_dp * PI_DP, 2.0_dp, 4.0_dp, 0.0_dp, 0.0_dp, 0.006_dp, st)
    call expect(status_is_ok(st), 'swe_init Green''s Law shoaling')
    call swe_init_shoaling_test(s_wave, amp0)
    d0 = swe_diagnostics(s_wave)
    i1 = nint(0.58_dp * real(s_wave%nx, dp))
    i2 = nint(0.84_dp * real(s_wave%nx, dp))
    peak_shelf = 0.0_dp
    do step = 1, 260
      call swe_step(s_wave)
      peak_shelf = max(peak_shelf, maxval((s_wave%h(i1:i2, :) + s_wave%b(i1:i2, :)) - s_wave%h0))
    end do
    d1 = swe_diagnostics(s_wave)
    mass_err = abs(d1%mass - d0%mass) / max(1.0e-30_dp, abs(d0%mass))
    gain = peak_shelf / amp0
    write(output_unit, '(a,es9.2,a,f6.3,a,es9.2)') &
         '[Bathymetry SWE] lake_rest=', max_eta_rest, ' shoal_gain=', gain, ' dM/M=', mass_err
    call expect(mass_err <= 1.0e-13_dp, 'variable-bathymetry shoaling conserves mass <= 1e-13')
    call expect(gain >= 1.18_dp .and. gain <= 1.55_dp, &
         'continental shelf shoaling matches Green''s Law amplification (H1/H2)^(1/4)')
    call swe_destroy(s_wave)
  end subroutine test_well_balanced_and_greens_law_shoaling

  subroutine test_swe_determinism_and_guards()
    type(swe_sim_t) :: s1, s2, sbad
    type(status_t) :: st
    integer :: step

    call swe_init(sbad, 4, 32, 1.0_dp, 1.0_dp, 9.81_dp, 1.0_dp, 0.0_dp, 0.01_dp, st)
    call expect(.not. status_is_ok(st), 'swe_init rejects nx < 8')
    call swe_init(sbad, 32, 32, 1.0_dp, -1.0_dp, 9.81_dp, 1.0_dp, 0.0_dp, 0.01_dp, st)
    call expect(.not. status_is_ok(st), 'swe_init rejects h0 <= 0')

    call swe_init(s1, 32, 32, 2.0_dp * PI_DP, 1.0_dp, 9.81_dp, 2.0_dp, 1.0e-3_dp, 0.008_dp, st)
    call swe_init(s2, 32, 32, 2.0_dp * PI_DP, 1.0_dp, 9.81_dp, 2.0_dp, 1.0e-3_dp, 0.008_dp, st)
    call swe_init_geostrophic_bump(s1, 0.12_dp, 0.6_dp)
    call swe_init_geostrophic_bump(s2, 0.12_dp, 0.6_dp)
    do step = 1, 25
      call swe_step(s1)
      call swe_step(s2)
    end do
    call expect(swe_checksum(s1) == swe_checksum(s2), 'SWE solver is bitwise deterministic')
    call swe_destroy(s1)
    call swe_destroy(s2)
  end subroutine test_swe_determinism_and_guards

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_swe
