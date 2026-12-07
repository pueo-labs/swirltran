!> Wave 7 von Karman vortex-street verification oracles (issue #12).
!>
!> Verifies:
!>   1. Exact zero velocity on every solid cylinder face after projection.
!>   2. Masked fluid divergence div_sf <= 1e-5 with geometric multigrid V(2,2).
!>   3. Steady symmetric wake at Re = 20 (mirrored probes cancel <= 1% of U).
!>   4. Unsteady periodic vortex shedding at Re = 100 and measured Strouhal
!>      number St = f * D_eff / U at 3D downstream probe.
!>   5. Bitwise determinism and invalid-argument rejection.
program check_karman
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_karman, only: karman_sim_t, karman_init, karman_destroy, &
       karman_step, karman_solid_face_max_vel, karman_probe_v, karman_checksum
  implicit none

  integer :: failures

  failures = 0
  call test_mask_and_steady_re20()
  call test_shedding_re100()
  call test_determinism_and_guards()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_karman: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_karman: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_mask_and_steady_re20()
    type(karman_sim_t) :: sim
    type(status_t) :: st
    integer :: step, xp, jc, dy
    real(dp) :: vp_hi, vp_lo, asym_err, v_center, max_div
    real(sp) :: svel

    call karman_init(sim, 64, 32, 20.0_dp, 6.0_dp, st, asym_cells=0.0_dp)
    call expect(status_is_ok(st), 'karman_init Re=20 64x32 succeeds')
    call expect(sim%n_solid > 10, 'cylinder mask has solid cells')

    max_div = 0.0_dp
    do step = 1, 100
      call karman_step(sim)
      if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
    end do
    svel = karman_solid_face_max_vel(sim)
    call expect(svel == 0.0, 'exact zero velocity on every solid cylinder face')
    call expect(max_div <= 1.0e-5_dp, 'masked multigrid div_sf <= 1e-5 at Re=20')

    xp = nint(sim%cyl_x) + 12
    jc = sim%grid%ny / 2
    dy = 4
    vp_hi = karman_probe_v(sim, xp, jc + dy)
    vp_lo = karman_probe_v(sim, xp, jc - dy + 1)
    asym_err = abs(vp_hi + vp_lo) / real(sim%u_in, dp)
    v_center = abs(karman_probe_v(sim, xp, jc)) / real(sim%u_in, dp)
    write(output_unit, '(a,f6.2,a,es9.2,a,es9.2,a,es9.2)') &
         '[karman Re=20 64x32] D_eff=', sim%d_eff, ' div_sf=', max_div, &
         ' sym_err=', asym_err, ' |v_mid|=', v_center
    call expect(asym_err <= 0.01_dp, 'Re=20 wake mirrored probes symmetric <= 1% U')
    call karman_destroy(sim)
  end subroutine test_mask_and_steady_re20

  subroutine test_shedding_re100()
    type(karman_sim_t) :: sim
    type(status_t) :: st
    integer :: step, xp, jp, n_cross
    real(dp) :: vp, vp_prev, v_peak, t_first, t_last, period_s, strouhal, max_div
    real(sp) :: svel

    ! 96x48 channel, D = 8 cells (D/H = 1/6), mild off-axis asymmetry 0.35 cells
    ! to trigger laminar shedding promptly without waiting for round-off growth.
    call karman_init(sim, 96, 48, 100.0_dp, 8.0_dp, st, asym_cells=0.35_dp)
    call expect(status_is_ok(st), 'karman_init Re=100 96x48 succeeds')

    xp = nint(sim%cyl_x + 3.0_dp * sim%d_eff)
    jp = nint(sim%cyl_y)
    vp_prev = 0.0_dp
    v_peak = 0.0_dp
    n_cross = 0
    t_first = 0.0_dp
    t_last = 0.0_dp
    max_div = 0.0_dp

    do step = 1, 520
      call karman_step(sim)
      if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
      vp = karman_probe_v(sim, xp, jp)
      if (step >= 220) then
        if (abs(vp) > v_peak) v_peak = abs(vp)
        if (vp_prev <= 0.0_dp .and. vp > 0.0_dp) then
          n_cross = n_cross + 1
          if (n_cross == 1) t_first = sim%sim_time
          t_last = sim%sim_time
        end if
      end if
      vp_prev = vp
    end do

    svel = karman_solid_face_max_vel(sim)
    call expect(svel == 0.0, 'Re=100 exact zero velocity on solid faces')
    call expect(max_div <= 1.0e-5_dp, 'Re=100 masked multigrid div_sf <= 1e-5')

    if (n_cross >= 2 .and. t_last > t_first) then
      period_s = (t_last - t_first) / real(n_cross - 1, dp)
      strouhal = sim%d_eff / (period_s * real(sim%u_in, dp))
    else
      strouhal = 0.0_dp
    end if

    write(output_unit, '(a,f6.2,a,f6.3,a,i0,a,f6.4,a,es9.2)') &
         '[karman Re=100 96x48] D_eff=', sim%d_eff, ' v_peak/U=', v_peak, &
         ' crossings=', n_cross, ' St=', strouhal, ' div_sf=', max_div
    call expect(v_peak >= 0.05_dp .and. n_cross >= 2, &
         'Re=100 sheds sustained periodic vortices at 3D probe')
    call expect(strouhal >= 0.12_dp .and. strouhal <= 0.25_dp, &
         'Re=100 Strouhal number in laminar cylinder-shedding band [0.12, 0.25]')
    call karman_destroy(sim)
  end subroutine test_shedding_re100

  subroutine test_determinism_and_guards()
    type(karman_sim_t) :: s1, s2, sbad
    type(status_t) :: st
    integer :: step

    call karman_init(s1, 48, 24, 100.0_dp, 6.0_dp, st, asym_cells=0.25_dp)
    call karman_init(s2, 48, 24, 100.0_dp, 6.0_dp, st, asym_cells=0.25_dp)
    do step = 1, 15
      call karman_step(s1)
      call karman_step(s2)
    end do
    call expect(karman_checksum(s1) == karman_checksum(s2), &
         'karman solver is bitwise deterministic')
    call karman_destroy(s1)
    call karman_destroy(s2)

    call karman_init(sbad, 48, 24, -5.0_dp, 6.0_dp, st)
    call expect(.not. status_is_ok(st), 'karman_init rejects negative Re')
  end subroutine test_determinism_and_guards

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_karman
