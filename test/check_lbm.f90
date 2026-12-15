!> Wave 6 Lattice Boltzmann verification oracles (Kernel K12).
!>
!> Verifies:
!>   1. Exact D2Q9 and D2Q5 equilibrium moments (rho, rho*u, T, T*u) to round-off.
!>   2. Exact periodic mass and momentum conservation.
!>   3. Taylor-Green vortex viscosity nu = (tau - 0.5) / 3 within 1.5% across tau
!>      = 0.55, 0.8, 1.2 and decreasing error under grid refinement (32 -> 64).
!>   4. Poiseuille channel parabolic velocity profile with halfway bounce-back
!>      and Guo forcing to < 1% relative L2 error.
!>   5. Rayleigh-Benard convection onset agreement between LBM and MAC on 40x24
!>      (subcritical decay, supercritical growth, bisected Ra_c within 3% of
!>      exact discrete MAC Ra_c^h).
!>   6. Multi-variant LBM benchmark parity (explicit_loop, whole_array,
!>      do_concurrent) in f32/f64, determinism, and invalid-arg rejection.
program check_lbm
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_convect, only: discrete_mac_rac
  use swirltran_lbm, only: LBM_BC_PERIODIC, LBM_BC_CHANNEL, LBM_BC_CAVITY_THERMAL, &
       CX9, CY9, CX5, CY5, lbm_sim_t, lbm_eq9_dp, lbm_eq5_dp, &
       lbm_init, lbm_destroy, lbm_init_taylor_green, lbm_init_poiseuille, &
       lbm_init_rb_eigenmode, lbm_step, lbm_total_mass, lbm_total_momentum, &
       lbm_kinetic_energy, lbm_checksum, lbm_bench_step_sp, lbm_bundled_ldx, &
       lbm_bench_step_bundled_sp, lbm_bench_step_aa_sp, lbm_aa_unpack_dp
  use swirltran_bench, only: bench_row_t, run_lbm_bench_case
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures

  failures = 0
  call test_equilibrium_moments()
  call test_periodic_conservation()
  call test_taylor_green_viscosity()
  call test_poiseuille_channel()
  call test_rb_onset_vs_mac()
  call test_variants_and_guards()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_lbm: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_lbm: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_equilibrium_moments()
    real(dp) :: feq(0:8), geq(0:4), rho0, ux0, uy0, t0
    real(dp) :: m0, mx, my, g0, gx, gy

    rho0 = 1.037_dp; ux0 = 0.042_dp; uy0 = -0.031_dp; t0 = 0.73_dp
    call lbm_eq9_dp(rho0, ux0, uy0, feq)
    m0 = sum(feq)
    mx = sum(real(CX9, dp) * feq)
    my = sum(real(CY9, dp) * feq)
    call expect(abs(m0 - rho0) <= 1.0e-14_dp, 'D2Q9 feq 0th moment == rho')
    call expect(abs(mx - rho0 * ux0) <= 1.0e-14_dp, 'D2Q9 feq x-momentum == rho*ux')
    call expect(abs(my - rho0 * uy0) <= 1.0e-14_dp, 'D2Q9 feq y-momentum == rho*uy')

    call lbm_eq5_dp(t0, ux0, uy0, geq)
    g0 = sum(geq)
    gx = sum(real(CX5, dp) * geq)
    gy = sum(real(CY5, dp) * geq)
    call expect(abs(g0 - t0) <= 1.0e-14_dp, 'D2Q5 geq 0th moment == T')
    call expect(abs(gx - t0 * ux0) <= 1.0e-14_dp, 'D2Q5 geq x-flux == T*ux')
    call expect(abs(gy - t0 * uy0) <= 1.0e-14_dp, 'D2Q5 geq y-flux == T*uy')
  end subroutine test_equilibrium_moments

  subroutine test_periodic_conservation()
    type(lbm_sim_t) :: sim
    type(status_t) :: st
    real(dp) :: m0, m1, px0, py0, px1, py1
    integer :: step

    call lbm_init(sim, 32, 32, 0.8_dp, LBM_BC_PERIODIC, st)
    call expect(status_is_ok(st), 'lbm_init periodic 32x32')
    call lbm_init_taylor_green(sim, 0.04_dp)
    m0 = lbm_total_mass(sim)
    call lbm_total_momentum(sim, px0, py0)
    do step = 1, 60
      call lbm_step(sim)
    end do
    m1 = lbm_total_mass(sim)
    call lbm_total_momentum(sim, px1, py1)
    call expect(abs(m1 - m0) / m0 <= 1.0e-12_dp, 'periodic LBM mass conserved <= 1e-12')
    call expect(abs(px1 - px0) <= 1.0e-12_dp .and. abs(py1 - py0) <= 1.0e-12_dp, &
         'periodic LBM momentum conserved <= 1e-12')
    call lbm_destroy(sim)
  end subroutine test_periodic_conservation

  subroutine test_taylor_green_viscosity()
    real(dp) :: taus(3), nu_th, nu_meas, ratio, err32, err64
    integer :: k

    taus = [0.55_dp, 0.80_dp, 1.20_dp]
    do k = 1, 3
      nu_th = (taus(k) - 0.5_dp) / 3.0_dp
      nu_meas = measure_tg_nu(64, taus(k), 0.04_dp)
      ratio = nu_meas / nu_th
      write(output_unit, '(a,f5.2,a,es10.3,a,es10.3,a,f7.4)') &
           '[LBM Taylor-Green 64x64 tau=', taus(k), '] nu_meas=', nu_meas, &
           ' nu_th=', nu_th, ' ratio=', ratio
      call expect(abs(ratio - 1.0_dp) <= 0.015_dp, 'LBM Taylor-Green nu within 1.5% of (tau-0.5)/3')
    end do

    ! Spatial refinement check at low Mach (u0 = 0.005, tau = 1.2): 64x64 beats 32x32.
    nu_th = (1.20_dp - 0.5_dp) / 3.0_dp
    err32 = abs(measure_tg_nu(32, 1.20_dp, 0.005_dp) / nu_th - 1.0_dp)
    err64 = abs(measure_tg_nu(64, 1.20_dp, 0.005_dp) / nu_th - 1.0_dp)
    call expect(err64 < err32, 'LBM Taylor-Green viscosity error shrinks from 32x32 to 64x64')
  end subroutine test_taylor_green_viscosity

  real(dp) function measure_tg_nu(n, tau_f, u0)
    integer, intent(in) :: n
    real(dp), intent(in) :: tau_f, u0
    type(lbm_sim_t) :: sim
    type(status_t) :: st
    real(dp) :: nu_th, k2, ke0, ke1
    integer :: step, nsteps, warm

    call lbm_init(sim, n, n, tau_f, LBM_BC_PERIODIC, st)
    call lbm_init_taylor_green(sim, u0)
    nu_th = (tau_f - 0.5_dp) / 3.0_dp
    k2 = 2.0_dp * (2.0_dp * PI_DP / real(n, dp))**2
    ! Warm up briefly so non-equilibrium shear stress settles, then measure decay.
    warm = max(5, nint(0.05_dp / (2.0_dp * nu_th * k2)))
    nsteps = max(20, min(600, nint(0.5_dp / (2.0_dp * nu_th * k2))))
    do step = 1, warm
      call lbm_step(sim)
    end do
    ke0 = lbm_kinetic_energy(sim)
    do step = 1, nsteps
      call lbm_step(sim)
    end do
    ke1 = lbm_kinetic_energy(sim)
    measure_tg_nu = -log(ke1 / ke0) / (2.0_dp * k2 * real(nsteps, dp))
    call lbm_destroy(sim)
  end function measure_tg_nu

  subroutine test_poiseuille_channel()
    type(lbm_sim_t) :: sim
    type(status_t) :: st
    integer :: ny, j, step
    real(dp) :: tau_f, nu, u_max, fx, h_ch, y_j, u_an, err2, ref2, rel_l2

    ny = 32
    tau_f = 0.80_dp
    nu = (tau_f - 0.5_dp) / 3.0_dp
    h_ch = real(ny, dp)
    u_max = 0.02_dp
    fx = 8.0_dp * nu * u_max / (h_ch * h_ch)

    call lbm_init(sim, 8, ny, tau_f, LBM_BC_CHANNEL, st)
    call expect(status_is_ok(st), 'lbm_init Poiseuille channel')
    call lbm_init_poiseuille(sim, fx)
    ! Steady state scales as H^2 / nu ~ 10240 steps; 6000 steps reaches < 0.2%.
    do step = 1, 6000
      call lbm_step(sim)
    end do

    err2 = 0.0_dp; ref2 = 0.0_dp
    do j = 1, ny
      y_j = real(j, dp) - 0.5_dp
      u_an = (fx / (2.0_dp * nu)) * y_j * (h_ch - y_j)
      err2 = err2 + (sim%ux(4, j) - u_an)**2
      ref2 = ref2 + u_an**2
    end do
    rel_l2 = sqrt(err2 / max(ref2, 1.0e-30_dp))
    write(output_unit, '(a,es10.3,a,f8.5,a,f8.5)') &
         '[LBM Poiseuille 8x32] relL2=', rel_l2, ' u_mid=', sim%ux(4, ny / 2), ' u_max=', u_max
    call expect(rel_l2 <= 0.01_dp, 'LBM Poiseuille parabolic profile relL2 <= 1%')
    call lbm_destroy(sim)
  end subroutine test_poiseuille_channel

  subroutine test_rb_onset_vs_mac()
    integer, parameter :: NX = 40, NY = 24
    real(dp), parameter :: PR = 0.7_dp
    real(dp) :: aspect_w, rac_mac, sig_sub, sig_sup, ra_lo, ra_hi, ra_mid, sig_mid, rel_diff
    integer :: it

    aspect_w = real(NX, dp) / real(NY, dp)
    rac_mac = discrete_mac_rac(NY, aspect_w, mode_m=1)

    sig_sub = measure_lbm_growth(NX, NY, 620.0_dp, PR)
    sig_sup = measure_lbm_growth(NX, NY, 740.0_dp, PR)
    call expect(sig_sub < 0.0_dp, 'LBM RB Ra=620 is subcritical (decays)')
    call expect(sig_sup > 0.0_dp, 'LBM RB Ra=740 is supercritical (grows)')

    ra_lo = 620.0_dp; ra_hi = 740.0_dp
    do it = 1, 8
      ra_mid = 0.5_dp * (ra_lo + ra_hi)
      sig_mid = measure_lbm_growth(NX, NY, ra_mid, PR)
      if (sig_mid > 0.0_dp) then
        ra_hi = ra_mid
      else
        ra_lo = ra_mid
      end if
    end do
    ra_mid = 0.5_dp * (ra_lo + ra_hi)
    rel_diff = abs(ra_mid - rac_mac) / rac_mac

    write(output_unit, '(a,f8.3,a,f8.3,a,es9.2,a,es10.3,a,es10.3)') &
         '[LBM vs MAC onset 40x24] Ra_LBM=', ra_mid, ' Ra_MAC=', rac_mac, &
         ' rel_diff=', rel_diff, ' sig(620)=', sig_sub, ' sig(740)=', sig_sup
    call expect(rel_diff <= 0.03_dp, 'LBM and MAC Rayleigh-Benard onset agree within 3%')
  end subroutine test_rb_onset_vs_mac

  real(dp) function measure_lbm_growth(nx, ny, ra, pr)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: ra, pr
    type(lbm_sim_t) :: sim
    type(status_t) :: st
    integer :: step, i, j
    real(dp) :: a, aspect_w, x_n, z_n, amp0, amp1, t_diff

    call lbm_init(sim, nx, ny, 0.85_dp, LBM_BC_CAVITY_THERMAL, st, &
         thermal_on=.true., tau_t=1.0_dp)
    call lbm_init_rb_eigenmode(sim, ra, pr, 1.0e-4_dp, mode_m=1)
    aspect_w = real(nx, dp) / real(ny, dp)
    a = PI_DP / aspect_w
    t_diff = real(ny * ny, dp) / sim%kappa

    ! Settle for ~0.46 diffusive time units so the fast damped mode vanishes (< 0.5%).
    do step = 1, 1600
      call lbm_step(sim)
    end do
    amp0 = 0.0_dp
    do j = 1, ny
      z_n = (real(j, dp) - 0.5_dp) / real(ny, dp)
      do i = 1, nx
        x_n = (real(i, dp) - 0.5_dp) / real(ny, dp)
        amp0 = amp0 + sim%uy(i, j) * cos(a * x_n) * sin(PI_DP * z_n)
      end do
    end do

    do step = 1, 1200
      call lbm_step(sim)
    end do
    amp1 = 0.0_dp
    do j = 1, ny
      z_n = (real(j, dp) - 0.5_dp) / real(ny, dp)
      do i = 1, nx
        x_n = (real(i, dp) - 0.5_dp) / real(ny, dp)
        amp1 = amp1 + sim%uy(i, j) * cos(a * x_n) * sin(PI_DP * z_n)
      end do
    end do

    measure_lbm_growth = log(max(abs(amp1), 1.0e-30_dp) / max(abs(amp0), 1.0e-30_dp)) / &
         (1200.0_dp / t_diff)
    call lbm_destroy(sim)
  end function measure_lbm_growth

  subroutine test_variants_and_guards()
    type(bench_row_t) :: rows(6)
    type(lbm_sim_t) :: s1, s2, sbad
    type(status_t) :: st
    integer :: k, step

    call run_lbm_bench_case(32, 32, 10, 5, 40.0_dp, rows, st)
    call expect(status_is_ok(st), 'run_lbm_bench_case 32x32 succeeds')
    do k = 1, 6
      call expect(rows(k)%valid, 'LBM benchmark variant row passes parity receipt')
    end do

    call lbm_init(s1, 32, 24, 0.7_dp, LBM_BC_CAVITY_THERMAL, st, thermal_on=.true., seed=77_i64)
    call lbm_init(s2, 32, 24, 0.7_dp, LBM_BC_CAVITY_THERMAL, st, thermal_on=.true., seed=77_i64)
    call lbm_init_rb_eigenmode(s1, 2000.0_dp, 0.7_dp, 1.0e-3_dp)
    call lbm_init_rb_eigenmode(s2, 2000.0_dp, 0.7_dp, 1.0e-3_dp)
    do step = 1, 20
      call lbm_step(s1)
      call lbm_step(s2)
    end do
    call expect(lbm_checksum(s1) == lbm_checksum(s2), 'LBM thermal cavity is bitwise deterministic')
    call lbm_destroy(s1)
    call lbm_destroy(s2)

    call lbm_init(sbad, 32, 32, 0.50_dp, LBM_BC_PERIODIC, st)
    call expect(.not. status_is_ok(st), 'lbm_init rejects unstable tau_f <= 0.502')

    ! Wave 39 Row-Bundled Padded SoA 2D LBM parity (CPU & GPU paths vs explicit_loop).
    block
      integer :: ldx2, i2, j2, p2
      real(sp), allocatable :: f2(:, :, :), fn2(:, :, :), g2(:, :, :), gn2(:, :, :)
      real(sp), allocatable :: q2(:, :, :), qc(:, :, :), qg(:, :, :)
      real(sp) :: max_c, max_g, max_cg
      ldx2 = lbm_bundled_ldx(64)
      call expect(ldx2 == 96, 'lbm_bundled_ldx(64) pads to odd cacheline stride 96')
      allocate(f2(64, 32, 0:8), fn2(64, 32, 0:8), g2(64, 32, 0:4), gn2(64, 32, 0:4))
      allocate(q2(ldx2, 0:13, 32), qc(ldx2, 0:13, 32), qg(ldx2, 0:13, 32))
      q2 = 0.0_sp; qc = 0.0_sp; qg = 0.0_sp
      do j2 = 1, 32
        do i2 = 1, 64
          do p2 = 0, 8
            f2(i2, j2, p2) = 0.1_sp + 0.002_sp * sin(real(i2 + 2 * j2 + p2, sp))
            q2(i2, p2, j2) = f2(i2, j2, p2)
          end do
          do p2 = 0, 4
            g2(i2, j2, p2) = 0.1_sp + 0.003_sp * cos(real(i2 - j2 + p2, sp))
            q2(i2, 9 + p2, j2) = g2(i2, j2, p2)
          end do
        end do
      end do
      call lbm_bench_step_sp(f2, fn2, g2, gn2, 64, 32, 1.3333_sp, 1.25_sp, 1.0e-4_sp, 1)
      call lbm_bench_step_bundled_sp(q2, qc, 64, 32, ldx2, 1.3333_sp, 1.25_sp, 1.0e-4_sp, .false.)
      call lbm_bench_step_bundled_sp(q2, qg, 64, 32, ldx2, 1.3333_sp, 1.25_sp, 1.0e-4_sp, .true.)
      max_c = 0.0_sp; max_g = 0.0_sp; max_cg = 0.0_sp
      do j2 = 1, 32
        do p2 = 0, 8
          max_c  = max(max_c,  maxval(abs(qc(1:64, p2, j2) - fn2(1:64, j2, p2))))
          max_g  = max(max_g,  maxval(abs(qg(1:64, p2, j2) - fn2(1:64, j2, p2))))
          max_cg = max(max_cg, maxval(abs(qc(1:64, p2, j2) - qg(1:64, p2, j2))))
        end do
        do p2 = 0, 4
          max_c  = max(max_c,  maxval(abs(qc(1:64, 9 + p2, j2) - gn2(1:64, j2, p2))))
          max_g  = max(max_g,  maxval(abs(qg(1:64, 9 + p2, j2) - gn2(1:64, j2, p2))))
          max_cg = max(max_cg, maxval(abs(qc(1:64, 9 + p2, j2) - qg(1:64, 9 + p2, j2))))
        end do
      end do
      call expect(max_c < 1.0e-6_sp .and. max_g < 1.0e-6_sp .and. max_cg < 1.0e-6_sp, &
           'Row-Bundled Padded SoA 2D LBM CPU & GPU paths match explicit_loop (<1e-6)')

      ! Wave 44 1-Array AA-Pattern bit-exact (0.00E+00) parity vs 2-array bundled kernel
      ! for BOTH odd (5 steps) and even (6 steps) counts on both CPU and GPU paths.
      block
        real(sp), allocatable :: qa_c(:, :, :), qa_g(:, :, :), qref1(:, :, :), qref2(:, :, :)
        real(dp), allocatable :: fa_c(:, :, :), ga_c(:, :, :), fa_g(:, :, :), ga_g(:, :, :)
        real(dp) :: err_odd_c, err_odd_g, err_ev_c, err_ev_g
        integer :: stp_aa
        allocate(qa_c(ldx2, 0:13, 32), qa_g(ldx2, 0:13, 32))
        allocate(qref1(ldx2, 0:13, 32), qref2(ldx2, 0:13, 32))
        allocate(fa_c(64, 32, 0:8), ga_c(64, 32, 0:4), fa_g(64, 32, 0:8), ga_g(64, 32, 0:4))
        qa_c = q2; qa_g = q2; qref1 = q2; qref2 = 0.0_sp
        do stp_aa = 1, 5
          if (mod(stp_aa, 2) == 1) then
            call lbm_bench_step_bundled_sp(qref1, qref2, 64, 32, ldx2, 1.3333_sp, 1.25_sp, 1.0e-4_sp, .false.)
          else
            call lbm_bench_step_bundled_sp(qref2, qref1, 64, 32, ldx2, 1.3333_sp, 1.25_sp, 1.0e-4_sp, .false.)
          end if
          call lbm_bench_step_aa_sp(qa_c, 64, 32, ldx2, 1.3333_sp, 1.25_sp, 1.0e-4_sp, mod(stp_aa, 2) == 1, .false.)
          call lbm_bench_step_aa_sp(qa_g, 64, 32, ldx2, 1.3333_sp, 1.25_sp, 1.0e-4_sp, mod(stp_aa, 2) == 1, .true.)
        end do
        call lbm_aa_unpack_dp(qa_c, fa_c, ga_c, 64, 32, ldx2, .true.)
        call lbm_aa_unpack_dp(qa_g, fa_g, ga_g, 64, 32, ldx2, .true.)
        err_odd_c = 0.0_dp; err_odd_g = 0.0_dp
        do j2 = 1, 32
          do p2 = 0, 8
            err_odd_c = max(err_odd_c, maxval(abs(fa_c(1:64, j2, p2) - real(qref2(1:64, p2, j2), dp))))
            err_odd_g = max(err_odd_g, maxval(abs(fa_g(1:64, j2, p2) - real(qref2(1:64, p2, j2), dp))))
          end do
          do p2 = 0, 4
            err_odd_c = max(err_odd_c, maxval(abs(ga_c(1:64, j2, p2) - real(qref2(1:64, 9 + p2, j2), dp))))
            err_odd_g = max(err_odd_g, maxval(abs(ga_g(1:64, j2, p2) - real(qref2(1:64, 9 + p2, j2), dp))))
          end do
        end do
        ! 6th step (even): restores canonical in-place layout directly.
        call lbm_bench_step_bundled_sp(qref2, qref1, 64, 32, ldx2, 1.3333_sp, 1.25_sp, 1.0e-4_sp, .false.)
        call lbm_bench_step_aa_sp(qa_c, 64, 32, ldx2, 1.3333_sp, 1.25_sp, 1.0e-4_sp, .false., .false.)
        call lbm_bench_step_aa_sp(qa_g, 64, 32, ldx2, 1.3333_sp, 1.25_sp, 1.0e-4_sp, .false., .true.)
        err_ev_c = maxval(abs(qa_c(1:64, 0:13, 1:32) - qref1(1:64, 0:13, 1:32)))
        err_ev_g = maxval(abs(qa_g(1:64, 0:13, 1:32) - qref1(1:64, 0:13, 1:32)))
        call expect(err_odd_c == 0.0_dp .and. err_odd_g == 0.0_dp .and. &
                    err_ev_c == 0.0_dp .and. err_ev_g == 0.0_dp, &
             'Wave 44 1-array AA-pattern 2D LBM matches 2-array bundled bit-for-bit (0.00E+00)')
        deallocate(qa_c, qa_g, qref1, qref2, fa_c, ga_c, fa_g, ga_g)
      end block
      deallocate(f2, fn2, g2, gn2, q2, qc, qg)
    end block
  end subroutine test_variants_and_guards

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_lbm
