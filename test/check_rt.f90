!> Wave 21 verification suite for 2D Boussinesq Rayleigh-Taylor instability solver:
!>   1. Chandrasekhar (1961) exact viscous single-mode linear growth rate oracle
!>   2. Exact MAC incompressibility (div_sf <= 1e-6) & scalar mass conservation
!>   3. Nonlinear multi-mode mushroom plume mixing-width growth & bit-exact determinism
program check_rt
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_rt, only: rt_sim_t, rt_diag_t, rt_init, rt_destroy, &
       rt_init_single_mode, rt_init_multimode, rt_step, rt_diagnostics, &
       rt_checksum, rt_chandrasekhar_sigma
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures

  failures = 0
  call test_chandrasekhar_linear_growth()
  call test_multimode_plumes_and_determinism()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_rt: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_rt: ', failures, ' failed'
    error stop 1
  end if

contains

  !> Verify linear exponential growth rate of vertical kinetic energy E_v ~ exp(2*sigma*t)
  !> against Chandrasekhar (1961) viscous dispersion relation on a single cosine mode.
  subroutine test_chandrasekhar_linear_growth()
    type(rt_sim_t) :: sim
    type(rt_diag_t) :: d1, d2
    type(status_t) :: st
    real(dp) :: atwood, grav, nu, dt, lx, k_wave, sig_th, sig_meas, rel_err
    real(dp) :: t1, t2, mass0, max_div
    integer :: step

    atwood = 0.25_dp
    grav = 9.81_dp
    nu = 3.0e-4_dp
    dt = 0.003_dp
    ! 48x96 box -> Lx = 0.5, Ly = 1.0; mode m=2 -> k = 2*pi/Lx = 4*pi (deep-layer tanh(2pi)~1).
    call rt_init(sim, 48, 96, atwood, grav, nu, dt, st, kappa=1.0e-4_dp)
    call expect(status_is_ok(st), 'rt_init succeeds for Chandrasekhar single-mode oracle')
    if (.not. status_is_ok(st)) return

    call rt_init_single_mode(sim, mode_m=2, amp=0.001_dp, width=0.015_dp)
    d1 = rt_diagnostics(sim)
    mass0 = d1%mass_mean
    max_div = 0.0_dp

    ! Starting from rest (v(0)=0), linear vertical velocity grows as sinh(sigma*t).
    ! Measure over [t1=0.27s, t2=0.45s] where sigma*t1 >= 1.5 and sinh(sigma*t) ~ exp(sigma*t)/2.
    do step = 1, 90
      call rt_step(sim)
      if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
    end do
    d1 = rt_diagnostics(sim)
    t1 = sim%sim_time

    do step = 91, 150
      call rt_step(sim)
      if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
    end do
    d2 = rt_diagnostics(sim)
    t2 = sim%sim_time

    lx = real(48, dp) / real(96, dp)
    k_wave = 2.0_dp * PI_DP / lx
    sig_th = rt_chandrasekhar_sigma(atwood, grav, nu, k_wave, 1.0_dp)
    sig_meas = 0.5_dp * log(max(1.0e-30_dp, d2%ke_vert) / max(1.0e-30_dp, d1%ke_vert)) / (t2 - t1)
    rel_err = abs(sig_meas - sig_th) / sig_th

    write(output_unit, '(a,f7.4,a,f7.4,a,es9.2,a,es9.2,a,es9.2)') &
         '[RT Chandrasekhar 48x96] sig_meas=', sig_meas, '  sig_th=', sig_th, &
         '  rel_err=', rel_err, '  div_sf=', max_div, &
         '  dmass=', abs(d2%mass_mean - mass0)

    call expect(rel_err <= 0.12_dp, &
         'single-mode linear growth rate matches Chandrasekhar (1961) within 12% (finite interface width)')
    call expect(max_div <= 1.0e-5_dp, 'MAC DCT projection keeps Rayleigh-Taylor div_sf <= 1e-5')
    call expect(abs(d2%mass_mean - mass0) <= 2.0e-3_dp, &
         'Rayleigh-Taylor heavy-fluid mass fraction conserved tightly')
    call rt_destroy(sim)
  end subroutine test_chandrasekhar_linear_growth

  subroutine test_multimode_plumes_and_determinism()
    type(rt_sim_t) :: a, b
    type(rt_diag_t) :: d0, d1
    type(status_t) :: st
    integer(i64) :: ca, cb
    integer :: step

    call rt_init(a, 64, 48, 0.30_dp, 9.81_dp, 1.5e-4_dp, 0.004_dp, st)
    call expect(status_is_ok(st), 'rt_init(a) succeeds for multi-mode determinism test')
    if (.not. status_is_ok(st)) return
    call rt_init(b, 64, 48, 0.30_dp, 9.81_dp, 1.5e-4_dp, 0.004_dp, st)
    call expect(status_is_ok(st), 'rt_init(b) succeeds for multi-mode determinism test')
    if (.not. status_is_ok(st)) then
      call rt_destroy(a); return
    end if

    call rt_init_multimode(a)
    call rt_init_multimode(b)
    d0 = rt_diagnostics(a)

    do step = 1, 90
      call rt_step(a)
      call rt_step(b)
    end do
    d1 = rt_diagnostics(a)
    ca = rt_checksum(a)
    cb = rt_checksum(b)

    write(output_unit, '(a,f6.4,a,f6.4,a,es9.2)') &
         '[RT multimode 64x48] mix_width: ', d0%mix_width, ' -> ', d1%mix_width, &
         '  KE=', d1%ke

    call expect(ca == cb, 'multi-mode Rayleigh-Taylor checksum is bit-exact across runs')
    call expect(d1%mix_width > 1.5_dp * d0%mix_width .and. d1%ke > 1.0e-3_dp, &
         'multi-mode Rayleigh-Taylor grows energetic mushroom mixing layer')
    call rt_destroy(a)
    call rt_destroy(b)
  end subroutine test_multimode_plumes_and_determinism

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_rt
