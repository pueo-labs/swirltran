!> Wave 2 headless physics validation suite (issue #7).
!>
!> Verifies:
!>   1. Uniform-shift bilinear advection exact mass conservation.
!>   2. Solid-body Gaussian rotation: MacCormack beats bilinear on L2 & peak.
!>   3. Periodic Taylor-Green vortex decay: measures numerical viscosity per scheme.
!>   4. Vorticity confinement: exact zero on uniform/solid-body, positive spin-up.
!>   5. Closed-wall smoke plume: bit-for-bit determinism, div_sf <= 1e-5, summary.
program check_smoke
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_reduce, only: pairwise_sum2d_sp, l2_norm_sp
  use swirltran_grid, only: BC_WALL, BC_PERIODIC, kinetic_energy_dp, enstrophy_dp
  use swirltran_pressure, only: PRES_EXACT_DCT
  use swirltran_advect, only: ADV_BILINEAR, ADV_MACCORMACK, advect_scalar
  use swirltran_forcing, only: apply_vorticity_confinement
  use swirltran_smoke, only: smoke_sim_t, smoke_init, smoke_destroy, &
       smoke_init_plume, smoke_step, smoke_checksum, smoke_stir, &
       smoke_display_field, SMOKE_VIEW_DYE, SMOKE_VIEW_VORT, &
       SMOKE_VIEW_SPEED, SMOKE_VIEW_PRES
  use swirltran_summary, only: run_summary_t, write_run_summary
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  real(dp), parameter :: TWO_PI = 2.0_dp * PI_DP
  integer :: failures

  failures = 0

  call test_uniform_shift_conservation()
  call test_solid_body_rotation()
  call test_taylor_green_decay()
  call test_vorticity_confinement_oracles()
  call test_smoke_plume_determinism()

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_smoke: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_smoke: all passed'

contains

  subroutine test_uniform_shift_conservation()
    integer, parameter :: NX = 32, NY = 32
    real(sp) :: h, dt, q(NX, NY), q_out(NX, NY), qh(NX, NY), qb(NX, NY)
    real(sp) :: qlo(NX, NY), qhi(NX, NY), u(0:NX, NY), v(NX, 0:NY)
    integer :: mask(NX, NY), i, j, step
    real(dp) :: m0, m1, drift, x, y

    h = 1.0_sp / real(NX, sp)
    dt = 0.03_sp
    mask = 1
    u = 0.35_sp
    v = 0.25_sp
    do j = 1, NY
      y = (real(j, dp) - 0.5_dp) / real(NY, dp)
      do i = 1, NX
        x = (real(i, dp) - 0.5_dp) / real(NX, dp)
        q(i, j) = real(exp(-((x - 0.5_dp)**2 + (y - 0.5_dp)**2) / (2.0_dp * 0.1_dp**2)), sp)
      end do
    end do

    m0 = pairwise_sum2d_sp(q)
    do step = 1, 20
      call advect_scalar(q, u, v, mask, NX, NY, h, dt, BC_PERIODIC, ADV_BILINEAR, &
           q_out, qh, qb, qlo, qhi)
      q = q_out
    end do
    m1 = pairwise_sum2d_sp(q)
    drift = abs(m1 / m0 - 1.0_dp)
    call expect(drift <= 1.0e-5_dp, 'uniform shift bilinear mass conservation')
  end subroutine test_uniform_shift_conservation

  subroutine test_solid_body_rotation()
    integer, parameter :: N = 64, NSTEPS = 128
    real(sp) :: h, dt, om, u(0:N, N), v(N, 0:N)
    real(sp) :: q0(N, N), q(N, N), q_out(N, N), qh(N, N), qb(N, N), qlo(N, N), qhi(N, N)
    integer :: mask(N, N), i, j, s, scheme
    real(dp) :: x, y, l2_bilin, l2_mc, pk_bilin, pk_mc, m0, drift

    h = 1.0_sp / real(N, sp)
    dt = 1.0_sp / real(NSTEPS, sp)
    om = real(TWO_PI, sp)
    mask = 1

    ! Rigid-body rotation velocity on MAC faces around (0.5, 0.5).
    do j = 1, N
      y = (real(j, dp) - 0.5_dp) * real(h, dp)
      do i = 0, N
        u(i, j) = -om * real(y - 0.5_dp, sp)
      end do
    end do
    do j = 0, N
      do i = 1, N
        x = (real(i, dp) - 0.5_dp) * real(h, dp)
        v(i, j) = om * real(x - 0.5_dp, sp)
      end do
    end do

    do j = 1, N
      y = (real(j, dp) - 0.5_dp) * real(h, dp)
      do i = 1, N
        x = (real(i, dp) - 0.5_dp) * real(h, dp)
        q0(i, j) = real(exp(-((x - 0.75_dp)**2 + (y - 0.5_dp)**2) / (2.0_dp * 0.08_dp**2)), sp)
      end do
    end do
    m0 = pairwise_sum2d_sp(q0)

    l2_bilin = 0.0_dp; l2_mc = 0.0_dp
    pk_bilin = 0.0_dp; pk_mc = 0.0_dp
    do scheme = ADV_BILINEAR, ADV_MACCORMACK
      q = q0
      do s = 1, NSTEPS
        call advect_scalar(q, u, v, mask, N, N, h, dt, BC_WALL, scheme, &
             q_out, qh, qb, qlo, qhi)
        q = q_out
      end do
      drift = pairwise_sum2d_sp(q) / m0 - 1.0_dp
      if (scheme == ADV_BILINEAR) then
        l2_bilin = l2_norm_sp(q - q0) / l2_norm_sp(q0)
        pk_bilin = real(maxval(q), dp)
        write(output_unit, '(a,es10.3,a,f6.4,a,es10.2)') &
             '[rotation 64x64 bilinear  ] relL2=', l2_bilin, ' peak=', pk_bilin, ' drift=', drift
      else
        l2_mc = l2_norm_sp(q - q0) / l2_norm_sp(q0)
        pk_mc = real(maxval(q), dp)
        write(output_unit, '(a,es10.3,a,f6.4,a,es10.2)') &
             '[rotation 64x64 maccormack] relL2=', l2_mc, ' peak=', pk_mc, ' drift=', drift
      end if
      call expect(minval(q) >= -1.0e-6_sp, 'rotation preserves positivity')
    end do

    call expect(l2_mc < l2_bilin * 0.5_dp, 'MacCormack relL2 < 0.5x bilinear on rotation')
    call expect(pk_mc > pk_bilin + 0.15_dp, 'MacCormack preserves peak far better than bilinear')
  end subroutine test_solid_body_rotation

  subroutine test_taylor_green_decay()
    integer, parameter :: N = 64, NSTEPS = 50
    real(sp), parameter :: NU_PHYS = 5.0e-3_sp, DT = 8.0e-3_sp
    real(sp) :: h
    type(smoke_sim_t) :: sim
    type(status_t) :: st
    integer :: scheme, i, j, s
    real(dp) :: x, y, ke0, ke1, nu_eff(2), nu_num(2), t_end

    h = 1.0_sp / real(N, sp)
    t_end = real(NSTEPS, dp) * real(DT, dp)

    do scheme = ADV_BILINEAR, ADV_MACCORMACK
      call smoke_init(sim, N, N, h, DT, BC_PERIODIC, scheme, PRES_EXACT_DCT, st, nu=NU_PHYS)
      call expect(status_is_ok(st), 'smoke_init Taylor-Green')

      ! Exact MAC-face Taylor-Green initial velocity: u = sin(2pi x)cos(2pi y), v = -cos(2pi x)sin(2pi y).
      do j = 1, N
        y = (real(j, dp) - 0.5_dp) * real(h, dp)
        do i = 0, N
          x = real(i, dp) * real(h, dp)
          sim%grid%u(i, j) = real(sin(TWO_PI * x) * cos(TWO_PI * y), sp)
        end do
      end do
      do j = 0, N
        y = real(j, dp) * real(h, dp)
        do i = 1, N
          x = (real(i, dp) - 0.5_dp) * real(h, dp)
          sim%grid%v(i, j) = real(-cos(TWO_PI * x) * sin(TWO_PI * y), sp)
        end do
      end do

      ke0 = kinetic_energy_dp(sim%grid%u, sim%grid%v, N, N, h, BC_PERIODIC)
      do s = 1, NSTEPS
        call smoke_step(sim)
      end do
      ke1 = kinetic_energy_dp(sim%grid%u, sim%grid%v, N, N, h, BC_PERIODIC)
      ! Analytical KE(t) = KE(0) * exp(-4 * nu * (2*pi)^2 * t).
      nu_eff(scheme) = -log(ke1 / ke0) / (4.0_dp * (TWO_PI**2) * t_end)
      nu_num(scheme) = nu_eff(scheme) - real(NU_PHYS, dp)

      write(output_unit, '(a,a,a,es10.3,a,es10.3,a,es10.2)') &
           '[taylor-green 64x64 ', merge('bilinear  ] ', 'maccormack] ', scheme == ADV_BILINEAR), &
           'nu_eff=', nu_eff(scheme), ' nu_num=', nu_num(scheme), ' div_sf=', sim%last_div_sf
      call expect(sim%last_div_sf <= 1.0e-5_dp, 'Taylor-Green div_sf <= 1e-5')
      call smoke_destroy(sim)
    end do

    call expect(abs(nu_num(ADV_MACCORMACK)) < abs(nu_num(ADV_BILINEAR)), &
         'MacCormack has less numerical diffusion than bilinear on Taylor-Green')
  end subroutine test_taylor_green_decay

  subroutine test_vorticity_confinement_oracles()
    integer, parameter :: N = 32
    real(sp) :: h, dt, u(0:N, N), v(N, 0:N), u0(0:N, N), v0(N, 0:N)
    integer :: mask(N, N), i, j
    real(dp) :: x, y, r2, ke0, ke1, diff_max

    h = 1.0_sp / real(N, sp)
    dt = 0.01_sp
    mask = 1

    ! 1. Uniform flow -> exact zero force.
    u = 0.4_sp; v = -0.2_sp
    u0 = u; v0 = v
    call apply_vorticity_confinement(u, v, mask, N, N, h, dt, 0.5_sp, BC_PERIODIC)
    diff_max = max(maxval(abs(u - u0)), maxval(abs(v - v0)))
    call expect(diff_max == 0.0_dp, 'vorticity confinement zero on uniform flow')

    ! 2. Solid-body rotation (constant vorticity) -> zero force.
    do j = 1, N
      y = (real(j, dp) - 0.5_dp) * real(h, dp)
      do i = 0, N
        u(i, j) = -real(y - 0.5_dp, sp)
      end do
    end do
    do j = 0, N
      do i = 1, N
        x = (real(i, dp) - 0.5_dp) * real(h, dp)
        v(i, j) = real(x - 0.5_dp, sp)
      end do
    end do
    u0 = u; v0 = v
    call apply_vorticity_confinement(u, v, mask, N, N, h, dt, 0.5_sp, BC_WALL)
    ! Check interior faces (outer walls are zeroed by BC_WALL).
    diff_max = max(maxval(abs(u(1:N - 1, :) - u0(1:N - 1, :))), &
                   maxval(abs(v(:, 1:N - 1) - v0(:, 1:N - 1))))
    call expect(diff_max <= 1.0e-5_dp, 'vorticity confinement zero on solid-body rotation')

    ! 3. Localized Gaussian vortex -> positive spin-up (KE increases).
    do j = 1, N
      y = (real(j, dp) - 0.5_dp) * real(h, dp) - 0.5_dp
      do i = 0, N
        x = real(i, dp) * real(h, dp) - 0.5_dp
        r2 = x * x + y * y
        u(i, j) = real(-y * exp(-r2 / (2.0_dp * 0.12_dp**2)), sp)
      end do
    end do
    do j = 0, N
      y = real(j, dp) * real(h, dp) - 0.5_dp
      do i = 1, N
        x = (real(i, dp) - 0.5_dp) * real(h, dp) - 0.5_dp
        r2 = x * x + y * y
        v(i, j) = real(x * exp(-r2 / (2.0_dp * 0.12_dp**2)), sp)
      end do
    end do
    ke0 = kinetic_energy_dp(u, v, N, N, h, BC_WALL)
    call apply_vorticity_confinement(u, v, mask, N, N, h, dt, 0.5_sp, BC_WALL)
    ke1 = kinetic_energy_dp(u, v, N, N, h, BC_WALL)
    call expect(ke1 > ke0, 'vorticity confinement spins up localized Gaussian vortex')
  end subroutine test_vorticity_confinement_oracles

  subroutine test_smoke_plume_determinism()
    integer, parameter :: NX = 48, NY = 32, NSTEPS = 25
    type(smoke_sim_t) :: s1, s2
    type(status_t) :: st
    type(run_summary_t) :: sum_rec
    integer :: step, vm
    integer(i64) :: ck1, ck2, c0, c1, crate
    real(dp) :: max_div
    real(sp) :: disp(NX, NY)

    call smoke_init(s1, NX, NY, 1.0_sp / real(NY, sp), 0.025_sp, BC_WALL, &
         ADV_MACCORMACK, PRES_EXACT_DCT, st, seed=42_i64)
    call smoke_init(s2, NX, NY, 1.0_sp / real(NY, sp), 0.025_sp, BC_WALL, &
         ADV_MACCORMACK, PRES_EXACT_DCT, st, seed=42_i64)
    call smoke_init_plume(s1, 42_i64)
    call smoke_init_plume(s2, 42_i64)

    call system_clock(count_rate=crate)
    call system_clock(c0)
    max_div = 0.0_dp
    do step = 1, NSTEPS
      call smoke_step(s1)
      call smoke_step(s2)
      if (s1%last_div_sf > max_div) max_div = s1%last_div_sf
    end do
    call system_clock(c1)

    ck1 = smoke_checksum(s1)
    ck2 = smoke_checksum(s2)
    call expect(ck1 == ck2, 'seeded smoke plume is bitwise deterministic')
    call expect(max_div <= 1.0e-5_dp, 'closed-wall smoke plume div_sf <= 1e-5')
    call expect(minval(s1%grid%dye) >= -1.0e-6_sp .and. maxval(s1%grid%dye) <= 1.0001_sp, &
         'smoke plume dye bounded in [0, 1]')

    sum_rec%scenario = 'smoke_plume_check'
    sum_rec%nx = NX; sum_rec%ny = NY; sum_rec%steps = NSTEPS
    sum_rec%max_div_sf = max_div
    sum_rec%ke = kinetic_energy_dp(s1%grid%u, s1%grid%v, NX, NY, s1%grid%h, BC_WALL)
    sum_rec%enstrophy = enstrophy_dp(s1%grid%u, s1%grid%v, NX, NY, s1%grid%h)
    sum_rec%nu_phys = real(s1%nu, dp)
    sum_rec%checksum = ck1
    sum_rec%wall_ms = 1000.0_dp * real(c1 - c0, dp) / real(crate, dp)
    sum_rec%passed = (failures == 0)
    call write_run_summary(output_unit, sum_rec)

    ! Verify Wave 15 tactile stir (dye + momentum + solid mask) and all 4 observable views.
    call smoke_stir(s1, 0.30_sp, 0.40_sp, 1.2_sp, -0.8_sp, paint_solid=.false.)
    call smoke_stir(s1, 0.70_sp, 0.50_sp, 0.0_sp, 0.0_sp, paint_solid=.true.)
    call expect(any(s1%grid%mask == 0), 'smoke_stir paint_solid carves obstacle mask')
    do vm = SMOKE_VIEW_DYE, SMOKE_VIEW_PRES
      call smoke_display_field(s1, disp, vm)
      call expect(minval(disp) >= 0.0_sp .and. maxval(disp) <= 1.0_sp, &
           'smoke_display_field stays bounded in [0, 1]')
    end do

    call smoke_destroy(s1)
    call smoke_destroy(s2)
  end subroutine test_smoke_plume_determinism

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_smoke
