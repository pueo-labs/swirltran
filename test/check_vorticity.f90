!> Wave 7 barotropic beta-plane vorticity oracles (--preset cyclone, issue #12).
!>
!> Verifies every oracle from docs/math/obstacles-and-vorticity.md:
!>   1. Arakawa (1966) Jacobian exact conservation of vorticity, energy, and
!>      enstrophy (<= 1e-13 relative) on random periodic fields.
!>   2. Arakawa 2nd-order spatial convergence (order ~ 2.0) on smooth fields.
!>   3. Single-mode nonlinear steady invariance (beta=0, nu=0, mu=0).
!>   4. Exact viscous decay rate exp(-nu * K_tilde^2 * t).
!>   5. Rossby wave dispersion omega_tilde = -beta*(sin(k*h)/h)/K_tilde^2 (<= 0.5%).
!>   6. Cyclonic Gaussian vortex northwestward beta-drift (dx < 0, dy > 0).
!>   7. RK4 inviscid energy & enstrophy conservation and bitwise determinism.
program check_vorticity
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform32
  use swirltran_reduce, only: pairwise_sum2d_dp
  use swirltran_vorticity, only: vort_sim_t, arakawa_jacobian_dp, vort_init, &
       vort_destroy, vort_init_mode, vort_init_beta_vortex, &
       vort_init_fujiwhara_preset, vort_inject_pulse, vort_step, &
       vort_invariants, vort_centroid, vort_checksum
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures

  failures = 0
  call test_arakawa_conservation_and_order()
  call test_single_mode_and_viscosity()
  call test_rossby_dispersion()
  call test_beta_drift_and_invariants()
  call test_fujiwhara_critical_merger()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_vorticity: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_vorticity: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_arakawa_conservation_and_order()
    integer, parameter :: N = 48
    real(dp) :: psi(N, N), zeta(N, N), jac(N, N)
    type(rng_t) :: rng
    real(sp) :: rv
    integer :: i, j, ng
    real(dp) :: sj, spj, szj, err(3), ord1, ord2

    call rng_seed(rng, 12345_i64)
    do j = 1, N
      do i = 1, N
        call rng_uniform32(rng, rv); psi(i, j) = real(rv, dp) - 0.5_dp
        call rng_uniform32(rng, rv); zeta(i, j) = real(rv, dp) - 0.5_dp
      end do
    end do
    call arakawa_jacobian_dp(psi, zeta, N, N, 2.0_dp * PI_DP / real(N, dp), jac)

    sj  = abs(pairwise_sum2d_dp(jac)) / max(pairwise_sum2d_dp(abs(jac)), 1.0e-30_dp)
    spj = abs(pairwise_sum2d_dp(psi * jac)) / max(pairwise_sum2d_dp(abs(psi * jac)), 1.0e-30_dp)
    szj = abs(pairwise_sum2d_dp(zeta * jac)) / max(pairwise_sum2d_dp(abs(zeta * jac)), 1.0e-30_dp)
    write(output_unit, '(a,es9.2,a,es9.2,a,es9.2)') &
         '[Arakawa 48x48] rel |sum J|=', sj, ' |sum psi*J|=', spj, ' |sum zeta*J|=', szj
    call expect(sj <= 1.0e-13_dp, 'Arakawa J_A conserves vorticity <= 1e-13')
    call expect(spj <= 1.0e-13_dp, 'Arakawa J_A conserves energy <= 1e-13')
    call expect(szj <= 1.0e-13_dp, 'Arakawa J_A conserves enstrophy <= 1e-13')

    ! 2nd-order convergence on smooth periodic pair on [0, 2*pi]^2.
    do ng = 1, 3
      err(ng) = jacobian_smooth_err(16 * (2**(ng - 1)))
    end do
    ord1 = log(err(1) / err(2)) / log(2.0_dp)
    ord2 = log(err(2) / err(3)) / log(2.0_dp)
    write(output_unit, '(a,3es10.3,a,2f6.2)') &
         '[Arakawa order 16/32/64] err=', err(1), err(2), err(3), ' p=', ord1, ord2
    call expect(ord2 >= 1.85_dp .and. ord2 <= 2.15_dp, 'Arakawa J_A achieves 2nd-order convergence')
  end subroutine test_arakawa_conservation_and_order

  real(dp) function jacobian_smooth_err(n)
    integer, intent(in) :: n
    real(dp), allocatable :: p(:, :), z(:, :), j_num(:, :)
    real(dp) :: h, x, y, px, py, zx, zy, j_ex
    integer :: i, j

    allocate(p(n, n), z(n, n), j_num(n, n))
    h = 2.0_dp * PI_DP / real(n, dp)
    do j = 1, n
      y = real(j - 1, dp) * h
      do i = 1, n
        x = real(i - 1, dp) * h
        p(i, j) = sin(x) * cos(2.0_dp * y) + 0.3_dp * cos(x + y)
        z(i, j) = cos(x - y) + sin(2.0_dp * x) * sin(y)
      end do
    end do
    call arakawa_jacobian_dp(p, z, n, n, h, j_num)

    jacobian_smooth_err = 0.0_dp
    do j = 1, n
      y = real(j - 1, dp) * h
      do i = 1, n
        x = real(i - 1, dp) * h
        px =  cos(x) * cos(2.0_dp * y) - 0.3_dp * sin(x + y)
        py = -2.0_dp * sin(x) * sin(2.0_dp * y) - 0.3_dp * sin(x + y)
        zx = -sin(x - y) + 2.0_dp * cos(2.0_dp * x) * sin(y)
        zy =  sin(x - y) + sin(2.0_dp * x) * cos(y)
        j_ex = px * zy - py * zx
        jacobian_smooth_err = max(jacobian_smooth_err, abs(j_num(i, j) - j_ex))
      end do
    end do
    deallocate(p, z, j_num)
  end function jacobian_smooth_err

  subroutine test_single_mode_and_viscosity()
    type(vort_sim_t) :: sim
    type(status_t) :: st
    real(dp), allocatable :: z0(:, :)
    real(dp) :: k2_tilde, kx, ky, amp0, amp1, expected, rel_err
    integer :: step

    ! 1. Single mode nonlinear steady invariance (beta=0, nu=0, mu=0).
    call vort_init(sim, 32, 32, 2.0_dp * PI_DP, 0.0_dp, 0.0_dp, 0.0_dp, 0.02_dp, st)
    call expect(status_is_ok(st), 'vort_init steady mode')
    call vort_init_mode(sim, 2, 1, 1.5_dp)
    allocate(z0(32, 32))
    z0 = sim%zeta
    do step = 1, 40
      call vort_step(sim)
    end do
    call expect(maxval(abs(sim%zeta - z0)) <= 1.0e-12_dp, &
         'single Fourier mode is exact nonlinear steady solution')
    call vort_destroy(sim)

    ! 2. Exact discrete viscous decay rate exp(-nu * K_tilde^2 * t).
    call vort_init(sim, 32, 32, 2.0_dp * PI_DP, 0.0_dp, 0.05_dp, 0.0_dp, 0.01_dp, st)
    call vort_init_mode(sim, 2, 1, 1.0_dp)
    kx = 2.0_dp; ky = 1.0_dp
    k2_tilde = (4.0_dp / (sim%h * sim%h)) * (sin(0.5_dp * kx * sim%h)**2 + sin(0.5_dp * ky * sim%h)**2)
    amp0 = maxval(abs(sim%zeta))
    do step = 1, 50
      call vort_step(sim)
    end do
    amp1 = maxval(abs(sim%zeta))
    expected = amp0 * exp(-sim%nu * k2_tilde * sim%sim_time)
    rel_err = abs(amp1 - expected) / expected
    call expect(rel_err <= 1.0e-7_dp, 'viscous decay matches exact discrete rate <= 1e-7')
    call vort_destroy(sim)
    deallocate(z0)
  end subroutine test_single_mode_and_viscosity

  subroutine test_rossby_dispersion()
    type(vort_sim_t) :: sim
    type(status_t) :: st
    real(dp) :: kx, ky, k2_tilde, omega_tilde, c_cos, c_sin, phi_meas, phi_th, rel_err
    real(dp) :: x, y
    integer :: step, i, j

    call vort_init(sim, 32, 32, 2.0_dp * PI_DP, 4.0_dp, 0.0_dp, 0.0_dp, 0.01_dp, st)
    call expect(status_is_ok(st), 'vort_init Rossby wave')
    call vort_init_mode(sim, 2, 1, 1.0_dp)
    kx = 2.0_dp; ky = 1.0_dp
    k2_tilde = (4.0_dp / (sim%h * sim%h)) * (sin(0.5_dp * kx * sim%h)**2 + sin(0.5_dp * ky * sim%h)**2)
    omega_tilde = -sim%beta * (sin(kx * sim%h) / sim%h) / k2_tilde

    do step = 1, 80
      call vort_step(sim)
    end do

    ! Measure phase phi of cos(kx*x + ky*y - phi) via projection.
    c_cos = 0.0_dp; c_sin = 0.0_dp
    do j = 1, sim%ny
      y = real(j - 1, dp) * sim%h
      do i = 1, sim%nx
        x = real(i - 1, dp) * sim%h
        c_cos = c_cos + sim%zeta(i, j) * cos(kx * x + ky * y)
        c_sin = c_sin + sim%zeta(i, j) * sin(kx * x + ky * y)
      end do
    end do
    phi_meas = atan2(c_sin, c_cos)
    phi_th = omega_tilde * sim%sim_time
    rel_err = abs(phi_meas - phi_th) / max(abs(phi_th), 1.0e-12_dp)
    write(output_unit, '(a,f9.5,a,f9.5,a,es9.2)') &
         '[Rossby wave 32x32] phi_meas=', phi_meas, ' phi_th=', phi_th, ' rel_err=', rel_err
    call expect(rel_err <= 5.0e-3_dp, 'Rossby wave phase matches discrete dispersion <= 0.5%')
    call vort_destroy(sim)
  end subroutine test_rossby_dispersion

  subroutine test_beta_drift_and_invariants()
    type(vort_sim_t) :: s1, s2
    type(status_t) :: st
    real(dp) :: x0, y0, x1, y1, dx, dy
    real(dp) :: c0, ke0, en0, c1, ke1, en1
    integer :: step

    ! 1. Cyclonic vortex (zeta > 0) on beta > 0 plane drifts northwest (dx < 0, dy > 0).
    call vort_init(s1, 48, 48, 2.0_dp * PI_DP, 2.5_dp, 1.0e-3_dp, 0.0_dp, 0.02_dp, st)
    call vort_init(s2, 48, 48, 2.0_dp * PI_DP, 2.5_dp, 1.0e-3_dp, 0.0_dp, 0.02_dp, st)
    call vort_init_beta_vortex(s1, 6.0_dp, 0.65_dp)
    call vort_init_beta_vortex(s2, 6.0_dp, 0.65_dp)
    call vort_centroid(s1, x0, y0)
    do step = 1, 90
      call vort_step(s1)
      if (step <= 20) call vort_step(s2)
      if (step == 20) then
        call expect(vort_checksum(s1) == vort_checksum(s2), 'barotropic vorticity is bitwise deterministic')
      end if
    end do
    call vort_centroid(s1, x1, y1)
    dx = x1 - x0; dy = y1 - y0
    write(output_unit, '(a,f8.4,a,f8.4)') '[beta-drift 48x48] dx=', dx, ' dy=', dy
    call expect(dx < -0.02_dp .and. dy > 0.02_dp, &
         'cyclonic vortex (zeta>0, beta>0) drifts northwest (dx<0, dy>0)')
    call vort_destroy(s1)
    call vort_destroy(s2)

    ! 2. Inviscid RK4 + Arakawa energy and enstrophy conservation.
    call vort_init(s1, 32, 32, 2.0_dp * PI_DP, 0.0_dp, 0.0_dp, 0.0_dp, 0.01_dp, st)
    call vort_init_beta_vortex(s1, 3.0_dp, 0.7_dp)
    call vort_invariants(s1, c0, ke0, en0)
    do step = 1, 40
      call vort_step(s1)
    end do
    call vort_invariants(s1, c1, ke1, en1)
    call expect(abs(c1 - c0) <= 1.0e-12_dp, 'inviscid RK4 conserves circulation')
    call expect(abs(ke1 - ke0) / max(ke0, 1.0e-30_dp) <= 1.0e-6_dp, 'inviscid RK4 conserves energy <= 1e-6')
    call expect(abs(en1 - en0) / max(en0, 1.0e-30_dp) <= 1.0e-6_dp, 'inviscid RK4 conserves enstrophy <= 1e-6')
    call vort_destroy(s1)
  end subroutine test_beta_drift_and_invariants

  !> Melander-Zabusky-McWilliams (1988) critical Fujiwhara merger oracle:
  !> symmetric equal-sign vortices merge for d/r0 = 2.4 < 3.3 and orbit cleanly for d/r0 = 5.0 > 3.3.
  subroutine test_fujiwhara_critical_merger()
    type(vort_sim_t) :: s_close, s_far
    type(status_t) :: st
    real(dp) :: zmid_c0, zmid_c1, zmax_c, zmid_f1, zmax_f, c0, ke0, en0
    integer :: step, ic, jc

    call vort_init(s_close, 64, 64, 2.0_dp * PI_DP, 0.0_dp, 1.5e-3_dp, 0.0_dp, 0.015_dp, st)
    call expect(status_is_ok(st), 'vort_init Fujiwhara close pair')
    call vort_init(s_far, 64, 64, 2.0_dp * PI_DP, 0.0_dp, 1.5e-3_dp, 0.0_dp, 0.015_dp, st)
    call expect(status_is_ok(st), 'vort_init Fujiwhara wide pair')

    call vort_init_fujiwhara_preset(s_close, sep_ratio=2.4_dp, amp_in=12.0_dp)
    call vort_init_fujiwhara_preset(s_far, sep_ratio=5.0_dp, amp_in=12.0_dp)

    ic = s_close%nx / 2 + 1
    jc = s_close%ny / 2 + 1
    zmid_c0 = s_close%zeta(ic, jc) / max(1.0e-12_dp, maxval(s_close%zeta))

    do step = 1, 260
      call vort_step(s_close)
      call vort_step(s_far)
    end do

    zmax_c = max(1.0e-12_dp, maxval(s_close%zeta))
    zmax_f = max(1.0e-12_dp, maxval(s_far%zeta))
    zmid_c1 = s_close%zeta(ic, jc) / zmax_c
    zmid_f1 = s_far%zeta(ic, jc) / zmax_f

    write(output_unit, '(a,f6.3,a,f6.3,a,f6.3)') &
         '[Fujiwhara 64x64] center/max: d=2.4r0 t=0 -> ', zmid_c0, &
         ' merged -> ', zmid_c1, '  |  d=5.0r0 -> ', zmid_f1

    call expect(zmid_c0 < 0.30_dp, 'Fujiwhara close pair starts as two separated cores')
    call expect(zmid_c1 > 0.55_dp, 'Fujiwhara d/r0=2.4 < 3.3 merges into a single central core')
    call expect(zmid_f1 < 0.15_dp, 'Fujiwhara d/r0=5.0 > 3.3 orbits without merging')

    ! Verify live swirl pulse preserves zero mean circulation.
    call vort_inject_pulse(s_far)
    call vort_invariants(s_far, c0, ke0, en0)
    call expect(abs(c0) <= 1.0e-11_dp .and. ke0 > 0.0_dp .and. en0 > 0.0_dp, &
         'vort_inject_pulse preserves zero net circulation')

    call vort_destroy(s_close)
    call vort_destroy(s_far)
  end subroutine test_fujiwhara_critical_merger

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_vorticity
