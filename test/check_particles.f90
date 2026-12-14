!> Wave 19 verification suite for RK2 Lagrangian particle drifter advection
!> (exact solid-body rotation orbit preservation, 2nd-order convergence, and splat bounds).
program check_particles
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_particles, only: TRAIL_LEN, particle_cloud_t, particles_init, &
       particles_destroy, particles_step_psi, particles_splat, particles_splat_rgb
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures

  failures = 0
  call test_solid_body_rk2_convergence()
  call test_splat_bounds_and_visibility()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_particles: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_particles: ', failures, ' failed'
    error stop 1
  end if

contains

  !> Advect a particle ring through one full solid-body revolution (T = 2*pi/omega)
  !> via psi(x, y) = 0.5*omega*((x-xc)^2 + (y-yc)^2) and verify RK2 2nd-order convergence.
  subroutine test_solid_body_rk2_convergence()
    integer, parameter :: N = 48
    real(dp) :: psi(N, N), h, xc, yc, x, y, omega, t_rev
    real(dp) :: err_coarse, err_fine, order_p
    integer :: i, j

    h = 1.0_dp / real(N, dp)
    xc = 0.5_dp * real(N + 1, dp) * h
    yc = 0.5_dp * real(N + 1, dp) * h
    omega = 1.0_dp
    t_rev = 2.0_dp * PI_DP / omega

    do j = 1, N
      y = real(j, dp) * h
      do i = 1, N
        x = real(i, dp) * h
        psi(i, j) = 0.5_dp * omega * ((x - xc)**2 + (y - yc)**2)
      end do
    end do

    err_coarse = run_orbit_error(psi, N, h, t_rev, 120)
    err_fine   = run_orbit_error(psi, N, h, t_rev, 240)
    order_p = log(err_coarse / max(1.0e-15_dp, err_fine)) / log(2.0_dp)

    write(output_unit, '(a,es10.3,a,es10.3,a,f5.2)') &
         '[RK2 orbit 2pi] err_120=', err_coarse, '  err_240=', err_fine, '  order_p=', order_p

    call expect(err_fine <= 2.0e-2_dp, 'RK2 orbit error after full 2*pi rotation <= 0.02 cells')
    call expect(order_p >= 1.85_dp, 'RK2 Lagrangian advector achieves 2nd-order convergence (p >= 1.85)')
  end subroutine test_solid_body_rk2_convergence

  function run_orbit_error(psi, n, h, t_rev, nsteps) result(max_err)
    integer, intent(in) :: n, nsteps
    real(dp), intent(in) :: psi(n, n), h, t_rev
    real(dp) :: max_err, dt, x0(4), y0(4), r0, ang
    type(particle_cloud_t) :: pc
    integer :: k, s

    call particles_init(pc, 4, n, n, 7_i64, max_age=0)
    r0 = 0.22_dp * real(n, dp)
    do k = 1, 4
      ang = 0.5_dp * PI_DP * real(k - 1, dp)
      x0(k) = 0.5_dp * real(n + 1, dp) + r0 * cos(ang)
      y0(k) = 0.5_dp * real(n + 1, dp) + r0 * sin(ang)
      pc%x(k) = x0(k); pc%y(k) = y0(k)
      pc%x_prev(k) = x0(k); pc%y_prev(k) = y0(k)
    end do

    dt = t_rev / real(nsteps, dp)
    do s = 1, nsteps
      call particles_step_psi(pc, psi, n, n, h, dt, periodic=.false., respawn=.false.)
    end do

    max_err = 0.0_dp
    do k = 1, 4
      max_err = max(max_err, hypot(pc%x(k) - x0(k), pc%y(k) - y0(k)))
    end do
    call particles_destroy(pc)
  end function run_orbit_error

  subroutine test_splat_bounds_and_visibility()
    type(particle_cloud_t) :: pc
    real(sp) :: disp(32, 24)
    real(dp) :: psi(32, 24)
    integer :: rgb(3, 32, 24), i, j, s

    call particles_init(pc, 64, 32, 24, 42_i64)
    disp = 0.1_sp
    call particles_splat(pc, disp, 32, 24, flip_y=.true., gain=0.45_sp)
    call expect(minval(disp) >= 0.0_sp .and. maxval(disp) <= 1.0_sp, &
         'particles_splat keeps display field strictly in [0, 1]')
    call expect(maxval(disp) > 0.45_sp .and. count(disp > 0.2_sp) >= 32, &
         'particles_splat illuminates visible drifter sparks on canvas')

    ! Wave 30: multi-vertex trail ring buffer + anti-aliased RGB ribbon splat.
    do j = 1, 24
      do i = 1, 32
        psi(i, j) = 0.2_dp * real(j, dp)
      end do
    end do
    do s = 1, 5
      call particles_step_psi(pc, psi, 32, 24, 1.0_dp / 24.0_dp, 0.02_dp, periodic=.true.)
    end do
    call expect(all(pc%h_len >= 2) .and. all(pc%h_len <= TRAIL_LEN), &
         'particle trail ring buffer tracks multi-step history')
    rgb = 10
    call particles_splat_rgb(pc, rgb, 32, 24, [255, 220, 120], flip_y=.true., gain=0.80_sp)
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255 .and. maxval(rgb(1, :, :)) > 60, &
         'particles_splat_rgb paints bounded luminous anti-aliased RGB ribbons')
    call particles_destroy(pc)
  end subroutine test_splat_bounds_and_visibility

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_particles
