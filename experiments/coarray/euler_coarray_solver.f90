!> Coarray 1D Euler smoke (Wave 57). Not part of the default build or fpm test.
!>
!> Standard Fortran 2018. One conserved slab per image (density, momentum,
!> total energy), a one-cell periodic halo through coarrays, and
!> Lax-Friedrichs. With one image the halo is copied from that image's own
!> ends. Prints the conserved mass and PASS when mass is conserved and
!> density stays positive.
!>
!> Build examples:
!>   gfortran -std=f2018 -O3 -fcoarray=single experiments/coarray/euler_coarray_solver.f90 -o /tmp/euler_caf
!>   gfortran -std=f2018 -O3 -fcoarray=lib experiments/coarray/euler_coarray_solver.f90 -lcaf_shmem -o /tmp/euler_caf
program euler_coarray_solver
  use, intrinsic :: iso_fortran_env, only: real64, output_unit, error_unit
  implicit none

  integer, parameter :: NLOC = 64, NSTEPS = 40
  real(real64), parameter :: GAMMA = 1.4_real64
  real(real64), allocatable :: q(:, :)[:]
  real(real64), allocatable :: flux(:, :), qn(:, :)
  real(real64) :: mass0, mass1, rho, mx, en, uu, pp, dx, dt, cfl_speed
  real(real64) :: mass_here[*]
  integer :: me, nimg, north, south, i, ig, ntot, step, v
  logical :: ok

  me = this_image()
  nimg = num_images()
  ntot = NLOC * nimg
  north = merge(1, me + 1, me == nimg)
  south = merge(nimg, me - 1, me == 1)
  dx = 1.0_real64 / real(ntot, real64)
  cfl_speed = 2.0_real64
  dt = 0.25_real64 * dx / cfl_speed

  allocate(q(3, 0:NLOC + 1)[*])
  allocate(flux(3, 0:NLOC + 1), qn(3, NLOC))

  ! Classic Sod states on a periodic line, so the domain has two interfaces.
  do i = 1, NLOC
    ig = (me - 1) * NLOC + i
    if (ig <= ntot / 2) then
      rho = 1.0_real64
      pp = 1.0_real64
    else
      rho = 0.125_real64
      pp = 0.1_real64
    end if
    q(1, i) = rho
    q(2, i) = 0.0_real64
    q(3, i) = pp / (GAMMA - 1.0_real64)
  end do
  q(:, 0) = 0.0_real64
  q(:, NLOC + 1) = 0.0_real64
  sync all

  mass_here = sum(q(1, 1:NLOC))
  sync all
  mass0 = 0.0_real64
  if (me == 1) then
    do i = 1, nimg
      mass0 = mass0 + mass_here[i]
    end do
  end if

  ok = .true.
  do step = 1, NSTEPS
    q(:, 0) = q(:, NLOC)[south]
    q(:, NLOC + 1) = q(:, 1)[north]
    sync all
    if (minval(q(1, 0:NLOC + 1)) <= 0.0_real64) then
      ok = .false.
      exit
    end if
    do i = 0, NLOC + 1
      rho = q(1, i)
      mx = q(2, i)
      en = q(3, i)
      uu = mx / rho
      pp = (GAMMA - 1.0_real64) * (en - 0.5_real64 * rho * uu * uu)
      flux(1, i) = mx
      flux(2, i) = mx * uu + pp
      flux(3, i) = (en + pp) * uu
    end do
    do i = 1, NLOC
      do v = 1, 3
        qn(v, i) = 0.5_real64 * (q(v, i - 1) + q(v, i + 1)) - &
             0.5_real64 * (dt / dx) * (flux(v, i + 1) - flux(v, i - 1))
      end do
    end do
    q(:, 1:NLOC) = qn(:, 1:NLOC)
    if (minval(q(1, 1:NLOC)) <= 0.0_real64) then
      ok = .false.
      exit
    end if
    sync all
  end do
  sync all

  mass_here = sum(q(1, 1:NLOC))
  sync all
  if (me == 1) then
    mass1 = 0.0_real64
    do i = 1, nimg
      mass1 = mass1 + mass_here[i]
      if (mass_here[i] <= 0.0_real64) ok = .false.
    end do
    write(output_unit, '(a,i0,a,i0,a,es16.8,a,es16.8)') &
         'euler_coarray_solver: images=', nimg, ' cells=', ntot, &
         ' mass0=', mass0, ' mass1=', mass1
    if (ok .and. abs(mass1 - mass0) <= 1.0e-8_real64 * max(1.0_real64, abs(mass0))) then
      write(output_unit, '(a)') 'verdict: PASS'
    else
      write(error_unit, '(a)') 'verdict: FAIL'
      error stop 1
    end if
  end if
end program euler_coarray_solver
