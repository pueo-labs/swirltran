!> GPU offload spike for standard Fortran 2018 do concurrent (issue #14).
!>
!> Zero OpenMP directives, zero OpenACC, zero CUDA, zero C bindings. Runs the
!> exact same stride-2 red-black SOR + 5-point diffusion kernel in explicit
!> loops (CPU reference) and do concurrent (offloadable via compile-only flags),
!> reports MCUPS and short-horizon drift against the CPU reference.
!>
!> Compile-only offload starting points (checked Dec 2026):
!>   NVIDIA (nvfortran 26.11): nvfortran -O3 -stdpar=gpu dc_offload_spike.f90
!>   Intel  (ifx 2026):        ifx -O3 -fiopenmp -fopenmp-targets=spir64 -fopenmp-target-do-concurrent dc_offload_spike.f90
!>   AMD    (flang 23.1.7):    flang -O3 -fopenmp -fdo-concurrent-to-openmp=device --offload-arch=<arch> dc_offload_spike.f90
!>   CPU ref (gfortran 16.2):  gfortran -std=f2018 -O3 dc_offload_spike.f90
program dc_offload_spike
  use, intrinsic :: iso_fortran_env, only: real32, real64, int64, output_unit, &
       compiler_version, compiler_options
  implicit none

  integer, parameter :: NX = 512, NY = 512, STEPS = 10, N_SOR = 20, REPS = 5
  real(real32), allocatable :: p_ref(:, :), p_dc(:, :), rhs(:, :)
  real(real64) :: times(REPS), med_s, mcups, rel_l2, ref_nrm, max_abs
  real(real32) :: h, h2, om, om1
  integer(int64) :: c0, c1, crate
  integer :: i, j, k, c, r, s, ic, half_x
  real(real64), parameter :: PI = 3.14159265358979323846_real64

  allocate(p_ref(NX, NY), p_dc(NX, NY), rhs(NX, NY))
  h = 1.0_real32 / real(NY, real32)
  h2 = h * h
  om = real(2.0_real64 / (1.0_real64 + sin(PI / real(NX, real64))), real32)
  om1 = 1.0_real32 - om
  half_x = NX / 2

  do j = 1, NY
    do i = 1, NX
      rhs(i, j) = real(sin(2.0_real64 * PI * real(i, real64) / real(NX, real64)) * &
                       cos(2.0_real64 * PI * real(j, real64) / real(NY, real64)), real32)
    end do
  end do

  ! 1. Explicit-loop CPU reference.
  p_ref = 0.0_real32
  do s = 1, STEPS
    do k = 1, N_SOR
      do c = 0, 1
        do j = 2, NY - 1
          do i = 2 + mod(j + c, 2), NX - 1, 2
            p_ref(i, j) = om1 * p_ref(i, j) + om * 0.25_real32 * ( &
                 p_ref(i - 1, j) + p_ref(i + 1, j) + p_ref(i, j - 1) + p_ref(i, j + 1) - &
                 h2 * rhs(i, j))
          end do
        end do
      end do
    end do
  end do

  ! 2. do concurrent kernel (warm-up + REPS timed runs, state kept resident).
  p_dc = 0.0_real32
  do k = 1, 2
    do c = 0, 1
      do concurrent (j = 2:NY - 1, ic = 1:half_x - 1) local(i)
        i = 2 * ic + mod(j + c, 2)
        p_dc(i, j) = om1 * p_dc(i, j) + om * 0.25_real32 * ( &
             p_dc(i - 1, j) + p_dc(i + 1, j) + p_dc(i, j - 1) + p_dc(i, j + 1) - &
             h2 * rhs(i, j))
      end do
    end do
  end do

  call system_clock(count_rate=crate)
  do r = 1, REPS
    p_dc = 0.0_real32
    call system_clock(c0)
    do s = 1, STEPS
      do k = 1, N_SOR
        do c = 0, 1
          do concurrent (j = 2:NY - 1, ic = 1:half_x - 1) local(i)
            i = 2 * ic + mod(j + c, 2)
            p_dc(i, j) = om1 * p_dc(i, j) + om * 0.25_real32 * ( &
                 p_dc(i - 1, j) + p_dc(i + 1, j) + p_dc(i, j - 1) + p_dc(i, j + 1) - &
                 h2 * rhs(i, j))
          end do
        end do
      end do
    end do
    call system_clock(c1)
    times(r) = max(1.0e-9_real64, real(c1 - c0, real64) / real(crate, real64))
  end do

  ! Insertion sort for median.
  do i = 2, REPS
    med_s = times(i)
    j = i - 1
    do while (j >= 1)
      if (times(j) <= med_s) exit
      times(j + 1) = times(j)
      j = j - 1
    end do
    times(j + 1) = med_s
  end do
  med_s = times((REPS + 1) / 2)
  mcups = (real(NX, real64) * real(NY, real64) * real(STEPS, real64) * 1.0e-6_real64) / med_s

  ref_nrm = max(sqrt(sum(real(p_ref, real64)**2)), 1.0e-30_real64)
  rel_l2 = sqrt(sum((real(p_dc, real64) - real(p_ref, real64))**2)) / ref_nrm
  max_abs = maxval(abs(real(p_dc, real64) - real(p_ref, real64)))

  write(output_unit, '(a,i0,a,i0,a,i0,a,i0)') &
       'dc_offload_spike: grid=', NX, 'x', NY, ' steps=', STEPS, ' sor=', N_SOR
  write(output_unit, '(a,f8.2,a,es10.3,a,es10.3)') &
       'median_mcups=', mcups, '  rel_l2_drift=', rel_l2, '  max_abs_drift=', max_abs
  write(output_unit, '(a,a)') 'compiler: ', compiler_version()
  write(output_unit, '(a,a)') 'options:  ', compiler_options()
  if (rel_l2 <= 1.0e-5_real64) then
    write(output_unit, '(a)') 'verdict: PASS'
  else
    write(output_unit, '(a)') 'verdict: FAIL'
    error stop 1
  end if
  deallocate(p_ref, p_dc, rhs)
end program dc_offload_spike
