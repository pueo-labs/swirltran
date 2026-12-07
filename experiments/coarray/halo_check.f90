!> Early coarray toolchain check (issue #10).
!>
!> Pure standard Fortran 2018 (zero C, zero MPI, zero OpenMP). Performs a 1D
!> row-slab periodic north/south halo exchange across all coarray images,
!> checks every received halo cell bit-for-bit, measures per-image halo
!> latency (us/exchange) and bandwidth (MB/s), and prints PASS or FAIL.
!>
!> Build examples:
!>   gfortran -std=f2018 -O3 -fcoarray=single experiments/coarray/halo_check.f90 -o /tmp/halo_single
!>   gfortran -std=f2018 -O3 -fcoarray=lib experiments/coarray/halo_check.f90 -lcaf_shmem -o /tmp/halo_shmem
!>   GFORTRAN_NUM_IMAGES=4 /tmp/halo_shmem
program coarray_halo_check
  use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit, &
       compiler_version, compiler_options
  implicit none

  integer, parameter :: NX = 512, NY_LOC = 64, N_EXCH = 2000
  real(real64), allocatable :: u(:, :)[:]
  integer :: me, nimg, north, south, i, j, k, errs
  integer(int64) :: c0, c1, crate
  real(real64) :: expected, elapsed_s, us_per_exch, mb_per_s
  real(real64) :: bytes_per_exch

  me = this_image()
  nimg = num_images()
  north = merge(1, me + 1, me == nimg)
  south = merge(nimg, me - 1, me == 1)

  allocate(u(NX, 0:NY_LOC + 1)[*])

  ! Initialize interior cells with deterministic per-(image, i, j) fingerprint.
  do j = 1, NY_LOC
    do i = 1, NX
      u(i, j) = real(me * 1000000 + j * 1000 + i, real64)
    end do
  end do
  u(:, 0) = -1.0_real64
  u(:, NY_LOC + 1) = -1.0_real64

  sync all

  ! Warm-up exchange + exact bit-for-bit halo verification.
  u(:, 0) = u(:, NY_LOC)[south]
  u(:, NY_LOC + 1) = u(:, 1)[north]
  sync all

  errs = 0
  do i = 1, NX
    expected = real(south * 1000000 + NY_LOC * 1000 + i, real64)
    if (u(i, 0) /= expected) errs = errs + 1
    expected = real(north * 1000000 + 1 * 1000 + i, real64)
    if (u(i, NY_LOC + 1) /= expected) errs = errs + 1
  end do

  ! Timed periodic halo exchange loop (2 * NX * 8 bytes moved per image per exchange).
  call system_clock(count_rate=crate)
  sync all
  call system_clock(c0)
  do k = 1, N_EXCH
    u(1, 1) = u(1, 1) + 1.0e-12_real64
    u(:, 0) = u(:, NY_LOC)[south]
    u(:, NY_LOC + 1) = u(:, 1)[north]
    sync all
  end do
  call system_clock(c1)

  elapsed_s = max(1.0e-9_real64, real(c1 - c0, real64) / real(crate, real64))
  us_per_exch = 1.0e6_real64 * elapsed_s / real(N_EXCH, real64)
  bytes_per_exch = real(2 * NX * 8, real64)
  mb_per_s = (bytes_per_exch * real(N_EXCH, real64) * 1.0e-6_real64) / elapsed_s

  if (me == 1) then
    write(output_unit, '(a,i0,a,i0,a,i0,a,i0)') &
         'coarray_halo_check: images=', nimg, ' slab=', NX, 'x', NY_LOC, ' exch=', N_EXCH
    write(output_unit, '(a,f8.3,a,es10.3,a)') &
         'per_image_latency=', us_per_exch, ' us/exch   halo_bw=', mb_per_s, ' MB/s'
    write(output_unit, '(a,a)') 'compiler: ', compiler_version()
    write(output_unit, '(a,a)') 'options:  ', compiler_options()
    if (errs == 0) then
      write(output_unit, '(a)') 'verdict: PASS'
    else
      write(output_unit, '(a,i0)') 'verdict: FAIL errs=', errs
    end if
  end if

  deallocate(u)
  if (errs /= 0) error stop 1
end program coarray_halo_check
