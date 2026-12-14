!> Wave 7 / Wave 32 multi-image coarray 2D MAC fluid solver (ROADMAP Wave 7 & 32).
!>
!> Pure standard Fortran 2018 coarrays (zero C, zero MPI, zero OpenMP).
!> Decomposes the Wave 3 2D staggered MAC projection + 20-sweep red-black SOR
!> + FTCS diffusion step across num_images() 1D row slabs with periodic
!> north/south coindexed halo exchange via point-to-point sync images (avoiding
!> global sync all barriers on every sweep) plus Fortran 2018 co_sum / co_max
!> collective verification.
!>
!> Note: uses allocatable coarrays with direct coindexed access (avoiding
!> explicit-shape dummy coarray bounds, which trigger an internal compiler
!> error in GCC 16.2.0's _caf_accessor generator).
!>
!> Build & run (GCC 16.2+):
!>   gfortran -std=f2018 -O3 -fcoarray=lib experiments/coarray/mac_coarray_solver.f90 \
!>     -lcaf_shmem -o /tmp/mac_coarray
!>   GFORTRAN_NUM_IMAGES=2 /tmp/mac_coarray
!>   GFORTRAN_NUM_IMAGES=4 /tmp/mac_coarray
program mac_coarray_solver
  use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit, &
       compiler_version, compiler_options
  implicit none

  real(real64), parameter :: PI_DP = 3.14159265358979323846_real64
  integer, parameter :: N_SOR = 20, N_REPS = 5

  integer :: me, nimg
  real(real64) :: rel_err

  me = this_image()
  nimg = num_images()

  if (me == 1) then
    write(output_unit, '(a)') '================================================================================'
    write(output_unit, '(a,i0,a)') 'SWIRLTRAN WAVE 7 COARRAY MAC SOLVER (', nimg, ' image(s), real64)'
    write(output_unit, '(a,a)') 'compiler: ', compiler_version()
    write(output_unit, '(a,a)') 'options:  ', compiler_options()
    write(output_unit, '(a)') '--------------------------------------------------------------------------------'
  end if

  ! 1. Exact parity check vs serial single-image do-concurrent reference (64x64, 5 steps).
  call verify_vs_serial(64, 64, 5, rel_err)
  if (me == 1) then
    write(output_unit, '(a,es10.3,a,a)') &
         '[parity 64x64 vs serial do_concurrent] rel_L2=', rel_err, '  verdict=', &
         merge('PASS', 'FAIL', rel_err <= 1.0e-12_real64)
  end if
  if (rel_err > 1.0e-12_real64) error stop 1

  ! 2. Fixed-size strong-scaling series: 512x512 total grid across all images.
  call bench_series('fixed_512x512', 512, 512, 12)

  ! 3. Growing-size weak-scaling series: 512 x (128 * nimg) (constant slab/image).
  call bench_series('weak_512x128n', 512, 128 * nimg, 12)

  ! 4. Fortran 2018 collective co_sum / co_max verification across all images.
  call verify_collectives()

  if (me == 1) then
    write(output_unit, '(a)') '================================================================================'
  end if

contains

  !> Point-to-point neighbor synchronization (replaces global sync all on halo exchanges).
  subroutine sync_neighbors(south, north)
    integer, intent(in) :: south, north
    if (nimg <= 1) then
      return
    else if (south == north) then
      sync images([south])
    else
      sync images([south, north])
    end if
  end subroutine sync_neighbors

  !> Verify Fortran 2018 co_sum / co_max collectives across all active images.
  subroutine verify_collectives()
    integer :: got_sum, got_max, expected_sum

    got_sum = me
    got_max = me
    call co_sum(got_sum)
    call co_max(got_max)
    expected_sum = nimg * (nimg + 1) / 2
    if (got_sum /= expected_sum .or. got_max /= nimg) error stop 2
    if (me == 1) then
      write(output_unit, '(a,i0,a,i0,a)') &
           '[Fortran 2018 co_sum/co_max] sum=', got_sum, ' max=', got_max, ' -> PASS'
    end if
  end subroutine verify_collectives

  subroutine init_slab_arrays(u, v, p, q, nx, ny_loc, ny_glob, j_off)
    integer, intent(in) :: nx, ny_loc, ny_glob, j_off
    real(real64), intent(out) :: u(0:nx, 0:ny_loc + 1), v(nx, 0:ny_loc + 1)
    real(real64), intent(out) :: p(nx, 0:ny_loc + 1), q(nx, 0:ny_loc + 1)
    integer :: i, j, jg
    real(real64) :: kx, ky, x, y

    kx = 2.0_real64 * PI_DP / real(nx, real64)
    ky = 2.0_real64 * PI_DP / real(ny_glob, real64)
    u = 0.0_real64; v = 0.0_real64; p = 0.0_real64; q = 0.0_real64
    do j = 1, ny_loc
      jg = j_off + j
      y = (real(jg, real64) - 0.5_real64) * ky
      do i = 1, nx
        x = (real(i, real64) - 0.5_real64) * kx
        u(i, j) =  sin(x) * cos(y) + 0.15_real64 * sin(2.0_real64 * x)
        v(i, j) = -cos(x) * sin(y) + 0.10_real64 * cos(2.0_real64 * y)
        q(i, j) =  0.5_real64 + 0.4_real64 * sin(x) * sin(y)
      end do
      u(0, j) = u(nx, j)
    end do
  end subroutine init_slab_arrays

  !> Exact single-image serial do_concurrent baseline on full (nx, ny) grid.
  subroutine serial_mac_step(u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, omega)
    integer, intent(in) :: nx, ny
    real(real64), intent(inout) :: u(0:nx, 0:ny + 1), v(nx, 0:ny + 1)
    real(real64), intent(inout) :: p(nx, 0:ny + 1), q(nx, 0:ny + 1)
    real(real64), intent(out) :: div(nx, ny), q_tmp(nx, ny)
    real(real64), intent(in) :: h, dt, d_diff, omega
    integer :: i, j, k, col, im, ip
    real(real64) :: inv_h, h2, sc, s_val

    inv_h = 1.0_real64 / h
    h2 = h * h
    sc = dt / h

    v(:, 0) = v(:, ny); v(:, ny + 1) = v(:, 1)
    do concurrent (j = 1:ny, i = 1:nx)
      div(i, j) = ((u(i, j) - u(i - 1, j)) + (v(i, j) - v(i, j - 1))) * inv_h / dt
    end do

    do k = 1, N_SOR
      do col = 0, 1
        p(:, 0) = p(:, ny); p(:, ny + 1) = p(:, 1)
        do concurrent (j = 1:ny, i = 1:nx) local(im, ip, s_val)
          if (mod(i + j, 2) == col) then
            im = i - 1; if (im < 1) im = nx
            ip = i + 1; if (ip > nx) ip = 1
            s_val = 0.25_real64 * (p(im, j) + p(ip, j) + p(i, j - 1) + p(i, j + 1) - h2 * div(i, j))
            p(i, j) = p(i, j) + omega * (s_val - p(i, j))
          end if
        end do
      end do
    end do

    p(:, 0) = p(:, ny); p(:, ny + 1) = p(:, 1)
    do concurrent (j = 1:ny, i = 1:nx) local(ip)
      ip = i + 1; if (ip > nx) ip = 1
      u(i, j) = u(i, j) - sc * (p(ip, j) - p(i, j))
      v(i, j) = v(i, j) - sc * (p(i, j + 1) - p(i, j))
    end do
    u(0, 1:ny) = u(nx, 1:ny)

    q(:, 0) = q(:, ny); q(:, ny + 1) = q(:, 1)
    do concurrent (j = 1:ny, i = 1:nx) local(im, ip)
      im = i - 1; if (im < 1) im = nx
      ip = i + 1; if (ip > nx) ip = 1
      q_tmp(i, j) = q(i, j) + d_diff * (q(im, j) + q(ip, j) + q(i, j - 1) + q(i, j + 1) - 4.0_real64 * q(i, j))
    end do
    q(:, 1:ny) = q_tmp(:, 1:ny)
  end subroutine serial_mac_step

  subroutine verify_vs_serial(nx, ny, steps, rel_err)
    integer, intent(in) :: nx, ny, steps
    real(real64), intent(out) :: rel_err
    integer :: ny_loc, j_off, south, north, s, img, j0, j1, i, j, k, col, im, ip, jg
    real(real64) :: h, dt, d_diff, omega, inv_h, h2, sc, s_val, num2, den2
    real(real64), allocatable :: u(:,:), div(:,:), q_tmp(:,:)
    real(real64), allocatable :: v(:,:)[:], p(:,:)[:], q(:,:)[:]
    real(real64), allocatable :: us(:,:), vs(:,:), ps(:,:), divs(:,:), qs(:,:), qts(:,:)

    ny_loc = ny / nimg
    j_off = (me - 1) * ny_loc
    south = merge(nimg, me - 1, me == 1)
    north = merge(1, me + 1, me == nimg)
    h = 1.0_real64 / real(ny, real64)
    inv_h = 1.0_real64 / h; h2 = h * h
    dt = 0.01_real64; d_diff = 0.05_real64; sc = dt / h
    omega = 2.0_real64 / (1.0_real64 + sin(2.0_real64 * PI_DP / real(max(nx, ny), real64)))

    allocate(u(0:nx, 0:ny_loc + 1), div(nx, ny_loc), q_tmp(nx, ny_loc))
    allocate(v(nx, 0:ny_loc + 1)[*], p(nx, 0:ny_loc + 1)[*], q(nx, 0:ny_loc + 1)[*])
    call init_slab_arrays(u, v, p, q, nx, ny_loc, ny, j_off)

    do s = 1, steps
      call sync_neighbors(south, north)
      v(:, 0) = v(:, ny_loc)[south]
      v(:, ny_loc + 1) = v(:, 1)[north]
      call sync_neighbors(south, north)
      do concurrent (j = 1:ny_loc, i = 1:nx)
        div(i, j) = ((u(i, j) - u(i - 1, j)) + (v(i, j) - v(i, j - 1))) * inv_h / dt
      end do
      do k = 1, N_SOR
        do col = 0, 1
          call sync_neighbors(south, north)
          p(:, 0) = p(:, ny_loc)[south]
          p(:, ny_loc + 1) = p(:, 1)[north]
          call sync_neighbors(south, north)
          do concurrent (j = 1:ny_loc, i = 1:nx) local(jg, im, ip, s_val)
            jg = j_off + j
            if (mod(i + jg, 2) == col) then
              im = i - 1; if (im < 1) im = nx
              ip = i + 1; if (ip > nx) ip = 1
              s_val = 0.25_real64 * (p(im, j) + p(ip, j) + p(i, j - 1) + p(i, j + 1) - h2 * div(i, j))
              p(i, j) = p(i, j) + omega * (s_val - p(i, j))
            end if
          end do
        end do
      end do
      call sync_neighbors(south, north)
      p(:, 0) = p(:, ny_loc)[south]
      p(:, ny_loc + 1) = p(:, 1)[north]
      call sync_neighbors(south, north)
      do concurrent (j = 1:ny_loc, i = 1:nx) local(ip)
        ip = i + 1; if (ip > nx) ip = 1
        u(i, j) = u(i, j) - sc * (p(ip, j) - p(i, j))
        v(i, j) = v(i, j) - sc * (p(i, j + 1) - p(i, j))
      end do
      u(0, 1:ny_loc) = u(nx, 1:ny_loc)
      call sync_neighbors(south, north)
      q(:, 0) = q(:, ny_loc)[south]
      q(:, ny_loc + 1) = q(:, 1)[north]
      call sync_neighbors(south, north)
      do concurrent (j = 1:ny_loc, i = 1:nx) local(im, ip)
        im = i - 1; if (im < 1) im = nx
        ip = i + 1; if (ip > nx) ip = 1
        q_tmp(i, j) = q(i, j) + d_diff * (q(im, j) + q(ip, j) + q(i, j - 1) + q(i, j + 1) - 4.0_real64 * q(i, j))
      end do
      q(:, 1:ny_loc) = q_tmp(:, 1:ny_loc)
    end do
    sync all

    rel_err = 0.0_real64
    if (me == 1) then
      allocate(us(0:nx, 0:ny + 1), vs(nx, 0:ny + 1), ps(nx, 0:ny + 1))
      allocate(divs(nx, ny), qs(nx, 0:ny + 1), qts(nx, ny))
      call init_slab_arrays(us, vs, ps, qs, nx, ny, ny, 0)
      do s = 1, steps
        call serial_mac_step(us, vs, ps, divs, qs, qts, nx, ny, h, dt, d_diff, omega)
      end do
      num2 = 0.0_real64; den2 = 0.0_real64
      do img = 1, nimg
        j0 = (img - 1) * ny_loc + 1
        j1 = img * ny_loc
        num2 = num2 + sum((p(:, 1:ny_loc)[img] - ps(:, j0:j1))**2) + &
                      sum((q(:, 1:ny_loc)[img] - qs(:, j0:j1))**2)
        den2 = den2 + sum(ps(:, j0:j1)**2) + sum(qs(:, j0:j1)**2)
      end do
      rel_err = sqrt(num2 / max(den2, 1.0e-30_real64))
      deallocate(us, vs, ps, divs, qs, qts)
    end if
    call co_broadcast(rel_err, source_image=1)
    deallocate(u, v, p, div, q, q_tmp)
  end subroutine verify_vs_serial

  subroutine bench_series(label, nx, ny, steps)
    character(len=*), intent(in) :: label
    integer, intent(in) :: nx, ny, steps
    integer :: ny_loc, j_off, south, north, r, s, i, j, k, col, im, ip, jg
    integer(int64) :: c0, c1, crate
    real(real64) :: h, dt, d_diff, omega, inv_h, h2, sc, s_val
    real(real64) :: cells, t_par(0:N_REPS), t_ser(N_REPS), ser_ms, par_ms
    real(real64) :: mcups_med, mcups_min, mcups_max, speedup
    real(real64), allocatable :: u(:,:), div(:,:), q_tmp(:,:)
    real(real64), allocatable :: v(:,:)[:], p(:,:)[:], q(:,:)[:]
    real(real64), allocatable :: us(:,:), vs(:,:), ps(:,:), divs(:,:), qs(:,:), qts(:,:)

    ny_loc = ny / nimg
    j_off = (me - 1) * ny_loc
    south = merge(nimg, me - 1, me == 1)
    north = merge(1, me + 1, me == nimg)
    h = 1.0_real64 / real(ny, real64)
    inv_h = 1.0_real64 / h; h2 = h * h
    dt = 0.01_real64; d_diff = 0.05_real64; sc = dt / h
    omega = 2.0_real64 / (1.0_real64 + sin(2.0_real64 * PI_DP / real(max(nx, ny), real64)))

    allocate(u(0:nx, 0:ny_loc + 1), div(nx, ny_loc), q_tmp(nx, ny_loc))
    allocate(v(nx, 0:ny_loc + 1)[*], p(nx, 0:ny_loc + 1)[*], q(nx, 0:ny_loc + 1)[*])

    call system_clock(count_rate=crate)
    do r = 0, N_REPS
      call init_slab_arrays(u, v, p, q, nx, ny_loc, ny, j_off)
      sync all
      call system_clock(c0)
      do s = 1, merge(1, steps, r == 0)
        call sync_neighbors(south, north)
        v(:, 0) = v(:, ny_loc)[south]
        v(:, ny_loc + 1) = v(:, 1)[north]
        call sync_neighbors(south, north)
        do concurrent (j = 1:ny_loc, i = 1:nx)
          div(i, j) = ((u(i, j) - u(i - 1, j)) + (v(i, j) - v(i, j - 1))) * inv_h / dt
        end do
        do k = 1, N_SOR
          do col = 0, 1
            call sync_neighbors(south, north)
            p(:, 0) = p(:, ny_loc)[south]
            p(:, ny_loc + 1) = p(:, 1)[north]
            call sync_neighbors(south, north)
            do concurrent (j = 1:ny_loc, i = 1:nx) local(jg, im, ip, s_val)
              jg = j_off + j
              if (mod(i + jg, 2) == col) then
                im = i - 1; if (im < 1) im = nx
                ip = i + 1; if (ip > nx) ip = 1
                s_val = 0.25_real64 * (p(im, j) + p(ip, j) + p(i, j - 1) + p(i, j + 1) - h2 * div(i, j))
                p(i, j) = p(i, j) + omega * (s_val - p(i, j))
              end if
            end do
          end do
        end do
        call sync_neighbors(south, north)
        p(:, 0) = p(:, ny_loc)[south]
        p(:, ny_loc + 1) = p(:, 1)[north]
        call sync_neighbors(south, north)
        do concurrent (j = 1:ny_loc, i = 1:nx) local(ip)
          ip = i + 1; if (ip > nx) ip = 1
          u(i, j) = u(i, j) - sc * (p(ip, j) - p(i, j))
          v(i, j) = v(i, j) - sc * (p(i, j + 1) - p(i, j))
        end do
        u(0, 1:ny_loc) = u(nx, 1:ny_loc)
        call sync_neighbors(south, north)
        q(:, 0) = q(:, ny_loc)[south]
        q(:, ny_loc + 1) = q(:, 1)[north]
        call sync_neighbors(south, north)
        do concurrent (j = 1:ny_loc, i = 1:nx) local(im, ip)
          im = i - 1; if (im < 1) im = nx
          ip = i + 1; if (ip > nx) ip = 1
          q_tmp(i, j) = q(i, j) + d_diff * (q(im, j) + q(ip, j) + q(i, j - 1) + q(i, j + 1) - 4.0_real64 * q(i, j))
        end do
        q(:, 1:ny_loc) = q_tmp(:, 1:ny_loc)
      end do
      sync all
      call system_clock(c1)
      t_par(r) = max(1.0e-9_real64, real(c1 - c0, real64) / real(crate, real64))
    end do

    if (me == 1) then
      allocate(us(0:nx, 0:ny + 1), vs(nx, 0:ny + 1), ps(nx, 0:ny + 1))
      allocate(divs(nx, ny), qs(nx, 0:ny + 1), qts(nx, ny))
      call init_slab_arrays(us, vs, ps, qs, nx, ny, ny, 0)
      call serial_mac_step(us, vs, ps, divs, qs, qts, nx, ny, h, dt, d_diff, omega)
      do r = 1, N_REPS
        call init_slab_arrays(us, vs, ps, qs, nx, ny, ny, 0)
        call system_clock(c0)
        do s = 1, steps
          call serial_mac_step(us, vs, ps, divs, qs, qts, nx, ny, h, dt, d_diff, omega)
        end do
        call system_clock(c1)
        t_ser(r) = max(1.0e-9_real64, real(c1 - c0, real64) / real(crate, real64))
      end do
      call sort_dp(t_ser, N_REPS)
      call sort_dp(t_par(1:N_REPS), N_REPS)
      cells = real(nx, real64) * real(ny, real64) * real(steps, real64)
      ser_ms = 1000.0_real64 * t_ser(3) / real(steps, real64)
      par_ms = 1000.0_real64 * t_par(3) / real(steps, real64)
      mcups_med = (cells * 1.0e-6_real64) / t_par(3)
      mcups_min = (cells * 1.0e-6_real64) / t_par(N_REPS)
      mcups_max = (cells * 1.0e-6_real64) / t_par(1)
      speedup = ser_ms / max(par_ms, 1.0e-9_real64)
      write(output_unit, '(a,1x,i0,a,i0,a,i0,a,f6.2,a,f6.2,a,f6.2,a,f6.2,a,f6.2,a,f5.2,a)') &
           label, nx, 'x', ny, ' imgs=', nimg, '  coarray=', par_ms, ' ms/step  serial_dc=', &
           ser_ms, ' ms/step  MCUPS=', mcups_med, ' [', mcups_min, '..', mcups_max, &
           ']  speedup=', speedup, 'x'
      deallocate(us, vs, ps, divs, qs, qts)
    end if
    sync all
    deallocate(u, v, p, div, q, q_tmp)
  end subroutine bench_series

  pure subroutine sort_dp(a, n)
    integer, intent(in) :: n
    real(real64), intent(inout) :: a(n)
    integer :: i, j
    real(real64) :: key
    do i = 2, n
      key = a(i)
      j = i - 1
      do while (j >= 1)
        if (a(j) <= key) exit
        a(j + 1) = a(j)
        j = j - 1
      end do
      a(j + 1) = key
    end do
  end subroutine sort_dp

end program mac_coarray_solver
