!> Wave 32 multi-image 2D-tile coarray thermal LBM (D2Q9 + D2Q5) solver.
!>
!> 100% standard Fortran 2018 coarrays (zero C, zero MPI, zero OpenMP).
!> Unlike iterative MAC SOR (which requires 2*N_SOR halo exchanges per step),
!> explicit pull-streamed LBM needs ONLY 1 halo exchange per timestep with
!> point-to-point sync images over a 2D [px, py] Cartesian image grid, delivering
!> near-linear strong and weak scaling across multi-core and multi-node HPC rigs.
!>
!> Build & run (GCC 16.2+):
!>   gfortran -std=f2018 -O3 -fcoarray=lib experiments/coarray/lbm_coarray_solver.f90 \
!>     -lcaf_shmem -o /tmp/lbm_coarray
!>   GFORTRAN_NUM_IMAGES=4 /tmp/lbm_coarray
program lbm_coarray_solver
  use, intrinsic :: iso_fortran_env, only: int64, real64, output_unit, &
       compiler_version, compiler_options
  implicit none

  real(real64), parameter :: PI_DP = 3.14159265358979323846_real64
  real(real64), parameter :: W0 = 4.0_real64 / 9.0_real64
  real(real64), parameter :: WA = 1.0_real64 / 9.0_real64
  real(real64), parameter :: WD = 1.0_real64 / 36.0_real64
  real(real64), parameter :: T0 = 1.0_real64 / 3.0_real64
  real(real64), parameter :: TA = 1.0_real64 / 6.0_real64
  integer, parameter :: N_REPS = 5

  integer :: me, nimg, px, py
  real(real64) :: rel_err, mass_drift

  me = this_image()
  nimg = num_images()
  call choose_2d_grid(nimg, px, py)

  if (me == 1) then
    write(output_unit, '(a)') '================================================================================'
    write(output_unit, '(a,i0,a,i0,a,i0,a)') &
         'SWIRLTRAN WAVE 32 2D-TILE COARRAY LBM (', nimg, ' image(s), ', px, 'x', py, ' grid, real64)'
    write(output_unit, '(a,a)') 'compiler: ', compiler_version()
    write(output_unit, '(a,a)') 'options:  ', compiler_options()
    write(output_unit, '(a)') '--------------------------------------------------------------------------------'
  end if

  ! 1. Exact parity & co_sum mass conservation check vs serial reference (64x64, 10 steps).
  call verify_lbm_vs_serial(64, 64, 10, px, py, rel_err, mass_drift)
  if (me == 1) then
    write(output_unit, '(a,es10.3,a,es10.3,a,a)') &
         '[parity 64x64 vs serial] rel_L2=', rel_err, '  mass_drift=', mass_drift, '  verdict=', &
         merge('PASS', 'FAIL', rel_err <= 1.0e-12_real64 .and. mass_drift <= 1.0e-12_real64)
  end if
  if (rel_err > 1.0e-12_real64 .or. mass_drift > 1.0e-12_real64) error stop 1

  ! 2. Strong-scaling fixed 512x512 benchmark (only 1 halo exchange per timestep!).
  call bench_lbm_coarray('fixed_512x512', 512, 512, 20, px, py)

  if (me == 1) then
    write(output_unit, '(a)') '================================================================================'
  end if

contains

  pure subroutine choose_2d_grid(n, px_out, py_out)
    integer, intent(in) :: n
    integer, intent(out) :: px_out, py_out
    integer :: d
    px_out = 1; py_out = n
    do d = int(sqrt(real(n, real64))), 1, -1
      if (mod(n, d) == 0) then
        px_out = d; py_out = n / d
        exit
      end if
    end do
  end subroutine choose_2d_grid

  pure integer function img_of(ix, iy, px_g, py_g) result(id)
    integer, intent(in) :: ix, iy, px_g, py_g
    integer :: wx, wy
    wx = modulo(ix - 1, px_g) + 1
    wy = modulo(iy - 1, py_g) + 1
    id = (wy - 1) * px_g + wx
  end function img_of

  !> Build deduplicated neighbor list for point-to-point sync images (8-connected periodic tile).
  subroutine sync_tile_neighbors(my_ix, my_iy, px_g, py_g)
    integer, intent(in) :: my_ix, my_iy, px_g, py_g
    integer :: nbrs(8), n_u, dx, dy, cand, k
    logical :: dup

    if (nimg <= 1) return
    n_u = 0
    do dy = -1, 1
      do dx = -1, 1
        if (dx == 0 .and. dy == 0) cycle
        cand = img_of(my_ix + dx, my_iy + dy, px_g, py_g)
        if (cand == me) cycle
        dup = .false.
        do k = 1, n_u
          if (nbrs(k) == cand) then; dup = .true.; exit; end if
        end do
        if (.not. dup) then
          n_u = n_u + 1
          nbrs(n_u) = cand
        end if
      end do
    end do
    if (n_u > 0) sync images(nbrs(1:n_u))
  end subroutine sync_tile_neighbors

  pure subroutine init_tile(f, g, nx_loc, ny_loc, nx_glob, ny_glob, i_off, j_off)
    integer, intent(in) :: nx_loc, ny_loc, nx_glob, ny_glob, i_off, j_off
    real(real64), intent(out) :: f(0:nx_loc + 1, 0:ny_loc + 1, 0:8)
    real(real64), intent(out) :: g(0:nx_loc + 1, 0:ny_loc + 1, 0:4)
    integer :: i, j
    real(real64) :: kx, ky, x, y, ux, uy, rho, tc, u2, ux3, uy3

    kx = 2.0_real64 * PI_DP / real(nx_glob, real64)
    ky = 2.0_real64 * PI_DP / real(ny_glob, real64)
    f = 0.0_real64; g = 0.0_real64
    do j = 1, ny_loc
      y = (real(j_off + j, real64) - 0.5_real64) * ky
      do i = 1, nx_loc
        x = (real(i_off + i, real64) - 0.5_real64) * kx
        ux = -0.04_real64 * cos(x) * sin(y)
        uy =  0.04_real64 * sin(x) * cos(y)
        rho = 1.0_real64 - 0.75_real64 * 0.0016_real64 * (cos(2.0_real64 * x) + cos(2.0_real64 * y))
        tc = 0.5_real64 + 0.3_real64 * sin(x) * cos(y)
        u2 = 1.5_real64 * (ux * ux + uy * uy)
        ux3 = 3.0_real64 * ux; uy3 = 3.0_real64 * uy
        f(i, j, 0) = W0 * rho * (1.0_real64 - u2)
        f(i, j, 1) = WA * rho * (1.0_real64 + ux3 + 0.5_real64 * ux3 * ux3 - u2)
        f(i, j, 2) = WA * rho * (1.0_real64 + uy3 + 0.5_real64 * uy3 * uy3 - u2)
        f(i, j, 3) = WA * rho * (1.0_real64 - ux3 + 0.5_real64 * ux3 * ux3 - u2)
        f(i, j, 4) = WA * rho * (1.0_real64 - uy3 + 0.5_real64 * uy3 * uy3 - u2)
        f(i, j, 5) = WD * rho * (1.0_real64 + (ux3 + uy3) + 0.5_real64 * (ux3 + uy3)**2 - u2)
        f(i, j, 6) = WD * rho * (1.0_real64 + (uy3 - ux3) + 0.5_real64 * (uy3 - ux3)**2 - u2)
        f(i, j, 7) = WD * rho * (1.0_real64 - (ux3 + uy3) + 0.5_real64 * (ux3 + uy3)**2 - u2)
        f(i, j, 8) = WD * rho * (1.0_real64 + (ux3 - uy3) + 0.5_real64 * (ux3 - uy3)**2 - u2)
        g(i, j, 0) = T0 * tc
        g(i, j, 1) = TA * tc * (1.0_real64 + ux3)
        g(i, j, 2) = TA * tc * (1.0_real64 + uy3)
        g(i, j, 3) = TA * tc * (1.0_real64 - ux3)
        g(i, j, 4) = TA * tc * (1.0_real64 - uy3)
      end do
    end do
  end subroutine init_tile

  !> Branch-free interior + halo pull-stream + BGK collision on local tile (1..nx_loc, 1..ny_loc).
  pure subroutine lbm_local_step(f, fn, g, gn, nx_loc, ny_loc, inv_tf, inv_tt, ga)
    integer, intent(in) :: nx_loc, ny_loc
    real(real64), intent(in) :: f(0:nx_loc + 1, 0:ny_loc + 1, 0:8)
    real(real64), intent(out) :: fn(0:nx_loc + 1, 0:ny_loc + 1, 0:8)
    real(real64), intent(in) :: g(0:nx_loc + 1, 0:ny_loc + 1, 0:4)
    real(real64), intent(out) :: gn(0:nx_loc + 1, 0:ny_loc + 1, 0:4)
    real(real64), intent(in) :: inv_tf, inv_tt, ga
    integer :: i, j
    real(real64) :: f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4
    real(real64) :: rho, inv_r, ux, uy, tc, fy, u2, base_u, ux3, uy3, uxp, uxm
    real(real64) :: bx, by, bp, bm, f3y, f6u, f9x, s0, om_f, om_t, gp
    real(real64) :: rw0, rwa, rwd, ta_c, itf_w0, itf_wa, itf_wd, itt_t0, itt_ta, gp_w0, gp_wa, gp_wd

    om_f = 1.0_real64 - inv_tf; om_t = 1.0_real64 - inv_tt; gp = 1.0_real64 - 0.5_real64 * inv_tf
    itf_w0 = inv_tf * W0; itf_wa = inv_tf * WA; itf_wd = inv_tf * WD
    itt_t0 = inv_tt * T0; itt_ta = inv_tt * TA
    gp_w0 = gp * W0; gp_wa = gp * WA; gp_wd = gp * WD

    do concurrent (j = 1:ny_loc, i = 1:nx_loc) local( &
         f0, f1, f2, f3, f4, f5, f6, f7, f8, g0, g1, g2, g3, g4, &
         rho, inv_r, ux, uy, tc, fy, u2, base_u, ux3, uy3, uxp, uxm, &
         bx, by, bp, bm, f3y, f6u, f9x, s0, rw0, rwa, rwd, ta_c)
      f0 = f(i, j, 0);     f1 = f(i - 1, j, 1);     f2 = f(i, j - 1, 2)
      f3 = f(i + 1, j, 3); f4 = f(i, j + 1, 4);     f5 = f(i - 1, j - 1, 5)
      f6 = f(i + 1, j - 1, 6); f7 = f(i + 1, j + 1, 7); f8 = f(i - 1, j + 1, 8)
      g0 = g(i, j, 0);     g1 = g(i - 1, j, 1);     g2 = g(i, j - 1, 2)
      g3 = g(i + 1, j, 3); g4 = g(i, j + 1, 4)

      tc = g0 + g1 + g2 + g3 + g4
      rho = f0 + f1 + f2 + f3 + f4 + f5 + f6 + f7 + f8
      inv_r = 1.0_real64 / rho
      fy = ga * (tc - 0.5_real64)
      ux = (f1 - f3 + f5 - f6 - f7 + f8) * inv_r
      uy = ((f2 - f4 + f5 + f6 - f7 - f8) + 0.5_real64 * fy) * inv_r
      u2 = 1.5_real64 * (ux * ux + uy * uy); base_u = 1.0_real64 - u2
      ux3 = 3.0_real64 * ux; uy3 = 3.0_real64 * uy; uxp = ux3 + uy3; uxm = ux3 - uy3
      bx = base_u + 0.5_real64 * ux3 * ux3; by = base_u + 0.5_real64 * uy3 * uy3
      bp = base_u + 0.5_real64 * uxp * uxp; bm = base_u + 0.5_real64 * uxm * uxm
      rw0 = itf_w0 * rho; rwa = itf_wa * rho; rwd = itf_wd * rho
      f3y = 3.0_real64 * fy; f6u = 6.0_real64 * uy * fy; f9x = 9.0_real64 * ux * fy
      s0 = -0.5_real64 * f6u

      fn(i, j, 0) = om_f * f0 + rw0 * base_u + gp_w0 * s0
      fn(i, j, 1) = om_f * f1 + rwa * (bx + ux3) + gp_wa * s0
      fn(i, j, 2) = om_f * f2 + rwa * (by + uy3) + gp_wa * (f3y + f6u)
      fn(i, j, 3) = om_f * f3 + rwa * (bx - ux3) + gp_wa * s0
      fn(i, j, 4) = om_f * f4 + rwa * (by - uy3) + gp_wa * (f6u - f3y)
      fn(i, j, 5) = om_f * f5 + rwd * (bp + uxp) + gp_wd * (f3y + f9x + f6u)
      fn(i, j, 6) = om_f * f6 + rwd * (bm - uxm) + gp_wd * (f3y - f9x + f6u)
      fn(i, j, 7) = om_f * f7 + rwd * (bp - uxp) + gp_wd * (f9x + f6u - f3y)
      fn(i, j, 8) = om_f * f8 + rwd * (bm + uxm) + gp_wd * (f6u - f3y - f9x)

      ta_c = itt_ta * tc
      gn(i, j, 0) = om_t * g0 + itt_t0 * tc
      gn(i, j, 1) = om_t * g1 + ta_c * (1.0_real64 + ux3)
      gn(i, j, 2) = om_t * g2 + ta_c * (1.0_real64 + uy3)
      gn(i, j, 3) = om_t * g3 + ta_c * (1.0_real64 - ux3)
      gn(i, j, 4) = om_t * g4 + ta_c * (1.0_real64 - uy3)
    end do
  end subroutine lbm_local_step

  subroutine verify_lbm_vs_serial(nx, ny, steps, px_g, py_g, rel_err_out, mass_drift_out)
    integer, intent(in) :: nx, ny, steps, px_g, py_g
    real(real64), intent(out) :: rel_err_out, mass_drift_out
    integer :: nx_loc, ny_loc, my_ix, my_iy, i_off, j_off, s, img, ix_i, iy_i, i0, i1, j0, j1
    integer :: iw, ie, is, in_id, isw, ise, inw, ine
    real(real64) :: itf, itt, ga, m0, m1, num2, den2
    real(real64), allocatable :: f(:,:,:)[:], fn(:,:,:)[:], g(:,:,:)[:], gn(:,:,:)[:]
    real(real64), allocatable :: fs(:,:,:), fns(:,:,:), gs(:,:,:), gns(:,:,:)

    nx_loc = nx / px_g; ny_loc = ny / py_g
    my_ix = mod(me - 1, px_g) + 1; my_iy = (me - 1) / px_g + 1
    i_off = (my_ix - 1) * nx_loc; j_off = (my_iy - 1) * ny_loc
    iw  = img_of(my_ix - 1, my_iy,     px_g, py_g)
    ie  = img_of(my_ix + 1, my_iy,     px_g, py_g)
    is  = img_of(my_ix,     my_iy - 1, px_g, py_g)
    in_id = img_of(my_ix,   my_iy + 1, px_g, py_g)
    isw = img_of(my_ix - 1, my_iy - 1, px_g, py_g)
    ise = img_of(my_ix + 1, my_iy - 1, px_g, py_g)
    inw = img_of(my_ix - 1, my_iy + 1, px_g, py_g)
    ine = img_of(my_ix + 1, my_iy + 1, px_g, py_g)

    itf = 1.0_real64 / 0.75_real64; itt = 1.0_real64 / 0.80_real64; ga = 1.0e-4_real64
    allocate(f(0:nx_loc + 1, 0:ny_loc + 1, 0:8)[*], fn(0:nx_loc + 1, 0:ny_loc + 1, 0:8)[*])
    allocate(g(0:nx_loc + 1, 0:ny_loc + 1, 0:4)[*], gn(0:nx_loc + 1, 0:ny_loc + 1, 0:4)[*])
    call init_tile(f, g, nx_loc, ny_loc, nx, ny, i_off, j_off)

    m0 = sum(f(1:nx_loc, 1:ny_loc, 0:8))
    call co_sum(m0)

    do s = 1, steps
      call sync_tile_neighbors(my_ix, my_iy, px_g, py_g)
      ! 1 halo exchange per step: 4 edges + 4 corners.
      f(0,          1:ny_loc, :) = f(nx_loc, 1:ny_loc, :)[iw]
      f(nx_loc + 1, 1:ny_loc, :) = f(1,      1:ny_loc, :)[ie]
      f(1:nx_loc,   0,        :) = f(1:nx_loc, ny_loc, :)[is]
      f(1:nx_loc,   ny_loc + 1, :) = f(1:nx_loc, 1,    :)[in_id]
      f(0,          0,          :) = f(nx_loc, ny_loc, :)[isw]
      f(nx_loc + 1, 0,          :) = f(1,      ny_loc, :)[ise]
      f(0,          ny_loc + 1, :) = f(nx_loc, 1,      :)[inw]
      f(nx_loc + 1, ny_loc + 1, :) = f(1,      1,      :)[ine]
      g(0,          1:ny_loc, :) = g(nx_loc, 1:ny_loc, :)[iw]
      g(nx_loc + 1, 1:ny_loc, :) = g(1,      1:ny_loc, :)[ie]
      g(1:nx_loc,   0,        :) = g(1:nx_loc, ny_loc, :)[is]
      g(1:nx_loc,   ny_loc + 1, :) = g(1:nx_loc, 1,    :)[in_id]
      call sync_tile_neighbors(my_ix, my_iy, px_g, py_g)

      call lbm_local_step(f, fn, g, gn, nx_loc, ny_loc, itf, itt, ga)
      f(1:nx_loc, 1:ny_loc, :) = fn(1:nx_loc, 1:ny_loc, :)
      g(1:nx_loc, 1:ny_loc, :) = gn(1:nx_loc, 1:ny_loc, :)
    end do
    sync all

    m1 = sum(f(1:nx_loc, 1:ny_loc, 0:8))
    call co_sum(m1)
    mass_drift_out = abs(m1 - m0) / max(abs(m0), 1.0e-30_real64)

    rel_err_out = 0.0_real64
    if (me == 1) then
      allocate(fs(0:nx + 1, 0:ny + 1, 0:8), fns(0:nx + 1, 0:ny + 1, 0:8))
      allocate(gs(0:nx + 1, 0:ny + 1, 0:4), gns(0:nx + 1, 0:ny + 1, 0:4))
      call init_tile(fs, gs, nx, ny, nx, ny, 0, 0)
      do s = 1, steps
        fs(0, 1:ny, :) = fs(nx, 1:ny, :); fs(nx + 1, 1:ny, :) = fs(1, 1:ny, :)
        fs(1:nx, 0, :) = fs(1:nx, ny, :); fs(1:nx, ny + 1, :) = fs(1:nx, 1, :)
        fs(0, 0, :) = fs(nx, ny, :); fs(nx + 1, 0, :) = fs(1, ny, :)
        fs(0, ny + 1, :) = fs(nx, 1, :); fs(nx + 1, ny + 1, :) = fs(1, 1, :)
        gs(0, 1:ny, :) = gs(nx, 1:ny, :); gs(nx + 1, 1:ny, :) = gs(1, 1:ny, :)
        gs(1:nx, 0, :) = gs(1:nx, ny, :); gs(1:nx, ny + 1, :) = gs(1:nx, 1, :)
        call lbm_local_step(fs, fns, gs, gns, nx, ny, itf, itt, ga)
        fs(1:nx, 1:ny, :) = fns(1:nx, 1:ny, :)
        gs(1:nx, 1:ny, :) = gns(1:nx, 1:ny, :)
      end do
      num2 = 0.0_real64; den2 = 0.0_real64
      do img = 1, nimg
        ix_i = mod(img - 1, px_g) + 1; iy_i = (img - 1) / px_g + 1
        i0 = (ix_i - 1) * nx_loc + 1; i1 = ix_i * nx_loc
        j0 = (iy_i - 1) * ny_loc + 1; j1 = iy_i * ny_loc
        num2 = num2 + sum((f(1:nx_loc, 1:ny_loc, :)[img] - fs(i0:i1, j0:j1, :))**2) + &
                      sum((g(1:nx_loc, 1:ny_loc, :)[img] - gs(i0:i1, j0:j1, :))**2)
        den2 = den2 + sum(fs(i0:i1, j0:j1, :)**2) + sum(gs(i0:i1, j0:j1, :)**2)
      end do
      rel_err_out = sqrt(num2 / max(den2, 1.0e-30_real64))
      deallocate(fs, fns, gs, gns)
    end if
    call co_broadcast(rel_err_out, source_image=1)
    deallocate(f, fn, g, gn)
  end subroutine verify_lbm_vs_serial

  subroutine bench_lbm_coarray(label, nx, ny, steps, px_g, py_g)
    character(len=*), intent(in) :: label
    integer, intent(in) :: nx, ny, steps, px_g, py_g
    integer :: nx_loc, ny_loc, my_ix, my_iy, i_off, j_off, r, s
    integer :: iw, ie, is, in_id, isw, ise, inw, ine
    integer(int64) :: c0, c1, crate
    real(real64) :: itf, itt, ga, t_par(0:N_REPS), cells, mlups
    real(real64), allocatable :: f(:,:,:)[:], fn(:,:,:)[:], g(:,:,:)[:], gn(:,:,:)[:]

    nx_loc = nx / px_g; ny_loc = ny / py_g
    my_ix = mod(me - 1, px_g) + 1; my_iy = (me - 1) / px_g + 1
    i_off = (my_ix - 1) * nx_loc; j_off = (my_iy - 1) * ny_loc
    iw  = img_of(my_ix - 1, my_iy,     px_g, py_g)
    ie  = img_of(my_ix + 1, my_iy,     px_g, py_g)
    is  = img_of(my_ix,     my_iy - 1, px_g, py_g)
    in_id = img_of(my_ix,   my_iy + 1, px_g, py_g)
    isw = img_of(my_ix - 1, my_iy - 1, px_g, py_g)
    ise = img_of(my_ix + 1, my_iy - 1, px_g, py_g)
    inw = img_of(my_ix - 1, my_iy + 1, px_g, py_g)
    ine = img_of(my_ix + 1, my_iy + 1, px_g, py_g)

    itf = 1.0_real64 / 0.75_real64; itt = 1.0_real64 / 0.80_real64; ga = 1.0e-4_real64
    allocate(f(0:nx_loc + 1, 0:ny_loc + 1, 0:8)[*], fn(0:nx_loc + 1, 0:ny_loc + 1, 0:8)[*])
    allocate(g(0:nx_loc + 1, 0:ny_loc + 1, 0:4)[*], gn(0:nx_loc + 1, 0:ny_loc + 1, 0:4)[*])

    call system_clock(count_rate=crate)
    do r = 0, N_REPS
      call init_tile(f, g, nx_loc, ny_loc, nx, ny, i_off, j_off)
      sync all
      call system_clock(c0)
      do s = 1, merge(1, steps, r == 0)
        call sync_tile_neighbors(my_ix, my_iy, px_g, py_g)
        f(0,          1:ny_loc, :) = f(nx_loc, 1:ny_loc, :)[iw]
        f(nx_loc + 1, 1:ny_loc, :) = f(1,      1:ny_loc, :)[ie]
        f(1:nx_loc,   0,        :) = f(1:nx_loc, ny_loc, :)[is]
        f(1:nx_loc,   ny_loc + 1, :) = f(1:nx_loc, 1,    :)[in_id]
        f(0,          0,          :) = f(nx_loc, ny_loc, :)[isw]
        f(nx_loc + 1, 0,          :) = f(1,      ny_loc, :)[ise]
        f(0,          ny_loc + 1, :) = f(nx_loc, 1,      :)[inw]
        f(nx_loc + 1, ny_loc + 1, :) = f(1,      1,      :)[ine]
        g(0,          1:ny_loc, :) = g(nx_loc, 1:ny_loc, :)[iw]
        g(nx_loc + 1, 1:ny_loc, :) = g(1,      1:ny_loc, :)[ie]
        g(1:nx_loc,   0,        :) = g(1:nx_loc, ny_loc, :)[is]
        g(1:nx_loc,   ny_loc + 1, :) = g(1:nx_loc, 1,    :)[in_id]
        call sync_tile_neighbors(my_ix, my_iy, px_g, py_g)
        call lbm_local_step(f, fn, g, gn, nx_loc, ny_loc, itf, itt, ga)
        f(1:nx_loc, 1:ny_loc, :) = fn(1:nx_loc, 1:ny_loc, :)
        g(1:nx_loc, 1:ny_loc, :) = gn(1:nx_loc, 1:ny_loc, :)
      end do
      sync all
      call system_clock(c1)
      t_par(r) = max(1.0e-9_real64, real(c1 - c0, real64) / real(crate, real64))
    end do

    if (me == 1) then
      call sort_dp(t_par(1:N_REPS), N_REPS)
      cells = real(nx, real64) * real(ny, real64) * real(steps, real64)
      mlups = (cells * 1.0e-6_real64) / t_par(3)
      write(output_unit, '(a,1x,i0,a,i0,a,i0,a,f7.2,a,f7.2)') &
           label, nx, 'x', ny, ' imgs=', nimg, '  coarray=', &
           1000.0_real64 * t_par(3) / real(steps, real64), ' ms/step  MLUPS=', mlups
    end if
    sync all
    deallocate(f, fn, g, gn)
  end subroutine bench_lbm_coarray

  pure subroutine sort_dp(a, n)
    integer, intent(in) :: n
    real(real64), intent(inout) :: a(n)
    integer :: i, j
    real(real64) :: key
    do i = 2, n
      key = a(i); j = i - 1
      do while (j >= 1)
        if (a(j) <= key) exit
        a(j + 1) = a(j); j = j - 1
      end do
      a(j + 1) = key
    end do
  end subroutine sort_dp

end program lbm_coarray_solver
