!> Suite #46: True 3D Compressible Euler Finite-Volume verification (Kernel K24).
!> Verifies 3D Toro HLLC X/Y/Z symmetry (<1e-13) and Sod analytical oracle,
!> 3D spherical Sedov-Taylor blast octant symmetry (<1e-13) + R(t) ~ t^(2/5) scaling,
!> 3D periodic vortex conservation (<1e-13), Mach-2.4 shock-sphere raymarching,
!> and flat real32 GPU benchmark bit-exact do concurrent parity (0.00E+00).
program check_euler3d
  use, intrinsic :: iso_fortran_env, only: output_unit, compiler_options
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64, i32
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: palette_lut_t, palette_init, THEME_THERMAL, DISPLAY_OLED
  use swirltran_euler, only: euler_sod_exact
  use swirltran_euler3d, only: EULER3D_BC_OUTFLOW, EULER3D_BC_PERIODIC, EULER3D_BC_WALL, &
       EULER3D_PRESET_BLAST, EULER3D_PRESET_IMPLOSION, EULER3D_VIEW_SCHLIEREN, &
       EULER3D_VIEW_DENSITY, EULER3D_VIEW_MACH, euler3d_sim_t, euler3d_diag_t, &
       euler3d_init, euler3d_destroy, euler3d_init_blast, euler3d_init_implosion, &
       euler3d_init_sod, euler3d_init_vortex, euler3d_preset_from_name, euler3d_preset_name, &
       euler3d_step_cfl, euler3d_step, euler3d_pulse, euler3d_orbit, euler3d_zoom, &
       euler3d_set_cutaway, euler3d_set_view, euler3d_diagnostics, euler3d_checksum, &
       euler3d_render_scalar, euler3d_render_rgb, &
       euler3d_bench_ldx, euler3d_bench_init_sp, euler3d_bench_step_sp
  implicit none

  integer :: failures
  failures = 0

  call test_sod_3d_symmetry_and_oracle()
  call test_sedov_3d_blast_and_octant_symmetry()
  call test_vortex_3d_conservation_and_determinism()
  call test_shock_sphere_raymarch_and_guards()
  call test_bench_3d_euler_gpu_parity()

  if (failures > 0) then
    write(output_unit, '(a,i0,a)') 'check_euler3d: ', failures, ' FAILED'
    error stop 1
  end if
  write(output_unit, '(a)') 'check_euler3d: all passed'

contains

  subroutine test_sod_3d_symmetry_and_oracle()
    type(euler3d_sim_t) :: sx, sy, sz
    type(status_t) :: st
    integer :: i
    real(dp) :: x_c, r_ex, u_ex, p_ex, l1_err, xy_diff, xz_diff

    call euler3d_init(sx, 48, 4, 4, 1.0_dp, 0.25_dp, 0.25_dp, 1.4_dp, &
         EULER3D_BC_OUTFLOW, EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, st)
    call expect(status_is_ok(st), 'euler3d_init Sod-X')
    call euler3d_init_sod(sx, 1)
    call euler3d_step(sx, 0.16_dp)

    call euler3d_init(sy, 4, 48, 4, 0.25_dp, 1.0_dp, 0.25_dp, 1.4_dp, &
         EULER3D_BC_PERIODIC, EULER3D_BC_OUTFLOW, EULER3D_BC_PERIODIC, st)
    call euler3d_init_sod(sy, 2)
    call euler3d_step(sy, 0.16_dp)

    call euler3d_init(sz, 4, 4, 48, 0.25_dp, 0.25_dp, 1.0_dp, 1.4_dp, &
         EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, EULER3D_BC_OUTFLOW, st)
    call euler3d_init_sod(sz, 3)
    call euler3d_step(sz, 0.16_dp)

    l1_err = 0.0_dp; xy_diff = 0.0_dp; xz_diff = 0.0_dp
    do i = 1, 48
      x_c = (real(i, dp) - 0.5_dp) / 48.0_dp
      call euler_sod_exact(x_c, 0.16_dp, 0.5_dp, 1.4_dp, r_ex, u_ex, p_ex)
      l1_err  = l1_err + abs(sx%rho(i, 2, 2) - r_ex) / 48.0_dp
      xy_diff = max(xy_diff, abs(sx%rho(i, 2, 2) - sy%rho(2, i, 2)))
      xz_diff = max(xz_diff, abs(sx%rho(i, 2, 2) - sz%rho(2, 2, i)))
    end do
    write(output_unit, '(a,es9.2,a,es9.2,a,es9.2)') &
         '[3D Sod 48] L1_rho=', l1_err, ' |X-Y|=', xy_diff, ' |X-Z|=', xz_diff
    call expect(l1_err < 0.03_dp .and. xy_diff < 1.0e-13_dp .and. xz_diff < 1.0e-13_dp .and. &
                sx%floor_repairs == 0, &
         '3D Sod shock tube matches exact oracle and has exact X/Y/Z symmetry (<1e-13)')
    call euler3d_destroy(sx); call euler3d_destroy(sy); call euler3d_destroy(sz)
  end subroutine test_sod_3d_symmetry_and_oracle

  subroutine test_sedov_3d_blast_and_octant_symmetry()
    type(euler3d_sim_t) :: sim
    type(euler3d_diag_t) :: d0, d1, d2
    type(status_t) :: st
    integer :: i, j, k, n
    real(dp) :: sym_err, dm, de, r_rat, t_rat_25

    n = 20
    call euler3d_init(sim, n, n, n, 1.0_dp, 1.0_dp, 1.0_dp, 1.4_dp, &
         EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, st)
    call expect(status_is_ok(st), 'euler3d_init 20^3 Sedov blast')
    call euler3d_init_blast(sim, e_blast_in=1.0_dp)
    sim%bc_x = EULER3D_BC_WALL; sim%bc_y = EULER3D_BC_WALL; sim%bc_z = EULER3D_BC_WALL
    call euler3d_diagnostics(sim, d0)

    call euler3d_step(sim, 0.030_dp)
    call euler3d_diagnostics(sim, d1)

    call euler3d_step(sim, 0.045_dp)
    call euler3d_diagnostics(sim, d2)

    sym_err = 0.0_dp
    do k = 1, n
      do j = 1, n
        do i = 1, n
          sym_err = max(sym_err, abs(sim%rho(i, j, k) - sim%rho(n + 1 - i, j, k)))
          sym_err = max(sym_err, abs(sim%rho(i, j, k) - sim%rho(i, n + 1 - j, k)))
          sym_err = max(sym_err, abs(sim%rho(i, j, k) - sim%rho(i, j, n + 1 - k)))
          sym_err = max(sym_err, abs(sim%rho(i, j, k) - sim%rho(k, j, i)))
        end do
      end do
    end do
    dm = abs(d2%mass - d0%mass) / max(1.0e-30_dp, abs(d0%mass))
    de = abs(d2%energy - d0%energy) / max(1.0e-30_dp, abs(d0%energy))
    r_rat = d2%shock_radius / max(1.0e-9_dp, d1%shock_radius)
    t_rat_25 = (0.075_dp / 0.030_dp)**0.4_dp

    write(output_unit, '(a,f6.3,a,f6.3,a,f5.3,a,f5.3,a,es9.2,a,es9.2,a,es9.2)') &
         '[3D Sedov-Taylor 20^3] R1=', d1%shock_radius, ' R2=', d2%shock_radius, &
         ' R2/R1=', r_rat, ' (t2/t1)^(2/5)=', t_rat_25, ' oct_sym=', sym_err, &
         ' dM/M=', dm, ' dE/E=', de
    call expect(all(ieee_is_finite(sim%rho)) .and. d2%floor_repairs == 0, &
         '3D Sedov-Taylor point blast stays finite with zero positivity repairs')
    call expect(sym_err < 1.0e-12_dp, '3D Sedov blast maintains exact octahedral 3D symmetry (<1e-12)')
    call expect(dm < 1.0e-12_dp .and. de < 1.0e-12_dp, &
         '3D Sedov blast conserves mass and total energy to machine precision (<1e-12)')
    call expect(abs(r_rat - t_rat_25) / t_rat_25 < 0.15_dp .and. d2%max_mach > 1.2_dp, &
         '3D Sedov blast follows t^(2/5) spherical scaling and reaches supersonic shock Mach')
    call euler3d_destroy(sim)
  end subroutine test_sedov_3d_blast_and_octant_symmetry

  subroutine test_vortex_3d_conservation_and_determinism()
    type(euler3d_sim_t) :: s1, s2
    type(euler3d_diag_t) :: d0, d1
    type(status_t) :: st
    real(dp) :: dm, dpx, dpy, dpz, de, z_inv, dt_u
    integer :: step
    integer(i64) :: c1, c2

    call euler3d_init(s1, 18, 18, 6, 1.0_dp, 1.0_dp, 0.5_dp, 1.4_dp, &
         EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, st)
    call euler3d_init(s2, 18, 18, 6, 1.0_dp, 1.0_dp, 0.5_dp, 1.4_dp, &
         EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, st)
    call euler3d_init_vortex(s1)
    call euler3d_init_vortex(s2)
    call euler3d_diagnostics(s1, d0)

    do step = 1, 6
      call euler3d_step_cfl(s1, dt_u)
      call euler3d_step_cfl(s2, dt_u)
    end do
    call euler3d_diagnostics(s1, d1)
    c1 = euler3d_checksum(s1); c2 = euler3d_checksum(s2)
    dm  = abs(d1%mass - d0%mass) / max(1.0e-30_dp, abs(d0%mass))
    dpx = abs(d1%mom_x - d0%mom_x) / max(1.0e-30_dp, abs(d0%mom_x))
    dpy = abs(d1%mom_y - d0%mom_y) / max(1.0e-30_dp, abs(d0%mom_y))
    dpz = abs(d1%mom_z - d0%mom_z) / max(1.0e-30_dp, abs(d0%mom_z))
    de  = abs(d1%energy - d0%energy) / max(1.0e-30_dp, abs(d0%energy))
    z_inv = maxval(abs(s1%rho(:, :, 1) - s1%rho(:, :, 4)))

    write(output_unit, '(a,es9.2,a,es9.2,a,es9.2)') &
         '[3D Vortex Periodic] dM/M=', dm, ' dE/E=', de, ' z_inv=', z_inv
    call expect(dm < 1.0e-13_dp .and. dpx < 1.0e-13_dp .and. dpy < 1.0e-13_dp .and. &
                dpz < 1.0e-13_dp .and. de < 1.0e-13_dp, &
         'periodic 3D Euler conserves mass, 3-momentum, and total energy to <1e-13')
    call expect(z_inv < 1.0e-13_dp .and. c1 == c2 .and. c1 /= 0_i64, &
         '3D vortex preserves axial invariance and bit-exact determinism')
    call euler3d_destroy(s1); call euler3d_destroy(s2)
  end subroutine test_vortex_3d_conservation_and_determinism

  subroutine test_shock_sphere_raymarch_and_guards()
    type(euler3d_sim_t) :: sim, bad
    type(palette_lut_t) :: lut
    type(status_t) :: st
    real(sp) :: sc(64, 40)
    integer :: rgb(3, 64, 40)
    real(dp) :: dt_u
    integer :: step

    call euler3d_init(bad, 2, 16, 16, 1.0_dp, 1.0_dp, 1.0_dp, 1.4_dp, &
         EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, st)
    call expect(.not. status_is_ok(st), 'euler3d_init rejects grid dim < 4')
    call euler3d_init(bad, 16, 16, 16, -1.0_dp, 1.0_dp, 1.0_dp, 1.4_dp, &
         EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, st)
    call expect(.not. status_is_ok(st), 'euler3d_init rejects non-positive length')
    call expect(euler3d_preset_from_name('blast3d') == EULER3D_PRESET_BLAST .and. &
                euler3d_preset_from_name('bubble3d') == EULER3D_PRESET_IMPLOSION .and. &
                len_trim(euler3d_preset_name(EULER3D_PRESET_IMPLOSION)) > 0, &
         'euler3d preset parser and names work')

    call euler3d_init(sim, 16, 16, 16, 1.0_dp, 1.0_dp, 1.0_dp, 1.4_dp, &
         EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, st)
    call euler3d_init_implosion(sim, mach_in=2.4_dp)
    do step = 1, 5
      call euler3d_step_cfl(sim, dt_u)
    end do
    call euler3d_pulse(sim)
    call euler3d_orbit(sim, 0.2_sp, 0.1_sp)
    call euler3d_zoom(sim, 0.95_sp)
    call euler3d_set_cutaway(sim, 3, 0.0_sp)
    call euler3d_set_view(sim, EULER3D_VIEW_SCHLIEREN)

    call palette_init(lut, THEME_THERMAL, st)
    call euler3d_render_scalar(sim, sc, 64, 40)
    call euler3d_render_rgb(sim, lut, DISPLAY_OLED, rgb, 64, 40)
    call expect(all(ieee_is_finite(sc)) .and. minval(sc) >= 0.0_sp .and. maxval(sc) > 0.2_sp .and. &
                maxval(rgb) > 80 .and. minval(rgb) >= 0, &
         '3D shock-sphere volumetric Schlieren scalar and RGB raymarching render cleanly')

    call euler3d_set_view(sim, EULER3D_VIEW_DENSITY)
    call euler3d_set_view(sim, EULER3D_VIEW_MACH)
    call euler3d_render_rgb(sim, lut, DISPLAY_OLED, rgb, 64, 40)
    call expect(maxval(rgb) > 40, '3D Mach volumetric view renders cleanly')
    call euler3d_destroy(sim)
  end subroutine test_shock_sphere_raymarch_and_guards

  subroutine test_bench_3d_euler_gpu_parity()
    real(sp), allocatable :: face(:, :, :, :), flux(:, :, :, :, :)
    real(dp) :: relative
    integer, parameter :: N = 16
    integer :: ldx, s, i, j, k, m
    real(sp), allocatable :: u_dc(:, :, :, :), u_lp(:, :, :, :), u1(:, :, :, :)
    real(sp), allocatable :: w(:, :, :, :), sx(:, :, :, :), sy(:, :, :, :), sz(:, :, :, :)
    real(dp) :: err2, ref2, rel_l2

    ldx = euler3d_bench_ldx(N)
    call expect(ldx == 32 .and. euler3d_bench_ldx(64) == 96, &
         'euler3d_bench_ldx uses odd-128B padding')

    allocate(u_dc(ldx, 5, N, N), u_lp(ldx, 5, N, N), u1(ldx, 5, N, N))
    allocate(w(ldx, 5, N, N), sx(ldx, 5, N, N), sy(ldx, 5, N, N), sz(ldx, 5, N, N))
    u1 = 0.0_sp; w = 0.0_sp; sx = 0.0_sp; sy = 0.0_sp; sz = 0.0_sp
    call euler3d_bench_init_sp(u_dc, N, N, N, ldx, 1.4_sp)
    u_lp = u_dc

    allocate(face(ldx, 5, N, N), flux(ldx, 5, N, N, 3))
    face = u_lp
    do s = 1, 4
      call euler3d_bench_step_sp(u_dc, u1, w, sx, sy, sz, N, N, N, ldx, 1.4_sp, 0.04_sp, .true.)
      call euler3d_bench_step_sp(u_lp, u1, w, sx, sy, sz, N, N, N, ldx, 1.4_sp, 0.04_sp, .false.)
      call euler3d_bench_step_sp(face, u1, w, sx, sy, sz, N, N, N, ldx, 1.4_sp, 0.04_sp, .true., flux)
      relative = sqrt(sum((real(face(1:N, :, :, :), dp) - real(u_lp(1:N, :, :, :), dp))**2) / &
           sum(real(u_lp(1:N, :, :, :), dp)**2))
      call expect(relative <= 1.e-5_dp, 'euler3d shared face fluxes agree with all conserved fields')
      if (index(compiler_options(), '-ffp-contract=off') > 0) then
        call expect(all(transfer(face(1:N, :, :, :), [0_i32]) == transfer(u_lp(1:N, :, :, :), [0_i32])), &
             'euler3d shared face fluxes match every bit with contraction disabled')
      end if
    end do

    err2 = 0.0_dp; ref2 = 0.0_dp
    do k = 1, N
      do j = 1, N
        do m = 1, 5
          do i = 1, N
            err2 = err2 + real(u_dc(i, m, j, k) - u_lp(i, m, j, k), dp)**2
            ref2 = ref2 + real(u_lp(i, m, j, k), dp)**2
          end do
        end do
      end do
    end do
    rel_l2 = sqrt(err2 / max(1.0e-30_dp, ref2))
    write(output_unit, '(a,es9.2,a,f6.3)') &
         '[3D Euler GPU Bench 16^3] dc_vs_loop=', rel_l2, ' max_rho=', maxval(u_dc(1:N, 1, 1:N, 1:N))
    call expect(rel_l2 == 0.0_dp .and. all(ieee_is_finite(u_dc(1:N, :, :, :))) .and. &
                minval(u_dc(1:N, 1, :, :)) > 0.1_sp, &
         '3D Euler GPU benchmark has exact 0.00E+00 do concurrent vs explicit_loop parity')
    deallocate(u_dc, u_lp, u1, w, sx, sy, sz)
  end subroutine test_bench_3d_euler_gpu_parity

  subroutine expect(cond, msg)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    if (.not. cond) then
      failures = failures + 1
      write(output_unit, '(a,a)') 'FAIL: ', msg
    end if
  end subroutine expect

end program check_euler3d
