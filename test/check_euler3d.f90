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
       euler3d_bench_ldx, euler3d_bench_init_sp, euler3d_bench_step_sp, &
       euler3d_bench_step_pencil_sp
  implicit none

  integer :: failures
  failures = 0

  call test_sod_3d_symmetry_and_oracle()
  call test_linear_wave_3d_order()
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
    call expect(l1_err < 0.017_dp .and. xy_diff < 1.0e-13_dp .and. xz_diff < 1.0e-13_dp .and. &
                sx%floor_repairs == 0, &
         '3D Sod shock tube matches exact oracle (<0.017) and has exact X/Y/Z symmetry (<1e-13)')
    call euler3d_destroy(sx); call euler3d_destroy(sy); call euler3d_destroy(sz)

    ! Negative control (issue #120): first-order (lim_theta=0) must fail the tightened Sod gate.
    call euler3d_init(sx, 48, 4, 4, 1.0_dp, 0.25_dp, 0.25_dp, 1.4_dp, &
         EULER3D_BC_OUTFLOW, EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, st)
    sx%lim_theta = 0.0_dp
    call euler3d_init_sod(sx, 1)
    call euler3d_step(sx, 0.16_dp)
    l1_err = 0.0_dp
    do i = 1, 48
      x_c = (real(i, dp) - 0.5_dp) / 48.0_dp
      call euler_sod_exact(x_c, 0.16_dp, 0.5_dp, 1.4_dp, r_ex, u_ex, p_ex)
      l1_err = l1_err + abs(sx%rho(i, 2, 2) - r_ex) / 48.0_dp
    end do
    call expect(l1_err > 0.020_dp, &
         'first-order 3D Sod negative control (lim_theta=0) exceeds tightened 0.017 gate')
    call euler3d_destroy(sx)
  end subroutine test_sod_3d_symmetry_and_oracle

  !> Issue #120: Oblique small-amplitude entropy and right/left sound waves on
  !> periodic [0,1]^3 with wave vector k = 2*pi*(1,1,1), testing convergence
  !> ratio <= 0.50 from 8^3 -> 16^3 -> 32^3, opposite-going wave symmetry,
  !> first-order negative control, and real32 benchmark kernel convergence.
  subroutine test_linear_wave_3d_order()
    integer, parameter :: NS(3) = [8, 16, 32]
    real(dp) :: ent_err(3), snd_r_err(3), snd_l_err(3)
    real(dp) :: ent1_16, ent1_32, sp_err(3)
    real(dp) :: r_ent1, r_ent2, r_snd1, r_snd2, r_1st, r_sp, sym_rel
    integer :: ir

    do ir = 1, 3
      call run_oblique_wave_dp(NS(ir), 0, 1.3_dp, ent_err(ir))
      call run_oblique_wave_dp(NS(ir), 1, 1.3_dp, snd_r_err(ir))
      call run_oblique_wave_sp(NS(ir), sp_err(ir))
    end do
    call run_oblique_wave_dp(16, -1, 1.3_dp, snd_l_err(2))
    call run_oblique_wave_dp(16, 0, 0.0_dp, ent1_16)
    call run_oblique_wave_dp(32, 0, 0.0_dp, ent1_32)

    r_ent1 = ent_err(2) / max(1.0e-30_dp, ent_err(1))
    r_ent2 = ent_err(3) / max(1.0e-30_dp, ent_err(2))
    r_snd1 = snd_r_err(2) / max(1.0e-30_dp, snd_r_err(1))
    r_snd2 = snd_r_err(3) / max(1.0e-30_dp, snd_r_err(2))
    r_1st  = ent1_32 / max(1.0e-30_dp, ent1_16)
    r_sp   = sp_err(3) / max(1.0e-30_dp, sp_err(2))
    sym_rel = abs(snd_r_err(2) - snd_l_err(2)) / max(1.0e-30_dp, snd_r_err(2))

    write(output_unit, '(a,es9.2,a,es9.2,a,f5.3,a,f5.3)') &
         '[3D Oblique Entropy] L1(16)=', ent_err(2), ' L1(32)=', ent_err(3), &
         ' r(16/8)=', r_ent1, ' r(32/16)=', r_ent2
    write(output_unit, '(a,es9.2,a,es9.2,a,f5.3,a,es9.2)') &
         '[3D Oblique Sound]   L1(16)=', snd_r_err(2), ' L1(32)=', snd_r_err(3), &
         ' r(32/16)=', r_snd2, ' |R-L|/R=', sym_rel
    write(output_unit, '(a,f5.3,a,es9.2,a,f5.3)') &
         '[3D Wave Controls]   1st-ord r(32/16)=', r_1st, &
         ' real32 L1(32)=', sp_err(3), ' real32 r(32/16)=', r_sp

    call expect(r_ent1 <= 0.50_dp .and. r_ent2 <= 0.50_dp, &
         '3D oblique entropy wave satisfies ratio <= 0.50 on 8->16->32')
    call expect(r_snd1 <= 0.50_dp .and. r_snd2 <= 0.50_dp, &
         '3D oblique sound wave satisfies ratio <= 0.50 on 8->16->32')
    call expect(sym_rel < 1.0e-6_dp, &
         'opposite-going 3D oblique sound waves have equal L1 error (<1e-6 rel)')
    call expect(r_1st > 0.55_dp .and. ent1_32 > 4.0_dp * ent_err(3), &
         'first-order negative control (lim_theta=0) fails convergence ratio gate')
    call expect(r_sp <= 0.50_dp .and. sp_err(3) < sp_err(2), &
         'real32 euler3d_bench_step_sp satisfies oblique entropy ratio <= 0.50')
  end subroutine test_linear_wave_3d_order

  subroutine run_oblique_wave_dp(n, mode, theta, l1_err)
    ! mode = 0: entropy wave (u=v=w=1, T=1/3)
    ! mode = +1 / -1: right/left-going sound wave (u0=0, T=1/sqrt(3))
    integer, intent(in) :: n, mode
    real(dp), intent(in) :: theta
    real(dp), intent(out) :: l1_err
    type(euler3d_sim_t) :: sim
    type(status_t) :: st
    real(dp), parameter :: PI = 3.14159265358979323846_dp
    real(dp), parameter :: GAM = 1.4_dp, AMP = 1.0e-4_dp
    real(dp) :: p0, inv_gm1, s3, inv_s3, t_end, x, y, z, ph, dr, r_ex, u, v, w, p
    integer :: i, j, k

    p0 = 1.0_dp / GAM
    inv_gm1 = 1.0_dp / (GAM - 1.0_dp)
    s3 = sqrt(3.0_dp)
    inv_s3 = 1.0_dp / s3
    call euler3d_init(sim, n, n, n, 1.0_dp, 1.0_dp, 1.0_dp, GAM, &
         EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, EULER3D_BC_PERIODIC, st)
    call expect(status_is_ok(st), 'euler3d_init oblique linear wave')
    sim%lim_theta = theta
    do k = 1, n
      z = (real(k, dp) - 0.5_dp) / real(n, dp)
      do j = 1, n
        y = (real(j, dp) - 0.5_dp) / real(n, dp)
        do i = 1, n
          x = (real(i, dp) - 0.5_dp) / real(n, dp)
          ph = 2.0_dp * PI * (x + y + z)
          dr = AMP * sin(ph)
          r_ex = 1.0_dp + dr
          if (mode == 0) then
            u = 1.0_dp; v = 1.0_dp; w = 1.0_dp; p = p0
          else
            u = real(mode, dp) * dr * inv_s3
            v = u; w = u
            p = p0 + dr
          end if
          sim%rho(i, j, k) = r_ex
          sim%mx(i, j, k)  = r_ex * u
          sim%my(i, j, k)  = r_ex * v
          sim%mz(i, j, k)  = r_ex * w
          sim%en(i, j, k)  = p * inv_gm1 + 0.5_dp * r_ex * (u * u + v * v + w * w)
        end do
      end do
    end do
    if (mode == 0) then
      t_end = 1.0_dp / 3.0_dp
    else
      t_end = inv_s3
    end if
    call euler3d_step(sim, t_end)
    l1_err = 0.0_dp
    do k = 1, n
      z = (real(k, dp) - 0.5_dp) / real(n, dp)
      do j = 1, n
        y = (real(j, dp) - 0.5_dp) / real(n, dp)
        do i = 1, n
          x = (real(i, dp) - 0.5_dp) / real(n, dp)
          if (mode == 0) then
            ph = 2.0_dp * PI * (x + y + z - 3.0_dp * sim%sim_time)
          else
            ph = 2.0_dp * PI * (x + y + z - real(mode, dp) * s3 * sim%sim_time)
          end if
          r_ex = 1.0_dp + AMP * sin(ph)
          l1_err = l1_err + abs(sim%rho(i, j, k) - r_ex)
        end do
      end do
    end do
    l1_err = l1_err / real(n * n * n, dp)
    call euler3d_destroy(sim)
  end subroutine run_oblique_wave_dp

  subroutine run_oblique_wave_sp(n, l1_err)
    integer, intent(in) :: n
    real(dp), intent(out) :: l1_err
    real(sp), parameter :: PI_S = 3.14159265_sp, GAM_S = 1.4_sp, AMP_S = 1.0e-3_sp
    real(sp), allocatable :: u(:, :, :, :), u1(:, :, :, :), w(:, :, :, :)
    real(sp), allocatable :: sx(:, :, :, :), sy(:, :, :, :), sz(:, :, :, :)
    integer :: ldx, i, j, k, s, nsteps
    real(sp) :: p0, inv_gm1, x, y, z, ph, r_ex, dt_dx, t_tot

    ldx = euler3d_bench_ldx(n)
    allocate(u(ldx, 5, n, n), u1(ldx, 5, n, n), w(ldx, 5, n, n))
    allocate(sx(ldx, 5, n, n), sy(ldx, 5, n, n), sz(ldx, 5, n, n))
    u = 0.0_sp; u1 = 0.0_sp; w = 0.0_sp; sx = 0.0_sp; sy = 0.0_sp; sz = 0.0_sp
    p0 = 1.0_sp / GAM_S
    inv_gm1 = 1.0_sp / (GAM_S - 1.0_sp)
    do k = 1, n
      z = (real(k, sp) - 0.5_sp) / real(n, sp)
      do j = 1, n
        y = (real(j, sp) - 0.5_sp) / real(n, sp)
        do i = 1, n
          x = (real(i, sp) - 0.5_sp) / real(n, sp)
          ph = 2.0_sp * PI_S * (x + y + z)
          r_ex = 1.0_sp + AMP_S * sin(ph)
          u(i, 1, j, k) = r_ex
          u(i, 2, j, k) = r_ex
          u(i, 3, j, k) = r_ex
          u(i, 4, j, k) = r_ex
          u(i, 5, j, k) = p0 * inv_gm1 + 1.5_sp * r_ex
        end do
      end do
    end do
    ! Fixed CFL ratio dt_dx = 0.05 across resolutions; evolve 1 period T = 1/3.
    nsteps = max(4, nint((real(n, dp) / 3.0_dp) / 0.05_dp))
    t_tot = 1.0_sp / 3.0_sp
    dt_dx = (t_tot / real(nsteps, sp)) * real(n, sp)
    do s = 1, nsteps
      call euler3d_bench_step_sp(u, u1, w, sx, sy, sz, n, n, n, ldx, GAM_S, dt_dx, .true.)
    end do
    l1_err = 0.0_dp
    do k = 1, n
      z = (real(k, sp) - 0.5_sp) / real(n, sp)
      do j = 1, n
        y = (real(j, sp) - 0.5_sp) / real(n, sp)
        do i = 1, n
          x = (real(i, sp) - 0.5_sp) / real(n, sp)
          ph = 2.0_sp * PI_S * (x + y + z)
          r_ex = 1.0_sp + AMP_S * sin(ph)
          l1_err = l1_err + abs(real(u(i, 1, j, k), dp) - real(r_ex, dp))
        end do
      end do
    end do
    l1_err = l1_err / real(n * n * n, dp)
    deallocate(u, u1, w, sx, sy, sz)
  end subroutine run_oblique_wave_sp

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
    real(sp), allocatable :: pen(:, :, :, :), pen_lp(:, :, :, :), du(:, :, :, :)
    real(dp) :: relative, rel_pen, rel_pdc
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
    allocate(pen(ldx, 5, N, N), pen_lp(ldx, 5, N, N), du(ldx, 5, N, N))
    face = u_lp; pen = u_lp; pen_lp = u_lp; du = 0.0_sp
    do s = 1, 4
      call euler3d_bench_step_sp(u_dc, u1, w, sx, sy, sz, N, N, N, ldx, 1.4_sp, 0.04_sp, .true.)
      call euler3d_bench_step_sp(u_lp, u1, w, sx, sy, sz, N, N, N, ldx, 1.4_sp, 0.04_sp, .false.)
      call euler3d_bench_step_sp(face, u1, w, sx, sy, sz, N, N, N, ldx, 1.4_sp, 0.04_sp, .true., flux)
      call euler3d_bench_step_pencil_sp(pen, u1, w, sx, sy, sz, du, N, N, N, ldx, 1.4_sp, 0.04_sp, .true.)
      call euler3d_bench_step_pencil_sp(pen_lp, u1, w, sx, sy, sz, du, N, N, N, ldx, 1.4_sp, 0.04_sp, .false.)
      relative = sqrt(sum((real(face(1:N, :, :, :), dp) - real(u_lp(1:N, :, :, :), dp))**2) / &
           sum(real(u_lp(1:N, :, :, :), dp)**2))
      rel_pen = sqrt(sum((real(pen(1:N, :, :, :), dp) - real(u_lp(1:N, :, :, :), dp))**2) / &
           sum(real(u_lp(1:N, :, :, :), dp)**2))
      rel_pdc = sqrt(sum((real(pen(1:N, :, :, :), dp) - real(pen_lp(1:N, :, :, :), dp))**2) / &
           sum(real(pen_lp(1:N, :, :, :), dp)**2))
      call expect(relative <= 1.e-5_dp, 'euler3d shared face fluxes agree with all conserved fields')
      call expect(rel_pen <= 1.e-5_dp .and. rel_pdc == 0.0_dp, &
           'euler3d pencil SIMD agrees with scalar reference and has exact dc_vs_loop=0')
      if (index(compiler_options(), '-ffp-contract=off') > 0) then
        call expect(all(transfer(face(1:N, :, :, :), [0_i32]) == transfer(u_lp(1:N, :, :, :), [0_i32])), &
             'euler3d shared face fluxes match every bit with contraction disabled')
        call expect(all(transfer(pen(1:N, :, :, :), [0_i32]) == transfer(u_lp(1:N, :, :, :), [0_i32])), &
             'euler3d pencil SIMD matches every bit (including sign bits) with contraction disabled')
      end if
    end do

    ! Extreme state safety check (issue #119): near-vacuum + Mach-50 supersonic shock -> zero NaN/Inf.
    pen = 0.0_sp
    do k = 1, N
      do j = 1, N
        do i = 1, N
          if (i <= N / 2) then
            pen(i, 1, j, k) = 1.0_sp
            pen(i, 2, j, k) = 50.0_sp
            pen(i, 3, j, k) = 0.0_sp
            pen(i, 4, j, k) = 0.0_sp
            pen(i, 5, j, k) = 1.0_sp / 0.4_sp + 0.5_sp * 2500.0_sp
          else
            pen(i, 1, j, k) = 1.0e-5_sp
            pen(i, 2, j, k) = 0.0_sp
            pen(i, 3, j, k) = 0.0_sp
            pen(i, 4, j, k) = 0.0_sp
            pen(i, 5, j, k) = 1.0e-5_sp / 0.4_sp
          end if
        end do
      end do
    end do
    u_lp = pen
    call euler3d_bench_step_pencil_sp(pen, u1, w, sx, sy, sz, du, N, N, N, ldx, 1.4_sp, 0.002_sp, .true.)
    call euler3d_bench_step_sp(u_lp, u1, w, sx, sy, sz, N, N, N, ldx, 1.4_sp, 0.002_sp, .false.)
    rel_pen = sqrt(sum((real(pen(1:N, :, :, :), dp) - real(u_lp(1:N, :, :, :), dp))**2) / &
         max(1.0e-30_dp, sum(real(u_lp(1:N, :, :, :), dp)**2)))
    call expect(all(ieee_is_finite(pen(1:N, :, :, :))) .and. rel_pen <= 1.0e-5_dp, &
         'euler3d pencil SIMD stays finite and matches scalar on Mach-50 vacuum shock')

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
    ! Recompute dc_vs_loop on the smooth blast state (before extreme shock overwrote u_lp).
    call euler3d_bench_init_sp(u_dc, N, N, N, ldx, 1.4_sp)
    u_lp = u_dc
    call euler3d_bench_step_sp(u_dc, u1, w, sx, sy, sz, N, N, N, ldx, 1.4_sp, 0.04_sp, .true.)
    call euler3d_bench_step_sp(u_lp, u1, w, sx, sy, sz, N, N, N, ldx, 1.4_sp, 0.04_sp, .false.)
    err2 = sum((real(u_dc(1:N, :, :, :), dp) - real(u_lp(1:N, :, :, :), dp))**2)
    ref2 = sum(real(u_lp(1:N, :, :, :), dp)**2)
    rel_l2 = sqrt(err2 / max(1.0e-30_dp, ref2))
    write(output_unit, '(a,es9.2,a,f6.3)') &
         '[3D Euler GPU Bench 16^3] dc_vs_loop=', rel_l2, ' max_rho=', maxval(u_dc(1:N, 1, 1:N, 1:N))
    call expect(rel_l2 == 0.0_dp .and. all(ieee_is_finite(u_dc(1:N, :, :, :))) .and. &
                minval(u_dc(1:N, 1, :, :)) > 0.1_sp, &
         '3D Euler GPU benchmark has exact 0.00E+00 do concurrent vs explicit_loop parity')
    deallocate(u_dc, u_lp, u1, w, sx, sy, sz, face, flux, pen, pen_lp, du)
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
