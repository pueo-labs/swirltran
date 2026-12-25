!> Wave 40 verification oracles for 2D Compressible Euler Shock-Capturing Solver (Kernel K19).
!>
!> Verifies:
!>   1. Exact 1D Sod (1978) shock tube against exact nonlinear Riemann solution
!>      (monotone L1 convergence 100 -> 200 -> 400, L1 < 1.5%, exact mass & energy < 1e-13).
!>   2. Exact 2D Shu (1998) periodic isentropic vortex advection
!>      (true 2nd-order convergence p in [1.80, 2.20] on 32 -> 64 -> 128, exact conservation).
!>   3. 2D cylindrical Sedov-Taylor blast wave (exact conservation < 1e-13,
!>      4-fold symmetry < 1e-11, self-similar shock radius R ~ t^(1/2)).
!>   4. Mach-3 cylinder detached bow shock (Billig 1967 standoff delta/R ~ 0.65,
!>      Rankine-Hugoniot compression, zero floor failures), plus Shock-Bubble RM,
!>      2D Riemann, optical Schlieren/RGB renderers, determinism, and argument guards.
program check_euler
  use, intrinsic :: iso_fortran_env, only: output_unit, compiler_options
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64, i32
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: palette_lut_t, palette_init, THEME_THERMAL, &
       DISPLAY_OLED, DISPLAY_CRT, DISPLAY_VECTOR, DISPLAY_LCD
  use swirltran_euler, only: EULER_BC_OUTFLOW, EULER_BC_WALL, EULER_BC_PERIODIC, &
       EULER_BC_SUPERSONIC_IN, EULER_PRESET_BOW_SHOCK, EULER_PRESET_SHOCK_BUBBLE, &
       EULER_PRESET_RIEMANN_2D, EULER_PRESET_SEDOV, EULER_PRESET_SOD, &
       EULER_PRESET_SHU_OSHER, EULER_RECON_WENO5Z, &
       EULER_VIEW_SCHLIEREN, EULER_VIEW_DENSITY, EULER_VIEW_MACH, EULER_VIEW_PRESSURE, &
       euler_sim_t, euler_diag_t, euler_init, euler_destroy, euler_set_order, &
       euler_init_bow_shock, euler_init_shock_bubble, euler_init_riemann_2d, &
       euler_init_sedov, euler_init_sod, euler_init_shu_vortex, euler_init_shu_osher, euler_init_preset, &
       euler_step, euler_step_cfl, euler_pulse, euler_stir, &
       euler_diagnostics, euler_display_field, euler_render_rgb, euler_checksum, &
       euler_sod_exact, euler_shu_vortex_exact, &
       euler_preset_from_name, euler_preset_name, &
       euler_bench_ldx, euler_bench_init_sp, euler_bench_step_sp, euler_bench_step_pencil_sp
  implicit none

  integer :: failures

  failures = 0
  call test_sod_shock_tube_exact()
  call test_shu_isentropic_vortex_order()
  call test_sedov_taylor_blast_wave()
  call test_mach3_bow_shock_and_presets()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_euler: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_euler: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_sod_shock_tube_exact()
    real(dp) :: l1_100, l1_200, l1_400, dm, de
    integer :: rep400

    call run_sod_grid(100, l1_100, dm, de, rep400)
    call run_sod_grid(200, l1_200, dm, de, rep400)
    call run_sod_grid(400, l1_400, dm, de, rep400)

    write(output_unit, '(a,es10.3,a,es10.3,a,es10.3,a,es9.2,a,es9.2)') &
         '[Sod 1978 t=0.20] L1(100)=', l1_100, ' L1(200)=', l1_200, &
         ' L1(400)=', l1_400, ' dM/M=', dm, ' dE/E=', de
    call expect(l1_400 < l1_200 .and. l1_200 < l1_100, 'Sod L1 density error decreases monotonically')
    call expect(l1_400 < 0.015_dp, 'Sod 400-cell HLLC-MUSCL L1 error < 1.5% vs exact Riemann')
    call expect(dm < 1.0e-13_dp .and. de < 1.0e-13_dp, 'Sod conserves mass and total energy to <1e-13')
    call expect(rep400 == 0, 'Sod executes with 0 positivity floor repairs')
  end subroutine test_sod_shock_tube_exact

  subroutine run_sod_grid(nx, l1_err, dm_rel, de_rel, repairs)
    integer, intent(in) :: nx
    real(dp), intent(out) :: l1_err, dm_rel, de_rel
    integer, intent(out) :: repairs
    type(euler_sim_t) :: sim
    type(euler_diag_t) :: d0, d1
    type(status_t) :: st
    integer :: i
    real(dp) :: x, rho_ex, u_ex, p_ex, sum_err, sum_ref

    call euler_init(sim, nx, 4, 1.0_dp, 0.1_dp, 1.4_dp, EULER_BC_WALL, EULER_BC_WALL, st)
    call expect(status_is_ok(st), 'euler_init Sod shock tube')
    call euler_init_sod(sim)
    call euler_diagnostics(sim, d0)
    call euler_step(sim, 0.20_dp)
    call euler_diagnostics(sim, d1)

    sum_err = 0.0_dp; sum_ref = 0.0_dp
    do i = 1, nx
      x = (real(i, dp) - 0.5_dp) * sim%dx
      call euler_sod_exact(x, sim%sim_time, 0.5_dp * sim%lx, sim%gamma, rho_ex, u_ex, p_ex)
      sum_err = sum_err + abs(sim%rho(i, 2) - rho_ex)
      sum_ref = sum_ref + abs(rho_ex)
    end do
    l1_err = sum_err / max(1.0e-12_dp, sum_ref)
    dm_rel = abs(d1%mass - d0%mass) / max(1.0e-12_dp, abs(d0%mass))
    de_rel = abs(d1%energy - d0%energy) / max(1.0e-12_dp, abs(d0%energy))
    repairs = d1%floor_repairs
    call euler_destroy(sim)
  end subroutine run_sod_grid

  subroutine test_shu_isentropic_vortex_order()
    real(dp) :: e32, e64, e128, p1, p2, dm, dmx, dmy, de

    call run_shu_grid(32,  e32,  dm, dmx, dmy, de)
    call run_shu_grid(64,  e64,  dm, dmx, dmy, de)
    call run_shu_grid(128, e128, dm, dmx, dmy, de)
    p1 = log(e32 / e64) / log(2.0_dp)
    p2 = log(e64 / e128) / log(2.0_dp)

    write(output_unit, '(a,es10.3,a,es10.3,a,es10.3,a,f5.2,a,f5.2,a,es9.2)') &
         '[Shu 1998 Vortex t=2.0] L2(32/64/128)=', e32, ' ', e64, ' ', e128, &
         ' p=', p1, '/', p2, ' dE/E=', de
    call expect(p1 >= 1.85_dp .and. p2 >= 1.85_dp .and. e128 < 1.0e-3_dp, &
         'Shu 2D isentropic vortex achieves >= 2nd-order convergence (p >= 1.85, L2(128) < 1e-3)')
    call expect(dm < 1.0e-13_dp .and. dmx < 1.0e-13_dp .and. &
                dmy < 1.0e-13_dp .and. de < 1.0e-13_dp, &
         'Shu periodic vortex conserves mass, x/y momentum, and total energy to <1e-13')
  end subroutine test_shu_isentropic_vortex_order

  subroutine run_shu_grid(n, rel_l2, dm, dmx, dmy, de)
    integer, intent(in) :: n
    real(dp), intent(out) :: rel_l2, dm, dmx, dmy, de
    type(euler_sim_t) :: sim
    type(euler_diag_t) :: d0, d1
    type(status_t) :: st
    integer :: i, j
    real(dp) :: x, y, r_ex, u_ex, v_ex, p_ex, err2, ref2

    call euler_init(sim, n, n, 10.0_dp, 10.0_dp, 1.4_dp, EULER_BC_PERIODIC, EULER_BC_PERIODIC, st)
    call expect(status_is_ok(st), 'euler_init Shu periodic vortex')
    call euler_init_shu_vortex(sim, 5.0_dp)
    call euler_diagnostics(sim, d0)
    call euler_step(sim, 2.0_dp)
    call euler_diagnostics(sim, d1)

    err2 = 0.0_dp; ref2 = 0.0_dp
    do j = 1, n
      y = (real(j, dp) - 0.5_dp) * sim%dy
      do i = 1, n
        x = (real(i, dp) - 0.5_dp) * sim%dx
        call euler_shu_vortex_exact(x, y, sim%sim_time, sim%lx, sim%ly, sim%gamma, 5.0_dp, &
             r_ex, u_ex, v_ex, p_ex)
        err2 = err2 + (sim%rho(i, j) - r_ex)**2
        ref2 = ref2 + r_ex * r_ex
      end do
    end do
    rel_l2 = sqrt(err2 / max(1.0e-30_dp, ref2))
    dm  = abs(d1%mass   - d0%mass)   / max(1.0e-12_dp, abs(d0%mass))
    dmx = abs(d1%mom_x  - d0%mom_x)  / max(1.0e-12_dp, abs(d0%mom_x))
    dmy = abs(d1%mom_y  - d0%mom_y)  / max(1.0e-12_dp, abs(d0%mom_y))
    de  = abs(d1%energy - d0%energy) / max(1.0e-12_dp, abs(d0%energy))
    call euler_destroy(sim)
  end subroutine run_shu_grid

  subroutine test_sedov_taylor_blast_wave()
    type(euler_sim_t) :: sim
    type(euler_diag_t) :: d0, d1, d2
    type(status_t) :: st
    integer :: i, j, nx, ny
    real(dp) :: r1, r2, ratio_meas, ratio_th, sym_x, sym_y, dm, de

    nx = 64; ny = 64
    call euler_init(sim, nx, ny, 2.0_dp, 2.0_dp, 1.4_dp, EULER_BC_WALL, EULER_BC_WALL, st)
    call expect(status_is_ok(st), 'euler_init Sedov-Taylor 64x64')
    call euler_init_sedov(sim, 1.0_dp)
    call euler_diagnostics(sim, d0)

    call euler_step(sim, 0.08_dp)
    call euler_diagnostics(sim, d1)
    r1 = measure_blast_radius(sim)

    call euler_step(sim, 0.24_dp)
    call euler_diagnostics(sim, d2)
    r2 = measure_blast_radius(sim)

    sym_x = 0.0_dp; sym_y = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        sym_x = max(sym_x, abs(sim%rho(i, j) - sim%rho(nx - i + 1, j)))
        sym_y = max(sym_y, abs(sim%rho(i, j) - sim%rho(i, ny - j + 1)))
      end do
    end do
    dm = abs(d2%mass - d0%mass) / max(1.0e-12_dp, abs(d0%mass))
    de = abs(d2%energy - d0%energy) / max(1.0e-12_dp, abs(d0%energy))
    ratio_meas = r2 / max(1.0e-12_dp, r1)
    ratio_th = sqrt(0.32_dp / 0.08_dp)

    write(output_unit, '(a,f6.4,a,f6.4,a,f5.3,a,f5.3,a,es9.2,a,es9.2)') &
         '[Sedov 2D 64x64] R(0.08)=', r1, ' R(0.32)=', r2, &
         ' ratio=', ratio_meas, ' th=', ratio_th, ' sym=', max(sym_x, sym_y), ' dE/E=', de
    call expect(dm < 1.0e-13_dp .and. de < 1.0e-13_dp, 'Sedov blast conserves mass & energy to <1e-13')
    call expect(sym_x < 1.0e-11_dp .and. sym_y < 1.0e-11_dp, 'Sedov blast preserves exact 4-fold symmetry')
    call expect(abs(ratio_meas - ratio_th) / ratio_th < 0.14_dp, &
         'Sedov 2D blast shock radius follows R(t) ~ t^(1/2) self-similar scaling')
    call euler_destroy(sim)
  end subroutine test_sedov_taylor_blast_wave

  pure real(dp) function measure_blast_radius(sim) result(r_peak)
    type(euler_sim_t), intent(in) :: sim
    integer :: i, j
    real(dp) :: cx, cy, x, y, r, max_r
    cx = 0.5_dp * sim%lx; cy = 0.5_dp * sim%ly
    max_r = -1.0_dp; r_peak = 0.0_dp
    j = sim%ny / 2
    y = (real(j, dp) - 0.5_dp) * sim%dy
    do i = sim%nx / 2 + 1, sim%nx
      x = (real(i, dp) - 0.5_dp) * sim%dx
      r = sqrt((x - cx)**2 + (y - cy)**2)
      if (sim%rho(i, j) > max_r) then
        max_r = sim%rho(i, j)
        r_peak = r
      end if
    end do
  end function measure_blast_radius

  subroutine test_mach3_bow_shock_and_presets()
    type(euler_sim_t) :: sim, s1, s2, bad
    type(euler_diag_t) :: d1
    type(palette_lut_t) :: lut
    type(status_t) :: st
    real(sp), allocatable :: disp(:, :)
    integer, allocatable :: rgb(:, :, :)
    integer :: i, j_mid, i_nose, i_sh, k, vmode
    real(dp) :: rad, x_nose, x_sh, delta_r, billig_r, dt_u, rho_inf, rho_peak
    integer(i64) :: ck1, ck2

    ! 1. Mach-3 cylinder bow shock standoff & compression oracle.
    call euler_init(sim, 96, 48, 2.0_dp, 1.0_dp, 1.4_dp, &
         EULER_BC_SUPERSONIC_IN, EULER_BC_WALL, st)
    call expect(status_is_ok(st), 'euler_init Mach-3 bow shock 96x48')
    call euler_init_bow_shock(sim, 3.0_dp)
    rho_inf = sim%gamma
    rad = 0.14_dp * sim%ly
    call euler_step(sim, 0.85_dp)
    call euler_diagnostics(sim, d1)

    j_mid = sim%ny / 2
    i_nose = sim%nx
    do i = 1, sim%nx
      if (sim%mask(i, j_mid) == 0) then
        i_nose = i; exit
      end if
    end do
    x_nose = real(i_nose - 1, dp) * sim%dx
    ! Locate bow shock upstream along centerline (midpoint of density jump > 1.5 * rho_inf).
    i_sh = 1
    rho_peak = 0.0_dp
    do i = 2, i_nose - 1
      if (sim%rho(i, j_mid) > rho_peak) rho_peak = sim%rho(i, j_mid)
      if (i_sh == 1 .and. sim%rho(i, j_mid) > 1.5_dp * rho_inf) i_sh = i
    end do
    x_sh = (real(i_sh, dp) - 0.5_dp) * sim%dx
    delta_r = (x_nose - x_sh) / rad
    ! Billig (1967) empirical cylinder standoff correlation: delta/R = 0.386 * exp(4.67 / M^2).
    billig_r = 0.386_dp * exp(4.67_dp / 9.0_dp)

    write(output_unit, '(a,f6.3,a,f6.3,a,f5.2,a,f5.2,a,i0)') &
         '[Mach-3 Bow Shock 96x48] delta/R=', delta_r, ' Billig=', billig_r, &
         ' rho_nose/rho_inf=', rho_peak / rho_inf, ' max_M=', d1%max_mach, &
         ' repairs=', d1%floor_repairs
    call expect(all(ieee_is_finite(sim%rho)) .and. d1%min_rho > 0.0_dp .and. d1%min_p > 0.0_dp, &
         'Mach-3 bow shock stays strictly positive and finite')
    call expect(d1%floor_repairs == 0, 'Mach-3 bow shock runs with 0 positivity floor repairs')
    call expect(rho_peak / rho_inf > 3.2_dp, &
         'Mach-3 bow shock captures strong Rankine-Hugoniot stagnation compression')
    call expect(abs(delta_r - billig_r) / billig_r < 0.25_dp, &
         'Mach-3 bow shock standoff delta/R matches Billig (1967) correlation within 25%')

    ! 2. All 4 display views + 24-bit RGB renderer across all 4 display optics.
    allocate(disp(96, 48), rgb(3, 120, 64))
    call palette_init(lut, THEME_THERMAL, st)
    do vmode = EULER_VIEW_SCHLIEREN, EULER_VIEW_PRESSURE
      sim%view_mode = vmode
      call euler_display_field(sim, disp)
      call expect(all(ieee_is_finite(disp)) .and. minval(disp) >= 0.0_sp .and. maxval(disp) <= 1.0_sp, &
           'euler_display_field finite and in [0, 1]')
      call euler_render_rgb(sim, lut, DISPLAY_OLED, rgb, 120, 64)
      call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255 .and. maxval(rgb) > 120, &
           'euler_render_rgb produces high-contrast bounded RGB frame')
    end do
    sim%view_mode = EULER_VIEW_SCHLIEREN
    call euler_render_rgb(sim, lut, DISPLAY_CRT, rgb, 120, 64)
    call euler_render_rgb(sim, lut, DISPLAY_VECTOR, rgb, 120, 64)
    call euler_render_rgb(sim, lut, DISPLAY_LCD, rgb, 120, 64)
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255, 'euler_render_rgb supports CRT/Vector/LCD optics')
    deallocate(disp, rgb)

    ! 3. Shock-Bubble RM + 2D Riemann + interactive pulse/stir + bit-exact determinism.
    call euler_init(s1, 48, 32, 2.0_dp, 1.0_dp, 1.4_dp, EULER_BC_SUPERSONIC_IN, EULER_BC_WALL, st)
    call euler_init(s2, 48, 32, 2.0_dp, 1.0_dp, 1.4_dp, EULER_BC_SUPERSONIC_IN, EULER_BC_WALL, st)
    call euler_init_preset(s1, euler_preset_from_name('bubble'))
    call euler_init_preset(s2, EULER_PRESET_SHOCK_BUBBLE)
    do k = 1, 12
      call euler_step_cfl(s1, dt_u, 0.04_dp)
      call euler_step_cfl(s2, dt_u, 0.04_dp)
    end do
    ck1 = euler_checksum(s1); ck2 = euler_checksum(s2)
    call expect(ck1 == ck2 .and. ck1 /= 0_i64, 'Shock-Bubble RM is bit-exact deterministic')

    call euler_pulse(s1)
    call euler_stir(s1, 0.5_sp, 0.5_sp, 1.0_sp)
    call euler_step_cfl(s1, dt_u)
    call expect(all(ieee_is_finite(s1%rho)) .and. dt_u > 0.0_dp, 'interactive pulse/stir stays finite')

    call euler_init_preset(s1, euler_preset_from_name('riemann'))
    call euler_step(s1, 0.15_dp)
    call expect(all(ieee_is_finite(s1%rho)) .and. minval(s1%rho) > 0.0_dp, '2D 4-quadrant Riemann stays positive')
    call expect(len_trim(euler_preset_name(EULER_PRESET_BOW_SHOCK)) > 0 .and. &
                euler_preset_from_name('blast') == EULER_PRESET_SEDOV .and. &
                euler_preset_from_name('sod') == EULER_PRESET_SOD, 'preset names & parsers work')

    ! 4. Argument guards.
    call euler_init(bad, 4, 4, 1.0_dp, 1.0_dp, 1.4_dp, EULER_BC_WALL, EULER_BC_WALL, st)
    call expect(.not. status_is_ok(st), 'reject nx < 8')
    call euler_init(bad, 16, 16, 1.0_dp, 1.0_dp, 0.9_dp, EULER_BC_WALL, EULER_BC_WALL, st)
    call expect(.not. status_is_ok(st), 'reject gamma <= 1.01')
    call euler_init(bad, 16, 16, -1.0_dp, 1.0_dp, 1.4_dp, EULER_BC_WALL, EULER_BC_WALL, st)
    call expect(.not. status_is_ok(st), 'reject lx <= 0')

    ! 5. Wave 42 regression: Schlieren y-gradient downstream of a solid obstacle cell must
    !    NOT stay clamped to j across the wake (jm_c/jp_c must be per-cell).
    block
      type(euler_sim_t) :: sw
      real(sp), allocatable :: sd(:, :)
      integer :: ii, jj
      call euler_init(sw, 24, 16, 2.0_dp, 1.0_dp, 1.4_dp, EULER_BC_WALL, EULER_BC_WALL, st)
      call expect(status_is_ok(st), 'euler_init wake gradient regression grid')
      sw%mask = 1
      sw%mask(6, 8) = 0
      do jj = 1, 16
        do ii = 1, 24
          sw%rho(ii, jj) = 1.0_dp + 0.25_dp * real(jj, dp)
          sw%mx(ii, jj) = 0.0_dp; sw%my(ii, jj) = 0.0_dp
          sw%en(ii, jj) = 1.0_dp / (sw%gamma - 1.0_dp)
        end do
      end do
      allocate(sd(24, 16))
      sw%view_mode = EULER_VIEW_SCHLIEREN
      call euler_display_field(sw, sd)
      ! Row jj=8 maps to sd(:, 16 - 8 + 1) = sd(:, 9). Upstream (ii=3) and downstream (ii=18)
      ! both have identical drdy = 0.25/dy, so their Schlieren values must match!
      call expect(abs(sd(3, 9) - sd(18, 9)) < 1.0e-5_sp .and. sd(18, 9) > 0.5_sp, &
           'Schlieren y-gradient downstream of solid obstacle matches upstream (no wake smear)')
      deallocate(sd)
      call euler_destroy(sw)
    end block

    ! 5. Wave 44 flat-array GPU-offloadable Euler benchmark kernel bit-exact parity.
    block
      real(sp), allocatable :: face(:, :, :), flux(:, :, :, :)
      real(dp) :: relative
      integer :: ldx_e, st_e
      real(sp), allocatable :: ul(:, :, :), ud(:, :, :), u1e(:, :, :), we(:, :, :), sxe(:, :, :), sye(:, :, :)
      real(sp) :: diff_e
      ldx_e = euler_bench_ldx(48)
      call expect(ldx_e == 96, 'euler_bench_ldx produces odd-128B stride')
      allocate(ul(ldx_e, 4, 48), ud(ldx_e, 4, 48), u1e(ldx_e, 4, 48))
      allocate(we(ldx_e, 4, 48), sxe(ldx_e, 4, 48), sye(ldx_e, 4, 48))
      u1e = 0.0_sp; we = 0.0_sp; sxe = 0.0_sp; sye = 0.0_sp
      call euler_bench_init_sp(ul, 48, 48, ldx_e, 1.4_sp)
      call euler_bench_init_sp(ud, 48, 48, ldx_e, 1.4_sp)
      allocate(face(ldx_e, 4, 48), flux(ldx_e, 4, 48, 2))
      face = ul
      do st_e = 1, 4
        call euler_bench_step_sp(ul, u1e, we, sxe, sye, 48, 48, ldx_e, 1.4_sp, 0.08_sp, .false.)
        call euler_bench_step_sp(face, u1e, we, sxe, sye, 48, 48, ldx_e, 1.4_sp, 0.08_sp, .true., flux)
        relative = sqrt(sum((real(face(1:48, :, :), dp) - real(ul(1:48, :, :), dp))**2) / &
             sum(real(ul(1:48, :, :), dp)**2))
        call expect(relative <= 1.e-5_dp, 'euler shared face fluxes agree with all conserved fields')
        if (index(compiler_options(), '-ffp-contract=off') > 0) then
          call expect(all(transfer(face(1:48, :, :), [0_i32]) == transfer(ul(1:48, :, :), [0_i32])), &
               'euler shared face fluxes match every bit with contraction disabled')
        end if
        call euler_bench_step_sp(ud, u1e, we, sxe, sye, 48, 48, ldx_e, 1.4_sp, 0.08_sp, .true.)
      end do
      diff_e = maxval(abs(ul(1:48, 1:4, 1:48) - ud(1:48, 1:4, 1:48)))
      call expect(diff_e == 0.0_sp .and. minval(ud(1:48, 1, 1:48)) > 0.1_sp, &
           'Wave 44 flat-array Euler bench do_concurrent matches explicit_loop bit-for-bit (0.00E+00)')
      deallocate(ul, ud, u1e, we, sxe, sye)
    end block

    ! 6. Wave 47: 5th-order WENO5-Z + SSP-RK3 on Shu (1998) Vortex & Shu-Osher (1989) Shock-Entropy.
    block
      type(euler_sim_t) :: sw, sm
      type(euler_diag_t) :: dw0, dw1
      integer :: n_arr(2), ig, ii, jj, n_peaks, sub_k
      real(dp) :: err_w(2), ord_w, xc, yc, r_ex, u_ex, v_ex, p_ex, s_err, s_ref, de_w, amp_w, amp_m, dt_s

      n_arr = [40, 80]
      do ig = 1, 2
        call euler_init(sw, n_arr(ig), n_arr(ig), 10.0_dp, 10.0_dp, 1.4_dp, &
             EULER_BC_PERIODIC, EULER_BC_PERIODIC, st)
        call euler_set_order(sw, 5)
        call expect(sw%recon_kind == EULER_RECON_WENO5Z, 'euler_set_order(5) selects WENO5-Z')
        sw%cfl = 0.15_dp
        call euler_init_shu_vortex(sw, 5.0_dp)
        call euler_diagnostics(sw, dw0)
        do sub_k = 1, 500
          if (sw%sim_time >= 1.0_dp - 1.0e-12_dp) exit
          call euler_step_cfl(sw, dt_s, 1.0_dp - sw%sim_time)
        end do
        call euler_diagnostics(sw, dw1)
        de_w = abs(dw1%energy - dw0%energy) / max(1.0e-12_dp, abs(dw0%energy))
        s_err = 0.0_dp; s_ref = 0.0_dp
        do jj = 1, n_arr(ig)
          yc = (real(jj, dp) - 0.5_dp) * sw%dy
          do ii = 1, n_arr(ig)
            xc = (real(ii, dp) - 0.5_dp) * sw%dx
            call euler_shu_vortex_exact(xc, yc, sw%sim_time, 10.0_dp, 10.0_dp, 1.4_dp, 5.0_dp, r_ex, u_ex, v_ex, p_ex)
            s_err = s_err + (sw%rho(ii, jj) - r_ex)**2
            s_ref = s_ref + r_ex**2
          end do
        end do
        err_w(ig) = sqrt(s_err / max(1.0e-30_dp, s_ref))
        call expect(de_w < 1.0e-13_dp .and. dw1%floor_repairs == 0, 'WENO5-Z Shu vortex conserves energy (<1e-13)')
        call euler_destroy(sw)
      end do
      ord_w = log(err_w(1) / max(1.0e-30_dp, err_w(2))) / log(2.0_dp)
      write(output_unit, '(a,es10.3,a,es10.3,a,f5.2)') &
           '[WENO5-Z Shu Vortex t=1.0] L2(40)=', err_w(1), ' L2(80)=', err_w(2), ' p=', ord_w
      call expect(ord_w >= 4.2_dp .and. err_w(2) < 8.0e-5_dp, &
           'Wave 47 WENO5-Z + SSP-RK3 achieves high-order (>=4.2) convergence on Shu vortex')

      ! Shu-Osher (1989) Mach-3 shock-entropy wave interaction: integrate fully to t = 1.8.
      call euler_init(sw, 300, 4, 10.0_dp, 0.2_dp, 1.4_dp, EULER_BC_OUTFLOW, EULER_BC_PERIODIC, st)
      call euler_set_order(sw, 5)
      call euler_init_preset(sw, euler_preset_from_name('shuosher'))
      call expect(euler_preset_from_name('shuosher') == EULER_PRESET_SHU_OSHER .and. &
                  len_trim(euler_preset_name(EULER_PRESET_SHU_OSHER)) > 0, 'shuosher preset name & parser work')
      sw%cfl = 0.35_dp
      do sub_k = 1, 3000
        if (sw%sim_time >= 1.8_dp - 1.0e-12_dp) exit
        call euler_step_cfl(sw, dt_s, 1.8_dp - sw%sim_time)
      end do
      call euler_diagnostics(sw, dw1)

      call euler_init(sm, 300, 4, 10.0_dp, 0.2_dp, 1.4_dp, EULER_BC_OUTFLOW, EULER_BC_PERIODIC, st)
      call euler_init_shu_osher(sm)
      sm%cfl = 0.35_dp
      do sub_k = 1, 3000
        if (sm%sim_time >= 1.8_dp - 1.0e-12_dp) exit
        call euler_step_cfl(sm, dt_s, 1.8_dp - sm%sim_time)
      end do

      ! Measure post-shock entropy-wave peak-to-trough variation in x in [0.0, 2.35] (cells 150..220).
      n_peaks = 0
      do ii = 151, 219
        if (sw%rho(ii, 2) > sw%rho(ii - 1, 2) .and. sw%rho(ii, 2) > sw%rho(ii + 1, 2)) n_peaks = n_peaks + 1
      end do
      amp_w = maxval(sw%rho(150:220, 2)) - minval(sw%rho(150:220, 2))
      amp_m = maxval(sm%rho(150:220, 2)) - minval(sm%rho(150:220, 2))
      write(output_unit, '(a,i0,a,f6.3,a,f6.3,a,i0)') &
           '[Shu-Osher 300x4 t=1.8] WENO5-Z peaks=', n_peaks, ' amp(WENO5Z)=', amp_w, &
           ' amp(MUSCL)=', amp_m, ' repairs=', dw1%floor_repairs
      call expect(dw1%floor_repairs == 0 .and. dw1%min_rho > 0.5_dp .and. n_peaks >= 3 .and. amp_w > amp_m, &
           'Wave 47 WENO5-Z resolves Shu-Osher post-shock acoustic-entropy waves sharper than MUSCL')
      call euler_destroy(sw)
      call euler_destroy(sm)
    end block

    call euler_destroy(sim)
    call euler_destroy(s1)
    call euler_destroy(s2)

    ! Wave 66 (issue #119): 2D Euler pencil-batched SIMD parity & bit-exact check.
    block
      integer, parameter :: NP = 32
      integer :: ldxp, sp_k
      real(sp), allocatable :: up(:, :, :), ur(:, :, :), u1p(:, :, :), wp(:, :, :)
      real(sp), allocatable :: sxp(:, :, :), syp(:, :, :), dup(:, :, :)
      real(dp) :: rel_p
      ldxp = euler_bench_ldx(NP)
      allocate(up(ldxp, 4, NP), ur(ldxp, 4, NP), u1p(ldxp, 4, NP), wp(ldxp, 4, NP))
      allocate(sxp(ldxp, 4, NP), syp(ldxp, 4, NP), dup(ldxp, 4, NP))
      u1p = 0.0_sp; wp = 0.0_sp; sxp = 0.0_sp; syp = 0.0_sp; dup = 0.0_sp
      call euler_bench_init_sp(ur, NP, NP, ldxp, 1.4_sp)
      up = ur
      do sp_k = 1, 4
        call euler_bench_step_sp(ur, u1p, wp, sxp, syp, NP, NP, ldxp, 1.4_sp, 0.08_sp, .false.)
        call euler_bench_step_pencil_sp(up, u1p, wp, sxp, syp, dup, NP, NP, ldxp, 1.4_sp, 0.08_sp, .true.)
      end do
      rel_p = sqrt(sum((real(up(1:NP, :, 1:NP), dp) - real(ur(1:NP, :, 1:NP), dp))**2) / &
           max(1.0e-30_dp, sum(real(ur(1:NP, :, 1:NP), dp)**2)))
      call expect(rel_p <= 1.0e-5_dp, '2D Euler pencil SIMD matches scalar reference')
      if (index(compiler_options(), '-ffp-contract=off') > 0) then
        call expect(all(transfer(up(1:NP, :, 1:NP), [0_i32]) == transfer(ur(1:NP, :, 1:NP), [0_i32])), &
             '2D Euler pencil SIMD matches scalar bit-for-bit with contraction disabled')
      end if
      deallocate(up, ur, u1p, wp, sxp, syp, dup)
    end block
  end subroutine test_mach3_bow_shock_and_presets

  subroutine expect(cond, msg)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    if (.not. cond) then
      failures = failures + 1
      write(output_unit, '(a,a)') 'FAIL: ', msg
    end if
  end subroutine expect

end program check_euler
