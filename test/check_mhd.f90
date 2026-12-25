!> Wave 43 verification suite: 2D Compressible MHD + Constrained Transport (Kernel K22).
!>
!> Verifies:
!>   1. Input validation and NaN/bounds rejection.
!>   2. Toth (2000) oblique circularly polarized Alfven wave exact nonlinear oracle
!>      (2nd-order convergence across 32x32 -> 64x64 at t=1.0, exact div_h(B)=0).
!>   3. Brio-Wu (1988) 1D MHD shock tube (constant Bx=0.75, y-invariance, compound wave).
!>   4. Orszag-Tang (1979) 2D MHD turbulence (current-sheet growth, mass/energy/div(B)=0).
!>   5. Resistive double Harris reconnection (Ohmic heating, energy conservation, SWPC Kp drive).
!>   6. Divergence-free interactive pulse/stir, determinism, and 4-view 24-bit RGB rendering.
program check_mhd
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: palette_lut_t, palette_init, THEME_ICE, &
       DISPLAY_OLED, DISPLAY_CRT, DISPLAY_VECTOR, DISPLAY_LCD
  use swirltran_mhd, only: MHD_BC_PERIODIC, MHD_BC_OUTFLOW, &
       MHD_PRESET_ORSZAG, MHD_PRESET_RECONNECTION, MHD_PRESET_BRIOWU, MHD_PRESET_ALFVEN, &
       MHD_VIEW_PLASMA, MHD_VIEW_CURRENT, MHD_VIEW_BMAG, MHD_VIEW_DENSITY, &
       mhd_sim_t, mhd_diag_t, mhd_init, mhd_destroy, &
       mhd_init_orszag_tang, mhd_init_reconnection, mhd_init_brio_wu, &
       mhd_init_alfven, mhd_init_preset, mhd_apply_solar_kp, &
       mhd_step, mhd_step_cfl, mhd_pulse, mhd_stir, &
       mhd_diagnostics, mhd_display_field, mhd_render_rgb, mhd_checksum, &
       mhd_alfven_exact, mhd_preset_from_name, mhd_preset_name, mhd_view_name, &
       mhd_bench_ldx, mhd_bench_init_sp, mhd_bench_step_sp, mhd_bench_step_pencil_sp
  implicit none

  integer :: failures, i, j, vm, dp_prof
  type(status_t) :: st
  type(mhd_sim_t) :: sim, sim2
  type(mhd_diag_t) :: dg0, dg1, dg_kp1, dg_kp8
  type(palette_lut_t) :: lut
  real(dp) :: err32, err64, ord_p, dm_rel, de_rel, max_y_diff, max_bx_err, dt_u, nan_d
  real(dp) :: by_left, by_right, r_min_mid
  real(sp), allocatable :: disp(:, :)
  integer, allocatable :: rgb(:, :, :)
  integer(i64) :: h1, h2
  logical :: any_diff

  failures = 0
  nan_d = ieee_value(0.0_dp, ieee_quiet_nan)

  ! 1. Input validation & NaN rejection.
  call mhd_init(sim, 4, 4, 1.0_dp, 1.0_dp, 1.66_dp, MHD_BC_PERIODIC, MHD_BC_PERIODIC, st)
  call expect(.not. status_is_ok(st), 'mhd_init rejects undersized grid')
  call mhd_init(sim, 16, 16, nan_d, 1.0_dp, 1.66_dp, MHD_BC_PERIODIC, MHD_BC_PERIODIC, st)
  call expect(.not. status_is_ok(st), 'mhd_init rejects NaN lx')
  call mhd_init(sim, 16, 16, 1.0_dp, 1.0_dp, 1.0_dp, MHD_BC_PERIODIC, MHD_BC_PERIODIC, st)
  call expect(.not. status_is_ok(st), 'mhd_init rejects gamma <= 1.01')
  call mhd_init(sim, 16, 16, 1.0_dp, 1.0_dp, 1.66_dp, 99, MHD_BC_PERIODIC, st)
  call expect(.not. status_is_ok(st), 'mhd_init rejects invalid bc_x')
  call mhd_init(sim, 16, 16, 1.0_dp, 1.0_dp, 1.66_dp, MHD_BC_PERIODIC, MHD_BC_PERIODIC, st, eta=-0.1_dp)
  call expect(.not. status_is_ok(st), 'mhd_init rejects negative eta')
  call expect(mhd_preset_from_name('reconnection') == MHD_PRESET_RECONNECTION .and. &
              mhd_preset_from_name('briowu') == MHD_PRESET_BRIOWU .and. &
              mhd_preset_from_name('alfven') == MHD_PRESET_ALFVEN .and. &
              mhd_preset_from_name('orszag') == MHD_PRESET_ORSZAG, &
              'mhd_preset_from_name resolves all 4 preset slugs')
  call expect(len_trim(mhd_preset_name(MHD_PRESET_ORSZAG)) > 0 .and. &
              len_trim(mhd_view_name(MHD_VIEW_PLASMA)) > 0, &
              'mhd_preset_name and mhd_view_name return non-empty labels')

  ! 2. Toth (2000) Oblique Circularly Polarized Alfven Wave exact nonlinear oracle (t = 1.0).
  err32 = run_alfven_error(32, dm_rel, de_rel, dg0)
  err64 = run_alfven_error(64, dm_rel, de_rel, dg1)
  ord_p = log(err32 / max(1.0e-15_dp, err64)) / log(2.0_dp)
  write(output_unit, '(a,es10.3,a,es10.3,a,f5.2,a,es9.2,a,es9.2)') &
       '[MHD Alfven 45deg T=1.0] L2(32)=', err32, ' L2(64)=', err64, &
       ' p=', ord_p, ' divB_rel=', dg1%max_div_b_rel, ' dE/E=', de_rel
  call expect(err32 < 2.5e-2_dp .and. err64 < 8.0e-3_dp, 'Alfven wave L2 error tight at 32^2 and 64^2')
  call expect(ord_p >= 1.65_dp, 'Alfven wave achieves 2nd-order convergence (p >= 1.65)')
  call expect(dg1%max_div_b_rel < 1.0e-14_dp .and. dg1%max_div_b < 1.0e-12_dp, &
       'Alfven wave preserves dimensionless div_h(B) < 1e-14')
  call expect(dm_rel < 1.0e-13_dp .and. de_rel < 1.0e-12_dp, 'Alfven wave conserves mass and total energy')

  ! 3. Brio-Wu (1988) 1D MHD Shock Tube (gamma = 2.0, Bx = 0.75).
  call mhd_init(sim, 128, 8, 1.0_dp, 0.25_dp, 2.0_dp, MHD_BC_OUTFLOW, MHD_BC_PERIODIC, st)
  call expect(status_is_ok(st), 'Brio-Wu init succeeds')
  call mhd_init_brio_wu(sim)
  call mhd_diagnostics(sim, dg0)
  call mhd_step(sim, 0.10_dp)
  call mhd_diagnostics(sim, dg1)
  max_bx_err = maxval(abs(sim%bx_f - 0.75_dp))
  max_y_diff = 0.0_dp
  do j = 2, sim%ny
    do i = 1, sim%nx
      max_y_diff = max(max_y_diff, abs(sim%rho(i, j) - sim%rho(i, 1)))
      max_y_diff = max(max_y_diff, abs(sim%by(i, j) - sim%by(i, 1)))
    end do
  end do
  by_left = sim%by(10, 1)
  by_right = sim%by(sim%nx - 10, 1)
  r_min_mid = minval(sim%rho(40:90, 1))
  write(output_unit, '(a,es9.2,a,es9.2,a,es9.2,a,f6.3,a,i0)') &
       '[MHD Brio-Wu 128x8 t=0.10] max|divB|=', dg1%max_div_b, ' |dBx|=', max_bx_err, &
       ' y_sym=', max_y_diff, ' min_rho_mid=', r_min_mid, ' repairs=', dg1%floor_repairs
  call expect(dg1%max_div_b < 1.0e-13_dp, 'Brio-Wu preserves div_h(B) < 1e-13')
  call expect(max_bx_err < 1.0e-13_dp, 'Brio-Wu keeps normal Bx = 0.75 constant')
  call expect(max_y_diff < 1.0e-13_dp, 'Brio-Wu maintains exact 1D y-invariance')
  call expect(by_left > 0.9_dp .and. by_right < -0.9_dp .and. r_min_mid < 0.75_dp, &
       'Brio-Wu resolves MHD compound wave and By polarity reversal')
  call expect(dg1%min_rho > 0.05_dp .and. dg1%min_p > 0.02_dp .and. dg1%floor_repairs == 0, &
       'Brio-Wu stays positive with zero floor repairs')
  call mhd_destroy(sim)

  ! 4. Orszag-Tang (1979) 2D MHD Turbulence (64x64, t = 0.35).
  call mhd_init(sim, 64, 64, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, MHD_BC_PERIODIC, MHD_BC_PERIODIC, st)
  call expect(status_is_ok(st), 'Orszag-Tang init succeeds')
  call mhd_init_orszag_tang(sim)
  call mhd_diagnostics(sim, dg0)
  do i = 1, 14
    call mhd_step(sim, 0.025_dp)
  end do
  call mhd_diagnostics(sim, dg1)
  dm_rel = abs(dg1%mass - dg0%mass) / max(1.0e-12_dp, abs(dg0%mass))
  de_rel = abs(dg1%energy - dg0%energy) / max(1.0e-12_dp, abs(dg0%energy))
  write(output_unit, '(a,f6.2,a,f6.2,a,es9.2,a,es9.2,a,es9.2,a,i0)') &
       '[MHD Orszag-Tang 64x64 t=0.35] max|Jz|=', dg0%max_jz, '->', dg1%max_jz, &
       ' divB_rel=', dg1%max_div_b_rel, ' dM/M=', dm_rel, ' dE/E=', de_rel, ' repairs=', dg1%floor_repairs
  call expect(dg0%max_div_b_rel < 1.0e-14_dp .and. dg1%max_div_b_rel < 1.0e-14_dp .and. &
              dg1%max_div_b < 1.0e-12_dp, &
       'Orszag-Tang preserves discrete div_h(B)_rel < 1e-14 through shock turbulence')
  call expect(dg1%max_jz > 2.5_dp * dg0%max_jz, &
       'Orszag-Tang develops intensified thin current sheets (max|Jz| > 2.5x)')
  call expect(dm_rel < 1.0e-13_dp .and. de_rel < 1.0e-12_dp, &
       'Orszag-Tang conserves mass and total energy to machine precision')
  call expect(dg1%min_rho > 0.0_dp .and. dg1%min_p > 0.0_dp .and. dg1%floor_repairs == 0, &
       'Orszag-Tang stays strictly positive with zero floor repairs')

  ! Interactive divergence-free pulse & stir check on Orszag-Tang state.
  call mhd_pulse(sim)
  call mhd_stir(sim, 0.28_sp, 0.72_sp, -1.2_sp)
  call mhd_step_cfl(sim, dt_u, 0.02_dp)
  call mhd_diagnostics(sim, dg1)
  call expect(dt_u > 0.0_dp .and. dg1%max_div_b_rel < 1.0e-14_dp .and. dg1%max_div_b < 1.0e-12_dp, &
       'Interactive mhd_pulse + mhd_stir + mhd_step_cfl preserve div_h(B)_rel < 1e-14')

  ! 5. Resistive Harris Reconnection (eta > 0): Ohmic heating + energy conservation + SWPC Kp.
  call mhd_init_reconnection(sim, eta_in=2.5e-3_dp)
  call mhd_diagnostics(sim, dg0)
  do i = 1, 10
    call mhd_step(sim, 0.025_dp)
  end do
  call mhd_diagnostics(sim, dg1)
  dm_rel = abs(dg1%mass - dg0%mass) / max(1.0e-12_dp, abs(dg0%mass))
  de_rel = abs(dg1%energy - dg0%energy) / max(1.0e-12_dp, abs(dg0%energy))
  write(output_unit, '(a,es10.3,a,es10.3,a,es9.2,a,es9.2)') &
       '[MHD Harris Reconnection eta=2.5e-3] Emag=', dg0%mag_energy, '->', dg1%mag_energy, &
       ' divB_rel=', dg1%max_div_b_rel, ' dE/E=', de_rel
  call expect(dg1%max_div_b_rel < 1.0e-14_dp .and. dg1%max_div_b < 1.0e-12_dp, &
       'Resistive reconnection preserves div_h(B)_rel < 1e-14')
  call expect(dg1%mag_energy < dg0%mag_energy .and. dg1%int_energy > dg0%int_energy, &
       'Resistive reconnection converts magnetic energy into Ohmic plasma heat')
  call expect(dm_rel < 1.0e-13_dp .and. de_rel < 1.0e-11_dp, &
       'Resistive Poynting flux conserves total energy across reconnection')

  call mhd_apply_solar_kp(sim, 1.0_dp)
  call mhd_diagnostics(sim, dg_kp1)
  call mhd_apply_solar_kp(sim, 8.3_dp)
  call mhd_diagnostics(sim, dg_kp8)
  call expect(dg_kp8%mag_energy > dg_kp1%mag_energy .and. dg_kp8%max_div_b_rel < 1.0e-14_dp, &
       'NOAA SWPC Kp=8.3 solar storm drive boosts magnetic energy with div_h(B)_rel < 1e-14')

  ! 6. Bit-exact determinism + 4-view 24-bit RGB & scalar display checks.
  call mhd_init(sim2, 64, 64, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, MHD_BC_PERIODIC, MHD_BC_PERIODIC, st)
  call mhd_init_preset(sim, MHD_PRESET_ORSZAG)
  call mhd_init_preset(sim2, MHD_PRESET_ORSZAG)
  call mhd_step(sim, 0.05_dp)
  call mhd_step(sim2, 0.05_dp)
  h1 = mhd_checksum(sim)
  h2 = mhd_checksum(sim2)
  call expect(h1 == h2 .and. h1 /= 0_i64, 'MHD checksum is non-zero and bit-exact deterministic')

  call palette_init(lut, THEME_ICE, st)
  allocate(disp(sim%nx, sim%ny), rgb(3, 96, 64))
  do vm = MHD_VIEW_PLASMA, MHD_VIEW_DENSITY
    sim%view_mode = vm
    call mhd_display_field(sim, disp)
    call expect(minval(disp) >= 0.0_sp .and. maxval(disp) <= 1.0_sp .and. maxval(disp) > minval(disp), &
         'mhd_display_field bounded and non-uniform for all 4 views')
    dp_prof = merge(DISPLAY_CRT, merge(DISPLAY_VECTOR, merge(DISPLAY_LCD, DISPLAY_OLED, vm == 4), vm == 3), vm == 2)
    call mhd_render_rgb(sim, lut, dp_prof, rgb, 96, 64)
    any_diff = (maxval(rgb) > minval(rgb))
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255 .and. any_diff, &
         'mhd_render_rgb produces valid non-uniform 24-bit RGB across views & display profiles')
  end do
  deallocate(disp, rgb)
  call mhd_destroy(sim)
  call mhd_destroy(sim2)

  ! 7. Flat real32 GPU-offloadable MHD benchmark kernel parity & discrete Flux-CT div(B)=0.
  call test_mhd_bench_sp()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_mhd: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_mhd: ', failures, ' failed'
    error stop 1
  end if

contains

  function run_alfven_error(n, dm_out, de_out, dg_end) result(err_l2)
    integer, intent(in) :: n
    real(dp), intent(out) :: dm_out, de_out
    type(mhd_diag_t), intent(out) :: dg_end
    real(dp) :: err_l2
    type(mhd_sim_t) :: s
    type(mhd_diag_t) :: d0
    type(status_t) :: st_a
    integer :: ii, jj, k
    real(dp) :: x, y, r0, u0, v0, w0, p0, bx0, by0, bz0, s_err, s_ref

    call mhd_init(s, n, n, sqrt(2.0_dp), sqrt(2.0_dp), 5.0_dp / 3.0_dp, &
                  MHD_BC_PERIODIC, MHD_BC_PERIODIC, st_a)
    call mhd_init_alfven(s)
    call mhd_diagnostics(s, d0)
    do k = 1, 20
      call mhd_step(s, 0.05_dp)
    end do
    call mhd_diagnostics(s, dg_end)
    dm_out = abs(dg_end%mass - d0%mass) / max(1.0e-12_dp, abs(d0%mass))
    de_out = abs(dg_end%energy - d0%energy) / max(1.0e-12_dp, abs(d0%energy))

    s_err = 0.0_dp
    s_ref = 0.0_dp
    do jj = 1, n
      do ii = 1, n
        x = (real(ii, dp) - 0.5_dp) * s%dx
        y = (real(jj, dp) - 0.5_dp) * s%dy
        call mhd_alfven_exact(x, y, s%sim_time, r0, u0, v0, w0, p0, bx0, by0, bz0)
        s_err = s_err + (s%bz(ii, jj) - bz0)**2 + (s%bx(ii, jj) - bx0)**2 + (s%by(ii, jj) - by0)**2
        s_ref = s_ref + bz0**2 + bx0**2 + by0**2
      end do
    end do
    err_l2 = sqrt(s_err / max(1.0e-15_dp, s_ref))
    call mhd_destroy(s)
  end function run_alfven_error

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

  subroutine test_mhd_bench_sp()
    integer, parameter :: NB = 48
    integer :: ldx, k, ii, jj, im, jm
    real(sp), allocatable :: u_dc(:, :, :), u1(:, :, :), w(:, :, :), fx(:, :, :), fy(:, :, :)
    real(sp), allocatable :: bxf_dc(:, :), byf_dc(:, :), bxf1(:, :), byf1(:, :), ezc(:, :)
    real(sp), allocatable :: u_sq(:, :, :), bxf_sq(:, :), byf_sq(:, :)
    real(sp) :: gam_sp, dt_dx, max_divb, div_c, diff_u, diff_b, min_r

    ldx = mhd_bench_ldx(NB)
    call expect(ldx == 96 .and. mhd_bench_ldx(64) == 96 .and. mhd_bench_ldx(96) == 96, &
         'mhd_bench_ldx pads to odd multiple of 32 floats (128 B cache line)')

    allocate(u_dc(ldx, 8, NB), u1(ldx, 8, NB), w(ldx, 8, NB), fx(ldx, 8, NB), fy(ldx, 8, NB))
    allocate(bxf_dc(ldx, NB), byf_dc(ldx, NB), bxf1(ldx, NB), byf1(ldx, NB), ezc(ldx, NB))
    allocate(u_sq(ldx, 8, NB), bxf_sq(ldx, NB), byf_sq(ldx, NB))
    u1 = 0.0_sp; w = 0.0_sp; fx = 0.0_sp; fy = 0.0_sp; bxf1 = 0.0_sp; byf1 = 0.0_sp; ezc = 0.0_sp

    gam_sp = 5.0_sp / 3.0_sp
    dt_dx = 0.10_sp
    call mhd_bench_init_sp(u_dc, bxf_dc, byf_dc, NB, NB, ldx, gam_sp)
    u_sq = u_dc; bxf_sq = bxf_dc; byf_sq = byf_dc

    do k = 1, 6
      call mhd_bench_step_sp(u_dc, u1, w, fx, fy, bxf_dc, byf_dc, bxf1, byf1, ezc, &
           NB, NB, ldx, gam_sp, dt_dx, use_dc=.true.)
    end do
    do k = 1, 6
      call mhd_bench_step_sp(u_sq, u1, w, fx, fy, bxf_sq, byf_sq, bxf1, byf1, ezc, &
           NB, NB, ldx, gam_sp, dt_dx, use_dc=.false.)
    end do

    diff_u = maxval(abs(u_dc(1:NB, :, 1:NB) - u_sq(1:NB, :, 1:NB)))
    diff_b = max(maxval(abs(bxf_dc(1:NB, 1:NB) - bxf_sq(1:NB, 1:NB))), &
                 maxval(abs(byf_dc(1:NB, 1:NB) - byf_sq(1:NB, 1:NB))))
    min_r = minval(u_dc(1:NB, 1, 1:NB))
    max_divb = 0.0_sp
    do jj = 1, NB
      jm = merge(NB, jj - 1, jj == 1)
      do ii = 1, NB
        im = merge(NB, ii - 1, ii == 1)
        div_c = abs((bxf_dc(ii, jj) - bxf_dc(im, jj)) + (byf_dc(ii, jj) - byf_dc(ii, jm)))
        if (div_c > max_divb) max_divb = div_c
      end do
    end do
    write(output_unit, '(a,es9.2,a,es9.2,a,f6.3)') &
         '[MHD Bench sp 48x48 6 steps] max|div_h(B)|=', real(max_divb, dp), &
         ' dc_diff=', real(max(diff_u, diff_b), dp), ' min_rho=', real(min_r, dp)
    call expect(diff_u == 0.0_sp .and. diff_b == 0.0_sp, &
         'mhd_bench_step_sp do-concurrent matches sequential bit-for-bit')
    call expect(max_divb < 5.0e-6_sp, 'mhd_bench_step_sp preserves Flux-CT div_h(B) to real32 machine eps')
    call expect(min_r > 0.05_sp, 'mhd_bench_step_sp preserves strictly positive plasma density')

    ! Wave 66 (issue #119): 2.5D MHD pencil-batched SIMD HLLE parity & div(B) check.
    call mhd_bench_init_sp(u_dc, bxf_dc, byf_dc, NB, NB, ldx, gam_sp)
    do k = 1, 6
      call mhd_bench_step_pencil_sp(u_dc, u1, w, fx, fy, bxf_dc, byf_dc, bxf1, byf1, ezc, &
           NB, NB, ldx, gam_sp, dt_dx, use_dc=.true.)
    end do
    diff_u = maxval(abs(u_dc(1:NB, :, 1:NB) - u_sq(1:NB, :, 1:NB)))
    diff_b = max(maxval(abs(bxf_dc(1:NB, 1:NB) - bxf_sq(1:NB, 1:NB))), &
                 maxval(abs(byf_dc(1:NB, 1:NB) - byf_sq(1:NB, 1:NB))))
    call expect(diff_u <= 1.0e-5_sp .and. diff_b <= 1.0e-5_sp, &
         'mhd_bench_step_pencil_sp matches sequential HLLE reference')

    deallocate(u_dc, u1, w, fx, fy, bxf_dc, byf_dc, bxf1, byf1, ezc, u_sq, bxf_sq, byf_sq)
  end subroutine test_mhd_bench_sp

end program check_mhd
