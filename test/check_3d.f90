!> Wave 34 verification oracle suite for the pure-Fortran 3D D3Q19 fluid solver
!> and Beer-Lambert volumetric raymarcher (src/core/swirltran_3d.f90):
!>   1. Exact D3Q19 equilibrium moments (mass, momentum, 2nd-order stress tensor).
!>   2. 3D periodic mass and 3-component momentum conservation.
!>   3. Exact 3D shear-wave viscosity decay oracle nu = (tau - 0.5) / 3.
!>   4. Exact 3D plane-Poiseuille channel flow with halfway bounce-back walls.
!>   5. Kay-Kajiya ray-box slab intersection, scalar/RGB volumetric raymarching,
!>      buoyant 3D plume, peeled benchmark kernel parity, and bit-exact determinism.
program check_3d
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: THEME_ICE, DISPLAY_OLED, DISPLAY_CRT, &
       DISPLAY_VECTOR, DISPLAY_LCD, palette_lut_t, palette_init
  use swirltran_netcdf, only: vtk_write_volume_3d
  use swirltran_3d, only: FLUID3D_BC_PERIODIC, FLUID3D_BC_CHANNEL_Y, &
       FLUID3D_PRESET_TAYLOR_GREEN, FLUID3D_VIEW_EMISSION, FLUID3D_VIEW_QCRIT, &
       CX19, CY19, CZ19, fluid3d_sim_t, fluid3d_diag_t, &
       fluid3d_init, fluid3d_destroy, fluid3d_init_vortex_rings, fluid3d_init_plume, &
       fluid3d_init_taylor_green, fluid3d_init_shear_wave, fluid3d_init_poiseuille, fluid3d_step, &
       fluid3d_pulse, fluid3d_orbit, fluid3d_zoom, fluid3d_set_cutaway, &
       fluid3d_set_les, fluid3d_set_view, &
       fluid3d_diagnostics, fluid3d_checksum, &
       fluid3d_ray_box, fluid3d_render_scalar, fluid3d_render_rgb, FLUID3D_MAX_LIFT, &
       lbm3d_eq_single, lbm3d_bench_step_sp, lbm3d_opt_ldx, lbm3d_opt_ldy, &
       lbm3d_bench_step_opt_sp, lbm3d_bench_step_aa_sp
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures

  failures = 0
  call test_d3q19_moments()
  call test_conservation_and_determinism()
  call test_3d_shear_wave_viscosity(0.75_dp)
  call test_3d_shear_wave_viscosity(1.05_dp)
  call test_3d_poiseuille_channel()
  call test_raymarch_plume_and_bench_parity()
  call test_eye_lift()
  call test_rotation_excess()

  if (failures > 0) then
    write(output_unit, '(a,i0,a)') 'check_3d: ', failures, ' failed'
    error stop 1
  end if
  write(output_unit, '(a)') 'check_3d: all passed'

contains

  subroutine test_d3q19_moments()
    real(dp) :: feq(0:18), rho, ux, uy, uz
    real(dp) :: m0, mx, my, mz, pxx, pyy, pzz, pxy, pxz, pyz, cs2
    integer :: q

    rho = 1.13_dp; ux = 0.042_dp; uy = -0.031_dp; uz = 0.027_dp
    cs2 = 1.0_dp / 3.0_dp
    call lbm3d_eq_single(rho, ux, uy, uz, feq)

    m0 = sum(feq)
    mx = sum(real(CX19, dp) * feq)
    my = sum(real(CY19, dp) * feq)
    mz = sum(real(CZ19, dp) * feq)
    pxx = 0.0_dp; pyy = 0.0_dp; pzz = 0.0_dp
    pxy = 0.0_dp; pxz = 0.0_dp; pyz = 0.0_dp
    do q = 0, 18
      pxx = pxx + real(CX19(q) * CX19(q), dp) * feq(q)
      pyy = pyy + real(CY19(q) * CY19(q), dp) * feq(q)
      pzz = pzz + real(CZ19(q) * CZ19(q), dp) * feq(q)
      pxy = pxy + real(CX19(q) * CY19(q), dp) * feq(q)
      pxz = pxz + real(CX19(q) * CZ19(q), dp) * feq(q)
      pyz = pyz + real(CY19(q) * CZ19(q), dp) * feq(q)
    end do

    call expect(abs(m0 - rho) < 1.0e-14_dp, 'D3Q19 zeroth moment sum(feq) == rho')
    call expect(abs(mx - rho * ux) < 1.0e-14_dp .and. &
                abs(my - rho * uy) < 1.0e-14_dp .and. &
                abs(mz - rho * uz) < 1.0e-14_dp, 'D3Q19 first moments match rho * u')
    call expect(abs(pxx - (rho * cs2 + rho * ux * ux)) < 1.0e-13_dp .and. &
                abs(pyy - (rho * cs2 + rho * uy * uy)) < 1.0e-13_dp .and. &
                abs(pzz - (rho * cs2 + rho * uz * uz)) < 1.0e-13_dp .and. &
                abs(pxy - rho * ux * uy) < 1.0e-13_dp .and. &
                abs(pxz - rho * ux * uz) < 1.0e-13_dp .and. &
                abs(pyz - rho * uy * uz) < 1.0e-13_dp, 'D3Q19 exact 2nd-order momentum flux tensor')
  end subroutine test_d3q19_moments

  subroutine test_conservation_and_determinism()
    type(fluid3d_sim_t) :: sim, sim2
    type(fluid3d_diag_t) :: d0, d1
    type(status_t) :: st
    integer :: s
    integer(i64) :: ck1, ck2

    call fluid3d_init(sim, 16, 16, 16, 0.65_dp, FLUID3D_BC_PERIODIC, st)
    call expect(status_is_ok(st), 'fluid3d_init 16^3 succeeds')
    call fluid3d_init_vortex_rings(sim, 2026_i64)
    call fluid3d_diagnostics(sim, d0)

    do s = 1, 20
      call fluid3d_step(sim)
    end do
    call fluid3d_diagnostics(sim, d1)
    ck1 = fluid3d_checksum(sim)

    call expect(abs(d1%mass - d0%mass) / d0%mass < 1.0e-13_dp, '3D periodic mass conserved to <1e-13')
    call expect(abs(d1%px - d0%px) < 1.0e-12_dp .and. &
                abs(d1%py - d0%py) < 1.0e-12_dp .and. &
                abs(d1%pz - d0%pz) < 1.0e-12_dp, '3D periodic momentum conserved to <1e-12')
    call expect(d1%ke > 0.0_dp .and. ieee_is_finite(d1%ke) .and. all(ieee_is_finite(sim%vis)), &
         '3D colliding vortex rings remain energetic and finite')

    call fluid3d_init(sim2, 16, 16, 16, 0.65_dp, FLUID3D_BC_PERIODIC, st)
    call fluid3d_init_vortex_rings(sim2, 2026_i64)
    do s = 1, 20
      call fluid3d_step(sim2)
    end do
    ck2 = fluid3d_checksum(sim2)
    call expect(ck1 == ck2, '3D D3Q19 solver is bit-exact deterministic')

    call fluid3d_destroy(sim)
    call fluid3d_destroy(sim2)

    ! Reject invalid dimensions, tau, and BC cleanly.
    call fluid3d_init(sim, 4, 16, 16, 0.65_dp, FLUID3D_BC_PERIODIC, st)
    call expect(.not. status_is_ok(st), 'fluid3d_init rejects undersized grid')
    call fluid3d_init(sim, 16, 16, 16, 0.50_dp, FLUID3D_BC_PERIODIC, st)
    call expect(.not. status_is_ok(st), 'fluid3d_init rejects unstable tau <= 0.505')
    call fluid3d_init(sim, 16, 16, 16, 0.70_dp, 99, st)
    call expect(.not. status_is_ok(st), 'fluid3d_init rejects unknown BC')
  end subroutine test_conservation_and_determinism

  subroutine test_3d_shear_wave_viscosity(tau_val)
    real(dp), intent(in) :: tau_val
    type(fluid3d_sim_t) :: sim
    type(status_t) :: st
    integer, parameter :: NX = 12, NY = 24, NZ = 24
    real(dp) :: ky, kz, a1, a2, nu_meas, nu_th, rel_err
    integer :: s

    call fluid3d_init(sim, NX, NY, NZ, tau_val, FLUID3D_BC_PERIODIC, st)
    call expect(status_is_ok(st), 'fluid3d_init for 3D shear wave')
    call fluid3d_init_shear_wave(sim, 0.01_dp)
    ky = 2.0_dp * PI_DP / real(NY, dp)
    kz = 2.0_dp * PI_DP / real(NZ, dp)

    do s = 1, 20
      call fluid3d_step(sim)
    end do
    a1 = shear_mode_amp(sim, ky, kz)
    do s = 1, 40
      call fluid3d_step(sim)
    end do
    a2 = shear_mode_amp(sim, ky, kz)

    nu_th = (tau_val - 0.5_dp) / 3.0_dp
    nu_meas = -log(a2 / a1) / ((ky * ky + kz * kz) * 40.0_dp)
    rel_err = abs(nu_meas - nu_th) / nu_th
    write(output_unit, '(a,f5.2,a,es10.3,a,es10.3,a,es9.2)') &
         '[3D Shear Wave tau=', tau_val, '] nu_meas=', nu_meas, &
         ' nu_th=', nu_th, ' rel_err=', rel_err
    call expect(rel_err < 0.01_dp, '3D shear wave viscosity matches (tau-0.5)/3 within 1%')
    call fluid3d_destroy(sim)
  end subroutine test_3d_shear_wave_viscosity

  pure real(dp) function shear_mode_amp(sim, ky, kz) result(amp)
    type(fluid3d_sim_t), intent(in) :: sim
    real(dp), intent(in) :: ky, kz
    integer :: i, j, k
    real(dp) :: acc, y, z

    acc = 0.0_dp
    do k = 1, sim%nz
      z = real(k - 1, dp) + 0.5_dp
      do j = 1, sim%ny
        y = real(j - 1, dp) + 0.5_dp
        do i = 1, sim%nx
          acc = acc + sim%ux(i, j, k) * cos(ky * y) * cos(kz * z)
        end do
      end do
    end do
    amp = 4.0_dp * acc / real(sim%nx * sim%ny * sim%nz, dp)
  end function shear_mode_amp

  subroutine test_3d_poiseuille_channel()
    type(fluid3d_sim_t) :: sim
    type(status_t) :: st
    integer, parameter :: NX = 8, NY = 16, NZ = 8
    real(dp) :: tau_v, nu_v, u_max, fx, y_h, u_ex, err2, ref2, rel_l2, span_xz
    integer :: s, j

    tau_v = 0.80_dp
    nu_v = (tau_v - 0.5_dp) / 3.0_dp
    u_max = 0.02_dp
    fx = 8.0_dp * nu_v * u_max / (real(NY, dp)**2)

    call fluid3d_init(sim, NX, NY, NZ, tau_v, FLUID3D_BC_CHANNEL_Y, st)
    call expect(status_is_ok(st), 'fluid3d_init 3D Poiseuille channel')
    call fluid3d_init_poiseuille(sim, fx)
    ! 1800 steps ~= 7.0 diffusive relaxation times H^2/(pi^2 * nu) for H=16, nu=0.10.
    do s = 1, 1800
      call fluid3d_step(sim)
    end do

    err2 = 0.0_dp; ref2 = 0.0_dp; span_xz = 0.0_dp
    do j = 1, NY
      y_h = (real(j, dp) - 0.5_dp) / real(NY, dp)
      u_ex = 4.0_dp * u_max * y_h * (1.0_dp - y_h)
      err2 = err2 + (sim%ux(4, j, 4) - u_ex)**2
      ref2 = ref2 + u_ex * u_ex
      span_xz = max(span_xz, maxval(sim%ux(:, j, :)) - minval(sim%ux(:, j, :)))
    end do
    rel_l2 = sqrt(err2 / max(1.0e-30_dp, ref2))
    write(output_unit, '(a,es10.3,a,f8.5,a,es9.2)') &
         '[3D Poiseuille 8x16x8] relL2=', rel_l2, ' u_mid=', sim%ux(4, NY / 2, 4), &
         ' xz_span=', span_xz
    call expect(rel_l2 < 1.0e-2_dp .and. span_xz < 1.0e-12_dp, &
         '3D plane-Poiseuille profile matches exact parabola and x/z symmetry')
    call fluid3d_destroy(sim)
  end subroutine test_3d_poiseuille_channel

  subroutine test_raymarch_plume_and_bench_parity()
    type(fluid3d_sim_t) :: sim
    type(palette_lut_t) :: lut
    type(status_t) :: st
    real(sp) :: t_near, t_far
    real(sp), allocatable :: sc(:, :), f32(:, :, :, :), fn32(:, :, :, :)
    integer, allocatable :: rgb(:, :, :)
    logical :: hit
    real(dp) :: rel_diff
    integer :: s

    ! 1. Kay-Kajiya ray-box oracle.
    call fluid3d_ray_box([0.0_sp, 0.0_sp, 3.0_sp], [0.0_sp, 0.0_sp, -1.0_sp], t_near, t_far, hit)
    call expect(hit .and. abs(t_near - 2.0_sp) < 1.0e-5_sp .and. abs(t_far - 4.0_sp) < 1.0e-5_sp, &
         'Kay-Kajiya ray-box hit distances exact (2.0..4.0)')
    call fluid3d_ray_box([2.0_sp, 0.0_sp, 3.0_sp], [0.0_sp, 0.0_sp, -1.0_sp], t_near, t_far, hit)
    call expect(.not. hit, 'Kay-Kajiya ray-box detects clean miss')

    ! 2. Scalar & RGB volumetric raymarching across all 4 display optics profiles.
    call fluid3d_init(sim, 20, 20, 20, 0.62_dp, FLUID3D_BC_PERIODIC, st)
    call fluid3d_init_vortex_rings(sim, 42_i64)
    call fluid3d_pulse(sim)
    call fluid3d_orbit(sim, 0.3_sp, 0.1_sp)
    do s = 1, 4
      call fluid3d_step(sim)
    end do

    allocate(sc(80, 48), rgb(3, 80, 48))
    call fluid3d_render_scalar(sim, sc, 80, 48)
    call expect(minval(sc) >= 0.0_sp .and. maxval(sc) <= 1.0_sp .and. &
                maxval(sc) > 0.35_sp .and. sc(1, 1) == 0.0_sp, &
         'volumetric scalar raymarch produces glowing 3D rings in dark OLED space')

    call palette_init(lut, THEME_ICE, st)
    call fluid3d_render_rgb(sim, lut, DISPLAY_OLED, rgb, 80, 48)
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255 .and. maxval(rgb) > 100 .and. &
                all(rgb(:, 1, 1) == 0), 'OLED 3D RGB raymarch preserves true [0,0,0] space')
    ! Dual-channel vortex rings produce both warm-amber (R > B) and cool-cyan (B > R) regions.
    call expect(any(rgb(1, :, :) > rgb(3, :, :) + 25) .and. any(rgb(3, :, :) > rgb(1, :, :) + 25), &
         'dual-channel 3D RGB raymarch separates warm amber and electric cyan vortex rings')
    call fluid3d_render_rgb(sim, lut, DISPLAY_CRT, rgb, 80, 48)
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255, 'CRT 3D RGB raymarch bounded')
    call fluid3d_render_rgb(sim, lut, DISPLAY_VECTOR, rgb, 80, 48)
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255, 'Vector 3D RGB raymarch bounded')
    call fluid3d_render_rgb(sim, lut, DISPLAY_LCD, rgb, 80, 48)
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255 .and. rgb(3, 1, 1) > 0, &
         'LCD 3D RGB raymarch applies backlight toe cleanly')
    deallocate(sc, rgb)

    ! 3. 3D buoyant plume preset stays finite, active, renders RGB, and conserves vertical momentum.
    block
      real(dp) :: pz0, pz1
      integer :: prgb(3, 40, 24)
      call fluid3d_init_plume(sim, 7_i64)
      pz0 = sum(sim%rho * sim%uz)
      do s = 1, 40
        call fluid3d_step(sim)
      end do
      pz1 = sum(sim%rho * sim%uz)
      call expect(all(ieee_is_finite(sim%vis)) .and. maxval(sim%vis) > 0.4_sp .and. &
                  abs(pz1 - pz0) < 1.0e-9_dp, &
           '3D buoyant thermal plume evolves cleanly with zero net vertical momentum drift')
      call fluid3d_render_rgb(sim, lut, DISPLAY_OLED, prgb, 40, 24)
      call expect(minval(prgb) >= 0 .and. maxval(prgb) <= 255 .and. maxval(prgb) > 80, &
           '3D buoyant plume RGB raymarch renders glowing thermal column')
    end block

    ! 4. Peeled real32 benchmark kernel parity against reference real64 fluid3d_step.
    call fluid3d_init_shear_wave(sim, 0.02_dp)
    allocate(f32(20, 20, 20, 0:18), fn32(20, 20, 20, 0:18))
    f32 = real(sim%f, sp)
    call lbm3d_bench_step_sp(f32, fn32, 20, 20, 20, real(1.0_dp / sim%tau, sp))
    call fluid3d_step(sim)
    rel_diff = sqrt(sum((real(fn32, dp) - sim%f)**2) / max(1.0e-30_dp, sum(sim%f**2)))
    call expect(rel_diff < 1.0e-5_dp, 'peeled lbm3d_bench_step_sp matches reference fluid3d_step (<1e-5)')

    ! 5. Wave 39 Row-Bundled Doubly-Padded SoA 3D kernel parity (both CPU and GPU paths).
    block
      integer :: ldx3, ldy3, qi, ji, ki
      real(sp), allocatable :: fo(:, :, :, :), fn_cpu(:, :, :, :), fn_gpu(:, :, :, :)
      real(dp) :: err_cpu, err_gpu, diff_cg
      ldx3 = lbm3d_opt_ldx(20); ldy3 = lbm3d_opt_ldy(20)
      call expect(ldx3 == 32 .and. ldy3 == 21, 'lbm3d_opt_ldx/ldy produces odd-cacheline strides')
      allocate(fo(ldx3, 0:18, ldy3, 20), fn_cpu(ldx3, 0:18, ldy3, 20), fn_gpu(ldx3, 0:18, ldy3, 20))
      fo = 0.0_sp; fn_cpu = 0.0_sp; fn_gpu = 0.0_sp
      do ki = 1, 20; do ji = 1, 20; do qi = 0, 18
        fo(1:20, qi, ji, ki) = f32(1:20, ji, ki, qi)
      end do; end do; end do
      call lbm3d_bench_step_opt_sp(fo, fn_cpu, 20, 20, 20, ldx3, ldy3, real(1.0_dp / sim%tau, sp), .false.)
      call lbm3d_bench_step_opt_sp(fo, fn_gpu, 20, 20, 20, ldx3, ldy3, real(1.0_dp / sim%tau, sp), .true.)
      err_cpu = 0.0_dp; err_gpu = 0.0_dp; diff_cg = 0.0_dp
      do ki = 1, 20; do ji = 1, 20; do qi = 0, 18
        err_cpu = err_cpu + sum((real(fn_cpu(1:20, qi, ji, ki), dp) - sim%f(1:20, ji, ki, qi))**2)
        err_gpu = err_gpu + sum((real(fn_gpu(1:20, qi, ji, ki), dp) - sim%f(1:20, ji, ki, qi))**2)
        diff_cg = max(diff_cg, real(maxval(abs(fn_cpu(1:20, qi, ji, ki) - fn_gpu(1:20, qi, ji, ki))), dp))
      end do; end do; end do
      err_cpu = sqrt(err_cpu / max(1.0e-30_dp, sum(sim%f**2)))
      err_gpu = sqrt(err_gpu / max(1.0e-30_dp, sum(sim%f**2)))
      call expect(err_cpu < 1.0e-5_dp .and. err_gpu < 1.0e-5_dp .and. diff_cg < 1.0e-6_dp, &
           'Row-Bundled Doubly-Padded 3D LBM CPU & GPU paths match reference fluid3d_step')

      ! 6. Wave 44 1-Array AA-Pattern 3D D3Q19 bit-exact (0.00E+00) parity vs 2-array opt kernel.
      block
        real(sp), allocatable :: fa_c(:, :, :, :), fa_g(:, :, :, :), fr1(:, :, :, :), fr2(:, :, :, :)
        real(sp) :: d_aa_c, d_aa_g
        integer :: s_aa
        allocate(fa_c(ldx3, 0:18, ldy3, 20), fa_g(ldx3, 0:18, ldy3, 20))
        allocate(fr1(ldx3, 0:18, ldy3, 20), fr2(ldx3, 0:18, ldy3, 20))
        fa_c = fo; fa_g = fo; fr1 = fo; fr2 = 0.0_sp
        do s_aa = 1, 6
          if (mod(s_aa, 2) == 1) then
            call lbm3d_bench_step_opt_sp(fr1, fr2, 20, 20, 20, ldx3, ldy3, real(1.0_dp / sim%tau, sp), .false.)
          else
            call lbm3d_bench_step_opt_sp(fr2, fr1, 20, 20, 20, ldx3, ldy3, real(1.0_dp / sim%tau, sp), .false.)
          end if
          call lbm3d_bench_step_aa_sp(fa_c, 20, 20, 20, ldx3, ldy3, real(1.0_dp / sim%tau, sp), mod(s_aa, 2) == 1, .false.)
          call lbm3d_bench_step_aa_sp(fa_g, 20, 20, 20, ldx3, ldy3, real(1.0_dp / sim%tau, sp), mod(s_aa, 2) == 1, .true.)
        end do
        d_aa_c = maxval(abs(fa_c(1:20, 0:18, 1:20, 1:20) - fr1(1:20, 0:18, 1:20, 1:20)))
        d_aa_g = maxval(abs(fa_g(1:20, 0:18, 1:20, 1:20) - fr1(1:20, 0:18, 1:20, 1:20)))
        call expect(d_aa_c == 0.0_sp .and. d_aa_g == 0.0_sp, &
             'Wave 44 1-array AA-pattern 3D D3Q19 matches 2-array opt bit-for-bit (0.00E+00)')
        deallocate(fa_c, fa_g, fr1, fr2)
      end block
      deallocate(fo, fn_cpu, fn_gpu)
    end block

    deallocate(f32, fn32)
    call fluid3d_destroy(sim)

    ! 7. Wave 45: 3D Taylor-Green Vortex Breakdown (3D vortex-stretching enstrophy growth) + cutaway + zoom.
    block
      type(fluid3d_diag_t) :: dg0, dg1
      integer :: rgb_full(3, 64, 40), rgb_cut(3, 64, 40)
      real(sp) :: sc_cut(64, 40)
      real(dp) :: peak_ens

      call fluid3d_init(sim, 28, 28, 28, 0.507_dp, FLUID3D_BC_PERIODIC, st)
      call expect(status_is_ok(st), '3D Taylor-Green init succeeds')
      call fluid3d_init_taylor_green(sim, 0.095_dp)
      call expect(sim%preset_kind == FLUID3D_PRESET_TAYLOR_GREEN, 'Taylor-Green preset kind set')
      call fluid3d_diagnostics(sim, dg0)
      peak_ens = dg0%enstrophy
      do s = 1, 240
        call fluid3d_step(sim)
        if (mod(s, 30) == 0) then
          call fluid3d_diagnostics(sim, dg1)
          peak_ens = max(peak_ens, dg1%enstrophy)
        end if
      end do
      call fluid3d_diagnostics(sim, dg1)
      write(output_unit, '(a,es10.3,a,es10.3,a,f6.2,a)') &
           '[3D Taylor-Green 28^3] enstrophy=', dg0%enstrophy, ' -> peak=', peak_ens, &
           ' (', peak_ens / max(1.0e-30_dp, dg0%enstrophy), 'x)'
      call expect(peak_ens > 1.15_dp * dg0%enstrophy .and. abs(dg1%mass - dg0%mass) / dg0%mass < 1.0e-12_dp, &
           '3D Taylor-Green exhibits genuine 3D vortex-stretching enstrophy growth & mass conservation')

      call fluid3d_zoom(sim, 0.1_sp)
      call expect(abs(sim%cam_dist - 1.95_sp) < 1.0e-5_sp, 'fluid3d_zoom clamps near distance cleanly')
      call fluid3d_zoom(sim, 10.0_sp)
      call expect(abs(sim%cam_dist - 5.50_sp) < 1.0e-5_sp, 'fluid3d_zoom clamps far distance cleanly')
      sim%cam_dist = 3.25_sp

      call fluid3d_render_rgb(sim, lut, DISPLAY_OLED, rgb_full, 64, 40)
      call fluid3d_set_cutaway(sim, 3, 0.0_sp)
      call fluid3d_render_rgb(sim, lut, DISPLAY_OLED, rgb_cut, 64, 40)
      call fluid3d_render_scalar(sim, sc_cut, 64, 40)
      call expect(any(rgb_cut /= rgb_full) .and. minval(rgb_cut) >= 0 .and. maxval(rgb_cut) <= 255 .and. &
                  maxval(rgb_cut) > 60 .and. minval(sc_cut) >= 0.0_sp .and. maxval(sc_cut) <= 1.0_sp, &
           '3D cutaway slice plane renders distinct, bounded RGB and scalar cross-section')

      ! 8. Wave 47: positive Q volume + 3D VTK volume export.
      block
        integer :: rgb_q(3, 64, 40), u_vtk, ios_v
        character(len=*), parameter :: VTK3_PATH = 'build_test_vol3d.vtk'
        character(len=128) :: vln
        logical :: has_dim, has_vec
        call fluid3d_set_cutaway(sim, 0, 0.0_sp)
        call fluid3d_set_view(sim, FLUID3D_VIEW_QCRIT)
        call fluid3d_render_rgb(sim, lut, DISPLAY_OLED, rgb_q, 64, 40)
        call expect(any(rgb_q /= rgb_full) .and. maxval(rgb_q) > 40 .and. minval(rgb_q) >= 0, &
             'Wave 47 positive Q volume renders distinct bounded 3D vortex cores')
        call fluid3d_set_view(sim, FLUID3D_VIEW_EMISSION)

        call vtk_write_volume_3d(VTK3_PATH, sim%vis, sim%ux, sim%uy, sim%uz, 28, 28, 28, st)
        call expect(status_is_ok(st), 'vtk_write_volume_3d exports 3D VTK volume ok')
        has_dim = .false.; has_vec = .false.
        open(newunit=u_vtk, file=VTK3_PATH, status='old', action='read', iostat=ios_v)
        if (ios_v == 0) then
          do
            read(u_vtk, '(a)', iostat=ios_v) vln
            if (ios_v /= 0) exit
            if (index(vln, 'DIMENSIONS 28 28 28') > 0) has_dim = .true.
            if (index(vln, 'VECTORS velocity float') > 0) has_vec = .true.
          end do
          close(u_vtk, status='delete')
        end if
        call expect(has_dim .and. has_vec, '3D VTK file contains DIMENSIONS and VECTORS velocity')
      end block
      call fluid3d_destroy(sim)

      ! 9. Wave 47: High-Re Smagorinsky LES (tau0 = 0.501, Re > 1000) stays stable & stretches vorticity.
      call fluid3d_init(sim, 28, 28, 28, 0.501_dp, FLUID3D_BC_PERIODIC, st)
      call expect(status_is_ok(st), '3D high-Re LES init succeeds')
      call fluid3d_set_les(sim, .true., 0.14_dp)
      call fluid3d_init_taylor_green(sim, 0.105_dp)
      call fluid3d_diagnostics(sim, dg0)
      peak_ens = dg0%enstrophy
      do s = 1, 240
        call fluid3d_step(sim)
        if (mod(s, 30) == 0) then
          call fluid3d_diagnostics(sim, dg1)
          peak_ens = max(peak_ens, dg1%enstrophy)
        end if
      end do
      call fluid3d_diagnostics(sim, dg1)
      write(output_unit, '(a,es10.3,a,es10.3,a,f6.2,a,es9.2)') &
           '[3D Smagorinsky LES tau=0.501] enstrophy=', dg0%enstrophy, ' -> peak=', peak_ens, &
           ' (', peak_ens / max(1.0e-30_dp, dg0%enstrophy), 'x) dM/M=', &
           abs(dg1%mass - dg0%mass) / max(1.0e-30_dp, dg0%mass)
      call expect(ieee_is_finite(dg1%ke) .and. dg1%max_u < 0.30_dp .and. &
                  peak_ens > 1.35_dp * dg0%enstrophy .and. &
                  abs(dg1%mass - dg0%mass) / dg0%mass < 1.0e-12_dp, &
           'Wave 47 Smagorinsky LES stays finite, mass-conserving, and amplifies 3D enstrophy at tau=0.501')
      call fluid3d_destroy(sim)
    end block
  end subroutine test_raymarch_plume_and_bench_parity

  ! Centered differences are exact on these linear fields. Ignore the seam
  ! where periodic wrapping joins opposite edges of a nonperiodic field.
  subroutine test_rotation_excess()
    type(fluid3d_sim_t) :: sim
    type(status_t) :: st
    integer, parameter :: n = 8
    real(dp), parameter :: a = 1.0_dp / 64, b = a / 2
    integer :: i

    call fluid3d_init(sim, n, n, n, 0.62_dp, FLUID3D_BC_PERIODIC, st)
    call expect(status_is_ok(st), 'linear velocity field initialized')
    if (.not. status_is_ok(st)) return
    sim%uz = 0.0_dp
    do i = 1, n
      sim%ux(:,i,:) = -a * (i-4)
      sim%uy(i,:,:) =  a * (i-4)
    end do
    call fluid3d_set_view(sim, FLUID3D_VIEW_QCRIT)
    call expect(all(sim%vis(2:n-1,2:n-1,2:n-1) == real(38*a,sp)), 'solid rotation has Q = a squared')
    do i = 1, n
      sim%ux(i,:,:) = sim%ux(i,:,:) + b * (i-4)
      sim%uy(:,i,:) = sim%uy(:,i,:) + b * (i-4)
      sim%uz(:,:,i) = b * (i-4)
    end do
    call fluid3d_set_view(sim, FLUID3D_VIEW_QCRIT)
    call expect(maxval(abs(sim%vis(2:n-1,2:n-1,2:n-1) - real(38*sqrt(a*a-1.5_dp*b*b),sp))) < 1.e-6_sp, &
         'uniform dilation reduces rotation excess despite unchanged curl')
    sim%uy = 0.0_dp
    sim%uz = 0.0_dp
    do i = 1, n
      sim%ux(:,i,:) = -2*a * (i-4)
    end do
    call fluid3d_set_view(sim, FLUID3D_VIEW_QCRIT)
    call expect(all(sim%vis(2:n-1,2:n-1,2:n-1) == 0.0_sp), 'simple shear has the same curl but Q = 0')
    call fluid3d_destroy(sim)
  end subroutine test_rotation_excess

  subroutine test_eye_lift()
    type(fluid3d_sim_t) :: sim, control
    type(palette_lut_t) :: lut
    type(status_t) :: st
    integer, parameter :: w = 80, h = 64, n = 33
    integer, allocatable :: rgb(:,:,:), ref(:,:,:)
    real(sp) :: sc(w,h), center(w,h), lift
    real(dp) :: rows(h), mass(h), centroid(2), expected, depth, travel(3)
    integer :: side, mark, ix, iz, j
    integer(i64) :: digest

    allocate(rgb(3,w,h), ref(3,w,h))
    call palette_init(lut, THEME_ICE, st)
    call fluid3d_init(sim, 24, 24, 24, 0.62_dp, FLUID3D_BC_PERIODIC, st)
    call fluid3d_init_vortex_rings(sim, 280_i64)
    do j = 1, 14
      call fluid3d_step(sim)
    end do
    control = sim
    digest = fluid3d_checksum(sim)
    call fluid3d_render_rgb(sim, lut, DISPLAY_OLED, ref, w, h)
    call fluid3d_render_scalar(sim, center, w, h)
    call fluid3d_render_rgb(sim, lut, DISPLAY_OLED, rgb, w, h, FLUID3D_MAX_LIFT)
    call fluid3d_render_scalar(sim, sc, w, h, FLUID3D_MAX_LIFT)
    call expect(any(rgb /= ref) .and. maxval(abs(sc-center)) > 0.1_sp, 'lift changes both ring views')
    call expect(all(ieee_is_finite(sc)) .and. minval(rgb)>=0 .and. maxval(rgb)<=255, 'finite lifted frame')
    call fluid3d_render_scalar(sim, center, w, h, huge(1.0_sp))
    call expect(all(sc == center), 'oversized lift clamps to the upper bound')
    call fluid3d_render_scalar(sim, center, w, h)
    call fluid3d_render_scalar(sim, sc, w, h, 0.0_sp)
    call fluid3d_render_rgb(sim, lut, DISPLAY_OLED, rgb, w, h, 0.0_sp)
    call expect(all(rgb == ref) .and. all(sc == center), 'zero lift exactly restores scalar and RGB')
    call fluid3d_render_rgb(sim, lut, DISPLAY_OLED, rgb, w, h, ieee_value(0.0_sp, ieee_quiet_nan))
    call expect(all(rgb == ref), 'nonfinite lift ignored')
    call expect(fluid3d_checksum(sim) == digest .and. sim%step_count == 14, 'view preserves frozen grid')
    call fluid3d_step(sim)
    call fluid3d_step(control)
    call expect(all(sim%f == control%f) .and. all(sim%dye == control%dye) .and. &
         all(sim%dye2 == control%dye2), 'view preserves next populations and dyes')
    call fluid3d_destroy(sim)
    call fluid3d_destroy(control)

    ! Independent pinhole oracle. Camera looks down -X with Z up. Render
    ! identical markers separately at x=-0.75, 0, +0.75 to avoid occlusion.
    ! Put the middle marker above the optical axis. A pitch orbit would
    ! leave the origin fixed too, but would move this reference point.
    sim%nx=n; sim%ny=n; sim%nz=n
    sim%cam_yaw=0.0_sp; sim%cam_pitch=0.0_sp; sim%cam_dist=3.0_sp
    sim%show_box=.false.
    allocate(sim%vis(n,n,n),sim%dye(n,n,n),sim%dye2(n,n,n))
    sim%dye2=0.0_sp
    rows = [(real(j,dp),j=1,h)]
    do mark=1,3
      ix = 5 + 12*(mark-1)
      sim%vis=0.0_sp
      iz = merge(28, 17, mark == 2)
      sim%vis(ix-1:ix+1,15:19,iz-1:iz+1)=0.8_sp
      sim%dye=sim%vis
      do side=1,2
        lift=real(2*side-3,sp)*FLUID3D_MAX_LIFT
        call fluid3d_render_rgb(sim,lut,DISPLAY_OLED,rgb,w,h,lift)
        mass=sum(real(rgb(1,:,:),dp),dim=1)
        call expect(sum(mass)>0.0_dp, 'projected marker is visible')
        centroid(side)=dot_product(rows,mass)/max(1.0_dp,sum(mass))
      end do
      depth=3.0_dp-0.75_dp*real(mark-2,dp)
      expected=real(h,dp)*0.60_dp/0.62_dp*(1.0_dp/depth-1.0_dp/3.0_dp)
      travel(mark)=centroid(2)-centroid(1)
      call expect(abs(travel(mark)-expected)<0.55_dp, 'signed marker travel within 0.55 sample of pinhole projection')
    end do
    write(output_unit,'(a,3f8.3)') 'Eye lift RGB row shifts (far, center, near) ', travel
    call expect(travel(1)<0.0_dp .and. abs(travel(2))<0.25_dp .and. travel(3)>abs(travel(1)), &
         'opposite motion around a fixed plane with larger near displacement')
    call fluid3d_destroy(sim)
  end subroutine test_eye_lift

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(output_unit, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_3d
