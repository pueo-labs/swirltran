!> Unit and mathematical oracles for swirltran_palette (Kernel K2, issue #9).
!>
!> Verifies hand-written cbrt_dp, sRGB byte round-trip, OKLab round-trip in dp
!> and sp, gamut containment, monotone lightness, adjacent OKLab JND <= 0.02,
!> hue fidelity within 1 degree on single-hue themes, and corrected xterm 256
!> thresholds. See docs/math/display.md section 2.
program check_palette
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform64
  use swirltran_palette, only: NUM_THEMES, LUT_SIZE, THEME_AMBER, THEME_P31, &
       THEME_P39, THEME_THERMAL, THEME_ANOMALY, DISPLAY_OLED, DISPLAY_CRT, &
       DISPLAY_VECTOR, DISPLAY_LCD, palette_lut_t, palette_init, &
       palette_theme_from_name, palette_default_afterglow_ms, &
       display_profile_from_name, display_profile_name, display_apply_optics, &
       cbrt_dp, srgb_to_linear, linear_to_srgb, linear_to_oklab, oklab_to_linear, &
       rgb_to_256_xterm, xterm_256_rgb, tonemap_optical, apply_persistence, &
       apply_persistence_diverging, bayer4_dither, ign_dither, palette_sample_linear
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures, i, k, tid, parsed_id, distinct_256, b_back
  real(dp) :: x, err_dp, err_sp, c_in(3), lab(3), c_back(3), lab_prev(3)
  real(dp) :: dl, da, db, step_dist, chroma, hue_deg, dhue, max_jnd
  real(dp) :: l256, l256_prev
  integer :: xrgb(3)
  real(sp) :: c_sp(3), back_sp(3), lin_rgb_sp(3), bd, id_v
  type(rng_t) :: g
  type(palette_lut_t) :: lut
  type(status_t) :: st
  logical :: seen(0:255)
  real(dp) :: corners(3, 8)
  real(sp) :: opt_in(16, 16), opt_out(16, 16), opt_tmp(16, 16), opt_crt(16, 16)
  integer :: dprof

  failures = 0

  ! 1. Hand-written cbrt_dp accuracy and sign handling.
  err_dp = 0.0_dp
  do i = 1, 10000
    x = real(i, dp) * 1.0e-4_dp
    err_dp = max(err_dp, abs(cbrt_dp(x) - x**(1.0_dp / 3.0_dp)))
  end do
  call expect(err_dp < 1.0e-14_dp, 'cbrt_dp matches **(1/3) to 1e-14')
  call expect(abs(cbrt_dp(-8.0_dp) + 2.0_dp) < 1.0e-15_dp, 'cbrt_dp(-8) == -2')
  call expect(cbrt_dp(0.0_dp) == 0.0_dp, 'cbrt_dp(0) == 0')

  ! 2. sRGB byte round-trip for every byte 0..255.
  do i = 0, 255
    x = real(i, dp) / 255.0_dp
    b_back = nint(linear_to_srgb(srgb_to_linear(x)) * 255.0_dp)
    call expect(b_back == i, 'sRGB encode/decode byte round-trip')
  end do

  ! 3. OKLab round-trip on 8 cube corners + 10,000 random points.
  corners = reshape([ &
       0.0_dp, 0.0_dp, 0.0_dp,  1.0_dp, 0.0_dp, 0.0_dp, &
       0.0_dp, 1.0_dp, 0.0_dp,  0.0_dp, 0.0_dp, 1.0_dp, &
       1.0_dp, 1.0_dp, 0.0_dp,  1.0_dp, 0.0_dp, 1.0_dp, &
       0.0_dp, 1.0_dp, 1.0_dp,  1.0_dp, 1.0_dp, 1.0_dp], [3, 8])
  err_dp = 0.0_dp
  err_sp = 0.0_dp
  do i = 1, 8
    lab = linear_to_oklab(corners(:, i))
    c_back = oklab_to_linear(lab)
    err_dp = max(err_dp, maxval(abs(c_back - corners(:, i))))
  end do
  call rng_seed(g, 2026_i64)
  do i = 1, 10000
    call rng_uniform64(g, c_in(1))
    call rng_uniform64(g, c_in(2))
    call rng_uniform64(g, c_in(3))
    lab = linear_to_oklab(c_in)
    c_back = oklab_to_linear(lab)
    err_dp = max(err_dp, maxval(abs(c_back - c_in)))
    c_sp = real(c_in, sp)
    back_sp = real(oklab_to_linear(linear_to_oklab(real(c_sp, dp))), sp)
    err_sp = max(err_sp, real(maxval(abs(back_sp - c_sp)), dp))
  end do
  ! Ottosson's canonical 2021 matrices are published to 10 decimal digits,
  ! giving ~2.6e-7 round-trip error in both dp and sp (docs/math/display.md).
  call expect(err_dp <= 5.0e-7_dp, 'OKLab dp round-trip <= 5e-7')
  call expect(err_sp <= 5.0e-7_dp, 'OKLab sp round-trip <= 5e-7')

  ! 4. Every theme satisfies gamut, monotone L, JND <= 0.02, hue fidelity, 256 fallback.
  max_jnd = 0.0_dp
  do tid = 1, NUM_THEMES
    call palette_init(lut, tid, st)
    call expect(status_is_ok(st), 'palette_init ok')

    seen = .false.
    do k = 0, LUT_SIZE - 1
      call expect(all(lut%lin_rgb(:, k) >= 0.0_dp) .and. &
                  all(lut%lin_rgb(:, k) <= 1.0_dp), 'LUT entry in linear gamut')
      seen(lut%idx256(k)) = .true.

      if (k > 0) then
        lab_prev = lut%oklab(:, k - 1)
        lab = lut%oklab(:, k)
        if (.not. lut%is_diverging) then
          call expect(lab(1) > lab_prev(1), 'OKLab lightness strictly increasing')
        end if
        dl = lab(1) - lab_prev(1)
        da = lab(2) - lab_prev(2)
        db = lab(3) - lab_prev(3)
        step_dist = sqrt(dl * dl + da * da + db * db)
        if (step_dist > max_jnd) max_jnd = step_dist
        call expect(step_dist <= 0.02_dp, 'adjacent OKLab step <= 0.02 JND')
      end if

      if (lut%is_single_hue) then
        chroma = hypot(lut%oklab(2, k), lut%oklab(3, k))
        if (chroma > 0.02_dp) then
          hue_deg = atan2(lut%oklab(3, k), lut%oklab(2, k)) * 180.0_dp / PI_DP
          if (hue_deg < 0.0_dp) hue_deg = hue_deg + 360.0_dp
          dhue = abs(hue_deg - lut%design_hue_deg)
          if (dhue > 180.0_dp) dhue = 360.0_dp - dhue
          call expect(dhue <= 1.0_dp, 'single-hue theme within 1 deg')
        end if
      end if
    end do

    distinct_256 = count(seen)
    if (.not. lut%is_diverging) then
      call expect(all(lut%rgb(:, 0) == 0) .and. lut%idx256(0) == 16, &
           'sequential theme k=0 is true OLED pixel-off black [0,0,0]')
      call expect(lut%idx256(0) /= lut%idx256(LUT_SIZE - 1), '256 endpoint contrast')
      ! Check mapped 256-color OKLab lightness is non-decreasing (within small rounding slack).
      l256_prev = -1.0_dp
      do k = 0, LUT_SIZE - 1
        xrgb = xterm_256_rgb(lut%idx256(k))
        c_in = [srgb_to_linear(real(xrgb(1), dp) / 255.0_dp), &
                srgb_to_linear(real(xrgb(2), dp) / 255.0_dp), &
                srgb_to_linear(real(xrgb(3), dp) / 255.0_dp)]
        lab = linear_to_oklab(c_in)
        l256 = lab(1)
        if (k > 0) call expect(l256 >= l256_prev - 0.03_dp, '256 fallback lightness monotone')
        l256_prev = l256
      end do
    else
      ! Diverging anomaly theme: neutral midpoint near t=0.5 and symmetric L wings (#23).
      call expect(hypot(lut%oklab(2, 127), lut%oklab(3, 127)) < 0.01_dp, &
           'diverging anomaly midpoint neutral chroma')
      call expect(abs(lut%oklab(1, 0) - lut%oklab(1, 255)) < 1.0e-6_dp, &
           'diverging anomaly endpoints have symmetric lightness')
      call expect(lut%idx256(0) /= lut%idx256(127) .and. lut%idx256(255) /= lut%idx256(127), &
           'diverging anomaly 256 midpoint contrasts both wings')
    end if
    call expect(distinct_256 >= 16, '256 fallback has >= 16 distinct levels (cube + grey ramp)')
  end do

  ! 5. Theme name parser and error handling.
  call palette_theme_from_name('AMBER', parsed_id, st)
  call expect(status_is_ok(st) .and. parsed_id == THEME_AMBER, 'parse AMBER')
  call palette_theme_from_name('thermal', parsed_id, st)
  call expect(status_is_ok(st) .and. parsed_id == THEME_THERMAL, 'parse thermal')
  call palette_theme_from_name('anomaly', parsed_id, st)
  call expect(status_is_ok(st) .and. parsed_id == THEME_ANOMALY, 'parse anomaly')
  call palette_theme_from_name('nonexistent', parsed_id, st)
  call expect(.not. status_is_ok(st), 'reject invalid theme name')

  ! 6. Corrected xterm 256-color mapping including grey ramp 232..255 (#23).
  call expect(rgb_to_256_xterm([0, 0, 0]) == 16, 'xterm [0,0,0] == 16')
  call expect(rgb_to_256_xterm([38, 38, 38]) == 235, 'xterm [38,38,38] uses grey ramp 235')
  call expect(rgb_to_256_xterm([128, 128, 128]) == 244, 'xterm [128,128,128] uses grey ramp 244')
  call expect(rgb_to_256_xterm([255, 255, 255]) == 231, 'xterm [255,255,255] == 231')
  block
    integer :: ir, ig, ib, cand, best_ref, fast_idx, qrgb(3)
    real(dp) :: qlab(3), clab(3), best_d, d2
    integer, parameter :: SAMPLE_V(4) = [0, 85, 170, 255]
    logical :: all_exact
    all_exact = .true.
    do ir = 1, 4
      do ig = 1, 4
        do ib = 1, 4
          qrgb = [SAMPLE_V(ir), SAMPLE_V(ig), SAMPLE_V(ib)]
          qlab = linear_to_oklab([srgb_to_linear(real(qrgb(1), dp) / 255.0_dp), &
                                  srgb_to_linear(real(qrgb(2), dp) / 255.0_dp), &
                                  srgb_to_linear(real(qrgb(3), dp) / 255.0_dp)])
          best_d = huge(1.0_dp)
          best_ref = 16
          do cand = 16, 255
            xrgb = xterm_256_rgb(cand)
            clab = linear_to_oklab([srgb_to_linear(real(xrgb(1), dp) / 255.0_dp), &
                                    srgb_to_linear(real(xrgb(2), dp) / 255.0_dp), &
                                    srgb_to_linear(real(xrgb(3), dp) / 255.0_dp)])
            d2 = (qlab(1) - clab(1))**2 + (qlab(2) - clab(2))**2 + (qlab(3) - clab(3))**2
            if (d2 < best_d) then
              best_d = d2
              best_ref = cand
            end if
          end do
          fast_idx = rgb_to_256_xterm(qrgb)
          if (fast_idx /= best_ref) all_exact = .false.
        end do
      end do
    end do
    call expect(all_exact, 'table-driven rgb_to_256_xterm matches brute-force OKLab oracle across 4x4x4 cube')
  end block

  ! 7. Tone map and persistence.
  call expect(tonemap_optical(0.0_sp, 2.0_sp) == 0.0_sp, 'tonemap(0) == 0')
  call expect(tonemap_optical(0.5_sp, 2.0_sp) < tonemap_optical(1.0_sp, 2.0_sp), &
       'tonemap monotone')
  call expect(abs(apply_persistence(1.0_sp, 0.0_sp, 0.8_sp) - 0.8_sp) < 1.0e-6_sp, &
       'persistence decay')
  call expect(abs(apply_persistence(0.2_sp, 0.9_sp, 0.8_sp) - 0.9_sp) < 1.0e-6_sp, &
       'persistence max')
  call expect(abs(apply_persistence_diverging(0.9_sp, 0.5_sp, 0.8_sp) - 0.82_sp) < 1.0e-6_sp .and. &
       abs(apply_persistence_diverging(0.1_sp, 0.5_sp, 0.8_sp) - 0.18_sp) < 1.0e-6_sp, &
       'diverging persistence preserves symmetric amber & cyan trails')
  call expect(palette_default_afterglow_ms(THEME_P39) > palette_default_afterglow_ms(THEME_P31), &
       'P39 radar phosphor has longer physical afterglow than fast P31 oscilloscope')

  ! 8. Display optics profiles (OLED, CRT halation/scanlines, Vector scope, LCD BT.1886).
  call display_profile_from_name('CRT', dprof, st)
  call expect(status_is_ok(st) .and. dprof == DISPLAY_CRT .and. &
       trim(display_profile_name(dprof)) == 'crt', 'parse CRT display profile')
  call display_profile_from_name('scope', dprof, st)
  call expect(status_is_ok(st) .and. dprof == DISPLAY_VECTOR, 'parse vector/scope display profile')
  call display_profile_from_name('ips', dprof, st)
  call expect(status_is_ok(st) .and. dprof == DISPLAY_LCD, 'parse LCD/IPS display profile')
  call display_profile_from_name('bogus', dprof, st)
  call expect(.not. status_is_ok(st), 'reject invalid display profile')

  opt_in = 0.0_sp
  opt_in(8, 8) = 1.0_sp
  call display_apply_optics(DISPLAY_OLED, .false., 16, 16, opt_in, opt_out, opt_tmp)
  call expect(maxval(abs(opt_out - opt_in)) == 0.0_sp, 'OLED optics is exact identity pass-through')

  call display_apply_optics(DISPLAY_CRT, .false., 16, 16, opt_in, opt_crt, opt_tmp)
  call expect(opt_crt(9, 8) > opt_crt(1, 8), &
       'CRT halation creates luminous halo around bright impulse')
  call expect(opt_crt(4, 7) > opt_crt(4, 8), &
       'CRT scanlines modulate dark even rows while keeping odd rows brighter')
  call expect(all(ieee_is_finite(opt_crt)) .and. minval(opt_crt) >= 0.0_sp .and. &
       maxval(opt_crt) <= 1.0_sp, 'CRT optics output bounded and finite')

  opt_in = 0.10_sp
  opt_in(8:16, :) = 0.70_sp
  call display_apply_optics(DISPLAY_VECTOR, .false., 16, 16, opt_in, opt_out, opt_tmp)
  call expect(opt_out(8, 8) > opt_out(12, 8), &
       'Vector storage-tube optics highlights sharp filament edge over uniform interior')

  opt_in = 0.12_sp
  opt_in(1, 1) = 0.0_sp
  opt_in(16, 16) = 1.0_sp
  call display_apply_optics(DISPLAY_LCD, .false., 16, 16, opt_in, opt_out, opt_tmp)
  call expect(opt_out(8, 8) > 0.12_sp .and. opt_out(1, 1) == 0.0_sp .and. &
       abs(opt_out(16, 16) - 1.0_sp) < 1.0e-5_sp, &
       'LCD BT.1886 optics lifts near-black shadow toe while preserving [0, 1] endpoints')

  ! Diverging optics: cyan peak (0.0) casts cyan halo (<0.5) on neutral (0.5) neighbors, never amber.
  opt_in = 0.5_sp
  opt_in(8, 8) = 0.0_sp
  call display_apply_optics(DISPLAY_CRT, .true., 16, 16, opt_in, opt_crt, opt_tmp)
  call expect(opt_crt(9, 8) < 0.49_sp, &
       'diverging CRT cyan peak casts negative cyan halo onto neutral neighbor')
  call display_apply_optics(DISPLAY_VECTOR, .true., 16, 16, opt_in, opt_out, opt_tmp)
  call expect(opt_out(9, 8) < 0.49_sp, &
       'diverging Vector cyan peak preserves cyan filament polarity on neutral neighbor')

  ! 9. Wave 29: continuous thermal chroma, dual-radius CRT halo, dithering & linear LUT sampling.
  call palette_init(lut, THEME_THERMAL, st)
  call expect(hypot(lut%oklab(2, 107), lut%oklab(3, 107)) > 0.05_dp, &
       'continuous OKLab thermal ramp has no neutral-grey chroma pinch near t=0.42')
  opt_in = 0.0_sp; opt_in(8, 8) = 1.0_sp
  call display_apply_optics(DISPLAY_CRT, .false., 16, 16, opt_in, opt_crt, opt_tmp)
  call expect(opt_crt(11, 8) > opt_crt(1, 8), &
       'dual-radius CRT TIR halation extends subtle wide glow beyond tight core')
  bd = bayer4_dither(3, 2); id_v = ign_dither(3, 2)
  call expect(bd >= -0.5_sp .and. bd <= 0.5_sp .and. id_v >= -0.5_sp .and. id_v <= 0.5_sp, &
       'bayer4_dither and ign_dither lie strictly within [-0.5, 0.5]')
  call palette_sample_linear(lut, 0.5_sp, lin_rgb_sp)
  call expect(all(lin_rgb_sp >= 0.0_sp) .and. all(lin_rgb_sp <= 255.0_sp) .and. &
       any(lin_rgb_sp > 20.0_sp), 'palette_sample_linear interpolates valid sRGB values')

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_palette: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a,es9.2,a,f6.4,a)') 'check_palette: all passed (rt_dp=', err_dp, &
       ', max_jnd=', max_jnd, ')'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_palette
