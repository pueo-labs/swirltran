!> Unit and mathematical oracles for swirltran_palette (Kernel K2, issue #9).
!>
!> Verifies hand-written cbrt_dp, sRGB byte round-trip, OKLab round-trip in dp
!> and sp, gamut containment, monotone lightness, adjacent OKLab JND <= 0.02,
!> hue fidelity within 1 degree on single-hue themes, and corrected xterm 256
!> thresholds. See docs/math/display.md section 2.
program check_palette
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_rng, only: rng_t, rng_seed, rng_uniform64
  use swirltran_palette, only: NUM_THEMES, LUT_SIZE, THEME_AMBER, &
       palette_lut_t, palette_init, palette_theme_from_name, &
       cbrt_dp, srgb_to_linear, linear_to_srgb, linear_to_oklab, &
       oklab_to_linear, rgb_to_256_xterm, tonemap_optical, apply_persistence
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures, i, k, tid, parsed_id, distinct_256, b_back
  real(dp) :: x, err_dp, err_sp, c_in(3), lab(3), c_back(3), lab_prev(3)
  real(dp) :: dl, da, db, step_dist, chroma, hue_deg, dhue, max_jnd
  real(sp) :: c_sp(3), back_sp(3)
  type(rng_t) :: g
  type(palette_lut_t) :: lut
  type(status_t) :: st
  logical :: seen(0:255)
  real(dp) :: corners(3, 8)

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
        call expect(lab(1) > lab_prev(1), 'OKLab lightness strictly increasing')
        dl = lab(1) - lab_prev(1)
        da = lab(2) - lab_prev(2)
        db = lab(3) - lab_prev(3)
        step_dist = sqrt(dl * dl + da * da + db * db)
        if (step_dist > max_jnd) max_jnd = step_dist
        call expect(step_dist <= 0.02_dp, 'adjacent OKLab step <= 0.02 JND')
      end if

      if (.not. lut%is_diverging) then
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
    call expect(lut%idx256(0) /= lut%idx256(LUT_SIZE - 1), '256 endpoint contrast')
    call expect(distinct_256 >= 6, '256 fallback has >= 6 distinct levels')
  end do

  ! 5. Theme name parser and error handling.
  call palette_theme_from_name('AMBER', parsed_id, st)
  call expect(status_is_ok(st) .and. parsed_id == THEME_AMBER, 'parse AMBER')
  call palette_theme_from_name('nonexistent', parsed_id, st)
  call expect(.not. status_is_ok(st), 'reject invalid theme name')

  ! 6. Corrected xterm 256-color thresholds.
  call expect(rgb_to_256_xterm([0, 0, 0]) == 16, 'xterm [0,0,0] == 16')
  call expect(rgb_to_256_xterm([40, 40, 40]) == 16, 'xterm [40,40,40] == 16')
  call expect(rgb_to_256_xterm([47, 47, 47]) == 16, 'xterm [47,47,47] == 16')
  call expect(rgb_to_256_xterm([48, 48, 48]) == 59, 'xterm [48,48,48] == 59')
  call expect(rgb_to_256_xterm([255, 255, 255]) == 231, 'xterm [255,255,255] == 231')

  ! 7. Tone map and persistence.
  call expect(tonemap_optical(0.0_sp, 2.0_sp) == 0.0_sp, 'tonemap(0) == 0')
  call expect(tonemap_optical(0.5_sp, 2.0_sp) < tonemap_optical(1.0_sp, 2.0_sp), &
       'tonemap monotone')
  call expect(abs(apply_persistence(1.0_sp, 0.0_sp, 0.8_sp) - 0.8_sp) < 1.0e-6_sp, &
       'persistence decay')
  call expect(abs(apply_persistence(0.2_sp, 0.9_sp, 0.8_sp) - 0.9_sp) < 1.0e-6_sp, &
       'persistence max')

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
