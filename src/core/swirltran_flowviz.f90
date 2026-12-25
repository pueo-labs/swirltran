!> Wave 30 layered scientific flow visualization engine in 100% pure Fortran 2018.
!>
!> Terminal-free src/core/ module providing:
!>   - Animated Line Integral Convolution (LIC) along arbitrary 2D velocity fields
!>     using stateless counter-based noise, RK2 streamline integration, and a
!>     phase-shifted periodic Hanning filter (do concurrent ready).
!>   - Anti-aliased gradient-normalized isocontour overlays (isobars, streamlines,
!>     bathymetry, dBZ levels).
!>   - 2.5D heightfield normal + Lambertian diffuse + Blinn-Phong specular shading
!>     for terrain DEMs, shallow-water wave crests, and sunlit cloud tops.
!>   - Continuous OKLab scalar-to-RGB rasterization with Interleaved Gradient Noise.
module swirltran_flowviz
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_rng, only: counter_noise_f32
  use swirltran_palette, only: palette_lut_t, LUT_SIZE, ign_dither, palette_sample_linear
  implicit none
  private

  public :: flowviz_scalar_to_rgb, flowviz_scalar_to_rgb_scaled, flowviz_upscale_rgb
  public :: flowviz_apply_bloom_aces, flowviz_apply_trail
  public :: flowviz_lic, flowviz_blend_lic_rgb
  public :: flowviz_overlay_contours
  public :: flowviz_shade_heightfield

  real(sp), parameter :: PI_SP = 3.14159265358979323846_sp
  real(sp), parameter :: TWO_PI_SP = 6.28318530717958647692_sp

contains

  !> Rasterize a normalized [0,1] scalar field into 24-bit RGB(3, nx, ny) using
  !> continuous linear-light OKLab LUT interpolation and optional IGN dithering.
  pure subroutine flowviz_scalar_to_rgb(field, nx, ny, lut, rgb, dither)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: field(nx, ny)
    type(palette_lut_t), intent(in) :: lut
    integer, intent(out) :: rgb(3, nx, ny)
    logical, intent(in), optional :: dither
    logical :: use_dither
    integer :: i, j, k
    real(sp) :: c_rgb(3), d

    use_dither = .true.
    if (present(dither)) use_dither = dither

    do concurrent (j = 1:ny, i = 1:nx) local(c_rgb, d, k)
      if (use_dither) then
        call palette_sample_linear(lut, field(i, j), c_rgb)
        d = ign_dither(i, j) * 0.85_sp
        rgb(1, i, j) = max(0, min(255, nint(c_rgb(1) + d)))
        rgb(2, i, j) = max(0, min(255, nint(c_rgb(2) + d)))
        rgb(3, i, j) = max(0, min(255, nint(c_rgb(3) + d)))
      else
        if (ieee_is_finite(field(i, j))) then
          k = max(0, min(LUT_SIZE - 1, nint(max(0.0_sp, min(1.0_sp, field(i, j))) * real(LUT_SIZE - 1, sp))))
        else
          k = 0
        end if
        rgb(1, i, j) = lut%rgb(1, k)
        rgb(2, i, j) = lut%rgb(2, k)
        rgb(3, i, j) = lut%rgb(3, k)
      end if
    end do
  end subroutine flowviz_scalar_to_rgb

  !> Bilinearly sample scalar field(nx, ny) at pixel centers into high-res RGB(3, px_w, px_h)
  !> through the continuous OKLab palette LUT (eliminates blocky grid cells on HD displays).
  pure subroutine flowviz_scalar_to_rgb_scaled(field, nx, ny, lut, rgb, px_w, px_h, dither)
    integer, intent(in) :: nx, ny, px_w, px_h
    real(sp), intent(in) :: field(nx, ny)
    type(palette_lut_t), intent(in) :: lut
    integer, intent(out) :: rgb(3, px_w, px_h)
    logical, intent(in), optional :: dither
    logical :: use_dither
    integer :: x, y, i0, i1, j0, j1, k
    real(sp) :: gx, gy, fx, fy, a, b, v, c_rgb(3), d

    if (nx < 1 .or. ny < 1 .or. px_w < 1 .or. px_h < 1) return
    use_dither = .false.
    if (present(dither)) use_dither = dither
    if (nx == px_w .and. ny == px_h) then
      call flowviz_scalar_to_rgb(field, nx, ny, lut, rgb, dither=use_dither)
      return
    end if

    do concurrent (y = 1:px_h, x = 1:px_w) local(gx, gy, i0, i1, j0, j1, fx, fy, a, b, v, c_rgb, d, k)
      gx = min(real(nx, sp), max(1.0_sp, (real(x, sp) - 0.5_sp) * real(nx, sp) / real(max(1, px_w), sp) + 0.5_sp))
      gy = min(real(ny, sp), max(1.0_sp, (real(y, sp) - 0.5_sp) * real(ny, sp) / real(max(1, px_h), sp) + 0.5_sp))
      i0 = max(1, min(nx - 1, int(gx)))
      j0 = max(1, min(ny - 1, int(gy)))
      i1 = min(nx, i0 + 1)
      j1 = min(ny, j0 + 1)
      fx = max(0.0_sp, min(1.0_sp, gx - real(i0, sp)))
      fy = max(0.0_sp, min(1.0_sp, gy - real(j0, sp)))
      a = (1.0_sp - fx) * field(i0, j0) + fx * field(i1, j0)
      b = (1.0_sp - fx) * field(i0, j1) + fx * field(i1, j1)
      v = (1.0_sp - fy) * a + fy * b
      if (use_dither) then
        call palette_sample_linear(lut, v, c_rgb)
        d = ign_dither(x, y) * 0.85_sp
        rgb(1, x, y) = max(0, min(255, nint(c_rgb(1) + d)))
        rgb(2, x, y) = max(0, min(255, nint(c_rgb(2) + d)))
        rgb(3, x, y) = max(0, min(255, nint(c_rgb(3) + d)))
      else
        if (ieee_is_finite(v)) then
          k = max(0, min(LUT_SIZE - 1, nint(max(0.0_sp, min(1.0_sp, v)) * real(LUT_SIZE - 1, sp))))
        else
          k = 0
        end if
        rgb(1, x, y) = lut%rgb(1, k)
        rgb(2, x, y) = lut%rgb(2, k)
        rgb(3, x, y) = lut%rgb(3, k)
      end if
    end do
  end subroutine flowviz_scalar_to_rgb_scaled

  !> Smooth bilinear RGB upscale from render buffer (sw, sh) to display pixel buffer (dw, dh).
  pure subroutine flowviz_upscale_rgb(src, sw, sh, dst, dw, dh)
    integer, intent(in) :: sw, sh, dw, dh
    integer, intent(in) :: src(3, sw, sh)
    integer, intent(out) :: dst(3, dw, dh)
    integer :: x, y, i0, i1, j0, j1, c
    real(sp) :: gx, gy, fx, fy, w00, w10, w01, w11

    if (sw < 1 .or. sh < 1 .or. dw < 1 .or. dh < 1) return
    if (sw == dw .and. sh == dh) then
      dst = src
      return
    end if

    do concurrent (y = 1:dh, x = 1:dw) local(gx, gy, i0, i1, j0, j1, fx, fy, w00, w10, w01, w11, c)
      gx = min(real(sw, sp), max(1.0_sp, (real(x, sp) - 0.5_sp) * real(sw, sp) / real(max(1, dw), sp) + 0.5_sp))
      gy = min(real(sh, sp), max(1.0_sp, (real(y, sp) - 0.5_sp) * real(sh, sp) / real(max(1, dh), sp) + 0.5_sp))
      i0 = max(1, min(sw - 1, int(gx)))
      j0 = max(1, min(sh - 1, int(gy)))
      i1 = min(sw, i0 + 1)
      j1 = min(sh, j0 + 1)
      fx = max(0.0_sp, min(1.0_sp, gx - real(i0, sp)))
      fy = max(0.0_sp, min(1.0_sp, gy - real(j0, sp)))
      w00 = (1.0_sp - fx) * (1.0_sp - fy)
      w10 = fx * (1.0_sp - fy)
      w01 = (1.0_sp - fx) * fy
      w11 = fx * fy
      do c = 1, 3
        dst(c, x, y) = max(0, min(255, nint( &
             w00 * real(src(c, i0, j0), sp) + w10 * real(src(c, i1, j0), sp) + &
             w01 * real(src(c, i0, j1), sp) + w11 * real(src(c, i1, j1), sp))))
      end do
    end do
  end subroutine flowviz_upscale_rgb

  !> Fast pure-Fortran HDR optical bloom (1/4-res 2-pass separable Gaussian glow)
  !> combined with Narkowicz (2015) ACES filmic tonemapping and subtle lens vignette.
  !> Makes bright highlights (VIIRS city lights, auroras, plasma shocks, photon rings)
  !> radiate soft cinema light without clipping saturated colors to flat white.
  pure subroutine flowviz_apply_bloom_aces(rgb, w, h, threshold, strength, vignette)
    integer, intent(in) :: w, h
    integer, intent(inout) :: rgb(3, w, h)
    real(sp), intent(in), optional :: threshold, strength, vignette
    real(sp), allocatable :: b0(:, :, :), b1(:, :, :)
    integer :: bw, bh, x, y, bx, by, x0, y0, x1, y1, pass, c
    integer :: xm2, xm1, xp1, xp2, ym2, ym1, yp1, yp2
    real(sp) :: thr, str, vig, r_f, g_f, b_f, lum, excess, inv_span
    real(sp) :: gx, gy, fx, fy, w00, w10, w01, w11, dx, dy, v_fac, val, mapped

    if (w < 16 .or. h < 16) return
    thr = 0.56_sp
    if (present(threshold)) then
      if (ieee_is_finite(threshold)) thr = max(0.05_sp, min(0.95_sp, threshold))
    end if
    str = 0.42_sp
    if (present(strength)) then
      if (ieee_is_finite(strength)) str = max(0.0_sp, min(1.5_sp, strength))
    end if
    vig = 0.14_sp
    if (present(vignette)) then
      if (ieee_is_finite(vignette)) vig = max(0.0_sp, min(0.5_sp, vignette))
    end if
    if (str < 1.0e-4_sp .and. vig < 1.0e-4_sp) return

    bw = max(8, w / 4)
    bh = max(8, h / 4)
    allocate(b0(3, bw, bh), b1(3, bw, bh))
    inv_span = 1.0_sp / max(0.05_sp, 1.0_sp - thr)

    ! 1. Box-downsample + soft-knee bright-pass extraction into 1/4-res HDR glow buffer.
    do concurrent (by = 1:bh, bx = 1:bw) local(x0, y0, x1, y1, r_f, g_f, b_f, lum, excess)
      x0 = max(1, min(w, int(int(bx - 1, i64) * int(w, i64) / int(bw, i64)) + 1))
      y0 = max(1, min(h, int(int(by - 1, i64) * int(h, i64) / int(bh, i64)) + 1))
      x1 = max(1, min(w, x0 + max(1, w / (2 * bw))))
      y1 = max(1, min(h, y0 + max(1, h / (2 * bh))))
      r_f = 0.25_sp * real(max(0, min(255, rgb(1, x0, y0))) + max(0, min(255, rgb(1, x1, y0))) + &
                           max(0, min(255, rgb(1, x0, y1))) + max(0, min(255, rgb(1, x1, y1))), sp) / 255.0_sp
      g_f = 0.25_sp * real(max(0, min(255, rgb(2, x0, y0))) + max(0, min(255, rgb(2, x1, y0))) + &
                           max(0, min(255, rgb(2, x0, y1))) + max(0, min(255, rgb(2, x1, y1))), sp) / 255.0_sp
      b_f = 0.25_sp * real(max(0, min(255, rgb(3, x0, y0))) + max(0, min(255, rgb(3, x1, y0))) + &
                           max(0, min(255, rgb(3, x0, y1))) + max(0, min(255, rgb(3, x1, y1))), sp) / 255.0_sp
      lum = max(0.2126_sp * r_f + 0.7152_sp * g_f + 0.0722_sp * b_f, max(r_f, max(g_f, b_f)) * 0.85_sp)
      if (lum > thr) then
        excess = (lum - thr) * inv_span
        excess = excess * excess / (0.35_sp + excess)
        b0(1, bx, by) = r_f * excess
        b0(2, bx, by) = g_f * excess
        b0(3, bx, by) = b_f * excess
      else
        b0(:, bx, by) = 0.0_sp
      end if
    end do

    ! 2. Two separable 5-tap Gaussian blur passes [1, 4, 6, 4, 1] / 16 (wide organic halo).
    do pass = 1, 2
      do concurrent (by = 1:bh, bx = 1:bw) local(xm2, xm1, xp1, xp2, c)
        xm2 = max(1, bx - 2); xm1 = max(1, bx - 1)
        xp1 = min(bw, bx + 1); xp2 = min(bw, bx + 2)
        do c = 1, 3
          b1(c, bx, by) = 0.0625_sp * (b0(c, xm2, by) + 4.0_sp * b0(c, xm1, by) + &
               6.0_sp * b0(c, bx, by) + 4.0_sp * b0(c, xp1, by) + b0(c, xp2, by))
        end do
      end do
      do concurrent (by = 1:bh, bx = 1:bw) local(ym2, ym1, yp1, yp2, c)
        ym2 = max(1, by - 2); ym1 = max(1, by - 1)
        yp1 = min(bh, by + 1); yp2 = min(bh, by + 2)
        do c = 1, 3
          b0(c, bx, by) = 0.0625_sp * (b1(c, bx, ym2) + 4.0_sp * b1(c, bx, ym1) + &
               6.0_sp * b1(c, bx, by) + 4.0_sp * b1(c, bx, yp1) + b1(c, bx, yp2))
        end do
      end do
    end do

    ! 3. Bilinearly composite HDR glow + subtle vignette + smooth ACES highlight roll-off.
    do concurrent (y = 1:h, x = 1:w) local(gx, gy, x0, x1, y0, y1, fx, fy, &
         w00, w10, w01, w11, dx, dy, v_fac, c, val, mapped)
      gx = min(real(bw, sp), max(1.0_sp, (real(x, sp) - 0.5_sp) * real(bw, sp) / real(w, sp) + 0.5_sp))
      gy = min(real(bh, sp), max(1.0_sp, (real(y, sp) - 0.5_sp) * real(bh, sp) / real(h, sp) + 0.5_sp))
      x0 = max(1, min(bw - 1, int(gx))); x1 = min(bw, x0 + 1)
      y0 = max(1, min(bh - 1, int(gy))); y1 = min(bh, y0 + 1)
      fx = max(0.0_sp, min(1.0_sp, gx - real(x0, sp)))
      fy = max(0.0_sp, min(1.0_sp, gy - real(y0, sp)))
      w00 = (1.0_sp - fx) * (1.0_sp - fy); w10 = fx * (1.0_sp - fy)
      w01 = (1.0_sp - fx) * fy;            w11 = fx * fy

      dx = 2.0_sp * (real(x, sp) - 0.5_sp) / real(w, sp) - 1.0_sp
      dy = 2.0_sp * (real(y, sp) - 0.5_sp) / real(h, sp) - 1.0_sp
      v_fac = max(0.55_sp, 1.0_sp - vig * 0.5_sp * (dx * dx + dy * dy))

      do c = 1, 3
        val = (real(max(0, min(255, rgb(c, x, y))), sp) / 255.0_sp + str * ( &
             w00 * b0(c, x0, y0) + w10 * b0(c, x1, y0) + &
             w01 * b0(c, x0, y1) + w11 * b0(c, x1, y1))) * v_fac
        if (val > 0.72_sp) then
          ! Filmic highlight roll-off (Narkowicz ACES normalized at shoulder) preserves hue saturation.
          mapped = (val * (2.51_sp * val + 0.03_sp)) / (val * (2.43_sp * val + 0.59_sp) + 0.14_sp)
          val = 0.35_sp * min(1.0_sp, val) + 0.65_sp * min(1.0_sp, mapped)
        end if
        rgb(c, x, y) = max(0, min(255, nint(val * 255.0_sp)))
      end do
    end do

    deallocate(b0, b1)
  end subroutine flowviz_apply_bloom_aces

  !> HD RGB phosphor persistence trail: retains decaying luminous ribbons without smearing dark pixels.
  pure subroutine flowviz_apply_trail(rgb, trail_rgb, w, h, decay)
    integer, intent(in) :: w, h
    integer, intent(inout) :: rgb(3, w, h), trail_rgb(3, w, h)
    real(sp), intent(in) :: decay
    integer :: x, y, c, dec_v
    real(sp) :: lam

    lam = 0.0_sp
    if (ieee_is_finite(decay)) lam = max(0.0_sp, min(0.95_sp, decay))
    if (lam < 1.0e-3_sp) then
      trail_rgb = rgb
      return
    end if

    do concurrent (y = 1:h, x = 1:w) local(c, dec_v)
      do c = 1, 3
        dec_v = int(real(trail_rgb(c, x, y), sp) * lam)
        if (dec_v > rgb(c, x, y)) then
          rgb(c, x, y) = min(255, rgb(c, x, y) + ((dec_v - rgb(c, x, y)) * 3) / 4)
        end if
        trail_rgb(c, x, y) = max(rgb(c, x, y), dec_v)
      end do
    end do
  end subroutine flowviz_apply_trail

  !> Bilinearly sample a 2D real(sp) field at continuous cell coordinates (px, py).
  pure real(sp) function sample_bilin_sp(a, nx, ny, px, py, periodic) result(val)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: a(nx, ny), px, py
    logical, intent(in) :: periodic
    real(sp) :: cx, cy, fx, fy
    integer :: i0, i1, j0, j1

    if (periodic) then
      cx = 1.0_sp + modulo(px - 1.0_sp, real(nx, sp))
      cy = 1.0_sp + modulo(py - 1.0_sp, real(ny, sp))
      i0 = max(1, min(nx, int(floor(cx))))
      j0 = max(1, min(ny, int(floor(cy))))
      i1 = merge(1, i0 + 1, i0 == nx)
      j1 = merge(1, j0 + 1, j0 == ny)
    else
      cx = max(1.0_sp, min(real(nx, sp), px))
      cy = max(1.0_sp, min(real(ny, sp), py))
      i0 = max(1, min(nx - 1, int(floor(cx))))
      j0 = max(1, min(ny - 1, int(floor(cy))))
      i1 = min(nx, i0 + 1)
      j1 = min(ny, j0 + 1)
    end if
    fx = max(0.0_sp, min(1.0_sp, cx - real(i0, sp)))
    fy = max(0.0_sp, min(1.0_sp, cy - real(j0, sp)))
    val = (1.0_sp - fx) * (1.0_sp - fy) * a(i0, j0) + &
          fx * (1.0_sp - fy) * a(i1, j0) + &
          (1.0_sp - fx) * fy * a(i0, j1) + &
          fx * fy * a(i1, j1)
  end function sample_bilin_sp

  !> Animated Line Integral Convolution (LIC) over a cell-centered velocity field (u, v).
  !> Produces silk-like directional streamline texture in [0, 1] with animated phase in [0, 1).
  pure subroutine flowviz_lic(u, v, nx, ny, phase, lic_out, periodic, half_len)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: u(nx, ny), v(nx, ny), phase
    real(sp), intent(out) :: lic_out(nx, ny)
    logical, intent(in), optional :: periodic
    integer, intent(in), optional :: half_len
    real(sp), allocatable :: noise(:, :)
    logical :: is_per
    integer :: L, i, j, s, dir
    real(sp) :: ph, px, py, ux, uy, mag, inv_m, mx, my, u2, v2, m2
    real(sp) :: acc, wsum, w, frac_s, ns, ds

    if (nx < 2 .or. ny < 2) then
      lic_out = 0.5_sp
      return
    end if
    is_per = .false.
    if (present(periodic)) is_per = periodic
    L = 6
    if (present(half_len)) L = max(2, min(16, half_len))
    ph = 0.0_sp
    if (ieee_is_finite(phase)) ph = phase - floor(phase)
    ds = 0.85_sp

    allocate(noise(nx, ny))
    do concurrent (j = 1:ny, i = 1:nx)
      noise(i, j) = counter_noise_f32(19572026_i64, i, j, 0)
    end do

    do concurrent (j = 1:ny, i = 1:nx) local(dir, s, px, py, ux, uy, mag, inv_m, &
         mx, my, u2, v2, m2, acc, wsum, w, frac_s, ns)
      w = 0.80_sp + 0.20_sp * cos(-TWO_PI_SP * ph)
      acc = noise(i, j) * w
      wsum = w

      do dir = -1, 1, 2
        px = real(i, sp)
        py = real(j, sp)
        do s = 1, L
          ux = sample_bilin_sp(u, nx, ny, px, py, is_per)
          uy = sample_bilin_sp(v, nx, ny, px, py, is_per)
          if (.not. (ieee_is_finite(ux) .and. ieee_is_finite(uy))) exit
          mag = hypot(ux, uy)
          if (mag < 1.0e-6_sp) exit
          inv_m = real(dir, sp) * ds / mag
          mx = px + 0.5_sp * ux * inv_m
          my = py + 0.5_sp * uy * inv_m
          u2 = sample_bilin_sp(u, nx, ny, mx, my, is_per)
          v2 = sample_bilin_sp(v, nx, ny, mx, my, is_per)
          if (.not. (ieee_is_finite(u2) .and. ieee_is_finite(v2))) exit
          m2 = hypot(u2, v2)
          if (m2 < 1.0e-6_sp) exit
          px = px + real(dir, sp) * ds * u2 / m2
          py = py + real(dir, sp) * ds * v2 / m2
          if (.not. is_per) then
            if (px < 1.0_sp .or. px > real(nx, sp) .or. py < 1.0_sp .or. py > real(ny, sp)) exit
          end if
          frac_s = real(dir * s, sp) / real(L, sp)
          ! Smooth Hanning envelope + traveling phase wave animates streaks cleanly along flow.
          w = 0.5_sp * (1.0_sp + cos(PI_SP * real(s, sp) / real(L + 1, sp))) * &
              (0.80_sp + 0.20_sp * cos(PI_SP * frac_s - TWO_PI_SP * ph))
          ns = sample_bilin_sp(noise, nx, ny, px, py, is_per)
          acc = acc + ns * w
          wsum = wsum + w
        end do
      end do

      ! High-contrast sigmoid stretch centered at 0.5 for crisp luminous flow filaments.
      ns = acc / max(1.0e-6_sp, wsum)
      ns = max(0.0_sp, min(1.0_sp, 0.5_sp + 2.4_sp * (ns - 0.5_sp)))
      lic_out(i, j) = ns * ns * (3.0_sp - 2.0_sp * ns)
    end do

    deallocate(noise)
  end subroutine flowviz_lic

  !> Weave LIC flow texture into an RGB image without distorting its physical OKLab hue.
  pure subroutine flowviz_blend_lic_rgb(rgb, lic, nx, ny, strength)
    integer, intent(in) :: nx, ny
    integer, intent(inout) :: rgb(3, nx, ny)
    real(sp), intent(in) :: lic(nx, ny), strength
    integer :: i, j, c
    real(sp) :: str, gain, v

    str = 0.55_sp
    if (ieee_is_finite(strength)) str = max(0.0_sp, min(1.0_sp, strength))
    do concurrent (j = 1:ny, i = 1:nx) local(gain, v, c)
      v = 0.5_sp
      if (ieee_is_finite(lic(i, j))) v = max(0.0_sp, min(1.0_sp, lic(i, j)))
      gain = 1.0_sp + str * (2.0_sp * v - 1.0_sp) * 0.45_sp
      do c = 1, 3
        rgb(c, i, j) = max(0, min(255, nint(real(rgb(c, i, j), sp) * gain)))
      end do
    end do
  end subroutine flowviz_blend_lic_rgb

  !> Overlay anti-aliased gradient-normalized isocontours onto RGB(3, nx, ny).
  pure subroutine flowviz_overlay_contours(rgb, scalar, nx, ny, n_levels, col_rgb, alpha_max)
    integer, intent(in) :: nx, ny, n_levels, col_rgb(3)
    integer, intent(inout) :: rgb(3, nx, ny)
    real(sp), intent(in) :: scalar(nx, ny), alpha_max
    integer :: i, j, im1, ip1, jm1, jp1, c
    real(sp) :: nlev, amax, v, gx, gy, grad_m, phase, dist_px, t, a

    if (nx < 3 .or. ny < 3 .or. n_levels < 1) return
    nlev = real(max(1, min(64, n_levels)), sp)
    amax = 0.65_sp
    if (ieee_is_finite(alpha_max)) amax = max(0.0_sp, min(1.0_sp, alpha_max))

    do concurrent (j = 1:ny, i = 1:nx) local(im1, ip1, jm1, jp1, v, gx, gy, grad_m, phase, dist_px, t, a, c)
      if (.not. ieee_is_finite(scalar(i, j))) cycle
      im1 = max(1, i - 1); ip1 = min(nx, i + 1)
      jm1 = max(1, j - 1); jp1 = min(ny, j + 1)
      if (.not. (ieee_is_finite(scalar(im1, j)) .and. ieee_is_finite(scalar(ip1, j)) .and. &
                 ieee_is_finite(scalar(i, jm1)) .and. ieee_is_finite(scalar(i, jp1)))) cycle
      v = scalar(i, j) * nlev
      gx = 0.5_sp * (scalar(ip1, j) - scalar(im1, j)) * nlev
      gy = 0.5_sp * (scalar(i, jp1) - scalar(i, jm1)) * nlev
      grad_m = hypot(gx, gy)
      if (grad_m < 1.0e-4_sp) cycle
      phase = v - floor(v + 0.5_sp)
      dist_px = abs(phase) / grad_m
      t = max(0.0_sp, min(1.0_sp, (dist_px - 0.30_sp) / 0.85_sp))
      a = amax * (1.0_sp - t * t * (3.0_sp - 2.0_sp * t))
      if (a > 0.005_sp) then
        do c = 1, 3
          rgb(c, i, j) = max(0, min(255, nint((1.0_sp - a) * real(rgb(c, i, j), sp) + a * real(col_rgb(c), sp))))
        end do
      end if
    end do
  end subroutine flowviz_overlay_contours

  !> 2.5D physical heightfield normal shading (Lambertian diffuse + Blinn-Phong specular).
  !> Ideal for terrain DEM hillshading, shallow-water crests, and sunlit cloud relief.
  pure subroutine flowviz_shade_heightfield(rgb, h, nx, ny, relief, sun_az_deg, sun_el_deg, spec_strength)
    integer, intent(in) :: nx, ny
    integer, intent(inout) :: rgb(3, nx, ny)
    real(sp), intent(in) :: h(nx, ny), relief, sun_az_deg, sun_el_deg, spec_strength
    integer :: i, j, im1, ip1, jm1, jp1, c
    real(sp) :: az, el, sx, sy, sz, hx, hy, hz, hnorm, rel, sp_str
    real(sp) :: dhx, dhy, inv_n, nx_v, ny_v, nz_v, ndl, ndh, diff_f, spec_f

    if (nx < 3 .or. ny < 3) return
    rel = 6.0_sp
    if (ieee_is_finite(relief)) rel = max(0.0_sp, min(80.0_sp, relief))
    sp_str = 0.25_sp
    if (ieee_is_finite(spec_strength)) sp_str = max(0.0_sp, min(1.0_sp, spec_strength))
    az = merge(sun_az_deg, 315.0_sp, ieee_is_finite(sun_az_deg)) * PI_SP / 180.0_sp
    el = max(5.0_sp, min(85.0_sp, merge(sun_el_deg, 45.0_sp, ieee_is_finite(sun_el_deg)))) * PI_SP / 180.0_sp

    sx = cos(el) * cos(az)
    sy = cos(el) * sin(az)
    sz = sin(el)
    ! Half-vector between sun and orthographic viewer (0, 0, 1).
    hx = sx; hy = sy; hz = sz + 1.0_sp
    hnorm = max(1.0e-6_sp, sqrt(hx * hx + hy * hy + hz * hz))
    hx = hx / hnorm; hy = hy / hnorm; hz = hz / hnorm

    do concurrent (j = 1:ny, i = 1:nx) local(im1, ip1, jm1, jp1, dhx, dhy, inv_n, &
         nx_v, ny_v, nz_v, ndl, ndh, diff_f, spec_f, c)
      im1 = max(1, i - 1); ip1 = min(nx, i + 1)
      jm1 = max(1, j - 1); jp1 = min(ny, j + 1)
      if (.not. (ieee_is_finite(h(im1, j)) .and. ieee_is_finite(h(ip1, j)) .and. &
                 ieee_is_finite(h(i, jm1)) .and. ieee_is_finite(h(i, jp1)))) cycle
      dhx = 0.5_sp * (h(ip1, j) - h(im1, j)) * rel
      dhy = 0.5_sp * (h(i, jp1) - h(i, jm1)) * rel
      inv_n = 1.0_sp / sqrt(dhx * dhx + dhy * dhy + 1.0_sp)
      nx_v = -dhx * inv_n
      ny_v = -dhy * inv_n
      nz_v = inv_n
      ndl = max(0.0_sp, nx_v * sx + ny_v * sy + nz_v * sz)
      diff_f = 0.56_sp + 0.54_sp * ndl
      ndh = max(0.0_sp, nx_v * hx + ny_v * hy + nz_v * hz)
      spec_f = sp_str * (ndh**20) * 190.0_sp
      do c = 1, 3
        rgb(c, i, j) = max(0, min(255, nint(real(rgb(c, i, j), sp) * diff_f + spec_f)))
      end do
    end do
  end subroutine flowviz_shade_heightfield

end module swirltran_flowviz
