!> Perceptual OKLab phosphor palette pipeline and 256-entry LUT (Kernel K2).
!>
!> Implements Ottosson's OKLab (25 Jan 2021 matrices), IEC 61966-2-1 sRGB
!> transfer, chroma-bisection gamut mapping at fixed lightness and hue,
!> corrected xterm 256-color quantization (levels 0, 95, 135, 175, 215, 255),
!> Beer-Lambert optical tone mapping, and phosphor persistence.
!> See docs/math/display.md section 2 and issue #9.
module swirltran_palette
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  implicit none
  private

  public :: THEME_AMBER, THEME_GREEN, THEME_P31, THEME_P39
  public :: THEME_THERMAL, THEME_ICE, THEME_ANOMALY, NUM_THEMES, LUT_SIZE
  public :: DISPLAY_OLED, DISPLAY_CRT, DISPLAY_VECTOR, DISPLAY_LCD, NUM_DISPLAY_PROFILES
  public :: palette_lut_t
  public :: cbrt_dp, srgb_to_linear, linear_to_srgb
  public :: linear_to_oklab, oklab_to_linear, oklch_to_oklab
  public :: oklch_gamut_clip, rgb_to_256_xterm, xterm_256_rgb
  public :: palette_init, palette_theme_from_name, palette_theme_name
  public :: palette_default_afterglow_ms
  public :: display_profile_from_name, display_profile_name, display_apply_optics
  public :: quantize_level, tonemap_optical, apply_persistence, apply_persistence_diverging
  public :: bayer4_dither, ign_dither, palette_sample_linear

  integer, parameter :: THEME_AMBER   = 1
  integer, parameter :: THEME_GREEN   = 2
  integer, parameter :: THEME_P31     = 3
  integer, parameter :: THEME_P39     = 4
  integer, parameter :: THEME_THERMAL = 5
  integer, parameter :: THEME_ICE     = 6
  integer, parameter :: THEME_ANOMALY = 7
  integer, parameter :: NUM_THEMES    = 7
  integer, parameter :: LUT_SIZE      = 256

  integer, parameter :: DISPLAY_OLED         = 1
  integer, parameter :: DISPLAY_CRT          = 2
  integer, parameter :: DISPLAY_VECTOR       = 3
  integer, parameter :: DISPLAY_LCD          = 4
  integer, parameter :: NUM_DISPLAY_PROFILES = 4

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer, parameter :: XTERM_LEVELS(0:5) = [0, 95, 135, 175, 215, 255]

  type :: palette_lut_t
    integer :: theme_id = THEME_AMBER
    character(len=16) :: name = 'amber'
    logical :: is_diverging = .false.
    logical :: is_single_hue = .true.
    real(dp) :: design_hue_deg = 70.0_dp
    integer :: rgb(3, 0:LUT_SIZE - 1) = 0
    integer :: idx256(0:LUT_SIZE - 1) = 16
    real(dp) :: lin_rgb(3, 0:LUT_SIZE - 1) = 0.0_dp
    real(dp) :: oklab(3, 0:LUT_SIZE - 1) = 0.0_dp
  end type palette_lut_t

contains

  !> Hand-written sign-safe cube root in dp: exp/log seed + 3 overflow-safe Newton steps.
  pure elemental function cbrt_dp(x) result(y)
    real(dp), intent(in) :: x
    real(dp) :: y, ax
    integer :: i

    if (.not. ieee_is_finite(x)) then
      y = 0.0_dp
      return
    end if
    if (x == 0.0_dp) then
      y = 0.0_dp
      return
    end if
    ax = abs(x)
    y = exp(log(ax) / 3.0_dp)
    do i = 1, 3
      y = (2.0_dp * y + (ax / y) / y) / 3.0_dp
    end do
    y = sign(y, x)
  end function cbrt_dp

  !> IEC 61966-2-1 sRGB [0, 1] to linear light [0, 1].
  pure elemental function srgb_to_linear(c) result(lin)
    real(dp), intent(in) :: c
    real(dp) :: lin, x

    x = max(0.0_dp, min(1.0_dp, c))
    if (x <= 0.04045_dp) then
      lin = x / 12.92_dp
    else
      lin = ((x + 0.055_dp) / 1.055_dp)**2.4_dp
    end if
  end function srgb_to_linear

  !> IEC 61966-2-1 linear light [0, 1] to sRGB [0, 1].
  pure elemental function linear_to_srgb(lin) result(c)
    real(dp), intent(in) :: lin
    real(dp) :: c, x

    x = max(0.0_dp, min(1.0_dp, lin))
    if (x <= 0.0031308_dp) then
      c = 12.92_dp * x
    else
      c = 1.055_dp * (x**(1.0_dp / 2.4_dp)) - 0.055_dp
    end if
  end function linear_to_srgb

  !> Linear sRGB -> OKLab (Ottosson, 25 Jan 2021 matrices).
  pure function linear_to_oklab(c) result(lab)
    real(dp), intent(in) :: c(3)
    real(dp) :: lab(3), l, m, s

    l = cbrt_dp(0.4122214708_dp * c(1) + 0.5363325363_dp * c(2) &
         + 0.0514459929_dp * c(3))
    m = cbrt_dp(0.2119034982_dp * c(1) + 0.6806995451_dp * c(2) &
         + 0.1073969566_dp * c(3))
    s = cbrt_dp(0.0883024619_dp * c(1) + 0.2817188376_dp * c(2) &
         + 0.6299787005_dp * c(3))

    lab(1) =  0.2104542553_dp * l + 0.7936177850_dp * m - 0.0040720468_dp * s
    lab(2) =  1.9779984951_dp * l - 2.4285922050_dp * m + 0.4505937099_dp * s
    lab(3) =  0.0259040371_dp * l + 0.7827717662_dp * m - 0.8086757660_dp * s
  end function linear_to_oklab

  !> OKLab -> linear sRGB (Ottosson, 25 Jan 2021 matrices).
  pure function oklab_to_linear(lab) result(c)
    real(dp), intent(in) :: lab(3)
    real(dp) :: c(3), l, m, s

    l = (lab(1) + 0.3963377774_dp * lab(2) + 0.2158037573_dp * lab(3))**3
    m = (lab(1) - 0.1055613458_dp * lab(2) - 0.0638541728_dp * lab(3))**3
    s = (lab(1) - 0.0894841775_dp * lab(2) - 1.2914855480_dp * lab(3))**3

    c(1) =  4.0767416621_dp * l - 3.3077115913_dp * m + 0.2309699292_dp * s
    c(2) = -1.2684380046_dp * l + 2.6097574011_dp * m - 0.3413193965_dp * s
    c(3) = -0.0041960863_dp * l - 0.7034186147_dp * m + 1.7076147010_dp * s
  end function oklab_to_linear

  !> Polar OKLCh (lightness, chroma, hue in radians) -> OKLab.
  pure function oklch_to_oklab(lightness, chroma, hue_rad) result(lab)
    real(dp), intent(in) :: lightness, chroma, hue_rad
    real(dp) :: lab(3)

    lab(1) = lightness
    lab(2) = chroma * cos(hue_rad)
    lab(3) = chroma * sin(hue_rad)
  end function oklch_to_oklab

  !> Gamut-map (L, C_target, hue_rad) into linear sRGB [0, 1]^3 by bisecting
  !> chroma at fixed lightness and hue so hue never shifts.
  pure subroutine oklch_gamut_clip(lightness, c_target, hue_rad, lin_rgb, lab_out)
    real(dp), intent(in) :: lightness, c_target, hue_rad
    real(dp), intent(out) :: lin_rgb(3), lab_out(3)
    real(dp) :: lo, hi, mid, c_try(3), lab_try(3)
    integer :: iter

    lab_try = oklch_to_oklab(lightness, c_target, hue_rad)
    c_try = oklab_to_linear(lab_try)
    if (all(c_try >= 0.0_dp) .and. all(c_try <= 1.0_dp)) then
      lin_rgb = c_try
      lab_out = lab_try
      return
    end if

    lo = 0.0_dp
    hi = max(0.0_dp, c_target)
    do iter = 1, 32
      mid = 0.5_dp * (lo + hi)
      lab_try = oklch_to_oklab(lightness, mid, hue_rad)
      c_try = oklab_to_linear(lab_try)
      if (all(c_try >= 0.0_dp) .and. all(c_try <= 1.0_dp)) then
        lo = mid
      else
        hi = mid
      end if
    end do
    lab_out = oklch_to_oklab(lightness, lo, hue_rad)
    lin_rgb = oklab_to_linear(lab_out)
    lin_rgb = max(0.0_dp, min(1.0_dp, lin_rgb))
  end subroutine oklch_gamut_clip

  !> Return sRGB [0..255] triplet for any xterm-256 index in 16..255.
  pure function xterm_256_rgb(idx) result(rgb)
    integer, intent(in) :: idx
    integer :: rgb(3), c, r, g, b, gr

    if (idx >= 232 .and. idx <= 255) then
      gr = 8 + 10 * (idx - 232)
      rgb = [gr, gr, gr]
    else if (idx >= 16 .and. idx <= 231) then
      c = idx - 16
      r = c / 36
      g = mod(c / 6, 6)
      b = mod(c, 6)
      rgb = [XTERM_LEVELS(r), XTERM_LEVELS(g), XTERM_LEVELS(b)]
    else
      rgb = [0, 0, 0]
    end if
  end function xterm_256_rgb

  !> Nearest xterm-256 index over both the 6x6x6 cube (16..231) and the 24-step
  !> grey ramp (232..255, 8 + 10*n), chosen by perceptual OKLab distance (#23).
  pure function rgb_to_256_xterm(rgb) result(idx)
    integer, intent(in) :: rgb(3)
    integer :: idx, cand, crgb(3)
    real(dp) :: lin_t(3), lab_t(3), lin_c(3), lab_c(3), d2, best_d2

    lin_t(1) = srgb_to_linear(real(max(0, min(255, rgb(1))), dp) / 255.0_dp)
    lin_t(2) = srgb_to_linear(real(max(0, min(255, rgb(2))), dp) / 255.0_dp)
    lin_t(3) = srgb_to_linear(real(max(0, min(255, rgb(3))), dp) / 255.0_dp)
    lab_t = linear_to_oklab(lin_t)

    idx = 16
    best_d2 = huge(1.0_dp)
    do cand = 16, 255
      crgb = xterm_256_rgb(cand)
      lin_c(1) = srgb_to_linear(real(crgb(1), dp) / 255.0_dp)
      lin_c(2) = srgb_to_linear(real(crgb(2), dp) / 255.0_dp)
      lin_c(3) = srgb_to_linear(real(crgb(3), dp) / 255.0_dp)
      lab_c = linear_to_oklab(lin_c)
      d2 = (lab_c(1) - lab_t(1))**2 + (lab_c(2) - lab_t(2))**2 + (lab_c(3) - lab_t(3))**2
      if (d2 < best_d2) then
        best_d2 = d2
        idx = cand
      end if
    end do
  end function rgb_to_256_xterm

  !> Return canonical theme name for a theme_id.
  pure function palette_theme_name(theme_id) result(name)
    integer, intent(in) :: theme_id
    character(len=16) :: name

    select case (theme_id)
    case (THEME_AMBER)
      name = 'amber'
    case (THEME_GREEN)
      name = 'green'
    case (THEME_P31)
      name = 'p31'
    case (THEME_P39)
      name = 'p39'
    case (THEME_THERMAL)
      name = 'thermal'
    case (THEME_ICE)
      name = 'ice'
    case (THEME_ANOMALY)
      name = 'anomaly'
    case default
      name = 'unknown'
    end select
  end function palette_theme_name

  !> Parse a theme name (case-insensitive ASCII) into a theme_id.
  pure subroutine palette_theme_from_name(name, theme_id, st)
    character(len=*), intent(in) :: name
    integer, intent(out) :: theme_id
    type(status_t), intent(out) :: st
    character(len=32) :: low
    integer :: i, ic

    low = ''
    do i = 1, min(len_trim(name), len(low))
      ic = iachar(name(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else if (ic >= 32 .and. ic <= 126) then
        low(i:i) = name(i:i)
      else
        low(i:i) = '?'
      end if
    end do

    st = status_ok()
    select case (trim(low))
    case ('amber', 'p3')
      theme_id = THEME_AMBER
    case ('green', 'p1')
      theme_id = THEME_GREEN
    case ('p31')
      theme_id = THEME_P31
    case ('p39')
      theme_id = THEME_P39
    case ('thermal')
      theme_id = THEME_THERMAL
    case ('ice', 'cyan')
      theme_id = THEME_ICE
    case ('anomaly', 'diverging')
      theme_id = THEME_ANOMALY
    case default
      theme_id = THEME_AMBER
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown theme: ' // trim(low) // &
           ' (valid: amber, green, p31, p39, thermal, ice, anomaly)')
    end select
  end subroutine palette_theme_from_name

  !> Precompute a 256-entry OKLab phosphor lookup table for the requested theme.
  pure subroutine palette_init(lut, theme_id, st)
    type(palette_lut_t), intent(out) :: lut
    integer, intent(in) :: theme_id
    type(status_t), intent(out) :: st
    real(dp) :: l_min, l_max, hue_deg, c_end, c_peak
    real(dp) :: t, light, chroma, hue_rad, srgb(3), lin(3), lab(3)
    real(dp) :: u, xterm_lab(3, 16:255), d2, best_d2
    integer :: k, cand, crgb(3), best_idx

    st = status_ok()
    lut%theme_id = theme_id
    lut%name = palette_theme_name(theme_id)
    lut%is_diverging = .false.
    lut%is_single_hue = .true.

    select case (theme_id)
    case (THEME_AMBER)
      ! True OLED pixel-off black (L=0, rgb=[0,0,0]) rising to incandescent P3 amber.
      l_min = 0.0_dp; l_max = 0.96_dp; hue_deg = 70.0_dp
      c_end = 0.0_dp; c_peak = 0.175_dp
    case (THEME_GREEN)
      l_min = 0.0_dp; l_max = 0.95_dp; hue_deg = 143.0_dp
      c_end = 0.0_dp; c_peak = 0.180_dp
    case (THEME_P31)
      l_min = 0.0_dp; l_max = 0.97_dp; hue_deg = 148.0_dp
      c_end = 0.0_dp; c_peak = 0.230_dp
    case (THEME_P39)
      l_min = 0.0_dp; l_max = 0.88_dp; hue_deg = 138.0_dp
      c_end = 0.0_dp; c_peak = 0.140_dp
    case (THEME_ICE)
      l_min = 0.0_dp; l_max = 0.96_dp; hue_deg = 218.0_dp
      c_end = 0.0_dp; c_peak = 0.140_dp
    case (THEME_THERMAL)
      ! Sequential cool-to-warm luminance ramp from true OLED black (monotone L, multi-hue).
      lut%is_diverging = .false.
      lut%is_single_hue = .false.
      l_min = 0.0_dp; l_max = 0.96_dp; hue_deg = 68.0_dp
      c_end = 0.0_dp; c_peak = 0.170_dp
    case (THEME_ANOMALY)
      ! Symmetric dark-CRT diverging ramp: deep obsidian neutral at t=0.5, symmetric L wings (#23).
      lut%is_diverging = .true.
      lut%is_single_hue = .false.
      l_min = 0.05_dp; l_max = 0.88_dp; hue_deg = 68.0_dp
      c_end = 0.0_dp; c_peak = 0.140_dp
    case default
      st = status_fail(STAT_INVALID_ARG, 'Invalid theme_id in palette_init')
      return
    end select

    lut%design_hue_deg = hue_deg

    ! Precompute OKLab coordinates of xterm indices 16..255 once per palette_init.
    do cand = 16, 255
      crgb = xterm_256_rgb(cand)
      lin(1) = srgb_to_linear(real(crgb(1), dp) / 255.0_dp)
      lin(2) = srgb_to_linear(real(crgb(2), dp) / 255.0_dp)
      lin(3) = srgb_to_linear(real(crgb(3), dp) / 255.0_dp)
      xterm_lab(:, cand) = linear_to_oklab(lin)
    end do

    do k = 0, LUT_SIZE - 1
      t = real(k, dp) / real(LUT_SIZE - 1, dp)
      if (lut%is_diverging) then
        ! Symmetric diverging ramp around neutral midpoint t = 0.5.
        u = abs(2.0_dp * t - 1.0_dp)  ! 0 at neutral center, 1 at +/- extremes
        light = l_min + (l_max - l_min) * u
        chroma = c_peak * sin(PI_DP * u)
        if (t < 0.5_dp) then
          hue_rad = 222.0_dp * PI_DP / 180.0_dp
        else
          hue_rad = 68.0_dp * PI_DP / 180.0_dp
        end if
      else if (lut%is_single_hue) then
        light = l_min + (l_max - l_min) * t
        hue_rad = hue_deg * PI_DP / 180.0_dp
        chroma = c_end + (c_peak - c_end) * sin(PI_DP * t)
      else
        ! Sequential continuous-hue OKLab spiral (thermal): deep indigo (252 deg)
        ! through crimson-magenta (350 deg) and amber (55 deg) to warm white (92 deg),
        ! avoiding any neutral-grey chroma pinch while preserving strict monotone L.
        light = l_min + (l_max - l_min) * t
        hue_rad = (252.0_dp + 200.0_dp * t) * PI_DP / 180.0_dp
        chroma = c_peak * sin(PI_DP * t)
      end if

      call oklch_gamut_clip(light, chroma, hue_rad, lin, lab)
      srgb = linear_to_srgb(lin)
      lut%lin_rgb(:, k) = lin
      lut%oklab(:, k) = lab
      lut%rgb(:, k) = max(0, min(255, nint(srgb * 255.0_dp)))
      lin(1) = srgb_to_linear(real(lut%rgb(1, k), dp) / 255.0_dp)
      lin(2) = srgb_to_linear(real(lut%rgb(2, k), dp) / 255.0_dp)
      lin(3) = srgb_to_linear(real(lut%rgb(3, k), dp) / 255.0_dp)
      lab = linear_to_oklab(lin)
      best_idx = 16
      best_d2 = huge(1.0_dp)
      do cand = 16, 255
        d2 = (xterm_lab(1, cand) - lab(1))**2 + &
             (xterm_lab(2, cand) - lab(2))**2 + &
             (xterm_lab(3, cand) - lab(3))**2
        if (d2 < best_d2) then
          best_d2 = d2
          best_idx = cand
        end if
      end do
      lut%idx256(k) = best_idx
    end do
  end subroutine palette_init

  !> Quantize normalized scalar x in [0, 1] to LUT index 0..255 (NaN-safe).
  pure elemental function quantize_level(x) result(k)
    real(sp), intent(in) :: x
    integer :: k
    real(sp) :: clamped

    if (.not. ieee_is_finite(x)) then
      k = 0
      return
    end if
    clamped = max(0.0_sp, min(1.0_sp, x))
    k = max(0, min(LUT_SIZE - 1, nint(clamped * real(LUT_SIZE - 1, sp))))
  end function quantize_level

  !> Beer-Lambert optical-thickness tone map: 1 - exp(-k * max(0, x)) (NaN-safe).
  pure elemental function tonemap_optical(x, optical_k) result(y)
    real(sp), intent(in) :: x, optical_k
    real(sp) :: y

    if (.not. ieee_is_finite(x) .or. .not. ieee_is_finite(optical_k)) then
      y = 0.0_sp
    else if (x <= 0.0_sp .or. optical_k <= 0.0_sp) then
      y = 0.0_sp
    else
      y = 1.0_sp - exp(-optical_k * x)
    end if
  end function tonemap_optical

  !> Per-cell exponential phosphor persistence: max(curr, decay * prev) (NaN-safe).
  pure elemental function apply_persistence(prev, curr, decay_lambda) result(out_val)
    real(sp), intent(in) :: prev, curr, decay_lambda
    real(sp) :: out_val
    real(sp) :: lam, p_safe, c_safe

    p_safe = 0.0_sp
    c_safe = 0.0_sp
    lam = 0.0_sp
    if (ieee_is_finite(prev)) p_safe = prev
    if (ieee_is_finite(curr)) c_safe = curr
    if (ieee_is_finite(decay_lambda)) lam = max(0.0_sp, min(1.0_sp, decay_lambda))
    out_val = max(c_safe, lam * p_safe)
  end function apply_persistence

  !> Authentic per-tube CRT phosphor persistence time constant [ms].
  !> P31 oscilloscope phosphor snaps fast; P39 radar glass holds long trails.
  pure function palette_default_afterglow_ms(theme_id) result(tau_ms)
    integer, intent(in) :: theme_id
    real(sp) :: tau_ms

    select case (theme_id)
    case (THEME_P31);     tau_ms = 130.0_sp
    case (THEME_P39);     tau_ms = 550.0_sp
    case (THEME_AMBER);   tau_ms = 240.0_sp
    case (THEME_GREEN);   tau_ms = 220.0_sp
    case (THEME_THERMAL); tau_ms = 180.0_sp
    case (THEME_ICE);     tau_ms = 180.0_sp
    case (THEME_ANOMALY); tau_ms = 210.0_sp
    case default;         tau_ms = 220.0_sp
    end select
  end function palette_default_afterglow_ms

  !> Symmetric diverging phosphor persistence around neutral 0.5 (NaN-safe).
  !> Preserves luminous wakes for BOTH positive (amber) and negative (cyan) excursions.
  pure elemental function apply_persistence_diverging(prev, curr, decay_lambda) result(out_val)
    real(sp), intent(in) :: prev, curr, decay_lambda
    real(sp) :: out_val
    real(sp) :: lam, dp_s, dc_s

    dp_s = 0.0_sp
    dc_s = 0.0_sp
    lam = 0.0_sp
    if (ieee_is_finite(prev)) dp_s = prev - 0.5_sp
    if (ieee_is_finite(curr)) dc_s = curr - 0.5_sp
    if (ieee_is_finite(decay_lambda)) lam = max(0.0_sp, min(1.0_sp, decay_lambda))
    dp_s = lam * dp_s
    out_val = 0.5_sp + merge(dc_s, dp_s, abs(dc_s) >= abs(dp_s))
    out_val = max(0.0_sp, min(1.0_sp, out_val))
  end function apply_persistence_diverging

  !> Return canonical display optics profile name.
  pure function display_profile_name(profile_id) result(name)
    integer, intent(in) :: profile_id
    character(len=16) :: name

    select case (profile_id)
    case (DISPLAY_OLED)
      name = 'oled'
    case (DISPLAY_CRT)
      name = 'crt'
    case (DISPLAY_VECTOR)
      name = 'vector'
    case (DISPLAY_LCD)
      name = 'lcd'
    case default
      name = 'unknown'
    end select
  end function display_profile_name

  !> Parse display optics profile name (case-insensitive ASCII).
  pure subroutine display_profile_from_name(name, profile_id, st)
    character(len=*), intent(in) :: name
    integer, intent(out) :: profile_id
    type(status_t), intent(out) :: st
    character(len=32) :: low
    integer :: i, ic

    low = ''
    do i = 1, min(len_trim(name), len(low))
      ic = iachar(name(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else if (ic >= 32 .and. ic <= 126) then
        low(i:i) = name(i:i)
      else
        low(i:i) = '?'
      end if
    end do

    st = status_ok()
    select case (trim(low))
    case ('oled', 'auto', 'native')
      profile_id = DISPLAY_OLED
    case ('crt', 'tube', 'phosphor')
      profile_id = DISPLAY_CRT
    case ('vector', 'scope', 'tektronix', 'oscilloscope')
      profile_id = DISPLAY_VECTOR
    case ('lcd', 'ips', 'daylight')
      profile_id = DISPLAY_LCD
    case default
      profile_id = DISPLAY_OLED
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown display optics profile: ' // trim(low) // &
           ' (valid: oled, crt, vector, lcd)')
    end select
  end subroutine display_profile_from_name

  !> Apply physical display-optics post-processing to a normalized [0, 1] field.
  !> Zero heap allocations; caller supplies field_out(nx, ny) and tmp_work(nx, ny).
  !> - DISPLAY_OLED:   exact pass-through (infinite-contrast [0,0,0] pixel-off reference).
  !> - DISPLAY_CRT:    2D separable Gaussian beam spread + faceplate TIR halation halo,
  !>                   current-dependent scanline width modulation (bright beams swell
  !>                   across scan gaps), subtle phosphor faceplate floor & deflection vignette.
  !> - DISPLAY_VECTOR: Tektronix 4010 / storage-tube high-voltage filament edge glow
  !>                   with tight radial beam bloom on pitch-black glass.
  !> - DISPLAY_LCD:    BT.1886-inspired lifted shadow toe & midtone contrast for matte IPS.
  pure subroutine display_apply_optics(profile_id, is_diverging, nx, ny, &
       field_in, field_out, tmp_work)
    integer, intent(in) :: profile_id, nx, ny
    logical, intent(in) :: is_diverging
    real(sp), intent(in) :: field_in(nx, ny)
    real(sp), intent(out) :: field_out(nx, ny), tmp_work(nx, ny)
    integer :: i, j, im4, im2, im1, ip1, ip2, ip4, jm4, jm2, jm1, jp1, jp2, jp4
    real(sp) :: v, e, sgn, bloom, wide_bloom, scan, rx, ry, vig, gx, gy, grad_m, edge_g, lift
    real(sp) :: neutral, amp, v_p, v_m

    if (nx < 1 .or. ny < 1) return
    neutral = merge(0.5_sp, 0.0_sp, is_diverging)

    select case (profile_id)
    case (DISPLAY_OLED)
      do j = 1, ny
        do i = 1, nx
          v = neutral
          if (ieee_is_finite(field_in(i, j))) v = max(0.0_sp, min(1.0_sp, field_in(i, j)))
          field_out(i, j) = v
          tmp_work(i, j) = v
        end do
      end do

    case (DISPLAY_LCD)
      ! BT.1886-inspired lifted shadow toe compensating for 1000:1 transmissive LCD backlight.
      do j = 1, ny
        do i = 1, nx
          v = neutral
          if (ieee_is_finite(field_in(i, j))) v = max(0.0_sp, min(1.0_sp, field_in(i, j)))
          if (is_diverging) then
            e = abs(2.0_sp * v - 1.0_sp)
            if (e > 0.0_sp) then
              lift = e**0.82_sp
            else
              lift = 0.0_sp
            end if
            sgn = merge(1.0_sp, -1.0_sp, v >= 0.5_sp)
            field_out(i, j) = max(0.0_sp, min(1.0_sp, 0.5_sp + 0.5_sp * sgn * lift))
          else
            if (v > 0.0_sp) then
              lift = 0.85_sp * (v**0.82_sp) + 0.15_sp * (v * v * (3.0_sp - 2.0_sp * v))
            else
              lift = 0.0_sp
            end if
            field_out(i, j) = max(0.0_sp, min(1.0_sp, lift))
          end if
          tmp_work(i, j) = field_out(i, j)
        end do
      end do

    case (DISPLAY_CRT)
      ! Step 1: extract highlight excess energy (signed for diverging so cyan casts cyan halo).
      do j = 1, ny
        do i = 1, nx
          v = neutral
          if (ieee_is_finite(field_in(i, j))) v = max(0.0_sp, min(1.0_sp, field_in(i, j)))
          if (is_diverging) then
            amp = 2.0_sp * v - 1.0_sp
            e = abs(amp)
            sgn = merge(1.0_sp, -1.0_sp, amp >= 0.0_sp)
            field_out(i, j) = sgn * (max(0.0_sp, e - 0.42_sp) / 0.58_sp)
          else
            field_out(i, j) = max(0.0_sp, v - 0.42_sp) / 0.58_sp
          end if
        end do
      end do
      ! Step 2: tight 5-tap separable Gaussian [1, 4, 6, 4, 1]/16 -> field_out (beam core).
      do j = 1, ny
        do i = 1, nx
          im2 = max(1, i - 2); im1 = max(1, i - 1)
          ip1 = min(nx, i + 1); ip2 = min(nx, i + 2)
          tmp_work(i, j) = 0.0625_sp * (field_out(im2, j) + 4.0_sp * field_out(im1, j) + &
               6.0_sp * field_out(i, j) + 4.0_sp * field_out(ip1, j) + field_out(ip2, j))
        end do
      end do
      do j = 1, ny
        jm2 = max(1, j - 2); jm1 = max(1, j - 1)
        jp1 = min(ny, j + 1); jp2 = min(ny, j + 2)
        do i = 1, nx
          field_out(i, j) = 0.0625_sp * (tmp_work(i, jm2) + 4.0_sp * tmp_work(i, jm1) + &
               6.0_sp * tmp_work(i, j) + 4.0_sp * tmp_work(i, jp1) + tmp_work(i, jp2))
        end do
      end do
      ! Step 3: wide stride-2 horizontal pass for thick-glass faceplate TIR halation.
      do j = 1, ny
        do i = 1, nx
          im4 = max(1, i - 4); im2 = max(1, i - 2)
          ip2 = min(nx, i + 2); ip4 = min(nx, i + 4)
          tmp_work(i, j) = 0.0625_sp * (field_out(im4, j) + 4.0_sp * field_out(im2, j) + &
               6.0_sp * field_out(i, j) + 4.0_sp * field_out(ip2, j) + field_out(ip4, j))
        end do
      end do
      ! Step 4: wide vertical TIR halo + dual-radius bloom + current-modulated scanlines & vignette.
      do j = 1, ny
        jm4 = max(1, j - 4); jm2 = max(1, j - 2)
        jp2 = min(ny, j + 2); jp4 = min(ny, j + 4)
        if (ny > 1) then
          ry = 2.0_sp * real(j - 1, sp) / real(ny - 1, sp) - 1.0_sp
        else
          ry = 0.0_sp
        end if
        do i = 1, nx
          if (nx > 1) then
            rx = 2.0_sp * real(i - 1, sp) / real(nx - 1, sp) - 1.0_sp
          else
            rx = 0.0_sp
          end if
          wide_bloom = 0.0625_sp * (tmp_work(i, jm4) + 4.0_sp * tmp_work(i, jm2) + &
               6.0_sp * tmp_work(i, j) + 4.0_sp * tmp_work(i, jp2) + tmp_work(i, jp4))
          bloom = 0.24_sp * field_out(i, j) + 0.16_sp * wide_bloom
          v = neutral
          if (ieee_is_finite(field_in(i, j))) v = max(0.0_sp, min(1.0_sp, field_in(i, j)))
          if (is_diverging) then
            amp = max(-1.0_sp, min(1.0_sp, (2.0_sp * v - 1.0_sp) + bloom))
            e = abs(amp)
            sgn = merge(1.0_sp, -1.0_sp, amp >= 0.0_sp)
          else
            e = min(1.0_sp, v + bloom)
            sgn = 1.0_sp
          end if
          ! Physical beam-width scanline modulation: bright currents swell and bridge gaps.
          scan = 1.0_sp
          if (mod(j, 2) == 0) then
            if (1.0_sp - e > 0.0_sp) then
              scan = 1.0_sp - 0.22_sp * ((1.0_sp - e)**1.5_sp)
            end if
          end if
          ! Subtle off-axis electron-deflection falloff near tube corners.
          vig = max(0.76_sp, 1.0_sp - 0.12_sp * (rx * rx + ry * ry))
          if (is_diverging) then
            e = min(1.0_sp, e * scan * vig)
            field_out(i, j) = max(0.0_sp, min(1.0_sp, 0.5_sp + 0.5_sp * sgn * e))
          else
            e = min(1.0_sp, (0.020_sp + 0.980_sp * e) * scan * vig)
            field_out(i, j) = max(0.0_sp, min(1.0_sp, e))
          end if
        end do
      end do

    case (DISPLAY_VECTOR)
      ! Tektronix 4010 / storage-tube oscilloscope: high-gradient luminous filaments + tight bloom.
      ! For diverging fields, store signed filament amplitude so negative cyan edges stay cyan.
      do j = 1, ny
        jm1 = max(1, j - 1); jp1 = min(ny, j + 1)
        do i = 1, nx
          im1 = max(1, i - 1); ip1 = min(nx, i + 1)
          v = neutral
          if (ieee_is_finite(field_in(i, j))) v = max(0.0_sp, min(1.0_sp, field_in(i, j)))
          v_p = neutral; v_m = neutral
          if (ieee_is_finite(field_in(ip1, j))) v_p = max(0.0_sp, min(1.0_sp, field_in(ip1, j)))
          if (ieee_is_finite(field_in(im1, j))) v_m = max(0.0_sp, min(1.0_sp, field_in(im1, j)))
          gx = 0.5_sp * (v_p - v_m)
          v_p = neutral; v_m = neutral
          if (ieee_is_finite(field_in(i, jp1))) v_p = max(0.0_sp, min(1.0_sp, field_in(i, jp1)))
          if (ieee_is_finite(field_in(i, jm1))) v_m = max(0.0_sp, min(1.0_sp, field_in(i, jm1)))
          gy = 0.5_sp * (v_p - v_m)
          grad_m = sqrt(gx * gx + gy * gy)
          edge_g = 1.0_sp - exp(-5.0_sp * grad_m)
          if (is_diverging) then
            amp = 2.0_sp * v - 1.0_sp
            e = min(1.0_sp, 0.50_sp * abs(amp) + 0.62_sp * edge_g)
            ! Pick local signed polarity from center or strongest neighbor when center is neutral.
            if (abs(amp) < 1.0e-5_sp) then
              v_p = 0.0_sp
              if (ieee_is_finite(field_in(ip1, j))) v_p = v_p + (max(0.0_sp, min(1.0_sp, field_in(ip1, j))) - 0.5_sp)
              if (ieee_is_finite(field_in(im1, j))) v_p = v_p + (max(0.0_sp, min(1.0_sp, field_in(im1, j))) - 0.5_sp)
              if (ieee_is_finite(field_in(i, jp1))) v_p = v_p + (max(0.0_sp, min(1.0_sp, field_in(i, jp1))) - 0.5_sp)
              if (ieee_is_finite(field_in(i, jm1))) v_p = v_p + (max(0.0_sp, min(1.0_sp, field_in(i, jm1))) - 0.5_sp)
              sgn = merge(1.0_sp, -1.0_sp, v_p >= 0.0_sp)
            else
              sgn = merge(1.0_sp, -1.0_sp, amp >= 0.0_sp)
            end if
            field_out(i, j) = sgn * e
          else
            field_out(i, j) = min(1.0_sp, 0.50_sp * v + 0.62_sp * edge_g)
          end if
        end do
      end do
      ! Tight 3-tap separable Gaussian focus glow [1, 2, 1]/4.
      do j = 1, ny
        do i = 1, nx
          im1 = max(1, i - 1); ip1 = min(nx, i + 1)
          tmp_work(i, j) = 0.25_sp * (field_out(im1, j) + 2.0_sp * field_out(i, j) + &
               field_out(ip1, j))
        end do
      end do
      do j = 1, ny
        jm1 = max(1, j - 1); jp1 = min(ny, j + 1)
        do i = 1, nx
          bloom = 0.25_sp * (tmp_work(i, jm1) + 2.0_sp * tmp_work(i, j) + tmp_work(i, jp1))
          if (is_diverging) then
            amp = max(-1.0_sp, min(1.0_sp, 0.78_sp * field_out(i, j) + 0.34_sp * bloom))
            e = abs(amp)
            if (e > 0.0_sp) e = min(1.0_sp, e**0.82_sp)
            sgn = merge(1.0_sp, -1.0_sp, amp >= 0.0_sp)
            field_out(i, j) = max(0.0_sp, min(1.0_sp, 0.5_sp + 0.5_sp * sgn * e))
          else
            e = min(1.0_sp, max(0.0_sp, 0.78_sp * field_out(i, j) + 0.34_sp * bloom))
            if (e > 0.0_sp) e = min(1.0_sp, e**0.82_sp)
            field_out(i, j) = max(0.0_sp, min(1.0_sp, e))
          end if
        end do
      end do

    case default
      do j = 1, ny
        do i = 1, nx
          v = neutral
          if (ieee_is_finite(field_in(i, j))) v = max(0.0_sp, min(1.0_sp, field_in(i, j)))
          field_out(i, j) = v
          tmp_work(i, j) = v
        end do
      end do
    end select
  end subroutine display_apply_optics

  !> 4x4 Bayer ordered dither threshold in [-0.5, +0.5].
  pure elemental function bayer4_dither(x, y) result(d)
    integer, intent(in) :: x, y
    real(sp) :: d
    integer, parameter :: B4(0:3, 0:3) = reshape([ &
         0, 12,  3, 15, &
         8,  4, 11,  7, &
         2, 14,  1, 13, &
        10,  6,  9,  5], [4, 4])
    d = (real(B4(iand(x, 3), iand(y, 3)), sp) + 0.5_sp) / 16.0_sp - 0.5_sp
  end function bayer4_dither

  !> Interleaved Gradient Noise (Jimenez 2014) in [-0.5, +0.5], free of modulo stripes.
  pure elemental function ign_dither(x, y) result(d)
    integer, intent(in) :: x, y
    real(sp) :: d
    real(dp) :: v, f
    v = 0.06711056_dp * real(x, dp) + 0.00583715_dp * real(y, dp)
    f = v - floor(v)
    v = 52.9829189_dp * f
    d = real(v - floor(v) - 0.5_dp, sp)
  end function ign_dither

  !> Continuous linear-light LUT interpolation converted to sRGB [0..255] real(sp).
  pure subroutine palette_sample_linear(lut, val, rgb_out)
    type(palette_lut_t), intent(in) :: lut
    real(sp), intent(in) :: val
    real(sp), intent(out) :: rgb_out(3)
    real(dp) :: v, fl, f_frac, lin(3)
    integer :: idx0, idx1, c

    v = 0.0_dp
    if (ieee_is_finite(val)) v = max(0.0_dp, min(1.0_dp, real(val, dp)))
    fl = v * real(LUT_SIZE - 1, dp)
    idx0 = max(0, min(LUT_SIZE - 1, int(fl)))
    idx1 = min(LUT_SIZE - 1, idx0 + 1)
    f_frac = fl - real(idx0, dp)
    lin = (1.0_dp - f_frac) * lut%lin_rgb(:, idx0) + f_frac * lut%lin_rgb(:, idx1)
    do c = 1, 3
      rgb_out(c) = real(linear_to_srgb(lin(c)) * 255.0_dp, sp)
    end do
  end subroutine palette_sample_linear

end module swirltran_palette
