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
  public :: THEME_THERMAL, THEME_ICE, NUM_THEMES, LUT_SIZE
  public :: palette_lut_t
  public :: cbrt_dp, srgb_to_linear, linear_to_srgb
  public :: linear_to_oklab, oklab_to_linear, oklch_to_oklab
  public :: oklch_gamut_clip, rgb_to_256_xterm
  public :: palette_init, palette_theme_from_name, palette_theme_name
  public :: quantize_level, tonemap_optical, apply_persistence

  integer, parameter :: THEME_AMBER   = 1
  integer, parameter :: THEME_GREEN   = 2
  integer, parameter :: THEME_P31     = 3
  integer, parameter :: THEME_P39     = 4
  integer, parameter :: THEME_THERMAL = 5
  integer, parameter :: THEME_ICE     = 6
  integer, parameter :: NUM_THEMES    = 6
  integer, parameter :: LUT_SIZE      = 256

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer, parameter :: XTERM_LEVELS(0:5) = [0, 95, 135, 175, 215, 255]

  type :: palette_lut_t
    integer :: theme_id = THEME_AMBER
    character(len=16) :: name = 'amber'
    logical :: is_diverging = .false.
    real(dp) :: design_hue_deg = 70.0_dp
    integer :: rgb(3, 0:LUT_SIZE - 1) = 0
    integer :: idx256(0:LUT_SIZE - 1) = 16
    real(dp) :: lin_rgb(3, 0:LUT_SIZE - 1) = 0.0_dp
    real(dp) :: oklab(3, 0:LUT_SIZE - 1) = 0.0_dp
  end type palette_lut_t

contains

  !> Hand-written sign-safe cube root in dp: exp/log seed + 3 Newton steps.
  pure elemental function cbrt_dp(x) result(y)
    real(dp), intent(in) :: x
    real(dp) :: y, ax
    integer :: i

    if (x == 0.0_dp) then
      y = 0.0_dp
      return
    end if
    ax = abs(x)
    y = exp(log(ax) / 3.0_dp)
    do i = 1, 3
      y = y - (y * y * y - ax) / (3.0_dp * y * y)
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

  !> Nearest xterm 256-color cube index (16..231) using actual xterm cube
  !> channel levels [0, 95, 135, 175, 215, 255].
  pure function rgb_to_256_xterm(rgb) result(idx)
    integer, intent(in) :: rgb(3)
    integer :: idx, q(3), ch, k, best_k, best_d, d, val

    do ch = 1, 3
      val = max(0, min(255, rgb(ch)))
      best_k = 0
      best_d = abs(val - XTERM_LEVELS(0))
      do k = 1, 5
        d = abs(val - XTERM_LEVELS(k))
        if (d < best_d) then
          best_d = d
          best_k = k
        end if
      end do
      q(ch) = best_k
    end do
    idx = 16 + 36 * q(1) + 6 * q(2) + q(3)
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
      else
        low(i:i) = name(i:i)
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
    case ('thermal', 'diverging')
      theme_id = THEME_THERMAL
    case ('ice', 'cyan')
      theme_id = THEME_ICE
    case default
      theme_id = THEME_AMBER
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown theme: ' // trim(name) // &
           ' (valid: amber, green, p31, p39, thermal, ice)')
    end select
  end subroutine palette_theme_from_name

  !> Precompute a 256-entry OKLab phosphor lookup table for the requested theme.
  pure subroutine palette_init(lut, theme_id, st)
    type(palette_lut_t), intent(out) :: lut
    integer, intent(in) :: theme_id
    type(status_t), intent(out) :: st
    real(dp) :: l_min, l_max, hue_deg, c_end, c_peak
    real(dp) :: t, light, chroma, hue_rad, srgb(3), lin(3), lab(3)
    real(dp) :: u
    integer :: k

    st = status_ok()
    lut%theme_id = theme_id
    lut%name = palette_theme_name(theme_id)
    lut%is_diverging = .false.

    select case (theme_id)
    case (THEME_AMBER)
      l_min = 0.12_dp; l_max = 0.96_dp; hue_deg = 70.0_dp
      c_end = 0.015_dp; c_peak = 0.175_dp
    case (THEME_GREEN)
      l_min = 0.12_dp; l_max = 0.95_dp; hue_deg = 143.0_dp
      c_end = 0.015_dp; c_peak = 0.180_dp
    case (THEME_P31)
      l_min = 0.11_dp; l_max = 0.97_dp; hue_deg = 148.0_dp
      c_end = 0.015_dp; c_peak = 0.230_dp
    case (THEME_P39)
      l_min = 0.10_dp; l_max = 0.88_dp; hue_deg = 138.0_dp
      c_end = 0.012_dp; c_peak = 0.140_dp
    case (THEME_ICE)
      l_min = 0.12_dp; l_max = 0.96_dp; hue_deg = 218.0_dp
      c_end = 0.015_dp; c_peak = 0.140_dp
    case (THEME_THERMAL)
      lut%is_diverging = .true.
      l_min = 0.15_dp; l_max = 0.96_dp; hue_deg = 68.0_dp
      c_end = 0.015_dp; c_peak = 0.170_dp
    case default
      st = status_fail(STAT_INVALID_ARG, 'Invalid theme_id in palette_init')
      return
    end select

    lut%design_hue_deg = hue_deg

    do k = 0, LUT_SIZE - 1
      t = real(k, dp) / real(LUT_SIZE - 1, dp)
      light = l_min + (l_max - l_min) * t
      if (.not. lut%is_diverging) then
        hue_rad = hue_deg * PI_DP / 180.0_dp
        chroma = c_end + (c_peak - c_end) * sin(PI_DP * t)
      else
        ! Smooth diverging sweep: cool phosphor cyan-blue -> neutral -> warm amber
        if (t < 0.42_dp) then
          u = t / 0.42_dp
          hue_rad = 222.0_dp * PI_DP / 180.0_dp
          chroma = 0.125_dp * sin(PI_DP * u)
        else
          u = (t - 0.42_dp) / 0.58_dp
          hue_rad = 68.0_dp * PI_DP / 180.0_dp
          chroma = 0.175_dp * sin(PI_DP * u)
        end if
      end if

      call oklch_gamut_clip(light, chroma, hue_rad, lin, lab)
      srgb = linear_to_srgb(lin)
      lut%lin_rgb(:, k) = lin
      lut%oklab(:, k) = lab
      lut%rgb(:, k) = max(0, min(255, nint(srgb * 255.0_dp)))
      lut%idx256(k) = rgb_to_256_xterm(lut%rgb(:, k))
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
    if (ieee_is_finite(prev)) p_safe = prev
    if (ieee_is_finite(curr)) c_safe = curr
    lam = max(0.0_sp, min(1.0_sp, decay_lambda))
    out_val = max(c_safe, lam * p_safe)
  end function apply_persistence

end module swirltran_palette
