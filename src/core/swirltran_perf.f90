!> Wave 93: Pure-Fortran 2018 adaptive performance governor and hardware quality
!> scaler spanning potato-class CPUs / slow SSH links up to 4K multi-core
!> workstations and GPU-offloaded supercomputers.
!>
!> Zero I/O, zero external libraries, zero directives: pure deterministic state
!> machine mapping observed frame wall-time (EMA) and explicit --quality presets
!> to resolution, Sixel palette size, HDR bloom, Black Hole RK4 steps, and 3D
!> simulation grid resolution.
module swirltran_perf
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  implicit none
  private

  public :: QUALITY_AUTO, QUALITY_LOW, QUALITY_MED, QUALITY_HIGH, QUALITY_ULTRA
  public :: NUM_QUALITY_MODES
  public :: TIER_MIN, TIER_POTATO, TIER_BALANCED, TIER_HIGH, TIER_ULTRA
  public :: perf_gov_t
  public :: quality_mode_from_name, quality_mode_name, perf_tier_name
  public :: perf_gov_init, perf_gov_set_mode, perf_gov_update
  public :: perf_tier_scale, perf_tier_sixel_colors, perf_tier_bloom_ok
  public :: perf_tier_bh_steps, perf_tier_sky_steps, perf_tier_grid3d_n, perf_tier_gs_dims
  public :: perf_resolve_canvas, perf_act_render_dims

  integer, parameter :: QUALITY_AUTO  = 0
  integer, parameter :: QUALITY_LOW   = 1
  integer, parameter :: QUALITY_MED   = 2
  integer, parameter :: QUALITY_HIGH  = 3
  integer, parameter :: QUALITY_ULTRA = 4
  integer, parameter :: NUM_QUALITY_MODES = 5

  integer, parameter :: TIER_MIN      = 0  ! extreme potato (35% scale, 48 Sixel colors, 32 BH steps)
  integer, parameter :: TIER_POTATO   = 1  ! potato / SSH  (50% scale, 64 Sixel colors, 44 BH steps)
  integer, parameter :: TIER_BALANCED = 2  ! laptop        (72% scale, 96 Sixel colors, 56 BH steps)
  integer, parameter :: TIER_HIGH     = 3  ! desktop 1080p (100% scale, 128 Sixel colors, 72 BH steps)
  integer, parameter :: TIER_ULTRA    = 4  ! 4K / HPC rig  (100% up to 4K, 192 Sixel colors, 96 BH steps)

  type :: perf_gov_t
    integer :: mode = QUALITY_AUTO
    integer :: tier = TIER_HIGH
    logical :: is_ssh = .false.
    real(sp) :: budget_ms = 41.67_sp
    real(sp) :: ema_ms = 0.0_sp
    integer :: slow_streak = 0
    integer :: fast_streak = 0
    integer :: cooldown = 0
    integer :: frames_seen = 0
  end type perf_gov_t

contains

  pure function quality_mode_name(qmode) result(name)
    integer, intent(in) :: qmode
    character(len=8) :: name
    select case (qmode)
    case (QUALITY_AUTO);  name = 'auto'
    case (QUALITY_LOW);   name = 'low'
    case (QUALITY_MED);   name = 'medium'
    case (QUALITY_HIGH);  name = 'high'
    case (QUALITY_ULTRA); name = 'ultra'
    case default;         name = 'auto'
    end select
  end function quality_mode_name

  pure function perf_tier_name(tier) result(name)
    integer, intent(in) :: tier
    character(len=10) :: name
    select case (max(TIER_MIN, min(TIER_ULTRA, tier)))
    case (TIER_MIN);      name = 'potato-min'
    case (TIER_POTATO);   name = 'low'
    case (TIER_BALANCED); name = 'medium'
    case (TIER_HIGH);     name = 'high'
    case default;         name = 'ultra'
    end select
  end function perf_tier_name

  pure subroutine quality_mode_from_name(name, qmode, st)
    character(len=*), intent(in) :: name
    integer, intent(out) :: qmode
    type(status_t), intent(out) :: st
    character(len=24) :: low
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
    case ('auto', 'adaptive', 'default')
      qmode = QUALITY_AUTO
    case ('low', 'potato', 'fast', 'lite', 'ssh')
      qmode = QUALITY_LOW
    case ('med', 'medium', 'balanced', 'normal')
      qmode = QUALITY_MED
    case ('high', 'hd')
      qmode = QUALITY_HIGH
    case ('ultra', 'max', 'hpc', '4k', 'cinema')
      qmode = QUALITY_ULTRA
    case default
      qmode = QUALITY_AUTO
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown --quality: ' // trim(low) // &
           ' (valid: auto, low, medium, high, ultra)')
    end select
  end subroutine quality_mode_from_name

  pure subroutine perf_gov_init(gov, qmode, is_ssh, target_fps)
    type(perf_gov_t), intent(out) :: gov
    integer, intent(in) :: qmode, target_fps
    logical, intent(in) :: is_ssh

    gov%is_ssh = is_ssh
    gov%budget_ms = 1000.0_sp / real(max(1, min(240, target_fps)), sp)
    call perf_gov_set_mode(gov, qmode)
  end subroutine perf_gov_init

  pure subroutine perf_gov_set_mode(gov, qmode)
    type(perf_gov_t), intent(inout) :: gov
    integer, intent(in) :: qmode

    gov%mode = max(QUALITY_AUTO, min(QUALITY_ULTRA, qmode))
    gov%ema_ms = 0.0_sp
    gov%slow_streak = 0
    gov%fast_streak = 0
    gov%cooldown = 4
    gov%frames_seen = 0
    select case (gov%mode)
    case (QUALITY_LOW);   gov%tier = TIER_POTATO
    case (QUALITY_MED);   gov%tier = TIER_BALANCED
    case (QUALITY_HIGH);  gov%tier = TIER_HIGH
    case (QUALITY_ULTRA); gov%tier = TIER_ULTRA
    case default
      gov%tier = merge(TIER_POTATO, TIER_HIGH, gov%is_ssh)
    end select
  end subroutine perf_gov_set_mode

  !> Feed one measured frame render+encode time (ms) into the adaptive governor.
  !> In QUALITY_AUTO mode, smoothly steps down under sustained overload so potato
  !> CPUs stay fluid, and promotes to TIER_ULTRA on fast multi-core / GPU rigs.
  pure subroutine perf_gov_update(gov, frame_ms, tier_changed)
    type(perf_gov_t), intent(inout) :: gov
    real(sp), intent(in) :: frame_ms
    logical, intent(out) :: tier_changed
    real(sp) :: ms, max_t
    integer :: old_tier, max_tier

    tier_changed = .false.
    if (.not. ieee_is_finite(frame_ms)) return
    ms = max(0.1_sp, min(10000.0_sp, frame_ms))
    gov%frames_seen = gov%frames_seen + 1
    if (gov%frames_seen == 1) then
      gov%ema_ms = ms
    else
      gov%ema_ms = 0.78_sp * gov%ema_ms + 0.22_sp * ms
    end if
    if (gov%mode /= QUALITY_AUTO) return

    if (gov%cooldown > 0) then
      gov%cooldown = gov%cooldown - 1
      return
    end if

    old_tier = gov%tier
    max_tier = merge(TIER_BALANCED, TIER_ULTRA, gov%is_ssh)
    max_t = max(55.0_sp, gov%budget_ms)

    if (gov%ema_ms > 1.45_sp * max_t) then
      gov%slow_streak = gov%slow_streak + 1
      gov%fast_streak = 0
      if (gov%slow_streak >= 8 .and. gov%tier > TIER_MIN) then
        gov%tier = gov%tier - 1
        gov%slow_streak = 0
        gov%cooldown = 14
      end if
    else if (gov%ema_ms < 0.45_sp * max_t) then
      gov%fast_streak = gov%fast_streak + 1
      gov%slow_streak = 0
      if (gov%fast_streak >= 20 .and. gov%tier < max_tier) then
        gov%tier = gov%tier + 1
        gov%fast_streak = 0
        gov%cooldown = 18
      end if
    else
      gov%slow_streak = max(0, gov%slow_streak - 1)
      gov%fast_streak = max(0, gov%fast_streak - 1)
    end if
    tier_changed = (gov%tier /= old_tier)
  end subroutine perf_gov_update

  pure real(sp) function perf_tier_scale(tier) result(sc)
    integer, intent(in) :: tier
    select case (max(TIER_MIN, min(TIER_ULTRA, tier)))
    case (TIER_MIN);      sc = 0.36_sp
    case (TIER_POTATO);   sc = 0.52_sp
    case (TIER_BALANCED); sc = 0.74_sp
    case (TIER_HIGH);     sc = 1.00_sp
    case default;         sc = 1.00_sp
    end select
  end function perf_tier_scale

  pure integer function perf_tier_sixel_colors(tier) result(nc)
    integer, intent(in) :: tier
    select case (max(TIER_MIN, min(TIER_ULTRA, tier)))
    case (TIER_MIN);      nc = 48
    case (TIER_POTATO);   nc = 64
    case (TIER_BALANCED); nc = 96
    case (TIER_HIGH);     nc = 128
    case default;         nc = 192
    end select
  end function perf_tier_sixel_colors

  pure logical function perf_tier_bloom_ok(tier) result(ok)
    integer, intent(in) :: tier
    ok = (tier >= TIER_BALANCED)
  end function perf_tier_bloom_ok

  pure integer function perf_tier_bh_steps(tier) result(ns)
    integer, intent(in) :: tier
    select case (max(TIER_MIN, min(TIER_ULTRA, tier)))
    case (TIER_MIN);      ns = 32
    case (TIER_POTATO);   ns = 44
    case (TIER_BALANCED); ns = 56
    case (TIER_HIGH);     ns = 72
    case default;         ns = 96
    end select
  end function perf_tier_bh_steps

  pure integer function perf_tier_sky_steps(tier) result(ns)
    integer, intent(in) :: tier
    select case (max(TIER_MIN, min(TIER_ULTRA, tier)))
    case (TIER_MIN);      ns = 18
    case (TIER_POTATO);   ns = 24
    case (TIER_BALANCED); ns = 30
    case (TIER_HIGH);     ns = 36
    case default;         ns = 48
    end select
  end function perf_tier_sky_steps

  pure integer function perf_tier_grid3d_n(tier, is_small) result(n3)
    integer, intent(in) :: tier
    logical, intent(in) :: is_small
    if (is_small) then
      n3 = 20
      return
    end if
    select case (max(TIER_MIN, min(TIER_ULTRA, tier)))
    case (TIER_MIN);      n3 = 16
    case (TIER_POTATO);   n3 = 20
    case (TIER_BALANCED); n3 = 24
    case (TIER_HIGH);     n3 = 28
    case default;         n3 = 36
    end select
  end function perf_tier_grid3d_n

  pure subroutine perf_tier_gs_dims(tier, base_w, base_h, gx, gy, warmup)
    integer, intent(in) :: tier, base_w, base_h
    integer, intent(out) :: gx, gy, warmup
    select case (max(TIER_MIN, min(TIER_ULTRA, tier)))
    case (TIER_MIN)
      gx = min(96,  max(64, base_w));  gy = min(60,  max(40, base_h)); warmup = 380
    case (TIER_POTATO)
      gx = min(128, max(72, base_w));  gy = min(80,  max(48, base_h)); warmup = 520
    case (TIER_BALANCED)
      gx = min(160, max(88, base_w));  gy = min(100, max(56, base_h)); warmup = 740
    case (TIER_HIGH)
      gx = min(192, max(96, base_w));  gy = min(120, max(64, base_h)); warmup = 920
    case default
      gx = min(256, max(128, base_w)); gy = min(160, max(80, base_h)); warmup = 1080
    end select
  end subroutine perf_tier_gs_dims

  !> Compute output pixel buffer dimensions (px_w, px_h) for a terminal window
  !> pixel size (win_pw, win_ph), graphics protocol (4=Sixel, 5=Kitty), and tier.
  pure subroutine perf_resolve_canvas(tier, is_sixel, win_pw, win_ph, is_ssh, px_w, px_h)
    integer, intent(in) :: tier, win_pw, win_ph
    logical, intent(in) :: is_sixel, is_ssh
    integer, intent(out) :: px_w, px_h
    integer :: max_w, max_h, w_use, h_use, t

    t = max(TIER_MIN, min(TIER_ULTRA, tier))
    w_use = max(160, min(3840, win_pw))
    h_use = max(96,  min(2160, win_ph))

    if (is_sixel) then
      ! DEC Sixel renders 1:1 physical pixels at top-left (0,0) with no terminal scaling.
      ! Always fill the full window pixel area so adaptive quality changes NEVER shrink
      ! the image into the top-left corner or leave ghost frames behind. Quality tiers
      ! adapt internal raymarch resolution (rw, rh), RK4 steps, bloom, and Sixel colors.
      max_w = merge(960, 1920, is_ssh)
      max_h = merge(540, 1068, is_ssh)
      px_w = max(240, min(max_w, w_use - 4))
      px_h = max(144, min(max_h, ((max(144, h_use - 20)) / 6) * 6))
      px_h = max(144, (px_h / 6) * 6)
    else
      ! Kitty GPU-scales the texture cleanly to terminal cell geometry, so scaling
      ! internal pixel resolution down on potatoes or up to 4K on rigs stays crisp.
      select case (t)
      case (TIER_MIN);      max_w = 480;  max_h = 270
      case (TIER_POTATO);   max_w = 640;  max_h = 360
      case (TIER_BALANCED); max_w = 960;  max_h = 540
      case (TIER_HIGH);     max_w = 1600; max_h = 900
      case default;         max_w = 3840; max_h = 2160
      end select
      if (is_ssh) then
        max_w = min(max_w, 960); max_h = min(max_h, 540)
      end if
      px_w = max(240, min(max_w, w_use))
      px_h = max(144, min(max_h, h_use))
    end if
  end subroutine perf_resolve_canvas

  !> Compute internal render dimensions (rw, rh) for expensive raymarch / globe
  !> worlds given the active quality tier and output canvas (px_w, px_h).
  !> kind_tag: 1=Earth globe, 2=3D volume (3D LBM/Euler3D/MHD3D), 3=Black Hole.
  pure subroutine perf_act_render_dims(tier, kind_tag, px_w, px_h, rw, rh)
    integer, intent(in) :: tier, kind_tag, px_w, px_h
    integer, intent(out) :: rw, rh
    integer :: cap_w, cap_h, t
    real(dp) :: sc

    t = max(TIER_MIN, min(TIER_ULTRA, tier))
    select case (kind_tag)
    case (1)  ! Earth globe / satellite map
      select case (t)
      case (TIER_MIN);      cap_w = 360;  cap_h = 216
      case (TIER_POTATO);   cap_w = 512;  cap_h = 320
      case (TIER_BALANCED); cap_w = 768;  cap_h = 480
      case (TIER_HIGH);     cap_w = 1024; cap_h = 640
      case default;         cap_w = 1440; cap_h = 810
      end select
    case (2)  ! 3D volumetric raymarchers
      select case (t)
      case (TIER_MIN);      cap_w = 240;  cap_h = 150
      case (TIER_POTATO);   cap_w = 360;  cap_h = 225
      case (TIER_BALANCED); cap_w = 480;  cap_h = 300
      case (TIER_HIGH);     cap_w = 576;  cap_h = 360
      case default;         cap_w = 896;  cap_h = 540
      end select
    case (4)  ! Volumetric Cloud Watching Sky (soft volumetric clouds upscale cleanly)
      select case (t)
      case (TIER_MIN);      cap_w = 192;  cap_h = 112
      case (TIER_POTATO);   cap_w = 288;  cap_h = 168
      case (TIER_BALANCED); cap_w = 384;  cap_h = 224
      case (TIER_HIGH);     cap_w = 512;  cap_h = 288
      case default;         cap_w = 960;  cap_h = 540
      end select
    case default  ! Relativistic Schwarzschild Black Hole
      select case (t)
      case (TIER_MIN);      cap_w = 240;  cap_h = 144
      case (TIER_POTATO);   cap_w = 340;  cap_h = 204
      case (TIER_BALANCED); cap_w = 460;  cap_h = 276
      case (TIER_HIGH);     cap_w = 560;  cap_h = 336
      case default;         cap_w = 960;  cap_h = 540
      end select
    end select

    if (px_w <= cap_w .and. px_h <= cap_h) then
      rw = max(16, px_w)
      rh = max(16, px_h)
    else
      sc = min(real(cap_w, dp) / real(max(1, px_w), dp), &
               real(cap_h, dp) / real(max(1, px_h), dp))
      rw = max(16, min(px_w, nint(real(px_w, dp) * sc)))
      rh = max(16, min(px_h, nint(real(px_h, dp) * sc)))
    end if
  end subroutine perf_act_render_dims

end module swirltran_perf
