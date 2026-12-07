!> Wave 9 QoL scale presets and CRT phosphor art-mode exhibit playlist.
!>
!> Terminal-free pure standard Fortran 2018 helper module:
!>   - Resolves --scale small|medium|large|auto into validated (nx, ny)
!>     dimensions (with even ny) for both visual demos and benchmark runs.
!>   - Defines the curated 6-act real-physics playlist and smooth phosphor
!>     fade envelope for --art (CRT gallery / screensaver mode).
module swirltran_modes
  use swirltran_kinds, only: sp
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_palette, only: THEME_AMBER, THEME_GREEN, THEME_THERMAL, &
       THEME_ICE, THEME_ANOMALY
  implicit none
  private

  public :: ART_NUM_ACTS
  public :: ART_ACT_SMOKE, ART_ACT_THERMAL, ART_ACT_CLOUDS, &
            ART_ACT_KARMAN, ART_ACT_CYCLONE
  public :: art_act_t
  public :: scale_resolve_dims, art_get_act, art_fade_envelope

  integer, parameter :: ART_NUM_ACTS    = 6
  integer, parameter :: ART_ACT_SMOKE   = 1
  integer, parameter :: ART_ACT_THERMAL = 2
  integer, parameter :: ART_ACT_CLOUDS  = 3
  integer, parameter :: ART_ACT_KARMAN  = 4
  integer, parameter :: ART_ACT_CYCLONE = 5

  type :: art_act_t
    integer :: solver_kind = ART_ACT_SMOKE
    integer :: theme_id = THEME_AMBER
    integer :: warmup_steps = 40
    character(len=40) :: label = ''
  end type art_act_t

contains

  !> Resolve --scale small|medium|large|auto into validated (nx, ny) with even ny.
  pure subroutine scale_resolve_dims(scale_name, is_bench, env_cols, env_rows, &
       env_found, nx, ny, st)
    character(len=*), intent(in) :: scale_name
    logical, intent(in) :: is_bench, env_found
    integer, intent(in) :: env_cols, env_rows
    integer, intent(out) :: nx, ny
    type(status_t), intent(out) :: st
    integer :: w_fit, h_fit

    st = status_ok()
    nx = 160
    ny = 96

    select case (trim(scale_name))
    case ('small', 's')
      if (is_bench) then
        nx = 160; ny = 96
      else
        nx = 80; ny = 48
      end if
    case ('medium', 'm')
      if (is_bench) then
        nx = 256; ny = 256
      else
        nx = 160; ny = 96
      end if
    case ('large', 'l')
      if (is_bench) then
        nx = 512; ny = 512
      else
        nx = 240; ny = 120
      end if
    case ('auto')
      if (is_bench) then
        nx = 256; ny = 256
      else if (env_found .and. env_cols >= 32 .and. env_rows >= 14) then
        w_fit = max(32, min(320, env_cols))
        h_fit = max(24, min(192, 2 * max(12, env_rows - 2)))
        if (mod(w_fit, 2) /= 0) w_fit = w_fit - 1
        if (mod(h_fit, 2) /= 0) h_fit = h_fit - 1
        nx = w_fit
        ny = h_fit
      else
        nx = 160; ny = 96
      end if
    case default
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown --scale: ' // trim(scale_name) // ' (valid: small, medium, large, auto)')
    end select
  end subroutine scale_resolve_dims

  !> Return metadata for exhibit act idx (1..ART_NUM_ACTS, wraps cleanly).
  pure function art_get_act(idx) result(act)
    integer, intent(in) :: idx
    type(art_act_t) :: act
    integer :: k

    k = modulo(idx - 1, ART_NUM_ACTS) + 1
    select case (k)
    case (1)
      act%solver_kind = ART_ACT_SMOKE
      act%theme_id = THEME_AMBER
      act%warmup_steps = 50
      act%label = 'I. P3 Amber Turbulent Plume'
    case (2)
      act%solver_kind = ART_ACT_THERMAL
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 80
      act%label = 'II. Rayleigh-Benard Thermals'
    case (3)
      act%solver_kind = ART_ACT_CLOUDS
      act%theme_id = THEME_ICE
      act%warmup_steps = 90
      act%label = 'III. Cumulus Cloud Towers'
    case (4)
      act%solver_kind = ART_ACT_KARMAN
      act%theme_id = THEME_AMBER
      act%warmup_steps = 160
      act%label = 'IV. von Karman Vortex Street'
    case (5)
      act%solver_kind = ART_ACT_CYCLONE
      act%theme_id = THEME_ANOMALY
      act%warmup_steps = 40
      act%label = 'V. Beta-Plane Rossby Vortices'
    case default
      act%solver_kind = ART_ACT_SMOKE
      act%theme_id = THEME_GREEN
      act%warmup_steps = 50
      act%label = 'VI. P1 Classic Green Plume'
    end select
  end function art_get_act

  !> Smooth CRT phosphor fade-in / fade-out gain in [0, 1] for art transitions.
  pure function art_fade_envelope(frame_in_act, act_frames) result(gain)
    integer, intent(in) :: frame_in_act, act_frames
    real(sp) :: gain
    integer :: fade_n, rem

    if (act_frames <= 6) then
      gain = 1.0_sp
      return
    end if
    fade_n = min(8, act_frames / 4)
    if (frame_in_act <= fade_n) then
      gain = real(frame_in_act, sp) / real(fade_n, sp)
    else
      rem = act_frames - frame_in_act
      if (rem < fade_n) then
        gain = real(max(0, rem), sp) / real(fade_n, sp)
      else
        gain = 1.0_sp
      end if
    end if
  end function art_fade_envelope

end module swirltran_modes
