!> Wave 9/11/13 QoL scale presets and museum-grade CRT phosphor art exhibition.
!>
!> Terminal-free pure standard Fortran 2018 helper module:
!>   - Resolves --scale small|medium|large|auto into validated (nx, ny)
!>     dimensions (with even ny) for both visual demos and benchmark runs.
!>   - Defines the curated 8-act real-physics playlist (all verified solvers:
!>     MAC smoke, Kelvin-Helmholtz billows, cumulus clouds, Rayleigh-Benard
!>     convection, Fujiwhara twin-cyclone merger, von Karman vortex street,
!>     Rossby beta-plane vorticity, and P39 long-persistence LBM D2Q9+D2Q5),
!>     whisper-quiet museum equation placards, smoothstep CRT fade envelope
!>     with dark phosphor breath between acts, and deterministic per-cycle
!>     seed progression.
module swirltran_modes
  use swirltran_kinds, only: sp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_palette, only: THEME_AMBER, THEME_P31, THEME_P39, THEME_THERMAL, &
       THEME_ICE, THEME_ANOMALY
  implicit none
  private

  public :: ART_NUM_ACTS
  public :: ART_ACT_SMOKE, ART_ACT_KH, ART_ACT_CLOUDS, ART_ACT_RT, &
            ART_ACT_THERMAL, ART_ACT_FUJIWHARA, ART_ACT_KARMAN, &
            ART_ACT_CYCLONE, ART_ACT_GYRE, ART_ACT_JUPITER, ART_ACT_SWE, ART_ACT_LBM
  public :: ART_CAPTION_OFF, ART_CAPTION_PLACARD, ART_CAPTION_CONTROLS
  public :: art_act_t
  public :: scale_resolve_dims, art_get_act, art_fade_envelope
  public :: art_act_seed, art_format_placard

  integer, parameter :: ART_NUM_ACTS      = 12
  integer, parameter :: ART_ACT_SMOKE     = 1
  integer, parameter :: ART_ACT_KH        = 2
  integer, parameter :: ART_ACT_CLOUDS    = 3
  integer, parameter :: ART_ACT_RT        = 4
  integer, parameter :: ART_ACT_THERMAL   = 5
  integer, parameter :: ART_ACT_FUJIWHARA = 6
  integer, parameter :: ART_ACT_KARMAN    = 7
  integer, parameter :: ART_ACT_CYCLONE   = 8
  integer, parameter :: ART_ACT_GYRE      = 9
  integer, parameter :: ART_ACT_JUPITER   = 10
  integer, parameter :: ART_ACT_SWE       = 11
  integer, parameter :: ART_ACT_LBM       = 12

  integer, parameter :: ART_CAPTION_OFF      = 0
  integer, parameter :: ART_CAPTION_PLACARD  = 1
  integer, parameter :: ART_CAPTION_CONTROLS = 2

  type :: art_act_t
    integer :: solver_kind = ART_ACT_SMOKE
    integer :: theme_id = THEME_AMBER
    integer :: warmup_steps = 40
    character(len=44) :: label = ''
    character(len=64) :: equation = ''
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
    case ('ultra', 'u')
      if (is_bench) then
        nx = 512; ny = 512
      else
        nx = 320; ny = 192
      end if
    case ('auto')
      if (is_bench) then
        nx = 256; ny = 256
      else if (env_found .and. env_cols >= 32 .and. env_rows >= 14) then
        w_fit = max(32, min(640, env_cols))
        h_fit = max(24, min(384, 2 * max(12, env_rows - 2)))
        if (mod(w_fit, 2) /= 0) w_fit = w_fit - 1
        if (mod(h_fit, 2) /= 0) h_fit = h_fit - 1
        nx = w_fit
        ny = h_fit
      else
        nx = 160; ny = 96
      end if
    case default
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown --scale: ' // trim(scale_name) // ' (valid: small, medium, large, ultra, auto)')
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
      act%label = 'I. P3 Amber Plume'
      act%equation = 'Du/Dt = -grad p + nu lap u  |  Fortran 2018'
    case (2)
      act%solver_kind = ART_ACT_KH
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 110
      act%label = 'II. Kelvin-Helmholtz Billows (1868)'
      act%equation = 'Ri = 0.04 < 1/4 (Miles-Howard)  |  OKLab Thermal'
    case (3)
      act%solver_kind = ART_ACT_CLOUDS
      act%theme_id = THEME_ICE
      act%warmup_steps = 90
      act%label = 'III. Cumulus Towers'
      act%equation = 'Bolton (1980) + Kessler Rain  |  Ice'
    case (4)
      act%solver_kind = ART_ACT_RT
      act%theme_id = THEME_P31
      act%warmup_steps = 95
      act%label = 'IV. Rayleigh-Taylor Plumes (1883)'
      act%equation = 'sigma = sqrt(At g k + nu^2 k^4) - nu k^2  |  P31'
    case (5)
      act%solver_kind = ART_ACT_THERMAL
      act%theme_id = THEME_AMBER
      act%warmup_steps = 80
      act%label = 'V. Rayleigh-Benard (1900)'
      act%equation = 'Ra = 1.2e5, Pr = 0.7  |  P3 Amber'
    case (6)
      act%solver_kind = ART_ACT_FUJIWHARA
      act%theme_id = THEME_P31
      act%warmup_steps = 35
      act%label = 'VI. Fujiwhara Cyclone Merger (1921)'
      act%equation = 'd/R0 = 2.5 < 3.3  |  P31 Phosphor'
    case (7)
      act%solver_kind = ART_ACT_KARMAN
      act%theme_id = THEME_AMBER
      act%warmup_steps = 160
      act%label = 'VII. von Karman Street (1911)'
      act%equation = 'Re = 100, St = 0.17  |  P3 Amber'
    case (8)
      act%solver_kind = ART_ACT_CYCLONE
      act%theme_id = THEME_ANOMALY
      act%warmup_steps = 40
      act%label = 'VIII. Rossby Beta-Plane (1939)'
      act%equation = 'dq/dt + J(psi,q) = 0  |  Anomaly'
    case (9)
      act%solver_kind = ART_ACT_GYRE
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 85
      act%label = 'IX. Gulf Stream Double-Gyre (1948)'
      act%equation = 'r lap psi + beta psi_x = curl tau  |  Thermal'
    case (10)
      act%solver_kind = ART_ACT_JUPITER
      act%theme_id = THEME_AMBER
      act%warmup_steps = 45
      act%label = 'X. Jupiter Zonal Jets (1975)'
      act%equation = 'k_beta = sqrt(beta / 2U)  |  P3 Amber'
    case (11)
      act%solver_kind = ART_ACT_SWE
      act%theme_id = THEME_ICE
      act%warmup_steps = 25
      act%label = 'XI. Rotating Shallow Water (1938)'
      act%equation = 'omega^2 = f^2 + g H k^2 (Sadourny)  |  Ice'
    case default
      act%solver_kind = ART_ACT_LBM
      act%theme_id = THEME_P39
      act%warmup_steps = 45
      act%label = 'XII. Lattice Boltzmann D2Q9'
      act%equation = 'f_i(x+c_i,t+1) = f_i + Omega_i  |  P39 Radar'
    end select
  end function art_get_act

  !> Deterministic per-cycle seed so long museum runs never repeat identical eddies.
  pure function art_act_seed(act_idx) result(seed)
    integer, intent(in) :: act_idx
    integer(i64) :: seed
    integer :: cyc, k

    cyc = max(0, (act_idx - 1) / ART_NUM_ACTS)
    k = modulo(act_idx - 1, ART_NUM_ACTS) + 1
    seed = 42_i64 + int(cyc, i64) * 101_i64 + int(k, i64) * 17_i64
  end function art_act_seed

  !> Smooth analog S-curve (3u^2 - 2u^3) CRT fade envelope in [0, 1] with a short
  !> dark phosphor breath at the tail of each act before switching themes.
  pure function art_fade_envelope(frame_in_act, act_frames) result(gain)
    integer, intent(in) :: frame_in_act, act_frames
    real(sp) :: gain
    integer :: breath_n, active_n, fade_n, rem
    real(sp) :: u

    if (frame_in_act <= 0) then
      gain = 0.0_sp
      return
    end if
    if (act_frames <= 6) then
      gain = 1.0_sp
      return
    end if
    breath_n = max(1, min(6, act_frames / 16))
    active_n = act_frames - breath_n
    if (frame_in_act > active_n) then
      gain = 0.0_sp
      return
    end if
    fade_n = max(2, min(14, active_n / 4))
    if (frame_in_act <= fade_n) then
      u = real(frame_in_act, sp) / real(fade_n, sp)
      gain = u * u * (3.0_sp - 2.0_sp * u)
    else
      rem = active_n - frame_in_act
      if (rem < fade_n) then
        u = real(max(0, rem), sp) / real(fade_n, sp)
        gain = u * u * (3.0_sp - 2.0_sp * u)
      else
        gain = 1.0_sp
      end if
    end if
  end function art_fade_envelope

  !> Format restrained bottom strip for museum placard, controls, or pure full-bleed.
  pure function art_format_placard(act, theme_name, caption_mode) result(line)
    type(art_act_t), intent(in) :: act
    character(len=*), intent(in) :: theme_name
    integer, intent(in) :: caption_mode
    character(len=180) :: line

    select case (caption_mode)
    case (ART_CAPTION_PLACARD)
      line = ' ' // trim(act%label) // '  |  ' // trim(act%equation)
    case (ART_CAPTION_CONTROLS)
      line = ' ' // trim(act%label) // ' [' // trim(theme_name) // &
           ']  1-9/0/-/=:act n:next m:view o:drifters t:theme v:pulse s:snap h/?:help q:quit'
    case default
      line = ''
    end select
  end function art_format_placard

end module swirltran_modes
