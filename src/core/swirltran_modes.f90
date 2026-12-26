!> Wave 9/11/13/22 QoL scale presets and museum-grade CRT phosphor art exhibition.
!>
!> Terminal-free pure standard Fortran 2018 helper module:
!>   - Resolves --scale small|medium|large|ultra|auto into validated (nx, ny)
!>     dimensions (with even ny) for both visual demos and benchmark runs.
!>   - Defines the curated 18-act real-physics playlist (all verified solvers:
!>     MAC smoke, Kelvin-Helmholtz billows, cumulus clouds, Rayleigh-Taylor,
!>     Rayleigh-Benard convection, Fujiwhara twin-cyclone merger, von Karman
!>     vortex street, Rossby beta-plane vorticity, Gulf Stream double-gyre,
!>     Jupiter zonal jets & Great Red Spot, rotating shallow water, P39
!>     long-persistence LBM D2Q9+D2Q5, Cahn-Hilliard thermal Lava Lamp,
!>     3D D3Q19 colliding vortex rings with volumetric raymarching,
!>     2D compressible Euler Mach-3 bow shock with optical Schlieren,
!>     2.5D Flux-CT Magnetohydrodynamics Orszag-Tang turbulence,
!>     2-Layer Baroclinic Earth cyclogenesis, and 3D Euler Sedov-Taylor blast),
!>     whisper-quiet museum equation placards, smoothstep CRT fade envelope with
!>     dark phosphor breath between acts, and deterministic per-cycle seed
!>     progression.
module swirltran_modes
  use swirltran_kinds, only: sp, dp, i64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_palette, only: THEME_AMBER, THEME_P31, THEME_P39, THEME_THERMAL, &
       THEME_ICE, THEME_ANOMALY
  implicit none
  private

  public :: ART_NUM_ACTS
  public :: ART_ACT_SMOKE, ART_ACT_KH, ART_ACT_CLOUDS, ART_ACT_RT, &
            ART_ACT_THERMAL, ART_ACT_FUJIWHARA, ART_ACT_KARMAN, &
            ART_ACT_CYCLONE, ART_ACT_GYRE, ART_ACT_JUPITER, ART_ACT_SWE, &
            ART_ACT_LBM, ART_ACT_LAVA, ART_ACT_VORTEX3D, ART_ACT_EULER, ART_ACT_MHD, &
            ART_ACT_BAROCLINIC, ART_ACT_EULER3D, ART_ACT_EARTH_BLUE, &
            ART_ACT_EARTH_EQUAL, ART_ACT_MHD3D, ART_ACT_EARTH_AURORA, &
            ART_ACT_RUNUP, ART_ACT_EARTH_STORM, ART_ACT_GRAYSCOTT, ART_ACT_BLACKHOLE, &
            ART_ACT_SKY, ART_ACT_NIGHTSKY, ART_ACT_OCEAN
  public :: VIBE_MOOD_ALL, VIBE_MOOD_EARTH, VIBE_MOOD_COSMOS, VIBE_MOOD_CALM, VIBE_NUM_MOODS
  public :: ART_CAPTION_OFF, ART_CAPTION_PLACARD, ART_CAPTION_CONTROLS
  public :: art_act_t, activity_tracker_t
  public :: scale_resolve_dims, art_get_act, art_find_act_by_slug
  public :: art_act_frames, art_early_fade_frames, art_vibe_deck, art_vibe_deck_mood
  public :: vibe_mood_from_name, vibe_mood_name
  public :: art_fade_envelope, art_act_seed, art_format_placard
  public :: activity_reset, activity_update

  integer, parameter :: ART_NUM_ACTS         = 29
  integer, parameter :: ART_ACT_SMOKE        = 1
  integer, parameter :: ART_ACT_KH           = 2
  integer, parameter :: ART_ACT_CLOUDS       = 3
  integer, parameter :: ART_ACT_RT           = 4
  integer, parameter :: ART_ACT_THERMAL      = 5
  integer, parameter :: ART_ACT_FUJIWHARA    = 6
  integer, parameter :: ART_ACT_KARMAN       = 7
  integer, parameter :: ART_ACT_CYCLONE      = 8
  integer, parameter :: ART_ACT_GYRE         = 9
  integer, parameter :: ART_ACT_JUPITER      = 10
  integer, parameter :: ART_ACT_SWE          = 11
  integer, parameter :: ART_ACT_LBM          = 12
  integer, parameter :: ART_ACT_LAVA         = 13
  integer, parameter :: ART_ACT_VORTEX3D     = 14
  integer, parameter :: ART_ACT_EULER        = 15
  integer, parameter :: ART_ACT_MHD          = 16
  integer, parameter :: ART_ACT_BAROCLINIC   = 17
  integer, parameter :: ART_ACT_EULER3D      = 18
  integer, parameter :: ART_ACT_EARTH_BLUE   = 19
  integer, parameter :: ART_ACT_EARTH_EQUAL  = 20
  integer, parameter :: ART_ACT_MHD3D        = 21
  integer, parameter :: ART_ACT_EARTH_AURORA = 22
  integer, parameter :: ART_ACT_RUNUP        = 23
  integer, parameter :: ART_ACT_EARTH_STORM  = 24
  integer, parameter :: ART_ACT_GRAYSCOTT    = 25
  integer, parameter :: ART_ACT_BLACKHOLE    = 26
  integer, parameter :: ART_ACT_SKY          = 27
  integer, parameter :: ART_ACT_NIGHTSKY     = 28
  integer, parameter :: ART_ACT_OCEAN        = 29

  integer, parameter :: VIBE_MOOD_ALL    = 1
  integer, parameter :: VIBE_MOOD_EARTH  = 2
  integer, parameter :: VIBE_MOOD_COSMOS = 3
  integer, parameter :: VIBE_MOOD_CALM   = 4
  integer, parameter :: VIBE_NUM_MOODS   = 4

  integer, parameter :: ART_CAPTION_OFF      = 0
  integer, parameter :: ART_CAPTION_PLACARD  = 1
  integer, parameter :: ART_CAPTION_CONTROLS = 2

  type :: art_act_t
    integer :: solver_kind = ART_ACT_SMOKE
    integer :: theme_id = THEME_AMBER
    integer :: warmup_steps = 40
    integer :: ideal_sec = 14
    logical :: is_transient = .false.
    character(len=16) :: slug = ''
    character(len=16) :: category = ''
    character(len=44) :: label = ''
    character(len=64) :: equation = ''
  end type art_act_t

  !> Pure-Fortran physics activity tracker for adaptive transient lifecycle pacing.
  !> Monitors smoothed physical energy (KE, enstrophy, or mixing progress) so
  !> transient flows (RT, KH, Fujiwhara, SWE) smoothly transition or re-seed
  !> once post-climax quiescence is reached, while driven flows run indefinitely.
  type :: activity_tracker_t
    integer :: frames_seen = 0
    integer :: quiet_streak = 0
    real(dp) :: peak_energy = 0.0_dp
    real(dp) :: ema_energy = 0.0_dp
  end type activity_tracker_t

contains

  !> Resolve --scale small|medium|large|ultra|auto into validated (nx, ny) with even ny.
  pure subroutine scale_resolve_dims(scale_name, is_bench, env_cols, env_rows, &
       env_found, nx, ny, st)
    character(len=*), intent(in) :: scale_name
    logical, intent(in) :: is_bench, env_found
    integer, intent(in) :: env_cols, env_rows
    integer, intent(out) :: nx, ny
    type(status_t), intent(out) :: st
    integer :: w_fit, h_fit, i, ic
    character(len=32) :: low

    st = status_ok()
    nx = 160
    ny = 96

    low = ''
    do i = 1, min(len_trim(scale_name), len(low))
      ic = iachar(scale_name(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else if (ic >= 32 .and. ic <= 126) then
        low(i:i) = scale_name(i:i)
      else
        low(i:i) = '?'
      end if
    end do

    select case (trim(low))
    case ('tiny', 'micro', 'potato', 'xs')
      if (is_bench) then
        nx = 128; ny = 128
      else
        nx = 64; ny = 36
      end if
    case ('retro', 'crt')
      nx = 160; ny = 96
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
    case ('720p', 'hd')
      nx = 1280; ny = 720
    case ('1080p', 'fhd', 'fullhd')
      nx = 1920; ny = 1080
    case ('1440p', 'qhd', '2k')
      nx = 2560; ny = 1440
    case ('4k', '2160p', 'uhd')
      nx = 3840; ny = 2160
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
           'Unknown --scale: ' // trim(low) // &
           ' (valid: tiny, retro, small, medium, large, ultra, 720p, 1080p, 1440p, 4k, auto)')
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
      act%ideal_sec = 16
      act%is_transient = .false.
      act%slug = 'smoke'
      act%category = 'CFD'
      act%label = 'I. P3 Amber Plume'
      act%equation = 'Du/Dt = -grad p + nu lap u  |  Exact DCT-II MAC'
    case (2)
      act%solver_kind = ART_ACT_KH
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 110
      act%ideal_sec = 11
      act%is_transient = .true.
      act%slug = 'kh'
      act%category = 'Shear'
      act%label = 'II. Kelvin-Helmholtz Billows (1868)'
      act%equation = 'Ri = 0.04 < 1/4 (Miles-Howard)  |  OKLab Thermal'
    case (3)
      act%solver_kind = ART_ACT_CLOUDS
      act%theme_id = THEME_ICE
      act%warmup_steps = 90
      act%ideal_sec = 16
      act%is_transient = .false.
      act%slug = 'clouds'
      act%category = 'Weather'
      act%label = 'III. Cumulus Towers'
      act%equation = 'Bolton (1980) + Kessler Rain  |  Ice'
    case (4)
      act%solver_kind = ART_ACT_RT
      act%theme_id = THEME_P31
      act%warmup_steps = 95
      act%ideal_sec = 10
      act%is_transient = .true.
      act%slug = 'rt'
      act%category = 'Instability'
      act%label = 'IV. Rayleigh-Taylor Plumes (1883)'
      act%equation = 'sigma = sqrt(At g k + nu^2 k^4) - nu k^2  |  P31'
    case (5)
      act%solver_kind = ART_ACT_THERMAL
      act%theme_id = THEME_AMBER
      act%warmup_steps = 80
      act%ideal_sec = 16
      act%is_transient = .false.
      act%slug = 'thermal'
      act%category = 'Convection'
      act%label = 'V. Rayleigh-Benard (1900)'
      act%equation = 'Ra = 1.2e5, Pr = 0.7  |  P3 Amber'
    case (6)
      act%solver_kind = ART_ACT_FUJIWHARA
      act%theme_id = THEME_P31
      act%warmup_steps = 35
      act%ideal_sec = 12
      act%is_transient = .true.
      act%slug = 'fujiwhara'
      act%category = 'Vortex'
      act%label = 'VI. Fujiwhara Cyclone Merger (1921)'
      act%equation = 'd/R0 = 2.5 < 3.3  |  P31 Phosphor'
    case (7)
      act%solver_kind = ART_ACT_KARMAN
      act%theme_id = THEME_AMBER
      act%warmup_steps = 160
      act%ideal_sec = 16
      act%is_transient = .false.
      act%slug = 'karman'
      act%category = 'Wake'
      act%label = 'VII. von Karman Street (1911)'
      act%equation = 'Re = 100, St = 0.17  |  P3 Amber'
    case (8)
      act%solver_kind = ART_ACT_CYCLONE
      act%theme_id = THEME_ANOMALY
      act%warmup_steps = 40
      act%ideal_sec = 13
      act%is_transient = .true.
      act%slug = 'cyclone'
      act%category = 'Geophysical'
      act%label = 'VIII. Rossby Beta-Plane (1939)'
      act%equation = 'dq/dt + J(psi,q) = 0  |  Anomaly'
    case (9)
      act%solver_kind = ART_ACT_GYRE
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 85
      act%ideal_sec = 18
      act%is_transient = .false.
      act%slug = 'gyre'
      act%category = 'Ocean'
      act%label = 'IX. Gulf Stream Double-Gyre (1948)'
      act%equation = 'r lap psi + beta psi_x = curl tau  |  Thermal'
    case (10)
      act%solver_kind = ART_ACT_JUPITER
      act%theme_id = THEME_AMBER
      act%warmup_steps = 45
      act%ideal_sec = 18
      act%is_transient = .false.
      act%slug = 'jupiter'
      act%category = 'Planetary'
      act%label = 'X. Jupiter Zonal Jets (1975)'
      act%equation = 'k_beta = sqrt(beta / 2U)  |  P3 Amber'
    case (11)
      act%solver_kind = ART_ACT_SWE
      act%theme_id = THEME_ICE
      act%warmup_steps = 25
      act%ideal_sec = 11
      act%is_transient = .true.
      act%slug = 'shallow-water'
      act%category = 'Waves'
      act%label = 'XI. Rotating Shallow Water (1938)'
      act%equation = 'omega^2 = f^2 + g H k^2 (Sadourny)  |  Ice'
    case (12)
      act%solver_kind = ART_ACT_LBM
      act%theme_id = THEME_P39
      act%warmup_steps = 45
      act%ideal_sec = 16
      act%is_transient = .false.
      act%slug = 'lbm'
      act%category = 'Kinetic'
      act%label = 'XII. Lattice Boltzmann D2Q9'
      act%equation = 'f_i(x+c_i,t+1) = f_i + Omega_i  |  P39 Radar'
    case (13)
      act%solver_kind = ART_ACT_LAVA
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 30
      act%ideal_sec = 18
      act%is_transient = .false.
      act%slug = 'lava'
      act%category = 'Two-Phase'
      act%label = 'XIII. Thermal Lava Lamp'
      act%equation = 'dphi/dt + u.grad phi = M lap mu  |  Thermal'
    case (14)
      act%solver_kind = ART_ACT_VORTEX3D
      act%theme_id = THEME_ICE
      act%warmup_steps = 12
      act%ideal_sec = 18
      act%is_transient = .false.
      act%slug = '3d'
      act%category = '3D Volume'
      act%label = 'XIV. 3D Vortex Rings (D3Q19)'
      act%equation = 'f_q(x+c_q,t+1) = f_q + Omega_q  |  3D Raymarch'
    case (15)
      act%solver_kind = ART_ACT_EULER
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 40
      act%ideal_sec = 18
      act%is_transient = .false.
      act%slug = 'euler'
      act%category = 'Supersonic'
      act%label = 'XV. Mach-3 Bow Shock (Euler)'
      act%equation = 'dU/dt + div F(U) = 0  |  HLLC Schlieren'
    case (16)
      act%solver_kind = ART_ACT_MHD
      act%theme_id = THEME_ICE
      act%warmup_steps = 20
      act%ideal_sec = 18
      act%is_transient = .false.
      act%slug = 'mhd'
      act%category = 'Plasma'
      act%label = 'XVI. Orszag-Tang MHD Turbulence'
      act%equation = 'dB/dt = curl(u x B)  |  div(B) = 0 CT'
    case (17)
      act%solver_kind = ART_ACT_BAROCLINIC
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 10
      act%ideal_sec = 18
      act%is_transient = .false.
      act%slug = 'baroclinic'
      act%category = 'Planetary'
      act%label = 'XVII. 2-Layer Baroclinic Earth'
      act%equation = 'dq_k/dt + u_k.grad q_k = 0  |  2-Layer SWE'
    case (18)
      act%solver_kind = ART_ACT_EULER3D
      act%theme_id = THEME_P31
      act%warmup_steps = 12
      act%ideal_sec = 16
      act%is_transient = .false.
      act%slug = 'euler3d'
      act%category = '3D Blast'
      act%label = 'XVIII. 3D Sedov-Taylor Blast'
      act%equation = 'dU/dt + div F(U) = 0  |  3D MUSCL-HLLC'
    case (19)
      act%solver_kind = ART_ACT_EARTH_BLUE
      act%theme_id = THEME_ICE
      act%warmup_steps = 10
      act%ideal_sec = 22
      act%is_transient = .false.
      act%slug = 'earth-globe'
      act%category = 'Satellite'
      act%label = 'XIX. Blue Marble Earth & Night Lights'
      act%equation = 'NASA Blue/Black Marble  |  Open-Meteo + RK2'
    case (20)
      act%solver_kind = ART_ACT_EARTH_EQUAL
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 10
      act%ideal_sec = 20
      act%is_transient = .false.
      act%slug = 'equal-earth'
      act%category = 'Cartography'
      act%label = 'XX. Equal Earth Ertel PV & Isobars'
      act%equation = 'q = (f + zeta)/h  |  Savric 2018 Equal Earth'
    case (21)
      act%solver_kind = ART_ACT_MHD3D
      act%theme_id = THEME_P31
      act%warmup_steps = 10
      act%ideal_sec = 18
      act%is_transient = .false.
      act%slug = 'mhd3d'
      act%category = '3D Plasma'
      act%label = 'XXI. 3D Magnetic Blast (MUSCL-CT)'
      act%equation = 'dB/dt = curl(u x B), div B = 0  |  3D Flux-CT'
    case (22)
      act%solver_kind = ART_ACT_EARTH_AURORA
      act%theme_id = THEME_ICE
      act%warmup_steps = 10
      act%ideal_sec = 22
      act%is_transient = .false.
      act%slug = 'aurora'
      act%category = 'Space Wx'
      act%label = 'XXII. Aurora & VIIRS Night Earth'
      act%equation = 'NASA VIIRS Black Marble  |  Geomagnetic Oval'
    case (23)
      act%solver_kind = ART_ACT_RUNUP
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 18
      act%ideal_sec = 18
      act%is_transient = .false.
      act%slug = 'runup'
      act%category = 'Coastal'
      act%label = 'XXIII. Coastal Tsunami Run-Up'
      act%equation = 'dh/dt + div(hu) = 0  |  Audusse (2004) HLL'
    case (24)
      act%solver_kind = ART_ACT_EARTH_STORM
      act%theme_id = THEME_P31
      act%warmup_steps = 10
      act%ideal_sec = 20
      act%is_transient = .false.
      act%slug = 'katrina'
      act%category = 'Hurricane'
      act%label = 'XXIV. Hurricane Katrina (NOAA HURDAT2)'
      act%equation = 'Holland (1980) Vortex  |  150 kt / 902 hPa'
    case (25)
      act%solver_kind = ART_ACT_GRAYSCOTT
      act%theme_id = THEME_ICE
      act%warmup_steps = 140
      act%ideal_sec = 22
      act%is_transient = .false.
      act%slug = 'coral'
      act%category = 'Morphogenesis'
      act%label = 'XXV. Gray-Scott Coral Morphogenesis'
      act%equation = 'du/dt = Du lap u - u*v*v + F(1-u)  |  Pearson (1993)'
    case (26)
      act%solver_kind = ART_ACT_BLACKHOLE
      act%theme_id = THEME_THERMAL
      act%warmup_steps = 10
      act%ideal_sec = 22
      act%is_transient = .false.
      act%slug = 'blackhole'
      act%category = 'Relativity'
      act%label = 'XXVI. Relativistic Black Hole (GR)'
      act%equation = 'Schwarzschild Null Geodesics  |  Doppler Accretion Disk'
    case (27)
      act%solver_kind = ART_ACT_SKY
      act%theme_id = THEME_ICE
      act%warmup_steps = 10
      act%ideal_sec = 24
      act%is_transient = .false.
      act%slug = 'sky'
      act%category = 'Atmosphere'
      act%label = 'XXVII. Coastal Cloud Watching'
      act%equation = 'Synthetic Volumetric Cumulus  |  Rayleigh-Mie Sky'
    case (28)
      act%solver_kind = ART_ACT_NIGHTSKY
      act%theme_id = THEME_P31
      act%warmup_steps = 10
      act%ideal_sec = 24
      act%is_transient = .false.
      act%slug = 'nightsky'
      act%category = 'Atmosphere'
      act%label = 'XXVIII. Northern Lights & Milky Way'
      act%equation = '557.7/630.0 nm Aurora Curtains  |  Fjord Reflection'
    case default
      act%solver_kind = ART_ACT_OCEAN
      act%theme_id = THEME_ICE
      act%warmup_steps = 10
      act%ideal_sec = 24
      act%is_transient = .false.
      act%slug = 'ocean'
      act%category = 'Ocean'
      act%label = 'XXIX. Open-Ocean Dispersive Swell'
      act%equation = 'omega^2 = g*k Wave Spectrum  |  Fresnel & Crest SSS'
    end select
  end function art_get_act

  !> Look up 1-based studio act index by short CLI slug (returns 0 if not found).
  pure function art_find_act_by_slug(slug) result(idx)
    character(len=*), intent(in) :: slug
    integer :: idx, k, i, ic
    character(len=24) :: low
    type(art_act_t) :: act

    idx = 0
    low = ''
    do i = 1, min(len_trim(slug), len(low))
      ic = iachar(slug(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else
        low(i:i) = slug(i:i)
      end if
    end do

    if (trim(low) == 'swe') low = 'shallow-water'
    if (trim(low) == 'rayleigh-taylor') low = 'rt'
    if (trim(low) == 'lava-lamp' .or. trim(low) == 'lavalamp' .or. &
        trim(low) == 'cahn-hilliard') low = 'lava'
    if (trim(low) == 'vortex3d' .or. trim(low) == 'cube' .or. &
        trim(low) == 'd3q19') low = '3d'
    if (trim(low) == 'shock' .or. trim(low) == 'mach' .or. trim(low) == 'bow-shock' .or. &
        trim(low) == 'schlieren') low = 'euler'
    if (trim(low) == 'plasma' .or. trim(low) == 'orszag') low = 'mhd'
    if (trim(low) == 'phillips' .or. trim(low) == 'cyclogenesis' .or. &
        trim(low) == 'fronts' .or. trim(low) == '2layer') low = 'baroclinic'
    if (trim(low) == 'blast3d' .or. trim(low) == 'sedov3d' .or. &
        trim(low) == 'blast' .or. trim(low) == 'shock3d') low = 'euler3d'
    if (trim(low) == 'globe' .or. trim(low) == 'bluemarble' .or. &
        trim(low) == 'earth') low = 'earth-globe'
    if (trim(low) == 'pv' .or. trim(low) == 'eqearth') low = 'equal-earth'
    if (trim(low) == 'mhdblast3d' .or. trim(low) == 'fluxrope3d') low = 'mhd3d'
    if (trim(low) == 'aurora-earth' .or. trim(low) == 'night-earth' .or. &
        trim(low) == 'blackmarble' .or. trim(low) == 'night') low = 'aurora'
    if (trim(low) == 'shoreline' .or. trim(low) == 'coast' .or. &
        trim(low) == 'tsunami-runup') low = 'runup'
    if (trim(low) == 'hurricane' .or. trim(low) == 'hurdat' .or. &
        trim(low) == 'storm') low = 'katrina'
    if (trim(low) == 'grayscott' .or. trim(low) == 'gray-scott' .or. &
        trim(low) == 'morphogenesis' .or. trim(low) == 'reef') low = 'coral'
    if (trim(low) == 'gargantua' .or. trim(low) == 'schwarzschild' .or. &
        trim(low) == 'bh' .or. trim(low) == 'relativity') low = 'blackhole'
    if (trim(low) == 'cloudwatch' .or. trim(low) == 'cloud-watching' .or. &
        trim(low) == 'cumulus' .or. trim(low) == 'skywatch' .or. &
        trim(low) == 'cloudrace') low = 'sky'
    if (trim(low) == 'northern-lights' .or. trim(low) == 'aurorasky' .or. &
        trim(low) == 'fjord' .or. trim(low) == 'stars' .or. &
        trim(low) == 'milkyway') low = 'nightsky'
    if (trim(low) == 'waves' .or. trim(low) == 'swell' .or. &
        trim(low) == 'sea' .or. trim(low) == 'surf') low = 'ocean'

    do k = 1, ART_NUM_ACTS
      act = art_get_act(k)
      if (trim(act%slug) == trim(low)) then
        idx = k
        return
      end if
    end do
  end function art_find_act_by_slug

  !> Physics-adaptive frame budget for an exhibit act: scales each act's natural
  !> dwell time (shorter for transient climax acts, longer for self-sustaining
  !> ocean/planetary/turbulent acts) proportionally to base_sec.
  pure function art_act_frames(act, base_sec, fps) result(nframes)
    type(art_act_t), intent(in) :: act
    integer, intent(in) :: base_sec, fps
    integer :: nframes, scaled_sec

    scaled_sec = max(3, nint(real(act%ideal_sec, dp) * real(max(2, base_sec), dp) / 14.0_dp))
    nframes = max(12, max(1, fps) * scaled_sec)
  end function art_act_frames

  !> C1-smooth early transition frame target so art_fade_envelope starts tangentially
  !> from gain = 1.0 (zero jump) when a transient act finishes its climax early.
  pure function art_early_fade_frames(f_act) result(target_frames)
    integer, intent(in) :: f_act
    integer :: target_frames
    ! breath_n <= 6, fade_n <= 14 -> 22 frames guarantees rem >= fade_n at f_act.
    target_frames = max(24, f_act + 22)
  end function art_early_fade_frames

  !> Reset physics activity tracker at the start of an act or cycle.
  pure subroutine activity_reset(tr)
    type(activity_tracker_t), intent(out) :: tr
    tr%frames_seen = 0
    tr%quiet_streak = 0
    tr%peak_energy = 0.0_dp
    tr%ema_energy = 0.0_dp
  end subroutine activity_reset

  !> Update smoothed energy monitor and report whether a transient flow has
  !> reached post-climax quiescence (done_hint or sustained low energy).
  pure subroutine activity_update(tr, energy_now, min_frames, quiet_frac, &
       quiet_hold, done_hint, exhausted)
    type(activity_tracker_t), intent(inout) :: tr
    real(dp), intent(in) :: energy_now, quiet_frac
    integer, intent(in) :: min_frames, quiet_hold
    logical, intent(in) :: done_hint
    logical, intent(out) :: exhausted
    real(dp) :: e_pos

    exhausted = .false.
    tr%frames_seen = tr%frames_seen + 1
    e_pos = 0.0_dp
    if (ieee_is_finite(energy_now)) e_pos = max(0.0_dp, energy_now)

    if (tr%frames_seen == 1) then
      tr%ema_energy = e_pos
      tr%peak_energy = e_pos
    else
      tr%ema_energy = 0.85_dp * tr%ema_energy + 0.15_dp * e_pos
      if (tr%ema_energy > tr%peak_energy) tr%peak_energy = tr%ema_energy
    end if

    if (tr%frames_seen < max(1, min_frames)) return

    if (done_hint) then
      tr%quiet_streak = tr%quiet_streak + 1
    else if (tr%peak_energy > 1.0e-12_dp .and. &
             tr%ema_energy < quiet_frac * tr%peak_energy) then
      tr%quiet_streak = tr%quiet_streak + 1
    else
      tr%quiet_streak = 0
    end if

    if (tr%quiet_streak >= max(1, quiet_hold)) exhausted = .true.
  end subroutine activity_update

  !> Deterministic per-cycle seed so long museum runs never repeat identical eddies.
  pure function art_act_seed(act_idx) result(seed)
    integer, intent(in) :: act_idx
    integer(i64) :: seed
    integer :: cyc, k

    cyc = max(0, (act_idx - 1) / ART_NUM_ACTS)
    k = modulo(act_idx - 1, ART_NUM_ACTS) + 1
    seed = 42_i64 + int(cyc, i64) * 101_i64 + int(k, i64) * 17_i64
  end function art_act_seed

  !> Parse --mood all|earth|cosmos|calm (and friendly aliases) into VIBE_MOOD_*.
  pure subroutine vibe_mood_from_name(name, mood_id, st)
    character(len=*), intent(in) :: name
    integer, intent(out) :: mood_id
    type(status_t), intent(out) :: st
    character(len=24) :: low
    integer :: i, ic

    st = status_ok()
    mood_id = VIBE_MOOD_ALL
    low = ''
    do i = 1, min(len_trim(name), len(low))
      ic = iachar(name(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else
        low(i:i) = name(i:i)
      end if
    end do

    select case (trim(low))
    case ('all', 'full', 'everything', '')
      mood_id = VIBE_MOOD_ALL
    case ('earth', 'planet', 'weather', 'ocean', 'geo', 'satellite')
      mood_id = VIBE_MOOD_EARTH
    case ('cosmos', 'space', 'plasma', '3d', 'shock', 'astro')
      mood_id = VIBE_MOOD_COSMOS
    case ('calm', 'chill', 'fluid', 'zen', 'ambient', 'lounge', 'soft')
      mood_id = VIBE_MOOD_CALM
    case default
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown --mood: ' // trim(low) // ' (valid: all, earth, cosmos, calm)')
    end select
  end subroutine vibe_mood_from_name

  !> Canonical lowercase name for VIBE_MOOD_*.
  pure function vibe_mood_name(mood_id) result(name)
    integer, intent(in) :: mood_id
    character(len=8) :: name

    select case (mood_id)
    case (VIBE_MOOD_EARTH);  name = 'earth'
    case (VIBE_MOOD_COSMOS); name = 'cosmos'
    case (VIBE_MOOD_CALM);   name = 'calm'
    case default;            name = 'all'
    end select
  end function vibe_mood_name

  !> Deterministic non-repeating Fisher-Yates deck for a curated vibe mood playlist.
  !> Fills deck(1:deck_n) with distinct act indices, opens Cycle 1 on a mood hero,
  !> and guarantees deck(1) /= prev_last across cycle boundaries.
  pure subroutine art_vibe_deck_mood(mood_id, cycle_num, seed_in, deck, deck_n, prev_last)
    integer, intent(in) :: mood_id, cycle_num
    integer(i64), intent(in) :: seed_in
    integer, intent(out) :: deck(ART_NUM_ACTS), deck_n
    integer, intent(in), optional :: prev_last
    integer, parameter :: HERO_ALL(13) = [ &
         ART_ACT_SKY, ART_ACT_NIGHTSKY, ART_ACT_OCEAN, ART_ACT_BLACKHOLE, ART_ACT_EARTH_BLUE, &
         ART_ACT_EARTH_AURORA, ART_ACT_GRAYSCOTT, ART_ACT_EARTH_EQUAL, ART_ACT_BAROCLINIC, &
         ART_ACT_MHD3D, ART_ACT_VORTEX3D, ART_ACT_LAVA, ART_ACT_EARTH_STORM ]
    integer, parameter :: MOOD_EARTH(13) = [ &
         ART_ACT_EARTH_BLUE, ART_ACT_SKY, ART_ACT_OCEAN, ART_ACT_NIGHTSKY, ART_ACT_EARTH_AURORA, &
         ART_ACT_EARTH_EQUAL, ART_ACT_BAROCLINIC, ART_ACT_EARTH_STORM, ART_ACT_RUNUP, &
         ART_ACT_CLOUDS, ART_ACT_GYRE, ART_ACT_CYCLONE, ART_ACT_JUPITER ]
    integer, parameter :: MOOD_COSMOS(9) = [ &
         ART_ACT_BLACKHOLE, ART_ACT_NIGHTSKY, ART_ACT_MHD3D, ART_ACT_EARTH_AURORA, ART_ACT_MHD, &
         ART_ACT_EULER3D, ART_ACT_EULER, ART_ACT_VORTEX3D, ART_ACT_JUPITER ]
    integer, parameter :: MOOD_CALM(14) = [ &
         ART_ACT_SKY, ART_ACT_NIGHTSKY, ART_ACT_OCEAN, ART_ACT_EARTH_BLUE, ART_ACT_GRAYSCOTT, &
         ART_ACT_BLACKHOLE, ART_ACT_EARTH_AURORA, ART_ACT_LAVA, ART_ACT_VORTEX3D, &
         ART_ACT_RUNUP, ART_ACT_GYRE, ART_ACT_CLOUDS, ART_ACT_THERMAL, ART_ACT_SMOKE ]
    integer :: i, j, tmp, hero, pos
    integer(i64) :: st

    deck = 0
    select case (mood_id)
    case (VIBE_MOOD_EARTH)
      deck_n = size(MOOD_EARTH)
      deck(1:deck_n) = MOOD_EARTH
    case (VIBE_MOOD_COSMOS)
      deck_n = size(MOOD_COSMOS)
      deck(1:deck_n) = MOOD_COSMOS
    case (VIBE_MOOD_CALM)
      deck_n = size(MOOD_CALM)
      deck(1:deck_n) = MOOD_CALM
    case default
      deck_n = ART_NUM_ACTS
      do i = 1, ART_NUM_ACTS
        deck(i) = i
      end do
    end select

    st = ieor(iand(abs(seed_in), 2147483647_i64) + 1234567_i64, &
              int(max(1, cycle_num), i64) * 2654435_i64 + int(mood_id, i64) * 97_i64)
    st = iand(st, 2147483647_i64)
    do i = deck_n, 2, -1
      st = iand(st * 1103515245_i64 + 12345_i64, 2147483647_i64)
      j = 1 + int(mod(st, int(i, i64)))
      tmp = deck(i); deck(i) = deck(j); deck(j) = tmp
    end do

    if (cycle_num <= 1) then
      st = iand(st * 1103515245_i64 + 12345_i64, 2147483647_i64)
      select case (mood_id)
      case (VIBE_MOOD_EARTH)
        hero = MOOD_EARTH(1 + int(mod(st, 4_i64)))
      case (VIBE_MOOD_COSMOS)
        hero = MOOD_COSMOS(1 + int(mod(st, 3_i64)))
      case (VIBE_MOOD_CALM)
        hero = MOOD_CALM(1 + int(mod(st, 4_i64)))
      case default
        hero = HERO_ALL(1 + int(mod(st, int(size(HERO_ALL), i64))))
      end select
      pos = 1
      do i = 1, deck_n
        if (deck(i) == hero) then
          pos = i; exit
        end if
      end do
      tmp = deck(1); deck(1) = deck(pos); deck(pos) = tmp
    else if (present(prev_last)) then
      if (deck(1) == prev_last .and. deck_n >= 2) then
        tmp = deck(1); deck(1) = deck(2); deck(2) = tmp
      end if
    end if
  end subroutine art_vibe_deck_mood

  !> Deterministic non-repeating Fisher-Yates deck for multi-hour vibe/screensaver cycles.
  !> Guarantees every act appears once per cycle, opens Cycle 1 on a flagship showstopper,
  !> and avoids repeating prev_last in slot 1 across consecutive cycles.
  pure subroutine art_vibe_deck(cycle_num, seed_in, deck, prev_last)
    integer, intent(in) :: cycle_num
    integer(i64), intent(in) :: seed_in
    integer, intent(out) :: deck(ART_NUM_ACTS)
    integer, intent(in), optional :: prev_last
    integer :: deck_n

    if (present(prev_last)) then
      call art_vibe_deck_mood(VIBE_MOOD_ALL, cycle_num, seed_in, deck, deck_n, prev_last=prev_last)
    else
      call art_vibe_deck_mood(VIBE_MOOD_ALL, cycle_num, seed_in, deck, deck_n)
    end if
  end subroutine art_vibe_deck

  !> Smooth analog S-curve (3u^2 - 2u^3) CRT fade envelope in [0, 1] with a short
  !> dark phosphor breath at the tail of each act before switching themes.
  pure function art_fade_envelope(frame_in_act, act_frames, slow_fade) result(gain)
    integer, intent(in) :: frame_in_act, act_frames
    logical, intent(in), optional :: slow_fade
    real(sp) :: gain
    integer :: breath_n, active_n, fade_n, rem
    real(sp) :: u
    logical :: is_slow

    if (frame_in_act <= 0) then
      gain = 0.0_sp
      return
    end if
    if (act_frames <= 6) then
      gain = 1.0_sp
      return
    end if
    is_slow = .false.
    if (present(slow_fade)) is_slow = slow_fade
    if (is_slow) then
      breath_n = max(2, min(20, act_frames / 18))
      active_n = act_frames - breath_n
      if (frame_in_act > active_n) then
        gain = 0.0_sp
        return
      end if
      fade_n = max(4, min(56, active_n / 5))
    else
      breath_n = max(1, min(6, act_frames / 16))
      active_n = act_frames - breath_n
      if (frame_in_act > active_n) then
        gain = 0.0_sp
        return
      end if
      fade_n = max(2, min(14, active_n / 4))
    end if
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
  pure function art_format_placard(act, theme_name, caption_mode, display_name, &
       paused, toast) result(line)
    type(art_act_t), intent(in) :: act
    character(len=*), intent(in) :: theme_name
    integer, intent(in) :: caption_mode
    character(len=*), intent(in), optional :: display_name, toast
    logical, intent(in), optional :: paused
    character(len=180) :: line
    character(len=48) :: badge
    logical :: is_paused

    is_paused = .false.
    if (present(paused)) is_paused = paused

    if (present(display_name)) then
      if (len_trim(display_name) > 0) then
        badge = trim(theme_name) // '/' // trim(display_name)
      else
        badge = trim(theme_name)
      end if
    else
      badge = trim(theme_name)
    end if
    if (is_paused) badge = trim(badge) // ' PAUSED'

    if (present(toast)) then
      if (len_trim(toast) > 0) then
        line = ' ' // trim(act%label) // ' [' // trim(badge) // ']  ' // trim(toast)
        return
      end if
    end if

    select case (caption_mode)
    case (ART_CAPTION_PLACARD)
      if (is_paused) then
        line = ' ' // trim(act%label) // ' [PAUSED]  |  ' // trim(act%equation)
      else
        line = ' ' // trim(act%label) // '  |  ' // trim(act%equation)
      end if
    case (ART_CAPTION_CONTROLS)
      line = ' [' // trim(badge) // &
           '] 1-9/0/-/=:act n:next d:optics t:theme o:drifters p/.:pause v:pulse s:snap h/?:help q:quit'
    case default
      if (is_paused) then
        line = ' ' // trim(act%label) // ' [PAUSED]  (p resume, . step, q quit)'
      else
        line = ''
      end if
    end select
  end function art_format_placard

end module swirltran_modes
