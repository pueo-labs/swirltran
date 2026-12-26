!> Wave 9/11 verification tests for --scale presets and museum --art playlist.
program check_modes
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: THEME_AMBER, THEME_ICE, THEME_P31, THEME_P39, THEME_THERMAL
  use swirltran_modes, only: ART_NUM_ACTS, ART_ACT_KH, ART_ACT_RT, &
       ART_ACT_FUJIWHARA, ART_ACT_GYRE, ART_ACT_JUPITER, ART_ACT_SWE, &
       ART_ACT_LBM, ART_ACT_LAVA, ART_ACT_VORTEX3D, ART_ACT_EULER, ART_ACT_MHD, &
       ART_ACT_BAROCLINIC, ART_ACT_EULER3D, ART_ACT_EARTH_BLUE, &
       ART_ACT_EARTH_EQUAL, ART_ACT_MHD3D, ART_ACT_EARTH_AURORA, &
       ART_ACT_RUNUP, ART_ACT_EARTH_STORM, ART_ACT_GRAYSCOTT, ART_ACT_BLACKHOLE, &
       ART_ACT_SKY, ART_ACT_NIGHTSKY, ART_ACT_OCEAN, &
       VIBE_MOOD_ALL, VIBE_MOOD_EARTH, VIBE_MOOD_COSMOS, VIBE_MOOD_CALM, &
       ART_CAPTION_OFF, ART_CAPTION_PLACARD, ART_CAPTION_CONTROLS, &
       art_act_t, activity_tracker_t, scale_resolve_dims, art_get_act, &
       art_find_act_by_slug, art_act_frames, art_early_fade_frames, art_vibe_deck, &
       art_vibe_deck_mood, vibe_mood_from_name, vibe_mood_name, &
       art_fade_envelope, art_act_seed, art_format_placard, activity_reset, activity_update
  implicit none

  integer :: failures, nx, ny, k, f_rt, f_jup, deck1(ART_NUM_ACTS), deck2(ART_NUM_ACTS)
  integer :: mdeck1(ART_NUM_ACTS), mdeck2(ART_NUM_ACTS), dn1, dn2, mid
  logical :: seen(ART_NUM_ACTS)
  type(status_t) :: st
  type(art_act_t) :: act, act2, act4, act6, act9, act10, act11, act12, act13, act14, &
                     act15, act16, act17, act18, act19, act20, act21, act22, act23, act24, &
                     act25, act26, act27, act28, act29, prev_act
  type(activity_tracker_t) :: tr
  logical :: exhausted, any_exh
  real(sp) :: g1, g2, g_mid, g_breath
  integer(i64) :: s1, s2
  character(len=180) :: p_off, p_plac, p_ctrl

  failures = 0

  ! 1. Visual scale presets (including Wave 29 tiny/potato preset).
  call scale_resolve_dims('tiny', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 64 .and. ny == 36, 'visual tiny -> 64x36')
  call scale_resolve_dims('tiny', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 128 .and. ny == 128, 'bench tiny -> 128x128')
  call scale_resolve_dims('small', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 80 .and. ny == 48, 'visual small -> 80x48')
  call scale_resolve_dims('medium', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 160 .and. ny == 96, 'visual medium -> 160x96')
  call scale_resolve_dims('large', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 240 .and. ny == 120, 'visual large -> 240x120')
  call scale_resolve_dims('ultra', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 320 .and. ny == 192, 'visual ultra -> 320x192')

  ! 2. Auto scale respects COLUMNS/LINES and guarantees even dimensions.
  call scale_resolve_dims('auto', .false., 135, 41, .true., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 134 .and. ny == 78 .and. mod(ny, 2) == 0, &
       'visual auto clamps odd terminal dimensions cleanly to even')
  call scale_resolve_dims('auto', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 160 .and. ny == 96, 'visual auto fallback -> 160x96')

  ! 3. Benchmark & HD/4K scale presets.
  call scale_resolve_dims('small', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 160 .and. ny == 96, 'bench small -> 160x96')
  call scale_resolve_dims('medium', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 256 .and. ny == 256, 'bench medium -> 256x256')
  call scale_resolve_dims('large', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 512 .and. ny == 512, 'bench large -> 512x512')
  call scale_resolve_dims('retro', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 160 .and. ny == 96, 'scale retro -> 160x96')
  call scale_resolve_dims('720p', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 1280 .and. ny == 720, 'scale 720p -> 1280x720')
  call scale_resolve_dims('1080p', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 1920 .and. ny == 1080, 'scale 1080p -> 1920x1080')
  call scale_resolve_dims('1440p', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 2560 .and. ny == 1440, 'scale 1440p -> 2560x1440')
  call scale_resolve_dims('4k', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 3840 .and. ny == 2160, 'scale 4k -> 3840x2160')

  ! 4. Invalid scale rejected cleanly.
  call scale_resolve_dims('gigantic', .false., 0, 0, .false., nx, ny, st)
  call expect(.not. status_is_ok(st), 'invalid scale name rejected')

  ! 5. Museum 29-act playlist metadata, unique solvers, no back-to-back identical themes, and clean wraparound.
  call expect(ART_NUM_ACTS == 29, 'exhibition playlist has 29 curated physics acts')
  prev_act = art_get_act(ART_NUM_ACTS)
  do k = 1, ART_NUM_ACTS + 2
    act = art_get_act(k)
    call expect(len_trim(act%label) > 0 .and. len_trim(act%equation) > 0 .and. &
         len_trim(act%slug) > 0 .and. len_trim(act%category) > 0 .and. &
         act%theme_id >= 1 .and. act%warmup_steps >= 10, &
         'art act has valid slug, category, label, equation, theme, and warmup')
    if (k <= ART_NUM_ACTS) then
      call expect(art_find_act_by_slug(trim(act%slug)) == k, &
           'art_find_act_by_slug round-trips act slug')
    end if
    call expect(act%theme_id /= prev_act%theme_id, 'consecutive art acts alternate phosphor themes')
    prev_act = act
  end do
  act2  = art_get_act(2)
  act4  = art_get_act(4)
  act6  = art_get_act(6)
  act9  = art_get_act(9)
  act10 = art_get_act(10)
  act11 = art_get_act(11)
  act12 = art_get_act(12)
  act13 = art_get_act(13)
  act14 = art_get_act(14)
  act15 = art_get_act(15)
  act16 = art_get_act(16)
  act17 = art_get_act(17)
  act18 = art_get_act(18)
  act19 = art_get_act(19)
  act20 = art_get_act(20)
  act21 = art_get_act(21)
  act22 = art_get_act(22)
  act23 = art_get_act(23)
  act24 = art_get_act(24)
  act25 = art_get_act(25)
  act26 = art_get_act(26)
  act27 = art_get_act(27)
  act28 = art_get_act(28)
  act29 = art_get_act(29)
  call expect(act2%solver_kind == ART_ACT_KH .and. act2%theme_id == THEME_THERMAL, &
       'act II showcases Kelvin-Helmholtz billows in OKLab thermal')
  call expect(act4%solver_kind == ART_ACT_RT .and. act4%theme_id == THEME_P31, &
       'act IV showcases Rayleigh-Taylor plumes in P31 phosphor green')
  call expect(act6%solver_kind == ART_ACT_FUJIWHARA .and. act6%theme_id == THEME_P31, &
       'act VI showcases Fujiwhara twin-cyclone merger in P31 phosphor green')
  call expect(act9%solver_kind == ART_ACT_GYRE .and. act9%theme_id == THEME_THERMAL, &
       'act IX showcases Gulf Stream double-gyre in OKLab thermal')
  call expect(act10%solver_kind == ART_ACT_JUPITER .and. act10%theme_id == THEME_AMBER, &
       'act X showcases Jupiter zonal jets and Great Red Spot in P3 Amber')
  call expect(act11%solver_kind == ART_ACT_SWE .and. act11%theme_id == THEME_ICE, &
       'act XI showcases rotating shallow-water waves in Ice theme')
  call expect(act12%solver_kind == ART_ACT_LBM .and. act12%theme_id == THEME_P39, &
       'act XII showcases LBM D2Q9+D2Q5 in P39 long-persistence radar green')
  call expect(act13%solver_kind == ART_ACT_LAVA .and. act13%theme_id == THEME_THERMAL, &
       'act XIII showcases thermal Lava Lamp in OKLab thermal')
  call expect(art_find_act_by_slug('lava') == 13 .and. &
       art_find_act_by_slug('lava-lamp') == 13 .and. &
       art_find_act_by_slug('cahn-hilliard') == 13, &
       'art_find_act_by_slug resolves lava aliases to act XIII')
  call expect(act14%solver_kind == ART_ACT_VORTEX3D .and. act14%theme_id == THEME_ICE, &
       'act XIV showcases 3D D3Q19 colliding vortex rings in Ice theme')
  call expect(art_find_act_by_slug('3d') == 14 .and. &
       art_find_act_by_slug('vortex3d') == 14 .and. &
       art_find_act_by_slug('d3q19') == 14, &
       'art_find_act_by_slug resolves 3d aliases to act XIV')
  call expect(act15%solver_kind == ART_ACT_EULER .and. act15%theme_id == THEME_THERMAL, &
       'act XV showcases Mach-3 Compressible Euler bow shock in OKLab thermal')
  call expect(art_find_act_by_slug('euler') == 15 .and. &
       art_find_act_by_slug('shock') == 15 .and. &
       art_find_act_by_slug('schlieren') == 15, &
       'art_find_act_by_slug resolves euler/shock/schlieren aliases to act XV')
  call expect(act16%solver_kind == ART_ACT_MHD .and. act16%theme_id == THEME_ICE, &
       'act XVI showcases 2D Orszag-Tang Compressible MHD in Ice theme')
  call expect(art_find_act_by_slug('mhd') == 16 .and. &
       art_find_act_by_slug('plasma') == 16 .and. &
       art_find_act_by_slug('orszag') == 16, &
       'art_find_act_by_slug resolves mhd/plasma/orszag aliases to act XVI')
  call expect(act17%solver_kind == ART_ACT_BAROCLINIC .and. act17%theme_id == THEME_THERMAL, &
       'act XVII showcases 2-Layer Baroclinic Earth in OKLab thermal')
  call expect(art_find_act_by_slug('baroclinic') == 17 .and. &
       art_find_act_by_slug('phillips') == 17 .and. &
       art_find_act_by_slug('2layer') == 17, &
       'art_find_act_by_slug resolves baroclinic/phillips/2layer aliases to act XVII')
  call expect(act18%solver_kind == ART_ACT_EULER3D .and. act18%theme_id == THEME_P31, &
       'act XVIII showcases 3D Sedov-Taylor Blast in P31 phosphor green')
  call expect(art_find_act_by_slug('euler3d') == 18 .and. &
       art_find_act_by_slug('blast3d') == 18 .and. &
       art_find_act_by_slug('sedov3d') == 18, &
       'art_find_act_by_slug resolves euler3d/blast3d/sedov3d aliases to act XVIII')
  call expect(act19%solver_kind == ART_ACT_EARTH_BLUE .and. act19%theme_id == THEME_ICE .and. &
       art_find_act_by_slug('earth-globe') == 19 .and. art_find_act_by_slug('bluemarble') == 19, &
       'act XIX showcases NASA Blue Marble Earth & Night Lights')
  call expect(act20%solver_kind == ART_ACT_EARTH_EQUAL .and. act20%theme_id == THEME_THERMAL .and. &
       art_find_act_by_slug('equal-earth') == 20 .and. art_find_act_by_slug('pv') == 20, &
       'act XX showcases Equal Earth Ertel PV & synoptic isobars')
  call expect(act21%solver_kind == ART_ACT_MHD3D .and. act21%theme_id == THEME_P31 .and. &
       art_find_act_by_slug('mhd3d') == 21 .and. art_find_act_by_slug('mhdblast3d') == 21, &
       'act XXI showcases 3D MUSCL-CT Magnetic Blast')
  call expect(act22%solver_kind == ART_ACT_EARTH_AURORA .and. act22%theme_id == THEME_ICE .and. &
       art_find_act_by_slug('aurora') == 22 .and. art_find_act_by_slug('blackmarble') == 22, &
       'act XXII showcases Carrington Aurora & VIIRS Night Earth')
  call expect(act23%solver_kind == ART_ACT_RUNUP .and. act23%theme_id == THEME_THERMAL .and. &
       art_find_act_by_slug('runup') == 23 .and. art_find_act_by_slug('shoreline') == 23, &
       'act XXIII showcases Audusse Coastal Tsunami Run-Up')
  call expect(act24%solver_kind == ART_ACT_EARTH_STORM .and. act24%theme_id == THEME_P31 .and. &
       art_find_act_by_slug('katrina') == 24 .and. art_find_act_by_slug('hurricane') == 24, &
       'act XXIV showcases NOAA HURDAT2 Hurricane Katrina')
  call expect(act25%solver_kind == ART_ACT_GRAYSCOTT .and. act25%theme_id == THEME_ICE .and. &
       art_find_act_by_slug('coral') == 25 .and. art_find_act_by_slug('grayscott') == 25, &
       'act XXV showcases Gray-Scott Coral Morphogenesis')
  call expect(act26%solver_kind == ART_ACT_BLACKHOLE .and. act26%theme_id == THEME_THERMAL .and. &
       art_find_act_by_slug('blackhole') == 26 .and. art_find_act_by_slug('gargantua') == 26, &
       'act XXVI showcases Relativistic Schwarzschild Black Hole')
  call expect(act27%solver_kind == ART_ACT_SKY .and. act27%theme_id == THEME_ICE .and. &
       art_find_act_by_slug('sky') == 27 .and. art_find_act_by_slug('cloudwatch') == 27 .and. &
       art_find_act_by_slug('cloud-watching') == 27 .and. art_find_act_by_slug('cumulus') == 27 .and. &
       art_find_act_by_slug('cloudrace') == 27, &
       'act XXVII showcases Coastal Cloud Watching ambient sky')
  call expect(act28%solver_kind == ART_ACT_NIGHTSKY .and. act28%theme_id == THEME_P31 .and. &
       art_find_act_by_slug('nightsky') == 28 .and. art_find_act_by_slug('northern-lights') == 28 .and. &
       art_find_act_by_slug('fjord') == 28, &
       'act XXVIII showcases Northern Lights & Milky Way night sky')
  call expect(act29%solver_kind == ART_ACT_OCEAN .and. act29%theme_id == THEME_ICE .and. &
       art_find_act_by_slug('ocean') == 29 .and. art_find_act_by_slug('waves') == 29 .and. &
       art_find_act_by_slug('swell') == 29, &
       'act XXIX showcases Open-Ocean Dispersive Swell')

  ! 5b. Vibe / screensaver multi-hour non-repeating shuffled deck, moods & slow fade envelope.
  call art_vibe_deck(1, 2026_i64, deck1)
  seen = .false.
  do k = 1, ART_NUM_ACTS
    if (deck1(k) >= 1 .and. deck1(k) <= ART_NUM_ACTS) seen(deck1(k)) = .true.
  end do
  call expect(all(seen), 'art_vibe_deck cycle 1 covers all 29 acts with zero duplicates')
  call art_vibe_deck(2, 2026_i64, deck2, prev_last=deck1(ART_NUM_ACTS))
  seen = .false.
  do k = 1, ART_NUM_ACTS
    if (deck2(k) >= 1 .and. deck2(k) <= ART_NUM_ACTS) seen(deck2(k)) = .true.
  end do
  call expect(all(seen) .and. deck2(1) /= deck1(ART_NUM_ACTS) .and. any(deck1 /= deck2), &
       'art_vibe_deck cycle 2 reshuffles cleanly with zero boundary repeat')
  call vibe_mood_from_name('earth', mid, st)
  call expect(status_is_ok(st) .and. mid == VIBE_MOOD_EARTH .and. trim(vibe_mood_name(mid)) == 'earth', &
       'vibe_mood_from_name parses earth mood')
  call vibe_mood_from_name('space', mid, st)
  call expect(status_is_ok(st) .and. mid == VIBE_MOOD_COSMOS .and. trim(vibe_mood_name(mid)) == 'cosmos', &
       'vibe_mood_from_name maps space alias to cosmos mood')
  call vibe_mood_from_name('chill', mid, st)
  call expect(status_is_ok(st) .and. mid == VIBE_MOOD_CALM .and. trim(vibe_mood_name(mid)) == 'calm', &
       'vibe_mood_from_name maps chill alias to calm mood')
  call vibe_mood_from_name('bogus-mood', mid, st)
  call expect(.not. status_is_ok(st), 'vibe_mood_from_name rejects invalid mood')
  call art_vibe_deck_mood(VIBE_MOOD_EARTH, 1, 2026_i64, mdeck1, dn1)
  call art_vibe_deck_mood(VIBE_MOOD_EARTH, 2, 2026_i64, mdeck2, dn2, prev_last=mdeck1(dn1))
  call expect(dn1 == 13 .and. dn2 == 13 .and. mdeck2(1) /= mdeck1(dn1), &
       'earth mood deck shuffles 13 planetary/sky/ocean worlds with zero cycle-boundary repeat')
  call art_vibe_deck_mood(VIBE_MOOD_COSMOS, 1, 2026_i64, mdeck1, dn1)
  call expect(dn1 == 9 .and. all(mdeck1(1:dn1) >= 1 .and. mdeck1(1:dn1) <= ART_NUM_ACTS), &
       'cosmos mood deck yields 9 cosmic/aurora/plasma/relativity acts')
  call art_vibe_deck_mood(VIBE_MOOD_CALM, 1, 2026_i64, mdeck1, dn1)
  call expect(dn1 == 14 .and. all(mdeck1(1:dn1) >= 1 .and. mdeck1(1:dn1) <= ART_NUM_ACTS), &
       'calm mood deck yields 14 serene fluid/earth/sky/aurora/ocean/coral acts')
  call expect(art_fade_envelope(15, 600, slow_fade=.true.) > 0.0_sp .and. &
       art_fade_envelope(15, 600, slow_fade=.true.) < 1.0_sp .and. &
       art_fade_envelope(300, 600, slow_fade=.true.) == 1.0_sp .and. &
       art_fade_envelope(595, 600, slow_fade=.true.) == 0.0_sp, &
       'slow_fade vibe envelope glides smoothly in/out with serene phosphor breath')

  ! 6. Deterministic per-cycle seeds differ across exhibition cycles.
  s1 = art_act_seed(1)
  s2 = art_act_seed(1 + ART_NUM_ACTS)
  call expect(s1 /= s2 .and. s1 == art_act_seed(1), &
       'per-cycle seeds are deterministic and advance between gallery cycles')

  ! 7. Smoothstep S-curve CRT fade envelope with dark phosphor breath at end of act.
  g1       = art_fade_envelope(2, 120)
  g2       = art_fade_envelope(6, 120)
  g_mid    = art_fade_envelope(60, 120)
  g_breath = art_fade_envelope(119, 120)
  call expect(g1 > 0.0_sp .and. g2 > g1 .and. g2 < 1.0_sp, &
       'smoothstep fade-in rises monotonically')
  call expect(g_mid == 1.0_sp, 'art mid-act is full brightness')
  call expect(g_breath == 0.0_sp, 'tail dark phosphor breath holds pure black before theme switch')

  ! 8. Restrained 3-way museum placard formatter (off / placard / controls).
  p_off  = art_format_placard(act12, 'p39', ART_CAPTION_OFF)
  p_plac = art_format_placard(act12, 'p39', ART_CAPTION_PLACARD)
  p_ctrl = art_format_placard(act12, 'p39', ART_CAPTION_CONTROLS)
  call expect(len_trim(p_off) == 0, 'ART_CAPTION_OFF emits pure full-bleed (empty strip)')
  call expect(index(p_plac, 'Lattice Boltzmann') > 0 .and. index(p_plac, 'Omega_i') > 0 .and. &
       index(p_plac, 'q:quit') == 0, 'ART_CAPTION_PLACARD shows equation without keybinding clutter')
  call expect(index(p_ctrl, 'q:quit') > 0 .and. index(p_ctrl, 'o:drifters') > 0 .and. &
       index(p_ctrl, 's:snap') > 0 .and. index(p_ctrl, 'h/?:help') > 0 .and. &
       index(p_ctrl, 'd:optics') > 0, &
       'ART_CAPTION_CONTROLS shows live key legend including optics, drifters & PNG snapshot')
  p_ctrl = art_format_placard(act12, 'p39', ART_CAPTION_OFF, display_name='crt', toast='optics: crt')
  call expect(index(p_ctrl, 'p39/crt') > 0 .and. index(p_ctrl, 'optics: crt') > 0, &
       'art_format_placard renders transient toast badge cleanly even in full-bleed mode')

  ! 9. Physics-adaptive act durations, C1-smooth early fade, and quiescence detector.
  f_rt  = art_act_frames(act4, 14, 30)
  f_jup = art_act_frames(act10, 14, 30)
  call expect(act4%is_transient .and. (.not. act10%is_transient) .and. f_jup > f_rt, &
       'self-sustaining planetary acts receive longer adaptive dwell than transient climax acts')
  k = art_early_fade_frames(120)
  call expect(art_fade_envelope(120, k) == 1.0_sp .and. &
       art_fade_envelope(128, k) < 1.0_sp .and. art_fade_envelope(k, k) == 0.0_sp, &
       'art_early_fade_frames transitions C1-smoothly from 1.0 to 0.0 with zero jump')

  ! Sustained driven flow never falsely triggers quiescence.
  call activity_reset(tr)
  any_exh = .false.
  do k = 1, 80
    call activity_update(tr, 1.0_dp, min_frames=20, quiet_frac=0.25_dp, &
         quiet_hold=10, done_hint=.false., exhausted=exhausted)
    if (exhausted) any_exh = .true.
  end do
  call expect(.not. any_exh, 'sustained driven energy never falsely triggers transient quiescence')

  ! Decaying transient triggers quiescence cleanly after min_frames + quiet_hold.
  call activity_reset(tr)
  any_exh = .false.
  do k = 1, 60
    call activity_update(tr, merge(1.0_dp, 0.05_dp, k <= 15), min_frames=20, &
         quiet_frac=0.25_dp, quiet_hold=10, done_hint=.false., exhausted=exhausted)
    if (exhausted) any_exh = .true.
  end do
  call expect(any_exh, 'decaying transient flow cleanly triggers post-climax adaptive transition')

  if (failures == 0) then
    write(output_unit, '(a)') 'check_modes: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_modes: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_modes
