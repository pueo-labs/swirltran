!> Wave 55: 18-act OLED/CRT phosphor studio (`swirltran play` / `--art`).
!>
!> Pure standard Fortran 2018. Cycles the curated physics acts, including
!> 2-layer baroclinic Earth (Act XVII) and the 3D Sedov-Taylor blast (Act XVIII).
module swirltran_studio_cli
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: STAT_HYGIENE_FAIL, status_t, status_ok, &
       status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_rng, only: counter_noise_f32, swirl_demo_field
  use swirltran_palette, only: THEME_AMBER, THEME_GREEN, THEME_P31, THEME_P39, &
       THEME_THERMAL, THEME_ICE, THEME_ANOMALY, NUM_THEMES, LUT_SIZE, &
       DISPLAY_OLED, DISPLAY_CRT, DISPLAY_VECTOR, &
       NUM_DISPLAY_PROFILES, palette_lut_t, palette_init, quantize_level, &
       palette_theme_from_name, palette_theme_name, &
       palette_default_afterglow_ms, display_profile_from_name, &
       display_profile_name, tonemap_optical
  use swirltran_png, only: is_safe_png_path, write_rgb_png, write_field_png, write_palette_sheet_png, &
       write_studio_tui_png, write_earth_showcase_png, png_overlay_vibe_plaque, &
       apng_writer_t, apng_begin, apng_add_field_frame, apng_add_rgb_frame, apng_finish
  use swirltran_gif, only: gif_writer_t, gif_begin, gif_add_field_frame, gif_finish
  use swirltran_grid, only: BC_WALL, kinetic_energy_dp, enstrophy_dp
  use swirltran_pressure, only: PRES_EXACT_DCT, PRES_EXACT_LOOP, PRES_RB_SOR, &
       PRES_FFT_DCT, PRES_MG_V22
  use swirltran_bench, only: SWIRLMARK_NUM_TIERS
  use swirltran_lbm, only: LBM_BC_CAVITY_THERMAL, lbm_sim_t, lbm_init, &
       lbm_destroy, lbm_init_thermal_plumes, lbm_step, lbm_display_field, &
       lbm_kinetic_energy, lbm_checksum
  use swirltran_advect, only: ADV_BILINEAR, ADV_MACCORMACK
  use swirltran_smoke, only: smoke_sim_t, smoke_init, smoke_destroy, &
       smoke_init_plume, smoke_step, smoke_checksum, smoke_stir, &
       smoke_set_obstacles, smoke_display_field, smoke_view_name, &
       SMOKE_VIEW_DYE, SMOKE_VIEW_PRES
  use swirltran_convect, only: convect_sim_t, convect_diag_t, convect_init, &
       convect_destroy, convect_init_thermal_preset, convect_step, &
       convect_diagnostics, convect_temperature_field, convect_checksum
  use swirltran_moist, only: moist_sim_t, moist_diag_t, moist_init, &
       moist_destroy, moist_init_clouds, moist_step, moist_diagnostics, &
       moist_display_field, moist_checksum
  use swirltran_karman, only: karman_sim_t, karman_init, karman_destroy, &
       karman_step, karman_display_field, karman_checksum
  use swirltran_vorticity, only: vort_sim_t, vort_init, vort_destroy, &
       vort_init_cyclone_preset, vort_init_fujiwhara_preset, vort_inject_pulse, &
       vort_stir, vort_step, vort_invariants, vort_display_field, vort_checksum
  use swirltran_kh, only: kh_sim_t, kh_diag_t, kh_init, kh_destroy, &
       kh_init_shear, kh_step, kh_inject_pulse, kh_stir, kh_diagnostics, &
       kh_display_field, kh_checksum
  use swirltran_rt, only: rt_sim_t, rt_diag_t, rt_init, rt_destroy, &
       rt_init_multimode, rt_step, rt_inject_plume, rt_stir, rt_diagnostics, &
       rt_display_field, rt_checksum
  use swirltran_lava, only: lava_sim_t, lava_diag_t, lava_init, lava_destroy, &
       lava_step, lava_stir, lava_pulse_heat, lava_diagnostics, &
       lava_display_field, lava_render_rgb, lava_checksum
  use swirltran_3d, only: FLUID3D_BC_PERIODIC, FLUID3D_PRESET_VORTEX_RINGS, &
       FLUID3D_PRESET_PLUME, FLUID3D_PRESET_TAYLOR_GREEN, &
       FLUID3D_VIEW_EMISSION, FLUID3D_VIEW_QCRIT, FLUID3D_MAX_LIFT, &
       fluid3d_sim_t, fluid3d_diag_t, fluid3d_init, &
       fluid3d_destroy, fluid3d_init_vortex_rings, fluid3d_init_plume, &
       fluid3d_init_taylor_green, fluid3d_set_les, fluid3d_set_view, &
       fluid3d_step, fluid3d_pulse, fluid3d_orbit, &
       fluid3d_zoom, fluid3d_set_cutaway, fluid3d_diagnostics, &
       fluid3d_checksum, fluid3d_render_scalar, fluid3d_render_rgb
  use swirltran_netcdf, only: vtk_write_volume_3d
  use swirltran_swe, only: swe_sim_t, swe_diag_t, swe_init, swe_destroy, &
       swe_step, swe_init_preset, swe_init_tsunami_preset, &
       swe_init_terrain_tsunami, swe_inject_drop, &
       swe_stir, swe_diagnostics, swe_display_field, swe_checksum
  use swirltran_shoreline, only: SHORE_BC_WALL, shore_sim_t, shore_diag_t, &
       shore_init, shore_destroy, shore_init_coastal_preset, shore_init_terrain, &
       shore_step, shore_inject_wave, shore_stir, shore_diagnostics, &
       shore_display_field, shore_render_rgb, shore_checksum
  use swirltran_euler, only: EULER_BC_SUPERSONIC_IN, EULER_BC_WALL, &
       EULER_PRESET_SHU_OSHER, EULER_RECON_WENO5Z, &
       EULER_VIEW_SCHLIEREN, EULER_VIEW_DENSITY, EULER_VIEW_MACH, EULER_VIEW_PRESSURE, &
       euler_sim_t, euler_diag_t, euler_init, euler_destroy, euler_set_order, &
       euler_init_bow_shock, euler_init_preset, euler_preset_from_name, &
       euler_preset_name, euler_step, euler_pulse, euler_stir, &
       euler_diagnostics, euler_display_field, euler_render_rgb, euler_checksum
  use swirltran_euler3d, only: EULER3D_BC_OUTFLOW, EULER3D_PRESET_BLAST, &
       EULER3D_PRESET_IMPLOSION, EULER3D_VIEW_SCHLIEREN, EULER3D_VIEW_DENSITY, &
       EULER3D_VIEW_MACH, euler3d_sim_t, euler3d_diag_t, euler3d_init, euler3d_destroy, &
       euler3d_init_preset, euler3d_init_blast, euler3d_preset_from_name, euler3d_preset_name, &
       euler3d_step_cfl, euler3d_step, euler3d_pulse, euler3d_orbit, euler3d_zoom, &
       euler3d_set_cutaway, euler3d_set_view, euler3d_diagnostics, euler3d_checksum, &
       euler3d_render_scalar, euler3d_render_rgb
  use swirltran_mhd, only: MHD_BC_PERIODIC, MHD_BC_OUTFLOW, &
       MHD_VIEW_PLASMA, MHD_VIEW_CURRENT, MHD_VIEW_BMAG, MHD_VIEW_DENSITY, &
       mhd_sim_t, mhd_diag_t, mhd_init, mhd_destroy, &
       mhd_init_orszag_tang, mhd_init_preset, mhd_apply_solar_kp, &
       mhd_preset_from_name, mhd_preset_name, mhd_view_name, &
       mhd_step, mhd_pulse, mhd_stir, mhd_diagnostics, mhd_display_field, &
       mhd_render_rgb, mhd_checksum
  use swirltran_mhd3d, only: mhd3d_t, mhd3d_init, mhd3d_destroy, mhd3d_init_blast, &
       mhd3d_step, mhd3d_suggest_dt, mhd3d_render_rgb
  use swirltran_grayscott, only: gs_sim_t, gs_init, gs_destroy, gs_step, gs_pulse, &
       gs_stir, gs_display_field, gs_render_rgb
  use swirltran_blackhole, only: bh_sim_t, bh_init, bh_step, bh_orbit, bh_pulse, &
       bh_render_scalar, bh_render_rgb
  use swirltran_sky, only: sky_sim_t, sky_init, sky_step, sky_pan, &
       sky_cycle_time_of_day, sky_cycle_cloud_type, sky_cycle_scene, sky_cycle_wind, &
       sky_cloud_type_name, sky_scene_name, sky_tod_name, sky_render_scalar, sky_render_rgb
  use swirltran_nightsky, only: nightsky_sim_t, nightsky_init, nightsky_step, nightsky_pan, &
       nightsky_cycle_aurora, nightsky_cycle_mood, nightsky_cycle_scene, &
       nightsky_aurora_name, nightsky_mood_name, nightsky_scene_name, &
       nightsky_render_scalar, nightsky_render_rgb
  use swirltran_ocean, only: ocean_sim_t, ocean_init, ocean_step, ocean_pan, &
       ocean_cycle_sea, ocean_cycle_light, ocean_sea_name, ocean_light_name, &
       ocean_render_scalar, ocean_render_rgb
  use swirltran_audio, only: AUDIO_MOOD_SKY, AUDIO_MOOD_NIGHTSKY, AUDIO_MOOD_OCEAN, &
       AUDIO_MOOD_COSMOS, AUDIO_MOOD_ZEN, audio_mood_name, audio_generate_wav
  use swirltran_gyre, only: gyre_sim_t, gyre_diag_t, GYRE_FORCING_DOUBLE, &
       GYRE_VIEW_JET, GYRE_VIEW_PSI, gyre_init, gyre_destroy, gyre_step, &
       gyre_init_double_gyre, gyre_inject_eddy, gyre_stir, gyre_diagnostics, &
       gyre_display_field, gyre_view_name, gyre_checksum
  use swirltran_jupiter, only: jupiter_sim_t, jupiter_diag_t, jupiter_init, &
       jupiter_destroy, jupiter_init_great_red_spot, jupiter_step, &
       jupiter_inject_storm, jupiter_stir, jupiter_diagnostics, &
       jupiter_display_field, jupiter_checksum
  use swirltran_earth, only: EARTH_PROJ_GLOBE, EARTH_PROJ_MAP, EARTH_PROJ_EQUAL_EARTH, &
       EARTH_LAYER_WIND, EARTH_LAYER_CLOUDS, EARTH_LAYER_TEMP, &
       EARTH_LAYER_VORT, EARTH_LAYER_PV, EARTH_LAYER_DATA, EARTH_NUM_LAYERS, &
       EARTH_DIS_NONE, EARTH_DIS_HURRICANE, EARTH_DIS_SOLAR, EARTH_NUM_DISASTERS, MAX_GEO_EVENTS, &
       earth_sim_t, earth_event_t, earth_probe_t, earth_layer_name, earth_proj_name, &
       earth_disaster_name, earth_disaster_from_name, earth_trigger_disaster, &
       earth_clear_disasters, earth_init, earth_destroy, earth_step, &
       earth_attach_grid, earth_attach_atmosphere, earth_attach_atmosphere_series, &
       earth_read_events_nml, earth_attach_events, earth_events_subtitle, &
       earth_attach_hurdat, earth_set_hurdat_pos, earth_hurdat_subtitle, &
       earth_screen_to_latlon, earth_probe_point, earth_format_probe, &
       earth_set_utc, earth_set_camera, earth_enable_prognostic, &
       earth_prognostic_subtitle, earth_render_rgb, earth_render_scalar
  use swirltran_particles, only: particle_cloud_t, particles_init, &
       particles_destroy, particles_step_mac, particles_step_psi, particles_splat
  use swirltran_scenario, only: scenario_cfg_t, input_log_t, &
       scenario_read_nml, example_dir, input_log_clear, input_log_append, &
       input_log_read, input_log_write, input_log_poll_frame
  use swirltran_modes, only: ART_NUM_ACTS, ART_ACT_SMOKE, ART_ACT_KH, &
       ART_ACT_THERMAL, ART_ACT_CLOUDS, ART_ACT_RT, ART_ACT_FUJIWHARA, &
       ART_ACT_KARMAN, ART_ACT_CYCLONE, ART_ACT_GYRE, ART_ACT_JUPITER, &
       ART_ACT_SWE, ART_ACT_LBM, ART_ACT_LAVA, ART_ACT_VORTEX3D, ART_ACT_EULER, &
       ART_ACT_MHD, ART_ACT_BAROCLINIC, ART_ACT_EULER3D, ART_ACT_EARTH_BLUE, &
       ART_ACT_EARTH_EQUAL, ART_ACT_MHD3D, ART_ACT_EARTH_AURORA, &
       ART_ACT_RUNUP, ART_ACT_EARTH_STORM, ART_ACT_GRAYSCOTT, ART_ACT_BLACKHOLE, &
       ART_ACT_SKY, ART_ACT_NIGHTSKY, ART_ACT_OCEAN, VIBE_MOOD_ALL, VIBE_NUM_MOODS, &
       ART_CAPTION_OFF, ART_CAPTION_PLACARD, ART_CAPTION_CONTROLS, &
       art_act_t, activity_tracker_t, scale_resolve_dims, art_get_act, &
       art_find_act_by_slug, art_act_frames, art_early_fade_frames, &
       art_vibe_deck_mood, vibe_mood_name, art_fade_envelope, art_act_seed, &
       activity_reset, activity_update
  use swirltran_scene, only: scene_pack_t, scene_read, scene_destroy, &
       APP_VERSION => SWIRLTRAN_VERSION
  use swirltran_scene_display, only: scene_prov_t, scene_frame_stats_t, &
       scene_cell_query_t, scene_kind_badge, scene_is_nodata, &
       scene_frame_is_unavailable, &
       scene_map_frame, scene_latlon_to_ij, scene_query_cell, &
       scene_format_hud, scene_format_plain_line, scene_cell_status_name, &
       scene_sanitize_ascii
  use swirltran_summary, only: run_summary_t, write_run_summary
  use swirltran_scene_gen, only: generate_scene_pack
  use swirltran_ingest, only: asc_grid_t, asc_read_grid, &
       asc_destroy, asc_import_to_scene_pack, &
       npy_import_to_scene_pack, csv_import_to_scene_pack, &
       asc_resample_bilinear, asc_to_bathymetry, asc_to_obstacle_mask
  use swirltran_hurdat, only: hurdat_archive_t, hurdat_stats_t, &
       hurdat_read_file, hurdat_destroy, hurdat_find_storm, hurdat_analyze_storm, &
       hurdat_synthesize_frame, hurdat_overlay_track
  use swirltran_sha256, only: sha256_file
  use swirltran_ansi, only: MODE_PLAIN, MODE_256, MODE_TRUE, HALF_BLOCK, &
       BOX_H, BOX_V, GLYPH_DOT, GLYPH_MIDDOT, &
       detect_color_mode, fg_seq, bg_seq, fg_bg_seq, reset_seq, clear_eol_seq, &
       sync_start, sync_end, cursor_home, cursor_move_seq, density_char, &
       verify_half_block_bytes
  use swirltran_render, only: renderer_t, renderer_init, renderer_destroy, &
       renderer_set_theme, renderer_set_decay, renderer_set_display, &
       renderer_set_dither, renderer_adapt_bandwidth, &
       renderer_invalidate, renderer_clear_persist, renderer_attenuate_persist, &
       renderer_build_frame, renderer_build_rgb_frame, renderer_write_frame, &
       renderer_frame_bytes
  use swirltran_plain, only: plain_write_sentence
  use swirltran_tty, only: EV_KEY, EV_MOUSE, EV_RESIZE, KEY_TAB, KEY_ESC, KEY_SPACE, &
       KEY_UP, KEY_DOWN, KEY_LEFT, KEY_RIGHT, tty_state_t, tty_event_t, &
       tty_query_env_size, tty_query_size, tty_query_pixel_size, tty_request_pixel_size, &
       tty_probe_graphics, tty_is_ssh, tty_enter_display, tty_enter_raw, tty_set_vtime, &
       tty_enable_mouse, tty_poll_event, tty_restore, tty_sound_start, tty_sound_stop
  use swirltran_perf, only: QUALITY_AUTO, NUM_QUALITY_MODES, perf_gov_t, &
       quality_mode_name, perf_tier_name, perf_gov_init, perf_gov_set_mode, &
       perf_gov_update, perf_tier_sixel_colors, perf_tier_bloom_ok, &
       perf_tier_bh_steps, perf_tier_sky_steps, perf_tier_grid3d_n, perf_tier_gs_dims, &
       perf_resolve_canvas, perf_act_render_dims
  use swirltran_tui, only: TUI_TAB_SCENES, TUI_TAB_LOOK, TUI_TAB_HELP, &
       TUI_ACT_NONE, TUI_ACT_CLOSE, TUI_ACT_SCENE, TUI_ACT_THEME, TUI_ACT_DISPLAY, &
       TUI_ACT_TOGGLE_PART, TUI_ACT_TOGGLE_CYCLE, TUI_ACT_TOGGLE_PAUSE, &
       TUI_ACT_NEXT_SCENE, TUI_ACT_OPEN_MENU, TUI_ACT_OPEN_HELP, &
       tui_palette_state_t, tui_palette_open, tui_palette_close, &
       tui_palette_handle_key, tui_palette_hit_test, tui_status_hit_test, &
       tui_build_status_bar, tui_build_palette_overlay, tui_write_frame_with_chrome, &
       tui_write_welcome, tui_write_catalog, tui_write_help, tui_suggest_command
  use swirltran_gfx, only: GFX_AUTO, GFX_HALF, GFX_SEXTANT, GFX_BRAILLE, GFX_SIXEL, GFX_KITTY, &
       gfx_protocol_from_name, gfx_detect_protocol, gfx_build_kitty_png, &
       gfx_build_sixel, gfx_build_sixel_palette_init, &
       gfx_build_sextant_frame, gfx_build_braille_frame, gfx_write_bytes
  use swirltran_flowviz, only: flowviz_scalar_to_rgb, flowviz_scalar_to_rgb_scaled, &
       flowviz_upscale_rgb, flowviz_apply_bloom_aces, flowviz_apply_trail, flowviz_lic, &
       flowviz_blend_lic_rgb, flowviz_overlay_contours, flowviz_shade_heightfield
  use swirltran_extras, only: extras_enabled
  use swirltran_cli_util, only: ends_with_ci, to_lower_str, buf_append, next_snapshot_path, &
       parse_cli_int, parse_cli_dp, parse_cli_sp, normalize_key_lower, &
       step_studio_fps, percentiles, save_scene_png_with_opts
  use swirltran_analysis, only: DERIVE_NONE, derive_kind_from_name
  implicit none
  private

  public :: run_studio_cli

  abstract interface
    subroutine pace_frame_i(c_target, c_rate, target_dt_s, tty, is_paused)
      import :: i64, dp, tty_state_t
      integer(i64), intent(inout) :: c_target
      integer(i64), intent(in) :: c_rate
      real(dp), intent(in) :: target_dt_s
      type(tty_state_t), intent(inout) :: tty
      logical, intent(in) :: is_paused
    end subroutine pace_frame_i

    subroutine write_rgb_gfx_frame_i(rgb, w, h, color_mode, sync_on, rst, out_u, max_colors)
      import :: status_t
      integer, intent(in) :: w, h, color_mode
      integer, intent(in) :: rgb(3, w, h)
      logical, intent(in) :: sync_on
      type(status_t), intent(out) :: rst
      integer, intent(in), optional :: out_u, max_colors
    end subroutine write_rgb_gfx_frame_i

    subroutine record_gif_frame_i(field, tid, target_fps, tty)
      import :: sp, tty_state_t
      real(sp), intent(in) :: field(:, :)
      integer, intent(in) :: tid, target_fps
      type(tty_state_t), intent(inout) :: tty
    end subroutine record_gif_frame_i

    subroutine finish_scene_gif_i()
    end subroutine finish_scene_gif_i

    subroutine save_scene_png_i(path, fld, w, h, tid, label, rst)
      import :: sp, status_t
      character(len=*), intent(in) :: path, label
      integer, intent(in) :: w, h, tid
      real(sp), intent(in) :: fld(w, h)
      type(status_t), intent(out) :: rst
    end subroutine save_scene_png_i

    subroutine apply_live_theme_decay_i(r, tid, target_fps)
      import :: renderer_t
      type(renderer_t), intent(inout) :: r
      integer, intent(in) :: tid, target_fps
    end subroutine apply_live_theme_decay_i

    subroutine apply_live_display_optics_i(r, target_fps, cur_tid)
      import :: renderer_t
      type(renderer_t), intent(inout) :: r
      integer, intent(in) :: target_fps, cur_tid
    end subroutine apply_live_display_optics_i
  end interface

contains
  !> Run the 24-act OLED/CRT studio (`swirltran play` / `--art`) or multi-hour
  !> ambient shop screensaver (`swirltran vibe` / `swirltran screensaver`).
  subroutine run_studio_cli(color_mode, w, h, target_fps, dur_sec, dur_explicit, &
       act_sec, nframes_opt, sync_on, hud_on, skip_alt, is_headless, live_keys, &
       hyst, decay, cap_path, apng_out, part_init, start_act, lock_init, menu_init, &
       override_tid, has_override_tid, display_prof, gfx_proto, quant_step, &
       hud_set, dither_on, dither_set, afterglow_explicit, contours_on, shade_on, &
       lic_on, lic_phase, gif_path, pace_frame, write_rgb_gfx_frame, &
       record_gif_frame, finish_scene_gif, save_scene_png, &
       apply_live_theme_decay, apply_live_display_optics, vibe_mode_opt, vibe_mood_opt, &
       quality_mode_opt, sound_init_opt)
    integer, intent(in) :: color_mode, w, h, target_fps, dur_sec, act_sec, nframes_opt, hyst
    integer, intent(in) :: start_act, override_tid
    logical, intent(in) :: dur_explicit, sync_on, hud_on, skip_alt, is_headless, live_keys, part_init
    logical, intent(in) :: lock_init, menu_init, has_override_tid
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, apng_out
    integer, intent(inout) :: display_prof, gfx_proto
    integer, intent(in) :: quant_step
    logical, intent(in) :: hud_set, dither_on, dither_set, afterglow_explicit
    logical, intent(inout) :: contours_on, shade_on, lic_on
    real(sp), intent(inout) :: lic_phase
    character(len=*), intent(in) :: gif_path
    procedure(pace_frame_i) :: pace_frame
    procedure(write_rgb_gfx_frame_i) :: write_rgb_gfx_frame
    procedure(record_gif_frame_i) :: record_gif_frame
    procedure(finish_scene_gif_i) :: finish_scene_gif
    procedure(save_scene_png_i) :: save_scene_png
    procedure(apply_live_theme_decay_i) :: apply_live_theme_decay
    procedure(apply_live_display_optics_i) :: apply_live_display_optics
    logical, intent(in), optional :: vibe_mode_opt, sound_init_opt
    integer, intent(in), optional :: vibe_mood_opt, quality_mode_opt

    type(smoke_sim_t) :: s_smoke
    type(kh_sim_t) :: s_kh
    type(rt_sim_t) :: s_rt
    type(convect_sim_t) :: s_therm
    type(moist_sim_t) :: s_cloud
    type(karman_sim_t) :: s_karm
    type(vort_sim_t) :: s_vort
    type(gyre_sim_t) :: s_gyre
    type(jupiter_sim_t) :: s_jup
    type(swe_sim_t) :: s_swe
    type(lbm_sim_t) :: s_lbm
    type(lava_sim_t) :: s_lava
    type(fluid3d_sim_t) :: s_3d
    type(euler_sim_t) :: s_euler
    type(mhd_sim_t) :: s_mhd
    type(earth_sim_t) :: s_baro
    type(euler3d_sim_t) :: s_eu3d
    type(mhd3d_t) :: s_mhd3d
    type(shore_sim_t) :: s_shore
    type(gs_sim_t) :: s_gs
    type(bh_sim_t) :: s_bh
    type(sky_sim_t) :: s_sky
    type(nightsky_sim_t) :: s_night
    type(ocean_sim_t) :: s_ocean
    type(hurdat_archive_t) :: s_harc
    type(scene_pack_t) :: s_wpack
    type(particle_cloud_t) :: pc
    type(art_act_t) :: act
    type(activity_tracker_t) :: tr
    type(kh_diag_t) :: dg_kh
    type(rt_diag_t) :: dg_rt
    type(swe_diag_t) :: dg_swe
    type(renderer_t) :: r
    type(palette_lut_t) :: snap_lut
    type(tty_state_t) :: tty
    type(tty_event_t) :: ev
    type(tui_palette_state_t) :: pstate
    type(apng_writer_t) :: aw
    type(status_t) :: rst, tty_st, snap_st, ast, fst, act_err, wst
    real(sp), allocatable :: disp(:, :), disp_raw(:, :), lic_buf(:, :), u_tan(:, :), v_tan(:, :)
    integer, allocatable :: rgb_act(:, :, :), rgb_shot(:, :, :), prev_rgb(:, :, :)
    integer, allocatable :: rgb_mid(:, :, :), rgb_sim(:, :, :)
    character(len=:), allocatable :: status_ansi, modal_ansi, gbuf
    character(len=64) :: snap_name, toast_msg
    character(len=96) :: snd_wav, snd_pid
    logical :: sound_on
    integer :: cur_snd_mood, want_snd_mood
    integer :: total_frames, act_frames, eff_act_frames, act_idx, f, f_act, w_steps, ws, s
    integer :: cur_tid, key_code, acts_shown, plain_stride, caption_mode, hud_awake, eff_cap
    logical :: hud_auto_hide, act_is_rgb, use_rgb_path, prev_rgb_path, can_studio_pal, need_scalar
    integer :: snap_count, mid_x, smoke_view, jump_act, toast_frames, shot_w, shot_h, glen, li, lj
    integer :: tui_act, tui_val, active_scene_num, cur_fps, vibe_cycle, vibe_pos, vibe_deck(ART_NUM_ACTS)
    integer :: vibe_deck_n, vibe_mood, mhd3d_n, pulse_iv, h_idx, xfade_n
    integer :: px_w, px_h, win_pw, win_ph, q_pw, q_ph, rw_e, rh_e, rw_3d, rh_3d
    integer :: new_pw, new_ph, q_mode, gs_nx, gs_ny, gs_warm, n3_grid, six_cols
    integer, parameter :: lift_limit = 6
    integer :: lift_step
    real(sp) :: eye_lift, xf_u, frame_ms
    integer(i64) :: c_rate, c_run0, c_run1, c_target, c_f0, c_f1, seed_act, vibe_seed
    type(perf_gov_t) :: gov
    real(dp) :: target_dt_s, wall_ms, nu_lbm, kap_lbm, tau_f, tau_t, circ_a, ke_a, enst_a
    real(dp) :: mhd3d_yaw, mhd3d_pitch, dt_mhd3d
    real(sp) :: fade_g, gx, gy, prev_gx, prev_gy, vx, vy, prog_frac, plq_a, blm_str, blm_thr
    logical :: paused, single_step, snap_req, got_key, quit_now, next_act, endless
    logical :: has_prev_mouse, do_apng, show_part, act_part, exhausted, early_fade
    logical :: auto_cycle, was_open, vibe_mode, has_prev_rgb, in_xfade, got_px, is_hd_px
    logical :: probe_kitty, probe_sixel, is_ssh, tier_chg, final_act, can_xtwinops, did_bloom, want_bloom

    vibe_mode = .false.
    if (present(vibe_mode_opt)) vibe_mode = vibe_mode_opt
    sound_on = .false.
    if (present(sound_init_opt)) sound_on = sound_init_opt .and. (.not. is_headless)
    cur_snd_mood = 0
    snd_wav = '/tmp/swirltran_ambient.wav'
    snd_pid = '/tmp/swirltran_ambient.pid'
    vibe_mood = VIBE_MOOD_ALL
    if (present(vibe_mood_opt)) vibe_mood = max(1, min(VIBE_NUM_MOODS, vibe_mood_opt))
    q_mode = QUALITY_AUTO
    if (present(quality_mode_opt)) q_mode = quality_mode_opt
    is_ssh = tty_is_ssh()
    call perf_gov_init(gov, q_mode, is_ssh, target_fps)
    act_is_rgb = .false.; use_rgb_path = .false.; can_xtwinops = .false.
    win_pw = w * 9; win_ph = max(1, h / 2) * 18
    vibe_cycle = 0; vibe_pos = ART_NUM_ACTS; vibe_deck_n = ART_NUM_ACTS; vibe_deck = 0
    has_prev_rgb = .false.; xfade_n = 0
    mhd3d_yaw = 28.0_dp; mhd3d_pitch = 22.0_dp
    endless = .false.
    if (nframes_opt > 0) then
      total_frames = nframes_opt
      act_frames = merge(nframes_opt, max(4, nframes_opt / ART_NUM_ACTS), lock_init)
    else if (dur_explicit) then
      total_frames = max(1, target_fps * dur_sec)
      act_frames = merge(total_frames, max(12, target_fps * act_sec), lock_init)
    else if (is_headless .or. color_mode == MODE_PLAIN .or. &
             len_trim(cap_path) > 0 .or. len_trim(apng_out) > 0 .or. len_trim(gif_path) > 0) then
      act_frames = max(12, target_fps * act_sec)
      total_frames = ART_NUM_ACTS * act_frames
    else
      ! Interactive studio / gallery mode: run continuously until q or Ctrl-C.
      endless = .true.
      act_frames = max(12, target_fps * act_sec)
      total_frames = 0
    end if

    allocate(disp(w, h), disp_raw(w, h))
    disp = 0.0_sp; disp_raw = 0.0_sp
    px_w = w; px_h = h; is_hd_px = .false.
    can_studio_pal = (gfx_proto == GFX_HALF)
    prev_rgb_path = .false.
    if (vibe_mode .and. (.not. hud_set)) then
      caption_mode = ART_CAPTION_OFF
      hud_auto_hide = .true.
      hud_awake = 0
    else
      caption_mode = merge(ART_CAPTION_CONTROLS, ART_CAPTION_OFF, hud_on)
      hud_auto_hide = (.not. hud_set) .and. hud_on
      hud_awake = max(60, 4 * target_fps)
    end if
    paused = .false.
    single_step = .false.
    snap_req = .false.
    toast_msg = ''
    toast_frames = 0
    quit_now = .false.
    acts_shown = 0
    act_idx = 0
    snap_count = 0
    smoke_view = SMOKE_VIEW_DYE
    jump_act = 0
    if (start_act >= 1 .and. start_act <= ART_NUM_ACTS) jump_act = start_act
    auto_cycle = .not. lock_init
    if (menu_init .and. can_studio_pal .and. (.not. is_headless) .and. color_mode /= MODE_PLAIN) then
      call tui_palette_open(pstate, TUI_TAB_SCENES, max(1, jump_act), .true.)
    end if
    has_prev_mouse = .false.
    prev_gx = 0.5_sp; prev_gy = 0.5_sp
    do_apng = (len_trim(apng_out) > 0)
    show_part = part_init
    ast = status_ok()
    act_err = status_ok()
    mid_x = max(1, w / 2)
    cur_tid = THEME_AMBER
    call particles_init(pc, 180, w, h, 42_i64, max_age=150)

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        deallocate(disp, disp_raw); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
      if (endless .and. (.not. tty%raw_active)) then
        endless = .false.
        total_frames = ART_NUM_ACTS * act_frames
      end if
      if (gfx_proto == GFX_AUTO) then
        if (color_mode /= MODE_PLAIN .and. tty%raw_active) then
          call tty_probe_graphics(tty, output_unit, probe_kitty, probe_sixel)
          if (probe_kitty) then
            gfx_proto = GFX_KITTY
          else if (probe_sixel) then
            gfx_proto = GFX_SIXEL
          else
            gfx_proto = GFX_HALF
          end if
        else
          gfx_proto = GFX_HALF
        end if
        can_studio_pal = (gfx_proto == GFX_HALF)
      end if
      if (color_mode /= MODE_PLAIN) then
        if (gfx_proto == GFX_KITTY .or. gfx_proto == GFX_SIXEL) then
          win_pw = w * 9
          win_ph = max(1, h / 2) * 18
          got_px = .false.
          if (tty%raw_active) then
            call tty_query_pixel_size(tty, output_unit, q_pw, q_ph, got_px)
            if (got_px) then
              win_pw = q_pw
              win_ph = q_ph
              can_xtwinops = .true.
            end if
          end if
          call perf_resolve_canvas(gov%tier, gfx_proto == GFX_SIXEL, win_pw, win_ph, &
               is_ssh, px_w, px_h)
          is_hd_px = (px_w /= w .or. px_h /= h)
        end if
        allocate(rgb_act(3, px_w, px_h))
        if (vibe_mode) then
          allocate(prev_rgb(3, px_w, px_h))
          prev_rgb = 0
        end if
      end if
    end if
    if (do_apng) then
      call apng_begin(aw, trim(apng_out), w, h, 2, min(30, target_fps), ast)
      if (.not. status_is_ok(ast)) then
        if (.not. is_headless) then
          call tty_restore(tty, output_unit); call renderer_destroy(r)
        end if
        deallocate(disp, disp_raw); write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    cur_fps = max(1, target_fps)
    target_dt_s = 1.0_dp / real(cur_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    vibe_seed = merge(2026_i64, max(1_i64, c_run0), is_headless)

    f = 0
    do while ((endless .or. f < total_frames) .and. (.not. quit_now))
      if (jump_act >= 1 .and. jump_act <= ART_NUM_ACTS) then
        act_idx = jump_act
        jump_act = 0
      else if ((.not. auto_cycle) .and. acts_shown > 0) then
        ! Stay on the locked scene with a fresh seed after a transient climax.
        act_idx = max(1, act_idx)
      else if (vibe_mode) then
        if (vibe_pos >= vibe_deck_n) then
          vibe_cycle = vibe_cycle + 1
          if (vibe_cycle == 1) then
            call art_vibe_deck_mood(vibe_mood, vibe_cycle, vibe_seed, vibe_deck, vibe_deck_n)
          else
            call art_vibe_deck_mood(vibe_mood, vibe_cycle, vibe_seed, vibe_deck, vibe_deck_n, &
                 prev_last=vibe_deck(max(1, vibe_deck_n)))
          end if
          vibe_pos = 1
        else
          vibe_pos = vibe_pos + 1
        end if
        act_idx = vibe_deck(vibe_pos)
      else
        act_idx = act_idx + 1
      end if
      acts_shown = acts_shown + 1
      act = art_get_act(act_idx)
      active_scene_num = modulo(act_idx - 1, ART_NUM_ACTS) + 1
      seed_act = art_act_seed(acts_shown + active_scene_num - 1)
      if (acts_shown == 1 .and. has_override_tid) then
        cur_tid = override_tid
      else
        cur_tid = act%theme_id
      end if
      if (.not. is_headless) then
        call renderer_set_theme(r, cur_tid, rst)
        call renderer_clear_persist(r)
        if (.not. afterglow_explicit) then
          if (display_prof == DISPLAY_CRT .or. auto_cycle) then
            call renderer_set_decay(r, min(0.99_sp, exp(-1000.0_sp / &
                 (real(target_fps, sp) * palette_default_afterglow_ms(cur_tid)))))
          else
            call renderer_set_decay(r, 0.0_sp)
          end if
        end if
      end if
      call particles_destroy(pc)
      call particles_init(pc, 180, w, h, seed_act, max_age=150)

      w_steps = act%warmup_steps
      lift_step = 0
      eye_lift = 0.0_sp
      has_prev_mouse = .false.
      if (is_headless) w_steps = min(w_steps, max(2, act_frames / 2))

      select case (act%solver_kind)
      case (ART_ACT_SMOKE)
        call smoke_init(s_smoke, w, h, 1.0_sp / real(h, sp), 0.025_sp, BC_WALL, &
             ADV_MACCORMACK, PRES_EXACT_DCT, rst, seed=seed_act)
        if (status_is_ok(rst)) then
          call smoke_init_plume(s_smoke, seed_act)
          do ws = 1, w_steps; call smoke_step(s_smoke); end do
        end if
      case (ART_ACT_KH)
        call kh_init(s_kh, w, h, 0.04_dp, 0.008_sp, rst, nu=1.0e-4_sp, delta=0.045_dp, seed=seed_act)
        if (status_is_ok(rst)) then
          call kh_init_shear(s_kh, eps_amp=0.065_dp, seed=seed_act)
          do ws = 1, w_steps; call kh_step(s_kh); end do
        end if
      case (ART_ACT_THERMAL)
        call convect_init(s_therm, w, h, 1.2e5_dp, 0.7_dp, 0.025_sp, ADV_MACCORMACK, &
             rst, seed=seed_act)
        if (status_is_ok(rst)) then
          call convect_init_thermal_preset(s_therm, seed_act)
          do ws = 1, w_steps; call convect_step(s_therm); end do
        end if
      case (ART_ACT_CLOUDS)
        call moist_init(s_cloud, w, h, 4000.0_sp, 2.5_sp, ADV_MACCORMACK, rst, seed=seed_act)
        if (status_is_ok(rst)) then
          call moist_init_clouds(s_cloud, seed_act, warm_rain=.true., diurnal=.true.)
          s_cloud%diurnal_period_s = 1200.0_dp
          do ws = 1, w_steps; call moist_step(s_cloud); end do
        end if
      case (ART_ACT_RT)
        call rt_init(s_rt, w, h, 0.30_dp, 9.81_dp, 1.4e-4_dp, &
             min(0.004_dp, 0.35_dp / real(max(32, h), dp)), rst)
        if (status_is_ok(rst)) then
          call rt_init_multimode(s_rt, seed=seed_act)
          do ws = 1, w_steps; call rt_step(s_rt); end do
        end if
      case (ART_ACT_FUJIWHARA)
        call vort_init(s_vort, w, h, 6.283185307179586_dp, 0.0_dp, 1.5e-3_dp, 0.0_dp, &
             0.015_dp, rst)
        if (status_is_ok(rst)) then
          call vort_init_fujiwhara_preset(s_vort, sep_ratio=2.5_dp, amp_in=10.0_dp)
          do ws = 1, w_steps; call vort_step(s_vort); end do
        end if
      case (ART_ACT_KARMAN)
        call karman_init(s_karm, w, h, 100.0_dp, max(4.0_dp, 0.14_dp * real(h, dp)), &
             rst, asym_cells=0.40_dp)
        if (status_is_ok(rst)) then
          do ws = 1, w_steps; call karman_step(s_karm); end do
        end if
      case (ART_ACT_CYCLONE)
        call vort_init(s_vort, w, h, 6.283185307179586_dp, 2.2_dp, 1.5e-3_dp, 0.0_dp, &
             0.02_dp, rst)
        if (status_is_ok(rst)) then
          call vort_init_cyclone_preset(s_vort)
          do ws = 1, w_steps; call vort_step(s_vort); end do
        end if
      case (ART_ACT_GYRE)
        nu_lbm = 3.14159265358979323846_dp / real(h + 1, dp)
        tau_f = min(0.005_dp, 0.12_dp * nu_lbm, 0.25_dp * nu_lbm * nu_lbm / 2.0e-3_dp)
        call gyre_init(s_gyre, w, h, 3.14159265358979323846_dp, 18.0_dp, 0.18_dp, &
             2.0e-3_dp, 11.0_dp, tau_f, rst, forcing_kind=GYRE_FORCING_DOUBLE, nonlinear=.true.)
        if (status_is_ok(rst)) then
          call gyre_init_double_gyre(s_gyre)
          do ws = 1, w_steps; call gyre_step(s_gyre); end do
        end if
      case (ART_ACT_JUPITER)
        nu_lbm = 6.283185307179586_dp / real(h, dp)
        tau_f = min(0.005_dp, 0.30_dp * nu_lbm / 5.0_dp, &
                    1.5_dp / max(1.0_dp, 28.0_dp * real(w, dp) / real(h, dp)))
        call jupiter_init(s_jup, w, h, 6.283185307179586_dp, 28.0_dp, 0.0_dp, &
             0.9375_dp * nu_lbm**4, tau_f, rst)
        if (status_is_ok(rst)) then
          call jupiter_init_great_red_spot(s_jup, seed_act)
          do ws = 1, w_steps; call jupiter_step(s_jup); end do
        end if
      case (ART_ACT_SWE)
        nu_lbm = 6.283185307179586_dp / real(h, dp)
        tau_f = min(0.008_dp, 0.45_dp * nu_lbm / sqrt(9.81_dp * 1.5_dp))
        call swe_init(s_swe, w, h, 6.283185307179586_dp, 1.0_dp, 9.81_dp, 2.0_dp, &
             4.0e-4_dp, tau_f, rst)
        if (status_is_ok(rst)) then
          call swe_init_preset(s_swe)
          do ws = 1, w_steps; call swe_step(s_swe); end do
        end if
      case (ART_ACT_LBM)
        ! Act XII: P39 long-persistence Lattice Boltzmann thermal plumes.
        nu_lbm = max(0.008_dp, 0.08_dp * real(h, dp) * sqrt(0.7_dp / 3.5e4_dp))
        kap_lbm = nu_lbm / 0.7_dp
        tau_f = max(0.525_dp, 3.0_dp * nu_lbm + 0.5_dp)
        tau_t = max(0.525_dp, 3.0_dp * kap_lbm + 0.5_dp)
        call lbm_init(s_lbm, w, h, tau_f, LBM_BC_CAVITY_THERMAL, rst, &
             thermal_on=.true., tau_t=tau_t, seed=seed_act)
        if (status_is_ok(rst)) then
          call lbm_init_thermal_plumes(s_lbm, 3.5e4_dp, 0.7_dp, seed=seed_act)
          do ws = 1, w_steps
            do s = 1, 4; call lbm_step(s_lbm); end do
          end do
        end if
      case (ART_ACT_LAVA)
        call lava_init(s_lava, w, h, seed_act, rst)
        if (status_is_ok(rst)) then
          do ws = 1, w_steps
            call lava_step(s_lava, rst)
            if (.not. status_is_ok(rst)) then
              call lava_destroy(s_lava)
              exit
            end if
          end do
        end if
      case (ART_ACT_VORTEX3D)
        n3_grid = perf_tier_grid3d_n(gov%tier, w <= 80 .or. is_headless)
        call fluid3d_init(s_3d, n3_grid, n3_grid, n3_grid, 0.62_dp, FLUID3D_BC_PERIODIC, rst)
        if (status_is_ok(rst)) then
          call fluid3d_init_vortex_rings(s_3d, seed_act)
          do ws = 1, w_steps
            call fluid3d_step(s_3d)
          end do
        end if
      case (ART_ACT_EULER)
        call euler_init(s_euler, w, h, 2.0_dp, max(0.5_dp, 2.0_dp * real(h, dp) / real(max(1, w), dp)), &
             1.4_dp, EULER_BC_SUPERSONIC_IN, EULER_BC_WALL, rst)
        if (status_is_ok(rst)) then
          call euler_init_bow_shock(s_euler, 3.0_dp)
          s_euler%view_mode = EULER_VIEW_SCHLIEREN
          do ws = 1, w_steps
            call euler_step(s_euler, 0.020_dp)
          end do
        end if
      case (ART_ACT_MHD)
        call mhd_init(s_mhd, w, h, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, MHD_BC_PERIODIC, MHD_BC_PERIODIC, rst)
        if (status_is_ok(rst)) then
          call mhd_init_orszag_tang(s_mhd)
          s_mhd%view_mode = MHD_VIEW_PLASMA
          do ws = 1, w_steps
            call mhd_step(s_mhd, 0.015_dp)
          end do
        end if
      case (ART_ACT_BAROCLINIC)
        call earth_init(s_baro, 192, 96, seed_act, rst)
        if (status_is_ok(rst)) then
          call earth_set_camera(s_baro, lon_deg=-30.0_dp, lat_deg=36.0_dp, zoom_factor=1.08_dp)
          if (vibe_mode) s_baro%spin_dps = 0.16_dp
          call earth_enable_prognostic(s_baro, 'baroclinic', rst, pre_days=merge(2.0_dp, 10.0_dp, is_headless))
          if (status_is_ok(rst)) then
            s_baro%layer = merge(EARTH_LAYER_PV, EARTH_LAYER_TEMP, mod(acts_shown, 2) == 0)
            do ws = 1, max(1, min(w_steps, 4))
              call earth_step(s_baro)
            end do
          end if
        end if
      case (ART_ACT_EULER3D)
        n3_grid = perf_tier_grid3d_n(gov%tier, w <= 80 .or. is_headless)
        call euler3d_init(s_eu3d, n3_grid, n3_grid, n3_grid, &
             1.0_dp, 1.0_dp, 1.0_dp, 1.4_dp, &
             EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, rst)
        if (status_is_ok(rst)) then
          call euler3d_init_blast(s_eu3d)
          s_eu3d%view_mode = EULER3D_VIEW_SCHLIEREN
          do ws = 1, w_steps
            call euler3d_step(s_eu3d, 0.012_dp)
          end do
        end if
      case (ART_ACT_EARTH_BLUE)
        call earth_init(s_baro, 240, 120, seed_act, rst)
        if (status_is_ok(rst)) then
          call scene_read(s_wpack, 'scenarios/global_weather_sample', wst)
          if (status_is_ok(wst)) then
            if (s_wpack%nfields >= 4) then
              call earth_attach_atmosphere(s_baro, s_wpack%data(:, :, 1, 1), s_wpack%data(:, :, 2, 1), &
                   s_wpack%data(:, :, 3, 1), s_wpack%data(:, :, 4, 1), 'Open-Meteo Global', wst, &
                   nodata=s_wpack%nodata_value, south_to_north=.true.)
            end if
            call scene_destroy(s_wpack)
          end if
          call earth_set_camera(s_baro, lon_deg=real(mod(acts_shown * 53, 360) - 180, dp), &
               lat_deg=18.0_dp, zoom_factor=1.06_dp)
          s_baro%sun_lon_deg = modulo(s_baro%cam_lon_deg - 48.0_dp + 180.0_dp, 360.0_dp) - 180.0_dp
          s_baro%auto_spin = .true.
          if (vibe_mode) s_baro%spin_dps = 0.16_dp
          s_baro%layer = EARTH_LAYER_WIND
          do ws = 1, max(1, min(w_steps, 6))
            call earth_step(s_baro)
          end do
        end if
      case (ART_ACT_EARTH_EQUAL)
        call earth_init(s_baro, 240, 120, seed_act, rst)
        if (status_is_ok(rst)) then
          s_baro%proj = EARTH_PROJ_EQUAL_EARTH
          call earth_enable_prognostic(s_baro, 'baroclinic', rst, pre_days=merge(2.0_dp, 12.0_dp, is_headless))
          if (status_is_ok(rst)) then
            select case (mod(acts_shown, 3))
            case (0); s_baro%layer = EARTH_LAYER_TEMP
            case (1); s_baro%layer = EARTH_LAYER_PV
            case default; s_baro%layer = EARTH_LAYER_WIND
            end select
            s_baro%show_contours = .true.
            do ws = 1, max(1, min(w_steps, 4))
              call earth_step(s_baro)
            end do
          end if
        end if
      case (ART_ACT_MHD3D)
        mhd3d_n = perf_tier_grid3d_n(gov%tier, w <= 80 .or. is_headless)
        call mhd3d_init(s_mhd3d, mhd3d_n, mhd3d_n, mhd3d_n, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, rst)
        if (status_is_ok(rst)) then
          call mhd3d_init_blast(s_mhd3d)
          mhd3d_yaw = real(mod(acts_shown * 41, 360), dp)
          mhd3d_pitch = 22.0_dp
          do ws = 1, w_steps
            dt_mhd3d = mhd3d_suggest_dt(s_mhd3d, 0.32_dp)
            call mhd3d_step(s_mhd3d, dt_mhd3d, .true.)
          end do
        end if
      case (ART_ACT_EARTH_AURORA)
        call earth_init(s_baro, 240, 120, seed_act, rst)
        if (status_is_ok(rst)) then
          call earth_set_camera(s_baro, lon_deg=-15.0_dp, lat_deg=54.0_dp, zoom_factor=1.10_dp)
          s_baro%sun_lon_deg = 165.0_dp
          s_baro%sun_lat_deg = -14.0_dp
          s_baro%auto_spin = .true.
          if (vibe_mode) s_baro%spin_dps = 0.16_dp
          s_baro%layer = EARTH_LAYER_WIND
          call earth_trigger_disaster(s_baro, EARTH_DIS_SOLAR, -15.0_dp, 68.0_dp)
          do ws = 1, max(1, min(w_steps, 6))
            call earth_step(s_baro)
          end do
        end if
      case (ART_ACT_RUNUP)
        call shore_init(s_shore, w, h, 2400.0_dp, 9.81_dp, 0.02_dp, &
             SHORE_BC_WALL, SHORE_BC_WALL, rst)
        if (status_is_ok(rst)) then
          call shore_init_coastal_preset(s_shore)
          do ws = 1, w_steps
            call shore_step(s_shore, 0.40_dp)
          end do
        end if
      case (ART_ACT_EARTH_STORM)
        call earth_init(s_baro, 240, 120, seed_act, rst)
        if (status_is_ok(rst)) then
          call hurdat_read_file('scenarios/hurdat2_legends.txt', s_harc, wst)
          if (status_is_ok(wst)) then
            h_idx = hurdat_find_storm(s_harc, 'KATRINA')
            if (h_idx > 0) then
              call earth_attach_hurdat(s_baro, s_harc%storms(h_idx), wst, start_idx=4, &
                   step_rate=merge(0.35_dp, 0.55_dp, vibe_mode))
            end if
            call hurdat_destroy(s_harc)
          end if
          if (.not. s_baro%has_hurdat) then
            call earth_trigger_disaster(s_baro, EARTH_DIS_HURRICANE, -86.0_dp, 26.0_dp)
            call earth_set_camera(s_baro, lon_deg=-84.0_dp, lat_deg=25.0_dp, zoom_factor=1.35_dp)
            s_baro%auto_spin = .false.
          else
            s_baro%cam_zoom = 1.35_dp
          end if
          s_baro%sun_lon_deg = -75.0_dp
          do ws = 1, max(1, min(w_steps, 5))
            call earth_step(s_baro)
          end do
        end if
      case (ART_ACT_GRAYSCOTT)
        call perf_tier_gs_dims(gov%tier, w, h, gs_nx, gs_ny, gs_warm)
        call gs_init(s_gs, gs_nx, gs_ny, seed_act, rst)
        if (status_is_ok(rst)) then
          call gs_step(s_gs, merge(18, gs_warm, is_headless .and. len_trim(cap_path) == 0))
        end if
      case (ART_ACT_BLACKHOLE)
        call bh_init(s_bh, seed_act)
        do ws = 1, max(1, min(w_steps, 4))
          call bh_step(s_bh)
        end do
      case (ART_ACT_SKY)
        call sky_init(s_sky, seed_act)
        do ws = 1, max(1, min(w_steps, 4))
          call sky_step(s_sky)
        end do
      case (ART_ACT_NIGHTSKY)
        call nightsky_init(s_night, seed_act)
        do ws = 1, max(1, min(w_steps, 4))
          call nightsky_step(s_night)
        end do
      case (ART_ACT_OCEAN)
        call ocean_init(s_ocean, seed_act)
        do ws = 1, max(1, min(w_steps, 4))
          call ocean_step(s_ocean)
        end do
      end select

      if (.not. status_is_ok(rst)) then
        act_err = rst
        quit_now = .true.
        exit
      end if

      select case (act%solver_kind)
      case (ART_ACT_SKY);       want_snd_mood = AUDIO_MOOD_SKY
      case (ART_ACT_NIGHTSKY);  want_snd_mood = AUDIO_MOOD_NIGHTSKY
      case (ART_ACT_OCEAN);     want_snd_mood = AUDIO_MOOD_OCEAN
      case (ART_ACT_BLACKHOLE, ART_ACT_MHD3D, ART_ACT_EARTH_AURORA); want_snd_mood = AUDIO_MOOD_COSMOS
      case default;             want_snd_mood = AUDIO_MOOD_ZEN
      end select
      if (sound_on .and. (.not. is_headless) .and. want_snd_mood /= cur_snd_mood) then
        call audio_generate_wav(trim(snd_wav), want_snd_mood, seed_act, 16.0_sp, rst)
        if (status_is_ok(rst)) then
          call tty_sound_start(trim(snd_wav), trim(snd_pid))
          cur_snd_mood = want_snd_mood
        end if
      end if

      ! Rebase per-act pacing clock after warmup so frame pacing never fast-forwards.
      ! In live/adaptive gallery runs, each act uses its physics-matched dwell budget.
      if (nframes_opt > 0) then
        eff_act_frames = act_frames
      else
        eff_act_frames = art_act_frames(act, act_sec, target_fps)
      end if
      call activity_reset(tr)
      early_fade = .false.
      call system_clock(c_target)
      next_act = .false.
      act_part = show_part .or. (act%solver_kind == ART_ACT_GYRE) .or. &
                 (act%solver_kind == ART_ACT_JUPITER)
      f_act = 0
      hud_awake = merge(0, max(60, 4 * target_fps), vibe_mode .and. (.not. hud_set))
      do while (f_act < eff_act_frames .or. &
                (endless .and. (.not. auto_cycle) .and. (.not. act%is_transient)))
        if (((.not. endless) .and. f >= total_frames) .or. quit_now .or. next_act) exit

        single_step = .false.
        snap_req = .false.
        got_key = .false.; key_code = 0
        was_open = pstate%open
        if (live_keys .and. (.not. is_headless) .and. tty%raw_active) then
          if (can_xtwinops .and. (gfx_proto == GFX_SIXEL .or. gfx_proto == GFX_KITTY) .and. &
              f > 0 .and. mod(f, 45) == 0) then
            call tty_request_pixel_size(tty, output_unit)
          end if
          do ws = 1, 32
            call tty_poll_event(tty, ev)
            if (ev%kind == EV_RESIZE) then
              if (abs(ev%mouse_col - win_pw) >= 8 .or. abs(ev%mouse_row - win_ph) >= 8) then
                win_pw = ev%mouse_col; win_ph = ev%mouse_row
                if (gfx_proto == GFX_KITTY .or. gfx_proto == GFX_SIXEL) then
                  call perf_resolve_canvas(gov%tier, gfx_proto == GFX_SIXEL, win_pw, win_ph, &
                       is_ssh, new_pw, new_ph)
                  if (new_pw /= px_w .or. new_ph /= px_h) then
                    px_w = new_pw; px_h = new_ph
                    is_hd_px = (px_w /= w .or. px_h /= h)
                    if (allocated(rgb_act)) deallocate(rgb_act)
                    allocate(rgb_act(3, px_w, px_h))
                    if (allocated(prev_rgb)) then
                      deallocate(prev_rgb)
                      allocate(prev_rgb(3, px_w, px_h))
                      prev_rgb = 0; has_prev_rgb = .false.
                    end if
                  end if
                end if
              end if
            else if (ev%kind == EV_KEY) then
              got_key = .true.; key_code = ev%key_code
              hud_awake = max(60, 4 * target_fps)
              exit
            else if (ev%kind == EV_MOUSE) then
              hud_awake = max(60, 4 * target_fps)
              if (ev%mouse_press .and. iand(ev%mouse_btn, 64) == 0 .and. &
                  iand(ev%mouse_btn, 3) /= 3) then
                if (pstate%open) then
                  ! Clicking inside/outside the floating Command Palette.
                  if (iand(ev%mouse_btn, 32) == 0) then
                    call tui_palette_hit_test(pstate, ev%mouse_col, ev%mouse_row, w, r%nrows, &
                         .true., tui_act, tui_val)
                    call apply_studio_tui_action(tui_act, tui_val, pstate, r, target_fps, &
                         active_scene_num, cur_tid, act_part, show_part, auto_cycle, paused, &
                         jump_act, next_act, toast_msg, toast_frames, &
                       display_prof, afterglow_explicit, apply_live_theme_decay, apply_live_display_optics)
                    if (next_act) exit
                  end if
                  has_prev_mouse = .false.
                else if (ev%mouse_row >= r%nrows + 1 .and. iand(ev%mouse_btn, 32) == 0) then
                  ! Clicking the bottom Studio Status Bar pills.
                  call tui_status_hit_test(ev%mouse_col, w, .true., tui_act)
                  call apply_studio_tui_action(tui_act, 0, pstate, r, target_fps, &
                       active_scene_num, cur_tid, act_part, show_part, auto_cycle, paused, &
                       jump_act, next_act, toast_msg, toast_frames, &
                       display_prof, afterglow_explicit, apply_live_theme_decay, apply_live_display_optics)
                  if (next_act) exit
                  has_prev_mouse = .false.
                else
                  gx = real(ev%mouse_col - 1, sp) / real(max(1, w - 1), sp)
                  gy = real(2 * (ev%mouse_row - 1), sp) / real(max(1, h - 1), sp)
                  if (has_prev_mouse) then
                    vx = 16.0_sp * (gx - prev_gx)
                    vy = 16.0_sp * (gy - prev_gy)
                  else
                    vx = 0.0_sp; vy = -1.2_sp
                  end if
                  select case (act%solver_kind)
                  case (ART_ACT_SMOKE)
                    call smoke_stir(s_smoke, gx, gy, vx, vy, paint_solid=(iand(ev%mouse_btn, 3) == 2))
                  case (ART_ACT_KH)
                    call kh_stir(s_kh, gx, gy, vx, vy)
                  case (ART_ACT_RT)
                    call rt_stir(s_rt, gx, gy, vx, vy)
                  case (ART_ACT_FUJIWHARA, ART_ACT_CYCLONE)
                    call vort_stir(s_vort, gx, gy, merge(-1.0_sp, 1.0_sp, iand(ev%mouse_btn, 3) == 2))
                  case (ART_ACT_GYRE)
                    call gyre_stir(s_gyre, gx, gy, merge(-1.0_sp, 1.0_sp, iand(ev%mouse_btn, 3) == 2))
                  case (ART_ACT_JUPITER)
                    call jupiter_stir(s_jup, gx, gy, merge(-1.0_sp, 1.0_sp, iand(ev%mouse_btn, 3) == 2))
                  case (ART_ACT_SWE)
                    call swe_stir(s_swe, gx, gy, merge(-1.0_sp, 1.0_sp, iand(ev%mouse_btn, 3) == 2))
                  case (ART_ACT_LAVA)
                    call lava_stir(s_lava, gx, 1.0_sp - gy, &
                         merge(1.2_sp, -1.2_sp, iand(ev%mouse_btn, 3) == 2))
                  case (ART_ACT_VORTEX3D)
                    ! A button press alone has no drag delta. Do not apply the
                    ! default stirring impulse as a sudden change in pitch.
                    if (has_prev_mouse) then
                      if (lift_step /= 0) call renderer_invalidate(r)
                      lift_step = 0
                      eye_lift = 0.0_sp
                      call fluid3d_orbit(s_3d, 0.16_sp * vx, 0.12_sp * vy)
                    end if
                  case (ART_ACT_EULER)
                    call euler_stir(s_euler, gx, gy, merge(1.5_sp, 1.0_sp, iand(ev%mouse_btn, 3) == 2))
                  case (ART_ACT_MHD)
                    call mhd_stir(s_mhd, gx, 1.0_sp - gy, merge(-1.4_sp, 1.4_sp, iand(ev%mouse_btn, 3) == 2))
                  case (ART_ACT_BAROCLINIC, ART_ACT_EARTH_BLUE, ART_ACT_EARTH_EQUAL, &
                        ART_ACT_EARTH_AURORA, ART_ACT_EARTH_STORM)
                    s_baro%auto_spin = .false.
                    s_baro%cam_lon_deg = modulo(s_baro%cam_lon_deg + real(vx, dp) * 4.0_dp + 180.0_dp, &
                                                360.0_dp) - 180.0_dp
                    s_baro%cam_lat_deg = max(-85.0_dp, min(85.0_dp, s_baro%cam_lat_deg - real(vy, dp) * 3.0_dp))
                  case (ART_ACT_RUNUP)
                    call shore_stir(s_shore, gx, gy, merge(1.5_sp, -1.5_sp, iand(ev%mouse_btn, 3) == 2))
                  case (ART_ACT_GRAYSCOTT)
                    call gs_stir(s_gs, gx, gy, merge(-1.0_sp, 1.0_sp, iand(ev%mouse_btn, 3) == 2))
                  case (ART_ACT_BLACKHOLE)
                    call bh_orbit(s_bh, 0.08_sp * vx, -0.04_sp * vy)
                  case (ART_ACT_SKY)
                    call sky_pan(s_sky, 0.08_sp * vx, -0.04_sp * vy)
                  case (ART_ACT_NIGHTSKY)
                    call nightsky_pan(s_night, 0.08_sp * vx, -0.04_sp * vy)
                  case (ART_ACT_OCEAN)
                    call ocean_pan(s_ocean, 0.08_sp * vx, -0.04_sp * vy)
                  case (ART_ACT_EULER3D)
                    call euler3d_orbit(s_eu3d, 0.16_sp * vx, 0.12_sp * vy)
                  case (ART_ACT_MHD3D)
                    mhd3d_yaw = modulo(mhd3d_yaw + real(vx, dp) * 6.0_dp, 360.0_dp)
                    mhd3d_pitch = max(-65.0_dp, min(65.0_dp, mhd3d_pitch - real(vy, dp) * 4.0_dp))
                  end select
                  prev_gx = gx; prev_gy = gy; has_prev_mouse = .true.
                end if
              else
                has_prev_mouse = .false.
              end if
            else
              exit
            end if
          end do
        end if
        if (got_key) then
          if (pstate%open) then
            if (key_code == 3) then
              quit_now = .true.; exit
            end if
            call tui_palette_handle_key(pstate, key_code, .true., tui_act, tui_val)
            call apply_studio_tui_action(tui_act, tui_val, pstate, r, target_fps, &
                 active_scene_num, cur_tid, act_part, show_part, auto_cycle, paused, &
                 jump_act, next_act, toast_msg, toast_frames, &
                       display_prof, afterglow_explicit, apply_live_theme_decay, apply_live_display_optics)
            if (next_act) exit
          else
            key_code = normalize_key_lower(key_code)
            if (key_code == iachar('q') .or. key_code == 3 .or. key_code == KEY_ESC) then
              quit_now = .true.; exit
            else if ((key_code == KEY_TAB .or. key_code == iachar('/')) .and. can_studio_pal) then
              call tui_palette_open(pstate, TUI_TAB_SCENES, active_scene_num, .true.)
            else if (key_code == iachar('?') .and. can_studio_pal) then
              call tui_palette_open(pstate, TUI_TAB_HELP, active_scene_num, .true.)
            else if (key_code == 12 .and. (.not. is_headless) .and. can_xtwinops) then
              call tty_request_pixel_size(tty, output_unit)
              toast_msg = 'window refreshed'
              toast_frames = 35
            else if ((act%solver_kind == ART_ACT_SKY .or. act%solver_kind == ART_ACT_NIGHTSKY .or. &
                      act%solver_kind == ART_ACT_OCEAN) .and. &
                     any(key_code == [KEY_LEFT, KEY_RIGHT, KEY_UP, KEY_DOWN])) then
              select case (act%solver_kind)
              case (ART_ACT_SKY)
                select case (key_code)
                case (KEY_LEFT);  call sky_pan(s_sky, -0.10_sp, 0.0_sp)
                case (KEY_RIGHT); call sky_pan(s_sky,  0.10_sp, 0.0_sp)
                case (KEY_UP);    call sky_pan(s_sky,  0.0_sp,  0.06_sp)
                case (KEY_DOWN);  call sky_pan(s_sky,  0.0_sp, -0.06_sp)
                end select
              case (ART_ACT_NIGHTSKY)
                select case (key_code)
                case (KEY_LEFT);  call nightsky_pan(s_night, -0.10_sp, 0.0_sp)
                case (KEY_RIGHT); call nightsky_pan(s_night,  0.10_sp, 0.0_sp)
                case (KEY_UP);    call nightsky_pan(s_night,  0.0_sp,  0.06_sp)
                case (KEY_DOWN);  call nightsky_pan(s_night,  0.0_sp, -0.06_sp)
                end select
              case default
                select case (key_code)
                case (KEY_LEFT);  call ocean_pan(s_ocean, -0.10_sp, 0.0_sp)
                case (KEY_RIGHT); call ocean_pan(s_ocean,  0.10_sp, 0.0_sp)
                case (KEY_UP);    call ocean_pan(s_ocean,  0.0_sp,  0.05_sp)
                case (KEY_DOWN);  call ocean_pan(s_ocean,  0.0_sp, -0.05_sp)
                end select
              end select
            else if (key_code == iachar('n') .or. key_code == KEY_RIGHT) then
              jump_act = modulo(active_scene_num, ART_NUM_ACTS) + 1
              next_act = .true.; exit
            else if (key_code == iachar('b') .or. key_code == KEY_LEFT) then
              jump_act = modulo(active_scene_num - 2, ART_NUM_ACTS) + 1
              next_act = .true.; exit
            else if (key_code == iachar('a')) then
              auto_cycle = .not. auto_cycle
              toast_msg = merge('auto-cycle: on ', 'scene locked   ', auto_cycle)
              toast_frames = 45
            else if (key_code == iachar('g') .and. vibe_mode) then
              vibe_mood = mod(vibe_mood, VIBE_NUM_MOODS) + 1
              vibe_cycle = 0
              vibe_pos = ART_NUM_ACTS
              vibe_deck_n = ART_NUM_ACTS
              toast_msg = 'vibe mood: ' // trim(vibe_mood_name(vibe_mood))
              toast_frames = 55
              next_act = .true.; exit
            else if (act%solver_kind == ART_ACT_VORTEX3D .and. &
                     any(key_code == [iachar('f'), iachar('i'), iachar('k'), iachar('z')])) then
              select case (key_code)
              case (iachar('f'))
                s_3d%auto_orbit = .not. s_3d%auto_orbit
                lift_step = 0
                toast_msg = merge('orbit on   ', 'view fixed ', s_3d%auto_orbit)
              case (iachar('z'))
                lift_step = 0
                toast_msg = 'view centered'
              case default
                s_3d%auto_orbit = .false.
                lift_step = max(-lift_limit, min(lift_limit, lift_step + merge(1, -1, key_code == iachar('i'))))
                write(toast_msg, '(a,i0,a)') 'lift ', lift_step, '  z center  f orbit'
              end select
              eye_lift = FLUID3D_MAX_LIFT * real(lift_step, sp) / real(lift_limit, sp)
              if (lift_step == 0) call renderer_invalidate(r)
              toast_frames = 45
            else if (key_code == iachar('r')) then
              jump_act = active_scene_num
              next_act = .true.
              toast_msg = 'scene reset'
              toast_frames = 40
              exit
            else if (key_code == iachar('[')) then
              if (act%solver_kind == ART_ACT_SKY) then
                s_sky%playback_speed = max(0.25_sp, s_sky%playback_speed * 0.5_sp)
                write(toast_msg, '(a,f5.2,a)') 'sky speed: ', s_sky%playback_speed, 'x'
              else if (act%solver_kind == ART_ACT_NIGHTSKY) then
                s_night%playback_speed = max(0.25_sp, s_night%playback_speed * 0.5_sp)
                write(toast_msg, '(a,f5.2,a)') 'aurora speed: ', s_night%playback_speed, 'x'
              else if (act%solver_kind == ART_ACT_OCEAN) then
                s_ocean%playback_speed = max(0.25_sp, s_ocean%playback_speed * 0.5_sp)
                write(toast_msg, '(a,f5.2,a)') 'wave speed: ', s_ocean%playback_speed, 'x'
              else
                cur_fps = step_studio_fps(cur_fps, -1)
                target_dt_s = 1.0_dp / real(cur_fps, dp)
                write(toast_msg, '(a,i0,a)') 'speed: ', cur_fps, ' fps'
              end if
              toast_frames = 40
            else if (key_code == iachar(']')) then
              if (act%solver_kind == ART_ACT_SKY) then
                s_sky%playback_speed = min(64.0_sp, s_sky%playback_speed * 2.0_sp)
                write(toast_msg, '(a,f5.2,a)') 'sky speed: ', s_sky%playback_speed, 'x'
              else if (act%solver_kind == ART_ACT_NIGHTSKY) then
                s_night%playback_speed = min(32.0_sp, s_night%playback_speed * 2.0_sp)
                write(toast_msg, '(a,f5.2,a)') 'aurora speed: ', s_night%playback_speed, 'x'
              else if (act%solver_kind == ART_ACT_OCEAN) then
                s_ocean%playback_speed = min(32.0_sp, s_ocean%playback_speed * 2.0_sp)
                write(toast_msg, '(a,f5.2,a)') 'wave speed: ', s_ocean%playback_speed, 'x'
              else
                cur_fps = step_studio_fps(cur_fps, 1)
                target_dt_s = 1.0_dp / real(cur_fps, dp)
                write(toast_msg, '(a,i0,a)') 'speed: ', cur_fps, ' fps'
              end if
              toast_frames = 40
            else if (key_code >= iachar('1') .and. key_code <= iachar('9')) then
              jump_act = min(ART_NUM_ACTS, key_code - iachar('0'))
              next_act = .true.; exit
            else if (key_code == iachar('0')) then
              jump_act = min(ART_NUM_ACTS, 10)
              next_act = .true.; exit
            else if (key_code == iachar('-')) then
              jump_act = min(ART_NUM_ACTS, 11)
              next_act = .true.; exit
            else if (key_code == iachar('=')) then
              jump_act = min(ART_NUM_ACTS, 12)
              next_act = .true.; exit
            else if (key_code == iachar('\')) then
              jump_act = ART_NUM_ACTS
              next_act = .true.; exit
            else if (key_code == iachar('p') .or. key_code == KEY_SPACE) then
              paused = .not. paused
            else if (key_code == iachar('.')) then
              single_step = .true.
            else if (key_code == iachar('m')) then
              if (act%solver_kind == ART_ACT_EULER) then
                s_euler%view_mode = mod(s_euler%view_mode, EULER_VIEW_PRESSURE) + 1
                select case (s_euler%view_mode)
                case (EULER_VIEW_SCHLIEREN); toast_msg = 'euler view: Schlieren'
                case (EULER_VIEW_DENSITY);   toast_msg = 'euler view: Density'
                case (EULER_VIEW_MACH);      toast_msg = 'euler view: Mach'
                case default;                toast_msg = 'euler view: Pressure'
                end select
                toast_frames = 40
              else if (act%solver_kind == ART_ACT_MHD) then
                s_mhd%view_mode = mod(s_mhd%view_mode, MHD_VIEW_DENSITY) + 1
                toast_msg = 'mhd view: ' // trim(mhd_view_name(s_mhd%view_mode))
                toast_frames = 40
              else if (act%solver_kind == ART_ACT_VORTEX3D) then
                if (s_3d%view_mode == FLUID3D_VIEW_QCRIT) then
                  call fluid3d_set_view(s_3d, FLUID3D_VIEW_EMISSION)
                  toast_msg = '3d view: volumetric emission'
                else
                  call fluid3d_set_view(s_3d, FLUID3D_VIEW_QCRIT)
                  toast_msg = '3d view: positive Q volume'
                end if
                toast_frames = 45
              else if (act%solver_kind == ART_ACT_SMOKE) then
                smoke_view = mod(smoke_view, SMOKE_VIEW_PRES) + 1
                toast_msg = 'view: ' // trim(smoke_view_name(smoke_view))
                toast_frames = 40
              else if (act%solver_kind == ART_ACT_BAROCLINIC .or. &
                       act%solver_kind == ART_ACT_EARTH_BLUE .or. &
                       act%solver_kind == ART_ACT_EARTH_EQUAL .or. &
                       act%solver_kind == ART_ACT_EARTH_AURORA .or. &
                       act%solver_kind == ART_ACT_EARTH_STORM) then
                s_baro%layer = mod(s_baro%layer, EARTH_NUM_LAYERS) + 1
                toast_msg = 'earth layer: ' // trim(earth_layer_name(s_baro%layer))
                toast_frames = 40
              else if (act%solver_kind == ART_ACT_SKY) then
                call sky_cycle_cloud_type(s_sky)
                toast_msg = 'clouds: ' // trim(sky_cloud_type_name(s_sky%cloud_type))
                toast_frames = 45
              else if (act%solver_kind == ART_ACT_NIGHTSKY) then
                call nightsky_cycle_aurora(s_night)
                toast_msg = 'aurora: ' // trim(nightsky_aurora_name(s_night%aurora_mode))
                toast_frames = 45
              else if (act%solver_kind == ART_ACT_OCEAN) then
                call ocean_cycle_sea(s_ocean)
                toast_msg = 'sea: ' // trim(ocean_sea_name(s_ocean%sea_state))
                toast_frames = 45
              else if (act%solver_kind == ART_ACT_EULER3D) then
                call euler3d_set_view(s_eu3d, mod(s_eu3d%view_mode, EULER3D_VIEW_MACH) + 1)
                select case (s_eu3d%view_mode)
                case (EULER3D_VIEW_SCHLIEREN); toast_msg = 'euler3d view: Schlieren'
                case (EULER3D_VIEW_DENSITY);   toast_msg = 'euler3d view: Density'
                case default;                  toast_msg = 'euler3d view: Mach'
                end select
                toast_frames = 40
              end if
            else if (key_code == iachar('l')) then
              if (act%solver_kind == ART_ACT_SKY) then
                call sky_cycle_scene(s_sky)
                toast_msg = 'scene: ' // trim(sky_scene_name(s_sky%scene_id))
              else if (act%solver_kind == ART_ACT_NIGHTSKY) then
                call nightsky_cycle_scene(s_night)
                toast_msg = 'scene: ' // trim(nightsky_scene_name(s_night%scene_id))
              else
                lic_on = .not. lic_on
                toast_msg = merge('flow LIC: on ', 'flow LIC: off', lic_on)
              end if
              toast_frames = 45
            else if (key_code == iachar('w') .and. act%solver_kind == ART_ACT_SKY) then
              call sky_cycle_wind(s_sky)
              write(toast_msg, '(a,f4.1,a)') 'sky wind: ', s_sky%wind_ms, ' m/s'
              toast_frames = 45
            else if (key_code == iachar('x') .and. (.not. is_headless)) then
              sound_on = .not. sound_on
              if (sound_on) then
                call audio_generate_wav(trim(snd_wav), want_snd_mood, seed_act, 16.0_sp, rst)
                if (status_is_ok(rst)) then
                  call tty_sound_start(trim(snd_wav), trim(snd_pid))
                  cur_snd_mood = want_snd_mood
                  toast_msg = 'sound: on (' // trim(audio_mood_name(want_snd_mood)) // ')'
                else
                  sound_on = .false.
                  toast_msg = 'sound: synth error'
                end if
              else
                call tty_sound_stop(trim(snd_pid), trim(snd_wav))
                cur_snd_mood = 0
                toast_msg = 'sound: muted'
              end if
              toast_frames = 50
            else if (key_code == iachar('c')) then
              contours_on = .not. contours_on
              toast_msg = merge('contours: on ', 'contours: off', contours_on)
              toast_frames = 45
            else if (key_code == iachar('e')) then
              shade_on = .not. shade_on
              toast_msg = merge('2.5D relief: on ', '2.5D relief: off', shade_on)
              toast_frames = 45
            else if (key_code == iachar('o')) then
              act_part = .not. act_part
              show_part = act_part
              toast_msg = merge('drifters: on ', 'drifters: off', act_part)
              toast_frames = 45
            else if (key_code == iachar('h')) then
              if (hud_auto_hide) then
                hud_auto_hide = .false.
                caption_mode = ART_CAPTION_CONTROLS
                toast_msg = 'hud: pinned studio bar'
              else if (caption_mode == ART_CAPTION_CONTROLS) then
                caption_mode = ART_CAPTION_PLACARD
                toast_msg = 'hud: equation placard'
              else if (caption_mode == ART_CAPTION_PLACARD) then
                caption_mode = ART_CAPTION_OFF
                toast_msg = 'hud: zen hidden (h/Tab to show)'
              else
                hud_auto_hide = .true.
                caption_mode = ART_CAPTION_CONTROLS
                hud_awake = max(60, 4 * target_fps)
                toast_msg = 'hud: auto-hide (4s)'
              end if
              toast_frames = 55
            else if (key_code == iachar('t') .and. (.not. is_headless)) then
              cur_tid = mod(cur_tid, NUM_THEMES) + 1
              call apply_live_theme_decay(r, cur_tid, target_fps)
              toast_msg = 'theme: ' // trim(palette_theme_name(cur_tid))
              toast_frames = 45
            else if (key_code == iachar('d') .and. (.not. is_headless)) then
              call apply_live_display_optics(r, target_fps, cur_tid)
              toast_msg = 'optics: ' // trim(display_profile_name(display_prof))
              toast_frames = 45
            else if (key_code == iachar('u') .and. (.not. is_headless)) then
              q_mode = mod(gov%mode + 1, NUM_QUALITY_MODES)
              call perf_gov_set_mode(gov, q_mode)
              if (gfx_proto == GFX_KITTY .or. gfx_proto == GFX_SIXEL) then
                call perf_resolve_canvas(gov%tier, gfx_proto == GFX_SIXEL, win_pw, win_ph, &
                     is_ssh, new_pw, new_ph)
                if (new_pw /= px_w .or. new_ph /= px_h) then
                  px_w = new_pw; px_h = new_ph
                  is_hd_px = (px_w /= w .or. px_h /= h)
                  if (allocated(rgb_act)) deallocate(rgb_act)
                  allocate(rgb_act(3, px_w, px_h))
                  if (allocated(prev_rgb)) then
                    deallocate(prev_rgb)
                    allocate(prev_rgb(3, px_w, px_h))
                    prev_rgb = 0; has_prev_rgb = .false.
                  end if
                end if
              end if
              toast_msg = 'quality: ' // trim(quality_mode_name(gov%mode)) // ' (' // &
                   trim(perf_tier_name(gov%tier)) // ')'
              toast_frames = 55
            else if (key_code == iachar('v') .or. key_code == iachar('+')) then
              select case (act%solver_kind)
              case (ART_ACT_SMOKE)
                call smoke_stir(s_smoke, 0.5_sp, 0.85_sp, 0.0_sp, -1.6_sp, paint_solid=.false.)
              case (ART_ACT_KH)
                call kh_inject_pulse(s_kh)
              case (ART_ACT_RT)
                call rt_inject_plume(s_rt)
              case (ART_ACT_THERMAL)
                s_therm%grid%dye(max(1, mid_x - 3):min(w, mid_x + 3), 2:min(h - 1, 6)) = 0.45_sp
              case (ART_ACT_FUJIWHARA, ART_ACT_CYCLONE)
                call vort_inject_pulse(s_vort)
              case (ART_ACT_GYRE)
                call gyre_inject_eddy(s_gyre)
              case (ART_ACT_JUPITER)
                call jupiter_inject_storm(s_jup)
              case (ART_ACT_SWE)
                call swe_inject_drop(s_swe)
              case (ART_ACT_LAVA)
                call lava_pulse_heat(s_lava)
                toast_msg = 'heat coil pulsed'
                toast_frames = 35
              case (ART_ACT_VORTEX3D)
                call fluid3d_pulse(s_3d)
                toast_msg = '3d vortex pulsed'
                toast_frames = 35
              case (ART_ACT_EULER)
                call euler_pulse(s_euler)
                toast_msg = 'supersonic blast pulsed'
                toast_frames = 35
              case (ART_ACT_MHD)
                call mhd_pulse(s_mhd)
                toast_msg = 'magnetic flux-rope pulsed'
                toast_frames = 35
              case (ART_ACT_BAROCLINIC, ART_ACT_EARTH_BLUE, ART_ACT_EARTH_EQUAL, &
                    ART_ACT_EARTH_AURORA, ART_ACT_EARTH_STORM)
                s_baro%proj = mod(s_baro%proj, 3) + 1
                toast_msg = 'earth proj: ' // trim(earth_proj_name(s_baro%proj))
                toast_frames = 35
              case (ART_ACT_RUNUP)
                call shore_inject_wave(s_shore)
                toast_msg = 'coastal swell pulsed'
                toast_frames = 35
              case (ART_ACT_GRAYSCOTT)
                call gs_pulse(s_gs)
                toast_msg = 'coral bud seeded'
                toast_frames = 35
              case (ART_ACT_BLACKHOLE)
                call bh_pulse(s_bh)
                toast_msg = 'accretion flare pulsed'
                toast_frames = 35
              case (ART_ACT_SKY)
                call sky_cycle_time_of_day(s_sky)
                toast_msg = 'sky light: ' // trim(sky_tod_name(s_sky%tod_preset))
                toast_frames = 45
              case (ART_ACT_NIGHTSKY)
                call nightsky_cycle_mood(s_night)
                toast_msg = 'night mood: ' // trim(nightsky_mood_name(s_night%mood_id))
                toast_frames = 45
              case (ART_ACT_OCEAN)
                call ocean_cycle_light(s_ocean)
                toast_msg = 'ocean light: ' // trim(ocean_light_name(s_ocean%light_id))
                toast_frames = 45
              case (ART_ACT_EULER3D)
                call euler3d_pulse(s_eu3d)
                toast_msg = '3d shock blast pulsed'
                toast_frames = 35
              case (ART_ACT_MHD3D)
                call mhd3d_init_blast(s_mhd3d)
                toast_msg = '3d magnetic blast pulsed'
                toast_frames = 35
              end select
            else if (key_code == iachar('s')) then
              snap_req = .true.
            end if
          end if
        end if
        if (was_open .and. (.not. pstate%open) .and. (.not. is_headless)) then
          call renderer_invalidate(r)
        end if
        if (next_act) exit
        if ((.not. paused) .or. single_step) then
          f_act = f_act + 1
          f = f + 1
        end if

        act_is_rgb = (act%solver_kind == ART_ACT_LAVA .or. &
                      act%solver_kind == ART_ACT_VORTEX3D .or. &
                      act%solver_kind == ART_ACT_EULER .or. &
                      act%solver_kind == ART_ACT_MHD .or. &
                      act%solver_kind == ART_ACT_BAROCLINIC .or. &
                      act%solver_kind == ART_ACT_EULER3D .or. &
                      act%solver_kind == ART_ACT_EARTH_BLUE .or. &
                      act%solver_kind == ART_ACT_EARTH_EQUAL .or. &
                      act%solver_kind == ART_ACT_MHD3D .or. &
                      act%solver_kind == ART_ACT_EARTH_AURORA .or. &
                      act%solver_kind == ART_ACT_RUNUP .or. &
                      act%solver_kind == ART_ACT_EARTH_STORM .or. &
                      act%solver_kind == ART_ACT_GRAYSCOTT .or. &
                      act%solver_kind == ART_ACT_BLACKHOLE .or. &
                      act%solver_kind == ART_ACT_SKY .or. &
                      act%solver_kind == ART_ACT_NIGHTSKY .or. &
                      act%solver_kind == ART_ACT_OCEAN)
        need_scalar = (.not. act_is_rgb) .or. is_headless .or. (color_mode == MODE_PLAIN) .or. &
                      do_apng .or. (len_trim(gif_path) > 0) .or. (len_trim(cap_path) > 0) .or. &
                      (gfx_proto == GFX_BRAILLE) .or. contours_on .or. shade_on .or. lic_on
        select case (act%solver_kind)
        case (ART_ACT_SMOKE)
          if ((.not. paused) .or. single_step) then
            call smoke_step(s_smoke)
            if (act_part) call particles_step_mac(pc, s_smoke%grid%u, s_smoke%grid%v, &
                 w, h, s_smoke%grid%h, s_smoke%dt, periodic=.false.)
          end if
          call smoke_display_field(s_smoke, disp, smoke_view)
          if (act_part) call particles_splat(pc, disp, w, h, flip_y=.false., gain=0.40_sp)
        case (ART_ACT_KH)
          if ((.not. paused) .or. single_step) then
            call kh_step(s_kh)
            if (act_part) call particles_step_mac(pc, s_kh%grid%u, s_kh%grid%v, &
                 w, h, s_kh%grid%h, s_kh%dt, periodic=.true.)
          end if
          call kh_display_field(s_kh, disp)
          if (act_part) call particles_splat(pc, disp, w, h, flip_y=.true., gain=0.35_sp)
        case (ART_ACT_THERMAL)
          if ((.not. paused) .or. single_step) call convect_step(s_therm)
          call convect_temperature_field(s_therm, disp, anomaly_only=(cur_tid == THEME_ANOMALY))
        case (ART_ACT_CLOUDS)
          if ((.not. paused) .or. single_step) call moist_step(s_cloud)
          call moist_display_field(s_cloud, disp)
        case (ART_ACT_RT)
          if ((.not. paused) .or. single_step) then
            call rt_step(s_rt)
            if (act_part) call particles_step_mac(pc, s_rt%grid%u, s_rt%grid%v, &
                 w, h, s_rt%grid%h, s_rt%dt, periodic=.false.)
          end if
          call rt_display_field(s_rt, disp, signed_mode=(cur_tid == THEME_ANOMALY))
          if (act_part) call particles_splat(pc, disp, w, h, flip_y=.true., gain=0.35_sp)
        case (ART_ACT_FUJIWHARA)
          if ((.not. paused) .or. single_step) then
            call vort_step(s_vort)
            if (act_part) call particles_step_psi(pc, s_vort%psi, w, h, s_vort%h, s_vort%dt, periodic=.true.)
          end if
          call vort_display_field(s_vort, disp, signed_mode=(cur_tid == THEME_ANOMALY))
          if (act_part) call particles_splat(pc, disp, w, h, flip_y=.true., gain=0.35_sp)
        case (ART_ACT_KARMAN)
          if ((.not. paused) .or. single_step) call karman_step(s_karm)
          call karman_display_field(s_karm, disp)
        case (ART_ACT_CYCLONE)
          if ((.not. paused) .or. single_step) then
            call vort_step(s_vort)
            if (act_part) call particles_step_psi(pc, s_vort%psi, w, h, s_vort%h, s_vort%dt, periodic=.true.)
          end if
          call vort_display_field(s_vort, disp, signed_mode=(cur_tid == THEME_ANOMALY))
          if (act_part) call particles_splat(pc, disp, w, h, flip_y=.true., gain=0.35_sp)
        case (ART_ACT_GYRE)
          if ((.not. paused) .or. single_step) then
            call gyre_step(s_gyre)
            call gyre_step(s_gyre)
            if (act_part) call particles_step_psi(pc, s_gyre%psi, w, h, s_gyre%h, 2.0_dp * s_gyre%dt, periodic=.false.)
          end if
          call gyre_display_field(s_gyre, disp, mod(smoke_view - 1, GYRE_VIEW_PSI) + 1, &
               signed_mode=(cur_tid == THEME_ANOMALY))
          if (act_part) call particles_splat(pc, disp, w, h, flip_y=.true., gain=0.30_sp)
        case (ART_ACT_JUPITER)
          if ((.not. paused) .or. single_step) then
            call jupiter_step(s_jup)
            call jupiter_step(s_jup)
            if (act_part) call particles_step_psi(pc, s_jup%psi, w, h, s_jup%h, 2.0_dp * s_jup%dt, periodic=.true.)
          end if
          call jupiter_display_field(s_jup, disp, signed_mode=(cur_tid == THEME_ANOMALY))
          if (act_part) call particles_splat(pc, disp, w, h, flip_y=.true., gain=0.22_sp)
        case (ART_ACT_SWE)
          if ((.not. paused) .or. single_step) call swe_step(s_swe)
          call swe_display_field(s_swe, disp, signed_mode=(cur_tid == THEME_ANOMALY))
        case (ART_ACT_LBM)
          if ((.not. paused) .or. single_step) then
            do s = 1, 5; call lbm_step(s_lbm); end do
          end if
          call lbm_display_field(s_lbm, disp)
        case (ART_ACT_LAVA)
          if ((.not. paused) .or. single_step) then
            do s = 1, 2
              call lava_step(s_lava, rst)
              if (.not. status_is_ok(rst)) then
                act_err = rst
                quit_now = .true.; exit
              end if
            end do
            if (quit_now) exit
          end if
          if (need_scalar) call lava_display_field(s_lava, disp)
        case (ART_ACT_VORTEX3D)
          if ((.not. paused) .or. single_step) then
            call fluid3d_step(s_3d)
            call fluid3d_step(s_3d)
          end if
          if (need_scalar) call fluid3d_render_scalar(s_3d, disp, w, h, eye_lift)
        case (ART_ACT_EULER)
          if ((.not. paused) .or. single_step) call euler_step(s_euler, 0.020_dp)
          if (need_scalar) call euler_display_field(s_euler, disp)
        case (ART_ACT_MHD)
          if ((.not. paused) .or. single_step) call mhd_step(s_mhd, 0.015_dp)
          if (need_scalar) call mhd_display_field(s_mhd, disp)
        case (ART_ACT_BAROCLINIC, ART_ACT_EARTH_BLUE, ART_ACT_EARTH_EQUAL, &
              ART_ACT_EARTH_AURORA, ART_ACT_EARTH_STORM)
          if ((.not. paused) .or. single_step) then
            call earth_step(s_baro)
            if (vibe_mode .and. act%solver_kind == ART_ACT_EARTH_BLUE) then
              s_baro%cam_lat_deg = 22.0_dp * sin(real(f_act, dp) * 0.0045_dp)
            else if (act%solver_kind == ART_ACT_EARTH_AURORA) then
              s_baro%sun_lon_deg = modulo(s_baro%cam_lon_deg + 172.0_dp + 180.0_dp, 360.0_dp) - 180.0_dp
            end if
          end if
          if (need_scalar) call earth_render_scalar(s_baro, disp, w, h)
        case (ART_ACT_RUNUP)
          if ((.not. paused) .or. single_step) then
            call shore_step(s_shore, 0.35_dp)
            call shore_step(s_shore, 0.35_dp)
          end if
          if (need_scalar) call shore_display_field(s_shore, disp)
        case (ART_ACT_GRAYSCOTT)
          if ((.not. paused) .or. single_step) call gs_step(s_gs, merge(2, 6, is_headless))
          if (need_scalar) then
            do concurrent (lj = 1:h, li = 1:w)
              disp(li, lj) = max(0.0_sp, min(1.0_sp, s_gs%v(min(s_gs%nx, max(1, (li * s_gs%nx) / max(1, w))), &
                                                            min(s_gs%ny, max(1, (lj * s_gs%ny) / max(1, h)))) * 2.6_sp))
            end do
          end if
        case (ART_ACT_BLACKHOLE)
          if ((.not. paused) .or. single_step) call bh_step(s_bh)
          if (need_scalar) call bh_render_scalar(s_bh, disp, w, h)
        case (ART_ACT_SKY)
          if ((.not. paused) .or. single_step) call sky_step(s_sky)
          if (need_scalar) call sky_render_scalar(s_sky, disp, w, h)
        case (ART_ACT_NIGHTSKY)
          if ((.not. paused) .or. single_step) call nightsky_step(s_night)
          if (need_scalar) call nightsky_render_scalar(s_night, disp, w, h)
        case (ART_ACT_OCEAN)
          if ((.not. paused) .or. single_step) call ocean_step(s_ocean)
          if (need_scalar) call ocean_render_scalar(s_ocean, disp, w, h)
        case (ART_ACT_EULER3D)
          if ((.not. paused) .or. single_step) then
            call euler3d_step(s_eu3d, 0.012_dp)
            if (vibe_mode) call euler3d_orbit(s_eu3d, 0.018_sp, 0.0_sp)
            if (s_eu3d%sim_time > 0.44_dp) call euler3d_init_blast(s_eu3d)
          end if
          if (need_scalar) call euler3d_render_scalar(s_eu3d, disp, w, h)
        case (ART_ACT_MHD3D)
          if ((.not. paused) .or. single_step) then
            dt_mhd3d = mhd3d_suggest_dt(s_mhd3d, 0.32_dp)
            call mhd3d_step(s_mhd3d, dt_mhd3d, .true.)
            call mhd3d_step(s_mhd3d, dt_mhd3d, .true.)
            mhd3d_yaw = modulo(mhd3d_yaw + merge(0.85_dp, 1.35_dp, vibe_mode), 360.0_dp)
            mhd3d_pitch = 22.0_dp + 12.0_dp * sin(real(f_act, dp) * 0.014_dp)
            if (s_mhd3d%sim_time > 0.24_dp) call mhd3d_init_blast(s_mhd3d)
          end if
          if (need_scalar) disp = 0.35_sp
        end select

        ! In multi-hour vibe mode, gently re-excite steady acts so they stay lush and alive.
        pulse_iv = max(180, 14 * max(1, cur_fps))
        if (vibe_mode .and. (.not. paused) .and. f_act > 0 .and. mod(f_act, pulse_iv) == 0) then
          select case (act%solver_kind)
          case (ART_ACT_SMOKE);    call smoke_stir(s_smoke, 0.5_sp, 0.85_sp, 0.0_sp, -1.4_sp, paint_solid=.false.)
          case (ART_ACT_LAVA);     call lava_pulse_heat(s_lava)
          case (ART_ACT_GYRE);     call gyre_inject_eddy(s_gyre)
          case (ART_ACT_JUPITER);  call jupiter_inject_storm(s_jup)
          case (ART_ACT_VORTEX3D); call fluid3d_pulse(s_3d)
          case (ART_ACT_MHD);      call mhd_pulse(s_mhd)
          case (ART_ACT_RUNUP);    call shore_inject_wave(s_shore)
          case (ART_ACT_GRAYSCOTT); call gs_pulse(s_gs)
          case (ART_ACT_BLACKHOLE); call bh_pulse(s_bh)
          end select
        end if

        ! Physics-adaptive early transition for transient climax acts: if a transient
        ! finishes mixing or settles early, smoothly glide into the next act.
        if (nframes_opt <= 0 .and. act%is_transient .and. (.not. paused) .and. &
            (.not. early_fade) .and. (.not. is_headless) .and. mod(f_act, 6) == 0) then
          exhausted = .false.
          select case (act%solver_kind)
          case (ART_ACT_RT)
            dg_rt = rt_diagnostics(s_rt)
            call activity_update(tr, dg_rt%ke, min_frames=20, quiet_frac=0.18_dp, &
                 quiet_hold=4, done_hint=(dg_rt%mix_width >= 0.80_dp), exhausted=exhausted)
          case (ART_ACT_KH)
            dg_kh = kh_diagnostics(s_kh)
            call activity_update(tr, dg_kh%ke_vert, min_frames=20, quiet_frac=0.22_dp, &
                 quiet_hold=4, done_hint=.false., exhausted=exhausted)
          case (ART_ACT_FUJIWHARA, ART_ACT_CYCLONE)
            call vort_invariants(s_vort, circ_a, ke_a, enst_a)
            call activity_update(tr, enst_a, min_frames=22, quiet_frac=0.30_dp, &
                 quiet_hold=4, done_hint=.false., exhausted=exhausted)
          case (ART_ACT_SWE)
            dg_swe = swe_diagnostics(s_swe)
            call activity_update(tr, dg_swe%ke, min_frames=20, quiet_frac=0.20_dp, &
                 quiet_hold=4, done_hint=.false., exhausted=exhausted)
          end select
          if (exhausted .and. art_early_fade_frames(f_act) < eff_act_frames) then
            eff_act_frames = art_early_fade_frames(f_act)
            early_fade = .true.
          end if
        end if

        if (need_scalar) disp_raw = disp
        if (snap_req) then
          call next_snapshot_path('swirltran_snap_', snap_count, snap_name, snap_st)
          if (.not. status_is_ok(snap_st)) then
            toast_msg = trim(snap_st%message)
          else if (act_is_rgb .and. (.not. (contours_on .or. shade_on .or. lic_on))) then
            shot_w = min(1600, max(640, 4 * w))
            shot_h = min(1000, max(360, 4 * h))
            allocate(rgb_shot(3, shot_w, shot_h))
            select case (act%solver_kind)
            case (ART_ACT_LAVA)
              call lava_render_rgb(s_lava, display_prof, rgb_shot, shot_w, shot_h)
            case (ART_ACT_VORTEX3D)
              call fluid3d_render_rgb(s_3d, r%plut, display_prof, rgb_shot, shot_w, shot_h, eye_lift)
            case (ART_ACT_MHD)
              call mhd_render_rgb(s_mhd, r%plut, display_prof, rgb_shot, shot_w, shot_h)
            case (ART_ACT_BAROCLINIC, ART_ACT_EARTH_BLUE, ART_ACT_EARTH_EQUAL, &
                  ART_ACT_EARTH_AURORA, ART_ACT_EARTH_STORM)
              call earth_render_rgb(s_baro, r%plut, display_prof, rgb_shot, shot_w, shot_h, 1.0_dp)
            case (ART_ACT_RUNUP)
              call shore_render_rgb(s_shore, display_prof, rgb_shot, shot_w, shot_h)
            case (ART_ACT_GRAYSCOTT)
              call gs_render_rgb(s_gs, display_prof, rgb_shot, shot_w, shot_h)
            case (ART_ACT_BLACKHOLE)
              call bh_render_rgb(s_bh, display_prof, rgb_shot, shot_w, shot_h)
            case (ART_ACT_SKY)
              call sky_render_rgb(s_sky, display_prof, rgb_shot, shot_w, shot_h)
            case (ART_ACT_NIGHTSKY)
              call nightsky_render_rgb(s_night, display_prof, rgb_shot, shot_w, shot_h)
            case (ART_ACT_OCEAN)
              call ocean_render_rgb(s_ocean, display_prof, rgb_shot, shot_w, shot_h)
            case (ART_ACT_EULER3D)
              call euler3d_render_rgb(s_eu3d, r%plut, display_prof, rgb_shot, shot_w, shot_h)
            case (ART_ACT_MHD3D)
              call mhd3d_render_rgb(s_mhd3d, rgb_shot, shot_w, shot_h, yaw_deg=mhd3d_yaw, &
                   pitch_deg=mhd3d_pitch, zoom_in=1.78_dp, cutaway_in=.true.)
            case default
              call euler_render_rgb(s_euler, r%plut, display_prof, rgb_shot, shot_w, shot_h)
            end select
            call write_rgb_png(trim(snap_name), rgb_shot, shot_w, shot_h, snap_st, &
                 description='swirltran studio snapshot: ' // trim(act%label), new_file=.true.)
            deallocate(rgb_shot)
          else
            call write_field_png(trim(snap_name), disp_raw, w, h, cur_tid, 3, snap_st, &
                 display_profile=display_prof, new_file=.true.)
          end if
          if (status_is_ok(snap_st)) then
            toast_msg = 'saved ' // trim(snap_name)
          else if (len_trim(snap_name) > 0) then
            toast_msg = 'snap failed'
          end if
          toast_frames = 55
        end if
        xfade_n = max(12, min(42, eff_act_frames / 8))
        in_xfade = vibe_mode .and. has_prev_rgb .and. allocated(prev_rgb) .and. &
                   (f_act >= 1) .and. (f_act <= xfade_n) .and. (gfx_proto /= GFX_BRAILLE)
        if ((.not. auto_cycle) .and. (.not. act%is_transient)) then
          fade_g = 1.0_sp
        else if (vibe_mode .and. allocated(prev_rgb) .and. (gfx_proto /= GFX_BRAILLE)) then
          ! In vibe mode, Act 1 fades smoothly up from black; subsequent acts optically
          ! cross-dissolve directly from prev_rgb so worlds melt cleanly with zero black flash.
          if (.not. has_prev_rgb .and. f_act <= xfade_n) then
            xf_u = real(max(1, f_act), sp) / real(max(1, xfade_n), sp)
            fade_g = xf_u * xf_u * (3.0_sp - 2.0_sp * xf_u)
          else
            fade_g = 1.0_sp
          end if
        else
          fade_g = art_fade_envelope(max(1, f_act), eff_act_frames, slow_fade=vibe_mode)
        end if
        if (fade_g < 0.25_sp .and. (.not. is_headless)) then
          call renderer_attenuate_persist(r, fade_g)
        end if
        if (need_scalar) then
          if (cur_tid == THEME_ANOMALY) then
            disp = 0.5_sp + fade_g * (disp - 0.5_sp)
          else
            disp = fade_g * disp
          end if
        end if
        if (do_apng) then
          call apng_add_field_frame(aw, disp, cur_tid, ast, display_profile=display_prof)
          if (.not. status_is_ok(ast)) then
            quit_now = .true.; exit
          end if
        end if
        call record_gif_frame(disp, cur_tid, target_fps, tty)

        if (.not. is_headless) then
          if (color_mode == MODE_PLAIN) then
            if (f == 1 .or. mod(f, plain_stride) == 0 .or. &
                ((.not. endless) .and. f == total_frames)) then
              call plain_write_sentence(output_unit, f, disp, w, h, &
                   label=trim(act%label), diverging=(cur_tid == THEME_ANOMALY))
            end if
          else
            prog_frac = min(1.0_sp, real(max(0, f_act), sp) / real(max(1, eff_act_frames), sp))
            if (hud_auto_hide .and. hud_awake > 0 .and. (.not. paused) .and. (.not. pstate%open)) then
              hud_awake = hud_awake - 1
            end if
            if (hud_auto_hide .and. hud_awake <= 0 .and. (.not. paused) .and. &
                (.not. pstate%open) .and. toast_frames <= 0) then
              eff_cap = ART_CAPTION_OFF
            else
              eff_cap = caption_mode
            end if
            if (toast_frames > 0) then
              status_ansi = tui_build_status_bar(color_mode, r%plut, r%nrows + 1, w, &
                   trim(act%label), trim(act%equation), trim(palette_theme_name(cur_tid)), &
                   trim(display_profile_name(display_prof)), prog_frac, .true., auto_cycle, &
                   paused, act_part, eff_cap, trim(toast_msg))
              toast_frames = toast_frames - 1
            else
              status_ansi = tui_build_status_bar(color_mode, r%plut, r%nrows + 1, w, &
                   trim(act%label), trim(act%equation), trim(palette_theme_name(cur_tid)), &
                   trim(display_profile_name(display_prof)), prog_frac, .true., auto_cycle, &
                   paused, act_part, eff_cap, '')
            end if
            if (pstate%open) then
              modal_ansi = tui_build_palette_overlay(pstate, color_mode, r%plut, w, r%nrows, &
                   active_scene_num, cur_tid, display_prof, act_part, auto_cycle, .true.)
            else
              modal_ansi = ''
            end if
            use_rgb_path = (act_is_rgb .or. in_xfade .or. gfx_proto /= GFX_HALF .or. &
                            contours_on .or. shade_on .or. lic_on)
            if (use_rgb_path .neqv. prev_rgb_path) then
              call renderer_invalidate(r)
              prev_rgb_path = use_rgb_path
            end if
            if (gfx_proto == GFX_BRAILLE) then
              call gfx_build_braille_frame(disp, w, h, r%plut, color_mode, gbuf, glen, rst, &
                   use_sync=r%use_sync)
              if (status_is_ok(rst)) call gfx_write_bytes(gbuf, glen, output_unit, rst)
              if (allocated(gbuf)) deallocate(gbuf)
            else if (use_rgb_path) then
              call system_clock(c_f0)
              did_bloom = .false.
              want_bloom = is_hd_px .and. perf_tier_bloom_ok(gov%tier) .and. &
                           (display_prof == DISPLAY_OLED .or. display_prof == DISPLAY_CRT)
              select case (act%solver_kind)
              case (ART_ACT_BLACKHOLE, ART_ACT_EARTH_AURORA, ART_ACT_MHD3D, ART_ACT_EULER3D, &
                    ART_ACT_LAVA, ART_ACT_GRAYSCOTT, ART_ACT_MHD, ART_ACT_VORTEX3D)
                blm_thr = 0.50_sp; blm_str = 0.56_sp
              case (ART_ACT_SKY, ART_ACT_OCEAN)
                blm_thr = 0.80_sp; blm_str = 0.22_sp
              case (ART_ACT_NIGHTSKY)
                blm_thr = 0.45_sp; blm_str = 0.58_sp
              case (ART_ACT_EARTH_BLUE, ART_ACT_EARTH_EQUAL, ART_ACT_BAROCLINIC, ART_ACT_EARTH_STORM)
                blm_thr = 0.68_sp; blm_str = 0.28_sp
              case default
                blm_thr = 0.58_sp; blm_str = 0.36_sp
              end select
              if (act_is_rgb .and. (.not. (contours_on .or. shade_on .or. lic_on))) then
                select case (act%solver_kind)
                case (ART_ACT_LAVA)
                  call lava_render_rgb(s_lava, display_prof, rgb_act, px_w, px_h)
                case (ART_ACT_VORTEX3D)
                  call perf_act_render_dims(gov%tier, 2, px_w, px_h, rw_3d, rh_3d)
                  if (rw_3d < px_w .or. rh_3d < px_h) then
                    allocate(rgb_mid(3, rw_3d, rh_3d))
                    call fluid3d_render_rgb(s_3d, r%plut, display_prof, rgb_mid, rw_3d, rh_3d, eye_lift)
                    if (want_bloom) then
                      call flowviz_apply_bloom_aces(rgb_mid, rw_3d, rh_3d, threshold=blm_thr, &
                           strength=blm_str, vignette=0.14_sp)
                      did_bloom = .true.
                    end if
                    call flowviz_upscale_rgb(rgb_mid, rw_3d, rh_3d, rgb_act, px_w, px_h)
                    deallocate(rgb_mid)
                  else
                    call fluid3d_render_rgb(s_3d, r%plut, display_prof, rgb_act, px_w, px_h, eye_lift)
                  end if
                case (ART_ACT_MHD)
                  call mhd_render_rgb(s_mhd, r%plut, display_prof, rgb_act, px_w, px_h)
                case (ART_ACT_BAROCLINIC, ART_ACT_EARTH_BLUE, ART_ACT_EARTH_EQUAL, &
                      ART_ACT_EARTH_AURORA, ART_ACT_EARTH_STORM)
                  call perf_act_render_dims(gov%tier, 1, px_w, px_h, rw_e, rh_e)
                  if (rw_e < px_w .or. rh_e < px_h) then
                    allocate(rgb_mid(3, rw_e, rh_e))
                    call earth_render_rgb(s_baro, r%plut, display_prof, rgb_mid, rw_e, rh_e, 1.0_dp)
                    if (want_bloom) then
                      call flowviz_apply_bloom_aces(rgb_mid, rw_e, rh_e, threshold=blm_thr, &
                           strength=blm_str, vignette=0.14_sp)
                      did_bloom = .true.
                    end if
                    call flowviz_upscale_rgb(rgb_mid, rw_e, rh_e, rgb_act, px_w, px_h)
                    deallocate(rgb_mid)
                  else
                    call earth_render_rgb(s_baro, r%plut, display_prof, rgb_act, px_w, px_h, 1.0_dp)
                  end if
                case (ART_ACT_RUNUP)
                  call shore_render_rgb(s_shore, display_prof, rgb_act, px_w, px_h)
                case (ART_ACT_GRAYSCOTT)
                  call gs_render_rgb(s_gs, display_prof, rgb_act, px_w, px_h)
                case (ART_ACT_BLACKHOLE)
                  call perf_act_render_dims(gov%tier, 3, px_w, px_h, rw_3d, rh_3d)
                  if (rw_3d < px_w .or. rh_3d < px_h) then
                    allocate(rgb_mid(3, rw_3d, rh_3d))
                    call bh_render_rgb(s_bh, display_prof, rgb_mid, rw_3d, rh_3d, &
                         max_steps=perf_tier_bh_steps(gov%tier))
                    if (want_bloom) then
                      call flowviz_apply_bloom_aces(rgb_mid, rw_3d, rh_3d, threshold=blm_thr, &
                           strength=blm_str, vignette=0.14_sp)
                      did_bloom = .true.
                    end if
                    call flowviz_upscale_rgb(rgb_mid, rw_3d, rh_3d, rgb_act, px_w, px_h)
                    deallocate(rgb_mid)
                  else
                    call bh_render_rgb(s_bh, display_prof, rgb_act, px_w, px_h, &
                         max_steps=perf_tier_bh_steps(gov%tier))
                  end if
                case (ART_ACT_SKY)
                  call perf_act_render_dims(gov%tier, 4, px_w, px_h, rw_3d, rh_3d)
                  if (rw_3d < px_w .or. rh_3d < px_h) then
                    allocate(rgb_mid(3, rw_3d, rh_3d))
                    call sky_render_rgb(s_sky, display_prof, rgb_mid, rw_3d, rh_3d, &
                         max_steps=perf_tier_sky_steps(gov%tier))
                    if (want_bloom) then
                      call flowviz_apply_bloom_aces(rgb_mid, rw_3d, rh_3d, threshold=blm_thr, &
                           strength=blm_str, vignette=0.06_sp)
                      did_bloom = .true.
                    end if
                    call flowviz_upscale_rgb(rgb_mid, rw_3d, rh_3d, rgb_act, px_w, px_h)
                    deallocate(rgb_mid)
                  else
                    call sky_render_rgb(s_sky, display_prof, rgb_act, px_w, px_h, &
                         max_steps=perf_tier_sky_steps(gov%tier))
                  end if
                case (ART_ACT_NIGHTSKY)
                  call perf_act_render_dims(gov%tier, 4, px_w, px_h, rw_3d, rh_3d)
                  if (rw_3d < px_w .or. rh_3d < px_h) then
                    allocate(rgb_mid(3, rw_3d, rh_3d))
                    call nightsky_render_rgb(s_night, display_prof, rgb_mid, rw_3d, rh_3d, &
                         max_steps=perf_tier_sky_steps(gov%tier))
                    if (want_bloom) then
                      call flowviz_apply_bloom_aces(rgb_mid, rw_3d, rh_3d, threshold=blm_thr, &
                           strength=blm_str, vignette=0.10_sp)
                      did_bloom = .true.
                    end if
                    call flowviz_upscale_rgb(rgb_mid, rw_3d, rh_3d, rgb_act, px_w, px_h)
                    deallocate(rgb_mid)
                  else
                    call nightsky_render_rgb(s_night, display_prof, rgb_act, px_w, px_h, &
                         max_steps=perf_tier_sky_steps(gov%tier))
                  end if
                case (ART_ACT_OCEAN)
                  call perf_act_render_dims(gov%tier, 4, px_w, px_h, rw_3d, rh_3d)
                  if (rw_3d < px_w .or. rh_3d < px_h) then
                    allocate(rgb_mid(3, rw_3d, rh_3d))
                    call ocean_render_rgb(s_ocean, display_prof, rgb_mid, rw_3d, rh_3d, &
                         max_steps=perf_tier_sky_steps(gov%tier))
                    if (want_bloom) then
                      call flowviz_apply_bloom_aces(rgb_mid, rw_3d, rh_3d, threshold=blm_thr, &
                           strength=blm_str, vignette=0.08_sp)
                      did_bloom = .true.
                    end if
                    call flowviz_upscale_rgb(rgb_mid, rw_3d, rh_3d, rgb_act, px_w, px_h)
                    deallocate(rgb_mid)
                  else
                    call ocean_render_rgb(s_ocean, display_prof, rgb_act, px_w, px_h, &
                         max_steps=perf_tier_sky_steps(gov%tier))
                  end if
                case (ART_ACT_EULER3D)
                  call perf_act_render_dims(gov%tier, 2, px_w, px_h, rw_3d, rh_3d)
                  if (rw_3d < px_w .or. rh_3d < px_h) then
                    allocate(rgb_mid(3, rw_3d, rh_3d))
                    call euler3d_render_rgb(s_eu3d, r%plut, display_prof, rgb_mid, rw_3d, rh_3d)
                    if (want_bloom) then
                      call flowviz_apply_bloom_aces(rgb_mid, rw_3d, rh_3d, threshold=blm_thr, &
                           strength=blm_str, vignette=0.14_sp)
                      did_bloom = .true.
                    end if
                    call flowviz_upscale_rgb(rgb_mid, rw_3d, rh_3d, rgb_act, px_w, px_h)
                    deallocate(rgb_mid)
                  else
                    call euler3d_render_rgb(s_eu3d, r%plut, display_prof, rgb_act, px_w, px_h)
                  end if
                case (ART_ACT_MHD3D)
                  call perf_act_render_dims(gov%tier, 2, px_w, px_h, rw_3d, rh_3d)
                  if (rw_3d < px_w .or. rh_3d < px_h) then
                    allocate(rgb_mid(3, rw_3d, rh_3d))
                    call mhd3d_render_rgb(s_mhd3d, rgb_mid, rw_3d, rh_3d, yaw_deg=mhd3d_yaw, &
                         pitch_deg=mhd3d_pitch, zoom_in=1.78_dp, cutaway_in=.true.)
                    if (want_bloom) then
                      call flowviz_apply_bloom_aces(rgb_mid, rw_3d, rh_3d, threshold=blm_thr, &
                           strength=blm_str, vignette=0.14_sp)
                      did_bloom = .true.
                    end if
                    call flowviz_upscale_rgb(rgb_mid, rw_3d, rh_3d, rgb_act, px_w, px_h)
                    deallocate(rgb_mid)
                  else
                    call mhd3d_render_rgb(s_mhd3d, rgb_act, px_w, px_h, yaw_deg=mhd3d_yaw, &
                         pitch_deg=mhd3d_pitch, zoom_in=1.78_dp, cutaway_in=.true.)
                  end if
                case default
                  call euler_render_rgb(s_euler, r%plut, display_prof, rgb_act, px_w, px_h)
                end select
                if (fade_g < 0.999_sp) then
                  rgb_act = max(0, min(255, nint(real(rgb_act, sp) * fade_g)))
                end if
              else if (is_hd_px .and. (.not. (contours_on .or. shade_on .or. lic_on))) then
                call flowviz_scalar_to_rgb_scaled(disp, w, h, r%plut, rgb_act, px_w, px_h, dither=.false.)
              else
                allocate(rgb_sim(3, w, h))
                call flowviz_scalar_to_rgb(disp, w, h, r%plut, rgb_sim, dither=.true.)
                if (lic_on) then
                  if (.not. paused) lic_phase = modulo(lic_phase + 0.045_sp, 1.0_sp)
                  allocate(lic_buf(w, h), u_tan(w, h), v_tan(w, h))
                  if (act%solver_kind == ART_ACT_EULER) then
                    do concurrent (lj = 1:h, li = 1:w)
                      u_tan(li, h - lj + 1) =  real(s_euler%mx(li, lj) / max(1.0e-12_dp, s_euler%rho(li, lj)), sp)
                      v_tan(li, h - lj + 1) = -real(s_euler%my(li, lj) / max(1.0e-12_dp, s_euler%rho(li, lj)), sp)
                    end do
                  else if (act%solver_kind == ART_ACT_MHD) then
                    do concurrent (lj = 1:h, li = 1:w)
                      u_tan(li, h - lj + 1) =  real(s_mhd%bx(li, lj), sp)
                      v_tan(li, h - lj + 1) = -real(s_mhd%by(li, lj), sp)
                    end do
                  else
                    do concurrent (lj = 1:h, li = 1:w)
                      u_tan(li, lj) = -(disp(li, min(h, lj + 1)) - disp(li, max(1, lj - 1)))
                      v_tan(li, lj) =  (disp(min(w, li + 1), lj) - disp(max(1, li - 1), lj))
                    end do
                  end if
                  call flowviz_lic(u_tan, v_tan, w, h, lic_phase, lic_buf, periodic=.false., half_len=6)
                  call flowviz_blend_lic_rgb(rgb_sim, lic_buf, w, h, 0.72_sp)
                  deallocate(lic_buf, u_tan, v_tan)
                end if
                if (shade_on) call flowviz_shade_heightfield(rgb_sim, disp, w, h, &
                     10.0_sp, 315.0_sp, 42.0_sp, 0.30_sp)
                if (contours_on) call flowviz_overlay_contours(rgb_sim, disp, w, h, &
                     10, r%plut%rgb(:, 248), 0.65_sp)
                if (is_hd_px) then
                  call flowviz_upscale_rgb(rgb_sim, w, h, rgb_act, px_w, px_h)
                else
                  rgb_act = rgb_sim
                end if
                deallocate(rgb_sim)
              end if
              if (want_bloom .and. (.not. did_bloom)) then
                call flowviz_apply_bloom_aces(rgb_act, px_w, px_h, threshold=blm_thr, &
                     strength=blm_str, vignette=merge(0.06_sp, 0.14_sp, act%solver_kind == ART_ACT_SKY))
              end if
              if (in_xfade) then
                xf_u = real(f_act, sp) / real(max(1, xfade_n), sp)
                xf_u = xf_u * xf_u * (3.0_sp - 2.0_sp * xf_u)
                rgb_act = max(0, min(255, nint((1.0_sp - xf_u) * real(prev_rgb, sp) + &
                          xf_u * real(rgb_act, sp))))
              end if
              if (vibe_mode .and. is_hd_px) then
                ! Whisper-quiet frosted-glass museum plaque for the first ~3.5 s of each world,
                ! then dissolves smoothly to 0% alpha into pure borderless art (h brings it back).
                plq_a = 0.0_sp
                if (f_act >= 10 .and. f_act <= 116) then
                  if (f_act < 26) then
                    plq_a = real(f_act - 10, sp) / 16.0_sp
                  else if (f_act <= 88) then
                    plq_a = 1.0_sp
                  else
                    plq_a = real(116 - f_act, sp) / 28.0_sp
                  end if
                  plq_a = plq_a * plq_a * (3.0_sp - 2.0_sp * plq_a)
                else if (hud_awake > 0) then
                  plq_a = min(1.0_sp, real(hud_awake, sp) / 24.0_sp)
                end if
                if (plq_a > 0.02_sp) then
                  call png_overlay_vibe_plaque(rgb_act, px_w, px_h, trim(act%label), &
                       trim(act%equation), plq_a)
                end if
              end if
              if (gfx_proto == GFX_KITTY .or. gfx_proto == GFX_SIXEL .or. gfx_proto == GFX_SEXTANT) then
                six_cols = perf_tier_sixel_colors(gov%tier)
                call write_rgb_gfx_frame(rgb_act, px_w, px_h, color_mode, r%use_sync, rst, &
                     output_unit, max_colors=six_cols)
              else
                call renderer_build_rgb_frame(r, rgb_act, '', rst)
                if (status_is_ok(rst)) then
                  call tui_write_frame_with_chrome(r, output_unit, status_ansi, modal_ansi, rst)
                end if
              end if
              call system_clock(c_f1)
              if ((.not. paused) .and. (gfx_proto == GFX_KITTY .or. gfx_proto == GFX_SIXEL)) then
                frame_ms = real(c_f1 - c_f0, sp) * 1000.0_sp / real(max(1_i64, c_rate), sp)
                call perf_gov_update(gov, frame_ms, tier_chg)
                if (tier_chg) then
                  call perf_resolve_canvas(gov%tier, gfx_proto == GFX_SIXEL, win_pw, win_ph, &
                       is_ssh, new_pw, new_ph)
                  if (new_pw /= px_w .or. new_ph /= px_h) then
                    px_w = new_pw; px_h = new_ph
                    is_hd_px = (px_w /= w .or. px_h /= h)
                    deallocate(rgb_act)
                    allocate(rgb_act(3, px_w, px_h))
                    if (allocated(prev_rgb)) then
                      deallocate(prev_rgb)
                      allocate(prev_rgb(3, px_w, px_h))
                      prev_rgb = 0; has_prev_rgb = .false.
                    end if
                  end if
                end if
              end if
            else
              call renderer_build_frame(r, disp, '', rst)
              if (status_is_ok(rst)) then
                call tui_write_frame_with_chrome(r, output_unit, status_ansi, modal_ansi, rst)
              end if
            end if
            if (.not. status_is_ok(rst)) then
              act_err = rst
              quit_now = .true.; exit
            end if
          end if
          call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
        end if
      end do

      ! Save outgoing frame for silky optical cross-dissolve into the next vibe world.
      if (vibe_mode .and. (.not. quit_now) .and. allocated(prev_rgb) .and. &
          (.not. is_headless) .and. color_mode /= MODE_PLAIN) then
        if (use_rgb_path .and. allocated(rgb_act)) then
          prev_rgb = rgb_act
        else
          call flowviz_scalar_to_rgb_scaled(disp_raw, w, h, r%plut, prev_rgb, px_w, px_h, dither=.false.)
        end if
        has_prev_rgb = .true.
      end if

      final_act = quit_now .or. ((.not. endless) .and. f >= total_frames)
      if (final_act .and. len_trim(cap_path) > 0 .and. act_is_rgb .and. &
          (.not. (contours_on .or. shade_on .or. lic_on))) then
        shot_w = min(1600, max(960, 4 * w))
        shot_h = min(960, max(540, 4 * h))
        call palette_init(snap_lut, cur_tid, rst)
        allocate(rgb_shot(3, shot_w, shot_h))
        select case (act%solver_kind)
        case (ART_ACT_LAVA)
          call lava_render_rgb(s_lava, display_prof, rgb_shot, shot_w, shot_h)
        case (ART_ACT_VORTEX3D)
          call fluid3d_render_rgb(s_3d, snap_lut, display_prof, rgb_shot, shot_w, shot_h, eye_lift)
        case (ART_ACT_MHD)
          call mhd_render_rgb(s_mhd, snap_lut, display_prof, rgb_shot, shot_w, shot_h)
        case (ART_ACT_BAROCLINIC, ART_ACT_EARTH_BLUE, ART_ACT_EARTH_EQUAL, &
              ART_ACT_EARTH_AURORA, ART_ACT_EARTH_STORM)
          call earth_render_rgb(s_baro, snap_lut, display_prof, rgb_shot, shot_w, shot_h, 1.0_dp)
        case (ART_ACT_RUNUP)
          call shore_render_rgb(s_shore, display_prof, rgb_shot, shot_w, shot_h)
        case (ART_ACT_GRAYSCOTT)
          call gs_render_rgb(s_gs, display_prof, rgb_shot, shot_w, shot_h)
        case (ART_ACT_BLACKHOLE)
          call bh_render_rgb(s_bh, display_prof, rgb_shot, shot_w, shot_h)
        case (ART_ACT_SKY)
          call sky_render_rgb(s_sky, display_prof, rgb_shot, shot_w, shot_h, max_steps=48)
        case (ART_ACT_NIGHTSKY)
          call nightsky_render_rgb(s_night, display_prof, rgb_shot, shot_w, shot_h, max_steps=32)
        case (ART_ACT_OCEAN)
          call ocean_render_rgb(s_ocean, display_prof, rgb_shot, shot_w, shot_h, max_steps=36)
        case (ART_ACT_EULER3D)
          call euler3d_render_rgb(s_eu3d, snap_lut, display_prof, rgb_shot, shot_w, shot_h)
        case (ART_ACT_MHD3D)
          call mhd3d_render_rgb(s_mhd3d, rgb_shot, shot_w, shot_h, yaw_deg=mhd3d_yaw, &
               pitch_deg=mhd3d_pitch, zoom_in=1.78_dp, cutaway_in=.true.)
        case default
          call euler_render_rgb(s_euler, snap_lut, display_prof, rgb_shot, shot_w, shot_h)
        end select
        call flowviz_apply_bloom_aces(rgb_shot, shot_w, shot_h, &
             threshold=merge(0.80_sp, 0.52_sp, act%solver_kind == ART_ACT_SKY), &
             strength=merge(0.20_sp, 0.50_sp, act%solver_kind == ART_ACT_SKY), &
             vignette=merge(0.05_sp, 0.14_sp, act%solver_kind == ART_ACT_SKY))
        call png_overlay_vibe_plaque(rgb_shot, shot_w, shot_h, trim(act%label), &
             trim(act%equation), 0.92_sp)
        call write_rgb_png(trim(cap_path), rgb_shot, shot_w, shot_h, rst, &
             description='swirltran studio: ' // trim(act%label))
        deallocate(rgb_shot)
        if (.not. status_is_ok(rst)) act_err = rst
      end if

      select case (act%solver_kind)
      case (ART_ACT_SMOKE);              call smoke_destroy(s_smoke)
      case (ART_ACT_KH);                 call kh_destroy(s_kh)
      case (ART_ACT_THERMAL);            call convect_destroy(s_therm)
      case (ART_ACT_CLOUDS);             call moist_destroy(s_cloud)
      case (ART_ACT_RT);                 call rt_destroy(s_rt)
      case (ART_ACT_KARMAN);             call karman_destroy(s_karm)
      case (ART_ACT_FUJIWHARA, ART_ACT_CYCLONE); call vort_destroy(s_vort)
      case (ART_ACT_GYRE);               call gyre_destroy(s_gyre)
      case (ART_ACT_JUPITER);            call jupiter_destroy(s_jup)
      case (ART_ACT_SWE);                call swe_destroy(s_swe)
      case (ART_ACT_LBM);                call lbm_destroy(s_lbm)
      case (ART_ACT_LAVA);               call lava_destroy(s_lava)
      case (ART_ACT_VORTEX3D);           call fluid3d_destroy(s_3d)
      case (ART_ACT_EULER);              call euler_destroy(s_euler)
      case (ART_ACT_MHD);                call mhd_destroy(s_mhd)
      case (ART_ACT_BAROCLINIC, ART_ACT_EARTH_BLUE, ART_ACT_EARTH_EQUAL, &
            ART_ACT_EARTH_AURORA, ART_ACT_EARTH_STORM); call earth_destroy(s_baro)
      case (ART_ACT_RUNUP);              call shore_destroy(s_shore)
      case (ART_ACT_GRAYSCOTT);          call gs_destroy(s_gs)
      case (ART_ACT_BLACKHOLE)
      case (ART_ACT_SKY, ART_ACT_NIGHTSKY, ART_ACT_OCEAN)
      case (ART_ACT_EULER3D);            call euler3d_destroy(s_eu3d)
      case (ART_ACT_MHD3D);              call mhd3d_destroy(s_mhd3d)
      end select
    end do

    call system_clock(c_run1)
    if (sound_on .or. cur_snd_mood /= 0) call tty_sound_stop(trim(snd_pid), trim(snd_wav))
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    if (len_trim(cap_path) > 0) then
      if (.not. act_is_rgb .or. contours_on .or. shade_on .or. lic_on) then
        call save_scene_png(trim(cap_path), disp_raw, w, h, cur_tid, 'swirltran studio', rst)
        if (.not. status_is_ok(rst)) then
          if (do_apng) call apng_finish(aw, fst)
          call particles_destroy(pc)
          deallocate(disp, disp_raw); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
        end if
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (do_apng) then
      call apng_finish(aw, fst)
      if (.not. status_is_ok(ast)) then
        call particles_destroy(pc)
        deallocate(disp, disp_raw); write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
      if (.not. status_is_ok(fst)) then
        call particles_destroy(pc)
        deallocate(disp, disp_raw); write(error_unit, '(a)') trim(fst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,i0,a,a)') 'saved animated PNG (', aw%frame_count, ' frames): ', trim(apng_out)
    end if
    call finish_scene_gif()
    if (.not. status_is_ok(act_err)) then
      call particles_destroy(pc)
      deallocate(disp, disp_raw)
      write(error_unit, '(a)') trim(act_err%message)
      stop 1, quiet=.true.
    end if
    if (is_headless) then
      wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,f8.2,a)') &
           'art_mode completed: acts=', acts_shown, ' frames=', f, ' grid=', w, 'x', h, &
           ' wall=', wall_ms, ' ms'
    end if
    if (allocated(rgb_act)) deallocate(rgb_act)
    if (allocated(prev_rgb)) deallocate(prev_rgb)
    deallocate(disp, disp_raw)
    call particles_destroy(pc)
  end subroutine run_studio_cli

  !> Dispatch an action returned by the floating Command Palette or status-bar click.
  subroutine apply_studio_tui_action(tui_act, tui_val, pstate, r, target_fps, &
       active_scene_num, cur_tid, act_part, show_part, auto_cycle, paused, &
       jump_act, next_act, toast_msg, toast_frames, display_prof, &
       afterglow_explicit, apply_live_theme_decay, apply_live_display_optics)
    integer, intent(in) :: tui_act, tui_val, target_fps, active_scene_num
    type(tui_palette_state_t), intent(inout) :: pstate
    type(renderer_t), intent(inout) :: r
    integer, intent(inout) :: cur_tid, jump_act, toast_frames
    logical, intent(inout) :: act_part, show_part, auto_cycle, paused, next_act
    character(len=*), intent(inout) :: toast_msg
    integer, intent(inout) :: display_prof
    logical, intent(in) :: afterglow_explicit
    procedure(apply_live_theme_decay_i) :: apply_live_theme_decay
    procedure(apply_live_display_optics_i) :: apply_live_display_optics
    real(sp) :: tau_ms

    select case (tui_act)
    case (TUI_ACT_NONE)
    case (TUI_ACT_CLOSE)
      call tui_palette_close(pstate)
      call renderer_invalidate(r)
    case (TUI_ACT_OPEN_MENU)
      call tui_palette_open(pstate, TUI_TAB_SCENES, active_scene_num, .true.)
    case (TUI_ACT_OPEN_HELP)
      call tui_palette_open(pstate, TUI_TAB_HELP, active_scene_num, .true.)
    case (TUI_ACT_SCENE)
      if (tui_val >= 1 .and. tui_val <= ART_NUM_ACTS) then
        jump_act = tui_val
        next_act = .true.
        call renderer_invalidate(r)
      end if
    case (TUI_ACT_NEXT_SCENE)
      jump_act = modulo(active_scene_num, ART_NUM_ACTS) + 1
      next_act = .true.
    case (TUI_ACT_THEME)
      if (tui_val >= 1 .and. tui_val <= NUM_THEMES) then
        cur_tid = tui_val
      else
        cur_tid = mod(cur_tid, NUM_THEMES) + 1
      end if
      call apply_live_theme_decay(r, cur_tid, target_fps)
      toast_msg = 'theme: ' // trim(palette_theme_name(cur_tid))
      toast_frames = 45
    case (TUI_ACT_DISPLAY)
      if (tui_val >= 1 .and. tui_val <= NUM_DISPLAY_PROFILES) then
        display_prof = tui_val
        call renderer_set_display(r, display_prof)
        if (.not. afterglow_explicit) then
          if (display_prof == DISPLAY_CRT) then
            tau_ms = palette_default_afterglow_ms(cur_tid)
            call renderer_set_decay(r, min(0.99_sp, exp(-1000.0_sp / &
                 (real(max(1, target_fps), sp) * tau_ms))))
          else if (.not. auto_cycle) then
            call renderer_set_decay(r, 0.0_sp)
          end if
        end if
      else
        call apply_live_display_optics(r, target_fps, cur_tid)
      end if
      toast_msg = 'optics: ' // trim(display_profile_name(display_prof))
      toast_frames = 45
    case (TUI_ACT_TOGGLE_PART)
      act_part = .not. act_part
      show_part = act_part
      toast_msg = merge('drifters: on ', 'drifters: off', act_part)
      toast_frames = 45
    case (TUI_ACT_TOGGLE_CYCLE)
      auto_cycle = .not. auto_cycle
      toast_msg = merge('auto-cycle: on ', 'scene locked   ', auto_cycle)
      toast_frames = 45
    case (TUI_ACT_TOGGLE_PAUSE)
      paused = .not. paused
    end select
  end subroutine apply_studio_tui_action
end module swirltran_studio_cli
