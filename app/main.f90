!> swirltran CLI: 100% standard Fortran 2018 fluid & weather simulator,
!> geophysical data lab, CRT phosphor gallery, and numerical benchmark.
!>
!> Pure standard Fortran 2018. Owns terminal lifecycle and guarantees clean
!> cursor, colour, and alternate-screen restoration on normal and error exits.
program swirltran_main
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit, &
       compiler_version, compiler_options
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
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
       write_studio_tui_png, &
       write_earth_showcase_png, &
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
       FLUID3D_VIEW_EMISSION, FLUID3D_VIEW_QCRIT, &
       fluid3d_sim_t, fluid3d_diag_t, fluid3d_init, &
       fluid3d_destroy, fluid3d_init_vortex_rings, fluid3d_init_plume, &
       fluid3d_init_taylor_green, fluid3d_set_les, fluid3d_set_view, &
       fluid3d_step, fluid3d_pulse, fluid3d_orbit, &
       fluid3d_zoom, fluid3d_set_cutaway, fluid3d_diagnostics, &
       fluid3d_checksum, fluid3d_render_scalar, fluid3d_render_rgb
  use swirltran_netcdf, only: vtk_write_volume_3d
  use swirltran_grib2, only: grib2_is_grib2_file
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
  use swirltran_mhd3d, only: mhd3d_t, mhd3d_diag_t, mhd3d_init, mhd3d_destroy, &
       mhd3d_init_fluxrope, mhd3d_init_blast, &
       mhd3d_step, mhd3d_suggest_dt, mhd3d_diagnostics, mhd3d_render_rgb
  use swirltran_gyre, only: gyre_sim_t, gyre_diag_t, GYRE_FORCING_DOUBLE, &
       GYRE_VIEW_JET, GYRE_VIEW_PSI, gyre_init, gyre_destroy, gyre_step, &
       gyre_init_double_gyre, gyre_inject_eddy, gyre_stir, gyre_diagnostics, &
       gyre_display_field, gyre_view_name, gyre_checksum
  use swirltran_jupiter, only: jupiter_sim_t, jupiter_diag_t, jupiter_init, &
       jupiter_destroy, jupiter_init_great_red_spot, jupiter_step, &
       jupiter_inject_storm, jupiter_stir, jupiter_diagnostics, &
       jupiter_display_field, jupiter_checksum
  use swirltran_gallery, only: gallery_t, gallery_begin, gallery_add, gallery_finish, &
       gallery_earth, gallery_baroclinic, gallery_mhd3d, gallery_euler3d, gallery_vibe, trigger_all
  use swirltran_earth, only: EARTH_PROJ_GLOBE, EARTH_PROJ_MAP, EARTH_PROJ_EQUAL_EARTH, &
       EARTH_LAYER_WIND, EARTH_LAYER_CLOUDS, EARTH_LAYER_TEMP, &
       EARTH_LAYER_VORT, EARTH_LAYER_PV, EARTH_LAYER_DATA, EARTH_NUM_LAYERS, &
       EARTH_DIS_NONE, EARTH_NUM_DISASTERS, MAX_GEO_EVENTS, &
       earth_sim_t, earth_event_t, earth_probe_t, earth_layer_name, earth_proj_name, &
       earth_disaster_name, earth_disaster_from_name, earth_trigger_disaster, &
       earth_clear_disasters, earth_init, earth_destroy, earth_step, &
       earth_attach_grid, earth_attach_atmosphere, earth_attach_atmosphere_series, &
       earth_attach_upper_air, &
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
       ART_ACT_MHD, ART_ACT_BAROCLINIC, ART_ACT_EULER3D, VIBE_MOOD_ALL, &
       ART_CAPTION_OFF, ART_CAPTION_PLACARD, ART_CAPTION_CONTROLS, &
       art_act_t, activity_tracker_t, scale_resolve_dims, art_get_act, &
       art_find_act_by_slug, art_act_frames, art_early_fade_frames, &
       vibe_mood_from_name, art_fade_envelope, art_act_seed, activity_reset, activity_update
  use swirltran_scene, only: scene_pack_t, scene_destroy, &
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
       tty_enable_mouse, tty_poll_event, tty_restore
  use swirltran_perf, only: QUALITY_AUTO, QUALITY_LOW, NUM_QUALITY_MODES, perf_gov_t, &
       quality_mode_from_name, quality_mode_name, perf_tier_name, perf_gov_init, &
       perf_gov_set_mode, perf_gov_update, perf_tier_sixel_colors, &
       perf_resolve_canvas, perf_act_render_dims
  use swirltran_audio, only: AUDIO_MOOD_SKY, AUDIO_MOOD_ZEN, audio_mood_name, &
       audio_mood_from_name, audio_generate_wav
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
  use swirltran_flowviz, only: flowviz_scalar_to_rgb, flowviz_upscale_rgb, flowviz_lic, &
       flowviz_blend_lic_rgb, flowviz_overlay_contours, flowviz_shade_heightfield
  use swirltran_extras, only: extras_enabled
  use swirltran_cli_util, only: ends_with_ci, to_lower_str, buf_append, &
       parse_cli_int, parse_cli_dp, parse_cli_sp, normalize_key_lower, &
       step_studio_fps, percentiles, save_scene_png_with_opts
  use swirltran_analysis, only: DERIVE_NONE, derive_kind_from_name
  use swirltran_data_cli, only: data_cli_cfg_t, check_scene_selection, &
       load_any_grid_to_pack, run_verify_png_cli, run_analyze_pack_cli, &
       run_import_generic_cli, run_info_cli, run_stats_cli, run_diff_cli, &
       run_slice_cli, run_spectrum_cli, run_export_cli, &
       run_helmholtz_cli, run_pod_cli, run_find_cli
  use swirltran_explore_cli, only: run_explore_cli
  use swirltran_quad_cli, only: run_quad_cli
  use swirltran_studio_cli, only: run_studio_cli
  use swirltran_noaa_cli, only: run_buoy_cli, run_solar_cli, run_hurdat2_cli
  use swirltran_bench_cli, only: run_benchmark_cli, run_swirlmark_cli, run_bench_archetypes_cli
  use swirltran_geo_cli, only: run_regrid_cli, run_clim_cli, run_verify_cli, &
       run_verify_order_cli, run_ensemble_cli, run_doctor_cli
  implicit none

  type(tui_palette_state_t) :: solo_pstate
  character(len=64) :: solo_toast
  character(len=24) :: help_topic
  integer :: solo_toast_frames, solo_hud_awake
  logical :: solo_hud_auto
  character(len=32) :: demo_name, demo_mode, theme_arg, adv_arg, pres_arg
  character(len=32) :: gen_case, preset_name, solver_arg, scale_arg, display_arg, color_arg, gfx_arg, quality_arg
  character(len=256) :: screenshot_path, apng_path, gif_path, out_dir, jsonl_path
  type(gif_writer_t) :: scene_gif
  character(len=256) :: scenario_path, replay_dir, record_input_path, replay_input_path
  character(len=256) :: sha256_path, import_asc_path, import_npy_path, import_csv_path
  character(len=256) :: import_nc_path, import_vtk_path, import_grib2_path
  character(len=256) :: open_path, analyze_dir, verify_png_path
  character(len=256) :: info_path, stats_path, diff_path_a, diff_path_b
  character(len=256) :: slice_path, spectrum_path, export_path
  character(len=256) :: helmholtz_path, pod_path, export_vtk_path
  character(len=256) :: find_path, explore_path, figure_path
  character(len=256) :: regrid_path, clim_path, verify_path_a, verify_path_b
  character(len=256) :: ens_path(8), overlay_path
  character(len=16) :: regrid_method_arg, clim_mode_arg, diff_regrid_method
  character(len=64) :: nc_var_arg
  character(len=16) :: export_fmt_arg, raw_dtype_arg, raw_order_arg, raw_endian_arg, contract_arg
  character(len=256) :: terrain_path, hurdat_path, buoy_path, solar_path
  character(len=64) :: sha_digest, storm_arg
  logical :: show_help, show_version, show_list, show_palette, want_stats, force_plain
  logical :: use_sync, show_hud, hud_set, no_alt, capture_readme, headless, ok
  logical :: run_bench, bench_sweep, run_swirlmark, swirlmark_compare_cpu, swirlmark_no_compare, run_quad, run_earth, cinema_mode
  logical :: run_doctor, swirlmark_all, bench_steps_set, run_verify_order
  character(len=32) :: verify_order_family
  integer :: n_ens
  character(len=16) :: earth_proj_arg, earth_layer_arg, earth_disaster_arg, quad_mode_arg
  character(len=24) :: earth_prog_arg
  character(len=32) :: earth_utc_arg
  logical :: earth_lon_set, earth_lat_set, earth_zoom_set
  real(dp) :: earth_lon_val, earth_lat_val, earth_zoom_val
  character(len=256) :: earth_data_path, earth_events_path
  character(len=:), allocatable :: examples
  logical :: size_set, seconds_set, interactive_on, art_mode, vibe_mode, act_sec_set
  integer :: vibe_mood_id
  character(len=24) :: vibe_mood_arg
  logical :: has_query_ij, has_query_ll, particles_on, beta_set, out_dir_set
  logical :: continuous_vis, afterglow_explicit, studio_menu_init, studio_locked
  logical :: theme_set, display_set, fps_set, adv_set, pres_set, hyst_set, gfx_set
  logical :: eco_mode, dither_on, dither_set, contours_on, shade_on, lic_on
  logical :: sound_on, run_soundtrack
  character(len=24) :: soundtrack_mood_arg
  real(sp) :: lic_phase
  logical :: json_out, csv_out, all_frames_on, all_fields_on, spectrum_hann
  logical :: index_space_on, force_overwrite_on
  logical :: has_diff_tol, has_slice_x, has_slice_y, has_probe, has_probe_ll
  logical :: raw_mode, fseq_mode, has_raw_shape, has_vmin, has_vmax, log_scale_on, watch_mode, seed_set
  logical :: les_on, qcrit_on, euler_order_set, scope_on, nc_level_set, nc_all_levels_on, explore_3d_on
  logical :: has_gt, has_lt, has_between, find_bottom, has_bbox
  logical :: ra_set, pr_set, re_set, ri_set, atwood_set, has_specialized
  integer :: fps, seconds, max_frames, nx, ny, hysteresis, quant_step, gfx_proto, quality_mode
  integer :: adv_scheme, pres_method, nx_art, ny_art
  integer :: bench_steps, bench_reps, swirlmark_max_tier, cinema_w, cinema_h, act_seconds, studio_start_act
  integer :: query_ix, query_iy, replay_field, query_frame, u_field_idx, v_field_idx, pod_modes, euler_order
  integer :: derive_kind, find_top_k
  integer :: raw_nx, raw_ny, slice_x_idx, slice_y_idx, probe_ix, probe_iy, seed_val, nc_level_idx
  integer(i64) :: raw_skip_bytes
  real(sp) :: decay_lambda, afterglow_ms
  real(dp) :: ra_val, pr_val, re_val, beta_val, ri_val, atwood_val, query_lat, query_lon
  real(dp) :: diff_tol, vmin_val, vmax_val, probe_lat, probe_lon
  real(dp) :: gt_val, lt_val, between_lo, between_hi, bbox_lat0, bbox_lat1, bbox_lon0, bbox_lon1
  type(scenario_cfg_t) :: scfg
  integer :: gfx_frame_seq, gfx_last_w, gfx_last_h
  logical :: gfx_kitty_anim, gfx_sixel_persist, gfx_sixel_primed
  character(len=32) :: env_gfx_probe
  integer :: env_gfx_len
  integer :: theme_id, display_prof, mode, env_cols, env_rows
  logical :: env_found
  type(status_t) :: st
  character(len=8) :: gen_ck

  solo_toast = ''
  solo_toast_frames = 0
  solo_hud_auto = .true.
  solo_hud_awake = 120
  help_topic = ''
  demo_name = ''
  demo_mode = 'swirl'
  theme_arg = 'amber'
  adv_arg = 'maccormack'
  pres_arg = 'dct'
  gen_case = ''
  preset_name = ''
  solver_arg = 'mac'
  run_doctor = .false.
  swirlmark_all = .false.
  bench_steps_set = .false.
  run_verify_order = .false.
  verify_order_family = 'all'
  n_ens = 0
  regrid_path = ''
  clim_path = ''
  verify_path_a = ''
  verify_path_b = ''
  ens_path = ''
  overlay_path = ''
  regrid_method_arg = ''
  clim_mode_arg = ''
  diff_regrid_method = ''
  scale_arg = ''
  display_arg = 'oled'
  color_arg = 'auto'
  gfx_arg = 'half'
  gfx_proto = GFX_HALF
  quality_arg = 'auto'
  quality_mode = QUALITY_AUTO
  gfx_frame_seq = 0
  gfx_last_w = 0
  gfx_last_h = 0
  gfx_sixel_primed = .false.
  call get_environment_variable('KITTY_WINDOW_ID', env_gfx_probe, length=env_gfx_len)
  gfx_kitty_anim = (env_gfx_len > 0)
  call get_environment_variable('XTERM_VERSION', env_gfx_probe, length=env_gfx_len)
  gfx_sixel_persist = (env_gfx_len > 0)
  display_prof = DISPLAY_OLED
  screenshot_path = ''
  apng_path = ''
  gif_path = ''
  out_dir = '.'
  jsonl_path = ''
  scenario_path = ''
  replay_dir = ''
  record_input_path = ''
  replay_input_path = ''
  sha256_path = ''
  import_asc_path = ''
  import_npy_path = ''
  import_csv_path = ''
  import_nc_path = ''
  import_grib2_path = ''
  import_vtk_path = ''
  open_path = ''
  analyze_dir = ''
  verify_png_path = ''
  info_path = ''
  stats_path = ''
  diff_path_a = ''
  diff_path_b = ''
  slice_path = ''
  spectrum_path = ''
  export_path = ''
  helmholtz_path = ''
  pod_path = ''
  export_vtk_path = ''
  find_path = ''
  explore_path = ''
  figure_path = ''
  nc_var_arg = ''
  nc_level_idx = 1
  nc_level_set = .false.
  nc_all_levels_on = .false.
  explore_3d_on = .false.
  export_fmt_arg = ''
  raw_dtype_arg = 'f32'
  raw_order_arg = 'c'
  raw_endian_arg = 'le'
  terrain_path = ''
  hurdat_path = ''
  buoy_path = ''
  solar_path = ''
  storm_arg = ''
  show_help = .false.
  show_version = .false.
  show_list = .false.
  show_palette = .false.
  want_stats = .false.
  force_plain = .false.
  use_sync = .true.
  show_hud = .false.
  hud_set = .false.
  no_alt = .false.
  capture_readme = .false.
  headless = .false.
  run_bench = .false.
  bench_sweep = .false.
  run_swirlmark = .false.
  swirlmark_compare_cpu = .false.
  swirlmark_no_compare = .false.
  run_quad = .false.
  quad_mode_arg = 'flagship'
  run_earth = .false.
  earth_proj_arg = 'globe'
  earth_layer_arg = 'wind'
  earth_disaster_arg = ''
  earth_prog_arg = ''
  earth_utc_arg = ''
  earth_lon_set = .false.; earth_lat_set = .false.; earth_zoom_set = .false.
  earth_lon_val = -44.0_dp; earth_lat_val = 20.0_dp; earth_zoom_val = 1.0_dp
  earth_data_path = ''
  earth_events_path = ''
  cinema_mode = .false.
  cinema_w = 1920
  cinema_h = 1080
  swirlmark_max_tier = SWIRLMARK_NUM_TIERS
  size_set = .false.
  seconds_set = .false.
  interactive_on = .false.
  art_mode = .false.
  vibe_mode = .false.
  vibe_mood_id = VIBE_MOOD_ALL
  vibe_mood_arg = 'all'
  act_sec_set = .false.
  has_query_ij = .false.
  has_query_ll = .false.
  particles_on = .false.
  beta_set = .false.
  out_dir_set = .false.
  afterglow_explicit = .false.
  studio_menu_init = .false.
  studio_locked = .false.
  theme_set = .false.; display_set = .false.; fps_set = .false.
  adv_set = .false.; pres_set = .false.; hyst_set = .false.; gfx_set = .false.
  eco_mode = .false.; dither_on = .false.; dither_set = .false.
  sound_on = .false.; run_soundtrack = .false.; soundtrack_mood_arg = 'sky'
  contours_on = .false.; shade_on = .false.; lic_on = .false.; lic_phase = 0.0_sp
  json_out = .false.; csv_out = .false.; all_frames_on = .false.
  all_fields_on = .false.; spectrum_hann = .false.; has_probe_ll = .false.
  contract_arg = ''; index_space_on = .false.; force_overwrite_on = .false.
  has_diff_tol = .false.; has_slice_x = .false.; has_slice_y = .false.; has_probe = .false.
  raw_mode = .false.; fseq_mode = .false.; has_raw_shape = .false.; has_vmin = .false.; has_vmax = .false.
  les_on = .false.; qcrit_on = .false.; euler_order_set = .false.; scope_on = .false.
  has_gt = .false.; has_lt = .false.; has_between = .false.; find_bottom = .false.; has_bbox = .false.
  derive_kind = DERIVE_NONE; find_top_k = 10
  gt_val = 0.0_dp; lt_val = 0.0_dp; between_lo = 0.0_dp; between_hi = 0.0_dp
  bbox_lat0 = -90.0_dp; bbox_lat1 = 90.0_dp; bbox_lon0 = -180.0_dp; bbox_lon1 = 180.0_dp
  log_scale_on = .false.; watch_mode = .false.; seed_set = .false.
  ra_set = .false.; pr_set = .false.; re_set = .false.
  ri_set = .false.; atwood_set = .false.
  studio_start_act = 0
  fps = 30
  seconds = 60
  act_seconds = 14
  max_frames = -1
  nx = 160
  ny = 96
  hysteresis = 4
  quant_step = 3
  bench_steps = 50
  bench_reps = 5
  query_ix = 1
  query_iy = 1
  replay_field = 1
  query_frame = 1
  u_field_idx = 0; v_field_idx = 0; pod_modes = 5; euler_order = 2
  raw_nx = 0; raw_ny = 0; raw_skip_bytes = 0_i64
  slice_x_idx = 1; slice_y_idx = 1; probe_ix = 1; probe_iy = 1
  probe_lat = 0.0_dp; probe_lon = 0.0_dp
  seed_val = 42
  diff_tol = 0.0_dp; vmin_val = 0.0_dp; vmax_val = 1.0_dp
  decay_lambda = 0.0_sp
  afterglow_ms = 0.0_sp
  ra_val = 1.2e5_dp
  pr_val = 0.7_dp
  re_val = 100.0_dp
  beta_val = 2.2_dp
  ri_val = 0.04_dp
  atwood_val = 0.25_dp
  query_lat = 0.0_dp
  query_lon = 0.0_dp

  examples = bundled_examples()
  call parse_cli(ok)
  if (.not. ok) stop 2, quiet=.true.
  if (vibe_mode) then
    call vibe_mood_from_name(trim(vibe_mood_arg), vibe_mood_id, st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message); stop 2, quiet=.true.
    end if
    if (.not. fps_set) fps = 24
    if (.not. act_sec_set) act_seconds = 42
    if (.not. hud_set) show_hud = .false.
    particles_on = .true.
  else if (art_mode .and. studio_locked .and. studio_start_act >= 25 .and. (.not. fps_set)) then
    fps = 24
  end if
  if (eco_mode .and. (.not. fps_set)) fps = 10
  call quality_mode_from_name(trim(quality_arg), quality_mode, st)
  if (.not. status_is_ok(st)) then
    write(error_unit, '(a)') trim(st%message); stop 2, quiet=.true.
  end if
  if (quality_mode == QUALITY_LOW .and. (.not. fps_set)) fps = 15

  mode = detect_color_mode()
  select case (trim(color_arg))
  case ('truecolor', '24bit', 'true')
    mode = MODE_TRUE
  case ('256', 'xterm256')
    mode = MODE_256
  case ('plain', 'none', 'off')
    mode = MODE_PLAIN
  end select
  if (force_plain) mode = MODE_PLAIN
  if (((vibe_mode .or. run_earth .or. (art_mode .and. studio_locked .and. studio_start_act >= 25)) .and. &
       (.not. gfx_set) .and. (.not. headless) .and. mode /= MODE_PLAIN) .or. trim(gfx_arg) == 'auto') then
    gfx_proto = gfx_detect_protocol()
    if (gfx_proto == GFX_HALF .and. (.not. headless) .and. mode /= MODE_PLAIN .and. &
        (vibe_mode .or. art_mode .or. run_earth)) then
      ! Defer live VT100 DA1 / Kitty APC probe to raw tty startup (catches foot with TERM=xterm-256color).
      gfx_proto = GFX_AUTO
    end if
  else
    call gfx_protocol_from_name(trim(gfx_arg), gfx_proto, st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message); stop 2, quiet=.true.
    end if
  end if
  if (mode == MODE_PLAIN) gfx_proto = GFX_HALF

  if (show_help) then
    call print_help(mode)
    stop 0, quiet=.true.
  end if

  if (show_version) then
    call print_version()
    stop 0, quiet=.true.
  end if

  if (show_list) then
    call print_catalog(mode)
    stop 0, quiet=.true.
  end if

  if (len_trim(scenario_path) > 0) then
    call scenario_read_nml(trim(scenario_path), scfg, st, examples)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message)
      stop 2, quiet=.true.
    end if
    if (.not. theme_set) theme_arg = scfg%theme
    if (.not. display_set) display_arg = scfg%display
    if (.not. adv_set) adv_arg = scfg%advection
    if (.not. pres_set) pres_arg = scfg%pressure
    if (.not. size_set) then
      nx = scfg%nx; ny = scfg%ny
    end if
    if (.not. fps_set) fps = scfg%fps
    if (max_frames < 0) max_frames = scfg%frames
    if (.not. hyst_set) hysteresis = scfg%hysteresis
    if (.not. seed_set) then
      seed_val = scfg%seed
      if (scfg%seed /= 42) seed_set = .true.
    end if
    if (.not. ra_set) ra_val = scfg%ra
    if (.not. pr_set) pr_val = scfg%pr
    if (.not. re_set) re_val = scfg%re
    if (.not. beta_set) then
      beta_val = scfg%beta
      beta_set = .true.
    end if
    if (.not. ri_set) ri_val = scfg%ri
    if (.not. atwood_set) atwood_val = scfg%atwood
    if (.not. afterglow_explicit .and. scfg%afterglow_ms > 0.0_sp) then
      afterglow_ms = scfg%afterglow_ms
      afterglow_explicit = .true.
    end if
    select case (trim(scfg%mode))
    case ('thermal', 'karman', 'cyclone', 'kh', 'rt', 'fujiwhara', 'gyre', 'jupiter', &
          'shallow-water', 'swe', 'tsunami', 'runup', 'shoreline', 'lava', '3d', 'vortex3d', 'cube', 'plume3d', &
          'tg3d', 'taylor3d', &
          'euler3d', 'blast3d', 'sedov3d', 'shock3d', 'bubble3d', 'implosion3d', &
          'euler', 'shock', 'mach', 'schlieren', 'bubble', 'blast', 'riemann', 'sod', &
          'shuosher', 'shu-osher', 'shock-entropy', &
          'mhd', 'plasma', 'orszag', 'reconnection', 'harris', 'briowu', 'brio-wu', 'alfven', 'flare', &
          'mhd3d', 'fluxrope3d', 'mhdblast3d')
      if (len_trim(preset_name) == 0) preset_name = trim(scfg%mode)
    case default
      if (len_trim(demo_name) == 0) demo_name = trim(scfg%mode)
    end select
  end if

  if (len_trim(scale_arg) > 0 .and. (.not. size_set)) then
    if (headless .or. mode == MODE_PLAIN .or. run_bench .or. bench_sweep) then
      call tty_query_env_size(env_cols, env_rows, env_found)
    else
      call tty_query_size(env_cols, env_rows, env_found)
    end if
    call scale_resolve_dims(trim(scale_arg), run_bench .or. bench_sweep, &
         env_cols, env_rows, env_found, nx, ny, st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message)
      stop 2, quiet=.true.
    end if
    size_set = .true.
  end if

  call palette_theme_from_name(theme_arg, theme_id, st)
  if (.not. status_is_ok(st)) then
    write(error_unit, '(a)') trim(st%message)
    stop 2, quiet=.true.
  end if

  call display_profile_from_name(display_arg, display_prof, st)
  if (.not. status_is_ok(st)) then
    write(error_unit, '(a)') trim(st%message)
    stop 2, quiet=.true.
  end if

  if (.not. afterglow_explicit) then
    if (art_mode) then
      afterglow_ms = palette_default_afterglow_ms(THEME_AMBER)
    else if (display_prof == DISPLAY_CRT) then
      afterglow_ms = palette_default_afterglow_ms(theme_id)
    end if
  end if

  if (afterglow_ms > 0.0_sp) then
    ! Convert physical afterglow time constant tau_ms to per-frame lambda = exp(-dt/tau) (#24).
    decay_lambda = min(0.99_sp, exp(-1000.0_sp / (real(fps, sp) * afterglow_ms)))
  end if
  if (hysteresis > 0 .and. hysteresis < quant_step) then
    write(error_unit, '(a,i0,a,i0,a,i0,a)') 'warning: --hysteresis ', hysteresis, &
         ' is below quant_step=', quant_step, ' and acts identically to 0 (use >= ', quant_step, ' or 0)'
  end if

  if (hud_set) then
    solo_hud_auto = .false.
  else
    solo_hud_auto = .true.
    solo_hud_awake = max(60, 4 * fps)
  end if

  if (len_trim(earth_data_path) > 0 .and. .not. run_earth) open_path = earth_data_path
  if (len_trim(open_path) > 0) call dispatch_open_path(trim(open_path))
  call validate_outputs()

  if (len_trim(sha256_path) > 0) then
    call sha256_file(trim(sha256_path), sha_digest, st, examples)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message)
      stop 1, quiet=.true.
    end if
    write(output_unit, '(a,a,a)') sha_digest, '  ', trim(sha256_path)
    stop 0, quiet=.true.
  end if

  if (len_trim(verify_png_path) > 0) then
    call run_verify_png_cli(trim(verify_png_path))
    stop 0, quiet=.true.
  end if

  if (len_trim(import_asc_path) > 0) then
    call asc_import_to_scene_pack(trim(import_asc_path), trim(out_dir), &
         'grid_value', '1', gen_ck, st, examples)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message)
      stop 1, quiet=.true.
    end if
    write(output_unit, '(a,a,a,a,a)') 'imported ESRI .asc ', trim(import_asc_path), &
         ' -> ', trim(out_dir), '  checksum=0x' // trim(gen_ck)
    stop 0, quiet=.true.
  end if

  if (len_trim(import_npy_path) > 0) then
    call npy_import_to_scene_pack(trim(import_npy_path), trim(out_dir), &
         'tensor_field', '1', gen_ck, st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message)
      stop 1, quiet=.true.
    end if
    write(output_unit, '(a,a,a,a,a)') 'imported NumPy .npy ', trim(import_npy_path), &
         ' -> ', trim(out_dir), '  checksum=0x' // trim(gen_ck)
    stop 0, quiet=.true.
  end if

  if (len_trim(import_csv_path) > 0) then
    call csv_import_to_scene_pack(trim(import_csv_path), trim(out_dir), &
         'grid_value', '1', gen_ck, st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message)
      stop 1, quiet=.true.
    end if
    write(output_unit, '(a,a,a,a,a)') 'imported CSV/TSV ', trim(import_csv_path), &
         ' -> ', trim(out_dir), '  checksum=0x' // trim(gen_ck)
    stop 0, quiet=.true.
  end if

  if (len_trim(import_nc_path) > 0) then
    call run_import_generic_cli(trim(import_nc_path), trim(out_dir), 'NetCDF-3', make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (len_trim(import_vtk_path) > 0) then
    call run_import_generic_cli(trim(import_vtk_path), trim(out_dir), 'VTK', make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (len_trim(import_grib2_path) > 0) then
    call run_import_generic_cli(trim(import_grib2_path), trim(out_dir), 'GRIB2', make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (run_doctor) then
    call run_doctor_cli(json_out)
    stop 0, quiet=.true.
  end if

  if (len_trim(regrid_path) > 0) then
    if (.not. out_dir_set .or. .not. has_raw_shape) then
      write(error_unit, '(a)') 'regrid requires --out DIR and --shape WxH'
      stop 2, quiet=.true.
    end if
    call run_regrid_cli(trim(regrid_path), trim(out_dir), raw_nx, raw_ny, &
         trim(regrid_method_arg), replay_field, make_data_cli_cfg(), json_out)
    stop 0, quiet=.true.
  end if

  if (len_trim(clim_path) > 0) then
    call run_clim_cli(trim(clim_path), trim(clim_mode_arg), replay_field, make_data_cli_cfg(), json_out)
    stop 0, quiet=.true.
  end if

  if (run_verify_order) then
    call run_verify_order_cli(trim(verify_order_family), json_out)
    stop 0, quiet=.true.
  end if

  if (len_trim(verify_path_a) > 0) then
    call run_verify_cli(trim(verify_path_a), trim(verify_path_b), replay_field, &
         len_trim(diff_regrid_method) > 0, trim(diff_regrid_method), make_data_cli_cfg(), &
         json_out=json_out, all_frames=all_frames_on, &
         plot_path=trim(merge(figure_path, screenshot_path, len_trim(figure_path) > 0)))
    stop 0, quiet=.true.
  end if

  if (n_ens > 0) then
    if (.not. out_dir_set) then
      write(error_unit, '(a)') 'ensemble requires --out DIR'
      stop 2, quiet=.true.
    end if
    call run_ensemble_cli(ens_path, n_ens, trim(out_dir), replay_field, make_data_cli_cfg(), json_out)
    stop 0, quiet=.true.
  end if

  if (len_trim(info_path) > 0) then
    call run_info_cli(trim(info_path), make_data_cli_cfg(), query_frame, replay_field)
    stop 0, quiet=.true.
  end if

  if (len_trim(stats_path) > 0) then
    call run_stats_cli(trim(stats_path), query_frame, replay_field, make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (len_trim(diff_path_a) > 0) then
    call run_diff_cli(trim(diff_path_a), trim(diff_path_b), query_frame, replay_field, &
         trim(screenshot_path), make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (len_trim(slice_path) > 0) then
    call run_slice_cli(trim(slice_path), query_frame, replay_field, make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (len_trim(spectrum_path) > 0) then
    call run_spectrum_cli(trim(spectrum_path), query_frame, replay_field, &
         trim(screenshot_path), make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (len_trim(helmholtz_path) > 0) then
    call run_helmholtz_cli(trim(helmholtz_path), query_frame, make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (len_trim(pod_path) > 0) then
    call run_pod_cli(trim(pod_path), replay_field, trim(screenshot_path), make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (len_trim(find_path) > 0) then
    call run_find_cli(trim(find_path), query_frame, replay_field, make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (len_trim(explore_path) > 0) then
    call run_explore_cli(trim(explore_path), query_frame, replay_field, mode, &
         merge(theme_id, THEME_THERMAL, theme_set), display_prof, fps, max_frames, &
         use_sync, no_alt, headless, interactive_on .or. (.not. headless .and. mode /= MODE_PLAIN), &
         hysteresis, quant_step, dither_on, dither_set, log_scale_on, scope_on, &
         has_vmin, vmin_val, has_vmax, vmax_val, trim(screenshot_path), make_data_cli_cfg(), &
         explore_3d_on, trim(figure_path), contours_on, gfx_proto)
    stop 0, quiet=.true.
  end if

  if (len_trim(export_path) > 0) then
    call run_export_cli(trim(export_path), trim(export_fmt_arg), trim(out_dir), &
         query_frame, replay_field, make_data_cli_cfg())
    stop 0, quiet=.true.
  end if

  if (len_trim(analyze_dir) > 0) then
    call run_analyze_pack_cli(trim(analyze_dir), query_frame, replay_field)
    stop 0, quiet=.true.
  end if

  if (len_trim(buoy_path) > 0) then
    call run_buoy_cli(trim(buoy_path), examples)
    stop 0, quiet=.true.
  end if

  if (len_trim(solar_path) > 0 .and. len_trim(preset_name) == 0) then
    call run_solar_cli(trim(solar_path), examples)
    stop 0, quiet=.true.
  end if

  ! Interactive live color terminals run continuously until 'q'/Ctrl-C unless
  ! bounded by --seconds, --frames, --headless, --stats, --plain, or capture/log flags.
  ! Never force interactive raw polling onto --replay (safe for stdout redirection).
  continuous_vis = (.not. headless) .and. (.not. seconds_set) .and. (max_frames <= 0) .and. &
       (.not. want_stats) .and. (len_trim(screenshot_path) == 0) .and. &
       (len_trim(apng_path) == 0) .and. (len_trim(gif_path) == 0) .and. &
       (len_trim(record_input_path) == 0) .and. &
       (len_trim(replay_input_path) == 0) .and. (len_trim(replay_dir) == 0) .and. &
       (mode /= MODE_PLAIN)
  if (continuous_vis) then
    interactive_on = .true.
    if (.not. hud_set) show_hud = .true.
    ! Auto-fit live interactive sessions to real terminal dimensions when --size/--scale omitted.
    if ((.not. size_set) .and. len_trim(scenario_path) == 0 .and. &
        (art_mode .or. len_trim(preset_name) > 0 .or. len_trim(demo_name) > 0)) then
      call tty_query_size(env_cols, env_rows, env_found)
      if (env_found .and. env_cols >= 40 .and. env_rows >= 14) then
        nx = max(64, min(320, env_cols - mod(env_cols, 2)))
        ny = max(32, min(192, 2 * max(12, env_rows - 2)))
        size_set = .true.
      end if
    end if
  end if

  ! Seamless 2026+ Studio upgrade: launching any standard scene directly on a live
  ! interactive color terminal (e.g. `swirltran jupiter`) enters the unified Studio
  ! locked on that scene so Tab opens the Command Palette and themes/optics/scenes
  ! switch live without ever restarting. Specialized solver flags bypass straight
  ! to the dedicated solver routine.
  has_specialized = ra_set .or. pr_set .or. re_set .or. beta_set .or. ri_set .or. &
       atwood_set .or. adv_set .or. pres_set .or. les_on .or. qcrit_on .or. euler_order_set .or. &
       (len_trim(export_vtk_path) > 0) .or. (len_trim(terrain_path) > 0) .or. &
       (len_trim(scenario_path) > 0)
  if (continuous_vis .and. (.not. art_mode) .and. (.not. has_specialized)) then
    if (len_trim(preset_name) > 0) then
      studio_start_act = art_find_act_by_slug(trim(preset_name))
    else if (len_trim(demo_name) > 0) then
      studio_start_act = art_find_act_by_slug(trim(demo_name))
    end if
    if (studio_start_act >= 1 .and. studio_start_act <= ART_NUM_ACTS) then
      art_mode = .true.
      studio_locked = .true.
      if (.not. afterglow_explicit .and. display_prof == DISPLAY_CRT) then
        afterglow_ms = palette_default_afterglow_ms(theme_id)
        decay_lambda = min(0.99_sp, exp(-1000.0_sp / (real(fps, sp) * afterglow_ms)))
      end if
    end if
  end if

  if (len_trim(hurdat_path) > 0 .and. (.not. run_earth)) then
    call run_hurdat2_cli(trim(hurdat_path), trim(storm_arg), out_dir_set, &
         trim(out_dir), nx, ny, theme_id, display_prof, cinema_mode, cinema_w, cinema_h, &
         trim(screenshot_path), trim(apng_path), trim(gif_path), examples)
    stop 0, quiet=.true.
  end if

  if (run_swirlmark) then
    if (swirlmark_all) then
      call run_bench_archetypes_cli(size_set, nx, ny, merge(bench_steps, 4, bench_steps_set), &
           bench_reps, trim(jsonl_path), trim(screenshot_path), trim(overlay_path), &
           steps_set=bench_steps_set)
    else
      call run_swirlmark_cli(swirlmark_max_tier, bench_reps, mode, trim(jsonl_path), &
           trim(screenshot_path), swirlmark_compare_cpu, swirlmark_no_compare)
    end if
    stop 0, quiet=.true.
  end if

  if (run_bench .or. bench_sweep) then
    call run_benchmark_cli(bench_sweep, size_set, nx, ny, bench_steps, &
         bench_reps, trim(solver_arg), trim(jsonl_path), &
         steps_set=bench_steps_set, card_path=trim(screenshot_path), &
         overlay_path=trim(overlay_path))
    stop 0, quiet=.true.
  end if

  if (capture_readme) then
    call run_capture_readme()
    stop 0, quiet=.true.
  end if

  if (len_trim(gen_case) > 0) then
    call generate_scene_pack(trim(gen_case), trim(out_dir), nx, ny, &
         max(1, merge(max_frames, 5, max_frames > 0)), gen_ck, st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message)
      stop 1, quiet=.true.
    end if
    if (trim(gen_case) == 'puget_sound_pscz') then
      write(output_unit, '(a,a,a,a,a)') 'generated Synthetic schematic; no archived data (', &
           trim(gen_case), ') -> ', trim(out_dir), '  checksum=0x' // trim(gen_ck)
    else
      write(output_unit, '(a,a,a,a,a,a)') 'generated scene_pack ', trim(gen_case), &
           ' -> ', trim(out_dir), '  checksum=0x', trim(gen_ck)
    end if
    stop 0, quiet=.true.
  end if

  if (show_palette) then
    call run_palette_showcase(mode)
    if (len_trim(screenshot_path) > 0) then
      call write_palette_sheet_png(trim(screenshot_path), st)
      if (.not. status_is_ok(st)) then
        write(error_unit, '(a)') trim(st%message)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(screenshot_path)
    end if
    stop 0, quiet=.true.
  end if

  if (len_trim(replay_dir) > 0) then
    call run_scene_replay(trim(replay_dir), mode, theme_id, fps, use_sync, &
         show_hud, no_alt, headless, interactive_on, hysteresis, decay_lambda, &
         trim(screenshot_path), replay_field, has_query_ij, query_ix, query_iy, &
         has_query_ll, query_lat, query_lon, query_frame, max_frames)
    stop 0, quiet=.true.
  end if

  if (run_earth) then
    call run_earth_mode(mode, merge(theme_id, THEME_THERMAL, theme_set), nx, ny, &
         fps, seconds, max_frames, use_sync, no_alt, headless, interactive_on, &
         trim(earth_proj_arg), trim(earth_layer_arg), trim(earth_disaster_arg), &
         trim(earth_data_path), trim(screenshot_path), trim(storm_arg), trim(hurdat_path), &
         trim(earth_events_path))
    stop 0, quiet=.true.
  end if

  if (run_quad) then
    call run_quad_cli(trim(quad_mode_arg), mode, nx, ny, fps, seconds, max_frames, use_sync, no_alt, &
         headless, interactive_on, trim(screenshot_path), size_set, seconds_set, hud_set, show_hud, &
         hysteresis, quant_step, dither_on, dither_set, display_prof, gfx_proto)
    stop 0, quiet=.true.
  end if

  if (run_soundtrack) then
    call audio_mood_from_name(trim(soundtrack_mood_arg), mode, st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message); stop 2, quiet=.true.
    end if
    if (.not. out_dir_set) out_dir = 'swirltran-' // trim(audio_mood_name(mode)) // '.wav'
    if (.not. seconds_set) seconds = 20
    call audio_generate_wav(trim(out_dir), mode, int(seed_val, i64), real(seconds, sp), st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message); stop 1, quiet=.true.
    end if
    write(output_unit, '(a,a,a,a,a,i0,a)') 'Wrote pure-Fortran stereo WAV: ', trim(out_dir), &
         ' (mood=', trim(audio_mood_name(mode)), ', ', max(2, min(90, seconds)), 's, 44.1kHz PCM16)'
    stop 0, quiet=.true.
  end if

  if (art_mode) then
    nx_art = max(16, min(4096, nx - mod(nx, 2)))
    ny_art = max(16, min(4096, ny - mod(ny, 2)))
    call run_studio_cli(mode, nx_art, ny_art, fps, seconds, seconds_set, act_seconds, max_frames, &
         use_sync, show_hud, no_alt, headless, .true., hysteresis, &
         decay_lambda, trim(screenshot_path), trim(apng_path), particles_on, &
         studio_start_act, studio_locked, studio_menu_init, theme_id, theme_set, &
         display_prof, gfx_proto, quant_step, hud_set, dither_on, dither_set, &
         afterglow_explicit, contours_on, shade_on, lic_on, lic_phase, trim(gif_path), &
         pace_frame, write_rgb_gfx_frame, record_gif_frame, finish_scene_gif, &
         save_scene_png, apply_live_theme_decay, apply_live_display_optics, &
         vibe_mode_opt=vibe_mode, vibe_mood_opt=vibe_mood_id, quality_mode_opt=quality_mode, &
         sound_init_opt=sound_on)
    stop 0, quiet=.true.
  end if

  if (len_trim(preset_name) > 0) then
    if (trim(preset_name) == 'thermal') then
      call run_thermal_preset(mode, theme_id, nx, ny, fps, seconds, max_frames, &
           ra_val, pr_val, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'karman') then
      call run_karman_preset(mode, theme_id, nx, ny, fps, seconds, max_frames, &
           re_val, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'cyclone') then
      call run_cyclone_preset(mode, theme_id, nx, ny, fps, seconds, max_frames, &
           beta_val, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'kh') then
      call run_kh_preset(mode, theme_id, nx, ny, fps, seconds, max_frames, &
           ri_val, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'rt' .or. trim(preset_name) == 'rayleigh-taylor') then
      call run_rt_preset(mode, theme_id, nx, ny, fps, seconds, max_frames, &
           atwood_val, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), &
           trim(apng_path), particles_on)
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'fujiwhara') then
      call run_fujiwhara_preset(mode, theme_id, nx, ny, fps, seconds, max_frames, &
           use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'gyre') then
      call run_gyre_preset(mode, theme_id, nx, ny, fps, seconds, max_frames, &
           beta_val, beta_set, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), &
           trim(apng_path), particles_on)
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'jupiter') then
      call run_jupiter_preset(mode, theme_id, nx, ny, fps, seconds, max_frames, &
           beta_val, beta_set, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), &
           trim(apng_path), particles_on)
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'shallow-water' .or. trim(preset_name) == 'swe') then
      call run_swe_preset(mode, theme_id, nx, ny, fps, seconds, max_frames, &
           use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), &
           .false., trim(terrain_path))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'tsunami') then
      call run_swe_preset(mode, theme_id, nx, ny, fps, seconds, max_frames, &
           use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), &
           .true., trim(terrain_path))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'runup' .or. trim(preset_name) == 'shoreline') then
      call run_runup_preset(mode, merge(theme_id, THEME_ICE, theme_set), nx, ny, fps, seconds, &
           max_frames, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), trim(terrain_path))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'lava' .or. trim(preset_name) == 'lava-lamp') then
      call run_lava_preset(mode, merge(theme_id, THEME_THERMAL, theme_set), nx, ny, fps, seconds, &
           max_frames, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), trim(apng_path))
      stop 0, quiet=.true.
    else if (trim(preset_name) == '3d' .or. trim(preset_name) == 'vortex3d' .or. &
             trim(preset_name) == 'cube' .or. trim(preset_name) == 'plume3d' .or. &
             trim(preset_name) == 'tg3d' .or. trim(preset_name) == 'taylor3d') then
      call run_3d_preset(mode, merge(theme_id, THEME_ICE, theme_set), nx, ny, fps, seconds, &
           max_frames, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), trim(apng_path), &
           merge(FLUID3D_PRESET_PLUME, merge(FLUID3D_PRESET_TAYLOR_GREEN, FLUID3D_PRESET_VORTEX_RINGS, &
                 trim(preset_name) == 'tg3d' .or. trim(preset_name) == 'taylor3d'), &
                 trim(preset_name) == 'plume3d'))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'euler3d' .or. trim(preset_name) == 'blast3d' .or. &
             trim(preset_name) == 'sedov3d' .or. trim(preset_name) == 'shock3d' .or. &
             trim(preset_name) == 'bubble3d' .or. trim(preset_name) == 'implosion3d') then
      call run_euler3d_preset(mode, merge(theme_id, THEME_THERMAL, theme_set), nx, ny, fps, seconds, &
           max_frames, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), trim(apng_path), &
           trim(preset_name))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'euler' .or. trim(preset_name) == 'shock' .or. &
             trim(preset_name) == 'mach' .or. trim(preset_name) == 'schlieren' .or. &
             trim(preset_name) == 'bubble' .or. trim(preset_name) == 'blast' .or. &
             trim(preset_name) == 'riemann' .or. trim(preset_name) == 'sod' .or. &
             trim(preset_name) == 'shuosher' .or. trim(preset_name) == 'shu-osher' .or. &
             trim(preset_name) == 'shock-entropy') then
      call run_euler_preset(mode, merge(theme_id, THEME_THERMAL, theme_set), nx, ny, fps, seconds, &
           max_frames, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), &
           trim(preset_name))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'mhd' .or. trim(preset_name) == 'plasma' .or. &
             trim(preset_name) == 'orszag' .or. trim(preset_name) == 'reconnection' .or. &
             trim(preset_name) == 'harris' .or. trim(preset_name) == 'briowu' .or. &
             trim(preset_name) == 'brio-wu' .or. trim(preset_name) == 'alfven' .or. &
             trim(preset_name) == 'flare') then
      call run_mhd_preset(mode, merge(theme_id, THEME_ICE, theme_set), nx, ny, fps, seconds, &
           max_frames, use_sync, show_hud, no_alt, headless, want_stats, &
           interactive_on, hysteresis, decay_lambda, trim(screenshot_path), &
           trim(preset_name), trim(solar_path))
      stop 0, quiet=.true.
    else if (trim(preset_name) == 'mhd3d' .or. trim(preset_name) == 'fluxrope3d' .or. &
             trim(preset_name) == 'mhdblast3d') then
      call run_mhd3d_preset(mode, nx, ny, fps, seconds, max_frames, use_sync, show_hud, no_alt, &
           headless, want_stats, trim(screenshot_path), trim(preset_name))
      stop 0, quiet=.true.
    else
      write(error_unit, '(a,a)') 'Unknown --preset: ', scene_sanitize_ascii(preset_name)
      stop 2, quiet=.true.
    end if
  end if

  if (len_trim(demo_name) == 0) then
    call run_default_pattern(mode)
    stop 0, quiet=.true.
  end if

  if (trim(demo_name) == 'smoke') then
    select case (trim(adv_arg))
    case ('bilinear')
      adv_scheme = ADV_BILINEAR
    case ('maccormack')
      adv_scheme = ADV_MACCORMACK
    case default
      write(error_unit, '(a,a)') 'Unknown --advection: ', scene_sanitize_ascii(adv_arg)
      stop 2, quiet=.true.
    end select
    select case (trim(pres_arg))
    case ('dct')
      pres_method = PRES_EXACT_DCT
    case ('loop')
      pres_method = PRES_EXACT_LOOP
    case ('sor')
      pres_method = PRES_RB_SOR
    case ('fft')
      pres_method = PRES_FFT_DCT
    case ('mg')
      pres_method = PRES_MG_V22
    case default
      write(error_unit, '(a,a)') 'Unknown --pressure: ', scene_sanitize_ascii(pres_arg)
      stop 2, quiet=.true.
    end select
    call run_smoke_demo(mode, theme_id, nx, ny, fps, seconds, max_frames, &
         adv_scheme, pres_method, use_sync, show_hud, no_alt, headless, &
         want_stats, interactive_on, hysteresis, decay_lambda, &
         trim(screenshot_path), trim(apng_path), trim(record_input_path), &
         trim(replay_input_path), trim(terrain_path), particles_on)
    stop 0, quiet=.true.
  else if (trim(demo_name) == 'clouds') then
    call run_clouds_demo(mode, theme_id, nx, ny, fps, seconds, max_frames, &
         use_sync, show_hud, no_alt, headless, want_stats, interactive_on, &
         hysteresis, decay_lambda, trim(screenshot_path))
    stop 0, quiet=.true.
  else if (trim(demo_name) == 'lbm') then
    call run_lbm_demo(mode, theme_id, nx, ny, fps, seconds, max_frames, &
         ra_val, pr_val, use_sync, show_hud, no_alt, headless, want_stats, &
         interactive_on, hysteresis, decay_lambda, trim(screenshot_path))
    stop 0, quiet=.true.
  else if (trim(demo_name) /= 'noise') then
    write(error_unit, '(a,a)') 'Unknown --demo target: ', scene_sanitize_ascii(demo_name)
    stop 2, quiet=.true.
  end if

  ! Use environment size only when explicitly requested via --size auto (future);
  ! keep 160x96 deterministic default unless overridden by --size WxH.
  call tty_query_env_size(env_cols, env_rows, env_found)
  if (env_found .and. nx == 0 .and. ny == 0) then
    nx = max(16, env_cols)
    ny = max(16, 2 * max(8, env_rows - 1))
  end if

  call run_noise_demo(mode, theme_id, nx, ny, fps, seconds, max_frames, &
       trim(demo_mode), use_sync, show_hud, no_alt, want_stats, &
       hysteresis, decay_lambda, trim(screenshot_path))
  stop 0, quiet=.true.

contains

  ! Bundles have sibling bin/ and scenarios/ directories. A shell may pass
  ! only the command name, so the CLI also knows the user install locations.
  function bundled_examples() result(root)
    character(len=:), allocatable :: root
    character(len=1024) :: exe, base
    integer :: pos, ios
    logical :: exists

    root = ''
    call get_command_argument(0, exe, status=ios)
    if (ios == 0) then
      pos = scan(trim(exe), '/' // achar(92), back=.true.)
      if (pos > 4) then
        if (exe(pos-3:pos-1) == 'bin' .and. scan(exe(pos-4:pos-4), '/' // achar(92)) > 0) then
          root = exe(:pos-5)
          inquire(file=root // '/scenarios/jupiter.nml', exist=exists)
          if (exists) return
        end if
      end if
    end if
    call get_environment_variable('LOCALAPPDATA', base, status=ios)
    if (ios == 0 .and. len_trim(base) > 0) then
      root = trim(base) // '/Programs/Swirltran/v' // APP_VERSION
    else
      call get_environment_variable('HOME', base, status=ios)
      if (ios /= 0 .or. len_trim(base) == 0) then
        root = ''
        return
      end if
      root = trim(base) // '/.local/share/swirltran'
    end if
    inquire(file=root // '/scenarios/jupiter.nml', exist=exists)
    if (.not.exists) root = ''
  end function bundled_examples


  !> Compare paths conservatively across case-sensitive and case-insensitive hosts.
  !> This is lexical only. Standard Fortran cannot resolve symbolic or hard links.
  pure function path_key(path) result(key)
    character(len=*), intent(in) :: path
    character(len=len(path)) :: key
    integer :: p, n

    key = to_lower_str(path)
    ! Compare lexical aliases without changing the spelling used for I/O.
    do
      p = index(key, '//')
      if (p == 0) exit
      key = key(:p) // key(p + 2:)
    end do
    do while (index(key, './') == 1 .and. len_trim(key) > 2)
      key = key(3:)
    end do
    do
      p = index(key, '/./')
      if (p == 0) exit
      key = key(:p) // key(p + 3:)
    end do
    n = len_trim(key)
    if (n > 1) then
      if (key(n-1:n) == '/.') n = n - 1
      if (n > 1 .and. key(n:n) == '/') n = n - 1
      key = key(:n)
    end if
  end function path_key

  pure logical function conflicts_with_input(output, input) result(conflict)
    character(len=*), intent(in) :: output, input
    character(len=len(input)) :: base
    conflict = .false.
    if (len_trim(input) == 0) return
    base = path_key(input)
    conflict = output == base .or. output == path_key(trim(base)//'/scene.nml') .or. &
               output == path_key(trim(base)//'/fields.bin') .or. output == path_key(trim(base)//'/provenance.nml')
  end function conflicts_with_input

  !> Resolve the command first so positional open and --replay obey the same rules.
  subroutine validate_outputs()
    character(len=280) :: outputs(8), out_key
    character(len=280), allocatable :: inputs(:)
    integer :: i, j
    logical :: text_only, has_scene, is_3d_scene

    if (has_query_ij .and. has_query_ll) then
      write(error_unit, '(a)') 'Choose one of --query and --query-latlon'
      stop 2, quiet=.true.
    end if
    if ((has_query_ij .or. has_query_ll) .and. len_trim(replay_dir) == 0) then
      write(error_unit, '(a)') '--query and --query-latlon require open or --replay'
      stop 2, quiet=.true.
    end if
    if (has_vmin .and. has_vmax .and. vmax_val <= vmin_val) then
      write(error_unit, '(a)') '--vmax must be strictly greater than --vmin'
      stop 2, quiet=.true.
    end if
    if ((raw_mode .or. fseq_mode) .and. (.not. has_raw_shape)) then
      write(error_unit, '(a)') '--raw and --fortran-seq require --shape WxH'
      stop 2, quiet=.true.
    end if
    if (len_trim(slice_path) > 0 .and. (.not. (has_slice_x .or. has_slice_y .or. has_probe .or. has_probe_ll))) then
      write(error_unit, '(a)') 'slice requires --slice-x I, --slice-y J, --probe I,J, or --probe-latlon LAT,LON'
      stop 2, quiet=.true.
    end if
    if (len_trim(export_path) > 0 .and. (len_trim(export_fmt_arg) == 0 .or. (.not. out_dir_set))) then
      write(error_unit, '(a)') 'export requires --format npy|csv|asc|vtk|nc and --out PATH'
      stop 2, quiet=.true.
    end if
    is_3d_scene = (trim(preset_name) == '3d' .or. trim(preset_name) == 'vortex3d' .or. &
         trim(preset_name) == 'cube' .or. trim(preset_name) == 'plume3d' .or. &
         trim(preset_name) == 'tg3d' .or. trim(preset_name) == 'taylor3d' .or. &
         trim(preset_name) == 'euler3d' .or. trim(preset_name) == 'blast3d' .or. &
         trim(preset_name) == 'sedov3d' .or. trim(preset_name) == 'shock3d' .or. &
         trim(preset_name) == 'bubble3d' .or. trim(preset_name) == 'implosion3d' .or. &
         trim(preset_name) == 'mhd3d' .or. trim(preset_name) == 'fluxrope3d' .or. &
         trim(preset_name) == 'mhdblast3d')
    if (len_trim(export_vtk_path) > 0 .and. (.not. is_3d_scene)) then
      write(error_unit, '(a)') '--export-vtk requires a 3D scene (vortex3d, plume3d, tg3d, euler3d, blast3d, or mhd3d)'
      stop 2, quiet=.true.
    end if
    outputs = [character(len=280) :: screenshot_path, apng_path, gif_path, record_input_path, &
         jsonl_path, merge(out_dir, repeat(' ', len(out_dir)), out_dir_set), export_vtk_path, figure_path]
    if (all(outputs == '')) return
    inputs = [character(len=280) :: scenario_path, terrain_path, hurdat_path, replay_dir, replay_input_path, &
         earth_data_path, earth_events_path, solar_path, buoy_path, overlay_path, &
         regrid_path, clim_path, verify_path_a, verify_path_b, ens_path, analyze_dir, &
         import_asc_path, import_npy_path, import_csv_path, import_nc_path, import_vtk_path, &
         import_grib2_path, &
         export_path, info_path, stats_path, diff_path_a, diff_path_b, slice_path, spectrum_path, &
         open_path, helmholtz_path, pod_path, find_path, explore_path]
    do i = 1, size(outputs)
      if (outputs(i) == '') cycle
      if (index(outputs(i), '--') == 1) then
        write(error_unit, '(a)') 'Expected an output path, got an option. Prefix a literal filename with ./'
        stop 2, quiet=.true.
      end if
      if ((i <= 3 .or. i == 8) .and. .not. is_safe_png_path(outputs(i))) then
        write(error_unit, '(a)') 'Invalid PNG path. Use forward slashes, no .. and at most 240 bytes.'
        stop 2, quiet=.true.
      end if
      out_key = path_key(outputs(i))
      do j = 1, i - 1
        if (out_key == path_key(outputs(j))) then
          write(error_unit, '(a)') 'Captures and logs require distinct output paths'
          stop 2, quiet=.true.
        end if
      end do
      do j = 1, size(inputs)
        ! --out can itself be a pack directory containing a named input.
        if (conflicts_with_input(out_key, inputs(j)) .or. &
            (i == 6 .and. conflicts_with_input(path_key(inputs(j)), out_key))) then
          write(error_unit, '(a)') 'Output path conflicts with an input file'
          stop 2, quiet=.true.
        end if
      end do
    end do
    has_scene = art_mode .or. preset_name /= '' .or. demo_name /= '' .or. hurdat_path /= ''
    text_only = sha256_path /= '' .or. verify_png_path /= '' .or. import_asc_path /= '' .or. &
         import_npy_path /= '' .or. import_csv_path /= '' .or. import_nc_path /= '' .or. &
         import_vtk_path /= '' .or. import_grib2_path /= '' .or. analyze_dir /= '' .or. buoy_path /= '' .or. &
         (solar_path /= '' .and. preset_name == '') .or. run_bench .or. bench_sweep .or. &
         capture_readme .or. gen_case /= '' .or. &
         has_query_ij .or. has_query_ll .or. info_path /= '' .or. stats_path /= '' .or. &
         slice_path /= '' .or. spectrum_path /= '' .or. export_path /= '' .or. &
         helmholtz_path /= '' .or. pod_path /= '' .or. find_path /= '' .or. explore_path /= ''
    if (apng_path /= '' .and. (text_only .or. .not. has_scene .or. run_earth .or. run_quad .or. &
         run_swirlmark .or. replay_dir /= '' .or. show_palette .or. diff_path_a /= '')) then
      write(error_unit, '(a)') '--record-apng supports individual fluid scenes, play, noise and hurdat2'
      stop 2, quiet=.true.
    end if
    if (gif_path /= '' .and. (text_only .or. .not. has_scene .or. run_earth .or. run_quad .or. &
         run_swirlmark .or. replay_dir /= '' .or. show_palette .or. diff_path_a /= '')) then
      write(error_unit, '(a)') '--record-gif supports individual fluid scenes, play, noise and hurdat2'
      stop 2, quiet=.true.
    end if
    if (screenshot_path /= '' .and. &
        (.not. (slice_path /= '' .and. (has_slice_x .or. has_slice_y .or. has_probe .or. has_probe_ll))) .and. &
        (.not. (spectrum_path /= '')) .and. &
        (.not. (pod_path /= '')) .and. (.not. (explore_path /= '')) .and. &
        (.not. (verify_path_a /= '')) .and. &
        (.not. (run_bench .and. trim(solver_arg) == 'archetypes')) .and. &
        (text_only .or. .not. (has_scene .or. run_earth .or. run_quad .or. &
         run_swirlmark .or. replay_dir /= '' .or. show_palette .or. diff_path_a /= ''))) then
      write(error_unit, '(a)') '--screenshot requires a scene, replay, explore, diff, verify, pod, ' // &
           'spectrum, slice, palette, earth, quad, swirlmark or bench archetypes'
      stop 2, quiet=.true.
    end if
    if (figure_path /= '' .and. explore_path == '' .and. verify_path_a == '') then
      write(error_unit, '(a)') '--figure requires explore <path> or verify <fcst> <obs>'
      stop 2, quiet=.true.
    end if
  end subroutine validate_outputs

  !> Stream the exact field used for each standalone scene (APNG and/or delta GIF).
  subroutine record_scene_frame(movie, field, tid, target_fps, tty)
    type(apng_writer_t), intent(inout) :: movie
    real(sp), intent(in) :: field(:, :)
    integer, intent(in) :: tid, target_fps
    type(tty_state_t), intent(inout) :: tty
    type(status_t) :: result, cleanup

    if (len_trim(apng_path) > 0) then
      result = status_ok()
      if (.not. movie%active) then
        call apng_begin(movie, trim(apng_path), size(field, 1), size(field, 2), 2, min(30, target_fps), result)
      end if
      if (status_is_ok(result)) call apng_add_field_frame(movie, field, tid, result, display_profile=display_prof)
      if (.not. status_is_ok(result)) then
        call tty_restore(tty, output_unit)
        if (movie%active) call apng_finish(movie, cleanup)
        if (scene_gif%active) call gif_finish(scene_gif, cleanup)
        write(error_unit, '(a)') trim(result%message)
        stop 1, quiet=.true.
      end if
    end if
    if (len_trim(gif_path) > 0) then
      call record_gif_frame(field, tid, target_fps, tty)
    end if
  end subroutine record_scene_frame

  subroutine record_gif_frame(field, tid, target_fps, tty)
    real(sp), intent(in) :: field(:, :)
    integer, intent(in) :: tid, target_fps
    type(tty_state_t), intent(inout) :: tty
    type(status_t) :: result, cleanup

    if (len_trim(gif_path) == 0) return
    result = status_ok()
    if (.not. scene_gif%active) then
      call gif_begin(scene_gif, trim(gif_path), size(field, 1), size(field, 2), 2, &
           min(30, target_fps), tid, result)
    end if
    if (status_is_ok(result)) call gif_add_field_frame(scene_gif, field, result, display_profile=display_prof)
    if (.not. status_is_ok(result)) then
      call tty_restore(tty, output_unit)
      if (scene_gif%active) call gif_finish(scene_gif, cleanup)
      write(error_unit, '(a)') trim(result%message)
      stop 1, quiet=.true.
    end if
  end subroutine record_gif_frame

  subroutine finish_scene_gif()
    type(status_t) :: result
    if (len_trim(gif_path) == 0) return
    if (.not. scene_gif%active) then
      write(error_unit, '(a)') 'GIF recording stopped before the first frame'
      stop 1, quiet=.true.
    end if
    call gif_finish(scene_gif, result)
    if (.not. status_is_ok(result)) then
      write(error_unit, '(a)') trim(result%message)
      stop 1, quiet=.true.
    end if
    write(output_unit, '(a,i0,a,a)') 'saved animated GIF (', scene_gif%frame_count, ' frames): ', trim(gif_path)
  end subroutine finish_scene_gif

  subroutine finish_scene_movie(movie)
    type(apng_writer_t), intent(inout) :: movie
    type(status_t) :: result

    if (len_trim(apng_path) > 0) then
      if (.not. movie%active) then
        write(error_unit, '(a)') 'Recording stopped before the first frame'
        stop 1, quiet=.true.
      end if
      call apng_finish(movie, result)
      if (.not. status_is_ok(result)) then
        write(error_unit, '(a)') trim(result%message)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,i0,a,a)') 'saved animated PNG (', movie%frame_count, ' frames): ', trim(apng_path)
    end if
    call finish_scene_gif()
  end subroutine finish_scene_movie

  !> Unified pure-Fortran frame pacing with overrun rebasing and low-CPU POSIX
  !> kernel VTIME blocking when paused or running in --eco mode.
  subroutine pace_frame(c_target, c_rate, target_dt_s, tty, is_paused)
    integer(i64), intent(inout) :: c_target
    integer(i64), intent(in) :: c_rate
    real(dp), intent(in) :: target_dt_s
    type(tty_state_t), intent(inout) :: tty
    logical, intent(in) :: is_paused
    integer(i64) :: c_now, dt_ticks
    logical :: want_idle

    dt_ticks = max(1_i64, nint(target_dt_s * real(max(1_i64, c_rate), dp), i64))
    want_idle = tty%raw_active .and. (is_paused .or. eco_mode .or. target_dt_s >= 0.095_dp)
    if (want_idle) then
      call tty_set_vtime(tty, 1)
    else if (tty%raw_active) then
      call tty_set_vtime(tty, 0)
    end if

    c_target = c_target + dt_ticks
    call system_clock(c_now)
    if (c_now >= c_target) then
      c_target = c_now
      return
    end if
    if (want_idle) then
      ! Next tty_poll_event blocks in the OS kernel up to 100 ms at ~0% CPU.
      c_target = c_now
      return
    end if
    do
      call system_clock(c_now)
      if (c_now >= c_target) exit
    end do
  end subroutine pace_frame

  subroutine parse_cli(parsed_ok)
    logical, intent(out) :: parsed_ok
    integer :: argc, i, x_pos, w_val, h_val, arg_len, arg_stat
    logical :: ok_num
    character(len=256) :: arg, val

    parsed_ok = .true.
    argc = command_argument_count()
    ! Never open a truncated path or echo terminal controls from an argument.
    block
      character(len=len(screenshot_path)) :: token
      integer :: k
      do i = 1, argc
        call get_command_argument(i, token, length=arg_len, status=arg_stat)
        if (arg_stat /= 0 .or. arg_len > len(token)) then
          write(error_unit, '(a,i0,a)') 'Command argument ', i, ' exceeds 256 bytes or is unreadable'
          parsed_ok = .false.; return
        end if
        if (len_trim(token) == 0) then
          write(error_unit, '(a,i0,a)') 'Command argument ', i, ' is empty'
          parsed_ok = .false.; return
        end if
        do k = 1, arg_len
          if (iachar(token(k:k)) < 32 .or. iachar(token(k:k)) == 127) then
            write(error_unit, '(a,i0,a)') 'Command argument ', i, ' contains a control character'
            parsed_ok = .false.; return
          end if
        end do
      end do
    end block
    i = 1
    do while (i <= argc)
      call get_command_argument(i, arg)
      select case (trim(arg))
      case ('-h', '--help')
        show_help = .true.
      case ('--help-all')
        show_help = .true.
        help_topic = 'all'
      case ('-v', '--version')
        show_version = .true.
      case ('--list')
        show_list = .true.
      case ('--palette-test')
        show_palette = .true.
      case ('--stats')
        want_stats = .true.
      case ('--plain')
        force_plain = .true.
      case ('--eco', '--low-cpu')
        eco_mode = .true.
      case ('--dither')
        dither_on = .true.
        dither_set = .true.
      case ('--no-dither')
        dither_on = .false.
        dither_set = .true.
      case ('--contours', '--isobars')
        contours_on = .true.
      case ('--shade', '--relief')
        shade_on = .true.
      case ('--lic', '--flow-lic')
        lic_on = .true.
      case ('--json')
        json_out = .true.
      case ('--csv')
        csv_out = .true.
      case ('--all-frames')
        all_frames_on = .true.
      case ('--all-fields')
        all_fields_on = .true.
      case ('--contract')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--contract requires a version tag (currently: v1)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        contract_arg = to_lower_str(trim(val))
        if (trim(contract_arg) /= 'v1') then
          write(error_unit, '(a,a)') 'Unsupported --contract version (supported: v1): ', trim(val)
          parsed_ok = .false.; return
        end if
      case ('--index-space')
        index_space_on = .true.
      case ('--force')
        force_overwrite_on = .true.
      case ('--window')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--window requires hann|none'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        select case (to_lower_str(trim(val)))
        case ('hann', 'hanning')
          spectrum_hann = .true.
        case ('none', 'rect', 'rectangular', 'off')
          spectrum_hann = .false.
        case default
          write(error_unit, '(a)') '--window must be hann or none'
          parsed_ok = .false.; return
        end select
      case ('--u-field')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--u-field requires a 1-based field index (1..8)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, u_field_idx, ok_num)
        if (.not. ok_num .or. u_field_idx < 1 .or. u_field_idx > 8) then
          write(error_unit, '(a)') '--u-field must be in 1..8'
          parsed_ok = .false.; return
        end if
      case ('--v-field')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--v-field requires a 1-based field index (1..8)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, v_field_idx, ok_num)
        if (.not. ok_num .or. v_field_idx < 1 .or. v_field_idx > 8) then
          write(error_unit, '(a)') '--v-field must be in 1..8'
          parsed_ok = .false.; return
        end if
      case ('--log')
        log_scale_on = .true.
      case ('--watch')
        watch_mode = .true.
      case ('--raw')
        raw_mode = .true.
      case ('--fortran-seq', '--fseq')
        fseq_mode = .true.
      case ('--les')
        les_on = .true.
      case ('--qcrit', '--q-criterion')
        qcrit_on = .true.
      case ('--modes')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--modes requires an integer in 1..64'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, pod_modes, ok_num)
        if (.not. ok_num .or. pod_modes < 1 .or. pod_modes > 64) then
          write(error_unit, '(a)') '--modes must be in 1..64'
          parsed_ok = .false.; return
        end if
      case ('--export-vtk')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--export-vtk requires an output .vtk path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, export_vtk_path)
      case ('--scope')
        scope_on = .true.
      case ('--derived', '--derive')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--derived requires raw|grad|laplacian|anomaly|speed|vorticity|divergence|ke'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        derive_kind = derive_kind_from_name(trim(val))
        if (derive_kind < 0) then
          write(error_unit, '(a)') '--derived must be raw, grad, laplacian, anomaly, speed, vorticity, divergence, or ke'
          parsed_ok = .false.; return
        end if
      case ('--gt')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--gt requires a finite numeric threshold'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, gt_val, ok_num)
        if (.not. ok_num) then
          write(error_unit, '(a)') '--gt must be finite'
          parsed_ok = .false.; return
        end if
        has_gt = .true.
      case ('--lt')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--lt requires a finite numeric threshold'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, lt_val, ok_num)
        if (.not. ok_num) then
          write(error_unit, '(a)') '--lt must be finite'
          parsed_ok = .false.; return
        end if
        has_lt = .true.
      case ('--between')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--between requires LO,HI'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        x_pos = index(val, ',')
        if (x_pos <= 1) then
          write(error_unit, '(a)') '--between format must be LO,HI (e.g. 10,30)'
          parsed_ok = .false.; return
        end if
        call parse_cli_dp(val(1:x_pos - 1), between_lo, ok_num)
        if (.not. ok_num) then
          write(error_unit, '(a)') '--between LO must be finite'
          parsed_ok = .false.; return
        end if
        call parse_cli_dp(val(x_pos + 1:), between_hi, ok_num)
        if (.not. ok_num .or. between_hi < between_lo) then
          write(error_unit, '(a)') '--between HI must be finite and >= LO'
          parsed_ok = .false.; return
        end if
        has_between = .true.
      case ('--top')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--top requires an integer in 1..100'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, find_top_k, ok_num)
        if (.not. ok_num .or. find_top_k < 1 .or. find_top_k > 100) then
          write(error_unit, '(a)') '--top must be in 1..100'
          parsed_ok = .false.; return
        end if
        find_bottom = .false.
      case ('--bottom')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--bottom requires an integer in 1..100'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, find_top_k, ok_num)
        if (.not. ok_num .or. find_top_k < 1 .or. find_top_k > 100) then
          write(error_unit, '(a)') '--bottom must be in 1..100'
          parsed_ok = .false.; return
        end if
        find_bottom = .true.
      case ('--bbox')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--bbox requires LAT_MIN,LAT_MAX,LON_MIN,LON_MAX'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_bbox4(trim(val), bbox_lat0, bbox_lat1, bbox_lon0, bbox_lon1, ok_num)
        if (.not. ok_num) then
          write(error_unit, '(a)') '--bbox must be LAT_MIN,LAT_MAX,LON_MIN,LON_MAX with valid bounds'
          parsed_ok = .false.; return
        end if
        has_bbox = .true.
      case ('--var')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--var requires a NetCDF variable name'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, nc_var_arg)
      case ('--level')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--level requires a positive 1-based vertical level index'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, nc_level_idx, ok_num)
        if (.not. ok_num .or. nc_level_idx < 1) then
          write(error_unit, '(a)') '--level must be an integer >= 1'
          parsed_ok = .false.; return
        end if
        nc_level_set = .true.
      case ('--all-levels')
        nc_all_levels_on = .true.
      case ('--3d', '--volume', '--volumetric')
        explore_3d_on = .true.
      case ('--figure')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--figure requires a PNG output path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, figure_path)
      case ('--tol')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--tol requires a non-negative relative L2 tolerance'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, diff_tol, ok_num)
        if (.not. ok_num .or. diff_tol < 0.0_dp) then
          write(error_unit, '(a)') '--tol must be finite and >= 0'
          parsed_ok = .false.; return
        end if
        has_diff_tol = .true.
      case ('--slice-x')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--slice-x requires a 1-based column index'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, slice_x_idx, ok_num)
        if (.not. ok_num .or. slice_x_idx < 1) then
          write(error_unit, '(a)') '--slice-x must be >= 1'
          parsed_ok = .false.; return
        end if
        has_slice_x = .true.
      case ('--slice-y')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--slice-y requires a 1-based row index'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, slice_y_idx, ok_num)
        if (.not. ok_num .or. slice_y_idx < 1) then
          write(error_unit, '(a)') '--slice-y must be >= 1'
          parsed_ok = .false.; return
        end if
        has_slice_y = .true.
      case ('--probe')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--probe requires ix,iy (1-based cell indices)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        x_pos = index(val, ',')
        if (x_pos <= 1) then
          write(error_unit, '(a)') '--probe format must be ix,iy (e.g. 16,12)'
          parsed_ok = .false.; return
        end if
        call parse_cli_int(val(1:x_pos - 1), probe_ix, ok_num)
        if (.not. ok_num .or. probe_ix < 1) then
          write(error_unit, '(a)') '--probe ix must be >= 1'
          parsed_ok = .false.; return
        end if
        call parse_cli_int(val(x_pos + 1:), probe_iy, ok_num)
        if (.not. ok_num .or. probe_iy < 1) then
          write(error_unit, '(a)') '--probe iy must be >= 1'
          parsed_ok = .false.; return
        end if
        has_probe = .true.
      case ('--probe-latlon')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--probe-latlon requires lat,lon in degrees'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        x_pos = index(val, ',')
        if (x_pos <= 1) then
          write(error_unit, '(a)') '--probe-latlon format must be lat,lon (e.g. 47.6,-122.3)'
          parsed_ok = .false.; return
        end if
        call parse_cli_dp(val(1:x_pos - 1), probe_lat, ok_num)
        if (.not. ok_num .or. probe_lat < -90.0_dp .or. probe_lat > 90.0_dp) then
          write(error_unit, '(a)') '--probe-latlon lat must be finite and in [-90, 90]'
          parsed_ok = .false.; return
        end if
        call parse_cli_dp(val(x_pos + 1:), probe_lon, ok_num)
        if (.not. ok_num .or. probe_lon < -180.0_dp .or. probe_lon > 180.0_dp) then
          write(error_unit, '(a)') '--probe-latlon lon must be finite and in [-180, 180]'
          parsed_ok = .false.; return
        end if
        has_probe_ll = .true.
      case ('--format')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--format requires npy|csv|asc|vtk|nc'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, export_fmt_arg)
        export_fmt_arg = to_lower_str(trim(export_fmt_arg))
        select case (trim(export_fmt_arg))
        case ('npy', 'csv', 'asc', 'vtk', 'nc', 'nc3', 'netcdf')
        case default
          write(error_unit, '(a)') '--format must be npy, csv, asc, vtk, or nc'
          parsed_ok = .false.; return
        end select
      case ('--shape')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--shape requires WxH (e.g. 160x96)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        x_pos = index(val, 'x')
        if (x_pos <= 1) x_pos = index(val, 'X')
        if (x_pos <= 1) then
          write(error_unit, '(a)') '--shape format must be WxH'
          parsed_ok = .false.; return
        end if
        call parse_cli_int(val(1:x_pos - 1), raw_nx, ok_num)
        if (.not. ok_num .or. raw_nx < 2 .or. raw_nx > 4096) then
          write(error_unit, '(a)') '--shape width must be in 2..4096'
          parsed_ok = .false.; return
        end if
        call parse_cli_int(val(x_pos + 1:), raw_ny, ok_num)
        if (.not. ok_num .or. raw_ny < 2 .or. raw_ny > 4096) then
          write(error_unit, '(a)') '--shape height must be in 2..4096'
          parsed_ok = .false.; return
        end if
        has_raw_shape = .true.
      case ('--dtype')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--dtype requires f32|f64|i32|u8'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, raw_dtype_arg)
        raw_dtype_arg = to_lower_str(trim(raw_dtype_arg))
      case ('--order')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--order requires c|f (raw layout) or 2|5|muscl|weno5z (Euler spatial order)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        val = to_lower_str(trim(val))
        select case (trim(val))
        case ('c', 'f')
          raw_order_arg = trim(val)
        case ('2', 'muscl', 'hllc')
          euler_order = 2; euler_order_set = .true.
        case ('5', 'weno', 'weno5', 'weno5z')
          euler_order = 5; euler_order_set = .true.
        case default
          write(error_unit, '(a)') '--order must be c|f (raw) or 2|5|muscl|weno5z (Euler)'
          parsed_ok = .false.; return
        end select
      case ('--endian')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--endian requires le|be'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, raw_endian_arg)
        raw_endian_arg = to_lower_str(trim(raw_endian_arg))
        if (trim(raw_endian_arg) /= 'le' .and. trim(raw_endian_arg) /= 'be') then
          write(error_unit, '(a)') '--endian must be le or be'
          parsed_ok = .false.; return
        end if
      case ('--skip-bytes')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--skip-bytes requires a non-negative byte offset'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, w_val, ok_num)
        if (.not. ok_num .or. w_val < 0) then
          write(error_unit, '(a)') '--skip-bytes must be >= 0'
          parsed_ok = .false.; return
        end if
        raw_skip_bytes = int(w_val, i64)
      case ('--vmin')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--vmin requires a finite numeric lower bound'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, vmin_val, ok_num)
        if (.not. ok_num) then
          write(error_unit, '(a)') '--vmin must be finite'
          parsed_ok = .false.; return
        end if
        has_vmin = .true.
      case ('--vmax')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--vmax requires a finite numeric upper bound'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, vmax_val, ok_num)
        if (.not. ok_num) then
          write(error_unit, '(a)') '--vmax must be finite'
          parsed_ok = .false.; return
        end if
        has_vmax = .true.
      case ('--seed')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--seed requires a non-negative integer'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, seed_val, ok_num)
        if (.not. ok_num .or. seed_val < 0) then
          write(error_unit, '(a)') '--seed must be >= 0'
          parsed_ok = .false.; return
        end if
        seed_set = .true.
      case ('--gfx')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--gfx requires auto|half|sextant|braille|sixel|kitty'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, gfx_arg)
        gfx_set = .true.
      case ('--sound', '--music', '--audio')
        sound_on = .true.
      case ('--no-sound', '--mute')
        sound_on = .false.
      case ('--quality', '--perf')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--quality requires auto|low|medium|high|ultra'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, quality_arg)
      case ('--quant-step')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--quant-step requires an integer in 1..32'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, quant_step, ok_num)
        if (.not. ok_num .or. quant_step < 1 .or. quant_step > 32) then
          write(error_unit, '(a)') '--quant-step must be in 1..32'
          parsed_ok = .false.; return
        end if
      case ('--record-gif')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--record-gif requires an output path (e.g. loop.gif)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, gif_path)
      case ('--no-sync')
        use_sync = .false.
      case ('--sync')
        use_sync = .true.
      case ('--hud')
        show_hud = .true.
        hud_set = .true.
      case ('--no-hud')
        show_hud = .false.
        hud_set = .true.
      case ('--menu')
        studio_menu_init = .true.
      case ('--lock', '--no-cycle')
        studio_locked = .true.
      case ('--color')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--color requires auto|truecolor|256|plain'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, color_arg)
        select case (trim(color_arg))
        case ('auto', 'truecolor', '24bit', 'true', '256', 'xterm256', 'plain', 'none', 'off')
        case default
          write(error_unit, '(a)') '--color must be auto, truecolor, 256, or plain'
          parsed_ok = .false.; return
        end select
      case ('--no-alt')
        no_alt = .true.
      case ('--headless')
        headless = .true.
      case ('--interactive')
        interactive_on = .true.
      case ('--particles')
        particles_on = .true.
      case ('--scenario')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--scenario requires a .nml file path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, scenario_path)
      case ('--replay')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--replay requires an offline scene-pack directory'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, replay_dir)
      case ('--query')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--query requires ix,iy (1-based cell indices)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        x_pos = index(val, ',')
        if (x_pos <= 1) then
          write(error_unit, '(a)') '--query format must be ix,iy (e.g. 92,52)'
          parsed_ok = .false.; return
        end if
        call parse_cli_int(val(1:x_pos - 1), query_ix, ok_num)
        if (.not. ok_num .or. query_ix < 1) then
          write(error_unit, '(a)') '--query ix must be a positive integer'
          parsed_ok = .false.; return
        end if
        call parse_cli_int(val(x_pos + 1:), query_iy, ok_num)
        if (.not. ok_num .or. query_iy < 1) then
          write(error_unit, '(a)') '--query iy must be a positive integer'
          parsed_ok = .false.; return
        end if
        has_query_ij = .true.
      case ('--query-latlon')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--query-latlon requires lat,lon in degrees'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        x_pos = index(val, ',')
        if (x_pos <= 1) then
          write(error_unit, '(a)') '--query-latlon format must be lat,lon (e.g. 47.6062,-122.3321)'
          parsed_ok = .false.; return
        end if
        call parse_cli_dp(val(1:x_pos - 1), query_lat, ok_num)
        if (.not. ok_num .or. query_lat < -90.0_dp .or. query_lat > 90.0_dp) then
          write(error_unit, '(a)') '--query-latlon lat must be finite and in [-90, 90]'
          parsed_ok = .false.; return
        end if
        call parse_cli_dp(val(x_pos + 1:), query_lon, ok_num)
        if (.not. ok_num .or. query_lon < -180.0_dp .or. query_lon > 180.0_dp) then
          write(error_unit, '(a)') '--query-latlon lon must be finite and in [-180, 180]'
          parsed_ok = .false.; return
        end if
        has_query_ll = .true.
      case ('--field')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--field requires a 1-based field index'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, replay_field, ok_num)
        if (.not. ok_num .or. replay_field < 1 .or. replay_field > 8) then
          write(error_unit, '(a)') '--field must be in 1..8'
          parsed_ok = .false.; return
        end if
      case ('--frame')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--frame requires a 1-based frame index'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, query_frame, ok_num)
        if (.not. ok_num .or. query_frame < 1 .or. query_frame > 1000) then
          write(error_unit, '(a)') '--frame must be in 1..1000'
          parsed_ok = .false.; return
        end if
      case ('--record-input')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--record-input requires an output path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, record_input_path)
      case ('--replay-input')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--replay-input requires an input log path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, replay_input_path)
      case ('--bench')
        run_bench = .true.
      case ('--bench-sweep')
        run_bench = .true.
        bench_sweep = .true.
      case ('--bench-all')
        run_bench = .true.
        bench_sweep = .true.
        solver_arg = 'both'
      case ('--swirlmark', '--crysis', '--can-it-run', '--ladder')
        run_swirlmark = .true.
      case ('--compare-cpu')
        swirlmark_compare_cpu = .true.
      case ('--no-compare-cpu')
        swirlmark_no_compare = .true.
      case ('--quad', '--showcase')
        run_quad = .true.
      case ('--quad-mode')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--quad-mode requires flagship, 3d, or classic'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, quad_mode_arg)
        quad_mode_arg = to_lower_str(trim(quad_mode_arg))
        if (trim(quad_mode_arg) /= 'flagship' .and. trim(quad_mode_arg) /= 'classic' .and. &
            trim(quad_mode_arg) /= '3d' .and. trim(quad_mode_arg) /= 'baroclinic' .and. &
            trim(quad_mode_arg) /= 'volumetric') then
          write(error_unit, '(a)') '--quad-mode requires flagship, 3d, or classic'
          parsed_ok = .false.; return
        end if
        run_quad = .true.
      case ('--earth', '--weather', '--globe')
        run_earth = .true.
      case ('--utc')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--utc requires YYYY-MM-DDTHH:MM:SSZ'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, earth_utc_arg)
        run_earth = .true.
      case ('--lon')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--lon requires a finite longitude in degrees (-180..180)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, earth_lon_val, ok_num)
        if (.not. ok_num .or. abs(earth_lon_val) > 360.0_dp) then
          write(error_unit, '(a)') '--lon must be a finite number in [-360, 360]'
          parsed_ok = .false.; return
        end if
        earth_lon_set = .true.
        run_earth = .true.
      case ('--lat')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--lat requires a finite latitude in degrees (-89.5..89.5)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, earth_lat_val, ok_num)
        if (.not. ok_num .or. abs(earth_lat_val) > 90.0_dp) then
          write(error_unit, '(a)') '--lat must be a finite number in [-90, 90]'
          parsed_ok = .false.; return
        end if
        earth_lat_set = .true.
        run_earth = .true.
      case ('--zoom')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--zoom requires a positive zoom factor (0.6..3.5)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, earth_zoom_val, ok_num)
        if (.not. ok_num .or. earth_zoom_val < 0.6_dp .or. earth_zoom_val > 3.5_dp) then
          write(error_unit, '(a)') '--zoom must be in [0.6, 3.5]'
          parsed_ok = .false.; return
        end if
        earth_zoom_set = .true.
        run_earth = .true.
      case ('--proj', '--projection')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--proj requires globe|map|equal-earth'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, earth_proj_arg)
        run_earth = .true.
        select case (to_lower_str(trim(earth_proj_arg)))
        case ('globe', '3d', 'map', 'flat', '2d', 'equal-earth', 'equal', 'eqearth')
        case default
          write(error_unit, '(a)') '--proj requires globe, map, or equal-earth'
          parsed_ok = .false.; return
        end select
      case ('--layer')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--layer requires wind|clouds|temp|vorticity|pv'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, earth_layer_arg)
        run_earth = .true.
        select case (to_lower_str(trim(earth_layer_arg)))
        case ('wind', 'winds', 'clouds', 'ir', 'cloud', 'temp', 'temperature', 't2m', &
              'vort', 'vorticity', 'zeta', 'pv', 'ertel', 'potential-vorticity')
        case default
          write(error_unit, '(a)') '--layer requires wind, clouds, temp, vorticity or pv'
          parsed_ok = .false.; return
        end select
      case ('--disaster', '--disasters')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--disaster requires hurricane|meteor|volcano|polar|solar|tsunami|all'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, earth_disaster_arg)
        if (earth_disaster_from_name(earth_disaster_arg) == EARTH_DIS_NONE .and. &
            to_lower_str(trim(earth_disaster_arg)) /= 'all' .and. to_lower_str(trim(earth_disaster_arg)) /= 'chaos') then
          write(error_unit, '(a)') '--disaster requires hurricane, meteor, volcano, polar, solar, tsunami or all'
          parsed_ok = .false.; return
        end if
        run_earth = .true.
      case ('--open', '--data')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--open or --data requires a local .npy, .csv, .asc, or scene-pack path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, earth_data_path)
      case ('--events')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--events requires a local earth_events.nml path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, earth_events_path)
        run_earth = .true.
      case ('--prognostic', '--swe-earth')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--prognostic requires galewsky|baroclinic|williamson2|williamson5|williamson6|open-meteo'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, earth_prog_arg)
        earth_prog_arg = to_lower_str(trim(earth_prog_arg))
        select case (trim(earth_prog_arg))
        case ('galewsky', 'jet', 'barotropic', 'baroclinic', 'phillips', 'cyclogenesis', 'fronts', '2layer', &
              'williamson2', 'w2', 'williamson5', 'w5', 'mountain', &
              'williamson6', 'w6', 'rossby', 'open-meteo', 'real', 'forecast')
        case default
          write(error_unit, '(a)') '--prognostic requires galewsky, baroclinic, williamson2, ' // &
               'williamson5, williamson6, or open-meteo'
          parsed_ok = .false.; return
        end select
        run_earth = .true.
      case ('--max-tier')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--max-tier requires 1..6 (1=Retro, 3=720p, 4=1080p, 5=1440p, 6=4K)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, swirlmark_max_tier, ok_num)
        if (.not. ok_num .or. swirlmark_max_tier < 1 .or. swirlmark_max_tier > SWIRLMARK_NUM_TIERS) then
          write(error_unit, '(a)') '--max-tier must be in 1..6'
          parsed_ok = .false.; return
        end if
      case ('--cinema')
        cinema_mode = .true.
      case ('--4k')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--4k requires an output PNG path (3840x2160 UHD cinema export)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, screenshot_path)
        cinema_mode = .true.
        cinema_w = 3840
        cinema_h = 2160
      case ('--art', '--studio', '--ui')
        art_mode = .true.
      case ('--vibe', '--screensaver', '--ambient', '--zen')
        art_mode = .true.
        vibe_mode = .true.
      case ('--mood')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--mood requires all|earth|cosmos|calm'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, vibe_mood_arg)
        art_mode = .true.
        vibe_mode = .true.
      case ('--display')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--display requires oled|crt|vector|lcd'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, display_arg)
        display_set = .true.
      case ('--act-sec', '--act-seconds')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--act-sec requires seconds per art act (2..300)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, act_seconds, ok_num)
        if (.not. ok_num .or. act_seconds < 2 .or. act_seconds > 300) then
          write(error_unit, '(a)') '--act-sec must be in 2..300'
          parsed_ok = .false.; return
        end if
        act_sec_set = .true.
      case ('--scale')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--scale requires small|medium|large|ultra|auto'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, scale_arg)
      case ('--capture-readme')
        capture_readme = .true.
      case ('--steps')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--steps requires a positive integer'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, bench_steps, ok_num)
        if (.not. ok_num .or. bench_steps < 1 .or. bench_steps > 100000) then
          write(error_unit, '(a)') '--steps must be in 1..100000'
          parsed_ok = .false.; return
        end if
        bench_steps_set = .true.
      case ('--reps')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--reps requires an integer >= 5'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, bench_reps, ok_num)
        if (.not. ok_num .or. bench_reps < 5 .or. bench_reps > 100) then
          write(error_unit, '(a)') '--reps must be in 5..100'
          parsed_ok = .false.; return
        end if
      case ('--jsonl')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--jsonl requires an output file path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, jsonl_path)
      case ('--overlay')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--overlay requires a JSONL file of name, ai, and gflops'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, overlay_path)
      case ('--all')
        swirlmark_all = .true.
      case ('--method')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--method requires bilinear or conservative'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, regrid_method_arg)
        regrid_method_arg = to_lower_str(trim(regrid_method_arg))
        if (trim(regrid_method_arg) /= 'bilinear' .and. trim(regrid_method_arg) /= 'conservative') then
          write(error_unit, '(a)') '--method must be bilinear or conservative'
          parsed_ok = .false.; return
        end if
      case ('--regrid')
        diff_regrid_method = 'conservative'
        if (i < argc) then
          call get_command_argument(i + 1, val)
          val = to_lower_str(trim(val))
          if (trim(val) == 'bilinear' .or. trim(val) == 'conservative') then
            diff_regrid_method = trim(val)
            i = i + 1
          end if
        end if
      case ('--advection')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--advection requires bilinear|maccormack'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, adv_arg)
        adv_set = .true.
      case ('--pressure')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--pressure requires dct|loop|sor|fft|mg'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, pres_arg)
        pres_set = .true.
      case ('--solver')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--solver requires mac|lbm|both|3d|euler|euler3d|'// &
               'euler-faces|euler3d-faces|euler-pencil|euler3d-pencil|mhd|mhd-pencil|mhd3d|fft|archetypes'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, solver_arg)
        if (trim(solver_arg) /= 'mac' .and. trim(solver_arg) /= 'lbm' .and. &
            trim(solver_arg) /= 'both' .and. trim(solver_arg) /= '3d' .and. &
            trim(solver_arg) /= 'lbm3d' .and. trim(solver_arg) /= 'euler' .and. &
            trim(solver_arg) /= 'euler-faces' .and. trim(solver_arg) /= 'euler3d-faces' .and. &
            trim(solver_arg) /= 'euler-pencil' .and. trim(solver_arg) /= 'euler3d-pencil' .and. &
            trim(solver_arg) /= 'euler3d' .and. trim(solver_arg) /= 'blast3d' .and. &
            trim(solver_arg) /= 'mhd' .and. trim(solver_arg) /= 'mhd-pencil' .and. &
            trim(solver_arg) /= 'mhd3d' .and. &
            trim(solver_arg) /= 'fft' .and. trim(solver_arg) /= 'archetypes') then
          write(error_unit, '(a)') &
               '--solver must be mac, lbm, both, 3d, euler, euler3d, euler-faces, euler3d-faces, ' // &
               'euler-pencil, euler3d-pencil, mhd, mhd-pencil, mhd3d, fft, or archetypes'
          parsed_ok = .false.; return
        end if
      case ('--gen-scene')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') &
               '--gen-scene requires taylor_green|ridge_split|puget_sound_pscz|...'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, gen_case)
      case ('--out')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--out requires a directory path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, out_dir)
        out_dir_set = .true.
      case ('--hurdat2')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--hurdat2 requires a local NOAA HURDAT2 CSV file path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, hurdat_path)
      case ('--storm')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--storm requires a HURDAT2 storm ID (AL122005) or name (KATRINA)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, storm_arg)
      case ('--buoy')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--buoy requires a local NOAA NDBC standard meteorological text file'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, buoy_path)
      case ('--solar')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--solar requires a local NOAA SWPC DGD.txt geomagnetic file'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, solar_path)
      case ('--sha256')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--sha256 requires a local file path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, sha256_path)
      case ('--verify-png')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--verify-png requires a local PNG/APNG path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, verify_png_path)
      case ('--import-asc')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--import-asc requires a local ESRI ASCII Grid (.asc) path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, import_asc_path)
      case ('--import-npy')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--import-npy requires a local NumPy (.npy) path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, import_npy_path)
      case ('--import-csv')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--import-csv requires a local gridded CSV/TSV path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, import_csv_path)
      case ('--terrain')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--terrain requires a local ESRI ASCII Grid (.asc) path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, terrain_path)
      case ('--analyze-pack')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--analyze-pack requires an offline scene-pack directory'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, analyze_dir)
      case ('--screenshot')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--screenshot requires an output PNG path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, screenshot_path)
      case ('--record-apng')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--record-apng requires an output APNG (.png) path'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, apng_path)
      case ('--preset')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') &
               '--preset requires thermal|karman|cyclone|kh|rt|fujiwhara|gyre|jupiter|' // &
               'shallow-water|tsunami|runup|lava|3d|tg3d|euler|euler3d|blast3d|mhd|mhd3d|mhdblast3d|fluxrope3d'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, preset_name)
      case ('--ri')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--ri requires a Richardson number in [0, 10]'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, ri_val, ok_num)
        if (.not. ok_num .or. ri_val < 0.0_dp .or. ri_val > 10.0_dp) then
          write(error_unit, '(a)') '--ri must be finite and in [0, 10]'
          parsed_ok = .false.; return
        end if
        ri_set = .true.
      case ('--atwood')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--atwood requires an Atwood number in (0, 1]'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, atwood_val, ok_num)
        if (.not. ok_num .or. atwood_val <= 0.0_dp .or. atwood_val > 1.0_dp) then
          write(error_unit, '(a)') '--atwood must be finite and in (0, 1]'
          parsed_ok = .false.; return
        end if
        atwood_set = .true.
      case ('--re')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--re requires a positive Reynolds number'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, re_val, ok_num)
        if (.not. ok_num .or. re_val <= 0.1_dp .or. re_val > 1.0e5_dp) then
          write(error_unit, '(a)') '--re must be finite and in (0.1, 1e5]'
          parsed_ok = .false.; return
        end if
        re_set = .true.
      case ('--beta')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--beta requires a beta-plane gradient'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, beta_val, ok_num)
        if (.not. ok_num .or. abs(beta_val) > 1.0e4_dp) then
          write(error_unit, '(a)') '--beta must be finite and in [-1e4, 1e4]'
          parsed_ok = .false.; return
        end if
        beta_set = .true.
      case ('--ra')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--ra requires a positive Rayleigh number'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, ra_val, ok_num)
        if (.not. ok_num .or. ra_val <= 0.0_dp .or. ra_val > 1.0e9_dp) then
          write(error_unit, '(a)') '--ra must be finite and in (0, 1e9]'
          parsed_ok = .false.; return
        end if
        ra_set = .true.
      case ('--pr')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--pr requires a positive Prandtl number'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_dp(val, pr_val, ok_num)
        if (.not. ok_num .or. pr_val <= 0.0_dp .or. pr_val > 1.0e4_dp) then
          write(error_unit, '(a)') '--pr must be finite and in (0, 1e4]'
          parsed_ok = .false.; return
        end if
        pr_set = .true.
      case ('--demo')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--demo requires a value (smoke|clouds|lbm|noise)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, demo_name)
      case ('--mode')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--mode requires a value (swirl|white)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, demo_mode)
      case ('--theme')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--theme requires amber|green|p31|p39|thermal|ice|anomaly'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, theme_arg)
        theme_set = .true.
      case ('--fps')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--fps requires an integer'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, fps, ok_num)
        if (.not. ok_num .or. fps < 1 .or. fps > 240) then
          write(error_unit, '(a)') '--fps must be in 1..240'
          parsed_ok = .false.; return
        end if
        fps_set = .true.
      case ('--seconds')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--seconds requires a positive integer'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, seconds, ok_num)
        if (.not. ok_num .or. seconds < 1 .or. seconds > 86400) then
          write(error_unit, '(a)') '--seconds must be in 1..86400'
          parsed_ok = .false.; return
        end if
        seconds_set = .true.
      case ('--frames')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--frames requires a positive integer'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, max_frames, ok_num)
        if (.not. ok_num .or. max_frames < 1 .or. max_frames > 10000000) then
          write(error_unit, '(a)') '--frames must be in 1..10000000'
          parsed_ok = .false.; return
        end if
      case ('--hysteresis')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--hysteresis requires an integer >= 0'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_int(val, hysteresis, ok_num)
        if (.not. ok_num .or. hysteresis < 0 .or. hysteresis > 64) then
          write(error_unit, '(a)') '--hysteresis must be in 0..64'
          parsed_ok = .false.; return
        end if
        hyst_set = .true.
      case ('--decay')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--decay requires a real in [0, 0.99]'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_sp(val, decay_lambda, ok_num)
        if (.not. ok_num .or. decay_lambda < 0.0_sp .or. decay_lambda > 0.99_sp) then
          write(error_unit, '(a)') '--decay must be finite and in [0, 0.99]'
          parsed_ok = .false.; return
        end if
        afterglow_explicit = .true.
      case ('--afterglow')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--afterglow requires a time constant in ms (0..60000)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        call parse_cli_sp(val, afterglow_ms, ok_num)
        if (.not. ok_num .or. afterglow_ms < 0.0_sp .or. afterglow_ms > 60000.0_sp) then
          write(error_unit, '(a)') '--afterglow must be finite and in [0, 60000] ms'
          parsed_ok = .false.; return
        end if
        afterglow_explicit = .true.
      case ('--size')
        i = i + 1
        if (i > argc) then
          write(error_unit, '(a)') '--size requires WxH (even H)'
          parsed_ok = .false.; return
        end if
        call get_command_argument(i, val)
        x_pos = index(val, 'x')
        if (x_pos <= 1) x_pos = index(val, 'X')
        if (x_pos <= 1) then
          write(error_unit, '(a)') '--size format must be WxH (e.g. 160x96)'
          parsed_ok = .false.; return
        end if
        call parse_cli_int(val(1:x_pos - 1), w_val, ok_num)
        if (.not. ok_num .or. w_val < 4 .or. w_val > 4096) then
          write(error_unit, '(a)') 'Width in --size must be in 4..4096'
          parsed_ok = .false.; return
        end if
        call parse_cli_int(val(x_pos + 1:), h_val, ok_num)
        if (.not. ok_num .or. h_val < 4 .or. h_val > 4096 .or. mod(h_val, 2) /= 0) then
          write(error_unit, '(a)') 'Height in --size must be even and in 4..4096'
          parsed_ok = .false.; return
        end if
        nx = w_val
        ny = h_val
        size_set = .true.
      case default
        call parse_positional_cmd(trim(arg), i, argc, parsed_ok)
        if (.not. parsed_ok) return
      end select
      i = i + 1
    end do
  end subroutine parse_cli

  !> Ergonomic 1-word positional commands & scene shortcuts (e.g. `swirltran play`,
  !> `swirltran jupiter`, `swirltran hurdat2`, `swirltran bench`).
  subroutine parse_positional_cmd(tok, arg_i, argc, parsed_ok)
    character(len=*), intent(in) :: tok
    integer, intent(inout) :: arg_i
    integer, intent(in) :: argc
    logical, intent(out) :: parsed_ok
    character(len=64) :: low
    character(len=256) :: nxt
    integer :: k, ic

    parsed_ok = .true.
    if (len_trim(tok) == 0) return
    if (tok(1:1) == '-') then
      write(error_unit, '(a,a,a)') 'Unknown option: ', scene_sanitize_ascii(tok), &
           ' (try: swirltran play, swirltran list, or --help)'
      parsed_ok = .false.; return
    end if

    low = ''
    do k = 1, min(len_trim(tok), len(low))
      ic = iachar(tok(k:k))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(k:k) = achar(ic + 32)
      else
        low(k:k) = tok(k:k)
      end if
    end do

    select case (trim(low))
    case ('play', 'studio', 'gallery', 'art', 'ui')
      art_mode = .true.
    case ('vibe', 'screensaver', 'ambient', 'zen', 'lounge')
      art_mode = .true.
      vibe_mode = .true.
      if (arg_i < argc) then
        call get_command_argument(arg_i + 1, nxt)
        if (len_trim(nxt) > 0 .and. nxt(1:1) /= '-') then
          vibe_mood_arg = trim(nxt)
          arg_i = arg_i + 1
        end if
      end if
    case ('menu')
      art_mode = .true.
      studio_menu_init = .true.
    case ('smoke', 'clouds', 'lbm', 'noise')
      demo_name = trim(low)
    case ('thermal', 'karman', 'cyclone', 'kh', 'rt', 'rayleigh-taylor', &
          'fujiwhara', 'gyre', 'jupiter', 'shallow-water', 'swe', 'tsunami', &
          'runup', 'shoreline', 'lava', 'lava-lamp', '3d', 'vortex3d', 'cube', 'plume3d', &
          'tg3d', 'taylor3d', &
          'euler3d', 'blast3d', 'sedov3d', 'shock3d', 'bubble3d', 'implosion3d', &
          'euler', 'shock', 'mach', 'schlieren', 'bubble', 'blast', 'riemann', 'sod', &
          'shuosher', 'shu-osher', 'shock-entropy', &
          'mhd', 'plasma', 'orszag', 'reconnection', 'harris', 'briowu', 'brio-wu', 'alfven', 'flare', &
          'mhd3d', 'fluxrope3d', 'mhdblast3d')
      preset_name = trim(low)
    case ('coral', 'grayscott', 'gray-scott', 'morphogenesis', 'reef', &
          'blackhole', 'gargantua', 'schwarzschild', 'bh', &
          'sky', 'cloudwatch', 'cloud-watching', 'cumulus', 'skywatch', 'cloudrace', &
          'nightsky', 'northern-lights', 'aurorasky', 'fjord', 'stars', 'milkyway', &
          'ocean', 'swell', 'sea', 'surf')
      art_mode = .true.
      studio_locked = .true.
      studio_start_act = art_find_act_by_slug(trim(low))
      if (studio_start_act >= 27 .and. (.not. hud_set)) then
        show_hud = .false.
        hud_set = .true.
      end if
    case ('soundtrack', 'music', 'synth')
      run_soundtrack = .true.
      if (arg_i < argc) then
        call get_command_argument(arg_i + 1, nxt)
        if (len_trim(nxt) > 0 .and. nxt(1:1) /= '-') then
          soundtrack_mood_arg = trim(to_lower_str(trim(nxt)))
          arg_i = arg_i + 1
        end if
      end if
    case ('bench', 'benchmark')
      run_bench = .true.
      if (arg_i < argc) then
        call get_command_argument(arg_i + 1, nxt)
        nxt = to_lower_str(trim(nxt))
        if (trim(nxt) == 'all') then
          bench_sweep = .true.
          solver_arg = 'both'
          arg_i = arg_i + 1
        else if (trim(nxt) == 'mac') then
          solver_arg = 'mac'
          arg_i = arg_i + 1
        else if (trim(nxt) == 'lbm') then
          solver_arg = 'lbm'
          arg_i = arg_i + 1
        else if (trim(nxt) == '3d' .or. trim(nxt) == 'lbm3d') then
          solver_arg = '3d'
          arg_i = arg_i + 1
        else if (trim(nxt) == 'euler' .or. trim(nxt) == 'euler-faces' .or. &
                 trim(nxt) == 'euler3d-faces' .or. trim(nxt) == 'euler-pencil' .or. &
                 trim(nxt) == 'euler3d-pencil') then
          solver_arg = trim(nxt)
          arg_i = arg_i + 1
        else if (trim(nxt) == 'euler3d' .or. trim(nxt) == 'blast3d') then
          solver_arg = 'euler3d'
          arg_i = arg_i + 1
        else if (trim(nxt) == 'mhd' .or. trim(nxt) == 'mhd-pencil') then
          solver_arg = trim(nxt)
          arg_i = arg_i + 1
        else if (trim(nxt) == 'fft') then
          solver_arg = 'fft'
          arg_i = arg_i + 1
        else if (trim(nxt) == 'mhd3d') then
          solver_arg = 'mhd3d'
          arg_i = arg_i + 1
        else if (trim(nxt) == 'archetypes') then
          solver_arg = 'archetypes'
          arg_i = arg_i + 1
        end if
      end if
    case ('bench-all')
      run_bench = .true.
      bench_sweep = .true.
      solver_arg = 'both'
    case ('doctor')
      run_doctor = .true.
    case ('regrid')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'regrid requires a scene pack, --out DIR, and --shape WxH'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, regrid_path)
    case ('clim')
      if (arg_i + 1 >= argc) then
        write(error_unit, '(a)') 'clim requires a scene pack and zonal|meridional|anomaly|trend'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, clim_path)
      arg_i = arg_i + 1
      call get_command_argument(arg_i, clim_mode_arg)
      clim_mode_arg = to_lower_str(trim(clim_mode_arg))
    case ('verify')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'verify requires "order [family]" or two scene packs: swirltran verify <forecast> <obs>'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, nxt)
      if (to_lower_str(trim(nxt)) == 'order') then
        run_verify_order = .true.
        verify_order_family = 'all'
        if (arg_i < argc) then
          call get_command_argument(arg_i + 1, nxt)
          if (len_trim(nxt) > 0 .and. nxt(1:1) /= '-') then
            arg_i = arg_i + 1
            verify_order_family = to_lower_str(trim(nxt))
          end if
        end if
      else
        if (arg_i >= argc) then
          write(error_unit, '(a)') 'verify requires two scene packs: swirltran verify <forecast> <obs>'
          parsed_ok = .false.; return
        end if
        verify_path_a = trim(nxt)
        arg_i = arg_i + 1
        call get_command_argument(arg_i, verify_path_b)
      end if
    case ('ensemble')
      n_ens = 0
      do while (arg_i < argc .and. n_ens < 8)
        call get_command_argument(arg_i + 1, nxt)
        if (len_trim(nxt) == 0) exit
        if (nxt(1:1) == '-') exit
        n_ens = n_ens + 1
        ens_path(n_ens) = trim(nxt)
        arg_i = arg_i + 1
      end do
      if (n_ens < 2) then
        write(error_unit, '(a)') 'ensemble requires 2 to 8 scene packs and --out DIR'
        parsed_ok = .false.; return
      end if
    case ('swirlmark', 'crysis', 'can-it-run', 'ladder')
      run_swirlmark = .true.
    case ('quad', 'showcase', 'wall')
      run_quad = .true.
    case ('earth', 'weather', 'globe', 'world')
      run_earth = .true.
      if (arg_i < argc) then
        call get_command_argument(arg_i + 1, nxt)
        if (len_trim(nxt) > 0) then
          if (nxt(1:1) /= '-') then
            earth_data_path = trim(nxt)
            arg_i = arg_i + 1
          end if
        end if
      end if
    case ('open', 'view', 'replay')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'open requires a file (.nc, .vtk, .npy, .csv, .asc, --raw, NOAA .txt) or scene pack'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, open_path)
    case ('info')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'info requires a file (.nc, .vtk, .npy, .csv, .asc, --raw) or scene pack'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, info_path)
    case ('stats')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'stats requires a file (.nc, .vtk, .npy, .csv, .asc, --raw) or scene pack'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, stats_path)
    case ('diff')
      if (arg_i + 1 >= argc) then
        write(error_unit, '(a)') 'diff requires two input paths: swirltran diff <A> <B>'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, diff_path_a)
      arg_i = arg_i + 1
      call get_command_argument(arg_i, diff_path_b)
    case ('slice')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'slice requires an input path plus --slice-x, --slice-y, or --probe'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, slice_path)
    case ('spectrum', 'fft')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'spectrum requires an input file or scene pack'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, spectrum_path)
    case ('helmholtz', 'hodge')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'helmholtz requires a multi-field input file or scene pack'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, helmholtz_path)
    case ('pod', 'eof')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'pod requires a multi-frame input file or scene pack'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, pod_path)
    case ('find', 'search', 'query')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'find requires an input file or scene pack'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, find_path)
    case ('explore', 'inspect', 'browse')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'explore requires an input file (.nc, .vtk, .npy, .csv, .asc, --raw) or scene pack'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, explore_path)
    case ('export', 'convert')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'export requires an input path plus --format and --out'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, export_path)
    case ('import')
      if (arg_i >= argc) then
        write(error_unit, '(a)') 'import requires a local .nc, .vtk, .npy, .csv, .tsv, or .asc file path'
        parsed_ok = .false.; return
      end if
      arg_i = arg_i + 1
      call get_command_argument(arg_i, nxt)
      if (ends_with_ci(trim(nxt), '.npy')) then
        import_npy_path = trim(nxt)
      else if (ends_with_ci(trim(nxt), '.csv') .or. ends_with_ci(trim(nxt), '.tsv')) then
        import_csv_path = trim(nxt)
      else if (ends_with_ci(trim(nxt), '.asc')) then
        import_asc_path = trim(nxt)
      else if (ends_with_ci(trim(nxt), '.nc') .or. ends_with_ci(trim(nxt), '.cdf')) then
        import_nc_path = trim(nxt)
      else if (ends_with_ci(trim(nxt), '.grib2') .or. ends_with_ci(trim(nxt), '.grb2') .or. &
               ends_with_ci(trim(nxt), '.grib') .or. grib2_is_grib2_file(trim(nxt))) then
        import_grib2_path = trim(nxt)
      else if (ends_with_ci(trim(nxt), '.vtk')) then
        import_vtk_path = trim(nxt)
      else
        write(error_unit, '(a)') 'import supports .grib2, .nc, .vtk, .npy, .csv, .tsv, and .asc files'
        parsed_ok = .false.; return
      end if
    case ('list', 'ls', 'scenes')
      show_list = .true.
    case ('themes', 'palette', 'palettes')
      show_palette = .true.
    case ('help')
      show_help = .true.
      if (arg_i < argc) then
        call get_command_argument(arg_i + 1, nxt)
        if (len_trim(nxt) > 0) then
          if (nxt(1:1) /= '-') then
            help_topic = trim(nxt)
            arg_i = arg_i + 1
          end if
        end if
      end if
    case ('version')
      show_version = .true.
    case ('hurdat2', 'hurricanes', 'hurricane')
      hurdat_path = 'scenarios/hurdat2_legends.txt'
      if (arg_i < argc) then
        call get_command_argument(arg_i + 1, nxt)
        if (len_trim(nxt) > 0) then
          if (nxt(1:1) /= '-') then
            hurdat_path = trim(nxt)
            arg_i = arg_i + 1
          end if
        end if
      end if
    case ('buoy', 'waves')
      buoy_path = 'scenarios/ndbc_46041_sample.txt'
      if (arg_i < argc) then
        call get_command_argument(arg_i + 1, nxt)
        if (len_trim(nxt) > 0) then
          if (nxt(1:1) /= '-') then
            buoy_path = trim(nxt)
            arg_i = arg_i + 1
          end if
        end if
      end if
    case ('solar', 'aurora', 'space')
      solar_path = 'scenarios/swpc_geomag_sample.txt'
      if (arg_i < argc) then
        call get_command_argument(arg_i + 1, nxt)
        if (len_trim(nxt) > 0) then
          if (nxt(1:1) /= '-') then
            solar_path = trim(nxt)
            arg_i = arg_i + 1
          end if
        end if
      end if
    case default
      if (run_earth .and. len_trim(earth_data_path) == 0) then
        earth_data_path = trim(tok)
        return
      end if
      nxt = tui_suggest_command(trim(tok))
      if (len_trim(nxt) > 0) then
        write(error_unit, '(a,a,a,a,a)') 'Unknown command or scene: ', scene_sanitize_ascii(tok), &
             '  (did you mean: swirltran ', trim(nxt), ' ?  or run: swirltran help)'
      else
        write(error_unit, '(a,a,a)') 'Unknown command or scene: ', scene_sanitize_ascii(tok), &
             '  (try: swirltran play, swirltran quad, swirltran list, or swirltran help)'
      end if
      parsed_ok = .false.
    end select
  end subroutine parse_positional_cmd

  subroutine print_help(color_mode)
    integer, intent(in) :: color_mode
    call tui_write_help(output_unit, color_mode, APP_VERSION, trim(help_topic))
  end subroutine print_help

  subroutine print_catalog(color_mode)
    integer, intent(in) :: color_mode
    call tui_write_catalog(output_unit, color_mode, APP_VERSION)
  end subroutine print_catalog

  subroutine print_version()
    write(output_unit, '(a)') &
         'swirltran ' // APP_VERSION // &
         ' (fluid & weather simulation studio, offline core)'
    write(output_unit, '(a)') 'minimum:  gfortran >= 15 (Fortran 2018 do concurrent locality specifiers)'
    write(output_unit, '(a,a)') 'compiler: ', compiler_version()
    write(output_unit, '(a,a)') 'options:  ', compiler_options()
    write(output_unit, '(a,l1)') 'utf8-half-block-ok: ', verify_half_block_bytes()
    write(output_unit, '(a,l1)') 'extras-enabled:     ', extras_enabled()
  end subroutine print_version

  subroutine run_default_pattern(color_mode)
    integer, intent(in) :: color_mode
    call tui_write_welcome(output_unit, color_mode, APP_VERSION)
  end subroutine run_default_pattern

  subroutine run_palette_showcase(color_mode)
    integer, intent(in) :: color_mode
    integer :: tid
    write(output_unit, '(a)') ''
    write(output_unit, '(a)') '  swirltran OKLab palette inspection (L_min -> L_max, peak chroma C_max)'
    write(output_unit, '(a)') ''
    do tid = 1, NUM_THEMES
      call print_theme_bar(tid, color_mode, 48, .true.)
    end do
    write(output_unit, '(a)') ''
  end subroutine run_palette_showcase

  subroutine print_theme_bar(tid, color_mode, cells, with_metrics)
    integer, intent(in) :: tid, color_mode, cells
    logical, intent(in) :: with_metrics
    type(palette_lut_t) :: lut
    type(status_t) :: lst
    character(len=:), allocatable :: line
    character(len=64) :: metrics
    real(dp) :: c_max, c_val
    integer :: i, k
    real(sp) :: lvl

    call palette_init(lut, tid, lst)
    if (.not. status_is_ok(lst)) return

    line = '  ' // lut%name(1:8) // ' '
    do i = 1, cells
      lvl = real(i - 1, sp) / real(cells - 1, sp)
      k = max(0, min(LUT_SIZE - 1, nint(lvl * real(LUT_SIZE - 1, sp))))
      if (color_mode == MODE_PLAIN) then
        line = line // density_char(lvl)
      else
        line = line // bg_seq(color_mode, lut%rgb(:, k)) // ' ' // reset_seq(color_mode)
      end if
    end do

    if (with_metrics) then
      c_max = 0.0_dp
      do k = 0, LUT_SIZE - 1
        c_val = hypot(lut%oklab(2, k), lut%oklab(3, k))
        if (c_val > c_max) c_max = c_val
      end do
      write(metrics, '(a,f4.2,a,f4.2,a,f5.3)') &
           '  L:', lut%oklab(1, 0), '->', lut%oklab(1, LUT_SIZE - 1), ' Cmax:', c_max
      line = line // trim(metrics)
    end if
    write(output_unit, '(a)') line
  end subroutine print_theme_bar

  !> Capture real 2D solver & geophysical showcase PNG/APNG frames
  !> plus the 7-theme OKLab palette sheet into docs/media/.
  subroutine run_capture_readme()
    type(smoke_sim_t) :: sim
    type(status_t) :: cst
    real(sp), allocatable :: disp(:, :)
    integer :: step
    integer(i64), parameter :: CAP_SEED = 42_i64

    call smoke_init(sim, 160, 96, 1.0_sp / 96.0_sp, 0.025_sp, BC_WALL, &
         ADV_MACCORMACK, PRES_EXACT_DCT, cst, seed=CAP_SEED)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if
    call smoke_init_plume(sim, CAP_SEED)
    allocate(disp(160, 96))

    do step = 1, 130
      call smoke_step(sim)
    end do
    disp = tonemap_optical(sim%grid%dye, 2.4_sp)
    call write_field_png('docs/media/swirltran-amber.png', disp, 160, 96, &
         THEME_AMBER, 3, cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    do step = 131, 175
      call smoke_step(sim)
    end do
    disp = tonemap_optical(sim%grid%dye, 2.4_sp)
    call write_field_png('docs/media/swirltran-green.png', disp, 160, 96, &
         THEME_GREEN, 3, cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    call write_palette_sheet_png('docs/media/swirltran-palettes.png', cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Also capture Wave 4 Boussinesq thermal convection plumes (--preset thermal).
    call capture_thermal_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Capture Wave 5 moist cumulus cloud towers (--demo clouds, ice theme).
    call capture_clouds_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Capture Wave 7 von Karman vortex street (--preset karman, amber theme).
    call capture_karman_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Capture Wave 7 barotropic beta-plane cyclone (--preset cyclone, anomaly theme).
    call capture_cyclone_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Capture Wave 13 Kelvin-Helmholtz breaking billows (--preset kh, thermal theme).
    call capture_kh_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Capture Wave 13 Fujiwhara twin-cyclone merger (--preset fujiwhara, p31 theme).
    call capture_fujiwhara_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Capture Wave 14 rotating shallow-water wave interference (--preset shallow-water, ice theme).
    call capture_swe_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Capture Wave 18 pure-Fortran Animated PNG (APNG) Kelvin-Helmholtz billow roll-up showcase.
    call capture_kh_apng_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Capture Wave 19 wind-driven ocean double-gyre / Gulf Stream + drifters (PNG & APNG).
    call capture_gyre_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Capture Wave 21 Rayleigh-Taylor mushroom plumes (PNG & APNG) + Hurricane Patricia track APNG.
    call capture_rt_and_patricia_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    ! Capture Wave 22 Jupiter banded zonal jets & Great Red Spot (PNG & APNG).
    call capture_jupiter_readme(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if

    call gallery_earth(.false., cst)
    if (status_is_ok(cst)) call gallery_earth(.true., cst)
    if (status_is_ok(cst)) call gallery_baroclinic(cst)
    if (status_is_ok(cst)) call gallery_mhd3d(cst)
    if (status_is_ok(cst)) call gallery_euler3d(cst)
    if (status_is_ok(cst)) call gallery_vibe(cst)
    if (.not. status_is_ok(cst)) then
      write(error_unit, '(a)') trim(cst%message)
      stop 1, quiet=.true.
    end if
    write(output_unit, '(a)') 'captured 12 full-size GIFs and crisp previews in docs/media'
    deallocate(disp)
    call smoke_destroy(sim)
    write(output_unit, '(a)') &
         'captured docs/media/swirltran-{amber,green,thermal,clouds,karman,cyclone,kh,rt,fujiwhara,gyre,jupiter,swe,palettes}.png'
  end subroutine run_capture_readme

  subroutine capture_jupiter_readme(cst)
    type(status_t), intent(out) :: cst
    type(jupiter_sim_t) :: jsim
    type(particle_cloud_t) :: pc
    type(gallery_t) :: aw
    type(status_t) :: fst
    real(sp), allocatable :: jdisp(:, :)
    real(dp) :: h_j, dt_j, nu4_j
    integer :: step, f

    ! 1. Crisp 160x96 Jovian banded zonal jets + anticyclonic Great Red Spot (P3 Amber OLED).
    h_j = 6.283185307179586_dp / 96.0_dp
    dt_j = min(0.005_dp, 0.30_dp * h_j / 5.0_dp)
    nu4_j = 0.9375_dp * h_j**4
    call jupiter_init(jsim, 160, 96, 6.283185307179586_dp, 28.0_dp, 0.0_dp, nu4_j, dt_j, cst)
    if (.not. status_is_ok(cst)) return
    call jupiter_init_great_red_spot(jsim, 42_i64)
    call particles_init(pc, 140, 160, 96, 99_i64, max_age=200)
    do step = 1, 95
      call jupiter_step(jsim)
      call particles_step_psi(pc, jsim%psi, 160, 96, jsim%h, jsim%dt, periodic=.true.)
    end do
    allocate(jdisp(160, 96))
    call jupiter_display_field(jsim, jdisp, signed_mode=.false.)
    call particles_splat(pc, jdisp, 160, 96, flip_y=.true., gain=0.20_sp)
    if (.not. all(ieee_is_finite(jdisp))) then
      deallocate(jdisp); call particles_destroy(pc); call jupiter_destroy(jsim)
      cst = status_fail(STAT_HYGIENE_FAIL, 'capture_jupiter_readme: non-finite display field')
      return
    end if
    call write_field_png('docs/media/swirltran-jupiter.png', jdisp, 160, 96, &
         THEME_AMBER, 3, cst, display_profile=DISPLAY_OLED)
    if (status_is_ok(cst)) then
      call write_field_png('docs/media/swirltran-jupiter-crt.png', jdisp, 160, 96, &
           THEME_AMBER, 3, cst, display_profile=DISPLAY_CRT)
    end if
    if (status_is_ok(cst)) then
      call write_field_png('docs/media/swirltran-jupiter-vector.png', jdisp, 160, 96, &
           THEME_P31, 3, cst, display_profile=DISPLAY_VECTOR)
    end if
    if (status_is_ok(cst)) then
      call write_studio_tui_png('docs/media/swirltran-studio-tui.png', jdisp, 160, 96, &
           THEME_AMBER, cst)
    end if
    deallocate(jdisp)
    call particles_destroy(pc)
    call jupiter_destroy(jsim)
    if (.not. status_is_ok(cst)) return

    ! 2. 18-frame 128x80 looping APNG of Great Red Spot & Jovian zonal cloud bands.
    h_j = 6.283185307179586_dp / 80.0_dp
    dt_j = min(0.005_dp, 0.30_dp * h_j / 5.0_dp)
    nu4_j = 0.9375_dp * h_j**4
    call jupiter_init(jsim, 128, 80, 6.283185307179586_dp, 28.0_dp, 0.0_dp, nu4_j, dt_j, cst)
    if (.not. status_is_ok(cst)) return
    call jupiter_init_great_red_spot(jsim, 42_i64)
    call particles_init(pc, 120, 128, 80, 99_i64, max_age=200)
    call gallery_begin(aw, 'jupiter', 128, 80, 10, 18, cst)
    if (.not. status_is_ok(cst)) then
      call particles_destroy(pc); call jupiter_destroy(jsim); return
    end if
    allocate(jdisp(128, 80))
    do step = 1, 55
      call jupiter_step(jsim)
      call particles_step_psi(pc, jsim%psi, 128, 80, jsim%h, jsim%dt, periodic=.true.)
    end do
    do f = 1, 18
      do step = 1, 5
        call jupiter_step(jsim)
        call particles_step_psi(pc, jsim%psi, 128, 80, jsim%h, jsim%dt, periodic=.true.)
      end do
      call jupiter_display_field(jsim, jdisp, signed_mode=.false.)
      call particles_splat(pc, jdisp, 128, 80, flip_y=.true., gain=0.18_sp)
      if (.not. all(ieee_is_finite(jdisp))) then
        cst = status_fail(STAT_HYGIENE_FAIL, 'capture_jupiter_readme: non-finite APNG frame')
        exit
      end if
      call gallery_add(aw, jdisp, THEME_AMBER, cst)
      if (.not. status_is_ok(cst)) exit
    end do
    call gallery_finish(aw, fst)
    if (status_is_ok(cst)) cst = fst
    deallocate(jdisp)
    call particles_destroy(pc)
    call jupiter_destroy(jsim)
  end subroutine capture_jupiter_readme

  subroutine capture_rt_and_patricia_readme(cst)
    type(status_t), intent(out) :: cst
    type(smoke_sim_t) :: ssim
    type(rt_sim_t) :: rsim
    type(hurdat_archive_t) :: arch
    type(hurdat_stats_t) :: hs
    type(gallery_t) :: aw
    type(status_t) :: fst
    real(sp), allocatable :: rdisp(:, :), wkt(:, :), mslp(:, :)
    real(dp) :: lon_min, lon_max, lat_min, lat_max, vmax_s
    integer :: step, f, j, idx

    ! 0. 18-frame 128x80 looping P3 Amber CRT smoke plume APNG for the README hero gallery.
    call smoke_init(ssim, 128, 80, 1.0_sp / 80.0_sp, 0.025_sp, BC_WALL, &
         ADV_MACCORMACK, PRES_EXACT_DCT, cst, seed=42_i64)
    if (.not. status_is_ok(cst)) return
    call smoke_init_plume(ssim, 42_i64)
    call gallery_begin(aw, 'smoke', 128, 80, 10, 18, cst)
    if (.not. status_is_ok(cst)) then
      call smoke_destroy(ssim); return
    end if
    allocate(rdisp(128, 80))
    do step = 1, 80
      call smoke_step(ssim)
    end do
    do f = 1, 18
      do step = 1, 4
        call smoke_step(ssim)
      end do
      rdisp = tonemap_optical(ssim%grid%dye, 2.4_sp)
      call gallery_add(aw, rdisp, THEME_AMBER, cst)
      if (.not. status_is_ok(cst)) exit
    end do
    call gallery_finish(aw, fst)
    if (status_is_ok(cst)) cst = fst
    deallocate(rdisp)
    call smoke_destroy(ssim)
    if (.not. status_is_ok(cst)) return

    ! 1. Crisp 160x96 Rayleigh-Taylor mushroom plumes + secondary KH crown curls (Amber phosphor).
    call rt_init(rsim, 160, 96, 0.30_dp, 9.81_dp, 1.4e-4_dp, 0.004_dp, cst)
    if (.not. status_is_ok(cst)) return
    call rt_init_multimode(rsim)
    do step = 1, 185
      call rt_step(rsim)
    end do
    allocate(rdisp(160, 96))
    call rt_display_field(rsim, rdisp, signed_mode=.false.)
    call write_field_png('docs/media/swirltran-rt.png', rdisp, 160, 96, THEME_AMBER, 3, cst)
    deallocate(rdisp)
    call rt_destroy(rsim)
    if (.not. status_is_ok(cst)) return

    ! 2. 18-frame 128x80 looping APNG of Rayleigh-Taylor mushroom plume roll-up (P31 phosphor).
    call rt_init(rsim, 128, 80, 0.30_dp, 9.81_dp, 1.5e-4_dp, 0.004_dp, cst)
    if (.not. status_is_ok(cst)) return
    call rt_init_multimode(rsim)
    call gallery_begin(aw, 'rt', 128, 80, 10, 18, cst)
    if (.not. status_is_ok(cst)) then
      call rt_destroy(rsim); return
    end if
    allocate(rdisp(128, 80))
    do step = 1, 110
      call rt_step(rsim)
    end do
    do f = 1, 18
      do step = 1, 6
        call rt_step(rsim)
      end do
      call rt_display_field(rsim, rdisp, signed_mode=.false.)
      call gallery_add(aw, rdisp, THEME_P31, cst)
      if (.not. status_is_ok(cst)) exit
    end do
    call gallery_finish(aw, fst)
    if (status_is_ok(cst)) cst = fst
    deallocate(rdisp)
    call rt_destroy(rsim)
    if (.not. status_is_ok(cst)) return

    ! 3. 19-frame 160x96 looping APNG of real NOAA HURDAT2 Hurricane Patricia (EP202015, 185 kt/872 hPa).
    call hurdat_read_file('scenarios/hurdat2_legends.txt', arch, cst, examples)
    if (.not. status_is_ok(cst)) return
    idx = hurdat_find_storm(arch, 'PATRICIA')
    if (idx <= 0) then
      call hurdat_destroy(arch)
      cst = status_fail(STAT_HYGIENE_FAIL, 'capture_rt_and_patricia_readme: PATRICIA not found')
      return
    end if
    call hurdat_analyze_storm(arch%storms(idx), hs)
    lon_min = max(-179.5_dp, hs%lon_min - 4.0_dp)
    lon_max = min( 179.5_dp, hs%lon_max + 4.0_dp)
    lat_min = max( -89.0_dp, hs%lat_min - 3.0_dp)
    lat_max = min(  89.0_dp, hs%lat_max + 3.0_dp)
    vmax_s = max(64.0_dp, real(hs%peak_wind_kt, dp))
    allocate(wkt(160, 96), mslp(160, 96), rdisp(160, 96))
    call gallery_begin(aw, 'patricia', 160, 96, 5, max(1, arch%storms(idx)%npts - 6), cst)
    if (.not. status_is_ok(cst)) then
      deallocate(wkt, mslp, rdisp); call hurdat_destroy(arch); return
    end if
    do f = min(7, arch%storms(idx)%npts), arch%storms(idx)%npts
      call hurdat_synthesize_frame(arch%storms(idx), f, 160, 96, &
           lon_min, lon_max, lat_min, lat_max, wkt, mslp)
      do j = 1, 96
        rdisp(:, 96 - j + 1) = max(0.0_sp, min(1.0_sp, wkt(:, j) / real(vmax_s, sp)))**0.70_sp
      end do
      call hurdat_overlay_track(arch%storms(idx), f, 160, 96, &
           lon_min, lon_max, lat_min, lat_max, rdisp)
      call gallery_add(aw, rdisp, THEME_THERMAL, cst)
      if (.not. status_is_ok(cst)) exit
    end do
    call gallery_finish(aw, fst)
    if (status_is_ok(cst)) cst = fst
    deallocate(wkt, mslp, rdisp)
    call hurdat_destroy(arch)
  end subroutine capture_rt_and_patricia_readme

  subroutine capture_gyre_readme(cst)
    type(status_t), intent(out) :: cst
    type(gyre_sim_t) :: gsim
    type(gyre_diag_t) :: dg
    type(particle_cloud_t) :: pc
    type(gallery_t) :: aw
    type(status_t) :: fst
    real(sp), allocatable :: gdisp(:, :)
    integer :: step, f

    ! 1. Crisp 160x96 meandering Gulf Stream double-gyre + subtle glowing drifters.
    call gyre_init(gsim, 160, 96, 3.14159265358979323846_dp, 18.0_dp, 0.18_dp, &
         2.0e-3_dp, 11.0_dp, 0.004_dp, cst, forcing_kind=GYRE_FORCING_DOUBLE, nonlinear=.true.)
    if (.not. status_is_ok(cst)) return
    call gyre_init_double_gyre(gsim)
    call particles_init(pc, 140, 160, 96, 99_i64, max_age=200)
    do step = 1, 380
      call gyre_step(gsim)
      if (step > 100) call particles_step_psi(pc, gsim%psi, 160, 96, gsim%h, 0.004_dp, periodic=.false.)
    end do
    call gyre_diagnostics(gsim, dg)
    if (.not. all(ieee_is_finite(gsim%zeta))) then
      call particles_destroy(pc); call gyre_destroy(gsim)
      cst = status_fail(STAT_HYGIENE_FAIL, 'capture_gyre_readme: 160x96 gyre state non-finite')
      return
    end if
    if (.not. ieee_is_finite(dg%ke)) then
      call particles_destroy(pc); call gyre_destroy(gsim)
      cst = status_fail(STAT_HYGIENE_FAIL, 'capture_gyre_readme: 160x96 gyre KE non-finite')
      return
    end if
    if (dg%ke <= 0.01_dp .or. dg%ke > 500.0_dp) then
      call particles_destroy(pc); call gyre_destroy(gsim)
      cst = status_fail(STAT_HYGIENE_FAIL, 'capture_gyre_readme: 160x96 gyre state unstable')
      return
    end if
    allocate(gdisp(160, 96))
    call gyre_display_field(gsim, gdisp, GYRE_VIEW_JET, signed_mode=.false.)
    call particles_splat(pc, gdisp, 160, 96, flip_y=.true., gain=0.28_sp)
    call write_field_png('docs/media/swirltran-gyre.png', gdisp, 160, 96, THEME_THERMAL, 3, cst)
    deallocate(gdisp)
    call particles_destroy(pc)
    call gyre_destroy(gsim)
    if (.not. status_is_ok(cst)) return

    ! 2. 18-frame 128x80 looping pure-Fortran APNG of meandering Gulf Stream + drifters.
    call gyre_init(gsim, 128, 80, 3.14159265358979323846_dp, 18.0_dp, 0.18_dp, &
         2.0e-3_dp, 11.0_dp, 0.004_dp, cst, forcing_kind=GYRE_FORCING_DOUBLE, nonlinear=.true.)
    if (.not. status_is_ok(cst)) return
    call gyre_init_double_gyre(gsim)
    call particles_init(pc, 120, 128, 80, 101_i64, max_age=180)
    call gallery_begin(aw, 'gyre', 128, 80, 10, 18, cst)
    if (.not. status_is_ok(cst)) then
      call particles_destroy(pc); call gyre_destroy(gsim); return
    end if
    allocate(gdisp(128, 80))
    do step = 1, 240
      call gyre_step(gsim)
      if (step > 60) call particles_step_psi(pc, gsim%psi, 128, 80, gsim%h, 0.004_dp, periodic=.false.)
    end do
    do f = 1, 18
      do step = 1, 12
        call gyre_step(gsim)
        call particles_step_psi(pc, gsim%psi, 128, 80, gsim%h, 0.004_dp, periodic=.false.)
      end do
      call gyre_diagnostics(gsim, dg)
      if (.not. all(ieee_is_finite(gsim%zeta))) then
        cst = status_fail(STAT_HYGIENE_FAIL, 'capture_gyre_readme: APNG gyre state non-finite')
        exit
      end if
      if (.not. ieee_is_finite(dg%ke)) then
        cst = status_fail(STAT_HYGIENE_FAIL, 'capture_gyre_readme: APNG gyre KE non-finite')
        exit
      end if
      if (dg%ke > 500.0_dp) then
        cst = status_fail(STAT_HYGIENE_FAIL, 'capture_gyre_readme: APNG gyre state unstable')
        exit
      end if
      call gyre_display_field(gsim, gdisp, GYRE_VIEW_JET, signed_mode=.false.)
      call particles_splat(pc, gdisp, 128, 80, flip_y=.true., gain=0.28_sp)
      call gallery_add(aw, gdisp, THEME_THERMAL, cst)
      if (.not. status_is_ok(cst)) exit
    end do
    call gallery_finish(aw, fst)
    if (status_is_ok(cst)) cst = fst
    deallocate(gdisp)
    call particles_destroy(pc)
    call gyre_destroy(gsim)
  end subroutine capture_gyre_readme

  subroutine capture_kh_apng_readme(cst)
    type(status_t), intent(out) :: cst
    type(kh_sim_t) :: ksim
    type(gallery_t) :: aw
    type(status_t) :: fst
    real(sp), allocatable :: kdisp(:, :)
    integer :: step, f

    call kh_init(ksim, 128, 80, 0.04_dp, 0.008_sp, cst, nu=1.0e-4_sp, delta=0.045_dp, seed=42_i64)
    if (.not. status_is_ok(cst)) return
    call kh_init_shear(ksim, eps_amp=0.07_dp, wave_m=3, seed=42_i64)
    call gallery_begin(aw, 'kh', 128, 80, 10, 18, cst)
    if (.not. status_is_ok(cst)) then
      call kh_destroy(ksim); return
    end if
    allocate(kdisp(128, 80))
    ! Advance to shear wave inflection, then record 18 frames across full cat's-eye roll-up.
    do step = 1, 120
      call kh_step(ksim)
    end do
    do f = 1, 18
      do step = 1, 8
        call kh_step(ksim)
      end do
      call kh_display_field(ksim, kdisp)
      call gallery_add(aw, kdisp, THEME_THERMAL, cst)
      if (.not. status_is_ok(cst)) exit
    end do
    call gallery_finish(aw, fst)
    if (status_is_ok(cst)) cst = fst
    deallocate(kdisp)
    call kh_destroy(ksim)
  end subroutine capture_kh_apng_readme

  subroutine capture_swe_readme(cst)
    type(status_t), intent(out) :: cst
    type(swe_sim_t) :: ssim
    real(sp), allocatable :: sdisp(:, :)
    integer :: step

    call swe_init(ssim, 160, 96, 6.283185307179586_dp, 1.0_dp, 9.81_dp, 2.0_dp, 4.0e-4_dp, 0.008_dp, cst)
    if (.not. status_is_ok(cst)) return
    call swe_init_preset(ssim)
    do step = 1, 75
      call swe_step(ssim)
    end do
    allocate(sdisp(160, 96))
    call swe_display_field(ssim, sdisp, signed_mode=.false.)
    call write_field_png('docs/media/swirltran-swe.png', sdisp, 160, 96, &
         THEME_ICE, 3, cst)
    deallocate(sdisp)
    call swe_destroy(ssim)
  end subroutine capture_swe_readme

  subroutine capture_kh_readme(cst)
    type(status_t), intent(out) :: cst
    type(kh_sim_t) :: ksim
    real(sp), allocatable :: kdisp(:, :)
    integer :: step

    call kh_init(ksim, 160, 96, 0.04_dp, 0.008_sp, cst, nu=1.0e-4_sp, delta=0.045_dp, seed=42_i64)
    if (.not. status_is_ok(cst)) return
    call kh_init_shear(ksim, eps_amp=0.07_dp, wave_m=3, seed=42_i64)
    do step = 1, 225
      call kh_step(ksim)
    end do
    allocate(kdisp(160, 96))
    call kh_display_field(ksim, kdisp)
    call write_field_png('docs/media/swirltran-kh.png', kdisp, 160, 96, &
         THEME_THERMAL, 3, cst)
    deallocate(kdisp)
    call kh_destroy(ksim)
  end subroutine capture_kh_readme

  subroutine capture_fujiwhara_readme(cst)
    type(status_t), intent(out) :: cst
    type(vort_sim_t) :: vsim
    real(sp), allocatable :: vdisp(:, :)
    integer :: step

    call vort_init(vsim, 160, 96, 6.283185307179586_dp, 0.0_dp, 1.5e-3_dp, 0.0_dp, 0.015_dp, cst)
    if (.not. status_is_ok(cst)) return
    call vort_init_fujiwhara_preset(vsim, sep_ratio=2.5_dp, amp_in=10.0_dp)
    do step = 1, 135
      call vort_step(vsim)
    end do
    allocate(vdisp(160, 96))
    call vort_display_field(vsim, vdisp, signed_mode=.false.)
    call write_field_png('docs/media/swirltran-fujiwhara.png', vdisp, 160, 96, &
         THEME_P31, 3, cst)
    deallocate(vdisp)
    call vort_destroy(vsim)
  end subroutine capture_fujiwhara_readme

  subroutine capture_karman_readme(cst)
    type(status_t), intent(out) :: cst
    type(karman_sim_t) :: ksim
    real(sp), allocatable :: kdisp(:, :)
    integer :: step

    call karman_init(ksim, 160, 80, 100.0_dp, 12.0_dp, cst, asym_cells=0.45_dp)
    if (.not. status_is_ok(cst)) return
    do step = 1, 460
      call karman_step(ksim)
    end do
    allocate(kdisp(160, 80))
    call karman_display_field(ksim, kdisp)
    call write_field_png('docs/media/swirltran-karman.png', kdisp, 160, 80, &
         THEME_AMBER, 3, cst)
    deallocate(kdisp)
    call karman_destroy(ksim)
  end subroutine capture_karman_readme

  subroutine capture_cyclone_readme(cst)
    type(status_t), intent(out) :: cst
    type(vort_sim_t) :: vsim
    real(sp), allocatable :: vdisp(:, :)
    integer :: step

    call vort_init(vsim, 160, 96, 6.283185307179586_dp, 2.2_dp, 1.5e-3_dp, 0.0_dp, 0.02_dp, cst)
    if (.not. status_is_ok(cst)) return
    call vort_init_cyclone_preset(vsim)
    do step = 1, 140
      call vort_step(vsim)
    end do
    allocate(vdisp(160, 96))
    call vort_display_field(vsim, vdisp, signed_mode=.true.)
    call write_field_png('docs/media/swirltran-cyclone.png', vdisp, 160, 96, &
         THEME_ANOMALY, 3, cst)
    deallocate(vdisp)
    call vort_destroy(vsim)
  end subroutine capture_cyclone_readme

  subroutine capture_clouds_readme(cst)
    type(status_t), intent(out) :: cst
    type(moist_sim_t) :: msim
    real(sp), allocatable :: cdisp(:, :)
    integer :: step

    call moist_init(msim, 160, 96, 4000.0_sp, 2.5_sp, ADV_MACCORMACK, cst, seed=42_i64)
    if (.not. status_is_ok(cst)) return
    call moist_init_clouds(msim, 42_i64, warm_rain=.true., diurnal=.true.)
    msim%diurnal_period_s = 1200.0_dp
    do step = 1, 210
      call moist_step(msim)
    end do
    allocate(cdisp(160, 96))
    call moist_display_field(msim, cdisp)
    call write_field_png('docs/media/swirltran-clouds.png', cdisp, 160, 96, &
         THEME_ICE, 3, cst)
    deallocate(cdisp)
    call moist_destroy(msim)
  end subroutine capture_clouds_readme

  !> Run Wave 5 moist cumulus cloud simulation (--demo clouds).
  subroutine run_clouds_demo(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path

    type(moist_sim_t) :: sim
    type(moist_diag_t) :: dg
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, max_div
    logical :: paused, do_step, cur_hud, quit_now

    if (nframes_opt > 0) then
      nframes = nframes_opt
    else
      nframes = target_fps * dur_sec
    end if
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0

    call moist_init(sim, w, h, 4000.0_sp, 2.5_sp, ADV_MACCORMACK, rst, seed=42_i64)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message)
      stop 1, quiet=.true.
    end if
    call moist_init_clouds(sim, 42_i64, warm_rain=.true., diurnal=.true.)
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call moist_destroy(sim)
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) call tty_enter_raw(tty, tty_st)
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    max_div = 0.0_dp
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now)
      if (quit_now) exit
      if (do_step) then
        call moist_step(sim)
        steps_done = steps_done + 1
      end if
      if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
      call moist_display_field(sim, disp)
      call record_scene_frame(movie, disp, cur_tid, target_fps, tty)

      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            dg = moist_diagnostics(sim)
            write(hud, '(a,i0,a,f5.1,a,f5.2,a,i0)') &
                 ' clouds t=', nint(sim%sim_time), 's  cloud=', &
                 100.0_dp * dg%cloud_frac, '%  qc_max=', 1000.0_dp * dg%max_qc, &
                 ' g/kg  step=', steps_done
          end if
          call write_modern_frame(r, disp, output_unit, 'III. Cumulus Towers', &
               trim(hud), cur_tid, cur_hud, paused, .false., rst)
          if (.not. status_is_ok(rst)) then
            call tty_restore(tty, output_unit)
            call renderer_destroy(r)
            call moist_destroy(sim)
            write(error_unit, '(a)') trim(rst%message)
            stop 1, quiet=.true.
          end if
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if

    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        call moist_destroy(sim)
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if

    if (is_headless .or. print_stats) then
      dg = moist_diagnostics(sim)
      srec%scenario = 'moist_clouds'
      srec%advection = 'maccormack'
      srec%pressure = 'exact_dct'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = max_div
      srec%ke = kinetic_energy_dp(sim%grid%u, sim%grid%v, w, h, sim%grid%h, BC_WALL)
      srec%enstrophy = enstrophy_dp(sim%grid%u, sim%grid%v, w, h, sim%grid%h)
      srec%nu_phys = real(sim%nu, dp)
      srec%checksum = moist_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (max_div <= max(1.0e-5_dp, 1.0e-7_dp * real(max(w, h), dp)))
      call write_run_summary(output_unit, srec, as_json=json_out)
      if (.not. json_out) then
        write(output_unit, '(a,f6.2,a,f5.2,a,es10.3)') &
             'cloud_frac=', 100.0_dp * dg%cloud_frac, '%  max_qc=', &
             1000.0_dp * dg%max_qc, ' g/kg  total_water=', dg%total_water
      end if
    end if

    deallocate(disp)
    call moist_destroy(sim)
  end subroutine run_clouds_demo

  subroutine capture_thermal_readme(cst)
    type(status_t), intent(out) :: cst
    type(convect_sim_t) :: csim
    real(sp), allocatable :: tdisp(:, :)
    integer :: step

    call convect_init(csim, 160, 96, 1.8e5_dp, 0.7_dp, 0.025_sp, ADV_MACCORMACK, cst, seed=42_i64)
    if (.not. status_is_ok(cst)) return
    call convect_init_thermal_preset(csim, 42_i64)
    do step = 1, 260
      call convect_step(csim)
    end do
    allocate(tdisp(160, 96))
    call convect_temperature_field(csim, tdisp, anomaly_only=.false.)
    call write_field_png('docs/media/swirltran-thermal.png', tdisp, 160, 96, &
         THEME_THERMAL, 3, cst)
    deallocate(tdisp)
    call convect_destroy(csim)
  end subroutine capture_thermal_readme

  !> Run Wave 4 Boussinesq Rayleigh-Benard convection (--preset thermal, #12).
  subroutine run_thermal_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, ra, pr, sync_on, hud_on, skip_alt, is_headless, &
       print_stats, live_keys, hyst, decay, cap_path)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    real(dp), intent(in) :: ra, pr
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path

    type(convect_sim_t) :: sim
    type(convect_diag_t) :: dg
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, max_div
    logical :: paused, do_step, cur_hud, quit_now

    if (nframes_opt > 0) then
      nframes = nframes_opt
    else
      nframes = target_fps * dur_sec
    end if
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0

    call convect_init(sim, w, h, ra, pr, 0.025_sp, ADV_MACCORMACK, rst, seed=42_i64)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message)
      stop 1, quiet=.true.
    end if
    call convect_init_thermal_preset(sim, 42_i64)
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call convect_destroy(sim)
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) call tty_enter_raw(tty, tty_st)
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    max_div = 0.0_dp
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now)
      if (quit_now) exit
      if (do_step) then
        call convect_step(sim)
        steps_done = steps_done + 1
      end if
      if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
      call convect_temperature_field(sim, disp, anomaly_only=(cur_tid == THEME_ANOMALY))
      call record_scene_frame(movie, disp, cur_tid, target_fps, tty)

      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            dg = convect_diagnostics(sim)
            write(hud, '(a,es8.1,a,f4.2,a,f5.2,a,f4.1,a,i0)') &
                 ' thermal Ra=', ra, ' Pr=', pr, ' Nu=', dg%nu_flux, &
                 ' d/h=', dg%delta_over_h, ' step=', steps_done
          end if
          call write_modern_frame(r, disp, output_unit, 'V. Rayleigh-Benard', &
               trim(hud), cur_tid, cur_hud, paused, .false., rst)
          if (.not. status_is_ok(rst)) then
            call tty_restore(tty, output_unit)
            call renderer_destroy(r)
            call convect_destroy(sim)
            write(error_unit, '(a)') trim(rst%message)
            stop 1, quiet=.true.
          end if
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if

    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        call convect_destroy(sim)
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if

    if (is_headless .or. print_stats) then
      dg = convect_diagnostics(sim)
      srec%scenario = 'preset_thermal'
      srec%advection = 'maccormack'
      srec%pressure = 'exact_dct'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = max_div
      srec%ke = dg%ke
      srec%enstrophy = enstrophy_dp(sim%grid%u, sim%grid%v, w, h, sim%grid%h)
      srec%nu_phys = real(sim%nu, dp)
      srec%checksum = convect_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (max_div <= max(1.0e-5_dp, 1.0e-7_dp * real(max(w, h), dp)))
      call write_run_summary(output_unit, srec, as_json=json_out)
      if (.not. json_out) then
        write(output_unit, '(a,3f7.3,a,f6.3,a,f6.2,a,f7.2)') &
             'Nu(wall,flux,diss)=', dg%nu_wall, dg%nu_flux, dg%nu_diss, &
             '  spread=', dg%nu_spread, '  delta/h=', dg%delta_over_h, &
             '  Re=', dg%re_rms
      end if
    end if

    deallocate(disp)
    call convect_destroy(sim)
  end subroutine run_thermal_preset

  !> Run the Wave 2/7/15/18/19 2D MAC smoke simulation with mouse/keys, views, drifters, APNG, and --terrain.
  subroutine run_smoke_demo(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, adv_s, pres_m, sync_on, hud_on, skip_alt, is_headless, &
       print_stats, live_keys, hyst, decay, cap_path, apng_out, rec_path, &
       rep_path, terr_path, part_init)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt
    integer, intent(in) :: adv_s, pres_m, hyst
    character(len=*), intent(in) :: cap_path, apng_out, rec_path, rep_path, terr_path
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys, part_init
    real(sp), intent(in) :: decay

    type(smoke_sim_t) :: sim
    type(asc_grid_t) :: ag
    type(particle_cloud_t) :: pc
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(tty_event_t) :: ev
    type(apng_writer_t) :: aw
    type(status_t) :: rst, ast, fst
    type(run_summary_t) :: srec
    type(input_log_t) :: rec_log, rep_log
    real(sp), allocatable :: disp(:, :)
    integer, allocatable :: terr_mask(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, key_code, steps_done, view_mode, ev_i
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: max_div, target_dt_s
    real(sp) :: gx, gy, prev_gx, prev_gy, vx, vy
    logical :: paused, do_step, got_key, ok_app, use_rep, use_rec, cur_hud
    logical :: has_prev_mouse, do_apng, show_part

    if (nframes_opt > 0) then
      nframes = nframes_opt
    else
      nframes = target_fps * dur_sec
    end if
    cur_tid = tid
    cur_hud = hud_on
    view_mode = SMOKE_VIEW_DYE
    paused = .false.
    steps_done = 0
    has_prev_mouse = .false.
    prev_gx = 0.5_sp; prev_gy = 0.5_sp
    do_apng = (len_trim(apng_out) > 0)
    show_part = part_init
    call particles_init(pc, 180, w, h, 42_i64, max_age=140)
    use_rep = (len_trim(rep_path) > 0)
    use_rec = (len_trim(rec_path) > 0)
    call input_log_clear(rec_log)
    call input_log_clear(rep_log)
    if (use_rep) then
      call input_log_read(trim(rep_path), rep_log, rst)
      if (.not. status_is_ok(rst)) then
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
    end if

    if (len_trim(terr_path) > 0 .and. pres_m /= PRES_RB_SOR) then
      call smoke_init(sim, w, h, 1.0_sp / real(h, sp), 0.025_sp, BC_WALL, &
           adv_s, PRES_MG_V22, rst, seed=int(seed_val, i64))
    else
      call smoke_init(sim, w, h, 1.0_sp / real(h, sp), 0.025_sp, BC_WALL, &
           adv_s, pres_m, rst, seed=int(seed_val, i64))
    end if
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message)
      stop 1, quiet=.true.
    end if
    call smoke_init_plume(sim, int(seed_val, i64))
    if (len_trim(terr_path) > 0) then
      call asc_read_grid(trim(terr_path), ag, rst, examples)
      if (.not. status_is_ok(rst)) then
        call smoke_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      allocate(terr_mask(w, h))
      call asc_to_obstacle_mask(ag, w, h, 0.52_dp, terr_mask)
      call smoke_set_obstacles(sim, terr_mask)
      deallocate(terr_mask)
      call asc_destroy(ag)
    end if
    allocate(disp(w, h))
    disp = 0.0_sp
    ast = status_ok()

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call smoke_destroy(sim)
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, rst)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if

    if (do_apng) then
      call apng_begin(aw, trim(apng_out), w, h, 2, min(30, target_fps), ast)
      if (.not. status_is_ok(ast)) then
        if (.not. is_headless) then
          call tty_restore(tty, output_unit); call renderer_destroy(r)
        end if
        call smoke_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    max_div = 0.0_dp
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      got_key = .false.; key_code = 0
      if (use_rep) then
        call input_log_poll_frame(rep_log, f, key_code, got_key)
      else if (live_keys .and. (.not. is_headless) .and. tty%raw_active) then
        do ev_i = 1, 32
          call tty_poll_event(tty, ev)
          if (ev%kind == EV_KEY) then
            got_key = .true.; key_code = ev%key_code
            exit
          else if (ev%kind == EV_MOUSE) then
            if (ev%mouse_press .and. iand(ev%mouse_btn, 64) == 0 .and. &
                iand(ev%mouse_btn, 3) /= 3) then
              gx = real(ev%mouse_col - 1, sp) / real(max(1, w - 1), sp)
              gy = real(2 * (ev%mouse_row - 1), sp) / real(max(1, h - 1), sp)
              if (has_prev_mouse) then
                vx = 18.0_sp * (gx - prev_gx)
                vy = 18.0_sp * (gy - prev_gy)
              else
                vx = 0.0_sp; vy = -1.2_sp
              end if
              call smoke_stir(sim, gx, gy, vx, vy, paint_solid=(iand(ev%mouse_btn, 3) == 2))
              prev_gx = gx; prev_gy = gy; has_prev_mouse = .true.
            else
              has_prev_mouse = .false.
            end if
          else
            exit
          end if
        end do
      end if
      do_step = .not. paused
      if (got_key) then
        key_code = normalize_key_lower(key_code)
        if (use_rec) call input_log_append(rec_log, f, key_code, ok_app)
        if (key_code == iachar('q') .or. key_code == 3 .or. key_code == 27) then
          exit
        else if (key_code == iachar('p')) then
          paused = .not. paused
          do_step = .not. paused
        else if (key_code == iachar('.')) then
          do_step = .true.
        else if (key_code == iachar('+') .or. key_code == iachar('v')) then
          call smoke_stir(sim, 0.5_sp, 0.85_sp, 0.0_sp, -1.6_sp, paint_solid=.false.)
        else if (key_code == iachar('m')) then
          view_mode = mod(view_mode, SMOKE_VIEW_PRES) + 1
        else if (key_code == iachar('o')) then
          show_part = .not. show_part
        else if (key_code == iachar('h') .or. key_code == iachar('?')) then
          cur_hud = .not. cur_hud
        else if (key_code == iachar('t') .and. (.not. is_headless)) then
          cur_tid = mod(cur_tid, NUM_THEMES) + 1
          call apply_live_theme_decay(r, cur_tid, target_fps)
        else if (key_code == iachar('d') .and. (.not. is_headless)) then
          call apply_live_display_optics(r, target_fps, cur_tid)
        end if
      end if

      if (do_step) then
        call smoke_step(sim)
        if (show_part) call particles_step_mac(pc, sim%grid%u, sim%grid%v, w, h, &
             sim%grid%h, sim%dt, periodic=.false.)
        steps_done = steps_done + 1
      end if
      if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
      call smoke_display_field(sim, disp, view_mode)
      if (show_part) call particles_splat(pc, disp, w, h, flip_y=.false., gain=0.45_sp)
      if (do_apng) then
        call apng_add_field_frame(aw, disp, cur_tid, ast, display_profile=display_prof)
        if (.not. status_is_ok(ast)) exit
      end if
      call record_gif_frame(disp, cur_tid, target_fps, tty)

      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            write(hud, '(a,i0,a,i0,a,a,a,i0,a,es8.1,a,f7.1,a)') &
                 ' smoke ', w, 'x', h, ' [', trim(smoke_view_name(view_mode)), &
                 '] step=', steps_done, ' div=', sim%last_div_sf, &
                 ' ', real(renderer_frame_bytes(r), dp) / 1000.0_dp, 'KB'
          end if
          call write_modern_frame(r, disp, output_unit, 'I. P3 Amber Plume', &
               trim(hud), cur_tid, cur_hud, paused, show_part, rst)
          if (.not. status_is_ok(rst)) then
            if (do_apng) call apng_finish(aw, fst)
            call tty_restore(tty, output_unit)
            call renderer_destroy(r)
            call particles_destroy(pc)
            call smoke_destroy(sim)
            deallocate(disp)
            write(error_unit, '(a)') trim(rst%message)
            stop 1, quiet=.true.
          end if
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if

    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        if (do_apng) call apng_finish(aw, fst)
        call particles_destroy(pc)
        call smoke_destroy(sim)
        deallocate(disp)
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (do_apng) then
      call apng_finish(aw, fst)
      if (.not. status_is_ok(ast)) then
        call particles_destroy(pc); call smoke_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message)
        stop 1, quiet=.true.
      end if
      if (.not. status_is_ok(fst)) then
        call particles_destroy(pc); call smoke_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(fst%message)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,i0,a,a)') 'saved animated PNG (', aw%frame_count, ' frames): ', trim(apng_out)
    end if
    call finish_scene_gif()

    if (is_headless .or. print_stats) then
      srec%scenario = 'smoke_plume'
      srec%advection = merge('bilinear  ', 'maccormack', adv_s == ADV_BILINEAR)
      select case (sim%pres_method)
      case (PRES_EXACT_DCT);  srec%pressure = 'exact_dct'
      case (PRES_EXACT_LOOP); srec%pressure = 'exact_loop'
      case (PRES_FFT_DCT);    srec%pressure = 'fft_dct'
      case (PRES_MG_V22);     srec%pressure = 'mg_v22'
      case default;           srec%pressure = 'rb_sor'
      end select
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = max_div
      srec%ke = kinetic_energy_dp(sim%grid%u, sim%grid%v, w, h, sim%grid%h, BC_WALL)
      srec%enstrophy = enstrophy_dp(sim%grid%u, sim%grid%v, w, h, sim%grid%h)
      srec%nu_phys = real(sim%nu, dp)
      srec%checksum = smoke_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (max_div <= max(1.0e-5_dp, 1.0e-7_dp * real(max(w, h), dp)))
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if

    if (use_rec) then
      call input_log_write(trim(rec_path), rec_log, rst)
      if (.not. status_is_ok(rst)) write(error_unit, '(a)') trim(rst%message)
    end if
    deallocate(disp)
    call particles_destroy(pc)
    call smoke_destroy(sim)
  end subroutine run_smoke_demo

  !> Run Wave 7 von Karman vortex street preset (--preset karman).
  subroutine run_karman_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, re_in, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    real(dp), intent(in) :: re_in
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path

    type(karman_sim_t) :: sim
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, max_div, diam
    logical :: paused, do_step, cur_hud, quit_now

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    diam = max(4.0_dp, 0.15_dp * real(h, dp))
    call karman_init(sim, w, h, re_in, diam, rst, asym_cells=0.35_dp)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call karman_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) call tty_enter_raw(tty, tty_st)
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    max_div = 0.0_dp
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now)
      if (quit_now) exit
      if (do_step) then
        call karman_step(sim)
        steps_done = steps_done + 1
      end if
      if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
      call karman_display_field(sim, disp)
      call record_scene_frame(movie, disp, cur_tid, target_fps, tty)
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            write(hud, '(a,f8.1,a,f5.1,a,es8.1,a,i0)') &
                 ' karman Re=', re_in, ' D_eff=', sim%d_eff, &
                 ' div=', sim%last_div_sf, ' step=', steps_done
          end if
          if (lic_on) then
            block
              real(sp) :: u_cc(w, h), v_cc(w, h)
              u_cc = real(0.5_dp * (sim%grid%u(1:w, 1:h) + sim%grid%u(2:w + 1, 1:h)), sp)
              v_cc = real(0.5_dp * (sim%grid%v(1:w, 1:h) + sim%grid%v(1:w, 2:h + 1)), sp)
              call write_modern_frame(r, disp, output_unit, 'VII. von Karman Street', &
                   trim(hud), cur_tid, cur_hud, paused, .false., rst, u_fld=u_cc, v_fld=v_cc)
            end block
          else
            call write_modern_frame(r, disp, output_unit, 'VII. von Karman Street', &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          end if
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        call karman_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (is_headless .or. print_stats) then
      srec%scenario = 'preset_karman'
      srec%advection = 'maccormack'
      srec%pressure = 'mg_v22'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = max_div
      srec%ke = kinetic_energy_dp(sim%grid%u, sim%grid%v, w, h, sim%grid%h, BC_WALL)
      srec%enstrophy = enstrophy_dp(sim%grid%u, sim%grid%v, w, h, sim%grid%h)
      srec%nu_phys = real(sim%nu, dp)
      srec%checksum = karman_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (max_div <= max(1.0e-5_dp, 1.0e-7_dp * real(max(w, h), dp)))
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call karman_destroy(sim)
  end subroutine run_karman_preset

  !> Run Wave 7 barotropic beta-plane vorticity preset (--preset cyclone).
  subroutine run_cyclone_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, beta_in, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    real(dp), intent(in) :: beta_in
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path

    type(vort_sim_t) :: sim
    type(activity_tracker_t) :: tr
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done, m_btn
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, circ, ke_v, enst_v
    real(sp) :: m_gx, m_gy
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next, exhausted

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    call activity_reset(tr)
    call vort_init(sim, w, h, 6.283185307179586_dp, beta_in, 1.5e-3_dp, 0.0_dp, 0.02_dp, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call vort_init_cyclone_preset(sim)
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call vort_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, w_grid=w, h_grid=h, &
           mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, mouse_btn=m_btn)
      if (quit_now) exit
      if (m_hit) call vort_stir(sim, m_gx, m_gy, merge(-1.0_sp, 1.0_sp, iand(m_btn, 3) == 2))
      if (pulse_req) call vort_inject_pulse(sim)
      if (do_step) then
        call vort_step(sim)
        steps_done = steps_done + 1
        if (continuous_vis .and. mod(steps_done, 10) == 0) then
          call vort_invariants(sim, circ, ke_v, enst_v)
          call activity_update(tr, enst_v, min_frames=24, quiet_frac=0.35_dp, &
               quiet_hold=6, done_hint=.false., exhausted=exhausted)
          if (exhausted) then
            call vort_inject_pulse(sim)
            call activity_reset(tr)
          end if
        end if
      end if
      call vort_display_field(sim, disp, signed_mode=(cur_tid == THEME_ANOMALY))
      call record_scene_frame(movie, disp, cur_tid, target_fps, tty)
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            call vort_invariants(sim, circ, ke_v, enst_v)
            write(hud, '(a,f7.1,a,f6.3,a,f6.2,a,i0)') &
                 ' cyclone beta=', beta_in, ' KE=', ke_v, ' Z=', enst_v, ' step=', steps_done
          end if
          call write_modern_frame(r, disp, output_unit, 'VIII. Rossby Cyclone', &
               trim(hud), cur_tid, cur_hud, paused, .false., rst)
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        call vort_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (is_headless .or. print_stats) then
      call vort_invariants(sim, circ, ke_v, enst_v)
      srec%scenario = 'preset_cyclone'
      srec%advection = 'arakawa_rk4'
      srec%pressure = 'spectral_dft'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = 0.0_dp
      srec%ke = ke_v
      srec%enstrophy = enst_v
      srec%nu_phys = sim%nu
      srec%checksum = vort_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (ke_v >= 0.0_dp)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call vort_destroy(sim)
  end subroutine run_cyclone_preset

  !> Run Wave 13 Kelvin-Helmholtz stratified shear billow preset (--preset kh).
  subroutine run_kh_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, ri_in, sync_on, hud_on, skip_alt, is_headless, &
       print_stats, live_keys, hyst, decay, cap_path)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    real(dp), intent(in) :: ri_in
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path

    type(kh_sim_t) :: sim
    type(kh_diag_t) :: dg
    type(activity_tracker_t) :: tr
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done, m_btn
    integer(i64) :: c_rate, c_run0, c_run1, c_target, cyc_seed
    real(dp) :: target_dt_s, max_div
    real(sp) :: m_gx, m_gy
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next, exhausted

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    cyc_seed = int(seed_val, i64)
    call activity_reset(tr)
    max_div = 0.0_dp
    call kh_init(sim, w, h, ri_in, 0.008_sp, rst, nu=1.2e-4_sp, delta=0.045_dp, seed=cyc_seed)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call kh_init_shear(sim, eps_amp=0.025_dp, seed=cyc_seed)
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call kh_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, w_grid=w, h_grid=h, &
           mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, mouse_btn=m_btn)
      if (quit_now) exit
      if (m_hit) call kh_stir(sim, m_gx, m_gy, 0.0_sp, merge(1.4_sp, -1.4_sp, iand(m_btn, 3) == 2))
      if (pulse_req) call kh_inject_pulse(sim)
      if (do_step) then
        call kh_step(sim)
        steps_done = steps_done + 1
        if (continuous_vis .and. mod(steps_done, 6) == 0) then
          dg = kh_diagnostics(sim)
          call activity_update(tr, dg%ke_vert, min_frames=36, quiet_frac=0.22_dp, &
               quiet_hold=6, done_hint=.false., exhausted=exhausted)
          if (exhausted) then
            cyc_seed = cyc_seed + 17_i64
            call kh_init_shear(sim, eps_amp=0.045_dp, seed=cyc_seed)
            call renderer_clear_persist(r)
            call activity_reset(tr)
          end if
        end if
      end if
      if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
      call kh_display_field(sim, disp)
      call record_scene_frame(movie, disp, cur_tid, target_fps, tty)
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            dg = kh_diagnostics(sim)
            write(hud, '(a,f5.3,a,es8.2,a,es8.1,a,i0)') &
                 ' kelvin-helmholtz Ri=', ri_in, ' Ev=', dg%ke_vert, &
                 ' div=', sim%last_div_sf, ' step=', steps_done
          end if
          if (lic_on) then
            block
              real(sp) :: u_cc(w, h), v_cc(w, h)
              u_cc = real(0.5_dp * (sim%grid%u(1:w, 1:h) + sim%grid%u(2:w + 1, 1:h)), sp)
              v_cc = real(0.5_dp * (sim%grid%v(1:w, 1:h) + sim%grid%v(1:w, 2:h + 1)), sp)
              call write_modern_frame(r, disp, output_unit, 'II. Kelvin-Helmholtz', &
                   trim(hud), cur_tid, cur_hud, paused, .false., rst, u_fld=u_cc, v_fld=v_cc)
            end block
          else
            call write_modern_frame(r, disp, output_unit, 'II. Kelvin-Helmholtz', &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          end if
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        call kh_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (is_headless .or. print_stats) then
      dg = kh_diagnostics(sim)
      srec%scenario = 'preset_kh'
      srec%advection = 'maccormack'
      srec%pressure = 'exact_dft'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = max_div
      srec%ke = dg%ke_total
      srec%enstrophy = enstrophy_dp(sim%grid%u, sim%grid%v, w, h, sim%grid%h)
      srec%nu_phys = real(sim%nu, dp)
      srec%checksum = kh_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (max_div <= max(1.0e-5_dp, 1.0e-7_dp * real(max(w, h), dp)))
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call kh_destroy(sim)
  end subroutine run_kh_preset

  !> Run Wave 21 2D Boussinesq Rayleigh-Taylor instability preset (--preset rt).
  subroutine run_rt_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, at_in, sync_on, hud_on, skip_alt, is_headless, &
       print_stats, live_keys, hyst, decay, cap_path, apng_out, part_init)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    real(dp), intent(in) :: at_in
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys, part_init
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, apng_out

    type(rt_sim_t) :: sim
    type(rt_diag_t) :: dg
    type(activity_tracker_t) :: tr
    type(particle_cloud_t) :: pc
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: aw
    type(status_t) :: rst, tty_st, ast, fst
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done, m_btn
    integer(i64) :: c_rate, c_run0, c_run1, c_target, cyc_seed
    real(dp) :: target_dt_s, max_div, dt_rt
    real(sp) :: m_gx, m_gy
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next, do_apng, exhausted, show_part

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    show_part = part_init
    paused = .false.
    quit_now = .false.
    steps_done = 0
    cyc_seed = 77_i64
    call activity_reset(tr)
    max_div = 0.0_dp
    do_apng = (len_trim(apng_out) > 0)
    ast = status_ok()
    dt_rt = min(0.004_dp, 0.35_dp / real(max(32, h), dp))
    call rt_init(sim, w, h, at_in, 9.81_dp, 1.4e-4_dp, dt_rt, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    if (seed_set) then
      cyc_seed = int(seed_val, i64)
      call rt_init_multimode(sim, seed=cyc_seed)
    else
      call rt_init_multimode(sim)
    end if
    call particles_init(pc, 180, w, h, 77_i64, max_age=180)
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call particles_destroy(pc); call rt_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if
    if (do_apng) then
      call apng_begin(aw, trim(apng_out), w, h, 2, min(30, target_fps), ast)
      if (.not. status_is_ok(ast)) then
        if (.not. is_headless) then
          call tty_restore(tty, output_unit); call renderer_destroy(r)
        end if
        call particles_destroy(pc); call rt_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, w_grid=w, h_grid=h, &
           mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, mouse_btn=m_btn, &
           part_toggle=show_part)
      if (quit_now) exit
      if (m_hit) call rt_stir(sim, m_gx, m_gy, 0.0_sp, merge(1.4_sp, -1.4_sp, iand(m_btn, 3) == 2))
      if (pulse_req) call rt_inject_plume(sim)
      if (do_step) then
        call rt_step(sim)
        if (show_part) call particles_step_mac(pc, sim%grid%u, sim%grid%v, w, h, &
             sim%grid%h, sim%dt, periodic=.false.)
        steps_done = steps_done + 1
        if (continuous_vis .and. mod(steps_done, 6) == 0) then
          dg = rt_diagnostics(sim)
          call activity_update(tr, dg%ke, min_frames=36, quiet_frac=0.18_dp, &
               quiet_hold=6, done_hint=(dg%mix_width >= 0.80_dp), exhausted=exhausted)
          if (exhausted) then
            cyc_seed = cyc_seed + 19_i64
            call rt_init_multimode(sim, seed=cyc_seed)
            call particles_destroy(pc)
            call particles_init(pc, 180, w, h, cyc_seed, max_age=180)
            call renderer_clear_persist(r)
            call activity_reset(tr)
          end if
        end if
      end if
      if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
      call rt_display_field(sim, disp, signed_mode=(cur_tid == THEME_ANOMALY))
      if (show_part) call particles_splat(pc, disp, w, h, flip_y=.true., gain=0.35_sp)
      if (do_apng) then
        call apng_add_field_frame(aw, disp, cur_tid, ast, display_profile=display_prof)
        if (.not. status_is_ok(ast)) exit
      end if
      call record_gif_frame(disp, cur_tid, target_fps, tty)
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            dg = rt_diagnostics(sim)
            write(hud, '(a,f4.2,a,f5.3,a,es8.1,a,i0)') &
                 ' rayleigh-taylor At=', at_in, ' W=', dg%mix_width, &
                 ' div=', sim%last_div_sf, ' step=', steps_done
          end if
          call write_modern_frame(r, disp, output_unit, 'IV. Rayleigh-Taylor', &
               trim(hud), cur_tid, cur_hud, paused, show_part, rst)
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        if (do_apng) call apng_finish(aw, fst)
        call particles_destroy(pc); call rt_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (do_apng) then
      call apng_finish(aw, fst)
      if (.not. status_is_ok(ast)) then
        call particles_destroy(pc); call rt_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
      if (.not. status_is_ok(fst)) then
        call particles_destroy(pc); call rt_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(fst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,i0,a,a)') 'saved animated PNG (', aw%frame_count, ' frames): ', trim(apng_out)
    end if
    call finish_scene_gif()
    if (is_headless .or. print_stats) then
      dg = rt_diagnostics(sim)
      srec%scenario = 'preset_rt'
      srec%advection = 'maccormack'
      srec%pressure = 'exact_dct'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = max_div
      srec%ke = dg%ke
      srec%enstrophy = enstrophy_dp(sim%grid%u, sim%grid%v, w, h, sim%grid%h)
      srec%nu_phys = real(sim%nu, dp)
      srec%checksum = rt_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (max_div <= max(1.0e-5_dp, 1.0e-7_dp * real(max(w, h), dp)))
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call particles_destroy(pc)
    call rt_destroy(sim)
  end subroutine run_rt_preset

  !> Thermal two-phase Cahn-Hilliard + Boussinesq Lava Lamp preset (`swirltran lava`).
  subroutine run_lava_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path, apng_out)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, apng_out
    type(lava_sim_t) :: sim
    type(lava_diag_t) :: dg
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(run_summary_t) :: srec
    type(apng_writer_t) :: aw
    type(status_t) :: rst, tty_st, ast, fst
    real(sp), allocatable :: disp(:, :)
    integer, allocatable :: rgb_live(:, :, :), rgb_shot(:, :, :), rgb_apng(:, :, :)
    real(sp) :: m_gx, m_gy
    character(len=200) :: hud
    integer :: f, nframes, plain_stride, cur_tid, steps_done, m_btn, sub, shot_w, shot_h, apng_w, apng_h
    integer(i64) :: c_rate, c_run0, c_run1, c_target, lseed
    real(dp) :: target_dt_s, max_div
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next, do_apng

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    max_div = 0.0_dp
    do_apng = (len_trim(apng_out) > 0)
    ast = status_ok()
    lseed = merge(int(seed_val, i64), 2026_i64, seed_set)

    call lava_init(sim, w, h, lseed, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call lava_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if
    if (do_apng) then
      apng_w = min(960, max(160, 2 * w))
      apng_h = min(640, max(96, 2 * h))
      call apng_begin(aw, trim(apng_out), apng_w, apng_h, 1, min(30, target_fps), ast, pad=0)
      if (.not. status_is_ok(ast)) then
        if (.not. is_headless) then
          call tty_restore(tty, output_unit); call renderer_destroy(r)
        end if
        call lava_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
      allocate(rgb_apng(3, apng_w, apng_h))
    end if
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) allocate(rgb_live(3, w, h))

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, w_grid=w, h_grid=h, &
           mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, mouse_btn=m_btn)
      if (quit_now) exit
      if (m_hit) call lava_stir(sim, m_gx, 1.0_sp - m_gy, &
           merge(1.2_sp, -1.2_sp, iand(m_btn, 3) == 2))
      if (pulse_req) call lava_pulse_heat(sim)
      if (do_step) then
        do sub = 1, 2
          call lava_step(sim, rst)
          if (.not. status_is_ok(rst)) exit
          steps_done = steps_done + 1
          if (sim%last_div_sf > max_div) max_div = sim%last_div_sf
        end do
        if (.not. status_is_ok(rst)) exit
      end if
      if (color_mode == MODE_PLAIN .or. len_trim(gif_path) > 0 .or. gfx_proto == GFX_BRAILLE .or. &
          contours_on .or. shade_on .or. lic_on) then
        call lava_display_field(sim, disp)
      end if
      if (do_apng) then
        call lava_render_rgb(sim, display_prof, rgb_apng, apng_w, apng_h)
        call apng_add_rgb_frame(aw, rgb_apng, ast)
        if (.not. status_is_ok(ast)) exit
      end if
      if (len_trim(gif_path) > 0) call record_gif_frame(disp, cur_tid, target_fps, tty)
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            call lava_diagnostics(sim, dg)
            write(hud, '(a,f5.3,a,es8.1,a,i0)') &
                 ' lava lamp  T_avg=', dg%mean_temp, '  div=', sim%last_div_sf, '  step=', steps_done
          end if
          if (gfx_proto == GFX_BRAILLE .or. contours_on .or. shade_on .or. lic_on) then
            call write_modern_frame(r, disp, output_unit, 'Lava Lamp', &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          else
            call lava_render_rgb(sim, display_prof, rgb_live, w, h)
            call write_modern_rgb_frame(r, rgb_live, output_unit, 'Lava Lamp', &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          end if
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (allocated(rgb_live)) deallocate(rgb_live)
    if (allocated(rgb_apng)) deallocate(rgb_apng)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    if (len_trim(cap_path) > 0) then
      shot_w = min(1600, max(640, 4 * w))
      shot_h = min(1000, max(400, 4 * h))
      allocate(rgb_shot(3, shot_w, shot_h))
      call lava_render_rgb(sim, display_prof, rgb_shot, shot_w, shot_h)
      call write_rgb_png(trim(cap_path), rgb_shot, shot_w, shot_h, rst, &
           description='swirltran Thermal Two-Phase Lava Lamp (Cahn-Hilliard + Boussinesq)')
      deallocate(rgb_shot)
      if (.not. status_is_ok(rst)) then
        if (do_apng) call apng_finish(aw, fst)
        call lava_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (do_apng) then
      call apng_finish(aw, fst)
      if (.not. status_is_ok(ast) .or. .not. status_is_ok(fst)) then
        call lava_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') 'lava: APNG finalize error'; stop 1, quiet=.true.
      end if
      write(output_unit, '(a,i0,a,a)') 'saved animated PNG (', aw%frame_count, ' frames): ', trim(apng_out)
    end if
    call finish_scene_gif()
    if (is_headless .or. print_stats) then
      call lava_diagnostics(sim, dg)
      srec%scenario = 'preset_lava'
      srec%advection = 'cahn_hilliard_mac'
      srec%pressure = 'exact_dct'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = max_div
      srec%ke = dg%ke
      srec%enstrophy = enstrophy_dp(sim%grid%u, sim%grid%v, w, h, sim%grid%h)
      srec%nu_phys = real(sim%nu, dp)
      srec%checksum = lava_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (max_div <= max(1.0e-5_dp, 1.0e-7_dp * real(max(w, h), dp)))
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call lava_destroy(sim)
  end subroutine run_lava_preset

  !> Run Wave 34/45 3D D3Q19 volumetric fluid solver & raymarcher v2 (3d / vortex3d / plume3d / tg3d).
  subroutine run_3d_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path, apng_out, preset_kind)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst, preset_kind
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, apng_out
    type(fluid3d_sim_t) :: sim
    type(fluid3d_diag_t) :: dg
    type(palette_lut_t) :: lut
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(run_summary_t) :: srec
    type(apng_writer_t) :: aw
    type(status_t) :: rst, tty_st, ast, fst
    real(sp), allocatable :: disp(:, :)
    integer, allocatable :: rgb_live(:, :, :), rgb_shot(:, :, :), rgb_apng(:, :, :)
    real(sp) :: m_gx, m_gy, prev_gx, prev_gy
    character(len=200) :: hud
    character(len=20) :: p_title
    character(len=4) :: cut_lbl
    integer :: f, nframes, plain_stride, cur_tid, steps_done, m_btn, n3d, sub, shot_w, shot_h, apng_w, apng_h
    integer :: xkey, mwheel
    integer(i64) :: c_rate, c_run0, c_run1, c_target, fseed
    real(dp) :: target_dt_s, tau_3d
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next, do_apng, has_prev

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    do_apng = (len_trim(apng_out) > 0)
    ast = status_ok()
    fseed = merge(int(seed_val, i64), 2026_i64, seed_set)
    has_prev = .false.
    prev_gx = 0.5_sp; prev_gy = 0.5_sp

    ! Scale 3D lattice smoothly from Potato PC (--scale tiny -> 24^3) to HiDPI (40^3).
    if (w <= 80) then
      n3d = 24
    else if (w >= 240) then
      n3d = 40
    else
      n3d = 32
    end if

    tau_3d = merge(0.512_dp, 0.62_dp, preset_kind == FLUID3D_PRESET_TAYLOR_GREEN)
    if (les_on .and. preset_kind == FLUID3D_PRESET_TAYLOR_GREEN) tau_3d = 0.502_dp
    call fluid3d_init(sim, n3d, n3d, n3d, tau_3d, FLUID3D_BC_PERIODIC, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    if (les_on) call fluid3d_set_les(sim, .true.)
    if (qcrit_on) call fluid3d_set_view(sim, FLUID3D_VIEW_QCRIT)
    if (preset_kind == FLUID3D_PRESET_PLUME) then
      call fluid3d_init_plume(sim, fseed)
      p_title = '3D Thermal Plume'
    else if (preset_kind == FLUID3D_PRESET_TAYLOR_GREEN) then
      call fluid3d_init_taylor_green(sim, 0.095_dp)
      p_title = '3D Taylor-Green'
    else
      call fluid3d_init_vortex_rings(sim, fseed)
      p_title = '3D Vortex Rings'
    end if

    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call fluid3d_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if
    if (do_apng) then
      apng_w = min(960, max(160, 2 * w))
      apng_h = min(640, max(96, 2 * h))
      call apng_begin(aw, trim(apng_out), apng_w, apng_h, 1, min(30, target_fps), ast, pad=0)
      if (.not. status_is_ok(ast)) then
        if (.not. is_headless) then
          call tty_restore(tty, output_unit); call renderer_destroy(r)
        end if
        call fluid3d_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
      allocate(rgb_apng(3, apng_w, apng_h))
    end if
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) allocate(rgb_live(3, w, h))
    call palette_init(lut, cur_tid, rst)

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, w_grid=w, h_grid=h, &
           mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, mouse_btn=m_btn, &
           orbit_toggle=sim%auto_orbit, extra_key=xkey, mouse_wheel=mwheel)
      if (quit_now) exit
      if (mwheel > 0) then
        call fluid3d_zoom(sim, 0.90_sp)
      else if (mwheel < 0) then
        call fluid3d_zoom(sim, 1.11_sp)
      end if
      if (xkey == iachar('x')) then
        call fluid3d_set_cutaway(sim, mod(sim%cut_axis + 1, 4))
        select case (sim%cut_axis)
        case (1); solo_toast = 'cutaway: X slice ([/] move)'
        case (2); solo_toast = 'cutaway: Y slice ([/] move)'
        case (3); solo_toast = 'cutaway: Z slice ([/] move)'
        case default; solo_toast = 'cutaway: off'
        end select
        solo_toast_frames = 55
      else if (xkey == iachar('[')) then
        call fluid3d_set_cutaway(sim, merge(sim%cut_axis, 3, sim%cut_axis > 0), sim%cut_pos - 0.10_sp)
      else if (xkey == iachar(']')) then
        call fluid3d_set_cutaway(sim, merge(sim%cut_axis, 3, sim%cut_axis > 0), sim%cut_pos + 0.10_sp)
      else if (xkey == iachar('b')) then
        sim%show_box = .not. sim%show_box
        solo_toast = merge('wireframe: on ', 'wireframe: off', sim%show_box)
        solo_toast_frames = 45
        solo_toast = merge('wireframe: on ', 'wireframe: off', sim%show_box)
        solo_toast_frames = 45
      else if (xkey == iachar('m')) then
        if (sim%view_mode == FLUID3D_VIEW_QCRIT) then
          call fluid3d_set_view(sim, FLUID3D_VIEW_EMISSION)
          solo_toast = 'view: volumetric emission'
        else
          call fluid3d_set_view(sim, FLUID3D_VIEW_QCRIT)
          solo_toast = 'view: positive Q volume'
        end if
        solo_toast_frames = 55
      else if (xkey == iachar('=')) then
        call fluid3d_zoom(sim, 0.88_sp)
      else if (xkey == iachar('-') .or. xkey == iachar('_')) then
        call fluid3d_zoom(sim, 1.14_sp)
      else if (xkey == KEY_LEFT) then
        sim%auto_orbit = .false.; call fluid3d_orbit(sim, -0.14_sp, 0.0_sp)
      else if (xkey == KEY_RIGHT) then
        sim%auto_orbit = .false.; call fluid3d_orbit(sim,  0.14_sp, 0.0_sp)
      else if (xkey == KEY_UP) then
        sim%auto_orbit = .false.; call fluid3d_orbit(sim, 0.0_sp,  0.10_sp)
      else if (xkey == KEY_DOWN) then
        sim%auto_orbit = .false.; call fluid3d_orbit(sim, 0.0_sp, -0.10_sp)
      end if
      if (m_hit) then
        sim%auto_orbit = .false.
        if (has_prev) then
          call fluid3d_orbit(sim, 3.2_sp * (m_gx - prev_gx), 2.2_sp * (m_gy - prev_gy))
        end if
        prev_gx = m_gx; prev_gy = m_gy; has_prev = .true.
      else
        has_prev = .false.
      end if
      if (pulse_req) call fluid3d_pulse(sim)
      if (do_step) then
        do sub = 1, 2
          call fluid3d_step(sim)
          steps_done = steps_done + 1
        end do
      end if
      if (color_mode == MODE_PLAIN .or. len_trim(gif_path) > 0 .or. gfx_proto == GFX_BRAILLE .or. &
          contours_on .or. shade_on .or. lic_on) then
        call fluid3d_render_scalar(sim, disp, w, h)
      end if
      if (do_apng) then
        if (is_headless) then
          call fluid3d_render_rgb(sim, lut, display_prof, rgb_apng, apng_w, apng_h)
        else
          call fluid3d_render_rgb(sim, r%plut, display_prof, rgb_apng, apng_w, apng_h)
        end if
        call apng_add_rgb_frame(aw, rgb_apng, ast)
        if (.not. status_is_ok(ast)) exit
      end if
      if (len_trim(gif_path) > 0) call record_gif_frame(disp, cur_tid, target_fps, tty)
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            call fluid3d_diagnostics(sim, dg)
            select case (sim%cut_axis)
            case (1); cut_lbl = 'X   '
            case (2); cut_lbl = 'Y   '
            case (3); cut_lbl = 'Z   '
            case default; cut_lbl = 'off '
            end select
            write(hud, '(a,i0,a,es8.1,a,a,a,a,a,i0,a)') &
                 ' 3D D3Q19 ', n3d, '^3  KE=', dg%ke, &
                 merge(' LES', '    ', sim%use_les), &
                 merge('   Q>0', ' emiss', sim%view_mode == FLUID3D_VIEW_QCRIT), &
                 ' cut=', trim(cut_lbl), ' step=', steps_done, '  m:Q>0 x:slice b:box'
          end if
          if (gfx_proto == GFX_BRAILLE .or. contours_on .or. shade_on .or. lic_on) then
            call write_modern_frame(r, disp, output_unit, trim(p_title), &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          else
            call fluid3d_render_rgb(sim, r%plut, display_prof, rgb_live, w, h)
            call write_modern_rgb_frame(r, rgb_live, output_unit, trim(p_title), &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          end if
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (allocated(rgb_live)) deallocate(rgb_live)
    if (allocated(rgb_apng)) deallocate(rgb_apng)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    if (len_trim(cap_path) > 0) then
      call palette_init(lut, cur_tid, rst)
      shot_w = min(1600, max(640, 4 * w))
      shot_h = min(1000, max(400, 4 * h))
      allocate(rgb_shot(3, shot_w, shot_h))
      call fluid3d_render_rgb(sim, lut, display_prof, rgb_shot, shot_w, shot_h)
      call write_rgb_png(trim(cap_path), rgb_shot, shot_w, shot_h, rst, &
           description='swirltran 3D D3Q19 ' // trim(p_title) // ' (Volumetric Raymarch v2)')
      deallocate(rgb_shot)
      if (.not. status_is_ok(rst)) then
        if (do_apng) call apng_finish(aw, fst)
        call fluid3d_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (do_apng) then
      call apng_finish(aw, fst)
      if (.not. status_is_ok(ast) .or. .not. status_is_ok(fst)) then
        call fluid3d_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') '3d: APNG finalize error'; stop 1, quiet=.true.
      end if
      write(output_unit, '(a,i0,a,a)') 'saved animated PNG (', aw%frame_count, ' frames): ', trim(apng_out)
    end if
    call finish_scene_gif()
    if (len_trim(export_vtk_path) > 0) then
      call vtk_write_volume_3d(trim(export_vtk_path), sim%vis, sim%ux, sim%uy, sim%uz, &
           sim%nx, sim%ny, sim%nz, rst)
      if (.not. status_is_ok(rst)) then
        call fluid3d_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved 3D VTK volume: ', trim(export_vtk_path)
    end if
    if (is_headless .or. print_stats) then
      call fluid3d_diagnostics(sim, dg)
      if (preset_kind == FLUID3D_PRESET_PLUME) then
        srec%scenario = 'preset_plume3d'
      else if (preset_kind == FLUID3D_PRESET_TAYLOR_GREEN) then
        srec%scenario = 'preset_taylor3d'
      else
        srec%scenario = 'preset_vortex3d'
      end if
      if (sim%use_les) then
        srec%advection = 'd3q19_smagorinsky_les'
      else
        srec%advection = 'd3q19_bgk_raymarch'
      end if
      srec%pressure = 'none_lbm'
      srec%nx = n3d; srec%ny = n3d; srec%steps = steps_done
      srec%max_div_sf = 0.0_dp
      srec%ke = dg%ke
      srec%enstrophy = dg%enstrophy
      srec%nu_phys = (sim%tau - 0.5_dp) / 3.0_dp
      srec%checksum = fluid3d_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (ieee_is_finite(dg%ke) .and. dg%mass > 0.0_dp)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call fluid3d_destroy(sim)
  end subroutine run_3d_preset

  !> Run Wave 52 True 3D Compressible Euler Finite-Volume solver (swirltran euler3d|blast3d|bubble3d).
  subroutine run_euler3d_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path, apng_out, p_name)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    integer, intent(in) :: hyst
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, apng_out, p_name
    type(euler3d_sim_t) :: sim
    type(euler3d_diag_t) :: dg
    type(palette_lut_t) :: lut
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(run_summary_t) :: srec
    type(apng_writer_t) :: aw
    type(status_t) :: rst, tty_st, ast, fst
    real(sp), allocatable :: disp(:, :)
    real(dp), allocatable :: ux_v(:, :, :), uy_v(:, :, :), uz_v(:, :, :)
    integer, allocatable :: rgb_live(:, :, :), rgb_shot(:, :, :), rgb_apng(:, :, :)
    real(sp) :: m_gx, m_gy, prev_gx, prev_gy
    character(len=200) :: hud
    character(len=28) :: p_title
    character(len=10) :: v_lbl
    character(len=4) :: cut_lbl
    integer :: f, nframes, plain_stride, cur_tid, steps_done, m_btn, n3d, pid, sub
    integer :: shot_w, shot_h, apng_w, apng_h, xkey, mwheel
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, dt_u
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next, do_apng, has_prev

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    if ((is_headless .or. len_trim(cap_path) > 0) .and. nframes_opt <= 0 .and. (.not. seconds_set)) then
      nframes = 30
    end if
    cur_tid = tid; cur_hud = hud_on; paused = .false.; quit_now = .false.
    steps_done = 0; do_apng = (len_trim(apng_out) > 0); ast = status_ok()
    has_prev = .false.; prev_gx = 0.5_sp; prev_gy = 0.5_sp

    if (w <= 80) then
      n3d = 20
    else if (w >= 240) then
      n3d = 36
    else
      n3d = 28
    end if

    pid = euler3d_preset_from_name(trim(p_name))
    call euler3d_init(sim, n3d, n3d, n3d, 1.0_dp, 1.0_dp, 1.0_dp, 1.4_dp, &
         EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call euler3d_init_preset(sim, pid)
    p_title = euler3d_preset_name(pid)
    if (pid == EULER3D_PRESET_BLAST .and. len_trim(cap_path) > 0) then
      call euler3d_set_cutaway(sim, 1, 0.08_sp)
    end if

    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call euler3d_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if
    if (do_apng) then
      apng_w = min(960, max(160, 2 * w)); apng_h = min(640, max(96, 2 * h))
      call apng_begin(aw, trim(apng_out), apng_w, apng_h, 1, min(30, target_fps), ast, pad=0)
      if (.not. status_is_ok(ast)) then
        if (.not. is_headless) then
          call tty_restore(tty, output_unit); call renderer_destroy(r)
        end if
        call euler3d_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
      allocate(rgb_apng(3, apng_w, apng_h))
    end if
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) allocate(rgb_live(3, w, h))
    call palette_init(lut, cur_tid, rst)

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, w_grid=w, h_grid=h, &
           mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, mouse_btn=m_btn, &
           orbit_toggle=sim%auto_orbit, extra_key=xkey, mouse_wheel=mwheel)
      if (quit_now) exit
      if (mwheel > 0) then
        call euler3d_zoom(sim, 0.90_sp)
      else if (mwheel < 0) then
        call euler3d_zoom(sim, 1.11_sp)
      end if
      if (xkey == iachar('x')) then
        call euler3d_set_cutaway(sim, mod(sim%cut_axis + 1, 4))
        select case (sim%cut_axis)
        case (1); solo_toast = 'cutaway: X slice ([/] move)'
        case (2); solo_toast = 'cutaway: Y slice ([/] move)'
        case (3); solo_toast = 'cutaway: Z slice ([/] move)'
        case default; solo_toast = 'cutaway: off'
        end select
        solo_toast_frames = 55
      else if (xkey == iachar('[')) then
        call euler3d_set_cutaway(sim, merge(sim%cut_axis, 3, sim%cut_axis > 0), sim%cut_pos - 0.10_sp)
      else if (xkey == iachar(']')) then
        call euler3d_set_cutaway(sim, merge(sim%cut_axis, 3, sim%cut_axis > 0), sim%cut_pos + 0.10_sp)
      else if (xkey == iachar('b')) then
        sim%show_box = .not. sim%show_box
        solo_toast = merge('wireframe: on ', 'wireframe: off', sim%show_box)
        solo_toast_frames = 45
      else if (xkey == iachar('m')) then
        call euler3d_set_view(sim, mod(sim%view_mode, 3) + 1)
        select case (sim%view_mode)
        case (EULER3D_VIEW_DENSITY); solo_toast = 'view: 3D density'
        case (EULER3D_VIEW_MACH);    solo_toast = 'view: 3D Mach number'
        case default;                solo_toast = 'view: 3D Optical Schlieren'
        end select
        solo_toast_frames = 55
      else if (xkey == iachar('=')) then
        call euler3d_zoom(sim, 0.88_sp)
      else if (xkey == iachar('-') .or. xkey == iachar('_')) then
        call euler3d_zoom(sim, 1.14_sp)
      else if (xkey == KEY_LEFT) then
        sim%auto_orbit = .false.; call euler3d_orbit(sim, -0.14_sp, 0.0_sp)
      else if (xkey == KEY_RIGHT) then
        sim%auto_orbit = .false.; call euler3d_orbit(sim,  0.14_sp, 0.0_sp)
      else if (xkey == KEY_UP) then
        sim%auto_orbit = .false.; call euler3d_orbit(sim, 0.0_sp,  0.10_sp)
      else if (xkey == KEY_DOWN) then
        sim%auto_orbit = .false.; call euler3d_orbit(sim, 0.0_sp, -0.10_sp)
      end if
      if (m_hit) then
        sim%auto_orbit = .false.
        if (has_prev) call euler3d_orbit(sim, 3.2_sp * (m_gx - prev_gx), 2.2_sp * (m_gy - prev_gy))
        prev_gx = m_gx; prev_gy = m_gy; has_prev = .true.
      else
        has_prev = .false.
      end if
      if (pulse_req) call euler3d_pulse(sim)
      if (do_step) then
        do sub = 1, 2
          call euler3d_step_cfl(sim, dt_u)
          steps_done = steps_done + 1
        end do
      end if
      if (color_mode == MODE_PLAIN .or. len_trim(gif_path) > 0 .or. gfx_proto == GFX_BRAILLE .or. &
          contours_on .or. shade_on .or. lic_on) then
        call euler3d_render_scalar(sim, disp, w, h)
      end if
      if (do_apng) then
        if (is_headless) then
          call euler3d_render_rgb(sim, lut, display_prof, rgb_apng, apng_w, apng_h)
        else
          call euler3d_render_rgb(sim, r%plut, display_prof, rgb_apng, apng_w, apng_h)
        end if
        call apng_add_rgb_frame(aw, rgb_apng, ast)
        if (.not. status_is_ok(ast)) exit
      end if
      if (len_trim(gif_path) > 0) call record_gif_frame(disp, cur_tid, target_fps, tty)
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            call euler3d_diagnostics(sim, dg)
            select case (sim%view_mode)
            case (EULER3D_VIEW_DENSITY); v_lbl = 'Density   '
            case (EULER3D_VIEW_MACH);    v_lbl = 'Mach      '
            case default;                v_lbl = 'Schlieren '
            end select
            select case (sim%cut_axis)
            case (1); cut_lbl = 'X   '
            case (2); cut_lbl = 'Y   '
            case (3); cut_lbl = 'Z   '
            case default; cut_lbl = 'off '
            end select
            write(hud, '(a,i0,a,f4.2,a,a,a,a,a,i0,a)') &
                 ' 3D Euler ', n3d, '^3  Mmax=', dg%max_mach, ' ', trim(v_lbl), &
                 ' cut=', trim(cut_lbl), ' step=', steps_done, '  m:view x:slice b:box'
          end if
          if (gfx_proto == GFX_BRAILLE .or. contours_on .or. shade_on .or. lic_on) then
            call write_modern_frame(r, disp, output_unit, trim(p_title), &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          else
            call euler3d_render_rgb(sim, r%plut, display_prof, rgb_live, w, h)
            call write_modern_rgb_frame(r, rgb_live, output_unit, trim(p_title), &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          end if
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (allocated(rgb_live)) deallocate(rgb_live)
    if (allocated(rgb_apng)) deallocate(rgb_apng)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    if (len_trim(cap_path) > 0) then
      call palette_init(lut, cur_tid, rst)
      shot_w = min(1600, max(640, 4 * w))
      shot_h = min(1000, max(400, 4 * h))
      allocate(rgb_shot(3, shot_w, shot_h))
      call euler3d_render_rgb(sim, lut, display_prof, rgb_shot, shot_w, shot_h)
      call write_rgb_png(trim(cap_path), rgb_shot, shot_w, shot_h, rst, &
           description='swirltran 3D Euler HLLC ' // trim(p_title) // ' (Volumetric Schlieren)')
      deallocate(rgb_shot)
      if (.not. status_is_ok(rst)) then
        if (do_apng) call apng_finish(aw, fst)
        call euler3d_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (do_apng) then
      call apng_finish(aw, fst)
      if (.not. status_is_ok(ast) .or. .not. status_is_ok(fst)) then
        call euler3d_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') 'euler3d: APNG finalize error'; stop 1, quiet=.true.
      end if
      write(output_unit, '(a,i0,a,a)') 'saved animated PNG (', aw%frame_count, ' frames): ', trim(apng_out)
    end if
    call finish_scene_gif()
    if (len_trim(export_vtk_path) > 0) then
      allocate(ux_v(sim%nx, sim%ny, sim%nz), uy_v(sim%nx, sim%ny, sim%nz), uz_v(sim%nx, sim%ny, sim%nz))
      ux_v = sim%mx / max(1.0e-8_dp, sim%rho)
      uy_v = sim%my / max(1.0e-8_dp, sim%rho)
      uz_v = sim%mz / max(1.0e-8_dp, sim%rho)
      call vtk_write_volume_3d(trim(export_vtk_path), sim%vis, ux_v, uy_v, uz_v, &
           sim%nx, sim%ny, sim%nz, rst)
      deallocate(ux_v, uy_v, uz_v)
      if (.not. status_is_ok(rst)) then
        call euler3d_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved 3D VTK volume: ', trim(export_vtk_path)
    end if
    if (is_headless .or. print_stats) then
      call euler3d_diagnostics(sim, dg)
      srec%scenario = 'preset_' // trim(p_name)
      srec%advection = 'euler3d_muscl_hllc_rk2'
      srec%pressure = 'ideal_gas_gamma14'
      srec%nx = n3d; srec%ny = n3d; srec%steps = steps_done
      srec%max_div_sf = dg%max_mach
      srec%ke = dg%energy
      srec%enstrophy = dg%shock_radius
      srec%nu_phys = 0.0_dp
      srec%checksum = euler3d_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (ieee_is_finite(dg%energy) .and. dg%floor_repairs == 0 .and. dg%min_rho > 0.0_dp)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call euler3d_destroy(sim)
  end subroutine run_euler3d_preset

  !> Run Wave 79 2nd-order 3D Flux-CT MHD solver (swirltran mhd3d|fluxrope3d|mhdblast3d).
  subroutine run_mhd3d_preset(color_mode, w, h, target_fps, dur_sec, nframes_opt, &
       sync_on, hud_on, skip_alt, is_headless, print_stats, cap_path, p_name)
    integer, intent(in) :: color_mode, w, h, target_fps, dur_sec, nframes_opt
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats
    character(len=*), intent(in) :: cap_path, p_name
    type(mhd3d_t) :: sim
    type(mhd3d_diag_t) :: dg
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(run_summary_t) :: srec
    type(status_t) :: rst
    integer, allocatable :: rgb_live(:, :, :), rgb_shot(:, :, :)
    real(sp), allocatable :: bmag_v(:, :, :)
    real(dp), allocatable :: bx_v(:, :, :), by_v(:, :, :), bz_v(:, :, :)
    character(len=200) :: hud
    integer :: f, nframes, n3d, shot_w, shot_h, steps_done, i, j, k, plain_stride
    integer(i64) :: c_rate, c_run0, c_run1
    real(dp) :: dt_u, yaw_d
    logical :: cur_hud

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    if ((is_headless .or. len_trim(cap_path) > 0) .and. nframes_opt <= 0 .and. (.not. seconds_set)) then
      nframes = 20
    end if
    cur_hud = hud_on; steps_done = 0
    if (w <= 80) then
      n3d = 16
    else if (w >= 240) then
      n3d = 32
    else
      n3d = 24
    end if

    call mhd3d_init(sim, n3d, n3d, n3d, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    if (trim(p_name) == 'mhdblast3d') then
      call mhd3d_init_blast(sim)
    else
      call mhd3d_init_fluxrope(sim, eta=0.015_dp)
    end if

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, THEME_ICE, rst, &
           use_sync=sync_on, hysteresis=hysteresis, decay_lambda=decay_lambda, &
           quant_step=quant_step, display_profile=display_prof)
      if (.not. status_is_ok(rst)) then
        call mhd3d_destroy(sim)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
      allocate(rgb_live(3, w, h))
    end if

    call system_clock(c_run0, c_rate)
    plain_stride = max(1, nframes / 8)
    do f = 1, nframes
      dt_u = mhd3d_suggest_dt(sim, 0.32_dp)
      call mhd3d_step(sim, dt_u, .true.)
      steps_done = steps_done + 1
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. f == nframes .or. mod(f, plain_stride) == 0) then
            call mhd3d_diagnostics(sim, dg)
            write(output_unit, '(a,i0,a,es10.3,a,es10.3,a,es10.3)') &
                 'mhd3d step ', steps_done, ' Emag=', dg%magnetic, &
                 ' max|J|=', dg%max_abs_j, ' div_rel=', dg%max_div_b_rel
          end if
        else
          yaw_d = 28.0_dp + 1.5_dp * real(f - 1, dp)
          call mhd3d_render_rgb(sim, rgb_live, w, h, yaw_deg=yaw_d, pitch_deg=22.0_dp, cutaway_in=.true.)
          call mhd3d_diagnostics(sim, dg)
          write(hud, '(a,a,a,i0,a,i0,a,es9.2,a,es9.2)') &
               'MHD3D MUSCL-CT [', trim(p_name), '] ', n3d, '^3  step=', steps_done, &
               '  divB=', dg%max_div_b_rel, '  max|J|=', dg%max_abs_j
          call write_modern_rgb_frame(r, rgb_live, output_unit, '3D FLUX-CT MHD', &
               trim(hud), THEME_ICE, cur_hud, .false., .false., rst)
        end if
      end if
    end do
    call system_clock(c_run1)

    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
      if (allocated(rgb_live)) deallocate(rgb_live)
    end if

    if (len_trim(cap_path) > 0) then
      shot_w = min(1440, max(720, 4 * w))
      shot_h = min(900, max(450, 4 * h))
      allocate(rgb_shot(3, shot_w, shot_h))
      call mhd3d_render_rgb(sim, rgb_shot, shot_w, shot_h, yaw_deg=34.0_dp, pitch_deg=24.0_dp, cutaway_in=.true.)
      call write_rgb_png(trim(cap_path), rgb_shot, shot_w, shot_h, rst, &
           description='swirltran 3D Flux-CT MHD (2nd-order MUSCL-CT)')
      deallocate(rgb_shot)
      if (.not. status_is_ok(rst)) then
        call mhd3d_destroy(sim)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if

    if (len_trim(export_vtk_path) > 0) then
      allocate(bmag_v(n3d, n3d, n3d), bx_v(n3d, n3d, n3d), by_v(n3d, n3d, n3d), bz_v(n3d, n3d, n3d))
      do k = 1, n3d
        do j = 1, n3d
          do i = 1, n3d
            bx_v(i, j, k) = sim%u(6, i, j, k)
            by_v(i, j, k) = sim%u(7, i, j, k)
            bz_v(i, j, k) = sim%u(8, i, j, k)
            bmag_v(i, j, k) = real(sqrt(bx_v(i,j,k)**2 + by_v(i,j,k)**2 + bz_v(i,j,k)**2), sp)
          end do
        end do
      end do
      call vtk_write_volume_3d(trim(export_vtk_path), bmag_v, bx_v, by_v, bz_v, n3d, n3d, n3d, rst)
      deallocate(bmag_v, bx_v, by_v, bz_v)
      if (.not. status_is_ok(rst)) then
        call mhd3d_destroy(sim)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved 3D VTK volume: ', trim(export_vtk_path)
    end if

    if (is_headless .or. print_stats) then
      call mhd3d_diagnostics(sim, dg)
      srec%scenario = 'preset_' // trim(p_name)
      srec%advection = 'mhd3d_muscl_hlle_ct_rk2'
      srec%pressure = 'flux_ct_divB_0'
      srec%nx = n3d; srec%ny = n3d; srec%steps = steps_done
      srec%max_div_sf = dg%max_div_b_rel
      srec%ke = dg%total_energy
      srec%enstrophy = dg%max_abs_j
      srec%nu_phys = sim%eta
      srec%checksum = int(steps_done, i64)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (ieee_is_finite(dg%total_energy) .and. dg%max_div_b_rel < 1.0e-13_dp .and. dg%min_rho > 0.0_dp)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    call mhd3d_destroy(sim)
  end subroutine run_mhd3d_preset

  !> Run Wave 13 Fujiwhara twin-cyclone merger preset (--preset fujiwhara).
  subroutine run_fujiwhara_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path

    type(vort_sim_t) :: sim
    type(activity_tracker_t) :: tr
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done, m_btn, fuji_cyc
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, circ, ke_v, enst_v, sep_next
    real(sp) :: m_gx, m_gy
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next, exhausted

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    fuji_cyc = 0
    sep_next = 2.5_dp
    call activity_reset(tr)
    call vort_init(sim, w, h, 6.283185307179586_dp, 0.0_dp, 1.5e-3_dp, 0.0_dp, 0.015_dp, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call vort_init_fujiwhara_preset(sim, sep_ratio=2.5_dp, amp_in=10.0_dp)
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call vort_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, w_grid=w, h_grid=h, &
           mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, mouse_btn=m_btn)
      if (quit_now) exit
      if (m_hit) call vort_stir(sim, m_gx, m_gy, merge(-1.0_sp, 1.0_sp, iand(m_btn, 3) == 2))
      if (pulse_req) call vort_inject_pulse(sim)
      if (do_step) then
        call vort_step(sim)
        steps_done = steps_done + 1
        if (continuous_vis .and. mod(steps_done, 8) == 0) then
          call vort_invariants(sim, circ, ke_v, enst_v)
          call activity_update(tr, enst_v, min_frames=36, quiet_frac=0.30_dp, &
               quiet_hold=6, done_hint=.false., exhausted=exhausted)
          if (exhausted) then
            fuji_cyc = fuji_cyc + 1
            sep_next = 2.3_dp + 0.2_dp * real(mod(fuji_cyc, 3), dp)
            call vort_init_fujiwhara_preset(sim, sep_ratio=sep_next, amp_in=10.0_dp)
            call renderer_clear_persist(r)
            call activity_reset(tr)
          end if
        end if
      end if
      call vort_display_field(sim, disp, signed_mode=(cur_tid == THEME_ANOMALY))
      call record_scene_frame(movie, disp, cur_tid, target_fps, tty)
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            call vort_invariants(sim, circ, ke_v, enst_v)
            write(hud, '(a,f3.1,a,f6.3,a,f6.2,a,i0)') &
                 ' fujiwhara d/R0=', sep_next, ' KE=', ke_v, ' Z=', enst_v, ' step=', steps_done
          end if
          call write_modern_frame(r, disp, output_unit, 'VI. Fujiwhara Merger', &
               trim(hud), cur_tid, cur_hud, paused, .false., rst)
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        call vort_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (is_headless .or. print_stats) then
      call vort_invariants(sim, circ, ke_v, enst_v)
      srec%scenario = 'preset_fujiwhara'
      srec%advection = 'arakawa_rk4'
      srec%pressure = 'spectral_dft'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = 0.0_dp
      srec%ke = ke_v
      srec%enstrophy = enst_v
      srec%nu_phys = sim%nu
      srec%checksum = vort_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (ke_v >= 0.0_dp)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call vort_destroy(sim)
  end subroutine run_fujiwhara_preset

  !> Run Wave 19 wind-driven ocean double-gyre & western boundary current (--preset gyre)
  !> with live SGR 1006 eddy stirring, views (m), Lagrangian drifters (o), and APNG export.
  subroutine run_gyre_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, beta_in, beta_explicit, sync_on, hud_on, skip_alt, is_headless, &
       print_stats, live_keys, hyst, decay, cap_path, apng_out, part_init)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    real(dp), intent(in) :: beta_in
    logical, intent(in) :: beta_explicit, sync_on, hud_on, skip_alt, is_headless
    logical, intent(in) :: print_stats, live_keys, part_init
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, apng_out

    type(gyre_sim_t) :: sim
    type(gyre_diag_t) :: dg
    type(particle_cloud_t) :: pc
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(tty_event_t) :: ev
    type(apng_writer_t) :: aw
    type(status_t) :: rst, tty_st, ast, fst
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done, view_mode, key_code, ev_i
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, beta_use, h_gyre, dt_gyre, nu_gyre
    real(sp) :: gx, gy
    logical :: paused, do_step, cur_hud, quit_now, got_key, show_part, do_apng

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    beta_use = merge(beta_in, 18.0_dp, beta_explicit)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    view_mode = GYRE_VIEW_JET
    show_part = part_init
    do_apng = (len_trim(apng_out) > 0)
    ast = status_ok()

    h_gyre = 3.14159265358979323846_dp / real(h + 1, dp)
    nu_gyre = 2.0e-3_dp
    ! Enforce RK4 advective (CFL), diffusive (8*nu*dt/h^2 <= 2), and Rossby wave stability.
    dt_gyre = min(0.005_dp, 0.12_dp * h_gyre, 0.25_dp * h_gyre * h_gyre / nu_gyre, &
                  1.5_dp / max(1.0_dp, abs(beta_use) * 0.5_dp * real(w + 1, dp) / real(h + 1, dp)))
    call gyre_init(sim, w, h, 3.14159265358979323846_dp, beta_use, 0.18_dp, &
         nu_gyre, 11.0_dp, dt_gyre, rst, forcing_kind=GYRE_FORCING_DOUBLE, nonlinear=.true.)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call gyre_init_double_gyre(sim)
    call particles_init(pc, 220, w, h, 99_i64, max_age=180)
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call particles_destroy(pc); call gyre_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if
    if (do_apng) then
      call apng_begin(aw, trim(apng_out), w, h, 2, min(30, target_fps), ast)
      if (.not. status_is_ok(ast)) then
        if (.not. is_headless) then
          call tty_restore(tty, output_unit); call renderer_destroy(r)
        end if
        call particles_destroy(pc); call gyre_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      got_key = .false.; key_code = 0
      if (live_keys .and. (.not. is_headless) .and. tty%raw_active) then
        do ev_i = 1, 32
          call tty_poll_event(tty, ev)
          if (ev%kind == EV_KEY) then
            got_key = .true.; key_code = ev%key_code
            if (key_code == iachar('q') .or. key_code == 3) exit
          else if (ev%kind == EV_MOUSE) then
            if (ev%mouse_press .and. iand(ev%mouse_btn, 64) == 0 .and. &
                iand(ev%mouse_btn, 3) /= 3) then
              gx = real(ev%mouse_col - 1, sp) / real(max(1, w - 1), sp)
              gy = real(2 * (ev%mouse_row - 1), sp) / real(max(1, h - 1), sp)
              call gyre_stir(sim, gx, gy, merge(-1.0_sp, 1.0_sp, iand(ev%mouse_btn, 3) == 2))
            end if
          else
            exit
          end if
        end do
      end if
      do_step = .not. paused
      if (got_key) then
        key_code = normalize_key_lower(key_code)
        if (key_code == iachar('q') .or. key_code == 3 .or. key_code == 27) then
          quit_now = .true.
        else if (key_code == iachar('p')) then
          paused = .not. paused; do_step = .not. paused
        else if (key_code == iachar('.')) then
          do_step = .true.
        else if (key_code == iachar('m')) then
          view_mode = mod(view_mode, GYRE_VIEW_PSI) + 1
        else if (key_code == iachar('o')) then
          show_part = .not. show_part
        else if (key_code == iachar('h') .or. key_code == iachar('?')) then
          cur_hud = .not. cur_hud
        else if (key_code == iachar('v') .or. key_code == iachar('+')) then
          call gyre_inject_eddy(sim)
        else if (key_code == iachar('t') .and. (.not. is_headless)) then
          cur_tid = mod(cur_tid, NUM_THEMES) + 1
          call apply_live_theme_decay(r, cur_tid, target_fps)
        else if (key_code == iachar('d') .and. (.not. is_headless)) then
          call apply_live_display_optics(r, target_fps, cur_tid)
        end if
      end if
      if (quit_now) exit

      if (do_step) then
        call gyre_step(sim)
        call gyre_step(sim)
        if (show_part) call particles_step_psi(pc, sim%psi, w, h, sim%h, 2.0_dp * sim%dt, periodic=.false.)
        steps_done = steps_done + 2
      end if
      call gyre_display_field(sim, disp, view_mode, signed_mode=(cur_tid == THEME_ANOMALY))
      if (show_part) call particles_splat(pc, disp, w, h, flip_y=.true., gain=0.30_sp)
      if (do_apng) then
        call apng_add_field_frame(aw, disp, cur_tid, ast, display_profile=display_prof)
        if (.not. status_is_ok(ast)) exit
      end if
      call record_gif_frame(disp, cur_tid, target_fps, tty)

      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            call gyre_diagnostics(sim, dg)
            write(hud, '(a,a,a,f5.1,a,f5.2,a,i0)') &
                 ' gyre [', trim(gyre_view_name(view_mode)), '] beta=', beta_use, &
                 ' W/E=', dg%west_east_ratio, ' step=', steps_done
          end if
          call write_modern_frame(r, disp, output_unit, 'IX. Gulf Stream Gyre', &
               trim(hud), cur_tid, cur_hud, paused, show_part, rst)
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        if (do_apng) call apng_finish(aw, ast)
        call particles_destroy(pc); call gyre_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (do_apng) then
      call apng_finish(aw, fst)
      if (.not. status_is_ok(ast)) then
        call particles_destroy(pc); call gyre_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
      if (.not. status_is_ok(fst)) then
        call particles_destroy(pc); call gyre_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(fst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,i0,a,a)') 'saved animated PNG (', aw%frame_count, ' frames): ', trim(apng_out)
    end if
    call finish_scene_gif()
    if (is_headless .or. print_stats) then
      call gyre_diagnostics(sim, dg)
      srec%scenario = 'preset_gyre'
      srec%advection = 'arakawa_rk4'
      srec%pressure = 'dst1_exact'
      srec%nx = w; srec%ny = h; srec%steps = sim%step_count
      srec%max_div_sf = 0.0_dp
      srec%ke = dg%ke; srec%enstrophy = dg%enstrophy
      srec%nu_phys = sim%nu; srec%checksum = gyre_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (dg%ke > 0.0_dp .and. dg%west_east_ratio > 1.0_dp)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call particles_destroy(pc)
    call gyre_destroy(sim)
  end subroutine run_gyre_preset

  !> Run Wave 22 Jupiter banded zonal jets & Great Red Spot preset (--preset jupiter).
  subroutine run_jupiter_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, beta_in, beta_explicit, sync_on, hud_on, skip_alt, is_headless, &
       print_stats, live_keys, hyst, decay, cap_path, apng_out, part_init)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    real(dp), intent(in) :: beta_in
    logical, intent(in) :: beta_explicit, sync_on, hud_on, skip_alt, is_headless
    logical, intent(in) :: print_stats, live_keys, part_init
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, apng_out

    type(jupiter_sim_t) :: sim
    type(jupiter_diag_t) :: dg
    type(particle_cloud_t) :: pc
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(tty_event_t) :: ev
    type(apng_writer_t) :: aw
    type(status_t) :: rst, tty_st, ast, fst
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done, key_code, ev_i
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, beta_use, h_j, dt_j, nu4_j
    real(sp) :: gx, gy
    logical :: paused, do_step, cur_hud, quit_now, got_key, show_part, do_apng

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    show_part = part_init
    do_apng = (len_trim(apng_out) > 0)
    steps_done = 0
    beta_use = merge(beta_in, 28.0_dp, beta_explicit)
    ast = status_ok()

    h_j = 6.283185307179586_dp / real(h, dp)
    dt_j = min(0.005_dp, 0.30_dp * h_j / 5.0_dp, &
               1.5_dp / max(1.0_dp, abs(beta_use) * real(w, dp) / real(h, dp)))
    nu4_j = 0.9375_dp * h_j**4
    call jupiter_init(sim, w, h, 6.283185307179586_dp, beta_use, 0.0_dp, nu4_j, dt_j, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call jupiter_init_great_red_spot(sim, 42_i64)
    call particles_init(pc, 180, w, h, 99_i64, max_age=200)
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call particles_destroy(pc); call jupiter_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if
    if (do_apng) then
      call apng_begin(aw, trim(apng_out), w, h, 2, min(30, target_fps), ast)
      if (.not. status_is_ok(ast)) then
        if (.not. is_headless) then
          call tty_restore(tty, output_unit); call renderer_destroy(r)
        end if
        call particles_destroy(pc); call jupiter_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      got_key = .false.; key_code = 0
      if (live_keys .and. (.not. is_headless) .and. tty%raw_active) then
        do ev_i = 1, 32
          call tty_poll_event(tty, ev)
          if (ev%kind == EV_KEY) then
            got_key = .true.; key_code = ev%key_code
            if (key_code == iachar('q') .or. key_code == 3) exit
          else if (ev%kind == EV_MOUSE) then
            if (ev%mouse_press .and. iand(ev%mouse_btn, 64) == 0 .and. &
                iand(ev%mouse_btn, 3) /= 3) then
              gx = real(ev%mouse_col - 1, sp) / real(max(1, w - 1), sp)
              gy = real(2 * (ev%mouse_row - 1), sp) / real(max(1, h - 1), sp)
              call jupiter_stir(sim, gx, gy, merge(-1.0_sp, 1.0_sp, iand(ev%mouse_btn, 3) == 2))
            end if
          else
            exit
          end if
        end do
      end if
      do_step = .not. paused
      if (got_key) then
        key_code = normalize_key_lower(key_code)
        if (key_code == iachar('q') .or. key_code == 3 .or. key_code == 27) then
          quit_now = .true.
        else if (key_code == iachar('p')) then
          paused = .not. paused; do_step = .not. paused
        else if (key_code == iachar('.')) then
          do_step = .true.
        else if (key_code == iachar('o')) then
          show_part = .not. show_part
        else if (key_code == iachar('h') .or. key_code == iachar('?')) then
          cur_hud = .not. cur_hud
        else if (key_code == iachar('v') .or. key_code == iachar('+')) then
          call jupiter_inject_storm(sim)
        else if (key_code == iachar('t') .and. (.not. is_headless)) then
          cur_tid = mod(cur_tid, NUM_THEMES) + 1
          call apply_live_theme_decay(r, cur_tid, target_fps)
        else if (key_code == iachar('d') .and. (.not. is_headless)) then
          call apply_live_display_optics(r, target_fps, cur_tid)
        end if
      end if
      if (quit_now) exit

      if (do_step) then
        call jupiter_step(sim)
        call jupiter_step(sim)
        if (show_part) call particles_step_psi(pc, sim%psi, w, h, sim%h, 2.0_dp * sim%dt, periodic=.true.)
        steps_done = steps_done + 2
      end if
      call jupiter_display_field(sim, disp, signed_mode=(cur_tid == THEME_ANOMALY))
      if (show_part) call particles_splat(pc, disp, w, h, flip_y=.true., gain=0.22_sp)
      if (do_apng) then
        call apng_add_field_frame(aw, disp, cur_tid, ast, display_profile=display_prof)
        if (.not. status_is_ok(ast)) exit
      end if
      call record_gif_frame(disp, cur_tid, target_fps, tty)

      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            call jupiter_diagnostics(sim, dg)
            write(hud, '(a,f7.1,a,f5.1,a,f5.2,a,i0)') &
                 ' jupiter beta=', beta_use, ' zonal=', 100.0_dp * dg%zonal_frac, &
                 '% k_beta=', dg%k_rhines, ' step=', steps_done
          end if
          call write_modern_frame(r, disp, output_unit, 'X. Jupiter Zonal Jets', &
               trim(hud), cur_tid, cur_hud, paused, show_part, rst)
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        if (do_apng) call apng_finish(aw, fst)
        call particles_destroy(pc); call jupiter_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (do_apng) then
      call apng_finish(aw, fst)
      if (.not. status_is_ok(ast)) then
        call particles_destroy(pc); call jupiter_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
      end if
      if (.not. status_is_ok(fst)) then
        call particles_destroy(pc); call jupiter_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(fst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,i0,a,a)') 'saved animated PNG (', aw%frame_count, ' frames): ', trim(apng_out)
    end if
    call finish_scene_gif()
    if (is_headless .or. print_stats) then
      call jupiter_diagnostics(sim, dg)
      srec%scenario = 'preset_jupiter'
      srec%advection = 'arakawa_rk4'
      srec%pressure = 'dft_biharm'
      srec%nx = w; srec%ny = h; srec%steps = sim%step_count
      srec%max_div_sf = 0.0_dp
      srec%ke = dg%ke_total; srec%enstrophy = dg%enstrophy
      srec%nu_phys = sim%nu4; srec%checksum = jupiter_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = .false.
      if (all(ieee_is_finite(sim%zeta)) .and. ieee_is_finite(dg%ke_total)) then
        srec%passed = (dg%ke_total > 0.0_dp)
      end if
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call particles_destroy(pc)
    call jupiter_destroy(sim)
  end subroutine run_jupiter_preset

  !> Run Wave 14/16/18 rotating shallow-water or variable-bathymetry tsunami preset.
  subroutine run_swe_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path, is_tsunami, terr_path)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys, is_tsunami
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, terr_path

    type(swe_sim_t) :: sim
    type(asc_grid_t) :: ag
    type(swe_diag_t) :: dg
    type(activity_tracker_t) :: tr
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    real(dp), allocatable :: b_terr(:, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done, m_btn
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, dx_swe, dt_swe
    real(sp) :: m_gx, m_gy
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next, exhausted

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    call activity_reset(tr)
    ! Enforce gravity-wave CFL (sqrt(g*1.5*h0)*dt/dx <= 0.45) for arbitrary grid sizes.
    dx_swe = 6.283185307179586_dp / real(h, dp)
    dt_swe = min(0.008_dp, 0.45_dp * dx_swe / sqrt(9.81_dp * 1.5_dp))
    if (is_tsunami) then
      call swe_init(sim, w, h, 6.283185307179586_dp, 1.0_dp, 9.81_dp, 0.8_dp, 3.0e-4_dp, dt_swe, rst)
    else
      call swe_init(sim, w, h, 6.283185307179586_dp, 1.0_dp, 9.81_dp, 2.0_dp, 4.0e-4_dp, dt_swe, rst)
    end if
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    if (len_trim(terr_path) > 0) then
      call asc_read_grid(trim(terr_path), ag, rst, examples)
      if (.not. status_is_ok(rst)) then
        call swe_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      allocate(b_terr(w, h))
      call asc_to_bathymetry(ag, w, h, sim%h0, b_terr)
      call swe_init_terrain_tsunami(sim, b_terr)
      deallocate(b_terr)
      call asc_destroy(ag)
    else if (is_tsunami) then
      call swe_init_tsunami_preset(sim)
    else
      call swe_init_preset(sim)
    end if
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call swe_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, w_grid=w, h_grid=h, &
           mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, mouse_btn=m_btn)
      if (quit_now) exit
      if (m_hit) call swe_stir(sim, m_gx, m_gy, merge(-1.0_sp, 1.0_sp, iand(m_btn, 3) == 2))
      if (pulse_req) call swe_inject_drop(sim)
      if (do_step) then
        call swe_step(sim)
        steps_done = steps_done + 1
        if (continuous_vis .and. mod(steps_done, 8) == 0) then
          dg = swe_diagnostics(sim)
          call activity_update(tr, dg%ke, min_frames=30, quiet_frac=0.22_dp, &
               quiet_hold=6, done_hint=.false., exhausted=exhausted)
          if (exhausted) then
            call swe_inject_drop(sim)
            call activity_reset(tr)
          end if
        end if
      end if
      call swe_display_field(sim, disp, signed_mode=(cur_tid == THEME_ANOMALY))
      call record_scene_frame(movie, disp, cur_tid, target_fps, tty)
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            dg = swe_diagnostics(sim)
            write(hud, '(a,a,a,f4.1,a,f6.3,a,f6.3,a,i0)') &
                 ' ', trim(merge('tsunami      ', 'shallow-water', is_tsunami)), &
                 ' f=', sim%f_cor, ' eta_max=', dg%max_eta, ' KE=', dg%ke, ' step=', steps_done
          end if
          call write_modern_frame(r, disp, output_unit, &
               trim(merge('XI. Tsunami Shoaling     ', 'XI. Rotating ShallowWater', is_tsunami)), &
               trim(hud), cur_tid, cur_hud, paused, .false., rst)
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        call swe_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (is_headless .or. print_stats) then
      dg = swe_diagnostics(sim)
      srec%scenario = merge('preset_tsunami      ', 'preset_shallow_water', is_tsunami)
      srec%advection = 'sadourny_cgrid'
      srec%pressure = 'rk4_explicit'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = 0.0_dp
      srec%ke = dg%ke
      srec%enstrophy = 0.0_dp
      srec%nu_phys = sim%nu
      srec%checksum = swe_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      if (.not. json_out) then
        write(output_unit, '(a,es12.5,a,es12.5)') 'SWE mass=', dg%mass, ' geostrophic_residual=', dg%geo_imbalance
        write(output_unit, '(a,es12.5,a,i0,a,es12.5)') 'SWE last_min_raw=', dg%floor%min_raw, &
             ' last_clipped=', dg%floor%cells, ' floor_volume_total=', dg%floor%total_volume
      end if
      srec%passed = (dg%energy > 0.0_dp .and. minval(sim%h) > 0.0_dp .and. dg%floor%total_volume <= 0.0_dp)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call swe_destroy(sim)
  end subroutine run_swe_preset

  !> Run Wave 35 Audusse (2004) well-balanced wetting/drying coastal tsunami run-up preset.
  subroutine run_runup_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path, terr_path)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, terr_path

    type(shore_sim_t) :: sim
    type(asc_grid_t) :: ag
    type(shore_diag_t) :: dg
    type(activity_tracker_t) :: tr
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :), elev_sp(:, :)
    real(dp), allocatable :: b_terr(:, :)
    integer, allocatable :: rgb_live(:, :, :), rgb_shot(:, :, :)
    character(len=160) :: hud
    integer :: nframes, f, plain_stride, cur_tid, steps_done, m_btn, shot_w, shot_h
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, dt_frame
    real(sp) :: m_gx, m_gy
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next, exhausted

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    call activity_reset(tr)

    call shore_init(sim, w, h, 10.0_dp, 9.81_dp, 0.015_dp, SHORE_BC_WALL, SHORE_BC_WALL, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    if (len_trim(terr_path) > 0) then
      call asc_read_grid(trim(terr_path), ag, rst, examples)
      if (.not. status_is_ok(rst)) then
        call shore_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      allocate(b_terr(w, h), elev_sp(w, h))
      block
        real(dp) :: t_vmin, t_vmax
        call asc_resample_bilinear(ag, w, h, b_terr, t_vmin, t_vmax)
      end block
      elev_sp = real(b_terr, sp)
      call shore_init_terrain(sim, elev_sp, nodata=ag%nodata, preserve_sea_level=.true.)
      deallocate(b_terr, elev_sp)
      call asc_destroy(ag)
    else
      call shore_init_coastal_preset(sim)
    end if
    allocate(disp(w, h))
    disp = 0.0_sp
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) allocate(rgb_live(3, w, h))
    dt_frame = 0.045_dp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call shore_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, w_grid=w, h_grid=h, &
           mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, mouse_btn=m_btn)
      if (quit_now) exit
      if (m_hit) call shore_stir(sim, m_gx, m_gy, merge(1.4_sp, 1.0_sp, iand(m_btn, 3) == 2))
      if (pulse_req) call shore_inject_wave(sim)
      if (do_step) then
        call shore_step(sim, dt_frame)
        steps_done = steps_done + 1
        if (continuous_vis .and. mod(steps_done, 10) == 0) then
          call shore_diagnostics(sim, dg)
          call activity_update(tr, dg%ke, min_frames=30, quiet_frac=0.18_dp, &
               quiet_hold=6, done_hint=.false., exhausted=exhausted)
          if (exhausted) then
            call shore_inject_wave(sim)
            call activity_reset(tr)
          end if
        end if
      end if
      if (color_mode == MODE_PLAIN .or. len_trim(apng_path) > 0 .or. len_trim(gif_path) > 0 .or. &
          gfx_proto == GFX_BRAILLE .or. contours_on .or. shade_on .or. lic_on) then
        call shore_display_field(sim, disp)
      end if
      if (len_trim(apng_path) > 0 .or. len_trim(gif_path) > 0) then
        call record_scene_frame(movie, disp, cur_tid, target_fps, tty)
      end if
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            call shore_diagnostics(sim, dg)
            write(hud, '(a,i0,a,f5.3,a,f6.3,a,i0)') &
                 ' runup flood=', dg%inundated_cells, ' max_z=', sim%max_runup_ever, &
                 ' KE=', dg%ke, ' step=', steps_done
          end if
          if (gfx_proto == GFX_BRAILLE .or. contours_on .or. shade_on .or. lic_on) then
            call write_modern_frame(r, disp, output_unit, 'Coastal Tsunami Run-Up', &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          else
            call shore_render_rgb(sim, display_prof, rgb_live, w, h)
            call write_modern_rgb_frame(r, rgb_live, output_unit, 'Coastal Tsunami Run-Up', &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          end if
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (allocated(rgb_live)) deallocate(rgb_live)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      shot_w = min(1600, max(640, 4 * w))
      shot_h = min(1000, max(400, 4 * h))
      allocate(rgb_shot(3, shot_w, shot_h))
      call shore_render_rgb(sim, display_prof, rgb_shot, shot_w, shot_h)
      call write_rgb_png(trim(cap_path), rgb_shot, shot_w, shot_h, rst, &
           description='swirltran Coastal Tsunami Run-Up (Audusse HR Well-Balanced Shallow Water)')
      deallocate(rgb_shot)
      if (.not. status_is_ok(rst)) then
        call shore_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (is_headless .or. print_stats) then
      call shore_diagnostics(sim, dg)
      srec%scenario = 'preset_runup'
      srec%advection = 'audusse_hr_hll'
      srec%pressure = 'ssprk2_cfl'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = 0.0_dp
      srec%ke = dg%ke
      srec%enstrophy = 0.0_dp
      srec%nu_phys = sim%manning_n
      srec%checksum = shore_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      if (.not. json_out) then
        write(output_unit, '(a,es12.5,a,i0,a,i0,a,f6.4,a,i0)') &
             'RUNUP mass=', dg%mass, ' wet=', dg%wet_cells, ' flooded=', dg%inundated_cells, &
             ' peak_runup_z=', sim%max_runup_ever, ' floor_repairs=', dg%floor_repairs
      end if
      srec%passed = (dg%min_h >= 0.0_dp .and. dg%floor_repairs == 0 .and. dg%wet_cells > 0)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call shore_destroy(sim)
  end subroutine run_runup_preset

  !> Run Wave 40 2D Compressible Euler Shock-Capturing Gas Dynamics + Optical Schlieren preset.
  subroutine run_euler_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path, p_tok)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, p_tok

    type(euler_sim_t) :: sim
    type(euler_diag_t) :: dg
    type(palette_lut_t) :: lut
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    integer, allocatable :: rgb_live(:, :, :), rgb_shot(:, :, :)
    character(len=160) :: hud
    character(len=24) :: plabel
    integer :: nframes, f, plain_stride, cur_tid, steps_done, m_btn, pid, shot_w, shot_h
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, dt_frame, lx_dom, ly_dom
    real(sp) :: m_gx, m_gy
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    pid = euler_preset_from_name(trim(p_tok))
    plabel = euler_preset_name(pid)
    lx_dom = merge(10.0_dp, 2.0_dp, pid == EULER_PRESET_SHU_OSHER)
    ly_dom = max(0.5_dp, lx_dom * real(h, dp) / real(max(1, w), dp))

    call euler_init(sim, w, h, lx_dom, ly_dom, 1.4_dp, EULER_BC_SUPERSONIC_IN, EULER_BC_WALL, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    if (euler_order_set) then
      call euler_set_order(sim, euler_order)
    else if (pid == EULER_PRESET_SHU_OSHER) then
      call euler_set_order(sim, 5)
    end if
    call euler_init_preset(sim, pid)
    sim%view_mode = EULER_VIEW_SCHLIEREN
    allocate(disp(w, h))
    disp = 0.0_sp
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) allocate(rgb_live(3, w, h))
    dt_frame = 0.025_dp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call euler_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, &
           w_grid=w, h_grid=h, mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, &
           mouse_btn=m_btn, view_next=v_next)
      if (quit_now) exit
      if (v_next) then
        sim%view_mode = mod(sim%view_mode, EULER_VIEW_PRESSURE) + 1
        select case (sim%view_mode)
        case (EULER_VIEW_SCHLIEREN); solo_toast = 'euler view: Schlieren'
        case (EULER_VIEW_DENSITY);   solo_toast = 'euler view: Density'
        case (EULER_VIEW_MACH);      solo_toast = 'euler view: Mach'
        case default;                solo_toast = 'euler view: Pressure'
        end select
        solo_toast_frames = 45
      end if
      if (m_hit) call euler_stir(sim, m_gx, m_gy, merge(1.5_sp, 1.0_sp, iand(m_btn, 3) == 2))
      if (pulse_req) call euler_pulse(sim)
      if (do_step) then
        call euler_step(sim, dt_frame)
        steps_done = steps_done + 1
      end if
      if (color_mode == MODE_PLAIN .or. len_trim(apng_path) > 0 .or. len_trim(gif_path) > 0 .or. &
          gfx_proto == GFX_BRAILLE .or. contours_on .or. shade_on .or. lic_on) then
        call euler_display_field(sim, disp)
      end if
      if (len_trim(apng_path) > 0 .or. len_trim(gif_path) > 0) then
        call record_scene_frame(movie, disp, cur_tid, target_fps, tty)
      end if
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            call euler_diagnostics(sim, dg)
            write(hud, '(a,a,a,f4.2,a,f5.2,a,f5.2)') &
                 ' ', trim(plabel), ' maxM=', dg%max_mach, &
                 ' rho=', dg%max_rho, ' t=', sim%sim_time
          end if
          if (gfx_proto == GFX_BRAILLE .or. contours_on .or. shade_on .or. lic_on) then
            if (lic_on) then
              block
                real(sp) :: u_eu(w, h), v_eu(w, h)
                integer :: lj
                do lj = 1, h
                  u_eu(:, h - lj + 1) =  real(sim%mx(:, lj) / max(1.0e-12_dp, sim%rho(:, lj)), sp)
                  v_eu(:, h - lj + 1) = -real(sim%my(:, lj) / max(1.0e-12_dp, sim%rho(:, lj)), sp)
                end do
                call write_modern_frame(r, disp, output_unit, trim(plabel), &
                     trim(hud), cur_tid, cur_hud, paused, .false., rst, u_fld=u_eu, v_fld=v_eu)
              end block
            else
              call write_modern_frame(r, disp, output_unit, trim(plabel), &
                   trim(hud), cur_tid, cur_hud, paused, .false., rst)
            end if
          else
            call euler_render_rgb(sim, r%plut, display_prof, rgb_live, w, h)
            call write_modern_rgb_frame(r, rgb_live, output_unit, trim(plabel), &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          end if
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (allocated(rgb_live)) deallocate(rgb_live)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call palette_init(lut, cur_tid, rst)
      shot_w = min(1600, max(640, 4 * w))
      shot_h = min(1000, max(320, 4 * h))
      allocate(rgb_shot(3, shot_w, shot_h))
      call euler_render_rgb(sim, lut, display_prof, rgb_shot, shot_w, shot_h)
      call write_rgb_png(trim(cap_path), rgb_shot, shot_w, shot_h, rst, &
           description='swirltran 2D Compressible Euler ' // trim(plabel) // ' (HLLC-MUSCL Optical Schlieren)')
      deallocate(rgb_shot)
      if (.not. status_is_ok(rst)) then
        call euler_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (is_headless .or. print_stats) then
      call euler_diagnostics(sim, dg)
      srec%scenario = 'preset_euler'
      if (sim%recon_kind == EULER_RECON_WENO5Z) then
        srec%advection = 'weno5z_glf'
        srec%pressure = 'ssprk3_cfl'
      else
        srec%advection = 'muscl_hllc'
        srec%pressure = 'ssprk2_cfl'
      end if
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = 0.0_dp
      srec%ke = dg%energy
      srec%enstrophy = dg%max_mach
      srec%nu_phys = sim%gamma
      srec%checksum = euler_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      if (.not. json_out) then
        write(output_unit, '(a,a,a,es12.5,a,es12.5,a,f5.2,a,f5.2,a,i0)') &
             'EULER ', trim(plabel), ' mass=', dg%mass, ' E=', dg%energy, &
             ' maxM=', dg%max_mach, ' max_rho=', dg%max_rho, ' repairs=', dg%floor_repairs
      end if
      srec%passed = (dg%min_rho > 0.0_dp .and. dg%min_p > 0.0_dp .and. dg%floor_repairs == 0)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call euler_destroy(sim)
  end subroutine run_euler_preset

  subroutine run_mhd_preset(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, sync_on, hud_on, skip_alt, is_headless, print_stats, &
       live_keys, hyst, decay, cap_path, p_tok, dgd_path)
    use swirltran_space, only: space_stats_t, space_analyze_file
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path, p_tok, dgd_path

    type(mhd_sim_t) :: sim
    type(mhd_diag_t) :: dg
    type(space_stats_t) :: sp_st
    type(palette_lut_t) :: lut
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    integer, allocatable :: rgb_live(:, :, :), rgb_shot(:, :, :)
    character(len=160) :: hud
    character(len=24) :: plabel
    integer :: nframes, f, plain_stride, cur_tid, steps_done, m_btn, pid, shot_w, shot_h
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, dt_frame, lx_dom, ly_dom
    real(sp) :: m_gx, m_gy
    logical :: paused, do_step, cur_hud, quit_now, pulse_req, m_hit, v_next

    nframes = merge(nframes_opt, target_fps * dur_sec, nframes_opt > 0)
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    steps_done = 0
    pid = mhd_preset_from_name(trim(p_tok))
    plabel = mhd_preset_name(pid)
    lx_dom = 1.0_dp
    ly_dom = 1.0_dp

    call mhd_init(sim, w, h, lx_dom, ly_dom, 5.0_dp / 3.0_dp, MHD_BC_PERIODIC, MHD_BC_PERIODIC, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call mhd_init_preset(sim, pid)
    if (len_trim(dgd_path) > 0) then
      call space_analyze_file(trim(dgd_path), sp_st, rst, examples=examples)
      if (.not. status_is_ok(rst)) then
        call mhd_destroy(sim)
        write(error_unit, '(a)') trim(rst%message); stop 2, quiet=.true.
      end if
      call mhd_apply_solar_kp(sim, sp_st%peak_kp)
      plabel = 'SWPC Solar MHD'
    end if
    sim%view_mode = MHD_VIEW_PLASMA
    allocate(disp(w, h))
    disp = 0.0_sp
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) allocate(rgb_live(3, w, h))
    dt_frame = 0.018_dp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call mhd_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) then
          call tty_enter_raw(tty, tty_st)
          if (tty%raw_active) call tty_enable_mouse(tty, output_unit)
        end if
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, pulse_req=pulse_req, &
           w_grid=w, h_grid=h, mouse_hit=m_hit, mouse_gx=m_gx, mouse_gy=m_gy, &
           mouse_btn=m_btn, view_next=v_next)
      if (quit_now) exit
      if (v_next) then
        sim%view_mode = mod(sim%view_mode, MHD_VIEW_DENSITY) + 1
        solo_toast = 'mhd view: ' // trim(mhd_view_name(sim%view_mode))
        solo_toast_frames = 40
      end if
      if (m_hit) call mhd_stir(sim, m_gx, 1.0_sp - m_gy, merge(-1.4_sp, 1.4_sp, iand(m_btn, 3) == 2))
      if (pulse_req) call mhd_pulse(sim)
      if (do_step) then
        call mhd_step(sim, dt_frame)
        steps_done = steps_done + 1
      end if
      if (color_mode == MODE_PLAIN .or. len_trim(apng_path) > 0 .or. len_trim(gif_path) > 0 .or. &
          gfx_proto == GFX_BRAILLE .or. contours_on .or. shade_on .or. lic_on) then
        call mhd_display_field(sim, disp)
      end if
      if (len_trim(apng_path) > 0 .or. len_trim(gif_path) > 0) then
        call record_scene_frame(movie, disp, cur_tid, target_fps, tty)
      end if
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            call mhd_diagnostics(sim, dg)
            if (sim%solar_kp >= 0.0_dp) then
              write(hud, '(a,a,a,f4.1,a,f5.1,a,es7.1,a,f4.2)') &
                   ' ', trim(plabel), ' Kp=', sim%solar_kp, ' |Jz|=', dg%max_jz, &
                   ' divB=', dg%max_div_b_rel, ' t=', sim%sim_time
            else
              write(hud, '(a,a,a,f5.1,a,es7.1,a,f5.2)') &
                   ' ', trim(plabel), ' |Jz|=', dg%max_jz, &
                   ' divB=', dg%max_div_b_rel, ' t=', sim%sim_time
            end if
          end if
          if (gfx_proto == GFX_BRAILLE .or. contours_on .or. shade_on .or. lic_on) then
            if (lic_on) then
              block
                real(sp) :: bx_m(w, h), by_m(w, h)
                integer :: lj
                do lj = 1, h
                  bx_m(:, h - lj + 1) =  real(sim%bx(:, lj), sp)
                  by_m(:, h - lj + 1) = -real(sim%by(:, lj), sp)
                end do
                call write_modern_frame(r, disp, output_unit, trim(plabel), &
                     trim(hud), cur_tid, cur_hud, paused, .false., rst, u_fld=bx_m, v_fld=by_m)
              end block
            else
              call write_modern_frame(r, disp, output_unit, trim(plabel), &
                   trim(hud), cur_tid, cur_hud, paused, .false., rst)
            end if
          else
            call mhd_render_rgb(sim, r%plut, display_prof, rgb_live, w, h)
            call write_modern_rgb_frame(r, rgb_live, output_unit, trim(plabel), &
                 trim(hud), cur_tid, cur_hud, paused, .false., rst)
          end if
          if (.not. status_is_ok(rst)) exit
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (allocated(rgb_live)) deallocate(rgb_live)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call palette_init(lut, cur_tid, rst)
      shot_w = min(1600, max(640, 4 * w))
      shot_h = min(1000, max(360, 4 * h))
      allocate(rgb_shot(3, shot_w, shot_h))
      call mhd_render_rgb(sim, lut, display_prof, rgb_shot, shot_w, shot_h)
      call write_rgb_png(trim(cap_path), rgb_shot, shot_w, shot_h, rst, &
           description='swirltran 2D Compressible MHD ' // trim(plabel) // ' (Constrained Transport div(B)=0)')
      deallocate(rgb_shot)
      if (.not. status_is_ok(rst)) then
        call mhd_destroy(sim); deallocate(disp)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (is_headless .or. print_stats) then
      call mhd_diagnostics(sim, dg)
      srec%scenario = 'preset_mhd'
      srec%advection = 'muscl_hlle'
      srec%pressure = 'ct_ssprk2'
      srec%nx = w; srec%ny = h; srec%steps = steps_done
      srec%max_div_sf = dg%max_div_b_rel
      srec%ke = dg%energy
      srec%enstrophy = dg%max_jz
      srec%nu_phys = sim%eta
      srec%checksum = mhd_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      if (.not. json_out) then
        write(output_unit, '(a,a,a,es12.5,a,es12.5,a,es9.2,a,f6.2,a,i0)') &
             'MHD ', trim(plabel), ' mass=', dg%mass, ' E=', dg%energy, &
             ' divB_rel=', dg%max_div_b_rel, ' max|Jz|=', dg%max_jz, ' repairs=', dg%floor_repairs
      end if
      srec%passed = (dg%min_rho > 0.0_dp .and. dg%min_p > 0.0_dp .and. &
                     dg%max_div_b_rel < 1.0e-13_dp .and. dg%floor_repairs == 0)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if
    deallocate(disp)
    call mhd_destroy(sim)
  end subroutine run_mhd_preset

  function make_data_cli_cfg() result(cfg)
    type(data_cli_cfg_t) :: cfg
    cfg%examples       = examples
    cfg%nc_var         = nc_var_arg
    cfg%nc_level       = nc_level_idx
    cfg%nc_level_set   = nc_level_set
    cfg%nc_all_levels  = nc_all_levels_on
    cfg%raw_mode       = raw_mode
    cfg%fseq_mode      = fseq_mode
    cfg%raw_nx         = raw_nx
    cfg%raw_ny         = raw_ny
    cfg%max_frames     = max_frames
    cfg%u_field        = u_field_idx
    cfg%v_field        = v_field_idx
    cfg%pod_modes      = pod_modes
    cfg%derive_kind    = derive_kind
    cfg%has_gt         = has_gt;      cfg%gt_val = gt_val
    cfg%has_lt         = has_lt;      cfg%lt_val = lt_val
    cfg%has_between    = has_between; cfg%lo_val = between_lo; cfg%hi_val = between_hi
    cfg%top_k          = find_top_k;  cfg%find_bottom = find_bottom
    cfg%has_bbox       = has_bbox
    cfg%bbox_lat0      = bbox_lat0;   cfg%bbox_lat1 = bbox_lat1
    cfg%bbox_lon0      = bbox_lon0;   cfg%bbox_lon1 = bbox_lon1
    cfg%raw_dtype      = raw_dtype_arg
    cfg%raw_order      = raw_order_arg
    cfg%raw_endian     = raw_endian_arg
    cfg%raw_skip_bytes = raw_skip_bytes
    cfg%json_out       = json_out
    cfg%csv_out        = csv_out
    cfg%all_frames     = all_frames_on
    cfg%all_fields     = all_fields_on
    cfg%spectrum_hann  = spectrum_hann
    cfg%has_diff_tol   = has_diff_tol
    cfg%diff_tol       = diff_tol
    cfg%has_slice_x    = has_slice_x
    cfg%has_slice_y    = has_slice_y
    cfg%has_probe      = has_probe
    cfg%has_probe_ll   = has_probe_ll
    cfg%slice_x_idx    = slice_x_idx
    cfg%slice_y_idx    = slice_y_idx
    cfg%probe_ix       = probe_ix
    cfg%probe_iy       = probe_iy
    cfg%probe_lat      = probe_lat
    cfg%probe_lon      = probe_lon
    cfg%slice_png      = screenshot_path
    cfg%contract_ver   = contract_arg
    cfg%regrid_method  = diff_regrid_method
    cfg%index_space    = index_space_on
    cfg%force_overwrite = force_overwrite_on
  end function make_data_cli_cfg

  !> Parse LAT_MIN,LAT_MAX,LON_MIN,LON_MAX bounding box string strictly.
  subroutine parse_bbox4(s, lat0, lat1, lon0, lon1, ok_out)
    character(len=*), intent(in) :: s
    real(dp), intent(out) :: lat0, lat1, lon0, lon1
    logical, intent(out) :: ok_out
    integer :: c1, c2, c3, n
    logical :: k1, k2, k3, k4

    lat0 = -90.0_dp; lat1 = 90.0_dp; lon0 = -180.0_dp; lon1 = 180.0_dp
    ok_out = .false.
    n = len_trim(s)
    c1 = index(s(1:n), ',')
    if (c1 <= 1 .or. c1 >= n) return
    c2 = index(s(c1 + 1:n), ',')
    if (c2 <= 1) return
    c2 = c1 + c2
    if (c2 >= n) return
    c3 = index(s(c2 + 1:n), ',')
    if (c3 <= 1) return
    c3 = c2 + c3
    if (c3 >= n) return

    call parse_cli_dp(s(1:c1 - 1), lat0, k1)
    call parse_cli_dp(s(c1 + 1:c2 - 1), lat1, k2)
    call parse_cli_dp(s(c2 + 1:c3 - 1), lon0, k3)
    call parse_cli_dp(s(c3 + 1:n), lon1, k4)
    if (.not. (k1 .and. k2 .and. k3 .and. k4)) return
    if (lat0 < -90.0_dp .or. lat1 > 90.0_dp .or. lat1 < lat0) return
    if (lon0 < -180.0_dp .or. lon1 > 180.0_dp .or. lon1 < lon0) return
    ok_out = .true.
  end subroutine parse_bbox4

  !> Replay any offline scene pack with fixed physical scaling, explicit no-coverage
  !> encoding, provenance validation, and optional raw cell query (issues #12, #36).
  subroutine run_scene_replay(dir_path, color_mode, tid, target_fps, sync_on, &
       hud_on, skip_alt, is_headless, live_keys, hyst, decay, cap_path, &
       field_idx, do_qij, q_ix, q_iy, do_qll, q_lat, q_lon, q_frame, frame_limit)
    character(len=*), intent(in) :: dir_path, cap_path
    integer, intent(in) :: color_mode, tid, target_fps, hyst
    integer, intent(in) :: field_idx, q_ix, q_iy, q_frame, frame_limit
    real(dp), intent(in) :: q_lat, q_lon
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, live_keys
    logical, intent(in) :: do_qij, do_qll
    real(sp), intent(in) :: decay

    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(scene_frame_stats_t) :: fstats
    type(scene_cell_query_t) :: cq
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(status_t) :: rst, tty_st
    real(sp), allocatable :: disp(:, :), u_lic(:, :), v_lic(:, :)
    logical, allocatable :: nd_mask(:, :)
    character(len=240) :: hud
    character(len=320) :: pline
    integer :: f, fld, w, h, cur_tid, qx, qy, k, last_frame, watch_iters, wi, wj, j_disp
    integer :: vec_u, vec_v
    integer(i64) :: c_rate, c_run0, c_target, w_sz_prev, w_sz_now
    real(dp) :: target_dt_s, v_lo, v_hi, v_raw, v_norm
    logical :: paused, do_step, cur_hud, quit_now, has_vec
    character(len=64) :: w_sha_prev, w_sha_now

    call load_any_grid_to_pack(trim(dir_path), make_data_cli_cfg(), sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if

    call check_scene_selection(sc, q_frame, field_idx)
    fld = field_idx

    if (do_qij .or. do_qll) then
      if (do_qll) then
        call scene_latlon_to_ij(sc, prov, q_lat, q_lon, qx, qy, rst)
        if (.not. status_is_ok(rst)) then
          call scene_destroy(sc)
          write(error_unit, '(a)') trim(rst%message); stop 2, quiet=.true.
        end if
      else
        qx = q_ix; qy = q_iy
      end if
      call scene_query_cell(sc, prov, q_frame, qx, qy, cq, rst)
      if (.not. status_is_ok(rst)) then
        call scene_destroy(sc)
        write(error_unit, '(a)') trim(rst%message); stop 2, quiet=.true.
      end if
      write(output_unit, '(a,a,a,a,a,i0,a,i0,a,a)') &
           'query [', scene_kind_badge(sc%scene_kind), '] ', scene_sanitize_ascii(sc%scene_id), &
           ' frame=', q_frame, '/', sc%nt, ' valid_utc=', scene_sanitize_ascii(cq%valid_utc)
      if (cq%has_latlon) then
        write(output_unit, '(a,i0,a,i0,a,f8.4,a,f9.4,a,a)') &
             '  cell=(', cq%ix, ',', cq%iy, ') center=(', cq%lat, 'N, ', cq%lon, &
             'E) status=', scene_cell_status_name(cq%primary_status)
      else
        write(output_unit, '(a,i0,a,i0,a,a)') &
             '  cell=(', cq%ix, ',', cq%iy, ') status=', scene_cell_status_name(cq%primary_status)
      end if
      do k = 1, cq%nfields
        if (cq%is_nodata(k)) then
          write(output_unit, '(a,a,a,es11.4,a)') '  ', scene_sanitize_ascii(sc%field_names(k)), &
               ' = NO_COVERAGE (sentinel ', sc%nodata_value, ')'
        else
          write(output_unit, '(a,a,a,f10.3,a,a)') '  ', scene_sanitize_ascii(sc%field_names(k)), &
               ' = ', cq%values(k), ' ', scene_sanitize_ascii(sc%field_units(k))
        end if
      end do
      write(output_unit, '(a,a)') '  source: ', scene_sanitize_ascii(sc%source_desc)
      if (prov%loaded) then
        write(output_unit, '(a,a,a,a)') '  product: ', scene_sanitize_ascii(prov%product_id), &
             '  object: ', scene_sanitize_ascii(prov%archive_object)
        write(output_unit, '(a,a,a,a)') '  archive_sha256: ', scene_sanitize_ascii(prov%archive_sha256), &
             '  pack_checksum=0x', scene_sanitize_ascii(sc%payload_checksum)
      end if
      call scene_destroy(sc)
      return
    end if

    w = sc%nx; h = sc%ny + mod(sc%ny, 2)
    allocate(disp(w, h), nd_mask(w, h))
    disp = 0.0_sp; nd_mask = .true.
    call detect_scene_vector_pair(sc, u_field_idx, v_field_idx, vec_u, vec_v)
    has_vec = (vec_u >= 1 .and. vec_u <= sc%nfields .and. vec_v >= 1 .and. vec_v <= sc%nfields)
    if (has_vec) then
      allocate(u_lic(w, h), v_lic(w, h))
      u_lic = 0.0_sp; v_lic = 0.0_sp
    end if
    cur_tid = tid
    ! Always keep scale/units, UTC timestamp, and data-kind visible in ordinary replay.
    cur_hud = .true.
    if (hud_on) cur_hud = .true.
    paused = .false.
    quit_now = .false.

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        deallocate(disp, nd_mask)
        call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) call tty_enter_raw(tty, tty_st)
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    call system_clock(c_run0)
    c_target = c_run0

    f = q_frame
    last_frame = sc%nt
    if (frame_limit > 0) last_frame = min(sc%nt, f + frame_limit - 1)
    k = 0
    watch_iters = 0
    w_sz_prev = -1_i64
    w_sha_prev = ''
    if (watch_mode) then
      inquire(file=trim(dir_path), size=w_sz_prev)
      call sha256_file(trim(dir_path), w_sha_prev, rst)
      if (.not. status_is_ok(rst)) then; rst = status_ok(); w_sha_prev = ''; end if
    end if
    do while (f <= last_frame .and. (.not. quit_now))
      k = k + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now, allow_palette=.false.)
      if (quit_now) exit

      call scene_map_frame(sc, prov, f, fld, disp(1:sc%nx, 1:sc%ny), nd_mask(1:sc%nx, 1:sc%ny), fstats)
      if (has_vmin .or. has_vmax .or. log_scale_on) then
        v_lo = merge(vmin_val, real(fstats%valid_min, dp), has_vmin)
        v_hi = merge(vmax_val, real(fstats%valid_max, dp), has_vmax)
        if (log_scale_on) then
          v_lo = log10(max(1.0e-12_dp, abs(v_lo) + 1.0e-12_dp))
          v_hi = log10(max(1.0e-12_dp, abs(v_hi) + 1.0e-12_dp))
        end if
        if (v_hi <= v_lo) v_hi = v_lo + 1.0_dp
        do wj = 1, sc%ny
          j_disp = sc%ny - wj + 1
          do wi = 1, sc%nx
            if (nd_mask(wi, j_disp)) then
              disp(wi, j_disp) = 0.0_sp
            else
              v_raw = real(sc%data(wi, wj, fld, f), dp)
              if (log_scale_on) v_raw = log10(max(1.0e-12_dp, abs(v_raw) + 1.0e-12_dp))
              v_norm = max(0.0_dp, min(1.0_dp, (v_raw - v_lo) / (v_hi - v_lo)))
              disp(wi, j_disp) = real(v_norm, sp)
            end if
          end do
        end do
      end if
      if (is_headless) then
        pline = scene_format_plain_line(sc, prov, f, fld, fstats)
        write(output_unit, '(a)') trim(pline)
      else
        if (color_mode == MODE_PLAIN) then
          pline = scene_format_plain_line(sc, prov, f, fld, fstats)
          write(output_unit, '(a)') trim(pline)
        else
          hud = scene_format_hud(sc, prov, f, fld, fstats)
          if (gfx_proto == GFX_HALF .and. (.not. contours_on) .and. (.not. shade_on) .and. (.not. lic_on)) then
            call renderer_build_frame(r, disp, hud, rst, mask_nodata=nd_mask)
            if (status_is_ok(rst)) call renderer_write_frame(r, output_unit, rst)
          else if (lic_on .and. has_vec) then
            u_lic = 0.0_sp; v_lic = 0.0_sp
            do wj = 1, sc%ny
              j_disp = sc%ny - wj + 1
              do wi = 1, sc%nx
                if ((.not. scene_is_nodata(sc%data(wi, wj, vec_u, f), sc%nodata_value)) .and. &
                    (.not. scene_is_nodata(sc%data(wi, wj, vec_v, f), sc%nodata_value))) then
                  u_lic(wi, j_disp) =  sc%data(wi, wj, vec_u, f)
                  v_lic(wi, j_disp) = -sc%data(wi, wj, vec_v, f)
                end if
              end do
            end do
            call write_modern_frame(r, disp, output_unit, trim(sc%title), trim(hud), cur_tid, &
                 cur_hud, paused, .false., rst, u_fld=u_lic, v_fld=v_lic, mask_nodata=nd_mask)
          else
            call write_modern_frame(r, disp, output_unit, trim(sc%title), trim(hud), cur_tid, &
                 cur_hud, paused, .false., rst, mask_nodata=nd_mask)
          end if
          if (.not. status_is_ok(rst)) then
            quit_now = .true.; exit
          end if
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
      if (do_step) then
        if (watch_mode) then
          watch_iters = watch_iters + 1
          if (frame_limit > 0 .and. watch_iters >= frame_limit) then
            f = last_frame + 1
          else
            inquire(file=trim(dir_path), size=w_sz_now)
            call sha256_file(trim(dir_path), w_sha_now, rst)
            if (.not. status_is_ok(rst)) then; rst = status_ok(); w_sha_now = w_sha_prev; end if
            if (w_sz_now /= w_sz_prev .or. w_sha_now /= w_sha_prev) then
              call scene_destroy(sc)
              call load_any_grid_to_pack(trim(dir_path), make_data_cli_cfg(), sc, prov, rst)
              if (status_is_ok(rst) .and. sc%nx == w .and. sc%ny + mod(sc%ny, 2) == h .and. &
                  sc%nfields >= fld .and. sc%nt >= 1) then
                w_sz_prev = w_sz_now; w_sha_prev = w_sha_now
                if (h > sc%ny) then
                  disp(:, h) = 0.0_sp
                  nd_mask(:, h) = .false.
                end if
                f = min(max(1, f), sc%nt); last_frame = sc%nt
              else
                quit_now = .true.
              end if
            end if
          end if
        else if (live_keys .and. (.not. is_headless) .and. sc%nt == 1 .and. tty%raw_active .and. frame_limit < 1) then
          ! Hold single-frame observed replay on screen until user presses q / Ctrl-C.
          f = 1
        else
          f = f + 1
        end if
      end if
    end do

    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, trim(sc%title), rst)
      if (.not. status_is_ok(rst)) then
        deallocate(disp, nd_mask)
        call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if
    if (is_headless) then
      write(output_unit, '(a,a,a,a,a,i0,a,i0,a,i0,a,a)') &
           'replayed [', scene_kind_badge(sc%scene_kind), '] ', scene_sanitize_ascii(sc%scene_id), &
           ' ', sc%nx, 'x', sc%ny, ' frames=', last_frame - q_frame + 1, &
           ' checksum=0x', scene_sanitize_ascii(sc%payload_checksum)
      write(output_unit, '(a,a)') '  source: ', scene_sanitize_ascii(sc%source_desc)
      if (prov%loaded) then
        write(output_unit, '(a,a,a,a)') '  product: ', scene_sanitize_ascii(prov%product_id), &
             '  archive_sha256: ', scene_sanitize_ascii(prov%archive_sha256)
      end if
    end if
    if (allocated(u_lic)) deallocate(u_lic, v_lic)
    deallocate(disp, nd_mask)
    call scene_destroy(sc)
  end subroutine run_scene_replay

  !> Detect a co-gridded 2D vector pair (u, v) in a multi-field scene pack for --lic.
  pure subroutine detect_scene_vector_pair(sc, req_u, req_v, u_idx, v_idx)
    type(scene_pack_t), intent(in) :: sc
    integer, intent(in) :: req_u, req_v
    integer, intent(out) :: u_idx, v_idx
    integer, parameter :: N_PAIRS = 12
    character(len=12), parameter :: U_NAMES(N_PAIRS) = [ &
         'u           ', 'u_ms        ', 'u250_ms     ', 'curr_u_ms   ', &
         'vx          ', 'ux          ', 'bx          ', 'mx          ', &
         'velocity_x  ', 'velocity_1  ', 'u_x         ', 'vec_x       ' ]
    character(len=12), parameter :: V_NAMES(N_PAIRS) = [ &
         'v           ', 'v_ms        ', 'v250_ms     ', 'curr_v_ms   ', &
         'vy          ', 'uy          ', 'by          ', 'my          ', &
         'velocity_y  ', 'velocity_2  ', 'u_y         ', 'vec_y       ' ]
    integer :: p, f, iu, iv
    character(len=32) :: fn

    u_idx = 0; v_idx = 0
    if (req_u >= 1 .and. req_u <= sc%nfields .and. req_v >= 1 .and. req_v <= sc%nfields) then
      u_idx = req_u; v_idx = req_v; return
    end if
    if (sc%nfields < 2) return
    do p = 1, N_PAIRS
      iu = 0; iv = 0
      do f = 1, sc%nfields
        fn = to_lower_str(trim(sc%field_names(f)))
        if (iu == 0 .and. trim(fn) == trim(U_NAMES(p))) iu = f
        if (iv == 0 .and. trim(fn) == trim(V_NAMES(p))) iv = f
      end do
      if (iu > 0 .and. iv > 0) then
        u_idx = iu; v_idx = iv; return
      end if
    end do
  end subroutine detect_scene_vector_pair


  !> Universal `swirltran open <path>` auto-detector for .npy, .csv/.tsv, .asc,
  !> SWRLPK01 scene packs, and plain-text NOAA HURDAT2 / NDBC / SWPC files.
  subroutine dispatch_open_path(path)
    character(len=*), intent(in) :: path
    integer :: u, ios
    character(len=256) :: line1, line2
    logical :: is_pack

    if (raw_mode .or. fseq_mode .or. ends_with_ci(path, '.nc') .or. ends_with_ci(path, '.cdf') .or. &
        ends_with_ci(path, '.grib2') .or. ends_with_ci(path, '.grb2') .or. ends_with_ci(path, '.grib') .or. &
        ends_with_ci(path, '.vtk') .or. ends_with_ci(path, '.npy') .or. &
        ends_with_ci(path, '.csv') .or. ends_with_ci(path, '.tsv') .or. &
        ends_with_ci(path, '.asc') .or. grib2_is_grib2_file(trim(path))) then
      replay_dir = trim(path)
      return
    end if

    inquire(file=trim(path) // '/scene.nml', exist=is_pack)
    if (is_pack) then
      replay_dir = trim(path)
      return
    end if

    ! Sniff first two text lines of plain-text NOAA archives.
    line1 = ''; line2 = ''
    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios == 0) then
      read(u, '(a)', iostat=ios) line1
      if (ios == 0) read(u, '(a)', iostat=ios) line2
      close(u)
      if (index(line1, '#YY') > 0 .or. index(line2, '#yr') > 0) then
        buoy_path = trim(path)
        return
      else if (index(line1, ':Product:') > 0 .or. index(line1, 'Geomagnetic') > 0 .or. &
               index(line2, 'Geomagnetic') > 0 .or. index(line2, 'Fredericksburg') > 0) then
        solar_path = trim(path)
        return
      else if (len_trim(line1) >= 8) then
        if ((line1(1:2) == 'AL' .or. line1(1:2) == 'EP' .or. line1(1:2) == 'CP') .and. &
            index(line1, ',') > 0) then
          hurdat_path = trim(path)
          return
        end if
      end if
    end if

    ! Default fallback: treat as SWRLPK01 directory or direct grid file.
    replay_dir = trim(path)
  end subroutine dispatch_open_path

  !> Save either a classic pixel-perfect retro PNG or a silky HiDPI/4K cinema PNG.
  subroutine save_scene_png(path, fld, w, h, tid, label, rst)
    character(len=*), intent(in) :: path, label
    integer, intent(in) :: w, h, tid
    real(sp), intent(in) :: fld(w, h)
    type(status_t), intent(out) :: rst

    call save_scene_png_with_opts(path, fld, w, h, tid, label, &
         cinema_mode, cinema_w, cinema_h, display_prof, rst)
  end subroutine save_scene_png

  !> Run Global Weather Viewer (`swirltran earth` / `weather` / `globe`):
  !> 3D Orthographic Spinning Earth + 2D Equirectangular World Map with exact
  !> Rossby-Haurwitz planetary jets, hemispheric cyclones, coastlines, wind
  !> streamlines, auto-hiding Cinema HUD, and optional external global dataset draping.
  subroutine run_earth_mode(color_mode, tid_in, req_w, req_h, target_fps, dur_sec, &
       nframes_opt, sync_on, skip_alt, is_headless, live_keys, proj_arg, &
       layer_arg, disaster_arg, data_path, cap_path, storm_name_arg, hd_path_arg, events_path)
    integer, intent(in) :: color_mode, tid_in, req_w, req_h, target_fps, dur_sec, nframes_opt
    logical, intent(in) :: sync_on, skip_alt, is_headless, live_keys
    character(len=*), intent(in) :: proj_arg, layer_arg, disaster_arg, data_path, cap_path
    character(len=*), intent(in) :: storm_name_arg, hd_path_arg, events_path

    type(earth_sim_t) :: sim
    type(earth_event_t) :: ev_list(MAX_GEO_EVENTS)
    type(earth_probe_t) :: e_probe
    character(len=96) :: ev_src
    character(len=32) :: ev_utc
    integer :: ev_count, ev_cursor
    type(palette_lut_t) :: lut
    type(renderer_t) :: erend
    type(tty_state_t) :: tty
    type(tty_event_t) :: ev
    type(scene_pack_t) :: spk
    type(scene_prov_t) :: eprov
    type(asc_grid_t) :: ag
    type(hurdat_archive_t) :: harc
    type(status_t) :: rst
    integer, allocatable :: rgb(:, :, :), rgb_hd(:, :, :), rgb_mid(:, :, :), png_rgb(:, :, :)
    character(len=220) :: footer_s
    character(len=160) :: data_title, data_details
    character(len=256) :: hd_file
    character(len=220) :: legend
    character(len=16) :: p_low, l_low, d_low
    integer :: vw, vh, term_c, term_r, nframes, f, ev_i, kc, dk, rand_d, h_idx
    integer :: cur_tid, cur_disp, e_hud_awake, png_w, png_h
    integer :: prev_mc, prev_mr, down_mc, down_mr, probe_py, px_w, px_h, win_pw, win_ph, q_pw, q_ph, rw_e, rh_e
    integer :: new_pw, new_ph, e_qmode
    integer(i64) :: c_rate, c_t0, c_now, c_target, c_w0, c_w1, c_rf0
    real(dp) :: target_dt_s, elapsed_s, fps_now, plon, plat, drag_scale
    real(sp) :: write_ms, frame_ms
    type(perf_gov_t) :: egov
    logical :: tfound, paused, do_step, quit_now, e_hud_auto, e_hud_pin, have_prev_m, &
               is_cont_e, skip_render, dragged_m, phit, got_px, use_hd_e, probe_k, probe_s, &
               e_is_ssh, e_tchg, e_can_xt

    e_is_ssh = tty_is_ssh()
    e_can_xt = .false.
    e_qmode = quality_mode
    call perf_gov_init(egov, e_qmode, e_is_ssh, target_fps)
    vw = max(40, min(260, req_w - mod(req_w, 2)))
    vh = max(24, min(140, req_h - mod(req_h, 2)))
    if ((.not. is_headless) .and. color_mode /= MODE_PLAIN .and. (.not. size_set)) then
      call tty_query_size(term_c, term_r, tfound)
      if (tfound .and. term_c >= 40 .and. term_r >= 14) then
        vw = max(40, min(260, term_c - mod(term_c, 2)))
        vh = max(24, min(156, 2 * (term_r - 2)))
        env_cols = term_c; env_rows = term_r; env_found = .true.
      end if
    end if

    call earth_init(sim, 288, 144, 2026_i64, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    if (len_trim(earth_utc_arg) > 0) then
      call earth_set_utc(sim, trim(earth_utc_arg), rst)
      if (.not. status_is_ok(rst)) then
        call earth_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 2, quiet=.true.
      end if
    end if
    if (earth_lon_set) then
      call earth_set_camera(sim, lon_deg=earth_lon_val)
      sim%auto_spin = .false.
    end if
    if (earth_lat_set) then
      call earth_set_camera(sim, lat_deg=earth_lat_val)
      sim%auto_spin = .false.
    end if
    if (earth_zoom_set) call earth_set_camera(sim, zoom_factor=earth_zoom_val)
    if (lic_on) sim%show_lic = .true.
    if (contours_on) sim%show_contours = .true.

    p_low = to_lower_str(trim(proj_arg))
    if (trim(p_low) == 'equal-earth' .or. trim(p_low) == 'equal' .or. trim(p_low) == 'eqearth') then
      sim%proj = EARTH_PROJ_EQUAL_EARTH
    else if (trim(p_low) == 'map' .or. trim(p_low) == 'flat' .or. trim(p_low) == '2d') then
      sim%proj = EARTH_PROJ_MAP
    else
      sim%proj = EARTH_PROJ_GLOBE
    end if

    l_low = to_lower_str(trim(layer_arg))
    select case (trim(l_low))
    case ('clouds', 'ir', 'cloud')
      sim%layer = EARTH_LAYER_CLOUDS
    case ('temp', 'temperature', 't2m')
      sim%layer = EARTH_LAYER_TEMP
    case ('vort', 'vorticity', 'zeta')
      sim%layer = EARTH_LAYER_VORT
    case ('pv', 'ertel', 'potential-vorticity')
      sim%layer = EARTH_LAYER_PV
    case default
      sim%layer = EARTH_LAYER_WIND
    end select

    ! Optional SimCity-style planetary disaster(s) requested from CLI.
    d_low = to_lower_str(trim(disaster_arg))
    if (len_trim(d_low) > 0) then
      if (trim(d_low) == 'all' .or. trim(d_low) == 'chaos') then
        call trigger_all(sim)
      else
        dk = earth_disaster_from_name(trim(d_low))
        if (dk /= EARTH_DIS_NONE) then
          call earth_trigger_disaster(sim, dk, sim%cam_lon_deg, sim%cam_lat_deg)
        end if
      end if
    end if

    data_title = 'LOCAL GRID'
    data_details = 'User supplied global field'
    ! Optional external global dataset (.npy, .csv/.tsv, .asc, or SWRLPK01 pack).
    if (len_trim(data_path) > 0) then
      if (ends_with_ci(trim(data_path), '.asc')) then
        call asc_read_grid(trim(data_path), ag, rst, examples)
        if (status_is_ok(rst)) then
          call earth_attach_grid(sim, ag%vals, trim(data_path), rst, &
               nodata=real(ag%nodata, sp), south_to_north=.true.)
          call asc_destroy(ag)
        end if
      else
        call load_any_grid_to_pack(trim(data_path), make_data_cli_cfg(), spk, eprov, rst)
        if (status_is_ok(rst)) then
          if (eprov%loaded .and. scene_frame_is_unavailable(eprov, 1)) then
            rst = status_fail(STAT_INVALID_ARG, 'earth: first frame has no valid time or coverage')
          end if
          if (status_is_ok(rst)) then
            if (eprov%loaded .and. len_trim(eprov%product_id) > 0) then
              data_title = scene_kind_badge(spk%scene_kind) // '  ' // scene_sanitize_ascii(eprov%product_id)
              data_details = scene_sanitize_ascii(spk%field_names(1)) // ' ' // scene_sanitize_ascii(spk%field_units(1))
              if (eprov%n_times > 0) data_details = trim(data_details) // '  valid ' // &
                   scene_sanitize_ascii(eprov%valid_utc(1))
            else
              data_title = scene_sanitize_ascii(data_path)
            end if
            block
              integer :: fi, iu, iv, icl, itmp, iu250, iv250, iu850, iv850, ti, ii, jj, n_ok_t
              character(len=32) :: fn_l, fu_l
              character(len=32), allocatable :: t_arr(:)
              real(sp), allocatable :: cl_buf(:, :, :), t_buf(:, :, :)
              real(dp) :: t_sum
              logical :: is_kelvin

              iu = 0; iv = 0; icl = 0; itmp = 0
              iu250 = 0; iv250 = 0; iu850 = 0; iv850 = 0
              do fi = 1, spk%nfields
                fn_l = trim(to_lower_str(spk%field_names(fi)))
                if (iu250 == 0 .and. (fn_l == 'ugrd_250hpa' .or. fn_l == 'u250' .or. fn_l == 'u_250hpa')) iu250 = fi
                if (iv250 == 0 .and. (fn_l == 'vgrd_250hpa' .or. fn_l == 'v250' .or. fn_l == 'v_250hpa')) iv250 = fi
                if (iu850 == 0 .and. (fn_l == 'ugrd_850hpa' .or. fn_l == 'u850' .or. fn_l == 'u_850hpa')) iu850 = fi
                if (iv850 == 0 .and. (fn_l == 'vgrd_850hpa' .or. fn_l == 'v850' .or. fn_l == 'v_850hpa')) iv850 = fi
                if (iu == 0 .and. (fn_l == 'u_ms' .or. fn_l == 'ugrd' .or. fn_l == '10u' .or. &
                    fn_l == 'u10' .or. fn_l == 'u' .or. index(fn_l, 'ugrd_') == 1)) iu = fi
                if (iv == 0 .and. (fn_l == 'v_ms' .or. fn_l == 'vgrd' .or. fn_l == '10v' .or. &
                    fn_l == 'v10' .or. fn_l == 'v' .or. index(fn_l, 'vgrd_') == 1)) iv = fi
                if (icl == 0 .and. (fn_l == 'clouds' .or. fn_l == 'tcdc' .or. fn_l == 'tcc' .or. &
                    fn_l == 'cloud' .or. index(fn_l, 'tcdc_') == 1)) icl = fi
                if (itmp == 0 .and. (fn_l == 'temp_c' .or. fn_l == 'tmp' .or. fn_l == '2t' .or. &
                    fn_l == 't2m' .or. fn_l == 't' .or. fn_l == 'temp' .or. &
                    index(fn_l, 'tmp_') == 1)) itmp = fi
              end do
              if (iu250 > 0 .and. iv250 > 0 .and. iu850 > 0 .and. iv850 > 0) then
                call earth_attach_upper_air(sim, spk%data(:, :, iu250, 1), spk%data(:, :, iv250, 1), &
                     spk%data(:, :, iu850, 1), spk%data(:, :, iv850, 1), rst, south_to_north=.true.)
              end if

              if (iu > 0 .and. iv > 0) then
                allocate(cl_buf(spk%nx, spk%ny, spk%nt), t_buf(spk%nx, spk%ny, spk%nt))
                if (icl > 0) then
                  cl_buf = spk%data(:, :, icl, :)
                else
                  cl_buf = 0.0_sp
                end if
                if (itmp > 0) then
                  t_buf = spk%data(:, :, itmp, :)
                  fu_l = trim(to_lower_str(spk%field_units(itmp)))
                  is_kelvin = (fu_l == 'k' .or. fu_l == 'kelvin')
                  if (.not. is_kelvin) then
                    t_sum = 0.0_dp; n_ok_t = 0
                    do jj = 1, spk%ny
                      do ii = 1, spk%nx
                        if (ieee_is_finite(t_buf(ii, jj, 1)) .and. &
                            abs(t_buf(ii, jj, 1) - spk%nodata_value) > 1.0e-3_sp) then
                          t_sum = t_sum + real(t_buf(ii, jj, 1), dp)
                          n_ok_t = n_ok_t + 1
                        end if
                      end do
                    end do
                    if (n_ok_t > 0 .and. t_sum / real(n_ok_t, dp) > 150.0_dp) is_kelvin = .true.
                  end if
                  if (is_kelvin) then
                    do ti = 1, spk%nt
                      do jj = 1, spk%ny
                        do ii = 1, spk%nx
                          if (ieee_is_finite(t_buf(ii, jj, ti)) .and. &
                              abs(t_buf(ii, jj, ti) - spk%nodata_value) > 1.0e-3_sp) then
                            t_buf(ii, jj, ti) = t_buf(ii, jj, ti) - 273.15_sp
                          end if
                        end do
                      end do
                    end do
                  end if
                else
                  t_buf = 15.0_sp
                end if

                if (spk%nt > 1) then
                  allocate(t_arr(spk%nt))
                  do ti = 1, spk%nt
                    if (eprov%loaded .and. ti <= eprov%n_times) then
                      t_arr(ti) = scene_sanitize_ascii(eprov%valid_utc(ti))
                    else
                      write(t_arr(ti), '(a,i0)') 'FRAME-', ti
                    end if
                  end do
                  call earth_attach_atmosphere_series(sim, spk%data(:, :, iu, :), spk%data(:, :, iv, :), &
                       cl_buf, t_buf, t_arr, trim(data_title), rst, &
                       nodata=spk%nodata_value, south_to_north=.true.)
                  deallocate(t_arr)
                else
                  call earth_attach_atmosphere(sim, spk%data(:, :, iu, 1), spk%data(:, :, iv, 1), &
                       cl_buf(:, :, 1), t_buf(:, :, 1), trim(data_title), rst, &
                       nodata=spk%nodata_value, south_to_north=.true.)
                end if
                deallocate(cl_buf, t_buf)
                if (status_is_ok(rst)) then
                  select case (trim(l_low))
                  case ('clouds', 'ir', 'cloud'); sim%layer = EARTH_LAYER_CLOUDS
                  case ('temp', 'temperature', 't2m'); sim%layer = EARTH_LAYER_TEMP
                  case ('vort', 'vorticity', 'zeta'); sim%layer = EARTH_LAYER_VORT
                  case ('pv', 'ertel', 'potential-vorticity'); sim%layer = EARTH_LAYER_PV
                  case default; sim%layer = EARTH_LAYER_WIND
                  end select
                  if (eprov%loaded .and. eprov%n_times > 0) then
                    if (sim%atmo_nt > 1) then
                      write(data_details, '(a,i0,a,a)') 'Live global atmosphere (', sim%atmo_nt, &
                           'h loop)  start ', scene_sanitize_ascii(eprov%valid_utc(1))
                    else
                      data_details = 'Live global wind, clouds & temp  valid ' // &
                           scene_sanitize_ascii(eprov%valid_utc(1))
                    end if
                  else
                    data_details = 'Live global atmosphere (u, v, clouds, temp)'
                  end if
                end if
              else
                call earth_attach_grid(sim, spk%data(:, :, 1, 1), trim(data_title), rst, &
                     nodata=spk%nodata_value, south_to_north=.true.)
              end if
            end block
          end if
          call scene_destroy(spk)
        end if
      end if
      if (.not. status_is_ok(rst)) then
        write(error_unit, '(a)') trim(rst%message)
        call earth_destroy(sim); stop 1, quiet=.true.
      end if
    end if

    if (sim%has_ext_data) then
      write(legend, '(i0,a,i0,a,i0,a,i0,a)') sim%ext_nx, 'x', sim%ext_ny, '  missing ', &
           sim%ext_missing, '/', sim%ext_nx * sim%ext_ny, '  hatched'
      data_details = trim(data_details) // '  ' // trim(legend)
    end if

    if (len_trim(events_path) > 0) then
      call earth_read_events_nml(trim(events_path), ev_list, ev_count, ev_src, ev_utc, rst, examples)
      if (.not. status_is_ok(rst)) then
        write(error_unit, '(a)') trim(rst%message)
        call earth_destroy(sim); stop 1, quiet=.true.
      end if
      call earth_attach_events(sim, ev_list, ev_count, ev_src, ev_utc)
    end if

    ! Optional real NOAA NHC HURDAT2 historical storm on the 3D Blue Marble globe (`--storm KATRINA`).
    if (len_trim(storm_name_arg) > 0) then
      if (len_trim(hd_path_arg) > 0) then
        hd_file = trim(hd_path_arg)
      else
        hd_file = 'scenarios/hurdat2_legends.txt'
      end if
      call hurdat_read_file(trim(hd_file), harc, rst, examples)
      if (.not. status_is_ok(rst)) then
        write(error_unit, '(a)') trim(rst%message)
        call earth_destroy(sim); stop 1, quiet=.true.
      end if
      h_idx = hurdat_find_storm(harc, trim(storm_name_arg))
      if (h_idx <= 0) then
        write(error_unit, '(a,a,a)') 'earth: storm not found in HURDAT2 archive: ', trim(storm_name_arg), ''
        call hurdat_destroy(harc); call earth_destroy(sim); stop 2, quiet=.true.
      end if
      if (nframes_opt > 0 .and. nframes_opt <= 4) then
        call earth_attach_hurdat(sim, harc%storms(h_idx), rst, step_rate=0.0_dp)
      else
        call earth_attach_hurdat(sim, harc%storms(h_idx), rst, start_idx=1, step_rate=0.50_dp)
      end if
      call hurdat_destroy(harc)
      if (.not. status_is_ok(rst)) then
        write(error_unit, '(a)') trim(rst%message)
        call earth_destroy(sim); stop 1, quiet=.true.
      end if
    end if

    if (len_trim(earth_prog_arg) > 0) then
      block
        real(dp) :: prog_spin_d
        logical :: is_baro_arg, is_galew_arg, is_w5_arg
        is_baro_arg = (trim(earth_prog_arg) == 'baroclinic' .or. trim(earth_prog_arg) == 'phillips' .or. &
                       trim(earth_prog_arg) == 'cyclogenesis' .or. trim(earth_prog_arg) == 'fronts' .or. &
                       trim(earth_prog_arg) == '2layer')
        is_galew_arg = (trim(earth_prog_arg) == 'galewsky' .or. trim(earth_prog_arg) == 'jet')
        is_w5_arg = (trim(earth_prog_arg) == 'williamson5' .or. trim(earth_prog_arg) == 'w5' .or. &
                     trim(earth_prog_arg) == 'mountain')
        prog_spin_d = 0.0_dp
        if (is_baro_arg .and. (.not. sim%has_upper_air)) then
          if (is_headless .or. len_trim(cap_path) > 0) then
            prog_spin_d = 15.0_dp
          else
            prog_spin_d = 10.0_dp
          end if
        else if (is_galew_arg .and. (is_headless .or. len_trim(cap_path) > 0)) then
          prog_spin_d = 4.5_dp
        else if (is_w5_arg) then
          prog_spin_d = 3.0_dp
        end if
        call earth_enable_prognostic(sim, trim(earth_prog_arg), rst, pre_days=prog_spin_d)
        if (.not. status_is_ok(rst)) then
          write(error_unit, '(a)') trim(rst%message)
          call earth_destroy(sim); stop 1, quiet=.true.
        end if
        if (len_trim(layer_arg) == 0 .or. trim(l_low) == 'wind') then
          if (is_galew_arg) then
            sim%layer = EARTH_LAYER_VORT
          else if (is_baro_arg) then
            sim%layer = EARTH_LAYER_TEMP
          end if
        end if
      end block
    end if

    cur_tid = tid_in
    cur_disp = display_prof
    call palette_init(lut, cur_tid, rst)
    if (.not. status_is_ok(rst)) then
      call earth_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if

    allocate(rgb(3, vw, vh))
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) then
      call renderer_init(erend, vw, vh, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hysteresis, quant_step=quant_step, &
           dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call earth_destroy(sim); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
    end if

    nframes = merge(nframes_opt, max(1, target_fps * dur_sec), nframes_opt > 0)
    if ((is_headless .or. len_trim(cap_path) > 0) .and. nframes_opt <= 0 .and. (.not. seconds_set)) then
      nframes = 12
    end if
    paused = .false.; quit_now = .false.; have_prev_m = .false.; dragged_m = .false.
    prev_mc = 0; prev_mr = 0; down_mc = 0; down_mr = 0; ev_cursor = 0
    e_hud_auto = (.not. hud_set)
    e_hud_pin  = (hud_set .and. show_hud)
    e_hud_awake = max(60, 4 * max(1, target_fps))

    use_hd_e = .false.; px_w = vw; px_h = vh
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) then
      call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
      ! Always enter raw mode on live color terminals so DA1/CSI-14t probing works
      ! even on finite `--frames N` runs (e.g. `swirltran earth --frames 120` in foot).
      if (live_keys .or. gfx_proto == GFX_AUTO .or. gfx_proto == GFX_SIXEL .or. gfx_proto == GFX_KITTY) then
        call tty_enter_raw(tty, rst)
        if (tty%raw_active .and. live_keys) call tty_enable_mouse(tty, output_unit)
      end if
      if (gfx_proto == GFX_AUTO) then
        if (tty%raw_active) then
          call tty_probe_graphics(tty, output_unit, probe_k, probe_s)
          if (probe_k) then
            gfx_proto = GFX_KITTY
          else if (probe_s) then
            gfx_proto = GFX_SIXEL
          else
            gfx_proto = GFX_HALF
          end if
        else
          gfx_proto = GFX_HALF
        end if
      end if
      if (gfx_proto == GFX_KITTY .or. gfx_proto == GFX_SIXEL) then
        win_pw = vw * 9; win_ph = max(1, vh / 2) * 18; got_px = .false.
        if (tty%raw_active) then
          call tty_query_pixel_size(tty, output_unit, q_pw, q_ph, got_px)
          if (got_px) then
            win_pw = q_pw; win_ph = q_ph; e_can_xt = .true.
          end if
        end if
        call perf_resolve_canvas(egov%tier, gfx_proto == GFX_SIXEL, win_pw, win_ph, &
             e_is_ssh, px_w, px_h)
        allocate(rgb_hd(3, px_w, px_h))
        use_hd_e = .true.
      end if
    end if

    is_cont_e = live_keys .and. tty%raw_active .and. (nframes_opt <= 0) .and. &
                (.not. seconds_set) .and. (len_trim(cap_path) == 0)

    call system_clock(c_t0, c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(max(1, target_fps), dp)
    c_target = c_t0
    skip_render = .false.
    f = 0

    do while ((.not. quit_now) .and. (is_cont_e .or. f < nframes))
      do_step = .false.
      if (live_keys .and. tty%raw_active) then
        if (e_can_xt .and. use_hd_e .and. f > 0 .and. mod(f, 45) == 0) then
          call tty_request_pixel_size(tty, output_unit)
        end if
        do ev_i = 1, 24
          call tty_poll_event(tty, ev)
          if (ev%kind == EV_RESIZE) then
            if (use_hd_e .and. (abs(ev%mouse_col - win_pw) >= 8 .or. abs(ev%mouse_row - win_ph) >= 8)) then
              win_pw = ev%mouse_col; win_ph = ev%mouse_row
              call perf_resolve_canvas(egov%tier, gfx_proto == GFX_SIXEL, win_pw, win_ph, &
                   e_is_ssh, new_pw, new_ph)
              if (new_pw /= px_w .or. new_ph /= px_h) then
                px_w = new_pw; px_h = new_ph
                deallocate(rgb_hd)
                allocate(rgb_hd(3, px_w, px_h))
              end if
            end if
          else if (ev%kind == EV_KEY) then
            e_hud_awake = max(60, 4 * max(1, target_fps))
            kc = normalize_key_lower(ev%key_code)
            if (kc == iachar('q') .or. kc == 3 .or. kc == KEY_ESC) then
              quit_now = .true.; exit
            else if (kc == KEY_SPACE) then
              paused = .not. paused
            else if (kc == iachar('.')) then
              do_step = .true.
            else if (kc == iachar('p')) then
              sim%proj = mod(sim%proj, 3) + 1
            else if (kc == iachar('l')) then
              if (sim%has_ext_data) then
                sim%layer = mod(sim%layer, EARTH_NUM_LAYERS + 1) + 1
              else
                sim%layer = mod(sim%layer, EARTH_NUM_LAYERS) + 1
              end if
            else if (kc == iachar('t')) then
              cur_tid = mod(cur_tid, NUM_THEMES) + 1
              call palette_init(lut, cur_tid, rst)
            else if (kc == iachar('d')) then
              cur_disp = mod(cur_disp, NUM_DISPLAY_PROFILES) + 1
            else if (kc == iachar('o')) then
              sim%show_drifters = .not. sim%show_drifters
            else if (kc == iachar('g')) then
              sim%show_grid = .not. sim%show_grid
            else if (kc == iachar('a')) then
              sim%auto_spin = .not. sim%auto_spin
            else if (kc == iachar('f')) then
              sim%show_lic = .not. sim%show_lic
            else if (kc == iachar('u')) then
              sim%use_utc_sun = .not. sim%use_utc_sun
            else if (kc == iachar('w')) then
              rst = status_ok()
              if (.not. sim%use_prog_swe) then
                call earth_enable_prognostic(sim, 'baroclinic', rst, pre_days=8.0_dp)
                if (status_is_ok(rst)) then
                  sim%layer = EARTH_LAYER_TEMP
                  sim%alert_msg = '2-LAYER PROGNOSTIC SWE: Phillips Baroclinic Cyclogenesis'
                else
                  sim%alert_msg = 'PROGNOSTIC SWE ERROR: ' // trim(rst%message)
                end if
              else if (sim%use_prog_swe2) then
                call earth_enable_prognostic(sim, 'galewsky', rst)
                if (status_is_ok(rst)) then
                  sim%alert_msg = 'PROGNOSTIC SWE: Galewsky Barotropic Jet'
                else
                  sim%alert_msg = 'PROGNOSTIC SWE ERROR: ' // trim(rst%message)
                end if
              else if (index(sim%prog_label, 'Galewsky') > 0) then
                call earth_enable_prognostic(sim, 'williamson5', rst)
                if (status_is_ok(rst)) then
                  sim%alert_msg = 'PROGNOSTIC SWE: Williamson-5 Mountain Wave'
                else
                  sim%alert_msg = 'PROGNOSTIC SWE ERROR: ' // trim(rst%message)
                end if
              else if (index(sim%prog_label, 'Mountain') > 0) then
                call earth_enable_prognostic(sim, 'williamson6', rst)
                if (status_is_ok(rst)) then
                  sim%alert_msg = 'PROGNOSTIC SWE: Williamson-6 Rossby-Haurwitz'
                else
                  sim%alert_msg = 'PROGNOSTIC SWE ERROR: ' // trim(rst%message)
                end if
              else
                sim%use_prog_swe = .false.
                sim%use_prog_swe2 = .false.
                sim%alert_msg = 'PROGNOSTIC SWE: Off (Analytical/Archive mode)'
              end if
              sim%alert_frames = 90
            else if (kc >= iachar('1') .and. kc <= iachar('6')) then
              dk = kc - iachar('0')
              call earth_trigger_disaster(sim, dk, sim%cam_lon_deg, sim%cam_lat_deg)
            else if (kc == iachar('x')) then
              rand_d = mod(f + sim%n_disasters * 3 + 1, EARTH_NUM_DISASTERS) + 1
              call earth_trigger_disaster(sim, rand_d, sim%cam_lon_deg, sim%cam_lat_deg)
            else if (kc == iachar('c')) then
              call earth_clear_disasters(sim)
              sim%has_probe = .false.
            else if (kc == iachar('+') .or. kc == iachar('=')) then
              sim%cam_zoom = min(3.5_dp, sim%cam_zoom * 1.18_dp)
            else if (kc == iachar('-') .or. kc == iachar('_')) then
              sim%cam_zoom = max(0.6_dp, sim%cam_zoom / 1.18_dp)
            else if (kc == iachar('r')) then
              sim%cam_lon_deg = -40.0_dp
              sim%cam_lat_deg = 22.0_dp
              sim%cam_zoom = 1.0_dp
              sim%has_probe = .false.
              sim%auto_spin = .true.
            else if (kc == iachar('e') .and. sim%has_events .and. sim%n_events > 0) then
              ev_cursor = mod(ev_cursor, sim%n_events) + 1
              sim%auto_spin = .false.
              sim%cam_lon_deg = sim%events(ev_cursor)%lon_deg
              sim%cam_lat_deg = max(-89.5_dp, min(89.5_dp, sim%events(ev_cursor)%lat_deg))
              sim%has_probe = .true.
              sim%probe_lon_deg = sim%events(ev_cursor)%lon_deg
              sim%probe_lat_deg = sim%events(ev_cursor)%lat_deg
              write(sim%alert_msg, '(a,i0,a,i0,a,a,a,f4.1,a,a)') &
                   'EVENT ', ev_cursor, '/', sim%n_events, ': ', &
                   trim(sim%events(ev_cursor)%label), ' (M', sim%events(ev_cursor)%mag, ') ', &
                   trim(sim%events(ev_cursor)%utc)
              sim%alert_frames = 120
            else if (kc == KEY_LEFT) then
              sim%auto_spin = .false.
              sim%cam_lon_deg = modulo(sim%cam_lon_deg - 10.0_dp / max(0.8_dp, sim%cam_zoom) + &
                                       180.0_dp, 360.0_dp) - 180.0_dp
            else if (kc == KEY_RIGHT) then
              sim%auto_spin = .false.
              sim%cam_lon_deg = modulo(sim%cam_lon_deg + 10.0_dp / max(0.8_dp, sim%cam_zoom) + &
                                       180.0_dp, 360.0_dp) - 180.0_dp
            else if (kc == KEY_UP) then
              sim%cam_lat_deg = min(89.5_dp, sim%cam_lat_deg + 8.0_dp / max(0.8_dp, sim%cam_zoom))
            else if (kc == KEY_DOWN) then
              sim%cam_lat_deg = max(-89.5_dp, sim%cam_lat_deg - 8.0_dp / max(0.8_dp, sim%cam_zoom))
            else if (kc == iachar('h')) then
              if (e_hud_auto) then
                e_hud_auto = .false.; e_hud_pin = .true.
              else if (e_hud_pin) then
                e_hud_pin = .false.
              else
                e_hud_auto = .true.; e_hud_awake = max(60, 4 * max(1, target_fps))
              end if
            else if (kc == iachar('u')) then
              e_qmode = mod(egov%mode + 1, NUM_QUALITY_MODES)
              call perf_gov_set_mode(egov, e_qmode)
              if (use_hd_e) then
                call perf_resolve_canvas(egov%tier, gfx_proto == GFX_SIXEL, win_pw, win_ph, &
                     e_is_ssh, new_pw, new_ph)
                if (new_pw /= px_w .or. new_ph /= px_h) then
                  px_w = new_pw; px_h = new_ph
                  deallocate(rgb_hd)
                  allocate(rgb_hd(3, px_w, px_h))
                end if
              end if
              sim%alert_msg = 'QUALITY: ' // trim(quality_mode_name(egov%mode)) // ' (' // &
                   trim(perf_tier_name(egov%tier)) // ')'
              sim%alert_frames = 60
            else if (kc == iachar('s')) then
              allocate(png_rgb(3, 1120, 640))
              call earth_render_rgb(sim, lut, cur_disp, png_rgb, 1120, 640, 1.0_dp)
              call save_earth_view('earth_snap.png', sim, lut, png_rgb, data_title, data_details, rst)
              deallocate(png_rgb)
              if (status_is_ok(rst)) then
                sim%alert_msg = 'SAVED SNAPSHOT: earth_snap.png (1120x640)'
              else
                sim%alert_msg = 'SNAPSHOT FAILED: ' // trim(rst%message)
              end if
              sim%alert_frames = 75
            end if
          else if (ev%kind == EV_MOUSE) then
            e_hud_awake = max(60, 4 * max(1, target_fps))
            if (ev%mouse_press .and. ev%mouse_btn == 64) then
              sim%cam_zoom = min(3.5_dp, sim%cam_zoom * 1.15_dp)
            else if (ev%mouse_press .and. ev%mouse_btn == 65) then
              sim%cam_zoom = max(0.6_dp, sim%cam_zoom / 1.15_dp)
            else if (ev%mouse_press .and. iand(ev%mouse_btn, 64) == 0 .and. iand(ev%mouse_btn, 3) == 2) then
              probe_py = max(1, min(vh, 2 * ev%mouse_row - 1))
              call earth_screen_to_latlon(sim, ev%mouse_col, probe_py, vw, vh, plon, plat, phit, 1.0_dp)
              sim%has_probe = phit
              if (phit) then
                sim%probe_lon_deg = plon; sim%probe_lat_deg = plat
              end if
            else if (ev%mouse_press .and. iand(ev%mouse_btn, 64) == 0 .and. iand(ev%mouse_btn, 3) == 0) then
              if (have_prev_m) then
                if (abs(ev%mouse_col - down_mc) + abs(ev%mouse_row - down_mr) > 0) dragged_m = .true.
                drag_scale = 1.0_dp / max(0.6_dp, sim%cam_zoom)
                sim%auto_spin = .false.
                sim%cam_lon_deg = modulo(sim%cam_lon_deg - real(ev%mouse_col - prev_mc, dp) * 2.2_dp * drag_scale + &
                                         180.0_dp, 360.0_dp) - 180.0_dp
                sim%cam_lat_deg = max(-89.5_dp, min(89.5_dp, &
                                      sim%cam_lat_deg + real(ev%mouse_row - prev_mr, dp) * 2.0_dp * drag_scale))
              else
                down_mc = ev%mouse_col; down_mr = ev%mouse_row; dragged_m = .false.
              end if
              prev_mc = ev%mouse_col; prev_mr = ev%mouse_row; have_prev_m = .true.
            else
              if (have_prev_m .and. (.not. dragged_m)) then
                probe_py = max(1, min(vh, 2 * ev%mouse_row - 1))
                call earth_screen_to_latlon(sim, ev%mouse_col, probe_py, vw, vh, plon, plat, phit, 1.0_dp)
                sim%has_probe = phit
                if (phit) then
                  sim%probe_lon_deg = plon; sim%probe_lat_deg = plat
                end if
              end if
              have_prev_m = .false.; dragged_m = .false.
            end if
          else
            exit
          end if
        end do
      end if

      if ((.not. paused) .or. do_step) then
        f = f + 1
        call earth_step(sim)
      end if

      if (.not. is_headless .and. color_mode /= MODE_PLAIN) then
        if (skip_render .and. (.not. paused)) then
          skip_render = .false.
        else
          call system_clock(c_rf0)
          if (use_hd_e) then
            call perf_act_render_dims(egov%tier, 1, px_w, px_h, rw_e, rh_e)
            if (rw_e < px_w .or. rh_e < px_h) then
              allocate(rgb_mid(3, rw_e, rh_e))
              call earth_render_rgb(sim, lut, cur_disp, rgb_mid, rw_e, rh_e, 1.0_dp)
              call flowviz_upscale_rgb(rgb_mid, rw_e, rh_e, rgb_hd, px_w, px_h)
              deallocate(rgb_mid)
            else
              call earth_render_rgb(sim, lut, cur_disp, rgb_hd, px_w, px_h, 1.0_dp)
            end if
          else
            call earth_render_rgb(sim, lut, cur_disp, rgb, vw, vh, 1.0_dp)
          end if
          call system_clock(c_now)
          elapsed_s = max(1.0e-3_dp, real(c_now - c_t0, dp) / real(c_rate, dp))
          fps_now = min(999.9_dp, real(max(1, f), dp) / elapsed_s)
          if (e_hud_auto .and. e_hud_awake > 0 .and. (.not. paused)) e_hud_awake = e_hud_awake - 1
          if (e_hud_pin .or. paused .or. sim%alert_frames > 0 .or. sim%has_probe .or. &
              (e_hud_auto .and. e_hud_awake > 0)) then
            if (sim%alert_frames > 0) then
              footer_s = ' ' // scene_sanitize_ascii(sim%alert_msg) // '  [e:next  1-6:disasters  c:clear  h:HUD]'
            else if (sim%has_probe) then
              call earth_probe_point(sim, sim%probe_lon_deg, sim%probe_lat_deg, e_probe)
              footer_s = ' ' // scene_sanitize_ascii(earth_format_probe(e_probe)) // &
                   '  [+/-:Zoom e:Event r:Reset c:Clear]'
            else if (sim%layer == EARTH_LAYER_DATA) then
              footer_s = ' ' // scene_sanitize_ascii(data_title) // '  ' // scene_sanitize_ascii(data_details)
            else if (sim%has_hurdat) then
              call earth_hurdat_subtitle(sim, legend)
              footer_s = ' Hurricane ' // scene_sanitize_ascii(sim%hd_name) // ' (' // &
                   scene_sanitize_ascii(sim%hd_id) // ')  ' // scene_sanitize_ascii(legend)
            else if (sim%use_prog_swe) then
              footer_s = ' ' // scene_sanitize_ascii(earth_prognostic_subtitle(sim)) // &
                   '  [w:SWE p:Map l:Layer +/-:Zoom h:HUD]'
            else
              write(footer_s, '(a,a,a,a,a,a,a,f4.1,a,f5.1,a)') &
                   ' EARTH ', trim(earth_proj_name(sim%proj)), ' | ', trim(earth_layer_name(sim%layer)), &
                   ' | ', trim(palette_theme_name(cur_tid)), ' ', sim%cam_zoom, 'x ', fps_now, &
                   'fps  +/-:Zoom Click:Probe e:Events p:Map l:Layer u:Qual r:Reset h:HUD q:Quit'
            end if
          else
            footer_s = ''
          end if
          call system_clock(c_w0)
          if (use_hd_e) then
            call write_rgb_gfx_frame(rgb_hd, px_w, px_h, color_mode, sync_on, rst, &
                 max_colors=perf_tier_sixel_colors(egov%tier))
          else if (gfx_proto == GFX_KITTY .or. gfx_proto == GFX_SIXEL .or. gfx_proto == GFX_SEXTANT) then
            call write_rgb_gfx_frame(rgb, vw, vh, color_mode, sync_on, rst, &
                 max_colors=perf_tier_sixel_colors(egov%tier))
          else
            call renderer_build_rgb_frame(erend, rgb, trim(footer_s), rst)
            if (status_is_ok(rst)) call renderer_write_frame(erend, output_unit, rst)
          end if
          call system_clock(c_w1)
          write_ms = real(c_w1 - c_w0, sp) * 1000.0_sp / real(max(1_i64, c_rate), sp)
          if (use_hd_e .and. (.not. paused)) then
            frame_ms = real(c_w1 - c_rf0, sp) * 1000.0_sp / real(max(1_i64, c_rate), sp)
            call perf_gov_update(egov, frame_ms, e_tchg)
            if (e_tchg) then
              call perf_resolve_canvas(egov%tier, gfx_proto == GFX_SIXEL, win_pw, win_ph, &
                   e_is_ssh, new_pw, new_ph)
              if (new_pw /= px_w .or. new_ph /= px_h) then
                px_w = new_pw; px_h = new_ph
                deallocate(rgb_hd)
                allocate(rgb_hd(3, px_w, px_h))
              end if
            end if
          end if
          call renderer_adapt_bandwidth(erend, write_ms, real(target_dt_s * 1000.0_dp, sp), skip_render)
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    if (allocated(rgb_hd)) deallocate(rgb_hd)
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) then
      call renderer_destroy(erend)
      call tty_restore(tty, output_unit)
    end if

    if (len_trim(cap_path) > 0) then
      png_w = merge(cinema_w, 1120, cinema_mode)
      png_h = merge(cinema_h, 640, cinema_mode)
      allocate(png_rgb(3, png_w, png_h))
      call earth_render_rgb(sim, lut, cur_disp, png_rgb, png_w, png_h, 1.0_dp)
      call save_earth_view(trim(cap_path), sim, lut, png_rgb, data_title, data_details, rst)
      deallocate(png_rgb)
      if (.not. status_is_ok(rst)) then
        write(error_unit, '(a)') trim(rst%message); call earth_destroy(sim); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a,a,i0,a,i0,a)') 'saved earth PNG: ', trim(cap_path), &
           ' (', png_w, 'x', png_h, ')'
    end if

    if (is_headless .or. color_mode == MODE_PLAIN) then
      if (sim%layer == EARTH_LAYER_DATA) then
        write(output_unit, '(a)') trim(data_title) // '  ' // trim(data_details)
        write(output_unit, '(a,g0.6,a,g0.6)') 'source range ', sim%ext_min, ' to ', sim%ext_max
      else if (sim%has_hurdat) then
        call earth_hurdat_subtitle(sim, legend)
        write(output_unit, '(a,a,a,a,a,a)') 'NOAA HURDAT2 earth storm: Hurricane ', &
             trim(sim%hd_name), ' (', trim(sim%hd_id), ')  ', trim(legend)
      else if (sim%use_prog_swe) then
        write(output_unit, '(a,a,a,a,a,i0,a)') 'prognostic spherical SWE: ', &
             trim(earth_prognostic_subtitle(sim)), ' [', trim(earth_layer_name(sim%layer)), &
             ']  steps=', f, ''
      else if (sim%has_real_atmo) then
        write(output_unit, '(a)') trim(data_title) // '  ' // trim(data_details)
        if (sim%atmo_nt > 1) then
          write(output_unit, '(a,i0,a,a)') 'animated atmosphere frames=', sim%atmo_nt, &
               '  current_utc=', trim(sim%atmo_cur_utc)
        end if
        if (sim%has_events) write(output_unit, '(a)') trim(earth_events_subtitle(sim))
        write(output_unit, '(a,a,a,a,a,i0,a,f6.1,a,f6.1,a,f6.1,a)') &
           'live earth atmosphere: ', trim(earth_proj_name(sim%proj)), ' [', &
           trim(earth_layer_name(sim%layer)), ']  steps=', f, '  max_wind=', &
           maxval(sim%speed_ms), ' m/s  T_range=[', minval(sim%temp_c), '..', &
           maxval(sim%temp_c), ' C]'
      else
        if (sim%has_events) write(output_unit, '(a)') trim(earth_events_subtitle(sim))
        write(output_unit, '(a,a,a,a,a,i0,a,f6.1,a,f6.1,a,f6.1,a)') &
           'synthetic earth weather viewer: ', trim(earth_proj_name(sim%proj)), ' [', &
           trim(earth_layer_name(sim%layer)), ']  steps=', f, '  max_wind=', &
           maxval(sim%speed_ms), ' m/s  T_range=[', minval(sim%temp_c), '..', &
           maxval(sim%temp_c), ' C]'
      end if
    end if

    deallocate(rgb)
    call earth_destroy(sim)
  end subroutine run_earth_mode

  !> A single labeling path for interactive snapshots and command-line captures.
  subroutine save_earth_view(path, sim, lut, rgb, data_title, data_details, st)
    character(len=*), intent(in) :: path, data_title, data_details
    type(earth_sim_t), intent(in) :: sim
    type(palette_lut_t), intent(in) :: lut
    integer, intent(in) :: rgb(:, :, :)
    type(status_t), intent(out) :: st
    type(palette_lut_t) :: pv_lut
    character(len=160) :: title, subtitle, legend
    character(len=24) :: cb_lo, cb_hi, cb_ttl
    logical :: use_cbar
    integer :: ci
    real(dp) :: wt, wu

    use_cbar = .false.; cb_lo = ''; cb_hi = ''; cb_ttl = ''
    pv_lut = lut
    if (sim%layer == EARTH_LAYER_TEMP) then
      use_cbar = .true.; cb_lo = '-35 C'; cb_hi = '+35 C'; cb_ttl = '2m Temperature'
    else if (sim%layer == EARTH_LAYER_VORT) then
      use_cbar = .true.; cb_lo = '-11'; cb_hi = '+11'; cb_ttl = 'Rel. Vorticity [1e-5/s]'
    else if (sim%layer == EARTH_LAYER_PV) then
      use_cbar = .true.; cb_lo = '-9 PVU'; cb_hi = '+9 PVU'; cb_ttl = 'Ertel PV [PVU]'
      do ci = 0, 255
        wt = real(ci, dp) / 255.0_dp
        if (wt < 0.25_dp) then
          wu = wt / 0.25_dp
          pv_lut%rgb(:, ci) = [nint(44.0_dp - 16.0_dp * wu), nint(34.0_dp + 108.0_dp * wu), nint(156.0_dp + 76.0_dp * wu)]
        else if (wt < 0.50_dp) then
          wu = (wt - 0.25_dp) / 0.25_dp
          pv_lut%rgb(:, ci) = [nint(28.0_dp + 72.0_dp * wu), nint(142.0_dp + 38.0_dp * wu), nint(232.0_dp - 42.0_dp * wu)]
        else if (wt < 0.75_dp) then
          wu = (wt - 0.50_dp) / 0.25_dp
          pv_lut%rgb(:, ci) = [nint(100.0_dp + 148.0_dp * wu), nint(180.0_dp - 24.0_dp * wu), nint(190.0_dp - 128.0_dp * wu)]
        else
          wu = (wt - 0.75_dp) / 0.25_dp
          pv_lut%rgb(:, ci) = [nint(248.0_dp - 12.0_dp * wu), nint(156.0_dp - 102.0_dp * wu), nint(62.0_dp + 114.0_dp * wu)]
        end if
      end do
    end if

    if (sim%layer == EARTH_LAYER_DATA) then
      write(legend, '(a,g0.5,a,g0.5,a)') 'Scale  ', sim%ext_min, '  to  ', sim%ext_max, '   /   Preview only'
      call write_earth_showcase_png(path, rgb, size(rgb, 2), size(rgb, 3), trim(data_title), &
           trim(data_details), trim(legend), st, scale_lut=lut)
    else if (sim%has_hurdat) then
      title = 'EARTH ~ Hurricane ' // trim(sim%hd_name) // ' (' // trim(sim%hd_id) // ')'
      call earth_hurdat_subtitle(sim, subtitle)
      call write_earth_showcase_png(path, rgb, size(rgb, 2), size(rgb, 3), trim(title), &
           trim(subtitle), 'Holland 1980 vortex ~ NOAA Best Track', st)
    else if (sim%use_prog_swe) then
      if (sim%use_prog_swe2) then
        title = 'EARTH ~ 2-Layer Baroclinic SWE ~ ' // trim(earth_layer_name(sim%layer))
        subtitle = trim(earth_prognostic_subtitle(sim))
        legend = '2-Layer Phillips C-grid ~ RK4 + 5-smooth polar FFT'
      else
        title = 'EARTH ~ Prognostic Spherical SWE ~ ' // trim(earth_layer_name(sim%layer))
        subtitle = trim(earth_prognostic_subtitle(sim))
        legend = 'Sadourny C-grid ~ RK4 + 5-smooth polar FFT'
      end if
      if (use_cbar) then
        call write_earth_showcase_png(path, rgb, size(rgb, 2), size(rgb, 3), trim(title), &
             trim(subtitle), trim(legend), st, scale_lut=pv_lut, cbar_lo=trim(cb_lo), &
             cbar_hi=trim(cb_hi), cbar_title=trim(cb_ttl))
      else
        call write_earth_showcase_png(path, rgb, size(rgb, 2), size(rgb, 3), trim(title), &
             trim(subtitle), trim(legend), st)
      end if
    else if (sim%has_real_atmo) then
      title = 'EARTH ~ ' // trim(earth_proj_name(sim%proj)) // ' ~ ' // trim(earth_layer_name(sim%layer))
      subtitle = trim(data_details)
      if (sim%atmo_nt > 1 .and. len_trim(sim%atmo_cur_utc) > 0) then
        subtitle = trim(data_details) // ' ~ ' // trim(sim%atmo_cur_utc)
      end if
      if (index(to_lower_str(sim%ext_label), 'open-meteo') > 0) then
        legend = 'Open-Meteo Global ~ CC BY 4.0'
      else if (len_trim(sim%ext_label) > 0) then
        legend = trim(sim%ext_label)
      else
        legend = 'swirltran ~ global atmosphere'
      end if
      if (sim%has_events) legend = trim(earth_events_subtitle(sim))
      if (use_cbar) then
        call write_earth_showcase_png(path, rgb, size(rgb, 2), size(rgb, 3), trim(title), &
             trim(subtitle), trim(legend), st, scale_lut=pv_lut, cbar_lo=trim(cb_lo), &
             cbar_hi=trim(cb_hi), cbar_title=trim(cb_ttl))
      else
        call write_earth_showcase_png(path, rgb, size(rgb, 2), size(rgb, 3), trim(title), &
             trim(subtitle), trim(legend), st)
      end if
    else
      title = 'EARTH ~ ' // trim(earth_proj_name(sim%proj)) // ' ~ ' // trim(earth_layer_name(sim%layer))
      subtitle = 'Global Atmosphere ~ Rossby-Haurwitz R=4 Jets & Coriolis Cyclones'
      if (sim%has_events) then
        subtitle = trim(earth_events_subtitle(sim))
      else if (sim%n_disasters > 0) then
        write(subtitle, '(a,i0,a,a)') 'Planetary Disasters (', sim%n_disasters, ')  ', &
             trim(earth_disaster_name(sim%disasters(sim%n_disasters)%kind))
      end if
      if (use_cbar) then
        call write_earth_showcase_png(path, rgb, size(rgb, 2), size(rgb, 3), trim(title), &
             trim(subtitle), 'swirltran ~ global atmosphere', st, scale_lut=pv_lut, &
             cbar_lo=trim(cb_lo), cbar_hi=trim(cb_hi), cbar_title=trim(cb_ttl))
      else
        call write_earth_showcase_png(path, rgb, size(rgb, 2), size(rgb, 3), trim(title), &
             trim(subtitle), 'swirltran ~ global atmosphere', st)
      end if
    end if
  end subroutine save_earth_view

  !> Run Wave 6 D2Q9 + D2Q5 thermal Lattice Boltzmann demo (--demo lbm).
  subroutine run_lbm_demo(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, ra_in, pr_in, sync_on, hud_on, skip_alt, is_headless, &
       print_stats, live_keys, hyst, decay, cap_path)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    real(dp), intent(in) :: ra_in, pr_in
    logical, intent(in) :: sync_on, hud_on, skip_alt, is_headless, print_stats, live_keys
    real(sp), intent(in) :: decay
    character(len=*), intent(in) :: cap_path

    type(lbm_sim_t) :: sim
    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst, tty_st
    type(run_summary_t) :: srec
    real(sp), allocatable :: disp(:, :)
    character(len=160) :: hud
    integer :: nframes, f, s, plain_stride, cur_tid
    integer(i64) :: c_rate, c_run0, c_run1, c_target
    real(dp) :: target_dt_s, ra_use, tau_f, tau_t, nu_lbm, kap_lbm
    logical :: paused, do_step, cur_hud, quit_now

    if (nframes_opt > 0) then
      nframes = nframes_opt
    else
      nframes = target_fps * dur_sec
    end if
    cur_tid = tid
    cur_hud = hud_on
    paused = .false.
    quit_now = .false.
    ! Keep BGK relaxation safely above 0.51 and Mach <= 0.1.
    ra_use = min(ra_in, 5.0e4_dp)
    nu_lbm = max(0.008_dp, 0.08_dp * real(h, dp) * sqrt(pr_in / max(ra_use, 100.0_dp)))
    kap_lbm = nu_lbm / pr_in
    tau_f = max(0.525_dp, 3.0_dp * nu_lbm + 0.5_dp)
    tau_t = max(0.525_dp, 3.0_dp * kap_lbm + 0.5_dp)

    call lbm_init(sim, w, h, tau_f, LBM_BC_CAVITY_THERMAL, rst, &
         thermal_on=.true., tau_t=tau_t, seed=42_i64)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message)
      stop 1, quiet=.true.
    end if
    call lbm_init_thermal_plumes(sim, ra_use, pr_in, seed=42_i64)
    allocate(disp(w, h))
    disp = 0.0_sp

    if (.not. is_headless) then
      call renderer_init(r, w, h, color_mode, cur_tid, rst, &
           use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
           display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call lbm_destroy(sim)
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
      if (color_mode /= MODE_PLAIN) then
        call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
        if (live_keys) call tty_enter_raw(tty, tty_st)
      end if
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)
    call system_clock(c_run0)
    c_target = c_run0

    f = 0
    do while ((continuous_vis .and. tty%raw_active) .or. f < nframes)
      f = f + 1
      call poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
           cur_hud, cur_tid, quit_now)
      if (quit_now) exit
      if (do_step) then
        do s = 1, 6
          call lbm_step(sim)
        end do
      end if
      call lbm_display_field(sim, disp)
      call record_scene_frame(movie, disp, cur_tid, target_fps, tty)
      if (.not. is_headless) then
        if (color_mode == MODE_PLAIN) then
          if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
            call plain_write_sentence(output_unit, f, disp, w, h)
          end if
        else
          hud = ''
          if (cur_hud) then
            write(hud, '(a,es8.2,a,f4.2,a,f5.3,a,i0)') &
                 ' lbm D2Q9+D2Q5 Ra=', ra_use, ' Pr=', pr_in, &
                 ' tau=', sim%tau_f, ' step=', sim%step_count
          end if
          call write_modern_frame(r, disp, output_unit, 'XII. Lattice Boltzmann', &
               trim(hud), cur_tid, cur_hud, paused, .false., rst)
          if (.not. status_is_ok(rst)) then
            call tty_restore(tty, output_unit)
            call renderer_destroy(r)
            call lbm_destroy(sim)
            write(error_unit, '(a)') trim(rst%message)
            stop 1, quiet=.true.
          end if
        end if
        call pace_frame(c_target, c_rate, target_dt_s, tty, paused)
      end if
    end do

    call system_clock(c_run1)
    if (.not. is_headless) then
      call tty_restore(tty, output_unit)
      call renderer_destroy(r)
    end if

    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), disp, w, h, cur_tid, 'swirltran fluid physics', rst)
      if (.not. status_is_ok(rst)) then
        call lbm_destroy(sim)
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if

    if (is_headless .or. print_stats) then
      srec%scenario = 'lbm_thermal'
      srec%advection = 'd2q9_pull'
      srec%pressure = 'bgk_guo'
      srec%nx = w; srec%ny = h; srec%steps = sim%step_count
      srec%max_div_sf = 0.0_dp
      srec%ke = lbm_kinetic_energy(sim)
      srec%enstrophy = 0.0_dp
      srec%nu_phys = sim%nu
      srec%checksum = lbm_checksum(sim)
      srec%wall_ms = 1000.0_dp * real(c_run1 - c_run0, dp) / real(c_rate, dp)
      srec%passed = (srec%ke >= 0.0_dp)
      call write_run_summary(output_unit, srec, as_json=json_out)
    end if

    deallocate(disp)
    call lbm_destroy(sim)
  end subroutine run_lbm_demo

  subroutine run_noise_demo(color_mode, tid, w, h, target_fps, dur_sec, &
       nframes_opt, dmode, sync_on, hud_on, skip_alt, print_stats, hyst, decay, cap_path)
    integer, intent(in) :: color_mode, tid, w, h, target_fps, dur_sec, nframes_opt, hyst
    character(len=*), intent(in) :: dmode, cap_path
    logical, intent(in) :: sync_on, hud_on, skip_alt, print_stats
    real(sp), intent(in) :: decay

    type(renderer_t) :: r
    type(tty_state_t) :: tty
    type(apng_writer_t) :: movie
    type(status_t) :: rst
    real(sp), allocatable :: field(:, :)
    real(dp), allocatable :: gen_ms(:), build_ms(:), write_ms(:), total_ms(:), fbytes(:)
    character(len=160) :: hud
    integer, parameter :: MAX_STATS_CAP = 200000
    integer :: nframes, stats_cap, stats_n, f, i, j, plain_stride, steady_start, steady_n
    integer(i64) :: c_rate, c_run0, c_run1, c0, c_gen, c1, c2, c_target
    real(dp) :: cpu0, cpu1, inv_rate_ms, target_dt_s, wall_s, cpu_pct
    real(dp) :: p50_g, p99_g, p50_b, p99_b, p50_w, p99_w, p50_t, p99_t
    real(dp) :: mean_bytes, p50_bytes, p99_bytes
    integer(i64), parameter :: DEMO_SEED = 42_i64

    if (nframes_opt > 0) then
      nframes = nframes_opt
    else
      nframes = target_fps * dur_sec
    end if
    stats_cap = merge(min(nframes, MAX_STATS_CAP), 1, print_stats)
    stats_n = 0

    allocate(field(w, h))
    allocate(gen_ms(stats_cap), build_ms(stats_cap), write_ms(stats_cap), &
         total_ms(stats_cap), fbytes(stats_cap))
    field = 0.0_sp

    call renderer_init(r, w, h, color_mode, tid, rst, &
         use_sync=sync_on, hysteresis=hyst, decay_lambda=decay, quant_step=quant_step, &
         display_profile=display_prof, dither=merge(dither_on, color_mode == MODE_256, dither_set))
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message)
      stop 1, quiet=.true.
    end if

    call system_clock(count_rate=c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    inv_rate_ms = 1000.0_dp / real(c_rate, dp)
    target_dt_s = 1.0_dp / real(target_fps, dp)
    plain_stride = max(1, target_fps)

    if (color_mode /= MODE_PLAIN) then
      call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
    end if

    call cpu_time(cpu0)
    call system_clock(c_run0)
    c_target = c_run0

    do f = 1, nframes
      call system_clock(c0)

      if (dmode == 'white') then
        do concurrent (j = 1:h, i = 1:w)
          field(i, j) = counter_noise_f32(DEMO_SEED, i, j, f)
        end do
      else
        call swirl_demo_field(field, w, h, f, DEMO_SEED)
      end if
      call record_scene_frame(movie, field, tid, target_fps, tty)
      call system_clock(c_gen)

      if (color_mode == MODE_PLAIN) then
        call system_clock(c1)
        if (f == 1 .or. mod(f, plain_stride) == 0 .or. f == nframes) then
          call plain_write_sentence(output_unit, f, field, w, h)
        end if
        call system_clock(c2)
        if (print_stats .and. f <= stats_cap) fbytes(f) = 0.0_dp
      else
        hud = ''
        if (hud_on) then
          write(hud, '(a,a,a,i0,a,i0,a,i0,a,f6.1,a)') &
               ' swirltran  theme=', trim(palette_theme_name(tid)), &
               '  grid=', w, 'x', h, '  step=', f, &
               '  last=', real(renderer_frame_bytes(r), dp) / 1000.0_dp, ' KB'
        end if
        call renderer_build_frame(r, field, hud, rst)
        call system_clock(c1)
        if (status_is_ok(rst)) call renderer_write_frame(r, output_unit, rst)
        call system_clock(c2)
        if (.not. status_is_ok(rst)) then
          call tty_restore(tty, output_unit)
          call renderer_destroy(r)
          write(error_unit, '(a)') trim(rst%message)
          stop 1, quiet=.true.
        end if
        if (print_stats .and. f <= stats_cap) fbytes(f) = real(renderer_frame_bytes(r), dp)
      end if

      if (print_stats .and. f <= stats_cap) then
        stats_n = f
        gen_ms(f)   = real(c_gen - c0, dp) * inv_rate_ms
        build_ms(f) = real(c1 - c_gen, dp) * inv_rate_ms
        write_ms(f) = real(c2 - c1, dp) * inv_rate_ms
        total_ms(f) = real(c2 - c0, dp) * inv_rate_ms
      end if

      call pace_frame(c_target, c_rate, target_dt_s, tty, .false.)
      if (nframes_opt <= 0) then
        call system_clock(c2)
        if (real(c2 - c_run0, dp) >= real(dur_sec, dp) * real(c_rate, dp)) exit
      end if
    end do

    call system_clock(c_run1)
    call cpu_time(cpu1)
    call tty_restore(tty, output_unit)
    call renderer_destroy(r)

    call finish_scene_movie(movie)
    if (len_trim(cap_path) > 0) then
      call save_scene_png(trim(cap_path), field, w, h, tid, 'swirltran field', rst)
      if (.not. status_is_ok(rst)) then
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved screenshot: ', trim(cap_path)
    end if

    if (print_stats .and. stats_n >= 1) then
      wall_s = max(1.0e-9_dp, real(c_run1 - c_run0, dp) / real(c_rate, dp))
      cpu_pct = 100.0_dp * max(0.0_dp, cpu1 - cpu0) / wall_s
      steady_start = merge(2, 1, stats_n >= 2)
      steady_n = stats_n - steady_start + 1
      call percentiles(gen_ms, stats_n, p50_g, p99_g)
      call percentiles(build_ms, stats_n, p50_b, p99_b)
      call percentiles(write_ms, stats_n, p50_w, p99_w)
      call percentiles(total_ms, stats_n, p50_t, p99_t)
      mean_bytes = sum(fbytes(steady_start:stats_n)) / real(steady_n, dp)
      call percentiles(fbytes(steady_start:stats_n), steady_n, p50_bytes, p99_bytes)
      write(output_unit, '(a)') '--- swirltran Wave 1 noise demo stats ---'
      write(output_unit, '(a,a,a,i0,a,i0,a,i0,a,i0,a,f6.2)') &
           'mode=', trim(dmode), ' grid=', w, 'x', h, &
           ' frames=', stats_n, ' target_fps=', target_fps, &
           ' achieved_fps=', real(stats_n, dp) / wall_s
      write(output_unit, '(a,a,a,i0,a,f4.2,a,l1)') &
           'theme=', trim(palette_theme_name(tid)), ' hysteresis=', hyst, &
           ' decay=', decay, ' sync=', sync_on
      write(output_unit, '(a,f9.3,a,f9.3,a)') &
           'field_gen_ms:    p50=', p50_g, '  p99=', p99_g, ' ms'
      write(output_unit, '(a,f9.3,a,f9.3,a)') &
           'frame_build_ms:  p50=', p50_b, '  p99=', p99_b, ' ms'
      write(output_unit, '(a,f9.3,a,f9.3,a)') &
           'frame_write_ms:  p50=', p50_w, '  p99=', p99_w, ' ms'
      write(output_unit, '(a,f9.3,a,f9.3,a)') &
           'frame_total_ms:  p50=', p50_t, '  p99=', p99_t, ' ms'
      write(output_unit, '(a,f8.1,a)') &
           'frame1_bytes:    ', fbytes(1), ' B (initial full paint)'
      write(output_unit, '(a,f8.1,a,f8.1,a,f8.1,a)') &
           'bytes_per_frame: mean=', mean_bytes, '  p50=', p50_bytes, &
           '  p99=', p99_bytes, ' B (frames 2..N)'
      write(output_unit, '(a,f7.3,a,f6.1,a)') &
           'wall_seconds:    ', wall_s, ' s   pacing_cpu=', cpu_pct, '%'
      write(output_unit, '(a,a)') 'compiler: ', compiler_version()
    end if

    deallocate(field, gen_ms, build_ms, write_ms, total_ms, fbytes)
  end subroutine run_noise_demo

  !> Switch live renderer theme and adapt phosphor decay to the tube unless explicitly fixed.
  subroutine apply_live_theme_decay(r, tid, target_fps)
    type(renderer_t), intent(inout) :: r
    integer, intent(in) :: tid, target_fps
    type(status_t) :: tst
    real(sp) :: tau_ms

    call renderer_set_theme(r, tid, tst)
    if (.not. status_is_ok(tst)) return
    if ((.not. afterglow_explicit) .and. &
        (art_mode .or. display_prof == DISPLAY_CRT .or. r%decay_lambda > 0.0_sp)) then
      tau_ms = palette_default_afterglow_ms(tid)
      call renderer_set_decay(r, min(0.99_sp, exp(-1000.0_sp / (real(max(1, target_fps), sp) * tau_ms))))
    end if
  end subroutine apply_live_theme_decay

  !> Cycle display optics (oled -> crt -> vector -> lcd) and adapt CRT tube afterglow cleanly.
  subroutine apply_live_display_optics(r, target_fps, cur_tid)
    type(renderer_t), intent(inout) :: r
    integer, intent(in) :: target_fps, cur_tid
    real(sp) :: tau_ms

    display_prof = mod(display_prof, NUM_DISPLAY_PROFILES) + 1
    call renderer_set_display(r, display_prof)
    if ((.not. afterglow_explicit) .and. (.not. art_mode)) then
      if (display_prof == DISPLAY_CRT) then
        tau_ms = palette_default_afterglow_ms(cur_tid)
        call renderer_set_decay(r, min(0.99_sp, exp(-1000.0_sp / (real(max(1, target_fps), sp) * tau_ms))))
      else
        call renderer_set_decay(r, 0.0_sp)
      end if
    end if
  end subroutine apply_live_display_optics

  !> Build and atomically write a standalone solver frame with 2026+ TUI status bar
  !> and optional floating Look & Optics / Controls Command Palette.
  subroutine write_modern_frame(r, field, unit_no, title, hud_detail, cur_tid, &
       hud_on, paused, drifters_on, rst, u_fld, v_fld, mask_nodata)
    type(renderer_t), intent(inout) :: r
    real(sp), intent(in) :: field(:, :)
    integer, intent(in) :: unit_no, cur_tid
    character(len=*), intent(in) :: title, hud_detail
    logical, intent(in) :: hud_on, paused, drifters_on
    type(status_t), intent(out) :: rst
    real(sp), intent(in), optional :: u_fld(:, :), v_fld(:, :)
    logical, intent(in), optional :: mask_nodata(:, :)
    character(len=:), allocatable :: status_ansi, modal_ansi, gbuf
    integer, allocatable :: frgb(:, :, :)
    real(sp), allocatable :: lic_buf(:, :), u_tan(:, :), v_tan(:, :)
    character(len=64) :: toast_now
    integer :: cmode_cap, glen, li, lj

    if (gfx_proto /= GFX_HALF .or. contours_on .or. shade_on .or. lic_on) then
      if (gfx_proto == GFX_BRAILLE) then
        call gfx_build_braille_frame(field, r%nx, r%ny, r%plut, r%mode, gbuf, glen, rst, &
             use_sync=r%use_sync)
        if (status_is_ok(rst)) call gfx_write_bytes(gbuf, glen, unit_no, rst)
        if (allocated(gbuf)) deallocate(gbuf)
        return
      end if
      allocate(frgb(3, r%nx, r%ny))
      call flowviz_scalar_to_rgb(field, r%nx, r%ny, r%plut, frgb, dither=.true.)
      if (lic_on) then
        if (.not. paused) lic_phase = modulo(lic_phase + 0.045_sp, 1.0_sp)
        allocate(lic_buf(r%nx, r%ny))
        if (present(u_fld) .and. present(v_fld)) then
          call flowviz_lic(u_fld, v_fld, r%nx, r%ny, lic_phase, lic_buf, periodic=.false., half_len=6)
        else
          allocate(u_tan(r%nx, r%ny), v_tan(r%nx, r%ny))
          do concurrent (lj = 1:r%ny, li = 1:r%nx)
            u_tan(li, lj) = -(field(li, min(r%ny, lj + 1)) - field(li, max(1, lj - 1)))
            v_tan(li, lj) =  (field(min(r%nx, li + 1), lj) - field(max(1, li - 1), lj))
          end do
          call flowviz_lic(u_tan, v_tan, r%nx, r%ny, lic_phase, lic_buf, periodic=.false., half_len=6)
          deallocate(u_tan, v_tan)
        end if
        call flowviz_blend_lic_rgb(frgb, lic_buf, r%nx, r%ny, 0.72_sp)
        deallocate(lic_buf)
      end if
      if (shade_on) call flowviz_shade_heightfield(frgb, field, r%nx, r%ny, &
           10.0_sp, 315.0_sp, 42.0_sp, 0.30_sp)
      if (contours_on) call flowviz_overlay_contours(frgb, field, r%nx, r%ny, &
           10, r%plut%rgb(:, 248), 0.65_sp)
      if (present(mask_nodata)) then
        do concurrent (lj = 1:r%ny, li = 1:r%nx)
          if (mask_nodata(li, lj)) then
            frgb(1, li, lj) = 54; frgb(2, li, lj) = 58; frgb(3, li, lj) = 66
          end if
        end do
      end if
      call write_modern_rgb_frame(r, frgb, unit_no, title, hud_detail, cur_tid, &
           hud_on, paused, drifters_on, rst)
      deallocate(frgb)
      return
    end if

    toast_now = ''
    if (solo_toast_frames > 0) then
      toast_now = trim(solo_toast)
      solo_toast_frames = solo_toast_frames - 1
    end if
    if (solo_hud_auto .and. solo_hud_awake > 0 .and. (.not. paused) .and. (.not. solo_pstate%open)) then
      solo_hud_awake = solo_hud_awake - 1
    end if
    if (hud_on .and. ((.not. solo_hud_auto) .or. solo_hud_awake > 0 .or. paused .or. &
                      solo_pstate%open .or. len_trim(toast_now) > 0)) then
      cmode_cap = ART_CAPTION_CONTROLS
    else
      cmode_cap = ART_CAPTION_OFF
    end if
    status_ansi = tui_build_status_bar(r%mode, r%plut, r%nrows + 1, r%nx, &
         trim(title), trim(hud_detail), trim(palette_theme_name(cur_tid)), &
         trim(display_profile_name(display_prof)), 0.0_sp, .false., .false., &
         paused, drifters_on, cmode_cap, trim(toast_now))
    if (solo_pstate%open) then
      modal_ansi = tui_build_palette_overlay(solo_pstate, r%mode, r%plut, r%nx, r%nrows, &
           1, cur_tid, display_prof, drifters_on, .false., .false.)
    else
      modal_ansi = ''
    end if
    call renderer_build_frame(r, field, '', rst)
    if (status_is_ok(rst)) then
      call tui_write_frame_with_chrome(r, unit_no, status_ansi, modal_ansi, rst)
    end if
  end subroutine write_modern_frame

  !> Build and atomically write a 24-bit RGB solver frame with full 2026+ TUI status bar
  !> and floating Look & Optics / Controls Command Palette intact.
  subroutine write_modern_rgb_frame(r, rgb, unit_no, title, hud_detail, cur_tid, &
       hud_on, paused, drifters_on, rst)
    type(renderer_t), intent(inout) :: r
    integer, intent(in) :: rgb(:, :, :)
    integer, intent(in) :: unit_no, cur_tid
    character(len=*), intent(in) :: title, hud_detail
    logical, intent(in) :: hud_on, paused, drifters_on
    type(status_t), intent(out) :: rst
    character(len=:), allocatable :: status_ansi, modal_ansi
    character(len=64) :: toast_now
    integer :: cmode_cap

    if (gfx_proto == GFX_KITTY .or. gfx_proto == GFX_SIXEL .or. gfx_proto == GFX_SEXTANT) then
      if ((gfx_proto == GFX_KITTY .or. gfx_proto == GFX_SIXEL) .and. (r%nx < 480 .or. r%ny < 270)) then
        block
          integer :: sw_px, sh_px
          integer, allocatable :: rgb_up(:, :, :)
          sw_px = max(640, min(1280, merge(env_cols * 9, r%nx * 6, env_found .and. env_cols >= 40)))
          sh_px = max(360, min(720, nint(real(sw_px, dp) * real(r%ny, dp) / real(max(1, r%nx), dp))))
          if (gfx_proto == GFX_SIXEL) sh_px = max(144, (sh_px / 6) * 6)
          allocate(rgb_up(3, sw_px, sh_px))
          call flowviz_upscale_rgb(rgb, r%nx, r%ny, rgb_up, sw_px, sh_px)
          call write_rgb_gfx_frame(rgb_up, sw_px, sh_px, r%mode, r%use_sync, rst, unit_no)
          deallocate(rgb_up)
        end block
      else
        call write_rgb_gfx_frame(rgb, r%nx, r%ny, r%mode, r%use_sync, rst, unit_no)
      end if
      return
    end if

    toast_now = ''
    if (solo_toast_frames > 0) then
      toast_now = trim(solo_toast)
      solo_toast_frames = solo_toast_frames - 1
    end if
    if (solo_hud_auto .and. solo_hud_awake > 0 .and. (.not. paused) .and. (.not. solo_pstate%open)) then
      solo_hud_awake = solo_hud_awake - 1
    end if
    if (hud_on .and. ((.not. solo_hud_auto) .or. solo_hud_awake > 0 .or. paused .or. &
                      solo_pstate%open .or. len_trim(toast_now) > 0)) then
      cmode_cap = ART_CAPTION_CONTROLS
    else
      cmode_cap = ART_CAPTION_OFF
    end if
    status_ansi = tui_build_status_bar(r%mode, r%plut, r%nrows + 1, r%nx, &
         trim(title), trim(hud_detail), trim(palette_theme_name(cur_tid)), &
         trim(display_profile_name(display_prof)), 0.0_sp, .false., .false., &
         paused, drifters_on, cmode_cap, trim(toast_now))
    if (solo_pstate%open) then
      modal_ansi = tui_build_palette_overlay(solo_pstate, r%mode, r%plut, r%nx, r%nrows, &
           1, cur_tid, display_prof, drifters_on, .false., .false.)
    else
      modal_ansi = ''
    end if
    call renderer_build_rgb_frame(r, rgb, '', rst)
    if (status_is_ok(rst)) then
      call tui_write_frame_with_chrome(r, unit_no, status_ansi, modal_ansi, rst)
    end if
  end subroutine write_modern_rgb_frame

  !> Emit a 24-bit RGB canvas through Kitty, Sixel, or Unicode 13 Sextant graphics.
  !> Uses Kitty in-place animation frames (a=f,r=1) on native Kitty after frame 1
  !> and persistent Sixel color registers (CSI ? 1070 l) on terminals that support them.
  subroutine write_rgb_gfx_frame(rgb, w, h, color_mode, sync_on, rst, out_u, max_colors)
    integer, intent(in) :: w, h, color_mode
    integer, intent(in) :: rgb(3, w, h)
    logical, intent(in) :: sync_on
    type(status_t), intent(out) :: rst
    integer, intent(in), optional :: out_u, max_colors
    character(len=:), allocatable :: gbuf
    integer :: glen, u_dst, fno, six_n

    u_dst = output_unit
    if (present(out_u)) u_dst = out_u
    six_n = 128
    if (present(max_colors)) six_n = max(16, min(232, max_colors))
    if (w /= gfx_last_w .or. h /= gfx_last_h) then
      if (gfx_last_w > 0 .and. gfx_last_h > 0) then
        ! Clear previous canvas on any dimension change so zero ghost frames remain.
        block
          character(len=*), parameter :: CLR_KITTY = achar(27) // '_Ga=d,d=a,q=2' // achar(27) // '\' // &
               achar(27) // '[2J' // achar(27) // '[H'
          character(len=*), parameter :: CLR_SCREEN = achar(27) // '[2J' // achar(27) // '[H'
          if (gfx_proto == GFX_KITTY) then
            call gfx_write_bytes(CLR_KITTY, len(CLR_KITTY), u_dst, rst)
          else
            call gfx_write_bytes(CLR_SCREEN, len(CLR_SCREEN), u_dst, rst)
          end if
        end block
      end if
      gfx_frame_seq = 0
      gfx_last_w = w
      gfx_last_h = h
    end if
    gfx_frame_seq = gfx_frame_seq + 1

    if (gfx_proto == GFX_KITTY) then
      fno = merge(gfx_frame_seq, 1, gfx_kitty_anim)
      if (env_found .and. env_cols >= 24 .and. env_rows >= 10) then
        call gfx_build_kitty_png(rgb, w, h, gbuf, glen, rst, use_sync=sync_on, &
             frame_no=fno, disp_cols=env_cols, disp_rows=max(8, env_rows - 1))
      else
        call gfx_build_kitty_png(rgb, w, h, gbuf, glen, rst, use_sync=sync_on, frame_no=fno)
      end if
    else if (gfx_proto == GFX_SIXEL) then
      if (gfx_sixel_persist .and. (.not. gfx_sixel_primed)) then
        call gfx_build_sixel_palette_init(gbuf, glen)
        call gfx_write_bytes(gbuf, glen, u_dst, rst)
        if (allocated(gbuf)) deallocate(gbuf)
        if (.not. status_is_ok(rst)) return
        gfx_sixel_primed = .true.
      end if
      call gfx_build_sixel(rgb, w, h, gbuf, glen, rst, use_sync=sync_on, &
           emit_palette=(.not. gfx_sixel_persist), max_colors=six_n)
    else
      call gfx_build_sextant_frame(rgb, w, h, color_mode, gbuf, glen, rst, use_sync=sync_on)
    end if
    if (status_is_ok(rst)) call gfx_write_bytes(gbuf, glen, u_dst, rst)
    if (allocated(gbuf)) deallocate(gbuf)
  end subroutine write_rgb_gfx_frame

  !> Uniform live POSIX keyboard + SGR 1006 mouse handler shared across interactive presets,
  !> including the 2026+ floating Look & Optics / Controls Command Palette (Tab, /, ?).
  subroutine poll_live_controls(tty, r, live_keys, is_headless, paused, do_step, &
       cur_hud, cur_tid, quit_now, pulse_req, w_grid, h_grid, mouse_hit, &
       mouse_gx, mouse_gy, mouse_btn, part_toggle, allow_palette, orbit_toggle, view_next, &
       extra_key, mouse_wheel)
    type(tty_state_t), intent(in) :: tty
    type(renderer_t), intent(inout) :: r
    logical, intent(in) :: live_keys, is_headless
    logical, intent(inout) :: paused, cur_hud
    logical, intent(out) :: do_step, quit_now
    integer, intent(inout) :: cur_tid
    logical, intent(out), optional :: pulse_req, mouse_hit, view_next
    integer, intent(in), optional :: w_grid, h_grid
    real(sp), intent(out), optional :: mouse_gx, mouse_gy
    integer, intent(out), optional :: mouse_btn, extra_key, mouse_wheel
    logical, intent(inout), optional :: part_toggle
    logical, intent(in), optional :: allow_palette
    logical, intent(inout), optional :: orbit_toggle
    type(tty_event_t) :: ev
    integer :: key_code, ev_i, wg, hg, tui_act, tui_val
    logical :: got_key, was_open, can_pal

    can_pal = (r%nx >= 46 .and. r%nrows >= 12 .and. gfx_proto == GFX_HALF)
    if (present(allow_palette)) can_pal = can_pal .and. allow_palette

    do_step = .not. paused
    quit_now = .false.
    if (present(pulse_req)) pulse_req = .false.
    if (present(view_next)) view_next = .false.
    if (present(mouse_hit)) mouse_hit = .false.
    if (present(mouse_gx)) mouse_gx = 0.5_sp
    if (present(mouse_gy)) mouse_gy = 0.5_sp
    if (present(mouse_btn)) mouse_btn = 0
    if (present(extra_key)) extra_key = 0
    if (present(mouse_wheel)) mouse_wheel = 0
    if (.not. (live_keys .and. (.not. is_headless) .and. tty%raw_active)) return

    wg = 160; hg = 96
    if (present(w_grid)) wg = max(2, w_grid)
    if (present(h_grid)) hg = max(2, h_grid)

    got_key = .false.; key_code = 0
    was_open = solo_pstate%open
    do ev_i = 1, 32
      call tty_poll_event(tty, ev)
      if (ev%kind == EV_KEY) then
        got_key = .true.; key_code = ev%key_code
        exit
      else if (ev%kind == EV_MOUSE) then
        solo_hud_awake = max(60, 4 * fps)
        if (ev%mouse_press .and. (ev%mouse_btn == 64 .or. ev%mouse_btn == 65)) then
          if (present(mouse_wheel)) mouse_wheel = merge(1, -1, ev%mouse_btn == 64)
        else if (ev%mouse_press .and. iand(ev%mouse_btn, 64) == 0 .and. &
            iand(ev%mouse_btn, 3) /= 3) then
          if (solo_pstate%open) then
            if (iand(ev%mouse_btn, 32) == 0) then
              call tui_palette_hit_test(solo_pstate, ev%mouse_col, ev%mouse_row, &
                   r%nx, r%nrows, .false., tui_act, tui_val)
              call apply_solo_tui_action(tui_act, tui_val, r, cur_tid, paused, do_step, part_toggle)
            end if
          else if (ev%mouse_row >= r%nrows + 1 .and. iand(ev%mouse_btn, 32) == 0) then
            call tui_status_hit_test(ev%mouse_col, r%nx, .false., tui_act)
            call apply_solo_tui_action(tui_act, 0, r, cur_tid, paused, do_step, part_toggle)
          else if (present(mouse_hit)) then
            mouse_hit = .true.
            if (present(mouse_gx)) mouse_gx = real(ev%mouse_col - 1, sp) / real(wg - 1, sp)
            if (present(mouse_gy)) mouse_gy = real(2 * (ev%mouse_row - 1), sp) / real(hg - 1, sp)
            if (present(mouse_btn)) mouse_btn = ev%mouse_btn
          end if
        end if
      else
        exit
      end if
    end do

    if (got_key) then
      solo_hud_awake = max(60, 4 * fps)
      if (solo_pstate%open) then
        if (key_code == 3) then
          quit_now = .true.
        else
          call tui_palette_handle_key(solo_pstate, key_code, .false., tui_act, tui_val)
          call apply_solo_tui_action(tui_act, tui_val, r, cur_tid, paused, do_step, part_toggle)
        end if
      else
        key_code = normalize_key_lower(key_code)
        if (key_code == iachar('q') .or. key_code == 3 .or. key_code == KEY_ESC) then
          quit_now = .true.
        else if ((key_code == KEY_TAB .or. key_code == iachar('/')) .and. can_pal) then
          call tui_palette_open(solo_pstate, TUI_TAB_LOOK, 1, .false.)
        else if (key_code == iachar('?') .and. can_pal) then
          call tui_palette_open(solo_pstate, TUI_TAB_HELP, 1, .false.)
        else if (key_code == iachar('p') .or. key_code == KEY_SPACE) then
          paused = .not. paused
          do_step = .not. paused
        else if (key_code == iachar('.')) then
          do_step = .true.
        else if (key_code == iachar('o')) then
          if (present(part_toggle)) then
            part_toggle = .not. part_toggle
            solo_toast = merge('drifters: on ', 'drifters: off', part_toggle)
            solo_toast_frames = 45
          end if
        else if (key_code == iachar('h')) then
          if (solo_hud_auto .and. cur_hud) then
            solo_hud_auto = .false.; cur_hud = .true.
            solo_toast = 'hud: pinned bar'
          else if (cur_hud) then
            cur_hud = .false.
            solo_toast = 'hud: zen hidden (h/Tab)'
          else
            solo_hud_auto = .true.; cur_hud = .true.
            solo_hud_awake = max(60, 4 * fps)
            solo_toast = 'hud: auto-hide (4s)'
          end if
          solo_toast_frames = 55
        else if (key_code == iachar('t')) then
          cur_tid = mod(cur_tid, NUM_THEMES) + 1
          call apply_live_theme_decay(r, cur_tid, fps)
          solo_toast = 'theme: ' // trim(palette_theme_name(cur_tid))
          solo_toast_frames = 45
        else if (key_code == iachar('l')) then
          lic_on = .not. lic_on
          solo_toast = merge('flow LIC: on ', 'flow LIC: off', lic_on)
          solo_toast_frames = 45
        else if (key_code == iachar('m') .and. present(view_next)) then
          view_next = .true.
        else if (key_code == iachar('c')) then
          contours_on = .not. contours_on
          solo_toast = merge('contours: on ', 'contours: off', contours_on)
          solo_toast_frames = 45
        else if (key_code == iachar('e')) then
          shade_on = .not. shade_on
          solo_toast = merge('2.5D relief: on ', '2.5D relief: off', shade_on)
          solo_toast_frames = 45
        else if (key_code == iachar('d')) then
          call apply_live_display_optics(r, fps, cur_tid)
          solo_toast = 'optics: ' // trim(display_profile_name(display_prof))
          solo_toast_frames = 45
        else if (key_code == iachar('v') .or. key_code == iachar('+')) then
          if (present(pulse_req)) pulse_req = .true.
        else if (key_code == iachar('a')) then
          if (present(orbit_toggle)) then
            orbit_toggle = .not. orbit_toggle
            solo_toast = merge('auto-orbit: on ', 'auto-orbit: off', orbit_toggle)
            solo_toast_frames = 45
          end if
        else if (present(extra_key)) then
          extra_key = key_code
        end if
      end if
    end if
    if (was_open .and. (.not. solo_pstate%open)) call renderer_invalidate(r)
  end subroutine poll_live_controls

  subroutine apply_solo_tui_action(tui_act, tui_val, r, cur_tid, paused, do_step, part_toggle)
    integer, intent(in) :: tui_act, tui_val
    type(renderer_t), intent(inout) :: r
    integer, intent(inout) :: cur_tid
    logical, intent(inout) :: paused, do_step
    logical, intent(inout), optional :: part_toggle
    real(sp) :: tau_ms

    select case (tui_act)
    case (TUI_ACT_CLOSE)
      call tui_palette_close(solo_pstate)
      call renderer_invalidate(r)
    case (TUI_ACT_OPEN_MENU)
      call tui_palette_open(solo_pstate, TUI_TAB_LOOK, 1, .false.)
    case (TUI_ACT_OPEN_HELP)
      call tui_palette_open(solo_pstate, TUI_TAB_HELP, 1, .false.)
    case (TUI_ACT_THEME)
      if (tui_val >= 1 .and. tui_val <= NUM_THEMES) then
        cur_tid = tui_val
      else
        cur_tid = mod(cur_tid, NUM_THEMES) + 1
      end if
      call apply_live_theme_decay(r, cur_tid, fps)
      solo_toast = 'theme: ' // trim(palette_theme_name(cur_tid))
      solo_toast_frames = 45
    case (TUI_ACT_DISPLAY)
      if (tui_val >= 1 .and. tui_val <= NUM_DISPLAY_PROFILES) then
        display_prof = tui_val
        call renderer_set_display(r, display_prof)
        if (.not. afterglow_explicit) then
          if (display_prof == DISPLAY_CRT) then
            tau_ms = palette_default_afterglow_ms(cur_tid)
            call renderer_set_decay(r, min(0.99_sp, exp(-1000.0_sp / &
                 (real(max(1, fps), sp) * tau_ms))))
          else
            call renderer_set_decay(r, 0.0_sp)
          end if
        end if
      else
        call apply_live_display_optics(r, fps, cur_tid)
      end if
      solo_toast = 'optics: ' // trim(display_profile_name(display_prof))
      solo_toast_frames = 45
    case (TUI_ACT_TOGGLE_PART)
      if (present(part_toggle)) then
        part_toggle = .not. part_toggle
        solo_toast = merge('drifters: on ', 'drifters: off', part_toggle)
        solo_toast_frames = 45
      end if
    case (TUI_ACT_TOGGLE_PAUSE)
      paused = .not. paused
      do_step = .not. paused
    end select
  end subroutine apply_solo_tui_action

end program swirltran_main
