!> Offline standard-Fortran regression gate for field-specific fixed display
!> scaling, distinct no-coverage/no-echo encoding, data-gap clearing, sidecar
!> provenance validation, and raw cell query (issue #36).
program check_scene_display
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, &
       scene_write, scene_read
  use swirltran_scene_gen, only: generate_scene_pack
  use swirltran_scene_display, only: scene_prov_t, scene_frame_stats_t, &
       scene_cell_query_t, CELL_VALID_ECHO, CELL_VALID_NO_ECHO, &
       CELL_NO_COVERAGE, CELL_DATA_GAP, scene_kind_badge, &
       scene_prov_init_default, scene_write_provenance, scene_read_provenance, &
       scene_map_frame, scene_latlon_to_ij, scene_query_cell, &
       scene_format_hud, scene_format_plain_line
  use swirltran_ansi, only: MODE_PLAIN, MODE_TRUE
  use swirltran_palette, only: THEME_ICE
  use swirltran_render, only: renderer_t, canvas_t, renderer_init, &
       renderer_destroy, renderer_build_frame, renderer_frame_slice, &
       canvas_init, canvas_destroy, canvas_apply_frame
  implicit none

  integer :: failures

  failures = 0
  call test_fixed_scale_and_old_display_regression()
  call test_uniform_nonzero_noecho_nocov_and_gap()
  call test_renderer_nocov_distinct_and_diff()
  call test_provenance_sidecar_and_query()
  call test_synthetic_relabeling()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_scene_display: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_scene_display: ', failures, ' failed'
    error stop 1
  end if

contains

  !> 1. Shared dBZ maps identically across frames with different min/max,
  !>    and proves the old per-frame min-max display would have failed.
  subroutine test_fixed_scale_and_old_display_regression()
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(scene_frame_stats_t) :: st1, st2
    type(status_t) :: st
    real(sp) :: d1(6, 4), d2(6, 4)
    logical :: nd1(6, 4), nd2(6, 4)
    real(sp) :: old_l1, old_l2, fmin1, fmax1, fmin2, fmax2

    call scene_init(sc, 6, 4, 2, 1, st)
    call expect(status_is_ok(st), 'init 2-frame dBZ pack')
    sc%scene_kind = 'archive'
    sc%scene_id = 'fixed_scale_test'
    sc%field_names(1) = 'reflectivity_dbz'
    sc%field_units(1) = 'dBZ'
    sc%nodata_value = -9999.0_sp

    call scene_prov_init_default(prov)
    prov%loaded = .true.
    prov%product_id = 'KATX_TEST'
    prov%n_times = 2
    prov%valid_utc(1) = '2025-04-21T05:25:29Z'
    prov%valid_utc(2) = '2025-04-21T05:31:04Z'

    ! Frame 1: valid echoes up to 35 dBZ + one no-coverage sentinel + shared 25 dBZ cell.
    sc%data(:, :, 1, 1) = -32.0_sp
    sc%data(1, 1, 1, 1) = -9999.0_sp
    sc%data(3, 2, 1, 1) = 25.0_sp
    sc%data(4, 2, 1, 1) = 35.0_sp

    ! Frame 2: valid echoes up to 60 dBZ + same 25 dBZ test cell (no sentinel).
    sc%data(:, :, 1, 2) = 5.0_sp
    sc%data(3, 2, 1, 2) = 25.0_sp
    sc%data(5, 3, 1, 2) = 60.0_sp

    call scene_map_frame(sc, prov, 1, 1, d1, nd1, st1)
    call scene_map_frame(sc, prov, 2, 1, d2, nd2, st2)

    ! Cell (3, 2) maps to j_disp = 4 - 2 + 1 = 3.
    call expect(abs(d1(3, 3) - d2(3, 3)) < 1.0e-6_sp, &
         'shared 25 dBZ has identical fixed-scale level across frames')
    call expect(d1(3, 3) > 0.45_sp .and. d1(3, 3) < 0.55_sp, &
         '25 dBZ level sits accurately on -10..65 dBZ scale')
    call expect(abs(st1%valid_min - (-32.0_sp)) < 1.0e-4_sp .and. &
         abs(st1%valid_max - 35.0_sp) < 1.0e-4_sp, &
         'nodata sentinel -9999 excluded from valid_min/valid_max')

    ! Prove old per-frame min-max (including sentinel) would fail badly here.
    fmin1 = minval(sc%data(:, :, 1, 1)); fmax1 = maxval(sc%data(:, :, 1, 1))
    fmin2 = minval(sc%data(:, :, 1, 2)); fmax2 = maxval(sc%data(:, :, 1, 2))
    old_l1 = (25.0_sp - fmin1) / max(1.0e-6_sp, fmax1 - fmin1)
    old_l2 = (25.0_sp - fmin2) / max(1.0e-6_sp, fmax2 - fmin2)
    call expect(abs(old_l1 - old_l2) > 0.50_sp, &
         'regression gate proves old per-frame min-max display fails (drift > 0.50)')

    call scene_destroy(sc)
  end subroutine test_fixed_scale_and_old_display_regression

  !> 2. Uniform nonzero frame, valid no-echo vs no-coverage, and unavailable gap frame.
  subroutine test_uniform_nonzero_noecho_nocov_and_gap()
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(scene_frame_stats_t) :: st1, st2, st3
    type(status_t) :: st
    real(sp) :: d1(4, 4), d2(4, 4), d3(4, 4)
    logical :: nd1(4, 4), nd2(4, 4), nd3(4, 4)
    character(len=240) :: hud
    character(len=320) :: pline

    call scene_init(sc, 4, 4, 3, 1, st)
    call expect(status_is_ok(st), 'init 3-frame edge-case pack')
    sc%scene_kind = 'archive'
    sc%scene_id = 'edge_cases'
    sc%field_names(1) = 'reflectivity_dbz'
    sc%field_units(1) = 'dBZ'
    sc%nodata_value = -9999.0_sp

    call scene_prov_init_default(prov)
    prov%loaded = .true.
    prov%product_id = 'KATX_L2'
    prov%n_times = 3
    prov%valid_utc(1) = '2025-04-21T05:25:29Z'
    prov%valid_utc(2) = '2025-04-21T05:31:04Z'
    prov%valid_utc(3) = 'UNAVAILABLE'

    ! Frame 1: uniform nonzero 30.0 dBZ everywhere.
    sc%data(:, :, 1, 1) = 30.0_sp
    ! Frame 2: mix of echo (40 dBZ), genuine valid no-echo (-32 dBZ), and no-coverage (-9999).
    sc%data(:, :, 1, 2) = -32.0_sp
    sc%data(1, 1, 1, 2) = 40.0_sp
    sc%data(4, 4, 1, 2) = -9999.0_sp
    ! Frame 3: unavailable timestamp (even if stale data sits in buffer, must render as DATA GAP).
    sc%data(:, :, 1, 3) = 45.0_sp

    call scene_map_frame(sc, prov, 1, 1, d1, nd1, st1)
    call expect(all(.not. nd1) .and. st1%n_echo == 16 .and. &
         all(abs(d1 - (0.06_sp + 0.94_sp * (40.0_sp / 75.0_sp))) < 1.0e-5_sp), &
         'uniform nonzero 30 dBZ frame preserves fixed-scale level (does not collapse to 0)')

    call scene_map_frame(sc, prov, 2, 1, d2, nd2, st2)
    ! (1,1) -> j_disp=4 (echo); (2,2) -> j_disp=3 (valid no-echo); (4,4) -> j_disp=1 (no-coverage).
    call expect(st2%n_echo == 1 .and. st2%n_no_echo == 14 .and. st2%n_nodata == 1, &
         'frame 2 separates echo, valid no-echo, and no-coverage counts')
    call expect((.not. nd2(2, 3)) .and. d2(2, 3) == 0.0_sp, &
         'valid no-echo cell is covered (nodata=.false.) and dark (0.0)')
    call expect(nd2(4, 1), 'no-coverage cell sets nodata_mask=.true.')

    call scene_map_frame(sc, prov, 3, 1, d3, nd3, st3)
    call expect(st3%is_gap .and. all(nd3) .and. all(d3 == 0.0_sp), &
         'unavailable timestamp clears entire display as DATA_GAP (never redraws stale frame)')
    block
      type(scene_cell_query_t) :: q_gap
      call scene_query_cell(sc, prov, 3, 2, 2, q_gap, st)
      call expect(status_is_ok(st) .and. q_gap%primary_status == CELL_DATA_GAP, &
           'querying a gap frame classifies cleanly as CELL_DATA_GAP')
    end block

    hud = scene_format_hud(sc, prov, 3, 1, st3)
    pline = scene_format_plain_line(sc, prov, 3, 1, st3)
    call expect(index(hud, 'OBSERVED ARCHIVE') > 0 .and. index(hud, 'DATA GAP') > 0 .and. &
         index(hud, '/=NO-COV') > 0, 'gap HUD shows badge, DATA GAP, and no-coverage legend')
    call expect(index(pline, 'OBSERVED ARCHIVE') > 0 .and. index(pline, 'DATA_GAP') > 0 .and. &
         index(pline, 'UNAVAILABLE') > 0, 'gap plain readout shows equivalent provenance + gap')

    call scene_destroy(sc)
  end subroutine test_uniform_nonzero_noecho_nocov_and_gap

  !> 3. Terminal truecolor & plain renderers distinguish no-coverage ('/') from clear air,
  !>    and diffing matches a full repaint on the virtual reference canvas.
  subroutine test_renderer_nocov_distinct_and_diff()
    type(renderer_t) :: r_true, r_plain, r_full
    type(canvas_t) :: c_diff, c_full
    type(status_t) :: st
    real(sp) :: f1(6, 4), f2(6, 4)
    logical :: m1(6, 4), m2(6, 4)
    character(len=:), allocatable :: s1, s2, sf, sp1

    f1 = 0.0_sp; m1 = .false.
    f1(1:2, :) = 0.8_sp          ! echo cells
    ! (3:4, :) = 0.0, m1=.false. ! valid no-echo clear air
    m1(5:6, :) = .true.          ! no-coverage cells

    ! Frame 2 turns entire frame into a gap (all no-coverage).
    f2 = 0.0_sp; m2 = .true.

    call renderer_init(r_true, 6, 4, MODE_TRUE, THEME_ICE, st, use_sync=.false.)
    call renderer_init(r_full, 6, 4, MODE_TRUE, THEME_ICE, st, use_sync=.false.)
    call renderer_init(r_plain, 6, 4, MODE_PLAIN, THEME_ICE, st, use_sync=.false.)
    call canvas_init(c_diff, 6, 2)
    call canvas_init(c_full, 6, 2)

    call renderer_build_frame(r_true, f1, 'test', st, mask_nodata=m1)
    s1 = renderer_frame_slice(r_true)
    call canvas_apply_frame(c_diff, s1)
    call expect(c_diff%ch(3, 1) == ' ' .and. c_diff%ch(5, 1) == '/', &
         'truecolor canvas renders valid no-echo as space and no-coverage as / hatch')
    call expect(any(c_diff%fg(:, 5, 1) /= c_diff%fg(:, 3, 1)), &
         'no-coverage RGB differs cleanly from valid no-echo RGB')

    ! Transition to all-gap frame 2 and verify diff matches fresh full repaint.
    call renderer_build_frame(r_true, f2, 'gap', st, mask_nodata=m2)
    s2 = renderer_frame_slice(r_true)
    call canvas_apply_frame(c_diff, s2)

    call renderer_build_frame(r_full, f2, 'gap', st, mask_nodata=m2)
    sf = renderer_frame_slice(r_full)
    call canvas_apply_frame(c_full, sf)
    call expect(all(c_diff%ch == c_full%ch) .and. all(c_diff%ch == '/') .and. &
         all(c_diff%fg == c_full%fg) .and. all(c_diff%bg == c_full%bg), &
         'gap frame diff clears prior echoes and matches fresh full repaint identically')

    ! Plain mode emits zero ESC bytes and '/' for no-coverage cells.
    call renderer_build_frame(r_plain, f1, 'plain-test', st, mask_nodata=m1)
    sp1 = renderer_frame_slice(r_plain)
    call expect(index(sp1, achar(27)) == 0 .and. index(sp1, '/') > 0, &
         'plain mode emits zero ESC bytes and explicit / for no-coverage')

    call canvas_destroy(c_diff); call canvas_destroy(c_full)
    call renderer_destroy(r_true); call renderer_destroy(r_full); call renderer_destroy(r_plain)
  end subroutine test_renderer_nocov_distinct_and_diff

  !> 4. Sidecar provenance.nml round-trip, archive enforcement, and raw lat/lon query.
  subroutine test_provenance_sidecar_and_query()
    type(scene_pack_t) :: sc_w, sc_r
    type(scene_prov_t) :: pw, pr
    type(scene_cell_query_t) :: q_sea, q_dry, q_nd
    type(status_t) :: st
    integer :: ix, iy
    character(len=*), parameter :: D = 'build_prov_test_tmp'

    call make_tmp_dir(D)
    call scene_init(sc_w, 16, 12, 1, 2, st)
    sc_w%scene_kind = 'archive'
    sc_w%scene_id = 'katx_unit_test'
    sc_w%title = 'Unit test observed radar pack'
    sc_w%source_desc = 'NOAA NEXRAD Level II KATX'
    sc_w%field_names(1) = 'reflectivity_dbz'; sc_w%field_units(1) = 'dBZ'
    sc_w%field_names(2) = 'terrain_m';        sc_w%field_units(2) = 'm'
    sc_w%nodata_value = -9999.0_sp
    sc_w%data(:, :, 1, 1) = -32.0_sp
    sc_w%data(:, :, 2, 1) = 42.0_sp
    sc_w%data(11, 7, 1, 1) = 35.0_sp
    sc_w%data(11, 7, 2, 1) = 99.0_sp
    sc_w%data(10, 12, 1, 1) = -9999.0_sp
    call scene_write(sc_w, D, st)
    call expect(status_is_ok(st), 'write archive pack without sidecar yet')

    ! Without provenance.nml, scene_read_provenance MUST reject archive pack.
    call scene_read(sc_r, D, st)
    call scene_read_provenance(sc_r, D, pr, st)
    call expect(.not. status_is_ok(st), 'archive pack without provenance.nml is rejected')

    ! Write documented provenance.nml sidecar and round-trip.
    call scene_prov_init_default(pw)
    pw%product_id = 'NOAA_NEXRAD_L2_KATX'
    pw%archive_object = '2025/04/21/KATX/KATX20250421_052529_V06'
    pw%archive_sha256 = 'f67a4a75204c729032a937cef410550f310a41e037c1f312efd09b0e8d2f105f'
    pw%redistribution = 'US Government Public Domain (17 USC 105)'
    pw%has_explicit_scale = .true.
    pw%scale_min = -10.0_sp; pw%scale_max = 65.0_sp; pw%scale_units = 'dBZ'
    pw%no_echo_threshold = -10.0_sp
    pw%has_bbox = .true.
    pw%lon_min = -124.2_dp; pw%lon_max = -121.4_dp
    pw%lat_min = 46.8_dp;   pw%lat_max = 48.3_dp
    pw%n_times = 1
    pw%valid_utc(1) = '2025-04-21T05:25:29Z'
    call scene_write_provenance(pw, D, st)
    call expect(status_is_ok(st), 'write provenance.nml sidecar')
    pw%valid_utc(1) = 'time' // achar(13)
    call scene_write_provenance(pw, D, st)
    call expect(.not. status_is_ok(st), 'reject control characters before replacing sidecar')

    call scene_read_provenance(sc_r, D, pr, st)
    call expect(status_is_ok(st) .and. pr%loaded .and. &
         trim(pr%archive_sha256) == trim(pw%archive_sha256) .and. &
         trim(pr%valid_utc(1)) == '2025-04-21T05:25:29Z', &
         'provenance.nml round-trip preserves SHA-256 and valid_utc')

    ! Lat/lon -> cell query returns exact raw physical values.
    call scene_latlon_to_ij(sc_r, pr, 47.61_dp, -122.33_dp, ix, iy, st)
    call expect(status_is_ok(st) .and. ix == 11 .and. iy == 7, &
         'Seattle lat/lon maps to expected grid cell (11,7)')
    call scene_query_cell(sc_r, pr, 1, ix, iy, q_sea, st)
    call expect(status_is_ok(st) .and. q_sea%primary_status == CELL_VALID_ECHO .and. &
         abs(q_sea%values(1) - 35.0_sp) < 1.0e-5_sp .and. abs(q_sea%values(2) - 99.0_sp) < 1.0e-5_sp, &
         'raw cell query returns exact echo dBZ and terrain elevation')

    call scene_query_cell(sc_r, pr, 1, 5, 3, q_dry, st)
    call expect(status_is_ok(st) .and. q_dry%primary_status == CELL_VALID_NO_ECHO, &
         'dry comparison cell classifies as VALID_NO_ECHO')

    call scene_query_cell(sc_r, pr, 1, 10, 12, q_nd, st)
    call expect(status_is_ok(st) .and. q_nd%primary_status == CELL_NO_COVERAGE .and. q_nd%is_nodata(1), &
         'no-coverage cell classifies as NO_COVERAGE')

    block
      integer :: unit
      open(newunit=unit, file=D//'/provenance.nml', status='replace', action='write')
      write(unit, '(a)') '&archive_provenance provenance_version=1 /', &
           "&frame_times n_times=1, valid_utc(1)='bad" // achar(27) // "time' /"
      close(unit)
      call scene_read_provenance(sc_r, D, pr, st)
      call expect(.not. status_is_ok(st) .and. index(st%message, 'control character') > 0, &
           'reject terminal controls in frame times')
    end block

    call scene_destroy(sc_w); call scene_destroy(sc_r)
    call remove_tmp_dir(D)
  end subroutine test_provenance_sidecar_and_query

  !> 5. Anti-confusion: observed, modeled, and synthetic packs carry distinct badges.
  subroutine test_synthetic_relabeling()
    type(scene_pack_t) :: sc
    type(status_t) :: st
    character(len=8) :: ck
    character(len=*), parameter :: D = 'build_synth_badge_tmp'

    call expect(scene_kind_badge('archive') == 'OBSERVED ARCHIVE', 'archive badge')
    call expect(scene_kind_badge('model') == 'MODELED FIELD', 'model badge')
    call expect(scene_kind_badge('showcase') == 'SYNTHETIC SCHEMATIC; NO ARCHIVED DATA', 'showcase badge')
    call expect(scene_kind_badge('archive_demo') == 'SYNTHETIC SCHEMATIC; NO ARCHIVED DATA', &
         'legacy v1 archive_demo pack is honestly labeled synthetic')

    call make_tmp_dir(D)
    call generate_scene_pack('puget_sound_pscz', D, 32, 24, 2, ck, st)
    call scene_read(sc, D, st)
    call expect(status_is_ok(st) .and. index(sc%source_desc, 'Synthetic schematic; no archived data') > 0 .and. &
         index(sc%scene_id, '20250420') == 0, &
         'puget_sound_pscz relabeled synthetic without misleading date stamp')
    call scene_destroy(sc)
    call remove_tmp_dir(D)
  end subroutine test_synthetic_relabeling

  subroutine make_tmp_dir(d)
    character(len=*), intent(in) :: d
    character(len=32) :: os_val
    integer :: os_len, ex_st, cmd_st
    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    if (os_len > 0 .and. index(os_val, 'Windows') > 0) then
      call execute_command_line('if not exist ' // trim(d) // ' mkdir ' // trim(d), &
           wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    else
      call execute_command_line('mkdir -p ' // trim(d), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
  end subroutine make_tmp_dir

  subroutine remove_tmp_dir(d)
    character(len=*), intent(in) :: d
    character(len=32) :: os_val
    integer :: os_len, ex_st, cmd_st
    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    if (os_len > 0 .and. index(os_val, 'Windows') > 0) then
      call execute_command_line('if exist ' // trim(d) // ' rmdir /s /q ' // trim(d), &
           wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    else
      call execute_command_line('rm -rf ' // trim(d), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
  end subroutine remove_tmp_dir

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_scene_display
