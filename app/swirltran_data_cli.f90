!> Scientific Data Lab and universal format bridge CLI commands for app/.
module swirltran_data_cli
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, &
       scene_read, scene_write, scene_compute_checksum
  use swirltran_scene_display, only: scene_prov_t, scene_read_provenance, &
       scene_write_provenance, scene_prov_init_default, scene_is_nodata, &
       scene_sanitize_ascii, scene_kind_badge, scene_latlon_to_ij
  use swirltran_scenario, only: example_dir
  use swirltran_ingest, only: asc_grid_t, asc_read_grid, asc_destroy, &
       npy_read_to_scene_pack, csv_read_to_scene_pack, &
       radar_stats_t, analyze_scene_pack, write_radar_analysis
  use swirltran_netcdf, only: nc3_read_to_scene_pack, nc3_write_scene_pack, nc3_write_info, &
       vtk_read_to_scene_pack, vtk_write_scene_pack, raw_read_to_scene_pack, &
       npy_write_scene_pack, csv_write_scene_pack, asc_write_scene_pack
  use swirltran_analysis, only: field_stats_t, field_diff_t, &
       compute_field_stats, write_field_stats, write_field_stats_csv_row, &
       compute_field_diff, write_field_diff, write_field_diff_csv_row, write_diff_png, &
       compute_radial_spectrum, write_radial_spectrum, write_slice_1d, &
       write_probe_table, write_hovmoller, write_hovmoller_png, json_escape_ascii
  use swirltran_png, only: verify_png_file
  use swirltran_sha256, only: sha256_file
  use swirltran_cli_util, only: ends_with_ci
  implicit none
  private

  type, public :: data_cli_cfg_t
    character(len=:), allocatable :: examples
    character(len=64) :: nc_var = ''
    integer :: nc_level = 1
    logical :: raw_mode = .false.
    integer :: raw_nx = 0, raw_ny = 0, max_frames = 0
    character(len=16) :: raw_dtype = 'f32', raw_order = 'c', raw_endian = 'le'
    integer(i64) :: raw_skip_bytes = 0_i64
    logical :: json_out = .false., csv_out = .false., all_frames = .false.
    logical :: all_fields = .false., spectrum_hann = .false.
    logical :: has_diff_tol = .false.
    real(dp) :: diff_tol = 0.0_dp
    logical :: has_slice_x = .false., has_slice_y = .false., has_probe = .false.
    logical :: has_probe_ll = .false.
    integer :: slice_x_idx = 0, slice_y_idx = 0, probe_ix = 0, probe_iy = 0
    real(dp) :: probe_lat = 0.0_dp, probe_lon = 0.0_dp
    character(len=256) :: slice_png = ''
  end type data_cli_cfg_t

  public :: check_scene_selection, load_asc_as_scene, load_any_grid_to_pack
  public :: run_verify_png_cli, run_analyze_pack_cli, run_import_generic_cli
  public :: run_info_cli, run_stats_cli, run_diff_cli
  public :: run_slice_cli, run_spectrum_cli, run_export_cli

contains

  subroutine check_scene_selection(sc, frame, field)
    type(scene_pack_t), intent(in) :: sc
    integer, intent(in) :: frame, field

    if (frame < 1 .or. frame > sc%nt) then
      write(error_unit, '(a,i0,a,i0)') 'Invalid --frame ', frame, '. Available frames are 1..', sc%nt
      error stop 2
    end if
    if (field < 1 .or. field > sc%nfields) then
      write(error_unit, '(a,i0,a,i0)') 'Invalid --field ', field, '. Available fields are 1..', sc%nfields
      error stop 2
    end if
  end subroutine check_scene_selection

  subroutine load_asc_as_scene(asc_path, examples, sc, prov, rst)
    character(len=*), intent(in) :: asc_path, examples
    type(scene_pack_t), intent(out) :: sc
    type(scene_prov_t), intent(out) :: prov
    type(status_t), intent(out) :: rst
    type(asc_grid_t) :: ag
    real(sp) :: vmin, vmax
    integer :: i, j
    logical :: first_v

    call scene_prov_init_default(prov)
    call asc_read_grid(asc_path, ag, rst, examples)
    if (.not. status_is_ok(rst)) return
    call scene_init(sc, ag%ncols, ag%nrows, 1, 1, rst)
    if (.not. status_is_ok(rst)) then
      call asc_destroy(ag); return
    end if
    sc%scene_kind = 'model'
    sc%scene_id = 'esri_asc_view'
    sc%title = 'ESRI ASCII Grid: ' // scene_sanitize_ascii(asc_path)
    sc%source_desc = 'Local ESRI ASCII Grid (.asc)'
    sc%nodata_value = ag%nodata
    sc%field_names(1) = 'elevation'
    sc%field_units(1) = 'm'
    sc%data(:, :, 1, 1) = ag%vals
    sc%payload_checksum = scene_compute_checksum(sc)
    call sha256_file(asc_path, prov%archive_sha256, rst, examples)
    if (.not. status_is_ok(rst)) then
      call asc_destroy(ag); call scene_destroy(sc); return
    end if
    vmin = 0.0_sp; vmax = 1.0_sp; first_v = .true.
    do j = 1, ag%nrows
      do i = 1, ag%ncols
        if (.not. scene_is_nodata(ag%vals(i, j), ag%nodata)) then
          if (first_v) then
            vmin = ag%vals(i, j); vmax = vmin; first_v = .false.
          else
            vmin = min(vmin, ag%vals(i, j)); vmax = max(vmax, ag%vals(i, j))
          end if
        end if
      end do
    end do
    if (first_v .or. vmax <= vmin) then
      vmin = 0.0_sp; vmax = 1.0_sp
    end if
    prov%loaded = .true.
    prov%product_id = 'ESRI_ASCII_GRID_LOCAL'
    prov%archive_object = scene_sanitize_ascii(asc_path)
    prov%has_explicit_scale = .true.
    prov%scale_min = vmin
    prov%scale_max = vmax
    prov%scale_units = 'm'
    prov%n_times = 1
    prov%valid_utc(1) = 'LOCAL-ASC'
    call asc_destroy(ag)
  end subroutine load_asc_as_scene

  !> Universal loader for NetCDF-3 (.nc/.cdf), Legacy VTK (.vtk), raw binary (--raw),
  !> NumPy (.npy), gridded CSV/TSV, ESRI ASCII (.asc), and SWRLPK01 scene packs.
  subroutine load_any_grid_to_pack(path, cfg, sc, prov, rst)
    character(len=*), intent(in) :: path
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t), intent(out) :: sc
    type(scene_prov_t), intent(out) :: prov
    type(status_t), intent(out) :: rst
    integer :: raw_nt
    character(len=:), allocatable :: ex_root

    if (allocated(cfg%examples)) then
      ex_root = cfg%examples
    else
      ex_root = ''
    end if

    if (cfg%raw_mode) then
      raw_nt = max(1, merge(cfg%max_frames, 1, cfg%max_frames > 0))
      call raw_read_to_scene_pack(trim(path), cfg%raw_nx, cfg%raw_ny, raw_nt, trim(cfg%raw_dtype), &
           trim(cfg%raw_order) == 'f', trim(cfg%raw_endian) == 'be', cfg%raw_skip_bytes, sc, prov, rst)
    else if (ends_with_ci(trim(path), '.nc') .or. ends_with_ci(trim(path), '.cdf')) then
      if (len_trim(cfg%nc_var) > 0) then
        call nc3_read_to_scene_pack(trim(path), sc, prov, rst, var_name=trim(cfg%nc_var), level_idx=cfg%nc_level)
      else
        call nc3_read_to_scene_pack(trim(path), sc, prov, rst, level_idx=cfg%nc_level)
      end if
    else if (ends_with_ci(trim(path), '.vtk')) then
      call vtk_read_to_scene_pack(trim(path), sc, prov, rst, level_idx=cfg%nc_level)
    else if (ends_with_ci(trim(path), '.npy')) then
      call npy_read_to_scene_pack(trim(path), 'tensor_field', '1', sc, prov, rst)
    else if (ends_with_ci(trim(path), '.csv') .or. ends_with_ci(trim(path), '.tsv')) then
      call csv_read_to_scene_pack(trim(path), 'grid_value', '1', sc, prov, rst)
    else if (ends_with_ci(trim(path), '.asc')) then
      call load_asc_as_scene(trim(path), ex_root, sc, prov, rst)
    else
      block
        character(len=:), allocatable :: dir_res
        dir_res = example_dir(trim(path), ex_root)
        call scene_read(sc, dir_res, rst)
        if (status_is_ok(rst)) call scene_read_provenance(sc, dir_res, prov, rst)
        if (.not. status_is_ok(rst)) call scene_destroy(sc)
      end block
    end if
  end subroutine load_any_grid_to_pack

  subroutine run_verify_png_cli(png_path)
    character(len=*), intent(in) :: png_path
    integer :: vw, vh, vframes
    type(status_t) :: vst

    call verify_png_file(trim(png_path), vw, vh, vframes, vst)
    if (.not. status_is_ok(vst)) then
      write(error_unit, '(a)') trim(vst%message)
      error stop 1
    end if
    write(output_unit, '(a,a,a,i0,a,i0,a,i0,a)') &
         'VERIFIED PNG: ', trim(png_path), ' (', vw, 'x', vh, &
         ', frames=', vframes, ', all CRC-32 valid)'
  end subroutine run_verify_png_cli

  subroutine run_analyze_pack_cli(dir_path, q_frame, field_idx)
    character(len=*), intent(in) :: dir_path
    integer, intent(in) :: q_frame, field_idx
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(radar_stats_t) :: rs
    type(status_t) :: ast

    call scene_read(sc, trim(dir_path), ast)
    if (.not. status_is_ok(ast)) then
      write(error_unit, '(a)') trim(ast%message); error stop 1
    end if
    call scene_read_provenance(sc, trim(dir_path), prov, ast)
    if (.not. status_is_ok(ast)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(ast%message); error stop 1
    end if
    call check_scene_selection(sc, q_frame, field_idx)
    call analyze_scene_pack(sc, prov, q_frame, field_idx, rs)
    call write_radar_analysis(output_unit, sc, prov, rs)
    call scene_destroy(sc)
  end subroutine run_analyze_pack_cli

  subroutine run_import_generic_cli(path, odir, fmt_label, cfg)
    character(len=*), intent(in) :: path, odir, fmt_label
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: rst

    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    call scene_write(sc, trim(odir), rst)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    call scene_write_provenance(prov, trim(odir), rst)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    write(output_unit, '(a,a,a,a,a,a,a)') 'imported ', trim(fmt_label), ' ', trim(path), &
         ' -> ', trim(odir), '  checksum=0x' // trim(sc%payload_checksum)
    call scene_destroy(sc)
  end subroutine run_import_generic_cli

  subroutine run_info_cli(path, cfg)
    character(len=*), intent(in) :: path
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: rst, ncst
    integer :: f
    logical :: is_nc

    is_nc = (.not. cfg%raw_mode) .and. (ends_with_ci(trim(path), '.nc') .or. ends_with_ci(trim(path), '.cdf'))
    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      if (is_nc .and. (.not. cfg%json_out)) then
        write(output_unit, '(a)') repeat('=', 72)
        write(output_unit, '(a,a)') 'SWIRLTRAN NETCDF-3 SCHEMA: ', trim(path)
        write(output_unit, '(a)') repeat('-', 72)
        call nc3_write_info(output_unit, trim(path), ncst)
        write(output_unit, '(a)') repeat('=', 72)
        if (status_is_ok(ncst)) return
      end if
      write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    if (cfg%json_out) then
      write(output_unit, '(a,a,a,a,a,a,a,i0,a,i0,a,i0,a,i0,a,a,a,a,a)', advance='no') &
           '{"path":"', json_escape_ascii(path), '","kind":"', json_escape_ascii(sc%scene_kind), &
           '","id":"', json_escape_ascii(sc%scene_id), '","nx":', sc%nx, ',"ny":', sc%ny, &
           ',"nt":', sc%nt, ',"nfields":', sc%nfields, ',"checksum":"0x', &
           json_escape_ascii(sc%payload_checksum), '","sha256":"', json_escape_ascii(prov%archive_sha256), '","fields":['
      do f = 1, sc%nfields
        write(output_unit, '(a,a,a,a,a)', advance='no') '{"name":"', json_escape_ascii(sc%field_names(f)), &
             '","units":"', json_escape_ascii(sc%field_units(f)), '"}'
        if (f < sc%nfields) write(output_unit, '(a)', advance='no') ','
      end do
      write(output_unit, '(a)') ']}'
    else
      write(output_unit, '(a)') repeat('=', 72)
      write(output_unit, '(a,a,a,a)') 'SWIRLTRAN INFO [', scene_kind_badge(sc%scene_kind), '] ', &
           scene_sanitize_ascii(sc%title)
      write(output_unit, '(a)') repeat('-', 72)
      write(output_unit, '(a,a)') 'path     : ', trim(path)
      write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,a)') 'shape    : ', sc%nx, 'x', sc%ny, &
           '  frames=', sc%nt, '  fields=', sc%nfields, '  checksum=0x', trim(sc%payload_checksum)
      do f = 1, sc%nfields
        write(output_unit, '(a,i0,a,a,a,a,a)') 'field #', f, ' : ', trim(sc%field_names(f)), &
             ' [', trim(sc%field_units(f)), ']'
      end do
      write(output_unit, '(a,a)') 'source   : ', scene_sanitize_ascii(sc%source_desc)
      if (prov%has_bbox) then
        write(output_unit, '(a,f8.3,a,f8.3,a,f8.3,a,f8.3,a)') 'bbox     : lon=[', &
             prov%lon_min, ', ', prov%lon_max, '] lat=[', prov%lat_min, ', ', prov%lat_max, ']'
      end if
      if (len_trim(prov%archive_sha256) > 0) then
        write(output_unit, '(a,a)') 'sha256   : ', trim(prov%archive_sha256)
      end if
      if (is_nc) then
        write(output_unit, '(a)') repeat('-', 72)
        call nc3_write_info(output_unit, trim(path), rst)
      end if
      write(output_unit, '(a)') repeat('=', 72)
    end if
    call scene_destroy(sc)
  end subroutine run_info_cli

  subroutine run_stats_cli(path, q_frame, field_idx, cfg)
    character(len=*), intent(in) :: path
    integer, intent(in) :: q_frame, field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(field_stats_t) :: fs
    type(status_t) :: rst
    character(len=96) :: lbl
    character(len=32) :: t_utc
    integer :: t, t1, t2

    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    call check_scene_selection(sc, q_frame, field_idx)
    t1 = merge(1, q_frame, cfg%all_frames)
    t2 = merge(sc%nt, q_frame, cfg%all_frames)
    do t = t1, t2
      call compute_field_stats(sc%data(:, :, field_idx, t), sc%nx, sc%ny, sc%nodata_value, fs)
      if (prov%loaded .and. t <= prov%n_times .and. len_trim(prov%valid_utc(t)) > 0) then
        t_utc = trim(prov%valid_utc(t))
      else
        write(t_utc, '(a,i4.4)') 'FRAME-', t
      end if
      if (cfg%csv_out .and. (.not. cfg%json_out)) then
        call write_field_stats_csv_row(output_unit, t, trim(t_utc), fs, t == t1)
      else
        write(lbl, '(a,a,i0,a,i0)') trim(sc%field_names(field_idx)), ' frame ', t, '/', sc%nt
        call write_field_stats(output_unit, trim(lbl), fs, cfg%json_out)
      end if
    end do
    call scene_destroy(sc)
  end subroutine run_stats_cli

  subroutine run_diff_cli(path_a, path_b, q_frame, field_idx, cap_path, cfg)
    character(len=*), intent(in) :: path_a, path_b, cap_path
    integer, intent(in) :: q_frame, field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sca, scb
    type(scene_prov_t) :: prova, provb
    type(field_diff_t) :: df
    type(status_t) :: rst
    integer :: t, t1, t2, nt_use, worst_mm
    real(dp) :: worst_rel

    call load_any_grid_to_pack(trim(path_a), cfg, sca, prova, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    call load_any_grid_to_pack(trim(path_b), cfg, scb, provb, rst)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sca); write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    call check_scene_selection(sca, q_frame, field_idx)
    call check_scene_selection(scb, q_frame, field_idx)
    if (sca%nx /= scb%nx .or. sca%ny /= scb%ny) then
      call scene_destroy(sca); call scene_destroy(scb)
      write(error_unit, '(a)') 'diff: input grid shapes do not match'
      error stop 2
    end if
    nt_use = min(sca%nt, scb%nt)
    t1 = merge(1, q_frame, cfg%all_frames)
    t2 = merge(nt_use, q_frame, cfg%all_frames)
    worst_rel = 0.0_dp; worst_mm = 0
    do t = t1, t2
      call compute_field_diff(sca%data(:, :, field_idx, t), scb%data(:, :, field_idx, t), &
           sca%nx, sca%ny, sca%nodata_value, df, nodata_b=scb%nodata_value)
      if (df%rel_l2 > worst_rel) worst_rel = df%rel_l2
      if (df%mask_mismatch > worst_mm) worst_mm = df%mask_mismatch
      if (cfg%csv_out .and. (.not. cfg%json_out)) then
        call write_field_diff_csv_row(output_unit, t, df, t == t1)
      else
        call write_field_diff(output_unit, trim(path_a), trim(path_b), df, cfg%json_out)
      end if
    end do
    if (len_trim(cap_path) > 0) then
      call write_diff_png(trim(cap_path), sca%data(:, :, field_idx, q_frame), &
           scb%data(:, :, field_idx, q_frame), sca%nx, sca%ny, sca%nodata_value, rst, &
           nodata_b=scb%nodata_value)
      if (.not. status_is_ok(rst)) then
        call scene_destroy(sca); call scene_destroy(scb)
        write(error_unit, '(a)') trim(rst%message); error stop 1
      end if
      if (.not. cfg%json_out .and. .not. cfg%csv_out) write(output_unit, '(a,a)') 'saved 3-panel diff PNG: ', trim(cap_path)
    end if
    call scene_destroy(sca)
    call scene_destroy(scb)
    if (cfg%has_diff_tol .and. (worst_rel > cfg%diff_tol .or. worst_mm > 0)) then
      error stop 1
    end if
  end subroutine run_diff_cli

  subroutine run_slice_cli(path, q_frame, field_idx, cfg)
    character(len=*), intent(in) :: path
    integer, intent(in) :: q_frame, field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: rst
    real(sp), allocatable :: vals(:), pmat(:, :), hov(:, :)
    character(len=32), allocatable :: times(:)
    character(len=96) :: lbl
    integer :: t, f, px, py

    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    call check_scene_selection(sc, q_frame, field_idx)

    allocate(times(sc%nt))
    do t = 1, sc%nt
      if (prov%loaded .and. t <= prov%n_times .and. len_trim(prov%valid_utc(t)) > 0) then
        times(t) = trim(prov%valid_utc(t))
      else
        write(times(t), '(a,i4.4)') 'FRAME-', t
      end if
    end do

    if (cfg%has_slice_x) then
      if (cfg%slice_x_idx < 1 .or. cfg%slice_x_idx > sc%nx) then
        deallocate(times); call scene_destroy(sc); write(error_unit, '(a)') '--slice-x exceeds grid nx'; error stop 2
      end if
      if (cfg%all_frames) then
        allocate(hov(sc%ny, sc%nt))
        do t = 1, sc%nt
          hov(:, t) = sc%data(cfg%slice_x_idx, :, field_idx, t)
        end do
        write(lbl, '(a,i0,a,a)') 'x=', cfg%slice_x_idx, ' ', trim(sc%field_names(field_idx))
        call write_hovmoller(output_unit, trim(lbl), hov, sc%ny, sc%nt, sc%nodata_value, &
             times, cfg%csv_out, cfg%json_out)
        if (len_trim(cfg%slice_png) > 0) then
          call write_hovmoller_png(trim(cfg%slice_png), hov, sc%ny, sc%nt, sc%nodata_value, rst)
          if (.not. status_is_ok(rst)) then
            deallocate(hov, times); call scene_destroy(sc)
            write(error_unit, '(a)') trim(rst%message); error stop 1
          end if
          if (.not. cfg%json_out .and. .not. cfg%csv_out) then
            write(output_unit, '(a,a)') 'saved Hovmoller PNG: ', trim(cfg%slice_png)
          end if
        end if
        deallocate(hov)
      else
        allocate(vals(sc%ny))
        vals = sc%data(cfg%slice_x_idx, :, field_idx, q_frame)
        write(lbl, '(a,i0)') 'x=', cfg%slice_x_idx
        call write_slice_1d(output_unit, trim(lbl), vals, sc%ny, cfg%csv_out, cfg%json_out, nodata=sc%nodata_value)
        deallocate(vals)
      end if
    else if (cfg%has_slice_y) then
      if (cfg%slice_y_idx < 1 .or. cfg%slice_y_idx > sc%ny) then
        deallocate(times); call scene_destroy(sc); write(error_unit, '(a)') '--slice-y exceeds grid ny'; error stop 2
      end if
      if (cfg%all_frames) then
        allocate(hov(sc%nx, sc%nt))
        do t = 1, sc%nt
          hov(:, t) = sc%data(:, cfg%slice_y_idx, field_idx, t)
        end do
        write(lbl, '(a,i0,a,a)') 'y=', cfg%slice_y_idx, ' ', trim(sc%field_names(field_idx))
        call write_hovmoller(output_unit, trim(lbl), hov, sc%nx, sc%nt, sc%nodata_value, &
             times, cfg%csv_out, cfg%json_out)
        if (len_trim(cfg%slice_png) > 0) then
          call write_hovmoller_png(trim(cfg%slice_png), hov, sc%nx, sc%nt, sc%nodata_value, rst)
          if (.not. status_is_ok(rst)) then
            deallocate(hov, times); call scene_destroy(sc)
            write(error_unit, '(a)') trim(rst%message); error stop 1
          end if
          if (.not. cfg%json_out .and. .not. cfg%csv_out) then
            write(output_unit, '(a,a)') 'saved Hovmoller PNG: ', trim(cfg%slice_png)
          end if
        end if
        deallocate(hov)
      else
        allocate(vals(sc%nx))
        vals = sc%data(:, cfg%slice_y_idx, field_idx, q_frame)
        write(lbl, '(a,i0)') 'y=', cfg%slice_y_idx
        call write_slice_1d(output_unit, trim(lbl), vals, sc%nx, cfg%csv_out, cfg%json_out, nodata=sc%nodata_value)
        deallocate(vals)
      end if
    else if (cfg%has_probe .or. cfg%has_probe_ll) then
      if (cfg%has_probe_ll) then
        call scene_latlon_to_ij(sc, prov, cfg%probe_lat, cfg%probe_lon, px, py, rst)
        if (.not. status_is_ok(rst)) then
          deallocate(times); call scene_destroy(sc)
          write(error_unit, '(a)') trim(rst%message)
          error stop 2
        end if
        write(lbl, '(a,f7.2,a,f8.2,a,i0,a,i0,a)') 'probe(', cfg%probe_lat, ',', cfg%probe_lon, &
             ' -> ', px, ',', py, ')'
      else
        px = cfg%probe_ix; py = cfg%probe_iy
        if (px < 1 .or. px > sc%nx .or. py < 1 .or. py > sc%ny) then
          deallocate(times); call scene_destroy(sc); write(error_unit, '(a)') '--probe exceeds grid bounds'; error stop 2
        end if
        write(lbl, '(a,i0,a,i0,a)') 'probe(', px, ',', py, ')'
      end if
      if (cfg%all_fields .and. sc%nfields > 1) then
        allocate(pmat(sc%nfields, sc%nt))
        do t = 1, sc%nt
          do f = 1, sc%nfields
            pmat(f, t) = sc%data(px, py, f, t)
          end do
        end do
        call write_probe_table(output_unit, trim(lbl), pmat, sc%nt, sc%nfields, &
             sc%field_names(1:sc%nfields), sc%nodata_value, times, cfg%csv_out, cfg%json_out)
        deallocate(pmat)
      else
        allocate(vals(sc%nt))
        vals = sc%data(px, py, field_idx, :)
        call write_slice_1d(output_unit, trim(lbl), vals, sc%nt, cfg%csv_out, cfg%json_out, &
             nodata=sc%nodata_value, times=times)
        deallocate(vals)
      end if
    end if
    deallocate(times)
    call scene_destroy(sc)
  end subroutine run_slice_cli

  subroutine run_spectrum_cli(path, q_frame, field_idx, cfg)
    character(len=*), intent(in) :: path
    integer, intent(in) :: q_frame, field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: rst
    real(dp), allocatable :: e_k(:)
    integer :: n_bins
    real(dp) :: slope

    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    call check_scene_selection(sc, q_frame, field_idx)
    call compute_radial_spectrum(sc%data(:, :, field_idx, q_frame), sc%nx, sc%ny, &
         sc%nodata_value, e_k, n_bins, slope, rst, use_hann=cfg%spectrum_hann)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    call write_radial_spectrum(output_unit, trim(sc%field_names(field_idx)), e_k, n_bins, &
         slope, cfg%csv_out, cfg%json_out)
    deallocate(e_k)
    call scene_destroy(sc)
  end subroutine run_spectrum_cli

  subroutine run_export_cli(path, fmt, out_path, q_frame, field_idx, cfg)
    character(len=*), intent(in) :: path, fmt, out_path
    integer, intent(in) :: q_frame, field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: rst

    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    call check_scene_selection(sc, q_frame, field_idx)
    select case (trim(fmt))
    case ('npy')
      call npy_write_scene_pack(trim(out_path), sc, rst)
    case ('csv')
      call csv_write_scene_pack(trim(out_path), sc, rst, frame_idx=q_frame, field_idx=field_idx)
    case ('asc')
      call asc_write_scene_pack(trim(out_path), sc, rst, frame_idx=q_frame, field_idx=field_idx)
    case ('vtk')
      call vtk_write_scene_pack(trim(out_path), sc, rst, frame_idx=q_frame)
    case ('nc', 'nc3', 'netcdf')
      call nc3_write_scene_pack(trim(out_path), sc, rst)
    case default
      rst = status_fail(STAT_INVALID_ARG, 'export: unsupported --format')
    end select
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); error stop 1
    end if
    write(output_unit, '(a,a,a,a,a,a)') 'exported ', trim(fmt), ' ', trim(path), ' -> ', trim(out_path)
    call scene_destroy(sc)
  end subroutine run_export_cli

end module swirltran_data_cli
