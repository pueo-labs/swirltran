!> Scientific Data Lab and universal format bridge CLI commands for app/.
module swirltran_data_cli
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, &
       scene_read, scene_write, scene_compute_checksum, SWIRLTRAN_VERSION
  use swirltran_scene_display, only: scene_prov_t, scene_read_provenance, &
       scene_write_provenance, scene_prov_init_default, scene_is_nodata, &
       scene_sanitize_ascii, scene_kind_badge, scene_latlon_to_ij
  use swirltran_scenario, only: example_dir
  use swirltran_ingest, only: asc_grid_t, asc_read_grid, asc_destroy, &
       npy_read_to_scene_pack, csv_read_to_scene_pack, &
       radar_stats_t, analyze_scene_pack, write_radar_analysis
  use swirltran_netcdf, only: nc3_read_to_scene_pack, nc3_write_scene_pack, &
       nc3_write_info, nc3_write_info_json, &
       vtk_read_to_scene_pack, vtk_write_scene_pack, raw_read_to_scene_pack, &
       fseq_read_to_scene_pack, &
       npy_write_scene_pack, csv_write_scene_pack, asc_write_scene_pack
  use swirltran_grib2, only: grib2_read_to_scene_pack, grib2_write_info, &
       grib2_write_info_json, grib2_is_grib2_file
  use swirltran_analysis, only: DATA_CONTRACT_SCHEMA, CMP_COMPARABLE, CMP_INCOMPATIBLE, &
       DERIVE_NONE, field_stats_t, field_diff_t, data_input_meta_t, data_compare_eval_t, &
       helmholtz_2d_t, pod_result_t, find_query_t, find_result_t, &
       derive_kind_label, derive_kind_units, compute_derived_field, &
       compute_field_find, write_find_results, &
       compute_field_stats, write_field_stats, write_field_stats_csv_row, &
       compute_field_diff, write_field_diff, write_field_diff_csv_row, write_diff_png, &
       compute_radial_spectrum, write_radial_spectrum, &
       compute_helmholtz_2d, write_helmholtz_2d, &
       compute_snapshot_pod, pod_destroy, write_pod_result, &
       write_slice_1d, write_probe_table, write_hovmoller, write_hovmoller_png, &
       build_input_meta, evaluate_compare_contract, write_input_meta_json, &
       write_stats_contract_json, write_diff_contract_json, json_escape_ascii
  use swirltran_plot, only: plot_spectrum_png, plot_line_png, plot_pod_png
  use swirltran_geolab, only: geolab_regrid_bilinear, geolab_regrid_conservative
  use swirltran_png, only: verify_png_file
  use swirltran_sha256, only: sha256_file
  use swirltran_cli_util, only: ends_with_ci, to_lower_str
  implicit none
  private

  type, public :: data_cli_cfg_t
    character(len=:), allocatable :: examples
    character(len=64) :: nc_var = ''
    integer :: nc_level = 1
    logical :: nc_level_set = .false.
    logical :: nc_all_levels = .false.
    logical :: raw_mode = .false.
    logical :: fseq_mode = .false.
    integer :: raw_nx = 0, raw_ny = 0, max_frames = 0
    integer :: u_field = 0, v_field = 0, pod_modes = 5, derive_kind = DERIVE_NONE
    logical :: has_gt = .false., has_lt = .false., has_between = .false., find_bottom = .false.
    real(dp) :: gt_val = 0.0_dp, lt_val = 0.0_dp, lo_val = 0.0_dp, hi_val = 0.0_dp
    integer :: top_k = 10
    logical :: has_bbox = .false.
    real(dp) :: bbox_lat0 = -90.0_dp, bbox_lat1 = 90.0_dp
    real(dp) :: bbox_lon0 = -180.0_dp, bbox_lon1 = 180.0_dp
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
    character(len=16) :: contract_ver = ''
    character(len=16) :: regrid_method = ''
    logical :: index_space = .false.
    logical :: force_overwrite = .false.
  end type data_cli_cfg_t

  public :: check_scene_selection, load_asc_as_scene, load_any_grid_to_pack
  public :: run_verify_png_cli, run_analyze_pack_cli, run_import_generic_cli
  public :: run_info_cli, run_stats_cli, run_diff_cli
  public :: run_slice_cli, run_spectrum_cli, run_export_cli
  public :: run_helmholtz_cli, run_pod_cli, run_find_cli, detect_pack_vector_pair

contains

  function detect_input_format(path, cfg) result(fmt_s)
    character(len=*), intent(in) :: path
    type(data_cli_cfg_t), intent(in) :: cfg
    character(len=16) :: fmt_s

    if (cfg%fseq_mode) then
      fmt_s = 'fseq'
    else if (cfg%raw_mode) then
      fmt_s = 'raw'
    else if (ends_with_ci(trim(path), '.nc') .or. ends_with_ci(trim(path), '.cdf')) then
      fmt_s = 'netcdf3'
    else if (ends_with_ci(trim(path), '.grib2') .or. ends_with_ci(trim(path), '.grb2') .or. &
             ends_with_ci(trim(path), '.grib')) then
      fmt_s = 'grib2'
    else if (ends_with_ci(trim(path), '.vtk')) then
      fmt_s = 'vtk'
    else if (ends_with_ci(trim(path), '.npy')) then
      fmt_s = 'npy'
    else if (ends_with_ci(trim(path), '.csv') .or. ends_with_ci(trim(path), '.tsv')) then
      fmt_s = 'csv'
    else if (ends_with_ci(trim(path), '.asc')) then
      fmt_s = 'asc'
    else if (grib2_is_grib2_file(trim(path))) then
      fmt_s = 'grib2'
    else
      fmt_s = 'swrlpk01'
    end if
  end function detect_input_format

  subroutine check_scene_selection(sc, frame, field, path_hint)
    type(scene_pack_t), intent(in) :: sc
    integer, intent(in) :: frame, field
    character(len=*), intent(in), optional :: path_hint
    integer :: f

    if (frame < 1 .or. frame > sc%nt) then
      write(error_unit, '(a,i0,a,i0)') 'Invalid --frame ', frame, '. Available frames are 1..', sc%nt
      if (present(path_hint)) then
        write(error_unit, '(a,a,a)') 'Inspect available frames/fields with: swirltran info "', trim(path_hint), '"'
      end if
      stop 2, quiet=.true.
    end if
    if (field < 1 .or. field > sc%nfields) then
      write(error_unit, '(a,i0,a,i0)') 'Invalid --field ', field, '. Available fields are 1..', sc%nfields
      do f = 1, sc%nfields
        write(error_unit, '(a,i0,a,a,a,a,a)') '  field ', f, ': ', trim(sc%field_names(f)), &
             ' [', trim(sc%field_units(f)), ']'
      end do
      if (present(path_hint)) then
        write(error_unit, '(a,a,a)') 'Inspect available fields with: swirltran info "', trim(path_hint), '"'
      end if
      stop 2, quiet=.true.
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

    if (cfg%fseq_mode) then
      call fseq_read_to_scene_pack(trim(path), cfg%raw_nx, cfg%raw_ny, max(0, cfg%max_frames), &
           trim(cfg%raw_dtype), trim(cfg%raw_endian) == 'be', sc, prov, rst)
    else if (cfg%raw_mode) then
      raw_nt = max(1, merge(cfg%max_frames, 1, cfg%max_frames > 0))
      call raw_read_to_scene_pack(trim(path), cfg%raw_nx, cfg%raw_ny, raw_nt, trim(cfg%raw_dtype), &
           trim(cfg%raw_order) == 'f', trim(cfg%raw_endian) == 'be', cfg%raw_skip_bytes, sc, prov, rst)
    else if (ends_with_ci(trim(path), '.nc') .or. ends_with_ci(trim(path), '.cdf')) then
      if (len_trim(cfg%nc_var) > 0) then
        if (cfg%nc_all_levels) then
          call nc3_read_to_scene_pack(trim(path), sc, prov, rst, var_name=trim(cfg%nc_var), &
               load_all_levels=.true.)
        else if (cfg%nc_level_set) then
          call nc3_read_to_scene_pack(trim(path), sc, prov, rst, var_name=trim(cfg%nc_var), &
               level_idx=cfg%nc_level)
        else
          call nc3_read_to_scene_pack(trim(path), sc, prov, rst, var_name=trim(cfg%nc_var))
        end if
      else
        if (cfg%nc_all_levels) then
          call nc3_read_to_scene_pack(trim(path), sc, prov, rst, load_all_levels=.true.)
        else if (cfg%nc_level_set) then
          call nc3_read_to_scene_pack(trim(path), sc, prov, rst, level_idx=cfg%nc_level)
        else
          call nc3_read_to_scene_pack(trim(path), sc, prov, rst)
        end if
      end if
    else if (ends_with_ci(trim(path), '.grib2') .or. ends_with_ci(trim(path), '.grb2') .or. &
             ends_with_ci(trim(path), '.grib') .or. grib2_is_grib2_file(trim(path))) then
      if (len_trim(cfg%nc_var) > 0) then
        call grib2_read_to_scene_pack(trim(path), sc, prov, rst, var_name=trim(cfg%nc_var))
      else if (cfg%nc_level_set) then
        call grib2_read_to_scene_pack(trim(path), sc, prov, rst, msg_index=cfg%nc_level)
      else
        call grib2_read_to_scene_pack(trim(path), sc, prov, rst)
      end if
    else if (ends_with_ci(trim(path), '.vtk')) then
      call vtk_read_to_scene_pack(trim(path), sc, prov, rst, &
           level_idx=merge(cfg%nc_level, 0, cfg%nc_level_set))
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
      stop 1, quiet=.true.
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
      write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
    end if
    call scene_read_provenance(sc, trim(dir_path), prov, ast)
    if (.not. status_is_ok(ast)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(ast%message); stop 1, quiet=.true.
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
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call scene_write(sc, trim(odir), rst)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call scene_write_provenance(prov, trim(odir), rst)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    write(output_unit, '(a,a,a,a,a,a,a)') 'imported ', trim(fmt_label), ' ', trim(path), &
         ' -> ', trim(odir), '  checksum=0x' // trim(sc%payload_checksum)
    call scene_destroy(sc)
  end subroutine run_import_generic_cli

  subroutine run_info_cli(path, cfg, q_frame, field_idx)
    character(len=*), intent(in) :: path
    type(data_cli_cfg_t), intent(in) :: cfg
    integer, intent(in), optional :: q_frame, field_idx
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(data_input_meta_t) :: meta
    type(status_t) :: rst, ncst
    integer :: f, sel_frame, sel_field
    logical :: is_nc, is_grib2, is_v1
    character(len=16) :: fmt_s

    sel_frame = 1; if (present(q_frame)) sel_frame = q_frame
    sel_field = 1; if (present(field_idx)) sel_field = field_idx
    is_v1 = (trim(cfg%contract_ver) == 'v1')
    fmt_s = detect_input_format(path, cfg)
    is_nc = (trim(fmt_s) == 'netcdf3')
    is_grib2 = (trim(fmt_s) == 'grib2')
    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      if (is_nc .and. is_v1) then
        write(output_unit, '(a,a,a,a,a,a,a,a,a)', advance='no') &
             '{"schema":"', DATA_CONTRACT_SCHEMA, '","swirltran_version":"', SWIRLTRAN_VERSION, &
             '","command":"info","framing":"json","path":"', json_escape_ascii(path), &
             '","format":"netcdf3","selection_error":"', json_escape_ascii(rst%message), '","netcdf":'
        call nc3_write_info_json(output_unit, trim(path), ncst)
        if (status_is_ok(ncst)) then
          write(output_unit, '(a)') '}'
          write(error_unit, '(a)') trim(rst%message)
          stop 2, quiet=.true.
        else
          write(output_unit, '(a)') 'null}'
        end if
      else if (is_grib2 .and. is_v1) then
        write(output_unit, '(a,a,a,a,a,a,a,a,a)', advance='no') &
             '{"schema":"', DATA_CONTRACT_SCHEMA, '","swirltran_version":"', SWIRLTRAN_VERSION, &
             '","command":"info","framing":"json","path":"', json_escape_ascii(path), &
             '","format":"grib2","selection_error":"', json_escape_ascii(rst%message), '","grib2":'
        call grib2_write_info_json(output_unit, trim(path), ncst)
        if (status_is_ok(ncst)) then
          write(output_unit, '(a)') '}'
          write(error_unit, '(a)') trim(rst%message)
          stop 2, quiet=.true.
        else
          write(output_unit, '(a)') 'null}'
        end if
      else if (is_nc .and. cfg%json_out) then
        call nc3_write_info_json(output_unit, trim(path), ncst)
        write(output_unit, '(a)') ''
        if (status_is_ok(ncst)) return
      else if (is_grib2 .and. cfg%json_out) then
        call grib2_write_info_json(output_unit, trim(path), ncst)
        write(output_unit, '(a)') ''
        if (status_is_ok(ncst)) return
      else if (is_nc .and. (.not. cfg%json_out)) then
        write(output_unit, '(a)') repeat('=', 72)
        write(output_unit, '(a,a)') 'SWIRLTRAN NETCDF-3 SCHEMA: ', trim(path)
        write(output_unit, '(a)') repeat('-', 72)
        call nc3_write_info(output_unit, trim(path), ncst)
        write(output_unit, '(a)') repeat('=', 72)
        if (status_is_ok(ncst)) return
      else if (is_grib2 .and. (.not. cfg%json_out)) then
        write(output_unit, '(a)') repeat('=', 72)
        write(output_unit, '(a,a)') 'SWIRLTRAN GRIB2 INVENTORY: ', trim(path)
        write(output_unit, '(a)') repeat('-', 72)
        call grib2_write_info(output_unit, trim(path), ncst)
        write(output_unit, '(a)') repeat('=', 72)
        if (status_is_ok(ncst)) return
      end if
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    if (is_v1) then
      call check_scene_selection(sc, sel_frame, sel_field, path)
      call build_input_meta(trim(path), trim(fmt_s), trim(cfg%nc_var), sel_field, sel_frame, &
           cfg%nc_level, sc, prov, meta)
      write(output_unit, '(a,a,a,a,a)', advance='no') &
           '{"schema":"', DATA_CONTRACT_SCHEMA, '","swirltran_version":"', SWIRLTRAN_VERSION, &
           '","command":"info","framing":"json","input":'
      call write_input_meta_json(output_unit, meta)
      write(output_unit, '(a)', advance='no') ',"fields":['
      do f = 1, sc%nfields
        write(output_unit, '(a,i0,a,a,a,a,a)', advance='no') '{"index":', f, &
             ',"name":"', json_escape_ascii(sc%field_names(f)), &
             '","units":"', json_escape_ascii(sc%field_units(f)), '"}'
        if (f < sc%nfields) write(output_unit, '(a)', advance='no') ','
      end do
      write(output_unit, '(a)', advance='no') ']'
      if (is_nc) then
        write(output_unit, '(a)', advance='no') ',"netcdf":'
        call nc3_write_info_json(output_unit, trim(path), ncst)
        if (.not. status_is_ok(ncst)) write(output_unit, '(a)', advance='no') 'null'
      else if (is_grib2) then
        write(output_unit, '(a)', advance='no') ',"grib2":'
        call grib2_write_info_json(output_unit, trim(path), ncst)
        if (.not. status_is_ok(ncst)) write(output_unit, '(a)', advance='no') 'null'
      end if
      write(output_unit, '(a)') '}'
      call scene_destroy(sc)
      return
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
      else if (is_grib2) then
        write(output_unit, '(a)') repeat('-', 72)
        call grib2_write_info(output_unit, trim(path), rst)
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
    type(data_input_meta_t) :: meta
    type(field_stats_t) :: fs
    type(status_t) :: rst
    character(len=96) :: lbl
    character(len=32) :: t_utc
    character(len=16) :: fmt_s, framing
    real(sp), allocatable :: drv_2d(:, :)
    integer :: t, t1, t2, uv_u, uv_v
    logical :: is_v1

    is_v1 = (trim(cfg%contract_ver) == 'v1')
    fmt_s = detect_input_format(path, cfg)
    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call check_scene_selection(sc, q_frame, field_idx, path)
    call detect_pack_vector_pair(sc, cfg%u_field, cfg%v_field, uv_u, uv_v)
    allocate(drv_2d(sc%nx, sc%ny))
    t1 = merge(1, q_frame, cfg%all_frames)
    t2 = merge(sc%nt, q_frame, cfg%all_frames)
    framing = merge('jsonl', 'json ', cfg%all_frames)
    do t = t1, t2
      if (cfg%derive_kind /= DERIVE_NONE) then
        call compute_derived_field(sc, t, field_idx, cfg%derive_kind, uv_u, uv_v, drv_2d, rst)
        if (.not. status_is_ok(rst)) then
          deallocate(drv_2d); call scene_destroy(sc)
          write(error_unit, '(a)') trim(rst%message); stop 2, quiet=.true.
        end if
        call compute_field_stats(drv_2d, sc%nx, sc%ny, sc%nodata_value, fs)
      else
        call compute_field_stats(sc%data(:, :, field_idx, t), sc%nx, sc%ny, sc%nodata_value, fs)
      end if
      if (is_v1) then
        call build_input_meta(trim(path), trim(fmt_s), trim(cfg%nc_var), field_idx, t, &
             cfg%nc_level, sc, prov, meta)
        call write_stats_contract_json(output_unit, meta, fs, trim(framing))
        cycle
      end if
      if (prov%loaded .and. t <= prov%n_times .and. len_trim(prov%valid_utc(t)) > 0) then
        t_utc = trim(prov%valid_utc(t))
      else
        write(t_utc, '(a,i4.4)') 'FRAME-', t
      end if
      if (cfg%csv_out .and. (.not. cfg%json_out)) then
        call write_field_stats_csv_row(output_unit, t, trim(t_utc), fs, t == t1)
      else
        if (cfg%derive_kind /= DERIVE_NONE) then
          write(lbl, '(a,a,a,a,i0,a,i0)') trim(sc%field_names(field_idx)), ' [', &
               trim(derive_kind_label(cfg%derive_kind)), '] frame ', t, '/', sc%nt
        else
          write(lbl, '(a,a,i0,a,i0)') trim(sc%field_names(field_idx)), ' frame ', t, '/', sc%nt
        end if
        call write_field_stats(output_unit, trim(lbl), fs, cfg%json_out)
      end if
    end do
    deallocate(drv_2d)
    call scene_destroy(sc)
  end subroutine run_stats_cli

  subroutine run_diff_regrid(sca, scb, path_a, path_b, q_frame, field_idx, cap_path, cfg)
    type(scene_pack_t), intent(inout) :: sca, scb
    character(len=*), intent(in) :: path_a, path_b, cap_path
    integer, intent(in) :: q_frame, field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    type(field_diff_t) :: df
    type(status_t) :: rst
    real(sp), allocatable :: rebinned(:, :)
    character(len=16) :: how
    character(len=24) :: s_l2, s_rmse, s_bias
    integer :: t, t1, t2
    logical :: num_pass, all_num_pass, is_v1

    how = 'conservative'
    if (trim(cfg%regrid_method) == 'bilinear') how = 'bilinear'
    is_v1 = (trim(cfg%contract_ver) == 'v1')
    if (trim(sca%field_names(field_idx)) /= trim(scb%field_names(field_idx))) then
      write(output_unit, '(a)') &
           'note: field names differ; numeric diff is index-aligned after regrid'
    end if
    write(output_unit, '(a)') &
         'note: input B was resampled onto A on a uniform lat-lon grid from -90 to 90, longitude periodic'
    allocate(rebinned(sca%nx, sca%ny))
    t1 = merge(1, q_frame, cfg%all_frames)
    t2 = merge(min(sca%nt, scb%nt), q_frame, cfg%all_frames)
    all_num_pass = .true.
    do t = t1, t2
      if (trim(how) == 'bilinear') then
        call geolab_regrid_bilinear(scb%data(:, :, field_idx, t), scb%nx, scb%ny, &
             rebinned, sca%nx, sca%ny, scb%nodata_value, rst)
      else
        call geolab_regrid_conservative(scb%data(:, :, field_idx, t), scb%nx, scb%ny, &
             rebinned, sca%nx, sca%ny, scb%nodata_value, rst)
      end if
      if (.not. status_is_ok(rst)) then
        call scene_destroy(sca); call scene_destroy(scb)
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
      call compute_field_diff(sca%data(:, :, field_idx, t), rebinned, sca%nx, sca%ny, &
           sca%nodata_value, df, nodata_b=scb%nodata_value)
      num_pass = (.not. cfg%has_diff_tol) .or. (df%rel_l2 <= cfg%diff_tol .and. df%mask_mismatch == 0)
      if (.not. num_pass) all_num_pass = .false.
      write(s_l2, '(g0.8)') df%rel_l2
      write(s_rmse, '(g0.8)') df%rmse
      write(s_bias, '(g0.8)') df%bias
      write(output_unit, '(a)') 'regrid inputs ' // trim(path_a) // ' ' // trim(path_b)
      write(output_unit, '(a)') '{"contract":"regrid-disclosure","method":"' // trim(how) // &
           '","native_comparable":false,"comparable_after_regrid":true,"rel_l2":' // trim(s_l2) // &
           ',"rmse":' // trim(s_rmse) // ',"bias":' // trim(s_bias) // '}'
    end do
    if (len_trim(cap_path) > 0) then
      call write_diff_png(trim(cap_path), sca%data(:, :, field_idx, q_frame), rebinned, &
           sca%nx, sca%ny, sca%nodata_value, rst, nodata_b=scb%nodata_value)
      if (.not. status_is_ok(rst)) then
        call scene_destroy(sca); call scene_destroy(scb)
        write(error_unit, '(a)') trim(rst%message)
        stop 1, quiet=.true.
      end if
    end if
    call scene_destroy(sca)
    call scene_destroy(scb)
    if (.not. all_num_pass) then
      if (is_v1) stop 4, quiet=.true.
      stop 1, quiet=.true.
    end if
  end subroutine run_diff_regrid

  subroutine run_diff_cli(path_a, path_b, q_frame, field_idx, cap_path, cfg)
    character(len=*), intent(in) :: path_a, path_b, cap_path
    integer, intent(in) :: q_frame, field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sca, scb
    type(scene_prov_t) :: prova, provb
    type(data_input_meta_t) :: ma, mb
    type(data_compare_eval_t) :: ev
    type(field_diff_t) :: df
    type(status_t) :: rst
    integer :: t, t1, t2, nt_use, worst_mm
    real(dp) :: worst_rel
    logical :: is_v1, art_req, art_prod, art_fail, any_art_fail, dst_exists
    logical :: num_pass, sci_pass, all_num_pass, any_incompat
    character(len=16) :: fmt_a, fmt_b, framing
    character(len=32) :: outcome
    character(len=160) :: art_err, next_act

    is_v1 = (trim(cfg%contract_ver) == 'v1')
    fmt_a = detect_input_format(path_a, cfg)
    fmt_b = detect_input_format(path_b, cfg)
    call load_any_grid_to_pack(trim(path_a), cfg, sca, prova, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call load_any_grid_to_pack(trim(path_b), cfg, scb, provb, rst)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sca); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call check_scene_selection(sca, q_frame, field_idx, path_a)
    call check_scene_selection(scb, q_frame, field_idx, path_b)

    if (len_trim(cfg%regrid_method) > 0 .and. sca%nx == scb%nx .and. sca%ny == scb%ny) then
      write(output_unit, '(a)') 'shapes already match; values were not resampled'
    end if
    if (len_trim(cfg%regrid_method) > 0 .and. (sca%nx /= scb%nx .or. sca%ny /= scb%ny)) then
      call run_diff_regrid(sca, scb, path_a, path_b, q_frame, field_idx, cap_path, cfg)
      return
    end if

    if (is_v1) then
      nt_use = min(sca%nt, scb%nt)
      t1 = merge(1, q_frame, cfg%all_frames)
      t2 = merge(nt_use, q_frame, cfg%all_frames)
      framing = merge('jsonl', 'json ', cfg%all_frames)
      art_req = (len_trim(cap_path) > 0)
      all_num_pass = .true.; any_incompat = .false.; any_art_fail = .false.
      do t = t1, t2
        call build_input_meta(trim(path_a), trim(fmt_a), trim(cfg%nc_var), field_idx, t, &
             cfg%nc_level, sca, prova, ma)
        call build_input_meta(trim(path_b), trim(fmt_b), trim(cfg%nc_var), field_idx, t, &
             cfg%nc_level, scb, provb, mb)
        call evaluate_compare_contract(ma, mb, cfg%index_space, ev)
        art_prod = .false.; art_fail = .false.; art_err = ''; next_act = ''
        if (ev%status == CMP_INCOMPATIBLE) then
          any_incompat = .true.
          df = field_diff_t()
          if (art_req) art_err = 'not written: comparison refused due to metadata mismatch'
          if (ev%shape_mismatch) then
            next_act = 'Grid shapes disagree; inspect both inputs with swirltran info before comparing.'
          else
            next_act = 'Inspect both inputs with swirltran info, align units/coords/time, ' // &
                 'or pass --index-space for a non-scientific array diff.'
          end if
          call write_diff_contract_json(output_unit, ma, mb, ev, df, trim(framing), &
               .false., cfg%has_diff_tol, cfg%diff_tol, .false., .false., &
               'refused_metadata_mismatch', art_req, trim(cap_path), .false., trim(art_err), trim(next_act))
          write(error_unit, '(a,a)') 'diff (--contract v1) refused: ', trim(ev%caveat)
          write(error_unit, '(a,a)') 'next: ', trim(next_act)
          cycle
        end if

        call compute_field_diff(sca%data(:, :, field_idx, t), scb%data(:, :, field_idx, t), &
             sca%nx, sca%ny, sca%nodata_value, df, nodata_b=scb%nodata_value)
        num_pass = (.not. cfg%has_diff_tol) .or. (df%rel_l2 <= cfg%diff_tol .and. df%mask_mismatch == 0)
        if (.not. num_pass) all_num_pass = .false.
        sci_pass = (ev%status == CMP_COMPARABLE) .and. num_pass .and. (df%mask_mismatch == 0)

        if (art_req .and. (t == q_frame .or. (.not. cfg%all_frames))) then
          inquire(file=trim(cap_path), exist=dst_exists)
          if (dst_exists .and. (.not. cfg%force_overwrite)) then
            art_prod = .false.
            art_err = 'destination already exists (pass --force to overwrite)'
            art_fail = .true.
            any_art_fail = .true.
            next_act = 'Choose a new --screenshot path or pass --force to overwrite the existing file.'
          else
            call write_diff_png(trim(cap_path), sca%data(:, :, field_idx, t), &
                 scb%data(:, :, field_idx, t), sca%nx, sca%ny, sca%nodata_value, rst, &
                 nodata_b=scb%nodata_value)
            if (status_is_ok(rst)) then
              art_prod = .true.
              art_err = ''
              next_act = 'Verify PNG integrity with: swirltran --verify-png "' // trim(cap_path) // '"'
            else
              art_prod = .false.
              art_err = trim(rst%message)
              art_fail = .true.
              any_art_fail = .true.
              next_act = 'Fix the destination directory/permissions and retry --screenshot.'
            end if
          end if
        end if

        if (art_fail) then
          outcome = 'artifact_write_failed'
        else if (.not. num_pass) then
          outcome = 'tolerance_exceeded'
          next_act = 'Difference exceeds --tol (or missing-data masks disagree); inspect --screenshot or stats.'
        else if (ev%status == CMP_COMPARABLE) then
          outcome = 'ok'
        else
          outcome = 'ok_index_space_only'
        end if

        call write_diff_contract_json(output_unit, ma, mb, ev, df, trim(framing), &
             .true., cfg%has_diff_tol, cfg%diff_tol, num_pass, sci_pass, &
             trim(outcome), art_req .and. (t == q_frame .or. (.not. cfg%all_frames)), &
             trim(cap_path), art_prod, trim(art_err), trim(next_act))
        if (art_fail) then
          write(error_unit, '(a,a)') 'diff (--contract v1) artifact write failed: ', trim(art_err)
          write(error_unit, '(a,a)') 'next: ', trim(next_act)
        else if (.not. num_pass) then
          write(error_unit, '(a,es12.4,a,es12.4,a,i0)') &
               'diff (--contract v1) tolerance exceeded: rel_l2=', df%rel_l2, &
               ' tol=', cfg%diff_tol, ' mask_mismatch=', df%mask_mismatch
        end if
      end do
      call scene_destroy(sca); call scene_destroy(scb)
      if (any_incompat) stop 3, quiet=.true.
      if (any_art_fail) stop 5, quiet=.true.
      if (.not. all_num_pass) stop 4, quiet=.true.
      return
    end if

    if (sca%nx /= scb%nx .or. sca%ny /= scb%ny) then
      call scene_destroy(sca); call scene_destroy(scb)
      write(error_unit, '(a)') 'diff: input grid shapes do not match'
      stop 2, quiet=.true.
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
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (.not. cfg%json_out .and. .not. cfg%csv_out) write(output_unit, '(a,a)') 'saved 3-panel diff PNG: ', trim(cap_path)
    end if
    call scene_destroy(sca)
    call scene_destroy(scb)
    if (cfg%has_diff_tol .and. (worst_rel > cfg%diff_tol .or. worst_mm > 0)) then
      stop 1, quiet=.true.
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
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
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
        deallocate(times); call scene_destroy(sc); write(error_unit, '(a)') '--slice-x exceeds grid nx'; stop 2, quiet=.true.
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
            write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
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
        if (len_trim(cfg%slice_png) > 0) then
          call plot_line_png(trim(cfg%slice_png), trim(sc%field_names(field_idx)) // '  ' // trim(lbl), &
               vals, sc%ny, sc%nodata_value, rst, x_label_opt='Y CELL INDEX', &
               y_label_opt=trim(sc%field_units(field_idx)))
          if (.not. status_is_ok(rst)) then
            deallocate(vals, times); call scene_destroy(sc)
            write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
          end if
          if (.not. cfg%json_out .and. .not. cfg%csv_out) then
            write(output_unit, '(a,a)') 'saved 1D transect PNG: ', trim(cfg%slice_png)
          end if
        end if
        deallocate(vals)
      end if
    else if (cfg%has_slice_y) then
      if (cfg%slice_y_idx < 1 .or. cfg%slice_y_idx > sc%ny) then
        deallocate(times); call scene_destroy(sc); write(error_unit, '(a)') '--slice-y exceeds grid ny'; stop 2, quiet=.true.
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
            write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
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
        if (len_trim(cfg%slice_png) > 0) then
          call plot_line_png(trim(cfg%slice_png), trim(sc%field_names(field_idx)) // '  ' // trim(lbl), &
               vals, sc%nx, sc%nodata_value, rst, x_label_opt='X CELL INDEX', &
               y_label_opt=trim(sc%field_units(field_idx)))
          if (.not. status_is_ok(rst)) then
            deallocate(vals, times); call scene_destroy(sc)
            write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
          end if
          if (.not. cfg%json_out .and. .not. cfg%csv_out) then
            write(output_unit, '(a,a)') 'saved 1D transect PNG: ', trim(cfg%slice_png)
          end if
        end if
        deallocate(vals)
      end if
    else if (cfg%has_probe .or. cfg%has_probe_ll) then
      if (cfg%has_probe_ll) then
        call scene_latlon_to_ij(sc, prov, cfg%probe_lat, cfg%probe_lon, px, py, rst)
        if (.not. status_is_ok(rst)) then
          deallocate(times); call scene_destroy(sc)
          write(error_unit, '(a)') trim(rst%message)
          stop 2, quiet=.true.
        end if
        write(lbl, '(a,f7.2,a,f8.2,a,i0,a,i0,a)') 'probe(', cfg%probe_lat, ',', cfg%probe_lon, &
             ' -> ', px, ',', py, ')'
      else
        px = cfg%probe_ix; py = cfg%probe_iy
        if (px < 1 .or. px > sc%nx .or. py < 1 .or. py > sc%ny) then
          deallocate(times); call scene_destroy(sc); write(error_unit, '(a)') '--probe exceeds grid bounds'; stop 2, quiet=.true.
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
        if (len_trim(cfg%slice_png) > 0 .and. sc%nt >= 2) then
          call plot_line_png(trim(cfg%slice_png), trim(sc%field_names(field_idx)) // '  ' // trim(lbl), &
               vals, sc%nt, sc%nodata_value, rst, x_label_opt='FRAME INDEX', &
               y_label_opt=trim(sc%field_units(field_idx)))
          if (.not. status_is_ok(rst)) then
            deallocate(vals, times); call scene_destroy(sc)
            write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
          end if
          if (.not. cfg%json_out .and. .not. cfg%csv_out) then
            write(output_unit, '(a,a)') 'saved time-series PNG: ', trim(cfg%slice_png)
          end if
        end if
        deallocate(vals)
      end if
    end if
    deallocate(times)
    call scene_destroy(sc)
  end subroutine run_slice_cli

  subroutine run_spectrum_cli(path, q_frame, field_idx, cap_path, cfg)
    character(len=*), intent(in) :: path, cap_path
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
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call check_scene_selection(sc, q_frame, field_idx)
    call compute_radial_spectrum(sc%data(:, :, field_idx, q_frame), sc%nx, sc%ny, &
         sc%nodata_value, e_k, n_bins, slope, rst, use_hann=cfg%spectrum_hann)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call write_radial_spectrum(output_unit, trim(sc%field_names(field_idx)), e_k, n_bins, &
         slope, cfg%csv_out, cfg%json_out)
    if (len_trim(cap_path) > 0) then
      call plot_spectrum_png(trim(cap_path), trim(sc%field_names(field_idx)), e_k, n_bins, slope, rst)
      if (.not. status_is_ok(rst)) then
        deallocate(e_k); call scene_destroy(sc)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (.not. cfg%json_out .and. .not. cfg%csv_out) then
        write(output_unit, '(a,a)') 'saved spectrum log-log PNG: ', trim(cap_path)
      end if
    end if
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
    logical :: dst_exists

    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call check_scene_selection(sc, q_frame, field_idx, path)
    if (trim(cfg%contract_ver) == 'v1' .and. (.not. cfg%force_overwrite)) then
      inquire(file=trim(out_path), exist=dst_exists)
      if (dst_exists) then
        call scene_destroy(sc)
        write(error_unit, '(a,a)') 'export (--contract v1) refused: destination exists (pass --force): ', trim(out_path)
        stop 5, quiet=.true.
      end if
    end if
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
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    write(output_unit, '(a,a,a,a,a,a)') 'exported ', trim(fmt), ' ', trim(path), ' -> ', trim(out_path)
    call scene_destroy(sc)
  end subroutine run_export_cli

  !> Run spectral 2D Helmholtz-Hodge velocity decomposition (u = u_rot + u_div + u_mean).
  subroutine run_helmholtz_cli(path, q_frame, cfg)
    character(len=*), intent(in) :: path
    integer, intent(in) :: q_frame
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(helmholtz_2d_t) :: hh
    type(status_t) :: rst
    integer :: uf, vf
    character(len=96) :: lbl

    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    if (sc%nfields < 2) then
      call scene_destroy(sc)
      write(error_unit, '(a)') 'helmholtz requires a multi-field input with at least 2 velocity fields (u, v)'
      stop 2, quiet=.true.
    end if
    call detect_pack_vector_pair(sc, cfg%u_field, cfg%v_field, uf, vf)
    if (uf <= 0 .or. vf <= 0) then
      uf = merge(cfg%u_field, 1, cfg%u_field > 0)
      vf = merge(cfg%v_field, 2, cfg%v_field > 0)
    end if
    call check_scene_selection(sc, q_frame, uf, path)
    call check_scene_selection(sc, q_frame, vf, path)
    call compute_helmholtz_2d(sc%data(:, :, uf, q_frame), sc%data(:, :, vf, q_frame), &
         sc%nx, sc%ny, sc%nodata_value, hh, rst, dx_in=sc%dx_m, dy_in=sc%dy_m)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    write(lbl, '(a,a,a,a,i0)') trim(sc%field_names(uf)), ',', trim(sc%field_names(vf)), ' frame ', q_frame
    call write_helmholtz_2d(output_unit, trim(lbl), hh, cfg%csv_out, cfg%json_out)
    call scene_destroy(sc)
  end subroutine run_helmholtz_cli

  !> Run Sirovich (1987) Snapshot POD / EOF modal decomposition across frames.
  subroutine run_pod_cli(path, field_idx, cap_path, cfg)
    character(len=*), intent(in) :: path, cap_path
    integer, intent(in) :: field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(pod_result_t) :: pod
    type(status_t) :: rst
    integer :: nm

    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call check_scene_selection(sc, 1, field_idx, path)
    if (sc%nt < 2) then
      call scene_destroy(sc)
      write(error_unit, '(a)') 'pod requires a multi-frame input (nt >= 2)'
      stop 2, quiet=.true.
    end if
    nm = max(1, min(sc%nt, cfg%pod_modes))
    call compute_snapshot_pod(sc%data(:, :, field_idx, 1:sc%nt), sc%nx, sc%ny, sc%nt, &
         sc%nodata_value, nm, pod, rst)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call write_pod_result(output_unit, trim(sc%field_names(field_idx)), pod, cfg%csv_out, cfg%json_out)
    if (len_trim(cap_path) > 0) then
      call plot_pod_png(trim(cap_path), trim(sc%field_names(field_idx)), pod, sc%nx, sc%ny, rst)
      if (.not. status_is_ok(rst)) then
        call pod_destroy(pod); call scene_destroy(sc)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      if (.not. cfg%json_out .and. .not. cfg%csv_out) then
        write(output_unit, '(a,a)') 'saved POD scree + EOF figure PNG: ', trim(cap_path)
      end if
    end if
    call pod_destroy(pod)
    call scene_destroy(sc)
  end subroutine run_pod_cli

  !> Detect a co-gridded 2D vector pair (u, v) in a multi-field scene pack.
  pure subroutine detect_pack_vector_pair(sc, req_u, req_v, u_idx, v_idx)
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
  end subroutine detect_pack_vector_pair

  !> Run pure-Fortran in-dataset search & hotspot finder (`swirltran find <path>`).
  subroutine run_find_cli(path, q_frame, field_idx, cfg)
    character(len=*), intent(in) :: path
    integer, intent(in) :: q_frame, field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(find_query_t) :: fq
    type(find_result_t) :: res
    type(status_t) :: rst
    integer :: uv_u, uv_v
    character(len=64) :: lbl
    character(len=24) :: units_s

    call load_any_grid_to_pack(trim(path), cfg, sc, prov, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if
    call check_scene_selection(sc, q_frame, field_idx, path)
    call detect_pack_vector_pair(sc, cfg%u_field, cfg%v_field, uv_u, uv_v)

    fq%has_gt      = cfg%has_gt;      fq%gt_val = cfg%gt_val
    fq%has_lt      = cfg%has_lt;      fq%lt_val = cfg%lt_val
    fq%has_between = cfg%has_between; fq%lo_val = cfg%lo_val; fq%hi_val = cfg%hi_val
    fq%top_k       = cfg%top_k;       fq%find_bottom = cfg%find_bottom
    fq%has_bbox    = cfg%has_bbox
    fq%lat_min     = cfg%bbox_lat0;   fq%lat_max = cfg%bbox_lat1
    fq%lon_min     = cfg%bbox_lon0;   fq%lon_max = cfg%bbox_lon1
    fq%all_frames  = cfg%all_frames
    fq%derive_kind = cfg%derive_kind

    call compute_field_find(sc, prov, q_frame, field_idx, uv_u, uv_v, fq, res, rst)
    if (.not. status_is_ok(rst)) then
      call scene_destroy(sc); write(error_unit, '(a)') trim(rst%message); stop 2, quiet=.true.
    end if
    lbl = trim(sc%field_names(field_idx))
    units_s = derive_kind_units(fq%derive_kind, trim(sc%field_units(field_idx)))
    call write_find_results(output_unit, trim(lbl), trim(units_s), fq, res, cfg%csv_out, cfg%json_out)
    call scene_destroy(sc)
  end subroutine run_find_cli

end module swirltran_data_cli
