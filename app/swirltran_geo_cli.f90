!> Wave 56 geophysical lab commands: regrid, clim, verify, ensemble, doctor.
module swirltran_geo_cli
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit, &
       compiler_version, compiler_options
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, &
       scene_write, is_safe_scene_dir, is_safe_creation_path
  use swirltran_scene_display, only: scene_prov_t, scene_write_provenance
  use swirltran_data_cli, only: data_cli_cfg_t, load_any_grid_to_pack
  use swirltran_geolab, only: geolab_regrid_bilinear, geolab_regrid_conservative, &
       geolab_zonal_mean, geolab_meridional_mean, geolab_temporal_anomaly, &
       geolab_ols_trend, geolab_verify_scores, geolab_ensemble, &
       doctor_report_t, doctor_fill
  use swirltran_order, only: ORDER_NUM_FAMILIES, order_row_t, order_run_family, order_run_all
  use swirltran_plot, only: plot_verify_skill_png
  use swirltran_tty, only: tty_query_size
  implicit none
  private

  public :: run_regrid_cli, run_clim_cli, run_verify_cli, run_verify_order_cli, &
       run_ensemble_cli, run_doctor_cli

contains

  subroutine run_regrid_cli(path, out_dir, mx, my, method, field_idx, cfg, json_out)
    character(len=*), intent(in) :: path, out_dir, method
    integer, intent(in) :: mx, my, field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    logical, intent(in), optional :: json_out
    type(scene_pack_t) :: src, dst
    type(scene_prov_t) :: prov
    type(status_t) :: st, pst
    character(len=16) :: how
    integer :: f, t, nuse
    real(sp), allocatable :: slab(:, :)
    logical :: as_json

    as_json = .false.
    if (present(json_out)) as_json = json_out

    how = normalize_method(method)
    if (len_trim(how) == 0) then
      write(error_unit, '(a)') 'regrid --method must be bilinear or conservative'
      stop 2, quiet=.true.
    end if
    if (mx < 2 .or. my < 2 .or. mx > 4096 .or. my > 4096) then
      write(error_unit, '(a)') 'regrid --shape must be WxH with each side in 2..4096'
      stop 2, quiet=.true.
    end if
    if (.not. is_safe_scene_dir(out_dir)) then
      write(error_unit, '(a)') 'regrid --out path is empty, too long, or not a safe directory'
      stop 2, quiet=.true.
    end if
    call load_any_grid_to_pack(trim(path), cfg, src, prov, st)
    if (.not. status_is_ok(st)) call fail_status(st)
    if (field_idx < 1 .or. field_idx > src%nfields) then
      call scene_destroy(src)
      write(error_unit, '(a)') 'regrid --field is outside the pack'
      stop 2, quiet=.true.
    end if
    call scene_init(dst, mx, my, src%nt, src%nfields, st)
    if (.not. status_is_ok(st)) then
      call scene_destroy(src)
      call fail_status(st)
    end if
    dst%scene_kind = src%scene_kind
    dst%scene_id = src%scene_id
    dst%title = src%title
    dst%nodata_value = src%nodata_value
    dst%field_names = src%field_names
    dst%field_units = src%field_units
    dst%crs_desc = 'uniform-latlon--90-90-periodic-lon'
    dst%source_desc = 'regrid ' // trim(how) // ' onto uniform lat-lon'
    allocate(slab(mx, my))
    nuse = src%nfields
    do t = 1, src%nt
      do f = 1, nuse
        if (trim(how) == 'bilinear') then
          call geolab_regrid_bilinear(src%data(:, :, f, t), src%nx, src%ny, &
               slab, mx, my, src%nodata_value, st)
        else
          call geolab_regrid_conservative(src%data(:, :, f, t), src%nx, src%ny, &
               slab, mx, my, src%nodata_value, st)
        end if
        if (.not. status_is_ok(st)) then
          call scene_destroy(src); call scene_destroy(dst)
          call fail_status(st)
        end if
        dst%data(:, :, f, t) = slab
      end do
    end do
    call ensure_dir(trim(out_dir))
    call scene_write(dst, trim(out_dir), st)
    if (.not. status_is_ok(st)) then
      call scene_destroy(src); call scene_destroy(dst)
      call fail_status(st)
    end if
    if (prov%loaded) call scene_write_provenance(prov, trim(out_dir), pst)
    if (as_json) then
      write(output_unit, '(a,a,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,a,a)') &
           '{"command":"regrid","method":"', trim(how), '","src_nx":', src%nx, &
           ',"src_ny":', src%ny, ',"dst_nx":', mx, ',"dst_ny":', my, &
           ',"nt":', src%nt, ',"nfields":', nuse, ',"out":"', trim(ascii_one_line(out_dir)), '"}'
    else
      write(output_unit, '(a)') &
           'regrid assumes a uniform global lat-lon grid from -90 to 90, longitude periodic'
      write(output_unit, '(a,a,a,i0,a,i0,a,i0,a,i0,a,a)') &
           'regrid ', trim(how), ' ', src%nx, 'x', src%ny, ' -> ', mx, 'x', my, &
           '  wrote ', trim(out_dir)
    end if
    call scene_destroy(src)
    call scene_destroy(dst)
  end subroutine run_regrid_cli

  subroutine run_clim_cli(path, mode, field_idx, cfg, json_out)
    character(len=*), intent(in) :: path, mode
    integer, intent(in) :: field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    logical, intent(in), optional :: json_out
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: st
    character(len=16) :: how
    character(len=24) :: s1, s2, s3
    real(dp), allocatable :: series(:)
    real(sp), allocatable :: cube(:, :, :), anom(:, :, :)
    real(dp), allocatable :: slope(:, :), r2(:, :)
    real(dp) :: vmin, vmax, vmean, acc, rms
    integer :: i, j, t, n, nx, ny, nt
    logical :: as_json

    as_json = .false.
    if (present(json_out)) as_json = json_out

    how = ''
    if (trim(mode) == 'zonal') how = 'zonal'
    if (trim(mode) == 'meridional') how = 'meridional'
    if (trim(mode) == 'anomaly') how = 'anomaly'
    if (trim(mode) == 'trend') how = 'trend'
    if (len_trim(how) == 0) then
      write(error_unit, '(a)') 'clim mode must be zonal, meridional, anomaly, or trend'
      stop 2, quiet=.true.
    end if
    call load_any_grid_to_pack(trim(path), cfg, sc, prov, st)
    if (.not. status_is_ok(st)) call fail_status(st)
    if (field_idx < 1 .or. field_idx > sc%nfields) then
      call scene_destroy(sc)
      write(error_unit, '(a)') 'clim --field is outside the pack'
      stop 2, quiet=.true.
    end if
    nx = sc%nx; ny = sc%ny; nt = sc%nt
    if (how == 'zonal') then
      allocate(series(ny))
      call geolab_zonal_mean(sc%data(:, :, field_idx, 1), nx, ny, sc%nodata_value, series, st)
      if (.not. status_is_ok(st)) then
        call scene_destroy(sc); call fail_status(st)
      end if
      call series_summary(series, ny, sc%nodata_value, vmin, vmax, vmean)
      if (as_json) then
        call fmt_json_dp(vmin, s1); call fmt_json_dp(vmax, s2); call fmt_json_dp(vmean, s3)
        write(output_unit, '(a,a,a,a,a,a,a,a,a,a,a)') &
             '{"command":"clim","mode":"zonal","field":"', trim(ascii_one_line(sc%field_names(field_idx))), &
             '","units":"', trim(ascii_one_line(sc%field_units(field_idx))), &
             '","min":', trim(s1), ',"max":', trim(s2), ',"mean":', trim(s3), '}'
      else
        write(output_unit, '(a,a,a,es12.4,a,es12.4,a,es12.4)') &
             'clim zonal ', trim(sc%field_names(field_idx)), &
             ' min=', vmin, ' max=', vmax, ' mean=', vmean
      end if
    else if (how == 'meridional') then
      allocate(series(nx))
      call geolab_meridional_mean(sc%data(:, :, field_idx, 1), nx, ny, sc%nodata_value, series, st)
      if (.not. status_is_ok(st)) then
        call scene_destroy(sc); call fail_status(st)
      end if
      call series_summary(series, nx, sc%nodata_value, vmin, vmax, vmean)
      if (as_json) then
        call fmt_json_dp(vmin, s1); call fmt_json_dp(vmax, s2); call fmt_json_dp(vmean, s3)
        write(output_unit, '(a,a,a,a,a,a,a,a,a,a,a)') &
             '{"command":"clim","mode":"meridional","field":"', trim(ascii_one_line(sc%field_names(field_idx))), &
             '","units":"', trim(ascii_one_line(sc%field_units(field_idx))), &
             '","min":', trim(s1), ',"max":', trim(s2), ',"mean":', trim(s3), '}'
      else
        write(output_unit, '(a,a,a,es12.4,a,es12.4,a,es12.4)') &
             'clim meridional ', trim(sc%field_names(field_idx)), &
             ' min=', vmin, ' max=', vmax, ' mean=', vmean
      end if
    else if (how == 'anomaly') then
      allocate(cube(nx, ny, nt), anom(nx, ny, nt))
      cube = sc%data(:, :, field_idx, :)
      call geolab_temporal_anomaly(cube, nx, ny, nt, sc%nodata_value, anom, st)
      if (.not. status_is_ok(st)) then
        call scene_destroy(sc); call fail_status(st)
      end if
      acc = 0.0_dp; n = 0
      do t = 1, nt
        do j = 1, ny
          do i = 1, nx
            if (.not. ieee_is_finite(real(anom(i, j, t), dp))) cycle
            if (abs(real(anom(i, j, t), dp) - real(sc%nodata_value, dp)) < 1.0e-3_dp) cycle
            acc = acc + real(anom(i, j, t), dp)**2
            n = n + 1
          end do
        end do
      end do
      rms = 0.0_dp
      if (n > 0) rms = sqrt(acc / real(n, dp))
      if (as_json) then
        call fmt_json_dp(rms, s1)
        write(output_unit, '(a,a,a,a,a,a,a,i0,a)') &
             '{"command":"clim","mode":"anomaly","field":"', trim(ascii_one_line(sc%field_names(field_idx))), &
             '","units":"', trim(ascii_one_line(sc%field_units(field_idx))), &
             '","rms":', trim(s1), ',"n":', n, '}'
      else
        write(output_unit, '(a,a,a,es12.4,a,i0)') &
             'clim anomaly ', trim(sc%field_names(field_idx)), ' rms=', rms, ' n=', n
      end if
    else
      if (nt < 3) then
        call scene_destroy(sc)
        write(error_unit, '(a)') 'clim trend needs at least 3 frames'
        stop 2, quiet=.true.
      end if
      allocate(cube(nx, ny, nt), slope(nx, ny), r2(nx, ny))
      cube = sc%data(:, :, field_idx, :)
      call geolab_ols_trend(cube, nx, ny, nt, sc%nodata_value, slope, r2, st)
      if (.not. status_is_ok(st)) then
        call scene_destroy(sc); call fail_status(st)
      end if
      call mean_finite(slope, nx * ny, sc%nodata_value, vmean)
      call mean_finite(r2, nx * ny, sc%nodata_value, vmax)
      if (as_json) then
        call fmt_json_dp(vmean, s1); call fmt_json_dp(vmax, s2)
        write(output_unit, '(a,a,a,a,a,a,a,a,a)') &
             '{"command":"clim","mode":"trend","field":"', trim(ascii_one_line(sc%field_names(field_idx))), &
             '","units":"', trim(ascii_one_line(sc%field_units(field_idx))), &
             '","slope_mean":', trim(s1), ',"r2_mean":', trim(s2), '}'
      else
        write(output_unit, '(a,a,a,es12.4,a,es12.4)') &
             'clim trend ', trim(sc%field_names(field_idx)), &
             ' slope_mean=', vmean, ' r2_mean=', vmax
      end if
    end if
    call scene_destroy(sc)
  end subroutine run_clim_cli

  subroutine run_verify_cli(path_a, path_b, field_idx, do_regrid, method, cfg, json_out, &
       all_frames, plot_path)
    character(len=*), intent(in) :: path_a, path_b, method
    integer, intent(in) :: field_idx
    logical, intent(in) :: do_regrid
    type(data_cli_cfg_t), intent(in) :: cfg
    logical, intent(in), optional :: json_out, all_frames
    character(len=*), intent(in), optional :: plot_path
    type(scene_pack_t) :: a, b
    type(scene_prov_t) :: pa, pb
    type(status_t) :: st
    real(sp), allocatable :: rebinned(:, :)
    real(dp), allocatable :: acc_arr(:), rmse_arr(:), bias_arr(:)
    real(dp) :: acc, rmse, bias, m_acc, m_rmse, m_bias
    character(len=16) :: how
    character(len=24) :: s_acc, s_rmse, s_bias
    character(len=32) :: utc_s
    character(len=256) :: out_png
    integer :: fa, fb, t, nt_run, tb
    logical :: as_json, do_all, did_regrid

    as_json = .false.
    if (present(json_out)) as_json = json_out
    do_all = .false.
    if (present(all_frames)) do_all = all_frames
    out_png = ''
    if (present(plot_path)) out_png = trim(plot_path)
    did_regrid = .false.
    how = 'none'

    call load_any_grid_to_pack(trim(path_a), cfg, a, pa, st)
    if (.not. status_is_ok(st)) call fail_status(st)
    call load_any_grid_to_pack(trim(path_b), cfg, b, pb, st)
    if (.not. status_is_ok(st)) then
      call scene_destroy(a); call fail_status(st)
    end if
    fa = min(field_idx, a%nfields)
    fb = min(field_idx, b%nfields)
    if (field_idx < 1 .or. field_idx > a%nfields .or. field_idx > b%nfields) then
      call scene_destroy(a); call scene_destroy(b)
      write(error_unit, '(a)') 'verify --field is outside one of the packs'
      stop 2, quiet=.true.
    end if
    if (a%nx /= b%nx .or. a%ny /= b%ny) then
      if (.not. do_regrid) then
        call scene_destroy(a); call scene_destroy(b)
        write(error_unit, '(a)') 'verify: grid shapes differ; regrid first or pass --regrid'
        stop 2, quiet=.true.
      end if
      how = normalize_method(method)
      if (len_trim(how) == 0) how = 'conservative'
      allocate(rebinned(a%nx, a%ny))
      did_regrid = .true.
      if (.not. as_json) write(output_unit, '(a,a)') &
           'verify resampled B onto A on a uniform lat-lon grid, method=', trim(how)
    end if

    if (do_all) then
      if (b%nt == 1) then
        nt_run = a%nt
      else
        nt_run = min(a%nt, b%nt)
      end if
    else
      nt_run = 1
    end if
    allocate(acc_arr(nt_run), rmse_arr(nt_run), bias_arr(nt_run))

    do t = 1, nt_run
      tb = merge(1, t, b%nt == 1)
      if (did_regrid) then
        if (trim(how) == 'bilinear') then
          call geolab_regrid_bilinear(b%data(:, :, fb, tb), b%nx, b%ny, &
               rebinned, a%nx, a%ny, b%nodata_value, st)
        else
          call geolab_regrid_conservative(b%data(:, :, fb, tb), b%nx, b%ny, &
               rebinned, a%nx, a%ny, b%nodata_value, st)
        end if
        if (.not. status_is_ok(st)) then
          call scene_destroy(a); call scene_destroy(b); call fail_status(st)
        end if
        call geolab_verify_scores(a%data(:, :, fa, t), rebinned, a%nx, a%ny, &
             a%nodata_value, acc, rmse, bias, st)
      else
        call geolab_verify_scores(a%data(:, :, fa, t), b%data(:, :, fb, tb), &
             a%nx, a%ny, a%nodata_value, acc, rmse, bias, st)
      end if
      if (.not. status_is_ok(st)) then
        call scene_destroy(a); call scene_destroy(b); call fail_status(st)
      end if
      acc_arr(t) = acc; rmse_arr(t) = rmse; bias_arr(t) = bias
    end do

    if (len_trim(out_png) > 0) then
      call plot_verify_skill_png(trim(out_png), trim(a%field_names(fa)), &
           trim(a%field_units(fa)), acc_arr, rmse_arr, bias_arr, nt_run, st)
      if (.not. status_is_ok(st)) then
        call scene_destroy(a); call scene_destroy(b); call fail_status(st)
      end if
      if (.not. as_json) write(output_unit, '(a,a)') 'saved verification scorecard: ', trim(out_png)
    end if

    if (.not. do_all) then
      acc = acc_arr(1); rmse = rmse_arr(1); bias = bias_arr(1)
      if (as_json) then
        call fmt_json_dp(acc, s_acc); call fmt_json_dp(rmse, s_rmse); call fmt_json_dp(bias, s_bias)
        write(output_unit, '(a,a,a,a,a,a,a,a,a,a,a,a,a)') &
             '{"command":"verify","field":"', trim(ascii_one_line(a%field_names(fa))), &
             '","regrid":', merge('true ', 'false', did_regrid), ',"method":"', trim(how), &
             '","acc":', trim(s_acc), ',"rmse":', trim(s_rmse), ',"bias":', trim(s_bias), '}'
      else
        write(output_unit, '(a,f8.4,a,es12.4,a,es12.4)') &
             'verify acc=', acc, ' rmse=', rmse, ' bias=', bias
      end if
    else
      m_acc = sum(acc_arr) / real(nt_run, dp)
      m_rmse = sum(rmse_arr) / real(nt_run, dp)
      m_bias = sum(bias_arr) / real(nt_run, dp)
      if (as_json) then
        call fmt_json_dp(m_acc, s_acc); call fmt_json_dp(m_rmse, s_rmse); call fmt_json_dp(m_bias, s_bias)
        write(output_unit, '(a,a,a,a,a,a,a,i0,a,a,a,a,a,a,a)', advance='no') &
             '{"command":"verify","field":"', trim(ascii_one_line(a%field_names(fa))), &
             '","regrid":', merge('true ', 'false', did_regrid), ',"method":"', trim(how), &
             '","n_frames":', nt_run, ',"mean_acc":', trim(s_acc), &
             ',"mean_rmse":', trim(s_rmse), ',"mean_bias":', trim(s_bias), ',"frames":['
        do t = 1, nt_run
          if (pa%loaded .and. t <= pa%n_times) then
            utc_s = trim(ascii_one_line(pa%valid_utc(t)))
          else
            write(utc_s, '(a,i0)') 'frame-', t
          end if
          call fmt_json_dp(acc_arr(t), s_acc)
          call fmt_json_dp(rmse_arr(t), s_rmse)
          call fmt_json_dp(bias_arr(t), s_bias)
          write(output_unit, '(a,i0,a,a,a,a,a,a,a,a,a)', advance='no') &
               '{"frame":', t, ',"valid_utc":"', trim(utc_s), &
               '","acc":', trim(s_acc), ',"rmse":', trim(s_rmse), ',"bias":', trim(s_bias), '}'
          if (t < nt_run) write(output_unit, '(a)', advance='no') ','
        end do
        write(output_unit, '(a)') ']}'
      else
        write(output_unit, '(a)') 'frame  valid_utc              acc       rmse         bias'
        do t = 1, nt_run
          if (pa%loaded .and. t <= pa%n_times) then
            utc_s = trim(ascii_one_line(pa%valid_utc(t)))
          else
            write(utc_s, '(a,i0)') 'frame-', t
          end if
          write(output_unit, '(i5,2x,a20,1x,f8.4,1x,es12.4,1x,es12.4)') &
               t, utc_s(1:20), acc_arr(t), rmse_arr(t), bias_arr(t)
        end do
        write(output_unit, '(a,i0,a,f8.4,a,es12.4,a,es12.4)') &
             'verify summary (n=', nt_run, ') mean_acc=', m_acc, ' mean_rmse=', m_rmse, ' mean_bias=', m_bias
      end if
    end if
    call scene_destroy(a)
    call scene_destroy(b)
  end subroutine run_verify_cli

  !> Run registered smooth observed-order convergence checks across solver families
  !> (issue #120: swirltran verify order [<family|all>] [--json]).
  subroutine run_verify_order_cli(family, json_out)
    character(len=*), intent(in) :: family
    logical, intent(in) :: json_out
    type(order_row_t) :: rows(ORDER_NUM_FAMILIES)
    type(status_t) :: st
    integer :: n_rows, k, n_pass, nr
    character(len=24) :: s_l1, s_li, s_rat, s_ord

    if (len_trim(family) == 0 .or. trim(family) == 'all') then
      call order_run_all(rows, n_rows, st)
    else
      call order_run_family(trim(family), rows(1), st)
      n_rows = 1
    end if
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message)
      stop 2, quiet=.true.
    end if

    n_pass = 0
    do k = 1, n_rows
      if (rows(k)%passed) n_pass = n_pass + 1
    end do

    if (json_out) then
      write(output_unit, '(a)', advance='no') '['
      do k = 1, n_rows
        nr = rows(k)%n_res
        call fmt_json_dp(rows(k)%l1_err(nr), s_l1)
        call fmt_json_dp(rows(k)%linf_err(nr), s_li)
        call fmt_json_dp(rows(k)%ratio_last, s_rat)
        call fmt_json_dp(rows(k)%obs_order, s_ord)
        if (k > 1) write(output_unit, '(a)', advance='no') ','
        write(output_unit, '(a,a,a,a,a,i0,a,a,a,a,a,a,a,a,a,a,a)', advance='no') &
             '{"family":"', trim(rows(k)%family), '","case":"', trim(rows(k)%test_case), &
             '","fine_n":', rows(k)%res(nr), ',"l1_fine":', trim(s_l1), &
             ',"linf_fine":', trim(s_li), ',"ratio":', trim(s_rat), &
             ',"order":', trim(s_ord), ',"passed":', merge('true ', 'false', rows(k)%passed), '}'
      end do
      write(output_unit, '(a)') ']'
    else
      write(output_unit, '(a)') '================================================================================'
      write(output_unit, '(a)') 'SWIRLTRAN OBSERVED-ORDER VERIFICATION TABLE'
      write(output_unit, '(a)') &
           'family          case                             fine_N  L1_fine    Linf_fine  ratio   p     status'
      write(output_unit, '(a)') '--------------------------------------------------------------------------------'
      do k = 1, n_rows
        nr = rows(k)%n_res
        write(output_unit, '(a15,1x,a32,1x,i6,2x,es9.2,2x,es9.2,2x,f5.3,2x,f5.2,2x,a)') &
             rows(k)%family(1:15), rows(k)%test_case(1:32), rows(k)%res(nr), &
             rows(k)%l1_err(nr), rows(k)%linf_err(nr), rows(k)%ratio_last, &
             rows(k)%obs_order, merge('PASS', 'FAIL', rows(k)%passed)
      end do
      write(output_unit, '(a)') '--------------------------------------------------------------------------------'
      write(output_unit, '(a,i0,a,i0,a)') &
           'observed-order coverage: ', n_pass, '/', n_rows, ' families PASS'
      write(output_unit, '(a)') '================================================================================'
    end if
    if (n_pass < n_rows) stop 1, quiet=.true.
  end subroutine run_verify_order_cli

  subroutine run_ensemble_cli(paths, npath, out_dir, field_idx, cfg, json_out)
    character(len=*), intent(in) :: paths(:), out_dir
    integer, intent(in) :: npath, field_idx
    type(data_cli_cfg_t), intent(in) :: cfg
    logical, intent(in), optional :: json_out
    type(scene_pack_t) :: member, out
    type(scene_prov_t) :: prov
    type(status_t) :: st
    real(sp), allocatable :: stack(:, :, :), mean(:, :), spread(:, :)
    integer :: m, nx, ny
    real(sp) :: nod
    character(len=32) :: fname, funits
    logical :: as_json

    as_json = .false.
    if (present(json_out)) as_json = json_out

    if (npath < 2 .or. npath > 8) then
      write(error_unit, '(a)') 'ensemble needs 2 to 8 scene-pack paths'
      stop 2, quiet=.true.
    end if
    if (.not. is_safe_scene_dir(out_dir)) then
      write(error_unit, '(a)') 'ensemble --out path is empty, too long, or not a safe directory'
      stop 2, quiet=.true.
    end if
    call load_any_grid_to_pack(trim(paths(1)), cfg, member, prov, st)
    if (.not. status_is_ok(st)) call fail_status(st)
    if (field_idx < 1 .or. field_idx > member%nfields) then
      call scene_destroy(member)
      write(error_unit, '(a)') 'ensemble --field is outside the first pack'
      stop 2, quiet=.true.
    end if
    nx = member%nx; ny = member%ny
    nod = member%nodata_value
    fname = member%field_names(field_idx)
    funits = member%field_units(field_idx)
    allocate(stack(nx, ny, npath), mean(nx, ny), spread(nx, ny))
    stack(:, :, 1) = member%data(:, :, field_idx, 1)
    call scene_destroy(member)
    do m = 2, npath
      call load_any_grid_to_pack(trim(paths(m)), cfg, member, prov, st)
      if (.not. status_is_ok(st)) call fail_status(st)
      if (member%nx /= nx .or. member%ny /= ny .or. field_idx > member%nfields) then
        call scene_destroy(member)
        write(error_unit, '(a)') 'ensemble members must share a grid and the selected field'
        stop 2, quiet=.true.
      end if
      stack(:, :, m) = member%data(:, :, field_idx, 1)
      call scene_destroy(member)
    end do
    call geolab_ensemble(stack, nx, ny, npath, nod, mean, spread, st)
    if (.not. status_is_ok(st)) call fail_status(st)
    call scene_init(out, nx, ny, 1, 2, st)
    if (.not. status_is_ok(st)) call fail_status(st)
    out%field_names(1) = 'mean'
    out%field_names(2) = 'spread'
    out%field_units(1) = trim(funits)
    out%field_units(2) = trim(funits)
    out%scene_id = 'ensemble'
    out%title = 'ensemble ' // trim(fname)
    out%source_desc = 'population mean and RMS spread'
    out%data(:, :, 1, 1) = mean
    out%data(:, :, 2, 1) = spread
    call ensure_dir(trim(out_dir))
    call scene_write(out, trim(out_dir), st)
    call scene_destroy(out)
    if (.not. status_is_ok(st)) call fail_status(st)
    if (as_json) then
      write(output_unit, '(a,i0,a,i0,a,i0,a,a,a,a,a,a,a)') &
           '{"command":"ensemble","members":', npath, ',"nx":', nx, ',"ny":', ny, &
           ',"field":"', trim(ascii_one_line(fname)), '","units":"', trim(ascii_one_line(funits)), &
           '","out":"', trim(ascii_one_line(out_dir)), '"}'
    else
      write(output_unit, '(a,i0,a,a)') 'ensemble n=', npath, ' wrote ', trim(out_dir)
    end if
  end subroutine run_ensemble_cli

  subroutine run_doctor_cli(as_json)
    logical, intent(in) :: as_json
    type(doctor_report_t) :: rep
    integer :: cols, rows
    logical :: found
    character(len=160) :: comp, opts
    character(len=8) :: abool
    character(len=16) :: term

    call doctor_fill(rep)
    cols = 0; rows = 0; found = .false.
    call tty_query_size(cols, rows, found)
    if (found) then
      term = 'known'
    else
      term = 'unknown'
      cols = 0; rows = 0
    end if
    comp = ascii_one_line(compiler_version())
    opts = ascii_one_line(compiler_options())
    if (as_json) then
      write(output_unit, '(a)') '{'
      write(output_unit, '(a,a,a)') '  "version": "', trim(rep%version), '",'
      write(output_unit, '(a,i0,a)') '  "sp_bits": ', rep%sp_bits, ','
      write(output_unit, '(a,i0,a)') '  "dp_bits": ', rep%dp_bits, ','
      abool = 'false'
      if (rep%arithmetic_ok) abool = 'true'
      write(output_unit, '(a,a,a)') '  "arithmetic_ok": ', trim(abool), ','
      write(output_unit, '(a,a,a)') '  "compiler": "', trim(comp), '",'
      write(output_unit, '(a,a,a)') '  "options": "', trim(opts), '",'
      write(output_unit, '(a,i0,a)') '  "terminal_cols": ', cols, ','
      write(output_unit, '(a,i0,a)') '  "terminal_rows": ', rows, ','
      write(output_unit, '(a,a,a)') '  "terminal": "', trim(term), '"'
      write(output_unit, '(a)') '}'
    else
      write(output_unit, '(a,a)') 'swirltran ', trim(rep%version)
      write(output_unit, '(a,i0,a,i0,a,l1)') 'storage sp=', rep%sp_bits, ' dp=', rep%dp_bits, &
           ' arithmetic_ok=', rep%arithmetic_ok
      write(output_unit, '(a,a)') 'compiler: ', trim(comp)
      write(output_unit, '(a,a)') 'options: ', trim(opts)
      if (found) then
        write(output_unit, '(a,i0,a,i0)') 'terminal: ', cols, ' x ', rows
      else
        write(output_unit, '(a)') 'terminal: unknown'
      end if
    end if
  end subroutine run_doctor_cli

  subroutine fail_status(st)
    type(status_t), intent(in) :: st
    write(error_unit, '(a)') trim(st%message)
    stop 1, quiet=.true.
  end subroutine fail_status

  subroutine ensure_dir(dir)
    character(len=*), intent(in) :: dir
    character(len=32) :: os_val
    integer :: ex_st, cmd_st, os_len
    logical :: is_win, exists

    inquire(file=trim(dir) // '/.', exist=exists)
    if (exists) return
    if (.not. is_safe_creation_path(dir)) then
      write(error_unit, '(a)') 'Create this directory first or use letters, digits, spaces, slash, dot, dash and underscore'
      stop 2, quiet=.true.
    end if
    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    is_win = (os_len > 0 .and. index(os_val, 'Windows') > 0)
    if (is_win) then
      call execute_command_line('if not exist "' // trim(dir) // '" mkdir "' // trim(dir) // '"', &
           wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    else
      call execute_command_line('mkdir -p "' // trim(dir) // '"', &
           wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
    inquire(file=trim(dir) // '/.', exist=exists)
    if (.not. exists .or. cmd_st /= 0) then
      write(error_unit, '(a)') 'could not create output directory'
      stop 1, quiet=.true.
    end if
  end subroutine ensure_dir

  pure function normalize_method(method) result(how)
    character(len=*), intent(in) :: method
    character(len=16) :: how
    how = ''
    if (len_trim(method) == 0 .or. trim(method) == 'conservative') then
      how = 'conservative'
    else if (trim(method) == 'bilinear') then
      how = 'bilinear'
    end if
  end function normalize_method

  subroutine series_summary(series, n, nodata, vmin, vmax, vmean)
    integer, intent(in) :: n
    real(dp), intent(in) :: series(n)
    real(sp), intent(in) :: nodata
    real(dp), intent(out) :: vmin, vmax, vmean
    integer :: i, nok
    real(dp) :: acc
    vmin = huge(1.0_dp); vmax = -huge(1.0_dp); vmean = 0.0_dp
    acc = 0.0_dp; nok = 0
    do i = 1, n
      if (.not. ieee_is_finite(series(i))) cycle
      if (abs(series(i) - real(nodata, dp)) < 1.0e-3_dp) cycle
      vmin = min(vmin, series(i))
      vmax = max(vmax, series(i))
      acc = acc + series(i)
      nok = nok + 1
    end do
    if (nok == 0) then
      vmin = 0.0_dp; vmax = 0.0_dp; vmean = 0.0_dp
    else
      vmean = acc / real(nok, dp)
    end if
  end subroutine series_summary

  subroutine mean_finite(v, n, nodata, vmean)
    integer, intent(in) :: n
    real(dp), intent(in) :: v(n)
    real(sp), intent(in) :: nodata
    real(dp), intent(out) :: vmean
    integer :: i, nok
    real(dp) :: acc
    acc = 0.0_dp; nok = 0
    do i = 1, n
      if (.not. ieee_is_finite(v(i))) cycle
      if (abs(v(i) - real(nodata, dp)) < 1.0e-3_dp) cycle
      acc = acc + v(i)
      nok = nok + 1
    end do
    if (nok == 0) then
      vmean = 0.0_dp
    else
      vmean = acc / real(nok, dp)
    end if
  end subroutine mean_finite

  pure subroutine fmt_json_dp(val, buf)
    real(dp), intent(in) :: val
    character(len=*), intent(out) :: buf
    if (.not. ieee_is_finite(val)) then
      buf = 'null'
    else
      write(buf, '(g0.8)') val
      buf = adjustl(buf)
      if (buf(1:1) == '.') buf = '0' // trim(buf)
      if (len_trim(buf) >= 2) then
        if (buf(1:2) == '-.') buf = '-0.' // trim(buf(3:))
      end if
      if (buf(len_trim(buf):len_trim(buf)) == '.') buf = trim(buf) // '0'
    end if
  end subroutine fmt_json_dp

  function ascii_one_line(s) result(out)
    character(len=*), intent(in) :: s
    character(len=160) :: out
    integer :: i, n, ic, j
    out = ''
    n = min(len_trim(s), 160)
    j = 0
    do i = 1, n
      ic = iachar(s(i:i))
      if (ic == 34 .or. ic == 92) then
        if (j < 160) then
          j = j + 1
          out(j:j) = ' '
        end if
      else if (ic >= 32 .and. ic <= 126) then
        j = j + 1
        out(j:j) = s(i:i)
      else if (j < 160) then
        j = j + 1
        out(j:j) = ' '
      end if
    end do
  end function ascii_one_line

end module swirltran_geo_cli
