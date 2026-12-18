!> Wave 56 geophysical lab commands: regrid, clim, verify, ensemble, doctor.
module swirltran_geo_cli
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit, &
       compiler_version, compiler_options
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, &
       scene_read, scene_write, is_safe_scene_dir, is_safe_creation_path
  use swirltran_geolab, only: geolab_regrid_bilinear, geolab_regrid_conservative, &
       geolab_zonal_mean, geolab_meridional_mean, geolab_temporal_anomaly, &
       geolab_ols_trend, geolab_verify_scores, geolab_ensemble, &
       doctor_report_t, doctor_fill
  use swirltran_tty, only: tty_query_size
  implicit none
  private

  public :: run_regrid_cli, run_clim_cli, run_verify_cli, run_ensemble_cli, run_doctor_cli

contains

  subroutine run_regrid_cli(path, out_dir, mx, my, method, field_idx)
    character(len=*), intent(in) :: path, out_dir, method
    integer, intent(in) :: mx, my, field_idx
    type(scene_pack_t) :: src, dst
    type(status_t) :: st
    character(len=16) :: how
    integer :: f, t, nuse
    real(sp), allocatable :: slab(:, :)

    how = normalize_method(method)
    if (len_trim(how) == 0) then
      write(error_unit, '(a)') 'regrid --method must be bilinear or conservative'
      stop 2, quiet=.true.
    end if
    if (mx < 2 .or. my < 2 .or. mx > 1024 .or. my > 1024) then
      write(error_unit, '(a)') 'regrid --shape must be WxH with each side in 2..1024'
      stop 2, quiet=.true.
    end if
    if (.not. is_safe_scene_dir(out_dir)) then
      write(error_unit, '(a)') 'regrid --out path is empty, too long, or not a safe directory'
      stop 2, quiet=.true.
    end if
    call scene_read(src, trim(path), st)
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
    write(output_unit, '(a)') &
         'regrid assumes a uniform global lat-lon grid from -90 to 90, longitude periodic'
    write(output_unit, '(a,a,a,i0,a,i0,a,i0,a,i0,a,a)') &
         'regrid ', trim(how), ' ', src%nx, 'x', src%ny, ' -> ', mx, 'x', my, &
         '  wrote ', trim(out_dir)
    call scene_destroy(src)
    call scene_destroy(dst)
  end subroutine run_regrid_cli

  subroutine run_clim_cli(path, mode, field_idx)
    character(len=*), intent(in) :: path, mode
    integer, intent(in) :: field_idx
    type(scene_pack_t) :: sc
    type(status_t) :: st
    character(len=16) :: how
    real(dp), allocatable :: series(:)
    real(sp), allocatable :: cube(:, :, :), anom(:, :, :)
    real(dp), allocatable :: slope(:, :), r2(:, :)
    real(dp) :: vmin, vmax, vmean, acc, rms
    integer :: i, j, t, n, nx, ny, nt

    how = ''
    if (trim(mode) == 'zonal') how = 'zonal'
    if (trim(mode) == 'meridional') how = 'meridional'
    if (trim(mode) == 'anomaly') how = 'anomaly'
    if (trim(mode) == 'trend') how = 'trend'
    if (len_trim(how) == 0) then
      write(error_unit, '(a)') 'clim mode must be zonal, meridional, anomaly, or trend'
      stop 2, quiet=.true.
    end if
    call scene_read(sc, trim(path), st)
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
      write(output_unit, '(a,a,a,es12.4,a,es12.4,a,es12.4)') &
           'clim zonal ', trim(sc%field_names(field_idx)), &
           ' min=', vmin, ' max=', vmax, ' mean=', vmean
    else if (how == 'meridional') then
      allocate(series(nx))
      call geolab_meridional_mean(sc%data(:, :, field_idx, 1), nx, ny, sc%nodata_value, series, st)
      if (.not. status_is_ok(st)) then
        call scene_destroy(sc); call fail_status(st)
      end if
      call series_summary(series, nx, sc%nodata_value, vmin, vmax, vmean)
      write(output_unit, '(a,a,a,es12.4,a,es12.4,a,es12.4)') &
           'clim meridional ', trim(sc%field_names(field_idx)), &
           ' min=', vmin, ' max=', vmax, ' mean=', vmean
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
      write(output_unit, '(a,a,a,es12.4,a,i0)') &
           'clim anomaly ', trim(sc%field_names(field_idx)), ' rms=', rms, ' n=', n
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
      write(output_unit, '(a,a,a,es12.4,a,es12.4)') &
           'clim trend ', trim(sc%field_names(field_idx)), &
           ' slope_mean=', vmean, ' r2_mean=', vmax
    end if
    call scene_destroy(sc)
  end subroutine run_clim_cli

  subroutine run_verify_cli(path_a, path_b, field_idx, do_regrid, method)
    character(len=*), intent(in) :: path_a, path_b, method
    integer, intent(in) :: field_idx
    logical, intent(in) :: do_regrid
    type(scene_pack_t) :: a, b
    type(status_t) :: st
    real(sp), allocatable :: rebinned(:, :)
    real(dp) :: acc, rmse, bias
    character(len=16) :: how
    integer :: fa, fb

    call scene_read(a, trim(path_a), st)
    if (.not. status_is_ok(st)) call fail_status(st)
    call scene_read(b, trim(path_b), st)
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
      if (trim(how) == 'bilinear') then
        call geolab_regrid_bilinear(b%data(:, :, fb, 1), b%nx, b%ny, &
             rebinned, a%nx, a%ny, b%nodata_value, st)
      else
        call geolab_regrid_conservative(b%data(:, :, fb, 1), b%nx, b%ny, &
             rebinned, a%nx, a%ny, b%nodata_value, st)
      end if
      if (.not. status_is_ok(st)) then
        call scene_destroy(a); call scene_destroy(b); call fail_status(st)
      end if
      write(output_unit, '(a,a)') &
           'verify resampled B onto A on a uniform lat-lon grid, method=', trim(how)
      call geolab_verify_scores(a%data(:, :, fa, 1), rebinned, a%nx, a%ny, &
           a%nodata_value, acc, rmse, bias, st)
    else
      call geolab_verify_scores(a%data(:, :, fa, 1), b%data(:, :, fb, 1), &
           a%nx, a%ny, a%nodata_value, acc, rmse, bias, st)
    end if
    if (.not. status_is_ok(st)) then
      call scene_destroy(a); call scene_destroy(b); call fail_status(st)
    end if
    write(output_unit, '(a,f8.4,a,es12.4,a,es12.4)') &
         'verify acc=', acc, ' rmse=', rmse, ' bias=', bias
    call scene_destroy(a)
    call scene_destroy(b)
  end subroutine run_verify_cli

  subroutine run_ensemble_cli(paths, npath, out_dir, field_idx)
    character(len=*), intent(in) :: paths(:), out_dir
    integer, intent(in) :: npath, field_idx
    type(scene_pack_t) :: member, out
    type(status_t) :: st
    real(sp), allocatable :: stack(:, :, :), mean(:, :), spread(:, :)
    integer :: m, nx, ny
    real(sp) :: nod
    character(len=32) :: fname

    if (npath < 2 .or. npath > 8) then
      write(error_unit, '(a)') 'ensemble needs 2 to 8 scene-pack paths'
      stop 2, quiet=.true.
    end if
    if (.not. is_safe_scene_dir(out_dir)) then
      write(error_unit, '(a)') 'ensemble --out path is empty, too long, or not a safe directory'
      stop 2, quiet=.true.
    end if
    call scene_read(member, trim(paths(1)), st)
    if (.not. status_is_ok(st)) call fail_status(st)
    if (field_idx < 1 .or. field_idx > member%nfields) then
      call scene_destroy(member)
      write(error_unit, '(a)') 'ensemble --field is outside the first pack'
      stop 2, quiet=.true.
    end if
    nx = member%nx; ny = member%ny
    nod = member%nodata_value
    fname = member%field_names(field_idx)
    allocate(stack(nx, ny, npath), mean(nx, ny), spread(nx, ny))
    stack(:, :, 1) = member%data(:, :, field_idx, 1)
    call scene_destroy(member)
    do m = 2, npath
      call scene_read(member, trim(paths(m)), st)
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
    out%field_units(1) = '1'
    out%field_units(2) = '1'
    out%scene_id = 'ensemble'
    out%title = 'ensemble ' // trim(fname)
    out%source_desc = 'population mean and RMS spread'
    out%data(:, :, 1, 1) = mean
    out%data(:, :, 2, 1) = spread
    call ensure_dir(trim(out_dir))
    call scene_write(out, trim(out_dir), st)
    call scene_destroy(out)
    if (.not. status_is_ok(st)) call fail_status(st)
    write(output_unit, '(a,i0,a,a)') 'ensemble n=', npath, ' wrote ', trim(out_dir)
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
