!> NOAA public-archive CLI commands (HURDAT2 tropical cyclones, NDBC ocean buoys,
!> and SWPC geomagnetic space weather) for app/.
module swirltran_noaa_cli
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_is_ok
  use swirltran_scene_display, only: scene_sanitize_ascii
  use swirltran_buoy, only: buoy_stats_t, buoy_analyze_file, buoy_write_report
  use swirltran_space, only: space_stats_t, space_analyze_file, space_write_report
  use swirltran_hurdat, only: hurdat_archive_t, hurdat_stats_t, hurdat_read_file, &
       hurdat_destroy, hurdat_find_storm, hurdat_analyze_storm, hurdat_write_catalog, &
       hurdat_write_report, hurdat_synthesize_frame, hurdat_overlay_track, &
       hurdat_export_scene_pack
  use swirltran_png, only: apng_writer_t, apng_begin, apng_add_field_frame, apng_finish
  use swirltran_gif, only: gif_writer_t, gif_begin, gif_add_field_frame, gif_finish
  use swirltran_cli_util, only: save_scene_png_with_opts
  implicit none
  private

  public :: run_buoy_cli, run_solar_cli, run_hurdat2_cli

contains

  subroutine run_buoy_cli(path, examples)
    character(len=*), intent(in) :: path, examples
    type(buoy_stats_t) :: bs
    type(status_t) :: bst

    call buoy_analyze_file(trim(path), bs, bst, examples)
    if (.not. status_is_ok(bst)) then
      write(error_unit, '(a)') trim(bst%message); stop 1, quiet=.true.
    end if
    call buoy_write_report(output_unit, trim(path), bs)
  end subroutine run_buoy_cli

  subroutine run_solar_cli(path, examples)
    character(len=*), intent(in) :: path, examples
    type(space_stats_t) :: ss
    type(status_t) :: sst

    call space_analyze_file(trim(path), ss, sst, examples)
    if (.not. status_is_ok(sst)) then
      write(error_unit, '(a)') trim(sst%message); stop 1, quiet=.true.
    end if
    call space_write_report(output_unit, trim(path), ss)
  end subroutine run_solar_cli

  subroutine run_hurdat2_cli(path, storm_q, export_pack, odir, w, h, tid, &
       display_prof, cinema_mode, cinema_w, cinema_h, cap_path, apng_out, gif_out, examples)
    character(len=*), intent(in) :: path, storm_q, odir, cap_path, apng_out, gif_out, examples
    logical, intent(in) :: export_pack, cinema_mode
    integer, intent(in) :: w, h, tid, display_prof, cinema_w, cinema_h
    type(hurdat_archive_t) :: arch
    type(hurdat_stats_t) :: hs
    type(apng_writer_t) :: aw
    type(gif_writer_t) :: gw
    type(status_t) :: hst, fst, gst
    real(sp), allocatable :: wkt(:, :), mslp(:, :), disp(:, :)
    real(dp) :: lon_min, lon_max, lat_min, lat_max, vmax_s, lat0, lon0
    integer :: idx, f, j, nt
    logical :: do_apng_hd, do_gif_hd

    call hurdat_read_file(trim(path), arch, hst, examples)
    if (.not. status_is_ok(hst)) then
      write(error_unit, '(a)') trim(hst%message); stop 1, quiet=.true.
    end if

    if (len_trim(storm_q) == 0) then
      call hurdat_write_catalog(output_unit, arch)
      call hurdat_destroy(arch)
      return
    end if

    idx = hurdat_find_storm(arch, trim(storm_q))
    if (idx <= 0) then
      call hurdat_destroy(arch)
      write(error_unit, '(a,a)') 'HURDAT2 storm not found: ', scene_sanitize_ascii(storm_q)
      stop 2, quiet=.true.
    end if

    call hurdat_write_report(output_unit, arch%storms(idx))
    call hurdat_analyze_storm(arch%storms(idx), hs)

    if (export_pack) then
      call hurdat_export_scene_pack(arch%storms(idx), trim(odir), w, h, trim(path), hst, examples)
      if (.not. status_is_ok(hst)) then
        call hurdat_destroy(arch)
        write(error_unit, '(a)') trim(hst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a,a,a)') 'exported HURDAT2 SWRLPK01 scene pack (', &
           trim(scene_sanitize_ascii(arch%storms(idx)%storm_id)), ') -> ', trim(odir)
    end if

    if (len_trim(cap_path) > 0) then
      allocate(wkt(w, h), mslp(w, h), disp(w, h))
      lat0 = arch%storms(idx)%pts(hs%peak_wind_idx)%lat
      lon0 = arch%storms(idx)%pts(hs%peak_wind_idx)%lon
      call hurdat_synthesize_frame(arch%storms(idx), hs%peak_wind_idx, w, h, &
           max(-179.5_dp, lon0 - 4.5_dp), min(179.5_dp, lon0 + 4.5_dp), &
           max(-89.0_dp, lat0 - 3.0_dp), min(89.0_dp, lat0 + 3.0_dp), wkt, mslp)
      vmax_s = max(64.0_dp, real(hs%peak_wind_kt, dp))
      do j = 1, h
        disp(:, h - j + 1) = max(0.0_sp, min(1.0_sp, wkt(:, j) / real(vmax_s, sp)))
      end do
      call save_scene_png_with_opts(trim(cap_path), disp, w, h, tid, &
           'NOAA HURDAT2 Tropical Cyclone', cinema_mode, cinema_w, cinema_h, display_prof, hst)
      deallocate(wkt, mslp, disp)
      if (.not. status_is_ok(hst)) then
        call hurdat_destroy(arch)
        write(error_unit, '(a)') trim(hst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved HURDAT2 Holland eyewall screenshot: ', trim(cap_path)
    end if

    do_apng_hd = (len_trim(apng_out) > 0)
    do_gif_hd  = (len_trim(gif_out) > 0)
    if (do_apng_hd .or. do_gif_hd) then
      nt = arch%storms(idx)%npts
      lon_min = max(-179.5_dp, hs%lon_min - 4.5_dp)
      lon_max = min( 179.5_dp, hs%lon_max + 4.5_dp)
      lat_min = max( -89.0_dp, hs%lat_min - 4.5_dp)
      lat_max = min(  89.0_dp, hs%lat_max + 4.5_dp)
      vmax_s = max(64.0_dp, real(hs%peak_wind_kt, dp))
      allocate(wkt(w, h), mslp(w, h), disp(w, h))
      hst = status_ok(); gst = status_ok()
      if (do_apng_hd) then
        call apng_begin(aw, trim(apng_out), w, h, 2, 6, hst)
        if (.not. status_is_ok(hst)) then
          deallocate(wkt, mslp, disp); call hurdat_destroy(arch)
          write(error_unit, '(a)') trim(hst%message); stop 1, quiet=.true.
        end if
      end if
      if (do_gif_hd) then
        call gif_begin(gw, trim(gif_out), w, h, 2, 6, tid, gst)
        if (.not. status_is_ok(gst)) then
          if (do_apng_hd) call apng_finish(aw, fst)
          deallocate(wkt, mslp, disp); call hurdat_destroy(arch)
          write(error_unit, '(a)') trim(gst%message); stop 1, quiet=.true.
        end if
      end if
      do f = 1, nt
        call hurdat_synthesize_frame(arch%storms(idx), f, w, h, &
             lon_min, lon_max, lat_min, lat_max, wkt, mslp)
        do j = 1, h
          disp(:, h - j + 1) = max(0.0_sp, min(1.0_sp, wkt(:, j) / real(vmax_s, sp)))
        end do
        call hurdat_overlay_track(arch%storms(idx), f, w, h, &
             lon_min, lon_max, lat_min, lat_max, disp)
        if (do_apng_hd) then
          call apng_add_field_frame(aw, disp, tid, hst, display_profile=display_prof)
          if (.not. status_is_ok(hst)) exit
        end if
        if (do_gif_hd) then
          call gif_add_field_frame(gw, disp, gst, display_profile=display_prof)
          if (.not. status_is_ok(gst)) exit
        end if
      end do
      if (do_apng_hd) call apng_finish(aw, fst)
      if (do_gif_hd) call gif_finish(gw, fst)
      deallocate(wkt, mslp, disp)
      if (do_apng_hd) then
        if (.not. status_is_ok(hst)) then
          call hurdat_destroy(arch); write(error_unit, '(a)') trim(hst%message); stop 1, quiet=.true.
        end if
        write(output_unit, '(a,i0,a,a)') 'saved HURDAT2 animated track PNG (', &
             aw%frame_count, ' frames): ', trim(apng_out)
      end if
      if (do_gif_hd) then
        if (.not. status_is_ok(gst)) then
          call hurdat_destroy(arch); write(error_unit, '(a)') trim(gst%message); stop 1, quiet=.true.
        end if
        write(output_unit, '(a,i0,a,a)') 'saved animated GIF (', gw%frame_count, ' frames): ', trim(gif_out)
      end if
    end if

    call hurdat_destroy(arch)
  end subroutine run_hurdat2_cli

end module swirltran_noaa_cli
