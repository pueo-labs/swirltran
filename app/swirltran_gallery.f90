!> The documentation capture path keeps the original APNGs and writes two
!> matching GIFs, one for the README and one for a full-size view.
module swirltran_gallery
  use swirltran_kinds, only: i64, sp, dp
  use swirltran_status, only: status_t, status_is_ok, status_fail, STAT_INVALID_ARG
  use swirltran_gif, only: write_gif, write_rgb_gif_pair
  use swirltran_png, only: apng_writer_t, apng_begin, apng_add_field_frame, apng_finish
  use swirltran_palette, only: palette_lut_t, palette_init, quantize_level, &
       THEME_AMBER, THEME_THERMAL, DISPLAY_OLED
  use swirltran_earth, only: earth_sim_t, earth_init, earth_step, earth_destroy, earth_render_rgb, &
       earth_trigger_disaster, earth_attach_atmosphere, earth_attach_hurdat, &
       earth_enable_prognostic, EARTH_LAYER_TEMP, &
       EARTH_DIS_METEOR, EARTH_DIS_HURRICANE, EARTH_DIS_VOLCANO, EARTH_DIS_SOLAR, EARTH_DIS_TSUNAMI
  use swirltran_mhd3d, only: mhd3d_t, mhd3d_init, mhd3d_destroy, mhd3d_init_blast, &
       mhd3d_step, mhd3d_suggest_dt, mhd3d_render_rgb
  use swirltran_euler3d, only: euler3d_sim_t, euler3d_init, euler3d_destroy, euler3d_init_preset, &
       euler3d_step, euler3d_render_rgb, EULER3D_BC_OUTFLOW, EULER3D_PRESET_BLAST
  use swirltran_scene, only: scene_pack_t, scene_read, scene_destroy
  use swirltran_hurdat, only: hurdat_archive_t, hurdat_read_file, hurdat_find_storm, hurdat_destroy
  implicit none
  private
  public :: gallery_t, gallery_begin, gallery_add, gallery_finish, gallery_earth, &
       gallery_baroclinic, gallery_mhd3d, gallery_euler3d, trigger_all

  type :: gallery_t
    type(apng_writer_t) :: png
    character(len=:), allocatable :: stem
    real(sp), allocatable :: values(:,:,:)
    integer :: theme = 0
  end type

contains
  subroutine gallery_begin(clip, name, nx, ny, fps, count, st)
    type(gallery_t), intent(out) :: clip
    character(len=*), intent(in) :: name
    integer, intent(in) :: nx, ny, fps, count
    type(status_t), intent(out) :: st
    if (nx < 1 .or. ny < 1 .or. fps < 1 .or. count < 1) then
      st = status_fail(STAT_INVALID_ARG, 'Invalid gallery dimensions or frame rate')
      return
    end if
    clip%stem = 'docs/media/swirltran-' // name
    allocate(clip%values(nx,ny,count))
    call apng_begin(clip%png, clip%stem // '-anim.png', nx, ny, 1, fps, st)
    if (.not. status_is_ok(st)) deallocate(clip%values)
  end subroutine gallery_begin

  subroutine gallery_add(clip, field, theme, st)
    type(gallery_t), intent(inout) :: clip
    real(sp), intent(in) :: field(:,:)
    integer, intent(in) :: theme
    type(status_t), intent(out) :: st
    if (clip%png%frame_count >= size(clip%values,3) .or. (clip%theme /= 0 .and. clip%theme /= theme)) then
      st = status_fail(STAT_INVALID_ARG, 'Inconsistent gallery animation')
      return
    end if
    clip%theme = theme
    clip%values(:,:,clip%png%frame_count+1) = field
    call apng_add_field_frame(clip%png, field, theme, st)
  end subroutine gallery_add

  subroutine gallery_finish(clip, st)
    type(gallery_t), intent(inout) :: clip
    type(status_t), intent(out) :: st
    type(palette_lut_t) :: lut
    integer :: count, delay
    character, allocatable :: frames(:,:,:)
    count = clip%png%frame_count
    delay = max(1, 100 / max(1, clip%png%fps))
    call apng_finish(clip%png, st)
    if (.not.status_is_ok(st)) then
      if (allocated(clip%values)) deallocate(clip%values)
      return
    end if
    if (.not. allocated(clip%values) .or. count /= size(clip%values,3)) then
      if (allocated(clip%values)) deallocate(clip%values)
      st = status_fail(STAT_INVALID_ARG, 'Incomplete gallery animation')
      return
    end if
    call palette_init(lut, clip%theme, st)
    if (.not.status_is_ok(st)) then
      deallocate(clip%values)
      return
    end if
    allocate(frames(512,320,count))
    call sample_fields(clip%values, frames)
    call write_gif(clip%stem // '-preview.gif', frames, lut%rgb, delay, st, delta=.true.)
    if (.not.status_is_ok(st)) then
      deallocate(frames, clip%values)
      return
    end if
    deallocate(frames)
    allocate(frames(1024,640,count))
    call sample_fields(clip%values, frames)
    call write_gif(clip%stem // '.gif', frames, lut%rgb, delay, st, delta=.true.)
    deallocate(frames, clip%values)
  end subroutine gallery_finish

  ! Interpolate scalar samples at pixel centers before mapping through OKLab.
  subroutine sample_fields(q, frames)
    real(sp), intent(in) :: q(:,:,:)
    character, intent(out) :: frames(:,:,:)
    integer :: x, y, t, i, j, i1, j1, nx, ny
    real(sp) :: fx, fy, a, b
    nx = size(q,1)
    ny = size(q,2)
    do y=1,size(frames,2)
      fy = min(real(ny,sp), max(1.0_sp, (y-0.5_sp)*ny/size(frames,2)+0.5_sp))
      j = max(1, min(ny-1, int(fy)))
      j1 = min(ny, j+1)
      fy = max(0.0_sp, min(1.0_sp, fy-j))
      do x=1,size(frames,1)
        fx = min(real(nx,sp), max(1.0_sp, (x-0.5_sp)*nx/size(frames,1)+0.5_sp))
        i = max(1, min(nx-1, int(fx)))
        i1 = min(nx, i+1)
        fx = max(0.0_sp, min(1.0_sp, fx-i))
        do t=1,size(frames,3)
          a = (1-fx)*q(i,j,t) + fx*q(i1,j,t)
          b = (1-fx)*q(i,j1,t) + fx*q(i1,j1,t)
          frames(x,y,t) = char(quantize_level((1-fy)*a+fy*b))
        end do
      end do
    end do
  end subroutine sample_fields

  subroutine trigger_all(sim)
    type(earth_sim_t), intent(inout) :: sim
    call earth_trigger_disaster(sim, EARTH_DIS_METEOR, -44.0_dp, 26.0_dp)
    call earth_trigger_disaster(sim, EARTH_DIS_HURRICANE, -66.0_dp, 22.0_dp)
    call earth_trigger_disaster(sim, EARTH_DIS_VOLCANO, -18.0_dp, 64.0_dp)
    call earth_trigger_disaster(sim, EARTH_DIS_SOLAR, -40.0_dp, 62.0_dp)
    call earth_trigger_disaster(sim, EARTH_DIS_TSUNAMI, -30.0_dp, -12.0_dp)
  end subroutine trigger_all

  subroutine gallery_earth(disasters, st)
    logical, intent(in) :: disasters
    type(status_t), intent(out) :: st
    type(earth_sim_t) :: sim
    type(palette_lut_t) :: lut
    type(scene_pack_t) :: spk
    type(hurdat_archive_t) :: harc
    type(status_t) :: lst
    integer, parameter :: w=1152, h=720, count=48
    integer, allocatable :: rgb_seq(:,:,:,:)
    integer :: t, h_idx
    character(len=:), allocatable :: stem

    stem = 'docs/media/swirltran-earth-globe'
    call palette_init(lut, THEME_AMBER, st)
    if (.not.status_is_ok(st)) return
    call earth_init(sim, 240, 120, 2026_i64, st)
    if (.not.status_is_ok(st)) return
    if (disasters) then
      stem = 'docs/media/swirltran-earth-disasters'
      ! Showcase ONE accurate real-world disaster: NOAA NHC HURDAT2 Hurricane Katrina (2005).
      call hurdat_read_file('scenarios/hurdat2_legends.txt', harc, lst)
      if (status_is_ok(lst)) then
        h_idx = hurdat_find_storm(harc, 'KATRINA')
        if (h_idx > 0) then
          call earth_attach_hurdat(sim, harc%storms(h_idx), lst, start_idx=4, step_rate=0.58_dp)
        end if
        call hurdat_destroy(harc)
      end if
      if (.not. sim%has_hurdat) then
        call earth_trigger_disaster(sim, EARTH_DIS_HURRICANE, -86.0_dp, 26.0_dp)
        sim%cam_lon_deg = -84.0_dp; sim%cam_lat_deg = 25.0_dp; sim%auto_spin = .false.
      end if
    else
      ! Showcase real Open-Meteo global atmosphere (wind, clouds, 2m temperature).
      call scene_read(spk, 'scenarios/global_weather_sample', lst)
      if (status_is_ok(lst)) then
        if (spk%nfields >= 4) then
          call earth_attach_atmosphere(sim, spk%data(:, :, 1, 1), spk%data(:, :, 2, 1), &
               spk%data(:, :, 3, 1), spk%data(:, :, 4, 1), 'Open-Meteo Global', lst, &
               nodata=spk%nodata_value, south_to_north=.true.)
          if (status_is_ok(lst)) then
            sim%cam_lon_deg = -18.0_dp
            sim%cam_lat_deg = 18.0_dp
            sim%sun_lon_deg = -25.0_dp
            sim%auto_spin = .true.
          end if
        end if
        call scene_destroy(spk)
      end if
      do t = 1, 6
        call earth_step(sim)
      end do
    end if
    allocate(rgb_seq(3, w, h, count))
    do t = 1, count
      call earth_step(sim)
      call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb_seq(:, :, :, t), w, h, 1.0_dp)
    end do
    call earth_destroy(sim)
    call write_rgb_gif_pair(stem // '-preview.gif', stem // '.gif', rgb_seq, w, h, count, 8, st, preview_div=2)
    deallocate(rgb_seq)
  end subroutine gallery_earth

  !> Capture rotating 2-layer prognostic baroclinic Earth cyclogenesis animated GIF pair.
  subroutine gallery_baroclinic(st)
    type(status_t), intent(out) :: st
    type(earth_sim_t) :: sim
    type(palette_lut_t) :: lut
    integer, parameter :: w = 1152, h = 720, count = 32
    integer, allocatable :: rgb_seq(:, :, :, :)
    integer :: t

    call palette_init(lut, THEME_AMBER, st)
    if (.not. status_is_ok(st)) return
    call earth_init(sim, 240, 120, 2026_i64, st)
    if (.not. status_is_ok(st)) return
    call earth_enable_prognostic(sim, 'baroclinic', st, pre_days=14.0_dp)
    if (.not. status_is_ok(st)) then
      call earth_destroy(sim); return
    end if
    sim%layer = EARTH_LAYER_TEMP
    sim%cam_lon_deg = -35.0_dp
    sim%cam_lat_deg = 30.0_dp
    sim%sun_lon_deg = -45.0_dp
    sim%auto_spin = .true.
    do t = 1, 6
      call earth_step(sim)
    end do

    allocate(rgb_seq(3, w, h, count))
    do t = 1, count
      call earth_step(sim)
      call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb_seq(:, :, :, t), w, h, 1.0_dp)
    end do
    call earth_destroy(sim)
    call write_rgb_gif_pair('docs/media/swirltran-earth-baroclinic-preview.gif', &
         'docs/media/swirltran-earth-baroclinic.gif', rgb_seq, w, h, count, 9, st, preview_div=2)
    deallocate(rgb_seq)
  end subroutine gallery_baroclinic

  !> Capture expanding & rotating 2nd-order MUSCL-CT 3D MHD spherical blast animated GIF pair.
  subroutine gallery_mhd3d(st)
    type(status_t), intent(out) :: st
    type(mhd3d_t) :: sim
    integer, parameter :: n3d = 36, w = 1024, h = 640, count = 28
    integer, allocatable :: rgb_seq(:, :, :, :)
    integer :: t
    real(dp) :: dt_u, yaw_d

    call mhd3d_init(sim, n3d, n3d, n3d, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    if (.not. status_is_ok(st)) return
    call mhd3d_init_blast(sim)
    ! Advance 10 warm-up steps so the magnetic shock shell is already vivid on frame 1.
    do t = 1, 10
      dt_u = mhd3d_suggest_dt(sim, 0.32_dp)
      call mhd3d_step(sim, dt_u, .true.)
    end do

    allocate(rgb_seq(3, w, h, count))
    do t = 1, count
      dt_u = mhd3d_suggest_dt(sim, 0.32_dp)
      call mhd3d_step(sim, dt_u, .true.)
      call mhd3d_step(sim, dt_u, .true.)
      call mhd3d_step(sim, dt_u, .true.)
      yaw_d = 22.0_dp + real(t - 1, dp) * (72.0_dp / real(count, dp))
      call mhd3d_render_rgb(sim, rgb_seq(:, :, :, t), w, h, yaw_deg=yaw_d, pitch_deg=24.0_dp, zoom_in=1.78_dp, cutaway_in=.true.)
    end do
    call mhd3d_destroy(sim)
    call write_rgb_gif_pair('docs/media/swirltran-mhd3d-preview.gif', &
         'docs/media/swirltran-mhd3d.gif', rgb_seq, w, h, count, 9, st, preview_div=2)
    deallocate(rgb_seq)
  end subroutine gallery_mhd3d

  !> Capture expanding & rotating 3D Compressible Euler Sedov-Taylor blast animated GIF pair.
  subroutine gallery_euler3d(st)
    type(status_t), intent(out) :: st
    type(euler3d_sim_t) :: sim
    type(palette_lut_t) :: lut
    integer, parameter :: n3d = 32, w = 1024, h = 640, count = 28
    integer, allocatable :: rgb_seq(:, :, :, :)
    integer :: t

    call palette_init(lut, THEME_THERMAL, st)
    if (.not. status_is_ok(st)) return
    call euler3d_init(sim, n3d, n3d, n3d, 1.0_dp, 1.0_dp, 1.0_dp, 1.4_dp, &
         EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, st)
    if (.not. status_is_ok(st)) return
    call euler3d_init_preset(sim, EULER3D_PRESET_BLAST)
    sim%cut_axis = 1; sim%cut_pos = 0.0_sp; sim%show_box = .true.
    sim%cam_dist = 3.25_sp
    do t = 1, 5
      call euler3d_step(sim, 0.0055_dp)
    end do

    allocate(rgb_seq(3, w, h, count))
    do t = 1, count
      call euler3d_step(sim, 0.0055_dp)
      sim%cam_yaw = -0.35_sp + real(t - 1, sp) * (1.20_sp / real(count, sp))
      sim%cam_pitch = 0.36_sp
      call euler3d_render_rgb(sim, lut, DISPLAY_OLED, rgb_seq(:, :, :, t), w, h)
    end do
    call euler3d_destroy(sim)
    call write_rgb_gif_pair('docs/media/swirltran-euler3d-preview.gif', &
         'docs/media/swirltran-euler3d.gif', rgb_seq, w, h, count, 9, st, preview_div=2)
    deallocate(rgb_seq)
  end subroutine gallery_euler3d
end module swirltran_gallery
