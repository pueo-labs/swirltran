!> The documentation capture path keeps the original APNGs and writes two
!> matching GIFs, one for the README and one for a full-size view.
module swirltran_gallery
  use swirltran_kinds, only: i64, sp, dp
  use swirltran_status, only: status_t, status_is_ok, status_fail, STAT_INVALID_ARG
  use swirltran_gif, only: write_gif
  use swirltran_png, only: apng_writer_t, apng_begin, apng_add_field_frame, apng_finish
  use swirltran_palette, only: palette_lut_t, palette_init, quantize_level, THEME_AMBER, DISPLAY_OLED
  use swirltran_earth, only: earth_sim_t, earth_init, earth_step, earth_destroy, earth_render_rgb, &
       earth_trigger_disaster, earth_attach_atmosphere, earth_attach_hurdat, &
       EARTH_DIS_METEOR, EARTH_DIS_HURRICANE, EARTH_DIS_VOLCANO, EARTH_DIS_SOLAR, EARTH_DIS_TSUNAMI
  use swirltran_scene, only: scene_pack_t, scene_read, scene_destroy
  use swirltran_hurdat, only: hurdat_archive_t, hurdat_read_file, hurdat_find_storm, hurdat_destroy
  implicit none
  private
  public :: gallery_t, gallery_begin, gallery_add, gallery_finish, gallery_earth, trigger_all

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
    allocate(frames(320,200,count))
    call sample_fields(clip%values, frames)
    call write_gif(clip%stem // '-preview.gif', frames, lut%rgb, delay, st)
    if (.not.status_is_ok(st)) then
      deallocate(frames, clip%values)
      return
    end if
    deallocate(frames)
    allocate(frames(1024,640,count))
    call sample_fields(clip%values, frames)
    call write_gif(clip%stem // '.gif', frames, lut%rgb, delay, st)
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
    integer, allocatable :: rgb(:,:,:), cache(:)
    integer :: palette(3,0:255), x, y, t, c(3), h_idx
    character, allocatable :: full(:,:,:), small(:,:,:)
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
            sim%cam_lon_deg = -45.0_dp
            sim%cam_lat_deg = 22.0_dp
            sim%sun_lon_deg = -65.0_dp
            sim%auto_spin = .true.
          end if
        end if
        call scene_destroy(spk)
      end if
    end if
    call earth_palette(sim, lut, count, palette)
    allocate(full(w,h,count), small(w/3,h/3,count), rgb(3,w,h), cache(0:64**3-1))
    cache = -1
    do t=1,count
      call earth_step(sim)
      call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, w, h, 1.0_dp)
      do y=1,h
        do x=1,w
          full(x,y,t) = indexed(rgb(:,x,y), palette, cache)
        end do
      end do
      ! A 3x3 area average retains thin moving wind traces at preview size.
      do y=1,h/3
        do x=1,w/3
          c = (sum(sum(rgb(:,3*x-2:3*x,3*y-2:3*y),dim=3),dim=2)+4)/9
          small(x,y,t) = indexed(c, palette, cache)
        end do
      end do
    end do
    call earth_destroy(sim)
    call write_gif(stem // '-preview.gif', small, palette, 8, st)
    if (status_is_ok(st)) call write_gif(stem // '.gif', full, palette, 8, st)
  end subroutine gallery_earth

  ! Choose one palette for the entire orbit to prevent frame-to-frame flicker.
  ! Weight the farthest-color search by frequency, retaining rare highlights.
  subroutine earth_palette(initial, lut, count, palette)
    type(earth_sim_t), intent(in) :: initial
    type(palette_lut_t), intent(in) :: lut
    integer, intent(in) :: count
    integer, intent(out) :: palette(3,0:255)
    type(earth_sim_t) :: sim
    integer, parameter :: bins=32**3, nx=384, ny=240
    integer, allocatable :: rgb(:,:,:), hist(:), centers(:,:), distance(:)
    integer :: k, t, x, y, v(3), chosen
    real(sp), allocatable :: weight(:)
    allocate(rgb(3,nx,ny), hist(bins), centers(3,bins), distance(bins), weight(bins))
    hist = 0
    centers = 0
    sim = initial
    do t=1,count
      call earth_step(sim)
      if (mod(t-1,8) /= 0 .and. t /= count) cycle
      call earth_render_rgb(sim, lut, DISPLAY_OLED, rgb, nx, ny, 1.0_dp)
      do y=1,ny
        do x=1,nx
          v = rgb(:,x,y)/8
          k = 1+v(1)+32*v(2)+1024*v(3)
          hist(k) = hist(k)+1
          centers(:,k) = centers(:,k)+rgb(:,x,y)
        end do
      end do
    end do
    call earth_destroy(sim)
    do k=1,bins
      centers(:,k) = (centers(:,k)+hist(k)/2)/max(1,hist(k))
    end do
    distance = 3*255**2+1
    weight = sqrt(real(hist,sp))
    palette(:,0) = 0
    do k=1,255
      distance = min(distance, (centers(1,:)-palette(1,k-1))**2 + &
           (centers(2,:)-palette(2,k-1))**2 + (centers(3,:)-palette(3,k-1))**2)
      chosen = maxloc(real(distance,sp)*weight,dim=1)
      palette(:,k) = centers(:,chosen)
    end do
  end subroutine earth_palette

  function indexed(rgb, palette, cache) result(pixel)
    integer, intent(in) :: rgb(3), palette(3,0:255)
    integer, intent(inout) :: cache(0:)
    character :: pixel
    integer :: key, c(3)
    c = rgb/4
    key = c(1)+64*c(2)+4096*c(3)
    if (cache(key) < 0) then
      c = 4*c+2
      cache(key) = minloc((palette(1,:)-c(1))**2 + (palette(2,:)-c(2))**2 + (palette(3,:)-c(3))**2,dim=1)-1
    end if
    pixel = char(cache(key))
  end function indexed
end module swirltran_gallery
