!> Recreate the plate in docs/night-watch.md from a single frozen field.
!> Run in a directory without ring-watch.png. Existing files are preserved.
program ring_watch
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_3d, only: fluid3d_sim_t, fluid3d_init, fluid3d_init_vortex_rings, &
       fluid3d_step, fluid3d_render_rgb, fluid3d_destroy, FLUID3D_BC_PERIODIC, FLUID3D_MAX_LIFT
  use swirltran_palette, only: palette_lut_t, palette_init, THEME_ICE, DISPLAY_OLED
  use swirltran_png, only: apng_writer_t, apng_begin, apng_add_rgb_frame, apng_finish
  implicit none
  integer, parameter :: n = 28, w = 384, h = 384, border = 64, frames = 64
  real(sp), parameter :: tau = 2.0_sp * acos(-1.0_sp)
  type(fluid3d_sim_t) :: rings
  type(palette_lut_t) :: ice
  type(apng_writer_t) :: film
  type(status_t) :: st
  integer, allocatable :: rgb(:,:,:)
  integer :: j
  real(sp) :: lift

  call palette_init(ice, THEME_ICE, st)
  call check(st)
  call fluid3d_init(rings, n, n, n, 0.62_dp, FLUID3D_BC_PERIODIC, st)
  call check(st)
  call fluid3d_init_vortex_rings(rings, 280_i64)
  do j = 1, 14
    call fluid3d_step(rings)
  end do

  ! Keep the gap between the rims free of wireframe lines. Only the
  ! virtual eye moves during the four-second loop.
  rings%show_box = .false.
  allocate(rgb(3,w,h))
  call apng_begin(film, 'ring-watch.png', w-2*border, h-2*border, 1, 16, st, pad=0, new_file=.true.)
  call check(st)
  do j = 0, frames - 1
    lift = FLUID3D_MAX_LIFT * sin(tau * real(j,sp) / real(frames,sp))
    call fluid3d_render_rgb(rings, ice, DISPLAY_OLED, rgb, w, h, lift)
    call apng_add_rgb_frame(film, rgb(:,border+1:w-border,border+1:h-border), st)
    call check(st)
  end do
  call apng_finish(film, st)
  call check(st)
  call fluid3d_destroy(rings)
  write(output_unit, '(a)') 'Wrote ring-watch.png (64 views of step 14)'

contains

  subroutine check(result)
    type(status_t), intent(in) :: result
    if (.not. status_is_ok(result)) then
      write(error_unit, '(a)') trim(result%message)
      stop 1, quiet=.true.
    end if
  end subroutine check
end program ring_watch
