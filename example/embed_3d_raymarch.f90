!> Runnable external-user example showing how any 3D Fortran 2018 solver can
!> pass its own 3D scalar volume into swirltran's pure-Fortran Beer-Lambert
!> volumetric raymarcher and write a 24-bit OKLab PNG with zero C/OpenGL/VTK.
!>
!> Run with:
!>   fpm run --profile release --example embed_3d_raymarch
program embed_3d_raymarch
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use swirltran_kinds, only: sp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: palette_lut_t, palette_init, THEME_AMBER, DISPLAY_OLED
  use swirltran_3d, only: fluid3d_sim_t, fluid3d_render_rgb, fluid3d_set_cutaway
  use swirltran_png, only: write_rgb_png
  implicit none

  integer, parameter :: N = 48, W_PX = 480, H_PX = 360
  type(fluid3d_sim_t) :: vol
  type(palette_lut_t) :: lut
  type(status_t) :: st
  integer, allocatable :: rgb(:, :, :)
  real(sp) :: x, y, z, r_xy, d1, d2, g1, g2
  integer :: i, j, k

  ! 1. Wrap an external 3D array directly in fluid3d_sim_t (no LBM allocation needed).
  vol%nx = N; vol%ny = N; vol%nz = N
  vol%cam_yaw = 0.68_sp; vol%cam_pitch = 0.36_sp; vol%cam_dist = 3.25_sp
  vol%show_box = .true.
  allocate(vol%vis(N, N, N), vol%dye(N, N, N), vol%dye2(N, N, N), rgb(3, W_PX, H_PX))

  ! 2. Populate two orthogonal interlocking 3D vortex rings (Hopf-linked tori).
  do k = 1, N
    z = 2.0_sp * (real(k, sp) - 0.5_sp) / real(N, sp) - 1.0_sp
    do j = 1, N
      y = 2.0_sp * (real(j, sp) - 0.5_sp) / real(N, sp) - 1.0_sp
      do i = 1, N
        x = 2.0_sp * (real(i, sp) - 0.5_sp) / real(N, sp) - 1.0_sp
        r_xy = sqrt((x + 0.18_sp)**2 + y * y)
        d1 = (r_xy - 0.48_sp)**2 + z * z
        g1 = exp(-d1 / (0.14_sp * 0.14_sp))
        r_xy = sqrt((x - 0.18_sp)**2 + z * z)
        d2 = (r_xy - 0.48_sp)**2 + y * y
        g2 = exp(-d2 / (0.14_sp * 0.14_sp))
        vol%dye(i, j, k)  = g1
        vol%dye2(i, j, k) = g2
        vol%vis(i, j, k)  = min(1.0_sp, max(g1, g2) + 0.35_sp * g1 * g2)
      end do
    end do
  end do

  ! 3. Raymarch with OKLab optics + Blinn-Phong normals and save a 24-bit PNG.
  call palette_init(lut, THEME_AMBER, st)
  if (.not. status_is_ok(st)) then
    write(error_unit, '(a)') trim(st%message); error stop 1
  end if
  call fluid3d_set_cutaway(vol, 0, 0.0_sp)
  call fluid3d_render_rgb(vol, lut, DISPLAY_OLED, rgb, W_PX, H_PX)
  call write_rgb_png('embed_3d_raymarch.png', rgb, W_PX, H_PX, st)
  if (.not. status_is_ok(st)) then
    write(error_unit, '(a)') trim(st%message); error stop 1
  end if

  deallocate(vol%vis, vol%dye, vol%dye2, rgb)
  write(output_unit, '(a)') 'embed_3d_raymarch: wrote embed_3d_raymarch.png (480x360)'
end program embed_3d_raymarch
