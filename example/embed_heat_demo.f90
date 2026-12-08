!> Runnable external-user example showing how any Fortran 2018 solver can embed
!> swirltran as a zero-dependency fpm library for OKLab PNG, APNG, and live terminal
!> visualization in just a few lines of standard Fortran.
!>
!> Run with:
!>   fpm run --profile release --example embed_heat_demo
program embed_heat_demo
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit, real64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_viz, only: swirl_movie_t, swirl_save_png, &
       swirl_movie_open, swirl_movie_frame, swirl_movie_close
  use swirltran_live, only: swirl_live_t, swirl_live_open, swirl_live_draw, &
       swirl_live_close
  implicit none

  integer, parameter :: NX = 64, NY = 40, NSTEPS = 60
  real(real64) :: u(NX, NY), unew(NX, NY), x, y, t_sim, dx, dt, alpha
  type(swirl_movie_t) :: mov
  type(swirl_live_t) :: view
  type(status_t) :: st
  character(len=64) :: hud
  integer :: i, j, step

  dx = 1.0_real64 / real(NY, real64)
  alpha = 0.04_real64
  dt = 0.20_real64 * dx * dx / alpha
  u = 0.0_real64; unew = 0.0_real64

  ! 1. Open live terminal monitor (auto-falls back to zero-ESC plain mode in batch logs)
  call swirl_live_open(view, NX, NY, st, theme='thermal', display='crt', &
       vmin=-1.0_real64, vmax=1.0_real64)
  if (.not. status_is_ok(st)) then
    write(error_unit, '(a)') trim(st%message); error stop 1
  end if

  ! 2. Open zero-dependency Animated PNG recorder directly from Fortran
  call swirl_movie_open(mov, 'embed_heat_anim.png', NX, NY, st, theme='thermal', &
       scale=2, fps=12, vmin=-1.0_real64, vmax=1.0_real64)
  if (.not. status_is_ok(st)) then
    call swirl_live_close(view); write(error_unit, '(a)') trim(st%message); error stop 1
  end if

  ! 3. Solve 2D heat equation with an oscillating dipole heat source
  do step = 1, NSTEPS
    t_sim = real(step, real64) * dt
    do j = 2, NY - 1
      y = real(j, real64) / real(NY, real64)
      do i = 2, NX - 1
        x = real(i, real64) / real(NX, real64)
        unew(i, j) = u(i, j) + alpha * dt / (dx * dx) * &
             (u(i + 1, j) + u(i - 1, j) + u(i, j + 1) + u(i, j - 1) - 4.0_real64 * u(i, j))
        if ((x - 0.35_real64)**2 + (y - 0.50_real64)**2 < 0.008_real64) then
          unew(i, j) = sin(2.5_real64 * real(step, real64) / 10.0_real64)
        else if ((x - 0.65_real64)**2 + (y - 0.50_real64)**2 < 0.008_real64) then
          unew(i, j) = -sin(2.5_real64 * real(step, real64) / 10.0_real64)
        end if
      end do
    end do
    u = unew

    if (mod(step, 5) == 0) then
      write(hud, '(a,i0,a,f6.3)') ' 2D heat dipole step=', step, ' t=', t_sim
      call swirl_live_draw(view, u, st, hud=trim(hud))
      if (.not. status_is_ok(st)) exit
      call swirl_movie_frame(mov, u, st)
      if (.not. status_is_ok(st)) exit
    end if
  end do

  call swirl_live_close(view)
  if (.not. status_is_ok(st)) then
    call swirl_movie_close(mov, st)
    write(error_unit, '(a)') trim(st%message); error stop 1
  end if
  call swirl_movie_close(mov, st)
  if (.not. status_is_ok(st)) then
    write(error_unit, '(a)') trim(st%message); error stop 1
  end if
  call swirl_save_png('embed_heat_final.png', u, st, theme='thermal', scale=3, &
       vmin=-1.0_real64, vmax=1.0_real64, display='crt')
  if (.not. status_is_ok(st)) then
    write(error_unit, '(a)') trim(st%message); error stop 1
  end if
  write(output_unit, '(a)') 'embed_heat_demo: wrote embed_heat_final.png and embed_heat_anim.png'
end program embed_heat_demo
