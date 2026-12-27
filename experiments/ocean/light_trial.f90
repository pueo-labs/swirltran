!> Same-clock headless ocean comparison. Compile with either revision of the ocean module.
program light_trial
  use swirltran_kinds, only: dp, i64
  use swirltran_ocean, only: ocean_sim_t, ocean_init, ocean_render_rgb, &
       OCEAN_SEA_CALM, OCEAN_SEA_STORM, OCEAN_LIGHT_GOLDEN, OCEAN_LIGHT_NOON, OCEAN_LIGHT_DUSK
  use swirltran_palette, only: DISPLAY_OLED
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_png, only: write_rgb_png
  implicit none

  integer, parameter :: w = 160, h = 90, frames = 150
  integer, parameter :: lights(4) = [OCEAN_LIGHT_GOLDEN, OCEAN_LIGHT_NOON, OCEAN_LIGHT_DUSK, OCEAN_LIGHT_GOLDEN]
  integer, parameter :: seas(4) = [OCEAN_SEA_CALM, OCEAN_SEA_CALM, OCEAN_SEA_CALM, OCEAN_SEA_STORM]
  integer, parameter :: steps(3) = [18, 24, 36]
  type(ocean_sim_t) :: sim
  type(status_t) :: st
  integer, allocatable :: rgb(:, :, :)
  integer(i64) :: t0, t1, rate
  integer :: scene, tier, frame, i, j, unit
  real(dp) :: times(frames), elapsed
  character(len=32) :: arg
  logical :: dump

  call get_command_argument(1, arg)
  dump = arg == '--frames'
  if (len_trim(arg) > 0 .and. .not. dump) error stop 'usage: light_trial [--frames]'
  call system_clock(count_rate=rate)
  if (rate <= 0_i64) error stop 'system clock unavailable'

  allocate(rgb(3, 640, 360))
  call ocean_init(sim, 2026_i64, OCEAN_SEA_CALM, OCEAN_LIGHT_GOLDEN)
  sim%sim_time_s = 289.0_dp
  call ocean_render_rgb(sim, DISPLAY_OLED, rgb, 640, 360, 36)
  call write_rgb_png('coast.png', rgb, 640, 360, st, new_file=.true.)
  if (.not. status_is_ok(st)) error stop 'cannot create coast.png'
  deallocate(rgb)

  allocate(rgb(3, w, h))
  if (dump) open(newunit=unit, file='frames.bin', access='stream', form='unformatted', status='new')
  write(*,'(a)') 'steps,scene,mean_ms,p95_ms'
  do tier = 1, size(steps)
    do scene = 1, size(lights)
      call ocean_init(sim, 2026_i64, seas(scene), lights(scene))
      do frame = 1, frames
        sim%sim_time_s = 282.0_dp + real(frame-1, dp) / 10.0_dp
        call system_clock(t0)
        call ocean_render_rgb(sim, DISPLAY_OLED, rgb, w, h, steps(tier))
        call system_clock(t1)
        elapsed = 1000.0_dp * real(t1-t0, dp) / real(rate, dp)
        if (dump) write(unit) rgb
        j = frame
        do while (j > 1)
          i = j - 1
          if (times(i) <= elapsed) exit
          times(j) = times(i)
          j = i
        end do
        times(j) = elapsed
      end do
      write(*,'(i0,a,i0,a,f0.3,a,f0.3)') steps(tier), ',', scene, ',', sum(times)/frames, ',', times(143)
    end do
  end do
  if (dump) close(unit)
end program light_trial
