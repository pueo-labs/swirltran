!> Wave 9 verification tests for --scale presets and --art exhibit playlist.
program check_modes
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_modes, only: ART_NUM_ACTS, art_act_t, &
       scale_resolve_dims, art_get_act, art_fade_envelope
  implicit none

  integer :: failures, nx, ny, k
  type(status_t) :: st
  type(art_act_t) :: act
  real(sp) :: g_start, g_mid, g_end

  failures = 0

  ! 1. Visual scale presets.
  call scale_resolve_dims('small', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 80 .and. ny == 48, 'visual small -> 80x48')
  call scale_resolve_dims('medium', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 160 .and. ny == 96, 'visual medium -> 160x96')
  call scale_resolve_dims('large', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 240 .and. ny == 120, 'visual large -> 240x120')

  ! 2. Auto scale respects COLUMNS/LINES and guarantees even dimensions.
  call scale_resolve_dims('auto', .false., 135, 41, .true., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 134 .and. ny == 78 .and. mod(ny, 2) == 0, &
       'visual auto clamps odd terminal dimensions cleanly to even')
  call scale_resolve_dims('auto', .false., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 160 .and. ny == 96, 'visual auto fallback -> 160x96')

  ! 3. Benchmark scale presets.
  call scale_resolve_dims('small', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 160 .and. ny == 96, 'bench small -> 160x96')
  call scale_resolve_dims('medium', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 256 .and. ny == 256, 'bench medium -> 256x256')
  call scale_resolve_dims('large', .true., 0, 0, .false., nx, ny, st)
  call expect(status_is_ok(st) .and. nx == 512 .and. ny == 512, 'bench large -> 512x512')

  ! 4. Invalid scale rejected cleanly.
  call scale_resolve_dims('gigantic', .false., 0, 0, .false., nx, ny, st)
  call expect(.not. status_is_ok(st), 'invalid scale name rejected')

  ! 5. Art mode playlist metadata & wraparound.
  do k = 1, ART_NUM_ACTS + 2
    act = art_get_act(k)
    call expect(len_trim(act%label) > 0 .and. act%theme_id >= 1 .and. act%warmup_steps >= 10, &
         'art act has valid label, theme, and warmup')
  end do

  ! 6. Smooth phosphor fade envelope in [0, 1].
  g_start = art_fade_envelope(1, 60)
  g_mid   = art_fade_envelope(30, 60)
  g_end   = art_fade_envelope(60, 60)
  call expect(g_start > 0.0_sp .and. g_start < 1.0_sp, 'art fade-in starts smoothly')
  call expect(g_mid == 1.0_sp, 'art mid-act is full brightness')
  call expect(g_end == 0.0_sp, 'art fade-out returns cleanly to black')

  if (failures == 0) then
    write(output_unit, '(a)') 'check_modes: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_modes: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_modes
