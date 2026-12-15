!> Verification suite for the pure-Fortran thermal two-phase Lava Lamp solver.
program check_lava
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: DISPLAY_OLED, DISPLAY_CRT, DISPLAY_LCD
  use swirltran_lava, only: lava_sim_t, lava_diag_t, lava_init, lava_destroy, &
       lava_step, lava_stir, lava_pulse_heat, lava_diagnostics, lava_display_field, &
       lava_render_rgb, lava_checksum
  implicit none

  type(lava_sim_t) :: sim, sim2
  type(lava_diag_t) :: dg
  type(status_t) :: st
  real(sp), allocatable :: disp(:, :)
  integer :: failures, k
  integer(i64) :: ck0, ck1, ck2

  failures = 0

  call lava_init(sim, 64, 48, 2026_i64, st)
  call expect(status_is_ok(st), 'lava_init 64x48 succeeds')
  ck0 = lava_checksum(sim)

  call lava_pulse_heat(sim)
  call lava_stir(sim, 0.5_sp, 0.4_sp, 0.6_sp)
  do k = 1, 25
    call lava_step(sim, st)
    if (.not. status_is_ok(st)) exit
  end do
  call expect(status_is_ok(st), '25 Cahn-Hilliard + Boussinesq lava steps succeed')

  call lava_diagnostics(sim, dg)
  ck1 = lava_checksum(sim)
  call expect(all(ieee_is_finite(sim%grid%dye)) .and. all(ieee_is_finite(sim%temp)), &
       'wax phase and temperature stay finite')
  call expect(dg%ke > 0.0_dp .and. dg%div_sf < 1.0e-4_dp, &
       'buoyant convection develops with incompressible projection')
  call expect(dg%wax_mass > 10.0_dp .and. abs(dg%mass_drift) < 0.15_dp, &
       'wax phase mass remains bounded and well-conserved')
  call expect(ck1 /= ck0, 'wax blobs evolve dynamically')

  allocate(disp(64, 48))
  call lava_display_field(sim, disp)
  call expect(minval(disp) >= 0.0_sp .and. maxval(disp) <= 1.0_sp .and. maxval(disp) > 0.65_sp, &
       'lava_display_field stays in [0, 1] with luminous wax cores')
  block
    integer, allocatable :: rgb(:, :, :)
    allocate(rgb(3, 96, 72))
    call lava_render_rgb(sim, DISPLAY_OLED, rgb, 96, 72)
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255 .and. maxval(rgb) > 180, &
         'lava_render_rgb OLED produces luminous blackbody wax blobs')
    call expect(rgb(1, 1, 1) < 20 .and. rgb(2, 1, 1) < 20 .and. rgb(3, 1, 1) < 25, &
         'lava_render_rgb keeps obsidian exterior outside glass vessel dark')
    call expect(any(rgb(1, :, :) > rgb(3, :, :) + 80), &
         'lava_render_rgb distinguishes warm crimson-gold wax from midnight-violet fluid')
    call lava_render_rgb(sim, DISPLAY_CRT, rgb, 96, 72)
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255, 'lava_render_rgb CRT bounded')
    call lava_render_rgb(sim, DISPLAY_LCD, rgb, 96, 72)
    call expect(minval(rgb) >= 0 .and. maxval(rgb) <= 255, 'lava_render_rgb LCD bounded')
    deallocate(rgb)
  end block
  deallocate(disp)
  call lava_destroy(sim)

  ! Determinism check: identical seed + sequence reproduces bit-exact checksum.
  call lava_init(sim2, 64, 48, 2026_i64, st)
  call lava_pulse_heat(sim2)
  call lava_stir(sim2, 0.5_sp, 0.4_sp, 0.6_sp)
  do k = 1, 25
    call lava_step(sim2, st)
    if (.not. status_is_ok(st)) exit
  end do
  ck2 = lava_checksum(sim2)
  call expect(status_is_ok(st) .and. ck2 == ck1, &
       'direct-Laplacian Cahn-Hilliard lava solver is bit-exact deterministic')
  call lava_destroy(sim2)

  ! Reject invalid grid dimensions cleanly.
  call lava_init(sim, 4, 4, 1_i64, st)
  call expect(.not. status_is_ok(st), 'lava_init rejects undersized grid')

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_lava: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a,es9.2,a,es9.2,a,f6.3)') 'check_lava: all passed (ke=', dg%ke, &
       ' div_sf=', dg%div_sf, ' mean_T=', dg%mean_temp, ')'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_lava
