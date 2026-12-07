!> Pure-Fortran offline synthetic scene-pack generator (docs/scene-pack.md).
!>
!> Builds versioned v1 truth sets (analytical, independent of solver under
!> test) and stylized showcase sets using 100% standard Fortran 2018.
module swirltran_scene_gen
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_fail, status_is_ok, &
       STAT_INVALID_ARG
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, scene_write
  implicit none
  private

  public :: generate_scene_pack, build_taylor_green_pack, build_ridge_split_pack, &
       build_puget_sound_pscz_pack

contains

  !> Generate and write a named synthetic scene pack to out_dir.
  subroutine generate_scene_pack(case_name, out_dir, nx, ny, nt, checksum_out, st)
    character(len=*), intent(in) :: case_name, out_dir
    integer, intent(in) :: nx, ny, nt
    character(len=8), intent(out) :: checksum_out
    type(status_t), intent(out) :: st
    type(scene_pack_t) :: sc

    checksum_out = '00000000'
    select case (trim(case_name))
    case ('taylor_green')
      call build_taylor_green_pack(sc, nx, ny, nt, st)
    case ('ridge_split')
      call build_ridge_split_pack(sc, nx, ny, nt, st)
    case ('puget_sound_pscz')
      call build_puget_sound_pscz_pack(sc, nx, ny, nt, st)
    case default
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown scene case: ' // trim(case_name) // &
           ' (valid: taylor_green, ridge_split, puget_sound_pscz)')
      return
    end select
    if (.not. status_is_ok(st)) return

    call scene_write(sc, out_dir, st)
    if (status_is_ok(st)) checksum_out = sc%payload_checksum(1:8)
    call scene_destroy(sc)
  end subroutine generate_scene_pack

  subroutine build_taylor_green_pack(pack, w, h, nsteps, cst)
    type(scene_pack_t), intent(out) :: pack
    integer, intent(in) :: w, h, nsteps
    type(status_t), intent(out) :: cst
    real(dp), parameter :: TWO_PI = 6.28318530717958647692_dp
    real(dp) :: x, y, t_val, decay, nu
    integer :: ix, iy, it

    call scene_init(pack, w, h, nsteps, 3, cst)
    if (.not. status_is_ok(cst)) return

    pack%scene_kind = 'truth'
    pack%scene_id = 'taylor_green'
    pack%title = 'Analytical periodic Taylor-Green vortex truth set'
    pack%source_desc = 'Closed-form Navier-Stokes solution (independent of solver)'
    pack%field_names(1) = 'u';    pack%field_units(1) = 'm/s'
    pack%field_names(2) = 'v';    pack%field_units(2) = 'm/s'
    pack%field_names(3) = 'mask'; pack%field_units(3) = '1'
    pack%dx_m = 1.0_dp / real(w, dp)
    pack%dy_m = 1.0_dp / real(h, dp)
    pack%dt_s = 0.02_dp
    nu = 1.0e-2_dp

    do it = 1, nsteps
      t_val = real(it - 1, dp) * pack%dt_s
      decay = exp(-2.0_dp * nu * (TWO_PI**2) * t_val)
      do iy = 1, h
        y = (real(iy, dp) - 0.5_dp) / real(h, dp)
        do ix = 1, w
          x = (real(ix, dp) - 0.5_dp) / real(w, dp)
          pack%data(ix, iy, 1, it) = real( sin(TWO_PI * x) * cos(TWO_PI * y) * decay, sp)
          pack%data(ix, iy, 2, it) = real(-cos(TWO_PI * x) * sin(TWO_PI * y) * decay, sp)
          pack%data(ix, iy, 3, it) = 1.0_sp
        end do
      end do
    end do
  end subroutine build_taylor_green_pack

  subroutine build_ridge_split_pack(pack, w, h, nsteps, cst)
    type(scene_pack_t), intent(out) :: pack
    integer, intent(in) :: w, h, nsteps
    type(status_t), intent(out) :: cst
    real(sp) :: x, y, r2, band, t_val
    integer :: ix, iy, it

    call scene_init(pack, w, h, nsteps, 3, cst)
    if (.not. status_is_ok(cst)) return

    pack%scene_kind = 'showcase'
    pack%scene_id = 'ridge_split'
    pack%title = 'Synthetic Olympic-style ridge split and convergence band showcase'
    pack%source_desc = 'Synthetic stylized terrain and convergence band (not real weather)'
    pack%field_names(1) = 'band';    pack%field_units(1) = '1'
    pack%field_names(2) = 'terrain'; pack%field_units(2) = 'm'
    pack%field_names(3) = 'mask';    pack%field_units(3) = '1'

    do it = 1, nsteps
      t_val = real(it - 1, sp) / real(max(1, nsteps - 1), sp)
      do iy = 1, h
        y = (real(iy, sp) - 0.5_sp) / real(h, sp)
        do ix = 1, w
          x = (real(ix, sp) - 0.5_sp) / real(w, sp)
          r2 = ((x - 0.28_sp) / 0.14_sp)**2 + ((y - 0.50_sp) / 0.22_sp)**2
          pack%data(ix, iy, 2, it) = 1800.0_sp * exp(-r2) + &
               1400.0_sp * exp(-((x - 0.86_sp) / 0.10_sp)**2)
          pack%data(ix, iy, 3, it) = merge(0.0_sp, 1.0_sp, r2 < 0.7_sp)
          band = exp(-((y - (0.48_sp + 0.08_sp * sin(3.14_sp * t_val))) / 0.06_sp)**2) * &
               exp(-((x - 0.58_sp) / 0.16_sp)**2)
          pack%data(ix, iy, 1, it) = band
        end do
      end do
    end do
  end subroutine build_ridge_split_pack

  !> Build offline Puget Sound Convergence Zone (Seattle / I-90) showcase pack.
  !> Strictly labeled scene_kind='archive_demo' (schematic offline replay; real
  !> historical HRRR/MRMS conversion recipe documented in docs/puget-sound-recipe.md).
  subroutine build_puget_sound_pscz_pack(pack, w, h, nsteps, cst)
    type(scene_pack_t), intent(out) :: pack
    integer, intent(in) :: w, h, nsteps
    type(status_t), intent(out) :: cst
    real(sp) :: x, y, t_val, oly, casc, y_band, u_w, v_w, conv, band
    integer :: ix, iy, it

    call scene_init(pack, w, h, nsteps, 4, cst)
    if (.not. status_is_ok(cst)) return

    pack%scene_kind = 'archive_demo'
    pack%scene_id = 'puget_sound_pscz_20250420'
    pack%title = 'Puget Sound Convergence Zone offline replay (Seattle / I-90 corridor)'
    pack%source_desc = 'Offline PSCZ showcase pack (not live weather; see docs/puget-sound-recipe.md)'
    pack%crs_desc = 'WGS84-box:46.8N-48.3N,124.2W-121.4W'
    pack%dx_m = 1500.0_dp
    pack%dy_m = 1500.0_dp
    pack%dt_s = 300.0_dp
    pack%field_names(1) = 'band';    pack%field_units(1) = '1'
    pack%field_names(2) = 'u';       pack%field_units(2) = 'm/s'
    pack%field_names(3) = 'v';       pack%field_units(3) = 'm/s'
    pack%field_names(4) = 'terrain'; pack%field_units(4) = 'm'

    do it = 1, nsteps
      t_val = real(it - 1, sp) / real(max(1, nsteps - 1), sp)
      ! Convergence band drifts slowly southward across Snohomish -> Seattle / I-90.
      y_band = 0.56_sp - 0.14_sp * t_val
      do iy = 1, h
        y = (real(iy, sp) - 0.5_sp) / real(h, sp)
        do ix = 1, w
          x = (real(ix, sp) - 0.5_sp) / real(w, sp)
          oly = 2200.0_sp * exp(-((x - 0.25_sp) / 0.12_sp)**2 - ((y - 0.54_sp) / 0.19_sp)**2)
          casc = 2400.0_sp * exp(-((x - 0.87_sp) / 0.11_sp)**2)
          pack%data(ix, iy, 4, it) = oly + casc

          ! Onshore westerly splits around Olympics: N branch (Strait of Juan de Fuca)
          ! curves south; S branch (Chehalis Gap) curves north, converging over Puget Sound.
          u_w = 10.5_sp * (1.0_sp - 0.65_sp * exp(-((x - 0.25_sp) / 0.14_sp)**2 - ((y - 0.54_sp) / 0.20_sp)**2))
          v_w = -6.0_sp * tanh((y - y_band) / 0.08_sp) * exp(-((x - 0.56_sp) / 0.22_sp)**2)
          pack%data(ix, iy, 2, it) = u_w
          pack%data(ix, iy, 3, it) = v_w

          conv = exp(-((y - (y_band + 0.03_sp * sin(9.0_sp * x + 4.0_sp * t_val))) / 0.055_sp)**2) * &
                 exp(-((x - 0.58_sp) / 0.18_sp)**2)
          band = min(1.0_sp, 0.92_sp * conv + 0.20_sp * min(1.0_sp, (oly + casc) / 2400.0_sp))
          pack%data(ix, iy, 1, it) = band
        end do
      end do
    end do
  end subroutine build_puget_sound_pscz_pack

end module swirltran_scene_gen
