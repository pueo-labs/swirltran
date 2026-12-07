!> Pure-Fortran offline synthetic scene-pack generator (docs/scene-pack.md).
!>
!> Builds versioned v1 truth sets (analytical, independent of solver under
!> test) and stylized showcase / fault-injection sets using 100% standard
!> Fortran 2018:
!>   Truth sets:       uniform_shift, divfree_plus_grad, taylor_green,
!>                     solid_rotation, dry_conduction
!>   Showcase / fault: ridge_split, corrupt_missing, puget_sound_pscz
module swirltran_scene_gen
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_fail, status_is_ok, &
       STAT_INVALID_ARG
  use swirltran_scene, only: scene_pack_t, scene_init, scene_destroy, scene_write
  implicit none
  private

  public :: generate_scene_pack
  public :: build_uniform_shift_pack, build_divfree_plus_grad_pack
  public :: build_taylor_green_pack, build_solid_rotation_pack
  public :: build_dry_conduction_pack, build_ridge_split_pack
  public :: build_corrupt_missing_pack, build_puget_sound_pscz_pack

contains

  !> Generate and write a named synthetic scene pack to out_dir.
  subroutine generate_scene_pack(case_name, out_dir, nx, ny, nt, checksum_out, st, seed)
    character(len=*), intent(in) :: case_name, out_dir
    integer, intent(in) :: nx, ny, nt
    character(len=8), intent(out) :: checksum_out
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: seed
    type(scene_pack_t) :: sc

    checksum_out = '00000000'
    select case (trim(case_name))
    case ('uniform_shift')
      call build_uniform_shift_pack(sc, nx, ny, nt, st)
    case ('divfree_plus_grad')
      call build_divfree_plus_grad_pack(sc, nx, ny, nt, st)
    case ('taylor_green')
      call build_taylor_green_pack(sc, nx, ny, nt, st)
    case ('solid_rotation')
      call build_solid_rotation_pack(sc, nx, ny, nt, st)
    case ('dry_conduction')
      call build_dry_conduction_pack(sc, nx, ny, nt, st)
    case ('ridge_split')
      call build_ridge_split_pack(sc, nx, ny, nt, st)
    case ('corrupt_missing')
      call build_corrupt_missing_pack(sc, nx, ny, nt, st)
    case ('puget_sound_pscz')
      call build_puget_sound_pscz_pack(sc, nx, ny, nt, st)
    case default
      st = status_fail(STAT_INVALID_ARG, &
           'Unknown scene case: ' // trim(case_name) // &
           ' (valid: uniform_shift, divfree_plus_grad, taylor_green, solid_rotation,' // &
           ' dry_conduction, ridge_split, corrupt_missing, puget_sound_pscz)')
      return
    end select
    if (.not. status_is_ok(st)) return
    if (present(seed)) sc%seed = seed

    call scene_write(sc, out_dir, st)
    if (status_is_ok(st)) checksum_out = sc%payload_checksum(1:8)
    call scene_destroy(sc)
  end subroutine generate_scene_pack

  subroutine build_uniform_shift_pack(pack, w, h, nsteps, cst)
    type(scene_pack_t), intent(out) :: pack
    integer, intent(in) :: w, h, nsteps
    type(status_t), intent(out) :: cst
    real(dp) :: x, y, xc, dx, dy, t_val, u0
    integer :: ix, iy, it

    call scene_init(pack, w, h, nsteps, 3, cst)
    if (.not. status_is_ok(cst)) return

    pack%scene_kind = 'truth'
    pack%scene_id = 'uniform_shift'
    pack%title = 'Analytical constant-velocity scalar translation truth set'
    pack%source_desc = 'Closed-form periodic advection solution (independent of solver)'
    pack%field_names(1) = 'phi'; pack%field_units(1) = '1'
    pack%field_names(2) = 'u';   pack%field_units(2) = 'm/s'
    pack%field_names(3) = 'v';   pack%field_units(3) = 'm/s'
    pack%dx_m = 1.0_dp / real(w, dp)
    pack%dy_m = 1.0_dp / real(h, dp)
    pack%dt_s = 0.05_dp
    u0 = 0.5_dp

    do it = 1, nsteps
      t_val = real(it - 1, dp) * pack%dt_s
      xc = modulo(0.25_dp + u0 * t_val, 1.0_dp)
      do iy = 1, h
        y = (real(iy, dp) - 0.5_dp) / real(h, dp)
        dy = y - 0.5_dp
        do ix = 1, w
          x = (real(ix, dp) - 0.5_dp) / real(w, dp)
          dx = x - xc
          if (dx >  0.5_dp) dx = dx - 1.0_dp
          if (dx < -0.5_dp) dx = dx + 1.0_dp
          pack%data(ix, iy, 1, it) = real(exp(-(dx * dx + dy * dy) / (0.10_dp**2)), sp)
          pack%data(ix, iy, 2, it) = real(u0, sp)
          pack%data(ix, iy, 3, it) = 0.0_sp
        end do
      end do
    end do
  end subroutine build_uniform_shift_pack

  subroutine build_divfree_plus_grad_pack(pack, w, h, nsteps, cst)
    type(scene_pack_t), intent(out) :: pack
    integer, intent(in) :: w, h, nsteps
    type(status_t), intent(out) :: cst
    real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
    real(dp) :: x, y, us, vs, phi_val, gx, gy
    integer :: ix, iy, it

    call scene_init(pack, w, h, nsteps, 3, cst)
    if (.not. status_is_ok(cst)) return

    pack%scene_kind = 'truth'
    pack%scene_id = 'divfree_plus_grad'
    pack%title = 'Manufactured solenoidal velocity plus scalar potential gradient'
    pack%source_desc = 'Closed-form Helmholtz decomposition oracle (independent of solver)'
    pack%field_names(1) = 'u';   pack%field_units(1) = 'm/s'
    pack%field_names(2) = 'v';   pack%field_units(2) = 'm/s'
    pack%field_names(3) = 'phi'; pack%field_units(3) = 'm2/s'
    pack%dx_m = 1.0_dp / real(w, dp)
    pack%dy_m = 1.0_dp / real(h, dp)
    pack%dt_s = 0.05_dp

    do it = 1, nsteps
      do iy = 1, h
        y = (real(iy, dp) - 0.5_dp) / real(h, dp)
        do ix = 1, w
          x = (real(ix, dp) - 0.5_dp) / real(w, dp)
          us =  sin(PI_DP * x) * cos(PI_DP * y)
          vs = -cos(PI_DP * x) * sin(PI_DP * y)
          phi_val = 0.25_dp * cos(2.0_dp * PI_DP * x) * cos(PI_DP * y)
          gx = -0.5_dp * PI_DP * sin(2.0_dp * PI_DP * x) * cos(PI_DP * y)
          gy = -0.25_dp * PI_DP * cos(2.0_dp * PI_DP * x) * sin(PI_DP * y)
          pack%data(ix, iy, 1, it) = real(us + gx, sp)
          pack%data(ix, iy, 2, it) = real(vs + gy, sp)
          pack%data(ix, iy, 3, it) = real(phi_val, sp)
        end do
      end do
    end do
  end subroutine build_divfree_plus_grad_pack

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

  subroutine build_solid_rotation_pack(pack, w, h, nsteps, cst)
    type(scene_pack_t), intent(out) :: pack
    integer, intent(in) :: w, h, nsteps
    type(status_t), intent(out) :: cst
    real(dp), parameter :: TWO_PI = 6.28318530717958647692_dp
    real(dp) :: x, y, ang, xc, yc, dx, dy
    integer :: ix, iy, it

    call scene_init(pack, w, h, nsteps, 3, cst)
    if (.not. status_is_ok(cst)) return

    pack%scene_kind = 'truth'
    pack%scene_id = 'solid_rotation'
    pack%title = 'Analytical rigid-body rotation of Gaussian scalar blob'
    pack%source_desc = 'Closed-form Zalesak/solid-body rotation oracle (independent of solver)'
    pack%field_names(1) = 'phi'; pack%field_units(1) = '1'
    pack%field_names(2) = 'u';   pack%field_units(2) = 'm/s'
    pack%field_names(3) = 'v';   pack%field_units(3) = 'm/s'
    pack%dx_m = 1.0_dp / real(w, dp)
    pack%dy_m = 1.0_dp / real(h, dp)
    pack%dt_s = 0.05_dp

    do it = 1, nsteps
      ang = TWO_PI * real(it - 1, dp) / real(max(1, nsteps), dp)
      xc = 0.5_dp + 0.22_dp * cos(ang)
      yc = 0.5_dp + 0.22_dp * sin(ang)
      do iy = 1, h
        y = (real(iy, dp) - 0.5_dp) / real(h, dp)
        dy = y - yc
        do ix = 1, w
          x = (real(ix, dp) - 0.5_dp) / real(w, dp)
          dx = x - xc
          pack%data(ix, iy, 1, it) = real(exp(-(dx * dx + dy * dy) / (0.09_dp**2)), sp)
          pack%data(ix, iy, 2, it) = real(-TWO_PI * (y - 0.5_dp), sp)
          pack%data(ix, iy, 3, it) = real( TWO_PI * (x - 0.5_dp), sp)
        end do
      end do
    end do
  end subroutine build_solid_rotation_pack

  subroutine build_dry_conduction_pack(pack, w, h, nsteps, cst)
    type(scene_pack_t), intent(out) :: pack
    integer, intent(in) :: w, h, nsteps
    type(status_t), intent(out) :: cst
    real(dp) :: z
    integer :: ix, iy, it

    call scene_init(pack, w, h, nsteps, 3, cst)
    if (.not. status_is_ok(cst)) return

    pack%scene_kind = 'truth'
    pack%scene_id = 'dry_conduction'
    pack%title = 'Analytical quiescent linear conduction profile T = 1 - z'
    pack%source_desc = 'Closed-form Rayleigh-Benard conduction steady state (Nu = 1)'
    pack%field_names(1) = 'temp'; pack%field_units(1) = '1'
    pack%field_names(2) = 'u';    pack%field_units(2) = 'm/s'
    pack%field_names(3) = 'v';    pack%field_units(3) = 'm/s'
    pack%dx_m = 1.0_dp / real(w, dp)
    pack%dy_m = 1.0_dp / real(h, dp)
    pack%dt_s = 0.05_dp

    do it = 1, nsteps
      do iy = 1, h
        z = (real(iy, dp) - 0.5_dp) / real(h, dp)
        do ix = 1, w
          pack%data(ix, iy, 1, it) = real(1.0_dp - z, sp)
          pack%data(ix, iy, 2, it) = 0.0_sp
          pack%data(ix, iy, 3, it) = 0.0_sp
        end do
      end do
    end do
  end subroutine build_dry_conduction_pack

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

  !> Controlled synthetic NoData / missing-frame fault-injection fixture (docs/scene-pack.md).
  !> Valid SWRLPK01 pack containing echoes, genuine clear-air no-echo, NoData sector, and
  !> an all-NoData gap frame (final frame when nt >= 2) to exercise honest gap rendering.
  subroutine build_corrupt_missing_pack(pack, w, h, nsteps, cst)
    type(scene_pack_t), intent(out) :: pack
    integer, intent(in) :: w, h, nsteps
    type(status_t), intent(out) :: cst
    integer :: ix, iy, it
    real(sp) :: x, y, r2

    call scene_init(pack, w, h, nsteps, 2, cst)
    if (.not. status_is_ok(cst)) return

    pack%scene_kind = 'showcase'
    pack%scene_id = 'corrupt_missing_fixture'
    pack%title = 'Synthetic NoData and missing-frame fault-injection fixture'
    pack%source_desc = 'Synthetic schematic; no archived data (controlled NoData/gap test)'
    pack%nodata_value = -9999.0_sp
    pack%field_names(1) = 'reflectivity_dbz'; pack%field_units(1) = 'dBZ'
    pack%field_names(2) = 'terrain_m';        pack%field_units(2) = 'm'

    do it = 1, nsteps
      if (nsteps >= 2 .and. it == nsteps) then
        pack%data(:, :, 1, it) = pack%nodata_value
        pack%data(:, :, 2, it) = 0.0_sp
      else
        do iy = 1, h
          y = (real(iy, sp) - 0.5_sp) / real(h, sp)
          do ix = 1, w
            x = (real(ix, sp) - 0.5_sp) / real(w, sp)
            pack%data(ix, iy, 2, it) = 1200.0_sp * exp(-((x - 0.30_sp) / 0.15_sp)**2)
            if (x > 0.78_sp .and. y > 0.65_sp) then
              ! Controlled NoData sector (no radar coverage).
              pack%data(ix, iy, 1, it) = pack%nodata_value
            else
              r2 = ((x - 0.45_sp) / 0.14_sp)**2 + ((y - 0.50_sp) / 0.14_sp)**2
              if (r2 < 1.2_sp) then
                pack%data(ix, iy, 1, it) = 42.0_sp * exp(-r2)
              else
                pack%data(ix, iy, 1, it) = -32.0_sp
              end if
            end if
          end do
        end do
      end if
    end do
  end subroutine build_corrupt_missing_pack

  !> Build synthetic Puget Sound Convergence Zone schematic showcase pack.
  !> Explicitly labeled synthetic schematic (no archived data); real archived
  !> KATX radar + terrain replay recipe is in docs/puget-sound-recipe.md.
  subroutine build_puget_sound_pscz_pack(pack, w, h, nsteps, cst)
    type(scene_pack_t), intent(out) :: pack
    integer, intent(in) :: w, h, nsteps
    type(status_t), intent(out) :: cst
    real(sp) :: x, y, t_val, oly, casc, y_band, u_w, v_w, conv, band
    integer :: ix, iy, it

    call scene_init(pack, w, h, nsteps, 4, cst)
    if (.not. status_is_ok(cst)) return

    pack%scene_kind = 'showcase'
    pack%scene_id = 'puget_sound_pscz_synthetic'
    pack%title = 'Synthetic schematic; no archived data (Puget Sound convergence demo)'
    pack%source_desc = 'Synthetic schematic; no archived data (formula-built demo)'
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
