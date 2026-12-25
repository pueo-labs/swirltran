!> Suite #45: Global Prognostic Spherical Shallow-Water Atmosphere verification
!> (Williamson et al. 1992 Cases 2, 5, 6; Galewsky et al. 2004; real Open-Meteo init).
program check_sphere_swe
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_sphere_swe, only: SPHERE_RADIUS_M, SPHERE_GRAV, &
       SPHERE_PRESET_WILLIAMSON2, SPHERE_PRESET_WILLIAMSON5, &
       SPHERE_PRESET_WILLIAMSON6, SPHERE_PRESET_GALEWSKY, SPHERE_PRESET_REAL_ATMO, &
       SPHERE_PRESET_BAROCLINIC, &
       sphere_swe_t, sphere_swe_diag_t, sphere_swe2_t, sphere_swe2_diag_t, &
       sphere_swe_init, sphere_swe_destroy, &
       sphere_swe_init_williamson2, sphere_swe_init_williamson5, &
       sphere_swe_init_williamson6, sphere_swe_init_galewsky, &
       sphere_swe_init_from_latlon, sphere_swe_init_preset, &
       sphere_swe_preset_from_name, sphere_swe_preset_name, &
       sphere_swe_step, sphere_swe_diagnostics, sphere_swe_export_earth, &
       sphere_swe_checksum, sphere_swe_williamson2_exact, &
       sphere_swe2_init, sphere_swe2_destroy, &
       sphere_swe2_init_baroclinic, sphere_swe2_init_from_latlon, &
       sphere_swe2_step, sphere_swe2_diagnostics, sphere_swe2_export_earth, &
       sphere_swe2_checksum
  implicit none

  integer :: failures
  failures = 0

  call test_williamson2_convergence_and_conservation()
  call test_williamson5_mountain_wave()
  call test_williamson6_rossby_haurwitz()
  call test_galewsky_barotropic_jet()
  call test_real_atmo_determinism_and_guards()
  call test_baroclinic_2layer_phillips()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_sphere_swe: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_sphere_swe: ', failures, ' FAILED'
    error stop 1
  end if

contains

  subroutine test_williamson2_convergence_and_conservation()
    type(sphere_swe_t) :: sim
    type(sphere_swe_diag_t) :: d0, d1
    type(status_t) :: st
    integer :: nlon_arr(2), nlat_arr(2), ig, i, j
    real(dp) :: err_h(2), ord_p, u0, h0, h_ex, u_ex, v_ex, num_s, den_s, dm, de, w_j

    u0 = 2.0_dp * 3.14159265358979323846_dp * SPHERE_RADIUS_M / (12.0_dp * 86400.0_dp)
    h0 = 2.94e4_dp / SPHERE_GRAV
    nlon_arr = [48, 96]
    nlat_arr = [24, 48]

    do ig = 1, 2
      call sphere_swe_init(sim, nlon_arr(ig), nlat_arr(ig), st)
      call expect(status_is_ok(st), 'sphere_swe_init Williamson-2 grid')
      call sphere_swe_init_williamson2(sim)
      call sphere_swe_diagnostics(sim, d0)
      ! Integrate 24 simulated hours (86400 s).
      call sphere_swe_step(sim, 86400.0_dp)
      call sphere_swe_diagnostics(sim, d1)

      dm = abs(d1%mass - d0%mass) / max(1.0e-30_dp, abs(d0%mass))
      de = abs(d1%energy - d0%energy) / max(1.0e-30_dp, abs(d0%energy))
      num_s = 0.0_dp; den_s = 0.0_dp
      do j = 1, sim%nlat
        w_j = sim%dmu_c(j)
        call sphere_swe_williamson2_exact(sim%lat_c(j), u0, h0, h_ex, u_ex, v_ex)
        do i = 1, sim%nlon
          num_s = num_s + w_j * (sim%h(i, j) - h_ex)**2
          den_s = den_s + w_j * (h_ex * h_ex)
        end do
      end do
      err_h(ig) = sqrt(num_s / max(1.0e-30_dp, den_s))
      call expect(dm < 1.0e-13_dp .and. de < 1.0e-9_dp .and. d1%floor_repairs == 0, &
           'Williamson-2 conserves spherical mass (<1e-13) and energy (<1e-9)')
      call sphere_swe_destroy(sim)
    end do

    ord_p = log(err_h(1) / max(1.0e-30_dp, err_h(2))) / log(2.0_dp)
    write(output_unit, '(a,es10.3,a,es10.3,a,f5.2,a,es9.2,a,es9.2)') &
         '[Williamson-2 24h] L2(48x24)=', err_h(1), ' L2(96x48)=', err_h(2), &
         ' p=', ord_p, ' dM/M=', dm, ' dE/E=', de
    call expect(ord_p >= 1.85_dp .and. ord_p <= 2.20_dp .and. err_h(2) < 5.0e-4_dp, &
         'Williamson-2 achieves 2nd-order spherical geostrophic convergence')
  end subroutine test_williamson2_convergence_and_conservation

  subroutine test_williamson5_mountain_wave()
    type(sphere_swe_t) :: sim
    type(sphere_swe_diag_t) :: d0, d1
    type(status_t) :: st
    integer :: day
    real(dp) :: dm, de

    call sphere_swe_init(sim, 64, 32, st)
    call expect(status_is_ok(st), 'sphere_swe_init Williamson-5 64x32')
    call sphere_swe_init_williamson5(sim)
    call sphere_swe_diagnostics(sim, d0)
    do day = 1, 5
      call sphere_swe_step(sim, 86400.0_dp)
    end do
    call sphere_swe_diagnostics(sim, d1)
    dm = abs(d1%mass - d0%mass) / max(1.0e-30_dp, abs(d0%mass))
    de = abs(d1%energy - d0%energy) / max(1.0e-30_dp, abs(d0%energy))
    write(output_unit, '(a,f6.2,a,es9.2,a,es9.2,a,f7.1)') &
         '[Williamson-5 5d 64x32] max|v|=', d1%max_abs_v, ' m/s dM/M=', dm, &
         ' dE/E=', de, ' min_h=', d1%min_h
    call expect(all(ieee_is_finite(sim%h)) .and. dm < 1.0e-12_dp .and. de < 5.0e-3_dp .and. &
                d1%max_abs_v > 4.0_dp .and. d1%floor_repairs == 0, &
         'Williamson-5 radiates Rossby lee waves over 5 days conserving mass & energy')
    call sphere_swe_destroy(sim)
  end subroutine test_williamson5_mountain_wave

  subroutine test_williamson6_rossby_haurwitz()
    type(sphere_swe_t) :: sim
    type(sphere_swe_diag_t) :: d0, d1
    type(status_t) :: st
    integer :: day, i, j_eq, imax0, imax1
    real(dp) :: dm, de, v_peak0, v_peak1, shift_deg

    call sphere_swe_init(sim, 64, 32, st)
    call expect(status_is_ok(st), 'sphere_swe_init Williamson-6 64x32')
    call sphere_swe_init_williamson6(sim)
    call sphere_swe_diagnostics(sim, d0)
    j_eq = 22  ! ~35 deg N where wavenumber-4 amplitude is strong
    imax0 = maxloc(sim%h(:, j_eq), dim=1)
    v_peak0 = maxval(sim%h(:, j_eq)) - minval(sim%h(:, j_eq))

    do day = 1, 3
      call sphere_swe_step(sim, 86400.0_dp)
    end do
    call sphere_swe_diagnostics(sim, d1)
    imax1 = maxloc(sim%h(:, j_eq), dim=1)
    v_peak1 = maxval(sim%h(:, j_eq)) - minval(sim%h(:, j_eq))
    dm = abs(d1%mass - d0%mass) / max(1.0e-30_dp, abs(d0%mass))
    de = abs(d1%energy - d0%energy) / max(1.0e-30_dp, abs(d0%energy))
    shift_deg = modulo(real(imax1 - imax0, dp) * 360.0_dp / real(sim%nlon, dp), 90.0_dp)
    write(output_unit, '(a,f5.1,a,f6.1,a,f6.1,a,es9.2,a,es9.2)') &
         '[Williamson-6 3d 64x32] shift=', shift_deg, ' deg amp=', v_peak0, '->', v_peak1, &
         ' dM/M=', dm, ' dE/E=', de
    call expect(all(ieee_is_finite(sim%h)) .and. dm < 1.0e-12_dp .and. de < 5.0e-3_dp .and. &
                shift_deg > 15.0_dp .and. shift_deg < 60.0_dp .and. v_peak1 > 0.7_dp * v_peak0, &
         'Williamson-6 wavenumber-4 Rossby-Haurwitz wave propagates eastward stably')
    call sphere_swe_destroy(sim)
  end subroutine test_williamson6_rossby_haurwitz

  subroutine test_galewsky_barotropic_jet()
    type(sphere_swe_t) :: sim_bal, sim_p
    type(sphere_swe_diag_t) :: d0, d1, dbal
    type(status_t) :: st
    integer :: day
    real(dp) :: dm, de

    ! 1. Unperturbed jet: verifies exact gradient-wind balance stays calm over 24h.
    call sphere_swe_init(sim_bal, 96, 48, st)
    call expect(status_is_ok(st), 'sphere_swe_init Galewsky balanced 96x48')
    call sphere_swe_init_galewsky(sim_bal, perturb_amp_opt=0.0_dp)
    call sphere_swe_step(sim_bal, 86400.0_dp)
    call sphere_swe_diagnostics(sim_bal, dbal)
    call sphere_swe_destroy(sim_bal)

    ! 2. Perturbed jet (120 m bump): rolls up into extratropical barotropic cyclones over 6 days.
    call sphere_swe_init(sim_p, 96, 48, st)
    call sphere_swe_init_galewsky(sim_p, perturb_amp_opt=120.0_dp)
    call sphere_swe_diagnostics(sim_p, d0)
    do day = 1, 6
      call sphere_swe_step(sim_p, 86400.0_dp)
    end do
    call sphere_swe_diagnostics(sim_p, d1)
    dm = abs(d1%mass - d0%mass) / max(1.0e-30_dp, abs(d0%mass))
    de = abs(d1%energy - d0%energy) / max(1.0e-30_dp, abs(d0%energy))
    write(output_unit, '(a,f5.2,a,f6.2,a,es9.2,a,es9.2)') &
         '[Galewsky 6d 96x48] bal|v|=', dbal%max_abs_v, ' pert|v|=', d1%max_abs_v, &
         ' |zeta|=', d1%max_abs_zeta, ' dM/M=', dm
    call expect(dbal%max_abs_v < 0.8_dp, 'unperturbed Galewsky jet stays gradient-wind balanced')
    call expect(all(ieee_is_finite(sim_p%h)) .and. dm < 1.0e-12_dp .and. de < 2.0e-2_dp .and. &
                d1%max_abs_v > 10.0_dp .and. d1%max_abs_zeta > 1.0e-4_dp .and. d1%floor_repairs == 0, &
         'perturbed Galewsky jet develops barotropic instability vortices cleanly')
    call sphere_swe_destroy(sim_p)
  end subroutine test_galewsky_barotropic_jet

  subroutine test_real_atmo_determinism_and_guards()
    type(sphere_swe_t) :: s1, s2, bad
    type(sphere_swe_diag_t) :: d0, d1
    type(status_t) :: st
    real(sp) :: u_in(36, 18), v_in(36, 18), p_in(36, 18), z_in(36, 18)
    real(sp) :: u_e(48, 24), v_e(48, 24), vo_e(48, 24), ha_e(48, 24)
    integer :: i, j
    integer(i64) :: c1, c2
    real(dp) :: dm, lon_r, lat_r

    do j = 1, 18
      lat_r = (90.0_dp - (real(j, dp) - 0.5_dp) * 10.0_dp) * 3.14159265358979323846_dp / 180.0_dp
      do i = 1, 36
        lon_r = (-180.0_dp + (real(i, dp) - 0.5_dp) * 10.0_dp) * 3.14159265358979323846_dp / 180.0_dp
        u_in(i, j) = real(18.0_dp * cos(lat_r) + 5.0_dp * cos(2.0_dp * lon_r) * cos(lat_r), sp)
        v_in(i, j) = real(4.0_dp * sin(2.0_dp * lon_r) * cos(lat_r), sp)
        p_in(i, j) = real(1013.25_dp - 12.0_dp * sin(lat_r)**2 + 4.0_dp * cos(2.0_dp * lon_r) * cos(lat_r), sp)
        z_in(i, j) = real(max(0.0_dp, 1200.0_dp * sin(lon_r) * cos(lat_r)), sp)
      end do
    end do

    call sphere_swe_init(s1, 48, 24, st)
    call sphere_swe_init(s2, 48, 24, st)
    call sphere_swe_init_from_latlon(s1, u_in, v_in, 36, 18, mslp_hpa=p_in, north_to_south=.true., elev_in=z_in)
    call sphere_swe_init_from_latlon(s2, u_in, v_in, 36, 18, mslp_hpa=p_in, north_to_south=.true., elev_in=z_in)
    call sphere_swe_diagnostics(s1, d0)
    call sphere_swe_step(s1, 21600.0_dp)
    call sphere_swe_step(s2, 21600.0_dp)
    call sphere_swe_diagnostics(s1, d1)
    c1 = sphere_swe_checksum(s1); c2 = sphere_swe_checksum(s2)
    dm = abs(d1%mass - d0%mass) / max(1.0e-30_dp, abs(d0%mass))
    call expect(c1 == c2 .and. c1 /= 0_i64 .and. dm < 1.0e-12_dp .and. d1%floor_repairs == 0, &
         'Open-Meteo real-atmo SWE forecast is bit-exact deterministic and mass-conserving')

    call sphere_swe_export_earth(s1, u_e, v_e, vo_e, ha_e)
    call expect(all(ieee_is_finite(u_e)) .and. all(ieee_is_finite(vo_e)) .and. maxval(abs(u_e)) > 5.0_sp, &
         'sphere_swe_export_earth exports finite Earth fields')

    call sphere_swe_init_preset(s2, sphere_swe_preset_from_name('williamson5'))
    call expect(sphere_swe_preset_from_name('galewsky') == SPHERE_PRESET_GALEWSKY .and. &
                sphere_swe_preset_from_name('williamson2') == SPHERE_PRESET_WILLIAMSON2 .and. &
                sphere_swe_preset_from_name('open-meteo') == SPHERE_PRESET_REAL_ATMO .and. &
                len_trim(sphere_swe_preset_name(SPHERE_PRESET_WILLIAMSON6)) > 0, &
         'preset parser and names work')

    call sphere_swe_init(bad, 14, 10, st)
    call expect(.not. status_is_ok(st), 'reject non-5-smooth or too-small nlon')
    call sphere_swe_init(bad, 48, 4, st)
    call expect(.not. status_is_ok(st), 'reject nlat < 8')

    call sphere_swe_destroy(s1)
    call sphere_swe_destroy(s2)
  end subroutine test_real_atmo_determinism_and_guards

  subroutine test_baroclinic_2layer_phillips()
    type(sphere_swe2_t) :: s_bal, s_sub, s_sup, s_dup, s_bad
    type(sphere_swe2_diag_t) :: d0, d1, dsub, dsup0, dsup1
    type(status_t) :: st
    real(sp) :: u_e(64, 32), v_e(64, 32), vo_e(64, 32), ta_e(64, 32), cl_e(64, 32)
    real(dp) :: dm1, dm2, de, eke_rat
    integer :: day
    integer(i64) :: c1, c2

    call sphere_swe2_init(s_bad, 30, 16, st, rho_ratio_in=1.2_dp)
    call expect(.not. status_is_ok(st), 'sphere_swe2_init rejects invalid rho_ratio')
    call sphere_swe2_init(s_bad, 31, 16, st)
    call expect(.not. status_is_ok(st), 'sphere_swe2_init rejects non-5-smooth nlon')
    call expect(sphere_swe_preset_from_name('baroclinic') == SPHERE_PRESET_BAROCLINIC .and. &
                len_trim(sphere_swe_preset_name(SPHERE_PRESET_BAROCLINIC)) > 0, &
         'baroclinic preset slug and label resolve cleanly')

    ! 1. Exact discrete thermal-wind balance + inviscid 2-layer mass & energy conservation (24h).
    call sphere_swe2_init(s_bal, 64, 32, st)
    call expect(status_is_ok(st), 'sphere_swe2_init 64x32 balanced')
    call sphere_swe2_init_baroclinic(s_bal, u_jet_in=55.0_dp, amp_pert_in=0.0_dp, hyperdiff_in=0.0_dp)
    call sphere_swe2_diagnostics(s_bal, d0)
    call sphere_swe2_step(s_bal, 86400.0_dp)
    call sphere_swe2_diagnostics(s_bal, d1)
    dm1 = abs(d1%mass1 - d0%mass1) / max(1.0e-30_dp, abs(d0%mass1))
    dm2 = abs(d1%mass2 - d0%mass2) / max(1.0e-30_dp, abs(d0%mass2))
    de  = abs(d1%energy - d0%energy) / max(1.0e-30_dp, abs(d0%energy))
    write(output_unit, '(a,es9.2,a,es9.2,a,es9.2,a,es9.2)') &
         '[2-Layer Balanced 24h] dM1/M1=', dm1, ' dM2/M2=', dm2, ' dE/E=', de, ' max|v|=', max(d1%max_abs_v1, d1%max_abs_v2)
    call expect(dm1 < 1.0e-13_dp .and. dm2 < 1.0e-13_dp .and. de < 1.0e-11_dp, &
         '2-layer inviscid balanced flow conserves M1, M2 (<1e-13) and total energy (<1e-11)')
    call expect(max(d1%max_abs_v1, d1%max_abs_v2) < 1.0e-8_dp, &
         'exact discrete thermal-wind balance stays stationary (<1e-8 m/s)')
    call sphere_swe2_destroy(s_bal)

    ! 2. Phillips (1954) Subcritical (10 m/s) vs Supercritical (58 m/s) baroclinic cyclogenesis (8d, 64x32).
    call sphere_swe2_init(s_sub, 64, 32, st)
    call sphere_swe2_init_baroclinic(s_sub, u_jet_in=10.0_dp, amp_pert_in=160.0_dp, hyperdiff_in=2.0e-5_dp)
    do day = 1, 8
      call sphere_swe2_step(s_sub, 86400.0_dp)
    end do
    call sphere_swe2_diagnostics(s_sub, dsub)
    call sphere_swe2_destroy(s_sub)

    call sphere_swe2_init(s_sup, 64, 32, st)
    call sphere_swe2_init_baroclinic(s_sup, u_jet_in=58.0_dp, amp_pert_in=160.0_dp, hyperdiff_in=2.0e-5_dp)
    call sphere_swe2_diagnostics(s_sup, dsup0)
    do day = 1, 8
      call sphere_swe2_step(s_sup, 86400.0_dp)
    end do
    call sphere_swe2_diagnostics(s_sup, dsup1)
    dm1 = abs(dsup1%mass1 - dsup0%mass1) / max(1.0e-30_dp, abs(dsup0%mass1))
    dm2 = abs(dsup1%mass2 - dsup0%mass2) / max(1.0e-30_dp, abs(dsup0%mass2))
    eke_rat = dsup1%eke / max(1.0_dp, dsub%eke)
    write(output_unit, '(a,f5.2,a,f6.2,a,f6.2,a,f8.1,a,f6.3,a,f6.1,a,es9.2)') &
         '[Phillips Baroclinic 8d 64x32] sub|v2|=', dsub%max_abs_v2, ' sup|v2|=', dsup1%max_abs_v2, &
         ' sup|v1|=', dsup1%max_abs_v1, ' EKE_x=', eke_rat, &
         ' APE_frac=', dsup1%ape / max(1.0_dp, dsup0%ape), ' tilt=', dsup1%phase_tilt_deg, ' dM2/M2=', dm2
    call expect(all(ieee_is_finite(s_sup%h)) .and. dm1 < 1.0e-12_dp .and. dm2 < 1.0e-12_dp .and. &
                dsup1%floor_repairs == 0, &
         'supercritical 2-layer baroclinic run conserves M1 & M2 with zero floor repairs')
    call expect(dsub%max_abs_v2 < 2.0_dp .and. dsup1%max_abs_v2 > 3.0_dp .and. &
                dsup1%max_abs_v1 > 12.0_dp .and. eke_rat > 12.0_dp, &
         'Phillips threshold: subcritical shear stays calm while supercritical shear erupts into cyclones')
    call expect(dsup1%ape < dsup0%ape, &
         'baroclinic instability converts Available Potential Energy (APE) into Eddy Kinetic Energy (EKE)')

    ! 3. Export to swirltran_earth + bit-exact determinism + real lat-lon init.
    call sphere_swe2_export_earth(s_sup, u_e, v_e, vo_e, ta_e, cl_e)
    call expect(all(ieee_is_finite(u_e)) .and. all(ieee_is_finite(ta_e)) .and. &
                minval(cl_e) >= 0.0_sp .and. maxval(cl_e) <= 1.0_sp .and. maxval(abs(ta_e)) > 5.0_sp, &
         'sphere_swe2_export_earth produces valid frontal temp anomalies and cyclone clouds')

    call sphere_swe2_init(s_dup, 64, 32, st)
    call sphere_swe2_init_from_latlon(s_dup, u_e, v_e, 64, 32)
    call sphere_swe2_step(s_dup, 14400.0_dp)
    c1 = sphere_swe2_checksum(s_dup)
    call sphere_swe2_init_from_latlon(s_dup, u_e, v_e, 64, 32)
    call sphere_swe2_step(s_dup, 14400.0_dp)
    c2 = sphere_swe2_checksum(s_dup)
    call expect(c1 == c2 .and. c1 /= 0_i64, '2-layer real lat-lon init is bit-exact deterministic')

    ! 4. Wave 87: 2-layer baroclinic with real topographic orography conserves M1, M2 and exports h_out.
    block
      real(sp) :: topo(64, 32), h_e(64, 32)
      integer :: ti, tj
      real(dp) :: tlon, tlat
      do tj = 1, 32
        tlat = 90.0_dp - (real(tj, dp) - 0.5_dp) * 180.0_dp / 32.0_dp
        do ti = 1, 64
          tlon = -180.0_dp + (real(ti, dp) - 0.5_dp) * 360.0_dp / 64.0_dp
          ! Idealized Himalayas + Rockies topographic barrier [m].
          topo(ti, tj) = real(4800.0_dp * exp(-(((tlon - 88.0_dp) / 14.0_dp)**2 + ((tlat - 33.0_dp) / 7.0_dp)**2)) + &
                              3400.0_dp * exp(-(((tlon + 110.0_dp) / 8.0_dp)**2 + ((tlat - 42.0_dp) / 9.0_dp)**2)), sp)
        end do
      end do
      call sphere_swe2_init_baroclinic(s_dup, u_jet_in=45.0_dp, amp_pert_in=60.0_dp, &
           hyperdiff_in=4.0e-5_dp, elev_in=topo, north_to_south=.true.)
      call sphere_swe2_diagnostics(s_dup, d0)
      do day = 1, 3
        call sphere_swe2_step(s_dup, 86400.0_dp)
      end do
      call sphere_swe2_diagnostics(s_dup, d1)
      call sphere_swe2_export_earth(s_dup, u_e, v_e, vo_e, ta_e, cl_e, h_out=h_e)
      dm1 = abs(d1%mass1 - d0%mass1) / max(1.0e-30_dp, abs(d0%mass1))
      dm2 = abs(d1%mass2 - d0%mass2) / max(1.0e-30_dp, abs(d0%mass2))
      write(output_unit, '(a,f6.1,a,es9.2,a,es9.2,a,f6.2,a,i0)') &
           '[2-Layer Orography 3d 64x32] max_hs=', maxval(s_dup%hs), ' dM1/M1=', dm1, &
           ' dM2/M2=', dm2, ' max|v2|=', d1%max_abs_v2, ' repairs=', d1%floor_repairs
      call expect(maxval(s_dup%hs) > 1000.0_dp .and. dm1 < 1.0e-12_dp .and. dm2 < 1.0e-12_dp .and. &
                  d1%floor_repairs == 0 .and. d1%max_abs_v2 > 0.3_dp .and. all(ieee_is_finite(h_e)), &
           '2-layer baroclinic with global orography conserves M1/M2, excites lee waves, exports geopotential')
    end block

    call sphere_swe2_destroy(s_sup)
    call sphere_swe2_destroy(s_dup)
  end subroutine test_baroclinic_2layer_phillips

  subroutine expect(cond, msg)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    if (.not. cond) then
      failures = failures + 1
      write(output_unit, '(a,a)') 'FAIL: ', msg
    end if
  end subroutine expect

end program check_sphere_swe
