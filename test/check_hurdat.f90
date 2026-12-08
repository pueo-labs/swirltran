!> Wave 20 verification suite for pure-Fortran NOAA NHC HURDAT2 tropical cyclone
!> archive engine, Holland (1980) analytical gradient-wind profile, and SWRLPK01
!> moving-vortex scene-pack export.
program check_hurdat
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_scene, only: scene_pack_t, scene_read, scene_destroy
  use swirltran_scene_display, only: scene_prov_t, scene_read_provenance
  use swirltran_hurdat, only: hurdat_archive_t, hurdat_stats_t, &
       hurdat_read_file, hurdat_destroy, hurdat_find_storm, hurdat_analyze_storm, &
       hurdat_saffir_simpson, haversine_km, holland_b_param, holland_profile, &
       hurdat_synthesize_frame, hurdat_export_scene_pack
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  real(dp), parameter :: E_DP = 2.71828182845904523536_dp
  integer :: failures

  failures = 0
  call test_haversine_oracle()
  call test_holland_1980_exact_oracle()
  call test_noaa_hurdat2_legends()
  call test_hurdat2_scene_pack_export()
  call test_hurdat2_malformed_rejection()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_hurdat: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_hurdat: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_haversine_oracle()
    real(dp) :: d_eq, d_anti, d_ref_eq, d_ref_anti

    d_eq = haversine_km(0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp)
    d_ref_eq = 6371.0088_dp * PI_DP / 180.0_dp
    d_anti = haversine_km(0.0_dp, 0.0_dp, 0.0_dp, 180.0_dp)
    d_ref_anti = 6371.0088_dp * PI_DP

    call expect(abs(d_eq - d_ref_eq) < 1.0e-9_dp, &
         'haversine 1 deg equator matches WGS-84 mean-sphere arc')
    call expect(abs(d_anti - d_ref_anti) < 1.0e-9_dp, &
         'haversine antipodal arc matches pi * R_earth')
  end subroutine test_haversine_oracle

  subroutine test_holland_1980_exact_oracle()
    real(dp) :: b, pmin, rmw, dp_pa, v_ref, p_ref
    real(dp) :: v_eye, p_eye, v_in, p_in, v_out, p_out, v_cor, p_cor

    ! At equator (f = 0) and r = R_max:
    !   p(R_max) = p_c + (p_n - p_c) / e
    !   V_g(R_max) = sqrt(B * delta_p / (rho_a * e))
    pmin = 902.0_dp
    rmw = 35.0_dp
    b = 1.6_dp
    dp_pa = (1013.25_dp - pmin) * 100.0_dp
    v_ref = sqrt(b * dp_pa / (1.15_dp * E_DP))
    p_ref = pmin + (1013.25_dp - pmin) / E_DP

    call holland_profile(rmw, rmw, pmin, b, 0.0_dp, v_eye, p_eye)
    call holland_profile(0.6_dp * rmw, rmw, pmin, b, 0.0_dp, v_in, p_in)
    call holland_profile(1.6_dp * rmw, rmw, pmin, b, 0.0_dp, v_out, p_out)
    call holland_profile(rmw, rmw, pmin, b, 26.3_dp, v_cor, p_cor)

    call expect(abs(v_eye - v_ref) < 1.0e-11_dp, &
         'Holland (1980) V_g(R_max, f=0) matches exact cyclostrophic peak')
    call expect(abs(p_eye - p_ref) < 1.0e-11_dp, &
         'Holland (1980) p(R_max) matches exact p_c + dp/e')
    call expect(v_eye > v_in .and. v_eye > v_out, &
         'Holland (1980) radial profile attains strict maximum at r = R_max')
    call expect(v_cor < v_eye .and. v_cor > 0.9_dp * v_eye, &
         'Coriolis term at 26.3N slightly reduces gradient wind below cyclostrophic')
    call expect(holland_b_param(150.0_dp, 902.0_dp) >= 1.0_dp .and. &
                holland_b_param(150.0_dp, 902.0_dp) <= 2.5_dp, &
         'Holland B calibration stays within physical [1.0, 2.5] bounds')
    call expect(trim(hurdat_saffir_simpson(150)) == 'Cat 5' .and. &
                trim(hurdat_saffir_simpson(50)) == 'TS', &
         'Saffir-Simpson scale classifies Cat 5 and TS accurately')
  end subroutine test_holland_1980_exact_oracle

  subroutine test_noaa_hurdat2_legends()
    type(hurdat_archive_t) :: arch
    type(hurdat_stats_t) :: s_and, s_kat, s_pat
    type(status_t) :: st
    integer :: i_and, i_kat, i_pat

    call hurdat_read_file('scenarios/hurdat2_legends.txt', arch, st)
    call expect(status_is_ok(st), 'hurdat_read_file parses verbatim NOAA HURDAT2 legends')
    if (.not. status_is_ok(st)) return

    call expect(arch%nstorms == 3, 'scenarios/hurdat2_legends.txt contains 3 iconic storms')
    i_and = hurdat_find_storm(arch, 'AL041992')
    i_kat = hurdat_find_storm(arch, 'katrina')
    i_pat = hurdat_find_storm(arch, 'EP202015')
    call expect(i_and == 1 .and. i_kat == 2 .and. i_pat == 3, &
         'hurdat_find_storm resolves ATCF IDs and case-insensitive storm names')

    call hurdat_analyze_storm(arch%storms(i_and), s_and)
    call hurdat_analyze_storm(arch%storms(i_kat), s_kat)
    call hurdat_analyze_storm(arch%storms(i_pat), s_pat)

    write(output_unit, '(a,i0,a,i0,a,f5.2,a,i0)') &
         '[HURDAT2 Katrina AL122005] Vmax=', s_kat%peak_wind_kt, ' kt  Pmin=', &
         s_kat%min_pres_hpa, ' hPa  ACE=', s_kat%ace, '  max_dV24=+', s_kat%max_dv24_kt
    write(output_unit, '(a,i0,a,i0,a,f5.2,a,i0)') &
         '[HURDAT2 Patricia EP202015] Vmax=', s_pat%peak_wind_kt, ' kt  Pmin=', &
         s_pat%min_pres_hpa, ' hPa  ACE=', s_pat%ace, '  max_dV24=+', s_pat%max_dv24_kt

    ! Verbatim NOAA NHC HURDAT2 best-track assertions:
    call expect(s_and%npts == 52 .and. s_and%peak_wind_kt == 150 .and. s_and%min_pres_hpa == 922, &
         'Hurricane Andrew AL041992 matches NHC peak 150 kt / 922 hPa (52 fixes)')
    call expect(s_kat%npts == 34 .and. s_kat%peak_wind_kt == 150 .and. s_kat%min_pres_hpa == 902, &
         'Hurricane Katrina AL122005 matches NHC peak 150 kt / 902 hPa (34 fixes)')
    call expect(s_kat%rapid_intensification .and. s_kat%max_dv24_kt == 50 .and. s_kat%n_landfalls == 3, &
         'Hurricane Katrina matches +50 kt/24h RI and 3 official landfall fixes')
    call expect(s_kat%ace > 18.0_dp .and. s_kat%ace < 22.0_dp, &
         'Hurricane Katrina ACE matches published ~20.0 (10^4 kt^2)')
    call expect(s_pat%npts == 19 .and. s_pat%peak_wind_kt == 185 .and. s_pat%min_pres_hpa == 872, &
         'Hurricane Patricia EP202015 matches NHC record 185 kt / 872 hPa (19 fixes)')
    call expect(s_pat%rapid_intensification .and. s_pat%max_dv24_kt == 105, &
         'Hurricane Patricia matches Western Hemisphere record +105 kt/24h RI')

    call hurdat_destroy(arch)
  end subroutine test_noaa_hurdat2_legends

  subroutine test_hurdat2_scene_pack_export()
    character(len=*), parameter :: OUT_DIR = 'build_test_hurdat_pack'
    type(hurdat_archive_t) :: arch
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: st
    real(sp) :: wkt(24, 16), mslp(24, 16)
    integer :: idx, i_and

    call hurdat_read_file('scenarios/hurdat2_legends.txt', arch, st)
    call expect(status_is_ok(st), 'hurdat_read_file succeeds before scene-pack export')
    if (.not. status_is_ok(st)) return
    idx = hurdat_find_storm(arch, 'PATRICIA')
    i_and = hurdat_find_storm(arch, 'ANDREW')
    ! Andrew fix 17 (19920820 1800Z, 45 kt, 1015 hPa in Azores high) must still produce nonzero winds.
    call hurdat_synthesize_frame(arch%storms(i_and), 17, 24, 16, -65.0_dp, -55.0_dp, &
         18.0_dp, 26.0_dp, wkt, mslp)
    call expect(maxval(wkt) > 25.0_sp, &
         'Holland synthesis stays nonzero when pmin >= 1013.25 hPa (Andrew Azores high ridge)')

    call make_tmp_dir(OUT_DIR)
    call hurdat_export_scene_pack(arch%storms(idx), OUT_DIR, 48, 32, &
         'scenarios/hurdat2_legends.txt', st)
    call expect(status_is_ok(st), 'hurdat_export_scene_pack writes SWRLPK01 + provenance.nml')

    if (status_is_ok(st)) then
      call scene_read(sc, OUT_DIR, st)
      call expect(status_is_ok(st), 'scene_read verifies exported HURDAT2 SWRLPK01 pack')
      if (status_is_ok(st)) then
        call scene_read_provenance(sc, OUT_DIR, prov, st)
        call expect(status_is_ok(st) .and. prov%loaded .and. prov%has_bbox, &
             'scene_read_provenance validates HURDAT2 provenance + SHA-256 + bbox')
        call expect(sc%nx == 48 .and. sc%ny == 32 .and. sc%nt == 19 .and. sc%nfields == 2, &
             'exported HURDAT2 pack matches expected dimensions (48x32, 19 frames, 2 fields)')
        call expect(all(ieee_is_finite(sc%data)) .and. maxval(sc%data(:, :, 1, :)) > 110.0_sp, &
             'synthesized Holland 1980 wind field is finite with strong hurricane eyewall')
        call expect(minval(sc%data(:, :, 2, :)) < 920.0_sp, &
             'synthesized Holland 1980 MSLP field reproduces deep central pressure')
        call scene_destroy(sc)
      end if
    end if

    call remove_tmp_dir(OUT_DIR)
    call hurdat_destroy(arch)
  end subroutine test_hurdat2_scene_pack_export

  subroutine test_hurdat2_malformed_rejection()
    character(len=*), parameter :: BAD_FILE = 'build_test_bad_hurdat.txt'
    type(hurdat_archive_t) :: arch
    type(status_t) :: st
    integer :: u, ios

    open(newunit=u, file=BAD_FILE, status='replace', action='write', iostat=ios)
    if (ios == 0) then
      write(u, '(a)') 'AL992099, BADSTORM, 1,'
      write(u, '(a)') '20990101, 0000, , HU, 20.0N, 80.0W, 2*5, 950, 0,0,0,0,0,0,0,0,0,0,0,0'
      close(u)
    end if
    call hurdat_read_file(BAD_FILE, arch, st)
    call expect(.not. status_is_ok(st), 'hurdat_read_file rejects list-directed * exploit token')
    call hurdat_destroy(arch)

    ! Reject invalid calendar date (month 99).
    open(newunit=u, file=BAD_FILE, status='replace', action='write', iostat=ios)
    if (ios == 0) then
      write(u, '(a)') 'AL992099, BADDATE, 1,'
      write(u, '(a)') '20999901, 0000, , HU, 20.0N, 80.0W, 80, 970, 0,0,0,0,0,0,0,0,0,0,0,0'
      close(u)
    end if
    call hurdat_read_file(BAD_FILE, arch, st)
    call expect(.not. status_is_ok(st), 'hurdat_read_file rejects impossible calendar date 20999901')
    call hurdat_destroy(arch)

    ! Accept CRLF-terminated rows cleanly on POSIX and Windows (exact CR+LF bytes).
    open(newunit=u, file=BAD_FILE, status='replace', action='write', &
         access='stream', form='unformatted', iostat=ios)
    if (ios == 0) then
      write(u) 'AL882026, CRLFTEST, 1,' // achar(13) // achar(10)
      write(u) '20260901, 1200, , HU, 22.0N, 75.0W, 90, 965, 0,0,0,0,0,0,0,0,0,0,0,0, 18' // &
           achar(13) // achar(10)
      close(u)
    end if
    call hurdat_read_file(BAD_FILE, arch, st)
    call expect(status_is_ok(st) .and. arch%nstorms == 1, &
         'hurdat_read_file parses CRLF lines cleanly')
    if (status_is_ok(st) .and. arch%nstorms == 1) then
      call expect(allocated(arch%storms(1)%pts) .and. arch%storms(1)%pts(1)%rmw_nm == 18, &
           'hurdat_read_file preserves final RMW column on CRLF lines')
    end if
    call hurdat_destroy(arch)

    open(newunit=u, file=BAD_FILE, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete')
  end subroutine test_hurdat2_malformed_rejection

  subroutine make_tmp_dir(d)
    character(len=*), intent(in) :: d
    character(len=32) :: os_val
    integer :: os_len, ex_st, cmd_st
    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    if (os_len > 0 .and. index(os_val, 'Windows') > 0) then
      call execute_command_line('if not exist ' // trim(d) // ' mkdir ' // trim(d), &
           wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    else
      call execute_command_line('mkdir -p ' // trim(d), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
  end subroutine make_tmp_dir

  subroutine remove_tmp_dir(d)
    character(len=*), intent(in) :: d
    character(len=32) :: os_val
    integer :: os_len, ex_st, cmd_st
    os_val = ''
    call get_environment_variable('OS', os_val, length=os_len)
    if (os_len > 0 .and. index(os_val, 'Windows') > 0) then
      call execute_command_line('if exist ' // trim(d) // ' rmdir /s /q ' // trim(d), &
           wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    else
      call execute_command_line('rm -rf ' // trim(d), wait=.true., exitstat=ex_st, cmdstat=cmd_st)
    end if
  end subroutine remove_tmp_dir

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_hurdat
