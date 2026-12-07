!> Wave 13 Kelvin-Helmholtz stratified shear-layer verification suite.
!>
!> Verifies the Miles-Howard stability theorem (1961):
!>   1. Subcritical Ri = 0.04 < 1/4: vertical kinetic energy E_v grows > 10x
!>      as breaking cat's-eye billows roll up, with div_sf <= 1e-5.
!>   2. Supercritical Ri = 0.60 > 1/4: buoyancy stratification suppresses shear
!>      roll-up (E_v remains strongly suppressed vs subcritical run).
!>   3. Bitwise determinism and invalid-argument rejection.
program check_kh
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_kh, only: kh_sim_t, kh_diag_t, kh_init, kh_destroy, &
       kh_init_shear, kh_step, kh_diagnostics, kh_checksum
  implicit none

  integer :: failures

  failures = 0
  call test_miles_howard_threshold()
  call test_kh_determinism_and_guards()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_kh: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_kh: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_miles_howard_threshold()
    type(kh_sim_t) :: s_uns, s_stb
    type(kh_diag_t) :: d0_u, d0_s, du, ds
    type(status_t) :: st
    real(dp) :: peak_u, peak_s, ratio_u, ratio_s, max_div
    integer :: step

    ! Unstable subcritical shear (Ri = 0.04 < 0.25) vs stable supercritical (Ri = 0.60 > 0.25).
    call kh_init(s_uns, 64, 48, 0.04_dp, 0.008_sp, st, nu=2.0e-4_sp, delta=0.045_dp, seed=42_i64)
    call expect(status_is_ok(st), 'kh_init subcritical Ri=0.04')
    call kh_init(s_stb, 64, 48, 0.60_dp, 0.008_sp, st, nu=2.0e-4_sp, delta=0.045_dp, seed=42_i64)
    call expect(status_is_ok(st), 'kh_init supercritical Ri=0.60')

    call kh_init_shear(s_uns, eps_amp=0.015_dp, wave_m=2, seed=42_i64)
    call kh_init_shear(s_stb, eps_amp=0.015_dp, wave_m=2, seed=42_i64)

    d0_u = kh_diagnostics(s_uns)
    d0_s = kh_diagnostics(s_stb)
    peak_u = d0_u%ke_vert
    peak_s = d0_s%ke_vert
    max_div = 0.0_dp

    do step = 1, 140
      call kh_step(s_uns)
      call kh_step(s_stb)
      du = kh_diagnostics(s_uns)
      ds = kh_diagnostics(s_stb)
      if (du%ke_vert > peak_u) peak_u = du%ke_vert
      if (ds%ke_vert > peak_s) peak_s = ds%ke_vert
      max_div = max(max_div, du%div_sf, ds%div_sf)
    end do

    ratio_u = peak_u / max(1.0e-18_dp, d0_u%ke_vert)
    ratio_s = peak_s / max(1.0e-18_dp, d0_s%ke_vert)
    write(output_unit, '(a,f7.2,a,f6.2,a,es9.2)') &
         '[Miles-Howard 64x48] E_v growth: Ri=0.04 -> ', ratio_u, &
         'x  |  Ri=0.60 -> ', ratio_s, 'x  div_sf=', max_div

    call expect(ratio_u >= 10.0_dp, 'subcritical Ri=0.04 < 1/4 grows E_v >= 10x (KH billow rollup)')
    call expect(ratio_s <= 2.5_dp, 'supercritical Ri=0.60 > 1/4 remains stabilized (E_v <= 2.5x)')
    call expect(ratio_u > 6.0_dp * ratio_s, 'Miles-Howard contrast between Ri=0.04 and Ri=0.60 > 6x')
    call expect(max_div <= 1.0e-5_dp, 'doubly periodic KH projection div_sf <= 1e-5')

    call kh_destroy(s_uns)
    call kh_destroy(s_stb)
  end subroutine test_miles_howard_threshold

  subroutine test_kh_determinism_and_guards()
    type(kh_sim_t) :: s1, s2, sbad
    type(status_t) :: st
    integer :: step

    call kh_init(sbad, 15, 16, 0.04_dp, 0.01_sp, st)
    call expect(.not. status_is_ok(st), 'kh_init rejects odd nx')
    call kh_init(sbad, 16, 16, -0.1_dp, 0.01_sp, st)
    call expect(.not. status_is_ok(st), 'kh_init rejects negative Ri')

    call kh_init(s1, 32, 24, 0.04_dp, 0.008_sp, st, seed=77_i64)
    call kh_init(s2, 32, 24, 0.04_dp, 0.008_sp, st, seed=77_i64)
    call kh_init_shear(s1, seed=77_i64)
    call kh_init_shear(s2, seed=77_i64)
    do step = 1, 20
      call kh_step(s1)
      call kh_step(s2)
    end do
    call expect(kh_checksum(s1) == kh_checksum(s2), 'KH solver is bitwise deterministic')
    call kh_destroy(s1)
    call kh_destroy(s2)
  end subroutine test_kh_determinism_and_guards

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_kh
