! Standalone 1D Information Geometric Regularization (IGR) vs inline branch-free
! MUSCL-HLLC probe on a 4096-cell real32 Sod shock tube (Issue #122 first check).
!
! Build and run:
!   gfortran -std=f2018 -O3 -fopt-info-vec-optimized experiments/euler/igr_1d_probe.f90 -o /tmp/igr_1d_gcc && /tmp/igr_1d_gcc
!   flang -O3 -Rpass=loop-vectorize experiments/euler/igr_1d_probe.f90 -o /tmp/igr_1d_flang && /tmp/igr_1d_flang
program igr_1d_probe
  use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64, i64 => int64
  implicit none

  real(sp), parameter :: GAMMA_SP = 1.4_sp
  real(sp), parameter :: GM1_SP   = 0.4_sp
  real(sp), parameter :: RHO_MIN  = 1.0e-6_sp
  real(sp), parameter :: P_MIN    = 1.0e-6_sp
  integer, parameter  :: N_BENCH  = 4096
  integer, parameter  :: N_STEPS  = 1000
  integer, parameter  :: N_REPS   = 5

  real(dp) :: mcups_hllc, mcups_igr5, mcups_igr10
  real(dp) :: l1_hllc_128, l1_igr5_128, l1_igr10_128
  real(dp) :: l1_hllc_4096, l1_igr5_4096, l1_igr10_4096
  integer :: sw_128, sw_256, sw_512, sw_1024

  print '(a)', '=== Issue #122 First Check: 1D IGR vs Inline Branch-Free MUSCL-HLLC (real32) ==='

  call bench_1d_hllc(N_BENCH, N_STEPS, N_REPS, mcups_hllc)
  call bench_1d_igr(N_BENCH, N_STEPS, N_REPS, 5, 5.0_sp, mcups_igr5)
  call bench_1d_igr(N_BENCH, N_STEPS, N_REPS, 10, 5.0_sp, mcups_igr10)

  call sod_accuracy_hllc(128, l1_hllc_128)
  call sod_accuracy_igr(128, 5, 5.0_sp, l1_igr5_128)
  call sod_accuracy_igr(128, 10, 5.0_sp, l1_igr10_128)

  call sod_accuracy_hllc(N_BENCH, l1_hllc_4096)
  call sod_accuracy_igr(N_BENCH, 5, 5.0_sp, l1_igr5_4096)
  call sod_accuracy_igr(N_BENCH, 10, 5.0_sp, l1_igr10_4096)

  call jacobi_sweep_scaling(128, 5.0_sp, sw_128)
  call jacobi_sweep_scaling(256, 5.0_sp, sw_256)
  call jacobi_sweep_scaling(512, 5.0_sp, sw_512)
  call jacobi_sweep_scaling(1024, 5.0_sp, sw_1024)

  print '(a,f9.2,a)', 'HLLC  (inline branch-free) 4096x1000: ', mcups_hllc, ' MCUPS'
  print '(a,f9.2,a,f6.3,a)', 'IGR-5 (5 Jacobi sweeps)    4096x1000: ', mcups_igr5, &
    ' MCUPS  ratio=', mcups_igr5 / max(mcups_hllc, 1.0e-9_dp), 'x'
  print '(a,f9.2,a,f6.3,a)', 'IGR-10(10 Jacobi sweeps)   4096x1000: ', mcups_igr10, &
    ' MCUPS  ratio=', mcups_igr10 / max(mcups_hllc, 1.0e-9_dp), 'x'
  print '(a,es10.3,a,es10.3,a,es10.3)', 'Sod t=0.20 L1(128)  HLLC=', l1_hllc_128, &
    '  IGR-5=', l1_igr5_128, '  IGR-10=', l1_igr10_128
  print '(a,es10.3,a,es10.3,a,es10.3)', 'Sod t=0.20 L1(4096) HLLC=', l1_hllc_4096, &
    '  IGR-5=', l1_igr5_4096, '  IGR-10=', l1_igr10_4096
  print '(a,4(i4,1x))', 'Warm-started Jacobi sweeps to rel_res<1e-4 (N=128,256,512,1024): ', &
    sw_128, sw_256, sw_512, sw_1024

contains

  subroutine init_sod_1d(n, r, mx, e, sig)
    integer, intent(in) :: n
    real(sp), intent(out) :: r(n), mx(n), e(n), sig(n)
    integer :: i
    real(sp) :: x, rho, p
    do i = 1, n
      x = (real(i, sp) - 0.5_sp) / real(n, sp)
      if (x < 0.5_sp) then
        rho = 1.0_sp
        p = 1.0_sp
      else
        rho = 0.125_sp
        p = 0.1_sp
      end if
      r(i) = rho
      mx(i) = 0.0_sp
      e(i) = p / GM1_SP
      sig(i) = 0.0_sp
    end do
  end subroutine init_sod_1d

  subroutine step_1d_hllc(n, dt, dx, r, mx, e, r0, mx0, e0, &
                          rg, ug, pg, fr, fmx, fe)
    integer, intent(in) :: n
    real(sp), intent(in) :: dt, dx
    real(sp), intent(inout) :: r(n), mx(n), e(n)
    real(sp), intent(inout) :: r0(n), mx0(n), e0(n)
    real(sp), intent(inout) :: rg(0:n+3), ug(0:n+3), pg(0:n+3)
    real(sp), intent(inout) :: fr(0:n), fmx(0:n), fe(0:n)
    integer :: i
    real(sp) :: inv_dx

    inv_dx = dt / dx
    do i = 1, n
      r0(i) = r(i); mx0(i) = mx(i); e0(i) = e(i)
    end do

    call hllc_stage(n, inv_dx, r, mx, e, r, mx, e, rg, ug, pg, fr, fmx, fe)
    call hllc_stage(n, inv_dx, r, mx, e, r, mx, e, rg, ug, pg, fr, fmx, fe)

    do i = 1, n
      r(i)  = 0.5_sp * (r0(i)  + r(i))
      mx(i) = 0.5_sp * (mx0(i) + mx(i))
      e(i)  = 0.5_sp * (e0(i)  + e(i))
    end do
  end subroutine step_1d_hllc

  subroutine hllc_stage(n, inv_dx, r_in, mx_in, e_in, r_out, mx_out, e_out, &
                        rg, ug, pg, fr, fmx, fe)
    integer, intent(in) :: n
    real(sp), intent(in) :: inv_dx
    real(sp), intent(in) :: r_in(n), mx_in(n), e_in(n)
    real(sp), intent(out) :: r_out(n), mx_out(n), e_out(n)
    real(sp), intent(inout) :: rg(0:n+3), ug(0:n+3), pg(0:n+3)
    real(sp), intent(inout) :: fr(0:n), fmx(0:n), fe(0:n)
    integer :: i
    real(sp) :: rho_c, uu, pp, a, b, c, srL, suL, spL, srR, suR, spR
    real(sp) :: rL, uL, pL, rR, uR, pR, cL, cR, sL, sR, sS
    real(sp) :: eL, eR, fL1, fL2, fL3, fR1, fR2, fR3
    real(sp) :: denom, facL, facR, eSL, eSR, fSL1, fSL2, fSL3, fSR1, fSR2, fSR3
    real(sp) :: wL, wSL, wSR, wR, m1, m2, m3

    do i = 1, n
      rho_c = max(r_in(i), RHO_MIN)
      uu = mx_in(i) / rho_c
      pp = max(GM1_SP * (e_in(i) - 0.5_sp * rho_c * uu * uu), P_MIN)
      rg(i + 1) = rho_c
      ug(i + 1) = uu
      pg(i + 1) = pp
    end do
    rg(1) = rg(2); rg(0) = rg(2)
    ug(1) = ug(2); ug(0) = ug(2)
    pg(1) = pg(2); pg(0) = pg(2)
    rg(n + 2) = rg(n + 1); rg(n + 3) = rg(n + 1)
    ug(n + 2) = ug(n + 1); ug(n + 3) = ug(n + 1)
    pg(n + 2) = pg(n + 1); pg(n + 3) = pg(n + 1)

    do i = 0, n
      a = 1.5_sp * (rg(i + 1) - rg(i)); b = 0.5_sp * (rg(i + 2) - rg(i)); c = 1.5_sp * (rg(i + 2) - rg(i + 1))
      srL = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) &
          + max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
      a = 1.5_sp * (ug(i + 1) - ug(i)); b = 0.5_sp * (ug(i + 2) - ug(i)); c = 1.5_sp * (ug(i + 2) - ug(i + 1))
      suL = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) &
          + max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
      a = 1.5_sp * (pg(i + 1) - pg(i)); b = 0.5_sp * (pg(i + 2) - pg(i)); c = 1.5_sp * (pg(i + 2) - pg(i + 1))
      spL = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) &
          + max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))

      a = 1.5_sp * (rg(i + 2) - rg(i + 1)); b = 0.5_sp * (rg(i + 3) - rg(i + 1)); c = 1.5_sp * (rg(i + 3) - rg(i + 2))
      srR = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) &
          + max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
      a = 1.5_sp * (ug(i + 2) - ug(i + 1)); b = 0.5_sp * (ug(i + 3) - ug(i + 1)); c = 1.5_sp * (ug(i + 3) - ug(i + 2))
      suR = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) &
          + max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))
      a = 1.5_sp * (pg(i + 2) - pg(i + 1)); b = 0.5_sp * (pg(i + 3) - pg(i + 1)); c = 1.5_sp * (pg(i + 3) - pg(i + 2))
      spR = min(max(a, 0.0_sp), min(max(b, 0.0_sp), max(c, 0.0_sp))) &
          + max(min(a, 0.0_sp), max(min(b, 0.0_sp), min(c, 0.0_sp)))

      rL = max(rg(i + 1) + 0.5_sp * srL, RHO_MIN)
      uL = ug(i + 1) + 0.5_sp * suL
      pL = max(pg(i + 1) + 0.5_sp * spL, P_MIN)
      rR = max(rg(i + 2) - 0.5_sp * srR, RHO_MIN)
      uR = ug(i + 2) - 0.5_sp * suR
      pR = max(pg(i + 2) - 0.5_sp * spR, P_MIN)

      cL = sqrt(GAMMA_SP * pL / rL)
      cR = sqrt(GAMMA_SP * pR / rR)
      sL = min(uL - cL, uR - cR)
      sR = max(uL + cL, uR + cR)

      eL = pL / GM1_SP + 0.5_sp * rL * uL * uL
      eR = pR / GM1_SP + 0.5_sp * rR * uR * uR
      fL1 = rL * uL; fL2 = rL * uL * uL + pL; fL3 = (eL + pL) * uL
      fR1 = rR * uR; fR2 = rR * uR * uR + pR; fR3 = (eR + pR) * uR

      denom = rL * (sL - uL) - rR * (sR - uR)
      denom = sign(max(1.0e-12_sp, abs(denom)), denom)
      sS = (pR - pL + rL * uL * (sL - uL) - rR * uR * (sR - uR)) / denom

      denom = sL - sS; denom = sign(max(1.0e-12_sp, abs(denom)), denom)
      facL = rL * (sL - uL) / denom
      denom = sR - sS; denom = sign(max(1.0e-12_sp, abs(denom)), denom)
      facR = rR * (sR - uR) / denom

      denom = rL * (sL - uL); denom = sign(max(1.0e-12_sp, abs(denom)), denom)
      eSL = facL * (eL / rL + (sS - uL) * (sS + pL / denom))
      denom = rR * (sR - uR); denom = sign(max(1.0e-12_sp, abs(denom)), denom)
      eSR = facR * (eR / rR + (sS - uR) * (sS + pR / denom))

      fSL1 = fL1 + sL * (facL - rL)
      fSL2 = fL2 + sL * (facL * sS - rL * uL)
      fSL3 = fL3 + sL * (eSL - eL)
      fSR1 = fR1 + sR * (facR - rR)
      fSR2 = fR2 + sR * (facR * sS - rR * uR)
      fSR3 = fR3 + sR * (eSR - eR)

      m1 = 0.5_sp + sign(0.5_sp, sL + 0.0_sp)
      m2 = 0.5_sp + sign(0.5_sp, sS + 0.0_sp)
      m3 = 0.5_sp + sign(0.5_sp, sR + 0.0_sp)
      wL  = m1
      wSL = (1.0_sp - m1) * m2
      wSR = (1.0_sp - m1) * (1.0_sp - m2) * m3
      wR  = (1.0_sp - m1) * (1.0_sp - m2) * (1.0_sp - m3)

      fr(i)  = wL * fL1 + wSL * fSL1 + wSR * fSR1 + wR * fR1
      fmx(i) = wL * fL2 + wSL * fSL2 + wSR * fSR2 + wR * fR2
      fe(i)  = wL * fL3 + wSL * fSL3 + wSR * fSR3 + wR * fR3
    end do

    do i = 1, n
      r_out(i)  = max(r_in(i)  - inv_dx * (fr(i)  - fr(i - 1)), RHO_MIN)
      mx_out(i) =     mx_in(i) - inv_dx * (fmx(i) - fmx(i - 1))
      e_out(i)  = max(e_in(i)  - inv_dx * (fe(i)  - fe(i - 1)), P_MIN / GM1_SP)
    end do
  end subroutine hllc_stage

  subroutine step_1d_igr(n, dt, dx, nsweeps, alpha_c, r, mx, e, sig, &
                         r0, mx0, e0, rg, ug, pg, irg, sg, sgt, rhs, fr, fmx, fe)
    integer, intent(in) :: n, nsweeps
    real(sp), intent(in) :: dt, dx, alpha_c
    real(sp), intent(inout) :: r(n), mx(n), e(n), sig(n)
    real(sp), intent(inout) :: r0(n), mx0(n), e0(n)
    real(sp), intent(inout) :: rg(0:n+3), ug(0:n+3), pg(0:n+3), irg(0:n+3)
    real(sp), intent(inout) :: sg(0:n+3), sgt(0:n+3), rhs(0:n+3)
    real(sp), intent(inout) :: fr(0:n), fmx(0:n), fe(0:n)
    integer :: i
    real(sp) :: inv_dx

    inv_dx = dt / dx
    do i = 1, n
      r0(i) = r(i); mx0(i) = mx(i); e0(i) = e(i)
    end do

    call igr_stage(n, inv_dx, dx, nsweeps, alpha_c, r, mx, e, sig, r, mx, e, &
                   rg, ug, pg, irg, sg, sgt, rhs, fr, fmx, fe)
    call igr_stage(n, inv_dx, dx, nsweeps, alpha_c, r, mx, e, sig, r, mx, e, &
                   rg, ug, pg, irg, sg, sgt, rhs, fr, fmx, fe)

    do i = 1, n
      r(i)  = 0.5_sp * (r0(i)  + r(i))
      mx(i) = 0.5_sp * (mx0(i) + mx(i))
      e(i)  = 0.5_sp * (e0(i)  + e(i))
    end do
  end subroutine step_1d_igr

  subroutine igr_stage(n, inv_dx, dx, nsweeps, alpha_c, r_in, mx_in, e_in, sig, &
                       r_out, mx_out, e_out, rg, ug, pg, irg, sg, sgt, rhs, fr, fmx, fe)
    integer, intent(in) :: n, nsweeps
    real(sp), intent(in) :: inv_dx, dx, alpha_c
    real(sp), intent(in) :: r_in(n), mx_in(n), e_in(n)
    real(sp), intent(inout) :: sig(n)
    real(sp), intent(out) :: r_out(n), mx_out(n), e_out(n)
    real(sp), intent(inout) :: rg(0:n+3), ug(0:n+3), pg(0:n+3), irg(0:n+3)
    real(sp), intent(inout) :: sg(0:n+3), sgt(0:n+3), rhs(0:n+3)
    real(sp), intent(inout) :: fr(0:n), fmx(0:n), fe(0:n)
    integer :: i, k
    real(sp) :: rho_c, uu, pp, ux, irL, irR, diag
    real(sp) :: rL, uL, pL, sL_v, rR, uR, pR, sR_v
    real(sp) :: eL, eR, cL, cR, amax
    real(sp) :: fL1, fL2, fL3, fR1, fR2, fR3

    ! 1. Primitives + inverse density + warm-start Sigma
    do i = 1, n
      rho_c = max(r_in(i), RHO_MIN)
      uu = mx_in(i) / rho_c
      pp = max(GM1_SP * (e_in(i) - 0.5_sp * rho_c * uu * uu), P_MIN)
      rg(i + 1) = rho_c
      irg(i + 1) = 1.0_sp / rho_c
      ug(i + 1) = uu
      pg(i + 1) = pp
      sg(i + 1) = sig(i)
    end do
    rg(1) = rg(2); rg(0) = rg(2)
    irg(1) = irg(2); irg(0) = irg(2)
    ug(1) = ug(2); ug(0) = ug(2)
    pg(1) = pg(2); pg(0) = pg(2)
    sg(1) = sg(2); sg(0) = sg(2)
    rg(n + 2) = rg(n + 1); rg(n + 3) = rg(n + 1)
    irg(n + 2) = irg(n + 1); irg(n + 3) = irg(n + 1)
    ug(n + 2) = ug(n + 1); ug(n + 3) = ug(n + 1)
    pg(n + 2) = pg(n + 1); pg(n + 3) = pg(n + 1)
    sg(n + 2) = sg(n + 1); sg(n + 3) = sg(n + 1)

    ! 2. Source term: rhs_i = 2 * alpha * (du/dx)^2 = 0.5 * alpha_c * (u_{i+1} - u_{i-1})^2
    !    Note: alpha = alpha_c * dx^2, so alpha / dx^2 = alpha_c (grid-normalized).
    do i = 2, n + 1
      ux = 0.5_sp * (ug(i + 1) - ug(i - 1))
      rhs(i) = 2.0_sp * alpha_c * ux * ux
    end do

    ! 3. Warm-started Jacobi sweeps for:
    !    irg_i * Sigma_i - alpha_c * (irR*(Sigma_{i+1}-Sigma_i) - irL*(Sigma_i-Sigma_{i-1})) = rhs_i
    do k = 1, nsweeps
      sg(1) = sg(2)
      sg(n + 2) = sg(n + 1)
      do i = 2, n + 1
        irL = 0.5_sp * (irg(i - 1) + irg(i))
        irR = 0.5_sp * (irg(i)     + irg(i + 1))
        diag = irg(i) + alpha_c * (irL + irR)
        sgt(i) = (rhs(i) + alpha_c * (irL * sg(i - 1) + irR * sg(i + 1))) / diag
      end do
      do i = 2, n + 1
        sg(i) = sgt(i)
      end do
    end do
    sg(1) = sg(2); sg(0) = sg(2)
    sg(n + 2) = sg(n + 1); sg(n + 3) = sg(n + 1)
    do i = 1, n
      sig(i) = sg(i + 1)
    end do

    ! 4. Unlimited linear reconstruction + local Lax-Friedrichs flux with p_eff = p + Sigma
    do i = 0, n
      rL   = max(rg(i + 1) + 0.25_sp * (rg(i + 2) - rg(i)), RHO_MIN)
      uL   = ug(i + 1) + 0.25_sp * (ug(i + 2) - ug(i))
      pL   = max(pg(i + 1) + 0.25_sp * (pg(i + 2) - pg(i)), P_MIN)
      sL_v = max(sg(i + 1) + 0.25_sp * (sg(i + 2) - sg(i)), 0.0_sp)

      rR   = max(rg(i + 2) - 0.25_sp * (rg(i + 3) - rg(i + 1)), RHO_MIN)
      uR   = ug(i + 2) - 0.25_sp * (ug(i + 3) - ug(i + 1))
      pR   = max(pg(i + 2) - 0.25_sp * (pg(i + 3) - pg(i + 1)), P_MIN)
      sR_v = max(sg(i + 2) - 0.25_sp * (sg(i + 3) - sg(i + 1)), 0.0_sp)

      eL = pL / GM1_SP + 0.5_sp * rL * uL * uL
      eR = pR / GM1_SP + 0.5_sp * rR * uR * uR
      cL = sqrt(GAMMA_SP * (pL + sL_v) / rL)
      cR = sqrt(GAMMA_SP * (pR + sR_v) / rR)
      amax = max(abs(uL) + cL, abs(uR) + cR)

      fL1 = rL * uL
      fL2 = rL * uL * uL + (pL + sL_v)
      fL3 = (eL + pL + sL_v) * uL

      fR1 = rR * uR
      fR2 = rR * uR * uR + (pR + sR_v)
      fR3 = (eR + pR + sR_v) * uR

      fr(i)  = 0.5_sp * (fL1 + fR1 - amax * (rR - rL))
      fmx(i) = 0.5_sp * (fL2 + fR2 - amax * (rR * uR - rL * uL))
      fe(i)  = 0.5_sp * (fL3 + fR3 - amax * (eR - eL))
    end do

    do i = 1, n
      r_out(i)  = max(r_in(i)  - inv_dx * (fr(i)  - fr(i - 1)), RHO_MIN)
      mx_out(i) =     mx_in(i) - inv_dx * (fmx(i) - fmx(i - 1))
      e_out(i)  = max(e_in(i)  - inv_dx * (fe(i)  - fe(i - 1)), P_MIN / GM1_SP)
    end do
  end subroutine igr_stage

  subroutine bench_1d_hllc(n, nsteps, nreps, med_mcups)
    integer, intent(in) :: n, nsteps, nreps
    real(dp), intent(out) :: med_mcups
    real(sp), allocatable :: r(:), mx(:), e(:), sig(:), r0(:), mx0(:), e0(:)
    real(sp), allocatable :: rg(:), ug(:), pg(:), fr(:), fmx(:), fe(:)
    real(dp) :: times(nreps), t0, t1, dx_s, dt_s
    integer(i64) :: c0, c1, crate
    integer :: rep, s

    allocate(r(n), mx(n), e(n), sig(n), r0(n), mx0(n), e0(n))
    allocate(rg(0:n+3), ug(0:n+3), pg(0:n+3), fr(0:n), fmx(0:n), fe(0:n))
    dx_s = 1.0_dp / real(n, dp)
    dt_s = 0.2_dp * dx_s / 2.5_dp
    call system_clock(count_rate=crate)

    ! Warmup
    call init_sod_1d(n, r, mx, e, sig)
    do s = 1, 10
      call step_1d_hllc(n, real(dt_s, sp), real(dx_s, sp), r, mx, e, r0, mx0, e0, &
                        rg, ug, pg, fr, fmx, fe)
    end do

    do rep = 1, nreps
      call init_sod_1d(n, r, mx, e, sig)
      call system_clock(c0)
      do s = 1, nsteps
        call step_1d_hllc(n, real(dt_s, sp), real(dx_s, sp), r, mx, e, r0, mx0, e0, &
                          rg, ug, pg, fr, fmx, fe)
      end do
      call system_clock(c1)
      t0 = real(c1 - c0, dp) / real(crate, dp)
      times(rep) = t0
    end do
    t1 = median_dp(times, nreps)
    med_mcups = real(n, dp) * real(nsteps, dp) / (t1 * 1.0e6_dp)
    if (sum(real(r, dp)) < 0.0_dp) print *, 'sink'
  end subroutine bench_1d_hllc

  subroutine bench_1d_igr(n, nsteps, nreps, nsweeps, alpha_c, med_mcups)
    integer, intent(in) :: n, nsteps, nreps, nsweeps
    real(sp), intent(in) :: alpha_c
    real(dp), intent(out) :: med_mcups
    real(sp), allocatable :: r(:), mx(:), e(:), sig(:), r0(:), mx0(:), e0(:)
    real(sp), allocatable :: rg(:), ug(:), pg(:), irg(:), sg(:), sgt(:), rhs(:)
    real(sp), allocatable :: fr(:), fmx(:), fe(:)
    real(dp) :: times(nreps), t0, t1, dx_s, dt_s
    integer(i64) :: c0, c1, crate
    integer :: rep, s

    allocate(r(n), mx(n), e(n), sig(n), r0(n), mx0(n), e0(n))
    allocate(rg(0:n+3), ug(0:n+3), pg(0:n+3), irg(0:n+3))
    allocate(sg(0:n+3), sgt(0:n+3), rhs(0:n+3), fr(0:n), fmx(0:n), fe(0:n))
    dx_s = 1.0_dp / real(n, dp)
    dt_s = 0.2_dp * dx_s / 2.5_dp
    call system_clock(count_rate=crate)

    call init_sod_1d(n, r, mx, e, sig)
    do s = 1, 10
      call step_1d_igr(n, real(dt_s, sp), real(dx_s, sp), nsweeps, alpha_c, r, mx, e, sig, &
                       r0, mx0, e0, rg, ug, pg, irg, sg, sgt, rhs, fr, fmx, fe)
    end do

    do rep = 1, nreps
      call init_sod_1d(n, r, mx, e, sig)
      call system_clock(c0)
      do s = 1, nsteps
        call step_1d_igr(n, real(dt_s, sp), real(dx_s, sp), nsweeps, alpha_c, r, mx, e, sig, &
                         r0, mx0, e0, rg, ug, pg, irg, sg, sgt, rhs, fr, fmx, fe)
      end do
      call system_clock(c1)
      t0 = real(c1 - c0, dp) / real(crate, dp)
      times(rep) = t0
    end do
    t1 = median_dp(times, nreps)
    med_mcups = real(n, dp) * real(nsteps, dp) / (t1 * 1.0e6_dp)
    if (sum(real(r, dp)) < 0.0_dp) print *, 'sink'
  end subroutine bench_1d_igr

  subroutine sod_accuracy_hllc(n, l1_rho)
    integer, intent(in) :: n
    real(dp), intent(out) :: l1_rho
    real(sp), allocatable :: r(:), mx(:), e(:), sig(:), r0(:), mx0(:), e0(:)
    real(sp), allocatable :: rg(:), ug(:), pg(:), fr(:), fmx(:), fe(:)
    real(dp) :: t, t_end, dx_d, dt_d, x, rho_ex, err_sum
    real(sp) :: smax, rr, uu, pp
    integer :: i

    allocate(r(n), mx(n), e(n), sig(n), r0(n), mx0(n), e0(n))
    allocate(rg(0:n+3), ug(0:n+3), pg(0:n+3), fr(0:n), fmx(0:n), fe(0:n))
    call init_sod_1d(n, r, mx, e, sig)
    dx_d = 1.0_dp / real(n, dp)
    t = 0.0_dp; t_end = 0.2_dp
    do while (t < t_end - 1.0e-12_dp)
      smax = 1.0e-6_sp
      do i = 1, n
        rr = max(r(i), RHO_MIN)
        uu = mx(i) / rr
        pp = max(GM1_SP * (e(i) - 0.5_sp * rr * uu * uu), P_MIN)
        smax = max(smax, abs(uu) + sqrt(GAMMA_SP * pp / rr))
      end do
      dt_d = min(0.4_dp * dx_d / real(smax, dp), t_end - t)
      call step_1d_hllc(n, real(dt_d, sp), real(dx_d, sp), r, mx, e, r0, mx0, e0, &
                        rg, ug, pg, fr, fmx, fe)
      t = t + dt_d
    end do
    err_sum = 0.0_dp
    do i = 1, n
      x = (real(i, dp) - 0.5_dp) * dx_d
      rho_ex = sod_exact_rho(x, t_end)
      err_sum = err_sum + abs(real(r(i), dp) - rho_ex) * dx_d
    end do
    l1_rho = err_sum
  end subroutine sod_accuracy_hllc

  subroutine sod_accuracy_igr(n, nsweeps, alpha_c, l1_rho)
    integer, intent(in) :: n, nsweeps
    real(sp), intent(in) :: alpha_c
    real(dp), intent(out) :: l1_rho
    real(sp), allocatable :: r(:), mx(:), e(:), sig(:), r0(:), mx0(:), e0(:)
    real(sp), allocatable :: rg(:), ug(:), pg(:), irg(:), sg(:), sgt(:), rhs(:)
    real(sp), allocatable :: fr(:), fmx(:), fe(:)
    real(dp) :: t, t_end, dx_d, dt_d, x, rho_ex, err_sum
    real(sp) :: smax, rr, uu, pp
    integer :: i

    allocate(r(n), mx(n), e(n), sig(n), r0(n), mx0(n), e0(n))
    allocate(rg(0:n+3), ug(0:n+3), pg(0:n+3), irg(0:n+3))
    allocate(sg(0:n+3), sgt(0:n+3), rhs(0:n+3), fr(0:n), fmx(0:n), fe(0:n))
    call init_sod_1d(n, r, mx, e, sig)
    dx_d = 1.0_dp / real(n, dp)
    t = 0.0_dp; t_end = 0.2_dp
    do while (t < t_end - 1.0e-12_dp)
      smax = 1.0e-6_sp
      do i = 1, n
        rr = max(r(i), RHO_MIN)
        uu = mx(i) / rr
        pp = max(GM1_SP * (e(i) - 0.5_sp * rr * uu * uu), P_MIN)
        smax = max(smax, abs(uu) + sqrt(GAMMA_SP * (pp + max(sig(i), 0.0_sp)) / rr))
      end do
      dt_d = min(0.3_dp * dx_d / real(smax, dp), t_end - t)
      call step_1d_igr(n, real(dt_d, sp), real(dx_d, sp), nsweeps, alpha_c, r, mx, e, sig, &
                       r0, mx0, e0, rg, ug, pg, irg, sg, sgt, rhs, fr, fmx, fe)
      t = t + dt_d
    end do
    err_sum = 0.0_dp
    do i = 1, n
      x = (real(i, dp) - 0.5_dp) * dx_d
      rho_ex = sod_exact_rho(x, t_end)
      err_sum = err_sum + abs(real(r(i), dp) - rho_ex) * dx_d
    end do
    l1_rho = err_sum
  end subroutine sod_accuracy_igr

  subroutine jacobi_sweep_scaling(n, alpha_c, max_sweeps)
    integer, intent(in) :: n
    real(sp), intent(in) :: alpha_c
    integer, intent(out) :: max_sweeps
    real(sp), allocatable :: r(:), mx(:), e(:), sig(:), r0(:), mx0(:), e0(:)
    real(sp), allocatable :: rg(:), ug(:), pg(:), irg(:), sg(:), sgt(:), rhs(:)
    real(sp), allocatable :: fr(:), fmx(:), fe(:)
    real(dp) :: dx_d, dt_d, res_n, rhs_n, rval
    real(sp) :: rr, uu, pp, ux, irL, irR, diag
    integer :: i, s, k

    allocate(r(n), mx(n), e(n), sig(n), r0(n), mx0(n), e0(n))
    allocate(rg(0:n+3), ug(0:n+3), pg(0:n+3), irg(0:n+3))
    allocate(sg(0:n+3), sgt(0:n+3), rhs(0:n+3), fr(0:n), fmx(0:n), fe(0:n))
    call init_sod_1d(n, r, mx, e, sig)
    dx_d = 1.0_dp / real(n, dp)
    dt_d = 0.2_dp * dx_d / 2.5_dp
    ! Advance 20 steps so shock and warm start are established
    do s = 1, 20
      call step_1d_igr(n, real(dt_d, sp), real(dx_d, sp), 20, alpha_c, r, mx, e, sig, &
                       r0, mx0, e0, rg, ug, pg, irg, sg, sgt, rhs, fr, fmx, fe)
    end do
    ! Take one more step's velocity field and count sweeps from warm start to rel_res < 1e-4
    do i = 1, n
      rr = max(r(i), RHO_MIN)
      irg(i + 1) = 1.0_sp / rr
      ug(i + 1) = mx(i) / rr
      sg(i + 1) = sig(i)
    end do
    irg(1) = irg(2); irg(n + 2) = irg(n + 1)
    ug(1) = ug(2); ug(n + 2) = ug(n + 1)
    sg(1) = sg(2); sg(n + 2) = sg(n + 1)
    rhs_n = 0.0_dp
    do i = 2, n + 1
      ux = 0.5_sp * (ug(i + 1) - ug(i - 1))
      rhs(i) = 2.0_sp * alpha_c * ux * ux
      rhs_n = rhs_n + real(rhs(i), dp)**2
    end do
    rhs_n = sqrt(max(rhs_n, 1.0e-30_dp))
    max_sweeps = 200
    do k = 1, 200
      sg(1) = sg(2); sg(n + 2) = sg(n + 1)
      do i = 2, n + 1
        irL = 0.5_sp * (irg(i - 1) + irg(i))
        irR = 0.5_sp * (irg(i)     + irg(i + 1))
        diag = irg(i) + alpha_c * (irL + irR)
        sgt(i) = (rhs(i) + alpha_c * (irL * sg(i - 1) + irR * sg(i + 1))) / diag
      end do
      sg(2:n+1) = sgt(2:n+1)
      sg(1) = sg(2); sg(n + 2) = sg(n + 1)
      res_n = 0.0_dp
      do i = 2, n + 1
        irL = 0.5_sp * (irg(i - 1) + irg(i))
        irR = 0.5_sp * (irg(i)     + irg(i + 1))
        rval = real(rhs(i) - (irg(i) * sg(i) - alpha_c * (irR * (sg(i + 1) - sg(i)) - irL * (sg(i) - sg(i - 1)))), dp)
        res_n = res_n + rval * rval
      end do
      if (sqrt(res_n) / rhs_n < 1.0e-4_dp) then
        max_sweeps = k
        exit
      end if
    end do
  end subroutine jacobi_sweep_scaling

  real(dp) function sod_exact_rho(x, t) result(rho)
    real(dp), intent(in) :: x, t
    real(dp), parameter :: g = 1.4_dp, rL = 1.0_dp, pL = 1.0_dp, rR = 0.125_dp, pR = 0.1_dp
    real(dp) :: cL, cR, pstar, ustar, f, df, aR, bR, s_sh, c_tail, r_sL, r_sR, xi
    integer :: it
    cL = sqrt(g * pL / rL); cR = sqrt(g * pR / rR)
    aR = 2.0_dp / ((g + 1.0_dp) * rR)
    bR = (g - 1.0_dp) / (g + 1.0_dp) * pR
    pstar = 0.3_dp
    do it = 1, 30
      f = (2.0_dp * cL / (g - 1.0_dp)) * ((pstar / pL)**((g - 1.0_dp) / (2.0_dp * g)) - 1.0_dp) &
        + (pstar - pR) * sqrt(aR / (pstar + bR))
      df = (1.0_dp / (rL * cL)) * (pstar / pL)**(-(g + 1.0_dp) / (2.0_dp * g)) &
         + sqrt(aR / (pstar + bR)) * (1.0_dp - 0.5_dp * (pstar - pR) / (pstar + bR))
      pstar = pstar - f / df
    end do
    ustar = (pstar - pR) * sqrt(aR / (pstar + bR))
    r_sL = rL * (pstar / pL)**(1.0_dp / g)
    r_sR = rR * ((pstar / pR + (g - 1.0_dp) / (g + 1.0_dp)) / ((g - 1.0_dp) / (g + 1.0_dp) * (pstar / pR) + 1.0_dp))
    c_tail = cL * (pstar / pL)**((g - 1.0_dp) / (2.0_dp * g))
    s_sh = cR * sqrt((g + 1.0_dp) / (2.0_dp * g) * (pstar / pR) + (g - 1.0_dp) / (2.0_dp * g))
    xi = (x - 0.5_dp) / max(t, 1.0e-12_dp)
    if (xi <= -cL) then
      rho = rL
    else if (xi <= ustar - c_tail) then
      rho = rL * (2.0_dp / (g + 1.0_dp) - (g - 1.0_dp) / ((g + 1.0_dp) * cL) * xi)**(2.0_dp / (g - 1.0_dp))
    else if (xi <= ustar) then
      rho = r_sL
    else if (xi <= s_sh) then
      rho = r_sR
    else
      rho = rR
    end if
  end function sod_exact_rho

  real(dp) function median_dp(arr, n) result(med)
    integer, intent(in) :: n
    real(dp), intent(in) :: arr(n)
    real(dp) :: tmp(n), v
    integer :: i, j
    tmp = arr
    do i = 2, n
      v = tmp(i)
      j = i - 1
      do while (j >= 1)
        if (tmp(j) <= v) exit
        tmp(j + 1) = tmp(j)
        j = j - 1
      end do
      tmp(j + 1) = v
    end do
    med = tmp((n + 1) / 2)
  end function median_dp

end program igr_1d_probe
