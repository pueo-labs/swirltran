!> Wave 22 verification suite for planetary geostrophic turbulence & Jupiter zonal jets:
!>   1. Exact spectral biharmonic hyperviscosity + Ekman damping eigenmode oracle
!>   2. Spontaneous Rhines (1975) zonostrophic jet emergence from isotropic turbulence
!>      (beta > 0 surges E_u/E_total cleanly above beta = 0 isotropic control)
!>   3. Great Red Spot coherent banded simulation finiteness & bit-exact determinism.
program check_jupiter
  use, intrinsic :: iso_fortran_env, only: output_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_jupiter, only: jupiter_sim_t, jupiter_diag_t, &
       jupiter_init, jupiter_destroy, jupiter_init_eigenmode, &
       jupiter_init_isotropic, jupiter_init_great_red_spot, &
       jupiter_step, jupiter_diagnostics, jupiter_checksum
  implicit none

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp
  integer :: failures

  failures = 0
  call test_exact_biharmonic_damping()
  call test_rossby_wave_dispersion_and_odd_dft()
  call test_rhines_1975_zonal_jet_emergence()
  call test_great_red_spot_determinism()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_jupiter: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_jupiter: ', failures, ' failed'
    error stop 1
  end if

contains

  !> Single Fourier eigenmode cos(mx*x)*cos(my*y) with beta=0 has J(psi,zeta)==0,
  !> so it must decay by exact factor exp(-(r_drag + nu4 * K^4) * T).
  subroutine test_exact_biharmonic_damping()
    type(jupiter_sim_t) :: sim
    type(status_t) :: st
    integer, parameter :: N = 32
    real(dp) :: r_d, nu4, dt, h, kx2, ky2, k2, t_tot, amp0, amp1, expected, rel_err
    integer :: step

    r_d = 0.05_dp
    nu4 = 2.0e-4_dp
    dt = 0.01_dp
    call jupiter_init(sim, N, N, 2.0_dp * PI_DP, 0.0_dp, r_d, nu4, dt, st)
    call expect(status_is_ok(st), 'jupiter_init succeeds for biharmonic eigenmode oracle')
    if (.not. status_is_ok(st)) return

    amp0 = 2.0_dp
    call jupiter_init_eigenmode(sim, mx=3, my=2, amp=amp0)
    do step = 1, 50
      call jupiter_step(sim)
    end do

    h = 2.0_dp * PI_DP / real(N, dp)
    kx2 = 4.0_dp * sin(PI_DP * 3.0_dp / real(N, dp))**2 / (h * h)
    ky2 = 4.0_dp * sin(PI_DP * 2.0_dp / real(N, dp))**2 / (h * h)
    k2 = kx2 + ky2
    t_tot = 50.0_dp * dt
    expected = amp0 * exp(-(r_d + nu4 * k2 * k2) * t_tot)
    amp1 = sim%zeta(1, 1)
    rel_err = abs(amp1 - expected) / expected

    write(output_unit, '(a,f9.6,a,f9.6,a,es9.2)') &
         '[Jupiter biharmonic oracle] amp=', amp1, '  exact=', expected, '  rel_err=', rel_err
    call expect(rel_err <= 1.0e-10_dp, &
         'spectral biharmonic + Ekman damping matches exact exponential to <= 1e-10')
    call jupiter_destroy(sim)
  end subroutine test_exact_biharmonic_damping

  !> Exact discrete Rossby wave dispersion oracle on an odd-dimension grid (31x29):
  !> verifies odd-n real-DFT orthonormality AND linear phase propagation
  !> omega = -beta * (sin(kx*h)/h) / K^2 for a small-amplitude planetary wave.
  subroutine test_rossby_wave_dispersion_and_odd_dft()
    type(jupiter_sim_t) :: sim
    type(status_t) :: st
    integer, parameter :: NX = 31, NY = 29
    real(dp) :: beta_v, dt, h, kx_d, kx2, ky2, omega, t_tot, x, y, err_max, z_ex
    real(dp) :: gram_x(NX, NX), gram_y(NY, NY), ortho_err
    integer :: i, j, step

    beta_v = 12.0_dp
    dt = 0.01_dp
    call jupiter_init(sim, NX, NY, 2.0_dp * PI_DP, beta_v, 0.0_dp, 0.0_dp, dt, st)
    call expect(status_is_ok(st), 'jupiter_init succeeds on odd grid (31x29)')
    if (.not. status_is_ok(st)) return

    ! Verify odd-n orthonormal DFT basis T * T^T = I.
    gram_x = matmul(sim%tx, transpose(sim%tx))
    gram_y = matmul(sim%ty, transpose(sim%ty))
    do i = 1, NX; gram_x(i, i) = gram_x(i, i) - 1.0_dp; end do
    do j = 1, NY; gram_y(j, j) = gram_y(j, j) - 1.0_dp; end do
    ortho_err = max(maxval(abs(gram_x)), maxval(abs(gram_y)))
    call expect(ortho_err <= 1.0e-13_dp, 'odd-n real-DFT basis matrices are orthonormal to <= 1e-13')

    ! Seed small-amplitude Rossby wave (amp = 1e-5 so nonlinear J ~ 1e-10).
    call jupiter_init_eigenmode(sim, mx=2, my=1, amp=1.0e-5_dp)
    do step = 1, 60
      call jupiter_step(sim)
    end do

    h = sim%h
    kx_d = sin(2.0_dp * PI_DP * 2.0_dp / real(NX, dp)) / h
    kx2 = 4.0_dp * sin(PI_DP * 2.0_dp / real(NX, dp))**2 / (h * h)
    ky2 = 4.0_dp * sin(PI_DP * 1.0_dp / real(NY, dp))**2 / (h * h)
    omega = -beta_v * kx_d / (kx2 + ky2)
    t_tot = 60.0_dp * dt

    err_max = 0.0_dp
    do j = 1, NY
      y = real(j - 1, dp) * h
      do i = 1, NX
        x = real(i - 1, dp) * h
        z_ex = 1.0e-5_dp * cos(2.0_dp * PI_DP * 2.0_dp * x / sim%lx - omega * t_tot) * &
                           cos(2.0_dp * PI_DP * 1.0_dp * y / sim%ly)
        err_max = max(err_max, abs(sim%zeta(i, j) - z_ex))
      end do
    end do
    write(output_unit, '(a,es9.2,a,es9.2)') &
         '[Jupiter Rossby 31x29] ortho_err=', ortho_err, '  phase_rel_err=', err_max / 1.0e-5_dp
    call expect(err_max / 1.0e-5_dp <= 1.0e-4_dp, &
         'linear Rossby wave propagates westward at exact discrete dispersion speed')
    call jupiter_destroy(sim)
  end subroutine test_rossby_wave_dispersion_and_odd_dft

  !> Rhines (1975) zonostrophic turbulence test: starting from identical isotropic
  !> random-phase eddies (E_u/E_total ~ 0.50), beta > 0 spontaneously organizes
  !> energy into alternating East-West zonal jets (higher zonal_frac than beta = 0).
  subroutine test_rhines_1975_zonal_jet_emergence()
    type(jupiter_sim_t) :: s_beta, s_iso
    type(jupiter_diag_t) :: d0, d_beta, d_iso
    type(status_t) :: st
    integer :: step

    call jupiter_init(s_beta, 48, 48, 2.0_dp * PI_DP, 45.0_dp, 0.0_dp, 1.5e-5_dp, 0.008_dp, st)
    call expect(status_is_ok(st), 'jupiter_init(beta=45) succeeds for Rhines jet oracle')
    if (.not. status_is_ok(st)) return
    call jupiter_init(s_iso, 48, 48, 2.0_dp * PI_DP, 0.0_dp, 0.0_dp, 1.5e-5_dp, 0.008_dp, st)
    call expect(status_is_ok(st), 'jupiter_init(beta=0) succeeds for isotropic control')
    if (.not. status_is_ok(st)) then
      call jupiter_destroy(s_beta); return
    end if

    call jupiter_init_isotropic(s_beta, 777_i64, 1.4_dp)
    call jupiter_init_isotropic(s_iso, 777_i64, 1.4_dp)
    call jupiter_diagnostics(s_beta, d0)

    do step = 1, 420
      call jupiter_step(s_beta)
      call jupiter_step(s_iso)
    end do
    call jupiter_diagnostics(s_beta, d_beta)
    call jupiter_diagnostics(s_iso, d_iso)

    write(output_unit, '(a,f5.3,a,f5.3,a,f5.3,a,f5.2)') &
         '[Rhines 1975 48x48] zonal_frac: init=', d0%zonal_frac, &
         '  beta=45 -> ', d_beta%zonal_frac, '  beta=0 -> ', d_iso%zonal_frac, &
         '  k_Rhines=', d_beta%k_rhines

    call expect(abs(d0%zonal_frac - 0.5_dp) <= 0.12_dp, &
         'initial random turbulence is nearly isotropic (zonal_frac ~ 0.50)')
    call expect(d_beta%zonal_frac > d_iso%zonal_frac + 0.08_dp .and. d_beta%zonal_frac >= 0.60_dp, &
         'Rhines beta-plane spontaneously channels turbulence into East-West zonal jets')
    call expect(d_beta%k_rhines > 2.0_dp .and. d_beta%k_rhines < 12.0_dp, &
         'computed Rhines wavenumber k_beta falls in resolved planetary jet band')
    call jupiter_destroy(s_beta)
    call jupiter_destroy(s_iso)
  end subroutine test_rhines_1975_zonal_jet_emergence

  !> Great Red Spot banded simulation is strictly finite and bit-exact across runs.
  subroutine test_great_red_spot_determinism()
    type(jupiter_sim_t) :: a, b
    type(jupiter_diag_t) :: dg
    type(status_t) :: st
    integer(i64) :: ca, cb
    integer :: step

    call jupiter_init(a, 64, 40, 2.0_dp * PI_DP, 28.0_dp, 0.01_dp, 1.5e-5_dp, 0.006_dp, st)
    call expect(status_is_ok(st), 'jupiter_init(a) succeeds for GRS determinism')
    if (.not. status_is_ok(st)) return
    call jupiter_init(b, 64, 40, 2.0_dp * PI_DP, 28.0_dp, 0.01_dp, 1.5e-5_dp, 0.006_dp, st)
    call expect(status_is_ok(st), 'jupiter_init(b) succeeds for GRS determinism')
    if (.not. status_is_ok(st)) then
      call jupiter_destroy(a); return
    end if

    call jupiter_init_great_red_spot(a, 42_i64)
    call jupiter_init_great_red_spot(b, 42_i64)
    do step = 1, 80
      call jupiter_step(a)
      call jupiter_step(b)
    end do
    ca = jupiter_checksum(a)
    cb = jupiter_checksum(b)
    call jupiter_diagnostics(a, dg)

    call expect(ca == cb, 'Jupiter Great Red Spot simulation is bit-exact across runs')
    call expect(all(ieee_is_finite(a%zeta)) .and. dg%zonal_frac > 0.65_dp .and. dg%ke_total > 0.1_dp, &
         'Jupiter GRS + zonal jets remain finite, energetic, and strongly zonal')
    call jupiter_destroy(a)
    call jupiter_destroy(b)
  end subroutine test_great_red_spot_determinism

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_jupiter
