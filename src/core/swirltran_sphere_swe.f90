!> Wave 48 solver: Global Prognostic Spherical Shallow-Water Atmosphere (Kernel K23).
!>
!> Solves the nonlinear rotating shallow-water equations on the sphere (radius a,
!> rotation Omega, gravity g) in Sadourny (1975) / Arakawa-Lamb (1981) energy-conserving
!> staggered Arakawa C-grid vector-invariant + flux form:
!>   dh/dt = -div_S(h * u)
!>   du/dt =  q * V_bar - (1 / (a cos(phi))) * dPhi/dlambda
!>   dv/dt = -q * U_bar - (1 / a)            * dPhi/dphi
!> where Phi = g*(h + h_s) + K is the Bernoulli potential and q = (f + zeta)/h_q is
!> the Ertel potential vorticity.
!>
!> Numerics (100% pure standard Fortran 2018, zero external libraries):
!>   - Half-integer latitude cell centers phi_j = -pi/2 + (j - 0.5)*dphi (no polar grid
!>     singularity; exact cos(+-pi/2) = 0 polar mass-flux closure).
!>   - Exact spherical area weights dmu_j = sin(phi_{j+1/2}) - sin(phi_{j-1/2}),
!>     conserving global atmospheric mass to machine precision (~1e-15).
!>   - 5-smooth mixed-radix Stockham FFT zonal polar filter (via swirltran_fft) on
!>     high-latitude tendencies (m = 0 untouched -> exact mass conservation, steady
!>     geostrophic states untouched, uniform CFL all the way to the poles).
!>   - Classical 4th-order Runge-Kutta (RK4) with automatic CFL sub-stepping and
!>     optional scale-selective 4th-order spherical hyperdiffusion.
!>   - Built-in Williamson et al. (1992) Cases 2, 5, 6, Galewsky et al. (2004)
!>     barotropic jet instability, and real Open-Meteo global atmosphere initialization.
module swirltran_sphere_swe
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum_dp, bit_checksum_dp
  use swirltran_fft, only: fft_plan_t, fft_is_5smooth, fft_plan_init, fft_plan_destroy, fft_exec_1d
  implicit none
  private

  public :: SPHERE_RADIUS_M, SPHERE_OMEGA, SPHERE_GRAV
  public :: SPHERE_PRESET_WILLIAMSON2, SPHERE_PRESET_WILLIAMSON5, &
            SPHERE_PRESET_WILLIAMSON6, SPHERE_PRESET_GALEWSKY, SPHERE_PRESET_REAL_ATMO, &
            SPHERE_PRESET_BAROCLINIC
  public :: sphere_swe_t, sphere_swe_diag_t
  public :: sphere_swe2_t, sphere_swe2_diag_t
  public :: sphere_swe_init, sphere_swe_destroy
  public :: sphere_swe_init_williamson2, sphere_swe_init_williamson5, &
            sphere_swe_init_williamson6, sphere_swe_init_galewsky, &
            sphere_swe_init_from_latlon, sphere_swe_init_preset
  public :: sphere_swe_preset_from_name, sphere_swe_preset_name
  public :: sphere_swe_step, sphere_swe_step_rk4
  public :: sphere_swe_diagnostics, sphere_swe_export_earth, sphere_swe_checksum
  public :: sphere_swe_williamson2_exact
  public :: sphere_swe2_init, sphere_swe2_destroy
  public :: sphere_swe2_init_baroclinic, sphere_swe2_init_from_latlon
  public :: sphere_swe2_init_from_two_levels
  public :: sphere_swe2_pv_t, sphere_swe2_pv_lorenz
  public :: sphere_swe2_step, sphere_swe2_step_rk4
  public :: sphere_swe2_diagnostics, sphere_swe2_export_earth, sphere_swe2_checksum

  real(dp), parameter :: PI_DP           = 3.1415926535897932384626433832795_dp
  real(dp), parameter :: TWO_PI_DP       = 6.2831853071795864769252867665590_dp
  real(dp), parameter :: SPHERE_RADIUS_M = 6.37122e6_dp
  real(dp), parameter :: SPHERE_OMEGA    = 7.2921159e-5_dp
  real(dp), parameter :: SPHERE_GRAV     = 9.80616_dp
  real(dp), parameter :: COS_POLAR_CRIT  = 0.72_dp
  real(dp), parameter :: H_MIN_SAFE      = 10.0_dp

  integer, parameter :: SPHERE_PRESET_WILLIAMSON2 = 1
  integer, parameter :: SPHERE_PRESET_WILLIAMSON5 = 2
  integer, parameter :: SPHERE_PRESET_WILLIAMSON6 = 3
  integer, parameter :: SPHERE_PRESET_GALEWSKY    = 4
  integer, parameter :: SPHERE_PRESET_REAL_ATMO   = 5
  integer, parameter :: SPHERE_PRESET_BAROCLINIC  = 6

  type :: sphere_swe_t
    integer :: nlon = 0
    integer :: nlat = 0
    integer :: preset_kind = SPHERE_PRESET_WILLIAMSON6
    integer :: step_count = 0
    integer :: floor_repairs = 0
    real(dp) :: dlon = 0.0_dp
    real(dp) :: dlat = 0.0_dp
    real(dp) :: dlat_eff = 0.0_dp
    real(dp) :: sim_time_s = 0.0_dp
    real(dp) :: cfl = 0.70_dp
    real(dp) :: hyperdiff_coef = 0.0_dp
    real(dp) :: h_ref = 5960.0_dp
    logical :: use_polar_filter = .true.

    ! Latitude geometry (j = 1..nlat South-to-North for h/u; j = 1..nlat-1 interior walls for v/q).
    real(dp), allocatable :: lon_c(:), lon_u(:)
    real(dp), allocatable :: lat_c(:), cos_c(:), sin_c(:), dmu_c(:)
    real(dp), allocatable :: lat_v(:), cos_v(:), f_v(:)
    ! Precomputed zonal polar filter weights W(m, j) in [0, 1].
    real(dp), allocatable :: w_filt_c(:, :), w_filt_v(:, :)
    logical, allocatable :: need_filt_c(:), need_filt_v(:)
    type(fft_plan_t) :: fft_lon

    ! Prognostic C-grid state:
    !   h(nlon, nlat):   fluid layer thickness [m] at (lon_c(i), lat_c(j))
    !   hs(nlon, nlat):  bottom orography height [m] at (lon_c(i), lat_c(j))
    !   u(nlon, nlat):   zonal velocity [m/s] at east face (lon_u(i), lat_c(j))
    !   v(nlon, nlat-1): meridional velocity [m/s] at north face (lon_c(i), lat_v(j))
    real(dp), allocatable :: h(:, :), hs(:, :), u(:, :), v(:, :)
    ! Diagnostic cell-center vorticity and velocities (updated on demand).
    real(dp), allocatable :: zeta_q(:, :)

    ! Preallocated RK4 and RHS workspaces (zero heap churn per step).
    real(dp), allocatable :: h0(:, :), u0(:, :), v0(:, :)
    real(dp), allocatable :: ht(:, :), ut(:, :), vt(:, :)
    real(dp), allocatable :: kh1(:, :), ku1(:, :), kv1(:, :)
    real(dp), allocatable :: kh2(:, :), ku2(:, :), kv2(:, :)
    real(dp), allocatable :: kh3(:, :), ku3(:, :), kv3(:, :)
    real(dp), allocatable :: kh4(:, :), ku4(:, :), kv4(:, :)
    real(dp), allocatable :: uflux(:, :), vflux(:, :), phi(:, :), qv(:, :)
    real(dp), allocatable :: lap_h(:, :), lap_u(:, :), lap_v(:, :)
    real(dp), allocatable :: lap2_h(:, :), lap2_u(:, :), lap2_v(:, :)
    complex(dp), allocatable :: fft_buf(:), fft_wrk(:)
  end type sphere_swe_t

  type :: sphere_swe_diag_t
    real(dp) :: mass = 0.0_dp
    real(dp) :: energy = 0.0_dp
    real(dp) :: pot_enstrophy = 0.0_dp
    real(dp) :: ke = 0.0_dp
    real(dp) :: pe = 0.0_dp
    real(dp) :: min_h = 0.0_dp
    real(dp) :: max_h = 0.0_dp
    real(dp) :: max_speed = 0.0_dp
    real(dp) :: max_abs_v = 0.0_dp
    real(dp) :: max_abs_zeta = 0.0_dp
    integer :: floor_repairs = 0
  end type sphere_swe_diag_t

  !> Wave 51: 2-Layer Coupled Baroclinic Spherical Shallow-Water Dynamical Core.
  !> Layer 1 = upper troposphere (rho_1), Layer 2 = lower troposphere (rho_2 > rho_1),
  !> density ratio rho_ratio = rho_1 / rho_2, reduced gravity g' = g * (1 - rho_ratio).
  type :: sphere_swe2_t
    integer :: nlon = 0
    integer :: nlat = 0
    integer :: step_count = 0
    integer :: floor_repairs = 0
    real(dp) :: dlon = 0.0_dp
    real(dp) :: dlat = 0.0_dp
    real(dp) :: dlat_eff = 0.0_dp
    real(dp) :: sim_time_s = 0.0_dp
    real(dp) :: cfl = 0.78_dp
    real(dp) :: hyperdiff_coef = 0.0_dp
    real(dp) :: rho_ratio = 0.80_dp
    real(dp) :: h1_ref = 6000.0_dp
    real(dp) :: h2_ref = 6000.0_dp
    logical :: use_polar_filter = .true.

    real(dp), allocatable :: lon_c(:), lon_u(:)
    real(dp), allocatable :: lat_c(:), cos_c(:), sin_c(:), dmu_c(:)
    real(dp), allocatable :: lat_v(:), cos_v(:), f_v(:)
    real(dp), allocatable :: w_filt_c(:, :), w_filt_v(:, :)
    logical, allocatable :: need_filt_c(:), need_filt_v(:)
    type(fft_plan_t) :: fft_lon

    ! Prognostic 2-layer state: index 3 = 1 (upper) or 2 (lower).
    real(dp), allocatable :: h(:, :, :), hs(:, :), u(:, :, :), v(:, :, :)
    real(dp), allocatable :: h0(:, :, :), u0(:, :, :), v0(:, :, :)
    real(dp), allocatable :: ht(:, :, :), ut(:, :, :), vt(:, :, :)
    real(dp), allocatable :: kh1(:, :, :), ku1(:, :, :), kv1(:, :, :)
    real(dp), allocatable :: kh2(:, :, :), ku2(:, :, :), kv2(:, :, :)
    real(dp), allocatable :: kh3(:, :, :), ku3(:, :, :), kv3(:, :, :)
    real(dp), allocatable :: kh4(:, :, :), ku4(:, :, :), kv4(:, :, :)
    real(dp), allocatable :: uflux(:, :, :), vflux(:, :, :), phi(:, :, :), qv(:, :, :)
    real(dp), allocatable :: lap_h(:, :), lap_u(:, :), lap_v(:, :)
    real(dp), allocatable :: lap2_h(:, :), lap2_u(:, :), lap2_v(:, :)
    complex(dp), allocatable :: fft_buf(:), fft_wrk(:)
  end type sphere_swe2_t

  type :: sphere_swe2_diag_t
    real(dp) :: mass1 = 0.0_dp
    real(dp) :: mass2 = 0.0_dp
    real(dp) :: energy = 0.0_dp
    real(dp) :: ke1 = 0.0_dp
    real(dp) :: ke2 = 0.0_dp
    real(dp) :: eke = 0.0_dp
    real(dp) :: pe = 0.0_dp
    real(dp) :: ape = 0.0_dp
    real(dp) :: min_h1 = 0.0_dp
    real(dp) :: min_h2 = 0.0_dp
    real(dp) :: max_speed1 = 0.0_dp
    real(dp) :: max_speed2 = 0.0_dp
    real(dp) :: max_abs_v1 = 0.0_dp
    real(dp) :: max_abs_v2 = 0.0_dp
    real(dp) :: phase_tilt_deg = 0.0_dp
    integer :: floor_repairs = 0
  end type sphere_swe2_diag_t

  !> Layer PV RMS and an EKE/(EKE+APE) partition ratio.
  !> The ratio is not a closed Lorenz energy-cycle integral.
  type :: sphere_swe2_pv_t
    real(dp) :: pv_rms1 = 0.0_dp
    real(dp) :: pv_rms2 = 0.0_dp
    real(dp) :: lorenz_index = 0.0_dp
  end type sphere_swe2_pv_t

contains

  subroutine sphere_swe_init(sim, nlon, nlat, st)
    type(sphere_swe_t), intent(out) :: sim
    integer, intent(in) :: nlon, nlat
    type(status_t), intent(out) :: st
    integer :: i, j, k, m
    real(dp) :: lat_s, lat_n, s_k, rat

    st = status_ok()
    if (nlon < 16 .or. nlat < 8 .or. nlon > 1024 .or. nlat > 512) then
      st = status_fail(STAT_INVALID_ARG, 'sphere_swe_init: grid must be in [16..1024] x [8..512]')
      return
    end if
    if (mod(nlon, 2) /= 0 .or. (.not. fft_is_5smooth(nlon))) then
      st = status_fail(STAT_INVALID_ARG, 'sphere_swe_init: nlon must be even and 5-smooth (2^a*3^b*5^c)')
      return
    end if

    sim%nlon = nlon
    sim%nlat = nlat
    sim%dlon = TWO_PI_DP / real(nlon, dp)
    sim%dlat = PI_DP / real(nlat, dp)
    sim%dlat_eff = 2.0_dp * sin(0.5_dp * sim%dlat)

    call fft_plan_init(sim%fft_lon, nlon, st)
    if (.not. status_is_ok(st)) return

    allocate(sim%lon_c(nlon), sim%lon_u(nlon))
    allocate(sim%lat_c(nlat), sim%cos_c(nlat), sim%sin_c(nlat), sim%dmu_c(nlat))
    allocate(sim%lat_v(nlat - 1), sim%cos_v(nlat - 1), sim%f_v(nlat - 1))
    allocate(sim%w_filt_c(nlon, nlat), sim%w_filt_v(nlon, nlat - 1))
    allocate(sim%need_filt_c(nlat), sim%need_filt_v(nlat - 1))

    do i = 1, nlon
      sim%lon_c(i) = -PI_DP + (real(i, dp) - 0.5_dp) * sim%dlon
      sim%lon_u(i) = -PI_DP + real(i, dp) * sim%dlon
    end do
    do j = 1, nlat
      sim%lat_c(j) = -0.5_dp * PI_DP + (real(j, dp) - 0.5_dp) * sim%dlat
      sim%cos_c(j) = cos(sim%lat_c(j))
      sim%sin_c(j) = sin(sim%lat_c(j))
      lat_s = -0.5_dp * PI_DP + real(j - 1, dp) * sim%dlat
      lat_n = -0.5_dp * PI_DP + real(j, dp) * sim%dlat
      sim%dmu_c(j) = sin(lat_n) - sin(lat_s)
    end do
    do j = 1, nlat - 1
      sim%lat_v(j) = -0.5_dp * PI_DP + real(j, dp) * sim%dlat
      sim%cos_v(j) = cos(sim%lat_v(j))
      sim%f_v(j)   = 2.0_dp * SPHERE_OMEGA * sin(sim%lat_v(j))
    end do

    ! Precompute zonal Fourier polar filter weights (Arakawa-Lamb / Takacs transfer).
    ! Mode m = 0 is strictly 1.0 so zonal-mean mass and steady zonal jets are untouched.
    sim%w_filt_c = 1.0_dp
    sim%need_filt_c = .false.
    do j = 1, nlat
      if (sim%cos_c(j) < COS_POLAR_CRIT) then
        sim%need_filt_c(j) = .true.
        do k = 1, nlon
          m = min(k - 1, nlon - (k - 1))
          if (m == 0) then
            sim%w_filt_c(k, j) = 1.0_dp
          else
            s_k = max(1.0e-12_dp, sin(PI_DP * real(m, dp) / real(nlon, dp)))
            rat = sim%cos_c(j) / (COS_POLAR_CRIT * s_k)
            sim%w_filt_c(k, j) = min(1.0_dp, rat)
          end if
        end do
      end if
    end do

    sim%w_filt_v = 1.0_dp
    sim%need_filt_v = .false.
    do j = 1, nlat - 1
      if (sim%cos_v(j) < COS_POLAR_CRIT) then
        sim%need_filt_v(j) = .true.
        do k = 1, nlon
          m = min(k - 1, nlon - (k - 1))
          if (m == 0) then
            sim%w_filt_v(k, j) = 1.0_dp
          else
            s_k = max(1.0e-12_dp, sin(PI_DP * real(m, dp) / real(nlon, dp)))
            rat = sim%cos_v(j) / (COS_POLAR_CRIT * s_k)
            sim%w_filt_v(k, j) = min(1.0_dp, rat)
          end if
        end do
      end if
    end do

    allocate(sim%h(nlon, nlat), sim%hs(nlon, nlat), sim%u(nlon, nlat), sim%v(nlon, nlat - 1))
    allocate(sim%zeta_q(nlon, nlat - 1))
    allocate(sim%h0(nlon, nlat), sim%u0(nlon, nlat), sim%v0(nlon, nlat - 1))
    allocate(sim%ht(nlon, nlat), sim%ut(nlon, nlat), sim%vt(nlon, nlat - 1))
    allocate(sim%kh1(nlon, nlat), sim%ku1(nlon, nlat), sim%kv1(nlon, nlat - 1))
    allocate(sim%kh2(nlon, nlat), sim%ku2(nlon, nlat), sim%kv2(nlon, nlat - 1))
    allocate(sim%kh3(nlon, nlat), sim%ku3(nlon, nlat), sim%kv3(nlon, nlat - 1))
    allocate(sim%kh4(nlon, nlat), sim%ku4(nlon, nlat), sim%kv4(nlon, nlat - 1))
    allocate(sim%uflux(nlon, nlat), sim%vflux(nlon, nlat - 1), sim%phi(nlon, nlat), sim%qv(nlon, nlat - 1))
    allocate(sim%lap_h(nlon, nlat), sim%lap_u(nlon, nlat), sim%lap_v(nlon, nlat - 1))
    allocate(sim%lap2_h(nlon, nlat), sim%lap2_u(nlon, nlat), sim%lap2_v(nlon, nlat - 1))
    allocate(sim%fft_buf(nlon), sim%fft_wrk(nlon))

    sim%h = 5960.0_dp; sim%hs = 0.0_dp; sim%u = 0.0_dp; sim%v = 0.0_dp; sim%zeta_q = 0.0_dp
  end subroutine sphere_swe_init

  subroutine sphere_swe_destroy(sim)
    type(sphere_swe_t), intent(inout) :: sim
    call fft_plan_destroy(sim%fft_lon)
    if (allocated(sim%lon_c)) deallocate(sim%lon_c)
    if (allocated(sim%lon_u)) deallocate(sim%lon_u)
    if (allocated(sim%lat_c)) deallocate(sim%lat_c)
    if (allocated(sim%cos_c)) deallocate(sim%cos_c)
    if (allocated(sim%sin_c)) deallocate(sim%sin_c)
    if (allocated(sim%dmu_c)) deallocate(sim%dmu_c)
    if (allocated(sim%lat_v)) deallocate(sim%lat_v)
    if (allocated(sim%cos_v)) deallocate(sim%cos_v)
    if (allocated(sim%f_v)) deallocate(sim%f_v)
    if (allocated(sim%w_filt_c)) deallocate(sim%w_filt_c)
    if (allocated(sim%w_filt_v)) deallocate(sim%w_filt_v)
    if (allocated(sim%need_filt_c)) deallocate(sim%need_filt_c)
    if (allocated(sim%need_filt_v)) deallocate(sim%need_filt_v)
    if (allocated(sim%h)) deallocate(sim%h)
    if (allocated(sim%hs)) deallocate(sim%hs)
    if (allocated(sim%u)) deallocate(sim%u)
    if (allocated(sim%v)) deallocate(sim%v)
    if (allocated(sim%zeta_q)) deallocate(sim%zeta_q)
    if (allocated(sim%h0)) deallocate(sim%h0)
    if (allocated(sim%u0)) deallocate(sim%u0)
    if (allocated(sim%v0)) deallocate(sim%v0)
    if (allocated(sim%ht)) deallocate(sim%ht)
    if (allocated(sim%ut)) deallocate(sim%ut)
    if (allocated(sim%vt)) deallocate(sim%vt)
    if (allocated(sim%kh1)) deallocate(sim%kh1)
    if (allocated(sim%ku1)) deallocate(sim%ku1)
    if (allocated(sim%kv1)) deallocate(sim%kv1)
    if (allocated(sim%kh2)) deallocate(sim%kh2)
    if (allocated(sim%ku2)) deallocate(sim%ku2)
    if (allocated(sim%kv2)) deallocate(sim%kv2)
    if (allocated(sim%kh3)) deallocate(sim%kh3)
    if (allocated(sim%ku3)) deallocate(sim%ku3)
    if (allocated(sim%kv3)) deallocate(sim%kv3)
    if (allocated(sim%kh4)) deallocate(sim%kh4)
    if (allocated(sim%ku4)) deallocate(sim%ku4)
    if (allocated(sim%kv4)) deallocate(sim%kv4)
    if (allocated(sim%uflux)) deallocate(sim%uflux)
    if (allocated(sim%vflux)) deallocate(sim%vflux)
    if (allocated(sim%phi)) deallocate(sim%phi)
    if (allocated(sim%qv)) deallocate(sim%qv)
    if (allocated(sim%lap_h)) deallocate(sim%lap_h)
    if (allocated(sim%lap_u)) deallocate(sim%lap_u)
    if (allocated(sim%lap_v)) deallocate(sim%lap_v)
    if (allocated(sim%lap2_h)) deallocate(sim%lap2_h)
    if (allocated(sim%lap2_u)) deallocate(sim%lap2_u)
    if (allocated(sim%lap2_v)) deallocate(sim%lap2_v)
    if (allocated(sim%fft_buf)) deallocate(sim%fft_buf)
    if (allocated(sim%fft_wrk)) deallocate(sim%fft_wrk)
    sim%nlon = 0; sim%nlat = 0
  end subroutine sphere_swe_destroy

  !> Exact analytical Williamson et al. (1992) Test Case 2 steady geostrophic state (alpha=0).
  pure subroutine sphere_swe_williamson2_exact(lat_rad, u0_in, h0_in, h_ex, u_ex, v_ex)
    real(dp), intent(in) :: lat_rad, u0_in, h0_in
    real(dp), intent(out) :: h_ex, u_ex, v_ex
    real(dp) :: s, c

    s = sin(lat_rad)
    c = cos(lat_rad)
    u_ex = u0_in * c
    v_ex = 0.0_dp
    h_ex = h0_in - (SPHERE_RADIUS_M * SPHERE_OMEGA * u0_in + 0.5_dp * u0_in * u0_in) * (s * s) / SPHERE_GRAV
  end subroutine sphere_swe_williamson2_exact

  !> Williamson et al. (1992) Test Case 2: Global steady-state nonlinear geostrophic flow.
  pure subroutine sphere_swe_init_williamson2(sim, alpha_opt)
    type(sphere_swe_t), intent(inout) :: sim
    real(dp), intent(in), optional :: alpha_opt
    real(dp) :: u0, h0, alp, ca, sa, lon, lat, s_eff, h_ex, u_ex, v_ex
    integer :: i, j

    u0 = TWO_PI_DP * SPHERE_RADIUS_M / (12.0_dp * 86400.0_dp)
    h0 = 2.94e4_dp / SPHERE_GRAV
    alp = 0.0_dp
    if (present(alpha_opt)) alp = alpha_opt
    ca = cos(alp); sa = sin(alp)

    sim%preset_kind = SPHERE_PRESET_WILLIAMSON2
    sim%sim_time_s = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%h_ref = h0
    sim%hyperdiff_coef = 0.0_dp
    sim%hs = 0.0_dp

    do j = 1, sim%nlat
      lat = sim%lat_c(j)
      do i = 1, sim%nlon
        lon = sim%lon_c(i)
        if (abs(alp) < 1.0e-14_dp) then
          call sphere_swe_williamson2_exact(lat, u0, h0, h_ex, u_ex, v_ex)
          sim%h(i, j) = h_ex
          sim%u(i, j) = u_ex
        else
          s_eff = -cos(lon) * cos(lat) * sa + sin(lat) * ca
          sim%h(i, j) = h0 - (SPHERE_RADIUS_M * SPHERE_OMEGA * u0 + 0.5_dp * u0 * u0) * (s_eff * s_eff) / SPHERE_GRAV
          lon = sim%lon_u(i)
          sim%u(i, j) = u0 * (cos(lat) * ca + cos(lon) * sin(lat) * sa)
        end if
      end do
    end do
    do j = 1, sim%nlat - 1
      do i = 1, sim%nlon
        if (abs(alp) < 1.0e-14_dp) then
          sim%v(i, j) = 0.0_dp
        else
          sim%v(i, j) = -u0 * sin(sim%lon_c(i)) * sa
        end if
      end do
    end do
  end subroutine sphere_swe_init_williamson2

  !> Williamson et al. (1992) Test Case 5: Zonal flow over an isolated conical mountain.
  pure subroutine sphere_swe_init_williamson5(sim)
    type(sphere_swe_t), intent(inout) :: sim
    real(dp), parameter :: U0_W5 = 20.0_dp
    real(dp), parameter :: H0_W5 = 5960.0_dp
    real(dp), parameter :: HS0_W5 = 2000.0_dp
    real(dp), parameter :: LON_C_W5 = -0.5_dp * PI_DP    ! 3*pi/2 = -90 deg (Rockies)
    real(dp), parameter :: LAT_C_W5 = PI_DP / 6.0_dp     ! +30 deg N
    real(dp), parameter :: RAD_W5   = PI_DP / 9.0_dp     ! 20 deg cone radius
    real(dp) :: dlon_m, dlat_m, r_m, h_ex, u_ex, v_ex
    integer :: i, j

    sim%preset_kind = SPHERE_PRESET_WILLIAMSON5
    sim%sim_time_s = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%h_ref = H0_W5
    sim%hyperdiff_coef = 8.0e-5_dp

    do j = 1, sim%nlat
      call sphere_swe_williamson2_exact(sim%lat_c(j), U0_W5, H0_W5, h_ex, u_ex, v_ex)
      do i = 1, sim%nlon
        dlon_m = modulo(sim%lon_c(i) - LON_C_W5 + PI_DP, TWO_PI_DP) - PI_DP
        dlat_m = sim%lat_c(j) - LAT_C_W5
        r_m = min(RAD_W5, sqrt(dlon_m * dlon_m + dlat_m * dlat_m))
        sim%hs(i, j) = HS0_W5 * (1.0_dp - r_m / RAD_W5)
        sim%h(i, j)  = h_ex - sim%hs(i, j)
        sim%u(i, j)  = u_ex
      end do
    end do
    sim%v = 0.0_dp
  end subroutine sphere_swe_init_williamson5

  !> Williamson et al. (1992) Test Case 6: Nonlinear Rossby-Haurwitz wavenumber-4 wave.
  pure subroutine sphere_swe_init_williamson6(sim)
    type(sphere_swe_t), intent(inout) :: sim
    integer,  parameter :: R_W = 4
    real(dp), parameter :: OM_Z = 7.848e-6_dp
    real(dp), parameter :: K_W  = 7.848e-6_dp
    real(dp), parameter :: H0_W6 = 8000.0_dp
    real(dp) :: lat, lon, c, s, cR, c2R, cRm1, cRm2, a_p, b_p, c_p, a2, r_d
    integer :: i, j

    sim%preset_kind = SPHERE_PRESET_WILLIAMSON6
    sim%sim_time_s = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%h_ref = H0_W6
    sim%hyperdiff_coef = 5.0e-5_dp
    sim%hs = 0.0_dp

    a2 = SPHERE_RADIUS_M * SPHERE_RADIUS_M
    r_d = real(R_W, dp)

    do j = 1, sim%nlat
      lat = sim%lat_c(j)
      c = cos(lat); s = sin(lat)
      cR   = c**R_W
      c2R  = cR * cR
      cRm1 = c**(R_W - 1)
      cRm2 = c**(R_W - 2)
      a_p = 0.5_dp * OM_Z * (2.0_dp * SPHERE_OMEGA + OM_Z) * (c * c) + &
            0.25_dp * K_W * K_W * c2R * ((r_d + 1.0_dp) * (c * c) + &
            (2.0_dp * r_d * r_d - r_d - 2.0_dp) - 2.0_dp * r_d * r_d / max(1.0e-12_dp, c * c))
      b_p = (2.0_dp * (SPHERE_OMEGA + OM_Z) * K_W / ((r_d + 1.0_dp) * (r_d + 2.0_dp))) * cR * &
            ((r_d * r_d + 2.0_dp * r_d + 2.0_dp) - (r_d + 1.0_dp)**2 * (c * c))
      c_p = 0.25_dp * K_W * K_W * c2R * ((r_d + 1.0_dp) * (c * c) - (r_d + 2.0_dp))
      do i = 1, sim%nlon
        lon = sim%lon_c(i)
        sim%h(i, j) = H0_W6 + (a2 / SPHERE_GRAV) * (a_p + b_p * cos(r_d * lon) + c_p * cos(2.0_dp * r_d * lon))
        lon = sim%lon_u(i)
        sim%u(i, j) = SPHERE_RADIUS_M * OM_Z * c + &
                      SPHERE_RADIUS_M * K_W * cRm1 * (r_d * s * s - c * c) * cos(r_d * lon)
      end do
    end do
    do j = 1, sim%nlat - 1
      lat = sim%lat_v(j)
      c = cos(lat); s = sin(lat)
      cRm1 = c**(R_W - 1)
      do i = 1, sim%nlon
        lon = sim%lon_c(i)
        sim%v(i, j) = -SPHERE_RADIUS_M * K_W * r_d * cRm1 * s * sin(r_d * lon)
      end do
    end do
  end subroutine sphere_swe_init_williamson6

  !> Smooth mid-latitude jet velocity profile of Galewsky, Scott & Polvani (2004).
  pure real(dp) function galewsky_u_profile(lat_rad) result(uz)
    real(dp), intent(in) :: lat_rad
    real(dp), parameter :: U_MAX = 80.0_dp
    real(dp), parameter :: PHI0  = PI_DP / 7.0_dp
    real(dp), parameter :: PHI1  = 0.5_dp * PI_DP - PHI0
    real(dp) :: e_n, prod, arg

    if (lat_rad <= PHI0 .or. lat_rad >= PHI1) then
      uz = 0.0_dp
    else
      prod = min(-1.0e-12_dp, (lat_rad - PHI0) * (lat_rad - PHI1))
      arg = 1.0_dp / prod
      if (arg <= -700.0_dp) then
        uz = 0.0_dp
      else
        e_n = exp(-4.0_dp / ((PHI1 - PHI0)**2))
        uz = (U_MAX / e_n) * exp(max(-700.0_dp, arg))
      end if
    end if
  end function galewsky_u_profile

  !> Galewsky, Scott & Polvani (2004): Balanced barotropic mid-latitude jet instability.
  pure subroutine sphere_swe_init_galewsky(sim, perturb_amp_opt)
    type(sphere_swe_t), intent(inout) :: sim
    real(dp), intent(in), optional :: perturb_amp_opt
    real(dp), parameter :: H0_GAL   = 10000.0_dp
    real(dp), parameter :: PHI2_GAL = 0.25_dp * PI_DP
    real(dp), parameter :: ALP_GAL  = 1.0_dp / 3.0_dp
    real(dp), parameter :: BET_GAL  = 1.0_dp / 15.0_dp
    integer, parameter :: N_SUB = 64
    real(dp) :: h_hat, lat_a, lat_b, dsub, lat_m, uz, f_m, integ, dh_sub
    real(dp) :: h_bal(sim%nlat), lon, lat, h_pert
    integer :: i, j, s

    h_hat = 120.0_dp
    if (present(perturb_amp_opt)) h_hat = perturb_amp_opt

    sim%preset_kind = SPHERE_PRESET_GALEWSKY
    sim%sim_time_s = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%h_ref = H0_GAL
    sim%hyperdiff_coef = 8.0e-5_dp
    sim%hs = 0.0_dp

    ! High-precision midpoint quadrature of gradient-wind balance from -pi/2 northward.
    integ = 0.0_dp
    lat_a = -0.5_dp * PI_DP
    do j = 1, sim%nlat
      lat_b = sim%lat_c(j)
      dsub = (lat_b - lat_a) / real(N_SUB, dp)
      dh_sub = 0.0_dp
      do s = 1, N_SUB
        lat_m = lat_a + (real(s, dp) - 0.5_dp) * dsub
        uz = galewsky_u_profile(lat_m)
        if (uz > 0.0_dp) then
          f_m = 2.0_dp * SPHERE_OMEGA * sin(lat_m)
          dh_sub = dh_sub + SPHERE_RADIUS_M * uz * (f_m + tan(lat_m) * uz / SPHERE_RADIUS_M) * dsub
        end if
      end do
      integ = integ + dh_sub
      h_bal(j) = H0_GAL - integ / SPHERE_GRAV
      lat_a = lat_b
    end do

    do j = 1, sim%nlat
      lat = sim%lat_c(j)
      uz = galewsky_u_profile(lat)
      do i = 1, sim%nlon
        lon = sim%lon_c(i)
        if (abs(h_hat) > 0.0_dp) then
          dh_sub = -(lon / ALP_GAL)**2 - ((PHI2_GAL - lat) / BET_GAL)**2
          if (dh_sub > -700.0_dp) then
            h_pert = h_hat * cos(lat) * exp(max(-700.0_dp, dh_sub))
          else
            h_pert = 0.0_dp
          end if
        else
          h_pert = 0.0_dp
        end if
        sim%h(i, j) = h_bal(j) + h_pert
        sim%u(i, j) = uz
      end do
    end do
    sim%v = 0.0_dp
  end subroutine sphere_swe_init_galewsky

  !> Initialize prognostic global atmosphere directly from real equirectangular lat-lon data
  !> (e.g. Open-Meteo u_ms, v_ms, and optional mslp_hpa or z500_m). Input rows j=1..ny run
  !> North-to-South when north_to_south=.true. (matching swirltran_earth).
  pure subroutine sphere_swe_init_from_latlon(sim, u_in, v_in, nx_in, ny_in, &
       mslp_hpa, north_to_south, elev_in)
    type(sphere_swe_t), intent(inout) :: sim
    integer, intent(in) :: nx_in, ny_in
    real(sp), intent(in) :: u_in(nx_in, ny_in), v_in(nx_in, ny_in)
    real(sp), intent(in), optional :: mslp_hpa(nx_in, ny_in)
    logical, intent(in), optional :: north_to_south
    real(sp), intent(in), optional :: elev_in(nx_in, ny_in)
    real(dp), parameter :: H0_REAL = 5600.0_dp
    logical :: n2s
    integer :: i, j
    real(dp) :: lon_d, lat_d, u_val, v_val, p_val, z_val, h_geo

    n2s = .true.
    if (present(north_to_south)) n2s = north_to_south

    sim%preset_kind = SPHERE_PRESET_REAL_ATMO
    sim%sim_time_s = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%h_ref = H0_REAL
    sim%hyperdiff_coef = 1.5e-4_dp
    sim%hs = 0.0_dp

    do j = 1, sim%nlat
      lat_d = sim%lat_c(j) * 180.0_dp / PI_DP
      do i = 1, sim%nlon
        lon_d = sim%lon_u(i) * 180.0_dp / PI_DP
        u_val = sample_latlon_sp(u_in, nx_in, ny_in, lon_d, lat_d, n2s)
        sim%u(i, j) = max(-110.0_dp, min(110.0_dp, u_val))

        lon_d = sim%lon_c(i) * 180.0_dp / PI_DP
        if (present(elev_in)) then
          z_val = sample_latlon_sp(elev_in, nx_in, ny_in, lon_d, lat_d, n2s)
          sim%hs(i, j) = max(0.0_dp, min(2200.0_dp, 0.35_dp * z_val))
        end if
        if (present(mslp_hpa)) then
          p_val = sample_latlon_sp(mslp_hpa, nx_in, ny_in, lon_d, lat_d, n2s)
          if (p_val > 850.0_dp .and. p_val < 1100.0_dp) then
            h_geo = H0_REAL + (p_val - 1013.25_dp) * 8.5_dp
          else
            h_geo = H0_REAL + max(-400.0_dp, min(400.0_dp, p_val - H0_REAL))
          end if
        else
          ! Geostrophic baseline from zonal wind thermal-wind slope when MSLP/Z500 absent.
          h_geo = H0_REAL - 320.0_dp * (sim%sin_c(j)**2)
        end if
        sim%h(i, j) = max(1200.0_dp, h_geo - sim%hs(i, j))
      end do
    end do
    do j = 1, sim%nlat - 1
      lat_d = sim%lat_v(j) * 180.0_dp / PI_DP
      do i = 1, sim%nlon
        lon_d = sim%lon_c(i) * 180.0_dp / PI_DP
        v_val = sample_latlon_sp(v_in, nx_in, ny_in, lon_d, lat_d, n2s)
        sim%v(i, j) = max(-110.0_dp, min(110.0_dp, v_val))
      end do
    end do
  end subroutine sphere_swe_init_from_latlon

  pure real(dp) function sample_latlon_sp(fld, nx, ny, lon_deg, lat_deg, north_to_south) result(val)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: fld(nx, ny)
    real(dp), intent(in) :: lon_deg, lat_deg
    logical, intent(in) :: north_to_south
    real(dp) :: fx, fy, tx, ty, v00, v10, v01, v11
    integer :: i0, i1, j0, j1

    fx = modulo(lon_deg + 180.0_dp, 360.0_dp) / 360.0_dp * real(nx, dp) + 0.5_dp
    i0 = modulo(floor(fx) - 1, nx) + 1
    i1 = modulo(i0, nx) + 1
    tx = fx - real(floor(fx), dp)

    if (north_to_south) then
      fy = (90.0_dp - lat_deg) / 180.0_dp * real(ny, dp) + 0.5_dp
    else
      fy = (lat_deg + 90.0_dp) / 180.0_dp * real(ny, dp) + 0.5_dp
    end if
    fy = max(1.0_dp, min(real(ny, dp), fy))
    j0 = min(ny, max(1, floor(fy)))
    j1 = min(ny, j0 + 1)
    ty = fy - real(j0, dp)

    v00 = real(fld(i0, j0), dp); v10 = real(fld(i1, j0), dp)
    v01 = real(fld(i0, j1), dp); v11 = real(fld(i1, j1), dp)
    if (.not. ieee_is_finite(v00)) v00 = 0.0_dp
    if (.not. ieee_is_finite(v10)) v10 = 0.0_dp
    if (.not. ieee_is_finite(v01)) v01 = 0.0_dp
    if (.not. ieee_is_finite(v11)) v11 = 0.0_dp
    val = (1.0_dp - ty) * ((1.0_dp - tx) * v00 + tx * v10) + &
          ty * ((1.0_dp - tx) * v01 + tx * v11)
  end function sample_latlon_sp

  pure subroutine sphere_swe_init_preset(sim, pid)
    type(sphere_swe_t), intent(inout) :: sim
    integer, intent(in) :: pid
    select case (pid)
    case (SPHERE_PRESET_WILLIAMSON2)
      call sphere_swe_init_williamson2(sim)
    case (SPHERE_PRESET_WILLIAMSON5)
      call sphere_swe_init_williamson5(sim)
    case (SPHERE_PRESET_GALEWSKY)
      call sphere_swe_init_galewsky(sim)
    case default
      call sphere_swe_init_williamson6(sim)
    end select
  end subroutine sphere_swe_init_preset

  pure integer function sphere_swe_preset_from_name(name) result(pid)
    character(len=*), intent(in) :: name
    character(len=32) :: low
    integer :: i, ic

    low = ''
    do i = 1, min(len_trim(name), len(low))
      ic = iachar(name(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else
        low(i:i) = name(i:i)
      end if
    end do
    select case (trim(low))
    case ('williamson2', 'w2', 'geostrophic', 'steady')
      pid = SPHERE_PRESET_WILLIAMSON2
    case ('williamson5', 'w5', 'mountain', 'rockies')
      pid = SPHERE_PRESET_WILLIAMSON5
    case ('williamson6', 'w6', 'rossby', 'rh', 'rossby-haurwitz')
      pid = SPHERE_PRESET_WILLIAMSON6
    case ('galewsky', 'jet', 'barotropic', 'barotropic-jet')
      pid = SPHERE_PRESET_GALEWSKY
    case ('open-meteo', 'real', 'live', 'atmo', 'forecast')
      pid = SPHERE_PRESET_REAL_ATMO
    case ('baroclinic', 'phillips', 'cyclogenesis', 'fronts', '2layer')
      pid = SPHERE_PRESET_BAROCLINIC
    case default
      pid = SPHERE_PRESET_GALEWSKY
    end select
  end function sphere_swe_preset_from_name

  pure function sphere_swe_preset_name(pid) result(label)
    integer, intent(in) :: pid
    character(len=28) :: label
    select case (pid)
    case (SPHERE_PRESET_WILLIAMSON2); label = 'Williamson-2 Geostrophic'
    case (SPHERE_PRESET_WILLIAMSON5); label = 'Williamson-5 Mountain Wave'
    case (SPHERE_PRESET_WILLIAMSON6); label = 'Williamson-6 Rossby-Haurwitz'
    case (SPHERE_PRESET_GALEWSKY);    label = 'Galewsky Barotropic Jet'
    case (SPHERE_PRESET_REAL_ATMO);   label = 'Open-Meteo Prognostic SWE'
    case (SPHERE_PRESET_BAROCLINIC);  label = '2-Layer Baroclinic Cyclones'
    case default;                     label = 'Spherical Shallow-Water'
    end select
  end function sphere_swe_preset_name

  !> Apply precomputed 5-smooth zonal FFT polar filter to one 2D field in place.
  !> Pairs symmetric southern/northern rows (j, ny+1-j) with identical real
  !> weights into a single complex FFT: F(a + i*b) = F(a) + i*F(b), exact!
  pure subroutine apply_zonal_polar_filter(plan, fld, w_filt, need_filt, nx, ny, buf, wrk)
    type(fft_plan_t), intent(in) :: plan
    integer, intent(in) :: nx, ny
    real(dp), intent(inout) :: fld(nx, ny)
    real(dp), intent(in) :: w_filt(nx, ny)
    logical, intent(in) :: need_filt(ny)
    complex(dp), intent(inout) :: buf(nx), wrk(nx)
    integer :: i, j, j2
    logical :: done_row(ny), pair_ok

    done_row = .false.
    do j = 1, ny
      if (.not. need_filt(j) .or. done_row(j)) cycle
      j2 = ny + 1 - j
      pair_ok = (j2 > j)
      if (pair_ok) pair_ok = (need_filt(j2) .and. (.not. done_row(j2)))
      if (pair_ok) then
        pair_ok = (maxval(abs(w_filt(:, j) - w_filt(:, j2))) <= 1.0e-15_dp)
      end if
      if (pair_ok) then
        do i = 1, nx
          buf(i) = cmplx(fld(i, j), fld(i, j2), kind=dp)
        end do
        call fft_exec_1d(plan, buf, wrk, .false.)
        do i = 1, nx
          buf(i) = buf(i) * w_filt(i, j)
        end do
        call fft_exec_1d(plan, buf, wrk, .true.)
        do i = 1, nx
          fld(i, j)  = real(buf(i), dp)
          fld(i, j2) = aimag(buf(i))
        end do
        done_row(j)  = .true.
        done_row(j2) = .true.
      else
        do i = 1, nx
          buf(i) = cmplx(fld(i, j), 0.0_dp, kind=dp)
        end do
        call fft_exec_1d(plan, buf, wrk, .false.)
        do i = 1, nx
          buf(i) = buf(i) * w_filt(i, j)
        end do
        call fft_exec_1d(plan, buf, wrk, .true.)
        do i = 1, nx
          fld(i, j) = real(buf(i), dp)
        end do
        done_row(j) = .true.
      end if
    end do
  end subroutine apply_zonal_polar_filter

  !> Apply precomputed 5-smooth zonal FFT polar filter to TWO real 2D fields sharing
  !> the same real conjugate-symmetric weights in one complex FFT per latitude row.
  pure subroutine apply_zonal_polar_filter_pair(plan, fld_a, fld_b, w_filt, need_filt, nx, ny, buf, wrk)
    type(fft_plan_t), intent(in) :: plan
    integer, intent(in) :: nx, ny
    real(dp), intent(inout) :: fld_a(nx, ny), fld_b(nx, ny)
    real(dp), intent(in) :: w_filt(nx, ny)
    logical, intent(in) :: need_filt(ny)
    complex(dp), intent(inout) :: buf(nx), wrk(nx)
    integer :: i, j

    do j = 1, ny
      if (.not. need_filt(j)) cycle
      do i = 1, nx
        buf(i) = cmplx(fld_a(i, j), fld_b(i, j), kind=dp)
      end do
      call fft_exec_1d(plan, buf, wrk, .false.)
      do i = 1, nx
        buf(i) = buf(i) * w_filt(i, j)
      end do
      call fft_exec_1d(plan, buf, wrk, .true.)
      do i = 1, nx
        fld_a(i, j) = real(buf(i), dp)
        fld_b(i, j) = aimag(buf(i))
      end do
    end do
  end subroutine apply_zonal_polar_filter_pair

  !> Compute dimensionless discrete spherical Laplacian L(f) on a cell-centered field
  !> preserving global area-weighted integral sum(dmu_c * L(f)) = 0 to machine precision.
  pure subroutine sphere_laplacian_c(sim, f_in, f_out)
    type(sphere_swe_t), intent(in) :: sim
    real(dp), intent(in) :: f_in(sim%nlon, sim%nlat)
    real(dp), intent(out) :: f_out(sim%nlon, sim%nlat)
    call sphere_laplacian_c2(sim%nlon, sim%nlat, sim%cos_c, sim%cos_v, f_in, f_out)
  end subroutine sphere_laplacian_c

  pure subroutine sphere_laplacian_v(sim, f_in, f_out)
    type(sphere_swe_t), intent(in) :: sim
    real(dp), intent(in) :: f_in(sim%nlon, sim%nlat - 1)
    real(dp), intent(out) :: f_out(sim%nlon, sim%nlat - 1)
    call sphere_laplacian_v2(sim%nlon, sim%nlat, sim%cos_c, sim%cos_v, f_in, f_out)
  end subroutine sphere_laplacian_v

  !> Exact Sadourny (1975) energy-conserving spherical C-grid RHS tendencies.
  !> Vectorized unit-stride interior i-loops with periodic endpoints peeled.
  pure subroutine sphere_swe_rhs(sim, h_in, u_in, v_in, dhdt, dudt, dvdt, dt_scale)
    type(sphere_swe_t), intent(inout) :: sim
    real(dp), intent(in) :: h_in(sim%nlon, sim%nlat), u_in(sim%nlon, sim%nlat)
    real(dp), intent(in) :: v_in(sim%nlon, sim%nlat - 1)
    real(dp), intent(out) :: dhdt(sim%nlon, sim%nlat), dudt(sim%nlon, sim%nlat)
    real(dp), intent(out) :: dvdt(sim%nlon, sim%nlat - 1)
    real(dp), intent(in) :: dt_scale
    integer :: i, j, nx, ny
    real(dp) :: inv_a, inv_dlon, inv_dlat, inv_a_dlat, hd_rate
    real(dp) :: inv_a_dlon_cos, inv_a_dmu, inv_a_cosv, cvs, cvn, q_cos, cv_j
    real(dp) :: cc_j, cc_jp, f_vj, hq, zeta, ke_c, cor_u, cor_v

    nx = sim%nlon; ny = sim%nlat
    inv_a = 1.0_dp / SPHERE_RADIUS_M
    inv_dlon = 1.0_dp / sim%dlon
    inv_dlat = 1.0_dp / sim%dlat_eff
    inv_a_dlat = inv_a * inv_dlat

    ! 1. Mass fluxes U (east faces) and V = h*v*cos(phi) (north faces, V=0 at poles).
    do j = 1, ny
      do i = 1, nx - 1
        sim%uflux(i, j) = 0.5_dp * (h_in(i, j) + h_in(i + 1, j)) * u_in(i, j)
      end do
      sim%uflux(nx, j) = 0.5_dp * (h_in(nx, j) + h_in(1, j)) * u_in(nx, j)
    end do
    do j = 1, ny - 1
      cv_j = 0.5_dp * sim%cos_v(j)
      do i = 1, nx
        sim%vflux(i, j) = cv_j * (h_in(i, j) + h_in(i, j + 1)) * v_in(i, j)
      end do
    end do

    ! 2. Exact flux-form continuity (global mass conserved to machine precision) & Bernoulli Phi.
    ! South pole row j = 1 (v_s = 0).
    inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(1)
    inv_a_dmu = inv_a / sim%dmu_c(1)
    cvn = 0.25_dp * sim%cos_v(1) / sim%cos_c(1)
    dhdt(1, 1) = -(sim%uflux(1, 1) - sim%uflux(nx, 1)) * inv_a_dlon_cos - sim%vflux(1, 1) * inv_a_dmu
    ke_c = 0.25_dp * (u_in(nx, 1) * u_in(nx, 1) + u_in(1, 1) * u_in(1, 1)) + cvn * (v_in(1, 1) * v_in(1, 1))
    sim%phi(1, 1) = SPHERE_GRAV * (h_in(1, 1) + sim%hs(1, 1)) + ke_c
    do i = 2, nx
      dhdt(i, 1) = -(sim%uflux(i, 1) - sim%uflux(i - 1, 1)) * inv_a_dlon_cos - sim%vflux(i, 1) * inv_a_dmu
      ke_c = 0.25_dp * (u_in(i - 1, 1) * u_in(i - 1, 1) + u_in(i, 1) * u_in(i, 1)) + cvn * (v_in(i, 1) * v_in(i, 1))
      sim%phi(i, 1) = SPHERE_GRAV * (h_in(i, 1) + sim%hs(i, 1)) + ke_c
    end do

    ! Interior latitude rows j = 2 .. ny - 1.
    do j = 2, ny - 1
      inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(j)
      inv_a_dmu = inv_a / sim%dmu_c(j)
      cvs = 0.25_dp * sim%cos_v(j - 1) / sim%cos_c(j)
      cvn = 0.25_dp * sim%cos_v(j) / sim%cos_c(j)
      dhdt(1, j) = -(sim%uflux(1, j) - sim%uflux(nx, j)) * inv_a_dlon_cos - &
                   (sim%vflux(1, j) - sim%vflux(1, j - 1)) * inv_a_dmu
      ke_c = 0.25_dp * (u_in(nx, j) * u_in(nx, j) + u_in(1, j) * u_in(1, j)) + &
             cvs * (v_in(1, j - 1) * v_in(1, j - 1)) + cvn * (v_in(1, j) * v_in(1, j))
      sim%phi(1, j) = SPHERE_GRAV * (h_in(1, j) + sim%hs(1, j)) + ke_c
      do i = 2, nx
        dhdt(i, j) = -(sim%uflux(i, j) - sim%uflux(i - 1, j)) * inv_a_dlon_cos - &
                     (sim%vflux(i, j) - sim%vflux(i, j - 1)) * inv_a_dmu
        ke_c = 0.25_dp * (u_in(i - 1, j) * u_in(i - 1, j) + u_in(i, j) * u_in(i, j)) + &
               cvs * (v_in(i, j - 1) * v_in(i, j - 1)) + cvn * (v_in(i, j) * v_in(i, j))
        sim%phi(i, j) = SPHERE_GRAV * (h_in(i, j) + sim%hs(i, j)) + ke_c
      end do
    end do

    ! North pole row j = ny (v_n = 0).
    inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(ny)
    inv_a_dmu = inv_a / sim%dmu_c(ny)
    cvs = 0.25_dp * sim%cos_v(ny - 1) / sim%cos_c(ny)
    dhdt(1, ny) = -(sim%uflux(1, ny) - sim%uflux(nx, ny)) * inv_a_dlon_cos + sim%vflux(1, ny - 1) * inv_a_dmu
    ke_c = 0.25_dp * (u_in(nx, ny) * u_in(nx, ny) + u_in(1, ny) * u_in(1, ny)) + &
           cvs * (v_in(1, ny - 1) * v_in(1, ny - 1))
    sim%phi(1, ny) = SPHERE_GRAV * (h_in(1, ny) + sim%hs(1, ny)) + ke_c
    do i = 2, nx
      dhdt(i, ny) = -(sim%uflux(i, ny) - sim%uflux(i - 1, ny)) * inv_a_dlon_cos + sim%vflux(i, ny - 1) * inv_a_dmu
      ke_c = 0.25_dp * (u_in(i - 1, ny) * u_in(i - 1, ny) + u_in(i, ny) * u_in(i, ny)) + &
             cvs * (v_in(i, ny - 1) * v_in(i, ny - 1))
      sim%phi(i, ny) = SPHERE_GRAV * (h_in(i, ny) + sim%hs(i, ny)) + ke_c
    end do

    ! 3. Ertel potential vorticity q = (f + zeta) / h_q at interior corners (i+1/2, j+1/2).
    do j = 1, ny - 1
      inv_a_cosv = inv_a / sim%cos_v(j)
      cc_j  = sim%cos_c(j) * inv_dlat
      cc_jp = sim%cos_c(j + 1) * inv_dlat
      f_vj  = sim%f_v(j)
      do i = 1, nx - 1
        zeta = inv_a_cosv * ((v_in(i + 1, j) - v_in(i, j)) * inv_dlon - &
                             (u_in(i, j + 1) * cc_jp - u_in(i, j) * cc_j))
        sim%zeta_q(i, j) = zeta
        hq = 0.25_dp * (h_in(i, j) + h_in(i + 1, j) + h_in(i, j + 1) + h_in(i + 1, j + 1))
        sim%qv(i, j) = (f_vj + zeta) / max(H_MIN_SAFE, hq)
      end do
      zeta = inv_a_cosv * ((v_in(1, j) - v_in(nx, j)) * inv_dlon - &
                           (u_in(nx, j + 1) * cc_jp - u_in(nx, j) * cc_j))
      sim%zeta_q(nx, j) = zeta
      hq = 0.25_dp * (h_in(nx, j) + h_in(1, j) + h_in(nx, j + 1) + h_in(1, j + 1))
      sim%qv(nx, j) = (f_vj + zeta) / max(H_MIN_SAFE, hq)
    end do

    ! 4. Energy-conserving Sadourny (1975) zonal & meridional momentum tendencies.
    q_cos = 0.25_dp / sim%cos_c(1)
    inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(1)
    do i = 1, nx - 1
      cor_u = sim%qv(i, 1) * (sim%vflux(i, 1) + sim%vflux(i + 1, 1))
      dudt(i, 1) = q_cos * cor_u - (sim%phi(i + 1, 1) - sim%phi(i, 1)) * inv_a_dlon_cos
    end do
    cor_u = sim%qv(nx, 1) * (sim%vflux(nx, 1) + sim%vflux(1, 1))
    dudt(nx, 1) = q_cos * cor_u - (sim%phi(1, 1) - sim%phi(nx, 1)) * inv_a_dlon_cos

    do j = 2, ny - 1
      q_cos = 0.25_dp / sim%cos_c(j)
      inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(j)
      do i = 1, nx - 1
        cor_u = sim%qv(i, j)     * (sim%vflux(i, j)     + sim%vflux(i + 1, j)) + &
                sim%qv(i, j - 1) * (sim%vflux(i, j - 1) + sim%vflux(i + 1, j - 1))
        dudt(i, j) = q_cos * cor_u - (sim%phi(i + 1, j) - sim%phi(i, j)) * inv_a_dlon_cos
      end do
      cor_u = sim%qv(nx, j)     * (sim%vflux(nx, j)     + sim%vflux(1, j)) + &
              sim%qv(nx, j - 1) * (sim%vflux(nx, j - 1) + sim%vflux(1, j - 1))
      dudt(nx, j) = q_cos * cor_u - (sim%phi(1, j) - sim%phi(nx, j)) * inv_a_dlon_cos
    end do

    q_cos = 0.25_dp / sim%cos_c(ny)
    inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(ny)
    do i = 1, nx - 1
      cor_u = sim%qv(i, ny - 1) * (sim%vflux(i, ny - 1) + sim%vflux(i + 1, ny - 1))
      dudt(i, ny) = q_cos * cor_u - (sim%phi(i + 1, ny) - sim%phi(i, ny)) * inv_a_dlon_cos
    end do
    cor_u = sim%qv(nx, ny - 1) * (sim%vflux(nx, ny - 1) + sim%vflux(1, ny - 1))
    dudt(nx, ny) = q_cos * cor_u - (sim%phi(1, ny) - sim%phi(nx, ny)) * inv_a_dlon_cos

    do j = 1, ny - 1
      cor_v = sim%qv(1, j)  * (sim%uflux(1, j)  + sim%uflux(1, j + 1)) + &
              sim%qv(nx, j) * (sim%uflux(nx, j) + sim%uflux(nx, j + 1))
      dvdt(1, j) = -0.25_dp * cor_v - (sim%phi(1, j + 1) - sim%phi(1, j)) * inv_a_dlat
      do i = 2, nx
        cor_v = sim%qv(i, j)     * (sim%uflux(i, j)     + sim%uflux(i, j + 1)) + &
                sim%qv(i - 1, j) * (sim%uflux(i - 1, j) + sim%uflux(i - 1, j + 1))
        dvdt(i, j) = -0.25_dp * cor_v - (sim%phi(i, j + 1) - sim%phi(i, j)) * inv_a_dlat
      end do
    end do

    ! 5. Optional scale-selective 4th-order spherical hyperdiffusion (-nu4 * lap^2).
    if (sim%hyperdiff_coef > 0.0_dp .and. dt_scale > 0.0_dp) then
      hd_rate = sim%hyperdiff_coef / max(1.0e-12_dp, dt_scale)
      call sphere_laplacian_c2(nx, ny, sim%cos_c, sim%cos_v, h_in, sim%lap_h)
      call sphere_laplacian_c2(nx, ny, sim%cos_c, sim%cos_v, sim%lap_h, sim%lap2_h)
      dhdt = dhdt - hd_rate * sim%lap2_h

      call sphere_laplacian_c2(nx, ny, sim%cos_c, sim%cos_v, u_in, sim%lap_u)
      call sphere_laplacian_c2(nx, ny, sim%cos_c, sim%cos_v, sim%lap_u, sim%lap2_u)
      dudt = dudt - hd_rate * sim%lap2_u

      call sphere_laplacian_v2(nx, ny, sim%cos_c, sim%cos_v, v_in, sim%lap_v)
      call sphere_laplacian_v2(nx, ny, sim%cos_c, sim%cos_v, sim%lap_v, sim%lap2_v)
      dvdt = dvdt - hd_rate * sim%lap2_v
    end if

    ! 6. 5-smooth zonal FFT polar filter (paired complex packing halves FFT calls).
    if (sim%use_polar_filter) then
      call apply_zonal_polar_filter_pair(sim%fft_lon, dhdt, dudt, sim%w_filt_c, sim%need_filt_c, &
           nx, ny, sim%fft_buf, sim%fft_wrk)
      call apply_zonal_polar_filter(sim%fft_lon, dvdt, sim%w_filt_v, sim%need_filt_v, &
           nx, ny - 1, sim%fft_buf, sim%fft_wrk)
    end if
  end subroutine sphere_swe_rhs

  !> Advance one classical 4th-order Runge-Kutta step of exact size dt_sec.
  pure subroutine sphere_swe_step_rk4(sim, dt_sec)
    type(sphere_swe_t), intent(inout) :: sim
    real(dp), intent(in) :: dt_sec
    integer :: i, j

    sim%h0 = sim%h; sim%u0 = sim%u; sim%v0 = sim%v

    call sphere_swe_rhs(sim, sim%h0, sim%u0, sim%v0, sim%kh1, sim%ku1, sim%kv1, dt_sec)

    sim%ht = sim%h0 + 0.5_dp * dt_sec * sim%kh1
    sim%ut = sim%u0 + 0.5_dp * dt_sec * sim%ku1
    sim%vt = sim%v0 + 0.5_dp * dt_sec * sim%kv1
    call sphere_swe_rhs(sim, sim%ht, sim%ut, sim%vt, sim%kh2, sim%ku2, sim%kv2, dt_sec)

    sim%ht = sim%h0 + 0.5_dp * dt_sec * sim%kh2
    sim%ut = sim%u0 + 0.5_dp * dt_sec * sim%ku2
    sim%vt = sim%v0 + 0.5_dp * dt_sec * sim%kv2
    call sphere_swe_rhs(sim, sim%ht, sim%ut, sim%vt, sim%kh3, sim%ku3, sim%kv3, dt_sec)

    sim%ht = sim%h0 + dt_sec * sim%kh3
    sim%ut = sim%u0 + dt_sec * sim%ku3
    sim%vt = sim%v0 + dt_sec * sim%kv3
    call sphere_swe_rhs(sim, sim%ht, sim%ut, sim%vt, sim%kh4, sim%ku4, sim%kv4, dt_sec)

    sim%h = sim%h0 + (dt_sec / 6.0_dp) * (sim%kh1 + 2.0_dp * sim%kh2 + 2.0_dp * sim%kh3 + sim%kh4)
    sim%u = sim%u0 + (dt_sec / 6.0_dp) * (sim%ku1 + 2.0_dp * sim%ku2 + 2.0_dp * sim%ku3 + sim%ku4)
    sim%v = sim%v0 + (dt_sec / 6.0_dp) * (sim%kv1 + 2.0_dp * sim%kv2 + 2.0_dp * sim%kv3 + sim%kv4)

    do j = 1, sim%nlat
      do i = 1, sim%nlon
        if (sim%h(i, j) < H_MIN_SAFE) then
          sim%h(i, j) = H_MIN_SAFE
          sim%floor_repairs = sim%floor_repairs + 1
        end if
      end do
    end do

    sim%sim_time_s = sim%sim_time_s + dt_sec
    sim%step_count = sim%step_count + 1
  end subroutine sphere_swe_step_rk4

  !> Advance total_dt_s seconds using automatic CFL-safe RK4 substeps.
  pure subroutine sphere_swe_step(sim, total_dt_s)
    type(sphere_swe_t), intent(inout) :: sim
    real(dp), intent(in) :: total_dt_s
    real(dp) :: h_max, u_max, c_grav, dx_eff, dt_cfl, dt_sub
    integer :: nsub, s

    if (total_dt_s <= 0.0_dp) return
    h_max = max(100.0_dp, maxval(sim%h))
    u_max = max(maxval(abs(sim%u)), maxval(abs(sim%v)))
    c_grav = sqrt(SPHERE_GRAV * h_max) + u_max
    if (sim%use_polar_filter) then
      dx_eff = SPHERE_RADIUS_M * min(COS_POLAR_CRIT * sim%dlon, sim%dlat)
    else
      dx_eff = SPHERE_RADIUS_M * min(sim%cos_c(1) * sim%dlon, sim%dlat)
    end if
    dt_cfl = sim%cfl * dx_eff / max(1.0_dp, c_grav)
    nsub = max(1, ceiling(total_dt_s / max(1.0_dp, dt_cfl)))
    nsub = min(nsub, 2000)
    dt_sub = total_dt_s / real(nsub, dp)
    do s = 1, nsub
      call sphere_swe_step_rk4(sim, dt_sub)
    end do
  end subroutine sphere_swe_step

  !> Exact area-weighted global mass, total energy (KE + PE), potential enstrophy, and extrema.
  pure subroutine sphere_swe_diagnostics(sim, diag)
    type(sphere_swe_t), intent(in) :: sim
    type(sphere_swe_diag_t), intent(out) :: diag
    integer :: i, j, im, ip, nx, ny
    real(dp) :: a2, cell_a, h_c, hs_c, ke_c, u_c, v_c, spd, zeta, hq, q_ij, dmu_q
    real(dp) :: row_m(sim%nlon), row_ke(sim%nlon), row_pe(sim%nlon), row_pe_q(sim%nlon)
    real(dp) :: col_m(sim%nlat), col_ke(sim%nlat), col_pe(sim%nlat), col_q(sim%nlat - 1)

    nx = sim%nlon; ny = sim%nlat
    a2 = SPHERE_RADIUS_M * SPHERE_RADIUS_M
    diag = sphere_swe_diag_t()
    diag%min_h =  1.0e30_dp
    diag%max_h = -1.0e30_dp
    diag%floor_repairs = sim%floor_repairs

    do j = 1, ny
      cell_a = a2 * sim%dlon * sim%dmu_c(j)
      do i = 1, nx
        im = merge(nx, i - 1, i == 1)
        h_c  = sim%h(i, j)
        hs_c = sim%hs(i, j)
        if (h_c < diag%min_h) diag%min_h = h_c
        if (h_c > diag%max_h) diag%max_h = h_c

        ke_c = 0.25_dp * (sim%u(im, j)**2 + sim%u(i, j)**2)
        if (j > 1)  ke_c = ke_c + 0.25_dp * (sim%cos_v(j - 1) / sim%cos_c(j)) * (sim%v(i, j - 1)**2)
        if (j < ny) ke_c = ke_c + 0.25_dp * (sim%cos_v(j) / sim%cos_c(j)) * (sim%v(i, j)**2)

        u_c = 0.5_dp * (sim%u(im, j) + sim%u(i, j))
        v_c = 0.0_dp
        if (j > 1 .and. j < ny) then
          v_c = 0.5_dp * (sim%v(i, j - 1) + sim%v(i, j))
        else if (j == 1) then
          v_c = 0.5_dp * sim%v(i, 1)
        else
          v_c = 0.5_dp * sim%v(i, ny - 1)
        end if
        spd = hypot(u_c, v_c)
        if (spd > diag%max_speed) diag%max_speed = spd

        row_m(i)  = cell_a * h_c
        row_ke(i) = cell_a * h_c * ke_c
        row_pe(i) = cell_a * 0.5_dp * SPHERE_GRAV * ((h_c + hs_c)**2 - hs_c**2)
      end do
      col_m(j)  = pairwise_sum_dp(row_m, 1, nx)
      col_ke(j) = pairwise_sum_dp(row_ke, 1, nx)
      col_pe(j) = pairwise_sum_dp(row_pe, 1, nx)
    end do

    do j = 1, ny - 1
      dmu_q = a2 * sim%dlon * sim%dlat_eff * sim%cos_v(j)
      do i = 1, nx
        ip = merge(1, i + 1, i == nx)
        if (abs(sim%v(i, j)) > diag%max_abs_v) diag%max_abs_v = abs(sim%v(i, j))
        zeta = ((sim%v(ip, j) - sim%v(i, j)) / sim%dlon - &
                (sim%u(i, j + 1) * sim%cos_c(j + 1) - sim%u(i, j) * sim%cos_c(j)) / sim%dlat_eff) / &
               (SPHERE_RADIUS_M * sim%cos_v(j))
        if (abs(zeta) > diag%max_abs_zeta) diag%max_abs_zeta = abs(zeta)
        hq = 0.25_dp * (sim%h(i, j) + sim%h(ip, j) + sim%h(i, j + 1) + sim%h(ip, j + 1))
        q_ij = (sim%f_v(j) + zeta) / max(H_MIN_SAFE, hq)
        row_pe_q(i) = 0.5_dp * dmu_q * hq * (q_ij * q_ij)
      end do
      col_q(j) = pairwise_sum_dp(row_pe_q, 1, nx)
    end do

    diag%mass          = pairwise_sum_dp(col_m, 1, ny)
    diag%ke            = pairwise_sum_dp(col_ke, 1, ny)
    diag%pe            = pairwise_sum_dp(col_pe, 1, ny)
    diag%energy        = diag%ke + diag%pe
    diag%pot_enstrophy = pairwise_sum_dp(col_q, 1, ny - 1)
  end subroutine sphere_swe_diagnostics

  !> Export prognostic C-grid fields to swirltran_earth North-to-South cell centers.
  pure subroutine sphere_swe_export_earth(sim, u_out, v_out, vort_out, h_anom_out, pv_out)
    type(sphere_swe_t), intent(in) :: sim
    real(sp), intent(out) :: u_out(sim%nlon, sim%nlat), v_out(sim%nlon, sim%nlat)
    real(sp), intent(out) :: vort_out(sim%nlon, sim%nlat), h_anom_out(sim%nlon, sim%nlat)
    real(sp), intent(out), optional :: pv_out(sim%nlon, sim%nlat)
    integer :: i, j, im, ip, je, nx, ny
    real(dp) :: u_c, v_c, z_s, z_n, z_c, inv_a, f_c, h_rel

    nx = sim%nlon; ny = sim%nlat
    inv_a = 1.0_dp / SPHERE_RADIUS_M

    do j = 1, ny
      je = ny - j + 1
      do i = 1, nx
        im = merge(nx, i - 1, i == 1)
        ip = merge(1, i + 1, i == nx)
        u_c = 0.5_dp * (sim%u(im, j) + sim%u(i, j))
        if (j == 1) then
          v_c = 0.5_dp * sim%v(i, 1)
        else if (j == ny) then
          v_c = 0.5_dp * sim%v(i, ny - 1)
        else
          v_c = 0.5_dp * (sim%v(i, j - 1) + sim%v(i, j))
        end if
        z_s = 0.0_dp; z_n = 0.0_dp
        if (j > 1) then
          z_s = 0.5_dp * (inv_a / sim%cos_v(j - 1)) * ( &
                ((sim%v(ip, j - 1) - sim%v(i, j - 1)) + (sim%v(i, j - 1) - sim%v(im, j - 1))) / sim%dlon - &
                ((sim%u(i, j) + sim%u(im, j)) * sim%cos_c(j) - &
                 (sim%u(i, j - 1) + sim%u(im, j - 1)) * sim%cos_c(j - 1)) / sim%dlat_eff )
        end if
        if (j < ny) then
          z_n = 0.5_dp * (inv_a / sim%cos_v(j)) * ( &
                ((sim%v(ip, j) - sim%v(i, j)) + (sim%v(i, j) - sim%v(im, j))) / sim%dlon - &
                ((sim%u(i, j + 1) + sim%u(im, j + 1)) * sim%cos_c(j + 1) - &
                 (sim%u(i, j) + sim%u(im, j)) * sim%cos_c(j)) / sim%dlat_eff )
        end if
        if (j == 1) then
          z_c = z_n
        else if (j == ny) then
          z_c = z_s
        else
          z_c = 0.5_dp * (z_s + z_n)
        end if
        u_out(i, je) = real(u_c, sp)
        v_out(i, je) = real(v_c, sp)
        vort_out(i, je) = real(z_c, sp)
        h_anom_out(i, je) = real((sim%h(i, j) + sim%hs(i, j)) - sim%h_ref, sp)
        if (present(pv_out)) then
          f_c = 2.0_dp * SPHERE_OMEGA * sin(sim%lat_c(j))
          h_rel = max(0.25_dp, sim%h(i, j) / max(1000.0_dp, sim%h_ref))
          pv_out(i, je) = real(((f_c + z_c) / h_rel) / 2.0e-5_dp, sp)
        end if
      end do
    end do
  end subroutine sphere_swe_export_earth

  pure integer(i64) function sphere_swe_checksum(sim) result(crc)
    type(sphere_swe_t), intent(in) :: sim
    integer(i64) :: c1, c2, c3
    c1 = bit_checksum_dp(sim%h)
    c2 = bit_checksum_dp(sim%u)
    c3 = bit_checksum_dp(sim%v)
    crc = iand(ieor(c1, ieor(ishft(c2, 1), ishft(c3, 2))), 4294967295_i64)
  end function sphere_swe_checksum

  !===========================================================================
  ! Wave 51: 2-Layer Coupled Baroclinic Spherical Shallow-Water Core
  !===========================================================================

  subroutine sphere_swe2_init(sim, nlon, nlat, st, rho_ratio_in)
    type(sphere_swe2_t), intent(out) :: sim
    integer, intent(in) :: nlon, nlat
    type(status_t), intent(out) :: st
    real(dp), intent(in), optional :: rho_ratio_in
    integer :: i, j, k, m
    real(dp) :: lat_s, lat_n, s_k, rat

    st = status_ok()
    if (nlon < 16 .or. nlat < 8 .or. nlon > 1024 .or. nlat > 512) then
      st = status_fail(STAT_INVALID_ARG, 'sphere_swe2_init: grid must be in [16..1024] x [8..512]')
      return
    end if
    if (mod(nlon, 2) /= 0 .or. (.not. fft_is_5smooth(nlon))) then
      st = status_fail(STAT_INVALID_ARG, 'sphere_swe2_init: nlon must be even and 5-smooth')
      return
    end if
    if (present(rho_ratio_in)) then
      if (.not. ieee_is_finite(rho_ratio_in)) then
        st = status_fail(STAT_INVALID_ARG, 'sphere_swe2_init: rho_ratio must be in (0.1, 0.99)')
        return
      end if
      if (rho_ratio_in <= 0.1_dp .or. rho_ratio_in >= 0.99_dp) then
        st = status_fail(STAT_INVALID_ARG, 'sphere_swe2_init: rho_ratio must be in (0.1, 0.99)')
        return
      end if
      sim%rho_ratio = rho_ratio_in
    end if

    sim%nlon = nlon
    sim%nlat = nlat
    sim%dlon = TWO_PI_DP / real(nlon, dp)
    sim%dlat = PI_DP / real(nlat, dp)
    sim%dlat_eff = 2.0_dp * sin(0.5_dp * sim%dlat)

    call fft_plan_init(sim%fft_lon, nlon, st)
    if (.not. status_is_ok(st)) return

    allocate(sim%lon_c(nlon), sim%lon_u(nlon))
    allocate(sim%lat_c(nlat), sim%cos_c(nlat), sim%sin_c(nlat), sim%dmu_c(nlat))
    allocate(sim%lat_v(nlat - 1), sim%cos_v(nlat - 1), sim%f_v(nlat - 1))
    allocate(sim%w_filt_c(nlon, nlat), sim%w_filt_v(nlon, nlat - 1))
    allocate(sim%need_filt_c(nlat), sim%need_filt_v(nlat - 1))

    do i = 1, nlon
      sim%lon_c(i) = -PI_DP + (real(i, dp) - 0.5_dp) * sim%dlon
      sim%lon_u(i) = -PI_DP + real(i, dp) * sim%dlon
    end do
    do j = 1, nlat
      sim%lat_c(j) = -0.5_dp * PI_DP + (real(j, dp) - 0.5_dp) * sim%dlat
      sim%cos_c(j) = cos(sim%lat_c(j))
      sim%sin_c(j) = sin(sim%lat_c(j))
      lat_s = -0.5_dp * PI_DP + real(j - 1, dp) * sim%dlat
      lat_n = -0.5_dp * PI_DP + real(j, dp) * sim%dlat
      sim%dmu_c(j) = sin(lat_n) - sin(lat_s)
    end do
    do j = 1, nlat - 1
      sim%lat_v(j) = -0.5_dp * PI_DP + real(j, dp) * sim%dlat
      sim%cos_v(j) = cos(sim%lat_v(j))
      sim%f_v(j)   = 2.0_dp * SPHERE_OMEGA * sin(sim%lat_v(j))
    end do

    sim%w_filt_c = 1.0_dp
    sim%need_filt_c = .false.
    do j = 1, nlat
      if (sim%cos_c(j) < COS_POLAR_CRIT) then
        sim%need_filt_c(j) = .true.
        do k = 1, nlon
          m = k - 1
          if (m > nlon / 2) m = nlon - m
          if (m == 0) then
            sim%w_filt_c(k, j) = 1.0_dp
          else
            s_k = sin(0.5_dp * real(m, dp) * sim%dlon)
            rat = (sim%cos_c(j) / COS_POLAR_CRIT) / max(1.0e-12_dp, s_k)
            sim%w_filt_c(k, j) = min(1.0_dp, rat * rat)
          end if
        end do
      end if
    end do

    sim%w_filt_v = 1.0_dp
    sim%need_filt_v = .false.
    do j = 1, nlat - 1
      if (sim%cos_v(j) < COS_POLAR_CRIT) then
        sim%need_filt_v(j) = .true.
        do k = 1, nlon
          m = k - 1
          if (m > nlon / 2) m = nlon - m
          if (m == 0) then
            sim%w_filt_v(k, j) = 1.0_dp
          else
            s_k = sin(0.5_dp * real(m, dp) * sim%dlon)
            rat = (sim%cos_v(j) / COS_POLAR_CRIT) / max(1.0e-12_dp, s_k)
            sim%w_filt_v(k, j) = min(1.0_dp, rat * rat)
          end if
        end do
      end if
    end do

    allocate(sim%h(nlon, nlat, 2), sim%hs(nlon, nlat), sim%u(nlon, nlat, 2), sim%v(nlon, nlat - 1, 2))
    allocate(sim%h0(nlon, nlat, 2), sim%u0(nlon, nlat, 2), sim%v0(nlon, nlat - 1, 2))
    allocate(sim%ht(nlon, nlat, 2), sim%ut(nlon, nlat, 2), sim%vt(nlon, nlat - 1, 2))
    allocate(sim%kh1(nlon, nlat, 2), sim%ku1(nlon, nlat, 2), sim%kv1(nlon, nlat - 1, 2))
    allocate(sim%kh2(nlon, nlat, 2), sim%ku2(nlon, nlat, 2), sim%kv2(nlon, nlat - 1, 2))
    allocate(sim%kh3(nlon, nlat, 2), sim%ku3(nlon, nlat, 2), sim%kv3(nlon, nlat - 1, 2))
    allocate(sim%kh4(nlon, nlat, 2), sim%ku4(nlon, nlat, 2), sim%kv4(nlon, nlat - 1, 2))
    allocate(sim%uflux(nlon, nlat, 2), sim%vflux(nlon, nlat - 1, 2))
    allocate(sim%phi(nlon, nlat, 2), sim%qv(nlon, nlat - 1, 2))
    allocate(sim%lap_h(nlon, nlat), sim%lap_u(nlon, nlat), sim%lap_v(nlon, nlat - 1))
    allocate(sim%lap2_h(nlon, nlat), sim%lap2_u(nlon, nlat), sim%lap2_v(nlon, nlat - 1))
    allocate(sim%fft_buf(nlon), sim%fft_wrk(nlon))

    sim%h(:, :, 1) = sim%h1_ref
    sim%h(:, :, 2) = sim%h2_ref
    sim%hs = 0.0_dp
    sim%u  = 0.0_dp
    sim%v  = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%sim_time_s = 0.0_dp
  end subroutine sphere_swe2_init

  subroutine sphere_swe2_destroy(sim)
    type(sphere_swe2_t), intent(inout) :: sim
    call fft_plan_destroy(sim%fft_lon)
    if (allocated(sim%lon_c)) deallocate(sim%lon_c, sim%lon_u)
    if (allocated(sim%lat_c)) deallocate(sim%lat_c, sim%cos_c, sim%sin_c, sim%dmu_c)
    if (allocated(sim%lat_v)) deallocate(sim%lat_v, sim%cos_v, sim%f_v)
    if (allocated(sim%w_filt_c)) deallocate(sim%w_filt_c, sim%w_filt_v)
    if (allocated(sim%need_filt_c)) deallocate(sim%need_filt_c, sim%need_filt_v)
    if (allocated(sim%h)) deallocate(sim%h, sim%hs, sim%u, sim%v)
    if (allocated(sim%h0)) deallocate(sim%h0, sim%u0, sim%v0)
    if (allocated(sim%ht)) deallocate(sim%ht, sim%ut, sim%vt)
    if (allocated(sim%kh1)) deallocate(sim%kh1, sim%ku1, sim%kv1)
    if (allocated(sim%kh2)) deallocate(sim%kh2, sim%ku2, sim%kv2)
    if (allocated(sim%kh3)) deallocate(sim%kh3, sim%ku3, sim%kv3)
    if (allocated(sim%kh4)) deallocate(sim%kh4, sim%ku4, sim%kv4)
    if (allocated(sim%uflux)) deallocate(sim%uflux, sim%vflux, sim%phi, sim%qv)
    if (allocated(sim%lap_h)) deallocate(sim%lap_h, sim%lap_u, sim%lap_v)
    if (allocated(sim%lap2_h)) deallocate(sim%lap2_h, sim%lap2_u, sim%lap2_v)
    if (allocated(sim%fft_buf)) deallocate(sim%fft_buf, sim%fft_wrk)
    sim%nlon = 0; sim%nlat = 0
  end subroutine sphere_swe2_destroy

  !> Initialize exact discrete thermal-wind balanced 2-layer baroclinic zonal jets
  !> in both hemispheres (45N and 45S), with optional baroclinic interface perturbation
  !> and optional real global orography elev_in (meters).
  !> Default u_jet=55 m/s exceeds the Phillips (1954) critical shear (U_c ~ 21 m/s)
  !> and spontaneously converts APE -> EKE into extratropical cyclones and warm/cold fronts.
  pure subroutine sphere_swe2_init_baroclinic(sim, u_jet_in, amp_pert_in, hyperdiff_in, &
       both_hemi_in, elev_in, north_to_south)
    type(sphere_swe2_t), intent(inout) :: sim
    real(dp), intent(in), optional :: u_jet_in, amp_pert_in, hyperdiff_in
    logical, intent(in), optional :: both_hemi_in, north_to_south
    real(sp), intent(in), optional :: elev_in(:, :)
    integer :: nx, ny, i, j, it
    real(dp) :: u_jet, amp_p, phi_0, sig_phi, g_prime, inv_a, inv_dlat
    real(dp) :: u1_lat(sim%nlat), h1_lat(sim%nlat), h2_lat(sim%nlat), phi1_pot(sim%nlat)
    real(dp) :: zeta_j, hq_j, cor_j, mean_p, sum_dmu, env_n, env_s, pert, lon_i, lat_j
    logical :: both_hemi

    nx = sim%nlon; ny = sim%nlat
    u_jet = 55.0_dp
    if (present(u_jet_in)) u_jet = u_jet_in
    amp_p = 90.0_dp
    if (present(amp_pert_in)) amp_p = amp_pert_in
    sim%hyperdiff_coef = 6.0e-5_dp
    if (present(hyperdiff_in)) sim%hyperdiff_coef = max(0.0_dp, hyperdiff_in)
    both_hemi = .true.
    if (present(both_hemi_in)) both_hemi = both_hemi_in

    sim%sim_time_s = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%hs = 0.0_dp
    sim%h1_ref = 6000.0_dp
    sim%h2_ref = 6000.0_dp
    g_prime = SPHERE_GRAV * (1.0_dp - sim%rho_ratio)
    inv_a = 1.0_dp / SPHERE_RADIUS_M
    inv_dlat = 1.0_dp / sim%dlat_eff
    phi_0 = 45.0_dp * PI_DP / 180.0_dp
    sig_phi = 10.0_dp * PI_DP / 180.0_dp

    ! Smooth upper-tropospheric jet u1(phi), quiescent lower layer u2(phi) = 0.
    do j = 1, ny
      lat_j = sim%lat_c(j)
      env_n = exp(-((lat_j - phi_0) / sig_phi)**2)
      env_s = merge(exp(-((lat_j + phi_0) / sig_phi)**2), 0.0_dp, both_hemi)
      u1_lat(j) = u_jet * (env_n + env_s)
    end do

    ! Solve exact discrete C-grid thermal-wind balance (dv1/dt = dv2/dt = 0 to ~1e-15).
    h1_lat = sim%h1_ref
    h2_lat = sim%h2_ref
    sum_dmu = sum(sim%dmu_c)
    do it = 1, 40
      phi1_pot(1) = 0.0_dp
      do j = 1, ny - 1
        zeta_j = -(inv_a / sim%cos_v(j)) * &
             (u1_lat(j + 1) * sim%cos_c(j + 1) - u1_lat(j) * sim%cos_c(j)) * inv_dlat
        hq_j = 0.5_dp * (h1_lat(j) + h1_lat(j + 1))
        cor_j = 0.5_dp * ((sim%f_v(j) + zeta_j) / max(H_MIN_SAFE, hq_j)) * &
                (h1_lat(j) * u1_lat(j) + h1_lat(j + 1) * u1_lat(j + 1))
        phi1_pot(j + 1) = phi1_pot(j) - (SPHERE_RADIUS_M * sim%dlat_eff) * cor_j &
             - 0.5_dp * (u1_lat(j + 1)**2 - u1_lat(j)**2)
      end do
      mean_p = sum(sim%dmu_c * phi1_pot) / max(1.0e-12_dp, sum_dmu)
      do j = 1, ny
        h1_lat(j) = max(500.0_dp, sim%h1_ref + (phi1_pot(j) - mean_p) / max(1.0e-6_dp, g_prime))
        h2_lat(j) = max(500.0_dp, sim%h2_ref - sim%rho_ratio * (h1_lat(j) - sim%h1_ref))
      end do
    end do

    do j = 1, ny
      lat_j = sim%lat_c(j)
      env_n = exp(-((lat_j - phi_0) / (0.85_dp * sig_phi))**2)
      env_s = merge(exp(-((lat_j + phi_0) / (0.85_dp * sig_phi))**2), 0.0_dp, both_hemi)
      do i = 1, nx
        lon_i = sim%lon_c(i)
        ! Zero-mean wavenumber-5/6 baroclinic interface perturbation (preserves exact M1, M2).
        pert = amp_p * (env_n * (0.70_dp * cos(6.0_dp * lon_i) + 0.30_dp * sin(5.0_dp * lon_i + 0.7_dp)) + &
                        env_s * (0.70_dp * cos(6.0_dp * lon_i + 1.1_dp) + 0.30_dp * sin(5.0_dp * lon_i)))
        sim%h(i, j, 1) = h1_lat(j) - pert
        sim%h(i, j, 2) = h2_lat(j) + pert
        sim%u(i, j, 1) = u1_lat(j)
        sim%u(i, j, 2) = 0.0_dp
      end do
    end do
    sim%v = 0.0_dp
    if (present(elev_in)) then
      call apply_orography_2layer(sim, elev_in, north_to_south)
    end if
  end subroutine sphere_swe2_init_baroclinic

  !> Initialize 2-layer prognostic core from real North-to-South lat-lon wind fields
  !> (using vertical shear proxy u1 = 1.45*u_obs aloft, u2 = 0.55*u_obs near surface).
  pure subroutine sphere_swe2_init_from_latlon(sim, u_obs, v_obs, nlon_o, nlat_o)
    type(sphere_swe2_t), intent(inout) :: sim
    integer, intent(in) :: nlon_o, nlat_o
    real(sp), intent(in) :: u_obs(nlon_o, nlat_o), v_obs(nlon_o, nlat_o)
    integer :: i, j, io, jo, jo_s, nx, ny
    real(dp) :: fx, fy, u_c, v_c, u1_z(sim%nlat), h1_z(sim%nlat), h2_z(sim%nlat), p1(sim%nlat)
    real(dp) :: inv_a, inv_dlat, g_prime, zeta_j, hq_j, cor_j, mean_p, sum_dmu
    integer :: it

    nx = sim%nlon; ny = sim%nlat
    sim%sim_time_s = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%hs = 0.0_dp
    sim%hyperdiff_coef = 1.0e-4_dp
    sim%h1_ref = 5000.0_dp
    sim%h2_ref = 5000.0_dp

    do j = 1, ny
      fy = 1.0_dp + real(ny - j, dp) / real(max(1, ny - 1), dp) * real(nlat_o - 1, dp)
      jo = max(1, min(nlat_o, nint(fy)))
      u1_z(j) = 0.0_dp
      do i = 1, nx
        fx = 1.0_dp + real(i - 1, dp) / real(max(1, nx - 1), dp) * real(nlon_o - 1, dp)
        io = max(1, min(nlon_o, nint(fx)))
        if (ieee_is_finite(u_obs(io, jo))) then
          u_c = max(-65.0_dp, min(65.0_dp, real(u_obs(io, jo), dp)))
        else
          u_c = 0.0_dp
        end if
        sim%u(i, j, 1) = 1.45_dp * u_c
        sim%u(i, j, 2) = 0.55_dp * u_c
        u1_z(j) = u1_z(j) + (sim%u(i, j, 1) - sim%u(i, j, 2))
      end do
      u1_z(j) = u1_z(j) / real(nx, dp)
    end do

    do j = 1, ny - 1
      fy = 1.0_dp + (real(ny - j, dp) - 0.5_dp) / real(max(1, ny - 1), dp) * real(nlat_o - 1, dp)
      jo_s = max(1, min(nlat_o, nint(fy)))
      do i = 1, nx
        fx = 1.0_dp + real(i - 1, dp) / real(max(1, nx - 1), dp) * real(nlon_o - 1, dp)
        io = max(1, min(nlon_o, nint(fx)))
        if (ieee_is_finite(v_obs(io, jo_s))) then
          v_c = max(-55.0_dp, min(55.0_dp, real(v_obs(io, jo_s), dp)))
        else
          v_c = 0.0_dp
        end if
        sim%v(i, j, 1) = 1.25_dp * v_c
        sim%v(i, j, 2) = 0.65_dp * v_c
      end do
    end do

    g_prime = SPHERE_GRAV * (1.0_dp - sim%rho_ratio)
    inv_a = 1.0_dp / SPHERE_RADIUS_M
    inv_dlat = 1.0_dp / sim%dlat_eff
    h1_z = sim%h1_ref; h2_z = sim%h2_ref
    sum_dmu = sum(sim%dmu_c)
    do it = 1, 20
      p1(1) = 0.0_dp
      do j = 1, ny - 1
        zeta_j = -(inv_a / sim%cos_v(j)) * (u1_z(j + 1) * sim%cos_c(j + 1) - u1_z(j) * sim%cos_c(j)) * inv_dlat
        hq_j = 0.5_dp * (h1_z(j) + h1_z(j + 1))
        cor_j = 0.5_dp * ((sim%f_v(j) + zeta_j) / max(H_MIN_SAFE, hq_j)) * &
                (h1_z(j) * u1_z(j) + h1_z(j + 1) * u1_z(j + 1))
        p1(j + 1) = p1(j) - (SPHERE_RADIUS_M * sim%dlat_eff) * cor_j
      end do
      mean_p = sum(sim%dmu_c * p1) / max(1.0e-12_dp, sum_dmu)
      do j = 1, ny
        h1_z(j) = max(1000.0_dp, min(9000.0_dp, sim%h1_ref + (p1(j) - mean_p) / max(1.0e-6_dp, g_prime)))
        h2_z(j) = max(1000.0_dp, min(9000.0_dp, sim%h2_ref - sim%rho_ratio * (h1_z(j) - sim%h1_ref)))
      end do
    end do
    do j = 1, ny
      sim%h(:, j, 1) = h1_z(j)
      sim%h(:, j, 2) = h2_z(j)
    end do
  end subroutine sphere_swe2_init_from_latlon

  !> Two observed levels: upper from 250 hPa, lower from 850 hPa.
  !> Zonal shear is the actual layer difference. Missing values (non-finite
  !> or the scene-pack NODATA sentinel near -9999) become calm wind.
  pure subroutine sphere_swe2_init_from_two_levels(sim, u250, v250, u850, v850, nlon_o, nlat_o, &
       elev_in, north_to_south)
    type(sphere_swe2_t), intent(inout) :: sim
    integer, intent(in) :: nlon_o, nlat_o
    real(sp), intent(in) :: u250(nlon_o, nlat_o), v250(nlon_o, nlat_o)
    real(sp), intent(in) :: u850(nlon_o, nlat_o), v850(nlon_o, nlat_o)
    real(sp), intent(in), optional :: elev_in(:, :)
    logical, intent(in), optional :: north_to_south
    integer :: i, j, io, jo, jo_s, nx, ny, it
    real(dp) :: fx, fy, u_up, u_lo, v_up, v_lo
    real(dp) :: u1_z(sim%nlat), h1_z(sim%nlat), h2_z(sim%nlat), p1(sim%nlat)
    real(dp) :: inv_a, inv_dlat, g_prime, zeta_j, hq_j, cor_j, mean_p, sum_dmu

    nx = sim%nlon; ny = sim%nlat
    sim%sim_time_s = 0.0_dp
    sim%step_count = 0
    sim%floor_repairs = 0
    sim%hs = 0.0_dp
    sim%hyperdiff_coef = 1.0e-4_dp
    sim%h1_ref = 5000.0_dp
    sim%h2_ref = 5000.0_dp

    do j = 1, ny
      fy = 1.0_dp + real(ny - j, dp) / real(max(1, ny - 1), dp) * real(nlat_o - 1, dp)
      jo = max(1, min(nlat_o, nint(fy)))
      u1_z(j) = 0.0_dp
      do i = 1, nx
        fx = 1.0_dp + real(i - 1, dp) / real(max(1, nx - 1), dp) * real(nlon_o - 1, dp)
        io = max(1, min(nlon_o, nint(fx)))
        u_up = wind_or_calm(u250(io, jo), 65.0_dp)
        u_lo = wind_or_calm(u850(io, jo), 65.0_dp)
        sim%u(i, j, 1) = u_up
        sim%u(i, j, 2) = u_lo
        u1_z(j) = u1_z(j) + (u_up - u_lo)
      end do
      u1_z(j) = u1_z(j) / real(nx, dp)
    end do

    do j = 1, ny - 1
      fy = 1.0_dp + (real(ny - j, dp) - 0.5_dp) / real(max(1, ny - 1), dp) * real(nlat_o - 1, dp)
      jo_s = max(1, min(nlat_o, nint(fy)))
      do i = 1, nx
        fx = 1.0_dp + real(i - 1, dp) / real(max(1, nx - 1), dp) * real(nlon_o - 1, dp)
        io = max(1, min(nlon_o, nint(fx)))
        v_up = wind_or_calm(v250(io, jo_s), 55.0_dp)
        v_lo = wind_or_calm(v850(io, jo_s), 55.0_dp)
        sim%v(i, j, 1) = v_up
        sim%v(i, j, 2) = v_lo
      end do
    end do

    g_prime = SPHERE_GRAV * (1.0_dp - sim%rho_ratio)
    inv_a = 1.0_dp / SPHERE_RADIUS_M
    inv_dlat = 1.0_dp / sim%dlat_eff
    h1_z = sim%h1_ref; h2_z = sim%h2_ref
    sum_dmu = sum(sim%dmu_c)
    do it = 1, 20
      p1(1) = 0.0_dp
      do j = 1, ny - 1
        zeta_j = -(inv_a / sim%cos_v(j)) * &
             (u1_z(j + 1) * sim%cos_c(j + 1) - u1_z(j) * sim%cos_c(j)) * inv_dlat
        hq_j = 0.5_dp * (h1_z(j) + h1_z(j + 1))
        cor_j = 0.5_dp * ((sim%f_v(j) + zeta_j) / max(H_MIN_SAFE, hq_j)) * &
                (h1_z(j) * u1_z(j) + h1_z(j + 1) * u1_z(j + 1))
        p1(j + 1) = p1(j) - (SPHERE_RADIUS_M * sim%dlat_eff) * cor_j
      end do
      mean_p = sum(sim%dmu_c * p1) / max(1.0e-12_dp, sum_dmu)
      do j = 1, ny
        h1_z(j) = max(1000.0_dp, min(9000.0_dp, &
             sim%h1_ref + (p1(j) - mean_p) / max(1.0e-6_dp, g_prime)))
        h2_z(j) = max(1000.0_dp, min(9000.0_dp, &
             sim%h2_ref - sim%rho_ratio * (h1_z(j) - sim%h1_ref)))
      end do
    end do
    do j = 1, ny
      sim%h(:, j, 1) = h1_z(j)
      sim%h(:, j, 2) = h2_z(j)
    end do
    if (present(elev_in)) then
      call apply_orography_2layer(sim, elev_in, north_to_south)
    end if
  end subroutine sphere_swe2_init_from_two_levels

  !> Resample and Shapiro-smooth real Earth topography onto the 2-layer lower boundary hs,
  !> preserving positive lower-layer depth and hydrostatically consistent top surface.
  pure subroutine apply_orography_2layer(sim, elev_in, north_to_south)
    type(sphere_swe2_t), intent(inout) :: sim
    real(sp), intent(in) :: elev_in(:, :)
    logical, intent(in), optional :: north_to_south
    integer :: nx, ny, enlon, enlat, i, j, im, ip, jm, jp, ie, je, pass
    real(dp) :: fx, fy, h_cap
    real(dp), allocatable :: tmp(:, :)
    logical :: n2s

    nx = sim%nlon; ny = sim%nlat
    enlon = size(elev_in, 1); enlat = size(elev_in, 2)
    if (enlon < 4 .or. enlat < 2) return
    n2s = .true.
    if (present(north_to_south)) n2s = north_to_south

    do j = 1, ny
      if (n2s) then
        fy = 1.0_dp + real(ny - j, dp) / real(max(1, ny - 1), dp) * real(enlat - 1, dp)
      else
        fy = 1.0_dp + real(j - 1, dp) / real(max(1, ny - 1), dp) * real(enlat - 1, dp)
      end if
      je = max(1, min(enlat, nint(fy)))
      do i = 1, nx
        fx = 1.0_dp + real(i - 1, dp) / real(max(1, nx - 1), dp) * real(enlon - 1, dp)
        ie = max(1, min(enlon, nint(fx)))
        if (ieee_is_finite(elev_in(ie, je))) then
          sim%hs(i, j) = max(0.0_dp, real(elev_in(ie, je), dp)) * 0.55_dp
        else
          sim%hs(i, j) = 0.0_dp
        end if
      end do
    end do

    ! 3-pass spherical 1-2-1 Shapiro smoothing removes unresolvable grid-scale cliffs.
    allocate(tmp(nx, ny))
    do pass = 1, 3
      do j = 1, ny
        do i = 1, nx
          im = merge(nx, i - 1, i == 1)
          ip = merge(1, i + 1, i == nx)
          tmp(i, j) = 0.25_dp * sim%hs(im, j) + 0.50_dp * sim%hs(i, j) + 0.25_dp * sim%hs(ip, j)
        end do
      end do
      do j = 1, ny
        jm = max(1, j - 1); jp = min(ny, j + 1)
        do i = 1, nx
          sim%hs(i, j) = 0.25_dp * tmp(i, jm) + 0.50_dp * tmp(i, j) + 0.25_dp * tmp(i, jp)
        end do
      end do
    end do
    deallocate(tmp)

    ! Cap mountain height below 42% of local lower-layer depth so h2 remains deep & stable.
    do j = 1, ny
      do i = 1, nx
        h_cap = min(2800.0_dp, 0.42_dp * max(0.0_dp, sim%h(i, j, 2) - 1000.0_dp))
        sim%hs(i, j) = min(h_cap, max(0.0_dp, sim%hs(i, j)))
        sim%h(i, j, 2) = max(1000.0_dp, sim%h(i, j, 2) - sim%hs(i, j))
      end do
    end do
  end subroutine apply_orography_2layer

  !> Cell-center PV proxy (not the C-grid q used by the stepper) and the
  !> EKE/(EKE+APE) partition. A zero energy sum yields index 0.
  pure subroutine sphere_swe2_pv_lorenz(sim, pv)
    type(sphere_swe2_t), intent(in) :: sim
    type(sphere_swe2_pv_t), intent(out) :: pv
    type(sphere_swe2_diag_t) :: dg
    integer :: i, j, im, L, nx, ny
    real(dp) :: inv_a, cos_j, v_c, v_w, zeta, q, fcor, h_c
    real(dp) :: acc_q(2), acc_w(2), w

    pv = sphere_swe2_pv_t()
    call sphere_swe2_diagnostics(sim, dg)
    if (dg%eke + dg%ape > 0.0_dp) then
      pv%lorenz_index = dg%eke / (dg%eke + dg%ape)
    end if
    nx = sim%nlon
    ny = sim%nlat
    if (nx < 2 .or. ny < 3) return
    inv_a = 1.0_dp / SPHERE_RADIUS_M
    acc_q = 0.0_dp
    acc_w = 0.0_dp
    do L = 1, 2
      do j = 2, ny - 1
        cos_j = max(1.0e-12_dp, sim%cos_c(j))
        fcor = 2.0_dp * SPHERE_OMEGA * sim%sin_c(j)
        w = sim%dmu_c(j)
        do i = 1, nx
          im = merge(nx, i - 1, i == 1)
          v_c = 0.5_dp * (sim%v(i, j, L) + sim%v(i, j - 1, L))
          v_w = 0.5_dp * (sim%v(im, j, L) + sim%v(im, j - 1, L))
          zeta = (v_c - v_w) / (SPHERE_RADIUS_M * cos_j * sim%dlon) - &
               (sim%u(i, j, L) * sim%cos_c(j) - sim%u(i, j - 1, L) * sim%cos_c(j - 1)) * &
               inv_a / (sim%dlat_eff * cos_j)
          h_c = max(H_MIN_SAFE, sim%h(i, j, L))
          q = (fcor + zeta) / h_c
          acc_q(L) = acc_q(L) + w * q * q
          acc_w(L) = acc_w(L) + w
        end do
      end do
    end do
    if (acc_w(1) > 0.0_dp) pv%pv_rms1 = sqrt(acc_q(1) / acc_w(1))
    if (acc_w(2) > 0.0_dp) pv%pv_rms2 = sqrt(acc_q(2) / acc_w(2))
  end subroutine sphere_swe2_pv_lorenz

  pure function wind_or_calm(v, lim) result(w)
    real(sp), intent(in) :: v
    real(dp), intent(in) :: lim
    real(dp) :: w
    w = 0.0_dp
    if (.not. ieee_is_finite(real(v, dp))) return
    if (abs(real(v, dp) + 9999.0_dp) < 1.0_dp) return
    w = max(-lim, min(lim, real(v, dp)))
  end function wind_or_calm

  !> Vectorized branch-free spherical Laplacian on cell centers (cos_c cancels in zonal term).
  pure subroutine sphere_laplacian_c2(nx, ny, cos_c, cos_v, f_in, f_out)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: cos_c(ny), cos_v(ny - 1), f_in(nx, ny)
    real(dp), intent(out) :: f_out(nx, ny)
    integer :: i, j
    real(dp) :: inv_cc, cn, cs, cd

    ! South pole row j = 1 (cs = 0).
    inv_cc = 1.0_dp / max(1.0e-12_dp, cos_c(1))
    cn = cos_v(1) * inv_cc
    cd = -(2.0_dp + cn)
    f_out(1, 1)  = f_in(nx, 1) + f_in(2, 1) + cd * f_in(1, 1) + cn * f_in(1, 2)
    do i = 2, nx - 1
      f_out(i, 1) = f_in(i - 1, 1) + f_in(i + 1, 1) + cd * f_in(i, 1) + cn * f_in(i, 2)
    end do
    f_out(nx, 1) = f_in(nx - 1, 1) + f_in(1, 1) + cd * f_in(nx, 1) + cn * f_in(nx, 2)

    ! Interior rows j = 2 .. ny - 1.
    do j = 2, ny - 1
      inv_cc = 1.0_dp / max(1.0e-12_dp, cos_c(j))
      cn = cos_v(j) * inv_cc
      cs = cos_v(j - 1) * inv_cc
      cd = -(2.0_dp + cn + cs)
      f_out(1, j) = f_in(nx, j) + f_in(2, j) + cd * f_in(1, j) + cn * f_in(1, j + 1) + cs * f_in(1, j - 1)
      do i = 2, nx - 1
        f_out(i, j) = f_in(i - 1, j) + f_in(i + 1, j) + cd * f_in(i, j) + &
                      cn * f_in(i, j + 1) + cs * f_in(i, j - 1)
      end do
      f_out(nx, j) = f_in(nx - 1, j) + f_in(1, j) + cd * f_in(nx, j) + &
                     cn * f_in(nx, j + 1) + cs * f_in(nx, j - 1)
    end do

    ! North pole row j = ny (cn = 0).
    inv_cc = 1.0_dp / max(1.0e-12_dp, cos_c(ny))
    cs = cos_v(ny - 1) * inv_cc
    cd = -(2.0_dp + cs)
    f_out(1, ny)  = f_in(nx, ny) + f_in(2, ny) + cd * f_in(1, ny) + cs * f_in(1, ny - 1)
    do i = 2, nx - 1
      f_out(i, ny) = f_in(i - 1, ny) + f_in(i + 1, ny) + cd * f_in(i, ny) + cs * f_in(i, ny - 1)
    end do
    f_out(nx, ny) = f_in(nx - 1, ny) + f_in(1, ny) + cd * f_in(nx, ny) + cs * f_in(nx, ny - 1)
  end subroutine sphere_laplacian_c2

  pure subroutine sphere_laplacian_v2(nx, ny, cos_c, cos_v, f_in, f_out)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: cos_c(ny), cos_v(ny - 1), f_in(nx, ny - 1)
    real(dp), intent(out) :: f_out(nx, ny - 1)
    integer :: i, j, nyv
    real(dp) :: inv_cv, cn, cs, cd

    nyv = ny - 1
    if (nyv == 1) then
      f_out(1, 1) = f_in(nx, 1) - 2.0_dp * f_in(1, 1) + f_in(2, 1)
      do i = 2, nx - 1
        f_out(i, 1) = f_in(i - 1, 1) - 2.0_dp * f_in(i, 1) + f_in(i + 1, 1)
      end do
      f_out(nx, 1) = f_in(nx - 1, 1) - 2.0_dp * f_in(nx, 1) + f_in(1, 1)
      return
    end if

    inv_cv = 1.0_dp / max(1.0e-12_dp, cos_v(1))
    cn = cos_c(2) * inv_cv
    cd = -(2.0_dp + cn)
    f_out(1, 1) = f_in(nx, 1) + f_in(2, 1) + cd * f_in(1, 1) + cn * f_in(1, 2)
    do i = 2, nx - 1
      f_out(i, 1) = f_in(i - 1, 1) + f_in(i + 1, 1) + cd * f_in(i, 1) + cn * f_in(i, 2)
    end do
    f_out(nx, 1) = f_in(nx - 1, 1) + f_in(1, 1) + cd * f_in(nx, 1) + cn * f_in(nx, 2)

    do j = 2, nyv - 1
      inv_cv = 1.0_dp / max(1.0e-12_dp, cos_v(j))
      cn = cos_c(j + 1) * inv_cv
      cs = cos_c(j) * inv_cv
      cd = -(2.0_dp + cn + cs)
      f_out(1, j) = f_in(nx, j) + f_in(2, j) + cd * f_in(1, j) + cn * f_in(1, j + 1) + cs * f_in(1, j - 1)
      do i = 2, nx - 1
        f_out(i, j) = f_in(i - 1, j) + f_in(i + 1, j) + cd * f_in(i, j) + &
                      cn * f_in(i, j + 1) + cs * f_in(i, j - 1)
      end do
      f_out(nx, j) = f_in(nx - 1, j) + f_in(1, j) + cd * f_in(nx, j) + &
                     cn * f_in(nx, j + 1) + cs * f_in(nx, j - 1)
    end do

    inv_cv = 1.0_dp / max(1.0e-12_dp, cos_v(nyv))
    cs = cos_c(nyv) * inv_cv
    cd = -(2.0_dp + cs)
    f_out(1, nyv) = f_in(nx, nyv) + f_in(2, nyv) + cd * f_in(1, nyv) + cs * f_in(1, nyv - 1)
    do i = 2, nx - 1
      f_out(i, nyv) = f_in(i - 1, nyv) + f_in(i + 1, nyv) + cd * f_in(i, nyv) + cs * f_in(i, nyv - 1)
    end do
    f_out(nx, nyv) = f_in(nx - 1, nyv) + f_in(1, nyv) + cd * f_in(nx, nyv) + cs * f_in(nx, nyv - 1)
  end subroutine sphere_laplacian_v2

  !> Exact Sadourny (1975) energy-conserving 2-layer coupled spherical C-grid RHS.
  !> Vectorized unit-stride interior loops + paired complex polar FFTs.
  pure subroutine sphere_swe2_rhs(sim, h_in, u_in, v_in, dhdt, dudt, dvdt, dt_scale)
    type(sphere_swe2_t), intent(inout) :: sim
    real(dp), intent(in) :: h_in(sim%nlon, sim%nlat, 2), u_in(sim%nlon, sim%nlat, 2)
    real(dp), intent(in) :: v_in(sim%nlon, sim%nlat - 1, 2)
    real(dp), intent(out) :: dhdt(sim%nlon, sim%nlat, 2), dudt(sim%nlon, sim%nlat, 2)
    real(dp), intent(out) :: dvdt(sim%nlon, sim%nlat - 1, 2)
    real(dp), intent(in) :: dt_scale
    integer :: i, j, nx, ny, l
    real(dp) :: inv_a, inv_dlon, inv_dlat, inv_a_dlat, hd_rate, gam, g_h1
    real(dp) :: inv_a_dlon_cos, inv_a_dmu, inv_a_cosv, cvs, cvn, q_cos, cv_j
    real(dp) :: cc_j, cc_jp, f_vj, hq, zeta, ke_c, cor_u, cor_v

    nx = sim%nlon; ny = sim%nlat
    inv_a = 1.0_dp / SPHERE_RADIUS_M
    inv_dlon = 1.0_dp / sim%dlon
    inv_dlat = 1.0_dp / sim%dlat_eff
    inv_a_dlat = inv_a * inv_dlat
    gam = sim%rho_ratio

    do l = 1, 2
      do j = 1, ny
        do i = 1, nx - 1
          sim%uflux(i, j, l) = 0.5_dp * (h_in(i, j, l) + h_in(i + 1, j, l)) * u_in(i, j, l)
        end do
        sim%uflux(nx, j, l) = 0.5_dp * (h_in(nx, j, l) + h_in(1, j, l)) * u_in(nx, j, l)
      end do
      do j = 1, ny - 1
        cv_j = 0.5_dp * sim%cos_v(j)
        do i = 1, nx
          sim%vflux(i, j, l) = cv_j * (h_in(i, j, l) + h_in(i, j + 1, l)) * v_in(i, j, l)
        end do
      end do
    end do

    do l = 1, 2
      g_h1 = merge(1.0_dp, gam, l == 1)

      ! Continuity & Bernoulli potential: j = 1 (south pole).
      inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(1)
      inv_a_dmu = inv_a / sim%dmu_c(1)
      cvn = 0.25_dp * sim%cos_v(1) / sim%cos_c(1)
      dhdt(1, 1, l) = -(sim%uflux(1, 1, l) - sim%uflux(nx, 1, l)) * inv_a_dlon_cos - sim%vflux(1, 1, l) * inv_a_dmu
      ke_c = 0.25_dp * (u_in(nx, 1, l) * u_in(nx, 1, l) + u_in(1, 1, l) * u_in(1, 1, l)) + &
             cvn * (v_in(1, 1, l) * v_in(1, 1, l))
      sim%phi(1, 1, l) = SPHERE_GRAV * (g_h1 * h_in(1, 1, 1) + h_in(1, 1, 2) + sim%hs(1, 1)) + ke_c
      do i = 2, nx
        dhdt(i, 1, l) = -(sim%uflux(i, 1, l) - sim%uflux(i - 1, 1, l)) * inv_a_dlon_cos - &
                        sim%vflux(i, 1, l) * inv_a_dmu
        ke_c = 0.25_dp * (u_in(i - 1, 1, l) * u_in(i - 1, 1, l) + u_in(i, 1, l) * u_in(i, 1, l)) + &
               cvn * (v_in(i, 1, l) * v_in(i, 1, l))
        sim%phi(i, 1, l) = SPHERE_GRAV * (g_h1 * h_in(i, 1, 1) + h_in(i, 1, 2) + sim%hs(i, 1)) + ke_c
      end do

      ! Interior rows j = 2 .. ny - 1.
      do j = 2, ny - 1
        inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(j)
        inv_a_dmu = inv_a / sim%dmu_c(j)
        cvs = 0.25_dp * sim%cos_v(j - 1) / sim%cos_c(j)
        cvn = 0.25_dp * sim%cos_v(j) / sim%cos_c(j)
        dhdt(1, j, l) = -(sim%uflux(1, j, l) - sim%uflux(nx, j, l)) * inv_a_dlon_cos - &
                        (sim%vflux(1, j, l) - sim%vflux(1, j - 1, l)) * inv_a_dmu
        ke_c = 0.25_dp * (u_in(nx, j, l) * u_in(nx, j, l) + u_in(1, j, l) * u_in(1, j, l)) + &
               cvs * (v_in(1, j - 1, l) * v_in(1, j - 1, l)) + cvn * (v_in(1, j, l) * v_in(1, j, l))
        sim%phi(1, j, l) = SPHERE_GRAV * (g_h1 * h_in(1, j, 1) + h_in(1, j, 2) + sim%hs(1, j)) + ke_c
        do i = 2, nx
          dhdt(i, j, l) = -(sim%uflux(i, j, l) - sim%uflux(i - 1, j, l)) * inv_a_dlon_cos - &
                          (sim%vflux(i, j, l) - sim%vflux(i, j - 1, l)) * inv_a_dmu
          ke_c = 0.25_dp * (u_in(i - 1, j, l) * u_in(i - 1, j, l) + u_in(i, j, l) * u_in(i, j, l)) + &
                 cvs * (v_in(i, j - 1, l) * v_in(i, j - 1, l)) + cvn * (v_in(i, j, l) * v_in(i, j, l))
          sim%phi(i, j, l) = SPHERE_GRAV * (g_h1 * h_in(i, j, 1) + h_in(i, j, 2) + sim%hs(i, j)) + ke_c
        end do
      end do

      ! North pole row j = ny.
      inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(ny)
      inv_a_dmu = inv_a / sim%dmu_c(ny)
      cvs = 0.25_dp * sim%cos_v(ny - 1) / sim%cos_c(ny)
      dhdt(1, ny, l) = -(sim%uflux(1, ny, l) - sim%uflux(nx, ny, l)) * inv_a_dlon_cos + &
                       sim%vflux(1, ny - 1, l) * inv_a_dmu
      ke_c = 0.25_dp * (u_in(nx, ny, l) * u_in(nx, ny, l) + u_in(1, ny, l) * u_in(1, ny, l)) + &
             cvs * (v_in(1, ny - 1, l) * v_in(1, ny - 1, l))
      sim%phi(1, ny, l) = SPHERE_GRAV * (g_h1 * h_in(1, ny, 1) + h_in(1, ny, 2) + sim%hs(1, ny)) + ke_c
      do i = 2, nx
        dhdt(i, ny, l) = -(sim%uflux(i, ny, l) - sim%uflux(i - 1, ny, l)) * inv_a_dlon_cos + &
                         sim%vflux(i, ny - 1, l) * inv_a_dmu
        ke_c = 0.25_dp * (u_in(i - 1, ny, l) * u_in(i - 1, ny, l) + u_in(i, ny, l) * u_in(i, ny, l)) + &
               cvs * (v_in(i, ny - 1, l) * v_in(i, ny - 1, l))
        sim%phi(i, ny, l) = SPHERE_GRAV * (g_h1 * h_in(i, ny, 1) + h_in(i, ny, 2) + sim%hs(i, ny)) + ke_c
      end do

      ! Ertel PV at vorticity corners.
      do j = 1, ny - 1
        inv_a_cosv = inv_a / sim%cos_v(j)
        cc_j  = sim%cos_c(j) * inv_dlat
        cc_jp = sim%cos_c(j + 1) * inv_dlat
        f_vj  = sim%f_v(j)
        do i = 1, nx - 1
          zeta = inv_a_cosv * ((v_in(i + 1, j, l) - v_in(i, j, l)) * inv_dlon - &
                               (u_in(i, j + 1, l) * cc_jp - u_in(i, j, l) * cc_j))
          hq = 0.25_dp * (h_in(i, j, l) + h_in(i + 1, j, l) + h_in(i, j + 1, l) + h_in(i + 1, j + 1, l))
          sim%qv(i, j, l) = (f_vj + zeta) / max(H_MIN_SAFE, hq)
        end do
        zeta = inv_a_cosv * ((v_in(1, j, l) - v_in(nx, j, l)) * inv_dlon - &
                             (u_in(nx, j + 1, l) * cc_jp - u_in(nx, j, l) * cc_j))
        hq = 0.25_dp * (h_in(nx, j, l) + h_in(1, j, l) + h_in(nx, j + 1, l) + h_in(1, j + 1, l))
        sim%qv(nx, j, l) = (f_vj + zeta) / max(H_MIN_SAFE, hq)
      end do

      ! Momentum tendencies dudt & dvdt.
      q_cos = 0.25_dp / sim%cos_c(1)
      inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(1)
      do i = 1, nx - 1
        cor_u = sim%qv(i, 1, l) * (sim%vflux(i, 1, l) + sim%vflux(i + 1, 1, l))
        dudt(i, 1, l) = q_cos * cor_u - (sim%phi(i + 1, 1, l) - sim%phi(i, 1, l)) * inv_a_dlon_cos
      end do
      cor_u = sim%qv(nx, 1, l) * (sim%vflux(nx, 1, l) + sim%vflux(1, 1, l))
      dudt(nx, 1, l) = q_cos * cor_u - (sim%phi(1, 1, l) - sim%phi(nx, 1, l)) * inv_a_dlon_cos

      do j = 2, ny - 1
        q_cos = 0.25_dp / sim%cos_c(j)
        inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(j)
        do i = 1, nx - 1
          cor_u = sim%qv(i, j, l)     * (sim%vflux(i, j, l)     + sim%vflux(i + 1, j, l)) + &
                  sim%qv(i, j - 1, l) * (sim%vflux(i, j - 1, l) + sim%vflux(i + 1, j - 1, l))
          dudt(i, j, l) = q_cos * cor_u - (sim%phi(i + 1, j, l) - sim%phi(i, j, l)) * inv_a_dlon_cos
        end do
        cor_u = sim%qv(nx, j, l)     * (sim%vflux(nx, j, l)     + sim%vflux(1, j, l)) + &
                sim%qv(nx, j - 1, l) * (sim%vflux(nx, j - 1, l) + sim%vflux(1, j - 1, l))
        dudt(nx, j, l) = q_cos * cor_u - (sim%phi(1, j, l) - sim%phi(nx, j, l)) * inv_a_dlon_cos
      end do

      q_cos = 0.25_dp / sim%cos_c(ny)
      inv_a_dlon_cos = inv_a * inv_dlon / sim%cos_c(ny)
      do i = 1, nx - 1
        cor_u = sim%qv(i, ny - 1, l) * (sim%vflux(i, ny - 1, l) + sim%vflux(i + 1, ny - 1, l))
        dudt(i, ny, l) = q_cos * cor_u - (sim%phi(i + 1, ny, l) - sim%phi(i, ny, l)) * inv_a_dlon_cos
      end do
      cor_u = sim%qv(nx, ny - 1, l) * (sim%vflux(nx, ny - 1, l) + sim%vflux(1, ny - 1, l))
      dudt(nx, ny, l) = q_cos * cor_u - (sim%phi(1, ny, l) - sim%phi(nx, ny, l)) * inv_a_dlon_cos

      do j = 1, ny - 1
        cor_v = sim%qv(1, j, l)  * (sim%uflux(1, j, l)  + sim%uflux(1, j + 1, l)) + &
                sim%qv(nx, j, l) * (sim%uflux(nx, j, l) + sim%uflux(nx, j + 1, l))
        dvdt(1, j, l) = -0.25_dp * cor_v - (sim%phi(1, j + 1, l) - sim%phi(1, j, l)) * inv_a_dlat
        do i = 2, nx
          cor_v = sim%qv(i, j, l)     * (sim%uflux(i, j, l)     + sim%uflux(i, j + 1, l)) + &
                  sim%qv(i - 1, j, l) * (sim%uflux(i - 1, j, l) + sim%uflux(i - 1, j + 1, l))
          dvdt(i, j, l) = -0.25_dp * cor_v - (sim%phi(i, j + 1, l) - sim%phi(i, j, l)) * inv_a_dlat
        end do
      end do

      if (sim%hyperdiff_coef > 0.0_dp .and. dt_scale > 0.0_dp) then
        hd_rate = sim%hyperdiff_coef / max(1.0e-12_dp, dt_scale)
        call sphere_laplacian_c2(nx, ny, sim%cos_c, sim%cos_v, h_in(:, :, l), sim%lap_h)
        call sphere_laplacian_c2(nx, ny, sim%cos_c, sim%cos_v, sim%lap_h, sim%lap2_h)
        dhdt(:, :, l) = dhdt(:, :, l) - hd_rate * sim%lap2_h

        call sphere_laplacian_c2(nx, ny, sim%cos_c, sim%cos_v, u_in(:, :, l), sim%lap_u)
        call sphere_laplacian_c2(nx, ny, sim%cos_c, sim%cos_v, sim%lap_u, sim%lap2_u)
        dudt(:, :, l) = dudt(:, :, l) - hd_rate * sim%lap2_u

        call sphere_laplacian_v2(nx, ny, sim%cos_c, sim%cos_v, v_in(:, :, l), sim%lap_v)
        call sphere_laplacian_v2(nx, ny, sim%cos_c, sim%cos_v, sim%lap_v, sim%lap2_v)
        dvdt(:, :, l) = dvdt(:, :, l) - hd_rate * sim%lap2_v
      end if

      if (sim%use_polar_filter) then
        call apply_zonal_polar_filter_pair(sim%fft_lon, dhdt(:, :, l), dudt(:, :, l), &
             sim%w_filt_c, sim%need_filt_c, nx, ny, sim%fft_buf, sim%fft_wrk)
      end if
    end do

    ! Pair both layers of dvdt into a single complex FFT sweep (exact 2x reduction).
    if (sim%use_polar_filter) then
      call apply_zonal_polar_filter_pair(sim%fft_lon, dvdt(:, :, 1), dvdt(:, :, 2), &
           sim%w_filt_v, sim%need_filt_v, nx, ny - 1, sim%fft_buf, sim%fft_wrk)
    end if
  end subroutine sphere_swe2_rhs

  pure subroutine sphere_swe2_step_rk4(sim, dt_sec)
    type(sphere_swe2_t), intent(inout) :: sim
    real(dp), intent(in) :: dt_sec
    integer :: i, j, l

    sim%h0 = sim%h; sim%u0 = sim%u; sim%v0 = sim%v

    call sphere_swe2_rhs(sim, sim%h0, sim%u0, sim%v0, sim%kh1, sim%ku1, sim%kv1, dt_sec)

    sim%ht = sim%h0 + 0.5_dp * dt_sec * sim%kh1
    sim%ut = sim%u0 + 0.5_dp * dt_sec * sim%ku1
    sim%vt = sim%v0 + 0.5_dp * dt_sec * sim%kv1
    call sphere_swe2_rhs(sim, sim%ht, sim%ut, sim%vt, sim%kh2, sim%ku2, sim%kv2, dt_sec)

    sim%ht = sim%h0 + 0.5_dp * dt_sec * sim%kh2
    sim%ut = sim%u0 + 0.5_dp * dt_sec * sim%ku2
    sim%vt = sim%v0 + 0.5_dp * dt_sec * sim%kv2
    call sphere_swe2_rhs(sim, sim%ht, sim%ut, sim%vt, sim%kh3, sim%ku3, sim%kv3, dt_sec)

    sim%ht = sim%h0 + dt_sec * sim%kh3
    sim%ut = sim%u0 + dt_sec * sim%ku3
    sim%vt = sim%v0 + dt_sec * sim%kv3
    call sphere_swe2_rhs(sim, sim%ht, sim%ut, sim%vt, sim%kh4, sim%ku4, sim%kv4, dt_sec)

    sim%h = sim%h0 + (dt_sec / 6.0_dp) * (sim%kh1 + 2.0_dp * sim%kh2 + 2.0_dp * sim%kh3 + sim%kh4)
    sim%u = sim%u0 + (dt_sec / 6.0_dp) * (sim%ku1 + 2.0_dp * sim%ku2 + 2.0_dp * sim%ku3 + sim%ku4)
    sim%v = sim%v0 + (dt_sec / 6.0_dp) * (sim%kv1 + 2.0_dp * sim%kv2 + 2.0_dp * sim%kv3 + sim%kv4)

    do l = 1, 2
      do j = 1, sim%nlat
        do i = 1, sim%nlon
          if (sim%h(i, j, l) < H_MIN_SAFE) then
            sim%h(i, j, l) = H_MIN_SAFE
            sim%floor_repairs = sim%floor_repairs + 1
          end if
        end do
      end do
    end do

    sim%sim_time_s = sim%sim_time_s + dt_sec
    sim%step_count = sim%step_count + 1
  end subroutine sphere_swe2_step_rk4

  pure subroutine sphere_swe2_step(sim, total_dt_s)
    type(sphere_swe2_t), intent(inout) :: sim
    real(dp), intent(in) :: total_dt_s
    real(dp) :: h_tot_max, u_max, c_grav, dx_eff, dt_cfl, dt_sub
    integer :: nsub, s

    if (total_dt_s <= 0.0_dp) return
    h_tot_max = max(200.0_dp, maxval(sim%h(:, :, 1) + sim%h(:, :, 2)))
    u_max = max(maxval(abs(sim%u)), maxval(abs(sim%v)))
    c_grav = sqrt(SPHERE_GRAV * h_tot_max) + u_max
    if (sim%use_polar_filter) then
      dx_eff = SPHERE_RADIUS_M * min(COS_POLAR_CRIT * sim%dlon, sim%dlat)
    else
      dx_eff = SPHERE_RADIUS_M * min(sim%cos_c(1) * sim%dlon, sim%dlat)
    end if
    dt_cfl = sim%cfl * dx_eff / max(1.0_dp, c_grav)
    nsub = max(1, ceiling(total_dt_s / max(1.0_dp, dt_cfl)))
    nsub = min(nsub, 3000)
    dt_sub = total_dt_s / real(nsub, dp)
    do s = 1, nsub
      call sphere_swe2_step_rk4(sim, dt_sub)
    end do
  end subroutine sphere_swe2_step

  !> Exact 2-layer mass, total energy (density-weighted), EKE, APE, and vertical phase tilt.
  pure subroutine sphere_swe2_diagnostics(sim, dg)
    type(sphere_swe2_t), intent(in) :: sim
    type(sphere_swe2_diag_t), intent(out) :: dg
    integer :: i, j, im, nx, ny, jm_mid
    real(dp) :: a2, cell_a, h1_c, h2_c, hs_c, ke1_c, ke2_c, u1_c, v1_c, u2_c, v2_c
    real(dp) :: u1_bar, u2_bar, eke1_c, eke2_c, spd1, spd2, gam, area_tot, h1_m, h2_m, pe_flat
    real(dp) :: row_m1(sim%nlon), row_m2(sim%nlon), row_k1(sim%nlon), row_k2(sim%nlon)
    real(dp) :: row_ek(sim%nlon), row_pe(sim%nlon)
    real(dp) :: col_m1(sim%nlat), col_m2(sim%nlat), col_k1(sim%nlat), col_k2(sim%nlat)
    real(dp) :: col_ek(sim%nlat), col_pe(sim%nlat)
    real(dp) :: c1_r, c1_i, c2_r, c2_i, ang1, ang2, d_ang, lon_i

    nx = sim%nlon; ny = sim%nlat
    a2 = SPHERE_RADIUS_M * SPHERE_RADIUS_M
    gam = sim%rho_ratio
    dg = sphere_swe2_diag_t()
    dg%min_h1 = 1.0e30_dp; dg%min_h2 = 1.0e30_dp
    dg%floor_repairs = sim%floor_repairs

    do j = 1, ny
      cell_a = a2 * sim%dlon * sim%dmu_c(j)
      u1_bar = pairwise_sum_dp(sim%u(:, j, 1), 1, nx) / real(nx, dp)
      u2_bar = pairwise_sum_dp(sim%u(:, j, 2), 1, nx) / real(nx, dp)
      do i = 1, nx
        im = merge(nx, i - 1, i == 1)
        h1_c = sim%h(i, j, 1); h2_c = sim%h(i, j, 2); hs_c = sim%hs(i, j)
        if (h1_c < dg%min_h1) dg%min_h1 = h1_c
        if (h2_c < dg%min_h2) dg%min_h2 = h2_c

        ke1_c = 0.25_dp * (sim%u(im, j, 1)**2 + sim%u(i, j, 1)**2)
        ke2_c = 0.25_dp * (sim%u(im, j, 2)**2 + sim%u(i, j, 2)**2)
        eke1_c = 0.25_dp * ((sim%u(im, j, 1) - u1_bar)**2 + (sim%u(i, j, 1) - u1_bar)**2)
        eke2_c = 0.25_dp * ((sim%u(im, j, 2) - u2_bar)**2 + (sim%u(i, j, 2) - u2_bar)**2)
        if (j > 1) then
          ke1_c  = ke1_c  + 0.25_dp * (sim%cos_v(j - 1) / sim%cos_c(j)) * (sim%v(i, j - 1, 1)**2)
          ke2_c  = ke2_c  + 0.25_dp * (sim%cos_v(j - 1) / sim%cos_c(j)) * (sim%v(i, j - 1, 2)**2)
          eke1_c = eke1_c + 0.25_dp * (sim%cos_v(j - 1) / sim%cos_c(j)) * (sim%v(i, j - 1, 1)**2)
          eke2_c = eke2_c + 0.25_dp * (sim%cos_v(j - 1) / sim%cos_c(j)) * (sim%v(i, j - 1, 2)**2)
        end if
        if (j < ny) then
          ke1_c  = ke1_c  + 0.25_dp * (sim%cos_v(j) / sim%cos_c(j)) * (sim%v(i, j, 1)**2)
          ke2_c  = ke2_c  + 0.25_dp * (sim%cos_v(j) / sim%cos_c(j)) * (sim%v(i, j, 2)**2)
          eke1_c = eke1_c + 0.25_dp * (sim%cos_v(j) / sim%cos_c(j)) * (sim%v(i, j, 1)**2)
          eke2_c = eke2_c + 0.25_dp * (sim%cos_v(j) / sim%cos_c(j)) * (sim%v(i, j, 2)**2)
        end if

        u1_c = 0.5_dp * (sim%u(im, j, 1) + sim%u(i, j, 1))
        u2_c = 0.5_dp * (sim%u(im, j, 2) + sim%u(i, j, 2))
        if (j == 1) then
          v1_c = 0.5_dp * sim%v(i, 1, 1); v2_c = 0.5_dp * sim%v(i, 1, 2)
        else if (j == ny) then
          v1_c = 0.5_dp * sim%v(i, ny - 1, 1); v2_c = 0.5_dp * sim%v(i, ny - 1, 2)
        else
          v1_c = 0.5_dp * (sim%v(i, j - 1, 1) + sim%v(i, j, 1))
          v2_c = 0.5_dp * (sim%v(i, j - 1, 2) + sim%v(i, j, 2))
        end if
        spd1 = hypot(u1_c, v1_c); spd2 = hypot(u2_c, v2_c)
        if (spd1 > dg%max_speed1) dg%max_speed1 = spd1
        if (spd2 > dg%max_speed2) dg%max_speed2 = spd2

        row_m1(i) = cell_a * h1_c
        row_m2(i) = cell_a * h2_c
        row_k1(i) = cell_a * gam * h1_c * ke1_c
        row_k2(i) = cell_a * h2_c * ke2_c
        row_ek(i) = cell_a * (gam * h1_c * eke1_c + h2_c * eke2_c)
        row_pe(i) = cell_a * 0.5_dp * SPHERE_GRAV * &
                    (gam * (h1_c + h2_c + hs_c)**2 + (1.0_dp - gam) * (h2_c + hs_c)**2 - hs_c**2)
      end do
      col_m1(j) = pairwise_sum_dp(row_m1, 1, nx)
      col_m2(j) = pairwise_sum_dp(row_m2, 1, nx)
      col_k1(j) = pairwise_sum_dp(row_k1, 1, nx)
      col_k2(j) = pairwise_sum_dp(row_k2, 1, nx)
      col_ek(j) = pairwise_sum_dp(row_ek, 1, nx)
      col_pe(j) = pairwise_sum_dp(row_pe, 1, nx)
    end do

    dg%max_abs_v1 = maxval(abs(sim%v(:, :, 1)))
    dg%max_abs_v2 = maxval(abs(sim%v(:, :, 2)))
    dg%mass1  = pairwise_sum_dp(col_m1, 1, ny)
    dg%mass2  = pairwise_sum_dp(col_m2, 1, ny)
    dg%ke1    = pairwise_sum_dp(col_k1, 1, ny)
    dg%ke2    = pairwise_sum_dp(col_k2, 1, ny)
    dg%eke    = pairwise_sum_dp(col_ek, 1, ny)
    dg%pe     = pairwise_sum_dp(col_pe, 1, ny)
    dg%energy = dg%ke1 + dg%ke2 + dg%pe

    area_tot = 4.0_dp * PI_DP * a2
    h1_m = dg%mass1 / area_tot
    h2_m = dg%mass2 / area_tot
    pe_flat = area_tot * 0.5_dp * SPHERE_GRAV * (gam * (h1_m + h2_m)**2 + (1.0_dp - gam) * h2_m**2)
    dg%ape = max(0.0_dp, dg%pe - pe_flat)

    ! Wavenumber-6 upper-vs-lower Montgomery-potential vertical phase tilt at 45N (>0 = westward with height).
    jm_mid = max(1, min(ny, nint(0.75_dp * real(ny, dp))))
    c1_r = 0.0_dp; c1_i = 0.0_dp; c2_r = 0.0_dp; c2_i = 0.0_dp
    do i = 1, nx
      lon_i = sim%lon_c(i)
      h1_c = SPHERE_GRAV * (sim%h(i, jm_mid, 1) + sim%h(i, jm_mid, 2))
      h2_c = SPHERE_GRAV * (gam * sim%h(i, jm_mid, 1) + sim%h(i, jm_mid, 2))
      c1_r = c1_r + h1_c * cos(6.0_dp * lon_i)
      c1_i = c1_i + h1_c * sin(6.0_dp * lon_i)
      c2_r = c2_r + h2_c * cos(6.0_dp * lon_i)
      c2_i = c2_i + h2_c * sin(6.0_dp * lon_i)
    end do
    if (hypot(c1_r, c1_i) > 1.0e-6_dp .and. hypot(c2_r, c2_i) > 1.0e-6_dp) then
      ang1 = atan2(c1_i, c1_r)
      ang2 = atan2(c2_i, c2_r)
      d_ang = modulo(ang2 - ang1 + PI_DP, TWO_PI_DP) - PI_DP
      dg%phase_tilt_deg = d_ang * 180.0_dp / PI_DP
    end if
  end subroutine sphere_swe2_diagnostics

  !> Export 2-layer baroclinic prognostic fields to swirltran_earth (North-to-South):
  !> winds (jet+cyclone blend), vorticity, baroclinic frontal temperature anomaly [C],
  !> and warm-conveyor-belt cyclone cloud fraction [0..1].
  pure subroutine sphere_swe2_export_earth(sim, u_out, v_out, vort_out, temp_anom_out, cloud_out, h_out, pv_out)
    type(sphere_swe2_t), intent(in) :: sim
    real(sp), intent(out) :: u_out(sim%nlon, sim%nlat), v_out(sim%nlon, sim%nlat)
    real(sp), intent(out) :: vort_out(sim%nlon, sim%nlat), temp_anom_out(sim%nlon, sim%nlat)
    real(sp), intent(out) :: cloud_out(sim%nlon, sim%nlat)
    real(sp), intent(out), optional :: h_out(sim%nlon, sim%nlat), pv_out(sim%nlon, sim%nlat)
    integer :: i, j, im, ip, je, nx, ny
    real(dp) :: u1_c, v1_c, u2_c, v2_c, z_s, z_n, z_c, z1_s, z1_n, z1_c, inv_a
    real(dp) :: h2_bar, h2_eddy, dh2_dx, dh2_dy, cyc_v, cld, f_c, h1_rel

    nx = sim%nlon; ny = sim%nlat
    inv_a = 1.0_dp / SPHERE_RADIUS_M

    do j = 1, ny
      je = ny - j + 1
      h2_bar = sum(sim%h(:, j, 2)) / real(nx, dp)
      do i = 1, nx
        im = merge(nx, i - 1, i == 1)
        ip = merge(1, i + 1, i == nx)
        u1_c = 0.5_dp * (sim%u(im, j, 1) + sim%u(i, j, 1))
        u2_c = 0.5_dp * (sim%u(im, j, 2) + sim%u(i, j, 2))
        if (j == 1) then
          v1_c = 0.5_dp * sim%v(i, 1, 1); v2_c = 0.5_dp * sim%v(i, 1, 2)
        else if (j == ny) then
          v1_c = 0.5_dp * sim%v(i, ny - 1, 1); v2_c = 0.5_dp * sim%v(i, ny - 1, 2)
        else
          v1_c = 0.5_dp * (sim%v(i, j - 1, 1) + sim%v(i, j, 1))
          v2_c = 0.5_dp * (sim%v(i, j - 1, 2) + sim%v(i, j, 2))
        end if

        ! Layer-1 and Layer-2 relative vorticity (combined tropospheric cyclonic signature).
        z_s = 0.0_dp; z_n = 0.0_dp; z1_s = 0.0_dp; z1_n = 0.0_dp
        if (j > 1) then
          z_s = 0.5_dp * (inv_a / sim%cos_v(j - 1)) * ( &
                ((sim%v(ip, j - 1, 2) - sim%v(i, j - 1, 2)) + (sim%v(i, j - 1, 2) - sim%v(im, j - 1, 2))) / sim%dlon - &
                ((sim%u(i, j, 2) + sim%u(im, j, 2)) * sim%cos_c(j) - &
                 (sim%u(i, j - 1, 2) + sim%u(im, j - 1, 2)) * sim%cos_c(j - 1)) / sim%dlat_eff )
          z1_s = 0.5_dp * (inv_a / sim%cos_v(j - 1)) * ( &
                ((sim%v(ip, j - 1, 1) - sim%v(i, j - 1, 1)) + (sim%v(i, j - 1, 1) - sim%v(im, j - 1, 1))) / sim%dlon - &
                ((sim%u(i, j, 1) + sim%u(im, j, 1)) * sim%cos_c(j) - &
                 (sim%u(i, j - 1, 1) + sim%u(im, j - 1, 1)) * sim%cos_c(j - 1)) / sim%dlat_eff )
        end if
        if (j < ny) then
          z_n = 0.5_dp * (inv_a / sim%cos_v(j)) * ( &
                ((sim%v(ip, j, 2) - sim%v(i, j, 2)) + (sim%v(i, j, 2) - sim%v(im, j, 2))) / sim%dlon - &
                ((sim%u(i, j + 1, 2) + sim%u(im, j + 1, 2)) * sim%cos_c(j + 1) - &
                 (sim%u(i, j, 2) + sim%u(im, j, 2)) * sim%cos_c(j)) / sim%dlat_eff )
          z1_n = 0.5_dp * (inv_a / sim%cos_v(j)) * ( &
                ((sim%v(ip, j, 1) - sim%v(i, j, 1)) + (sim%v(i, j, 1) - sim%v(im, j, 1))) / sim%dlon - &
                ((sim%u(i, j + 1, 1) + sim%u(im, j + 1, 1)) * sim%cos_c(j + 1) - &
                 (sim%u(i, j, 1) + sim%u(im, j, 1)) * sim%cos_c(j)) / sim%dlat_eff )
        end if
        if (j == 1) then
          z_c = z_n; z1_c = z1_n
        else if (j == ny) then
          z_c = z_s; z1_c = z1_s
        else
          z_c = 0.5_dp * (z_s + z_n)
          z1_c = 0.5_dp * (z1_s + z1_n)
        end if

        ! Eddy interface depression -(h2 - h2_bar(phi)) = warm/cold frontal temperature wave;
        ! frontal clouds form in cyclonic lows and steep warm/cold frontal gradients.
        h2_eddy = sim%h(i, j, 2) - h2_bar
        dh2_dx = (sim%h(ip, j, 2) - sim%h(im, j, 2)) / max(1.0_dp, 2.0_dp * SPHERE_RADIUS_M * sim%cos_c(j) * sim%dlon)
        dh2_dy = 0.0_dp
        if (j > 1 .and. j < ny) then
          dh2_dy = ((sim%h(i, j + 1, 2) - sim%h(i, j - 1, 2)) - &
                    (sum(sim%h(:, j + 1, 2)) - sum(sim%h(:, j - 1, 2))) / real(nx, dp)) / &
                   (2.0_dp * SPHERE_RADIUS_M * sim%dlat_eff)
        end if
        cyc_v = max(0.0_dp, sign(1.0_dp, sim%lat_c(j)) * (0.65_dp * z_c + 0.35_dp * z1_c))
        cld = min(0.95_dp, 0.58_dp * min(1.0_dp, cyc_v / 3.0e-5_dp) + &
                           0.42_dp * min(1.0_dp, hypot(dh2_dx, dh2_dy) / 8.0e-4_dp))

        u_out(i, je) = real(0.55_dp * u1_c + 0.45_dp * u2_c, sp)
        v_out(i, je) = real(0.55_dp * v1_c + 0.45_dp * v2_c, sp)
        vort_out(i, je) = real(0.50_dp * z1_c + 0.50_dp * z_c, sp)
        temp_anom_out(i, je) = real(max(-24.0_dp, min(24.0_dp, -0.028_dp * h2_eddy)), sp)
        cloud_out(i, je) = real(cld, sp)
        if (present(h_out)) h_out(i, je) = real(sim%h(i, j, 1) + sim%h(i, j, 2) + sim%hs(i, j), sp)
        if (present(pv_out)) then
          f_c = 2.0_dp * SPHERE_OMEGA * sin(sim%lat_c(j))
          h1_rel = max(0.25_dp, sim%h(i, j, 1) / max(1000.0_dp, sim%h1_ref))
          pv_out(i, je) = real(((f_c + z1_c) / h1_rel) / 2.0e-5_dp, sp)
        end if
      end do
    end do
  end subroutine sphere_swe2_export_earth

  pure integer(i64) function sphere_swe2_checksum(sim) result(crc)
    type(sphere_swe2_t), intent(in) :: sim
    integer(i64) :: c1, c2, c3, c4
    c1 = bit_checksum_dp(sim%h(:, :, 1))
    c2 = bit_checksum_dp(sim%h(:, :, 2))
    c3 = bit_checksum_dp(sim%u(:, :, 1))
    c4 = bit_checksum_dp(sim%u(:, :, 2))
    crc = iand(ieor(c1, ieor(ishft(c2, 1), ieor(ishft(c3, 2), ishft(c4, 3)))), 4294967295_i64)
  end function sphere_swe2_checksum

end module swirltran_sphere_swe
