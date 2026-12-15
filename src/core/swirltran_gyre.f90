!> Wave 19 wind-driven ocean double-gyre & western boundary current solver
!> (Stommel 1948 / Munk 1950 barotropic quasi-geostrophic vorticity equation).
!>
!> Solves on a closed rectangular ocean basin [0, Lx] x [0, Ly] with free-slip
!> coastal walls (psi = 0, zeta = 0 on boundary) in real64:
!>   dzeta/dt + J_A(psi, zeta) + beta * dpsi/dx = -r * zeta + nu * lap(zeta) + F(y)
!>   lap(psi) = zeta
!> where J_A is the Arakawa (1966) energy- and enstrophy-conserving Jacobian,
!> Poisson inversion uses an exact orthonormal DST-I sine-transform basis in real64,
!> and time integration uses classical 4th-order Runge-Kutta (RK4).
!>
!> Terminal-free standard Fortran 2018 core module.
module swirltran_gyre
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum2d_dp, bit_checksum_dp
  use swirltran_fft, only: MAX_FFT_N, fft_plan_t, fft_is_5smooth, fft_plan_init, &
       fft_plan_destroy, fft_dst1_1d
  implicit none
  private

  public :: gyre_sim_t, gyre_diag_t
  public :: GYRE_FORCING_DOUBLE, GYRE_FORCING_STOMMEL
  public :: GYRE_VIEW_JET, GYRE_VIEW_VORT, GYRE_VIEW_PSI
  public :: gyre_init, gyre_destroy, gyre_step
  public :: gyre_init_double_gyre, gyre_init_stommel_oracle, gyre_stommel_exact_psi
  public :: gyre_inject_eddy, gyre_stir, gyre_diagnostics
  public :: gyre_display_field, gyre_view_name, gyre_checksum

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  integer, parameter :: GYRE_FORCING_DOUBLE  = 1
  integer, parameter :: GYRE_FORCING_STOMMEL = 2

  integer, parameter :: GYRE_VIEW_JET  = 1
  integer, parameter :: GYRE_VIEW_VORT = 2
  integer, parameter :: GYRE_VIEW_PSI  = 3

  type :: gyre_diag_t
    real(dp) :: ke = 0.0_dp
    real(dp) :: enstrophy = 0.0_dp
    real(dp) :: max_v_west = 0.0_dp
    real(dp) :: max_v_east = 0.0_dp
    real(dp) :: west_east_ratio = 1.0_dp
    real(dp) :: max_psi = 0.0_dp
  end type gyre_diag_t

  type :: gyre_sim_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: step_count = 0
    integer :: forcing_kind = GYRE_FORCING_DOUBLE
    logical :: nonlinear = .true.
    real(dp) :: h = 1.0_dp
    real(dp) :: lx = 1.0_dp
    real(dp) :: ly = 1.0_dp
    real(dp) :: beta = 12.0_dp
    real(dp) :: r_drag = 0.35_dp
    real(dp) :: nu = 2.0e-3_dp
    real(dp) :: f_amp = 4.0_dp
    real(dp) :: dt = 0.01_dp
    real(dp) :: sim_time = 0.0_dp
    real(dp), allocatable :: zeta(:, :)
    real(dp), allocatable :: psi(:, :)
    real(dp), allocatable :: forcing(:, :)
    ! Precomputed exact orthonormal DST-I transform plans (O(N log N) when 2*(N+1) is 5-smooth)
    ! or dense matrices fallback, plus inverse Laplacian eigenvalues.
    logical :: use_fft_x = .false., use_fft_y = .false.
    type(fft_plan_t) :: plan_x, plan_y
    real(dp), allocatable :: sx(:, :), sy(:, :), inv_eig(:, :)
    ! Preallocated RK4 and spectral scratch buffers (zero per-step heap allocation).
    real(dp), allocatable :: k1(:, :), k2(:, :), k3(:, :), k4(:, :)
    real(dp), allocatable :: ztmp(:, :), ptmp(:, :), wspec(:, :)
    complex(dp), allocatable :: cx1(:), cx2(:), cy1(:), cy2(:)
  end type gyre_sim_t

contains

  !> Initialize barotropic QG ocean gyre solver on closed basin [0, Lx] x [0, Ly].
  subroutine gyre_init(sim, nx, ny, ly, beta, r_drag, nu, f_amp, dt, st, &
       forcing_kind, nonlinear)
    type(gyre_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: ly, beta, r_drag, nu, f_amp, dt
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: forcing_kind
    logical, intent(in), optional :: nonlinear
    integer :: i, j, k, l
    real(dp) :: scale_x, scale_y, kx_eig, ky_eig, y

    st = status_ok()
    if (nx < 8 .or. ny < 8 .or. nx > 4096 .or. ny > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'gyre_init: nx, ny must be in 8..4096')
      return
    end if
    if (.not. ieee_is_finite(ly) .or. .not. ieee_is_finite(beta) .or. &
        .not. ieee_is_finite(r_drag) .or. .not. ieee_is_finite(nu) .or. &
        .not. ieee_is_finite(f_amp) .or. .not. ieee_is_finite(dt)) then
      st = status_fail(STAT_INVALID_ARG, 'gyre_init: parameters must be finite')
      return
    end if
    if (ly < 1.0e-3_dp .or. ly > 1.0e6_dp .or. abs(beta) > 1.0e5_dp .or. &
        r_drag < 0.0_dp .or. r_drag > 1.0e4_dp .or. nu < 0.0_dp .or. nu > 1.0e4_dp .or. &
        abs(f_amp) > 1.0e6_dp .or. dt <= 0.0_dp .or. dt > 10.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'gyre_init: invalid ly, beta, r_drag, nu, f_amp, or dt')
      return
    end if

    sim%nx = nx
    sim%ny = ny
    sim%ly = ly
    sim%h = ly / real(ny + 1, dp)
    sim%lx = sim%h * real(nx + 1, dp)
    sim%beta = beta
    sim%r_drag = r_drag
    sim%nu = nu
    sim%f_amp = f_amp
    sim%dt = dt
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%forcing_kind = GYRE_FORCING_DOUBLE
    if (present(forcing_kind)) then
      if (forcing_kind /= GYRE_FORCING_DOUBLE .and. forcing_kind /= GYRE_FORCING_STOMMEL) then
        st = status_fail(STAT_INVALID_ARG, 'gyre_init: unknown forcing_kind')
        return
      end if
      sim%forcing_kind = forcing_kind
    end if
    sim%nonlinear = .true.
    if (present(nonlinear)) sim%nonlinear = nonlinear

    allocate(sim%zeta(nx, ny), sim%psi(nx, ny), sim%forcing(nx, ny))
    allocate(sim%inv_eig(nx, ny))
    allocate(sim%k1(nx, ny), sim%k2(nx, ny), sim%k3(nx, ny), sim%k4(nx, ny))
    allocate(sim%ztmp(nx, ny), sim%ptmp(nx, ny), sim%wspec(nx, ny))

    sim%use_fft_x = (2 * (nx + 1) <= MAX_FFT_N .and. fft_is_5smooth(2 * (nx + 1)))
    if (sim%use_fft_x) then
      call fft_plan_init(sim%plan_x, 2 * (nx + 1), st)
      if (.not. status_is_ok(st)) then; call gyre_destroy(sim); return; end if
      allocate(sim%cx1(2 * (nx + 1)), sim%cx2(2 * (nx + 1)))
    else
      allocate(sim%sx(nx, nx))
      scale_x = sqrt(2.0_dp / real(nx + 1, dp))
      do k = 1, nx
        do i = 1, nx
          sim%sx(i, k) = scale_x * sin(PI_DP * real(i * k, dp) / real(nx + 1, dp))
        end do
      end do
    end if

    sim%use_fft_y = (2 * (ny + 1) <= MAX_FFT_N .and. fft_is_5smooth(2 * (ny + 1)))
    if (sim%use_fft_y) then
      call fft_plan_init(sim%plan_y, 2 * (ny + 1), st)
      if (.not. status_is_ok(st)) then; call gyre_destroy(sim); return; end if
      allocate(sim%cy1(2 * (ny + 1)), sim%cy2(2 * (ny + 1)))
    else
      allocate(sim%sy(ny, ny))
      scale_y = sqrt(2.0_dp / real(ny + 1, dp))
      do l = 1, ny
        do j = 1, ny
          sim%sy(j, l) = scale_y * sin(PI_DP * real(j * l, dp) / real(ny + 1, dp))
        end do
      end do
    end if

    do l = 1, ny
      ky_eig = -4.0_dp * sin(0.5_dp * PI_DP * real(l, dp) / real(ny + 1, dp))**2 / (sim%h * sim%h)
      do k = 1, nx
        kx_eig = -4.0_dp * sin(0.5_dp * PI_DP * real(k, dp) / real(nx + 1, dp))**2 / (sim%h * sim%h)
        sim%inv_eig(k, l) = 1.0_dp / (kx_eig + ky_eig)
      end do
    end do

    ! Wind-stress curl forcing F(y):
    !   GYRE_FORCING_STOMMEL: -f_amp * sin(pi * y / Ly)   (classic 1948 single gyre)
    !   GYRE_FORCING_DOUBLE:  -f_amp * sin(2*pi * y / Ly) (subtropical + subpolar Gulf Stream)
    do j = 1, ny
      y = real(j, dp) * sim%h
      if (sim%forcing_kind == GYRE_FORCING_STOMMEL) then
        sim%forcing(:, j) = -f_amp * sin(PI_DP * y / sim%ly)
      else
        sim%forcing(:, j) = -f_amp * sin(2.0_dp * PI_DP * y / sim%ly)
      end if
    end do

    sim%zeta = 0.0_dp
    sim%psi = 0.0_dp
  end subroutine gyre_init

  subroutine gyre_destroy(sim)
    type(gyre_sim_t), intent(inout) :: sim
    if (allocated(sim%zeta)) deallocate(sim%zeta)
    if (allocated(sim%psi)) deallocate(sim%psi)
    if (allocated(sim%forcing)) deallocate(sim%forcing)
    if (allocated(sim%sx)) deallocate(sim%sx)
    if (allocated(sim%sy)) deallocate(sim%sy)
    if (allocated(sim%inv_eig)) deallocate(sim%inv_eig)
    if (allocated(sim%k1)) deallocate(sim%k1)
    if (allocated(sim%k2)) deallocate(sim%k2)
    if (allocated(sim%k3)) deallocate(sim%k3)
    if (allocated(sim%k4)) deallocate(sim%k4)
    if (allocated(sim%ztmp)) deallocate(sim%ztmp)
    if (allocated(sim%ptmp)) deallocate(sim%ptmp)
    if (allocated(sim%wspec)) deallocate(sim%wspec)
    if (allocated(sim%cx1)) deallocate(sim%cx1)
    if (allocated(sim%cx2)) deallocate(sim%cx2)
    if (allocated(sim%cy1)) deallocate(sim%cy1)
    if (allocated(sim%cy2)) deallocate(sim%cy2)
    call fft_plan_destroy(sim%plan_x)
    call fft_plan_destroy(sim%plan_y)
    sim%use_fft_x = .false.
    sim%use_fft_y = .false.
  end subroutine gyre_destroy

  !> Exact Dirichlet Poisson solver lap(psi) = zeta via O(N log N) 5-smooth FFT DST-I
  !> (when 2*(N+1) is 5-smooth) or exact orthonormal DST-I matrix multiply fallback.
  pure subroutine gyre_solve_psi_sim(sim, zeta_in, psi_out)
    type(gyre_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: zeta_in(sim%nx, sim%ny)
    real(dp), intent(out) :: psi_out(sim%nx, sim%ny)
    integer :: i, j, nx, ny
    real(dp), allocatable :: col(:)

    nx = sim%nx; ny = sim%ny
    ! Forward DST-I along X: zeta_in -> wspec.
    if (sim%use_fft_x) then
      sim%wspec = zeta_in
      do j = 1, ny
        call fft_dst1_1d(sim%plan_x, sim%wspec(:, j), nx, sim%cx1, sim%cx2)
      end do
    else
      sim%wspec = matmul(sim%sx, zeta_in)
    end if
    ! Forward DST-I along Y: wspec -> psi_out.
    if (sim%use_fft_y) then
      allocate(col(ny))
      do i = 1, nx
        col = sim%wspec(i, :)
        call fft_dst1_1d(sim%plan_y, col, ny, sim%cy1, sim%cy2)
        psi_out(i, :) = col
      end do
    else
      psi_out = matmul(sim%wspec, sim%sy)
    end if

    psi_out = psi_out * sim%inv_eig

    ! Inverse DST-I along X (DST-I is involutory): psi_out -> wspec.
    if (sim%use_fft_x) then
      sim%wspec = psi_out
      do j = 1, ny
        call fft_dst1_1d(sim%plan_x, sim%wspec(:, j), nx, sim%cx1, sim%cx2)
      end do
    else
      sim%wspec = matmul(sim%sx, psi_out)
    end if
    ! Inverse DST-I along Y: wspec -> psi_out.
    if (sim%use_fft_y) then
      do i = 1, nx
        col = sim%wspec(i, :)
        call fft_dst1_1d(sim%plan_y, col, ny, sim%cy1, sim%cy2)
        psi_out(i, :) = col
      end do
      deallocate(col)
    else
      psi_out = matmul(sim%wspec, sim%sy)
    end if
  end subroutine gyre_solve_psi_sim

  !> Arakawa (1966) 2nd-order Jacobian + beta-plane Rossby drift + Ekman drag +
  !> lateral viscosity + wind-stress curl on a closed Dirichlet basin (psi=zeta=0 on walls).
  pure subroutine gyre_rhs(zeta, psi, forcing, nx, ny, h, beta, r_drag, nu, nonlinear, dz)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: zeta(nx, ny), psi(nx, ny), forcing(nx, ny)
    real(dp), intent(in) :: h, beta, r_drag, nu
    logical, intent(in) :: nonlinear
    real(dp), intent(out) :: dz(nx, ny)
    integer :: i, j
    real(dp) :: inv2h, invh2, inv12h2
    real(dp) :: pc, pmx, ppx, pmy, ppy, pmm, ppm, pmp, ppp
    real(dp) :: zc, zmx, zpx, zmy, zpy, zmm, zpm, zmp, zpp
    real(dp) :: jpp, jpx, jxp, jac, dpsi_dx, lap_z

    inv2h = 0.5_dp / h
    invh2 = 1.0_dp / (h * h)
    inv12h2 = 1.0_dp / (12.0_dp * h * h)

    do concurrent (j = 1:ny, i = 1:nx) local( &
         pc, pmx, ppx, pmy, ppy, pmm, ppm, pmp, ppp, &
         zc, zmx, zpx, zmy, zpy, zmm, zpm, zmp, zpp, &
         jpp, jpx, jxp, jac, dpsi_dx, lap_z)
      pc = psi(i, j)
      zc = zeta(i, j)
      pmx = 0.0_dp; zmx = 0.0_dp
      ppx = 0.0_dp; zpx = 0.0_dp
      pmy = 0.0_dp; zmy = 0.0_dp
      ppy = 0.0_dp; zpy = 0.0_dp
      pmm = 0.0_dp; zmm = 0.0_dp
      ppm = 0.0_dp; zpm = 0.0_dp
      pmp = 0.0_dp; zmp = 0.0_dp
      ppp = 0.0_dp; zpp = 0.0_dp

      if (i > 1) then
        pmx = psi(i - 1, j); zmx = zeta(i - 1, j)
      end if
      if (i < nx) then
        ppx = psi(i + 1, j); zpx = zeta(i + 1, j)
      end if
      if (j > 1) then
        pmy = psi(i, j - 1); zmy = zeta(i, j - 1)
      end if
      if (j < ny) then
        ppy = psi(i, j + 1); zpy = zeta(i, j + 1)
      end if

      jac = 0.0_dp
      if (nonlinear) then
        if (i > 1 .and. j > 1) then
          pmm = psi(i - 1, j - 1); zmm = zeta(i - 1, j - 1)
        end if
        if (i < nx .and. j > 1) then
          ppm = psi(i + 1, j - 1); zpm = zeta(i + 1, j - 1)
        end if
        if (i > 1 .and. j < ny) then
          pmp = psi(i - 1, j + 1); zmp = zeta(i - 1, j + 1)
        end if
        if (i < nx .and. j < ny) then
          ppp = psi(i + 1, j + 1); zpp = zeta(i + 1, j + 1)
        end if

        jpp = (ppx - pmx) * (zpy - zmy) - (ppy - pmy) * (zpx - zmx)
        jpx = ppx * (zpp - zpm) - pmx * (zmp - zmm) - &
              ppy * (zpp - zmp) + pmy * (zpm - zmm)
        jxp = zpy * (ppp - pmp) - zmy * (ppm - pmm) - &
              zpx * (ppp - ppm) + zmx * (pmp - pmm)
        jac = (jpp + jpx + jxp) * inv12h2
      end if

      dpsi_dx = (ppx - pmx) * inv2h
      lap_z = (zmx + zpx + zmy + zpy - 4.0_dp * zc) * invh2
      dz(i, j) = -jac - beta * dpsi_dx - r_drag * zc + nu * lap_z + forcing(i, j)
    end do
  end subroutine gyre_rhs

  !> Advance one classical RK4 step of the wind-driven ocean gyre solver.
  pure subroutine gyre_step(sim)
    type(gyre_sim_t), intent(inout) :: sim
    real(dp) :: dt

    dt = sim%dt
    ! sim%psi is always kept synchronized after init, stir, and each RK4 step.
    call gyre_rhs(sim%zeta, sim%psi, sim%forcing, sim%nx, sim%ny, sim%h, &
         sim%beta, sim%r_drag, sim%nu, sim%nonlinear, sim%k1)

    sim%ztmp = sim%zeta + 0.5_dp * dt * sim%k1
    call gyre_solve_psi_sim(sim, sim%ztmp, sim%ptmp)
    call gyre_rhs(sim%ztmp, sim%ptmp, sim%forcing, sim%nx, sim%ny, sim%h, &
         sim%beta, sim%r_drag, sim%nu, sim%nonlinear, sim%k2)

    sim%ztmp = sim%zeta + 0.5_dp * dt * sim%k2
    call gyre_solve_psi_sim(sim, sim%ztmp, sim%ptmp)
    call gyre_rhs(sim%ztmp, sim%ptmp, sim%forcing, sim%nx, sim%ny, sim%h, &
         sim%beta, sim%r_drag, sim%nu, sim%nonlinear, sim%k3)

    sim%ztmp = sim%zeta + dt * sim%k3
    call gyre_solve_psi_sim(sim, sim%ztmp, sim%ptmp)
    call gyre_rhs(sim%ztmp, sim%ptmp, sim%forcing, sim%nx, sim%ny, sim%h, &
         sim%beta, sim%r_drag, sim%nu, sim%nonlinear, sim%k4)

    sim%zeta = sim%zeta + (dt / 6.0_dp) * (sim%k1 + 2.0_dp * sim%k2 + 2.0_dp * sim%k3 + sim%k4)
    call gyre_solve_psi_sim(sim, sim%zeta, sim%psi)
    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + dt
  end subroutine gyre_step

  !> Seed the turbulent nonlinear double-gyre Gulf Stream showcase with subtle
  !> asymmetry so the separating western boundary jet meanders and sheds eddies.
  subroutine gyre_init_double_gyre(sim)
    type(gyre_sim_t), intent(inout) :: sim
    integer :: i, j
    real(dp) :: x, y, dx, dy, r1, r2, r3

    do j = 1, sim%ny
      y = real(j, dp) * sim%h
      do i = 1, sim%nx
        x = real(i, dp) * sim%h
        ! Asymmetric warm/cold eddy perturbation seeds breaking mid-latitude jet symmetry
        ! so the separating Gulf Stream meanders and pinches off mesoscale rings.
        dx = x - 0.15_dp * sim%lx; dy = y - 0.43_dp * sim%ly
        r1 = (dx * dx + dy * dy) / ((0.085_dp * sim%ly)**2)
        dx = x - 0.23_dp * sim%lx; dy = y - 0.59_dp * sim%ly
        r2 = (dx * dx + dy * dy) / ((0.085_dp * sim%ly)**2)
        dx = x - 0.38_dp * sim%lx; dy = y - 0.46_dp * sim%ly
        r3 = (dx * dx + dy * dy) / ((0.10_dp * sim%ly)**2)
        sim%zeta(i, j) = -6.5_dp * exp(-r1) + 5.8_dp * exp(-r2) - 4.2_dp * exp(-r3) - &
             1.2_dp * sin(2.0_dp * PI_DP * y / sim%ly) * sin(PI_DP * x / sim%lx)
      end do
    end do
    call gyre_solve_psi_sim(sim, sim%zeta, sim%psi)
    sim%step_count = 0
    sim%sim_time = 0.0_dp
  end subroutine gyre_init_double_gyre

  !> Initialize zero state for Stommel (1948) linear analytical convergence oracle.
  subroutine gyre_init_stommel_oracle(sim)
    type(gyre_sim_t), intent(inout) :: sim
    sim%zeta = 0.0_dp
    sim%psi = 0.0_dp
    sim%step_count = 0
    sim%sim_time = 0.0_dp
  end subroutine gyre_init_stommel_oracle

  !> Exact closed-form Stommel (1948) steady analytical streamfunction psi(x, y)
  !> solving r * lap(psi) + beta * dpsi/dx = -f_amp * sin(pi * y / Ly) on [0,Lx]x[0,Ly].
  pure subroutine gyre_stommel_exact_psi(sim, psi_exact)
    type(gyre_sim_t), intent(in) :: sim
    real(dp), intent(out) :: psi_exact(sim%nx, sim%ny)
    real(dp) :: ky, disc, a1, a2, phi_p, ea1, ea2, p_c, q_c, x, y, sy
    integer :: i, j

    if (sim%r_drag <= 0.0_dp) then
      psi_exact = 0.0_dp
      return
    end if
    ky = PI_DP / sim%ly
    disc = sqrt(sim%beta * sim%beta + 4.0_dp * sim%r_drag * sim%r_drag * ky * ky)
    if (sim%beta >= 0.0_dp) then
      ! Cancellation-free positive root: (-beta + disc)/(2r) = 2*r*ky^2 / (beta + disc).
      a1 = (2.0_dp * sim%r_drag * ky * ky) / (sim%beta + disc)
      a2 = (-sim%beta - disc) / (2.0_dp * sim%r_drag)
    else
      a1 = (-sim%beta + disc) / (2.0_dp * sim%r_drag)
      a2 = -(2.0_dp * sim%r_drag * ky * ky) / (disc - sim%beta)
    end if
    phi_p = sim%f_amp / (sim%r_drag * ky * ky)

    ! Overflow-safe shifted formulation for ALL beta (positive, zero, or negative):
    ! since a1 > 0 and a2 < 0, exp(-a1*Lx), exp(a2*Lx), exp(a1*(x-Lx)), and exp(a2*x) <= 1.
    ea1 = exp(-a1 * sim%lx)
    ea2 = exp(a2 * sim%lx)
    p_c = (1.0_dp - ea2) / (1.0_dp - ea1 * ea2)
    q_c = (1.0_dp - ea1) / (1.0_dp - ea1 * ea2)
    do j = 1, sim%ny
      y = real(j, dp) * sim%h
      sy = sin(ky * y)
      do i = 1, sim%nx
        x = real(i, dp) * sim%h
        psi_exact(i, j) = phi_p * &
             (1.0_dp - p_c * exp(a1 * (x - sim%lx)) - q_c * exp(a2 * x)) * sy
      end do
    end do
  end subroutine gyre_stommel_exact_psi

  !> Inject a live mesoscale ocean eddy ring into the Gulf Stream separation zone ('v' key).
  subroutine gyre_inject_eddy(sim)
    type(gyre_sim_t), intent(inout) :: sim
    integer :: slot
    real(sp) :: gx, gy, sgn

    slot = mod(sim%step_count / 11 + 1, 4)
    select case (slot)
    case (0); gx = 0.22_sp; gy = 0.44_sp; sgn =  1.0_sp
    case (1); gx = 0.30_sp; gy = 0.56_sp; sgn = -1.0_sp
    case (2); gx = 0.42_sp; gy = 0.48_sp; sgn =  1.0_sp
    case default; gx = 0.26_sp; gy = 0.38_sp; sgn = -1.0_sp
    end select
    call gyre_stir(sim, gx, gy, sgn)
  end subroutine gyre_inject_eddy

  !> Inject a localized cyclonic/anticyclonic eddy at screen coords (gx, gy) in [0,1].
  pure subroutine gyre_stir(sim, gx, gy, sgn)
    type(gyre_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, sgn
    integer :: i, j
    real(dp) :: xc, yc, dx, dy, r0, r2

    if (.not. (ieee_is_finite(gx) .and. ieee_is_finite(gy) .and. ieee_is_finite(sgn))) return
    r0 = 0.065_dp * sim%ly
    xc = max(0.05_dp, min(0.95_dp, real(gx, dp))) * sim%lx
    yc = (1.0_dp - max(0.05_dp, min(0.95_dp, real(gy, dp)))) * sim%ly
    do j = 2, sim%ny - 1
      dy = real(j, dp) * sim%h - yc
      do i = 2, sim%nx - 1
        dx = real(i, dp) * sim%h - xc
        r2 = (dx * dx + dy * dy) / (r0 * r0)
        if (r2 < 9.0_dp) then
          sim%zeta(i, j) = sim%zeta(i, j) + real(sgn, dp) * 6.5_dp * exp(-r2)
        end if
      end do
    end do
    call gyre_solve_psi_sim(sim, sim%zeta, sim%psi)
  end subroutine gyre_stir

  !> Compute kinetic energy, enstrophy, and western vs eastern boundary current asymmetry.
  pure subroutine gyre_diagnostics(sim, dg)
    type(gyre_sim_t), intent(in) :: sim
    type(gyre_diag_t), intent(out) :: dg
    real(dp), allocatable :: ke_cell(:, :), ens_cell(:, :)
    real(dp) :: inv2h, u, v, pmx, ppx, pmy, ppy
    integer :: i, j, w_band, e_band

    allocate(ke_cell(sim%nx, sim%ny), ens_cell(sim%nx, sim%ny))
    inv2h = 0.5_dp / sim%h
    w_band = max(2, sim%nx / 6)
    e_band = min(sim%nx - 1, sim%nx - w_band + 1)
    dg%max_v_west = 0.0_dp
    dg%max_v_east = 0.0_dp
    dg%max_psi = 0.0_dp

    do j = 1, sim%ny
      do i = 1, sim%nx
        if (i > 1) then; pmx = sim%psi(i - 1, j); else; pmx = 0.0_dp; end if
        if (i < sim%nx) then; ppx = sim%psi(i + 1, j); else; ppx = 0.0_dp; end if
        if (j > 1) then; pmy = sim%psi(i, j - 1); else; pmy = 0.0_dp; end if
        if (j < sim%ny) then; ppy = sim%psi(i, j + 1); else; ppy = 0.0_dp; end if
        u = -(ppy - pmy) * inv2h
        v =  (ppx - pmx) * inv2h
        ke_cell(i, j) = 0.5_dp * (u * u + v * v) * sim%h * sim%h
        ens_cell(i, j) = 0.5_dp * sim%zeta(i, j)**2 * sim%h * sim%h
        dg%max_psi = max(dg%max_psi, abs(sim%psi(i, j)))
        if (i <= w_band) dg%max_v_west = max(dg%max_v_west, abs(v))
        if (i >= e_band) dg%max_v_east = max(dg%max_v_east, abs(v))
      end do
    end do
    dg%ke = pairwise_sum2d_dp(ke_cell)
    dg%enstrophy = pairwise_sum2d_dp(ens_cell)
    dg%west_east_ratio = dg%max_v_west / max(1.0e-12_dp, dg%max_v_east)
    deallocate(ke_cell, ens_cell)
  end subroutine gyre_diagnostics

  pure function gyre_view_name(view_mode) result(name)
    integer, intent(in) :: view_mode
    character(len=10) :: name
    select case (view_mode)
    case (GYRE_VIEW_VORT); name = 'vorticity'
    case (GYRE_VIEW_PSI);  name = 'streamfn'
    case default;          name = 'jet_eddy'
    end select
  end function gyre_view_name

  !> Map ocean gyre state to top-down [0,1] luminous CRT display buffer.
  pure subroutine gyre_display_field(sim, out_field, view_mode, signed_mode)
    type(gyre_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_field(sim%nx, sim%ny)
    integer, intent(in), optional :: view_mode
    logical, intent(in), optional :: signed_mode
    integer :: vm, i, j, j_top
    real(dp) :: inv2h, pmx, ppx, pmy, ppy, u, v, spd, s_scale, z_scale, p_scale, val
    logical :: is_signed

    vm = GYRE_VIEW_JET
    if (present(view_mode)) vm = view_mode
    is_signed = .false.
    if (present(signed_mode)) is_signed = signed_mode
    inv2h = 0.5_dp / sim%h
    z_scale = max(1.5_dp, 0.35_dp * maxval(abs(sim%zeta)))
    p_scale = max(0.08_dp, 0.55_dp * maxval(abs(sim%psi)))
    s_scale = max(0.25_dp, 0.55_dp * maxval(abs(sim%psi)) / max(0.08_dp, 0.12_dp * sim%ly))

    do j = 1, sim%ny
      j_top = sim%ny - j + 1
      do i = 1, sim%nx
        select case (vm)
        case (GYRE_VIEW_VORT)
          if (is_signed) then
            val = 0.5_dp + 0.5_dp * tanh(sim%zeta(i, j) / z_scale)
          else
            val = 1.0_dp - exp(-1.1_dp * abs(sim%zeta(i, j)) / z_scale)
          end if
        case (GYRE_VIEW_PSI)
          if (is_signed) then
            val = 0.5_dp + 0.5_dp * tanh(sim%psi(i, j) / p_scale)
          else
            val = 1.0_dp - exp(-1.4_dp * abs(sim%psi(i, j)) / p_scale)
          end if
        case default
          if (i > 1) then; pmx = sim%psi(i - 1, j); else; pmx = 0.0_dp; end if
          if (i < sim%nx) then; ppx = sim%psi(i + 1, j); else; ppx = 0.0_dp; end if
          if (j > 1) then; pmy = sim%psi(i, j - 1); else; pmy = 0.0_dp; end if
          if (j < sim%ny) then; ppy = sim%psi(i, j + 1); else; ppy = 0.0_dp; end if
          u = -(ppy - pmy) * inv2h
          v =  (ppx - pmx) * inv2h
          spd = sqrt(u * u + v * v)
          if (is_signed) then
            val = 0.5_dp + 0.5_dp * tanh(0.65_dp * sim%zeta(i, j) / z_scale + &
                  0.35_dp * sim%psi(i, j) / p_scale)
          else
            val = 0.62_dp * (1.0_dp - exp(-1.35_dp * spd / s_scale)) + &
                  0.38_dp * (1.0_dp - exp(-0.95_dp * abs(sim%zeta(i, j)) / z_scale))
          end if
        end select
        out_field(i, j_top) = real(max(0.0_dp, min(1.0_dp, val)), sp)
      end do
    end do
  end subroutine gyre_display_field

  !> Deterministic IEEE raw-bit checksum of ocean vorticity and streamfunction.
  pure function gyre_checksum(sim) result(h)
    type(gyre_sim_t), intent(in) :: sim
    integer(i64) :: h
    h = bit_checksum_dp(sim%zeta)
    h = bit_checksum_dp(sim%psi, h)
  end function gyre_checksum

end module swirltran_gyre
