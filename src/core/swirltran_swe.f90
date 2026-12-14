!> Wave 14 2D rotating shallow-water equations solver (Arakawa C-grid, Sadourny 1975).
!>
!> Solves the nonlinear 2D rotating shallow-water equations on a doubly periodic
!> f-plane in real64 using Sadourny's (1975) energy-conserving C-grid scheme and
!> classical RK4 time integration:
!>   dh/dt + div(h u) = 0
!>   du/dt - q (h v)_bar + dB/dx = nu lap(u)
!>   dv/dt + q (h u)_bar + dB/dy = nu lap(v)
!> where B = g*h + 0.5*|u|^2 is the Bernoulli head and q = (f + zeta)/h is
!> potential vorticity at cell corners.
!>
!> Terminal-free standard Fortran 2018 core module.
module swirltran_swe
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum_dp, pairwise_sum2d_dp, bit_checksum_dp
  implicit none
  private

  public :: swe_sim_t, swe_diag_t
  public :: swe_init, swe_destroy, swe_step
  public :: swe_init_poincare_wave, swe_init_geostrophic_bump, swe_init_preset
  public :: swe_init_tsunami_preset, swe_init_shoaling_test
  public :: swe_set_bathymetry_rest, swe_init_terrain_tsunami
  public :: swe_inject_drop, swe_stir, swe_diagnostics, swe_display_field, swe_checksum

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  real(dp), parameter, public :: SWE_DEPTH_FLOOR = 1.0e-4_dp

  type, public :: swe_floor_t
    real(dp) :: min_raw = 0.0_dp
    integer :: cells = 0
    real(dp) :: volume = 0.0_dp
    real(dp) :: total_volume = 0.0_dp
  end type swe_floor_t

  type :: swe_diag_t
    type(swe_floor_t) :: floor
    real(dp) :: mass = 0.0_dp
    real(dp) :: energy = 0.0_dp
    real(dp) :: ke = 0.0_dp
    real(dp) :: pe = 0.0_dp
    real(dp) :: max_eta = 0.0_dp
    real(dp) :: geo_imbalance = 0.0_dp
  end type swe_diag_t

  type :: swe_sim_t
    type(swe_floor_t) :: floor
    integer :: nx = 0
    integer :: ny = 0
    integer :: step_count = 0
    real(dp) :: dx = 1.0_dp
    real(dp) :: lx = 1.0_dp
    real(dp) :: ly = 1.0_dp
    real(dp) :: h0 = 1.0_dp
    real(dp) :: g = 9.81_dp
    real(dp) :: f_cor = 2.0_dp
    real(dp) :: nu = 0.0_dp
    real(dp) :: dt = 0.008_dp
    real(dp) :: sim_time = 0.0_dp
    real(dp), allocatable :: h(:, :)
    real(dp), allocatable :: b(:, :)   ! seafloor bathymetry elevation (0 = flat bottom)
    real(dp), allocatable :: u(:, :)
    real(dp), allocatable :: v(:, :)
    ! Preallocated RK4 and flux workspaces (zero per-step heap allocation).
    real(dp), allocatable :: kh1(:, :), kh2(:, :), kh3(:, :), kh4(:, :)
    real(dp), allocatable :: ku1(:, :), ku2(:, :), ku3(:, :), ku4(:, :)
    real(dp), allocatable :: kv1(:, :), kv2(:, :), kv3(:, :), kv4(:, :)
    real(dp), allocatable :: ht(:, :), ut(:, :), vt(:, :)
    real(dp), allocatable :: fx(:, :), fy(:, :), bern(:, :), pv(:, :)
  end type swe_sim_t

contains

  pure subroutine reset_clock(sim)
    type(swe_sim_t), intent(inout) :: sim
    sim%step_count = 0
    sim%sim_time = 0.0_dp
    sim%floor = swe_floor_t()
  end subroutine reset_clock

  !> Initialize rotating shallow-water solver on periodic [0, Lx] x [0, Ly].
  subroutine swe_init(sim, nx, ny, ly, h0, g, f_cor, nu, dt, st)
    type(swe_sim_t), intent(out) :: sim
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: ly, h0, g, f_cor, nu, dt
    type(status_t), intent(out) :: st

    st = status_ok()
    if (nx < 8 .or. ny < 8 .or. nx > 4096 .or. ny > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'swe_init: nx, ny must be in 8..4096')
      return
    end if
    if (.not. ieee_is_finite(ly) .or. .not. ieee_is_finite(h0) .or. &
        .not. ieee_is_finite(g) .or. .not. ieee_is_finite(f_cor) .or. &
        .not. ieee_is_finite(nu) .or. .not. ieee_is_finite(dt)) then
      st = status_fail(STAT_INVALID_ARG, 'swe_init: parameters must be finite')
      return
    end if
    if (ly <= 0.0_dp .or. h0 <= 0.0_dp .or. g <= 0.0_dp .or. &
        nu < 0.0_dp .or. dt <= 0.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'swe_init: invalid ly, h0, g, nu, or dt')
      return
    end if

    sim%nx = nx
    sim%ny = ny
    sim%ly = ly
    sim%dx = ly / real(ny, dp)
    sim%lx = sim%dx * real(nx, dp)
    sim%h0 = h0
    sim%g = g
    sim%f_cor = f_cor
    sim%nu = nu
    sim%dt = dt
    call reset_clock(sim)

    allocate(sim%h(nx, ny), sim%b(nx, ny), sim%u(nx, ny), sim%v(nx, ny))
    allocate(sim%kh1(nx, ny), sim%kh2(nx, ny), sim%kh3(nx, ny), sim%kh4(nx, ny))
    allocate(sim%ku1(nx, ny), sim%ku2(nx, ny), sim%ku3(nx, ny), sim%ku4(nx, ny))
    allocate(sim%kv1(nx, ny), sim%kv2(nx, ny), sim%kv3(nx, ny), sim%kv4(nx, ny))
    allocate(sim%ht(nx, ny), sim%ut(nx, ny), sim%vt(nx, ny))
    allocate(sim%fx(nx, ny), sim%fy(nx, ny), sim%bern(nx, ny), sim%pv(nx, ny))

    sim%h = h0
    sim%b = 0.0_dp
    sim%u = 0.0_dp
    sim%v = 0.0_dp
  end subroutine swe_init

  subroutine swe_destroy(sim)
    type(swe_sim_t), intent(inout) :: sim
    if (allocated(sim%h)) deallocate(sim%h)
    if (allocated(sim%b)) deallocate(sim%b)
    if (allocated(sim%u)) deallocate(sim%u)
    if (allocated(sim%v)) deallocate(sim%v)
    if (allocated(sim%kh1)) deallocate(sim%kh1)
    if (allocated(sim%kh2)) deallocate(sim%kh2)
    if (allocated(sim%kh3)) deallocate(sim%kh3)
    if (allocated(sim%kh4)) deallocate(sim%kh4)
    if (allocated(sim%ku1)) deallocate(sim%ku1)
    if (allocated(sim%ku2)) deallocate(sim%ku2)
    if (allocated(sim%ku3)) deallocate(sim%ku3)
    if (allocated(sim%ku4)) deallocate(sim%ku4)
    if (allocated(sim%kv1)) deallocate(sim%kv1)
    if (allocated(sim%kv2)) deallocate(sim%kv2)
    if (allocated(sim%kv3)) deallocate(sim%kv3)
    if (allocated(sim%kv4)) deallocate(sim%kv4)
    if (allocated(sim%ht)) deallocate(sim%ht)
    if (allocated(sim%ut)) deallocate(sim%ut)
    if (allocated(sim%vt)) deallocate(sim%vt)
    if (allocated(sim%fx)) deallocate(sim%fx)
    if (allocated(sim%fy)) deallocate(sim%fy)
    if (allocated(sim%bern)) deallocate(sim%bern)
    if (allocated(sim%pv)) deallocate(sim%pv)
  end subroutine swe_destroy

  !> Sadourny (1975) energy-conserving & lake-at-rest well-balanced C-grid SWE RHS.
  pure subroutine swe_rhs(h, b, u, v, nx, ny, dx, g, f_cor, nu, &
       fx, fy, bern, pv, dh, du, dv)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: h(nx, ny), b(nx, ny), u(nx, ny), v(nx, ny), dx, g, f_cor, nu
    real(dp), intent(out) :: fx(nx, ny), fy(nx, ny), bern(nx, ny), pv(nx, ny)
    real(dp), intent(out) :: dh(nx, ny), du(nx, ny), dv(nx, ny)
    integer :: i, j, im, ip, jm, jp
    real(dp) :: inv_dx, inv_dx2, h_cor, zeta, lap_u, lap_v

    inv_dx = 1.0_dp / dx
    inv_dx2 = inv_dx * inv_dx

    ! 1. Mass fluxes F_x, F_y, Bernoulli head B = g*(h+b) + KE, and corner PV q.
    do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, h_cor, zeta)
      im = merge(nx, i - 1, i == 1)
      ip = merge(1,  i + 1, i == nx)
      jm = merge(ny, j - 1, j == 1)
      jp = merge(1,  j + 1, j == ny)

      fx(i, j) = 0.5_dp * (h(i, j) + h(ip, j)) * u(i, j)
      fy(i, j) = 0.5_dp * (h(i, j) + h(i, jp)) * v(i, j)
      bern(i, j) = g * (h(i, j) + b(i, j)) + 0.25_dp * (u(i, j)**2 + u(im, j)**2 + &
                   v(i, j)**2 + v(i, jm)**2)

      h_cor = max(1.0e-6_dp, 0.25_dp * (h(i, j) + h(ip, j) + h(i, jp) + h(ip, jp)))
      zeta = (v(ip, j) - v(i, j) - u(i, jp) + u(i, j)) * inv_dx
      pv(i, j) = (f_cor + zeta) / h_cor
    end do

    ! 2. Continuity and Sadourny energy-conserving momentum equations.
    do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp, lap_u, lap_v)
      im = merge(nx, i - 1, i == 1)
      ip = merge(1,  i + 1, i == nx)
      jm = merge(ny, j - 1, j == 1)
      jp = merge(1,  j + 1, j == ny)

      dh(i, j) = -((fx(i, j) - fx(im, j)) + (fy(i, j) - fy(i, jm))) * inv_dx

      du(i, j) = 0.25_dp * (pv(i, j)  * (fy(i, j)  + fy(ip, j)) + &
                            pv(i, jm) * (fy(i, jm) + fy(ip, jm))) - &
                 (bern(ip, j) - bern(i, j)) * inv_dx

      dv(i, j) = -0.25_dp * (pv(i, j)  * (fx(i, j)  + fx(i, jp)) + &
                             pv(im, j) * (fx(im, j) + fx(im, jp))) - &
                 (bern(i, jp) - bern(i, j)) * inv_dx

      if (nu > 0.0_dp) then
        lap_u = (u(im, j) + u(ip, j) + u(i, jm) + u(i, jp) - 4.0_dp * u(i, j)) * inv_dx2
        lap_v = (v(im, j) + v(ip, j) + v(i, jm) + v(i, jp) - 4.0_dp * v(i, j)) * inv_dx2
        du(i, j) = du(i, j) + nu * lap_u
        dv(i, j) = dv(i, j) + nu * lap_v
      end if
    end do
  end subroutine swe_rhs

  !> Advance one classical RK4 step of the rotating shallow-water equations.
  pure subroutine swe_step(sim)
    type(swe_sim_t), intent(inout) :: sim
    real(dp) :: dt
    integer :: j

    dt = sim%dt
    call swe_rhs(sim%h, sim%b, sim%u, sim%v, sim%nx, sim%ny, sim%dx, sim%g, sim%f_cor, sim%nu, &
         sim%fx, sim%fy, sim%bern, sim%pv, sim%kh1, sim%ku1, sim%kv1)

    sim%ht = sim%h + 0.5_dp * dt * sim%kh1
    sim%ut = sim%u + 0.5_dp * dt * sim%ku1
    sim%vt = sim%v + 0.5_dp * dt * sim%kv1
    call swe_rhs(sim%ht, sim%b, sim%ut, sim%vt, sim%nx, sim%ny, sim%dx, sim%g, sim%f_cor, sim%nu, &
         sim%fx, sim%fy, sim%bern, sim%pv, sim%kh2, sim%ku2, sim%kv2)

    sim%ht = sim%h + 0.5_dp * dt * sim%kh2
    sim%ut = sim%u + 0.5_dp * dt * sim%ku2
    sim%vt = sim%v + 0.5_dp * dt * sim%kv2
    call swe_rhs(sim%ht, sim%b, sim%ut, sim%vt, sim%nx, sim%ny, sim%dx, sim%g, sim%f_cor, sim%nu, &
         sim%fx, sim%fy, sim%bern, sim%pv, sim%kh3, sim%ku3, sim%kv3)

    sim%ht = sim%h + dt * sim%kh3
    sim%ut = sim%u + dt * sim%ku3
    sim%vt = sim%v + dt * sim%kv3
    call swe_rhs(sim%ht, sim%b, sim%ut, sim%vt, sim%nx, sim%ny, sim%dx, sim%g, sim%f_cor, sim%nu, &
         sim%fx, sim%fy, sim%bern, sim%pv, sim%kh4, sim%ku4, sim%kv4)

    sim%h = sim%h + (dt / 6.0_dp) * (sim%kh1 + 2.0_dp * sim%kh2 + 2.0_dp * sim%kh3 + sim%kh4)
    ! The periodic RK4 fluxes telescope. A floor repair is an explicit volume source.
    sim%floor%min_raw = minval(sim%h)
    sim%floor%cells = 0
    sim%floor%volume = 0.0_dp
    if (sim%floor%min_raw < SWE_DEPTH_FLOOR) then
      sim%floor%cells = count(sim%h < SWE_DEPTH_FLOOR)
      ! Reuse expired stage storage for the two levels of the fixed-tree sum.
      sim%ht = max(0.0_dp, SWE_DEPTH_FLOOR - sim%h)
      do j = 1, sim%ny
        sim%kh1(1, j) = pairwise_sum_dp(sim%ht(:, j), 1, sim%nx)
      end do
      sim%floor%volume = sim%dx**2 * pairwise_sum_dp(sim%kh1(1, :), 1, sim%ny)
      sim%floor%total_volume = sim%floor%total_volume + sim%floor%volume
      sim%h = max(SWE_DEPTH_FLOOR, sim%h)
    end if
    sim%u = sim%u + (dt / 6.0_dp) * (sim%ku1 + 2.0_dp * sim%ku2 + 2.0_dp * sim%ku3 + sim%ku4)
    sim%v = sim%v + (dt / 6.0_dp) * (sim%kv1 + 2.0_dp * sim%kv2 + 2.0_dp * sim%kv3 + sim%kv4)

    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + dt
  end subroutine swe_step

  !> Initialize a pure eastward-propagating linear Poincare inertia-gravity wave
  !> mode (mkx, 0) for dispersion relation verification.
  subroutine swe_init_poincare_wave(sim, mkx, amp)
    type(swe_sim_t), intent(inout) :: sim
    integer, intent(in) :: mkx
    real(dp), intent(in) :: amp
    integer :: i, j
    real(dp) :: kx, k_eff, f_eff, omega, xh, xu

    kx = 2.0_dp * PI_DP * real(mkx, dp) / sim%lx
    k_eff = 2.0_dp * sin(0.5_dp * kx * sim%dx) / sim%dx
    f_eff = sim%f_cor * cos(0.5_dp * kx * sim%dx)
    omega = sqrt(f_eff * f_eff + sim%g * sim%h0 * k_eff * k_eff)
    if (abs(k_eff) <= 1.0e-12_dp) then
      sim%h = sim%h0; sim%u = 0.0_dp; sim%v = 0.0_dp
      sim%b = 0.0_dp
      call reset_clock(sim)
      return
    end if

    do j = 1, sim%ny
      do i = 1, sim%nx
        xh = (real(i, dp) - 0.5_dp) * sim%dx
        xu = real(i, dp) * sim%dx
        sim%h(i, j) = sim%h0 + amp * cos(kx * xh)
        sim%u(i, j) = (omega / (sim%h0 * k_eff)) * amp * cos(kx * xu)
        sim%v(i, j) = (f_eff / (sim%h0 * k_eff)) * amp * sin(kx * xh)
      end do
    end do
    call reset_clock(sim)
  end subroutine swe_init_poincare_wave

  !> Initialize a resting Gaussian free-surface dome for Rossby (1938) geostrophic adjustment.
  subroutine swe_init_geostrophic_bump(sim, amp, r0)
    type(swe_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: amp, r0
    integer :: i, j
    real(dp) :: xc, yc, dx, dy, r2, r0_eff

    r0_eff = max(sim%dx, abs(r0))
    xc = 0.5_dp * sim%lx
    yc = 0.5_dp * sim%ly
    do j = 1, sim%ny
      dy = (real(j, dp) - 0.5_dp) * sim%dx - yc
      if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
      if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
      do i = 1, sim%nx
        dx = (real(i, dp) - 0.5_dp) * sim%dx - xc
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        r2 = (dx * dx + dy * dy) / (r0_eff * r0_eff)
        sim%h(i, j) = sim%h0 + amp * exp(-r2)
      end do
    end do
    sim%u = 0.0_dp
    sim%v = 0.0_dp
    call reset_clock(sim)
  end subroutine swe_init_geostrophic_bump

  !> Initialize a rich multi-dome rotating shallow-water showcase (--preset shallow-water)
  !> producing interfering Poincare gravity-wave rings and geostrophic eddies.
  subroutine swe_init_preset(sim)
    type(swe_sim_t), intent(inout) :: sim
    integer :: i, j
    real(dp) :: x, y, dx, dy, r1, r2, r3, s1, s2

    s1 = 0.095_dp * sim%ly
    s2 = 0.075_dp * sim%ly
    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dx
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        dx = x - 0.34_dp * sim%lx; dy = y - 0.48_dp * sim%ly
        r1 = (dx * dx + dy * dy) / (s1 * s1)
        dx = x - 0.66_dp * sim%lx; dy = y - 0.54_dp * sim%ly
        r2 = (dx * dx + dy * dy) / (s1 * s1)
        dx = x - 0.50_dp * sim%lx; dy = y - 0.28_dp * sim%ly
        r3 = (dx * dx + dy * dy) / (s2 * s2)
        sim%h(i, j) = sim%h0 + 0.24_dp * exp(-r1) - 0.20_dp * exp(-r2) + 0.18_dp * exp(-r3)
      end do
    end do
    sim%u = 0.0_dp
    sim%v = 0.0_dp
    sim%b = 0.0_dp
    call reset_clock(sim)
  end subroutine swe_init_preset

  !> Initialize a variable-bathymetry tsunami shoaling & seamount-refraction showcase
  !> (--preset tsunami): seismic uplift racing across submerged volcanic seamounts.
  subroutine swe_init_tsunami_preset(sim)
    type(swe_sim_t), intent(inout) :: sim
    integer :: i, j
    real(dp) :: x, y, dx, dy, r1, r2, r3, rs, c_deep, eta0

    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dx
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        ! Two submerged volcanic seamounts + eastern shoaling shelf.
        dx = x - 0.48_dp * sim%lx; dy = y - 0.36_dp * sim%ly
        r1 = (dx * dx + dy * dy) / ((0.11_dp * sim%ly)**2)
        dx = x - 0.56_dp * sim%lx; dy = y - 0.68_dp * sim%ly
        r2 = (dx * dx + dy * dy) / ((0.095_dp * sim%ly)**2)
        r3 = 0.5_dp * (1.0_dp + tanh((x - 0.74_dp * sim%lx) / (0.08_dp * sim%lx))) * &
             0.5_dp * (1.0_dp - tanh((x - 0.94_dp * sim%lx) / (0.04_dp * sim%lx)))
        sim%b(i, j) = min(0.75_dp * sim%h0, &
             0.68_dp * sim%h0 * exp(-r1) + 0.62_dp * sim%h0 * exp(-r2) + 0.55_dp * sim%h0 * r3)

        ! Elongated seismic seafloor uplift dipole on the western deep-ocean trench.
        dx = (x - 0.18_dp * sim%lx) / (0.055_dp * sim%lx)
        dy = (y - 0.50_dp * sim%ly) / (0.28_dp * sim%ly)
        rs = dx * dx + dy * dy
        eta0 = 0.22_dp * exp(-rs)
        sim%h(i, j) = (sim%h0 - sim%b(i, j)) + eta0
        c_deep = sqrt(sim%g * sim%h0)
        dx = (real(i, dp) * sim%dx - 0.18_dp * sim%lx) / (0.055_dp * sim%lx)
        sim%u(i, j) = (c_deep / sim%h0) * 0.22_dp * exp(-(dx * dx + dy * dy))
      end do
    end do
    sim%v = 0.0_dp
    call reset_clock(sim)
  end subroutine swe_init_tsunami_preset

  !> Initialize a 1D-symmetric deep-to-shallow continental shelf shoaling test
  !> (Green's Law: eta ~ H^(-1/4)) or lake-at-rest test (amp = 0).
  subroutine swe_init_shoaling_test(sim, amp)
    type(swe_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: amp
    integer :: i, j
    real(dp) :: x, xu, shelf, eta_h, eta_u, c_deep, x0, w0

    x0 = 0.22_dp * sim%lx
    w0 = 0.055_dp * sim%lx
    c_deep = sqrt(sim%g * sim%h0)
    do j = 1, sim%ny
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        xu = real(i, dp) * sim%dx
        shelf = 0.5_dp * (1.0_dp + tanh((x - 0.50_dp * sim%lx) / (0.06_dp * sim%lx))) * &
                0.5_dp * (1.0_dp - tanh((x - 0.90_dp * sim%lx) / (0.04_dp * sim%lx)))
        sim%b(i, j) = 0.75_dp * sim%h0 * shelf   ! H drops from H0 to 0.25*H0 (4:1 ratio)
        eta_h = amp * exp(-((x - x0) / w0)**2)
        eta_u = amp * exp(-((xu - x0) / w0)**2)
        sim%h(i, j) = (sim%h0 - sim%b(i, j)) + eta_h
        sim%u(i, j) = (c_deep / sim%h0) * eta_u
        sim%v(i, j) = 0.0_dp
      end do
    end do
    call reset_clock(sim)
  end subroutine swe_init_shoaling_test

  !> Set custom variable seafloor bathymetry b_field and exact lake-at-rest state
  !> (h + b = h0, u = v = 0).
  subroutine swe_set_bathymetry_rest(sim, b_field)
    type(swe_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: b_field(sim%nx, sim%ny)
    integer :: i, j

    do j = 1, sim%ny
      do i = 1, sim%nx
        sim%b(i, j) = min(0.75_dp * sim%h0, max(0.0_dp, b_field(i, j)))
        sim%h(i, j) = sim%h0 - sim%b(i, j)
      end do
    end do
    sim%u = 0.0_dp
    sim%v = 0.0_dp
    call reset_clock(sim)
  end subroutine swe_set_bathymetry_rest

  !> Initialize a real-terrain tsunami propagation over user-imported bathymetry
  !> b_field with an eastward seismic uplift wave launched from the western trench.
  subroutine swe_init_terrain_tsunami(sim, b_field)
    type(swe_sim_t), intent(inout) :: sim
    real(dp), intent(in) :: b_field(sim%nx, sim%ny)
    integer :: i, j
    real(dp) :: x, y, dx, dy, rs, eta0, c_loc, h_loc

    call swe_set_bathymetry_rest(sim, b_field)
    do j = 1, sim%ny
      y = (real(j, dp) - 0.5_dp) * sim%dx
      do i = 1, sim%nx
        x = (real(i, dp) - 0.5_dp) * sim%dx
        dx = (x - 0.16_dp * sim%lx) / (0.055_dp * sim%lx)
        dy = (y - 0.50_dp * sim%ly) / (0.30_dp * sim%ly)
        rs = dx * dx + dy * dy
        eta0 = 0.22_dp * exp(-rs)
        h_loc = max(0.20_dp * sim%h0, sim%h0 - sim%b(i, j))
        c_loc = sqrt(sim%g * h_loc)
        sim%h(i, j) = h_loc + eta0
        sim%u(i, j) = (c_loc / h_loc) * eta0
      end do
    end do
  end subroutine swe_init_terrain_tsunami

  !> Drop a live Gaussian splash dome into the shallow ocean (interactive 'v' key).
  subroutine swe_inject_drop(sim)
    type(swe_sim_t), intent(inout) :: sim
    integer :: i, j, slot
    real(dp) :: xc, yc, dx, dy, r0, r2, sgn

    r0 = 0.075_dp * sim%ly
    slot = mod(sim%step_count / 9 + 1, 4)
    select case (slot)
    case (0); xc = 0.30_dp * sim%lx; yc = 0.35_dp * sim%ly; sgn =  1.0_dp
    case (1); xc = 0.70_dp * sim%lx; yc = 0.65_dp * sim%ly; sgn =  1.0_dp
    case (2); xc = 0.50_dp * sim%lx; yc = 0.50_dp * sim%ly; sgn = -0.9_dp
    case default; xc = 0.68_dp * sim%lx; yc = 0.32_dp * sim%ly; sgn = 1.0_dp
    end select
    do j = 1, sim%ny
      dy = (real(j, dp) - 0.5_dp) * sim%dx - yc
      if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
      if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
      do i = 1, sim%nx
        dx = (real(i, dp) - 0.5_dp) * sim%dx - xc
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        r2 = (dx * dx + dy * dy) / (r0 * r0)
        if (r2 < 9.0_dp) then
          sim%h(i, j) = max(0.2_dp * sim%h0, sim%h(i, j) + sgn * 0.20_dp * exp(-r2))
        end if
      end do
    end do
  end subroutine swe_inject_drop

  !> Drop a localized splash dome at normalized top-down screen coordinates (gx, gy).
  pure subroutine swe_stir(sim, gx, gy, sgn)
    type(swe_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: gx, gy, sgn
    integer :: i, j
    real(dp) :: xc, yc, dx, dy, r0, r2

    if (.not. (ieee_is_finite(gx) .and. ieee_is_finite(gy) .and. ieee_is_finite(sgn))) return
    r0 = 0.065_dp * sim%ly
    xc = max(0.0_dp, min(1.0_dp, real(gx, dp))) * sim%lx
    yc = (1.0_dp - max(0.0_dp, min(1.0_dp, real(gy, dp)))) * sim%ly
    do j = 1, sim%ny
      dy = (real(j, dp) - 0.5_dp) * sim%dx - yc
      if (dy >  0.5_dp * sim%ly) dy = dy - sim%ly
      if (dy < -0.5_dp * sim%ly) dy = dy + sim%ly
      do i = 1, sim%nx
        dx = (real(i, dp) - 0.5_dp) * sim%dx - xc
        if (dx >  0.5_dp * sim%lx) dx = dx - sim%lx
        if (dx < -0.5_dp * sim%lx) dx = dx + sim%lx
        r2 = (dx * dx + dy * dy) / (r0 * r0)
        if (r2 < 9.0_dp) then
          sim%h(i, j) = max(0.2_dp * sim%h0, sim%h(i, j) + real(sgn, dp) * 0.18_dp * exp(-r2))
        end if
      end do
    end do
  end subroutine swe_stir

  !> Compute exact discrete mass, kinetic + potential energy, and geostrophic residual.
  pure function swe_diagnostics(sim) result(d)
    type(swe_sim_t), intent(in) :: sim
    type(swe_diag_t) :: d
    real(dp), allocatable :: ke_arr(:, :), pe_arr(:, :)
    real(dp) :: dx2, hu, hv, eta, fv, fu
    integer :: i, j, ip, jp, im, jm, nx, ny

    nx = sim%nx; ny = sim%ny
    dx2 = sim%dx * sim%dx
    allocate(ke_arr(nx, ny), pe_arr(nx, ny))
    do j = 1, ny
      jp = merge(1, j + 1, j == ny)
      do i = 1, nx
        ip = merge(1, i + 1, i == nx)
        ! Maximum component of f k x u + g grad(h+b) at the two face families.
        im = merge(nx, i - 1, i == 1)
        jm = merge(ny, j - 1, j == 1)
        eta = sim%h(i, j) + sim%b(i, j)
        fv = 0.25_dp * sim%f_cor * (sim%v(i, j) + sim%v(ip, j) + sim%v(i, jm) + sim%v(ip, jm))
        fu = 0.25_dp * sim%f_cor * (sim%u(i, j) + sim%u(im, j) + sim%u(i, jp) + sim%u(im, jp))
        d%geo_imbalance = max(d%geo_imbalance, abs(sim%g * (sim%h(ip, j) + sim%b(ip, j) - eta) / sim%dx - fv), &
             abs(sim%g * (sim%h(i, jp) + sim%b(i, jp) - eta) / sim%dx + fu))
        hu = 0.5_dp * (sim%h(i, j) + sim%h(ip, j))
        hv = 0.5_dp * (sim%h(i, j) + sim%h(i, jp))
        ke_arr(i, j) = 0.5_dp * (hu * sim%u(i, j)**2 + hv * sim%v(i, j)**2)
        pe_arr(i, j) = 0.5_dp * sim%g * (sim%h(i, j) + sim%b(i, j))**2
      end do
    end do
    d%mass = pairwise_sum2d_dp(sim%h) * dx2
    d%ke = pairwise_sum2d_dp(ke_arr) * dx2
    d%pe = pairwise_sum2d_dp(pe_arr) * dx2
    d%energy = d%ke + d%pe
    d%max_eta = maxval(abs((sim%h + sim%b) - sim%h0))
    d%floor = sim%floor
    deallocate(ke_arr, pe_arr)
  end function swe_diagnostics

  !> Map free-surface height + wave-crest shimmer into top-down [0, 1] display.
  pure subroutine swe_display_field(sim, out_field, signed_mode)
    type(swe_sim_t), intent(in) :: sim
    real(sp), intent(out) :: out_field(sim%nx, sim%ny)
    logical, intent(in), optional :: signed_mode
    integer :: i, j, im, jm, ny, j_disp
    real(dp) :: eta, scale_eta, speed, v, crest
    logical :: is_signed

    is_signed = .false.
    if (present(signed_mode)) is_signed = signed_mode
    ny = sim%ny
    scale_eta = max(0.05_dp, 0.55_dp * maxval(abs((sim%h + sim%b) - sim%h0)))
    do j = 1, ny
      j_disp = ny - j + 1
      jm = merge(ny, j - 1, j == 1)
      do i = 1, sim%nx
        im = merge(sim%nx, i - 1, i == 1)
        eta = ((sim%h(i, j) + sim%b(i, j)) - sim%h0) / scale_eta
        if (is_signed) then
          v = 0.5_dp + 0.5_dp * tanh(eta)
        else
          speed = sqrt(0.5_dp * (sim%u(i, j)**2 + sim%u(im, j)**2 + &
                                 sim%v(i, j)**2 + sim%v(i, jm)**2))
          crest = 1.0_dp - exp(-1.6_dp * abs(eta))
          v = 0.65_dp * crest + 0.35_dp * (1.0_dp - exp(-1.4_dp * speed)) + &
              0.14_dp * max(0.0_dp, sim%b(i, j) / max(1.0e-6_dp, sim%h0))
        end if
        out_field(i, j_disp) = real(max(0.0_dp, min(1.0_dp, v)), sp)
      end do
    end do
  end subroutine swe_display_field

  pure function swe_checksum(sim) result(h)
    type(swe_sim_t), intent(in) :: sim
    integer(i64) :: h
    h = bit_checksum_dp(sim%h)
    h = bit_checksum_dp(sim%u, h)
    h = bit_checksum_dp(sim%v, h)
  end function swe_checksum

end module swirltran_swe
