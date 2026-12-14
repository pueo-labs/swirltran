!> Pressure Poisson solvers behind one interchangeable interface (Kernel K6).
!>
!> Solves L p = d with sum(d) = 0 and zero-mean gauge sum(p) = 0:
!>   - PRES_EXACT_DCT  : fast diagonalization via intrinsic matmul (basis and
!>                       eigenvalues built in real64, rounded to real32 so
!>                       post-projection divergence <= 1.5e-6 at 160x96).
!>   - PRES_EXACT_LOOP : identical transform written with explicit fixed-order
!>                       loops (slow, obviously correct bitwise oracle).
!>   - PRES_RB_SOR     : red-black SOR with Young's optimal omega, stride-2
!>                       colour loops, mask support, and residual stopping rule.
!>
!> Supports both closed-wall (BC_WALL, DCT-II) and doubly periodic (BC_PERIODIC,
!> orthonormal real DFT) rectangular domains. See docs/math/pressure.md.
module swirltran_pressure
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum2d_sp
  use swirltran_grid, only: BC_WALL, BC_PERIODIC, MAX_GRID_DIM
  use swirltran_fft, only: fft_plan_t, fft_is_5smooth, fft_plan_init, fft_plan_destroy, &
       fft_exec_1d, fft_dct2_1d
  implicit none
  private

  public :: PRES_EXACT_DCT, PRES_EXACT_LOOP, PRES_RB_SOR, PRES_FFT_DCT, PRES_MG_V22
  public :: pressure_solver_t
  public :: pressure_init, pressure_destroy, pressure_solve
  public :: compute_laplacian, sor_optimal_omega, is_power_of_two

  integer, parameter :: PRES_EXACT_DCT  = 1
  integer, parameter :: PRES_EXACT_LOOP = 2
  integer, parameter :: PRES_RB_SOR     = 3
  integer, parameter :: PRES_FFT_DCT    = 4
  integer, parameter :: PRES_MG_V22     = 5
  integer, parameter :: MAX_MG_LEVELS   = 14

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: mg_level_t
    integer :: nx = 0
    integer :: ny = 0
    real(sp) :: h = 1.0_sp
    real(sp), allocatable :: p(:, :)
    real(sp), allocatable :: rhs(:, :)
    real(sp), allocatable :: res(:, :)
    real(sp), allocatable :: err(:, :)
    integer,  allocatable :: mask(:, :)
  end type mg_level_t

  type :: pressure_solver_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: bc = BC_WALL
    integer :: method = PRES_EXACT_DCT
    logical :: use_fft_backend = .false.
    logical :: use_mg_backend = .false.
    real(sp) :: h = 1.0_sp
    real(sp) :: sor_omega = 1.8_sp
    integer :: max_iter = 2000
    integer :: last_iters = 0
    real(dp) :: last_rel_res = 0.0_dp
    ! Orthonormal transform bases built in dp and stored in sp for real32 speed.
    real(sp), allocatable :: tx(:, :)     ! (nx, nx)
    real(sp), allocatable :: tx_t(:, :)   ! (nx, nx) transpose(tx)
    real(sp), allocatable :: ty(:, :)     ! (ny, ny)
    real(sp), allocatable :: ty_t(:, :)   ! (ny, ny) transpose(ty)
    real(dp), allocatable :: inv_lam(:, :) ! (nx, ny) 1/lambda_kl in dp
    ! Preallocated workspaces (zero per-solve heap allocation for DCT/SOR/FFT/MG).
    real(sp), allocatable :: rhs(:, :)    ! (nx, ny)
    real(sp), allocatable :: work1(:, :)  ! (nx, ny)
    real(sp), allocatable :: work2(:, :)  ! (nx, ny)
    ! Preallocated 5-smooth O(N log N) FFT-DCT / periodic FFT plans & buffers.
    type(fft_plan_t) :: plan_x
    type(fft_plan_t) :: plan_y
    real(dp), allocatable :: fft_xy(:, :)       ! (nx, ny)
    real(dp), allocatable :: fft_yx(:, :)       ! (ny, nx)
    complex(dp), allocatable :: c_x1(:, :), c_x2(:, :)  ! (nx, ny)
    complex(dp), allocatable :: c_y1(:, :), c_y2(:, :)  ! (ny, nx)
    ! Preallocated geometric multigrid hierarchy (zero per-step heap allocations).
    integer :: mg_nlevels = 0
    type(mg_level_t) :: mg_lvls(MAX_MG_LEVELS)
  end type pressure_solver_t

contains

  pure function is_power_of_two(n) result(ok)
    integer, intent(in) :: n
    logical :: ok
    ok = (n > 0) .and. (iand(n, n - 1) == 0)
  end function is_power_of_two

  !> Young's optimal SOR relaxation parameter for the 5-point Laplacian.
  pure function sor_optimal_omega(nx, ny, bc) result(omega)
    integer, intent(in) :: nx, ny, bc
    real(dp) :: omega, rho_j
    integer :: nmax

    nmax = max(nx, ny)
    if (bc == BC_WALL) then
      ! Slowest Neumann mode is (k,l) = (1,0) along the longer side.
      rho_j = 0.5_dp * (1.0_dp + cos(PI_DP / real(nmax, dp)))
    else
      ! Slowest periodic mode is k = 1 along the longer side.
      rho_j = 0.5_dp * (1.0_dp + cos(2.0_dp * PI_DP / real(nmax, dp)))
    end if
    omega = 2.0_dp / (1.0_dp + sqrt(max(1.0e-12_dp, 1.0_dp - rho_j * rho_j)))
  end function sor_optimal_omega

  !> Precompute transform matrices (in real64), eigenvalues, and workspaces.
  subroutine pressure_init(ps, nx, ny, h, bc, method, st, max_iter)
    type(pressure_solver_t), intent(out) :: ps
    integer, intent(in) :: nx, ny, bc, method
    real(sp), intent(in) :: h
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: max_iter
    real(dp), allocatable :: evx(:), evy(:)
    real(dp) :: lam, h_dp
    real(sp) :: h_lvl
    integer :: i, j, lvl, cx, cy
    logical :: can_fft

    st = status_ok()
    if (nx < 4 .or. ny < 4 .or. nx > MAX_GRID_DIM .or. ny > MAX_GRID_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'pressure_init: nx, ny out of range')
      return
    end if
    if (.not. ieee_is_finite(h)) then
      st = status_fail(STAT_INVALID_ARG, 'pressure_init: cell width h must be finite')
      return
    end if
    if (h <= 0.0_sp) then
      st = status_fail(STAT_INVALID_ARG, 'pressure_init: cell width h must be > 0')
      return
    end if
    if (method /= PRES_EXACT_DCT .and. method /= PRES_EXACT_LOOP .and. &
        method /= PRES_RB_SOR .and. method /= PRES_FFT_DCT .and. &
        method /= PRES_MG_V22) then
      st = status_fail(STAT_INVALID_ARG, 'pressure_init: unknown solver method')
      return
    end if
    can_fft = fft_is_5smooth(nx) .and. fft_is_5smooth(ny) .and. &
         ((bc == BC_PERIODIC) .or. (mod(nx, 2) == 0 .and. mod(ny, 2) == 0))
    if (method == PRES_FFT_DCT) then
      if (.not. can_fft) then
        st = status_fail(STAT_INVALID_ARG, &
             'pressure_init: FFT-DCT requires 5-smooth nx, ny (even for BC_WALL)')
        return
      end if
    end if
    ps%use_fft_backend = (method == PRES_FFT_DCT) .or. &
         (method == PRES_EXACT_DCT .and. nx * ny > 4096 .and. can_fft)
    ps%use_mg_backend = (method == PRES_MG_V22) .or. &
         (method == PRES_EXACT_DCT .and. nx * ny > 65536 .and. (.not. can_fft))
    if (bc == BC_PERIODIC .and. (method == PRES_RB_SOR .or. ps%use_mg_backend)) then
      if (mod(nx, 2) /= 0 .or. mod(ny, 2) /= 0) then
        st = status_fail(STAT_INVALID_ARG, &
             'pressure_init: periodic red-black SOR/MG requires even nx and ny')
        return
      end if
    end if

    ps%nx = nx
    ps%ny = ny
    ps%h = h
    ps%bc = bc
    ps%method = method
    ps%sor_omega = real(sor_optimal_omega(nx, ny, bc), sp)
    ps%max_iter = 2000
    if (present(max_iter)) ps%max_iter = max(1, max_iter)
    ps%last_iters = 0
    ps%last_rel_res = 0.0_dp
    ps%mg_nlevels = 0

    allocate(ps%rhs(nx, ny), ps%work1(nx, ny), ps%work2(nx, ny))
    ps%rhs = 0.0_sp; ps%work1 = 0.0_sp; ps%work2 = 0.0_sp

    if ((method == PRES_EXACT_DCT .or. method == PRES_EXACT_LOOP) .and. &
        (.not. ps%use_fft_backend) .and. (.not. ps%use_mg_backend)) then
      allocate(ps%tx(nx, nx), ps%tx_t(nx, nx))
      allocate(ps%ty(ny, ny), ps%ty_t(ny, ny))
      allocate(ps%inv_lam(nx, ny), evx(nx), evy(ny))

      if (bc == BC_WALL) then
        call build_dct2_basis(nx, ps%tx, evx)
        call build_dct2_basis(ny, ps%ty, evy)
      else
        call build_periodic_basis(nx, ps%tx, evx)
        call build_periodic_basis(ny, ps%ty, evy)
      end if
      do j = 1, nx
        do i = 1, nx
          ps%tx_t(i, j) = ps%tx(j, i)
        end do
      end do
      do j = 1, ny
        do i = 1, ny
          ps%ty_t(i, j) = ps%ty(j, i)
        end do
      end do

      h_dp = real(h, dp)
      do j = 1, ny
        do i = 1, nx
          if (i == 1 .and. j == 1) then
            ps%inv_lam(i, j) = 0.0_dp
          else
            lam = -(evx(i) + evy(j)) / (h_dp * h_dp)
            ps%inv_lam(i, j) = 1.0_dp / lam
          end if
        end do
      end do
      deallocate(evx, evy)
    else if (ps%use_fft_backend) then
      call fft_plan_init(ps%plan_x, nx, st)
      if (status_is_ok(st)) call fft_plan_init(ps%plan_y, ny, st)
      if (.not. status_is_ok(st)) then
        call pressure_destroy(ps)
        return
      end if
      allocate(ps%inv_lam(nx, ny))
      allocate(ps%c_x1(nx, ny), ps%c_x2(nx, ny), ps%c_y1(ny, nx), ps%c_y2(ny, nx))
      if (bc == BC_WALL) allocate(ps%fft_xy(nx, ny), ps%fft_yx(ny, nx))
      h_dp = real(h, dp)
      do j = 1, ny
        do i = 1, nx
          if (i == 1 .and. j == 1) then
            ps%inv_lam(i, j) = 0.0_dp
          else if (bc == BC_WALL) then
            lam = -4.0_dp / (h_dp * h_dp) * ( &
                 sin(real(i - 1, dp) * PI_DP / (2.0_dp * real(nx, dp)))**2 + &
                 sin(real(j - 1, dp) * PI_DP / (2.0_dp * real(ny, dp)))**2)
            ps%inv_lam(i, j) = 1.0_dp / lam
          else
            lam = -4.0_dp / (h_dp * h_dp) * ( &
                 sin(real(i - 1, dp) * PI_DP / real(nx, dp))**2 + &
                 sin(real(j - 1, dp) * PI_DP / real(ny, dp))**2)
            ps%inv_lam(i, j) = 1.0_dp / lam
          end if
        end do
      end do
    else if (ps%use_mg_backend) then
      cx = nx; cy = ny; h_lvl = h; lvl = 0
      do while (lvl < MAX_MG_LEVELS)
        lvl = lvl + 1
        ps%mg_lvls(lvl)%nx = cx
        ps%mg_lvls(lvl)%ny = cy
        ps%mg_lvls(lvl)%h  = h_lvl
        allocate(ps%mg_lvls(lvl)%res(cx, cy), ps%mg_lvls(lvl)%err(cx, cy))
        ps%mg_lvls(lvl)%res = 0.0_sp; ps%mg_lvls(lvl)%err = 0.0_sp
        if (lvl > 1) then
          allocate(ps%mg_lvls(lvl)%p(cx, cy), ps%mg_lvls(lvl)%rhs(cx, cy), &
               ps%mg_lvls(lvl)%mask(cx, cy))
          ps%mg_lvls(lvl)%p = 0.0_sp; ps%mg_lvls(lvl)%rhs = 0.0_sp; ps%mg_lvls(lvl)%mask = 1
        end if
        if (mod(cx, 2) /= 0 .or. mod(cy, 2) /= 0 .or. cx <= 4 .or. cy <= 4) exit
        if (bc == BC_PERIODIC .and. (mod(cx / 2, 2) /= 0 .or. mod(cy / 2, 2) /= 0)) exit
        cx = cx / 2; cy = cy / 2; h_lvl = h_lvl * 2.0_sp
      end do
      ps%mg_nlevels = lvl
    end if
  end subroutine pressure_init

  subroutine pressure_destroy(ps)
    type(pressure_solver_t), intent(inout) :: ps
    integer :: lvl
    if (allocated(ps%tx)) deallocate(ps%tx)
    if (allocated(ps%tx_t)) deallocate(ps%tx_t)
    if (allocated(ps%ty)) deallocate(ps%ty)
    if (allocated(ps%ty_t)) deallocate(ps%ty_t)
    if (allocated(ps%inv_lam)) deallocate(ps%inv_lam)
    if (allocated(ps%rhs)) deallocate(ps%rhs)
    if (allocated(ps%work1)) deallocate(ps%work1)
    if (allocated(ps%work2)) deallocate(ps%work2)
    if (allocated(ps%fft_xy)) deallocate(ps%fft_xy)
    if (allocated(ps%fft_yx)) deallocate(ps%fft_yx)
    if (allocated(ps%c_x1)) deallocate(ps%c_x1)
    if (allocated(ps%c_x2)) deallocate(ps%c_x2)
    if (allocated(ps%c_y1)) deallocate(ps%c_y1)
    if (allocated(ps%c_y2)) deallocate(ps%c_y2)
    call fft_plan_destroy(ps%plan_x)
    call fft_plan_destroy(ps%plan_y)
    do lvl = 1, ps%mg_nlevels
      if (allocated(ps%mg_lvls(lvl)%p)) deallocate(ps%mg_lvls(lvl)%p)
      if (allocated(ps%mg_lvls(lvl)%rhs)) deallocate(ps%mg_lvls(lvl)%rhs)
      if (allocated(ps%mg_lvls(lvl)%res)) deallocate(ps%mg_lvls(lvl)%res)
      if (allocated(ps%mg_lvls(lvl)%err)) deallocate(ps%mg_lvls(lvl)%err)
      if (allocated(ps%mg_lvls(lvl)%mask)) deallocate(ps%mg_lvls(lvl)%mask)
    end do
    ps%mg_nlevels = 0
    ps%use_fft_backend = .false.
    ps%use_mg_backend = .false.
    ps%nx = 0; ps%ny = 0
  end subroutine pressure_destroy

  !> Apply the 5-point discrete Laplacian L p (Neumann walls + mask or periodic).
  pure subroutine compute_laplacian(p, mask, lap, nx, ny, h, bc)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: p(nx, ny), h
    integer, intent(in) :: mask(nx, ny)
    real(sp), intent(out) :: lap(nx, ny)
    real(sp) :: inv_h2, s
    integer :: i, j, im, ip, jm, jp

    inv_h2 = 1.0_sp / (h * h)
    if (bc == BC_WALL) then
      if (all(mask == 1)) then
        ! Branchless Neumann fast path when domain contains no solid obstacles.
        do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp)
          im = max(1, i - 1); ip = min(nx, i + 1)
          jm = max(1, j - 1); jp = min(ny, j + 1)
          lap(i, j) = (p(im, j) + p(ip, j) + p(i, jm) + p(i, jp) - 4.0_sp * p(i, j)) * inv_h2
        end do
      else
        do concurrent (j = 1:ny, i = 1:nx) local(s)
          if (mask(i, j) == 0) then
            lap(i, j) = 0.0_sp
          else
            s = 0.0_sp
            if (i > 1) then
              if (mask(i - 1, j) == 1) s = s + (p(i - 1, j) - p(i, j))
            end if
            if (i < nx) then
              if (mask(i + 1, j) == 1) s = s + (p(i + 1, j) - p(i, j))
            end if
            if (j > 1) then
              if (mask(i, j - 1) == 1) s = s + (p(i, j - 1) - p(i, j))
            end if
            if (j < ny) then
              if (mask(i, j + 1) == 1) s = s + (p(i, j + 1) - p(i, j))
            end if
            lap(i, j) = s * inv_h2
          end if
        end do
      end if
    else
      do concurrent (j = 1:ny, i = 1:nx) local(im, ip, jm, jp)
        im = merge(nx, i - 1, i == 1)
        ip = merge(1, i + 1, i == nx)
        jm = merge(ny, j - 1, j == 1)
        jp = merge(1, j + 1, j == ny)
        lap(i, j) = (p(im, j) + p(ip, j) + p(i, jm) + p(i, jp) - 4.0_sp * p(i, j)) * inv_h2
      end do
    end if
  end subroutine compute_laplacian

  !> Solve L p = d (with mean removal on d and zero-mean gauge on p).
  !> For PRES_RB_SOR, abs_res_tol stops when max|d - L p| <= abs_res_tol.
  pure subroutine pressure_solve(ps, d, mask, p, abs_res_tol)
    type(pressure_solver_t), intent(inout) :: ps
    real(sp), intent(in) :: d(ps%nx, ps%ny)
    integer, intent(in) :: mask(ps%nx, ps%ny)
    real(sp), intent(inout) :: p(ps%nx, ps%ny)
    real(dp), intent(in), optional :: abs_res_tol
    real(dp) :: mean_d, tol_res, r_inf, d_inf
    integer :: i, j, nfluid

    ! Enforce Lemma 2 solvability: remove mean of RHS over fluid cells in dp.
    nfluid = count(mask == 1)
    if (nfluid == 0) then
      p = 0.0_sp
      ps%last_iters = 0
      ps%last_rel_res = 0.0_dp
      return
    end if

    do j = 1, ps%ny
      do i = 1, ps%nx
        if (mask(i, j) == 1) then
          ps%rhs(i, j) = d(i, j)
        else
          ps%rhs(i, j) = 0.0_sp
        end if
      end do
    end do
    mean_d = pairwise_sum2d_sp(ps%rhs) / real(nfluid, dp)
    do j = 1, ps%ny
      do i = 1, ps%nx
        if (mask(i, j) == 1) then
          ps%rhs(i, j) = ps%rhs(i, j) - real(mean_d, sp)
        end if
      end do
    end do

    select case (ps%method)
    case (PRES_EXACT_DCT)
      if (nfluid < ps%nx * ps%ny .and. ps%bc == BC_WALL) then
        tol_res = 1.0e-5_dp
        if (present(abs_res_tol)) tol_res = max(1.0e-12_dp, abs_res_tol)
        call solve_rb_sor(ps, mask, p, tol_res)
      else if (ps%use_fft_backend) then
        call solve_fft_5smooth(ps, p)
        ps%last_iters = 1
      else if (ps%use_mg_backend) then
        tol_res = 1.0e-5_dp
        if (present(abs_res_tol)) tol_res = max(1.0e-12_dp, abs_res_tol)
        call solve_mg_v22(ps, mask, p, tol_res)
      else
        call solve_exact_matmul(ps, p)
        ps%last_iters = 1
      end if
    case (PRES_EXACT_LOOP)
      if (nfluid < ps%nx * ps%ny .and. ps%bc == BC_WALL) then
        tol_res = 1.0e-5_dp
        if (present(abs_res_tol)) tol_res = max(1.0e-12_dp, abs_res_tol)
        call solve_rb_sor(ps, mask, p, tol_res)
      else
        call solve_exact_loops(ps, p)
        ps%last_iters = 1
      end if
    case (PRES_RB_SOR)
      tol_res = 1.0e-5_dp
      if (present(abs_res_tol)) tol_res = max(1.0e-12_dp, abs_res_tol)
      call solve_rb_sor(ps, mask, p, tol_res)
    case (PRES_FFT_DCT)
      if (nfluid < ps%nx * ps%ny .and. ps%bc == BC_WALL) then
        tol_res = 1.0e-5_dp
        if (present(abs_res_tol)) tol_res = max(1.0e-12_dp, abs_res_tol)
        call solve_rb_sor(ps, mask, p, tol_res)
      else
        call solve_fft_5smooth(ps, p)
        ps%last_iters = 1
      end if
    case (PRES_MG_V22)
      tol_res = 1.0e-5_dp
      if (present(abs_res_tol)) tol_res = max(1.0e-12_dp, abs_res_tol)
      call solve_mg_v22(ps, mask, p, tol_res)
    end select

    ! Remove mean gauge from p in dp.
    call remove_mean_fluid(p, mask, ps%nx, ps%ny, nfluid)

    ! Record relative residual ||d - L p||_inf / max(||d||_inf, 1e-30).
    call compute_laplacian(p, mask, ps%work2, ps%nx, ps%ny, ps%h, ps%bc)
    r_inf = 0.0_dp
    d_inf = 0.0_dp
    do j = 1, ps%ny
      do i = 1, ps%nx
        if (mask(i, j) == 1) then
          r_inf = max(r_inf, abs(real(ps%rhs(i, j), dp) - real(ps%work2(i, j), dp)))
          d_inf = max(d_inf, abs(real(ps%rhs(i, j), dp)))
        end if
      end do
    end do
    if (d_inf > 1.0e-30_dp) then
      ps%last_rel_res = r_inf / d_inf
    else
      ps%last_rel_res = r_inf
    end if
  end subroutine pressure_solve

  pure subroutine solve_exact_matmul(ps, p)
    type(pressure_solver_t), intent(inout) :: ps
    real(sp), intent(out) :: p(ps%nx, ps%ny)
    integer :: i, j

    ps%work1 = matmul(ps%tx, ps%rhs)
    ps%work2 = matmul(ps%work1, ps%ty_t)
    do concurrent (j = 1:ps%ny, i = 1:ps%nx)
      ps%work2(i, j) = real(real(ps%work2(i, j), dp) * ps%inv_lam(i, j), sp)
    end do
    ps%work1 = matmul(ps%tx_t, ps%work2)
    p = matmul(ps%work1, ps%ty)
  end subroutine solve_exact_matmul

  !> Explicit fixed-order reference transform (slow, obviously correct oracle).
  pure subroutine solve_exact_loops(ps, p)
    type(pressure_solver_t), intent(inout) :: ps
    real(sp), intent(out) :: p(ps%nx, ps%ny)
    integer :: i, j, k
    real(dp) :: acc

    ! work1 = tx * rhs
    do j = 1, ps%ny
      do i = 1, ps%nx
        acc = 0.0_dp
        do k = 1, ps%nx
          acc = acc + real(ps%tx(i, k), dp) * real(ps%rhs(k, j), dp)
        end do
        ps%work1(i, j) = real(acc, sp)
      end do
    end do
    ! work2 = work1 * transpose(ty)
    do j = 1, ps%ny
      do i = 1, ps%nx
        acc = 0.0_dp
        do k = 1, ps%ny
          acc = acc + real(ps%work1(i, k), dp) * real(ps%ty(j, k), dp)
        end do
        ps%work2(i, j) = real(acc * ps%inv_lam(i, j), sp)
      end do
    end do
    ! work1 = transpose(tx) * work2
    do j = 1, ps%ny
      do i = 1, ps%nx
        acc = 0.0_dp
        do k = 1, ps%nx
          acc = acc + real(ps%tx(k, i), dp) * real(ps%work2(k, j), dp)
        end do
        ps%work1(i, j) = real(acc, sp)
      end do
    end do
    ! p = work1 * ty
    do j = 1, ps%ny
      do i = 1, ps%nx
        acc = 0.0_dp
        do k = 1, ps%ny
          acc = acc + real(ps%work1(i, k), dp) * real(ps%ty(k, j), dp)
        end do
        p(i, j) = real(acc, sp)
      end do
    end do
  end subroutine solve_exact_loops

  !> Red-black SOR with stride-2 inner loops (no mod inside inner loop).
  pure subroutine solve_rb_sor(ps, mask, p, abs_res_tol)
    type(pressure_solver_t), intent(inout) :: ps
    integer, intent(in) :: mask(ps%nx, ps%ny)
    real(sp), intent(inout) :: p(ps%nx, ps%ny)
    real(dp), intent(in) :: abs_res_tol
    real(sp) :: h2, om, om1, s, r_ij
    real(dp) :: rmax
    integer :: iter, color, i, j, istart, nn, im, ip, jm, jp

    h2 = ps%h * ps%h
    om = ps%sor_omega
    om1 = 1.0_sp - om

    do iter = 1, ps%max_iter
      do color = 0, 1
        if (ps%bc == BC_WALL) then
          do j = 1, ps%ny
            istart = 1 + mod(j + color, 2)
            do i = istart, ps%nx, 2
              if (mask(i, j) == 0) cycle
              s = 0.0_sp
              nn = 0
              if (i > 1) then
                if (mask(i - 1, j) == 1) then
                  s = s + p(i - 1, j); nn = nn + 1
                end if
              end if
              if (i < ps%nx) then
                if (mask(i + 1, j) == 1) then
                  s = s + p(i + 1, j); nn = nn + 1
                end if
              end if
              if (j > 1) then
                if (mask(i, j - 1) == 1) then
                  s = s + p(i, j - 1); nn = nn + 1
                end if
              end if
              if (j < ps%ny) then
                if (mask(i, j + 1) == 1) then
                  s = s + p(i, j + 1); nn = nn + 1
                end if
              end if
              if (nn > 0) then
                p(i, j) = om1 * p(i, j) + om * (s - h2 * ps%rhs(i, j)) / real(nn, sp)
              end if
            end do
          end do
        else
          do j = 1, ps%ny
            jm = merge(ps%ny, j - 1, j == 1)
            jp = merge(1, j + 1, j == ps%ny)
            istart = 1 + mod(j + color, 2)
            do i = istart, ps%nx, 2
              im = merge(ps%nx, i - 1, i == 1)
              ip = merge(1, i + 1, i == ps%nx)
              s = p(im, j) + p(ip, j) + p(i, jm) + p(i, jp)
              p(i, j) = om1 * p(i, j) + om * 0.25_sp * (s - h2 * ps%rhs(i, j))
            end do
          end do
        end if
      end do

      if (mod(iter, 10) == 0 .or. iter == ps%max_iter) then
        call compute_laplacian(p, mask, ps%work2, ps%nx, ps%ny, ps%h, ps%bc)
        rmax = 0.0_dp
        do j = 1, ps%ny
          do i = 1, ps%nx
            if (mask(i, j) == 1) then
              r_ij = abs(ps%rhs(i, j) - ps%work2(i, j))
              if (real(r_ij, dp) > rmax) rmax = real(r_ij, dp)
            end if
          end do
        end do
        ps%last_iters = iter
        if (rmax <= abs_res_tol) exit
      end if
    end do
  end subroutine solve_rb_sor

  pure subroutine remove_mean_fluid(p, mask, nx, ny, nfluid)
    integer, intent(in) :: nx, ny, nfluid
    real(sp), intent(inout) :: p(nx, ny)
    integer, intent(in) :: mask(nx, ny)
    real(dp) :: mean_p
    integer :: i, j

    do j = 1, ny
      do i = 1, nx
        if (mask(i, j) == 0) p(i, j) = 0.0_sp
      end do
    end do
    mean_p = pairwise_sum2d_sp(p) / real(nfluid, dp)
    do j = 1, ny
      do i = 1, nx
        if (mask(i, j) == 1) p(i, j) = p(i, j) - real(mean_p, sp)
      end do
    end do
  end subroutine remove_mean_fluid

  !> Build orthonormal DCT-II basis and 1D Neumann eigenvalues in dp.
  pure subroutine build_dct2_basis(n, mat, eig)
    integer, intent(in) :: n
    real(sp), intent(out) :: mat(n, n)
    real(dp), intent(out) :: eig(n)
    real(dp) :: a, th
    integer :: k, j

    do k = 1, n
      if (k == 1) then
        a = sqrt(1.0_dp / real(n, dp))
      else
        a = sqrt(2.0_dp / real(n, dp))
      end if
      th = PI_DP * real(k - 1, dp) / real(n, dp)
      eig(k) = 4.0_dp * sin(0.5_dp * th)**2
      do j = 1, n
        mat(k, j) = real(a * cos(th * (real(j, dp) - 0.5_dp)), sp)
      end do
    end do
  end subroutine build_dct2_basis

  !> Build orthonormal real periodic DFT basis and 1D periodic eigenvalues in dp.
  pure subroutine build_periodic_basis(n, mat, eig)
    integer, intent(in) :: n
    real(sp), intent(out) :: mat(n, n)
    real(dp), intent(out) :: eig(n)
    real(dp) :: a, th
    integer :: row, k, j

    ! Mode 0: constant.
    a = sqrt(1.0_dp / real(n, dp))
    eig(1) = 0.0_dp
    do j = 1, n
      mat(1, j) = real(a, sp)
    end do

    row = 2
    k = 1
    do while (row <= n)
      if (2 * k == n) then
        ! Nyquist cosine mode for even n.
        a = sqrt(1.0_dp / real(n, dp))
        eig(row) = 4.0_dp
        do j = 1, n
          mat(row, j) = real(a * cos(PI_DP * real(j - 1, dp)), sp)
        end do
        row = row + 1
      else
        a = sqrt(2.0_dp / real(n, dp))
        th = 2.0_dp * PI_DP * real(k, dp) / real(n, dp)
        eig(row) = 4.0_dp * sin(0.5_dp * th)**2
        do j = 1, n
          mat(row, j) = real(a * cos(th * real(j - 1, dp)), sp)
        end do
        row = row + 1
        if (row <= n) then
          eig(row) = 4.0_dp * sin(0.5_dp * th)**2
          do j = 1, n
            mat(row, j) = real(a * sin(th * real(j - 1, dp)), sp)
          end do
          row = row + 1
        end if
      end if
      k = k + 1
    end do
  end subroutine build_periodic_basis

  !> Wave 32 exact O(N log N) 5-smooth mixed-radix spectral Poisson solver (zero heap alloc).
  !> Supports both BC_WALL (Makhoul DCT-II) and BC_PERIODIC (2D FFT) with unit-stride
  !> transposed y-passes and do concurrent batching across all rows/columns.
  pure subroutine solve_fft_5smooth(ps, p)
    type(pressure_solver_t), intent(inout) :: ps
    real(sp), intent(out) :: p(ps%nx, ps%ny)
    integer :: nx, ny, i, j

    nx = ps%nx; ny = ps%ny
    if (ps%bc == BC_WALL) then
      do concurrent (j = 1:ny, i = 1:nx)
        ps%fft_xy(i, j) = real(ps%rhs(i, j), dp)
      end do
      do concurrent (j = 1:ny)
        call fft_dct2_1d(ps%plan_x, ps%fft_xy(:, j), ps%c_x1(:, j), ps%c_x2(:, j), inverse=.false.)
      end do
      do concurrent (i = 1:nx, j = 1:ny)
        ps%fft_yx(j, i) = ps%fft_xy(i, j)
      end do
      do concurrent (i = 1:nx)
        call fft_dct2_1d(ps%plan_y, ps%fft_yx(:, i), ps%c_y1(:, i), ps%c_y2(:, i), inverse=.false.)
      end do
      do concurrent (i = 1:nx, j = 1:ny)
        ps%fft_yx(j, i) = ps%fft_yx(j, i) * ps%inv_lam(i, j)
      end do
      do concurrent (i = 1:nx)
        call fft_dct2_1d(ps%plan_y, ps%fft_yx(:, i), ps%c_y1(:, i), ps%c_y2(:, i), inverse=.true.)
      end do
      do concurrent (j = 1:ny, i = 1:nx)
        ps%fft_xy(i, j) = ps%fft_yx(j, i)
      end do
      do concurrent (j = 1:ny)
        call fft_dct2_1d(ps%plan_x, ps%fft_xy(:, j), ps%c_x1(:, j), ps%c_x2(:, j), inverse=.true.)
      end do
      do concurrent (j = 1:ny, i = 1:nx)
        p(i, j) = real(ps%fft_xy(i, j), sp)
      end do
    else
      do concurrent (j = 1:ny, i = 1:nx)
        ps%c_x1(i, j) = cmplx(real(ps%rhs(i, j), dp), 0.0_dp, kind=dp)
      end do
      do concurrent (j = 1:ny)
        call fft_exec_1d(ps%plan_x, ps%c_x1(:, j), ps%c_x2(:, j), inverse=.false.)
      end do
      do concurrent (i = 1:nx, j = 1:ny)
        ps%c_y1(j, i) = ps%c_x1(i, j)
      end do
      do concurrent (i = 1:nx)
        call fft_exec_1d(ps%plan_y, ps%c_y1(:, i), ps%c_y2(:, i), inverse=.false.)
      end do
      do concurrent (i = 1:nx, j = 1:ny)
        ps%c_y1(j, i) = ps%c_y1(j, i) * ps%inv_lam(i, j)
      end do
      do concurrent (i = 1:nx)
        call fft_exec_1d(ps%plan_y, ps%c_y1(:, i), ps%c_y2(:, i), inverse=.true.)
      end do
      do concurrent (j = 1:ny, i = 1:nx)
        ps%c_x1(i, j) = ps%c_y1(j, i)
      end do
      do concurrent (j = 1:ny)
        call fft_exec_1d(ps%plan_x, ps%c_x1(:, j), ps%c_x2(:, j), inverse=.true.)
      end do
      do concurrent (j = 1:ny, i = 1:nx)
        p(i, j) = real(real(ps%c_x1(i, j), dp), sp)
      end do
    end if
  end subroutine solve_fft_5smooth

  !> Preallocated zero-heap geometric multigrid V(2,2) solver (Wave 32).
  pure subroutine solve_mg_v22(ps, mask, p, abs_res_tol)
    type(pressure_solver_t), intent(inout) :: ps
    integer, intent(in) :: mask(ps%nx, ps%ny)
    real(sp), intent(inout) :: p(ps%nx, ps%ny)
    real(dp), intent(in) :: abs_res_tol
    real(dp) :: rmax
    integer :: cyc, max_cyc, i, j

    max_cyc = min(40, max(1, ps%max_iter))
    do cyc = 1, max_cyc
      call mg_vcycle_prealloc(ps, p, ps%rhs, mask, 2, 2)
      call compute_laplacian(p, mask, ps%work2, ps%nx, ps%ny, ps%h, ps%bc)
      rmax = 0.0_dp
      do j = 1, ps%ny
        do i = 1, ps%nx
          if (mask(i, j) == 1) then
            rmax = max(rmax, abs(real(ps%rhs(i, j), dp) - real(ps%work2(i, j), dp)))
          end if
        end do
      end do
      ps%last_iters = cyc
      if (rmax <= abs_res_tol) exit
    end do
  end subroutine solve_mg_v22

  !> Iterative zero-allocation cell-centred V(n1, n2) cycle over ps%mg_lvls(1..mg_nlevels).
  pure subroutine mg_vcycle_prealloc(ps, p_fine, d_fine, mask_fine, n1, n2)
    type(pressure_solver_t), intent(inout) :: ps
    real(sp), intent(inout) :: p_fine(ps%nx, ps%ny)
    real(sp), intent(in) :: d_fine(ps%nx, ps%ny)
    integer, intent(in) :: mask_fine(ps%nx, ps%ny), n1, n2
    integer :: nl, lvl, k, nfluid

    nl = ps%mg_nlevels
    if (nl <= 1) then
      do k = 1, 60
        call rb_gs_sweep(p_fine, d_fine, mask_fine, ps%nx, ps%ny, ps%h, ps%bc)
      end do
      nfluid = count(mask_fine == 1)
      if (nfluid > 0) call remove_mean_fluid(p_fine, mask_fine, ps%nx, ps%ny, nfluid)
      return
    end if

    ! Downward leg: pre-smooth + compute residual + full-weighting restrict.
    do k = 1, n1
      call rb_gs_sweep(p_fine, d_fine, mask_fine, ps%nx, ps%ny, ps%h, ps%bc)
    end do
    call mg_residual_and_restrict(p_fine, d_fine, mask_fine, ps%mg_lvls(1)%res, &
         ps%nx, ps%ny, ps%h, ps%bc, ps%mg_lvls(2)%rhs, ps%mg_lvls(2)%mask, &
         ps%mg_lvls(2)%nx, ps%mg_lvls(2)%ny)
    ps%mg_lvls(2)%p = 0.0_sp

    do lvl = 2, nl - 1
      do k = 1, n1
        call rb_gs_sweep(ps%mg_lvls(lvl)%p, ps%mg_lvls(lvl)%rhs, ps%mg_lvls(lvl)%mask, &
             ps%mg_lvls(lvl)%nx, ps%mg_lvls(lvl)%ny, ps%mg_lvls(lvl)%h, ps%bc)
      end do
      call mg_residual_and_restrict(ps%mg_lvls(lvl)%p, ps%mg_lvls(lvl)%rhs, &
           ps%mg_lvls(lvl)%mask, ps%mg_lvls(lvl)%res, &
           ps%mg_lvls(lvl)%nx, ps%mg_lvls(lvl)%ny, ps%mg_lvls(lvl)%h, ps%bc, &
           ps%mg_lvls(lvl + 1)%rhs, ps%mg_lvls(lvl + 1)%mask, &
           ps%mg_lvls(lvl + 1)%nx, ps%mg_lvls(lvl + 1)%ny)
      ps%mg_lvls(lvl + 1)%p = 0.0_sp
    end do

    ! Coarsest grid solve.
    do k = 1, 60
      call rb_gs_sweep(ps%mg_lvls(nl)%p, ps%mg_lvls(nl)%rhs, ps%mg_lvls(nl)%mask, &
           ps%mg_lvls(nl)%nx, ps%mg_lvls(nl)%ny, ps%mg_lvls(nl)%h, ps%bc)
    end do
    nfluid = count(ps%mg_lvls(nl)%mask == 1)
    if (nfluid > 0) call remove_mean_fluid(ps%mg_lvls(nl)%p, ps%mg_lvls(nl)%mask, &
         ps%mg_lvls(nl)%nx, ps%mg_lvls(nl)%ny, nfluid)

    ! Upward leg: bilinear prolongation + post-smooth.
    do lvl = nl - 1, 2, -1
      call mg_prolong_add(ps%mg_lvls(lvl + 1)%p, ps%mg_lvls(lvl + 1)%nx, ps%mg_lvls(lvl + 1)%ny, &
           ps%mg_lvls(lvl)%p, ps%mg_lvls(lvl)%mask, ps%mg_lvls(lvl)%nx, ps%mg_lvls(lvl)%ny, ps%bc)
      do k = 1, n2
        call rb_gs_sweep(ps%mg_lvls(lvl)%p, ps%mg_lvls(lvl)%rhs, ps%mg_lvls(lvl)%mask, &
             ps%mg_lvls(lvl)%nx, ps%mg_lvls(lvl)%ny, ps%mg_lvls(lvl)%h, ps%bc)
      end do
    end do

    call mg_prolong_add(ps%mg_lvls(2)%p, ps%mg_lvls(2)%nx, ps%mg_lvls(2)%ny, &
         p_fine, mask_fine, ps%nx, ps%ny, ps%bc)
    do k = 1, n2
      call rb_gs_sweep(p_fine, d_fine, mask_fine, ps%nx, ps%ny, ps%h, ps%bc)
    end do
  end subroutine mg_vcycle_prealloc

  pure subroutine mg_residual_and_restrict(p, d, mask, res, nx, ny, h, bc, rc, mask_c, nxc, nyc)
    integer, intent(in) :: nx, ny, bc, nxc, nyc
    real(sp), intent(in) :: p(nx, ny), d(nx, ny), h
    integer, intent(in) :: mask(nx, ny)
    real(sp), intent(out) :: res(nx, ny), rc(nxc, nyc)
    integer, intent(out) :: mask_c(nxc, nyc)
    integer :: i, j, ic, jc, cnt_f

    call compute_laplacian(p, mask, res, nx, ny, h, bc)
    do concurrent (j = 1:ny, i = 1:nx)
      res(i, j) = merge(d(i, j) - res(i, j), 0.0_sp, mask(i, j) == 1)
    end do
    do concurrent (jc = 1:nyc, ic = 1:nxc) local(cnt_f)
      cnt_f = mask(2 * ic - 1, 2 * jc - 1) + mask(2 * ic, 2 * jc - 1) + &
              mask(2 * ic - 1, 2 * jc)     + mask(2 * ic, 2 * jc)
      if (cnt_f > 0) then
        mask_c(ic, jc) = 1
        rc(ic, jc) = 0.25_sp * (res(2 * ic - 1, 2 * jc - 1) + res(2 * ic, 2 * jc - 1) + &
                                res(2 * ic - 1, 2 * jc)     + res(2 * ic, 2 * jc))
      else
        mask_c(ic, jc) = 0
        rc(ic, jc) = 0.0_sp
      end if
    end do
  end subroutine mg_residual_and_restrict

  pure subroutine mg_prolong_add(ec, nxc, nyc, p, mask, nx, ny, bc)
    integer, intent(in) :: nxc, nyc, nx, ny, bc
    real(sp), intent(in) :: ec(nxc, nyc)
    real(sp), intent(inout) :: p(nx, ny)
    integer, intent(in) :: mask(nx, ny)
    integer :: i, j, ic, jc, ia, ja

    do concurrent (j = 1:ny, i = 1:nx) local(ic, jc, ia, ja)
      if (mask(i, j) == 1) then
        jc = (j + 1) / 2
        ic = (i + 1) / 2
        if (bc == BC_PERIODIC) then
          ja = merge(jc - 1, jc + 1, mod(j, 2) == 1)
          if (ja < 1) ja = nyc
          if (ja > nyc) ja = 1
          ia = merge(ic - 1, ic + 1, mod(i, 2) == 1)
          if (ia < 1) ia = nxc
          if (ia > nxc) ia = 1
        else
          ja = min(max(merge(jc - 1, jc + 1, mod(j, 2) == 1), 1), nyc)
          ia = min(max(merge(ic - 1, ic + 1, mod(i, 2) == 1), 1), nxc)
        end if
        p(i, j) = p(i, j) + 0.5625_sp * ec(ic, jc) + &
                  0.1875_sp * (ec(ia, jc) + ec(ic, ja)) + &
                  0.0625_sp * ec(ia, ja)
      end if
    end do
  end subroutine mg_prolong_add

  !> One red-black Gauss-Seidel sweep (omega = 1.0) with 2D do concurrent parallelism.
  pure subroutine rb_gs_sweep(p, d, mask, nx, ny, h, bc)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(inout) :: p(nx, ny)
    real(sp), intent(in) :: d(nx, ny), h
    integer, intent(in) :: mask(nx, ny)
    real(sp) :: h2, s
    integer :: color, i, j, ic, half_x, nn, im, ip, jm, jp

    h2 = h * h
    half_x = (nx + 1) / 2
    do color = 0, 1
      if (bc == BC_WALL) then
        do concurrent (j = 1:ny, ic = 1:half_x) local(i, s, nn)
          i = 2 * ic - 1 + mod(j + color, 2)
          if (i <= nx) then
            if (mask(i, j) == 1) then
              if (i > 1 .and. i < nx .and. j > 1 .and. j < ny) then
                if (mask(i - 1, j) + mask(i + 1, j) + mask(i, j - 1) + mask(i, j + 1) == 4) then
                  p(i, j) = 0.25_sp * (p(i - 1, j) + p(i + 1, j) + p(i, j - 1) + p(i, j + 1) - h2 * d(i, j))
                else
                  s = 0.0_sp; nn = 0
                  if (mask(i - 1, j) == 1) then; s = s + p(i - 1, j); nn = nn + 1; end if
                  if (mask(i + 1, j) == 1) then; s = s + p(i + 1, j); nn = nn + 1; end if
                  if (mask(i, j - 1) == 1) then; s = s + p(i, j - 1); nn = nn + 1; end if
                  if (mask(i, j + 1) == 1) then; s = s + p(i, j + 1); nn = nn + 1; end if
                  if (nn > 0) p(i, j) = (s - h2 * d(i, j)) / real(nn, sp)
                end if
              else
                s = 0.0_sp; nn = 0
                if (i > 1) then
                  if (mask(i - 1, j) == 1) then; s = s + p(i - 1, j); nn = nn + 1; end if
                end if
                if (i < nx) then
                  if (mask(i + 1, j) == 1) then; s = s + p(i + 1, j); nn = nn + 1; end if
                end if
                if (j > 1) then
                  if (mask(i, j - 1) == 1) then; s = s + p(i, j - 1); nn = nn + 1; end if
                end if
                if (j < ny) then
                  if (mask(i, j + 1) == 1) then; s = s + p(i, j + 1); nn = nn + 1; end if
                end if
                if (nn > 0) p(i, j) = (s - h2 * d(i, j)) / real(nn, sp)
              end if
            end if
          end if
        end do
      else
        do concurrent (j = 1:ny, ic = 1:half_x) local(i, im, ip, jm, jp, s)
          i = 2 * ic - 1 + mod(j + color, 2)
          if (i <= nx) then
            jm = merge(ny, j - 1, j == 1)
            jp = merge(1, j + 1, j == ny)
            im = merge(nx, i - 1, i == 1)
            ip = merge(1, i + 1, i == nx)
            s = p(im, j) + p(ip, j) + p(i, jm) + p(i, jp)
            p(i, j) = 0.25_sp * (s - h2 * d(i, j))
          end if
        end do
      end if
    end do
  end subroutine rb_gs_sweep

end module swirltran_pressure
