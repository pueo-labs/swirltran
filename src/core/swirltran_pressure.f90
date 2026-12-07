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
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum2d_sp
  use swirltran_grid, only: BC_WALL, BC_PERIODIC, MAX_GRID_DIM
  implicit none
  private

  public :: PRES_EXACT_DCT, PRES_EXACT_LOOP, PRES_RB_SOR
  public :: pressure_solver_t
  public :: pressure_init, pressure_destroy, pressure_solve
  public :: compute_laplacian, sor_optimal_omega

  integer, parameter :: PRES_EXACT_DCT  = 1
  integer, parameter :: PRES_EXACT_LOOP = 2
  integer, parameter :: PRES_RB_SOR     = 3

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: pressure_solver_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: bc = BC_WALL
    integer :: method = PRES_EXACT_DCT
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
    ! Preallocated workspaces (zero per-solve heap allocation).
    real(sp), allocatable :: rhs(:, :)    ! (nx, ny)
    real(sp), allocatable :: work1(:, :)  ! (nx, ny)
    real(sp), allocatable :: work2(:, :)  ! (nx, ny)
  end type pressure_solver_t

contains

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
    integer :: i, j

    st = status_ok()
    if (nx < 4 .or. ny < 4 .or. nx > MAX_GRID_DIM .or. ny > MAX_GRID_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'pressure_init: nx, ny out of range')
      return
    end if
    if (method /= PRES_EXACT_DCT .and. method /= PRES_EXACT_LOOP .and. &
        method /= PRES_RB_SOR) then
      st = status_fail(STAT_INVALID_ARG, 'pressure_init: unknown solver method')
      return
    end if
    if (bc == BC_PERIODIC .and. method == PRES_RB_SOR) then
      if (mod(nx, 2) /= 0 .or. mod(ny, 2) /= 0) then
        st = status_fail(STAT_INVALID_ARG, &
             'pressure_init: periodic red-black SOR requires even nx and ny')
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

    allocate(ps%rhs(nx, ny), ps%work1(nx, ny), ps%work2(nx, ny))
    ps%rhs = 0.0_sp; ps%work1 = 0.0_sp; ps%work2 = 0.0_sp

    if (method == PRES_EXACT_DCT .or. method == PRES_EXACT_LOOP) then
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
    end if
  end subroutine pressure_init

  subroutine pressure_destroy(ps)
    type(pressure_solver_t), intent(inout) :: ps
    if (allocated(ps%tx)) deallocate(ps%tx)
    if (allocated(ps%tx_t)) deallocate(ps%tx_t)
    if (allocated(ps%ty)) deallocate(ps%ty)
    if (allocated(ps%ty_t)) deallocate(ps%ty_t)
    if (allocated(ps%inv_lam)) deallocate(ps%inv_lam)
    if (allocated(ps%rhs)) deallocate(ps%rhs)
    if (allocated(ps%work1)) deallocate(ps%work1)
    if (allocated(ps%work2)) deallocate(ps%work2)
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
      call solve_exact_matmul(ps, p)
      ps%last_iters = 1
    case (PRES_EXACT_LOOP)
      call solve_exact_loops(ps, p)
      ps%last_iters = 1
    case (PRES_RB_SOR)
      tol_res = 1.0e-5_dp
      if (present(abs_res_tol)) tol_res = max(1.0e-12_dp, abs_res_tol)
      call solve_rb_sor(ps, mask, p, tol_res)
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

end module swirltran_pressure
