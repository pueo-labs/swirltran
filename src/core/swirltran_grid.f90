!> Staggered Marker-and-Cell (MAC) 2D grid, masks, and discrete operators (K4).
!>
!> Storage layout (column-major, x contiguous):
!>   p(1:nx, 1:ny), dye(1:nx, 1:ny) : cell centres at ((i-1/2)*h, (j-1/2)*h)
!>   u(0:nx, 1:ny)                  : x-velocity on right face of cell (i,j)
!>   v(1:nx, 0:ny)                  : y-velocity on top face of cell (i,j)
!>   mask(1:nx, 1:ny)               : 1 = fluid, 0 = solid
!>
!> Exact adjoint pair: <G p, w>_f = -<p, D w>_c. See docs/math/operators.md.
module swirltran_grid
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG
  use swirltran_reduce, only: pairwise_sum_dp
  implicit none
  private

  public :: BC_WALL, BC_PERIODIC, MAX_GRID_DIM
  public :: mac_grid_t
  public :: grid_init, grid_destroy, grid_zero
  public :: apply_velocity_bc, compute_divergence, subtract_pressure_grad
  public :: scale_free_divergence, max_velocity, kinetic_energy_dp, enstrophy_dp

  integer, parameter :: BC_WALL      = 1
  integer, parameter :: BC_PERIODIC  = 2
  integer, parameter :: MAX_GRID_DIM = 4096

  type :: mac_grid_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: bc = BC_WALL
    real(sp) :: h = 1.0_sp
    real(sp), allocatable :: u(:, :)        ! (0:nx, 1:ny)
    real(sp), allocatable :: v(:, :)        ! (1:nx, 0:ny)
    real(sp), allocatable :: p(:, :)        ! (1:nx, 1:ny)
    real(sp), allocatable :: dye(:, :)      ! (1:nx, 1:ny)
    integer,  allocatable :: mask(:, :)     ! (1:nx, 1:ny): 1=fluid, 0=solid
    ! Preallocated solver workspaces (zero per-step heap or stack allocation).
    real(sp), allocatable :: u_tmp(:, :)    ! (0:nx, 1:ny)
    real(sp), allocatable :: v_tmp(:, :)    ! (1:nx, 0:ny)
    real(sp), allocatable :: u_hat(:, :)    ! (0:nx, 1:ny)
    real(sp), allocatable :: u_lo(:, :)     ! (0:nx, 1:ny)
    real(sp), allocatable :: u_hi(:, :)     ! (0:nx, 1:ny)
    real(sp), allocatable :: v_hat(:, :)    ! (1:nx, 0:ny)
    real(sp), allocatable :: v_lo(:, :)     ! (1:nx, 0:ny)
    real(sp), allocatable :: v_hi(:, :)     ! (1:nx, 0:ny)
    real(sp), allocatable :: dye_tmp(:, :)  ! (1:nx, 1:ny)
    real(sp), allocatable :: div(:, :)      ! (1:nx, 1:ny)
    real(sp), allocatable :: s_hat(:, :)    ! (1:nx, 1:ny)
    real(sp), allocatable :: s_back(:, :)   ! (1:nx, 1:ny)
    real(sp), allocatable :: s_lo(:, :)     ! (1:nx, 1:ny)
    real(sp), allocatable :: s_hi(:, :)     ! (1:nx, 1:ny)
  end type mac_grid_t

contains

  !> Allocate staggered MAC grid and workspaces once.
  subroutine grid_init(g, nx, ny, h, bc, st)
    type(mac_grid_t), intent(out) :: g
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: h
    type(status_t), intent(out) :: st

    st = status_ok()
    if (nx < 4 .or. ny < 4 .or. nx > MAX_GRID_DIM .or. ny > MAX_GRID_DIM) then
      st = status_fail(STAT_INVALID_ARG, 'grid_init: nx, ny must be in 4..4096')
      return
    end if
    if (.not. ieee_is_finite(h)) then
      st = status_fail(STAT_INVALID_ARG, 'grid_init: cell width h must be finite')
      return
    end if
    if (h <= 0.0_sp) then
      st = status_fail(STAT_INVALID_ARG, 'grid_init: cell width h must be > 0')
      return
    end if
    if (bc /= BC_WALL .and. bc /= BC_PERIODIC) then
      st = status_fail(STAT_INVALID_ARG, 'grid_init: invalid boundary mode')
      return
    end if

    g%nx = nx
    g%ny = ny
    g%h = h
    g%bc = bc

    allocate(g%u(0:nx, 1:ny), g%v(1:nx, 0:ny))
    allocate(g%p(1:nx, 1:ny), g%dye(1:nx, 1:ny), g%mask(1:nx, 1:ny))
    allocate(g%u_tmp(0:nx, 1:ny), g%v_tmp(1:nx, 0:ny), g%dye_tmp(1:nx, 1:ny))
    allocate(g%u_hat(0:nx, 1:ny), g%u_lo(0:nx, 1:ny), g%u_hi(0:nx, 1:ny))
    allocate(g%v_hat(1:nx, 0:ny), g%v_lo(1:nx, 0:ny), g%v_hi(1:nx, 0:ny))
    allocate(g%div(1:nx, 1:ny), g%s_hat(1:nx, 1:ny), g%s_back(1:nx, 1:ny))
    allocate(g%s_lo(1:nx, 1:ny), g%s_hi(1:nx, 1:ny))

    g%mask = 1
    call grid_zero(g)
  end subroutine grid_init

  subroutine grid_destroy(g)
    type(mac_grid_t), intent(inout) :: g
    if (allocated(g%u)) deallocate(g%u)
    if (allocated(g%v)) deallocate(g%v)
    if (allocated(g%p)) deallocate(g%p)
    if (allocated(g%dye)) deallocate(g%dye)
    if (allocated(g%mask)) deallocate(g%mask)
    if (allocated(g%u_tmp)) deallocate(g%u_tmp)
    if (allocated(g%v_tmp)) deallocate(g%v_tmp)
    if (allocated(g%u_hat)) deallocate(g%u_hat)
    if (allocated(g%u_lo)) deallocate(g%u_lo)
    if (allocated(g%u_hi)) deallocate(g%u_hi)
    if (allocated(g%v_hat)) deallocate(g%v_hat)
    if (allocated(g%v_lo)) deallocate(g%v_lo)
    if (allocated(g%v_hi)) deallocate(g%v_hi)
    if (allocated(g%dye_tmp)) deallocate(g%dye_tmp)
    if (allocated(g%div)) deallocate(g%div)
    if (allocated(g%s_hat)) deallocate(g%s_hat)
    if (allocated(g%s_back)) deallocate(g%s_back)
    if (allocated(g%s_lo)) deallocate(g%s_lo)
    if (allocated(g%s_hi)) deallocate(g%s_hi)
    g%nx = 0; g%ny = 0
  end subroutine grid_destroy

  pure subroutine grid_zero(g)
    type(mac_grid_t), intent(inout) :: g
    g%u = 0.0_sp; g%v = 0.0_sp; g%p = 0.0_sp; g%dye = 0.0_sp
    g%u_tmp = 0.0_sp; g%v_tmp = 0.0_sp; g%dye_tmp = 0.0_sp
    g%u_hat = 0.0_sp; g%u_lo = 0.0_sp; g%u_hi = 0.0_sp
    g%v_hat = 0.0_sp; g%v_lo = 0.0_sp; g%v_hi = 0.0_sp
    g%div = 0.0_sp; g%s_hat = 0.0_sp; g%s_back = 0.0_sp
    g%s_lo = 0.0_sp; g%s_hi = 0.0_sp
  end subroutine grid_zero

  !> Enforce normal velocity boundary conditions on walls, periodic faces, and
  !> any solid obstacle faces (mu = mask(i,j) * mask(nbr) == 0).
  pure subroutine apply_velocity_bc(u, v, mask, nx, ny, bc)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(inout) :: u(0:nx, 1:ny), v(1:nx, 0:ny)
    integer, intent(in) :: mask(1:nx, 1:ny)
    integer :: i, j

    if (bc == BC_WALL) then
      do j = 1, ny
        u(0, j) = 0.0_sp
        u(nx, j) = 0.0_sp
      end do
      do i = 1, nx
        v(i, 0) = 0.0_sp
        v(i, ny) = 0.0_sp
      end do
    else
      do j = 1, ny
        u(0, j) = u(nx, j)
      end do
      do i = 1, nx
        v(i, 0) = v(i, ny)
      end do
    end if

    ! Zero normal velocity on any face adjacent to a solid cell.
    do j = 1, ny
      do i = 1, nx - 1
        if (mask(i, j) == 0 .or. mask(i + 1, j) == 0) u(i, j) = 0.0_sp
      end do
    end do
    do j = 1, ny - 1
      do i = 1, nx
        if (mask(i, j) == 0 .or. mask(i, j + 1) == 0) v(i, j) = 0.0_sp
      end do
    end do
  end subroutine apply_velocity_bc

  !> Discrete MAC divergence: (D u)_{i,j} = (u_{i,j} - u_{i-1,j} + v_{i,j} - v_{i,j-1}) / h.
  pure subroutine compute_divergence(u, v, mask, div, nx, ny, h)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: u(0:nx, 1:ny), v(1:nx, 0:ny), h
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp), intent(out) :: div(1:nx, 1:ny)
    real(sp) :: inv_h
    integer :: i, j

    inv_h = 1.0_sp / h
    do concurrent (j = 1:ny, i = 1:nx)
      if (mask(i, j) == 1) then
        div(i, j) = ((u(i, j) - u(i - 1, j)) + (v(i, j) - v(i, j - 1))) * inv_h
      else
        div(i, j) = 0.0_sp
      end if
    end do
  end subroutine compute_divergence

  !> Velocity update: u <- u - dt * G p, with exact face weights mu.
  pure subroutine subtract_pressure_grad(u, v, p, mask, nx, ny, h, dt, bc)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(inout) :: u(0:nx, 1:ny), v(1:nx, 0:ny)
    real(sp), intent(in) :: p(1:nx, 1:ny), h, dt
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(sp) :: scale
    integer :: i, j

    scale = dt / h
    do concurrent (j = 1:ny, i = 1:nx - 1)
      if (mask(i, j) == 1 .and. mask(i + 1, j) == 1) then
        u(i, j) = u(i, j) - scale * (p(i + 1, j) - p(i, j))
      end if
    end do
    do concurrent (j = 1:ny - 1, i = 1:nx)
      if (mask(i, j) == 1 .and. mask(i, j + 1) == 1) then
        v(i, j) = v(i, j) - scale * (p(i, j + 1) - p(i, j))
      end if
    end do

    if (bc == BC_PERIODIC) then
      do j = 1, ny
        if (mask(nx, j) == 1 .and. mask(1, j) == 1) then
          u(nx, j) = u(nx, j) - scale * (p(1, j) - p(nx, j))
          u(0, j) = u(nx, j)
        end if
      end do
      do i = 1, nx
        if (mask(i, ny) == 1 .and. mask(i, 1) == 1) then
          v(i, ny) = v(i, ny) - scale * (p(i, 1) - p(i, ny))
          v(i, 0) = v(i, ny)
        end if
      end do
    else
      call apply_velocity_bc(u, v, mask, nx, ny, bc)
    end if
  end subroutine subtract_pressure_grad

  !> Maximum velocity magnitude across all faces.
  pure function max_velocity(u, v, nx, ny) result(umax)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: u(0:nx, 1:ny), v(1:nx, 0:ny)
    real(dp) :: umax
    integer :: i, j

    umax = 0.0_dp
    do j = 1, ny
      do i = 0, nx
        if (abs(real(u(i, j), dp)) > umax) umax = abs(real(u(i, j), dp))
      end do
    end do
    do j = 0, ny
      do i = 1, nx
        if (abs(real(v(i, j), dp)) > umax) umax = abs(real(v(i, j), dp))
      end do
    end do
  end function max_velocity

  !> Scale-free post-projection divergence: h * max|D u| / max(|u|, 1e-30).
  !> Note: h cancels algebraically in h * |(u_i - u_{i-1} + v_j - v_{j-1}) / h|.
  pure function scale_free_divergence(u, v, mask, nx, ny) result(d_sf)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: u(0:nx, 1:ny), v(1:nx, 0:ny)
    integer, intent(in) :: mask(1:nx, 1:ny)
    real(dp) :: d_sf, dmax, umax, d_ij
    integer :: i, j

    dmax = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        if (mask(i, j) == 1) then
          d_ij = abs((real(u(i, j), dp) - real(u(i - 1, j), dp)) + &
                     (real(v(i, j), dp) - real(v(i, j - 1), dp)))
          if (d_ij > dmax) dmax = d_ij
        end if
      end do
    end do
    umax = max_velocity(u, v, nx, ny)
    if (umax <= 1.0e-30_dp) then
      d_sf = dmax
    else
      d_sf = dmax / umax
    end if
  end function scale_free_divergence

  !> Discrete kinetic energy 0.5 * h^2 * sum_{faces} (u^2 + v^2) in dp.
  !> Zero heap allocations for all grids up to MAX_GRID_DIM (bit-exact pairwise order).
  pure function kinetic_energy_dp(u, v, nx, ny, h, bc) result(ke)
    integer, intent(in) :: nx, ny, bc
    real(sp), intent(in) :: u(0:nx, 1:ny), v(1:nx, 0:ny), h
    real(dp) :: ke, h2, su, sv
    real(dp) :: row_stack(MAX_GRID_DIM), col_stack(MAX_GRID_DIM)
    real(dp), allocatable :: row_buf(:), col_buf(:)
    integer :: i, j, iu_hi, jv_hi

    if (bc == BC_PERIODIC) then
      iu_hi = nx
      jv_hi = ny
    else
      iu_hi = nx - 1
      jv_hi = ny - 1
    end if

    if (nx <= MAX_GRID_DIM .and. ny <= MAX_GRID_DIM) then
      do j = 1, ny
        do i = 1, iu_hi
          row_stack(i) = real(u(i, j), dp) * real(u(i, j), dp)
        end do
        col_stack(j) = pairwise_sum_dp(row_stack(1:iu_hi), 1, iu_hi)
      end do
      su = pairwise_sum_dp(col_stack(1:ny), 1, ny)
      do j = 1, jv_hi
        do i = 1, nx
          row_stack(i) = real(v(i, j), dp) * real(v(i, j), dp)
        end do
        col_stack(j) = pairwise_sum_dp(row_stack(1:nx), 1, nx)
      end do
      sv = pairwise_sum_dp(col_stack(1:jv_hi), 1, jv_hi)
    else
      allocate(row_buf(nx), col_buf(ny))
      do j = 1, ny
        do i = 1, iu_hi
          row_buf(i) = real(u(i, j), dp) * real(u(i, j), dp)
        end do
        col_buf(j) = pairwise_sum_dp(row_buf, 1, iu_hi)
      end do
      su = pairwise_sum_dp(col_buf, 1, ny)
      do j = 1, jv_hi
        do i = 1, nx
          row_buf(i) = real(v(i, j), dp) * real(v(i, j), dp)
        end do
        col_buf(j) = pairwise_sum_dp(row_buf, 1, nx)
      end do
      sv = pairwise_sum_dp(col_buf, 1, jv_hi)
      deallocate(row_buf, col_buf)
    end if

    h2 = real(h, dp) * real(h, dp)
    ke = 0.5_dp * h2 * (su + sv)
  end function kinetic_energy_dp

  !> Discrete enstrophy 0.5 * h^2 * sum_{interior corners} omega^2 in dp.
  !> Zero heap allocations for all grids up to MAX_GRID_DIM (bit-exact pairwise order).
  pure function enstrophy_dp(u, v, nx, ny, h) result(ens)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: u(0:nx, 1:ny), v(1:nx, 0:ny), h
    real(dp) :: ens, inv_h, om, h2, s_ens
    real(dp) :: row_stack(MAX_GRID_DIM), col_stack(MAX_GRID_DIM)
    real(dp), allocatable :: row_buf(:), col_buf(:)
    integer :: i, j

    if (nx < 2 .or. ny < 2) then
      ens = 0.0_dp
      return
    end if
    inv_h = 1.0_dp / real(h, dp)
    if (nx - 1 <= MAX_GRID_DIM .and. ny - 1 <= MAX_GRID_DIM) then
      do j = 1, ny - 1
        do i = 1, nx - 1
          om = (real(v(i + 1, j), dp) - real(v(i, j), dp) - &
                (real(u(i, j + 1), dp) - real(u(i, j), dp))) * inv_h
          row_stack(i) = om * om
        end do
        col_stack(j) = pairwise_sum_dp(row_stack(1:nx - 1), 1, nx - 1)
      end do
      s_ens = pairwise_sum_dp(col_stack(1:ny - 1), 1, ny - 1)
    else
      allocate(row_buf(nx - 1), col_buf(ny - 1))
      do j = 1, ny - 1
        do i = 1, nx - 1
          om = (real(v(i + 1, j), dp) - real(v(i, j), dp) - &
                (real(u(i, j + 1), dp) - real(u(i, j), dp))) * inv_h
          row_buf(i) = om * om
        end do
        col_buf(j) = pairwise_sum_dp(row_buf, 1, nx - 1)
      end do
      s_ens = pairwise_sum_dp(col_buf, 1, ny - 1)
      deallocate(row_buf, col_buf)
    end if
    h2 = real(h, dp) * real(h, dp)
    ens = 0.5_dp * h2 * s_ens
  end function enstrophy_dp

end module swirltran_grid
