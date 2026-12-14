!> Deterministic fixed-tree pairwise reductions, norms, and bit checksums.
!>
!> Global diagnostics accumulate in dp (real64) using recursive pairwise
!> summation so error grows as O(eps * log2(n)) instead of O(n * eps) and
!> evaluation order is fixed across optimization levels. Checksums hash raw
!> IEEE bit patterns via transfer + 32-bit unsigned multiply in int64.
!> See docs/math/benchmark.md section 3.
module swirltran_reduce
  use swirltran_kinds, only: sp, dp, i32, i64
  use swirltran_rng, only: M32, mul32
  implicit none
  private

  public :: pairwise_sum_dp, pairwise_sum_sp
  public :: pairwise_sum2d_dp, pairwise_sum2d_sp
  public :: l2_norm_sp, linf_norm_sp
  public :: bit_checksum_sp, bit_checksum_dp

  integer, parameter :: LEAF_SIZE = 32
  integer(i64), parameter :: FNV_OFFSET = 2166136261_i64  ! 0x811c9dc5
  integer(i64), parameter :: FNV_PRIME  = 16777619_i64    ! 0x01000193

contains

  !> Fixed-tree pairwise sum of a 1D dp array.
  pure recursive function pairwise_sum_dp(a, lo, hi) result(s)
    real(dp), intent(in) :: a(:)
    integer, intent(in) :: lo, hi
    real(dp) :: s
    integer :: mid, i

    if (hi < lo) then
      s = 0.0_dp
    else if (hi - lo + 1 <= LEAF_SIZE) then
      s = 0.0_dp
      do i = lo, hi
        s = s + a(i)
      end do
    else
      mid = lo + (hi - lo) / 2
      s = pairwise_sum_dp(a, lo, mid) + pairwise_sum_dp(a, mid + 1, hi)
    end if
  end function pairwise_sum_dp

  !> Fixed-tree pairwise sum of a 1D sp array, accumulated in dp.
  pure recursive function pairwise_sum_sp(a, lo, hi) result(s)
    real(sp), intent(in) :: a(:)
    integer, intent(in) :: lo, hi
    real(dp) :: s
    integer :: mid, i

    if (hi < lo) then
      s = 0.0_dp
    else if (hi - lo + 1 <= LEAF_SIZE) then
      s = 0.0_dp
      do i = lo, hi
        s = s + real(a(i), dp)
      end do
    else
      mid = lo + (hi - lo) / 2
      s = pairwise_sum_sp(a, lo, mid) + pairwise_sum_sp(a, mid + 1, hi)
    end if
  end function pairwise_sum_sp

  !> Fixed-tree pairwise sum of a 2D dp array (column-major, zero heap alloc for ny <= 4096).
  pure function pairwise_sum2d_dp(a) result(s)
    real(dp), intent(in) :: a(:, :)
    real(dp) :: s
    real(dp) :: col_stack(4096)
    real(dp), allocatable :: col_sums(:)
    integer :: j, ny, nx

    nx = size(a, 1)
    ny = size(a, 2)
    if (nx == 0 .or. ny == 0) then
      s = 0.0_dp
      return
    end if
    if (ny <= 4096) then
      do j = 1, ny
        col_stack(j) = pairwise_sum_dp(a(:, j), 1, nx)
      end do
      s = pairwise_sum_dp(col_stack(1:ny), 1, ny)
    else
      allocate(col_sums(ny))
      do j = 1, ny
        col_sums(j) = pairwise_sum_dp(a(:, j), 1, nx)
      end do
      s = pairwise_sum_dp(col_sums, 1, ny)
      deallocate(col_sums)
    end if
  end function pairwise_sum2d_dp

  !> Fixed-tree pairwise sum of a 2D sp array, accumulated in dp (zero heap alloc for ny <= 4096).
  pure function pairwise_sum2d_sp(a) result(s)
    real(sp), intent(in) :: a(:, :)
    real(dp) :: s
    real(dp) :: col_stack(4096)
    real(dp), allocatable :: col_sums(:)
    integer :: j, ny, nx

    nx = size(a, 1)
    ny = size(a, 2)
    if (nx == 0 .or. ny == 0) then
      s = 0.0_dp
      return
    end if
    if (ny <= 4096) then
      do j = 1, ny
        col_stack(j) = pairwise_sum_sp(a(:, j), 1, nx)
      end do
      s = pairwise_sum_dp(col_stack(1:ny), 1, ny)
    else
      allocate(col_sums(ny))
      do j = 1, ny
        col_sums(j) = pairwise_sum_sp(a(:, j), 1, nx)
      end do
      s = pairwise_sum_dp(col_sums, 1, ny)
      deallocate(col_sums)
    end if
  end function pairwise_sum2d_sp

  !> Discrete l2 norm of a 2D sp array, accumulated in dp (zero heap alloc for ny <= 4096).
  pure function l2_norm_sp(a) result(v)
    real(sp), intent(in) :: a(:, :)
    real(dp) :: v
    real(dp) :: col_stack(4096)
    real(dp), allocatable :: col_sq(:)
    integer :: i, j, nx, ny
    real(dp) :: acc

    nx = size(a, 1)
    ny = size(a, 2)
    if (nx == 0 .or. ny == 0) then
      v = 0.0_dp
      return
    end if
    if (ny <= 4096) then
      do j = 1, ny
        acc = 0.0_dp
        do i = 1, nx
          acc = acc + real(a(i, j), dp) * real(a(i, j), dp)
        end do
        col_stack(j) = acc
      end do
      v = sqrt(pairwise_sum_dp(col_stack(1:ny), 1, ny))
    else
      allocate(col_sq(ny))
      do j = 1, ny
        acc = 0.0_dp
        do i = 1, nx
          acc = acc + real(a(i, j), dp) * real(a(i, j), dp)
        end do
        col_sq(j) = acc
      end do
      v = sqrt(pairwise_sum_dp(col_sq, 1, ny))
      deallocate(col_sq)
    end if
  end function l2_norm_sp

  !> Discrete max norm of a 2D sp array, returned in dp.
  pure function linf_norm_sp(a) result(v)
    real(sp), intent(in) :: a(:, :)
    real(dp) :: v
    integer :: i, j

    v = 0.0_dp
    do j = 1, size(a, 2)
      do i = 1, size(a, 1)
        if (abs(real(a(i, j), dp)) > v) v = abs(real(a(i, j), dp))
      end do
    end do
  end function linf_norm_sp

  !> Deterministic 32-bit FNV-1a-style hash over raw IEEE bit patterns of sp.
  pure function bit_checksum_sp(a, seed_hash) result(h)
    real(sp), intent(in) :: a(:, :)
    integer(i64), intent(in), optional :: seed_hash
    integer(i64) :: h, w
    integer(i32) :: bits
    integer :: i, j

    if (present(seed_hash)) then
      h = iand(seed_hash, M32)
    else
      h = FNV_OFFSET
    end if
    do j = 1, size(a, 2)
      do i = 1, size(a, 1)
        ! Canonicalize -0.0 to +0.0 so signed zero never perturbs bit hashes.
        if (a(i, j) == 0.0_sp) then
          bits = transfer(0.0_sp, 0_i32)
        else
          bits = transfer(a(i, j), 0_i32)
        end if
        w = iand(int(bits, i64), M32)
        h = mul32(ieor(h, iand(w, 255_i64)), FNV_PRIME)
        h = mul32(ieor(h, iand(shiftr(w, 8), 255_i64)), FNV_PRIME)
        h = mul32(ieor(h, iand(shiftr(w, 16), 255_i64)), FNV_PRIME)
        h = mul32(ieor(h, iand(shiftr(w, 24), 255_i64)), FNV_PRIME)
      end do
    end do
  end function bit_checksum_sp

  !> Deterministic 32-bit FNV-1a-style hash over raw IEEE bit patterns of dp.
  pure function bit_checksum_dp(a, seed_hash) result(h)
    real(dp), intent(in) :: a(:, :)
    integer(i64), intent(in), optional :: seed_hash
    integer(i64) :: h, w, raw64
    integer :: i, j, b

    if (present(seed_hash)) then
      h = iand(seed_hash, M32)
    else
      h = FNV_OFFSET
    end if
    do j = 1, size(a, 2)
      do i = 1, size(a, 1)
        if (a(i, j) == 0.0_dp) then
          raw64 = transfer(0.0_dp, 0_i64)
        else
          raw64 = transfer(a(i, j), 0_i64)
        end if
        do b = 0, 56, 8
          w = iand(shiftr(raw64, b), 255_i64)
          h = mul32(ieor(h, w), FNV_PRIME)
        end do
      end do
    end do
  end function bit_checksum_dp

end module swirltran_reduce
