module rng32
  use, intrinsic :: iso_fortran_env, only: int64, int32, real32, real64
  implicit none
  integer(int64), parameter :: m32 = 4294967295_int64   ! 2**32 - 1
  type :: rng_t
     integer(int64) :: s(4) = [1_int64, 2_int64, 3_int64, 4_int64]
  end type
contains
  pure elemental function rotl32(x, k) result(r)
    integer(int64), intent(in) :: x      ! 0 <= x < 2**32
    integer, intent(in) :: k
    integer(int64) :: r
    r = iand(ior(shiftl(x, k), shiftr(x, 32 - k)), m32)
  end function
  pure function mul32(a, b) result(r)       ! (a*b) mod 2**32, a,b in [0,2**32): no int64 overflow
    integer(int64), intent(in) :: a, b
    integer(int64) :: r, blo, bhi
    blo = iand(b, 65535_int64); bhi = shiftr(b, 16)
    r = iand(a*blo + shiftl(iand(a*bhi, 65535_int64), 16), m32)
  end function
  function next_u32(g) result(res)
    type(rng_t), intent(inout) :: g
    integer(int64) :: res, t
    res = iand(rotl32(iand(g%s(2)*5_int64, m32), 7)*9_int64, m32)
    t = iand(shiftl(g%s(2), 9), m32)
    g%s(3) = ieor(g%s(3), g%s(1))
    g%s(4) = ieor(g%s(4), g%s(2))
    g%s(2) = ieor(g%s(2), g%s(3))
    g%s(1) = ieor(g%s(1), g%s(4))
    g%s(3) = ieor(g%s(3), t)
    g%s(4) = rotl32(g%s(4), 11)
  end function
  subroutine jump(g)
    type(rng_t), intent(inout) :: g
    integer(int64), parameter :: jmp(4) = [int(z'8764000b', int64), int(z'f542d2d3', int64), &
                                           int(z'6fa035c3', int64), int(z'77f2db5b', int64)]
    integer(int64) :: acc(4), dummy
    integer :: i, b
    acc = 0
    do i = 1, 4
      do b = 0, 31
        if (btest(jmp(i), b)) acc = ieor(acc, g%s)
        dummy = next_u32(g)
      end do
    end do
    g%s = acc
  end subroutine
  pure function fmix32(h0) result(h)
    integer(int64), intent(in) :: h0
    integer(int64) :: h
    h = h0
    h = ieor(h, shiftr(h, 16)); h = mul32(h, int(z'85ebca6b', int64))
    h = ieor(h, shiftr(h, 13)); h = mul32(h, int(z'c2b2ae35', int64))
    h = ieor(h, shiftr(h, 16))
  end function
  subroutine seed(g, k)       ! Weyl sequence + murmur3 finalizer
    type(rng_t), intent(out) :: g
    integer(int64), intent(in) :: k
    integer(int64) :: w
    integer :: i
    w = iand(k, m32)
    do i = 1, 4
      w = iand(w + int(z'9e3779b9', int64), m32)
      g%s(i) = fmix32(w)
    end do
    if (all(g%s == 0)) g%s(1) = 1
  end subroutine
  function uniform32(g) result(u)   ! [0,1), 24 bits, exact in real32
    type(rng_t), intent(inout) :: g
    real(real32) :: u
    u = real(shiftr(next_u32(g), 8), real32) * 2.0_real32**(-24)
  end function
  function uniform64(g) result(u)   ! [0,1), 53 bits
    type(rng_t), intent(inout) :: g
    real(real64) :: u
    integer(int64) :: a, b
    a = shiftr(next_u32(g), 5); b = shiftr(next_u32(g), 6)
    u = real(a*67108864_int64 + b, real64) * 2.0_real64**(-53)
  end function
end module
program t
  use rng32
  implicit none
  type(rng_t) :: g
  integer :: i
  integer(int64) :: v
  real(real64) :: s, s2, mean
  integer(int64) :: cnt(0:255)
  integer(int64) :: n
  g%s = [int(z'12345678',int64), int(z'9abcdef0',int64), int(z'0fedcba9',int64), int(z'87654321',int64)]
  print '(a)', 'RAW'
  do i = 1, 6; v = next_u32(g); print '(z8.8)', v; end do
  print '(a)', 'JUMP'
  call jump(g)
  do i = 1, 3; v = next_u32(g); print '(z8.8)', v; end do
  print '(a)', 'SEED'
  call seed(g, 42_int64)
  print '(4z9.8)', g%s
  do i = 1, 3; v = next_u32(g); print '(z8.8)', v; end do
  ! statistics
  call seed(g, 7_int64); cnt = 0; n = 1000000_int64; s = 0; s2 = 0
  do i = 1, int(n)
    v = next_u32(g); cnt(shiftr(v, 24)) = cnt(shiftr(v, 24)) + 1
  end do
  s = 0
  do i = 0, 255; s = s + (real(cnt(i),real64) - real(n,real64)/256)**2/(real(n,real64)/256); end do
  print '(a,f9.2,a)', 'chi2 (255 dof, expect ~255 +-23): ', s, ''
  call seed(g, 7_int64); s = 0; s2 = 0
  do i = 1, 1000000; mean = uniform64(g); s = s + mean; s2 = s2 + mean*mean; end do
  print '(a,2f10.6)', 'mean var (expect 0.5, 0.083333): ', s/1e6, s2/1e6 - (s/1e6)**2
end program
