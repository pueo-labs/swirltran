!> Standard Fortran 2018 random source and order-independent noise (Kernel K1).
!>
!> Implements xoshiro128** (Blackman and Vigna, 2018, public domain) holding
!> 32-bit unsigned words in integer(i64) masked to [0, 2**32) so signed
!> overflow never occurs, plus a stateless murmur3-finalizer counter hash for
!> do concurrent and per-cell noise. See docs/math/display.md section 1.
module swirltran_rng
  use swirltran_kinds, only: sp, dp, i64
  implicit none
  private

  public :: rng_t, M32
  public :: rotl32, mul32, fmix32
  public :: rng_seed, rng_set_state, rng_next_u32, rng_jump
  public :: rng_uniform32, rng_uniform64
  public :: counter_hash_u32, counter_noise_f32, swirl_demo_field

  ! 2**32 - 1 (0xffffffff)
  integer(i64), parameter :: M32         = 4294967295_i64
  integer(i64), parameter :: MASK16      = 65535_i64
  integer(i64), parameter :: WEYL_STEP   = 2654435769_i64  ! 0x9e3779b9
  integer(i64), parameter :: FMIX_C1     = 2246822507_i64  ! 0x85ebca6b
  integer(i64), parameter :: FMIX_C2     = 3266489909_i64  ! 0xc2b2ae35
  integer(i64), parameter :: JUMP_WORD(4) = [ &
       2271477771_i64, & ! 0x8764000b
       4114797267_i64, & ! 0xf542d2d3
       1872770499_i64, & ! 0x6fa035c3
       2012404571_i64  & ! 0x77f2db5b
       ]

  type :: rng_t
    integer(i64) :: s(4) = [1_i64, 2_i64, 3_i64, 4_i64]
  end type rng_t

contains

  !> 32-bit left rotation on x in [0, 2**32).
  pure elemental function rotl32(x, k) result(r)
    integer(i64), intent(in) :: x
    integer, intent(in) :: k
    integer(i64) :: r
    r = iand(ior(shiftl(x, k), shiftr(x, 32 - k)), M32)
  end function rotl32

  !> Exact (a * b) mod 2**32 for a, b in [0, 2**32) without int64 overflow.
  pure elemental function mul32(a, b) result(r)
    integer(i64), intent(in) :: a, b
    integer(i64) :: r, blo, bhi
    blo = iand(b, MASK16)
    bhi = shiftr(b, 16)
    r = iand(a * blo + shiftl(iand(a * bhi, MASK16), 16), M32)
  end function mul32

  !> Murmur3 32-bit avalanche finalizer on h0 in [0, 2**32).
  pure elemental function fmix32(h0) result(h)
    integer(i64), intent(in) :: h0
    integer(i64) :: h
    h = iand(h0, M32)
    h = ieor(h, shiftr(h, 16))
    h = mul32(h, FMIX_C1)
    h = ieor(h, shiftr(h, 13))
    h = mul32(h, FMIX_C2)
    h = ieor(h, shiftr(h, 16))
  end function fmix32

  !> Initialize xoshiro128** state from a 64-bit seed via Weyl + fmix32.
  !> Folds the upper 32 bits when non-zero so 32-bit reference vectors remain exact.
  pure subroutine rng_seed(g, seed_val)
    type(rng_t), intent(out) :: g
    integer(i64), intent(in) :: seed_val
    integer(i64) :: w, hi
    integer :: i

    w = iand(seed_val, M32)
    hi = iand(shiftr(seed_val, 32), M32)
    if (hi /= 0_i64) w = ieor(w, fmix32(iand(hi + WEYL_STEP, M32)))
    do i = 1, 4
      w = iand(w + WEYL_STEP, M32)
      g%s(i) = fmix32(w)
    end do
    if (all(g%s == 0_i64)) g%s(1) = 1_i64
  end subroutine rng_seed

  !> Set raw 32-bit state words directly (for exact reference vector tests).
  pure subroutine rng_set_state(g, s0, s1, s2, s3)
    type(rng_t), intent(out) :: g
    integer(i64), intent(in) :: s0, s1, s2, s3
    g%s(1) = iand(s0, M32)
    g%s(2) = iand(s1, M32)
    g%s(3) = iand(s2, M32)
    g%s(4) = iand(s3, M32)
    if (all(g%s == 0_i64)) g%s(1) = 1_i64
  end subroutine rng_set_state

  !> Advance xoshiro128** by one step and return a 32-bit word in [0, 2**32).
  pure subroutine rng_next_u32(g, res)
    type(rng_t), intent(inout) :: g
    integer(i64), intent(out) :: res
    integer(i64) :: t

    res = iand(rotl32(iand(g%s(2) * 5_i64, M32), 7) * 9_i64, M32)
    t = iand(shiftl(g%s(2), 9), M32)
    g%s(3) = ieor(g%s(3), g%s(1))
    g%s(4) = ieor(g%s(4), g%s(2))
    g%s(2) = ieor(g%s(2), g%s(3))
    g%s(1) = ieor(g%s(1), g%s(4))
    g%s(3) = ieor(g%s(3), t)
    g%s(4) = rotl32(g%s(4), 11)
  end subroutine rng_next_u32

  !> Advance xoshiro128** by 2**64 steps (non-overlapping per-image streams).
  pure subroutine rng_jump(g)
    type(rng_t), intent(inout) :: g
    integer(i64) :: acc(4), dummy
    integer :: i, b

    acc = 0_i64
    do i = 1, 4
      do b = 0, 31
        if (btest(JUMP_WORD(i), b)) acc = ieor(acc, g%s)
        call rng_next_u32(g, dummy)
      end do
    end do
    g%s = acc
  end subroutine rng_jump

  !> Exact 24-bit uniform draw in [0, 1) as real(sp).
  pure subroutine rng_uniform32(g, u)
    type(rng_t), intent(inout) :: g
    real(sp), intent(out) :: u
    integer(i64) :: w
    real(sp), parameter :: INV_2_24 = 1.0_sp / 16777216.0_sp

    call rng_next_u32(g, w)
    u = real(shiftr(w, 8), sp) * INV_2_24
  end subroutine rng_uniform32

  !> Exact 53-bit uniform draw in [0, 1) as real(dp).
  pure subroutine rng_uniform64(g, u)
    type(rng_t), intent(inout) :: g
    real(dp), intent(out) :: u
    integer(i64) :: w1, w2, a, b
    real(dp), parameter :: INV_2_53 = 1.0_dp / 9007199254740992.0_dp

    call rng_next_u32(g, w1)
    call rng_next_u32(g, w2)
    a = shiftr(w1, 5)
    b = shiftr(w2, 6)
    u = real(a * 67108864_i64 + b, dp) * INV_2_53
  end subroutine rng_uniform64

  !> Order-independent stateless 32-bit counter hash for (seed, i, j, step).
  !> Uses all 64 bits of seed_val (upper word folded when non-zero).
  pure elemental function counter_hash_u32(seed_val, i, j, step) result(h)
    integer(i64), intent(in) :: seed_val
    integer, intent(in) :: i, j, step
    integer(i64) :: h, w, hi

    w = iand(seed_val, M32)
    hi = iand(shiftr(seed_val, 32), M32)
    if (hi /= 0_i64) w = ieor(w, fmix32(iand(hi + WEYL_STEP, M32)))
    h = fmix32(w)
    h = fmix32(ieor(h, mul32(iand(int(i, i64), M32), WEYL_STEP)))
    h = fmix32(ieor(h, mul32(iand(int(j, i64), M32), FMIX_C1)))
    h = fmix32(ieor(h, mul32(iand(int(step, i64), M32), FMIX_C2)))
  end function counter_hash_u32

  !> Order-independent uniform float in [0, 1) safe inside do concurrent.
  pure elemental function counter_noise_f32(seed_val, i, j, step) result(u)
    integer(i64), intent(in) :: seed_val
    integer, intent(in) :: i, j, step
    real(sp) :: u
    real(sp), parameter :: INV_2_24 = 1.0_sp / 16777216.0_sp

    u = real(shiftr(counter_hash_u32(seed_val, i, j, step), 8), sp) * INV_2_24
  end function counter_noise_f32

  !> Smooth animated swirling phosphor test field with fine grain for Wave 1
  !> visual and typical-content byte-budget testing (no physics yet).
  !> Damps the warped atan2 branch point cleanly via the warped radius w2.
  pure subroutine swirl_demo_field(field, nx, ny, step, seed_val)
    integer, intent(in) :: nx, ny, step
    real(sp), intent(out) :: field(nx, ny)
    integer(i64), intent(in) :: seed_val
    real(sp), parameter :: PI = 3.14159265_sp
    real(sp) :: t, x, y, dx, dy, r2, wx, wy, w2, ang, spiral, filaments
    real(sp) :: plume, env, grain, val
    integer :: i, j

    t = real(step, sp) * 0.035_sp
    do concurrent (j = 1:ny, i = 1:nx) &
         local(x, y, dx, dy, r2, wx, wy, w2, ang, spiral, filaments, plume, env, grain, val)
      x = (real(i, sp) - 0.5_sp) / real(nx, sp)
      y = (real(j, sp) - 0.5_sp) / real(ny, sp)

      ! Centered aspect-corrected coordinates around drifting plume core.
      dx = (x - (0.50_sp + 0.10_sp * sin(0.55_sp * t))) * 1.65_sp
      dy = (y - (0.52_sp - 0.06_sp * cos(0.42_sp * t)))
      r2 = dx * dx + dy * dy

      ! Smooth domain-warped curl coordinates.
      wx = dx + 0.22_sp * sin(2.6_sp * PI * y - 0.9_sp * t) * exp(-1.2_sp * r2)
      wy = dy + 0.22_sp * cos(2.2_sp * PI * x + 0.8_sp * t) * exp(-1.2_sp * r2)
      w2 = wx * wx + wy * wy

      ! Envelope vanishes at the warped branch point (wx, wy) = (0, 0).
      env = w2 / (w2 + 0.045_sp)
      if (w2 > 0.0_sp) then
        ang = atan2(wy, wx)
      else
        ang = 0.0_sp
      end if
      spiral = 0.5_sp + 0.5_sp * sin(2.0_sp * ang + 7.5_sp * sqrt(w2 + 0.01_sp) - 1.5_sp * t)
      filaments = 0.5_sp + 0.5_sp * cos(3.2_sp * PI * wx - 2.4_sp * PI * wy + 1.1_sp * t)

      plume = exp(-2.4_sp * r2) * (0.48_sp + 0.34_sp * env * spiral + 0.18_sp * filaments)
      ! Subtle static phosphor faceplate grain.
      grain = (counter_noise_f32(seed_val, i, j, 0) - 0.5_sp) * 0.012_sp

      val = 0.88_sp * plume + 0.14_sp * filaments * exp(-1.4_sp * r2) + grain
      field(i, j) = max(0.0_sp, min(1.0_sp, val))
    end do
  end subroutine swirl_demo_field

end module swirltran_rng
