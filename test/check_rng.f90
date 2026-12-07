!> Unit and statistical oracles for swirltran_rng (Kernel K1).
!>
!> Verifies all 16 reference vectors from docs/math/checks/README.md bit for
!> bit, top-byte chi-square uniformity, uniform64 moments, counter-hash
!> avalanche, and do concurrent vs serial order independence.
program check_rng
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_rng, only: rng_t, rng_seed, rng_set_state, rng_next_u32, &
       rng_jump, rng_uniform64, counter_hash_u32, counter_noise_f32, swirl_demo_field
  implicit none

  integer :: failures, i, j, bit_in, bit_out
  type(rng_t) :: g, g_hi
  integer(i64) :: v, v_hi, h0, h1, diff
  real(sp) :: f_swirl(160, 96), max_jump
  integer :: dim_sel
  integer(i64), parameter :: RAW_REF(6) = [ &
       2576881682_i64, & ! 99981812
       1717987682_i64, & ! 66666962
       3549451600_i64, & ! D3905550
        815578703_i64, & ! 309CBE4F
        110697649_i64, & ! 06991CB1
       1324588845_i64  & ! 4EF39F2D
       ]
  integer(i64), parameter :: JUMP_REF(3) = [ &
        150124346_i64, & ! 08F2B73A
        989157944_i64, & ! 3AF55A38
       1621073159_i64  & ! 609F9D07
       ]
  integer(i64), parameter :: SEED42_STATE(4) = [ &
        939911724_i64, & ! 3805EA2C
       3948730756_i64, & ! EB5CD984
        321366731_i64, & ! 1327AACB
       3317318717_i64  & ! C5BA443D
       ]
  integer(i64), parameter :: SEED42_REF(3) = [ &
       2837322924_i64, & ! A91E1CAC
        544945897_i64, & ! 207B36E9
        479756282_i64  & ! 1C987FFA
       ]
  integer(i64) :: cnt(0:255)
  integer, parameter :: N_STAT = 1000000
  real(dp) :: chi2, expected_bin, u, s1, s2, mean_u, var_u, p_flip
  integer :: flip_cnt(0:31), k
  integer, parameter :: N_AVAL = 65536
  real(sp) :: a_serial(32, 24), a_conc(32, 24)

  failures = 0

  ! 1. Exact 16 reference vectors (docs/math/checks/README.md).
  call rng_set_state(g, 305419896_i64, 2596069104_i64, 267242409_i64, 2271560481_i64)
  do i = 1, 6
    call rng_next_u32(g, v)
    call expect(v == RAW_REF(i), 'xoshiro128** raw vector match')
  end do

  call rng_jump(g)
  do i = 1, 3
    call rng_next_u32(g, v)
    call expect(v == JUMP_REF(i), 'xoshiro128** jump vector match')
  end do

  call rng_seed(g, 42_i64)
  do i = 1, 4
    call expect(g%s(i) == SEED42_STATE(i), 'seed 42 state word match')
  end do
  do i = 1, 3
    call rng_next_u32(g, v)
    call expect(v == SEED42_REF(i), 'seed 42 draw match')
  end do

  ! 1b. High 32 bits of 64-bit seeds produce distinct streams and counter hashes (#21).
  call rng_seed(g, 42_i64)
  call rng_seed(g_hi, 42_i64 + shiftl(1_i64, 32))
  call rng_next_u32(g, v)
  call rng_next_u32(g_hi, v_hi)
  call expect(v /= v_hi, 'rng_seed distinguishes seed and seed + 2**32')
  call expect(counter_hash_u32(42_i64, 7, 13, 3) /= &
       counter_hash_u32(42_i64 + shiftl(1_i64, 32), 7, 13, 3), &
       'counter_hash_u32 distinguishes seed and seed + 2**32')

  ! 2. Uniformity: top-byte chi-square over 1e6 draws within 255 +/- 3*sqrt(510).
  call rng_seed(g, 7_i64)
  cnt = 0_i64
  do i = 1, N_STAT
    call rng_next_u32(g, v)
    cnt(shiftr(v, 24)) = cnt(shiftr(v, 24)) + 1_i64
  end do
  expected_bin = real(N_STAT, dp) / 256.0_dp
  chi2 = 0.0_dp
  do i = 0, 255
    chi2 = chi2 + (real(cnt(i), dp) - expected_bin)**2 / expected_bin
  end do
  call expect(abs(chi2 - 255.0_dp) <= 3.0_dp * sqrt(510.0_dp), &
       'top-byte chi2 within 3 sigma')

  ! 3. uniform64 mean and variance over 1e6 draws.
  call rng_seed(g, 7_i64)
  s1 = 0.0_dp; s2 = 0.0_dp
  do i = 1, N_STAT
    call rng_uniform64(g, u)
    s1 = s1 + u
    s2 = s2 + u * u
  end do
  mean_u = s1 / real(N_STAT, dp)
  var_u = s2 / real(N_STAT, dp) - mean_u * mean_u
  call expect(abs(mean_u - 0.5_dp) < 0.002_dp, 'uniform64 mean near 0.5')
  call expect(abs(var_u - 1.0_dp / 12.0_dp) < 0.002_dp, 'uniform64 var near 1/12')

  ! 4. Counter-hash avalanche across seed (64-bit), i, j, and step (#21).
  do dim_sel = 1, 4
    flip_cnt = 0
    bit_in = 0
    do k = 1, N_AVAL
      h0 = counter_hash_u32(12345_i64, k, k * 3 + 7, k / 16)
      select case (dim_sel)
      case (1)
        h1 = counter_hash_u32(ieor(12345_i64, shiftl(1_i64, bit_in)), k, k * 3 + 7, k / 16)
        bit_in = mod(bit_in + 1, 63)
      case (2)
        h1 = counter_hash_u32(12345_i64, ieor(k, shiftl(1, bit_in)), k * 3 + 7, k / 16)
        bit_in = mod(bit_in + 1, 30)
      case (3)
        h1 = counter_hash_u32(12345_i64, k, ieor(k * 3 + 7, shiftl(1, bit_in)), k / 16)
        bit_in = mod(bit_in + 1, 30)
      case default
        h1 = counter_hash_u32(12345_i64, k, k * 3 + 7, ieor(k / 16, shiftl(1, bit_in)))
        bit_in = mod(bit_in + 1, 30)
      end select
      diff = ieor(h0, h1)
      do bit_out = 0, 31
        if (btest(diff, bit_out)) flip_cnt(bit_out) = flip_cnt(bit_out) + 1
      end do
    end do
    do bit_out = 0, 31
      p_flip = real(flip_cnt(bit_out), dp) / real(N_AVAL, dp)
      call expect(abs(p_flip - 0.5_dp) <= 0.02_dp, 'counter-hash avalanche within 0.5 +/- 0.02')
    end do
  end do

  ! 5. Order independence: do concurrent matches serial loop bit for bit.
  do j = 1, 24
    do i = 1, 32
      a_serial(i, j) = counter_noise_f32(99_i64, i, j, 7)
    end do
  end do
  do concurrent (j = 1:24, i = 1:32)
    a_conc(i, j) = counter_noise_f32(99_i64, i, j, 7)
  end do
  call expect(all(a_serial == a_conc), 'do concurrent counter noise matches serial exactly')

  ! 6. swirl_demo_field smoothness across warped atan2 branch point (#22).
  ! Before fixing env to use warped w2, the branch point jumped ~33.6/255 (0.132);
  ! with warped w2, every pixel jump across the entire grid stays < 0.085 (~21 levels)
  ! and well below the old 0.12 seam.
  call swirl_demo_field(f_swirl, 160, 96, 60, 42_i64)
  max_jump = 0.0_sp
  do j = 1, 95
    do i = 1, 159
      max_jump = max(max_jump, abs(f_swirl(i + 1, j) - f_swirl(i, j)), &
           abs(f_swirl(i, j + 1) - f_swirl(i, j)))
    end do
  end do
  call expect(max_jump < 0.085_sp, 'swirl_demo_field has no sharp atan2 seam (max jump < 0.085)')

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_rng: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a,f6.2,a)') 'check_rng: all passed (chi2=', chi2, ')'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_rng
