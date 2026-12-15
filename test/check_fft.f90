!> Wave 31 verification suite for pure-Fortran 5-smooth mixed-radix FFT,
!> Makhoul O(N log N) DCT-II, and 2D power spectrum (swirltran_fft).
program check_fft
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_fft, only: FFT_MAX_STAGES, fft_plan_t, fft_is_5smooth, fft_plan_init, fft_plan_destroy, &
       fft_exec_1d, fft_dct2_1d, fft_dst1_1d, fft_c2c_2d, fft_rfft_2d_power, &
       fft_bench_plan_sp, fft_bench_2d_sp
  implicit none

  real(dp), parameter :: PI_DP = 3.1415926535897932384626433832795_dp
  real(dp), parameter :: TWO_PI_DP = 6.2831853071795864769252867665590_dp
  integer :: failures

  failures = 0
  call test_5smooth_predicates()
  call test_1d_fft_against_dft_oracle()
  call test_dct2_against_matrix_oracle()
  call test_dst1_against_matrix_oracle()
  call test_2d_power_and_parseval()
  call test_bench_2d_sp_parity()

  if (failures == 0) then
    write(output_unit, '(a)') 'check_fft: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_fft: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine test_5smooth_predicates()
    integer, parameter :: GOOD(14) = [1, 2, 12, 15, 48, 60, 80, 96, 160, 240, 720, 1080, 1920, 3840]
    integer, parameter :: BAD(7)   = [0, -8, 7, 14, 22, 31, 49]
    integer :: k
    type(fft_plan_t) :: pl
    type(status_t) :: st

    do k = 1, size(GOOD)
      call expect(fft_is_5smooth(GOOD(k)), 'standard 5-smooth resolution accepted')
    end do
    do k = 1, size(BAD)
      call expect(.not. fft_is_5smooth(BAD(k)), 'non-5-smooth size rejected')
    end do
    call fft_plan_init(pl, 31, st)
    call expect(.not. status_is_ok(st), 'fft_plan_init rejects prime N=31')
  end subroutine test_5smooth_predicates

  subroutine test_1d_fft_against_dft_oracle()
    integer, parameter :: SIZES(8) = [12, 15, 48, 60, 80, 96, 160, 240]
    type(fft_plan_t) :: pl
    type(status_t) :: st
    complex(dp), allocatable :: x0(:), x(:), w(:), dft(:)
    integer :: s, n, i, k
    real(dp) :: ang, err_fwd, err_rt

    do s = 1, size(SIZES)
      n = SIZES(s)
      call fft_plan_init(pl, n, st)
      call expect(status_is_ok(st), 'fft_plan_init ok for 5-smooth size')
      allocate(x0(n), x(n), w(n), dft(n))
      do i = 1, n
        x0(i) = cmplx(sin(real(i, dp) * 0.37_dp) + 0.5_dp * cos(real(i, dp) * 1.13_dp), &
                      cos(real(i, dp) * 0.29_dp) - 0.3_dp * sin(real(i, dp) * 0.71_dp), kind=dp)
      end do
      x = x0
      call fft_exec_1d(pl, x, w, inverse=.false.)

      ! Direct O(N^2) DFT oracle.
      do k = 0, n - 1
        dft(k + 1) = (0.0_dp, 0.0_dp)
        do i = 0, n - 1
          ang = TWO_PI_DP * real(k * i, dp) / real(n, dp)
          dft(k + 1) = dft(k + 1) + x0(i + 1) * cmplx(cos(ang), -sin(ang), kind=dp)
        end do
      end do
      err_fwd = maxval(abs(x - dft)) / max(1.0_dp, maxval(abs(dft)))
      call expect(err_fwd < 1.0e-12_dp, 'Stockham 5-smooth FFT matches naive DFT to <1e-12')

      call fft_exec_1d(pl, x, w, inverse=.true.)
      err_rt = maxval(abs(x - x0))
      call expect(err_rt < 1.0e-12_dp, 'Stockham 5-smooth FFT forward+inverse round-trip <1e-12')

      deallocate(x0, x, w, dft)
      call fft_plan_destroy(pl)
    end do
  end subroutine test_1d_fft_against_dft_oracle

  subroutine test_dct2_against_matrix_oracle()
    integer, parameter :: SIZES(8) = [12, 15, 25, 45, 48, 80, 96, 160]
    type(fft_plan_t) :: pl
    type(status_t) :: st
    real(dp), allocatable :: x0(:), x(:), ref(:)
    complex(dp), allocatable :: c1(:), c2(:)
    integer :: s, n, i, k
    real(dp) :: ck, acc, err_fwd, err_rt

    do s = 1, size(SIZES)
      n = SIZES(s)
      call fft_plan_init(pl, n, st)
      allocate(x0(n), x(n), ref(n), c1(n), c2(n))
      do i = 1, n
        x0(i) = sin(real(i, dp) * 0.41_dp) + 0.4_dp * cos(real(i, dp) * 0.93_dp)
      end do
      x = x0
      call fft_dct2_1d(pl, x, c1, c2, inverse=.false.)

      do k = 0, n - 1
        ck = merge(sqrt(1.0_dp / real(n, dp)), sqrt(2.0_dp / real(n, dp)), k == 0)
        acc = 0.0_dp
        do i = 0, n - 1
          acc = acc + x0(i + 1) * cos(PI_DP * real((2 * i + 1) * k, dp) / real(2 * n, dp))
        end do
        ref(k + 1) = ck * acc
      end do
      err_fwd = maxval(abs(x - ref))
      call expect(err_fwd < 1.0e-12_dp, 'Makhoul DCT-II matches orthonormal matrix oracle to <1e-12')

      call fft_dct2_1d(pl, x, c1, c2, inverse=.true.)
      err_rt = maxval(abs(x - x0))
      call expect(err_rt < 1.0e-12_dp, 'Makhoul DCT-II + IDCT-II round-trip <1e-12')

      deallocate(x0, x, ref, c1, c2)
      call fft_plan_destroy(pl)
    end do
  end subroutine test_dct2_against_matrix_oracle

  subroutine test_dst1_against_matrix_oracle()
    integer, parameter :: SIZES(8) = [15, 23, 31, 47, 59, 79, 95, 159]
    type(fft_plan_t) :: pl
    type(status_t) :: st
    real(dp), allocatable :: x0(:), x(:), ref(:)
    complex(dp), allocatable :: c1(:), c2(:)
    integer :: s, n, m, i, k
    real(dp) :: sc, acc, err_fwd, err_rt

    do s = 1, size(SIZES)
      n = SIZES(s)
      m = 2 * (n + 1)
      call fft_plan_init(pl, m, st)
      call expect(status_is_ok(st), 'fft_plan_init ok for DST-I extended size')
      allocate(x0(n), x(n), ref(n), c1(m), c2(m))
      do i = 1, n
        x0(i) = sin(real(i, dp) * 0.37_dp) - 0.35_dp * cos(real(i, dp) * 0.89_dp)
      end do
      x = x0
      call fft_dst1_1d(pl, x, n, c1, c2)

      sc = sqrt(2.0_dp / real(n + 1, dp))
      do k = 1, n
        acc = 0.0_dp
        do i = 1, n
          acc = acc + x0(i) * sin(PI_DP * real(i * k, dp) / real(n + 1, dp))
        end do
        ref(k) = sc * acc
      end do
      err_fwd = maxval(abs(x - ref))
      call expect(err_fwd < 1.0e-12_dp, '5-smooth FFT DST-I matches orthonormal matrix oracle <1e-12')

      call fft_dst1_1d(pl, x, n, c1, c2)
      err_rt = maxval(abs(x - x0))
      call expect(err_rt < 1.0e-12_dp, '5-smooth FFT DST-I involution round-trip <1e-12')

      deallocate(x0, x, ref, c1, c2)
      call fft_plan_destroy(pl)
    end do
  end subroutine test_dst1_against_matrix_oracle

  subroutine test_2d_power_and_parseval()
    real(dp) :: a(48, 30), p(48, 30), b(14, 11), pb(14, 11)
    type(status_t) :: st
    integer :: i, j
    real(dp) :: spatial_ms, spec_sum

    do j = 1, 30
      do i = 1, 48
        a(i, j) = cos(TWO_PI_DP * 4.0_dp * real(i - 1, dp) / 48.0_dp) + &
                  0.5_dp * sin(TWO_PI_DP * 3.0_dp * real(j - 1, dp) / 30.0_dp)
      end do
    end do
    call fft_rfft_2d_power(48, 30, a, p, st)
    call expect(status_is_ok(st), 'fft_rfft_2d_power succeeds on 5-smooth 48x30')
    spatial_ms = sum(a * a) / real(48 * 30, dp)
    spec_sum = sum(p)
    call expect(abs(spatial_ms - spec_sum) < 1.0e-12_dp, 'Parseval theorem holds to <1e-12 on 48x30')
    ! Pure cos(2*pi*4*x/48) places 0.25 at (kx=+4, ky=0) -> index (5, 1).
    call expect(abs(p(5, 1) - 0.25_dp) < 1.0e-12_dp, 'exact spectral peak at (kx=4, ky=0)')

    ! Non-5-smooth fallback path (14x11).
    do j = 1, 11
      do i = 1, 14
        b(i, j) = sin(real(i * 3 + j * 5, dp) * 0.2_dp)
      end do
    end do
    call fft_rfft_2d_power(14, 11, b, pb, st)
    call expect(status_is_ok(st), 'fft_rfft_2d_power fallback succeeds on 14x11')
    call expect(abs(sum(b * b) / real(14 * 11, dp) - sum(pb)) < 1.0e-12_dp, &
         'Parseval theorem holds on non-5-smooth DFT fallback')
  end subroutine test_2d_power_and_parseval

  subroutine test_bench_2d_sp_parity()
    integer, parameter :: NX = 48, NY = 30
    type(status_t) :: st
    integer :: nsx, nsy, rx(FFT_MAX_STAGES), sx(FFT_MAX_STAGES), ox(FFT_MAX_STAGES)
    integer :: ry(FFT_MAX_STAGES), sy(FFT_MAX_STAGES), oy(FFT_MAX_STAGES)
    real(sp), allocatable :: twx_r(:), twx_i(:), twy_r(:), twy_i(:)
    real(sp) :: re_dc(NX, NY), im_dc(NX, NY), wre(NX, NY), wim(NX, NY)
    real(sp) :: re_sq(NX, NY), im_sq(NX, NY)
    real(sp) :: tre(NY, NX), tim(NY, NX), twre(NY, NX), twim(NY, NX)
    complex(dp) :: ref(NX, NY)
    real(dp) :: err_ref, max_ref
    real(sp) :: diff_dc
    integer :: i, j

    call fft_bench_plan_sp(31, nsx, rx, sx, ox, twx_r, twx_i, st)
    call expect(.not. status_is_ok(st), 'fft_bench_plan_sp rejects non-5-smooth N=31')

    call fft_bench_plan_sp(NX, nsx, rx, sx, ox, twx_r, twx_i, st)
    call expect(status_is_ok(st), 'fft_bench_plan_sp succeeds for NX=48')
    call fft_bench_plan_sp(NY, nsy, ry, sy, oy, twy_r, twy_i, st)
    call expect(status_is_ok(st), 'fft_bench_plan_sp succeeds for NY=30')

    do j = 1, NY
      do i = 1, NX
        re_dc(i, j) = real(sin(real(i, dp) * 0.31_dp + real(j, dp) * 0.17_dp), sp)
        im_dc(i, j) = real(cos(real(i, dp) * 0.19_dp - real(j, dp) * 0.43_dp), sp)
        ref(i, j)   = cmplx(real(re_dc(i, j), dp), real(im_dc(i, j), dp), kind=dp)
      end do
    end do
    re_sq = re_dc; im_sq = im_dc
    wre = 0.0_sp; wim = 0.0_sp; tre = 0.0_sp; tim = 0.0_sp; twre = 0.0_sp; twim = 0.0_sp

    call fft_bench_2d_sp(NX, NY, re_dc, im_dc, wre, wim, tre, tim, twre, twim, &
         nsx, rx, sx, ox, twx_r, twx_i, nsy, ry, sy, oy, twy_r, twy_i, use_dc=.true.)
    call fft_bench_2d_sp(NX, NY, re_sq, im_sq, wre, wim, tre, tim, twre, twim, &
         nsx, rx, sx, ox, twx_r, twx_i, nsy, ry, sy, oy, twy_r, twy_i, use_dc=.false.)
    diff_dc = max(maxval(abs(re_dc - re_sq)), maxval(abs(im_dc - im_sq)))
    call expect(diff_dc == 0.0_sp, 'fft_bench_2d_sp do-concurrent matches sequential bit-for-bit')

    call fft_c2c_2d(NX, NY, ref, inverse=.false., st=st)
    call expect(status_is_ok(st), 'fft_c2c_2d reference succeeds on 48x30')
    max_ref = max(1.0_dp, maxval(abs(ref)))
    err_ref = 0.0_dp
    do j = 1, NY
      do i = 1, NX
        err_ref = max(err_ref, abs(cmplx(real(re_dc(i, j), dp), real(im_dc(i, j), dp), kind=dp) - ref(i, j)))
      end do
    end do
    err_ref = err_ref / max_ref
    write(output_unit, '(a,es9.2,a,es9.2)') '[FFT Bench 2D sp 48x30] rel_err=', err_ref, ' dc_diff=', real(diff_dc, dp)
    call expect(err_ref < 1.0e-5_dp, 'fft_bench_2d_sp matches dp 2D FFT reference within real32 precision')

    if (allocated(twx_r)) deallocate(twx_r)
    if (allocated(twx_i)) deallocate(twx_i)
    if (allocated(twy_r)) deallocate(twy_r)
    if (allocated(twy_i)) deallocate(twy_i)
  end subroutine test_bench_2d_sp_parity

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_fft
