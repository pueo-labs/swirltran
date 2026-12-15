!> Pure-Fortran 2018 5-smooth mixed-radix (2, 3, 5) Stockham FFT and exact
!> O(N log N) DCT-II, periodic DFT, DST-I, and 2D power spectrum transforms.
!>
!> Zero external libraries, zero C interop, terminal-free src/core/ module.
!> Every standard screen/HD/4K resolution (48, 64, 80, 96, 120, 160, 192, 240,
!> 256, 320, 512, 720, 1080, 1280, 1440, 1920, 2160, 2560, 3840) is 5-smooth
!> (N = 2^a * 3^b * 5^c), enabling exact O(N log N) spectral solves and power
!> spectra across the entire resolution ladder with pure do-concurrent-ready kernels.
module swirltran_fft
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  implicit none
  private

  public :: MAX_FFT_N, FFT_MAX_STAGES, fft_plan_t
  public :: fft_is_5smooth, fft_plan_init, fft_plan_destroy
  public :: fft_exec_1d, fft_dct2_1d, fft_dst1_1d, fft_c2c_2d, fft_rfft_2d_power
  public :: fft_bench_plan_sp, fft_bench_2d_sp

  integer, parameter :: MAX_FFT_N = 16384
  integer, parameter :: MAX_STAGES = 32
  integer, parameter :: FFT_MAX_STAGES = MAX_STAGES
  real(dp), parameter :: PI_DP = 3.1415926535897932384626433832795_dp
  real(dp), parameter :: TWO_PI_DP = 6.2831853071795864769252867665590_dp
  real(dp), parameter :: SQRT3_2 = 0.86602540378443864676372317075294_dp
  real(dp), parameter :: C5_1 =  0.30901699437494742410229341718282_dp  ! cos(2*pi/5)
  real(dp), parameter :: S5_1 =  0.95105651629515357211643933337938_dp  ! sin(2*pi/5)
  real(dp), parameter :: C5_2 = -0.80901699437494742410229341718282_dp  ! cos(4*pi/5)
  real(dp), parameter :: S5_2 =  0.58778525229247312916870595463907_dp  ! sin(4*pi/5)

  type :: fft_plan_t
    integer :: n = 0
    integer :: nstages = 0
    integer :: radices(MAX_STAGES) = 0
    integer :: strides(MAX_STAGES) = 0
    integer :: tw_off(MAX_STAGES) = 0
    complex(dp), allocatable :: tw_fwd(:)
    complex(dp), allocatable :: tw_inv(:)
    complex(dp), allocatable :: dct_fwd(:)
    complex(dp), allocatable :: dct_inv(:)
    real(dp) :: dct_a0 = 0.0_dp
    real(dp) :: dct_ak = 0.0_dp
  end type fft_plan_t

contains

  !> Return .true. iff n >= 1 factors completely into 2^a * 3^b * 5^c.
  pure logical function fft_is_5smooth(n) result(ok)
    integer, intent(in) :: n
    integer :: m

    ok = .false.
    if (n < 1 .or. n > MAX_FFT_N) return
    m = n
    do while (mod(m, 2) == 0)
      m = m / 2
    end do
    do while (mod(m, 3) == 0)
      m = m / 3
    end do
    do while (mod(m, 5) == 0)
      m = m / 5
    end do
    ok = (m == 1)
  end function fft_is_5smooth

  !> Precompute Stockham mixed-radix twiddles and Makhoul DCT-II twists once in real(dp).
  subroutine fft_plan_init(plan, n, st)
    type(fft_plan_t), intent(out) :: plan
    integer, intent(in) :: n
    type(status_t), intent(out) :: st
    integer :: m, r, s, ns, total_tw, off, j, p, k
    real(dp) :: ang

    st = status_ok()
    if (.not. fft_is_5smooth(n)) then
      st = status_fail(STAT_INVALID_ARG, 'fft_plan_init: n must be 5-smooth (2^a * 3^b * 5^c) in 1..16384')
      return
    end if
    plan%n = n
    m = n
    s = 1
    ns = 0
    total_tw = 0
    do while (m > 1)
      if (mod(m, 5) == 0) then
        r = 5
      else if (mod(m, 3) == 0) then
        r = 3
      else
        r = 2
      end if
      ns = ns + 1
      plan%radices(ns) = r
      plan%strides(ns) = s
      plan%tw_off(ns) = total_tw
      total_tw = total_tw + (r - 1) * s
      s = s * r
      m = m / r
    end do
    plan%nstages = ns

    allocate(plan%tw_fwd(max(1, total_tw)), plan%tw_inv(max(1, total_tw)))
    plan%tw_fwd = (1.0_dp, 0.0_dp)
    plan%tw_inv = (1.0_dp, 0.0_dp)
    do k = 1, ns
      r = plan%radices(k)
      s = plan%strides(k)
      off = plan%tw_off(k)
      do j = 0, s - 1
        do p = 1, r - 1
          ang = TWO_PI_DP * real(p * j, dp) / real(r * s, dp)
          plan%tw_fwd(off + j * (r - 1) + p) = cmplx(cos(ang), -sin(ang), kind=dp)
          plan%tw_inv(off + j * (r - 1) + p) = cmplx(cos(ang),  sin(ang), kind=dp)
        end do
      end do
    end do

    allocate(plan%dct_fwd(n), plan%dct_inv(n))
    plan%dct_a0 = sqrt(1.0_dp / real(n, dp))
    plan%dct_ak = sqrt(2.0_dp / real(n, dp))
    do k = 0, n - 1
      ang = PI_DP * real(k, dp) / real(2 * n, dp)
      plan%dct_fwd(k + 1) = cmplx(cos(ang), -sin(ang), kind=dp)
      plan%dct_inv(k + 1) = cmplx(cos(ang),  sin(ang), kind=dp)
    end do
  end subroutine fft_plan_init

  subroutine fft_plan_destroy(plan)
    type(fft_plan_t), intent(inout) :: plan
    if (allocated(plan%tw_fwd)) deallocate(plan%tw_fwd)
    if (allocated(plan%tw_inv)) deallocate(plan%tw_inv)
    if (allocated(plan%dct_fwd)) deallocate(plan%dct_fwd)
    if (allocated(plan%dct_inv)) deallocate(plan%dct_inv)
    plan%n = 0; plan%nstages = 0
  end subroutine fft_plan_destroy

  !> Pure Stockham auto-sorting 1D complex FFT (zero allocations, do concurrent safe).
  !> Forward computes sum x[n]*exp(-2*pi*i*k*n/N); inverse computes sum x[n]*exp(+2*pi*i*k*n/N)
  !> (optionally scaled by 1/N when scale_inv=.true., default .true.).
  pure subroutine fft_exec_1d(plan, x, work, inverse, scale_inv)
    type(fft_plan_t), intent(in) :: plan
    complex(dp), intent(inout) :: x(plan%n), work(plan%n)
    logical, intent(in) :: inverse
    logical, intent(in), optional :: scale_inv
    integer :: stg, r, s, m, mp, off
    real(dp) :: sgn, inv_n
    logical :: from_x, do_scale

    if (plan%n <= 1) return
    do_scale = .true.
    if (present(scale_inv)) do_scale = scale_inv
    sgn = merge(1.0_dp, -1.0_dp, inverse)
    from_x = .true.

    do stg = 1, plan%nstages
      r = plan%radices(stg)
      s = plan%strides(stg)
      m = plan%n / s
      mp = m / r
      off = plan%tw_off(stg)

      if (from_x) then
        call stockham_stage(plan%n, r, s, m, mp, off, sgn, inverse, &
             plan%tw_fwd, plan%tw_inv, x, work)
      else
        call stockham_stage(plan%n, r, s, m, mp, off, sgn, inverse, &
             plan%tw_fwd, plan%tw_inv, work, x)
      end if
      from_x = .not. from_x
    end do

    if (.not. from_x) x = work
    if (inverse .and. do_scale) then
      inv_n = 1.0_dp / real(plan%n, dp)
      x = x * inv_n
    end if
  end subroutine fft_exec_1d

  pure subroutine stockham_stage(n, r, s, m, mp, off, sgn, inverse, tw_fwd, tw_inv, src, dst)
    integer, intent(in) :: n, r, s, m, mp, off
    real(dp), intent(in) :: sgn
    logical, intent(in) :: inverse
    complex(dp), intent(in) :: tw_fwd(:), tw_inv(:), src(n)
    complex(dp), intent(out) :: dst(n)
    integer :: j, k, bi, bo, ti
    complex(dp) :: w1, w2, w3, w4
    complex(dp) :: t0, t1, t2, t3, t4, c1, c2, a1, a2, b1, b2, r1, r2, i1, i2

    select case (r)
    case (2)
      do j = 0, s - 1
        ti = off + j + 1
        w1 = merge(tw_inv(ti), tw_fwd(ti), inverse)
        bi = m * j
        bo = mp * j
        do k = 1, mp
          t0 = src(bi + k)
          t1 = src(bi + mp + k) * w1
          dst(bo + k)          = t0 + t1
          dst(bo + mp * s + k) = t0 - t1
        end do
      end do
    case (3)
      do j = 0, s - 1
        ti = off + j * 2
        w1 = merge(tw_inv(ti + 1), tw_fwd(ti + 1), inverse)
        w2 = merge(tw_inv(ti + 2), tw_fwd(ti + 2), inverse)
        bi = m * j
        bo = mp * j
        do k = 1, mp
          t0 = src(bi + k)
          t1 = src(bi + mp + k) * w1
          t2 = src(bi + 2 * mp + k) * w2
          c1 = t1 + t2
          c2 = cmplx(-sgn * SQRT3_2 * aimag(t1 - t2), sgn * SQRT3_2 * real(t1 - t2, dp), kind=dp)
          dst(bo + k)              = t0 + c1
          dst(bo + mp * s + k)     = t0 - 0.5_dp * c1 + c2
          dst(bo + 2 * mp * s + k) = t0 - 0.5_dp * c1 - c2
        end do
      end do
    case (5)
      do j = 0, s - 1
        ti = off + j * 4
        w1 = merge(tw_inv(ti + 1), tw_fwd(ti + 1), inverse)
        w2 = merge(tw_inv(ti + 2), tw_fwd(ti + 2), inverse)
        w3 = merge(tw_inv(ti + 3), tw_fwd(ti + 3), inverse)
        w4 = merge(tw_inv(ti + 4), tw_fwd(ti + 4), inverse)
        bi = m * j
        bo = mp * j
        do k = 1, mp
          t0 = src(bi + k)
          t1 = src(bi + mp + k) * w1
          t2 = src(bi + 2 * mp + k) * w2
          t3 = src(bi + 3 * mp + k) * w3
          t4 = src(bi + 4 * mp + k) * w4
          a1 = t1 + t4; a2 = t2 + t3
          b1 = t1 - t4; b2 = t2 - t3
          r1 = t0 + C5_1 * a1 + C5_2 * a2
          r2 = t0 + C5_2 * a1 + C5_1 * a2
          i1 = cmplx(-sgn * aimag(S5_1 * b1 + S5_2 * b2), sgn * real(S5_1 * b1 + S5_2 * b2, dp), kind=dp)
          i2 = cmplx(-sgn * aimag(S5_2 * b1 - S5_1 * b2), sgn * real(S5_2 * b1 - S5_1 * b2, dp), kind=dp)
          dst(bo + k)              = t0 + a1 + a2
          dst(bo + mp * s + k)     = r1 + i1
          dst(bo + 2 * mp * s + k) = r2 + i2
          dst(bo + 3 * mp * s + k) = r2 - i2
          dst(bo + 4 * mp * s + k) = r1 - i1
        end do
      end do
    end select
  end subroutine stockham_stage

  !> Exact Makhoul (1980) O(N log N) orthonormal DCT-II / IDCT-II for any 5-smooth N.
  pure subroutine fft_dct2_1d(plan, x, c1, c2, inverse)
    type(fft_plan_t), intent(in) :: plan
    real(dp), intent(inout) :: x(plan%n)
    complex(dp), intent(inout) :: c1(plan%n), c2(plan%n)
    logical, intent(in) :: inverse
    integer :: n, half, k

    n = plan%n
    half = n / 2
    if (.not. inverse) then
      do k = 0, half - 1
        c1(k + 1) = cmplx(x(2 * k + 1), 0.0_dp, kind=dp)
        c1(n - k) = cmplx(x(2 * k + 2), 0.0_dp, kind=dp)
      end do
      if (mod(n, 2) == 1) c1(half + 1) = cmplx(x(n), 0.0_dp, kind=dp)
      call fft_exec_1d(plan, c1, c2, inverse=.false.)
      x(1) = plan%dct_a0 * real(c1(1), dp)
      do k = 2, n
        x(k) = plan%dct_ak * real(c1(k) * plan%dct_fwd(k), dp)
      end do
    else
      c1(1) = cmplx(plan%dct_a0 * x(1), 0.0_dp, kind=dp)
      do k = 2, n
        c1(k) = (plan%dct_ak * x(k)) * plan%dct_inv(k)
      end do
      call fft_exec_1d(plan, c1, c2, inverse=.true., scale_inv=.false.)
      do k = 0, half - 1
        x(2 * k + 1) = real(c1(k + 1), dp)
        x(2 * k + 2) = real(c1(n - k), dp)
      end do
      if (mod(n, 2) == 1) x(n) = real(c1(half + 1), dp)
    end if
  end subroutine fft_dct2_1d

  !> Exact O(N log N) orthonormal DST-I (involutory: forward == inverse) for any N
  !> whose extended length M = 2*(N + 1) is 5-smooth (plan must be initialized for M).
  pure subroutine fft_dst1_1d(plan, x, n, c1, c2)
    type(fft_plan_t), intent(in) :: plan
    integer, intent(in) :: n
    real(dp), intent(inout) :: x(n)
    complex(dp), intent(inout) :: c1(plan%n), c2(plan%n)
    integer :: m, j
    real(dp) :: scale

    m = plan%n
    if (n < 1 .or. m /= 2 * (n + 1)) return
    c1(1) = (0.0_dp, 0.0_dp)
    c1(n + 2) = (0.0_dp, 0.0_dp)
    do j = 1, n
      c1(j + 1) = cmplx(x(j), 0.0_dp, kind=dp)
      c1(m - j + 1) = cmplx(-x(j), 0.0_dp, kind=dp)
    end do
    call fft_exec_1d(plan, c1, c2, inverse=.false.)
    scale = -0.5_dp * sqrt(2.0_dp / real(n + 1, dp))
    do j = 1, n
      x(j) = scale * aimag(c1(j + 1))
    end do
  end subroutine fft_dst1_1d

  !> Compute 2D complex power spectrum |F(kx, ky)|^2 / (nx*ny)^2 for real(dp) field.
  !> Uses O(N log N) Stockham 5-smooth FFT along each 5-smooth axis, with exact DFT fallback.
  !> In-place 2D complex-to-complex DFT (5-smooth Stockham O(N log N) + general fallback).
  !> Inverse scales by 1 / (nx * ny).
  subroutine fft_c2c_2d(nx, ny, grid, inverse, st)
    integer, intent(in) :: nx, ny
    complex(dp), intent(inout) :: grid(nx, ny)
    logical, intent(in) :: inverse
    type(status_t), intent(out) :: st
    type(fft_plan_t) :: px, py
    complex(dp), allocatable :: vx(:), wx(:), vy(:), wy(:)
    integer :: i, j, k
    real(dp) :: ang, sgn, inv_n
    complex(dp) :: acc
    logical :: fast_x, fast_y

    st = status_ok()
    if (nx < 2 .or. ny < 2 .or. nx > MAX_FFT_N .or. ny > MAX_FFT_N) then
      st = status_fail(STAT_INVALID_ARG, 'fft_c2c_2d: invalid dimensions')
      return
    end if
    sgn = merge(1.0_dp, -1.0_dp, inverse)
    fast_x = fft_is_5smooth(nx)
    fast_y = fft_is_5smooth(ny)

    if (fast_x) then
      call fft_plan_init(px, nx, st)
      if (.not. status_is_ok(st)) return
      allocate(vx(nx), wx(nx))
      do j = 1, ny
        vx = grid(:, j)
        call fft_exec_1d(px, vx, wx, inverse=inverse)
        grid(:, j) = vx
      end do
      deallocate(vx, wx)
      call fft_plan_destroy(px)
    else
      allocate(vx(nx))
      do j = 1, ny
        do k = 0, nx - 1
          acc = (0.0_dp, 0.0_dp)
          do i = 0, nx - 1
            ang = TWO_PI_DP * real(k * i, dp) / real(nx, dp)
            acc = acc + grid(i + 1, j) * cmplx(cos(ang), sgn * sin(ang), kind=dp)
          end do
          vx(k + 1) = acc
        end do
        if (inverse) vx = vx / real(nx, dp)
        grid(:, j) = vx
      end do
      deallocate(vx)
    end if

    if (fast_y) then
      call fft_plan_init(py, ny, st)
      if (.not. status_is_ok(st)) return
      allocate(vy(ny), wy(ny))
      do i = 1, nx
        vy = grid(i, :)
        call fft_exec_1d(py, vy, wy, inverse=inverse)
        grid(i, :) = vy
      end do
      deallocate(vy, wy)
      call fft_plan_destroy(py)
    else
      allocate(vy(ny))
      do i = 1, nx
        do k = 0, ny - 1
          acc = (0.0_dp, 0.0_dp)
          do j = 0, ny - 1
            ang = TWO_PI_DP * real(k * j, dp) / real(ny, dp)
            acc = acc + grid(i, j + 1) * cmplx(cos(ang), sgn * sin(ang), kind=dp)
          end do
          vy(k + 1) = acc
        end do
        if (inverse) vy = vy / real(ny, dp)
        grid(i, :) = vy
      end do
      deallocate(vy)
    end if
    if (inverse) then
      ! fft_exec_1d already divides by n on inverse; fallback loops also divided by n.
      inv_n = 1.0_dp
      if (inv_n < 0.0_dp) grid = grid * inv_n
    end if
  end subroutine fft_c2c_2d

  subroutine fft_rfft_2d_power(nx, ny, a_in, power2d, st)
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: a_in(nx, ny)
    real(dp), intent(out) :: power2d(nx, ny)
    type(status_t), intent(out) :: st
    complex(dp), allocatable :: grid(:, :)
    integer :: i, j
    real(dp) :: inv_n2

    st = status_ok()
    if (nx < 2 .or. ny < 2 .or. nx > MAX_FFT_N .or. ny > MAX_FFT_N) then
      st = status_fail(STAT_INVALID_ARG, 'fft_rfft_2d_power: invalid dimensions')
      return
    end if
    allocate(grid(nx, ny))
    do concurrent (j = 1:ny, i = 1:nx)
      grid(i, j) = cmplx(a_in(i, j), 0.0_dp, kind=dp)
    end do
    call fft_c2c_2d(nx, ny, grid, .false., st)
    if (.not. status_is_ok(st)) then; deallocate(grid); return; end if
    inv_n2 = 1.0_dp / (real(nx, dp) * real(ny, dp))**2
    do concurrent (j = 1:ny, i = 1:nx)
      power2d(i, j) = (real(grid(i, j), dp)**2 + aimag(grid(i, j))**2) * inv_n2
    end do
    deallocate(grid)
  end subroutine fft_rfft_2d_power

  !> Build flat real32 Stockham stage tables (zero derived types inside do concurrent)
  !> for GPU/multi-core-offloadable 2D 5-smooth FFT benchmarking.
  subroutine fft_bench_plan_sp(n, nstages, rad, str, off, tw_re, tw_im, st)
    integer, intent(in) :: n
    integer, intent(out) :: nstages, rad(MAX_STAGES), str(MAX_STAGES), off(MAX_STAGES)
    real(sp), allocatable, intent(out) :: tw_re(:), tw_im(:)
    type(status_t), intent(out) :: st
    type(fft_plan_t) :: p
    integer :: nt

    st = status_ok()
    nstages = 0; rad = 0; str = 0; off = 0
    call fft_plan_init(p, n, st)
    if (.not. status_is_ok(st)) return
    nstages = p%nstages
    rad(1:nstages) = p%radices(1:nstages)
    str(1:nstages) = p%strides(1:nstages)
    off(1:nstages) = p%tw_off(1:nstages)
    nt = size(p%tw_fwd)
    allocate(tw_re(nt), tw_im(nt))
    tw_re = real(real(p%tw_fwd, dp), sp)
    tw_im = real(aimag(p%tw_fwd), sp)
    call fft_plan_destroy(p)
  end subroutine fft_bench_plan_sp

  pure subroutine fft_stockham_rows_stage_sp(nx, ny, r, s, mp, off_t, tw_re, tw_im, &
       sre, sim, dre, dim_a, use_dc)
    integer, intent(in) :: nx, ny, r, s, mp, off_t
    real(sp), intent(in) :: tw_re(:), tw_im(:), sre(nx, ny), sim(nx, ny)
    real(sp), intent(out) :: dre(nx, ny), dim_a(nx, ny)
    logical, intent(in) :: use_dc
    real(sp), parameter :: SQ3_2 = real(SQRT3_2, sp)
    real(sp), parameter :: C51 = real(C5_1, sp), S51 = real(S5_1, sp)
    real(sp), parameter :: C52 = real(C5_2, sp), S52 = real(S5_2, sp)
    integer :: row, b, j, k, bi, bo, ti, m, ms
    real(sp) :: xr0, xi0, xr1, xi1, xr2, xi2, xr3, xi3, xr4, xi4
    real(sp) :: wr1, wi1, wr2, wi2, wr3, wi3, wr4, wi4
    real(sp) :: t1r, t1i, t2r, t2i, t3r, t3i, t4r, t4i
    real(sp) :: u1r, u1i, u2r, u2i, a1r, a1i, a2r, a2i, b1r, b1i, b2r, b2i

    m = r * mp
    ms = mp * s
    if (use_dc) then
      do concurrent (row = 1:ny, b = 0:ms - 1) &
           local(j, k, bi, bo, ti, xr0, xi0, xr1, xi1, xr2, xi2, xr3, xi3, xr4, xi4, &
                 wr1, wi1, wr2, wi2, wr3, wi3, wr4, wi4, t1r, t1i, t2r, t2i, t3r, t3i, t4r, t4i, &
                 u1r, u1i, u2r, u2i, a1r, a1i, a2r, a2i, b1r, b1i, b2r, b2i)
        j = b / mp
        k = b - j * mp + 1
        bi = m * j + k
        bo = mp * j + k
        ti = off_t + j * (r - 1) + 1
        if (r == 2) then
          xr0 = sre(bi, row); xi0 = sim(bi, row)
          xr1 = sre(bi + mp, row); xi1 = sim(bi + mp, row)
          wr1 = tw_re(ti); wi1 = tw_im(ti)
          t1r = wr1 * xr1 - wi1 * xi1
          t1i = wr1 * xi1 + wi1 * xr1
          dre(bo, row)      = xr0 + t1r; dim_a(bo, row)      = xi0 + t1i
          dre(bo + ms, row) = xr0 - t1r; dim_a(bo + ms, row) = xi0 - t1i
        else if (r == 3) then
          xr0 = sre(bi, row); xi0 = sim(bi, row)
          xr1 = sre(bi + mp, row); xi1 = sim(bi + mp, row)
          xr2 = sre(bi + 2 * mp, row); xi2 = sim(bi + 2 * mp, row)
          wr1 = tw_re(ti); wi1 = tw_im(ti); wr2 = tw_re(ti + 1); wi2 = tw_im(ti + 1)
          t1r = wr1 * xr1 - wi1 * xi1; t1i = wr1 * xi1 + wi1 * xr1
          t2r = wr2 * xr2 - wi2 * xi2; t2i = wr2 * xi2 + wi2 * xr2
          a1r = t1r + t2r; a1i = t1i + t2i
          b1r = SQ3_2 * (t1i - t2i); b1i = -SQ3_2 * (t1r - t2r)
          dre(bo, row)          = xr0 + a1r; dim_a(bo, row)          = xi0 + a1i
          dre(bo + ms, row)     = xr0 - 0.5_sp * a1r + b1r; dim_a(bo + ms, row)     = xi0 - 0.5_sp * a1i + b1i
          dre(bo + 2 * ms, row) = xr0 - 0.5_sp * a1r - b1r; dim_a(bo + 2 * ms, row) = xi0 - 0.5_sp * a1i - b1i
        else
          xr0 = sre(bi, row); xi0 = sim(bi, row)
          xr1 = sre(bi + mp, row); xi1 = sim(bi + mp, row)
          xr2 = sre(bi + 2 * mp, row); xi2 = sim(bi + 2 * mp, row)
          xr3 = sre(bi + 3 * mp, row); xi3 = sim(bi + 3 * mp, row)
          xr4 = sre(bi + 4 * mp, row); xi4 = sim(bi + 4 * mp, row)
          wr1 = tw_re(ti); wi1 = tw_im(ti); wr2 = tw_re(ti + 1); wi2 = tw_im(ti + 1)
          wr3 = tw_re(ti + 2); wi3 = tw_im(ti + 2); wr4 = tw_re(ti + 3); wi4 = tw_im(ti + 3)
          t1r = wr1 * xr1 - wi1 * xi1; t1i = wr1 * xi1 + wi1 * xr1
          t2r = wr2 * xr2 - wi2 * xi2; t2i = wr2 * xi2 + wi2 * xr2
          t3r = wr3 * xr3 - wi3 * xi3; t3i = wr3 * xi3 + wi3 * xr3
          t4r = wr4 * xr4 - wi4 * xi4; t4i = wr4 * xi4 + wi4 * xr4
          u1r = t1r + t4r; u1i = t1i + t4i; u2r = t2r + t3r; u2i = t2i + t3i
          a1r = xr0 + C51 * u1r + C52 * u2r; a1i = xi0 + C51 * u1i + C52 * u2i
          a2r = xr0 + C52 * u1r + C51 * u2r; a2i = xi0 + C52 * u1i + C51 * u2i
          b1r =  S51 * (t1i - t4i) + S52 * (t2i - t3i)
          b1i = -S51 * (t1r - t4r) - S52 * (t2r - t3r)
          b2r =  S52 * (t1i - t4i) - S51 * (t2i - t3i)
          b2i = -S52 * (t1r - t4r) + S51 * (t2r - t3r)
          dre(bo, row)          = xr0 + u1r + u2r; dim_a(bo, row)          = xi0 + u1i + u2i
          dre(bo + ms, row)     = a1r + b1r;       dim_a(bo + ms, row)     = a1i + b1i
          dre(bo + 2 * ms, row) = a2r + b2r;       dim_a(bo + 2 * ms, row) = a2i + b2i
          dre(bo + 3 * ms, row) = a2r - b2r;       dim_a(bo + 3 * ms, row) = a2i - b2i
          dre(bo + 4 * ms, row) = a1r - b1r;       dim_a(bo + 4 * ms, row) = a1i - b1i
        end if
      end do
    else
      do row = 1, ny
        do b = 0, ms - 1
          j = b / mp
          k = b - j * mp + 1
          bi = m * j + k
          bo = mp * j + k
          ti = off_t + j * (r - 1) + 1
          if (r == 2) then
            xr0 = sre(bi, row); xi0 = sim(bi, row)
            xr1 = sre(bi + mp, row); xi1 = sim(bi + mp, row)
            wr1 = tw_re(ti); wi1 = tw_im(ti)
            t1r = wr1 * xr1 - wi1 * xi1
            t1i = wr1 * xi1 + wi1 * xr1
            dre(bo, row)      = xr0 + t1r; dim_a(bo, row)      = xi0 + t1i
            dre(bo + ms, row) = xr0 - t1r; dim_a(bo + ms, row) = xi0 - t1i
          else if (r == 3) then
            xr0 = sre(bi, row); xi0 = sim(bi, row)
            xr1 = sre(bi + mp, row); xi1 = sim(bi + mp, row)
            xr2 = sre(bi + 2 * mp, row); xi2 = sim(bi + 2 * mp, row)
            wr1 = tw_re(ti); wi1 = tw_im(ti); wr2 = tw_re(ti + 1); wi2 = tw_im(ti + 1)
            t1r = wr1 * xr1 - wi1 * xi1; t1i = wr1 * xi1 + wi1 * xr1
            t2r = wr2 * xr2 - wi2 * xi2; t2i = wr2 * xi2 + wi2 * xr2
            a1r = t1r + t2r; a1i = t1i + t2i
            b1r = SQ3_2 * (t1i - t2i); b1i = -SQ3_2 * (t1r - t2r)
            dre(bo, row)          = xr0 + a1r; dim_a(bo, row)          = xi0 + a1i
            dre(bo + ms, row)     = xr0 - 0.5_sp * a1r + b1r; dim_a(bo + ms, row)     = xi0 - 0.5_sp * a1i + b1i
            dre(bo + 2 * ms, row) = xr0 - 0.5_sp * a1r - b1r; dim_a(bo + 2 * ms, row) = xi0 - 0.5_sp * a1i - b1i
          else
            xr0 = sre(bi, row); xi0 = sim(bi, row)
            xr1 = sre(bi + mp, row); xi1 = sim(bi + mp, row)
            xr2 = sre(bi + 2 * mp, row); xi2 = sim(bi + 2 * mp, row)
            xr3 = sre(bi + 3 * mp, row); xi3 = sim(bi + 3 * mp, row)
            xr4 = sre(bi + 4 * mp, row); xi4 = sim(bi + 4 * mp, row)
            wr1 = tw_re(ti); wi1 = tw_im(ti); wr2 = tw_re(ti + 1); wi2 = tw_im(ti + 1)
            wr3 = tw_re(ti + 2); wi3 = tw_im(ti + 2); wr4 = tw_re(ti + 3); wi4 = tw_im(ti + 3)
            t1r = wr1 * xr1 - wi1 * xi1; t1i = wr1 * xi1 + wi1 * xr1
            t2r = wr2 * xr2 - wi2 * xi2; t2i = wr2 * xi2 + wi2 * xr2
            t3r = wr3 * xr3 - wi3 * xi3; t3i = wr3 * xi3 + wi3 * xr3
            t4r = wr4 * xr4 - wi4 * xi4; t4i = wr4 * xi4 + wi4 * xr4
            u1r = t1r + t4r; u1i = t1i + t4i; u2r = t2r + t3r; u2i = t2i + t3i
            a1r = xr0 + C51 * u1r + C52 * u2r; a1i = xi0 + C51 * u1i + C52 * u2i
            a2r = xr0 + C52 * u1r + C51 * u2r; a2i = xi0 + C52 * u1i + C51 * u2i
            b1r =  S51 * (t1i - t4i) + S52 * (t2i - t3i)
            b1i = -S51 * (t1r - t4r) - S52 * (t2r - t3r)
            b2r =  S52 * (t1i - t4i) - S51 * (t2i - t3i)
            b2i = -S52 * (t1r - t4r) + S51 * (t2r - t3r)
            dre(bo, row)          = xr0 + u1r + u2r; dim_a(bo, row)          = xi0 + u1i + u2i
            dre(bo + ms, row)     = a1r + b1r;       dim_a(bo + ms, row)     = a1i + b1i
            dre(bo + 2 * ms, row) = a2r + b2r;       dim_a(bo + 2 * ms, row) = a2i + b2i
            dre(bo + 3 * ms, row) = a2r - b2r;       dim_a(bo + 3 * ms, row) = a2i - b2i
            dre(bo + 4 * ms, row) = a1r - b1r;       dim_a(bo + 4 * ms, row) = a1i - b1i
          end if
        end do
      end do
    end if
  end subroutine fft_stockham_rows_stage_sp

  !> Execute one full 2D forward 5-smooth FFT (row FFTs + transpose + col FFTs + transpose)
  !> in flat split-complex real32 arrays with zero derived types inside do concurrent.
  !> Optional out_scale (default 1.0) scales the final transpose store in-register
  !> (e.g. 1/sqrt(nx*ny) for Parseval-unitary repeated transforms without overflow).
  pure subroutine fft_bench_2d_sp(nx, ny, re, im, wre, wim, tre, tim, twre, twim, &
       nsx, rx, sx, ox, twx_r, twx_i, nsy, ry, sy, oy, twy_r, twy_i, use_dc, out_scale)
    integer, intent(in) :: nx, ny, nsx, nsy
    integer, intent(in) :: rx(MAX_STAGES), sx(MAX_STAGES), ox(MAX_STAGES)
    integer, intent(in) :: ry(MAX_STAGES), sy(MAX_STAGES), oy(MAX_STAGES)
    real(sp), intent(in) :: twx_r(:), twx_i(:), twy_r(:), twy_i(:)
    real(sp), intent(inout) :: re(nx, ny), im(nx, ny), wre(nx, ny), wim(nx, ny)
    real(sp), intent(inout) :: tre(ny, nx), tim(ny, nx), twre(ny, nx), twim(ny, nx)
    logical, intent(in) :: use_dc
    real(sp), intent(in), optional :: out_scale
    integer :: stg, r, s, m, mp, i, j
    real(sp) :: sc
    logical :: from_a

    sc = 1.0_sp
    if (present(out_scale)) sc = out_scale

    from_a = .true.
    do stg = 1, nsx
      r = rx(stg); s = sx(stg); m = nx / s; mp = m / r
      if (from_a) then
        call fft_stockham_rows_stage_sp(nx, ny, r, s, mp, ox(stg), twx_r, twx_i, re, im, wre, wim, use_dc)
      else
        call fft_stockham_rows_stage_sp(nx, ny, r, s, mp, ox(stg), twx_r, twx_i, wre, wim, re, im, use_dc)
      end if
      from_a = .not. from_a
    end do

    ! Transpose (nx, ny) -> (ny, nx) into tre/tim so column FFTs are stride-1 contiguous.
    if (use_dc) then
      if (from_a) then
        do concurrent (i = 1:nx, j = 1:ny)
          tre(j, i) = re(i, j); tim(j, i) = im(i, j)
        end do
      else
        do concurrent (i = 1:nx, j = 1:ny)
          tre(j, i) = wre(i, j); tim(j, i) = wim(i, j)
        end do
      end if
    else
      if (from_a) then
        do j = 1, ny
          do i = 1, nx
            tre(j, i) = re(i, j); tim(j, i) = im(i, j)
          end do
        end do
      else
        do j = 1, ny
          do i = 1, nx
            tre(j, i) = wre(i, j); tim(j, i) = wim(i, j)
          end do
        end do
      end if
    end if

    from_a = .true.
    do stg = 1, nsy
      r = ry(stg); s = sy(stg); m = ny / s; mp = m / r
      if (from_a) then
        call fft_stockham_rows_stage_sp(ny, nx, r, s, mp, oy(stg), twy_r, twy_i, tre, tim, twre, twim, use_dc)
      else
        call fft_stockham_rows_stage_sp(ny, nx, r, s, mp, oy(stg), twy_r, twy_i, twre, twim, tre, tim, use_dc)
      end if
      from_a = .not. from_a
    end do

    ! Transpose back (ny, nx) -> (nx, ny) into re/im with optional unitary scaling.
    if (use_dc) then
      if (from_a) then
        do concurrent (j = 1:ny, i = 1:nx)
          re(i, j) = sc * tre(j, i); im(i, j) = sc * tim(j, i)
        end do
      else
        do concurrent (j = 1:ny, i = 1:nx)
          re(i, j) = sc * twre(j, i); im(i, j) = sc * twim(j, i)
        end do
      end if
    else
      if (from_a) then
        do j = 1, ny
          do i = 1, nx
            re(i, j) = sc * tre(j, i); im(i, j) = sc * tim(j, i)
          end do
        end do
      else
        do j = 1, ny
          do i = 1, nx
            re(i, j) = sc * twre(j, i); im(i, j) = sc * twim(j, i)
          end do
        end do
      end if
    end if
  end subroutine fft_bench_2d_sp

end module swirltran_fft
