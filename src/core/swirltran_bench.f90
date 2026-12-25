!> Wave 3 multi-variant headless benchmark harness (Kernel K9, issue #8).
!>
!> Measures the exact same 2D staggered MAC projection + diffusion step across
!> three standard Fortran 2018 implementations:
!>   - explicit_loop : classic nested do loops (baseline)
!>   - whole_array   : Fortran array expressions and stride-2 red-black slices
!>   - do_concurrent : Fortran 2018 do concurrent with local(...) specifiers
!>
!> Runs in both real32 (sp) and real64 (dp), measures Float32 vs Float64 drift,
!> validates every variant against the explicit_loop reference (checksum +
!> relative L2 error; any mismatch invalidates timing), establishes a memory
!> bandwidth ceiling with an own pure-Fortran triad kernel, and outputs both
!> an 80-column table and strict JSON lines (JSONL).
module swirltran_bench_impl
  use, intrinsic :: iso_fortran_env, only: output_unit, compiler_version, compiler_options
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG, STAT_IO_ERROR
  use swirltran_reduce, only: bit_checksum_sp, bit_checksum_dp, pairwise_sum2d_dp
  use swirltran_lbm, only: lbm_bench_step_sp, lbm_bench_step_dp, &
       lbm_bundled_ldx, lbm_bench_step_bundled_sp, &
       lbm_bench_step_aa_sp, lbm_aa_unpack_dp
  implicit none
  private

  public :: VAR_LOOP, VAR_ARRAY, VAR_CONCURRENT, NUM_VARIANTS
  public :: PREC_F32, PREC_F64, SWIRLMARK_NUM_TIERS
  public :: bench_row_t, swirlmark_tier_t
  public :: variant_name, measure_triad_gbs, measure_triad_dc_gbs, swirlmark_detect_target
  public :: fma_apply, measure_fma_gflops, measure_fma_peak_f32_gflops, measure_fma_peak_f64_gflops
  public :: run_bench_case, run_lbm_bench_case, print_bench_header, print_bench_row, write_bench_jsonl
  public :: swirlmark_tier_spec, run_swirlmark_tier, run_swirlmark_tier_variant, swirlmark_compute_score
  public :: rbsor_wavefront_f32, rbsor_wavefront_f64, sor_gpu_scalar_w2_f32, &
            sor_gpu_bundled_w2_f32, q_wavefront_w2_f32

  integer, parameter :: VAR_LOOP       = 1
  integer, parameter :: VAR_ARRAY      = 2
  integer, parameter :: VAR_CONCURRENT = 3
  integer, parameter :: NUM_VARIANTS   = 3

  integer, parameter :: PREC_F32 = 32
  integer, parameter :: PREC_F64 = 64
  integer, parameter :: SWIRLMARK_NUM_TIERS = 6

  real(dp), parameter :: PI_DP = 3.14159265358979323846_dp

  type :: bench_row_t
    character(len=16) :: variant = ''
    character(len=16) :: solver = 'mac_rbsor20'
    integer :: prec_bits = PREC_F32
    integer :: nx = 0
    integer :: ny = 0
    integer :: steps = 0
    integer :: n_sor = 20
    integer :: reps = 5
    integer :: modeled_b_cell = 0
    real(dp) :: median_s = 0.0_dp
    real(dp) :: min_s = 0.0_dp
    real(dp) :: max_s = 0.0_dp
    real(dp) :: median_mcups = 0.0_dp
    real(dp) :: min_mcups = 0.0_dp
    real(dp) :: max_mcups = 0.0_dp
    real(dp) :: ns_per_cell = 0.0_dp
    real(dp) :: est_gbs = 0.0_dp
    real(dp) :: triad_gbs = 0.0_dp
    real(dp) :: bw_frac = 0.0_dp
    real(dp) :: rel_l2_vs_loop = 0.0_dp
    real(dp) :: rel_l2_vs_f64 = 0.0_dp
    integer(i64) :: checksum = 0_i64
    logical :: valid = .false.
  end type bench_row_t

  type :: swirlmark_tier_t
    character(len=16) :: name = ''
    integer :: nx = 0
    integer :: ny = 0
    integer :: steps = 0
    type(bench_row_t) :: mac_row
    type(bench_row_t) :: lbm_row
    real(dp) :: mac_fps = 0.0_dp
    real(dp) :: lbm_fps = 0.0_dp
  end type swirlmark_tier_t

contains

  pure function variant_name(vid) result(name)
    integer, intent(in) :: vid
    character(len=16) :: name
    select case (vid)
    case (VAR_LOOP);       name = 'explicit_loop'
    case (VAR_ARRAY);      name = 'whole_array'
    case (VAR_CONCURRENT); name = 'do_concurrent'
    case default;          name = 'unknown'
    end select
  end function variant_name

  !> Own pure-Fortran STREAM-like triad kernel: a(i) = b(i) + s * c(i) in real64.
  !> Modeled traffic = 24 bytes/element (2 reads + 1 write, excluding write-alloc).
  subroutine measure_triad_gbs(n_elems, reps, gbs_med, gbs_min, gbs_max)
    integer, intent(in) :: n_elems, reps
    real(dp), intent(out) :: gbs_med, gbs_min, gbs_max
    real(dp), allocatable :: a(:), b(:), c(:)
    real(dp), allocatable :: times(:)
    real(dp) :: scalar, chk
    real(dp), volatile :: sink
    integer(i64) :: c0, c1, crate
    integer :: i, r, nrep

    nrep = max(5, reps)
    allocate(a(n_elems), b(n_elems), c(n_elems), times(nrep))
    scalar = 1.000001_dp
    do i = 1, n_elems
      b(i) = real(mod(i, 997), dp) * 1.0e-3_dp
      c(i) = real(mod(i * 7, 991), dp) * 1.0e-3_dp
      a(i) = 0.0_dp
    end do

    ! Warm-up pass (excluded from timing).
    do i = 1, n_elems
      a(i) = b(i) + scalar * c(i)
    end do
    sink = a(n_elems / 2)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    chk = 0.0_dp
    do r = 1, nrep
      scalar = 1.000001_dp + 1.0e-6_dp * real(r, dp)
      call system_clock(c0)
      do i = 1, n_elems
        a(i) = b(i) + scalar * c(i)
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
      ! Consume result across the full array via a volatile sink so -O3 cannot DCE the loop.
      chk = chk + a(1) + a(n_elems / 2) + a(1 + mod(r * 131, n_elems)) + a(n_elems)
      b(1 + mod(r * 257, n_elems)) = 0.5_dp * (b(1 + mod(r * 257, n_elems)) + 1.0e-6_dp * chk)
    end do
    sink = chk
    if (sink < -1.0e30_dp) a(1) = sink

    call sort_dp(times, nrep)
    gbs_med = (24.0_dp * real(n_elems, dp) * 1.0e-9_dp) / times((nrep + 1) / 2)
    gbs_min = (24.0_dp * real(n_elems, dp) * 1.0e-9_dp) / times(nrep)
    gbs_max = (24.0_dp * real(n_elems, dp) * 1.0e-9_dp) / times(1)
    deallocate(a, b, c, times)
  end subroutine measure_triad_gbs

  !> y = a*x + b. Two floating-point operations per element.
  pure subroutine fma_apply(a, x, b, y, n)
    integer, intent(in) :: n
    real(dp), intent(in) :: a, b, x(n)
    real(dp), intent(out) :: y(n)
    integer :: i
    do concurrent (i = 1:n)
      y(i) = a * x(i) + b
    end do
  end subroutine fma_apply

  !> Timed streaming AXPY microkernel (y = a*x + b over n_elems real64 values).
  !> At large n_elems this is memory-bandwidth bound (AI = 0.125 FLOP/B).
  !> Retained for historical comparison; use measure_fma_peak_f32_gflops /
  !> measure_fma_peak_f64_gflops for the in-register compute roof.
  subroutine measure_fma_gflops(n_elems, reps, gflops_med, gflops_min, gflops_max)
    integer, intent(in) :: n_elems, reps
    real(dp), intent(out) :: gflops_med, gflops_min, gflops_max
    real(dp), allocatable :: x(:), y(:)
    real(dp), allocatable :: times(:)
    real(dp) :: a, b, chk
    real(dp), volatile :: sink
    integer(i64) :: c0, c1, crate
    integer :: i, r, nrep

    nrep = max(5, reps)
    allocate(x(n_elems), y(n_elems), times(nrep))
    a = 1.000001_dp
    b = 0.125_dp
    do i = 1, n_elems
      x(i) = real(mod(i, 997), dp) * 1.0e-3_dp
      y(i) = 0.0_dp
    end do
    call fma_apply(a, x, b, y, n_elems)
    sink = y(max(1, n_elems / 2))
    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    chk = 0.0_dp
    do r = 1, nrep
      a = 1.000001_dp + 1.0e-6_dp * real(r, dp)
      call system_clock(c0)
      call fma_apply(a, x, b, y, n_elems)
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
      chk = chk + y(1) + y(n_elems / 2) + y(n_elems)
      x(1 + mod(r * 257, n_elems)) = x(1 + mod(r * 257, n_elems)) + 1.0e-6_dp * chk
    end do
    sink = chk
    if (sink < -1.0e30_dp) y(1) = sink
    call sort_dp(times, nrep)
    gflops_med = (2.0_dp * real(n_elems, dp) * 1.0e-9_dp) / times((nrep + 1) / 2)
    gflops_min = (2.0_dp * real(n_elems, dp) * 1.0e-9_dp) / times(nrep)
    gflops_max = (2.0_dp * real(n_elems, dp) * 1.0e-9_dp) / times(1)
    deallocate(x, y, times)
  end subroutine measure_fma_gflops

  !> Pure in-register real32 FMA kernel: 6 independent 8-element SIMD vectors
  !> (48 lanes = 96 FLOPs/iter, 14 live SIMD regs on SSE2/NEON and 8 on AVX2).
  !> Factored into a single-loop subroutine so compiler loop-interchange cannot
  !> collapse it into a serial chain.
  pure subroutine fma_peak_kernel_f32(v, m_val, c_val, niters)
    integer, intent(in) :: niters
    real(sp), intent(inout) :: v(8, 6)
    real(sp), intent(in) :: m_val, c_val
    real(sp) :: r0(8), r1(8), r2(8), r3(8), r4(8), r5(8)
    integer :: it

    r0 = v(:, 1); r1 = v(:, 2); r2 = v(:, 3)
    r3 = v(:, 4); r4 = v(:, 5); r5 = v(:, 6)
    do it = 1, niters
      r0 = r0 * m_val + c_val; r1 = r1 * m_val + c_val; r2 = r2 * m_val + c_val
      r3 = r3 * m_val + c_val; r4 = r4 * m_val + c_val; r5 = r5 * m_val + c_val
    end do
    v(:, 1) = r0; v(:, 2) = r1; v(:, 3) = r2
    v(:, 4) = r3; v(:, 5) = r4; v(:, 6) = r5
  end subroutine fma_peak_kernel_f32

  !> Pure in-register real64 FMA kernel: 6 independent 4-element SIMD vectors
  !> (24 lanes = 48 FLOPs/iter, 14 live SIMD regs on SSE2/NEON and 8 on AVX2).
  pure subroutine fma_peak_kernel_f64(v, m_val, c_val, niters)
    integer, intent(in) :: niters
    real(dp), intent(inout) :: v(4, 6)
    real(dp), intent(in) :: m_val, c_val
    real(dp) :: r0(4), r1(4), r2(4), r3(4), r4(4), r5(4)
    integer :: it

    r0 = v(:, 1); r1 = v(:, 2); r2 = v(:, 3)
    r3 = v(:, 4); r4 = v(:, 5); r5 = v(:, 6)
    do it = 1, niters
      r0 = r0 * m_val + c_val; r1 = r1 * m_val + c_val; r2 = r2 * m_val + c_val
      r3 = r3 * m_val + c_val; r4 = r4 * m_val + c_val; r5 = r5 * m_val + c_val
    end do
    v(:, 1) = r0; v(:, 2) = r1; v(:, 3) = r2
    v(:, 4) = r3; v(:, 5) = r4; v(:, 6) = r5
  end subroutine fma_peak_kernel_f64

  !> In-register real32 multiply-add compute roof microkernel (issue #124).
  !> Bounded contraction m = -0.99999 keeps values near 0.5 with zero overflow
  !> or underflow under strict FPE traps.
  subroutine measure_fma_peak_f32_gflops(reps, gflops_med, gflops_min, gflops_max)
    integer, intent(in) :: reps
    real(dp), intent(out) :: gflops_med, gflops_min, gflops_max
    integer, parameter :: N_ITERS = 400000
    real(sp) :: v(8, 6), m_val, c_val, chk
    real(sp), volatile :: sink
    real(dp), allocatable :: times(:)
    integer(i64) :: t0, t1, crate
    integer :: r, j, k, nrep
    real(dp) :: flops_rep

    nrep = max(5, reps)
    allocate(times(nrep))
    do j = 1, 6
      do k = 1, 8
        v(k, j) = 0.40_sp + 0.01_sp * real(k, sp) + 0.02_sp * real(j, sp)
      end do
    end do
    m_val = -0.99999_sp
    c_val = 1.0_sp

    ! Warm-up pass (excluded from timing).
    call fma_peak_kernel_f32(v, m_val, c_val, 2000)
    sink = sum(v)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    chk = 0.0_sp
    do r = 1, nrep
      m_val = -0.99999_sp + 1.0e-7_sp * real(r, sp)
      c_val = 1.0_sp + 1.0e-4_sp * real(r, sp)
      do j = 1, 6
        do k = 1, 8
          v(k, j) = 0.40_sp + 0.01_sp * real(k, sp) + 0.02_sp * real(j, sp) + 1.0e-3_sp * real(r, sp)
        end do
      end do
      call system_clock(t0)
      call fma_peak_kernel_f32(v, m_val, c_val, N_ITERS)
      call system_clock(t1)
      times(r) = max(1.0e-9_dp, real(t1 - t0, dp) / real(crate, dp))
      chk = chk + sum(v)
    end do
    sink = chk
    if (sink < -1.0e30_sp) v(1, 1) = sink

    call sort_dp(times, nrep)
    flops_rep = 2.0_dp * 48.0_dp * real(N_ITERS, dp)
    gflops_med = (flops_rep * 1.0e-9_dp) / times((nrep + 1) / 2)
    gflops_min = (flops_rep * 1.0e-9_dp) / times(nrep)
    gflops_max = (flops_rep * 1.0e-9_dp) / times(1)
    deallocate(times)
  end subroutine measure_fma_peak_f32_gflops

  !> In-register real64 multiply-add compute roof microkernel (issue #124).
  subroutine measure_fma_peak_f64_gflops(reps, gflops_med, gflops_min, gflops_max)
    integer, intent(in) :: reps
    real(dp), intent(out) :: gflops_med, gflops_min, gflops_max
    integer, parameter :: N_ITERS = 400000
    real(dp) :: v(4, 6), m_val, c_val, chk
    real(dp), volatile :: sink
    real(dp), allocatable :: times(:)
    integer(i64) :: t0, t1, crate
    integer :: r, j, k, nrep
    real(dp) :: flops_rep

    nrep = max(5, reps)
    allocate(times(nrep))
    do j = 1, 6
      do k = 1, 4
        v(k, j) = 0.40_dp + 0.01_dp * real(k, dp) + 0.02_dp * real(j, dp)
      end do
    end do
    m_val = -0.99999_dp
    c_val = 1.0_dp

    call fma_peak_kernel_f64(v, m_val, c_val, 2000)
    sink = sum(v)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    chk = 0.0_dp
    do r = 1, nrep
      m_val = -0.99999_dp + 1.0e-7_dp * real(r, dp)
      c_val = 1.0_dp + 1.0e-4_dp * real(r, dp)
      do j = 1, 6
        do k = 1, 4
          v(k, j) = 0.40_dp + 0.01_dp * real(k, dp) + 0.02_dp * real(j, dp) + 1.0e-3_dp * real(r, dp)
        end do
      end do
      call system_clock(t0)
      call fma_peak_kernel_f64(v, m_val, c_val, N_ITERS)
      call system_clock(t1)
      times(r) = max(1.0e-9_dp, real(t1 - t0, dp) / real(crate, dp))
      chk = chk + sum(v)
    end do
    sink = chk
    if (sink < -1.0e30_dp) v(1, 1) = sink

    call sort_dp(times, nrep)
    flops_rep = 2.0_dp * 24.0_dp * real(N_ITERS, dp)
    gflops_med = (flops_rep * 1.0e-9_dp) / times((nrep + 1) / 2)
    gflops_min = (flops_rep * 1.0e-9_dp) / times(nrep)
    gflops_max = (flops_rep * 1.0e-9_dp) / times(1)
    deallocate(times)
  end subroutine measure_fma_peak_f64_gflops

  !> Parallel / offloadable STREAM-like triad kernel using Fortran 2018 do concurrent.
  !> Runs multi-pass resident ping-pong sweeps inside the timed window with zero host
  !> array touches between reps, accurately measuring multi-core CPU and GPU HBM/DRAM BW.
  subroutine measure_triad_dc_gbs(n_elems, reps, gbs_med, gbs_min, gbs_max)
    integer, intent(in) :: n_elems, reps
    real(dp), intent(out) :: gbs_med, gbs_min, gbs_max
    real(dp), allocatable :: a(:), b(:), c(:)
    real(dp), allocatable :: times(:)
    real(dp) :: scalar, s_k
    real(dp), volatile :: sink
    integer(i64) :: c0, c1, crate
    integer :: i, r, k, nrep, n_inner

    nrep = max(5, reps)
    n_inner = merge(8, 2, n_elems >= 500000)
    allocate(a(n_elems), b(n_elems), c(n_elems), times(nrep))
    scalar = 1.000001_dp
    do concurrent (i = 1:n_elems)
      b(i) = real(mod(i, 997), dp) * 1.0e-3_dp
      c(i) = real(mod(i * 7, 991), dp) * 1.0e-3_dp
      a(i) = 0.0_dp
    end do

    ! Warm-up passes (excluded from timing, ensures device residency before c0).
    do concurrent (i = 1:n_elems)
      a(i) = b(i) + scalar * c(i)
    end do
    do concurrent (i = 1:n_elems)
      b(i) = a(i) - scalar * c(i)
    end do

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nrep
      scalar = 1.000001_dp + 1.0e-6_dp * real(r, dp)
      call system_clock(c0)
      do k = 1, n_inner
        s_k = merge(scalar, -scalar, mod(k, 2) == 1)
        if (mod(k, 2) == 1) then
          do concurrent (i = 1:n_elems)
            a(i) = b(i) + s_k * c(i)
          end do
        else
          do concurrent (i = 1:n_elems)
            b(i) = a(i) + s_k * c(i)
          end do
        end if
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do
    sink = a(1) + b(max(1, n_elems / 2)) + a(n_elems)
    if (sink < -1.0e30_dp) a(1) = sink

    call sort_dp(times, nrep)
    gbs_med = (24.0_dp * real(n_elems, dp) * real(n_inner, dp) * 1.0e-9_dp) / times((nrep + 1) / 2)
    gbs_min = (24.0_dp * real(n_elems, dp) * real(n_inner, dp) * 1.0e-9_dp) / times(nrep)
    gbs_max = (24.0_dp * real(n_elems, dp) * real(n_inner, dp) * 1.0e-9_dp) / times(1)
    deallocate(a, b, c, times)
  end subroutine measure_triad_dc_gbs

  !> Classify the compiled execution target from compiler_options() (or an explicit
  !> options string for deterministic unit testing).
  pure subroutine swirlmark_detect_target(target_id, target_label, opts_override)
    character(len=*), intent(out) :: target_id, target_label
    character(len=*), intent(in), optional :: opts_override
    character(len=:), allocatable :: raw, low
    integer :: i, ic

    if (present(opts_override)) then
      raw = trim(opts_override)
    else
      raw = compiler_options()
    end if
    allocate(character(len=len(raw)) :: low)
    do i = 1, len(raw)
      ic = iachar(raw(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else
        low(i:i) = raw(i:i)
      end if
    end do

    if (index(low, 'offload-arch=gfx') > 0 .or. &
        (index(low, 'fdo-concurrent=device') > 0 .and. index(low, 'amdgcn') > 0)) then
      target_id    = 'gpu-amd'
      target_label = 'AMD GPU Offload'
    else if (index(low, 'stdpar=gpu') > 0 .or. index(low, '-gpu=') > 0 .or. &
             index(low, 'offload-arch=sm_') > 0 .or. index(low, 'nvptx') > 0) then
      target_id    = 'gpu-nvidia'
      target_label = 'NVIDIA GPU Offload'
    else if (index(low, 'fdo-concurrent=device') > 0 .or. &
             index(low, 'fdo-concurrent-to-openmp=device') > 0 .or. &
             index(low, 'fopenmp-targets') > 0 .or. &
             index(low, 'offload-arch=') > 0) then
      target_id    = 'gpu'
      target_label = 'GPU Offload'
    else if (index(low, 'fdo-concurrent=host') > 0 .or. &
             index(low, 'fdo-concurrent-to-openmp=host') > 0 .or. &
             index(low, 'stdpar=multicore') > 0 .or. &
             index(low, 'ftree-parallelize-loops') > 0) then
      target_id    = 'cpu-mp'
      target_label = 'CPU Multi-Core'
    else
      target_id    = 'cpu-1t'
      target_label = 'CPU Single-Core'
    end if
  end subroutine swirlmark_detect_target

  !> Run all 3 variants in both real32 and real64 on one (nx, ny, steps) case.
  !> Returns 6 rows: (loop/array/concurrent) x (f32, f64), plus validation receipts.
  subroutine run_bench_case(nx, ny, steps, n_sor, reps, triad_gbs, rows, st)
    integer, intent(in) :: nx, ny, steps, n_sor, reps
    real(dp), intent(in) :: triad_gbs
    type(bench_row_t), intent(out) :: rows(6)
    type(status_t), intent(out) :: st
    real(dp), allocatable :: ref_p64(:, :), ref_p32_as64(:, :), got_p64(:, :)
    real(dp) :: ref64_nrm, ref32_nrm, drift_32_64
    integer :: vid, nrep

    st = status_ok()
    if (nx < 8 .or. ny < 8 .or. mod(nx, 2) /= 0 .or. mod(ny, 2) /= 0 .or. &
        steps < 1 .or. n_sor < 1) then
      st = status_fail(STAT_INVALID_ARG, 'run_bench_case: need even nx,ny >= 8 and steps,n_sor >= 1')
      return
    end if
    nrep = max(5, reps)
    allocate(ref_p64(nx, ny), ref_p32_as64(nx, ny), got_p64(nx, ny))

    ! Run Float64 variants first so ref_p64 is available for Float32-vs-Float64 drift.
    do vid = 1, NUM_VARIANTS
      call time_variant_f64(vid, nx, ny, steps, n_sor, nrep, triad_gbs, &
           rows(3 + vid), got_p64)
      if (vid == VAR_LOOP) then
        ref_p64 = got_p64
        ref64_nrm = max(sqrt(pairwise_sum2d_dp(ref_p64 * ref_p64)), 1.0e-30_dp)
        rows(3 + vid)%rel_l2_vs_loop = 0.0_dp
        rows(3 + vid)%rel_l2_vs_f64 = 0.0_dp
        rows(3 + vid)%valid = .true.
      else
        rows(3 + vid)%rel_l2_vs_loop = &
             sqrt(pairwise_sum2d_dp((got_p64 - ref_p64)**2)) / ref64_nrm
        rows(3 + vid)%rel_l2_vs_f64 = rows(3 + vid)%rel_l2_vs_loop
        rows(3 + vid)%valid = (rows(3 + vid)%rel_l2_vs_loop <= 1.0e-12_dp)
      end if
    end do

    ! Run Float32 variants and record both cross-variant drift and Float32-vs-Float64 drift.
    do vid = 1, NUM_VARIANTS
      call time_variant_f32(vid, nx, ny, steps, n_sor, nrep, triad_gbs, &
           rows(vid), got_p64)
      drift_32_64 = sqrt(pairwise_sum2d_dp((got_p64 - ref_p64)**2)) / ref64_nrm
      rows(vid)%rel_l2_vs_f64 = drift_32_64
      if (vid == VAR_LOOP) then
        ref_p32_as64 = got_p64
        ref32_nrm = max(sqrt(pairwise_sum2d_dp(ref_p32_as64 * ref_p32_as64)), 1.0e-30_dp)
        rows(vid)%rel_l2_vs_loop = 0.0_dp
        rows(vid)%valid = (drift_32_64 <= 1.0e-3_dp)
      else
        rows(vid)%rel_l2_vs_loop = &
             sqrt(pairwise_sum2d_dp((got_p64 - ref_p32_as64)**2)) / ref32_nrm
        rows(vid)%valid = (rows(vid)%rel_l2_vs_loop <= &
             max(1.0e-5_dp, 2.5_dp * max(drift_32_64, rows(VAR_LOOP)%rel_l2_vs_f64)) .and. &
             drift_32_64 <= 1.0e-3_dp)
      end if
    end do

    deallocate(ref_p64, ref_p32_as64, got_p64)
  end subroutine run_bench_case

  !> Run all 3 variants of the Wave 6 D2Q9 + D2Q5 thermal LBM kernel in f32 and f64.
  !> Reports MLUPS in median_mcups, ns/cell, modeled 112/224 B/cell GB/s, %BW, and drift.
  subroutine run_lbm_bench_case(nx, ny, steps, reps, triad_gbs, rows, st)
    integer, intent(in) :: nx, ny, steps, reps
    real(dp), intent(in) :: triad_gbs
    type(bench_row_t), intent(out) :: rows(6)
    type(status_t), intent(out) :: st
    real(dp), allocatable :: ref_f64(:, :, :), ref_g64(:, :, :)
    real(dp), allocatable :: ref_f32(:, :, :), ref_g32(:, :, :)
    real(dp), allocatable :: got_f(:, :, :), got_g(:, :, :)
    real(dp) :: nrm64, nrm32, diff64, diff32
    integer :: vid, nrep, q

    st = status_ok()
    if (nx < 8 .or. ny < 8 .or. steps < 1) then
      st = status_fail(STAT_INVALID_ARG, 'run_lbm_bench_case: need nx,ny >= 8 and steps >= 1')
      return
    end if
    nrep = max(5, reps)
    allocate(ref_f64(nx, ny, 0:8), ref_g64(nx, ny, 0:4))
    allocate(ref_f32(nx, ny, 0:8), ref_g32(nx, ny, 0:4))
    allocate(got_f(nx, ny, 0:8), got_g(nx, ny, 0:4))

    do vid = 1, NUM_VARIANTS
      call time_lbm_f64(vid, nx, ny, steps, nrep, triad_gbs, rows(3 + vid), got_f, got_g)
      if (vid == VAR_LOOP) then
        ref_f64 = got_f; ref_g64 = got_g
        nrm64 = 0.0_dp
        do q = 0, 8; nrm64 = nrm64 + pairwise_sum2d_dp(ref_f64(:, :, q)**2); end do
        do q = 0, 4; nrm64 = nrm64 + pairwise_sum2d_dp(ref_g64(:, :, q)**2); end do
        nrm64 = max(sqrt(nrm64), 1.0e-30_dp)
        rows(3 + vid)%rel_l2_vs_loop = 0.0_dp
        rows(3 + vid)%rel_l2_vs_f64 = 0.0_dp
        rows(3 + vid)%valid = .true.
      else
        diff64 = 0.0_dp
        do q = 0, 8; diff64 = diff64 + pairwise_sum2d_dp((got_f(:, :, q) - ref_f64(:, :, q))**2); end do
        do q = 0, 4; diff64 = diff64 + pairwise_sum2d_dp((got_g(:, :, q) - ref_g64(:, :, q))**2); end do
        rows(3 + vid)%rel_l2_vs_loop = sqrt(diff64) / nrm64
        rows(3 + vid)%rel_l2_vs_f64 = rows(3 + vid)%rel_l2_vs_loop
        rows(3 + vid)%valid = (rows(3 + vid)%rel_l2_vs_loop <= 1.0e-12_dp)
      end if
    end do

    do vid = 1, NUM_VARIANTS
      call time_lbm_f32(vid, nx, ny, steps, nrep, triad_gbs, rows(vid), got_f, got_g)
      diff64 = 0.0_dp
      do q = 0, 8; diff64 = diff64 + pairwise_sum2d_dp((got_f(:, :, q) - ref_f64(:, :, q))**2); end do
      do q = 0, 4; diff64 = diff64 + pairwise_sum2d_dp((got_g(:, :, q) - ref_g64(:, :, q))**2); end do
      rows(vid)%rel_l2_vs_f64 = sqrt(diff64) / nrm64
      if (vid == VAR_LOOP) then
        ref_f32 = got_f; ref_g32 = got_g
        nrm32 = 0.0_dp
        do q = 0, 8; nrm32 = nrm32 + pairwise_sum2d_dp(ref_f32(:, :, q)**2); end do
        do q = 0, 4; nrm32 = nrm32 + pairwise_sum2d_dp(ref_g32(:, :, q)**2); end do
        nrm32 = max(sqrt(nrm32), 1.0e-30_dp)
        rows(vid)%rel_l2_vs_loop = 0.0_dp
        rows(vid)%valid = (rows(vid)%rel_l2_vs_f64 <= 1.0e-3_dp)
      else
        diff32 = 0.0_dp
        do q = 0, 8; diff32 = diff32 + pairwise_sum2d_dp((got_f(:, :, q) - ref_f32(:, :, q))**2); end do
        do q = 0, 4; diff32 = diff32 + pairwise_sum2d_dp((got_g(:, :, q) - ref_g32(:, :, q))**2); end do
        rows(vid)%rel_l2_vs_loop = sqrt(diff32) / nrm32
        rows(vid)%valid = (rows(vid)%rel_l2_vs_loop <= 1.0e-5_dp .and. &
             rows(vid)%rel_l2_vs_f64 <= 1.0e-3_dp)
      end if
    end do

    deallocate(ref_f64, ref_g64, ref_f32, ref_g32, got_f, got_g)
  end subroutine run_lbm_bench_case

  subroutine init_lbm_bench_dp(f, g, nx, ny)
    integer, intent(in) :: nx, ny
    real(dp), intent(out) :: f(nx, ny, 0:8), g(nx, ny, 0:4)
    integer :: i, j
    real(dp) :: kx, ky, x, y, ux0, uy0, rho0, t0, u2, bu, ux3, uy3, uxp, uxm
    real(dp), parameter :: W0 = 4.0_dp / 9.0_dp, WA = 1.0_dp / 9.0_dp, WD = 1.0_dp / 36.0_dp
    real(dp), parameter :: T0W = 1.0_dp / 3.0_dp, TAW = 1.0_dp / 6.0_dp

    kx = 2.0_dp * PI_DP / real(nx, dp)
    ky = 2.0_dp * PI_DP / real(ny, dp)
    do concurrent (j = 1:ny, i = 1:nx) local(x, y, ux0, uy0, rho0, t0, u2, bu, ux3, uy3, uxp, uxm)
      y = (real(j, dp) - 0.5_dp) * ky
      x = (real(i, dp) - 0.5_dp) * kx
      ux0 = -0.04_dp * cos(x) * sin(y)
      uy0 =  0.04_dp * sin(x) * cos(y)
      rho0 = 1.0_dp - 0.75_dp * 0.0016_dp * (cos(2.0_dp * x) + cos(2.0_dp * y))
      t0 = 0.5_dp + 0.3_dp * sin(x) * cos(y)
      u2 = 1.5_dp * (ux0 * ux0 + uy0 * uy0)
      bu = 1.0_dp - u2
      ux3 = 3.0_dp * ux0; uy3 = 3.0_dp * uy0
      uxp = ux3 + uy3;    uxm = ux3 - uy3
      f(i, j, 0) = W0 * rho0 * bu
      f(i, j, 1) = WA * rho0 * (bu + ux3 + 0.5_dp * ux3 * ux3)
      f(i, j, 2) = WA * rho0 * (bu + uy3 + 0.5_dp * uy3 * uy3)
      f(i, j, 3) = WA * rho0 * (bu - ux3 + 0.5_dp * ux3 * ux3)
      f(i, j, 4) = WA * rho0 * (bu - uy3 + 0.5_dp * uy3 * uy3)
      f(i, j, 5) = WD * rho0 * (bu + uxp + 0.5_dp * uxp * uxp)
      f(i, j, 6) = WD * rho0 * (bu - uxm + 0.5_dp * uxm * uxm)
      f(i, j, 7) = WD * rho0 * (bu - uxp + 0.5_dp * uxp * uxp)
      f(i, j, 8) = WD * rho0 * (bu + uxm + 0.5_dp * uxm * uxm)
      g(i, j, 0) = T0W * t0
      g(i, j, 1) = TAW * t0 * (1.0_dp + ux3)
      g(i, j, 2) = TAW * t0 * (1.0_dp + uy3)
      g(i, j, 3) = TAW * t0 * (1.0_dp - ux3)
      g(i, j, 4) = TAW * t0 * (1.0_dp - uy3)
    end do
  end subroutine init_lbm_bench_dp

  subroutine time_lbm_f32(vid, nx, ny, steps, nrep, triad_gbs, row, f_out64, g_out64)
    integer, intent(in) :: vid, nx, ny, steps, nrep
    real(dp), intent(in) :: triad_gbs
    type(bench_row_t), intent(out) :: row
    real(dp), intent(out) :: f_out64(nx, ny, 0:8), g_out64(nx, ny, 0:4)
    real(dp), allocatable :: f0_dp(:, :, :), g0_dp(:, :, :)
    real(sp), allocatable :: f(:, :, :), fn(:, :, :), g(:, :, :), gn(:, :, :)
    real(sp), allocatable :: qb0(:, :, :), qb(:, :, :)
    real(dp), allocatable :: times(:)
    real(sp) :: itf, itt, ga
    integer(i64) :: c0, c1, crate
    integer :: r, s, ldx, i, j, p
    real(dp) :: cells_total
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    logical :: is_gpu

    allocate(f0_dp(nx, ny, 0:8), g0_dp(nx, ny, 0:4))
    allocate(times(nrep))
    call init_lbm_bench_dp(f0_dp, g0_dp, nx, ny)
    itf = 1.0_sp / 0.75_sp
    itt = 1.0_sp / 0.80_sp
    ga  = 1.0e-4_sp

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64

    if (vid == VAR_CONCURRENT) then
      call swirlmark_detect_target(tgt_id, tgt_lbl)
      is_gpu = (tgt_id(1:3) == 'gpu')
      ldx = lbm_bundled_ldx(nx)
      allocate(qb0(ldx, 0:13, ny), qb(ldx, 0:13, ny))
      qb0 = 0.0_sp; qb = 0.0_sp
      do concurrent (j = 1:ny, i = 1:nx) local(p)
        do p = 0, 8
          qb0(i, p, j) = real(f0_dp(i, j, p), sp)
        end do
        do p = 0, 4
          qb0(i, 9 + p, j) = real(g0_dp(i, j, p), sp)
        end do
      end do
      do concurrent (j = 1:ny, p = 0:13, i = 1:nx)
        qb(i, p, j) = qb0(i, p, j)
      end do
      ! Warm-up both Odd and Even AA kernels (excluded from timing).
      call lbm_bench_step_aa_sp(qb, nx, ny, ldx, itf, itt, ga, .true., is_gpu)
      call lbm_bench_step_aa_sp(qb, nx, ny, ldx, itf, itt, ga, .false., is_gpu)
      do r = 1, nrep
        do concurrent (j = 1:ny, p = 0:13, i = 1:nx)
          qb(i, p, j) = qb0(i, p, j)
        end do
        call system_clock(c0)
        do s = 1, steps
          call lbm_bench_step_aa_sp(qb, nx, ny, ldx, itf, itt, ga, mod(s, 2) == 1, is_gpu)
        end do
        call system_clock(c1)
        times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
      end do
      call lbm_aa_unpack_dp(qb, f_out64, g_out64, nx, ny, ldx, mod(steps, 2) == 1)
      row%checksum = bit_checksum_sp(qb(1:nx, 0, 1:ny))
      deallocate(qb0, qb)
    else
      allocate(f(nx, ny, 0:8), fn(nx, ny, 0:8), g(nx, ny, 0:4), gn(nx, ny, 0:4))
      ! Warm-up (excluded from timing).
      f = real(f0_dp, sp); g = real(g0_dp, sp)
      call lbm_bench_step_sp(f, fn, g, gn, nx, ny, itf, itt, ga, vid)

      do r = 1, nrep
        f = real(f0_dp, sp); g = real(g0_dp, sp)
        call system_clock(c0)
        do s = 1, steps
          if (mod(s, 2) == 1) then
            call lbm_bench_step_sp(f, fn, g, gn, nx, ny, itf, itt, ga, vid)
          else
            call lbm_bench_step_sp(fn, f, gn, g, nx, ny, itf, itt, ga, vid)
          end if
        end do
        call system_clock(c1)
        times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
      end do

      if (mod(steps, 2) == 1) then
        f_out64 = real(fn, dp); g_out64 = real(gn, dp)
        row%checksum = bit_checksum_sp(fn(:, :, 0))
      else
        f_out64 = real(f, dp); g_out64 = real(g, dp)
        row%checksum = bit_checksum_sp(f(:, :, 0))
      end if
      deallocate(f, fn, g, gn)
    end if

    call sort_dp(times, nrep)
    cells_total = real(nx, dp) * real(ny, dp) * real(steps, dp)
    row%variant = variant_name(vid)
    row%solver = 'lbm_d2q9_d2q5'
    row%prec_bits = PREC_F32
    row%nx = nx; row%ny = ny; row%steps = steps; row%n_sor = 0; row%reps = nrep
    row%modeled_b_cell = 112
    row%median_s = times((nrep + 1) / 2)
    row%min_s = times(1); row%max_s = times(nrep)
    row%median_mcups = (cells_total * 1.0e-6_dp) / row%median_s
    row%min_mcups = (cells_total * 1.0e-6_dp) / row%max_s
    row%max_mcups = (cells_total * 1.0e-6_dp) / row%min_s
    row%ns_per_cell = (row%median_s * 1.0e9_dp) / cells_total
    row%est_gbs = (real(row%modeled_b_cell, dp) * cells_total * 1.0e-9_dp) / row%median_s
    row%triad_gbs = triad_gbs
    row%bw_frac = row%est_gbs / max(triad_gbs, 1.0e-9_dp)
    deallocate(f0_dp, g0_dp, times)
  end subroutine time_lbm_f32

  subroutine time_lbm_f64(vid, nx, ny, steps, nrep, triad_gbs, row, f_out64, g_out64)
    integer, intent(in) :: vid, nx, ny, steps, nrep
    real(dp), intent(in) :: triad_gbs
    type(bench_row_t), intent(out) :: row
    real(dp), intent(out) :: f_out64(nx, ny, 0:8), g_out64(nx, ny, 0:4)
    real(dp), allocatable :: f0_dp(:, :, :), g0_dp(:, :, :)
    real(dp), allocatable :: f(:, :, :), fn(:, :, :), g(:, :, :), gn(:, :, :)
    real(dp), allocatable :: times(:)
    real(dp) :: itf, itt, ga, cells_total
    integer(i64) :: c0, c1, crate
    integer :: r, s

    allocate(f0_dp(nx, ny, 0:8), g0_dp(nx, ny, 0:4))
    allocate(f(nx, ny, 0:8), fn(nx, ny, 0:8), g(nx, ny, 0:4), gn(nx, ny, 0:4))
    allocate(times(nrep))
    call init_lbm_bench_dp(f0_dp, g0_dp, nx, ny)
    itf = 1.0_dp / 0.75_dp
    itt = 1.0_dp / 0.80_dp
    ga  = 1.0e-4_dp

    f = f0_dp; g = g0_dp
    call lbm_bench_step_dp(f, fn, g, gn, nx, ny, itf, itt, ga, vid)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nrep
      f = f0_dp; g = g0_dp
      call system_clock(c0)
      do s = 1, steps
        if (mod(s, 2) == 1) then
          call lbm_bench_step_dp(f, fn, g, gn, nx, ny, itf, itt, ga, vid)
        else
          call lbm_bench_step_dp(fn, f, gn, g, nx, ny, itf, itt, ga, vid)
        end if
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    if (mod(steps, 2) == 1) then
      f_out64 = fn; g_out64 = gn
      row%checksum = bit_checksum_dp(fn(:, :, 0))
    else
      f_out64 = f; g_out64 = g
      row%checksum = bit_checksum_dp(f(:, :, 0))
    end if

    call sort_dp(times, nrep)
    cells_total = real(nx, dp) * real(ny, dp) * real(steps, dp)
    row%variant = variant_name(vid)
    row%solver = 'lbm_d2q9_d2q5'
    row%prec_bits = PREC_F64
    row%nx = nx; row%ny = ny; row%steps = steps; row%n_sor = 0; row%reps = nrep
    row%modeled_b_cell = 224
    row%median_s = times((nrep + 1) / 2)
    row%min_s = times(1); row%max_s = times(nrep)
    row%median_mcups = (cells_total * 1.0e-6_dp) / row%median_s
    row%min_mcups = (cells_total * 1.0e-6_dp) / row%max_s
    row%max_mcups = (cells_total * 1.0e-6_dp) / row%min_s
    row%ns_per_cell = (row%median_s * 1.0e9_dp) / cells_total
    row%est_gbs = (real(row%modeled_b_cell, dp) * cells_total * 1.0e-9_dp) / row%median_s
    row%triad_gbs = triad_gbs
    row%bw_frac = row%est_gbs / max(triad_gbs, 1.0e-9_dp)
    deallocate(f0_dp, g0_dp, f, fn, g, gn, times)
  end subroutine time_lbm_f64

  !> Time one real32 variant (warm-up + nrep timed repetitions, 64-bit system_clock).
  subroutine time_variant_f32(vid, nx, ny, steps, n_sor, nrep, triad_gbs, row, p_final64)
    integer, intent(in) :: vid, nx, ny, steps, n_sor, nrep
    real(dp), intent(in) :: triad_gbs
    type(bench_row_t), intent(out) :: row
    real(dp), intent(out) :: p_final64(nx, ny)
    real(sp), allocatable :: u(:, :), v(:, :), p(:, :), div(:, :), q(:, :), q_tmp(:, :)
    real(sp), allocatable :: pr(:, :), pb(:, :), dr(:, :), db(:, :)
    real(sp), allocatable :: p_rb(:, :, :), p_rb2(:, :, :), d_rb(:, :, :)
    real(dp), allocatable :: times(:)
    real(sp) :: h, dt, omega, d_diff
    integer(i64) :: c0, c1, crate
    integer :: r, s, ldx_rb
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    logical :: use_dm

    allocate(u(0:nx, ny), v(nx, 0:ny), p(nx, ny), div(nx, ny), q(nx, ny), q_tmp(nx, ny))
    allocate(times(nrep))
    call swirlmark_detect_target(tgt_id, tgt_lbl)
    use_dm = (vid == VAR_CONCURRENT .and. &
              (trim(tgt_id) == 'cpu-1t' .or. trim(tgt_id) == 'cpu-mp') .and. ny >= 48)
    ldx_rb = lbm_bundled_ldx(nx / 2)
    if (use_dm) then
      allocate(pr(nx / 2, ny), pb(nx / 2, ny), dr(nx / 2, ny), db(nx / 2, ny))
    else if (vid == VAR_CONCURRENT) then
      allocate(p_rb(ldx_rb, 0:1, ny), p_rb2(ldx_rb, 0:1, ny), d_rb(ldx_rb, 0:1, ny))
    end if
    h = 1.0_sp / real(ny, sp)
    dt = 0.01_sp
    d_diff = 0.05_sp
    omega = real(2.0_dp / (1.0_dp + sin(PI_DP / real(max(nx, ny), dp))), sp)

    ! Warm-up run (excluded from timing).
    call init_bench_fields_f32(u, v, p, q, nx, ny, h)
    if (use_dm) then
      call steps_diamond_dc_f32(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, omega, n_sor, 1)
    else if (vid == VAR_CONCURRENT) then
      call steps_dc_f32(u, v, p, q, q_tmp, p_rb, p_rb2, d_rb, ldx_rb, nx, ny, h, dt, d_diff, omega, n_sor, 1)
    else
      call step_f32(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, omega, n_sor)
    end if

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nrep
      call init_bench_fields_f32(u, v, p, q, nx, ny, h)
      call system_clock(c0)
      if (use_dm) then
        call steps_diamond_dc_f32(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, omega, n_sor, steps)
      else if (vid == VAR_CONCURRENT) then
        call steps_dc_f32(u, v, p, q, q_tmp, p_rb, p_rb2, d_rb, ldx_rb, nx, ny, h, dt, d_diff, omega, n_sor, steps)
      else
        do s = 1, steps
          call step_f32(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, omega, n_sor)
        end do
      end if
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    p_final64 = real(p, dp) + real(q, dp)
    call fill_row_metrics(row, vid, PREC_F32, nx, ny, steps, n_sor, nrep, &
         triad_gbs, times, bit_checksum_sp(p, bit_checksum_sp(q)))
    if (allocated(pr)) deallocate(pr, pb, dr, db)
    if (allocated(p_rb)) deallocate(p_rb, p_rb2, d_rb)
    deallocate(u, v, p, div, q, q_tmp, times)
  end subroutine time_variant_f32

  !> Time one real64 variant (warm-up + nrep timed repetitions, 64-bit system_clock).
  subroutine time_variant_f64(vid, nx, ny, steps, n_sor, nrep, triad_gbs, row, p_final64)
    integer, intent(in) :: vid, nx, ny, steps, n_sor, nrep
    real(dp), intent(in) :: triad_gbs
    type(bench_row_t), intent(out) :: row
    real(dp), intent(out) :: p_final64(nx, ny)
    real(dp), allocatable :: u(:, :), v(:, :), p(:, :), div(:, :), q(:, :), q_tmp(:, :)
    real(dp), allocatable :: pr(:, :), pb(:, :), dr(:, :), db(:, :)
    real(dp), allocatable :: times(:)
    real(dp) :: h, dt, omega, d_diff
    integer(i64) :: c0, c1, crate
    integer :: r, s
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    logical :: use_dm

    allocate(u(0:nx, ny), v(nx, 0:ny), p(nx, ny), div(nx, ny), q(nx, ny), q_tmp(nx, ny))
    allocate(times(nrep))
    if (vid == VAR_CONCURRENT) allocate(pr(nx / 2, ny), pb(nx / 2, ny), dr(nx / 2, ny), db(nx / 2, ny))
    call swirlmark_detect_target(tgt_id, tgt_lbl)
    use_dm = (vid == VAR_CONCURRENT .and. &
              (trim(tgt_id) == 'cpu-1t' .or. trim(tgt_id) == 'cpu-mp') .and. ny >= 48)
    h = 1.0_dp / real(ny, dp)
    dt = 0.01_dp
    d_diff = 0.05_dp
    omega = 2.0_dp / (1.0_dp + sin(PI_DP / real(max(nx, ny), dp)))

    ! Warm-up run (excluded from timing).
    call init_bench_fields_f64(u, v, p, q, nx, ny, h)
    if (use_dm) then
      call steps_diamond_dc_f64(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, omega, n_sor, 1)
    else if (vid == VAR_CONCURRENT) then
      call steps_dc_f64(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, omega, n_sor, 1)
    else
      call step_f64(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, omega, n_sor)
    end if

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nrep
      call init_bench_fields_f64(u, v, p, q, nx, ny, h)
      call system_clock(c0)
      if (use_dm) then
        call steps_diamond_dc_f64(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, omega, n_sor, steps)
      else if (vid == VAR_CONCURRENT) then
        call steps_dc_f64(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, omega, n_sor, steps)
      else
        do s = 1, steps
          call step_f64(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, omega, n_sor)
        end do
      end if
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    p_final64 = p + q
    call fill_row_metrics(row, vid, PREC_F64, nx, ny, steps, n_sor, nrep, &
         triad_gbs, times, bit_checksum_dp(p, bit_checksum_dp(q)))
    if (allocated(pr)) deallocate(pr, pb, dr, db)
    deallocate(u, v, p, div, q, q_tmp, times)
  end subroutine time_variant_f64

  subroutine fill_row_metrics(row, vid, prec_bits, nx, ny, steps, n_sor, nrep, &
       triad_gbs, times, ck)
    type(bench_row_t), intent(out) :: row
    integer, intent(in) :: vid, prec_bits, nx, ny, steps, n_sor, nrep
    real(dp), intent(in) :: triad_gbs
    real(dp), intent(inout) :: times(nrep)
    integer(i64), intent(in) :: ck
    real(dp) :: total_cells
    integer :: elem_bytes

    call sort_dp(times, nrep)
    elem_bytes = prec_bits / 8
    total_cells = real(nx, dp) * real(ny, dp) * real(steps, dp)

    row%variant = variant_name(vid)
    write(row%solver, '(a,i0)') 'mac_rbsor', n_sor
    row%prec_bits = prec_bits
    row%nx = nx; row%ny = ny; row%steps = steps; row%n_sor = n_sor; row%reps = nrep
    ! Modeled bytes/cell/step: div(3) + n_sor*rbsor(3) + grad(5) + diff(2) = (3*n_sor + 10)*elem_bytes.
    row%modeled_b_cell = (3 * n_sor + 10) * elem_bytes
    row%median_s = times((nrep + 1) / 2)
    row%min_s = times(1)
    row%max_s = times(nrep)
    row%median_mcups = (total_cells * 1.0e-6_dp) / row%median_s
    row%min_mcups    = (total_cells * 1.0e-6_dp) / row%max_s
    row%max_mcups    = (total_cells * 1.0e-6_dp) / row%min_s
    row%ns_per_cell  = 1000.0_dp / max(row%median_mcups, 1.0e-30_dp)
    row%est_gbs      = (total_cells * real(row%modeled_b_cell, dp) * 1.0e-9_dp) / row%median_s
    row%triad_gbs    = triad_gbs
    row%bw_frac      = row%est_gbs / max(triad_gbs, 1.0e-9_dp)
    row%checksum     = ck
  end subroutine fill_row_metrics

  pure subroutine init_bench_fields_f32(u, v, p, q, nx, ny, h)
    integer, intent(in) :: nx, ny
    real(sp), intent(out) :: u(0:nx, ny), v(nx, 0:ny), p(nx, ny), q(nx, ny)
    real(sp), intent(in) :: h
    real(dp) :: h_dp, x, y
    integer :: i, j

    h_dp = real(h, dp)
    do concurrent (j = 1:ny, i = 0:nx) local(x, y)
      if (i >= 1 .and. i <= nx - 1) then
        y = (real(j, dp) - 0.5_dp) * h_dp
        x = real(i, dp) * h_dp
        u(i, j) = real(sin(PI_DP * x) * cos(PI_DP * y) + 0.15_dp * sin(2.0_dp * PI_DP * x), sp)
      else
        u(i, j) = 0.0_sp
      end if
    end do
    do concurrent (j = 0:ny, i = 1:nx) local(x, y)
      if (j >= 1 .and. j <= ny - 1) then
        y = real(j, dp) * h_dp
        x = (real(i, dp) - 0.5_dp) * h_dp
        v(i, j) = real(-cos(PI_DP * x) * sin(PI_DP * y), sp)
      else
        v(i, j) = 0.0_sp
      end if
    end do
    do concurrent (j = 1:ny, i = 1:nx) local(x, y)
      y = (real(j, dp) - 0.5_dp) * h_dp
      x = (real(i, dp) - 0.5_dp) * h_dp
      p(i, j) = 0.0_sp
      q(i, j) = real(0.5_dp + 0.5_dp * cos(PI_DP * x) * cos(PI_DP * y), sp)
    end do
  end subroutine init_bench_fields_f32

  pure subroutine init_bench_fields_f64(u, v, p, q, nx, ny, h)
    integer, intent(in) :: nx, ny
    real(dp), intent(out) :: u(0:nx, ny), v(nx, 0:ny), p(nx, ny), q(nx, ny)
    real(dp), intent(in) :: h
    real(dp) :: x, y
    integer :: i, j

    do concurrent (j = 1:ny, i = 0:nx) local(x, y)
      if (i >= 1 .and. i <= nx - 1) then
        y = (real(j, dp) - 0.5_dp) * h
        x = real(i, dp) * h
        u(i, j) = sin(PI_DP * x) * cos(PI_DP * y) + 0.15_dp * sin(2.0_dp * PI_DP * x)
      else
        u(i, j) = 0.0_dp
      end if
    end do
    do concurrent (j = 0:ny, i = 1:nx) local(x, y)
      if (j >= 1 .and. j <= ny - 1) then
        y = real(j, dp) * h
        x = (real(i, dp) - 0.5_dp) * h
        v(i, j) = -cos(PI_DP * x) * sin(PI_DP * y)
      else
        v(i, j) = 0.0_dp
      end if
    end do
    do concurrent (j = 1:ny, i = 1:nx) local(x, y)
      y = (real(j, dp) - 0.5_dp) * h
      x = (real(i, dp) - 0.5_dp) * h
      p(i, j) = 0.0_dp
      q(i, j) = 0.5_dp + 0.5_dp * cos(PI_DP * x) * cos(PI_DP * y)
    end do
  end subroutine init_bench_fields_f64

  !> One MAC divergence + n_sor red-black SOR + pressure-gradient + FTCS diffusion step (real32).
  pure subroutine step_f32(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, om, n_sor)
    integer, intent(in) :: vid, nx, ny, n_sor
    real(sp), intent(inout) :: u(0:nx, ny), v(nx, 0:ny), p(nx, ny)
    real(sp), intent(inout) :: div(nx, ny), q(nx, ny), q_tmp(nx, ny)
    real(sp), intent(in) :: h, dt, d_diff, om
    real(sp) :: inv_hdt, h2, om1, sc, s
    integer :: i, j, k, c, ist, ic, half_x

    inv_hdt = 1.0_sp / (h * dt)
    h2 = h * h
    om1 = 1.0_sp - om
    sc = dt / h
    half_x = nx / 2

    select case (vid)
    case (VAR_LOOP)
      do j = 1, ny
        do i = 1, nx
          div(i, j) = ((u(i, j) - u(i - 1, j)) + (v(i, j) - v(i, j - 1))) * inv_hdt
        end do
      end do
      do k = 1, n_sor
        do c = 0, 1
          do j = 2, ny - 1
            ist = 2 + mod(j + c, 2)
            do i = ist, nx - 1, 2
              s = p(i - 1, j) + p(i + 1, j) + p(i, j - 1) + p(i, j + 1)
              p(i, j) = om1 * p(i, j) + om * 0.25_sp * (s - h2 * div(i, j))
            end do
          end do
          call bc_p_neumann_f32(p, nx, ny)
        end do
      end do
      do j = 1, ny
        do i = 1, nx - 1
          u(i, j) = u(i, j) - sc * (p(i + 1, j) - p(i, j))
        end do
      end do
      do j = 1, ny - 1
        do i = 1, nx
          v(i, j) = v(i, j) - sc * (p(i, j + 1) - p(i, j))
        end do
      end do
      do j = 2, ny - 1
        do i = 2, nx - 1
          q_tmp(i, j) = q(i, j) + d_diff * &
               (q(i - 1, j) + q(i + 1, j) + q(i, j - 1) + q(i, j + 1) - 4.0_sp * q(i, j))
        end do
      end do
      do j = 2, ny - 1
        do i = 2, nx - 1
          q(i, j) = q_tmp(i, j)
        end do
      end do

    case (VAR_ARRAY)
      div(1:nx, 1:ny) = ((u(1:nx, 1:ny) - u(0:nx - 1, 1:ny)) + &
                         (v(1:nx, 1:ny) - v(1:nx, 0:ny - 1))) * inv_hdt
      do k = 1, n_sor
        ! Red cells: (even i, even j) and (odd i, odd j) in interior 2..nx-1, 2..ny-1.
        p(2:nx - 2:2, 2:ny - 2:2) = om1 * p(2:nx - 2:2, 2:ny - 2:2) + om * 0.25_sp * ( &
             p(1:nx - 3:2, 2:ny - 2:2) + p(3:nx - 1:2, 2:ny - 2:2) + &
             p(2:nx - 2:2, 1:ny - 3:2) + p(2:nx - 2:2, 3:ny - 1:2) - &
             h2 * div(2:nx - 2:2, 2:ny - 2:2))
        p(3:nx - 1:2, 3:ny - 1:2) = om1 * p(3:nx - 1:2, 3:ny - 1:2) + om * 0.25_sp * ( &
             p(2:nx - 2:2, 3:ny - 1:2) + p(4:nx:2,     3:ny - 1:2) + &
             p(3:nx - 1:2, 2:ny - 2:2) + p(3:nx - 1:2, 4:ny:2) - &
             h2 * div(3:nx - 1:2, 3:ny - 1:2))
        call bc_p_neumann_f32(p, nx, ny)
        ! Black cells: (odd i, even j) and (even i, odd j) in interior 2..nx-1, 2..ny-1.
        p(3:nx - 1:2, 2:ny - 2:2) = om1 * p(3:nx - 1:2, 2:ny - 2:2) + om * 0.25_sp * ( &
             p(2:nx - 2:2, 2:ny - 2:2) + p(4:nx:2,     2:ny - 2:2) + &
             p(3:nx - 1:2, 1:ny - 3:2) + p(3:nx - 1:2, 3:ny - 1:2) - &
             h2 * div(3:nx - 1:2, 2:ny - 2:2))
        p(2:nx - 2:2, 3:ny - 1:2) = om1 * p(2:nx - 2:2, 3:ny - 1:2) + om * 0.25_sp * ( &
             p(1:nx - 3:2, 3:ny - 1:2) + p(3:nx - 1:2, 3:ny - 1:2) + &
             p(2:nx - 2:2, 2:ny - 2:2) + p(2:nx - 2:2, 4:ny:2) - &
             h2 * div(2:nx - 2:2, 3:ny - 1:2))
        call bc_p_neumann_f32(p, nx, ny)
      end do
      u(1:nx - 1, 1:ny) = u(1:nx - 1, 1:ny) - sc * (p(2:nx, 1:ny) - p(1:nx - 1, 1:ny))
      v(1:nx, 1:ny - 1) = v(1:nx, 1:ny - 1) - sc * (p(1:nx, 2:ny) - p(1:nx, 1:ny - 1))
      q_tmp(2:nx - 1, 2:ny - 1) = q(2:nx - 1, 2:ny - 1) + d_diff * ( &
           q(1:nx - 2, 2:ny - 1) + q(3:nx, 2:ny - 1) + &
           q(2:nx - 1, 1:ny - 2) + q(2:nx - 1, 3:ny) - 4.0_sp * q(2:nx - 1, 2:ny - 1))
      q(2:nx - 1, 2:ny - 1) = q_tmp(2:nx - 1, 2:ny - 1)

    case (VAR_CONCURRENT)
      do concurrent (j = 1:ny, i = 1:nx)
        div(i, j) = ((u(i, j) - u(i - 1, j)) + (v(i, j) - v(i, j - 1))) * inv_hdt
      end do
      ! Pure 2D do concurrent across all grid sizes so multi-core (-fdo-concurrent-to-openmp=host)
      ! and GPU offload compilers scale across every core/SM without outer-loop serialization.
      do k = 1, n_sor
        do c = 0, 1
          do concurrent (j = 2:ny - 1, ic = 1:half_x - 1) local(i, s)
            i = 2 * ic + mod(j + c, 2)
            s = p(i - 1, j) + p(i + 1, j) + p(i, j - 1) + p(i, j + 1)
            p(i, j) = om1 * p(i, j) + om * 0.25_sp * (s - h2 * div(i, j))
          end do
          call bc_p_neumann_f32(p, nx, ny)
        end do
      end do
      do concurrent (j = 1:ny, i = 1:nx - 1)
        u(i, j) = u(i, j) - sc * (p(i + 1, j) - p(i, j))
      end do
      do concurrent (j = 1:ny - 1, i = 1:nx)
        v(i, j) = v(i, j) - sc * (p(i, j + 1) - p(i, j))
      end do
      do concurrent (j = 2:ny - 1, i = 2:nx - 1)
        q_tmp(i, j) = q(i, j) + d_diff * &
             (q(i - 1, j) + q(i + 1, j) + q(i, j - 1) + q(i, j + 1) - 4.0_sp * q(i, j))
      end do
      do concurrent (j = 2:ny - 1, i = 2:nx - 1)
        q(i, j) = q_tmp(i, j)
      end do
    end select
  end subroutine step_f32

  !> One MAC divergence + n_sor red-black SOR + pressure-gradient + FTCS diffusion step (real64).
  pure subroutine step_f64(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, om, n_sor)
    integer, intent(in) :: vid, nx, ny, n_sor
    real(dp), intent(inout) :: u(0:nx, ny), v(nx, 0:ny), p(nx, ny)
    real(dp), intent(inout) :: div(nx, ny), q(nx, ny), q_tmp(nx, ny)
    real(dp), intent(in) :: h, dt, d_diff, om
    real(dp) :: inv_hdt, h2, om1, sc, s
    integer :: i, j, k, c, ist, ic, half_x

    inv_hdt = 1.0_dp / (h * dt)
    h2 = h * h
    om1 = 1.0_dp - om
    sc = dt / h
    half_x = nx / 2

    select case (vid)
    case (VAR_LOOP)
      do j = 1, ny
        do i = 1, nx
          div(i, j) = ((u(i, j) - u(i - 1, j)) + (v(i, j) - v(i, j - 1))) * inv_hdt
        end do
      end do
      do k = 1, n_sor
        do c = 0, 1
          do j = 2, ny - 1
            ist = 2 + mod(j + c, 2)
            do i = ist, nx - 1, 2
              s = p(i - 1, j) + p(i + 1, j) + p(i, j - 1) + p(i, j + 1)
              p(i, j) = om1 * p(i, j) + om * 0.25_dp * (s - h2 * div(i, j))
            end do
          end do
          call bc_p_neumann_f64(p, nx, ny)
        end do
      end do
      do j = 1, ny
        do i = 1, nx - 1
          u(i, j) = u(i, j) - sc * (p(i + 1, j) - p(i, j))
        end do
      end do
      do j = 1, ny - 1
        do i = 1, nx
          v(i, j) = v(i, j) - sc * (p(i, j + 1) - p(i, j))
        end do
      end do
      do j = 2, ny - 1
        do i = 2, nx - 1
          q_tmp(i, j) = q(i, j) + d_diff * &
               (q(i - 1, j) + q(i + 1, j) + q(i, j - 1) + q(i, j + 1) - 4.0_dp * q(i, j))
        end do
      end do
      do j = 2, ny - 1
        do i = 2, nx - 1
          q(i, j) = q_tmp(i, j)
        end do
      end do

    case (VAR_ARRAY)
      div(1:nx, 1:ny) = ((u(1:nx, 1:ny) - u(0:nx - 1, 1:ny)) + &
                         (v(1:nx, 1:ny) - v(1:nx, 0:ny - 1))) * inv_hdt
      do k = 1, n_sor
        p(2:nx - 2:2, 2:ny - 2:2) = om1 * p(2:nx - 2:2, 2:ny - 2:2) + om * 0.25_dp * ( &
             p(1:nx - 3:2, 2:ny - 2:2) + p(3:nx - 1:2, 2:ny - 2:2) + &
             p(2:nx - 2:2, 1:ny - 3:2) + p(2:nx - 2:2, 3:ny - 1:2) - &
             h2 * div(2:nx - 2:2, 2:ny - 2:2))
        p(3:nx - 1:2, 3:ny - 1:2) = om1 * p(3:nx - 1:2, 3:ny - 1:2) + om * 0.25_dp * ( &
             p(2:nx - 2:2, 3:ny - 1:2) + p(4:nx:2,     3:ny - 1:2) + &
             p(3:nx - 1:2, 2:ny - 2:2) + p(3:nx - 1:2, 4:ny:2) - &
             h2 * div(3:nx - 1:2, 3:ny - 1:2))
        call bc_p_neumann_f64(p, nx, ny)
        p(3:nx - 1:2, 2:ny - 2:2) = om1 * p(3:nx - 1:2, 2:ny - 2:2) + om * 0.25_dp * ( &
             p(2:nx - 2:2, 2:ny - 2:2) + p(4:nx:2,     2:ny - 2:2) + &
             p(3:nx - 1:2, 1:ny - 3:2) + p(3:nx - 1:2, 3:ny - 1:2) - &
             h2 * div(3:nx - 1:2, 2:ny - 2:2))
        p(2:nx - 2:2, 3:ny - 1:2) = om1 * p(2:nx - 2:2, 3:ny - 1:2) + om * 0.25_dp * ( &
             p(1:nx - 3:2, 3:ny - 1:2) + p(3:nx - 1:2, 3:ny - 1:2) + &
             p(2:nx - 2:2, 2:ny - 2:2) + p(2:nx - 2:2, 4:ny:2) - &
             h2 * div(2:nx - 2:2, 3:ny - 1:2))
        call bc_p_neumann_f64(p, nx, ny)
      end do
      u(1:nx - 1, 1:ny) = u(1:nx - 1, 1:ny) - sc * (p(2:nx, 1:ny) - p(1:nx - 1, 1:ny))
      v(1:nx, 1:ny - 1) = v(1:nx, 1:ny - 1) - sc * (p(1:nx, 2:ny) - p(1:nx, 1:ny - 1))
      q_tmp(2:nx - 1, 2:ny - 1) = q(2:nx - 1, 2:ny - 1) + d_diff * ( &
           q(1:nx - 2, 2:ny - 1) + q(3:nx, 2:ny - 1) + &
           q(2:nx - 1, 1:ny - 2) + q(2:nx - 1, 3:ny) - 4.0_dp * q(2:nx - 1, 2:ny - 1))
      q(2:nx - 1, 2:ny - 1) = q_tmp(2:nx - 1, 2:ny - 1)

    case (VAR_CONCURRENT)
      do concurrent (j = 1:ny, i = 1:nx)
        div(i, j) = ((u(i, j) - u(i - 1, j)) + (v(i, j) - v(i, j - 1))) * inv_hdt
      end do
      do k = 1, n_sor
        do c = 0, 1
          do concurrent (j = 2:ny - 1, ic = 1:half_x - 1) local(i, s)
            i = 2 * ic + mod(j + c, 2)
            s = p(i - 1, j) + p(i + 1, j) + p(i, j - 1) + p(i, j + 1)
            p(i, j) = om1 * p(i, j) + om * 0.25_dp * (s - h2 * div(i, j))
          end do
          call bc_p_neumann_f64(p, nx, ny)
        end do
      end do
      do concurrent (j = 1:ny, i = 1:nx - 1)
        u(i, j) = u(i, j) - sc * (p(i + 1, j) - p(i, j))
      end do
      do concurrent (j = 1:ny - 1, i = 1:nx)
        v(i, j) = v(i, j) - sc * (p(i, j + 1) - p(i, j))
      end do
      do concurrent (j = 2:ny - 1, i = 2:nx - 1)
        q_tmp(i, j) = q(i, j) + d_diff * &
             (q(i - 1, j) + q(i + 1, j) + q(i, j - 1) + q(i, j + 1) - 4.0_dp * q(i, j))
      end do
      do concurrent (j = 2:ny - 1, i = 2:nx - 1)
        q(i, j) = q_tmp(i, j)
      end do
    end select
  end subroutine step_f64

  pure subroutine bc_p_neumann_f32(p, nx, ny)
    integer, intent(in) :: nx, ny
    real(sp), intent(inout) :: p(nx, ny)
    p(1, :) = p(2, :); p(nx, :) = p(nx - 1, :)
    p(:, 1) = p(:, 2); p(:, ny) = p(:, ny - 1)
  end subroutine bc_p_neumann_f32

  pure real(sp) function upd_r_f32(k, j, hx, ny, pc, pl, pr_n, pb_n, pt_n, d, om1, om_q) result(res)
    integer, intent(in) :: k, j, hx, ny
    real(sp), intent(in) :: pc, pl, pr_n, pb_n, pt_n, d, om1, om_q
    real(sp) :: xl, xr, xb, xt
    xb = merge(pc, pb_n, j == 2)
    xt = merge(pc, pt_n, j == ny - 1)
    if (iand(j, 1) == 0) then
      if (k < hx) then
        xl = merge(pc, pl, k == 1)
        res = om1 * pc + om_q * (((xl + pr_n) + xb + xt) - d)
      else
        res = pc
      end if
    else
      if (k > 1) then
        xr = merge(pc, pr_n, k == hx)
        res = om1 * pc + om_q * (((pl + xr) + xb + xt) - d)
      else
        res = pc
      end if
    end if
  end function upd_r_f32

  pure real(sp) function upd_b_f32(k, j, hx, ny, pc, pl, pr_n, pb_n, pt_n, d, om1, om_q) result(res)
    integer, intent(in) :: k, j, hx, ny
    real(sp), intent(in) :: pc, pl, pr_n, pb_n, pt_n, d, om1, om_q
    real(sp) :: xl, xr, xb, xt
    xb = merge(pc, pb_n, j == 2)
    xt = merge(pc, pt_n, j == ny - 1)
    if (iand(j, 1) == 0) then
      if (k > 1) then
        xr = merge(pc, pr_n, k == hx)
        res = om1 * pc + om_q * (((pl + xr) + xb + xt) - d)
      else
        res = pc
      end if
    else
      if (k < hx) then
        xl = merge(pc, pl, k == 1)
        res = om1 * pc + om_q * (((xl + pr_n) + xb + xt) - d)
      else
        res = pc
      end if
    end if
  end function upd_b_f32

  !> Wave 37 bit-exact (0.00E+00 drift) pure-scalar W=2 (4 half-sweeps per DRAM pass)
  !> Overlapped 2.5D VGPR-Wavefront RB-SOR pass for GPU do concurrent offload.
  !> Zero local arrays -> zero AMDGPU scratch stack spill; 100% coalesced across wave32.
  pure subroutine sor_gpu_scalar_w2_f32(pr_in, pb_in, pr_out, pb_out, dr, db, hx, ny, nty, om1, om_q)
    integer, intent(in) :: hx, ny, nty
    real(sp), intent(in) :: pr_in(hx, ny), pb_in(hx, ny), dr(hx, ny), db(hx, ny), om1, om_q
    real(sp), intent(out) :: pr_out(hx, ny), pb_out(hx, ny)
    integer :: ty, k, y0, y1, j0, j1, j2, j3, km1, kp1, km2, kp2, j_load, j_start
    real(sp) :: a0, b0, c0, d0, e0, a1, b1, c1, d1, e1, a2, b2, c2, d2, e2
    real(sp) :: r1a0, r1b0, r1c0, r1d0, r1e0, r1a1, r1b1, r1c1, r1d1, r1e1, r1b2, r1c2, r1d2
    real(sp) :: bb1b0, bb1c0, bb1d0, bb1b1, bb1c1, bb1d1, bb1b2, bb1c2, bb1d2
    real(sp) :: r2b0, r2c0, r2d0, r2b1, r2c1, r2d1, r2c2, b2c

    do concurrent (ty = 1:nty, k = 1:hx) local( &
         y0, y1, j0, j1, j2, j3, km1, kp1, km2, kp2, j_load, j_start, &
         a0, b0, c0, d0, e0, a1, b1, c1, d1, e1, a2, b2, c2, d2, e2, &
         r1a0, r1b0, r1c0, r1d0, r1e0, r1a1, r1b1, r1c1, r1d1, r1e1, r1b2, r1c2, r1d2, &
         bb1b0, bb1c0, bb1d0, bb1b1, bb1c1, bb1d1, bb1b2, bb1c2, bb1d2, &
         r2b0, r2c0, r2d0, r2b1, r2c1, r2d1, r2c2, b2c)
      y0 = 2 + ((ty - 1) * (ny - 2)) / nty
      y1 = 1 + (ty * (ny - 2)) / nty
      km1 = max(1, k - 1); kp1 = min(hx, k + 1)
      km2 = max(1, k - 2); kp2 = min(hx, k + 2)

      r1a1 = 0.0_sp; r1b1 = 0.0_sp; r1c1 = 0.0_sp; r1d1 = 0.0_sp; r1e1 = 0.0_sp
      r1b2 = 0.0_sp; r1c2 = 0.0_sp; r1d2 = 0.0_sp
      bb1b1 = 0.0_sp; bb1c1 = 0.0_sp; bb1d1 = 0.0_sp
      bb1b2 = 0.0_sp; bb1c2 = 0.0_sp; bb1d2 = 0.0_sp
      r2b1 = 0.0_sp; r2c1 = 0.0_sp; r2d1 = 0.0_sp; r2c2 = 0.0_sp

      j_start = max(2, y0 - 3)
      j_load = max(2, j_start - 1)
      a2 = pb_in(km2, j_load); b2 = pb_in(km1, j_load); c2 = pb_in(k, j_load)
      d2 = pb_in(kp1, j_load); e2 = pb_in(kp2, j_load)
      a1 = pb_in(km2, j_start); b1 = pb_in(km1, j_start); c1 = pb_in(k, j_start)
      d1 = pb_in(kp1, j_start); e1 = pb_in(kp2, j_start)

      do j0 = j_start, y1 + 3
        j_load = min(ny - 1, j0 + 1)
        a0 = pb_in(km2, j_load); b0 = pb_in(km1, j_load); c0 = pb_in(k, j_load)
        d0 = pb_in(kp1, j_load); e0 = pb_in(kp2, j_load)

        if (j0 <= ny - 1) then
          if (iand(j0, 1) == 0) then
            r1a0 = upd_r_f32(km2, j0, hx, ny, pr_in(km2, j0), a1, b1, a2, a0, dr(km2, j0), om1, om_q)
            r1b0 = upd_r_f32(km1, j0, hx, ny, pr_in(km1, j0), b1, c1, b2, b0, dr(km1, j0), om1, om_q)
            r1c0 = upd_r_f32(k,   j0, hx, ny, pr_in(k,   j0), c1, d1, c2, c0, dr(k,   j0), om1, om_q)
            r1d0 = upd_r_f32(kp1, j0, hx, ny, pr_in(kp1, j0), d1, e1, d2, d0, dr(kp1, j0), om1, om_q)
            r1e0 = pr_in(kp2, j0)
          else
            r1a0 = pr_in(km2, j0)
            r1b0 = upd_r_f32(km1, j0, hx, ny, pr_in(km1, j0), a1, b1, b2, b0, dr(km1, j0), om1, om_q)
            r1c0 = upd_r_f32(k,   j0, hx, ny, pr_in(k,   j0), b1, c1, c2, c0, dr(k,   j0), om1, om_q)
            r1d0 = upd_r_f32(kp1, j0, hx, ny, pr_in(kp1, j0), c1, d1, d2, d0, dr(kp1, j0), om1, om_q)
            r1e0 = upd_r_f32(kp2, j0, hx, ny, pr_in(kp2, j0), d1, e1, e2, e0, dr(kp2, j0), om1, om_q)
          end if
        else
          r1a0 = r1a1; r1b0 = r1b1; r1c0 = r1c1; r1d0 = r1d1; r1e0 = r1e1
        end if

        j1 = j0 - 1
        if (j1 >= 2 .and. j1 <= ny - 1) then
          if (iand(j1, 1) == 0) then
            bb1b0 = upd_b_f32(km1, j1, hx, ny, b2, r1a1, r1b1, r1b2, r1b0, db(km1, j1), om1, om_q)
            bb1c0 = upd_b_f32(k,   j1, hx, ny, c2, r1b1, r1c1, r1c2, r1c0, db(k,   j1), om1, om_q)
            bb1d0 = upd_b_f32(kp1, j1, hx, ny, d2, r1c1, r1d1, r1d2, r1d0, db(kp1, j1), om1, om_q)
          else
            bb1b0 = upd_b_f32(km1, j1, hx, ny, b2, r1b1, r1c1, r1b2, r1b0, db(km1, j1), om1, om_q)
            bb1c0 = upd_b_f32(k,   j1, hx, ny, c2, r1c1, r1d1, r1c2, r1c0, db(k,   j1), om1, om_q)
            bb1d0 = upd_b_f32(kp1, j1, hx, ny, d2, r1d1, r1e1, r1d2, r1d0, db(kp1, j1), om1, om_q)
          end if
        else
          bb1b0 = bb1b1; bb1c0 = bb1c1; bb1d0 = bb1d1
        end if

        j2 = j0 - 2
        if (j2 >= 2 .and. j2 <= ny - 1) then
          if (iand(j2, 1) == 0) then
            r2b0 = upd_r_f32(km1, j2, hx, ny, r1b2, bb1b1, bb1c1, bb1b2, bb1b0, dr(km1, j2), om1, om_q)
            r2c0 = upd_r_f32(k,   j2, hx, ny, r1c2, bb1c1, bb1d1, bb1c2, bb1c0, dr(k,   j2), om1, om_q)
            r2d0 = r1d2
          else
            r2b0 = r1b2
            r2c0 = upd_r_f32(k,   j2, hx, ny, r1c2, bb1b1, bb1c1, bb1c2, bb1c0, dr(k,   j2), om1, om_q)
            r2d0 = upd_r_f32(kp1, j2, hx, ny, r1d2, bb1c1, bb1d1, bb1d2, bb1d0, dr(kp1, j2), om1, om_q)
          end if
        else
          r2b0 = r2b1; r2c0 = r2c1; r2d0 = r2d1
        end if

        j3 = j0 - 3
        if (j3 >= y0 .and. j3 <= y1) then
          if (iand(j3, 1) == 0) then
            b2c = upd_b_f32(k, j3, hx, ny, bb1c2, r2b1, r2c1, r2c2, r2c0, db(k, j3), om1, om_q)
          else
            b2c = upd_b_f32(k, j3, hx, ny, bb1c2, r2c1, r2d1, r2c2, r2c0, db(k, j3), om1, om_q)
          end if
          pr_out(k, j3) = r2c1
          pb_out(k, j3) = b2c
        end if

        a2 = a1; b2 = b1; c2 = c1; d2 = d1; e2 = e1
        a1 = a0; b1 = b0; c1 = c0; d1 = d0; e1 = e0
        r1b2 = r1b1; r1c2 = r1c1; r1d2 = r1d1
        r1a1 = r1a0; r1b1 = r1b0; r1c1 = r1c0; r1d1 = r1d0; r1e1 = r1e0
        bb1b2 = bb1b1; bb1c2 = bb1c1; bb1d2 = bb1d1
        bb1b1 = bb1b0; bb1c1 = bb1c0; bb1d1 = bb1d0
        r2c2 = r2c1
        r2b1 = r2b0; r2c1 = r2c0; r2d1 = r2d0
      end do
    end do
  end subroutine sor_gpu_scalar_w2_f32

  !> Wave 44 Row-Bundled Odd-128B Padded W=2 VGPR-Wavefront RB-SOR pass for GPU offload.
  !> Packs Red (0) and Black (1) per row in p(ldx_rb, 0:1, ny) with odd-128B ldx_rb,
  !> eliminating 64 KiB cache-set aliasing at 512x512/1440p/4K and halving TLB pressure.
  !> Bit-exact (0.00E+00) against explicit_loop RB-SOR.
  pure subroutine sor_gpu_bundled_w2_f32(p_in, p_out, d_rb, hx, ldx_rb, ny, nty, om1, om_q)
    integer, intent(in) :: hx, ldx_rb, ny, nty
    real(sp), intent(in) :: p_in(ldx_rb, 0:1, ny), d_rb(ldx_rb, 0:1, ny), om1, om_q
    real(sp), intent(out) :: p_out(ldx_rb, 0:1, ny)
    integer :: ty, k, y0, y1, j0, j1, j2, j3, km1, kp1, km2, kp2, j_load, j_start
    real(sp) :: a0, b0, c0, d0, e0, a1, b1, c1, d1, e1, a2, b2, c2, d2, e2
    real(sp) :: r1a0, r1b0, r1c0, r1d0, r1e0, r1a1, r1b1, r1c1, r1d1, r1e1, r1b2, r1c2, r1d2
    real(sp) :: bb1b0, bb1c0, bb1d0, bb1b1, bb1c1, bb1d1, bb1b2, bb1c2, bb1d2
    real(sp) :: r2b0, r2c0, r2d0, r2b1, r2c1, r2d1, r2c2, b2c

    do concurrent (ty = 1:nty, k = 1:hx) local( &
         y0, y1, j0, j1, j2, j3, km1, kp1, km2, kp2, j_load, j_start, &
         a0, b0, c0, d0, e0, a1, b1, c1, d1, e1, a2, b2, c2, d2, e2, &
         r1a0, r1b0, r1c0, r1d0, r1e0, r1a1, r1b1, r1c1, r1d1, r1e1, r1b2, r1c2, r1d2, &
         bb1b0, bb1c0, bb1d0, bb1b1, bb1c1, bb1d1, bb1b2, bb1c2, bb1d2, &
         r2b0, r2c0, r2d0, r2b1, r2c1, r2d1, r2c2, b2c)
      y0 = 2 + ((ty - 1) * (ny - 2)) / nty
      y1 = 1 + (ty * (ny - 2)) / nty
      km1 = max(1, k - 1); kp1 = min(hx, k + 1)
      km2 = max(1, k - 2); kp2 = min(hx, k + 2)

      r1a1 = 0.0_sp; r1b1 = 0.0_sp; r1c1 = 0.0_sp; r1d1 = 0.0_sp; r1e1 = 0.0_sp
      r1b2 = 0.0_sp; r1c2 = 0.0_sp; r1d2 = 0.0_sp
      bb1b1 = 0.0_sp; bb1c1 = 0.0_sp; bb1d1 = 0.0_sp
      bb1b2 = 0.0_sp; bb1c2 = 0.0_sp; bb1d2 = 0.0_sp
      r2b1 = 0.0_sp; r2c1 = 0.0_sp; r2d1 = 0.0_sp; r2c2 = 0.0_sp

      j_start = max(2, y0 - 3)
      j_load = max(2, j_start - 1)
      a2 = p_in(km2, 1, j_load); b2 = p_in(km1, 1, j_load); c2 = p_in(k, 1, j_load)
      d2 = p_in(kp1, 1, j_load); e2 = p_in(kp2, 1, j_load)
      a1 = p_in(km2, 1, j_start); b1 = p_in(km1, 1, j_start); c1 = p_in(k, 1, j_start)
      d1 = p_in(kp1, 1, j_start); e1 = p_in(kp2, 1, j_start)

      do j0 = j_start, y1 + 3
        j_load = min(ny - 1, j0 + 1)
        a0 = p_in(km2, 1, j_load); b0 = p_in(km1, 1, j_load); c0 = p_in(k, 1, j_load)
        d0 = p_in(kp1, 1, j_load); e0 = p_in(kp2, 1, j_load)

        if (j0 <= ny - 1) then
          if (iand(j0, 1) == 0) then
            r1a0 = upd_r_f32(km2, j0, hx, ny, p_in(km2, 0, j0), a1, b1, a2, a0, d_rb(km2, 0, j0), om1, om_q)
            r1b0 = upd_r_f32(km1, j0, hx, ny, p_in(km1, 0, j0), b1, c1, b2, b0, d_rb(km1, 0, j0), om1, om_q)
            r1c0 = upd_r_f32(k,   j0, hx, ny, p_in(k,   0, j0), c1, d1, c2, c0, d_rb(k,   0, j0), om1, om_q)
            r1d0 = upd_r_f32(kp1, j0, hx, ny, p_in(kp1, 0, j0), d1, e1, d2, d0, d_rb(kp1, 0, j0), om1, om_q)
            r1e0 = p_in(kp2, 0, j0)
          else
            r1a0 = p_in(km2, 0, j0)
            r1b0 = upd_r_f32(km1, j0, hx, ny, p_in(km1, 0, j0), a1, b1, b2, b0, d_rb(km1, 0, j0), om1, om_q)
            r1c0 = upd_r_f32(k,   j0, hx, ny, p_in(k,   0, j0), b1, c1, c2, c0, d_rb(k,   0, j0), om1, om_q)
            r1d0 = upd_r_f32(kp1, j0, hx, ny, p_in(kp1, 0, j0), c1, d1, d2, d0, d_rb(kp1, 0, j0), om1, om_q)
            r1e0 = upd_r_f32(kp2, j0, hx, ny, p_in(kp2, 0, j0), d1, e1, e2, e0, d_rb(kp2, 0, j0), om1, om_q)
          end if
        else
          r1a0 = r1a1; r1b0 = r1b1; r1c0 = r1c1; r1d0 = r1d1; r1e0 = r1e1
        end if

        j1 = j0 - 1
        if (j1 >= 2 .and. j1 <= ny - 1) then
          if (iand(j1, 1) == 0) then
            bb1b0 = upd_b_f32(km1, j1, hx, ny, b2, r1a1, r1b1, r1b2, r1b0, d_rb(km1, 1, j1), om1, om_q)
            bb1c0 = upd_b_f32(k,   j1, hx, ny, c2, r1b1, r1c1, r1c2, r1c0, d_rb(k,   1, j1), om1, om_q)
            bb1d0 = upd_b_f32(kp1, j1, hx, ny, d2, r1c1, r1d1, r1d2, r1d0, d_rb(kp1, 1, j1), om1, om_q)
          else
            bb1b0 = upd_b_f32(km1, j1, hx, ny, b2, r1b1, r1c1, r1b2, r1b0, d_rb(km1, 1, j1), om1, om_q)
            bb1c0 = upd_b_f32(k,   j1, hx, ny, c2, r1c1, r1d1, r1c2, r1c0, d_rb(k,   1, j1), om1, om_q)
            bb1d0 = upd_b_f32(kp1, j1, hx, ny, d2, r1d1, r1e1, r1d2, r1d0, d_rb(kp1, 1, j1), om1, om_q)
          end if
        else
          bb1b0 = bb1b1; bb1c0 = bb1c1; bb1d0 = bb1d1
        end if

        j2 = j0 - 2
        if (j2 >= 2 .and. j2 <= ny - 1) then
          if (iand(j2, 1) == 0) then
            r2b0 = upd_r_f32(km1, j2, hx, ny, r1b2, bb1b1, bb1c1, bb1b2, bb1b0, d_rb(km1, 0, j2), om1, om_q)
            r2c0 = upd_r_f32(k,   j2, hx, ny, r1c2, bb1c1, bb1d1, bb1c2, bb1c0, d_rb(k,   0, j2), om1, om_q)
            r2d0 = r1d2
          else
            r2b0 = r1b2
            r2c0 = upd_r_f32(k,   j2, hx, ny, r1c2, bb1b1, bb1c1, bb1c2, bb1c0, d_rb(k,   0, j2), om1, om_q)
            r2d0 = upd_r_f32(kp1, j2, hx, ny, r1d2, bb1c1, bb1d1, bb1d2, bb1d0, d_rb(kp1, 0, j2), om1, om_q)
          end if
        else
          r2b0 = r2b1; r2c0 = r2c1; r2d0 = r2d1
        end if

        j3 = j0 - 3
        if (j3 >= y0 .and. j3 <= y1) then
          if (iand(j3, 1) == 0) then
            b2c = upd_b_f32(k, j3, hx, ny, bb1c2, r2b1, r2c1, r2c2, r2c0, d_rb(k, 1, j3), om1, om_q)
          else
            b2c = upd_b_f32(k, j3, hx, ny, bb1c2, r2c1, r2d1, r2c2, r2c0, d_rb(k, 1, j3), om1, om_q)
          end if
          p_out(k, 0, j3) = r2c1
          p_out(k, 1, j3) = b2c
        end if

        a2 = a1; b2 = b1; c2 = c1; d2 = d1; e2 = e1
        a1 = a0; b1 = b0; c1 = c0; d1 = d0; e1 = e0
        r1b2 = r1b1; r1c2 = r1c1; r1d2 = r1d1
        r1a1 = r1a0; r1b1 = r1b0; r1c1 = r1c0; r1d1 = r1d0; r1e1 = r1e0
        bb1b2 = bb1b1; bb1c2 = bb1c1; bb1d2 = bb1d1
        bb1b1 = bb1b0; bb1c1 = bb1c0; bb1d1 = bb1d0
        r2c2 = r2c1
        r2b1 = r2b0; r2c1 = r2c0; r2d1 = r2d0
      end do
    end do
  end subroutine sor_gpu_bundled_w2_f32

  pure real(sp) function ftcs_cell_f32(i, j, nx, ny, qc, ql, qr, qb, qt, d) result(res)
    integer, intent(in) :: i, j, nx, ny
    real(sp), intent(in) :: qc, ql, qr, qb, qt, d
    if (i > 1 .and. i < nx .and. j > 1 .and. j < ny) then
      res = qc + d * (ql + qr + qb + qt - 4.0_sp * qc)
    else
      res = qc
    end if
  end function ftcs_cell_f32

  !> Wave 44 bit-exact W=2 (2 FTCS diffusion steps in 1 DRAM pass) pure-scalar VGPR wavefront.
  !> Zero local arrays -> zero GPU scratch spill; halves scalar q DRAM traffic & launches.
  pure subroutine q_wavefront_w2_f32(q_in, q_out, nx, ny, nty, d_diff)
    integer, intent(in) :: nx, ny, nty
    real(sp), intent(in) :: q_in(nx, ny), d_diff
    real(sp), intent(out) :: q_out(nx, ny)
    integer :: ty, i, im2, im1, ip1, ip2, y0, y1, j_start, j0, j1, j2, j_lo2, j_lo1, j_ld
    real(sp) :: a2, b2, c2, d2, e2, a1, b1, c1, d1, e1, a0, b0, c0, d0, e0
    real(sp) :: tl0, tc0, tr0, tl1, tc1, tr1, tc2

    do concurrent (ty = 1:nty, i = 1:nx) local( &
         im2, im1, ip1, ip2, y0, y1, j_start, j0, j1, j2, j_lo2, j_lo1, j_ld, &
         a2, b2, c2, d2, e2, a1, b1, c1, d1, e1, a0, b0, c0, d0, e0, &
         tl0, tc0, tr0, tl1, tc1, tr1, tc2)
      y0 = 1 + ((ty - 1) * ny) / nty
      y1 = (ty * ny) / nty
      im1 = max(1, i - 1); ip1 = min(nx, i + 1)
      im2 = max(1, i - 2); ip2 = min(nx, i + 2)

      j_start = max(1, y0 - 1)
      j_lo2 = max(1, j_start - 2)
      j_lo1 = max(1, j_start - 1)
      a2 = q_in(im2, j_lo2); b2 = q_in(im1, j_lo2); c2 = q_in(i, j_lo2)
      d2 = q_in(ip1, j_lo2); e2 = q_in(ip2, j_lo2)
      a1 = q_in(im2, j_lo1); b1 = q_in(im1, j_lo1); c1 = q_in(i, j_lo1)
      d1 = q_in(ip1, j_lo1); e1 = q_in(ip2, j_lo1)
      tl1 = 0.0_sp; tc1 = 0.0_sp; tr1 = 0.0_sp; tc2 = 0.0_sp

      do j0 = j_start, y1 + 2
        j_ld = min(ny, j0)
        a0 = q_in(im2, j_ld); b0 = q_in(im1, j_ld); c0 = q_in(i, j_ld)
        d0 = q_in(ip1, j_ld); e0 = q_in(ip2, j_ld)

        j1 = j0 - 1
        if (j1 >= 1 .and. j1 <= ny) then
          tl0 = ftcs_cell_f32(im1, j1, nx, ny, b1, a1, c1, b2, b0, d_diff)
          tc0 = ftcs_cell_f32(i,   j1, nx, ny, c1, b1, d1, c2, c0, d_diff)
          tr0 = ftcs_cell_f32(ip1, j1, nx, ny, d1, c1, e1, d2, d0, d_diff)
        else
          tl0 = tl1; tc0 = tc1; tr0 = tr1
        end if

        j2 = j0 - 2
        if (j2 >= y0 .and. j2 <= y1) then
          q_out(i, j2) = ftcs_cell_f32(i, j2, nx, ny, tc1, tl1, tr1, tc2, tc0, d_diff)
        end if

        a2 = a1; b2 = b1; c2 = c1; d2 = d1; e2 = e1
        a1 = a0; b1 = b0; c1 = c0; d1 = d0; e1 = e0
        tc2 = tc1
        tl1 = tl0; tc1 = tc0; tr1 = tr0
      end do
    end do
  end subroutine q_wavefront_w2_f32

  !> Wave 44 100% device-resident, odd-128B Row-Bundled Split Red-Black MAC projection + diffusion (f32).
  !> Fuses pack+div (s=1), grad+unpack (s=steps), enables W=2 VGPR wavefront on all grids ny>=32
  !> (with tile_h >= 16 halo cap), and evolves decoupled scalar q via bit-exact W=2 wavefront.
  pure subroutine steps_dc_f32(u, v, p, q, q_tmp, p_rb, p_rb2, d_rb, ldx_rb, nx, ny, h, dt, d_diff, om, n_sor, steps)
    integer, intent(in) :: ldx_rb, nx, ny, n_sor, steps
    real(sp), intent(inout) :: u(0:nx, ny), v(nx, 0:ny), p(nx, ny), q(nx, ny), q_tmp(nx, ny)
    real(sp), intent(out) :: p_rb(ldx_rb, 0:1, ny), p_rb2(ldx_rb, 0:1, ny), d_rb(ldx_rb, 0:1, ny)
    real(sp), intent(in) :: h, dt, d_diff, om
    integer :: hx, s, ks, j, k, jj, off, kr, kb, i1, i2, nty, npass, nq2, q_nty
    logical :: use_w2
    real(sp) :: inv_hdt, h2, om1, om_q, sc, pc, pl, pr_n, pb_n, pt_n
    real(sp) :: d1, d2, p_od, p_ev, p_no, p_od_c, p_ev_c, p_od1, p_ev1, p_od1_c, p_ev1_c

    hx = nx / 2
    inv_hdt = 1.0_sp / (h * dt)
    h2 = h * h
    om1 = 1.0_sp - om
    om_q = om * 0.25_sp
    sc = dt / h
    use_w2 = (nx * ny >= 250000 .and. ny >= 32 .and. mod(n_sor, 2) == 0 .and. mod(n_sor / 2, 2) == 0)
    nty = max(1, min(max(1, (ny - 2) / 4), max(1, (30720 + hx / 2) / hx)))

    do s = 1, steps
      ! 1. Divergence into bundled d_rb (fused with initial pack p -> p_rb on s=1).
      if (s == 1) then
        do concurrent (j = 1:ny, k = 1:hx) local(i1, i2, d1, d2)
          i1 = 2 * k - 1
          i2 = 2 * k
          if (iand(j, 1) == 0) then
            p_rb(k, 1, j) = p(i1, j)
            p_rb(k, 0, j) = p(i2, j)
          else
            p_rb(k, 0, j) = p(i1, j)
            p_rb(k, 1, j) = p(i2, j)
          end if
          if (j >= 2 .and. j <= ny - 1) then
            d1 = h2 * (((u(i1, j) - u(i1 - 1, j)) + (v(i1, j) - v(i1, j - 1))) * inv_hdt)
            d2 = h2 * (((u(i2, j) - u(i2 - 1, j)) + (v(i2, j) - v(i2, j - 1))) * inv_hdt)
            if (iand(j, 1) == 0) then
              d_rb(k, 1, j) = d1
              d_rb(k, 0, j) = d2
            else
              d_rb(k, 0, j) = d1
              d_rb(k, 1, j) = d2
            end if
          end if
        end do
      else
        do concurrent (j = 2:ny - 1, k = 1:hx) local(i1, i2, d1, d2)
          i1 = 2 * k - 1
          i2 = 2 * k
          d1 = h2 * (((u(i1, j) - u(i1 - 1, j)) + (v(i1, j) - v(i1, j - 1))) * inv_hdt)
          d2 = h2 * (((u(i2, j) - u(i2 - 1, j)) + (v(i2, j) - v(i2, j - 1))) * inv_hdt)
          if (iand(j, 1) == 0) then
            d_rb(k, 1, j) = d1
            d_rb(k, 0, j) = d2
          else
            d_rb(k, 0, j) = d1
            d_rb(k, 1, j) = d2
          end if
        end do
      end if

      ! 2. Odd-128B Row-Bundled W=2 VGPR-wavefront RB-SOR (active on all grids ny >= 32).
      if (use_w2) then
        npass = n_sor / 2
        do ks = 1, npass
          if (mod(ks, 2) == 1) then
            call sor_gpu_bundled_w2_f32(p_rb, p_rb2, d_rb, hx, ldx_rb, ny, nty, om1, om_q)
          else
            call sor_gpu_bundled_w2_f32(p_rb2, p_rb, d_rb, hx, ldx_rb, ny, nty, om1, om_q)
          end if
        end do
      else
        do ks = 1, n_sor
          do concurrent (j = 2:ny - 1, k = 1:hx - 1) local(off, kr, pc, pl, pr_n, pb_n, pt_n)
            off = iand(j, 1)
            kr = k + off
            pc = p_rb(kr, 0, j)
            pl   = merge(pc, p_rb(k,     1, j),     off == 0 .and. k == 1)
            pr_n = merge(pc, p_rb(k + 1, 1, j),     off == 1 .and. k == hx - 1)
            pb_n = merge(pc, p_rb(kr,    1, j - 1), j == 2)
            pt_n = merge(pc, p_rb(kr,    1, j + 1), j == ny - 1)
            p_rb(kr, 0, j) = om1 * pc + om_q * (((pl + pr_n) + pb_n + pt_n) - d_rb(kr, 0, j))
          end do
          do concurrent (j = 2:ny - 1, k = 1:hx - 1) local(off, kb, pc, pl, pr_n, pb_n, pt_n)
            off = 1 - iand(j, 1)
            kb = k + off
            pc = p_rb(kb, 1, j)
            pl   = merge(pc, p_rb(k,     0, j),     off == 0 .and. k == 1)
            pr_n = merge(pc, p_rb(k + 1, 0, j),     off == 1 .and. k == hx - 1)
            pb_n = merge(pc, p_rb(kb,    0, j - 1), j == 2)
            pt_n = merge(pc, p_rb(kb,    0, j + 1), j == ny - 1)
            p_rb(kb, 1, j) = om1 * pc + om_q * (((pl + pr_n) + pb_n + pt_n) - d_rb(kb, 1, j))
          end do
        end do
      end if

      ! 3. Pressure-gradient subtraction for (u, v) fused with final unpack p_rb -> p on s=steps.
      if (s < steps) then
        do concurrent (j = 1:ny, k = 1:hx) local( &
             jj, p_od, p_ev, p_no, p_od_c, p_ev_c, p_od1, p_ev1, p_od1_c, p_ev1_c)
          jj = min(ny - 1, max(2, j))
          if (iand(jj, 1) == 0) then
            p_od = p_rb(k, 1, jj)
            p_ev = p_rb(k, 0, jj)
            if (k < hx) then
              p_no = p_rb(k + 1, 1, jj)
              u(2 * k, j) = u(2 * k, j) - sc * (p_no - p_ev)
            end if
          else
            p_od = p_rb(k, 0, jj)
            p_ev = p_rb(k, 1, jj)
            if (k < hx) then
              p_no = p_rb(k + 1, 0, jj)
              u(2 * k, j) = u(2 * k, j) - sc * (p_no - p_ev)
            end if
          end if
          if (k >= 2 .and. k < hx) then
            u(2 * k - 1, j) = u(2 * k - 1, j) - sc * (p_ev - p_od)
          end if
          if (j >= 2 .and. j <= ny - 2) then
            p_od_c = merge(p_od, p_ev, k > 1)
            p_ev_c = merge(p_ev, p_od, k < hx)
            if (iand(j, 1) == 0) then
              p_od1 = p_rb(k, 0, j + 1)
              p_ev1 = p_rb(k, 1, j + 1)
            else
              p_od1 = p_rb(k, 1, j + 1)
              p_ev1 = p_rb(k, 0, j + 1)
            end if
            p_od1_c = merge(p_od1, p_ev1, k > 1)
            p_ev1_c = merge(p_ev1, p_od1, k < hx)
            v(2 * k - 1, j) = v(2 * k - 1, j) - sc * (p_od1_c - p_od_c)
            v(2 * k,     j) = v(2 * k,     j) - sc * (p_ev1_c - p_ev_c)
          end if
        end do
      else
        do concurrent (j = 1:ny, k = 1:hx) local( &
             jj, p_od, p_ev, p_no, p_od_c, p_ev_c, p_od1, p_ev1, p_od1_c, p_ev1_c)
          jj = min(ny - 1, max(2, j))
          if (iand(jj, 1) == 0) then
            p_od = p_rb(k, 1, jj)
            p_ev = p_rb(k, 0, jj)
            if (k < hx) then
              p_no = p_rb(k + 1, 1, jj)
              u(2 * k, j) = u(2 * k, j) - sc * (p_no - p_ev)
            end if
          else
            p_od = p_rb(k, 0, jj)
            p_ev = p_rb(k, 1, jj)
            if (k < hx) then
              p_no = p_rb(k + 1, 0, jj)
              u(2 * k, j) = u(2 * k, j) - sc * (p_no - p_ev)
            end if
          end if
          if (k >= 2 .and. k < hx) then
            u(2 * k - 1, j) = u(2 * k - 1, j) - sc * (p_ev - p_od)
          end if
          p_od_c = merge(p_od, p_ev, k > 1)
          p_ev_c = merge(p_ev, p_od, k < hx)
          p(2 * k - 1, j) = p_od_c
          p(2 * k,     j) = p_ev_c
          if (j >= 2 .and. j <= ny - 2) then
            if (iand(j, 1) == 0) then
              p_od1 = p_rb(k, 0, j + 1)
              p_ev1 = p_rb(k, 1, j + 1)
            else
              p_od1 = p_rb(k, 1, j + 1)
              p_ev1 = p_rb(k, 0, j + 1)
            end if
            p_od1_c = merge(p_od1, p_ev1, k > 1)
            p_ev1_c = merge(p_ev1, p_od1, k < hx)
            v(2 * k - 1, j) = v(2 * k - 1, j) - sc * (p_od1_c - p_od_c)
            v(2 * k,     j) = v(2 * k,     j) - sc * (p_ev1_c - p_ev_c)
          end if
        end do
      end if
    end do

    ! 4. Decoupled scalar q FTCS diffusion via bit-exact W=2 wavefront (halves q DRAM traffic).
    nq2 = steps / 2
    q_nty = max(1, min(max(1, (ny - 2) / 4), max(1, (30720 + nx / 2) / nx)))
    do s = 1, nq2
      if (mod(s, 2) == 1) then
        call q_wavefront_w2_f32(q, q_tmp, nx, ny, q_nty, d_diff)
      else
        call q_wavefront_w2_f32(q_tmp, q, nx, ny, q_nty, d_diff)
      end if
    end do
    if (mod(steps, 2) == 1) then
      if (mod(nq2, 2) == 1) then
        do concurrent (j = 1:ny, k = 1:nx)
          if (j >= 2 .and. j <= ny - 1 .and. k >= 2 .and. k <= nx - 1) then
            q(k, j) = q_tmp(k, j) + d_diff * &
                 (q_tmp(k - 1, j) + q_tmp(k + 1, j) + q_tmp(k, j - 1) + q_tmp(k, j + 1) - 4.0_sp * q_tmp(k, j))
          else
            q(k, j) = q_tmp(k, j)
          end if
        end do
      else
        do concurrent (j = 1:ny, k = 1:nx)
          if (j >= 2 .and. j <= ny - 1 .and. k >= 2 .and. k <= nx - 1) then
            q_tmp(k, j) = q(k, j) + d_diff * &
                 (q(k - 1, j) + q(k + 1, j) + q(k, j - 1) + q(k, j + 1) - 4.0_sp * q(k, j))
          else
            q_tmp(k, j) = q(k, j)
          end if
        end do
        do concurrent (j = 2:ny - 1, k = 2:nx - 1)
          q(k, j) = q_tmp(k, j)
        end do
      end if
    else if (mod(nq2, 2) == 1) then
      do concurrent (j = 2:ny - 1, k = 2:nx - 1)
        q(k, j) = q_tmp(k, j)
      end do
    end if
  end subroutine steps_dc_f32

  !> 100% device-resident, unit-stride Split Red-Black MAC projection + diffusion (real64).
  pure subroutine steps_dc_f64(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, om, n_sor, steps)
    integer, intent(in) :: nx, ny, n_sor, steps
    real(dp), intent(inout) :: u(0:nx, ny), v(nx, 0:ny), p(nx, ny), q(nx, ny), q_tmp(nx, ny)
    real(dp), intent(out) :: pr(nx / 2, ny), pb(nx / 2, ny), dr(nx / 2, ny), db(nx / 2, ny)
    real(dp), intent(in) :: h, dt, d_diff, om
    integer :: hx, s, ks, j, k, jj, off, kr, kb, i1, i2
    real(dp) :: inv_hdt, h2, om1, om_q, sc, pc, pl, pr_n, pb_n, pt_n
    real(dp) :: d1, d2, p_od, p_ev, p_no, p_od_c, p_ev_c, p_od1, p_ev1, p_od1_c, p_ev1_c

    hx = nx / 2
    inv_hdt = 1.0_dp / (h * dt)
    h2 = h * h
    om1 = 1.0_dp - om
    om_q = om * 0.25_dp
    sc = dt / h

    do concurrent (j = 1:ny, k = 1:hx)
      if (iand(j, 1) == 0) then
        pb(k, j) = p(2 * k - 1, j)
        pr(k, j) = p(2 * k,     j)
      else
        pr(k, j) = p(2 * k - 1, j)
        pb(k, j) = p(2 * k,     j)
      end if
      q_tmp(2 * k - 1, j) = q(2 * k - 1, j)
      q_tmp(2 * k,     j) = q(2 * k,     j)
    end do

    do s = 1, steps
      do concurrent (j = 2:ny - 1, k = 1:hx) local(i1, i2, d1, d2)
        i1 = 2 * k - 1
        i2 = 2 * k
        d1 = h2 * (((u(i1, j) - u(i1 - 1, j)) + (v(i1, j) - v(i1, j - 1))) * inv_hdt)
        d2 = h2 * (((u(i2, j) - u(i2 - 1, j)) + (v(i2, j) - v(i2, j - 1))) * inv_hdt)
        if (iand(j, 1) == 0) then
          db(k, j) = d1
          dr(k, j) = d2
        else
          dr(k, j) = d1
          db(k, j) = d2
        end if
      end do

      do ks = 1, n_sor
        do concurrent (j = 2:ny - 1, k = 1:hx - 1) local(off, kr, pc, pl, pr_n, pb_n, pt_n)
          off = iand(j, 1)
          kr = k + off
          pc = pr(kr, j)
          pl   = merge(pc, pb(k,     j),     off == 0 .and. k == 1)
          pr_n = merge(pc, pb(k + 1, j),     off == 1 .and. k == hx - 1)
          pb_n = merge(pc, pb(kr,    j - 1), j == 2)
          pt_n = merge(pc, pb(kr,    j + 1), j == ny - 1)
          pr(kr, j) = om1 * pc + om_q * (((pl + pr_n) + pb_n + pt_n) - dr(kr, j))
        end do
        do concurrent (j = 2:ny - 1, k = 1:hx - 1) local(off, kb, pc, pl, pr_n, pb_n, pt_n)
          off = 1 - iand(j, 1)
          kb = k + off
          pc = pb(kb, j)
          pl   = merge(pc, pr(k,     j),     off == 0 .and. k == 1)
          pr_n = merge(pc, pr(k + 1, j),     off == 1 .and. k == hx - 1)
          pb_n = merge(pc, pr(kb,    j - 1), j == 2)
          pt_n = merge(pc, pr(kb,    j + 1), j == ny - 1)
          pb(kb, j) = om1 * pc + om_q * (((pl + pr_n) + pb_n + pt_n) - db(kb, j))
        end do
      end do

      do concurrent (j = 1:ny, k = 1:hx) local( &
           jj, p_od, p_ev, p_no, p_od_c, p_ev_c, p_od1, p_ev1, p_od1_c, p_ev1_c)
        jj = min(ny - 1, max(2, j))
        if (iand(jj, 1) == 0) then
          p_od = pb(k, jj)
          p_ev = pr(k, jj)
          if (k < hx) then
            p_no = pb(k + 1, jj)
            u(2 * k, j) = u(2 * k, j) - sc * (p_no - p_ev)
          end if
        else
          p_od = pr(k, jj)
          p_ev = pb(k, jj)
          if (k < hx) then
            p_no = pr(k + 1, jj)
            u(2 * k, j) = u(2 * k, j) - sc * (p_no - p_ev)
          end if
        end if
        if (k >= 2 .and. k < hx) then
          u(2 * k - 1, j) = u(2 * k - 1, j) - sc * (p_ev - p_od)
        end if
        if (j >= 2 .and. j <= ny - 2) then
          p_od_c = merge(p_od, p_ev, k > 1)
          p_ev_c = merge(p_ev, p_od, k < hx)
          if (iand(j, 1) == 0) then
            p_od1 = pr(k, j + 1)
            p_ev1 = pb(k, j + 1)
          else
            p_od1 = pb(k, j + 1)
            p_ev1 = pr(k, j + 1)
          end if
          p_od1_c = merge(p_od1, p_ev1, k > 1)
          p_ev1_c = merge(p_ev1, p_od1, k < hx)
          v(2 * k - 1, j) = v(2 * k - 1, j) - sc * (p_od1_c - p_od_c)
          v(2 * k,     j) = v(2 * k,     j) - sc * (p_ev1_c - p_ev_c)
        end if
      end do

      if (mod(s, 2) == 1) then
        do concurrent (j = 2:ny - 1, k = 2:nx - 1)
          q_tmp(k, j) = q(k, j) + d_diff * &
               (q(k - 1, j) + q(k + 1, j) + q(k, j - 1) + q(k, j + 1) - 4.0_dp * q(k, j))
        end do
      else
        do concurrent (j = 2:ny - 1, k = 2:nx - 1)
          q(k, j) = q_tmp(k, j) + d_diff * &
               (q_tmp(k - 1, j) + q_tmp(k + 1, j) + q_tmp(k, j - 1) + q_tmp(k, j + 1) - 4.0_dp * q_tmp(k, j))
        end do
      end if
    end do

    do concurrent (j = 1:ny, k = 1:hx) local(jj, p_od, p_ev)
      jj = min(ny - 1, max(2, j))
      if (iand(jj, 1) == 0) then
        p_od = merge(pb(k, jj), pr(1, jj), k > 1)
        p_ev = merge(pr(k, jj), pb(hx, jj), k < hx)
      else
        p_od = merge(pr(k, jj), pb(1, jj), k > 1)
        p_ev = merge(pb(k, jj), pr(hx, jj), k < hx)
      end if
      p(2 * k - 1, j) = p_od
      p(2 * k,     j) = p_ev
    end do
    if (mod(steps, 2) == 1) then
      do concurrent (j = 2:ny - 1, k = 2:nx - 1)
        q(k, j) = q_tmp(k, j)
      end do
    end if
  end subroutine steps_dc_f64

  !> Single-row race-free Split Red/Black Neumann RB-SOR kernel (real32).
  !> Red (c=0) writes strictly pr(:, j); Black (c=1) writes strictly pb(:, j).
  pure subroutine rbsor_row_f32(pr, pb, dr, db, hx, ny, j, c, om1, om_q)
    integer, intent(in) :: hx, ny, j, c
    real(sp), intent(inout) :: pr(hx, ny), pb(hx, ny)
    real(sp), intent(in) :: dr(hx, ny), db(hx, ny), om1, om_q
    integer :: k
    real(sp) :: pc, pb_n, pt_n

    if (c == 0) then
      if (iand(j, 1) == 0) then
        ! j even: Red interior is k = 1..hx-1 (i = 2..nx-2).
        pc = pr(1, j)
        pb_n = merge(pc, pb(1, j - 1), j == 2)
        pt_n = merge(pc, pb(1, j + 1), j == ny - 1)
        pr(1, j) = om1 * pc + om_q * (((pc + pb(2, j)) + pb_n + pt_n) - dr(1, j))
        if (j == 2) then
          do k = 2, hx - 1
            pc = pr(k, j)
            pr(k, j) = om1 * pc + om_q * (((pb(k, j) + pb(k + 1, j)) + pc + pb(k, j + 1)) - dr(k, j))
          end do
        else if (j == ny - 1) then
          do k = 2, hx - 1
            pc = pr(k, j)
            pr(k, j) = om1 * pc + om_q * (((pb(k, j) + pb(k + 1, j)) + pb(k, j - 1) + pc) - dr(k, j))
          end do
        else
          do k = 2, hx - 1
            pr(k, j) = om1 * pr(k, j) + om_q * (((pb(k, j) + pb(k + 1, j)) + pb(k, j - 1) + pb(k, j + 1)) - dr(k, j))
          end do
        end if
      else
        ! j odd: Red interior is k = 2..hx (i = 3..nx-1).
        if (j == ny - 1) then
          do k = 2, hx - 1
            pc = pr(k, j)
            pr(k, j) = om1 * pc + om_q * (((pb(k - 1, j) + pb(k, j)) + pb(k, j - 1) + pc) - dr(k, j))
          end do
        else
          do k = 2, hx - 1
            pr(k, j) = om1 * pr(k, j) + om_q * (((pb(k - 1, j) + pb(k, j)) + pb(k, j - 1) + pb(k, j + 1)) - dr(k, j))
          end do
        end if
        pc = pr(hx, j)
        pt_n = merge(pc, pb(hx, j + 1), j == ny - 1)
        pr(hx, j) = om1 * pc + om_q * (((pb(hx - 1, j) + pc) + pb(hx, j - 1) + pt_n) - dr(hx, j))
      end if
    else
      if (iand(j, 1) == 0) then
        ! j even: Black interior is k = 2..hx (i = 3..nx-1).
        if (j == 2) then
          do k = 2, hx - 1
            pc = pb(k, j)
            pb(k, j) = om1 * pc + om_q * (((pr(k - 1, j) + pr(k, j)) + pc + pr(k, j + 1)) - db(k, j))
          end do
        else if (j == ny - 1) then
          do k = 2, hx - 1
            pc = pb(k, j)
            pb(k, j) = om1 * pc + om_q * (((pr(k - 1, j) + pr(k, j)) + pr(k, j - 1) + pc) - db(k, j))
          end do
        else
          do k = 2, hx - 1
            pb(k, j) = om1 * pb(k, j) + om_q * (((pr(k - 1, j) + pr(k, j)) + pr(k, j - 1) + pr(k, j + 1)) - db(k, j))
          end do
        end if
        pc = pb(hx, j)
        pb_n = merge(pc, pr(hx, j - 1), j == 2)
        pt_n = merge(pc, pr(hx, j + 1), j == ny - 1)
        pb(hx, j) = om1 * pc + om_q * (((pr(hx - 1, j) + pc) + pb_n + pt_n) - db(hx, j))
      else
        ! j odd: Black interior is k = 1..hx-1 (i = 2..nx-2).
        pc = pb(1, j)
        pt_n = merge(pc, pr(1, j + 1), j == ny - 1)
        pb(1, j) = om1 * pc + om_q * (((pc + pr(2, j)) + pr(1, j - 1) + pt_n) - db(1, j))
        if (j == ny - 1) then
          do k = 2, hx - 1
            pc = pb(k, j)
            pb(k, j) = om1 * pc + om_q * (((pr(k, j) + pr(k + 1, j)) + pr(k, j - 1) + pc) - db(k, j))
          end do
        else
          do k = 2, hx - 1
            pb(k, j) = om1 * pb(k, j) + om_q * (((pr(k, j) + pr(k + 1, j)) + pr(k, j - 1) + pr(k, j + 1)) - db(k, j))
          end do
        end if
      end if
    end if
  end subroutine rbsor_row_f32

  !> Single-row race-free Split Red/Black Neumann RB-SOR kernel (real64).
  pure subroutine rbsor_row_f64(pr, pb, dr, db, hx, ny, j, c, om1, om_q)
    integer, intent(in) :: hx, ny, j, c
    real(dp), intent(inout) :: pr(hx, ny), pb(hx, ny)
    real(dp), intent(in) :: dr(hx, ny), db(hx, ny), om1, om_q
    integer :: k
    real(dp) :: pc, pb_n, pt_n

    if (c == 0) then
      if (iand(j, 1) == 0) then
        pc = pr(1, j)
        pb_n = merge(pc, pb(1, j - 1), j == 2)
        pt_n = merge(pc, pb(1, j + 1), j == ny - 1)
        pr(1, j) = om1 * pc + om_q * (((pc + pb(2, j)) + pb_n + pt_n) - dr(1, j))
        if (j == 2) then
          do k = 2, hx - 1
            pc = pr(k, j)
            pr(k, j) = om1 * pc + om_q * (((pb(k, j) + pb(k + 1, j)) + pc + pb(k, j + 1)) - dr(k, j))
          end do
        else if (j == ny - 1) then
          do k = 2, hx - 1
            pc = pr(k, j)
            pr(k, j) = om1 * pc + om_q * (((pb(k, j) + pb(k + 1, j)) + pb(k, j - 1) + pc) - dr(k, j))
          end do
        else
          do k = 2, hx - 1
            pr(k, j) = om1 * pr(k, j) + om_q * (((pb(k, j) + pb(k + 1, j)) + pb(k, j - 1) + pb(k, j + 1)) - dr(k, j))
          end do
        end if
      else
        if (j == ny - 1) then
          do k = 2, hx - 1
            pc = pr(k, j)
            pr(k, j) = om1 * pc + om_q * (((pb(k - 1, j) + pb(k, j)) + pb(k, j - 1) + pc) - dr(k, j))
          end do
        else
          do k = 2, hx - 1
            pr(k, j) = om1 * pr(k, j) + om_q * (((pb(k - 1, j) + pb(k, j)) + pb(k, j - 1) + pb(k, j + 1)) - dr(k, j))
          end do
        end if
        pc = pr(hx, j)
        pt_n = merge(pc, pb(hx, j + 1), j == ny - 1)
        pr(hx, j) = om1 * pc + om_q * (((pb(hx - 1, j) + pc) + pb(hx, j - 1) + pt_n) - dr(hx, j))
      end if
    else
      if (iand(j, 1) == 0) then
        if (j == 2) then
          do k = 2, hx - 1
            pc = pb(k, j)
            pb(k, j) = om1 * pc + om_q * (((pr(k - 1, j) + pr(k, j)) + pc + pr(k, j + 1)) - db(k, j))
          end do
        else if (j == ny - 1) then
          do k = 2, hx - 1
            pc = pb(k, j)
            pb(k, j) = om1 * pc + om_q * (((pr(k - 1, j) + pr(k, j)) + pr(k, j - 1) + pc) - db(k, j))
          end do
        else
          do k = 2, hx - 1
            pb(k, j) = om1 * pb(k, j) + om_q * (((pr(k - 1, j) + pr(k, j)) + pr(k, j - 1) + pr(k, j + 1)) - db(k, j))
          end do
        end if
        pc = pb(hx, j)
        pb_n = merge(pc, pr(hx, j - 1), j == 2)
        pt_n = merge(pc, pr(hx, j + 1), j == ny - 1)
        pb(hx, j) = om1 * pc + om_q * (((pr(hx - 1, j) + pc) + pb_n + pt_n) - db(hx, j))
      else
        pc = pb(1, j)
        pt_n = merge(pc, pr(1, j + 1), j == ny - 1)
        pb(1, j) = om1 * pc + om_q * (((pc + pr(2, j)) + pr(1, j - 1) + pt_n) - db(1, j))
        if (j == ny - 1) then
          do k = 2, hx - 1
            pc = pb(k, j)
            pb(k, j) = om1 * pc + om_q * (((pr(k, j) + pr(k + 1, j)) + pr(k, j - 1) + pc) - db(k, j))
          end do
        else
          do k = 2, hx - 1
            pb(k, j) = om1 * pb(k, j) + om_q * (((pr(k, j) + pr(k + 1, j)) + pr(k, j - 1) + pr(k, j + 1)) - db(k, j))
          end do
        end if
      end if
    end if
  end subroutine rbsor_row_f64

  !> Multi-core Mountain-Valley Diamond-Tiled Split Red/Black MAC steps (real32).
  !> Combines private L2-cache temporal wavefront reuse (W=5 sweeps per DRAM pass)
  !> with zero-race tile-level do concurrent across CPU cores; bit-exact to step_f32.
  pure subroutine steps_diamond_dc_f32(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, om, n_sor, steps)
    integer, intent(in) :: nx, ny, n_sor, steps
    real(sp), intent(inout) :: u(0:nx, ny), v(nx, 0:ny), p(nx, ny), q(nx, ny), q_tmp(nx, ny)
    real(sp), intent(out) :: pr(nx / 2, ny), pb(nx / 2, ny), dr(nx / 2, ny), db(nx / 2, ny)
    real(sp), intent(in) :: h, dt, d_diff, om
    integer :: hx, s, k_done, k_blk, n_half, ntiles, t, y0, y1, seam
    integer :: j_lead, stg, j, j_lo, j_hi, k, jj, i1, i2
    real(sp) :: inv_hdt, h2, om1, om_q, sc, d1, d2
    real(sp) :: p_od, p_ev, p_no, p_od_c, p_ev_c, p_od1, p_ev1, p_od1_c, p_ev1_c

    hx = nx / 2
    inv_hdt = 1.0_sp / (h * dt)
    h2 = h * h
    om1 = 1.0_sp - om
    om_q = om * 0.25_sp
    sc = dt / h

    do concurrent (j = 1:ny, k = 1:hx)
      if (iand(j, 1) == 0) then
        pb(k, j) = p(2 * k - 1, j)
        pr(k, j) = p(2 * k,     j)
      else
        pr(k, j) = p(2 * k - 1, j)
        pb(k, j) = p(2 * k,     j)
      end if
      q_tmp(2 * k - 1, j) = q(2 * k - 1, j)
      q_tmp(2 * k,     j) = q(2 * k,     j)
    end do

    do s = 1, steps
      do concurrent (j = 2:ny - 1, k = 1:hx) local(i1, i2, d1, d2)
        i1 = 2 * k - 1
        i2 = 2 * k
        d1 = h2 * (((u(i1, j) - u(i1 - 1, j)) + (v(i1, j) - v(i1, j - 1))) * inv_hdt)
        d2 = h2 * (((u(i2, j) - u(i2 - 1, j)) + (v(i2, j) - v(i2, j - 1))) * inv_hdt)
        if (iand(j, 1) == 0) then
          db(k, j) = d1
          dr(k, j) = d2
        else
          dr(k, j) = d1
          db(k, j) = d2
        end if
      end do

      k_done = 0
      do while (k_done < n_sor)
        k_blk = min(5, n_sor - k_done)
        n_half = 2 * k_blk
        ntiles = min(32, max(1, (ny - 2) / (2 * n_half + 2)))
        ! Pass A: independent shrinking Mountain tiles with private L2 wavefronts.
        do concurrent (t = 1:ntiles) local(y0, y1, j_lead, stg, j, j_lo, j_hi)
          y0 = 2 + ((t - 1) * (ny - 2)) / ntiles
          y1 = 1 + (t * (ny - 2)) / ntiles
          do j_lead = y0, y1 + (n_half - 1)
            do stg = 0, n_half - 1
              j = j_lead - stg
              j_lo = merge(2, y0 + stg, t == 1)
              j_hi = merge(ny - 1, y1 - stg, t == ntiles)
              if (j < j_lo .or. j > j_hi) cycle
              call rbsor_row_f32(pr, pb, dr, db, hx, ny, j, iand(stg, 1), om1, om_q)
            end do
          end do
        end do
        ! Pass B: independent inverted Valley triangles closing every inter-tile seam.
        if (ntiles > 1) then
          do concurrent (t = 1:ntiles - 1) local(seam, stg, j, j_lo, j_hi)
            seam = 1 + (t * (ny - 2)) / ntiles
            do stg = 1, n_half - 1
              j_lo = max(2, seam - stg + 1)
              j_hi = min(ny - 1, seam + stg)
              do j = j_lo, j_hi
                call rbsor_row_f32(pr, pb, dr, db, hx, ny, j, iand(stg, 1), om1, om_q)
              end do
            end do
          end do
        end if
        k_done = k_done + k_blk
      end do

      do concurrent (j = 1:ny, k = 1:hx) local( &
           jj, p_od, p_ev, p_no, p_od_c, p_ev_c, p_od1, p_ev1, p_od1_c, p_ev1_c)
        jj = min(ny - 1, max(2, j))
        if (iand(jj, 1) == 0) then
          p_od = pb(k, jj)
          p_ev = pr(k, jj)
          if (k < hx) then
            p_no = pb(k + 1, jj)
            u(2 * k, j) = u(2 * k, j) - sc * (p_no - p_ev)
          end if
        else
          p_od = pr(k, jj)
          p_ev = pb(k, jj)
          if (k < hx) then
            p_no = pr(k + 1, jj)
            u(2 * k, j) = u(2 * k, j) - sc * (p_no - p_ev)
          end if
        end if
        if (k >= 2 .and. k < hx) then
          u(2 * k - 1, j) = u(2 * k - 1, j) - sc * (p_ev - p_od)
        end if
        if (j >= 2 .and. j <= ny - 2) then
          p_od_c = merge(p_od, p_ev, k > 1)
          p_ev_c = merge(p_ev, p_od, k < hx)
          if (iand(j, 1) == 0) then
            p_od1 = pr(k, j + 1)
            p_ev1 = pb(k, j + 1)
          else
            p_od1 = pb(k, j + 1)
            p_ev1 = pr(k, j + 1)
          end if
          p_od1_c = merge(p_od1, p_ev1, k > 1)
          p_ev1_c = merge(p_ev1, p_od1, k < hx)
          v(2 * k - 1, j) = v(2 * k - 1, j) - sc * (p_od1_c - p_od_c)
          v(2 * k,     j) = v(2 * k,     j) - sc * (p_ev1_c - p_ev_c)
        end if
      end do

      if (mod(s, 2) == 1) then
        do concurrent (j = 2:ny - 1, k = 2:nx - 1)
          q_tmp(k, j) = q(k, j) + d_diff * &
               (q(k - 1, j) + q(k + 1, j) + q(k, j - 1) + q(k, j + 1) - 4.0_sp * q(k, j))
        end do
      else
        do concurrent (j = 2:ny - 1, k = 2:nx - 1)
          q(k, j) = q_tmp(k, j) + d_diff * &
               (q_tmp(k - 1, j) + q_tmp(k + 1, j) + q_tmp(k, j - 1) + q_tmp(k, j + 1) - 4.0_sp * q_tmp(k, j))
        end do
      end if
    end do

    do concurrent (j = 1:ny, k = 1:hx) local(jj, p_od, p_ev)
      jj = min(ny - 1, max(2, j))
      if (iand(jj, 1) == 0) then
        p_od = merge(pb(k, jj), pr(1, jj), k > 1)
        p_ev = merge(pr(k, jj), pb(hx, jj), k < hx)
      else
        p_od = merge(pr(k, jj), pb(1, jj), k > 1)
        p_ev = merge(pb(k, jj), pr(hx, jj), k < hx)
      end if
      p(2 * k - 1, j) = p_od
      p(2 * k,     j) = p_ev
    end do
    if (mod(steps, 2) == 1) then
      do concurrent (j = 2:ny - 1, k = 2:nx - 1)
        q(k, j) = q_tmp(k, j)
      end do
    end if
  end subroutine steps_diamond_dc_f32

  !> Multi-core Mountain-Valley Diamond-Tiled Split Red/Black MAC steps (real64).
  pure subroutine steps_diamond_dc_f64(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, om, n_sor, steps)
    integer, intent(in) :: nx, ny, n_sor, steps
    real(dp), intent(inout) :: u(0:nx, ny), v(nx, 0:ny), p(nx, ny), q(nx, ny), q_tmp(nx, ny)
    real(dp), intent(out) :: pr(nx / 2, ny), pb(nx / 2, ny), dr(nx / 2, ny), db(nx / 2, ny)
    real(dp), intent(in) :: h, dt, d_diff, om
    integer :: hx, s, k_done, k_blk, n_half, ntiles, t, y0, y1, seam
    integer :: j_lead, stg, j, j_lo, j_hi, k, jj, i1, i2
    real(dp) :: inv_hdt, h2, om1, om_q, sc, d1, d2
    real(dp) :: p_od, p_ev, p_no, p_od_c, p_ev_c, p_od1, p_ev1, p_od1_c, p_ev1_c

    hx = nx / 2
    inv_hdt = 1.0_dp / (h * dt)
    h2 = h * h
    om1 = 1.0_dp - om
    om_q = om * 0.25_dp
    sc = dt / h

    do concurrent (j = 1:ny, k = 1:hx)
      if (iand(j, 1) == 0) then
        pb(k, j) = p(2 * k - 1, j)
        pr(k, j) = p(2 * k,     j)
      else
        pr(k, j) = p(2 * k - 1, j)
        pb(k, j) = p(2 * k,     j)
      end if
      q_tmp(2 * k - 1, j) = q(2 * k - 1, j)
      q_tmp(2 * k,     j) = q(2 * k,     j)
    end do

    do s = 1, steps
      do concurrent (j = 2:ny - 1, k = 1:hx) local(i1, i2, d1, d2)
        i1 = 2 * k - 1
        i2 = 2 * k
        d1 = h2 * (((u(i1, j) - u(i1 - 1, j)) + (v(i1, j) - v(i1, j - 1))) * inv_hdt)
        d2 = h2 * (((u(i2, j) - u(i2 - 1, j)) + (v(i2, j) - v(i2, j - 1))) * inv_hdt)
        if (iand(j, 1) == 0) then
          db(k, j) = d1
          dr(k, j) = d2
        else
          dr(k, j) = d1
          db(k, j) = d2
        end if
      end do

      k_done = 0
      do while (k_done < n_sor)
        k_blk = min(5, n_sor - k_done)
        n_half = 2 * k_blk
        ntiles = min(32, max(1, (ny - 2) / (2 * n_half + 2)))
        do concurrent (t = 1:ntiles) local(y0, y1, j_lead, stg, j, j_lo, j_hi)
          y0 = 2 + ((t - 1) * (ny - 2)) / ntiles
          y1 = 1 + (t * (ny - 2)) / ntiles
          do j_lead = y0, y1 + (n_half - 1)
            do stg = 0, n_half - 1
              j = j_lead - stg
              j_lo = merge(2, y0 + stg, t == 1)
              j_hi = merge(ny - 1, y1 - stg, t == ntiles)
              if (j < j_lo .or. j > j_hi) cycle
              call rbsor_row_f64(pr, pb, dr, db, hx, ny, j, iand(stg, 1), om1, om_q)
            end do
          end do
        end do
        if (ntiles > 1) then
          do concurrent (t = 1:ntiles - 1) local(seam, stg, j, j_lo, j_hi)
            seam = 1 + (t * (ny - 2)) / ntiles
            do stg = 1, n_half - 1
              j_lo = max(2, seam - stg + 1)
              j_hi = min(ny - 1, seam + stg)
              do j = j_lo, j_hi
                call rbsor_row_f64(pr, pb, dr, db, hx, ny, j, iand(stg, 1), om1, om_q)
              end do
            end do
          end do
        end if
        k_done = k_done + k_blk
      end do

      do concurrent (j = 1:ny, k = 1:hx) local( &
           jj, p_od, p_ev, p_no, p_od_c, p_ev_c, p_od1, p_ev1, p_od1_c, p_ev1_c)
        jj = min(ny - 1, max(2, j))
        if (iand(jj, 1) == 0) then
          p_od = pb(k, jj)
          p_ev = pr(k, jj)
          if (k < hx) then
            p_no = pb(k + 1, jj)
            u(2 * k, j) = u(2 * k, j) - sc * (p_no - p_ev)
          end if
        else
          p_od = pr(k, jj)
          p_ev = pb(k, jj)
          if (k < hx) then
            p_no = pr(k + 1, jj)
            u(2 * k, j) = u(2 * k, j) - sc * (p_no - p_ev)
          end if
        end if
        if (k >= 2 .and. k < hx) then
          u(2 * k - 1, j) = u(2 * k - 1, j) - sc * (p_ev - p_od)
        end if
        if (j >= 2 .and. j <= ny - 2) then
          p_od_c = merge(p_od, p_ev, k > 1)
          p_ev_c = merge(p_ev, p_od, k < hx)
          if (iand(j, 1) == 0) then
            p_od1 = pr(k, j + 1)
            p_ev1 = pb(k, j + 1)
          else
            p_od1 = pb(k, j + 1)
            p_ev1 = pr(k, j + 1)
          end if
          p_od1_c = merge(p_od1, p_ev1, k > 1)
          p_ev1_c = merge(p_ev1, p_od1, k < hx)
          v(2 * k - 1, j) = v(2 * k - 1, j) - sc * (p_od1_c - p_od_c)
          v(2 * k,     j) = v(2 * k,     j) - sc * (p_ev1_c - p_ev_c)
        end if
      end do

      if (mod(s, 2) == 1) then
        do concurrent (j = 2:ny - 1, k = 2:nx - 1)
          q_tmp(k, j) = q(k, j) + d_diff * &
               (q(k - 1, j) + q(k + 1, j) + q(k, j - 1) + q(k, j + 1) - 4.0_dp * q(k, j))
        end do
      else
        do concurrent (j = 2:ny - 1, k = 2:nx - 1)
          q(k, j) = q_tmp(k, j) + d_diff * &
               (q_tmp(k - 1, j) + q_tmp(k + 1, j) + q_tmp(k, j - 1) + q_tmp(k, j + 1) - 4.0_dp * q_tmp(k, j))
        end do
      end if
    end do

    do concurrent (j = 1:ny, k = 1:hx) local(jj, p_od, p_ev)
      jj = min(ny - 1, max(2, j))
      if (iand(jj, 1) == 0) then
        p_od = merge(pb(k, jj), pr(1, jj), k > 1)
        p_ev = merge(pr(k, jj), pb(hx, jj), k < hx)
      else
        p_od = merge(pr(k, jj), pb(1, jj), k > 1)
        p_ev = merge(pb(k, jj), pr(hx, jj), k < hx)
      end if
      p(2 * k - 1, j) = p_od
      p(2 * k,     j) = p_ev
    end do
    if (mod(steps, 2) == 1) then
      do concurrent (j = 2:ny - 1, k = 2:nx - 1)
        q(k, j) = q_tmp(k, j)
      end do
    end if
  end subroutine steps_diamond_dc_f64

  !> Bit-exact unit-stride Split Red/Black L2-cache temporal wavefront RB-SOR (real32).
  pure subroutine rbsor_wavefront_f32(p, div, nx, ny, h2, om, n_sor, pr, pb, dr, db)
    integer, intent(in) :: nx, ny, n_sor
    real(sp), intent(inout) :: p(nx, ny)
    real(sp), intent(in) :: div(nx, ny), h2, om
    real(sp), intent(out) :: pr(nx / 2, ny), pb(nx / 2, ny), dr(nx / 2, ny), db(nx / 2, ny)
    integer :: hx, k_done, k_blk, n_half, j_lead, stg, j, k, jj
    real(sp) :: om1, om_q, p_od, p_ev

    hx = nx / 2; om1 = 1.0_sp - om; om_q = om * 0.25_sp
    do j = 1, ny
      if (iand(j, 1) == 0) then
        do k = 1, hx
          pb(k, j) = p(2 * k - 1, j); pr(k, j) = p(2 * k, j)
          db(k, j) = h2 * div(2 * k - 1, j); dr(k, j) = h2 * div(2 * k, j)
        end do
      else
        do k = 1, hx
          pr(k, j) = p(2 * k - 1, j); pb(k, j) = p(2 * k, j)
          dr(k, j) = h2 * div(2 * k - 1, j); db(k, j) = h2 * div(2 * k, j)
        end do
      end if
    end do
    k_done = 0
    do while (k_done < n_sor)
      k_blk = min(5, n_sor - k_done); n_half = 2 * k_blk
      do j_lead = 2, (ny - 1) + (n_half - 1)
        do stg = 0, n_half - 1
          j = j_lead - stg
          if (j >= 2 .and. j <= ny - 1) call rbsor_row_f32(pr, pb, dr, db, hx, ny, j, iand(stg, 1), om1, om_q)
        end do
      end do
      k_done = k_done + k_blk
    end do
    do j = 1, ny
      jj = min(ny - 1, max(2, j))
      do k = 1, hx
        if (iand(jj, 1) == 0) then
          p_od = merge(pb(k, jj), pr(1, jj), k > 1)
          p_ev = merge(pr(k, jj), pb(hx, jj), k < hx)
        else
          p_od = merge(pr(k, jj), pb(1, jj), k > 1)
          p_ev = merge(pb(k, jj), pr(hx, jj), k < hx)
        end if
        p(2 * k - 1, j) = p_od; p(2 * k, j) = p_ev
      end do
    end do
  end subroutine rbsor_wavefront_f32

  !> Bit-exact unit-stride Split Red/Black L2-cache temporal wavefront RB-SOR (real64).
  pure subroutine rbsor_wavefront_f64(p, div, nx, ny, h2, om, n_sor, pr, pb, dr, db)
    integer, intent(in) :: nx, ny, n_sor
    real(dp), intent(inout) :: p(nx, ny)
    real(dp), intent(in) :: div(nx, ny), h2, om
    real(dp), intent(out) :: pr(nx / 2, ny), pb(nx / 2, ny), dr(nx / 2, ny), db(nx / 2, ny)
    integer :: hx, k_done, k_blk, n_half, j_lead, stg, j, k, jj
    real(dp) :: om1, om_q, p_od, p_ev

    hx = nx / 2; om1 = 1.0_dp - om; om_q = om * 0.25_dp
    do j = 1, ny
      if (iand(j, 1) == 0) then
        do k = 1, hx
          pb(k, j) = p(2 * k - 1, j); pr(k, j) = p(2 * k, j)
          db(k, j) = h2 * div(2 * k - 1, j); dr(k, j) = h2 * div(2 * k, j)
        end do
      else
        do k = 1, hx
          pr(k, j) = p(2 * k - 1, j); pb(k, j) = p(2 * k, j)
          dr(k, j) = h2 * div(2 * k - 1, j); db(k, j) = h2 * div(2 * k, j)
        end do
      end if
    end do
    k_done = 0
    do while (k_done < n_sor)
      k_blk = min(5, n_sor - k_done); n_half = 2 * k_blk
      do j_lead = 2, (ny - 1) + (n_half - 1)
        do stg = 0, n_half - 1
          j = j_lead - stg
          if (j >= 2 .and. j <= ny - 1) call rbsor_row_f64(pr, pb, dr, db, hx, ny, j, iand(stg, 1), om1, om_q)
        end do
      end do
      k_done = k_done + k_blk
    end do
    do j = 1, ny
      jj = min(ny - 1, max(2, j))
      do k = 1, hx
        if (iand(jj, 1) == 0) then
          p_od = merge(pb(k, jj), pr(1, jj), k > 1)
          p_ev = merge(pr(k, jj), pb(hx, jj), k < hx)
        else
          p_od = merge(pr(k, jj), pb(1, jj), k > 1)
          p_ev = merge(pb(k, jj), pr(hx, jj), k < hx)
        end if
        p(2 * k - 1, j) = p_od; p(2 * k, j) = p_ev
      end do
    end do
  end subroutine rbsor_wavefront_f64

  pure subroutine bc_p_neumann_f64(p, nx, ny)
    integer, intent(in) :: nx, ny
    real(dp), intent(inout) :: p(nx, ny)
    p(1, :) = p(2, :); p(nx, :) = p(nx - 1, :)
    p(:, 1) = p(:, 2); p(:, ny) = p(:, ny - 1)
  end subroutine bc_p_neumann_f64

  subroutine print_bench_header(unit_no, triad_gbs)
    integer, intent(in) :: unit_no
    real(dp), intent(in) :: triad_gbs
    write(unit_no, '(a)') '================================================================================'
    write(unit_no, '(a)') 'SWIRLTRAN BENCHMARK HARNESS'
    write(unit_no, '(a,a)') 'compiler: ', compiler_version()
    write(unit_no, '(a,a)') 'options:  ', compiler_options()
    write(unit_no, '(a,f7.2,a)') 'triad BW: ', triad_gbs, ' GB/s (real64 triad, 24 B/elem)'
    write(unit_no, '(a)') '--------------------------------------------------------------------------------'
    write(unit_no, '(a)') 'variant         prec   grid      MCUPS   [min..max]    ns/cell   GB/s  %BW  ok'
  end subroutine print_bench_header

  subroutine print_bench_row(unit_no, r)
    integer, intent(in) :: unit_no
    type(bench_row_t), intent(in) :: r
    character(len=10) :: gstr
    write(gstr, '(i0,a,i0)') r%nx, 'x', r%ny
    write(unit_no, '(a15,1x,a,i2,2x,a9,1x,f7.2,1x,a,f6.2,a,f6.2,a,1x,f7.2,1x,f6.2,1x,f4.0,a,1x,a)') &
         r%variant(1:15), 'f', r%prec_bits, gstr, r%median_mcups, &
         '[', r%min_mcups, '..', r%max_mcups, ']', &
         r%ns_per_cell, r%est_gbs, 100.0_dp * r%bw_frac, '%', &
         merge('PASS', 'FAIL', r%valid)
  end subroutine print_bench_row

  !> Append benchmark rows as JSON lines (one compact JSON object per line).
  subroutine write_bench_jsonl(path, rows, n, st)
    character(len=*), intent(in) :: path
    integer, intent(in) :: n
    type(bench_row_t), intent(in) :: rows(n)
    type(status_t), intent(out) :: st
    integer :: u, ios, cios, k, plen, ci, ic
    character(len=8) :: ck_hex

    st = status_ok()
    plen = len_trim(path)
    if (plen == 0 .or. plen > 240 .or. index(path(1:plen), '..') > 0 .or. &
        index(path(1:plen), '\') > 0 .or. index(path(1:plen), ':') > 0 .or. &
        index(path(1:plen), '//') > 0) then
      st = status_fail(STAT_INVALID_ARG, 'write_bench_jsonl: invalid output path')
      return
    end if
    do ci = 1, plen
      ic = iachar(path(ci:ci))
      if (ic < 32 .or. (ic >= 127 .and. ic <= 159)) then
        st = status_fail(STAT_INVALID_ARG, 'write_bench_jsonl: control char in output path')
        return
      end if
    end do
    open(newunit=u, file=trim(path), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'write_bench_jsonl: cannot open ' // trim(path))
      return
    end if
    do k = 1, n
      write(ck_hex, '(z8.8)') rows(k)%checksum
      write(u, '(a,a,a,a,a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a,es14.6,a,es14.6,a,es14.6,' // &
           'a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,es11.3,a,es11.3,a,a,a,a,a,a,a,a,a)', iostat=ios) &
           '{"variant":"', trim(rows(k)%variant), &
           '","solver":"', trim(rows(k)%solver), &
           '","prec_bits":', rows(k)%prec_bits, &
           ',"nx":', rows(k)%nx, ',"ny":', rows(k)%ny, &
           ',"steps":', rows(k)%steps, ',"reps":', rows(k)%reps, &
           ',"modeled_b_cell":', rows(k)%modeled_b_cell, &
           ',"median_mcups":', rows(k)%median_mcups, &
           ',"min_mcups":', rows(k)%min_mcups, &
           ',"max_mcups":', rows(k)%max_mcups, &
           ',"ns_per_cell":', rows(k)%ns_per_cell, &
           ',"est_gbs":', rows(k)%est_gbs, &
           ',"triad_gbs":', rows(k)%triad_gbs, &
           ',"bw_frac":', rows(k)%bw_frac, &
           ',"rel_l2_vs_loop":', rows(k)%rel_l2_vs_loop, &
           ',"rel_l2_vs_f64":', rows(k)%rel_l2_vs_f64, &
           ',"checksum":"0x', ck_hex, &
           '","valid":', merge('true ', 'false', rows(k)%valid), &
           ',"compiler":"', json_escape(compiler_version()), &
           '","options":"', json_escape(compiler_options()), '"}'
      if (ios /= 0) exit
    end do
    close(u, iostat=cios)
    if (ios /= 0 .or. cios /= 0) st = status_fail(STAT_IO_ERROR, 'write_bench_jsonl: write error')
  end subroutine write_bench_jsonl

  pure function json_escape(s) result(out)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: out
    integer :: i, ic
    out = ''
    do i = 1, len_trim(s)
      ic = iachar(s(i:i))
      if (ic < 32 .or. ic == 127) cycle
      if (s(i:i) == '"' .or. s(i:i) == '\') then
        out = out // '\' // s(i:i)
      else
        out = out // s(i:i)
      end if
    end do
  end function json_escape

  pure subroutine sort_dp(a, n)
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n)
    integer :: i, j
    real(dp) :: key
    do i = 2, n
      key = a(i)
      j = i - 1
      do while (j >= 1)
        if (a(j) <= key) exit
        a(j + 1) = a(j)
        j = j - 1
      end do
      a(j + 1) = key
    end do
  end subroutine sort_dp

  !> Standard SwirlMark resolution ladder tiers (Retro CRT -> 4K UHD).
  pure subroutine swirlmark_tier_spec(tier_idx, name, nx, ny, steps)
    integer, intent(in) :: tier_idx
    character(len=16), intent(out) :: name
    integer, intent(out) :: nx, ny, steps

    select case (tier_idx)
    case (1)
      name = 'Retro CRT';  nx =  160; ny =   96; steps = 80
    case (2)
      name = 'Ref 512';    nx =  512; ny =  512; steps = 20
    case (3)
      name = '720p HD';    nx = 1280; ny =  720; steps = 8
    case (4)
      name = '1080p FHD';  nx = 1920; ny = 1080; steps = 5
    case (5)
      name = '1440p QHD';  nx = 2560; ny = 1440; steps = 3
    case default
      name = '4K UHD';     nx = 3840; ny = 2160; steps = 2
    end select
  end subroutine swirlmark_tier_spec

  !> Low-memory device-resident real32 LBM initializer (avoids 1.8 GB f64 staging at 4K UHD).
  pure subroutine init_lbm_bench_sp(f, g, nx, ny)
    integer, intent(in) :: nx, ny
    real(sp), intent(out) :: f(nx, ny, 0:8), g(nx, ny, 0:4)
    integer :: i, j
    real(dp) :: kx, ky, x, y, ux0, uy0, rho0, t0, u2, bu, ux3, uy3, uxp, uxm
    real(dp), parameter :: W0 = 4.0_dp / 9.0_dp, WA = 1.0_dp / 9.0_dp, WD = 1.0_dp / 36.0_dp
    real(dp), parameter :: T0W = 1.0_dp / 3.0_dp, TAW = 1.0_dp / 6.0_dp

    kx = 2.0_dp * PI_DP / real(nx, dp)
    ky = 2.0_dp * PI_DP / real(ny, dp)
    do concurrent (j = 1:ny, i = 1:nx) local(x, y, ux0, uy0, rho0, t0, u2, bu, ux3, uy3, uxp, uxm)
      y = (real(j, dp) - 0.5_dp) * ky
      x = (real(i, dp) - 0.5_dp) * kx
      ux0 = -0.04_dp * cos(x) * sin(y)
      uy0 =  0.04_dp * sin(x) * cos(y)
      rho0 = 1.0_dp - 0.75_dp * 0.0016_dp * (cos(2.0_dp * x) + cos(2.0_dp * y))
      t0 = 0.5_dp + 0.3_dp * sin(x) * cos(y)
      u2 = 1.5_dp * (ux0 * ux0 + uy0 * uy0)
      bu = 1.0_dp - u2
      ux3 = 3.0_dp * ux0; uy3 = 3.0_dp * uy0
      uxp = ux3 + uy3;    uxm = ux3 - uy3
      f(i, j, 0) = real(W0 * rho0 * bu, sp)
      f(i, j, 1) = real(WA * rho0 * (bu + ux3 + 0.5_dp * ux3 * ux3), sp)
      f(i, j, 2) = real(WA * rho0 * (bu + uy3 + 0.5_dp * uy3 * uy3), sp)
      f(i, j, 3) = real(WA * rho0 * (bu - ux3 + 0.5_dp * ux3 * ux3), sp)
      f(i, j, 4) = real(WA * rho0 * (bu - uy3 + 0.5_dp * uy3 * uy3), sp)
      f(i, j, 5) = real(WD * rho0 * (bu + uxp + 0.5_dp * uxp * uxp), sp)
      f(i, j, 6) = real(WD * rho0 * (bu - uxm + 0.5_dp * uxm * uxm), sp)
      f(i, j, 7) = real(WD * rho0 * (bu - uxp + 0.5_dp * uxp * uxp), sp)
      f(i, j, 8) = real(WD * rho0 * (bu + uxm + 0.5_dp * uxm * uxm), sp)
      g(i, j, 0) = real(T0W * t0, sp)
      g(i, j, 1) = real(TAW * t0 * (1.0_dp + ux3), sp)
      g(i, j, 2) = real(TAW * t0 * (1.0_dp + uy3), sp)
      g(i, j, 3) = real(TAW * t0 * (1.0_dp - ux3), sp)
      g(i, j, 4) = real(TAW * t0 * (1.0_dp - uy3), sp)
    end do
  end subroutine init_lbm_bench_sp

  !> Device-resident real32 LBM initializer for Row-Bundled Padded SoA q(ldx, 0:13, ny).
  pure subroutine init_lbm_bundled_sp(q, nx, ny, ldx)
    integer, intent(in) :: nx, ny, ldx
    real(sp), intent(out) :: q(ldx, 0:13, ny)
    integer :: i, j
    real(dp) :: kx, ky, x, y, ux0, uy0, rho0, t0, u2, bu, ux3, uy3, uxp, uxm
    real(dp), parameter :: W0 = 4.0_dp / 9.0_dp, WA = 1.0_dp / 9.0_dp, WD = 1.0_dp / 36.0_dp
    real(dp), parameter :: T0W = 1.0_dp / 3.0_dp, TAW = 1.0_dp / 6.0_dp

    kx = 2.0_dp * PI_DP / real(nx, dp)
    ky = 2.0_dp * PI_DP / real(ny, dp)
    do concurrent (j = 1:ny, i = 1:nx) local(x, y, ux0, uy0, rho0, t0, u2, bu, ux3, uy3, uxp, uxm)
      y = (real(j, dp) - 0.5_dp) * ky
      x = (real(i, dp) - 0.5_dp) * kx
      ux0 = -0.04_dp * cos(x) * sin(y)
      uy0 =  0.04_dp * sin(x) * cos(y)
      rho0 = 1.0_dp - 0.75_dp * 0.0016_dp * (cos(2.0_dp * x) + cos(2.0_dp * y))
      t0 = 0.5_dp + 0.3_dp * sin(x) * cos(y)
      u2 = 1.5_dp * (ux0 * ux0 + uy0 * uy0)
      bu = 1.0_dp - u2
      ux3 = 3.0_dp * ux0; uy3 = 3.0_dp * uy0
      uxp = ux3 + uy3;    uxm = ux3 - uy3
      q(i,  0, j) = real(W0 * rho0 * bu, sp)
      q(i,  1, j) = real(WA * rho0 * (bu + ux3 + 0.5_dp * ux3 * ux3), sp)
      q(i,  2, j) = real(WA * rho0 * (bu + uy3 + 0.5_dp * uy3 * uy3), sp)
      q(i,  3, j) = real(WA * rho0 * (bu - ux3 + 0.5_dp * ux3 * ux3), sp)
      q(i,  4, j) = real(WA * rho0 * (bu - uy3 + 0.5_dp * uy3 * uy3), sp)
      q(i,  5, j) = real(WD * rho0 * (bu + uxp + 0.5_dp * uxp * uxp), sp)
      q(i,  6, j) = real(WD * rho0 * (bu - uxm + 0.5_dp * uxm * uxm), sp)
      q(i,  7, j) = real(WD * rho0 * (bu - uxp + 0.5_dp * uxp * uxp), sp)
      q(i,  8, j) = real(WD * rho0 * (bu + uxm + 0.5_dp * uxm * uxm), sp)
      q(i,  9, j) = real(T0W * t0, sp)
      q(i, 10, j) = real(TAW * t0 * (1.0_dp + ux3), sp)
      q(i, 11, j) = real(TAW * t0 * (1.0_dp + uy3), sp)
      q(i, 12, j) = real(TAW * t0 * (1.0_dp - ux3), sp)
      q(i, 13, j) = real(TAW * t0 * (1.0_dp - uy3), sp)
    end do
  end subroutine init_lbm_bundled_sp

  !> Run one SwirlMark tier (MAC RB-SOR20 + LBM D2Q9+D2Q5 in do_concurrent f32).
  subroutine run_swirlmark_tier(tier_idx, reps, triad_gbs, tier, st)
    integer, intent(in) :: tier_idx, reps
    real(dp), intent(in) :: triad_gbs
    type(swirlmark_tier_t), intent(out) :: tier
    type(status_t), intent(out) :: st
    call run_swirlmark_tier_variant(tier_idx, VAR_CONCURRENT, reps, triad_gbs, tier, st)
  end subroutine run_swirlmark_tier

  !> Run one SwirlMark tier with an explicit kernel variant (VAR_CONCURRENT for
  !> target CPU-MP/GPU offload, or VAR_LOOP for single-core CPU baseline).
  subroutine run_swirlmark_tier_variant(tier_idx, vid, reps, triad_gbs, tier, st)
    integer, intent(in) :: tier_idx, vid, reps
    real(dp), intent(in) :: triad_gbs
    type(swirlmark_tier_t), intent(out) :: tier
    type(status_t), intent(out) :: st
    integer :: nx, ny, steps, nrep, r, s, n_sor, ldx, ldx_rb
    real(sp), allocatable :: u(:, :), v(:, :), p(:, :), div(:, :), q(:, :), q_tmp(:, :)
    real(sp), allocatable :: pr(:, :), pb(:, :), dr(:, :), db(:, :)
    real(sp), allocatable :: p_rb(:, :, :), p_rb2(:, :, :), d_rb(:, :, :)
    real(sp), allocatable :: f(:, :, :), fn(:, :, :), g(:, :, :), gn(:, :, :)
    real(sp), allocatable :: qb(:, :, :)
    real(dp), allocatable :: times(:)
    real(sp) :: h, dt, d_diff, om, itf, itt, ga
    real(dp) :: cells_total
    integer(i64) :: c0, c1, crate, ck
    type(bench_row_t) :: chk_rows(6)
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    logical :: use_wf, is_gpu

    st = status_ok()
    if (tier_idx < 1 .or. tier_idx > SWIRLMARK_NUM_TIERS) then
      st = status_fail(STAT_INVALID_ARG, 'run_swirlmark_tier_variant: invalid tier index')
      return
    end if
    if (vid < 1 .or. vid > NUM_VARIANTS) then
      st = status_fail(STAT_INVALID_ARG, 'run_swirlmark_tier_variant: invalid variant id')
      return
    end if

    call swirlmark_tier_spec(tier_idx, tier%name, nx, ny, steps)
    tier%nx = nx
    tier%ny = ny
    tier%steps = steps
    nrep = max(3, reps)
    n_sor = 20

    ! On tier 1 primary variant, verify cross-variant correctness against explicit_loop.
    if (tier_idx == 1 .and. vid == VAR_CONCURRENT) then
      call run_bench_case(nx, ny, 8, n_sor, 5, triad_gbs, chk_rows, st)
      if (.not. status_is_ok(st)) return
      if (.not. chk_rows(VAR_CONCURRENT)%valid) then
        st = status_fail(STAT_INVALID_ARG, 'run_swirlmark_tier_variant: MAC variant verification failed')
        return
      end if
    end if

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    allocate(times(nrep))

    ! 1. MAC RB-SOR20 real32 timing.
    allocate(u(0:nx, ny), v(nx, 0:ny), p(nx, ny), div(nx, ny), q(nx, ny), q_tmp(nx, ny))
    call swirlmark_detect_target(tgt_id, tgt_lbl)
    use_wf = (vid == VAR_CONCURRENT .and. &
              (trim(tgt_id) == 'cpu-1t' .or. trim(tgt_id) == 'cpu-mp') .and. ny >= 48)
    ldx_rb = lbm_bundled_ldx(nx / 2)
    if (use_wf) then
      allocate(pr(nx / 2, ny), pb(nx / 2, ny), dr(nx / 2, ny), db(nx / 2, ny))
    else if (vid == VAR_CONCURRENT) then
      allocate(p_rb(ldx_rb, 0:1, ny), p_rb2(ldx_rb, 0:1, ny), d_rb(ldx_rb, 0:1, ny))
    end if
    h = 1.0_sp / real(ny, sp)
    dt = 0.01_sp
    d_diff = 0.05_sp
    om = real(2.0_dp / (1.0_dp + sin(PI_DP / real(max(nx, ny), dp))), sp)

    call init_bench_fields_f32(u, v, p, q, nx, ny, h)
    if (use_wf) then
      call steps_diamond_dc_f32(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, om, n_sor, 1)
    else if (vid == VAR_CONCURRENT) then
      call steps_dc_f32(u, v, p, q, q_tmp, p_rb, p_rb2, d_rb, ldx_rb, nx, ny, h, dt, d_diff, om, n_sor, 1)
    else
      call step_f32(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, om, n_sor)
    end if

    do r = 1, nrep
      call init_bench_fields_f32(u, v, p, q, nx, ny, h)
      call system_clock(c0)
      if (use_wf) then
        call steps_diamond_dc_f32(u, v, p, q, q_tmp, pr, pb, dr, db, nx, ny, h, dt, d_diff, om, n_sor, steps)
      else if (vid == VAR_CONCURRENT) then
        call steps_dc_f32(u, v, p, q, q_tmp, p_rb, p_rb2, d_rb, ldx_rb, nx, ny, h, dt, d_diff, om, n_sor, steps)
      else
        do s = 1, steps
          call step_f32(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, om, n_sor)
        end do
      end if
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    ck = bit_checksum_sp(p, bit_checksum_sp(q))
    call fill_row_metrics(tier%mac_row, vid, PREC_F32, nx, ny, steps, n_sor, &
         nrep, triad_gbs, times, ck)
    tier%mac_row%valid = .true.
    tier%mac_fps = real(steps, dp) / max(tier%mac_row%median_s, 1.0e-9_dp)
    if (allocated(pr)) deallocate(pr, pb, dr, db)
    if (allocated(p_rb)) deallocate(p_rb, p_rb2, d_rb)
    deallocate(u, v, p, div, q, q_tmp)

    ! 2. LBM D2Q9 + D2Q5 real32 timing (1-array bit-exact AA-pattern on VAR_CONCURRENT).
    itf = 1.0_sp / 0.75_sp
    itt = 1.0_sp / 0.80_sp
    ga  = 1.0e-4_sp
    is_gpu = (tgt_id(1:3) == 'gpu')

    if (vid == VAR_CONCURRENT) then
      ldx = lbm_bundled_ldx(nx)
      allocate(qb(ldx, 0:13, ny))
      call init_lbm_bundled_sp(qb, nx, ny, ldx)
      call lbm_bench_step_aa_sp(qb, nx, ny, ldx, itf, itt, ga, .true., is_gpu)
      call lbm_bench_step_aa_sp(qb, nx, ny, ldx, itf, itt, ga, .false., is_gpu)

      do r = 1, nrep
        call init_lbm_bundled_sp(qb, nx, ny, ldx)
        call system_clock(c0)
        do s = 1, steps
          call lbm_bench_step_aa_sp(qb, nx, ny, ldx, itf, itt, ga, mod(s, 2) == 1, is_gpu)
        end do
        call system_clock(c1)
        times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
      end do
      tier%lbm_row%checksum = bit_checksum_sp(qb(1:nx, 0, 1:ny))
      deallocate(qb)
    else
      allocate(f(nx, ny, 0:8), fn(nx, ny, 0:8), g(nx, ny, 0:4), gn(nx, ny, 0:4))
      call init_lbm_bench_sp(f, g, nx, ny)
      call lbm_bench_step_sp(f, fn, g, gn, nx, ny, itf, itt, ga, vid)

      do r = 1, nrep
        call init_lbm_bench_sp(f, g, nx, ny)
        call system_clock(c0)
        do s = 1, steps
          if (mod(s, 2) == 1) then
            call lbm_bench_step_sp(f, fn, g, gn, nx, ny, itf, itt, ga, vid)
          else
            call lbm_bench_step_sp(fn, f, gn, g, nx, ny, itf, itt, ga, vid)
          end if
        end do
        call system_clock(c1)
        times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
      end do
      if (mod(steps, 2) == 1) then
        tier%lbm_row%checksum = bit_checksum_sp(fn(:, :, 0))
      else
        tier%lbm_row%checksum = bit_checksum_sp(f(:, :, 0))
      end if
      deallocate(f, fn, g, gn)
    end if

    call sort_dp(times, nrep)
    cells_total = real(nx, dp) * real(ny, dp) * real(steps, dp)
    tier%lbm_row%variant = variant_name(vid)
    tier%lbm_row%solver = 'lbm_d2q9_d2q5'
    tier%lbm_row%prec_bits = PREC_F32
    tier%lbm_row%nx = nx; tier%lbm_row%ny = ny
    tier%lbm_row%steps = steps; tier%lbm_row%n_sor = 0; tier%lbm_row%reps = nrep
    tier%lbm_row%modeled_b_cell = 112
    tier%lbm_row%median_s = times((nrep + 1) / 2)
    tier%lbm_row%min_s = times(1); tier%lbm_row%max_s = times(nrep)
    tier%lbm_row%median_mcups = (cells_total * 1.0e-6_dp) / tier%lbm_row%median_s
    tier%lbm_row%min_mcups = (cells_total * 1.0e-6_dp) / tier%lbm_row%max_s
    tier%lbm_row%max_mcups = (cells_total * 1.0e-6_dp) / tier%lbm_row%min_s
    tier%lbm_row%ns_per_cell = (tier%lbm_row%median_s * 1.0e9_dp) / cells_total
    tier%lbm_row%est_gbs = (112.0_dp * cells_total * 1.0e-9_dp) / tier%lbm_row%median_s
    tier%lbm_row%triad_gbs = triad_gbs
    tier%lbm_row%bw_frac = tier%lbm_row%est_gbs / max(triad_gbs, 1.0e-9_dp)
    tier%lbm_row%valid = .true.
    tier%lbm_fps = real(steps, dp) / max(tier%lbm_row%median_s, 1.0e-9_dp)

    deallocate(times)
  end subroutine run_swirlmark_tier_variant

  !> Compute composite SwirlMark score and SwirlMark tier verdict.
  pure subroutine swirlmark_compute_score(tiers, ntiers, score, verdict)
    integer, intent(in) :: ntiers
    type(swirlmark_tier_t), intent(in) :: tiers(ntiers)
    integer, intent(out) :: score
    character(len=28), intent(out) :: verdict
    integer :: k, best_rank
    real(dp) :: log_sum, combined, fps_k

    log_sum = 0.0_dp
    do k = 1, ntiers
      combined = max(1.0e-3_dp, 0.5_dp * (tiers(k)%mac_row%median_mcups + tiers(k)%lbm_row%median_mcups))
      log_sum = log_sum + log(combined)
    end do
    score = max(1, nint(10.0_dp * exp(log_sum / real(max(1, ntiers), dp))))

    best_rank = 0
    do k = 1, ntiers
      fps_k = max(tiers(k)%mac_fps, tiers(k)%lbm_fps)
      if (tiers(k)%nx >= 3840 .and. fps_k >= 30.0_dp) then
        best_rank = max(best_rank, 5)
      else if (tiers(k)%nx >= 2560 .and. fps_k >= 30.0_dp) then
        best_rank = max(best_rank, 4)
      else if (tiers(k)%nx >= 1920 .and. fps_k >= 30.0_dp) then
        best_rank = max(best_rank, 3)
      else if (tiers(k)%nx >= 1280 .and. fps_k >= 30.0_dp) then
        best_rank = max(best_rank, 2)
      else if (tiers(k)%nx >= 160 .and. fps_k >= 60.0_dp) then
        best_rank = max(best_rank, 1)
      end if
    end do

    select case (best_rank)
    case (5); verdict = '4K EXASCALE READY'
    case (4); verdict = '1440P QHD TITAN'
    case (3); verdict = '1080P FHD CRUISER'
    case (2); verdict = '720P HD WORKSTATION'
    case (1); verdict = 'RETRO CRT READY'
    case default; verdict = 'VINTAGE TERMINAL'
    end select
  end subroutine swirlmark_compute_score

end module swirltran_bench_impl

! Keep existing Fortran callers source-compatible while exposing the new names.
module swirltran_bench
  use swirltran_bench_impl, only: VAR_LOOP, VAR_ARRAY, VAR_CONCURRENT, NUM_VARIANTS, PREC_F32, PREC_F64, &
       bench_row_t, variant_name, measure_triad_gbs, measure_triad_dc_gbs, swirlmark_detect_target, &
       fma_apply, measure_fma_gflops, measure_fma_peak_f32_gflops, measure_fma_peak_f64_gflops, &
       run_bench_case, run_lbm_bench_case, print_bench_header, &
       print_bench_row, write_bench_jsonl, SWIRLMARK_NUM_TIERS, swirlmark_tier_t, swirlmark_tier_spec, &
       run_swirlmark_tier, run_swirlmark_tier_variant, swirlmark_compute_score, &
       rbsor_wavefront_f32, rbsor_wavefront_f64, sor_gpu_scalar_w2_f32, &
       sor_gpu_bundled_w2_f32, q_wavefront_w2_f32
  use swirltran_bench_impl, only: crysis_num_tiers => swirlmark_num_tiers, &
       crysis_tier_t => swirlmark_tier_t, crysis_tier_spec => swirlmark_tier_spec, &
       run_crysis_tier => run_swirlmark_tier, crysis_compute_score => swirlmark_compute_score
  implicit none
end module swirltran_bench
