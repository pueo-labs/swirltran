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
  use swirltran_lbm, only: lbm_eq9_dp, lbm_eq5_dp, lbm_bench_step_sp, lbm_bench_step_dp
  implicit none
  private

  public :: VAR_LOOP, VAR_ARRAY, VAR_CONCURRENT, NUM_VARIANTS
  public :: PREC_F32, PREC_F64, SWIRLMARK_NUM_TIERS
  public :: bench_row_t, swirlmark_tier_t
  public :: variant_name, measure_triad_gbs, measure_triad_dc_gbs, swirlmark_detect_target
  public :: run_bench_case, run_lbm_bench_case, print_bench_header, print_bench_row, write_bench_jsonl
  public :: swirlmark_tier_spec, run_swirlmark_tier, run_swirlmark_tier_variant, swirlmark_compute_score
  public :: rbsor_wavefront_f32, rbsor_wavefront_f64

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

  !> Parallel / offloadable STREAM-like triad kernel using Fortran 2018 do concurrent.
  !> Measures true multi-core CPU or GPU device memory bandwidth when compiled with
  !> do-concurrent parallelization or offload flags; matches measure_triad_gbs on 1T CPU.
  subroutine measure_triad_dc_gbs(n_elems, reps, gbs_med, gbs_min, gbs_max)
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
    do concurrent (i = 1:n_elems)
      b(i) = real(mod(i, 997), dp) * 1.0e-3_dp
      c(i) = real(mod(i * 7, 991), dp) * 1.0e-3_dp
      a(i) = 0.0_dp
    end do

    ! Warm-up pass (excluded from timing).
    do concurrent (i = 1:n_elems)
      a(i) = b(i) + scalar * c(i)
    end do
    sink = a(n_elems / 2)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    chk = 0.0_dp
    do r = 1, nrep
      scalar = 1.000001_dp + 1.0e-6_dp * real(r, dp)
      call system_clock(c0)
      do concurrent (i = 1:n_elems)
        a(i) = b(i) + scalar * c(i)
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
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
    real(dp) :: kx, ky, x, y, ux0, uy0, rho0, t0, feq(0:8), geq(0:4)

    kx = 2.0_dp * PI_DP / real(nx, dp)
    ky = 2.0_dp * PI_DP / real(ny, dp)
    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * ky
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * kx
        ux0 = -0.04_dp * cos(x) * sin(y)
        uy0 =  0.04_dp * sin(x) * cos(y)
        rho0 = 1.0_dp - 0.75_dp * 0.0016_dp * (cos(2.0_dp * x) + cos(2.0_dp * y))
        t0 = 0.5_dp + 0.3_dp * sin(x) * cos(y)
        call lbm_eq9_dp(rho0, ux0, uy0, feq)
        call lbm_eq5_dp(t0, ux0, uy0, geq)
        f(i, j, 0:8) = feq
        g(i, j, 0:4) = geq
      end do
    end do
  end subroutine init_lbm_bench_dp

  subroutine time_lbm_f32(vid, nx, ny, steps, nrep, triad_gbs, row, f_out64, g_out64)
    integer, intent(in) :: vid, nx, ny, steps, nrep
    real(dp), intent(in) :: triad_gbs
    type(bench_row_t), intent(out) :: row
    real(dp), intent(out) :: f_out64(nx, ny, 0:8), g_out64(nx, ny, 0:4)
    real(dp), allocatable :: f0_dp(:, :, :), g0_dp(:, :, :)
    real(sp), allocatable :: f(:, :, :), fn(:, :, :), g(:, :, :), gn(:, :, :)
    real(dp), allocatable :: times(:)
    real(sp) :: itf, itt, ga
    integer(i64) :: c0, c1, crate
    integer :: r, s
    real(dp) :: cells_total

    allocate(f0_dp(nx, ny, 0:8), g0_dp(nx, ny, 0:4))
    allocate(f(nx, ny, 0:8), fn(nx, ny, 0:8), g(nx, ny, 0:4), gn(nx, ny, 0:4))
    allocate(times(nrep))
    call init_lbm_bench_dp(f0_dp, g0_dp, nx, ny)
    itf = 1.0_sp / 0.75_sp
    itt = 1.0_sp / 0.80_sp
    ga  = 1.0e-4_sp

    ! Warm-up (excluded from timing).
    f = real(f0_dp, sp); g = real(g0_dp, sp)
    call lbm_bench_step_sp(f, fn, g, gn, nx, ny, itf, itt, ga, vid)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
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
    deallocate(f0_dp, g0_dp, f, fn, g, gn, times)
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
    real(dp), allocatable :: times(:)
    real(sp) :: h, dt, omega, d_diff
    integer(i64) :: c0, c1, crate
    integer :: r, s

    allocate(u(0:nx, ny), v(nx, 0:ny), p(nx, ny), div(nx, ny), q(nx, ny), q_tmp(nx, ny))
    allocate(times(nrep))
    h = 1.0_sp / real(ny, sp)
    dt = 0.01_sp
    d_diff = 0.05_sp
    omega = real(2.0_dp / (1.0_dp + sin(PI_DP / real(max(nx, ny), dp))), sp)

    ! Warm-up run (excluded from timing).
    call init_bench_fields_f32(u, v, p, q, nx, ny, h)
    call step_f32(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, omega, n_sor)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nrep
      call init_bench_fields_f32(u, v, p, q, nx, ny, h)
      call system_clock(c0)
      do s = 1, steps
        call step_f32(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, omega, n_sor)
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    p_final64 = real(p, dp) + real(q, dp)
    call fill_row_metrics(row, vid, PREC_F32, nx, ny, steps, n_sor, nrep, &
         triad_gbs, times, bit_checksum_sp(p, bit_checksum_sp(q)))
    deallocate(u, v, p, div, q, q_tmp, times)
  end subroutine time_variant_f32

  !> Time one real64 variant (warm-up + nrep timed repetitions, 64-bit system_clock).
  subroutine time_variant_f64(vid, nx, ny, steps, n_sor, nrep, triad_gbs, row, p_final64)
    integer, intent(in) :: vid, nx, ny, steps, n_sor, nrep
    real(dp), intent(in) :: triad_gbs
    type(bench_row_t), intent(out) :: row
    real(dp), intent(out) :: p_final64(nx, ny)
    real(dp), allocatable :: u(:, :), v(:, :), p(:, :), div(:, :), q(:, :), q_tmp(:, :)
    real(dp), allocatable :: times(:)
    real(dp) :: h, dt, omega, d_diff
    integer(i64) :: c0, c1, crate
    integer :: r, s

    allocate(u(0:nx, ny), v(nx, 0:ny), p(nx, ny), div(nx, ny), q(nx, ny), q_tmp(nx, ny))
    allocate(times(nrep))
    h = 1.0_dp / real(ny, dp)
    dt = 0.01_dp
    d_diff = 0.05_dp
    omega = 2.0_dp / (1.0_dp + sin(PI_DP / real(max(nx, ny), dp)))

    ! Warm-up run (excluded from timing).
    call init_bench_fields_f64(u, v, p, q, nx, ny, h)
    call step_f64(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, omega, n_sor)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nrep
      call init_bench_fields_f64(u, v, p, q, nx, ny, h)
      call system_clock(c0)
      do s = 1, steps
        call step_f64(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, omega, n_sor)
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    p_final64 = p + q
    call fill_row_metrics(row, vid, PREC_F64, nx, ny, steps, n_sor, nrep, &
         triad_gbs, times, bit_checksum_dp(p, bit_checksum_dp(q)))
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
    real(dp) :: x, y
    integer :: i, j

    u = 0.0_sp; v = 0.0_sp; p = 0.0_sp
    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * real(h, dp)
      do i = 1, nx - 1
        x = real(i, dp) * real(h, dp)
        u(i, j) = real(sin(PI_DP * x) * cos(PI_DP * y) + 0.15_dp * sin(2.0_dp * PI_DP * x), sp)
      end do
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * real(h, dp)
        q(i, j) = real(0.5_dp + 0.5_dp * cos(PI_DP * x) * cos(PI_DP * y), sp)
      end do
    end do
    do j = 1, ny - 1
      y = real(j, dp) * real(h, dp)
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * real(h, dp)
        v(i, j) = real(-cos(PI_DP * x) * sin(PI_DP * y), sp)
      end do
    end do
  end subroutine init_bench_fields_f32

  pure subroutine init_bench_fields_f64(u, v, p, q, nx, ny, h)
    integer, intent(in) :: nx, ny
    real(dp), intent(out) :: u(0:nx, ny), v(nx, 0:ny), p(nx, ny), q(nx, ny)
    real(dp), intent(in) :: h
    real(dp) :: x, y
    integer :: i, j

    u = 0.0_dp; v = 0.0_dp; p = 0.0_dp
    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * h
      do i = 1, nx - 1
        x = real(i, dp) * h
        u(i, j) = sin(PI_DP * x) * cos(PI_DP * y) + 0.15_dp * sin(2.0_dp * PI_DP * x)
      end do
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        q(i, j) = 0.5_dp + 0.5_dp * cos(PI_DP * x) * cos(PI_DP * y)
      end do
    end do
    do j = 1, ny - 1
      y = real(j, dp) * h
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * h
        v(i, j) = -cos(PI_DP * x) * sin(PI_DP * y)
      end do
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

  !> Bit-exact unit-stride Split Red/Black L2-cache temporal wavefront RB-SOR (real32).
  !> Takes preallocated (nx/2, ny) scratch planes so callers incur zero per-step heap traffic.
  pure subroutine rbsor_wavefront_f32(p, div, nx, ny, h2, om, n_sor, pr, pb, dr, db)
    integer, intent(in) :: nx, ny, n_sor
    real(sp), intent(inout) :: p(nx, ny)
    real(sp), intent(in) :: div(nx, ny), h2, om
    real(sp), intent(out) :: pr(nx / 2, ny), pb(nx / 2, ny), dr(nx / 2, ny), db(nx / 2, ny)
    integer :: hx, k_done, k_blk, n_half, j_lead, stg, j, c, k
    real(sp) :: om1, om_q, s

    hx = nx / 2
    om1 = 1.0_sp - om
    om_q = om * 0.25_sp

    do j = 1, ny
      if (iand(j, 1) == 0) then
        do k = 1, hx
          pb(k, j) = p(2 * k - 1, j)
          pr(k, j) = p(2 * k,     j)
          db(k, j) = h2 * div(2 * k - 1, j)
          dr(k, j) = h2 * div(2 * k,     j)
        end do
      else
        do k = 1, hx
          pr(k, j) = p(2 * k - 1, j)
          pb(k, j) = p(2 * k,     j)
          dr(k, j) = h2 * div(2 * k - 1, j)
          db(k, j) = h2 * div(2 * k,     j)
        end do
      end if
    end do

    k_done = 0
    do while (k_done < n_sor)
      k_blk = min(5, n_sor - k_done)
      n_half = 2 * k_blk
      do j_lead = 2, (ny - 1) + (n_half - 1)
        do stg = 0, n_half - 1
          j = j_lead - stg
          if (j < 2 .or. j > ny - 1) cycle
          c = iand(stg, 1)
          if (c == 0) then
            ! Update Red (i+j even) from unit-stride Black neighbors.
            if (iand(j, 1) == 0) then
              do concurrent (k = 1:hx - 1) local(s)
                s = pb(k, j) + pb(k + 1, j) + pb(k, j - 1) + pb(k, j + 1)
                pr(k, j) = om1 * pr(k, j) + om_q * (s - dr(k, j))
              end do
              pb(1, j)  = pr(1, j)
              pr(hx, j) = pb(hx, j)
            else
              do concurrent (k = 2:hx) local(s)
                s = pb(k - 1, j) + pb(k, j) + pb(k, j - 1) + pb(k, j + 1)
                pr(k, j) = om1 * pr(k, j) + om_q * (s - dr(k, j))
              end do
              pr(1, j)  = pb(1, j)
              pb(hx, j) = pr(hx, j)
            end if
          else
            ! Update Black (i+j odd) from unit-stride Red neighbors.
            if (iand(j, 1) == 0) then
              do concurrent (k = 2:hx) local(s)
                s = pr(k - 1, j) + pr(k, j) + pr(k, j - 1) + pr(k, j + 1)
                pb(k, j) = om1 * pb(k, j) + om_q * (s - db(k, j))
              end do
              pb(1, j)  = pr(1, j)
              pr(hx, j) = pb(hx, j)
            else
              do concurrent (k = 1:hx - 1) local(s)
                s = pr(k, j) + pr(k + 1, j) + pr(k, j - 1) + pr(k, j + 1)
                pb(k, j) = om1 * pb(k, j) + om_q * (s - db(k, j))
              end do
              pr(1, j)  = pb(1, j)
              pb(hx, j) = pr(hx, j)
            end if
          end if
          if (j == 2) then
            pr(1:hx, 1) = pb(1:hx, 2)
            pb(1:hx, 1) = pr(1:hx, 2)
          end if
          if (j == ny - 1) then
            pr(1:hx, ny) = pb(1:hx, ny - 1)
            pb(1:hx, ny) = pr(1:hx, ny - 1)
          end if
        end do
      end do
      k_done = k_done + k_blk
    end do

    do j = 1, ny
      if (iand(j, 1) == 0) then
        do k = 1, hx
          p(2 * k - 1, j) = pb(k, j)
          p(2 * k,     j) = pr(k, j)
        end do
      else
        do k = 1, hx
          p(2 * k - 1, j) = pr(k, j)
          p(2 * k,     j) = pb(k, j)
        end do
      end if
    end do
  end subroutine rbsor_wavefront_f32

  !> Bit-exact unit-stride Split Red/Black L2-cache temporal wavefront RB-SOR (real64).
  pure subroutine rbsor_wavefront_f64(p, div, nx, ny, h2, om, n_sor, pr, pb, dr, db)
    integer, intent(in) :: nx, ny, n_sor
    real(dp), intent(inout) :: p(nx, ny)
    real(dp), intent(in) :: div(nx, ny), h2, om
    real(dp), intent(out) :: pr(nx / 2, ny), pb(nx / 2, ny), dr(nx / 2, ny), db(nx / 2, ny)
    integer :: hx, k_done, k_blk, n_half, j_lead, stg, j, c, k
    real(dp) :: om1, om_q, s

    hx = nx / 2
    om1 = 1.0_dp - om
    om_q = om * 0.25_dp

    do j = 1, ny
      if (iand(j, 1) == 0) then
        do k = 1, hx
          pb(k, j) = p(2 * k - 1, j)
          pr(k, j) = p(2 * k,     j)
          db(k, j) = h2 * div(2 * k - 1, j)
          dr(k, j) = h2 * div(2 * k,     j)
        end do
      else
        do k = 1, hx
          pr(k, j) = p(2 * k - 1, j)
          pb(k, j) = p(2 * k,     j)
          dr(k, j) = h2 * div(2 * k - 1, j)
          db(k, j) = h2 * div(2 * k,     j)
        end do
      end if
    end do

    k_done = 0
    do while (k_done < n_sor)
      k_blk = min(5, n_sor - k_done)
      n_half = 2 * k_blk
      do j_lead = 2, (ny - 1) + (n_half - 1)
        do stg = 0, n_half - 1
          j = j_lead - stg
          if (j < 2 .or. j > ny - 1) cycle
          c = iand(stg, 1)
          if (c == 0) then
            if (iand(j, 1) == 0) then
              do concurrent (k = 1:hx - 1) local(s)
                s = pb(k, j) + pb(k + 1, j) + pb(k, j - 1) + pb(k, j + 1)
                pr(k, j) = om1 * pr(k, j) + om_q * (s - dr(k, j))
              end do
              pb(1, j)  = pr(1, j)
              pr(hx, j) = pb(hx, j)
            else
              do concurrent (k = 2:hx) local(s)
                s = pb(k - 1, j) + pb(k, j) + pb(k, j - 1) + pb(k, j + 1)
                pr(k, j) = om1 * pr(k, j) + om_q * (s - dr(k, j))
              end do
              pr(1, j)  = pb(1, j)
              pb(hx, j) = pr(hx, j)
            end if
          else
            if (iand(j, 1) == 0) then
              do concurrent (k = 2:hx) local(s)
                s = pr(k - 1, j) + pr(k, j) + pr(k, j - 1) + pr(k, j + 1)
                pb(k, j) = om1 * pb(k, j) + om_q * (s - db(k, j))
              end do
              pb(1, j)  = pr(1, j)
              pr(hx, j) = pb(hx, j)
            else
              do concurrent (k = 1:hx - 1) local(s)
                s = pr(k, j) + pr(k + 1, j) + pr(k, j - 1) + pr(k, j + 1)
                pb(k, j) = om1 * pb(k, j) + om_q * (s - db(k, j))
              end do
              pr(1, j)  = pb(1, j)
              pb(hx, j) = pr(hx, j)
            end if
          end if
          if (j == 2) then
            pr(1:hx, 1) = pb(1:hx, 2)
            pb(1:hx, 1) = pr(1:hx, 2)
          end if
          if (j == ny - 1) then
            pr(1:hx, ny) = pb(1:hx, ny - 1)
            pb(1:hx, ny) = pr(1:hx, ny - 1)
          end if
        end do
      end do
      k_done = k_done + k_blk
    end do

    do j = 1, ny
      if (iand(j, 1) == 0) then
        do k = 1, hx
          p(2 * k - 1, j) = pb(k, j)
          p(2 * k,     j) = pr(k, j)
        end do
      else
        do k = 1, hx
          p(2 * k - 1, j) = pr(k, j)
          p(2 * k,     j) = pb(k, j)
        end do
      end if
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
    write(unit_no, '(a,f7.2,a)') 'triad BW: ', triad_gbs, ' GB/s (own Fortran real64 triad, 24 B/elem)'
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

  !> Low-memory real32 LBM initializer (avoids 1.8 GB f64 staging at 4K UHD).
  pure subroutine init_lbm_bench_sp(f, g, nx, ny)
    integer, intent(in) :: nx, ny
    real(sp), intent(out) :: f(nx, ny, 0:8), g(nx, ny, 0:4)
    integer :: i, j
    real(dp) :: kx, ky, x, y, ux0, uy0, rho0, t0, feq(0:8), geq(0:4)

    kx = 2.0_dp * PI_DP / real(nx, dp)
    ky = 2.0_dp * PI_DP / real(ny, dp)
    do j = 1, ny
      y = (real(j, dp) - 0.5_dp) * ky
      do i = 1, nx
        x = (real(i, dp) - 0.5_dp) * kx
        ux0 = -0.04_dp * cos(x) * sin(y)
        uy0 =  0.04_dp * sin(x) * cos(y)
        rho0 = 1.0_dp - 0.75_dp * 0.0016_dp * (cos(2.0_dp * x) + cos(2.0_dp * y))
        t0 = 0.5_dp + 0.3_dp * sin(x) * cos(y)
        call lbm_eq9_dp(rho0, ux0, uy0, feq)
        call lbm_eq5_dp(t0, ux0, uy0, geq)
        f(i, j, 0:8) = real(feq, sp)
        g(i, j, 0:4) = real(geq, sp)
      end do
    end do
  end subroutine init_lbm_bench_sp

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
    integer :: nx, ny, steps, nrep, r, s, n_sor
    real(sp), allocatable :: u(:, :), v(:, :), p(:, :), div(:, :), q(:, :), q_tmp(:, :)
    real(sp), allocatable :: f(:, :, :), fn(:, :, :), g(:, :, :), gn(:, :, :)
    real(dp), allocatable :: times(:)
    real(sp) :: h, dt, d_diff, om, itf, itt, ga
    real(dp) :: cells_total
    integer(i64) :: c0, c1, crate, ck
    type(bench_row_t) :: chk_rows(6)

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
    h = 1.0_sp / real(ny, sp)
    dt = 0.01_sp
    d_diff = 0.05_sp
    om = real(2.0_dp / (1.0_dp + sin(PI_DP / real(max(nx, ny), dp))), sp)

    call init_bench_fields_f32(u, v, p, q, nx, ny, h)
    call step_f32(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, om, n_sor)

    do r = 1, nrep
      call init_bench_fields_f32(u, v, p, q, nx, ny, h)
      call system_clock(c0)
      do s = 1, steps
        call step_f32(vid, u, v, p, div, q, q_tmp, nx, ny, h, dt, d_diff, om, n_sor)
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    ck = bit_checksum_sp(p, bit_checksum_sp(q))
    call fill_row_metrics(tier%mac_row, vid, PREC_F32, nx, ny, steps, n_sor, &
         nrep, triad_gbs, times, ck)
    tier%mac_row%valid = .true.
    tier%mac_fps = real(steps, dp) / max(tier%mac_row%median_s, 1.0e-9_dp)
    deallocate(u, v, p, div, q, q_tmp)

    ! 2. LBM D2Q9 + D2Q5 real32 timing.
    allocate(f(nx, ny, 0:8), fn(nx, ny, 0:8), g(nx, ny, 0:4), gn(nx, ny, 0:4))
    itf = 1.0_sp / 0.75_sp
    itt = 1.0_sp / 0.80_sp
    ga  = 1.0e-4_sp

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
    if (mod(steps, 2) == 1) then
      tier%lbm_row%checksum = bit_checksum_sp(fn(:, :, 0))
    else
      tier%lbm_row%checksum = bit_checksum_sp(f(:, :, 0))
    end if
    tier%lbm_row%valid = .true.
    tier%lbm_fps = real(steps, dp) / max(tier%lbm_row%median_s, 1.0e-9_dp)

    deallocate(f, fn, g, gn, times)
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
       run_bench_case, run_lbm_bench_case, print_bench_header, &
       print_bench_row, write_bench_jsonl, SWIRLMARK_NUM_TIERS, swirlmark_tier_t, swirlmark_tier_spec, &
       run_swirlmark_tier, run_swirlmark_tier_variant, swirlmark_compute_score, rbsor_wavefront_f32, rbsor_wavefront_f64
  use swirltran_bench_impl, only: crysis_num_tiers => swirlmark_num_tiers, &
       crysis_tier_t => swirlmark_tier_t, crysis_tier_spec => swirlmark_tier_spec, &
       run_crysis_tier => run_swirlmark_tier, crysis_compute_score => swirlmark_compute_score
  implicit none
end module swirltran_bench
