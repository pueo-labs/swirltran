!> Unit and correctness-receipt tests for Wave 3 benchmark harness (issue #8).
program check_bench
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_bench, only: VAR_LOOP, SWIRLMARK_NUM_TIERS, bench_row_t, swirlmark_tier_t, &
       measure_triad_gbs, measure_triad_dc_gbs, measure_fma_gflops, &
       measure_fma_peak_f32_gflops, measure_fma_peak_f64_gflops, swirlmark_detect_target, &
       run_bench_case, run_lbm_bench_case, write_bench_jsonl, &
       swirlmark_tier_spec, run_swirlmark_tier, run_swirlmark_tier_variant, &
       swirlmark_compute_score, rbsor_wavefront_f32, rbsor_wavefront_f64, &
       sor_gpu_scalar_w2_f32, sor_gpu_bundled_w2_f32, q_wavefront_w2_f32
  implicit none

  integer :: failures, k, u, ios
  real(dp) :: triad_med, triad_min, triad_max, dc_med, dc_min, dc_max
  real(dp) :: axpy_med, axpy_min, axpy_max, pk32_med, pk32_min, pk32_max, pk64_med, pk64_min, pk64_max
  type(bench_row_t) :: rows(6)
  type(swirlmark_tier_t) :: ctier(1), ltier(1)
  type(status_t) :: st
  character(len=*), parameter :: TMP_JSONL = 'swirltran_bench_test.jsonl'
  character(len=512) :: line
  character(len=16) :: tname, tgt_id
  character(len=32) :: tgt_lbl
  character(len=28) :: verdict
  integer :: nlines, tnx, tny, tsteps, cscore

  failures = 0

  ! 1. Triad bandwidth kernels (explicit_loop + do_concurrent) sanity.
  call measure_triad_gbs(200000, 5, triad_med, triad_min, triad_max)
  call expect(triad_med > 0.01_dp .and. triad_min <= triad_med .and. triad_med <= triad_max, &
       'triad bandwidth kernel returns ordered positive GB/s')
  call measure_triad_dc_gbs(200000, 5, dc_med, dc_min, dc_max)
  call expect(dc_med > 0.01_dp .and. dc_min <= dc_med .and. dc_med <= dc_max, &
       'do_concurrent triad bandwidth kernel returns ordered positive GB/s')
  call measure_fma_gflops(200000, 5, axpy_med, axpy_min, axpy_max)
  call expect(axpy_med > 0.01_dp .and. axpy_min <= axpy_med .and. axpy_med <= axpy_max, &
       'streaming axpy kernel returns ordered positive GFLOP/s')
  call measure_fma_peak_f32_gflops(5, pk32_med, pk32_min, pk32_max)
  call expect(pk32_med > 0.01_dp .and. pk32_min <= pk32_med .and. pk32_med <= pk32_max, &
       'in-register real32 FMA peak kernel returns ordered positive GFLOP/s')
  call measure_fma_peak_f64_gflops(5, pk64_med, pk64_min, pk64_max)
  call expect(pk64_med > 0.01_dp .and. pk64_min <= pk64_med .and. pk64_med <= pk64_max, &
       'in-register real64 FMA peak kernel returns ordered positive GFLOP/s')

  ! 1b. Target detection across GPU (AMD, NVIDIA, generic), Multi-Core CPU, and 1T CPU.
  call swirlmark_detect_target(tgt_id, tgt_lbl)
  call expect(len_trim(tgt_id) > 0 .and. len_trim(tgt_lbl) > 0, 'live target detection returns non-empty strings')
  call swirlmark_detect_target(tgt_id, tgt_lbl, '-O3 --offload-arch=gfx1151 -fdo-concurrent=device')
  call expect(trim(tgt_id) == 'gpu-amd', 'detects AMD GPU offload flags')
  call swirlmark_detect_target(tgt_id, tgt_lbl, '-O3 -stdpar=gpu')
  call expect(trim(tgt_id) == 'gpu-nvidia', 'detects NVIDIA GPU offload flags')
  call swirlmark_detect_target(tgt_id, tgt_lbl, '-O3 -fdo-concurrent=device')
  call expect(trim(tgt_id) == 'gpu', 'detects generic GPU offload flags')
  call swirlmark_detect_target(tgt_id, tgt_lbl, '-O3 -fdo-concurrent=host')
  call expect(trim(tgt_id) == 'cpu-mp', 'detects multi-core CPU host flags')
  call swirlmark_detect_target(tgt_id, tgt_lbl, '-O3 -march=native')
  call expect(trim(tgt_id) == 'cpu-1t', 'detects single-core CPU default flags')

  ! 2. Multi-variant equivalence across explicit_loop, whole_array, do_concurrent
  !    in both real32 and real64, plus Float32 vs Float64 drift receipt.
  call run_bench_case(32, 32, 5, 10, 5, triad_med, rows, st)
  call expect(status_is_ok(st), 'run_bench_case 32x32 succeeded')
  do k = 1, 6
    call expect(rows(k)%valid, 'variant passes correctness receipt: ' // trim(rows(k)%variant))
    call expect(rows(k)%median_mcups > 0.0_dp .and. rows(k)%ns_per_cell > 0.0_dp, &
         'positive MCUPS and ns/cell')
    call expect(rows(k)%min_mcups <= rows(k)%median_mcups .and. &
                rows(k)%median_mcups <= rows(k)%max_mcups, 'MCUPS order stats valid')
  end do
  ! All 3 real64 variants agree to <= 1e-12; all 3 real32 variants agree to <= 1e-5.
  call expect(rows(2)%rel_l2_vs_loop <= 1.0e-5_dp, 'f32 whole_array matches explicit_loop')
  call expect(rows(3)%rel_l2_vs_loop <= 1.0e-5_dp, 'f32 do_concurrent matches explicit_loop')
  call expect(rows(5)%rel_l2_vs_loop <= 1.0e-12_dp, 'f64 whole_array matches explicit_loop')
  call expect(rows(6)%rel_l2_vs_loop <= 1.0e-12_dp, 'f64 do_concurrent matches explicit_loop')

  ! 2b. Multi-variant equivalence for LBM (explicit_loop, whole_array, do_concurrent).
  call run_lbm_bench_case(32, 32, 5, 5, triad_med, rows, st)
  call expect(status_is_ok(st), 'run_lbm_bench_case 32x32 succeeded')
  do k = 1, 6
    call expect(rows(k)%valid, 'LBM variant passes correctness receipt: ' // trim(rows(k)%variant))
  end do

  ! 3. Invalid grid rejected cleanly.
  call run_bench_case(33, 32, 5, 10, 5, triad_med, rows, st)
  call expect(.not. status_is_ok(st), 'odd grid rejected cleanly by run_bench_case')

  ! 4. JSONL writer produces 6 valid lines and rejects traversal path.
  call write_bench_jsonl('../escape.jsonl', rows, 6, st)
  call expect(.not. status_is_ok(st), 'write_bench_jsonl rejects .. path traversal')

  call run_bench_case(32, 32, 3, 8, 5, triad_med, rows, st)
  call write_bench_jsonl(TMP_JSONL, rows, 6, st)
  call expect(status_is_ok(st), 'write_bench_jsonl writes 6 rows')
  nlines = 0
  open(newunit=u, file=TMP_JSONL, status='old', action='read', iostat=ios)
  if (ios == 0) then
    do
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      nlines = nlines + 1
      call expect(line(1:1) == '{' .and. index(line, '"variant"') > 0, 'JSONL row well-formed')
    end do
    close(u, status='delete', iostat=ios)
  end if
  call expect(nlines == 6, 'JSONL file contains exactly 6 rows')

  ! 5. SwirlMark tier spec (including 4K UHD) + Tier 1 execution & scoring.
  call swirlmark_tier_spec(SWIRLMARK_NUM_TIERS, tname, tnx, tny, tsteps)
  call expect(tnx == 3840 .and. tny == 2160 .and. tsteps >= 1, 'swirlmark top tier is 4K UHD 3840x2160')
  call run_swirlmark_tier(1, 3, triad_med, ctier(1), st)
  call expect(status_is_ok(st) .and. ctier(1)%mac_row%valid .and. ctier(1)%lbm_row%valid .and. &
       ctier(1)%mac_fps > 0.0_dp .and. ctier(1)%lbm_fps > 0.0_dp, &
       'run_swirlmark_tier(1) completes MAC + LBM with positive FPS and valid receipts')
  call run_swirlmark_tier_variant(1, VAR_LOOP, 3, triad_med, ltier(1), st)
  call expect(status_is_ok(st) .and. trim(ltier(1)%mac_row%variant) == 'explicit_loop' .and. &
       trim(ltier(1)%lbm_row%variant) == 'explicit_loop' .and. ltier(1)%mac_fps > 0.0_dp, &
       'run_swirlmark_tier_variant(1, VAR_LOOP) completes CPU 1T baseline cleanly')
  call run_swirlmark_tier_variant(1, 99, 3, triad_med, ltier(1), st)
  call expect(.not. status_is_ok(st), 'run_swirlmark_tier_variant rejects invalid variant id')
  call swirlmark_compute_score(ctier, 1, cscore, verdict)
  call expect(cscore > 0 .and. len_trim(verdict) > 0, 'swirlmark_compute_score produces positive SwirlMark + verdict')

  ! 6. Preallocated L2 wavefront RB-SOR f32/f64 smoke & finiteness check.
  block
    real(sp) :: p32(32, 24), d32(32, 24), pr32(16, 24), pb32(16, 24), dr32(16, 24), db32(16, 24)
    real(dp) :: p64(32, 24), d64(32, 24), pr64(16, 24), pb64(16, 24), dr64(16, 24), db64(16, 24)
    p32 = 0.0_sp; d32 = 1.0_sp; d32(1:16, :) = -1.0_sp
    p64 = 0.0_dp; d64 = 1.0_dp; d64(1:16, :) = -1.0_dp
    call rbsor_wavefront_f32(p32, d32, 32, 24, 0.01_sp, 1.5_sp, 10, pr32, pb32, dr32, db32)
    call rbsor_wavefront_f64(p64, d64, 32, 24, 0.01_dp, 1.5_dp, 10, pr64, pb64, dr64, db64)
    call expect(maxval(abs(real(p32, dp) - p64)) < 1.0e-5_dp .and. maxval(abs(p64)) > 1.0e-4_dp, &
         'preallocated rbsor_wavefront f32 and f64 agree closely')
    ! Also verify Wave 37 GPU W=2 VGPR-wavefront RB-SOR matches rbsor_wavefront_f32 bit-for-bit!
    block
      real(sp) :: gr1(16, 24), gb1(16, 24), gr2(16, 24), gb2(16, 24)
      real(sp) :: gdr(16, 24), gdb(16, 24), p_g(32, 24)
      integer :: ig, jg, pg
      gr1 = 0.0_sp; gb1 = 0.0_sp; gr2 = 0.0_sp; gb2 = 0.0_sp
      do jg = 1, 24
        do ig = 1, 16
          if (iand(jg, 1) == 0) then
            gdb(ig, jg) = 0.01_sp * d32(2 * ig - 1, jg)
            gdr(ig, jg) = 0.01_sp * d32(2 * ig,     jg)
          else
            gdr(ig, jg) = 0.01_sp * d32(2 * ig - 1, jg)
            gdb(ig, jg) = 0.01_sp * d32(2 * ig,     jg)
          end if
        end do
      end do
      ! Run 5 passes of W=2 = 10 RB-SOR sweeps!
      do pg = 1, 5
        if (mod(pg, 2) == 1) then
          call sor_gpu_scalar_w2_f32(gr1, gb1, gr2, gb2, gdr, gdb, 16, 24, 3, -0.5_sp, 0.375_sp)
        else
          call sor_gpu_scalar_w2_f32(gr2, gb2, gr1, gb1, gdr, gdb, 16, 24, 3, -0.5_sp, 0.375_sp)
        end if
      end do
      p_g = 0.0_sp
      do jg = 2, 23
        do ig = 1, 16
          if (iand(jg, 1) == 0) then
            p_g(2 * ig - 1, jg) = merge(gb2(ig, jg), gr2(1, jg), ig > 1)
            p_g(2 * ig,     jg) = merge(gr2(ig, jg), gb2(16, jg), ig < 16)
          else
            p_g(2 * ig - 1, jg) = merge(gr2(ig, jg), gb2(1, jg), ig > 1)
            p_g(2 * ig,     jg) = merge(gb2(ig, jg), gr2(16, jg), ig < 16)
          end if
        end do
      end do
      call expect(maxval(abs(p_g(2:31, 2:23) - p32(2:31, 2:23))) == 0.0_sp, &
           'Wave 37 GPU W=2 VGPR-wavefront matches rbsor_wavefront_f32 bit-for-bit (0.00E+00)')

      ! Wave 44 Row-Bundled Odd-128B W=2 GPU RB-SOR + W=2 q-diffusion bit-exact parity.
      block
        real(sp) :: prb1(32, 0:1, 24), prb2(32, 0:1, 24), drb(32, 0:1, 24), p_b(32, 24)
        real(sp) :: q0(32, 24), q1(32, 24), q2_ref(32, 24), q2_wf(32, 24)
        prb1 = 0.0_sp; prb2 = 0.0_sp; drb = 0.0_sp
        do jg = 1, 24
          do ig = 1, 16
            drb(ig, 0, jg) = gdr(ig, jg)
            drb(ig, 1, jg) = gdb(ig, jg)
          end do
        end do
        do pg = 1, 5
          if (mod(pg, 2) == 1) then
            call sor_gpu_bundled_w2_f32(prb1, prb2, drb, 16, 32, 24, 3, -0.5_sp, 0.375_sp)
          else
            call sor_gpu_bundled_w2_f32(prb2, prb1, drb, 16, 32, 24, 3, -0.5_sp, 0.375_sp)
          end if
        end do
        p_b = 0.0_sp
        do jg = 2, 23
          do ig = 1, 16
            if (iand(jg, 1) == 0) then
              p_b(2 * ig - 1, jg) = merge(prb2(ig, 1, jg), prb2(1, 0, jg), ig > 1)
              p_b(2 * ig,     jg) = merge(prb2(ig, 0, jg), prb2(16, 1, jg), ig < 16)
            else
              p_b(2 * ig - 1, jg) = merge(prb2(ig, 0, jg), prb2(1, 1, jg), ig > 1)
              p_b(2 * ig,     jg) = merge(prb2(ig, 1, jg), prb2(16, 0, jg), ig < 16)
            end if
          end do
        end do
        call expect(maxval(abs(p_b(2:31, 2:23) - p32(2:31, 2:23))) == 0.0_sp, &
             'Wave 44 Row-Bundled W=2 GPU RB-SOR matches rbsor_wavefront_f32 bit-for-bit (0.00E+00)')

        ! W=2 FTCS q-diffusion bit-exact parity across 2 consecutive sweeps.
        q0 = d32
        q1 = q0; q2_ref = q0
        do jg = 2, 23
          do ig = 2, 31
            q1(ig, jg) = q0(ig, jg) + 0.05_sp * &
                 (q0(ig - 1, jg) + q0(ig + 1, jg) + q0(ig, jg - 1) + q0(ig, jg + 1) - 4.0_sp * q0(ig, jg))
          end do
        end do
        do jg = 2, 23
          do ig = 2, 31
            q2_ref(ig, jg) = q1(ig, jg) + 0.05_sp * &
                 (q1(ig - 1, jg) + q1(ig + 1, jg) + q1(ig, jg - 1) + q1(ig, jg + 1) - 4.0_sp * q1(ig, jg))
          end do
        end do
        call q_wavefront_w2_f32(q0, q2_wf, 32, 24, 3, 0.05_sp)
        call expect(maxval(abs(q2_wf - q2_ref)) == 0.0_sp, &
             'Wave 44 W=2 FTCS q-diffusion wavefront matches 2-pass reference bit-for-bit (0.00E+00)')
      end block
    end block
  end block

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_bench: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a,f6.2,a,es9.2,a)') 'check_bench: all passed (triad=', triad_med, &
       ' GB/s, f32-vs-f64 drift=', rows(1)%rel_l2_vs_f64, ')'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_bench
