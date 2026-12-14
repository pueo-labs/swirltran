!> Unit and correctness-receipt tests for Wave 3 benchmark harness (issue #8).
program check_bench
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_bench, only: SWIRLMARK_NUM_TIERS, bench_row_t, swirlmark_tier_t, &
       measure_triad_gbs, run_bench_case, run_lbm_bench_case, write_bench_jsonl, &
       swirlmark_tier_spec, run_swirlmark_tier, swirlmark_compute_score, &
       rbsor_wavefront_f32, rbsor_wavefront_f64
  implicit none

  integer :: failures, k, u, ios
  real(dp) :: triad_med, triad_min, triad_max
  type(bench_row_t) :: rows(6)
  type(swirlmark_tier_t) :: ctier(1)
  type(status_t) :: st
  character(len=*), parameter :: TMP_JSONL = 'swirltran_bench_test.jsonl'
  character(len=512) :: line
  character(len=16) :: tname
  character(len=28) :: verdict
  integer :: nlines, tnx, tny, tsteps, cscore

  failures = 0

  ! 1. Triad bandwidth kernel sanity.
  call measure_triad_gbs(200000, 5, triad_med, triad_min, triad_max)
  call expect(triad_med > 0.01_dp .and. triad_min <= triad_med .and. triad_med <= triad_max, &
       'triad bandwidth kernel returns ordered positive GB/s')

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
