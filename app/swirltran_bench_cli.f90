!> Benchmark and SwirlMark CLI runners for app/.
!> Extracted from app/main.f90 in Wave 46 for faster builds and clean modularity.
module swirltran_bench_cli
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit, &
       compiler_version, compiler_options
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_ansi, only: MODE_PLAIN
  use swirltran_reduce, only: bit_checksum_sp
  use swirltran_png, only: write_bench_card_png
  use swirltran_bench, only: VAR_LOOP, VAR_CONCURRENT, SWIRLMARK_NUM_TIERS, &
       bench_row_t, swirlmark_tier_t, measure_triad_gbs, measure_triad_dc_gbs, &
       measure_fma_gflops, measure_fma_peak_f32_gflops, measure_fma_peak_f64_gflops, &
       swirlmark_detect_target, run_bench_case, run_lbm_bench_case, &
       run_swirlmark_tier, run_swirlmark_tier_variant, swirlmark_compute_score, &
       print_bench_header, print_bench_row, write_bench_jsonl
  use swirltran_plot, only: write_roofline_card_png
  use swirltran_3d, only: lbm3d_opt_ldx, lbm3d_opt_ldy, lbm3d_bench_step_aa_sp, W19
  use swirltran_euler, only: euler_bench_ldx, euler_bench_init_sp, euler_bench_step_sp, &
       euler_bench_step_pencil_sp
  use swirltran_euler3d, only: euler3d_bench_ldx, euler3d_bench_init_sp, euler3d_bench_step_sp, &
       euler3d_bench_step_pencil_sp
  use swirltran_mhd, only: mhd_bench_ldx, mhd_bench_init_sp, mhd_bench_step_sp, &
       mhd_bench_step_pencil_sp
  use swirltran_fft, only: FFT_MAX_STAGES, fft_is_5smooth, fft_bench_plan_sp, fft_bench_2d_sp
  use swirltran_mhd3d, only: mhd3d_t, mhd3d_diag_t, mhd3d_init, mhd3d_destroy, &
       mhd3d_init_blast, mhd3d_step, mhd3d_suggest_dt, mhd3d_diagnostics
  implicit none
  private

  public :: run_benchmark_cli, run_bench_3d_cli, run_bench_euler_cli, run_bench_euler3d_cli
  public :: run_bench_mhd_cli, run_bench_fft_cli, run_bench_mhd3d_cli, run_bench_archetypes_cli, run_swirlmark_cli

contains

  !> Run headless benchmark suite (MAC, LBM, both, 3d, or euler; single grid or sweep).
  subroutine run_benchmark_cli(do_sweep, custom_size, req_nx, req_ny, nsteps, nreps, schoice, jpath, &
       steps_set, card_path, overlay_path)
    logical, intent(in) :: do_sweep, custom_size
    integer, intent(in) :: req_nx, req_ny, nsteps, nreps
    character(len=*), intent(in) :: schoice, jpath
    logical, intent(in), optional :: steps_set
    character(len=*), intent(in), optional :: card_path, overlay_path
    integer :: g_nx(3), g_ny(3), g_steps(3), ng, ig, k, total_rows, nsolvers
    real(dp) :: triad_med, triad_min, triad_max
    type(bench_row_t), allocatable :: all_rows(:)
    type(bench_row_t) :: cur_rows(6)
    type(status_t) :: bst
    logical :: all_ok, do_mac, do_lbm, has_steps
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    character(len=256) :: cpath, opath

    has_steps = .false.
    if (present(steps_set)) has_steps = steps_set
    cpath = ''
    if (present(card_path)) cpath = trim(card_path)
    opath = ''
    if (present(overlay_path)) opath = trim(overlay_path)

    if (trim(schoice) == 'archetypes') then
      call run_bench_archetypes_cli(custom_size, req_nx, req_ny, &
           merge(nsteps, 4, has_steps), nreps, jpath, trim(cpath), trim(opath), steps_set=has_steps)
      return
    else if (trim(schoice) == '3d' .or. trim(schoice) == 'lbm3d') then
      call run_bench_3d_cli(custom_size, req_nx, nsteps, nreps, jpath)
      return
    else if (trim(schoice) == 'euler') then
      call run_bench_euler_cli(custom_size, req_nx, req_ny, nsteps, nreps, jpath)
      return
    else if (trim(schoice) == 'euler-faces') then
      call run_bench_euler_cli(custom_size, req_nx, req_ny, nsteps, nreps, jpath, faces=.true.)
      return
    else if (trim(schoice) == 'euler-pencil') then
      call run_bench_euler_cli(custom_size, req_nx, req_ny, nsteps, nreps, jpath, pencil=.true.)
      return
    else if (trim(schoice) == 'euler3d' .or. trim(schoice) == 'blast3d') then
      call run_bench_euler3d_cli(custom_size, req_nx, nsteps, nreps, jpath)
      return
    else if (trim(schoice) == 'euler3d-faces') then
      call run_bench_euler3d_cli(custom_size, req_nx, nsteps, nreps, jpath, faces=.true.)
      return
    else if (trim(schoice) == 'euler3d-pencil') then
      call run_bench_euler3d_cli(custom_size, req_nx, nsteps, nreps, jpath, pencil=.true.)
      return
    else if (trim(schoice) == 'mhd') then
      call run_bench_mhd_cli(custom_size, req_nx, req_ny, nsteps, nreps, jpath)
      return
    else if (trim(schoice) == 'mhd-pencil') then
      call run_bench_mhd_cli(custom_size, req_nx, req_ny, nsteps, nreps, jpath, pencil=.true.)
      return
    else if (trim(schoice) == 'mhd3d') then
      call run_bench_mhd3d_cli(custom_size, min(req_nx, req_ny), nsteps, nreps, jpath, steps_set=has_steps)
      return
    else if (trim(schoice) == 'fft') then
      call run_bench_fft_cli(custom_size, req_nx, req_ny, nsteps, nreps, jpath)
      return
    end if

    do_mac = (trim(schoice) == 'mac' .or. trim(schoice) == 'both')
    do_lbm = (trim(schoice) == 'lbm' .or. trim(schoice) == 'both')
    if (.not. (do_mac .or. do_lbm)) then
      write(error_unit, '(a)') 'Unknown benchmark solver. See swirltran help bench.'
      stop 1, quiet=.true.
    end if
    nsolvers = merge(2, 1, do_mac .and. do_lbm)

    call swirlmark_detect_target(tgt_id, tgt_lbl)
    if (trim(tgt_id) == 'cpu-1t') then
      call measure_triad_gbs(2000000, nreps, triad_med, triad_min, triad_max)
    else
      call measure_triad_dc_gbs(16000000, nreps, triad_med, triad_min, triad_max)
    end if
    call print_bench_header(output_unit, triad_med)

    if (do_sweep) then
      ng = 3
      g_nx = [160, 256, 512]
      g_ny = [96, 256, 512]
      g_steps = [max(20, nsteps), max(15, nsteps / 2), max(10, nsteps / 4)]
    else
      ng = 1
      if (custom_size) then
        g_nx(1) = req_nx; g_ny(1) = req_ny
      else
        g_nx(1) = 512; g_ny(1) = 512
      end if
      g_steps(1) = nsteps
    end if

    allocate(all_rows(6 * ng * nsolvers))
    total_rows = 0
    all_ok = .true.
    if (do_mac) then
      write(output_unit, '(a)') '-- solver: mac_rbsor20 (MCUPS, 20-iter RB-SOR + diffusion) --'
      do ig = 1, ng
        call run_bench_case(g_nx(ig), g_ny(ig), g_steps(ig), 20, nreps, &
             triad_med, cur_rows, bst)
        if (.not. status_is_ok(bst)) then
          write(error_unit, '(a)') trim(bst%message)
          stop 1, quiet=.true.
        end if
        do k = 1, 6
          total_rows = total_rows + 1
          all_rows(total_rows) = cur_rows(k)
          call print_bench_row(output_unit, cur_rows(k))
          if (.not. cur_rows(k)%valid) all_ok = .false.
        end do
        write(output_unit, '(a,i0,a,i0,a,es9.2,a,es9.2)') &
             '  MAC drift (', g_nx(ig), 'x', g_ny(ig), &
             '): f32_vs_f64 relL2=', cur_rows(1)%rel_l2_vs_f64, &
             '  dc_vs_loop(f64)=', cur_rows(6)%rel_l2_vs_loop
      end do
    end if
    if (do_lbm) then
      write(output_unit, '(a)') '-- solver: lbm_d2q9_d2q5 (MLUPS, pull-fused D2Q9+D2Q5 Guo BGK) --'
      do ig = 1, ng
        call run_lbm_bench_case(g_nx(ig), g_ny(ig), g_steps(ig), nreps, &
             triad_med, cur_rows, bst)
        if (.not. status_is_ok(bst)) then
          write(error_unit, '(a)') trim(bst%message)
          stop 1, quiet=.true.
        end if
        do k = 1, 6
          total_rows = total_rows + 1
          all_rows(total_rows) = cur_rows(k)
          call print_bench_row(output_unit, cur_rows(k))
          if (.not. cur_rows(k)%valid) all_ok = .false.
        end do
        write(output_unit, '(a,i0,a,i0,a,es9.2,a,es9.2)') &
             '  LBM drift (', g_nx(ig), 'x', g_ny(ig), &
             '): f32_vs_f64 relL2=', cur_rows(1)%rel_l2_vs_f64, &
             '  dc_vs_loop(f64)=', cur_rows(6)%rel_l2_vs_loop
      end do
    end if
    write(output_unit, '(a)') '================================================================================'

    if (len_trim(jpath) > 0) then
      call write_bench_jsonl(jpath, all_rows, total_rows, bst)
      if (.not. status_is_ok(bst)) then
        write(error_unit, '(a)') trim(bst%message)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'wrote JSONL benchmark rows: ', trim(jpath)
    end if

    deallocate(all_rows)
    if (.not. all_ok) then
      write(error_unit, '(a)') 'benchmark correctness receipt FAILED'
      stop 1, quiet=.true.
    end if
  end subroutine run_benchmark_cli

  !> Benchmark 3D D3Q19 1-array AA-pattern BGK Lattice Boltzmann (CPU 1T / CPU MC / GPU).
  subroutine run_bench_3d_cli(custom_size, req_n, nsteps, nreps, jpath, headline)
    logical, intent(in) :: custom_size
    integer, intent(in) :: req_n, nsteps, nreps
    character(len=*), intent(in) :: jpath
    real(dp), intent(out), optional :: headline
    integer :: n3, stp, nr, r, s, q, i, j, k, ldx, ldy
    real(sp), allocatable :: f3(:, :, :, :)
    real(dp), allocatable :: times(:)
    real(dp) :: triad_med, triad_min, triad_max, med_s, cells_tot, mlups, gbs, fps3, bw_pct, sink_v
    real(sp) :: inv_tau, eps_u
    integer(i64) :: c0, c1, crate
    type(bench_row_t) :: jrow(1)
    type(status_t) :: bst
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    logical :: is_gpu

    n3 = 64
    if (custom_size) n3 = max(16, min(256, req_n))
    stp = max(4, nsteps)
    if (mod(stp, 2) /= 0) stp = stp + 1
    nr = max(3, nreps)
    inv_tau = 1.0_sp / 0.72_sp

    call swirlmark_detect_target(tgt_id, tgt_lbl)
    is_gpu = (tgt_id(1:3) == 'gpu')
    if (trim(tgt_id) == 'cpu-1t') then
      call measure_triad_gbs(2000000, nr, triad_med, triad_min, triad_max)
    else
      call measure_triad_dc_gbs(16000000, nr, triad_med, triad_min, triad_max)
    end if

    ldx = lbm3d_opt_ldx(n3)
    ldy = lbm3d_opt_ldy(n3)
    allocate(f3(ldx, 0:18, ldy, n3), times(nr))
    f3 = 0.0_sp
    do concurrent (k = 1:n3, j = 1:n3, i = 1:n3) local(eps_u, q)
      eps_u = 1.0e-3_sp * sin(real(i + j + k, sp) * 0.1_sp)
      do q = 0, 18
        f3(i, q, j, k) = real(W19(q), sp) * (1.0_sp + eps_u)
      end do
    end do

    ! Warm-up both Odd and Even AA kernels (excluded from timing).
    call lbm3d_bench_step_aa_sp(f3, n3, n3, n3, ldx, ldy, inv_tau, .true., is_gpu)
    call lbm3d_bench_step_aa_sp(f3, n3, n3, n3, ldx, ldy, inv_tau, .false., is_gpu)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nr
      call system_clock(c0)
      do s = 1, stp
        call lbm3d_bench_step_aa_sp(f3, n3, n3, n3, ldx, ldy, inv_tau, mod(s, 2) == 1, is_gpu)
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do
    ! Read sink once after all timed reps so GPU stays 100% resident with zero inter-rep transfer.
    sink_v = real(f3(n3 / 2, 0, n3 / 2, n3 / 2), dp)

    do i = 2, nr
      med_s = times(i)
      j = i - 1
      do while (j >= 1)
        if (times(j) <= med_s) exit
        times(j + 1) = times(j)
        j = j - 1
      end do
      times(j + 1) = med_s
    end do
    med_s = times((nr + 1) / 2)
    cells_tot = real(n3, dp) * real(n3, dp) * real(n3, dp) * real(stp, dp)
    mlups = (cells_tot * 1.0e-6_dp) / med_s
    if (present(headline)) headline = 1.38_dp * 152.0_dp * mlups / 1000.0_dp
    gbs = (152.0_dp * cells_tot * 1.0e-9_dp) / med_s
    bw_pct = 100.0_dp * gbs / max(triad_med, 1.0e-9_dp)
    fps3 = real(stp, dp) / med_s

    write(output_unit, '(a)') '================================================================================'
    write(output_unit, '(a)') 'SWIRLTRAN 3D D3Q19 LBM BENCHMARK (1-array AA do_concurrent, real32, 152 B/cell)'
    write(output_unit, '(a,a,a,a,a)') 'target:   ', trim(tgt_lbl), ' (', trim(tgt_id), ')'
    write(output_unit, '(a,f7.2,a)') 'triad BW: ', triad_med, ' GB/s'
    write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,i0)') &
         'grid:     ', n3, 'x', n3, 'x', n3, '   steps=', stp, '   reps=', nr
    write(output_unit, '(a,f8.2,a,f7.2,a,f6.1,a,f10.2,a,f9.6)') &
         'result:   ', mlups, ' MLUPS   |   ', gbs, ' GB/s (', bw_pct, '% BW)   |   ', &
         fps3, ' FPS   sink=', sink_v
    write(output_unit, '(a,f6.1,a)') &
         'roofline: AI=1.38 FLOP/B  |  model=152 B/cell  |  ', bw_pct, '% of STREAM Triad'
    write(output_unit, '(a)') '================================================================================'

    if (len_trim(jpath) > 0) then
      jrow(1)%variant = 'do_concurrent'
      jrow(1)%solver = 'lbm_d3q19_aa'
      jrow(1)%prec_bits = 32
      jrow(1)%nx = n3; jrow(1)%ny = n3 * n3; jrow(1)%steps = stp; jrow(1)%reps = nr
      jrow(1)%modeled_b_cell = 152
      jrow(1)%median_s = med_s; jrow(1)%min_s = times(1); jrow(1)%max_s = times(nr)
      jrow(1)%median_mcups = mlups
      jrow(1)%min_mcups = (cells_tot * 1.0e-6_dp) / times(nr)
      jrow(1)%max_mcups = (cells_tot * 1.0e-6_dp) / times(1)
      jrow(1)%ns_per_cell = (med_s * 1.0e9_dp) / cells_tot
      jrow(1)%est_gbs = gbs; jrow(1)%triad_gbs = triad_med
      jrow(1)%bw_frac = gbs / max(triad_med, 1.0e-9_dp)
      jrow(1)%checksum = bit_checksum_sp(f3(1:n3, 0, 1:n3, n3 / 2))
      jrow(1)%valid = .false.
      if (ieee_is_finite(sink_v)) jrow(1)%valid = (sink_v > 0.0_dp .and. sink_v < 2.0_dp)
      call write_bench_jsonl(jpath, jrow, 1, bst)
      if (.not. status_is_ok(bst)) then
        write(error_unit, '(a)') trim(bst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'wrote JSONL benchmark rows: ', trim(jpath)
    end if
    if (.not. ieee_is_finite(sink_v)) then
      deallocate(f3, times); write(error_unit, '(a)') 'bench 3d: non-finite density sink'; stop 1, quiet=.true.
    end if
    if (sink_v <= 0.0_dp .or. sink_v >= 2.0_dp) then
      deallocate(f3, times); write(error_unit, '(a)') 'bench 3d: out-of-range density sink'; stop 1, quiet=.true.
    end if
    deallocate(f3, times)
  end subroutine run_bench_3d_cli

  !> Flat-array GPU/CPU SSP-RK2 MUSCL-HLLC 2D Compressible Euler benchmark.
  subroutine run_bench_euler_cli(custom_size, req_nx, req_ny, nsteps, nreps, jpath, headline, faces, pencil)
    logical, intent(in) :: custom_size
    integer, intent(in) :: req_nx, req_ny, nsteps, nreps
    character(len=*), intent(in) :: jpath
    real(dp), intent(out), optional :: headline
    logical, intent(in), optional :: faces, pencil
    logical :: use_faces, use_pencil
    integer :: model_bytes, ios, m
    real(sp), allocatable :: flux(:, :, :, :), du(:, :, :)
    integer :: nx_b, ny_b, ldx, stp, nr, r, s, i, j
    real(sp), allocatable :: u(:, :, :), u1(:, :, :), w(:, :, :), sx(:, :, :), sy(:, :, :)
    real(sp), allocatable :: u_ref(:, :, :), u_lp(:, :, :)
    real(dp), allocatable :: times(:)
    real(dp) :: triad_med, triad_min, triad_max, med_s, cells_tot, mcups, gbs, fps_e, bw_pct
    real(dp) :: err_s, ref_s, rel_l2, dc_err, dc_l2
    real(sp) :: gam, dt_dx
    integer(i64) :: c0, c1, crate
    type(bench_row_t) :: jrow(1)
    type(status_t) :: bst
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    logical :: ok_e

    use_faces = .false.
    if (present(faces)) use_faces = faces
    use_pencil = .false.
    if (present(pencil)) use_pencil = pencil
    if (use_pencil) then
      model_bytes = 368
    else if (use_faces) then
      model_bytes = 464
    else
      model_bytes = 336
    end if

    nx_b = 512; ny_b = 512
    if (custom_size) then
      nx_b = max(32, min(4096, req_nx))
      ny_b = max(32, min(4096, req_ny))
    end if
    stp = max(2, nsteps)
    nr = max(3, nreps)
    gam = 1.4_sp
    dt_dx = 0.08_sp

    call swirlmark_detect_target(tgt_id, tgt_lbl)
    if (trim(tgt_id) == 'cpu-1t') then
      call measure_triad_gbs(2000000, nr, triad_med, triad_min, triad_max)
    else
      call measure_triad_dc_gbs(16000000, nr, triad_med, triad_min, triad_max)
    end if

    ldx = euler_bench_ldx(nx_b)
    allocate(u(ldx, 4, ny_b), u1(ldx, 4, ny_b), w(ldx, 4, ny_b), sx(ldx, 4, ny_b), sy(ldx, 4, ny_b))
    allocate(u_ref(ldx, 4, ny_b), times(nr))
    if (use_faces) then
      allocate(flux(ldx, 4, ny_b, 2), stat=ios)
      if (ios /= 0) then
        write(error_unit, '(a)') 'Cannot allocate euler face fluxes. Try a smaller --size.'
        stop 1, quiet=.true.
      end if
    end if
    if (use_pencil) then
      allocate(du(ldx, 4, ny_b), u_lp(ldx, 4, ny_b), stat=ios)
      if (ios /= 0) then
        write(error_unit, '(a)') 'Cannot allocate euler pencil workspace. Try a smaller --size.'
        stop 1, quiet=.true.
      end if
      du = 0.0_sp
    end if
    u1 = 0.0_sp; w = 0.0_sp; sx = 0.0_sp; sy = 0.0_sp

    ! Compare four full steps on every conserved field before timing.
    call euler_bench_init_sp(u_ref, nx_b, ny_b, ldx, gam)
    u = u_ref
    do s = 1, 4
      call euler_bench_step_sp(u_ref, u1, w, sx, sy, nx_b, ny_b, ldx, gam, dt_dx, .false.)
      call advance()
    end do
    err_s = 0.0_dp; ref_s = 0.0_dp
    do j = 1, ny_b
      do i = 1, nx_b
        do m = 1, 4
          err_s = err_s + (real(u(i, m, j), dp) - real(u_ref(i, m, j), dp))**2
          ref_s = ref_s + real(u_ref(i, m, j), dp)**2
        end do
      end do
    end do
    rel_l2 = sqrt(err_s / max(1.0e-30_dp, ref_s))
    ok_e = .false.
    if (ieee_is_finite(rel_l2) .and. ieee_is_finite(ref_s)) then
      ok_e = (ref_s > 0.0_dp .and. rel_l2 <= 1.0e-5_dp .and. minval(u(1:nx_b, 1, 1:ny_b)) > 0.0_sp)
    end if

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nr
      call euler_bench_init_sp(u, nx_b, ny_b, ldx, gam)
      call system_clock(c0)
      do s = 1, stp
        call advance()
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    do i = 2, nr
      med_s = times(i)
      j = i - 1
      do while (j >= 1)
        if (times(j) <= med_s) exit
        times(j + 1) = times(j)
        j = j - 1
      end do
      times(j + 1) = med_s
    end do
    med_s = times((nr + 1) / 2)
    cells_tot = real(nx_b, dp) * real(ny_b, dp) * real(stp, dp)
    mcups = (cells_tot * 1.0e-6_dp) / med_s
    if (present(headline)) headline = 1.85_dp * 336.0_dp * mcups / 1000.0_dp
    gbs = (real(model_bytes, dp) * cells_tot * 1.0e-9_dp) / med_s
    bw_pct = 100.0_dp * gbs / max(triad_med, 1.0e-9_dp)
    fps_e = real(stp, dp) / med_s

    write(output_unit, '(a)') '================================================================================'
    if (use_pencil) then
      write(output_unit, '(a)') 'SWIRLTRAN 2D COMPRESSIBLE EULER BENCHMARK (pencil_simd, f32, 368 B/cell)'
    else if (use_faces) then
      write(output_unit, '(a)') 'SWIRLTRAN 2D COMPRESSIBLE EULER BENCHMARK (face_flux, f32, 464 B/cell)'
    else
      write(output_unit, '(a)') 'SWIRLTRAN 2D COMPRESSIBLE EULER BENCHMARK (SSP-RK2 MUSCL-HLLC, f32, 336 B/cell)'
    end if
    write(output_unit, '(a,a,a,a,a)') 'target:   ', trim(tgt_lbl), ' (', trim(tgt_id), ')'
    write(output_unit, '(a,f7.2,a)') 'triad BW: ', triad_med, ' GB/s'
    if (use_pencil) then
      u_lp = u_ref
      call euler_bench_init_sp(u_lp, nx_b, ny_b, ldx, gam)
      u_ref = u_lp
      do s = 1, 4
        call euler_bench_step_pencil_sp(u_lp, u1, w, sx, sy, du, nx_b, ny_b, ldx, gam, dt_dx, .false.)
        call euler_bench_step_pencil_sp(u_ref, u1, w, sx, sy, du, nx_b, ny_b, ldx, gam, dt_dx, .true.)
      end do
      dc_err = sum((real(u_ref(1:nx_b, :, 1:ny_b), dp) - real(u_lp(1:nx_b, :, 1:ny_b), dp))**2)
      dc_l2 = sqrt(dc_err / max(1.0e-30_dp, sum(real(u_lp(1:nx_b, :, 1:ny_b), dp)**2)))
      ok_e = ok_e .and. (dc_l2 <= 1.0e-6_dp)
      write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,es9.2,a,es9.2,a,a)') &
           'grid:     ', nx_b, 'x', ny_b, '   steps=', stp, '   reps=', nr, &
           '   simd_vs_scalar=', rel_l2, '   dc_vs_loop=', dc_l2, '   ', merge('PASS', 'FAIL', ok_e)
    else
      write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,es9.2,a,a)') &
           'grid:     ', nx_b, 'x', ny_b, '   steps=', stp, '   reps=', nr, &
           '   dc_vs_loop=', rel_l2, '   ', merge('PASS', 'FAIL', ok_e)
    end if
    write(output_unit, '(a,f8.2,a,f7.2,a,f6.1,a,f10.2,a)') &
         'result:   ', mcups, ' MCUPS   |   ', gbs, ' GB/s (', bw_pct, '% BW)   |   ', &
         fps_e, ' FPS'
    if (use_faces .or. use_pencil) then
      write(output_unit, '(a,2f12.6)') 'elapsed seconds (min, max) ', times(1), times(nr)
    else
      write(output_unit, '(a,f6.1,a)') &
         'roofline: AI=1.85 FLOP/B  |  model=336 B/cell  |  ', bw_pct, '% of STREAM Triad'
    end if
    write(output_unit, '(a)') '================================================================================'

    if (len_trim(jpath) > 0) then
      jrow(1)%variant = 'do_concurrent'
      if (use_faces) jrow(1)%variant = 'face_flux'
      if (use_pencil) jrow(1)%variant = 'pencil_simd'
      jrow(1)%solver = 'euler_hllc_rk2'
      jrow(1)%prec_bits = 32
      jrow(1)%nx = nx_b; jrow(1)%ny = ny_b; jrow(1)%steps = stp; jrow(1)%reps = nr
      jrow(1)%modeled_b_cell = model_bytes
      jrow(1)%median_s = med_s; jrow(1)%min_s = times(1); jrow(1)%max_s = times(nr)
      jrow(1)%median_mcups = mcups
      jrow(1)%min_mcups = (cells_tot * 1.0e-6_dp) / times(nr)
      jrow(1)%max_mcups = (cells_tot * 1.0e-6_dp) / times(1)
      jrow(1)%ns_per_cell = (med_s * 1.0e9_dp) / cells_tot
      jrow(1)%est_gbs = gbs; jrow(1)%triad_gbs = triad_med
      jrow(1)%bw_frac = gbs / max(triad_med, 1.0e-9_dp)
      jrow(1)%rel_l2_vs_loop = rel_l2
      jrow(1)%checksum = bit_checksum_sp(u(1:nx_b, 1, 1:ny_b))
      jrow(1)%valid = ok_e
      call write_bench_jsonl(jpath, jrow, 1, bst)
      if (.not. status_is_ok(bst)) then
        write(error_unit, '(a)') trim(bst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'wrote JSONL benchmark rows: ', trim(jpath)
    end if
    if (allocated(du)) deallocate(du)
    if (allocated(u_lp)) deallocate(u_lp)
    deallocate(u, u1, w, sx, sy, u_ref, times)
    if (.not. ok_e) then
      write(error_unit, '(a)') 'euler benchmark correctness receipt FAILED'
      stop 1, quiet=.true.
    end if

  contains
    subroutine advance()
      if (use_pencil) then
        call euler_bench_step_pencil_sp(u, u1, w, sx, sy, du, nx_b, ny_b, ldx, gam, dt_dx, .true.)
      else if (use_faces) then
        call euler_bench_step_sp(u, u1, w, sx, sy, nx_b, ny_b, ldx, gam, dt_dx, .true., flux)
      else
        call euler_bench_step_sp(u, u1, w, sx, sy, nx_b, ny_b, ldx, gam, dt_dx, .true.)
      end if
    end subroutine advance
  end subroutine run_bench_euler_cli

  !> Flat-array GPU/CPU 3D Compressible Euler finite-volume benchmark (SSP-RK2 MUSCL-HLLC, f32).
  subroutine run_bench_euler3d_cli(custom_size, req_n, nsteps, nreps, jpath, headline, faces, pencil)
    logical, intent(in) :: custom_size
    integer, intent(in) :: req_n, nsteps, nreps
    character(len=*), intent(in) :: jpath
    real(dp), intent(out), optional :: headline
    logical, intent(in), optional :: faces, pencil
    logical :: use_faces, use_pencil
    integer :: model_bytes, ios, m
    real(sp), allocatable :: flux(:, :, :, :, :), du(:, :, :, :)
    integer :: n_c, ldx, stp, nr, r, s, i, j, k
    real(sp), allocatable :: u(:, :, :, :), u1(:, :, :, :), w(:, :, :, :)
    real(sp), allocatable :: sx(:, :, :, :), sy(:, :, :, :), sz(:, :, :, :)
    real(sp), allocatable :: u_ref(:, :, :, :), u_lp(:, :, :, :)
    real(dp), allocatable :: times(:)
    real(dp) :: triad_med, triad_min, triad_max, med_s, cells_tot, mcups, gbs, fps_e, bw_pct
    real(dp) :: err_s, ref_s, rel_l2, dc_err, dc_l2
    real(sp) :: gam, dt_dx
    integer(i64) :: c0, c1, crate
    type(bench_row_t) :: jrow(1)
    type(status_t) :: bst
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    logical :: ok_e

    use_faces = .false.
    if (present(faces)) use_faces = faces
    use_pencil = .false.
    if (present(pencil)) use_pencil = pencil
    if (use_pencil) then
      model_bytes = 580
    else if (use_faces) then
      model_bytes = 740
    else
      model_bytes = 500
    end if

    n_c = 96
    if (custom_size) n_c = max(16, min(160, req_n))
    stp = max(2, nsteps)
    nr = max(3, nreps)
    ldx = euler3d_bench_ldx(n_c)
    gam = 1.4_sp
    dt_dx = 0.04_sp

    call swirlmark_detect_target(tgt_id, tgt_lbl)
    if (trim(tgt_id) == 'cpu-1t') then
      call measure_triad_gbs(2000000, nr, triad_med, triad_min, triad_max)
    else
      call measure_triad_dc_gbs(16000000, nr, triad_med, triad_min, triad_max)
    end if

    allocate(u(ldx, 5, n_c, n_c), u1(ldx, 5, n_c, n_c), w(ldx, 5, n_c, n_c))
    allocate(sx(ldx, 5, n_c, n_c), sy(ldx, 5, n_c, n_c), sz(ldx, 5, n_c, n_c))
    allocate(u_ref(ldx, 5, n_c, n_c), times(nr))
    if (use_faces) then
      allocate(flux(ldx, 5, n_c, n_c, 3), stat=ios)
      if (ios /= 0) then
        write(error_unit, '(a)') 'Cannot allocate euler3d face fluxes. Try a smaller --size.'
        stop 1, quiet=.true.
      end if
    end if
    if (use_pencil) then
      allocate(du(ldx, 5, n_c, n_c), u_lp(ldx, 5, n_c, n_c), stat=ios)
      if (ios /= 0) then
        write(error_unit, '(a)') 'Cannot allocate euler3d pencil workspace. Try a smaller --size.'
        stop 1, quiet=.true.
      end if
      du = 0.0_sp
    end if
    u1 = 0.0_sp; w = 0.0_sp; sx = 0.0_sp; sy = 0.0_sp; sz = 0.0_sp
    call euler3d_bench_init_sp(u_ref, n_c, n_c, n_c, ldx, gam)
    u = u_ref
    do s = 1, 4
      call euler3d_bench_step_sp(u_ref, u1, w, sx, sy, sz, n_c, n_c, n_c, ldx, gam, dt_dx, .false.)
      call advance()
    end do
    err_s = 0.0_dp; ref_s = 0.0_dp
    do k = 1, n_c
      do j = 1, n_c
        do i = 1, n_c
          do m = 1, 5
            err_s = err_s + (real(u(i, m, j, k), dp) - real(u_ref(i, m, j, k), dp))**2
            ref_s = ref_s + real(u_ref(i, m, j, k), dp)**2
          end do
        end do
      end do
    end do
    rel_l2 = sqrt(err_s / max(1.0e-30_dp, ref_s))
    ok_e = .false.
    if (ieee_is_finite(rel_l2) .and. ieee_is_finite(ref_s)) then
      ok_e = (ref_s > 0.0_dp .and. rel_l2 <= 1.0e-5_dp .and. minval(u(1:n_c, 1, 1:n_c, 1:n_c)) > 0.0_sp)
    end if

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nr
      call euler3d_bench_init_sp(u, n_c, n_c, n_c, ldx, gam)
      call system_clock(c0)
      do s = 1, stp
        call advance()
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    do i = 2, nr
      med_s = times(i)
      j = i - 1
      do while (j >= 1)
        if (times(j) <= med_s) exit
        times(j + 1) = times(j)
        j = j - 1
      end do
      times(j + 1) = med_s
    end do
    med_s = times((nr + 1) / 2)
    cells_tot = real(n_c, dp) * real(n_c, dp) * real(n_c, dp) * real(stp, dp)
    mcups = (cells_tot * 1.0e-6_dp) / med_s
    if (present(headline)) headline = 2.56_dp * 500.0_dp * mcups / 1000.0_dp
    gbs = (real(model_bytes, dp) * cells_tot * 1.0e-9_dp) / med_s
    bw_pct = 100.0_dp * gbs / max(triad_med, 1.0e-9_dp)
    fps_e = real(stp, dp) / med_s

    write(output_unit, '(a)') '================================================================================'
    if (use_pencil) then
      write(output_unit, '(a)') 'SWIRLTRAN 3D COMPRESSIBLE EULER BENCHMARK (pencil_simd, f32, 580 B/cell)'
    else if (use_faces) then
      write(output_unit, '(a)') 'SWIRLTRAN 3D COMPRESSIBLE EULER BENCHMARK (face_flux, f32, 740 B/cell)'
    else
      write(output_unit, '(a)') 'SWIRLTRAN 3D COMPRESSIBLE EULER BENCHMARK (SSP-RK2 MUSCL-HLLC, f32, 500 B/cell)'
    end if
    write(output_unit, '(a,a,a,a,a)') 'target:   ', trim(tgt_lbl), ' (', trim(tgt_id), ')'
    write(output_unit, '(a,f7.2,a)') 'triad BW: ', triad_med, ' GB/s'
    if (use_pencil) then
      call euler3d_bench_init_sp(u_lp, n_c, n_c, n_c, ldx, gam)
      u_ref = u_lp
      do s = 1, 4
        call euler3d_bench_step_pencil_sp(u_lp, u1, w, sx, sy, sz, du, n_c, n_c, n_c, ldx, gam, dt_dx, .false.)
        call euler3d_bench_step_pencil_sp(u_ref, u1, w, sx, sy, sz, du, n_c, n_c, n_c, ldx, gam, dt_dx, .true.)
      end do
      dc_err = sum((real(u_ref(1:n_c, :, 1:n_c, 1:n_c), dp) - real(u_lp(1:n_c, :, 1:n_c, 1:n_c), dp))**2)
      dc_l2 = sqrt(dc_err / max(1.0e-30_dp, sum(real(u_lp(1:n_c, :, 1:n_c, 1:n_c), dp)**2)))
      ok_e = ok_e .and. (dc_l2 <= 1.0e-6_dp)
      write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,es9.2,a,es9.2,a,a)') &
           'grid:     ', n_c, 'x', n_c, 'x', n_c, '   steps=', stp, '   reps=', nr, &
           '   simd_vs_scalar=', rel_l2, '   dc_vs_loop=', dc_l2, '   ', merge('PASS', 'FAIL', ok_e)
    else
      write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,i0,a,es9.2,a,a)') &
           'grid:     ', n_c, 'x', n_c, 'x', n_c, '   steps=', stp, '   reps=', nr, &
           '   dc_vs_loop=', rel_l2, '   ', merge('PASS', 'FAIL', ok_e)
    end if
    write(output_unit, '(a,f8.2,a,f7.2,a,f6.1,a,f10.2,a)') &
         'result:   ', mcups, ' MCUPS   |   ', gbs, ' GB/s (', bw_pct, '% BW)   |   ', &
         fps_e, ' FPS'
    if (use_faces .or. use_pencil) then
      write(output_unit, '(a,2f12.6)') 'elapsed seconds (min, max) ', times(1), times(nr)
    else
      write(output_unit, '(a,f6.1,a)') &
         'roofline: AI=2.56 FLOP/B  |  model=500 B/cell  |  ', bw_pct, '% of STREAM Triad'
    end if
    write(output_unit, '(a)') '================================================================================'

    if (len_trim(jpath) > 0) then
      jrow(1)%variant = 'do_concurrent'
      if (use_faces) jrow(1)%variant = 'face_flux'
      if (use_pencil) jrow(1)%variant = 'pencil_simd'
      jrow(1)%solver = 'euler3d_hllc_rk2'
      jrow(1)%prec_bits = 32
      jrow(1)%nx = n_c; jrow(1)%ny = n_c * n_c; jrow(1)%steps = stp; jrow(1)%reps = nr
      jrow(1)%modeled_b_cell = model_bytes
      jrow(1)%median_s = med_s; jrow(1)%min_s = times(1); jrow(1)%max_s = times(nr)
      jrow(1)%median_mcups = mcups
      jrow(1)%min_mcups = (cells_tot * 1.0e-6_dp) / times(nr)
      jrow(1)%max_mcups = (cells_tot * 1.0e-6_dp) / times(1)
      jrow(1)%ns_per_cell = (med_s * 1.0e9_dp) / cells_tot
      jrow(1)%est_gbs = gbs; jrow(1)%triad_gbs = triad_med
      jrow(1)%bw_frac = gbs / max(triad_med, 1.0e-9_dp)
      jrow(1)%rel_l2_vs_loop = rel_l2
      jrow(1)%checksum = bit_checksum_sp(u(1:n_c, 1, 1:n_c, max(1, n_c / 2)))
      jrow(1)%valid = ok_e
      call write_bench_jsonl(jpath, jrow, 1, bst)
      if (.not. status_is_ok(bst)) then
        write(error_unit, '(a)') trim(bst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'wrote JSONL benchmark rows: ', trim(jpath)
    end if
    if (allocated(du)) deallocate(du)
    if (allocated(u_lp)) deallocate(u_lp)
    deallocate(u, u1, w, sx, sy, sz, u_ref, times)
    if (.not. ok_e) then
      write(error_unit, '(a)') 'euler3d benchmark correctness receipt FAILED'
      stop 1, quiet=.true.
    end if

  contains
    subroutine advance()
      if (use_pencil) then
        call euler3d_bench_step_pencil_sp(u, u1, w, sx, sy, sz, du, n_c, n_c, n_c, ldx, gam, dt_dx, .true.)
      else if (use_faces) then
        call euler3d_bench_step_sp(u, u1, w, sx, sy, sz, n_c, n_c, n_c, ldx, gam, dt_dx, .true., flux)
      else
        call euler3d_bench_step_sp(u, u1, w, sx, sy, sz, n_c, n_c, n_c, ldx, gam, dt_dx, .true.)
      end if
    end subroutine advance
  end subroutine run_bench_euler3d_cli

  !> Flat-array GPU/CPU 2.5D Flux-CT Compressible MHD benchmark (SSP-RK2, div(B)=0).
  subroutine run_bench_mhd_cli(custom_size, req_nx, req_ny, nsteps, nreps, jpath, headline, pencil)
    logical, intent(in) :: custom_size
    integer, intent(in) :: req_nx, req_ny, nsteps, nreps
    character(len=*), intent(in) :: jpath
    real(dp), intent(out), optional :: headline
    logical, intent(in), optional :: pencil
    logical :: use_pencil
    integer :: nx_b, ny_b, ldx, stp, nr, r, s, i, j, im, jm
    real(sp), allocatable :: u(:, :, :), u1(:, :, :), w(:, :, :), fx(:, :, :), fy(:, :, :)
    real(sp), allocatable :: bxf(:, :), byf(:, :), bxf1(:, :), byf1(:, :), ezc(:, :)
    real(sp), allocatable :: u_ref(:, :, :), bxf_ref(:, :), byf_ref(:, :)
    real(dp), allocatable :: times(:)
    real(dp) :: triad_med, triad_min, triad_max, med_s, cells_tot, mcups, gbs, fps_m, bw_pct
    real(dp) :: err_s, ref_s, rel_l2, max_divb, div_c
    real(sp) :: gam, dt_dx, min_r
    integer(i64) :: c0, c1, crate
    type(bench_row_t) :: jrow(1)
    type(status_t) :: bst
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    logical :: ok_m

    use_pencil = .false.
    if (present(pencil)) use_pencil = pencil

    nx_b = 512; ny_b = 512
    if (custom_size) then
      nx_b = max(32, min(4096, req_nx))
      ny_b = max(32, min(4096, req_ny))
    end if
    stp = max(2, nsteps)
    nr = max(3, nreps)
    gam = 5.0_sp / 3.0_sp
    dt_dx = 0.08_sp

    call swirlmark_detect_target(tgt_id, tgt_lbl)
    if (trim(tgt_id) == 'cpu-1t') then
      call measure_triad_gbs(2000000, nr, triad_med, triad_min, triad_max)
    else
      call measure_triad_dc_gbs(16000000, nr, triad_med, triad_min, triad_max)
    end if

    ldx = mhd_bench_ldx(nx_b)
    allocate(u(ldx, 8, ny_b), u1(ldx, 8, ny_b), w(ldx, 8, ny_b), fx(ldx, 8, ny_b), fy(ldx, 8, ny_b))
    allocate(bxf(ldx, ny_b), byf(ldx, ny_b), bxf1(ldx, ny_b), byf1(ldx, ny_b), ezc(ldx, ny_b))
    allocate(u_ref(ldx, 8, ny_b), bxf_ref(ldx, ny_b), byf_ref(ldx, ny_b), times(nr))
    u1 = 0.0_sp; w = 0.0_sp; fx = 0.0_sp; fy = 0.0_sp; bxf1 = 0.0_sp; byf1 = 0.0_sp; ezc = 0.0_sp

    ! Reference receipt: 2 explicit_loop steps vs 2 do_concurrent steps + div(B)=0 check.
    call mhd_bench_init_sp(u_ref, bxf_ref, byf_ref, nx_b, ny_b, ldx, gam)
    call mhd_bench_step_sp(u_ref, u1, w, fx, fy, bxf_ref, byf_ref, bxf1, byf1, ezc, &
         nx_b, ny_b, ldx, gam, dt_dx, .false.)
    call mhd_bench_step_sp(u_ref, u1, w, fx, fy, bxf_ref, byf_ref, bxf1, byf1, ezc, &
         nx_b, ny_b, ldx, gam, dt_dx, .false.)
    call mhd_bench_init_sp(u, bxf, byf, nx_b, ny_b, ldx, gam)
    if (use_pencil) then
      call mhd_bench_step_pencil_sp(u, u1, w, fx, fy, bxf, byf, bxf1, byf1, ezc, &
           nx_b, ny_b, ldx, gam, dt_dx, .true.)
      call mhd_bench_step_pencil_sp(u, u1, w, fx, fy, bxf, byf, bxf1, byf1, ezc, &
           nx_b, ny_b, ldx, gam, dt_dx, .true.)
    else
      call mhd_bench_step_sp(u, u1, w, fx, fy, bxf, byf, bxf1, byf1, ezc, &
           nx_b, ny_b, ldx, gam, dt_dx, .true.)
      call mhd_bench_step_sp(u, u1, w, fx, fy, bxf, byf, bxf1, byf1, ezc, &
           nx_b, ny_b, ldx, gam, dt_dx, .true.)
    end if

    err_s = 0.0_dp; ref_s = 0.0_dp; max_divb = 0.0_dp
    min_r = huge(1.0_sp)
    do j = 1, ny_b
      jm = merge(ny_b, j - 1, j == 1)
      do i = 1, nx_b
        im = merge(nx_b, i - 1, i == 1)
        err_s = err_s + real(u(i, 1, j) - u_ref(i, 1, j), dp)**2 + &
                        real(u(i, 5, j) - u_ref(i, 5, j), dp)**2 + &
                        real(bxf(i, j) - bxf_ref(i, j), dp)**2
        ref_s = ref_s + real(u_ref(i, 1, j), dp)**2 + real(u_ref(i, 5, j), dp)**2 + &
                        real(bxf_ref(i, j), dp)**2
        div_c = abs(real(bxf(i, j) - bxf(im, j), dp) + real(byf(i, j) - byf(i, jm), dp))
        if (div_c > max_divb) max_divb = div_c
        if (u(i, 1, j) < min_r) min_r = u(i, 1, j)
      end do
    end do
    rel_l2 = sqrt(err_s / max(1.0e-30_dp, ref_s))
    ok_m = (rel_l2 <= 1.0e-5_dp .and. max_divb <= 5.0e-5_dp .and. min_r > 0.0_sp)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nr
      call mhd_bench_init_sp(u, bxf, byf, nx_b, ny_b, ldx, gam)
      call system_clock(c0)
      do s = 1, stp
        if (use_pencil) then
          call mhd_bench_step_pencil_sp(u, u1, w, fx, fy, bxf, byf, bxf1, byf1, ezc, &
               nx_b, ny_b, ldx, gam, dt_dx, .true.)
        else
          call mhd_bench_step_sp(u, u1, w, fx, fy, bxf, byf, bxf1, byf1, ezc, &
               nx_b, ny_b, ldx, gam, dt_dx, .true.)
        end if
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    do i = 2, nr
      med_s = times(i)
      j = i - 1
      do while (j >= 1)
        if (times(j) <= med_s) exit
        times(j + 1) = times(j)
        j = j - 1
      end do
      times(j + 1) = med_s
    end do
    med_s = times((nr + 1) / 2)
    cells_tot = real(nx_b, dp) * real(ny_b, dp) * real(stp, dp)
    mcups = (cells_tot * 1.0e-6_dp) / med_s
    if (present(headline)) headline = 1.47_dp * 680.0_dp * mcups / 1000.0_dp
    gbs = (680.0_dp * cells_tot * 1.0e-9_dp) / med_s
    bw_pct = 100.0_dp * gbs / max(triad_med, 1.0e-9_dp)
    fps_m = real(stp, dp) / med_s

    write(output_unit, '(a)') '================================================================================'
    if (use_pencil) then
      write(output_unit, '(a)') 'SWIRLTRAN 2.5D FLUX-CT MHD BENCHMARK (pencil_simd HLLE+CT, f32, 680 B/cell)'
    else
      write(output_unit, '(a)') 'SWIRLTRAN 2.5D FLUX-CT MHD BENCHMARK (SSP-RK2 HLLE+CT, f32, 680 B/cell)'
    end if
    write(output_unit, '(a,a,a,a,a)') 'target:   ', trim(tgt_lbl), ' (', trim(tgt_id), ')'
    write(output_unit, '(a,f7.2,a)') 'triad BW: ', triad_med, ' GB/s'
    if (use_pencil) then
      write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,es8.2,a,es8.2,a,a)') &
           'grid:     ', nx_b, 'x', ny_b, '   steps=', stp, '   reps=', nr, &
           '   divB=', max_divb, '   simd_vs_scalar=', rel_l2, '   ', merge('PASS', 'FAIL', ok_m)
    else
      write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,es8.2,a,es8.2,a,a)') &
           'grid:     ', nx_b, 'x', ny_b, '   steps=', stp, '   reps=', nr, &
           '   divB=', max_divb, '   dc_l2=', rel_l2, '   ', merge('PASS', 'FAIL', ok_m)
    end if
    write(output_unit, '(a,f8.2,a,f7.2,a,f6.1,a,f10.2,a)') &
         'result:   ', mcups, ' MCUPS   |   ', gbs, ' GB/s (', bw_pct, '% BW)   |   ', &
         fps_m, ' FPS'
    write(output_unit, '(a,f6.1,a)') &
         'roofline: AI=1.47 FLOP/B  |  model=680 B/cell  |  ', bw_pct, '% of STREAM Triad'
    write(output_unit, '(a)') '================================================================================'

    if (len_trim(jpath) > 0) then
      jrow(1)%variant = merge('pencil_simd     ', 'do_concurrent   ', use_pencil)
      jrow(1)%solver = 'mhd_fluxct_rk2'
      jrow(1)%prec_bits = 32
      jrow(1)%nx = nx_b; jrow(1)%ny = ny_b; jrow(1)%steps = stp; jrow(1)%reps = nr
      jrow(1)%modeled_b_cell = 680
      jrow(1)%median_s = med_s; jrow(1)%min_s = times(1); jrow(1)%max_s = times(nr)
      jrow(1)%median_mcups = mcups
      jrow(1)%min_mcups = (cells_tot * 1.0e-6_dp) / times(nr)
      jrow(1)%max_mcups = (cells_tot * 1.0e-6_dp) / times(1)
      jrow(1)%ns_per_cell = (med_s * 1.0e9_dp) / cells_tot
      jrow(1)%est_gbs = gbs; jrow(1)%triad_gbs = triad_med
      jrow(1)%bw_frac = gbs / max(triad_med, 1.0e-9_dp)
      jrow(1)%rel_l2_vs_loop = rel_l2
      jrow(1)%checksum = bit_checksum_sp(u(1:nx_b, 1, 1:ny_b))
      jrow(1)%valid = ok_m
      call write_bench_jsonl(jpath, jrow, 1, bst)
      if (.not. status_is_ok(bst)) then
        write(error_unit, '(a)') trim(bst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'wrote JSONL benchmark rows: ', trim(jpath)
    end if
    deallocate(u, u1, w, fx, fy, bxf, byf, bxf1, byf1, ezc, u_ref, bxf_ref, byf_ref, times)
    if (.not. ok_m) then
      write(error_unit, '(a)') 'mhd benchmark correctness receipt FAILED'
      stop 1, quiet=.true.
    end if
  end subroutine run_bench_mhd_cli

  !> Flat-array GPU/CPU 2D 5-smooth Stockham FFT benchmark (split-complex real32).
  subroutine run_bench_fft_cli(custom_size, req_nx, req_ny, nsteps, nreps, jpath, headline, ai_out)
    logical, intent(in) :: custom_size
    integer, intent(in) :: req_nx, req_ny, nsteps, nreps
    character(len=*), intent(in) :: jpath
    real(dp), intent(out), optional :: headline, ai_out
    integer :: nx_b, ny_b, stp, nr, r, s, i, j, b_cell
    integer :: nsx, nsy, rx(FFT_MAX_STAGES), sx(FFT_MAX_STAGES), ox(FFT_MAX_STAGES)
    integer :: ry(FFT_MAX_STAGES), sy(FFT_MAX_STAGES), oy(FFT_MAX_STAGES)
    real(sp), allocatable :: twx_r(:), twx_i(:), twy_r(:), twy_i(:)
    real(sp), allocatable :: re(:, :), im(:, :), wre(:, :), wim(:, :)
    real(sp), allocatable :: tre(:, :), tim(:, :), twre(:, :), twim(:, :)
    real(sp), allocatable :: re_ref(:, :), im_ref(:, :)
    real(dp), allocatable :: times(:)
    real(dp) :: triad_med, triad_min, triad_max, med_s, cells_tot, mcells, gflops, gbs, fps_f, bw_pct
    real(dp) :: err_s, ref_s, rel_l2, flops_cell, ai_fft
    real(sp) :: inv_rt_n
    integer(i64) :: c0, c1, crate
    type(bench_row_t) :: jrow(1)
    type(status_t) :: bst
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    logical :: ok_f

    nx_b = 1024; ny_b = 1024
    if (custom_size) then
      nx_b = max(16, min(4096, req_nx))
      ny_b = max(16, min(4096, req_ny))
    end if
    if (.not. fft_is_5smooth(nx_b) .or. .not. fft_is_5smooth(ny_b)) then
      write(error_unit, '(a,i0,a,i0,a)') 'bench fft requires 5-smooth dimensions (got ', &
           nx_b, 'x', ny_b, '; try 512x512, 720x720, 1024x1024, 1920x1080, or 2048x2048)'
      stop 2, quiet=.true.
    end if
    stp = max(2, nsteps)
    nr = max(3, nreps)

    call swirlmark_detect_target(tgt_id, tgt_lbl)
    if (trim(tgt_id) == 'cpu-1t') then
      call measure_triad_gbs(2000000, nr, triad_med, triad_min, triad_max)
    else
      call measure_triad_dc_gbs(16000000, nr, triad_med, triad_min, triad_max)
    end if

    call fft_bench_plan_sp(nx_b, nsx, rx, sx, ox, twx_r, twx_i, bst)
    if (.not. status_is_ok(bst)) then
      write(error_unit, '(a)') trim(bst%message); stop 1, quiet=.true.
    end if
    call fft_bench_plan_sp(ny_b, nsy, ry, sy, oy, twy_r, twy_i, bst)
    if (.not. status_is_ok(bst)) then
      write(error_unit, '(a)') trim(bst%message); stop 1, quiet=.true.
    end if

    allocate(re(nx_b, ny_b), im(nx_b, ny_b), wre(nx_b, ny_b), wim(nx_b, ny_b))
    allocate(tre(ny_b, nx_b), tim(ny_b, nx_b), twre(ny_b, nx_b), twim(ny_b, nx_b))
    allocate(re_ref(nx_b, ny_b), im_ref(nx_b, ny_b), times(nr))
    wre = 0.0_sp; wim = 0.0_sp; tre = 0.0_sp; tim = 0.0_sp; twre = 0.0_sp; twim = 0.0_sp
    inv_rt_n = 1.0_sp / sqrt(real(nx_b, sp) * real(ny_b, sp))

    do j = 1, ny_b
      do i = 1, nx_b
        re_ref(i, j) = sin(real(i, sp) * 0.07_sp + real(j, sp) * 0.11_sp)
        im_ref(i, j) = cos(real(i, sp) * 0.05_sp - real(j, sp) * 0.13_sp)
      end do
    end do
    re = re_ref; im = im_ref

    call fft_bench_2d_sp(nx_b, ny_b, re_ref, im_ref, wre, wim, tre, tim, twre, twim, &
         nsx, rx, sx, ox, twx_r, twx_i, nsy, ry, sy, oy, twy_r, twy_i, .false., inv_rt_n)
    call fft_bench_2d_sp(nx_b, ny_b, re, im, wre, wim, tre, tim, twre, twim, &
         nsx, rx, sx, ox, twx_r, twx_i, nsy, ry, sy, oy, twy_r, twy_i, .true., inv_rt_n)

    err_s = 0.0_dp; ref_s = 0.0_dp
    do j = 1, ny_b
      do i = 1, nx_b
        err_s = err_s + real(re(i, j) - re_ref(i, j), dp)**2 + real(im(i, j) - im_ref(i, j), dp)**2
        ref_s = ref_s + real(re_ref(i, j), dp)**2 + real(im_ref(i, j), dp)**2
      end do
    end do
    rel_l2 = sqrt(err_s / max(1.0e-30_dp, ref_s))
    ok_f = (rel_l2 <= 1.0e-5_dp .and. ref_s > 0.0_dp)

    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nr
      call system_clock(c0)
      do s = 1, stp
        call fft_bench_2d_sp(nx_b, ny_b, re, im, wre, wim, tre, tim, twre, twim, &
             nsx, rx, sx, ox, twx_r, twx_i, nsy, ry, sy, oy, twy_r, twy_i, .true., inv_rt_n)
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do

    do i = 2, nr
      med_s = times(i)
      j = i - 1
      do while (j >= 1)
        if (times(j) <= med_s) exit
        times(j + 1) = times(j)
        j = j - 1
      end do
      times(j + 1) = med_s
    end do
    med_s = times((nr + 1) / 2)
    cells_tot = real(nx_b, dp) * real(ny_b, dp) * real(stp, dp)
    mcells = (cells_tot * 1.0e-6_dp) / med_s
    b_cell = 16 * (nsx + nsy + 2)
    flops_cell = 5.0_dp * log(real(nx_b, dp) * real(ny_b, dp)) / log(2.0_dp)
    gflops = (flops_cell * cells_tot * 1.0e-9_dp) / med_s
    if (present(headline)) headline = gflops
    gbs = (real(b_cell, dp) * cells_tot * 1.0e-9_dp) / med_s
    bw_pct = 100.0_dp * gbs / max(triad_med, 1.0e-9_dp)
    ai_fft = flops_cell / real(b_cell, dp)
    if (present(ai_out)) ai_out = ai_fft
    fps_f = real(stp, dp) / med_s

    write(output_unit, '(a)') '================================================================================'
    write(output_unit, '(a,i0,a)') &
         'SWIRLTRAN 2D 5-SMOOTH FFT BENCHMARK (Stockham split-c32, ', b_cell, ' B/cell)'
    write(output_unit, '(a,a,a,a,a)') 'target:   ', trim(tgt_lbl), ' (', trim(tgt_id), ')'
    write(output_unit, '(a,f7.2,a)') 'triad BW: ', triad_med, ' GB/s'
    write(output_unit, '(a,i0,a,i0,a,i0,a,i0,a,es9.2,a,a)') &
         'grid:     ', nx_b, 'x', ny_b, '   steps=', stp, '   reps=', nr, &
         '   dc_vs_loop=', rel_l2, '   ', merge('PASS', 'FAIL', ok_f)
    write(output_unit, '(a,f8.2,a,f7.2,a,f7.2,a,f6.1,a,f10.2,a)') &
         'result:   ', gflops, ' GFLOP/s  (', mcells, ' Mc/s) | ', gbs, ' GB/s (', &
         bw_pct, '% BW) | ', fps_f, ' FPS'
    write(output_unit, '(a,f4.2,a,i0,a,f6.1,a)') &
         'roofline: AI=', ai_fft, ' FLOP/B  |  model=', b_cell, ' B/cell  |  ', &
         bw_pct, '% of STREAM Triad'
    write(output_unit, '(a)') '================================================================================'

    if (len_trim(jpath) > 0) then
      jrow(1)%variant = 'do_concurrent'
      jrow(1)%solver = 'fft_5smooth_2d'
      jrow(1)%prec_bits = 32
      jrow(1)%nx = nx_b; jrow(1)%ny = ny_b; jrow(1)%steps = stp; jrow(1)%reps = nr
      jrow(1)%modeled_b_cell = b_cell
      jrow(1)%median_s = med_s; jrow(1)%min_s = times(1); jrow(1)%max_s = times(nr)
      jrow(1)%median_mcups = gflops
      jrow(1)%min_mcups = (flops_cell * cells_tot * 1.0e-9_dp) / times(nr)
      jrow(1)%max_mcups = (flops_cell * cells_tot * 1.0e-9_dp) / times(1)
      jrow(1)%ns_per_cell = (med_s * 1.0e9_dp) / cells_tot
      jrow(1)%est_gbs = gbs; jrow(1)%triad_gbs = triad_med
      jrow(1)%bw_frac = gbs / max(triad_med, 1.0e-9_dp)
      jrow(1)%rel_l2_vs_loop = rel_l2
      jrow(1)%checksum = bit_checksum_sp(re)
      jrow(1)%valid = ok_f
      call write_bench_jsonl(jpath, jrow, 1, bst)
      if (.not. status_is_ok(bst)) then
        write(error_unit, '(a)') trim(bst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'wrote JSONL benchmark rows: ', trim(jpath)
    end if
    deallocate(twx_r, twx_i, twy_r, twy_i, re, im, wre, wim, tre, tim, twre, twim, re_ref, im_ref, times)
    if (.not. ok_f) then
      write(error_unit, '(a)') 'fft benchmark correctness receipt FAILED'
      stop 1, quiet=.true.
    end if
  end subroutine run_bench_fft_cli

  !> Small-grid 3D Flux-CT timing. Reports median cell updates, exact [min..max]
  !> order statistics, and div_rel across all requested reps (issue #123).
  !> No arithmetic-intensity model is applied: the rate is MCUPS on this host.
  subroutine run_bench_mhd3d_cli(custom_size, req_n, nsteps, nreps, jpath, headline, steps_set)
    logical, intent(in) :: custom_size
    integer, intent(in) :: req_n, nsteps, nreps
    character(len=*), intent(in) :: jpath
    real(dp), intent(out), optional :: headline
    logical, intent(in), optional :: steps_set
    type(mhd3d_t) :: sim
    type(mhd3d_diag_t) :: dg
    type(status_t) :: st
    integer :: n, steps, nrep, r, s, i, j, u, ios
    real(dp), allocatable :: times(:)
    real(dp) :: dt, med_s, min_s, max_s, cells_tot, mcups, min_mc, max_mc, key
    integer(i64) :: c0, c1, crate
    logical :: use_steps
    character(len=32) :: s_mc, s_min_mc, s_max_mc, s_med, s_min, s_max, s_div

    n = 16
    if (custom_size) then
      n = max(4, min(48, req_n))
      if (req_n > 48) write(output_unit, '(a)') 'note: mhd3d grid clamped to 48'
    end if
    use_steps = custom_size
    if (present(steps_set)) use_steps = steps_set
    if (use_steps) then
      steps = max(1, nsteps)
    else
      steps = 4
    end if
    nrep = max(1, nreps)
    call mhd3d_init(sim, n, n, n, 1.0_dp, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message); stop 1, quiet=.true.
    end if
    allocate(times(nrep))
    call system_clock(count_rate=crate)
    if (crate <= 0_i64) crate = 1000_i64
    do r = 1, nrep
      call mhd3d_init_blast(sim)
      dt = mhd3d_suggest_dt(sim, 0.3_dp)
      if (.not. ieee_is_finite(dt) .or. dt <= 0.0_dp) then
        deallocate(times)
        call mhd3d_destroy(sim)
        write(error_unit, '(a)') 'mhd3d benchmark timestep is not positive'
        stop 1, quiet=.true.
      end if
      call mhd3d_step(sim, dt, .true.)
      call system_clock(c0)
      do s = 1, steps
        call mhd3d_step(sim, dt, .true.)
      end do
      call system_clock(c1)
      times(r) = max(1.0e-9_dp, real(c1 - c0, dp) / real(crate, dp))
    end do
    do i = 2, nrep
      key = times(i)
      j = i - 1
      do while (j >= 1)
        if (times(j) <= key) exit
        times(j + 1) = times(j)
        j = j - 1
      end do
      times(j + 1) = key
    end do
    min_s = times(1)
    med_s = times((nrep + 1) / 2)
    max_s = times(nrep)
    deallocate(times)

    call mhd3d_diagnostics(sim, dg)
    cells_tot = real(n, dp)**3 * real(steps, dp)
    mcups = (cells_tot * 1.0e-6_dp) / med_s
    min_mc = (cells_tot * 1.0e-6_dp) / max_s
    max_mc = (cells_tot * 1.0e-6_dp) / min_s
    if (present(headline)) headline = mcups
    write(output_unit, '(a)') 'SWIRLTRAN 3D FLUX-CT MHD (HLLE + edge EMF, real64)'
    write(output_unit, '(a,i0,a,i0,a,i0,a,es12.4,a,es10.3,a,es10.3,a,es12.4)') &
         'grid: ', n, '^3   steps=', steps, '   reps=', nrep, &
         '   mcups=', mcups, ' [', min_mc, '..', max_mc, ']   div_rel=', dg%max_div_b_rel
    if (dg%max_div_b_rel >= 1.0e-14_dp) then
      call mhd3d_destroy(sim)
      write(error_unit, '(a)') 'mhd3d benchmark div_rel is not under 1e-14'
      stop 1, quiet=.true.
    end if
    call mhd3d_destroy(sim)
    if (len_trim(jpath) == 0) return
    if (index(jpath, '..') > 0 .or. index(jpath, '\') > 0 .or. index(jpath, ':') > 0) then
      write(error_unit, '(a)') 'jsonl path is not a safe relative file'
      stop 1, quiet=.true.
    end if
    open(newunit=u, file=trim(jpath), status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      write(error_unit, '(a)') 'could not write mhd3d benchmark jsonl'
      stop 1, quiet=.true.
    end if
    write(s_mc, '(g0.6)') mcups
    write(s_min_mc, '(g0.6)') min_mc
    write(s_max_mc, '(g0.6)') max_mc
    write(s_med, '(g0.6)') med_s
    write(s_min, '(g0.6)') min_s
    write(s_max, '(g0.6)') max_s
    write(s_div, '(g0.6)') dg%max_div_b_rel
    write(u, '(a,i0,a,i0,a,i0,a)') &
         '{"name":"mhd3d","solver":"mhd3d_flux_ct","variant":"do_concurrent","nx":', n, &
         ',"steps":', steps, ',"reps":', nrep, &
         ',"median_s":' // trim(s_med) // ',"min_s":' // trim(s_min) // &
         ',"max_s":' // trim(s_max) // ',"median_mcups":' // trim(s_mc) // &
         ',"min_mcups":' // trim(s_min_mc) // ',"max_mcups":' // trim(s_max_mc) // &
         ',"mcups":' // trim(s_mc) // ',"div_rel":' // trim(s_div) // ',"valid":true}'
    close(u)
  end subroutine run_bench_mhd3d_cli

  !> Small-grid scorecard with both streaming bandwidth (triad + axpy_stream)
  !> and in-register compute roofs (fma_peak_f32 and fma_peak_f64, issue #124).
  !> bench all remains the MAC+LBM sweep.
  subroutine run_bench_archetypes_cli(custom_size, req_nx, req_ny, nsteps, nreps, jpath, card_path, &
       overlay_path, steps_set)
    logical, intent(in) :: custom_size
    integer, intent(in) :: req_nx, req_ny, nsteps, nreps
    character(len=*), intent(in) :: jpath, card_path, overlay_path
    logical, intent(in), optional :: steps_set
    integer :: n2, n3, nfft, stp, i, u, ios, npts
    real(dp) :: triad_med, triad_min, triad_max, axpy_med, axpy_min, axpy_max
    real(dp) :: pk32_med, pk32_min, pk32_max, pk64_med, pk64_min, pk64_max
    real(dp) :: gmac, glbm, g3, ge, ge3, gm, gf, ai_fft, mhd3_mcups
    real(dp) :: gep, ge3p, gmp
    type(bench_row_t) :: rows(6)
    type(status_t) :: st
    character(len=16) :: names(11)
    real(dp) :: ais(11), gfs(11)
    character(len=24) :: s_ai, s_gf, s_pk32, s_pk64
    logical :: use_steps

    n2 = 32
    n3 = 16
    use_steps = custom_size
    if (present(steps_set)) use_steps = steps_set
    if (use_steps) then
      stp = max(2, nsteps)
    else
      stp = 4
    end if
    if (custom_size) then
      n2 = max(32, min(512, req_nx))
      n3 = max(16, min(64, min(req_nx, req_ny)))
    end if
    nfft = n2
    if (.not. fft_is_5smooth(nfft)) then
      write(output_unit, '(a)') 'note: fft size snapped to 32 because the request is not 5-smooth'
      nfft = 32
    end if
    call measure_triad_gbs(2000000, max(5, nreps), triad_med, triad_min, triad_max)
    call measure_fma_gflops(2000000, max(5, nreps), axpy_med, axpy_min, axpy_max)
    call measure_fma_peak_f32_gflops(max(5, nreps), pk32_med, pk32_min, pk32_max)
    call measure_fma_peak_f64_gflops(max(5, nreps), pk64_med, pk64_min, pk64_max)
    write(output_unit, '(a,f8.2,a,f8.2,a,f8.2,a,f8.2,a)') &
         'scorecard triad ', triad_med, ' GB/s   axpy_stream ', axpy_med, &
         ' GFLOP/s   fma_peak_f32 ', pk32_med, ' GFLOP/s   fma_peak_f64 ', pk64_med, ' GFLOP/s'
    if (.not. custom_size) then
      write(output_unit, '(a)') &
           'note: default scorecard grids (32x32, 16^3) fit in CPU cache; %BW is still referenced to the 48 MB DRAM triad'
    end if
    call run_bench_case(n2, n2, stp, 20, max(5, nreps), triad_med, rows, st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message); stop 1, quiet=.true.
    end if
    call print_bench_row(output_unit, rows(VAR_CONCURRENT))
    gmac = 0.68_dp * 528.0_dp * rows(VAR_CONCURRENT)%median_mcups / 1000.0_dp
    call run_lbm_bench_case(n2, n2, stp, max(5, nreps), triad_med, rows, st)
    if (.not. status_is_ok(st)) then
      write(error_unit, '(a)') trim(st%message); stop 1, quiet=.true.
    end if
    call print_bench_row(output_unit, rows(VAR_CONCURRENT))
    glbm = 1.34_dp * 112.0_dp * rows(VAR_CONCURRENT)%median_mcups / 1000.0_dp
    call run_bench_3d_cli(.true., n3, stp, max(5, nreps), '', g3)
    call run_bench_euler_cli(.true., n2, n2, stp, max(5, nreps), '', ge)
    call run_bench_euler_cli(.true., n2, n2, stp, max(5, nreps), '', gep, pencil=.true.)
    call run_bench_euler3d_cli(.true., n3, stp, max(5, nreps), '', ge3)
    call run_bench_euler3d_cli(.true., n3, stp, max(5, nreps), '', ge3p, pencil=.true.)
    call run_bench_mhd_cli(.true., n2, n2, stp, max(5, nreps), '', gm)
    call run_bench_mhd_cli(.true., n2, n2, stp, max(5, nreps), '', gmp, pencil=.true.)
    call run_bench_fft_cli(.true., nfft, nfft, stp, max(5, nreps), '', gf, ai_fft)
    call run_bench_mhd3d_cli(.true., n3, stp, max(5, nreps), '', mhd3_mcups, steps_set=.true.)
    npts = 11
    names(1)  = 'mac';         ais(1)  = 0.68_dp;  gfs(1)  = gmac
    names(2)  = 'lbm';         ais(2)  = 1.34_dp;  gfs(2)  = glbm
    names(3)  = 'lbm3d';       ais(3)  = 1.38_dp;  gfs(3)  = g3
    names(4)  = 'euler';       ais(4)  = 1.85_dp;  gfs(4)  = ge
    names(5)  = 'euler-simd';  ais(5)  = 1.85_dp;  gfs(5)  = gep
    names(6)  = 'euler3d';     ais(6)  = 2.56_dp;  gfs(6)  = ge3
    names(7)  = 'euler3d-simd';ais(7)  = 2.56_dp;  gfs(7)  = ge3p
    names(8)  = 'mhd';         ais(8)  = 1.47_dp;  gfs(8)  = gm
    names(9)  = 'mhd-simd';    ais(9)  = 1.47_dp;  gfs(9)  = gmp
    names(10) = 'fft';         ais(10) = ai_fft;   gfs(10) = gf
    names(11) = 'axpy_stream'; ais(11) = 0.125_dp; gfs(11) = axpy_med
    write(output_unit, '(a)') 'scorecard model GFLOP/s (not a published machine result):'
    do i = 1, npts
      write(output_unit, '(a,a,a,f8.3,a,es12.4)') '  ', names(i), ' ai=', ais(i), ' gflops=', gfs(i)
    end do
    write(output_unit, '(a,es12.4,a,es12.4,a)') &
         '  compute_roof  fma_peak_f32=', pk32_med, '  fma_peak_f64=', pk64_med, &
         ' GFLOP/s (in-register ceiling)'
    write(output_unit, '(a,es12.4,a)') '  mhd3d mcups=', mhd3_mcups, &
         ' (cell updates on this host, not a GFLOP model)'
    if (len_trim(card_path) > 0) then
      call write_roofline_card_png(trim(card_path), triad_med, names, ais, gfs, npts, overlay_path, st, &
           peak_gflops_opt=pk32_med, peak_f64_opt=pk64_med)
      if (.not. status_is_ok(st)) then
        write(error_unit, '(a)') trim(st%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'wrote roofline card ', trim(card_path)
    end if
    if (len_trim(jpath) > 0) then
      if (index(jpath, '..') > 0 .or. index(jpath, '\') > 0 .or. index(jpath, ':') > 0) then
        write(error_unit, '(a)') 'jsonl path is not a safe relative file'
        stop 1, quiet=.true.
      end if
      open(newunit=u, file=trim(jpath), status='replace', action='write', iostat=ios)
      if (ios /= 0) then
        write(error_unit, '(a)') 'could not write scorecard jsonl'
        stop 1, quiet=.true.
      end if
      do i = 1, npts
        write(s_ai, '(g0.6)') ais(i)
        write(s_gf, '(g0.6)') gfs(i)
        write(u, '(a)') '{"name":"' // trim(names(i)) // '","ai":' // trim(s_ai) // &
             ',"gflops":' // trim(s_gf) // '}'
      end do
      write(s_pk32, '(g0.6)') pk32_med
      write(s_pk64, '(g0.6)') pk64_med
      write(u, '(a)') '{"name":"fma_peak_f32","kind":"compute_roof","gflops":' // trim(s_pk32) // '}'
      write(u, '(a)') '{"name":"fma_peak_f64","kind":"compute_roof","gflops":' // trim(s_pk64) // '}'
      close(u)
      write(output_unit, '(a,a)') 'wrote scorecard jsonl ', trim(jpath)
    end if
  end subroutine run_bench_archetypes_cli

  !> Run SwirlMark multi-resolution CPU + GPU hardware benchmark ladder (Retro -> 4K).
  subroutine run_swirlmark_cli(max_tier, nreps, color_mode, jpath, card_path, compare_cpu, no_compare)
    integer, intent(in) :: max_tier, nreps, color_mode
    character(len=*), intent(in) :: jpath, card_path
    logical, intent(in) :: compare_cpu, no_compare
    type(swirlmark_tier_t) :: tiers(SWIRLMARK_NUM_TIERS), cpu_tiers(SWIRLMARK_NUM_TIERS)
    type(bench_row_t), allocatable :: jrows(:)
    type(status_t) :: bst
    real(dp) :: triad_med, triad_min, triad_max
    real(dp) :: cpu_triad_med, cpu_triad_min, cpu_triad_max
    real(dp) :: mac_x, lbm_x, score_x
    integer :: nt, k, score, cpu_score, njrows, triad_n
    character(len=28) :: verdict, cpu_verdict
    character(len=16) :: tgt_id
    character(len=32) :: tgt_lbl
    character(len=16) :: tnames(SWIRLMARK_NUM_TIERS)
    integer :: tnx(SWIRLMARK_NUM_TIERS), tny(SWIRLMARK_NUM_TIERS)
    real(sp) :: tmac(SWIRLMARK_NUM_TIERS), tm_fps(SWIRLMARK_NUM_TIERS)
    real(sp) :: tlbm(SWIRLMARK_NUM_TIERS), tl_fps(SWIRLMARK_NUM_TIERS)
    character(len=96) :: hw_lbl
    character(len=12) :: gstr
    logical :: do_cmp

    nt = max(1, min(SWIRLMARK_NUM_TIERS, max_tier))
    call swirlmark_detect_target(tgt_id, tgt_lbl)
    do_cmp = (compare_cpu .or. (trim(tgt_id) /= 'cpu-1t')) .and. (.not. no_compare)

    triad_n = merge(4000000, 16000000, trim(tgt_id) == 'cpu-1t')
    call measure_triad_dc_gbs(triad_n, max(5, nreps), triad_med, triad_min, triad_max)
    cpu_triad_med = triad_med
    if (do_cmp) then
      call measure_triad_gbs(4000000, max(5, nreps), cpu_triad_med, cpu_triad_min, cpu_triad_max)
    end if

    write(output_unit, '(a)') '================================================================================'
    write(output_unit, '(a)') 'SWIRLMARK  Multi-Resolution Fluid Benchmark'
    write(output_unit, '(a,a,a,a,a)') 'target:   ', trim(tgt_lbl), ' (', trim(tgt_id), ')'
    write(output_unit, '(a,a)') 'compiler: ', compiler_version()
    write(output_unit, '(a,a)') 'options:  ', compiler_options()
    write(output_unit, '(a,f7.2,a)') 'STREAM triad (target):  ', triad_med, &
         ' GB/s (real64, do_concurrent, 24 B/elem)'
    if (do_cmp) then
      write(output_unit, '(a,f7.2,a)') 'STREAM triad (CPU 1T):  ', cpu_triad_med, &
           ' GB/s (real64, explicit_loop, 24 B/elem)'
    end if
    write(output_unit, '(a)') '--------------------------------------------------------------------------------'
    write(output_unit, '(a)') 'Roofline: MAC AI=0.68 FLOP/B (528 B/cell) | LBM AI=1.34 FLOP/B (112 B/cell)'
    write(output_unit, '(a)') 'Tier         Grid        MAC MCUPS  MAC FPS   LBM MLUPS  LBM FPS   %BW   Check'

    njrows = merge(4 * nt, 2 * nt, do_cmp)
    allocate(jrows(njrows))
    do k = 1, nt
      call run_swirlmark_tier(k, max(3, nreps), triad_med, tiers(k), bst)
      if (.not. status_is_ok(bst)) then
        write(error_unit, '(a)') trim(bst%message)
        deallocate(jrows)
        stop 1, quiet=.true.
      end if
      jrows(2 * k - 1) = tiers(k)%mac_row
      jrows(2 * k)     = tiers(k)%lbm_row
      tnames(k) = tiers(k)%name
      tnx(k)    = tiers(k)%nx
      tny(k)    = tiers(k)%ny
      tmac(k)   = real(tiers(k)%mac_row%median_mcups, sp)
      tm_fps(k) = real(tiers(k)%mac_fps, sp)
      tlbm(k)   = real(tiers(k)%lbm_row%median_mcups, sp)
      tl_fps(k) = real(tiers(k)%lbm_fps, sp)

      write(gstr, '(i0,a,i0)') tiers(k)%nx, 'x', tiers(k)%ny
      write(output_unit, '(a12,1x,a10,1x,f9.2,1x,f8.1,2x,f9.2,1x,f8.1,2x,i4,a,2x,a)') &
           tiers(k)%name(1:12), gstr(1:10), &
           tiers(k)%mac_row%median_mcups, tiers(k)%mac_fps, &
           tiers(k)%lbm_row%median_mcups, tiers(k)%lbm_fps, &
           nint(100.0_dp * max(tiers(k)%mac_row%bw_frac, tiers(k)%lbm_row%bw_frac)), '%', &
           merge('PASS', 'FAIL', tiers(k)%mac_row%valid .and. tiers(k)%lbm_row%valid)
    end do

    call swirlmark_compute_score(tiers, nt, score, verdict)
    cpu_score = 0
    if (do_cmp) then
      write(output_unit, '(a)') '--------------------------------------------------------------------------------'
      write(output_unit, '(a,a,a)') 'CPU 1T Baseline vs Target (', trim(tgt_lbl), '):'
      write(output_unit, '(a)') 'Tier         Grid        CPU MAC   TGT MAC   MAC x    CPU LBM   TGT LBM   LBM x'
      do k = 1, nt
        call run_swirlmark_tier_variant(k, VAR_LOOP, max(3, nreps), cpu_triad_med, cpu_tiers(k), bst)
        if (.not. status_is_ok(bst)) then
          write(error_unit, '(a)') trim(bst%message)
          deallocate(jrows)
          stop 1, quiet=.true.
        end if
        jrows(2 * nt + 2 * k - 1) = cpu_tiers(k)%mac_row
        jrows(2 * nt + 2 * k)     = cpu_tiers(k)%lbm_row
        mac_x = tiers(k)%mac_row%median_mcups / max(cpu_tiers(k)%mac_row%median_mcups, 1.0e-6_dp)
        lbm_x = tiers(k)%lbm_row%median_mcups / max(cpu_tiers(k)%lbm_row%median_mcups, 1.0e-6_dp)
        write(gstr, '(i0,a,i0)') tiers(k)%nx, 'x', tiers(k)%ny
        write(output_unit, '(a12,1x,a10,1x,f8.1,2x,f8.1,1x,f6.2,a,2x,f8.1,2x,f8.1,1x,f6.2,a)') &
             tiers(k)%name(1:12), gstr(1:10), &
             cpu_tiers(k)%mac_row%median_mcups, tiers(k)%mac_row%median_mcups, mac_x, 'x', &
             cpu_tiers(k)%lbm_row%median_mcups, tiers(k)%lbm_row%median_mcups, lbm_x, 'x'
      end do
      call swirlmark_compute_score(cpu_tiers, nt, cpu_score, cpu_verdict)
      score_x = real(score, dp) / real(max(1, cpu_score), dp)
      write(output_unit, '(a)') '--------------------------------------------------------------------------------'
      write(output_unit, '(a,i0,a,a,a)') 'CPU 1T SCORE:    ', cpu_score, '  (', trim(cpu_verdict), ')'
      write(output_unit, '(a,i0,a,a,a,f6.2,a)') 'SWIRLMARK SCORE: ', score, &
           '  (', trim(verdict), ')  |  SPEEDUP: ', score_x, 'x'
    else
      write(output_unit, '(a)') '--------------------------------------------------------------------------------'
      write(output_unit, '(a,i0,a,a)') 'SWIRLMARK SCORE: ', score, '   |   VERDICT: ', trim(verdict)
    end if
    write(output_unit, '(a)') '================================================================================'
    if (color_mode == MODE_PLAIN) continue

    if (len_trim(jpath) > 0) then
      call write_bench_jsonl(jpath, jrows, njrows, bst)
      if (.not. status_is_ok(bst)) then
        write(error_unit, '(a)') trim(bst%message)
        deallocate(jrows)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'wrote JSONL benchmark rows: ', trim(jpath)
    end if

    if (len_trim(card_path) > 0) then
      hw_lbl = compiler_version()
      if (do_cmp) then
        call write_bench_card_png(trim(card_path), trim(hw_lbl), real(triad_med, sp), &
             score, trim(verdict), nt, tnames(1:nt), tnx(1:nt), tny(1:nt), &
             tmac(1:nt), tm_fps(1:nt), tlbm(1:nt), tl_fps(1:nt), bst, &
             target_label=trim(tgt_lbl), cpu_score=cpu_score)
      else
        call write_bench_card_png(trim(card_path), trim(hw_lbl), real(triad_med, sp), &
             score, trim(verdict), nt, tnames(1:nt), tnx(1:nt), tny(1:nt), &
             tmac(1:nt), tm_fps(1:nt), tlbm(1:nt), tl_fps(1:nt), bst, &
             target_label=trim(tgt_lbl))
      end if
      if (.not. status_is_ok(bst)) then
        write(error_unit, '(a)') trim(bst%message)
        deallocate(jrows)
        stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved benchmark scorecard PNG: ', trim(card_path)
    end if

    deallocate(jrows)
  end subroutine run_swirlmark_cli

end module swirltran_bench_cli
