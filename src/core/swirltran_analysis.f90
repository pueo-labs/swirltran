!> Wave 31 general-purpose scientific field inspection, diffing, slicing,
!> and 2D radial power spectrum analysis in 100% pure Fortran 2018.
!>
!> Terminal-free src/core/ module supporting:
!>   - Quantitative distribution statistics (min, p05, p50, mean, std, p95, p99,
!>     max, RMS, skewness, valid/nodata counts, 10-bin histogram) + JSON output.
!>   - Field-to-field numerical diffing (L1, L2, rel-L2, RMSE, bias, Linf with
!>     exact worst (ix,iy), Pearson r, nodata agreement, checksum parity) + 3-panel
!>     A | B | (A-B) diverging anomaly PNG export.
!>   - 1D spatial slices (slice-x, slice-y) and temporal point probes.
!>   - 2D isotropic radial power spectrum E(k) with inertial-range spectral slope
!>     powered by swirltran_fft (5-smooth O(N log N) mixed-radix FFT).
module swirltran_analysis
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_is_ok
  use swirltran_reduce, only: bit_checksum_sp
  use swirltran_palette, only: THEME_THERMAL, THEME_ANOMALY, palette_lut_t, palette_init
  use swirltran_png, only: write_rgb_png
  use swirltran_scene_display, only: scene_is_nodata
  use swirltran_fft, only: fft_rfft_2d_power
  implicit none
  private

  public :: field_stats_t, field_diff_t
  public :: compute_field_stats, write_field_stats, write_field_stats_csv_row
  public :: compute_field_diff, write_field_diff, write_field_diff_csv_row, write_diff_png
  public :: compute_radial_spectrum, write_radial_spectrum
  public :: write_slice_1d, write_probe_table, write_hovmoller, write_hovmoller_png
  public :: json_escape_ascii

  type :: field_stats_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: n_valid = 0
    integer :: n_nodata = 0
    real(dp) :: vmin = 0.0_dp
    real(dp) :: p05 = 0.0_dp
    real(dp) :: p50 = 0.0_dp
    real(dp) :: mean = 0.0_dp
    real(dp) :: std = 0.0_dp
    real(dp) :: p95 = 0.0_dp
    real(dp) :: p99 = 0.0_dp
    real(dp) :: vmax = 0.0_dp
    real(dp) :: rms = 0.0_dp
    real(dp) :: skewness = 0.0_dp
    integer :: hist(10) = 0
    character(len=8) :: checksum = '00000000'
  end type field_stats_t

  type :: field_diff_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: n_both = 0
    integer :: mask_mismatch = 0
    real(dp) :: l1 = 0.0_dp
    real(dp) :: l2 = 0.0_dp
    real(dp) :: rel_l2 = 0.0_dp
    real(dp) :: rmse = 0.0_dp
    real(dp) :: bias = 0.0_dp
    real(dp) :: linf = 0.0_dp
    integer :: max_ix = 0
    integer :: max_iy = 0
    real(dp) :: corr_r = 0.0_dp
    character(len=8) :: cksum_a = '00000000'
    character(len=8) :: cksum_b = '00000000'
    logical :: bit_exact = .false.
  end type field_diff_t

contains

  !> Escape a string for safe inclusion inside a JSON double-quoted literal.
  pure function json_escape_ascii(s) result(out)
    character(len=*), intent(in) :: s
    character(len=:), allocatable :: out
    character(len=2) :: esc
    integer :: i, n, ic, m
    character(len=:), allocatable :: tmp

    n = len_trim(s)
    allocate(character(len=max(1, 2 * n)) :: tmp)
    m = 0
    do i = 1, n
      ic = iachar(s(i:i))
      if (s(i:i) == '"' .or. s(i:i) == '\') then
        esc = '\' // s(i:i)
        tmp(m + 1:m + 2) = esc
        m = m + 2
      else if (ic == 9) then
        tmp(m + 1:m + 2) = '\t'
        m = m + 2
      else if (ic == 10) then
        tmp(m + 1:m + 2) = '\n'
        m = m + 2
      else if (ic == 13) then
        tmp(m + 1:m + 2) = '\r'
        m = m + 2
      else if (ic >= 32 .and. ic <= 126) then
        m = m + 1
        tmp(m:m) = s(i:i)
      else
        m = m + 1
        tmp(m:m) = ' '
      end if
    end do
    if (m > 0) then
      out = tmp(1:m)
    else
      out = ''
    end if
  end function json_escape_ascii

  !> O(1)-stack iterative heapsort for exact quantile extraction in real(dp).
  pure subroutine heapsort_dp(a, n)
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n)
    integer :: start, fin, root, child, swp
    real(dp) :: tmp

    if (n <= 1) return
    do start = n / 2, 1, -1
      root = start
      do
        child = 2 * root
        if (child > n) exit
        swp = root
        if (a(swp) < a(child)) swp = child
        if (child + 1 <= n) then
          if (a(swp) < a(child + 1)) swp = child + 1
        end if
        if (swp == root) exit
        tmp = a(root); a(root) = a(swp); a(swp) = tmp
        root = swp
      end do
    end do
    do fin = n, 2, -1
      tmp = a(fin); a(fin) = a(1); a(1) = tmp
      root = 1
      do
        child = 2 * root
        if (child > fin - 1) exit
        swp = root
        if (a(swp) < a(child)) swp = child
        if (child + 1 <= fin - 1) then
          if (a(swp) < a(child + 1)) swp = child + 1
        end if
        if (swp == root) exit
        tmp = a(root); a(root) = a(swp); a(swp) = tmp
        root = swp
      end do
    end do
  end subroutine heapsort_dp

  pure real(dp) function quantile_sorted(a, n, q) result(val)
    integer, intent(in) :: n
    real(dp), intent(in) :: a(n), q
    integer :: idx
    if (n <= 0) then; val = 0.0_dp; return; end if
    idx = max(1, min(n, 1 + nint(q * real(n - 1, dp))))
    val = a(idx)
  end function quantile_sorted

  !> Compute complete distribution statistics and 10-bin histogram on a 2D field.
  subroutine compute_field_stats(field, nx, ny, nodata, stats)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: field(nx, ny), nodata
    type(field_stats_t), intent(out) :: stats
    real(dp), allocatable :: vals(:)
    integer :: i, j, nv, k, bin
    real(dp) :: v, s1, s2, s3, d, span

    stats = field_stats_t()
    stats%nx = nx; stats%ny = ny
    write(stats%checksum, '(z8.8)') bit_checksum_sp(field)
    allocate(vals(max(1, nx * ny)))
    nv = 0
    s1 = 0.0_dp; s2 = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        if (scene_is_nodata(field(i, j), nodata)) then
          stats%n_nodata = stats%n_nodata + 1
        else
          nv = nv + 1
          v = real(field(i, j), dp)
          vals(nv) = v
          s1 = s1 + v
          s2 = s2 + v * v
        end if
      end do
    end do
    stats%n_valid = nv
    if (nv == 0) then; deallocate(vals); return; end if

    call heapsort_dp(vals, nv)
    stats%vmin = vals(1)
    stats%vmax = vals(nv)
    stats%p05  = quantile_sorted(vals, nv, 0.05_dp)
    stats%p50  = quantile_sorted(vals, nv, 0.50_dp)
    stats%p95  = quantile_sorted(vals, nv, 0.95_dp)
    stats%p99  = quantile_sorted(vals, nv, 0.99_dp)
    stats%mean = s1 / real(nv, dp)
    stats%rms  = sqrt(max(0.0_dp, s2 / real(nv, dp)))

    s2 = 0.0_dp; s3 = 0.0_dp
    span = stats%vmax - stats%vmin
    stats%hist = 0
    do k = 1, nv
      d = vals(k) - stats%mean
      s2 = s2 + d * d
      s3 = s3 + d * d * d
      if (span > 1.0e-30_dp) then
        bin = max(1, min(10, 1 + int(((vals(k) - stats%vmin) / span) * 10.0_dp)))
      else
        bin = 5
      end if
      stats%hist(bin) = stats%hist(bin) + 1
    end do
    stats%std = sqrt(max(0.0_dp, s2 / real(nv, dp)))
    if (stats%std > 1.0e-30_dp) then
      stats%skewness = (s3 / real(nv, dp)) / (stats%std**3)
    else
      stats%skewness = 0.0_dp
    end if
    deallocate(vals)
  end subroutine compute_field_stats

  !> Write field statistics in human-readable 80-column format or strict JSON.
  subroutine write_field_stats(unit_no, label, s, as_json)
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: label
    type(field_stats_t), intent(in) :: s
    logical, intent(in) :: as_json
    integer :: k, hmax, bar_n

    if (as_json) then
      write(unit_no, '(a,a,a,i0,a,i0,a,i0,a,i0,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,' // &
           'es14.6,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,a,a)') &
           '{"label":"', json_escape_ascii(label), '","nx":', s%nx, ',"ny":', s%ny, &
           ',"n_valid":', s%n_valid, ',"n_nodata":', s%n_nodata, &
           ',"min":', s%vmin, ',"p05":', s%p05, ',"p50":', s%p50, ',"mean":', s%mean, &
           ',"std":', s%std, ',"p95":', s%p95, ',"p99":', s%p99, ',"max":', s%vmax, &
           ',"rms":', s%rms, ',"skew":', s%skewness, ',"checksum":"0x', s%checksum, '"}'
      return
    end if

    write(unit_no, '(a)') repeat('=', 72)
    write(unit_no, '(a,a)') 'SWIRLTRAN FIELD STATISTICS: ', trim(label)
    write(unit_no, '(a)') repeat('-', 72)
    write(unit_no, '(a,i0,a,i0,a,i0,a,i0,a,a)') 'grid: ', s%nx, 'x', s%ny, &
         '   valid=', s%n_valid, '  nodata=', s%n_nodata, '  checksum=0x', s%checksum
    write(unit_no, '(a,es12.4,a,es12.4,a,es12.4)') 'min/p50/max : ', s%vmin, ' / ', s%p50, ' / ', s%vmax
    write(unit_no, '(a,es12.4,a,es12.4,a,es12.4)') 'mean/std/rms: ', s%mean, ' / ', s%std, ' / ', s%rms
    write(unit_no, '(a,es12.4,a,es12.4,a,es12.4,a,f7.3)') 'p05/p95/p99 : ', s%p05, ' / ', s%p95, &
         ' / ', s%p99, '   skew=', s%skewness
    hmax = max(1, maxval(s%hist))
    write(unit_no, '(a)', advance='no') 'histogram   : '
    do k = 1, 10
      bar_n = max(0, min(8, nint(real(s%hist(k), dp) / real(hmax, dp) * 8.0_dp)))
      write(unit_no, '(i0)', advance='no') bar_n
      if (k < 10) write(unit_no, '(a)', advance='no') '-'
    end do
    write(unit_no, '(a)') '  (0..8 decile density)'
    write(unit_no, '(a)') repeat('=', 72)
  end subroutine write_field_stats

  !> Write one CSV row of per-frame field statistics (optional header row).
  subroutine write_field_stats_csv_row(unit_no, frame_idx, valid_utc, s, write_hdr)
    integer, intent(in) :: unit_no, frame_idx
    character(len=*), intent(in) :: valid_utc
    type(field_stats_t), intent(in) :: s
    logical, intent(in) :: write_hdr

    if (write_hdr) then
      write(unit_no, '(a)') 'frame,valid_utc,n_valid,n_nodata,min,p05,p50,mean,std,p95,p99,max,rms,skew,checksum'
    end if
    write(unit_no, '(i0,a,a,a,i0,a,i0,10(a,es14.6),a,a)') &
         frame_idx, ',', trim(valid_utc), ',', s%n_valid, ',', s%n_nodata, &
         ',', s%vmin, ',', s%p05, ',', s%p50, ',', s%mean, ',', s%std, &
         ',', s%p95, ',', s%p99, ',', s%vmax, ',', s%rms, ',', s%skewness, &
         ',0x', s%checksum
  end subroutine write_field_stats_csv_row

  !> Compare two co-located 2D fields A and B (L1, L2, rel-L2, RMSE, bias, Linf, Pearson r).
  subroutine compute_field_diff(a, b, nx, ny, nodata, diff, nodata_b)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: a(nx, ny), b(nx, ny), nodata
    type(field_diff_t), intent(out) :: diff
    real(sp), intent(in), optional :: nodata_b
    integer :: i, j
    logical :: na, nb
    real(sp) :: nd_b
    real(dp) :: va, vb, d, ad, sum_abs, sum_d, sum_d2, sum_b2
    real(dp) :: mean_a, mean_b, sa, sb, cov, da, db, denom

    nd_b = nodata
    if (present(nodata_b)) nd_b = nodata_b
    diff = field_diff_t()
    diff%nx = nx; diff%ny = ny
    write(diff%cksum_a, '(z8.8)') bit_checksum_sp(a)
    write(diff%cksum_b, '(z8.8)') bit_checksum_sp(b)

    sum_abs = 0.0_dp; sum_d = 0.0_dp; sum_d2 = 0.0_dp; sum_b2 = 0.0_dp
    sa = 0.0_dp; sb = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        na = scene_is_nodata(a(i, j), nodata)
        nb = scene_is_nodata(b(i, j), nd_b)
        if (na .neqv. nb) then
          diff%mask_mismatch = diff%mask_mismatch + 1
          cycle
        end if
        if (na) cycle
        va = real(a(i, j), dp)
        vb = real(b(i, j), dp)
        d = va - vb
        ad = abs(d)
        diff%n_both = diff%n_both + 1
        sum_abs = sum_abs + ad
        sum_d = sum_d + d
        sum_d2 = sum_d2 + d * d
        sum_b2 = sum_b2 + vb * vb
        sa = sa + va; sb = sb + vb
        if (ad > diff%linf .or. diff%n_both == 1) then
          diff%linf = ad
          diff%max_ix = i
          diff%max_iy = j
        end if
      end do
    end do

    if (diff%n_both > 0) then
      diff%l1 = sum_abs / real(diff%n_both, dp)
      diff%l2 = sqrt(sum_d2)
      diff%rmse = sqrt(sum_d2 / real(diff%n_both, dp))
      diff%bias = sum_d / real(diff%n_both, dp)
      if (sum_b2 > 1.0e-30_dp) then
        diff%rel_l2 = sqrt(sum_d2 / sum_b2)
      else
        diff%rel_l2 = diff%l2
      end if
      mean_a = sa / real(diff%n_both, dp)
      mean_b = sb / real(diff%n_both, dp)
      cov = 0.0_dp; da = 0.0_dp; db = 0.0_dp
      do j = 1, ny
        do i = 1, nx
          if (scene_is_nodata(a(i, j), nodata) .or. scene_is_nodata(b(i, j), nd_b)) cycle
          va = real(a(i, j), dp) - mean_a
          vb = real(b(i, j), dp) - mean_b
          cov = cov + va * vb
          da = da + va * va
          db = db + vb * vb
        end do
      end do
      denom = sqrt(da * db)
      if (denom > 1.0e-30_dp) then
        diff%corr_r = max(-1.0_dp, min(1.0_dp, cov / denom))
      else if (diff%linf <= 0.0_dp) then
        diff%corr_r = 1.0_dp
      end if
    end if
    diff%bit_exact = (diff%mask_mismatch == 0 .and. diff%linf <= 0.0_dp .and. diff%cksum_a == diff%cksum_b)
  end subroutine compute_field_diff

  subroutine write_field_diff(unit_no, label_a, label_b, d, as_json)
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: label_a, label_b
    type(field_diff_t), intent(in) :: d
    logical, intent(in) :: as_json

    if (as_json) then
      write(unit_no, '(a,a,a,a,a,i0,a,i0,a,i0,a,i0,a,es14.6,a,es14.6,a,es14.6,a,es14.6,' // &
           'a,es14.6,a,es14.6,a,i0,a,i0,a,f10.6,a,a,a,a,a,a,a)') &
           '{"a":"', json_escape_ascii(label_a), '","b":"', json_escape_ascii(label_b), &
           '","nx":', d%nx, ',"ny":', d%ny, &
           ',"n_both":', d%n_both, ',"mask_mismatch":', d%mask_mismatch, &
           ',"l1":', d%l1, ',"l2":', d%l2, ',"rel_l2":', d%rel_l2, &
           ',"rmse":', d%rmse, ',"bias":', d%bias, ',"linf":', d%linf, &
           ',"max_ix":', d%max_ix, ',"max_iy":', d%max_iy, ',"corr_r":', d%corr_r, &
           ',"bit_exact":', merge('true ', 'false', d%bit_exact), &
           ',"cksum_a":"0x', d%cksum_a, '","cksum_b":"0x', d%cksum_b, '"}'
      return
    end if
    write(unit_no, '(a)') repeat('=', 72)
    write(unit_no, '(a)') 'SWIRLTRAN FIELD DIFF'
    write(unit_no, '(a)') repeat('-', 72)
    write(unit_no, '(a,a,a,a)') 'A: ', trim(label_a), '   checksum=0x', d%cksum_a
    write(unit_no, '(a,a,a,a)') 'B: ', trim(label_b), '   checksum=0x', d%cksum_b
    write(unit_no, '(a,i0,a,i0,a,i0,a,i0,a,l1)') 'grid: ', d%nx, 'x', d%ny, &
         '  valid_pairs=', d%n_both, '  mask_mismatch=', d%mask_mismatch, '  bit_exact=', d%bit_exact
    write(unit_no, '(a,es12.4,a,es12.4,a,es12.4)') 'rel_L2 / RMSE / L1 : ', d%rel_l2, ' / ', d%rmse, ' / ', d%l1
    write(unit_no, '(a,es12.4,a,i0,a,i0,a,es12.4,a,f9.6)') 'Linf=', d%linf, &
         ' at (', d%max_ix, ',', d%max_iy, ')   bias=', d%bias, '   r=', d%corr_r
    write(unit_no, '(a)') repeat('=', 72)
  end subroutine write_field_diff

  !> Write one CSV row of per-frame field diff metrics (optional header row).
  subroutine write_field_diff_csv_row(unit_no, frame_idx, d, write_hdr)
    integer, intent(in) :: unit_no, frame_idx
    type(field_diff_t), intent(in) :: d
    logical, intent(in) :: write_hdr

    if (write_hdr) then
      write(unit_no, '(a)') 'frame,n_both,mask_mismatch,l1,l2,rel_l2,rmse,bias,linf,max_ix,max_iy,corr_r,bit_exact'
    end if
    write(unit_no, '(i0,a,i0,a,i0,6(a,es14.6),a,i0,a,i0,a,f10.6,a,a)') &
         frame_idx, ',', d%n_both, ',', d%mask_mismatch, &
         ',', d%l1, ',', d%l2, ',', d%rel_l2, ',', d%rmse, ',', d%bias, ',', d%linf, &
         ',', d%max_ix, ',', d%max_iy, ',', d%corr_r, ',', trim(merge('true ', 'false', d%bit_exact))
  end subroutine write_field_diff_csv_row

  !> Export a 3-panel side-by-side comparison PNG: [ A | B | (A - B) diverging ].
  subroutine write_diff_png(path, a, b, nx, ny, nodata, st, nodata_b)
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: a(nx, ny), b(nx, ny), nodata
    type(status_t), intent(out) :: st
    real(sp), intent(in), optional :: nodata_b
    type(palette_lut_t) :: lut_ab, lut_d
    integer, allocatable :: img(:, :, :)
    integer :: sc, gap, pad, pw, ph, img_w, img_h, i, j, sx, sy, px, py, k
    real(sp) :: nd_b
    real(dp) :: lo, hi, span, dmax, va, vb, v
    logical :: has_v

    nd_b = nodata
    if (present(nodata_b)) nd_b = nodata_b
    st = status_ok()
    call palette_init(lut_ab, THEME_THERMAL, st)
    if (status_is_ok(st)) call palette_init(lut_d, THEME_ANOMALY, st)
    if (.not. status_is_ok(st)) return

    lo = 0.0_dp; hi = 0.0_dp; dmax = 0.0_dp; has_v = .false.
    do j = 1, ny
      do i = 1, nx
        if (.not. scene_is_nodata(a(i, j), nodata)) then
          va = real(a(i, j), dp)
          if (.not. has_v) then; lo = va; hi = va; has_v = .true.; else
            if (va < lo) lo = va; if (va > hi) hi = va
          end if
        end if
        if (.not. scene_is_nodata(b(i, j), nd_b)) then
          vb = real(b(i, j), dp)
          if (.not. has_v) then; lo = vb; hi = vb; has_v = .true.; else
            if (vb < lo) lo = vb; if (vb > hi) hi = vb
          end if
        end if
        if ((.not. scene_is_nodata(a(i, j), nodata)) .and. (.not. scene_is_nodata(b(i, j), nd_b))) then
          dmax = max(dmax, abs(real(a(i, j), dp) - real(b(i, j), dp)))
        end if
      end do
    end do
    span = max(1.0e-12_dp, hi - lo)
    dmax = max(1.0e-12_dp, dmax)

    sc = max(1, min(3, 1200 / max(1, 3 * nx)))
    pad = 8; gap = 6
    pw = nx * sc; ph = ny * sc
    img_w = 2 * pad + 3 * pw + 2 * gap
    img_h = 2 * pad + ph
    allocate(img(3, img_w, img_h))
    img(1, :, :) = 10; img(2, :, :) = 12; img(3, :, :) = 18

    do j = 1, ny
      do i = 1, nx
        do sy = 1, sc
          py = pad + (ny - j) * sc + sy
          do sx = 1, sc
            ! Panel 1: A
            px = pad + (i - 1) * sc + sx
            if (scene_is_nodata(a(i, j), nodata)) then
              img(:, px, py) = [54, 58, 66]
            else
              v = max(0.0_dp, min(1.0_dp, (real(a(i, j), dp) - lo) / span))
              k = max(0, min(255, nint(v * 255.0_dp)))
              img(:, px, py) = lut_ab%rgb(:, k)
            end if
            ! Panel 2: B
            px = pad + pw + gap + (i - 1) * sc + sx
            if (scene_is_nodata(b(i, j), nd_b)) then
              img(:, px, py) = [54, 58, 66]
            else
              v = max(0.0_dp, min(1.0_dp, (real(b(i, j), dp) - lo) / span))
              k = max(0, min(255, nint(v * 255.0_dp)))
              img(:, px, py) = lut_ab%rgb(:, k)
            end if
            ! Panel 3: A - B (diverging anomaly)
            px = pad + 2 * (pw + gap) + (i - 1) * sc + sx
            if (scene_is_nodata(a(i, j), nodata) .or. scene_is_nodata(b(i, j), nd_b)) then
              img(:, px, py) = [54, 58, 66]
            else
              v = max(0.0_dp, min(1.0_dp, 0.5_dp + 0.5_dp * (real(a(i, j), dp) - real(b(i, j), dp)) / dmax))
              k = max(0, min(255, nint(v * 255.0_dp)))
              img(:, px, py) = lut_d%rgb(:, k)
            end if
          end do
        end do
      end do
    end do

    call write_rgb_png(path, img, img_w, img_h, st, description='swirltran 3-panel field diff [A | B | A-B]')
    deallocate(img)
  end subroutine write_diff_png

  !> Compute 2D isotropic radial power spectrum E(k) using pure-Fortran 5-smooth FFT.
  !> Optional use_hann applies a 2D separable Hann window to suppress non-periodic edge leakage.
  subroutine compute_radial_spectrum(field, nx, ny, nodata, e_k, n_bins, slope, st, use_hann)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: field(nx, ny), nodata
    real(dp), allocatable, intent(out) :: e_k(:)
    integer, intent(out) :: n_bins
    real(dp), intent(out) :: slope
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: use_hann
    real(dp), allocatable :: a_dp(:, :), p2d(:, :), wx(:), wy(:)
    integer :: i, j, nv, kx, ky, kb, k1, k2, cnt
    real(dp) :: mean_v, sx, sy, sxx, sxy, lk, le, denom, w_norm, w_ij
    real(dp), parameter :: TWO_PI = 6.28318530717958647692_dp
    logical :: do_hann

    st = status_ok()
    slope = 0.0_dp
    do_hann = .false.
    if (present(use_hann)) do_hann = use_hann
    n_bins = max(1, min(nx, ny) / 2)
    allocate(e_k(n_bins), a_dp(nx, ny), p2d(nx, ny))
    e_k = 0.0_dp

    mean_v = 0.0_dp; nv = 0
    do j = 1, ny
      do i = 1, nx
        if (.not. scene_is_nodata(field(i, j), nodata)) then
          mean_v = mean_v + real(field(i, j), dp)
          nv = nv + 1
        end if
      end do
    end do
    if (nv > 0) mean_v = mean_v / real(nv, dp)
    if (do_hann) then
      allocate(wx(nx), wy(ny))
      do i = 1, nx
        if (nx > 1) then
          wx(i) = 0.5_dp * (1.0_dp - cos(TWO_PI * real(i - 1, dp) / real(nx - 1, dp)))
        else
          wx(i) = 1.0_dp
        end if
      end do
      do j = 1, ny
        if (ny > 1) then
          wy(j) = 0.5_dp * (1.0_dp - cos(TWO_PI * real(j - 1, dp) / real(ny - 1, dp)))
        else
          wy(j) = 1.0_dp
        end if
      end do
      w_norm = 0.0_dp
      do j = 1, ny
        do i = 1, nx
          w_ij = wx(i) * wy(j)
          w_norm = w_norm + w_ij * w_ij
        end do
      end do
      w_norm = sqrt(real(nx * ny, dp) / max(1.0e-12_dp, w_norm))
      do j = 1, ny
        do i = 1, nx
          if (scene_is_nodata(field(i, j), nodata)) then
            a_dp(i, j) = 0.0_dp
          else
            a_dp(i, j) = (real(field(i, j), dp) - mean_v) * wx(i) * wy(j) * w_norm
          end if
        end do
      end do
      deallocate(wx, wy)
    else
      do j = 1, ny
        do i = 1, nx
          if (scene_is_nodata(field(i, j), nodata)) then
            a_dp(i, j) = 0.0_dp
          else
            a_dp(i, j) = real(field(i, j), dp) - mean_v
          end if
        end do
      end do
    end if

    call fft_rfft_2d_power(nx, ny, a_dp, p2d, st)
    if (.not. status_is_ok(st)) then; deallocate(a_dp, p2d); return; end if

    do j = 1, ny
      ky = merge(j - 1, j - 1 - ny, j - 1 <= ny / 2)
      do i = 1, nx
        kx = merge(i - 1, i - 1 - nx, i - 1 <= nx / 2)
        kb = nint(hypot(real(kx, dp), real(ky, dp)))
        if (kb >= 1 .and. kb <= n_bins) e_k(kb) = e_k(kb) + p2d(i, j)
      end do
    end do

    ! Estimate log-log spectral slope over inertial shell band [2 .. n_bins/2].
    k1 = min(2, n_bins); k2 = max(k1, n_bins / 2)
    sx = 0.0_dp; sy = 0.0_dp; sxx = 0.0_dp; sxy = 0.0_dp; cnt = 0
    do kb = k1, k2
      if (e_k(kb) > 1.0e-30_dp) then
        lk = log(real(kb, dp))
        le = log(e_k(kb))
        sx = sx + lk; sy = sy + le; sxx = sxx + lk * lk; sxy = sxy + lk * le
        cnt = cnt + 1
      end if
    end do
    if (cnt >= 2) then
      denom = real(cnt, dp) * sxx - sx * sx
      if (abs(denom) > 1.0e-18_dp) slope = (real(cnt, dp) * sxy - sx * sy) / denom
    end if
    deallocate(a_dp, p2d)
  end subroutine compute_radial_spectrum

  subroutine write_radial_spectrum(unit_no, label, e_k, n_bins, slope, as_csv, as_json)
    integer, intent(in) :: unit_no, n_bins
    character(len=*), intent(in) :: label
    real(dp), intent(in) :: e_k(n_bins), slope
    logical, intent(in) :: as_csv, as_json
    integer :: k

    if (as_json) then
      write(unit_no, '(a,a,a,i0,a,f8.3,a)', advance='no') &
           '{"label":"', json_escape_ascii(label), '","n_bins":', n_bins, ',"slope":', slope, ',"e_k":['
      do k = 1, n_bins
        write(unit_no, '(es13.5)', advance='no') e_k(k)
        if (k < n_bins) write(unit_no, '(a)', advance='no') ','
      end do
      write(unit_no, '(a)') ']}'
    else if (as_csv) then
      write(unit_no, '(a)') 'k,E_k'
      do k = 1, n_bins
        write(unit_no, '(i0,a,es14.6)') k, ',', e_k(k)
      end do
    else
      write(unit_no, '(a)') repeat('=', 72)
      write(unit_no, '(a,a,a,f7.3)') '2D RADIAL POWER SPECTRUM E(k): ', trim(label), &
           '   inertial_slope=', slope
      write(unit_no, '(a)') repeat('-', 72)
      do k = 1, min(n_bins, 24)
        write(unit_no, '(a,i4,a,es13.5)') '  k=', k, '   E(k)=', e_k(k)
      end do
      write(unit_no, '(a)') repeat('=', 72)
    end if
  end subroutine write_radial_spectrum

  !> Write a 1D spatial transect or temporal probe series in table, CSV, or JSON format.
  !> Optional nodata masks missing values to NaN/null; optional times adds UTC timestamps.
  subroutine write_slice_1d(unit_no, label, vals, n, as_csv, as_json, nodata, times)
    integer, intent(in) :: unit_no, n
    character(len=*), intent(in) :: label
    real(sp), intent(in) :: vals(n)
    logical, intent(in) :: as_csv, as_json
    real(sp), intent(in), optional :: nodata
    character(len=*), intent(in), optional :: times(:)
    integer :: k
    logical :: is_nd, has_t, has_nd

    has_nd = present(nodata)
    has_t = present(times)
    if (has_t) has_t = (size(times) >= n)

    if (as_json) then
      write(unit_no, '(a,a,a,i0,a)', advance='no') '{"label":"', json_escape_ascii(label), '","n":', n, ',"values":['
      do k = 1, n
        is_nd = .not. ieee_is_finite(vals(k))
        if ((.not. is_nd) .and. has_nd) is_nd = scene_is_nodata(vals(k), nodata)
        if (.not. is_nd) then
          write(unit_no, '(es14.6)', advance='no') vals(k)
        else
          write(unit_no, '(a)', advance='no') 'null'
        end if
        if (k < n) write(unit_no, '(a)', advance='no') ','
      end do
      if (has_t) then
        write(unit_no, '(a)', advance='no') '],"times":['
        do k = 1, n
          write(unit_no, '(a,a,a)', advance='no') '"', json_escape_ascii(times(k)), '"'
          if (k < n) write(unit_no, '(a)', advance='no') ','
        end do
      end if
      write(unit_no, '(a)') ']}'
    else if (as_csv) then
      if (has_t) then
        write(unit_no, '(a)') 'index,valid_utc,value'
      else
        write(unit_no, '(a)') 'index,value'
      end if
      do k = 1, n
        is_nd = .not. ieee_is_finite(vals(k))
        if ((.not. is_nd) .and. has_nd) is_nd = scene_is_nodata(vals(k), nodata)
        if (has_t) then
          if (is_nd) then
            write(unit_no, '(i0,a,a,a)') k, ',', trim(times(k)), ',NaN'
          else
            write(unit_no, '(i0,a,a,a,es14.6)') k, ',', trim(times(k)), ',', vals(k)
          end if
        else
          if (is_nd) then
            write(unit_no, '(i0,a)') k, ',NaN'
          else
            write(unit_no, '(i0,a,es14.6)') k, ',', vals(k)
          end if
        end if
      end do
    else
      write(unit_no, '(a,a,a,i0,a)') '1D SLICE ', trim(label), ' (n=', n, ')'
      do k = 1, n
        is_nd = .not. ieee_is_finite(vals(k))
        if ((.not. is_nd) .and. has_nd) is_nd = scene_is_nodata(vals(k), nodata)
        if (has_t) then
          if (is_nd) then
            write(unit_no, '(i5,2x,a24,2x,a)') k, trim(times(k)), 'NaN'
          else
            write(unit_no, '(i5,2x,a24,2x,es14.6)') k, trim(times(k)), vals(k)
          end if
        else
          if (is_nd) then
            write(unit_no, '(i5,2x,a)') k, 'NaN'
          else
            write(unit_no, '(i5,2x,es14.6)') k, vals(k)
          end if
        end if
      end do
    end if
  end subroutine write_slice_1d

  !> Write a multi-field temporal probe table (frame, valid_utc, f1, f2, ...).
  subroutine write_probe_table(unit_no, label, vals, nt, nf, fnames, nodata, times, as_csv, as_json)
    integer, intent(in) :: unit_no, nt, nf
    character(len=*), intent(in) :: label, fnames(nf), times(nt)
    real(sp), intent(in) :: vals(nf, nt), nodata
    logical, intent(in) :: as_csv, as_json
    integer :: t, f
    logical :: is_nd

    if (as_json) then
      write(unit_no, '(a,a,a,i0,a,i0,a)', advance='no') &
           '{"label":"', json_escape_ascii(label), '","nt":', nt, ',"nfields":', nf, ',"fields":['
      do f = 1, nf
        write(unit_no, '(a,a,a)', advance='no') '"', json_escape_ascii(fnames(f)), '"'
        if (f < nf) write(unit_no, '(a)', advance='no') ','
      end do
      write(unit_no, '(a)', advance='no') '],"rows":['
      do t = 1, nt
        write(unit_no, '(a,i0,a,a,a)', advance='no') '{"frame":', t, ',"valid_utc":"', &
             json_escape_ascii(times(t)), '","values":['
        do f = 1, nf
          is_nd = scene_is_nodata(vals(f, t), nodata)
          if (is_nd) then
            write(unit_no, '(a)', advance='no') 'null'
          else
            write(unit_no, '(es14.6)', advance='no') vals(f, t)
          end if
          if (f < nf) write(unit_no, '(a)', advance='no') ','
        end do
        write(unit_no, '(a)', advance='no') ']}'
        if (t < nt) write(unit_no, '(a)', advance='no') ','
      end do
      write(unit_no, '(a)') ']}'
    else if (as_csv) then
      write(unit_no, '(a)', advance='no') 'frame,valid_utc'
      do f = 1, nf
        write(unit_no, '(a,a)', advance='no') ',', trim(fnames(f))
      end do
      write(unit_no, '(a)') ''
      do t = 1, nt
        write(unit_no, '(i0,a,a)', advance='no') t, ',', trim(times(t))
        do f = 1, nf
          if (scene_is_nodata(vals(f, t), nodata)) then
            write(unit_no, '(a)', advance='no') ',NaN'
          else
            write(unit_no, '(a,es14.6)', advance='no') ',', vals(f, t)
          end if
        end do
        write(unit_no, '(a)') ''
      end do
    else
      write(unit_no, '(a,a,a,i0,a,i0,a)') 'MULTI-FIELD PROBE ', trim(label), ' (nt=', nt, ', fields=', nf, ')'
      do t = 1, nt
        write(unit_no, '(i4,1x,a20)', advance='no') t, trim(times(t))
        do f = 1, nf
          if (scene_is_nodata(vals(f, t), nodata)) then
            write(unit_no, '(2x,a,a)', advance='no') trim(fnames(f)), '=NaN'
          else
            write(unit_no, '(2x,a,a,es12.4)', advance='no') trim(fnames(f)), '=', vals(f, t)
          end if
        end do
        write(unit_no, '(a)') ''
      end do
    end if
  end subroutine write_probe_table

  !> Write a space-time Hovmoller matrix hov(n_space, nt) in table, CSV, or JSON format.
  subroutine write_hovmoller(unit_no, label, hov, ns, nt, nodata, times, as_csv, as_json)
    integer, intent(in) :: unit_no, ns, nt
    character(len=*), intent(in) :: label, times(nt)
    real(sp), intent(in) :: hov(ns, nt), nodata
    logical, intent(in) :: as_csv, as_json
    integer :: t, s

    if (as_json) then
      write(unit_no, '(a,a,a,i0,a,i0,a)', advance='no') &
           '{"label":"', json_escape_ascii(label), '","n_space":', ns, ',"nt":', nt, ',"frames":['
      do t = 1, nt
        write(unit_no, '(a,i0,a,a,a)', advance='no') '{"frame":', t, ',"valid_utc":"', &
             json_escape_ascii(times(t)), '","values":['
        do s = 1, ns
          if (scene_is_nodata(hov(s, t), nodata)) then
            write(unit_no, '(a)', advance='no') 'null'
          else
            write(unit_no, '(es14.6)', advance='no') hov(s, t)
          end if
          if (s < ns) write(unit_no, '(a)', advance='no') ','
        end do
        write(unit_no, '(a)', advance='no') ']}'
        if (t < nt) write(unit_no, '(a)', advance='no') ','
      end do
      write(unit_no, '(a)') ']}'
    else if (as_csv) then
      write(unit_no, '(a)', advance='no') 'frame,valid_utc'
      do s = 1, ns
        write(unit_no, '(a,i0)', advance='no') ',s', s
      end do
      write(unit_no, '(a)') ''
      do t = 1, nt
        write(unit_no, '(i0,a,a)', advance='no') t, ',', trim(times(t))
        do s = 1, ns
          if (scene_is_nodata(hov(s, t), nodata)) then
            write(unit_no, '(a)', advance='no') ',NaN'
          else
            write(unit_no, '(a,es14.6)', advance='no') ',', hov(s, t)
          end if
        end do
        write(unit_no, '(a)') ''
      end do
    else
      write(unit_no, '(a,a,a,i0,a,i0,a)') 'HOVMOLLER ', trim(label), ' (space=', ns, ', frames=', nt, ')'
      do t = 1, nt
        write(unit_no, '(i4,1x,a20,2x)', advance='no') t, trim(times(t))
        do s = 1, min(ns, 8)
          if (scene_is_nodata(hov(s, t), nodata)) then
            write(unit_no, '(a12)', advance='no') '         NaN'
          else
            write(unit_no, '(es12.4)', advance='no') hov(s, t)
          end if
        end do
        if (ns > 8) write(unit_no, '(a,i0,a)', advance='no') ' ... (+', ns - 8, ')'
        write(unit_no, '(a)') ''
      end do
    end if
  end subroutine write_hovmoller

  !> Render a space-time Hovmoller matrix hov(n_space, nt) to a crisp RGB PNG heatmap.
  subroutine write_hovmoller_png(path, hov, ns, nt, nodata, st)
    character(len=*), intent(in) :: path
    integer, intent(in) :: ns, nt
    real(sp), intent(in) :: hov(ns, nt), nodata
    type(status_t), intent(out) :: st
    type(palette_lut_t) :: lut
    integer, allocatable :: img(:, :, :)
    integer :: sx_sc, sy_sc, pad, img_w, img_h, s, t, ox, oy, px, py, k
    real(dp) :: lo, hi, span, v
    logical :: has_v

    st = status_ok()
    call palette_init(lut, THEME_THERMAL, st)
    if (.not. status_is_ok(st)) return

    lo = 0.0_dp; hi = 1.0_dp; has_v = .false.
    do t = 1, nt
      do s = 1, ns
        if (.not. scene_is_nodata(hov(s, t), nodata)) then
          v = real(hov(s, t), dp)
          if (.not. has_v) then
            lo = v; hi = v; has_v = .true.
          else
            if (v < lo) lo = v
            if (v > hi) hi = v
          end if
        end if
      end do
    end do
    span = max(1.0e-12_dp, hi - lo)

    sx_sc = max(1, min(8, 720 / max(1, ns)))
    sy_sc = max(1, min(12, 420 / max(1, nt)))
    pad = 8
    img_w = 2 * pad + ns * sx_sc
    img_h = 2 * pad + nt * sy_sc
    allocate(img(3, img_w, img_h))
    img(1, :, :) = 10; img(2, :, :) = 12; img(3, :, :) = 18

    do t = 1, nt
      do s = 1, ns
        do oy = 1, sy_sc
          py = pad + (t - 1) * sy_sc + oy
          do ox = 1, sx_sc
            px = pad + (s - 1) * sx_sc + ox
            if (scene_is_nodata(hov(s, t), nodata)) then
              img(:, px, py) = [54, 58, 66]
            else
              v = max(0.0_dp, min(1.0_dp, (real(hov(s, t), dp) - lo) / span))
              k = max(0, min(255, nint(v * 255.0_dp)))
              img(:, px, py) = lut%rgb(:, k)
            end if
          end do
        end do
      end do
    end do

    call write_rgb_png(path, img, img_w, img_h, st, description='swirltran Hovmoller space-time diagram')
    deallocate(img)
  end subroutine write_hovmoller_png

end module swirltran_analysis
