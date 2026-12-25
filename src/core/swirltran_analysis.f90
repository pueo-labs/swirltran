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
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_reduce, only: bit_checksum_sp
  use swirltran_palette, only: THEME_THERMAL, THEME_ANOMALY, palette_lut_t, palette_init
  use swirltran_png, only: write_rgb_png
  use swirltran_scene, only: scene_pack_t, SWIRLTRAN_VERSION
  use swirltran_scene_display, only: scene_prov_t, scene_is_nodata
  use swirltran_fft, only: fft_c2c_2d, fft_rfft_2d_power
  implicit none
  private

  public :: DATA_CONTRACT_SCHEMA
  public :: CMP_COMPARABLE, CMP_INDEX_SPACE_ONLY, CMP_INCOMPATIBLE, CMP_INDEX_SPACE_OVERRIDE
  public :: DERIVE_NONE, DERIVE_GRAD, DERIVE_LAPLACIAN, DERIVE_ANOMALY, &
            DERIVE_SPEED, DERIVE_VORTICITY, DERIVE_DIVERGENCE, DERIVE_KE, NUM_DERIVE_MODES
  public :: FIND_MAX_HITS
  public :: field_stats_t, field_diff_t, data_input_meta_t, data_compare_eval_t
  public :: helmholtz_2d_t, pod_result_t, find_query_t, find_hit_t, find_result_t
  public :: compute_field_stats, write_field_stats, write_field_stats_csv_row
  public :: compute_field_diff, write_field_diff, write_field_diff_csv_row, write_diff_png
  public :: compute_radial_spectrum, write_radial_spectrum
  public :: compute_helmholtz_2d, write_helmholtz_2d
  public :: compute_snapshot_pod, pod_destroy, write_pod_result, write_pod_mode_png
  public :: derive_kind_from_name, derive_kind_label, derive_kind_units, compute_derived_field
  public :: compute_field_find, write_find_results, compute_robust_bounds, format_scope_line
  public :: write_slice_1d, write_probe_table, write_hovmoller, write_hovmoller_png
  public :: is_iso_utc_timestamp, build_input_meta, evaluate_compare_contract
  public :: write_input_meta_json, write_stats_contract_json, write_diff_contract_json
  public :: json_escape_ascii

  character(len=*), parameter :: DATA_CONTRACT_SCHEMA = 'swirltran.data.v1'
  integer, parameter :: CMP_COMPARABLE           = 1
  integer, parameter :: CMP_INDEX_SPACE_ONLY     = 2
  integer, parameter :: CMP_INCOMPATIBLE         = 3
  integer, parameter :: CMP_INDEX_SPACE_OVERRIDE = 4

  integer, parameter :: DERIVE_NONE       = 0
  integer, parameter :: DERIVE_GRAD       = 1
  integer, parameter :: DERIVE_LAPLACIAN  = 2
  integer, parameter :: DERIVE_ANOMALY    = 3
  integer, parameter :: DERIVE_SPEED      = 4
  integer, parameter :: DERIVE_VORTICITY  = 5
  integer, parameter :: DERIVE_DIVERGENCE = 6
  integer, parameter :: DERIVE_KE         = 7
  integer, parameter :: NUM_DERIVE_MODES  = 8
  integer, parameter :: FIND_MAX_HITS     = 100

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

  !> Explicit, provenance-honest metadata snapshot for one selected field/frame input.
  type :: data_input_meta_t
    character(len=256) :: path = ''
    character(len=16)  :: fmt_kind = 'unknown'
    character(len=64)  :: var_sel = ''
    integer :: field_idx = 1
    integer :: frame_idx = 1
    integer :: level_idx = 1
    integer :: nx = 0
    integer :: ny = 0
    integer :: nt = 0
    integer :: nfields = 0
    character(len=32)  :: field_name = ''
    character(len=16)  :: units = ''
    logical :: has_units = .false.
    character(len=16)  :: prov_kind = 'unknown'
    character(len=16)  :: raw_scene_kind = ''
    logical :: has_provenance = .false.
    character(len=64)  :: sha256 = ''
    character(len=8)   :: checksum = '00000000'
    logical :: has_bbox = .false.
    real(dp) :: lon_min = 0.0_dp
    real(dp) :: lon_max = 0.0_dp
    real(dp) :: lat_min = 0.0_dp
    real(dp) :: lat_max = 0.0_dp
    logical :: has_grid_spacing = .false.
    real(dp) :: dx_m = 0.0_dp
    real(dp) :: dy_m = 0.0_dp
    character(len=64)  :: crs_desc = ''
    logical :: has_valid_utc = .false.
    character(len=32)  :: valid_utc = ''
    integer :: n_valid = 0
    integer :: n_nodata = 0
  end type data_input_meta_t

  !> Result of checking scientific comparability between two selected inputs.
  type :: data_compare_eval_t
    integer :: status = CMP_COMPARABLE
    character(len=24)  :: comparability = 'comparable'
    character(len=128) :: caveat = ''
    logical :: shape_mismatch = .false.
    logical :: units_mismatch = .false.
    logical :: bbox_mismatch = .false.
    logical :: crs_mismatch = .false.
    logical :: spacing_mismatch = .false.
    logical :: time_mismatch = .false.
    logical :: units_unknown = .false.
    logical :: coords_unknown = .false.
    logical :: time_unknown = .false.
    logical :: prov_unknown = .false.
    integer :: n_mismatches = 0
    integer :: n_unknown = 0
    character(len=128) :: provenance_note = ''
  end type data_compare_eval_t

  !> Result of spectral 2D Helmholtz-Hodge velocity decomposition u = u_rot + u_div + u_mean.
  type :: helmholtz_2d_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: n_bins = 0
    real(dp) :: ke_total = 0.0_dp
    real(dp) :: ke_mean = 0.0_dp
    real(dp) :: ke_rot = 0.0_dp
    real(dp) :: ke_div = 0.0_dp
    real(dp) :: rot_frac = 0.0_dp
    real(dp) :: div_frac = 0.0_dp
    real(dp) :: ortho_err = 0.0_dp
    real(dp), allocatable :: e_rot(:)
    real(dp), allocatable :: e_div(:)
  end type helmholtz_2d_t

  !> Result of Sirovich (1987) snapshot POD / EOF decomposition (pure-Fortran Jacobi eigensolver).
  type :: pod_result_t
    integer :: nx = 0
    integer :: ny = 0
    integer :: nt = 0
    integer :: n_modes = 0
    real(dp) :: total_var = 0.0_dp
    real(dp), allocatable :: evals(:)        ! (nt) sorted descending
    real(dp), allocatable :: energy_frac(:)  ! (nt)
    real(dp), allocatable :: cum_frac(:)     ! (nt)
    real(dp), allocatable :: modes(:, :, :)  ! (nx, ny, n_modes) orthonormal spatial EOFs
    real(dp), allocatable :: pcs(:, :)       ! (nt, n_modes) temporal principal components
  end type pod_result_t

  type :: find_query_t
    logical :: has_gt = .false.
    real(dp) :: gt_val = 0.0_dp
    logical :: has_lt = .false.
    real(dp) :: lt_val = 0.0_dp
    logical :: has_between = .false.
    real(dp) :: lo_val = 0.0_dp
    real(dp) :: hi_val = 0.0_dp
    integer :: top_k = 10
    logical :: find_bottom = .false.
    logical :: has_bbox = .false.
    real(dp) :: lat_min = -90.0_dp
    real(dp) :: lat_max =  90.0_dp
    real(dp) :: lon_min = -180.0_dp
    real(dp) :: lon_max =  180.0_dp
    logical :: all_frames = .false.
    integer :: derive_kind = DERIVE_NONE
  end type find_query_t

  type :: find_hit_t
    integer :: frame = 1
    integer :: ix = 1
    integer :: iy = 1
    logical :: has_latlon = .false.
    real(dp) :: lat = 0.0_dp
    real(dp) :: lon = 0.0_dp
    real(dp) :: val = 0.0_dp
    character(len=32) :: valid_utc = ''
  end type find_hit_t

  type :: find_result_t
    integer :: n_scanned = 0
    integer :: n_valid = 0
    integer :: n_matched = 0
    integer :: n_hits = 0
    real(dp) :: vmin = 0.0_dp
    real(dp) :: vmax = 0.0_dp
    type(find_hit_t) :: hits(FIND_MAX_HITS) = find_hit_t()
  end type find_result_t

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

  pure logical function is_digit_char(c) result(ok)
    character(len=1), intent(in) :: c
    ok = (iachar(c) >= iachar('0') .and. iachar(c) <= iachar('9'))
  end function is_digit_char

  pure function lower_ascii_str(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: i, ic
    out = s
    do i = 1, len(s)
      ic = iachar(s(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) out(i:i) = achar(ic + 32)
    end do
  end function lower_ascii_str

  !> True only for real ISO-8601 UTC timestamps (YYYY-MM-DD[T ]HH:MM...), never placeholders.
  pure logical function is_iso_utc_timestamp(s) result(ok)
    character(len=*), intent(in) :: s
    character(len=32) :: t
    integer :: n

    ok = .false.
    t = adjustl(s)
    n = len_trim(t)
    if (n < 16) return
    if (.not. (is_digit_char(t(1:1)) .and. is_digit_char(t(2:2)) .and. &
               is_digit_char(t(3:3)) .and. is_digit_char(t(4:4)))) return
    if (t(5:5) /= '-' .or. t(8:8) /= '-') return
    if (.not. (is_digit_char(t(6:6)) .and. is_digit_char(t(7:7)) .and. &
               is_digit_char(t(9:9)) .and. is_digit_char(t(10:10)))) return
    if (t(11:11) /= 'T' .and. t(11:11) /= 't' .and. t(11:11) /= ' ') return
    if (.not. (is_digit_char(t(12:12)) .and. is_digit_char(t(13:13)) .and. &
               t(14:14) == ':' .and. is_digit_char(t(15:15)) .and. is_digit_char(t(16:16)))) return
    ok = .true.
  end function is_iso_utc_timestamp

  !> Build an honest, non-inferential metadata snapshot for one selected field/frame.
  pure subroutine build_input_meta(path, fmt_kind, var_sel, field_idx, frame_idx, level_idx, sc, prov, meta)
    character(len=*), intent(in) :: path, fmt_kind, var_sel
    integer, intent(in) :: field_idx, frame_idx, level_idx
    type(scene_pack_t), intent(in) :: sc
    type(scene_prov_t), intent(in) :: prov
    type(data_input_meta_t), intent(out) :: meta
    character(len=16) :: fkind_l, skind_l, u_raw, u_low
    integer :: i, j, nv, nn

    meta = data_input_meta_t()
    meta%path = trim(path)
    fkind_l = lower_ascii_str(adjustl(fmt_kind))
    meta%fmt_kind = trim(fkind_l)
    meta%var_sel = trim(var_sel)
    meta%field_idx = field_idx
    meta%frame_idx = frame_idx
    meta%level_idx = level_idx
    meta%nx = sc%nx; meta%ny = sc%ny; meta%nt = sc%nt; meta%nfields = sc%nfields
    meta%raw_scene_kind = trim(sc%scene_kind)
    meta%has_provenance = prov%loaded
    meta%sha256 = trim(prov%archive_sha256)

    if (field_idx >= 1 .and. field_idx <= sc%nfields) then
      meta%field_name = trim(sc%field_names(field_idx))
      u_raw = adjustl(sc%field_units(field_idx))
      u_low = lower_ascii_str(u_raw)
      if (trim(fkind_l) == 'swrlpk01') then
        if (len_trim(u_raw) > 0 .and. trim(u_low) /= 'unknown' .and. &
            trim(u_low) /= 'none' .and. trim(u_low) /= 'n/a' .and. trim(u_low) /= '?') then
          meta%units = trim(u_raw)
          meta%has_units = .true.
        end if
      else if (trim(fkind_l) == 'netcdf3' .or. trim(fkind_l) == 'grib2') then
        if (len_trim(u_raw) > 0 .and. trim(u_raw) /= '1' .and. trim(u_low) /= 'unknown' .and. &
            trim(u_low) /= 'none' .and. trim(u_low) /= 'n/a' .and. trim(u_low) /= '?') then
          meta%units = trim(u_raw)
          meta%has_units = .true.
        end if
      else
        ! CSV, NPY, VTK, raw binary, and ESRI ASCII headers carry no verified physical units.
        meta%units = ''
        meta%has_units = .false.
      end if
    end if

    ! Provenance kind: never inferred from filenames; asserted only by SWRLPK01 manifests
    ! or explicit WMO GRIB2 Section 1 Code Table 1.4 (Type of Processed Data, octet 21).
    skind_l = lower_ascii_str(adjustl(sc%scene_kind))
    if (trim(fkind_l) == 'swrlpk01' .or. trim(fkind_l) == 'grib2') then
      select case (trim(skind_l))
      case ('observed', 'archive')
        meta%prov_kind = 'observed'
      case ('model', 'modeled')
        meta%prov_kind = 'modeled'
      case ('truth', 'synthetic')
        meta%prov_kind = 'synthetic'
      case default
        meta%prov_kind = 'unknown'
      end select
    else
      meta%prov_kind = 'unknown'
    end if

    ! Coordinates: bbox from provenance/NetCDF/ASC or explicit SWRLPK01 grid spacing.
    if (prov%has_bbox) then
      meta%has_bbox = .true.
      meta%lon_min = prov%lon_min; meta%lon_max = prov%lon_max
      meta%lat_min = prov%lat_min; meta%lat_max = prov%lat_max
      meta%crs_desc = trim(sc%crs_desc)
    end if
    if (trim(fkind_l) == 'swrlpk01' .and. sc%dx_m > 0.0_dp .and. sc%dy_m > 0.0_dp) then
      meta%has_grid_spacing = .true.
      meta%dx_m = sc%dx_m
      meta%dy_m = sc%dy_m
      meta%crs_desc = trim(sc%crs_desc)
    end if

    ! Valid UTC timestamp: accept only real ISO-8601 UTC strings, never synthetic frame tags.
    if (prov%loaded .and. frame_idx >= 1 .and. frame_idx <= min(prov%n_times, size(prov%valid_utc))) then
      if (is_iso_utc_timestamp(prov%valid_utc(frame_idx))) then
        meta%has_valid_utc = .true.
        meta%valid_utc = trim(adjustl(prov%valid_utc(frame_idx)))
      end if
    end if

    ! Selected-slice checksum and missing-data coverage.
    if (allocated(sc%data) .and. field_idx >= 1 .and. field_idx <= sc%nfields .and. &
        frame_idx >= 1 .and. frame_idx <= sc%nt) then
      write(meta%checksum, '(z8.8)') bit_checksum_sp(sc%data(:, :, field_idx, frame_idx))
      nv = 0; nn = 0
      do j = 1, sc%ny
        do i = 1, sc%nx
          if (scene_is_nodata(sc%data(i, j, field_idx, frame_idx), sc%nodata_value)) then
            nn = nn + 1
          else
            nv = nv + 1
          end if
        end do
      end do
      meta%n_valid = nv; meta%n_nodata = nn
    end if
  end subroutine build_input_meta

  !> Deterministically evaluate scientific comparability between two selected inputs.
  !> Disagreements in known metadata refuse scientific pass; missing metadata marks
  !> index-space-only without pretending to be a scientific pass or a disagreement.
  pure subroutine evaluate_compare_contract(ma, mb, allow_index_space, ev)
    type(data_input_meta_t), intent(in) :: ma, mb
    logical, intent(in) :: allow_index_space
    type(data_compare_eval_t), intent(out) :: ev
    real(dp) :: dbbox, tol_dx, tol_dy

    ev = data_compare_eval_t()

    if (ma%nx /= mb%nx .or. ma%ny /= mb%ny) then
      ev%shape_mismatch = .true.
      ev%n_mismatches = ev%n_mismatches + 1
    end if

    if (ma%has_units .and. mb%has_units) then
      if (trim(ma%units) /= trim(mb%units)) then
        ev%units_mismatch = .true.
        ev%n_mismatches = ev%n_mismatches + 1
      end if
    else
      ev%units_unknown = .true.
      ev%n_unknown = ev%n_unknown + 1
    end if

    if (ma%has_bbox .and. mb%has_bbox) then
      dbbox = max(abs(ma%lon_min - mb%lon_min), abs(ma%lon_max - mb%lon_max), &
                  abs(ma%lat_min - mb%lat_min), abs(ma%lat_max - mb%lat_max))
      if (dbbox > 1.0e-4_dp) then
        ev%bbox_mismatch = .true.
        ev%n_mismatches = ev%n_mismatches + 1
      end if
    else if (ma%has_grid_spacing .and. mb%has_grid_spacing .and. &
             (.not. ma%has_bbox) .and. (.not. mb%has_bbox)) then
      if (len_trim(ma%crs_desc) > 0 .and. len_trim(mb%crs_desc) > 0 .and. &
          trim(ma%crs_desc) /= trim(mb%crs_desc)) then
        ev%crs_mismatch = .true.
        ev%n_mismatches = ev%n_mismatches + 1
      end if
      tol_dx = 1.0e-5_dp * max(1.0_dp, abs(ma%dx_m), abs(mb%dx_m))
      tol_dy = 1.0e-5_dp * max(1.0_dp, abs(ma%dy_m), abs(mb%dy_m))
      if (abs(ma%dx_m - mb%dx_m) > tol_dx .or. abs(ma%dy_m - mb%dy_m) > tol_dy) then
        ev%spacing_mismatch = .true.
        ev%n_mismatches = ev%n_mismatches + 1
      end if
    else
      ev%coords_unknown = .true.
      ev%n_unknown = ev%n_unknown + 1
    end if

    if (ma%has_valid_utc .and. mb%has_valid_utc) then
      if (trim(ma%valid_utc) /= trim(mb%valid_utc)) then
        ev%time_mismatch = .true.
        ev%n_mismatches = ev%n_mismatches + 1
      end if
    else
      ev%time_unknown = .true.
      ev%n_unknown = ev%n_unknown + 1
    end if

    if (trim(ma%prov_kind) == 'unknown' .or. trim(mb%prov_kind) == 'unknown') then
      ev%prov_unknown = .true.
      ev%n_unknown = ev%n_unknown + 1
      ev%provenance_note = 'provenance unknown for at least one input (' // &
           trim(ma%prov_kind) // ' vs ' // trim(mb%prov_kind) // ')'
    else if (trim(ma%prov_kind) == trim(mb%prov_kind)) then
      ev%provenance_note = 'both inputs ' // trim(ma%prov_kind)
    else
      ev%provenance_note = 'comparing ' // trim(ma%prov_kind) // ' against ' // trim(mb%prov_kind)
    end if

    if (ev%shape_mismatch) then
      ev%status = CMP_INCOMPATIBLE
      ev%comparability = 'incompatible'
      ev%caveat = 'grid shapes disagree; array comparison cannot proceed'
    else if (ev%n_mismatches > 0) then
      if (allow_index_space) then
        ev%status = CMP_INDEX_SPACE_OVERRIDE
        ev%comparability = 'index_space_override'
        ev%caveat = 'index-space comparison only; known metadata disagrees (--index-space override)'
      else
        ev%status = CMP_INCOMPATIBLE
        ev%comparability = 'incompatible'
        ev%caveat = 'known metadata disagrees; scientific comparison refused'
      end if
    else if (ev%n_unknown > 0) then
      ev%status = CMP_INDEX_SPACE_ONLY
      ev%comparability = 'index_space_only'
      ev%caveat = 'index-space comparison only'
    else
      ev%status = CMP_COMPARABLE
      ev%comparability = 'comparable'
      ev%caveat = ''
    end if
  end subroutine evaluate_compare_contract

  pure real(dp) function safe_json_dp(v) result(out)
    real(dp), intent(in) :: v
    if (ieee_is_finite(v)) then
      out = v
    else
      out = 0.0_dp
    end if
  end function safe_json_dp

  pure function json_bool(b) result(out)
    logical, intent(in) :: b
    character(len=:), allocatable :: out
    if (b) then
      out = 'true'
    else
      out = 'false'
    end if
  end function json_bool

  !> Write a JSON object fragment describing one selected input (no trailing newline).
  subroutine write_input_meta_json(unit_no, m)
    integer, intent(in) :: unit_no
    type(data_input_meta_t), intent(in) :: m
    real(dp) :: cov_frac
    integer :: ntot

    ntot = max(1, m%n_valid + m%n_nodata)
    cov_frac = real(m%n_valid, dp) / real(ntot, dp)
    write(unit_no, '(a,a,a,a,a)', advance='no') &
         '{"path":"', json_escape_ascii(m%path), '","format":"', json_escape_ascii(m%fmt_kind), '",'
    write(unit_no, '(a,a,a,i0,a,i0,a,i0,a)', advance='no') &
         '"selection":{"var":"', json_escape_ascii(m%var_sel), '","field":', m%field_idx, &
         ',"frame":', m%frame_idx, ',"level":', m%level_idx, '},'
    write(unit_no, '(a,i0,a,i0,a,i0,a,i0,a)', advance='no') &
         '"shape":{"nx":', m%nx, ',"ny":', m%ny, ',"nt":', m%nt, ',"nfields":', m%nfields, '},'
    write(unit_no, '(a,a,a)', advance='no') '"field_name":"', json_escape_ascii(m%field_name), '","units":'
    if (m%has_units) then
      write(unit_no, '(a,a,a)', advance='no') '"', json_escape_ascii(m%units), '"'
    else
      write(unit_no, '(a)', advance='no') 'null'
    end if
    write(unit_no, '(a,a,a,a,a,a,a,a,a)', advance='no') &
         ',"has_units":', json_bool(m%has_units), ',"provenance_kind":"', json_escape_ascii(m%prov_kind), &
         '","has_provenance":', json_bool(m%has_provenance), ',"sha256":"', json_escape_ascii(m%sha256), '",'
    write(unit_no, '(a,a,a,i0,a,i0,a,f8.6,a)', advance='no') &
         '"checksum":"0x', m%checksum, '","coverage":{"n_valid":', m%n_valid, &
         ',"n_nodata":', m%n_nodata, ',"valid_fraction":', cov_frac, '},'
    if (m%has_bbox) then
      write(unit_no, '(a,f10.4,a,f10.4,a,f10.4,a,f10.4,a,a,a)', advance='no') &
           '"coordinates":{"has_bbox":true,"lon_min":', safe_json_dp(m%lon_min), &
           ',"lon_max":', safe_json_dp(m%lon_max), ',"lat_min":', safe_json_dp(m%lat_min), &
           ',"lat_max":', safe_json_dp(m%lat_max), ',"crs":"', json_escape_ascii(m%crs_desc), '"},'
    else if (m%has_grid_spacing) then
      write(unit_no, '(a,es14.6,a,es14.6,a,a,a)', advance='no') &
           '"coordinates":{"has_bbox":false,"has_grid_spacing":true,"dx_m":', safe_json_dp(m%dx_m), &
           ',"dy_m":', safe_json_dp(m%dy_m), ',"crs":"', json_escape_ascii(m%crs_desc), '"},'
    else
      write(unit_no, '(a)', advance='no') '"coordinates":{"has_bbox":false,"has_grid_spacing":false},'
    end if
    write(unit_no, '(a,a,a)', advance='no') '"has_valid_utc":', json_bool(m%has_valid_utc), ',"valid_utc":'
    if (m%has_valid_utc) then
      write(unit_no, '(a,a,a)', advance='no') '"', json_escape_ascii(m%valid_utc), '"}'
    else
      write(unit_no, '(a)', advance='no') 'null}'
    end if
  end subroutine write_input_meta_json

  !> Write one versioned swirltran.data.v1 JSON or JSONL record for stats --contract v1.
  subroutine write_stats_contract_json(unit_no, m, s, framing)
    integer, intent(in) :: unit_no
    type(data_input_meta_t), intent(in) :: m
    type(field_stats_t), intent(in) :: s
    character(len=*), intent(in) :: framing

    write(unit_no, '(a,a,a,a,a,a,a)', advance='no') &
         '{"schema":"', DATA_CONTRACT_SCHEMA, '","swirltran_version":"', SWIRLTRAN_VERSION, &
         '","command":"stats","framing":"', json_escape_ascii(framing), '","input":'
    call write_input_meta_json(unit_no, m)
    write(unit_no, '(a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a)') &
         ',"stats":{"min":', safe_json_dp(s%vmin), ',"p05":', safe_json_dp(s%p05), &
         ',"p50":', safe_json_dp(s%p50), ',"mean":', safe_json_dp(s%mean), &
         ',"std":', safe_json_dp(s%std), ',"p95":', safe_json_dp(s%p95), &
         ',"p99":', safe_json_dp(s%p99), ',"max":', safe_json_dp(s%vmax), &
         ',"rms":', safe_json_dp(s%rms), ',"skew":', safe_json_dp(s%skewness), '}}'
  end subroutine write_stats_contract_json

  subroutine write_string_flag_item(unit_no, active, label, first_item)
    integer, intent(in) :: unit_no
    logical, intent(in) :: active
    character(len=*), intent(in) :: label
    logical, intent(inout) :: first_item
    if (.not. active) return
    if (.not. first_item) write(unit_no, '(a)', advance='no') ','
    write(unit_no, '(a,a,a)', advance='no') '"', json_escape_ascii(label), '"'
    first_item = .false.
  end subroutine write_string_flag_item

  !> Write one versioned swirltran.data.v1 JSON or JSONL receipt for diff --contract v1.
  subroutine write_diff_contract_json(unit_no, ma, mb, ev, df, framing, compute_ok, &
       has_tol, tol_val, num_pass, sci_pass, outcome, art_req, art_path, art_prod, art_err, next_action)
    integer, intent(in) :: unit_no
    type(data_input_meta_t), intent(in) :: ma, mb
    type(data_compare_eval_t), intent(in) :: ev
    type(field_diff_t), intent(in) :: df
    character(len=*), intent(in) :: framing, outcome, art_path, art_err, next_action
    logical, intent(in) :: compute_ok, has_tol, num_pass, sci_pass, art_req, art_prod
    real(dp), intent(in) :: tol_val
    logical :: first_it

    write(unit_no, '(a,a,a,a,a,a,a,a,a)', advance='no') &
         '{"schema":"', DATA_CONTRACT_SCHEMA, '","swirltran_version":"', SWIRLTRAN_VERSION, &
         '","command":"diff","framing":"', json_escape_ascii(framing), &
         '","outcome":"', json_escape_ascii(outcome), '",'
    write(unit_no, '(a,a,a,a,a,a,a,a,a,a,a)', advance='no') &
         '"comparability":"', json_escape_ascii(ev%comparability), '","caveat":"', &
         json_escape_ascii(ev%caveat), '","provenance_note":"', json_escape_ascii(ev%provenance_note), &
         '","compute_ok":', json_bool(compute_ok), ',"numerical_pass":', &
         json_bool(num_pass), ',"scientific_pass":'
    write(unit_no, '(a)', advance='no') json_bool(sci_pass)

    write(unit_no, '(a)', advance='no') ',"mismatches":['
    first_it = .true.
    call write_string_flag_item(unit_no, ev%shape_mismatch, 'grid_shape_mismatch', first_it)
    call write_string_flag_item(unit_no, ev%units_mismatch, 'units_mismatch', first_it)
    call write_string_flag_item(unit_no, ev%bbox_mismatch, 'bbox_mismatch', first_it)
    call write_string_flag_item(unit_no, ev%crs_mismatch, 'crs_mismatch', first_it)
    call write_string_flag_item(unit_no, ev%spacing_mismatch, 'grid_spacing_mismatch', first_it)
    call write_string_flag_item(unit_no, ev%time_mismatch, 'valid_time_mismatch', first_it)

    write(unit_no, '(a)', advance='no') '],"unknown_axes":['
    first_it = .true.
    call write_string_flag_item(unit_no, ev%units_unknown, 'units', first_it)
    call write_string_flag_item(unit_no, ev%coords_unknown, 'coordinates', first_it)
    call write_string_flag_item(unit_no, ev%time_unknown, 'valid_time', first_it)
    call write_string_flag_item(unit_no, ev%prov_unknown, 'provenance', first_it)

    write(unit_no, '(a)', advance='no') '],"input_a":'
    call write_input_meta_json(unit_no, ma)
    write(unit_no, '(a)', advance='no') ',"input_b":'
    call write_input_meta_json(unit_no, mb)

    if (compute_ok) then
      write(unit_no, '(a,i0,a,i0,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,es14.6,' // &
           'a,i0,a,i0,a,f10.6,a,a,a)', advance='no') &
           ',"diff":{"n_both":', df%n_both, ',"mask_mismatch":', df%mask_mismatch, &
           ',"l1":', safe_json_dp(df%l1), ',"l2":', safe_json_dp(df%l2), &
           ',"rel_l2":', safe_json_dp(df%rel_l2), ',"rmse":', safe_json_dp(df%rmse), &
           ',"bias":', safe_json_dp(df%bias), ',"linf":', safe_json_dp(df%linf), &
           ',"max_ix":', df%max_ix, ',"max_iy":', df%max_iy, ',"corr_r":', safe_json_dp(df%corr_r), &
           ',"bit_exact":', json_bool(df%bit_exact), '}'
    else
      write(unit_no, '(a)', advance='no') ',"diff":null'
    end if

    if (has_tol) then
      write(unit_no, '(a,es14.6)', advance='no') ',"tolerance":', safe_json_dp(tol_val)
    else
      write(unit_no, '(a)', advance='no') ',"tolerance":null'
    end if

    write(unit_no, '(a,a,a,a,a,a,a,a,a)', advance='no') &
         ',"artifact":{"requested":', json_bool(art_req), &
         ',"path":"', json_escape_ascii(art_path), &
         '","produced":', json_bool(art_prod), &
         ',"error":"', json_escape_ascii(art_err), '"}'
    write(unit_no, '(a,a,a)') ',"next_action":"', json_escape_ascii(next_action), '"}'
  end subroutine write_diff_contract_json

  !> Spectral 2D Helmholtz-Hodge decomposition u = u_rot + u_div + u_mean via swirltran_fft.
  subroutine compute_helmholtz_2d(u_in, v_in, nx, ny, nodata, hh, st, dx_in, dy_in, &
       u_rot_out, v_rot_out, u_div_out, v_div_out)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: u_in(nx, ny), v_in(nx, ny), nodata
    type(helmholtz_2d_t), intent(out) :: hh
    type(status_t), intent(out) :: st
    real(dp), intent(in), optional :: dx_in, dy_in
    real(dp), intent(out), optional :: u_rot_out(nx, ny), v_rot_out(nx, ny)
    real(dp), intent(out), optional :: u_div_out(nx, ny), v_div_out(nx, ny)
    real(dp), parameter :: TWO_PI = 6.2831853071795864769252867665590_dp
    complex(dp), allocatable :: uh(:, :), vh(:, :), urh(:, :), vrh(:, :), udh(:, :), vdh(:, :)
    integer :: i, j, nv_u, nv_v, kx, ky, kb
    real(dp) :: dx, dy, lx, ly, u_mean, v_mean, kx_p, ky_p, k2, inv_n, inv_n2
    real(dp) :: dot_rd, norm_fl, er_ij, ed_ij
    complex(dp) :: kdotu

    st = status_ok()
    hh = helmholtz_2d_t()
    if (nx < 4 .or. ny < 4) then
      st = status_fail(STAT_INVALID_ARG, 'compute_helmholtz_2d: grid must be at least 4x4'); return
    end if
    dx = 1.0_dp; dy = 1.0_dp
    if (present(dx_in)) then; if (dx_in > 0.0_dp) dx = dx_in; end if
    if (present(dy_in)) then; if (dy_in > 0.0_dp) dy = dy_in; end if
    lx = real(nx, dp) * dx; ly = real(ny, dp) * dy

    u_mean = 0.0_dp; v_mean = 0.0_dp; nv_u = 0; nv_v = 0
    do j = 1, ny
      do i = 1, nx
        if (.not. scene_is_nodata(u_in(i, j), nodata)) then
          u_mean = u_mean + real(u_in(i, j), dp); nv_u = nv_u + 1
        end if
        if (.not. scene_is_nodata(v_in(i, j), nodata)) then
          v_mean = v_mean + real(v_in(i, j), dp); nv_v = nv_v + 1
        end if
      end do
    end do
    if (nv_u > 0) u_mean = u_mean / real(nv_u, dp)
    if (nv_v > 0) v_mean = v_mean / real(nv_v, dp)

    allocate(uh(nx, ny), vh(nx, ny), urh(nx, ny), vrh(nx, ny), udh(nx, ny), vdh(nx, ny))
    do j = 1, ny
      do i = 1, nx
        if (scene_is_nodata(u_in(i, j), nodata)) then
          uh(i, j) = (0.0_dp, 0.0_dp)
        else
          uh(i, j) = cmplx(real(u_in(i, j), dp) - u_mean, 0.0_dp, kind=dp)
        end if
        if (scene_is_nodata(v_in(i, j), nodata)) then
          vh(i, j) = (0.0_dp, 0.0_dp)
        else
          vh(i, j) = cmplx(real(v_in(i, j), dp) - v_mean, 0.0_dp, kind=dp)
        end if
      end do
    end do

    call fft_c2c_2d(nx, ny, uh, .false., st)
    if (.not. status_is_ok(st)) then; deallocate(uh, vh, urh, vrh, udh, vdh); return; end if
    call fft_c2c_2d(nx, ny, vh, .false., st)
    if (.not. status_is_ok(st)) then; deallocate(uh, vh, urh, vrh, udh, vdh); return; end if

    hh%nx = nx; hh%ny = ny
    hh%n_bins = max(1, min(nx, ny) / 2)
    allocate(hh%e_rot(hh%n_bins), hh%e_div(hh%n_bins))
    hh%e_rot = 0.0_dp; hh%e_div = 0.0_dp

    inv_n2 = 1.0_dp / (real(nx, dp) * real(ny, dp))**2
    do j = 1, ny
      ky = merge(j - 1, j - 1 - ny, j - 1 <= ny / 2)
      if (mod(ny, 2) == 0 .and. j - 1 == ny / 2) ky = 0
      ky_p = TWO_PI * real(ky, dp) / ly
      do i = 1, nx
        kx = merge(i - 1, i - 1 - nx, i - 1 <= nx / 2)
        if (mod(nx, 2) == 0 .and. i - 1 == nx / 2) kx = 0
        kx_p = TWO_PI * real(kx, dp) / lx
        k2 = kx_p * kx_p + ky_p * ky_p
        if (k2 > 0.0_dp) then
          kdotu = kx_p * uh(i, j) + ky_p * vh(i, j)
          udh(i, j) = (kdotu / k2) * kx_p
          vdh(i, j) = (kdotu / k2) * ky_p
          urh(i, j) = uh(i, j) - udh(i, j)
          vrh(i, j) = vh(i, j) - vdh(i, j)
        else
          udh(i, j) = (0.0_dp, 0.0_dp); vdh(i, j) = (0.0_dp, 0.0_dp)
          urh(i, j) = (0.0_dp, 0.0_dp); vrh(i, j) = (0.0_dp, 0.0_dp)
        end if
        kb = nint(hypot(real(kx, dp), real(ky, dp)))
        if (kb >= 1 .and. kb <= hh%n_bins) then
          er_ij = 0.5_dp * (abs(urh(i, j))**2 + abs(vrh(i, j))**2) * inv_n2
          ed_ij = 0.5_dp * (abs(udh(i, j))**2 + abs(vdh(i, j))**2) * inv_n2
          hh%e_rot(kb) = hh%e_rot(kb) + er_ij
          hh%e_div(kb) = hh%e_div(kb) + ed_ij
        end if
      end do
    end do

    call fft_c2c_2d(nx, ny, urh, .true., st)
    if (status_is_ok(st)) call fft_c2c_2d(nx, ny, vrh, .true., st)
    if (status_is_ok(st)) call fft_c2c_2d(nx, ny, udh, .true., st)
    if (status_is_ok(st)) call fft_c2c_2d(nx, ny, vdh, .true., st)
    if (.not. status_is_ok(st)) then; deallocate(uh, vh, urh, vrh, udh, vdh); return; end if

    inv_n = 1.0_dp / real(nx * ny, dp)
    hh%ke_mean = 0.5_dp * (u_mean * u_mean + v_mean * v_mean)
    hh%ke_rot = 0.0_dp; hh%ke_div = 0.0_dp; dot_rd = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        hh%ke_rot = hh%ke_rot + 0.5_dp * (real(urh(i, j), dp)**2 + real(vrh(i, j), dp)**2) * inv_n
        hh%ke_div = hh%ke_div + 0.5_dp * (real(udh(i, j), dp)**2 + real(vdh(i, j), dp)**2) * inv_n
        dot_rd = dot_rd + (real(urh(i, j), dp) * real(udh(i, j), dp) + &
                           real(vrh(i, j), dp) * real(vdh(i, j), dp)) * inv_n
      end do
    end do
    norm_fl = hh%ke_rot + hh%ke_div
    hh%ke_total = hh%ke_mean + norm_fl
    if (norm_fl > 1.0e-30_dp) then
      hh%rot_frac = hh%ke_rot / norm_fl
      hh%div_frac = hh%ke_div / norm_fl
      hh%ortho_err = abs(dot_rd) / norm_fl
    end if
    if (present(u_rot_out)) u_rot_out = real(urh, dp)
    if (present(v_rot_out)) v_rot_out = real(vrh, dp)
    if (present(u_div_out)) u_div_out = real(udh, dp)
    if (present(v_div_out)) v_div_out = real(vdh, dp)
    deallocate(uh, vh, urh, vrh, udh, vdh)
  end subroutine compute_helmholtz_2d

  subroutine write_helmholtz_2d(unit_no, label, hh, as_csv, as_json)
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: label
    type(helmholtz_2d_t), intent(in) :: hh
    logical, intent(in) :: as_csv, as_json
    integer :: k

    if (as_json) then
      write(unit_no, '(a,a,a,i0,a,i0,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a,f8.5,a,f8.5,a,es12.4,a)', advance='no') &
           '{"label":"', json_escape_ascii(label), '","nx":', hh%nx, ',"ny":', hh%ny, &
           ',"ke_total":', safe_json_dp(hh%ke_total), ',"ke_mean":', safe_json_dp(hh%ke_mean), &
           ',"ke_rot":', safe_json_dp(hh%ke_rot), ',"ke_div":', safe_json_dp(hh%ke_div), &
           ',"rot_frac":', safe_json_dp(hh%rot_frac), ',"div_frac":', safe_json_dp(hh%div_frac), &
           ',"ortho_err":', safe_json_dp(hh%ortho_err), ',"e_rot":['
      do k = 1, hh%n_bins
        write(unit_no, '(es13.5)', advance='no') safe_json_dp(hh%e_rot(k))
        if (k < hh%n_bins) write(unit_no, '(a)', advance='no') ','
      end do
      write(unit_no, '(a)', advance='no') '],"e_div":['
      do k = 1, hh%n_bins
        write(unit_no, '(es13.5)', advance='no') safe_json_dp(hh%e_div(k))
        if (k < hh%n_bins) write(unit_no, '(a)', advance='no') ','
      end do
      write(unit_no, '(a)') ']}'
    else if (as_csv) then
      write(unit_no, '(a)') 'k,E_rot,E_div'
      do k = 1, hh%n_bins
        write(unit_no, '(i0,a,es14.6,a,es14.6)') k, ',', hh%e_rot(k), ',', hh%e_div(k)
      end do
    else
      write(unit_no, '(a)') repeat('=', 72)
      write(unit_no, '(a,a)') '2D HELMHOLTZ-HODGE DECOMPOSITION: ', trim(label)
      write(unit_no, '(a)') repeat('-', 72)
      write(unit_no, '(a,es13.5,a,es13.5)') 'KE total   : ', hh%ke_total, '   KE mean: ', hh%ke_mean
      write(unit_no, '(a,es13.5,a,f6.2,a)') 'KE rot     : ', hh%ke_rot, '   (', 100.0_dp * hh%rot_frac, '%)'
      write(unit_no, '(a,es13.5,a,f6.2,a)') 'KE div     : ', hh%ke_div, '   (', 100.0_dp * hh%div_frac, '%)'
      write(unit_no, '(a,es11.3)') 'ortho_err  : ', hh%ortho_err
      write(unit_no, '(a)') repeat('-', 72)
      do k = 1, min(hh%n_bins, 16)
        write(unit_no, '(a,i4,a,es13.5,a,es13.5)') '  k=', k, '   E_rot=', hh%e_rot(k), '   E_div=', hh%e_div(k)
      end do
      write(unit_no, '(a)') repeat('=', 72)
    end if
  end subroutine write_helmholtz_2d

  !> Pure-Fortran cyclic Jacobi symmetric eigensolver (zero LAPACK).
  pure subroutine jacobi_sym_eig(a, v, evals, n)
    integer, intent(in) :: n
    real(dp), intent(inout) :: a(n, n)
    real(dp), intent(out) :: v(n, n), evals(n)
    integer :: sw, p, q, k
    real(dp) :: off_max, scale_a, tau, t, c, s, apq, app, aqq, arp, arq, vrp, vrq

    v = 0.0_dp
    do k = 1, n
      v(k, k) = 1.0_dp
    end do
    scale_a = 0.0_dp
    do k = 1, n
      scale_a = scale_a + abs(a(k, k))
    end do
    scale_a = max(1.0e-30_dp, scale_a / real(max(1, n), dp))

    do sw = 1, 80
      off_max = 0.0_dp
      do q = 2, n
        do p = 1, q - 1
          if (abs(a(p, q)) > off_max) off_max = abs(a(p, q))
        end do
      end do
      if (off_max <= 1.0e-14_dp * scale_a) exit

      do p = 1, n - 1
        do q = p + 1, n
          apq = a(p, q)
          if (abs(apq) <= 1.0e-15_dp * scale_a) cycle
          app = a(p, p); aqq = a(q, q)
          tau = (aqq - app) / (2.0_dp * apq)
          if (tau >= 0.0_dp) then
            t =  1.0_dp / (tau + sqrt(1.0_dp + tau * tau))
          else
            t = -1.0_dp / (-tau + sqrt(1.0_dp + tau * tau))
          end if
          c = 1.0_dp / sqrt(1.0_dp + t * t)
          s = t * c
          a(p, p) = app - t * apq
          a(q, q) = aqq + t * apq
          a(p, q) = 0.0_dp
          a(q, p) = 0.0_dp
          do k = 1, n
            if (k /= p .and. k /= q) then
              arp = a(k, p); arq = a(k, q)
              a(k, p) = c * arp - s * arq
              a(p, k) = a(k, p)
              a(k, q) = s * arp + c * arq
              a(q, k) = a(k, q)
            end if
            vrp = v(k, p); vrq = v(k, q)
            v(k, p) = c * vrp - s * vrq
            v(k, q) = s * vrp + c * vrq
          end do
        end do
      end do
    end do
    do k = 1, n
      evals(k) = max(0.0_dp, a(k, k))
    end do
  end subroutine jacobi_sym_eig

  !> Sirovich (1987) Snapshot Proper Orthogonal Decomposition (POD / EOF) over nt frames.
  subroutine compute_snapshot_pod(frames, nx, ny, nt, nodata, max_modes, pod, st)
    integer, intent(in) :: nx, ny, nt, max_modes
    real(sp), intent(in) :: frames(nx, ny, nt), nodata
    type(pod_result_t), intent(out) :: pod
    type(status_t), intent(out) :: st
    integer, parameter :: POD_MAX_NT = 256
    real(dp), allocatable :: mean_f(:, :), anom(:, :, :), cov(:, :), vec(:, :), evals(:), tmp_v(:)
    integer, allocatable :: cnt_f(:, :), perm(:)
    integer :: i, j, t, m, n, k, nm, best_k, idx_t, nv_tot
    real(dp) :: s_c, s_tot, norm_m, tmp_e

    st = status_ok()
    pod = pod_result_t()
    if (nx < 2 .or. ny < 2 .or. nt < 2) then
      st = status_fail(STAT_INVALID_ARG, 'compute_snapshot_pod: need at least 2 frames on >= 2x2 grid'); return
    end if
    if (nt > POD_MAX_NT) then
      st = status_fail(STAT_INVALID_ARG, 'compute_snapshot_pod: frame count exceeds POD_MAX_NT (256)'); return
    end if

    allocate(mean_f(nx, ny), cnt_f(nx, ny), anom(nx, ny, nt))
    mean_f = 0.0_dp; cnt_f = 0
    do t = 1, nt
      do j = 1, ny
        do i = 1, nx
          if (.not. scene_is_nodata(frames(i, j, t), nodata)) then
            mean_f(i, j) = mean_f(i, j) + real(frames(i, j, t), dp)
            cnt_f(i, j) = cnt_f(i, j) + 1
          end if
        end do
      end do
    end do
    nv_tot = 0
    do j = 1, ny
      do i = 1, nx
        if (cnt_f(i, j) > 0) then
          mean_f(i, j) = mean_f(i, j) / real(cnt_f(i, j), dp)
          nv_tot = nv_tot + 1
        end if
      end do
    end do
    if (nv_tot == 0) then
      deallocate(mean_f, cnt_f, anom)
      st = status_fail(STAT_INVALID_ARG, 'compute_snapshot_pod: no valid samples'); return
    end if

    do t = 1, nt
      do j = 1, ny
        do i = 1, nx
          if (scene_is_nodata(frames(i, j, t), nodata)) then
            anom(i, j, t) = 0.0_dp
          else
            anom(i, j, t) = real(frames(i, j, t), dp) - mean_f(i, j)
          end if
        end do
      end do
    end do

    allocate(cov(nt, nt), vec(nt, nt), evals(nt), perm(nt), tmp_v(nt))
    do n = 1, nt
      do m = 1, n
        s_c = 0.0_dp
        do j = 1, ny
          do i = 1, nx
            s_c = s_c + anom(i, j, m) * anom(i, j, n)
          end do
        end do
        cov(m, n) = s_c / real(nv_tot, dp)
        cov(n, m) = cov(m, n)
      end do
    end do

    call jacobi_sym_eig(cov, vec, evals, nt)

    ! Sort eigenvalues and eigenvectors descending.
    do k = 1, nt
      perm(k) = k
    end do
    do m = 1, nt - 1
      best_k = m
      do n = m + 1, nt
        if (evals(n) > evals(best_k)) best_k = n
      end do
      if (best_k /= m) then
        tmp_e = evals(m); evals(m) = evals(best_k); evals(best_k) = tmp_e
        tmp_v = vec(:, m); vec(:, m) = vec(:, best_k); vec(:, best_k) = tmp_v
        idx_t = perm(m); perm(m) = perm(best_k); perm(best_k) = idx_t
      end if
    end do

    s_tot = sum(evals)
    nm = max(1, min(nt, max_modes))
    pod%nx = nx; pod%ny = ny; pod%nt = nt; pod%n_modes = nm; pod%total_var = s_tot
    allocate(pod%evals(nt), pod%energy_frac(nt), pod%cum_frac(nt))
    allocate(pod%modes(nx, ny, nm), pod%pcs(nt, nm))
    pod%evals = evals
    s_c = 0.0_dp
    do k = 1, nt
      if (s_tot > 1.0e-30_dp) then
        pod%energy_frac(k) = evals(k) / s_tot
      else
        pod%energy_frac(k) = 0.0_dp
      end if
      s_c = s_c + pod%energy_frac(k)
      pod%cum_frac(k) = min(1.0_dp, s_c)
    end do

    pod%modes = 0.0_dp; pod%pcs = 0.0_dp
    do k = 1, nm
      if (evals(k) > 1.0e-28_dp * max(1.0_dp, s_tot)) then
        norm_m = sqrt(real(nv_tot, dp) * evals(k))
        do t = 1, nt
          pod%modes(:, :, k) = pod%modes(:, :, k) + anom(:, :, t) * (vec(t, k) / norm_m)
          pod%pcs(t, k) = norm_m * vec(t, k)
        end do
      end if
    end do

    deallocate(mean_f, cnt_f, anom, cov, vec, evals, perm, tmp_v)
  end subroutine compute_snapshot_pod

  pure subroutine pod_destroy(pod)
    type(pod_result_t), intent(inout) :: pod
    if (allocated(pod%evals)) deallocate(pod%evals)
    if (allocated(pod%energy_frac)) deallocate(pod%energy_frac)
    if (allocated(pod%cum_frac)) deallocate(pod%cum_frac)
    if (allocated(pod%modes)) deallocate(pod%modes)
    if (allocated(pod%pcs)) deallocate(pod%pcs)
    pod%nx = 0; pod%ny = 0; pod%nt = 0; pod%n_modes = 0
  end subroutine pod_destroy

  subroutine write_pod_result(unit_no, label, pod, as_csv, as_json)
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: label
    type(pod_result_t), intent(in) :: pod
    logical, intent(in) :: as_csv, as_json
    integer :: k

    if (as_json) then
      write(unit_no, '(a,a,a,i0,a,i0,a,i0,a,i0,a,es14.6,a)', advance='no') &
           '{"label":"', json_escape_ascii(label), '","nx":', pod%nx, ',"ny":', pod%ny, &
           ',"nt":', pod%nt, ',"n_modes":', pod%n_modes, ',"total_variance":', safe_json_dp(pod%total_var), &
           ',"modes":['
      do k = 1, pod%n_modes
        write(unit_no, '(a,i0,a,es14.6,a,f8.5,a,f8.5,a)', advance='no') &
             '{"mode":', k, ',"eigenvalue":', safe_json_dp(pod%evals(k)), &
             ',"energy_frac":', safe_json_dp(pod%energy_frac(k)), &
             ',"cum_frac":', safe_json_dp(pod%cum_frac(k)), '}'
        if (k < pod%n_modes) write(unit_no, '(a)', advance='no') ','
      end do
      write(unit_no, '(a)') ']}'
    else if (as_csv) then
      write(unit_no, '(a)') 'mode,eigenvalue,energy_frac,cum_frac'
      do k = 1, pod%n_modes
        write(unit_no, '(i0,a,es14.6,a,f9.6,a,f9.6)') &
             k, ',', pod%evals(k), ',', pod%energy_frac(k), ',', pod%cum_frac(k)
      end do
    else
      write(unit_no, '(a)') repeat('=', 72)
      write(unit_no, '(a,a)') 'SNAPSHOT POD / EOF ANALYSIS: ', trim(label)
      write(unit_no, '(a)') repeat('-', 72)
      write(unit_no, '(a,i0,a,i0,a,i0,a,es13.5)') 'grid=', pod%nx, 'x', pod%ny, &
           '   frames=', pod%nt, '   total_var=', pod%total_var
      do k = 1, pod%n_modes
        write(unit_no, '(a,i3,a,es13.5,a,f6.2,a,f6.2,a)') &
             '  EOF #', k, '  lambda=', pod%evals(k), '  energy=', &
             100.0_dp * pod%energy_frac(k), '%  cum=', 100.0_dp * pod%cum_frac(k), '%'
      end do
      write(unit_no, '(a)') repeat('=', 72)
    end if
  end subroutine write_pod_result

  !> Render the leading spatial POD/EOF mode to a diverging anomaly RGB PNG.
  subroutine write_pod_mode_png(path, mode_2d, nx, ny, st)
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny
    real(dp), intent(in) :: mode_2d(nx, ny)
    type(status_t), intent(out) :: st
    type(palette_lut_t) :: lut
    integer, allocatable :: img(:, :, :)
    integer :: sc, pad, img_w, img_h, i, j, ox, oy, px, py, k
    real(dp) :: vmax, vn

    st = status_ok()
    call palette_init(lut, THEME_ANOMALY, st)
    if (.not. status_is_ok(st)) return
    vmax = max(1.0e-12_dp, maxval(abs(mode_2d)))
    sc = max(1, min(8, 640 / max(1, max(nx, ny))))
    pad = 8
    img_w = 2 * pad + nx * sc
    img_h = 2 * pad + ny * sc
    allocate(img(3, img_w, img_h))
    img(1, :, :) = 10; img(2, :, :) = 12; img(3, :, :) = 18
    do j = 1, ny
      do i = 1, nx
        vn = max(0.0_dp, min(1.0_dp, 0.5_dp + 0.5_dp * mode_2d(i, j) / vmax))
        k = max(0, min(255, nint(vn * 255.0_dp)))
        do oy = 1, sc
          py = pad + (j - 1) * sc + oy
          do ox = 1, sc
            px = pad + (i - 1) * sc + ox
            img(:, px, py) = lut%rgb(:, k)
          end do
        end do
      end do
    end do
    call write_rgb_png(path, img, img_w, img_h, st, description='swirltran POD/EOF spatial mode')
    deallocate(img)
  end subroutine write_pod_mode_png

  !> Parse a --derived quantity name into DERIVE_* code (-1 if unrecognized).
  pure integer function derive_kind_from_name(name) result(dk)
    character(len=*), intent(in) :: name
    character(len=24) :: low
    low = lower_ascii_str(adjustl(name))
    select case (trim(low))
    case ('', 'none', 'raw')
      dk = DERIVE_NONE
    case ('grad', 'gradient', 'mag-grad')
      dk = DERIVE_GRAD
    case ('lap', 'laplacian', 'lap2')
      dk = DERIVE_LAPLACIAN
    case ('anom', 'anomaly', 'delta')
      dk = DERIVE_ANOMALY
    case ('speed', 'mag', 'wind', 'umag')
      dk = DERIVE_SPEED
    case ('vort', 'vorticity', 'curl', 'zeta')
      dk = DERIVE_VORTICITY
    case ('div', 'divergence')
      dk = DERIVE_DIVERGENCE
    case ('ke', 'kinetic', 'energy')
      dk = DERIVE_KE
    case default
      dk = -1
    end select
  end function derive_kind_from_name

  pure function derive_kind_label(dk) result(lbl)
    integer, intent(in) :: dk
    character(len=16) :: lbl
    select case (dk)
    case (DERIVE_GRAD);       lbl = '|grad|'
    case (DERIVE_LAPLACIAN);  lbl = 'laplacian'
    case (DERIVE_ANOMALY);    lbl = 'anomaly'
    case (DERIVE_SPEED);      lbl = 'speed |u|'
    case (DERIVE_VORTICITY);  lbl = 'vorticity'
    case (DERIVE_DIVERGENCE); lbl = 'divergence'
    case (DERIVE_KE);         lbl = 'kinetic E'
    case default;             lbl = 'raw'
    end select
  end function derive_kind_label

  pure function derive_kind_units(dk, base_units) result(u)
    integer, intent(in) :: dk
    character(len=*), intent(in) :: base_units
    character(len=24) :: u
    select case (dk)
    case (DERIVE_GRAD);       u = trim(base_units) // '/m'
    case (DERIVE_LAPLACIAN);  u = trim(base_units) // '/m^2'
    case (DERIVE_ANOMALY);    u = trim(base_units)
    case (DERIVE_SPEED);      u = trim(base_units)
    case (DERIVE_VORTICITY);  u = '1/s'
    case (DERIVE_DIVERGENCE); u = '1/s'
    case (DERIVE_KE);         u = 'm^2/s^2'
    case default;             u = trim(base_units)
    end select
  end function derive_kind_units

  !> Compute a derived physical 2D field on one frame, honoring nodata sentinels and
  !> physical grid spacing (dx_m, dy_m). Vector modes require valid u_idx and v_idx.
  pure subroutine compute_derived_field(sc, frame_idx, field_idx, dk, u_idx, v_idx, out_2d, st)
    type(scene_pack_t), intent(in) :: sc
    integer, intent(in) :: frame_idx, field_idx, dk, u_idx, v_idx
    real(sp), intent(out) :: out_2d(sc%nx, sc%ny)
    type(status_t), intent(out) :: st
    integer :: nx, ny, i, j, im, ip, jm, jp, nv
    real(dp) :: dx, dy, sum_v, mean_v, gx, gy, dxx, dyy, uc, vc, dvdx, dudy, dudx, dvdy
    real(sp) :: nd
    logical :: ok_m, ok_p

    st = status_ok()
    nx = sc%nx; ny = sc%ny; nd = sc%nodata_value
    dx = max(1.0e-6_dp, real(sc%dx_m, dp))
    dy = max(1.0e-6_dp, real(sc%dy_m, dp))
    out_2d = nd

    if (frame_idx < 1 .or. frame_idx > sc%nt .or. field_idx < 1 .or. field_idx > sc%nfields) then
      st = status_fail(STAT_INVALID_ARG, 'compute_derived_field: frame or field index out of range')
      return
    end if
    if (dk == DERIVE_SPEED .or. dk == DERIVE_VORTICITY .or. dk == DERIVE_DIVERGENCE .or. dk == DERIVE_KE) then
      if (u_idx < 1 .or. u_idx > sc%nfields .or. v_idx < 1 .or. v_idx > sc%nfields) then
        st = status_fail(STAT_INVALID_ARG, &
             'derived vector mode requires a 2D vector pair (pass --u-field U --v-field V)')
        return
      end if
    end if

    select case (dk)
    case (DERIVE_NONE)
      out_2d = sc%data(:, :, field_idx, frame_idx)

    case (DERIVE_ANOMALY)
      sum_v = 0.0_dp; nv = 0
      do j = 1, ny
        do i = 1, nx
          if (.not. scene_is_nodata(sc%data(i, j, field_idx, frame_idx), nd)) then
            sum_v = sum_v + real(sc%data(i, j, field_idx, frame_idx), dp)
            nv = nv + 1
          end if
        end do
      end do
      mean_v = merge(sum_v / real(max(1, nv), dp), 0.0_dp, nv > 0)
      do j = 1, ny
        do i = 1, nx
          if (.not. scene_is_nodata(sc%data(i, j, field_idx, frame_idx), nd)) then
            out_2d(i, j) = real(real(sc%data(i, j, field_idx, frame_idx), dp) - mean_v, sp)
          end if
        end do
      end do

    case (DERIVE_GRAD)
      do j = 1, ny
        jm = max(1, j - 1); jp = min(ny, j + 1)
        do i = 1, nx
          if (scene_is_nodata(sc%data(i, j, field_idx, frame_idx), nd)) cycle
          im = max(1, i - 1); ip = min(nx, i + 1)
          ok_m = (i > 1) .and. (.not. scene_is_nodata(sc%data(im, j, field_idx, frame_idx), nd))
          ok_p = (i < nx) .and. (.not. scene_is_nodata(sc%data(ip, j, field_idx, frame_idx), nd))
          if (ok_m .and. ok_p) then
            gx = (real(sc%data(ip, j, field_idx, frame_idx), dp) - &
                  real(sc%data(im, j, field_idx, frame_idx), dp)) / (2.0_dp * dx)
          else if (ok_p) then
            gx = (real(sc%data(ip, j, field_idx, frame_idx), dp) - &
                  real(sc%data(i, j, field_idx, frame_idx), dp)) / dx
          else if (ok_m) then
            gx = (real(sc%data(i, j, field_idx, frame_idx), dp) - &
                  real(sc%data(im, j, field_idx, frame_idx), dp)) / dx
          else
            gx = 0.0_dp
          end if
          ok_m = (j > 1) .and. (.not. scene_is_nodata(sc%data(i, jm, field_idx, frame_idx), nd))
          ok_p = (j < ny) .and. (.not. scene_is_nodata(sc%data(i, jp, field_idx, frame_idx), nd))
          if (ok_m .and. ok_p) then
            gy = (real(sc%data(i, jp, field_idx, frame_idx), dp) - &
                  real(sc%data(i, jm, field_idx, frame_idx), dp)) / (2.0_dp * dy)
          else if (ok_p) then
            gy = (real(sc%data(i, jp, field_idx, frame_idx), dp) - &
                  real(sc%data(i, j, field_idx, frame_idx), dp)) / dy
          else if (ok_m) then
            gy = (real(sc%data(i, j, field_idx, frame_idx), dp) - &
                  real(sc%data(i, jm, field_idx, frame_idx), dp)) / dy
          else
            gy = 0.0_dp
          end if
          out_2d(i, j) = real(hypot(gx, gy), sp)
        end do
      end do

    case (DERIVE_LAPLACIAN)
      do j = 1, ny
        jm = max(1, j - 1); jp = min(ny, j + 1)
        do i = 1, nx
          if (scene_is_nodata(sc%data(i, j, field_idx, frame_idx), nd)) cycle
          im = max(1, i - 1); ip = min(nx, i + 1)
          ok_m = (i > 1) .and. (.not. scene_is_nodata(sc%data(im, j, field_idx, frame_idx), nd))
          ok_p = (i < nx) .and. (.not. scene_is_nodata(sc%data(ip, j, field_idx, frame_idx), nd))
          if (ok_m .and. ok_p) then
            dxx = (real(sc%data(ip, j, field_idx, frame_idx), dp) - &
                   2.0_dp * real(sc%data(i, j, field_idx, frame_idx), dp) + &
                   real(sc%data(im, j, field_idx, frame_idx), dp)) / (dx * dx)
          else
            dxx = 0.0_dp
          end if
          ok_m = (j > 1) .and. (.not. scene_is_nodata(sc%data(i, jm, field_idx, frame_idx), nd))
          ok_p = (j < ny) .and. (.not. scene_is_nodata(sc%data(i, jp, field_idx, frame_idx), nd))
          if (ok_m .and. ok_p) then
            dyy = (real(sc%data(i, jp, field_idx, frame_idx), dp) - &
                   2.0_dp * real(sc%data(i, j, field_idx, frame_idx), dp) + &
                   real(sc%data(i, jm, field_idx, frame_idx), dp)) / (dy * dy)
          else
            dyy = 0.0_dp
          end if
          out_2d(i, j) = real(dxx + dyy, sp)
        end do
      end do

    case (DERIVE_SPEED, DERIVE_KE)
      do j = 1, ny
        do i = 1, nx
          if (scene_is_nodata(sc%data(i, j, u_idx, frame_idx), nd) .or. &
              scene_is_nodata(sc%data(i, j, v_idx, frame_idx), nd)) cycle
          uc = real(sc%data(i, j, u_idx, frame_idx), dp)
          vc = real(sc%data(i, j, v_idx, frame_idx), dp)
          if (dk == DERIVE_SPEED) then
            out_2d(i, j) = real(hypot(uc, vc), sp)
          else
            out_2d(i, j) = real(0.5_dp * (uc * uc + vc * vc), sp)
          end if
        end do
      end do

    case (DERIVE_VORTICITY, DERIVE_DIVERGENCE)
      do j = 1, ny
        jm = max(1, j - 1); jp = min(ny, j + 1)
        do i = 1, nx
          if (scene_is_nodata(sc%data(i, j, u_idx, frame_idx), nd) .or. &
              scene_is_nodata(sc%data(i, j, v_idx, frame_idx), nd)) cycle
          im = max(1, i - 1); ip = min(nx, i + 1)
          if (dk == DERIVE_VORTICITY) then
            ok_m = (i > 1) .and. (.not. scene_is_nodata(sc%data(im, j, v_idx, frame_idx), nd))
            ok_p = (i < nx) .and. (.not. scene_is_nodata(sc%data(ip, j, v_idx, frame_idx), nd))
            if (ok_m .and. ok_p) then
              dvdx = (real(sc%data(ip, j, v_idx, frame_idx), dp) - &
                      real(sc%data(im, j, v_idx, frame_idx), dp)) / (2.0_dp * dx)
            else if (ok_p) then
              dvdx = (real(sc%data(ip, j, v_idx, frame_idx), dp) - &
                      real(sc%data(i, j, v_idx, frame_idx), dp)) / dx
            else if (ok_m) then
              dvdx = (real(sc%data(i, j, v_idx, frame_idx), dp) - &
                      real(sc%data(im, j, v_idx, frame_idx), dp)) / dx
            else
              dvdx = 0.0_dp
            end if
            ok_m = (j > 1) .and. (.not. scene_is_nodata(sc%data(i, jm, u_idx, frame_idx), nd))
            ok_p = (j < ny) .and. (.not. scene_is_nodata(sc%data(i, jp, u_idx, frame_idx), nd))
            if (ok_m .and. ok_p) then
              dudy = (real(sc%data(i, jp, u_idx, frame_idx), dp) - &
                      real(sc%data(i, jm, u_idx, frame_idx), dp)) / (2.0_dp * dy)
            else if (ok_p) then
              dudy = (real(sc%data(i, jp, u_idx, frame_idx), dp) - &
                      real(sc%data(i, j, u_idx, frame_idx), dp)) / dy
            else if (ok_m) then
              dudy = (real(sc%data(i, j, u_idx, frame_idx), dp) - &
                      real(sc%data(i, jm, u_idx, frame_idx), dp)) / dy
            else
              dudy = 0.0_dp
            end if
            out_2d(i, j) = real(dvdx - dudy, sp)
          else
            ok_m = (i > 1) .and. (.not. scene_is_nodata(sc%data(im, j, u_idx, frame_idx), nd))
            ok_p = (i < nx) .and. (.not. scene_is_nodata(sc%data(ip, j, u_idx, frame_idx), nd))
            if (ok_m .and. ok_p) then
              dudx = (real(sc%data(ip, j, u_idx, frame_idx), dp) - &
                      real(sc%data(im, j, u_idx, frame_idx), dp)) / (2.0_dp * dx)
            else if (ok_p) then
              dudx = (real(sc%data(ip, j, u_idx, frame_idx), dp) - &
                      real(sc%data(i, j, u_idx, frame_idx), dp)) / dx
            else if (ok_m) then
              dudx = (real(sc%data(i, j, u_idx, frame_idx), dp) - &
                      real(sc%data(im, j, u_idx, frame_idx), dp)) / dx
            else
              dudx = 0.0_dp
            end if
            ok_m = (j > 1) .and. (.not. scene_is_nodata(sc%data(i, jm, v_idx, frame_idx), nd))
            ok_p = (j < ny) .and. (.not. scene_is_nodata(sc%data(i, jp, v_idx, frame_idx), nd))
            if (ok_m .and. ok_p) then
              dvdy = (real(sc%data(i, jp, v_idx, frame_idx), dp) - &
                      real(sc%data(i, jm, v_idx, frame_idx), dp)) / (2.0_dp * dy)
            else if (ok_p) then
              dvdy = (real(sc%data(i, jp, v_idx, frame_idx), dp) - &
                      real(sc%data(i, j, v_idx, frame_idx), dp)) / dy
            else if (ok_m) then
              dvdy = (real(sc%data(i, j, v_idx, frame_idx), dp) - &
                      real(sc%data(i, jm, v_idx, frame_idx), dp)) / dy
            else
              dvdy = 0.0_dp
            end if
            out_2d(i, j) = real(dudx + dvdy, sp)
          end if
        end do
      end do
    case default
      st = status_fail(STAT_INVALID_ARG, 'compute_derived_field: unknown derived mode')
    end select
  end subroutine compute_derived_field

  !> Compute exact robust percentile contrast bounds [p_lo, p_hi] (e.g. 2%..98%).
  pure subroutine compute_robust_bounds(fld, nx, ny, nodata, p_lo_frac, p_hi_frac, vlo, vhi, n_valid)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: fld(nx, ny), nodata
    real(dp), intent(in) :: p_lo_frac, p_hi_frac
    real(dp), intent(out) :: vlo, vhi
    integer, intent(out) :: n_valid
    real(dp), allocatable :: vals(:)
    integer :: i, j, k, i_lo, i_hi

    n_valid = 0
    do j = 1, ny
      do i = 1, nx
        if (.not. scene_is_nodata(fld(i, j), nodata)) n_valid = n_valid + 1
      end do
    end do
    if (n_valid == 0) then
      vlo = 0.0_dp; vhi = 1.0_dp; return
    end if
    allocate(vals(n_valid))
    k = 0
    do j = 1, ny
      do i = 1, nx
        if (.not. scene_is_nodata(fld(i, j), nodata)) then
          k = k + 1
          vals(k) = real(fld(i, j), dp)
        end if
      end do
    end do
    call heapsort_dp(vals, n_valid)
    i_lo = max(1, min(n_valid, 1 + int(max(0.0_dp, min(1.0_dp, p_lo_frac)) * real(n_valid - 1, dp))))
    i_hi = max(1, min(n_valid, 1 + int(max(0.0_dp, min(1.0_dp, p_hi_frac)) * real(n_valid - 1, dp))))
    vlo = vals(i_lo)
    vhi = vals(i_hi)
    if (vhi <= vlo) then
      vlo = vals(1); vhi = vals(n_valid)
    end if
    deallocate(vals)
  end subroutine compute_robust_bounds

  !> Build a compact printable-ASCII Scientific Scope line (X-transect sparkline through
  !> cursor row cy + 8-bin histogram + min/med/max) for Data Explorer & --scope.
  pure function format_scope_line(fld, nx, ny, cy, nodata) result(line)
    integer, intent(in) :: nx, ny, cy
    real(sp), intent(in) :: fld(nx, ny), nodata
    character(len=160) :: line
    character(len=8), parameter :: RAMP = ' .:-=+*#'
    integer, parameter :: N_SPARK = 28
    integer :: i, j, b, ix, cnt(8), max_c, cy_c, lvl, nv
    real(dp) :: vlo, vhi, span, v
    character(len=N_SPARK) :: spk
    character(len=8) :: hstr

    cy_c = max(1, min(ny, cy))
    vlo = 0.0_dp; vhi = 0.0_dp; nv = 0
    do j = 1, ny
      do i = 1, nx
        if (.not. scene_is_nodata(fld(i, j), nodata)) then
          v = real(fld(i, j), dp)
          if (nv == 0) then
            vlo = v; vhi = v
          else
            if (v < vlo) vlo = v
            if (v > vhi) vhi = v
          end if
          nv = nv + 1
        end if
      end do
    end do
    if (nv == 0) then
      line = 'SCOPE [no valid cells]'
      return
    end if
    span = max(1.0e-12_dp, vhi - vlo)
    cnt = 0
    do j = 1, ny
      do i = 1, nx
        if (.not. scene_is_nodata(fld(i, j), nodata)) then
          b = max(1, min(8, 1 + int((real(fld(i, j), dp) - vlo) / span * 7.9999_dp)))
          cnt(b) = cnt(b) + 1
        end if
      end do
    end do
    max_c = max(1, maxval(cnt))
    do b = 1, 8
      lvl = max(1, min(8, 1 + nint(real(cnt(b), dp) / real(max_c, dp) * 7.0_dp)))
      hstr(b:b) = RAMP(lvl:lvl)
    end do
    do b = 1, N_SPARK
      ix = max(1, min(nx, 1 + nint(real(b - 1, dp) / real(N_SPARK - 1, dp) * real(nx - 1, dp))))
      if (scene_is_nodata(fld(ix, cy_c), nodata)) then
        spk(b:b) = '/'
      else
        lvl = max(1, min(8, 1 + nint((real(fld(ix, cy_c), dp) - vlo) / span * 7.0_dp)))
        spk(b:b) = RAMP(lvl:lvl)
      end if
    end do
    write(line, '(a,i0,a,a,a,a,a,es9.2,a,es9.2)') &
         'SCOPE y=', cy_c, ' [', spk, '] hist[', hstr, '] range=', vlo, '..', vhi
  end function format_scope_line

  !> Search a local dataset (or derived physics field) for threshold matches, regional bbox
  !> matches, and ranked top-K / bottom-K extrema across one or all frames.
  subroutine compute_field_find(sc, prov, q_frame, field_idx, u_idx, v_idx, q, res, st)
    type(scene_pack_t), intent(in) :: sc
    type(scene_prov_t), intent(in) :: prov
    integer, intent(in) :: q_frame, field_idx, u_idx, v_idx
    type(find_query_t), intent(in) :: q
    type(find_result_t), intent(out) :: res
    type(status_t), intent(out) :: st
    real(sp), allocatable :: work(:, :)
    integer :: t0, t1, t, i, j, k_cap, pos, m
    real(dp) :: v, lat_c, lon_c
    logical :: match_ok, has_ll, better
    character(len=32) :: utc_t

    st = status_ok()
    res%n_scanned = 0; res%n_valid = 0; res%n_matched = 0; res%n_hits = 0
    res%vmin = 0.0_dp
    res%vmax = 0.0_dp

    if (q%has_bbox .and. (.not. prov%has_bbox)) then
      st = status_fail(STAT_INVALID_ARG, 'find --bbox requires a georeferenced dataset with lat/lon bounds')
      return
    end if
    k_cap = max(1, min(FIND_MAX_HITS, q%top_k))
    if (q%all_frames) then
      t0 = 1; t1 = sc%nt
    else
      t0 = q_frame; t1 = q_frame
    end if
    has_ll = prov%has_bbox

    allocate(work(sc%nx, sc%ny))
    do t = t0, t1
      call compute_derived_field(sc, t, field_idx, q%derive_kind, u_idx, v_idx, work, st)
      if (.not. status_is_ok(st)) then
        deallocate(work); return
      end if
      if (prov%loaded .and. t <= prov%n_times) then
        utc_t = trim(prov%valid_utc(t))
      else
        write(utc_t, '(a,i0)') 'FRAME-', t
      end if

      do j = 1, sc%ny
        if (has_ll) then
          lat_c = prov%lat_min + (real(j, dp) - 0.5_dp) / real(sc%ny, dp) * (prov%lat_max - prov%lat_min)
          if (q%has_bbox .and. (lat_c < q%lat_min .or. lat_c > q%lat_max)) cycle
        else
          lat_c = 0.0_dp
        end if
        do i = 1, sc%nx
          if (has_ll) then
            lon_c = prov%lon_min + (real(i, dp) - 0.5_dp) / real(sc%nx, dp) * (prov%lon_max - prov%lon_min)
            if (q%has_bbox .and. (lon_c < q%lon_min .or. lon_c > q%lon_max)) cycle
          else
            lon_c = 0.0_dp
          end if
          res%n_scanned = res%n_scanned + 1
          if (scene_is_nodata(work(i, j), sc%nodata_value)) cycle
          v = real(work(i, j), dp)
          res%n_valid = res%n_valid + 1
          if (res%n_valid == 1) then
            res%vmin = v; res%vmax = v
          else
            if (v < res%vmin) res%vmin = v
            if (v > res%vmax) res%vmax = v
          end if

          match_ok = .true.
          if (q%has_gt .and. (.not. (v > q%gt_val))) match_ok = .false.
          if (q%has_lt .and. (.not. (v < q%lt_val))) match_ok = .false.
          if (q%has_between .and. (v < q%lo_val .or. v > q%hi_val)) match_ok = .false.
          if (.not. match_ok) cycle

          res%n_matched = res%n_matched + 1
          ! Insert into sorted top-K (descending) or bottom-K (ascending) hit list.
          pos = res%n_hits + 1
          do m = 1, res%n_hits
            if (q%find_bottom) then
              better = (v < res%hits(m)%val)
            else
              better = (v > res%hits(m)%val)
            end if
            if (better) then
              pos = m; exit
            end if
          end do
          if (pos <= k_cap) then
            if (res%n_hits < k_cap) res%n_hits = res%n_hits + 1
            do m = res%n_hits, pos + 1, -1
              res%hits(m) = res%hits(m - 1)
            end do
            res%hits(pos)%frame      = t
            res%hits(pos)%ix         = i
            res%hits(pos)%iy         = j
            res%hits(pos)%has_latlon = has_ll
            res%hits(pos)%lat        = lat_c
            res%hits(pos)%lon        = lon_c
            res%hits(pos)%val        = v
            res%hits(pos)%valid_utc  = utc_t
          end if
        end do
      end do
    end do
    deallocate(work)
  end subroutine compute_field_find

  subroutine write_find_results(unit_no, label, units, q, res, as_csv, as_json)
    integer, intent(in) :: unit_no
    character(len=*), intent(in) :: label, units
    type(find_query_t), intent(in) :: q
    type(find_result_t), intent(in) :: res
    logical, intent(in) :: as_csv, as_json
    integer :: k

    if (as_json) then
      write(unit_no, '(a,a,a,a,a,a,a,i0,a,i0,a,i0,a,i0,a)', advance='no') &
           '{"label":"', json_escape_ascii(label), '","units":"', json_escape_ascii(units), &
           '","derived":"', trim(derive_kind_label(q%derive_kind)), &
           '","scanned":', res%n_scanned, ',"valid":', res%n_valid, &
           ',"matched":', res%n_matched, ',"returned":', res%n_hits, ',"hits":['
      do k = 1, res%n_hits
        if (res%hits(k)%has_latlon) then
          write(unit_no, '(a,i0,a,i0,a,i0,a,i0,a,f9.4,a,f10.4,a,es14.6,a,a,a)', advance='no') &
               '{"rank":', k, ',"frame":', res%hits(k)%frame, ',"ix":', res%hits(k)%ix, &
               ',"iy":', res%hits(k)%iy, ',"lat":', res%hits(k)%lat, ',"lon":', res%hits(k)%lon, &
               ',"value":', safe_json_dp(res%hits(k)%val), ',"valid_utc":"', &
               json_escape_ascii(res%hits(k)%valid_utc), '"}'
        else
          write(unit_no, '(a,i0,a,i0,a,i0,a,i0,a,es14.6,a,a,a)', advance='no') &
               '{"rank":', k, ',"frame":', res%hits(k)%frame, ',"ix":', res%hits(k)%ix, &
               ',"iy":', res%hits(k)%iy, ',"value":', safe_json_dp(res%hits(k)%val), &
               ',"valid_utc":"', json_escape_ascii(res%hits(k)%valid_utc), '"}'
        end if
        if (k < res%n_hits) write(unit_no, '(a)', advance='no') ','
      end do
      write(unit_no, '(a)') ']}'
    else if (as_csv) then
      write(unit_no, '(a)') 'rank,frame,ix,iy,lat,lon,value,units,valid_utc'
      do k = 1, res%n_hits
        if (res%hits(k)%has_latlon) then
          write(unit_no, '(i0,a,i0,a,i0,a,i0,a,f9.4,a,f10.4,a,es14.6,a,a,a,a)') &
               k, ',', res%hits(k)%frame, ',', res%hits(k)%ix, ',', res%hits(k)%iy, ',', &
               res%hits(k)%lat, ',', res%hits(k)%lon, ',', res%hits(k)%val, ',', &
               trim(units), ',', trim(res%hits(k)%valid_utc)
        else
          write(unit_no, '(i0,a,i0,a,i0,a,i0,a,es14.6,a,a,a,a)') &
               k, ',', res%hits(k)%frame, ',', res%hits(k)%ix, ',', res%hits(k)%iy, ',,,', &
               res%hits(k)%val, ',', trim(units), ',', trim(res%hits(k)%valid_utc)
        end if
      end do
    else
      write(unit_no, '(a)') repeat('=', 76)
      write(unit_no, '(a,a,a,a,a,a,a)') 'SWIRLTRAN FIND: ', trim(label), ' [', trim(units), &
           ']  mode=', trim(derive_kind_label(q%derive_kind)), ''
      write(unit_no, '(a)') repeat('-', 76)
      write(unit_no, '(a,i0,a,i0,a,i0,a,i0)') &
           'scanned=', res%n_scanned, '  valid=', res%n_valid, &
           '  matched=', res%n_matched, '  showing=', res%n_hits
      if (res%n_valid > 0) then
        write(unit_no, '(a,es13.5,a,es13.5)') 'scanned range: ', res%vmin, ' .. ', res%vmax
      end if
      write(unit_no, '(a)') repeat('-', 76)
      do k = 1, res%n_hits
        if (res%hits(k)%has_latlon) then
          write(unit_no, '(a,i3,a,i3,a,i4,a,i4,a,f7.2,a,f8.2,a,es13.5,1x,a)') &
               ' #', k, '  f=', res%hits(k)%frame, ' (', res%hits(k)%ix, ',', res%hits(k)%iy, &
               ')  (', res%hits(k)%lat, 'N,', res%hits(k)%lon, 'E)  val=', res%hits(k)%val, trim(units)
        else
          write(unit_no, '(a,i3,a,i3,a,i4,a,i4,a,es13.5,1x,a,2x,a)') &
               ' #', k, '  f=', res%hits(k)%frame, ' (', res%hits(k)%ix, ',', res%hits(k)%iy, &
               ')  val=', res%hits(k)%val, trim(units), trim(res%hits(k)%valid_utc)
        end if
      end do
      write(unit_no, '(a)') repeat('=', 76)
    end if
  end subroutine write_find_results

end module swirltran_analysis
