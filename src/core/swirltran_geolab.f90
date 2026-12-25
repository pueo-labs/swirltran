!> Wave 56 geophysical lab: regrid, climatology, forecast scores, ensemble.
!>
!> Terminal-free and pure. Longitude is periodic. Latitude runs from -90 to
!> +90 on a uniform grid. Conservative remap uses equal longitude bins and
!> d(sin lat) area weights, so a constant field is unchanged. Scores use
!> cos(lat) weights at cell centers. Grids above 4096 on a side are rejected.
module swirltran_geolab
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_INVALID_ARG
  use swirltran_scene, only: SWIRLTRAN_VERSION
  implicit none
  private

  public :: GEOLAB_MAX_DIM
  public :: geolab_regrid_bilinear, geolab_regrid_conservative
  public :: geolab_zonal_mean, geolab_meridional_mean
  public :: geolab_temporal_anomaly, geolab_ols_trend
  public :: geolab_verify_scores, geolab_ensemble
  public :: doctor_report_t, doctor_fill

  integer, parameter :: GEOLAB_MAX_DIM = 4096
  real(dp), parameter :: DEG2RAD = 0.017453292519943295_dp

  type :: doctor_report_t
    character(len=16) :: version = ''
    integer :: sp_bits = 0
    integer :: dp_bits = 0
    logical :: arithmetic_ok = .false.
  end type doctor_report_t

contains

  pure function dims_ok(nx, ny) result(ok)
    integer, intent(in) :: nx, ny
    logical :: ok
    ok = nx >= 1 .and. ny >= 1 .and. nx <= GEOLAB_MAX_DIM .and. ny <= GEOLAB_MAX_DIM
  end function dims_ok

  pure function is_missing(v, nodata) result(miss)
    real(sp), intent(in) :: v, nodata
    logical :: miss
    miss = (.not. ieee_is_finite(real(v, dp))) .or. (abs(real(v, dp) - real(nodata, dp)) < 1.0e-3_dp)
  end function is_missing

  pure subroutine lat_area_weights(n, w)
    integer, intent(in) :: n
    real(dp), intent(out) :: w(n)
    integer :: j
    real(dp) :: lat0, lat1
    do j = 1, n
      lat0 = -90.0_dp + real(j - 1, dp) * 180.0_dp / real(n, dp)
      lat1 = -90.0_dp + real(j, dp) * 180.0_dp / real(n, dp)
      w(j) = sin(lat1 * DEG2RAD) - sin(lat0 * DEG2RAD)
    end do
  end subroutine lat_area_weights

  pure subroutine lat_cos_weights(n, w)
    integer, intent(in) :: n
    real(dp), intent(out) :: w(n)
    integer :: j
    real(dp) :: lat
    do j = 1, n
      lat = -90.0_dp + (real(j, dp) - 0.5_dp) * 180.0_dp / real(n, dp)
      w(j) = max(0.0_dp, cos(lat * DEG2RAD))
    end do
  end subroutine lat_cos_weights

  pure subroutine geolab_regrid_bilinear(src, nx, ny, dst, mx, my, nodata, st)
    integer, intent(in) :: nx, ny, mx, my
    real(sp), intent(in) :: src(nx, ny), nodata
    real(sp), intent(out) :: dst(mx, my)
    type(status_t), intent(out) :: st
    integer :: io, jo, ia, ib, ja, jb
    real(dp) :: lon, lat, c, frac, fy, lat0, dlat
    real(dp) :: v00, v10, v01, v11

    st = status_ok()
    if (.not. dims_ok(nx, ny) .or. .not. dims_ok(mx, my)) then
      st = status_fail(STAT_INVALID_ARG, 'geolab_regrid_bilinear: grid must be in 1..4096')
      return
    end if
    dlat = 180.0_dp / real(ny, dp)
    lat0 = -90.0_dp + 0.5_dp * dlat
    do jo = 1, my
      lat = -90.0_dp + (real(jo, dp) - 0.5_dp) * 180.0_dp / real(my, dp)
      if (ny == 1) then
        ja = 1; jb = 1; fy = 0.0_dp
      else
        c = (lat - lat0) / dlat
        ja = max(1, min(ny - 1, int(floor(c)) + 1))
        fy = max(0.0_dp, min(1.0_dp, c - real(ja - 1, dp)))
        jb = ja + 1
      end if
      do io = 1, mx
        lon = (real(io, dp) - 0.5_dp) / real(mx, dp) * 360.0_dp
        c = lon / 360.0_dp * real(nx, dp) - 0.5_dp
        ia = modulo(int(floor(c)), nx) + 1
        ib = modulo(int(floor(c)) + 1, nx) + 1
        frac = c - floor(c)
        if (is_missing(src(ia, ja), nodata) .or. is_missing(src(ib, ja), nodata) .or. &
            is_missing(src(ia, jb), nodata) .or. is_missing(src(ib, jb), nodata)) then
          dst(io, jo) = nodata
        else
          v00 = real(src(ia, ja), dp); v10 = real(src(ib, ja), dp)
          v01 = real(src(ia, jb), dp); v11 = real(src(ib, jb), dp)
          dst(io, jo) = real((1.0_dp - frac) * (1.0_dp - fy) * v00 + frac * (1.0_dp - fy) * v10 + &
               (1.0_dp - frac) * fy * v01 + frac * fy * v11, sp)
        end if
      end do
    end do
  end subroutine geolab_regrid_bilinear

  pure subroutine remap_lon_row(src, n, dst, m, nodata)
    integer, intent(in) :: n, m
    real(sp), intent(in) :: src(n), nodata
    real(sp), intent(out) :: dst(m)
    integer :: id, is, is0, idx, k, ncheck
    real(dp) :: inv_n, inv_m, d0, d1, s0, s1, ov0, ov1, acc, wvalid, span

    inv_n = 1.0_dp / real(n, dp)
    inv_m = 1.0_dp / real(m, dp)
    do id = 1, m
      d0 = real(id - 1, dp) * inv_m
      d1 = real(id, dp) * inv_m
      span = d1 - d0
      acc = 0.0_dp
      wvalid = 0.0_dp
      is0 = int(floor(d0 * real(n, dp))) + 1
      ncheck = int(ceiling(span * real(n, dp))) + 2
      do k = 0, ncheck
        is = is0 + k
        s0 = real(is - 1, dp) * inv_n
        s1 = real(is, dp) * inv_n
        ov0 = max(s0, d0)
        ov1 = min(s1, d1)
        if (ov1 > ov0) then
          idx = modulo(is - 1, n) + 1
          if (.not. is_missing(src(idx), nodata)) then
            acc = acc + real(src(idx), dp) * (ov1 - ov0)
            wvalid = wvalid + (ov1 - ov0)
          end if
        end if
      end do
      if (wvalid < 0.5_dp * span) then
        dst(id) = nodata
      else if (wvalid >= span - 1.0e-14_dp) then
        dst(id) = real(acc / span, sp)
      else
        dst(id) = real(acc / wvalid, sp)
      end if
    end do
  end subroutine remap_lon_row

  pure subroutine remap_lat_col(src, n, wsrc, dst, m, wdst, nodata)
    integer, intent(in) :: n, m
    real(sp), intent(in) :: src(n), nodata
    real(dp), intent(in) :: wsrc(n), wdst(m)
    real(sp), intent(out) :: dst(m)
    integer :: id, is
    real(dp) :: s_edge(0:GEOLAB_MAX_DIM), d_edge(0:GEOLAB_MAX_DIM)
    real(dp) :: d0, d1, s0, s1, ov0, ov1, acc, wvalid, span

    s_edge(0) = 0.0_dp
    do is = 1, n
      s_edge(is) = s_edge(is - 1) + wsrc(is)
    end do
    d_edge(0) = 0.0_dp
    do id = 1, m
      d_edge(id) = d_edge(id - 1) + wdst(id)
    end do
    do id = 1, m
      d0 = d_edge(id - 1)
      d1 = d_edge(id)
      span = max(d1 - d0, 0.0_dp)
      acc = 0.0_dp
      wvalid = 0.0_dp
      if (span <= 0.0_dp) then
        dst(id) = nodata
        cycle
      end if
      do is = 1, n
        s0 = s_edge(is - 1)
        s1 = s_edge(is)
        ov0 = max(s0, d0)
        ov1 = min(s1, d1)
        if (ov1 > ov0) then
          if (.not. is_missing(src(is), nodata)) then
            acc = acc + real(src(is), dp) * (ov1 - ov0)
            wvalid = wvalid + (ov1 - ov0)
          end if
        end if
      end do
      if (wvalid < 0.5_dp * span) then
        dst(id) = nodata
      else if (wvalid >= span * (1.0_dp - 1.0e-12_dp)) then
        dst(id) = real(acc / span, sp)
      else
        dst(id) = real(acc / wvalid, sp)
      end if
    end do
  end subroutine remap_lat_col

  pure subroutine geolab_regrid_conservative(src, nx, ny, dst, mx, my, nodata, st)
    integer, intent(in) :: nx, ny, mx, my
    real(sp), intent(in) :: src(nx, ny), nodata
    real(sp), intent(out) :: dst(mx, my)
    type(status_t), intent(out) :: st
    real(sp), allocatable :: mid(:, :)
    real(sp) :: col_in(GEOLAB_MAX_DIM), col_out(GEOLAB_MAX_DIM)
    real(dp) :: wsrc(GEOLAB_MAX_DIM), wdst(GEOLAB_MAX_DIM)
    integer :: i, j, alloc_stat

    st = status_ok()
    if (.not. dims_ok(nx, ny) .or. .not. dims_ok(mx, my)) then
      st = status_fail(STAT_INVALID_ARG, 'geolab_regrid_conservative: grid must be in 1..4096')
      return
    end if
    allocate(mid(mx, ny), stat=alloc_stat)
    if (alloc_stat /= 0) then
      st = status_fail(STAT_INVALID_ARG, 'geolab_regrid_conservative: allocation failed')
      return
    end if
    do j = 1, ny
      call remap_lon_row(src(:, j), nx, mid(1:mx, j), mx, nodata)
    end do
    call lat_area_weights(ny, wsrc(1:ny))
    call lat_area_weights(my, wdst(1:my))
    do i = 1, mx
      do j = 1, ny
        col_in(j) = mid(i, j)
      end do
      call remap_lat_col(col_in(1:ny), ny, wsrc(1:ny), col_out(1:my), my, wdst(1:my), nodata)
      do j = 1, my
        dst(i, j) = col_out(j)
      end do
    end do
  end subroutine geolab_regrid_conservative

  pure subroutine geolab_zonal_mean(field, nx, ny, nodata, zout, st)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: field(nx, ny), nodata
    real(dp), intent(out) :: zout(ny)
    type(status_t), intent(out) :: st
    integer :: i, j, n
    real(dp) :: acc

    st = status_ok()
    if (.not. dims_ok(nx, ny)) then
      st = status_fail(STAT_INVALID_ARG, 'geolab_zonal_mean: grid must be in 1..4096')
      return
    end if
    do j = 1, ny
      acc = 0.0_dp
      n = 0
      do i = 1, nx
        if (.not. is_missing(field(i, j), nodata)) then
          acc = acc + real(field(i, j), dp)
          n = n + 1
        end if
      end do
      if (n == 0) then
        zout(j) = real(nodata, dp)
      else
        zout(j) = acc / real(n, dp)
      end if
    end do
  end subroutine geolab_zonal_mean

  pure subroutine geolab_meridional_mean(field, nx, ny, nodata, mout, st)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: field(nx, ny), nodata
    real(dp), intent(out) :: mout(nx)
    type(status_t), intent(out) :: st
    integer :: i, j
    real(dp) :: w(GEOLAB_MAX_DIM), acc, wsum

    st = status_ok()
    if (.not. dims_ok(nx, ny)) then
      st = status_fail(STAT_INVALID_ARG, 'geolab_meridional_mean: grid must be in 1..4096')
      return
    end if
    call lat_cos_weights(ny, w(1:ny))
    do i = 1, nx
      acc = 0.0_dp
      wsum = 0.0_dp
      do j = 1, ny
        if (.not. is_missing(field(i, j), nodata) .and. w(j) > 0.0_dp) then
          acc = acc + w(j) * real(field(i, j), dp)
          wsum = wsum + w(j)
        end if
      end do
      if (wsum <= 0.0_dp) then
        mout(i) = real(nodata, dp)
      else
        mout(i) = acc / wsum
      end if
    end do
  end subroutine geolab_meridional_mean

  pure subroutine geolab_temporal_anomaly(field, nx, ny, nt, nodata, anom, st)
    integer, intent(in) :: nx, ny, nt
    real(sp), intent(in) :: field(nx, ny, nt), nodata
    real(sp), intent(out) :: anom(nx, ny, nt)
    type(status_t), intent(out) :: st
    integer :: i, j, t, n
    real(dp) :: acc, mean

    st = status_ok()
    if (.not. dims_ok(nx, ny) .or. nt < 1 .or. nt > 1000) then
      st = status_fail(STAT_INVALID_ARG, 'geolab_temporal_anomaly: bad grid or frame count')
      return
    end if
    do j = 1, ny
      do i = 1, nx
        acc = 0.0_dp
        n = 0
        do t = 1, nt
          if (.not. is_missing(field(i, j, t), nodata)) then
            acc = acc + real(field(i, j, t), dp)
            n = n + 1
          end if
        end do
        if (n == 0) then
          mean = real(nodata, dp)
        else
          mean = acc / real(n, dp)
        end if
        do t = 1, nt
          if (n == 0 .or. is_missing(field(i, j, t), nodata)) then
            anom(i, j, t) = nodata
          else
            anom(i, j, t) = real(real(field(i, j, t), dp) - mean, sp)
          end if
        end do
      end do
    end do
  end subroutine geolab_temporal_anomaly

  pure subroutine geolab_ols_trend(field, nx, ny, nt, nodata, slope, r2, st)
    integer, intent(in) :: nx, ny, nt
    real(sp), intent(in) :: field(nx, ny, nt), nodata
    real(dp), intent(out) :: slope(nx, ny), r2(nx, ny)
    type(status_t), intent(out) :: st
    integer :: i, j, t, n
    real(dp) :: x, y, sx, sy, sxx, sxy, den, b, a, ss_tot, ss_res, yhat, mean

    st = status_ok()
    if (.not. dims_ok(nx, ny) .or. nt < 3 .or. nt > 1000) then
      st = status_fail(STAT_INVALID_ARG, 'geolab_ols_trend: need 3..1000 frames and a 1..4096 grid')
      return
    end if
    do j = 1, ny
      do i = 1, nx
        n = 0
        sx = 0.0_dp; sy = 0.0_dp; sxx = 0.0_dp; sxy = 0.0_dp
        do t = 1, nt
          if (.not. is_missing(field(i, j, t), nodata)) then
            x = real(t - 1, dp)
            y = real(field(i, j, t), dp)
            n = n + 1
            sx = sx + x
            sy = sy + y
            sxx = sxx + x * x
            sxy = sxy + x * y
          end if
        end do
        if (n < 3) then
          slope(i, j) = real(nodata, dp)
          r2(i, j) = real(nodata, dp)
          cycle
        end if
        den = real(n, dp) * sxx - sx * sx
        if (abs(den) < 1.0e-18_dp) then
          slope(i, j) = 0.0_dp
          r2(i, j) = 1.0_dp
          cycle
        end if
        b = (real(n, dp) * sxy - sx * sy) / den
        a = (sy - b * sx) / real(n, dp)
        mean = sy / real(n, dp)
        ss_tot = 0.0_dp
        ss_res = 0.0_dp
        do t = 1, nt
          if (.not. is_missing(field(i, j, t), nodata)) then
            x = real(t - 1, dp)
            y = real(field(i, j, t), dp)
            yhat = a + b * x
            ss_res = ss_res + (y - yhat) * (y - yhat)
            ss_tot = ss_tot + (y - mean) * (y - mean)
          end if
        end do
        slope(i, j) = b
        if (ss_tot <= 1.0e-30_dp) then
          r2(i, j) = 1.0_dp
        else
          r2(i, j) = 1.0_dp - ss_res / ss_tot
        end if
      end do
    end do
  end subroutine geolab_ols_trend

  pure subroutine geolab_verify_scores(forecast, truth, nx, ny, nodata, acc, rmse, bias, st)
    integer, intent(in) :: nx, ny
    real(sp), intent(in) :: forecast(nx, ny), truth(nx, ny), nodata
    real(dp), intent(out) :: acc, rmse, bias
    type(status_t), intent(out) :: st
    integer :: i, j
    real(dp) :: w(GEOLAB_MAX_DIM), wf, wo, wsum
    real(dp) :: num, den_f, den_o, se, df, d_o

    st = status_ok()
    acc = 0.0_dp
    rmse = 0.0_dp
    bias = 0.0_dp
    if (.not. dims_ok(nx, ny)) then
      st = status_fail(STAT_INVALID_ARG, 'geolab_verify_scores: grid must be in 1..4096')
      return
    end if
    call lat_cos_weights(ny, w(1:ny))
    wf = 0.0_dp
    wo = 0.0_dp
    wsum = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        if (.not. is_missing(forecast(i, j), nodata) .and. .not. is_missing(truth(i, j), nodata)) then
          wf = wf + w(j) * real(forecast(i, j), dp)
          wo = wo + w(j) * real(truth(i, j), dp)
          wsum = wsum + w(j)
        end if
      end do
    end do
    if (wsum <= 0.0_dp) then
      st = status_fail(STAT_INVALID_ARG, 'geolab_verify_scores: no overlapping finite cells')
      return
    end if
    wf = wf / wsum
    wo = wo / wsum
    num = 0.0_dp
    den_f = 0.0_dp
    den_o = 0.0_dp
    se = 0.0_dp
    bias = 0.0_dp
    do j = 1, ny
      do i = 1, nx
        if (.not. is_missing(forecast(i, j), nodata) .and. .not. is_missing(truth(i, j), nodata)) then
          df = real(forecast(i, j), dp) - wf
          d_o = real(truth(i, j), dp) - wo
          num = num + w(j) * df * d_o
          den_f = den_f + w(j) * df * df
          den_o = den_o + w(j) * d_o * d_o
          se = se + w(j) * (real(forecast(i, j), dp) - real(truth(i, j), dp))**2
          bias = bias + w(j) * (real(forecast(i, j), dp) - real(truth(i, j), dp))
        end if
      end do
    end do
    bias = bias / wsum
    rmse = sqrt(se / wsum)
    if (den_f <= 1.0e-30_dp .and. den_o <= 1.0e-30_dp) then
      acc = 1.0_dp
    else if (den_f <= 1.0e-30_dp .or. den_o <= 1.0e-30_dp) then
      acc = 0.0_dp
    else
      acc = num / sqrt(den_f * den_o)
    end if
  end subroutine geolab_verify_scores

  pure subroutine geolab_ensemble(members, nx, ny, nmem, nodata, mean, spread, st)
    integer, intent(in) :: nx, ny, nmem
    real(sp), intent(in) :: members(nx, ny, nmem), nodata
    real(sp), intent(out) :: mean(nx, ny), spread(nx, ny)
    type(status_t), intent(out) :: st
    integer :: i, j, m
    real(dp) :: acc, var
    logical :: ok

    st = status_ok()
    if (.not. dims_ok(nx, ny) .or. nmem < 2 .or. nmem > 32) then
      st = status_fail(STAT_INVALID_ARG, 'geolab_ensemble: need 2..32 members on a 1..4096 grid')
      return
    end if
    do j = 1, ny
      do i = 1, nx
        ok = .true.
        acc = 0.0_dp
        do m = 1, nmem
          if (is_missing(members(i, j, m), nodata)) ok = .false.
          acc = acc + real(members(i, j, m), dp)
        end do
        if (.not. ok) then
          mean(i, j) = nodata
          spread(i, j) = nodata
        else
          acc = acc / real(nmem, dp)
          var = 0.0_dp
          do m = 1, nmem
            var = var + (real(members(i, j, m), dp) - acc)**2
          end do
          mean(i, j) = real(acc, sp)
          spread(i, j) = real(sqrt(var / real(nmem, dp)), sp)
        end if
      end do
    end do
  end subroutine geolab_ensemble

  pure subroutine doctor_fill(rep)
    type(doctor_report_t), intent(out) :: rep
    real(sp) :: s
    real(dp) :: d
    s = 1.0_sp
    d = 1.0_dp
    rep%version = SWIRLTRAN_VERSION
    rep%sp_bits = storage_size(s)
    rep%dp_bits = storage_size(d)
    rep%arithmetic_ok = ieee_is_finite(d / 3.0_dp) .and. rep%sp_bits == 32 .and. rep%dp_bits == 64 .and. &
         (2.0_sp * 2.0_sp == 4.0_sp)
  end subroutine doctor_fill

end module swirltran_geolab
