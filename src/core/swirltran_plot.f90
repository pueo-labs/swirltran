!> Wave 55 pure standard Fortran 2018 scientific plotting library.
!>
!> Terminal-free, zero external libraries, zero C interop, zero OpenMP.
!> Renders publication-quality dark-lab 24-bit OKLab scientific figures directly
!> to PNG via swirltran_png anti-aliased SDF typography and vector primitives:
!>   1. plot_field_figure_png: 2D OKLab field + colorbar + X/Y crosshair transects + histogram
!>   2. plot_spectrum_png    : log-log E(k) vs k with fitted slope and -5/3 / -3 guides
!>   3. plot_line_png        : 1D transect or probe time-series line plot with gridlines
!>   4. plot_pod_png         : POD/EOF variance scree chart + 2x2 leading spatial EOF panels
module swirltran_plot
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, STAT_INVALID_ARG
  use swirltran_palette, only: palette_lut_t, palette_init, THEME_AMBER, THEME_ANOMALY, &
       DISPLAY_CRT, DISPLAY_VECTOR, DISPLAY_LCD
  use swirltran_png, only: write_rgb_png, is_safe_png_path, blend_pixel, draw_sdf_rrect, &
       draw_glow_dot, draw_sdf_line, draw_sdf_text, measure_sdf_text
  use swirltran_scene_display, only: scene_prov_t, scene_is_nodata, scene_sanitize_ascii
  use swirltran_analysis, only: field_stats_t, compute_field_stats, pod_result_t
  use swirltran_earth_geo, only: earth_geo_land_frac_deg
  implicit none
  private

  public :: plot_field_figure_png, plot_spectrum_png, plot_line_png, plot_pod_png
  public :: write_roofline_card_png, plot_verify_skill_png

  integer, parameter :: BG_CANVAS(3) = [ 10,  13,  18]
  integer, parameter :: BG_CARD(3)   = [ 16,  20,  28]
  integer, parameter :: BG_PLOT(3)   = [  8,  11,  16]
  integer, parameter :: BD_CARD(3)   = [ 48,  60,  78]
  integer, parameter :: GRID_C(3)    = [ 32,  42,  56]
  integer, parameter :: AXIS_C(3)    = [110, 128, 152]
  integer, parameter :: TXT_HI(3)    = [240, 244, 248]
  integer, parameter :: TXT_MID(3)   = [166, 180, 198]
  integer, parameter :: TXT_DIM(3)   = [118, 132, 150]

contains

  !> Format a compact scientific/fixed label for plot axis ticks.
  pure function fmt_num(v) result(s)
    real(dp), intent(in) :: v
    character(len=16) :: s
    real(dp) :: av

    if (.not. ieee_is_finite(v)) then
      s = 'NaN'
      return
    end if
    av = abs(v)
    if (av == 0.0_dp) then
      s = '0'
    else if (av >= 1.0e4_dp .or. av < 1.0e-2_dp) then
      write(s, '(es9.2)') v
    else if (av >= 100.0_dp) then
      write(s, '(f8.1)') v
    else if (av >= 1.0_dp) then
      write(s, '(f8.2)') v
    else
      write(s, '(f8.3)') v
    end if
    s = adjustl(s)
  end function fmt_num

  pure subroutine fill_canvas(img, w, h)
    integer, intent(in) :: w, h
    integer, intent(out) :: img(3, w, h)
    integer :: x, y
    real(sp) :: ty
    do y = 1, h
      ty = real(y - 1, sp) / real(max(1, h - 1), sp)
      do x = 1, w
        img(1, x, y) = BG_CANVAS(1) + nint(4.0_sp * (1.0_sp - ty))
        img(2, x, y) = BG_CANVAS(2) + nint(5.0_sp * (1.0_sp - ty))
        img(3, x, y) = BG_CANVAS(3) + nint(6.0_sp * (1.0_sp - ty))
      end do
    end do
  end subroutine fill_canvas

  pure function transform_val(v, vlo, vhi, log_on, use_symlog, s_ref, lo_s, span) result(vn)
    real(dp), intent(in) :: v, vlo, vhi, s_ref, lo_s, span
    logical, intent(in) :: log_on, use_symlog
    real(dp) :: vn, vt

    if (.not. ieee_is_finite(v)) then
      vn = 0.0_dp
      return
    end if
    if (use_symlog) then
      vt = sign(1.0_dp, v) * log10(1.0_dp + abs(v) / max(1.0e-12_dp, s_ref))
    else if (log_on) then
      vt = log10(max(1.0e-12_dp, abs(v) + 1.0e-12_dp))
    else
      vt = max(vlo, min(vhi, v))
    end if
    vn = max(0.0_dp, min(1.0_dp, (vt - lo_s) / max(1.0e-12_dp, span)))
  end function transform_val

  !> Publication-quality 2D scientific figure: OKLab field + vertical colorbar +
  !> X/Y crosshair transects + 16-bin histogram + quantitative statistics footer.
  subroutine plot_field_figure_png(path, fld, nx, ny, nodata, vlo_in, vhi_in, log_on, &
       theme_id, disp_prof, cx_in, cy_in, title, field_lbl, units, st, prov_opt, new_file)
    character(len=*), intent(in) :: path, title, field_lbl, units
    integer, intent(in) :: nx, ny, theme_id, disp_prof, cx_in, cy_in
    real(sp), intent(in) :: fld(nx, ny), nodata
    real(dp), intent(in) :: vlo_in, vhi_in
    logical, intent(in) :: log_on
    type(status_t), intent(out) :: st
    type(scene_prov_t), intent(in), optional :: prov_opt
    logical, intent(in), optional :: new_file

    integer, parameter :: W = 1080, H = 680
    integer, parameter :: FX0 = 52, FY0 = 66, FW = 588, FH = 492
    integer, parameter :: CBX0 = 656, CBW = 24
    integer, parameter :: SX0 = 754, SW = 296
    integer, parameter :: NBIN = 16
    integer, allocatable :: img(:, :, :)
    type(palette_lut_t) :: lut
    type(field_stats_t) :: fs
    integer :: cx, cy, px, py, i, j, k, cpx, cpy, d, r_c, g_c, b_c, acc_c(3)
    integer :: hist_c(NBIN), h_max, bi, bx0, bx1, by0, by1, ty_px
    real(dp) :: vlo, vhi, lo_s, hi_s, span, s_ref, a_lo, a_hi, vn, v, tv, lat_c, lon_c
    real(sp) :: tw, x_prev, y_prev, x_cur, y_cur, x0_p, y0_p, pw_p, ph_p, frac
    logical :: use_symlog, has_prev, has_geo
    character(len=128) :: hdr_s, sub_s, stat_s
    character(len=24) :: t_s, u_s, scale_s

    st = status_ok()
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'plot_field_figure_png: invalid output path'); return
    end if
    if (nx < 2 .or. ny < 2) then
      st = status_fail(STAT_INVALID_ARG, 'plot_field_figure_png: grid must be at least 2x2'); return
    end if

    call palette_init(lut, theme_id, st)
    if (.not. status_is_ok(st)) return
    call compute_field_stats(fld, nx, ny, nodata, fs)

    cx = max(1, min(nx, cx_in))
    cy = max(1, min(ny, cy_in))
    vlo = vlo_in; vhi = vhi_in
    if (.not. ieee_is_finite(vlo) .or. .not. ieee_is_finite(vhi) .or. vhi <= vlo) then
      vlo = fs%vmin; vhi = fs%vmax
      if (.not. ieee_is_finite(vlo) .or. .not. ieee_is_finite(vhi) .or. vhi <= vlo) then
        vlo = 0.0_dp; vhi = 1.0_dp
      end if
    end if

    use_symlog = log_on .and. (vlo < 0.0_dp .and. vhi > 0.0_dp)
    if (use_symlog) then
      s_ref = max(1.0e-12_dp, 0.01_dp * max(abs(vlo), abs(vhi)))
      lo_s = -log10(1.0_dp + abs(vlo) / s_ref)
      hi_s =  log10(1.0_dp + abs(vhi) / s_ref)
      scale_s = 'symlog'
    else if (log_on) then
      a_lo = log10(max(1.0e-12_dp, abs(vlo) + 1.0e-12_dp))
      a_hi = log10(max(1.0e-12_dp, abs(vhi) + 1.0e-12_dp))
      lo_s = min(a_lo, a_hi); hi_s = max(a_lo, a_hi); s_ref = 1.0_dp
      scale_s = 'log10'
    else
      lo_s = vlo; hi_s = vhi; s_ref = 1.0_dp
      scale_s = 'linear'
    end if
    span = max(1.0e-12_dp, hi_s - lo_s)

    acc_c = lut%rgb(:, 215)
    u_s = scene_sanitize_ascii(units)
    if (len_trim(u_s) == 0) u_s = '1'
    has_geo = .false.
    if (present(prov_opt)) has_geo = prov_opt%has_bbox

    allocate(img(3, W, H))
    call fill_canvas(img, W, H)

    ! Outer cards for main field and right-hand analytical panels.
    call draw_sdf_rrect(img, W, H, real(FX0 - 8, sp), real(FY0 - 8, sp), &
         real(FW + 16, sp), real(FH + 16, sp), 8.0_sp, BG_CARD, 0.96_sp, BD_CARD, 0.85_sp)
    call draw_sdf_rrect(img, W, H, real(SX0 - 10, sp), real(FY0 - 8, sp), &
         real(SW + 20, sp), real(FH + 16, sp), 8.0_sp, BG_CARD, 0.96_sp, BD_CARD, 0.85_sp)

    ! Header title and metadata line.
    hdr_s = scene_sanitize_ascii(title)
    if (len_trim(hdr_s) == 0) hdr_s = scene_sanitize_ascii(field_lbl)
    call draw_sdf_text(img, W, H, 28.0_sp, 18.0_sp, 18.0_sp, 0.072_sp, trim(hdr_s(1:min(58, len_trim(hdr_s)))), TXT_HI, tw)
    write(sub_s, '(a,a,a,a,i0,a,i0,a,a)') trim(scene_sanitize_ascii(field_lbl)), ' [', trim(u_s), &
         ']   grid ', nx, 'x', ny, '   scale: ', trim(scale_s)
    call draw_sdf_text(img, W, H, 28.0_sp, 41.0_sp, 11.5_sp, 0.068_sp, trim(sub_s), TXT_MID, tw)

    ! Render 2D OKLab field with NODATA hatch and display optics.
    do py = 1, FH
      j = max(1, min(ny, ny - ((py - 1) * ny) / max(1, FH)))
      do px = 1, FW
        i = max(1, min(nx, 1 + ((px - 1) * nx) / max(1, FW)))
        if (scene_is_nodata(fld(i, j), nodata)) then
          if (mod(px + py, 6) == 0) then
            r_c = 78; g_c = 86; b_c = 98
          else
            r_c = 22; g_c = 26; b_c = 34
          end if
        else
          vn = transform_val(real(fld(i, j), dp), vlo, vhi, log_on, use_symlog, s_ref, lo_s, span)
          k = max(0, min(255, nint(vn * 255.0_dp)))
          r_c = lut%rgb(1, k); g_c = lut%rgb(2, k); b_c = lut%rgb(3, k)
        end if
        select case (disp_prof)
        case (DISPLAY_CRT)
          if (mod(py, 2) == 0) then
            r_c = nint(0.86_dp * real(r_c, dp))
            g_c = nint(0.88_dp * real(g_c, dp))
            b_c = nint(0.86_dp * real(b_c, dp))
          end if
        case (DISPLAY_VECTOR)
          r_c = min(255, nint(1.08_dp * real(r_c, dp)))
          g_c = min(255, nint(1.10_dp * real(g_c, dp)))
          b_c = min(255, nint(1.08_dp * real(b_c, dp)))
        case (DISPLAY_LCD)
          r_c = min(255, nint(0.90_dp * real(r_c, dp) + 16.0_dp))
          g_c = min(255, nint(0.90_dp * real(g_c, dp) + 18.0_dp))
          b_c = min(255, nint(0.90_dp * real(b_c, dp) + 20.0_dp))
        case default
          continue
        end select
        img(1, FX0 + px - 1, FY0 + py - 1) = r_c
        img(2, FX0 + px - 1, FY0 + py - 1) = g_c
        img(3, FX0 + px - 1, FY0 + py - 1) = b_c
      end do
    end do

    ! Automatic Natural Earth 1:50m coastline & Great Lakes overlay for georeferenced grids
    ! (exact Snyder 1987 Lambert Conformal Conic inverse for HRRR/NAM/RAP or regular WGS84 bbox).
    if (has_geo .and. present(prov_opt)) then
      call overlay_geo_coastlines(img, W, H, FX0, FY0, FW, FH, nx, ny, prov_opt)
    end if

    ! Glowing probe crosshair reticle and subtle transect dashed guide lines.
    cpx = FX0 + nint((real(cx, dp) - 0.5_dp) / real(nx, dp) * real(FW - 1, dp))
    cpy = FY0 + nint((real(ny - cy, dp) + 0.5_dp) / real(ny, dp) * real(FH - 1, dp))
    call draw_sdf_line(img, W, H, real(FX0, sp), real(cpy, sp), real(FX0 + FW - 1, sp), real(cpy, sp), &
         0.55_sp, [255, 245, 210], 0.35_sp, dash_px=6.0_sp)
    call draw_sdf_line(img, W, H, real(cpx, sp), real(FY0, sp), real(cpx, sp), real(FY0 + FH - 1, sp), &
         0.55_sp, [255, 245, 210], 0.35_sp, dash_px=6.0_sp)
    do d = -10, 10
      if (abs(d) < 3) cycle
      call blend_pixel(img, W, H, cpx + d, cpy, [255, 248, 220], 0.95_sp)
      call blend_pixel(img, W, H, cpx, cpy + d, [255, 248, 220], 0.95_sp)
    end do
    call draw_glow_dot(img, W, H, real(cpx, sp), real(cpy, sp), 2.2_sp, 7.0_sp, [255, 250, 224], acc_c)

    ! Axis tick labels along X (bottom) and Y (left) of field panel.
    do k = 0, 4
      frac = real(k, sp) / 4.0_sp
      px = FX0 + nint(frac * real(FW - 1, sp))
      call draw_sdf_line(img, W, H, real(px, sp), real(FY0 + FH, sp), real(px, sp), real(FY0 + FH + 5, sp), &
           0.7_sp, AXIS_C, 0.9_sp)
      if (has_geo) then
        lon_c = prov_opt%lon_min + real(frac, dp) * (prov_opt%lon_max - prov_opt%lon_min)
        write(t_s, '(f6.1)') lon_c; t_s = adjustl(t_s)
      else
        write(t_s, '(i0)') max(1, min(nx, 1 + nint(real(frac, dp) * real(nx - 1, dp))))
      end if
      call draw_sdf_text(img, W, H, real(px, sp) - 0.5_sp * measure_sdf_text(trim(t_s), 10.0_sp), &
           real(FY0 + FH + 10, sp), 10.0_sp, 0.068_sp, trim(t_s), TXT_MID, tw)

      py = FY0 + FH - 1 - nint(frac * real(FH - 1, sp))
      call draw_sdf_line(img, W, H, real(FX0 - 5, sp), real(py, sp), real(FX0, sp), real(py, sp), &
           0.7_sp, AXIS_C, 0.9_sp)
      if (has_geo) then
        lat_c = prov_opt%lat_min + real(frac, dp) * (prov_opt%lat_max - prov_opt%lat_min)
        write(t_s, '(f5.1)') lat_c; t_s = adjustl(t_s)
      else
        write(t_s, '(i0)') max(1, min(ny, 1 + nint(real(frac, dp) * real(ny - 1, dp))))
      end if
      call draw_sdf_text(img, W, H, max(4.0_sp, real(FX0 - 9, sp) - measure_sdf_text(trim(t_s), 9.5_sp)), &
           real(py, sp) - 5.0_sp, 9.5_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do

    ! Vertical OKLab Colorbar + 5 numeric ticks.
    call draw_sdf_rrect(img, W, H, real(CBX0 - 2, sp), real(FY0 - 2, sp), &
         real(CBW + 4, sp), real(FH + 4, sp), 3.0_sp, BG_PLOT, 1.0_sp, BD_CARD, 0.85_sp)
    do py = 1, FH
      k = max(0, min(255, nint((1.0_dp - real(py - 1, dp) / real(max(1, FH - 1), dp)) * 255.0_dp)))
      do px = 0, CBW - 1
        img(:, CBX0 + px, FY0 + py - 1) = lut%rgb(:, k)
      end do
    end do
    do k = 0, 4
      frac = real(k, sp) / 4.0_sp
      ty_px = FY0 + FH - 1 - nint(frac * real(FH - 1, sp))
      call draw_sdf_line(img, W, H, real(CBX0 + CBW, sp), real(ty_px, sp), &
           real(CBX0 + CBW + 4, sp), real(ty_px, sp), 0.7_sp, AXIS_C, 0.9_sp)
      tv = vlo + real(frac, dp) * (vhi - vlo)
      t_s = fmt_num(tv)
      call draw_sdf_text(img, W, H, real(CBX0 + CBW + 7, sp), real(ty_px, sp) - 5.0_sp, &
           9.5_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do

    ! Right panel 1: X-transect along y = cy.
    x0_p = real(SX0, sp); y0_p = real(FY0 + 18, sp); pw_p = real(SW, sp); ph_p = 122.0_sp
    write(sub_s, '(a,i0,a)') 'X-TRANSECT (y=', cy, ')'
    call draw_sdf_text(img, W, H, x0_p, y0_p - 15.0_sp, 10.5_sp, 0.072_sp, trim(sub_s), TXT_HI, tw)
    call draw_sdf_rrect(img, W, H, x0_p, y0_p, pw_p, ph_p, 4.0_sp, BG_PLOT, 1.0_sp, BD_CARD, 0.75_sp)
    do k = 1, 3
      call draw_sdf_line(img, W, H, x0_p + 2.0_sp, y0_p + ph_p * real(k, sp) * 0.25_sp, &
           x0_p + pw_p - 2.0_sp, y0_p + ph_p * real(k, sp) * 0.25_sp, 0.5_sp, GRID_C, 0.7_sp)
    end do
    has_prev = .false.; x_prev = 0.0_sp; y_prev = 0.0_sp
    do i = 1, nx
      if (scene_is_nodata(fld(i, cy), nodata)) then
        has_prev = .false.; cycle
      end if
      vn = transform_val(real(fld(i, cy), dp), vlo, vhi, log_on, use_symlog, s_ref, lo_s, span)
      x_cur = x0_p + 4.0_sp + real(i - 1, sp) / real(max(1, nx - 1), sp) * (pw_p - 8.0_sp)
      y_cur = y0_p + ph_p - 5.0_sp - real(vn, sp) * (ph_p - 10.0_sp)
      if (has_prev) call draw_sdf_line(img, W, H, x_prev, y_prev, x_cur, y_cur, 1.15_sp, acc_c, 0.95_sp)
      x_prev = x_cur; y_prev = y_cur; has_prev = .true.
    end do
    x_cur = x0_p + 4.0_sp + real(cx - 1, sp) / real(max(1, nx - 1), sp) * (pw_p - 8.0_sp)
    call draw_sdf_line(img, W, H, x_cur, y0_p + 2.0_sp, x_cur, y0_p + ph_p - 2.0_sp, 0.6_sp, [255, 240, 190], 0.55_sp)

    ! Right panel 2: Y-transect along x = cx.
    y0_p = real(FY0 + 178, sp)
    write(sub_s, '(a,i0,a)') 'Y-TRANSECT (x=', cx, ')'
    call draw_sdf_text(img, W, H, x0_p, y0_p - 15.0_sp, 10.5_sp, 0.072_sp, trim(sub_s), TXT_HI, tw)
    call draw_sdf_rrect(img, W, H, x0_p, y0_p, pw_p, ph_p, 4.0_sp, BG_PLOT, 1.0_sp, BD_CARD, 0.75_sp)
    do k = 1, 3
      call draw_sdf_line(img, W, H, x0_p + 2.0_sp, y0_p + ph_p * real(k, sp) * 0.25_sp, &
           x0_p + pw_p - 2.0_sp, y0_p + ph_p * real(k, sp) * 0.25_sp, 0.5_sp, GRID_C, 0.7_sp)
    end do
    has_prev = .false.
    do j = 1, ny
      if (scene_is_nodata(fld(cx, j), nodata)) then
        has_prev = .false.; cycle
      end if
      vn = transform_val(real(fld(cx, j), dp), vlo, vhi, log_on, use_symlog, s_ref, lo_s, span)
      x_cur = x0_p + 4.0_sp + real(j - 1, sp) / real(max(1, ny - 1), sp) * (pw_p - 8.0_sp)
      y_cur = y0_p + ph_p - 5.0_sp - real(vn, sp) * (ph_p - 10.0_sp)
      if (has_prev) call draw_sdf_line(img, W, H, x_prev, y_prev, x_cur, y_cur, 1.15_sp, [110, 218, 255], 0.95_sp)
      x_prev = x_cur; y_prev = y_cur; has_prev = .true.
    end do
    x_cur = x0_p + 4.0_sp + real(cy - 1, sp) / real(max(1, ny - 1), sp) * (pw_p - 8.0_sp)
    call draw_sdf_line(img, W, H, x_cur, y0_p + 2.0_sp, x_cur, y0_p + ph_p - 2.0_sp, 0.6_sp, [255, 240, 190], 0.55_sp)

    ! Right panel 3: 16-bin distribution histogram colored by the active OKLab palette.
    y0_p = real(FY0 + 340, sp); ph_p = 136.0_sp
    call draw_sdf_text(img, W, H, x0_p, y0_p - 15.0_sp, 10.5_sp, 0.072_sp, 'VALUE DISTRIBUTION (16 BINS)', TXT_HI, tw)
    call draw_sdf_rrect(img, W, H, x0_p, y0_p, pw_p, ph_p, 4.0_sp, BG_PLOT, 1.0_sp, BD_CARD, 0.75_sp)
    hist_c = 0
    do j = 1, ny
      do i = 1, nx
        if (scene_is_nodata(fld(i, j), nodata)) cycle
        vn = transform_val(real(fld(i, j), dp), vlo, vhi, log_on, use_symlog, s_ref, lo_s, span)
        bi = max(1, min(NBIN, 1 + int(vn * real(NBIN, dp))))
        hist_c(bi) = hist_c(bi) + 1
      end do
    end do
    h_max = max(1, maxval(hist_c))
    do bi = 1, NBIN
      bx0 = nint(x0_p) + 6 + ((bi - 1) * (SW - 12)) / NBIN
      bx1 = nint(x0_p) + 6 + (bi * (SW - 12)) / NBIN - 3
      by1 = nint(y0_p + ph_p) - 6
      by0 = by1 - nint(real(hist_c(bi), sp) / real(h_max, sp) * (ph_p - 16.0_sp))
      k = max(0, min(255, nint((real(bi, dp) - 0.5_dp) / real(NBIN, dp) * 255.0_dp)))
      if (by1 > by0 .and. bx1 >= bx0) then
        call draw_sdf_rrect(img, W, H, real(bx0, sp), real(by0, sp), real(bx1 - bx0 + 1, sp), &
             real(by1 - by0 + 1, sp), 2.0_sp, lut%rgb(:, k), 0.90_sp, lut%rgb(:, min(255, k + 24)), 0.75_sp)
      end if
    end do

    ! Bottom quantitative statistics bar.
    call draw_sdf_rrect(img, W, H, 28.0_sp, real(H - 72, sp), real(W - 56, sp), 50.0_sp, &
         7.0_sp, BG_CARD, 0.96_sp, BD_CARD, 0.85_sp)
    write(stat_s, '(a,a,a,a,a,a,a,a,a,a,a,a)') &
         'min ', trim(fmt_num(fs%vmin)), '   p50 ', trim(fmt_num(fs%p50)), &
         '   mean ', trim(fmt_num(fs%mean)), '   std ', trim(fmt_num(fs%std)), &
         '   p95 ', trim(fmt_num(fs%p95)), '   max ', trim(fmt_num(fs%vmax))
    call draw_sdf_text(img, W, H, 44.0_sp, real(H - 59, sp), 11.0_sp, 0.068_sp, trim(stat_s), TXT_HI, tw)
    if (scene_is_nodata(fld(cx, cy), nodata)) then
      write(stat_s, '(a,i0,a,i0,a,i0,a,i0)') 'probe (', cx, ',', cy, ') = NODATA    valid=', &
           fs%n_valid, '  nodata=', fs%n_nodata
    else
      v = real(fld(cx, cy), dp)
      write(stat_s, '(a,i0,a,i0,a,a,1x,a,a,i0,a,i0)') 'probe (', cx, ',', cy, ') = ', &
           trim(fmt_num(v)), trim(u_s), '    valid=', fs%n_valid, '  nodata=', fs%n_nodata
    end if
    call draw_sdf_text(img, W, H, 44.0_sp, real(H - 39, sp), 10.5_sp, 0.066_sp, trim(stat_s), TXT_MID, tw)

    call write_rgb_png(trim(path), img, W, H, st, &
         description='swirltran scientific figure: ' // trim(hdr_s), new_file=new_file)
    deallocate(img)
  end subroutine plot_field_figure_png

  !> Overlay anti-aliased Natural Earth 1:50m coastlines & Great Lakes on a georeferenced 2D plot
  !> using exact Snyder (1987) Lambert Conformal Conic inverse (GRIB2 T3.30) or WGS84 Lat-Lon bbox.
  pure subroutine overlay_geo_coastlines(img, w, h, fx0, fy0, fw, fh, nx, ny, prov)
    integer, intent(in) :: w, h, fx0, fy0, fw, fh, nx, ny
    integer, intent(inout) :: img(3, w, h)
    type(scene_prov_t), intent(in) :: prov
    real(dp), parameter :: PI = 3.14159265358979323846_dp
    real(dp), parameter :: D2R = PI / 180.0_dp, R2D = 180.0_dp / PI
    real(dp), parameter :: R_EARTH = 6371229.0_dp
    real(sp), allocatable :: lf(:, :)
    integer :: px, py, ip, im, jp, jm, x_img, y_img
    real(dp) :: l1, l2, la1_r, lo1_r, lov_r, n_c, f_c, rho1, dlon1, x0, y0, sgn_i, sgn_j
    real(dp) :: t1, t2, fi, fj, ix_g, iy_g, x_m, y_m, rho, term, lat_d, lon_d
    real(dp) :: gx, gy, edge, rim, a_line, a_halo
    logical :: use_lcc, neg_i, pos_j

    use_lcc = .false.
    n_c = 0.0_dp; f_c = 0.0_dp; x0 = 0.0_dp; y0 = 0.0_dp; lov_r = 0.0_dp
    sgn_i = 1.0_dp; sgn_j = 1.0_dp; neg_i = .false.; pos_j = .true.
    if (prov%has_lcc .and. prov%lcc_dx_m > 0.0_dp .and. prov%lcc_dy_m > 0.0_dp .and. &
        abs(prov%lcc_latin1) <= 89.5_dp .and. abs(prov%lcc_latin2) <= 89.5_dp .and. &
        abs(prov%lcc_la1) <= 89.5_dp) then
      l1 = prov%lcc_latin1 * D2R; l2 = prov%lcc_latin2 * D2R
      la1_r = prov%lcc_la1 * D2R; lo1_r = prov%lcc_lo1 * D2R; lov_r = prov%lcc_lov * D2R
      if (abs(l1 - l2) < 1.0e-7_dp) then
        n_c = sin(l1)
        use_lcc = (abs(n_c) > 1.0e-6_dp)
      else
        t1 = tan(0.25_dp * PI + 0.5_dp * l1)
        t2 = tan(0.25_dp * PI + 0.5_dp * l2)
        if (t1 > 0.0_dp .and. t2 > 0.0_dp) then
          if (abs(log(t2 / t1)) > 1.0e-9_dp) then
            n_c = log(cos(l1) / cos(l2)) / log(t2 / t1)
            use_lcc = (abs(n_c) > 1.0e-6_dp)
          end if
        end if
      end if
      if (use_lcc) then
        t1 = tan(0.25_dp * PI + 0.5_dp * l1)
        t2 = tan(0.25_dp * PI + 0.5_dp * la1_r)
        if (t1 > 0.0_dp .and. t2 > 0.0_dp) then
          f_c = cos(l1) * (t1 ** n_c) / n_c
          rho1 = R_EARTH * f_c / (t2 ** n_c)
          dlon1 = modulo((lo1_r - lov_r) + PI, 2.0_dp * PI) - PI
          x0 = rho1 * sin(n_c * dlon1)
          y0 = -rho1 * cos(n_c * dlon1)
          neg_i = btest(prov%lcc_scan_mode, 7)
          pos_j = btest(prov%lcc_scan_mode, 6)
          sgn_i = merge(-1.0_dp, 1.0_dp, neg_i)
          sgn_j = merge(1.0_dp, -1.0_dp, pos_j)
        else
          use_lcc = .false.
        end if
      end if
    end if

    if ((.not. use_lcc) .and. (.not. prov%has_bbox)) return
    if ((.not. use_lcc) .and. (prov%lon_max <= prov%lon_min .or. prov%lat_max <= prov%lat_min)) return

    allocate(lf(fw, fh))
    do py = 1, fh
      fj = real(ny, dp) - (real(py, dp) - 0.5_dp) * real(ny, dp) / real(fh, dp)
      do px = 1, fw
        fi = (real(px, dp) - 0.5_dp) * real(nx, dp) / real(fw, dp)
        if (use_lcc) then
          ix_g = merge(real(nx - 1, dp) - fi, fi, neg_i)
          iy_g = merge(fj, real(ny - 1, dp) - fj, pos_j)
          x_m = x0 + sgn_i * ix_g * prov%lcc_dx_m
          y_m = y0 + sgn_j * iy_g * prov%lcc_dy_m
          rho = sqrt(x_m * x_m + y_m * y_m)
          if (n_c < 0.0_dp) rho = -rho
          if (abs(rho) > 1.0e-3_dp) then
            term = (R_EARTH * f_c) / rho
            if (term > 0.0_dp) then
              lat_d = (2.0_dp * atan(term ** (1.0_dp / n_c)) - 0.5_dp * PI) * R2D
              if (n_c > 0.0_dp) then
                lon_d = (lov_r + atan2(x_m, -y_m) / n_c) * R2D
              else
                lon_d = (lov_r + atan2(-x_m, y_m) / n_c) * R2D
              end if
              lon_d = modulo(lon_d + 180.0_dp, 360.0_dp) - 180.0_dp
              lf(px, py) = real(earth_geo_land_frac_deg(lon_d, lat_d), sp)
            else
              lf(px, py) = 0.0_sp
            end if
          else
            lf(px, py) = 0.0_sp
          end if
        else
          lon_d = prov%lon_min + (real(px, dp) - 0.5_dp) / real(fw, dp) * (prov%lon_max - prov%lon_min)
          lat_d = prov%lat_max - (real(py, dp) - 0.5_dp) / real(fh, dp) * (prov%lat_max - prov%lat_min)
          lf(px, py) = real(earth_geo_land_frac_deg(lon_d, lat_d), sp)
        end if
      end do
    end do

    do py = 1, fh
      jm = max(1, py - 1); jp = min(fh, py + 1)
      y_img = fy0 + py - 1
      do px = 1, fw
        im = max(1, px - 1); ip = min(fw, px + 1)
        gx = 0.5_dp * real(lf(ip, py) - lf(im, py), dp)
        gy = 0.5_dp * real(lf(px, jp) - lf(px, jm), dp)
        edge = hypot(gx, gy)
        rim = 4.0_dp * real(lf(px, py), dp) * (1.0_dp - real(lf(px, py), dp))
        a_line = min(0.84_dp, max(0.0_dp, 1.35_dp * max(edge, 0.55_dp * rim) - 0.10_dp))
        if (a_line > 0.04_dp) then
          x_img = fx0 + px - 1
          img(1, x_img, y_img) = min(255, nint((1.0_dp - a_line) * real(img(1, x_img, y_img), dp) + a_line * 234.0_dp))
          img(2, x_img, y_img) = min(255, nint((1.0_dp - a_line) * real(img(2, x_img, y_img), dp) + a_line * 242.0_dp))
          img(3, x_img, y_img) = min(255, nint((1.0_dp - a_line) * real(img(3, x_img, y_img), dp) + a_line * 250.0_dp))
        else if (edge > 0.03_dp) then
          x_img = fx0 + px - 1
          a_halo = min(0.32_dp, 1.8_dp * edge)
          img(:, x_img, y_img) = nint((1.0_dp - a_halo) * real(img(:, x_img, y_img), dp) + &
                                      a_halo * [8.0_dp, 12.0_dp, 18.0_dp])
        end if
      end do
    end do
    deallocate(lf)
  end subroutine overlay_geo_coastlines

  !> Publication-quality log-log isotropic energy spectrum E(k) vs k PNG
  !> with Kolmogorov k^(-5/3) and Kraichnan k^(-3) reference slope guides.
  subroutine plot_spectrum_png(path, label, e_k, n_bins, slope, st, tid_opt)
    character(len=*), intent(in) :: path, label
    integer, intent(in) :: n_bins
    real(dp), intent(in) :: e_k(n_bins), slope
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: tid_opt

    integer, parameter :: W = 960, H = 600
    integer, parameter :: PX0 = 96, PY0 = 76, PW = 816, PH = 442
    integer, allocatable :: img(:, :, :)
    type(palette_lut_t) :: lut
    integer :: tid, k, n_pos, k_ref, ix, iy, acc_c(3), g1_c(3), g2_c(3), dec
    real(dp) :: lx_min, lx_max, ly_min, ly_max, lx, ly, e_ref, lx0, lx1, ly0, ly1
    real(sp) :: x_prev, y_prev, x_cur, y_cur, tw, gx, gy
    logical :: has_prev, first_e
    character(len=128) :: hdr_s, sub_s, t_s

    st = status_ok()
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'plot_spectrum_png: invalid output path'); return
    end if
    if (n_bins < 2) then
      st = status_fail(STAT_INVALID_ARG, 'plot_spectrum_png: need at least 2 wavenumber bins'); return
    end if

    tid = THEME_AMBER
    if (present(tid_opt)) tid = tid_opt
    call palette_init(lut, tid, st)
    if (.not. status_is_ok(st)) return
    acc_c = lut%rgb(:, 225)
    g1_c = [110, 224, 184]
    g2_c = [132, 180, 255]

    lx_min = 0.0_dp
    lx_max = max(0.5_dp, log10(real(max(2, n_bins), dp)))
    ly_min = -6.0_dp; ly_max = 0.0_dp
    first_e = .true.; n_pos = 0
    do k = 1, n_bins
      if (ieee_is_finite(e_k(k))) then
        if (e_k(k) > 1.0e-30_dp) then
          ly = log10(e_k(k))
          if (first_e) then
            ly_min = ly; ly_max = ly; first_e = .false.
          else
            if (ly < ly_min) ly_min = ly
            if (ly > ly_max) ly_max = ly
          end if
          n_pos = n_pos + 1
        end if
      end if
    end do
    if (first_e) then
      ly_min = -6.0_dp; ly_max = 0.0_dp
    else
      ly_min = floor(ly_min) - 0.5_dp
      ly_max = ceiling(ly_max) + 0.5_dp
      if (ly_max - ly_min < 2.0_dp) then
        ly_min = ly_min - 1.0_dp; ly_max = ly_max + 1.0_dp
      end if
    end if

    allocate(img(3, W, H))
    call fill_canvas(img, W, H)

    hdr_s = 'ISOTROPIC ENERGY SPECTRUM E(k) : ' // trim(scene_sanitize_ascii(label))
    call draw_sdf_text(img, W, H, 32.0_sp, 18.0_sp, 17.0_sp, 0.072_sp, trim(hdr_s(1:min(64, len_trim(hdr_s)))), TXT_HI, tw)
    write(sub_s, '(a,i0,a,f7.3,a,i0)') 'wavenumber bins=', n_bins, '   fitted slope=', slope, '   active bins=', n_pos
    call draw_sdf_text(img, W, H, 32.0_sp, 42.0_sp, 11.5_sp, 0.068_sp, trim(sub_s), TXT_MID, tw)

    call draw_sdf_rrect(img, W, H, real(PX0 - 2, sp), real(PY0 - 2, sp), real(PW + 4, sp), real(PH + 4, sp), &
         6.0_sp, BG_PLOT, 1.0_sp, BD_CARD, 0.90_sp)

    ! Log10 decade gridlines and axis tick labels.
    do dec = int(floor(lx_min)), int(ceiling(lx_max))
      lx = real(dec, dp)
      if (lx < lx_min - 1.0e-6_dp .or. lx > lx_max + 1.0e-6_dp) cycle
      gx = real(PX0, sp) + real((lx - lx_min) / (lx_max - lx_min), sp) * real(PW, sp)
      call draw_sdf_line(img, W, H, gx, real(PY0, sp), gx, real(PY0 + PH, sp), 0.5_sp, GRID_C, 0.85_sp)
      write(t_s, '(a,i0)') '10^', dec
      call draw_sdf_text(img, W, H, gx - 0.5_sp * measure_sdf_text(trim(t_s), 10.5_sp), &
           real(PY0 + PH + 10, sp), 10.5_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do
    do dec = int(floor(ly_min)), int(ceiling(ly_max))
      ly = real(dec, dp)
      if (ly < ly_min - 1.0e-6_dp .or. ly > ly_max + 1.0e-6_dp) cycle
      gy = real(PY0 + PH, sp) - real((ly - ly_min) / (ly_max - ly_min), sp) * real(PH, sp)
      call draw_sdf_line(img, W, H, real(PX0, sp), gy, real(PX0 + PW, sp), gy, 0.5_sp, GRID_C, 0.85_sp)
      write(t_s, '(a,i0)') '10^', dec
      call draw_sdf_text(img, W, H, max(8.0_sp, real(PX0 - 10, sp) - measure_sdf_text(trim(t_s), 10.0_sp)), &
           gy - 5.0_sp, 10.0_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do

    ! Reference Kolmogorov k^(-5/3) and Kraichnan k^(-3) inertial-range slope guides.
    k_ref = max(2, min(n_bins, max(3, n_bins / 4)))
    e_ref = 0.0_dp
    if (ieee_is_finite(e_k(k_ref))) then
      if (e_k(k_ref) > 1.0e-30_dp) e_ref = e_k(k_ref)
    end if
    if (e_ref <= 0.0_dp) e_ref = 10.0_dp**(0.5_dp * (ly_min + ly_max))
    lx0 = log10(real(max(2, k_ref / 2), dp))
    lx1 = log10(real(max(k_ref + 1, min(n_bins, 3 * n_bins / 4)), dp))
    if (lx1 > lx0 + 0.05_dp) then
      ly0 = log10(e_ref) - (5.0_dp / 3.0_dp) * (lx0 - log10(real(k_ref, dp))) + 0.25_dp
      ly1 = log10(e_ref) - (5.0_dp / 3.0_dp) * (lx1 - log10(real(k_ref, dp))) + 0.25_dp
      call draw_clipped_log_seg(img, W, H, PX0, PY0, PW, PH, lx_min, lx_max, ly_min, ly_max, &
           lx0, ly0, lx1, ly1, g1_c, 0.85_sp, 8.0_sp)
      ly0 = log10(e_ref) - 3.0_dp * (lx0 - log10(real(k_ref, dp))) - 0.15_dp
      ly1 = log10(e_ref) - 3.0_dp * (lx1 - log10(real(k_ref, dp))) - 0.15_dp
      call draw_clipped_log_seg(img, W, H, PX0, PY0, PW, PH, lx_min, lx_max, ly_min, ly_max, &
           lx0, ly0, lx1, ly1, g2_c, 0.85_sp, 5.0_sp)
    end if

    ! Main E(k) curve + glowing data vertices.
    has_prev = .false.; x_prev = 0.0_sp; y_prev = 0.0_sp
    do k = 1, n_bins
      if (.not. ieee_is_finite(e_k(k))) then
        has_prev = .false.; cycle
      end if
      if (e_k(k) <= 1.0e-30_dp) then
        has_prev = .false.; cycle
      end if
      lx = log10(real(k, dp))
      ly = log10(e_k(k))
      x_cur = real(PX0, sp) + real((lx - lx_min) / (lx_max - lx_min), sp) * real(PW, sp)
      y_cur = real(PY0 + PH, sp) - real((ly - ly_min) / (ly_max - ly_min), sp) * real(PH, sp)
      if (has_prev) call draw_sdf_line(img, W, H, x_prev, y_prev, x_cur, y_cur, 1.55_sp, acc_c, 0.96_sp)
      if (n_bins <= 64 .or. mod(k, max(1, n_bins / 48)) == 0) then
        call draw_glow_dot(img, W, H, x_cur, y_cur, 2.3_sp, 6.0_sp, TXT_HI, acc_c)
      end if
      x_prev = x_cur; y_prev = y_cur; has_prev = .true.
    end do

    ! Legend card in top-right of plot area.
    ix = PX0 + PW - 236; iy = PY0 + 16
    call draw_sdf_rrect(img, W, H, real(ix, sp), real(iy, sp), 220.0_sp, 78.0_sp, &
         6.0_sp, BG_CARD, 0.92_sp, BD_CARD, 0.85_sp)
    call draw_sdf_line(img, W, H, real(ix + 14, sp), real(iy + 18, sp), real(ix + 42, sp), real(iy + 18, sp), &
         1.5_sp, acc_c, 0.96_sp)
    write(t_s, '(a,f6.2)') 'E(k)  slope ', slope
    call draw_sdf_text(img, W, H, real(ix + 50, sp), real(iy + 13, sp), 10.5_sp, 0.068_sp, trim(t_s), TXT_HI, tw)
    call draw_sdf_line(img, W, H, real(ix + 14, sp), real(iy + 40, sp), real(ix + 42, sp), real(iy + 40, sp), &
         1.2_sp, g1_c, 0.90_sp, dash_px=6.0_sp)
    call draw_sdf_text(img, W, H, real(ix + 50, sp), real(iy + 35, sp), 10.5_sp, 0.068_sp, 'k^(-5/3) Kolmogorov', g1_c, tw)
    call draw_sdf_line(img, W, H, real(ix + 14, sp), real(iy + 62, sp), real(ix + 42, sp), real(iy + 62, sp), &
         1.2_sp, g2_c, 0.90_sp, dash_px=4.0_sp)
    call draw_sdf_text(img, W, H, real(ix + 50, sp), real(iy + 57, sp), 10.5_sp, 0.068_sp, 'k^(-3)   Kraichnan', g2_c, tw)

    ! Axis titles.
    call draw_sdf_text(img, W, H, real(PX0 + PW / 2, sp) - 86.0_sp, real(H - 42, sp), &
         12.0_sp, 0.072_sp, 'WAVENUMBER k (log10)', TXT_HI, tw)
    call draw_sdf_text(img, W, H, 16.0_sp, real(PY0 - 18, sp), 11.0_sp, 0.070_sp, 'log10 E(k)', TXT_MID, tw)

    call write_rgb_png(trim(path), img, W, H, st, description='swirltran spectrum: ' // trim(label))
    deallocate(img)
  end subroutine plot_spectrum_png

  pure subroutine draw_clipped_log_seg(img, w, h, px0, py0, pw, ph, lx_min, lx_max, ly_min, ly_max, &
       x0, y0, x1, y1, col, alpha, dash_px)
    integer, intent(in) :: w, h, px0, py0, pw, ph, col(3)
    integer, intent(inout) :: img(3, w, h)
    real(dp), intent(in) :: lx_min, lx_max, ly_min, ly_max, x0, y0, x1, y1
    real(sp), intent(in) :: alpha, dash_px
    real(dp) :: t, xa, ya, xb, yb, sx0, sy0, sx1, sy1
    integer :: s, ns
    logical :: in_a, in_b

    ns = 24
    do s = 0, ns - 1
      t = real(s, dp) / real(ns, dp)
      xa = x0 + t * (x1 - x0); ya = y0 + t * (y1 - y0)
      t = real(s + 1, dp) / real(ns, dp)
      xb = x0 + t * (x1 - x0); yb = y0 + t * (y1 - y0)
      in_a = (xa >= lx_min .and. xa <= lx_max .and. ya >= ly_min .and. ya <= ly_max)
      in_b = (xb >= lx_min .and. xb <= lx_max .and. yb >= ly_min .and. yb <= ly_max)
      if (.not. (in_a .and. in_b)) cycle
      sx0 = real(px0, dp) + (xa - lx_min) / (lx_max - lx_min) * real(pw, dp)
      sy0 = real(py0 + ph, dp) - (ya - ly_min) / (ly_max - ly_min) * real(ph, dp)
      sx1 = real(px0, dp) + (xb - lx_min) / (lx_max - lx_min) * real(pw, dp)
      sy1 = real(py0 + ph, dp) - (yb - ly_min) / (ly_max - ly_min) * real(ph, dp)
      call draw_sdf_line(img, w, h, real(sx0, sp), real(sy0, sp), real(sx1, sp), real(sy1, sp), &
           1.1_sp, col, alpha, dash_px=dash_px)
    end do
  end subroutine draw_clipped_log_seg

  !> Clean 1D transect or probe time-series line plot with gridlines, subtle
  !> translucent area fill, NODATA gap skipping, and min/mean/max summary bar.
  subroutine plot_line_png(path, title, y_vals, n, nodata, st, x_label_opt, y_label_opt, tid_opt)
    character(len=*), intent(in) :: path, title
    integer, intent(in) :: n
    real(sp), intent(in) :: y_vals(n), nodata
    type(status_t), intent(out) :: st
    character(len=*), intent(in), optional :: x_label_opt, y_label_opt
    integer, intent(in), optional :: tid_opt

    integer, parameter :: W = 960, H = 540
    integer, parameter :: PX0 = 96, PY0 = 72, PW = 824, PH = 384
    integer, allocatable :: img(:, :, :)
    type(palette_lut_t) :: lut
    integer :: tid, i, k, n_val, acc_c(3), y_fill
    real(dp) :: vlo, vhi, vsum, vmean, v, pad, y_mean_px
    real(sp) :: x_prev, y_prev, x_cur, y_cur, tw, frac, gx, gy
    logical :: first_v, has_prev
    character(len=128) :: hdr_s, sub_s, x_lbl, y_lbl, t_s

    st = status_ok()
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'plot_line_png: invalid output path'); return
    end if
    if (n < 2) then
      st = status_fail(STAT_INVALID_ARG, 'plot_line_png: need at least 2 samples'); return
    end if

    tid = THEME_AMBER
    if (present(tid_opt)) tid = tid_opt
    call palette_init(lut, tid, st)
    if (.not. status_is_ok(st)) return
    acc_c = lut%rgb(:, 225)

    x_lbl = 'SAMPLE INDEX'
    if (present(x_label_opt)) then
      if (len_trim(x_label_opt) > 0) x_lbl = scene_sanitize_ascii(x_label_opt)
    end if
    y_lbl = 'VALUE'
    if (present(y_label_opt)) then
      if (len_trim(y_label_opt) > 0) y_lbl = scene_sanitize_ascii(y_label_opt)
    end if

    vlo = 0.0_dp; vhi = 1.0_dp; vsum = 0.0_dp; n_val = 0; first_v = .true.
    do i = 1, n
      if (scene_is_nodata(y_vals(i), nodata)) cycle
      v = real(y_vals(i), dp)
      if (first_v) then
        vlo = v; vhi = v; first_v = .false.
      else
        if (v < vlo) vlo = v
        if (v > vhi) vhi = v
      end if
      vsum = vsum + v; n_val = n_val + 1
    end do
    if (n_val > 0) then
      vmean = vsum / real(n_val, dp)
    else
      vmean = 0.0_dp
    end if
    if (vhi <= vlo + 1.0e-12_dp) then
      pad = max(1.0_dp, 0.1_dp * abs(vlo))
      vlo = vlo - pad; vhi = vhi + pad
    else
      pad = 0.08_dp * (vhi - vlo)
      vlo = vlo - pad; vhi = vhi + pad
    end if

    allocate(img(3, W, H))
    call fill_canvas(img, W, H)

    hdr_s = scene_sanitize_ascii(title)
    if (len_trim(hdr_s) == 0) hdr_s = '1D SCIENTIFIC PROFILE'
    call draw_sdf_text(img, W, H, 32.0_sp, 16.0_sp, 17.0_sp, 0.072_sp, trim(hdr_s(1:min(64, len_trim(hdr_s)))), TXT_HI, tw)
    write(sub_s, '(a,i0,a,i0,a,a,a,a,a,a)') 'n=', n, '  valid=', n_val, '   min=', trim(fmt_num(vlo + pad)), &
         '   mean=', trim(fmt_num(vmean)), '   max=', trim(fmt_num(vhi - pad))
    call draw_sdf_text(img, W, H, 32.0_sp, 40.0_sp, 11.0_sp, 0.068_sp, trim(sub_s), TXT_MID, tw)

    call draw_sdf_rrect(img, W, H, real(PX0 - 2, sp), real(PY0 - 2, sp), real(PW + 4, sp), real(PH + 4, sp), &
         6.0_sp, BG_PLOT, 1.0_sp, BD_CARD, 0.90_sp)

    ! Horizontal & vertical gridlines + ticks.
    do k = 0, 4
      frac = real(k, sp) / 4.0_sp
      gy = real(PY0 + PH, sp) - frac * real(PH, sp)
      call draw_sdf_line(img, W, H, real(PX0, sp), gy, real(PX0 + PW, sp), gy, 0.5_sp, GRID_C, 0.85_sp)
      t_s = fmt_num(vlo + real(frac, dp) * (vhi - vlo))
      call draw_sdf_text(img, W, H, max(8.0_sp, real(PX0 - 10, sp) - measure_sdf_text(trim(t_s), 10.0_sp)), &
           gy - 5.0_sp, 10.0_sp, 0.068_sp, trim(t_s), TXT_MID, tw)

      gx = real(PX0, sp) + frac * real(PW, sp)
      call draw_sdf_line(img, W, H, gx, real(PY0, sp), gx, real(PY0 + PH, sp), 0.5_sp, GRID_C, 0.80_sp)
      write(t_s, '(i0)') max(1, min(n, 1 + nint(real(frac, dp) * real(n - 1, dp))))
      call draw_sdf_text(img, W, H, gx - 0.5_sp * measure_sdf_text(trim(t_s), 10.0_sp), &
           real(PY0 + PH + 10, sp), 10.0_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do

    ! Subtle dashed mean line.
    if (n_val > 0) then
      y_mean_px = real(PY0 + PH, dp) - (vmean - vlo) / (vhi - vlo) * real(PH, dp)
      call draw_sdf_line(img, W, H, real(PX0, sp), real(y_mean_px, sp), real(PX0 + PW, sp), &
           real(y_mean_px, sp), 0.7_sp, AXIS_C, 0.65_sp, dash_px=6.0_sp)
    end if

    ! Main curve + translucent area fill under valid segments.
    has_prev = .false.; x_prev = 0.0_sp; y_prev = 0.0_sp
    do i = 1, n
      if (scene_is_nodata(y_vals(i), nodata)) then
        has_prev = .false.; cycle
      end if
      x_cur = real(PX0, sp) + real(i - 1, sp) / real(max(1, n - 1), sp) * real(PW, sp)
      y_cur = real(PY0 + PH, sp) - real((real(y_vals(i), dp) - vlo) / (vhi - vlo), sp) * real(PH, sp)
      do y_fill = nint(y_cur), PY0 + PH - 1
        call blend_pixel(img, W, H, nint(x_cur), y_fill, acc_c, 0.09_sp)
      end do
      if (has_prev) call draw_sdf_line(img, W, H, x_prev, y_prev, x_cur, y_cur, 1.55_sp, acc_c, 0.96_sp)
      if (n <= 64) call draw_glow_dot(img, W, H, x_cur, y_cur, 2.2_sp, 5.5_sp, TXT_HI, acc_c)
      x_prev = x_cur; y_prev = y_cur; has_prev = .true.
    end do

    call draw_sdf_text(img, W, H, real(PX0 + PW / 2, sp) - 0.5_sp * measure_sdf_text(trim(x_lbl), 11.5_sp), &
         real(H - 36, sp), 11.5_sp, 0.072_sp, trim(x_lbl), TXT_HI, tw)
    call draw_sdf_text(img, W, H, 16.0_sp, real(PY0 - 16, sp), 10.5_sp, 0.070_sp, trim(y_lbl), TXT_MID, tw)

    call write_rgb_png(trim(path), img, W, H, st, description='swirltran 1D profile: ' // trim(hdr_s))
    deallocate(img)
  end subroutine plot_line_png

  !> Publication-quality Snapshot POD / EOF figure:
  !> Left: eigenvalue variance scree bar chart + cumulative variance curve.
  !> Right: 2x2 grid of leading spatial EOF modes #1..#4 in diverging OKLab.
  subroutine plot_pod_png(path, field_name, pod, nx, ny, st, tid_opt)
    character(len=*), intent(in) :: path, field_name
    type(pod_result_t), intent(in) :: pod
    integer, intent(in) :: nx, ny
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: tid_opt

    integer, parameter :: W = 1120, H = 680
    integer, parameter :: SX0 = 64, SY0 = 86, SW = 390, SH = 514
    integer, parameter :: GX0 = 492, GY0 = 86, GW = 286, GH = 242, GAP = 24
    integer, allocatable :: img(:, :, :)
    type(palette_lut_t) :: lut_div, lut_acc
    integer :: tid, n_scree, n_eof, m, px, py, i, j, k, bx0, bx1, by0, by1
    integer :: mx0, my0, row_m, col_m, acc_c(3), cum_c(3)
    real(dp) :: amax, vn, ef, cf
    real(sp) :: tw, x_prev, y_prev, x_cur, y_cur, frac, gy
    character(len=128) :: hdr_s, sub_s, t_s

    st = status_ok()
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'plot_pod_png: invalid output path'); return
    end if
    if (nx < 2 .or. ny < 2 .or. pod%n_modes < 1 .or. (.not. allocated(pod%modes)) .or. &
        (.not. allocated(pod%energy_frac)) .or. (.not. allocated(pod%cum_frac))) then
      st = status_fail(STAT_INVALID_ARG, 'plot_pod_png: invalid or uninitialized POD result'); return
    end if

    tid = THEME_AMBER
    if (present(tid_opt)) tid = tid_opt
    call palette_init(lut_acc, tid, st)
    if (.not. status_is_ok(st)) return
    call palette_init(lut_div, THEME_ANOMALY, st)
    if (.not. status_is_ok(st)) return
    acc_c = lut_acc%rgb(:, 220)
    cum_c = [110, 224, 184]

    allocate(img(3, W, H))
    call fill_canvas(img, W, H)

    hdr_s = 'SNAPSHOT POD / EOF MODAL DECOMPOSITION : ' // trim(scene_sanitize_ascii(field_name))
    call draw_sdf_text(img, W, H, 28.0_sp, 18.0_sp, 17.0_sp, 0.072_sp, trim(hdr_s(1:min(64, len_trim(hdr_s)))), TXT_HI, tw)
    write(sub_s, '(a,i0,a,i0,a,i0,a,i0,a,f5.1,a)') 'grid ', nx, 'x', ny, '   frames=', pod%nt, &
         '   modes=', pod%n_modes, '   mode 1 captures ', 100.0_dp * pod%energy_frac(1), '% variance'
    call draw_sdf_text(img, W, H, 28.0_sp, 42.0_sp, 11.5_sp, 0.068_sp, trim(sub_s), TXT_MID, tw)

    ! Left card: Scree bar chart + cumulative variance curve.
    call draw_sdf_rrect(img, W, H, real(SX0 - 38, sp), real(SY0 - 20, sp), real(SW + 52, sp), real(SH + 62, sp), &
         8.0_sp, BG_CARD, 0.96_sp, BD_CARD, 0.85_sp)
    call draw_sdf_text(img, W, H, real(SX0, sp), real(SY0 - 12, sp), 11.0_sp, 0.072_sp, &
         'VARIANCE SCREE (%) + CUMULATIVE', TXT_HI, tw)
    call draw_sdf_rrect(img, W, H, real(SX0, sp), real(SY0 + 8, sp), real(SW, sp), real(SH - 8, sp), &
         4.0_sp, BG_PLOT, 1.0_sp, BD_CARD, 0.80_sp)

    do k = 0, 4
      frac = real(k, sp) / 4.0_sp
      gy = real(SY0 + SH, sp) - frac * real(SH - 16, sp) - 4.0_sp
      call draw_sdf_line(img, W, H, real(SX0 + 2, sp), gy, real(SX0 + SW - 2, sp), gy, 0.5_sp, GRID_C, 0.80_sp)
      write(t_s, '(i0,a)') nint(frac * 100.0_sp), '%'
      call draw_sdf_text(img, W, H, max(8.0_sp, real(SX0 - 6, sp) - measure_sdf_text(trim(t_s), 9.5_sp)), &
           gy - 5.0_sp, 9.5_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do

    n_scree = max(1, min(10, size(pod%energy_frac)))
    x_prev = 0.0_sp; y_prev = 0.0_sp
    do m = 1, n_scree
      ef = max(0.0_dp, min(1.0_dp, pod%energy_frac(m)))
      cf = max(0.0_dp, min(1.0_dp, pod%cum_frac(m)))
      bx0 = SX0 + 10 + ((m - 1) * (SW - 20)) / n_scree
      bx1 = SX0 + 10 + (m * (SW - 20)) / n_scree - 6
      by1 = SY0 + SH - 4
      by0 = by1 - nint(ef * real(SH - 18, dp))
      if (by1 > by0 .and. bx1 >= bx0) then
        call draw_sdf_rrect(img, W, H, real(bx0, sp), real(by0, sp), real(bx1 - bx0 + 1, sp), &
             real(by1 - by0 + 1, sp), 3.0_sp, acc_c, 0.86_sp, TXT_HI, 0.45_sp)
      end if
      x_cur = 0.5_sp * real(bx0 + bx1, sp)
      y_cur = real(SY0 + SH - 4, sp) - real(cf, sp) * real(SH - 18, sp)
      if (m > 1) call draw_sdf_line(img, W, H, x_prev, y_prev, x_cur, y_cur, 1.5_sp, cum_c, 0.95_sp)
      call draw_glow_dot(img, W, H, x_cur, y_cur, 2.8_sp, 6.5_sp, TXT_HI, cum_c)
      x_prev = x_cur; y_prev = y_cur
      write(t_s, '(i0)') m
      call draw_sdf_text(img, W, H, x_cur - 0.5_sp * measure_sdf_text(trim(t_s), 9.5_sp), &
           real(SY0 + SH + 8, sp), 9.5_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do
    call draw_sdf_text(img, W, H, real(SX0 + SW / 2 - 42, sp), real(SY0 + SH + 24, sp), &
         10.0_sp, 0.070_sp, 'EOF MODE INDEX', TXT_DIM, tw)

    ! Right 2x2 grid: leading spatial EOF modes #1..#4 in diverging OKLab.
    n_eof = min(4, pod%n_modes)
    do m = 1, 4
      row_m = (m - 1) / 2
      col_m = mod(m - 1, 2)
      mx0 = GX0 + col_m * (GW + GAP)
      my0 = GY0 + row_m * (GH + GAP + 14)
      call draw_sdf_rrect(img, W, H, real(mx0 - 6, sp), real(my0 - 20, sp), real(GW + 12, sp), real(GH + 28, sp), &
           8.0_sp, BG_CARD, 0.96_sp, BD_CARD, 0.85_sp)
      if (m <= n_eof) then
        write(sub_s, '(a,i0,a,f5.1,a,f5.1,a)') 'EOF #', m, '   ', 100.0_dp * pod%energy_frac(m), &
             '%  (cum ', 100.0_dp * pod%cum_frac(m), '%)'
        call draw_sdf_text(img, W, H, real(mx0, sp), real(my0 - 14, sp), 10.5_sp, 0.072_sp, trim(sub_s), TXT_HI, tw)
        amax = 0.0_dp
        do j = 1, ny
          do i = 1, nx
            if (ieee_is_finite(pod%modes(i, j, m))) amax = max(amax, abs(pod%modes(i, j, m)))
          end do
        end do
        amax = max(1.0e-12_dp, amax)
        do py = 1, GH
          j = max(1, min(ny, ny - ((py - 1) * ny) / max(1, GH)))
          do px = 1, GW
            i = max(1, min(nx, 1 + ((px - 1) * nx) / max(1, GW)))
            if (ieee_is_finite(pod%modes(i, j, m))) then
              vn = max(0.0_dp, min(1.0_dp, 0.5_dp + 0.5_dp * pod%modes(i, j, m) / amax))
            else
              vn = 0.5_dp
            end if
            k = max(0, min(255, nint(vn * 255.0_dp)))
            img(:, mx0 + px - 1, my0 + py - 1) = lut_div%rgb(:, k)
          end do
        end do
      else
        write(sub_s, '(a,i0,a)') 'EOF #', m, '  (not computed)'
        call draw_sdf_text(img, W, H, real(mx0, sp), real(my0 - 14, sp), 10.5_sp, 0.068_sp, trim(sub_s), TXT_DIM, tw)
        call draw_sdf_rrect(img, W, H, real(mx0, sp), real(my0, sp), real(GW, sp), real(GH, sp), &
             4.0_sp, BG_PLOT, 1.0_sp, BD_CARD, 0.60_sp)
      end if
    end do

    call write_rgb_png(trim(path), img, W, H, st, description='swirltran POD/EOF figure: ' // trim(field_name))
    deallocate(img)
  end subroutine plot_pod_png

  !> Log-log arithmetic intensity versus GFLOP/s empirical roofline card.
  !> Draws the memory-bandwidth slope gflops = ai * triad_gbs capped by an
  !> optional in-register compute roof (peak_gflops_opt for real32 and
  !> peak_f64_opt for real64). Points are the caller's measured rates. An
  !> optional JSONL overlay adds more points.
  subroutine write_roofline_card_png(path, triad_gbs, names, ai, gflops, npts, overlay_path, st, &
       peak_gflops_opt, peak_f64_opt)
    character(len=*), intent(in) :: path, overlay_path
    character(len=*), intent(in) :: names(:)
    real(dp), intent(in) :: triad_gbs, ai(:), gflops(:)
    integer, intent(in) :: npts
    type(status_t), intent(out) :: st
    real(dp), intent(in), optional :: peak_gflops_opt, peak_f64_opt
    integer, parameter :: W = 960, H = 560
    integer, parameter :: X0 = 88, Y0 = 76, PW = 816, PH = 402
    integer, parameter :: MAX_LBL = 64
    real(dp), parameter :: LOG_AI0 = -2.0_dp, LOG_AI1 = 2.0_dp
    real(dp), parameter :: LOG_G0 = -2.0_dp
    real(dp) :: log_g1, peak_f32, peak_f64, log_pk32, log_pk64, log_ridge32, log_ridge64
    real(dp) :: log_bw0, log_bw1, max_gf, dec_v
    logical :: has_pk32, has_pk64
    integer, allocatable :: img(:, :, :)
    character(len=24) :: oname(24)
    real(dp) :: oai(24), ogf(24)
    integer :: n_over, i, dec, n_lbl
    integer :: ridge_c(3), roof64_c(3), pt_c(3), lead_c(3)
    real(sp) :: x1, y1, x2, y2, gx, gy, tw, lx, ly, lw
    real(sp) :: lbl_x0(MAX_LBL), lbl_x1(MAX_LBL), lbl_y0(MAX_LBL), lbl_y1(MAX_LBL)
    character(len=96) :: title, sub_s, t_s
    character(len=16) :: short_nm

    st = status_ok()
    n_over = 0
    n_lbl = 0
    if (len_trim(overlay_path) > 0) then
      call read_roofline_overlay(overlay_path, oname, oai, ogf, n_over, st)
      if (.not. status_is_ok(st)) return
    end if
    if (npts < 0 .or. npts > size(ai) .or. npts > size(gflops) .or. npts > size(names)) then
      st = status_fail(STAT_INVALID_ARG, 'write_roofline_card_png: point count is out of range')
      return
    end if

    has_pk32 = .false.; peak_f32 = 0.0_dp
    if (present(peak_gflops_opt)) then
      if (ieee_is_finite(peak_gflops_opt) .and. peak_gflops_opt > 0.0_dp) then
        has_pk32 = .true.; peak_f32 = peak_gflops_opt
      end if
    end if
    has_pk64 = .false.; peak_f64 = 0.0_dp
    if (present(peak_f64_opt)) then
      if (ieee_is_finite(peak_f64_opt) .and. peak_f64_opt > 0.0_dp) then
        has_pk64 = .true.; peak_f64 = peak_f64_opt
      end if
    end if

    max_gf = max(100.0_dp, triad_gbs * 10.0_dp)
    if (has_pk32) max_gf = max(max_gf, peak_f32 * 2.0_dp)
    if (has_pk64) max_gf = max(max_gf, peak_f64 * 2.0_dp)
    do i = 1, npts
      if (ieee_is_finite(gflops(i)) .and. gflops(i) > 0.0_dp) max_gf = max(max_gf, gflops(i) * 2.0_dp)
    end do
    log_g1 = max(4.0_dp, real(ceiling(log10(max_gf)), dp))

    allocate(img(3, W, H))
    img = 0
    img(1, :, :) = BG_CANVAS(1)
    img(2, :, :) = BG_CANVAS(2)
    img(3, :, :) = BG_CANVAS(3)
    call draw_sdf_rrect(img, W, H, real(X0 - 4, sp), real(Y0 - 4, sp), &
         real(PW + 8, sp), real(PH + 8, sp), 6.0_sp, BG_PLOT, 0.96_sp, BD_CARD, 0.85_sp)

    title = 'EMPIRICAL ROOFLINE SCORECARD'
    call draw_sdf_text(img, W, H, 28.0_sp, 12.0_sp, 16.0_sp, 0.072_sp, trim(title), TXT_HI, tw)
    if (has_pk32 .and. has_pk64) then
      write(sub_s, '(a,f7.2,a,f7.2,a,f7.2,a)') &
           'Triad BW=', triad_gbs, ' GB/s   |   FMA Peak f32=', peak_f32, &
           ' / f64=', peak_f64, ' GFLOP/s'
    else if (has_pk32) then
      write(sub_s, '(a,f7.2,a,f7.2,a)') &
           'Triad BW=', triad_gbs, ' GB/s   |   FMA Compute Roof=', peak_f32, ' GFLOP/s'
    else
      write(sub_s, '(a,f7.2,a)') 'Triad BW=', triad_gbs, ' GB/s (bandwidth ceiling only)'
    end if
    call draw_sdf_text(img, W, H, 28.0_sp, 35.0_sp, 11.0_sp, 0.068_sp, trim(sub_s), TXT_MID, tw)

    ! Decade gridlines and clean axis tick labels (no '^' caret glyph).
    do dec = int(floor(LOG_AI0)), int(ceiling(LOG_AI1))
      dec_v = real(dec, dp)
      gx = roof_x(dec_v, LOG_AI0, LOG_AI1, X0, PW)
      call draw_sdf_line(img, W, H, gx, real(Y0, sp), gx, real(Y0 + PH, sp), 0.5_sp, GRID_C, 0.80_sp)
      call format_decade_label(dec, t_s)
      call draw_sdf_text(img, W, H, gx - 0.5_sp * measure_sdf_text(trim(t_s), 10.0_sp), &
           real(Y0 + PH + 10, sp), 10.0_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do
    do dec = int(floor(LOG_G0)), int(ceiling(log_g1))
      dec_v = real(dec, dp)
      gy = roof_y(dec_v, LOG_G0, log_g1, Y0, PH)
      call draw_sdf_line(img, W, H, real(X0, sp), gy, real(X0 + PW, sp), gy, 0.5_sp, GRID_C, 0.80_sp)
      call format_decade_label(dec, t_s)
      call draw_sdf_text(img, W, H, max(8.0_sp, real(X0 - 10, sp) - measure_sdf_text(trim(t_s), 9.5_sp)), &
           gy - 5.0_sp, 9.5_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do

    ridge_c = [255, 176, 64]
    roof64_c = [110, 196, 255]
    pt_c = [80, 255, 140]
    lead_c = [130, 150, 175]

    if (has_pk32) then
      log_pk32 = log10(max(1.0e-6_dp, peak_f32))
      log_ridge32 = log10(max(1.0e-6_dp, peak_f32 / max(1.0e-6_dp, triad_gbs)))
      log_bw0 = log10(max(1.0e-6_dp, triad_gbs * 10.0_dp**LOG_AI0))
      if (log_ridge32 <= LOG_AI0) then
        x1 = roof_x(LOG_AI0, LOG_AI0, LOG_AI1, X0, PW)
        x2 = roof_x(LOG_AI1, LOG_AI0, LOG_AI1, X0, PW)
        y1 = roof_y(log_pk32, LOG_G0, log_g1, Y0, PH)
        call draw_sdf_line(img, W, H, x1, y1, x2, y1, 1.5_sp, ridge_c, 0.96_sp)
      else if (log_ridge32 >= LOG_AI1) then
        log_bw1 = log10(max(1.0e-6_dp, triad_gbs * 10.0_dp**LOG_AI1))
        x1 = roof_x(LOG_AI0, LOG_AI0, LOG_AI1, X0, PW)
        y1 = roof_y(log_bw0, LOG_G0, log_g1, Y0, PH)
        x2 = roof_x(LOG_AI1, LOG_AI0, LOG_AI1, X0, PW)
        y2 = roof_y(log_bw1, LOG_G0, log_g1, Y0, PH)
        call draw_sdf_line(img, W, H, x1, y1, x2, y2, 1.5_sp, ridge_c, 0.96_sp)
      else
        x1 = roof_x(LOG_AI0, LOG_AI0, LOG_AI1, X0, PW)
        y1 = roof_y(log_bw0, LOG_G0, log_g1, Y0, PH)
        x2 = roof_x(log_ridge32, LOG_AI0, LOG_AI1, X0, PW)
        y2 = roof_y(log_pk32, LOG_G0, log_g1, Y0, PH)
        call draw_sdf_line(img, W, H, x1, y1, x2, y2, 1.5_sp, ridge_c, 0.96_sp)
        x1 = x2; y1 = y2
        x2 = roof_x(LOG_AI1, LOG_AI0, LOG_AI1, X0, PW)
        call draw_sdf_line(img, W, H, x1, y1, x2, y1, 1.5_sp, ridge_c, 0.96_sp)
        write(t_s, '(a,f6.1,a)') 'f32 peak ', peak_f32, ' GF/s'
        lw = measure_sdf_text(trim(t_s), 9.5_sp)
        lx = max(x1 + 8.0_sp, real(X0 + PW - 10, sp) - lw)
        ly = max(real(Y0 + 6, sp), y1 - 14.0_sp)
        call draw_sdf_text(img, W, H, lx, ly, 9.5_sp, 0.068_sp, trim(t_s), ridge_c, tw)
        if (n_lbl < MAX_LBL) then
          n_lbl = n_lbl + 1
          lbl_x0(n_lbl) = lx; lbl_x1(n_lbl) = lx + tw
          lbl_y0(n_lbl) = ly; lbl_y1(n_lbl) = ly + 12.0_sp
        end if
      end if
    else
      x1 = roof_x(LOG_AI0, LOG_AI0, LOG_AI1, X0, PW)
      y1 = roof_y(log10(max(1.0e-6_dp, triad_gbs * 10.0_dp**LOG_AI0)), LOG_G0, log_g1, Y0, PH)
      x2 = roof_x(LOG_AI1, LOG_AI0, LOG_AI1, X0, PW)
      y2 = roof_y(log10(max(1.0e-6_dp, triad_gbs * 10.0_dp**LOG_AI1)), LOG_G0, log_g1, Y0, PH)
      call draw_sdf_line(img, W, H, x1, y1, x2, y2, 1.3_sp, ridge_c, 0.95_sp)
    end if

    if (has_pk64) then
      log_pk64 = log10(max(1.0e-6_dp, peak_f64))
      log_ridge64 = log10(max(1.0e-6_dp, peak_f64 / max(1.0e-6_dp, triad_gbs)))
      x1 = roof_x(max(LOG_AI0, min(LOG_AI1, log_ridge64)), LOG_AI0, LOG_AI1, X0, PW)
      x2 = roof_x(LOG_AI1, LOG_AI0, LOG_AI1, X0, PW)
      y1 = roof_y(log_pk64, LOG_G0, log_g1, Y0, PH)
      if (x2 > x1 + 4.0_sp) then
        call draw_sdf_line(img, W, H, x1, y1, x2, y1, 1.2_sp, roof64_c, 0.90_sp, dash_px=6.0_sp)
        write(t_s, '(a,f6.1,a)') 'f64 peak ', peak_f64, ' GF/s'
        lw = measure_sdf_text(trim(t_s), 9.5_sp)
        lx = max(x1 + 8.0_sp, real(X0 + PW - 10, sp) - lw)
        ly = min(real(Y0 + PH - 16, sp), y1 + 4.0_sp)
        call draw_sdf_text(img, W, H, lx, ly, 9.5_sp, 0.068_sp, trim(t_s), roof64_c, tw)
        if (n_lbl < MAX_LBL) then
          n_lbl = n_lbl + 1
          lbl_x0(n_lbl) = lx; lbl_x1(n_lbl) = lx + tw
          lbl_y0(n_lbl) = ly; lbl_y1(n_lbl) = ly + 12.0_sp
        end if
      end if
    end if

    ! Reserve plotted dot footprints first so labels never sit on neighboring markers.
    do i = 1, npts
      if (.not. ieee_is_finite(ai(i)) .or. .not. ieee_is_finite(gflops(i))) cycle
      if (ai(i) <= 0.0_dp .or. gflops(i) <= 0.0_dp) cycle
      x1 = roof_x(log10(ai(i)), LOG_AI0, LOG_AI1, X0, PW)
      y1 = roof_y(log10(gflops(i)), LOG_G0, log_g1, Y0, PH)
      if (index(names(i), '-simd') > 0) then
        call draw_glow_dot(img, W, H, x1, y1, 3.2_sp, 8.5_sp, roof64_c, roof64_c)
      else
        call draw_glow_dot(img, W, H, x1, y1, 3.0_sp, 8.0_sp, pt_c, pt_c)
      end if
      if (n_lbl < MAX_LBL) then
        n_lbl = n_lbl + 1
        lbl_x0(n_lbl) = x1 - 6.0_sp; lbl_x1(n_lbl) = x1 + 6.0_sp
        lbl_y0(n_lbl) = y1 - 6.0_sp; lbl_y1(n_lbl) = y1 + 6.0_sp
      end if
    end do
    do i = 1, npts
      if (.not. ieee_is_finite(ai(i)) .or. .not. ieee_is_finite(gflops(i))) cycle
      if (ai(i) <= 0.0_dp .or. gflops(i) <= 0.0_dp) cycle
      x1 = roof_x(log10(ai(i)), LOG_AI0, LOG_AI1, X0, PW)
      y1 = roof_y(log10(gflops(i)), LOG_G0, log_g1, Y0, PH)
      short_nm = trim(names(i)(1:min(14, len_trim(names(i)))))
      lw = measure_sdf_text(trim(short_nm), 9.0_sp)
      call place_roof_label(x1, y1, lw, 11.0_sp, real(X0 + 4, sp), real(X0 + PW - 4, sp), &
           real(Y0 + 4, sp), real(Y0 + PH - 4, sp), lbl_x0, lbl_x1, lbl_y0, lbl_y1, n_lbl, lx, ly)
      if (abs((lx + 0.5_sp * lw) - x1) > lw * 0.5_sp + 10.0_sp .or. &
          abs((ly + 5.5_sp) - y1) > 13.0_sp) then
        x2 = max(lx, min(lx + lw, x1))
        y2 = max(ly, min(ly + 10.0_sp, y1))
        call draw_sdf_line(img, W, H, x1, y1, x2, y2, 0.6_sp, lead_c, 0.70_sp)
      end if
      call draw_sdf_text(img, W, H, lx, ly, 9.0_sp, 0.06_sp, trim(short_nm), TXT_HI, tw)
    end do
    do i = 1, n_over
      x1 = roof_x(log10(max(oai(i), 1.0e-6_dp)), LOG_AI0, LOG_AI1, X0, PW)
      y1 = roof_y(log10(max(ogf(i), 1.0e-6_dp)), LOG_G0, log_g1, Y0, PH)
      call draw_glow_dot(img, W, H, x1, y1, 2.5_sp, 7.0_sp, ridge_c, ridge_c)
      short_nm = trim(oname(i)(1:min(14, len_trim(oname(i)))))
      if (len_trim(short_nm) > 0) then
        lw = measure_sdf_text(trim(short_nm), 8.5_sp)
        call place_roof_label(x1, y1, lw, 10.5_sp, real(X0 + 4, sp), real(X0 + PW - 4, sp), &
             real(Y0 + 4, sp), real(Y0 + PH - 4, sp), lbl_x0, lbl_x1, lbl_y0, lbl_y1, n_lbl, lx, ly)
        call draw_sdf_text(img, W, H, lx, ly, 8.5_sp, 0.06_sp, trim(short_nm), ridge_c, tw)
      end if
    end do

    call draw_sdf_text(img, W, H, real(X0 + PW / 2, sp) - 110.0_sp, real(H - 36, sp), &
         11.5_sp, 0.072_sp, 'ARITHMETIC INTENSITY (FLOP/B)', TXT_HI, tw)
    call draw_sdf_text(img, W, H, 14.0_sp, real(Y0 - 18, sp), 10.5_sp, 0.070_sp, 'GFLOP/s', TXT_HI, tw)

    call write_rgb_png(trim(path), img, W, H, st, description='swirltran empirical roofline')
    deallocate(img)
  end subroutine write_roofline_card_png

  pure subroutine format_decade_label(dec, s)
    integer, intent(in) :: dec
    character(len=*), intent(out) :: s
    select case (dec)
    case (-3); s = '0.001'
    case (-2); s = '0.01'
    case (-1); s = '0.1'
    case (0);  s = '1'
    case (1);  s = '10'
    case (2);  s = '100'
    case (3);  s = '1k'
    case (4);  s = '10k'
    case (5);  s = '100k'
    case (6);  s = '1M'
    case default
      write(s, '(a,i0)') '1e', dec
    end select
  end subroutine format_decade_label

  subroutine place_roof_label(px, py, lw, lh, xmin, xmax, ymin, ymax, &
       bx0, bx1, by0, by1, n_lbl, out_x, out_y)
    real(sp), intent(in) :: px, py, lw, lh, xmin, xmax, ymin, ymax
    real(sp), intent(inout) :: bx0(:), bx1(:), by0(:), by1(:)
    integer, intent(inout) :: n_lbl
    real(sp), intent(out) :: out_x, out_y
    integer, parameter :: NCAND = 12
    real(sp) :: cx(NCAND), cy(NCAND), x0, y0, x1, y1, ov, best_ov, ox, oy
    integer :: c, k

    cx = [px + 7.0_sp, px + 7.0_sp, px - lw - 7.0_sp, px - lw - 7.0_sp, &
          px - 0.5_sp * lw, px - 0.5_sp * lw, &
          px + 12.0_sp, px + 12.0_sp, px - lw - 12.0_sp, px - lw - 12.0_sp, &
          px + 14.0_sp, px - lw - 14.0_sp]
    cy = [py - 9.0_sp, py + 3.0_sp, py - 9.0_sp, py + 3.0_sp, &
          py - lh - 7.0_sp, py + 9.0_sp, &
          py - 23.0_sp, py + 17.0_sp, py - 23.0_sp, py + 17.0_sp, &
          py - 37.0_sp, py + 31.0_sp]

    best_ov = 1.0e30_sp
    out_x = max(xmin, min(xmax - lw, cx(1)))
    out_y = max(ymin, min(ymax - lh, cy(1)))
    do c = 1, NCAND
      x0 = max(xmin, min(xmax - lw, cx(c)))
      y0 = max(ymin, min(ymax - lh, cy(c)))
      x1 = x0 + lw
      y1 = y0 + lh
      ov = 0.0_sp
      do k = 1, n_lbl
        ox = min(x1 + 3.0_sp, bx1(k)) - max(x0 - 3.0_sp, bx0(k))
        oy = min(y1 + 2.0_sp, by1(k)) - max(y0 - 2.0_sp, by0(k))
        if (ox > 0.0_sp .and. oy > 0.0_sp) ov = ov + ox * oy
      end do
      if (ov < best_ov) then
        best_ov = ov
        out_x = x0
        out_y = y0
        if (ov <= 0.0_sp) exit
      end if
    end do
    if (n_lbl < size(bx0)) then
      n_lbl = n_lbl + 1
      bx0(n_lbl) = out_x; bx1(n_lbl) = out_x + lw
      by0(n_lbl) = out_y; by1(n_lbl) = out_y + lh
    end if
  end subroutine place_roof_label

  pure function roof_x(logv, log0, log1, x0, pw) result(x)
    real(dp), intent(in) :: logv, log0, log1
    integer, intent(in) :: x0, pw
    real(sp) :: x
    real(dp) :: f
    f = (logv - log0) / (log1 - log0)
    f = max(0.0_dp, min(1.0_dp, f))
    x = real(x0, sp) + real(f * real(pw, dp), sp)
  end function roof_x

  pure function roof_y(logv, log0, log1, y0, ph) result(y)
    real(dp), intent(in) :: logv, log0, log1
    integer, intent(in) :: y0, ph
    real(sp) :: y
    real(dp) :: f
    f = (logv - log0) / (log1 - log0)
    f = max(0.0_dp, min(1.0_dp, f))
    y = real(y0 + ph, sp) - real(f * real(ph, dp), sp)
  end function roof_y

  subroutine read_roofline_overlay(path, names, ai, gflops, n, st)
    character(len=*), intent(in) :: path
    character(len=24), intent(out) :: names(:)
    real(dp), intent(out) :: ai(:), gflops(:)
    integer, intent(out) :: n
    type(status_t), intent(out) :: st
    integer :: u, ios, cap
    character(len=256) :: line
    real(dp) :: a, g
    character(len=24) :: nm

    st = status_ok()
    n = 0
    if (index(path, '..') > 0 .or. index(path, '\') > 0 .or. index(path, ':') > 0) then
      st = status_fail(STAT_INVALID_ARG, 'write_roofline_card_png: unsafe overlay path')
      return
    end if
    open(newunit=u, file=trim(path), status='old', action='read', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_INVALID_ARG, 'write_roofline_card_png: cannot read overlay')
      return
    end if
    cap = min(size(names), size(ai), size(gflops))
    do
      if (n >= cap) exit
      read(u, '(a)', iostat=ios) line
      if (ios /= 0) exit
      call scan_overlay_line(line, nm, a, g, ios)
      if (ios == 0 .and. a > 0.0_dp .and. g > 0.0_dp) then
        n = n + 1
        names(n) = nm
        ai(n) = a
        gflops(n) = g
      end if
    end do
    close(u)
  end subroutine read_roofline_overlay

  subroutine scan_overlay_line(line, name, ai, gflops, ios)
    character(len=*), intent(in) :: line
    character(len=24), intent(out) :: name
    real(dp), intent(out) :: ai, gflops
    integer, intent(out) :: ios
    integer :: p, q

    ios = 1
    name = ''
    ai = -1.0_dp
    gflops = -1.0_dp
    p = index(line, '"name"')
    if (p > 0) then
      q = index(line(p:), ':')
      if (q > 0) then
        p = p + q
        q = index(line(p:), '"')
        if (q > 0) then
          p = p + q
          q = index(line(p:), '"')
          if (q > 1) name = line(p:p + min(23, q - 2))
        end if
      end if
    end if
    if (.not. number_after_key(line, '"ai"', ai)) return
    if (.not. number_after_key(line, '"gflops"', gflops)) return
    ios = 0
    if (len_trim(name) == 0) name = 'overlay'
  end subroutine scan_overlay_line

  function number_after_key(line, key, val) result(ok)
    character(len=*), intent(in) :: line, key
    real(dp), intent(out) :: val
    logical :: ok
    integer :: p, q, ios
    character(len=32) :: tok

    ok = .false.
    val = -1.0_dp
    p = index(line, key)
    if (p <= 0) return
    p = p + len(key)
    q = index(line(p:), ':')
    if (q <= 0) return
    p = p + q
    tok = ''
    q = 0
    do while (p <= len(line) .and. q < 32)
      if (line(p:p) == ',' .or. line(p:p) == '}') exit
      if (line(p:p) /= ' ') then
        q = q + 1
        tok(q:q) = line(p:p)
      end if
      p = p + 1
    end do
    if (q == 0) return
    read(tok(1:q), *, iostat=ios) val
    ok = (ios == 0 .and. ieee_is_finite(val))
  end function number_after_key

  !> Publication-grade dual-panel NWP forecast verification scorecard PNG:
  !> Left panel: Anomaly Correlation Coefficient ACC(t) with 0.60 skill threshold.
  !> Right panel: RMSE(t) and Bias(t) evolution across lead steps.
  subroutine plot_verify_skill_png(path, label, units, acc, rmse, bias, n, st)
    character(len=*), intent(in) :: path, label, units
    integer, intent(in) :: n
    real(dp), intent(in) :: acc(n), rmse(n), bias(n)
    type(status_t), intent(out) :: st

    integer, parameter :: W = 1040, H = 580
    integer, parameter :: LX0 = 76, LY0 = 104, LW = 416, LH = 368
    integer, parameter :: RX0 = 576, RY0 = 104, RW = 416, RH = 368
    integer, parameter :: C_ACC(3)  = [ 64, 214, 255]
    integer, parameter :: C_THR(3)  = [248, 200,  78]
    integer, parameter :: C_RMSE(3) = [255, 146,  72]
    integer, parameter :: C_BIAS(3) = [148, 168, 255]
    integer, allocatable :: img(:, :, :)
    integer :: i, k, n_skill, n_ticks
    logical :: has_prev
    real(dp) :: acc_lo, acc_hi, err_lo, err_hi, span_e, m_acc, m_rmse, m_bias, mx_rmse, v_t
    real(sp) :: xp, yp, x_prev, y_prev, x_cur, y_cur, tw, y_thr, y_zero, frac
    character(len=128) :: hdr_s, sub_s, stat_s, t_s, u_s

    st = status_ok()
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'plot_verify_skill_png: invalid output path'); return
    end if
    if (n < 1) then
      st = status_fail(STAT_INVALID_ARG, 'plot_verify_skill_png: need at least 1 lead frame'); return
    end if

    u_s = trim(scene_sanitize_ascii(units))
    if (len_trim(u_s) == 0) u_s = '1'
    m_acc = 0.0_dp; m_rmse = 0.0_dp; m_bias = 0.0_dp; mx_rmse = 0.0_dp
    acc_lo = -0.2_dp; acc_hi = 1.0_dp
    err_lo = 0.0_dp; err_hi = 1.0e-6_dp
    n_skill = 0
    do i = 1, n
      if (ieee_is_finite(acc(i))) then
        m_acc = m_acc + acc(i)
        if (acc(i) < acc_lo) acc_lo = max(-1.0_dp, floor(acc(i) * 5.0_dp) * 0.2_dp)
        if (acc(i) >= 0.6_dp) n_skill = n_skill + 1
      end if
      if (ieee_is_finite(rmse(i))) then
        m_rmse = m_rmse + rmse(i)
        if (rmse(i) > mx_rmse) mx_rmse = rmse(i)
        if (rmse(i) > err_hi) err_hi = rmse(i)
      end if
      if (ieee_is_finite(bias(i))) then
        m_bias = m_bias + bias(i)
        if (bias(i) < err_lo) err_lo = bias(i)
        if (bias(i) > err_hi) err_hi = bias(i)
      end if
    end do
    m_acc = m_acc / real(n, dp)
    m_rmse = m_rmse / real(n, dp)
    m_bias = m_bias / real(n, dp)
    span_e = max(1.0e-6_dp, err_hi - err_lo)
    err_lo = err_lo - 0.12_dp * span_e
    err_hi = err_hi + 0.14_dp * span_e

    allocate(img(3, W, H))
    call fill_canvas(img, W, H)

    ! Header banner.
    hdr_s = 'FORECAST VERIFICATION SCORECARD : ' // trim(scene_sanitize_ascii(label))
    call draw_sdf_text(img, W, H, 30.0_sp, 18.0_sp, 16.5_sp, 0.072_sp, &
         trim(hdr_s(1:min(68, len_trim(hdr_s)))), TXT_HI, tw)
    write(sub_s, '(a,i0,a,f6.3,a,a,1x,a,a,i0,a,i0)') 'leads=', n, '   mean ACC=', m_acc, &
         '   mean RMSE=', trim(fmt_num(m_rmse)), trim(u_s), '   skill(ACC>=0.6)=', n_skill, '/', n
    call draw_sdf_text(img, W, H, 30.0_sp, 44.0_sp, 11.0_sp, 0.068_sp, trim(sub_s), TXT_MID, tw)

    ! Left Panel: ACC(t)
    call draw_sdf_text(img, W, H, real(LX0, sp), real(LY0 - 20, sp), 11.5_sp, 0.072_sp, &
         'ANOMALY CORRELATION (ACC)', C_ACC, tw)
    call draw_sdf_rrect(img, W, H, real(LX0 - 2, sp), real(LY0 - 2, sp), real(LW + 4, sp), real(LH + 4, sp), &
         5.0_sp, BG_PLOT, 1.0_sp, BD_CARD, 0.90_sp)
    do k = 0, 6
      frac = real(k, sp) / 6.0_sp
      v_t = acc_lo + real(frac, dp) * (acc_hi - acc_lo)
      yp = real(LY0 + LH, sp) - frac * real(LH, sp)
      call draw_sdf_line(img, W, H, real(LX0, sp), yp, real(LX0 + LW, sp), yp, 0.5_sp, GRID_C, 0.75_sp)
      write(t_s, '(f5.2)') v_t
      call draw_sdf_text(img, W, H, real(LX0 - 6, sp) - measure_sdf_text(trim(adjustl(t_s)), 9.5_sp), &
           yp - 4.5_sp, 9.5_sp, 0.068_sp, trim(adjustl(t_s)), TXT_MID, tw)
    end do
    ! Dashed 0.60 WMO useful-skill reference line.
    if (0.6_dp >= acc_lo .and. 0.6_dp <= acc_hi) then
      y_thr = real(LY0 + LH, sp) - real((0.6_dp - acc_lo) / (acc_hi - acc_lo), sp) * real(LH, sp)
      do k = 0, 25
        xp = real(LX0 + 4, sp) + real(k, sp) * real(LW - 8, sp) / 26.0_sp
        call draw_sdf_line(img, W, H, xp, y_thr, min(real(LX0 + LW - 4, sp), xp + 9.0_sp), y_thr, &
             1.0_sp, C_THR, 0.85_sp)
      end do
      call draw_sdf_text(img, W, H, real(LX0 + LW - 84, sp), y_thr - 13.0_sp, 9.0_sp, 0.070_sp, &
           '0.60 SKILL', C_THR, tw)
    end if
    ! ACC curve + nodes.
    has_prev = .false.
    x_prev = 0.0_sp; y_prev = 0.0_sp
    do i = 1, n
      if (.not. ieee_is_finite(acc(i))) then
        has_prev = .false.; cycle
      end if
      if (n == 1) then
        x_cur = real(LX0, sp) + 0.5_sp * real(LW, sp)
      else
        x_cur = real(LX0 + 10, sp) + real(i - 1, sp) / real(n - 1, sp) * real(LW - 20, sp)
      end if
      y_cur = real(LY0 + LH, sp) - real((max(acc_lo, min(acc_hi, acc(i))) - acc_lo) / (acc_hi - acc_lo), sp) * real(LH, sp)
      if (has_prev) then
        call draw_sdf_line(img, W, H, x_prev, y_prev, x_cur, y_cur, 1.8_sp, C_ACC, 0.96_sp)
      end if
      call draw_sdf_rrect(img, W, H, x_cur - 3.5_sp, y_cur - 3.5_sp, 7.0_sp, 7.0_sp, 3.5_sp, C_ACC, 1.0_sp, TXT_HI, 0.9_sp)
      x_prev = x_cur; y_prev = y_cur; has_prev = .true.
    end do

    ! Right Panel: RMSE(t) & Bias(t)
    call draw_sdf_text(img, W, H, real(RX0, sp), real(RY0 - 20, sp), 11.5_sp, 0.072_sp, &
         'RMSE & BIAS (' // trim(u_s) // ')', C_RMSE, tw)
    call draw_sdf_text(img, W, H, real(RX0 + RW - 118, sp), real(RY0 - 20, sp), 9.5_sp, 0.070_sp, &
         'RMSE', C_RMSE, tw)
    call draw_sdf_text(img, W, H, real(RX0 + RW - 58, sp), real(RY0 - 20, sp), 9.5_sp, 0.070_sp, &
         'BIAS', C_BIAS, tw)
    call draw_sdf_rrect(img, W, H, real(RX0 - 2, sp), real(RY0 - 2, sp), real(RW + 4, sp), real(RH + 4, sp), &
         5.0_sp, BG_PLOT, 1.0_sp, BD_CARD, 0.90_sp)
    do k = 0, 5
      frac = real(k, sp) / 5.0_sp
      v_t = err_lo + real(frac, dp) * (err_hi - err_lo)
      yp = real(RY0 + RH, sp) - frac * real(RH, sp)
      call draw_sdf_line(img, W, H, real(RX0, sp), yp, real(RX0 + RW, sp), yp, 0.5_sp, GRID_C, 0.75_sp)
      t_s = fmt_num(v_t)
      call draw_sdf_text(img, W, H, real(RX0 - 6, sp) - measure_sdf_text(trim(t_s), 9.5_sp), &
           yp - 4.5_sp, 9.5_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do
    if (0.0_dp >= err_lo .and. 0.0_dp <= err_hi) then
      y_zero = real(RY0 + RH, sp) - real((0.0_dp - err_lo) / (err_hi - err_lo), sp) * real(RH, sp)
      call draw_sdf_line(img, W, H, real(RX0, sp), y_zero, real(RX0 + RW, sp), y_zero, 0.8_sp, AXIS_C, 0.85_sp)
    end if
    ! RMSE curve + nodes.
    has_prev = .false.
    x_prev = 0.0_sp; y_prev = 0.0_sp
    do i = 1, n
      if (.not. ieee_is_finite(rmse(i))) then
        has_prev = .false.; cycle
      end if
      if (n == 1) then
        x_cur = real(RX0, sp) + 0.5_sp * real(RW, sp)
      else
        x_cur = real(RX0 + 10, sp) + real(i - 1, sp) / real(n - 1, sp) * real(RW - 20, sp)
      end if
      y_cur = real(RY0 + RH, sp) - real((rmse(i) - err_lo) / (err_hi - err_lo), sp) * real(RH, sp)
      if (has_prev) then
        call draw_sdf_line(img, W, H, x_prev, y_prev, x_cur, y_cur, 1.8_sp, C_RMSE, 0.96_sp)
      end if
      call draw_sdf_rrect(img, W, H, x_cur - 3.5_sp, y_cur - 3.5_sp, 7.0_sp, 7.0_sp, 3.5_sp, C_RMSE, 1.0_sp, TXT_HI, 0.9_sp)
      x_prev = x_cur; y_prev = y_cur; has_prev = .true.
    end do
    ! Bias curve + nodes.
    has_prev = .false.
    x_prev = 0.0_sp; y_prev = 0.0_sp
    do i = 1, n
      if (.not. ieee_is_finite(bias(i))) then
        has_prev = .false.; cycle
      end if
      if (n == 1) then
        x_cur = real(RX0, sp) + 0.5_sp * real(RW, sp)
      else
        x_cur = real(RX0 + 10, sp) + real(i - 1, sp) / real(n - 1, sp) * real(RW - 20, sp)
      end if
      y_cur = real(RY0 + RH, sp) - real((bias(i) - err_lo) / (err_hi - err_lo), sp) * real(RH, sp)
      if (has_prev) then
        call draw_sdf_line(img, W, H, x_prev, y_prev, x_cur, y_cur, 1.5_sp, C_BIAS, 0.92_sp)
      end if
      call draw_sdf_rrect(img, W, H, x_cur - 2.8_sp, y_cur - 2.8_sp, 5.6_sp, 5.6_sp, 2.8_sp, C_BIAS, 1.0_sp, TXT_HI, 0.8_sp)
      x_prev = x_cur; y_prev = y_cur; has_prev = .true.
    end do

    ! X-axis lead ticks for both panels.
    n_ticks = min(n, 6)
    do k = 1, n_ticks
      if (n_ticks == 1) then
        i = 1; frac = 0.5_sp
      else
        i = 1 + nint(real(k - 1, dp) / real(n_ticks - 1, dp) * real(n - 1, dp))
        frac = real(i - 1, sp) / real(max(1, n - 1), sp)
      end if
      write(t_s, '(a,i0)') 'T', i
      xp = real(LX0 + 10, sp) + frac * real(LW - 20, sp)
      call draw_sdf_text(img, W, H, xp - 0.5_sp * measure_sdf_text(trim(t_s), 9.5_sp), &
           real(LY0 + LH + 9, sp), 9.5_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
      xp = real(RX0 + 10, sp) + frac * real(RW - 20, sp)
      call draw_sdf_text(img, W, H, xp - 0.5_sp * measure_sdf_text(trim(t_s), 9.5_sp), &
           real(RY0 + RH + 9, sp), 9.5_sp, 0.068_sp, trim(t_s), TXT_MID, tw)
    end do

    ! Bottom summary strip.
    call draw_sdf_rrect(img, W, H, 28.0_sp, real(H - 68, sp), real(W - 56, sp), 44.0_sp, &
         6.0_sp, BG_CARD, 0.96_sp, BD_CARD, 0.85_sp)
    write(t_s, '(f6.3)') acc(n)
    write(stat_s, '(a,f6.3,a,i0,a,a,a,a,a,a,1x,a)') 'ACC(T1)=', acc(1), '   ACC(T', n, ')=', trim(adjustl(t_s)), &
         '   max RMSE=', trim(fmt_num(mx_rmse)), '   mean Bias=', trim(fmt_num(m_bias)), trim(u_s)
    call draw_sdf_text(img, W, H, 44.0_sp, real(H - 51, sp), 11.0_sp, 0.068_sp, trim(stat_s), TXT_HI, tw)

    call write_rgb_png(trim(path), img, W, H, st, &
         description='swirltran NWP forecast verification scorecard: ' // trim(label))
    deallocate(img)
  end subroutine plot_verify_skill_png

end module swirltran_plot
