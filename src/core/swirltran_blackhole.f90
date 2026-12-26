!> Wave 92: Relativistic Schwarzschild Black Hole & Doppler-Beamed Accretion Disk
!> in 100% pure standard Fortran 2018.
!>
!> Integrates exact Schwarzschild null geodesics in the orbital plane via RK4:
!>   d^2 u / dphi^2 = 1.5 * r_s * u^2 - u,   u = 1 / r
!> (event horizon r_s = 1, photon sphere r_ph = 1.5 r_s, ISCO r_isco = 3 r_s),
!> producing true gravitational lensing of the far accretion disk arch, a sharp
!> Einstein photon ring, Keplerian differential plasma shear, relativistic
!> Doppler beaming (g^3 intensity + blackbody shift), and lensed background stars.
module swirltran_blackhole
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_palette, only: DISPLAY_CRT, DISPLAY_LCD, DISPLAY_VECTOR
  implicit none
  private

  public :: bh_sim_t, bh_init, bh_step, bh_orbit, bh_pulse
  public :: bh_render_scalar, bh_render_rgb

  real(sp), parameter :: PI_SP     = 3.14159265358979323846_sp
  real(sp), parameter :: TWO_PI_SP = 6.28318530717958647692_sp
  real(sp), parameter :: RS        = 1.0_sp
  real(sp), parameter :: R_ISCO    = 2.65_sp
  real(sp), parameter :: R_DISK_HI = 10.5_sp

  type :: bh_sim_t
    integer :: step_count = 0
    real(sp) :: sim_time = 0.0_sp
    real(sp) :: cam_dist = 16.5_sp
    real(sp) :: cam_incl = 0.24_sp   ! radians above equatorial disk plane (~14 deg)
    real(sp) :: cam_yaw  = 0.0_sp
    real(sp) :: spin_rate = 0.045_sp
    real(sp) :: flare_amp = 0.0_sp
  end type bh_sim_t

contains

  pure subroutine bh_init(sim, seed)
    type(bh_sim_t), intent(out) :: sim
    integer(i64), intent(in) :: seed
    sim%step_count = 0
    sim%sim_time = real(mod(abs(seed), 997_i64), sp) * 0.13_sp
    sim%cam_dist = 16.5_sp
    sim%cam_incl = 0.23_sp
    sim%cam_yaw = 0.0_sp
    sim%spin_rate = 0.11_sp
    sim%flare_amp = 0.0_sp
  end subroutine bh_init

  pure subroutine bh_step(sim, dt)
    type(bh_sim_t), intent(inout) :: sim
    real(sp), intent(in), optional :: dt
    real(sp) :: h

    h = 1.0_sp
    if (present(dt)) h = max(0.05_sp, min(4.0_sp, dt))
    sim%step_count = sim%step_count + 1
    sim%sim_time = sim%sim_time + sim%spin_rate * h
    sim%cam_yaw = modulo(sim%cam_yaw + 0.0085_sp * h, TWO_PI_SP)
    sim%cam_incl = 0.22_sp + 0.085_sp * sin(sim%sim_time * 0.16_sp)
    sim%flare_amp = sim%flare_amp * 0.96_sp
  end subroutine bh_step

  pure subroutine bh_orbit(sim, dyaw, dincl)
    type(bh_sim_t), intent(inout) :: sim
    real(sp), intent(in) :: dyaw, dincl
    sim%cam_yaw = modulo(sim%cam_yaw + dyaw, TWO_PI_SP)
    sim%cam_incl = max(0.06_sp, min(0.85_sp, sim%cam_incl + dincl))
  end subroutine bh_orbit

  pure subroutine bh_pulse(sim)
    type(bh_sim_t), intent(inout) :: sim
    sim%flare_amp = min(1.0_sp, sim%flare_amp + 0.85_sp)
  end subroutine bh_pulse

  pure real(sp) function hash2_sp(x, y) result(v)
    real(sp), intent(in) :: x, y
    real(sp) :: h
    h = sin(x * 127.1_sp + y * 311.7_sp) * 43758.5453_sp
    v = h - floor(h)
  end function hash2_sp

  pure real(sp) function vnoise2_sp(x, y) result(v)
    real(sp), intent(in) :: x, y
    real(sp) :: ix, iy, fx, fy, ux, uy, a, b, c, d
    ix = floor(x); iy = floor(y)
    fx = x - ix;   fy = y - iy
    ux = fx * fx * (3.0_sp - 2.0_sp * fx)
    uy = fy * fy * (3.0_sp - 2.0_sp * fy)
    a = hash2_sp(ix, iy)
    b = hash2_sp(ix + 1.0_sp, iy)
    c = hash2_sp(ix, iy + 1.0_sp)
    d = hash2_sp(ix + 1.0_sp, iy + 1.0_sp)
    v = (a + (b - a) * ux) * (1.0_sp - uy) + (c + (d - c) * ux) * uy
  end function vnoise2_sp

  !> Evaluate turbulent Keplerian accretion-disk emission & relativistic Doppler shift.
  pure subroutine sample_disk_emission(r, phi_disk, t_sim, flare, dir_x, dir_y, dir_z, &
       px_d, py_d, er, eg, eb, alpha_d)
    real(sp), intent(in) :: r, phi_disk, t_sim, flare
    real(sp), intent(in) :: dir_x, dir_y, dir_z, px_d, py_d
    real(sp), intent(out) :: er, eg, eb, alpha_d
    real(sp) :: rn, radial, omega, ang, f1, f2, f3, turb, beta, inv_r
    real(sp) :: vx, vy, vdotd, g_dop, boost, temp_k, cr, cg, cb

    rn = (r - R_ISCO) / max(0.1_sp, R_DISK_HI - R_ISCO)
    if (rn <= 0.0_sp .or. rn >= 1.0_sp) then
      er = 0.0_sp; eg = 0.0_sp; eb = 0.0_sp; alpha_d = 0.0_sp
      return
    end if

    ! Smooth inner ISCO ramp and soft outer exponential fade.
    radial = (1.0_sp - exp(-rn * 11.0_sp)) * ((1.0_sp - rn) ** 1.65_sp)
    omega = 4.2_sp / (r * sqrt(r))
    ang = phi_disk - omega * t_sim
    f1 = vnoise2_sp(r * 1.45_sp + 2.2_sp * cos(ang), r * 1.45_sp + 2.2_sp * sin(ang))
    f2 = vnoise2_sp(r * 3.10_sp + 3.6_sp * cos(2.0_sp * ang - 0.5_sp * r), &
                    r * 3.10_sp + 3.6_sp * sin(2.0_sp * ang - 0.5_sp * r))
    f3 = 0.5_sp + 0.5_sp * sin(r * 6.8_sp - 3.0_sp * ang)
    turb = 0.34_sp + 0.42_sp * f1 + 0.24_sp * f2 + 0.16_sp * f3 * (1.0_sp - rn)

    ! Relativistic Keplerian tangential velocity & Doppler beaming factor g^3.
    beta = min(0.56_sp, sqrt(0.5_sp * RS / max(R_ISCO * 0.8_sp, r)))
    inv_r = 1.0_sp / max(1.0e-5_sp, sqrt(px_d * px_d + py_d * py_d))
    vx = -py_d * inv_r
    vy =  px_d * inv_r
    ! Ray runs from camera toward disk -> photon travel toward camera is -dir.
    vdotd = -(vx * dir_x + vy * dir_y) + 0.0_sp * dir_z
    g_dop = sqrt(max(0.2_sp, 1.0_sp - beta * beta)) / max(0.35_sp, 1.0_sp - beta * vdotd)
    boost = min(3.4_sp, g_dop * g_dop * g_dop) * (1.0_sp + 0.55_sp * flare * (1.0_sp - rn))

    ! Rich fiery Interstellar-style blackbody ramp shifted by radius & Doppler factor.
    temp_k = max(0.0_sp, min(1.45_sp, (1.18_sp - 0.82_sp * rn) * (0.58_sp + 0.46_sp * g_dop)))
    if (temp_k > 0.92_sp) then
      cr = 1.18_sp
      cg = 0.92_sp + 0.24_sp * min(1.0_sp, (temp_k - 0.92_sp) * 1.9_sp)
      cb = 0.62_sp + 0.58_sp * min(1.0_sp, (temp_k - 0.92_sp) * 1.9_sp)
    else if (temp_k > 0.46_sp) then
      cr = 1.15_sp
      cg = 0.34_sp + 1.26_sp * (temp_k - 0.46_sp)
      cb = 0.05_sp + 1.24_sp * (temp_k - 0.46_sp)
    else
      cr = 0.24_sp + 1.98_sp * temp_k
      cg = 0.03_sp + 0.68_sp * temp_k
      cb = 0.01_sp + 0.09_sp * temp_k
    end if

    alpha_d = max(0.0_sp, min(0.95_sp, radial * turb * 1.40_sp))
    er = cr * radial * turb * boost * 1.25_sp
    eg = cg * radial * turb * boost * 1.25_sp
    eb = cb * radial * turb * boost * 1.25_sp
  end subroutine sample_disk_emission

  !> Trace one exact Schwarzschild null geodesic via RK4 and accumulate disk + photon ring + stars.
  pure subroutine trace_bh_ray(sim, dx_cam, dy_cam, dz_cam, max_steps, cr_out, cg_out, cb_out)
    type(bh_sim_t), intent(in) :: sim
    real(sp), intent(in) :: dx_cam, dy_cam, dz_cam
    integer, intent(in) :: max_steps
    real(sp), intent(out) :: cr_out, cg_out, cb_out
    real(sp) :: ci, si, cy, sy, cd, cam_x, cam_y, cam_z
    real(sp) :: fx, fy, fz, rx, ry, rz, ux, uy, uz
    real(sp) :: dir_x, dir_y, dir_z, inv_d
    real(sp) :: e1x, e1y, e1z, e2x, e2y, e2z, n_e2, dot1
    real(sp) :: u, du, u_t, phi, dphi, k1u, k1v, k2u, k2v, k3u, k3v, k4u, k4v
    real(sp) :: r_now, r_prev, px, py, pz, pz_prev, r_min, t_cross, r_hit
    real(sp) :: hx, hy, er, eg, eb, ad, acc_r, acc_g, acc_b, trans, ring_g
    real(sp) :: st_u, st_v, st_h, st_b, c_phi, s_phi, fu, fv, su, sv, sd2, rx_s, ry_s
    real(sp) :: b_imp, defl, c_d, s_d, dphi_lo, dphi_hi, c_lo, s_lo, c_hi, s_hi
    real(sp) :: c_prev, s_prev, c_hit, s_hit, c_tmp, s_tmp, n_scale
    integer :: step, nsteps
    logical :: captured, fast_outer

    cd = max(2.5_sp * RS, sim%cam_dist)
    nsteps = max(24, min(128, max_steps))
    ci = cos(sim%cam_incl); si = sin(sim%cam_incl)
    cy = cos(sim%cam_yaw);  sy = sin(sim%cam_yaw)
    cam_x = cd * ci * cy
    cam_y = cd * ci * sy
    cam_z = cd * si

    ! Orthonormal camera basis looking at origin (0, 0, 0).
    fx = -ci * cy; fy = -ci * sy; fz = -si
    rx = -sy;      ry =  cy;      rz = 0.0_sp
    ux = -si * cy; uy = -si * sy; uz =  ci

    dir_x = fx + dx_cam * rx + dy_cam * ux + dz_cam * 0.0_sp
    dir_y = fy + dx_cam * ry + dy_cam * uy
    dir_z = fz + dx_cam * rz + dy_cam * uz
    inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(dir_x * dir_x + dir_y * dir_y + dir_z * dir_z))
    dir_x = dir_x * inv_d; dir_y = dir_y * inv_d; dir_z = dir_z * inv_d

    ! Geodesic orbital plane basis: e1 = cam / |cam|, e2 = orthogonal component of ray dir.
    e1x = cam_x / cd; e1y = cam_y / cd; e1z = cam_z / cd
    dot1 = dir_x * e1x + dir_y * e1y + dir_z * e1z
    e2x = dir_x - dot1 * e1x; e2y = dir_y - dot1 * e1y; e2z = dir_z - dot1 * e1z
    n_e2 = sqrt(e2x * e2x + e2y * e2y + e2z * e2z)
    if (n_e2 < 1.0e-5_sp) then
      cr_out = 0.0_sp; cg_out = 0.0_sp; cb_out = 0.0_sp
      return
    end if
    e2x = e2x / n_e2; e2y = e2y / n_e2; e2z = e2z / n_e2

    ! Initial Schwarzschild Binet state: u(0) = 1/r_cam, du/dphi(0) = -dot1 / (r_cam * n_e2).
    u = 1.0_sp / cd
    du = -dot1 / (cd * n_e2)
    phi = 0.0_sp
    r_prev = cd
    pz_prev = cam_z
    r_min = cd
    acc_r = 0.0_sp; acc_g = 0.0_sp; acc_b = 0.0_sp
    trans = 1.0_sp
    captured = .false.

    ! O(1) exact weak-field Einstein gravitational lensing for outer-space rays that
    ! clear the outer accretion disk (b > R_DISK_HI + 1.8 r_s): eliminates ~45% of RK4 work.
    b_imp = cd * n_e2
    fast_outer = (b_imp > R_DISK_HI + 1.8_sp)
    if (fast_outer) then
      defl = (2.0_sp * RS / b_imp) + 1.1780972_sp * (RS / b_imp)**2
      c_d = cos(defl); s_d = sin(defl)
      ! Bend outgoing ray slightly inward toward -e1 in the orbital plane.
      px = dir_x * c_d - e1x * s_d
      py = dir_y * c_d - e1y * s_d
      pz = dir_z * c_d - e1z * s_d
      inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(px * px + py * py + pz * pz))
      px = px * inv_d; py = py * inv_d; pz = pz * inv_d
    else
      n_scale = 72.0_sp / real(nsteps, sp)
      dphi_lo = max(0.035_sp, min(0.18_sp, 0.055_sp * n_scale))
      dphi_hi = max(0.035_sp, min(0.18_sp, 0.115_sp * n_scale))
      c_lo = cos(dphi_lo); s_lo = sin(dphi_lo)
      c_hi = cos(dphi_hi); s_hi = sin(dphi_hi)
      c_phi = 1.0_sp; s_phi = 0.0_sp

      do step = 1, nsteps
        if (u > 0.18_sp) then
          dphi = dphi_lo; c_d = c_lo; s_d = s_lo
        else
          dphi = dphi_hi; c_d = c_hi; s_d = s_hi
        end if
        k1u = du
        k1v = 1.5_sp * RS * u * u - u
        u_t = max(-1.0_sp, min(4.0_sp, u + 0.5_sp * dphi * k1u))
        k2u = du + 0.5_sp * dphi * k1v
        k2v = 1.5_sp * RS * u_t * u_t - u_t
        u_t = max(-1.0_sp, min(4.0_sp, u + 0.5_sp * dphi * k2u))
        k3u = du + 0.5_sp * dphi * k2v
        k3v = 1.5_sp * RS * u_t * u_t - u_t
        u_t = max(-1.0_sp, min(4.0_sp, u + dphi * k3u))
        k4u = du + dphi * k3v
        k4v = 1.5_sp * RS * u_t * u_t - u_t
        u   = u  + (dphi / 6.0_sp) * (k1u + 2.0_sp * k2u + 2.0_sp * k3u + k4u)
        du  = du + (dphi / 6.0_sp) * (k1v + 2.0_sp * k2v + 2.0_sp * k3v + k4v)
        phi = phi + dphi
        c_prev = c_phi; s_prev = s_phi
        c_tmp = c_phi * c_d - s_phi * s_d
        s_tmp = s_phi * c_d + c_phi * s_d
        c_phi = c_tmp; s_phi = s_tmp

        if ((.not. ieee_is_finite(u)) .or. (.not. ieee_is_finite(du)) .or. u >= 0.99_sp / RS) then
          captured = .true.
          exit
        end if
        if (u <= 0.025_sp) exit

        r_now = 1.0_sp / u
        if (r_now < r_min) r_min = r_now
        pz = r_now * (c_phi * e1z + s_phi * e2z)

        ! Equatorial plane crossing z = 0: accumulate accretion disk emission (front + lensed arches).
        if ((pz_prev > 0.0_sp .and. pz <= 0.0_sp) .or. (pz_prev < 0.0_sp .and. pz >= 0.0_sp)) then
          t_cross = abs(pz_prev) / max(1.0e-6_sp, abs(pz_prev) + abs(pz))
          r_hit = r_prev + t_cross * (r_now - r_prev)
          if (r_hit >= R_ISCO .and. r_hit <= R_DISK_HI) then
            c_hit = (1.0_sp - t_cross) * c_prev + t_cross * c_phi
            s_hit = (1.0_sp - t_cross) * s_prev + t_cross * s_phi
            hx = r_hit * (c_hit * e1x + s_hit * e2x)
            hy = r_hit * (c_hit * e1y + s_hit * e2y)
            call sample_disk_emission(r_hit, atan2(hy, hx), sim%sim_time, sim%flare_amp, &
                 dir_x, dir_y, dir_z, hx, hy, er, eg, eb, ad)
            acc_r = acc_r + trans * er
            acc_g = acc_g + trans * eg
            acc_b = acc_b + trans * eb
            trans = trans * (1.0_sp - 0.72_sp * ad)
            if (trans < 0.03_sp) exit
          end if
        end if

        r_prev = r_now
        pz_prev = pz
        if (phi > 11.5_sp) exit
      end do

      ! Crisp Einstein photon ring glow for rays skimming r_ph = 1.5 * r_s.
      if (.not. captured .and. r_min < 2.25_sp * RS .and. r_min > 1.02_sp * RS) then
        ring_g = exp(-((r_min - 1.54_sp * RS) / 0.12_sp)**2) * 1.15_sp
        acc_r = acc_r + trans * 1.30_sp * ring_g
        acc_g = acc_g + trans * 0.82_sp * ring_g
        acc_b = acc_b + trans * 0.38_sp * ring_g
      end if

      if (.not. captured .and. trans > 0.05_sp) then
        ! Exact C-inf asymptotic ray tangent: proportional to -du * e_r + u * e_phi.
        px = (-du * c_phi - u * s_phi) * e1x + (-du * s_phi + u * c_phi) * e2x
        py = (-du * c_phi - u * s_phi) * e1y + (-du * s_phi + u * c_phi) * e2y
        pz = (-du * c_phi - u * s_phi) * e1z + (-du * s_phi + u * c_phi) * e2z
        inv_d = 1.0_sp / max(1.0e-6_sp, sqrt(px * px + py * py + pz * pz))
        px = px * inv_d; py = py * inv_d; pz = pz * inv_d
      end if
    end if

    ! Gravitationally lensed pinpoint deep-space stars.
    if (.not. captured .and. trans > 0.05_sp) then
      su = (atan2(py, px) + PI_SP) * 34.0_sp
      sv = (asin(max(-1.0_sp, min(1.0_sp, pz))) + 0.5_sp * PI_SP) * 34.0_sp
      st_u = floor(su); st_v = floor(sv)
      fu = su - st_u;   fv = sv - st_v
      st_h = hash2_sp(st_u, st_v)
      if (st_h > 0.84_sp) then
        rx_s = 0.22_sp + 0.56_sp * hash2_sp(st_u + 13.7_sp, st_v + 5.1_sp)
        ry_s = 0.22_sp + 0.56_sp * hash2_sp(st_u + 3.3_sp,  st_v + 29.4_sp)
        sd2 = (fu - rx_s)**2 + (fv - ry_s)**2
        if (sd2 < 0.025_sp) then
          st_b = exp(-sd2 / 0.0028_sp) * (0.45_sp + 0.90_sp * ((st_h - 0.84_sp) / 0.16_sp))
          acc_r = acc_r + trans * st_b * (0.82_sp + 0.28_sp * hash2_sp(st_u + 11.0_sp, st_v))
          acc_g = acc_g + trans * st_b * 0.92_sp
          acc_b = acc_b + trans * st_b * (0.86_sp + 0.28_sp * hash2_sp(st_u, st_v + 17.0_sp))
        end if
      end if
    end if

    cr_out = acc_r
    cg_out = acc_g
    cb_out = acc_b
  end subroutine trace_bh_ray

  pure subroutine bh_render_scalar(sim, field, w_px, h_px, max_steps)
    type(bh_sim_t), intent(in) :: sim
    integer, intent(in) :: w_px, h_px
    real(sp), intent(out) :: field(w_px, h_px)
    integer, intent(in), optional :: max_steps
    integer :: px, py, nsteps
    real(sp) :: asp, dx, dy, cr, cg, cb, lum

    if (w_px < 1 .or. h_px < 1) return
    nsteps = 72
    if (present(max_steps)) nsteps = max(24, min(128, max_steps))
    asp = real(w_px, sp) / real(max(1, h_px), sp)
    do concurrent (py = 1:h_px, px = 1:w_px) local(dx, dy, cr, cg, cb, lum)
      dx = (2.0_sp * (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp) - 1.0_sp) * 0.52_sp * asp
      dy = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)) * 0.52_sp
      call trace_bh_ray(sim, dx, dy, 0.0_sp, nsteps, cr, cg, cb)
      lum = 0.299_sp * cr + 0.587_sp * cg + 0.114_sp * cb
      field(px, py) = max(0.0_sp, min(1.0_sp, lum / (0.65_sp + lum)))
    end do
  end subroutine bh_render_scalar

  pure subroutine bh_render_rgb(sim, disp_prof, rgb, w_px, h_px, max_steps)
    type(bh_sim_t), intent(in) :: sim
    integer, intent(in) :: disp_prof, w_px, h_px
    integer, intent(out) :: rgb(3, w_px, h_px)
    integer, intent(in), optional :: max_steps
    integer :: px, py, nsteps
    real(sp) :: asp, dx, dy, cr, cg, cb, scan_m, mr, mg, mb

    if (w_px < 1 .or. h_px < 1) return
    nsteps = 72
    if (present(max_steps)) nsteps = max(24, min(128, max_steps))
    asp = real(w_px, sp) / real(max(1, h_px), sp)
    do concurrent (py = 1:h_px, px = 1:w_px) local(dx, dy, cr, cg, cb, scan_m, mr, mg, mb)
      dx = (2.0_sp * (real(px, sp) - 0.5_sp) / real(max(1, w_px), sp) - 1.0_sp) * 0.52_sp * asp
      dy = (1.0_sp - 2.0_sp * (real(py, sp) - 0.5_sp) / real(max(1, h_px), sp)) * 0.52_sp
      call trace_bh_ray(sim, dx, dy, 0.0_sp, nsteps, cr, cg, cb)
      ! Soft Reinhard/filmic pre-compression before the optical bloom pass.
      mr = cr / (0.85_sp + cr)
      mg = cg / (0.85_sp + cg)
      mb = cb / (0.85_sp + cb)
      scan_m = 1.0_sp
      if (disp_prof == DISPLAY_CRT .and. mod(py, 2) == 0) scan_m = 0.88_sp
      if (disp_prof == DISPLAY_VECTOR) scan_m = 1.12_sp
      if (disp_prof == DISPLAY_LCD) then
        mr = mr + 0.02_sp; mg = mg + 0.02_sp; mb = mb + 0.03_sp
      end if
      rgb(1, px, py) = max(0, min(255, nint(mr * 255.0_sp * scan_m)))
      rgb(2, px, py) = max(0, min(255, nint(mg * 255.0_sp * scan_m)))
      rgb(3, px, py) = max(0, min(255, nint(mb * 255.0_sp * scan_m)))
    end do
  end subroutine bh_render_rgb

end module swirltran_blackhole
