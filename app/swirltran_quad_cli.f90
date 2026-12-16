!> Wave 55: Simultaneous 4-PDE Quad-Physics Command Wall (`swirltran quad`).
!>
!> Pure standard Fortran 2018. Supports three live switchable walls (key: `m`
!> or `--quad-mode flagship|3d|classic`):
!>   1. Flagship (default): Blue Marble Earth + 3D D3Q19 Vortex Rings +
!>      Mach-3 Compressible Euler Bow Shock + 2.5D Flux-CT MHD Orszag-Tang.
!>   2. 3D/Baroclinic (`--quad-mode 3d`): 2-Layer Baroclinic Earth Cyclogenesis +
!>      3D D3Q19 Q-Criterion Turbulence + 3D Euler Sedov-Taylor Blast +
!>      2.5D Flux-CT MHD Orszag-Tang.
!>   3. Classic (`--quad-mode classic`): Jupiter GRS + Gulf Stream Double-Gyre +
!>      Rayleigh-Taylor Plumes + Kelvin-Helmholtz Billows.
module swirltran_quad_cli
  use, intrinsic :: iso_fortran_env, only: output_unit, error_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: palette_lut_t, palette_init, quantize_level, &
       THEME_AMBER, THEME_THERMAL, THEME_P31, THEME_ICE
  use swirltran_png, only: write_quad_showcase_png, write_quad_rgb_showcase_png
  use swirltran_particles, only: particle_cloud_t, particles_init, particles_destroy, &
       particles_step_psi, particles_splat
  use swirltran_jupiter, only: jupiter_sim_t, jupiter_init, jupiter_destroy, &
       jupiter_init_great_red_spot, jupiter_step, jupiter_display_field
  use swirltran_gyre, only: gyre_sim_t, gyre_init, gyre_destroy, &
       gyre_init_double_gyre, gyre_step, gyre_display_field, GYRE_VIEW_JET
  use swirltran_rt, only: rt_sim_t, rt_init, rt_destroy, rt_init_multimode, &
       rt_step, rt_display_field
  use swirltran_kh, only: kh_sim_t, kh_init, kh_destroy, kh_init_shear, &
       kh_step, kh_display_field
  use swirltran_earth, only: earth_sim_t, earth_init, earth_destroy, earth_set_utc, &
       earth_set_camera, earth_enable_prognostic, earth_step, earth_render_rgb, &
       EARTH_LAYER_TEMP
  use swirltran_3d, only: fluid3d_sim_t, fluid3d_init, fluid3d_destroy, &
       fluid3d_init_vortex_rings, fluid3d_init_taylor_green, fluid3d_set_view, &
       fluid3d_step, fluid3d_render_rgb, FLUID3D_BC_PERIODIC, FLUID3D_VIEW_QCRIT
  use swirltran_euler, only: euler_sim_t, euler_init, euler_destroy, &
       euler_init_bow_shock, euler_step, euler_render_rgb, &
       EULER_BC_SUPERSONIC_IN, EULER_BC_WALL
  use swirltran_euler3d, only: euler3d_sim_t, euler3d_init, euler3d_destroy, &
       euler3d_init_blast, euler3d_step, euler3d_render_rgb, EULER3D_BC_OUTFLOW
  use swirltran_mhd, only: mhd_sim_t, mhd_init, mhd_destroy, mhd_init_orszag_tang, &
       mhd_step, mhd_render_rgb, MHD_BC_PERIODIC
  use swirltran_ansi, only: MODE_PLAIN, MODE_256
  use swirltran_gfx, only: GFX_SEXTANT, GFX_SIXEL, GFX_KITTY, &
       gfx_build_kitty_png, gfx_build_sixel, gfx_build_sextant_frame, gfx_write_bytes
  use swirltran_render, only: renderer_t, renderer_init, renderer_destroy, &
       renderer_build_rgb_frame, renderer_write_frame, renderer_adapt_bandwidth
  use swirltran_tty, only: EV_KEY, KEY_ESC, KEY_SPACE, tty_state_t, tty_event_t, &
       tty_query_size, tty_enter_display, tty_enter_raw, tty_poll_event, tty_restore
  use swirltran_cli_util, only: to_lower_str
  implicit none
  private

  integer, parameter :: QUAD_FLAGSHIP = 1
  integer, parameter :: QUAD_3D       = 2
  integer, parameter :: QUAD_CLASSIC  = 3

  public :: run_quad_cli

contains

  subroutine run_quad_cli(quad_mode_arg, color_mode, req_w, req_h, target_fps, dur_sec, &
       nframes_opt, sync_on, skip_alt, is_headless, live_keys, cap_path, &
       size_set, seconds_set, hud_set, show_hud, hysteresis, quant_step, &
       dither_on, dither_set, display_prof, gfx_proto)
    character(len=*), intent(in) :: quad_mode_arg, cap_path
    integer, intent(in) :: color_mode, req_w, req_h, target_fps, dur_sec, nframes_opt
    integer, intent(in) :: hysteresis, quant_step, display_prof, gfx_proto
    logical, intent(in) :: sync_on, skip_alt, is_headless, live_keys
    logical, intent(in) :: size_set, seconds_set, hud_set, show_hud, dither_on, dither_set

    integer :: pw, ph, nsteps, f, i, j, total_w, total_h, sub, qmode, glen
    integer :: idx_t, div_col(3), q_hud_awake, term_c, term_r
    type(jupiter_sim_t) :: jup
    type(gyre_sim_t) :: gyr
    type(rt_sim_t) :: rts
    type(kh_sim_t) :: khs
    type(particle_cloud_t) :: pc_j, pc_g
    type(earth_sim_t) :: q_earth, q_baro
    type(fluid3d_sim_t) :: q_3d, q_qcrit
    type(euler_sim_t) :: q_euler
    type(euler3d_sim_t) :: q_eu3d
    type(mhd_sim_t) :: q_mhd, q_mhd3d
    type(palette_lut_t) :: lut1, lut2, lut3, lut4
    type(renderer_t) :: qrend
    type(tty_state_t) :: tty
    type(tty_event_t) :: ev
    type(status_t) :: rst, tty_st
    real(sp), allocatable :: f1(:, :), f2(:, :), f3(:, :), f4(:, :)
    integer, allocatable :: qrgb(:, :, :), pr1(:, :, :), pr2(:, :, :), pr3(:, :, :), pr4(:, :, :)
    character(len=:), allocatable :: gbuf
    character(len=144) :: footer_s
    character(len=24) :: mode_lbl
    character(len=16) :: mcups_s, qlow
    integer(i64) :: c_rate, c_t0, c_now, c_target, c_w0, c_w1, dt_ticks
    real(dp) :: elapsed_s, fps_now, mcups_est, target_dt_s
    real(sp) :: write_ms
    logical :: paused, do_step, quit_now, is_cont, q_hud_auto, q_hud_pin, tfound, skip_render
    logical :: flagship_init, mode3d_init, classic_init

    qlow = trim(to_lower_str(quad_mode_arg))
    if (trim(qlow) == 'classic') then
      qmode = QUAD_CLASSIC
    else if (trim(qlow) == '3d' .or. trim(qlow) == 'baroclinic' .or. trim(qlow) == 'volumetric') then
      qmode = QUAD_3D
    else
      qmode = QUAD_FLAGSHIP
    end if
    flagship_init = .false.; mode3d_init = .false.; classic_init = .false.

    pw = max(32, min(160, (req_w / 2) - mod(req_w / 2, 2)))
    ph = max(24, min(96, (req_h / 2) - mod(req_h / 2, 2)))
    if ((.not. is_headless) .and. color_mode /= MODE_PLAIN .and. (.not. size_set)) then
      call tty_query_size(term_c, term_r, tfound)
      if (tfound .and. term_c >= 65 .and. term_r >= 20) then
        pw = max(32, min(160, ((term_c - 1) / 2) - mod((term_c - 1) / 2, 2)))
        ph = max(24, min(96, (term_r - 3) - mod(term_r - 3, 2)))
      end if
    end if
    if (len_trim(cap_path) > 0 .and. (is_headless .or. nframes_opt > 0)) then
      pw = 160; ph = 96
    end if

    call palette_init(lut1, THEME_AMBER, rst)
    call palette_init(lut2, THEME_THERMAL, rst)
    call palette_init(lut3, THEME_P31, rst)
    call palette_init(lut4, THEME_ICE, rst)
    allocate(f1(pw, ph), f2(pw, ph), f3(pw, ph), f4(pw, ph))
    allocate(pr1(3, pw, ph), pr2(3, pw, ph), pr3(3, pw, ph), pr4(3, pw, ph))

    call ensure_quad_mode_init(qmode, len_trim(cap_path) > 0, pw, ph, &
         q_earth, q_3d, q_euler, q_mhd, flagship_init, &
         q_baro, q_qcrit, q_eu3d, q_mhd3d, mode3d_init, &
         jup, gyr, rts, khs, pc_j, pc_g, f1, f2, f3, f4, classic_init, rst)
    if (.not. status_is_ok(rst)) then
      write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
    end if

    is_cont = (.not. is_headless) .and. (.not. seconds_set) .and. (nframes_opt <= 0) .and. &
              (len_trim(cap_path) == 0) .and. (color_mode /= MODE_PLAIN)
    if (nframes_opt > 0) then
      nsteps = nframes_opt
    else if (len_trim(cap_path) > 0 .or. is_headless) then
      nsteps = merge(15, 6, qmode == QUAD_CLASSIC)
    else
      nsteps = max(1, target_fps * dur_sec)
    end if

    if (.not. is_headless .and. color_mode /= MODE_PLAIN) then
      call tty_enter_display(tty, output_unit, color_mode, .not. skip_alt)
      if (live_keys) call tty_enter_raw(tty, tty_st)
      if (is_cont .and. (.not. tty%raw_active)) is_cont = .false.
    end if

    total_w = 2 * pw + 1
    total_h = 2 * ph + 2
    allocate(qrgb(3, total_w, total_h))
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) then
      call renderer_init(qrend, total_w, total_h, color_mode, THEME_AMBER, rst, &
           use_sync=sync_on, hysteresis=hysteresis, quant_step=quant_step, &
           dither=merge(dither_on, color_mode == MODE_256, dither_set))
      if (.not. status_is_ok(rst)) then
        call tty_restore(tty, output_unit)
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
    end if

    call system_clock(c_t0, c_rate)
    if (c_rate <= 0_i64) c_rate = 1000_i64
    target_dt_s = 1.0_dp / real(max(1, target_fps), dp)
    dt_ticks = max(1_i64, nint(target_dt_s * real(c_rate, dp), i64))
    c_target = c_t0
    div_col = [48, 54, 68]
    paused = .false.; quit_now = .false.; skip_render = .false.; f = 0
    q_hud_auto = .not. hud_set
    q_hud_pin = hud_set .and. show_hud
    q_hud_awake = max(60, 4 * target_fps)

    do while ((is_cont .or. f < nsteps) .and. (.not. quit_now))
      do_step = .false.
      if (live_keys .and. tty%raw_active .and. (.not. is_headless)) then
        do
          call tty_poll_event(tty, ev)
          if (ev%kind /= EV_KEY) exit
          q_hud_awake = max(60, 4 * target_fps)
          if (ev%key_code == iachar('q') .or. ev%key_code == iachar('Q') .or. &
              ev%key_code == 3 .or. ev%key_code == KEY_ESC) then
            quit_now = .true.
          else if (ev%key_code == KEY_SPACE .or. ev%key_code == iachar('p') .or. &
                   ev%key_code == iachar('P')) then
            paused = .not. paused
          else if (ev%key_code == iachar('.')) then
            paused = .true.; do_step = .true.
          else if (ev%key_code == iachar('m') .or. ev%key_code == iachar('M')) then
            qmode = mod(qmode, 3) + 1
            call ensure_quad_mode_init(qmode, .false., pw, ph, &
                 q_earth, q_3d, q_euler, q_mhd, flagship_init, &
                 q_baro, q_qcrit, q_eu3d, q_mhd3d, mode3d_init, &
                 jup, gyr, rts, khs, pc_j, pc_g, f1, f2, f3, f4, classic_init, rst)
          else if (ev%key_code == iachar('h') .or. ev%key_code == iachar('H')) then
            if (q_hud_auto) then
              q_hud_auto = .false.; q_hud_pin = .true.
            else if (q_hud_pin) then
              q_hud_pin = .false.
            else
              q_hud_auto = .true.; q_hud_awake = max(60, 4 * target_fps)
            end if
          else if (ev%key_code == iachar('s') .or. ev%key_code == iachar('S')) then
            select case (qmode)
            case (QUAD_FLAGSHIP)
              call save_flagship_quad_png('quad_snap.png', q_earth, q_3d, q_euler, q_mhd, &
                   lut2, lut4, display_prof, '4 live 24-bit engines ~ Earth + 3D + Euler + MHD', rst)
            case (QUAD_3D)
              call save_3d_quad_png('quad_snap.png', q_baro, q_qcrit, q_eu3d, q_mhd3d, &
                   lut2, lut3, lut4, display_prof, &
                   '4 live 3D/Baroclinic engines ~ 2-Layer Earth + Q-Crit + Blast3D + MHD', rst)
            case default
              call write_quad_showcase_png('quad_snap.png', pw, ph, f1, f2, f3, f4, &
                   THEME_AMBER, THEME_THERMAL, THEME_P31, THEME_ICE, &
                   'Jupiter Zonal Jets & GRS', 'dq/dt + J(psi,q) = beta v', &
                   'Gulf Stream Double-Gyre', 'r lap psi + beta psi_x = curl tau', &
                   'Rayleigh-Taylor Plumes', 'At = 0.25 ~ Chandrasekhar', &
                   'Kelvin-Helmholtz Billows', 'Ri = 0.04 < 1/4 ~ Miles-Howard', &
                   '4 live PDEs ~ 4 OKLab palettes ~ multi-solver telemetry', rst)
            end select
          else if (ev%key_code == iachar('r') .or. ev%key_code == iachar('R')) then
            select case (qmode)
            case (QUAD_FLAGSHIP)
              call destroy_flagship_quad(q_earth, q_3d, q_euler, q_mhd)
              call init_flagship_quad(q_earth, q_3d, q_euler, q_mhd, .false., rst)
            case (QUAD_3D)
              call destroy_3d_quad(q_baro, q_qcrit, q_eu3d, q_mhd3d)
              call init_3d_quad(q_baro, q_qcrit, q_eu3d, q_mhd3d, .false., rst)
            case default
              call jupiter_init_great_red_spot(jup, 42_i64 + int(f, i64))
              call gyre_init_double_gyre(gyr)
              call rt_init_multimode(rts)
              call kh_init_shear(khs, eps_amp=0.07_dp, wave_m=3, seed=42_i64 + int(f, i64))
            end select
          end if
        end do
      end if

      if ((.not. paused) .or. do_step) then
        f = f + 1
        select case (qmode)
        case (QUAD_FLAGSHIP)
          call earth_step(q_earth)
          call fluid3d_step(q_3d)
          do sub = 1, 2
            call euler_step(q_euler, 0.016_dp)
            call mhd_step(q_mhd, 0.012_dp)
          end do
        case (QUAD_3D)
          call earth_step(q_baro)
          call fluid3d_step(q_qcrit)
          call euler3d_step(q_eu3d, 0.012_dp)
          if (q_eu3d%sim_time > 0.42_dp) call euler3d_init_blast(q_eu3d)
          do sub = 1, 2
            call mhd_step(q_mhd3d, 0.012_dp)
          end do
        case default
          call jupiter_step(jup); call particles_step_psi(pc_j, jup%psi, pw, ph, jup%h, jup%dt, periodic=.true.)
          call gyre_step(gyr);    call particles_step_psi(pc_g, gyr%psi, pw, ph, gyr%h, 0.004_dp, periodic=.false.)
          call rt_step(rts)
          call kh_step(khs)
          if (mod(f, 220) == 0) then
            call rt_init_multimode(rts)
            call kh_init_shear(khs, eps_amp=0.07_dp, wave_m=3, seed=42_i64 + int(f, i64))
          end if
          call jupiter_display_field(jup, f1, signed_mode=.false.)
          call particles_splat(pc_j, f1, pw, ph, flip_y=.true., gain=0.20_sp)
          call gyre_display_field(gyr, f2, GYRE_VIEW_JET, signed_mode=.false.)
          call particles_splat(pc_g, f2, pw, ph, flip_y=.true., gain=0.26_sp)
          call rt_display_field(rts, f3)
          call kh_display_field(khs, f4)
        end select
      end if

      if (.not. is_headless .and. color_mode /= MODE_PLAIN) then
        if (skip_render .and. (.not. paused)) then
          skip_render = .false.
        else
          select case (qmode)
          case (QUAD_FLAGSHIP)
            call earth_render_rgb(q_earth, lut2, display_prof, pr1, pw, ph, 1.0_dp)
            call fluid3d_render_rgb(q_3d, lut4, display_prof, pr2, pw, ph)
            call euler_render_rgb(q_euler, lut2, display_prof, pr3, pw, ph)
            call mhd_render_rgb(q_mhd, lut4, display_prof, pr4, pw, ph)
            call blit_quad_panels(qrgb, pr1, pr2, pr3, pr4, pw, ph, div_col)
          case (QUAD_3D)
            call earth_render_rgb(q_baro, lut2, display_prof, pr1, pw, ph, 1.0_dp)
            call fluid3d_render_rgb(q_qcrit, lut4, display_prof, pr2, pw, ph)
            call euler3d_render_rgb(q_eu3d, lut3, display_prof, pr3, pw, ph)
            call mhd_render_rgb(q_mhd3d, lut4, display_prof, pr4, pw, ph)
            call blit_quad_panels(qrgb, pr1, pr2, pr3, pr4, pw, ph, div_col)
          case default
            do j = 1, ph
              do i = 1, pw
                idx_t = quantize_level(f1(i, j)); qrgb(:, i, j) = lut1%rgb(:, idx_t)
                idx_t = quantize_level(f2(i, j)); qrgb(:, pw + 1 + i, j) = lut2%rgb(:, idx_t)
                idx_t = quantize_level(f3(i, j)); qrgb(:, i, ph + 2 + j) = lut3%rgb(:, idx_t)
                idx_t = quantize_level(f4(i, j)); qrgb(:, pw + 1 + i, ph + 2 + j) = lut4%rgb(:, idx_t)
              end do
              qrgb(:, pw + 1, j) = div_col
              qrgb(:, pw + 1, ph + 2 + j) = div_col
            end do
          end select
          do i = 1, total_w
            qrgb(:, i, ph + 1) = div_col
            qrgb(:, i, ph + 2) = [10, 12, 18]
          end do

          call system_clock(c_now)
          elapsed_s = max(1.0e-3_dp, real(c_now - c_t0, dp) / real(c_rate, dp))
          fps_now = min(999.9_dp, real(max(1, f), dp) / elapsed_s)
          if (q_hud_auto .and. q_hud_awake > 0 .and. (.not. paused)) q_hud_awake = q_hud_awake - 1
          if (q_hud_pin .or. paused .or. (q_hud_auto .and. q_hud_awake > 0)) then
            select case (qmode)
            case (QUAD_FLAGSHIP)
              write(footer_s, '(a,i0,a,i0,a,f5.1,a)') ' QUAD FLAGSHIP [EARTH|3D|EULER|MHD] (', pw, 'x', ph, &
                   ' x4) ', fps_now, 'fps  m:3d h:HUD Space:pause r:reset s:snap q:quit'
            case (QUAD_3D)
              write(footer_s, '(a,i0,a,i0,a,f5.1,a)') ' QUAD 3D/BAROCLINIC [BARO|QCRIT|BLAST3D|MHD] (', pw, 'x', ph, &
                   ' x4) ', fps_now, 'fps  m:classic h:HUD Space:pause r:reset s:snap q:quit'
            case default
              write(footer_s, '(a,i0,a,i0,a,f5.1,a)') ' QUAD CLASSIC [JUP|GYRE|RT|KH] (', pw, 'x', ph, &
                   ' x4) ', fps_now, 'fps  m:flagship h:HUD Space:pause r:reset s:snap q:quit'
            end select
          else
            footer_s = ''
          end if
          call system_clock(c_w0)
          if (gfx_proto == GFX_KITTY) then
            call gfx_build_kitty_png(qrgb, total_w, total_h, gbuf, glen, rst, use_sync=sync_on, frame_no=f)
            if (status_is_ok(rst)) call gfx_write_bytes(gbuf, glen, output_unit, rst)
            if (allocated(gbuf)) deallocate(gbuf)
          else if (gfx_proto == GFX_SIXEL) then
            call gfx_build_sixel(qrgb, total_w, total_h, gbuf, glen, rst, use_sync=sync_on, emit_palette=.true.)
            if (status_is_ok(rst)) call gfx_write_bytes(gbuf, glen, output_unit, rst)
            if (allocated(gbuf)) deallocate(gbuf)
          else if (gfx_proto == GFX_SEXTANT) then
            call gfx_build_sextant_frame(qrgb, total_w, total_h, color_mode, gbuf, glen, rst, use_sync=sync_on)
            if (status_is_ok(rst)) call gfx_write_bytes(gbuf, glen, output_unit, rst)
            if (allocated(gbuf)) deallocate(gbuf)
          else
            call renderer_build_rgb_frame(qrend, qrgb, trim(footer_s), rst)
            if (status_is_ok(rst)) call renderer_write_frame(qrend, output_unit, rst)
          end if
          call system_clock(c_w1)
          write_ms = real(c_w1 - c_w0, sp) * 1000.0_sp / real(max(1_i64, c_rate), sp)
          call renderer_adapt_bandwidth(qrend, write_ms, real(target_dt_s * 1000.0_dp, sp), skip_render)
        end if

        c_target = c_target + dt_ticks
        call system_clock(c_now)
        if (c_now < c_target) then
          do
            call system_clock(c_now)
            if (c_now >= c_target) exit
          end do
        else
          c_target = c_now
        end if
      end if
    end do
    deallocate(qrgb, pr1, pr2, pr3, pr4)
    if (.not. is_headless .and. color_mode /= MODE_PLAIN) then
      call renderer_destroy(qrend)
      call tty_restore(tty, output_unit)
    end if

    call system_clock(c_now)
    elapsed_s = max(1.0e-3_dp, real(c_now - c_t0, dp) / real(c_rate, dp))
    mcups_est = (4.0_dp * real(pw * ph, dp) * real(max(1, f), dp) * 1.0e-6_dp) / elapsed_s

    if (len_trim(cap_path) > 0) then
      select case (qmode)
      case (QUAD_FLAGSHIP)
        call save_flagship_quad_png(trim(cap_path), q_earth, q_3d, q_euler, q_mhd, lut2, lut4, display_prof, &
             '4 live 24-bit multi-material engines ~ Earth + 3D LBM + Euler + Flux-CT MHD', rst)
      case (QUAD_3D)
        call save_3d_quad_png(trim(cap_path), q_baro, q_qcrit, q_eu3d, q_mhd3d, lut2, lut3, lut4, display_prof, &
             '4 live 3D/Baroclinic engines ~ 2-Layer Earth + D3Q19 Q-Crit + 3D Blast + MHD', rst)
      case default
        write(mcups_s, '(f6.1)') mcups_est
        write(footer_s, '(a,i0,a,i0,a,a,a)') '4 concurrent PDEs (', pw, 'x', ph, &
             ' x4) ~ 4 OKLab palettes ~ ', trim(adjustl(mcups_s)), ' M cells/s'
        call write_quad_showcase_png(trim(cap_path), pw, ph, f1, f2, f3, f4, &
             THEME_AMBER, THEME_THERMAL, THEME_P31, THEME_ICE, &
             'Jupiter Zonal Jets & GRS', 'dq/dt + J(psi,q) = beta v', &
             'Gulf Stream Double-Gyre', 'r lap psi + beta psi_x = curl tau', &
             'Rayleigh-Taylor Plumes', 'At = 0.25 ~ Chandrasekhar', &
             'Kelvin-Helmholtz Billows', 'Ri = 0.04 < 1/4 ~ Miles-Howard', &
             trim(footer_s), rst)
      end select
      if (.not. status_is_ok(rst)) then
        write(error_unit, '(a)') trim(rst%message); stop 1, quiet=.true.
      end if
      write(output_unit, '(a,a)') 'saved quad showcase PNG: ', trim(cap_path)
    end if

    if (is_headless .or. color_mode == MODE_PLAIN) then
      select case (qmode)
      case (QUAD_FLAGSHIP); mode_lbl = 'flagship 4-engine RGB'
      case (QUAD_3D);       mode_lbl = '3d/baroclinic 4-engine'
      case default;         mode_lbl = 'classic 4-PDE'
      end select
      write(output_unit, '(a,a,a,i0,a,i0,a,i0,a,f6.2,a)') &
           'quad ', trim(mode_lbl), ' wall: ', pw, 'x', ph, ' x4  steps=', f, &
           '  combined=', mcups_est, ' M cells/s'
    end if

    deallocate(f1, f2, f3, f4)
    if (flagship_init) call destroy_flagship_quad(q_earth, q_3d, q_euler, q_mhd)
    if (mode3d_init)   call destroy_3d_quad(q_baro, q_qcrit, q_eu3d, q_mhd3d)
    if (classic_init) then
      call particles_destroy(pc_j); call particles_destroy(pc_g)
      call jupiter_destroy(jup); call gyre_destroy(gyr)
      call rt_destroy(rts); call kh_destroy(khs)
    end if
  end subroutine run_quad_cli

  pure subroutine blit_quad_panels(qrgb, pr1, pr2, pr3, pr4, pw, ph, div_col)
    integer, intent(in) :: pw, ph, div_col(3)
    integer, intent(in) :: pr1(3, pw, ph), pr2(3, pw, ph), pr3(3, pw, ph), pr4(3, pw, ph)
    integer, intent(inout) :: qrgb(3, 2 * pw + 1, 2 * ph + 2)
    integer :: i, j
    do j = 1, ph
      do i = 1, pw
        qrgb(:, i, j) = pr1(:, i, j)
        qrgb(:, pw + 1 + i, j) = pr2(:, i, j)
        qrgb(:, i, ph + 2 + j) = pr3(:, i, j)
        qrgb(:, pw + 1 + i, ph + 2 + j) = pr4(:, i, j)
      end do
      qrgb(:, pw + 1, j) = div_col
      qrgb(:, pw + 1, ph + 2 + j) = div_col
    end do
  end subroutine blit_quad_panels

  subroutine ensure_quad_mode_init(qmode, hi_warm, pw, ph, &
       q_earth, q_3d, q_euler, q_mhd, flagship_init, &
       q_baro, q_qcrit, q_eu3d, q_mhd3d, mode3d_init, &
       jup, gyr, rts, khs, pc_j, pc_g, f1, f2, f3, f4, classic_init, rst)
    integer, intent(in) :: qmode, pw, ph
    logical, intent(in) :: hi_warm
    type(earth_sim_t), intent(inout) :: q_earth, q_baro
    type(fluid3d_sim_t), intent(inout) :: q_3d, q_qcrit
    type(euler_sim_t), intent(inout) :: q_euler
    type(euler3d_sim_t), intent(inout) :: q_eu3d
    type(mhd_sim_t), intent(inout) :: q_mhd, q_mhd3d
    type(jupiter_sim_t), intent(inout) :: jup
    type(gyre_sim_t), intent(inout) :: gyr
    type(rt_sim_t), intent(inout) :: rts
    type(kh_sim_t), intent(inout) :: khs
    type(particle_cloud_t), intent(inout) :: pc_j, pc_g
    real(sp), intent(inout) :: f1(pw, ph), f2(pw, ph), f3(pw, ph), f4(pw, ph)
    logical, intent(inout) :: flagship_init, mode3d_init, classic_init
    type(status_t), intent(out) :: rst

    if (qmode == QUAD_FLAGSHIP .and. (.not. flagship_init)) then
      call init_flagship_quad(q_earth, q_3d, q_euler, q_mhd, hi_warm, rst)
      if (status_is_ok(rst)) flagship_init = .true.
    else if (qmode == QUAD_3D .and. (.not. mode3d_init)) then
      call init_3d_quad(q_baro, q_qcrit, q_eu3d, q_mhd3d, hi_warm, rst)
      if (status_is_ok(rst)) mode3d_init = .true.
    else if (qmode == QUAD_CLASSIC .and. (.not. classic_init)) then
      call init_classic_quad(jup, gyr, rts, khs, pc_j, pc_g, pw, ph, f1, f2, f3, f4, rst)
      if (status_is_ok(rst)) classic_init = .true.
    end if
  end subroutine ensure_quad_mode_init

  subroutine init_classic_quad(jup, gyr, rts, khs, pc_j, pc_g, pw, ph, f1, f2, f3, f4, rst)
    type(jupiter_sim_t), intent(out) :: jup
    type(gyre_sim_t), intent(out) :: gyr
    type(rt_sim_t), intent(out) :: rts
    type(kh_sim_t), intent(out) :: khs
    type(particle_cloud_t), intent(out) :: pc_j, pc_g
    integer, intent(in) :: pw, ph
    real(sp), intent(out) :: f1(pw, ph), f2(pw, ph), f3(pw, ph), f4(pw, ph)
    type(status_t), intent(out) :: rst
    real(dp) :: h_j, dt_j, nu4_j
    integer :: f

    h_j = 6.283185307179586_dp / real(ph, dp)
    dt_j = min(0.005_dp, 0.30_dp * h_j / 5.0_dp)
    nu4_j = 0.9375_dp * h_j**4
    call jupiter_init(jup, pw, ph, 6.283185307179586_dp, 28.0_dp, 0.0_dp, nu4_j, dt_j, rst)
    if (status_is_ok(rst)) call jupiter_init_great_red_spot(jup, 42_i64)
    if (status_is_ok(rst)) call gyre_init(gyr, pw, ph, 1.0_dp, 22.0_dp, 0.35_dp, 1.5e-4_dp, &
         1.0_dp, 0.004_dp, rst)
    if (status_is_ok(rst)) call gyre_init_double_gyre(gyr)
    if (status_is_ok(rst)) call rt_init(rts, pw, ph, 0.30_dp, 9.81_dp, 1.4e-4_dp, 0.004_dp, rst)
    if (status_is_ok(rst)) call rt_init_multimode(rts)
    if (status_is_ok(rst)) call kh_init(khs, pw, ph, 0.04_dp, 0.008_sp, rst, &
         nu=1.0e-4_sp, delta=0.045_dp, seed=42_i64)
    if (status_is_ok(rst)) call kh_init_shear(khs, eps_amp=0.07_dp, wave_m=3, seed=42_i64)
    if (.not. status_is_ok(rst)) return
    call particles_init(pc_j, 140, pw, ph, 99_i64, max_age=200)
    call particles_init(pc_g, 140, pw, ph, 177_i64, max_age=200)
    do f = 1, 90
      call jupiter_step(jup); call particles_step_psi(pc_j, jup%psi, pw, ph, jup%h, jup%dt, periodic=.true.)
      call gyre_step(gyr)
      if (f > 20) call particles_step_psi(pc_g, gyr%psi, pw, ph, gyr%h, 0.004_dp, periodic=.false.)
      call rt_step(rts); call kh_step(khs)
    end do
    do f = 1, 70
      call gyre_step(gyr); call particles_step_psi(pc_g, gyr%psi, pw, ph, gyr%h, 0.004_dp, periodic=.false.)
      call kh_step(khs); call rt_step(rts)
    end do
    call jupiter_display_field(jup, f1, signed_mode=.false.)
    call particles_splat(pc_j, f1, pw, ph, flip_y=.true., gain=0.20_sp)
    call gyre_display_field(gyr, f2, GYRE_VIEW_JET, signed_mode=.false.)
    call particles_splat(pc_g, f2, pw, ph, flip_y=.true., gain=0.26_sp)
    call rt_display_field(rts, f3)
    call kh_display_field(khs, f4)
  end subroutine init_classic_quad

  subroutine init_flagship_quad(qe, q3, qeu, qm, hi_warm, rst)
    type(earth_sim_t), intent(out) :: qe
    type(fluid3d_sim_t), intent(out) :: q3
    type(euler_sim_t), intent(out) :: qeu
    type(mhd_sim_t), intent(out) :: qm
    logical, intent(in) :: hi_warm
    type(status_t), intent(out) :: rst
    integer :: s, nw_e, nw_m, nw_3, n3d_q, enx, eny, mnx, mny

    n3d_q = merge(36, 24, hi_warm)
    enx = merge(160, 96, hi_warm); eny = merge(84, 54, hi_warm)
    mnx = merge(128, 72, hi_warm); mny = merge(128, 72, hi_warm)

    call earth_init(qe, 288, 144, 2026_i64, rst)
    if (.not. status_is_ok(rst)) return
    call earth_set_utc(qe, '2026-06-21T19:00:00Z', rst)
    call earth_set_camera(qe, lon_deg=-30.0_dp, lat_deg=22.0_dp, zoom_factor=1.08_dp)

    call fluid3d_init(q3, n3d_q, n3d_q, n3d_q, 0.62_dp, FLUID3D_BC_PERIODIC, rst)
    if (.not. status_is_ok(rst)) return
    call fluid3d_init_vortex_rings(q3, 2026_i64)
    q3%cam_yaw = 0.72_sp; q3%cam_pitch = 0.36_sp; q3%cam_dist = 3.15_sp

    call euler_init(qeu, enx, eny, 2.2_dp, 1.15_dp, 1.4_dp, &
         EULER_BC_SUPERSONIC_IN, EULER_BC_WALL, rst)
    if (.not. status_is_ok(rst)) return
    call euler_init_bow_shock(qeu, 3.0_dp)

    call mhd_init(qm, mnx, mny, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, &
         MHD_BC_PERIODIC, MHD_BC_PERIODIC, rst)
    if (.not. status_is_ok(rst)) return
    call mhd_init_orszag_tang(qm)

    nw_3 = merge(22, 8, hi_warm); nw_e = merge(22, 8, hi_warm); nw_m = merge(24, 8, hi_warm)
    do s = 1, 6; call earth_step(qe); end do
    do s = 1, nw_3; call fluid3d_step(q3); end do
    do s = 1, nw_e; call euler_step(qeu, 0.020_dp); end do
    do s = 1, nw_m; call mhd_step(qm, 0.015_dp); end do
  end subroutine init_flagship_quad

  subroutine init_3d_quad(qb, qq, qe3, qm, hi_warm, rst)
    type(earth_sim_t), intent(out) :: qb
    type(fluid3d_sim_t), intent(out) :: qq
    type(euler3d_sim_t), intent(out) :: qe3
    type(mhd_sim_t), intent(out) :: qm
    logical, intent(in) :: hi_warm
    type(status_t), intent(out) :: rst
    integer :: s, n3d_q, n3e_q, mnx, mny

    n3d_q = merge(32, 24, hi_warm)
    n3e_q = merge(32, 24, hi_warm)
    mnx = merge(128, 72, hi_warm); mny = merge(128, 72, hi_warm)

    call earth_init(qb, 288, 144, 2026_i64, rst)
    if (.not. status_is_ok(rst)) return
    call earth_set_camera(qb, lon_deg=-25.0_dp, lat_deg=38.0_dp, zoom_factor=1.08_dp)
    call earth_enable_prognostic(qb, 'baroclinic', rst, pre_days=merge(15.0_dp, 10.0_dp, hi_warm))
    if (.not. status_is_ok(rst)) return
    qb%layer = EARTH_LAYER_TEMP

    call fluid3d_init(qq, n3d_q, n3d_q, n3d_q, 0.56_dp, FLUID3D_BC_PERIODIC, rst)
    if (.not. status_is_ok(rst)) return
    qq%use_les = .true.
    call fluid3d_init_taylor_green(qq)
    call fluid3d_set_view(qq, FLUID3D_VIEW_QCRIT)
    qq%cam_yaw = 0.68_sp; qq%cam_pitch = 0.34_sp; qq%cam_dist = 3.15_sp

    call euler3d_init(qe3, n3e_q, n3e_q, n3e_q, 1.0_dp, 1.0_dp, 1.0_dp, 1.4_dp, &
         EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, EULER3D_BC_OUTFLOW, rst)
    if (.not. status_is_ok(rst)) return
    call euler3d_init_blast(qe3)
    qe3%cam_yaw = 0.64_sp; qe3%cam_pitch = 0.34_sp; qe3%cam_dist = 2.75_sp

    call mhd_init(qm, mnx, mny, 1.0_dp, 1.0_dp, 5.0_dp / 3.0_dp, &
         MHD_BC_PERIODIC, MHD_BC_PERIODIC, rst)
    if (.not. status_is_ok(rst)) return
    call mhd_init_orszag_tang(qm)

    do s = 1, 4; call earth_step(qb); end do
    do s = 1, merge(20, 8, hi_warm); call fluid3d_step(qq); end do
    do s = 1, merge(16, 8, hi_warm); call euler3d_step(qe3, 0.012_dp); end do
    do s = 1, merge(24, 8, hi_warm); call mhd_step(qm, 0.015_dp); end do
  end subroutine init_3d_quad

  subroutine destroy_flagship_quad(qe, q3, qeu, qm)
    type(earth_sim_t), intent(inout) :: qe
    type(fluid3d_sim_t), intent(inout) :: q3
    type(euler_sim_t), intent(inout) :: qeu
    type(mhd_sim_t), intent(inout) :: qm
    call earth_destroy(qe); call fluid3d_destroy(q3)
    call euler_destroy(qeu); call mhd_destroy(qm)
  end subroutine destroy_flagship_quad

  subroutine destroy_3d_quad(qb, qq, qe3, qm)
    type(earth_sim_t), intent(inout) :: qb
    type(fluid3d_sim_t), intent(inout) :: qq
    type(euler3d_sim_t), intent(inout) :: qe3
    type(mhd_sim_t), intent(inout) :: qm
    call earth_destroy(qb); call fluid3d_destroy(qq)
    call euler3d_destroy(qe3); call mhd_destroy(qm)
  end subroutine destroy_3d_quad

  subroutine save_flagship_quad_png(path, qe, q3, qeu, qm, lut_w, lut_c, disp_prof, footer_txt, rst)
    character(len=*), intent(in) :: path, footer_txt
    type(earth_sim_t), intent(inout) :: qe
    type(fluid3d_sim_t), intent(in) :: q3
    type(euler_sim_t), intent(in) :: qeu
    type(mhd_sim_t), intent(in) :: qm
    type(palette_lut_t), intent(in) :: lut_w, lut_c
    integer, intent(in) :: disp_prof
    type(status_t), intent(out) :: rst
    integer, parameter :: PW = 528, PH = 276
    integer, allocatable :: r1(:, :, :), r2(:, :, :), r3(:, :, :), r4(:, :, :)

    allocate(r1(3, PW, PH), r2(3, PW, PH), r3(3, PW, PH), r4(3, PW, PH))
    call earth_render_rgb(qe, lut_w, disp_prof, r1, PW, PH, 1.0_dp)
    call fluid3d_render_rgb(q3, lut_c, disp_prof, r2, PW, PH)
    call euler_render_rgb(qeu, lut_w, disp_prof, r3, PW, PH)
    call mhd_render_rgb(qm, lut_c, disp_prof, r4, PW, PH)
    call write_quad_rgb_showcase_png(path, r1, PW, PH, r2, PW, PH, r3, PW, PH, r4, PW, PH, &
         'Blue Marble Earth Globe', 'Rossby-Haurwitz ~ UTC Terminator', &
         '3D Colliding Vortex Rings', 'D3Q19 LBM ~ Tetrahedral Raymarch', &
         'Mach-3 Cylinder Bow Shock', 'SSP-RK2 MUSCL-HLLC ~ Schlieren', &
         'Orszag-Tang 2D MHD Plasma', 'Flux-CT div(B)=0 ~ Magnetic LIC', &
         footer_txt, rst)
    deallocate(r1, r2, r3, r4)
  end subroutine save_flagship_quad_png

  subroutine save_3d_quad_png(path, qb, qq, qe3, qm, lut_w, lut_g, lut_c, disp_prof, footer_txt, rst)
    character(len=*), intent(in) :: path, footer_txt
    type(earth_sim_t), intent(inout) :: qb
    type(fluid3d_sim_t), intent(in) :: qq
    type(euler3d_sim_t), intent(in) :: qe3
    type(mhd_sim_t), intent(in) :: qm
    type(palette_lut_t), intent(in) :: lut_w, lut_g, lut_c
    integer, intent(in) :: disp_prof
    type(status_t), intent(out) :: rst
    integer, parameter :: PW = 528, PH = 276
    integer, allocatable :: r1(:, :, :), r2(:, :, :), r3(:, :, :), r4(:, :, :)

    allocate(r1(3, PW, PH), r2(3, PW, PH), r3(3, PW, PH), r4(3, PW, PH))
    call earth_render_rgb(qb, lut_w, disp_prof, r1, PW, PH, 1.0_dp)
    call fluid3d_render_rgb(qq, lut_c, disp_prof, r2, PW, PH)
    call euler3d_render_rgb(qe3, lut_g, disp_prof, r3, PW, PH)
    call mhd_render_rgb(qm, lut_c, disp_prof, r4, PW, PH)
    call write_quad_rgb_showcase_png(path, r1, PW, PH, r2, PW, PH, r3, PW, PH, r4, PW, PH, &
         '2-Layer Baroclinic Earth', 'Phillips Cyclogenesis ~ APE->EKE', &
         '3D Taylor-Green Q-Criterion', 'D3Q19 Smagorinsky LES ~ Vortex Tubes', &
         '3D Sedov-Taylor Blast Wave', '3D MUSCL-HLLC ~ Volumetric Schlieren', &
         'Orszag-Tang 2D MHD Plasma', 'Flux-CT div(B)=0 ~ Magnetic LIC', &
         footer_txt, rst)
    deallocate(r1, r2, r3, r4)
  end subroutine save_3d_quad_png

end module swirltran_quad_cli
