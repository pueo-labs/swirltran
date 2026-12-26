!> Suite #52: Adaptive potato-to-supercomputer performance governor, quality tiers,
!> SSH bandwidth scaling, 4K Kitty/Sixel canvas bounds, and Black Hole RK4 scaling.
program check_perf
  use swirltran_kinds, only: sp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: DISPLAY_OLED
  use swirltran_perf, only: QUALITY_AUTO, QUALITY_LOW, QUALITY_MED, QUALITY_HIGH, QUALITY_ULTRA, &
       TIER_MIN, TIER_POTATO, TIER_BALANCED, TIER_HIGH, TIER_ULTRA, &
       perf_gov_t, quality_mode_from_name, quality_mode_name, perf_tier_name, &
       perf_gov_init, perf_gov_set_mode, perf_gov_update, &
       perf_tier_scale, perf_tier_sixel_colors, perf_tier_bloom_ok, &
       perf_tier_bh_steps, perf_tier_grid3d_n, perf_tier_gs_dims, &
       perf_resolve_canvas, perf_act_render_dims
  use swirltran_blackhole, only: bh_sim_t, bh_init, bh_render_rgb
  implicit none

  type(status_t) :: st
  type(perf_gov_t) :: gov
  type(bh_sim_t) :: bh
  integer :: failures, qm, pw, ph, rw, rh, rw_hi, rh_hi, gx, gy, gw, k
  logical :: chg
  integer, allocatable :: img(:, :, :)

  failures = 0

  ! 1. CLI --quality name parsing and aliases.
  call quality_mode_from_name('auto', qm, st)
  call expect(status_is_ok(st) .and. qm == QUALITY_AUTO .and. trim(quality_mode_name(qm)) == 'auto', &
       'quality_mode_from_name parses auto')
  call quality_mode_from_name('POTATO', qm, st)
  call expect(status_is_ok(st) .and. qm == QUALITY_LOW .and. trim(quality_mode_name(qm)) == 'low', &
       'quality_mode_from_name maps potato -> low')
  call quality_mode_from_name('balanced', qm, st)
  call expect(status_is_ok(st) .and. qm == QUALITY_MED, 'quality_mode_from_name maps balanced -> medium')
  call quality_mode_from_name('hpc', qm, st)
  call expect(status_is_ok(st) .and. qm == QUALITY_ULTRA .and. trim(quality_mode_name(qm)) == 'ultra', &
       'quality_mode_from_name maps hpc -> ultra')
  call quality_mode_from_name('bogus', qm, st)
  call expect(.not. status_is_ok(st), 'quality_mode_from_name rejects invalid quality string')

  ! 2. Potato downscale & gaming rig / supercomputer auto-promotion.
  call perf_gov_init(gov, QUALITY_AUTO, is_ssh=.false., target_fps=24)
  call expect(gov%tier == TIER_HIGH, 'local auto starts at TIER_HIGH')
  do k = 1, 55
    call perf_gov_update(gov, 160.0_sp, chg)
  end do
  call expect(gov%tier <= TIER_POTATO, 'sustained slow potato frames step down to potato tier')
  call expect(.not. perf_tier_bloom_ok(gov%tier), 'potato tier disables bloom for speed')
  call expect(perf_tier_sixel_colors(gov%tier) <= 64, 'potato tier trims Sixel palette <= 64')

  call perf_gov_init(gov, QUALITY_AUTO, is_ssh=.false., target_fps=24)
  do k = 1, 55
    call perf_gov_update(gov, 8.0_sp, chg)
  end do
  call expect(gov%tier == TIER_ULTRA, 'fast workstation/HPC frames auto-promote to TIER_ULTRA')
  call expect(perf_tier_bloom_ok(gov%tier) .and. perf_tier_sixel_colors(gov%tier) == 192, &
       'ultra tier enables full bloom and 192-color adaptive Sixel')

  ! 3. Locked quality modes never drift, and SSH starts conservative & stays bounded.
  call perf_gov_init(gov, QUALITY_LOW, is_ssh=.false., target_fps=24)
  do k = 1, 40
    call perf_gov_update(gov, 1.0_sp, chg)
  end do
  call expect(gov%tier == TIER_POTATO, 'locked QUALITY_LOW stays at TIER_POTATO')

  call perf_gov_init(gov, QUALITY_AUTO, is_ssh=.true., target_fps=24)
  call expect(gov%tier == TIER_POTATO, 'SSH auto starts conservatively at TIER_POTATO')
  do k = 1, 60
    call perf_gov_update(gov, 4.0_sp, chg)
  end do
  call expect(gov%tier <= TIER_BALANCED, 'SSH auto caps at TIER_BALANCED to prevent link saturation')

  ! 4. Canvas resolution bounds across Sixel (locked full window, 6-row aligned), Kitty 4K, and extreme sizes.
  call perf_resolve_canvas(TIER_POTATO, is_sixel=.true., win_pw=1920, win_ph=1080, is_ssh=.false., &
       px_w=pw, px_h=ph)
  call expect(pw == 1916 .and. ph == 1056 .and. mod(ph, 6) == 0, &
       'Sixel canvas stays locked to full window across quality tiers (zero top-left shrinking)')

  call perf_resolve_canvas(TIER_POTATO, is_sixel=.false., win_pw=1920, win_ph=1080, is_ssh=.false., &
       px_w=pw, px_h=ph)
  call expect(pw <= 640 .and. ph <= 360, 'potato Kitty canvas scales down cleanly while GPU-filling window')

  call perf_resolve_canvas(TIER_ULTRA, is_sixel=.false., win_pw=3840, win_ph=2160, is_ssh=.false., &
       px_w=pw, px_h=ph)
  call expect(pw == 3840 .and. ph == 2160, 'ultra Kitty unlocks native 4K 3840x2160 canvas')

  call perf_resolve_canvas(TIER_ULTRA, is_sixel=.true., win_pw=99999, win_ph=99999, is_ssh=.true., &
       px_w=pw, px_h=ph)
  call expect(pw <= 960 .and. ph <= 540 .and. mod(ph, 6) == 0, &
       'oversized window over SSH clamps safely without overflow')

  ! 5. Per-act render dims and simulation grid sizes scale monotonically potato -> ultra.
  call perf_act_render_dims(TIER_MIN, 3, 1920, 1080, rw, rh)
  call perf_act_render_dims(TIER_ULTRA, 3, 1920, 1080, rw_hi, rh_hi)
  call expect(rw < rw_hi .and. rh < rh_hi .and. rw_hi <= 960, &
       'Black Hole render dims scale monotonically from TIER_MIN to TIER_ULTRA')
  call expect(perf_tier_bh_steps(TIER_MIN) < perf_tier_bh_steps(TIER_ULTRA), &
       'Black Hole RK4 steps scale monotonically')
  call expect(perf_tier_grid3d_n(TIER_MIN, .false.) < perf_tier_grid3d_n(TIER_ULTRA, .false.), &
       '3D solver grid size scales from 16^3 on potato to 36^3 on ultra')
  call perf_tier_gs_dims(TIER_MIN, 192, 120, gx, gy, gw)
  call expect(gx <= 96 .and. gw <= 400 .and. len_trim(perf_tier_name(TIER_MIN)) > 0 .and. &
       perf_tier_scale(TIER_MIN) < perf_tier_scale(TIER_HIGH), &
       'Gray-Scott potato tier uses compact grid and fast warmup')

  ! 6. Black Hole safety with uninitialized cam_dist=0 and variable RK4 steps (potato & ultra).
  allocate(img(3, 120, 72))
  bh = bh_sim_t()
  bh%cam_dist = 0.0_sp
  call bh_render_rgb(bh, DISPLAY_OLED, img, 120, 72, max_steps=32)
  call expect(minval(img) >= 0 .and. maxval(img) <= 255, &
       'bh_render_rgb guards cam_dist=0 and potato 32-step RK4 cleanly')
  call bh_init(bh, 2026_i64)
  call bh_render_rgb(bh, DISPLAY_OLED, img, 120, 72, max_steps=96)
  call expect(minval(img) >= 0 .and. maxval(img) <= 255 .and. maxval(img) > 120, &
       'bh_render_rgb produces crisp emission at ultra 96-step RK4')
  deallocate(img)

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_perf: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_perf: all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_perf
