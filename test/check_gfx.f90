!> Wave 30 verification tests for pure-Fortran inline terminal graphics backends
!> (RFC 4648 Base64, Kitty Graphics PNG, DEC Sixel RLE, Unicode 13 Sextants, Braille).
program check_gfx
  use swirltran_kinds, only: sp
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: THEME_P31, palette_lut_t, palette_init
  use swirltran_ansi, only: MODE_TRUE, MODE_256, MODE_PLAIN
  use swirltran_gfx, only: GFX_HALF, GFX_SEXTANT, GFX_BRAILLE, GFX_SIXEL, GFX_KITTY, &
       gfx_protocol_from_name, gfx_protocol_name, gfx_detect_protocol, gfx_detect_from_env, &
       gfx_base64_encode, gfx_build_kitty_png, gfx_build_kitty_anim_ctrl, &
       gfx_build_sixel, gfx_build_sixel_palette_init, &
       gfx_build_sextant_frame, gfx_build_braille_frame
  use swirltran_tty, only: parse_xtwinops_pixels, parse_gfx_probe_reply
  use swirltran_flowviz, only: flowviz_scalar_to_rgb_scaled, flowviz_upscale_rgb
  implicit none

  integer :: failures, proto, i, j, b64_len, out_len, six_full_len, six_reuse_len
  character(len=1) :: src3(3), src4(4), src6(6)
  character(len=:), allocatable :: b64, buf
  integer :: rgb(3, 16, 12)
  real(sp) :: field(16, 12)
  type(palette_lut_t) :: lut
  type(status_t) :: st
  character(len=1), parameter :: ESC = achar(27)

  failures = 0

  ! 1. RFC 4648 Base64 reference vectors ("Man"->"TWFu", "Ma"->"TWE=", "M"->"TQ==", "foobar"->"Zm9vYmFy").
  src3 = ['M', 'a', 'n']
  call gfx_base64_encode(src3, 3, b64, b64_len)
  call expect(b64_len == 4 .and. b64 == 'TWFu', 'Base64("Man") == "TWFu"')
  call gfx_base64_encode(src3, 2, b64, b64_len)
  call expect(b64_len == 4 .and. b64 == 'TWE=', 'Base64("Ma") == "TWE="')
  call gfx_base64_encode(src3, 1, b64, b64_len)
  call expect(b64_len == 4 .and. b64 == 'TQ==', 'Base64("M") == "TQ=="')
  src6 = ['f', 'o', 'o', 'b', 'a', 'r']
  call gfx_base64_encode(src6, 6, b64, b64_len)
  call expect(b64_len == 8 .and. b64 == 'Zm9vYmFy', 'Base64("foobar") == "Zm9vYmFy"')
  src4 = ['T', 'e', 's', 't']
  call gfx_base64_encode(src4, 4, b64, b64_len)
  call expect(b64_len == 8 .and. b64 == 'VGVzdA==', 'Base64("Test") == "VGVzdA=="')

  ! 2. Protocol name parsing and detection.
  call gfx_protocol_from_name('kitty', proto, st)
  call expect(status_is_ok(st) .and. proto == GFX_KITTY .and. trim(gfx_protocol_name(proto)) == 'kitty', &
       'parse kitty protocol')
  call gfx_protocol_from_name('sixel', proto, st)
  call expect(status_is_ok(st) .and. proto == GFX_SIXEL .and. trim(gfx_protocol_name(proto)) == 'sixel', &
       'parse sixel protocol')
  call gfx_protocol_from_name('sextant', proto, st)
  call expect(status_is_ok(st) .and. proto == GFX_SEXTANT, 'parse sextant protocol')
  call gfx_protocol_from_name('braille', proto, st)
  call expect(status_is_ok(st) .and. proto == GFX_BRAILLE, 'parse braille protocol')
  call gfx_protocol_from_name('half', proto, st)
  call expect(status_is_ok(st) .and. proto == GFX_HALF, 'parse half protocol')
  call gfx_protocol_from_name('bogus', proto, st)
  call expect(.not. status_is_ok(st), 'reject unknown gfx protocol')
  proto = gfx_detect_protocol()
  call expect(proto >= GFX_HALF .and. proto <= GFX_KITTY, 'gfx_detect_protocol returns valid enum')
  call expect(gfx_detect_from_env('', '', '', '', '', '', '', 'foot', '') == GFX_SIXEL, &
       'TERM=foot detects GFX_SIXEL')
  call expect(gfx_detect_from_env('', '', '', '', '', '', '', 'foot-extra', '') == GFX_SIXEL, &
       'TERM=foot-extra detects GFX_SIXEL')
  call expect(gfx_detect_from_env('', '', '', '', '', '', '', 'xterm-ghostty', '') == GFX_KITTY, &
       'TERM=xterm-ghostty detects GFX_KITTY')
  call expect(gfx_detect_from_env('', '', '', '', '', '', '', 'xterm-kitty', '') == GFX_KITTY, &
       'TERM=xterm-kitty detects GFX_KITTY')
  call expect(gfx_detect_from_env('', '', '', '', '', '', '', 'xterm-256color', 'WezTerm') == GFX_KITTY, &
       'TERM_PROGRAM=WezTerm detects GFX_KITTY')
  call expect(gfx_detect_from_env('', '', '', '', '', '', '', 'xterm-256color', 'iTerm.app') == GFX_SIXEL, &
       'TERM_PROGRAM=iTerm.app detects GFX_SIXEL')
  call expect(gfx_detect_from_env('1', '', '', '', '', '', '', 'foot', '') == GFX_HALF, &
       'NO_COLOR=1 forces GFX_HALF even on foot')

  ! Build a smooth test RGB + scalar canvas.
  do j = 1, 12
    do i = 1, 16
      field(i, j) = real(i + j - 2, sp) / 26.0_sp
      rgb(1, i, j) = i * 15
      rgb(2, i, j) = j * 20
      rgb(3, i, j) = mod(i * 19 + j * 11, 255)
    end do
  end do

  block
    integer :: px_w, px_h, hd_rgb(3, 32, 24), up_rgb(3, 64, 48)
    logical :: ok_px, pk, ps
    call parse_xtwinops_pixels(ESC // '[4;1080;1920t', 14, px_w, px_h, ok_px)
    call expect(ok_px .and. px_w == 1920 .and. px_h == 1080, &
         'parse_xtwinops_pixels parses ESC[4;1080;1920t')
    call parse_xtwinops_pixels(ESC // '[4;10;10t', 10, px_w, px_h, ok_px)
    call expect(.not. ok_px, 'parse_xtwinops_pixels rejects implausibly tiny dimensions')
    call parse_gfx_probe_reply(ESC // '_Gi=31;OK' // ESC // '\' // ESC // '[?62;4c', 20, pk, ps)
    call expect(pk .and. (.not. ps), 'parse_gfx_probe_reply detects Kitty APC OK reply')
    call parse_gfx_probe_reply(ESC // '[?62;4;22;28c', 14, pk, ps)
    call expect((.not. pk) .and. ps, 'parse_gfx_probe_reply detects foot DA1 Sixel attribute 4')
    call parse_gfx_probe_reply(ESC // '[?62;1;22c', 11, pk, ps)
    call expect((.not. pk) .and. (.not. ps), 'parse_gfx_probe_reply rejects non-Sixel DA1 reply')
    call palette_init(lut, THEME_P31, st)
    call flowviz_scalar_to_rgb_scaled(field, 16, 12, lut, hd_rgb, 32, 24, dither=.false.)
    call flowviz_upscale_rgb(hd_rgb, 32, 24, up_rgb, 64, 48)
    call expect(all(hd_rgb >= 0 .and. hd_rgb <= 255) .and. all(up_rgb >= 0 .and. up_rgb <= 255), &
         'HD bilinear scalar-to-RGB and RGB upscaling stay within [0,255]')
  end block

  ! 3. Kitty Graphics Protocol PNG sequence (root a=T on frame 1, animation a=f on frame > 1, a=a ctrl).
  call gfx_build_kitty_png(rgb, 16, 12, buf, out_len, st, use_sync=.true.)
  call expect(status_is_ok(st) .and. out_len > 80, 'Kitty PNG payload non-empty')
  call expect(index(buf(1:out_len), ESC // '_Ga=T,f=100,i=1,p=1,q=2,m=') > 0, &
       'Kitty payload has valid APC graphics header')
  call expect(index(buf(1:out_len), ESC // '\') > 0, 'Kitty payload terminated with ST')

  call gfx_build_kitty_png(rgb, 16, 12, buf, out_len, st, use_sync=.true., &
       disp_cols=120, disp_rows=36)
  call expect(status_is_ok(st) .and. &
       index(buf(1:out_len), ESC // '_Ga=T,f=100,i=1,p=1,c=120,r=36,q=2,m=') > 0, &
       'Kitty payload emits c=cols,r=rows terminal cell scaling when requested')

  call gfx_build_kitty_png(rgb, 16, 12, buf, out_len, st, use_sync=.true., frame_no=2, image_id=7)
  call expect(status_is_ok(st) .and. out_len > 80, 'Kitty animation frame 2 payload non-empty')
  call expect(index(buf(1:out_len), ESC // '_Ga=f,r=1,X=1,f=100,i=7,q=2,m=') > 0, &
       'Kitty frame_no>1 emits in-place root frame replacement a=f,r=1,X=1')
  call expect(index(buf(1:out_len), ESC // '[H') == 0, &
       'Kitty animation frame replacement skips redundant cursor_home')

  call gfx_build_kitty_anim_ctrl(7, 2, 33, buf, out_len, anim_state=3)
  call expect(out_len > 16 .and. &
       index(buf(1:out_len), ESC // '_Ga=a,i=7,s=3,r=2,z=33,q=2;' // ESC // '\') == 1, &
       'Kitty animation control emits valid a=a command')

  ! 4. DEC Sixel graphics sequence (DCS header, compact palette, persistent palette reuse, ST).
  call gfx_build_sixel(rgb, 16, 12, buf, six_full_len, st, use_sync=.true., emit_palette=.true.)
  out_len = six_full_len
  call expect(status_is_ok(st) .and. out_len > 40, 'Sixel payload non-empty')
  call expect(index(buf(1:out_len), ESC // 'P0;0;0q"1;1;16;12') > 0, &
       'Sixel payload has valid opaque DCS header and raster attributes')
  call expect(index(buf(1:out_len), '#0;2;') > 0 .and. index(buf(1:out_len), '-') > 0 .and. &
       index(buf(1:out_len), ESC // '\') > 0, 'Sixel payload has compacted palette #0, band newline, and ST')

  call gfx_build_sixel_palette_init(buf, out_len)
  call expect(out_len > 2500 .and. index(buf(1:out_len), ESC // '[?1070l') == 1 .and. &
       index(buf(1:out_len), '#0;2;') > 0 .and. index(buf(1:out_len), '#231;2;') > 0 .and. &
       index(buf(1:out_len), ESC // '\') > 0, &
       'Sixel palette init disables private registers and defines 0..231 palette')

  call gfx_build_sixel(rgb, 16, 12, buf, six_reuse_len, st, use_sync=.true., emit_palette=.false.)
  call expect(status_is_ok(st) .and. six_reuse_len > 20 .and. six_reuse_len < six_full_len .and. &
       index(buf(1:six_reuse_len), ';2;') == 0 .and. index(buf(1:six_reuse_len), ESC // '\') > 0, &
       'Sixel emit_palette=.false. omits palette definitions and cuts payload size')
  block
    integer, allocatable :: noisy(:, :, :)
    integer :: ni, nj
    allocate(noisy(3, 64, 36))
    do nj = 1, 36
      do ni = 1, 64
        noisy(1, ni, nj) = mod(ni * 53 + nj * 97, 256)
        noisy(2, ni, nj) = mod(ni * 131 + nj * 29, 256)
        noisy(3, ni, nj) = mod(ni * 73 + nj * 173, 256)
      end do
    end do
    call gfx_build_sixel(noisy, 64, 36, buf, out_len, st, use_sync=.true.)
    call expect(status_is_ok(st) .and. out_len > 200 .and. &
         index(buf(1:out_len), ESC // '\') > 0, &
         'high-entropy 64x36 Sixel frame closes cleanly with ST terminator')
    call gfx_build_sixel(noisy, 64, 36, buf, six_reuse_len, st, use_sync=.true., max_colors=48)
    call expect(status_is_ok(st) .and. six_reuse_len > 100 .and. &
         index(buf(1:six_reuse_len), ESC // '\') > 0, &
         'potato max_colors=48 Sixel frame closes cleanly with ST terminator')
    deallocate(noisy)
  end block
  block
    logical :: pk, ps
    character(len=64) :: adv_da
    adv_da = ESC // '[?999999999999999999;4c'
    call parse_gfx_probe_reply(adv_da, len_trim(adv_da), pk, ps)
    call expect((.not. pk) .and. ps, 'DA1 parser guards huge numbers without integer overflow')
    adv_da = ESC // '[?999999999999999999c'
    call parse_gfx_probe_reply(adv_da, len_trim(adv_da), pk, ps)
    call expect((.not. pk) .and. (.not. ps), 'DA1 overflow guard never spoofs Sixel attribute 4')
  end block

  ! 5. Unicode 13 Sextants (2x3 subpixels/cell) in truecolor, 256, and zero-ESC plain.
  call gfx_build_sextant_frame(rgb, 16, 12, MODE_TRUE, buf, out_len, st)
  call expect(status_is_ok(st) .and. out_len > 40 .and. index(buf(1:out_len), ESC // '[38;2;') > 0, &
       'Sextant truecolor frame emits 24-bit SGR and 2x3 glyphs')
  call gfx_build_sextant_frame(rgb, 16, 12, MODE_256, buf, out_len, st)
  call expect(status_is_ok(st) .and. index(buf(1:out_len), ESC // '[38;5;') > 0, &
       'Sextant 256-color frame emits xterm-256 SGR')
  call gfx_build_sextant_frame(rgb, 16, 12, MODE_PLAIN, buf, out_len, st)
  call expect(status_is_ok(st) .and. index(buf(1:out_len), ESC) == 0, &
       'Sextant MODE_PLAIN emits zero ESC bytes')

  ! 6. Unicode Braille (2x4 dots/cell) oscilloscope vector frame.
  call palette_init(lut, THEME_P31, st)
  call gfx_build_braille_frame(field, 16, 12, lut, MODE_TRUE, buf, out_len, st)
  call expect(status_is_ok(st) .and. out_len > 40 .and. index(buf(1:out_len), achar(226)) > 0, &
       'Braille truecolor frame emits UTF-8 U+2800..U+28FF glyphs')
  call gfx_build_braille_frame(field, 16, 12, lut, MODE_256, buf, out_len, st)
  call expect(status_is_ok(st) .and. index(buf(1:out_len), ESC // '[38;5;') > 0 .and. &
       index(buf(1:out_len), '48;2;') == 0, &
       'Braille 256-color frame emits xterm-256 SGR with zero 24-bit 48;2; leakage')
  call gfx_build_braille_frame(field, 16, 12, lut, MODE_PLAIN, buf, out_len, st)
  call expect(status_is_ok(st) .and. index(buf(1:out_len), ESC) == 0, &
       'Braille MODE_PLAIN emits zero ESC bytes')

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_gfx: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_gfx: all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_gfx
