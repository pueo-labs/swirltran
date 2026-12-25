!> Unit and RFC-vector checks for the zero-dependency PNG writer (swirltran_png).
program check_png
  use swirltran_kinds, only: sp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_palette, only: THEME_AMBER, DISPLAY_CRT
  use swirltran_gif, only: write_gif, write_rgb_gif_pair, gif_writer_t, gif_begin, &
       gif_add_field_frame, gif_finish
  use swirltran_rng, only: swirl_demo_field
  use swirltran_png, only: crc32_bytes, adler32_bytes, encode_rgb_png_bytes, write_rgb_png, &
       write_field_png, write_palette_sheet_png, write_cinema_png, &
       write_bench_card_png, write_quad_rgb_showcase_png, MAX_PNG_DIM, &
       apng_writer_t, apng_begin, apng_add_field_frame, apng_add_rgb_frame, &
       apng_finish, verify_png_file
  implicit none

  integer :: failures, i, u, ios, fsize, vw, vh, vframes, mem_len
  type(apng_writer_t) :: aw
  type(gif_writer_t) :: gw
  character(len=1), allocatable :: mem_png(:)
  character(len=1) :: v_crc(9), v_adler(9), iend_tag(4)
  character(len=9), parameter :: S_CRC   = '123456789'
  character(len=9), parameter :: S_ADLER = 'Wikipedia'
  character(len=4), parameter :: S_IEND  = 'IEND'
  integer(i64), parameter :: REF_CRC   = 3421780262_i64  ! 0xCBF43926
  integer(i64), parameter :: REF_ADLER =  300286872_i64  ! 0x11E60398
  integer(i64), parameter :: REF_IEND  = 2923585666_i64  ! 0xAE426082
  integer :: rgb(3, 4, 3)
  real(sp) :: field(16, 12)
  type(status_t) :: st
  character(len=1), allocatable :: raw(:)
  character(len=*), parameter :: TMP_PNG = 'swirltran_test_check.png'
  character(len=16) :: b_names(2)
  integer :: b_nx(2), b_ny(2)
  real(sp) :: b_mac(2), b_mfps(2), b_lbm(2), b_lfps(2)

  failures = 0
  call check_gif()

  ! 1. Canonical IEEE 802.3 CRC-32 and RFC 1950 Adler-32 reference vectors.
  do i = 1, 9
    v_crc(i) = S_CRC(i:i)
    v_adler(i) = S_ADLER(i:i)
  end do
  do i = 1, 4
    iend_tag(i) = S_IEND(i:i)
  end do
  call expect(crc32_bytes(v_crc, 9) == REF_CRC, 'CRC-32("123456789") == 0xCBF43926')
  call expect(adler32_bytes(v_adler, 9) == REF_ADLER, 'Adler-32("Wikipedia") == 0x11E60398')
  call expect(crc32_bytes(iend_tag, 4) == REF_IEND, 'CRC-32("IEND") == 0xAE426082')

  ! 2. Bounds checks reject invalid paths and oversized dimensions.
  rgb = 128
  call write_rgb_png('', rgb, 4, 3, st)
  call expect(.not. status_is_ok(st), 'reject empty path')
  call write_rgb_png(TMP_PNG, rgb, MAX_PNG_DIM + 1, 1, st)
  call expect(.not. status_is_ok(st), 'reject width > MAX_PNG_DIM')

  ! 3. Write tiny 4x3 RGB PNG and inspect binary header + IEND trailer.
  call write_rgb_png(TMP_PNG, rgb, 4, 3, st)
  call expect(status_is_ok(st), 'write_rgb_png 4x3 succeeded')
  field = 0.5_sp
  call write_field_png(TMP_PNG, field, 16, 12, THEME_AMBER, 1, st, new_file=.true.)
  call expect(.not. status_is_ok(st), 'numbered field snapshot refuses to replace an existing file')
  call verify_png_file(TMP_PNG, vw, vh, vframes, st)
  call expect(status_is_ok(st) .and. vw == 4 .and. vh == 3, 'refused field snapshot keeps original PNG intact')
  call write_rgb_png(TMP_PNG, rgb, 4, 3, st, new_file=.true.)
  call expect(.not. status_is_ok(st), 'numbered RGB snapshot refuses to replace an existing file')
  call apng_begin(aw, TMP_PNG, 4, 3, 1, 16, st, pad=0, new_file=.true.)
  call expect(.not. status_is_ok(st) .and. .not. aw%active, 'exclusive APNG preserves existing file')
  call verify_png_file(TMP_PNG, vw, vh, vframes, st)
  call expect(status_is_ok(st) .and. vw == 4 .and. vh == 3 .and. vframes == 1, 'refused APNG keeps original PNG intact')

  inquire(file=TMP_PNG, size=fsize, iostat=ios)
  call expect(ios == 0 .and. fsize > 60, 'PNG file size valid')
  allocate(raw(fsize))
  open(newunit=u, file=TMP_PNG, access='stream', form='unformatted', &
       action='read', status='old', iostat=ios)
  call expect(ios == 0, 'open generated PNG for verification')
  read(u, iostat=ios) raw
  close(u, status='delete', iostat=ios)

  ! Verify 8-byte PNG signature and IHDR tag at bytes 13..16.
  call expect(iachar(raw(1)) == 137 .and. raw(2) == 'P' .and. &
              raw(3) == 'N' .and. raw(4) == 'G', 'PNG magic signature valid')
  call expect(raw(13) == 'I' .and. raw(14) == 'H' .and. &
              raw(15) == 'D' .and. raw(16) == 'R', 'IHDR chunk present')
  ! Verify IEND trailer at end of file (0 length + "IEND" + 0xAE426082).
  call expect(raw(fsize - 7) == 'I' .and. raw(fsize - 6) == 'E' .and. &
              raw(fsize - 5) == 'N' .and. raw(fsize - 4) == 'D', 'IEND chunk at EOF')
  call expect(iachar(raw(fsize - 3)) == 174 .and. iachar(raw(fsize - 2)) == 66 .and. &
              iachar(raw(fsize - 1)) == 96 .and. iachar(raw(fsize)) == 130, &
              'IEND CRC matches 0xAE426082')
  deallocate(raw)

  ! 4. Write field PNG and palette sheet PNG cleanly, then delete temp files.
  call swirl_demo_field(field, 16, 12, 10, 42_i64)
  call write_field_png(TMP_PNG, field, 16, 12, THEME_AMBER, 2, st)
  call expect(status_is_ok(st), 'write_field_png succeeded')
  open(newunit=u, file=TMP_PNG, status='old', iostat=ios)
  if (ios == 0) close(u, status='delete', iostat=ios)

  call write_palette_sheet_png(TMP_PNG, st)
  call expect(status_is_ok(st), 'write_palette_sheet_png succeeded')
  call verify_png_file(TMP_PNG, vw, vh, vframes, st)
  call expect(status_is_ok(st) .and. vw == 540 .and. vh == 270 .and. vframes == 1, &
       'verify_png_file validates palette sheet dimensions and every CRC-32')
  open(newunit=u, file=TMP_PNG, status='old', iostat=ios)
  if (ios == 0) close(u, status='delete', iostat=ios)

  ! 5. Pure-Fortran Animated PNG (APNG) 4-frame stream round-trip & CRC verification.
  call apng_begin(aw, TMP_PNG, 16, 12, 2, 15, st)
  call expect(status_is_ok(st), 'apng_begin 16x12 succeeded')
  do i = 1, 4
    call swirl_demo_field(field, 16, 12, i * 5, 42_i64)
    call apng_add_field_frame(aw, field, THEME_AMBER, st)
    call expect(status_is_ok(st), 'apng_add_field_frame succeeded')
  end do
  call apng_finish(aw, st)
  call expect(status_is_ok(st), 'apng_finish patched acTL and closed cleanly')
  call verify_png_file(TMP_PNG, vw, vh, vframes, st)
  call expect(status_is_ok(st) .and. vw == 48 .and. vh == 40 .and. vframes == 4, &
       'verify_png_file validates 4-frame APNG acTL/fcTL/fdAT sequence and CRCs')
  call test_frame_structure()
  open(newunit=u, file=TMP_PNG, status='old', iostat=ios)
  if (ios == 0) close(u, status='delete', iostat=ios)

  ! 6. Zero-frame APNG must fail apng_finish cleanly (no invalid 0-frame file).
  call apng_begin(aw, TMP_PNG, 16, 12, 1, 10, st)
  call expect(status_is_ok(st), 'apng_begin for 0-frame test succeeded')
  call apng_finish(aw, st)
  call expect(.not. status_is_ok(st), 'apng_finish rejects 0-frame APNG cleanly')
  open(newunit=u, file=TMP_PNG, status='old', iostat=ios)
  if (ios == 0) close(u, status='delete', iostat=ios)

  ! 7. Cinema Catmull-Rom PNG (with CRT optics & DEFLATE compression) + Benchmark Scorecard PNG.
  call write_cinema_png(TMP_PNG, field, 16, 12, THEME_AMBER, 160, 96, &
       'Jupiter Cinema', '160x96 ~ amber', st, display_profile=DISPLAY_CRT)
  call expect(status_is_ok(st), 'write_cinema_png with CRT optics succeeded')
  inquire(file=TMP_PNG, size=fsize, iostat=ios)
  call expect(ios == 0 .and. fsize < 160 * 96 * 3, &
       'pure-Fortran DEFLATE compresses cinema PNG below raw RGB size')
  call verify_png_file(TMP_PNG, vw, vh, vframes, st)
  call expect(status_is_ok(st) .and. vw == 160 .and. vh == 96 .and. vframes == 1, &
       'verify_png_file validates cinema PNG dimensions and CRCs')
  open(newunit=u, file=TMP_PNG, status='old', iostat=ios)
  if (ios == 0) close(u, status='delete', iostat=ios)

  ! 7b. In-memory PNG byte encoder + streaming delta GIF writer.
  call encode_rgb_png_bytes(rgb, 4, 3, mem_png, mem_len, st)
  call expect(status_is_ok(st) .and. mem_len > 60 .and. iachar(mem_png(1)) == 137 .and. &
       mem_png(2) == 'P', 'encode_rgb_png_bytes emits valid in-memory PNG')
  if (allocated(mem_png)) deallocate(mem_png)

  call gif_begin(gw, 'swirltran_test_stream.gif', 16, 12, 2, 12, THEME_AMBER, st)
  call expect(status_is_ok(st), 'gif_begin 16x12 succeeded')
  do i = 1, 3
    call swirl_demo_field(field, 16, 12, i * 4, 42_i64)
    call gif_add_field_frame(gw, field, st, display_profile=DISPLAY_CRT)
    call expect(status_is_ok(st), 'gif_add_field_frame succeeded')
  end do
  call gif_finish(gw, st)
  call expect(status_is_ok(st), 'gif_finish finalized streaming delta GIF')
  inquire(file='swirltran_test_stream.gif', size=fsize, iostat=ios)
  call expect(ios == 0 .and. fsize > 800, 'streaming delta GIF has valid byte size')
  open(newunit=u, file='swirltran_test_stream.gif', status='old', iostat=ios)
  if (ios == 0) close(u, status='delete', iostat=ios)

  ! 7c. Direct 24-bit RGB APNG streaming frames via apng_add_rgb_frame.
  block
    type(apng_writer_t) :: aw_rgb
    integer :: frgb(3, 8, 6), bad_rgb(3, 4, 4), kf
    call apng_begin(aw_rgb, TMP_PNG, 8, 6, 1, 10, st, pad=0)
    call expect(status_is_ok(st), 'apng_begin 8x6 RGB stream succeeded')
    bad_rgb = 0
    call apng_add_rgb_frame(aw_rgb, bad_rgb, st)
    call expect(.not. status_is_ok(st), 'apng_add_rgb_frame rejects mismatched canvas size')
    do kf = 1, 3
      frgb(1, :, :) = 40 * kf
      frgb(2, :, :) = 255 - 30 * kf
      frgb(3, :, :) = 80
      call apng_add_rgb_frame(aw_rgb, frgb, st)
      call expect(status_is_ok(st), 'apng_add_rgb_frame succeeded')
    end do
    call apng_finish(aw_rgb, st)
    call expect(status_is_ok(st), 'apng_finish finalized 3-frame RGB APNG')
    call verify_png_file(TMP_PNG, vw, vh, vframes, st)
    call expect(status_is_ok(st) .and. vw == 8 .and. vh == 6 .and. vframes == 3, &
         'verify_png_file validates 3-frame direct RGB APNG')
    open(newunit=u, file=TMP_PNG, status='old', iostat=ios)
    if (ios == 0) close(u, status='delete', iostat=ios)
  end block

  b_names = ['Retro CRT       ', '4K UHD          ']
  b_nx = [160, 3840]; b_ny = [96, 2160]
  b_mac = [120.0_sp, 95.0_sp]; b_mfps = [7800.0_sp, 11.5_sp]
  b_lbm = [145.0_sp, 110.0_sp]; b_lfps = [9400.0_sp, 13.3_sp]
  call write_bench_card_png(TMP_PNG, 'gfortran 16.2.0', 42.5_sp, 1180, 'RETRO CRT READY', &
       2, b_names, b_nx, b_ny, b_mac, b_mfps, b_lbm, b_lfps, st)
  call expect(status_is_ok(st), 'write_bench_card_png succeeded')
  call verify_png_file(TMP_PNG, vw, vh, vframes, st)
  call expect(status_is_ok(st) .and. vw == 960 .and. vh == 560 .and. vframes == 1, &
       'verify_png_file validates benchmark scorecard PNG dimensions and CRCs')

  ! 7d. Wave 45 Flagship 24-bit RGB 2x2 Quad Command Wall PNG (1120x688).
  block
    integer :: p1(3, 16, 12), p2(3, 16, 12), p3(3, 16, 12), p4(3, 16, 12), bad_p(3, 4, 4)
    p1(1, :, :) = 30;  p1(2, :, :) = 140; p1(3, :, :) = 220
    p2(1, :, :) = 240; p2(2, :, :) = 160; p2(3, :, :) = 50
    p3(1, :, :) = 120; p3(2, :, :) = 210; p3(3, :, :) = 200
    p4(1, :, :) = 230; p4(2, :, :) = 90;  p4(3, :, :) = 190
    bad_p = 0
    call write_quad_rgb_showcase_png(TMP_PNG, bad_p, 4, 4, p2, 16, 12, p3, 16, 12, p4, 16, 12, &
         'A', 'eqA', 'B', 'eqB', 'C', 'eqC', 'D', 'eqD', 'footer', st)
    call expect(.not. status_is_ok(st), 'write_quad_rgb_showcase_png rejects tiny panel')
    call write_quad_rgb_showcase_png(TMP_PNG, p1, 16, 12, p2, 16, 12, p3, 16, 12, p4, 16, 12, &
         'Blue Marble Earth', 'Rossby-Haurwitz', '3D Vortex Rings', 'D3Q19 LBM', &
         'Mach-3 Bow Shock', 'MUSCL-HLLC Euler', 'Orszag-Tang MHD', 'Flux-CT div(B)=0', &
         '4 live 24-bit engines', st)
    call expect(status_is_ok(st), 'write_quad_rgb_showcase_png succeeded')
    call verify_png_file(TMP_PNG, vw, vh, vframes, st)
    call expect(status_is_ok(st) .and. vw == 1120 .and. vh == 688 .and. vframes == 1, &
         'verify_png_file validates 1120x688 Flagship RGB Quad Wall PNG')
  end block
  open(newunit=u, file=TMP_PNG, status='old', iostat=ios)
  if (ios == 0) close(u, status='delete', iostat=ios)

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_png: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_png: all passed'

contains

  subroutine test_frame_structure()
    character(len=1), allocatable :: original(:), copy(:)
    integer :: unit, n, pos, last_data, second_ctl, seq

    inquire(file=TMP_PNG, size=n)
    allocate(original(n))
    open(newunit=unit, file=TMP_PNG, access='stream', form='unformatted', status='old')
    read(unit) original
    close(unit)
    ! The test writer emits IHDR, acTL, fcTL, IDAT and three fcTL/fdAT pairs.
    second_ctl = next_chunk(original, 92)
    pos = second_ctl
    do while (pos < n - 11)
      last_data = pos
      pos = next_chunk(original, pos)
    end do
    ! Removing an entire chunk preserves every CRC and the declared frame count.
    call check_stream([original(:last_data-1), original(n-11:)], 0, 'reject last frame without data')
    copy = original
    copy(69) = achar(49)
    call repair_crc(copy, 54)
    call check_stream(copy, 0, 'reject first frame wider than canvas with valid CRC')
    copy = original
    copy(second_ctl + 23) = achar(1)
    call repair_crc(copy, second_ctl)
    call check_stream(copy, 0, 'reject nonzero offset on full-size frame')
    copy = original
    copy(87) = achar(2)
    call repair_crc(copy, 54)
    call check_stream(copy, 0, 'reject undefined blend operation')
    copy = original
    copy(25) = achar(1)
    call repair_crc(copy, 9)
    call check_stream(copy, 0, 'reject illegal 1-bit RGB')
    copy = original
    copy(last_data + 11) = achar(19)
    call repair_crc(copy, last_data)
    call check_stream(copy, 0, 'reject skipped sequence number')
    copy = original
    copy(n-12) = achar(ieor(iachar(copy(n-12)), 1))
    call check_stream(copy, 0, 'reject damaged frame CRC')
    call check_stream(original(:n-1), 0, 'reject short IEND')
    call check_stream([original, achar(0)], 0, 'reject data after IEND')
    ! Also exercise the other legal layout. A static default image can
    ! precede the animation and has no frame control or sequence number.
    copy = original
    copy(45) = achar(3)
    call repair_crc(copy, 34)
    pos = second_ctl
    seq = 0
    do while (pos < n - 11)
      copy(pos+11) = achar(seq)
      call repair_crc(copy, pos)
      pos = next_chunk(copy, pos)
      seq = seq + 1
    end do
    call check_stream([copy(:53), copy(92:)], 3, 'accept static default plus three animation frames')
  end subroutine test_frame_structure

  pure integer function next_chunk(buf, pos)
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: pos
    integer :: k, n
    n = 0
    do k = pos, pos+3
      n = 256*n + iachar(buf(k))
    end do
    next_chunk = pos + 12 + n
  end function next_chunk

  subroutine repair_crc(buf, pos)
    character(len=1), intent(inout) :: buf(:)
    integer, intent(in) :: pos
    integer :: k, first_crc
    integer(i64) :: crc
    first_crc = next_chunk(buf, pos) - 4
    crc = crc32_bytes(buf(pos+4:first_crc-1), first_crc - pos - 4)
    do k = 0, 3
      buf(first_crc+k) = achar(int(ibits(crc, 24-8*k, 8)))
    end do
  end subroutine repair_crc

  subroutine check_stream(buf, expected_frames, label)
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: expected_frames
    character(len=*), intent(in) :: label
    integer :: unit, w, h, frames
    type(status_t) :: result
    open(newunit=unit, file=TMP_PNG, access='stream', form='unformatted', status='replace')
    write(unit) buf
    close(unit)
    call verify_png_file(TMP_PNG, w, h, frames, result)
    call expect((status_is_ok(result) .eqv. (expected_frames > 0)) .and. frames == expected_frames, label)
  end subroutine check_stream

  subroutine check_gif()
    character(len=*), parameter :: path='swirltran_test_loop.gif'
    character :: frame(3,1,2), bytes(854)
    integer :: palette(3,0:255), unit, err
    type(status_t) :: result
    palette = 0
    palette(:,1) = [255,128,0]
    palette(:,2) = [0,255,128]
    frame(:,1,1) = [char(0),char(1),char(2)]
    frame(:,1,2) = char(2)
    call write_gif('../bad.gif', frame, palette, 10, result)
    call expect(.not.status_is_ok(result), 'reject GIF traversal')
    call write_gif(path, frame, palette, 0, result)
    call expect(.not.status_is_ok(result), 'reject zero GIF delay')
    call write_gif(path, frame, palette, 10, result)
    call expect(status_is_ok(result), 'write two-frame GIF')
    if (.not.status_is_ok(result)) return
    open(newunit=unit, file=path, access='stream', form='unformatted', status='old')
    read(unit,iostat=err) bytes
    close(unit,status='delete')
    call expect(err==0, 'two complete GIF frames')
    if (err/=0) return
    call expect(all(ichar(bytes(1:10))==[71,73,70,56,57,97,3,0,1,0]), 'GIF89a header and dimensions')
    call expect(all(ichar(bytes(796:800))==[3,1,0,0,0]), 'GIF repeats indefinitely')
    ! Packed 9-bit codes [clear,0,1,2,end] and [clear,2,258,end].
    call expect(all(ichar(bytes(820:827))==[6,0,1,4,16,16,16,0]), 'GIF literal codes and terminator')
    call expect(all(ichar(bytes(847:854))==[5,0,5,8,12,8,0,59]), 'GIF dictionary reference and trailer')

    ! Verify Wave 85 24-bit RGB quantizer + transparent-delta GIF pair.
    block
      integer :: rgb_seq(3, 8, 6, 3), f, x, y, sz_p, sz_f
      character(len=6) :: hdr
      rgb_seq = 0
      do f = 1, 3
        do y = 1, 6
          do x = 1, 8
            rgb_seq(:, x, y, f) = [min(255, 25 * x + 15 * f), min(255, 35 * y), 180]
          end do
        end do
      end do
      call write_rgb_gif_pair('swirltran_test_rgb_prev.gif', 'swirltran_test_rgb_full.gif', &
           rgb_seq, 8, 6, 3, 8, result, preview_div=2)
      call expect(status_is_ok(result), 'write_rgb_gif_pair writes transparent-delta GIF pair')
      if (status_is_ok(result)) then
        open(newunit=unit, file='swirltran_test_rgb_prev.gif', access='stream', form='unformatted', status='old')
        inquire(unit=unit, size=sz_p)
        read(unit, iostat=err) hdr
        close(unit, status='delete')
        call expect(err == 0 .and. hdr == 'GIF89a' .and. sz_p > 800, 'RGB preview GIF valid')
        open(newunit=unit, file='swirltran_test_rgb_full.gif', access='stream', form='unformatted', status='old')
        inquire(unit=unit, size=sz_f)
        read(unit, iostat=err) hdr
        close(unit, status='delete')
        call expect(err == 0 .and. hdr == 'GIF89a' .and. sz_f > 800, 'RGB full GIF valid')
      end if
    end block
  end subroutine check_gif

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_png
