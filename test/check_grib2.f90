!> Suite #51: Pure-Fortran GRIB2 reader verification and malformed-input security tests (Issue #121).
program check_grib2
  use, intrinsic :: iso_fortran_env, only: error_unit
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_scene, only: scene_pack_t, scene_destroy
  use swirltran_scene_display, only: scene_prov_t, scene_is_nodata
  use swirltran_grib2, only: grib2_read_to_scene_pack, grib2_write_info, &
       grib2_write_info_json, grib2_is_grib2_file, grib2_decode_ccsds_raw
  implicit none

  call test_fixture_all_templates()
  call test_ccsds_branches()
  call test_t53_order1_and_scan_modes()
  call test_multistep_and_global_roll()
  call test_lambert_conformal_t330()
  call test_security_malformed_inputs()

  print '(a)', 'check_grib2: all passed'

contains

  subroutine assert_true(cond, msg)
    logical, intent(in) :: cond
    character(len=*), intent(in) :: msg
    if (.not. cond) then
      write(error_unit, '(a,a)') 'FAIL check_grib2: ', trim(msg)
      error stop 1
    end if
  end subroutine assert_true

  subroutine field_summary(sc, fidx, vmin, vmax, vmean, nval, nnod)
    type(scene_pack_t), intent(in) :: sc
    integer, intent(in) :: fidx
    real(dp), intent(out) :: vmin, vmax, vmean
    integer, intent(out) :: nval, nnod
    integer :: i, j
    real(dp) :: s, v
    vmin = 1.0e30_dp; vmax = -1.0e30_dp; s = 0.0_dp
    nval = 0; nnod = 0
    do j = 1, sc%ny
      do i = 1, sc%nx
        if (scene_is_nodata(sc%data(i, j, fidx, 1), sc%nodata_value)) then
          nnod = nnod + 1
        else
          v = real(sc%data(i, j, fidx, 1), dp)
          vmin = min(vmin, v)
          vmax = max(vmax, v)
          s = s + v
          nval = nval + 1
        end if
      end do
    end do
    vmean = merge(s / real(max(1, nval), dp), 0.0_dp, nval > 0)
  end subroutine field_summary

  subroutine test_fixture_all_templates()
    character(len=*), parameter :: FIXT = 'scenarios/grib2_sample.grib2'
    type(scene_pack_t) :: sc, sc1
    type(scene_prov_t) :: prov, prov1
    type(status_t) :: st
    real(dp) :: vmin, vmax, vmean
    integer :: nval, nnod, u, ios

    call assert_true(grib2_is_grib2_file(FIXT), 'grib2_is_grib2_file should recognize fixture')
    call assert_true(.not. grib2_is_grib2_file('fpm.toml'), 'grib2_is_grib2_file must reject text file')

    call grib2_read_to_scene_pack(FIXT, sc, prov, st)
    call assert_true(status_is_ok(st), 'fixture read failed: ' // trim(st%message))
    call assert_true(sc%nx == 16 .and. sc%ny == 9 .and. sc%nfields == 6, 'fixture shape 16x9x6')
    call assert_true(prov%has_bbox .and. abs(prov%lat_min - (-80.0_dp)) < 1.0e-3_dp .and. &
                     abs(prov%lat_max - 80.0_dp) < 1.0e-3_dp, 'fixture lat bbox')

    ! Msg 1: Template 5.3 PRMSL (ecCodes: min=99029.7, max=103724, avg=101324)
    call field_summary(sc, 1, vmin, vmax, vmean, nval, nnod)
    call assert_true(nval == 144 .and. nnod == 0, 'msg1 PRMSL counts')
    call assert_true(abs(vmin - 99029.7_dp) < 1.0_dp .and. abs(vmax - 103724.0_dp) < 1.0_dp .and. &
                     abs(vmean - 101324.0_dp) < 1.0_dp, 'msg1 PRMSL T5.3 values match ecCodes')

    ! Msg 2: Template 5.42 TMP 2m (ecCodes: min=254.002, max=291.002, avg=270.914)
    call field_summary(sc, 2, vmin, vmax, vmean, nval, nnod)
    call assert_true(nval == 144 .and. nnod == 0, 'msg2 TMP counts')
    call assert_true(abs(vmin - 254.002_dp) < 1.0e-2_dp .and. abs(vmax - 291.002_dp) < 1.0e-2_dp .and. &
                     abs(vmean - 270.914_dp) < 1.0e-2_dp, 'msg2 TMP T5.42 values match ecCodes')

    ! Msg 3: Template 5.0 UGRD 10m (ecCodes: min=-14.6494, max=15.5068, avg=1.92369)
    call field_summary(sc, 3, vmin, vmax, vmean, nval, nnod)
    call assert_true(nval == 144 .and. nnod == 0, 'msg3 UGRD counts')
    call assert_true(abs(vmin - (-14.6494_dp)) < 1.0e-3_dp .and. abs(vmax - 15.5068_dp) < 1.0e-3_dp .and. &
                     abs(vmean - 1.92369_dp) < 1.0e-3_dp, 'msg3 UGRD T5.0 values match ecCodes')

    ! Msg 4: Template 5.2 VGRD 10m (ecCodes: min=-7.93332, max=7.92606, avg=-0.694603)
    call field_summary(sc, 4, vmin, vmax, vmean, nval, nnod)
    call assert_true(nval == 144 .and. nnod == 0, 'msg4 VGRD counts')
    call assert_true(abs(vmin - (-7.93332_dp)) < 1.0e-3_dp .and. abs(vmax - 7.92606_dp) < 1.0e-3_dp .and. &
                     abs(vmean - (-0.694603_dp)) < 1.0e-3_dp, 'msg4 VGRD T5.2 values match ecCodes')

    ! Msg 5: Template 5.42 0-bit constant TP sfc (ecCodes: all 0.0)
    call field_summary(sc, 5, vmin, vmax, vmean, nval, nnod)
    call assert_true(nval == 144 .and. nnod == 0 .and. vmin == 0.0_dp .and. vmax == 0.0_dp, &
                     'msg5 TP 0-bit constant field')

    ! Msg 6: Template 5.42 CCSDS + Section 6 bitmap SST sfc (ecCodes: min=275.045, max=293.998, avg=283.895)
    call field_summary(sc, 6, vmin, vmax, vmean, nval, nnod)
    call assert_true(nval == 115 .and. nnod == 29, 'msg6 SST bitmap counts 115/29')
    call assert_true(abs(vmin - 275.045_dp) < 1.0e-2_dp .and. abs(vmax - 293.998_dp) < 1.0e-2_dp .and. &
                     abs(vmean - 283.895_dp) < 1.0e-2_dp, 'msg6 SST T5.42+bitmap values match ecCodes')

    ! Selection by var_name and msg_index
    call grib2_read_to_scene_pack(FIXT, sc1, prov1, st, var_name='TMP')
    call assert_true(status_is_ok(st) .and. sc1%nfields == 1 .and. trim(sc1%field_names(1)) == 'TMP', &
                     'var_name=TMP selection')
    call assert_true(maxval(abs(sc1%data(:, :, 1, 1) - sc%data(:, :, 2, 1))) == 0.0_sp, &
                     'var_name=TMP exact parity')
    call scene_destroy(sc1)

    call grib2_read_to_scene_pack(FIXT, sc1, prov1, st, msg_index=6)
    call assert_true(status_is_ok(st) .and. sc1%nfields == 1 .and. trim(sc1%field_names(1)) == 'SST', &
                     'msg_index=6 selection')
    call scene_destroy(sc1)

    call grib2_read_to_scene_pack(FIXT, sc1, prov1, st, var_name='NO_SUCH_VAR')
    call assert_true(.not. status_is_ok(st), 'unknown var_name rejected')

    call grib2_read_to_scene_pack(FIXT, sc1, prov1, st, msg_index=99)
    call assert_true(.not. status_is_ok(st), 'out-of-range msg_index rejected')

    ! Inventory text and JSON writers
    open(newunit=u, status='scratch', action='readwrite', iostat=ios)
    call assert_true(ios == 0, 'open scratch for info')
    call grib2_write_info(u, FIXT, st)
    call assert_true(status_is_ok(st), 'grib2_write_info ok')
    call grib2_write_info_json(u, FIXT, st)
    call assert_true(status_is_ok(st), 'grib2_write_info_json ok')
    close(u)

    call scene_destroy(sc)
    print '(a)', '[GRIB2 Fixture 6 msgs: T5.0/5.2/5.3/5.42/0b/bitmap] PASS'
  end subroutine test_fixture_all_templates

  subroutine test_ccsds_branches()
    character(len=1) :: buf(32)
    integer(i64) :: outv(32)
    type(status_t) :: st

    ! 1. Restricted 4-bit zero-block on ref block:
    !    id_len=2 ('00'), ext=0 ('0'), ref=3 ('0011'), fs=0 ('1' -> 1 zero block) -> 00000111 = 0x07
    buf = achar(0)
    buf(1) = achar(7)
    call grib2_decode_ccsds_raw(buf, 1, 8_i64, 4, 8, 2, 8 + 16, outv, st)
    call assert_true(status_is_ok(st), 'CCSDS restricted 4-bit zero-block ok')
    call assert_true(all(outv(1:8) == 3_i64), 'CCSDS restricted 4-bit constant 3')

    ! 2. Restricted 2-bit zero-block on ref block:
    !    id_len=1 ('0'), ext=0 ('0'), ref=1 ('01'), fs=0 ('1') -> 00011000 = 0x18
    buf = achar(0)
    buf(1) = achar(24)
    call grib2_decode_ccsds_raw(buf, 1, 8_i64, 2, 8, 2, 8 + 16, outv, st)
    call assert_true(status_is_ok(st) .and. all(outv(1:8) == 1_i64), 'CCSDS restricted 2-bit zero-block')

    ! 3. Zero-block ROS (fs=4 -> '00001') filling rsi=2 blocks (16 samples):
    !    nbits=8, id_len=3 ('000'), ext=0 ('0'), ref=42 (00101010), fs=4 (00001)
    !    bits: 0000_0010 1010_0000 1000_0000 -> 0x02, 0xA0, 0x80
    buf = achar(0)
    buf(1) = achar(2); buf(2) = achar(160); buf(3) = achar(128)
    call grib2_decode_ccsds_raw(buf, 3, 16_i64, 8, 8, 2, 8, outv, st)
    call assert_true(status_is_ok(st) .and. all(outv(1:16) == 42_i64), 'CCSDS zero-block ROS')

    ! 4. Second-extension without preprocess (8 samples: 0,0, 0,0, 0,0, 0,1):
    !    nbits=12, id_len=4 ('0000'), ext=1 ('1'), pairs: '1','1','1','001' -> 00001111 00100000 = 0x0F, 0x20
    buf = achar(0)
    buf(1) = achar(15); buf(2) = achar(32)
    call grib2_decode_ccsds_raw(buf, 2, 8_i64, 12, 8, 2, 0, outv, st)
    call assert_true(status_is_ok(st) .and. all(outv(1:7) == 0_i64) .and. outv(8) == 1_i64, &
                     'CCSDS second-extension non-ref')

    ! 5. Second-extension ON reference block (nbits=8, bs=8, rsi=2, preprocess):
    !    ref=50 (00110010), pairs (0, delta1=2 -> gamma=5='000001'), (0,0)->'1', (0,0)->'1', (0,0)->'1'
    !    id='000', ext='1', ref='00110010', pairs='000001 1 1 1'
    !    bits: 0001_0011 0010_0000 0111_1000 -> 0x13, 0x20, 0x78
    buf = achar(0)
    buf(1) = achar(19); buf(2) = achar(32); buf(3) = achar(120)
    call grib2_decode_ccsds_raw(buf, 3, 8_i64, 8, 8, 2, 8, outv, st)
    call assert_true(status_is_ok(st) .and. outv(1) == 50_i64 .and. all(outv(2:8) == 51_i64), &
                     'CCSDS second-extension ref block')

    ! 6. Signed uncompressed block without preprocess (nbits=8, id='111', 8 bytes: -1=0xFF, 0..6)
    !    bits: 111 11111111 00000000 00000001 00000010 00000011 00000100 00000101 00000110
    buf = achar(0)
    buf(1) = achar(255) ! 11111111
    buf(2) = achar(224) ! 111 00000
    buf(3) = achar(0)   ! 000 00000
    buf(4) = achar(32)  ! 001 00000
    buf(5) = achar(64)  ! 010 00000
    buf(6) = achar(96)  ! 011 00000
    buf(7) = achar(128) ! 100 00000
    buf(8) = achar(160) ! 101 00000
    buf(9) = achar(192) ! 110 00000
    call grib2_decode_ccsds_raw(buf, 9, 8_i64, 8, 8, 2, 1, outv, st)
    call assert_true(status_is_ok(st) .and. outv(1) == -1_i64 .and. outv(2) == 0_i64 .and. &
                     outv(8) == 6_i64, 'CCSDS signed uncompressed')

    print '(a)', '[GRIB2 CCSDS branches: restricted/ROS/SE-ref/signed] PASS'
  end subroutine test_ccsds_branches

  subroutine append_u8(buf, n, v)
    character(len=1), intent(inout) :: buf(:)
    integer, intent(inout) :: n
    integer, intent(in) :: v
    n = n + 1; buf(n) = achar(iand(v, 255))
  end subroutine append_u8

  subroutine append_u16(buf, n, v)
    character(len=1), intent(inout) :: buf(:)
    integer, intent(inout) :: n
    integer, intent(in) :: v
    call append_u8(buf, n, ishft(v, -8))
    call append_u8(buf, n, v)
  end subroutine append_u16

  subroutine append_u32(buf, n, v)
    character(len=1), intent(inout) :: buf(:)
    integer, intent(inout) :: n
    integer(i64), intent(in) :: v
    call append_u8(buf, n, int(shiftr(v, 24)))
    call append_u8(buf, n, int(shiftr(v, 16)))
    call append_u8(buf, n, int(shiftr(v, 8)))
    call append_u8(buf, n, int(v))
  end subroutine append_u32

  subroutine write_raw_file(path, buf, n)
    character(len=*), intent(in) :: path
    character(len=1), intent(in) :: buf(:)
    integer, intent(in) :: n
    integer :: u, ios
    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         status='replace', action='write', iostat=ios)
    call assert_true(ios == 0, 'write_raw_file open')
    write(u) buf(1:n)
    close(u)
  end subroutine write_raw_file

  subroutine remove_file_quiet(path)
    character(len=*), intent(in) :: path
    integer :: u, ios
    open(newunit=u, file=trim(path), status='old', iostat=ios)
    if (ios == 0) close(u, status='delete', iostat=ios)
  end subroutine remove_file_quiet

  !> Build a minimal valid GRIB2 message with Template 5.3 order-1 spatial diff + negative hmin
  !> and a second message reusing Section 6 bitmap (ind=254) with boustrophedon scan mode.
  subroutine test_t53_order1_and_scan_modes()
    character(len=*), parameter :: TMP_PATH = 'check_grib2_synth.grib2'
    character(len=1) :: buf(512)
    integer :: n, m1_start, m1_len, m2_start, m2_len, i
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: st

    n = 0
    ! ---- Message 1: 2x2 grid, inline bitmap (1,1,1,0 -> 3 coded), T5.3 order-1, h1=10, hmin=-3 ----
    ! Unpacked non-missing diffs: [0, 5, 1] -> x1=10, x2=10+5-3=12, x3=12+1-3=10 (scaled R=0, E=0, D=0)
    m1_start = n + 1
    ! Sec 0 (16 bytes; len patched later)
    buf(n+1:n+4) = ['G','R','I','B']; n = n + 4
    call append_u16(buf, n, 0)
    call append_u8(buf, n, 0); call append_u8(buf, n, 2)
    call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64)
    ! Sec 1 (21 bytes)
    call append_u32(buf, n, 21_i64); call append_u8(buf, n, 1)
    call append_u16(buf, n, 7); call append_u16(buf, n, 0)
    call append_u8(buf, n, 2); call append_u8(buf, n, 0); call append_u8(buf, n, 1)
    call append_u16(buf, n, 2026); call append_u8(buf, n, 12); call append_u8(buf, n, 24)
    call append_u8(buf, n, 0); call append_u8(buf, n, 0); call append_u8(buf, n, 0)
    call append_u8(buf, n, 0); call append_u8(buf, n, 1)
    ! Sec 3 (72 bytes, Template 3.0, 2x2, +i +j scan_mode=0x40)
    call append_u32(buf, n, 72_i64); call append_u8(buf, n, 3); call append_u8(buf, n, 0)
    call append_u32(buf, n, 4_i64); call append_u8(buf, n, 0); call append_u8(buf, n, 0)
    call append_u16(buf, n, 0)
    do i = 15, 30; call append_u8(buf, n, 0); end do
    call append_u32(buf, n, 2_i64); call append_u32(buf, n, 2_i64) ! Ni=2, Nj=2
    call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64)
    call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64) ! La1=0, Lo1=0
    call append_u8(buf, n, 48)
    call append_u32(buf, n, 10000000_i64); call append_u32(buf, n, 10000000_i64) ! La2=10, Lo2=10
    call append_u32(buf, n, 10000000_i64); call append_u32(buf, n, 10000000_i64)
    call append_u8(buf, n, 64) ! +i, +j (south to north)
    ! Sec 4 (34 bytes, PDT 4.0, TMP 2m)
    call append_u32(buf, n, 34_i64); call append_u8(buf, n, 4); call append_u16(buf, n, 0)
    call append_u16(buf, n, 0); call append_u8(buf, n, 0); call append_u8(buf, n, 0)
    do i = 12, 17; call append_u8(buf, n, 0); end do
    call append_u8(buf, n, 1); call append_u32(buf, n, 3_i64) ! +3h
    call append_u8(buf, n, 103); call append_u8(buf, n, 0); call append_u32(buf, n, 2_i64)
    do i = 29, 34; call append_u8(buf, n, 255); end do
    ! Sec 5 (49 bytes, Template 5.3, n_coded=3, R=0, E=0, D=0, nbits=8, NG=1, order=1, octets=1)
    call append_u32(buf, n, 49_i64); call append_u8(buf, n, 5)
    call append_u32(buf, n, 3_i64); call append_u16(buf, n, 3)
    call append_u32(buf, n, 0_i64) ! R = 0.0
    call append_u16(buf, n, 0); call append_u16(buf, n, 0) ! E=0, D=0
    call append_u8(buf, n, 8); call append_u8(buf, n, 0)   ! nbits=8, float
    call append_u8(buf, n, 1); call append_u8(buf, n, 0)   ! split=1, miss_mgmt=0
    call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64)
    call append_u32(buf, n, 1_i64) ! NG = 1
    call append_u8(buf, n, 4); call append_u8(buf, n, 0)   ! ref_gw=4, nbits_gw=0 -> gw=4
    call append_u32(buf, n, 3_i64); call append_u8(buf, n, 1) ! ref_gl=3, inc_gl=1
    call append_u32(buf, n, 3_i64); call append_u8(buf, n, 0) ! last_gl=3, nbits_gl=0
    call append_u8(buf, n, 1); call append_u8(buf, n, 1)   ! sd_order=1, sd_octets=1
    ! Sec 6 (7 bytes: inline bitmap 11100000 = 0xE0)
    call append_u32(buf, n, 7_i64); call append_u8(buf, n, 6); call append_u8(buf, n, 0)
    call append_u8(buf, n, 224)
    ! Sec 7 (5 + 5 = 10 bytes): h1=10 (0x0A), hmin=-3 (sign-mag 0x83), gref=0 (0x00),
    ! 3x4-bit group values [0, 5, 1] -> 0x05, 0x10
    call append_u32(buf, n, 10_i64); call append_u8(buf, n, 7)
    call append_u8(buf, n, 10); call append_u8(buf, n, 131); call append_u8(buf, n, 0)
    call append_u8(buf, n, 5); call append_u8(buf, n, 16)
    ! Sec 8
    buf(n+1:n+4) = ['7','7','7','7']; n = n + 4
    m1_len = n - m1_start + 1
    buf(m1_start + 12) = achar(iand(ishft(m1_len, -24), 255))
    buf(m1_start + 13) = achar(iand(ishft(m1_len, -16), 255))
    buf(m1_start + 14) = achar(iand(ishft(m1_len, -8), 255))
    buf(m1_start + 15) = achar(iand(m1_len, 255))

    ! ---- Message 2: reuse bitmap (254), boustrophedon scan_mode=0x50 (+i,+j,alt), T5.0 8-bit ----
    m2_start = n + 1
    buf(n+1:n+4) = ['G','R','I','B']; n = n + 4
    call append_u16(buf, n, 0)
    call append_u8(buf, n, 0); call append_u8(buf, n, 2)
    call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64)
    call append_u32(buf, n, 21_i64); call append_u8(buf, n, 1)
    call append_u16(buf, n, 98); call append_u16(buf, n, 0)
    call append_u8(buf, n, 2); call append_u8(buf, n, 0); call append_u8(buf, n, 1)
    call append_u16(buf, n, 2026); call append_u8(buf, n, 12); call append_u8(buf, n, 24)
    call append_u8(buf, n, 0); call append_u8(buf, n, 0); call append_u8(buf, n, 0)
    call append_u8(buf, n, 0); call append_u8(buf, n, 1)
    call append_u32(buf, n, 72_i64); call append_u8(buf, n, 3); call append_u8(buf, n, 0)
    call append_u32(buf, n, 4_i64); call append_u8(buf, n, 0); call append_u8(buf, n, 0)
    call append_u16(buf, n, 0)
    do i = 15, 30; call append_u8(buf, n, 0); end do
    call append_u32(buf, n, 2_i64); call append_u32(buf, n, 2_i64)
    call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64)
    call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64)
    call append_u8(buf, n, 48)
    call append_u32(buf, n, 10000000_i64); call append_u32(buf, n, 10000000_i64)
    call append_u32(buf, n, 10000000_i64); call append_u32(buf, n, 10000000_i64)
    call append_u8(buf, n, 80) ! +i, +j, alternating row (0x50)
    call append_u32(buf, n, 34_i64); call append_u8(buf, n, 4); call append_u16(buf, n, 0)
    call append_u16(buf, n, 0); call append_u8(buf, n, 3); call append_u8(buf, n, 0) ! PRES
    do i = 12, 17; call append_u8(buf, n, 0); end do
    call append_u8(buf, n, 1); call append_u32(buf, n, 3_i64)
    call append_u8(buf, n, 1); call append_u8(buf, n, 0); call append_u32(buf, n, 0_i64)
    do i = 29, 34; call append_u8(buf, n, 255); end do
    ! Sec 5 (21 bytes, Template 5.0, n_coded=3, 8-bit)
    call append_u32(buf, n, 21_i64); call append_u8(buf, n, 5)
    call append_u32(buf, n, 3_i64); call append_u16(buf, n, 0)
    call append_u32(buf, n, 0_i64); call append_u16(buf, n, 0); call append_u16(buf, n, 0)
    call append_u8(buf, n, 8); call append_u8(buf, n, 0)
    ! Sec 6 (6 bytes, bitmap_ind=254 reuse!)
    call append_u32(buf, n, 6_i64); call append_u8(buf, n, 6); call append_u8(buf, n, 254)
    ! Sec 7 (8 bytes, values [1, 2, 3])
    call append_u32(buf, n, 8_i64); call append_u8(buf, n, 7)
    call append_u8(buf, n, 1); call append_u8(buf, n, 2); call append_u8(buf, n, 3)
    buf(n+1:n+4) = ['7','7','7','7']; n = n + 4
    m2_len = n - m2_start + 1
    buf(m2_start + 12) = achar(iand(ishft(m2_len, -24), 255))
    buf(m2_start + 13) = achar(iand(ishft(m2_len, -16), 255))
    buf(m2_start + 14) = achar(iand(ishft(m2_len, -8), 255))
    buf(m2_start + 15) = achar(iand(m2_len, 255))

    call write_raw_file(TMP_PATH, buf, n)
    call grib2_read_to_scene_pack(TMP_PATH, sc, prov, st)
    call remove_file_quiet(TMP_PATH)
    call assert_true(status_is_ok(st), 'synthetic T5.3 order-1 + bitmap reuse ok: ' // trim(st%message))
    call assert_true(sc%nfields == 2, 'synthetic 2 messages')
    ! Msg 1 (+i,+j): (1,1)=10, (2,1)=12, (1,2)=10, (2,2)=NODATA
    call assert_true(abs(sc%data(1,1,1,1) - 10.0_sp) < 1.0e-5_sp .and. &
                     abs(sc%data(2,1,1,1) - 12.0_sp) < 1.0e-5_sp .and. &
                     abs(sc%data(1,2,1,1) - 10.0_sp) < 1.0e-5_sp .and. &
                     scene_is_nodata(sc%data(2,2,1,1), sc%nodata_value), &
                     'T5.3 order-1 negative hmin + inline bitmap exact')
    ! Msg 2 (boustrophedon row 2 reversed -> k=2 is i=2,j=2=3; k=3 is i=1,j=2=NODATA)
    call assert_true(abs(sc%data(1,1,2,1) - 1.0_sp) < 1.0e-5_sp .and. &
                     abs(sc%data(2,1,2,1) - 2.0_sp) < 1.0e-5_sp .and. &
                     abs(sc%data(2,2,2,1) - 3.0_sp) < 1.0e-5_sp .and. &
                     scene_is_nodata(sc%data(1,2,2,1), sc%nodata_value), &
                     'bitmap reuse 254 + boustrophedon scan exact')
    call scene_destroy(sc)
    print '(a)', '[GRIB2 T5.3 order-1 + bitmap reuse 254 + scan modes] PASS'
  end subroutine test_t53_order1_and_scan_modes

  !> Verify multi-step forecast stacking (nt=2 with UTC rollover) and global 0..360 lon roll.
  subroutine test_multistep_and_global_roll()
    character(len=*), parameter :: TMP_PATH = 'check_grib2_mstep.grib2'
    character(len=1) :: buf(512)
    integer :: n, m_start, m_len, i, step_idx, fcst_h
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: st

    n = 0
    ! Write 2 messages of TMP 2m on global 4x2 grid (Lo1=0, Lo2=270, Di=90 -> rolls by 2 cols!)
    ! Frame 1: +0h -> [10, 20, 30, 40] -> rolled [30, 40, 10, 20]
    ! Frame 2: +30h (crosses day boundary 2026-12-31T00Z -> 2027-01-01T06Z!) -> [11, 21, 31, 41]
    do step_idx = 1, 2
      fcst_h = merge(0, 30, step_idx == 1)
      m_start = n + 1
      buf(n+1:n+4) = ['G','R','I','B']; n = n + 4
      call append_u16(buf, n, 0)
      call append_u8(buf, n, 0); call append_u8(buf, n, 2)
      call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64)
      ! Sec 1: 2026-12-31T00:00:00Z
      call append_u32(buf, n, 21_i64); call append_u8(buf, n, 1)
      call append_u16(buf, n, 7); call append_u16(buf, n, 0)
      call append_u8(buf, n, 2); call append_u8(buf, n, 0); call append_u8(buf, n, 1)
      call append_u16(buf, n, 2026); call append_u8(buf, n, 12); call append_u8(buf, n, 31)
      call append_u8(buf, n, 0); call append_u8(buf, n, 0); call append_u8(buf, n, 0)
      call append_u8(buf, n, 0); call append_u8(buf, n, 1)
      ! Sec 3: 4x2 global lat-lon (La1=45, Lo1=0, La2=-45, Lo2=270, scan=+i,-j=0)
      call append_u32(buf, n, 72_i64); call append_u8(buf, n, 3); call append_u8(buf, n, 0)
      call append_u32(buf, n, 8_i64); call append_u8(buf, n, 0); call append_u8(buf, n, 0)
      call append_u16(buf, n, 0)
      do i = 15, 30; call append_u8(buf, n, 0); end do
      call append_u32(buf, n, 4_i64); call append_u32(buf, n, 2_i64)
      call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64)
      call append_u32(buf, n, 45000000_i64); call append_u32(buf, n, 0_i64)
      call append_u8(buf, n, 48)
      call append_u32(buf, n, ior(2147483648_i64, 45000000_i64)) ! La2 = -45
      call append_u32(buf, n, 270000000_i64) ! Lo2 = 270
      call append_u32(buf, n, 90000000_i64); call append_u32(buf, n, 90000000_i64)
      call append_u8(buf, n, 0)
      ! Sec 4: TMP 2m, fcst_h hours
      call append_u32(buf, n, 34_i64); call append_u8(buf, n, 4); call append_u16(buf, n, 0)
      call append_u16(buf, n, 0); call append_u8(buf, n, 0); call append_u8(buf, n, 0)
      do i = 12, 17; call append_u8(buf, n, 0); end do
      call append_u8(buf, n, 1); call append_u32(buf, n, int(fcst_h, i64))
      call append_u8(buf, n, 103); call append_u8(buf, n, 0); call append_u32(buf, n, 2_i64)
      do i = 29, 34; call append_u8(buf, n, 255); end do
      ! Sec 5: T5.0 8-bit, n_coded=8
      call append_u32(buf, n, 21_i64); call append_u8(buf, n, 5)
      call append_u32(buf, n, 8_i64); call append_u16(buf, n, 0)
      call append_u32(buf, n, 0_i64); call append_u16(buf, n, 0); call append_u16(buf, n, 0)
      call append_u8(buf, n, 8); call append_u8(buf, n, 0)
      ! Sec 6: no bitmap
      call append_u32(buf, n, 6_i64); call append_u8(buf, n, 6); call append_u8(buf, n, 255)
      ! Sec 7: north row [10,20,30,40]+(step-1), south row [50,60,70,80]+(step-1)
      call append_u32(buf, n, 13_i64); call append_u8(buf, n, 7)
      call append_u8(buf, n, 10 + step_idx - 1); call append_u8(buf, n, 20 + step_idx - 1)
      call append_u8(buf, n, 30 + step_idx - 1); call append_u8(buf, n, 40 + step_idx - 1)
      call append_u8(buf, n, 50 + step_idx - 1); call append_u8(buf, n, 60 + step_idx - 1)
      call append_u8(buf, n, 70 + step_idx - 1); call append_u8(buf, n, 80 + step_idx - 1)
      buf(n+1:n+4) = ['7','7','7','7']; n = n + 4
      m_len = n - m_start + 1
      buf(m_start + 12) = achar(iand(ishft(m_len, -24), 255))
      buf(m_start + 13) = achar(iand(ishft(m_len, -16), 255))
      buf(m_start + 14) = achar(iand(ishft(m_len, -8), 255))
      buf(m_start + 15) = achar(iand(m_len, 255))
    end do

    call write_raw_file(TMP_PATH, buf, n)
    call grib2_read_to_scene_pack(TMP_PATH, sc, prov, st)
    call remove_file_quiet(TMP_PATH)
    call assert_true(status_is_ok(st), 'multi-step GRIB2 ok: ' // trim(st%message))
    call assert_true(sc%nt == 2 .and. sc%nfields == 1, 'stacked 2 time frames')
    call assert_true(trim(sc%crs_desc) == 'wgs84-latlon', 'wgs84-latlon CRS set')
    call assert_true(trim(prov%valid_utc(1)) == '2026-12-31T00:00:00Z' .and. &
                     trim(prov%valid_utc(2)) == '2027-01-01T06:00:00Z', 'year-boundary valid_utc rollover')
    ! North row (j=2 after S->N flip) rolled by ni/2=2: [30, 40, 10, 20]
    call assert_true(abs(sc%data(1, 2, 1, 1) - 30.0_sp) < 1.0e-5_sp .and. &
                     abs(sc%data(3, 2, 1, 1) - 10.0_sp) < 1.0e-5_sp .and. &
                     abs(sc%data(1, 2, 1, 2) - 31.0_sp) < 1.0e-5_sp, 'global 0..360 lon roll + frame 2 exact')
    call scene_destroy(sc)
    print '(a)', '[GRIB2 Multi-Step Forecast + Global Lon Roll + Year UTC Rollover] PASS'
  end subroutine test_multistep_and_global_roll

  subroutine test_security_malformed_inputs()
    character(len=*), parameter :: BAD_PATH = 'check_grib2_malformed.grib2'
    character(len=1) :: buf(256), zeros(200)
    integer(i64) :: outv(16)
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: st

    ! 1. Unsafe path traversal rejected
    call grib2_read_to_scene_pack('../nonexistent.grib2', sc, prov, st)
    call assert_true(.not. status_is_ok(st), 'unsafe path rejected')

    ! 2. GRIB Edition 1 rejected
    buf = achar(0)
    buf(1:4) = ['G','R','I','B']; buf(8) = achar(1); buf(16) = achar(24)
    call write_raw_file(BAD_PATH, buf, 24)
    call grib2_read_to_scene_pack(BAD_PATH, sc, prov, st)
    call assert_true(.not. status_is_ok(st), 'GRIB1 edition rejected')

    ! 3. Message length larger than file rejected
    buf = achar(0)
    buf(1:4) = ['G','R','I','B']; buf(8) = achar(2); buf(15) = achar(10)
    call write_raw_file(BAD_PATH, buf, 24)
    call grib2_read_to_scene_pack(BAD_PATH, sc, prov, st)
    call assert_true(.not. status_is_ok(st), 'oversized msg_len rejected')

    ! 4. Bad section length (< 5) rejected
    buf = achar(0)
    buf(1:4) = ['G','R','I','B']; buf(8) = achar(2); buf(16) = achar(28)
    buf(20) = achar(3); buf(21) = achar(1); buf(25:28) = ['7','7','7','7']
    call write_raw_file(BAD_PATH, buf, 28)
    call grib2_read_to_scene_pack(BAD_PATH, sc, prov, st)
    call assert_true(.not. status_is_ok(st), 'sec_len < 5 rejected')

    ! 5. Truncated real fixture (first 120 bytes only) rejected
    block
      integer :: u, ios
      open(newunit=u, file='scenarios/grib2_sample.grib2', access='stream', &
           form='unformatted', status='old', action='read', iostat=ios)
      call assert_true(ios == 0, 'open fixture for truncation test')
      read(u) buf(1:120)
      close(u)
      call write_raw_file(BAD_PATH, buf, 120)
      call grib2_read_to_scene_pack(BAD_PATH, sc, prov, st)
      call assert_true(.not. status_is_ok(st), 'truncated fixture rejected')
    end block

    call remove_file_quiet(BAD_PATH)

    ! 6. Malicious overlong CCSDS Fundamental Sequence (CVE-2026-120457 class) rejected cleanly
    zeros = achar(0)
    zeros(1) = achar(16) ! id=0001 (k=0), followed by >1500 zero bits with no terminating 1
    call grib2_decode_ccsds_raw(zeros, 200, 8_i64, 12, 8, 2, 0, outv, st)
    call assert_true(.not. status_is_ok(st), 'overlong CCSDS FS rejected')

    ! 7. Invalid CCSDS block size / bit width / out-of-range delta rejected
    call grib2_decode_ccsds_raw(zeros, 16, 8_i64, 40, 8, 2, 0, outv, st)
    call assert_true(.not. status_is_ok(st), 'CCSDS nbits=40 rejected')
    call grib2_decode_ccsds_raw(zeros, 16, 8_i64, 8, 12, 2, 0, outv, st)
    call assert_true(.not. status_is_ok(st), 'CCSDS non-standard block_size=12 rejected')

    ! Out-of-range CCSDS delta (nbits=2 -> xmax-xmin=3, k=0 FS delta=10 > 3) rejected cleanly
    zeros = achar(0)
    zeros(1) = achar(32)  ! id='001' (k=0), ref='00', 3 zeros
    zeros(2) = achar(1)   ! 7 more zeros + '1' -> delta=10 > 3!
    zeros(3) = achar(255)
    call grib2_decode_ccsds_raw(zeros, 4, 8_i64, 2, 8, 2, 8, outv, st)
    call assert_true(.not. status_is_ok(st), 'CCSDS out-of-range delta rejected')

    ! 8. Crafted NaN reference value in Section 5 and uint32 MSB-set Ni in Section 3
    block
      integer :: u, ios
      character(len=1) :: fbuf(367)
      open(newunit=u, file='scenarios/grib2_sample.grib2', access='stream', &
           form='unformatted', status='old', action='read', iostat=ios)
      call assert_true(ios == 0, 'open fixture for mutation test')
      read(u) fbuf
      close(u)
      ! Mutate Sec 3 Ni (bytes 16 + 21 + 31 = 68..71) to 0x80000001 (MSB-set uint32)
      fbuf(68) = achar(128); fbuf(69) = achar(0); fbuf(70) = achar(0); fbuf(71) = achar(1)
      call write_raw_file(BAD_PATH, fbuf, 367)
      call grib2_read_to_scene_pack(BAD_PATH, sc, prov, st)
      call assert_true(.not. status_is_ok(st), 'MSB-set uint32 Ni rejected without int32 overflow')
      ! Restore Ni and mutate Sec 5 ref_val to IEEE quiet NaN (0x7FC00000)
      open(newunit=u, file='scenarios/grib2_sample.grib2', access='stream', &
           form='unformatted', status='old', action='read', iostat=ios)
      read(u) fbuf
      close(u)
      ! Msg1 offsets: Sec0=16, Sec1=21, Sec3=72, Sec4=34 -> Sec5 starts at 144, ref_val at 155..158
      fbuf(155) = achar(127); fbuf(156) = achar(192); fbuf(157) = achar(0); fbuf(158) = achar(0)
      call write_raw_file(BAD_PATH, fbuf, 367)
      call grib2_read_to_scene_pack(BAD_PATH, sc, prov, st)
      call assert_true(.not. status_is_ok(st), 'NaN Section 5 ref_val rejected without SIGFPE')
      call remove_file_quiet(BAD_PATH)
    end block

    print '(a)', '[GRIB2 Security & Malformed Inputs] PASS'
  end subroutine test_security_malformed_inputs

  !> Verify Grid Definition Template 3.30 (Lambert Conformal, NOAA HRRR CONUS) decode & bbox.
  subroutine test_lambert_conformal_t330()
    character(len=*), parameter :: TMP_PATH = 'check_grib2_lcc.grib2'
    character(len=1) :: buf(256)
    integer :: n, m_len, i
    type(scene_pack_t) :: sc
    type(scene_prov_t) :: prov
    type(status_t) :: st

    n = 0
    ! Sec 0 (16 bytes)
    buf(n+1:n+4) = ['G','R','I','B']; n = n + 4
    call append_u16(buf, n, 0)
    call append_u8(buf, n, 0); call append_u8(buf, n, 2)
    call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64)
    ! Sec 1 (21 bytes): center=7 (NCEP/NOAA), 2026-12-25T09Z, data_type=0 (analysis)
    call append_u32(buf, n, 21_i64); call append_u8(buf, n, 1)
    call append_u16(buf, n, 7); call append_u16(buf, n, 0)
    call append_u8(buf, n, 2); call append_u8(buf, n, 0); call append_u8(buf, n, 1)
    call append_u16(buf, n, 2026); call append_u8(buf, n, 12); call append_u8(buf, n, 25)
    call append_u8(buf, n, 9); call append_u8(buf, n, 0); call append_u8(buf, n, 0)
    call append_u8(buf, n, 0); call append_u8(buf, n, 0)
    ! Sec 3 (81 bytes): Template 3.30 Lambert Conformal (4x3 mini-CONUS, Dx=Dy=500 km, +i,+j scan=64)
    call append_u32(buf, n, 81_i64); call append_u8(buf, n, 3); call append_u8(buf, n, 0)
    call append_u32(buf, n, 12_i64); call append_u8(buf, n, 0); call append_u8(buf, n, 0)
    call append_u16(buf, n, 30) ! GDT 3.30
    call append_u8(buf, n, 6)   ! Spherical Earth R=6371229m
    do i = 16, 30; call append_u8(buf, n, 0); end do
    call append_u32(buf, n, 4_i64); call append_u32(buf, n, 3_i64)   ! Nx=4, Ny=3
    call append_u32(buf, n, 25000000_i64)   ! La1 = 25.0 N
    call append_u32(buf, n, 255000000_i64)  ! Lo1 = 255.0 E (-105.0 W)
    call append_u8(buf, n, 8)               ! res/comp flags
    call append_u32(buf, n, 38500000_i64)   ! LaD = 38.5 N
    call append_u32(buf, n, 262500000_i64)  ! LoV = 262.5 E (-97.5 W)
    call append_u32(buf, n, 500000000_i64)  ! Dx = 500 km (in mm)
    call append_u32(buf, n, 500000000_i64)  ! Dy = 500 km (in mm)
    call append_u8(buf, n, 0)               ! projection centre (NH)
    call append_u8(buf, n, 64)              ! scan_mode = +i, +j (HRRR standard)
    call append_u32(buf, n, 38500000_i64)   ! Latin1 = 38.5 N
    call append_u32(buf, n, 38500000_i64)   ! Latin2 = 38.5 N
    call append_u32(buf, n, 0_i64); call append_u32(buf, n, 0_i64)   ! S pole
    ! Sec 4 (34 bytes): REFC (cat=16, num=196) entire atmosphere (ltype=10)
    call append_u32(buf, n, 34_i64); call append_u8(buf, n, 4); call append_u16(buf, n, 0)
    call append_u16(buf, n, 0); call append_u8(buf, n, 16); call append_u8(buf, n, 196)
    do i = 12, 17; call append_u8(buf, n, 0); end do
    call append_u8(buf, n, 1); call append_u32(buf, n, 0_i64)
    call append_u8(buf, n, 10); call append_u8(buf, n, 0); call append_u32(buf, n, 0_i64)
    do i = 29, 34; call append_u8(buf, n, 255); end do
    ! Sec 5 (21 bytes): T5.0 8-bit, n_coded=12
    call append_u32(buf, n, 21_i64); call append_u8(buf, n, 5)
    call append_u32(buf, n, 12_i64); call append_u16(buf, n, 0)
    call append_u32(buf, n, 0_i64); call append_u16(buf, n, 0); call append_u16(buf, n, 0)
    call append_u8(buf, n, 8); call append_u8(buf, n, 0)
    ! Sec 6 (6 bytes): no bitmap
    call append_u32(buf, n, 6_i64); call append_u8(buf, n, 6); call append_u8(buf, n, 255)
    ! Sec 7 (17 bytes): 12 reflectivity values 5..60 dBZ
    call append_u32(buf, n, 17_i64); call append_u8(buf, n, 7)
    do i = 1, 12; call append_u8(buf, n, 5 * i); end do
    buf(n+1:n+4) = ['7','7','7','7']; n = n + 4
    m_len = n
    buf(13) = achar(iand(ishft(m_len, -24), 255))
    buf(14) = achar(iand(ishft(m_len, -16), 255))
    buf(15) = achar(iand(ishft(m_len, -8), 255))
    buf(16) = achar(iand(m_len, 255))

    call write_raw_file(TMP_PATH, buf, n)
    call grib2_read_to_scene_pack(TMP_PATH, sc, prov, st)
    call remove_file_quiet(TMP_PATH)
    call assert_true(status_is_ok(st), 'Template 3.30 Lambert Conformal ok: ' // trim(st%message))
    call assert_true(sc%nx == 4 .and. sc%ny == 3, 'Lambert grid dims 4x3')
    call assert_true(trim(sc%crs_desc) == 'lambert-conformal', 'CRS set to lambert-conformal')
    call assert_true(trim(sc%field_names(1)) == 'REFC' .and. trim(sc%field_units(1)) == 'dBZ', 'REFC dBZ metadata')
    call assert_true(prov%has_bbox .and. prov%lat_min > 23.0_dp .and. prov%lat_max < 42.0_dp .and. &
                     prov%lon_min < -104.0_dp .and. prov%lon_max > -92.0_dp, 'Lambert Snyder bbox plausible')
    ! +i,+j scan (64): j=1 is south (first row = 5,10,15,20), j=3 is north (45,50,55,60)
    call assert_true(abs(sc%data(1, 1, 1, 1) - 5.0_sp) < 1.0e-5_sp .and. &
                     abs(sc%data(4, 3, 1, 1) - 60.0_sp) < 1.0e-5_sp, 'Lambert +i,+j data order exact')
    call scene_destroy(sc)
    print '(a)', '[GRIB2 Template 3.30 Lambert Conformal (HRRR)] PASS'
  end subroutine test_lambert_conformal_t330

end program check_grib2
