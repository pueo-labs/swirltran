!> FIPS 180-4 SHA-256 cryptographic hash in 100% standard Fortran 2018.
!>
!> Uses int64 arithmetic masked to unsigned 32-bit words (M32 = 0xffffffff)
!> so all additions and rotations are exact and overflow-free under -ftrapv.
!> Zero C interop, zero external libraries, terminal-free.
module swirltran_sha256
  use swirltran_kinds, only: i64
  use swirltran_scenario, only: example_path
  use swirltran_status, only: status_t, status_ok, status_fail, &
       STAT_INVALID_ARG, STAT_IO_ERROR
  implicit none
  private

  public :: sha256_ctx_t
  public :: sha256_init, sha256_update, sha256_final
  public :: sha256_bytes, sha256_string, sha256_file

  integer(i64), parameter :: M32 = 4294967295_i64  ! 0xffffffff

  integer(i64), parameter :: K256(64) = [ &
       1116352408_i64, 1899447441_i64, 3049323471_i64, 3921009573_i64, &
        961987163_i64, 1508970993_i64, 2453635748_i64, 2870763221_i64, &
       3624381080_i64,  310598401_i64,  607225278_i64, 1426881987_i64, &
       1925078388_i64, 2162078206_i64, 2614888103_i64, 3248222580_i64, &
       3835390401_i64, 4022224774_i64,  264347078_i64,  604807628_i64, &
        770255983_i64, 1249150122_i64, 1555081692_i64, 1996064986_i64, &
       2554220882_i64, 2821834349_i64, 2952996808_i64, 3210313671_i64, &
       3336571891_i64, 3584528711_i64,  113926993_i64,  338241895_i64, &
        666307205_i64,  773529912_i64, 1294757372_i64, 1396182291_i64, &
       1695183700_i64, 1986661051_i64, 2177026350_i64, 2456956037_i64, &
       2730485921_i64, 2820302411_i64, 3259730800_i64, 3345764771_i64, &
       3516065817_i64, 3600352804_i64, 4094571909_i64,  275423344_i64, &
        430227734_i64,  506948616_i64,  659060556_i64,  883997877_i64, &
        958139571_i64, 1322822218_i64, 1537002063_i64, 1747873779_i64, &
       1955562222_i64, 2024104815_i64, 2227730452_i64, 2361852424_i64, &
       2428436474_i64, 2756734187_i64, 3204031479_i64, 3329325298_i64 ]

  type :: sha256_ctx_t
    integer(i64) :: h(8) = 0_i64
    integer(i64) :: total_bytes = 0_i64
    integer :: buf_len = 0
    integer :: buf(64) = 0
  end type sha256_ctx_t

contains

  pure function rotr32(x, n) result(r)
    integer(i64), intent(in) :: x
    integer, intent(in) :: n
    integer(i64) :: r
    r = iand(ior(shiftr(x, n), shiftl(x, 32 - n)), M32)
  end function rotr32

  pure subroutine sha256_init(ctx)
    type(sha256_ctx_t), intent(out) :: ctx
    ctx%h = [ 1779033703_i64, 3144134277_i64, 1013904242_i64, 2773480762_i64, &
              1359893119_i64, 2600822924_i64,  528734635_i64, 1541459225_i64 ]
    ctx%total_bytes = 0_i64
    ctx%buf_len = 0
    ctx%buf = 0
  end subroutine sha256_init

  pure subroutine sha256_compress(ctx, blk)
    type(sha256_ctx_t), intent(inout) :: ctx
    integer, intent(in) :: blk(64)
    integer(i64) :: w(64), a, b, c, d, e, f, g, h
    integer(i64) :: s0, s1, ch, maj, t1, t2
    integer :: i

    do i = 1, 16
      w(i) = ior(ior(shiftl(int(blk(4 * i - 3), i64), 24), &
                     shiftl(int(blk(4 * i - 2), i64), 16)), &
                 ior(shiftl(int(blk(4 * i - 1), i64), 8), &
                     int(blk(4 * i), i64)))
    end do
    do i = 17, 64
      s0 = ieor(ieor(rotr32(w(i - 15), 7), rotr32(w(i - 15), 18)), shiftr(w(i - 15), 3))
      s1 = ieor(ieor(rotr32(w(i - 2), 17), rotr32(w(i - 2), 19)), shiftr(w(i - 2), 10))
      w(i) = iand(w(i - 16) + s0 + w(i - 7) + s1, M32)
    end do

    a = ctx%h(1); b = ctx%h(2); c = ctx%h(3); d = ctx%h(4)
    e = ctx%h(5); f = ctx%h(6); g = ctx%h(7); h = ctx%h(8)

    do i = 1, 64
      s1  = ieor(ieor(rotr32(e, 6), rotr32(e, 11)), rotr32(e, 25))
      ch  = ieor(iand(e, f), iand(ieor(e, M32), g))
      t1  = iand(h + s1 + ch + K256(i) + w(i), M32)
      s0  = ieor(ieor(rotr32(a, 2), rotr32(a, 13)), rotr32(a, 22))
      maj = ieor(ieor(iand(a, b), iand(a, c)), iand(b, c))
      t2  = iand(s0 + maj, M32)

      h = g; g = f; f = e
      e = iand(d + t1, M32)
      d = c; c = b; b = a
      a = iand(t1 + t2, M32)
    end do

    ctx%h(1) = iand(ctx%h(1) + a, M32)
    ctx%h(2) = iand(ctx%h(2) + b, M32)
    ctx%h(3) = iand(ctx%h(3) + c, M32)
    ctx%h(4) = iand(ctx%h(4) + d, M32)
    ctx%h(5) = iand(ctx%h(5) + e, M32)
    ctx%h(6) = iand(ctx%h(6) + f, M32)
    ctx%h(7) = iand(ctx%h(7) + g, M32)
    ctx%h(8) = iand(ctx%h(8) + h, M32)
  end subroutine sha256_compress

  pure subroutine sha256_update(ctx, bytes, n)
    type(sha256_ctx_t), intent(inout) :: ctx
    integer, intent(in) :: n
    character(len=1), intent(in) :: bytes(n)
    integer :: i

    do i = 1, n
      ctx%buf_len = ctx%buf_len + 1
      ctx%buf(ctx%buf_len) = iachar(bytes(i))
      ctx%total_bytes = ctx%total_bytes + 1_i64
      if (ctx%buf_len == 64) then
        call sha256_compress(ctx, ctx%buf)
        ctx%buf_len = 0
      end if
    end do
  end subroutine sha256_update

  pure subroutine sha256_final(ctx, hex_out)
    type(sha256_ctx_t), intent(inout) :: ctx
    character(len=64), intent(out) :: hex_out
    integer(i64) :: bit_len
    integer :: i, shift_b
    character(len=16), parameter :: HEX = '0123456789abcdef'
    integer :: pos, nib

    bit_len = ctx%total_bytes * 8_i64
    ctx%buf_len = ctx%buf_len + 1
    ctx%buf(ctx%buf_len) = 128

    if (ctx%buf_len > 56) then
      do i = ctx%buf_len + 1, 64
        ctx%buf(i) = 0
      end do
      call sha256_compress(ctx, ctx%buf)
      ctx%buf_len = 0
    end if
    do i = ctx%buf_len + 1, 56
      ctx%buf(i) = 0
    end do
    do i = 1, 8
      shift_b = 64 - 8 * i
      ctx%buf(56 + i) = int(iand(shiftr(bit_len, shift_b), 255_i64))
    end do
    call sha256_compress(ctx, ctx%buf)

    pos = 0
    do i = 1, 8
      do shift_b = 28, 0, -4
        nib = int(iand(shiftr(ctx%h(i), shift_b), 15_i64)) + 1
        pos = pos + 1
        hex_out(pos:pos) = HEX(nib:nib)
      end do
    end do
  end subroutine sha256_final

  pure subroutine sha256_bytes(bytes, n, hex_out)
    integer, intent(in) :: n
    character(len=1), intent(in) :: bytes(n)
    character(len=64), intent(out) :: hex_out
    type(sha256_ctx_t) :: ctx

    call sha256_init(ctx)
    if (n > 0) call sha256_update(ctx, bytes, n)
    call sha256_final(ctx, hex_out)
  end subroutine sha256_bytes

  pure subroutine sha256_string(s, hex_out)
    character(len=*), intent(in) :: s
    character(len=64), intent(out) :: hex_out
    type(sha256_ctx_t) :: ctx
    character(len=1) :: ch(1)
    integer :: i

    call sha256_init(ctx)
    do i = 1, len(s)
      ch(1) = s(i:i)
      call sha256_update(ctx, ch, 1)
    end do
    call sha256_final(ctx, hex_out)
  end subroutine sha256_string

  !> Stream-hash any local file with FIPS 180-4 SHA-256 (zero external libs).
  subroutine sha256_file(path, hex_out, st, examples)
    character(len=*), intent(in), optional :: examples
    character(len=*), intent(in) :: path
    character(len=64), intent(out) :: hex_out
    type(status_t), intent(out) :: st
    integer, parameter :: CHUNK = 8192
    character(len=1) :: buf(CHUNK)
    type(sha256_ctx_t) :: ctx
    integer(i64) :: fsize, rem
    character(len=:), allocatable :: resolved
    integer :: u, ios, nread, i, ic

    st = status_ok()
    hex_out = repeat('0', 64)
    if (len_trim(path) == 0 .or. len_trim(path) > 240 .or. index(path, '..') > 0 .or. &
        index(path, '\') > 0 .or. index(path, ':') > 0 .or. index(path, '//') > 0) then
      st = status_fail(STAT_INVALID_ARG, 'sha256_file: unsafe or empty file path')
      return
    end if
    do i = 1, len_trim(path)
      ic = iachar(path(i:i))
      if (ic < 32 .or. (ic >= 127 .and. ic <= 159)) then
        st = status_fail(STAT_INVALID_ARG, 'sha256_file: control char in path')
        return
      end if
    end do

    fsize = -1_i64
    resolved = example_path(path, examples)
    inquire(file=resolved, size=fsize, iostat=ios)
    if (ios /= 0 .or. fsize < 0_i64) then
      st = status_fail(STAT_IO_ERROR, 'sha256_file: cannot stat ' // trim(path))
      return
    end if

    open(newunit=u, file=resolved, access='stream', form='unformatted', &
         action='read', status='old', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'sha256_file: cannot open ' // trim(path))
      return
    end if

    call sha256_init(ctx)
    rem = fsize
    do while (rem > 0_i64)
      nread = int(min(int(CHUNK, i64), rem))
      read(u, iostat=ios) buf(1:nread)
      if (ios /= 0) then
        close(u)
        st = status_fail(STAT_IO_ERROR, 'sha256_file: read error on ' // trim(path))
        return
      end if
      call sha256_update(ctx, buf(1:nread), nread)
      rem = rem - int(nread, i64)
    end do
    close(u)
    call sha256_final(ctx, hex_out)
  end subroutine sha256_file

end module swirltran_sha256
