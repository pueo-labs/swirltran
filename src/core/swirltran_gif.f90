!> Indexed GIF89a animation. Each frame is an opaque, independent image.
!> GIF89a sections 18-23 and Appendix F, https://www.w3.org/Graphics/GIF/spec-gif89a.txt
module swirltran_gif
  use swirltran_png, only: is_safe_png_path
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_IO_ERROR, STAT_INVALID_ARG
  implicit none
  private
  public :: write_gif

contains
  pure function word(n) result(bytes)
    integer, intent(in) :: n
    character(len=2) :: bytes
    bytes = char(mod(n, 256)) // char(n / 256)
  end function word

  !> One byte per pixel (x,y,t). Delay is in hundredths of a second.
  subroutine write_gif(path, frames, palette, delay, st)
    character(len=*), intent(in) :: path
    character, contiguous, intent(in) :: frames(:, :, :)
    integer, intent(in) :: palette(3, 0:255), delay
    type(status_t), intent(out) :: st
    character(len=4) :: dims
    character, allocatable :: packed(:)
    integer :: u, ios, err, f, i, j, length, n, w, h

    if (.not.is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'Unsafe GIF output path')
      return
    end if
    w = size(frames, 1)
    h = size(frames, 2)
    st = status_fail(STAT_INVALID_ARG, 'GIF requires bounded nonempty frames, RGB8 colors and a positive delay')
    if (min(w,h,size(frames,3)) < 1 .or. max(w,h) > 4096 .or. delay < 1 .or. delay > 65535) return
    if (any(palette < 0) .or. any(palette > 255)) return
    st = status_fail(STAT_IO_ERROR, 'Cannot write GIF ' // trim(path))
    open(newunit=u, file=path, status='replace', form='unformatted', access='stream', action='write', iostat=ios)
    if (ios /= 0) return
    dims = word(w) // word(h)
    write(u, iostat=ios) 'GIF89a', dims, char(247), word(0), ((char(palette(j,i)), j=1,3), i=0,255), &
         '!', char(255), char(11), 'NETSCAPE2.0', char(3), char(1), word(0), char(0)
    ! At most one 12-bit code per pixel plus clear codes and the end marker.
    allocate(packed(2*w*h+16))
    do f=1,size(frames,3)
      if (ios /= 0) exit
      write(u, iostat=ios) '!', char(249), char(4), char(4), word(delay), word(0), &
           ',', word(0), word(0), dims, char(0), char(8)
      if (ios /= 0) exit
      call pack_lzw(frames(:,:,f), packed, length)
      do i=1,length,255
        n = min(255, length-i+1)
        write(u, iostat=ios) char(n), packed(i:i+n-1)
        if (ios /= 0) exit
      end do
      if (ios == 0) write(u, iostat=ios) char(0)
    end do
    if (ios == 0) write(u, iostat=ios) ';'
    if (ios /= 0) then
      close(u, status='delete', iostat=err)
      return
    end if
    close(u, iostat=err)
    if (err == 0) st = status_ok()
  end subroutine write_gif

  subroutine pack_lzw(pixels, out, n)
    character, contiguous, intent(in) :: pixels(:, :)
    character, intent(out) :: out(:)
    integer, intent(out) :: n
    integer, parameter :: clear=256, eoi=257, mask=8191
    integer :: keys(0:mask), codes(0:mask), x, y, symbol, prefix, slot, key
    integer :: next_code, width, bits, pending

    keys = -1
    n = 0
    bits = 0
    pending = 0
    next_code = 258
    width = 9
    call emit(clear)
    prefix = ichar(pixels(1,1))
    do y=1,size(pixels,2)
      do x=merge(2,1,y==1),size(pixels,1)
        symbol = ichar(pixels(x,y))
        key = 256*prefix + symbol
        slot = iand(ieor(prefix, 257*symbol), mask)
        do while (keys(slot) /= -1 .and. keys(slot) /= key)
          slot = iand(slot+1, mask)
        end do
        if (keys(slot) == key) then
          prefix = codes(slot)
        else
          call emit(prefix)
          if (next_code < 4096) then
            keys(slot) = key
            codes(slot) = next_code
            next_code = next_code+1
          else
            call emit(clear)
            keys = -1
            width = 9
            next_code = 258
          end if
          prefix = symbol
        end if
      end do
    end do
    call emit(prefix)
    call emit(eoi)
    if (bits > 0) then
      n = n+1
      out(n) = char(pending)
    end if
  contains
    subroutine emit(code)
      integer, intent(in) :: code
      pending = ior(pending, shiftl(code,bits))
      bits = bits+width
      do while (bits >= 8)
        n = n+1
        out(n) = char(iand(pending,255))
        pending = shiftr(pending,8)
        bits = bits-8
      end do
      ! The decoder inserts a string one code later than the encoder.
      if (width < 12 .and. next_code == 2**width) width = width+1
    end subroutine emit
  end subroutine pack_lzw
end module swirltran_gif
