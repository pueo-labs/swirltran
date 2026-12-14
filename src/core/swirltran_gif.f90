!> Indexed GIF89a animation with optional dirty-rect delta encoding and streaming writer.
!> GIF89a sections 18-23 and Appendix F, https://www.w3.org/Graphics/GIF/spec-gif89a.txt
module swirltran_gif
  use swirltran_kinds, only: sp
  use swirltran_palette, only: palette_lut_t, palette_init, quantize_level, &
       DISPLAY_OLED, NUM_DISPLAY_PROFILES, display_apply_optics, bayer4_dither
  use swirltran_png, only: is_safe_png_path
  use swirltran_status, only: status_t, status_ok, status_fail, status_is_ok, &
       STAT_IO_ERROR, STAT_INVALID_ARG
  implicit none
  private

  public :: write_gif
  public :: gif_writer_t, gif_begin, gif_add_indexed_frame, gif_add_field_frame, gif_finish

  type :: gif_writer_t
    logical :: active = .false.
    integer :: unit_no = -1
    integer :: w = 0
    integer :: h = 0
    integer :: scale = 2
    integer :: delay = 5
    integer :: frame_count = 0
    integer :: theme_id = 1
    type(palette_lut_t) :: lut
    character(len=1), allocatable :: prev(:, :)
    character(len=1), allocatable :: packed(:)
    character(len=1), allocatable :: sub_buf(:)
    character(len=256) :: path = ''
  end type gif_writer_t

contains
  pure function word(n) result(bytes)
    integer, intent(in) :: n
    character(len=2) :: bytes
    bytes = char(mod(n, 256)) // char(n / 256)
  end function word

  !> One byte per pixel (x,y,t). Delay is in hundredths of a second.
  !> Optional delta=.true. crops frames f > 1 to the minimal changed bounding rectangle.
  subroutine write_gif(path, frames, palette, delay, st, delta)
    character(len=*), intent(in) :: path
    character, contiguous, intent(in) :: frames(:, :, :)
    integer, intent(in) :: palette(3, 0:255), delay
    type(status_t), intent(out) :: st
    logical, intent(in), optional :: delta
    character(len=4) :: dims
    character, allocatable :: packed(:), sub(:, :), sub_buf(:)
    integer :: u, ios, err, f, i, j, length, w, h, x0, x1, y0, y1, sw, sh, sub_cap
    logical :: use_delta

    use_delta = .false.
    if (present(delta)) use_delta = delta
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
    sub_cap = size(packed) + (size(packed) + 254) / 255 + 2
    allocate(sub_buf(sub_cap))
    do f=1,size(frames,3)
      if (ios /= 0) exit
      if (use_delta .and. f > 1) then
        call dirty_bounds(frames(:, :, f - 1), frames(:, :, f), w, h, x0, x1, y0, y1)
        sw = x1 - x0 + 1
        sh = y1 - y0 + 1
        allocate(sub(sw, sh))
        sub = frames(x0:x1, y0:y1, f)
        write(u, iostat=ios) '!', char(249), char(4), char(4), word(delay), word(0), &
             ',', word(x0 - 1), word(y0 - 1), word(sw), word(sh), char(0), char(8)
        if (ios == 0) call pack_lzw(sub, packed, length)
        deallocate(sub)
      else
        write(u, iostat=ios) '!', char(249), char(4), char(4), word(delay), word(0), &
             ',', word(0), word(0), dims, char(0), char(8)
        if (ios == 0) call pack_lzw(frames(:,:,f), packed, length)
      end if
      if (ios /= 0) exit
      call write_gif_subblocks(u, packed, length, sub_buf, ios)
    end do
    deallocate(sub_buf)
    if (ios == 0) write(u, iostat=ios) ';'
    if (ios /= 0) then
      close(u, status='delete', iostat=err)
      return
    end if
    close(u, iostat=err)
    if (err == 0) st = status_ok()
  end subroutine write_gif

  pure subroutine dirty_bounds(prev_f, curr_f, w, h, x0, x1, y0, y1)
    integer, intent(in) :: w, h
    character(len=1), intent(in) :: prev_f(w, h), curr_f(w, h)
    integer, intent(out) :: x0, x1, y0, y1
    integer :: x, y

    x0 = w + 1; x1 = 0; y0 = h + 1; y1 = 0
    do y = 1, h
      do x = 1, w
        if (curr_f(x, y) /= prev_f(x, y)) then
          if (x < x0) x0 = x
          if (x > x1) x1 = x
          if (y < y0) y0 = y
          if (y > y1) y1 = y
        end if
      end do
    end do
    if (x1 < x0) then
      x0 = 1; x1 = 1; y0 = 1; y1 = 1
    end if
  end subroutine dirty_bounds

  !> Open a streaming delta-compressed GIF89a animation backed by an OKLab palette.
  subroutine gif_begin(gw, path, nx, ny, scale, fps, theme_id, st)
    type(gif_writer_t), intent(inout) :: gw
    character(len=*), intent(in) :: path
    integer, intent(in) :: nx, ny, scale, fps, theme_id
    type(status_t), intent(out) :: st
    integer :: sc, w, h, ios, cios, i, j

    if (gw%active) then
      close(gw%unit_no, iostat=cios)
      gw%active = .false.
    end if
    if (allocated(gw%prev)) deallocate(gw%prev)
    if (allocated(gw%packed)) deallocate(gw%packed)
    if (allocated(gw%sub_buf)) deallocate(gw%sub_buf)
    gw%unit_no = -1; gw%w = 0; gw%h = 0; gw%frame_count = 0
    st = status_ok()
    if (.not. is_safe_png_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'gif_begin: unsafe or empty output path')
      return
    end if
    if (nx < 1 .or. ny < 1 .or. nx > 4096 .or. ny > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'gif_begin: invalid dimensions')
      return
    end if
    sc = max(1, min(4, scale))
    w = nx * sc
    h = ny * sc
    if (w > 4096 .or. h > 4096) then
      st = status_fail(STAT_INVALID_ARG, 'gif_begin: scaled dimensions exceed 4096')
      return
    end if
    call palette_init(gw%lut, theme_id, st)
    if (.not. status_is_ok(st)) return

    gw%scale = sc
    gw%w = w
    gw%h = h
    gw%theme_id = theme_id
    gw%delay = max(2, min(100, nint(100.0_sp / real(max(1, min(50, fps)), sp))))
    gw%path = trim(path)

    open(newunit=gw%unit_no, file=trim(path), status='replace', form='unformatted', &
         access='stream', action='write', iostat=ios)
    if (ios /= 0) then
      gw%unit_no = -1
      st = status_fail(STAT_IO_ERROR, 'gif_begin: cannot open ' // trim(path))
      return
    end if
    write(gw%unit_no, iostat=ios) 'GIF89a', word(w), word(h), char(247), word(0), &
         ((char(gw%lut%rgb(j, i)), j=1,3), i=0,255), &
         '!', char(255), char(11), 'NETSCAPE2.0', char(3), char(1), word(0), char(0)
    if (ios /= 0) then
      close(gw%unit_no, status='delete', iostat=cios)
      gw%unit_no = -1
      st = status_fail(STAT_IO_ERROR, 'gif_begin: header write failed')
      return
    end if
    allocate(gw%prev(w, h), gw%packed(2 * w * h + 16))
    allocate(gw%sub_buf(size(gw%packed) + (size(gw%packed) + 254) / 255 + 2))
    gw%active = .true.
  end subroutine gif_begin

  !> Append an indexed frame (w, h) to a streaming GIF with dirty-rect delta cropping.
  subroutine gif_add_indexed_frame(gw, frame, st)
    type(gif_writer_t), intent(inout) :: gw
    character(len=1), contiguous, intent(in) :: frame(:, :)
    type(status_t), intent(out) :: st
    character(len=1), allocatable :: sub(:, :)
    integer :: x0, x1, y0, y1, sw, sh, length, ios

    st = status_ok()
    if (.not. gw%active) then
      st = status_fail(STAT_INVALID_ARG, 'gif_add_indexed_frame: writer not active')
      return
    end if
    if (size(frame, 1) /= gw%w .or. size(frame, 2) /= gw%h) then
      st = status_fail(STAT_INVALID_ARG, 'gif_add_indexed_frame: dimension mismatch')
      return
    end if
    if (gw%frame_count == 0) then
      x0 = 1; x1 = gw%w; y0 = 1; y1 = gw%h
      write(gw%unit_no, iostat=ios) '!', char(249), char(4), char(4), word(gw%delay), word(0), &
           ',', word(0), word(0), word(gw%w), word(gw%h), char(0), char(8)
      if (ios == 0) call pack_lzw(frame, gw%packed, length)
    else
      call dirty_bounds(gw%prev, frame, gw%w, gw%h, x0, x1, y0, y1)
      sw = x1 - x0 + 1; sh = y1 - y0 + 1
      allocate(sub(sw, sh))
      sub = frame(x0:x1, y0:y1)
      write(gw%unit_no, iostat=ios) '!', char(249), char(4), char(4), word(gw%delay), word(0), &
           ',', word(x0 - 1), word(y0 - 1), word(sw), word(sh), char(0), char(8)
      if (ios == 0) call pack_lzw(sub, gw%packed, length)
      deallocate(sub)
    end if
    if (ios == 0) then
      call write_gif_subblocks(gw%unit_no, gw%packed, length, gw%sub_buf, ios)
    end if
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'gif_add_indexed_frame: write failed')
      return
    end if
    gw%prev = frame
    gw%frame_count = gw%frame_count + 1
  end subroutine gif_add_indexed_frame

  !> Append a normalized (nx, ny) scalar field frame with optional optics + Bayer dither.
  subroutine gif_add_field_frame(gw, field, st, display_profile)
    type(gif_writer_t), intent(inout) :: gw
    real(sp), intent(in) :: field(:, :)
    type(status_t), intent(out) :: st
    integer, intent(in), optional :: display_profile
    real(sp), allocatable :: opt_f(:, :), opt_t(:, :)
    character(len=1), allocatable :: idx_img(:, :)
    integer :: nx, ny, sc, dprof, i, j, sx, sy, px, py, k
    real(sp) :: v

    st = status_ok()
    if (.not. gw%active) then
      st = status_fail(STAT_INVALID_ARG, 'gif_add_field_frame: writer not active')
      return
    end if
    nx = size(field, 1); ny = size(field, 2)
    sc = gw%scale
    if (nx * sc /= gw%w .or. ny * sc /= gw%h) then
      st = status_fail(STAT_INVALID_ARG, 'gif_add_field_frame: field size mismatch')
      return
    end if
    dprof = DISPLAY_OLED
    if (present(display_profile)) then
      if (display_profile >= 1 .and. display_profile <= NUM_DISPLAY_PROFILES) dprof = display_profile
    end if
    allocate(idx_img(gw%w, gw%h))
    if (dprof /= DISPLAY_OLED) then
      allocate(opt_f(nx, ny), opt_t(nx, ny))
      call display_apply_optics(dprof, gw%lut%is_diverging, nx, ny, field, opt_f, opt_t)
      deallocate(opt_t)
    end if
    do j = 1, ny
      do i = 1, nx
        if (dprof /= DISPLAY_OLED) then
          v = opt_f(i, j)
        else
          v = field(i, j)
        end if
        do sy = 1, sc
          py = (j - 1) * sc + sy
          do sx = 1, sc
            px = (i - 1) * sc + sx
            k = quantize_level(v + bayer4_dither(px, py) / 255.0_sp)
            idx_img(px, py) = char(k)
          end do
        end do
      end do
    end do
    if (allocated(opt_f)) deallocate(opt_f)
    call gif_add_indexed_frame(gw, idx_img, st)
    deallocate(idx_img)
  end subroutine gif_add_field_frame

  !> Finalize and close a streaming GIF89a file.
  subroutine gif_finish(gw, st)
    type(gif_writer_t), intent(inout) :: gw
    type(status_t), intent(out) :: st
    integer :: ios, cios

    st = status_ok()
    if (.not. gw%active) then
      st = status_fail(STAT_INVALID_ARG, 'gif_finish: writer not active')
      return
    end if
    if (gw%frame_count < 1) then
      close(gw%unit_no, status='delete', iostat=cios)
      gw%active = .false.; gw%unit_no = -1
      if (allocated(gw%prev)) deallocate(gw%prev)
      if (allocated(gw%packed)) deallocate(gw%packed)
      if (allocated(gw%sub_buf)) deallocate(gw%sub_buf)
      st = status_fail(STAT_INVALID_ARG, 'gif_finish: zero frames written')
      return
    end if
    write(gw%unit_no, iostat=ios) ';'
    close(gw%unit_no, iostat=cios)
    gw%active = .false.; gw%unit_no = -1
    if (allocated(gw%prev)) deallocate(gw%prev)
    if (allocated(gw%packed)) deallocate(gw%packed)
    if (allocated(gw%sub_buf)) deallocate(gw%sub_buf)
    if (ios /= 0 .or. cios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'gif_finish: error finalizing GIF')
    end if
  end subroutine gif_finish

  !> Pack 255-byte GIF sub-blocks + terminator into one contiguous stream write.
  subroutine write_gif_subblocks(u, packed, length, sub_buf, ios)
    integer, intent(in) :: u, length
    character(len=1), intent(in) :: packed(:)
    character(len=1), intent(inout) :: sub_buf(:)
    integer, intent(out) :: ios
    integer :: i, n, p

    p = 0
    do i = 1, length, 255
      n = min(255, length - i + 1)
      p = p + 1
      sub_buf(p) = char(n)
      sub_buf(p + 1:p + n) = packed(i:i + n - 1)
      p = p + n
    end do
    p = p + 1
    sub_buf(p) = char(0)
    write(u, iostat=ios) sub_buf(1:p)
  end subroutine write_gif_subblocks

  subroutine pack_lzw(pixels, out, n)
    character, contiguous, intent(in) :: pixels(:, :)
    character, intent(out) :: out(:)
    integer, intent(out) :: n
    integer, parameter :: clear=256, eoi=257, mask=8191
    integer :: keys(0:mask), key_gen(0:mask), codes(0:mask), x, y, symbol, prefix, slot, key
    integer :: next_code, width, bits, pending, gen_id

    key_gen = 0
    gen_id = 1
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
        do while (key_gen(slot) == gen_id .and. keys(slot) /= key)
          slot = iand(slot+1, mask)
        end do
        if (key_gen(slot) == gen_id) then
          prefix = codes(slot)
        else
          call emit(prefix)
          if (next_code < 4096) then
            keys(slot) = key
            key_gen(slot) = gen_id
            codes(slot) = next_code
            next_code = next_code+1
          else
            call emit(clear)
            if (gen_id == huge(1)) then
              key_gen = 0
              gen_id = 1
            else
              gen_id = gen_id + 1
            end if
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
