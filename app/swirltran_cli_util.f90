!> Shared pure-Fortran CLI parsing, string, sorting, and scene-PNG helpers for app/.
module swirltran_cli_util
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_IO_ERROR
  use swirltran_palette, only: palette_theme_name
  use swirltran_png, only: write_field_png, write_cinema_png
  implicit none
  private

  public :: ends_with_ci, to_lower_str, buf_append
  public :: parse_cli_int, parse_cli_dp, parse_cli_sp
  public :: normalize_key_lower, step_studio_fps
  public :: percentiles, quicksort_dp
  public :: save_scene_png_with_opts
  public :: next_snapshot_path

contains

  !> Find a free numbered filename. The PNG writer enforces STATUS='NEW'.
  subroutine next_snapshot_path(prefix, seq, path, st)
    character(len=*), intent(in) :: prefix
    integer, intent(inout) :: seq
    character(len=*), intent(out) :: path
    type(status_t), intent(out) :: st
    logical :: exists
    integer :: ios

    path = ''
    do while (seq < 9999)
      seq = seq + 1
      write(path, '(a,i4.4,a)', iostat=ios) prefix, seq, '.png'
      if (ios /= 0) exit
      inquire(file=trim(path), exist=exists, iostat=ios)
      if (ios /= 0) exit
      if (.not. exists) then
        st = status_ok()
        return
      end if
    end do
    path = ''
    st = status_fail(STAT_IO_ERROR, 'no free snapshot name')
  end subroutine next_snapshot_path

  pure function ends_with_ci(str, suffix) result(matched)
    character(len=*), intent(in) :: str, suffix
    logical :: matched
    integer :: ls, lt, i, c1, c2

    ls = len_trim(str)
    lt = len(suffix)
    matched = .false.
    if (ls < lt .or. lt == 0) return
    do i = 1, lt
      c1 = iachar(str(ls - lt + i:ls - lt + i))
      c2 = iachar(suffix(i:i))
      if (c1 >= iachar('A') .and. c1 <= iachar('Z')) c1 = c1 + 32
      if (c2 >= iachar('A') .and. c2 <= iachar('Z')) c2 = c2 + 32
      if (c1 /= c2) return
    end do
    matched = .true.
  end function ends_with_ci

  pure function to_lower_str(s) result(out)
    character(len=*), intent(in) :: s
    character(len=len(s)) :: out
    integer :: i, ic

    out = ''
    do i = 1, min(len_trim(s), len(out))
      ic = iachar(s(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        out(i:i) = achar(ic + 32)
      else
        out(i:i) = s(i:i)
      end if
    end do
  end function to_lower_str

  pure subroutine buf_append(buf, pos, s)
    character(len=*), intent(inout) :: buf
    integer, intent(inout) :: pos
    character(len=*), intent(in) :: s
    integer :: ns

    ns = len(s)
    if (ns <= 0) return
    if (pos + ns <= len(buf)) then
      buf(pos + 1:pos + ns) = s
      pos = pos + ns
    end if
  end subroutine buf_append

  !> Strict signed ASCII integer parser (rejects '/', trailing chars, overflow).
  pure subroutine parse_cli_int(s, val, ok)
    character(len=*), intent(in) :: s
    integer, intent(out) :: val
    logical, intent(out) :: ok
    integer :: i, i1, i2, d, sgn
    integer(i64) :: acc

    val = 0; ok = .false.
    i1 = 1
    do
      if (i1 > len(s)) exit
      if (s(i1:i1) /= ' ') exit
      i1 = i1 + 1
    end do
    i2 = len_trim(s)
    if (i1 > i2) return
    sgn = 1
    if (s(i1:i1) == '-') then
      sgn = -1; i1 = i1 + 1
    else if (s(i1:i1) == '+') then
      i1 = i1 + 1
    end if
    if (i1 > i2 .or. i2 - i1 + 1 > 9) return
    acc = 0_i64
    do i = i1, i2
      d = iachar(s(i:i)) - iachar('0')
      if (d < 0 .or. d > 9) return
      acc = acc * 10_i64 + int(d, i64)
    end do
    val = int(int(sgn, i64) * acc)
    ok = .true.
  end subroutine parse_cli_int

  !> Strict finite real64 parser (rejects '/', NaN, Inf, non-numeric tokens).
  subroutine parse_cli_dp(s, val, ok)
    character(len=*), intent(in) :: s
    real(dp), intent(out) :: val
    logical, intent(out) :: ok
    integer :: i, i1, i2, ios
    character(len=1) :: ch
    logical :: has_digit

    val = 0.0_dp; ok = .false.
    i1 = 1
    do
      if (i1 > len(s)) exit
      if (s(i1:i1) /= ' ') exit
      i1 = i1 + 1
    end do
    i2 = len_trim(s)
    if (i1 > i2 .or. i2 - i1 + 1 > 40) return
    has_digit = .false.
    do i = i1, i2
      ch = s(i:i)
      if (ch >= '0' .and. ch <= '9') then
        has_digit = .true.
      else if (ch /= '+' .and. ch /= '-' .and. ch /= '.' .and. &
               ch /= 'e' .and. ch /= 'E' .and. ch /= 'd' .and. ch /= 'D') then
        return
      end if
    end do
    if (.not. has_digit) return
    read(s(i1:i2), *, iostat=ios) val
    if (ios /= 0) then
      val = 0.0_dp; return
    end if
    if (.not. ieee_is_finite(val)) then
      val = 0.0_dp; return
    end if
    ok = .true.
  end subroutine parse_cli_dp

  !> Strict finite real32 parser (rejects '/', NaN, Inf, non-numeric tokens).
  subroutine parse_cli_sp(s, val, ok)
    character(len=*), intent(in) :: s
    real(sp), intent(out) :: val
    logical, intent(out) :: ok
    real(dp) :: tmp

    val = 0.0_sp
    call parse_cli_dp(s, tmp, ok)
    if (.not. ok) return
    if (abs(tmp) > real(huge(1.0_sp), dp)) then
      ok = .false.; return
    end if
    val = real(tmp, sp)
    if (.not. ieee_is_finite(val)) ok = .false.
  end subroutine parse_cli_sp

  !> Normalize ASCII uppercase letters A..Z to lowercase for Caps-Lock-friendly live keys.
  pure function normalize_key_lower(code) result(out_code)
    integer, intent(in) :: code
    integer :: out_code
    if (code >= iachar('A') .and. code <= iachar('Z')) then
      out_code = code + 32
    else
      out_code = code
    end if
  end function normalize_key_lower

  !> Step live studio playback speed cleanly across ergonomic FPS stops.
  pure function step_studio_fps(cur_f, dir) result(next_f)
    integer, intent(in) :: cur_f, dir
    integer :: next_f, k
    integer, parameter :: STOPS(6) = [10, 15, 20, 30, 45, 60]

    next_f = cur_f
    if (dir > 0) then
      do k = 1, 6
        if (STOPS(k) > cur_f) then
          next_f = STOPS(k); return
        end if
      end do
      next_f = STOPS(6)
    else
      do k = 6, 1, -1
        if (STOPS(k) < cur_f) then
          next_f = STOPS(k); return
        end if
      end do
      next_f = STOPS(1)
    end if
  end function step_studio_fps

  subroutine percentiles(arr, n, p50, p99)
    integer, intent(in) :: n
    real(dp), intent(in) :: arr(n)
    real(dp), intent(out) :: p50, p99
    real(dp), allocatable :: tmp(:)
    integer :: i50, i99

    allocate(tmp(n))
    tmp = arr
    call quicksort_dp(tmp, 1, n)
    i50 = max(1, min(n, (n + 1) / 2))
    i99 = max(1, min(n, ceiling(0.99_dp * real(n, dp))))
    p50 = tmp(i50)
    p99 = tmp(i99)
    deallocate(tmp)
  end subroutine percentiles

  !> Iterative in-place heapsort: guaranteed O(N log N) time and O(1) stack depth.
  pure subroutine quicksort_dp(a, lo, hi)
    real(dp), intent(inout) :: a(:)
    integer, intent(in) :: lo, hi
    integer :: n, start, root, child, swap_idx, end_idx
    real(dp) :: tmp

    n = hi - lo + 1
    if (n <= 1) return
    do start = n / 2, 1, -1
      root = start
      do while (2 * root <= n)
        child = 2 * root
        swap_idx = root
        if (a(lo + swap_idx - 1) < a(lo + child - 1)) swap_idx = child
        if (child + 1 <= n) then
          if (a(lo + swap_idx - 1) < a(lo + child)) swap_idx = child + 1
        end if
        if (swap_idx == root) exit
        tmp = a(lo + root - 1)
        a(lo + root - 1) = a(lo + swap_idx - 1)
        a(lo + swap_idx - 1) = tmp
        root = swap_idx
      end do
    end do
    do end_idx = n, 2, -1
      tmp = a(lo)
      a(lo) = a(lo + end_idx - 1)
      a(lo + end_idx - 1) = tmp
      root = 1
      do while (2 * root <= end_idx - 1)
        child = 2 * root
        swap_idx = root
        if (a(lo + swap_idx - 1) < a(lo + child - 1)) swap_idx = child
        if (child + 1 <= end_idx - 1) then
          if (a(lo + swap_idx - 1) < a(lo + child)) swap_idx = child + 1
        end if
        if (swap_idx == root) exit
        tmp = a(lo + root - 1)
        a(lo + root - 1) = a(lo + swap_idx - 1)
        a(lo + swap_idx - 1) = tmp
        root = swap_idx
      end do
    end do
  end subroutine quicksort_dp

  !> Save either a classic pixel-perfect retro PNG or a HiDPI/4K cinema PNG.
  subroutine save_scene_png_with_opts(path, fld, w, h, tid, label, &
       cinema_mode, cinema_w, cinema_h, display_prof, rst)
    character(len=*), intent(in) :: path, label
    integer, intent(in) :: w, h, tid, cinema_w, cinema_h, display_prof
    logical, intent(in) :: cinema_mode
    real(sp), intent(in) :: fld(w, h)
    type(status_t), intent(out) :: rst
    character(len=64) :: sub

    if (cinema_mode) then
      write(sub, '(i0,a,i0,a,a)') cinema_w, 'x', cinema_h, ' ~ ', &
           trim(palette_theme_name(tid))
      call write_cinema_png(trim(path), fld, w, h, tid, cinema_w, cinema_h, &
           trim(label), trim(sub), rst, display_profile=display_prof)
    else
      call write_field_png(trim(path), fld, w, h, tid, &
           max(1, min(3, (4096 - 20) / max(1, max(w, h)))), rst, display_profile=display_prof)
    end if
  end subroutine save_scene_png_with_opts

end module swirltran_cli_util
