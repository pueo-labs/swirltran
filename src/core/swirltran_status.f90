!> Structured status codes and messages for library procedures.
!>
!> Modules in src/core/ and src/term/ never call stop or error stop; they
!> return a status_t so the executable boundary can restore terminal state
!> cleanly before exiting. See docs/architecture.md.
module swirltran_status
  implicit none
  private

  public :: STAT_OK, STAT_INVALID_ARG, STAT_IO_ERROR
  public :: STAT_FORMAT_ERROR, STAT_UNSUPPORTED, STAT_HYGIENE_FAIL
  public :: MSG_LEN, status_t, status_ok, status_fail, status_is_ok

  integer, parameter :: STAT_OK           = 0
  integer, parameter :: STAT_INVALID_ARG  = 1
  integer, parameter :: STAT_IO_ERROR     = 2
  integer, parameter :: STAT_FORMAT_ERROR = 3
  integer, parameter :: STAT_UNSUPPORTED  = 4
  integer, parameter :: STAT_HYGIENE_FAIL = 5
  integer, parameter :: MSG_LEN           = 256

  type :: status_t
    integer :: code = STAT_OK
    character(len=MSG_LEN) :: message = ''
  end type status_t

contains

  pure function status_ok() result(st)
    type(status_t) :: st
    st%code = STAT_OK
    st%message = ''
  end function status_ok

  pure function status_fail(code, msg) result(st)
    integer, intent(in) :: code
    character(len=*), intent(in) :: msg
    type(status_t) :: st
    st%code = code
    st%message = ''
    if (len(msg) > 0) then
      st%message = msg(1:min(len(msg), MSG_LEN))
    end if
  end function status_fail

  pure function status_is_ok(st) result(ok)
    type(status_t), intent(in) :: st
    logical :: ok
    ok = (st%code == STAT_OK)
  end function status_is_ok

end module swirltran_status
