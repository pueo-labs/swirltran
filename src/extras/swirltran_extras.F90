!> Optional extras module (off by default).
!>
!> Under the language rule (README.md), this single module is the only place
!> that may touch C bindings if a target compiler fails the standard Fortran
!> non-blocking keyboard test (issue #4). In the default build, SWIRLTRAN_EXTRAS
!> is undefined so this module compiles as 100% pure standard Fortran 2018 with
!> zero C references.
module swirltran_extras
  implicit none
  private

  public :: extras_enabled

contains

  pure function extras_enabled() result(enabled)
    logical :: enabled
#ifdef SWIRLTRAN_EXTRAS
    enabled = .true.
#else
    enabled = .false.
#endif
  end function extras_enabled

end module swirltran_extras
