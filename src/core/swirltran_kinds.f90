!> Single source of truth for numeric kinds across swirltran.
!>
!> Display kernels default to single precision (sp = real32) while reference
!> oracles, transform bases, and global reductions use double precision
!> (dp = real64). See docs/architecture.md and docs/math.md.
module swirltran_kinds
  use, intrinsic :: iso_fortran_env, only: real32, real64, int32, int64
  implicit none
  private

  public :: sp, dp, wp, i32, i64

  integer, parameter :: sp  = real32
  integer, parameter :: dp  = real64
  integer, parameter :: wp  = sp
  integer, parameter :: i32 = int32
  integer, parameter :: i64 = int64

end module swirltran_kinds
