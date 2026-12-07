! Precision selector: state kind wp and basis kind wb, both real32 (basis built in single precision).
module pm_prec
  use, intrinsic :: iso_fortran_env, only: real32
  implicit none
  integer, parameter :: wp = real32, wb = real32
end module
