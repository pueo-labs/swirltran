! Precision selector: state kind real32, basis and eigenvalues built in real64 and rounded.
module pm_prec
  use, intrinsic :: iso_fortran_env, only: real32, real64
  implicit none
  integer, parameter :: wp = real32, wb = real64
end module
