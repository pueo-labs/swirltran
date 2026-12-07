!> NIST FIPS 180-4 / RFC 6234 verification tests for pure-Fortran SHA-256.
program check_sha256
  use, intrinsic :: iso_fortran_env, only: output_unit
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_sha256, only: sha256_string, sha256_file
  implicit none

  integer :: failures, u, ios
  character(len=64) :: digest
  type(status_t) :: st
  character(len=*), parameter :: TMP_FILE = 'build_sha256_test.tmp'

  failures = 0

  ! 1. Empty string "".
  call sha256_string('', digest)
  call expect(digest == 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855', &
       'SHA-256("") matches NIST FIPS 180-4')

  ! 2. "abc".
  call sha256_string('abc', digest)
  call expect(digest == 'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad', &
       'SHA-256("abc") matches NIST FIPS 180-4')

  ! 3. 448-bit two-block message.
  call sha256_string('abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq', digest)
  call expect(digest == '248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1', &
       'SHA-256(448-bit vector) matches NIST FIPS 180-4')

  ! 4. 896-bit multi-block message.
  call sha256_string('abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmno' // &
                     'ijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu', digest)
  call expect(digest == 'cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1', &
       'SHA-256(896-bit vector) matches NIST FIPS 180-4')

  ! 5. Stream file hashing matches string digest & rejects traversal.
  open(newunit=u, file=TMP_FILE, access='stream', form='unformatted', &
       action='write', status='replace', iostat=ios)
  write(u) 'abc'
  close(u)
  call sha256_file(TMP_FILE, digest, st)
  call expect(status_is_ok(st) .and. &
       digest == 'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad', &
       'sha256_file stream matches NIST vector for "abc"')
  open(newunit=u, file=TMP_FILE, status='old', iostat=ios)
  if (ios == 0) close(u, status='delete')

  call sha256_file('../escape.bin', digest, st)
  call expect(.not. status_is_ok(st), 'sha256_file rejects path traversal')

  if (failures == 0) then
    write(output_unit, '(a)') 'check_sha256: all passed'
  else
    write(output_unit, '(a,i0,a)') 'check_sha256: ', failures, ' failed'
    error stop 1
  end if

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_sha256
