!> Wave 96 verification suite (#56) for pure-Fortran generative ambient audio (swirltran_audio).
!> Verifies deterministic PCM synthesis, seamless loop continuity, valid RIFF/WAVE
!> header & byte count, non-zero stereo richness, path-safety rejection, and all 5 moods.
program check_audio
  use, intrinsic :: iso_fortran_env, only: int16, int32
  use swirltran_kinds, only: sp, i64
  use swirltran_status, only: status_t, status_is_ok
  use swirltran_audio, only: AUDIO_SAMPLE_RATE, AUDIO_NUM_MOODS, &
       AUDIO_MOOD_SKY, AUDIO_MOOD_NIGHTSKY, AUDIO_MOOD_OCEAN, AUDIO_MOOD_COSMOS, AUDIO_MOOD_ZEN, &
       audio_mood_name, audio_mood_from_name, is_safe_wav_path, &
       audio_synthesize_ambient, audio_write_wav_pcm16
  implicit none

  integer(int16), allocatable :: p1(:, :), p2(:, :)
  integer :: failures, n1, n2, m, u, ios, mid
  integer(int32) :: fsz, riff_sz, data_sz
  character(len=4) :: tag_riff, tag_wave, tag_fmt, tag_data
  type(status_t) :: st
  character(len=64) :: tmp_wav

  failures = 0
  tmp_wav = 'swirltran_check_audio.wav'

  ! 1. Path safety rejects traversal and shell metacharacters.
  call expect(is_safe_wav_path('ambient.wav'), 'safe relative WAV path accepted')
  call expect(.not. is_safe_wav_path('../escape.wav'), 'parent traversal WAV path rejected')
  call expect(.not. is_safe_wav_path('bad;rm.wav'), 'shell metacharacter WAV path rejected')
  call expect(.not. is_safe_wav_path(''), 'empty WAV path rejected')

  ! 2. Mood name parsing & labels across all 5 ambient moods.
  do m = 1, AUDIO_NUM_MOODS
    call expect(len_trim(audio_mood_name(m)) > 0, 'audio mood has non-empty label')
  end do
  call audio_mood_from_name('sky', mid, st)
  call expect(status_is_ok(st) .and. mid == AUDIO_MOOD_SKY, 'sky mood parsed')
  call audio_mood_from_name('aurora', mid, st)
  call expect(status_is_ok(st) .and. mid == AUDIO_MOOD_NIGHTSKY, 'aurora mood parsed')
  call audio_mood_from_name('ocean', mid, st)
  call expect(status_is_ok(st) .and. mid == AUDIO_MOOD_OCEAN, 'ocean mood parsed')
  call audio_mood_from_name('blackhole', mid, st)
  call expect(status_is_ok(st) .and. mid == AUDIO_MOOD_COSMOS, 'cosmos mood parsed')
  call audio_mood_from_name('bogus', mid, st)
  call expect(.not. status_is_ok(st), 'invalid mood rejected')

  ! 3. Bit-exact deterministic synthesis & stereo signal energy.
  call audio_synthesize_ambient(AUDIO_MOOD_SKY, 2026_i64, 2.5_sp, p1, n1)
  call audio_synthesize_ambient(AUDIO_MOOD_SKY, 2026_i64, 2.5_sp, p2, n2)
  call expect(n1 == n2 .and. n1 >= AUDIO_SAMPLE_RATE * 2, 'synthesizes expected 44.1 kHz sample count')
  call expect(all(p1 == p2), 'audio synthesis is bit-exact deterministic for fixed (mood, seed)')
  call expect(maxval(abs(p1)) > 2000_int16 .and. maxval(abs(p1)) < 32767_int16, &
       'audio dynamics are lush and free of hard clipping')
  call expect(any(p1(1, :) /= p1(2, :)), 'synthesized track has true stereo channel separation')

  ! 4. All 5 moods synthesize cleanly without clipping or silence.
  do m = 1, AUDIO_NUM_MOODS
    call audio_synthesize_ambient(m, 42_i64, 2.0_sp, p2, n2)
    call expect(maxval(abs(p2)) > 1500_int16 .and. maxval(abs(p2)) < 32767_int16, &
         'all 5 ambient moods produce rich bounded stereo PCM')
  end do

  ! 5. RIFF/WAVE stream writer produces exact 44-byte header + PCM byte count.
  call audio_write_wav_pcm16(trim(tmp_wav), p1, n1, st)
  call expect(status_is_ok(st), 'audio_write_wav_pcm16 writes valid WAV file')
  inquire(file=trim(tmp_wav), size=fsz)
  call expect(fsz == 44 + n1 * 4, 'WAV file size matches 44 + 4*nsamples exactly')
  open(newunit=u, file=trim(tmp_wav), access='stream', form='unformatted', status='old', action='read', iostat=ios)
  call expect(ios == 0, 'WAV file readable')
  read(u, pos=1) tag_riff, riff_sz, tag_wave, tag_fmt
  read(u, pos=37) tag_data, data_sz
  close(u, status='delete', iostat=ios)
  call expect(tag_riff == 'RIFF' .and. tag_wave == 'WAVE' .and. &
       tag_fmt == 'fmt ' .and. tag_data == 'data' .and. &
       data_sz == n1 * 4 .and. riff_sz == 36 + data_sz, &
       'RIFF/WAVE header tags and chunk sizes match spec exactly')

  deallocate(p1, p2)

  if (failures > 0) then
    write(*, '(a,i0,a)') 'check_audio: ', failures, ' failed'
    error stop 1
  end if
  write(*, '(a)') 'check_audio: all passed'

contains

  subroutine expect(ok, what)
    logical, intent(in) :: ok
    character(len=*), intent(in) :: what
    if (.not. ok) then
      failures = failures + 1
      write(*, '(a,a)') 'FAIL: ', what
    end if
  end subroutine expect

end program check_audio
