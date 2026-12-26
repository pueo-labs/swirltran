!> Pure-Fortran 2018 generative ambient music synthesizer & RIFF/WAVE writer (Wave 96).
!>
!> 100% standard Fortran 2018: zero C bindings, zero external audio libraries,
!> zero OS calls in src/core/. Synthesizes lush, meditative 44.1 kHz 16-bit
!> stereo generative ambient soundscapes tuned to Swirltran's worlds:
!>   - AUDIO_MOOD_SKY      : F-Lydian warm pads, gentle chimes & coastal breeze
!>   - AUDIO_MOOD_NIGHTSKY : E-minor-9 arctic aurora shimmer, glassy bells & drone
!>   - AUDIO_MOOD_OCEAN    : C-major-9 cello pads & rhythmic rolling stereo surf
!>   - AUDIO_MOOD_COSMOS   : Deep D-minor sub-harmonic interstellar drone & reverb
!>   - AUDIO_MOOD_ZEN      : G-pentatonic meditative pads & soft marimba harmonics
!>
!> Features a 4-tap stereo Schroeder feedback reverb, slow resonant low-pass
!> filter modulation, Voss/Kellet 3-pole pink noise, soft tanh mastering limiter,
!> and equal-power tail-to-head crossfade for click-free infinite looping.
module swirltran_audio
  use, intrinsic :: iso_fortran_env, only: int16, int32
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use swirltran_kinds, only: sp, dp, i64
  use swirltran_status, only: status_t, status_ok, status_fail, STAT_INVALID_ARG, STAT_IO_ERROR
  implicit none
  private

  public :: AUDIO_SAMPLE_RATE, AUDIO_NUM_MOODS
  public :: AUDIO_MOOD_SKY, AUDIO_MOOD_NIGHTSKY, AUDIO_MOOD_OCEAN, &
            AUDIO_MOOD_COSMOS, AUDIO_MOOD_ZEN
  public :: audio_mood_name, audio_mood_from_name, is_safe_wav_path
  public :: audio_synthesize_ambient, audio_write_wav_pcm16, audio_generate_wav

  integer, parameter :: AUDIO_SAMPLE_RATE = 44100
  integer, parameter :: AUDIO_MOOD_SKY      = 1
  integer, parameter :: AUDIO_MOOD_NIGHTSKY = 2
  integer, parameter :: AUDIO_MOOD_OCEAN    = 3
  integer, parameter :: AUDIO_MOOD_COSMOS   = 4
  integer, parameter :: AUDIO_MOOD_ZEN      = 5
  integer, parameter :: AUDIO_NUM_MOODS     = 5

  real(dp), parameter :: TWO_PI = 6.2831853071795864769_dp

contains

  pure function audio_mood_name(mood_id) result(lbl)
    integer, intent(in) :: mood_id
    character(len=20) :: lbl
    select case (mood_id)
    case (AUDIO_MOOD_SKY);      lbl = 'sky-lydian'
    case (AUDIO_MOOD_NIGHTSKY); lbl = 'aurora-shimmer'
    case (AUDIO_MOOD_OCEAN);    lbl = 'ocean-surf'
    case (AUDIO_MOOD_COSMOS);   lbl = 'cosmos-drone'
    case (AUDIO_MOOD_ZEN);      lbl = 'zen-pentatonic'
    case default;               lbl = 'zen-pentatonic'
    end select
  end function audio_mood_name

  pure subroutine audio_mood_from_name(name, mood_id, st)
    character(len=*), intent(in) :: name
    integer, intent(out) :: mood_id
    type(status_t), intent(out) :: st
    character(len=24) :: low
    integer :: i, ic

    low = ''
    do i = 1, min(len_trim(name), len(low))
      ic = iachar(name(i:i))
      if (ic >= iachar('A') .and. ic <= iachar('Z')) then
        low(i:i) = achar(ic + 32)
      else
        low(i:i) = name(i:i)
      end if
    end do

    select case (trim(low))
    case ('sky', 'clouds', 'cloudwatch', 'sky-lydian', 'lydian')
      mood_id = AUDIO_MOOD_SKY; st = status_ok()
    case ('nightsky', 'aurora', 'fjord', 'aurora-shimmer', 'stars')
      mood_id = AUDIO_MOOD_NIGHTSKY; st = status_ok()
    case ('ocean', 'waves', 'sea', 'surf', 'ocean-surf')
      mood_id = AUDIO_MOOD_OCEAN; st = status_ok()
    case ('cosmos', 'blackhole', 'space', 'drone', 'cosmos-drone')
      mood_id = AUDIO_MOOD_COSMOS; st = status_ok()
    case ('zen', 'calm', 'vibe', 'studio', 'zen-pentatonic')
      mood_id = AUDIO_MOOD_ZEN; st = status_ok()
    case default
      mood_id = AUDIO_MOOD_ZEN
      st = status_fail(STAT_INVALID_ARG, 'unknown soundtrack mood: ' // trim(name))
    end select
  end subroutine audio_mood_from_name

  !> Reject empty, parent-traversal, shell-metacharacter, or control-char WAV paths.
  pure logical function is_safe_wav_path(path) result(ok)
    character(len=*), intent(in) :: path
    integer :: i, n, ic
    ok = .false.
    n = len_trim(path)
    if (n <= 0 .or. n > 240) return
    if (index(path(1:n), '..') > 0) return
    do i = 1, n
      ic = iachar(path(i:i))
      if (ic < 32 .or. ic == 127) return
      if (index(';|`$&<>()''"\\', path(i:i)) > 0) return
    end do
    ok = .true.
  end function is_safe_wav_path

  !> Deterministic overflow-proof (-ftrapv safe) uniform PRNG step in [-1, 1].
  pure subroutine next_white(state, r_out)
    integer(i64), intent(inout) :: state
    real(dp), intent(out) :: r_out
    state = iand(state * 1103515245_i64 + 12345_i64, 2147483647_i64)
    r_out = (real(state, dp) / 1073741823.5_dp) - 1.0_dp
  end subroutine next_white

  !> Synthesize a deterministic, seamlessly loopable stereo 44.1 kHz ambient track
  !> into pcm(2, nsamples) (16-bit signed PCM).
  pure subroutine audio_synthesize_ambient(mood_id, seed, duration_s, pcm, nsamples)
    integer, intent(in) :: mood_id
    integer(i64), intent(in) :: seed
    real(sp), intent(in) :: duration_s
    integer(int16), allocatable, intent(out) :: pcm(:, :)
    integer, intent(out) :: nsamples

    integer, parameter :: N_NOTES = 7
    integer, parameter :: D1 = 1553, D2 = 1987, D3 = 2411, D4 = 2903
    real(dp) :: freqs(N_NOTES), ph_a(N_NOTES), ph_b(N_NOTES), lfo_r(N_NOTES), pan_l(N_NOTES), pan_r(N_NOTES)
    real(dp) :: chime_t(12), chime_f(12), chime_p(12)
    real(dp), allocatable :: buf(:, :)
    real(dp) :: dly1(0:D1-1), dly2(0:D2-1), dly3(0:D3-1), dly4(0:D4-1)
    real(dp) :: dur_c, dt, t, lp_l, lp_r, b0, b1, b2, wn, pink
    real(dp) :: sl, sr, pad_l, pad_r, ch_l, ch_r, env, wt, det, surf_env, noise_gain
    real(dp) :: r1, r2, r3, r4, rev_l, rev_r, cut, xfade, w_a, w_b
    integer :: i, k, n_total, n_xfade, i1, i2, i3, i4, m_use, note_idx
    integer(i64) :: rng

    dur_c = real(max(2.0_sp, min(90.0_sp, duration_s)), dp)
    nsamples = max(AUDIO_SAMPLE_RATE, nint(dur_c * real(AUDIO_SAMPLE_RATE, dp)))
    n_xfade = min(nsamples / 3, nint(2.2_dp * real(AUDIO_SAMPLE_RATE, dp)))
    n_total = nsamples + n_xfade
    dt = 1.0_dp / real(AUDIO_SAMPLE_RATE, dp)

    allocate(buf(2, n_total), pcm(2, nsamples))
    m_use = max(1, min(AUDIO_NUM_MOODS, mood_id))

    ! Musical modal voicings (Hz): warm root, fifth, ninth/color tones, upper shimmer.
    select case (m_use)
    case (AUDIO_MOOD_SKY)
      ! F Lydian: F2, C3, G3, A3, C4, E4, B4 (airy, sunlit, open horizon)
      freqs = [ 87.31_dp, 130.81_dp, 196.00_dp, 220.00_dp, 261.63_dp, 329.63_dp, 493.88_dp ]
      noise_gain = 0.045_dp
    case (AUDIO_MOOD_NIGHTSKY)
      ! E Minor 9: E2, B2, F#3, G3, B3, D4, F#4 (crystalline arctic aurora)
      freqs = [ 82.41_dp, 123.47_dp, 185.00_dp, 196.00_dp, 246.94_dp, 293.66_dp, 369.99_dp ]
      noise_gain = 0.018_dp
    case (AUDIO_MOOD_OCEAN)
      ! C Major 9: C2, G2, D3, E3, G3, B3, D4 (warm Pacific swell chords + surf)
      freqs = [ 65.41_dp,  98.00_dp, 146.83_dp, 164.81_dp, 196.00_dp, 246.94_dp, 293.66_dp ]
      noise_gain = 0.135_dp
    case (AUDIO_MOOD_COSMOS)
      ! D Minor Deep Drone: D1(58.3), A2, D3, E3, F3, A3, C4 (vast dark space)
      freqs = [ 58.27_dp, 110.00_dp, 146.83_dp, 164.81_dp, 174.61_dp, 220.00_dp, 261.63_dp ]
      noise_gain = 0.025_dp
    case default
      ! G Pentatonic: G2, D3, A3, B3, D4, E4, G4 (serene fluid meditation)
      freqs = [ 98.00_dp, 146.83_dp, 220.00_dp, 246.94_dp, 293.66_dp, 329.63_dp, 392.00_dp ]
      noise_gain = 0.022_dp
    end select

    rng = iand(ieor(iand(seed, 2147483647_i64), int(m_use * 7919, i64)) + 123457_i64, 2147483647_i64)
    do k = 1, N_NOTES
      call next_white(rng, wn)
      ph_a(k) = (wn + 1.0_dp) * 3.14159_dp
      ph_b(k) = ph_a(k) * 0.7_dp + 0.5_dp
      lfo_r(k) = (0.045_dp + 0.018_dp * real(k, dp)) * (1.0_dp + 0.15_dp * wn)
      ! Gentle stereo spread across voices.
      wt = real(k - 1, dp) / real(N_NOTES - 1, dp)
      pan_l(k) = cos(0.5_dp * 1.5707963_dp * (0.25_dp + 0.5_dp * wt))
      pan_r(k) = sin(0.5_dp * 1.5707963_dp * (0.25_dp + 0.5_dp * wt))
    end do

    ! Schedule 12 gentle generative crystalline bell/harmonic chimes across the loop.
    do k = 1, 12
      call next_white(rng, wn)
      chime_t(k) = (real(k - 1, dp) + 0.35_dp + 0.25_dp * wn) * (dur_c / 12.0_dp)
      call next_white(rng, wn)
      note_idx = 3 + mod(abs(nint(wn * 100.0_dp)) + k, N_NOTES - 2)
      chime_f(k) = freqs(note_idx) * merge(2.0_dp, 1.0_dp, mod(k, 3) == 0)
      call next_white(rng, wn)
      chime_p(k) = 0.25_dp + 0.50_dp * (0.5_dp * (wn + 1.0_dp))
    end do

    dly1 = 0.0_dp; dly2 = 0.0_dp; dly3 = 0.0_dp; dly4 = 0.0_dp
    i1 = 0; i2 = 0; i3 = 0; i4 = 0
    lp_l = 0.0_dp; lp_r = 0.0_dp
    b0 = 0.0_dp; b1 = 0.0_dp; b2 = 0.0_dp

    do i = 1, n_total
      t = real(i - 1, dp) * dt

      ! 1. Warm detuned harmonic pad cluster with slow breathing LFO envelopes.
      pad_l = 0.0_dp; pad_r = 0.0_dp
      do k = 1, N_NOTES
        det = 1.0_dp + 0.0022_dp * real(mod(k, 3) - 1, dp)
        ph_a(k) = ph_a(k) + TWO_PI * freqs(k) * dt
        ph_b(k) = ph_b(k) + TWO_PI * freqs(k) * det * dt
        if (ph_a(k) > TWO_PI) ph_a(k) = ph_a(k) - TWO_PI
        if (ph_b(k) > TWO_PI) ph_b(k) = ph_b(k) - TWO_PI
        ! Smooth warm waveform: fundamental + soft 2nd harmonic warmth.
        env = (0.48_dp + 0.52_dp * sin(TWO_PI * lfo_r(k) * t + real(k, dp) * 1.1_dp))**2
        wt = (0.72_dp * sin(ph_a(k)) + 0.28_dp * sin(ph_b(k)) + 0.14_dp * sin(2.0_dp * ph_a(k))) * &
             env * (0.16_dp / (1.0_dp + 0.14_dp * real(k - 1, dp)))
        pad_l = pad_l + wt * pan_l(k)
        pad_r = pad_r + wt * pan_r(k)
      end do

      ! 2. Gentle crystalline Rhodes/bell overtones blooming softly over the pad.
      ch_l = 0.0_dp; ch_r = 0.0_dp
      do k = 1, 12
        wt = t - chime_t(k)
        if (wt >= 0.0_dp .and. wt < 4.5_dp) then
          env = (1.0_dp - exp(-wt * 22.0_dp)) * exp(-wt * 0.95_dp)
          det = sin(TWO_PI * chime_f(k) * wt + 0.45_dp * exp(-wt * 2.5_dp) * sin(TWO_PI * 2.0_dp * chime_f(k) * wt))
          ch_l = ch_l + 0.11_dp * env * det * cos(1.5707963_dp * chime_p(k))
          ch_r = ch_r + 0.11_dp * env * det * sin(1.5707963_dp * chime_p(k))
        end if
      end do

      ! 3. Paul Kellet 3-pole pink noise sculpted into gentle wind or rolling ocean surf.
      call next_white(rng, wn)
      b0 = 0.99765_dp * b0 + wn * 0.0990460_dp
      b1 = 0.96300_dp * b1 + wn * 0.2965164_dp
      b2 = 0.57000_dp * b2 + wn * 1.0526913_dp
      pink = (b0 + b1 + b2 + wn * 0.1848_dp) * 0.18_dp
      if (m_use == AUDIO_MOOD_OCEAN) then
        ! Rhythmic 8.5-second rolling ocean wave surge stereo modulation.
        surf_env = 0.42_dp + 0.58_dp * (0.5_dp + 0.5_dp * sin(TWO_PI * t / 8.5_dp))**1.6_dp
      else
        surf_env = 0.72_dp + 0.28_dp * sin(TWO_PI * t / 11.0_dp)
      end if

      sl = pad_l + ch_l + pink * noise_gain * surf_env
      sr = pad_r + ch_r + pink * noise_gain * (0.85_dp * surf_env + 0.15_dp)

      ! 4. Warm breathing 1-pole analog low-pass filter.
      cut = 0.095_dp + 0.055_dp * (0.5_dp + 0.5_dp * sin(TWO_PI * t / 13.0_dp))
      if (m_use == AUDIO_MOOD_COSMOS) cut = cut * 0.65_dp
      lp_l = lp_l + cut * (sl - lp_l)
      lp_r = lp_r + cut * (sr - lp_r)

      ! 5. 4-tap stereo Schroeder feedback reverb for lush spatial depth.
      r1 = dly1(i1); r2 = dly2(i2); r3 = dly3(i3); r4 = dly4(i4)
      dly1(i1) = lp_l + 0.46_dp * r3
      dly2(i2) = lp_r + 0.46_dp * r4
      dly3(i3) = 0.5_dp * (lp_l + lp_r) + 0.42_dp * r2
      dly4(i4) = 0.5_dp * (lp_r - lp_l) + 0.42_dp * r1
      i1 = i1 + 1; if (i1 >= D1) i1 = 0
      i2 = i2 + 1; if (i2 >= D2) i2 = 0
      i3 = i3 + 1; if (i3 >= D3) i3 = 0
      i4 = i4 + 1; if (i4 >= D4) i4 = 0
      rev_l = 0.66_dp * lp_l + 0.34_dp * (r1 + r3)
      rev_r = 0.66_dp * lp_r + 0.34_dp * (r2 + r4)

      buf(1, i) = rev_l
      buf(2, i) = rev_r
    end do

    ! Equal-power tail-to-head crossfade so infinite playback loops with zero click/seam.
    do i = 1, n_xfade
      xfade = real(i - 1, dp) / real(max(1, n_xfade - 1), dp)
      w_a = sin(0.5_dp * 3.141592653589793_dp * xfade)
      w_b = cos(0.5_dp * 3.141592653589793_dp * xfade)
      buf(1, i) = w_a * buf(1, i) + w_b * buf(1, nsamples + i)
      buf(2, i) = w_a * buf(2, i) + w_b * buf(2, nsamples + i)
    end do

    ! Soft tanh mastering limiter with comfortable -3 dB headroom -> 16-bit signed PCM.
    do concurrent (i = 1:nsamples) local(sl, sr)
      sl = tanh(buf(1, i) * 1.45_dp) * 0.72_dp
      sr = tanh(buf(2, i) * 1.45_dp) * 0.72_dp
      if (.not. ieee_is_finite(sl)) sl = 0.0_dp
      if (.not. ieee_is_finite(sr)) sr = 0.0_dp
      pcm(1, i) = int(max(-32767, min(32767, nint(sl * 32767.0_dp))), int16)
      pcm(2, i) = int(max(-32767, min(32767, nint(sr * 32767.0_dp))), int16)
    end do
    deallocate(buf)
  end subroutine audio_synthesize_ambient

  !> Write a spec-compliant 44.1 kHz 16-bit stereo RIFF/WAVE file in pure Fortran stream I/O.
  subroutine audio_write_wav_pcm16(path, pcm, nsamples, st)
    character(len=*), intent(in) :: path
    integer, intent(in) :: nsamples
    integer(int16), intent(in) :: pcm(2, nsamples)
    type(status_t), intent(out) :: st
    integer :: u, ios
    integer(int32) :: data_bytes, riff_size, fmt_size, sample_rate, byte_rate
    integer(int16) :: audio_fmt, num_ch, block_align, bits_per_sample

    if (.not. is_safe_wav_path(path)) then
      st = status_fail(STAT_INVALID_ARG, 'unsafe WAV output path: ' // trim(path))
      return
    end if
    if (nsamples < 1 .or. nsamples > AUDIO_SAMPLE_RATE * 120) then
      st = status_fail(STAT_INVALID_ARG, 'invalid WAV sample count')
      return
    end if

    data_bytes      = int(nsamples, int32) * 4_int32
    riff_size       = 36_int32 + data_bytes
    fmt_size        = 16_int32
    audio_fmt       = 1_int16   ! PCM
    num_ch          = 2_int16   ! Stereo
    sample_rate     = int(AUDIO_SAMPLE_RATE, int32)
    bits_per_sample = 16_int16
    block_align     = 4_int16
    byte_rate       = sample_rate * int(block_align, int32)

    open(newunit=u, file=trim(path), access='stream', form='unformatted', &
         status='replace', action='write', iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'could not open WAV file for writing: ' // trim(path))
      return
    end if
    write(u, iostat=ios) 'RIFF', riff_size, 'WAVE', 'fmt ', fmt_size, &
         audio_fmt, num_ch, sample_rate, byte_rate, block_align, bits_per_sample, &
         'data', data_bytes, pcm
    close(u, iostat=ios)
    if (ios /= 0) then
      st = status_fail(STAT_IO_ERROR, 'error writing WAV file: ' // trim(path))
      return
    end if
    st = status_ok()
  end subroutine audio_write_wav_pcm16

  !> Convenience helper: synthesize and write a seamless stereo ambient WAV file.
  subroutine audio_generate_wav(path, mood_id, seed, duration_s, st)
    character(len=*), intent(in) :: path
    integer, intent(in) :: mood_id
    integer(i64), intent(in) :: seed
    real(sp), intent(in) :: duration_s
    type(status_t), intent(out) :: st
    integer(int16), allocatable :: pcm(:, :)
    integer :: nsamples

    call audio_synthesize_ambient(mood_id, seed, duration_s, pcm, nsamples)
    call audio_write_wav_pcm16(path, pcm, nsamples, st)
    if (allocated(pcm)) deallocate(pcm)
  end subroutine audio_generate_wav

end module swirltran_audio
