# Phase 0 — The two voices (Q1–Q6)

Run `phase0.m` with both original WAVs in this directory. The command window
prints the channel checks, speaking turns, pitch and cumulative energy tables.

| Question | Measurement and interpretation |
|---|---|
| Q1 | Each 16-bit stereo recording has 9,013,240 samples per channel at 48 kHz (187.776 s). A has 184 mismatches of at most one LSB. B has none. Channel 1 meets the tolerance for both. |
| [Q2](Q2_voices.png) | At −45 dBFS with 50 ms frames, 1,421 frames contain A only, 1,025 B only, 1,310 neither and zero both. The decision depends on the threshold and frame boundaries. |
| [Q3](Q3_spectra.png) | Full-record bin spacing is 0.0053255 Hz. Speech varies over time, so use short voiced excerpts to estimate pitch. |
| [Q4](Q4_pitch.png) | For the selected vowels the periods are 444 and 228 samples, giving 108.11 and 210.53 Hz. A 50 ms FFT has 20 Hz spacing. Padding samples the spectrum more finely without extending the observation. |
| [Q5](Q5_energy.png) | The first frequencies containing 99% of the energy are 7183.4 and 6715.2 Hz. A 3.4 kHz cutoff discards 7.36% and 4.28%. |
| [Q6](Q6_time.png) | Interpolate by four to 192 kHz, then scale the peaks to 0.9 and 0.2. The old sample locations agree to within 4e−16 after scaling. [Spectra](Q6_spectrum.png) |

## How Q6 preserves the recording

Treat the record as one period. Keep the positive and negative DFT bins at
their physical frequencies, insert zeros between them and split the old
Nyquist bin equally across its two new positions for even-length input.
The inverse transform divides by four times as many samples, so multiply
by four. Every fourth grid value then agrees with the scaled recording.
The grid is a band-limited interpolation of the same duration.
