# Phase 2 · The room

Run `phase2` from this directory in MATLAB with the Signal Processing Toolbox. Keep the sibling phase directories together and put the two supplied WAVs in `Phase_0`. All values below use Table 3 of the course handout. Q17–Q21 use the original room gains.

| Question | Result | Files |
|---|---|---|
| Q17 | Room A direct arrival 1.457726 ms, 23.3236 sampling periods, 279.8834 grid intervals. Rounded sample 280, MATLAB index 281. | [Paths](Q17_paths.png) · [Table](Q17_paths.csv) |
| Q18 | The baseline room adds a short tail. At 1 ms the voice changes colour, at 30 ms it sounds doubled, and at 300 ms a separate repetition is audible. Comb spacing 1000, 33.333 and 3.333 Hz. | [Two paths](Q18_rooms.png) · [Dry](Q18_dry.wav) · [Room A](Q18_room_A.wav) · [1 ms](Q18_1ms.wav) · [30 ms](Q18_30ms.wav) · [300 ms](Q18_300ms.wav) |
| Q19 | Exact peak 3295.982 Hz, magnitude 3.76767 (11.521 dB). Grid peak 3295.936 Hz, magnitude 3.74691 (11.473 dB). Relative complex error −28.82 dB through 8 kHz. | [Response](Q19_response.png) · [Peaks](Q19_peaks.csv) · [Minima](Q19_notches.csv) |
| Q20 | At 1 kHz the exact path sum gives 1.20944 ∠159.755°. Both the rounded path sum and steady-state measurement give 1.20148 ∠159.527°. | [Tone](Q20_tone.png) · [Table](Q20_tone.csv) |
| Q21 | Measured output amplitudes at 500, 1500, 2500, 3500 and 4500 Hz are 0.38198, 0.12734, 0.07642, 0.05460 and 0.04248. | [Harmonics](Q21_harmonics.png) · [Input and output](Q21_harmonics.csv) |
| Q22 | Room scale 0.3977664, near-end GD 0.9716011, GA 1.9029862, far-end GA 1.1651166. Training ERL 6.00000 dB. Speech ERL 5.47296 dB. | [Calibration](Q22_calibration.csv) · [Envelopes](Q22_talker_echo.png) · [Listening sweep](Q22_talker_echo.csv) |
| Q23 | Critical gain 0.733598 (−2.69084 dB). The simulated transition falls between −2.691 and −2.441 dB. Measured howl 845.70 Hz. | [Threshold](Q23_threshold.csv) · [Sweep](Q23_sweep.csv) · [Frames](Q23_frames.csv) · [Levels](Q23_howling.png) |

### Q19–Q21 · Predictions

$$H_c(f)=\sum_i a_i e^{-j2\pi f\tau_i},\qquad |1+0.7e^{-j2\pi f\tau}|^2=1.49+1.4\cos(2\pi f\tau).$$

At $\tau=1$ ms, the minimum at $f=(2k+1)500$ Hz is $|1-0.7|=0.3$ (−10.458 dB). The two paths cannot cancel completely.

$$\sum_i a_i e^{j2\pi f(t-\tau_i)}=H_c(f)e^{j2\pi ft}.$$

For the unit 500 Hz square wave, the second path is delayed by half a cycle. Each odd harmonic has amplitude $4/(\pi m)$ at the input and $0.3\cdot4/(\pi m)$ at the output. The finite-grid predictions are in the table.

### Q22 · Listening results

The 20 ms return blends with the voice. At 100 ms a short repeat is discernible. At 300 ms the repetition is clearly separate. On the reviewed speech excerpt, approximate extra loss for an unobtrusive return was 20 dB at 100 ms and 30 dB at 300 ms. These listening judgements depend on playback level and listener.

| Delay | 0 dB | 10 dB | 20 dB | 30 dB | 40 dB |
|---|---|---|---|---|---|
| 20 ms | [Play](Q22_020ms_00dB.wav) | — | — | — | — |
| 100 ms | [Play](Q22_100ms_00dB.wav) | [Play](Q22_100ms_10dB.wav) | [Play](Q22_100ms_20dB.wav) | [Play](Q22_100ms_30dB.wav) | [Play](Q22_100ms_40dB.wav) |
| 300 ms | [Play](Q22_300ms_00dB.wav) | [Play](Q22_300ms_10dB.wav) | [Play](Q22_300ms_20dB.wav) | [Play](Q22_300ms_30dB.wav) | [Play](Q22_300ms_40dB.wav) |

[Direct reference](Q22_direct.wav)

### Q23 · Closed-loop tests

Start playback at low volume. The positive offsets produce loud sustained tones.

| Offset | Result after speech ends | Audio |
|---|---|---|
| −6 dB | Decays to the noise floor | [Play](Q23_minus6dB.wav) |
| −1 dB | Slower decay | [Play](Q23_minus1dB.wav) |
| +1 dB | 8.96 dB/s growth before saturation | [Play](Q23_plus1dB.wav) |
| +3 dB | 26.30 dB/s growth before saturation | [Play](Q23_plus3dB.wav) |

The Q19 room-only maximum is at 3295.98 Hz. After calibration, hold and both filters, the full channel peaks at 846.19 Hz. The phase-matched mode is at 845.69 Hz. [Measured and predicted slopes](Q23_howling.csv) use the unsaturated part of the growing mode. A missing frequency or slope denotes no growing tone.
