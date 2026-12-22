# Digital Echo Canceller for a Hands-Free Sound System

Use MATLAB with Signal Processing Toolbox. Keep the phase folders together.
Place the original stereo recordings `ResearcherA.wav` and `ResearcherB.wav` in
`Phase_0` locally. Both are excluded from Git. From the repository root run
`run('Phase_0/phase0.m')`, then use the analogous command for each phase.
Use a fresh workspace for each run except when passing Phase 0 into Phase 1.
Scripts regenerate figures, tables and audio in their phase directories.
Start playback quietly, especially for Q23 and Q53.

| Questions | Experiment | Evidence |
|---|---|---|
| [Q1–6](Phase_0/README.md) | Voice activity, pitch, bandwidth and interpolation | [Energy](Phase_0/Q5_energy.png) |
| [Q7–16](Phase_1/README.md) | ADC and DAC design | [Trade-offs](Phase_1/Q16_tradeoffs.csv) |
| [Q17–23](Phase_2/README.md) | Room paths, talker echo and feedback | [Calibration](Phase_2/Q22_calibration.csv) |
| [Q24–30](Phase_3/README.md) | Equivalent sampled channel | [Impulse response](Phase_3/Q25_impulse.png) |
| [Q31–37](Phase_4/README.md) | Least-squares identification | [Baseline](Phase_4/Q32_baseline.csv) |
| [Q38–43](Phase_5/README.md) | Cancellation, double talk and microphone movement | [Segments](Phase_5/Q38_segments.csv) |
| [Q44–54](Phase_6/README.md) | Feedback stability and howling protection | [Guard comparison](Phase_6/Q53_results.csv) |

## Signal path

The far-end voice reaches the near-end loudspeaker via the DAC. The microphone
captures the speaker through the room plus local speech and noise. The canceller
uses the actual DAC reference to predict the echo in the ADC output.

```text
                              near-end speech + noise
                                         |
x ---> DAC ---> room ------------------> (+) ---> ADC ---> d ---> (-) ---> e ---> guard ---> r
|                                                                  ^
+------------------------- estimated channel ----------------------+
```

The room response on the 192 kHz grid is hc. The sampled channel h includes
the hold, reconstruction filter, room and anti-aliasing filter at 16 kHz.
The estimated FIR has 1024 taps (64 ms). Room A and Room B are two microphone
positions. Researcher A and Researcher B are the two talkers.

Phase 3 and Phase 6 use the white-input channel norm for the 30 dB noise target.
Phases 4 and 5 calibrate to the finite training record. The respective fine-grid
noise standard deviations are 0.015149 and 0.015107. Compare like experiments
using the same calibration. Solver timing in Q33 varies by computer.
