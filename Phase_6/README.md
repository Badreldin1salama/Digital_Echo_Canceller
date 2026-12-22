# Phase 6 — Closed Loop, Howling and Its Control (Q44–Q54)

Run `phase6.m` from this folder (MATLAB with the Signal Processing Toolbox).
It needs the sibling phase folders and `ResearcherA.wav`, `ResearcherB.wav` in `Phase_0`
(these two files are git-ignored because of their size). The first run builds
`voices_cache.mat` (also git-ignored); it prints every number below and saves every figure.

## Files

| File | Purpose |
|---|---|
| `closed_loop.m` | `[x,d,e,r] = closed_loop(u,s,h,hhat,g,D,bn,an,cl,h_switch,k_switch)`: two-way call in blocks of D samples; keeps the history of x across blocks and across a room change; clipping at ±cl |
| `call_sim.m` | Same loop with a per-block hook (guard update, mute, forced training signal, new canceller); used for Q49 and Q53 |
| `notch_filter.m` | `[b,a] = notch_filter(f0,r,fs)`: zeros at e^{±jω0}, poles at r e^{±jω0}, unit gain at the point farthest from f0 |
| `howl_detect.m` | `[howl,f0,state,m] = howl_detect(frame,state,fs)`: detector for 100 ms frames of e[n] |
| `run_detector.m` | Runs the detector over a signal, frame by frame |
| `voices_full.m` | Both full recordings through the baseline converters (60 s+ of conversation for Q52) |
| `phase6.m` | Q45–Q53: all numbers, figures and audio |

Figures: `Q45_response`, `Q46_levels_vs_gcrit`, `Q47_poles`, `Q48_margin_vs_training`, `Q49_room_change`,
`Q50_notch`, `Q51_notches` (+ `.csv`), `Q52_features` (+ `Q52_detection.csv`), `Q53_reactions`.
Audio (peak 0.3): `Q53_call_none.wav` (call without guard), `Q53_call_retrain.wav` (call with the guard),
and the two other reactions. Q44 (derivation) and Q54 (restoring the canceller without a burst) are in the report.

## Results (baseline of Table 3, D = 1600 samples, fs = 16 kHz)

**Q45 — room A without canceller.** Highest peak of |H| 1.3637 (+2.69 dB) at 846.2 Hz; mean power
−5.98 dB (equals the 6 dB ERL, Parseval). Quick prediction g_crit = 1/max|H| = 0.7333; exact value from the
phase condition 0.7336 (−2.69 dB) at 845.69 Hz; effective loop lag D + group delay = 1779 samples.
Q23 gave 0.7336 and 845.70 Hz.

**Q46 — loop without canceller and guard.** Gains 6 dB and 1 dB below g_crit decay to the noise floor;
+1, +3, +6 dB grow. Howling frequency 845.7 Hz (measured during growth; after saturation the +6 dB case
moves to 156 Hz, a weaker mode that wins once the clipper reduces the main one).

| Excess over g_crit | Measured growth | Predicted, excess · fs/(D+τg) |
|---|---|---|
| +1 dB | 9.04 dB/s | 9.00 dB/s |
| +3 dB | 27.08 dB/s | 26.99 dB/s |
| +6 dB | 52.63 dB/s | 53.97 dB/s |

**Q47 — toy loop** h = [0 0.7 0 −0.5 0.3], D = 8. g_crit = 0.7499 (−2.50 dB) from the poles and from the
frequency response; angle of the critical pole 2.0617 rad = crossing of the phase condition. Maximum pole
radius 0.9514 / 1.0000 / 1.0336 at 0.6 / 1 / 1.4 g_crit, equal to the simulated growth per sample.

**Q48 — what the canceller adds** (misalignment, canceller margin, level of the last second of a 6 s call):

| Training | Misalignment | max abs(H−Ĥ) | g_crit | Margin gain | g=1 | g=10 | 0.8 g_crit | 1.3 g_crit |
|---|---|---|---|---|---|---|---|---|
| none | – | 1.3637 | 0.73 | 0 dB | −1.4 dB | −1.1 dB | – | – |
| M = 2N | −29.0 dB | 0.0856 | 11.69 | 24.0 dB | −36.4 dB | −31.6 dB | −32.0 dB | −10.2 dB |
| M = 8N | −38.4 dB | 0.0175 | 57.07 | 37.8 dB | −36.4 dB | −31.7 dB | −19.8 dB | −8.0 dB |
| M = 32N | −44.9 dB | 0.0091 | 109.32 | 43.5 dB | −36.4 dB | −31.7 dB | −14.4 dB | −6.7 dB |

The margin gain follows −misalignment (the peak-to-average ratios of |H| and of the nearly white error cancel).

**Q49 — stale estimate.** After the room changes to room B, max|H_B| = 1.3302 but max|H_B − Ĥ_A| = 2.3180
(4.8 dB higher). The stale canceller moves g_crit down to 0.431 and creates a new mode at 1303.4 Hz. Simulation
with g = 1 and a change at 4 s: the level rises 10 dB above its earlier maximum at about 5.0 s, howling at 1303.5 Hz.

**Q50 — notch** (f0 = 1 kHz). Measured −3 dB bandwidth 544.7 Hz at r = 0.90 and 102.5 Hz at r = 0.98;
fs(1−r)/π gives 509.3 and 101.9 Hz. Gain at DC 0.9347 and 0.9974, at fs/2 exactly 1. With r = 1.02 the impulse
response grows like r^n (|h[399]| = 97.9).

**Q51 — notches without canceller**, each at the strongest remaining mode (r = 0.98). Maximum stable gain
relative to g_crit for 0…8 notches: 0, 0.38, 0.61, 1.09, 1.70, 2.10, 2.24, 2.28, 2.59 dB (frequencies 846.2, 1303.7,
153.1, 4142.1, 3295.9, 5410.9, 544.4, 1701.4 Hz). Five notches are needed for +2 dB by the criterion
1/max|H·G|; the loop at g_crit + 2 dB is stable with 4 notches (−36.6 dB) and with 5 (−46.3 dB), because
the criterion is sufficient, not necessary.

**Q52 — howling detector** on 100 ms frames of e[n].
- Features: fraction of the frame power within ±8 bins (±31 Hz) of the spectral peak (`frac`, 4096-point FFT,
  parabolic peak interpolation), stability of the peak frequency (< 3 Hz between frames), power growth of the
  peak (> 0.5 dB per frame) or level above −15 dB, and the frame level.
- Rule: tonal path = `frac` > 0.80, frame rms > 1e−3, stable frequency and (growing or loud) for 4 consecutive
  frames; level path = frame level above −10 dB for 2 consecutive frames. The decision stays set until the caller resets it.
- Thresholds from measurements: in calls without howling `frac` reaches 0.97 (low-pitched voiced speech is nearly a tone), so
  `frac` alone is not enough; the loudest tonal frame is −19.9 dB and the loudest frame of any kind −16.0 dB
  (no canceller, g = g_crit − 3 dB) or −24.6 dB (canceller, double talk, g = 1), while howling frames lie above −10 dB.
- False alarms: 0 in 188 s of far-end, near-end, alternating and double-talk calls (the same 188 s run in five
  configurations: no canceller far-end only, near-end only, alternating, with canceller double talk and far-end only).
- Detection: 12 howling onsets (excess 1…8 dB over g_crit, two speech excerpts), 12 detected at an unstable
  loop mode, delay from onset: minimum 0.0 s, median 0.5 s, maximum 4.4 s (slowest at +1 dB, 9 dB/s growth).

**Q53 — 16 s call, g = 1** (training burst with muted send path 0–2 s, far-end speech, near-end talker 6–8 s, room change
at 8 s). ERLE before the change (2.5–6 s): 16.7 dB. The howl is detected 0.6 s after the change in every case.

| Reaction | x at full scale | ERLE back within 3 dB | ERLE after 11 s | Specification |
|---|---|---|---|---|
| none | 5.34 s | never | −7.1 dB | not met |
| notch at detected frequency | 4.72 s | never | −6.6 dB | not met |
| 12 dB loss in the send path | 0.01 s | never | −1.2 dB | not met |
| mute, retrain 1.5 s, resume | 0.00 s | 2.4 s after the change | 17.3 dB | met |

No false alarm before the change in any case. The notch cannot remove the many modes that are unstable 7 dB above g_crit.
The 12 dB loss restores stability but not cancellation (the estimate is still the old one). Retraining 2 s instead of 1.5 s
returns after 2.9 s (also within 3 s, margin 0.1 s). "Back" means: over a window of 0.3 s the far-end power exceeds 10 %
of its value before the change and ERLE is within 3 dB of 16.7 dB.

## Notes
- The loop is simulated with the FIR channel h[n] of Phase 3 (the converters are linear and time-invariant);
  clipping of x and d at ±1.
- Detector thresholds are tied to the level calibration of the simulation (far-end peak 0.9, near-end 0.2); a real device needs them re-measured.
- Q23 and Q46 differ slightly because Q23 runs the full converter chain with quantisers and clips at the ADC.
