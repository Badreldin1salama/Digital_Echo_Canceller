# Phase 6 — Closed Loop, Howling and Its Control (Q44–Q54)

Run `phase6.m` from this folder (MATLAB with the Signal Processing Toolbox).
It needs the sibling phase folders and `ResearcherA.wav`, `ResearcherB.wav` in `Phase_0`
(both are ignored by Git). The full recordings are processed on each run.
The numerical checks use the same converter and room parameters as Q29.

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
`Q50_notch`, `Q51_notches` (+ `.csv`), `Q53_reactions`.
Q53 exports the four send signals at peak 0.3. The tracked `Q53_call_retrain.wav`
is the earlier 1.5 s experiment. Run the script to generate `Q53_call_retrain_2s.wav`
locally for the two-second experiment below.

## Q44 — Closed-loop derivation

Let $C=H-\hat H$ be the residual channel and $G$ the guard. Substituting
$X=U+gz^{-D}GE$ into $E=CX+S+V$ gives

$$L(z)=gz^{-D}G(z)C(z),\qquad E(z)=\frac{C(z)U(z)+S(z)+V(z)}{1-L(z)}.$$

Each return contributes another power of $L$, so even FIR blocks generally
produce an IIR loop. With no saturation or external input, a sustained mode
requires $|L|=1$ and $\arg L=2\pi k$. The first positive-gain crossing is the
reciprocal of the largest $|GC|$ at phase-matched frequencies. For a stable
open loop, $g\max |GC|<1$ is sufficient. At large delay, crossings are dense,
so the inverse peak is a useful approximation.

Differentiating the loop phase gives an effective delay of $D+\tau_g$ samples,
where $\tau_g$ is the group delay of $GC$. Adjacent modes are approximately
$f_s/(D+\tau_g)$ Hz apart. Near threshold the growth before saturation is
$20\log_{10}(g/g_{crit})f_s/(D+\tau_g)$ dB/s for the critical mode.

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
radius 0.9514 / 1.0000 / 1.0336 at 0.6 / 1 / 1.4 g_crit, matching the [simulated factors](Q47_growth.csv) to within 0.00002.

**Q48 — what the canceller adds** (misalignment, canceller margin, level of the last second of a 6 s call):

| Training | Misalignment | max abs(H−Ĥ) | g_crit | Margin gain | g=1 | g=10 | 0.8 g_crit | 1.3 g_crit |
|---|---|---|---|---|---|---|---|---|
| none | – | 1.3637 | 0.73 | 0 dB | −1.4 dB | −1.1 dB | – | – |
| Baseline (31.25N) | -44.7 dB | 0.0079 | 126.09 | 44.7 dB | -36.4 dB | -31.7 dB | -13.1 dB | -9.6 dB |
| M = 2N | −29.0 dB | 0.0856 | 11.69 | 24.0 dB | −36.4 dB | −31.6 dB | −32.0 dB | −10.2 dB |
| M = 8N | −38.4 dB | 0.0175 | 57.07 | 37.8 dB | −36.4 dB | −31.7 dB | −19.8 dB | −8.0 dB |
| M = 32N | −44.9 dB | 0.0091 | 109.32 | 43.5 dB | −36.4 dB | −31.7 dB | −14.4 dB | −6.7 dB |

Q48 uses the conservative inverse-peak bound. Misalignment measures total
error energy, while feedback depends on the highest phase-matched peak.
They tend to track one another when the spectral shapes are comparable.

**Q49 — stale estimate.** After the room changes to room B, max|H_B| = 1.3302 but max|H_B − Ĥ_A| = 2.3180
(4.8 dB higher). The stale canceller moves g_crit down to 0.431 and creates a new mode at 1303.4 Hz. Simulation
with g = 1 and a change at 4 s: the level rises 10 dB above its earlier maximum at about 5.0 s, howling at 1303.5 Hz.

**Q50 — Notch design.** Each conjugate zero pair contributes a quadratic.
Moving the poles to radius $r$ on the same rays gives

$$G(z)=K\frac{1-2\cos(\omega_0)z^{-1}+z^{-2}}{1-2r\cos(\omega_0)z^{-1}+r^2z^{-2}}.$$

Choose $K$ for unit gain at the farther endpoint (DC or Nyquist). Near the
notch, at angular offset $\delta$, the nearby zero and pole give a normalized
power response approximately $\delta^2/((1-r)^2+\delta^2)$ for $r$ near 1.
Half power occurs at offsets $\pm(1-r)$, giving bandwidth $f_s(1-r)/\pi$.
For a 1 kHz notch, measured widths are 544.7 and 102.5 Hz for radii 0.90
and 0.98, against predictions 509.3 and 101.9 Hz. A narrower notch preserves
more adjacent speech but rings longer. At radius 1.02 the impulse grows.

**Q51 — Phase-matched notches.** Recalculate the loop phase with the entire
notch cascade after each addition. The [measured mode table](Q51_notches.csv)
gives 1.71 dB of margin with four notches and 2.10 dB with five. At +2 dB,
four are insufficient despite the low final-second level in the short trial
(−36.6 dB). The fifth puts the loop below threshold (−46.3 dB). A finite
record alone cannot establish stability close to the boundary.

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

| Reaction | x at full scale | ERLE back within 3 dB | Specification |
|---|---|---|---|
| none | 5.34 s | never | not met |
| notch at detected frequency | 4.72 s | never | not met |
| 12 dB loss in the send path | 0.01 s | never | not met |
| mute, retrain 2 s, resume | 0.00156 s | 2.9 s after the change | met |

[Measured results](Q53_results.csv) use a near-full-scale threshold of 0.999.
Only retraining meets all three conditions. The guard detects the change
after 0.6 s, trains for 2 s and confirms recovery over 0.3 s with active
far-end speech. The loss stabilises the loop while leaving the old estimate
in place. The notch strategy can add up to four separated notches. Multiple
unstable modes remain. The recovered ERLE for active frames after 11 s is
17.3 dB. Low far-end activity makes the unweighted final two seconds misleading.

## Q54 — Recovery without a training burst

Keep a temporary safety loss in the send path and train a second filter on
ordinary far-end speech. With the reference history $\mathbf x_n$ and shadow
error $e_b[n]=d[n]-\mathbf w_n^T\mathbf x_n$, use normalised LMS:

$$\mathbf w_{n+1}=\mathbf w_n+\mu\frac{e_b[n]\mathbf x_n}{\epsilon+\|\mathbf x_n\|^2}.$$

Use a small positive regulariser and start with $0<\mu<1$. Pause adaptation
during double talk, silence and clipping. Compare the two residual powers
over several active, far-end-only frames. Crossfade to the shadow estimate
only after sustained improvement, then release the loss gradually while
monitoring feedback. Speech may leave some bands poorly excited, so recovery
time is uncertain. This is a proposed design, not a measured Q53 result.

## Notes
- The loop is simulated with the FIR channel h[n] of Phase 3 (the converters are linear and time-invariant);
  clipping of x and d at ±1.
- Detector thresholds are tied to the level calibration of the simulation (far-end peak 0.9, near-end 0.2); a real device needs them re-measured.
- Q23 and Q46 differ slightly because Q23 runs the full converter chain with quantisers and clips at the ADC.
