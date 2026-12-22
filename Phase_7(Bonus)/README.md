# Phase 7 | Bonus B1–B9

Run **bonus.m** in MATLAB with Signal Processing Toolbox, both original WAVs in Phase_0 and the Phase 3 channel CSV. It never opens the microphone. The committed tables distinguish measured laptop data from synthetic checks. The raw audio and MAT files remain local. Reproducing the recorded trial requires those files.

## Laptop demonstration

1. Use the built-in Realtek microphone array and speakers with processing off in a quiet room. Use a low playback level. Obtain permission before recording. No real feedback is enabled.
2. From this folder run `demo_bonus` to start two 16-second captures. The first uses one second of silence, three seconds of white noise (peak 0.3), one second of silence and ten seconds of speech plus a one-second recording tail. The second processes the incoming microphone frames. Archive local/ first to avoid overwriting previous measurements.
3. Run `bonus` for offline analysis of the saved captures. Local outputs include far.wav, mic.wav, out.wav and live_out.wav. DirectSound supplies samples in batches, so CPU timing alone does not certify strict real-time scheduling. Device dropout counts are unavailable. The trial used MATLAB audioplayer/audiorecorder at 16 kHz after ASIO rejected both 16 and 48 kHz.

## Laptop measurements

![Measured laptop response](Laptop_B2.png)

[Measured channel](Laptop_B1_B4.csv) and [tap comparison](Laptop_B5.csv).

* B1. The strongest correlation peak arrived at sample 7032. Removing 7000 samples (437.5 ms) leaves 32 samples of safety margin. This includes software latency and cannot be interpreted as acoustic distance.
* B2. The strongest aligned arrival is at 2 ms. The estimated T60 is 199 ms, extrapolated from a 64 ms filter. The measured combined band is approximately 350 Hz to 7.73 kHz.
* B3. Speech ERLE is 15.62 dB versus 37.60 dB in the synthetic test, a 21.98 dB gap. Device latency, noise, path variation and distortion can all contribute. No individual cause is isolated.
* B4. In software only, the measured path predicts critical gain 0.2306 at 868.43 Hz. At +6 dB, the detector triggered at 7.6 s near 866.72 Hz. Final-second levels changed from -0.67 to -44.21 dB with the guard.
* B5. At 256, 1024 and 2048 taps, measured speech ERLE was 10.32, 15.62 and 17.18 dB. Extending the model beyond 64 ms recovered a further 1.56 dB in the real room.

## B1–B5 | Synthetic validation only

![Channel check](Sim_B2.png)

**B1.** Correlate the three-second peak-0.3 noise burst against the capture by zero-padded FFT. Subtract the initial second of silence from the lag and keep a 32-sample (2 ms) lead before the strongest peak. Injecting 1300 samples of buffer latency gave peak 1326, removal 1294 and retained peak 32. The 26-sample difference is the Phase 3 channel peak. A stronger reflection can mask the first arrival. Inspect the early taps before assigning the direct path.

**B2.** Fit 1024 taps on noise alone. Reverse-integrate squared coefficients and normalise by total energy. Extrapolate the −5 to −25 dB slope to 60 dB. The simulation gives 104.3 ms, an extrapolation beyond the 64 ms window. A noise floor or truncated tail can bias this estimate. The contiguous smoothed band within 20 dB of the peak spans DC to 7.47 kHz in simulation. Hardware measures the combined speaker, room and microphone response, so the speaker alone cannot be isolated.

**B3.** Evaluate the held-out ten seconds of far-end speech with the same fitted filter. ERLE is 37.60 dB in this [specific simulated test](Sim_B1_B4.csv). Real results may differ due to clock drift, nonlinear transducers, changing paths, ambient sound and driver processing. Compare using the same speech and timing.

**B4.** Restore the removed delay in the digital loop alongside D = 1600. Interpolate positive-real phase crossings and invert the largest crossing gain. Prediction 847.18 Hz and 0.73474. At +6 dB the Phase 6 detector triggered at 2.9 s near 853.85 Hz. A causal 12 dB send loss reduced the last-second level from −1.37 to −59.84 dB in simulation. Nearby modes can dominate after clipping.

**B5.** [Tap sweep](Sim_B5.csv) with identical data gives 5.89, 37.60 and 37.52 dB at 256, 1024 and 2048 taps. The short filter misses significant reflections. Extra coefficients fit some noise after the response has decayed. Confirm on the real capture. Both alternate lengths are tested. Check with the instructor whether they count as two trials or a single grouped option.

## B6 | Adaptive cancellation

![Tracking](B6_tracking.png)

[Measurements](B6_tracking.csv) use a white reference, additive noise and recorded near-end speech at equal echo power during 2–4 s. NLMS updates each sample with step 0.5 and denominator offset 1e−6. Block LS replaces the estimate after each non-overlapping 2 s window. At the first −20 dB crossing NLMS takes 0.28 s versus 2 s for LS. Double talk drives NLMS to −4.41 dB at 3 s. Skipping the contaminated LS update preserves −44.43 dB versus −14.58 dB at 4 s. This comparison uses known talk times. After the room changes at 4 s NLMS recovers to −20 dB in 0.41 s versus 2 s for LS. Final errors are −34.02 and −40.72 dB respectively. Continuous adaptation trades steady-state variance for tracking speed.

## B7 | Local PA

[LS comparison](B7_PA.csv) uses D = 80 and gain 0.55. The returned speech is correlated with current speech, so the term (X'X)^−1 X's contaminates the estimate. Poor excitation also raises the condition number to 616.5. Open-loop noise gives −50.22 dB misalignment versus +10.83 dB for closed speech. Adding independent probe noise gives −9.91 dB. Updating during a speech pause with microphone noise driving the loop gives −5.12 dB. The latter has low excitation and remains noisy.

## B8 | Two residual paths

Use two independent LS error directions scaled to the respective channel norms. If their relative error levels are mA and mB in dB, the loop product magnitude scales by 10^((mA+mB)/20). For a target margin M require mA+mB ≤ −M−20 log10(max|RA RB|), with unit-relative-error spectra RA and RB. A pure return delay preserves this sufficient bound. At 6 dB margin the combined budget is −6.13 dB or −3.07 dB each under equal allocation. These [bounds](B8_budget.csv) depend on residual spectral shape. An assertion compares the delayed cascade with the single product filter.

## B9 | Streaming

[Offline timing](B9_offline.csv) covers 800 frames of 160 samples. History is carried across frames and checked against full-record filtering. No frame exceeded 10 ms in this run. Timing varies by machine. See the laptop trial below for measured hardware performance.

Source: course project handout, pp. 28–29, and this team's Phase 0–6 functions.

### B9 laptop trial and causal replay

[Measured trial and replay](B9_replay.csv). The original live run used the fixed first-run model and achieved -3.32 dB speech ERLE. The second stream had 6935 samples of bulk delay versus 7000 in training. The updated code estimates latency at 3 s using completed frames, refines coefficients with NLMS during the next second of noise, then freezes them for speech. Causal replay reached 11.55 dB. The cold delay update took 17.50 ms, above the 10 ms budget. The warmed replay peaked at 3.75 ms. A new live test is needed to validate this revision. Timing excludes audio acquisition. The original live output remains separate from replay.
