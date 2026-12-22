# Phase 7 | Bonus B1–B9

Run **bonus.m** in MATLAB with Signal Processing Toolbox, both original WAVs in Phase_0 and the Phase 3 channel CSV. It never opens the microphone. Results below use the project recordings and simulated channels. **Hardware measurements remain pending.** No real-room claims are based on the synthetic run.

## Laptop demonstration

1. Use the same built-in duplex sound card for speaker and microphone. Turn off OS and driver processing including echo control, AGC and noise suppression. Start at a low, comfortable speaker level. Use a quiet room with permission to record. Never close a physical feedback loop.
2. In this folder, with Audio Toolbox installed, use `io = audioPlayerRecorder; getAudioDevices(io)` to list devices. Select a supported duplex driver at 16 kHz with 160-sample buffers. On Windows check ASIO support and buffer size beforehand. The first input and output channels must correspond to the built-in microphone and speaker.
3. Run `demo_bonus('exact device name')`. It plays and captures a 16 s open-loop trial, estimates the channel, then runs a second open-loop trial with cancellation in 10 ms frames. Only the known stimulus goes to the speaker. Keep the room and levels fixed. The two runs include processing time between them. Archive local/ before repeating.
4. Run `bonus` again to regenerate the comparison with simulation. Inspect local/Laptop_B2.png and CSVs. Keep local/far.wav, mic.wav and out.wav for submission. The local directory is ignored by Git. If a trial drops samples, fix device settings before repeating. If the first capture succeeded, the second trial can be repeated using `live_bonus('exact device name','live')` after archiving any live.mat.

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

[Offline timing](B9_offline.csv) covers 800 frames of 160 samples. History is carried across frames and checked against full-record filtering. No frame exceeded 10 ms in this run. Timing varies by machine. Live I/O, drop counts and hardware ERLE require the demonstration above.

Source: course project handout, pp. 28–29, and this team's Phase 0–6 functions.
