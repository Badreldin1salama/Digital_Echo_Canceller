# Phase 3 · Equivalent channel

Run `phase3` in MATLAB with the sibling Phase_1 and Phase_2 directories. The script uses both supplied room files, the Table 3 baseline and no speech recordings.

### Q24 · Equivalent discrete-time model

For a fixed room, linear time-invariant filters, a fixed hold, zero initial state and a shared DAC/ADC clock, let $p=\Pi_{T_s}*g_{\rm rec}$ and $h_{\rm tot}=p*h_c*g_{\rm aa}$. Let $x[k]$ denote the actual DAC reference after quantisation. For a linear impulse test, bypass both quantisers, speech and noise.

$$x_c(t)=\sum_k x[k]p(t-kT_s)$$

$$d[n]=\left.\sum_k x[k]h_{\rm tot}(t-kT_s)\right|_{t=nT_s}+s[n]+v[n]
=\sum_\ell h[\ell]x[n-\ell]+s[n]+v[n],\qquad h[\ell]=h_{\rm tot}(\ell T_s).$$

The near-end voice and microphone noise pass through the AA filter and sampler. The ADC quantisation residual is included in $v[n]$. The finite tap vector truncates the decaying IIR tail.

### Q25–Q30 · Measurements

| Question | Result | Files |
|---|---|---|
| Q25 | Strongest tap 0.219222 at n = 26 (MATLAB index 27), 1.625 ms. Hold and filter delay move it 0.1673 ms beyond the direct path. | [Impulse response](Q25_impulse.png) · [Peak](Q25_peak.csv) · [Channels A and B](Q25_channel.csv) |
| Q26 | Relative errors with a separately measured 2048-tap model are −284.82 dB with AA and −286.41 dB without AA. At 1024 taps the errors are −120.03 and −140.01 dB. | [Equivalence](Q26_equivalence.csv) |
| Q27 | Full-band relative complex error −25.44 dB for the continuous-time product, −58.24 dB for the grid baseband term and −274.06 dB with all grid images. Delay rounding and finite-grid hold timing affect phase. Aliased images matter most near Nyquist. | [Response](Q27_response.png) · [Errors](Q27_errors.csv) |
| Q28 | The ideal comb has radius 0.97795 and angles $(2k+1)\pi/16$. Filtering and 40-tap truncation shift the measured zeros. The causal FIR is absolutely summable even when a zero lies outside the unit circle. | [Zeros](Q28_zeros.png) · [All roots](Q28_zeros.csv) · [Notches](Q28_notches.csv) |
| Q29 | Norm-based ERL 5.97592 dB, measured training ERL 6.00001 dB. Gain check 0 maximum change, explicit gain round trip −284.70 dB. Fine-grid noise standard deviation 0.0151489 gives 29.9467 dB ENR. | [Levels](Q29_levels.csv) · [Training data](Q29_training.csv) |
| Q30 | Relative errors versus 768 kHz are −9.85, −15.08, −25.00 and −30.62 dB at 64, 96, 192 and 384 kHz. OSR 12 improves on OSR 6 by 9.92 dB. Doubling the baseline grid costs twice the samples for another 5.62 dB. | [Convergence](Q30_convergence.png) · [Table](Q30_convergence.csv) |

### Q29 · Calibration and Phase 4 inputs

For white excitation, $P_y=P_x\sum_k |h[k]|^2$. Thus each room **individually** calibrated to 6 dB ERL has $\lVert h\rVert_2=10^{-6/20}$ in expectation. The 32000-sample calibration gives a small finite-record offset. The microphone noise setting is $\sigma_v=0.25\lVert h\rVert_2\,10^{-30/20}/\lVert g_{\rm aa}\rVert_2$. The second room uses the same physical scale as A to model a microphone move.

Use `xqTrain` as the actual DAC reference, `dTrain` as the noisy ADC signal and `h(1:P.N)` as the 1024-tap baseline. The full 2048-sample responses, gains, converter settings and noise level remain available after running the script.
