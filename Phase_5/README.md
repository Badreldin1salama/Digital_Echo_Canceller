# Phase 5 — Echo Cancellation (Q38–Q43)

## Files in This Folder

* **Code:** `phase5.m`
* **Tables (`.csv`):** `Q38_segments.csv`, `Q39_double_talk.csv`, `Q40_retrain.csv`, `Q41_tail.csv`, `Q42_adc_bits.csv`, `Q43_nonlinear.csv`
* **Figures (`.png`):** `Q38_conversation.png`, `Q39_double_talk.png`, `Q41_tail.png`, `Q42_adc_bits.png`
* **Audio (`.wav`):** `Q38_far_end.wav`, `Q38_microphone.wav`, `Q38_canceller_out.wav`

*(All three WAV files are exported with a single common scale factor so the loudest peak across all three tracks is `0.3`, preserving the true relative loudness of far-end `0.30`, microphone `0.153`, and canceller output `0.216`.)*

---

## Q38 — 18 s Conversation Waveforms & Segment Performance

Data exported in [`Q38_segments.csv`](Q38_segments.csv). The channel estimate $\hat{h}_1$ is computed strictly from the first 2 s white-noise training burst (`0–2 s`, `room_A.txt`) and held fixed across all `18 s`. Metrics skip the first `N = 1024` samples (`64 ms`) after each segment boundary to exclude transients.

* **ERLE vs. $A_{\text{echo}}$:** $A_{\text{echo}}$ compares the noise-free echo $y[n]$ to the residual $y[n] - \hat{y}[n]$, whereas $\text{ERLE}$ compares the full microphone signal $d[n]$ (which also contains noise $v[n]$ and, during double talk, near-end speech $s[n]$ that the canceller cannot remove) to $e[n] = d[n] - \hat{y}[n]$.
* **Plot note:** The discrete-time waveforms in `Q38_conversation.png` are rendered with `plot` (continuous envelope) instead of `stem` because each 18 s track contains `288,000` samples, where individual stems merge into a solid block.

| Segment | ERLE (dB) | $A_{\text{echo}}$ (dB) | ENR (dB) | Note |
| :--- | :---: | :---: | :---: | :--- |
| `0–2 s` Training 1 (A) | `30.13 dB` | `44.98 dB` | `29.99 dB` | Single talk |
| `2–7 s` Far-end (A) | `17.40 dB` | `45.12 dB` | `17.32 dB` | Single talk |
| `7–10 s` Double talk (A) | `5.86 dB` | `45.16 dB` | `19.09 dB` | Double talk (not true ERLE) |
| `10–13 s` Double talk (B) | `-1.00 dB` | `-1.29 dB` | `17.36 dB` | Double talk (not true ERLE) |
| `13–15 s` Training 2 (B) | `-3.33 dB` | `-3.33 dB` | `29.77 dB` | Single talk |
| `15–18 s` Far-end (B) | `-1.19 dB` | `-1.25 dB` | `12.37 dB` | Single talk |

* **Key observations:**
  * While the room remains in `room_A` (`0–10 s`), the true echo attenuation $A_{\text{echo}}$ holds steady near **`45.0–45.2 dB`**, matching the baseline misalignment of `-45.01 dB` from Phase 4.
  * In single-talk segments (`0–2 s` and `2–7 s`), **ERLE is limited by the noise floor (ENR)** and can slightly exceed ENR because $d[n]$ includes both echo and noise:
    $$\text{ERLE} \approx 10\log_{10}\!\left(\frac{P_y + P_v}{P_v}\right) = \text{ENR} + 10\log_{10}\!\left(1 + \frac{1}{\text{ENR}_{\text{lin}}}\right)$$
    For `2–7 s` (`ENR = 17.32 dB`), this predicts **`17.40 dB`**, matching the measured **`17.40 dB`**. For `0–2 s` (`ENR = 29.99 dB`), it predicts `30.00 dB` (measured `30.13 dB`, slightly higher due to in-sample noise fitting).
  * During double talk (`7–10 s`), ERLE drops to `5.86 dB` even though $A_{\text{echo}}$ is still `45.16 dB`. In the microphone signal $d[n]$, the echo (`-28.94 dB`) is actually `4.75 dB` stronger than the near-end voice (`-33.69 dB`); after cancellation, the near-end voice $s[n]$ is intentionally preserved and **dominates $e[n]$**, preventing ERLE from measuring true echo attenuation.
  * When the microphone moves to `room_B` at `t = 10 s`, the stale filter $\hat{h}_1$ no longer matches the room and actually **amplifies** the echo ($A_{\text{echo}} = -3.33\text{ dB}$ during the `13–15 s` burst, and $-1.25\text{ dB}$ during `15–18 s` speech).

![18 s Conversation Waveforms](Q38_conversation.png)

---

## Q39 — Double Talk: Near-End Voice vs. Residual Echo (7–10 s, Room A)

Data exported in [`Q39_double_talk.csv`](Q39_double_talk.csv).

| Quantity | Power / Margin |
| :--- | :---: |
| Near-end voice power $P_s$ | `-33.69 dB` |
| Noise floor power $P_v$ | `-48.03 dB` |
| Residual echo power $P_{y - \hat{y}}$ | `-74.10 dB` |
| Near-end above residual echo ($P_s - P_{y - \hat{y}}$) | **`+40.41 dB`** |
| Residual echo below noise floor ($P_v - P_{y - \hat{y}}$) | **`+26.07 dB`** |

* **Is the near-end voice affected?** The canceller output is
  $$e[n] = \bigl(y[n] - \hat{y}[n]\bigr) + s[n] + v[n]$$
  Because $\hat{h}_1$ is frozen and $\hat{y}[n]$ depends only on the far-end signal $x[n]$, the near-end voice $s[n]$ passes through unchanged. The only additions to $s[n]$ are the `-74.10 dB` residual echo and the microphone noise $v[n]$ already present in $d[n]$. This holds specifically because the estimate is frozen; an adaptive canceller that continued updating during double talk would be disturbed by $s[n]$.
* The near-end speech `s[n]` is **`40.41 dB` above** the residual echo, and the residual echo sits **`26.07 dB` below the noise floor** (note: audibility itself was not tested).

![Double Talk Near-End vs Residual Echo](Q39_double_talk.png)

---

## Q40 — Room Change & Retraining on Second Burst (13–15 s, Room B)

Data exported in [`Q40_retrain.csv`](Q40_retrain.csv). Re-estimating the channel $\hat{h}_2$ from the full `13–15 s` white-noise burst in `room_B` restores cancellation:

| Metric | Value |
| :--- | :---: |
| Stale white-noise identity $10\log_{10}\!\left(\lVert h_B \rVert_2^2 / \lVert h_B - \hat{h}_1 \rVert_2^2\right)$ | `-3.32 dB` |
| `15–18 s` **before** retrain — ERLE / $A_{\text{echo}}$ | `-1.19 dB` / `-1.25 dB` |
| `15–18 s` **after** retrain — ERLE / $A_{\text{echo}}$ | **`12.61 dB`** / **`43.31 dB`** |
| Speech ENR (`15–18 s`) / predicted $\text{ENR} + 10\log_{10}(1 + 1/\text{ENR}_{\text{lin}})$ | `12.37 dB` / **`12.62 dB`** |
| Retrained misalignment on `room_B` | **`-44.74 dB`** |

* **Why attenuation is negative after the room change:** For white-noise input,
  $$A_{\text{echo}} = -10\log_{10}\!\left(\frac{\lVert h_B - \hat{h}_1 \rVert_2^2}{\lVert h_B \rVert_2^2}\right) = -3.32\text{ dB}$$
  which matches the measured `13–15 s` value (`-3.33 dB` in Q38). Attenuation turns negative whenever the stale error vector $h_B - \hat{h}_1$ is larger than $h_B$ itself—which happens when $h_A$ and $h_B$ are less than `50%` correlated. Here, the early paths are the same but shifted by about `0.35 ms` (`5.6` samples), and the late reverberant tail is a different random draw, so the two responses are nearly uncorrelated and the residual power is roughly twice the echo power.
* With **speech** (`15–18 s`), the stale attenuation is less negative (`-1.25 dB`, about `-1.3 dB`) because the speech spectrum is weighted toward low frequencies, where a small delay shift causes a smaller phase error.
* **After retraining** on `13–15 s`, misalignment drops to **`-44.74 dB`**, restoring true echo attenuation on `15–18 s` speech from `-1.25 dB` to **`43.31 dB`** (a `44.57 dB` improvement). The measured ERLE (**`12.61 dB`**) matches the noise-limited prediction $\text{ENR} + 10\log_{10}(1 + 1/\text{ENR}_{\text{lin}}) = \mathbf{12.62\text{ dB}}$.

---

## Q41 — Model Length $N$ vs. Reverberation Tail (4-Room Average, No Noise)

Data exported in [`Q41_tail.csv`](Q41_tail.csv). For a reverberant room with $T_{60} = 300\text{ ms}$, $T_{\max} = 400\text{ ms}$, $K = 5000$ late reflections, and $M = 1.5\text{ s}$ (`24,000` samples) of noise-free training noise:

### Derivation

1. In `make_room`, the late-path energy decays exponentially as $10^{-6u / T_{60}} = e^{-2u / \tau_a}$, where $u = \tau - t_0$ and $\tau_a = T_{60} / (3 \ln 10)$.
2. Neglecting the finite cutoff $T_{\max}$ for large $N$, the unmodelled paths beyond $N$ taps ($T_N = N / f_s$) carry total energy
   $$E_{\text{tail}}(N) = c \int_{T_N - t_0}^{\infty} e^{-2u / \tau_a}\,du = c \frac{\tau_a}{2} \exp\!\left(-\frac{2(N/f_s - t_0)}{\tau_a}\right)$$
   where $c = K \cdot 0.18^2 / W_{\text{late}}$ is the late-reflection energy density.
3. Taking the ratio to total room energy $E_{\text{tot}} = E_{\text{early}} + E_{\text{late}}$ (where the early paths contribute `21.5%` of $E_{\text{tot}}$) gives the asymptotic curve with **no data fit**:
   $$\text{ERLE}(N) = 10\log_{10}\!\left(\frac{E_{\text{tot}}}{E_{\text{tail}}(N)}\right) = \frac{60N}{f_s T_{60}} + 10\log_{10}\!\left(\frac{E_{\text{tot}}}{c\,\tau_a/2}\right) - \frac{60 t_0}{T_{60}} = \frac{60N}{f_s T_{60}} - 1.24\text{ dB}$$
4. Including the upper limit $T_{\max} = 400\text{ ms}$ in the integral and subtracting the finite-$M$ penalty $10\log_{10}(M / (M - N))$ produces the **Analytical Exact** column below.

| $N$ (taps) | Measured ERLE (dB) | $60N / (f_s T_{60})$ (dB) | Derived Offset Model (dB) | Analytical Exact (dB) | Meas − Slope (dB) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `128` | `1.05` | `1.60` | `0.36` | `1.03` | `-0.55` |
| `256` | `1.78` | `3.20` | `1.96` | `1.91` | `-1.42` |
| `384` | `3.24` | `4.80` | `3.56` | `3.49` | `-1.56` |
| `512` | `4.79` | `6.40` | `5.16` | `5.07` | `-1.61` |
| `768` | `8.13` | `9.60` | `8.36` | `8.22` | `-1.47` |
| `1024` | `11.03` | `12.80` | `11.56` | `11.37` | `-1.77` |
| `1536` | `17.24` | `19.20` | `17.96` | `17.67` | `-1.96` |
| `2048` | `23.48` | `25.60` | `24.36` | `23.97` | `-2.12` |

Measured ERLE grows linearly with $N$ at the theoretical slope $60 / (f_s T_{60})$ (`1.60 dB` per `128` taps). Between `N = 256` and `N = 2048`, `Meas − Slope` widens by `0.70 dB` (`-1.42` to `-2.12 dB`): the finite-$M$ penalty accounts for **`0.34 dB`** of that widening (`0.05 dB` at `N = 256` vs. `0.39 dB` at `N = 2048`), and the remaining `~0.4 dB` is room-to-room spread across the 4-room draw. Measured values sit `0.09–0.49 dB` below the analytical exact curve for `N = 256–2048` (and `+0.03 dB` above at `N = 128`).

![ERLE vs Model Length N](Q41_tail.png)

---

## Q42 — Effect of ADC Resolution $B_A$ (4 to 16 bits)

Data exported in [`Q42_adc_bits.csv`](Q42_adc_bits.csv).

* **Why ERLE rises at `6 dB/bit`:** For a uniform quantiser with step size $q = 2 / 2^{B_A}$, the quantisation noise power is $q^2 / 12 \propto 2^{-2 B_A}$. Each added bit therefore lowers quantisation noise by $10\log_{10}(4) = \mathbf{6.0206\text{ dB/bit}}$.
* **Quantisation-only ENR formula:** From the calibrated echo power $P_y$ and ADC gain $G_A$,
  $$\text{ENR}_q = 10\log_{10}\!\left(\frac{P_y}{q^2 / (12 G_A^2)}\right) = 6.0206\,B_A - 7.68\text{ dB}$$
  * It meets the `30 dB` microphone noise floor at **`B_A = 6.26 bits`**.
  * At the Phase 1 choice of **`14 bits`**, $\text{ENR}_q = \mathbf{76.61\text{ dB}}$, which is **`46.61 dB` above** the `30 dB` microphone noise floor.
  * Lowering the gain to `0.9 * GA` shifts $\text{ENR}_q$ down by $20\log_{10}(0.9) = -0.92\text{ dB}$, giving **`75.69 dB`** at `14` bits (**`75.55 dB`** after subtracting the `0.14 dB` finite-$M$ penalty for $M = 32{,}000$, $N = 1024$).

| $B_A$ (bits) | ERLE (noisy, 30 dB ENR) | Step (dB) | No-noise (`GA`) | Clips (`GA`) | No-noise (`0.9 GA`) | Clips (`0.9 GA`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `4` | `16.13 dB` | — | `16.29 dB` | `2` | `15.46 dB` | `1` |
| `5` | `21.59 dB` | `+5.46 dB` | `22.29 dB` | `2` | `21.35 dB` | `1` |
| `6` | `26.04 dB` | `+4.46 dB` | `28.26 dB` | `2` | `27.41 dB` | `1` |
| `7` | `28.53 dB` | `+2.48 dB` | `34.29 dB` | `2` | `33.35 dB` | `1` |
| `8` | `29.49 dB` | `+0.96 dB` | `40.25 dB` | `2` | `39.36 dB` | `1` |
| `9` | `29.78 dB` | `+0.29 dB` | `46.14 dB` | `2` | `45.38 dB` | `1` |
| `10` | `29.85 dB` | `+0.07 dB` | `51.55 dB` | `2` | `51.45 dB` | `1` |
| `11` | `29.82 dB` | `-0.03 dB` | `55.82 dB` | `2` | `57.40 dB` | `1` |
| `12` | `29.80 dB` | `-0.02 dB` | `58.12 dB` | `2` | `63.18 dB` | `1` |
| `13` | `29.82 dB` | `+0.02 dB` | `58.96 dB` | `2` | `68.47 dB` | `1` |
| `14` | **`29.83 dB`** | `+0.01 dB` | **`59.20 dB`** | `2` | **`72.30 dB`** | `1` |
| `15` | `29.91 dB` | `+0.08 dB` | `59.27 dB` | `2` | `74.32 dB` | `1` |
| `16` | `29.86 dB` | `-0.05 dB` | `59.29 dB` | `2` | `74.97 dB` | `1` |

* **Cause of the high-bit plateaus:** Neither the 14-bit DAC nor the tail beyond `1024` taps limits these curves (the canceller uses the quantised reference $x_q[n]$, so DAC quantisation cancels, and the room tail beyond `1024` taps is around `-120 dB`). Instead, the new white-noise draw contains peaks above the `p = 0` calibration peak, causing **ADC clipping**:
  * At **baseline `GA`**, **`2` samples clip**, capping the noise-free curve at **`59.20 dB`** (`14` bits) and **`59.29 dB`** (`16` bits).
  * Lowering the gain to **`0.9 * GA`** eliminates one clip, raising ERLE by **`+13.10 dB`** at `14` bits (`72.30 dB`) and **`+15.68 dB`** at `16` bits (`74.97 dB`), with a clean **`6.00 dB/bit`** slope across `4–10` bits. Because **`1` sample still clips** even at `0.9 * GA`, it bends over starting at `12` bits toward a **`~75.21 dB` clipping floor** (matching `BA = 10–16` within `0.07 dB`, `3.25 dB` below the unclipped `75.55 dB` prediction at `14` bits).
* With **`30 dB` microphone noise**, ERLE is quantisation-limited below `7` bits (`16.13 dB` at `4` bits, `26.04 dB` at `6` bits), transitions through `7–8` bits (`28.53` to `29.49 dB`), and sits at the `30 dB` ENR ceiling by `9` bits (`29.78–29.91 dB`, mean `29.83 dB`).
* **Label note (`Q42_adc_bits.png` & `phase5.m`):** The purple-curve legend in `Q42_adc_bits.png` reads `"Noise-free (0.9 G_A, no clip)"` (and `phase5.m` lines 380 and 435 state `no ADC clipping` / `no clip`), which is stale—as recorded in `Q42_adc_bits.csv`, `0.9 * GA` still clips **`1` sample** (training peak `1.0360`, bending the curve over to `74.97 dB` at `16` bits).

![ERLE vs ADC Resolution](Q42_adc_bits.png)

---

## Q43 — Nonlinear Loudspeaker Distortion

Data exported in [`Q43_nonlinear.csv`](Q43_nonlinear.csv). The loudspeaker is modelled by the saturating memoryless nonlinearity $g(u) = \tanh(\beta u) / \beta$ for $\beta \in \{0, 1, 3\}$ at full drive (`1.0`) and low drive (`0.1`).

* **Bussgang Gaussian SDR at full level (`1.0`):** **`30.51 dB`** ($\beta = 1$) and **`15.75 dB`** ($\beta = 3$).

| $\beta$ | Signal Level | ERLE (fixed noise $\sigma_v$) | ERLE (constant `30 dB` ENR) |
| :---: | :---: | :---: | :---: |
| `0` (linear) | `1.0` | `29.87 dB` | `29.82 dB` |
| `1` | `1.0` | `27.30 dB` | `27.31 dB` |
| `3` | `1.0` | **`16.69 dB`** | **`16.69 dB`** |
| `0` (linear) | `0.1` | `10.32 dB` | `29.91 dB` |
| `1` | `0.1` | `10.30 dB` | `29.83 dB` |
| `3` | `0.1` | `10.29 dB` | `29.70 dB` |

* **Key observations:**
  * **Full level (`1.0`):** The two ERLE columns are essentially identical here because the noise scale factor is `1` at full level (`sv_enr = 1.0 * sigma_v`). The tiny differences come from separate `randn` noise draws (`0.05 dB` at $\beta = 0$: `29.87` vs. `29.82 dB`; `0.01 dB` at $\beta = 1$: `27.30` vs. `27.31 dB`; `0.00 dB` at $\beta = 3$: `16.69` vs. `16.69 dB`).
    * For **$\beta = 1$**, combining the `30.51 dB` Bussgang SDR with the `30.00 dB` microphone noise gives $-10\log_{10}(10^{-30.51/10} + 10^{-30/10}) = \mathbf{27.24\text{ dB}}$, matching the measured **`27.30 dB`**.
    * For **$\beta = 3$**, the measured ERLE (**`16.69 dB`**) is **`0.94 dB` higher** than the `15.75 dB` wideband SDR because part of the nonlinear harmonic distortion falls above `8 kHz` and is removed by the ADC anti-aliasing filter.
  * **Low level (`0.1`):** Because the cubic term of $\tanh(\beta u)/\beta \approx u - \frac{1}{3}\beta^2 u^3$ scales as amplitude cubed, lowering the signal level by a factor of `10` (`20 dB`) improves the distortion-to-signal ratio by **`40 dB`**. With **fixed noise**, ENR drops by `20 dB` (`30` $\to$ `10 dB`) and all three $\beta$ values collapse to the noise floor (`10.29–10.32 dB`). With **constant `30 dB` ENR**, ERLE stays near `30 dB` even at $\beta = 3$ (`29.70 dB`, only `0.21 dB` below linear `29.91 dB`).