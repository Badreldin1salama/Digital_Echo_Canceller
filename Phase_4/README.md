# Phase 4 — Channel Estimation (Q31–Q37)

## Files in This Folder

* **Code:** `ls_channel.m`, `phase4.m`
* **Tables (`.csv`):** `Q31_hand_check.csv`, `Q32_baseline.csv`, `Q33_solvers.csv`, `Q34_MN_sweep.csv`, `Q34_ENR_sweep.csv`, `Q35_overfitting.csv`, `Q36_speech.csv`, `Q37_double_talk.csv`
* **Figures (`.png`):** `Q32_baseline.png`, `Q34_scaling.png`, `Q36_speech.png`

---

## Baseline Calibration & Setup

All experiments use the Phase 1–3 baseline configuration (`fs = 16 kHz`, `Fa = 192 kHz`, `OSR = 12`, `N = 1024` taps / `64 ms`, `M = 32000` samples / `2 s`, 14-bit DAC/ADC). Values exported in [`Q32_baseline.csv`](Q32_baseline.csv):

| Parameter | Measured Value |
| :--- | :---: |
| Quantised ERL | `6.000 dB` |
| DAC / ADC / Far-end gains (`GD`, `GA`, `Gfar`) | `0.9716 / 1.9030 / 1.1651` |
| Fine-grid noise std (`sigma_v`) | `0.015107` |
| Training white-noise r.m.s. | `0.250000` |
| Empirical training ENR | `29.99 dB` (target `30.00 dB`) |

---

## Q31 — Hand Calculation & Orthogonality Principle

Data exported in [`Q31_hand_check.csv`](Q31_hand_check.csv). For $x = [2, 1, -1, 2]^T$, $h = [0.5, 0.25]^T$, and $v = [0.1, -0.1, 0.1, -0.1]^T$, the causal convolution matrix $X$ and observations $d$ are:

$$X = \begin{bmatrix} 2 & 0 \\ 1 & 2 \\ -1 & 1 \\ 2 & -1 \end{bmatrix}, \quad d_{\text{clean}} = X h = \begin{bmatrix} 1.00 \\ 1.00 \\ -0.25 \\ 0.75 \end{bmatrix}, \quad d_{\text{noisy}} = d_{\text{clean}} + v = \begin{bmatrix} 1.10 \\ 0.90 \\ -0.15 \\ 0.65 \end{bmatrix}$$

Forming the normal matrix and its inverse ($\det(X^T X) = 60 - 1 = 59$):

$$X^T X = \begin{bmatrix} 10 & -1 \\ -1 & 6 \end{bmatrix}, \qquad (X^T X)^{-1} = \frac{1}{59} \begin{bmatrix} 6 & 1 \\ 1 & 10 \end{bmatrix}$$

* **Noise-free solution:**
  $$X^T d_{\text{clean}} = \begin{bmatrix} 4.75 \\ 1.00 \end{bmatrix} \implies \hat{h}_{\text{clean}} = \frac{1}{59} \begin{bmatrix} 6(4.75) + 1(1.00) \\ 1(4.75) + 10(1.00) \end{bmatrix} = \frac{1}{59} \begin{bmatrix} 29.50 \\ 14.75 \end{bmatrix} = \begin{bmatrix} 0.50 \\ 0.25 \end{bmatrix}$$
* **Noisy solution:**
  $$X^T d_{\text{noisy}} = \begin{bmatrix} 4.55 \\ 1.00 \end{bmatrix} \implies \hat{h}_{\text{noisy}} = \frac{1}{59} \begin{bmatrix} 6(4.55) + 1(1.00) \\ 1(4.55) + 10(1.00) \end{bmatrix} = \frac{1}{59} \begin{bmatrix} 28.30 \\ 14.55 \end{bmatrix} \approx \begin{bmatrix} 0.479661 \\ 0.246610 \end{bmatrix}$$
* **Noisy residual vector by hand:**
  $$\hat{y} = X \hat{h}_{\text{noisy}} = \frac{1}{59} \begin{bmatrix} 56.60 \\ 57.40 \\ -13.75 \\ 42.05 \end{bmatrix}, \qquad e = d_{\text{noisy}} - \hat{y} = \frac{1}{59} \begin{bmatrix} 8.30 \\ -4.30 \\ 4.90 \\ -3.70 \end{bmatrix} \approx \begin{bmatrix} 0.140678 \\ -0.072881 \\ 0.083051 \\ -0.062712 \end{bmatrix}$$

| Case | $X^T d$ | $\hat{h}$ (`ls_channel`) | $\lVert \hat{h}_{\text{hand}} - \hat{h}_{\text{ls}} \rVert_2$ | $\lVert X^T e \rVert_2$ |
| :--- | :---: | :---: | :---: | :---: |
| Noise-free | `[4.7500; 1.0000]` | `[0.500000; 0.250000]` | `7.850e-17` | `8.455e-16` |
| Noisy | `[4.5500; 1.0000]` | `[0.479661; 0.246610]` | `7.850e-17` | `4.228e-16` |

* **Meaning of $X^T e = 0$:** The predicted echo $\hat{y} = X \hat{h}$ is the orthogonal projection of $d$ onto $\operatorname{col}(X)$, so the residual $e = d - \hat{y}$ is orthogonal to—and therefore sample-uncorrelated with—every delayed copy of $x$. This is the finite-sample version of the Wiener–Hopf equations.

---

## Q32 — Baseline Channel Estimation

Data exported in [`Q32_baseline.csv`](Q32_baseline.csv). Estimating the `N = 1024`-tap acoustic echo path from `2 s` (`M = 32000`) of white noise at `29.99 dB` empirical ENR yields:

* **Baseline misalignment:** **`-45.01 dB`**
* **Comparison with Q34 formula:** $-\text{ENR} + 10\log_{10}\!\frac{N}{M-N} = -30.00 + 10\log_{10}\!\frac{1024}{30976} = \mathbf{-44.81\text{ dB}}$, matching the measured `-45.01 dB` within `0.2 dB`.

![Baseline Channel Estimate](Q32_baseline.png)

---

## Q33 — Solver Comparison

Data exported in [`Q33_solvers.csv`](Q33_solvers.csv). For the white-noise Toeplitz regression matrix $X$, $\operatorname{cond}(X^T X) = 2.806$ (very well-conditioned). Run times are the mean of 3 runs.

| Method | Misalignment | Mean Run Time |
| :--- | :---: | :---: |
| `pinv(X) * d` (SVD) | `-45.01 dB` | `3.349 s` |
| Normal equations `(X'X) \ (X'd)` | `-45.01 dB` | `0.298 s` |
| Backslash `X \ d` (QR) | `-45.01 dB` | `1.066 s` |
| Cross-correlation $\hat{p} / \hat{\sigma}_x^2$ | `-14.84 dB` | `0.014 s` |

* **Accuracy and cost order:** All three exact least-squares solvers achieve the identical `-45.01 dB` misalignment. Normal equations, QR backslash, and SVD all scale as $\mathcal{O}(M N^2)$, but normal equations has the smallest constant factor (running `3.6x` faster than QR backslash and `11.2x` faster than SVD `pinv`), while cross-correlation is $\mathcal{O}(M N)$ (`0.014 s`).
* **Cross-correlation degradation quantified:** Replacing $(X^T X)^{-1}$ with $(M \hat{\sigma}_x^2)^{-1} I$ ignores the finite-sample off-diagonal cross-correlations between lags. For white noise, this self-noise has relative variance $N/M$, predicting a misalignment floor of $-10\log_{10}(M/N) = -10\log_{10}(32000/1024) = \mathbf{-14.95\text{ dB}}$, in close agreement with the measured `-14.84 dB`.

---

## Q34 — Misalignment Scaling with $M/N$ and ENR (10-Trial Ensemble)

Data exported in [`Q34_MN_sweep.csv`](Q34_MN_sweep.csv) and [`Q34_ENR_sweep.csv`](Q34_ENR_sweep.csv).

### Derivation of the Misalignment Expressions

1. **Exact expression for a given $X$ (Toeplitz SVD prediction):** For $\hat{h} = (X^T X)^{-1} X^T (Xh + v) = h + (X^T X)^{-1} X^T v$ with white ADC noise of variance $\sigma_v^2$, the expected squared tap error is
   $$\mathbb{E}\!\left[\lVert h - \hat{h} \rVert_2^2\right] = \sigma_v^2 \operatorname{tr}\!\left((X^T X)^{-1}\right) = \sigma_v^2 \sum_{i=1}^{N} \frac{1}{s_i^2}$$
   where $\{s_i\}$ are the singular values of $X$. Since the echo power is $P_y = \sigma_x^2 \lVert h \rVert_2^2$ and $\text{ENR} = P_y / \sigma_v^2$, normalising by $\lVert h \rVert_2^2$ gives the exact per-realisation expression computed in the `Toeplitz SVD Pred.` column:
   $$\text{Misalignment (dB)} = -\text{ENR} + 10\log_{10}\!\left(\sigma_x^2 \sum_{i=1}^{N} \frac{1}{s_i^2}\right)$$
2. **Large-$M$ Wishart approximation:** Treating the rows of $X$ as i.i.d. Gaussian gives $\mathbb{E}[\operatorname{tr}((X^T X)^{-1})] = \frac{N}{\sigma_x^2 (M - N - 1)} \approx \frac{N}{\sigma_x^2 (M - N)}$, yielding
   $$\text{Misalignment (dB)} \approx -\text{ENR} + 10\log_{10}\!\left(\frac{N}{M - N}\right)$$
   This closed-form expression matches the measurements within `~0.6 dB` for $M/N \ge 4$.
3. **Breakdown near $M = N$:** As $M/N \to 1$, $\sum_{i=1}^{N} 1/s_i^2$ is dominated by $\sigma_{\min}^{-2}$. At $M/N = 1.1$, the median smallest singular value of the zero-padded lower-triangular Toeplitz matrix $X$ is `0.00306`, compared to `0.42814` for an i.i.d. Gaussian matrix of the same dimensions. Near $M \approx N$, $X$ is nearly a square lower-triangular convolution matrix, so solving the system is equivalent to deconvolving by a random polynomial—an inherently ill-conditioned operation that the Toeplitz SVD expression captures (`+13.99 dB` predicted vs. `+12.93 dB` measured).

### Sweep over $M/N$ (at `ENR = 30 dB`)

| $M/N$ | Measured Median | Measured Mean | Toeplitz SVD Pred. | Formula $-\text{ENR} + 10\log_{10}\!\frac{N}{M-N}$ |
| :---: | :---: | :---: | :---: | :---: |
| `1.10` | `+12.93 dB` | `+13.44 dB` | `+13.99 dB` | `-19.98 dB` |
| `1.25` | `-15.28 dB` | `-14.78 dB` | `-14.48 dB` | `-23.98 dB` |
| `1.50` | `-23.19 dB` | `-23.25 dB` | `-23.33 dB` | `-26.99 dB` |
| `2.00` | `-28.55 dB` | `-28.53 dB` | `-28.40 dB` | `-30.00 dB` |
| `3.00` | `-32.30 dB` | `-32.33 dB` | `-32.15 dB` | `-33.01 dB` |
| `4.00` | `-34.15 dB` | `-34.24 dB` | `-34.17 dB` | `-34.77 dB` |
| `8.00` | `-38.06 dB` | `-38.04 dB` | `-38.18 dB` | `-38.45 dB` |
| `16.00` | `-41.48 dB` | `-41.44 dB` | `-41.63 dB` | `-41.76 dB` |
| `32.00` | `-44.73 dB` | `-44.74 dB` | `-44.84 dB` | `-44.91 dB` |

### Sweep over ENR (at $M/N = 31.25$, 10-trial median)

| ENR (dB) | Measured (dB) | Theory (dB) | Difference |
| :---: | :---: | :---: | :---: |
| `0` | `-14.73 dB` | `-14.81 dB` | `+0.07 dB` |
| `5` | `-19.75 dB` | `-19.81 dB` | `+0.05 dB` |
| `10` | `-24.84 dB` | `-24.81 dB` | `-0.03 dB` |
| `15` | `-29.72 dB` | `-29.81 dB` | `+0.09 dB` |
| `20` | `-34.71 dB` | `-34.81 dB` | `+0.10 dB` |
| `25` | `-39.83 dB` | `-39.81 dB` | `-0.03 dB` |
| `30` | `-44.80 dB` | `-44.81 dB` | `+0.01 dB` |
| `35` | `-49.73 dB` | `-49.81 dB` | `+0.08 dB` |
| `40` | `-54.64 dB` | `-54.81 dB` | `+0.17 dB` |
| `45` | `-59.62 dB` | `-59.81 dB` | `+0.19 dB` |
| `50` | `-64.70 dB` | `-64.81 dB` | `+0.11 dB` |

Misalignment improves at `1 dB` per `1 dB` of ENR across the full `0–50 dB` sweep, matching theory within `0.19 dB`.

![Misalignment vs M/N and ENR](Q34_scaling.png)

---

## Q35 — Overfitting: Training vs. Test ERLE (10-Trial Average)

Data exported in [`Q35_overfitting.csv`](Q35_overfitting.csv). Asymptotically (under the i.i.d. approximation),

$$\text{ERLE}_{\text{train}} \approx \text{ENR} + 10\log_{10}\!\left(\frac{M}{M - N}\right), \qquad \text{ERLE}_{\text{test}} \approx \text{ENR} - 10\log_{10}\!\left(\frac{M}{M - N}\right)$$

* **Why they diverge:** On the training set, least squares uses its $N$ free parameters to fit $N$ of the $M$ noise degrees of freedom, reducing the in-sample residual noise power by $\frac{M-N}{M}$ and inflating $\text{ERLE}_{\text{train}}$ above the `30 dB` ENR ceiling. On an unseen test set, the resulting tap error injects excess echo power $\sigma_v^2 \frac{N}{M-N}$ on top of the test noise $\sigma_v^2$, multiplying the total residual power by $1 + \frac{N}{M-N} = \frac{M}{M-N}$ and lowering $\text{ERLE}_{\text{test}}$.

| $M/N$ | Training ERLE | Test ERLE | Train–Test Gap | Misalignment | Asymptotic Train / Test |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `1.5` | `34.39 dB` | `22.78 dB` | `11.61 dB` | `-23.66 dB` | `34.77 / 25.23 dB` |
| `32.0` | `30.13 dB` | `29.89 dB` | `0.24 dB` | `-44.85 dB` | `30.14 / 29.86 dB` |

* **Why test ERLE at $M/N = 1.5$ (`22.78 dB`) is `2.45 dB` below the `25.23 dB` asymptotic value:** This is the same small-$M/N$ Toeplitz conditioning penalty seen in Q34—measured misalignment is `-23.66 dB` rather than `-26.99 dB` from the i.i.d. formula, creating `~3.3 dB` more excess echo leakage on the test set. At $M/N = 32$, the train–test gap collapses to `0.24 dB`.

---

## Q36 — Training with 2 s of Speech & Ridge Regularisation

Data exported in [`Q36_speech.csv`](Q36_speech.csv).

* **Condition number comparison:** $\operatorname{cond}(X^T X) = 2.806$ (white noise) vs. **`1.500e+06`** (`2 s` of speech).
* **Test speech reference:** `r.m.s. = 0.0561`, yielding a test speech ENR ceiling of **`18.08 dB`**.

| Regularisation $\lambda / \lambda_{\max}$ | Misalignment | ERLE (new speech) |
| :---: | :---: | :---: |
| `0` (unregularised) | `-16.53 dB` | `17.85 dB` |
| `1e-8` | `-16.55 dB` | `17.85 dB` |
| `1e-6` | `-17.26 dB` | `17.85 dB` |
| `1e-4` | `-14.54 dB` | `17.65 dB` |

* **Why misalignment and ERLE lead to different conclusions:** Test ERLE (`17.85 dB`) already sits right against the speech noise ceiling (`18.08 dB`), so the noise floor masks small channel errors; furthermore, ERLE weights errors by the speech power spectrum $|X(f)|^2$. Misalignment, by contrast, weights all taps and frequencies equally. As `Q36_speech.png` shows, the estimation error $|H(f) - \hat{H}(f)|$ is largest in weakly excited bands—especially above `~7.5 kHz` where the speech PSD collapses. Those bands barely affect speech ERLE but count fully in misalignment.
* **Effect of regularisation:** Mild ridge regularisation ($\lambda = 10^{-6}\lambda_{\max}$) marginally improves misalignment by `0.73 dB` on this `2 s` segment (`-16.53 dB` to `-17.26 dB`) while holding test ERLE at `17.85 dB`. Larger regularisation ($\lambda = 10^{-4}\lambda_{\max}$) shrinks components along weakly excited eigen-directions too aggressively, introducing bias that degrades both misalignment (`-14.54 dB`) and ERLE (`17.65 dB`).

![Speech Training vs Regularisation](Q36_speech.png)

---

## Q37 — Near-End Voice During Training (Double-Talk, 5-Trial Average)

Data exported in [`Q37_double_talk.csv`](Q37_double_talk.csv). When near-end speech `sB` is present during the `2 s` white-noise training burst at equal power to the echo at the ADC ($P_s = P_y$):

* **Formula substitution:** Treating near-end speech plus noise as uncorrelated interference gives
  $$\text{ENR}_{\text{eff}} = 10\log_{10}\!\left(\frac{P_y}{P_s + P_v}\right) \approx -0.004\text{ dB}\;(\approx 0.00\text{ dB}) \implies \text{Misalignment} \approx -(-0.004) + 10\log_{10}\!\left(\frac{1024}{30976}\right) = \mathbf{-14.80\text{ dB}}$$

| Quantity | Value |
| :--- | :---: |
| Effective ENR during double-talk training | `-0.004 dB` ($\approx$ `0.00 dB`) |
| Q34 formula prediction ($-(-0.004) + 10\log_{10}\frac{1024}{30976}$) | `-14.80 dB` |
| Measured misalignment (baseline `GA`, 5-trial) | `-15.58 dB` mean, std `0.79 dB`, range `[-16.35, -14.30] dB` (avg `482` ADC clips) |
| Measured misalignment (no ADC clipping, 5-trial) | `-15.06 dB` mean, std `0.83 dB`, range `[-15.86, -13.71] dB` |

The near-end voice degrades misalignment by `~30 dB` relative to the `-45.01 dB` single-talk baseline, confirming why channel estimation must be frozen during double-talk. The measured means sit `0.3–0.8 dB` better than the `-14.80 dB` formula, and the prediction lies inside the range of both sets of trials. The clipped and unclipped means differ by only `0.52 dB`, less than the trial-to-trial standard deviation (`~0.8 dB`). One possible cause for the slightly lower clipped value is that ADC clipping trims the highest near-end speech peaks (reducing effective interference power), but five trials are too few to separate that effect from trial-to-trial scatter.