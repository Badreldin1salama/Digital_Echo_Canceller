# Phase 6 — Closed-Loop Stability, Howling Analysis & Protection

## Files
- `closed_loop.m`: Block-based two-way closed-loop simulation (`D`-sample blocks) supporting linear echo cancellation (`hhat`), IIR notch guard (`bn, an`), clipping (`±cl`), and optional mid-call room switching (`h_switch, k_switch`).
- `notch_filter.m`: Second-order IIR notch filter with zeros on the unit circle at `±f0` and poles at `r * exp(±j*w0)`.
- `howl_detect.m`: Frame-based howling detector combining spectral peak-to-median dominance with positive inter-frame RMS growth.
- `phase6.m`: Computes Q45–Q52 metrics and exports CSV result tables.

## Key Verified Results
- **Q45 (Room A Peak & Margin):** Peak `|H_A| = 1.3637` (`+2.69 dB`) at `846.2 Hz`, mean power `-5.98 dB`, critical gain `g_crit = 0.7333` (`-2.69 dB`).
- **Q48 (With Linear Canceller):** Misalignment `-44.74 dB`, `max|H_A - H_hat_A| = 0.0079`, `g_crit_can = 126.09`, stability margin gain `+44.71 dB`.
- **Q49 (Room Switch to Room B):** `max|H_B| = 1.3302` vs `max|H_B - H_hat_A| = 2.3180`; in closed-loop simulation (`g = 0.5`), residual error RMS degrades from `-59.7 dB` (no canceller) to `-44.7 dB` (stale Room A canceller) after switching to Room B.
- **Q51 (Sequential Notches):** Cascading up to 8 IIR notches (`r = 0.98`) progressively raises maximum stable loop gain (`Q51_notches.csv`).
- **Q52 (Howling Detection):** Correctly stays `false` on steady tones and triggers `true` once tonal growth exceeds the inter-frame RMS growth threshold.
