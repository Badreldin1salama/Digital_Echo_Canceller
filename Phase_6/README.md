# Phase 6 — Closed-Loop Stability, Howling Analysis & Protection

## Files
- `closed_loop.m`: Block-based two-way closed-loop simulation (`D`-sample blocks) supporting linear echo cancellation (`hhat`), cascaded IIR notch guard (`bn, an`), clipping (`±cl`), and mid-call room switching (`h_switch, k_switch`).
- `notch_filter.m`: Second-order IIR notch filter with zeros on the unit circle at `±f0` and poles at `r * exp(±j*w0)`.
- `howl_detect.m`: Frame-based howling detector combining spectral peak-to-median dominance with positive inter-frame RMS growth.
- `phase6.m`: Computes Q45–Q53 metrics and exports CSV result tables.

## Key Verified Results (Q45–Q53)
- **Q45 (Room A Peak & Margin):** Peak `|H_A| = 1.3637` (`+2.69 dB`) at `846.2 Hz`, mean power `-5.98 dB`, critical gain `g_crit = 0.7333` (`-2.69 dB`) (`Q45_roomA_response.csv`).
- **Q46 & Q47 (Closed-Loop Verification & Growth Rate):**
  - Gains below `g_crit` (`-6 dB`, `-1 dB`) decay to the `-47 dB` noise floor; gains above `g_crit` (`+1 dB`, `+3 dB`, `+6 dB`) grow exponentially at `9.16 dB/s`, `26.68 dB/s`, and `52.56 dB/s` before saturation (`Q46_levels_vs_gcrit.png`).
  - Pre-saturation howling frequency measured at `845.7 Hz`, matching Q45 prediction (`846.2 Hz`).
- **Q48 (Canceller Margin vs Training Length):**
  - `M = 2N`: misalignment `-28.8 dB`, `max|E| = 0.0728`, `g_crit = 13.74`, margin gain `+25.5 dB`.
  - `M = 8N`: misalignment `-37.7 dB`, `max|E| = 0.0230`, `g_crit = 43.40`, margin gain `+35.4 dB`.
  - `M = 32N`: misalignment `-45.2 dB`, `max|E| = 0.0074`, `g_crit = 135.02`, margin gain `+45.3 dB` (`Q48_margin_vs_training.png`).
- **Q49 (Room Switch to Room B):** `max|H_B| = 1.3302` vs `max|H_B - H_hat_A| = 2.3180`; keeping a stale Room A canceller after switching to Room B increases residual echo above having no canceller.
- **Q50 & Q51 (Single vs Cascaded Notches):** Because Room A has multiple closely spaced resonant peaks within `1–2 dB` of the global peak, a single notch at `845.7 Hz` cannot stabilize a `+3 dB` excess gain (`-1.5 dB` vs `-1.3 dB`); cascading up to 8 IIR notches (`r = 0.98`) progressively raises maximum stable gain (`Q51_notches.csv`).
- **Q52 & Q53 (Live Automatic Howling Protection):** During a live speech call switching from Room A to Room B at `t = 4.0 s` (`g = 0.65`) with a stale Room A canceller, `howl_detect` triggers at `t = 6.0–6.2 s` (`156.2 Hz`, `101.6 Hz`, `562.5 Hz`) and injects 3 cascaded notches, reducing post-switch level from `-3.9 dB` (unprotected) to `-27.5 dB` (`Q53_auto_protection.png`).
