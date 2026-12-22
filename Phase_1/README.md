# Phase 1 — The converters (Q7–Q16)

Run `phase1.m`. Q7 checks the reference cases in the script. Q9 runs Phase 0
if the fine-grid inputs are absent.

| Questions | Result |
|---|---|
| Q7–8 | The gain is undone after signed quantisation. At 8 kHz, 1, 3, 5, 7 and 9 kHz cosines appear as 1, 3, 3, 1 and 1 kHz. [Samples](Q8_aliasing.png) |
| Q9–10 | A 7.2 kHz passband retains at least 99% of each voice. Energy above the chosen edge can still fold into the band. [Aliasing](Q10_aliasing.png) |
| Q11–12 | At 16 kHz the first interfering band starts at 8.8 kHz. The order-5 elliptic filter gives alias-to-signal ratios of −53.75 and −62.68 dB. [Filters](Q11_filters.png) |
| Q13–14 | The hold causes droop and spectral images. Reconstruction reduces the first image by 42.29 dB at 16 kHz. [Images](Q13_images.csv) and [delay](Q14_delay.csv) |
| Q15 | With p = 0, 14 bits first meet the 60 dB requirement for both converters (64.15 and 62.32 dB). Clipping produces an error floor even with more bits. [Resolution](Q15_bits.csv) and [gain](Q15_AGC.csv) |
| Q16 | [Compare all three designs](Q16_tradeoffs.csv). The 8 kHz option loses speech energy. At 24 kHz the filter order falls to 4 but FIR cost rises from 16.384 to 36.864 million multiplies/s for the same 64 ms. |

Use 16 kHz, 7.2 kHz passband, elliptic filters, p = 0 and 14-bit converters.
The 192 kHz simulation grid gives 12 fine samples per converter sample.
