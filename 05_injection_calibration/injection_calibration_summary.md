# K-Protocol injection calibration

sets simulated: 40 | after coherent-SNR >= 8.0 gate: 16

## Delta-chi2 = RSS_GR - RSS_zeta (positive favours zeta)

| class | n | mean | median | sd | frac>0 |
|---|---|---|---|---|---|
| NEUTRAL (no tier true) | 16 | -2.4858 | -1.8307 | 4.6854 | 0.19 |
| GR true | 16 | -1.2832 | -0.6131 | 4.1019 | 0.19 |
| zeta true | 16 | -1.0547 | -0.5564 | 4.2353 | 0.25 |

- null offset (mean Delta-chi2 with neither tier true): -2.4858
- separation (zeta-true minus GR-true): 0.2286; per-event d' = 0.055
- mean relative f220 difference between closures at the injected parameters: -0.07%
- events needed for 3 sigma, GR vs zeta: 2995.0
- events needed for 3 sigma, GR-true vs null: 105.0; zeta-true vs null: 79.0
- z-score for GR vs zeta separation with N=50/100/200 events: 0.39 / 0.55 / 0.78
- per-event sign correct rate: GR true 0.12, zeta true 0.88 (0.5 = coin flip)

## By coherent SNR

| bin | n | null offset | mean GR-true | mean zeta-true | d' | N(3 sigma) |
|---|---|---|---|---|---|---|
| 8-10 | 6 | -0.999 | -0.293 | -0.241 | 0.08 | 1425.0 |
| 10-13 | 4 | -1.259 | -0.438 | -0.339 | 0.12 | 662.0 |
| 13-20 | 4 | -1.347 | 0.037 | 0.538 | 0.14 | 466.0 |
| 20-inf | 2 | - | - | - | - | - |

## Same statistic, FULL-IMR window ([-140,+30] ms, 1 network amplitude)

- null offset -2.5630; separation 0.2351; d' = 0.055; N(3 sigma) = 2924.0

## Inspiral window (null check; tiers share the inspiral template)

- d' = 0.020; null offset -0.0681

## By coherent SNR, FULL-IMR window

| stratum | n | null offset | mean GR-true | mean zeta-true | d' | N(3 sigma) |
|---|---|---|---|---|---|---|
| 8-10 | 6 | -1.002 | -0.295 | -0.247 | 0.08 | 1539.0 |
| 10-13 | 4 | -1.324 | -0.464 | -0.356 | 0.12 | 611.0 |
| 13-20 | 4 | -1.163 | 0.209 | 0.725 | 0.13 | 509.0 |
| 20-inf | 2 | - | - | - | - | - |

## By spin stratum (ringdown window)

| stratum | n | null offset | mean GR-true | mean zeta-true | d' | N(3 sigma) |
|---|---|---|---|---|---|---|
| low_spin_|chi|<0.2 | 4 | -1.722 | -0.626 | -0.598 | 0.09 | 1082.0 |
| moderate_0.2<=|chi|<0.4 | 5 | -3.515 | -3.223 | -3.186 | 0.01 | 303196.0 |
| high_spin_|chi|>=0.4 | 7 | -2.187 | -0.273 | 0.206 | 0.18 | 287.0 |
| high_asymmetry_or_precessing(eta<0.2|chi_p>=0.25) | 12 | -2.620 | -1.445 | -1.179 | 0.05 | 2986.0 |

## By spin stratum (full IMR)

| stratum | n | null offset | mean GR-true | mean zeta-true | d' | N(3 sigma) |
|---|---|---|---|---|---|---|
| low_spin_|chi|<0.2 | 4 | -1.691 | -0.613 | -0.585 | 0.11 | 759.0 |
| moderate_0.2<=|chi|<0.4 | 5 | -3.811 | -3.229 | -3.191 | 0.01 | 282296.0 |
| high_spin_|chi|>=0.4 | 7 | -2.170 | -0.183 | 0.311 | 0.17 | 312.0 |
| high_asymmetry_or_precessing(eta<0.2|chi_p>=0.25) | 12 | -2.696 | -1.370 | -1.098 | 0.06 | 2961.0 |

## Distance posterior vs injected truth (by prior)

| prior | median p50/true | 90% coverage |
|---|---|---|
| ligo | 0.958 | 0.88 |
| zeta | 0.964 | 0.88 |
| euclid | 1.153 | 0.88 |
| flat | 0.926 | 0.88 |

truth population = rho^-4 in SNR (Euclid-volume in d_L); bias of the LCDM/zeta source-frame priors is therefore approximate at d_L > ~1.5 Gpc

## Can the closures be told apart at all? (f220 bookkeeping)

- median |f220(GR, estimated params)/f220(truth) - 1| = 7.5% (90th pct 27.2%), n=16
- median |f220(zeta)/f220(GR) - 1| at the true parameters = 2.1%
- fraction of events where the closure difference exceeds the parameter-induced f220 error: 0.19

## Recovery

{
  "median_mc_est_over_true": 1.0235181786897496,
  "median_dl_p50_over_true": 0.9581149751630644,
  "median_coh_snr_over_injected": 0.9807072485836021
}

## Caveats

- Truth operator = analysis operator (tier-native template + same continuation): power is a best case and partly circular.
- A QNM that starts at the peak (--rd-offset-ms 0) is an unvalidated assumption; compare offsets 0 / 1.5 / 3 ms.
- 4mode_forward uses ASSUMED 221/330/210 amplitude ratios and phases (identical for both tiers).
- Synthetic stationary Gaussian noise with an analytic PSD; real data have non-Gaussian features.
- Truth family = the engine's own IMR 3.5PN template + parametrised (f220, tau220) ringdown: best-case power.
- Only (f220, tau220) differences between the closures are injected; if they are small the tiers are indistinguishable by construction.
- Trigger/intrinsic estimate is taken from the NEUTRAL dataset and reused for the GR/zeta truth datasets.
