# K-Protocol (1.1.0) — Independent LVK Benchmark & Pure-Noise Audit (`BLIND`)

- **Generated (UTC)**: `2026-12-11T05:47:17Z`
- **Predictions Source**: `H:\gw\03_predictions`
- **Official LVK Records Loaded**: `433` (`431` with PE)
- **Cryptographic Seal Verdict**: **`SEAL_VERIFIED_END_TO_END`**
- **Triage Breakdown**: `{"LOW_SNR": 53, "CLEAN_BBH": 140, "SUSPECT_ARTIFACT": 8, "GLITCH_CONTAMINATED": 5, "SINGLE_DETECTOR": 2}`
- **Quality Flags**: `{"TRIGGER_OFF_REFERENCE": 15, "ALPHA_FAR_FROM_UNITY_GR": 27, "BOUNDARY_HIT_MC_HIGH": 19, "ALPHA_FAR_FROM_UNITY_ZETA": 23, "MC_LOW": 2}`
- **Merger-Time Recovery (`|dt| <= 1.5 s`)**: `125 / 140` (`89.29%`) | Median `|dt|` on hits: `27.2 ms`
- **Headline cohort**: `ALL_CLEAN_BBH` (unfiltered; other cohorts are stratified diagnostics)
- **Run-config consistency**: consistent

## 1. Pure-Noise Convergence & Paired Residual Test (descriptive, measured only)

| Cohort | N (% of ALL) | Zeta Floor Converged | Med chi2_red (GR / Zeta) | Sum dChi2 (GR-Zeta) | Wins (Zeta/GR/Tie) | Sign p | Wilcoxon p | Med \|r_res\| (GR / Zeta) | Excluded legacy |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ALL_CLEAN_BBH` | 140 (100.0%) | 140/140 (100.0%) | 1.0385 / 1.0411 | -210.113 | 45/95/0 | 2.878e-05 | 0.0004937 | 0.0429 / 0.0403 | 0 |
| `HOLDOUT_EXCL_SELECTION` | 135 (96.4%) | 135/135 (100.0%) | 1.038 / 1.0385 | -158.128 | 45/90/0 | 0.0001338 | 0.002122 | 0.0416 / 0.0394 | 0 |
| `TIME_LOCKED_CLEAN` | 112 (80.0%) | 112/112 (100.0%) | 1.0291 / 1.0294 | -100.710 | 34/78/0 | 3.911e-05 | 0.001196 | 0.0437 / 0.0415 | 0 |
| `STRICT_UNFLAGGED` | 99 (70.7%) | 99/99 (100.0%) | 1.0378 / 1.0299 | -77.968 | 31/68/0 | 0.0002553 | 0.002779 | 0.0454 / 0.0469 | 0 |
| `IN_BAND_RINGDOWN` | 82 (58.6%) | 82/82 (100.0%) | 1.0379 / 1.0411 | -106.888 | 23/59/0 | 8.715e-05 | 0.01897 | 0.0542 / 0.0524 | 0 |

### 1b. Delta-chi2 by window (GR - Zeta; positive favours Zeta)

| Window | N | Sum | Median | Wins (Zeta/GR) | Sign p | Wilcoxon p |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `ringdown` | 140 | -210.113 | -0.9041 | 45/95 | 2.878e-05 | 0.0004937 |
| `full_imr` | 140 | -283.385 | -0.9087 | 45/95 | 2.878e-05 | 0.0002513 |
| `inspiral` | 140 | -21.328 | -0.0129 | 62/78 | 0.2047 | 0.04629 |

**Interpretation notes (mandatory reading):**
- Paired delta-chi2 sums and the sign/Wilcoxon p-values are DESCRIPTIVE statistics of the paired residuals, not stand-alone physical evidence: the tiers share one inspiral/merger template and differ only in the ringdown continuation, so a systematic offset at the template-ringdown junction can favour one tier irrespective of the true physics, and events observed in the same epoch share noise features (not independent).
- A proper reading requires injection calibration in BOTH directions (GR-injected and zeta-injected signals) to measure the null offset of delta-chi2 before interpreting its sign on real data.
- f220_rel_dev_vs_blind is a band-consistency reference only: the 20 ms ringdown window has a spectral resolution of ~50 Hz, far wider than the 1-3 Hz difference between the tiers' f_220 predictions, so it cannot discriminate between tiers.
- The ringdown template starts at a fixed junction (default +1.5 ms after the template peak) with the tier's own QNM; starting the QNM at the peak is an unvalidated assumption and the offset (--rd-offset-ms) is a sensitivity parameter. Injection tests that use the same continuation as truth are partly circular.
- The paper's reading of a strongly NEGATIVE H1-L1 residual correlation as evidence is not a Gaussian-noise null criterion (null expectation ~0, bound = null_corr_95pct_bound); here only |r| inside that bound counts.
- Section 2B (source-frame, redshift) uses LVK LCDM values as reference; compare Tier C only after the expected cosmology offset is removed, and never score it as an error in 2A.

## 2. Parameter Accuracy vs Official LVK Posteriors — HEADLINE (`ALL_CLEAN_BBH`, N = 140, Matched PE = 140)

### 2A. Cosmology-free observables (fair test for all tiers)

| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass` | Tier A (LIGO Emulator) | 111 | 83.5% | 7.93% | -0.25% | 3.09 | 33.3695 | 0.643 |
| `chirp_mass` | Tier B (Standard GR 27-Fit) | 111 | 83.5% | 7.93% | -0.25% | 3.09 | 33.3695 | 0.643 |
| `chirp_mass` | Tier C (Pure Zeta 0-Fit) | 111 | 83.5% | 7.93% | -0.25% | 3.09 | 33.3695 | 0.643 |
| `final_mass` | Tier A (LIGO Emulator) | 109 | 85.3% | 8.24% | -2.64% | 7.39 | 81.6205 | 0.689 |
| `final_mass` | Tier B (Standard GR 27-Fit) | 109 | 85.3% | 8.24% | -2.64% | 7.39 | 81.6205 | 0.689 |
| `final_mass` | Tier C (Pure Zeta 0-Fit) | 109 | 85.3% | 8.24% | -2.52% | 7.469 | 81.6678 | 0.689 |
| `final_spin` | Tier A (LIGO Emulator) | 40 | 32.5% | 17.73% | -9.50% | 0.1257 | 0.2461 | -0.169 |
| `final_spin` | Tier B (Standard GR 27-Fit) | 40 | 32.5% | 17.73% | -9.50% | 0.1257 | 0.2461 | -0.169 |
| `final_spin` | Tier C (Pure Zeta 0-Fit) | 40 | 40.0% | 14.95% | -7.18% | 0.1033 | 0.2231 | -0.162 |
| `chi_eff` | Tier A (LIGO Emulator) | 110 | 67.3% | n/a | n/a | 0.16 | 0.2982 | 0.080 |
| `chi_eff` | Tier B (Standard GR 27-Fit) | 110 | 67.3% | n/a | n/a | 0.16 | 0.2982 | 0.080 |
| `chi_eff` | Tier C (Pure Zeta 0-Fit) | 110 | 67.3% | n/a | n/a | 0.16 | 0.2982 | 0.080 |
| `luminosity_distance` | Tier A (LIGO Emulator) | 110 | 88.2% | 16.49% | -3.64% | 277.9 | 1104.0828 | 0.851 |
| `luminosity_distance` | Tier B (Standard GR 27-Fit) | 110 | 88.2% | 16.49% | -3.64% | 277.9 | 1104.0828 | 0.851 |
| `luminosity_distance` | Tier C (Pure Zeta 0-Fit) | 110 | 88.2% | 16.39% | -3.49% | 275.75 | 1106.5465 | 0.851 |
| `network_matched_filter_snr` | Tier A (LIGO Emulator) | 140 | 15.0% | 7.01% | -4.94% | 0.74 | 2.0932 | 0.860 |
| `network_matched_filter_snr` | Tier B (Standard GR 27-Fit) | 140 | 15.0% | 7.01% | -4.94% | 0.74 | 2.0932 | 0.860 |
| `network_matched_filter_snr` | Tier C (Pure Zeta 0-Fit) | 140 | 15.0% | 7.01% | -4.94% | 0.74 | 2.0932 | 0.860 |

### 2B. Cosmology-dependent source-frame quantities

LVK source-frame values assume LCDM. For Tier C a bias here is partly EXPECTED (different d_L -> z map). `Expected offset` = median(Tier C / Tier A - 1) on the same events; `Bias after` removes it.

| Parameter | Tier | N | Med Bias (%) | Expected offset (%) | Bias after expected offset (%) | In LVK 90% CI |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass_source` | Tier A (LIGO Emulator) | 109 | -0.89 | - | - | 70.6% |
| `chirp_mass_source` | Tier B (Standard GR 27-Fit) | 109 | -0.89 | - | - | 70.6% |
| `chirp_mass_source` | Tier C (Pure Zeta 0-Fit) | 109 | -2.28 | -1.67 | -0.61 | 71.6% |
| `total_mass_source` | Tier A (LIGO Emulator) | 110 | +0.18 | - | - | 70.0% |
| `total_mass_source` | Tier B (Standard GR 27-Fit) | 110 | +0.18 | - | - | 70.0% |
| `total_mass_source` | Tier C (Pure Zeta 0-Fit) | 110 | -1.34 | -1.69 | +0.35 | 67.3% |
| `final_mass_source` | Tier A (LIGO Emulator) | 109 | +1.07 | - | - | 68.8% |
| `final_mass_source` | Tier B (Standard GR 27-Fit) | 109 | +1.07 | - | - | 68.8% |
| `final_mass_source` | Tier C (Pure Zeta 0-Fit) | 109 | +0.03 | -1.59 | +1.62 | 67.9% |
| `mass_1_source` | Tier A (LIGO Emulator) | 110 | -0.23 | - | - | 74.5% |
| `mass_1_source` | Tier B (Standard GR 27-Fit) | 110 | -0.23 | - | - | 74.5% |
| `mass_1_source` | Tier C (Pure Zeta 0-Fit) | 110 | -1.69 | -1.70 | +0.01 | 71.8% |
| `mass_2_source` | Tier A (LIGO Emulator) | 110 | +2.35 | - | - | 80.0% |
| `mass_2_source` | Tier B (Standard GR 27-Fit) | 110 | +2.35 | - | - | 80.0% |
| `mass_2_source` | Tier C (Pure Zeta 0-Fit) | 110 | +0.63 | -1.69 | +2.32 | 81.8% |
| `redshift` | Tier A (LIGO Emulator) | 109 | -2.84 | - | - | 89.0% |
| `redshift` | Tier B (Standard GR 27-Fit) | 109 | -2.84 | - | - | 89.0% |
| `redshift` | Tier C (Pure Zeta 0-Fit) | 109 | +3.08 | +6.42 | -3.34 | 90.8% |

## 3. Stratified Diagnostic Cohorts (NOT headline; N and share of ALL shown)

| Cohort | Definition | N | % of ALL | Matched PE |
| :--- | :--- | :---: | :---: | :---: |
| `HOLDOUT_EXCL_SELECTION` | ALL_CLEAN_BBH minus the 5 events used to choose PLUNGE_POWER (GW150914, GW170104, GW170823, GW200129_065458, GW200224_222234) | 135 | 96.4% | 135 |
| `TIME_LOCKED_CLEAN` | dt vs LVK known and |dt| <= 1.5 s, no TRIGGER_OFF_REFERENCE / BOUNDARY_HIT_MC_HIGH flag (outcome-conditioned) | 112 | 80.0% | 112 |
| `STRICT_UNFLAGGED` | no quality flag at all | 99 | 70.7% | 99 |
| `IN_BAND_RINGDOWN` | matched official LVK detector-frame chirp_mass >= 18 M_sun (unmatched excluded) | 82 | 58.6% | 82 |

### `HOLDOUT_EXCL_SELECTION` (selected subset: read with its N and % of ALL)

| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass_source` | Tier A (LIGO Emulator) | 104 | 70.2% | 8.57% | -0.63% | 2.344 | 26.911 | 0.636 |
| `chirp_mass_source` | Tier B (Standard GR 27-Fit) | 104 | 70.2% | 8.57% | -0.63% | 2.344 | 26.911 | 0.636 |
| `chirp_mass_source` | Tier C (Pure Zeta 0-Fit) | 104 | 71.2% | 9.52% | -1.46% | 2.415 | 26.5949 | 0.636 |
| `final_mass_source` | Tier A (LIGO Emulator) | 104 | 68.3% | 8.17% | +1.39% | 4.65 | 70.6801 | 0.646 |
| `final_mass_source` | Tier B (Standard GR 27-Fit) | 104 | 68.3% | 8.17% | +1.39% | 4.65 | 70.6801 | 0.646 |
| `final_mass_source` | Tier C (Pure Zeta 0-Fit) | 104 | 67.3% | 9.28% | +0.12% | 5.16 | 69.8921 | 0.645 |
| `luminosity_distance` | Tier A (LIGO Emulator) | 105 | 88.6% | 17.32% | -3.53% | 316.9 | 1129.3294 | 0.843 |
| `luminosity_distance` | Tier B (Standard GR 27-Fit) | 105 | 88.6% | 17.32% | -3.53% | 316.9 | 1129.3294 | 0.843 |
| `luminosity_distance` | Tier C (Pure Zeta 0-Fit) | 105 | 88.6% | 16.97% | -3.42% | 320.1 | 1131.8433 | 0.843 |

### `TIME_LOCKED_CLEAN` (selected subset: read with its N and % of ALL)

| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass_source` | Tier A (LIGO Emulator) | 95 | 77.9% | 6.99% | -1.69% | 1.62 | 5.6498 | 0.917 |
| `chirp_mass_source` | Tier B (Standard GR 27-Fit) | 95 | 77.9% | 6.99% | -1.69% | 1.62 | 5.6498 | 0.917 |
| `chirp_mass_source` | Tier C (Pure Zeta 0-Fit) | 95 | 77.9% | 7.61% | -3.19% | 1.85 | 5.5423 | 0.918 |
| `final_mass_source` | Tier A (LIGO Emulator) | 95 | 74.7% | 6.90% | -1.48% | 3.88 | 11.8349 | 0.917 |
| `final_mass_source` | Tier B (Standard GR 27-Fit) | 95 | 74.7% | 6.90% | -1.48% | 3.88 | 11.8349 | 0.917 |
| `final_mass_source` | Tier C (Pure Zeta 0-Fit) | 95 | 72.6% | 6.96% | -2.68% | 4.21 | 11.5066 | 0.917 |
| `luminosity_distance` | Tier A (LIGO Emulator) | 96 | 91.7% | 12.52% | -0.47% | 260.15 | 1107.2607 | 0.863 |
| `luminosity_distance` | Tier B (Standard GR 27-Fit) | 96 | 91.7% | 12.52% | -0.47% | 260.15 | 1107.2607 | 0.863 |
| `luminosity_distance` | Tier C (Pure Zeta 0-Fit) | 96 | 91.7% | 12.51% | -0.77% | 262.4 | 1109.357 | 0.862 |

### `STRICT_UNFLAGGED` (selected subset: read with its N and % of ALL)

| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass_source` | Tier A (LIGO Emulator) | 88 | 79.5% | 6.99% | -1.76% | 1.66 | 5.6873 | 0.922 |
| `chirp_mass_source` | Tier B (Standard GR 27-Fit) | 88 | 79.5% | 6.99% | -1.76% | 1.66 | 5.6873 | 0.922 |
| `chirp_mass_source` | Tier C (Pure Zeta 0-Fit) | 88 | 79.5% | 7.70% | -3.23% | 1.8805 | 5.5957 | 0.923 |
| `final_mass_source` | Tier A (LIGO Emulator) | 88 | 77.3% | 6.80% | -1.58% | 3.84 | 11.6788 | 0.928 |
| `final_mass_source` | Tier B (Standard GR 27-Fit) | 88 | 77.3% | 6.80% | -1.58% | 3.84 | 11.6788 | 0.928 |
| `final_mass_source` | Tier C (Pure Zeta 0-Fit) | 88 | 73.9% | 6.73% | -2.75% | 4.065 | 11.3824 | 0.928 |
| `luminosity_distance` | Tier A (LIGO Emulator) | 88 | 93.2% | 12.44% | -2.05% | 260.15 | 1109.3451 | 0.878 |
| `luminosity_distance` | Tier B (Standard GR 27-Fit) | 88 | 93.2% | 12.44% | -2.05% | 260.15 | 1109.3451 | 0.878 |
| `luminosity_distance` | Tier C (Pure Zeta 0-Fit) | 88 | 93.2% | 12.22% | -2.18% | 262.4 | 1111.0714 | 0.878 |

### `IN_BAND_RINGDOWN` (selected subset: read with its N and % of ALL)

| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass_source` | Tier A (LIGO Emulator) | 82 | 70.7% | 9.85% | -1.76% | 3.325 | 11.0495 | 0.799 |
| `chirp_mass_source` | Tier B (Standard GR 27-Fit) | 82 | 70.7% | 9.85% | -1.76% | 3.325 | 11.0495 | 0.799 |
| `chirp_mass_source` | Tier C (Pure Zeta 0-Fit) | 82 | 72.0% | 10.18% | -3.05% | 3.3725 | 10.7961 | 0.799 |
| `final_mass_source` | Tier A (LIGO Emulator) | 82 | 69.5% | 8.51% | +2.20% | 5.285 | 25.3248 | 0.809 |
| `final_mass_source` | Tier B (Standard GR 27-Fit) | 82 | 69.5% | 8.51% | +2.20% | 5.285 | 25.3248 | 0.809 |
| `final_mass_source` | Tier C (Pure Zeta 0-Fit) | 82 | 70.7% | 9.77% | +0.37% | 5.43 | 24.6315 | 0.808 |
| `luminosity_distance` | Tier A (LIGO Emulator) | 82 | 91.5% | 16.49% | -6.49% | 435.7 | 1226.7298 | 0.795 |
| `luminosity_distance` | Tier B (Standard GR 27-Fit) | 82 | 91.5% | 16.49% | -6.49% | 435.7 | 1226.7298 | 0.795 |
| `luminosity_distance` | Tier C (Pure Zeta 0-Fit) | 82 | 91.5% | 16.39% | -6.55% | 425.55 | 1229.5487 | 0.795 |
