# K-Protocol (1.1.0) — Independent LVK Benchmark & Pure-Noise Audit (`TARGETED`)

- **Generated (UTC)**: `2026-12-11T05:47:17Z`
- **Predictions Source**: `H:\gw\03_predictions_targeted`
- **Official LVK Records Loaded**: `433` (`431` with PE)
- **Cryptographic Seal Verdict**: **`SEAL_VERIFIED_END_TO_END`**
- **Triage Breakdown**: `{"LOW_SNR": 60, "CLEAN_BBH": 138, "SUSPECT_ARTIFACT": 5, "GLITCH_CONTAMINATED": 2, "LOW_MASS_BNS": 1, "SINGLE_DETECTOR": 2}`
- **Quality Flags**: `{"BOUNDARY_HIT_MC_HIGH": 14, "ALPHA_FAR_FROM_UNITY_GR": 24, "ALPHA_FAR_FROM_UNITY_ZETA": 21, "MC_LOW": 3}`
- **Merger-Time Recovery (`|dt| <= 1.5 s`)**: `null` (`by_construction_targeted_window`) | Median `|dt|` on hits: `28.65 ms`
- **Headline cohort**: `ALL_CLEAN_BBH` (unfiltered; other cohorts are stratified diagnostics)
- **Run-config consistency**: consistent

## 1. Pure-Noise Convergence & Paired Residual Test (descriptive, measured only)

| Cohort | N (% of ALL) | Zeta Floor Converged | Med chi2_red (GR / Zeta) | Sum dChi2 (GR-Zeta) | Wins (Zeta/GR/Tie) | Sign p | Wilcoxon p | Med \|r_res\| (GR / Zeta) | Excluded legacy |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ALL_CLEAN_BBH` | 138 (100.0%) | 135/138 (97.83%) | 1.0284 / 1.029 | -91.249 | 47/91/0 | 0.0002253 | 0.003657 | 0.0436 / 0.0411 | 0 |
| `HOLDOUT_EXCL_SELECTION` | 133 (96.4%) | 130/133 (97.74%) | 1.0279 / 1.0289 | -39.264 | 47/86/0 | 0.0009132 | 0.0138 | 0.0423 / 0.0398 | 0 |
| `TIME_LOCKED_CLEAN` | 124 (89.9%) | 122/124 (98.39%) | 1.0209 / 1.0188 | -102.382 | 39/85/0 | 4.41e-05 | 0.0007277 | 0.0437 / 0.0415 | 0 |
| `STRICT_UNFLAGGED` | 107 (77.5%) | 105/107 (98.13%) | 1.0303 / 1.0298 | -88.164 | 33/74/0 | 9.182e-05 | 0.001008 | 0.0453 / 0.0433 | 0 |
| `IN_BAND_RINGDOWN` | 83 (60.1%) | 82/83 (98.8%) | 1.0378 / 1.0385 | -66.478 | 25/58/0 | 0.0003783 | 0.04335 | 0.0517 / 0.0522 | 0 |

### 1b. Delta-chi2 by window (GR - Zeta; positive favours Zeta)

| Window | N | Sum | Median | Wins (Zeta/GR) | Sign p | Wilcoxon p |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `ringdown` | 138 | -91.249 | -0.6703 | 47/91 | 0.0002253 | 0.003657 |
| `full_imr` | 138 | -90.772 | -0.6844 | 50/88 | 0.00154 | 0.004445 |
| `inspiral` | 138 | -12.410 | -0.0001 | 69/69 | 1 | 0.4563 |

**Interpretation notes (mandatory reading):**
- Paired delta-chi2 sums and the sign/Wilcoxon p-values are DESCRIPTIVE statistics of the paired residuals, not stand-alone physical evidence: the tiers share one inspiral/merger template and differ only in the ringdown continuation, so a systematic offset at the template-ringdown junction can favour one tier irrespective of the true physics, and events observed in the same epoch share noise features (not independent).
- A proper reading requires injection calibration in BOTH directions (GR-injected and zeta-injected signals) to measure the null offset of delta-chi2 before interpreting its sign on real data.
- f220_rel_dev_vs_blind is a band-consistency reference only: the 20 ms ringdown window has a spectral resolution of ~50 Hz, far wider than the 1-3 Hz difference between the tiers' f_220 predictions, so it cannot discriminate between tiers.
- The ringdown template starts at a fixed junction (default +1.5 ms after the template peak) with the tier's own QNM; starting the QNM at the peak is an unvalidated assumption and the offset (--rd-offset-ms) is a sensitivity parameter. Injection tests that use the same continuation as truth are partly circular.
- The paper's reading of a strongly NEGATIVE H1-L1 residual correlation as evidence is not a Gaussian-noise null criterion (null expectation ~0, bound = null_corr_95pct_bound); here only |r| inside that bound counts.
- Section 2B (source-frame, redshift) uses LVK LCDM values as reference; compare Tier C only after the expected cosmology offset is removed, and never score it as an error in 2A.

## 2. Parameter Accuracy vs Official LVK Posteriors — HEADLINE (`ALL_CLEAN_BBH`, N = 138, Matched PE = 138)

### 2A. Cosmology-free observables (fair test for all tiers)

| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass` | Tier A (LIGO Emulator) | 112 | 91.9% | 6.21% | -0.40% | 2.031 | 13.8373 | 0.936 |
| `chirp_mass` | Tier B (Standard GR 27-Fit) | 112 | 91.9% | 6.21% | -0.40% | 2.031 | 13.8373 | 0.936 |
| `chirp_mass` | Tier C (Pure Zeta 0-Fit) | 112 | 91.9% | 6.21% | -0.40% | 2.031 | 13.8373 | 0.936 |
| `final_mass` | Tier A (LIGO Emulator) | 111 | 92.8% | 7.29% | -3.49% | 5.45 | 28.883 | 0.949 |
| `final_mass` | Tier B (Standard GR 27-Fit) | 111 | 92.8% | 7.29% | -3.49% | 5.45 | 28.883 | 0.949 |
| `final_mass` | Tier C (Pure Zeta 0-Fit) | 111 | 92.8% | 7.28% | -3.42% | 5.44 | 28.9833 | 0.949 |
| `final_spin` | Tier A (LIGO Emulator) | 42 | 38.1% | 14.19% | -4.07% | 0.1015 | 0.1758 | -0.060 |
| `final_spin` | Tier B (Standard GR 27-Fit) | 42 | 38.1% | 14.19% | -4.07% | 0.1015 | 0.1758 | -0.060 |
| `final_spin` | Tier C (Pure Zeta 0-Fit) | 42 | 45.2% | 11.64% | -3.17% | 0.081 | 0.1569 | -0.063 |
| `chi_eff` | Tier A (LIGO Emulator) | 112 | 70.5% | n/a | n/a | 0.13 | 0.2472 | 0.133 |
| `chi_eff` | Tier B (Standard GR 27-Fit) | 112 | 70.5% | n/a | n/a | 0.13 | 0.2472 | 0.133 |
| `chi_eff` | Tier C (Pure Zeta 0-Fit) | 112 | 70.5% | n/a | n/a | 0.13 | 0.2472 | 0.133 |
| `luminosity_distance` | Tier A (LIGO Emulator) | 112 | 92.9% | 13.42% | +0.53% | 271.95 | 1049.8051 | 0.876 |
| `luminosity_distance` | Tier B (Standard GR 27-Fit) | 112 | 92.9% | 13.42% | +0.53% | 271.95 | 1049.8051 | 0.876 |
| `luminosity_distance` | Tier C (Pure Zeta 0-Fit) | 112 | 92.9% | 13.73% | +0.72% | 270.25 | 1052.3547 | 0.875 |
| `network_matched_filter_snr` | Tier A (LIGO Emulator) | 138 | 16.7% | 6.72% | -5.30% | 0.72 | 1.2524 | 0.900 |
| `network_matched_filter_snr` | Tier B (Standard GR 27-Fit) | 138 | 16.7% | 6.72% | -5.30% | 0.72 | 1.2524 | 0.900 |
| `network_matched_filter_snr` | Tier C (Pure Zeta 0-Fit) | 138 | 16.7% | 6.72% | -5.30% | 0.72 | 1.2524 | 0.900 |

### 2B. Cosmology-dependent source-frame quantities

LVK source-frame values assume LCDM. For Tier C a bias here is partly EXPECTED (different d_L -> z map). `Expected offset` = median(Tier C / Tier A - 1) on the same events; `Bias after` removes it.

| Parameter | Tier | N | Med Bias (%) | Expected offset (%) | Bias after expected offset (%) | In LVK 90% CI |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass_source` | Tier A (LIGO Emulator) | 111 | -1.37 | - | - | 78.4% |
| `chirp_mass_source` | Tier B (Standard GR 27-Fit) | 111 | -1.37 | - | - | 78.4% |
| `chirp_mass_source` | Tier C (Pure Zeta 0-Fit) | 111 | -2.64 | -1.70 | -0.94 | 79.3% |
| `total_mass_source` | Tier A (LIGO Emulator) | 112 | -1.71 | - | - | 75.9% |
| `total_mass_source` | Tier B (Standard GR 27-Fit) | 112 | -1.71 | - | - | 75.9% |
| `total_mass_source` | Tier C (Pure Zeta 0-Fit) | 112 | -2.84 | -1.71 | -1.13 | 73.2% |
| `final_mass_source` | Tier A (LIGO Emulator) | 111 | -1.48 | - | - | 74.8% |
| `final_mass_source` | Tier B (Standard GR 27-Fit) | 111 | -1.48 | - | - | 74.8% |
| `final_mass_source` | Tier C (Pure Zeta 0-Fit) | 111 | -2.19 | -1.60 | -0.59 | 73.9% |
| `mass_1_source` | Tier A (LIGO Emulator) | 112 | -2.43 | - | - | 82.1% |
| `mass_1_source` | Tier B (Standard GR 27-Fit) | 112 | -2.43 | - | - | 82.1% |
| `mass_1_source` | Tier C (Pure Zeta 0-Fit) | 112 | -3.43 | -1.70 | -1.73 | 79.5% |
| `mass_2_source` | Tier A (LIGO Emulator) | 112 | +2.00 | - | - | 87.5% |
| `mass_2_source` | Tier B (Standard GR 27-Fit) | 112 | +2.00 | - | - | 87.5% |
| `mass_2_source` | Tier C (Pure Zeta 0-Fit) | 112 | +0.45 | -1.71 | +2.16 | 89.3% |
| `redshift` | Tier A (LIGO Emulator) | 111 | -0.65 | - | - | 93.7% |
| `redshift` | Tier B (Standard GR 27-Fit) | 111 | -0.65 | - | - | 93.7% |
| `redshift` | Tier C (Pure Zeta 0-Fit) | 111 | +5.24 | +6.34 | -1.10 | 92.8% |

## 3. Stratified Diagnostic Cohorts (NOT headline; N and share of ALL shown)

| Cohort | Definition | N | % of ALL | Matched PE |
| :--- | :--- | :---: | :---: | :---: |
| `HOLDOUT_EXCL_SELECTION` | ALL_CLEAN_BBH minus the 5 events used to choose PLUNGE_POWER (GW150914, GW170104, GW170823, GW200129_065458, GW200224_222234) | 133 | 96.4% | 133 |
| `TIME_LOCKED_CLEAN` | dt vs LVK known and |dt| <= 1.5 s, no TRIGGER_OFF_REFERENCE / BOUNDARY_HIT_MC_HIGH flag (outcome-conditioned) | 124 | 89.9% | 124 |
| `STRICT_UNFLAGGED` | no quality flag at all | 107 | 77.5% | 107 |
| `IN_BAND_RINGDOWN` | matched official LVK detector-frame chirp_mass >= 18 M_sun (unmatched excluded) | 83 | 60.1% | 83 |

### `HOLDOUT_EXCL_SELECTION` (selected subset: read with its N and % of ALL)

| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass_source` | Tier A (LIGO Emulator) | 106 | 78.3% | 6.99% | -0.91% | 1.7615 | 6.6006 | 0.938 |
| `chirp_mass_source` | Tier B (Standard GR 27-Fit) | 106 | 78.3% | 6.99% | -0.91% | 1.7615 | 6.6006 | 0.938 |
| `chirp_mass_source` | Tier C (Pure Zeta 0-Fit) | 106 | 79.2% | 7.57% | -2.27% | 2.0 | 6.4113 | 0.938 |
| `final_mass_source` | Tier A (LIGO Emulator) | 106 | 74.5% | 7.05% | -0.71% | 3.975 | 13.9971 | 0.938 |
| `final_mass_source` | Tier B (Standard GR 27-Fit) | 106 | 74.5% | 7.05% | -0.71% | 3.975 | 13.9971 | 0.938 |
| `final_mass_source` | Tier C (Pure Zeta 0-Fit) | 106 | 73.6% | 7.04% | -1.77% | 4.155 | 13.4304 | 0.938 |
| `luminosity_distance` | Tier A (LIGO Emulator) | 107 | 93.5% | 15.26% | +0.58% | 277.9 | 1073.2939 | 0.867 |
| `luminosity_distance` | Tier B (Standard GR 27-Fit) | 107 | 93.5% | 15.26% | +0.58% | 277.9 | 1073.2939 | 0.867 |
| `luminosity_distance` | Tier C (Pure Zeta 0-Fit) | 107 | 93.5% | 15.86% | +0.75% | 277.9 | 1075.8946 | 0.867 |

### `TIME_LOCKED_CLEAN` (selected subset: read with its N and % of ALL)

| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass_source` | Tier A (LIGO Emulator) | 107 | 78.5% | 6.54% | -1.40% | 1.567 | 6.0716 | 0.928 |
| `chirp_mass_source` | Tier B (Standard GR 27-Fit) | 107 | 78.5% | 6.54% | -1.40% | 1.567 | 6.0716 | 0.928 |
| `chirp_mass_source` | Tier C (Pure Zeta 0-Fit) | 107 | 78.5% | 7.48% | -2.67% | 1.715 | 5.9263 | 0.928 |
| `final_mass_source` | Tier A (LIGO Emulator) | 107 | 74.8% | 6.61% | -1.69% | 3.8 | 12.9087 | 0.928 |
| `final_mass_source` | Tier B (Standard GR 27-Fit) | 107 | 74.8% | 6.61% | -1.69% | 3.8 | 12.9087 | 0.928 |
| `final_mass_source` | Tier C (Pure Zeta 0-Fit) | 107 | 72.9% | 6.77% | -2.83% | 4.04 | 12.5127 | 0.928 |
| `luminosity_distance` | Tier A (LIGO Emulator) | 108 | 92.6% | 12.52% | +0.22% | 250.25 | 1052.7786 | 0.876 |
| `luminosity_distance` | Tier B (Standard GR 27-Fit) | 108 | 92.6% | 12.52% | +0.22% | 250.25 | 1052.7786 | 0.876 |
| `luminosity_distance` | Tier C (Pure Zeta 0-Fit) | 108 | 92.6% | 12.51% | +0.21% | 250.2 | 1054.9136 | 0.876 |

### `STRICT_UNFLAGGED` (selected subset: read with its N and % of ALL)

| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass_source` | Tier A (LIGO Emulator) | 96 | 79.2% | 6.65% | -1.76% | 1.6035 | 6.2162 | 0.926 |
| `chirp_mass_source` | Tier B (Standard GR 27-Fit) | 96 | 79.2% | 6.65% | -1.76% | 1.6035 | 6.2162 | 0.926 |
| `chirp_mass_source` | Tier C (Pure Zeta 0-Fit) | 96 | 79.2% | 7.52% | -3.23% | 1.835 | 6.0871 | 0.926 |
| `final_mass_source` | Tier A (LIGO Emulator) | 96 | 77.1% | 6.48% | -1.72% | 3.785 | 13.0232 | 0.931 |
| `final_mass_source` | Tier B (Standard GR 27-Fit) | 96 | 77.1% | 6.48% | -1.72% | 3.785 | 13.0232 | 0.931 |
| `final_mass_source` | Tier C (Pure Zeta 0-Fit) | 96 | 74.0% | 6.64% | -3.08% | 3.82 | 12.6522 | 0.931 |
| `luminosity_distance` | Tier A (LIGO Emulator) | 96 | 93.8% | 12.24% | -0.47% | 243.65 | 1067.7734 | 0.889 |
| `luminosity_distance` | Tier B (Standard GR 27-Fit) | 96 | 93.8% | 12.24% | -0.47% | 243.65 | 1067.7734 | 0.889 |
| `luminosity_distance` | Tier C (Pure Zeta 0-Fit) | 96 | 93.8% | 12.08% | -0.77% | 242.4 | 1069.4698 | 0.888 |

### `IN_BAND_RINGDOWN` (selected subset: read with its N and % of ALL)

| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `chirp_mass_source` | Tier A (LIGO Emulator) | 83 | 73.5% | 8.88% | -2.24% | 3.019 | 7.4572 | 0.847 |
| `chirp_mass_source` | Tier B (Standard GR 27-Fit) | 83 | 73.5% | 8.88% | -2.24% | 3.019 | 7.4572 | 0.847 |
| `chirp_mass_source` | Tier C (Pure Zeta 0-Fit) | 83 | 74.7% | 9.96% | -3.67% | 3.01 | 7.2461 | 0.848 |
| `final_mass_source` | Tier A (LIGO Emulator) | 83 | 71.1% | 8.23% | +1.55% | 4.96 | 15.7511 | 0.850 |
| `final_mass_source` | Tier B (Standard GR 27-Fit) | 83 | 71.1% | 8.23% | +1.55% | 4.96 | 15.7511 | 0.850 |
| `final_mass_source` | Tier C (Pure Zeta 0-Fit) | 83 | 72.3% | 9.69% | +0.03% | 5.36 | 15.1085 | 0.850 |
| `luminosity_distance` | Tier A (LIGO Emulator) | 83 | 94.0% | 15.26% | -3.83% | 428.4 | 1173.0344 | 0.813 |
| `luminosity_distance` | Tier B (Standard GR 27-Fit) | 83 | 94.0% | 15.26% | -3.83% | 428.4 | 1173.0344 | 0.813 |
| `luminosity_distance` | Tier C (Pure Zeta 0-Fit) | 83 | 94.0% | 15.86% | -3.83% | 411.0 | 1175.9917 | 0.812 |
