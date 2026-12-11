# K-Protocol (v1.1.0): Zero-Fit Analytic BBH Remnant & Ringdown Closure Audit Across 208 GWOSC Events

This archive contains the cryptographically sealed analysis engine, auxiliary verification scripts, SHA-256 manifests, and complete empirical audit outputs for the K-Protocol (`v1.1.0`) evaluation across `208` public GWOSC event directories (`611` HDF5 strain files on disk; `447` active multi-detector files read and verified by the engine) cross-checked against `433` official LVK catalog records (`431` with parameter estimation).

- **Permanent Concept DOI:** [10.5281/zenodo.25082806](https://doi.org/10.5281/zenodo.25082806)
- **Version v1 DOI:** [10.5281/zenodo.25082807](https://doi.org/10.5281/zenodo.25082807)

## 1. Cryptographic Seal & Integrity Scope
- **Sealed Engine (`2_run_engine.py`) SHA-256:** `b6ea900583b604b357d660ca62bce9737643d64cea5207fda3182e6e3e6276a1`
- **Seal Verdict:** `SEAL_VERIFIED_END_TO_END` (zero configuration mismatch between `BLIND` and `TARGETED` runs).
- **Zero Access to Official LVK Posteriors:** `2_run_engine.py` operates 100% offline with zero filesystem access to `02_ligo_official/`. In `TARGETED` mode, the `±1.25 s` search window is centered strictly on the public trigger time resolved by `resolve_reference_gps` from the raw HDF5 `EventGPS` header, `01_raw_strain_manifest.json`, or the event-folder timestamp.
- **Scope of Seal:** Internal fail-closed SHA-256 sealing (`SHA256SUMS.txt` and per-prediction hash verification) applies strictly to `2_run_engine.py`. Auxiliary scripts (`1_downloader.py`, `3_compare_ligo.py`, `4_injection_calibration.py`, `5_continuous_sky_triangulation.py`, `6_diag_chi_profile.py`, `7_null_template_baseline.py`) never modify engine outputs and are tracked via Zenodo deposit checksums.
- **Raw Strain Manifest:** `01_raw_strain_manifest.json` records SHA-256 hashes, file sizes, detectors, and reference GPS times for the GWOSC `.hdf5` strain files (`447` active files verified by `2_run_engine.py`, `0` mismatches, `0` unlisted). Raw `.hdf5` files are omitted to keep the deposit compact and are fetched automatically by `1_downloader.py`.

## 2. Archive Contents
- `1_downloader.py` — Parallel GWOSC API v2 acquisition utility (32 s / 4096 Hz HDF5 strain cutouts + official LVK JSON records) and `01_raw_strain_manifest.json` synchronizer.
- `2_run_engine.py` — Cryptographically sealed offline 4-detector (`H1, L1, V1, K1`) inversion and three-window residual audit core (`v1.1.0`, `PLUNGE_POWER = 2.0`).
- `3_compare_ligo.py` — Offline benchmark auditor comparing `03_predictions*` against `02_ligo_official/` across cosmology-free (Section 2A) and cosmology-dependent (Section 2B) observables.
- `4_injection_calibration.py` — Two-way synthetic injection calibration (`NEUTRAL`, `GR-true`, `Zeta-true`) for 0-DOF ringdown $\Delta\chi^2$ discriminability and junction null-offset measurement.
- `5_continuous_sky_triangulation.py` — Standalone continuous carrier-phase J2000 sky triangulation and blind glitch-gating verifier (`GW170817` and `GW190814`).
- `6_diag_chi_profile.py` — Read-only diagnostic profiler for $(\eta, \chi_{\mathrm{eff}}, \mathcal{M}_c)$ likelihood surfaces and discrete `PLUNGE_POWER` sweeps.
- `7_null_template_baseline.py` — Read-only supplementary baseline: evaluates no-template (`red_null`) and junction-truncated (`red_nocont`) reduced $\chi^2$ across all windows by instrumenting the unmodified engine in memory (`max |repro diff| = 4.94e-5`).
- `_plunge_sweep.txt` — Likelihood and parameter-stability sweep log supporting `PLUNGE_POWER = 2.0`.
- `SHA256SUMS.txt` & `01_raw_strain_manifest.json` — Engine cryptographic seal and raw strain SHA-256 manifest.
- `03_predictions/` & `03_predictions_targeted/` — Per-event JSON predictions, aggregate CSVs, and triage logs (`BLIND` and `TARGETED`).
- `04_audit_reports/` — Audit summaries (`AUDIT_REPORT_*.md`, `audit_summary_*.json`), parameter scorecards, and event-by-event comparison CSVs.
- `05_injection_calibration/` — Synthetic injection records (`injection_sets.jsonl`) and power calibration summaries.
- `06_sky_triangulation/` — Continuous J2000 sky-triangulation benchmark outputs (`CSV` and `JSON`).
- `07_null_baseline/` — Per-event and summary no-template / truncated-ringdown baseline tables (`138` `TARGETED` `CLEAN_BBH` events).

## 3. Model Selection & Out-of-Sample Holdout Discipline
- `PLUNGE_POWER = 2.0` was selected from `{5/3, 2, 8/3, 3}` on 5 high-SNR events (`GW150914`, `GW170104`, `GW170823`, `GW200129_065458`, `GW200224_222234`) using total delay-consistent network likelihood ($\Sigma\rho^2 = 1793.89$ vs. $1785.34, 1729.16, 1649.91$) and parameter stability across events. Because `_plunge_sweep.txt` notes qualitative proximity to physical spin ranges ("chi near LVK = better"), this discrete selection is not claimed to be blind to LVK spins (`GW190814` also appears in the diagnostic log as an asymmetric-mass check, not as a selection event).
- The `HOLDOUT_EXCL_SELECTION` cohort (`N = 133` in `TARGETED`; `N = 135` in `BLIND`) strictly excludes those 5 selection events for out-of-sample evaluation.

## 4. Environment & End-to-End Reproduction
Requires **Python 3.10+** (tested on Python 3.12.8) with `numpy`, `scipy`, `h5py`, and `certifi`:

```bash
pip install numpy scipy h5py certifi
```

To reproduce the complete `v1.1.0` audit from scratch without modifying the engine seal:

```bash
# 1. Verify sealed engine SHA-256 (Linux/macOS/Git Bash; on PowerShell use Get-FileHash 2_run_engine.py)
sha256sum -c SHA256SUMS.txt

# 2. Download public GWOSC strain cutouts + official LVK JSONs and sync SHA-256 manifest
python 1_downloader.py --catalog ALL
python 1_downloader.py --sync-manifest

# 3. Execute fail-closed BLIND and TARGETED full-catalog batches (do NOT pass --reseal unless editing engine)
python 2_run_engine.py --batch --force --blind
python 2_run_engine.py --batch --force --targeted

# 4. Generate LVK benchmark audit reports and two-way synthetic injection calibration
python 3_compare_ligo.py --batch --mode both
python 4_injection_calibration.py --out-dir 05_injection_calibration

# 5. Run standalone continuous J2000 sky triangulation benchmarks (GW170817, GW190814)
python 5_continuous_sky_triangulation.py --events GW170817,GW190814

# 6. (Read-only supplement) Run 138-event no-template & truncated-ringdown baseline (~50 min)
python 7_null_template_baseline.py
```

## 5. Summary of Verified Results (`v1.1.0`)

### 5.1 Automated Pre-Analysis Triage (208 Event Directories)
- **`TARGETED`:** `CLEAN_BBH = 138`, `LOW_SNR = 60`, `SUSPECT_ARTIFACT = 5`, `GLITCH_CONTAMINATED = 2`, `LOW_MASS_BNS = 1`, `SINGLE_DETECTOR = 2`.
- **`BLIND`:** `CLEAN_BBH = 140`, `LOW_SNR = 53`, `SUSPECT_ARTIFACT = 8`, `GLITCH_CONTAMINATED = 5`, `LOW_MASS_BNS = 0`, `SINGLE_DETECTOR = 2`.

### 5.2 Residual Audit, Inter-Detector Correlation & Ringdown $\Delta\chi^2$
- **Blind Merger-Time Recovery (`|dt| <= 1.5 s`):** `125 / 140` (`89.29%`) with median `|dt| = 27.2 ms` (`TARGETED` median: `28.65 ms`).
- **Full-IMR Reduced $\chi^2$ & Correlation Collapse (`TARGETED`, `N = 138`):** Evaluated over `[-140, +30] ms` with 1 network amplitude (`82%` shared inspiral), `135 / 138` (`97.83%`) pass the noise-consistency gate (`[0.55, 1.65]` and $|r_{\mathrm{res}}|$ within bound), with median $\chi^2_{\mathrm{red}} = 1.0290$ (0-fit Zeta) vs. `1.0284` (NR-calibrated GR control, 35 literature constants; nominal code label `27fit`). Pairwise inter-detector correlation drops from raw median `|r_raw| = 0.1237` to `|r_res| = 0.0411` (Zeta) and `0.0436` (GR), with `136 / 138` (`98.55%`) inside the 95% Gaussian null bound.
- **Paired 0-DOF Ringdown $\Delta\chi^2$ & Injection Calibration:** On `[0, +30] ms` with amplitude locked on the inspiral (0 fitted parameters in the window), $\Delta\chi^2_{\mathrm{rd}} = \mathrm{RSS}_{\mathrm{GR}} - \mathrm{RSS}_\zeta$ sums to `-91.25` (`per-event mean -0.661`, `median -0.670`; `47` Zeta wins vs. `91` GR wins; holdout `N = 133`: `sum -39.26`, `mean -0.295`, `median -0.422`). Across windows, the inspiral check sums to `-12.41` (`median -0.0001`) and full-IMR sums to `-90.77` (`median -0.6844`). In two-way synthetic injections (`N = 16` gated sets out of `40`), the neutral junction offset is `-2.49 ± 1.17` per event, while `GR-true` (`-1.28 ± 1.03`) and `Zeta-true` (`-1.05 ± 1.06`) are separated by only `0.23` per event ($d' = 0.055$, $N_{3\sigma} \approx 2,995$; median $|f_{220}|$ closure gap `2.1%` vs. `7.5%` parameter-induced error, exceeding parameter error in `18.75%` [`3/16`] of injections). Neither Zeta nor GR superiority is claimed.

### 5.3 No-Template & Truncated-Ringdown Baselines (`07_null_baseline/`, `N = 138`)
`red_null` = no template subtracted; `red_nocont` = IMR template truncated at the `+1.5 ms` ringdown junction; `red_tier` = full tier residual (medians shown as GR / 0-fit Zeta where distinct, or Zeta in compact form):

| SNR Stratum | N | Full `null → tier` (GR / $\zeta$) | Ringdown `null / nocont / tier` (GR / $\zeta$) | Med $\mathrm{S/N}_{\mathrm{cont}}$ (GR / $\zeta$) | Ringdown $\Sigma\Delta\chi^2$ ($\zeta$ wins) |
|---|---:|---|---|---|---|
| `< 10.5` | 78 | `1.122 → 1.016 / 1.013` | `1.228 / 1.168 / 1.102, 1.112` | `3.33 / 3.28` | `+43.41` (`30 / 78`) |
| `10.5–15` | 38 | `1.198 → 1.015 / 1.016` | `1.554 / 1.430 / 1.247, 1.251` | `5.62 / 5.19` | `-2.36` (`13 / 38`) |
| `>= 15` | 22 | `1.493 → 1.112 / 1.107` | `2.095 / 1.936 / 1.565, 1.592` | `8.63 / 8.21` | `-132.30` (`4 / 22`) |

- **Informative regime:** Full-IMR $\chi^2_{\mathrm{red}} \approx 1.03$ is informative primarily at medium/high SNR and reflects the shared inspiral (`SNR < 10.5` sits at `1.122` even with no template).
- **0-DOF continuation power removal:** Matched-filter $\mathrm{S/N}_{\mathrm{cont}} > 3$ holds in `91 / 138` (`65.9%`, GR) and `90 / 138` (`65.2%`, Zeta) events (`> 5` in `57` and `59` events; slightly negative in `19` mostly low-SNR events).
- **High-SNR ringdown excess & raw $\Delta\chi^2$ trend:** Ringdown $\chi^2_{\mathrm{red}}$ lies in `[0.55, 1.65]` for `121` (GR) and `118` (Zeta) events, exceeds $1 + 3\sigma_{\mathrm{noise}}$ in `11` loud events in both tiers (correlating with SNR at $r = 0.572$ Zeta, $0.553$ GR), and raw $\Delta\chi^2_{\mathrm{rd}}$ at `SNR >= 15` favors GR (`-132.30`, led by `GW231226_101520` `-52.44`, `GW231206_233901` `-24.61`, `GW150914` `-22.89`, vs. `GW191109_010717` `+62.64`).

### 5.4 Agreement with Official LVK Posteriors (`TARGETED`, `ALL_CLEAN_BBH`)
- **Section 2A (Cosmology-Free):** Detector-frame `chirp_mass` (`N = 112`): `91.9%` in LVK 90% CI (`MedAPE 6.21%`, $\rho_s = 0.936$); detector-frame `final_mass` (`N = 111`): `92.8%` in 90% CI (`MedAPE 7.28%` Zeta vs. `7.29%` GR, $\rho_s = 0.949$); `luminosity_distance` (`N = 112`): `92.9%` in 90% CI (`MedAPE 13.73%` Zeta vs. `13.42%` GR, $\rho_s = 0.875$). Out-of-sample holdout (`N = 107` in 2A, `106` for source-frame $\mathcal{M}_c$) shows no degradation (`93.5%` $d_L$ 90% CI coverage). Spins (`chi_eff`, `final_spin`) remain unconstrained due to stage-1 $\eta$–$\chi_{\mathrm{eff}}$ degeneracy and coarse grid spacing.
- **Section 2B (Source-Frame & Redshift):** After removing the expected $\Lambda\mathrm{CDM} \to \Lambda = 0$ void metric-slip offset (`-1.70%` on masses, `+6.34%` on redshift), residual median biases across all six observables are `-0.94%` (`chirp_mass_source`), `-1.13%` (`total_mass_source`), `-0.59%` (`final_mass_source`), `-1.73%` (`mass_1_source`), `+2.16%` (`mass_2_source`), and `-1.10%` (`redshift`).

### 5.5 Standalone Continuous Carrier-Phase Sky Triangulation (`06_sky_triangulation/`)
- Full 4-detector batch engine runtime is `~20–30 s/event` (`mean 21.8 s/event` measured during the 138-event read-only null-baseline run). Once matched-filter streams are formed, `5_continuous_sky_triangulation.py` achieves a mean J2000 sky offset of `2.41 deg` in `~0.85 s` (`GW170817`: blind excision of the `194.54σ` L1 glitch, `5.464 deg → 2.603 deg`, $\Omega_{90} = 8.13\text{ deg}^2$ in `0.918 s`; `GW190814`: `3.773 deg → 2.223 deg`, $\Omega_{90} = 10.99\text{ deg}^2$ in `0.782 s`). Enabling geodetic pullback $S_g = g_0/g_{\mathrm{loc}}$ shifts centroids by `0.14 deg` and `0.26 deg` (`2.60 → 2.70 deg` and `2.22 → 2.42 deg`), well below 2G statistical errors (recorded strictly as an untested 3G prediction).

## 6. Key Methodological Limitations
1. **SNR-Dependent $\chi^2_{\mathrm{red}}$ Growth:** Single-mode `(2,2,0)` continuation and the shared 3.5PN front end leave unmodeled higher-mode/plunge power in high-SNR mergers in both tiers.
2. **Sub-Floor (`~0.5`) Non-Converged Events:** Three targeted events (`GW191204_171526` `0.524`, `GW230608_205047` `0.529`, `GW231127_061546` `0.490`) fail the lower `[0.55, 1.65]` gate (consistent with off-source PSD inflation from nearby transients; all three were rejected in `BLIND` triage, whereas `GW230608_205047` survived `TARGETED` as a `+90%` chirp-mass outlier).
3. **Unconstrained Spins & Template SNR Loss:** Stage-1 $\eta$–$\chi_{\mathrm{eff}}$ degeneracy prevents spin recovery, and 3.5PN template mismatch yields a `-5.30%` median network SNR bias (`18 / 112` events exceed `30%` $\mathcal{M}_{c,\mathrm{det}}$ error, `12` at `SNR < 10.5`).
4. **Scope of "Zero-Fit":** Zero continuous NR-fitted coefficients apply strictly to the Tier C remnant, 4-mode QNM, and $\Lambda = 0$ Hubble-slip closures; the 3.5PN IMR front end is shared across all tiers, and Section 2B source-frame conversion uses the two phenomenological void profile parameters `(z_v, alpha) = (0.95, 2.2)`.
5. **Catalog PE Coverage & Best-Case Injections:** `26 / 138` targeted clean events lack published LVK PE records, and the `N = 16` stationary-Gaussian injection set uses matched truth/analysis operators (upper bound on discriminability).

## 7. Citation & Zenodo Deposit
Y. K. Moon, *Zero-Fit Analytic Remnant and Ringdown Closure for Binary Black Hole Mergers: A Cryptographically Sealed Audit Across 208 Public GWOSC Events*, Independent Gravitational-Wave Audit Monograph (K-Protocol v1.1.0), Zenodo (2026). Permanent Concept DOI: `10.5281/zenodo.25082806` | v1 DOI: `10.5281/zenodo.25082807`.
