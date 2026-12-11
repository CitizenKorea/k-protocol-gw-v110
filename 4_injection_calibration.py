#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
K-Protocol 4_injection_calibration.py  (1.0.0)
================================================================================
Two-way injection calibration and statistical-power estimate for the
Delta-chi^2 = RSS_GR - RSS_zeta discriminator of 2_run_engine.py (1.0.0).

Question answered: if the true post-merger ringdown followed the GR closure (or the
zeta closure), what Delta-chi^2 would the engine report, how large is the null offset,
and how many events are needed before the sign of the summed Delta-chi^2 is meaningful?

Design (paired, so tier effects are not hidden by noise differences)
  * For every simulated event ONE synthetic stationary coloured-Gaussian noise realisation
    is drawn per detector; three signal versions are added to that SAME noise:
      NEUTRAL : the engine's shared IMR template untouched (no tier is true)
      GR      : TIER-NATIVE truth: the template above the merger frequency AND the ringdown
                continuation both carry the GR closure of the TRUE parameters (the engine's own
                operator: eos_override template + whitened-domain continuation)
      ZETA    : same with the zeta closure
    NOTE: truth = model operator, so this is a best-case / partly circular power estimate.
  * Intrinsic/sky search and distance posterior are run once on the NEUTRAL data; the three
    datasets are then conditioned (PSD + whitening as in the engine) and both tiers'
    reconstruction/RSS is evaluated with the engine's own functions and that same trigger.
  * Delta-chi2 is stored for three windows: ringdown [0,+30] ms with alpha locked on the inspiral
    (headline, 0 fitted parameters), full IMR (1 network amplitude), inspiral (null check).
  * Strata: SNR bins, spin (low |chi|<0.2 / moderate 0.2-0.4 / high >=0.4) and high-asymmetry /
    precessing (eta<0.2 or chi_p>=0.25). Options --rd-offset-ms and --ringdown-modes are applied
    identically to truth and analysis.
  * Network SNR is drawn from rho^-4 (volume-distributed sources) above --snr-min, or is
    resampled from the `coherent_snr_pred` column of a real-run CSV (--snr-csv) so that the
    power estimate matches your real catalogue's SNR distribution.

What this does NOT test (be honest about it in the paper)
  * Real detector noise (non-stationary, glitches, lines) - noise here is Gaussian and the
    PSD is an analytic model; the engine still estimates its PSD from the data (median Welch).
  * Truth waveforms are the engine's own IMR 3.5PN family + a parametrised ringdown; real
    signals differ (higher modes, precession, mismatch). The result is a *best-case* power.
  * Only the two closures' (f_220, tau_220) differences enter. If they differ little at the
    event's mass/spin, no amount of SNR separates them: look at `mean_f220_rel_diff`.

Usage
  python 4_injection_calibration.py --n-sets 60 --workers 2 --out-dir 05_injection_calibration
  python 4_injection_calibration.py --n-sets 200 --snr-csv 04_audit_reports/event_by_event_comparison_targeted.csv
  python 4_injection_calibration.py --summarize-only --out-dir 05_injection_calibration
Results are appended to `injection_sets.jsonl` (resumable; seeds already present are skipped).
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

SCRIPT_VERSION = "1.0.0"
FS = 4096.0
N_PTS = int(32 * FS)
DT = 1.0 / FS
FREQS = np.fft.rfftfreq(N_PTS, d=DT)
DF = float(FREQS[1] - FREQS[0])
RD_OFFSET_S = 0.0015
RD_DUR_S = 0.0200

_ENGINE = None
_ENGINE_PATH = None


def load_engine(path: Path):
    global _ENGINE, _ENGINE_PATH
    if _ENGINE is not None and _ENGINE_PATH == str(path):
        return _ENGINE
    spec = importlib.util.spec_from_file_location("k_engine", str(path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["k_engine"] = mod
    spec.loader.exec_module(mod)
    _ENGINE, _ENGINE_PATH = mod, str(path)
    return mod


def psd_model(f: np.ndarray) -> np.ndarray:
    """Analytic aLIGO-like one-sided PSD (strain^2/Hz). Synthetic, stationary."""
    f = np.maximum(f, 1.0)
    return 2e-47 * ((20.0 / f) ** 4 + 1.0 + (f / 600.0) ** 2)


def coloured_noise(rng: np.random.Generator) -> np.ndarray:
    s = psd_model(FREQS)
    x = np.sqrt(s / (4.0 * DF)) * (rng.standard_normal(FREQS.size) + 1j * rng.standard_normal(FREQS.size))
    x[0] = 0.0
    return np.fft.irfft(x, n=N_PTS) / DT


def draw_snr(rng: np.random.Generator, snr_min: float, snr_max: float, snr_pool: Optional[np.ndarray]) -> float:
    if snr_pool is not None and snr_pool.size:
        return float(rng.choice(snr_pool))
    u = rng.uniform()
    return float(snr_min / (1.0 - u * (1.0 - (snr_min / snr_max) ** 3)) ** (1.0 / 3.0))


def read_snr_pool(csv_path: Optional[str], snr_min: float) -> Optional[np.ndarray]:
    if not csv_path:
        return None
    vals: List[float] = []
    with open(csv_path, newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            for key in ("coherent_snr_pred", "coherent_network_snr"):
                if key in row and row[key] not in ("", None):
                    try:
                        v = float(row[key])
                    except ValueError:
                        continue
                    if v >= snr_min and math.isfinite(v):
                        vals.append(v)
                    break
    return np.array(vals, dtype=float) if vals else None


def simulate_set(args_tuple) -> Dict[str, Any]:
    (seed, engine_path, snr_min, snr_max, snr_pool, mc_lo, mc_hi, search_radius, opts) = args_tuple
    E = load_engine(Path(engine_path))
    E.ANALYSIS_OPTIONS["rd_offset_ms"] = float(opts["rd_offset_ms"])
    E.ANALYSIS_OPTIONS["ringdown_modes"] = opts["ringdown_modes"]
    rd_offset_s = float(opts["rd_offset_ms"]) / 1000.0
    rng = np.random.default_rng(seed)
    G = E.SKY_GRID
    dets = ["H1", "L1"] if rng.uniform() < 0.6 else ["H1", "L1", "V1"]

    mc = float(rng.uniform(mc_lo, mc_hi))
    eta = float(rng.uniform(0.14, 0.25))
    chi = float(rng.uniform(-0.6, 0.75))
    chi_p = float(rng.uniform(0.0, 0.5))
    snr_target = draw_snr(rng, snr_min, snr_max, snr_pool)
    phi0 = float(rng.uniform(0, 2 * math.pi))
    g0 = 1.2e9
    t_geo = 16.0 + float(rng.uniform(-0.3, 0.3))

    ht = E.build_imr_35pn_spin_template_1mpc(FREQS, mc, eta=eta, chi_eff=chi, chi_p=chi_p)
    sn = psd_model(FREQS)
    n_ori = G.u_plus.size
    # Orientation drawn with the detection-weighted (volume-population) probability.
    cand = [(int(rng.integers(0, G.n_sky)), int(rng.integers(0, n_ori))) for _ in range(300)]

    def gtens(d, k, o):
        return G.fp[d][k] * G.u_plus[o] + G.fx[d][k] * G.u_cross[o]

    int_h = float(np.sum(4.0 * np.abs(ht[1:-1]) ** 2 / sn[1:-1]) * DF)
    w = np.array([(sum(abs(gtens(d, k, o)) ** 2 for d in dets) * int_h) ** 1.5 for k, o in cand])
    sky, ori = cand[int(rng.choice(len(cand), p=w / w.sum()))]
    snr1 = math.sqrt(sum(abs(gtens(d, sky, ori)) ** 2 for d in dets) * int_h)
    dl_true = snr1 / snr_target

    # Truth ringdown parameters of each closure at the TRUE intrinsic parameters
    eos_gr = E._eos_for_tier("gr", mc, eta, chi, chi_p)
    eos_ze = E._eos_for_tier("zeta", mc, eta, chi, chi_p)
    q_gr = eos_gr["qnm"]["220"]
    q_ze = eos_ze["qnm"]["220"]
    ht_by_class = {
        "neutral": ht,
        "gr": E.build_imr_35pn_spin_template_1mpc(FREQS, mc, eta=eta, chi_eff=chi, chi_p=chi_p, eos_override=eos_gr),
        "zeta": E.build_imr_35pn_spin_template_1mpc(FREQS, mc, eta=eta, chi_eff=chi, chi_p=chi_p, eos_override=eos_ze),
    }
    extra_by_class = {"neutral": None, "gr": E.ringdown_extra_modes(eos_gr, chi_p), "zeta": E.ringdown_extra_modes(eos_ze, chi_p)}

    noise = {d: coloured_noise(rng) for d in dets}
    base_sig_by_class: Dict[str, Dict[str, np.ndarray]] = {"neutral": {}, "gr": {}, "zeta": {}}
    t_arr: Dict[str, float] = {}
    for d in dets:
        t_arr[d] = t_geo + float(G.dt_sec[d][sky])
        for cls, hcls in ht_by_class.items():
            x = gtens(d, sky, ori) * np.exp(-1j * phi0) / dl_true * hcls * np.exp(-2j * np.pi * FREQS * t_arr[d])
            base_sig_by_class[cls][d] = np.fft.irfft(x, n=N_PTS) / DT

    n_loc = int(round(RD_DUR_S * FS))

    from scipy import signal as _sig
    sos_bp = _sig.butter(4, [E.F_BAND_LOW, E.F_BAND_HIGH], btype="bandpass", fs=FS, output="sos")
    asd = np.sqrt(psd_model(FREQS))

    def via_whitened_domain(cls, q) -> Dict[str, np.ndarray]:
        """The engine applies its continuation to the WHITENED, band-passed template. To make the truth
        the exact same operator, whiten (true analytic PSD) -> band-pass -> continuation -> un-whiten.
        q=None gives the NEUTRAL round trip (identical filtering, no continuation)."""
        out = {}
        for d in dets:
            wh = np.fft.irfft(np.fft.rfft(base_sig_by_class[cls][d]) * DT / asd, n=N_PTS) / DT
            wh = _sig.sosfiltfilt(sos_bp, wh)
            if q is not None:
                i_j = int(round((t_arr[d] + rd_offset_s) * FS))
                wh, _ok = E.forward_ringdown_continuation(
                    wh, i_j, n_loc, DT, q["f_hz"], q["tau_s"], extra_modes=extra_by_class[cls]
                )
            out[d] = np.fft.irfft(np.fft.rfft(wh) * DT * asd, n=N_PTS) / DT
        return out

    versions = {"neutral": via_whitened_domain("neutral", None), "gr": via_whitened_domain("gr", q_gr),
                "zeta": via_whitened_domain("zeta", q_ze)}
    cond_by_class: Dict[str, Dict[str, Any]] = {}
    for cls, sig in versions.items():
        cond_by_class[cls] = {
            d: E.condition_strain_array(noise[d] + sig[d], FS, d, g0, "x") for d in dets
        }

    nominal = g0 + t_geo
    intr = E.find_coherent_trigger_and_intrinsic(cond_by_class["neutral"], nominal, search_radius, True)
    sky_sol = E.solve_coherent_4det_tensor_and_posterior(cond_by_class["neutral"], intr)

    rec: Dict[str, Any] = {
        "seed": int(seed), "dets": dets, "snr_inj": snr_target, "coh_snr": float(sky_sol["coherent_snr"]),
        "mc": mc, "eta": eta, "chi": chi, "chi_p": chi_p, "mc_est": float(intr["mc_det"]), "chi_est": float(intr["chi_eff"]),
        "dl_true": dl_true, "dl_p50": float(sky_sol["dl_ligo_p50"]),
        "dl_post": {k: [float(sky_sol[f"dl_{k}_p05"]), float(sky_sol[f"dl_{k}_p50"]), float(sky_sol[f"dl_{k}_p95"])]
                    for k in ("ligo", "zeta", "euclid", "flat")},
        "opts": dict(opts),
        "f220_gr_true": float(q_gr["f_hz"]), "f220_zeta_true": float(q_ze["f_hz"]),
        "f220_rel_diff_true": float((q_ze["f_hz"] - q_gr["f_hz"]) / q_gr["f_hz"]),
        "eta_est": float(intr["eta"]), "chi_p_est": float(intr["chi_p"]),
        "f220_gr_at_estimate": float(E._eos_for_tier("gr", intr["mc_det"], intr["eta"], intr["chi_eff"], intr["chi_p"])["qnm"]["220"]["f_hz"]),
        "f220_zeta_at_estimate": float(E._eos_for_tier("zeta", intr["mc_det"], intr["eta"], intr["chi_eff"], intr["chi_p"])["qnm"]["220"]["f_hz"]),
        "delta_chi2": {}, "delta": {"ringdown": {}, "full_imr": {}, "inspiral": {}},
    }
    for cls in ("neutral", "gr", "zeta"):
        a_gr = E.refine_ringdown_and_reconstruct_residuals(cond_by_class[cls], intr, sky_sol, "gr")
        a_ze = E.refine_ringdown_and_reconstruct_residuals(cond_by_class[cls], intr, sky_sol, "zeta")
        d_rd = float(a_gr["rss_ringdown_whitened"] - a_ze["rss_ringdown_whitened"])
        rec["delta_chi2"][cls] = d_rd
        rec["delta"]["ringdown"][cls] = d_rd
        rec["delta"]["full_imr"][cls] = float(a_gr["rss_whitened"] - a_ze["rss_whitened"])
        rec["delta"]["inspiral"][cls] = float(
            a_gr["windows"]["inspiral"]["rss_whitened"] - a_ze["windows"]["inspiral"]["rss_whitened"])
    return rec


def _stat(x: np.ndarray) -> Dict[str, float]:
    if x.size == 0:
        return {"n": 0}
    return {
        "n": int(x.size), "mean": float(np.mean(x)), "median": float(np.median(x)),
        "sd": float(np.std(x, ddof=1)) if x.size > 1 else float("nan"),
        "se": float(np.std(x, ddof=1) / math.sqrt(x.size)) if x.size > 1 else float("nan"),
        "frac_positive": float(np.mean(x > 0.0)),
    }


def _n_for(delta_mu: float, sd: float, z: float = 3.0) -> float:
    if not (math.isfinite(delta_mu) and math.isfinite(sd)) or abs(delta_mu) < 1e-12:
        return float("inf")
    return float(math.ceil((z * sd / abs(delta_mu)) ** 2))


def _dget(r: Dict[str, Any], window: str, cls: str) -> float:
    if "delta" in r:
        return r["delta"][window][cls]
    return r["delta_chi2"][cls]  # legacy records: single (full-window) number


def summarise_subset(rows: List[Dict[str, Any]], window: str = "ringdown") -> Dict[str, Any]:
    if len(rows) < 3:
        return {"n_sets": len(rows)}
    dn = np.array([_dget(r, window, "neutral") for r in rows])
    dg = np.array([_dget(r, window, "gr") for r in rows])
    dz = np.array([_dget(r, window, "zeta") for r in rows])
    null_off = float(np.mean(dn))
    sd_pool = math.sqrt(0.5 * (np.var(dg, ddof=1) + np.var(dz, ddof=1)))
    sep = float(np.mean(dz) - np.mean(dg))
    dprime = sep / sd_pool if sd_pool > 0 else float("nan")
    paired = dz - dg
    out = {
        "n_sets": len(rows),
        "neutral": _stat(dn), "truth_gr": _stat(dg), "truth_zeta": _stat(dz),
        "null_offset_mean": null_off,
        "separation_zeta_minus_gr": sep,
        "paired_separation": _stat(paired),
        "d_prime_per_event": dprime,
        "mean_f220_rel_diff": float(np.mean([r["f220_rel_diff_true"] for r in rows])),
        # Sum statistic over N independent real events (SUM of delta_chi2, compare to null offset * N)
        "N_for_3sigma_gr_vs_zeta": _n_for(sep, sd_pool),
        "N_for_3sigma_gr_vs_neutral": _n_for(float(np.mean(dg) - null_off), float(np.std(dg, ddof=1))),
        "N_for_3sigma_zeta_vs_neutral": _n_for(float(np.mean(dz) - null_off), float(np.std(dz, ddof=1))),
        "sign_test_correct_rate_if_gr_true": float(np.mean(dg < null_off)),
        "sign_test_correct_rate_if_zeta_true": float(np.mean(dz > null_off)),
    }
    for nev in (50, 100, 200):
        out[f"z_score_gr_vs_zeta_N{nev}"] = float(sep * math.sqrt(nev) / sd_pool) if sd_pool > 0 else float("nan")
    return out


def _f220_diag(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Is the closure difference in f220 larger than the error caused by the estimated intrinsic parameters?"""
    r = [x for x in rows if "f220_gr_at_estimate" in x]
    if not r:
        return {"n": 0}
    err_gr = np.array([abs(x["f220_gr_at_estimate"] / x["f220_gr_true"] - 1.0) for x in r])
    clos = np.array([abs(x["f220_rel_diff_true"]) for x in r])
    est_gap = np.array([abs(x["f220_zeta_at_estimate"] / x["f220_gr_at_estimate"] - 1.0) for x in r])
    return {
        "n": len(r),
        "median_abs_rel_error_f220_gr_from_estimated_params": float(np.median(err_gr)),
        "p90_abs_rel_error_f220_gr_from_estimated_params": float(np.percentile(err_gr, 90)),
        "median_abs_rel_difference_between_closures_at_truth": float(np.median(clos)),
        "median_abs_rel_difference_between_closures_at_estimate": float(np.median(est_gap)),
        "frac_events_where_closure_difference_exceeds_param_error": float(np.mean(clos > err_gr)),
    }


SPIN_STRATA = {
    "low_spin_|chi|<0.2": lambda r: abs(r["chi"]) < 0.2,
    "moderate_0.2<=|chi|<0.4": lambda r: 0.2 <= abs(r["chi"]) < 0.4,
    "high_spin_|chi|>=0.4": lambda r: abs(r["chi"]) >= 0.4,
    "high_asymmetry_or_precessing(eta<0.2|chi_p>=0.25)": lambda r: r["eta"] < 0.2 or r.get("chi_p", 0.0) >= 0.25,
}


def _dl_prior_diag(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    r = [x for x in rows if "dl_post" in x]
    if not r:
        return {"n": 0}
    out: Dict[str, Any] = {"n": len(r), "note": "truth population = rho^-4 in SNR (Euclid-volume in d_L); "
                           "bias of the LCDM/zeta source-frame priors is therefore approximate at d_L > ~1.5 Gpc"}
    for k in ("ligo", "zeta", "euclid", "flat"):
        ratio = np.array([x["dl_post"][k][1] / x["dl_true"] for x in r])
        cov = np.mean([x["dl_post"][k][0] <= x["dl_true"] <= x["dl_post"][k][2] for x in r])
        out[k] = {"median_p50_over_true": float(np.median(ratio)), "coverage_90": float(cov)}
    return out


def summarise(rows: List[Dict[str, Any]], coh_gate: float = 8.0) -> Dict[str, Any]:
    gated = [r for r in rows if r["coh_snr"] >= coh_gate]
    bins = [(8, 10), (10, 13), (13, 20), (20, 1e9)]
    res = {
        "script_version": SCRIPT_VERSION,
        "n_sets_total": len(rows), "n_sets_gate_coh_snr_ge": coh_gate, "n_sets_after_gate": len(gated),
        "options_seen": sorted({json.dumps(x.get("opts", {}), sort_keys=True) for x in rows}),
        "all_gated": summarise_subset(gated, "ringdown"),
        "all_gated_full_imr": summarise_subset(gated, "full_imr"),
        "all_gated_inspiral_null_check": summarise_subset(gated, "inspiral"),
        "by_coherent_snr_bin": {f"{a}-{b if b < 1e8 else 'inf'}": summarise_subset(
            [r for r in gated if a <= r["coh_snr"] < b], "ringdown") for a, b in bins},
        "by_coherent_snr_bin_full_imr": {f"{a}-{b if b < 1e8 else 'inf'}": summarise_subset(
            [r for r in gated if a <= r["coh_snr"] < b], "full_imr") for a, b in bins},
        "by_spin_stratum": {k: {"ringdown": summarise_subset([r for r in gated if f(r)], "ringdown"),
                                "full_imr": summarise_subset([r for r in gated if f(r)], "full_imr")}
                            for k, f in SPIN_STRATA.items()},
        "distance_prior_diagnostics": _dl_prior_diag(gated),
        "f220_prediction_error": _f220_diag(gated),
        "recovery": {
            "median_mc_est_over_true": float(np.median([r["mc_est"] / r["mc"] for r in gated])) if gated else None,
            "median_dl_p50_over_true": float(np.median([r["dl_p50"] / r["dl_true"] for r in gated])) if gated else None,
            "median_coh_snr_over_injected": float(np.median([r["coh_snr"] / r["snr_inj"] for r in gated])) if gated else None,
        },
        "caveats": [
            "Truth operator = analysis operator (tier-native template + same continuation): power is a best case and partly circular.",
            "A QNM that starts at the peak (--rd-offset-ms 0) is an unvalidated assumption; compare offsets 0 / 1.5 / 3 ms.",
            "4mode_forward uses ASSUMED 221/330/210 amplitude ratios and phases (identical for both tiers).",
            "Synthetic stationary Gaussian noise with an analytic PSD; real data have non-Gaussian features.",
            "Truth family = the engine's own IMR 3.5PN template + parametrised (f220, tau220) ringdown: best-case power.",
            "Only (f220, tau220) differences between the closures are injected; if they are small the tiers are indistinguishable by construction.",
            "Trigger/intrinsic estimate is taken from the NEUTRAL dataset and reused for the GR/zeta truth datasets.",
        ],
    }
    return res


def to_markdown(s: Dict[str, Any]) -> str:
    L = ["# K-Protocol injection calibration", "",
         f"sets simulated: {s['n_sets_total']} | after coherent-SNR >= {s['n_sets_gate_coh_snr_ge']} gate: {s['n_sets_after_gate']}", ""]
    a = s["all_gated"]
    if "truth_gr" in a:
        L += ["## Delta-chi2 = RSS_GR - RSS_zeta (positive favours zeta)", "",
              "| class | n | mean | median | sd | frac>0 |", "|---|---|---|---|---|---|"]
        for k, lab in (("neutral", "NEUTRAL (no tier true)"), ("truth_gr", "GR true"), ("truth_zeta", "zeta true")):
            t = a[k]
            L.append(f"| {lab} | {t['n']} | {t['mean']:.4f} | {t['median']:.4f} | {t['sd']:.4f} | {t['frac_positive']:.2f} |")
        L += ["", f"- null offset (mean Delta-chi2 with neither tier true): {a['null_offset_mean']:.4f}",
              f"- separation (zeta-true minus GR-true): {a['separation_zeta_minus_gr']:.4f}; per-event d' = {a['d_prime_per_event']:.3f}",
              f"- mean relative f220 difference between closures at the injected parameters: {a['mean_f220_rel_diff']*100:.2f}%",
              f"- events needed for 3 sigma, GR vs zeta: {a['N_for_3sigma_gr_vs_zeta']}",
              f"- events needed for 3 sigma, GR-true vs null: {a['N_for_3sigma_gr_vs_neutral']}; zeta-true vs null: {a['N_for_3sigma_zeta_vs_neutral']}",
              f"- z-score for GR vs zeta separation with N=50/100/200 events: "
              f"{a['z_score_gr_vs_zeta_N50']:.2f} / {a['z_score_gr_vs_zeta_N100']:.2f} / {a['z_score_gr_vs_zeta_N200']:.2f}",
              f"- per-event sign correct rate: GR true {a['sign_test_correct_rate_if_gr_true']:.2f}, zeta true {a['sign_test_correct_rate_if_zeta_true']:.2f} (0.5 = coin flip)", ""]
        L += ["## By coherent SNR", "", "| bin | n | null offset | mean GR-true | mean zeta-true | d' | N(3 sigma) |", "|---|---|---|---|---|---|---|"]
        for k, v in s["by_coherent_snr_bin"].items():
            if "truth_gr" in v:
                L.append(f"| {k} | {v['n_sets']} | {v['null_offset_mean']:.3f} | {v['truth_gr']['mean']:.3f} | {v['truth_zeta']['mean']:.3f} | {v['d_prime_per_event']:.2f} | {v['N_for_3sigma_gr_vs_zeta']} |")
            else:
                L.append(f"| {k} | {v['n_sets']} | - | - | - | - | - |")
        L.append("")
    def _tab(title, d):
        rows_ = [f"## {title}", "", "| stratum | n | null offset | mean GR-true | mean zeta-true | d' | N(3 sigma) |", "|---|---|---|---|---|---|---|"]
        for k, v in d.items():
            if "truth_gr" in v:
                rows_.append(f"| {k} | {v['n_sets']} | {v['null_offset_mean']:.3f} | {v['truth_gr']['mean']:.3f} | {v['truth_zeta']['mean']:.3f} | {v['d_prime_per_event']:.2f} | {v['N_for_3sigma_gr_vs_zeta']} |")
            else:
                rows_.append(f"| {k} | {v.get('n_sets', 0)} | - | - | - | - | - |")
        return rows_ + [""]
    fu = s.get("all_gated_full_imr", {})
    if "truth_gr" in fu:
        L += ["## Same statistic, FULL-IMR window ([-140,+30] ms, 1 network amplitude)", "",
              f"- null offset {fu['null_offset_mean']:.4f}; separation {fu['separation_zeta_minus_gr']:.4f}; d' = {fu['d_prime_per_event']:.3f}; N(3 sigma) = {fu['N_for_3sigma_gr_vs_zeta']}", ""]
    ins = s.get("all_gated_inspiral_null_check", {})
    if "truth_gr" in ins:
        L += ["## Inspiral window (null check; tiers share the inspiral template)", "",
              f"- d' = {ins['d_prime_per_event']:.3f}; null offset {ins['null_offset_mean']:.4f}", ""]
    if s.get("by_coherent_snr_bin_full_imr"):
        L += _tab("By coherent SNR, FULL-IMR window", s["by_coherent_snr_bin_full_imr"])
    if s.get("by_spin_stratum"):
        L += _tab("By spin stratum (ringdown window)", {k: v["ringdown"] for k, v in s["by_spin_stratum"].items()})
        L += _tab("By spin stratum (full IMR)", {k: v["full_imr"] for k, v in s["by_spin_stratum"].items()})
    dd = s.get("distance_prior_diagnostics", {})
    if dd.get("n"):
        L += ["## Distance posterior vs injected truth (by prior)", "", "| prior | median p50/true | 90% coverage |", "|---|---|---|"]
        for k in ("ligo", "zeta", "euclid", "flat"):
            L.append(f"| {k} | {dd[k]['median_p50_over_true']:.3f} | {dd[k]['coverage_90']:.2f} |")
        L += ["", dd["note"], ""]
    fd = s.get("f220_prediction_error", {})
    if fd.get("n"):
        L += ["## Can the closures be told apart at all? (f220 bookkeeping)", "",
              f"- median |f220(GR, estimated params)/f220(truth) - 1| = {fd['median_abs_rel_error_f220_gr_from_estimated_params']*100:.1f}% "
              f"(90th pct {fd['p90_abs_rel_error_f220_gr_from_estimated_params']*100:.1f}%), n={fd['n']}",
              f"- median |f220(zeta)/f220(GR) - 1| at the true parameters = {fd['median_abs_rel_difference_between_closures_at_truth']*100:.1f}%",
              f"- fraction of events where the closure difference exceeds the parameter-induced f220 error: "
              f"{fd['frac_events_where_closure_difference_exceeds_param_error']:.2f}", ""]
    L += ["## Recovery", "", json.dumps(s["recovery"], indent=2), "", "## Caveats", ""] + [f"- {c}" for c in s["caveats"]]
    return "\n".join(L) + "\n"


def main() -> None:
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description="K-Protocol two-way injection calibration (GR vs zeta ringdown truth).")
    ap.add_argument("--engine", default=str(here / "2_run_engine.py"))
    ap.add_argument("--n-sets", type=int, default=40)
    ap.add_argument("--seed0", type=int, default=1)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--snr-min", type=float, default=6.0, help="Injected network SNR floor (analysis gate on recovered SNR is separate).")
    ap.add_argument("--snr-max", type=float, default=45.0)
    ap.add_argument("--snr-csv", default=None, help="Resample injected SNRs from `coherent_snr_pred` of a real-run CSV.")
    ap.add_argument("--gate", type=float, default=8.0, help="Recovered coherent-SNR gate used in the summary.")
    ap.add_argument("--mc-range", type=float, nargs=2, default=(15.0, 50.0), metavar=("LO", "HI"), help="Detector-frame chirp mass range.")
    ap.add_argument("--search-radius", type=float, default=1.25)
    ap.add_argument("--out-dir", default=str(here / "05_injection_calibration"))
    ap.add_argument("--rd-offset-ms", type=float, default=1.5, help="Junction delay (truth AND analysis).")
    ap.add_argument("--ringdown-modes", choices=["220_only", "4mode_forward"], default="220_only")
    ap.add_argument("--summarize-only", action="store_true")
    args = ap.parse_args()

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    jl = out / "injection_sets.jsonl"
    rows: List[Dict[str, Any]] = []
    done = set()
    if jl.exists():
        for line in jl.read_text(encoding="utf-8").splitlines():
            if line.strip():
                r = json.loads(line)
                rows.append(r)
                done.add(r["seed"])

    if not args.summarize_only:
        pool_snr = read_snr_pool(args.snr_csv, args.gate)
        seeds = [s for s in range(args.seed0, args.seed0 + args.n_sets) if s not in done]
        jobs = [(s, args.engine, args.snr_min, args.snr_max, pool_snr, args.mc_range[0], args.mc_range[1], args.search_radius,
                 {"rd_offset_ms": args.rd_offset_ms, "ringdown_modes": args.ringdown_modes}) for s in seeds]
        t0 = time.time()
        print(f"[inj] {len(jobs)} new sets ({len(done)} already stored), workers={args.workers}")
        with open(jl, "a", encoding="utf-8") as fh:
            if args.workers > 1:
                import multiprocessing as mp
                with mp.Pool(args.workers) as p:
                    for i, r in enumerate(p.imap_unordered(simulate_set, jobs), 1):
                        fh.write(json.dumps(r) + "\n"); fh.flush(); rows.append(r)
                        if i % 10 == 0:
                            print(f"  {i}/{len(jobs)}  {time.time()-t0:.0f}s")
            else:
                for i, j in enumerate(jobs, 1):
                    r = simulate_set(j)
                    fh.write(json.dumps(r) + "\n"); fh.flush(); rows.append(r)
                    if i % 10 == 0:
                        print(f"  {i}/{len(jobs)}  {time.time()-t0:.0f}s")

    summ = summarise(rows, args.gate)
    (out / "injection_calibration_summary.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")
    (out / "injection_calibration_summary.md").write_text(to_markdown(summ), encoding="utf-8")
    print(to_markdown(summ))


if __name__ == "__main__":
    main()
