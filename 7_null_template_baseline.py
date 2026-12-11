#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
7_null_template_baseline.py
================================================================================
K-Protocol (1.1.0) - READ-ONLY supplementary analysis: "no-template" baseline for the
reduced chi^2 reported by the residual audit.

Question answered
-----------------
The engine reports reduced_chi2_noise_ratio ~ 1.03 (median) for both closures and calls it the
"pure-noise floor". Is that number informative? A reduced chi^2 of ~1 only means something if the
same window, with NO template subtracted (or with the ringdown continuation removed), gives a
clearly larger value. This script measures exactly that, event by event, with the engine's own
conditioning / search / sky solution / templates. Nothing of the sealed engine is modified and
nothing is written to 03_predictions*/ .

What is computed (all on the engine's whitened data, same windows as the audit)
-------------------------------------------------------------------------------
For every CLEAN_BBH event and for both tiers (GR 27-fit, Zeta 0-fit):

  windows    inspiral [-140, 0] ms | ringdown [0, +30] ms | full_imr [-140, +30] ms
  red_null   RSS(data) / n                     -> no template at all
  red_nocont RSS(data - alpha_insp * template truncated at the junction) / n   [ringdown only]
             -> "IMR template without any ringdown continuation"
  red_tier   RSS(residual of the tier) / n     -> what the engine reports
             (ringdown/inspiral: alpha locked on the pre-merger window, 0 fitted parameters;
              full_imr: one network amplitude alpha_net, exactly as in the engine)
  sd_red     sqrt(2 / n_eff): expected 1-sigma scatter of a pure-noise reduced chi^2, with
             n_eff = 2 * bandwidth * duration * n_det  (whitened samples are oversampled).

  drop = red_null - red_tier  (how much chi^2 the tier removes). If drop is small compared with
  sd_red, a reduced chi^2 close to 1 does NOT demonstrate that the model accounts for the signal.

Reproduction check: red_tier(full_imr) must equal the engine's reported reduced_chi2_noise_ratio
(and the value stored in 03_predictions_targeted/events/<event>.json if present).

Usage (same folder as 2_run_engine.py; needs the raw HDF5 files):
  py 7_null_template_baseline.py                       # all CLEAN_BBH events of 03_predictions_targeted
  py 7_null_template_baseline.py --events GW150914,GW170104
  py 7_null_template_baseline.py --limit 5             # quick smoke test
Outputs (new folder 07_null_baseline/):
  null_baseline_per_event.csv, null_baseline_summary.json, null_baseline_summary.md
================================================================================
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import inspect
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

BASE_DIR = Path(__file__).resolve().parent
SCRIPT_VERSION = "1.1.0-supp"
TIERS = ("gr", "zeta")
TIER_KEY = {"gr": "standard_gr_27fit", "zeta": "pure_zeta_0fit"}
SNR_BINS = [("<10.5", 0.0, 10.5), ("10.5-15", 10.5, 15.0), (">=15", 15.0, 1e9)]
_MARKER = "    win_full = _win_stats(res_full_list, obs_list, pre_s + post_s)\n"


# ------------------------------------------------------------------------------
# Engine loading and in-memory instrumentation (the engine FILE is never modified)
# ------------------------------------------------------------------------------
def load_core_engine(engine_path: Path):
    spec = importlib.util.spec_from_file_location("k_protocol_core_engine", str(engine_path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["k_protocol_core_engine"] = mod
    argv0 = sys.argv
    sys.argv = [str(engine_path)]
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.argv = argv0
    return mod


def _k7_capture(
    E, tier, obs_list, tpl_list, res_lock_list, res_full_list, n_pre, i_rd_rel,
    alpha_insp, alpha_net, eff_bw_hz, pre_s, post_s, n_det,
) -> None:
    """Called from inside the (in-memory patched) audit function. Pure bookkeeping, no side effects."""

    def S(lst: List[np.ndarray]) -> float:
        return float(sum(float(np.sum(np.asarray(x, dtype=np.float64) ** 2)) for x in lst))

    def N(lst: List[np.ndarray]) -> int:
        return int(sum(np.asarray(x).size for x in lst))

    def n_eff(dur_s: float) -> float:
        return max(16.0, 2.0 * max(120.0, float(eff_bw_hz)) * dur_s) * max(int(n_det), 1)

    def block(obs, res, dur_s, nocont=None):
        n = N(obs)
        d = {
            "n": n,
            "n_eff": n_eff(dur_s),
            "rss_null": S(obs),
            "rss_tier": S(res),
        }
        d["red_null"] = d["rss_null"] / max(n, 1)
        d["red_tier"] = d["rss_tier"] / max(n, 1)
        d["sd_red"] = math.sqrt(2.0 / d["n_eff"])
        d["drop"] = d["red_null"] - d["red_tier"]
        if nocont is not None:
            d["red_nocont"] = S(nocont) / max(n, 1)
            d["drop_vs_nocont"] = d["red_nocont"] - d["red_tier"]
        return d

    obs_in = [o[:n_pre] for o in obs_list]
    obs_rd = [o[n_pre:] for o in obs_list]
    res_in = [r[:n_pre] for r in res_lock_list]
    res_rd = [r[n_pre:] for r in res_lock_list]
    nocont_rd = []
    xc, cc = 0.0, 0.0
    for o, t in zip(obs_list, tpl_list):
        tt = np.asarray(t, dtype=np.float64).copy()
        tt[i_rd_rel:] = 0.0  # template truncated at the junction: no ringdown continuation at all
        r_nc = (o - alpha_insp * tt)[n_pre:]
        c = (alpha_insp * (np.asarray(t, dtype=np.float64) - tt))[n_pre:]
        nocont_rd.append(r_nc)
        xc += float(np.dot(r_nc, c))
        cc += float(np.dot(c, c))

    E._K7[tier] = {
        "inspiral": block(obs_in, res_in, pre_s),
        "ringdown": {**block(obs_rd, res_rd, post_s, nocont=nocont_rd),
                     # matched-filter S/N of the ringdown continuation itself (0 fitted parameters):
                     # <data - template_without_continuation, continuation> / ||continuation||
                     "cont_snr": (xc / math.sqrt(cc)) if cc > 1e-12 else 0.0,
                     "cont_norm": math.sqrt(cc)},
        "full_imr": block(obs_list, res_full_list, pre_s + post_s),
        "alpha_insp": float(alpha_insp),
        "alpha_net": float(alpha_net),
    }


def instrument_engine(E) -> None:
    """Re-define the audit function IN MEMORY with one extra capture call. The engine file is untouched."""
    src = inspect.getsource(E.refine_ringdown_and_reconstruct_residuals)
    if src.count(_MARKER) != 1:
        raise RuntimeError(
            "Engine source does not contain the expected unique marker line; this script is written for v1.1.0."
        )
    inject = (
        "    if forward:\n"
        "        _k7_capture(_K7_ENGINE, tier_mode, obs_list, tpl_list, res_lock_list, res_full_list, n_pre, i_rd_rel,\n"
        "                    alpha_insp, alpha_net, eff_bw_hz, pre_s, post_s, len(dets))\n"
    )
    patched = src.replace(_MARKER, _MARKER + inject)
    E._K7 = {}
    E._K7_ENGINE = E
    E._k7_capture = _k7_capture
    code = compile(patched, "<k7-instrumented-audit>", "exec")
    exec(code, E.__dict__)


# ------------------------------------------------------------------------------
# Per-event run
# ------------------------------------------------------------------------------
def run_event(E, grp: Dict[str, Any], manifest: Dict[str, Any], saved_dir: Optional[Path]) -> Optional[Dict[str, Any]]:
    E._K7.clear()
    triage, pred = E.evaluate_single_event_group(
        grp, min_snr=8.0, search_mode=E.SEARCH_TARGETED, max_snr=E.DEFAULT_MAX_SNR,
        ringdown_mode=E.RINGDOWN_FORWARD, manifest=manifest, cache_key=None, use_spin_prior=True,
    )
    if pred is None:
        return {"event": grp["event"], "status": triage.get("status", "REJECTED"), "rows": []}
    saved = None
    if saved_dir is not None:
        p = saved_dir / "events" / f"{grp['event']}.json"
        if p.is_file():
            try:
                saved = json.loads(p.read_text(encoding="utf-8"))
            except Exception:
                saved = None
    rows = []
    for tier in TIERS:
        cap = E._K7.get(tier)
        if cap is None:
            continue
        eng_chi = float(pred["pure_noise_convergence_audit"][TIER_KEY[tier]]["reduced_chi2_noise_ratio"])
        sav_chi = None
        if saved is not None:
            try:
                sav_chi = float(saved["pure_noise_convergence_audit"][TIER_KEY[tier]]["reduced_chi2_noise_ratio"])
            except Exception:
                sav_chi = None
        row = {
            "event": grp["event"], "tier": tier, "snr": float(pred["coherent_network_snr"]),
            "alpha_insp": cap["alpha_insp"], "alpha_net": cap["alpha_net"],
            "repro_vs_engine": cap["full_imr"]["red_tier"] - eng_chi,
            "repro_vs_saved": None if sav_chi is None else cap["full_imr"]["red_tier"] - sav_chi,
        }
        for w in ("inspiral", "ringdown", "full_imr"):
            for k, v in cap[w].items():
                row[f"{w}_{k}"] = v
        rows.append(row)
    return {"event": grp["event"], "status": "CLEAN_BBH", "rows": rows}


# ------------------------------------------------------------------------------
# Summary
# ------------------------------------------------------------------------------
def _med(x: List[float]) -> Optional[float]:
    x = [v for v in x if v is not None and np.isfinite(v)]
    return float(np.median(x)) if x else None


def summarize(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    out: Dict[str, Any] = {"n_events": len({r["event"] for r in rows})}
    reps = [abs(r["repro_vs_engine"]) for r in rows]
    out["max_abs_repro_diff_vs_engine"] = max(reps) if reps else None
    sv = [abs(r["repro_vs_saved"]) for r in rows if r["repro_vs_saved"] is not None]
    out["max_abs_repro_diff_vs_saved_json"] = max(sv) if sv else None
    out["tiers"] = {}
    for tier in TIERS:
        tr = [r for r in rows if r["tier"] == tier]
        t: Dict[str, Any] = {"n": len(tr)}
        for w in ("inspiral", "ringdown", "full_imr"):
            tw = {
                "median_red_null": _med([r[f"{w}_red_null"] for r in tr]),
                "median_red_tier": _med([r[f"{w}_red_tier"] for r in tr]),
                "median_drop": _med([r[f"{w}_drop"] for r in tr]),
                "median_sd_red_noise": _med([r[f"{w}_sd_red"] for r in tr]),
                "frac_drop_gt_2sd": (
                    float(np.mean([r[f"{w}_drop"] > 2.0 * r[f"{w}_sd_red"] for r in tr])) if tr else None
                ),
            }
            if w == "ringdown":
                tw["median_red_nocont"] = _med([r["ringdown_red_nocont"] for r in tr])
                tw["median_drop_vs_nocont"] = _med([r["ringdown_drop_vs_nocont"] for r in tr])
                tw["median_cont_snr"] = _med([r["ringdown_cont_snr"] for r in tr])
                tw["frac_cont_snr_gt_3"] = float(np.mean([r["ringdown_cont_snr"] > 3.0 for r in tr])) if tr else None
                tw["frac_drop_vs_nocont_gt_2sd"] = (
                    float(np.mean([r["ringdown_drop_vs_nocont"] > 2.0 * r["ringdown_sd_red"] for r in tr]))
                    if tr else None
                )
            t[w] = tw
        t["by_snr"] = {}
        for name, lo, hi in SNR_BINS:
            sub = [r for r in tr if lo <= r["snr"] < hi]
            t["by_snr"][name] = {
                "n": len(sub),
                "full_imr_median_red_null": _med([r["full_imr_red_null"] for r in sub]),
                "full_imr_median_red_tier": _med([r["full_imr_red_tier"] for r in sub]),
                "ringdown_median_red_null": _med([r["ringdown_red_null"] for r in sub]),
                "ringdown_median_red_nocont": _med([r["ringdown_red_nocont"] for r in sub]),
                "ringdown_median_red_tier": _med([r["ringdown_red_tier"] for r in sub]),
                "ringdown_median_cont_snr": _med([r["ringdown_cont_snr"] for r in sub]),
                "ringdown_frac_drop_vs_nocont_gt_2sd": (
                    float(np.mean([r["ringdown_drop_vs_nocont"] > 2.0 * r["ringdown_sd_red"] for r in sub]))
                    if sub else None
                ),
            }
        out["tiers"][tier] = t
    return out


def _f(x: Optional[float], nd: int = 3) -> str:
    return "n/a" if x is None else f"{x:.{nd}f}"


def write_markdown(path: Path, s: Dict[str, Any]) -> None:
    L: List[str] = []
    L.append("# K-Protocol 1.1.0 - no-template baseline for the reduced chi^2 (read-only supplement)\n")
    L.append(f"- events analysed: **{s['n_events']}**")
    L.append(f"- reproduction check: max |red_chi2(full_imr) - engine value| = {s['max_abs_repro_diff_vs_engine']}; "
             f"vs saved JSON = {s['max_abs_repro_diff_vs_saved_json']} (should be ~1e-4 or smaller)\n")
    L.append("`red_null` = data with NO template; `red_nocont` = IMR template truncated at the junction (no ringdown "
             "continuation); `red_tier` = the engine's residual. `sd` = expected 1-sigma scatter of a pure-noise "
             "reduced chi^2. A reduced chi^2 near 1 is informative only if `red_null` is clearly larger.\n")
    for tier, name in (("gr", "Tier B (GR 27-fit)"), ("zeta", "Tier C (Zeta 0-fit)")):
        t = s["tiers"][tier]
        L.append(f"## {name} (N = {t['n']})\n")
        L.append("| window | median red_null | median red_tier | median drop | median sd (noise) | frac drop > 2 sd |")
        L.append("|---|---|---|---|---|---|")
        for w in ("inspiral", "ringdown", "full_imr"):
            x = t[w]
            L.append(f"| {w} | {_f(x['median_red_null'])} | {_f(x['median_red_tier'])} | {_f(x['median_drop'])} | "
                     f"{_f(x['median_sd_red_noise'])} | {_f(x['frac_drop_gt_2sd'], 2)} |")
        r = t["ringdown"]
        L.append(f"\nRingdown window, continuation removed: median red_nocont = {_f(r['median_red_nocont'])}; "
                 f"median (red_nocont - red_tier) = {_f(r['median_drop_vs_nocont'], 4)}; "
                 f"median continuation matched-filter S/N = {_f(r['median_cont_snr'], 2)}; "
                 f"fraction of events with continuation S/N > 3 = {_f(r['frac_cont_snr_gt_3'], 2)}\n")
        L.append("| SNR bin | n | full: red_null | full: red_tier | ringdown: red_null | ringdown: red_nocont | "
                 "ringdown: red_tier | median continuation S/N |")
        L.append("|---|---|---|---|---|---|---|---|")
        for name_, b in t["by_snr"].items():
            L.append(f"| {name_} | {b['n']} | {_f(b['full_imr_median_red_null'])} | {_f(b['full_imr_median_red_tier'])} | "
                     f"{_f(b['ringdown_median_red_null'])} | {_f(b['ringdown_median_red_nocont'])} | "
                     f"{_f(b['ringdown_median_red_tier'])} | {_f(b['ringdown_median_cont_snr'], 2)} |")
        L.append("")
    L.append("Reading guide: if `red_null` (ringdown) is not clearly above `red_tier` and the continuation S/N is "
             "below ~3 for most events, then a reduced chi^2 of ~1 in that window cannot by itself show that the "
             "model accounts for the ringdown signal; the claim should then rest on the inter-detector residual "
             "correlation and the paired Delta-chi^2 only.\n")
    path.write_text("\n".join(L), encoding="utf-8")


# ------------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser(description="Read-only no-template baseline for the K-Protocol reduced chi^2.")
    ap.add_argument("--engine", default=str(BASE_DIR / "2_run_engine.py"))
    ap.add_argument("--raw-dir", default=str(BASE_DIR / "01_raw_strain"))
    ap.add_argument("--pred-dir", default=str(BASE_DIR / "03_predictions_targeted"),
                    help="used only to pick the CLEAN_BBH events and to cross-check stored values")
    ap.add_argument("--out-dir", default=str(BASE_DIR / "07_null_baseline"))
    ap.add_argument("--events", default="", help="comma-separated event-name prefixes (default: all CLEAN_BBH)")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    E = load_core_engine(Path(args.engine))
    try:
        sha_now = E.compute_self_sha256()
        sums = (BASE_DIR / "SHA256SUMS.txt")
        sha_ref = sums.read_text(encoding="utf-8").split()[0] if sums.is_file() else None
        print(f" Engine SHA-256: {sha_now}  [{'MATCHES SHA256SUMS.txt' if sha_ref == sha_now else 'DOES NOT MATCH / no SHA file'}]")
    except Exception as exc:  # informational only
        print(f" (could not check engine SHA: {exc})")
    instrument_engine(E)

    raw_dir = Path(args.raw_dir).resolve()
    pred_dir = Path(args.pred_dir).resolve()
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    groups, _corrupt = E.discover_event_groups(raw_dir)
    manifest = E.load_input_manifest(raw_dir)
    clean: Optional[set] = None
    tpath = pred_dir / "triage_log.json"
    if tpath.is_file():
        clean = {t["event"] for t in json.loads(tpath.read_text(encoding="utf-8")) if t.get("status") == "CLEAN_BBH"}
    if clean is not None:
        groups = [g for g in groups if g["event"] in clean]
    if args.events:
        toks = [t.strip().upper() for t in args.events.split(",") if t.strip()]
        groups = [g for g in groups if any(g["event"].upper().startswith(t) for t in toks)]
    if args.limit > 0:
        groups = groups[: args.limit]
    print(f" Events to analyse: {len(groups)}  (raw dir: {raw_dir})")

    all_rows: List[Dict[str, Any]] = []
    t0 = time.perf_counter()
    for i, grp in enumerate(groups, start=1):
        t1 = time.perf_counter()
        try:
            res = run_event(E, grp, manifest, pred_dir if pred_dir.is_dir() else None)
        except Exception as exc:
            print(f"  [{i:3d}/{len(groups)}] {grp['event']:<20} ERROR: {exc}", flush=True)
            continue
        if not res["rows"]:
            print(f"  [{i:3d}/{len(groups)}] {grp['event']:<20} -> {res['status']} (skipped)", flush=True)
            continue
        all_rows.extend(res["rows"])
        z = next(r for r in res["rows"] if r["tier"] == "zeta")
        print(
            f"  [{i:3d}/{len(groups)}] {grp['event']:<20} SNR={z['snr']:5.1f} | full: null={z['full_imr_red_null']:.3f} "
            f"tier={z['full_imr_red_tier']:.3f} | ringdown: null={z['ringdown_red_null']:.3f} "
            f"nocont={z['ringdown_red_nocont']:.3f} tier={z['ringdown_red_tier']:.3f} "
            f"(sd {z['ringdown_sd_red']:.3f}) | repro={z['repro_vs_engine']:+.4f} ({time.perf_counter() - t1:.1f}s)",
            flush=True,
        )

    if not all_rows:
        print(" No events produced output.")
        return
    keys = list(all_rows[0].keys())
    with open(out_dir / "null_baseline_per_event.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(all_rows)
    summ = summarize(all_rows)
    summ["script_version"] = SCRIPT_VERSION
    summ["elapsed_sec"] = round(time.perf_counter() - t0, 1)
    (out_dir / "null_baseline_summary.json").write_text(json.dumps(summ, indent=2), encoding="utf-8")
    write_markdown(out_dir / "null_baseline_summary.md", summ)
    print("-" * 100)
    print(f" Done: {summ['n_events']} events in {summ['elapsed_sec']} s. Max |repro diff| vs engine: "
          f"{summ['max_abs_repro_diff_vs_engine']}")
    print(f" Outputs: {out_dir}")


if __name__ == "__main__":
    main()
