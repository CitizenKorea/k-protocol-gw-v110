#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
6_diag_chi_profile.py
================================================================================
K-Protocol (1.0.0) — READ-ONLY diagnostic: chi_eff / eta / Mc likelihood profile.
================================================================================
Question answered: is the engine's systematic chi_eff ~ -0.35 (and the correlated ~-10% Mc_det
bias) a genuine likelihood preference of the template, or an artefact of the staged search
(chi_eff frozen at eta = 0.242, prior, grid)?

For each selected event it runs the engine's own targeted search once, then evaluates the
delay-consistent network rho^2 on a full (chi_eff x eta x Mc) grid, maximised over Mc and time:

    P(chi, eta) = max_{Mc, t} rho2_net(Mc, eta, chi)

and prints P(chi) for several eta, the argmax, and Delta rho^2 relative to chi = 0 (and relative to
the official LVK chi_eff if given on the command line). Nothing is written to 03_predictions*/ and no
file of the sealed engine is modified.

Usage:
  py 6_diag_chi_profile.py --events GW150914,GW170104,GW170823,GW200129,GW200224
  py 6_diag_chi_profile.py --events GW150914 --lvk-chi 0.0 --quick
================================================================================
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np

BASE_DIR = Path(__file__).resolve().parent
PROTOCOL_VERSION = "1.0.0"


def load_core_engine(engine_path: Path):
    spec = importlib.util.spec_from_file_location("k_protocol_core_engine", str(engine_path))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["k_protocol_core_engine"] = mod
    spec.loader.exec_module(mod)
    return mod


def chi_profile(
    E,
    cond_map: Dict[str, Dict[str, Any]],
    intr: Dict[str, Any],
    chi_grid: np.ndarray,
    eta_grid: List[float],
    mc_rel: np.ndarray,
) -> Dict[str, Any]:
    """Profile of the delay-consistent network rho^2 over (chi_eff, eta), maximised over Mc_det and time."""
    dets = list(cond_map.keys())
    fs = cond_map[dets[0]]["fs"]
    n_pts = cond_map[dets[0]]["n_pts"]
    freqs = cond_map[dets[0]]["freqs"]
    pk_ref = int(intr["pk_idx_map"][dets[0]])
    j0 = max(int(1.5 * fs), pk_ref - int(0.025 * fs))
    j1 = min(n_pts - int(1.5 * fs), pk_ref + int(0.025 * fs))
    scorer = E._DelayConsistentScorer(dets, fs, j0, j1, n_pts)
    mc0 = float(intr["mc_det"])
    mcs = np.clip(mc0 * mc_rel, 4.0, E.MC_BANK_MAX * 1.3)

    surf = np.full((len(eta_grid), len(chi_grid)), -np.inf)
    mc_at = np.zeros_like(surf)
    for ie, eta in enumerate(eta_grid):
        for ic, chi in enumerate(chi_grid):
            best, best_mc = -np.inf, mc0
            for mc in mcs:
                ht = E.build_imr_35pn_spin_template_1mpc(freqs, float(mc), eta=float(eta), chi_eff=float(chi))
                rho2_t, _s, _c, _z = E._rho2_all(cond_map, ht)
                sc = float(scorer.best(rho2_t)[0])
                if sc > best:
                    best, best_mc = sc, float(mc)
            surf[ie, ic] = best
            mc_at[ie, ic] = best_mc
    ie_b, ic_b = np.unravel_index(int(np.argmax(surf)), surf.shape)
    return {
        "chi_grid": [float(x) for x in chi_grid],
        "eta_grid": [float(x) for x in eta_grid],
        "rho2": surf.tolist(),
        "mc_at_max": mc_at.tolist(),
        "best_eta": float(eta_grid[ie_b]),
        "best_chi": float(chi_grid[ic_b]),
        "best_mc": float(mc_at[ie_b, ic_b]),
        "best_rho2": float(surf[ie_b, ic_b]),
        "engine_mc": mc0,
        "engine_eta": float(intr["eta"]),
        "engine_chi": float(intr["chi_eff"]),
    }


def print_profile(ev: str, prof: Dict[str, Any], lvk_chi: Optional[float]) -> None:
    chi = np.array(prof["chi_grid"])
    surf = np.array(prof["rho2"])
    best = prof["best_rho2"]
    print(f"\n== {ev}: engine (Mc={prof['engine_mc']:.2f}, eta={prof['engine_eta']:.3f}, chi={prof['engine_chi']:+.2f})"
          f"  | grid max rho2={best:.2f} at chi={prof['best_chi']:+.2f}, eta={prof['best_eta']:.3f}, Mc={prof['best_mc']:.2f}")
    print("   Delta rho2 = rho2(chi,eta) - grid max   (0 = best; more negative = disfavoured)")
    head = "   eta\\chi " + " ".join(f"{c:+5.1f}" for c in chi)
    print(head)
    for ie, eta in enumerate(prof["eta_grid"]):
        print(f"   {eta:6.3f}  " + " ".join(f"{surf[ie, ic] - best:+5.1f}" for ic in range(len(chi))))
    prof_chi = surf.max(axis=0) - best
    i0 = int(np.argmin(np.abs(chi - 0.0)))
    print(f"   profile over eta: argmax chi = {chi[int(np.argmax(prof_chi))]:+.2f} | Delta rho2 at chi=0: {prof_chi[i0]:+.2f}", end="")
    if lvk_chi is not None:
        il = int(np.argmin(np.abs(chi - lvk_chi)))
        print(f" | at LVK chi={lvk_chi:+.2f}: {prof_chi[il]:+.2f}", end="")
    width = chi[prof_chi > -2.0]
    print(f" | chi range within Delta rho2 > -2: [{width.min():+.2f}, {width.max():+.2f}]")


def run(raw_dir: Path, engine_path: Path, events: List[str], lvk_chi: Optional[float], quick: bool, out: Path,
        plunge_powers: Optional[List[float]] = None, etas: Optional[List[float]] = None) -> None:
    E = load_core_engine(engine_path)
    groups, _ = E.discover_event_groups(raw_dir)
    manifest = E.load_input_manifest(raw_dir)
    toks = [t.strip().upper() for t in events if t.strip()]
    groups = [g for g in groups if any(g["event"].upper().startswith(t) for t in toks)]
    chi_grid = np.round(np.arange(-0.7, 0.71, 0.1 if not quick else 0.2), 3)
    eta_grid = [0.20, 0.235, 0.25] if not quick else [0.235, 0.25]
    if etas:
        eta_grid = list(etas)
    pps = plunge_powers or [float(E.PLUNGE_POWER)]
    mc_rel = np.linspace(0.78, 1.30, 11 if not quick else 7)
    results = {}
    for g in groups:
        t0 = time.time()
        ref_gps, ref_src = E.resolve_reference_gps(g, manifest)
        seg_center = 0.5 * (float(g["overlap_start"]) + float(g["overlap_end"]))
        load_center = ref_gps if ref_gps is not None else seg_center
        cond = {}
        for d in g["detectors"]:
            cd = E.load_and_condition_detector(g["files"][d], load_center)
            if not cd.get("has_gap", True):
                cond[d] = cd
        if len(cond) < 2:
            print(f"[skip] {g['event']}: fewer than 2 usable detectors")
            continue
        nom, rad, _ps = E._search_prior(E.SEARCH_TARGETED if ref_gps is not None else E.SEARCH_BLIND,
                                        ref_gps, ref_src, seg_center)
        for pp in pps:
            E.PLUNGE_POWER = float(pp)          # diagnostic override, in-memory only
            intr = E.find_coherent_trigger_and_intrinsic(cond, nom, rad, True)
            prof = chi_profile(E, cond, intr, chi_grid, eta_grid, mc_rel)
            prof["plunge_power"] = float(pp)
            results[f"{g['event']}|p={pp:.4f}"] = prof
            print(f"\n#### PLUNGE_POWER = {pp:.4f}")
            print_profile(g["event"], prof, lvk_chi)
        print(f"   ({time.time() - t0:.1f} s)")
    if len(pps) > 1:
        print("\n=== SUMMARY: grid-max rho2 / chi / eta / Mc per PLUNGE_POWER (higher rho2 and chi near LVK = better) ===")
        for k, pr in results.items():
            print(f"  {k:32s} rho2={pr['best_rho2']:8.2f}  chi={pr['best_chi']:+.2f}  eta={pr['best_eta']:.3f}  Mc={pr['best_mc']:.2f}  (engine search: Mc={pr['engine_mc']:.2f} eta={pr['engine_eta']:.3f} chi={pr['engine_chi']:+.2f})")
    out.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\nSaved {out}")


def main() -> None:
    ap = argparse.ArgumentParser(description="K-Protocol read-only chi_eff / eta likelihood-profile diagnostic")
    ap.add_argument("--events", required=True, help="Comma-separated event-name prefixes")
    ap.add_argument("--raw-dir", default=str(BASE_DIR / "01_raw_strain"))
    ap.add_argument("--engine", default=str(BASE_DIR / "2_run_engine.py"))
    ap.add_argument("--out", default=str(BASE_DIR / "chi_profile_diagnostic.json"))
    ap.add_argument("--lvk-chi", type=float, default=None, help="Official LVK chi_eff for the printed comparison")
    ap.add_argument("--plunge-powers", default=None, help="Comma list, e.g. 1.6667,2.0,2.6667,3.0 (diagnostic override)")
    ap.add_argument("--etas", default=None, help="Comma list of eta values, e.g. 0.095,0.14,0.235,0.25")
    ap.add_argument("--quick", action="store_true", help="Coarser grid (about 4x faster)")
    a = ap.parse_args()
    run(Path(a.raw_dir).resolve(), Path(a.engine).resolve(), a.events.split(","), a.lvk_chi, a.quick, Path(a.out).resolve(),
        [float(x) for x in a.plunge_powers.split(",")] if a.plunge_powers else None,
        [float(x) for x in a.etas.split(",")] if a.etas else None)


if __name__ == "__main__":
    main()
