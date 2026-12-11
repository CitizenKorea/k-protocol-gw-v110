#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
3_compare_ligo.py

K-Protocol (1.0.0) — Independent Offline LVK Catalog Benchmark & Pure-Noise Audit Verifier

Statistical design (auditor schema 3):
  * Section 2 is split: 2A cosmology-FREE observables (detector-frame masses, final spin, chi_eff,
    luminosity distance, SNR) are the fair accuracy test for every tier; 2B source-frame / redshift
    quantities depend on the cosmology that converts d_L to z. LVK values assume LCDM, so for the zeta
    tier a non-zero offset is EXPECTED by construction; 2B therefore also reports the expected
    LCDM->zeta offset (median tier C / tier A - 1 on the same events) and the bias after removing it.
  * Delta-chi2 is reported for three windows (ringdown [0,+30] ms with alpha locked on the inspiral =
    headline; full IMR; inspiral = null check).
  * Headline cohort = ALL_CLEAN_BBH (no outcome-conditioned filtering). TIME_LOCKED_CLEAN,
    STRICT_UNFLAGGED and IN_BAND_RINGDOWN are stratified diagnostics reported with N and % of ALL.
  * Delta-chi2 / sign / Wilcoxon results are descriptive; they need two-way injection calibration.
  * Targeted-mode time recovery is null by construction (search window = +/-1.25 s around reference).

Role in the 3-File Sealed Architecture:
  [1] 1_downloader.py   : Live GWOSC API v2 acquisition (`01_raw_strain/` + `02_ligo_official/`).
  [2] 2_run_engine.py   : 100% offline, SHA-256 sealed physics core (`03_predictions*`).
  [3] 3_compare_ligo.py : 100% offline benchmark auditor comparing `03_predictions*`
                          against `02_ligo_official/` -> `04_audit_reports/`.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import time
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats

PROTOCOL_NAME = "K-Protocol"
PROTOCOL_VERSION = "1.1.0"
AUDITOR_SCHEMA_VERSION = 3

BASE_DIR = Path(__file__).resolve().parent
DEFAULT_LIGO_DIR = BASE_DIR / "02_ligo_official"
DEFAULT_PRED_BLIND_DIR = BASE_DIR / "03_predictions"
DEFAULT_PRED_TARGETED_DIR = BASE_DIR / "03_predictions_targeted"
DEFAULT_REPORT_DIR = BASE_DIR / "04_audit_reports"
DEFAULT_SHA_FILE = BASE_DIR / "SHA256SUMS.txt"

TIME_LOCK_TOL_SEC = 1.5
GPS_PROXIMITY_MATCH_MAX_SEC = 16.0
IN_BAND_MC_DET_MIN_MSUN = 18.0

TIERS = ("ligo_emulator", "standard_gr_27fit", "pure_zeta_0fit")
TIER_LABELS = {
    "ligo_emulator": "Tier A (LIGO Emulator)",
    "standard_gr_27fit": "Tier B (Standard GR 27-Fit)",
    "pure_zeta_0fit": "Tier C (Pure Zeta 0-Fit)",
}

BENCHMARK_PARAMETERS: Tuple[Tuple[str, str, bool], ...] = (
    ("chirp_mass_source", "M_sun", True),
    ("total_mass_source", "M_sun", True),
    ("final_mass_source", "M_sun", True),
    ("mass_1_source", "M_sun", True),
    ("mass_2_source", "M_sun", True),
    ("chirp_mass", "M_sun", True),
    ("final_mass", "M_sun", True),
    ("final_spin", "", True),
    ("chi_eff", "", False),
    ("luminosity_distance", "Mpc", True),
    ("redshift", "", True),
    ("network_matched_filter_snr", "", True),
)

COSMOLOGY_DEPENDENT = {
    "chirp_mass_source", "total_mass_source", "final_mass_source", "mass_1_source", "mass_2_source", "redshift",
}
SECTION_2A_ORDER = ("chirp_mass", "final_mass", "final_spin", "chi_eff", "luminosity_distance", "network_matched_filter_snr")


def param_section(name: str) -> str:
    return "2B_cosmology_dependent" if name in COSMOLOGY_DEPENDENT else "2A_cosmology_free"


GWOSC_PARAM_ALIASES: Dict[str, Tuple[str, ...]] = {
    "chirp_mass_source": ("chirp_mass_source", "mc_source"),
    "total_mass_source": ("total_mass_source", "mtotal_source", "total_mass_src"),
    "final_mass_source": ("final_mass_source", "mf_source", "remnant_mass_source"),
    "mass_1_source": ("mass_1_source", "m1_source"),
    "mass_2_source": ("mass_2_source", "m2_source"),
    "chirp_mass": ("chirp_mass", "chirp_mass_detector", "mc_det"),
    "final_mass": ("final_mass", "final_mass_detector", "mf_det"),
    "final_spin": ("final_spin", "af", "a_final", "remnant_spin", "chi_f"),
    "chi_eff": ("chi_eff", "effective_spin"),
    "chi_p": ("chi_p", "precessing_spin"),
    "luminosity_distance": ("luminosity_distance", "dl", "distance"),
    "redshift": ("redshift", "z"),
    "network_matched_filter_snr": (
        "network_matched_filter_snr",
        "network_snr",
        "matched_filter_snr",
        "snr",
    ),
}


def atomic_write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False)
    os.replace(tmp, path)


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        f.write(text)
    os.replace(tmp, path)


def atomic_write_csv(
    path: Path,
    rows: List[Dict[str, Any]],
    fieldnames: Optional[Sequence[str]] = None,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows and not fieldnames:
        if path.is_file():
            path.unlink()
        return
    if fieldnames is not None:
        cols = list(fieldnames)
    else:  # union of keys over ALL rows, first-seen order (no silently dropped columns)
        cols = []
        seen: set = set()
        for r in rows:
            for k in r:
                if k not in seen:
                    seen.add(k)
                    cols.append(k)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        writer.writeheader()
        for r in rows:
            writer.writerow(r)
    os.replace(tmp, path)


def sha256_of_file(path: Path) -> Optional[str]:
    if not path.is_file():
        return None
    h = hashlib.sha256()
    try:
        with open(path, "rb") as f:
            for chunk in iter(lambda: f.read(1024 * 1024), b""):
                h.update(chunk)
        return h.hexdigest()
    except OSError:
        return None


def canonical_event_name(raw_name: str) -> str:
    return re.sub(r"-v\d+$", "", str(raw_name).strip())


def _coerce_float(val: Any) -> Optional[float]:
    if val is None or isinstance(val, bool):
        return None
    try:
        f = float(val)
        return f if math.isfinite(f) else None
    except (TypeError, ValueError):
        return None


def verify_engine_seal(
    sha_file: Path,
    engine_path: Path,
    pred_hashes: Iterable[str],
) -> Dict[str, Any]:
    recorded_hash: Optional[str] = None
    if sha_file.is_file():
        for line in sha_file.read_text(encoding="utf-8", errors="ignore").splitlines():
            parts = line.strip().split()
            if len(parts) >= 2 and parts[-1] == engine_path.name:
                recorded_hash = parts[0]
                break

    disk_hash = sha256_of_file(engine_path)
    unique_pred_hashes = sorted({h for h in pred_hashes if h})
    seal_matches_disk = (
        recorded_hash is not None and disk_hash is not None and recorded_hash == disk_hash
    )
    single_pred_hash = len(unique_pred_hashes) == 1
    preds_match_seal = (
        single_pred_hash and recorded_hash is not None and unique_pred_hashes[0] == recorded_hash
    )

    if preds_match_seal and seal_matches_disk:
        verdict = "SEAL_VERIFIED_END_TO_END"
    elif single_pred_hash and disk_hash == unique_pred_hashes[0] and recorded_hash is None:
        verdict = "ENGINE_MATCHES_PREDICTIONS_NO_SEAL_FILE"
    elif len(unique_pred_hashes) > 1:
        verdict = "MIXED_ENGINE_HASHES_IN_PREDICTIONS"
    elif recorded_hash is not None and single_pred_hash and unique_pred_hashes[0] != recorded_hash:
        verdict = "STALE_PREDICTIONS_DIFF_FROM_SEAL"
    else:
        verdict = "UNVERIFIED_PARTIAL_ARTIFACTS"

    return {
        "verdict": verdict,
        "sha256sums_recorded": recorded_hash,
        "engine_on_disk_sha256": disk_hash,
        "prediction_engine_sha256_set": unique_pred_hashes,
        "seal_matches_disk": seal_matches_disk,
        "predictions_single_hash": single_pred_hash,
        "predictions_match_seal": preds_match_seal,
    }


def _extract_param_entry(raw: Any) -> Optional[Dict[str, Any]]:
    if isinstance(raw, (int, float)) and not isinstance(raw, bool):
        b = _coerce_float(raw)
        if b is None:
            return None
        return {
            "best": b,
            "lower_error": None,
            "upper_error": None,
            "ci_low": None,
            "ci_high": None,
            "unit": "",
        }
    if not isinstance(raw, dict):
        return None

    best = None
    for k in ("best", "median", "value", "p50", "point_estimate"):
        if k in raw:
            best = _coerce_float(raw.get(k))
            if best is not None:
                break
    if best is None:
        return None

    unit = str(raw.get("unit") or "")
    lo_raw = None
    hi_raw = None
    for k in ("lower_error", "err_minus", "minus_error", "error_low"):
        if k in raw:
            lo_raw = _coerce_float(raw.get(k))
            if lo_raw is not None:
                break
    for k in ("upper_error", "err_plus", "plus_error", "error_high"):
        if k in raw:
            hi_raw = _coerce_float(raw.get(k))
            if hi_raw is not None:
                break

    ci_low = ci_high = lo_err = hi_err = None
    if lo_raw is not None and hi_raw is not None:
        lo_mag, hi_mag = abs(lo_raw), abs(hi_raw)
        lo_err, hi_err = -lo_mag, +hi_mag
        ci_low, ci_high = best - lo_mag, best + hi_mag
    else:
        p_lo = _coerce_float(raw.get("p05") if "p05" in raw else raw.get("ci_low"))
        p_hi = _coerce_float(raw.get("p95") if "p95" in raw else raw.get("ci_high"))
        if p_lo is not None and p_hi is not None and p_lo <= best <= p_hi:
            ci_low, ci_high = p_lo, p_hi
            lo_err, hi_err = p_lo - best, p_hi - best

    return {
        "best": best,
        "lower_error": lo_err,
        "upper_error": hi_err,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "unit": unit,
    }


def _harvest_param_container(
    container: Any,
    target_map: Dict[str, Dict[str, Any]],
    overwrite: bool = False,
) -> None:
    if isinstance(container, list):
        for item in container:
            if not isinstance(item, dict):
                continue
            pname = item.get("name") or item.get("parameter") or item.get("parameter_name")
            if not pname:
                continue
            key = str(pname).strip()
            parsed = _extract_param_entry(item)
            if parsed is not None:
                if overwrite or key not in target_map or (
                    target_map[key].get("ci_low") is None and parsed.get("ci_low") is not None
                ):
                    target_map[key] = parsed
    elif isinstance(container, dict):
        if ("name" in container or "parameter" in container) and (
            "best" in container or "value" in container
        ):
            _harvest_param_container([container], target_map, overwrite=overwrite)
            return
        for k, v in container.items():
            parsed = _extract_param_entry(v)
            if parsed is not None:
                key = str(k).strip()
                if overwrite or key not in target_map or (
                    target_map[key].get("ci_low") is None and parsed.get("ci_low") is not None
                ):
                    target_map[key] = parsed


def parse_official_ligo_record(path: Path) -> Optional[Dict[str, Any]]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if not isinstance(data, dict):
        return None

    raw_name = str(data.get("event") or data.get("name") or data.get("commonName") or path.stem)
    ev_id = canonical_event_name(raw_name)
    m_ver = re.search(r"-v(\d+)$", raw_name.strip()) or re.search(r"-v(\d+)$", path.stem)
    version = int(m_ver.group(1)) if m_ver else (int(data["version"]) if isinstance(data.get("version"), int) else 0)
    detail = (
        data.get("event_version_detail")
        if isinstance(data.get("event_version_detail"), dict)
        else data
    )
    gps = _coerce_float(data.get("gps"))
    if gps is None and isinstance(detail, dict):
        gps = _coerce_float(detail.get("gps") or detail.get("GPS"))

    catalog = str(
        data.get("catalog")
        or (detail.get("catalog") if isinstance(detail, dict) else "")
        or "UNKNOWN"
    )
    short_name = str(
        data.get("shortName")
        or (detail.get("shortName") if isinstance(detail, dict) else "")
        or ev_id
    )

    raw_params: Dict[str, Dict[str, Any]] = {}
    pe_waveform_used = "default_parameters"

    if isinstance(detail, dict):
        for dp_key in ("default_parameters", "parameters"):
            if dp_key in detail:
                _harvest_param_container(detail[dp_key], raw_params, overwrite=False)

    psets = data.get("parameter_sets")
    if isinstance(psets, list) and psets:
        has_nested = any(
            isinstance(s, dict) and ("parameters" in s or "data" in s) for s in psets
        )
        if has_nested:
            def _pref_rank(s: Dict[str, Any]) -> Tuple[int, int]:
                is_pref = bool(s.get("is_preferred") or s.get("preferred"))
                wf = str(
                    s.get("name") or s.get("waveform_family") or s.get("pipeline") or ""
                ).upper()
                is_comb = any(tok in wf for tok in ("COMBINED", "MIXED", "XPHM", "XO4A"))
                return (1 if is_pref else 0, 1 if is_comb else 0)

            valid_sets = [s for s in psets if isinstance(s, dict)]
            valid_sets.sort(key=_pref_rank)
            for s in valid_sets:
                inner = s.get("parameters") if "parameters" in s else s.get("data")
                is_top = s is valid_sets[-1]
                _harvest_param_container(inner, raw_params, overwrite=is_top)
                if is_top:
                    wf_lbl = s.get("name") or s.get("waveform_family") or s.get("pe_set")
                    if wf_lbl:
                        pe_waveform_used = str(wf_lbl)
        else:
            non_pref = [
                r for r in psets
                if isinstance(r, dict) and not (r.get("is_preferred") or r.get("preferred"))
            ]
            pref = [
                r for r in psets
                if isinstance(r, dict) and (r.get("is_preferred") or r.get("preferred"))
            ]
            _harvest_param_container(non_pref, raw_params, overwrite=False)
            if pref:
                _harvest_param_container(pref, raw_params, overwrite=True)
                wf_lbl = (
                    pref[0].get("waveform_family")
                    or pref[0].get("pe_set")
                    or pref[0].get("pipeline")
                )
                if wf_lbl:
                    pe_waveform_used = str(wf_lbl)

    canonical_params: Dict[str, Dict[str, Any]] = {}
    raw_lower = {k.lower(): v for k, v in raw_params.items()}
    for canon_name, aliases in GWOSC_PARAM_ALIASES.items():
        for al in aliases:
            v = raw_params.get(al) or raw_lower.get(al.lower())
            if v is not None:
                canonical_params[canon_name] = {**v, "source": "gwosc_direct"}
                break

    if "total_mass_source" not in canonical_params:
        m1 = canonical_params.get("mass_1_source")
        m2 = canonical_params.get("mass_2_source")
        if m1 is not None and m2 is not None:
            b_tot = m1["best"] + m2["best"]
            ci_lo = ci_hi = lo_e = hi_e = None
            if m1["lower_error"] is not None and m2["lower_error"] is not None:
                lo_mag = math.hypot(m1["lower_error"], m2["lower_error"])
                hi_mag = math.hypot(m1["upper_error"] or 0.0, m2["upper_error"] or 0.0)
                lo_e, hi_e = -lo_mag, +hi_mag
                ci_lo, ci_hi = b_tot - lo_mag, b_tot + hi_mag
            canonical_params["total_mass_source"] = {
                "best": b_tot,
                "lower_error": lo_e,
                "upper_error": hi_e,
                "ci_low": ci_lo,
                "ci_high": ci_hi,
                "unit": "M_sun",
                "source": "derived_m1_plus_m2",
            }

    z_rec = canonical_params.get("redshift")
    if z_rec is not None and z_rec["best"] > -0.5:
        opz = 1.0 + z_rec["best"]
        opz_lo = 1.0 + (z_rec["ci_low"] if z_rec["ci_low"] is not None else z_rec["best"])
        opz_hi = 1.0 + (z_rec["ci_high"] if z_rec["ci_high"] is not None else z_rec["best"])
        for det_k, src_k in (
            ("chirp_mass", "chirp_mass_source"),
            ("final_mass", "final_mass_source"),
        ):
            if det_k not in canonical_params and src_k in canonical_params:
                ms = canonical_params[src_k]
                b_det = ms["best"] * opz
                ci_lo = ci_hi = lo_e = hi_e = None
                if ms["ci_low"] is not None and ms["ci_high"] is not None:
                    ci_lo = ms["ci_low"] * opz_lo
                    ci_hi = ms["ci_high"] * opz_hi
                    lo_e, hi_e = ci_lo - b_det, ci_hi - b_det
                canonical_params[det_k] = {
                    "best": b_det,
                    "lower_error": lo_e,
                    "upper_error": hi_e,
                    "ci_low": ci_lo,
                    "ci_high": ci_hi,
                    "unit": "M_sun",
                    "source": "derived_opz",
                }

    if gps is None:
        gt = raw_lower.get("geocent_time") or raw_lower.get("gps")
        if gt is not None:
            gps = gt["best"]

    return {
        "event": ev_id,
        "version": version,
        "shortName": short_name,
        "catalog": catalog,
        "gps": gps,
        "has_pe": bool(canonical_params),
        "pe_waveform": pe_waveform_used,
        "parameters": canonical_params,
    }


def load_official_catalog_directory(ligo_dir: Path) -> Dict[str, Dict[str, Any]]:
    records: Dict[str, Dict[str, Any]] = {}
    if not ligo_dir.is_dir():
        return records
    for p in sorted(ligo_dir.glob("*.json")):
        if p.name.startswith("."):
            continue
        rec = parse_official_ligo_record(p)
        if rec is None:
            continue
        rec["_file"] = p.name
        prev = records.get(rec["event"])
        # several catalog versions of one event: keep the highest version number
        if prev is None or (rec["version"], p.name) > (prev.get("version", 0), prev.get("_file", "")):
            records[rec["event"]] = rec
    return records


def load_predictions_bundle(pred_dir: Path) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    all_json = pred_dir / "all_predictions.json"
    triage_json = pred_dir / "triage_log.json"
    preds: List[Dict[str, Any]] = []
    triage: List[Dict[str, Any]] = []

    loaded_aggregate = False
    if all_json.is_file():
        try:
            data = json.loads(all_json.read_text(encoding="utf-8"))
            if isinstance(data, list):
                preds = [r for r in data if isinstance(r, dict)]
                loaded_aggregate = True
        except (OSError, ValueError):
            print(f"[!] `{all_json}` is unreadable/corrupt; falling back to per-event JSONs.")

    if not loaded_aggregate and (pred_dir / "events").is_dir():
        for jf in sorted((pred_dir / "events").glob("*.json")):
            try:
                d = json.loads(jf.read_text(encoding="utf-8"))
                if isinstance(d, dict) and d.get("status") == "CLEAN_BBH":
                    preds.append(d)
            except (OSError, ValueError):
                continue

    if triage_json.is_file():
        try:
            tdata = json.loads(triage_json.read_text(encoding="utf-8"))
            if isinstance(tdata, list):
                triage = [r for r in tdata if isinstance(r, dict)]
        except (OSError, ValueError):
            print(f"[!] `{triage_json}` is unreadable/corrupt; triage breakdown unavailable.")

    return preds, triage


def _external_anchor(p: Dict[str, Any]) -> Tuple[Optional[float], str]:
    """
    External / file-derived reference time only (never the engine's own trigger):
    `search.reference_gps` (header / manifest / event-name timestamp) -> `BLIND_GPS_<gps>` file name.
    """
    a = _coerce_float((p.get("search") or {}).get("reference_gps"))
    if a is not None:
        return a, "reference_gps"
    ev = str(p.get("event", ""))
    if ev.startswith("BLIND_GPS_"):
        try:
            return float(ev.split("_")[-1]), "blind_gps_filename"
        except ValueError:
            pass
    return None, "none"


def match_predictions_to_official(
    preds: List[Dict[str, Any]],
    official_map: Dict[str, Dict[str, Any]],
) -> List[Tuple[Dict[str, Any], Optional[Dict[str, Any]], str]]:
    """
    1) exact canonical name; 2) globally optimal-greedy 1:1 GPS proximity matching (all candidate
    pairs sorted by |dt| ascending, so the result does not depend on prediction order), anchored
    only on external reference times.
    """
    claimed: set[str] = set()
    matched: Dict[int, Tuple[Dict[str, Any], str]] = {}

    for idx, p in enumerate(preds):
        ev = canonical_event_name(p.get("event", ""))
        if ev in official_map and ev not in claimed:
            matched[idx] = (official_map[ev], "exact_name")
            claimed.add(ev)

    off_with_gps = [
        rec for eid, rec in official_map.items()
        if eid not in claimed and rec.get("gps") is not None
    ]
    cands: List[Tuple[float, int, str, str]] = []
    for idx, p in enumerate(preds):
        if idx in matched:
            continue
        anchor, a_src = _external_anchor(p)
        if anchor is None:
            continue
        for cand in off_with_gps:
            dt = abs(float(cand["gps"]) - anchor)
            if dt <= GPS_PROXIMITY_MATCH_MAX_SEC:
                cands.append((dt, idx, cand["event"], a_src))
    cands.sort(key=lambda t: (t[0], t[1], t[2]))
    for dt, idx, oev, a_src in cands:
        if idx in matched or oev in claimed:
            continue
        matched[idx] = (official_map[oev], f"gps_proximity_{dt:.2f}s_{a_src}")
        claimed.add(oev)

    return [
        (p, matched[i][0], matched[i][1]) if i in matched else (p, None, "unmatched")
        for i, p in enumerate(preds)
    ]


def _safe_p_wilcoxon(diffs: np.ndarray) -> Optional[float]:
    nz = diffs[np.abs(diffs) > 1e-12]
    if nz.size < 5:
        return None
    try:
        return float(stats.wilcoxon(nz, alternative="two-sided", zero_method="wilcox").pvalue)
    except Exception:
        return None


def _safe_p_sign_test(n_pos: int, n_neg: int) -> Optional[float]:
    if n_pos + n_neg < 1:
        return None
    try:
        return float(stats.binomtest(n_pos, n_pos + n_neg, p=0.5, alternative="two-sided").pvalue)
    except Exception:
        return None


def compute_parameter_metrics_for_cohort(
    cohort_pairs: List[Tuple[Dict[str, Any], Optional[Dict[str, Any]], str]],
) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    for param_name, unit, allow_rel in BENCHMARK_PARAMETERS:
        for tier_key in TIERS:
            preds_arr: List[float] = []
            offs_arr: List[float] = []
            ratio_c_over_a: List[float] = []
            in_ci_flags: List[bool] = []
            z90_scores: List[float] = []

            for pred, off, _m in cohort_pairs:
                if off is None or not off.get("has_pe"):
                    continue
                off_p = off["parameters"].get(param_name)
                if off_p is None:
                    continue
                t_by = ((pred.get("tiers") or {}).get(tier_key) or {}).get("by_name") or {}
                p_val = _coerce_float(t_by.get(param_name))
                o_val = _coerce_float(off_p.get("best"))
                if p_val is None or o_val is None:
                    continue

                preds_arr.append(p_val)
                offs_arr.append(o_val)
                a_by = ((pred.get("tiers") or {}).get("ligo_emulator") or {}).get("by_name") or {}
                a_val = _coerce_float(a_by.get(param_name))
                if a_val is not None and abs(a_val) > 1e-9:
                    ratio_c_over_a.append(p_val / a_val - 1.0)

                ci_lo, ci_hi = off_p.get("ci_low"), off_p.get("ci_high")
                if ci_lo is not None and ci_hi is not None and ci_hi >= ci_lo:
                    in_ci_flags.append(bool(ci_lo <= p_val <= ci_hi))
                    hw = (ci_hi - o_val) if p_val >= o_val else (o_val - ci_lo)
                    if hw > 1e-12:
                        z90_scores.append(abs(p_val - o_val) / hw)

            n_eval = len(preds_arr)
            if n_eval == 0:
                continue

            pv = np.asarray(preds_arr, dtype=np.float64)
            ov = np.asarray(offs_arr, dtype=np.float64)
            diff = pv - ov
            abs_diff = np.abs(diff)

            med_ape = mape = med_rel_bias = None
            if allow_rel:
                valid = np.abs(ov) > 1e-6
                if np.any(valid):
                    rel = (pv[valid] - ov[valid]) / np.abs(ov[valid]) * 100.0
                    med_ape = round(float(np.median(np.abs(rel))), 2)
                    mape = round(float(np.mean(np.abs(rel))), 2)
                    med_rel_bias = round(float(np.median(rel)), 2)

            pearson_r = spearman_rho = None
            if n_eval >= 3 and np.std(pv) > 1e-12 and np.std(ov) > 1e-12:
                try:
                    pearson_r = round(float(np.corrcoef(pv, ov)[0, 1]), 4)
                    spearman_rho = round(float(stats.spearmanr(pv, ov).statistic), 4)
                except Exception:
                    pass

            exp_off = bias_after = None
            if (tier_key == "pure_zeta_0fit" and param_name in COSMOLOGY_DEPENDENT
                    and ratio_c_over_a and med_rel_bias is not None):
                exp_off = round(100.0 * float(np.median(ratio_c_over_a)), 2)
                bias_after = round(med_rel_bias - exp_off, 2)

            rows.append({
                "section": param_section(param_name),
                "expected_cosmology_offset_pct": exp_off,
                "bias_after_expected_offset_pct": bias_after,
                "parameter": param_name,
                "unit": unit,
                "tier": tier_key,
                "tier_label": TIER_LABELS[tier_key],
                "n_events": n_eval,
                "n_with_lvk_90ci": len(in_ci_flags),
                "in_lvk_90ci_pct": (
                    round(100.0 * sum(in_ci_flags) / len(in_ci_flags), 2) if in_ci_flags else None
                ),
                "median_norm_z90": round(float(np.median(z90_scores)), 3) if z90_scores else None,
                "med_ape_pct": med_ape,
                "mape_pct": mape,
                "median_rel_bias_pct": med_rel_bias,
                "median_abs_err": round(float(np.median(abs_diff)), 4),
                "mae": round(float(np.mean(abs_diff)), 4),
                "rmse": round(float(np.sqrt(np.mean(diff ** 2))), 4),
                "median_signed_err": round(float(np.median(diff)), 4),
                "pearson_r": pearson_r,
                "spearman_rho": spearman_rho,
            })
    return rows


F220_NOTE = (
    "f220_rel_dev_vs_blind is a band-consistency reference only: the 20 ms ringdown window has a "
    "spectral resolution of ~50 Hz, far wider than the 1-3 Hz difference between the tiers' f_220 "
    "predictions, so it cannot discriminate between tiers."
)
INTERPRETATION_NOTES = [
    "Paired delta-chi2 sums and the sign/Wilcoxon p-values are DESCRIPTIVE statistics of the paired "
    "residuals, not stand-alone physical evidence: the tiers share one inspiral/merger template and "
    "differ only in the ringdown continuation, so a systematic offset at the template-ringdown junction "
    "can favour one tier irrespective of the true physics, and events observed in the same epoch share "
    "noise features (not independent).",
    "A proper reading requires injection calibration in BOTH directions (GR-injected and zeta-injected "
    "signals) to measure the null offset of delta-chi2 before interpreting its sign on real data.",
    F220_NOTE,
    "The ringdown template starts at a fixed junction (default +1.5 ms after the template peak) with the "
    "tier's own QNM; starting the QNM at the peak is an unvalidated assumption and the offset (--rd-offset-ms) "
    "is a sensitivity parameter. Injection tests that use the same continuation as truth are partly circular.",
    "The paper's reading of a strongly NEGATIVE H1-L1 residual correlation as evidence is not a Gaussian-noise "
    "null criterion (null expectation ~0, bound = null_corr_95pct_bound); here only |r| inside that bound counts.",
    "Section 2B (source-frame, redshift) uses LVK LCDM values as reference; compare Tier C only after the "
    "expected cosmology offset is removed, and never score it as an error in 2A.",
]


def _is_legacy_record(ag: Dict[str, Any], az: Dict[str, Any]) -> bool:
    for d in (ag, az):
        if "bic" in d or "signal_power_extinction_pct" in d or d.get("ringdown_mode") == "legacy_data_fit":
            return True
    return False


def compute_pure_noise_paired_audit(preds: List[Dict[str, Any]]) -> Dict[str, Any]:
    if not preds:
        return {"n_events": 0}

    chi2_gr, chi2_zt, d_chi2 = [], [], []
    raw_r, res_gr, res_zt, null_b = [], [], [], []
    kurt_gr, kurt_zt, fdev_gr, fdev_zt = [], [], [], []
    conv_gr = conv_zt = 0
    n_legacy = n_missing_delta = n_used = 0

    for p in preds:
        pa = p.get("pure_noise_convergence_audit") or {}
        ag = pa.get("standard_gr_27fit") or {}
        az = pa.get("pure_zeta_0fit") or {}
        cv = pa.get("comparative_verdict") or {}

        # Legacy (legacy data-fit ringdown) records are NOT comparable between tiers: excluded.
        if _is_legacy_record(ag, az):
            n_legacy += 1
            continue
        n_used += 1

        cg = _coerce_float(ag.get("reduced_chi2_noise_ratio"))
        cz = _coerce_float(az.get("reduced_chi2_noise_ratio"))
        if cg is not None and cz is not None:
            chi2_gr.append(cg)
            chi2_zt.append(cz)

        dc = _coerce_float(cv.get("delta_chi2_gr_minus_zeta"))
        if dc is None:
            n_missing_delta += 1  # no reconstruction from reduced chi2: units would not match
        else:
            d_chi2.append(dc)

        rr = _coerce_float(az.get("raw_inter_detector_corr_r"))
        rg = _coerce_float(ag.get("residual_inter_detector_corr_r"))
        rz = _coerce_float(az.get("residual_inter_detector_corr_r"))
        nb = _coerce_float(az.get("null_corr_95pct_bound"))
        if rr is not None:
            raw_r.append(rr)
        if rg is not None:
            res_gr.append(rg)
        if rz is not None:
            res_zt.append(rz)
        if nb is not None:
            null_b.append(nb)

        kg = _coerce_float(ag.get("residual_kurtosis_pearson"))
        kz = _coerce_float(az.get("residual_kurtosis_pearson"))
        if kg is not None:
            kurt_gr.append(kg)
        if kz is not None:
            kurt_zt.append(kz)

        fg = _coerce_float(ag.get("f220_rel_dev_vs_blind"))
        fz = _coerce_float(az.get("f220_rel_dev_vs_blind"))
        if fg is not None and fz is not None:
            fdev_gr.append(abs(fg) * 100.0)
            fdev_zt.append(abs(fz) * 100.0)

        if cv.get("noise_floor_consistent_gr") is True:
            conv_gr += 1
        if cv.get("noise_floor_consistent_zeta", cv.get("zeta_noise_floor_converged")) is True:
            conv_zt += 1

    win_deltas: Dict[str, Any] = {}
    for key in ("delta_chi2_ringdown_gr_minus_zeta", "delta_chi2_full_imr_gr_minus_zeta",
                "delta_chi2_inspiral_gr_minus_zeta"):
        vals = []
        for p in preds:
            cvp = ((p.get("pure_noise_convergence_audit") or {}).get("comparative_verdict")) or {}
            v = _coerce_float(cvp.get(key))
            if v is not None:
                vals.append(v)
        if vals:
            va = np.asarray(vals, dtype=np.float64)
            npos, nneg = int(np.sum(va > 1e-9)), int(np.sum(va < -1e-9))
            win_deltas[key.replace("delta_chi2_", "").replace("_gr_minus_zeta", "")] = {
                "n": int(va.size), "sum": round(float(va.sum()), 4), "mean": round(float(va.mean()), 5),
                "median": round(float(np.median(va)), 5), "zeta_wins": npos, "gr_wins": nneg,
                "sign_test_two_sided_p": _safe_p_sign_test(npos, nneg), "wilcoxon_two_sided_p": _safe_p_wilcoxon(va),
            }

    d_arr = np.asarray(d_chi2, dtype=np.float64)
    n_zw = int(np.sum(d_arr > 1e-9))
    n_gw = int(np.sum(d_arr < -1e-9))
    n_tie = int(d_arr.size - n_zw - n_gw)

    rg_abs = np.abs(np.asarray(res_gr, dtype=np.float64))
    rz_abs = np.abs(np.asarray(res_zt, dtype=np.float64))
    nb_arr = np.asarray(null_b, dtype=np.float64)

    return {
        "n_events": len(preds),
        "n_events_used": n_used,
        "n_excluded_legacy_schema": n_legacy,
        "n_missing_delta_chi2": n_missing_delta,
        "legacy_schema_metrics_detected_and_ignored": n_legacy > 0,
        "noise_floor_converged_gr_count": conv_gr,
        "noise_floor_converged_zeta_count": conv_zt,
        "noise_floor_converged_zeta_pct": round(100.0 * conv_zt / n_used, 2) if n_used else None,
        "reduced_chi2_gr_median": round(float(np.median(chi2_gr)), 4) if chi2_gr else None,
        "reduced_chi2_zeta_median": round(float(np.median(chi2_zt)), 4) if chi2_zt else None,
        "window_deltas_gr_minus_zeta": win_deltas,
        "paired_delta_chi2_gr_minus_zeta": {
            "interpretation": "descriptive statistic only; see interpretation_notes (injection calibration required)",
            "sum": round(float(np.sum(d_arr)), 4) if d_arr.size else 0.0,
            "mean": round(float(np.mean(d_arr)), 5) if d_arr.size else None,
            "median": round(float(np.median(d_arr)), 5) if d_arr.size else None,
            "zeta_lower_rss_wins": n_zw,
            "gr_lower_rss_wins": n_gw,
            "ties": n_tie,
            "sign_test_two_sided_p": _safe_p_sign_test(n_zw, n_gw),
            "wilcoxon_two_sided_p": _safe_p_wilcoxon(d_arr),
        },
        "inter_detector_correlation": {
            "median_abs_raw_r": round(float(np.median(np.abs(raw_r))), 4) if raw_r else None,
            "median_abs_res_r_gr": round(float(np.median(rg_abs)), 4) if rg_abs.size else None,
            "median_abs_res_r_zeta": round(float(np.median(rz_abs)), 4) if rz_abs.size else None,
            "within_95pct_null_bound_zeta": (
                int(np.sum(rz_abs <= nb_arr))
                if (rz_abs.size == nb_arr.size and nb_arr.size > 0)
                else None
            ),
        },
        "residual_kurtosis_pearson": {
            "gr_median": round(float(np.median(kurt_gr)), 3) if kurt_gr else None,
            "zeta_median": round(float(np.median(kurt_zt)), 3) if kurt_zt else None,
        },
        "blind_ringdown_f220_rel_dev_pct": {
            "use": "band_consistency_reference_only",
            "note": F220_NOTE,
            "gr_median_abs_pct": round(float(np.median(fdev_gr)), 2) if fdev_gr else None,
            "zeta_median_abs_pct": round(float(np.median(fdev_zt)), 2) if fdev_zt else None,
        },
    }


def _resolve_timing_offset(pred: Dict[str, Any], off: Optional[Dict[str, Any]]) -> Optional[float]:
    p_gps = _coerce_float(pred.get("geocenter_gps"))
    if off is not None and off.get("gps") is not None and p_gps is not None:
        return p_gps - float(off["gps"])
    return _coerce_float((pred.get("search") or {}).get("trigger_offset_sec"))


def build_event_comparison_row(
    pred: Dict[str, Any],
    off: Optional[Dict[str, Any]],
    match_method: str,
) -> Dict[str, Any]:
    ta = ((pred.get("tiers") or {}).get("ligo_emulator") or {}).get("by_name") or {}
    tb = ((pred.get("tiers") or {}).get("standard_gr_27fit") or {}).get("by_name") or {}
    tc = ((pred.get("tiers") or {}).get("pure_zeta_0fit") or {}).get("by_name") or {}
    pa = pred.get("pure_noise_convergence_audit") or {}
    ag = pa.get("standard_gr_27fit") or {}
    az = pa.get("pure_zeta_0fit") or {}
    cv = pa.get("comparative_verdict") or {}
    se = pred.get("search") or {}
    qflags = pred.get("quality_flags") or []

    dt_off = _resolve_timing_offset(pred, off)
    row: Dict[str, Any] = {
        "event": pred.get("event"),
        "matched_lvk_event": off["event"] if off else "",
        "lvk_catalog": off["catalog"] if off else "",
        "lvk_pe_waveform": off["pe_waveform"] if off else "",
        "match_method": match_method,
        "search_mode": se.get("mode") or (pred.get("run_config") or {}).get("search_mode", "unknown"),
        "ringdown_mode": az.get("ringdown_mode") or (pred.get("run_config") or {}).get("ringdown_mode", "unknown"),
        "detectors": "+".join(pred.get("detectors") or []),
        "geocenter_gps_pred": pred.get("geocenter_gps"),
        "lvk_gps_official": off["gps"] if off else None,
        "dt_vs_lvk_sec": None if dt_off is None else round(dt_off, 4),
        "time_locked_1p5s": (abs(dt_off) <= TIME_LOCK_TOL_SEC) if dt_off is not None else None,
        "quality_flags": ";".join(qflags),
        "coherent_snr_pred": pred.get("coherent_network_snr"),
    }

    key_params = (
        ("Mc_src", "chirp_mass_source"),
        ("Mtot_src", "total_mass_source"),
        ("Mf_src", "final_mass_source"),
        ("Mc_det", "chirp_mass"),
        ("Mf_det", "final_mass"),
        ("chi_f", "final_spin"),
        ("chi_eff", "chi_eff"),
        ("dL_Mpc", "luminosity_distance"),
        ("z", "redshift"),
        ("SNR_net", "network_matched_filter_snr"),
    )
    for lbl, pk in key_params:
        op = off["parameters"].get(pk) if (off and off.get("has_pe")) else None
        row[f"LVK_{lbl}"] = round(op["best"], 4) if op else None
        row[f"LVK_{lbl}_ci90_lo"] = round(op["ci_low"], 4) if (op and op["ci_low"] is not None) else None
        row[f"LVK_{lbl}_ci90_hi"] = round(op["ci_high"], 4) if (op and op["ci_high"] is not None) else None
        row[f"TierA_{lbl}"] = ta.get(pk)
        row[f"TierB_GR27_{lbl}"] = tb.get(pk)
        row[f"TierC_Zeta0_{lbl}"] = tc.get(pk)
        if op and op["ci_low"] is not None and op["ci_high"] is not None:
            for t_lbl, t_d in (("TierA", ta), ("TierB", tb), ("TierC", tc)):
                tv = _coerce_float(t_d.get(pk))
                row[f"{t_lbl}_{lbl}_in_ci90"] = (
                    bool(op["ci_low"] <= tv <= op["ci_high"]) if tv is not None else None
                )

    row["GR_reduced_chi2"] = ag.get("reduced_chi2_noise_ratio")
    row["Zeta_reduced_chi2"] = az.get("reduced_chi2_noise_ratio")
    row["delta_chi2_gr_minus_zeta"] = cv.get("delta_chi2_gr_minus_zeta")
    row["raw_inter_det_corr_r"] = az.get("raw_inter_detector_corr_r")
    row["GR_res_inter_det_corr_r"] = ag.get("residual_inter_detector_corr_r")
    row["Zeta_res_inter_det_corr_r"] = az.get("residual_inter_detector_corr_r")
    row["f_blind_ringdown_hz"] = az.get("f_blind_ringdown_hz")
    row["GR_f220_pred_hz"] = ag.get("f220_pred_hz")
    row["Zeta_f220_pred_hz"] = az.get("f220_pred_hz")
    row["noise_floor_converged_zeta"] = cv.get(
        "noise_floor_consistent_zeta", cv.get("zeta_noise_floor_converged")
    )
    return row


def _fmt(v: Any, spec: str = "") -> str:
    if v is None:
        return "n/a"
    return format(v, spec) if spec else str(v)


def _param_table_lines(rows: List[Dict[str, Any]], only: Optional[Sequence[str]] = None) -> List[str]:
    out = [
        "| Parameter | Tier | N | In LVK 90% CI | MedAPE (%) | Med Bias (%) | Med Abs Err | RMSE | Spearman rho |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in rows:
        if only is not None and r["parameter"] not in only:
            continue
        ci_s = "n/a" if r["in_lvk_90ci_pct"] is None else f"{r['in_lvk_90ci_pct']:.1f}%"
        ap_s = "n/a" if r["med_ape_pct"] is None else f"{r['med_ape_pct']:.2f}%"
        bi_s = "n/a" if r["median_rel_bias_pct"] is None else f"{r['median_rel_bias_pct']:+.2f}%"
        rh_s = "n/a" if r["spearman_rho"] is None else f"{r['spearman_rho']:.3f}"
        out.append(
            f"| `{r['parameter']}` | {r['tier_label']} | {r['n_events']} | {ci_s} | "
            f"{ap_s} | {bi_s} | {r['median_abs_err']} | {r['rmse']} | {rh_s} |"
        )
    return out


def render_markdown_report(rep: Dict[str, Any]) -> str:
    mode = rep["mode_tag"].upper()
    prov = rep["cryptographic_provenance"]
    tm = rep["merger_time_recovery"]
    cc = rep["config_consistency"]
    if tm.get("recovery_rate_pct") is None:
        rec_txt = f"`null` (`{tm.get('note', 'n/a')}`)"
    else:
        rec_txt = (
            f"`{tm['events_recovered_within_tol']} / {tm['events_with_reference_gps']}` "
            f"(`{tm['recovery_rate_pct']}%`)"
        )
    qf = rep["quality_flag_counts"]
    lines = [
        f"# {PROTOCOL_NAME} ({rep['protocol_version']}) — Independent LVK Benchmark & Pure-Noise Audit (`{mode}`)",
        "",
        f"- **Generated (UTC)**: `{rep['generated_utc']}`",
        f"- **Predictions Source**: `{rep['predictions_dir']}`",
        f"- **Official LVK Records Loaded**: `{rep['official_catalog_records_loaded']}` (`{rep['official_records_with_pe']}` with PE)",
        f"- **Cryptographic Seal Verdict**: **`{prov['verdict']}`**",
        f"- **Triage Breakdown**: `{json.dumps(rep['triage_breakdown'], ensure_ascii=False)}`",
        f"- **Quality Flags**: `{json.dumps(qf, ensure_ascii=False) if qf else 'None'}`",
        f"- **Merger-Time Recovery (`|dt| <= {tm['tolerance_sec']} s`)**: {rec_txt} | "
        f"Median `|dt|` on hits: `{tm['median_abs_timing_error_ms_on_hits']} ms`",
        f"- **Headline cohort**: `{rep['headline_cohort']}` (unfiltered; other cohorts are stratified diagnostics)",
        f"- **Run-config consistency**: {'**WARNINGS**' if cc['warnings'] else 'consistent'}",
    ]
    for w in cc["warnings"]:
        lines.append(f"  - WARNING: {w}")

    lines.extend([
        "",
        "## 1. Pure-Noise Convergence & Paired Residual Test (descriptive, measured only)",
        "",
        "| Cohort | N (% of ALL) | Zeta Floor Converged | Med chi2_red (GR / Zeta) | Sum dChi2 (GR-Zeta) | Wins (Zeta/GR/Tie) | Sign p | Wilcoxon p | Med \\|r_res\\| (GR / Zeta) | Excluded legacy |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ])
    for c_name in ("ALL_CLEAN_BBH", "HOLDOUT_EXCL_SELECTION", "TIME_LOCKED_CLEAN", "STRICT_UNFLAGGED", "IN_BAND_RINGDOWN"):
        c = rep["cohorts"].get(c_name)
        if not c or c["n_events"] == 0:
            continue
        na = c["pure_noise_paired_audit"]
        dc = na["paired_delta_chi2_gr_minus_zeta"]
        ic = na["inter_detector_correlation"]
        ps = "n/a" if dc["sign_test_two_sided_p"] is None else f"{dc['sign_test_two_sided_p']:.4g}"
        pw = "n/a" if dc["wilcoxon_two_sided_p"] is None else f"{dc['wilcoxon_two_sided_p']:.4g}"
        lines.append(
            f"| `{c_name}` | {c['n_events']} ({c['fraction_of_all_pct']}%) | "
            f"{na['noise_floor_converged_zeta_count']}/{na['n_events_used']} ({_fmt(na['noise_floor_converged_zeta_pct'])}%) | "
            f"{na['reduced_chi2_gr_median']} / {na['reduced_chi2_zeta_median']} | "
            f"{dc['sum']:+.3f} | {dc['zeta_lower_rss_wins']}/{dc['gr_lower_rss_wins']}/{dc['ties']} | "
            f"{ps} | {pw} | {ic['median_abs_res_r_gr']} / {ic['median_abs_res_r_zeta']} | "
            f"{na['n_excluded_legacy_schema']} |"
        )
    lines.extend(["", "### 1b. Delta-chi2 by window (GR - Zeta; positive favours Zeta)", "",
                  "| Window | N | Sum | Median | Wins (Zeta/GR) | Sign p | Wilcoxon p |", "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |"])
    na_head = rep["cohorts"][rep["headline_cohort"]]["pure_noise_paired_audit"]
    for wname, wv in (na_head.get("window_deltas_gr_minus_zeta") or {}).items():
        lines.append(
            f"| `{wname}` | {wv['n']} | {wv['sum']:+.3f} | {wv['median']:+.4f} | {wv['zeta_wins']}/{wv['gr_wins']} | "
            f"{_fmt(wv['sign_test_two_sided_p'], '.4g')} | {_fmt(wv['wilcoxon_two_sided_p'], '.4g')} |"
        )
    lines.append("")
    lines.append("**Interpretation notes (mandatory reading):**")
    for note in rep["interpretation_notes"]:
        lines.append(f"- {note}")

    head = rep["cohorts"][rep["headline_cohort"]]
    lines.extend([
        "",
        f"## 2. Parameter Accuracy vs Official LVK Posteriors — HEADLINE (`{rep['headline_cohort']}`, "
        f"N = {head['n_events']}, Matched PE = {head['n_matched_official_pe']})",
        "",
    ])
    rows_all = head["parameter_benchmarks"]
    rows_2a = [r for r in rows_all if r.get("section", param_section(r["parameter"])).startswith("2A")]
    rows_2b = [r for r in rows_all if r.get("section", param_section(r["parameter"])).startswith("2B")]
    lines.append("### 2A. Cosmology-free observables (fair test for all tiers)")
    lines.append("")
    lines.extend(_param_table_lines(rows_2a))
    lines.extend([
        "",
        "### 2B. Cosmology-dependent source-frame quantities",
        "",
        "LVK source-frame values assume LCDM. For Tier C a bias here is partly EXPECTED (different d_L -> z map). "
        "`Expected offset` = median(Tier C / Tier A - 1) on the same events; `Bias after` removes it.",
        "",
        "| Parameter | Tier | N | Med Bias (%) | Expected offset (%) | Bias after expected offset (%) | In LVK 90% CI |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: |",
    ])
    for r in rows_2b:
        bi = "n/a" if r["median_rel_bias_pct"] is None else f"{r['median_rel_bias_pct']:+.2f}"
        eo = r.get("expected_cosmology_offset_pct")
        ba = r.get("bias_after_expected_offset_pct")
        ci = "n/a" if r["in_lvk_90ci_pct"] is None else f"{r['in_lvk_90ci_pct']:.1f}%"
        lines.append(
            f"| `{r['parameter']}` | {r['tier_label']} | {r['n_events']} | {bi} | "
            f"{'-' if eo is None else format(eo, '+.2f')} | {'-' if ba is None else format(ba, '+.2f')} | {ci} |"
        )

    lines.extend([
        "",
        "## 3. Stratified Diagnostic Cohorts (NOT headline; N and share of ALL shown)",
        "",
        "| Cohort | Definition | N | % of ALL | Matched PE |",
        "| :--- | :--- | :---: | :---: | :---: |",
    ])
    for c_name in ("HOLDOUT_EXCL_SELECTION", "TIME_LOCKED_CLEAN", "STRICT_UNFLAGGED", "IN_BAND_RINGDOWN"):
        c = rep["cohorts"][c_name]
        lines.append(
            f"| `{c_name}` | {rep['cohort_definitions'][c_name]} | {c['n_events']} | "
            f"{c['fraction_of_all_pct']}% | {c['n_matched_official_pe']} |"
        )
    key_p = ("chirp_mass_source", "final_mass_source", "luminosity_distance")
    for c_name in ("HOLDOUT_EXCL_SELECTION", "TIME_LOCKED_CLEAN", "STRICT_UNFLAGGED", "IN_BAND_RINGDOWN"):
        c = rep["cohorts"][c_name]
        if c["n_matched_official_pe"] == 0:
            continue
        lines.extend(["", f"### `{c_name}` (selected subset: read with its N and % of ALL)", ""])
        lines.extend(_param_table_lines(c["parameter_benchmarks"], only=key_p))
    lines.append("")
    return "\n".join(lines)


def _official_mc_det(off: Optional[Dict[str, Any]]) -> Optional[float]:
    if not off:
        return None
    p = (off.get("parameters") or {}).get("chirp_mass")
    return _coerce_float(p.get("best")) if p else None


# Events used to choose the discrete plunge exponent PLUNGE_POWER (2_run_engine.py); a clean hold-out
# cohort that excludes them is reported separately so selection and evaluation are not mixed.
SELECTION_EVENTS = ("GW150914", "GW170104", "GW170823", "GW200129_065458", "GW200224_222234")


def _is_selection_event(name: Any) -> bool:
    n = str(name or "").upper()
    return any(n == e.upper() or n.startswith(e.upper() + "_") for e in SELECTION_EVENTS)


COHORT_DEFINITIONS = {
    "HOLDOUT_EXCL_SELECTION": "ALL_CLEAN_BBH minus the 5 events used to choose PLUNGE_POWER (GW150914, GW170104, GW170823, GW200129_065458, GW200224_222234)",
    "ALL_CLEAN_BBH": "every CLEAN_BBH prediction (no outcome-based filtering)",
    "TIME_LOCKED_CLEAN": "dt vs LVK known and |dt| <= 1.5 s, no TRIGGER_OFF_REFERENCE / BOUNDARY_HIT_MC_HIGH flag (outcome-conditioned)",
    "STRICT_UNFLAGGED": "no quality flag at all",
    "IN_BAND_RINGDOWN": "matched official LVK detector-frame chirp_mass >= 18 M_sun (unmatched excluded)",
}
CONFIG_FIELDS = ("engine_sha256", "min_snr", "max_snr", "ringdown_mode", "search_mode", "spin_prior",
                 "rd_offset_ms", "ringdown_modes")


def _pred_config(p: Dict[str, Any]) -> Dict[str, Any]:
    rc = p.get("run_config") or {}
    return {
        "engine_sha256": p.get("engine_sha256") or "unknown",
        "min_snr": rc.get("min_snr", "unknown"),
        "max_snr": rc.get("max_snr", "unknown"),
        "ringdown_mode": rc.get("ringdown_mode", "unknown"),
        "spin_prior": rc.get("spin_prior", "legacy_flat"),
        "rd_offset_ms": rc.get("rd_offset_ms", "legacy_1.5"),
        "ringdown_modes": rc.get("ringdown_modes", "legacy_220_only"),
        "search_mode": rc.get("search_mode") or (p.get("search") or {}).get("mode") or "unknown",
    }


def check_config_consistency(preds: List[Dict[str, Any]], mode_tag: str) -> Dict[str, Any]:
    values: Dict[str, List[Any]] = {f: [] for f in CONFIG_FIELDS}
    for p in preds:
        cfg = _pred_config(p)
        for f in CONFIG_FIELDS:
            if cfg[f] not in values[f]:
                values[f].append(cfg[f])
    warnings: List[str] = []
    for f, vs in values.items():
        if len(vs) > 1:
            warnings.append(f"mixed `{f}` within one prediction folder: {vs}")
        if "unknown" in vs and len(vs) == 1 and f != "engine_sha256":
            warnings.append(f"`{f}` not recorded (legacy records?)")
    if values["search_mode"] and any(v not in (mode_tag, "unknown") for v in values["search_mode"]):
        warnings.append(f"folder audited as `{mode_tag}` contains search_mode {values['search_mode']}")
    return {"values": values, "warnings": warnings}


def audit_single_prediction_directory(
    mode_tag: str,
    pred_dir: Path,
    official_map: Dict[str, Dict[str, Any]],
    report_dir: Path,
    sha_file: Path = DEFAULT_SHA_FILE,
    event_filter: Optional[List[str]] = None,
) -> Optional[Dict[str, Any]]:
    preds, triage = load_predictions_bundle(pred_dir)
    if not preds and not triage:
        return None

    if event_filter:
        toks = [t.strip().upper() for t in event_filter if t.strip()]
        preds = [p for p in preds if any(str(p.get("event", "")).upper().startswith(t) for t in toks)]
        triage = [t for t in triage if any(str(t.get("event", "")).upper().startswith(tk) for tk in toks)]

    seal_audit = verify_engine_seal(
        sha_file, BASE_DIR / "2_run_engine.py", (str(p.get("engine_sha256") or "") for p in preds)
    )
    config_cons = check_config_consistency(preds, mode_tag)

    triage_counts: Dict[str, int] = {}
    for tr in triage:
        st = str(tr.get("status", "UNKNOWN"))
        triage_counts[st] = triage_counts.get(st, 0) + 1
    if not triage_counts and preds:
        triage_counts["CLEAN_BBH"] = len(preds)

    flag_counts: Dict[str, int] = {}
    for p in preds:
        for fl in (p.get("quality_flags") or []):
            flag_counts[fl] = flag_counts.get(fl, 0) + 1

    paired_all = match_predictions_to_official(preds, official_map)

    dt_ms: List[float] = []
    n_ref = n_rec = 0
    for p, off, _m in paired_all:
        dt_s = _resolve_timing_offset(p, off)
        if dt_s is not None:
            n_ref += 1
            if abs(dt_s) <= TIME_LOCK_TOL_SEC:
                n_rec += 1
                dt_ms.append(abs(dt_s) * 1000.0)

    by_construction = mode_tag == "targeted"
    timing_summary = {
        "tolerance_sec": TIME_LOCK_TOL_SEC,
        "events_with_reference_gps": n_ref,
        "events_recovered_within_tol": None if by_construction else n_rec,
        "recovery_rate_pct": None if (by_construction or not n_ref) else round(100.0 * n_rec / n_ref, 2),
        "median_abs_timing_error_ms_on_hits": round(float(np.median(dt_ms)), 2) if dt_ms else None,
    }
    if by_construction:
        timing_summary["note"] = "by_construction_targeted_window"

    def _is_time_locked(pair: Tuple[Dict[str, Any], Optional[Dict[str, Any]], str]) -> bool:
        pr, of, _ = pair
        qfl = set(pr.get("quality_flags") or [])
        if "TRIGGER_OFF_REFERENCE" in qfl or "BOUNDARY_HIT_MC_HIGH" in qfl:
            return False
        dt_s = _resolve_timing_offset(pr, of)
        return dt_s is not None and abs(dt_s) <= TIME_LOCK_TOL_SEC

    cohorts = {
        "ALL_CLEAN_BBH": paired_all,
        "TIME_LOCKED_CLEAN": [pair for pair in paired_all if _is_time_locked(pair)],
        "STRICT_UNFLAGGED": [pair for pair in paired_all if not (pair[0].get("quality_flags") or [])],
        "HOLDOUT_EXCL_SELECTION": [pair for pair in paired_all if not _is_selection_event(pair[0].get("event"))],
        "IN_BAND_RINGDOWN": [
            pair for pair in paired_all
            if (_official_mc_det(pair[1]) is not None and _official_mc_det(pair[1]) >= IN_BAND_MC_DET_MIN_MSUN)
        ],
    }

    n_all = len(paired_all)
    cohort_summaries: Dict[str, Any] = {}
    scorecard_rows: List[Dict[str, Any]] = []
    for c_name, c_pairs in cohorts.items():
        p_rows = compute_parameter_metrics_for_cohort(c_pairs)
        cohort_summaries[c_name] = {
            "definition": COHORT_DEFINITIONS[c_name],
            "n_events": len(c_pairs),
            "fraction_of_all_pct": round(100.0 * len(c_pairs) / n_all, 1) if n_all else None,
            "n_matched_official_pe": sum(1 for _, of, _ in c_pairs if of is not None and of.get("has_pe")),
            "pure_noise_paired_audit": compute_pure_noise_paired_audit([pr for pr, _, _ in c_pairs]),
            "parameter_benchmarks": p_rows,
        }
        for r in p_rows:
            scorecard_rows.append({"mode": mode_tag, "cohort": c_name, **r})

    event_rows = [build_event_comparison_row(pr, of, mm) for pr, of, mm in paired_all]
    payload = {
        "schema": "k_protocol_lvk_audit_report",
        "auditor_schema_version": AUDITOR_SCHEMA_VERSION,
        "protocol": PROTOCOL_NAME,
        "protocol_version": PROTOCOL_VERSION,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "mode_tag": mode_tag,
        "predictions_dir": str(pred_dir),
        "official_catalog_records_loaded": len(official_map),
        "official_records_with_pe": sum(1 for r in official_map.values() if r.get("has_pe")),
        "cryptographic_provenance": seal_audit,
        "config_consistency": config_cons,
        "triage_breakdown": triage_counts,
        "quality_flag_counts": flag_counts,
        "merger_time_recovery": timing_summary,
        "headline_cohort": "ALL_CLEAN_BBH",
        "cohort_definitions": COHORT_DEFINITIONS,
        "interpretation_notes": INTERPRETATION_NOTES,
        "cohorts": cohort_summaries,
    }

    report_dir.mkdir(parents=True, exist_ok=True)
    json_out = report_dir / f"audit_summary_{mode_tag}.json"
    ev_csv_out = report_dir / f"event_by_event_comparison_{mode_tag}.csv"
    sc_csv_out = report_dir / f"parameter_scorecard_{mode_tag}.csv"
    md_out = report_dir / f"AUDIT_REPORT_{mode_tag}.md"

    atomic_write_json(json_out, payload)
    atomic_write_csv(ev_csv_out, event_rows)
    atomic_write_csv(sc_csv_out, scorecard_rows)
    atomic_write_text(md_out, render_markdown_report(payload))

    payload["_output_files"] = {
        "summary_json": str(json_out),
        "event_csv": str(ev_csv_out),
        "scorecard_csv": str(sc_csv_out),
        "markdown_report": str(md_out),
    }
    return payload


def print_console_scorecard(rep: Dict[str, Any]) -> None:
    mode = rep["mode_tag"].upper()
    prov = rep["cryptographic_provenance"]
    tm = rep["merger_time_recovery"]
    print("=" * 112)
    print(f" {PROTOCOL_NAME} ({rep['protocol_version']}) — OFFICIAL LVK BENCHMARK & PURE-NOISE AUDIT [{mode}]")
    print(f" Seal Verdict    : {prov['verdict']} | Official PE Loaded: {rep['official_records_with_pe']}")
    if tm.get("recovery_rate_pct") is None:
        print(
            f" Time Recovery   : null ({tm.get('note', 'n/a')}) | "
            f"median |dt|={tm['median_abs_timing_error_ms_on_hits']} ms"
        )
    else:
        print(
            f" Time Recovery   : {tm['events_recovered_within_tol']}/{tm['events_with_reference_gps']} "
            f"({tm['recovery_rate_pct']}%) within +/-{tm['tolerance_sec']}s "
            f"(median |dt|={tm['median_abs_timing_error_ms_on_hits']} ms)"
        )
    for w in rep["config_consistency"]["warnings"]:
        print(f" [WARN] {w}")
    print("-" * 112)
    for c_name in ("ALL_CLEAN_BBH", "HOLDOUT_EXCL_SELECTION", "TIME_LOCKED_CLEAN", "IN_BAND_RINGDOWN"):
        c = rep["cohorts"].get(c_name)
        if not c or c["n_events"] == 0:
            continue
        na = c["pure_noise_paired_audit"]
        dc = na["paired_delta_chi2_gr_minus_zeta"]
        pw = "n/a" if dc["wilcoxon_two_sided_p"] is None else f"{dc['wilcoxon_two_sided_p']:.3g}"
        print(
            f"  [{c_name:<17}] N={c['n_events']:3d} ({c['fraction_of_all_pct']}% of ALL, PE={c['n_matched_official_pe']:3d}) | "
            f"FloorConv={na['noise_floor_converged_zeta_count']:3d}/{na['n_events_used']:<3d} | "
            f"MedChi2(GR/Zeta)={na['reduced_chi2_gr_median']}/{na['reduced_chi2_zeta_median']} | "
            f"Sum_dChi2={dc['sum']:+8.3f} (Zeta {dc['zeta_lower_rss_wins']}W-{dc['gr_lower_rss_wins']}L, p_W={pw}; descriptive)"
        )
    outs = rep.get("_output_files") or {}
    print("-" * 112)
    print(f"  Report Markdown : {outs.get('markdown_report')}")
    print(f"  Event CSV       : {outs.get('event_csv')}")
    print("=" * 112)


def execute_audit_pipeline(
    mode: str = "auto",
    ligo_dir: Path = DEFAULT_LIGO_DIR,
    blind_dir: Path = DEFAULT_PRED_BLIND_DIR,
    targeted_dir: Path = DEFAULT_PRED_TARGETED_DIR,
    report_dir: Path = DEFAULT_REPORT_DIR,
    sha_file: Path = DEFAULT_SHA_FILE,
    event_filter: Optional[List[str]] = None,
) -> Dict[str, Any]:
    official_map = load_official_catalog_directory(ligo_dir)
    targets: List[Tuple[str, Path]] = []
    if mode == "blind":
        targets.append(("blind", blind_dir))
    elif mode == "targeted":
        targets.append(("targeted", targeted_dir))
    else:
        if (blind_dir / "all_predictions.json").is_file() or (blind_dir / "events").is_dir():
            targets.append(("blind", blind_dir))
        if (targeted_dir / "all_predictions.json").is_file() or (targeted_dir / "events").is_dir():
            targets.append(("targeted", targeted_dir))

    if not targets:
        print(f"[!] No predictions found in `{blind_dir}` or `{targeted_dir}`. Run `2_run_engine.py` first.")
        return {}

    results: Dict[str, Any] = {}
    for m_tag, p_dir in targets:
        rep = audit_single_prediction_directory(
            m_tag, p_dir, official_map, report_dir, sha_file=sha_file, event_filter=event_filter
        )
        if rep is not None:
            results[m_tag] = rep
            print_console_scorecard(rep)

    if len(results) == 2:
        mismatches: List[str] = []
        vb = results["blind"]["config_consistency"]["values"]
        vt = results["targeted"]["config_consistency"]["values"]
        for f in ("engine_sha256", "min_snr", "max_snr", "ringdown_mode", "spin_prior"):
            if sorted(map(str, vb[f])) != sorted(map(str, vt[f])):
                mismatches.append(f"{f}: blind={vb[f]} vs targeted={vt[f]}")
        for mm in mismatches:
            print(f"[WARN] blind vs targeted run-config mismatch -> {mm}")
        atomic_write_json(
            report_dir / "blind_vs_targeted_overview.json",
            {
                "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "blind_time_recovery": results["blind"]["merger_time_recovery"],
                "targeted_time_recovery": results["targeted"]["merger_time_recovery"],
                "targeted_time_recovery_note": "null by construction: targeted search window is +/-1.25 s around the reference GPS",
                "blind_clean_count": results["blind"]["cohorts"]["ALL_CLEAN_BBH"]["n_events"],
                "targeted_clean_count": results["targeted"]["cohorts"]["ALL_CLEAN_BBH"]["n_events"],
                "config_mismatch_blind_vs_targeted": mismatches,
            },
        )
    return results


def run_interactive_console() -> None:
    has_b = (DEFAULT_PRED_BLIND_DIR / "all_predictions.json").is_file()
    has_t = (DEFAULT_PRED_TARGETED_DIR / "all_predictions.json").is_file()
    n_off = len(list(DEFAULT_LIGO_DIR.glob("*.json"))) if DEFAULT_LIGO_DIR.is_dir() else 0
    print("=" * 100)
    print(f" {PROTOCOL_NAME} ({PROTOCOL_VERSION}) — INDEPENDENT LVK BENCHMARK & PURE-NOISE AUDITOR")
    print(f" Official LIGO JSONs (`02_ligo_official/`)        : {n_off} file(s)")
    print(f" Blind Predictions   (`03_predictions/`)          : {'READY' if has_b else 'absent'}")
    print(f" Targeted Predictions(`03_predictions_targeted/`) : {'READY' if has_t else 'absent'}")
    print("=" * 100)
    if not has_b and not has_t:
        print("\n[!] Run `python 2_run_engine.py` first.")
        return
    print("\n  [1] Audit All Available (`blind` & `targeted`) [Default]")
    print("  [2] Audit Blind Only (`03_predictions/`)")
    print("  [3] Audit Targeted Only (`03_predictions_targeted/`)")
    print("  [0] Exit")
    ch = input("\n  Choose [1/2/3/0, Enter=1]: ").strip() or "1"
    if ch in ("0", "q", "Q"):
        return
    execute_audit_pipeline(mode="blind" if ch == "2" else ("targeted" if ch == "3" else "auto"))


def build_arg_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description="K-Protocol — Offline LVK Benchmark & Pure-Noise Auditor")
    ap.add_argument("--batch", action="store_true", help="Run non-interactively.")
    ap.add_argument("--mode", choices=("auto", "blind", "targeted", "both"), default="auto")
    ap.add_argument("--events", default=None, help="Comma-separated event-name prefixes.")
    ap.add_argument("--ligo-dir", default=str(DEFAULT_LIGO_DIR))
    ap.add_argument("--pred-dir", default=str(DEFAULT_PRED_BLIND_DIR))
    ap.add_argument("--targeted-dir", default=str(DEFAULT_PRED_TARGETED_DIR))
    ap.add_argument("--out-dir", default=str(DEFAULT_REPORT_DIR))
    ap.add_argument("--sha-file", default=str(DEFAULT_SHA_FILE))
    return ap


def main() -> None:
    args = build_arg_parser().parse_args()
    ev_f = [x.strip() for x in args.events.split(",") if x.strip()] if args.events else None
    if args.batch or args.events or args.mode != "auto":
        execute_audit_pipeline(
            mode=args.mode,
            ligo_dir=Path(args.ligo_dir).resolve(),
            blind_dir=Path(args.pred_dir).resolve(),
            targeted_dir=Path(args.targeted_dir).resolve(),
            report_dir=Path(args.out_dir).resolve(),
            sha_file=Path(args.sha_file).resolve(),
            event_filter=ev_f,
        )
    else:
        run_interactive_console()


if __name__ == "__main__":
    main()