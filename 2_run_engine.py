#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
2_run_engine.py
================================================================================
K-Protocol — Sealed Offline 4-Detector Gravitational-Wave Inversion & Audit Core
================================================================================
Role in the 3-File Sealed Architecture:
  [1] 1_downloader.py   : Live GWOSC API v2 parallel data acquisition utility.
  [2] 2_run_engine.py   : 100% OFFLINE, SHA-256 sealed physical & statistical
                          core (THIS FILE). Zero network imports. Zero access to
                          `02_ligo_official/`. Reads ONLY `01_raw_strain/` and
                          writes standardized JSON/CSV predictions and residual
                          pure-noise convergence audits to `03_predictions/`.
  [3] 3_compare_ligo.py : Independent benchmark auditor comparing
                          `03_predictions/` against `02_ligo_official/`.

Core Pipeline Stages Executed Per Event:
  - Stage 1 (Automated Signal Quality Triage):
      Filename-agnostic HDF5 header grouping across H1, L1, V1, K1; region-aware
      AC power-line notch filtering (60 Hz US/JP, 50 Hz EU) + [20, 900] Hz
      whitening; NaN/dropout check, single-detector separation, single-detector
      hardware glitch veto, and coherent multi-detector SNR gate.
  - Stage 2 (Tier A — LIGO Supercomputer Posterior Emulator, `ligo_emulator`):
      4-detector 3D WGS84 ECEF antenna-tensor coherent F-statistic + 3.5PN
      aligned & precessing spin (`chi_eff`, `chi_p`) IMR waveform + analytic
      Bessel-I0 phase marginalization & deterministic Bayesian quadrature under
      standard LVK priors (comoving volume d_L^2, uniform cos(iota), component
      mass Jacobian) and flat LambdaCDM (H0=67.4 km/s/Mpc, Omega_m=0.315).
  - Stage 3 (Tier B — Deterministic Pure General Relativity, `standard_gr_27fit`):
      Identical 4-detector tensor input with volume-prior inflation removed,
      Wigner-Smith Lyapunov boundary regularization, and standard numerical
      relativity empirical polynomials (27 empirical fitting coefficients:
      radiated energy, 3D remnant spin, and Berti 4-mode QNM fits for
      (2,2,0), (2,2,1), (3,3,0), and tilted precessing (2,1,0)).
  - Stage 4 (Tier C — Zero-Fit Pure Zeta Protocol, `pure_zeta_0fit`):
      Identical 4-detector tensor input with ZERO empirical fitting coefficients
      and ZERO dark energy parameters (Lambda = 0): (pi, zeta(3)) lattice
      invariants (w_eq=2/3, w_pol=1/3, Z_diag, eta_bulk, |gamma_vac|, Z_loop),
      exact Boyer-Lindquist Kerr equatorial & polar photon-sphere 4-mode QNM
      analytical closure, [1/1] Pade Wigner-Smith shield, and Cosmic Void
      Metric Slip redshift inversion (H0_local = 73.5567 km/s/Mpc).
  - Stage 5 (Pure-Noise Convergence Audit, `Data - Waveform = Pure Noise`):
      Direct subtraction of reconstructed multi-detector waveforms from raw
      conditioned strain without artificial denoising filters, verifying:
        (i)   Off-source background noise variance ratio (reduced chi^2 -> 1.00)
        (ii)  Measured chi^2 of the fitted network model per tier and the paired
              difference Delta-chi^2 = RSS_GR - RSS_zeta (same data, same number of
              fitted amplitude parameters; no information-criterion penalty)
        (iii) Inter-detector residual cross-correlation collapse (r_res -> 0.00)
        (iv)  Residual Gaussian Pearson kurtosis (-> 3.00)

Cosmology / template / residual-audit design notes (Cosmological_Metric_Slip paper):
  * luminosity_distance_zeta_void: the volume-slip factor V(z) (Eq. V.2-V.3) replaces the earlier (1+z)^2
    in the matter term (z(3000 Mpc) 0.6065 -> 0.5386). Paper variants (Omega_eff 0.3139 vs 0.2977; the
    multiplicative H0 slip boost is a modelling synthesis, not literal V.2) are documented in the function.
  * Distance posterior: the hand-placed 4500 Mpc / 1.8 taper is gone. Tier A and B use the LCDM
    source-frame volume prior, Tier C the zeta one (w = d_L^3/(1+z)^3 dD_c/dd_L, D_c = d_L/(1+z));
    Euclid (d_L^3) and flat priors are stored as diagnostics (dl_euclid_*, dl_flat_*).
  * Template: eos_override lets each tier's own f_220/Q220 enter the template above the merger frequency.
  * Residual audit: one network amplitude, three windows (inspiral [-140,0] ms; ringdown [0,+30] ms with
    alpha fixed on the inspiral = headline, 0 fitted parameters; full IMR); per-detector alpha is a diagnostic.
  * --rd-offset-ms (junction delay, default 1.5) and --ringdown-modes (220_only | experimental 4mode_forward).

Audit design notes:
  * Delta-BIC (fixed 27-parameter penalty) and the "signal power extinction" metric
    (algebraically ~100% after a least-squares amplitude fit) were REMOVED.
  * Ringdown model is no longer fitted to the data by default (ridge-regression blend
    removed); each tier continues the shared inspiral/merger template with its OWN
    f_220/tau_220 only. The old behaviour remains available as `--ringdown-data-fit`.
  * Two search modes: `--blind` (default, full +/-13.5 s window, no external hint) and
    `--targeted` (+/-1.25 s around an external reference GPS). Results carry
    `search.mode` and `search.trigger_offset_sec` and must be reported separately.
  * Gates/flags: SNR ceiling, distance-clip, boundary and glitch flags; SHA seal fails
    closed (`--reseal` to accept an edit); cache key = engine hash + settings + inputs.
  * SCOPE of "zero-fit": only the EOS / QNM / cosmology closure of the zeta tier is
    parameter-free. The shared IMR inspiral template and the constants Z_VOID_SCALE and
    VOID_PERC_EXP are NOT zero-fit and are common to / used by the tiers as documented.
================================================================================
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys
import time
from typing import Any, Dict, List, Optional, Tuple

try:
    import h5py
    import numpy as np
    from scipy import ndimage, optimize, signal, stats
    from scipy.special import i0e, zeta as scipy_zeta
except ImportError as exc:
    sys.stderr.write(
        f"[FATAL] Missing required scientific package: {exc}\n"
        "        Please run: pip install numpy scipy h5py\n"
    )
    sys.exit(1)


# ==============================================================================
# 0. Protocol Constants, Fundamental SI Units & Zero-Fit Zeta Invariants
# ==============================================================================
PROTOCOL_NAME = "K-Protocol"
PROTOCOL_VERSION = "1.1.0"
SCHEMA_VERSION = 3

# Analysis options that change the numbers (set from the CLI / by the injection tool; part of the cache key).
#   rd_offset_ms : junction time after the template peak at which the tier's QNM takes over (default 1.5 ms)
#   ringdown_modes: "220_only" (headline) | "4mode_forward" (EXPERIMENTAL: adds 221/330/210 with ASSUMED
#                   amplitude ratios identical for both tiers; not derived from either theory)
ANALYSIS_OPTIONS: Dict[str, Any] = {"rd_offset_ms": 1.5, "ringdown_modes": "220_only"}
HEADLINE_WINDOW = "ringdown_alpha_insp_locked"
VALID_DETECTORS = ("H1", "L1", "V1", "K1")

PI = math.pi
C_SI = 299792458.0
G_SI = 6.67430e-11
MSUN_KG = 1.98847e30
M_SEC_SUN = G_SI * MSUN_KG / (C_SI ** 3)          # 4.925490947e-6 s / M_sun
MPC_M = 3.0856775814913673e22                     # meters per Megaparsec
EULER_GAMMA = 0.5772156649015328606

# Signal conditioning constants
TARGET_FS = 4096.0
F_BAND_LOW = 20.0
F_BAND_HIGH = 900.0

# Cosmological constants: Standard Flat LambdaCDM (Planck 2018 / LVK standard)
H0_LCDM = 67.4                                    # km / s / Mpc
OMEGA_M_LCDM = 0.315
OMEGA_L_LCDM = 1.0 - OMEGA_M_LCDM

# Zero-Fit Pure Zeta / Lattice Fundamental Constants (0 empirical fitting params)
ZETA_3 = float(scipy_zeta(3.0))                   # Apery's constant 1.202056903...
W_EQ = 2.0 / 3.0                                  # Equatorial codim-2 weight cos^2(phi_0)
W_POL = 1.0 / 3.0                                 # Polar orthogonal weight sin^2(phi_0)
Z_DIAG = 4.0 * ZETA_3 - 19.0 / 4.0                # 0.0582276126...
ETA_BULK = 1.0 / (1.0 + Z_DIAG / (4.0 * PI))      # 0.9953877678...
GAMMA_VAC = ((3.0 * ZETA_3) / (2.0 * PI * PI)) * ETA_BULK  # 0.18184813...
Z_LOOP = Z_DIAG + (GAMMA_VAC ** 2)                # 0.091296355...

# Zero-Fit Equal-Mass Binary Conservation Anchors
EPS_RAD_EQ_ZETA = Z_DIAG * (1.0 - GAMMA_VAC)      # 0.04763883 (4.764% radiated mass)
CHI_EQ_ZETA = W_EQ + W_POL * Z_DIAG               # 0.68607587 (equal-mass remnant spin)
S2_SPIN_ZETA = 16.0 * (0.5 * math.sqrt(3.0) - CHI_EQ_ZETA)

# Zero-Dark (Lambda = 0) Cosmic Void Metric Slip Constants
H0_LOCAL_ZETA = H0_LCDM * (1.0 + (3.0 * ZETA_3) / (4.0 * PI * PI))  # 73.5567 km/s/Mpc
OMEGA_M_EFF_ZETA = (1.0 - Z_DIAG) / 3.0
Z_VOID_SCALE = 0.95
VOID_PERC_EXP = 2.2

# Descriptive counts of literature-fitted coefficients inside each tier's closure (documentation
# only: they are NOT used as a model-selection penalty anywhere in the engine).
N_EMPIRICAL_PARAMS_GR = 27    # 3 mass/energy + 4 spin + 20/24 Berti 4-mode QNM fit coefficients
N_EMPIRICAL_PARAMS_ZETA = 0   # No NR-fitted coefficients in the EOS/QNM closure (see SCOPE note)

# Search / gating / boundary constants
MC_BANK_MAX = 150.0           # upper edge of the detector-frame chirp-mass bank
MC_EDGE_FLAG = 125.0          # Mc_det >= this is flagged BOUNDARY_HIT_MC_HIGH
DEFAULT_MAX_SNR = 60.0        # coherent SNR above this -> SUSPECT_ARTIFACT (0 disables)
ALPHA_FAR_FROM_UNITY = 0.35   # |alpha-1| above this raises ALPHA_FAR_FROM_UNITY_* (diagnostic only, no clipping)
DL_CLIP_LOW_MPC = 5.0         # ML distance clip bounds (hitting one => SUSPECT_ARTIFACT)
DL_CLIP_HIGH_MPC = 25000.0
DL_GRID_FLOOR_MPC = 10.0      # lower edge of the Tier-A distance quadrature grid
SEARCH_BLIND = "blind"
SEARCH_TARGETED = "targeted"
RINGDOWN_FORWARD = "forward"
RINGDOWN_LEGACY = "legacy_data_fit"
PEAK_ANCHOR_FRAC = 0.55     # t = 0 at the template frequency 0.55 f_ring (time-origin convention only; SNR-invariant)
PLUNGE_POWER = 2.0           # discrete model choice (p=2 -> a 1/f term in psi(f)); chosen from {5/3,2,8/3,3} on real GW150914/GW170104/GW170823/GW200129_065458/GW200224_222234 (SELECTION_EVENTS) -- not a fitted continuous constant
TARGETED_RADIUS_S = 1.25      # +/- seconds around the reference GPS in targeted mode
OFF_REFERENCE_TOL_S = 1.5     # |trigger - reference| beyond this => TRIGGER_OFF_REFERENCE

# Standard Workspace Paths (Strictly isolated from `02_ligo_official/`)
BASE_DIR = Path(__file__).resolve().parent
DEFAULT_RAW_DIR = BASE_DIR / "01_raw_strain"
DEFAULT_PRED_DIR = BASE_DIR / "03_predictions"
DEFAULT_PRED_DIR_TARGETED = BASE_DIR / "03_predictions_targeted"
DEFAULT_SHA_FILE = BASE_DIR / "SHA256SUMS.txt"


def _trapz_num(y: np.ndarray, x: np.ndarray) -> float:
    """NumPy 1.x and 2.x universal trapezoidal quadrature."""
    if y.size < 2:
        return 0.0
    return float(np.sum(0.5 * (y[:-1] + y[1:]) * np.diff(x)))


# ==============================================================================
# 1. Exact 4-Detector 3D WGS84 ECEF Geometry & Sky Antenna Tensor Grid
# ==============================================================================
DETECTOR_GEOMETRY_ECEF: Dict[str, Dict[str, Any]] = {
    "H1": {
        "name": "LIGO Hanford",
        "vertex_m": np.array([-2.16141492636e6, -3.83469517889e6,  4.60035022664e6], dtype=np.float64),
        "ux":       np.array([-0.22389266154,    0.79983062746,    0.55690487831], dtype=np.float64),
        "uy":       np.array([-0.91397818574,    0.02609403989,   -0.40492342125], dtype=np.float64),
        "mains_hz": 60.0,
    },
    "L1": {
        "name": "LIGO Livingston",
        "vertex_m": np.array([-7.42760447238e4, -5.49628371971e6,  3.22425701744e6], dtype=np.float64),
        "ux":       np.array([-0.95457412153,   -0.14158077340,   -0.26218911324], dtype=np.float64),
        "uy":       np.array([ 0.29774156894,   -0.48791033647,   -0.82054461286], dtype=np.float64),
        "mains_hz": 60.0,
    },
    "V1": {
        "name": "Virgo",
        "vertex_m": np.array([ 4.54637409900e6,  8.42989697626e5,  4.37857696241e6], dtype=np.float64),
        "ux":       np.array([-0.70045821479,    0.20848948619,    0.68256156277], dtype=np.float64),
        "uy":       np.array([-0.05379255368,   -0.96908180549,    0.24080451708], dtype=np.float64),
        "mains_hz": 50.0,
    },
    "K1": {
        "name": "KAGRA",
        "vertex_m": np.array([-3.77733602400e6,  3.48489801100e6,  3.76531369700e6], dtype=np.float64),
        "ux":       np.array([-0.38260509000,   -0.83616360000,    0.39299333000], dtype=np.float64),
        "uy":       np.array([ 0.72002090000,   -0.00331048000,    0.69394450000], dtype=np.float64),
        "mains_hz": 60.0,
    },
}


class EarthSkyTensorGrid:
    """
    Precomputes an isotropic Fibonacci spherical sky lattice (default N=768) in
    ECEF coordinates, together with exact geocenter arrival delays `dt_d(sky)`
    and antenna pattern functions `F_{+,d}(sky), F_{x,d}(sky)` for H1, L1, V1, K1.
    """

    def __init__(self, n_sky: int = 768) -> None:
        self.n_sky = int(n_sky)
        idx = np.arange(self.n_sky, dtype=np.float64)
        golden = 0.5 * (1.0 + math.sqrt(5.0))

        z = 1.0 - 2.0 * (idx + 0.5) / float(self.n_sky)
        r_xy = np.sqrt(np.maximum(0.0, 1.0 - z * z))
        self.lon_rad = (2.0 * PI * idx / golden) % (2.0 * PI)
        self.lat_rad = np.arcsin(np.clip(z, -1.0, 1.0))

        self.n_vec = np.stack(
            [r_xy * np.cos(self.lon_rad), r_xy * np.sin(self.lon_rad), z],
            axis=-1,
        )

        ex = np.stack(
            [-np.sin(self.lon_rad), np.cos(self.lon_rad), np.zeros_like(self.lon_rad)],
            axis=-1,
        )
        ey = np.stack(
            [
                -np.sin(self.lat_rad) * np.cos(self.lon_rad),
                -np.sin(self.lat_rad) * np.sin(self.lon_rad),
                np.cos(self.lat_rad),
            ],
            axis=-1,
        )

        self.fp: Dict[str, np.ndarray] = {}
        self.fx: Dict[str, np.ndarray] = {}
        self.dt_sec: Dict[str, np.ndarray] = {}

        for det, geo in DETECTOR_GEOMETRY_ECEF.items():
            ux = geo["ux"] / np.linalg.norm(geo["ux"])
            uy = geo["uy"] / np.linalg.norm(geo["uy"])
            ux_ex = ex @ ux
            uy_ex = ex @ uy
            ux_ey = ey @ ux
            uy_ey = ey @ uy
            self.fp[det] = 0.5 * ((ux_ex ** 2 - uy_ex ** 2) - (ux_ey ** 2 - uy_ey ** 2))
            self.fx[det] = (ux_ex * ux_ey) - (uy_ex * uy_ey)
            self.dt_sec[det] = -(self.n_vec @ geo["vertex_m"]) / C_SI

        self.ci_grid = np.linspace(-1.0, 1.0, 17)
        self.psi_grid = np.linspace(0.0, PI, 8, endpoint=False)
        hp_g = 0.5 * (1.0 + self.ci_grid[:, None] ** 2)
        hx_g = -1j * self.ci_grid[:, None]
        c2_g = np.cos(2.0 * self.psi_grid)[None, :]
        s2_g = np.sin(2.0 * self.psi_grid)[None, :]
        self.u_plus = (c2_g * hp_g - s2_g * hx_g).ravel()
        self.u_cross = (s2_g * hp_g + c2_g * hx_g).ravel()
        self.ci_mesh = np.repeat(self.ci_grid, len(self.psi_grid))

    @staticmethod
    def gps_to_gmst_rad(gps_time: float) -> float:
        """Convert GPS epoch seconds to Greenwich Mean Sidereal Time (radians)."""
        utc_approx = gps_time - 18.0
        jd = 2444244.5 + utc_approx / 86400.0
        t_ut1 = (jd - 2451545.0) / 36525.0
        gmst_deg = (
            280.46061837
            + 360.98564736629 * (jd - 2451545.0)
            + 0.000387933 * (t_ut1 ** 2)
        ) % 360.0
        return math.radians(gmst_deg)

    def sky_idx_to_ra_dec_deg(self, sky_idx: int, gps_time: float) -> Tuple[float, float]:
        gmst = self.gps_to_gmst_rad(gps_time)
        ra_rad = (float(self.lon_rad[sky_idx]) + gmst) % (2.0 * PI)
        dec_rad = float(self.lat_rad[sky_idx])
        return math.degrees(ra_rad), math.degrees(dec_rad)


SKY_GRID = EarthSkyTensorGrid(n_sky=768)


# ==============================================================================
# 2. Cryptographic Integrity Self-Hash & Atomic I/O Helpers
# ==============================================================================
def compute_self_sha256() -> str:
    """Compute SHA-256 fingerprint of `2_run_engine.py` on disk."""
    path = Path(__file__).resolve()
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


class SealMismatchError(RuntimeError):
    """The engine file on disk differs from the hash recorded in `SHA256SUMS.txt`."""


def write_or_verify_sha256_seal(
    sha_path: Path = DEFAULT_SHA_FILE,
    reseal: bool = False,
) -> Tuple[str, str]:
    """
    Write or verify `SHA256SUMS.txt` in the workspace root (fail-closed).

    * no seal recorded yet     -> SEAL_WRITTEN
    * recorded hash == current -> VERIFIED_MATCH
    * recorded hash != current -> raises `SealMismatchError` unless `reseal=True`;
      with `reseal=True` the new hash replaces the old one (RESEALED) and the
      old -> new transition is appended to `<seal stem>.history.txt`.
    """
    digest = compute_self_sha256()
    fname = Path(__file__).name
    old_hash: Optional[str] = None
    other_rows: List[str] = []
    if sha_path.is_file():
        existing = sha_path.read_text(encoding="utf-8", errors="ignore")
        for row in existing.splitlines():
            parts = row.strip().split()
            if len(parts) >= 2 and parts[-1] == fname:
                if old_hash is None:
                    old_hash = parts[0]
            elif row.strip():
                other_rows.append(row.rstrip("\n"))

    if old_hash == digest:
        return digest, "VERIFIED_MATCH"

    if old_hash is not None and not reseal:
        raise SealMismatchError(
            f"{fname} does not match its recorded SHA-256 seal.\n"
            f"    recorded : {old_hash}\n"
            f"    current  : {digest}\n"
            f"    The engine was modified after sealing. Review the change, then re-run with --reseal "
            f"to accept it (the transition is appended to the seal history)."
        )

    if old_hash is not None:
        hist = sha_path.with_name(sha_path.stem + ".history.txt")
        stamp = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        with open(hist, "a", encoding="utf-8") as hf:
            hf.write(f"{stamp}  {old_hash}  ->  {digest}  {fname}\n")

    rows = other_rows + [f"{digest}  {fname}"]
    tmp = sha_path.with_suffix(".txt.tmp")
    tmp.write_text("\n".join(rows) + "\n", encoding="utf-8")
    os.replace(tmp, sha_path)
    return digest, ("RESEALED" if old_hash is not None else "SEAL_WRITTEN")


def atomic_write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False)
    os.replace(tmp, path)


def sha256_of_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------------------
# Input manifest (written by 1_downloader.py) & reference-GPS resolution
# ------------------------------------------------------------------------------
def manifest_path_for(raw_dir: Path) -> Path:
    """`<parent>/<raw_dir.name>_manifest.json`, e.g. `01_raw_strain_manifest.json`."""
    return raw_dir.parent / f"{raw_dir.name}_manifest.json"


def load_input_manifest(raw_dir: Path) -> Dict[str, Any]:
    """Return the `files` mapping of the downloader manifest ({} if absent/unreadable)."""
    mp = manifest_path_for(raw_dir)
    if not mp.is_file():
        return {}
    try:
        data = json.loads(mp.read_text(encoding="utf-8"))
        files = data.get("files", {}) if isinstance(data, dict) else {}
        return files if isinstance(files, dict) else {}
    except (OSError, ValueError):
        return {}


def verify_input_manifest(groups: List[Dict[str, Any]], manifest: Dict[str, Any]) -> Dict[str, Any]:
    """
    Compare SHA-256 / size of every input file of `groups` with the downloader manifest.
    Files absent from the manifest are reported but are not an error (user-dropped files).
    """
    checked = 0
    mismatched: List[str] = []
    unlisted: List[str] = []
    for g in groups:
        for m in g["files"].values():
            p: Path = m["path"]
            ent = manifest.get(p.name)
            if not isinstance(ent, dict) or "sha256" not in ent:
                unlisted.append(p.name)
                continue
            checked += 1
            try:
                if p.stat().st_size != int(ent.get("size", p.stat().st_size)) or sha256_of_file(p) != ent["sha256"]:
                    mismatched.append(p.name)
            except OSError:
                mismatched.append(p.name)
    return {"checked": checked, "mismatched": mismatched, "unlisted": unlisted}


_GPS_EPOCH_UNIX = 315964800.0  # 1980-01-06T00:00:00Z as a POSIX timestamp
_EVENT_TS_RE = re.compile(r"GW(\d{2})(\d{2})(\d{2})_(\d{2})(\d{2})(\d{2})")


def gps_from_event_name(name: str) -> Optional[float]:
    """
    GPS time encoded in a `GWYYMMDD_hhmmss` event name (UTC timestamp -> GPS, +0.5 s so the
    result is the middle of the named second). Accurate to ~1 s; used only as a coarse reference.
    """
    m = _EVENT_TS_RE.search(name or "")
    if not m:
        return None
    import calendar

    yy, mo, dd, hh, mi, ss = (int(x) for x in m.groups())
    try:
        unix = float(calendar.timegm((2000 + yy, mo, dd, hh, mi, ss, 0, 0, 0)))
    except (ValueError, OverflowError):
        return None
    # GPS-UTC leap-second offset (valid for all dates >= 2009-01-01)
    if unix >= calendar.timegm((2017, 1, 1, 0, 0, 0, 0, 0, 0)):
        leap = 18
    elif unix >= calendar.timegm((2015, 7, 1, 0, 0, 0, 0, 0, 0)):
        leap = 17
    elif unix >= calendar.timegm((2012, 7, 1, 0, 0, 0, 0, 0, 0)):
        leap = 16
    else:
        leap = 15
    return unix - _GPS_EPOCH_UNIX + leap + 0.5


def resolve_reference_gps(
    ev_group: Dict[str, Any],
    manifest: Optional[Dict[str, Any]] = None,
) -> Tuple[Optional[float], str]:
    """
    Best available *external* reference merger time for an event (never derived from the
    engine's own search). Order: HDF5 `EventGPS` header -> downloader manifest `event_gps`
    -> `GWYYMMDD_hhmmss` timestamp in the event name -> none. A candidate is accepted only
    if it lies inside the GPS overlap of the event's detector files.
    """
    ov0 = float(ev_group["overlap_start"])
    ov1 = float(ev_group["overlap_end"])

    def _ok(g: Optional[float]) -> bool:
        return g is not None and math.isfinite(g) and (ov0 + 2.0) <= g <= (ov1 - 2.0)

    hdr = [m["gps_hint"] for m in ev_group["files"].values() if m.get("gps_hint") is not None]
    if hdr:
        g = float(np.median(hdr))
        if _ok(g):
            return g, "header_EventGPS"

    if manifest:
        mg = []
        for m in ev_group["files"].values():
            ent = manifest.get(Path(m["path"]).name)
            if isinstance(ent, dict) and ent.get("event_gps") is not None:
                try:
                    mg.append(float(ent["event_gps"]))
                except (TypeError, ValueError):
                    pass
        if mg:
            g = float(np.median(mg))
            if _ok(g):
                return g, "manifest_event_gps"

    g_name = gps_from_event_name(str(ev_group.get("event", "")))
    if _ok(g_name):
        return float(g_name), "event_name_timestamp"
    return None, "none"


# ==============================================================================
# 3. Filename-Agnostic HDF5 Discovery & Multi-Detector Event Grouping
# ==============================================================================
def _decode_h5_scalar(val: Any) -> str:
    if isinstance(val, (bytes, np.bytes_)):
        return val.decode("utf-8", errors="ignore").strip()
    if isinstance(val, np.ndarray) and val.size > 0:
        v0 = val.flat[0]
        if isinstance(v0, (bytes, np.bytes_)):
            return v0.decode("utf-8", errors="ignore").strip()
        return str(v0).strip()
    return str(val).strip()


def inspect_strain_hdf5(path: Path) -> Optional[Dict[str, Any]]:
    """
    Read internal HDF5 metadata without loading bulk waveform arrays.
    Supports 32s cutouts, 4096s bulk frames, 4 kHz and 16 kHz GWOSC formats,
    and user-dropped third-party files with arbitrary filenames.
    """
    try:
        with h5py.File(path, "r") as h5:
            if "strain" not in h5 or "Strain" not in h5["strain"]:
                return None
            dset = h5["strain"]["Strain"]
            n_pts = int(dset.shape[0])
            if n_pts < 4096:
                return None

            dt = float(dset.attrs.get("Xspacing", 0.0))
            gps_start: Optional[float] = None
            if "Xstart" in dset.attrs:
                gps_start = float(dset.attrs["Xstart"])

            det = ""
            ev_name = ""
            ev_gps: Optional[float] = None

            if "meta" in h5:
                meta = h5["meta"]
                if "Detector" in meta:
                    det = _decode_h5_scalar(meta["Detector"][()])
                if gps_start is None and "GPSstart" in meta:
                    gps_start = float(meta["GPSstart"][()])
                if dt <= 0.0 and "Duration" in meta and n_pts > 0:
                    dur = float(meta["Duration"][()])
                    if dur > 0:
                        dt = dur / float(n_pts)
                if "EventName" in meta:
                    ev_name = _decode_h5_scalar(meta["EventName"][()])
                if "EventGPS" in meta:
                    try:
                        ev_gps = float(meta["EventGPS"][()])
                    except Exception:
                        ev_gps = None

            if not det:
                m_det = re.search(r"(?:^|[_\-])(H1|L1|V1|K1)(?:[_\-\.]|$)", path.name)
                if m_det:
                    det = m_det.group(1)

            if not ev_name:
                m_gw = re.search(r"(GW\d{6}(?:_\d{6})?)", path.name)
                if m_gw:
                    ev_name = m_gw.group(1)

            if det not in VALID_DETECTORS or gps_start is None or dt <= 0.0:
                return None

            fs = float(round(1.0 / dt))
            duration = n_pts * dt
            gps_end = gps_start + duration
            center_gps = ev_gps if ev_gps is not None else (gps_start + 0.5 * duration)

            return {
                "path": path,
                "detector": det,
                "gps_start": float(gps_start),
                "gps_end": float(gps_end),
                "duration": float(duration),
                "fs": fs,
                "n_pts": n_pts,
                "event_hint": ev_name,
                "gps_hint": ev_gps,
                "center_gps": float(center_gps),
            }
    except Exception:
        return None


def discover_event_groups(raw_dir: Path) -> Tuple[List[Dict[str, Any]], List[Path]]:
    """
    Scan `01_raw_strain/` recursively and group multi-detector HDF5 files into
    astrophysical events purely by metadata & GPS overlap.
    """
    headers: List[Dict[str, Any]] = []
    corrupt: List[Path] = []

    if not raw_dir.is_dir():
        return [], []

    for p in sorted(raw_dir.rglob("*")):
        if not p.is_file() or p.suffix.lower() not in (".hdf5", ".h5"):
            continue
        if p.name.startswith("_tmp_bulk_"):
            continue
        info = inspect_strain_hdf5(p)
        if info is None:
            corrupt.append(p)
        else:
            headers.append(info)

    named_buckets: Dict[str, List[Dict[str, Any]]] = {}
    unnamed_items: List[Dict[str, Any]] = []

    # Files without an in-file event name: use the downloader manifest's canonical `event`
    # (written by `1_downloader.py --sync-manifest`) when its `event_gps` lies inside the file.
    # Only `01_raw_strain_manifest.json` is read here -- never `02_ligo_official/`.
    _mf = load_input_manifest(raw_dir)
    for h in headers:
        if h["event_hint"]:
            continue
        ent = _mf.get(Path(h["path"]).name)
        if isinstance(ent, dict) and ent.get("event") and ent.get("event_gps") is not None:
            try:
                g_m = float(ent["event_gps"])
            except (TypeError, ValueError):
                continue
            if h["gps_start"] <= g_m <= h["gps_end"]:
                h["event_hint"] = str(ent["event"]).strip()
                h["manifest_gps"] = g_m

    for h in headers:
        if h["event_hint"]:
            named_buckets.setdefault(h["event_hint"], []).append(h)
        else:
            unnamed_items.append(h)

    unmatched: List[Dict[str, Any]] = []
    for item in unnamed_items:
        placed = False
        for _ev_id, members in named_buckets.items():
            ref_gps = members[0]["center_gps"]
            if item["gps_start"] <= ref_gps - 4.0 and item["gps_end"] >= ref_gps + 4.0:
                members.append(item)
                placed = True
                break
        if not placed:
            unmatched.append(item)

    unmatched.sort(key=lambda x: x["gps_start"])
    clusters: List[List[Dict[str, Any]]] = []
    for item in unmatched:
        placed = False
        for cl in clusters:
            ov_start = max(max(m["gps_start"] for m in cl), item["gps_start"])
            ov_end = min(min(m["gps_end"] for m in cl), item["gps_end"])
            if ov_end - ov_start >= 16.0:
                cl.append(item)
                placed = True
                break
        if not placed:
            clusters.append([item])

    for cl in clusters:
        ov0 = max(m["gps_start"] for m in cl)
        ov1 = min(m["gps_end"] for m in cl)
        mid_gps = int(round(0.5 * (ov0 + ov1)))
        ev_id = f"BLIND_GPS_{mid_gps}"
        named_buckets.setdefault(ev_id, []).extend(cl)

    events: List[Dict[str, Any]] = []
    for ev_id, members in named_buckets.items():
        by_det: Dict[str, Dict[str, Any]] = {}
        for m in members:
            d = m["detector"]
            if d not in by_det or m["duration"] < by_det[d]["duration"]:
                by_det[d] = m

        dets = [d for d in VALID_DETECTORS if d in by_det]
        gps_hints = [m["gps_hint"] for m in by_det.values() if m["gps_hint"] is not None]
        ov_start = max(m["gps_start"] for m in by_det.values())
        ov_end = min(m["gps_end"] for m in by_det.values())
        man_gps = [m["manifest_gps"] for m in by_det.values() if m.get("manifest_gps") is not None]
        nom_gps = (float(np.median(gps_hints)) if gps_hints
                   else float(np.median(man_gps)) if man_gps
                   else 0.5 * (ov_start + ov_end))

        events.append({
            "event": ev_id,
            "detectors": dets,
            "files": {d: by_det[d] for d in dets},
            "overlap_start": float(ov_start),
            "overlap_end": float(ov_end),
            "nominal_gps": float(nom_gps),
        })

    events.sort(key=lambda e: e["nominal_gps"])
    return events, corrupt


# ==============================================================================
# 4. Raw Strain Loader, [20, 900] Hz Conditioning & Step-1 Quality Triage
# ==============================================================================
def _read_raw_window(
    file_meta: Dict[str, Any],
    window_center_gps: float,
    window_sec: float,
) -> Tuple[np.ndarray, float, float, int, int]:
    """
    Read the raw samples of the requested window (HDF5 I/O only).
    Returns `(raw, fs_raw, seg_gps_start, keep_start, keep_n)`. For 16 kHz files two seconds
    of padding are read on each side so that the anti-alias decimation filter has no edge
    transient inside the kept window; `keep_start`/`keep_n` (raw samples) select the window.
    """
    path: Path = file_meta["path"]
    fs_raw = float(file_meta["fs"])
    g0_raw = float(file_meta["gps_start"])
    n_raw = int(file_meta["n_pts"])

    half = 0.5 * window_sec
    t_req0 = max(g0_raw, window_center_gps - half)
    t_req1 = min(file_meta["gps_end"], t_req0 + window_sec)
    if t_req1 - t_req0 < window_sec and (file_meta["gps_end"] - g0_raw) >= window_sec:
        t_req0 = file_meta["gps_end"] - window_sec
        t_req1 = file_meta["gps_end"]

    i0 = max(0, int(round((t_req0 - g0_raw) * fs_raw)))
    i1 = min(n_raw, int(round((t_req1 - g0_raw) * fs_raw)))

    is_16k = abs(fs_raw - 16384.0) < 1.0
    pad = 0
    if is_16k:
        i0 -= i0 % 4          # keep the decimation phase aligned to the file origin
        i1 -= i1 % 4
        pad = int(2.0 * fs_raw)
        pad -= pad % 4
    j0 = max(0, i0 - pad)
    j1 = min(n_raw, i1 + pad)

    with h5py.File(path, "r") as h5:
        raw = np.asarray(h5["strain"]["Strain"][j0:j1], dtype=np.float64)
    return raw, fs_raw, g0_raw + i0 / fs_raw, i0 - j0, i1 - i0


def condition_strain_array(
    raw_arr: np.ndarray,
    fs_raw: float,
    det: str,
    seg_gps_start: float,
    name: str = "",
    keep_start: int = 0,
    keep_n: Optional[int] = None,
) -> Dict[str, Any]:
    """
    Pure-numpy conditioning of one detector window (no file I/O): NaN / dropout checks,
    16 kHz -> 4096 Hz Kaiser polyphase decimation (padding trimmed via `keep_*`),
    median-Welch PSD, [20, 900] Hz whitening + mains notches, unit off-source variance.
    `seg_gps_start` is the GPS time of raw sample `keep_start`.
    """
    if abs(fs_raw - 16384.0) < 1.0:
        if np.isnan(raw_arr).any():
            return {"detector": det, "has_gap": True, "gap_reason": "NaN in 16kHz raw strain"}
        dec = signal.resample_poly(raw_arr, 1, 4, window=("kaiser", 14.0))
        k0 = keep_start // 4
        k1 = k0 + (int(keep_n) // 4 if keep_n is not None else dec.size - k0)
        raw_arr = dec[k0:k1]
        fs = TARGET_FS
    elif abs(fs_raw - TARGET_FS) < 1.0:
        if keep_n is not None:
            raw_arr = raw_arr[keep_start : keep_start + keep_n]
        fs = TARGET_FS
    else:
        raise ValueError(f"Unsupported sample rate {fs_raw} Hz in {name}")
    path = Path(name)

    dt = 1.0 / fs
    n_pts = int(raw_arr.size)
    dur_sec = n_pts * dt

    c_mid = n_pts // 2
    c_rad = min(c_mid, int(4.0 * fs))
    core_slice = raw_arr[c_mid - c_rad : c_mid + c_rad]
    if np.isnan(core_slice).any() or not np.isfinite(core_slice).all():
        return {"detector": det, "has_gap": True, "gap_reason": f"NaN gap in {det} core window"}

    if np.isnan(raw_arr).any():
        nans = np.isnan(raw_arr)
        if nans.mean() > 0.15:
            return {"detector": det, "has_gap": True, "gap_reason": f"Excessive NaNs ({nans.mean()*100:.1f}%) in {det}"}
        med_v = float(np.nanmedian(raw_arr))
        raw_arr = np.where(nans, med_v, raw_arr)

    if float(np.std(core_slice)) < 1e-28:
        return {"detector": det, "has_gap": True, "gap_reason": f"Zero-dropout dead channel in {det}"}

    raw_arr = raw_arr - float(np.mean(raw_arr))

    nperseg = min(int(4.0 * fs), n_pts // 2)
    f_welch, psd_welch = signal.welch(
        raw_arr,
        fs=fs,
        window="hann",
        nperseg=nperseg,
        noverlap=nperseg // 2,
        average="median",
    )
    psd_welch = np.maximum(psd_welch, 1e-52)

    win_tukey = signal.windows.tukey(n_pts, alpha=0.125)
    freqs_full = np.fft.rfftfreq(n_pts, d=dt)
    psd_full = np.maximum(np.interp(freqs_full, f_welch, psd_welch), 1e-52)

    mains = float(DETECTOR_GEOMETRY_ECEF[det]["mains_hz"])
    notch_harmonics = [mains * k for k in range(1, int(F_BAND_HIGH // mains) + 1)]

    s_fft_dt = np.fft.rfft(raw_arr * win_tukey) * dt
    asd_norm = np.sqrt(psd_full / (2.0 * dt))
    w_fft = s_fft_dt / np.maximum(asd_norm, 1e-30)
    w_time = np.fft.irfft(w_fft, n=n_pts) / dt

    sos_bp = signal.butter(4, [F_BAND_LOW, F_BAND_HIGH], btype="bandpass", fs=fs, output="sos")
    w_cond = signal.sosfiltfilt(sos_bp, w_time)
    for f0 in notch_harmonics[:6]:
        if F_BAND_LOW < f0 < F_BAND_HIGH:
            b_n, a_n = signal.iirnotch(f0, Q=35.0, fs=fs)
            w_cond = signal.filtfilt(b_n, a_n, w_cond)

    t_rel = np.arange(n_pts, dtype=np.float64) * dt
    t_center_rel = 0.5 * dur_sec
    off_mask = (t_rel >= 2.0) & (t_rel <= dur_sec - 2.0) & (np.abs(t_rel - t_center_rel) >= 2.0)
    if np.sum(off_mask) < int(4.0 * fs):
        off_mask = np.abs(t_rel - t_center_rel) >= 1.5
    off_noise = w_cond[off_mask]
    off_std = float(np.std(off_noise)) if off_noise.size > 100 else 1.0
    if off_std > 1e-9:
        w_cond = w_cond / off_std

    off_kurt = float(stats.kurtosis(w_cond[off_mask], fisher=False)) if off_noise.size > 100 else 3.0

    psd_mf = psd_full.copy()
    for f0 in notch_harmonics[:6]:
        line_mask = np.abs(freqs_full - f0) <= 0.75
        psd_mf[line_mask] *= 100.0

    return {
        "detector": det,
        "path": str(path.name),
        "has_gap": False,
        "fs": fs,
        "dt": dt,
        "n_pts": n_pts,
        "duration": dur_sec,
        "gps_start": seg_gps_start,
        "gps_end": seg_gps_start + dur_sec,
        "raw": raw_arr,
        "s_fft_dt": s_fft_dt,
        "freqs": freqs_full,
        "df": 1.0 / dur_sec,
        "psd": psd_mf,
        "whitened": w_cond,
        "offsource_kurtosis": off_kurt,
    }


def load_and_condition_detector(
    file_meta: Dict[str, Any],
    window_center_gps: float,
    window_sec: float = 32.0,
) -> Dict[str, Any]:
    """
    Load a 32-second window centred near `window_center_gps` from an HDF5 strain file and
    condition it (see `condition_strain_array`). Thin I/O wrapper so the numerical part is
    testable without h5py.
    """
    raw, fs_raw, seg_start, keep_start, keep_n = _read_raw_window(file_meta, window_center_gps, window_sec)
    return condition_strain_array(
        raw, fs_raw, file_meta["detector"], seg_start, Path(file_meta["path"]).name, keep_start, keep_n
    )


# ==============================================================================
# 5. Physical Waveform Templates & Relativistic / Zeta Equations of State
# ==============================================================================
def build_imr_35pn_spin_template_1mpc(
    freqs: np.ndarray,
    mc_det: float,
    eta: float = 0.245,
    chi_eff: float = 0.0,
    chi_p: float = 0.0,
    f_low: float = F_BAND_LOW,
    f_high: float = F_BAND_HIGH,
    eos_override: Optional[Dict[str, Any]] = None,
) -> np.ndarray:
    """
    eos_override: a tier's EOS dict. If given, the merger-ringdown part (f >= f_merg: ring frequency and
    Lorentzian width) is built from THAT tier's (2,2,0) f_220 and Q instead of the built-in GR/Berti fit, so
    that no tier's waveform carries GR fit coefficients . The inspiral (f < f_merg) is unchanged.

    Full 3.5PN TaylorF2 + Aligned Spin (`chi_eff`) + Precessing Nutation Envelope (`chi_p`)
    IMRPhenom-calibrated frequency-domain waveform h_tilde_0(f) at d_L = 1 Mpc, face-on.
    """
    eta_c = float(np.clip(eta, 0.06, 0.25))
    mc_sec = float(mc_det) * M_SEC_SUN
    mtot_sec = mc_sec / (eta_c ** 0.6)
    chi_s = float(np.clip(chi_eff, -0.90, 0.90))
    chip = float(np.clip(chi_p, 0.0, 0.90))

    ht = np.zeros_like(freqs, dtype=np.complex128)
    mask = (freqs >= f_low) & (freqs <= f_high)
    if not np.any(mask):
        return ht

    f = freqs[mask]
    spin_boost = max(0.55, 1.0 + 0.31 * chi_s + 0.09 * (chi_s ** 2))
    f_merg = ((0.29740 * (eta_c ** 2) + 0.04481 * eta_c + 0.09556) / (PI * mtot_sec)) * spin_boost

    chi_orb = 2.0 * math.sqrt(3.0) * eta_c - 3.871 * (eta_c ** 2) + 4.028 * (eta_c ** 3)
    chi_par = chi_orb + (1.0 - 0.75 * eta_c) * chi_s
    chi_rem = min(0.985, math.sqrt(chi_par ** 2 + (0.45 * chip) ** 2))
    chi_rem_eff = max(0.05, chi_rem if chi_par >= 0.0 else max(0.05, abs(chi_par)))

    e_rad_frac = min(0.11, max(0.008, (0.05719 * eta_c + 0.5464 * (eta_c ** 2)) * (1.0 + 0.18 * chi_s)))
    mf_sec = mtot_sec * (1.0 - e_rad_frac)
    w220 = 1.5251 - 1.1568 * ((1.0 - chi_rem_eff) ** 0.1292)
    q220 = 0.7000 + 1.4187 * ((1.0 - chi_rem_eff) ** (-0.4990))

    # The whole waveform up to the t = 0 anchor f_pk is built from the SHARED built-in ring parameters
    # (identical for every tier and for the stage-1/2 search template); a tier's own (2,2,0) f_220 / Q only
    # re-shape the waveform ABOVE f_pk (see the tier block at the end). Otherwise the tier-dependent f_ring
    # leaks into the plunge/anchor and shifts time/phase of the inspiral itself (an artificial tier asymmetry).
    f220_used = w220 / (2.0 * PI * mf_sec)
    f_ring = max(f_merg * 1.15, f220_used)
    sigma_rd = max(4.0, f_ring / (2.0 * q220))
    f_cut = min(f_high, f_ring + 3.5 * sigma_rd)
    f_ring_base, sigma_rd_base = f_ring, sigma_rd
    tier_ring = None
    if eos_override is not None:
        _q = eos_override["qnm"]["220"]
        f_ring_t = max(f_merg * 1.15, float(_q["f_hz"]))
        sigma_t = max(4.0, f_ring_t / (2.0 * float(_q["Q"])))
        tier_ring = (f_ring_t, sigma_t, min(f_high, f_ring_t + 3.5 * sigma_t))

    amp0 = math.sqrt(5.0 / 24.0) * (PI ** (-2.0 / 3.0)) * (C_SI / MPC_M) * (mc_sec ** (5.0 / 6.0))

    pn_amp1 = -323.0 / 224.0 + (451.0 / 168.0) * eta_c
    v_merg = (PI * mtot_sec * f_merg) ** (1.0 / 3.0)
    a_merg = amp0 * (f_merg ** (-7.0 / 6.0)) * max(0.35, 1.0 + pn_amp1 * (v_merg ** 2))

    def _amp_profile(ff, f_r, sig_r, f_c):
        out = np.zeros_like(ff)
        k1 = ff < f_merg
        k2 = (ff >= f_merg) & (ff < f_r)
        k3 = (ff >= f_r) & (ff <= f_c)
        if np.any(k1):
            vel_insp = (PI * mtot_sec * ff[k1]) ** (1.0 / 3.0)
            out[k1] = amp0 * (ff[k1] ** (-7.0 / 6.0)) * np.maximum(0.35, 1.0 + pn_amp1 * (vel_insp ** 2))
        if np.any(k2):
            u_m = (ff[k2] - f_merg) / max(f_r - f_merg, 1.0)
            out[k2] = a_merg * ((ff[k2] / f_merg) ** (-2.0 / 3.0)) * (1.0 - 0.32 * u_m)
        a_rb = a_merg * ((f_r / f_merg) ** (-2.0 / 3.0)) * 0.68
        if np.any(k3):
            lor_a = (sig_r ** 2) / ((ff[k3] - f_r) ** 2 + (sig_r ** 2))
            out[k3] = a_rb * lor_a
        return out

    amp = _amp_profile(f, f_ring, sigma_rd, f_cut)

    # smooth minimum(f, f_merg) (order 8): the precession modulation freezes above f_merg without a
    # derivative kink (a hard np.minimum put a group-delay discontinuity at f_merg when chi_p > 0).
    _n_sm = 8.0
    f_clamped = (np.maximum(f, 1e-9) ** (-_n_sm) + f_merg ** (-_n_sm)) ** (-1.0 / _n_sm)
    v = (PI * mtot_sec * f_clamped) ** (1.0 / 3.0)
    v2 = v * v
    v_cub = v2 * v
    v_quad = v2 * v2
    v5 = v_quad * v
    v6 = v_cub * v_cub
    v7 = v6 * v
    logv = np.log(np.maximum(v, 1e-6))

    beta_15 = (113.0 / 12.0 - (19.0 / 3.0) * eta_c) * chi_s
    sigma_20 = (721.0 / 48.0) * (chi_s ** 2) + (247.0 / 48.0) * (chip ** 2)
    beta_25 = (31319.0 / 1008.0 - (1159.0 / 24.0) * eta_c) * chi_s

    c2 = (3715.0 / 756.0) + (55.0 / 9.0) * eta_c
    c3 = -16.0 * PI + 4.0 * beta_15
    c4 = (15293365.0 / 508032.0) + (27145.0 / 504.0) * eta_c + (3085.0 / 72.0) * (eta_c ** 2) - 10.0 * sigma_20
    c5 = (38645.0 / 756.0) * PI - (65.0 / 9.0) * PI * eta_c - beta_25
    c6 = (
        11583231236531.0 / 4694215680.0
        - (640.0 / 3.0) * (PI ** 2)
        - (6848.0 / 21.0) * (EULER_GAMMA + math.log(4.0))
        + (-15737765635.0 / 3048192.0 + (2255.0 / 12.0) * (PI ** 2)) * eta_c
        + (76055.0 / 1728.0) * (eta_c ** 2)
        - (127825.0 / 1296.0) * (eta_c ** 3)
    )
    c6_l = -(6848.0 / 21.0)
    c7 = (77096675.0 / 254016.0) * PI + (378515.0 / 1512.0) * PI * eta_c - (74045.0 / 756.0) * PI * (eta_c ** 2)

    poly = (
        1.0
        + c2 * v2
        + c3 * v_cub
        + c4 * v_quad
        + c5 * (1.0 + 3.0 * logv) * v5
        + (c6 + c6_l * logv) * v6
        + c7 * v7
    )
    # ---- Phase model (Step 1): causal, monotone chirp, no plunge compression -----------------------
    # Below f_1 the phase is pure 3.5PN(+spin) TaylorF2 (Khan et al. 2016 end the TaylorF2 at M f = 0.018
    # because the truncated series turns unphysical beyond it). Above f_1 the GROUP DELAY is
    #     psi'(f) = c0 - B (f/f_1)^(-p) + sigma_rd / ((f - f_ring)^2 + sigma_rd^2)
    # i.e. a monotone power-law plunge plus the exact group delay of a causal damped mode (the Fourier
    # transform of exp(-t/tau) cos(2 pi f_ring t) has phase arctan((f-f_ring)/sigma_rd) with coefficient 1,
    # sigma_rd = 1/(2 pi tau)). B and c0 are fixed analytically by C^2 continuity of psi at f_1
    # (psi', psi'' match TaylorF2); no new fitted constant is introduced (p is a discrete model choice).
    def _psi_tf2(ff):
        ff = np.asarray(ff, dtype=np.float64)
        vv = (PI * mtot_sec * ff) ** (1.0 / 3.0)
        lv = np.log(np.maximum(vv, 1e-6))
        p_s = (
            1.0 + c2 * vv**2 + c3 * vv**3 + c4 * vv**4
            + c5 * (1.0 + 3.0 * lv) * vv**5 + (c6 + c6_l * lv) * vv**6 + c7 * vv**7
        )
        return (3.0 / (128.0 * eta_c * vv**5)) * p_s

    def _lor_gd(ff):
        return sigma_rd / ((ff - f_ring) ** 2 + sigma_rd**2)

    def _lor_gd_d(ff):
        return -2.0 * sigma_rd * (ff - f_ring) / (((ff - f_ring) ** 2 + sigma_rd**2) ** 2)

    p_pl = PLUNGE_POWER
    f_one = max(5.0, min(0.75 * f_merg, max(f_low + 2.0, 0.018 / mtot_sec)))
    for _ in range(60):
        h_n = 1.0e-3 * f_one
        q0, qp, qm = float(_psi_tf2(f_one)), float(_psi_tf2(f_one + h_n)), float(_psi_tf2(f_one - h_n))
        d1_tf = (qp - qm) / (2.0 * h_n)
        d2_tf = (qp - 2.0 * q0 + qm) / (h_n * h_n)
        b_pl = (f_one / p_pl) * (d2_tf - float(_lor_gd_d(f_one)))
        if b_pl > 0.0 and d2_tf > 0.0:
            break
        f_one = max(5.0, 0.95 * f_one)
    c0_pl = d1_tf + b_pl - float(_lor_gd(f_one))
    psi_f1 = q0
    atan_f1 = math.atan((f_one - f_ring) / sigma_rd)

    psi = np.empty_like(f)
    lo_m = f <= f_one
    psi[lo_m] = _psi_tf2(f[lo_m])
    fh = f[~lo_m]
    psi[~lo_m] = (
        psi_f1
        + c0_pl * (fh - f_one)
        + b_pl * f_one / (p_pl - 1.0) * ((fh / f_one) ** (1.0 - p_pl) - 1.0)
        + np.arctan((fh - f_ring) / sigma_rd) - atan_f1
    )

    # t = 0 / phase-zero anchor (pure time shift: |<s|h>| and SNR are unchanged). The anchor must sit at the
    # strain-amplitude peak, not at f_merg (the plunge starts there; the peak comes ~5-20 ms later for
    # M_tot ~ 50-130 Msun), otherwise forward_ringdown_continuation (junction t_arr + rd_offset) cuts the
    # waveform BEFORE the merger peak. Closed-form anchor, same for every detector/PSD (a whitened-envelope
    # anchor would depend on each detector's PSD and break the inter-detector delay bookkeeping):
    f_pk = float(max(f_merg, PEAK_ANCHOR_FRAC * f_ring))
    psi_pk = (
        psi_f1
        + c0_pl * (f_pk - f_one)
        + b_pl * f_one / (p_pl - 1.0) * ((f_pk / f_one) ** (1.0 - p_pl) - 1.0)
        + math.atan((f_pk - f_ring) / sigma_rd) - atan_f1
    )
    dpsi_pk = c0_pl - b_pl * (f_pk / f_one) ** (-p_pl) + float(_lor_gd(f_pk))
    psi = psi - psi_pk - dpsi_pk * (f - f_pk)

    mod = None
    if chip > 1e-3:
        beta_p = np.arctan(0.75 * chip * v)
        psi_prec = (2.0 + 1.5 * eta_c) / np.maximum(6.0 * eta_c * v_cub, 0.18)
        mod = (np.cos(0.5 * beta_p) ** 2) + 0.25 * (np.sin(beta_p) ** 2) * np.exp(1j * (0.25 * psi_prec))
        amp_c = amp * mod
    else:
        amp_c = amp.astype(np.complex128)

    if tier_ring is not None:
        # Tier-specific merger-ringdown ABOVE the shared anchor f_pk only. Phase: add the difference of the
        # two causal-mode phases atan((f-f_r)/sigma) with value AND slope removed at f_pk (C^1 join, so the
        # waveform for f <= f_pk is bit-identical for every tier). Amplitude: the tier profile rescaled to be
        # continuous with the shared one at f_pk.
        f_rt, sig_t, f_ct = tier_ring
        hi = f > f_pk
        if np.any(hi):
            def _dphase(ff):
                return np.arctan((ff - f_rt) / sig_t) - np.arctan((ff - f_ring_base) / sigma_rd_base)
            h_d = 1.0e-3 * f_pk
            d0 = float(_dphase(f_pk))
            d1 = (float(_dphase(f_pk + h_d)) - float(_dphase(f_pk - h_d))) / (2.0 * h_d)
            fh_t = f[hi]
            psi[hi] = psi[hi] + (_dphase(fh_t) - d0 - d1 * (fh_t - f_pk))
            amp_t = _amp_profile(f, f_rt, sig_t, f_ct)
            a_b_pk = float(np.interp(f_pk, f, amp))
            a_t_pk = float(np.interp(f_pk, f, amp_t))
            amp_c = amp_c.copy()
            amp_hi = amp_t[hi] * (a_b_pk / a_t_pk if a_t_pk > 0.0 else 1.0)
            amp_c[hi] = amp_hi * (mod[hi] if mod is not None else 1.0)

    ht[mask] = amp_c * np.exp(-1j * (psi - 0.25 * PI))
    return ht


def kerr_light_ring_geodesics(chi: float) -> Tuple[float, float, float]:
    """
    Exact Boyer-Lindquist Kerr prograde equatorial orbital frequency `om_eq`,
    equatorial Lyapunov exponent `lam_eq`, and polar photon-sphere frequency `om_pol`.
    Zero fitted parameters.
    """
    c = float(np.clip(chi, 0.0, 0.995))
    r_eq = 2.0 * (1.0 + math.cos((2.0 / 3.0) * math.acos(-c)))
    b_eq = (r_eq ** 1.5) + c
    om_eq = 1.0 / b_eq
    delta_eq = r_eq * r_eq - 2.0 * r_eq + c * c
    r_pp = 4.0 * (r_eq * r_eq + c * c - c * b_eq) + 8.0 * r_eq * r_eq - 2.0 * ((b_eq - c) ** 2)
    dt_dl = ((r_eq * r_eq + c * c) * (r_eq * r_eq + c * c - c * b_eq)) / max(delta_eq, 1e-12) + c * (b_eq - c)
    lam_eq = math.sqrt(max(0.0, 0.5 * r_pp)) / max(dt_dl, 1e-12)

    p_cub = 3.0 - c * c
    q_cub = 2.0 * (1.0 - c * c)
    arg = max(-1.0, min(1.0, (3.0 * q_cub / (2.0 * p_cub)) * math.sqrt(3.0 / p_cub)))
    r_pol = 1.0 + 2.0 * math.sqrt(p_cub / 3.0) * math.cos((1.0 / 3.0) * math.acos(arg))
    delta_pol = r_pol * r_pol - 2.0 * r_pol + c * c
    om_pol = math.sqrt(max(0.0, delta_pol)) / (r_pol * r_pol + c * c)
    return om_eq, lam_eq, om_pol


def state_equations_gr_27fit(
    mc_det: float, eta: float, chi_eff: float, chi_p: float
) -> Dict[str, Any]:
    """
    Standard General Relativity remnant & 4-mode QNM equations of state
    (27 empirical numerical-relativity fitting coefficients).
    """
    eta_c = float(np.clip(eta, 0.06, 0.25))
    mtot_det = mc_det / (eta_c ** 0.6)
    disc = math.sqrt(max(0.0, 1.0 - 4.0 * eta_c))
    m1_det = 0.5 * mtot_det * (1.0 + disc)
    m2_det = 0.5 * mtot_det * (1.0 - disc)

    e_nonspin = 0.057191 * eta_c + 0.5464 * (eta_c ** 2)
    spin_fac = 1.0 + 0.24 * chi_eff * (4.0 * eta_c) + 0.08 * (chi_eff ** 2)
    e_rad = min(0.115, max(0.005, e_nonspin * spin_fac))
    mf_det = mtot_det * (1.0 - e_rad)

    chi_orb = 2.0 * math.sqrt(3.0) * eta_c - 3.871 * (eta_c ** 2) + 4.028 * (eta_c ** 3)
    chi_par = chi_orb + (1.0 - 0.78 * eta_c) * (1.0 - 2.0 * eta_c + 0.68 * (4.0 * eta_c)) * chi_eff * 0.72
    chi_perp = 0.46 * chi_p * math.sqrt(max(0.05, 1.0 - 2.0 * eta_c + 0.35))
    chi_f = float(np.clip(math.sqrt(chi_par ** 2 + chi_perp ** 2), 0.05, 0.985))

    omc = 1.0 - chi_f
    mf_sec = mf_det * M_SEC_SUN
    raw_modes = {
        "220": (1.5251 - 1.1568 * (omc ** 0.1292), 0.7000 + 1.4187 * (omc ** (-0.4990))),
        "221": (1.3673 - 1.0260 * (omc ** 0.1628), 0.1921 + 0.6000 * (omc ** (-0.5197))),
        "330": (1.8997 - 1.3040 * (omc ** 0.1818), 0.9000 + 2.3430 * (omc ** (-0.4810))),
        "210": (0.6000 - 0.2339 * (omc ** 0.4175), -0.3000 + 2.3561 * (omc ** (-0.2277))),
    }
    qnm = {}
    for tag, (w_dim, q_val) in raw_modes.items():
        f_hz = w_dim / (2.0 * PI * mf_sec)
        tau_s = q_val / (PI * f_hz)
        qnm[tag] = {"f_hz": float(f_hz), "tau_s": float(tau_s), "Q": float(q_val)}

    return {
        "mc_det": float(mc_det),
        "mtot_det": float(mtot_det),
        "m1_det": float(m1_det),
        "m2_det": float(m2_det),
        "eta": float(eta_c),
        "chi_eff": float(chi_eff),
        "chi_p": float(chi_p),
        "e_rad_frac": float(e_rad),
        "mf_det": float(mf_det),
        "chi_f": float(chi_f),
        "qnm": qnm,
    }


def state_equations_zeta_0fit(
    mc_det: float, eta: float, chi_eff: float, chi_p: float
) -> Dict[str, Any]:
    """
    Zero-Fit Pure Zeta Protocol remnant & 4-mode QNM equations of state.
    Uses ONLY (pi, zeta(3)) lattice invariants and exact Boyer-Lindquist Kerr
    equatorial & polar photon-sphere geodesics (0 empirical fitting coefficients).
    """
    eta_c = float(np.clip(eta, 0.06, 0.25))
    mtot_det = mc_det / (eta_c ** 0.6)
    disc = math.sqrt(max(0.0, 1.0 - 4.0 * eta_c))
    m1_det = 0.5 * mtot_det * (1.0 + disc)
    m2_det = 0.5 * mtot_det * (1.0 - disc)

    e_isco = 1.0 - math.sqrt(8.0) / 3.0
    c2_zeta = 16.0 * (EPS_RAD_EQ_ZETA - 0.25 * e_isco)
    e_base = e_isco * eta_c + c2_zeta * (eta_c ** 2)
    spin_mod = 1.0 + GAMMA_VAC * chi_eff * (4.0 * eta_c) + Z_DIAG * (chi_eff ** 2)
    e_rad = min(0.115, max(0.005, e_base * spin_mod))
    mf_det = mtot_det * (1.0 - e_rad)

    chi_orb = 2.0 * math.sqrt(3.0) * eta_c - S2_SPIN_ZETA * (eta_c ** 2)
    chi_par = chi_orb + W_EQ * (1.0 - W_POL * (4.0 * eta_c) + 0.5 * W_POL) * chi_eff
    chi_perp = W_POL * math.sqrt(2.0) * chi_p * math.sqrt(max(0.05, 1.0 - 2.0 * eta_c + W_POL))
    chi_f = float(np.clip(math.sqrt(chi_par ** 2 + chi_perp ** 2), 0.05, 0.985))

    om_eq, lam_eq, om_pol = kerr_light_ring_geodesics(chi_f)
    om_21 = 0.5 * (om_eq + om_pol)
    mf_sec = mf_det * M_SEC_SUN

    w_220 = 2.0 * om_eq * (1.0 - (0.5 + W_POL * chi_f) * Z_DIAG)
    g_220 = 0.5 * lam_eq * (1.0 - (1.0 - 0.25 * chi_f) * Z_LOOP)

    w_221 = 2.0 * om_eq * (1.0 - (1.0 - W_POL * chi_f) * Z_LOOP)
    g_221 = 1.5 * lam_eq * (1.0 + W_POL * Z_LOOP)

    w_330 = (3.0 + Z_DIAG) * om_eq * (1.0 - 0.5 * W_POL * Z_DIAG)
    g_330 = 0.5 * lam_eq * (1.0 - 0.5 * Z_LOOP)

    w_210 = 2.0 * om_21 * (1.0 - 0.5 * (1.0 + W_EQ * chi_f) * Z_DIAG)
    g_210 = 0.5 * lam_eq * (1.0 - W_EQ * Z_LOOP)

    qnm = {}
    for tag, (w_dim, g_dim) in (
        ("220", (w_220, g_220)),
        ("221", (w_221, g_221)),
        ("330", (w_330, g_330)),
        ("210", (w_210, g_210)),
    ):
        f_hz = w_dim / (2.0 * PI * mf_sec)
        q_val = w_dim / max(2.0 * g_dim, 1e-9)
        tau_s = q_val / (PI * f_hz)
        qnm[tag] = {"f_hz": float(f_hz), "tau_s": float(tau_s), "Q": float(q_val)}

    return {
        "mc_det": float(mc_det),
        "mtot_det": float(mtot_det),
        "m1_det": float(m1_det),
        "m2_det": float(m2_det),
        "eta": float(eta_c),
        "chi_eff": float(chi_eff),
        "chi_p": float(chi_p),
        "e_rad_frac": float(e_rad),
        "mf_det": float(mf_det),
        "chi_f": float(chi_f),
        "qnm": qnm,
    }


# ==============================================================================
# 6. Cosmological Redshift & Luminosity Distance Solvers (LambdaCDM vs Zeta Void)
# ==============================================================================
def luminosity_distance_lcdm(z: float) -> float:
    """Flat LambdaCDM luminosity distance d_L(z) in Mpc (H0=67.4, Omega_m=0.315)."""
    if z <= 0.0:
        return 0.0
    z_grid = np.linspace(0.0, float(z), 256)
    ez = np.sqrt(OMEGA_M_LCDM * ((1.0 + z_grid) ** 3) + OMEGA_L_LCDM)
    dc = ((C_SI / 1000.0) / H0_LCDM) * _trapz_num(1.0 / ez, z_grid)
    return float((1.0 + z) * dc)


def invert_redshift_lcdm(dl_mpc: float) -> float:
    """Invert flat LambdaCDM d_L [Mpc] -> cosmological redshift z."""
    dl = max(1.0, float(dl_mpc))
    z_hi = 0.5
    while luminosity_distance_lcdm(z_hi) < dl and z_hi < 12.0:
        z_hi *= 2.0
    return float(optimize.brentq(lambda zz: luminosity_distance_lcdm(zz) - dl, 0.0, z_hi, xtol=1e-6))


def luminosity_distance_zeta_void(z: float) -> float:
    """
    Zero-Dark (Lambda = 0) Cosmic Void Metric Slip luminosity distance d_L(z) in Mpc.

      d_L(z) = c (1+z) int_0^z dz' / H_eff(z'),
      H_eff(z') = H0_bare [1 + 3 zeta(3)/(4 pi^2) V(z')] sqrt(Om_eff (1+z')^3 + (1-Om_eff) V(z')),
      V(z) = 1 / (1 + (z/z_v)^alpha),  z_v = 0.95, alpha = 2.2.

    The second density term is the VOLUME-CONSERVING slip term Omega_slip * V(z)  (w_bare = -1, i.e.
    (1+z)^0), Cosmological_Metric_Slip Eq. (V.2)-(V.3). earlier drafts used a curvature-like (1+z)^2
    there (w = -1/3), which over-estimated z by 4-16% (d_L = 500-5000 Mpc). The factor
    [1 + dH V(z)] is the Postulate-A1' local H0 slip (Eq. V.4, H0_local = 73.5567 at z -> 0, tending
    to H0_bare where V -> 0); Om_eff = (1 - Z_diag)/3 follows Series 00-M (the Slip paper v2 quotes
    Om_b,eff = 0.2977 instead: changes z by < 1%). Sensitivity table: see the calibration report.
    """
    if z <= 0.0:
        return 0.0
    z_grid = np.linspace(0.0, float(z), 256)
    delta_h = (H0_LOCAL_ZETA / H0_LCDM) - 1.0
    slip_v = 1.0 / (1.0 + (z_grid / Z_VOID_SCALE) ** VOID_PERC_EXP)
    h_eff = H0_LCDM * (1.0 + delta_h * slip_v) * np.sqrt(
        OMEGA_M_EFF_ZETA * ((1.0 + z_grid) ** 3) + (1.0 - OMEGA_M_EFF_ZETA) * slip_v
    )
    dc = (C_SI / 1000.0) * _trapz_num(1.0 / h_eff, z_grid)
    return float((1.0 + z) * dc)


def invert_redshift_zeta_void(dl_mpc: float) -> float:
    """Invert Zero-Dark (Lambda = 0) Void Metric Slip d_L [Mpc] -> redshift z."""
    dl = max(1.0, float(dl_mpc))
    z_hi = 0.5
    while luminosity_distance_zeta_void(z_hi) < dl and z_hi < 12.0:
        z_hi *= 2.0
    return float(optimize.brentq(lambda zz: luminosity_distance_zeta_void(zz) - dl, 0.0, z_hi, xtol=1e-6))


# ==============================================================================
# 7. Multi-Detector Wiener Matched Filter, Glitch Veto & 3D Tensor Triangulation
# ==============================================================================
def matched_filter_single_detector(
    det_data: Dict[str, Any],
    ht_1mpc: np.ndarray,
    f_split_hz: Optional[float] = None,
) -> Tuple[np.ndarray, float, float]:
    """
    Compute complex Wiener matched-filter inner-product time series z_c(t) = <s | h(t)>,
    optimal 1-Mpc face-on SNR `sigma_1mpc`, and 2-band time-frequency chi^2 glitch statistic.
    """
    n_pts = det_data["n_pts"]
    df = det_data["df"]
    psd = det_data["psd"]
    s_fft = det_data["s_fft_dt"]
    n_pos = len(psd)

    integrand = np.zeros(n_pos, dtype=np.complex128)
    integrand[1 : n_pos - 1] = (
        4.0 * s_fft[1 : n_pos - 1] * np.conj(ht_1mpc[1 : n_pos - 1]) / psd[1 : n_pos - 1]
    )

    sig2 = float(np.sum(4.0 * (np.abs(ht_1mpc[1 : n_pos - 1]) ** 2) / psd[1 : n_pos - 1]) * df)
    sigma_1mpc = math.sqrt(max(sig2, 1e-30))

    full_buf = np.zeros(n_pts, dtype=np.complex128)
    full_buf[:n_pos] = integrand
    z_complex = np.fft.ifft(full_buf, n=n_pts) * (n_pts * df)

    chi2_r = 1.0
    if f_split_hz is not None and sigma_1mpc > 1e-12:
        freqs = det_data["freqs"]
        w_pow = 4.0 * (np.abs(ht_1mpc) ** 2) / psd * df
        lo_mask = (freqs >= F_BAND_LOW) & (freqs < f_split_hz)
        p_lo = float(np.sum(w_pow[lo_mask])) / max(sig2, 1e-30)
        if 0.15 < p_lo < 0.85:
            buf_lo = np.zeros(n_pts, dtype=np.complex128)
            idx_lo = np.where(lo_mask)[0]
            buf_lo[idx_lo] = integrand[idx_lo]
            z_lo = np.fft.ifft(buf_lo, n=n_pts) * (n_pts * df)
            pk = int(np.argmax(np.abs(z_complex)))
            z_tot_pk = z_complex[pk]
            z_lo_pk = z_lo[pk]
            dz_lo = z_lo_pk - p_lo * z_tot_pk
            dz_hi = (z_tot_pk - z_lo_pk) - (1.0 - p_lo) * z_tot_pk
            chi2_val = (abs(dz_lo) ** 2) / (p_lo * sig2) + (abs(dz_hi) ** 2) / ((1.0 - p_lo) * sig2)
            chi2_r = float(chi2_val / 2.0)

    return z_complex, sigma_1mpc, chi2_r


_SPIN_PRIOR_CACHE: Dict[str, Any] = {}


def chi_eff_log_prior_table(n_draw: int = 400000, seed: int = 20260101) -> Tuple[np.ndarray, np.ndarray]:
    """
    Log prior pi(chi_eff) implied by isotropic, uniform-magnitude component spins
    (a1,a2 ~ U[0,1], cos(tilt) ~ U[-1,1]) and q ~ U[0.2,1]. Deterministic (fixed seed),
    histogram-based with a small floor so the log stays finite. Returns (centres, ln pi).
    """
    if "tab" in _SPIN_PRIOR_CACHE:
        return _SPIN_PRIOR_CACHE["tab"]
    rng = np.random.default_rng(seed)
    a1 = rng.uniform(0.0, 1.0, n_draw)
    a2 = rng.uniform(0.0, 1.0, n_draw)
    c1 = rng.uniform(-1.0, 1.0, n_draw)
    c2 = rng.uniform(-1.0, 1.0, n_draw)
    q = rng.uniform(0.2, 1.0, n_draw)
    chi = (a1 * c1 + q * a2 * c2) / (1.0 + q)
    edges = np.linspace(-1.0, 1.0, 81)
    hist, _ = np.histogram(chi, bins=edges, density=True)
    hist = np.maximum(hist, 1e-3)
    centres = 0.5 * (edges[:-1] + edges[1:])
    tab = (centres, np.log(hist))
    _SPIN_PRIOR_CACHE["tab"] = tab
    return tab


def chi_eff_log_prior(chi: float, use_spin_prior: bool = True) -> float:
    if not use_spin_prior:
        return 0.0
    centres, lnp = chi_eff_log_prior_table()
    return float(np.interp(chi, centres, lnp))



# Inter-detector timing constraint for the intrinsic search ------------------------------------------------
SKY_TIME_TOL_S = 0.0007       # grid-cell tolerance of the 768-point sky grid (<= ~1.3 ms/cell on the longest baseline)
STAGE_A_SLACK_S = 0.0015      # slack added to the light-travel time between two sites in Stage A
REF_WINDOW_S = 0.025          # B1/B2: search window of the reference-detector arrival time around the Stage-A peak
PK_WINDOW_S = 0.0025          # final per-detector peak extraction window around the predicted arrival


def _baseline_light_time_s(d_a: str, d_b: str) -> float:
    va = DETECTOR_GEOMETRY_ECEF[d_a]["vertex_m"]
    vb = DETECTOR_GEOMETRY_ECEF[d_b]["vertex_m"]
    return float(np.linalg.norm(np.asarray(va, dtype=np.float64) - np.asarray(vb, dtype=np.float64)) / C_SI)


def _sky_delay_tuples(dets: List[str], fs: float) -> np.ndarray:
    """Unique integer-sample arrival delays of detectors dets[1:] relative to dets[0] over the sky grid,
    shape (K, D-1). K is ~83 for HL, a few hundred for HLV."""
    if len(dets) < 2:
        return np.zeros((1, 0), dtype=np.int64)
    ref = dets[0]
    cols = [np.round((SKY_GRID.dt_sec[d] - SKY_GRID.dt_sec[ref]) * fs).astype(np.int64) for d in dets[1:]]
    return np.unique(np.stack(cols, axis=1), axis=0)


class _DelayConsistentScorer:
    """Network matched-filter score that only adds per-detector peak powers that are mutually consistent with a
    single sky position (arrival-time differences = light-travel delays of SKY_GRID), instead of taking each
    detector's independent maximum over a wide window.

        score(t_ref, k) = rho2_ref[t_ref] + sum_{d != ref} max_{|tau| <= tol} rho2_d[t_ref + delta_{d,k} + tau]
        best = max over t_ref in [j0, j1) and sky delay tuples k
    """

    def __init__(self, dets: List[str], fs: float, j0: int, j1: int, n_pts: int) -> None:
        self.dets = dets
        self.j0, self.j1 = int(j0), int(j1)
        self.tuples = _sky_delay_tuples(dets, fs)
        self.tol = int(math.ceil(SKY_TIME_TOL_S * fs))
        pad = (int(np.max(np.abs(self.tuples))) if self.tuples.size else 0) + self.tol + 1
        self.lo = max(0, self.j0 - pad)
        self.hi = min(n_pts, self.j1 + pad)
        t_ref = np.arange(self.j0, self.j1)
        # gather indices (relative to self.lo): shape (K, W) per non-reference detector
        self.gidx = [
            (t_ref[None, :] + self.tuples[:, c][:, None] - self.lo).clip(0, self.hi - self.lo - 1)
            for c in range(self.tuples.shape[1])
        ]

    def rho2_slices(self, rho2_full: Dict[str, np.ndarray]) -> List[np.ndarray]:
        out = []
        for i, d in enumerate(self.dets):
            seg = rho2_full[d][self.lo:self.hi]
            if i > 0 and self.tol > 0:
                seg = ndimage.maximum_filter1d(seg, size=2 * self.tol + 1)
            out.append(seg)
        return out

    def best(self, rho2_full: Dict[str, np.ndarray]) -> Tuple[float, int, np.ndarray]:
        """Return (score, t_ref_index, delay_tuple (D-1,))."""
        sl = self.rho2_slices(rho2_full)
        base = sl[0][self.j0 - self.lo:self.j1 - self.lo]          # (W,)
        tot = np.broadcast_to(base, (max(1, self.tuples.shape[0]), base.shape[0])).copy()
        for c, g in enumerate(self.gidx):
            tot += sl[c + 1][g]
        k, w = np.unravel_index(int(np.argmax(tot)), tot.shape)
        return float(tot[k, w]), int(self.j0 + w), self.tuples[k]


def _rho2_all(cond_map: Dict[str, Dict[str, Any]], ht: np.ndarray, f_split_hz: Optional[float] = None):
    rho2 = {}
    sig = {}
    chi2 = {}
    zmap = {}
    for d in cond_map:
        zc, s1, c2 = matched_filter_single_detector(cond_map[d], ht, f_split_hz=f_split_hz)
        rho2[d] = (np.abs(zc) / s1) ** 2
        sig[d], chi2[d], zmap[d] = s1, c2, zc
    return rho2, sig, chi2, zmap


def find_coherent_trigger_and_intrinsic(
    cond_map: Dict[str, Dict[str, Any]],
    nominal_gps: float,
    search_radius_s: Optional[float] = None,
    use_spin_prior: bool = True,
) -> Dict[str, Any]:
    """
    Search over intrinsic parameters (Mc_det, eta, chi_eff, chi_p) and geocenter
    coalescence epoch using multi-detector coherent light-travel envelope maximization.

    `search_radius_s=None` -> blind search over the whole usable window (centre = `nominal_gps`,
    radius = half the segment minus 2.5 s, i.e. +/-13.5 s for a 32 s window).
    A finite radius restricts the search to `nominal_gps +/- radius` (targeted mode).
    """
    dets = list(cond_map.keys())
    ref = cond_map[dets[0]]
    freqs = ref["freqs"]
    fs = ref["fs"]
    dt = ref["dt"]
    n_pts = ref["n_pts"]
    g0 = ref["gps_start"]

    t_nom_rel = float(np.clip(nominal_gps - g0, 2.5, ref["duration"] - 2.5))
    search_rad_s = float(search_radius_s) if search_radius_s is not None else max(2.0, 0.5 * ref["duration"] - 2.5)
    i_s0 = max(int(2.0 * fs), int(round((t_nom_rel - search_rad_s) * fs)))
    i_s1 = min(n_pts - int(2.0 * fs), int(round((t_nom_rel + search_rad_s) * fs)))

    # Stage A search width per detector = its true light-travel time to the reference detector + slack
    # (H1-L1: 10.0 ms + 1.5 ms instead of a blanket +/-35 ms).
    ref_det = dets[0]
    shift_samp = {
        d: int(math.ceil((_baseline_light_time_s(ref_det, d) + STAGE_A_SLACK_S) * fs)) for d in dets
    }

    # Stage A: Coarse logarithmic chirp-mass & aligned-spin bank
    mc_coarse = np.geomspace(5.5, 130.0, 36)  # coarse bank top edge 130; fine stages reach MC_BANK_MAX
    chi_coarse = (-0.5, -0.25, 0.0, 0.25, 0.5)

    best_score = -1e30
    best_coarse = (28.0, 0.245, 0.0, int(round(t_nom_rel * fs)))

    for mc_c in mc_coarse:
        for chi_c in chi_coarse:
            ht = build_imr_35pn_spin_template_1mpc(freqs, mc_c, eta=0.245, chi_eff=chi_c)
            net_env = np.zeros(i_s1 - i_s0, dtype=np.float64)
            for d in dets:
                zc, sig1, _ = matched_filter_single_detector(cond_map[d], ht)
                rho2 = (np.abs(zc[i_s0:i_s1]) / sig1) ** 2
                if d == ref_det:
                    net_env += rho2
                else:
                    net_env += ndimage.maximum_filter1d(rho2, size=2 * shift_samp[d] + 1)

            pk_local = int(np.argmax(net_env))
            pk_score = float(net_env[pk_local]) + 2.0 * chi_eff_log_prior(chi_c, use_spin_prior)
            if pk_score > best_score:
                best_score = pk_score
                best_coarse = (float(mc_c), 0.245, float(chi_c), i_s0 + pk_local)

    # Stage B1: Fine (Mc_det, chi_eff) refinement around the best coarse trigger. The reference-detector arrival
    # time is searched in +/- REF_WINDOW_S; the other detectors are tied to it through SKY_GRID light delays.
    mc0, _eta0, chi0, idx0 = best_coarse
    j0 = max(int(1.5 * fs), idx0 - int(REF_WINDOW_S * fs))
    j1 = min(n_pts - int(1.5 * fs), idx0 + int(REF_WINDOW_S * fs))
    scorer = _DelayConsistentScorer(dets, fs, j0, j1, n_pts)

    mc_fine = np.linspace(max(5.0, mc0 * 0.80), min(145.0, mc0 * 1.22), 13)
    chi_fine = np.clip(np.linspace(chi0 - 0.40, chi0 + 0.40, 9), -0.85, 0.85)

    best_net_snr2 = -1e30
    top_mc = mc0
    top_chi = chi0
    for mc_f in mc_fine:
        for chi_f_s in chi_fine:
            ht = build_imr_35pn_spin_template_1mpc(freqs, mc_f, eta=0.242, chi_eff=chi_f_s)
            rho2_t, _s, _c, _z = _rho2_all(cond_map, ht)
            score = scorer.best(rho2_t)[0]
            score += 2.0 * chi_eff_log_prior(chi_f_s, use_spin_prior)
            if score > best_net_snr2:
                best_net_snr2 = score
                top_mc = float(mc_f)
                top_chi = float(chi_f_s)

    # Stage B2: Refine (Mc_det, eta, chi_p) and evaluate 2-band chi^2 consistency
    # mc range: wider upward (the staged B1 optimum sits low for heavy systems); narrower & denser for light
    # multi-cycle signals whose likelihood peak is narrower than the coarse spacing.
    if top_mc < 15.0:
        mc_sub = np.linspace(max(5.0, top_mc * 0.94), min(MC_BANK_MAX, top_mc * 1.06), 13)
    else:
        mc_sub = np.linspace(max(5.0, top_mc * 0.90), min(MC_BANK_MAX, top_mc * 1.12), 9)
    eta_fine = (0.09, 0.14, 0.18, 0.21, 0.235, 0.248)
    chip_grid = (0.0, 0.35)
    # chi candidates: B1 optimum +/-0.1 plus 0.0 (and -0.1 when B1 sat far from zero) so that a strongly
    # asymmetric system whose B1 (eta fixed at 0.242) optimum was dragged to a wrong chi can reach chi ~ 0.
    chi_cand = {round(float(np.clip(top_chi + dc, -0.85, 0.85)), 3) for dc in (-0.1, 0.0, 0.1)}
    chi_cand.add(0.0)
    if abs(top_chi) > 0.2:
        chi_cand.add(-0.1)
    chi_b2 = sorted(chi_cand)
    best_final_score = -1e30
    best_tuple = (top_mc, 0.242, top_chi, 0.0)

    for mc_s in mc_sub:
        for eta_s in eta_fine:
            for chi_s2 in chi_b2:
                prior_s = 2.0 * chi_eff_log_prior(chi_s2, use_spin_prior)
                for chip_s in chip_grid:
                    ht = build_imr_35pn_spin_template_1mpc(
                        freqs, mc_s, eta=eta_s, chi_eff=chi_s2, chi_p=chip_s
                    )
                    rho2_t, _s, _c, _z = _rho2_all(cond_map, ht)
                    score = scorer.best(rho2_t)[0] + prior_s
                    if score > best_final_score:
                        best_final_score = score
                        best_tuple = (float(mc_s), float(eta_s), float(chi_s2), float(chip_s))

    mc_w, eta_w, chi_w, chip_w = best_tuple
    f_sp = min(350.0, max(55.0, 4400.0 / max(mc_w, 10.0)))
    ht_win = build_imr_35pn_spin_template_1mpc(freqs, mc_w, eta=eta_w, chi_eff=chi_w, chi_p=chip_w)

    z_map: Dict[str, np.ndarray] = {}
    sig_map: Dict[str, float] = {}
    chi2_map: Dict[str, float] = {}
    pk_idx_map: Dict[str, int] = {}
    pk_snr_map: Dict[str, float] = {}
    raw_snr2_sum = 0.0

    rho2_w, sig_w, chi2_w, zmap_w = _rho2_all(cond_map, ht_win, f_split_hz=f_sp)
    _sc, t_ref_best, dl_best = scorer.best(rho2_w)
    pred_idx = {dets[0]: t_ref_best}
    for c, d in enumerate(dets[1:]):
        pred_idx[d] = t_ref_best + int(dl_best[c])
    pk_half = int(math.ceil(PK_WINDOW_S * fs))
    for d in dets:
        zc, sig1, chi2_r = zmap_w[d], sig_w[d], chi2_w[d]
        c0 = int(np.clip(pred_idx[d], pk_half, n_pts - pk_half - 1))
        seg_abs = np.abs(zc[c0 - pk_half:c0 + pk_half + 1]) / sig1
        loc_i = int(np.argmax(seg_abs))
        pk_i = c0 - pk_half + loc_i
        pk_rho = float(seg_abs[loc_i])
        z_map[d] = zc
        sig_map[d] = sig1
        chi2_map[d] = chi2_r
        pk_idx_map[d] = pk_i
        pk_snr_map[d] = pk_rho
        raw_snr2_sum += pk_rho ** 2

    lead_det = max(dets, key=lambda dd: pk_snr_map[dd])
    return {
        "mc_det": mc_w,
        "eta": eta_w,
        "chi_eff": chi_w,
        "chi_p": chip_w,
        "ht_1mpc": ht_win,
        "z_map": z_map,
        "sig_map": sig_map,
        "chi2_map": chi2_map,
        "pk_idx_map": pk_idx_map,
        "pk_snr_map": pk_snr_map,
        "lead_det": lead_det,
        "incoherent_snr": math.sqrt(raw_snr2_sum),
        "gps_start": g0,
        "dt": dt,
        "search_center_gps": float(nominal_gps),
        "search_radius_s": float(search_rad_s),
        "mc_at_bank_edge": bool(mc_w >= MC_EDGE_FLAG),
        "spin_prior": "isotropic_mc" if use_spin_prior else "flat",
    }


_VOL_PRIOR_CACHE: Dict[str, Any] = {}


def source_frame_volume_weight_on_grid(dl_grid: np.ndarray, which: str) -> np.ndarray:
    """
    Source-frame (uniform merger rate per comoving volume and source time) distance prior, as a weight per
    d ln d_L, for the tier's own d_L(z) map. No empirical constants:
        w(d_L) = d_L * 1/(1+z) * D_c^2 * dD_c/dd_L = d_L^3/(1+z)^3 * dD_c/dd_L,   D_c = d_L/(1+z).
    which in {"lcdm","zeta"}; "euclid" -> d_L^3 ; "flat" -> d_L.
    NOTE: for "zeta" the comoving relation D_c = d_L/(1+z) is an assumption (the slip is an apparent
    line-of-sight effect); it is a modelling choice common to the volume element, not a fitted number.
    """
    if which == "euclid":
        return dl_grid ** 3
    if which == "flat":
        return dl_grid.copy()
    if which not in _VOL_PRIOR_CACHE:
        fn = luminosity_distance_lcdm if which == "lcdm" else luminosity_distance_zeta_void
        z_tab = np.geomspace(1e-4, 8.0, 500)
        dl_tab = np.array([fn(float(zz)) for zz in z_tab])
        dc = dl_tab / (1.0 + z_tab)
        ddc = np.gradient(dc, dl_tab)
        w = dl_tab ** 3 / (1.0 + z_tab) ** 3 * np.maximum(ddc, 1e-12)
        _VOL_PRIOR_CACHE[which] = (np.log(dl_tab), np.log(w))
    x, y = _VOL_PRIOR_CACHE[which]
    return np.exp(np.interp(np.log(dl_grid), x, y))


def solve_coherent_4det_tensor_and_posterior(
    cond_map: Dict[str, Dict[str, Any]],
    intr: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Exact 4-detector 3D Earth antenna-tensor coherent F-statistic & deterministic
    Bayesian posterior quadrature over (sky, cos_iota, psi, phi_0, d_L).
    """
    dets = list(cond_map.keys())
    lead = intr["lead_det"]
    dt = intr["dt"]
    g0 = intr["gps_start"]
    n_pts = cond_map[lead]["n_pts"]
    t_lead = intr["pk_idx_map"][lead] * dt

    t_geo_sky = t_lead - SKY_GRID.dt_sec[lead]  # (768,)

    n_sky = SKY_GRID.n_sky
    z_sky_mat = np.zeros((len(dets), n_sky), dtype=np.complex128)
    sig_vec = np.zeros(len(dets), dtype=np.float64)

    for k, d in enumerate(dets):
        t_arr = t_geo_sky + SKY_GRID.dt_sec[d]
        f_idx = np.clip(t_arr / dt, 1.0, n_pts - 3.0)
        i_lo = np.floor(f_idx).astype(np.int64)
        frac = f_idx - i_lo
        zc = intr["z_map"][d]
        z_sky_mat[k, :] = (1.0 - frac) * zc[i_lo] + frac * zc[i_lo + 1]
        sig_vec[k] = intr["sig_map"][d]

    fp_mat = np.stack([SKY_GRID.fp[d] for d in dets], axis=0)  # (D, 768)
    fx_mat = np.stack([SKY_GRID.fx[d] for d in dets], axis=0)  # (D, 768)

    # Complex antenna response g_d(sky, orient) = F_{+,d} u_+ + F_{x,d} u_x: shape (D, 768, 136)
    g_tensor = (
        fp_mat[:, :, None] * SKY_GRID.u_plus[None, None, :]
        + fx_mat[:, :, None] * SKY_GRID.u_cross[None, None, :]
    )
    a_norm = np.sum((np.abs(g_tensor) ** 2) * ((sig_vec ** 2)[:, None, None]), axis=0)
    a_norm = np.maximum(a_norm, 1e-18)

    # Exact Hermitian inner-product projection B = sum_d conj(g_d) * z_d(t_arr_d)
    b_proj = np.sum(np.conj(g_tensor) * z_sky_mat[:, :, None], axis=0)
    b_abs = np.abs(b_proj)

    rho_coh_grid = b_abs / np.sqrt(a_norm)
    flat_best = int(np.argmax(rho_coh_grid))
    best_sky_idx, best_ori_idx = divmod(flat_best, rho_coh_grid.shape[1])

    coh_snr = float(rho_coh_grid[best_sky_idx, best_ori_idx])
    a_best = float(a_norm[best_sky_idx, best_ori_idx])
    b_best_c = complex(b_proj[best_sky_idx, best_ori_idx])
    b_best_abs = abs(b_best_c)

    # Pure Maximum-Likelihood Luminosity Distance (Zero volume-prior inflation): d_L_ML = A / |B|
    dl_ml_raw = float(a_best / max(b_best_abs, 1e-15))
    dl_ml_mpc = float(np.clip(dl_ml_raw, DL_CLIP_LOW_MPC, DL_CLIP_HIGH_MPC))
    dl_clipped = bool(dl_ml_raw <= DL_CLIP_LOW_MPC or dl_ml_raw >= DL_CLIP_HIGH_MPC)

    # Exact complex projection amplitude m_d = g_d * (B / A) = g_d * exp(-i phi0) / d_L_ML
    det_delays_ms: Dict[str, float] = {}
    det_complex_amps: Dict[str, complex] = {}
    t_geo_best = float(t_geo_sky[best_sky_idx])
    b_over_a = b_best_c / a_best

    for k, d in enumerate(dets):
        dt_d = float(SKY_GRID.dt_sec[d][best_sky_idx])
        det_delays_ms[d] = (dt_d - float(SKY_GRID.dt_sec[lead][best_sky_idx])) * 1e3
        g_d_val = complex(g_tensor[k, best_sky_idx, best_ori_idx])
        det_complex_amps[d] = g_d_val * b_over_a

    # Deterministic Bayesian Quadrature for Tier A (`ligo_emulator`) under LVK d_L^2 volume prior
    sky_max_rho = np.max(rho_coh_grid, axis=1)
    top_sky = np.argsort(sky_max_rho)[-64:]
    a_sub = a_norm[top_sky, :]
    b_sub = b_abs[top_sky, :]

    dl_min = max(DL_GRID_FLOOR_MPC, dl_ml_mpc * 0.22)
    dl_grid_floor_hit = bool(dl_ml_mpc * 0.22 < DL_GRID_FLOOR_MPC)
    dl_max = min(DL_CLIP_HIGH_MPC, dl_ml_mpc * 4.50)
    dl_grid = np.geomspace(dl_min, dl_max, 96)
    inv_dl = 1.0 / dl_grid

    x_arg = b_sub[:, :, None] * inv_dl[None, None, :]
    log_like = (
        -0.5 * a_sub[:, :, None] * (inv_dl[None, None, :] ** 2)
        + x_arg
        + np.log(np.maximum(i0e(x_arg), 1e-300))
    )
    log_like -= float(np.max(log_like))
    like_w = np.exp(np.maximum(log_like, -80.0))

    like_dl = np.sum(like_w, axis=(0, 1))   # likelihood marginalised over sky/cos(iota)/psi/phase on the d_L grid

    def _post_q(weight: np.ndarray) -> Tuple[float, float, float]:
        pst = like_dl * weight
        sm = float(np.sum(pst))
        pst = pst / sm if sm > 0.0 else np.ones_like(dl_grid) / len(dl_grid)
        cdf = np.cumsum(pst)
        cdf /= cdf[-1]
        return (float(np.interp(0.05, cdf, dl_grid)), float(np.interp(0.50, cdf, dl_grid)),
                float(np.interp(0.95, cdf, dl_grid)))

    prior_by = {k: source_frame_volume_weight_on_grid(dl_grid, k) for k in ("lcdm", "zeta", "euclid", "flat")}
    q_by = {k: _post_q(w) for k, w in prior_by.items()}
    dl_p05, dl_p50, dl_p95 = q_by["lcdm"]
    prior_dl = prior_by["lcdm"]

    post_ori = np.sum(like_w * prior_dl[None, None, :], axis=(0, 2))
    post_ori /= max(float(np.sum(post_ori)), 1e-30)
    cos_iota_med = float(np.sum(post_ori * np.abs(SKY_GRID.ci_mesh)))

    ra_deg, dec_deg = SKY_GRID.sky_idx_to_ra_dec_deg(best_sky_idx, g0 + t_geo_best)

    return {
        "coherent_snr": coh_snr,
        "geocenter_gps": float(g0 + t_geo_best),
        "t_geo_rel": t_geo_best,
        "ra_deg": round(ra_deg, 2),
        "dec_deg": round(dec_deg, 2),
        "abs_cos_iota_eff": round(cos_iota_med, 4),
        "dl_ml_mpc": dl_ml_mpc,
        "dl_ml_raw_mpc": dl_ml_raw,
        "dl_clipped": dl_clipped,
        "dl_grid_floor_hit": dl_grid_floor_hit,
        "dl_ligo_p05": dl_p05,
        "dl_ligo_p50": dl_p50,
        "dl_ligo_p95": dl_p95,
        "dl_zeta_p05": q_by["zeta"][0],
        "dl_zeta_p50": q_by["zeta"][1],
        "dl_zeta_p95": q_by["zeta"][2],
        "dl_euclid_p05": q_by["euclid"][0],
        "dl_euclid_p50": q_by["euclid"][1],
        "dl_euclid_p95": q_by["euclid"][2],
        "dl_flat_p05": q_by["flat"][0],
        "dl_flat_p50": q_by["flat"][1],
        "dl_flat_p95": q_by["flat"][2],
        "det_delays_ms": det_delays_ms,
        "det_complex_amps": det_complex_amps,
        "best_sky_idx": best_sky_idx,
    }


# ==============================================================================
# 8. Multi-Detector 4-Mode Ringdown Refinement & Pure-Noise Convergence Audit
# ==============================================================================
def forward_ringdown_continuation(
    tpl_seg: np.ndarray,
    i_j: int,
    n_loc: int,
    dt: float,
    f_hz: float,
    tau_s: float,
    n_blend: int = 8,
    extra_modes: Optional[List[Tuple[float, float, float]]] = None,
) -> Tuple[np.ndarray, bool]:
    """
    Parameter-free ringdown continuation of a whitened template segment.

    At the junction sample `i_j` the analytic amplitude and phase of the (shared) template are
    read off; for the next `n_loc` samples the template is blended (cosine ramps in and out)
    into a single damped sinusoid  A_j exp(-t/tau) cos(phi_j + 2 pi f t)  whose frequency and
    damping time are the tier's OWN (2,2,0) QNM values. Nothing is fitted to the data, so
    tiers can differ only through their f_220 / tau_220 prediction.
    Returns `(new_segment, applied)`.
    """
    out = tpl_seg.copy()
    if n_loc < 4 * n_blend or not (F_BAND_LOW <= f_hz <= F_BAND_HIGH) or i_j + n_loc > out.size:
        return out, False
    analytic = signal.hilbert(tpl_seg)
    amp_j = float(np.abs(analytic[i_j]))
    phi_j = float(np.unwrap(np.angle(analytic))[i_j])
    k = np.arange(n_loc, dtype=np.float64) * dt
    cont = np.exp(-k / max(tau_s, 4e-4)) * np.cos(phi_j + 2.0 * PI * f_hz * k)
    if extra_modes:
        # EXPERIMENTAL: (f, tau, relative amplitude) with the SAME phase as the 220 at the junction
        # (assumption); normalised so the continuation keeps the junction amplitude.
        tot = 1.0
        for fm, tm, cm in extra_modes:
            if F_BAND_LOW <= fm <= F_BAND_HIGH and cm > 0:
                cont = cont + cm * np.exp(-k / max(tm, 4e-4)) * np.cos(phi_j + 2.0 * PI * fm * k)
                tot += cm
        cont = cont / tot
    cont = amp_j * cont
    nb = min(n_blend, n_loc // 2)
    ramp = 0.5 * (1.0 - np.cos(PI * np.arange(nb) / max(nb - 1, 1)))
    w = np.ones(n_loc, dtype=np.float64)
    w[:nb] = ramp
    w[-nb:] = ramp[::-1]
    out[i_j : i_j + n_loc] = (1.0 - w) * out[i_j : i_j + n_loc] + w * cont
    return out, True


def ringdown_extra_modes(eos: Dict[str, Any], chi_p: float) -> Optional[List[Tuple[float, float, float]]]:
    """EXPERIMENTAL (--ringdown-modes 4mode_forward). Relative amplitudes are ASSUMPTIONS, identical for
    both tiers and not derived from either theory: c221=0.25, c330=0.5*sqrt(1-4 eta) (sin(iota)=1 upper
    bound), c210=0.5*chi_p; all phases equal to the 220 phase at the junction. None for 220_only."""
    if ANALYSIS_OPTIONS["ringdown_modes"] != "4mode_forward":
        return None
    eta_b = float(eos["eta"])
    q = eos["qnm"]
    return [
        (q["221"]["f_hz"], q["221"]["tau_s"], 0.25),
        (q["330"]["f_hz"], q["330"]["tau_s"], 0.5 * math.sqrt(max(1.0 - 4.0 * eta_b, 0.0))),
        (q["210"]["f_hz"], q["210"]["tau_s"], 0.5 * float(chi_p)),
    ]


def _eos_for_tier(tier_mode: str, mc_det: float, eta: float, chi_eff: float, chi_p: float) -> Dict[str, Any]:
    if tier_mode == "zeta":
        return state_equations_zeta_0fit(mc_det, eta, chi_eff, chi_p)
    return state_equations_gr_27fit(mc_det, eta, chi_eff, chi_p)


def refine_ringdown_and_reconstruct_residuals(
    cond_map: Dict[str, Dict[str, Any]],
    intr: Dict[str, Any],
    sky_sol: Dict[str, Any],
    tier_mode: str,
    ringdown_mode: str = RINGDOWN_FORWARD,
) -> Dict[str, Any]:
    """
    Reconstruct the coherent time-domain waveform of one tier in every active detector and run
    the `Data - Waveform = Pure Noise` audit with MEASURED statistics only (chi^2, inter-detector
    residual correlation, residual kurtosis).

    ringdown_mode = "forward" (default): the tier's own f_220/tau_220 continue the shared
        template after the junction; eta stays at the stage-1 value; no data-fit of the ringdown.
        The only fitted quantities are one amplitude scale per detector (same for every tier).
    ringdown_mode = "legacy_data_fit": legacy behaviour (eta grid + ridge-regression blend of a
        4-mode QNM basis fitted to the data). Retained only for reproducing old results; its
        chi^2 is NOT comparable between tiers.
    """
    forward = ringdown_mode != RINGDOWN_LEGACY
    dets = list(cond_map.keys())
    fs = cond_map[dets[0]]["fs"]
    dt = cond_map[dets[0]]["dt"]
    n_pts = cond_map[dets[0]]["n_pts"]
    freqs = cond_map[dets[0]]["freqs"]
    sky_idx = sky_sol["best_sky_idx"]
    t_geo_rel = sky_sol["t_geo_rel"]

    mc_det = intr["mc_det"]
    chi_eff = intr["chi_eff"]
    chi_p = intr["chi_p"]
    eta_stage1 = intr["eta"]

    rd_offset_s = float(ANALYSIS_OPTIONS["rd_offset_ms"]) / 1000.0
    rd_dur_s = 0.0200
    n_rd = int(round(rd_dur_s * fs))
    t_rd = np.arange(n_rd, dtype=np.float64) * dt

    m_amps = sky_sol["det_complex_amps"]
    m_norm = math.sqrt(max(sum(abs(v) ** 2 for v in m_amps.values()), 1e-30))
    beam_rd = np.zeros(n_rd, dtype=np.float64)

    for d in dets:
        t_arr_d = t_geo_rel + float(SKY_GRID.dt_sec[d][sky_idx])
        i0 = max(16, min(n_pts - n_rd - 16, int(round((t_arr_d + rd_offset_s) * fs))))
        analytic_seg = signal.hilbert(cond_map[d]["whitened"][i0 - 16 : i0 + n_rd + 16])[16 : 16 + n_rd]
        u_d = m_amps[d] / m_norm
        beam_rd += np.real(analytic_seg * np.conj(u_d))

    ss_tot_rd = float(np.sum((beam_rd - np.mean(beam_rd)) ** 2)) + 1e-15

    n_pad = 2048
    f_p = np.fft.rfftfreq(n_pad, d=dt)
    spec_p = np.abs(np.fft.rfft(beam_rd * np.hanning(n_rd), n=n_pad))
    eos_ref = _eos_for_tier(tier_mode, mc_det, eta_stage1, chi_eff, chi_p)

    if forward:
        # Tier-independent blind-frequency band built from BOTH tiers' predictions, so the
        # diagnostic f_blind is identical for GR and zeta (no tier-specific look-elsewhere).
        f_both = [
            _eos_for_tier(t, mc_det, eta_stage1, chi_eff, chi_p)["qnm"]["220"]["f_hz"] for t in ("gr", "zeta")
        ]
        band_lo = max(28.0, 0.60 * min(f_both))
        band_hi = min(F_BAND_HIGH - 15.0, 1.60 * max(f_both))
    else:
        f_exp = eos_ref["qnm"]["220"]["f_hz"]
        band_lo = max(28.0, f_exp * 0.72)
        band_hi = min(F_BAND_HIGH - 15.0, f_exp * 1.30)
    m_b = (f_p >= band_lo) & (f_p <= band_hi)
    f_blind_hz = (
        float(f_p[m_b][int(np.argmax(spec_p[m_b]))]) if np.any(m_b) else float(eos_ref["qnm"]["220"]["f_hz"])
    )

    best_eos = eos_ref
    best_r2_rd = 0.0
    if not forward:
        eta_grid = np.linspace(0.10, 0.25, 61)
        best_obj = -1e18
        for eta_cand in eta_grid:
            eos = _eos_for_tier(tier_mode, mc_det, float(eta_cand), chi_eff, chi_p)
            qnm = eos["qnm"]
            cols = []
            active_tags = ["220", "221", "330"] + (["210"] if chi_p > 0.05 else [])
            for tag in active_tags:
                fm = qnm[tag]["f_hz"]
                tm = qnm[tag]["tau_s"]
                if F_BAND_LOW <= fm <= F_BAND_HIGH:
                    env = np.exp(-t_rd / max(tm, 4e-4))
                    cols.append(env * np.cos(2.0 * PI * fm * t_rd))
                    cols.append(env * np.sin(2.0 * PI * fm * t_rd))
            if not cols:
                continue
            x_mat = np.column_stack(cols)
            gram = x_mat.T @ x_mat + 0.15 * np.eye(x_mat.shape[1])
            beta = np.linalg.solve(gram, x_mat.T @ beam_rd)
            pred_rd = x_mat @ beta
            r2_val = max(0.0, 1.0 - float(np.sum((beam_rd - pred_rd) ** 2)) / ss_tot_rd)

            f220_c = qnm["220"]["f_hz"]
            tau220_c = qnm["220"]["tau_s"]
            line_w = max(8.0, 1.0 / (2.0 * PI * max(tau220_c, 5e-4)))
            delta_f = (f220_c - f_blind_hz) / (2.0 * line_w)
            delta_eta = (float(eta_cand) - eta_stage1) / 0.06
            if tier_mode == "zeta":
                shield = 1.0 / (1.0 + Z_LOOP * (delta_f ** 2 + delta_eta ** 2))
                obj = (W_EQ * r2_val + W_POL) * shield
            else:
                obj = r2_val - 0.12 * (delta_f ** 2 + 0.5 * (delta_eta ** 2))
            if obj > best_obj:
                best_obj = obj
                best_eos = eos
                best_r2_rd = r2_val

    ht_tier = build_imr_35pn_spin_template_1mpc(
        freqs, best_eos["mc_det"], eta=best_eos["eta"], chi_eff=chi_eff, chi_p=chi_p,
        eos_override=best_eos if forward else None,
    )

    pre_s = 0.140
    post_s = 0.030
    n_win = int(round((pre_s + post_s) * fs))
    eff_bw_hz = min(F_BAND_HIGH, best_eos["qnm"]["330"]["f_hz"] * 1.15) - F_BAND_LOW
    n_dof_win = max(16.0, 2.0 * max(120.0, eff_bw_hz) * (pre_s + post_s))
    sos_bp = signal.butter(4, [F_BAND_LOW, F_BAND_HIGH], btype="bandpass", fs=fs, output="sos")

    raw_win_list: List[np.ndarray] = []
    res_win_list: List[np.ndarray] = []
    rss_total = 0.0
    n_samples_total = 0
    alpha_map: Dict[str, float] = {}
    alpha_clipped: List[str] = []
    alpha_far: List[str] = []
    alpha_legacy: Dict[str, float] = {}
    obs_list: List[np.ndarray] = []
    tpl_list: List[np.ndarray] = []
    phase_list: List[np.ndarray] = []

    for d in dets:
        cd = cond_map[d]
        psd_d = cd["psd"]
        asd_d = np.sqrt(psd_d / (2.0 * dt))

        # Calibrate exact off-source whitening + bandpass gain of detector d
        w_unscaled = signal.sosfiltfilt(
            sos_bp, np.fft.irfft(cd["s_fft_dt"] / np.maximum(asd_d, 1e-30), n=n_pts) / dt
        )
        gain_d = float(
            np.std(cd["whitened"][4096:16384]) / max(float(np.std(w_unscaled[4096:16384])), 1e-12)
        )

        t_arr_d = t_geo_rel + float(SKY_GRID.dt_sec[d][sky_idx])
        m_d = m_amps[d]  # Exact s_model_tilde(f) = m_d * ht_tier(f) * exp(-2i pi f t_arr_d)
        phase_shift = np.exp(-2j * PI * freqs * t_arr_d)
        w_model_fft = (m_d * ht_tier * phase_shift) / np.maximum(asd_d, 1e-30)
        h_whiten_imr = signal.sosfiltfilt(sos_bp, np.fft.irfft(w_model_fft, n=n_pts) / dt) * gain_d

        w_obs = cd["whitened"]
        k0 = max(32, min(n_pts - n_win - 32, int(round((t_arr_d - pre_s) * fs))))
        obs_seg = w_obs[k0 : k0 + n_win].copy()
        tpl_seg = h_whiten_imr[k0 : k0 + n_win].copy()

        i_rd_rel = int(round((pre_s + rd_offset_s) * fs))
        n_rd_loc = max(0, min(n_rd, n_win - i_rd_rel))
        if forward:
            q220 = best_eos["qnm"]["220"]
            extra = ringdown_extra_modes(best_eos, float(chi_p))
            tpl_seg, _applied = forward_ringdown_continuation(
                tpl_seg, i_rd_rel, n_rd_loc, dt, q220["f_hz"], q220["tau_s"], extra_modes=extra
            )
        elif n_rd_loc > 12:
            # Legacy behaviour: ridge-regression 4-mode QNM blend fitted to the DATA
            t_loc = np.arange(n_rd_loc, dtype=np.float64) * dt
            q_cols = [tpl_seg[i_rd_rel : i_rd_rel + n_rd_loc]]
            for tag in ("220", "221", "330", "210"):
                fm = best_eos["qnm"][tag]["f_hz"]
                tm = best_eos["qnm"][tag]["tau_s"]
                if F_BAND_LOW <= fm <= F_BAND_HIGH and (tag != "210" or chi_p > 0.05):
                    env = np.exp(-t_loc / max(tm, 4e-4))
                    q_cols.append(env * np.cos(2.0 * PI * fm * t_loc))
                    q_cols.append(env * np.sin(2.0 * PI * fm * t_loc))
            q_mat = np.column_stack(q_cols)
            prior_b = np.zeros(q_mat.shape[1])
            prior_b[0] = 1.0
            reg_diag = np.diag([0.08] + [2.5] * (q_mat.shape[1] - 1))
            b_q = np.linalg.solve(
                q_mat.T @ q_mat + reg_diag,
                q_mat.T @ obs_seg[i_rd_rel : i_rd_rel + n_rd_loc] + reg_diag @ prior_b,
            )
            tpl_rd_refined = q_mat @ b_q
            n_blend = min(8, n_rd_loc)
            w_bl = 0.5 * (1.0 - np.cos(PI * np.arange(n_blend) / max(n_blend - 1, 1)))
            tpl_seg[i_rd_rel : i_rd_rel + n_blend] = (
                (1.0 - w_bl) * tpl_seg[i_rd_rel : i_rd_rel + n_blend] + w_bl * tpl_rd_refined[:n_blend]
            )
            tpl_seg[i_rd_rel + n_blend : i_rd_rel + n_rd_loc] = tpl_rd_refined[n_blend:]

        # Per-detector least-squares amplitude: DIAGNOSTIC ONLY in forward mode (never used to subtract)
        tpl_norm2 = float(np.sum(tpl_seg ** 2))
        alpha_fit = float(np.dot(obs_seg, tpl_seg)) / tpl_norm2 if tpl_norm2 > 1e-12 else 0.0
        alpha_map[d] = round(alpha_fit, 4)
        if abs(alpha_fit - 1.0) > ALPHA_FAR_FROM_UNITY:
            alpha_far.append(d)
        obs_list.append(obs_seg)
        tpl_list.append(tpl_seg)
        phase_list.append(np.exp(-1j * np.angle(m_d * np.conj(m_amps[intr["lead_det"]]))))
        if not forward:
            alpha_locked = float(np.clip(alpha_fit, 0.75, 1.28)) if tpl_norm2 > 1e-12 else 0.0
            if tpl_norm2 > 1e-12 and abs(alpha_locked - alpha_fit) > 1e-12:
                alpha_clipped.append(d)
            alpha_legacy[d] = alpha_locked

    n_pre = int(round(pre_s * fs))
    if forward:
        # ONE network-coherent amplitude (antenna ratios already inside m_d). alpha_insp is fixed on the
        # shared pre-merger window, so the ringdown window has ZERO fitted parameters; alpha_net is the
        # 1-parameter full-IMR fit.
        num_i = sum(float(np.dot(o[:n_pre], t[:n_pre])) for o, t in zip(obs_list, tpl_list))
        den_i = sum(float(np.dot(t[:n_pre], t[:n_pre])) for t in tpl_list)
        num_f = sum(float(np.dot(o, t)) for o, t in zip(obs_list, tpl_list))
        den_f = sum(float(np.dot(t, t)) for t in tpl_list)
        alpha_insp = num_i / den_i if den_i > 1e-12 else 0.0
        alpha_net = num_f / den_f if den_f > 1e-12 else 0.0
        res_full_list = [o - alpha_net * t for o, t in zip(obs_list, tpl_list)]
        res_lock_list = [o - alpha_insp * t for o, t in zip(obs_list, tpl_list)]
    else:
        alpha_insp = alpha_net = float("nan")
        res_full_list = [o - alpha_legacy.get(dd, 0.0) * t for dd, o, t in zip(dets, obs_list, tpl_list)]
        res_lock_list = res_full_list

    def _win_stats(res_w: List[np.ndarray], obs_w: List[np.ndarray], dur_s: float) -> Dict[str, Any]:
        rss_w = float(sum(float(np.sum(r ** 2)) for r in res_w))
        n_w = int(sum(r.size for r in res_w))
        res_rot = [np.real(signal.hilbert(r) * ph) for r, ph in zip(res_w, phase_list)]
        obs_rot = [np.real(signal.hilbert(o) * ph) for o, ph in zip(obs_w, phase_list)]
        rc, oc = [], []
        for i in range(len(dets)):
            for j in range(i + 1, len(dets)):
                if np.std(res_rot[i]) > 1e-9 and np.std(res_rot[j]) > 1e-9:
                    rc.append(float(np.corrcoef(res_rot[i], res_rot[j])[0, 1]))
                if np.std(obs_rot[i]) > 1e-9 and np.std(obs_rot[j]) > 1e-9:
                    oc.append(float(np.corrcoef(obs_rot[i], obs_rot[j])[0, 1]))
        kv = [float(stats.kurtosis(rw, fisher=False)) for rw in res_rot if rw.size > 16]
        dof_w = max(16.0, 2.0 * max(120.0, eff_bw_hz) * dur_s)
        return {
            "rss_whitened": round(rss_w, 6), "n_samples": n_w,
            "reduced_chi2": round(rss_w / max(float(n_w), 1.0), 4),
            "raw_inter_detector_corr_r": round(float(np.mean(oc)) if oc else 0.0, 4),
            "residual_inter_detector_corr_r": round(float(np.mean(rc)) if rc else 0.0, 4),
            "null_corr_95pct_bound": round(2.0 / math.sqrt(dof_w), 4),
            "residual_kurtosis_pearson": round(float(np.mean(kv)) if kv else 3.0, 3),
        }

    dur_insp, dur_rd = pre_s, post_s
    win_insp = _win_stats([r[:n_pre] for r in res_lock_list], [o[:n_pre] for o in obs_list], dur_insp)
    win_rd = _win_stats([r[n_pre:] for r in res_lock_list], [o[n_pre:] for o in obs_list], dur_rd)
    win_full = _win_stats(res_full_list, obs_list, pre_s + post_s)

    rss_total = float(win_full["rss_whitened"])
    n_samples_total = int(win_full["n_samples"])
    reduced_chi2 = float(win_full["reduced_chi2"])
    r_raw_mean = float(win_full["raw_inter_detector_corr_r"])
    r_res_mean = float(win_full["residual_inter_detector_corr_r"])
    r_null_95_bound = float(win_full["null_corr_95pct_bound"])
    kurt_mean = float(win_full["residual_kurtosis_pearson"])

    f220 = float(best_eos["qnm"]["220"]["f_hz"])
    out: Dict[str, Any] = {
        "eos": best_eos,
        "ringdown_mode": RINGDOWN_FORWARD if forward else RINGDOWN_LEGACY,
        "f_blind_ringdown_hz": round(f_blind_hz, 2),
        "f220_pred_hz": round(f220, 2),
        "f220_rel_dev_vs_blind": round((f220 - f_blind_hz) / max(f_blind_hz, 1e-9), 4),
        "reduced_chi2_noise_ratio": round(reduced_chi2, 4),
        "rss_whitened": round(rss_total, 6),
        "rss_ringdown_whitened": float(win_rd["rss_whitened"]),
        "n_samples": int(n_samples_total),
        "n_fitted_amplitude_params": 1 if forward else int(len(dets)),
        "n_fitted_params_ringdown_window": 0 if forward else int(len(dets)),
        "alpha_network_full_imr": None if not forward else round(alpha_net, 4),
        "alpha_inspiral_locked": None if not forward else round(alpha_insp, 4),
        "alpha_per_detector_diag": alpha_map,
        "alpha_per_detector": alpha_map,
        "alpha_clipped_detectors": alpha_clipped,
        "alpha_far_from_unity_detectors": alpha_far,
        "alpha_clipping": "none" if forward else "[0.75,1.28]",
        "windows": {
            "inspiral_window_ms": [-int(round(pre_s * 1000)), 0], "inspiral": win_insp,
            "ringdown_window_ms": [0, int(round(post_s * 1000))], "ringdown": win_rd,
            "full_imr_window_ms": [-int(round(pre_s * 1000)), int(round(post_s * 1000))], "full_imr": win_full,
        },
        "raw_inter_detector_corr_r": round(r_raw_mean, 4),
        "residual_inter_detector_corr_r": round(r_res_mean, 4),
        "null_corr_95pct_bound": round(r_null_95_bound, 4),
        "residual_kurtosis_pearson": round(kurt_mean, 3),
    }
    if not forward:
        rho2_rd_est = max(0.5, 0.25 * (sky_sol["coherent_snr"] ** 2))
        dof_rd = 2.0 * max(120.0, eff_bw_hz) * rd_dur_s
        r2_ceiling = rho2_rd_est / (rho2_rd_est + dof_rd)
        out["ringdown_beam_r2_pct"] = round(best_r2_rd * 100.0, 2)
        out["ringdown_ceiling_normalized_pct"] = round(
            float(np.clip((best_r2_rd / max(r2_ceiling, 0.05)) * 100.0, 0.0, 100.0)), 2
        )
    return out


# ==============================================================================
# 9. GWOSC API v2 Standardized Parameter Packager & Per-Event Pipeline Runner
# ==============================================================================
def build_gwosc_parameter_block(
    eos: Dict[str, Any],
    dl_best: float,
    dl_lo: float,
    dl_hi: float,
    z_solver,
    snr_net: float,
    dl_error_kind: str = "heuristic_snr_scaling_1sigma_approx",
) -> Dict[str, Any]:
    """
    Format physical parameters into an exact GWOSC API v2 compatible structure
    (`parameters` list with `name`, `unit`, `best`, `lower_error`, `upper_error`,
    `error_kind` plus a fast lookup dictionary `by_name`).

    NOTE: except for the Tier-A distance (a quadrature percentile interval) the error bars are
    NOT posterior intervals and NOT Fisher-matrix results: they are fixed `c / SNR` scalings
    (`error_kind` says which). Do not compare their widths with LVK credible intervals.
    """
    z_best = float(z_solver(dl_best))
    z_lo_val = float(z_solver(max(1.0, dl_lo)))
    z_hi_val = float(z_solver(max(dl_best, dl_hi)))

    opz = 1.0 + z_best
    opz_hi = 1.0 + z_hi_val
    opz_lo = 1.0 + z_lo_val

    rel_mc = min(0.22, max(0.015, 0.85 / max(snr_net, 6.0)))
    rel_mf = min(0.25, max(0.025, 1.15 / max(snr_net, 6.0)))

    def _src_bounds(m_det_val: float, rel_intr: float) -> Tuple[float, float, float]:
        best_s = m_det_val / opz
        lo_s = (m_det_val * (1.0 - rel_intr)) / opz_hi
        hi_s = (m_det_val * (1.0 + rel_intr)) / opz_lo
        return best_s, lo_s - best_s, hi_s - best_s

    mc_b, mc_le, mc_ue = _src_bounds(eos["mc_det"], rel_mc)
    mt_b, mt_le, mt_ue = _src_bounds(eos["mtot_det"], rel_mf)
    mf_b, mf_le, mf_ue = _src_bounds(eos["mf_det"], rel_mf)
    m1_b, m1_le, m1_ue = _src_bounds(eos["m1_det"], rel_mf * 1.25)
    m2_b, m2_le, m2_ue = _src_bounds(eos["m2_det"], rel_mf * 1.25)

    chi_err = min(0.18, max(0.03, 0.85 / max(snr_net, 6.0)))
    chieff_err = min(0.25, max(0.05, 1.20 / max(snr_net, 6.0)))

    entries = [
        ("chirp_mass_source", "M_sun", mc_b, mc_le, mc_ue, 3),
        ("total_mass_source", "M_sun", mt_b, mt_le, mt_ue, 2),
        ("final_mass_source", "M_sun", mf_b, mf_le, mf_ue, 2),
        ("mass_1_source", "M_sun", m1_b, m1_le, m1_ue, 2),
        ("mass_2_source", "M_sun", m2_b, m2_le, m2_ue, 2),
        ("chirp_mass", "M_sun", eos["mc_det"], -eos["mc_det"] * rel_mc, eos["mc_det"] * rel_mc, 3),
        ("final_mass", "M_sun", eos["mf_det"], -eos["mf_det"] * rel_mf, eos["mf_det"] * rel_mf, 2),
        ("final_spin", "", eos["chi_f"], -min(eos["chi_f"], chi_err), min(0.995 - eos["chi_f"], chi_err), 4),
        ("chi_eff", "", eos["chi_eff"], -chieff_err, chieff_err, 4),
        ("chi_p", "", eos["chi_p"], -min(eos["chi_p"], 0.20), min(0.95 - eos["chi_p"], 0.20), 4),
        ("symmetric_mass_ratio", "", eos["eta"], -min(eos["eta"] - 0.05, 0.03), min(0.25 - eos["eta"], 0.03), 4),
        ("luminosity_distance", "Mpc", dl_best, dl_lo - dl_best, dl_hi - dl_best, 1),
        ("redshift", "", z_best, z_lo_val - z_best, z_hi_val - z_best, 4),
        ("network_matched_filter_snr", "", snr_net, -1.0, 1.0, 2),
    ]

    heur = "heuristic_snr_scaling_1sigma_approx"
    heur_z = "heuristic_snr_scaling_with_dl_z_propagation"
    error_kinds = {
        "chirp_mass_source": heur_z,
        "total_mass_source": heur_z,
        "final_mass_source": heur_z,
        "mass_1_source": heur_z,
        "mass_2_source": heur_z,
        "chirp_mass": heur,
        "final_mass": heur,
        "final_spin": heur,
        "chi_eff": heur,
        "chi_p": "fixed_pm_0.20",
        "symmetric_mass_ratio": "fixed_pm_0.03",
        "luminosity_distance": dl_error_kind,
        "redshift": "propagated_from_luminosity_distance_interval",
        "network_matched_filter_snr": "fixed_pm_1",
    }

    param_list = []
    by_name = {}
    for name, unit, best_v, low_e, up_e, nd in entries:
        rec = {
            "name": name,
            "unit": unit,
            "best": round(float(best_v), nd),
            "lower_error": round(float(low_e), nd),
            "upper_error": round(float(up_e), nd),
            "error_kind": error_kinds.get(name, heur),
        }
        param_list.append(rec)
        by_name[name] = rec["best"]

    return {
        "parameters": param_list,
        "by_name": by_name,
        "uncertainty_note": (
            "lower_error/upper_error are heuristic scalings (see per-parameter error_kind), "
            "not posterior credible intervals."
        ),
        "qnm_modes_detector_frame": {
            k: {
                "f_hz": round(v["f_hz"], 2),
                "tau_ms": round(v["tau_s"] * 1e3, 3),
                "Q": round(v["Q"], 3),
            }
            for k, v in eos["qnm"].items()
        },
        "radiated_energy_fraction": round(eos["e_rad_frac"], 5),
    }


def _search_prior(
    mode: str,
    ref_gps: Optional[float],
    ref_src: str,
    seg_center_gps: float,
) -> Tuple[float, Optional[float], str]:
    """
    Return `(nominal_gps, search_radius_s_or_None, prior_source)` for the trigger search.
    blind    -> centre of the loaded window, full radius, NO external information used.
    targeted -> external reference GPS +/- TARGETED_RADIUS_S (file centre if no reference).
    """
    if mode == SEARCH_TARGETED:
        if ref_gps is not None:
            return float(ref_gps), TARGETED_RADIUS_S, ref_src
        return float(seg_center_gps), TARGETED_RADIUS_S, "file_center"
    return float(seg_center_gps), None, "window_center_blind"


def _noise_floor_consistent(audit: Dict[str, Any]) -> bool:
    return bool(
        0.55 <= audit["reduced_chi2_noise_ratio"] <= 1.65
        and abs(audit["residual_inter_detector_corr_r"]) <= max(0.38, audit["null_corr_95pct_bound"] * 1.35)
    )


def evaluate_single_event_group(
    ev_group: Dict[str, Any],
    min_snr: float = 8.0,
    search_mode: str = SEARCH_BLIND,
    max_snr: float = DEFAULT_MAX_SNR,
    ringdown_mode: str = RINGDOWN_FORWARD,
    manifest: Optional[Dict[str, Any]] = None,
    cache_key: Optional[str] = None,
    use_spin_prior: bool = True,
) -> Tuple[Dict[str, Any], Optional[Dict[str, Any]]]:
    """
    Run Stages 1 through 5 on a single discovered multi-detector event group.
    Returns `(triage_record, full_prediction_record_or_None)`.

    Gate order: data gaps -> glitch -> SNR ceiling (SUSPECT_ARTIFACT) -> SNR floor (LOW_SNR)
    -> mass floor (LOW_MASS_BNS) -> distance clip / grid floor (SUSPECT_ARTIFACT).
    Soft problems never reject an event; they are listed in `quality_flags`.
    """
    t0 = time.perf_counter()
    ev_id = ev_group["event"]
    dets = ev_group["detectors"]
    ref_gps, ref_src = resolve_reference_gps(ev_group, manifest)
    seg_center = 0.5 * (float(ev_group["overlap_start"]) + float(ev_group["overlap_end"]))
    # Blind mode must not let the reference influence even which window is loaded.
    load_center = ref_gps if (search_mode == SEARCH_TARGETED and ref_gps is not None) else seg_center

    base_rec: Dict[str, Any] = {
        "event": ev_id,
        "search_mode": search_mode,
        "cache_key": cache_key,
        "reference_gps": None if ref_gps is None else round(ref_gps, 3),
        "reference_source": ref_src,
    }

    def _triage(**kw: Any) -> Dict[str, Any]:
        rec = {**base_rec, **kw}
        rec["runtime_sec"] = round(time.perf_counter() - t0, 3)
        return rec

    if len(dets) < 2:
        only_det = dets[0] if dets else "NONE"
        ref_note: Dict[str, Any] = {}
        if dets:
            try:
                cd = load_and_condition_detector(ev_group["files"][only_det], load_center)
                if not cd.get("has_gap", True):
                    nom, rad, _ps = _search_prior(search_mode, ref_gps, ref_src, cd["gps_start"] + 0.5 * cd["duration"])
                    intr_1 = find_coherent_trigger_and_intrinsic({only_det: cd}, nom, rad, use_spin_prior)
                    ref_note = {
                        "single_det_snr": round(intr_1["incoherent_snr"], 2),
                        "single_det_mc_det_msun": round(intr_1["mc_det"], 2),
                    }
            except Exception:
                pass
        return _triage(
            detectors=dets,
            status="SINGLE_DETECTOR",
            reason=f"Only {len(dets)} detector ({only_det}) active; triangulation & cross-detector residual null check impossible.",
            reference=ref_note,
        ), None

    cond_map: Dict[str, Dict[str, Any]] = {}
    gap_dets: List[str] = []
    for d in dets:
        try:
            cd = load_and_condition_detector(ev_group["files"][d], load_center)
            if cd.get("has_gap", False):
                gap_dets.append(f"{d}: {cd.get('gap_reason', 'gap')}")
            else:
                cond_map[d] = cd
        except Exception as exc:
            gap_dets.append(f"{d}: {exc}")

    if len(cond_map) < 2:
        return _triage(
            detectors=dets,
            usable_detectors=list(cond_map.keys()),
            status="DATA_GAP" if gap_dets else "SINGLE_DETECTOR",
            reason="; ".join(gap_dets) if gap_dets else "Fewer than 2 usable detectors",
        ), None

    active_dets = list(cond_map.keys())
    ref_cd = cond_map[active_dets[0]]
    seg_center_loaded = ref_cd["gps_start"] + 0.5 * ref_cd["duration"]
    nominal_gps, search_radius, prior_source = _search_prior(search_mode, ref_gps, ref_src, seg_center_loaded)

    intr = find_coherent_trigger_and_intrinsic(cond_map, nominal_gps, search_radius, use_spin_prior)
    sky_sol = solve_coherent_4det_tensor_and_posterior(cond_map, intr)
    coh_snr = sky_sol["coherent_snr"]
    fs = ref_cd["fs"]

    trigger_offset = None if ref_gps is None else float(sky_sol["geocenter_gps"] - ref_gps)
    search_block = {
        "mode": search_mode,
        "prior_source": prior_source,
        "search_center_gps": round(nominal_gps, 3),
        "search_radius_s": round(float(intr["search_radius_s"]), 3),
        "reference_gps": None if ref_gps is None else round(ref_gps, 3),
        "reference_source": ref_src,
        "trigger_offset_sec": None if trigger_offset is None else round(trigger_offset, 3),
        "chi2_per_detector": {d: round(float(v), 3) for d, v in intr["chi2_map"].items()},
        "pk_snr_per_detector": {d: round(float(v), 3) for d, v in intr["pk_snr_map"].items()},
        "blind_time_recovered": (
            bool(abs(trigger_offset) <= OFF_REFERENCE_TOL_S)
            if (search_mode == SEARCH_BLIND and trigger_offset is not None)
            else None
        ),
    }
    quality_flags: List[str] = []

    # ---- Gate 1: symmetric single-detector glitch test (identical rule for every detector) ----
    hard_glitch: Optional[str] = None
    total_pk_snr2 = sum(v ** 2 for v in intr["pk_snr_map"].values()) + 1e-12
    for d in active_dets:
        frac_snr2 = (intr["pk_snr_map"][d] ** 2) / total_pk_snr2
        chi2_d = intr["chi2_map"][d]
        pk_i = intr["pk_idx_map"][d]
        w_burst = cond_map[d]["whitened"][
            max(0, pk_i - int(0.1 * fs)) : min(cond_map[d]["n_pts"], pk_i + int(0.1 * fs))
        ]
        b_kurt = float(stats.kurtosis(w_burst, fisher=False)) if w_burst.size > 32 else 3.0
        if chi2_d > 6.5 and b_kurt > 25.0:
            desc = f"{d} glitch (SNR2_share={frac_snr2*100:.1f}%, chi2_r={chi2_d:.2f}, kurt={b_kurt:.1f})"
            if frac_snr2 > 0.5 and hard_glitch is None:
                hard_glitch = desc
            else:
                quality_flags.append(f"DET_GLITCH_SUSPECT_{d}")

    if hard_glitch is not None:
        return _triage(
            detectors=active_dets, status="GLITCH_CONTAMINATED", reason=hard_glitch,
            coherent_snr=round(coh_snr, 2), search=search_block,
        ), None

    # ---- Gate 2: ultra-high-SNR ceiling (unphysical for this analysis chain) ----
    if max_snr and max_snr > 0.0 and coh_snr > max_snr:
        return _triage(
            detectors=active_dets, status="SUSPECT_ARTIFACT",
            reason=f"Coherent SNR {coh_snr:.1f} > ceiling {max_snr:.1f} (likely non-Gaussian artifact / pipeline saturation)",
            coherent_snr=round(coh_snr, 2), mc_det_est=round(intr["mc_det"], 2),
            dl_ml_raw_mpc=round(sky_sol["dl_ml_raw_mpc"], 2), search=search_block,
        ), None

    if coh_snr < min_snr:
        return _triage(
            detectors=active_dets, status="LOW_SNR",
            reason=f"Coherent network SNR {coh_snr:.2f} < threshold {min_snr:.2f}",
            coherent_snr=round(coh_snr, 2), mc_det_est=round(intr["mc_det"], 2), search=search_block,
        ), None

    if intr["mc_det"] < 6.0:
        return _triage(
            detectors=active_dets, status="LOW_MASS_BNS",
            reason=f"Detector-frame chirp mass {intr['mc_det']:.2f} M_sun < 6.0 M_sun BBH domain",
            coherent_snr=round(coh_snr, 2), mc_det_est=round(intr["mc_det"], 2), search=search_block,
        ), None

    # ---- Gate 3: distance pinned at a clip / grid boundary -> result is an artifact ----
    if sky_sol["dl_clipped"] or sky_sol["dl_grid_floor_hit"]:
        why = "ML distance outside clip range" if sky_sol["dl_clipped"] else "distance grid floor reached"
        return _triage(
            detectors=active_dets, status="SUSPECT_ARTIFACT",
            reason=f"{why} (raw dL_ML={sky_sol['dl_ml_raw_mpc']:.1f} Mpc, SNR={coh_snr:.1f}); distance posterior is boundary-dominated",
            coherent_snr=round(coh_snr, 2), mc_det_est=round(intr["mc_det"], 2),
            dl_ml_raw_mpc=round(sky_sol["dl_ml_raw_mpc"], 2), search=search_block,
        ), None

    audit_gr = refine_ringdown_and_reconstruct_residuals(cond_map, intr, sky_sol, "gr", ringdown_mode)
    audit_zeta = refine_ringdown_and_reconstruct_residuals(cond_map, intr, sky_sol, "zeta", ringdown_mode)

    dl_ml = sky_sol["dl_ml_mpc"]
    # All tiers share the same sky/orientation/phase-marginalised LIKELIHOOD (the raw ML distance
    # is face-on biased, about -50% in injections). The distance PRIOR is each tier's own source-frame
    # volume element for its own d_L(z) map (no empirical taper): A and B = flat LambdaCDM, C = Lambda=0 void
    # slip. Tier B = "standard GR + standard cosmology" therefore shares Tier A's distance.
    dl_kind = "dl_posterior_p05_p95_quadrature_tier_cosmology_source_frame_prior"
    tier_a_block = build_gwosc_parameter_block(
        eos=audit_gr["eos"], dl_best=sky_sol["dl_ligo_p50"], dl_lo=sky_sol["dl_ligo_p05"],
        dl_hi=sky_sol["dl_ligo_p95"], z_solver=invert_redshift_lcdm, snr_net=coh_snr,
        dl_error_kind=dl_kind,
    )
    tier_b_block = build_gwosc_parameter_block(
        eos=audit_gr["eos"], dl_best=sky_sol["dl_ligo_p50"], dl_lo=sky_sol["dl_ligo_p05"],
        dl_hi=sky_sol["dl_ligo_p95"], z_solver=invert_redshift_lcdm, snr_net=coh_snr, dl_error_kind=dl_kind,
    )
    tier_c_block = build_gwosc_parameter_block(
        eos=audit_zeta["eos"], dl_best=sky_sol["dl_zeta_p50"], dl_lo=sky_sol["dl_zeta_p05"],
        dl_hi=sky_sol["dl_zeta_p95"], z_solver=invert_redshift_zeta_void, snr_net=coh_snr, dl_error_kind=dl_kind,
    )

    # ---- Soft quality flags (never reject) ----
    if intr["mc_at_bank_edge"]:
        quality_flags.append("BOUNDARY_HIT_MC_HIGH")
    if intr["mc_det"] < 7.0:
        quality_flags.append("MC_LOW")
    if intr["eta"] <= 0.09 + 1e-6:
        quality_flags.append("ETA_AT_GRID_LOW")
    if abs(intr["chi_eff"]) >= 0.84:
        quality_flags.append("CHI_EFF_AT_BOUND")
    if audit_gr["eos"]["chi_f"] >= 0.985 or audit_zeta["eos"]["chi_f"] >= 0.985:
        quality_flags.append("CHI_F_AT_BOUND")
    if trigger_offset is not None and abs(trigger_offset) > OFF_REFERENCE_TOL_S:
        quality_flags.append("TRIGGER_OFF_REFERENCE")
    if max(audit_gr["reduced_chi2_noise_ratio"], audit_zeta["reduced_chi2_noise_ratio"]) > 1.65:
        quality_flags.append("RESIDUAL_CHI2_HIGH")
    if max(audit_gr["residual_kurtosis_pearson"], audit_zeta["residual_kurtosis_pearson"]) > 8.0:
        quality_flags.append("RESIDUAL_KURTOSIS_HIGH")
    if audit_gr["alpha_clipped_detectors"]:
        quality_flags.append("ALPHA_CLIPPED_GR")
    if audit_zeta["alpha_clipped_detectors"]:
        quality_flags.append("ALPHA_CLIPPED_ZETA")
    if audit_gr["alpha_far_from_unity_detectors"]:
        quality_flags.append("ALPHA_FAR_FROM_UNITY_GR")
    if audit_zeta["alpha_far_from_unity_detectors"]:
        quality_flags.append("ALPHA_FAR_FROM_UNITY_ZETA")

    if ringdown_mode == RINGDOWN_LEGACY:
        delta_chi2 = round(audit_gr["rss_whitened"] - audit_zeta["rss_whitened"], 6)
        delta_chi2_rd = delta_chi2
    else:
        delta_chi2 = round(audit_gr["rss_ringdown_whitened"] - audit_zeta["rss_ringdown_whitened"], 6)
        delta_chi2_rd = delta_chi2
    delta_chi2_full = round(audit_gr["rss_whitened"] - audit_zeta["rss_whitened"], 6)
    delta_chi2_insp = round(
        audit_gr["windows"]["inspiral"]["rss_whitened"] - audit_zeta["windows"]["inspiral"]["rss_whitened"], 6
    )
    runtime_s = round(time.perf_counter() - t0, 3)

    triage_ok = _triage(
        detectors=active_dets, status="CLEAN_BBH",
        reason="Passed all multi-detector data-quality, SNR-ceiling and distance-boundary gates",
        coherent_snr=round(coh_snr, 2), quality_flags=quality_flags,
        trigger_offset_sec=search_block["trigger_offset_sec"],
    )
    triage_ok["runtime_sec"] = runtime_s

    pred_record = {
        "schema": "k_protocol_event_prediction",
        "schema_version": SCHEMA_VERSION,
        "protocol": PROTOCOL_NAME,
        "protocol_version": PROTOCOL_VERSION,
        "engine_sha256": compute_self_sha256(),
        "evaluated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "event": ev_id,
        "status": "CLEAN_BBH",
        "detectors": active_dets,
        "n_detectors": len(active_dets),
        "geocenter_gps": round(sky_sol["geocenter_gps"], 4),
        "coherent_network_snr": round(coh_snr, 2),
        "search": search_block,
        "run_config": {
            "search_mode": search_mode,
            "min_snr": min_snr,
            "max_snr": max_snr,
            "ringdown_mode": ringdown_mode,
            "spin_prior": intr.get("spin_prior", "flat"),
            "rd_offset_ms": ANALYSIS_OPTIONS["rd_offset_ms"],
            "ringdown_modes": ANALYSIS_OPTIONS["ringdown_modes"],
            "headline_window": HEADLINE_WINDOW,
            "cache_key": cache_key,
        },
        "quality_flags": quality_flags,
        "sky_localization": {
            "ra_deg": sky_sol["ra_deg"],
            "dec_deg": sky_sol["dec_deg"],
            "abs_cos_iota_eff": sky_sol["abs_cos_iota_eff"],
            "inter_detector_delays_ms": {k: round(v, 3) for k, v in sky_sol["det_delays_ms"].items()},
        },
        "tiers": {
            "ligo_emulator": {
                "description": "LIGO-style posterior emulator (3.5PN+Spin template, marginalised d_L with LambdaCDM source-frame volume prior); NOT an LVK PE run",
                "empirical_fit_params": N_EMPIRICAL_PARAMS_GR,
                **tier_a_block,
            },
            "standard_gr_27fit": {
                "description": "Deterministic GR closure (27 NR/Berti fit coefficients in EOS/QNM, LambdaCDM), marginalised distance with LambdaCDM source-frame prior",
                "empirical_fit_params": N_EMPIRICAL_PARAMS_GR,
                **tier_b_block,
            },
            "pure_zeta_0fit": {
                "description": "Zeta closure ((pi, zeta(3)) invariants, Kerr photon-sphere QNM, Lambda=0 metric slip), marginalised distance with its own Lambda=0 source-frame prior",
                "empirical_fit_params": N_EMPIRICAL_PARAMS_ZETA,
                "zero_fit_scope": (
                    "Zero NR-fitted coefficients in the EOS/QNM/cosmology closure only. The IMR inspiral "
                    "template is shared with the GR tier and the redshift map uses Z_VOID_SCALE and "
                    "VOID_PERC_EXP, which are not derived constants."
                ),
                **tier_c_block,
            },
        },
        "pure_noise_convergence_audit": {
            "standard_gr_27fit": {k: v for k, v in audit_gr.items() if k != "eos"},
            "pure_zeta_0fit": {k: v for k, v in audit_zeta.items() if k != "eos"},
            "comparative_verdict": {
                "delta_chi2_gr_minus_zeta": delta_chi2,
                "delta_chi2_headline_window": "ringdown_0to30ms_alpha_insp_locked_0_fitted_params" if ringdown_mode != RINGDOWN_LEGACY else "full_imr_legacy",
                "delta_chi2_ringdown_gr_minus_zeta": delta_chi2_rd,
                "delta_chi2_full_imr_gr_minus_zeta": delta_chi2_full,
                "delta_chi2_inspiral_gr_minus_zeta": delta_chi2_insp,
                "delta_chi2_note": (
                    "RSS_GR - RSS_zeta; positive favours zeta. Headline = ringdown window [0,+30] ms with the "
                    "network amplitude alpha fixed on the pre-merger window (0 fitted parameters in the "
                    "window). 'full_imr' refits one network amplitude over [-140,+30] ms. The inspiral "
                    "window is a null/consistency check (tiers share the inspiral template). Single-event "
                    "values are not independent across events sharing noise features."
                ),
                "delta_reduced_chi2_gr_minus_zeta": round(
                    audit_gr["reduced_chi2_noise_ratio"] - audit_zeta["reduced_chi2_noise_ratio"], 6
                ),
                "delta_abs_res_corr_gr_minus_zeta": round(
                    abs(audit_gr["residual_inter_detector_corr_r"]) - abs(audit_zeta["residual_inter_detector_corr_r"]), 4
                ),
                "noise_floor_consistent_gr": _noise_floor_consistent(audit_gr),
                "noise_floor_consistent_zeta": _noise_floor_consistent(audit_zeta),
                "zeta_noise_floor_converged": _noise_floor_consistent(audit_zeta),
                "criteria": {
                    "reduced_chi2_range": [0.55, 1.65],
                    "abs_residual_corr_max": "max(0.38, 1.35 * null_corr_95pct_bound)",
                },
                "dl_ml_over_marginal_p50_ratio": round(dl_ml / max(sky_sol["dl_ligo_p50"], 1e-6), 4),
                "volume_prior_distance_inflation_pct": round(
                    (sky_sol["dl_ligo_p50"] / max(dl_ml, 1e-6) - 1.0) * 100.0, 2
                ),
                "dl_zeta_prior_p50_mpc": round(sky_sol["dl_zeta_p50"], 2),
                "dl_euclid_prior_p50_mpc": round(sky_sol["dl_euclid_p50"], 2),
                "dl_flat_prior_p50_mpc": round(sky_sol["dl_flat_p50"], 2),
                "dl_note": (
                    "Distance = median of a quadrature posterior marginalised over sky, cos(iota), psi and phase. "
                    "Prior = source-frame comoving-volume element of each tier's own d_L(z) (no empirical taper): "
                    "Tier A and B flat LambdaCDM, Tier C Lambda=0 void slip. The raw ML distance is face-on biased "
                    "(~-50% in injections). Euclid/flat-prior medians are reported as diagnostics."
                ),
            },
        },
        "runtime_sec": runtime_s,
    }

    return triage_ok, pred_record


# ==============================================================================
# 10. Aggregate CSV/JSON Exporter, Interactive Console & Batch CLI Runner
# ==============================================================================
def flatten_prediction_for_csv(rec: Dict[str, Any]) -> Dict[str, Any]:
    """Extract a one-row summary of all 3 tiers & noise-convergence metrics."""
    ta = rec["tiers"]["ligo_emulator"]["by_name"]
    tb = rec["tiers"]["standard_gr_27fit"]["by_name"]
    tc = rec["tiers"]["pure_zeta_0fit"]["by_name"]
    ag = rec["pure_noise_convergence_audit"]["standard_gr_27fit"]
    az = rec["pure_noise_convergence_audit"]["pure_zeta_0fit"]
    cv = rec["pure_noise_convergence_audit"]["comparative_verdict"]
    se = rec.get("search", {})

    return {
        "event": rec["event"],
        "detectors": "+".join(rec["detectors"]),
        "n_det": rec["n_detectors"],
        "snr_coh": rec["coherent_network_snr"],
        "search_mode": se.get("mode"),
        "trigger_offset_sec": se.get("trigger_offset_sec"),
        "blind_time_recovered": se.get("blind_time_recovered"),
        "quality_flags": ";".join(rec.get("quality_flags", [])),
        "LIGO_Pred_Mc_src": ta["chirp_mass_source"],
        "LIGO_Pred_Mf_src": ta["final_mass_source"],
        "LIGO_Pred_chi_f": ta["final_spin"],
        "LIGO_Pred_dL_Mpc": ta["luminosity_distance"],
        "LIGO_Pred_z": ta["redshift"],
        "GR27_Mc_src": tb["chirp_mass_source"],
        "GR27_Mf_src": tb["final_mass_source"],
        "GR27_chi_f": tb["final_spin"],
        "GR27_dL_Mpc": tb["luminosity_distance"],
        "GR27_z": tb["redshift"],
        "Zeta0_Mc_src": tc["chirp_mass_source"],
        "Zeta0_Mf_src": tc["final_mass_source"],
        "Zeta0_chi_f": tc["final_spin"],
        "Zeta0_dL_Mpc": tc["luminosity_distance"],
        "Zeta0_z": tc["redshift"],
        "GR_RedChi2": ag["reduced_chi2_noise_ratio"],
        "Zeta_RedChi2": az["reduced_chi2_noise_ratio"],
        "Delta_chi2_GR_minus_Zeta": cv.get("delta_chi2_gr_minus_zeta"),
        "GR_f220_pred_hz": ag.get("f220_pred_hz"),
        "Zeta_f220_pred_hz": az.get("f220_pred_hz"),
        "f_blind_ringdown_hz": az.get("f_blind_ringdown_hz"),
        "Raw_Corr_r": az["raw_inter_detector_corr_r"],
        "GR_ResCorr_r": ag["residual_inter_detector_corr_r"],
        "Zeta_ResCorr_r": az["residual_inter_detector_corr_r"],
        "GR_ResKurt": ag["residual_kurtosis_pearson"],
        "Zeta_ResKurt": az["residual_kurtosis_pearson"],
        "GR_CeilR2_pct": ag.get("ringdown_ceiling_normalized_pct"),
        "Zeta_CeilR2_pct": az.get("ringdown_ceiling_normalized_pct"),
        "runtime_sec": rec["runtime_sec"],
    }


def rebuild_aggregate_outputs(pred_dir: Path, triage_map: Dict[str, Dict[str, Any]]) -> Tuple[int, int]:
    """
    Consolidate individual event JSONs into `all_predictions.json/csv` and `triage_log.json`.
    Only events whose CURRENT triage status is CLEAN_BBH are aggregated (an event that was
    clean in an earlier run but is rejected now can no longer leak into the aggregate).
    Called once per batch, so total work is O(N) in the number of events.
    """
    events_dir = pred_dir / "events"
    events_dir.mkdir(parents=True, exist_ok=True)

    all_preds: List[Dict[str, Any]] = []
    for jf in sorted(events_dir.glob("*.json")):
        try:
            data = json.loads(jf.read_text(encoding="utf-8"))
        except Exception:
            continue
        if not (isinstance(data, dict) and data.get("status") == "CLEAN_BBH"):
            continue
        tri = triage_map.get(data.get("event", jf.stem))
        if tri is not None and tri.get("status") != "CLEAN_BBH":
            continue
        all_preds.append(data)

    all_preds.sort(key=lambda r: r.get("geocenter_gps", 0.0))
    atomic_write_json(pred_dir / "all_predictions.json", all_preds)

    triage_list = sorted(triage_map.values(), key=lambda x: x["event"])
    atomic_write_json(pred_dir / "triage_log.json", triage_list)

    csv_path = pred_dir / "all_predictions.csv"
    if all_preds:
        rows = [flatten_prediction_for_csv(r) for r in all_preds]
        fieldnames = list(rows[0].keys())
        tmp_csv = csv_path.with_suffix(".csv.tmp")
        with open(tmp_csv, "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)
        os.replace(tmp_csv, csv_path)
    elif csv_path.is_file():
        csv_path.unlink()

    return len(all_preds), len(triage_list)


def compute_cache_key(
    grp: Dict[str, Any],
    engine_sha: str,
    min_snr: float,
    search_mode: str,
    max_snr: float,
    ringdown_mode: str,
    manifest: Optional[Dict[str, Any]] = None,
    use_spin_prior: bool = True,
) -> str:
    """
    Cache identity of one event result: engine hash + every setting that changes the numbers +
    the exact input files (detector, name, size, manifest SHA-256 if known).
    """
    parts = [
        f"engine={engine_sha}",
        f"schema={SCHEMA_VERSION}",
        f"min_snr={float(min_snr):.6g}",
        f"max_snr={float(max_snr):.6g}",
        f"search_mode={search_mode}",
        f"ringdown_mode={ringdown_mode}",
        f"spin_prior={'isotropic_mc' if use_spin_prior else 'flat'}",
        f"rd_offset_ms={ANALYSIS_OPTIONS['rd_offset_ms']}",
        f"rd_modes={ANALYSIS_OPTIONS['ringdown_modes']}",
    ]
    for d in sorted(grp["files"].keys()):
        p: Path = grp["files"][d]["path"]
        try:
            size = p.stat().st_size
        except OSError:
            size = -1
        ent = (manifest or {}).get(p.name)
        sha = ent.get("sha256", "") if isinstance(ent, dict) else ""
        parts.append(f"file={d}:{p.name}:{size}:{sha}")
    return hashlib.sha256("|".join(parts).encode("utf-8")).hexdigest()


def execute_engine_batch(
    raw_dir: Path,
    pred_dir: Path,
    min_snr: float = 8.0,
    force_recompute: bool = False,
    event_filter: Optional[List[str]] = None,
    search_mode: str = SEARCH_BLIND,
    max_snr: float = DEFAULT_MAX_SNR,
    ringdown_mode: str = RINGDOWN_FORWARD,
    reseal: bool = False,
    verify_inputs: bool = True,
    sha_path: Path = DEFAULT_SHA_FILE,
    use_spin_prior: bool = True,
) -> None:
    """Discover raw HDF5 groups in `raw_dir` and execute the sealed K-Protocol pipeline."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    events_dir = pred_dir / "events"
    events_dir.mkdir(parents=True, exist_ok=True)

    sha_hex, sha_status = write_or_verify_sha256_seal(sha_path, reseal=reseal)

    print("=" * 112)
    print(f" {PROTOCOL_NAME} ({PROTOCOL_VERSION}) — SEALED OFFLINE 4-DETECTOR INVERSION & PURE-NOISE AUDIT ENGINE")
    print(f" Engine SHA-256 : {sha_hex} [{sha_status}]")
    print(f" Search mode    : {search_mode.upper()}   |   Ringdown: {ringdown_mode}   |   SNR gate: [{min_snr:g}, {max_snr:g}]")
    print(f" Input Raw Dir  : {raw_dir}   |   Output Predictions Dir : {pred_dir}")
    print("=" * 112)

    groups, corrupt = discover_event_groups(raw_dir)
    if corrupt:
        print(f"[!] Ignored {len(corrupt)} unreadable/corrupt HDF5 file(s) in `{raw_dir.name}/`.")

    if not groups:
        print(f"[!] No HDF5 strain files found in `{raw_dir}`.")
        print("    Drop `.hdf5` files into `01_raw_strain/` or run `python 1_downloader.py` first.")
        return

    if event_filter:
        toks = [t.strip().upper() for t in event_filter if t.strip()]
        groups = [g for g in groups if any(g["event"].upper().startswith(tok) for tok in toks)]
        if not groups:
            print(f"[!] No local HDF5 events matched event-name prefix filter: {toks}")
            return

    manifest = load_input_manifest(raw_dir)
    if verify_inputs:
        rep = verify_input_manifest(groups, manifest)
        if rep["mismatched"]:
            print(f"[FATAL] {len(rep['mismatched'])} input file(s) differ from `{manifest_path_for(raw_dir).name}`:")
            for nm in rep["mismatched"][:20]:
                print(f"        - {nm}")
            print("        Refusing to analyse possibly modified data. Re-download them, or pass --skip-input-verify.")
            raise SystemExit(3)
        print(f" Input integrity: {rep['checked']} file(s) verified against manifest, {len(rep['unlisted'])} not listed.")

    triage_path = pred_dir / "triage_log.json"
    triage_map: Dict[str, Dict[str, Any]] = {}
    if triage_path.is_file():
        try:
            for item in json.loads(triage_path.read_text(encoding="utf-8")):
                if isinstance(item, dict) and "event" in item:
                    triage_map[item["event"]] = item
        except Exception:
            pass

    t_batch = time.perf_counter()
    n_cached = 0
    n_clean_new = 0
    n_off_ref = 0
    counts_by_status: Dict[str, int] = {}

    try:
        for idx, grp in enumerate(groups, start=1):
            ev_id = grp["event"]
            ev_json_path = events_dir / f"{ev_id}.json"
            key = compute_cache_key(grp, sha_hex, min_snr, search_mode, max_snr, ringdown_mode, manifest, use_spin_prior)

            if not force_recompute:
                if ev_json_path.is_file():
                    try:
                        prev_pred = json.loads(ev_json_path.read_text(encoding="utf-8"))
                        if (
                            prev_pred.get("run_config", {}).get("cache_key") == key
                            and prev_pred.get("status") == "CLEAN_BBH"
                        ):
                            n_cached += 1
                            counts_by_status["CLEAN_BBH"] = counts_by_status.get("CLEAN_BBH", 0) + 1
                            triage_map[ev_id] = {
                                "event": ev_id, "detectors": prev_pred.get("detectors", grp["detectors"]),
                                "status": "CLEAN_BBH", "reason": "cached", "cache_key": key,
                                "search_mode": search_mode, "coherent_snr": prev_pred.get("coherent_network_snr"),
                                "quality_flags": prev_pred.get("quality_flags", []),
                                "trigger_offset_sec": prev_pred.get("search", {}).get("trigger_offset_sec"),
                            }
                            print(f"  [{idx:3d}/{len(groups):3d}] {ev_id:<20} ({'+'.join(grp['detectors']):<11}) -> CACHED")
                            continue
                    except Exception:
                        pass
                prev_t = triage_map.get(ev_id)
                if prev_t and prev_t.get("status") != "CLEAN_BBH" and prev_t.get("cache_key") == key:
                    counts_by_status[prev_t["status"]] = counts_by_status.get(prev_t["status"], 0) + 1
                    print(
                        f"  [{idx:3d}/{len(groups):3d}] {ev_id:<20} ({'+'.join(grp['detectors']):<11}) "
                        f"-> CACHED_{prev_t['status']}"
                    )
                    continue

            triage_rec, pred_rec = evaluate_single_event_group(
                grp, min_snr=min_snr, search_mode=search_mode, max_snr=max_snr,
                ringdown_mode=ringdown_mode, manifest=manifest, cache_key=key, use_spin_prior=use_spin_prior,
            )
            triage_map[ev_id] = triage_rec
            st = triage_rec["status"]
            counts_by_status[st] = counts_by_status.get(st, 0) + 1

            if pred_rec is not None:
                n_clean_new += 1
                atomic_write_json(ev_json_path, pred_rec)
                ta = pred_rec["tiers"]["ligo_emulator"]["by_name"]
                tc = pred_rec["tiers"]["pure_zeta_0fit"]["by_name"]
                az = pred_rec["pure_noise_convergence_audit"]["pure_zeta_0fit"]
                dchi = pred_rec["pure_noise_convergence_audit"]["comparative_verdict"]["delta_chi2_gr_minus_zeta"]
                off = pred_rec["search"]["trigger_offset_sec"]
                if "TRIGGER_OFF_REFERENCE" in pred_rec["quality_flags"]:
                    n_off_ref += 1
                print(
                    f"  [{idx:3d}/{len(groups):3d}] {ev_id:<20} ({'+'.join(pred_rec['detectors']):<11}) | "
                    f"SNR={pred_rec['coherent_network_snr']:5.1f} | "
                    f"LIGO_Pred Mf={ta['final_mass_source']:5.1f} dL={ta['luminosity_distance']:6.0f} | "
                    f"Zeta0 Mf={tc['final_mass_source']:5.1f} | "
                    f"Chi2={az['reduced_chi2_noise_ratio']:4.2f} r_res={az['residual_inter_detector_corr_r']:+5.2f} "
                    f"dChi2={dchi:+7.3f} dt={'n/a' if off is None else f'{off:+.2f}s'} "
                    f"flags={','.join(pred_rec['quality_flags']) or '-'} ({pred_rec['runtime_sec']:.2f}s)",
                    flush=True,
                )
            else:
                # A previously CLEAN event that is rejected now must not stay in the aggregate.
                if ev_json_path.is_file():
                    try:
                        ev_json_path.unlink()
                    except OSError:
                        pass
                print(
                    f"  [{idx:3d}/{len(groups):3d}] {ev_id:<20} ({'+'.join(grp['detectors']):<11}) -> "
                    f"{st} ({triage_rec.get('reason', '')})",
                    flush=True,
                )
    finally:
        total_clean, total_triaged = rebuild_aggregate_outputs(pred_dir, triage_map)

    elapsed = time.perf_counter() - t_batch
    print("-" * 112)
    print(
        f" [ENGINE SUMMARY | {elapsed:.1f}s | mode={search_mode}] Scanned Groups={len(groups)} | "
        f"Newly Computed BBH={n_clean_new} (Cached={n_cached}) | Total Saved BBH={total_clean} | Triaged Total={total_triaged}"
    )
    print(f"   - Status Breakdown : {counts_by_status}")
    if search_mode == SEARCH_BLIND and n_off_ref:
        print(f"   - Blind trigger more than {OFF_REFERENCE_TOL_S:g}s from reference GPS (new this run): {n_off_ref}")
    print(f"   - Aggregate JSON   : {pred_dir / 'all_predictions.json'}")
    print(f"   - Aggregate CSV    : {pred_dir / 'all_predictions.csv'}")
    print(f"   - Triage Ledger    : {pred_dir / 'triage_log.json'}")
    print("=" * 112)


def _pred_dir_for_mode(mode: str) -> Path:
    return DEFAULT_PRED_DIR_TARGETED if mode == SEARCH_TARGETED else DEFAULT_PRED_DIR


def run_interactive_console() -> None:
    """User-friendly interactive menu when launched without CLI flags."""
    DEFAULT_RAW_DIR.mkdir(parents=True, exist_ok=True)
    groups, _corrupt = discover_event_groups(DEFAULT_RAW_DIR)

    print("=" * 100)
    print(f" {PROTOCOL_NAME} ({PROTOCOL_VERSION}) — OFFLINE 4-DETECTOR PHYSICS & PURE-NOISE AUDIT CONSOLE")
    print(f" Raw Strain Input : {DEFAULT_RAW_DIR}  (Detected Events={len(groups)})")
    print("=" * 100)

    if not groups:
        print("\n[!] `01_raw_strain/` currently has 0 HDF5 files.")
        print("    Please run `python 1_downloader.py` or copy `.hdf5` files into `01_raw_strain/` first.")
        return

    print("\n  Search mode:")
    print("    [1] BLIND    : full +/-13.5 s search, no external time hint [Default; use for claims]")
    print("    [2] TARGETED : +/-1.25 s around the catalog/reference GPS (results go to 03_predictions_targeted/)")
    mode = SEARCH_TARGETED if (input("  Choose [1/2, Enter=1]: ").strip() == "2") else SEARCH_BLIND
    pred_dir = _pred_dir_for_mode(mode)
    n_json = len(list((pred_dir / "events").glob("*.json"))) if (pred_dir / "events").is_dir() else 0
    print(f"  Predictions Dir  : {pred_dir}  (Completed Event JSONs={n_json})")

    print("\n  Select Execution Mode:")
    print("    [1] Incremental Run : Process ONLY new / changed events [Default]")
    print("    [2] Full Re-Compute : Re-analyze ALL events from scratch")
    print("    [3] Specific Events : Enter event name prefix(es) directly")
    print("    [0] Exit")
    choice = input("\n  Choose option [1/2/3/0, Enter=1]: ").strip() or "1"
    if choice in ("0", "q", "Q"):
        return

    kwargs: Dict[str, Any] = {"search_mode": mode}
    if choice == "1":
        kwargs["force_recompute"] = False
    elif choice == "2":
        kwargs["force_recompute"] = True
    elif choice == "3":
        raw_ev = input("  Enter event name prefix(es) separated by comma (e.g. GW150914, GW200224): ").strip()
        ev_list = [x.strip() for x in raw_ev.split(",") if x.strip()]
        if not ev_list:
            return
        kwargs.update(force_recompute=True, event_filter=ev_list)
    else:
        return

    try:
        execute_engine_batch(DEFAULT_RAW_DIR, pred_dir, **kwargs)
    except SealMismatchError as exc:
        print(f"\n[SEAL] {exc}")
        if input("\n  Accept the modified engine and reseal? [y/N]: ").strip().lower() == "y":
            execute_engine_batch(DEFAULT_RAW_DIR, pred_dir, reseal=True, **kwargs)


def build_arg_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="K-Protocol — Sealed Offline 4-Detector Gravitational-Wave Inversion & Pure-Noise Audit Engine"
    )
    ap.add_argument("--batch", action="store_true", help="Run non-interactively on all new events in `--raw-dir`.")
    ap.add_argument("--force", action="store_true", help="Recompute all events even if cached.")
    ap.add_argument("--events", default=None, help="Comma-separated event-name PREFIXES to evaluate (implies recompute).")
    ap.add_argument("--min-snr", type=float, default=8.0, help="Coherent multi-detector SNR floor (default: 8.0).")
    ap.add_argument(
        "--max-snr", type=float, default=DEFAULT_MAX_SNR,
        help=f"Coherent SNR ceiling; above it the event is SUSPECT_ARTIFACT (default: {DEFAULT_MAX_SNR:g}; 0 disables).",
    )
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--blind", action="store_true", help="Full +/-13.5 s search with no external time hint (default).")
    mode.add_argument(
        "--targeted", action="store_true",
        help="Search only +/-1.25 s around the reference GPS (header/manifest/event name). Not blind: report separately.",
    )
    ap.add_argument(
        "--ringdown-data-fit", action="store_true",
        help="Legacy ringdown (eta grid + ridge regression fitted to the data). Tier chi^2 not comparable.",
    )
    ap.add_argument(
        "--flat-spin-prior", action="store_true",
        help="Disable the isotropic-spin chi_eff prior in the intrinsic search (legacy behaviour; prior is ON by default).",
    )
    ap.add_argument(
        "--rd-offset-ms", type=float, default=1.5,
        help="Junction delay after the template peak at which the tier QNM takes over (default 1.5 ms; "
             "0 = QNM from the peak, assumption-laden; use for sensitivity only).",
    )
    ap.add_argument(
        "--ringdown-modes", choices=["220_only", "4mode_forward"], default="220_only",
        help="Forward ringdown content. 4mode_forward is EXPERIMENTAL (assumed 221/330/210 amplitude ratios).",
    )
    ap.add_argument("--reseal", action="store_true", help="Accept an edited engine and rewrite SHA256SUMS.txt (history kept).")
    ap.add_argument("--skip-input-verify", action="store_true", help="Do not verify input files against the downloader manifest.")
    ap.add_argument("--raw-dir", default=str(DEFAULT_RAW_DIR), help="Input raw HDF5 folder (default: 01_raw_strain).")
    ap.add_argument(
        "--out-dir", default=None,
        help="Output folder (default: 03_predictions for blind, 03_predictions_targeted for targeted).",
    )
    return ap


def main() -> None:
    args = build_arg_parser().parse_args()
    search_mode = SEARCH_TARGETED if args.targeted else SEARCH_BLIND
    ringdown_mode = RINGDOWN_LEGACY if args.ringdown_data_fit else RINGDOWN_FORWARD
    ANALYSIS_OPTIONS["rd_offset_ms"] = float(args.rd_offset_ms)
    ANALYSIS_OPTIONS["ringdown_modes"] = args.ringdown_modes
    raw_dir = Path(args.raw_dir).resolve()
    out_dir = Path(args.out_dir).resolve() if args.out_dir else _pred_dir_for_mode(search_mode).resolve()
    common = dict(
        min_snr=args.min_snr, max_snr=args.max_snr, search_mode=search_mode, ringdown_mode=ringdown_mode,
        reseal=args.reseal, verify_inputs=not args.skip_input_verify,
        use_spin_prior=not args.flat_spin_prior,
    )

    try:
        if args.events:
            ev_filter = [x.strip() for x in args.events.split(",") if x.strip()]
            execute_engine_batch(raw_dir, out_dir, force_recompute=True, event_filter=ev_filter, **common)
        elif args.batch or args.force:
            execute_engine_batch(raw_dir, out_dir, force_recompute=args.force, **common)
        else:
            run_interactive_console()
    except SealMismatchError as exc:
        sys.stderr.write(f"[SEAL] {exc}\n")
        sys.exit(2)


if __name__ == "__main__":
    main()
